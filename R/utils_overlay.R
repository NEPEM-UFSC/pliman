#' Overlay boxes, masks, labels or points of a deep-learning result on a plot
#'
#' @description
#' Low-level drawing functions that add pieces of a deep-learning result to the
#' current plot, for figures built layer by layer:
#'
#' ```r
#' res <- image_detect_dl(img, plot = FALSE)
#' plot(img)
#' overlay_box(res, id = c(1, 3))       # only instances 1 and 3
#' overlay_box(res, conf = 0.8)         # only instances with score >= 0.8
#'
#' # the masks of a segmentation for the objects of the detection above
#' seg <- image_segment_dl(img, model = "yolo26n-seg", plot = FALSE)
#' overlay_mask(seg, match = res, id = c(1, 3))
#' ```
#'
#' * `overlay_box()`: bounding boxes (rotated boxes for OBB models), with the
#'   class / score / id badge.
#' * `overlay_mask()`: instance masks filled with a semi-transparent color
#'   (`alpha`), with an optional outline.
#' * `overlay_contour()`: only the outline of the masks.
#' * `overlay_label()`: only the badges (class, score, id), without the boxes.
#' * `overlay_point()`: the centre of each instance.
#' * `overlay_pose()`: the keypoints and skeleton of pose models
#'   ([image_pose_dl()], or `-pose` models in [image_segment_dl()]).
#'
#' All take the same selection arguments (`id`, `conf`, `class`), so the
#' same instances can be shown as boxes in one call and as masks in another.
#' Colors follow the instance, as in `plot(res)`: an instance keeps its color
#' whatever the selection, so a figure that shows a subset matches the full one.
#'
#' The functions draw in image pixel coordinates, the coordinates set by
#' `plot(img)` (and by `plot(res)`), so the plot underneath must show the whole
#' analysed image at its original size.
#'
#' @param x A result of [image_detect_dl()], [image_segment_dl()],
#'   [image_detect_sahi()] or [image_panoptic_dl()] (any object carrying a data
#'   frame of boxes with `xmin`, `ymin`, `xmax`, `ymax`, as these do).
#' @param id Optional numeric vector: the instances to draw, by their `id` (the
#'   `id` column of the results, the number shown with `show_id = TRUE`).
#'   `NULL` (default) draws all.
#' @param conf Optional score filter: one number keeps the instances with score
#'   `>= conf`; two numbers, `c(min, max)`, keep the scores in that range. `NULL`
#'   (default) keeps all.
#' @param class Optional class filter: a character vector of class names (case
#'   ignored), or a numeric vector of class ids (`class_id`). `NULL` (default)
#'   keeps all.
#' @param col Colors. `NULL` (default) uses the colors of `plot(res)`: one per
#'   instance with `rainbow = TRUE`, one per class otherwise. A single color is
#'   used for every instance; a vector named by class (`c(cow = "red", dog =
#'   "blue")`) colors by class; any other vector is recycled over the instances
#'   drawn.
#' @param rainbow Logical; `TRUE` gives each instance its own color, `FALSE` one
#'   color per class. `NULL` (default) uses the setting of the original call.
#' @param match Optional reference result (any result accepted by `x`, e.g. a
#'   detection when `x` is a segmentation). Instance ids are only positions in
#'   their own result (sorted by score), so the same object usually has different
#'   ids in two results. With `match`, `id`, `conf` and `class` select instances of
#'   `match`, and the instances of `x` that overlap them are drawn, with the color
#'   the reference instance has. Instances are paired one to one by box overlap
#'   (IoU), highest overlap first. Badges still show the class, score and id of
#'   `x`.
#' @param match_iou Minimum box IoU for an instance of `x` to be the same object
#'   as an instance of `match` (default `0.5`).
#' @param match_class Logical; `TRUE` pairs only instances of the same class.
#'   `FALSE` (default) pairs by overlap alone, as two models may name the same
#'   object differently (e.g. a horse detected as `"cow"`).
#' @param add Logical; `TRUE` (default) draws on the current plot. `FALSE` (or no
#'   open graphics device) first plots the image the result carries.
#' @param lwd Line width of the boxes (`overlay_box()`) or of the mask outline
#'   (`overlay_mask()`, `overlay_contour()`).
#' @param lty Line type of the outline (`overlay_contour()`), as in [graphics::par()].
#' @param show_class,show_conf,show_id Logical; what the badge shows: the class
#'   name, the score and the instance id. `overlay_box()` shows the badge when any
#'   of them is `TRUE`.
#' @param cex Text size of the badges.
#' @param badge Logical; `TRUE` (default) draws the text on a filled badge of the
#'   instance color, `FALSE` as plain colored text.
#' @param alpha Opacity of the mask fill, from `0` (transparent) to `1` (opaque).
#' @param border Outline of the masks: `NULL` or `NA` (default) none, `TRUE` the
#'   instance color, or a color (e.g. `"white"`).
#' @param pch,size Symbol and size of the points (`overlay_point()`), or size of
#'   the keypoints (`overlay_pose()`).
#' @param kpt_conf Minimum keypoint confidence (`overlay_pose()`): keypoints below
#'   it, and the limbs that touch them, are not drawn (default `0.3`).
#' @param skeleton Limbs drawn by `overlay_pose()`: `TRUE` (default) the COCO
#'   skeleton when the instances have the 17 COCO keypoints (none otherwise),
#'   `FALSE` none, or a two-column matrix of keypoint indices to join (for custom
#'   pose models).
#' @param limb_col Color of the limbs (`overlay_pose()`): `NULL` (default) one
#'   color per body part (face, torso, arms, legs), as `image_pose_dl()` draws
#'   them; `"instance"` the color of the instance; or a color.
#' @param ... Arguments passed to [graphics::plot()] when the image is plotted (`add =
#'   FALSE`).
#'
#' @details
#' `overlay_mask()` paints the instance label map of the result when there is
#' one ([image_segment_dl()], [image_panoptic_dl()]): every pixel of the mask is
#' filled, holes stay empty, and where two masks overlap the pixel takes the
#' instance stored in the map. Without a label map (e.g. detection models with
#' masks), it fills the mask contours. Results of detection models without masks
#' have nothing to fill, and `overlay_mask()` stops with an error.
#'
#' `overlay_contour()` and the `border` of `overlay_mask()` draw the mask
#' contours the result carries (every piece of a split mask). When the result has
#' only a label map ([image_panoptic_dl()]), the contours are traced from it.
#'
#' @return `x`, invisibly, so calls can be chained:
#' `res |> overlay_mask(add = FALSE) |> overlay_box(conf = 0.9)`.
#'
#' @seealso [image_detect_dl()], [image_segment_dl()], [image_panoptic_dl()],
#'   [image_pose_dl()]
#' @name overlay_dl
#' @examples
#' \donttest{
#' if (interactive()) {
#'   img <- image_pliman("farm.jpg")
#'   res <- image_segment_dl(img, model = "yolo26n-seg", plot = FALSE)
#'
#'   plot(img)
#'   overlay_mask(res, alpha = 0.4, border = TRUE)
#'   overlay_box(res, conf = 0.5, show_id = TRUE)
#'
#'   # instances 2 and 5 only, in red, with their centres
#'   plot(img)
#'   overlay_mask(res, id = c(2, 5), col = "red", alpha = 0.6)
#'   overlay_point(res, id = c(2, 5), col = "yellow", size = 1.5)
#'
#'   # objects chosen in a detection, drawn with the masks of the segmentation
#'   det <- image_detect_dl(img, plot = FALSE)
#'   plot(img)
#'   overlay_box(det, id = 3)
#'   overlay_mask(res, match = det, id = 3)   # same object, same color
#' }
#' }
NULL

#' @rdname overlay_dl
#' @export
overlay_box <- function(x,
                        id = NULL,
                        conf = NULL,
                        class = NULL,
                        col = NULL,
                        lwd = 2,
                        show_class = TRUE,
                        show_conf = TRUE,
                        show_id = FALSE,
                        cex = 0.9,
                        badge = TRUE,
                        rainbow = NULL,
                        match = NULL,
                        match_iou = 0.5,
                        match_class = FALSE,
                        add = TRUE,
                        ...) {
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  if (length(ov$sel) == 0L) return(invisible(x))
  .plot_yolo_bboxes(
    boxes = ov$boxes[ov$sel, , drop = FALSE],
    palette_colors = ov$pal[ov$sel],
    lwd = lwd,
    cex = cex,
    pad = 0,
    show_text = isTRUE(show_class) || isTRUE(show_conf) || isTRUE(show_id),
    show_conf = show_conf,
    show_class = show_class,
    show_id = show_id,
    show_box = TRUE,
    badge = badge
  )
  invisible(x)
}

#' @rdname overlay_dl
#' @export
overlay_mask <- function(x,
                         id = NULL,
                         conf = NULL,
                         class = NULL,
                         col = NULL,
                         alpha = 0.5,
                         border = NULL,
                         lwd = 1,
                         rainbow = NULL,
                         match = NULL,
                         match_iou = 0.5,
                         match_class = FALSE,
                         add = TRUE,
                         ...) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1) {
    cli::cli_abort("{.arg alpha} must be a single number between 0 and 1.")
  }
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  if (is.null(ov$label_map) && length(ov$contours) == 0L) {
    cli::cli_abort(c("{.arg x} has no masks to draw.",
                     "i" = "Use a segmentation model (e.g. {.code image_segment_dl()}, or a {.val -seg} model), or {.fn overlay_box} for boxes."))
  }
  if (length(ov$sel) == 0L) return(invisible(x))
  pal <- ov$pal

  if (!is.null(ov$label_map)) {
    .overlay_paint_label_map(ov$label_map, ov$boxes, ov$sel, pal, alpha)
  } else {
    k <- ov$sel[ov$sel <= length(ov$contours)]
    polys <- .overlay_polys(ov$contours, k)
    if (length(polys$polys) > 0L) {
      .plot_highlight_polygons(polys$polys, pal[polys$owner], alpha = alpha, border = NA, lwd = lwd)
    }
  }

  # outline
  draw_border <- !is.null(border) && !(length(border) == 1L && is.na(border)) && !isFALSE(border)
  if (draw_border) {
    conts <- .overlay_contours(ov)
    if (length(conts) == 0L) {
      cli::cli_alert_warning("{.arg x} carries no mask contours; the outline is not drawn.")
    } else {
      k <- ov$sel[ov$sel <= length(conts)]
      polys <- .overlay_polys(conts, k)
      out_col <- if (isTRUE(border)) pal[polys$owner] else rep(border[1], length(polys$owner))
      for (j in seq_along(polys$polys)) {
        p <- polys$polys[[j]]
        graphics::polygon(p[, 1], p[, 2], col = NA, border = out_col[j], lwd = lwd)
      }
    }
  }
  invisible(x)
}

#' @rdname overlay_dl
#' @export
overlay_contour <- function(x,
                            id = NULL,
                            conf = NULL,
                            class = NULL,
                            col = NULL,
                            lwd = 2,
                            lty = 1,
                            rainbow = NULL,
                            match = NULL,
                            match_iou = 0.5,
                            match_class = FALSE,
                            add = TRUE,
                            ...) {
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  conts <- .overlay_contours(ov)
  if (length(conts) == 0L) {
    cli::cli_abort(c("{.arg x} has no masks to outline.",
                     "i" = "Use a segmentation model (e.g. {.code image_segment_dl()}, or a {.val -seg} model), or {.fn overlay_box} for boxes."))
  }
  if (length(ov$sel) == 0L) return(invisible(x))
  k <- ov$sel[ov$sel <= length(conts)]
  polys <- .overlay_polys(conts, k)
  for (j in seq_along(polys$polys)) {
    p <- polys$polys[[j]]
    graphics::polygon(p[, 1], p[, 2], col = NA, border = ov$pal[polys$owner[j]],
                      lwd = lwd, lty = lty)
  }
  invisible(x)
}

#' @rdname overlay_dl
#' @export
overlay_label <- function(x,
                          id = NULL,
                          conf = NULL,
                          class = NULL,
                          col = NULL,
                          show_class = TRUE,
                          show_conf = TRUE,
                          show_id = FALSE,
                          cex = 0.9,
                          badge = TRUE,
                          rainbow = NULL,
                          match = NULL,
                          match_iou = 0.5,
                          match_class = FALSE,
                          add = TRUE,
                          ...) {
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  if (length(ov$sel) == 0L) return(invisible(x))
  if (!isTRUE(show_class) && !isTRUE(show_conf) && !isTRUE(show_id)) {
    cli::cli_alert_warning("{.arg show_class}, {.arg show_conf} and {.arg show_id} are all {.val FALSE}: no label to draw.")
    return(invisible(x))
  }
  .plot_yolo_bboxes(
    boxes = ov$boxes[ov$sel, , drop = FALSE],
    palette_colors = ov$pal[ov$sel],
    cex = cex,
    pad = 0,
    show_text = TRUE,
    show_conf = show_conf,
    show_class = show_class,
    show_id = show_id,
    show_box = FALSE,
    badge = badge
  )
  invisible(x)
}

#' @rdname overlay_dl
#' @export
overlay_point <- function(x,
                          id = NULL,
                          conf = NULL,
                          class = NULL,
                          col = NULL,
                          pch = 16,
                          size = 1,
                          rainbow = NULL,
                          match = NULL,
                          match_iou = 0.5,
                          match_class = FALSE,
                          add = TRUE,
                          ...) {
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  if (length(ov$sel) == 0L) return(invisible(x))
  b <- ov$boxes[ov$sel, , drop = FALSE]
  cx <- if ("cx" %in% names(b)) as.numeric(b$cx) else (as.numeric(b$xmin) + as.numeric(b$xmax)) / 2
  cy <- if ("cy" %in% names(b)) as.numeric(b$cy) else (as.numeric(b$ymin) + as.numeric(b$ymax)) / 2
  graphics::points(cx, cy, pch = pch, cex = size, col = ov$pal[ov$sel])
  invisible(x)
}

#' @rdname overlay_dl
#' @export
overlay_pose <- function(x,
                         id = NULL,
                         conf = NULL,
                         class = NULL,
                         col = NULL,
                         kpt_conf = 0.3,
                         skeleton = TRUE,
                         limb_col = NULL,
                         lwd = 2,
                         size = 1.3,
                         rainbow = NULL,
                         match = NULL,
                         match_iou = 0.5,
                         match_class = FALSE,
                         add = TRUE,
                         ...) {
  if (!is.numeric(kpt_conf) || length(kpt_conf) != 1L || is.na(kpt_conf)) {
    cli::cli_abort("{.arg kpt_conf} must be a single number.")
  }
  pairs <- if (is.matrix(skeleton)) {
    if (ncol(skeleton) != 2L || !is.numeric(skeleton)) {
      cli::cli_abort("{.arg skeleton} must be {.val TRUE}, {.val FALSE} or a two-column matrix of keypoint indices.")
    }
    skeleton
  } else if (isTRUE(skeleton)) {
    NULL # COCO, decided per instance
  } else {
    matrix(numeric(0), ncol = 2)
  }
  ov <- .overlay_prepare(x, id = id, conf = conf, class = class, col = col,
                         rainbow = rainbow, match = match, match_iou = match_iou,
                         match_class = match_class, add = add, dots = list(...))
  kps <- .overlay_keypoints(x)
  if (length(kps) == 0L) {
    cli::cli_abort(c("{.arg x} has no keypoints to draw.",
                     "i" = "Use a pose model, e.g. {.code image_pose_dl()} or {.code model = \"yolo26n-pose\"}."))
  }
  if (length(ov$sel) == 0L) return(invisible(x))
  # one color per body part of the COCO skeleton (as .plot_yolo_keypoints())
  coco_limb <- c(rep("#FF4B4B", 4), rep("#FFA500", 4), rep("#00CC66", 2),
                 rep("#0099FF", 2), rep("#9933FF", 2), rep("#FF00FF", 2))
  for (i in ov$sel[ov$sel <= length(kps)]) {
    kp <- kps[[i]]
    if (!is.data.frame(kp) || nrow(kp) == 0L || !all(c("x", "y") %in% names(kp))) next
    kx <- as.numeric(kp$x)
    ky <- as.numeric(kp$y)
    kc <- if ("conf" %in% names(kp)) as.numeric(kp$conf) else rep(1, nrow(kp))
    ok <- is.finite(kx) & is.finite(ky) & !is.na(kc) & kc >= kpt_conf
    k_col <- ov$pal[i]
    pp <- if (is.null(pairs)) {
      if (nrow(kp) == 17L) .coco_skeleton_pairs else matrix(numeric(0), ncol = 2)
    } else {
      pairs
    }
    if (nrow(pp) > 0L) {
      lc <- if (is.null(limb_col)) {
        if (is.null(pairs) && nrow(kp) == 17L) coco_limb else rep(k_col, nrow(pp))
      } else if (identical(limb_col, "instance")) {
        rep(k_col, nrow(pp))
      } else {
        rep_len(as.character(limb_col), nrow(pp))
      }
      for (b in seq_len(nrow(pp))) {
        a1 <- pp[b, 1]; a2 <- pp[b, 2]
        if (a1 < 1 || a2 < 1 || a1 > nrow(kp) || a2 > nrow(kp)) next
        if (ok[a1] && ok[a2]) {
          graphics::lines(kx[c(a1, a2)], ky[c(a1, a2)], col = lc[b], lwd = lwd)
        }
      }
    }
    if (any(ok)) {
      graphics::points(kx[ok], ky[ok], pch = 21, bg = k_col, col = "white", cex = size,
                       lwd = min(1.5, max(0.3, size)))
    }
  }
  invisible(x)
}

# ---------------------------------------------------------------------------------------
# Internals
# ---------------------------------------------------------------------------------------

# Boxes, label map, contours, background image and plot parameters of a result, the
# rows selected by id / conf / class, and one color per row (all rows, so a row keeps
# its color whatever the selection). Plots the background image when asked to.
.overlay_prepare <- function(x, id, conf, class, col, rainbow, add, dots,
                             match = NULL, match_iou = 0.5, match_class = FALSE) {
  parts <- .overlay_parts(x)
  boxes <- parts$boxes
  if (!isTRUE(add) || grDevices::dev.cur() == 1L) {
    if (is.null(parts$image)) {
      cli::cli_abort(c("{.arg x} carries no image to plot.",
                       "i" = "Plot the image first ({.code plot(img)}) and call this function with {.code add = TRUE}."))
    }
    do.call(plot, c(list(as_image(parts$image)), .filter_plot_dots(dots)))
  }
  pp <- parts$plot_params
  rb <- if (!is.null(rainbow)) isTRUE(rainbow) else if (!is.null(pp$rainbow)) isTRUE(pp$rainbow) else TRUE
  if (is.null(match)) {
    sel <- .overlay_select(boxes, id = id, conf = conf, class = class)
    pal <- .overlay_colors(boxes, col = col, rainbow = rb, pp = pp)
  } else {
    # select in the reference result, then take the instances of x paired with them
    if (!is.numeric(match_iou) || length(match_iou) != 1L || !is.finite(match_iou) ||
        match_iou <= 0 || match_iou > 1) {
      cli::cli_abort("{.arg match_iou} must be a single number in (0, 1].")
    }
    ref <- .overlay_parts(match)
    ref_sel <- .overlay_select(ref$boxes, id = id, conf = conf, class = class)
    ref_of_x <- .overlay_match(boxes, ref$boxes, iou = match_iou, same_class = isTRUE(match_class))
    sel <- which(!is.na(ref_of_x) & ref_of_x %in% ref_sel)
    lost <- setdiff(ref_sel, ref_of_x)
    if (length(lost) > 0L) {
      ref_ids <- if ("id" %in% names(ref$boxes)) ref$boxes$id[lost] else lost
      rule <- paste0("box IoU >= ", match_iou, if (isTRUE(match_class)) ", same class" else "")
      what <- paste0("reference instance", if (length(ref_ids) > 1L) "s" else "")
      cli::cli_alert_info("No instance of {.arg x} overlaps {what} {.val {ref_ids}} ({rule}).")
    }
    # paired instances take the color of their reference instance
    rpp <- ref$plot_params
    rrb <- if (!is.null(rainbow)) isTRUE(rainbow) else if (!is.null(rpp$rainbow)) isTRUE(rpp$rainbow) else TRUE
    ref_pal <- .overlay_colors(ref$boxes, col = col, rainbow = rrb, pp = rpp)
    pal <- .overlay_colors(boxes, col = col, rainbow = rb, pp = pp)
    hit <- !is.na(ref_of_x)
    pal[hit] <- ref_pal[ref_of_x[hit]]
  }
  list(boxes = boxes, sel = sel, pal = pal, label_map = parts$label_map,
       contours = parts$contours, image = parts$image)
}

# The pieces of a result the overlays draw.
.overlay_parts <- function(x) {
  if (inherits(x, "image_panoptic_dl")) {
    segs <- x$segments
    if (!is.data.frame(segs)) segs <- data.frame()
    return(list(boxes = segs, label_map = .overlay_int_matrix(x$panoptic), contours = list(),
                image = x$image, plot_params = list(rainbow = TRUE)))
  }
  if (!(is.list(x) || is.data.frame(x) || inherits(x, c("Image", "image")))) {
    cli::cli_abort("{.arg x} must be a result of {.fn image_detect_dl}, {.fn image_segment_dl}, {.fn image_detect_sahi} or {.fn image_panoptic_dl}.")
  }
  comp <- tryCatch(.extract_dl_components(x), error = function(e) NULL)
  boxes <- if (!is.null(comp)) comp$boxes else NULL
  if (!is.data.frame(boxes) || !all(c("xmin", "ymin", "xmax", "ymax") %in% names(boxes))) {
    cli::cli_abort("{.arg x} has no boxes ({.field xmin}, {.field ymin}, {.field xmax}, {.field ymax}): is it a result of {.fn image_detect_dl} or {.fn image_segment_dl}?")
  }
  boxes <- as.data.frame(boxes)
  conts <- comp$contours
  # every piece of a split mask, when available (as plot.image_segment_dl() draws them)
  cparts <- attr(x, "contour_parts")
  if (is.list(cparts) && length(cparts) == length(conts)) {
    conts <- lapply(seq_along(conts), function(k) if (length(cparts[[k]]) > 1L) cparts[[k]] else conts[[k]])
  }
  lab <- comp$labels
  label_map <- if (!is.null(lab) && length(dim(lab)) >= 2L) .overlay_int_matrix(lab) else NULL
  if (!is.null(label_map) && all(label_map == 0L)) label_map <- NULL
  list(boxes = boxes, label_map = label_map, contours = if (is.null(conts)) list() else conts,
       image = comp$image, plot_params = if (is.null(attr(x, "plot_params"))) list() else attr(x, "plot_params"))
}

# One-to-one pairing of the rows of `a` with the rows of `b` by box IoU, highest IoU
# first (the greedy matching of image_compare_dl()). Returns, for each row of `a`, the
# row of `b` it is paired with, or NA.
.overlay_match <- function(a, b, iou = 0.5, same_class = FALSE) {
  na <- nrow(a)
  nb <- nrow(b)
  out <- rep(NA_integer_, na)
  if (na == 0L || nb == 0L) return(out)
  num <- function(df, col) as.numeric(df[[col]])
  ax1 <- num(a, "xmin"); ay1 <- num(a, "ymin"); ax2 <- num(a, "xmax"); ay2 <- num(a, "ymax")
  bx1 <- num(b, "xmin"); by1 <- num(b, "ymin"); bx2 <- num(b, "xmax"); by2 <- num(b, "ymax")
  iw <- pmax(0, outer(ax2, bx2, pmin) - outer(ax1, bx1, pmax))
  ih <- pmax(0, outer(ay2, by2, pmin) - outer(ay1, by1, pmax))
  inter <- iw * ih
  area_a <- pmax(0, ax2 - ax1) * pmax(0, ay2 - ay1)
  area_b <- pmax(0, bx2 - bx1) * pmax(0, by2 - by1)
  uni <- outer(area_a, area_b, "+") - inter
  m <- ifelse(uni > 0, inter / uni, 0)
  m[is.na(m)] <- 0
  if (isTRUE(same_class)) {
    la <- if ("label" %in% names(a)) tolower(trimws(as.character(a$label))) else rep("object", na)
    lb <- if ("label" %in% names(b)) tolower(trimws(as.character(b$label))) else rep("object", nb)
    m[!outer(la, lb, "==")] <- -1
  }
  repeat {
    best <- max(m)
    if (!is.finite(best) || best < iou) break
    pos <- which(m == best, arr.ind = TRUE)[1L, ]
    out[pos[1L]] <- pos[2L]
    m[pos[1L], ] <- -1
    m[, pos[2L]] <- -1
  }
  out
}

# A label image (pliman "image", EBImage Image or matrix; width x height) as an integer
# matrix of the same orientation. unclass() first: as.numeric() of an "image" rescales
# the values to 0-1.
.overlay_int_matrix <- function(m) {
  if (is.null(m)) return(NULL)
  a <- if (isS4(m)) m@.Data else unclass(m)
  d <- dim(a)
  if (length(d) >= 3L) a <- a[, , 1]
  storage.mode(a) <- "integer"
  dim(a) <- d[1:2]
  a
}

# Rows of `boxes` selected by id, score and class (indices, in row order).
.overlay_select <- function(boxes, id = NULL, conf = NULL, class = NULL) {
  n <- nrow(boxes)
  keep <- rep(TRUE, n)
  if (!is.null(id)) {
    if (!is.numeric(id)) cli::cli_abort("{.arg id} must be a numeric vector of instance ids.")
    ids <- if ("id" %in% names(boxes)) as.numeric(boxes$id) else seq_len(n)
    miss <- setdiff(id, ids)
    if (length(miss) > 0L) {
      cli::cli_alert_warning("No instance with id {.val {miss}} (ids go from {min(ids)} to {max(ids)}).")
    }
    keep <- keep & ids %in% id
  }
  if (!is.null(conf)) {
    if (!is.numeric(conf) || !length(conf) %in% 1:2 || anyNA(conf)) {
      cli::cli_abort("{.arg conf} must be one number (minimum score) or two numbers {.code c(min, max)}.")
    }
    sc_col <- intersect(c("score", "conf", "confidence"), names(boxes))
    if (length(sc_col) == 0L) {
      cli::cli_alert_warning("{.arg x} has no scores; {.arg conf} is ignored.")
    } else {
      sc <- as.numeric(boxes[[sc_col[1]]])
      ok <- if (length(conf) == 1L) sc >= conf else sc >= min(conf) & sc <= max(conf)
      keep <- keep & !is.na(ok) & ok
    }
  }
  if (!is.null(class)) {
    if (is.numeric(class)) {
      if (!"class_id" %in% names(boxes)) {
        cli::cli_abort("{.arg x} has no {.field class_id}; give {.arg class} as class names.")
      }
      keep <- keep & as.numeric(boxes$class_id) %in% class
    } else {
      lbl <- if ("label" %in% names(boxes)) tolower(as.character(boxes$label)) else rep("object", n)
      unknown <- setdiff(tolower(class), lbl)
      if (length(unknown) > 0L) {
        cli::cli_alert_warning("No instance of class {.val {unknown}}.")
      }
      keep <- keep & lbl %in% tolower(class)
    }
  }
  sel <- which(keep)
  if (length(sel) == 0L && n > 0L && (!is.null(id) || !is.null(conf) || !is.null(class))) {
    cli::cli_alert_warning("No instance matches the selection; nothing drawn.")
  }
  sel
}

# One color per row of `boxes`, as plot() of the result colors it.
.overlay_colors <- function(boxes, col = NULL, rainbow = TRUE, pp = list()) {
  n <- nrow(boxes)
  if (n == 0L) return(character(0))
  lbl <- if ("label" %in% names(boxes)) as.character(boxes$label) else rep("object", n)
  if (!is.null(col) && !is.null(names(col)) && all(nzchar(names(col)))) {
    # colors named by class; classes not named keep the default palette
    base <- .get_class_palette(labels = lbl, n = n, rainbow = rainbow, target_classes = pp$target_classes)
    hit <- match(tolower(lbl), tolower(names(col)))
    base[!is.na(hit)] <- unname(col[hit[!is.na(hit)]])
    return(base)
  }
  if (!is.null(col)) return(rep_len(as.character(col), n))
  .get_class_palette(
    labels = lbl,
    n = n,
    user_col = pp$col,
    default_col = if (!is.null(pp$col)) pp$col[1] else "#00CC66",
    rainbow = rainbow,
    target_classes = pp$target_classes
  )
}

# Mask contours, one element per row of the boxes (a matrix, or a list of matrices for
# a mask split in pieces): those the result carries, else traced from its label map
# (label value = instance id), else an empty list.
.overlay_contours <- function(ov) {
  if (length(ov$contours) > 0L) return(ov$contours)
  lm <- ov$label_map
  if (is.null(lm) || nrow(ov$boxes) == 0L) return(list())
  max_lab <- max(lm, 0L, na.rm = TRUE)
  if (max_lab < 1L) return(list())
  lm[is.na(lm) | lm < 0L] <- 0L
  main <- tryCatch(instance_contours_cpp(lm), error = function(e) NULL)
  if (is.null(main)) return(list())
  parts <- tryCatch(instance_contour_parts_cpp(lm, as.integer(max_lab), FALSE,
                                               numeric(0), numeric(0), numeric(0), numeric(0)),
                    error = function(e) NULL)
  ids <- if ("id" %in% names(ov$boxes)) as.integer(ov$boxes$id) else seq_len(nrow(ov$boxes))
  lapply(ids, function(v) {
    if (is.na(v) || v < 1L || v > max_lab) return(NULL)
    if (!is.null(parts) && length(parts[[v]]) > 1L) parts[[v]] else main[[v]]
  })
}

# Keypoints of a pose result, one data frame (keypoint, x, y, conf) per row of the boxes.
.overlay_keypoints <- function(x) {
  kp <- if (is.list(x) && !is.data.frame(x) && !is.null(x$keypoints)) x$keypoints else attr(x, "keypoints")
  if (!is.list(kp) || is.data.frame(kp)) return(list())
  kp
}

# Polygons (2-column matrices) of the selected instances, with the row each belongs to.
.overlay_polys <- function(contours, k) {
  polys <- list()
  owner <- integer(0)
  for (i in k) {
    ck <- contours[[i]]
    if (is.null(ck) || length(ck) == 0L) next
    p_list <- if (is.matrix(ck) || is.data.frame(ck)) list(ck) else if (is.list(ck)) ck else list()
    for (p in p_list) {
      p <- as.matrix(p)
      if (nrow(p) < 3L) next
      polys[[length(polys) + 1L]] <- p
      owner <- c(owner, i)
    }
  }
  list(polys = polys, owner = owner)
}

# Paints the selected instances of an instance label map (width x height, 0 =
# background, k = instance with id k) as a semi-transparent raster over the image.
# Fast path: a nativeRaster (one packed integer per pixel; the device skips parsing
# millions of colour strings), cropped to the region the selected masks cover, and
# subsampled to the device resolution (with 2x headroom) on bitmap devices.
.overlay_paint_label_map <- function(label_map, boxes, sel, pal, alpha) {
  w <- nrow(label_map)
  h <- ncol(label_map)
  if (length(sel) == 0L || alpha <= 0) return(invisible(NULL))
  ids <- if ("id" %in% names(boxes)) as.integer(boxes$id) else seq_len(nrow(boxes))
  max_lab <- max(label_map, 0L, na.rm = TRUE)
  if (max_lab < 1L) return(invisible(NULL))
  # lookup: label value -> packed colour (0 = transparent, background and unselected)
  lut <- integer(max_lab + 1L)
  lab_val <- ids[sel]
  ok <- !is.na(lab_val) & lab_val >= 1L & lab_val <= max_lab
  if (!any(ok)) return(invisible(NULL))
  lut[lab_val[ok] + 1L] <- .overlay_pack_colors(pal[sel][ok], alpha)
  lm <- label_map
  if (anyNA(lm) || any(lm < 0L)) lm[is.na(lm) | lm < 0L] <- 0L

  # region covered by the selected masks
  on <- lut != 0L
  hit <- on[lm + 1L]
  dim(hit) <- c(w, h)
  xs <- which(.rowSums(hit, w, h) > 0)
  if (length(xs) == 0L) return(invisible(NULL))
  ys <- which(.colSums(hit, w, h) > 0)
  x0 <- xs[1L]; x1 <- xs[length(xs)]
  y0 <- ys[1L]; y1 <- ys[length(ys)]

  # one raster pixel per `step` image pixels when the device shows fewer pixels
  step <- .overlay_raster_step(x1 - x0 + 1L, y1 - y0 + 1L, x0 - 0.5, x1 + 0.5, y0 - 0.5, y1 + 0.5)
  rx <- seq.int(x0, x1, by = step)
  ry <- seq.int(y0, y1, by = step)
  sub <- lm[rx, ry, drop = FALSE]
  # a nativeRaster is stored row by row (height x width): the column-major order of a
  # width x height matrix is exactly that order, so no transpose is needed
  ras <- lut[sub + 1L]
  dim(ras) <- c(length(ry), length(rx))
  class(ras) <- "nativeRaster"
  attr(ras, "channels") <- 4L
  graphics::rasterImage(ras,
                        xleft = x0 - 0.5, ybottom = min(y0 - 0.5 + length(ry) * step, y1 + 0.5),
                        xright = min(x0 - 0.5 + length(rx) * step, x1 + 0.5), ytop = y0 - 0.5,
                        interpolate = FALSE)
  invisible(NULL)
}

# Colours with opacity `alpha` packed as nativeRaster integers (0xAABBGGRR).
.overlay_pack_colors <- function(cols, alpha) {
  m <- grDevices::col2rgb(cols)
  a <- round(max(0, min(1, alpha)) * 255)
  v <- m[1L, ] + m[2L, ] * 256 + m[3L, ] * 65536 + a * 16777216
  v[v >= 2^31] <- v[v >= 2^31] - 2^32
  v <- as.integer(v)
  v[v == 0L] <- 1L # pure transparent black would read as "not selected"
  v
}

# Subsampling step for a raster of nx x ny image pixels spanning the given user extent:
# the number of image pixels per device pixel, halved (2x headroom for high-density
# screens), on bitmap devices only; 1 on vector devices (PDF, SVG, PostScript), which
# keep the full resolution.
.overlay_raster_step <- function(nx, ny, xl, xr, yb, yt) {
  dev <- tolower(names(grDevices::dev.cur()))
  vector_dev <- grepl("pdf|svg|postscript|xfig|pictex|quartz_off_screen", dev)
  if (vector_dev) return(1L)
  dw <- tryCatch(abs(diff(graphics::grconvertX(c(xl, xr), "user", "device"))), error = function(e) NA)
  dh <- tryCatch(abs(diff(graphics::grconvertY(c(yb, yt), "user", "device"))), error = function(e) NA)
  if (!is.finite(dw) || !is.finite(dh) || dw <= 0 || dh <= 0) return(1L)
  max(1L, as.integer(floor(min(nx / dw, ny / dh) / 2)))
}
