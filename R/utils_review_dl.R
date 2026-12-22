#' Review and correct deep-learning detections, tile by tile
#'
#' @description
#' Opens the result of [image_detect_dl()], [image_detect_sahi()], [image_segment_dl()] or
#' [image_segment_sahi()] in an interactive editor in which each detected object is shown as
#' a point. Clicking a point marks it as a false positive; clicking where an object was
#' missed adds it. Large images (e.g. mosaics from [video_mosaic()]) are split into tiles
#' that are reviewed one after the other, each enlarged and with some context around it.
#' The corrected result is the reference count, and the function returns precision,
#' recall, F1 and the counting error of the model, also for several confidence thresholds.
#'
#' @details
#' **Clicks in a tile** (continuous, until `<Esc>`, the Finish button of the RStudio Plots
#' pane, or a right-click in a separate window):
#' \itemize{
#'   \item click a detection (cyan point) to mark it as a false positive (red X); click it
#'     again to undo;
#'   \item click an object without a point to add it as a missed object (yellow point);
#'   \item click a yellow point to delete it.
#' }
#' An object belongs to the tile that contains its center (the red dashed lines). Objects
#' already decided in other tiles are shown in green, and detections of neighbouring tiles
#' not yet reviewed as red hollow circles, so that objects on a tile border are not counted
#' twice.
#'
#' **Navigation.** The arrows drawn at the left and right edges of the plot accept the
#' tile and go to the previous or the next tile; `<Esc>` (or the Finish button of the
#' RStudio Plots pane) accepts it and goes to the next tile not reviewed. A click above
#' or below the image (e.g. on the title) asks in the console for one of these actions
#' (with `confirm = TRUE`, every `<Esc>` asks):
#' \itemize{
#'   \item `[Enter]` / `n`: accept the tile and go to the next tile not reviewed;
#'   \item `p`: accept and go to the previous tile;
#'   \item `e`: keep editing the tile;
#'   \item `r`: reset the tile (undo all its changes);
#'   \item `goto <k>` (or `g <k>`): accept and jump to tile `k`;
#'   \item `s`: skip the tile, leaving it unreviewed;
#'   \item `class <name>`: class given to the objects added from now on;
#'   \item `q`: accept and finish;
#'   \item `abort`: finish without saving the current tile;
#'   \item `?`: show this list.
#' }
#'
#' **Blind tiles.** In the tiles given in `blind`, the detections are hidden and every
#' object is clicked. The clicks are then paired with the detections (one to one, nearest
#' first, within half the larger side of the box). Comparing precision and recall in blind
#' and in edited tiles shows whether the review was biased towards accepting what the model
#' marked (anchoring). Blind tiles are reviewed first.
#'
#' **Resuming.** With `file`, the decisions are saved after each accepted tile and a later
#' call with the same `x` and `file` continues from the first tile not reviewed. A returned
#' `image_review_dl` object can also be passed again as `x` to continue the review.
#'
#' **Thresholds.** Detections whose confidence is below a threshold are dropped; if they
#' were true positives they become missed objects. Running the detection with a lower
#' `conf_threshold` than the one to be reported (e.g. `0.5`) therefore gives, from a
#' single review, the metrics for every threshold above it.
#'
#' Added objects are points (no box or mask), so the corrected result serves for counting
#' and for the detection metrics, not for training. To edit boxes and masks of a training
#' dataset, use [yolo_dataset_review()].
#'
#' @param x The result of [image_detect_dl()], [image_detect_sahi()], [image_segment_dl()]
#'   or [image_segment_sahi()] for one image, or an `image_review_dl` object to continue a
#'   review.
#' @param img The analysed image (an `image` object or a file path). Only needed when `x`
#'   carries no image (e.g. when it was created with `attach_image = FALSE`).
#' @param ncol,nrow Number of tile columns and rows. By default, `ncol` gives tiles about
#'   `tile_size` pixels wide and `nrow` tiles up to about `2 * tile_size` pixels tall, so a
#'   long mosaic is split into full-height vertical strips. Use `ncol = 1, nrow = 1` to
#'   review the whole image at once.
#' @param tile_size Approximate tile width in pixels, used when `ncol`/`nrow` are `NULL`
#'   (default `600`).
#' @param margin Context shown around a tile, as a fraction of the tile size (default
#'   `0.25`).
#' @param blind Integer vector of tiles reviewed blind (see Details). Defaults to `NULL`.
#' @param tiles Integer vector of the tiles to review (default `NULL`: all tiles, starting
#'   from the first one not reviewed). Use it to revisit tiles already accepted.
#' @param remove Integer vector of detections (row numbers of `x`) to mark as false
#'   positives without clicking. In a non-interactive call, `remove` and `add` are taken
#'   as the complete review of the image.
#' @param add A `data.frame` with columns `x`, `y` (pixels) and, optionally, `class`, of
#'   missed objects to add without clicking.
#' @param class Class of the added objects. Defaults to the most frequent class of `x`.
#' @param file Optional `.rds` file where the decisions are saved after each tile, to
#'   continue the review later (see Details).
#' @param resume Logical. If `TRUE` (default) and `file` exists, continues the review
#'   saved in it. Use `FALSE` to start over (the file is overwritten).
#' @param thresholds Numeric vector of confidence thresholds for the metrics table.
#'   Defaults to steps of `0.05` from the lowest confidence in `x` to `0.95`.
#' @param interactive Logical. Whether to open the interactive editor. Defaults to
#'   [base::interactive()].
#' @param new_window Logical. If `FALSE` (default), the tiles are drawn in the current
#'   graphics device (the Plots pane in RStudio); end each tile with `<Esc>` or the
#'   **Finish** button of the pane. If `TRUE`, a separate graphics window is opened
#'   (outside RStudio), sized by `window`; there, end each tile with `<Esc>` or a
#'   right-click on the window.
#' @param confirm Logical. If `FALSE` (default), `<Esc>` accepts the tile and opens the
#'   next one at once; a click above the image (e.g. on the title) gives the other
#'   actions in the console. If `TRUE`, every `<Esc>` asks in the console what to do.
#' @param window Maximum size of the separate window, in inches (width, height), used
#'   when `new_window = TRUE`.
#' @param point_cex Size of the points in the editor (default `1.8`).
#' @param show_box Logical. Draw the boxes of the detections in the editor (default
#'   `FALSE`).
#' @param show_mask Logical. Draw the mask contours, when `x` has them (default `TRUE`).
#' @param trim_border Logical. Excludes the black border of mosaics from the tiles
#'   (default `TRUE`).
#' @param col_det,col_add,col_fp Colors of the detections, of the added objects and of
#'   the false positives.
#' @param col_done,col_next Colors, in the editor, of the objects of tiles already
#'   reviewed (filled points, default green) and of the detections of tiles still to be
#'   reviewed (hollow circles, default red).
#' @param output Optional file path to save the image with the reviewed points (as drawn
#'   by [plot.image_review_dl()]); the format follows the extension (`png`, `jpg`, `tif`,
#'   `pdf`, `svg`, ...).
#' @param verbose Logical. Show messages (default `TRUE`).
#'
#' @return An object of class `image_review_dl`, a list with:
#'   \item{points}{`data.frame` with one row per object: `id` (row of `x`, `NA` for added
#'     objects), `x`, `y`, `class`, `score`, `tile`, `mode` (`"edit"` or `"blind"`) and
#'     `status`: `"TP"` (detection confirmed), `"FP"` (false positive), `"FN"` (missed
#'     object, added) or `"pending"` (detection in a tile not reviewed).}
#'   \item{metrics}{`data.frame` with TP, FP, FN, the automatic and the reference counts,
#'     the error, precision, recall and F1 over the reviewed tiles, overall and by mode.}
#'   \item{by_class}{The same metrics by class.}
#'   \item{tiles}{The same metrics by tile.}
#'   \item{thresholds}{The same metrics by confidence threshold.}
#'   \item{counts}{Corrected counts by class (TP + FN in reviewed tiles, plus the
#'     detections of tiles not reviewed).}
#'   \item{state}{Data used to continue the review.}
#'   The image is kept in `attr(, "image")`.
#'
#' @seealso [yolo_dataset_review()] to edit the annotations of a training dataset,
#'   [pick_count()] to count objects by clicking.
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' farm <- image_pliman("farm.jpg")
#' det <- image_detect_sahi(farm, model = "yolo26n", conf_threshold = 0.3, plot = FALSE)
#'
#' # Review the whole image at once
#' rev <- image_review_dl(det, ncol = 1, nrow = 1)
#' rev
#' rev$thresholds
#' plot(rev)
#'
#' # A long mosaic, in vertical strips, saving the progress to continue later,
#' # with two blind strips to check for anchoring bias
#' # rev <- image_review_dl(det_mosaic, blind = c(4, 9), file = "review.rds")
image_review_dl <- function(x,
                            img = NULL,
                            ncol = NULL,
                            nrow = NULL,
                            tile_size = 600,
                            margin = 0.25,
                            blind = NULL,
                            tiles = NULL,
                            remove = NULL,
                            add = NULL,
                            class = NULL,
                            file = NULL,
                            resume = TRUE,
                            thresholds = NULL,
                            interactive = base::interactive(),
                            window = c(9, 10),
                            new_window = FALSE,
                            confirm = FALSE,
                            point_cex = 1.8,
                            show_box = FALSE,
                            show_mask = TRUE,
                            trim_border = TRUE,
                            col_det = "#00E5FF",
                            col_add = "#FFE600",
                            col_fp = "#FF1744",
                            col_done = "#00E676",
                            col_next = "#FF1744",
                            output = NULL,
                            verbose = TRUE) {
  .fix_path_args()
  # ------------------------------------------------------------------ input
  if (inherits(x, "image_review_dl")) {
    st0 <- x$state
    im <- if (!is.null(img)) .review_as_image(img) else attr(x, "image")
    obj <- st0$objects
    conts <- st0$contours
    grid <- st0$grid
    decisions <- st0$tiles
    if (is.null(blind)) blind <- st0$blind
  } else {
    ext <- .review_extract(x, img)
    im <- ext$image
    obj <- ext$objects
    conts <- ext$contours
    grid <- .review_grid(im, ncol, nrow, tile_size, trim_border)
    decisions <- list()
  }
  if (is.null(im)) {
    cli::cli_abort("{.arg x} carries no image: pass it in {.arg img}.")
  }
  n_tiles <- grid$ncol * grid$nrow
  obj$tile <- .review_tile_of(obj$x, obj$y, grid)
  signature <- c(W = grid$W, H = grid$H, n = nrow(obj), ncol = grid$ncol, nrow = grid$nrow,
                 sx = round(sum(obj$x)))

  if (!is.null(file) && file.exists(file) && isTRUE(resume) && !inherits(x, "image_review_dl")) {
    saved <- readRDS(file)
    if (!identical(saved$signature, signature)) {
      cli::cli_abort(c("{.file {file}} was saved for another image, detection or tile grid.",
                       "i" = "Use another {.arg file}, or {.code resume = FALSE} to start over."))
    }
    decisions <- saved$tiles
    if (is.null(blind)) blind <- saved$blind
    if (isTRUE(verbose)) {
      cli::cli_alert_info("Continuing the review saved in {.file {file}} ({length(decisions)} of {n_tiles} tile{?s} done).")
    }
  }
  blind <- intersect(as.integer(blind), seq_len(n_tiles))

  if (is.null(class)) {
    class <- if (nrow(obj)) names(sort(table(obj$class), decreasing = TRUE))[1] else "object"
  }
  add <- .review_check_add(add, class)
  if (!is.null(remove)) {
    remove <- as.integer(remove)
    bad <- remove[!remove %in% obj$id]
    if (length(bad)) cli::cli_abort("{.arg remove} has detections not in {.arg x}: {bad}.")
  }

  st <- new.env()
  st$tiles <- decisions
  save_state <- function() {
    if (!is.null(file)) {
      saveRDS(list(signature = signature, grid = grid, blind = blind, tiles = st$tiles), file)
    }
  }

  # ------------------------------------------------------------------ programmatic review
  if (!isTRUE(interactive) && (!is.null(remove) || !is.null(add))) {
    for (k in seq_len(n_tiles)) {
      mine <- .review_free(obj, st$tiles, k, k)
      fn <- if (is.null(add)) .review_empty_fn() else add[.review_tile_of(add$x, add$y, grid) == k, , drop = FALSE]
      st$tiles[[as.character(k)]] <- list(mode = "edit", tp = setdiff(mine, remove),
                                          fp = intersect(mine, remove), fn = fn)
    }
    save_state()
  }

  # ------------------------------------------------------------------ interactive review
  if (isTRUE(interactive)) {
    ord <- if (!is.null(tiles)) {
      intersect(as.integer(tiles), seq_len(n_tiles))
    } else {
      c(blind, setdiff(seq_len(n_tiles), blind))
    }
    done <- function() as.integer(names(st$tiles))
    pos <- if (!is.null(tiles)) 1L else match(setdiff(ord, done())[1], ord)
    if (!length(ord) || is.na(pos)) {
      if (isTRUE(verbose)) {
        cli::cli_alert_success("All {n_tiles} tile{?s} already reviewed. Use {.arg tiles} to revisit some of them.")
      }
    } else {
      .review_session(st, ord, pos, obj, conts, im, grid, blind, remove, add, class,
                      margin, window, new_window, confirm, point_cex, show_box, show_mask,
                      col_det, col_add, col_fp, col_done, col_next, save_state, verbose)
    }
  }

  # ------------------------------------------------------------------ results
  res <- .review_results(obj, st$tiles, grid, thresholds)
  res$state <- list(objects = obj, contours = conts, grid = grid, blind = blind, tiles = st$tiles)
  class(res) <- c("image_review_dl", "list")
  attr(res, "image") <- im
  attr(res, "colors") <- c(det = col_det, add = col_add, fp = col_fp)

  if (!is.null(output)) .save_dl_result(res, output, verbose = verbose)
  if (isTRUE(verbose)) print(res)
  invisible(res)
}


# ------------------------------------------------------------------ helpers

.review_as_image <- function(img) {
  if (is.character(img)) image_import(img) else img
}

# Objects (one row per detection), contours and image of a detection/segmentation result.
.review_extract <- function(x, img) {
  if (is.data.frame(x)) {
    bx <- x
  } else if (inherits(x, "image_segment_dl") || is.list(x)) {
    bx <- attr(x, "results")
    if (is.null(bx) || !is.data.frame(bx)) bx <- x$results
  } else {
    bx <- NULL
  }
  if (is.null(bx) || !is.data.frame(bx) || !all(c("xmin", "ymin", "xmax", "ymax") %in% names(bx))) {
    cli::cli_abort(c("{.arg x} must be the result of {.fn image_detect_dl}, {.fn image_detect_sahi}, {.fn image_segment_dl} or {.fn image_segment_sahi} for one image.",
                     "i" = "For a list of images, review one element at a time."))
  }
  im <- if (!is.null(img)) .review_as_image(img) else attr(x, "image")
  bx <- as.data.frame(bx)
  n <- nrow(bx)
  cen <- attr(x, "centroids")
  if (is.data.frame(cen) && nrow(cen) == n && all(c("x", "y") %in% names(cen))) {
    cx <- cen$x; cy <- cen$y
  } else if (all(c("cx", "cy") %in% names(bx))) {
    cx <- bx$cx; cy <- bx$cy
  } else {
    cx <- (bx$xmin + bx$xmax) / 2; cy <- (bx$ymin + bx$ymax) / 2
  }
  score <- if ("score" %in% names(bx)) bx$score else if ("conf" %in% names(bx)) bx$conf else rep(1, n)
  cls <- if ("class_name" %in% names(bx)) bx$class_name else if ("label" %in% names(bx)) bx$label else rep("object", n)
  obj <- data.frame(id = seq_len(n), x = as.numeric(cx), y = as.numeric(cy),
                    w = as.numeric(bx$xmax - bx$xmin), h = as.numeric(bx$ymax - bx$ymin),
                    xmin = as.numeric(bx$xmin), ymin = as.numeric(bx$ymin),
                    xmax = as.numeric(bx$xmax), ymax = as.numeric(bx$ymax),
                    class = as.character(cls), score = as.numeric(score),
                    stringsAsFactors = FALSE)
  conts <- attr(x, "contours")
  if (is.null(conts) && is.list(x) && !is.data.frame(x)) conts <- x$contours
  if (!is.list(conts) || length(conts) != n) conts <- NULL
  if (!is.null(im)) {
    if (n && (max(obj$xmax) > dim(im)[1] + 1 || max(obj$ymax) > dim(im)[2] + 1)) {
      cli::cli_abort("The detections do not fit in the image ({dim(im)[1]} x {dim(im)[2]} px): is {.arg img} the analysed image?")
    }
  }
  list(objects = obj, contours = conts, image = im)
}

.review_empty_fn <- function() {
  data.frame(x = numeric(0), y = numeric(0), class = character(0), stringsAsFactors = FALSE)
}

.review_check_add <- function(add, class) {
  if (is.null(add)) return(NULL)
  if (!is.data.frame(add) || !all(c("x", "y") %in% names(add))) {
    cli::cli_abort("{.arg add} must be a {.cls data.frame} with columns {.field x} and {.field y}.")
  }
  data.frame(x = as.numeric(add$x), y = as.numeric(add$y),
             class = if ("class" %in% names(add)) as.character(add$class) else class,
             stringsAsFactors = FALSE)
}

# Region without the black border of a mosaic (x0, x1, y0, y1).
.review_trim <- function(im, thr = 0.06) {
  a <- unclass(im)
  d <- dim(a)
  nch <- if (length(d) == 3L) min(d[3], 3L) else 1L
  lum <- 0
  for (k in seq_len(nch)) {
    v <- if (length(d) == 3L) a[, , k] else a
    v <- if (is.raw(v)) as.integer(v) / 255 else as.numeric(v)
    lum <- lum + v
  }
  lum <- lum / nch
  if (max(lum, na.rm = TRUE) > 1.5) lum <- lum / 255
  dim(lum) <- d[1:2]
  lit <- lum > thr
  xs <- which(rowMeans(lit) > 0.02)
  ys <- which(colMeans(lit) > 0.02)
  if (!length(xs) || !length(ys)) return(c(1, d[1], 1, d[2]))
  c(max(1, min(xs) - 5), min(d[1], max(xs) + 5), max(1, min(ys) - 5), min(d[2], max(ys) + 5))
}

.review_grid <- function(im, ncol, nrow, tile_size, trim_border) {
  W <- dim(im)[1]; H <- dim(im)[2]   # EBImage: dim[1] is the width
  roi <- if (isTRUE(trim_border)) .review_trim(im) else c(1, W, 1, H)
  rw <- roi[2] - roi[1] + 1; rh <- roi[4] - roi[3] + 1
  if (is.null(nrow)) nrow <- max(1L, round(rh / (2 * tile_size)))
  if (is.null(ncol)) ncol <- max(1L, round(rw / tile_size))
  ncol <- as.integer(ncol); nrow <- as.integer(nrow)
  list(W = W, H = H, roi = roi, ncol = ncol, nrow = nrow,
       xb = round(seq(roi[1], roi[2] + 1, length.out = ncol + 1)),
       yb = round(seq(roi[3], roi[4] + 1, length.out = nrow + 1)))
}

.review_tile_of <- function(x, y, grid) {
  if (!length(x)) return(integer(0))
  cc <- pmin(pmax(findInterval(x, grid$xb), 1L), grid$ncol)
  rr <- pmin(pmax(findInterval(y, grid$yb), 1L), grid$nrow)
  as.integer((rr - 1L) * grid$ncol + cc)
}

.review_tile_box <- function(k, grid) {
  rr <- (k - 1L) %/% grid$ncol + 1L
  cc <- (k - 1L) %% grid$ncol + 1L
  c(x0 = grid$xb[cc], x1 = grid$xb[cc + 1] - 1, y0 = grid$yb[rr], y1 = grid$yb[rr + 1] - 1)
}

# Detections of tile `k` (by center) not decided in another tile.
.review_free <- function(obj, tiles, k, except = k) {
  others <- tiles[setdiff(names(tiles), as.character(except))]
  taken <- unique(unlist(lapply(others, function(z) c(z$tp, z$fp))))
  setdiff(obj$id[obj$tile == k], taken)
}

# One-to-one pairing of clicks and detections, nearest pairs first.
.review_pair <- function(cx, cy, obj, ids) {
  out <- rep(NA_integer_, length(cx))
  if (!length(cx) || !length(ids)) return(out)
  ox <- obj$x[match(ids, obj$id)]; oy <- obj$y[match(ids, obj$id)]
  rad <- 0.5 * pmax(obj$w, obj$h)[match(ids, obj$id)]
  dist <- sqrt(outer(cx, ox, "-")^2 + outer(cy, oy, "-")^2)
  dist[sweep(dist, 2, rad, ">")] <- Inf
  used <- integer(0)
  for (o in order(dist)) {
    if (!is.finite(dist[o])) break
    i <- (o - 1L) %% length(cx) + 1L
    j <- (o - 1L) %/% length(cx) + 1L
    if (is.na(out[i]) && !(ids[j] %in% used)) {
      out[i] <- ids[j]
      used <- c(used, ids[j])
    }
  }
  out
}

# Decision of a blind tile: detections paired with a click are TP, unpaired detections
# of the tile are FP, unpaired clicks are FN. Detections of a neighbouring tile close to
# the border may pair with a click, so that an object on the border is not counted twice.
.review_resolve_blind <- function(k, clicks, obj, tiles, grid) {
  others <- tiles[setdiff(names(tiles), as.character(k))]
  taken <- unique(unlist(lapply(others, function(z) c(z$tp, z$fp))))
  free <- setdiff(obj$id, taken)
  b <- .review_tile_box(k, grid)
  tol <- if (nrow(obj)) stats::median(pmax(obj$w, obj$h)) / 2 else 0
  fi <- match(free, obj$id)
  cand <- free[obj$x[fi] >= b["x0"] - tol & obj$x[fi] <= b["x1"] + tol &
                 obj$y[fi] >= b["y0"] - tol & obj$y[fi] <= b["y1"] + tol]
  pr <- .review_pair(clicks$x, clicks$y, obj, cand)
  tp <- pr[!is.na(pr)]
  own <- cand[obj$tile[match(cand, obj$id)] == k]
  list(mode = "blind", tp = tp, fp = setdiff(own, tp),
       fn = clicks[is.na(pr), , drop = FALSE], clicks = clicks)
}

.review_menu <- function() {
  cli::cli_bullets(c(
    "*" = paste0(cli::col_green("[Enter] / n"), ": accept the tile and go to the NEXT tile not reviewed"),
    "*" = paste0(cli::col_green("p"), ": accept and go to the PREVIOUS tile"),
    "*" = paste0(cli::col_green("e"), ": keep editing this tile"),
    "*" = paste0(cli::col_green("r"), ": reset this tile (undo its changes)"),
    "*" = paste0(cli::col_green("goto <k>"), ": accept and jump to tile k"),
    "*" = paste0(cli::col_green("s"), ": skip this tile (leave it unreviewed)"),
    "*" = paste0(cli::col_green("class <name>"), ": class of the objects added from now on"),
    "*" = paste0(cli::col_green("q"), ": accept and finish"),
    "*" = paste0(cli::col_red("abort"), ": finish without saving this tile"),
    "*" = paste0(cli::col_green("?"), ": show this list")
  ))
}

.review_session <- function(st, ord, pos, obj, conts, im, grid, blind, remove, add, class,
                            margin, window, new_window, confirm, point_cex, show_box, show_mask,
                            col_det, col_add, col_fp, col_done, col_next, save_state, verbose) {
  n_tiles <- grid$ncol * grid$nrow
  W <- grid$W; H <- grid$H
  rad_det <- 0.45 * pmin(obj$w, obj$h)
  rad_add <- 0.30 * (if (nrow(obj)) stats::median(pmin(obj$w, obj$h)) else 20)
  # window with the aspect of the (largest) tile plus its context
  tw <- max(diff(grid$xb)) * (1 + 2 * margin)
  th <- max(diff(grid$yb)) * (1 + if (grid$nrow > 1) 2 * margin else 0)
  asp <- tw / th
  win_w <- min(window[1], (window[2] - 0.5) * asp)
  win_h <- win_w / asp + 0.5
  if (isTRUE(new_window)) {
    grDevices::dev.new(width = win_w, height = win_h, noRStudioGD = TRUE)
    dev <- grDevices::dev.cur()
    on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  }
  op <- graphics::par(mar = graphics::par("mar"))
  on.exit(try(graphics::par(op), silent = TRUE), add = TRUE)

  if (isTRUE(verbose)) {
    cli::cli_alert_info("{n_tiles} tile{?s} ({grid$ncol} x {grid$nrow}); {length(st$tiles)} already reviewed.")
    cli::cli_bullets(c(
      "*" = "Click a cyan point to mark it as a false positive (red X); click again to undo.",
      "*" = "Click an object without a point to add it (yellow); click a yellow point to delete it.",
      "*" = if (isTRUE(confirm)) {
        "When the tile is done, press <Esc> (or {.strong Finish} in the RStudio Plots pane), then choose in the console:"
      } else {
        "Click the arrows at the left/right edges to go to the previous/next tile (<Esc> or {.strong Finish} also goes to the next one). For the other actions, click above the image (on the title) and choose in the console:"
      }
    ))
    .review_menu()
  }

  finished <- FALSE
  tryCatch({
    while (!finished) {
      k <- ord[pos]
      is_blind <- k %in% blind
      b <- .review_tile_box(k, grid)
      mx <- round(margin * (b["x1"] - b["x0"] + 1))
      my <- if (grid$nrow > 1) round(margin * (b["y1"] - b["y0"] + 1)) else 0
      v0 <- max(grid$roi[1], b["x0"] - mx); v1 <- min(grid$roi[2], b["x1"] + mx)
      w0 <- max(grid$roi[3], b["y0"] - my); w1 <- min(grid$roi[4], b["y1"] + my)
      crop <- if (length(dim(im)) == 3L) im[v0:v1, w0:w1, , drop = FALSE] else im[v0:v1, w0:w1, drop = FALSE]
      class(crop) <- class(im)
      ex <- function(v) v - v0 + 1
      ey <- function(v) v - w0 + 1

      mine <- if (is_blind) integer(0) else .review_free(obj, st$tiles, k)
      prev <- st$tiles[[as.character(k)]]
      init <- function() {
        if (!is.null(prev)) {
          list(fp = intersect(prev$fp, mine),
               fn = if (is_blind) prev$clicks[, c("x", "y", "class"), drop = FALSE] else prev$fn)
        } else {
          fn0 <- if (!is.null(add) && !is_blind) add[.review_tile_of(add$x, add$y, grid) == k, , drop = FALSE] else NULL
          list(fp = if (!is.null(remove)) intersect(mine, remove) else integer(0),
               fn = if (is.null(fn0)) .review_empty_fn() else fn0)
        }
      }
      cur <- init()
      if (isTRUE(verbose)) {
        cli::cli_rule(left = if (is_blind) {
          sprintf("Tile %d of %d | BLIND: detections hidden, click EVERY object", k, n_tiles)
        } else {
          sprintf("Tile %d of %d | %d detection%s", k, n_tiles, length(mine), if (length(mine) == 1) "" else "s")
        })
      }

      draw <- function() {
        plot(crop, mar = c(0, 2.6, 3, 2.6))
        graphics::rect(ex(b["x0"]), ey(b["y0"]), ex(b["x1"] + 1), ey(b["y1"] + 1),
                       border = "red", lwd = 2, lty = 2)
        # other tiles: decided objects in grey, pending detections as hollow circles
        others <- st$tiles[setdiff(names(st$tiles), as.character(k))]
        tp_o <- unique(unlist(lapply(others, `[[`, "tp")))
        fp_o <- unique(unlist(lapply(others, `[[`, "fp")))
        fn_o <- do.call(rbind, lapply(others, function(z) z$fn[, c("x", "y"), drop = FALSE]))
        gx <- c(obj$x[match(tp_o, obj$id)], fn_o$x); gy <- c(obj$y[match(tp_o, obj$id)], fn_o$y)
        sel <- gx >= v0 & gx <= v1 & gy >= w0 & gy <= w1
        if (any(sel)) graphics::points(ex(gx[sel]), ey(gy[sel]), pch = 21, cex = point_cex, bg = col_done, col = "black")
        if (!is_blind) {
          pend <- setdiff(obj$id[obj$tile != k], c(tp_o, fp_o))
          pidx <- match(pend, obj$id)
          sel <- obj$x[pidx] >= v0 & obj$x[pidx] <= v1 & obj$y[pidx] >= w0 & obj$y[pidx] <= w1
          if (any(sel)) graphics::points(ex(obj$x[pidx[sel]]), ey(obj$y[pidx[sel]]), pch = 1, cex = point_cex, lwd = 2, col = col_next)
        }
        mi <- match(mine, obj$id)
        is_fp <- mine %in% cur$fp
        if (isTRUE(show_mask) && !is.null(conts) && length(mine)) {
          for (j in seq_along(mine)) {
            ck <- conts[[mi[j]]]
            pl <- if (is.matrix(ck)) list(ck) else if (is.list(ck)) ck else list()
            for (p in pl) {
              if (is.matrix(p) && nrow(p) >= 3) {
                graphics::polygon(ex(p[, 1]), ey(p[, 2]), border = if (is_fp[j]) col_fp else col_det, lwd = 1.2)
              }
            }
          }
        }
        if (isTRUE(show_box) && length(mine)) {
          graphics::rect(ex(obj$xmin[mi]), ey(obj$ymin[mi]), ex(obj$xmax[mi]), ey(obj$ymax[mi]),
                         border = ifelse(is_fp, col_fp, col_det), lwd = 1.2)
        }
        if (any(!is_fp)) {
          graphics::points(ex(obj$x[mi[!is_fp]]), ey(obj$y[mi[!is_fp]]), pch = 21, cex = point_cex,
                           lwd = 1.5, bg = col_det, col = "black")
        }
        if (any(is_fp)) {
          graphics::points(ex(obj$x[mi[is_fp]]), ey(obj$y[mi[is_fp]]), pch = 4, cex = 1.5 * point_cex,
                           lwd = 4, col = col_fp)
        }
        if (nrow(cur$fn)) {
          graphics::points(ex(cur$fn$x), ey(cur$fn$y), pch = 21, cex = point_cex, lwd = 1.5, bg = col_add, col = "black")
        }
        graphics::mtext(sprintf("Tile %d/%d%s", k, n_tiles, if (is_blind) " BLIND" else ""),
                        side = 3, line = 1.6, font = 2, cex = 0.9)
        # navigation arrows at the left and right edges of the device (clicks there move)
        uy <- graphics::grconvertY(c(0.5, 0.57), "ndc", "user")
        hh <- abs(diff(uy)); yc <- mean(graphics::grconvertY(c(0, 1), "nfc", "user"))
        aw <- abs(diff(graphics::grconvertX(c(0, 0.028), "ndc", "user")))
        gap <- 0.25 * aw
        arrow_btn <- function(xo, xi, label, active) {
          graphics::polygon(c(xo, xi, xi), c(yc, yc - hh, yc + hh), xpd = NA, border = "white", lwd = 2,
                            col = if (active) "#212121D9" else "#9E9E9E80")
          graphics::text(mean(c(xo, xi)), yc + 1.35 * hh, label, xpd = NA, cex = 0.8, font = 2,
                         col = if (active) "#212121" else "#9E9E9E")
        }
        # next to the image: tip outwards, base just off the image border
        arrow_btn(0.5 - gap - aw, 0.5 - gap, "prev", pos > 1L)
        arrow_btn(cw + 0.5 + gap + aw, cw + 0.5 + gap, if (pos < length(ord)) "next" else "end", TRUE)
        nav <- if (isTRUE(confirm)) "Esc: options" else "arrows or Esc: next/prev tile | click above the image: options"
        graphics::mtext(if (is_blind) sprintf("click EVERY object | clicks: %d | %s", nrow(cur$fn), nav)
                        else sprintf("detections: %d | false: %d | added: %d | %s",
                                     length(mine), sum(is_fp), nrow(cur$fn), nav),
                        side = 3, line = 0.4, cex = 0.8)
      }

      cw <- dim(crop)[1]; ch <- dim(crop)[2]
      edit <- function() {
        draw()
        repeat {
          p <- graphics::locator(1)
          if (is.null(p)) return("done")
          if (p$x < 0.5) return("prev")
          if (p$x > cw + 0.5) return("fwd")
          if (p$y < 0.5 || p$y > ch + 0.5) return("menu")
          gx <- p$x + v0 - 1; gy <- p$y + w0 - 1
          if (nrow(cur$fn)) {
            dd <- sqrt((cur$fn$x - gx)^2 + (cur$fn$y - gy)^2)
            if (min(dd) < rad_add) {
              cur$fn <<- cur$fn[-which.min(dd), , drop = FALSE]
              draw(); next
            }
          }
          if (length(mine)) {
            mi <- match(mine, obj$id)
            dd <- sqrt((obj$x[mi] - gx)^2 + (obj$y[mi] - gy)^2)
            j <- which.min(dd)
            if (dd[j] < rad_det[mi[j]]) {
              cur$fp <<- if (mine[j] %in% cur$fp) setdiff(cur$fp, mine[j]) else c(cur$fp, mine[j])
              draw(); next
            }
          }
          cur$fn <<- rbind(cur$fn, data.frame(x = gx, y = gy, class = class, stringsAsFactors = FALSE))
          draw()
        }
      }

      decision <- function() {
        if (is_blind) {
          .review_resolve_blind(k, cur$fn, obj, st$tiles, grid)
        } else {
          list(mode = "edit", tp = setdiff(mine, cur$fp), fp = cur$fp, fn = cur$fn)
        }
      }
      accept <- function() {
        dz <- decision()
        st$tiles[[as.character(k)]] <- dz
        save_state()
        if (isTRUE(verbose)) {
          tot <- vapply(st$tiles, function(z) c(length(z$tp), length(z$fp), nrow(z$fn)), numeric(3))
          tot <- rowSums(matrix(tot, nrow = 3))
          cli::cli_alert_success(sprintf(
            "Tile %d: %d detection%s | false positives %d | false negatives (added) %d | reference %d",
            k, length(dz$tp) + length(dz$fp), if (length(dz$tp) + length(dz$fp) == 1) "" else "s",
            length(dz$fp), nrow(dz$fn), length(dz$tp) + nrow(dz$fn)))
          cli::cli_text(cli::col_grey(sprintf(
            "  So far (%d of %d tiles): TP %d | FP %d | FN %d | precision %.3f | recall %.3f",
            length(st$tiles), n_tiles, tot[1], tot[2], tot[3],
            tot[1] / max(1, tot[1] + tot[2]), tot[1] / max(1, tot[1] + tot[3]))))
        }
      }
      next_pos <- function() {
        rest <- c(seq_along(ord)[-seq_len(pos)], seq_len(pos - 1L))
        cand <- rest[!ord[rest] %in% as.integer(names(st$tiles))]
        if (length(cand)) cand[1] else NA_integer_
      }

      how <- edit()
      repeat {
        z <- decision()
        ans <- if (identical(how, "prev")) {
          "p"
        } else if (identical(how, "fwd")) {
          "fwd"
        } else if (identical(how, "done") && !isTRUE(confirm)) {
          ""
        } else {
          tryCatch(
            tolower(trimws(readline(sprintf("Tile %d: TP %d, FP %d, FN %d. [Enter] next | p | e | r | goto <k> | s | q | ? : ",
                                            k, length(z$tp), length(z$fp), nrow(z$fn))))),
            interrupt = function(e) "q")
        }
        how <- NULL
        if (ans %in% c("?", "h", "help")) { .review_menu(); next }
        if (ans %in% c("e", "edit")) { how <- edit(); next }
        if (ans %in% c("r", "reset")) { prev <- NULL; cur <- init(); how <- edit(); next }
        if (grepl("^class\\s+", ans)) {
          class <- trimws(sub("^class\\s+", "", ans))
          cli::cli_alert_info("Objects added from now on: class {.val {class}}.")
          next
        }
        if (is_blind && !nrow(cur$fn) && sum(obj$tile == k) > 0 && ans %in% c("", "n", "c", "p", "q", "fwd")) {
          cli::cli_alert_warning("No click in a blind tile with {sum(obj$tile == k)} hidden detection{?s}: all would be false positives.")
          if (!tolower(trimws(readline("Accept anyway? y = yes, [Enter] = keep editing: "))) %in% c("y", "yes")) {
            how <- edit(); next
          }
        }
        if (ans %in% c("", "n", "c", "next")) {
          accept()
          np <- next_pos()
          if (is.na(np)) {
            cli::cli_alert_success("All {n_tiles} tile{?s} reviewed.")
            finished <- TRUE
          } else {
            pos <- np
          }
          break
        }
        if (identical(ans, "fwd")) {
          accept()
          if (pos < length(ord)) {
            pos <- pos + 1L
          } else {
            np <- next_pos()
            if (is.na(np)) {
              cli::cli_alert_success("All {n_tiles} tile{?s} reviewed.")
              finished <- TRUE
            } else {
              pos <- np
            }
          }
          break
        }
        if (ans %in% c("p", "prev", "previous")) { accept(); pos <- max(1L, pos - 1L); break }
        if (grepl("^(goto|g)\\s+\\d+$", ans)) {
          tgt <- as.integer(sub("^(goto|g)\\s+", "", ans))
          if (!tgt %in% ord) {
            cli::cli_alert_warning("Tile {tgt} is not in this review (1 to {n_tiles}).")
            next
          }
          accept(); pos <- match(tgt, ord); break
        }
        if (ans %in% c("s", "skip")) {
          np <- next_pos()
          if (is.na(np) || np == pos) {
            if (length(ord) > pos) pos <- pos + 1L else finished <- TRUE
          } else {
            pos <- np
          }
          break
        }
        if (ans %in% c("q", "quit", "finish")) { accept(); finished <- TRUE; break }
        if (ans %in% c("abort")) { finished <- TRUE; break }
        cli::cli_alert_warning("Unknown action {.val {ans}}; type {.code ?} for the list.")
      }
    }
  }, interrupt = function(e) {
    cli::cli_alert_warning("Review interrupted; accepted tiles are kept.")
  })
  invisible(NULL)
}

.review_metrics <- function(tp, fp, fn) {
  data.frame(TP = tp, FP = fp, FN = fn, n_auto = tp + fp, n_ref = tp + fn,
             error = fp - fn,
             rel_error = if (tp + fn > 0) (fp - fn) / (tp + fn) else NA_real_,
             precision = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
             recall = if (tp + fn > 0) tp / (tp + fn) else NA_real_,
             F1 = if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else NA_real_)
}

.review_results <- function(obj, tiles, grid, thresholds) {
  n_tiles <- grid$ncol * grid$nrow
  rows <- lapply(names(tiles), function(k) {
    z <- tiles[[k]]
    ti <- match(z$tp, obj$id); fi <- match(z$fp, obj$id)
    rbind(
      if (length(ti)) data.frame(id = z$tp, x = obj$x[ti], y = obj$y[ti], class = obj$class[ti],
                                 score = obj$score[ti], tile = as.integer(k), mode = z$mode,
                                 status = "TP", stringsAsFactors = FALSE),
      if (length(fi)) data.frame(id = z$fp, x = obj$x[fi], y = obj$y[fi], class = obj$class[fi],
                                 score = obj$score[fi], tile = as.integer(k), mode = z$mode,
                                 status = "FP", stringsAsFactors = FALSE),
      if (nrow(z$fn)) data.frame(id = NA_integer_, x = z$fn$x, y = z$fn$y, class = z$fn$class,
                                 score = NA_real_, tile = as.integer(k), mode = z$mode,
                                 status = "FN", stringsAsFactors = FALSE))
  })
  pts <- do.call(rbind, rows)
  decided <- if (is.null(pts)) integer(0) else pts$id[!is.na(pts$id)]
  pend <- obj[!obj$id %in% decided, , drop = FALSE]
  pts <- rbind(pts, if (nrow(pend)) data.frame(id = pend$id, x = pend$x, y = pend$y, class = pend$class,
                                               score = pend$score, tile = pend$tile, mode = NA_character_,
                                               status = "pending", stringsAsFactors = FALSE))
  if (is.null(pts)) {
    pts <- data.frame(id = integer(0), x = numeric(0), y = numeric(0), class = character(0),
                      score = numeric(0), tile = integer(0), mode = character(0),
                      status = character(0), stringsAsFactors = FALSE)
  }
  rownames(pts) <- NULL
  rv <- pts[pts$status != "pending", , drop = FALSE]
  cnt <- function(d) .review_metrics(sum(d$status == "TP"), sum(d$status == "FP"), sum(d$status == "FN"))

  metrics <- cbind(set = "all", n_tiles = length(tiles), cnt(rv))
  for (m in c("edit", "blind")) {
    if (any(rv$mode == m)) {
      metrics <- rbind(metrics, cbind(set = m, n_tiles = sum(vapply(tiles, `[[`, "", "mode") == m),
                                      cnt(rv[rv$mode == m, , drop = FALSE])))
    }
  }
  by_class <- do.call(rbind, lapply(sort(unique(rv$class)), function(cl)
    cbind(class = cl, cnt(rv[rv$class == cl, , drop = FALSE]))))
  by_tile <- do.call(rbind, lapply(seq_len(n_tiles), function(k) {
    z <- rv[rv$tile == k, , drop = FALSE]
    cbind(tile = k, reviewed = as.character(k) %in% names(tiles),
          mode = if (as.character(k) %in% names(tiles)) tiles[[as.character(k)]]$mode else NA_character_,
          n_det = sum(obj$tile == k), cnt(z))
  }))
  sc <- obj$score[is.finite(obj$score)]
  if (is.null(thresholds)) {
    thresholds <- if (length(sc) && length(unique(sc)) > 1) {
      lo <- floor(min(sc) * 20) / 20
      seq(lo, max(lo, 0.95), by = 0.05)
    } else {
      numeric(0)
    }
  }
  thr <- do.call(rbind, lapply(thresholds, function(t) {
    keep <- !is.na(rv$score) & rv$score >= t - 1e-9
    cbind(threshold = t, .review_metrics(sum(rv$status == "TP" & keep), sum(rv$status == "FP" & keep),
                                         sum(rv$status == "FN") + sum(rv$status == "TP" & !keep)))
  }))
  counts_ref <- table(c(rv$class[rv$status %in% c("TP", "FN")], pend$class))
  counts_det <- table(obj$class)
  cls <- union(names(counts_det), names(counts_ref))
  counts <- data.frame(class = cls,
                       detected = as.integer(counts_det[cls]),
                       corrected = as.integer(counts_ref[cls]),
                       stringsAsFactors = FALSE)
  counts[is.na(counts)] <- 0L
  list(points = pts, metrics = metrics, by_class = by_class, tiles = by_tile,
       thresholds = thr, counts = counts)
}

#' Print and plot methods for `image_review_dl` objects
#'
#' `print()` shows the metrics of a review made with [image_review_dl()]; `plot()` draws
#' the image with the confirmed detections (cyan), the false positives (red X), the
#' added objects (yellow) and the detections not reviewed yet (grey).
#'
#' @param x An object of class `image_review_dl`.
#' @param img Optional background image. Defaults to `attr(x, "image")`.
#' @param show_grid Logical. Draw the tile borders (default `TRUE`).
#' @param show_pending Logical. Draw the detections of tiles not reviewed (default `TRUE`).
#' @param cex Size of the points (default `1.5`).
#' @param lwd Line width of the points and of the grid (default `2`).
#' @param col_det,col_add,col_fp,col_pending Colors of the confirmed detections, added
#'   objects, false positives and detections not reviewed. By default, the colors used in
#'   the review.
#' @param ... Not used.
#' @return `x`, invisibly.
#' @name image_review_dl_methods
#' @export
print.image_review_dl <- function(x, ...) {
  n_tiles <- x$state$grid$ncol * x$state$grid$nrow
  n_done <- length(x$state$tiles)
  cli::cli_h2("Review of {nrow(x$state$objects)} detection{?s}: {n_done} of {n_tiles} tile{?s} reviewed")
  if (!n_done) {
    cli::cli_alert_info("Nothing reviewed yet.")
    return(invisible(x))
  }
  m <- x$metrics[1, ]
  cli::cli_bullets(c(
    "v" = sprintf("True positives (detections confirmed): %d", m$TP),
    "x" = sprintf("False positives (detections removed): %d", m$FP),
    "!" = sprintf("False negatives (objects added): %d", m$FN),
    "*" = sprintf("Automatic count: %d | reference (corrected) count: %d | error: %+d (%+.1f%%)",
                  m$n_auto, m$n_ref, m$error, 100 * m$rel_error),
    "*" = sprintf("Precision: %.3f | recall: %.3f | F1: %.3f", m$precision, m$recall, m$F1)
  ))
  tab <- x$metrics
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- lapply(tab[num], function(v) round(v, 3))
  if (nrow(tab) > 2) {
    cli::cli_text("By mode (edited and blind tiles):")
    print(tab, row.names = FALSE)
  }
  if (!is.null(x$by_class) && nrow(x$by_class) > 1) {
    cli::cli_text("By class:")
    bc <- x$by_class
    num <- vapply(bc, is.numeric, logical(1))
    bc[num] <- lapply(bc[num], function(v) round(v, 3))
    print(bc, row.names = FALSE)
  }
  if (!is.null(x$thresholds) && nrow(x$thresholds) > 1) {
    th <- x$thresholds
    best <- th[which.max(th$F1), ]
    cli::cli_alert_info(sprintf(
      "Best confidence threshold: %.2f (F1 %.3f, precision %.3f, recall %.3f, error %+d); see {.field $thresholds}.",
      best$threshold, best$F1, best$precision, best$recall, best$error))
  }
  invisible(x)
}

#' @rdname image_review_dl_methods
#' @export
plot.image_review_dl <- function(x,
                                 img = NULL,
                                 show_grid = TRUE,
                                 show_pending = TRUE,
                                 cex = 1.5,
                                 lwd = 2,
                                 col_det = NULL,
                                 col_add = NULL,
                                 col_fp = NULL,
                                 col_pending = "grey60",
                                 ...) {
  im <- if (!is.null(img)) .review_as_image(img) else attr(x, "image")
  if (is.null(im)) cli::cli_abort("{.arg x} carries no image: pass it in {.arg img}.")
  cols <- attr(x, "colors")
  if (is.null(col_det)) col_det <- if (!is.null(cols)) cols[["det"]] else "#00E5FF"
  if (is.null(col_add)) col_add <- if (!is.null(cols)) cols[["add"]] else "#FFE600"
  if (is.null(col_fp)) col_fp <- if (!is.null(cols)) cols[["fp"]] else "#FF1744"
  plot(im)
  g <- x$state$grid
  if (isTRUE(show_grid)) {
    if (g$ncol > 1) graphics::segments(g$xb[-c(1, length(g$xb))], g$roi[3], g$xb[-c(1, length(g$xb))], g$roi[4] + 1,
                                       col = "red", lwd = lwd, lty = 2)
    if (g$nrow > 1) graphics::segments(g$roi[1], g$yb[-c(1, length(g$yb))], g$roi[2] + 1, g$yb[-c(1, length(g$yb))],
                                       col = "red", lwd = lwd, lty = 2)
  }
  p <- x$points
  if (isTRUE(show_pending) && any(p$status == "pending")) {
    q <- p[p$status == "pending", ]
    graphics::points(q$x, q$y, pch = 21, cex = cex, lwd = lwd, col = "black", bg = col_pending)
  }
  q <- p[p$status == "TP", ]
  if (nrow(q)) graphics::points(q$x, q$y, pch = 21, cex = cex, lwd = lwd, col = "black", bg = col_det)
  q <- p[p$status == "FN", ]
  if (nrow(q)) graphics::points(q$x, q$y, pch = 21, cex = cex, lwd = lwd, col = "black", bg = col_add)
  q <- p[p$status == "FP", ]
  if (nrow(q)) graphics::points(q$x, q$y, pch = 4, cex = 1.3 * cex, lwd = 2 * lwd, col = col_fp)
  invisible(x)
}
