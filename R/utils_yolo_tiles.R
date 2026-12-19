# utils_yolo_tiles.R - photos labeled part by part in yolo_dataset_export(revise_tiles = )
#
# SAM 2.1 (PerSAM) and SAM 3 see about 1000 x 1000 pixels, so small objects of a large photo
# are lost. With `revise_tiles` each photo is cut in overlapping parts and every part goes
# through the annotation loop as if it were a photo (exemplars, memory, background encoder,
# review); the objects of all parts are then put together on the whole photo, which is what
# the dataset stores. The tile geometry (.sam3_rv_tiles(), .sam3_rv_grid()) is shared with
# yolo_dataset_review().

# Checks `revise_tiles`: NULL when off, "auto" for TRUE, else c(nx, ny).
.tile_option <- function(x, arg = "revise_tiles") {
  if (is.null(x) || isFALSE(x)) return(NULL)
  if (isTRUE(x)) return("auto")
  if (is.numeric(x) && length(x) %in% 1:2 && !anyNA(x) && all(x >= 1)) {
    return(pmin(4L, as.integer(rep_len(x, 2L))))
  }
  cli::cli_abort("{.arg {arg}} must be {.code TRUE}, {.code FALSE} or 1 or 2 positive integers (columns, rows).")
}

# Grid and tiles of a w x h photo. `sizes`: longest sides (pixels) of the objects accepted so
# far; before the first one "auto" uses 2 parts on the longest side of the photo.
.tile_plan <- function(w, h, opt, sizes = numeric(0)) {
  med <- if (length(sizes)) stats::median(sizes) else NA_real_
  grid <- if (is.numeric(opt)) {
    opt
  } else if (is.na(med)) {
    as.integer(pmax(1, ceiling(2 * c(w, h) / max(w, h) - 0.25)))
  } else {
    .sam3_rv_grid(w, h, data.frame(xmin = 0, ymin = 0, xmax = med, ymax = med))
  }
  if (prod(grid) == 1L) return(list(list(core = c(0, w, 0, h), crop = NULL)))
  side <- min(w / grid[1], h / grid[2])
  # the margin must hold an object centred on the limit between two parts
  pad <- if (is.na(med)) 0.12 * side else min(0.5 * side, max(2 * med, 0.05 * side))
  .sam3_rv_tiles(w, h, grid, ceiling(pad))
}

# The core of a tile in the pixels of its crop.
.tile_core_local <- function(tile) tile$core - (tile$crop[c(1, 1, 3, 3)] - 1)

# Drops from a model result (list with `boxes` and `contours`) the objects centred outside
# `core` (crop pixels; NULL: keeps all): they belong to the neighbouring part.
.tile_filter_core <- function(res, core) {
  if (is.null(core) || is.null(res) || is.null(res$boxes) || nrow(res$boxes) == 0L) return(res)
  keep <- .sam3_rv_in_core(res$boxes, core)
  if (all(keep)) return(res)
  res$boxes <- res$boxes[keep, , drop = FALSE]
  if (length(res$contours)) res$contours <- res$contours[which(keep)[which(keep) <= length(res$contours)]]
  res
}

# Exemplars given in photo pixels that fall in the core of `tile`, in its own pixels:
# list(points, boxes), each NULL when there is none.
.tile_prompt <- function(points, boxes, tile) {
  off <- tile$crop[c(1, 3)] - 1
  co <- tile$core
  inside <- function(x, y) x >= co[1] & (x < co[2]) & y >= co[3] & (y < co[4])
  out <- list(points = NULL, boxes = NULL)
  if (NROW(points) > 0L) {
    points <- unname(as.matrix(points))
    k <- inside(points[, 1], points[, 2])
    if (any(k)) out$points <- cbind(x = points[k, 1] - off[1], y = points[k, 2] - off[2])
  }
  if (NROW(boxes) > 0L) {
    boxes <- unname(as.matrix(boxes))
    k <- inside((boxes[, 1] + boxes[, 3]) / 2, (boxes[, 2] + boxes[, 4]) / 2)
    if (any(k)) {
      w <- tile$crop[2] - off[1]; h <- tile$crop[4] - off[2]
      b <- boxes[k, , drop = FALSE]
      out$boxes <- cbind(pmax(0, b[, 1] - off[1]), pmax(0, b[, 2] - off[2]),
                         pmin(w, b[, 3] - off[1]), pmin(h, b[, 4] - off[2]))
    }
  }
  out
}

# Adds the objects of one part (`boxes` in crop pixels, `polys` normalized by the crop) to
# the ones of the photo, `acc` = list(boxes, polys) in photo pixels / normalized by the
# photo. An object already there (same class) is not added twice.
.tile_merge <- function(acc, boxes, polys, tile, w, h) {
  if (is.null(boxes) || nrow(boxes) == 0L) return(acc)
  off <- tile$crop[c(1, 3)] - 1
  tw <- tile$crop[2] - off[1]; th <- tile$crop[4] - off[2]
  n <- nrow(boxes)
  if (length(polys) < n) length(polys) <- n
  boxes$xmin <- boxes$xmin + off[1]; boxes$xmax <- boxes$xmax + off[1]
  boxes$ymin <- boxes$ymin + off[2]; boxes$ymax <- boxes$ymax + off[2]
  polys <- lapply(polys[seq_len(n)], function(p) {
    if (is.null(p) || length(p) < 6L) return(NULL)
    as.vector(rbind((p[c(TRUE, FALSE)] * tw + off[1]) / w, (p[c(FALSE, TRUE)] * th + off[2]) / h))
  })
  if (NROW(acc$boxes) > 0L) {
    new <- vapply(seq_len(n), function(i) {
      same <- which(acc$boxes$class_id == boxes$class_id[i])
      if (length(same) == 0L) return(TRUE)
      ov <- .sam3_rv_overlap(as.numeric(boxes[i, .sam3_rv_xy]), acc$boxes[same, .sam3_rv_xy])
      !any(ov$iou > 0.5 | ov$ios > 0.8)
    }, logical(1))
    boxes <- boxes[new, , drop = FALSE]
    polys <- polys[new]
  }
  list(boxes = rbind(acc$boxes, boxes), polys = c(acc$polys, polys))
}

# Objects already accepted on the photo that show up in the crop of `tile`, in its pixels
# (drawn as context during the review).
.tile_prior <- function(acc, tile) {
  b <- acc$boxes
  if (NROW(b) == 0L) return(NULL)
  cr <- tile$crop
  k <- b$xmax > cr[1] & b$xmin < cr[2] & b$ymax > cr[3] & b$ymin < cr[4]
  if (!any(k)) return(NULL)
  b <- b[k, , drop = FALSE]
  b$xmin <- b$xmin - cr[1] + 1; b$xmax <- b$xmax - cr[1] + 1
  b$ymin <- b$ymin - cr[3] + 1; b$ymax <- b$ymax - cr[3] + 1
  b
}

# ------------------------------------------------------------------------------
# Editor command `crop` of yolo_dataset_review(): the photo is cut to an area with its own
# proportion (width / height), and its labels follow.
# ------------------------------------------------------------------------------

# Area to keep (x1, x2, y1, y2; pixels, 1-based) around the 2 corners clicked (`x`, `y`, in
# the continuous coordinates of the editor, 0 to w), enlarged to the proportion of the w x h
# photo and kept inside it.
.crop_rect_ratio <- function(x, y, w, h) {
  x <- sort(pmin(w, pmax(0, x)))
  y <- sort(pmin(h, pmax(0, y)))
  r <- w / h
  cw <- max(1, diff(x))
  ch <- max(1, diff(y))
  if (cw / ch >= r) ch <- cw / r     # wider than the photo: taller; else wider (below)
  ch <- as.integer(min(h, max(1, round(ch))))
  cw <- as.integer(min(w, max(1, round(ch * r))))
  x0 <- as.integer(min(w - cw, max(0, round(mean(x) - cw / 2))))
  y0 <- as.integer(min(h - ch, max(0, round(mean(y) - ch / 2))))
  c(x0 + 1L, x0 + cw, y0 + 1L, y0 + ch)
}

# Polygon (x, y) clipped to the rectangle 0..w x 0..h (Sutherland-Hodgman); NULL when less
# than 3 vertices remain.
.clip_poly_rect <- function(x, y, w, h) {
  clip <- function(x, y, inside, cut) {
    n <- length(x)
    ox <- oy <- numeric(0)
    if (n == 0L) return(list(x = ox, y = oy))
    for (i in seq_len(n)) {
      j <- if (i == 1L) n else i - 1L
      ci <- inside(x[i], y[i])
      cj <- inside(x[j], y[j])
      if (ci != cj) {
        p <- cut(x[j], y[j], x[i], y[i])
        ox <- c(ox, p[1]); oy <- c(oy, p[2])
      }
      if (ci) { ox <- c(ox, x[i]); oy <- c(oy, y[i]) }
    }
    list(x = ox, y = oy)
  }
  at_x <- function(X) function(x1, y1, x2, y2) c(X, y1 + (X - x1) / (x2 - x1) * (y2 - y1))
  at_y <- function(Y) function(x1, y1, x2, y2) c(x1 + (Y - y1) / (y2 - y1) * (x2 - x1), Y)
  p <- list(x = x, y = y)
  p <- clip(p$x, p$y, function(x, y) x >= 0, at_x(0))
  p <- clip(p$x, p$y, function(x, y) x <= w, at_x(w))
  p <- clip(p$x, p$y, function(x, y) y >= 0, at_y(0))
  p <- clip(p$x, p$y, function(x, y) y <= h, at_y(h))
  if (length(p$x) < 3L) NULL else p
}

.poly_area <- function(x, y) abs(sum(x * c(y[-1], y[1]) - c(x[-1], x[1]) * y)) / 2

# Boxes (pixels) and polygons of a w x h photo after cropping it to `rect` (x1, x2, y1, y2).
# An object cut by the edge keeps the part inside; one with less than `min_vis` of its area
# inside is dropped. Polygons come back in pixels of the cropped photo.
.crop_labels <- function(boxes, polygons, rect, w, h, min_vis = 0.5) {
  ox <- rect[1] - 1; oy <- rect[3] - 1
  nw <- rect[2] - ox; nh <- rect[4] - oy
  n <- nrow(boxes)
  keep <- logical(n)
  cut <- logical(n)
  out_p <- vector("list", n)
  for (i in seq_len(n)) {
    b <- boxes[i, ]
    poly <- if (length(polygons) >= i) polygons[[i]] else NULL
    if (!is.null(poly) && length(poly) >= 6L) {
      norm <- max(poly) <= 1.05
      px <- poly[c(TRUE, FALSE)] * (if (norm) w else 1)
      py <- poly[c(FALSE, TRUE)] * (if (norm) h else 1)
      cl <- .clip_poly_rect(px - ox, py - oy, nw, nh)
      if (is.null(cl)) next
      a0 <- .poly_area(px, py)
      a1 <- .poly_area(cl$x, cl$y)
      if (a0 > 0 && a1 < min_vis * a0) next
      out_p[[i]] <- as.vector(rbind(cl$x, cl$y))
      xy <- c(min(cl$x), min(cl$y), max(cl$x), max(cl$y))
      cut[i] <- a1 < a0 * 0.999
    } else {
      xy <- c(max(0, b$xmin - ox), max(0, b$ymin - oy), min(nw, b$xmax - ox), min(nh, b$ymax - oy))
      a0 <- (b$xmax - b$xmin) * (b$ymax - b$ymin)
      a1 <- max(0, xy[3] - xy[1]) * max(0, xy[4] - xy[2])
      if (xy[3] <= xy[1] || xy[4] <= xy[2] || (a0 > 0 && a1 < min_vis * a0)) next
      cut[i] <- a1 < a0 * 0.999
    }
    boxes$xmin[i] <- xy[1]; boxes$ymin[i] <- xy[2]
    boxes$xmax[i] <- xy[3]; boxes$ymax[i] <- xy[4]
    if (!is.null(boxes$cx)) boxes$cx[i] <- (xy[1] + xy[3]) / 2
    if (!is.null(boxes$cy)) boxes$cy[i] <- (xy[2] + xy[4]) / 2
    keep[i] <- TRUE
  }
  out_b <- boxes[keep, , drop = FALSE]
  if (!is.null(out_b$index)) out_b$index <- seq_len(nrow(out_b))
  rownames(out_b) <- NULL
  list(boxes = out_b, polygons = if (length(polygons)) out_p[keep] else list(),
       w = nw, h = nh, kept = sum(keep), dropped = n - sum(keep), cut = sum(cut & keep))
}

# ------------------------------------------------------------------------------
# Zoom (`z`) in the interactive loops of yolo_dataset_export() (manual boxes and the review
# of PerSAM / SAM 3): the whole image is shown (`show_whole()`, when a zoom is on) and 2
# clicks give the area, c(x1, x2, y1, y2) in pixels of the w x h image. NULL (the whole
# image) after <Esc> or for an area under 20 pixels.
# ------------------------------------------------------------------------------
.zoom_pick <- function(w, h, current = NULL, show_whole = NULL) {
  if (!is.null(current) && is.function(show_whole)) show_whole()
  cli::cli_alert_info("Click 2 opposite corners of the area to enlarge (<Esc> keeps the whole image).")
  pts <- tryCatch(graphics::locator(n = 2, type = "p", pch = 3, col = "#FFFF00", cex = 1.4, lwd = 2),
                  error = function(e) NULL)
  if (is.null(pts) || length(pts$x) < 2L) return(NULL)
  zx <- pmin(w, pmax(0, round(range(pts$x))))
  zy <- pmin(h, pmax(0, round(range(pts$y))))
  if (diff(zx) < 20 || diff(zy) < 20) {
    cli::cli_alert_warning("The area is too small: the whole image is shown.")
    return(NULL)
  }
  cli::cli_alert_info("All commands work in the enlarged area. {.code z} chooses another one, {.code z off} shows the whole image.")
  c(zx, zy)
}
