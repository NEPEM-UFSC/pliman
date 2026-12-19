# utils_sam3_review.R - SAM 3 inside yolo_dataset_review(model = "sam3")
#
# The photo to review usually has labels already, so they are the exemplars: no click and no
# text prompt is needed. SAM 3 sees 1008 x 1008 pixels; on a 1920-pixel photo a 30-pixel
# flax capsule shrinks to 16 pixels and half of the labelled capsules on a wooden board were
# missed. The photo is therefore encoded in overlapping parts (tiles) when its objects are
# small, each at the full input size, and the results are merged.
#
# The boxes come from the concept detector, not from the masks: on objects this small the
# 288 x 288 mask is displaced by ~2 pixels and includes shadows more often.
#
# State lives in an environment (`rv`) created by .sam3_rv_new(); `k` is the position of the
# photo in the dataset. A plan (tiles and exemplar strips of a photo) is made once, when the
# photo is queued, so that the background encoder (utils_sam3_prefetch.R) and the interactive
# session build exactly the same encoder input. The same worker can run the searches ahead
# (.sam3_rv_predecode()); a search is identified by its exemplars (.sam3_rv_key()), and one
# whose exemplars changed meanwhile runs again here, so the result is the same either way.

# Part c(x1, x2, y1, y2) of an image array (x = width), always with 3 channels.
.sam3_crop <- function(mat, crop) {
  x <- seq.int(crop[1], crop[2])
  y <- seq.int(crop[3], crop[4])
  if (length(dim(mat)) == 2L) mat <- array(mat, dim = c(dim(mat), 1L))
  ch <- if (dim(mat)[3] >= 3L) 1:3 else rep(1L, 3L)
  mat[x, y, ch, drop = FALSE]
}

# Number of tiles c(nx, ny). "auto": enough for the median object to keep about 28 of the
# 1008 input pixels, at most 3 per side; without labels, the grid of the previous photo.
.sam3_rv_grid <- function(w, h, boxes, tiles = "auto", last = NULL, size = 1008) {
  if (is.numeric(tiles)) {
    g <- as.integer(rep_len(tiles, 2L))
    if (anyNA(g) || any(g < 1L)) cli::cli_abort("{.arg sam3_tiles} must be {.val auto} or 1 or 2 positive integers.")
    return(pmin(g, 4L))
  }
  if (!identical(tiles, "auto")) cli::cli_abort("{.arg sam3_tiles} must be {.val auto} or 1 or 2 positive integers.")
  if (is.null(boxes) || nrow(boxes) == 0L) return(if (is.null(last)) c(1L, 1L) else last)
  med <- max(1, stats::median(pmax(boxes$xmax - boxes$xmin, boxes$ymax - boxes$ymin)))
  # tile side (without the margins of 2 objects) in which the object has 28 input pixels
  side <- med * (size / 28 - 4)
  as.integer(pmin(3, pmax(1, ceiling(c(w, h) / side))))
}

# Tiles of a w x h photo: `core` (x0, x1, y0, y1; continuous, each object belongs to the
# core that holds its centre) and `crop` (x1, x2, y1, y2; pixels, the core plus `pad`).
.sam3_rv_tiles <- function(w, h, grid, pad) {
  out <- list()
  for (j in seq_len(grid[2])) for (i in seq_len(grid[1])) {   # row by row, as one reads
    core <- c((i - 1) * w / grid[1], i * w / grid[1], (j - 1) * h / grid[2], j * h / grid[2])
    crop <- as.integer(c(max(1, floor(core[1]) + 1 - pad), min(w, ceiling(core[2]) + pad),
                         max(1, floor(core[3]) + 1 - pad), min(h, ceiling(core[4]) + pad)))
    out[[length(out) + 1L]] <- list(core = core, crop = crop)
  }
  out
}

# Rows of `boxes` closest to the median size (the most typical exemplars).
.sam3_rv_typical <- function(boxes, n = 3L) {
  if (nrow(boxes) == 0L) return(integer(0))
  s <- sqrt(pmax(1, (boxes$xmax - boxes$xmin) * (boxes$ymax - boxes$ymin)))
  utils::head(order(abs(log(s / stats::median(s)))), n)
}

# Overlap of box `a` (xmin, ymin, xmax, ymax) with the rows of `b`: IoU and intersection over
# the smaller box.
.sam3_rv_overlap <- function(a, b) {
  b <- as.matrix(b)
  i <- pmax(0, pmin(a[3], b[, 3]) - pmax(a[1], b[, 1])) * pmax(0, pmin(a[4], b[, 4]) - pmax(a[2], b[, 2]))
  aa <- (a[3] - a[1]) * (a[4] - a[2])
  ab <- (b[, 3] - b[, 1]) * (b[, 4] - b[, 2])
  list(iou = i / pmax(aa + ab - i, 1e-9), ios = i / pmax(pmin(aa, ab), 1e-9))
}
.sam3_rv_xy <- c("xmin", "ymin", "xmax", "ymax")

.sam3_rv_new <- function(variant, class_names, class_id, task, prompt = NULL, tiles = "auto",
                         engine = "gpu", device_id = -1, iou_threshold = 0.5, threshold = 0.5,
                         min_area = 0) {
  rv <- new.env(parent = emptyenv())
  rv$variant <- variant
  rv$class_names <- class_names
  rv$class_id <- class_id
  rv$mask <- identical(task, "segment")
  rv$prompt <- if (is.character(prompt)) prompt[nzchar(trimws(prompt))] else character(0)
  rv$tiles <- tiles
  rv$engine <- engine
  rv$device_id <- device_id
  rv$iou_threshold <- iou_threshold
  rv$threshold <- threshold
  rv$min_area <- min_area
  rv$memory <- list()      # exemplar crops of reviewed photos, by class id
  rv$plans <- list()
  rv$grid <- NULL
  rv$k <- NA_integer_
  rv$dets <- NULL
  rv$stamp <- 0L           # plan counter: a search key names the plan it was made for
  rv$paths <- list()       # image file of each queued photo (searches ahead)
  rv$pd <- c(ahead = 0L, here = 0L, wait = 0)   # searches from the worker / run here; s waited
  rv
}

# Text prompt of a class (NULL when the user gave none).
.sam3_rv_text <- function(rv, cid) {
  if (length(rv$prompt) == 0L) return(NULL)
  i <- match(cid, rv$class_id)
  if (length(rv$prompt) == 1L) { if (identical(i, 1L) || length(rv$class_id) == 1L) rv$prompt else NULL }
  else if (!is.na(i) && i <= length(rv$prompt)) rv$prompt[i] else NULL
}

# Tiles and exemplar strips of photo `k`. A tile without labels of a class that exists in
# the photo gets crops of it pasted at its side (.sam3_canvas()); a photo without labels gets
# crops from the photos reviewed before.
.sam3_rv_plan <- function(rv, k, mat, boxes) {
  w <- dim(mat)[1]; h <- dim(mat)[2]
  grid <- .sam3_rv_grid(w, h, boxes, rv$tiles, rv$grid)
  n <- nrow(boxes)
  med <- if (n) stats::median(pmax(boxes$xmax - boxes$xmin, boxes$ymax - boxes$ymin)) else 0.03 * max(w, h)
  tl <- .sam3_rv_tiles(w, h, grid, if (prod(grid) == 1L) 0 else ceiling(2 * med))
  cls <- unique(boxes$class_id)
  for (j in seq_along(tl)) {
    cr <- tl[[j]]$crop
    inside <- boxes$xmin >= cr[1] - 1 & boxes$xmax <= cr[2] & boxes$ymin >= cr[3] - 1 & boxes$ymax <= cr[4]
    strip <- list(); sc <- integer(0)
    if (length(rv$prompt) == 0L) {
      for (cid in setdiff(cls, boxes$class_id[inside])) {
        b <- boxes[boxes$class_id == cid, , drop = FALSE]
        m <- .sam3_memory_add(NULL, .sam3_crop(mat, c(1, w, 1, h)), b[.sam3_rv_typical(b, 2L), , drop = FALSE], 2L)
        strip <- c(strip, m); sc <- c(sc, rep(cid, length(m)))
      }
      if (n == 0L) for (cid in names(rv$memory)) {
        m <- rv$memory[[cid]]
        strip <- c(strip, m); sc <- c(sc, rep(as.integer(cid), length(m)))
      }
    }
    tl[[j]]$strip <- strip
    tl[[j]]$strip_cls <- sc
  }
  if (n) rv$grid <- grid
  rv$stamp <- rv$stamp + 1L
  list(grid = grid, tiles = tl, w = w, h = h, stamp = rv$stamp,
       empty = n == 0L && length(rv$memory) == 0L && length(rv$prompt) == 0L)
}

# Plan of photo `k` in the grid `grid` asked with the editor command `tiles`. The default
# grid of the review (rv$tiles, rv$grid) is kept for the other photos, and the searches of
# the photo are dropped (they were made in the old parts).
.sam3_rv_plan_forced <- function(rv, k, mat, boxes, grid) {
  old <- list(tiles = rv$tiles, grid = rv$grid)
  on.exit({ rv$tiles <- old$tiles; rv$grid <- old$grid }, add = TRUE)
  rv$tiles <- as.integer(grid)
  p <- .sam3_rv_plan(rv, k, mat, boxes)
  p$empty <- FALSE      # not planned again when the first exemplars appear
  if (identical(rv$k, k)) rv$k <- NULL
  p
}

# Grid asked with the editor command `tiles`: "" or "on" -> 2 x 2; "3" -> 3 x 3; "3x2" or
# "3 2" -> 3 columns by 2 rows; "off", "no", "0" or "1" -> the whole photo. At most 4 x 4;
# NULL when not understood.
.tile_cmd_grid <- function(arg) {
  arg <- tolower(trimws(arg))
  if (arg %in% c("", "on", "yes", "auto")) return(c(2L, 2L))
  if (arg %in% c("off", "no", "none", "0")) return(c(1L, 1L))
  v <- suppressWarnings(as.integer(strsplit(arg, "[x*, ]+")[[1]]))
  if (!length(v) || length(v) > 2L || anyNA(v) || any(v < 1L)) return(NULL)
  pmin(rep_len(v, 2L), 4L)
}

.sam3_rv_get_plan <- function(rv, k, mat = NULL, boxes = NULL) {
  key <- as.character(k)
  p <- rv$plans[[key]]
  # a photo without labels planned before any photo was reviewed: plan again once there
  # are exemplars for it
  if (is.null(p) || (isTRUE(p$empty) && length(rv$memory) > 0L)) {
    if (is.function(mat)) mat <- mat()
    p <- .sam3_rv_plan(rv, k, mat, boxes)
    rv$plans[[key]] <- p
  }
  p
}

# Boxes of a YOLO label file in pixels (polygons give their bounding box).
.sam3_rv_read_boxes <- function(path, w, h) {
  empty <- data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0), class_id = integer(0))
  if (is.null(path) || !file.exists(path)) return(empty)
  r <- lapply(strsplit(trimws(readLines(path, warn = FALSE)), "\\s+"), function(v) {
    v <- suppressWarnings(as.numeric(v))
    if (length(v) < 5L || anyNA(v)) return(NULL)
    xy <- if (length(v) == 5L) c(v[2] - v[4] / 2, v[3] - v[5] / 2, v[2] + v[4] / 2, v[3] + v[5] / 2) else {
      p <- v[-1]; x <- p[c(TRUE, FALSE)]; y <- p[c(FALSE, TRUE)]
      c(min(x), min(y), max(x), max(y))
    }
    data.frame(xmin = xy[1] * w, ymin = xy[2] * h, xmax = xy[3] * w, ymax = xy[4] * h, class_id = as.integer(v[1]))
  })
  r <- do.call(rbind, r)
  if (is.null(r)) empty else r
}

# Queues the photos `ks` (the one on screen first) in the background encoder and drops the
# jobs of all other photos. `paths` and `labels`: files of each photo. `by_part`: the photo on
# screen is reviewed part by part, so only its first part is urgent. `predecode`: also queue
# the searches of each part, with the labels in the file as exemplars.
.sam3_rv_queue <- function(rv, ks, paths, labels, by_part = FALSE, predecode = TRUE) {
  rv$plans <- rv$plans[intersect(names(rv$plans), as.character(ks))]
  rv$paths <- rv$paths[intersect(names(rv$paths), as.character(ks))]
  if (!.sam3_pf_active()) return(invisible(NULL))
  .sam3_pf_forget_except(ks)
  for (i in seq_along(ks)) {
    ok <- tryCatch({
      mat <- NULL
      get_mat <- function() { if (is.null(mat)) mat <<- image_data(image_import(paths[i])); mat }
      p <- rv$plans[[as.character(ks[i])]]
      if (is.null(p) || isTRUE(p$empty)) {
        d <- dim(get_mat())
        p <- .sam3_rv_get_plan(rv, ks[i], get_mat, .sam3_rv_read_boxes(labels[i], d[1], d[2]))
      }
      .sam3_rv_cache(length(p$tiles))
      rv$paths[[as.character(ks[i])]] <- paths[i]
      # searches ahead with the labels in the file, each queued right after the encoding of
      # its part (the worker still has those features in its cache)
      bx <- if (predecode && .sam3_pf_predecode()) .sam3_rv_read_boxes(labels[i], p$w, p$h) else NULL
      for (j in seq_along(p$tiles)) {
        .sam3_pf_request(ks[i], paste0("t", j), paths[i], memory = p$tiles[[j]]$strip,
                         crop = p$tiles[[j]]$crop, urgent = i == 1L && (j == 1L || !by_part))
        if (!is.null(bx)) .sam3_rv_predecode(rv, ks[i], p, bx, js = j)
      }
      TRUE
    }, error = function(e) FALSE)
    if (!isTRUE(ok)) next   # an unreadable photo is reported when it is opened
  }
  invisible(NULL)
}

# Queues again the parts of photo `k` (file `path`) after its plan changed (`pick`), without
# touching the jobs of the next photos. `first`: the part on screen goes first (NULL: all).
.sam3_rv_requeue <- function(rv, k, path, first = NULL) {
  if (!.sam3_pf_active()) return(invisible(NULL))
  p <- rv$plans[[as.character(k)]]
  if (is.null(p)) return(invisible(NULL))
  .sam3_rv_cache(length(p$tiles))
  js <- seq_along(p$tiles)
  if (!is.null(first)) js <- c(first, setdiff(js, first))
  for (j in js) {
    .sam3_pf_request(k, paste0("t", j), path, memory = p$tiles[[j]]$strip, crop = p$tiles[[j]]$crop,
                     urgent = is.null(first) || j == first)
  }
  invisible(NULL)
}

# The features of all tiles of a photo stay in this session's cache (~140 MB each), so that
# clicks and new searches do not encode again. Never lowers the number the user asked for.
.sam3_rv_cache <- function(n) {
  cur <- suppressWarnings(as.integer(Sys.getenv("PLIMAN_SAM3_CACHE", "2")))
  if (is.na(cur)) cur <- 2L
  if (n + 1L > cur) Sys.setenv(PLIMAN_SAM3_CACHE = as.character(min(16L, n + 1L)))
  invisible(NULL)
}

# Encoder input of tile `j` (photo part, plus the exemplar strip): canvas, boxes of the
# strip and width of the photo part.
.sam3_rv_view <- function(plan, mat, j) {
  t <- plan$tiles[[j]]
  v <- .sam3_crop(mat, t$crop)
  if (length(t$strip) == 0L) return(list(mat = v, boxes = matrix(numeric(0), ncol = 4), width = dim(v)[1]))
  .sam3_canvas(v, t$strip)
}

# The searches of tile `j` for exemplars `boxes`: one per class, list(cid, txt, ex, strip). `ex`:
# exemplar boxes in tile pixels; `strip = TRUE`: the exemplars are the crops pasted at the side
# of the tile (their boxes are known once the canvas is built). Needs no pixels.
.sam3_rv_calls <- function(rv, plan, j, boxes) {
  t <- plan$tiles[[j]]
  cr <- t$crop
  sure <- if (is.null(boxes$conf)) rep(TRUE, nrow(boxes)) else boxes$conf >= 1
  inside <- boxes$xmin >= cr[1] - 1 & boxes$xmax <= cr[2] & boxes$ymin >= cr[3] - 1 & boxes$ymax <= cr[4]
  cls <- unique(c(boxes$class_id[inside], t$strip_cls,
                  rv$class_id[vapply(rv$class_id, function(cc) !is.null(.sam3_rv_text(rv, cc)), logical(1))]))
  out <- list()
  for (cid in cls) {
    b <- boxes[inside & boxes$class_id == cid & sure, , drop = FALSE]
    if (nrow(b) == 0L) b <- boxes[inside & boxes$class_id == cid, , drop = FALSE]
    ex <- as.matrix(b[.sam3_rv_typical(b, 3L), .sam3_rv_xy, drop = FALSE])
    strip <- nrow(ex) == 0L
    if (!strip) ex <- sweep(ex, 2, c(cr[1] - 1, cr[3] - 1, cr[1] - 1, cr[3] - 1))
    ex <- unname(as.matrix(ex))
    txt <- .sam3_rv_text(rv, cid)
    if (strip && !any(t$strip_cls == cid) && is.null(txt)) next
    out[[length(out) + 1L]] <- list(cid = cid, txt = txt, ex = ex, strip = strip)
  }
  out
}

# Identifies a search: photo, plan, tile, class, text, exemplars (0.1 pixel), score floor,
# masks and model. A search from the worker is used only when its key is the one asked for.
.sam3_rv_key <- function(rv, k, plan, j, call, floor_conf) {
  paste(k, plan$stamp, j, call$cid, if (is.null(call$txt)) "" else call$txt, floor_conf, rv$mask, rv$variant,
        if (isTRUE(call$strip)) "S" else paste(sprintf("%.1f", call$ex), collapse = ","), sep = "|")
}

.sam3_rv_floor <- function(rv) min(rv$threshold, max(0.1, rv$threshold / 3))

# Queues in the background worker the searches of the tiles `js` (NULL: all) of photo `k`
# with exemplars `boxes`. A tile whose searches are already queued with the same exemplars is
# not queued again; one queued with other exemplars and not started yet is replaced.
.sam3_rv_predecode <- function(rv, k, plan = rv$plans[[as.character(k)]], boxes, js = NULL) {
  path <- rv$paths[[as.character(k)]]
  if (!.sam3_pf_predecode() || is.null(plan) || is.null(path)) return(invisible(NULL))
  if (is.null(js)) js <- seq_along(plan$tiles)
  floor_conf <- .sam3_rv_floor(rv)
  for (j in js) {
    if (j < 1L || j > length(plan$tiles)) next
    calls <- .sam3_rv_calls(rv, plan, j, boxes)
    if (!length(calls)) next
    keys <- vapply(calls, function(cl) .sam3_rv_key(rv, k, plan, j, cl, floor_conf), character(1))
    t <- plan$tiles[[j]]
    .sam3_pf_submit_decode(k, paste0("t", j), keys, list(
      path = path, crop = t$crop, memory = t$strip, strip_cls = t$strip_cls, calls = calls,
      floor = floor_conf, mask = rv$mask, engine = rv$engine, device_id = rv$device_id,
      variant = rv$variant))
  }
  invisible(NULL)
}

# Searches photo `k` for objects like the ones in `boxes` (data frame with class_id and,
# optionally, conf) and keeps the detections in rv$dets / rv$dpoly. Scores well below the
# threshold are kept too: they serve the clicks and a lower threshold without running the
# model again. FALSE when there is no exemplar and no text prompt. `only`: the tiles to
# search (NULL: all); results of the other tiles of the same photo are kept. A search the
# background worker already ran with the same exemplars is taken from it.
.sam3_rv_detect <- function(rv, k, mat, boxes, progress = NULL, only = NULL) {
  plan <- .sam3_rv_get_plan(rv, k, mat, boxes)
  .sam3_rv_cache(length(plan$tiles))
  js <- if (is.null(only)) seq_along(plan$tiles) else only
  floor_conf <- .sam3_rv_floor(rv)
  calls <- lapply(js, function(j) .sam3_rv_calls(rv, plan, j, boxes))
  keys <- lapply(seq_along(js), function(i)
    vapply(calls[[i]], function(cl) .sam3_rv_key(rv, k, plan, js[i], cl, floor_conf), character(1)))
  ahead <- .sam3_pf_predecode() &&
    all(vapply(unlist(keys), function(kk) !is.null(.sam3_pf$dec[[kk]]), logical(1)))
  # first the encoder for all parts, then the decoder with the GPU for itself: run together
  # they took ~195 s instead of ~110 s for 9 parts on a 4 GB card. Searches made ahead by the
  # worker need no encoder here.
  if (!ahead) .sam3_pf_wait_photo(k, progress, if (is.null(only)) NULL else paste0("t", only))
  if (.sam3_pf_busy(TRUE)) on.exit(.sam3_pf_busy(FALSE), add = TRUE)
  ran <- FALSE
  if (!identical(rv$k, k)) {
    rv$k <- k
    rv$raw <- list()      # by tile: list(d = list of data frames, polys, floor)
    rv$dets <- NULL
  }
  for (ji in seq_along(js)) {
    j <- js[ji]
    rows <- list(); polys <- list(); ran_j <- FALSE
    t <- plan$tiles[[j]]
    cr <- t$crop
    vw <- NULL
    for (ci in seq_along(calls[[ji]])) {
      cl <- calls[[ji]][[ci]]
      cid <- cl$cid
      t0 <- Sys.time()
      r <- .sam3_pf_decoded(keys[[ji]][ci])
      if (!is.null(r)) {
        rv$pd["ahead"] <- rv$pd["ahead"] + 1
        rv$pd["wait"] <- rv$pd["wait"] + as.numeric(difftime(Sys.time(), t0, units = "secs"))
        if (is.null(vw)) vw <- list(width = t$crop[2] - t$crop[1] + 1)
      } else {
        if (is.null(vw$mat)) vw <- .sam3_rv_view(plan, mat, j)
        ex <- if (isTRUE(cl$strip)) vw$boxes[t$strip_cls == cid, , drop = FALSE] else cl$ex
        ex <- unname(as.matrix(ex))
        if (nrow(ex) == 0L && is.null(cl$txt)) next
        .sam3_pf_hint(k, paste0("t", j))
        r <- .run_sam3(vw$mat, prompt = cl$txt, boxes = if (nrow(ex)) data.frame(xmin = ex[, 1], ymin = ex[, 2], xmax = ex[, 3], ymax = ex[, 4]) else NULL,
                       conf_threshold = floor_conf, mask = rv$mask, label = "object",
                       engine = rv$engine, device_id = rv$device_id, verbose = FALSE, variant = rv$variant)
        rv$pd["here"] <- rv$pd["here"] + 1
      }
      ran <- ran_j <- TRUE
      if (is.null(r$boxes) || nrow(r$boxes) == 0L) next
      B <- r$boxes
      cx <- (B$xmin + B$xmax) / 2 + cr[1] - 1
      cy <- (B$ymin + B$ymax) / 2 + cr[3] - 1
      # each object belongs to one tile; this also drops what was found on the strip
      keep <- which((B$xmin + B$xmax) / 2 <= vw$width &
                      cx >= t$core[1] & (cx < t$core[2] | t$core[2] >= plan$w) &
                      cy >= t$core[3] & (cy < t$core[4] | t$core[4] >= plan$h))
      if (length(keep) == 0L) next
      rows[[length(rows) + 1L]] <- data.frame(
        xmin = pmax(0, B$xmin[keep] + cr[1] - 1), ymin = pmax(0, B$ymin[keep] + cr[3] - 1),
        xmax = pmin(plan$w, pmin(B$xmax[keep], vw$width) + cr[1] - 1),
        ymax = pmin(plan$h, B$ymax[keep] + cr[3] - 1),
        class_id = as.integer(cid), score = B$score[keep])
      polys <- c(polys, lapply(keep, function(i) {
        if (!rv$mask || i > length(r$contours)) return(NULL)
        .sam3_rv_poly(r$contours[[i]], cr, plan$w, plan$h)
      }))
    }
    if (ran_j) rv$raw[[paste0("t", j)]] <- list(d = rows, polys = polys, floor = floor_conf)
  }
  rows <- do.call(c, unname(lapply(rv$raw, `[[`, "d")))
  polys <- do.call(c, unname(lapply(rv$raw, `[[`, "polys")))
  d <- if (length(rows)) do.call(rbind, rows) else
    data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0), class_id = integer(0), score = numeric(0))
  # one detection per object: the best score wins, across tiles and classes
  o <- order(-d$score)
  sel <- integer(0)
  for (i in o) {
    if (length(sel)) {
      ov <- .sam3_rv_overlap(as.numeric(d[i, .sam3_rv_xy]), d[sel, .sam3_rv_xy, drop = FALSE])
      if (any(ov$iou > rv$iou_threshold | ov$ios > 0.8)) next
    }
    sel <- c(sel, i)
  }
  rv$dets <- d[sel, , drop = FALSE]
  rv$dpoly <- if (rv$mask) polys[sel] else vector("list", length(sel))
  ran
}

# TRUE when photo `k` (tiles `only`; NULL: all) was searched with a score floor that covers
# `threshold`.
.sam3_rv_searched <- function(rv, k, only = NULL, threshold = rv$threshold) {
  if (!identical(rv$k, k)) return(FALSE)
  plan <- rv$plans[[as.character(k)]]
  js <- if (is.null(only)) seq_along(plan$tiles) else only
  all(vapply(rv$raw[paste0("t", js)], function(r) !is.null(r) && threshold >= r$floor, logical(1)))
}

# Rows of `boxes` whose centre is in `core` (x0, x1, y0, y1; NULL: all rows).
.sam3_rv_in_core <- function(boxes, core) {
  if (is.null(core)) return(rep(TRUE, nrow(boxes)))
  cx <- (boxes$xmin + boxes$xmax) / 2
  cy <- (boxes$ymin + boxes$ymax) / 2
  cx >= core[1] & cx <= core[2] & cy >= core[3] & cy <= core[4]
}

# Contour of a tile (pixels, centred on k) as normalized x1 y1 x2 y2 ... of the photo.
.sam3_rv_poly <- function(cn, crop, w, h, max_pts = 64L) {
  if (!is.matrix(cn) || nrow(cn) < 3L) return(NULL)
  if (nrow(cn) > max_pts) cn <- cn[round(seq(1, nrow(cn), length.out = max_pts)), , drop = FALSE]
  px <- pmin(1, pmax(0, (cn[, 1] + crop[1] - 1 - 0.5) / w))
  py <- pmin(1, pmax(0, (cn[, 2] + crop[3] - 1 - 0.5) / h))
  as.vector(rbind(px, py))
}

.sam3_rv_row <- function(rv, xy, cid, conf) {
  i <- match(cid, rv$class_id)
  data.frame(index = 0L, xmin = xy[1], ymin = xy[2], xmax = xy[3], ymax = xy[4],
             cx = (xy[1] + xy[3]) / 2, cy = (xy[2] + xy[4]) / 2, class_id = as.integer(cid),
             class_name = if (is.na(i)) as.character(cid) else rv$class_names[i], conf = conf,
             stringsAsFactors = FALSE, row.names = NULL)
}

# Appends boxes to the editor state list(boxes, polygons). In segmentation datasets the
# polygon list keeps one entry per box (NULL: written as the 4 corners of the box).
.sam3_rv_append <- function(rv, st, rows, polys) {
  n0 <- nrow(st$boxes)
  st$boxes <- rbind(st$boxes, rows)
  st$boxes$index <- seq_len(nrow(st$boxes))
  rownames(st$boxes) <- NULL
  if (rv$mask) {
    length(st$polygons) <- n0
    st$polygons <- c(st$polygons, polys)
  }
  st
}

# Adds the detections with score >= rv$threshold that overlap no box of `st` and no
# proposal the user removed (`rejected`). Added boxes have conf < 1. `core`: only the
# detections centred there.
.sam3_rv_add <- function(rv, st, rejected = NULL, core = NULL) {
  d <- rv$dets
  if (is.null(d) || nrow(d) == 0L) return(st)
  here <- .sam3_rv_in_core(d, core) & (d$xmax - d$xmin) * (d$ymax - d$ymin) >= rv$min_area
  busy <- rbind(st$boxes[, .sam3_rv_xy], rejected[, .sam3_rv_xy])
  add <- Filter(function(i) {
    if (!here[i] || d$score[i] < rv$threshold) return(FALSE)
    if (nrow(busy) == 0L) return(TRUE)
    ov <- .sam3_rv_overlap(as.numeric(d[i, .sam3_rv_xy]), busy)
    !any(ov$iou > 0.3 | ov$ios > 0.5)
  }, seq_len(nrow(d)))
  if (length(add) == 0L) return(st)
  rows <- do.call(rbind, lapply(add, function(i)
    .sam3_rv_row(rv, as.numeric(d[i, .sam3_rv_xy]), d$class_id[i], min(0.999, d$score[i]))))
  .sam3_rv_append(rv, st, rows, rv$dpoly[add])
}

# Replaces boxes `idx` by the detection of the same object (IoU >= 0.4, each detection used
# once). Class and confidence are kept. Returns the state; attribute "fitted": the rows
# changed.
.sam3_rv_fit <- function(rv, st, idx = seq_len(nrow(st$boxes))) {
  d <- rv$dets
  fitted <- integer(0)
  if (!is.null(d) && nrow(d) > 0L && length(idx) > 0L) {
    m <- t(vapply(idx, function(i) .sam3_rv_overlap(as.numeric(st$boxes[i, .sam3_rv_xy]), d[, .sam3_rv_xy])$iou,
                  numeric(nrow(d))))
    if (nrow(d) == 1L) m <- matrix(m, ncol = 1L)
    while (length(m) && max(m) >= 0.4) {
      w <- which(m == max(m), arr.ind = TRUE)[1, ]
      i <- idx[w[1]]
      xy <- as.numeric(d[w[2], .sam3_rv_xy])
      st$boxes[i, .sam3_rv_xy] <- as.list(xy)
      st$boxes$cx[i] <- (xy[1] + xy[3]) / 2
      st$boxes$cy[i] <- (xy[2] + xy[4]) / 2
      if (rv$mask && !is.null(rv$dpoly[[w[2]]])) {
        if (length(st$polygons) < nrow(st$boxes)) length(st$polygons) <- nrow(st$boxes)
        st$polygons[[i]] <- rv$dpoly[[w[2]]]
      }
      fitted <- c(fitted, i)
      m[w[1], ] <- -1
      m[, w[2]] <- -1
    }
  }
  attr(st, "fitted") <- sort(fitted)
  st
}

# One click at (x, y) on an object that is not labelled: the detection under the click (any
# score) or, without one, the SAM 3 click decoder on the tile. NULL when nothing sensible is
# found: list(xy, poly).
.sam3_rv_click <- function(rv, k, mat, boxes, x, y) {
  d <- if (identical(rv$k, k)) rv$dets else NULL
  if (!is.null(d) && nrow(d) > 0L) {
    hit <- which(x >= d$xmin & x <= d$xmax & y >= d$ymin & y <= d$ymax)
    if (length(hit) && nrow(boxes) > 0L) {
      hit <- Filter(function(i) {
        ov <- .sam3_rv_overlap(as.numeric(d[i, .sam3_rv_xy]), boxes[, .sam3_rv_xy])
        !any(ov$iou > 0.3 | ov$ios > 0.5)
      }, hit)
    }
    if (length(hit)) {
      i <- hit[which.max(d$score[hit])]
      return(list(xy = as.numeric(d[i, .sam3_rv_xy]), poly = rv$dpoly[[i]]))
    }
  }
  plan <- .sam3_rv_get_plan(rv, k, mat, boxes)
  j <- which(vapply(plan$tiles, function(t) x >= t$core[1] && x <= t$core[2] && y >= t$core[3] && y <= t$core[4], logical(1)))[1]
  if (is.na(j)) return(NULL)
  cr <- plan$tiles[[j]]$crop
  vw <- .sam3_rv_view(plan, mat, j)
  .sam3_pf_hint(k, paste0("t", j))
  r <- .sam3_points_to_boxes(vw$mat, cbind(x - cr[1] + 1, y - cr[3] + 1), engine = rv$engine,
                             device_id = rv$device_id, variant = rv$variant)
  if (nrow(r$boxes) == 0L) return(NULL)
  xy <- as.numeric(r$boxes[1, .sam3_rv_xy]) + c(cr[1], cr[3], cr[1], cr[3]) - 1
  side <- max(xy[3] - xy[1], xy[4] - xy[2])
  # the background (or a group of objects) instead of the object
  big <- if (nrow(boxes) >= 3L) 4 * stats::median(pmax(boxes$xmax - boxes$xmin, boxes$ymax - boxes$ymin)) else 0.8 * max(dim(vw$mat)[1:2])
  if (side > big) return(NULL)
  list(xy = xy, poly = if (rv$mask) .sam3_rv_poly(r$polygons[[1]], cr, plan$w, plan$h) else NULL)
}

# After a photo is saved: crops of its typical objects, the exemplars of photos that have no
# labels yet.
.sam3_rv_remember <- function(rv, mat, boxes) {
  if (length(rv$prompt) > 0L || nrow(boxes) == 0L) return(invisible(NULL))
  m3 <- NULL
  for (cid in unique(boxes$class_id)) {
    b <- boxes[boxes$class_id == cid, , drop = FALSE]
    if (is.null(m3)) m3 <- .sam3_crop(mat, c(1, dim(mat)[1], 1, dim(mat)[2]))
    m <- .sam3_memory_add(NULL, m3, b[.sam3_rv_typical(b, 3L), , drop = FALSE], 3L)
    if (length(m)) rv$memory[[as.character(cid)]] <- m
  }
  invisible(NULL)
}

# End of a review session: how many searches the background worker made ahead.
.sam3_rv_report <- function(rv, verbose = TRUE) {
  pd <- rv$pd
  if (!isTRUE(verbose) || is.null(pd) || pd[["ahead"]] == 0) return(invisible(NULL))
  cli::cli_alert_info(paste0(
    "SAM 3: {pd[['ahead']]} of {pd[['ahead']] + pd[['here']]} searches were made ahead by the background process ",
    "({round(pd[['wait']], 1)} s waiting for them); {pd[['here']]} ran here ",
    "({.code options(pliman.sam3_predecode = FALSE)} turns this off)."))
  invisible(NULL)
}
