# First-plane (foreground) filter for detections, used by video_detect_dl(first_plane).
#
# Idea: Depth Anything V2 gives a relative disparity map (an affine function of the true
# inverse depth). For a planar surface, inverse depth is linear in the image coordinates
# (1 / Z = a u + b v + c), so the detections lying on the front face of a stack (e.g. the
# ends of logs) have disparities on a plane in (u, v) even when the face is seen
# obliquely, whereas objects behind it fall below that plane. Each frame:
#   1. median disparity inside the central half of every box;
#   2. two candidate splits, Otsu on the raw disparity (separate stacks at different
#      distances) and Otsu on the residuals to a plane fitted to all boxes (an oblique
#      face with objects behind it); the clearer one is used only if the two groups are
#      well separated (difference of means / pooled SD >= `separation`), otherwise every
#      detection is kept;
#   3. the plane is refitted to the front group and boxes close to it are kept (within
#      4 MAD of the plane, or closer to it than to the group behind).

# Otsu split of a numeric vector, O(n log n). Returns the threshold and the separation of
# the two groups (difference of means divided by the pooled standard deviation).
.otsu_split <- function(x) {
  s <- sort(x)
  n <- length(s)
  if (n < 4L) return(list(thr = NA_real_, sep = 0))
  k <- seq_len(n - 1L)
  c1 <- cumsum(s)[k]
  c2 <- cumsum(s^2)[k]
  t1 <- sum(s)
  t2 <- sum(s^2)
  m1 <- c1 / k
  m2 <- (t1 - c1) / (n - k)
  w <- k / n
  between <- w * (1 - w) * (m1 - m2)^2
  ok <- k >= 2L & k <= n - 2L
  between[!ok] <- -Inf
  j <- which.max(between)
  ss1 <- c2[j] - c1[j]^2 / j
  ss2 <- (t2 - c2[j]) - (t1 - c1[j])^2 / (n - j)
  pooled <- sqrt(max(ss1 + ss2, 0) / max(1, n - 2L))
  list(thr = (s[j] + s[j + 1L]) / 2, sep = (m2[j] - m1[j]) / max(pooled, 1e-12))
}

# Logical vector: which boxes lie on the first (front) plane. `disp` is disparity
# (larger = nearer); u, v are the box centres in [0, 1].
.first_plane_keep <- function(disp, u, v, separation = 5, iters = 4L) {
  n <- length(disp)
  keep_all <- rep(TRUE, n)
  attr(keep_all, "sep") <- 0
  ok <- is.finite(disp)
  if (sum(ok) < 8L) return(keep_all)
  d <- disp[ok]; uu <- u[ok]; vv <- v[ok]
  X <- cbind(1, uu, vv)
  ro <- .otsu_split(d)
  r0 <- d - X %*% stats::lm.fit(X, d)$coefficients
  po <- .otsu_split(as.numeric(r0))
  sep <- max(ro$sep, po$sep)
  attr(keep_all, "sep") <- sep
  if (sep < separation) return(keep_all)
  by_raw <- ro$sep >= po$sep
  keep <- if (by_raw) d > ro$thr else as.numeric(r0) > po$thr
  # Largest empty interval of the disparities, relative to their range: separate stacks
  # leave a gap (>= 0.24 on test frames), a single face seen obliquely does not (<= 0.14).
  # The two most extreme boxes at each end are left out: a single outlier (a box over a
  # gap between logs, the edge of the frame) would otherwise make a large gap by itself.
  sd_ <- sort(d)
  if (length(sd_) >= 12L) sd_ <- sd_[3:(length(sd_) - 2L)]
  gap <- max(diff(sd_)) / max(diff(range(sd_)), 1e-12)
  for (it in seq_len(iters)) {
    if (sum(keep) < 4L) break
    fit <- stats::lm.fit(X[keep, , drop = FALSE], d[keep])
    r <- as.numeric(d - X %*% fit$coefficients)
    s <- max(stats::mad(r[keep]), 1e-6)
    # A very regular front face gives a tiny MAD, so 4 MAD alone would drop front boxes
    # that are only slightly off the plane (e.g. at the image border). A box is moved
    # behind only if it is also closer to the group behind than to the front plane.
    half_gap <- if (any(!keep)) abs(min(0, stats::median(r[!keep]))) / 2 else 0
    add <- !keep & r > -max(2 * s, half_gap)
    # When separate stacks (a clear gap) were split by their raw disparity, a box of the
    # group behind is never brought back by the plane: a front group confined to a corner
    # of the frame gives a plane that extrapolates badly over the rest of it. Without a
    # gap (one face seen obliquely) the plane is what brings back the far part of the face.
    if (by_raw && gap >= 0.2) add <- add & d > ro$thr
    newk <- (keep & r > -max(4 * s, half_gap)) | add
    if (identical(newk, keep)) break
    keep <- newk
  }
  out <- keep_all
  out[ok] <- keep
  out
}

# Resolve the Depth Anything V2 model once per run. `every`: the depth map is estimated
# on one inferred frame out of `every` and reused in between.
.first_plane_ctx <- function(dir, threads, use_gpu, device_id, lib_path, every = 1L,
                             long_side = 308L, hold = 10L) {
  model_file <- pliman_download_model(model = .resolve_model_name("depth-anything-v2"), dir = dir)
  env <- new.env(parent = emptyenv())
  env$model_file <- model_file
  env$threads <- as.integer(threads)
  env$use_gpu <- isTRUE(use_gpu)
  env$device_id <- as.integer(device_id)
  env$lib_path <- lib_path
  # Longer side of the network input. Only the depth order of whole stacks matters
  # here: on test frames 308 px kept the decision of 518 px for >98% of the boxes,
  # at about 60% of the cost (the DPT head dominates and scales with the input).
  env$long_side <- as.integer(long_side)
  env$every <- max(1L, as.integer(every))
  env$cache <- NULL
  env$age <- 0L
  # Hysteresis over frames: once two planes were found, the filter stays on until the
  # separation drops below `hysteresis` times the threshold, so frames whose separation
  # hovers around the threshold do not switch it on and off (flicker in videos).
  env$active <- FALSE
  env$hysteresis <- 0.85
  env$off_run <- 0L
  # Filter calls (inferred frames) in which the last front-plane level is kept after the
  # split weakens, before the filter switches off (see `first_plane_hold`).
  env$hold_off <- max(0L, as.integer(hold))
  env$front_min <- NULL
  env$last_kept <- NULL
  env
}

# Disparity map (x-first, 1/4 of the frame resolution) of an RGB frame buffer
# (raw, dim c(3, w, h)) or of an image array (w x h x channels). The input is resized
# with its aspect ratio preserved, both sides multiples of the 14 px ViT patch.
.first_plane_depth <- function(bm, w, h, ctx, is_frame = TRUE) {
  sc <- ctx$long_side / max(w, h)
  in_w <- max(14L, as.integer(round(w * sc / 14) * 14))
  in_h <- max(14L, as.integer(round(h * sc / 14) * 14))
  tensor <- if (isTRUE(is_frame)) {
    frame_nchw_cpp(bm, in_w, in_h, c(0.485, 0.456, 0.406), c(0.229, 0.224, 0.225))
  } else {
    .da3_preprocess(bm, in_w, in_h)
  }
  ow <- max(16L, as.integer(round(w / 4)))
  oh <- max(16L, as.integer(round(h / 4)))
  D <- .with_gpu_fallback(function(gpu) {
    run_depth_anything_cpp(
      tensor_vec = tensor, in_w = in_w, in_h = in_h,
      orig_w = ow, orig_h = oh, model_path = ctx$model_file, lib_path = ctx$lib_path,
      num_threads = ctx$threads, use_gpu = gpu, device_id = ctx$device_id
    )
  }, use_gpu = ctx$use_gpu, what = "First-plane depth estimation")
  list(depth = D, scale = ow / w, w = w, h = h)
}

# Indices of the boxes (xmin, ymin, xmax, ymax in frame pixels) on the first plane.
.first_plane_filter <- function(bm, boxes, w, h, ctx, separation = 5, is_frame = TRUE) {
  n <- nrow(boxes)
  if (is.null(n)) return(integer(0))
  if (n < 8L) return(seq_len(n))
  dm <- ctx$cache
  if (is.null(dm) || ctx$age >= ctx$every || dm$w != w || dm$h != h) {
    dm <- .first_plane_depth(bm, w, h, ctx, is_frame = is_frame)
    ctx$cache <- dm
    ctx$age <- 0L
    ctx$cache_id <- (if (is.null(ctx$cache_id)) 0L else ctx$cache_id) + 1L
  }
  ctx$age <- ctx$age + 1L
  b <- boxes[, 1:4, drop = FALSE]
  storage.mode(b) <- "double"
  disp <- box_center_median_cpp(dm$depth, b, dm$scale, 0.5)
  u <- (b[, 1] + b[, 3]) / (2 * w)
  v <- (b[, 2] + b[, 4]) / (2 * h)
  sep_eff <- if (isTRUE(ctx$active)) separation * ctx$hysteresis else separation
  keep <- .first_plane_keep(disp, u, v, separation = sep_eff)
  # objects at least as near as the front plane of the last accepted split (relative depth
  # keeps nearly the same scale between consecutive frames)
  near_prev <- function() is.finite(disp) & disp >= ctx$front_min
  split_ok <- isTRUE(attr(keep, "sep") >= sep_eff)
  # A split that sets apart only one or two boxes (e.g. a box at the frame edge with a
  # spurious disparity) is not a plane behind: it neither filters nor switches the filter
  # on, which would otherwise take its odd front level as the reference of later frames.
  if (split_ok && sum(!keep) < max(3L, ceiling(0.02 * n))) {
    split_ok <- FALSE
    keep <- rep(TRUE, n)
  }
  # Likewise, two planes are first recognised only with sizeable groups (a post
  # or a protruding log nearer than the rest is not the front of a stack, nor a few far
  # objects a stack behind it). Once the filter is on, the front group may shrink, as the
  # camera passes the end of a stack.
  if (split_ok && !isTRUE(ctx$active) &&
      min(sum(keep), sum(!keep)) < max(5L, ceiling(0.05 * n))) {
    split_ok <- FALSE
    keep <- rep(TRUE, n)
  }
  if (split_ok) {
    was_active <- isTRUE(ctx$active)
    ctx$active <- TRUE
    ctx$off_run <- 0L
    # A front plane does not double from one frame to the next. When only a few front
    # objects are left (e.g. as the camera passes the end of a stack), the clearest split
    # may instead separate the stack behind from what lies further away, and keep the
    # stack behind: such a jump is rejected in favour of the front-plane level.
    if (was_active && !is.null(ctx$front_min) && !is.null(ctx$last_kept) &&
        sum(keep) > 2 * ctx$last_kept + 5) {
      keep <- near_prev()
    } else {
      # nearest-plane level of this frame: the lowest disparity among the kept objects
      kd <- disp[keep & is.finite(disp)]
      ctx$front_min <- if (length(kd)) min(kd) else NULL
    }
  } else if (isTRUE(ctx$active)) {
    # The split weakened, e.g. only a few front objects are still detected as the camera
    # passes the end of the stack. For a few frames, keep only the objects at least as
    # near as the front plane of the last split frame, so the objects behind do not
    # reappear.
    ctx$off_run <- (if (is.null(ctx$off_run)) 0L else ctx$off_run) + 1L
    if (ctx$off_run <= ctx$hold_off && !is.null(ctx$front_min)) {
      keep <- near_prev()
    } else {
      ctx$active <- FALSE
      ctx$front_min <- NULL
      ctx$last_kept <- NULL
    }
  }
  if (isTRUE(ctx$active)) ctx$last_kept <- sum(keep)
  which(keep)
}

# Colour lookup table (raw RGB triplets) for the depth view of video_detect_dl().
.depth_view_lut <- function(palette = "Inferno", n = 256L) {
  cols <- if (length(palette) > 1L) {
    grDevices::colorRampPalette(palette)(n)
  } else {
    tryCatch(grDevices::hcl.colors(n, palette),
             error = function(e) cli::cli_abort(c(
               "{.arg depth_palette} must be a palette name of {.fn grDevices::hcl.colors} or a vector of colours.",
               "i" = "e.g. {.val Inferno}, {.val Viridis}, {.val Mako}, {.val Spectral} or {.code c(\"black\", \"white\")}."
             )))
  }
  as.raw(grDevices::col2rgb(cols))
}

# Replace, in place, the frame buffer `bm` (dim c(3, w, h)) by the colour-mapped
# disparity (near = last colour of the palette). `region` (x1, y1, x2, y2) is the part of
# the frame the depth covers: the ROI crop on inferred frames, NULL to reuse the last
# one. The depth map of the first-plane filter is reused when it was estimated on this
# frame; otherwise it is estimated here, at most once every `refresh` frames. The colour
# range follows the 2nd-98th percentiles of the map, smoothed over time so the colours
# do not flicker between frames.
.first_plane_paint <- function(bm, w, h, ctx, region = NULL, frame = 0L, refresh = 1L,
                               alpha = 1, dim_outside = 0.35) {
  if (!is.null(region)) ctx$paint_region <- as.integer(region)
  region <- ctx$paint_region
  if (is.null(region)) region <- c(0L, 0L, as.integer(w), as.integer(h))
  rw <- region[3] - region[1]
  rh <- region[4] - region[2]
  if (rw < 2L || rh < 2L) return(invisible(FALSE))
  dm <- ctx$cache
  cid <- if (is.null(ctx$cache_id)) 0L else ctx$cache_id
  stale <- is.null(dm) || dm$w != rw || dm$h != rh
  if (!stale && identical(cid, ctx$paint_id)) {
    # same map as the last painted frame: refresh it every `refresh` frames
    stale <- (frame - (if (is.null(ctx$paint_frame)) -Inf else ctx$paint_frame)) >= refresh
  }
  if (stale) {
    full <- region[1] == 0L && region[2] == 0L && rw == w && rh == h
    feed <- if (full) bm else crop_bgr_cpp(bm, region[1], region[2], region[3], region[4])
    dm <- .first_plane_depth(feed, rw, rh, ctx)
    ctx$cache <- dm
    # the filter of the next inferred frame estimates its own map
    ctx$age <- ctx$every
    cid <- cid + 1L
    ctx$cache_id <- cid
  }
  if (!identical(cid, ctx$paint_id)) {
    d <- dm$depth
    d <- d[is.finite(d)]
    if (length(d) > 20000L) d <- d[seq.int(1L, length(d), length.out = 20000L)]
    if (length(d)) {
      q <- stats::quantile(d, c(0.02, 0.98), names = FALSE)
      if (is.null(ctx$paint_lo)) {
        ctx$paint_lo <- q[1]
        ctx$paint_hi <- q[2]
      } else {
        ctx$paint_lo <- 0.8 * ctx$paint_lo + 0.2 * q[1]
        ctx$paint_hi <- 0.8 * ctx$paint_hi + 0.2 * q[2]
      }
    }
    ctx$paint_id <- cid
    ctx$paint_frame <- frame
  }
  if (is.null(ctx$paint_lo)) return(invisible(FALSE))
  depth_paint_rgb_cpp(bm, dm$depth, region[1], region[2], rw, rh, ctx$lut,
                      ctx$paint_lo, ctx$paint_hi, alpha = alpha, dim_outside = dim_outside)
  invisible(TRUE)
}

# Separation threshold from the `first_plane` argument (TRUE = 5, a number = itself,
# FALSE = NA, i.e. no filter).
.first_plane_separation <- function(first_plane) {
  if (!(is.logical(first_plane) || is.numeric(first_plane)) || length(first_plane) != 1L ||
      is.na(first_plane) || (is.numeric(first_plane) && !is.logical(first_plane) && first_plane <= 0)) {
    cli::cli_abort("{.arg first_plane} must be {.code TRUE}, {.code FALSE} or a positive separation (e.g. {.code first_plane = 5}).")
  }
  if (isTRUE(first_plane)) 5 else if (is.numeric(first_plane) && !is.logical(first_plane)) as.numeric(first_plane) else NA_real_
}

# First-plane filter for a single image (image_detect_dl(), image_segment_dl()): indices
# of the boxes (data frame with xmin, ymin, xmax, ymax) on the front plane. Single
# images use a 518 px input (the native size of Depth Anything V2).
# An elongated image (longer side more than twice the shorter, e.g. a mosaic from
# video_mosaic()) is processed in square windows of the shorter side, overlapping by
# a quarter: one depth map of the whole image would leave the shorter side with only a few
# depth pixels per object, and a mosaic joins views from different camera positions, so
# the depth order of its far ends is not comparable anyway. Each box is decided in the
# window whose centre is nearest to its own, from all the boxes of that window.
.first_plane_image <- function(mat, boxes, separation, engine, threads, device_id, dir, verbose) {
  n <- if (is.data.frame(boxes)) nrow(boxes) else 0L
  if (n < 8L) {
    if (isTRUE(verbose) && n > 0L) {
      cli::cli_alert_info("First-plane filter skipped: fewer than 8 detections.")
    }
    return(seq_len(n))
  }
  if (inherits(mat, c("Image", "image"))) mat <- image_data(mat)
  # Interleaved RGB bytes, the layout of video frames: windows are then cut and resized
  # to the depth input in C++ (frame_nchw_cpp()), several times faster than resizing
  # the planar image in R
  bm <- image_to_rgb_buffer_cpp(mat)
  use_gpu <- identical(engine, "gpu")
  ctx <- .first_plane_ctx(dir = dir, threads = threads, use_gpu = use_gpu, device_id = device_id,
                          lib_path = pliman_onnx_library_path(engine = engine), long_side = 518L)
  d <- dim(mat)
  b <- as.matrix(boxes[, c("xmin", "ymin", "xmax", "ymax")])
  storage.mode(b) <- "double"
  img_w <- d[1]
  img_h <- d[2]
  n_win <- 1L
  if (max(img_w, img_h) <= 2 * min(img_w, img_h)) {
    keep <- .first_plane_filter(bm, b, img_w, img_h, ctx, separation = separation, is_frame = TRUE)
  } else {
    horiz <- img_w >= img_h
    long <- if (horiz) img_w else img_h
    win <- min(img_w, img_h)
    # windows overlap by a quarter: every box keeps some context on both sides, with
    # fewer depth passes than a half overlap (same decisions on the test mosaics)
    step <- max(1L, as.integer(round(win * 0.75)))
    starts <- unique(c(seq(0L, long - win, by = step), long - win))
    n_win <- length(starts)
    centres <- starts + win / 2
    pos <- if (horiz) (b[, 1] + b[, 3]) / 2 else (b[, 2] + b[, 4]) / 2
    owner <- vapply(pos, function(p) which.min(abs(centres - p)), integer(1))
    keep_all <- rep(TRUE, n)
    for (k in seq_along(starts)) {
      own <- which(owner == k)
      if (!length(own)) next
      s0 <- starts[k]
      inside <- which(pos >= s0 & pos < s0 + win)
      if (length(inside) < 8L) next
      sub <- if (horiz) crop_bgr_cpp(bm, s0, 0L, s0 + win, img_h) else crop_bgr_cpp(bm, 0L, s0, img_w, s0 + win)
      bb <- b[inside, , drop = FALSE]
      if (horiz) bb[, c(1, 3)] <- bb[, c(1, 3)] - s0 else bb[, c(2, 4)] <- bb[, c(2, 4)] - s0
      # every window is an independent image: no depth map or plane state carried over
      ctx$cache <- NULL; ctx$age <- 0L; ctx$active <- FALSE; ctx$off_run <- 0L
      ctx$front_min <- NULL; ctx$last_kept <- NULL
      kk <- .first_plane_filter(sub, bb, dim(sub)[2], dim(sub)[3], ctx,
                                separation = separation, is_frame = TRUE)
      dropped <- setdiff(inside, inside[kk])
      keep_all[intersect(dropped, own)] <- FALSE
    }
    keep <- which(keep_all)
  }
  if (isTRUE(verbose)) {
    win_txt <- if (n_win > 1L) paste0(" (elongated image: ", n_win, " overlapping windows)") else ""
    if (length(keep) < n) {
      cli::cli_alert_success("First-plane filter: kept {length(keep)} of {n} detections (removed {n - length(keep)} behind the front plane){win_txt}.")
    } else {
      cli::cli_alert_info("First-plane filter: a single plane found; all {n} detections kept{win_txt}.")
    }
  }
  keep
}

# Keep the instances `idx_keep` of a detection / instance-segmentation result (boxes,
# contours, features and the instance label map, renumbered 1..k), as done by the
# `classes` filter of image_segment_dl().
.subset_instances <- function(res, idx_keep) {
  if (is.null(res$boxes) || nrow(res$boxes) == 0L || length(idx_keep) == nrow(res$boxes)) return(res)
  idx_keep <- as.integer(idx_keep)
  res$boxes <- res$boxes[idx_keep, , drop = FALSE]
  if ("id" %in% names(res$boxes)) res$boxes$id <- seq_len(nrow(res$boxes))
  rownames(res$boxes) <- NULL
  if (!is.null(res$contours) && length(res$contours) > 0L) {
    res$contours <- res$contours[idx_keep[idx_keep <= length(res$contours)]]
  }
  if (!is.null(res$features) && is.data.frame(res$features) && nrow(res$features) >= max(idx_keep, 0L)) {
    res$features <- res$features[idx_keep, , drop = FALSE]
    if (nrow(res$features) > 0L) res$features$id <- seq_len(nrow(res$features))
    rownames(res$features) <- NULL
  }
  if (!is.null(res$labels) && inherits(res$labels, c("Image", "image"))) {
    remap_labels_cpp(res$labels, idx_keep)
    res$mask <- NULL
  }
  if ("label" %in% names(res$boxes)) {
    lbl <- res$boxes$label
    cnt_names <- if (is.data.frame(res$counts) && ncol(res$counts) == 2L) names(res$counts) else c("class", "count")
    tb <- table(factor(lbl, levels = unique(lbl)))
    res$counts <- stats::setNames(data.frame(names(tb), as.integer(tb), stringsAsFactors = FALSE), cnt_names)
    res$summary <- if (length(lbl) > 0L) .format_detection_summary(lbl) else "0 objects"
  }
  res
}
