# ==============================================================================
# Hybrid SAM 2.1 + Fast Local Border-Contrast Instance Segmentation Helpers
# ==============================================================================

.resolve_sam_auto_engine <- function(engine = c("auto", "gpu", "cpu")) {
  engine <- match.arg(engine)
  if (!identical(engine, "auto")) {
    return(engine)
  }
  lib_gpu <- tryCatch(pliman_onnx_lib_path(engine = "gpu"), error = function(e) NULL)
  if (is.null(lib_gpu) || !file.exists(lib_gpu)) {
    return("cpu")
  }
  provs <- suppressMessages(
    tryCatch(onnx_available_providers(engine = "gpu"), error = function(e) character(0))
  )
  if (any(grepl("Dml|CUDA|Tensorrt|CoreML", provs, ignore.case = TRUE))) "gpu" else "cpu"
}

.otsu_threshold_vec <- function(x) {
  vals <- x[is.finite(x)]
  if (length(vals) < 16L) {
    return(0.5)
  }
  rng <- range(vals)
  if ((rng[2] - rng[1]) < 1e-6) {
    return(0.5)
  }
  bins <- pmin(255L, pmax(0L, as.integer(floor(vals * 255.0)))) + 1L
  hist_cnt <- tabulate(bins, nbins = 256L)
  total <- sum(hist_cnt)
  if (total <= 0) {
    return(0.5)
  }
  levels <- seq(0.0, 255.0, by = 1.0)
  sum_all <- sum(levels * hist_cnt)
  w_bg <- 0.0
  sum_bg <- 0.0
  best_var <- -1.0
  best_t <- 127.0
  for (i in seq_len(256L)) {
    w_bg <- w_bg + hist_cnt[i]
    if (w_bg == 0.0) next
    w_fg <- total - w_bg
    if (w_fg == 0.0) break
    sum_bg <- sum_bg + (i - 1.0) * hist_cnt[i]
    m_bg <- sum_bg / w_bg
    m_fg <- (sum_all - sum_bg) / w_fg
    var_between <- w_bg * w_fg * (m_bg - m_fg) * (m_bg - m_fg)
    if (var_between > best_var) {
      best_var <- var_between
      best_t <- i - 1.0
    }
  }
  best_t / 255.0
}

# Fast pixel-accurate foreground segmentation inside a padded box crop on uniform
# high-contrast backgrounds. Returns an (N x 2) contour matrix in image coords
# or NULL when the crop is low-contrast / textured / clipped so SAM handles it.
.segment_box_local_contrast <- function(mat,
                                        bx,
                                        fill_hull = TRUE,
                                        min_area = 15,
                                        n_points = 40L,
                                        strict = TRUE) {
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  n_ch <- if (length(dims) >= 3L) dims[3] else 1L

  bw <- bx[3] - bx[1]
  bh <- bx[4] - bx[2]
  if (!is.finite(bw) || !is.finite(bh) || bw < 4 || bh < 4) {
    return(NULL)
  }

  pad <- max(4L, as.integer(round(0.10 * max(bw, bh))))
  x1 <- max(1L, as.integer(floor(bx[1] - pad)))
  x2 <- min(orig_w, as.integer(ceiling(bx[3] + pad)))
  y1 <- max(1L, as.integer(floor(bx[2] - pad)))
  y2 <- min(orig_h, as.integer(ceiling(bx[4] + pad)))
  sw <- x2 - x1 + 1L
  sh <- y2 - y1 + 1L
  if (sw < 10L || sh < 10L) {
    return(NULL)
  }

  sub <- if (n_ch > 1L) mat[x1:x2, y1:y2, , drop = FALSE] else mat[x1:x2, y1:y2, drop = FALSE]
  sub_num <- if (is.raw(sub)) {
    array(as.numeric(sub) / 255.0, dim = dim(sub))
  } else {
    s <- as.numeric(sub)
    if (max(s, na.rm = TRUE) > 1.5) s <- s / 255.0
    array(s, dim = dim(sub))
  }

  lum <- if (n_ch >= 3L) {
    0.299 * sub_num[, , 1] + 0.587 * sub_num[, , 2] + 0.114 * sub_num[, , 3]
  } else {
    matrix(sub_num, nrow = sw, ncol = sh)
  }

  b_mask <- matrix(FALSE, nrow = sw, ncol = sh)
  b_mask[1:2, ] <- TRUE
  b_mask[(sw - 1L):sw, ] <- TRUE
  b_mask[, 1:2] <- TRUE
  b_mask[, (sh - 1L):sh] <- TRUE

  bg_lum <- lum[b_mask]
  cx1 <- max(1L, as.integer(round(sw * 0.30)))
  cx2 <- min(sw, as.integer(round(sw * 0.70)))
  cy1 <- max(1L, as.integer(round(sh * 0.30)))
  cy2 <- min(sh, as.integer(round(sh * 0.70)))
  fg_lum <- lum[cx1:cx2, cy1:cy2]

  if (isTRUE(strict)) {
    bg_sd <- stats::sd(bg_lum)
    contrast <- abs(stats::median(fg_lum) - stats::median(bg_lum))
    if (!is.finite(bg_sd) || !is.finite(contrast) || bg_sd >= 0.055 || contrast <= 0.22) {
      return(NULL)
    }
  }

  # Euclidean RGB distance from the median border color separates both dark objects on
  # white backgrounds and bright objects on dark backgrounds without fixing polarity.
  if (n_ch >= 3L) {
    r_bg <- stats::median(sub_num[, , 1][b_mask])
    g_bg <- stats::median(sub_num[, , 2][b_mask])
    b_bg <- stats::median(sub_num[, , 3][b_mask])
    dist_map <- sqrt(
      (sub_num[, , 1] - r_bg)^2 +
      (sub_num[, , 2] - g_bg)^2 +
      (sub_num[, , 3] - b_bg)^2
    )
  } else {
    dist_map <- abs(lum - stats::median(bg_lum))
  }

  d_max <- max(dist_map)
  if (!is.finite(d_max) || d_max < 1e-4) {
    return(NULL)
  }
  dist_norm <- dist_map / d_max
  th <- .otsu_threshold_vec(dist_norm)
  m_crop <- dist_norm > th

  if (isTRUE(fill_hull)) {
    m_crop <- (fill_holes_cpp(m_crop) > 0)
  }

  lbl <- bwlabel_cpp(m_crop)
  max_lbl <- max(lbl)
  if (max_lbl <= 0L) {
    return(NULL)
  }

  best_id <- 0L
  if (max_lbl == 1L) {
    best_id <- 1L
  } else {
    # Pick component covering box center; fallback to largest inside inner 50% core
    c_lbl <- lbl[as.integer(round(sw / 2)), as.integer(round(sh / 2))]
    if (c_lbl > 0L) {
      best_id <- c_lbl
    } else {
      ix1 <- max(1L, as.integer(round(sw * 0.25)))
      ix2 <- min(sw, as.integer(round(sw * 0.75)))
      iy1 <- max(1L, as.integer(round(sh * 0.25)))
      iy2 <- min(sh, as.integer(round(sh * 0.75)))
      core_lbl <- lbl[ix1:ix2, iy1:iy2]
      core_pos <- core_lbl[core_lbl > 0L]
      if (length(core_pos) == 0L) return(NULL)
      best_id <- which.max(tabulate(core_pos, nbins = max_lbl))
    }
  }

  m_best <- (lbl == best_id)
  area_px <- .mask_npix(m_best)
  box_area <- bw * bh

  if (isTRUE(strict)) {
    if (area_px < max(min_area, 0.15 * box_area) || area_px > 0.95 * box_area) {
      return(NULL)
    }
    border_hits <- .mask_npix(m_best[b_mask])
    if (border_hits / .mask_npix(b_mask) >= 0.35) {
      return(NULL)
    }
    pos_idx <- which(m_best, arr.ind = TRUE)
    obj_cx <- x1 + mean(pos_idx[, 1]) - 1.0
    obj_cy <- y1 + mean(pos_idx[, 2]) - 1.0
    bx_cx <- (bx[1] + bx[3]) / 2.0
    bx_cy <- (bx[2] + bx[4]) / 2.0
    if (abs(obj_cx - bx_cx) > 0.35 * max(bw, bh) || abs(obj_cy - bx_cy) > 0.35 * max(bw, bh)) {
      return(NULL)
    }
  } else if (area_px < min_area) {
    return(NULL)
  }

  lbl_single <- matrix(ifelse(m_best, 1L, 0L), nrow = sw, ncol = sh)
  cnts <- extract_contours_cpp(lbl_single)
  if (length(cnts) == 0L || is.null(cnts[[1]]) || nrow(cnts[[1]]) < 3L) {
    return(NULL)
  }

  cnt <- cnts[[1]]
  # extract_contours_cpp returns 1-based pixel coordinates
  cnt[, 1] <- (cnt[, 1] - 1.0) + x1
  cnt[, 2] <- (cnt[, 2] - 1.0) + y1

  if (!is.null(n_points) && !is.na(n_points) && n_points > 0L) {
    n_cur <- nrow(cnt)
    target_n <- min(as.integer(n_points), n_cur)
    if (n_cur > target_n && target_n >= 3L) {
      sampled_idx <- round(seq(1, n_cur, length.out = target_n + 1L)[-(target_n + 1L)])
      cnt <- cnt[sampled_idx, , drop = FALSE]
    }
  }
  cnt
}

# Routes isolated uniform-background boxes through local Otsu contrast and sends all
# touching/crowded or complex-background boxes in one batch to SAM 2.1.
.segment_boxes_hybrid <- function(im_obj,
                                  boxes,
                                  method = c("auto", "sam", "threshold"),
                                  threshold = 0.5,
                                  fill_hull = TRUE,
                                  min_area = 15,
                                  n_points = 40L,
                                  batch_size = 16L,
                                  box_margin = 0.05,
                                  crop = "auto",
                                  engine = c("auto", "gpu", "cpu"),
                                  device_id = -1,
                                  verbose = FALSE) {
  method <- match.arg(method)
  engine <- match.arg(engine)

  if (is.null(boxes) || nrow(boxes) == 0L) {
    return(list(contours = list(), masks = list(), n_fast = 0L, n_sam = 0L))
  }

  if (identical(method, "sam")) {
    sam_res <- .sam_segment_boxes(
      im_obj,
      boxes = boxes,
      threshold = threshold,
      fill_hull = fill_hull,
      min_area = min_area,
      n_points = n_points,
      batch_size = batch_size,
      box_margin = box_margin,
      crop = crop,
      engine = engine,
      device_id = device_id,
      verbose = verbose
    )
    return(list(
      contours = sam_res$contours,
      masks = sam_res$masks,
      n_fast = 0L,
      n_sam = nrow(boxes)
    ))
  }

  mat <- if (inherits(im_obj, c("Image", "image"))) image_data(im_obj) else im_obj
  n <- nrow(boxes)
  boxes_px <- as.matrix(boxes[, c("xmin", "ymin", "xmax", "ymax"), drop = FALSE])
  conts <- vector("list", n)
  need_sam <- rep(TRUE, n)

  if (identical(method, "auto")) {
    for (k in seq_len(n)) {
      bx <- boxes_px[k, ]
      if (n > 1L) {
        ov <- (boxes_px[-k, 1] <= bx[3] + 3.0) & (boxes_px[-k, 3] >= bx[1] - 3.0) &
              (boxes_px[-k, 2] <= bx[4] + 3.0) & (boxes_px[-k, 4] >= bx[2] - 3.0)
        if (any(ov)) next
      }
      cnt <- tryCatch(
        .segment_box_local_contrast(
          mat, bx,
          fill_hull = fill_hull,
          min_area = min_area,
          n_points = n_points,
          strict = TRUE
        ),
        error = function(e) NULL
      )
      if (!is.null(cnt)) {
        conts[[k]] <- cnt
        need_sam[k] <- FALSE
      }
    }
  } else {
    # method == "threshold": force non-strict Otsu contrast on all boxes, fallback to SAM if NULL
    for (k in seq_len(n)) {
      bx <- boxes_px[k, ]
      cnt <- tryCatch(
        .segment_box_local_contrast(
          mat, bx,
          fill_hull = fill_hull,
          min_area = min_area,
          n_points = n_points,
          strict = FALSE
        ),
        error = function(e) NULL
      )
      if (!is.null(cnt)) {
        conts[[k]] <- cnt
        need_sam[k] <- FALSE
      }
    }
  }

  idx_sam <- which(need_sam)
  if (length(idx_sam) > 0L) {
    sam_res <- .sam_segment_boxes(
      im_obj,
      boxes = boxes[idx_sam, , drop = FALSE],
      threshold = threshold,
      fill_hull = fill_hull,
      min_area = min_area,
      n_points = n_points,
      batch_size = batch_size,
      box_margin = box_margin,
      crop = crop,
      engine = engine,
      device_id = device_id,
      verbose = verbose
    )
    for (m in seq_along(idx_sam)) {
      conts[[idx_sam[m]]] <- sam_res$contours[[m]]
    }
  }

  list(
    contours = conts,
    masks = list(),
    n_fast = as.integer(n - length(idx_sam)),
    n_sam = as.integer(length(idx_sam))
  )
}
