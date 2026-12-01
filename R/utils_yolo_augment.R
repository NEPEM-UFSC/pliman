# ==============================================================================
# DEDICATED OFFLINE AUGMENTATION HELPERS & SINGLE-OPERATION WRAPPERS
# ==============================================================================

.img_to_float_3ch <- function(im) {
  u <- if (inherits(im, c("Image", "image"))) image_data(im) else unclass(im)
  d <- dim(u)
  arr <- if (is.raw(u)) as.numeric(u) / 255.0 else as.numeric(u)
  if (max(arr, na.rm = TRUE) > 1.5) arr <- arr / 255.0
  if (length(d) == 2L) {
    out <- array(0.0, dim = c(d[1], d[2], 3L))
    dim(arr) <- d
    out[, , 1L] <- arr
    out[, , 2L] <- arr
    out[, , 3L] <- arr
    return(out)
  }
  dim(arr) <- d
  nch <- d[3]
  if (nch == 1L) {
    out <- array(0.0, dim = c(d[1], d[2], 3L))
    out[, , 1L] <- arr[, , 1L]
    out[, , 2L] <- arr[, , 1L]
    out[, , 3L] <- arr[, , 1L]
    return(out)
  }
  if (nch >= 3L) {
    return(arr[, , 1L:3L, drop = FALSE])
  }
  out <- array(0.0, dim = c(d[1], d[2], 3L))
  out[, , 1L] <- arr[, , 1L]
  out[, , 2L] <- arr[, , 2L]
  out[, , 3L] <- arr[, , 1L]
  out
}

.poly_area_shoelace <- function(xs, ys) {
  n <- length(xs)
  if (n < 3L) return(0.0)
  x_next <- c(xs[-1L], xs[1L])
  y_next <- c(ys[-1L], ys[1L])
  0.5 * abs(sum(xs * y_next - x_next * ys))
}

# Distinguish YOLO Pose lines (class cx cy w h [kx ky kv]...) from segmentation polygons
# whose vertex count N satisfies (2*N - 4) %% 3 == 0 (e.g., N = 50 -> 101 values).
.is_yolo_pose_vals <- function(vals, task = NULL) {
  if (!is.null(task) && nzchar(task[1L])) {
    if (identical(task[1L], "pose")) {
      return(length(vals) >= 8L && (length(vals) - 5L) %% 3L == 0L)
    }
    return(FALSE)
  }
  if (length(vals) < 8L || (length(vals) - 5L) %% 3L != 0L) return(FALSE)
  kv <- vals[seq.int(8L, length(vals), by = 3L)]
  all(kv %in% c(0, 1, 2))
}

# Sutherland-Hodgman polygon clipping against axis-aligned [x1, x2] x [y1, y2]
.clip_poly_rect <- function(xs, ys, x1, y1, x2, y2) {
  if (length(xs) < 3L) return(list(x = numeric(0), y = numeric(0)))

  clip_edge <- function(px, py, inside_fn, intersect_fn) {
    n <- length(px)
    if (n == 0L) return(list(x = numeric(0), y = numeric(0)))
    ox <- numeric(0)
    oy <- numeric(0)
    sx <- px[n]
    sy <- py[n]
    s_in <- inside_fn(sx, sy)
    for (i in seq_len(n)) {
      ex <- px[i]
      ey <- py[i]
      e_in <- inside_fn(ex, ey)
      if (e_in) {
        if (!s_in) {
          pt <- intersect_fn(sx, sy, ex, ey)
          ox <- c(ox, pt[1L]); oy <- c(oy, pt[2L])
        }
        ox <- c(ox, ex); oy <- c(oy, ey)
      } else if (s_in) {
        pt <- intersect_fn(sx, sy, ex, ey)
        ox <- c(ox, pt[1L]); oy <- c(oy, pt[2L])
      }
      sx <- ex; sy <- ey; s_in <- e_in
    }
    list(x = ox, y = oy)
  }

  # Left: x >= x1
  p <- clip_edge(
    xs, ys,
    function(x, y) x >= x1,
    function(ax, ay, bx, by) {
      dx <- bx - ax
      t <- if (abs(dx) < 1e-12) 0.0 else (x1 - ax) / dx
      c(x1, ay + t * (by - ay))
    }
  )
  # Right: x <= x2
  p <- clip_edge(
    p$x, p$y,
    function(x, y) x <= x2,
    function(ax, ay, bx, by) {
      dx <- bx - ax
      t <- if (abs(dx) < 1e-12) 0.0 else (x2 - ax) / dx
      c(x2, ay + t * (by - ay))
    }
  )
  # Top: y >= y1
  p <- clip_edge(
    p$x, p$y,
    function(x, y) y >= y1,
    function(ax, ay, bx, by) {
      dy <- by - ay
      t <- if (abs(dy) < 1e-12) 0.0 else (y1 - ay) / dy
      c(ax + t * (bx - ax), y1)
    }
  )
  # Bottom: y <= y2
  p <- clip_edge(
    p$x, p$y,
    function(x, y) y <= y2,
    function(ax, ay, bx, by) {
      dy <- by - ay
      t <- if (abs(dy) < 1e-12) 0.0 else (y2 - ay) / dy
      c(ax + t * (bx - ax), y2)
    }
  )
  p
}

.yolo_init_aug_counters <- function(dir_path) {
  env <- new.env(hash = TRUE, parent = emptyenv())
  if (!dir.exists(dir_path)) return(env)
  bnames <- list.files(dir_path, full.names = FALSE)
  aug_bnames <- bnames[grepl("_aug[0-9]+", bnames, ignore.case = TRUE)]
  if (length(aug_bnames) == 0L) return(env)
  stems <- sub("_aug[0-9]+.*$", "", aug_bnames, ignore.case = TRUE)
  nums <- suppressWarnings(as.integer(sub("^.*_aug([0-9]+).*$", "\\1", aug_bnames, ignore.case = TRUE)))
  valid <- nzchar(stems) & !is.na(nums)
  stems <- stems[valid]
  nums <- nums[valid]
  for (idx in seq_along(stems)) {
    st <- stems[idx]
    cur <- env[[st]]
    if (is.null(cur) || nums[idx] > cur) {
      env[[st]] <- nums[idx]
    }
  }
  env
}

.yolo_next_aug_idx <- function(env, stem) {
  cur <- env[[stem]]
  nxt <- if (is.null(cur)) 1L else as.integer(cur) + 1L
  env[[stem]] <- nxt
  nxt
}

.sample_shear_deg <- function(s) {
  if (is.null(s) || isFALSE(s)) return(0.0)
  s <- suppressWarnings(as.numeric(s))
  s <- s[!is.na(s)]
  if (length(s) == 0L) return(0.0)
  if (length(s) == 1L) {
    if (s == 0) return(0.0)
    lim <- min(70.0, abs(s))
    return(stats::runif(1L, -lim, lim))
  }
  s_min <- max(-70.0, min(s))
  s_max <- min(70.0, max(s))
  if (s_min == 0 && s_max == 0) return(0.0)
  if (s_min >= 0) {
    mag <- if (s_min == s_max) s_min else stats::runif(1L, s_min, s_max)
    return(sample(c(-1.0, 1.0), 1L) * mag)
  }
  stats::runif(1L, s_min, s_max)
}

# 2D Shear around image center (preserves parallel lines and exact area)
.yolo_shear_image_labels <- function(img,
                                     lines,
                                     shear_x = 0,
                                     shear_y = 0,
                                     deg_x = shear_x,
                                     deg_y = shear_y,
                                     bg_col = "white",
                                     min_area = 0.10) {
  W <- dim(img)[1L]
  H <- dim(img)[2L]
  cm <- attr(img, "colormode") %||% "Color"
  nch <- if (length(dim(img)) >= 3L) dim(img)[3L] else 1L

  deg_x <- max(-70.0, min(70.0, as.numeric(deg_x[1L])))
  deg_y <- max(-70.0, min(70.0, as.numeric(deg_y[1L])))
  shx <- tan(deg_x * pi / 180.0)
  shy <- tan(deg_y * pi / 180.0)

  cx <- (W - 1.0) * 0.5
  cy <- (H - 1.0) * 0.5

  Tin  <- matrix(c(1, 0, -cx, 0, 1, -cy, 0, 0, 1), 3L, 3L, byrow = TRUE)
  Tout <- matrix(c(1, 0,  cx, 0, 1,  cy, 0, 0, 1), 3L, 3L, byrow = TRUE)
  Sx   <- matrix(c(1, shx, 0, 0, 1, 0, 0, 0, 1), 3L, 3L, byrow = TRUE)
  Sy   <- matrix(c(1, 0, 0, shy, 1, 0, 0, 0, 1), 3L, 3L, byrow = TRUE)
  M    <- Tout %*% Sx %*% Sy %*% Tin

  Sx_inv <- matrix(c(1, -shx, 0, 0, 1, 0, 0, 0, 1), 3L, 3L, byrow = TRUE)
  Sy_inv <- matrix(c(1, 0, 0, -shy, 1, 0, 0, 0, 1), 3L, 3L, byrow = TRUE)
  Minv   <- Tout %*% Sy_inv %*% Sx_inv %*% Tin

  bg_v <- if (is.numeric(bg_col)) {
    rep_len(as.numeric(bg_col), nch)
  } else {
    tryCatch(grDevices::col2rgb(bg_col)[, 1L] / 255.0, error = function(e) rep(1.0, nch))
  }

  warped <- image_warp_perspective_cpp(image_data(img), Minv, as.integer(W), as.integer(H), bg_v)
  if (nch == 1L && length(dim(warped)) == 3L) dim(warped) <- dim(warped)[1L:2L]
  out_im <- as_image(warped, colormode = cm)

  if (length(lines) == 0L) {
    return(list(image = out_im, labels = character(0)))
  }

  ang_ell <- seq(0, 2 * pi, length.out = 33L)[-33L]
  cos_ell <- cos(ang_ell)
  sin_ell <- sin(ang_ell)
  fmt <- function(v) sprintf("%.6f", v)
  new_lines <- character(0)

  for (ln in lines) {
    vals <- suppressWarnings(as.numeric(strsplit(trimws(ln), "\\s+")[[1L]]))
    if (length(vals) < 5L || anyNA(vals)) next
    cid <- as.integer(vals[1L])
    is_pose <- .is_yolo_pose_vals(vals)

    if (length(vals) == 5L || is_pose) {
      xc <- vals[2L] * W
      yc <- vals[3L] * H
      rx <- (vals[4L] * W) * 0.5
      ry <- (vals[5L] * H) * 0.5
      pts <- rbind(xc + rx * cos_ell, yc + ry * sin_ell, 1.0)
      tr <- M %*% pts
      tx <- tr[1L, ]; ty <- tr[2L, ]

      bx1 <- min(tx); bx2 <- max(tx)
      by1 <- min(ty); by2 <- max(ty)
      cx1 <- max(0.0, min(as.double(W), bx1))
      cx2 <- max(0.0, min(as.double(W), bx2))
      cy1 <- max(0.0, min(as.double(H), by1))
      cy2 <- max(0.0, min(as.double(H), by2))

      if ((cx2 - cx1) < 2.0 || (cy2 - cy1) < 2.0) next
      full_a <- max(1e-9, (bx2 - bx1) * (by2 - by1))
      if (((cx2 - cx1) * (cy2 - cy1)) / full_a < min_area) next

      box_str <- fmt(c((cx1 + cx2) / (2.0 * W), (cy1 + cy2) / (2.0 * H),
                       (cx2 - cx1) / W, (cy2 - cy1) / H))
      if (!is_pose) {
        new_lines <- c(new_lines, paste(c(cid, box_str), collapse = " "))
      } else {
        k_raw <- vals[6L:length(vals)]
        nk <- length(k_raw) %/% 3L
        k_out <- character(nk * 3L)
        for (k in seq_len(nk)) {
          kx <- k_raw[(k - 1L) * 3L + 1L] * W
          ky <- k_raw[(k - 1L) * 3L + 2L] * H
          kv <- as.integer(k_raw[(k - 1L) * 3L + 3L])
          if (kv > 0L) {
            tk <- M %*% c(kx, ky, 1.0)
            txk <- tk[1L]; tyk <- tk[2L]
            if (txk >= 0.0 && txk <= W && tyk >= 0.0 && tyk <= H) {
              k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(txk / W, tyk / H))
            } else {
              k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(0.0, 0.0))
              kv <- 0L
            }
          } else {
            k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(0.0, 0.0))
            kv <- 0L
          }
          k_out[(k - 1L) * 3L + 3L] <- as.character(kv)
        }
        new_lines <- c(new_lines, paste(c(cid, box_str, k_out), collapse = " "))
      }
    } else {
      co <- vals[-1L]
      xs <- co[seq(1L, length(co), by = 2L)] * W
      ys <- co[seq(2L, length(co), by = 2L)] * H
      tr <- M %*% rbind(xs, ys, 1.0)
      tx <- tr[1L, ]; ty <- tr[2L, ]
      orig_a <- .poly_area_shoelace(tx, ty)
      cl <- .clip_poly_rect(tx, ty, 0.0, 0.0, as.double(W), as.double(H))
      if (length(cl$x) < 3L) next
      if ((max(cl$x) - min(cl$x)) < 2.0 || (max(cl$y) - min(cl$y)) < 2.0) next
      clip_a <- .poly_area_shoelace(cl$x, cl$y)
      if (orig_a > 1e-6 && (clip_a / orig_a) < min_area) next
      nx <- pmax(0.0, pmin(1.0, cl$x / W))
      ny <- pmax(0.0, pmin(1.0, cl$y / H))
      new_lines <- c(new_lines, paste(c(cid, fmt(as.vector(rbind(nx, ny)))), collapse = " "))
    }
  }

  list(image = out_im, labels = new_lines)
}

# Swap RGB <-> BGR color channels
.yolo_bgr_swap <- function(im) {
  is_img <- inherits(im, c("Image", "image"))
  attrs <- attributes(im)
  u <- unclass(im)
  d <- dim(u)
  if (length(d) < 3L || d[3L] < 3L) return(im)
  ch_idx <- seq_len(d[3L])
  ch_idx[c(1L, 3L)] <- c(3L, 1L)
  out <- u[, , ch_idx, drop = FALSE]
  if (is_img) attributes(out) <- attrs
  out
}

.yolo_bgr_swap_image <- .yolo_bgr_swap

# Blend two images and merge their YOLO labels (MixUp)
.yolo_mixup_pair <- function(im1, lines1, im2, lines2, ratio = NULL, alpha = 32.0) {
  arr1 <- .img_to_float_3ch(im1)
  arr2 <- .img_to_float_3ch(im2)
  W <- dim(arr1)[1L]
  H <- dim(arr1)[2L]
  if (dim(arr2)[1L] != W || dim(arr2)[2L] != H) {
    arr2 <- image_resize_cpp(arr2, as.integer(W), as.integer(H), filter = 1L)
  }

  if (!is.null(ratio) && is.numeric(ratio) && length(ratio) >= 1L && !anyNA(ratio)) {
    lam <- if (length(ratio) == 1L) {
      max(0.05, min(0.95, as.numeric(ratio[1L])))
    } else {
      stats::runif(1L, max(0.05, min(ratio)), min(0.95, max(ratio)))
    }
  } else if (is.numeric(alpha) && length(alpha) >= 2L) {
    lam <- stats::runif(1L, max(0.05, min(alpha)), min(0.95, max(alpha)))
  } else if (is.numeric(alpha) && length(alpha) == 1L && !is.na(alpha) && alpha > 0) {
    lam <- max(0.15, min(0.85, stats::rbeta(1L, alpha, alpha)))
  } else {
    lam <- 0.5
  }

  blended <- lam * arr1 + (1.0 - lam) * arr2
  blended[blended < 0.0] <- 0.0
  blended[blended > 1.0] <- 1.0
  dim(blended) <- c(W, H, 3L)
  out_im <- as_image(blended, colormode = "Color")
  list(
    image = out_im,
    labels = c(lines1, lines2),
    lam = lam
  )
}

# Cut a rectangular region from im2 and paste onto im1 with exact label clipping/occlusion (CutMix)
.yolo_cutmix_pair <- function(im1,
                              lines1,
                              im2,
                              lines2,
                              size_range = c(0.25, 0.60),
                              min_area = 0.10) {
  arr1 <- .img_to_float_3ch(im1)
  arr2 <- .img_to_float_3ch(im2)
  W <- dim(arr1)[1L]
  H <- dim(arr1)[2L]
  if (W < 8L || H < 8L) {
    return(list(image = as_image(arr1, colormode = "Color"), labels = lines1))
  }
  if (dim(arr2)[1L] != W || dim(arr2)[2L] != H) {
    arr2 <- image_resize_cpp(arr2, as.integer(W), as.integer(H), filter = 1L)
  }

  s_min <- max(0.05, min(0.95, min(size_range)))
  s_max <- max(s_min, min(0.95, max(size_range)))
  fx <- if (s_min == s_max) s_min else stats::runif(1L, s_min, s_max)
  fy <- if (s_min == s_max) s_min else stats::runif(1L, s_min, s_max)

  pw <- max(4L, min(W - 1L, as.integer(round(W * fx))))
  ph <- max(4L, min(H - 1L, as.integer(round(H * fy))))
  rx1 <- sample.int(W - pw + 1L, 1L)
  rx2 <- rx1 + pw - 1L
  ry1 <- sample.int(H - ph + 1L, 1L)
  ry2 <- ry1 + ph - 1L

  arr1[rx1:rx2, ry1:ry2, ] <- arr2[rx1:rx2, ry1:ry2, ]

  nx1 <- (rx1 - 1.0) / W
  nx2 <- as.double(rx2) / W
  ny1 <- (ry1 - 1.0) / H
  ny2 <- as.double(ry2) / H
  fmt <- function(v) sprintf("%.6f", v)

  # 1. Base image (im1) labels: remove or trim objects covered by [nx1, nx2] x [ny1, ny2]
  kept1 <- character(0)
  for (ln in lines1) {
    vals <- suppressWarnings(as.numeric(strsplit(trimws(ln), "\\s+")[[1L]]))
    if (length(vals) < 5L || anyNA(vals)) next
    cid <- as.integer(vals[1L])
    is_pose <- .is_yolo_pose_vals(vals)

    if (length(vals) == 5L || is_pose) {
      bx1 <- vals[2L] - vals[4L] * 0.5
      bx2 <- vals[2L] + vals[4L] * 0.5
      by1 <- vals[3L] - vals[5L] * 0.5
      by2 <- vals[3L] + vals[5L] * 0.5

      ix1 <- max(bx1, nx1); ix2 <- min(bx2, nx2)
      iy1 <- max(by1, ny1); iy2 <- min(by2, ny2)
      if (ix2 <= ix1 || iy2 <= iy1) {
        kept1 <- c(kept1, ln)
        next
      }

      orig_a <- max(1e-9, (bx2 - bx1) * (by2 - by1))
      occ_a  <- (ix2 - ix1) * (iy2 - iy1)
      if ((1.0 - occ_a / orig_a) < min_area) next

      # Trim box if patch cleanly slices across full width or full height of the box
      nbx1 <- bx1; nbx2 <- bx2; nby1 <- by1; nby2 <- by2
      if (nx1 <= bx1 && nx2 >= bx2) {
        if (ny1 <= by1 && ny2 < by2) nby1 <- ny2
        else if (ny1 > by1 && ny2 >= by2) nby2 <- ny1
      } else if (ny1 <= by1 && ny2 >= by2) {
        if (nx1 <= bx1 && nx2 < bx2) nbx1 <- nx2
        else if (nx1 > bx1 && nx2 >= bx2) nbx2 <- nx1
      }
      if ((nbx2 - nbx1) * W < 2.0 || (nby2 - nby1) * H < 2.0) next

      box_str <- fmt(c((nbx1 + nbx2) * 0.5, (nby1 + nby2) * 0.5, nbx2 - nbx1, nby2 - nby1))
      if (!is_pose) {
        kept1 <- c(kept1, paste(c(cid, box_str), collapse = " "))
      } else {
        k_raw <- vals[6L:length(vals)]
        nk <- length(k_raw) %/% 3L
        k_out <- character(nk * 3L)
        for (k in seq_len(nk)) {
          kx <- k_raw[(k - 1L) * 3L + 1L]
          ky <- k_raw[(k - 1L) * 3L + 2L]
          kv <- as.integer(k_raw[(k - 1L) * 3L + 3L])
          if (kv > 0L && kx >= nx1 && kx <= nx2 && ky >= ny1 && ky <= ny2) {
            kv <- 0L; kx <- 0.0; ky <- 0.0
          }
          k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(kx, ky))
          k_out[(k - 1L) * 3L + 3L] <- as.character(kv)
        }
        kept1 <- c(kept1, paste(c(cid, box_str, k_out), collapse = " "))
      }
    } else {
      co <- vals[-1L]
      xs <- co[seq(1L, length(co), by = 2L)]
      ys <- co[seq(2L, length(co), by = 2L)]
      bx1 <- min(xs); bx2 <- max(xs)
      by1 <- min(ys); by2 <- max(ys)

      if (bx2 <= nx1 || bx1 >= nx2 || by2 <= ny1 || by1 >= ny2) {
        kept1 <- c(kept1, ln)
        next
      }
      if (bx1 >= nx1 && bx2 <= nx2 && by1 >= ny1 && by2 <= ny2) {
        next
      }

      # Subtract pasted rectangle in local bounding box pixels
      px1 <- max(1L, as.integer(floor(bx1 * W)) + 1L)
      px2 <- min(W,  as.integer(ceiling(bx2 * W)))
      py1 <- max(1L, as.integer(floor(by1 * H)) + 1L)
      py2 <- min(H,  as.integer(ceiling(by2 * H)))
      lw <- px2 - px1 + 1L
      lh <- py2 - py1 + 1L
      if (lw < 2L || lh < 2L) next

      loc_x <- xs * W - (px1 - 1.0)
      loc_y <- ys * H - (py1 - 1.0)
      m_poly <- polygon_mask_cpp(loc_x, loc_y, lw, lh)
      orig_px <- sum(m_poly)
      if (orig_px < 4L) next

      ox1 <- max(1L, rx1 - px1 + 1L)
      ox2 <- min(lw, rx2 - px1 + 1L)
      oy1 <- max(1L, ry1 - py1 + 1L)
      oy2 <- min(lh, ry2 - py1 + 1L)
      if (ox2 >= ox1 && oy2 >= oy1) {
        m_poly[ox1:ox2, oy1:oy2] <- FALSE
      }
      rem_px <- sum(m_poly)
      if (rem_px < 4L || (rem_px / orig_px) < min_area) next

      lbl_m <- bwlabel_cpp(m_poly)
      n_comp <- max(lbl_m)
      if (n_comp <= 0L) next
      cnts <- extract_contours_cpp(lbl_m)
      max_pts <- max(40L, length(xs))
      for (comp_i in seq_len(n_comp)) {
        if (comp_i > length(cnts) || is.null(cnts[[comp_i]])) next
        cnt <- cnts[[comp_i]]
        if (nrow(cnt) < 3L) next
        comp_px <- sum(lbl_m == comp_i)
        if ((comp_px / orig_px) < min_area) next
        if (nrow(cnt) > max_pts) {
          sidx <- round(seq(1, nrow(cnt), length.out = max_pts + 1L)[-(max_pts + 1L)])
          cnt <- cnt[sidx, , drop = FALSE]
        }
        gx <- pmax(0.0, pmin(1.0, (cnt[, 1L] + px1 - 1.5) / W))
        gy <- pmax(0.0, pmin(1.0, (cnt[, 2L] + py1 - 1.5) / H))
        kept1 <- c(kept1, paste(c(cid, fmt(as.vector(rbind(gx, gy)))), collapse = " "))
      }
    }
  }

  # 2. Donor image (im2) labels: clip objects strictly to [nx1, nx2] x [ny1, ny2]
  kept2 <- character(0)
  for (ln in lines2) {
    vals <- suppressWarnings(as.numeric(strsplit(trimws(ln), "\\s+")[[1L]]))
    if (length(vals) < 5L || anyNA(vals)) next
    cid <- as.integer(vals[1L])
    is_pose <- .is_yolo_pose_vals(vals)

    if (length(vals) == 5L || is_pose) {
      bx1 <- vals[2L] - vals[4L] * 0.5
      bx2 <- vals[2L] + vals[4L] * 0.5
      by1 <- vals[3L] - vals[5L] * 0.5
      by2 <- vals[3L] + vals[5L] * 0.5

      ix1 <- max(bx1, nx1); ix2 <- min(bx2, nx2)
      iy1 <- max(by1, ny1); iy2 <- min(by2, ny2)
      if ((ix2 - ix1) * W < 2.0 || (iy2 - iy1) * H < 2.0) next
      orig_a <- max(1e-9, (bx2 - bx1) * (by2 - by1))
      if (((ix2 - ix1) * (iy2 - iy1)) / orig_a < min_area) next

      box_str <- fmt(c((ix1 + ix2) * 0.5, (iy1 + iy2) * 0.5, ix2 - ix1, iy2 - iy1))
      if (!is_pose) {
        kept2 <- c(kept2, paste(c(cid, box_str), collapse = " "))
      } else {
        k_raw <- vals[6L:length(vals)]
        nk <- length(k_raw) %/% 3L
        k_out <- character(nk * 3L)
        for (k in seq_len(nk)) {
          kx <- k_raw[(k - 1L) * 3L + 1L]
          ky <- k_raw[(k - 1L) * 3L + 2L]
          kv <- as.integer(k_raw[(k - 1L) * 3L + 3L])
          if (kv > 0L && kx >= nx1 && kx <= nx2 && ky >= ny1 && ky <= ny2) {
            k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(kx, ky))
          } else {
            k_out[(k - 1L) * 3L + 1L:2L] <- fmt(c(0.0, 0.0))
            kv <- 0L
          }
          k_out[(k - 1L) * 3L + 3L] <- as.character(kv)
        }
        kept2 <- c(kept2, paste(c(cid, box_str, k_out), collapse = " "))
      }
    } else {
      co <- vals[-1L]
      xs <- co[seq(1L, length(co), by = 2L)]
      ys <- co[seq(2L, length(co), by = 2L)]
      if (max(xs) <= nx1 || min(xs) >= nx2 || max(ys) <= ny1 || min(ys) >= ny2) next
      orig_a <- .poly_area_shoelace(xs, ys)
      if (orig_a <= 1e-10) next
      cl <- .clip_poly_rect(xs, ys, nx1, ny1, nx2, ny2)
      if (length(cl$x) < 3L) next
      if ((max(cl$x) - min(cl$x)) * W < 2.0 || (max(cl$y) - min(cl$y)) * H < 2.0) next
      if ((.poly_area_shoelace(cl$x, cl$y) / orig_a) < min_area) next
      cx <- pmax(0.0, pmin(1.0, cl$x))
      cy <- pmax(0.0, pmin(1.0, cl$y))
      kept2 <- c(kept2, paste(c(cid, fmt(as.vector(rbind(cx, cy)))), collapse = " "))
    }
  }

  list(
    image = as_image(arr1, colormode = "Color"),
    labels = c(kept1, kept2)
  )
}


# ==============================================================================
# DEDICATED yolo_dataset_*() FUNCTIONS FOR EACH AUGMENTATION OPTION
# ==============================================================================

#' @title Horizontal and Vertical Flip Augmentation for YOLO Datasets
#' @name yolo_dataset_flip
#' @aliases yolo_dataset_flip_h yolo_dataset_flip_v yolo_dataset_fliph yolo_dataset_flipv
#' @description
#' Applies offline horizontal and/or vertical reflection to a YOLO dataset,
#' automatically updating bounding boxes, segmentation polygons, and pose keypoints
#' (including `flip_idx` left/right keypoint swapping when present in `data.yaml`).
#'
#' @inheritParams yolo_dataset_augment
#' @param direction Flip direction: `"horizontal"` (default), `"vertical"`, `"both"`
#'   (applies horizontal and vertical flip simultaneously), or `"random"` (randomly
#'   chooses horizontal, vertical, or both per copy).
#' @param prop Optional numeric in `(0, 1]` giving the proportion of original training
#'   images to augment (e.g., `prop = 0.2` augments a random 20% subset).
#' @param n Optional positive integer giving the exact number of original training
#'   images to sample for augmentation.
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_flip("wood_log_seg", direction = "horizontal", prop = 0.2)
#' yolo_dataset_flip_v("wood_log_seg", prop = 0.2)
yolo_dataset_flip <- function(data,
                              direction = c("horizontal", "vertical", "both", "random"),
                              prop = NULL,
                              n = NULL,
                              copies = 1L,
                              total_imgs = NULL,
                              out_dir = NULL,
                              quality = 90,
                              seed = 42,
                              verbose = TRUE,
                              progress = TRUE,
                              as_job = FALSE,
                              ...) {
  direction <- match.arg(direction)
  fh <- direction %in% c("horizontal", "both", "random")
  fv <- direction %in% c("vertical", "both", "random")
  m_ops <- switch(
    direction,
    "both" = c(2L, 2L),
    "random" = c(1L, 2L),
    1L
  )
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    flip_h = fh,
    flip_v = fv,
    rotate = FALSE,
    quality = quality,
    max_ops = m_ops,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Flip",
    ...
  )
}

#' @rdname yolo_dataset_flip
#' @export
yolo_dataset_flip_h <- function(data,
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  yolo_dataset_flip(
    data = data, direction = "horizontal", prop = prop, n = n, copies = copies,
    total_imgs = total_imgs, out_dir = out_dir, quality = quality, seed = seed,
    verbose = verbose, progress = progress, as_job = as_job, ...
  )
}

#' @rdname yolo_dataset_flip
#' @export
yolo_dataset_flip_v <- function(data,
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  yolo_dataset_flip(
    data = data, direction = "vertical", prop = prop, n = n, copies = copies,
    total_imgs = total_imgs, out_dir = out_dir, quality = quality, seed = seed,
    verbose = verbose, progress = progress, as_job = as_job, ...
  )
}

#' @rdname yolo_dataset_flip
#' @export
yolo_dataset_fliph <- yolo_dataset_flip_h

#' @rdname yolo_dataset_flip
#' @export
yolo_dataset_flipv <- yolo_dataset_flip_v


#' @title Rotation Augmentation for YOLO Datasets
#' @name yolo_dataset_rotate
#' @aliases yolo_dataset_rot
#' @description
#' Applies offline rotation augmentation (arbitrary continuous angle ranges or discrete
#' angles such as `c(90, 180, 270)`) to a YOLO dataset, recomputing bounding boxes,
#' segmentation polygons, and pose keypoints.
#'
#' @inheritParams yolo_dataset_flip
#' @param angle Numeric angle or vector of angles in degrees. Can be a single fixed angle
#'   (e.g., `90`), a continuous range `c(min, max)` (default: `c(-45, 45)`), or a discrete
#'   set such as `c(90, 180, 270)`.
#' @param bg_col Background fill color for exposed corners (default: `"white"`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_rotate("wood_log_seg", angle = c(-30, 30), prop = 0.2)
yolo_dataset_rotate <- function(data,
                                angle = c(-45, 45),
                                bg_col = "white",
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  r_range <- if (is.numeric(angle) && length(angle) == 2L) angle else c(-45, 45)
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = angle,
    rotate_range = r_range,
    bg_col = bg_col,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Rotate",
    ...
  )
}

#' @rdname yolo_dataset_rotate
#' @export
yolo_dataset_rot <- yolo_dataset_rotate


#' @title Geometric Shear Augmentation for YOLO Datasets
#' @name yolo_dataset_shear
#' @description
#' Introduces a 2D geometric shear transformation that skews images along both the
#' x-axis and y-axis around the image center—shifting parts of the image in one
#' direction while maintaining parallel lines—and accurately updates bounding boxes,
#' segmentation polygons, and pose keypoints.
#'
#' @inheritParams yolo_dataset_flip
#' @param shear Numeric shear magnitude in degrees (default: `15`, sampling uniformly
#'   from `c(-15, 15)` degrees along X and Y) or numeric range `c(min, max)`.
#' @param x,y Optional axis-specific shear angle or range in degrees along the x-axis
#'   and y-axis. When `NULL`, both inherit `shear`. Use `y = 0` for horizontal-only
#'   shear or `x = 0` for vertical-only shear.
#' @param min_area Minimum visible area fraction in `[0, 1]` required to keep an object
#'   pushed partially outside the canvas border by shearing (default: `0.10`).
#' @param bg_col Background fill color for exposed canvas wedges (default: `"white"`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_shear("wood_log_seg", shear = 15, prop = 0.2)
yolo_dataset_shear <- function(data,
                               shear = 15,
                               x = NULL,
                               y = NULL,
                               min_area = 0.10,
                               bg_col = "white",
                               prop = NULL,
                               n = NULL,
                               copies = 1L,
                               total_imgs = NULL,
                               out_dir = NULL,
                               quality = 90,
                               seed = 42,
                               verbose = TRUE,
                               progress = TRUE,
                               as_job = FALSE,
                               ...) {
  sx <- if (!is.null(x)) x else shear
  sy <- if (!is.null(y)) y else shear
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    shear = TRUE,
    shear_x = sx,
    shear_y = sy,
    shear_min_area = min_area,
    bg_col = bg_col,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Shear",
    ...
  )
}


#' @title 3D Perspective Warp Augmentation for YOLO Datasets
#' @name yolo_dataset_perspective
#' @aliases yolo_dataset_persp
#' @description
#' Applies a 3D camera perspective projection (pitch, yaw, roll) to a YOLO dataset,
#' projecting all bounding boxes, segmentation polygons, and pose keypoints through
#' the exact homography matrix.
#'
#' @inheritParams yolo_dataset_flip
#' @param x,y,z Numeric angle or range `c(min, max)` in degrees for pitch (X), yaw (Y),
#'   and roll (Z) camera tilts (default: `c(15, 30)`).
#' @param scale Numeric zoom range `c(min, max)` applied during perspective warp
#'   (default: `c(0.95, 1.05)`).
#' @param bg_col Background fill color for exposed borders (default: `"white"`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_perspective("wood_log_seg", prop = 0.2)
yolo_dataset_perspective <- function(data,
                                     x = c(15, 30),
                                     y = c(15, 30),
                                     z = c(15, 30),
                                     scale = c(0.95, 1.05),
                                     bg_col = "white",
                                     prop = NULL,
                                     n = NULL,
                                     copies = 1L,
                                     total_imgs = NULL,
                                     out_dir = NULL,
                                     quality = 90,
                                     seed = 42,
                                     verbose = TRUE,
                                     progress = TRUE,
                                     as_job = FALSE,
                                     ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    perspective = TRUE,
    perspective_x = x,
    perspective_y = y,
    perspective_z = z,
    perspective_scale = scale,
    bg_col = bg_col,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Perspective",
    ...
  )
}

#' @rdname yolo_dataset_perspective
#' @export
yolo_dataset_persp <- yolo_dataset_perspective


#' @title Random Scale (Zoom) Augmentation for YOLO Datasets
#' @name yolo_dataset_scale
#' @aliases yolo_dataset_zoom
#' @description
#' Applies random zoom-in and zoom-out scaling while preserving original canvas dimensions
#' (equivalent to Ultralytics `scale`), updating bounding boxes, polygons, and keypoints.
#'
#' @inheritParams yolo_dataset_flip
#' @param scale Numeric zoom specification: either a single gain `s` (samples uniformly
#'   from `c(1 - s, 1 + s)`, e.g. `0.5` -> `c(0.5, 1.5)`) or a length-2 range `c(min, max)`
#'   (default: `c(0.5, 1.5)`).
#' @param min_area Minimum visible area fraction in `[0, 1]` required to keep an object
#'   partially cropped by zoom-in (default: `0.10`).
#' @param bg_col Background canvas color used when zooming out (`scale < 1`, default: `"white"`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_scale("wood_log_seg", scale = 0.5, prop = 0.2, bg_col = "grey45")
yolo_dataset_scale <- function(data,
                               scale = c(0.5, 1.5),
                               min_area = 0.10,
                               bg_col = "white",
                               prop = NULL,
                               n = NULL,
                               copies = 1L,
                               total_imgs = NULL,
                               out_dir = NULL,
                               quality = 90,
                               seed = 42,
                               verbose = TRUE,
                               progress = TRUE,
                               as_job = FALSE,
                               ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    scale = scale,
    scale_min_area = min_area,
    bg_col = bg_col,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Scale",
    ...
  )
}

#' @rdname yolo_dataset_scale
#' @export
yolo_dataset_zoom <- yolo_dataset_scale


#' @title Brightness Jitter Augmentation for YOLO Datasets
#' @name yolo_dataset_brightness
#' @description
#' Applies random multiplicative brightness jitter to training images in a YOLO dataset
#' while preserving original annotations.
#'
#' @inheritParams yolo_dataset_flip
#' @param range Numeric vector `c(min, max)` of brightness scaling factors (default: `c(0.6, 1.2)`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_brightness("wood_log_seg", range = c(0.6, 1.3), prop = 0.2)
yolo_dataset_brightness <- function(data,
                                    range = c(0.6, 1.2),
                                    prop = NULL,
                                    n = NULL,
                                    copies = 1L,
                                    total_imgs = NULL,
                                    out_dir = NULL,
                                    quality = 90,
                                    seed = 42,
                                    verbose = TRUE,
                                    progress = TRUE,
                                    as_job = FALSE,
                                    ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    brightness = TRUE,
    brightness_range = range,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Brightness",
    ...
  )
}


#' @title Adaptive Contrast Augmentation for YOLO Datasets
#' @name yolo_dataset_contrast
#' @description
#' Applies adaptive histogram equalization contrast enhancement ([image_contrast()])
#' to training images in a YOLO dataset while preserving original annotations.
#'
#' @inheritParams yolo_dataset_flip
#' @param range Numeric vector `c(min, max)` giving the clip limit range for [image_contrast()]
#'   (default: `c(1, 3)`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_contrast("wood_log_seg", range = c(1, 3), prop = 0.2)
yolo_dataset_contrast <- function(data,
                                  range = c(1, 3),
                                  prop = NULL,
                                  n = NULL,
                                  copies = 1L,
                                  total_imgs = NULL,
                                  out_dir = NULL,
                                  quality = 90,
                                  seed = 42,
                                  verbose = TRUE,
                                  progress = TRUE,
                                  as_job = FALSE,
                                  ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    contrast = TRUE,
    contrast_range = range,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Contrast",
    ...
  )
}


#' @title Additive Gaussian Noise Augmentation for YOLO Datasets
#' @name yolo_dataset_noise
#' @description
#' Injects sensor-like additive Gaussian noise into training images of a YOLO dataset
#' while preserving original annotations.
#'
#' @inheritParams yolo_dataset_flip
#' @param sd Numeric vector `c(min, max)` giving the Gaussian noise standard deviation
#'   range on `[0, 1]` pixel intensity scale (default: `c(0.05, 0.10)`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_noise("wood_log_seg", sd = c(0.03, 0.08), prop = 0.2)
yolo_dataset_noise <- function(data,
                               sd = c(0.05, 0.10),
                               prop = NULL,
                               n = NULL,
                               copies = 1L,
                               total_imgs = NULL,
                               out_dir = NULL,
                               quality = 90,
                               seed = 42,
                               verbose = TRUE,
                               progress = TRUE,
                               as_job = FALSE,
                               ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    noise = TRUE,
    noise_sd = sd,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Noise",
    ...
  )
}


#' @title Gaussian Blur Augmentation for YOLO Datasets
#' @name yolo_dataset_blur
#' @description
#' Applies Gaussian defocus/motion-like blur to training images of a YOLO dataset
#' while preserving original annotations.
#'
#' @inheritParams yolo_dataset_flip
#' @param sigma Numeric vector `c(min, max)` giving the Gaussian kernel sigma range
#'   (default: `c(2, 4)`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_blur("wood_log_seg", sigma = c(1.5, 3.0), prop = 0.2)
yolo_dataset_blur <- function(data,
                              sigma = c(2, 4),
                              prop = NULL,
                              n = NULL,
                              copies = 1L,
                              total_imgs = NULL,
                              out_dir = NULL,
                              quality = 90,
                              seed = 42,
                              verbose = TRUE,
                              progress = TRUE,
                              as_job = FALSE,
                              ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    blur = TRUE,
    blur_sigma = sigma,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Blur",
    ...
  )
}


#' @title RGB-to-BGR Channel Swap Augmentation for YOLO Datasets
#' @name yolo_dataset_bgr
#' @aliases yolo_dataset_bgr_swap yolo_dataset_swap_bgr
#' @description
#' Swaps the color channels of training images from RGB to BGR (reversing red and blue
#' channels while keeping green intact), improving invariance to color cast, lighting
#' temperature, and channel ordering without altering spatial annotations.
#'
#' @inheritParams yolo_dataset_flip
#' @param bgr Numeric probability in `[0, 1]` (or logical) of applying the RGB-to-BGR
#'   channel swap to each candidate image (default: `1.0`). Setting `bgr = 0.5` applies
#'   the swap with 50% probability; `bgr = 0` disables it.
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_bgr("wood_log_seg", prop = 0.2)
yolo_dataset_bgr <- function(data,
                             bgr = 1.0,
                             prop = NULL,
                             n = NULL,
                             copies = 1L,
                             total_imgs = NULL,
                             out_dir = NULL,
                             quality = 90,
                             seed = 42,
                             verbose = TRUE,
                             progress = TRUE,
                             as_job = FALSE,
                             ...) {
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    bgr = bgr,
    max_ops = NULL,
    quality = quality,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO BGR Swap",
    ...
  )
}

#' @rdname yolo_dataset_bgr
#' @export
yolo_dataset_bgr_swap <- yolo_dataset_bgr

#' @rdname yolo_dataset_bgr
#' @export
yolo_dataset_swap_bgr <- yolo_dataset_bgr


#' @title Cutout (Random Erasing) Augmentation for YOLO Datasets
#' @name yolo_dataset_cutout
#' @aliases yolo_dataset_erasing
#' @description
#' Applies Cutout / Random Erasing rectangular occlusions either anchored on annotated
#' objects (`target = "object"`) or randomly across the image canvas (`target = "image"`),
#' teaching models to recognize partially occluded instances.
#'
#' @inheritParams yolo_dataset_flip
#' @param target Either `"object"` (default, occludes parts of annotated objects) or `"image"`.
#' @param pos Placement mode when `target = "object"`: `"corner"` (default) or `"random"`.
#' @param n_cutouts Integer or range `c(min, max)` of cutout rectangles per image (default: `c(3, 5)`).
#' @param size Numeric range `c(min, max)` of relative cutout width/height (default: `c(0.4, 0.6)`).
#' @param fill Fill mode or color: `"mean"` (default), `"black"`, `"white"`, `"noise"`, or any R color.
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_cutout("wood_log_seg", target = "object", prop = 0.2)
yolo_dataset_cutout <- function(data,
                                target = c("object", "image"),
                                pos = c("corner", "random"),
                                n_cutouts = c(3, 5),
                                size = c(0.4, 0.6),
                                fill = "mean",
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  target <- match.arg(target)
  pos <- match.arg(pos)
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    cutout = TRUE,
    cutout_target = target,
    cutout_pos = pos,
    cutout_n = n_cutouts,
    cutout_size = size,
    cutout_fill = fill,
    quality = quality,
    max_ops = 1L,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Cutout",
    ...
  )
}

#' @rdname yolo_dataset_cutout
#' @export
yolo_dataset_erasing <- yolo_dataset_cutout


#' @title 4-Image Mosaic Augmentation for YOLO Datasets
#' @name yolo_dataset_mosaic
#' @description
#' Stitches 4 training images into composite mosaic scenes ([image_mosaic()]) and merges
#' their transformed bounding boxes, segmentation polygons, or keypoints.
#'
#' @inheritParams yolo_dataset_flip
#' @param mosaic Numeric probability in `[0, 1]` (or logical) of applying mosaic per
#'   candidate image (default: `1.0`).
#' @param overlap Overlap fraction between adjacent mosaic quadrants (default: `0.20`).
#' @param crop Region cropped from each image: `"quadrant"` (default), `"random"`, or `"center"`.
#' @param blend Seam blending mode: `"overlay"` (default), `"feather"`, or `"none"`.
#' @param min_area Minimum visible area fraction in `[0, 1]` to retain cut objects (default: `0.10`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_mosaic("wood_log_seg", prop = 0.2)
yolo_dataset_mosaic <- function(data,
                                mosaic = 1.0,
                                overlap = 0.20,
                                crop = c("quadrant", "random", "center"),
                                blend = c("overlay", "feather", "none"),
                                min_area = 0.10,
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  crop <- match.arg(crop)
  blend <- match.arg(blend)
  mos_val <- if (isTRUE(mosaic)) 1.0 else mosaic
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    mosaic = mos_val,
    mosaic_overlap = overlap,
    mosaic_crop = crop,
    mosaic_blend = blend,
    mosaic_min_area = min_area,
    max_ops = NULL,
    quality = quality,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO Mosaic",
    ...
  )
}


#' @title MixUp Image & Label Blending Augmentation for YOLO Datasets
#' @name yolo_dataset_mixup
#' @description
#' Blends two training images and concatenates their bounding boxes, segmentation
#' polygons, or pose keypoints with a given probability (`mixup`). Mixing weights are
#' drawn from a symmetric $\mathrm{Beta}(\alpha, \alpha)$ distribution (default $\alpha = 32.0$,
#' centered around `0.5` as in Ultralytics YOLO) or from a uniform range `c(min, max)`.
#'
#' @inheritParams yolo_dataset_flip
#' @param mixup Numeric probability in `[0, 1]` (or logical) of applying MixUp to each
#'   candidate image (default: `1.0`). For example, `mixup = 0.5` blends each candidate
#'   image with 50% probability; `mixup = 0.0` disables it.
#' @param alpha Either a single positive concentration parameter for `rbeta(1, alpha, alpha)`
#'   (default: `32.0`) or a length-2 numeric range `c(min, max)` for uniform mixing weights.
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_mixup("wood_log_seg", prop = 0.2)
yolo_dataset_mixup <- function(data,
                               mixup = 1.0,
                               alpha = 32.0,
                               prop = NULL,
                               n = NULL,
                               copies = 1L,
                               total_imgs = NULL,
                               out_dir = NULL,
                               quality = 90,
                               seed = 42,
                               verbose = TRUE,
                               progress = TRUE,
                               as_job = FALSE,
                               ...) {
  mix_val <- if (isTRUE(mixup)) 1.0 else mixup
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    mixup = mix_val,
    mixup_alpha = alpha,
    max_ops = NULL,
    quality = quality,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO MixUp",
    ...
  )
}


#' @title CutMix Regional Patch Augmentation for YOLO Datasets
#' @name yolo_dataset_cutmix
#' @description
#' Applies CutMix augmentation by cutting a rectangular region from one training image
#' and pasting it onto another training image with probability `cutmix`. Annotations
#' in the base image occluded by the pasted patch are automatically trimmed or dropped
#' (including pixel-exact seam trimming for segmentation polygons), while donor objects
#' inside the patch are clipped to the patch boundaries.
#'
#' @inheritParams yolo_dataset_flip
#' @param cutmix Numeric probability in `[0, 1]` (or logical) of attempting CutMix on each
#'   candidate image (default: `1.0`). With `cutmix = 1.0`, CutMix is applied to every
#'   selected image; with `cutmix = 0.5`, each selected image has a 50% chance of
#'   receiving a patch from another image; `cutmix = 0.0` disables it completely.
#' @param size Numeric vector `c(min, max)` giving the relative width and height range
#'   of the rectangular CutMix patch (default: `c(0.25, 0.60)`).
#' @param min_area Minimum visible area fraction in `[0, 1]` required to keep partially
#'   occluded base objects or clipped donor objects (default: `0.10`).
#'
#' @return A `yolo_dataset` (`yolo_dataset_aug`) object pointing to the augmented dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_cutmix("wood_log_seg", cutmix = 1.0, prop = 0.2)
#' yolo_dataset_cutmix("wood_log_seg", cutmix = 0.5)
yolo_dataset_cutmix <- function(data,
                                cutmix = 1.0,
                                size = c(0.25, 0.60),
                                min_area = 0.10,
                                prop = NULL,
                                n = NULL,
                                copies = 1L,
                                total_imgs = NULL,
                                out_dir = NULL,
                                quality = 90,
                                seed = 42,
                                verbose = TRUE,
                                progress = TRUE,
                                as_job = FALSE,
                                ...) {
  cm_val <- if (isTRUE(cutmix)) 1.0 else cutmix
  yolo_dataset_augment(
    data = data,
    out_dir = out_dir,
    total_imgs = total_imgs,
    copies = copies,
    prop = prop,
    n = n,
    rotate = FALSE,
    cutmix = cm_val,
    cutmix_size = size,
    cutmix_min_area = min_area,
    max_ops = NULL,
    quality = quality,
    seed = seed,
    verbose = verbose,
    progress = progress,
    as_job = as_job,
    .job_title = "YOLO CutMix",
    ...
  )
}


# ==============================================================================
# OPERATION-SPECIFIC UNDO HELPERS (yolo_dataset_*_undo)
# ==============================================================================

.yolo_aug_undo <- function(data = ".", tag_pattern, op_label, verbose = TRUE) {
  dir_path <- .yolo_get_dir(data)
  task <- .yolo_detect_task(dir_path)
  classes <- .yolo_get_classes(dir_path)

  img_patt <- "\\.(jpg|jpeg|png|bmp|webp|tif|tiff)$"
  n_removed_img <- 0L
  n_removed_lbl <- 0L
  n_rem_img <- 0L

  match_stem <- function(paths) {
    stems <- sub("\\.[^.]+$", "", basename(paths))
    grepl(tag_pattern, stems, ignore.case = TRUE)
  }

  if (task == "classify") {
    all_imgs <- list.files(dir_path, pattern = img_patt, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    rem_imgs <- all_imgs[match_stem(all_imgs)]
    if (length(rem_imgs) > 0L) {
      unlink(rem_imgs, force = TRUE)
      n_removed_img <- length(rem_imgs)
    }
    n_rem_img <- length(all_imgs) - n_removed_img
  } else {
    img_dir <- file.path(dir_path, "images")
    lbl_dir <- file.path(dir_path, "labels")

    if (dir.exists(img_dir)) {
      all_imgs <- list.files(img_dir, pattern = img_patt, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
      rem_imgs <- all_imgs[match_stem(all_imgs)]
      if (length(rem_imgs) > 0L) {
        unlink(rem_imgs, force = TRUE)
        n_removed_img <- length(rem_imgs)
      }
      n_rem_img <- length(all_imgs) - n_removed_img
    }

    if (dir.exists(lbl_dir)) {
      all_lbls <- list.files(lbl_dir, pattern = "\\.txt$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
      rem_lbls <- all_lbls[match_stem(all_lbls)]
      if (length(rem_lbls) > 0L) {
        unlink(rem_lbls, force = TRUE)
        n_removed_lbl <- length(rem_lbls)
      }
    }

    unlink(file.path(dir_path, "labels", "train.cache"), force = TRUE)
    unlink(file.path(dir_path, "labels", "val.cache"), force = TRUE)
    unlink(file.path(dir_path, "labels", "test.cache"), force = TRUE)
  }

  if (isTRUE(verbose)) {
    if (n_removed_img == 0L && n_removed_lbl == 0L) {
      cli::cli_alert_info("No {.val {op_label}} augmented files found in {.path {dir_path}}.")
    } else {
      cli::cli_alert_success("Undid {.val {op_label}} augmentation in {.path {dir_path}}.")
      cli::cli_bullets(c(
        "*" = "Images removed: {n_removed_img}",
        if (task != "classify") "*" = "Label files removed: {n_removed_lbl}",
        "*" = "Remaining images: {n_rem_img}",
        if (task != "classify") "v" = "YOLO label caches invalidated."
      ))
    }
  }

  invisible(.yolo_wrap_dataset(dir_path, task = task, classes = classes))
}


#' @title Undo Specific Data Augmentations in a YOLO Dataset
#' @name yolo_dataset_aug_undo
#' @aliases yolo_dataset_flip_undo yolo_dataset_flip_h_undo yolo_dataset_flip_v_undo yolo_dataset_fliph_undo yolo_dataset_flipv_undo yolo_dataset_rotate_undo yolo_dataset_rot_undo yolo_dataset_shear_undo yolo_dataset_perspective_undo yolo_dataset_persp_undo yolo_dataset_scale_undo yolo_dataset_zoom_undo yolo_dataset_brightness_undo yolo_dataset_contrast_undo yolo_dataset_noise_undo yolo_dataset_blur_undo yolo_dataset_bgr_undo yolo_dataset_bgr_swap_undo yolo_dataset_swap_bgr_undo yolo_dataset_cutout_undo yolo_dataset_erasing_undo yolo_dataset_mosaic_undo yolo_dataset_mixup_undo yolo_dataset_cutmix_undo
#' @description
#' Operation-specific undo functions that remove augmented image and label pairs
#' generated by the corresponding `yolo_dataset_*()` augmentation function
#' (e.g., [yolo_dataset_shear_undo()] removes variants created by [yolo_dataset_shear()]),
#' leaving original images and any other augmentation types intact, and invalidating
#' stale YOLO `.cache` files.
#'
#' @param data A `yolo_dataset` object, `yolo_dataset_cls` object, or dataset directory path
#'   (default: `"."`).
#' @param verbose Logical. Whether to display informative progress messages (default: `TRUE`).
#'
#' @return An invisible `yolo_dataset` object pointing to the updated dataset.
#' @export
#' @examplesIf interactive()
#' yolo_dataset_shear("wood_log_seg", shear = 15, prop = 0.2)
#' yolo_dataset_shear_undo("wood_log_seg")
yolo_dataset_flip_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_(fliph|flipv)(_|$)", "flip", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_flip_h_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_fliph(_|$)", "flip_h", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_flip_v_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_flipv(_|$)", "flip_v", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_fliph_undo <- yolo_dataset_flip_h_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_flipv_undo <- yolo_dataset_flip_v_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_rotate_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_rot_?[0-9]+(_|$)", "rotate", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_rot_undo <- yolo_dataset_rotate_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_shear_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_shear_x", "shear", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_perspective_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_persp_x", "perspective", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_persp_undo <- yolo_dataset_perspective_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_scale_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_scale[0-9]+(_|$)", "scale", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_zoom_undo <- yolo_dataset_scale_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_brightness_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_bright(_|$)", "brightness", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_contrast_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_contrast(_|$)", "contrast", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_noise_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_noise(_|$)", "noise", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_blur_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_blur(_|$)", "blur", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_bgr_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_bgr(_|$)", "bgr", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_bgr_swap_undo <- yolo_dataset_bgr_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_swap_bgr_undo <- yolo_dataset_bgr_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_cutout_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_cutout_", "cutout", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_erasing_undo <- yolo_dataset_cutout_undo

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_mosaic_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_mosaic(_|$)", "mosaic", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_mixup_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_mixup(_|$)", "mixup", verbose = verbose)
}

#' @rdname yolo_dataset_aug_undo
#' @export
yolo_dataset_cutmix_undo <- function(data = ".", verbose = TRUE) {
  .yolo_aug_undo(data, "_aug[0-9]+.*_cutmix(_|$)", "cutmix", verbose = verbose)
}
