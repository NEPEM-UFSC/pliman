#' Build a strip mosaic (line-scan panorama) from a video
#'
#' @description
#' `video_mosaic()` turns a video recorded with a camera moving parallel to a scene
#' (a stack of logs, a crop row, a bench of pots, a conveyor belt) into a single image.
#' The motion between consecutive frames is estimated by phase correlation, and from each
#' frame only a thin strip at a fixed line is kept; the strips are placed side by side
#' along the direction of motion. Because each object enters the mosaic when it passes
#' the line, the central part of the mosaic (the *core*) shows the objects that crossed
#' that line during the video, i.e. the objects that [video_detect_dl()] counts with a
#' `count_line` at the same position. The mosaic can therefore be counted manually
#' (for example section by section) to validate automatic counts from video.
#'
#' @details
#' The method assumes a mostly planar scene and a camera translating parallel to it
#' (constant distance and orientation). Motion along the line (camera shake) is
#' compensated when `stabilize = TRUE`. Objects at clearly different distances from the
#' camera move at different apparent speeds (parallax), so only the plane that dominates
#' the frame is reconstructed without distortion; objects farther away may appear
#' compressed, jagged or repeated at the seams between strips. Fast motion (more than
#' about 40% of the frame between frames) cannot be estimated; use the original frame
#' rate (`fps = NULL`) in that case. Frames for which the correlation peak is weak reuse
#' the previous motion estimate, and are flagged in the `motion` attribute.
#'
#' @param video Path to the video file.
#' @param line Relative position of the line from which strips are taken, between 0 and
#'   1 (default `0.5`, the centre of the frame). Use the same value as `count_line` in
#'   [video_detect_dl()] to reproduce its counting line.
#' @param orientation Orientation of the line: `"vertical"` (default) for a camera moving
#'   sideways (horizontal motion), or `"horizontal"` for vertical motion (e.g. a conveyor
#'   seen from above, or a camera moving up a wall). Same convention as
#'   `count_line_orientation` in [video_detect_dl()].
#' @param fps Optional frame rate at which the video is sampled. `NULL` (default) uses
#'   every frame, which gives the narrowest strips and the cleanest seams.
#' @param start_time,end_time Optional start and end times, in seconds, of the part of
#'   the video to use. `NULL` uses the whole video.
#' @param context Logical. If `TRUE` (default), the part of the first frame before the
#'   line and the part of the last frame after it are added at the ends of the mosaic,
#'   so that the whole scene is shown. The `core` attribute marks where the strips are.
#' @param stabilize Logical. If `TRUE` (default), the motion along the line (camera
#'   shake) is compensated; the canvas is enlarged accordingly and the margins are black.
#' @param scale Integer downscale factor used to estimate the motion (default `4`).
#'   Larger values are faster and more robust to noise but less precise.
#' @param parallax Logical. If `TRUE` (default), the background that lies beyond the
#'   silhouette of the dominant foreground plane (sky, hills, distant buildings), found
#'   per pixel from 2D parallax motion evidence, is reconstructed at native `1:1`
#'   full-frame resolution from sparse keyframes joined via visibility-weighted Dynamic
#'   Programming (Efros-Freeman) minimum-error seams, removing the striping and stretch
#'   blur of the background. Everything from the silhouette inwards (e.g. the face of a
#'   stack of logs, including its recessed parts) is kept exactly as the rigid strips
#'   taken at `line`, so counts on the mosaic are not affected. Set `FALSE` to use rigid
#'   single-plane strips everywhere.
#' @param n_bands Integer. Number of vertical bands used to measure
#'   depth-dependent parallax around `line` when `parallax = TRUE` (default `16L`).
#' @param blend Integer. Feathering width in pixels at strip seams and
#'   `context` transitions to remove hard exposure edges (default `8L`; set `0L`
#'   for hard pasting).
#' @param motion_band Optional numeric vector of length 2 in `[0, 1]` (e.g.
#'   `c(0.35, 0.90)`) restricting the primary motion estimation to that
#'   across-motion band of the frame, preventing sky or background from pulling
#'   the foreground alignment. `NULL` (default) uses the full frame.
#' @param section_width Optional width, in pixels of the mosaic, of the sections into which
#'   the core is divided to help manual counting (e.g. `500`). The sections, with the
#'   frames and times at which they crossed the line, are returned in the `sections`
#'   attribute and drawn when `plot = TRUE`.
#' @param output Optional file path (`.jpg`, `.png`, ...) where the mosaic is saved.
#' @param plot Logical. If `TRUE`, plots the mosaic, with the parts outside the core
#'   shaded and the sections (if any) numbered.
#' @param verbose Logical. If `TRUE` (default), shows progress messages.
#'
#' @return An `image` object (width x height x 3) with the attributes:
#'   * `motion`: a data frame with, for each frame used, its `frame` number, `time`
#'     (s), the motion to the next frame along and across the line (`d_along`,
#'     `d_across`, px), the normalized correlation peak (`peak`), whether the estimate
#'     was replaced by the previous one (`fallback`) and the position of the frame in the
#'     mosaic (`offset_along`, `offset_across`);
#'   * `core`: the first and last pixel of the mosaic along the motion that were built
#'     from strips at the line;
#'   * `sections`: when `section_width` is given, a data frame with the limits of each
#'     section in the mosaic, the first and last frame and time at which its content
#'     crossed the line, and an empty `manual_count` column to be filled in.
#'
#' @author Tiago Olivoto \email{tiagoolivoto@@gmail.com}
#' @seealso [video_detect_dl()], [video_split()], [image_stitch()]
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' # camera walking along a stack of logs; strips taken at the counting line
#' mos <- video_mosaic("logs.mp4", line = 0.5, section_width = 500,
#'                     output = "logs_mosaic.jpg", plot = TRUE)
#' attr(mos, "sections")
#'
#' # compare manual counts per section with the crossings of video_detect_dl()
#' # (count_line = 0.5) that happened between frame_from and frame_to
video_mosaic <- function(video,
                         line = 0.5,
                         orientation = c("vertical", "horizontal"),
                         fps = NULL,
                         start_time = NULL,
                         end_time = NULL,
                         context = TRUE,
                         stabilize = TRUE,
                         scale = 4L,
                         parallax = TRUE,
                         n_bands = 16L,
                         blend = 8L,
                         motion_band = NULL,
                         section_width = NULL,
                         output = NULL,
                         plot = FALSE,
                         verbose = TRUE) {
  .fix_path_args()
  orientation <- match.arg(orientation)
  if (!is.character(video) || length(video) != 1L || !file.exists(video)) {
    cli::cli_abort("{.arg video} must be the path of an existing video file.")
  }
  if (!is.numeric(line) || length(line) != 1L || line <= 0 || line >= 1) {
    cli::cli_abort("{.arg line} must be a single number between 0 and 1.")
  }
  scale <- max(1L, as.integer(scale))
  blend <- max(0L, as.integer(blend))
  n_bands <- max(1L, as.integer(n_bands))
  band_min <- 0.0
  band_max <- 1.0
  if (!is.null(motion_band)) {
    if (!is.numeric(motion_band) || length(motion_band) != 2L ||
        any(!is.finite(motion_band)) || motion_band[1] < 0 || motion_band[2] > 1 ||
        motion_band[1] >= motion_band[2]) {
      cli::cli_abort("{.arg motion_band} must be a numeric vector c(min, max) with 0 <= min < max <= 1.")
    }
    band_min <- as.numeric(motion_band[1])
    band_max <- as.numeric(motion_band[2])
  }
  start_sec <- if (is.null(start_time)) 0 else as.numeric(start_time)
  end_sec <- if (is.null(end_time)) 0 else as.numeric(end_time)
  video_full <- normalizePath(video, winslash = "/", mustWork = TRUE)

  # ---- frame source: native reader (Windows) or FFmpeg through av ----------------
  reader <- NULL
  if (.Platform$OS.type == "windows" && isTRUE(has_native_video_reader_cpp())) {
    reader <- tryCatch(open_native_video_reader_cpp(video_full), error = function(e) NULL)
  }
  frame_paths <- NULL
  if (!is.null(reader)) {
    on.exit(try(close_native_video_reader_cpp(reader), silent = TRUE), add = TRUE)
    info <- get_video_reader_info_cpp(reader)
    W <- as.integer(info$width); H <- as.integer(info$height)
    src_fps <- if (!is.null(info$fps) && is.finite(info$fps) && info$fps > 0) info$fps else 30
    start_native_video_prefetch_cpp(reader,
                                    target_fps = if (!is.null(fps) && fps > 0) as.numeric(fps) else 0,
                                    start_time = start_sec, end_time = end_sec)
    next_frame <- function(i) {
      # a fresh buffer per frame: the reader writes in place and two frames are kept
      buf <- raw(3L * W * H)
      dim(buf) <- c(3L, W, H)
      if (!read_native_video_frame_cpp(reader, buf)) return(NULL)
      list(bm = buf, time = round(get_video_reader_timestamp_cpp(reader), 3))
    }
  } else {
    if (!requireNamespace("av", quietly = TRUE)) {
      cli::cli_abort(c("Reading this video needs the {.pkg av} package.",
                       "i" = "Install it with {.code install.packages(\"av\")}."))
    }
    v_info <- suppressWarnings(av::av_video_info(video_full))
    src_fps <- v_info$video$framerate
    if (is.null(src_fps) || !is.finite(src_fps) || src_fps <= 0) src_fps <- 30
    run_dir <- file.path(tempdir(), paste0("vid_mosaic_", as.integer(stats::runif(1, 1e5, 1e6))))
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(run_dir, recursive = TRUE, force = TRUE), add = TRUE)
    filters <- character(0)
    if (start_sec > 0 || end_sec > 0) {
      filters <- c(filters, paste0("trim=start=", start_sec,
                                   if (end_sec > 0) paste0(":end=", end_sec) else "",
                                   ",setpts=PTS-STARTPTS"))
    }
    if (!is.null(fps) && fps > 0) filters <- c(filters, paste0("fps=fps=", fps))
    if (isTRUE(verbose)) cli::cli_progress_step("Decoding video frames with FFmpeg...")
    av::av_encode_video(input = video_full, output = file.path(run_dir, "image_%06d.bmp"),
                        framerate = src_fps, codec = "bmp",
                        vfilter = if (length(filters)) paste(filters, collapse = ",") else "null",
                        verbose = FALSE)
    if (isTRUE(verbose)) cli::cli_progress_done()
    frame_paths <- sort(list.files(run_dir, pattern = "^image_\\d+\\.bmp$", full.names = TRUE))
    if (length(frame_paths) < 2L) cli::cli_abort("Fewer than two frames could be decoded from {.path {video}}.")
    step_fps <- if (!is.null(fps) && fps > 0) fps else src_fps
    next_frame <- function(i) {
      if (i > length(frame_paths)) return(NULL)
      bm <- load_frame_bgr_cpp(frame_paths[i])
      list(bm = bm, time = round(start_sec + (i - 1) / step_fps, 3))
    }
    first <- load_frame_bgr_cpp(frame_paths[1])
    W <- dim(first)[2]; H <- dim(first)[3]
  }

  vertical <- orientation == "vertical"
  n_along <- if (vertical) W else H            # pixels along the motion
  n_across <- if (vertical) H else W
  lp <- min(n_along - 1L, max(2L, as.integer(round(line * n_along)) + 1L))  # first pixel past the line

  # ---- motion between consecutive frames: C++ FFTW3 tracker (or R FFT fallback) --
  use_fftw <- isTRUE(has_fftw_mosaic_cpp())
  tracker <- NULL
  use_parallax <- isTRUE(parallax)
  if (use_fftw) {
    tracker <- mosaic_tracker_create_cpp(
      w = W,
      h = H,
      scale = scale,
      vertical = vertical,
      n_bands = 0L,
      band_min = band_min,
      band_max = band_max,
      lp_frac = line
    )
  } else {
    hann <- function(n) if (n < 2) 1 else 0.5 - 0.5 * cos(2 * pi * (0:(n - 1)) / (n - 1))
    sub_px <- function(v, i, n) {
      im <- ((i - 2L) %% n) + 1L; ip <- (i %% n) + 1L
      den <- v[im] - 2 * v[i] + v[ip]
      if (!is.finite(den) || abs(den) < 1e-12) 0 else 0.5 * (v[im] - v[ip]) / den
    }
    win <- NULL
    spectrum <- function(g) {
      if (is.null(win)) win <<- outer(hann(nrow(g)), hann(ncol(g)))
      stats::fft((g - mean(g)) * win)
    }
    # gray matrices have rows = across and columns = along the motion
    gray_of <- function(bm) {
      g <- frame_gray_downscale_cpp(bm, scale, transpose = !vertical)
      if (band_min > 0 || band_max < 1) {
        nr <- nrow(g)
        r0 <- max(1L, min(nr - 3L, as.integer(floor(band_min * nr)) + 1L))
        r1 <- max(r0 + 3L, min(nr, as.integer(ceiling(band_max * nr))))
        g <- g[r0:r1, , drop = FALSE]
      }
      g
    }
    motion_between <- function(F_prev, F_cur) {
      R <- F_prev * Conj(F_cur)
      R <- R / (Mod(R) + 1e-12)
      r <- Re(stats::fft(R, inverse = TRUE)) / length(R)
      idx <- which.max(r)
      nr <- nrow(r); nc <- ncol(r)
      ir <- ((idx - 1L) %% nr) + 1L; ic <- ((idx - 1L) %/% nr) + 1L
      d_ac <- ir - 1 + sub_px(r[, ic], ir, nr)
      d_al <- ic - 1 + sub_px(r[ir, ], ic, nc)
      if (d_ac > nr / 2) d_ac <- d_ac - nr
      if (d_al > nc / 2) d_al <- d_al - nc
      c(along = d_al * scale, across = d_ac * scale, peak = r[idx])
    }
  }

  # ---- single pass: estimate motion and keep the strip of each frame -------------
  pieces <- list()
  add_piece <- function(bm, from, to, off_al, off_ac, pad_l = 0L, pad_r = 0L,
                        pscore = NULL) {
    from_cl <- max(1L, as.integer(from))
    to_cl <- min(n_along, as.integer(to))
    if (to_cl < from_cl) return(invisible(NULL))
    src_from <- max(1L, from_cl - as.integer(pad_l))
    src_to <- min(n_along, to_cl + as.integer(pad_r))
    actual_pad_l <- from_cl - src_from
    actual_pad_r <- src_to - to_cl
    px <- if (vertical) bm[, src_from:src_to, , drop = FALSE] else bm[, , src_from:src_to, drop = FALSE]
    pieces[[length(pieces) + 1L]] <<- list(
      px = px,
      start = src_from + round(off_al),
      off_ac = round(off_ac),
      pad_l = actual_pad_l,
      pad_r = actual_pad_r,
      pscore = pscore
    )
    invisible(NULL)
  }

  est_n <- if (!is.null(frame_paths)) length(frame_paths) else NA
  if (isTRUE(verbose)) {
    cli::cli_alert_info("Building the mosaic of {.file {basename(video)}} ({W}x{H}, {orientation} line at {line}).")
    if (is.na(est_n)) {
      cli::cli_progress_bar("Stitching frames", total = NA)
    } else {
      cli::cli_progress_bar("Stitching frames", total = est_n)
    }
  }
  cur <- next_frame(1L)
  if (is.null(cur)) cli::cli_abort("No frame could be read from {.path {video}}.")
  first_frame <- cur
  if (use_fftw) {
    invisible(mosaic_tracker_step_cpp(tracker, cur$bm))
  } else {
    F_prev <- spectrum(gray_of(cur$bm))
  }
  mo <- list()
  off_al <- 0; off_ac <- 0
  last_good <- c(along = 0, across = 0)
  peak_min <- 0.03
  max_al <- 0.4 * n_along; max_ac <- 0.25 * n_across
  fg_pad <- if (use_parallax) min(blend, 2L) else blend
  kf_step <- max(64L, as.integer(round(0.50 * n_along)))
  keyframes <- if (use_parallax) list(list(bm = first_frame$bm, start = 1L, off_ac = 0L)) else NULL
  last_kf_al <- 0.0

  i <- 1L
  repeat {
    nxt <- next_frame(i + 1L)
    if (is.null(nxt)) break
    if (use_fftw) {
      step <- mosaic_tracker_step_cpp(tracker, nxt$bm)
      m <- c(along = step$along, across = step$across, peak = step$peak)
    } else {
      F_cur <- spectrum(gray_of(nxt$bm))
      m <- motion_between(F_prev, F_cur)
    }
    fallback <- !is.finite(m["peak"]) || m["peak"] < peak_min ||
      abs(m["along"]) > max_al || abs(m["across"]) > max_ac
    if (fallback) m[c("along", "across")] <- last_good else last_good <- m[c("along", "across")]
    d_ac <- if (isTRUE(stabilize)) m[["across"]] else 0
    mo[[i]] <- c(frame = i, time = cur$time, d_along = m[["along"]], d_across = d_ac,
                 peak = m[["peak"]], fallback = fallback, offset_along = off_al, offset_across = off_ac)

    if (use_parallax && abs(off_al - last_kf_al) >= kf_step) {
      keyframes[[length(keyframes) + 1L]] <- list(
        bm = cur$bm,
        start = 1L + as.integer(round(off_al)),
        off_ac = as.integer(round(off_ac))
      )
      last_kf_al <- off_al
    }

    # strip of the current frame between the line now and where it will be in the next frame
    a0 <- round(lp + off_al); a1 <- round(lp + off_al + m[["along"]])
    if (a1 > a0) {
      c_from <- a0 - round(off_al)
      c_to <- a1 - 1L - round(off_al)
      ps <- if (use_parallax) {
        mosaic_strip_parallax_score_cpp(cur$bm, nxt$bm, c_from, c_to, m[["along"]], d_ac, vertical)
      } else {
        NULL
      }
      add_piece(cur$bm, c_from, c_to, off_al, off_ac,
                pad_l = fg_pad, pad_r = fg_pad, pscore = ps)
    } else if (a1 < a0) {
      c_from <- a1 - round(off_al)
      c_to <- a0 - 1L - round(off_al)
      ps <- if (use_parallax) {
        mosaic_strip_parallax_score_cpp(cur$bm, nxt$bm, c_from, c_to, m[["along"]], d_ac, vertical)
      } else {
        NULL
      }
      add_piece(cur$bm, c_from, c_to, off_al, off_ac,
                pad_l = fg_pad, pad_r = fg_pad, pscore = ps)
    }
    off_al <- off_al + m[["along"]]
    off_ac <- off_ac + d_ac
    cur <- nxt
    if (!use_fftw) F_prev <- F_cur
    i <- i + 1L
    if (isTRUE(verbose)) cli::cli_progress_update()
  }
  if (isTRUE(verbose)) cli::cli_progress_done()
  if (i < 2L) cli::cli_abort("At least two frames are needed to build a mosaic.")
  if (use_parallax && (length(keyframes) == 1L || abs(off_al - last_kf_al) >= max(16L, as.integer(round(0.10 * n_along))))) {
    keyframes[[length(keyframes) + 1L]] <- list(
      bm = cur$bm,
      start = 1L + as.integer(round(off_al)),
      off_ac = as.integer(round(off_ac))
    )
  }
  mo[[i]] <- c(frame = i, time = cur$time, d_along = NA, d_across = NA, peak = NA,
               fallback = FALSE, offset_along = off_al, offset_across = off_ac)
  motion <- as.data.frame(do.call(rbind, mo))
  motion$frame <- as.integer(motion$frame)
  motion$fallback <- as.logical(motion$fallback)

  forward <- off_al >= 0                         # content moving towards lower coordinates
  core_from <- round(lp + min(0, off_al)); core_to <- round(lp + max(0, off_al)) - 1L
  if (isTRUE(context)) {
    if (forward) {
      add_piece(first_frame$bm, 1L, lp - 1L, 0, 0, pad_l = 0L, pad_r = blend)
      add_piece(cur$bm, lp, n_along, off_al, off_ac, pad_l = blend, pad_r = 0L)
    } else {
      add_piece(first_frame$bm, lp, n_along, 0, 0, pad_l = blend, pad_r = 0L)
      add_piece(cur$bm, 1L, lp - 1L, off_al, off_ac, pad_l = 0L, pad_r = blend)
    }
    # paint the ends first so that the strips at the line take precedence
    np <- length(pieces)
    pieces <- c(pieces[c(np - 1L, np)], pieces[seq_len(np - 2L)])
  }
  if (!length(pieces)) cli::cli_abort("No motion was detected along the {orientation} line; is the camera moving?")

  # ---- canvas (direct C++/OpenMP compositing without aperm copy) ----------------
  starts <- vapply(pieces, function(p) p$start, numeric(1))
  lens <- vapply(pieces, function(p) dim(p$px)[if (vertical) 2L else 3L], numeric(1))
  acs <- vapply(pieces, function(p) p$off_ac, numeric(1))
  al_min <- as.integer(min(starts)); al_max <- as.integer(max(starts + lens - 1))
  ac_min <- as.integer(min(acs)); ac_max <- as.integer(max(acs))
  L <- as.integer(al_max - al_min + 1L); C <- as.integer(n_across + ac_max - ac_min)
  raw_img <- if (use_parallax) {
    mosaic_composite_sharp_bg_cpp(
      pieces = pieces,
      keyframes = keyframes,
      L = L,
      C = C,
      al_min = al_min,
      ac_min = ac_min,
      n_across = as.integer(n_across),
      vertical = vertical,
      blend = blend
    )
  } else {
    mosaic_composite_cpp(
      pieces = pieces,
      L = L,
      C = C,
      al_min = al_min,
      ac_min = ac_min,
      n_across = as.integer(n_across),
      vertical = vertical,
      blend = blend,
      parallax = FALSE
    )
  }
  rm(pieces, keyframes)
  core <- c(core_from, core_to) - al_min + 1
  motion$offset_along <- motion$offset_along - al_min + 1
  motion$offset_across <- motion$offset_across - ac_min

  img <- as_image(raw_img, colormode = "Color")
  rm(raw_img)

  sections <- NULL
  if (!is.null(section_width)) {
    sw <- max(1, round(section_width))
    br <- unique(c(seq(core[1], core[2], by = sw), core[2] + 1))
    line_pos <- lp + motion$offset_along          # mosaic pixel at the line, per frame
    frame_at <- function(x) motion$frame[which.min(abs(line_pos - x))]
    ff <- vapply(utils::head(br, -1), frame_at, integer(1))
    ft <- vapply(utils::tail(br, -1) - 1, frame_at, integer(1))
    # a frame whose strip spans a boundary belongs to the section that holds its line pixel
    if (length(ff) > 1) {
      if (forward) {
        ff[-1] <- pmin(pmax(ff[-1], utils::head(ft, -1) + 1L), ft[-1])
      } else {
        ff[-1] <- pmax(pmin(ff[-1], utils::head(ft, -1) - 1L), ft[-1])
      }
    }
    sections <- data.frame(section = paste0("S", seq_along(ff)),
                           from = utils::head(br, -1), to = utils::tail(br, -1) - 1,
                           frame_from = pmin(ff, ft), frame_to = pmax(ff, ft),
                           time_from = motion$time[pmin(ff, ft)],
                           time_to = motion$time[pmax(ff, ft)],
                           manual_count = NA_integer_)
  }
  attr(img, "motion") <- motion
  attr(img, "core") <- core
  attr(img, "sections") <- sections
  attr(img, "orientation") <- orientation

  if (isTRUE(verbose)) {
    nfb <- sum(motion$fallback, na.rm = TRUE)
    cli::cli_alert_success("Mosaic of {nrow(motion)} frames: {dim(img)[1]}x{dim(img)[2]} px (core: {core[2] - core[1] + 1} px along the motion).")
    if (nfb > 0) {
      cli::cli_alert_warning("Motion of {nfb} frame{?s} could not be estimated and reused the previous estimate.")
    }
  }
  if (!is.null(output)) {
    image_export(img, output)
    if (isTRUE(verbose)) cli::cli_alert_success("Mosaic saved to {.path {output}}.")
  }
  if (isTRUE(plot)) .plot_video_mosaic(img)
  img
}

.plot_video_mosaic <- function(img) {
  plot(img)
  core <- attr(img, "core"); secs <- attr(img, "sections")
  vertical <- identical(attr(img, "orientation"), "vertical")
  w <- dim(img)[1]; h <- dim(img)[2]
  shade <- grDevices::rgb(0, 0, 0, 0.5)
  if (vertical) {
    if (core[1] > 1) graphics::rect(0.5, h + 0.5, core[1] - 0.5, 0.5, col = shade, border = NA)
    if (core[2] < w) graphics::rect(core[2] + 0.5, h + 0.5, w + 0.5, 0.5, col = shade, border = NA)
  } else {
    if (core[1] > 1) graphics::rect(0.5, core[1] - 0.5, w + 0.5, 0.5, col = shade, border = NA)
    if (core[2] < h) graphics::rect(0.5, h + 0.5, w + 0.5, core[2] + 0.5, col = shade, border = NA)
  }
  if (!is.null(secs)) {
    br <- c(secs$from, utils::tail(secs$to, 1) + 1) - 0.5
    mid <- (secs$from + secs$to) / 2
    if (vertical) {
      graphics::segments(br, 0.5, br, h + 0.5, col = "red", lwd = 2)
      graphics::text(mid, 0.04 * h, secs$section, col = "white", font = 2, cex = 1.1)
    } else {
      graphics::segments(0.5, br, w + 0.5, br, col = "red", lwd = 2)
      graphics::text(0.04 * w, mid, secs$section, col = "white", font = 2, cex = 1.1)
    }
  }
  invisible(img)
}
