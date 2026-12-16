# Video I/O, mosaic and tracking on synthetic videos (see helper-video.R).

skip_if_not_installed("av")
skip_if_not_installed("png")

old_av_log <- av::av_log_level(-8)     # keep ffmpeg quiet while the tests run

vid_dir <- tempfile("pliman_video_")
video <- make_pan_video(vid_dir, n = 30L, W = 160L, H = 120L, step = 4L, fps = 10L)
ref <- av_markers(video)       # marker of each frame as decoded by av

test_that("the synthetic video is what the tests assume", {
  info <- av::av_video_info(video)$video
  expect_equal(info$width, 160)
  expect_equal(info$height, 120)
  expect_gte(length(ref), 30L)
  expect_lt(ref[1], 0.02)
  expect_gt(ref[30], 0.95)
  expect_true(all(diff(ref[1:30]) > 0))
})

# ---------------------------------------------------------------- video_split
test_that("video_split() with the av backend saves n frames in width x height order", {
  out <- file.path(vid_dir, "split_av_n")
  s <- video_split(video, dir = out, n = 5, backend = "av", verbose = FALSE)
  expect_s3_class(s, "pliman_video_frames")
  expect_equal(nrow(s), 5L)
  expect_true(all(file.exists(s$file)))
  expect_equal(unique(s$width), 160L)
  expect_equal(unique(s$height), 120L)
  img <- image_import(s$file[1])
  expect_equal(dim(img)[1:2], c(160L, 120L))      # dim[1] = width
  expect_equal(s$time[1], 0)
  expect_true(all(diff(s$time) > 0))
  # frames are taken in time order
  expect_true(all(diff(vapply(s$file, frame_marker, numeric(1))) > 0))
})

test_that("video_split() with fps samples at the requested rate", {
  s <- video_split(video, dir = file.path(vid_dir, "split_av_fps"), fps = 5, backend = "av", verbose = FALSE)
  dur <- av::av_video_info(video)$duration
  expect_lte(abs(nrow(s) - round(dur * 5)), 1L)
})

test_that("video_split() validates its arguments", {
  expect_error(video_split(file.path(vid_dir, "missing.mp4"), verbose = FALSE), "does not exist")
  expect_error(video_split(video, fps = 2, n = 3, verbose = FALSE), "either")
  expect_error(video_split(video, fps = -1, verbose = FALSE), "positive")
  expect_error(video_split(video, n = 0, verbose = FALSE), ">= 1")
})

test_that("native video_split() starts at t = 0 and keeps every frame in order", {
  skip_if_not(has_native_video(), "native (Media Foundation) video backend not available")
  s <- video_split(video, dir = file.path(vid_dir, "split_native"), backend = "native",
                   format = "png", verbose = FALSE)
  k <- min(nrow(s), length(ref))
  expect_gte(k, 30L)
  # H.264 with B-frames starts at pts > 0; times must still begin at 0 (as in av)
  expect_equal(s$time[1:k], (seq_len(k) - 1) / 10, tolerance = 1e-3)
  mk <- vapply(s$file[1:k], frame_marker, numeric(1), USE.NAMES = FALSE)
  expect_equal(mk, ref[1:k], tolerance = 0.02)
})

# --------------------------------------------------------------- frame_to_img
test_that("frame_to_img() returns the same frame as the reference decoder", {
  idx <- c(1L, 2L, 3L, 7L, 15L, 29L, 30L)
  imgs <- frame_to_img(video, frames = idx)
  expect_type(imgs, "list")
  expect_named(imgs, paste0("frame_", idx))
  expect_true(all(vapply(imgs, function(x) identical(dim(x), c(160L, 120L, 3L)), logical(1))))
  # frame k is frame k: no offset from the stream start and no fps drift
  expect_equal(unname(vapply(imgs, frame_marker, numeric(1))), ref[idx], tolerance = 0.02)
})

test_that("frame_to_img() accepts time, 'first' and keeps the requested order", {
  by_time <- frame_to_img(video, time = 1.4)          # 1.4 s at 10 fps = frame 15
  expect_s3_class(by_time, "image")
  expect_equal(frame_marker(by_time), ref[15], tolerance = 0.02)
  expect_equal(frame_marker(frame_to_img(video, frames = "first")), ref[1], tolerance = 0.02)
  rev_order <- frame_to_img(video, frames = c(20L, 5L))
  expect_named(rev_order, c("frame_20", "frame_5"))
  expect_gt(frame_marker(rev_order[[1]]), frame_marker(rev_order[[2]]))
})

test_that("frame_to_img() saves frames and validates input", {
  out <- file.path(vid_dir, "frames_out")
  frame_to_img(video, frames = c(2L, 4L), output_dir = out)
  expect_setequal(list.files(out), c("frame_2.jpg", "frame_4.jpg"))
  expect_error(frame_to_img(file.path(vid_dir, "missing.mp4")), "does not exist")
  expect_error(frame_to_img(video, time = -1), "positive")
  expect_error(frame_to_img(video, frames = 0L), ">= 1")
})

# --------------------------------------------------------------- video_mosaic
test_that("video_mosaic() recovers the camera motion and the panorama width", {
  mos <- video_mosaic(video, verbose = FALSE)
  expect_s3_class(mos, "image")
  mot <- attr(mos, "motion")
  expect_true(all(c("frame", "time", "d_along", "d_across", "peak", "fallback",
                    "offset_along", "offset_across") %in% names(mot)))
  moving <- mot$d_along[seq_len(25)]
  expect_equal(stats::median(moving), 4, tolerance = 0.05)     # step = 4 px per frame
  expect_lt(max(abs(mot$d_across), na.rm = TRUE), 0.5)
  expect_false(any(mot$fallback[seq_len(25)]))
  # panorama = one frame + the distance travelled (29 steps of 4 px)
  expect_equal(dim(mos)[2], 120L)
  expect_lte(abs(dim(mos)[1] - (160 + 29 * 4)), 4)
  core <- attr(mos, "core")
  expect_length(core, 2L)
  expect_true(core[1] < core[2] && core[2] <= dim(mos)[1])
})

test_that("video_mosaic() splits the core into sections and validates input", {
  mos <- video_mosaic(video, section_width = 40, verbose = FALSE)
  sec <- attr(mos, "sections")
  expect_s3_class(sec, "data.frame")
  expect_gte(nrow(sec), 2L)
  expect_true("manual_count" %in% names(sec))
  expect_true(all(is.na(sec$manual_count)))
  expect_error(video_mosaic(video, line = 1.5, verbose = FALSE), "between 0 and 1")
  expect_error(video_mosaic(video, motion_band = c(0.8, 0.2), verbose = FALSE), "motion_band")
  expect_error(video_mosaic(file.path(vid_dir, "missing.mp4"), verbose = FALSE), "existing video")
})

# ------------------------------------------------------------ video_detect_dl
test_that("video_detect_dl(detect = FALSE) plays the video and writes every frame", {
  out <- file.path(vid_dir, "annotated.mp4")
  res <- video_detect_dl(video, detect = FALSE, show = FALSE, output = out, verbose = FALSE)
  expect_s3_class(res, "pliman_video_detect")
  expect_true(all(c("summary", "temporal", "detections") %in% names(res)))
  expect_true(file.exists(out))
  info <- av::av_video_info(out)$video
  expect_equal(c(info$width, info$height), c(160, 120))
  expect_lte(abs(info$frames - length(ref)), 1L)
})

# ------------------------------------------------------------- tracker (C++)
# Boxes moving right across a vertical counting line at x = 100 (frame 200 x 100).
run_tracker <- function(preset, frames = 30L) {
  cfg <- .resolve_tracker_config(preset, NULL, conf_threshold = 0.25, dots = list())
  trk <- tracker_create_cpp()
  tracker_configure_cpp(trk, cfg)
  line <- .resolve_count_line(0.5, 200, 100)
  res <- NULL
  ids <- list()
  crossings <- integer(frames)
  for (f in seq_len(frames)) {
    # 24 px boxes moving 4 px per frame (IoU ~0.7 between frames, as at a usual frame rate)
    x1 <- 10 + (f - 1) * 4                    # object A: crosses the line
    x2 <- 30 + (f - 1) * 4                    # object B: crosses the line, lower lane
    res <- tracker_update_cpp(
      trk,
      xmin = c(x1, x2, 150), ymin = c(10, 60, 40),
      xmax = c(x1 + 24, x2 + 24, 174), ymax = c(22, 72, 52),   # C: still, right of the line
      labels = c("a", "a", "c"), scores = c(0.9, 0.9, 0.9),
      count_line = line, max_dist = cfg$max_dist, min_iou = cfg$match_iou,
      max_lost = cfg$max_lost, current_time = (f - 1) / 10, frame_w = 200L, frame_h = 100L,
      interpolate_box = FALSE, interpolate_mask = FALSE, min_hits = 1L
    )
    ids[[f]] <- res$track_ids
    crossings[f] <- res$new_crossings
  }
  list(res = res, ids = ids, crossings = crossings)
}

test_that("every tracker preset keeps identities and counts each crossing once", {
  for (preset in c("simple", "bytetrack", "ocsort", "ocsort_byte")) {
    out <- run_tracker(preset)
    expect_equal(out$res$total_count, 2, info = preset)
    # B (center reaches x = 100 at frame 16) and A (frame 21) cross once each; C never
    expect_equal(which(out$crossings > 0), c(16L, 21L), info = preset)
    expect_equal(sum(out$crossings), 2L, info = preset)
    all_ids <- unique(unlist(out$ids))
    expect_length(all_ids, 3L)                 # no identity switches or new ids
    expect_true(all(lengths(out$ids) == 3L), info = preset)
  }
})

test_that(".resolve_count_line() converts relative and absolute positions", {
  expect_equal(.resolve_count_line(0.5, 200, 100), c(100, 0, 100, 100))
  expect_equal(.resolve_count_line(0.25, 200, 100, "horizontal"), c(0, 25, 200, 25))
  expect_equal(.resolve_count_line(150, 200, 100), c(150, 0, 150, 100))
  expect_equal(.resolve_count_line(c(0, 0.5, 1, 0.5), 200, 100), c(0, 50, 200, 50))
  expect_null(.resolve_count_line(NULL, 200, 100))
  expect_error(.resolve_count_line(c(1, 2), 200, 100), "count_line")
})

test_that("tracker_control settings are validated and merged into the preset", {
  cfg <- .resolve_tracker_config("bytetrack", list(max_lost = 5, assignment = "greedy"), 0.3, list())
  expect_identical(cfg$max_lost, 5L)
  expect_false(cfg$hungarian)
  expect_true(cfg$second_pass)
  expect_equal(cfg$high_thresh, 0.3)
  expect_error(.resolve_tracker_config("simple", list(foo = 1), 0.25, list()), "Unknown")
  expect_error(.resolve_tracker_config("simple", list(1), 0.25, list()), "named list")
  legacy <- .resolve_tracker_config("simple", NULL, 0.25, list(max_dist = 80, min_iou = 0.4))
  expect_equal(legacy$max_dist, 80)
  expect_equal(legacy$match_iou, 0.4)
})

unlink(vid_dir, recursive = TRUE)
av::av_log_level(old_av_log)
