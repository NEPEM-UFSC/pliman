# Synthetic videos for the video tests.
#
# make_pan_video() writes an MP4 in which a camera "pans" over a wide texture at a
# known speed (`step` px per frame, moving the content to the left) and a 32 x 32
# block in the top-left corner encodes the frame number as its gray level
# ((i - 1) / (n - 1)). The texture is made of 8 px blocks so that it survives
# H.264 compression. Requires the av package.
make_pan_video <- function(dir = tempfile("pliman_video_"), n = 30L, W = 160L, H = 120L,
                           step = 4L, fps = 10L, seed = 1L) {
  set.seed(seed)
  dir.create(file.path(dir, "src"), recursive = TRUE, showWarnings = FALSE)
  big_w <- W + step * (n - 1L)
  bw <- ceiling(big_w / 8)
  bh <- ceiling(H / 8)
  blk <- matrix(stats::runif(bw * bh), bw, bh)
  tex <- blk[rep(seq_len(bw), each = 8)[seq_len(big_w)],
             rep(seq_len(bh), each = 8)[seq_len(H)]]       # width x height
  files <- character(n)
  for (i in seq_len(n)) {
    x0 <- (i - 1L) * step
    a <- array(0, c(W, H, 3))                                # width x height x channel
    for (ch in 1:3) a[, , ch] <- tex[x0 + seq_len(W), ] * c(1, 0.8, 0.6)[ch]
    a[1:32, 1:32, ] <- (i - 1) / (n - 1)
    files[i] <- file.path(dir, "src", sprintf("f_%03d.png", i))
    png::writePNG(aperm(a, c(2, 1, 3)), files[i])            # png wants height x width
  }
  out <- file.path(dir, "synthetic.mp4")
  av::av_encode_video(files, out, framerate = fps, verbose = FALSE)
  out
}

# Mean of the frame marker (0-1) of an image or of an image file.
frame_marker <- function(x) {
  if (is.character(x)) x <- image_import(x)
  mean(as.numeric(x[5:28, 5:28, 1]))
}

# Marker of every frame, decoded by av (the reference decoder).
av_markers <- function(video) {
  d <- tempfile("pliman_av_frames_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old <- av::av_log_level(-8)
  on.exit(av::av_log_level(old), add = TRUE)
  av::av_encode_video(video, file.path(d, "image_%06d.png"), verbose = FALSE)
  vapply(sort(list.files(d, full.names = TRUE)), frame_marker, numeric(1), USE.NAMES = FALSE)
}

has_native_video <- function() {
  .Platform$OS.type == "windows" && isTRUE(tryCatch(has_native_video_cpp(), error = function(e) FALSE))
}
