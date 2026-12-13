# SAM 3 (Segment Anything with Concepts): helpers that need no model, and an integration
# test that runs only when the three graphs are cached in pliman_model_dir().

test_that(".sam3_file_names follows the precision", {
  expect_equal(unname(pliman:::.sam3_file_names("fp16")),
               c("sam3_vision_encoder_fp16.onnx", "sam3_text_encoder_fp16.onnx", "sam3_decoder_fp16.onnx"))
  expect_equal(unname(pliman:::.sam3_file_names("fp32")),
               c("sam3_vision_encoder.onnx", "sam3_text_encoder.onnx", "sam3_decoder.onnx"))
  expect_equal(names(pliman:::.sam3_file_names()), c("vision", "text", "decoder"))
})

test_that(".resolve_sam3_files returns NULL without a complete set of graphs", {
  d <- tempfile("sam3_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE))
  expect_null(pliman:::.resolve_sam3_files(d))
  # truncated downloads are not accepted
  for (f in pliman:::.sam3_file_names("fp16")) writeBin(raw(10), file.path(d, f))
  expect_null(pliman:::.resolve_sam3_files(d))
})

test_that(".sam3_exemplars builds boxes and 1/0 labels", {
  df <- data.frame(xmin = c(1, 10), ymin = c(2, 20), xmax = c(5, 40), ymax = c(6, 50),
                   positive = c(TRUE, FALSE))
  ex <- pliman:::.sam3_exemplars(df)
  expect_equal(dim(ex$boxes), c(2L, 4L))
  expect_equal(ex$labels, c(1L, 0L))
  ex2 <- pliman:::.sam3_exemplars(as.matrix(df[, 1:4]), box_labels = c(0, 7))
  expect_equal(ex2$labels, c(0L, 1L))
  empty <- pliman:::.sam3_exemplars(NULL)
  expect_equal(nrow(empty$boxes), 0L)
  expect_length(empty$labels, 0L)
})

test_that(".sam3_result maps a low-resolution mask onto the image (x = width)", {
  w <- 120L
  h <- 80L
  # one instance in the left half of the image: x 12-60, y 16-56 (pixels)
  box <- matrix(c(12, 16, 60, 56), nrow = 1)
  pm <- matrix(0, nrow = 288, ncol = 288)            # (x, y), like run_sam3_cpp()
  xs <- seq(floor(12 / w * 288), ceiling(60 / w * 288))
  ys <- seq(floor(16 / h * 288), ceiling(56 / h * 288))
  pm[xs, ys] <- 1
  res <- list(boxes = box, scores = 0.9, masks = list(pm), presence = 0.95,
              timing = c(vision = 0, text = 0, decoder = 0))
  out <- pliman:::.sam3_result(res, w, h, label = "capsule", mask = TRUE, threshold = 0.5)
  expect_equal(nrow(out$boxes), 1L)
  expect_equal(out$boxes$label, "capsule")
  expect_length(out$contours, 1L)
  m <- out$mask
  expect_equal(dim(m), c(w, h))
  expect_true(m[30, 30])        # inside the instance
  expect_false(m[100, 30])      # right half stays background
  expect_false(m[30, 75])       # bottom rows stay background
  # without masks only the boxes are returned
  out2 <- pliman:::.sam3_result(res, w, h, label = "capsule", mask = FALSE)
  expect_equal(nrow(out2$boxes), 1L)
  expect_length(out2$contours, 0L)
})

test_that(".sam3_result handles no detections", {
  res <- list(boxes = matrix(numeric(0), ncol = 4), scores = numeric(0), masks = list(),
              presence = 0.01, timing = c(vision = 0, text = 0, decoder = 0))
  out <- pliman:::.sam3_result(res, 50, 40, label = "seed")
  expect_equal(nrow(out$boxes), 0L)
  expect_equal(out$counts$count, 0L)
})

skip_if_no_sam3 <- function() {
  files <- pliman:::.resolve_sam3_files(pliman_model_dir())
  skip_if(is.null(files), "SAM 3 graphs not cached")
  lib <- tryCatch(pliman_onnx_lib_path(engine = "cpu"), error = function(e) NULL)
  skip_if(is.null(lib) || !file.exists(lib), "ONNX Runtime library not installed")
  invisible(files)
}

test_that("CLIP tokens for SAM 3 are padded to 32 with 49407", {
  skip_if_not(file.exists(file.path(pliman_model_dir(), "clip_vocab.json")), "CLIP vocabulary not cached")
  tok <- pliman:::.sam3_tokenize("capsule")
  expect_length(tok$input_ids, 32L)
  expect_equal(tok$input_ids[1], 49406L)
  n <- sum(tok$attention_mask)
  expect_equal(tok$input_ids[n], 49407L)
  expect_true(all(tok$input_ids[seq(n + 1L, 32L)] == 49407L))
})

test_that("SAM 3 runs from text and from exemplar boxes, reusing the image features", {
  skip_if_no_sam3()
  img <- image_pliman("soybean_touch.jpg")
  m <- image_data(img)
  r1 <- pliman:::.run_sam3(m, prompt = "seed", engine = "cpu", sam_device = "cpu",
                           conf_threshold = 0.3, verbose = FALSE)
  expect_true(is.data.frame(r1$boxes))
  expect_true(all(r1$boxes$score >= 0.3))
  skip_if(nrow(r1$boxes) == 0L, "no seed found")
  # a positive exemplar from the first detection; the encoder output is cached
  r2 <- pliman:::.run_sam3(m, prompt = "seed", boxes = r1$boxes[1, ], engine = "cpu",
                           sam_device = "cpu", conf_threshold = 0.3, verbose = FALSE)
  expect_equal(unname(r2$timing["vision"]), 0)
  expect_true(nrow(r2$boxes) >= 1L)
  # exemplar boxes only ("visual" text)
  r3 <- pliman:::.run_sam3(m, boxes = r1$boxes[1, ], engine = "cpu", sam_device = "cpu",
                           conf_threshold = 0.3, verbose = FALSE)
  expect_true(is.data.frame(r3$boxes))
})
