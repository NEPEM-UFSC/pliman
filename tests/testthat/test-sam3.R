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

test_that(".sam3_merge_parts drops an object found by two concepts, keeping the best score", {
  w <- 100L
  h <- 60L
  mk_part <- function(label, boxes, scores) {
    lbl <- matrix(0L, nrow = w, ncol = h)
    for (k in seq_len(nrow(boxes))) {
      lbl[boxes[k, 1]:boxes[k, 3], boxes[k, 2]:boxes[k, 4]] <- k
    }
    conts <- lapply(seq_len(nrow(boxes)), function(k) {
      b <- boxes[k, ]
      cbind(c(b[1], b[3], b[3], b[1]), c(b[2], b[2], b[4], b[4]))
    })
    list(
      boxes = data.frame(id = seq_len(nrow(boxes)), xmin = boxes[, 1], ymin = boxes[, 2],
                         xmax = boxes[, 3], ymax = boxes[, 4], score = scores,
                         label = label, stringsAsFactors = FALSE),
      contours = conts,
      labels = lbl,
      presence = 0.9
    )
  }
  # "cow": a real cow (5-30) and the sheep (60-80) found again with a lower score
  cow <- mk_part("cow", rbind(c(5, 5, 30, 40), c(61, 11, 80, 39)), c(0.97, 0.93))
  # "sheep": the sheep
  sheep <- mk_part("sheep", rbind(c(60, 10, 80, 40)), 0.95)
  out <- pliman:::.sam3_merge_parts(list(cow, sheep), c("cow", "sheep"), dims = c(w, h))
  expect_equal(nrow(out$boxes), 2L)
  expect_equal(sort(out$boxes$label), c("cow", "sheep"))
  expect_equal(out$counts$count, c(1L, 1L))
  expect_equal(out$removed_cross_duplicates, 1L)
  expect_length(out$contours, 2L)
  m <- matrix(as.integer(image_data(out$labels)), nrow = w, ncol = h)
  expect_equal(sort(unique(as.vector(m))), 0:2)
  expect_equal(m[70, 25], 2L)   # the sheep pixels now carry the sheep instance id
  # same result when the parts carry pliman images, as .sam3_result() returns them
  as_img <- function(p) { p$labels <- as_image(p$labels, colormode = "Grayscale", storage = "integer"); p }
  out_img <- pliman:::.sam3_merge_parts(list(as_img(cow), as_img(sheep)), c("cow", "sheep"), dims = c(w, h))
  m2 <- matrix(as.integer(image_data(out_img$labels)), nrow = w, ncol = h)
  expect_identical(m2, m)
  # cross_iou = 1 keeps every instance
  keep_all <- pliman:::.sam3_merge_parts(list(cow, sheep), c("cow", "sheep"), dims = c(w, h), cross_iou = 1)
  expect_equal(nrow(keep_all$boxes), 3L)
})

test_that(".sam3_parse_points reads the PerSAM point formats", {
  expect_equal(pliman:::.sam3_parse_points(c(10, 20)), matrix(c(10, 20), ncol = 2))
  # c(x1, x2, y1, y2), as in .run_persam()
  expect_equal(pliman:::.sam3_parse_points(c(1, 2, 30, 40)), cbind(c(1, 2), c(30, 40)))
  expect_equal(pliman:::.sam3_parse_points(data.frame(y = c(5, 6), x = c(1, 2))), cbind(c(1, 2), c(5, 6)))
  expect_equal(pliman:::.sam3_parse_points(list(x = 3, y = 4)), matrix(c(3, 4), ncol = 2))
  expect_equal(nrow(pliman:::.sam3_parse_points(NULL)), 0L)
  expect_error(pliman:::.sam3_parse_points(c(1, 2, 3)))
})

test_that(".sam3_split_prompt separates clicks from boxes", {
  sp <- pliman:::.sam3_split_prompt(c(10, 20))
  expect_null(sp$boxes)
  expect_equal(sp$points, c(10, 20))
  sp <- pliman:::.sam3_split_prompt(c(1, 2, 30, 40))
  expect_equal(dim(sp$boxes), c(1L, 4L))
  expect_null(sp$points)
  sp <- pliman:::.sam3_split_prompt(data.frame(xmin = 1, ymin = 2, xmax = 3, ymax = 4))
  expect_true(is.data.frame(sp$boxes))
  sp <- pliman:::.sam3_split_prompt(cbind(x = c(1, 2), y = c(3, 4)))
  expect_null(sp$boxes)
  expect_equal(nrow(sp$points), 2L)
  sp <- pliman:::.sam3_split_prompt("capsule")
  expect_null(sp$boxes)
  expect_null(sp$points)
})

test_that("the exemplar memory keeps the newest crops and builds a strip next to the image", {
  img <- array(as.raw(0L), dim = c(100L, 60L, 3L))
  img[11:20, 11:30, ] <- as.raw(200L)          # object 1: 10 x 20 px
  img[51:65, 21:30, ] <- as.raw(100L)          # object 2: 15 x 10 px
  b <- data.frame(xmin = c(10, 50), ymin = c(10, 20), xmax = c(20, 65), ymax = c(30, 30))
  mem <- pliman:::.sam3_memory_add(NULL, img, b, max_n = 3L)
  expect_length(mem, 2L)
  expect_equal(dim(mem[[1]]), c(10L, 20L, 3L))
  expect_true(all(mem[[1]] == as.raw(200L)))
  # newest first, at most max_n
  mem2 <- pliman:::.sam3_memory_add(mem, img, b[2, ], max_n = 2L)
  expect_length(mem2, 2L)
  expect_equal(dim(mem2[[1]]), c(15L, 10L, 3L))
  cv <- pliman:::.sam3_canvas(img, mem, pad = 4L)
  expect_equal(cv$width, 100L)
  expect_equal(dim(cv$mat)[2], 60L)            # same height as the image
  expect_true(dim(cv$mat)[1] > 100L)           # strip to the right
  expect_true(all(cv$mat[1:100, , ] == img))   # the image is untouched
  expect_equal(nrow(cv$boxes), 2L)
  expect_true(all(cv$boxes[, 1] >= 100))       # exemplar boxes are on the strip
  sb <- cv$boxes[1, ]
  expect_true(all(cv$mat[sb[1] + 1, sb[2] + 1, ] == as.raw(200L)))
})

test_that(".sam3_result cuts the exemplar strip off the masks", {
  w <- 120L; h <- 80L; crop_w <- 90L
  box <- matrix(c(12, 16, 60, 56), nrow = 1)
  pm <- matrix(0, nrow = 288, ncol = 288)
  pm[seq(floor(12 / w * 288), ceiling(60 / w * 288)), seq(floor(16 / h * 288), ceiling(56 / h * 288))] <- 1
  res <- list(boxes = box, scores = 0.9, masks = list(pm), presence = 0.9, timing = c(vision = 0))
  out <- pliman:::.sam3_result(res, w, h, label = "capsule", threshold = 0.5, crop_w = crop_w)
  expect_equal(dim(out$mask), c(crop_w, h))
  expect_equal(dim(out$labels)[1:2], c(crop_w, h))
  expect_true(out$mask[30, 30])
  expect_length(out$contours, 1L)
})

test_that("options(pliman.sam3_precision) picks the graphs, strictly when asked", {
  d <- tempfile("sam3_prec_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old <- options(pliman.sam3_precision = NULL)
  on.exit(options(old), add = TRUE)
  # sparse files above the minimum plausible sizes
  fake <- function(f, size) {
    con <- file(file.path(d, f), "wb"); seek(con, size); writeBin(as.raw(0L), con); close(con)
  }
  sizes <- c(vision = 3e8, text = 2e8, decoder = 1e7)
  for (k in names(sizes)) fake(pliman:::.sam3_file_names("fp16")[[k]], sizes[[k]])
  expect_equal(pliman:::.sam3_precision(), "fp16")
  expect_match(pliman:::.resolve_sam3_files(d)$vision, "_fp16\\.onnx$")
  options(pliman.sam3_precision = "fp32")
  expect_equal(pliman:::.sam3_precision(), "fp32")
  # fp32 asked: the fp16 set is a fallback, but not a strict match
  expect_match(pliman:::.resolve_sam3_files(d)$vision, "_fp16\\.onnx$")
  expect_null(pliman:::.resolve_sam3_files(d, strict = TRUE))
  for (k in names(sizes)) fake(pliman:::.sam3_file_names("fp32")[[k]], sizes[[k]])
  expect_match(pliman:::.resolve_sam3_files(d, strict = TRUE)$vision, "sam3_vision_encoder\\.onnx$")
  expect_equal(attr(pliman:::.resolve_sam3_files(d, strict = TRUE), "precision"), "fp32")
  # int8: its own files, strict only when present; unknown values fall back to fp16
  options(pliman.sam3_precision = "int8")
  expect_equal(pliman:::.sam3_precision(), "int8")
  expect_null(pliman:::.resolve_sam3_files(d, strict = TRUE))
  for (k in names(sizes)) fake(pliman:::.sam3_file_names("int8")[[k]], sizes[[k]])
  r8 <- pliman:::.resolve_sam3_files(d, strict = TRUE)
  expect_match(r8$vision, "sam3_vision_encoder_int8\\.onnx$")
  expect_equal(attr(r8, "precision"), "int8")
  options(pliman.sam3_precision = "fp8")
  expect_equal(pliman:::.sam3_precision(), "fp16")
})

test_that(".sam3_draw_boxes reads 2 corners per box, clips them and stops at <Esc>", {
  clicks <- list(list(x = 110, y = 80), list(x = 10, y = 20),   # corners in any order
                 list(x = 50, y = 50), list(x = 51, y = 51),    # < 3 px: ignored
                 list(x = 300, y = 5), list(x = 150, y = 400),  # clipped to 200 x 300
                 NULL)                                          # <Esc>
  k <- 0L
  local_mocked_bindings(locator = function(n = 1, ...) { k <<- k + 1L; clicks[[k]] }, .package = "graphics")
  grDevices::png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(1:10)
  b <- pliman:::.sam3_draw_boxes(200, 300, verbose = FALSE)
  expect_equal(nrow(b), 2L)
  expect_equal(unlist(b[1, ]), c(xmin = 10, ymin = 20, xmax = 110, ymax = 80))
  expect_equal(unlist(b[2, ]), c(xmin = 150, ymin = 5, xmax = 200, ymax = 300))
  # <Esc> at once: an empty data frame with the box columns
  local_mocked_bindings(locator = function(n = 1, ...) NULL, .package = "graphics")
  e <- pliman:::.sam3_draw_boxes(200, 300, verbose = FALSE)
  expect_equal(nrow(e), 0L)
  expect_named(e, c("xmin", "ymin", "xmax", "ymax"))
})

test_that(".sam3_file_names names the int8 graphs", {
  expect_equal(unname(pliman:::.sam3_file_names("int8")),
               c("sam3_vision_encoder_int8.onnx", "sam3_text_encoder_fp16.onnx", "sam3_decoder_int8.onnx"))
})

test_that("SAM 3 uses the GPU outside Windows only with a GPU provider", {
  old <- Sys.getenv(c("PLIMAN_GPU_PROVIDER", "PLIMAN_ONNX_LIB"), unset = NA)
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, stats::setNames(list(old[[k]]), k)), add = TRUE)
  Sys.unsetenv(c("PLIMAN_GPU_PROVIDER", "PLIMAN_ONNX_LIB"))
  expect_false(pliman:::.sam3_use_gpu(FALSE))
  if (.Platform$OS.type == "windows") {
    expect_true(pliman:::.sam3_use_gpu(TRUE))
  } else {
    expect_false(pliman:::.sam3_use_gpu(TRUE))
    for (p in c("coreml", "openvino")) {
      Sys.setenv(PLIMAN_GPU_PROVIDER = p)
      expect_true(pliman:::.sam3_use_gpu(TRUE))
    }
    Sys.setenv(PLIMAN_GPU_PROVIDER = "dml")
    expect_false(pliman:::.sam3_use_gpu(TRUE))
  }
})

test_that("SAM 3 stays on the CPU when CUDA is chosen but its ONNX Runtime build is missing", {
  skip_on_os("windows")
  old <- Sys.getenv(c("PLIMAN_GPU_PROVIDER", "PLIMAN_ONNX_LIB"), unset = NA)
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, stats::setNames(list(old[[k]]), k)), add = TRUE)
  Sys.unsetenv("PLIMAN_ONNX_LIB")
  Sys.setenv(PLIMAN_GPU_PROVIDER = "cuda")
  skip_if(!is.null(pliman:::.onnx_lib_override()), "the CUDA build is installed")
  expect_false(suppressMessages(pliman:::.sam3_use_gpu(TRUE)))
})
