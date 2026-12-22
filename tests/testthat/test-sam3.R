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
  local_mocked_bindings(.sam3_refresh = function(files, ...) files)   # no download in tests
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
                 list(x = 50, y = 50), list(x = 51, y = 51),    # same spot twice: a point
                 list(x = 60, y = 20), list(x = 61, y = 90),    # 1 px wide: ignored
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
  pts <- attr(b, "points")
  expect_equal(nrow(pts), 1L)
  expect_equal(unname(pts[1, ]), c(50.5, 50.5))
  # <Esc> at once: an empty data frame with the box columns
  local_mocked_bindings(locator = function(n = 1, ...) NULL, .package = "graphics")
  e <- pliman:::.sam3_draw_boxes(200, 300, verbose = FALSE)
  expect_equal(nrow(e), 0L)
  expect_named(e, c("xmin", "ymin", "xmax", "ymax"))
  expect_equal(nrow(attr(e, "points")), 0L)
})

test_that(".sam3_draw_boxes in double-click mode reads both clicks in one locator() call", {
  calls <- list(list(x = c(50, 51), y = c(60, 61)),     # double-click: a point
                list(x = c(10, 110), y = c(20, 80)),    # 2 corners: a box
                list(x = 30, y = 30))                   # <Esc> after 1 click: cancelled
  ns <- integer(0)
  k <- 0L
  local_mocked_bindings(locator = function(n = 1, ...) { ns <<- c(ns, n); k <<- k + 1L; calls[[k]] },
                        .package = "graphics")
  grDevices::png(tempfile(fileext = ".png"))
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(1:10)
  b <- pliman:::.sam3_draw_boxes(200, 300, verbose = FALSE, points = TRUE)
  expect_true(all(ns == 2L))
  expect_equal(nrow(b), 1L)
  expect_equal(unlist(b[1, ]), c(xmin = 10, ymin = 20, xmax = 110, ymax = 80))
  pts <- attr(b, "points")
  expect_equal(nrow(pts), 1L)
  expect_equal(unname(pts[1, ]), c(50.5, 60.5))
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

test_that(".sam3_file_names optionally includes the click decoder", {
  expect_equal(names(pliman:::.sam3_file_names("fp16", include_click = FALSE)),
               c("vision", "text", "decoder"))
  clk16 <- pliman:::.sam3_file_names("fp16", include_click = TRUE)
  expect_equal(names(clk16), c("vision", "text", "decoder", "click"))
  expect_equal(unname(clk16[["click"]]), "sam3_click_decoder_fp16.onnx")
  expect_equal(unname(pliman:::.sam3_file_names("fp32", include_click = TRUE)[["click"]]),
               "sam3_click_decoder.onnx")
  expect_equal(unname(pliman:::.sam3_file_names("int8", include_click = TRUE)[["click"]]),
               "sam3_click_decoder_int8.onnx")
})

test_that(".resolve_sam3_files attaches optional click decoder only when valid", {
  d <- tempfile("sam3_clk_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  old <- options(pliman.sam3_precision = "fp16")
  on.exit(options(old), add = TRUE)
  fake <- function(f, size) {
    con <- file(file.path(d, f), "wb"); seek(con, size); writeBin(as.raw(0L), con); close(con)
  }
  sizes <- c(vision = 3e8, text = 2e8, decoder = 1e7)
  for (k in names(sizes)) fake(pliman:::.sam3_file_names("fp16")[[k]], sizes[[k]])
  r_no <- pliman:::.resolve_sam3_files(d)
  expect_null(r_no$click)
  # truncated click decoder is ignored
  clk_name <- pliman:::.sam3_file_names("fp16", include_click = TRUE)[["click"]]
  writeBin(raw(100), file.path(d, clk_name))
  expect_null(pliman:::.resolve_sam3_files(d)$click)
  fake(clk_name, 3e6)
  expect_match(pliman:::.resolve_sam3_files(d)$click, "sam3_click_decoder_fp16\\.onnx$")
})

test_that(".sam3_vram_need_mb has a default for SAM 3 and respects the option", {
  old <- options(pliman.sam3_vram_mb = NULL)
  on.exit(options(old), add = TRUE)
  expect_equal(pliman:::.sam3_vram_need_mb(size = 1008L), 3500)
  options(pliman.sam3_vram_mb = 2800)
  expect_equal(pliman:::.sam3_vram_need_mb(size = 1008L), 2800)
})

test_that(".sam3_mask_to_box_poly uses dim[1]=x (width) and dim[2]=y (height)", {
  pred <- matrix(0.0, nrow = 100L, ncol = 60L)
  pred[20:40, 10:25] <- 0.9
  bp <- pliman:::.sam3_mask_to_box_poly(pred, pt = c(30, 18), orig_w = 100L, orig_h = 60L, threshold = 0.5)
  expect_false(is.null(bp))
  expect_true(bp$box$xmin >= 18 && bp$box$xmax <= 42)
  expect_true(bp$box$ymin >= 8 && bp$box$ymax <= 27)
  expect_true(is.matrix(bp$polygon) && nrow(bp$polygon) >= 4L)
})

# ---- EfficientSAM3 -----------------------------------------------------------------------

test_that(".sam3_variant and .is_sam3_family distinguish SAM 3, EfficientSAM3, and others", {
  expect_equal(pliman:::.sam3_variant("sam3"), "sam3")
  expect_equal(pliman:::.sam3_variant("SAM-3"), "sam3")
  expect_equal(pliman:::.sam3_variant("efficientsam3"), "efficientsam3")
  expect_equal(pliman:::.sam3_variant("Efficient-SAM3"), "efficientsam3")
  expect_equal(pliman:::.sam3_variant("esam3"), "efficientsam3")
  expect_equal(pliman:::.sam3_variant("sam3-fast"), "efficientsam3")
  expect_null(pliman:::.sam3_variant("yolo26n"))
  expect_null(pliman:::.sam3_variant(NULL))
  expect_true(pliman:::.is_sam3_family("efficientsam3"))
  expect_false(pliman:::.is_sam3_family("sam2.1"))
  expect_equal(pliman:::.sam3_default_conf("sam3"), 0.5)
  expect_equal(pliman:::.sam3_default_conf("efficientsam3"), 0.25)
})

test_that("EfficientSAM3 file names, precision default (fp32), and resolver work cleanly", {
  old <- options(pliman.efficientsam3_precision = NULL)
  on.exit(options(old), add = TRUE)
  expect_equal(pliman:::.sam3_precision("efficientsam3"), "fp32")
  expect_equal(
    unname(pliman:::.sam3_file_names("fp32", variant = "efficientsam3")),
    c("efficientsam3_vision_encoder.onnx", "efficientsam3_text_encoder.onnx", "sam3_decoder.onnx")
  )
  expect_equal(
    unname(pliman:::.sam3_file_names("fp16", variant = "efficientsam3")),
    c("efficientsam3_vision_encoder_fp16.onnx", "efficientsam3_text_encoder_fp16.onnx", "sam3_decoder_fp16.onnx")
  )
  expect_equal(pliman:::.sam3_vram_need_mb(NULL, size = 1008L, variant = "efficientsam3"), 2300)

  d <- tempfile("esam3_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  expect_null(pliman:::.resolve_sam3_files(d, variant = "efficientsam3"))
  fake <- function(f, size) {
    con <- file(file.path(d, f), "wb"); seek(con, size); writeBin(as.raw(0L), con); close(con)
  }
  sizes <- c(vision = 6e7, text = 6e7, decoder = 1e7)
  fns <- pliman:::.sam3_file_names("fp32", variant = "efficientsam3")
  for (k in names(sizes)) fake(fns[[k]], sizes[[k]])
  res <- pliman:::.resolve_sam3_files(d, strict = TRUE, variant = "efficientsam3")
  expect_equal(attr(res, "precision"), "fp32")
  expect_equal(attr(res, "variant"), "efficientsam3")
  expect_null(res$click)
  expect_match(res$vision, "efficientsam3_vision_encoder\\.onnx$")
})

test_that("EfficientSAM3 tokenizer uses 16-token MobileCLIP context padded with zeros to 32", {
  skip_if_not(file.exists(file.path(pliman_model_dir(), "clip_vocab.json")), "CLIP vocabulary not cached")
  tok <- pliman:::.sam3_tokenize("capsule", variant = "efficientsam3")
  expect_length(tok$input_ids, 32L)
  expect_length(tok$attention_mask, 32L)
  expect_equal(tok$input_ids[1], 49406L)
  n <- sum(tok$attention_mask)
  expect_equal(tok$input_ids[n], 49407L)
  expect_true(all(tok$input_ids[(n + 1L):32L] == 0L))
  expect_true(all(tok$attention_mask[(n + 1L):32L] == 0L))

  # Long prompt (>16 words) must truncate within 16 tokens with EOT at slot 16
  long_p <- paste(rep("seed", 25), collapse = " ")
  tok_long <- pliman:::.sam3_tokenize(long_p, variant = "efficientsam3")
  expect_equal(sum(tok_long$attention_mask), 16L)
  expect_equal(tok_long$input_ids[16], 49407L)
  expect_true(all(tok_long$input_ids[17:32] == 0L))
  expect_true(all(tok_long$attention_mask[17:32] == 0L))
})

skip_if_no_efficientsam3 <- function() {
  files <- pliman:::.resolve_sam3_files(pliman_model_dir(), variant = "efficientsam3")
  skip_if(is.null(files), "EfficientSAM3 graphs not cached")
  lib <- tryCatch(pliman_onnx_lib_path(engine = "cpu"), error = function(e) NULL)
  skip_if(is.null(lib) || !file.exists(lib), "ONNX Runtime library not installed")
  invisible(files)
}

test_that("EfficientSAM3 integrates with image_segment_dl, image_detect_dl, and yolo_dataset_export", {
  skip_if_no_efficientsam3()
  soy <- image_pliman("soybean_touch.jpg")
  eng <- if (.Platform$OS.type == "windows") "gpu" else "cpu"

  seg <- image_segment_dl(soy, model = "efficientsam3", prompt = "seed",
                          engine = eng, plot = FALSE, verbose = FALSE)
  expect_true(is.list(seg))
  expect_true(inherits(seg, "image_segment_dl"))
  expect_true(length(seg$contours) >= 20L)
  expect_true(is.matrix(seg$mask) || is.array(seg$mask))
  expect_true(is.data.frame(seg$results) && nrow(seg$results) >= 20L)
  expect_true(is.data.frame(seg$features) && nrow(seg$features) >= 20L)

  det <- image_detect_dl(soy, model = "efficientsam3", labels = "seed",
                         engine = eng, plot = FALSE, verbose = FALSE)
  expect_true(is.data.frame(det))
  expect_true(nrow(det) >= 20L)
  expect_true(all(c("id", "xmin", "ymin", "xmax", "ymax", "class", "label", "score") %in% names(det)))

  in_dir <- tempfile("esam3_in_")
  out_det <- tempfile("esam3_det_")
  out_seg <- tempfile("esam3_seg_")
  dir.create(in_dir)
  on.exit(unlink(c(in_dir, out_det, out_seg), recursive = TRUE), add = TRUE)
  file.copy(system.file("tmp_images/soybean_touch.jpg", package = "pliman"),
            file.path(in_dir, "soy1.jpg"))
  if (!file.exists(file.path(in_dir, "soy1.jpg"))) {
    image_export(soy, file.path(in_dir, "soy1.jpg"))
  }

  ds_det <- yolo_dataset_export(
    img = in_dir, model = "efficientsam3", dir = out_det,
    task = "detect", class_names = "seed", prompt = "seed",
    split_ratio = c(1, 0, 0), interactive = FALSE,
    engine = eng, move = FALSE, verbose = FALSE
  )
  lbl_det <- readLines(file.path(out_det, "labels", "train", "soy1.txt"), warn = FALSE)
  expect_true(length(lbl_det) >= 20L)
  expect_true(all(vapply(strsplit(lbl_det, "\\s+"), length, integer(1)) == 5L))
  expect_true(file.exists(file.path(out_det, "data.yaml")))

  ds_seg <- yolo_dataset_export(
    img = in_dir, model = "efficientsam3", dir = out_seg,
    task = "segment", class_names = "seed", prompt = "seed",
    split_ratio = c(1, 0, 0), interactive = FALSE,
    engine = eng, move = FALSE, verbose = FALSE
  )
  lbl_seg <- readLines(file.path(out_seg, "labels", "train", "soy1.txt"), warn = FALSE)
  expect_true(length(lbl_seg) >= 20L)
  expect_true(all(vapply(strsplit(lbl_seg, "\\s+"), length, integer(1)) >= 7L))
  expect_true(file.exists(file.path(out_seg, "data.yaml")))
})

test_that("SAM 3 precision follows the device unless set", {
  old <- options(pliman.sam3_precision = NULL)
  on.exit(options(old), add = TRUE)
  expect_equal(pliman:::.sam3_precision("sam3", "cpu"), "int8")
  expect_equal(pliman:::.sam3_precision("sam3", "cuda"), "fp16")
  expect_equal(pliman:::.sam3_precision("sam3", "gpu"), "fp16")
  options(pliman.sam3_precision = "auto")
  expect_equal(pliman:::.sam3_precision("sam3", "cpu"), "int8")
  options(pliman.sam3_precision = "fp16")
  expect_equal(pliman:::.sam3_precision("sam3", "cpu"), "fp16")
  expect_equal(pliman:::.sam3_precision("efficientsam3", "cpu"), "fp32")
})

test_that("SAM 3 uses CUDA when found, DirectML only when chosen, else the CPU", {
  old <- Sys.getenv(c("PLIMAN_GPU_PROVIDER", "PLIMAN_ONNX_LIB"), unset = NA)
  on.exit(for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, stats::setNames(list(old[[k]]), k)), add = TRUE)
  on.exit(pliman:::.gpu_reset_lost(), add = TRUE)
  Sys.unsetenv(c("PLIMAN_GPU_PROVIDER", "PLIMAN_ONNX_LIB"))
  pliman:::.gpu_reset_lost()
  local_mocked_bindings(.sam3_cuda_lib = function() "ort_cuda.dll", .cuda_runtime_dirs = function() "nvidia",
                        .sam3_use_gpu = function(want_gpu) isTRUE(want_gpu))
  expect_equal(pliman:::.sam3_device(FALSE), "cpu")
  expect_equal(pliman:::.sam3_device(TRUE), "cuda")
  expect_equal(pliman:::.sam3_device(TRUE, "efficientsam3"), "gpu")
  Sys.setenv(PLIMAN_GPU_PROVIDER = "dml")
  expect_equal(pliman:::.sam3_device(TRUE), "gpu")
  Sys.unsetenv("PLIMAN_GPU_PROVIDER")
  assign("sam3_cuda_off", TRUE, envir = pliman:::.gpu_state)   # after a CUDA failure
  expect_equal(pliman:::.sam3_device(TRUE), "cpu")
  pliman:::.gpu_reset_lost()
  expect_equal(pliman:::.sam3_device(TRUE), "cuda")
  local_mocked_bindings(.sam3_cuda_lib = function() NULL)
  expect_equal(pliman:::.sam3_device(TRUE, quiet = TRUE), "cpu")
})

test_that("an empty SAM 3 GPU output is repeated on the CPU with the int8 graphs", {
  old <- options(pliman.sam3_precision = NULL)
  on.exit(options(old), add = TRUE)
  on.exit(pliman:::.gpu_reset_lost(), add = TRUE)
  pliman:::.gpu_reset_lost()
  set_for <- function(p) structure(list(vision = paste0("v_", p), text = "t", decoder = paste0("d_", p)),
                                   precision = p, variant = "sam3")
  calls <- list()
  local_mocked_bindings(
    .sam3_device = function(...) "cuda",
    .resolve_sam3_files = function(dir, strict = FALSE, variant = "sam3", precision = "fp16") set_for(precision),
    .sam3_tokenize = function(...) list(input_ids = 1:32, attention_mask = rep(1L, 32)),
    .sam3_lib = function(device) device,
    .sam3_check_cuda = function(...) invisible(TRUE),
    .sam3_refresh = function(files, ...) files,
    run_sam3_cpp = function(...) {
      a <- list(...)
      calls[[length(calls) + 1L]] <<- a[c("vision_path", "use_gpu", "lib_path")]
      if (isTRUE(a$use_gpu)) stop("SAM 3 vision encoder: empty output on the GPU (cuda; device reset or GPU memory exhausted).")
      list(boxes = matrix(c(1, 1, 5, 5), 1), scores = 0.9, masks = list(), presence = 0.9,
           timing = c(vision = 1, text = 0, decoder = 0))
    }
  )
  m <- array(0.5, c(20, 20, 3))
  expect_message(r <- pliman:::.run_sam3(m, boxes = data.frame(xmin = 1, ymin = 1, xmax = 5, ymax = 5), mask = FALSE, verbose = FALSE), "repeating on the CPU")
  expect_equal(nrow(r$boxes), 1L)
  expect_equal(calls[[1]], list(vision_path = "v_fp16", use_gpu = TRUE, lib_path = "cuda"))
  expect_equal(calls[[2]], list(vision_path = "v_int8", use_gpu = FALSE, lib_path = "cpu"))
  expect_true(isTRUE(pliman:::.gpu_state$sam3_cuda_off))
})

test_that("the SAM 3 prefetch depth follows options(pliman.sam3_prefetch)", {
  old <- options(pliman.sam3_prefetch = NULL)
  on.exit(options(old), add = TRUE)
  expect_equal(pliman:::.sam3_pf_depth(), 2L)   # default
  options(pliman.sam3_prefetch = 3L)
  expect_equal(pliman:::.sam3_pf_depth(), 3L)
  options(pliman.sam3_prefetch = 2L)
  expect_equal(pliman:::.sam3_pf_depth(), 2L)
  options(pliman.sam3_prefetch = FALSE)
  expect_equal(pliman:::.sam3_pf_depth(), 0L)
  options(pliman.sam3_prefetch = 0)
  expect_equal(pliman:::.sam3_pf_depth(), 0L)
  options(pliman.sam3_prefetch = TRUE)
  expect_equal(pliman:::.sam3_pf_depth(), 2L)
  options(pliman.sam3_prefetch = 50)
  expect_equal(pliman:::.sam3_pf_depth(), 8L)
})

test_that("SAM 3 prefetch jobs are shared, re-queued with memory and dropped", {
  pf <- pliman:::.sam3_pf
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  folder <- withr::local_tempdir()
  dir.create(file.path(folder, "queue"))
  img <- file.path(folder, "a.jpg")
  writeLines("x", img)
  pf$active <- TRUE
  pf$dir <- folder
  pf$cfg <- list(queue = file.path(folder, "queue"))
  pf$jobs <- list()
  pf$spec <- list()
  pf$next_id <- 0L
  # two classes without memory share one encoding of the photo
  id1 <- pliman:::.sam3_pf_request(1, 1, img, NULL)
  id2 <- pliman:::.sam3_pf_request(1, 2, img, NULL)
  expect_identical(id1, id2)
  expect_length(list.files(pf$cfg$queue, pattern = "\\.rds$"), 1L)
  expect_null(pliman:::.sam3_pf_memory(1, 1))
  # once class 1 has a memory, the photo is queued again for it; the shared job stays
  mem <- list(array(0.5, c(4, 4, 3)))
  id3 <- pliman:::.sam3_pf_request(1, 1, img, mem)
  expect_false(identical(id3, id1))
  expect_identical(pliman:::.sam3_pf_memory(1, 1), mem)
  expect_length(list.files(pf$cfg$queue, pattern = "\\.rds$"), 2L)
  # the request with memory is kept when asked again (with or without memory)
  expect_identical(pliman:::.sam3_pf_request(1, 1, img, NULL), id3)
  jb <- readRDS(pf$jobs[[id3]]$queue_file)
  expect_identical(jb$memory, mem)
  expect_identical(jb$path, img)
  # images before 2 are forgotten and their queue files removed
  pliman:::.sam3_pf_forget_before(2)
  expect_length(pf$jobs, 0L)
  expect_length(pf$spec, 0L)
  expect_length(list.files(pf$cfg$queue), 0L)
})

test_that("the SAM 3 double-click mode follows its argument, then the option", {
  withr::local_options(pliman.sam3_double_click = NULL)
  expect_false(pliman:::.sam3_double_click())
  expect_true(pliman:::.sam3_double_click(TRUE))
  withr::local_options(pliman.sam3_double_click = TRUE)
  expect_true(pliman:::.sam3_double_click())
  expect_false(pliman:::.sam3_double_click(FALSE))
})

test_that("the SAM 3 background encoder waits while the session is busy", {
  pf <- pliman:::.sam3_pf
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  folder <- withr::local_tempdir()
  queue <- file.path(folder, "queue")
  dir.create(queue)
  busy <- file.path(folder, "busy")
  # .sam3_pf_busy() creates and removes the file only while the encoder is active
  expect_false(pliman:::.sam3_pf_busy(TRUE))
  pf$active <- TRUE
  pf$cfg <- list(queue = queue, busy_file = busy)
  expect_true(pliman:::.sam3_pf_busy(TRUE))
  expect_true(file.exists(busy))
  pliman:::.sam3_pf_busy(FALSE)
  expect_false(file.exists(busy))
  pliman:::.sam3_pf_reset()

  # the worker loop: a prefetch job ("5_") waits for the busy file (here until it is
  # `busy_max` s old), an urgent job ("1_") does not
  run_job <- function(prefix) {
    unlink(list.files(folder, full.names = TRUE, recursive = TRUE))
    dir.create(queue, showWarnings = FALSE)
    stop_file <- file.path(folder, "stop")
    out <- file.path(folder, paste0(prefix, "j.s3f"))
    saveRDS(list(id = "j", tensor = 0, file = out), file.path(queue, paste0(prefix, "j000001.rds")))
    file.create(busy)
    cfg <- list(vision = "v.onnx", dev = "cpu", use_gpu = FALSE, device_id = -1L, size = 8L,
                options = list(), queue = queue, stop_file = stop_file,
                ready_file = file.path(folder, "ready"), fatal_file = file.path(folder, "fatal"),
                parent_pid = Sys.getpid(), busy_file = busy, busy_max = 1)
    t0 <- Sys.time()
    took <- NA_real_
    testthat::local_mocked_bindings(
      .sam3_lib = function(...) "lib",
      sam3_vision_save_cpp = function(tensor, h, w, vision, lib, file, ...) {
        took <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        writeLines("x", file)
        writeLines("stop", stop_file)
        list()
      },
      .package = "pliman")
    expect_true(pliman:::.sam3_pf_loop(cfg))
    expect_true(file.exists(out))
    took
  }
  expect_gte(run_job("5_"), 0.9)
  expect_lt(run_job("1_"), 0.9)
})

test_that("SAM 3 feature files are read back and corrupt ones rejected", {
  f <- withr::local_tempfile(fileext = ".s3f")
  con <- file(f, "wb")
  writeBin(charToRaw("PS3V"), con)
  writeBin(1L, con, size = 4)
  writeBin(as.raw(1:8), con)                     # hash
  writeBin(c(12L, 0L), con, size = 4)            # tensor size (uint64)
  writeBin(as.raw(0), con)                       # no tracker outputs
  for (k in 1:4) {
    writeBin(2L, con, size = 4)                  # ndims
    writeBin(c(2L, 0L, 3L, 0L), con, size = 4)   # dims (int64)
    writeBin(c(6L, 0L), con, size = 4)           # n (uint64)
    writeBin(as.numeric(1:6), con, size = 4)     # float32 data
  }
  close(con)
  on.exit(pliman:::onnx_clear_encoder_cache_cpp(), add = TRUE)
  expect_true(pliman:::sam3_vision_load_cpp(f, "vision.onnx"))
  bad <- withr::local_tempfile(fileext = ".s3f")
  writeBin(readBin(f, "raw", file.size(f) - 8L), bad)   # truncated
  expect_false(pliman:::sam3_vision_load_cpp(bad, "vision.onnx"))
  expect_false(pliman:::sam3_vision_load_cpp(file.path(tempdir(), "none.s3f"), "vision.onnx"))
  expect_false(pliman:::sam3_vision_cached_cpp(rep(0.1, 12), 2L, 2L, "vision.onnx"))
})

test_that("old SAM 3 vision encoders are recognised and the click decoder precision is mapped", {
  f <- withr::local_tempfile()
  writeBin(raw(10), f)
  expect_false(pliman:::.sam3_vision_outdated(f))
  expect_false(pliman:::.sam3_vision_outdated(file.path(tempdir(), "missing.onnx")))
  expect_true(pliman:::.sam3_vision_outdated(f, old_sizes = 10))
  expect_true(938583365 %in% pliman:::.sam3_vision_no_tracker_sizes)
  expect_equal(pliman:::.sam3_click_precision("int8"), "fp32")
  expect_equal(pliman:::.sam3_click_precision("fp16"), "fp16")
  expect_equal(pliman:::.sam3_click_precision("fp32"), "fp32")
})

test_that("image_segment_dl() passes double_click to the SAM 3 drawing", {
  # the argument reaches .run_sam3() and its drawing mode
  expect_true("double_click" %in% names(formals(pliman:::.run_sam3)))
  seen <- NULL
  local_mocked_bindings(
    .run_sam3 = function(mat, ..., double_click = NULL) {
      seen <<- double_click
      stop("stop-here")
    },
    .package = "pliman"
  )
  img <- pliman::image_pliman("sev_leaf.jpg")
  try(image_segment_dl(img, model = "sam3", double_click = TRUE, plot = FALSE,
                       verbose = FALSE), silent = TRUE)
  expect_true(isTRUE(seen))
  # and stays out of the graphical parameters
  expect_false("double_click" %in% names(pliman:::.filter_plot_dots(list(double_click = TRUE, lwd = 2))))
})

test_that("SAM 3 searches ahead: queued once per set of exemplars, read back, replaced", {
  pf <- pliman:::.sam3_pf
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  folder <- withr::local_tempdir()
  queue <- file.path(folder, "queue")
  dir.create(queue)
  pf$active <- TRUE
  pf$predecode <- TRUE
  pf$dir <- folder
  pf$cfg <- list(queue = queue, fatal_file = file.path(folder, "fatal"))
  pf$jobs <- list(); pf$spec <- list(); pf$dec <- list(); pf$dec_tile <- list(); pf$dec_res <- list()
  pf$next_id <- 0L
  job <- list(path = "a.png", calls = list(list(cid = 0L), list(cid = 1L)))
  id <- pliman:::.sam3_pf_submit_decode(3, "t2", c("k1", "k2"), job)
  expect_length(list.files(queue, pattern = "^5_.*\\.rds$"), 1L)
  q <- readRDS(pf$jobs[[id]]$queue_file)
  expect_identical(q$type, "detect")
  # the same exemplars: not queued again
  expect_null(pliman:::.sam3_pf_submit_decode(3, "t2", c("k1", "k2"), job))
  # other exemplars for the same part: the job not started yet is replaced
  id2 <- pliman:::.sam3_pf_submit_decode(3, "t2", c("k3"), job)
  expect_null(pf$jobs[[id]])
  expect_length(list.files(queue, pattern = "\\.rds$"), 1L)
  # the worker's result is read back (the job awaited goes ahead of the queue)
  saveRDS(list(list(boxes = data.frame(xmin = 1), contours = list())), pf$jobs[[id2]]$file)
  local_mocked_bindings(.sam3_pf_alive = function() TRUE)
  r <- pliman:::.sam3_pf_decoded("k3")
  expect_equal(r$boxes$xmin, 1)
  expect_true(file.exists(file.path(queue, paste0("1_", id2, ".rds"))))
  expect_equal(pliman:::.sam3_pf_decoded("k3")$boxes$xmin, 1)   # kept in memory
  expect_null(pliman:::.sam3_pf_decoded("unknown"))
  # a failed search is not used (the caller runs it) and does not stop the encoder
  id3 <- pliman:::.sam3_pf_submit_decode(4, "t1", "k4", job)
  writeLines("boom", paste0(pf$jobs[[id3]]$file, ".err"))
  expect_null(pliman:::.sam3_pf_decoded("k4"))
  expect_true(pliman:::.sam3_pf_active())
  # photos left behind take their searches with them
  pliman:::.sam3_pf_forget_except(4)
  expect_null(pf$jobs[[id2]])
  # nothing is queued when the searches ahead are off
  pf$predecode <- FALSE
  expect_null(pliman:::.sam3_pf_submit_decode(5, "t1", "k5", job))
})

test_that("a photo whose parts changed loses its encodings and searches, the others keep theirs", {
  pf <- pliman:::.sam3_pf
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  folder <- withr::local_tempdir()
  queue <- file.path(folder, "queue")
  dir.create(queue)
  pf$active <- TRUE
  pf$predecode <- TRUE
  pf$dir <- folder
  pf$cfg <- list(queue = queue, fatal_file = file.path(folder, "fatal"))
  pf$jobs <- list(); pf$spec <- list(); pf$dec <- list(); pf$dec_tile <- list(); pf$dec_res <- list()
  pf$next_id <- 0L
  job <- list(path = "a.png", calls = list(list(cid = 0L)))
  d3 <- pliman:::.sam3_pf_submit_decode(3, "t1", "k31", job)
  d4 <- pliman:::.sam3_pf_submit_decode(4, "t1", "k41", job)
  pf$jobs$e3 <- list(id = "e3", image = 3, file = file.path(folder, "e3.rds"),
                     queue_file = file.path(queue, "5_e3.rds"), status = "sent")
  pf$spec[["3 t1"]] <- list(id = "e3", image = 3, has_mem = FALSE, crop = c(1, 10, 1, 10))
  pf$spec[["4 t1"]] <- list(id = "e4", image = 4, has_mem = FALSE, crop = c(1, 10, 1, 10))
  pliman:::.sam3_pf_forget_photo(3)
  expect_null(pf$jobs$e3)
  expect_null(pf$jobs[[d3]])
  expect_null(pf$spec[["3 t1"]])
  expect_false(is.null(pf$jobs[[d4]]))
  expect_false(is.null(pf$spec[["4 t1"]]))
  expect_length(list.files(queue, pattern = "\\.rds$"), 1L)
})

test_that("pick queues the parts of the photo again, the part on screen first", {
  pf <- pliman:::.sam3_pf
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  withr::local_envvar(PLIMAN_SAM3_CACHE = "2")
  folder <- withr::local_tempdir()
  queue <- file.path(folder, "queue")
  dir.create(queue)
  img <- file.path(folder, "a.png")
  writeLines("x", img)
  pf$active <- TRUE
  pf$dir <- folder
  pf$cfg <- list(queue = queue, fatal_file = file.path(folder, "fatal"))
  pf$jobs <- list(); pf$spec <- list(); pf$next_id <- 0L
  rv <- new.env()
  tl <- lapply(1:4, function(j) list(crop = c(j, j + 10, 1, 10), strip = if (j > 1) list(matrix(0, 2, 2)) else list()))
  rv$plans <- list("7" = list(tiles = tl))
  pliman:::.sam3_rv_requeue(rv, 7, img, first = 3L)
  q <- list.files(queue, pattern = "\\.rds$")
  expect_length(q, 4L)
  expect_equal(sum(startsWith(q, "1_")), 1L)            # only the part on screen is urgent
  expect_equal(pf$spec[["7 t3"]]$id, pf$jobs[[sub("^1_(.*)\\.rds$", "\\1", q[startsWith(q, "1_")])]]$id)
  expect_equal(Sys.getenv("PLIMAN_SAM3_CACHE"), "5")    # room for every part
  # nothing to do without a plan or without the background process
  pliman:::.sam3_rv_requeue(rv, 8, img)
  expect_length(list.files(queue, pattern = "\\.rds$"), 4L)
})

test_that("the SAM 3 worker runs a search job and writes its results", {
  folder <- withr::local_tempdir()
  queue <- file.path(folder, "queue")
  dir.create(queue)
  stop_file <- file.path(folder, "stop")
  out <- file.path(folder, "j.rds")
  saveRDS(list(id = "j", type = "detect", file = out), file.path(queue, "1_j000001.rds"))
  cfg <- list(vision = "v.onnx", dev = "cpu", use_gpu = FALSE, device_id = -1L, size = 8L,
              options = list(), queue = queue, stop_file = stop_file,
              ready_file = file.path(folder, "ready"), fatal_file = file.path(folder, "fatal"),
              parent_pid = Sys.getpid())
  testthat::local_mocked_bindings(
    .sam3_lib = function(...) "lib",
    .sam3_pf_decode = function(jb) { writeLines("stop", stop_file); list(list(boxes = data.frame(xmin = 7))) },
    .package = "pliman")
  expect_true(pliman:::.sam3_pf_loop(cfg))
  r <- readRDS(out)
  expect_equal(r[[1]]$boxes$xmin, 7)
  expect_named(attr(r, "sec"), c("start", "end"))
})

test_that("searches ahead follow the option and the GPU memory", {
  withr::local_options(pliman.sam3_predecode = NULL)
  expect_true(pliman:::.sam3_pf_predecode_auto(FALSE))
  local_mocked_bindings(.gpu_info_cached = function() list(available = TRUE, device_id = 0L, vram_mb = 4096))
  expect_false(pliman:::.sam3_pf_predecode_auto(TRUE, 0L))
  local_mocked_bindings(.gpu_info_cached = function() list(available = TRUE, device_id = 0L, vram_mb = 8188))
  expect_true(pliman:::.sam3_pf_predecode_auto(TRUE, 0L))
  withr::local_options(pliman.sam3_predecode = FALSE)
  expect_false(pliman:::.sam3_pf_predecode_auto(TRUE, 0L))
  withr::local_options(pliman.sam3_predecode = TRUE)
  expect_true(pliman:::.sam3_pf_predecode_auto(TRUE, 0L))
})

test_that("a long wait for the background process is reported every 15 s", {
  on.exit(pliman:::.sam3_pf_reset(), add = TRUE)
  expect_equal(pliman:::.sam3_pf_heartbeat(3, 0), 0)            # quiet at first
  expect_message(b <- pliman:::.sam3_pf_heartbeat(9, 0), "loads the encoder")
  expect_equal(b, 9)
  expect_silent(expect_equal(pliman:::.sam3_pf_heartbeat(20, 9), 9))
  expect_message(expect_equal(pliman:::.sam3_pf_heartbeat(25, 9), 25), "25 s")
  # the note on loading the encoder is not repeated in the wait for the next part
  expect_message(m <- pliman:::.sam3_pf_heartbeat(9, 0), "still encoding")
  expect_false(any(grepl("loads the encoder", testthat::capture_messages(pliman:::.sam3_pf_heartbeat(9, 0)))))
})

test_that("the early background encoder starts only for the full SAM 3 with the prefetch on", {
  mat <- array(0.5, c(32, 24, 3))
  # off by option, for EfficientSAM3, and when a background session already runs
  withr::local_options(pliman.sam3_prefetch = 0)
  expect_false(pliman:::.sam3_pf_early(mat, variant = "sam3", verbose = FALSE))
  withr::local_options(pliman.sam3_prefetch = 2)
  expect_false(pliman:::.sam3_pf_early(mat, variant = "efficientsam3", verbose = FALSE))
  local_mocked_bindings(.sam3_pf_active = function() TRUE)
  expect_false(pliman:::.sam3_pf_early(mat, variant = "sam3", verbose = FALSE))
})
