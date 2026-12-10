# Regression tests for the panoptic module's model plumbing.
#
# The fixtures in tests/testthat/fixtures/ are 20 KB ONNX graphs that follow the same
# output contract as Mask2Former/OneFormer exports ([1, Q, C+1] class logits with
# "no object" last, [1, Q, h, w] mask logits), so these tests exercise the real C++
# merge and the input/engine fixes without downloading any weights.

skip_if_no_onnx <- function() {
  lib <- tryCatch(pliman_onnx_lib_path(engine = "cpu"), error = function(e) NULL)
  skip_if(is.null(lib) || !file.exists(lib), "ONNX Runtime library not installed")
  lib
}

fixture <- function(...) test_path("fixtures", ...)

toy_image <- function(w = 32, h = 32) {
  m <- array(0.5, dim = c(w, h, 3))
  class(m) <- c("image", "array")
  m
}

run_toy <- function(model, img = toy_image(), ...) {
  image_panoptic_dl(img, model = fixture(model), engine = "cpu",
                    plot = FALSE, verbose = FALSE, ...)
}

test_that("the OneFormer task prompt maps to the canonical CLIP token ids", {
  pan <- pliman:::.clip_task_tokens("panoptic")
  expect_length(pan, 77)
  expect_identical(pan[1:7], c(49406, 518, 10549, 533, 1072, 24755, 49407))
  expect_true(all(pan[8:77] == 49407))
  expect_identical(pliman:::.clip_task_tokens()[1:7], pan[1:7])
  expect_false(identical(pliman:::.clip_task_tokens("semantic"), pan))
  expect_false(identical(pliman:::.clip_task_tokens("instance"), pan))
  expect_error(pliman:::.clip_task_tokens("nope"))
})

test_that("engine selection falls back to whichever runtime is installed", {
  ch <- pliman:::.onnx_engine_choice
  expect_identical(ch("gpu", gpu_available = TRUE, cpu_available = TRUE),
                   list(engine = "gpu", fallback = FALSE))
  expect_identical(ch("gpu", gpu_available = FALSE, cpu_available = TRUE),
                   list(engine = "cpu", fallback = TRUE))
  expect_identical(ch("cpu", gpu_available = TRUE, cpu_available = TRUE),
                   list(engine = "cpu", fallback = FALSE))
  expect_error(ch("gpu", gpu_available = FALSE, cpu_available = FALSE),
               "onnx_install")
})

test_that("the model input inventory names the image and the extra inputs", {
  lib <- skip_if_no_onnx()
  io <- pliman:::get_onnx_model_inputs_cpp(fixture("toy_panoptic_task.onnx"), lib,
                                           num_threads = 1L, use_gpu = FALSE)
  expect_identical(io$names, c("images", "task_tokens"))
  expect_identical(io$image_input, "images")
  expect_identical(io$extra_inputs, "task_tokens")
  expect_identical(io$dims[[2]], c(1L, 77L))
})

test_that("a dynamic batch axis in task_tokens is resolved from the token count", {
  io <- list(names = c("images", "task_tokens"),
             dims = list(c(1L, 3L, 32L, 32L), c(-1L, 77L)),
             extra_inputs = "task_tokens", image_input = "images", n_inputs = 2L)
  ex <- pliman:::.panoptic_extra_inputs(io, task = "panoptic", verbose = FALSE)
  expect_identical(ex$task_tokens$dims, c(1L, 77L))
  expect_length(ex$task_tokens$values, 77)
})

test_that("explicit tokens win over the built task prompt", {
  io <- list(names = c("images", "task_tokens"),
             dims = list(c(1L, 3L, 32L, 32L), c(1L, 77L)),
             extra_inputs = "task_tokens", image_input = "images", n_inputs = 2L)
  sem <- pliman:::.clip_task_tokens("semantic")
  ex <- pliman:::.panoptic_extra_inputs(io, extra_inputs = list(task_tokens = sem),
                                       verbose = FALSE)
  expect_identical(ex$task_tokens$values, sem)
  expect_identical(ex$task_tokens$dims, c(1L, 77L))
  inst <- pliman:::.panoptic_extra_inputs(io, task = "instance", verbose = FALSE)
  expect_identical(inst$task_tokens$values, pliman:::.clip_task_tokens("instance"))
})

test_that("a single-input panoptic model is segmented and labeled from metadata", {
  skip_if_no_onnx()
  res <- run_toy("toy_panoptic.onnx")
  expect_s3_class(res, "image_panoptic_dl")
  segs <- res$segments
  expect_setequal(segs$label, c("thing_a", "thing_b", "stuff_c"))
  expect_false(segs$is_thing[segs$label == "stuff_c"])
  expect_true(all(segs$is_thing[segs$label != "stuff_c"]))
  expect_equal(sum(segs$area), 32 * 32)
  expect_equal(segs$area[segs$label == "stuff_c"], 512)
})

test_that("a model with a task_tokens input receives the panoptic prompt", {
  skip_if_no_onnx()
  res <- run_toy("toy_panoptic_task.onnx")
  expect_setequal(res$segments$label, c("thing_a", "thing_b", "stuff_c"))

  explicit <- run_toy("toy_panoptic_task.onnx",
                      task_tokens = pliman:::.clip_task_tokens("panoptic"))
  expect_equal(image_data(explicit$panoptic), image_data(res$panoptic))
})

test_that("unknown extra inputs abort with a hint instead of a raw ORT error", {
  skip_if_no_onnx()
  expect_error(run_toy("toy_panoptic_aux.onnx"), "box_prompts")
  expect_error(run_toy("toy_panoptic_aux.onnx"), "extra_inputs")
  expect_error(run_toy("toy_panoptic_aux.onnx", extra_inputs = list(box_prompt = c(0, 1))),
               "Unknown name")

  res <- run_toy("toy_panoptic_aux.onnx", extra_inputs = list(box_prompts = c(0, 1)))
  expect_setequal(res$segments$label, c("thing_a", "thing_b", "stuff_c"))
})

test_that("missing metadata warns and falls back to class_N labels", {
  skip_if_no_onnx()
  expect_message(
    res <- run_toy("toy_panoptic_nometa.onnx"),
    "class_names"
  )
  expect_true(all(grepl("^class_", res$segments$label)))
  expect_false(any(res$segments$is_thing))
})

test_that("class_names and thing_ids override the ONNX metadata", {
  skip_if_no_onnx()
  res <- run_toy("toy_panoptic.onnx",
                 class_names = c("A", "B", "C"), thing_ids = c(0L, 2L))
  expect_setequal(res$segments$label, c("A", "B", "C"))
  expect_true(res$segments$is_thing[res$segments$label == "C"])
  expect_false(res$segments$is_thing[res$segments$label == "B"])
})

test_that("the canvas follows the graph shape, then imgsz, then metadata", {
  shape <- pliman:::.panoptic_image_shape
  fixed <- list(image_dims = c(1L, 3L, 544L, 960L))
  dynamic <- list(image_dims = c(1L, 3L, -1L, -1L))
  half <- list(image_dims = c(1L, 3L, 544L, -1L))

  expect_identical(shape(fixed), c(w = 960L, h = 544L))
  expect_identical(shape(fixed, imgsz = c(640, 480)), c(w = 640L, h = 480L))
  expect_identical(shape(fixed, imgsz = 512), c(w = 512L, h = 512L))
  expect_identical(shape(dynamic), c(w = 1024L, h = 1024L))
  expect_identical(shape(dynamic, imgsz = c(960, 544)), c(w = 960L, h = 544L))
  expect_identical(shape(half), c(w = 1024L, h = 544L))
  expect_identical(shape(NULL), c(w = 1024L, h = 1024L))
})

test_that("a non-square model receives a canvas of its own shape", {
  skip_if_no_onnx()
  # graph input is [1, 3, 32, 64] (H x W): a 64 x 32 image fills the canvas, so the
  # mask grid maps 1:1 and the class proportions are the ones of the fixture
  res <- run_toy("toy_panoptic_wide.onnx", img = toy_image(64, 32))
  expect_identical(res$params$input_width, 64L)
  expect_identical(res$params$input_height, 32L)
  expect_setequal(res$segments$label, c("thing_a", "thing_b", "stuff_c"))
  expect_equal(sum(res$segments$area), 64 * 32)
  expect_equal(res$segments$area[res$segments$label == "stuff_c"], 64 * 16)
})

test_that("dense semantic logits are argmaxed into segments", {
  skip_if_no_onnx()
  res <- run_toy("toy_panoptic_dense.onnx")
  expect_identical(res$params$output_mode, "dense")
  segs <- res$segments
  expect_setequal(segs$label, c("thing_a", "thing_b", "stuff_c"))
  expect_equal(sum(segs$area), 32 * 32)
  expect_setequal(segs$area, c(256L, 256L, 512L))
  expect_false(segs$is_thing[segs$label == "stuff_c"])
})

test_that("post-processed classes, scores and binary masks are accepted", {
  skip_if_no_onnx()
  res <- run_toy("toy_panoptic_post.onnx")
  expect_identical(res$params$output_mode, "postprocessed")
  segs <- res$segments
  expect_setequal(segs$label, c("thing_a", "thing_b", "stuff_c"))
  expect_equal(sum(segs$area), 32 * 32)
  expect_setequal(segs$area, c(256L, 256L, 512L))
  # the low-score query (0.1) is dropped by score_threshold = 0.8
  expect_equal(res$params$n_kept, 3L)
})

test_that("a non-float image input fails in the preflight, before inference", {
  skip_if_no_onnx()
  expect_error(run_toy("toy_panoptic_uint8.onnx"), "uint8")
  expect_error(run_toy("toy_panoptic_uint8.onnx"), "float32")
  expect_error(run_toy("toy_panoptic_fp16.onnx"), "float16")
})

test_that("a TensorRT-only graph is reported as such", {
  skip_if_no_onnx()
  err <- tryCatch(run_toy("toy_panoptic_plugin.onnx"), error = function(e) conditionMessage(e))
  expect_match(err, "TensorRT")
  expect_match(err, "tao export")
  expect_true(pliman:::.panoptic_plugin_error(err))
  expect_false(pliman:::.panoptic_plugin_error("some other ONNX failure"))
  expect_false(pliman:::.panoptic_plugin_error(NULL))
})

test_that("the preflight reports the inputs of a model it cannot run", {
  lib <- skip_if_no_onnx()
  io <- pliman:::get_onnx_model_inputs_cpp(fixture("toy_panoptic_wide.onnx"), lib,
                                           num_threads = 1L, use_gpu = FALSE)
  expect_identical(io$image_dims, c(1L, 3L, 32L, 64L))  # [N, C, H, W]
  expect_identical(io$image_type, "float")
  expect_length(io$extra_inputs, 0L)

  u8 <- pliman:::get_onnx_model_inputs_cpp(fixture("toy_panoptic_uint8.onnx"), lib,
                                           num_threads = 1L, use_gpu = FALSE)
  expect_identical(u8$image_type, "uint8")
  expect_error(pliman:::.panoptic_check_image_input(u8), "uint8")
})

test_that("preprocess overrides are validated and applied", {
  expect_identical(pliman:::.panoptic_preprocess()$mean, c(0.485, 0.456, 0.406))
  cfg <- pliman:::.panoptic_preprocess(list(mean = c(0, 0, 0), std = c(1, 1, 1),
                                            rgb = FALSE, pad = "center"))
  expect_identical(cfg$mean, c(0, 0, 0))
  expect_identical(cfg$pad, "center")
  expect_false(cfg$rgb)
  expect_error(pliman:::.panoptic_preprocess(list(nope = 1)), "Unknown")
  expect_error(pliman:::.panoptic_preprocess(list(std = c(1, 0, 1))), "std")
  expect_error(pliman:::.panoptic_preprocess("imagenet"), "list")
})

test_that("channel order, value scale and pad mode are honoured", {
  m <- array(0, dim = c(4, 4, 3))
  class(m) <- c("image", "array")
  m[, , 1] <- 1      # red
  m[, , 2] <- 0
  m[, , 3] <- 0
  rgb <- pliman:::.preprocess_nchw(m, target_size = 4, mean = rep(0, 3), std = rep(1, 3))
  bgr <- pliman:::.preprocess_nchw(m, target_size = 4, mean = rep(0, 3), std = rep(1, 3),
                                   rgb = FALSE)
  expect_equal(rgb[1:16], rep(1, 16))
  expect_equal(bgr[1:16], rep(0, 16))
  expect_equal(bgr[33:48], rep(1, 16))

  scaled <- pliman:::.preprocess_nchw(m * 255, target_size = 4, mean = rep(0, 3),
                                      std = rep(1, 3), scale = 1 / 255)
  expect_equal(scaled[1:16], rep(1, 16))

  # models that take 0-255 pixels (many TAO graphs normalize inside the graph)
  raw <- array(as.raw(0), dim = c(4, 4, 3))
  class(raw) <- c("image", "array")
  raw[, , 1] <- as.raw(255)
  px255 <- pliman:::.preprocess_nchw(raw, target_size = 4, mean = rep(0, 3),
                                     std = rep(1, 3), scale = 1)
  expect_equal(px255[1:16], rep(255, 16))
  expect_equal(px255[17:32], rep(0, 16))
  auto <- pliman:::.preprocess_nchw(raw, target_size = 4, mean = rep(0, 3),
                                    std = rep(1, 3))
  expect_equal(auto[1:16], rep(1, 16))

  # a 8x4 image letterboxed on a 8x8 canvas: top-left by default, centred on request
  wide <- array(0.5, dim = c(8, 4, 3))
  class(wide) <- c("image", "array")
  tl <- pliman:::.preprocess_nchw(wide, target_size = c(8, 8), letterbox = TRUE,
                                  mean = rep(0, 3), std = rep(1, 3))
  ct <- pliman:::.preprocess_nchw(wide, target_size = c(8, 8), letterbox = TRUE,
                                  mean = rep(0, 3), std = rep(1, 3), pad = "center")
  expect_identical(attr(tl, "dims"), c(1L, 3L, 8L, 8L))
  expect_identical(attr(tl, "pad_offset"), c(0, 0))
  expect_identical(attr(ct, "pad_offset"), c(0, 2))
  expect_equal(tl[1:32], rep(0.5, 32))          # rows 1-4 filled, 5-8 padded
  expect_equal(tl[33:64], rep(0, 32))
  expect_equal(ct[1:16], rep(0, 16))            # rows 1-2 padded, 3-6 filled, 7-8 padded
  expect_equal(ct[17:48], rep(0.5, 32))
  expect_equal(ct[49:64], rep(0, 16))
})

test_that("the C++ and the R preprocessors agree on a non-square canvas", {
  set.seed(1)
  base <- array(stats::runif(6 * 10 * 3), dim = c(6, 10, 3))
  class(base) <- c("image", "array")
  fast <- pliman:::.preprocess_nchw(base, target_size = c(16, 8), letterbox = TRUE)
  # a logical array misses the C++ fast path, so the R fallback runs
  slow <- pliman:::.preprocess_nchw(base > 0.5, target_size = c(16, 8), letterbox = TRUE)
  ref <- pliman:::.preprocess_nchw(array(as.numeric(base > 0.5), dim = dim(base)),
                                   target_size = c(16, 8), letterbox = TRUE)
  expect_equal(slow, ref, tolerance = 1e-12)
  expect_identical(attr(fast, "dims"), c(1L, 3L, 8L, 16L))

  # 6 x 10 image scaled to 5 x 8 on a 16 x 8 canvas: 5 padded columns on each side
  centre <- pliman:::.preprocess_nchw(base > 0.5, target_size = c(16, 8),
                                      letterbox = TRUE, pad = "center")
  expect_identical(attr(centre, "pad_offset"), c(5, 0))
  fast_centre <- pliman:::.preprocess_nchw(array(as.numeric(base > 0.5), dim = dim(base)),
                                           target_size = c(16, 8),
                                           letterbox = TRUE, pad = "center")
  expect_equal(centre, fast_centre, tolerance = 1e-12)
})

