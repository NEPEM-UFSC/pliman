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

toy_image <- function() {
  m <- array(0.5, dim = c(32, 32, 3))
  class(m) <- c("image", "array")
  m
}

run_toy <- function(model, ...) {
  image_panoptic_dl(toy_image(), model = fixture(model), engine = "cpu",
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
