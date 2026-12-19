test_that("clip-vit-b32 resolves to the vision encoder, not the text encoder", {
  d <- file.path(tempdir(), paste0("models_", as.integer(stats::runif(1, 1, 1e8))))
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  for (f in c("clip-vit-b32-text.onnx", "clip-vit-b32-vision.onnx")) {
    writeBin(raw(2000), file.path(d, f))
  }
  p <- pliman:::.find_local_model("clip-vit-b32", dir = d)
  expect_equal(basename(p), "clip-vit-b32-vision.onnx")
})

test_that("clip-vit-b32 is not matched to the text encoder alone", {
  d <- file.path(tempdir(), paste0("models_", as.integer(stats::runif(1, 1, 1e8))))
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  writeBin(raw(2000), file.path(d, "clip-vit-b32-text.onnx"))
  expect_null(pliman:::.find_local_model("clip-vit-b32", dir = d))
})
