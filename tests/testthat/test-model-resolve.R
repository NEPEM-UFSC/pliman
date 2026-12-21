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

test_that("web-page links become raw-file links", {
  expect_equal(
    .raw_file_url("https://huggingface.co/user/repo/blob/main/best.pt"),
    "https://huggingface.co/user/repo/resolve/main/best.pt"
  )
  expect_equal(
    .raw_file_url("https://github.com/user/repo/blob/main/models/m.onnx"),
    "https://raw.githubusercontent.com/user/repo/main/models/m.onnx"
  )
  url <- "https://github.com/user/repo/releases/download/v1/m.onnx"
  expect_equal(.raw_file_url(url), url)
})

test_that("a downloaded web page is told apart from binary weights", {
  html <- tempfile(fileext = ".pt")
  writeLines("<!doctype html>\n<html><head></head></html>", html)
  expect_true(.is_html_file(html))
  bin <- tempfile(fileext = ".pt")
  writeBin(as.raw(c(0x50, 0x4b, 0x03, 0x04, 0xe9, 0xff, 0x00, 0x80, 0xc3, 0x28)), bin)
  expect_false(.is_html_file(bin))
  expect_false(.is_html_file(tempfile()))
})

test_that(".pt_as_onnx leaves ONNX paths alone and reuses a fresh sibling .onnx", {
  expect_equal(.pt_as_onnx("model.onnx"), "model.onnx")
  d <- tempfile(); dir.create(d)
  pt <- file.path(d, "best.pt"); writeBin(as.raw(1:10), pt)
  Sys.sleep(1.1)
  ox <- file.path(d, "best.onnx"); writeBin(as.raw(1:10), ox)
  expect_equal(.pt_as_onnx(pt), normalizePath(ox, winslash = "/"))
})

test_that(".same_file compares normalised paths", {
  f <- tempfile(); writeLines("x", f)
  expect_true(.same_file(f, normalizePath(f)))
  expect_false(.same_file(f, tempfile()))
})
