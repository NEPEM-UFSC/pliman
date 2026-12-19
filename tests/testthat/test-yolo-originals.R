test_that("yolo_dataset_originals extracts only originals across splits and preserves data.yaml", {
  src <- tempfile("yolo_orig_src_")
  out <- tempfile("yolo_orig_out_")
  on.exit({
    unlink(src, recursive = TRUE)
    unlink(out, recursive = TRUE)
  }, add = TRUE)

  for (sp in c("train", "val", "test")) {
    dir.create(file.path(src, "images", sp), recursive = TRUE)
    dir.create(file.path(src, "labels", sp), recursive = TRUE)
  }

  write_pair <- function(sp, stem, ext = "jpg", lbl = "0 0.5 0.5 0.2 0.2") {
    writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), file.path(src, "images", sp, paste0(stem, ".", ext)))
    if (!is.null(lbl)) {
      writeLines(lbl, file.path(src, "labels", sp, paste0(stem, ".txt")))
    }
  }

  # train: 2 originals + every derived pattern
  write_pair("train", "img_001")
  write_pair("train", "img_002", ext = "png", lbl = "")
  write_pair("train", "img_001_aug1_noise")
  write_pair("train", "img_001_tile_1_2")
  write_pair("train", "synth_bg_001", lbl = "")
  write_pair("train", "scramble_001", lbl = "")
  write_pair("train", "bg_001", ext = "jpeg", lbl = "")
  write_pair("train", "img_001_copypaste1")
  write_pair("train", "img_001_bal2")
  write_pair("train", "review_001")
  write_pair("train", "extra_drop_01")

  # val: 1 original + derived
  write_pair("val", "img_003")
  write_pair("val", "img_003_tile_2_1")
  write_pair("val", "bg_002", lbl = "")

  # test: only derived (so test split should be dropped from data.yaml)
  write_pair("test", "img_004_tile_1_1")

  writeLines(c(
    paste0("path: ", normalizePath(src, winslash = "/")),
    "train: images/train",
    "val: images/val",
    "test: images/test",
    "nc: 1",
    "kpt_shape: [17, 3]",
    "names:",
    "  0: capsule"
  ), file.path(src, "data.yaml"))

  res <- yolo_dataset_originals(src, output_dir = out, exclude_pattern = "^extra_drop_", verbose = FALSE)
  expect_s3_class(res, c("yolo_dataset_originals", "yolo_dataset", "list"))
  expect_equal(res$dir, normalizePath(out, winslash = "/", mustWork = FALSE))
  expect_equal(sort(basename(list.files(file.path(out, "images", "train")))), c("img_001.jpg", "img_002.png"))
  expect_equal(sort(basename(list.files(file.path(out, "labels", "train")))), c("img_001.txt", "img_002.txt"))
  expect_equal(basename(list.files(file.path(out, "images", "val"))), "img_003.jpg")
  expect_false(dir.exists(file.path(out, "images", "test")))

  y <- readLines(file.path(out, "data.yaml"), warn = FALSE)
  expect_true(any(y == paste0("path: ", res$dir)))
  expect_true(any(y == "train: images/train"))
  expect_true(any(y == "val: images/val"))
  expect_false(any(grepl("^test:", y)))
  expect_true(any(y == "nc: 1"))
  expect_true(any(y == "kpt_shape: [17, 3]"))
  expect_true(any(grepl("0: capsule", y)))

  expect_equal(res$summary$kept, c(2L, 1L, 0L))
  expect_equal(res$summary$excluded, c(9L, 2L, 1L))

  # Pipe compatibility with internal helpers and yolo_dataset_stats()
  expect_equal(pliman:::.yolo_get_dir(res), res$dir)
  st <- yolo_dataset_stats(res, verbose = FALSE)
  expect_true(is.data.frame(st))
  expect_equal(st$objects[1], 2L)

  # overwrite = FALSE aborts
  expect_error(yolo_dataset_originals(src, output_dir = out, overwrite = FALSE, verbose = FALSE), "already exists")

  # overwrite = TRUE with toggles
  res2 <- yolo_dataset_originals(
    src,
    output_dir = out,
    exclude_background = FALSE,
    exclude_tiled = FALSE,
    exclude_empty = TRUE,
    exclude_pattern = "^extra_drop_",
    overwrite = TRUE,
    verbose = FALSE
  )
  # img_002 (empty), bg_001 (empty), bg_002 (empty) dropped; tiles kept across train/val/test
  expect_true(dir.exists(file.path(out, "images", "test")))
  expect_equal(sort(basename(list.files(file.path(out, "images", "train")))), c("img_001.jpg", "img_001_tile_1_2.jpg"))
  expect_equal(sort(basename(list.files(file.path(out, "images", "val")))), c("img_003.jpg", "img_003_tile_2_1.jpg"))
  expect_equal(basename(list.files(file.path(out, "images", "test"))), "img_004_tile_1_1.jpg")
  expect_equal(nrow(res2$files), 5L)

  # include_pattern filter
  res3 <- yolo_dataset_originals(
    src,
    output_dir = out,
    include_pattern = "^img_001\\.jpg$",
    overwrite = TRUE,
    verbose = FALSE
  )
  expect_equal(basename(res3$files$dest_img), "img_001.jpg")
})

test_that("yolo_dataset_originals enforces safety checks", {
  src <- tempfile("yolo_orig_safe_")
  on.exit(unlink(src, recursive = TRUE), add = TRUE)
  dir.create(file.path(src, "images", "train"), recursive = TRUE)
  dir.create(file.path(src, "labels", "train"), recursive = TRUE)
  writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), file.path(src, "images", "train", "img_1_aug1_noise.jpg"))
  writeLines("0 0.5 0.5 0.2 0.2", file.path(src, "labels", "train", "img_1_aug1_noise.txt"))

  expect_error(yolo_dataset_originals(src, output_dir = src, verbose = FALSE), "different from the source")
  expect_error(yolo_dataset_originals(src, output_dir = src, overwrite = TRUE, verbose = FALSE), "different from the source")
  expect_error(yolo_dataset_originals(src, output_dir = tempfile("yolo_orig_empty_"), verbose = FALSE), "No original images remained")
  expect_error(yolo_dataset_originals(tempfile("nonexistent_"), verbose = FALSE), "not found")
})

test_that("yolo_dataset_originals supports classification layout", {
  src <- tempfile("yolo_cls_src_")
  out <- tempfile("yolo_cls_out_")
  on.exit({
    unlink(src, recursive = TRUE)
    unlink(out, recursive = TRUE)
  }, add = TRUE)

  for (sp in c("train", "val")) {
    for (cls in c("healthy", "diseased")) {
      dir.create(file.path(src, sp, cls), recursive = TRUE)
      writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), file.path(src, sp, cls, "sample1.jpg"))
      writeBin(as.raw(c(0xFF, 0xD8, 0xFF, 0xD9)), file.path(src, sp, cls, "sample1_aug1_blur.jpg"))
    }
  }

  res <- yolo_dataset_originals(src, output_dir = out, verbose = FALSE)
  expect_equal(res$task, "classify")
  expect_null(res$yaml_file)
  expect_equal(nrow(res$files), 4L)
  expect_equal(basename(list.files(file.path(out, "train", "healthy"))), "sample1.jpg")
  expect_equal(basename(list.files(file.path(out, "val", "diseased"))), "sample1.jpg")
})
