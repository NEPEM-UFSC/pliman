# YOLO dataset utilities on small synthetic datasets (see helper-yolo.R).
# No model is needed: everything runs on files in tempdir().

lbl_lines <- function(dir, split, stem) {
  readLines(file.path(dir, "labels", split, paste0(stem, ".txt")), warn = FALSE)
}
parse_det <- function(lines) {
  v <- do.call(rbind, lapply(strsplit(lines, "\\s+"), as.numeric))
  data.frame(cls = v[, 1], xc = v[, 2], yc = v[, 3], w = v[, 4], h = v[, 5])
}
add_leak <- function(d) {
  # copy a training image (and its label) into val: a train/val leak
  file.copy(file.path(d, "images", "train", "train_01.png"),
            file.path(d, "images", "val", "val_99.png"))
  file.copy(file.path(d, "labels", "train", "train_01.txt"),
            file.path(d, "labels", "val", "val_99.txt"))
  invisible(d)
}

test_that("yolo_dataset_stats counts objects and images per class", {
  d  <- make_yolo_dataset()
  bx <- attr(d, "boxes")
  st <- yolo_dataset_stats(d, verbose = FALSE)
  expect_s3_class(st, "data.frame")
  expect_equal(st$class, c("red", "blue"))
  expect_equal(st$objects, c(sum(bx$cls == 0), sum(bx$cls == 1)))
  expect_equal(st$objects_train + st$objects_val, st$objects)
  expect_equal(attr(st, "n_images"), 11L)
  expect_equal(attr(st, "n_background"), 0L)
  expect_equal(attr(st, "n_bad_lines"), 0L)
})

test_that("yolo_dataset_describe summarises the dataset", {
  d  <- make_yolo_dataset()
  de <- yolo_dataset_describe(d, verbose = FALSE)
  expect_s3_class(de, "yolo_dataset_desc")
  expect_equal(de$total_images, 11L)
  expect_equal(de$total_objects, nrow(attr(d, "boxes")))
  expect_equal(de$n_boxes, nrow(attr(d, "boxes")))
  expect_equal(de$n_polygons, 0L)
  expect_equal(de$classes, c("red", "blue"))
})

test_that("yolo_dataset_audit passes a clean dataset and flags a train/val leak", {
  d  <- make_yolo_dataset()
  au <- yolo_dataset_audit(d, min_images = 1, verbose = FALSE)
  expect_s3_class(au, "yolo_dataset_audit")
  expect_true(au$is_healthy)
  expect_equal(au$n_objects, nrow(attr(d, "boxes")))

  au2 <- yolo_dataset_audit(add_leak(d), min_images = 1, verbose = FALSE)
  expect_false(au2$is_healthy)
  expect_true("data_leakage" %in% au2$details$type)
})

test_that("yolo_dataset_dedup reports leaks only when they exist", {
  d  <- make_yolo_dataset()
  dd <- yolo_dataset_dedup(d, verbose = FALSE)
  expect_equal(nrow(dd$leaks), 0L)
  expect_length(dd$hashes, 11L)
  dd2 <- yolo_dataset_dedup(add_leak(d), verbose = FALSE)
  expect_gte(nrow(dd2$leaks), 1L)
  # action = "report" never touches the files
  expect_true(file.exists(file.path(d, "images", "val", "val_99.png")))
})

test_that("yolo_dataset_split keeps every image with its label and leaves the source intact", {
  d   <- make_yolo_dataset()
  src <- list.files(d, recursive = TRUE)
  out <- file.path(tempdir(), "yolo_split_test")
  unlink(out, recursive = TRUE)
  yolo_dataset_split(d, out_dir = out, verbose = FALSE)
  img <- list.files(file.path(out, "images"), recursive = TRUE)
  lab <- list.files(file.path(out, "labels"), recursive = TRUE)
  expect_length(img, 11L)
  expect_setequal(tools::file_path_sans_ext(img), tools::file_path_sans_ext(lab))
  n <- table(dirname(img))
  # stratified 70/20/10 split of 11 images: every split is used, train is largest
  expect_setequal(names(n), c("train", "val", "test"))
  expect_true(all(n >= 1L))
  expect_equal(names(which.max(n)), "train")
  expect_true(file.exists(file.path(out, "data.yaml")))
  expect_identical(list.files(d, recursive = TRUE), src)
})

test_that("yolo_dataset_filter keeps only the requested classes", {
  d   <- make_yolo_dataset()
  out <- file.path(tempdir(), "yolo_filter_test")
  unlink(out, recursive = TRUE)
  yolo_dataset_filter(d, keep_classes = "blue", out_dir = out, verbose = FALSE)
  lab <- read_labels(out)
  expect_true(all(lab$cls == 0L))                 # "blue" re-indexed to 0
  expect_equal(nrow(lab), sum(attr(d, "boxes")$cls == 1))
  y <- readLines(file.path(out, "data.yaml"))
  expect_true(any(grepl("0: blue", y)))
  expect_false(any(grepl("red", y)))
})

test_that("yolo_dataset_seg_to_det converts polygons to their bounding boxes", {
  ds  <- make_yolo_dataset(seg = TRUE, seed = 2)
  out <- file.path(tempdir(), "yolo_s2d_test")
  unlink(out, recursive = TRUE)
  yolo_dataset_seg_to_det(ds, out_dir = out, verbose = FALSE)
  lab <- read_labels(out)
  expect_true(all(lab$n_values == 4L))
  bx  <- attr(ds, "boxes")
  for (stem in c("train_01", "val_02")) {
    got <- parse_det(lbl_lines(out, sub("_.*", "", stem), stem))
    exp <- bx[bx$stem == stem, c("cls", "xc", "yc", "w", "h")]
    expect_equal(unname(as.matrix(got)), unname(as.matrix(exp)), tolerance = 1e-5)
  }
})

test_that("yolo_dataset_flip_h mirrors the x coordinate and can be undone", {
  d <- make_yolo_dataset(seed = 3)
  before <- list.files(d, recursive = TRUE)
  yolo_dataset_flip_h(d, n = 2, verbose = FALSE, progress = FALSE)
  aug <- list.files(file.path(d, "labels", "train"), pattern = "_fliph\\.txt$")
  expect_length(aug, 2L)
  expect_true(all(file.exists(file.path(d, "images", "train",
                                        sub("\\.txt$", ".png", aug)))))
  for (a in aug) {
    orig <- parse_det(lbl_lines(d, "train", sub("_aug1_fliph\\.txt$", "", a)))
    flip <- parse_det(lbl_lines(d, "train", sub("\\.txt$", "", a)))
    expect_equal(flip$xc, 1 - orig$xc, tolerance = 1e-5)
    expect_equal(flip[, c("cls", "yc", "w", "h")], orig[, c("cls", "yc", "w", "h")],
                 tolerance = 1e-5)
  }
  yolo_dataset_flip_h_undo(d, verbose = FALSE)
  expect_setequal(setdiff(list.files(d, recursive = TRUE), before), character(0))
  expect_length(list.files(file.path(d, "images", "train")), 8L)
})

test_that("yolo_dataset_scramble adds background images with empty labels and can be undone", {
  d <- make_yolo_dataset(seed = 4)
  yolo_dataset_scramble(d, n = 3, verbose = FALSE)
  sc <- list.files(file.path(d, "labels"), pattern = "^scramble_.*\\.txt$",
                   recursive = TRUE, full.names = TRUE)
  expect_length(sc, 3L)
  expect_true(all(vapply(sc, function(f) length(readLines(f, warn = FALSE)), 1L) == 0L))
  yolo_dataset_scramble_undo(d, verbose = FALSE)
  expect_length(list.files(file.path(d, "images"), recursive = TRUE), 11L)
  expect_length(list.files(file.path(d, "labels"), pattern = "^scramble_",
                           recursive = TRUE), 0L)
})

test_that("yolo_dataset_tiling writes valid tile labels and can be undone", {
  d <- make_yolo_dataset(W = 320L, H = 240L)
  yolo_dataset_tiling(d, tile_size = 160L, overlap = 0, verbose = FALSE, progress = FALSE)
  tiles <- list.files(file.path(d, "images"), pattern = "_tile_", recursive = TRUE)
  expect_length(tiles, 11L * 4L)              # 320 x 240 -> 2 x 2 tiles of 160
  tl <- list.files(file.path(d, "labels"), pattern = "_tile_.*\\.txt$",
                   recursive = TRUE, full.names = TRUE)
  vals <- unlist(lapply(tl, function(f) {
    l <- readLines(f, warn = FALSE)
    if (!length(l)) return(NULL)
    as.numeric(unlist(lapply(strsplit(l, "\\s+"), `[`, -1)))
  }))
  expect_gt(length(vals), 0L)
  expect_true(all(vals >= 0 & vals <= 1))
  yolo_dataset_tiling_undo(d, verbose = FALSE)
  expect_length(list.files(file.path(d, "images"), recursive = TRUE), 11L)
})

test_that("yolo_dataset_merge combines datasets", {
  a <- make_yolo_dataset(seed = 5)
  b <- make_yolo_dataset(seed = 6)
  out <- file.path(tempdir(), "yolo_merge_test")
  unlink(out, recursive = TRUE)
  yolo_dataset_merge(c(a, b), out_dir = out, verbose = FALSE)
  img <- list.files(file.path(out, "images"), recursive = TRUE)
  expect_equal(as.integer(table(dirname(img))[c("train", "val")]), c(16L, 6L))
  expect_equal(nrow(read_labels(out)),
               nrow(attr(a, "boxes")) + nrow(attr(b, "boxes")))
})

test_that("yolo_dataset_zip and yolo_dataset_unzip round-trip the files", {
  d   <- make_yolo_dataset(seed = 8)
  zf  <- tempfile(fileext = ".zip")
  ex  <- tempfile("unz_")
  yolo_dataset_zip(d, dest_file = zf, verbose = FALSE)
  expect_true(file.exists(zf))
  yolo_dataset_unzip(zf, exdir = ex, verbose = FALSE)
  rel <- list.files(file.path(d, "labels"), recursive = TRUE)
  rel_ex <- list.files(ex, pattern = "\\.txt$", recursive = TRUE)
  expect_length(rel_ex, length(rel))
  f1 <- file.path(d, "labels", "train", "train_01.txt")
  f2 <- list.files(ex, pattern = "^train_01\\.txt$", recursive = TRUE, full.names = TRUE)
  expect_identical(readLines(f2[1]), readLines(f1))
})

test_that("yolo_dataset_resize (stretch) resizes images and keeps normalized labels", {
  d    <- make_yolo_dataset(seed = 7)
  labs <- lbl_lines(d, "train", "train_01")
  yolo_dataset_resize(d, size = 64, mode = "stretch", verbose = FALSE, progress = FALSE)
  im <- image_import(file.path(d, "images", "train", "train_01.png"))
  expect_equal(dim(im)[1:2], c(64L, 64L))
  expect_identical(lbl_lines(d, "train", "train_01"), labs)
})

test_that("yolo_dataset_rename with dry_run plans names without touching files", {
  d   <- make_yolo_dataset(seed = 9)
  dir <- file.path(d, "images", "train")
  before <- list.files(dir)
  rn <- yolo_dataset_rename(dir, prefix = "x_", uuid = FALSE, dry_run = TRUE,
                            verbose = FALSE)
  expect_equal(nrow(rn), 8L)
  expect_true(all(rn$status == "dry_run"))
  expect_equal(anyDuplicated(rn$new_name), 0L)
  expect_true(all(startsWith(rn$new_name, "x_")))
  expect_identical(list.files(dir), before)
})

test_that("yolo_dataset_image returns the requested number of images", {
  d  <- make_yolo_dataset(seed = 10)
  yi <- yolo_dataset_image(d, n = 2, split = "train", seed = 1, verbose = FALSE)
  expect_length(yi, 2L)
})
