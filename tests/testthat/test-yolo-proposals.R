fake_photos <- function(n = 3, w = 120, h = 100) {
  d <- file.path(tempfile("ph_"))
  dir.create(d)
  for (i in seq_len(n)) {
    f <- file.path(d, sprintf("p%02d.jpg", i))
    grDevices::jpeg(f, width = w, height = h); graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new(); graphics::rect(0, 0, 1, 1, col = grDevices::gray(i / (n + 1)), border = NA)
    grDevices::dev.off()
  }
  d
}

test_that("yolo_dataset_export writes proposals.csv and the log with a YOLO model", {
  ph <- fake_photos(3)
  out <- tempfile("ds_")
  boxes <- list(
    data.frame(xmin = c(10, 50), ymin = c(10, 40), xmax = c(30, 80), ymax = c(30, 70), conf = c(0.9, 0.6), class_id = 0L),
    data.frame(xmin = 20, ymin = 20, xmax = 60, ymax = 50, conf = 0.95, class_id = 0L),
    data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0), conf = numeric(0), class_id = integer(0)))
  k <- 0L
  local_mocked_bindings(image_detect_dl = function(...) { k <<- k + 1L; boxes[[k]] })
  suppressMessages(yolo_dataset_export(ph, model = "fake_yolo.onnx", class_names = "obj", dir = out,
                                       task = "detect", move = FALSE, review = FALSE, verbose = FALSE,
                                       annotation_log = TRUE, train_ratio = 1, val_ratio = 0, test_ratio = 0))
  p <- read.csv(file.path(out, "proposals.csv"))
  expect_setequal(unique(p$image), c("p01", "p02", "p03"))
  expect_equal(sum(!is.na(p$id)), 3)
  expect_equal(sort(p$conf[!is.na(p$conf)]), c(0.6, 0.9, 0.95))
  # the boxes in proposals.csv are those of the label files
  l1 <- read.table(list.files(file.path(out, "labels"), "p01.txt", recursive = TRUE, full.names = TRUE))
  expect_equal(sort(p$cx[p$image == "p01"]), sort(round(l1$V2, 5)), tolerance = 1e-5)
  lg <- read.csv(file.path(out, "annotation_log.csv"))
  expect_equal(lg$proposed[match(c("p01", "p02", "p03"), lg$image)], c(2, 1, 0))
})

test_that("yolo_dataset_proposals scores reviewed images against the final labels", {
  d <- tempfile("ds_")
  dir.create(file.path(d, "labels", "train"), recursive = TRUE)
  ss <- "2026-12-18 10:00:00"
  pliman:::.yolo_proposals_append(d, ss, "a", "train",
                                  c("0 0.2 0.2 0.1 0.1", "0 0.5 0.5 0.1 0.1", "0 0.8 0.8 0.1 0.1"), c(0.9, 0.8, 0.4), 0.25)
  pliman:::.yolo_proposals_append(d, ss, "b", "train", "0 0.3 0.3 0.1 0.1", 0.7, 0.25)
  pliman:::.yolo_proposals_append(d, ss, "c", "train", character(0), numeric(0), 0.25)
  # review of a: the 3rd proposal removed, one object added, the 1st slightly moved
  writeLines(c("0 0.205 0.2 0.1 0.1", "0 0.5 0.5 0.1 0.1", "0 0.1 0.9 0.05 0.05"), file.path(d, "labels", "train", "a.txt"))
  writeLines("0 0.3 0.3 0.1 0.1", file.path(d, "labels", "train", "b.txt"))
  writeLines(character(0), file.path(d, "labels", "train", "c.txt"))
  writeLines(c("# yolo_dataset_review(): reviewed images", "images/train/a.jpg", "images/train/c.jpg"),
             file.path(d, ".review_log.txt"))
  pr <- yolo_dataset_proposals(d)
  im <- pr$images[match(c("a", "b", "c"), pr$images$image), ]
  expect_equal(im$reviewed, c(TRUE, FALSE, TRUE))
  expect_equal(im$proposed, c(3, 1, 0))
  expect_equal(im$tp, c(2, NA, 0))
  expect_equal(im$fp, c(1, NA, 0))
  expect_equal(im$fn, c(1, NA, 0))
  expect_equal(im$uncertainty[1], 0.1 + 0.2 + 0.6)
  expect_equal(pr$boxes$status[pr$boxes$image == "a" & pr$boxes$conf == 0.4], "FP")
  expect_invisible(suppressMessages(print(pr)))
  # a later export of the same image replaces the earlier proposals
  pliman:::.yolo_proposals_append(d, "2026-12-18 11:00:00", "b", "train", c("0 0.3 0.3 0.1 0.1", "0 0.6 0.6 0.1 0.1"), c(0.7, 0.3), 0.25)
  im2 <- yolo_dataset_proposals(d)$images
  expect_equal(im2$proposed[im2$image == "b"], 2)
  # count_ppi reads the dataset folder directly
  r <- count_ppi(d, method = "difference")
  expect_equal(r$estimate$N, 3)
  expect_equal(r$estimate$n, 2)
  expect_equal(r$estimate$reviewed_true, 3)
  # explicit reviewed images
  expect_equal(sum(yolo_dataset_proposals(d, reviewed = "b.jpg")$images$reviewed), 1)
})

test_that("yolo_dataset_proposals needs proposals.csv", {
  expect_error(yolo_dataset_proposals(tempdir()), "proposals.csv")
})

test_that("yolo_train_workflow starts from existing labels", {
  ph <- fake_photos(3, w = 200, h = 100)
  lb <- tempfile("lb_"); dir.create(lb)
  writeLines(c("0 0.25 0.5 0.1 0.2", "0 0.75 0.5 0.1 0.2"), file.path(lb, "p01.txt"))
  writeLines("0 0.5 0.5 0.2 0.4", file.path(lb, "p02.txt"))
  writeLines("0 0.4 0.4 0.1 0.1", file.path(lb, "p03.txt"))
  ds <- tempfile("wf_")
  seen <- NULL
  local_mocked_bindings(yolo_train = function(data, ...) { seen <<- data; structure(list(model_file = NA, data = data), class = "yolo_train") })
  wf <- suppressMessages(try(yolo_train_workflow(ph, sample_n = 3, labels = lb, class_names = "obj", augment = FALSE,
                                                  tiling = FALSE, crop_to_objects = FALSE, dataset_dir = ds,
                                                  epochs = 1, verbose = FALSE), silent = TRUE))
  expect_false(is.null(seen))
  got <- list.files(file.path(ds, "labels"), "\\.txt$", recursive = TRUE, full.names = TRUE)
  n <- vapply(got, function(f) length(readLines(f)), 0L)
  names(n) <- tools::file_path_sans_ext(basename(got))
  expect_equal(unname(n[c("p01", "p02", "p03")]), c(2, 1, 1))
  b <- read.table(got[basename(got) == "p02.txt"])
  expect_equal(unlist(b[1, 2:5]), c(0.5, 0.5, 0.2, 0.4), tolerance = 0.02, ignore_attr = TRUE)
  lb2 <- tempfile("lb_"); dir.create(lb2); file.copy(file.path(lb, "p01.txt"), lb2)
  expect_error(suppressMessages(yolo_train_workflow(ph, sample_n = 3, labels = lb2, augment = FALSE, tiling = FALSE,
                                                     dataset_dir = tempfile(), verbose = FALSE)), "No label file")
})
