# Builds a small synthetic YOLO dataset in a temporary folder.
#
# Each image is W x H with a dark background and 1-3 bright rectangles.
# Class 0 ("red") rectangles are red and class 1 ("blue") rectangles are blue,
# so labels can be checked against the pixels. With `seg = TRUE` the labels
# are written as 4-vertex polygons instead of boxes.
make_yolo_dataset <- function(dir = tempfile("yolo_ds_"),
                              n_train = 8L, n_val = 3L,
                              W = 160L, H = 120L,
                              seg = FALSE, seed = 1L) {
  set.seed(seed)
  classes <- c("red", "blue")
  for (sp in c("train", "val")) {
    dir.create(file.path(dir, "images", sp), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(dir, "labels", sp), recursive = TRUE, showWarnings = FALSE)
  }
  boxes_all <- list()
  make_one <- function(sp, i) {
    # Random smooth gradient background, so that images do not look like
    # near-duplicates to the perceptual hash used by audit/dedup.
    gx <- matrix(seq(0, 1, length.out = W), W, H)
    gy <- matrix(seq(0, 1, length.out = H), W, H, byrow = TRUE)
    arr <- array(0, dim = c(W, H, 3))   # width x height x channel
    for (ch in 1:3) {
      a <- stats::runif(3, -1, 1)
      arr[, , ch] <- pmin(pmax(0.35 + 0.25 * (a[1] * gx + a[2] * gy + a[3] * gx * gy), 0), 1)
    }
    nb <- sample(1:3, 1)
    lines <- character(0)
    bx <- NULL
    for (k in seq_len(nb)) {
      cls <- sample(0:1, 1)
      bw <- sample(20:40, 1); bh <- sample(20:40, 1)
      x1 <- sample(1:(W - bw), 1); y1 <- sample(1:(H - bh), 1)
      x2 <- x1 + bw - 1L; y2 <- y1 + bh - 1L
      ch <- if (cls == 0) 1 else 3
      arr[x1:x2, y1:y2, ] <- 0.02
      arr[x1:x2, y1:y2, ch] <- 0.98
      # pixel-edge coordinates: the rectangle covers [x1 - 1, x2] x [y1 - 1, y2]
      xc <- (x1 - 1 + x2) / 2 / W; yc <- (y1 - 1 + y2) / 2 / H
      ww <- bw / W; hh <- bh / H
      lines <- c(lines, if (seg) {
        xs <- c(x1 - 1, x2, x2, x1 - 1) / W; ys <- c(y1 - 1, y1 - 1, y2, y2) / H
        paste(cls, paste(sprintf("%.6f %.6f", xs, ys), collapse = " "))
      } else {
        sprintf("%d %.6f %.6f %.6f %.6f", cls, xc, yc, ww, hh)
      })
      bx <- rbind(bx, data.frame(cls = cls, xc = xc, yc = yc, w = ww, h = hh))
    }
    stem <- sprintf("%s_%02d", sp, i)
    img <- as_image(arr)
    image_export(img, file.path(dir, "images", sp, paste0(stem, ".png")))
    writeLines(lines, file.path(dir, "labels", sp, paste0(stem, ".txt")))
    bx$stem <- stem; bx$split <- sp
    bx
  }
  for (i in seq_len(n_train)) boxes_all[[length(boxes_all) + 1]] <- make_one("train", i)
  for (i in seq_len(n_val))   boxes_all[[length(boxes_all) + 1]] <- make_one("val", i)
  writeLines(c(
    paste0("path: ", normalizePath(dir, winslash = "/")),
    "train: images/train", "val: images/val",
    if (seg) "task: segment" else "task: detect",
    "names:", "  0: red", "  1: blue"
  ), file.path(dir, "data.yaml"))
  attr(dir, "boxes") <- do.call(rbind, boxes_all)
  dir
}

read_labels <- function(dir, split = c("train", "val")) {
  f <- unlist(lapply(split, function(s)
    list.files(file.path(dir, "labels", s), pattern = "\\.txt$", full.names = TRUE)))
  out <- lapply(f, function(x) {
    l <- readLines(x, warn = FALSE)
    l <- l[nzchar(trimws(l))]
    if (!length(l)) return(NULL)
    v <- strsplit(l, "\\s+")
    data.frame(file = basename(x),
               cls = vapply(v, function(z) as.integer(z[1]), 1L),
               n_values = lengths(v) - 1L,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}
