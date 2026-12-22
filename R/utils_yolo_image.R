#' Get images (and their annotations) from a YOLO dataset
#'
#' @description
#' Returns images of a YOLO dataset as `image` objects, with their annotations
#' (boxes, polygons for segmentation datasets and keypoints for pose datasets)
#' converted to pixel coordinates and attached as attributes. Images are chosen at
#' random, by index or by name, with the same rules as [yolo_dataset_preview()], so the
#' index shown in the preview titles can be used here and in [yolo_dataset_review()].
#'
#' `yolo_train_img()`, `yolo_val_img()` and `yolo_test_img()` are shortcuts for
#' `yolo_dataset_image()` with `split` fixed to `"train"`, `"val"` or `"test"`. They keep
#' their former defaults: the first `n` images (`random = FALSE`) of a dataset in the
#' working directory (`data = "."`).
#'
#' @details
#' The split folder is found as in [yolo_dataset_preview()]: the paths declared in
#' `data.yaml`, the Ultralytics/Roboflow layout (`<split>/images`, `<split>/labels`) or
#' the **pliman** layout (`images/<split>`, `labels/<split>`). Datasets without label
#' folders and classification datasets (`<split>/<class>/`) are also read; their images
#' have no annotations (and, for classification, the class is the name of the folder
#' that holds the image, stored in the `class` attribute).
#'
#' @param dir Character path to the dataset root, a `data.yaml` file, or a `yolo_dataset`
#'   object (default `"yolo_dataset"`). Supported alias: `data`.
#' @param which Optional integer index (as in [yolo_dataset_preview()]) or file name /
#'   stem of the image(s). Supported aliases: `images`, `image`. If `NULL` (default),
#'   `n` images are taken.
#' @param split Split to take the images from: `"train"` (default), `"val"` or `"test"`.
#' @param n Number of images when `which` is `NULL` (default `1`). Use `NULL` or `Inf`
#'   for all the images of the split.
#' @param random Logical. If `TRUE` (default when `which` is `NULL`), samples the images
#'   at random, without replacement; otherwise takes the first `n` images in the order
#'   of [yolo_dataset_preview()].
#' @param seed Optional integer seed for a reproducible sample.
#' @param only_original,only_augmented,only_tiles,pattern Filters of the candidate
#'   images, as in [yolo_dataset_preview()] (e.g. `only_original = TRUE` leaves out
#'   augmented, synthetic background and scrambled images; `pattern` is a regular
#'   expression matched against the file names).
#' @param resize Numeric percentage to resize the images (passed to [image_import()]),
#'   or `FALSE` (default) to keep their size. Annotations are converted to the pixels of
#'   the resized image.
#' @param plot Logical. If `TRUE`, plots the image(s) with their annotations (default
#'   `FALSE`).
#' @param nrow,ncol Number of rows and columns of the panel layout when more than one
#'   image is plotted. By default, a near-square layout.
#' @param simplify Logical. If `TRUE` (default), a single image is returned as an
#'   `image` object; if `FALSE`, the result is always a named list.
#' @param verbose Logical. Show the files chosen (default `TRUE` for
#'   `yolo_dataset_image()`).
#' @param data Path to a YOLO dataset root directory, a `data.yaml` file, or a
#'   `yolo_dataset` object, in `yolo_train_img()`, `yolo_val_img()` and
#'   `yolo_test_img()`. Defaults to `"."`.
#' @param ... Aliases (`data` for `dir`; `images` or `image` for `which`). Other
#'   arguments are passed to [image_import()].
#'
#' @return With one image (and `simplify = TRUE`), an `image` object with the
#'   attributes:
#'   \item{file, label_file}{Paths of the image and of its YOLO label file (`NA` if
#'     there is none).}
#'   \item{annotations}{`data.frame` with one row per object: `id`, `class_id`, `class`,
#'     `xmin`, `ymin`, `xmax`, `ymax`, `cx`, `cy` (pixels; `x` along the width, `y` from
#'     the top).}
#'   \item{contours}{For segmentation datasets, a list with one polygon (two-column
#'     matrix, pixels) per object; `NULL` otherwise.}
#'   \item{keypoints}{For pose datasets, a list with one matrix (`x`, `y`, `visibility`)
#'     per object; `NULL` otherwise.}
#'   \item{class}{For classification datasets, the class (folder name) of the image.}
#'   Otherwise, a named list of such objects.
#' @seealso [yolo_dataset_preview()], [yolo_dataset_review()], [image_import()].
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' # one random image of the training split, with its annotations
#' img <- yolo_dataset_image("my_dataset", seed = 1, plot = TRUE)
#' attr(img, "annotations")
#'
#' # image 12 of the validation split, and three original images
#' img12 <- yolo_dataset_image("my_dataset", which = 12, split = "val")
#' imgs <- yolo_dataset_image("my_dataset", n = 3, only_original = TRUE)
#'
#' # the first training image, four random validation images, all test images
#' img <- yolo_train_img("my_dataset")
#' val_imgs <- yolo_val_img("my_dataset", n = 4, random = TRUE, plot = TRUE)
#' test_imgs <- yolo_test_img("my_dataset", n = Inf)
yolo_dataset_image <- function(dir = "yolo_dataset",
                               which = NULL,
                               split = c("train", "val", "test"),
                               n = 1L,
                               random = is.null(which),
                               seed = NULL,
                               only_original = NULL,
                               only_augmented = NULL,
                               only_tiles = FALSE,
                               pattern = NULL,
                               resize = FALSE,
                               plot = FALSE,
                               nrow = NULL,
                               ncol = NULL,
                               simplify = TRUE,
                               verbose = TRUE,
                               ...) {
  .fix_path_args()
  dots <- list(...)
  if (missing(dir) && !is.null(dots$data)) dir <- dots$data
  if (is.null(which) && !is.null(dots$images)) which <- dots$images
  if (is.null(which) && !is.null(dots$image)) which <- dots$image
  if (missing(random) && !is.null(which)) random <- FALSE
  import_args <- dots[setdiff(names(dots), c("data", "images", "image"))]
  split <- match.arg(split)
  if (is.null(n) || (is.numeric(n) && length(n) == 1L && is.infinite(n))) {
    n <- .Machine$integer.max
  } else if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1) {
    cli::cli_abort("{.arg n} must be a positive integer, {.code Inf}, or {.code NULL}.")
  }

  # Root of the dataset
  root <- dir
  if (is.list(root)) {
    root <- if (!is.null(root$dir)) root$dir[1] else if (!is.null(root$yaml_file)) dirname(root$yaml_file[1]) else root[[1]]
  }
  root <- root[1]
  if (is.character(root) && grepl("\\.ya?ml$", root, ignore.case = TRUE) && file.exists(root)) {
    root <- dirname(root)
    if (is.character(dir)) dir <- root
  }
  root <- normalizePath(root, winslash = "/", mustWork = FALSE)

  # Same selection as yolo_dataset_preview() (without plotting); datasets that the
  # preview cannot read (no label folders, classification layout) are listed directly
  files <- tryCatch(
    unlist(yolo_dataset_preview(dir = dir, split = split, n = n, which = which, random = random,
                                seed = seed, only_original = only_original,
                                only_augmented = only_augmented, only_tiles = only_tiles,
                                pattern = pattern, title = FALSE, .select_only = TRUE),
           use.names = FALSE),
    error = function(e) {
      f <- .yolo_split_images(root, split, which = which, n = n, random = random,
                              seed = seed, pattern = pattern)
      if (is.null(f)) {
        cli::cli_abort(c("Could not read the {.val {split}} split of {.path {root}}.",
                         "i" = conditionMessage(e)), call = NULL)
      }
      f
    }
  )
  if (!length(files)) cli::cli_abort("No image selected in {.path {root}}.")
  if (length(files) < n && n != .Machine$integer.max && is.null(which)) {
    cli::cli_alert_warning("Requested {n} image{?s} from {.val {split}}, but only {length(files)} {?is/are} available.")
  }

  task <- tryCatch(.yolo_detect_task(root), error = function(e) "detect")
  classes <- tryCatch(.yolo_get_classes(root), error = function(e) character())

  out <- lapply(files, function(f) {
    img <- do.call(image_import, c(list(img = f, resize = resize, plot = FALSE), import_args))
    lbl <- .yolo_label_of_image(f)
    has_lbl <- !identical(lbl, f) && file.exists(lbl)
    ann <- .yolo_read_label_px(if (has_lbl) lbl else "", dim(img)[1], dim(img)[2], task, classes)
    attr(img, "file") <- normalizePath(f, winslash = "/", mustWork = FALSE)
    attr(img, "label_file") <- if (has_lbl) normalizePath(lbl, winslash = "/", mustWork = FALSE) else NA_character_
    attr(img, "annotations") <- ann$boxes
    attr(img, "contours") <- ann$contours
    attr(img, "keypoints") <- ann$keypoints
    if (identical(task, "classify")) attr(img, "class") <- basename(dirname(f))
    if (isTRUE(verbose)) {
      cli::cli_alert_info("{.file {basename(f)}}: {dim(img)[1]} x {dim(img)[2]} px, {nrow(ann$boxes)} object{?s}{if (!has_lbl) ' (no label file)' else ''}.")
    }
    img
  })
  names(out) <- basename(files)

  if (isTRUE(plot)) {
    if (length(out) > 1L) {
      if (is.null(nrow) && is.null(ncol)) ncol <- ceiling(sqrt(length(out)))
      if (is.null(nrow)) nrow <- ceiling(length(out) / ncol)
      if (is.null(ncol)) ncol <- ceiling(length(out) / nrow)
      op <- graphics::par(mfrow = c(nrow, ncol), mar = c(0.5, 0.5, 1.5, 0.5))
      on.exit(graphics::par(op), add = TRUE)
    }
    for (k in seq_along(out)) {
      .yolo_plot_image_ann(out[[k]])
      if (length(out) > 1L) graphics::title(main = names(out)[k], cex.main = 0.8, font.main = 1)
    }
  }
  if (length(out) == 1L && isTRUE(simplify)) out[[1]] else out
}

#' @rdname yolo_dataset_image
#' @export
yolo_train_img <- function(data = ".",
                           n = 1L,
                           random = FALSE,
                           pattern = NULL,
                           resize = FALSE,
                           plot = FALSE,
                           nrow = NULL,
                           ncol = NULL,
                           simplify = TRUE,
                           seed = NULL,
                           ...) {
  .fix_path_args()
  yolo_dataset_image(dir = data, split = "train", n = n, random = random, pattern = pattern,
                     resize = resize, plot = plot, nrow = nrow, ncol = ncol,
                     simplify = simplify, seed = seed, verbose = FALSE, ...)
}

#' @rdname yolo_dataset_image
#' @export
yolo_val_img <- function(data = ".",
                         n = 1L,
                         random = FALSE,
                         pattern = NULL,
                         resize = FALSE,
                         plot = FALSE,
                         nrow = NULL,
                         ncol = NULL,
                         simplify = TRUE,
                         seed = NULL,
                         ...) {
  .fix_path_args()
  yolo_dataset_image(dir = data, split = "val", n = n, random = random, pattern = pattern,
                     resize = resize, plot = plot, nrow = nrow, ncol = ncol,
                     simplify = simplify, seed = seed, verbose = FALSE, ...)
}

#' @rdname yolo_dataset_image
#' @export
yolo_test_img <- function(data = ".",
                          n = 1L,
                          random = FALSE,
                          pattern = NULL,
                          resize = FALSE,
                          plot = FALSE,
                          nrow = NULL,
                          ncol = NULL,
                          simplify = TRUE,
                          seed = NULL,
                          ...) {
  .fix_path_args()
  yolo_dataset_image(dir = data, split = "test", n = n, random = random, pattern = pattern,
                     resize = resize, plot = plot, nrow = nrow, ncol = ncol,
                     simplify = simplify, seed = seed, verbose = FALSE, ...)
}

# Lists the images of a split directly (fallback of yolo_dataset_image() for datasets
# that yolo_dataset_preview() cannot read). Returns NULL if the split is not found.
.yolo_split_images <- function(root, split, which = NULL, n = 1L, random = FALSE,
                               seed = NULL, pattern = NULL) {
  split_dir <- .yolo_resolve_split_img_dir(root, split)
  if (is.null(split_dir) || !dir.exists(split_dir)) return(NULL)
  files <- sort(list.files(split_dir, pattern = "\\.(jpg|jpeg|png|bmp|webp|tif|tiff)$",
                           full.names = TRUE, recursive = TRUE, ignore.case = TRUE))
  if (!is.null(pattern)) files <- files[grepl(pattern, basename(files))]
  if (!length(files)) return(NULL)
  if (!is.null(which)) {
    if (is.numeric(which)) {
      files <- files[which[which >= 1 & which <= length(files)]]
    } else {
      stems <- tolower(tools::file_path_sans_ext(basename(files)))
      keep <- stems %in% tolower(tools::file_path_sans_ext(basename(which))) |
        tolower(basename(files)) %in% tolower(basename(which))
      files <- files[keep]
    }
    return(files)
  }
  n_take <- min(as.numeric(n), length(files))
  if (isTRUE(random)) {
    if (!is.null(seed)) set.seed(seed)
    files[sample.int(length(files), n_take)]
  } else {
    files[seq_len(n_take)]
  }
}

# Label file of a YOLO image: the last "images" folder becomes "labels", extension .txt
.yolo_label_of_image <- function(f) {
  f <- normalizePath(f, winslash = "/", mustWork = FALSE)
  lbl <- sub("(.*)/images/", "\\1/labels/", f)
  paste0(tools::file_path_sans_ext(lbl), ".txt")
}

# Reads a YOLO label file and converts it to pixels (W = width, H = height).
.yolo_read_label_px <- function(lbl, W, H, task = "detect", classes = character()) {
  empty <- data.frame(id = integer(0), class_id = integer(0), class = character(0),
                      xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0),
                      cx = numeric(0), cy = numeric(0), stringsAsFactors = FALSE)
  out <- list(boxes = empty, contours = NULL, keypoints = NULL)
  if (!file.exists(lbl)) return(out)
  lines <- trimws(readLines(lbl, warn = FALSE))
  lines <- lines[nzchar(lines)]
  if (!length(lines)) return(out)
  vals <- lapply(strsplit(lines, "\\s+"), function(v) suppressWarnings(as.numeric(v)))
  vals <- vals[vapply(vals, function(v) length(v) >= 5 && !anyNA(v), logical(1))]
  if (!length(vals)) return(out)
  conts <- vector("list", length(vals))
  kpts <- vector("list", length(vals))
  rows <- lapply(seq_along(vals), function(i) {
    v <- vals[[i]]
    cid <- as.integer(v[1])
    seg <- identical(task, "segment") || (!identical(task, "pose") && length(v) > 5 && (length(v) - 1) %% 2 == 0 && length(v) >= 7)
    if (seg) {
      xy <- matrix(v[-1], ncol = 2, byrow = TRUE)
      xy[, 1] <- xy[, 1] * W; xy[, 2] <- xy[, 2] * H
      colnames(xy) <- c("x", "y")
      conts[[i]] <<- xy
      x0 <- min(xy[, 1]); x1 <- max(xy[, 1]); y0 <- min(xy[, 2]); y1 <- max(xy[, 2])
    } else {
      cx <- v[2] * W; cy <- v[3] * H; w <- v[4] * W; h <- v[5] * H
      x0 <- cx - w / 2; x1 <- cx + w / 2; y0 <- cy - h / 2; y1 <- cy + h / 2
      if (identical(task, "pose") && length(v) > 5) {
        k <- v[-(1:5)]
        nd <- if (length(k) %% 3 == 0) 3 else 2
        km <- matrix(k, ncol = nd, byrow = TRUE)
        km[, 1] <- km[, 1] * W; km[, 2] <- km[, 2] * H
        colnames(km) <- c("x", "y", "visibility")[seq_len(nd)]
        kpts[[i]] <<- km
      }
    }
    data.frame(id = i, class_id = cid,
               class = if (cid + 1L <= length(classes)) classes[cid + 1L] else as.character(cid),
               xmin = x0, ymin = y0, xmax = x1, ymax = y1,
               cx = (x0 + x1) / 2, cy = (y0 + y1) / 2, stringsAsFactors = FALSE)
  })
  out$boxes <- do.call(rbind, rows)
  if (any(!vapply(conts, is.null, logical(1)))) out$contours <- conts
  if (any(!vapply(kpts, is.null, logical(1)))) out$keypoints <- kpts
  out
}

.yolo_plot_image_ann <- function(img) {
  plot(img)
  b <- attr(img, "annotations")
  if (is.null(b) || !nrow(b)) return(invisible(NULL))
  pal <- c("#00FF66", "#00F0FF", "#FF0055", "#FFD700", "#9D00FF", "#FF8800", "#00B4D8", "#E63946")
  col <- pal[(b$class_id %% length(pal)) + 1L]
  conts <- attr(img, "contours")
  if (!is.null(conts)) {
    for (i in seq_along(conts)) {
      if (!is.null(conts[[i]])) {
        graphics::polygon(conts[[i]][, 1], conts[[i]][, 2], border = col[i],
                          col = grDevices::adjustcolor(col[i], alpha.f = 0.3), lwd = 1.5)
      }
    }
  }
  graphics::rect(b$xmin, b$ymin, b$xmax, b$ymax, border = col, lwd = 1.5)
  kp <- attr(img, "keypoints")
  if (!is.null(kp)) {
    for (i in seq_along(kp)) {
      if (!is.null(kp[[i]])) graphics::points(kp[[i]][, 1], kp[[i]][, 2], pch = 19, col = col[i], cex = 0.8)
    }
  }
  invisible(NULL)
}
