# utils_yolo_proposals.R - model proposals of yolo_dataset_export() (YOLO models) and their
# outcome after the human review, per image: the data count_ppi() needs.

# Appends the proposals of one image to proposals.csv in the dataset root: one row per
# label line written by yolo_dataset_export() with a YOLO model, with the box (normalized
# cx, cy, w, h; for polygons, their bounding box) and the confidence of the detection.
.yolo_proposals_append <- function(dir, session, image, split, lines, conf, threshold) {
  f <- file.path(dir, "proposals.csv")
  n <- length(lines)
  if (length(conf) != n) conf <- rep(NA_real_, n)
  bx <- .yolo_lines_to_boxes(lines)
  row <- data.frame(session = rep(session, max(n, 1L)), image = image, split = split,
                    id = if (n) seq_len(n) else NA_integer_,
                    class_id = if (n) bx$class_id else NA_integer_,
                    cx = if (n) round(bx$cx, 6) else NA_real_, cy = if (n) round(bx$cy, 6) else NA_real_,
                    w = if (n) round(bx$w, 6) else NA_real_, h = if (n) round(bx$h, 6) else NA_real_,
                    conf = if (n) round(conf, 5) else NA_real_,
                    threshold = if (is.numeric(threshold) && length(threshold)) threshold[1] else NA_real_,
                    stringsAsFactors = FALSE)
  # an image with no proposal is kept as one row with id = NA (zero proposals, not unknown)
  utils::write.table(row, f, sep = ",", row.names = FALSE, col.names = !file.exists(f),
                     append = file.exists(f), qmethod = "double")
  invisible(TRUE)
}

# YOLO label lines (detection "c cx cy w h" or segmentation "c x1 y1 ...") -> boxes
.yolo_lines_to_boxes <- function(lines) {
  lines <- trimws(lines[nzchar(trimws(lines))])
  if (!length(lines)) return(data.frame(class_id = integer(0), cx = numeric(0), cy = numeric(0), w = numeric(0), h = numeric(0)))
  v <- lapply(strsplit(lines, "[[:space:]]+"), as.numeric)
  do.call(rbind, lapply(v, function(z) {
    if (length(z) == 5L) return(data.frame(class_id = as.integer(z[1]), cx = z[2], cy = z[3], w = z[4], h = z[5]))
    xs <- z[seq(2, length(z), 2)]; ys <- z[seq(3, length(z), 2)]
    data.frame(class_id = as.integer(z[1]), cx = (min(xs) + max(xs)) / 2, cy = (min(ys) + max(ys)) / 2,
               w = max(xs) - min(xs), h = max(ys) - min(ys))
  }))
}

# IoU matrix between two sets of normalized boxes (cx, cy, w, h)
.yolo_iou_cxcywh <- function(a, b) {
  if (!nrow(a) || !nrow(b)) return(matrix(0, nrow(a), nrow(b)))
  ax1 <- a$cx - a$w / 2; ax2 <- a$cx + a$w / 2; ay1 <- a$cy - a$h / 2; ay2 <- a$cy + a$h / 2
  bx1 <- b$cx - b$w / 2; bx2 <- b$cx + b$w / 2; by1 <- b$cy - b$h / 2; by2 <- b$cy + b$h / 2
  iw <- pmax(0, outer(ax2, bx2, pmin) - outer(ax1, bx1, pmax))
  ih <- pmax(0, outer(ay2, by2, pmin) - outer(ay1, by1, pmax))
  inter <- iw * ih
  inter / (outer(a$w * a$h, b$w * b$h, "+") - inter)
}

#' Model proposals of a dataset and what the review did with them
#'
#' @description
#' When [yolo_dataset_export()] labels images with a YOLO model, it writes the proposals
#' (every box it wrote, with the confidence of the detection) to `proposals.csv` in the
#' dataset folder. After some of the images are corrected with [yolo_dataset_review()],
#' `yolo_dataset_proposals()` compares, in each reviewed image, the proposals with the final
#' labels (one-to-one, greedy by confidence, at `iou_threshold`) and returns, per image, the
#' number of proposals, true positives, false positives (proposals removed or moved) and
#' missed objects (labels added). This is what [count_ppi()] needs to estimate the true
#' total of all images from a reviewed sample, and the confidences give an uncertainty score
#' per image for [count_ppi_sample()].
#'
#' @param dir Dataset folder created by [yolo_dataset_export()] with a YOLO model.
#' @param reviewed Images (file names, with or without extension) taken as reviewed. `NULL`
#'   (default) reads the log written by [yolo_dataset_review()] (`.review_log.txt`).
#' @param iou_threshold Minimum IoU for a proposal and a final label to be the same object
#'   (default `0.5`).
#' @param class Optional class ids (as in the labels) to keep. `NULL`: all classes.
#' @return An object of class `yolo_proposals`, a list with `images` (one row per image:
#'   `image`, `split`, `reviewed`, `proposed`, `tp`, `fp`, `fn`, `final`, `mean_conf` and
#'   `uncertainty`, the expected number of false positives \eqn{\sum_k (1 - c_k)} from the
#'   confidences \eqn{c_k}; `tp`, `fp`, `fn` are `NA` in images not reviewed) and `boxes`
#'   (one row per proposal, with its `status`: `"TP"`, `"FP"` or `"pending"`).
#' @seealso [count_ppi()], [yolo_dataset_export()], [yolo_dataset_review()]
#' @export
#' @examplesIf interactive()
#' ds <- yolo_dataset_export("photos/", model = "my_detector.onnx", class_names = "apple",
#'                           dir = "apples_ds", task = "detect")
#' # review a random sample of the images ...
#' yolo_dataset_review("apples_ds", image = c("img_003.jpg", "img_017.jpg"))
#' pr <- yolo_dataset_proposals("apples_ds")
#' count_ppi(pr)
yolo_dataset_proposals <- function(dir, reviewed = NULL, iou_threshold = 0.5, class = NULL) {
  .fix_path_args()
  f <- file.path(dir, "proposals.csv")
  if (!file.exists(f)) {
    cli::cli_abort(c("No {.file proposals.csv} in {.path {dir}}.",
                     "i" = "It is written by {.fn yolo_dataset_export} with a YOLO model."))
  }
  p <- utils::read.csv(f, stringsAsFactors = FALSE)
  # the last export of each image wins
  last <- stats::ave(seq_len(nrow(p)), p$image, FUN = function(i) as.numeric(p$session[i] == max(p$session[i])))
  p <- p[last == 1, , drop = FALSE]
  if (!is.null(class)) p <- p[is.na(p$id) | p$class_id %in% class, , drop = FALSE]
  if (is.null(reviewed)) reviewed <- .yolo_review_log_read(dir)
  rv_key <- tools::file_path_sans_ext(basename(as.character(reviewed)))
  imgs <- unique(p$image)
  lbl_of <- function(img, split) {
    cand <- c(file.path(dir, "labels", split, paste0(img, ".txt")),
              Sys.glob(file.path(dir, "labels", "*", paste0(img, ".txt"))))
    cand <- cand[file.exists(cand)]
    if (!length(cand)) return(.yolo_lines_to_boxes(character(0)))
    b <- .yolo_lines_to_boxes(readLines(cand[1], warn = FALSE))
    if (!is.null(class)) b <- b[b$class_id %in% class, , drop = FALSE]
    b
  }
  per_img <- vector("list", length(imgs))
  per_box <- vector("list", length(imgs))
  for (k in seq_along(imgs)) {
    q <- p[p$image == imgs[k] & !is.na(p$id), , drop = FALSE]
    q <- q[order(-q$conf), , drop = FALSE]
    is_rev <- imgs[k] %in% rv_key
    status <- rep("pending", nrow(q))
    tp <- fp <- fn <- n_final <- NA_integer_
    if (is_rev) {
      fin <- lbl_of(imgs[k], p$split[p$image == imgs[k]][1])
      iou <- .yolo_iou_cxcywh(q, fin)
      used <- rep(FALSE, nrow(fin))
      for (r in seq_len(nrow(q))) {
        if (!nrow(fin)) break
        v <- iou[r, ]
        v[used | fin$class_id != q$class_id[r]] <- 0
        j <- which.max(v)
        if (length(j) && v[j] >= iou_threshold) { used[j] <- TRUE; status[r] <- "TP" } else status[r] <- "FP"
      }
      if (!nrow(fin)) status[] <- "FP"
      tp <- sum(status == "TP"); fp <- sum(status == "FP"); fn <- sum(!used); n_final <- nrow(fin)
    }
    per_img[[k]] <- data.frame(image = imgs[k], split = p$split[p$image == imgs[k]][1], reviewed = is_rev,
                               proposed = nrow(q), tp = tp, fp = fp, fn = fn, final = n_final,
                               mean_conf = if (nrow(q)) mean(q$conf) else NA_real_,
                               uncertainty = sum(1 - q$conf, na.rm = TRUE), stringsAsFactors = FALSE)
    if (nrow(q)) per_box[[k]] <- cbind(q[, c("image", "id", "class_id", "cx", "cy", "w", "h", "conf")], status = status)
  }
  out <- list(images = do.call(rbind, per_img), boxes = do.call(rbind, per_box))
  if (!any(out$images$reviewed)) cli::cli_alert_info("No image of {.path {dir}} is marked as reviewed yet.")
  class(out) <- "yolo_proposals"
  out
}

#' @export
print.yolo_proposals <- function(x, ...) {
  im <- x$images
  r <- im[im$reviewed, , drop = FALSE]
  cli::cli_h2("Model proposals: {nrow(im)} image{?s}, {sum(im$proposed)} proposal{?s}; {nrow(r)} image{?s} reviewed")
  if (nrow(r)) {
    cli::cli_bullets(c(
      "v" = sprintf("True positives: %d", sum(r$tp)),
      "x" = sprintf("False positives: %d", sum(r$fp)),
      "!" = sprintf("Missed objects: %d", sum(r$fn)),
      "*" = sprintf("Precision %.3f, recall %.3f in the reviewed images",
                    sum(r$tp) / max(1, sum(r$tp + r$fp)), sum(r$tp) / max(1, sum(r$tp + r$fn)))
    ))
  }
  invisible(x)
}
