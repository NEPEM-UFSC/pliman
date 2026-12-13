# ==============================================================================
# SAM 3 (Segment Anything with Concepts, Meta)
# pliman: Plant Image Analysis in R
#
# Text- and exemplar-prompted instance segmentation with SAM 3 through three ONNX
# graphs (vision encoder, text encoder, decoder with the geometry encoder inside), run
# by run_sam3_cpp(). The graphs are exported by inst/python/export_sam3_onnx.py and
# distributed from pliman_models_base_url() together with the SAM License, which
# governs the weights (pliman's own code stays under its license).
# ==============================================================================

# File names of the three graphs for a precision ("fp16" or "fp32").
.sam3_file_names <- function(precision = c("fp16", "fp32")) {
  precision <- match.arg(precision)
  suffix <- if (identical(precision, "fp16")) "_fp16" else ""
  c(
    vision = paste0("sam3_vision_encoder", suffix, ".onnx"),
    text = paste0("sam3_text_encoder", suffix, ".onnx"),
    decoder = paste0("sam3_decoder", suffix, ".onnx")
  )
}

# Minimum plausible sizes (bytes) of the graphs, to reject truncated downloads.
.sam3_min_sizes <- c(vision = 2e8, text = 1e8, decoder = 5e6)

# Paths of the SAM 3 graphs in `dir`: the precision from options(pliman.sam3_precision)
# (default "fp16"), else the other one if only that is present. Returns NULL when no
# complete set is found.
.resolve_sam3_files <- function(dir = pliman_model_dir()) {
  pref <- tolower(getOption("pliman.sam3_precision", "fp16"))
  order <- if (identical(pref, "fp32")) c("fp32", "fp16") else c("fp16", "fp32")
  for (p in order) {
    paths <- file.path(dir, .sam3_file_names(p))
    names(paths) <- names(.sam3_file_names(p))
    sizes <- suppressWarnings(file.info(paths)$size)
    if (all(file.exists(paths)) && all(!is.na(sizes) & sizes > .sam3_min_sizes[names(paths)])) {
      return(as.list(normalizePath(paths, winslash = "/")))
    }
  }
  NULL
}

# Downloads the fp16 graphs, the SAM License and the CLIP tokenizer files (SAM 3 uses
# the CLIP BPE vocabulary of openai/clip-vit-base-patch32). Returns the vision encoder
# path. Called by pliman_download_model("sam3").
.sam3_download <- function(dir = pliman_model_dir(), force = FALSE, verbose = TRUE) {
  dir <- pliman_model_dir(dir)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  base_url <- pliman_models_base_url()
  files <- .sam3_file_names("fp16")
  lic_file <- file.path(dir, "sam3_LICENSE.txt")
  vocab_file <- file.path(dir, "clip_vocab.json")
  merges_file <- file.path(dir, "clip_merges.txt")
  have <- .resolve_sam3_files(dir)
  tok_ok <- file.exists(vocab_file) && file.exists(merges_file)
  if (!isTRUE(force) && !is.null(have) && tok_ok && file.exists(lic_file)) {
    return(have$vision)
  }
  if (isTRUE(verbose)) {
    cli::cli_alert_info("Downloading SAM 3 (vision encoder, text encoder and decoder, ~1.7 GB) to {.path {dir}}...")
    cli::cli_alert_warning(paste0(
      "The SAM 3 weights are distributed by Meta under the SAM License (not an open-source license): ",
      "commercial use is allowed, with restrictions (e.g. military, nuclear, ITAR-controlled uses). ",
      "By downloading them you accept it; a copy is saved as {.file sam3_LICENSE.txt}."
    ))
  }
  ok <- TRUE
  for (k in names(files)) {
    dest <- file.path(dir, files[[k]])
    size <- suppressWarnings(file.info(dest)$size)
    if (!isTRUE(force) && file.exists(dest) && !is.na(size) && size > .sam3_min_sizes[[k]]) next
    ok <- ok && .download_url_robust(paste0(base_url, files[[k]]), dest, min_size = .sam3_min_sizes[[k]])
  }
  if (isTRUE(force) || !file.exists(lic_file)) {
    ok <- ok && .download_url_robust(paste0(base_url, "sam3_LICENSE.txt"), lic_file, min_size = 1000, progress = FALSE)
  }
  if (!tok_ok) {
    ok <- ok && .download_url_robust("https://huggingface.co/Xenova/clip-vit-base-patch32/raw/main/vocab.json",
                                     vocab_file, min_size = 500000, progress = FALSE)
    ok <- ok && .download_url_robust("https://huggingface.co/Xenova/clip-vit-base-patch32/raw/main/merges.txt",
                                     merges_file, min_size = 200000, progress = FALSE)
  }
  have <- .resolve_sam3_files(dir)
  if (!ok || is.null(have)) {
    cli::cli_abort(c(
      "Failed to download SAM 3.",
      "i" = "Expected {.file {unname(files)}} at {.url {base_url}}.",
      "i" = "Graphs exported locally with {.file inst/python/export_sam3_onnx.py} can be copied to {.path {dir}} instead."
    ))
  }
  if (isTRUE(verbose)) cli::cli_alert_success("SAM 3 ready in {.path {dir}}")
  have$vision
}

# CLIP BPE token ids for a SAM 3 text prompt: 32 tokens, padded with 49407 as in the
# Hugging Face processor. SAM 3 was trained on short English noun phrases; accents are
# transliterated because the CLIP byte-level vocabulary is not reproduced here.
.sam3_tokenize <- function(text, dir = pliman_model_dir()) {
  text <- as.character(text)[1]
  if (is.na(text) || !nzchar(trimws(text))) text <- "visual"
  ascii <- iconv(text, from = "", to = "ASCII//TRANSLIT", sub = "")
  if (!is.na(ascii) && !identical(ascii, text)) {
    cli::cli_alert_warning("SAM 3 prompt {.val {text}} transliterated to {.val {ascii}} (use English noun phrases).")
    text <- ascii
  }
  vocab <- file.path(dir, "clip_vocab.json")
  merges <- file.path(dir, "clip_merges.txt")
  if (!file.exists(vocab) || !file.exists(merges)) .sam3_download(dir = dir, verbose = FALSE)
  tok <- .clip_tokenize(text, vocab, merges, max_len = 32L)
  ids <- as.integer(tok$input_ids[1, ])
  mask <- as.integer(tok$attention_mask[1, ])
  ids[mask == 0L] <- 49407L
  list(input_ids = ids, attention_mask = mask)
}

# Exemplar boxes from a data frame (xmin, ymin, xmax, ymax[, positive/box_label]) or a
# 4-column matrix, with labels 1 (positive) / 0 (negative).
.sam3_exemplars <- function(boxes = NULL, box_labels = NULL) {
  if (is.null(boxes) || NROW(boxes) == 0L) {
    return(list(boxes = matrix(numeric(0), ncol = 4), labels = integer(0)))
  }
  if (is.data.frame(boxes) && all(c("xmin", "ymin", "xmax", "ymax") %in% names(boxes))) {
    if (is.null(box_labels)) {
      if ("positive" %in% names(boxes)) box_labels <- as.integer(as.logical(boxes$positive))
      else if ("box_label" %in% names(boxes)) box_labels <- as.integer(boxes$box_label)
    }
    boxes <- boxes[, c("xmin", "ymin", "xmax", "ymax"), drop = FALSE]
  }
  m <- matrix(as.numeric(as.matrix(boxes)[, 1:4, drop = FALSE]), ncol = 4)
  lab <- if (is.null(box_labels)) rep(1L, nrow(m)) else rep_len(as.integer(box_labels), nrow(m))
  ok <- stats::complete.cases(m) & !is.na(lab)
  list(boxes = m[ok, , drop = FALSE], labels = ifelse(lab[ok] == 0L, 0L, 1L))
}

# SAM 3 runner. `prompt` is a short English noun phrase ("capsule", "green leaf");
# `boxes` are exemplars on this image (positive and/or negative, see .sam3_exemplars()).
# With boxes only, the text "visual" is used, as in Meta's reference code. Returns the
# list returned by .run_persam() (boxes, counts, summary, contours, labels, mask), plus
# `presence` (probability that the concept is present at all) and `timing`.
.run_sam3 <- function(mat,
                      prompt = NULL,
                      boxes = NULL,
                      box_labels = NULL,
                      conf_threshold = 0.5,
                      iou_threshold = 0.7,
                      max_objects = NULL,
                      threshold = 0.5,
                      fill_hull = TRUE,
                      filter = 0,
                      erode = 0,
                      dilate = 0,
                      opening = 0,
                      closing = 0,
                      min_area = 0,
                      mask = TRUE,
                      label = NULL,
                      threads = 0,
                      engine = c("gpu", "cpu"),
                      sam_device = c("auto", "gpu", "cpu"),
                      device_id = -1,
                      verbose = TRUE,
                      dir = pliman_model_dir()) {
  engine <- match.arg(engine)
  sam_device <- match.arg(sam_device)
  dir <- pliman_model_dir(dir)
  ex <- .sam3_exemplars(boxes, box_labels)
  has_text <- is.character(prompt) && length(prompt) >= 1L && nzchar(trimws(prompt[1]))
  if (!has_text && nrow(ex$boxes) == 0L) {
    cli::cli_abort("SAM 3 needs a text {.arg prompt} (e.g. {.val capsule}) or exemplar {.arg boxes}.")
  }
  text <- if (has_text) trimws(prompt[1]) else "visual"
  if (is.null(label)) label <- if (has_text) text else "object"

  files <- .resolve_sam3_files(dir)
  if (is.null(files)) {
    .sam3_download(dir = dir, verbose = verbose)
    files <- .resolve_sam3_files(dir)
  }
  tok <- .sam3_tokenize(text, dir = dir)

  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  size <- as.integer(getOption("pliman.sam3_size", 1008L))
  sam_tensor <- .preprocess_nchw(mat, target_size = size,
                                mean = c(0.5, 0.5, 0.5), std = c(0.5, 0.5, 0.5),
                                letterbox = FALSE)

  want_gpu <- switch(sam_device, "cpu" = FALSE, "gpu" = TRUE, "auto" = (engine == "gpu"))
  if (isTRUE(want_gpu) && .Platform$OS.type != "windows") want_gpu <- FALSE
  run <- function(gpu) {
    lib <- pliman_onnx_lib_path(engine = if (gpu) "gpu" else "cpu")
    run_sam3_cpp(
      tensor_vec = sam_tensor,
      img_h = size,
      img_w = size,
      orig_w = as.double(orig_w),
      orig_h = as.double(orig_h),
      vision_path = files$vision,
      text_path = files$text,
      decoder_path = files$decoder,
      lib_path = normalizePath(lib, winslash = "/", mustWork = FALSE),
      input_ids = tok$input_ids,
      attention_mask = tok$attention_mask,
      boxes = ex$boxes,
      box_labels = ex$labels,
      conf_threshold = as.double(conf_threshold),
      iou_threshold = as.double(iou_threshold),
      max_objects = if (is.null(max_objects)) 0L else as.integer(max_objects),
      return_masks = isTRUE(mask),
      num_threads = as.integer(threads),
      use_gpu = gpu,
      device_id = as.integer(device_id)
    )
  }
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "SAM 3: {.val {text}}{if (nrow(ex$boxes) > 0L) paste0(' + ', nrow(ex$boxes), ' exemplar box(es)') else ''} [{if (isTRUE(want_gpu)) 'GPU' else 'CPU'}]...",
      msg_done = "SAM 3 inference complete"
    )
  }
  res <- tryCatch(run(isTRUE(want_gpu)), error = function(e) {
    if (!isTRUE(want_gpu)) stop(e)
    if (isTRUE(verbose)) {
      cli::cli_alert_warning("SAM 3 on the GPU failed ({conditionMessage(e)}); running on the CPU.")
    }
    run(FALSE)
  })
  if (isTRUE(verbose)) cli::cli_progress_done()
  .sam3_result(res, orig_w, orig_h, label = label, mask = mask, threshold = threshold,
               fill_hull = fill_hull, filter = filter, erode = erode, dilate = dilate,
               opening = opening, closing = closing, min_area = min_area)
}

# Converts the output of run_sam3_cpp() to the structure returned by .run_persam().
.sam3_result <- function(res, orig_w, orig_h, label = "object", mask = TRUE, threshold = 0.5,
                         fill_hull = TRUE, filter = 0, erode = 0, dilate = 0, opening = 0,
                         closing = 0, min_area = 0) {
  n <- length(res$scores)
  boxes_df <- data.frame(
    id = seq_len(n),
    xmin = round(res$boxes[, 1], 1),
    ymin = round(res$boxes[, 2], 1),
    xmax = round(res$boxes[, 3], 1),
    ymax = round(res$boxes[, 4], 1),
    score = round(as.numeric(res$scores), 3),
    label = rep(label, n),
    stringsAsFactors = FALSE
  )
  noun <- if (n == 1L) " instance of " else " instances of "
  out <- list(
    boxes = boxes_df,
    counts = data.frame(label = label, count = n, stringsAsFactors = FALSE),
    summary = paste0(n, noun, "'", label, "'"),
    contours = list(),
    labels = NULL,
    mask = matrix(FALSE, nrow = orig_w, ncol = orig_h),
    presence = res$presence,
    timing = res$timing,
    features = data.frame()
  )
  if (n == 0L || !isTRUE(mask) || length(res$masks) < n) return(out)

  # Paint the lowest scores first, so that where masks overlap the best instance wins.
  lbl <- matrix(0L, nrow = orig_w, ncol = orig_h)
  for (k in rev(seq_len(n))) {
    win <- .instance_window_mask(res$masks[[k]], res$boxes[k, ], orig_w, orig_h, threshold,
                                 fill_hull = fill_hull, filter = filter, erode = erode,
                                 dilate = dilate, opening = opening, closing = closing,
                                 min_area = min_area)
    if (is.null(win)) next
    sub <- lbl[win$x, win$y]
    sub[win$m] <- as.integer(k)
    lbl[win$x, win$y] <- sub
  }
  labels_img <- as_image(lbl, colormode = "Grayscale", storage = "integer")
  conts <- contour(labels_img)
  valid <- which(vapply(seq_len(n), function(k) {
    k <= length(conts) && !is.null(conts[[k]]) && is.matrix(conts[[k]]) && nrow(conts[[k]]) >= 3L
  }, logical(1)))
  boxes_df <- boxes_df[valid, , drop = FALSE]
  boxes_df$id <- seq_len(nrow(boxes_df))
  conts <- conts[valid]
  out$boxes <- boxes_df
  out$counts$count <- nrow(boxes_df)
  out$summary <- paste0(nrow(boxes_df), if (nrow(boxes_df) == 1L) " instance of " else " instances of ", "'", label, "'")
  out$contours <- conts
  out$labels <- labels_img
  out$mask <- (lbl > 0L)
  out$features <- tryCatch(poly_measures(conts), error = function(e) data.frame())
  out
}

# Several concepts in one call (image_segment_dl(model = "sam3", prompt = "capsule, seed")):
# one SAM 3 pass per concept (the image is encoded once, the passes share the cached
# features), merged into one result by .sam3_merge_parts().
.run_sam3_multi <- function(mat, prompts, ..., cross_iou = getOption("pliman.sam3_cross_iou", 0.7)) {
  prompts <- unlist(strsplit(as.character(prompts), "[,;]"))
  prompts <- unique(trimws(prompts[nzchar(trimws(prompts))]))
  if (length(prompts) <= 1L) return(.run_sam3(mat, prompt = prompts, ...))
  parts <- lapply(prompts, function(p) .run_sam3(mat, prompt = p, label = p, ...))
  .sam3_merge_parts(parts, prompts, dims = dim(mat)[1:2], cross_iou = cross_iou)
}

# Merges the results of one SAM 3 pass per concept. Each pass is independent, so one
# object can be found by two concepts (a sheep returned as "sheep" and as "cow"). When
# two instances of different concepts overlap with box IoU >= `cross_iou`, only the
# higher-scoring one is kept (cross_iou >= 1 keeps everything). Instances of the same
# concept are left alone (SAM 3 already resolved them). Where kept instances still
# overlap, the earlier concept keeps the pixels.
.sam3_merge_parts <- function(parts, prompts, dims, cross_iou = 0.7) {
  n_part <- vapply(parts, function(r) if (is.null(r$boxes)) 0L else nrow(r$boxes), integer(1))
  keep <- lapply(n_part, function(n) rep(TRUE, n))
  if (sum(n_part) > 1L && is.numeric(cross_iou) && cross_iou < 1) {
    inst <- do.call(rbind, lapply(seq_along(parts), function(j) {
      if (n_part[j] == 0L) return(NULL)
      b <- parts[[j]]$boxes
      data.frame(part = j, idx = seq_len(n_part[j]), score = as.numeric(b$score),
                 xmin = b$xmin, ymin = b$ymin, xmax = b$xmax, ymax = b$ymax)
    }))
    inst <- inst[order(-inst$score), , drop = FALSE]
    box_iou <- function(a, b) {
      iw <- max(0, min(a$xmax, b$xmax) - max(a$xmin, b$xmin))
      ih <- max(0, min(a$ymax, b$ymax) - max(a$ymin, b$ymin))
      inter <- iw * ih
      ua <- (a$xmax - a$xmin) * (a$ymax - a$ymin) + (b$xmax - b$xmin) * (b$ymax - b$ymin) - inter
      if (ua > 0) inter / ua else 0
    }
    kept <- integer(0)
    for (r in seq_len(nrow(inst))) {
      dup <- FALSE
      for (k in kept) {
        if (inst$part[k] != inst$part[r] && box_iou(inst[k, ], inst[r, ]) >= cross_iou) {
          dup <- TRUE
          break
        }
      }
      if (dup) keep[[inst$part[r]]][inst$idx[r]] <- FALSE else kept <- c(kept, r)
    }
  }

  boxes_list <- list()
  conts <- list()
  lbl <- NULL
  have_labels <- all(vapply(seq_along(parts), function(j) {
    n_part[j] == 0L || !is.null(parts[[j]]$labels)
  }, logical(1)))
  if (have_labels) lbl <- matrix(0L, nrow = dims[1], ncol = dims[2])
  offset <- 0L
  for (j in seq_along(parts)) {
    if (n_part[j] == 0L) next
    r <- parts[[j]]
    kj <- which(keep[[j]])
    if (length(kj) == 0L) next
    boxes_list[[length(boxes_list) + 1L]] <- r$boxes[kj, , drop = FALSE]
    if (length(r$contours) >= max(kj)) conts <- c(conts, r$contours[kj])
    if (have_labels) {
      # image_data(), not as.integer(): as.integer() on a non-raw image scales by 255
      ids <- if (inherits(r$labels, "image")) image_data(r$labels) else r$labels
      m <- matrix(as.integer(ids), nrow = dims[1], ncol = dims[2])
      remap <- integer(n_part[j])
      remap[kj] <- seq_along(kj) + offset
      ok <- m > 0L & m <= n_part[j]
      new_id <- integer(length(m))
      new_id[ok] <- remap[m[ok]]
      free <- new_id > 0L & lbl == 0L
      lbl[free] <- new_id[free]
    }
    offset <- offset + length(kj)
  }
  boxes <- if (length(boxes_list) > 0L) do.call(rbind, boxes_list) else {
    data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0), xmax = numeric(0),
               ymax = numeric(0), score = numeric(0), label = character(0), stringsAsFactors = FALSE)
  }
  if (nrow(boxes) > 0L) boxes$id <- seq_len(nrow(boxes))
  rownames(boxes) <- NULL
  counts <- data.frame(
    label = prompts,
    count = vapply(prompts, function(p) sum(boxes$label == p), integer(1)),
    stringsAsFactors = FALSE
  )
  rownames(counts) <- NULL
  list(
    boxes = boxes,
    counts = counts,
    summary = paste0(nrow(boxes), " instance(s) of ", paste0("'", prompts, "'", collapse = ", ")),
    contours = conts,
    labels = if (!is.null(lbl)) as_image(lbl, colormode = "Grayscale", storage = "integer") else NULL,
    mask = if (!is.null(lbl)) (lbl > 0L) else matrix(FALSE, nrow = dims[1], ncol = dims[2]),
    presence = vapply(parts, function(r) if (is.null(r$presence)) NA_real_ else as.numeric(r$presence), numeric(1)),
    removed_cross_duplicates = sum(n_part) - nrow(boxes),
    features = tryCatch(if (length(conts) > 0L) poly_measures(conts) else data.frame(), error = function(e) data.frame())
  )
}
