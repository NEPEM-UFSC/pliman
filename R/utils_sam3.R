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

# File names of the three graphs for a precision ("fp16", "fp32" or "int8"). The int8 set
# keeps the fp16 text encoder: quantized to INT8 it lost most detections (2-8 of the 20-59
# capsules found in fp32 on flax photos), while the INT8 vision encoder and decoder gave
# the same detections as fp32. The text encoder runs once per prompt (~0.5 s on the CPU).
# When `variant = "efficientsam3"`, the lightweight MobileCLIP-S0 text encoder and student
# vision encoder reuse SAM 3's decoder (sam3_decoder.onnx, FP32 by default).
.sam3_variant <- function(model) {
  if (!is.character(model) || length(model) == 0L || is.na(model[1])) return(NULL)
  m <- tolower(trimws(model[1]))
  if (m %in% c("efficientsam3", "efficient-sam3", "efficient_sam3", "efficientsam-3",
               "esam3", "sam3-fast", "sam3-tiny", "sam3-lite")) {
    return("efficientsam3")
  }
  if (m %in% c("sam3", "sam-3", "sam_3", "sam3.0")) {
    return("sam3")
  }
  NULL
}

.is_sam3_family <- function(model) {
  !is.null(.sam3_variant(model))
}

.sam3_display_name <- function(variant = c("sam3", "efficientsam3")) {
  variant <- match.arg(variant)
  if (identical(variant, "efficientsam3")) "EfficientSAM3" else "SAM 3"
}

.sam3_default_conf <- function(variant = c("sam3", "efficientsam3")) {
  variant <- match.arg(variant)
  if (identical(variant, "efficientsam3")) 0.25 else 0.5
}

.sam3_file_names <- function(precision = c("fp16", "fp32", "int8"),
                             include_click = FALSE,
                             variant = c("sam3", "efficientsam3")) {
  precision <- match.arg(precision)
  variant <- match.arg(variant)
  suffix <- switch(precision, "fp16" = "_fp16", "int8" = "_int8", "")
  if (identical(variant, "efficientsam3")) {
    return(c(
      vision = paste0("efficientsam3_vision_encoder", suffix, ".onnx"),
      text = paste0("efficientsam3_text_encoder", if (identical(precision, "int8")) "" else suffix, ".onnx"),
      decoder = paste0("sam3_decoder", suffix, ".onnx")
    ))
  }
  out <- c(
    vision = paste0("sam3_vision_encoder", suffix, ".onnx"),
    text = paste0("sam3_text_encoder", if (identical(precision, "int8")) "_fp16" else suffix, ".onnx"),
    decoder = paste0("sam3_decoder", suffix, ".onnx")
  )
  if (isTRUE(include_click)) {
    out <- c(out, click = paste0("sam3_click_decoder", suffix, ".onnx"))
  }
  out
}

# Sizes (bytes) of the SAM 3 vision encoders published before 2026-12-15, which have only
# the four FPN outputs. The current ones also give the tracker outputs (embedding, high0,
# high1) read by the click decoder, so an `e` click no longer needs SAM 2.1; the old files
# are downloaded again.
.sam3_vision_no_tracker_sizes <- c(1875921720, 938583365, 543908844)

.sam3_vision_outdated <- function(path, old_sizes = .sam3_vision_no_tracker_sizes) {
  sz <- suppressWarnings(file.info(path)$size)
  !is.na(sz) && sz %in% old_sizes
}

# Once per R session: fetches the click decoder and replaces an old vision encoder (see
# above) of a SAM 3 set already in `dir`. Offline, the files in `dir` keep being used.
.sam3_refresh <- function(files, dir = pliman_model_dir(), verbose = TRUE) {
  if (is.null(files) || !identical(attr(files, "variant"), "sam3") || isTRUE(.gpu_state$sam3_refreshed)) {
    return(files)
  }
  assign("sam3_refreshed", TRUE, envir = .gpu_state)
  prec <- attr(files, "precision")
  if (!is.null(files$click) && !.sam3_vision_outdated(files$vision)) return(files)
  ok <- tryCatch({
    .sam3_download(dir = dir, verbose = verbose, variant = "sam3", precision = prec)
    TRUE
  }, error = function(e) {
    if (isTRUE(verbose)) cli::cli_alert_warning("Could not update the SAM 3 graphs ({conditionMessage(e)}); clicks use SAM 2.1.")
    FALSE
  })
  out <- .resolve_sam3_files(dir, strict = TRUE, variant = "sam3", precision = prec)
  if (is.null(out)) files else out
}

# Size (bytes) of a remote file from its headers (Hugging Face sends x-linked-size for LFS
# files, then the CDN sends content-length); NA when offline or unknown.
.remote_file_size <- function(url) {
  h <- tryCatch(suppressWarnings(curlGetHeaders(url, redirect = TRUE, timeout = 15)),
                error = function(e) NULL)
  if (is.null(h)) return(NA_real_)
  get <- function(key) {
    v <- grep(paste0("^", key, ":"), h, ignore.case = TRUE, value = TRUE)
    if (!length(v)) return(NA_real_)
    suppressWarnings(as.numeric(trimws(sub("^[^:]+:", "", v[length(v)]))))
  }
  sz <- get("x-linked-size")
  if (is.na(sz)) sz <- get("content-length")
  sz
}

# Click decoder for a precision: there is no int8 click decoder (it is small), fp32 is
# used with the int8 set (on the CPU fp32 is faster than fp16).
.sam3_click_precision <- function(precision) if (identical(precision, "int8")) "fp32" else precision

# Minimum plausible sizes (bytes) of the graphs, to reject truncated downloads.
.sam3_min_sizes <- c(vision = 2e8, text = 1e8, decoder = 5e6, click = 2e6)
.efficientsam3_min_sizes <- c(vision = 5e7, text = 5e7, decoder = 5e6)

# Precision of the SAM 3 graphs: options(pliman.sam3_precision = "fp16", "fp32" or "int8").
# Unset (or "auto"), it follows the device (see .sam3_device()): "int8" on the CPU, where it
# is the fastest, else "fp16" (half the download of fp32; on a GTX 1650 without Tensor
# Cores fp32 was faster on CUDA: 17.2 vs 18.9 s per new photo, 1.6 vs 4.4 s for a new
# click on the same photo). For EfficientSAM3, defaults to "fp32" (native speed on CPU and
# non-Tensor-Core DirectML GPUs like GTX 1650); override with
# options(pliman.efficientsam3_precision = "fp16").
.sam3_precision <- function(variant = c("sam3", "efficientsam3"), device = NULL) {
  variant <- match.arg(variant)
  if (identical(variant, "efficientsam3")) {
    p <- tolower(as.character(getOption("pliman.efficientsam3_precision", "fp32"))[1])
    return(if (identical(p, "fp16")) "fp16" else "fp32")
  }
  if (.sam3_precision_auto()) return(if (identical(device, "cpu")) "int8" else "fp16")
  p <- tolower(as.character(getOption("pliman.sam3_precision"))[1])
  if (p %in% c("fp32", "int8")) p else "fp16"
}

.sam3_precision_auto <- function() {
  p <- getOption("pliman.sam3_precision")
  is.null(p) || identical(tolower(as.character(p)[1]), "auto")
}

# Paths of the SAM 3 / EfficientSAM3 graphs in `dir`: the chosen precision from options,
# else another one that is present. Returns NULL when no complete set is found.
.resolve_sam3_files <- function(dir = pliman_model_dir(), strict = FALSE,
                                variant = c("sam3", "efficientsam3"),
                                precision = .sam3_precision(variant)) {
  variant <- match.arg(variant)
  pref <- precision
  order <- if (identical(variant, "efficientsam3") || identical(pref, "int8")) {
    unique(c(pref, "fp32", "fp16"))  # on the CPU fp32 is faster than fp16
  } else {
    unique(c(pref, "fp16", "fp32", "int8"))
  }
  if (isTRUE(strict)) order <- pref
  min_sz <- if (identical(variant, "efficientsam3")) .efficientsam3_min_sizes else .sam3_min_sizes
  for (p in order) {
    fn <- .sam3_file_names(p, variant = variant)
    paths <- file.path(dir, fn)
    names(paths) <- names(fn)
    sizes <- suppressWarnings(file.info(paths)$size)
    if (all(file.exists(paths)) && all(!is.na(sizes) & sizes > min_sz[names(paths)])) {
      # normalizePath() drops the names, which .run_sam3() reads (files$vision, ...)
      out <- as.list(normalizePath(paths, winslash = "/"))
      names(out) <- names(paths)
      if (identical(variant, "sam3")) {
        for (cp_prec in unique(c(p, "fp16", "fp32", "int8"))) {
          cp <- file.path(dir, .sam3_file_names(cp_prec, include_click = TRUE)[["click"]])
          csz <- suppressWarnings(file.info(cp)$size)
          if (file.exists(cp) && !is.na(csz) && csz > min_sz[["click"]]) {
            out$click <- normalizePath(cp, winslash = "/")
            break
          }
        }
      }
      attr(out, "precision") <- p
      attr(out, "variant") <- variant
      return(out)
    }
  }
  NULL
}

# Downloads the graphs of the chosen precision, license text, and CLIP tokenizer files.
# Returns the vision encoder path. Called by pliman_download_model("sam3" / "efficientsam3").
.sam3_download <- function(dir = pliman_model_dir(), force = FALSE, verbose = TRUE,
                           variant = c("sam3", "efficientsam3"),
                           precision = .sam3_precision(variant, .sam3_device(TRUE, variant, quiet = TRUE))) {
  variant <- match.arg(variant)
  dir <- pliman_model_dir(dir)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  base_url <- pliman_models_base_url()
  force(precision)
  files <- .sam3_file_names(precision, variant = variant)
  min_sz <- if (identical(variant, "efficientsam3")) .efficientsam3_min_sizes else .sam3_min_sizes
  disp <- .sam3_display_name(variant)
  lic_file <- file.path(dir, "sam3_LICENSE.txt")
  vocab_file <- file.path(dir, "clip_vocab.json")
  merges_file <- file.path(dir, "clip_merges.txt")
  have <- .resolve_sam3_files(dir, strict = TRUE, variant = variant, precision = precision)
  tok_ok <- file.exists(vocab_file) && file.exists(merges_file)
  # full SAM 3: the click decoder and a vision encoder with the tracker outputs
  click_fn <- if (identical(variant, "sam3")) {
    .sam3_file_names(.sam3_click_precision(precision), include_click = TRUE, variant = "sam3")[["click"]]
  } else NULL
  click_dest <- if (!is.null(click_fn)) file.path(dir, click_fn) else NULL
  click_ok <- is.null(click_dest) || isTRUE(suppressWarnings(file.info(click_dest)$size) > min_sz[["click"]])
  vision_old <- identical(variant, "sam3") && !is.null(have) && .sam3_vision_outdated(have$vision)
  if (!isTRUE(force) && !is.null(have) && tok_ok && file.exists(lic_file) && click_ok && !vision_old) {
    return(have$vision)
  }
  if (vision_old) {
    # only when the published encoder is the new one (not offline, not an old mirror)
    remote <- .remote_file_size(paste0(base_url, basename(have$vision)))
    vision_old <- !is.na(remote) && !(remote %in% .sam3_vision_no_tracker_sizes)
  }
  if (vision_old) {
    if (isTRUE(verbose)) {
      cli::cli_alert_info("Updating the SAM 3 {precision} vision encoder (now with the tracker outputs used by the click decoder; the weights are unchanged).")
    }
    unlink(have$vision, force = TRUE)
  }
  if (isTRUE(verbose) && (is.null(have) || isTRUE(force))) {
    if (identical(variant, "efficientsam3")) {
      sz_msg <- if (identical(precision, "fp16")) "~190 MB" else "~397 MB"
      cli::cli_alert_info("Downloading EfficientSAM3 {precision} (vision encoder, MobileCLIP-S0 text encoder and SAM 3 decoder, {sz_msg}) to {.path {dir}}...")
      cli::cli_alert_warning(paste0(
        "EfficientSAM3 uses Apache-2.0 distilled code, Meta SAM License decoder weights ({.file sam3_LICENSE.txt}), ",
        "and Apple MobileCLIP-derived text encoder weights (check upstream non-commercial/research terms)."
      ))
    } else {
      cli::cli_alert_info("Downloading SAM 3 {precision} (vision encoder, text encoder and decoder, {switch(precision, fp32 = '~3.4', int8 = '~1.2', '~1.7')} GB) to {.path {dir}}...")
      cli::cli_alert_warning(paste0(
        "The SAM 3 weights are distributed by Meta under the SAM License (not an open-source license): ",
        "commercial use is allowed, with restrictions (e.g. military, nuclear, ITAR-controlled uses). ",
        "By downloading them you accept it; a copy is saved as {.file sam3_LICENSE.txt}."
      ))
    }
  }
  ok <- TRUE
  for (k in names(files)) {
    dest <- file.path(dir, files[[k]])
    size <- suppressWarnings(file.info(dest)$size)
    if (!isTRUE(force) && file.exists(dest) && !is.na(size) && size > min_sz[[k]]) next
    ok <- ok && .download_url_robust(paste0(base_url, files[[k]]), dest, min_size = min_sz[[k]])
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
  # Click decoder for full SAM 3 (optional: without it, clicks use SAM 2.1)
  if (identical(variant, "sam3")) {
    click_sz <- suppressWarnings(file.info(click_dest)$size)
    if (isTRUE(force) || !file.exists(click_dest) || is.na(click_sz) || click_sz <= min_sz[["click"]]) {
      tryCatch(
        .download_url_robust(paste0(base_url, click_fn), click_dest,
                             min_size = min_sz[["click"]], progress = FALSE),
        error = function(e) {
          if (file.exists(click_dest)) unlink(click_dest)
          FALSE
        }
      )
    }
  }
  have <- .resolve_sam3_files(dir, strict = TRUE, variant = variant, precision = precision)
  if (!ok || is.null(have)) {
    exp_script <- if (identical(variant, "efficientsam3")) "inst/python/export_efficientsam3_onnx.py" else "inst/python/export_sam3_onnx.py"
    cli::cli_abort(c(
      "Failed to download {disp}.",
      "i" = "Expected {.file {unname(files)}} at {.url {base_url}}.",
      if (identical(variant, "sam3") && identical(precision, "int8")) c("i" = "The INT8 graphs can also be built locally from the fp32 ones with {.code pliman_build_model_variant(\"sam3-int8\")} (needs Python with onnx and onnxruntime).") else NULL,
      "i" = "Graphs exported locally with {.file {exp_script}} can be copied to {.path {dir}} instead."
    ))
  }
  if (isTRUE(verbose)) cli::cli_alert_success("{disp} ready in {.path {dir}}")
  have$vision
}

# CLIP BPE token ids: 32 tokens padded with 49407 for SAM 3; 16 active tokens zero-padded
# to length 32 for EfficientSAM3's MobileCLIP-S0 (ctx=16) ONNX wrapper.
.sam3_tokenize <- function(text, dir = pliman_model_dir(),
                           variant = c("sam3", "efficientsam3")) {
  variant <- match.arg(variant)
  text <- as.character(text)[1]
  if (is.na(text) || !nzchar(trimws(text))) text <- "visual"
  ascii <- iconv(text, from = "", to = "ASCII//TRANSLIT", sub = "")
  if (!is.na(ascii) && !identical(ascii, text)) {
    disp <- .sam3_display_name(variant)
    cli::cli_alert_warning("{disp} prompt {.val {text}} transliterated to {.val {ascii}} (use English noun phrases).")
    text <- ascii
  }
  vocab <- file.path(dir, "clip_vocab.json")
  merges <- file.path(dir, "clip_merges.txt")
  if (!file.exists(vocab) || !file.exists(merges)) {
    .sam3_download(dir = dir, verbose = FALSE, variant = variant)
  }
  if (identical(variant, "efficientsam3")) {
    tok <- .clip_tokenize(text, vocab, merges, max_len = 16L)
    ids16 <- as.integer(tok$input_ids[1, ])
    mask16 <- as.integer(tok$attention_mask[1, ])
    ids16[mask16 == 0L] <- 0L
    return(list(
      input_ids = c(ids16, rep(0L, 16L)),
      attention_mask = c(mask16, rep(0L, 16L))
    ))
  }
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

# GPU for SAM 3 (and for the SAM 2.1 click conversion): on Windows through DirectML as the
# other pliman models; on Linux and macOS when a GPU provider was chosen with
# pliman_gpu_provider() ("cuda", "tensorrt", "coreml", "openvino") or PLIMAN_ONNX_LIB
# points to a GPU build of ONNX Runtime. Otherwise the CPU is used, without the DirectML
# warning that pliman_onnx_lib_path(engine = "gpu") prints outside Windows.
.sam3_use_gpu <- function(want_gpu) {
  if (!isTRUE(want_gpu)) return(FALSE)
  if (.Platform$OS.type == "windows") return(TRUE)
  if (nzchar(Sys.getenv("PLIMAN_ONNX_LIB", ""))) return(TRUE)
  prov <- tolower(Sys.getenv("PLIMAN_GPU_PROVIDER", "auto"))
  if (!prov %in% c("cuda", "tensorrt", "coreml", "openvino")) return(FALSE)
  # CUDA / TensorRT need the CUDA build of ONNX Runtime (onnx_install(engine = "cuda"))
  if (prov %in% c("cuda", "tensorrt") && is.null(.onnx_lib_override())) {
    .warn_once("sam3_cuda_lib_missing", c(
      "!" = "SAM 3: the CUDA build of ONNX Runtime is not installed; running on the CPU.",
      "i" = "Install it with {.code onnx_install(engine = \"cuda\")} (needs the NVIDIA CUDA 12 and cuDNN 9 libraries)."
    ))
    return(FALSE)
  }
  TRUE
}

# ONNX Runtime library with the CUDA provider installed by onnx_install(engine = "cuda").
.sam3_cuda_lib <- function() {
  p <- file.path(pliman_onnx_dir(), "cuda", .onnx_lib_name())
  if (file.exists(p)) normalizePath(p, winslash = "/") else NULL
}

# Where SAM 3 runs: "cuda", "gpu" (the provider set with pliman_gpu_provider()) or "cpu".
# SAM 3's vision encoder uses CUDA whenever the CUDA build of ONNX Runtime and the NVIDIA
# libraries are found, whatever provider the other models use. DirectML is not used unless
# asked for with pliman_gpu_provider("dml"): on a 4 GB GTX 1650 each run made Windows reset
# the GPU driver (nvlddmkm event 153) and returned an empty output. EfficientSAM3 is much
# smaller and stays on the same provider as the other models.
.sam3_device <- function(want_gpu = TRUE, variant = c("sam3", "efficientsam3"), quiet = FALSE) {
  variant <- match.arg(variant)
  if (!isTRUE(want_gpu) || .gpu_lost()) return("cpu")
  other <- function() if (.sam3_use_gpu(TRUE)) "gpu" else "cpu"
  if (identical(variant, "efficientsam3") || nzchar(Sys.getenv("PLIMAN_ONNX_LIB", ""))) return(other())
  prov <- tolower(Sys.getenv("PLIMAN_GPU_PROVIDER", "auto"))
  if (prov %in% c("dml", "directml", "tensorrt", "trt", "coreml", "openvino")) return(other())
  if (isTRUE(.gpu_state$sam3_cuda_off)) return("cpu")
  dirs <- .cuda_runtime_dirs()
  # with "cuda" chosen by the user, the libraries may be found by other means (ld.so.conf)
  if (!is.null(.sam3_cuda_lib()) && (!is.null(dirs) || identical(prov, "cuda"))) return("cuda")
  if (!isTRUE(quiet)) {
    .warn_once("sam3_no_cuda", c(
      "i" = "SAM 3 uses the GPU only through NVIDIA CUDA, which was not found: running on the CPU.",
      " " = "With an NVIDIA GPU, run {.code onnx_install(engine = \"cuda\")}; it also needs the CUDA 12 and cuDNN 9 libraries (the ones shipped with PyTorch are found automatically; otherwise set {.code options(pliman.cuda_path = ...)})."
    ))
  }
  "cpu"
}

# ONNX Runtime library for a device of .sam3_device(). For CUDA, the NVIDIA folders are
# appended to the PATH (appended, so that they never shadow other programs' libraries).
.sam3_lib <- function(device) {
  if (identical(device, "cuda")) {
    dirs <- .cuda_runtime_dirs()
    if (!is.null(dirs)) {
      dirs <- normalizePath(dirs, winslash = "\\", mustWork = FALSE)
      cur <- Sys.getenv("PATH")
      new <- dirs[!tolower(dirs) %in% tolower(strsplit(cur, ";", fixed = TRUE)[[1]])]
      if (length(new)) Sys.setenv(PATH = paste(c(cur, new), collapse = ";"))
    }
    return(.sam3_cuda_lib())
  }
  eng <- if (identical(device, "cpu")) "cpu" else "gpu"
  lib <- pliman_onnx_lib_path(engine = eng)
  if (is.null(lib) || !file.exists(lib)) lib <- onnx_install(engine = eng)
  normalizePath(lib, winslash = "/", mustWork = FALSE)
}

# A CUDA session that could not be created is replaced by a CPU one inside the C++ session
# factory. Detected after the run, so that the next images use the CPU set (int8) instead.
.sam3_check_cuda <- function(model_path) {
  info <- tryCatch(onnx_session_info_cpp(), error = function(e) NULL)
  if (is.null(info) || !all(c("model", "gpu") %in% names(info))) return(invisible(TRUE))
  same <- basename(as.character(info$model)) == basename(model_path)
  if (!any(same) || any(as.logical(info$gpu[same]), na.rm = TRUE)) return(invisible(TRUE))
  .gpu_state$sam3_cuda_off <- TRUE
  cli::cli_alert_warning("SAM 3: the CUDA session could not be created; using the CPU from now on.")
  cli::cli_bullets(c(" " = "Run {.fn pliman_clear_sessions} to try CUDA again."))
  invisible(FALSE)
}

# A failed GPU run of SAM 3 or of its click step. Under DirectML, a kernel that fails inside
# the provider (e.g. "Exception(2) ... 8007023E"), or a run that returns an empty output,
# leaves the device hung: the next DirectML run reports 887A0006 or returns an empty output
# too. So the cached sessions are dropped and the GPU is marked lost for this R session, as
# .with_gpu_fallback() does. After a CUDA failure only SAM 3 stops using CUDA.
# pliman_clear_sessions() re-enables both.
.sam3_gpu_failed <- function(msg, device = "gpu") {
  if (identical(device, "cuda")) {
    .gpu_state$sam3_cuda_off <- TRUE
    try(clear_onnx_sessions_cpp(), silent = TRUE)
    if (grepl("re-use buffer", msg, fixed = TRUE)) {
      cli::cli_bullets(c("i" = "This SAM 3 file was exported with wrong output sizes. Download the corrected one with {.code pliman_download_model(\"sam3\", force = TRUE)}."))
    }
    .warn_once("gpu_lost_notice", c(
      "i" = "SAM 3 stays on the CPU for this R session; {.fn pliman_clear_sessions} re-enables the GPU."
    ))
    return(invisible(TRUE))
  }
  dml_fault <- .Platform$OS.type == "windows" &&
    grepl("DmlExecutionProvider|onnxruntime-directml|8007023E|empty output on the GPU", msg, ignore.case = TRUE)
  if (!.is_gpu_device_lost(msg) && !dml_fault) return(invisible(FALSE))
  .gpu_state$lost <- TRUE
  try(clear_onnx_sessions_cpp(), silent = TRUE)
  .warn_once("gpu_lost_notice", c(
    "i" = "GPU disabled for this R session after a DirectML failure: running on CPU.",
    " " = "Run {.fn pliman_clear_sessions} (or restart R) to try the GPU again."
  ))
  invisible(TRUE)
}

# Exemplar boxes drawn on the current plot: two opposite corners per box, repeated until
# <Esc> or a right-click. SAM 3 takes exemplars as boxes, so the interactive prompts draw
# them directly (no SAM 2.1 pass to turn clicks into boxes). Returns a data frame (xmin,
# ymin, xmax, ymax) in image pixels, clipped to the image; boxes under 3 px are ignored.
# `points = TRUE` (double-click mode): two clicks on the same spot (closer than 2% of the
# image's larger side) mark a point instead of a box (both clicks are read by a single
# locator() call, so the first corner of a box is not shown before the second click); the points are returned as an
# n x 2 matrix (x, y) in attribute "points", for the SAM 3 click decoder to turn into
# exemplar boxes. Boxes and points can be mixed.
# `points = FALSE` (default): each corner is read by its own locator() call and the first
# one is shown as a cross. Two clicks on (almost) the same spot, closer than 0.6% of the
# image's larger side (at least 3 px), would make a box too small to be an exemplar: they
# mark a point instead, returned in attribute "points" as above. A fast double-click may
# lose its second click while the cross is drawn, hence `points = TRUE` for that.
.sam3_draw_boxes <- function(img_w, img_h, col = "#00FF66", verbose = TRUE, points = FALSE) {
  out <- list()
  pts <- matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("x", "y")))
  same_spot <- if (isTRUE(points)) 0.02 * max(img_w, img_h) else max(3, 0.006 * max(img_w, img_h))
  repeat {
    if (isTRUE(points)) {
      # Both clicks are read by one locator() call. The device accepts clicks only while
      # locator() waits, and drawing the first corner between two calls (slow on a large
      # photo, above all in RStudio, which re-renders the whole plot) made the second click
      # of a double-click arrive while nobody was listening: it was lost, and the next click
      # became the second corner of a box.
      pp <- tryCatch(graphics::locator(n = 2, type = "n"), error = function(e) NULL)
      if (is.null(pp) || length(pp$x) == 0L) break
      if (length(pp$x) < 2L) {
        if (isTRUE(verbose)) cli::cli_alert_warning("Incomplete box #{length(out) + 1L} cancelled.")
        break
      }
      p1 <- list(x = pp$x[1], y = pp$y[1])
      p2 <- list(x = pp$x[2], y = pp$y[2])
    } else {
      p1 <- tryCatch(graphics::locator(n = 1), error = function(e) NULL)
      if (is.null(p1) || length(p1$x) == 0L) break
      graphics::points(p1$x, p1$y, pch = 3, col = "#FFFF00", cex = 1.3, lwd = 2.5)
      p2 <- tryCatch(graphics::locator(n = 1), error = function(e) NULL)
      if (is.null(p2) || length(p2$x) == 0L) {
        if (isTRUE(verbose)) cli::cli_alert_warning("Incomplete box #{length(out) + 1L} cancelled.")
        break
      }
    }
    if (sqrt((p2$x - p1$x)^2 + (p2$y - p1$y)^2) < same_spot) {
      px <- min(max(1, (p1$x + p2$x) / 2), img_w)
      py <- min(max(1, (p1$y + p2$y) / 2), img_h)
      pts <- rbind(pts, c(px, py))
      graphics::points(px, py, pch = 21, bg = col, col = "#000000", cex = 1.6, lwd = 1.5)
      if (isTRUE(verbose)) {
        cli::cli_alert_success("Exemplar point #{nrow(pts)}: [{round(px)}, {round(py)}]. Draw the next box or point, or press <Esc> to finish.")
      }
      next
    }
    b <- c(max(1, min(p1$x, p2$x)), max(1, min(p1$y, p2$y)),
           min(img_w, max(p1$x, p2$x)), min(img_h, max(p1$y, p2$y)))
    if (b[3] - b[1] < 3 || b[4] - b[2] < 3) {
      if (isTRUE(verbose)) cli::cli_alert_warning("Box too small (< 3 px), ignored. Click the same spot twice to mark a point.")
      next
    }
    graphics::rect(b[1], b[2], b[3], b[4], border = col, lwd = 2.5)
    out[[length(out) + 1L]] <- data.frame(xmin = b[1], ymin = b[2], xmax = b[3], ymax = b[4])
    if (isTRUE(verbose)) {
      cli::cli_alert_success("Exemplar box #{length(out)}: [{round(b[1])}, {round(b[2])}, {round(b[3])}, {round(b[4])}]. Draw the next one or press <Esc> to finish.")
    }
  }
  res <- if (length(out) == 0L) {
    data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0))
  } else {
    do.call(rbind, out)
  }
  attr(res, "points") <- pts
  res
}

# Double-click mode of the exemplar drawing (.sam3_draw_boxes(points = TRUE)): `x` when
# given (the `double_click` argument passed through `...`), else
# options(pliman.sam3_double_click), FALSE by default.
.sam3_double_click <- function(x = NULL) {
  isTRUE(if (!is.null(x)) x else getOption("pliman.sam3_double_click", FALSE))
}

# Exemplar points (clicks) from c(x, y), a vector c(x1, ..., xn, y1, ..., yn) (as in
# .run_persam()), or a 2-column matrix / data frame (x, y). Returns an n x 2 matrix.
.sam3_parse_points <- function(points) {
  if (is.null(points) || length(points) == 0L) return(matrix(numeric(0), ncol = 2))
  if (is.list(points) && !is.data.frame(points) && all(c("x", "y") %in% names(points))) {
    points <- cbind(points$x, points$y)
  }
  if (is.data.frame(points) || is.matrix(points)) {
    m <- as.matrix(points)
    if (!is.null(colnames(m)) && all(c("x", "y") %in% colnames(m))) m <- m[, c("x", "y"), drop = FALSE]
    m <- matrix(as.numeric(m[, 1:2, drop = FALSE]), ncol = 2)
  } else if (is.numeric(points) && length(points) %% 2L == 0L) {
    half <- length(points) / 2L
    m <- if (half == 1L) matrix(as.numeric(points), ncol = 2) else
      cbind(as.numeric(points[seq_len(half)]), as.numeric(points[(half + 1L):length(points)]))
  } else {
    cli::cli_abort("Invalid exemplar points: use {.code c(x, y)} or a 2-column matrix/data frame (x, y).")
  }
  m[stats::complete.cases(m), , drop = FALSE]
}

# Estimated VRAM (MB) required for the vision encoder on Windows/DirectML.
# Full SAM 3 needs ~3.5 GB (global attention over 5,184 tokens), so it runs on the CPU on
# 4 GB cards. EfficientSAM3 (TinyViT-11M) FP32 vision + decoder together keep
# ~1.95 GB resident (~2300 MB threshold so switching from SAM 3 evicts old GPU sessions
# instead of overflowing 4 GB VRAM and triggering a silent DirectML zero-output reset).
# On CUDA the fp16 encoder peaks at ~2.9 GB; fp32 fills a 4 GB card but runs there.
.sam3_vram_need_mb <- function(vision_path = NULL, size = 1008L,
                               variant = c("sam3", "efficientsam3"), device = "gpu") {
  variant <- match.arg(variant)
  if (identical(variant, "efficientsam3")) {
    opt <- getOption("pliman.efficientsam3_vram_mb", NULL)
    base_mb <- if (!is.null(opt) && is.numeric(opt) && is.finite(opt[1]) && opt[1] > 0) {
      as.numeric(opt[1])
    } else {
      2300
    }
    return(base_mb * (size / 1008)^2)
  }
  opt <- getOption("pliman.sam3_vram_mb", NULL)
  base_mb <- if (!is.null(opt) && is.numeric(opt) && is.finite(opt[1]) && opt[1] > 0) {
    as.numeric(opt[1])
  } else if (identical(device, "cuda")) {
    3000  # a 4 GB card has ~3290 MB free once CUDA is loaded
  } else {
    3500
  }
  base_mb * (size / 1008)^2
}

# Release the vision encoder before the decoder runs (and the decoder before the next
# encoder)? Needed on cards with less than ~4.8 GB, except for the fp16 graphs on CUDA,
# where the memory released after each run leaves room for both sessions on 4 GB.
.sam3_low_vram <- function(vr, device, files) {
  if (.Platform$OS.type != "windows" || is.null(vr)) return(FALSE)
  if (identical(device, "cuda") && identical(attr(files, "precision"), "fp16")) return(FALSE)
  is.finite(vr$budget_mb) && vr$budget_mb < 4800
}

# Converts a single 2D probability map (x = width, y = height) under click `pt` into a
# bounding box and connected polygon contour in image pixels.
.sam3_mask_to_box_poly <- function(pred, pt, orig_w, orig_h, threshold = 0.5) {
  m <- .bilinear_resize_2d(pred, orig_w, orig_h) >= threshold
  if (!any(m)) return(NULL)
  lab <- as_image(matrix(as.integer(m), nrow = orig_w, ncol = orig_h),
                  colormode = "Grayscale", storage = "integer")
  conts <- tryCatch(contour(lab), error = function(e) list())
  xs <- which(rowSums(m) > 0)
  ys <- which(colSums(m) > 0)
  poly <- NULL
  if (length(conts) > 0L) {
    inside <- vapply(conts, function(cn) {
      is.matrix(cn) && nrow(cn) >= 3L &&
        pt[1] >= min(cn[, 1]) && pt[1] <= max(cn[, 1]) &&
        pt[2] >= min(cn[, 2]) && pt[2] <= max(cn[, 2])
    }, logical(1))
    cand <- if (any(inside)) which(inside) else seq_along(conts)
    areas <- vapply(conts[cand], function(cn) if (is.matrix(cn)) nrow(cn) else 0L, numeric(1))
    poly <- conts[[cand[which.max(areas)]]]
    xs <- range(poly[, 1])
    ys <- range(poly[, 2])
  }
  list(
    box = data.frame(xmin = max(0, min(xs) - 1), ymin = max(0, min(ys) - 1),
                     xmax = min(orig_w, max(xs)), ymax = min(orig_h, max(ys))),
    polygon = poly
  )
}

# Converts clicks into exemplar boxes and outline contours: uses SAM 3's own tracker click
# decoder + cached unified vision encoder when available (`files$click` and tracker
# outputs in the vision encoder), falling back cleanly to SAM 2.1 otherwise.
.sam3_points_to_boxes <- function(mat, points, threshold = 0.5, threads = 0,
                                  engine = c("gpu", "cpu"), sam_device = c("auto", "gpu", "cpu"),
                                  device_id = -1, verbose = FALSE, dir = pliman_model_dir(),
                                  variant = c("sam3", "efficientsam3")) {
  engine <- match.arg(engine)
  sam_device <- match.arg(sam_device)
  variant <- match.arg(variant)
  pts <- .sam3_parse_points(points)
  empty <- list(boxes = data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0)),
                polygons = list())
  if (nrow(pts) == 0L) return(empty)
  dir <- pliman_model_dir(dir)
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  want <- switch(sam_device, "cpu" = FALSE, "gpu" = TRUE, "auto" = (engine == "gpu"))
  dev <- .sam3_device(want, variant)
  # same ONNX Runtime build as SAM 3: switching builds rebuilds every cached session
  lib_for <- function(gpu) .sam3_lib(if (!gpu) "cpu" else if (identical(dev, "cuda")) "cuda" else "gpu")

  # Prefer native SAM 3 click decoder when using full SAM 3 and both graphs exist.
  files <- if (identical(variant, "sam3")) {
    .resolve_sam3_files(dir, variant = "sam3", precision = .sam3_precision("sam3", dev))
  } else NULL
  if (identical(variant, "sam3") &&
      !isTRUE(getOption("pliman.sam3_force_sam2", FALSE)) &&
      !is.null(files) && !is.null(files$click) && file.exists(files$click)) {
    size <- as.integer(getOption("pliman.sam3_size", 1008L))
    use_gpu <- !identical(dev, "cpu")
    if (isTRUE(use_gpu) && identical(attr(files, "precision"), "int8")) use_gpu <- FALSE
    sam_tensor <- .preprocess_nchw(mat, target_size = size,
                                  mean = c(0.5, 0.5, 0.5), std = c(0.5, 0.5, 0.5),
                                  letterbox = FALSE)
    pf_hit <- .sam3_pf_ensure(sam_tensor, size, files$vision) ||
      isTRUE(tryCatch(sam3_vision_cached_cpp(sam_tensor, size, size, files$vision),
                      error = function(e) FALSE))
    # the background encoder does not start a new photo while this click runs
    if (.sam3_pf_busy(TRUE)) on.exit(.sam3_pf_busy(FALSE), add = TRUE)
    vr <- NULL
    if (!pf_hit && isTRUE(use_gpu) && .Platform$OS.type == "windows") {
      need_mb <- .sam3_vram_need_mb(files$vision, size, device = dev)
      vr <- tryCatch(onnx_reserve_vram_cpp(files$vision, need_mb, as.integer(device_id)),
                     error = function(e) NULL)
      if (!is.null(vr) && !isTRUE(vr$keep_cached) && is.finite(vr$budget_mb) &&
          vr$budget_mb - vr$usage_mb < need_mb) {
        use_gpu <- FALSE
      }
    }
    low_vram_opt <- getOption("pliman.sam3_low_vram", NULL)
    low_vram <- if (!is.null(low_vram_opt)) {
      isTRUE(low_vram_opt)
    } else {
      isTRUE(use_gpu) && !pf_hit && .sam3_low_vram(vr, dev, files)
    }
    lib <- lib_for(use_gpu)
    out_b <- list()
    out_p <- list()
    use_native <- TRUE
    if (isTRUE(verbose)) {
      cli::cli_progress_step(msg = "SAM 3 clicks: {nrow(pts)} click(s) to exemplar box(es)...",
                             msg_done = "Exemplar boxes ready")
    }
    for (k in seq_len(nrow(pts))) {
      run_click <- function(gpu, lib_path) {
        run_sam3_click_cpp(
          tensor_vec = sam_tensor,
          img_h = size,
          img_w = size,
          points_x = pts[k, 1] / orig_w * size,
          points_y = pts[k, 2] / orig_h * size,
          point_labels = 1L,
          vision_path = files$vision,
          click_decoder_path = files$click,
          lib_path = lib_path,
          num_threads = as.integer(threads),
          use_gpu = gpu,
          device_id = as.integer(device_id),
          mask_select = 1L,
          low_vram = low_vram
        )
      }
      pred <- tryCatch(run_click(use_gpu, lib), error = function(e) {
        msg <- conditionMessage(e)
        if (grepl("does not include tracker outputs", msg, fixed = TRUE)) {
          use_native <<- FALSE
          return(NULL)
        }
        if (!isTRUE(use_gpu)) stop(e)
        .sam3_gpu_failed(msg, dev)
        if (isTRUE(verbose)) cli::cli_alert_warning("SAM 3 clicks on the GPU failed ({msg}); using the CPU.")
        use_gpu <<- FALSE
        low_vram <<- FALSE
        lib <<- lib_for(FALSE)
        run_click(FALSE, lib)
      })
      if (!isTRUE(use_native)) break
      bp <- .sam3_mask_to_box_poly(pred, pts[k, ], orig_w, orig_h, threshold = threshold)
      if (!is.null(bp)) {
        out_b[[length(out_b) + 1L]] <- bp$box
        out_p[[length(out_p) + 1L]] <- bp$polygon
      }
    }
    if (isTRUE(verbose)) cli::cli_progress_done()
    if (isTRUE(use_native)) {
      if (length(out_b) == 0L) return(empty)
      return(list(boxes = do.call(rbind, out_b), polygons = out_p))
    }
  }

  # Fallback: SAM 2.1 when the click decoder graph or tracker neck outputs are absent.
  use_gpu <- .sam3_use_gpu(want)
  # after a device reset every DirectML session fails (often silently, as an empty mask)
  if (use_gpu && .gpu_lost()) use_gpu <- FALSE
  pliman_download_model(model = "sam2.1", dir = dir, verbose = verbose)
  enc_path <- .resolve_sam_encoder(dir, use_gpu)
  dec_path <- file.path(dir, "sam2.1.decoder.onnx")
  lib <- lib_for(use_gpu)
  tensor <- .preprocess_nchw(mat, target_size = 1024L, mean = c(0.485, 0.456, 0.406),
                             std = c(0.229, 0.224, 0.225), letterbox = FALSE)
  if (isTRUE(verbose)) {
    cli::cli_progress_step(msg = "SAM 2.1: {nrow(pts)} click(s) to exemplar box(es)...",
                           msg_done = "Exemplar boxes ready")
  }
  out_b <- list()
  out_p <- list()
  for (k in seq_len(nrow(pts))) {
    run_click <- function(gpu, lib_path) {
      run_sam2_inference_cpp(
        tensor_vec = tensor,
        points_x = pts[k, 1] / orig_w * 1024,
        points_y = pts[k, 2] / orig_h * 1024,
        point_labels = 1L,
        encoder_path = normalizePath(enc_path, winslash = "/", mustWork = FALSE),
        decoder_path = normalizePath(dec_path, winslash = "/", mustWork = FALSE),
        lib_path = lib_path,
        num_threads = as.integer(threads),
        use_gpu = gpu,
        device_id = as.integer(device_id),
        mask_select = 1L  # the whole object, not the part under the click
      )
    }
    pred <- tryCatch(run_click(use_gpu, lib), error = function(e) {
      if (!isTRUE(use_gpu)) stop(e)
      .sam3_gpu_failed(conditionMessage(e), dev)
      if (isTRUE(verbose)) cli::cli_alert_warning("SAM 2.1 on the GPU failed ({conditionMessage(e)}); using the CPU.")
      use_gpu <<- FALSE
      lib <<- lib_for(FALSE)
      run_click(FALSE, lib)
    })
    bp <- .sam3_mask_to_box_poly(pred, pts[k, ], orig_w, orig_h, threshold = threshold)
    if (!is.null(bp)) {
      out_b[[length(out_b) + 1L]] <- bp$box
      out_p[[length(out_p) + 1L]] <- bp$polygon
    }
  }
  if (isTRUE(verbose)) cli::cli_progress_done()
  # SAM 2.1 stays loaded for the next clicks (0.3 s per click on the CPU instead of 1.6 s,
  # when the session has to be created again; more on the GPU). On machines with little RAM,
  # options(pliman.sam3_keep_sam2 = FALSE) releases it after each conversion.
  if (isFALSE(getOption("pliman.sam3_keep_sam2", TRUE))) {
    # (only the sessions: onnx_clear_encoder_cache_cpp() would also drop SAM 3's cached
    # image features, and the SAM 2.1 features are a few MB)
    for (p in c(enc_path, dec_path)) {
      try(onnx_evict_session_cpp(normalizePath(p, winslash = "/", mustWork = FALSE)), silent = TRUE)
    }
  }
  if (length(out_b) == 0L) return(empty)
  list(boxes = do.call(rbind, out_b), polygons = out_p)
}

# ---- Exemplar memory (one-shot transfer to the next images) ------------------------------
# A SAM 3 exemplar box refers to the image it is drawn on. To reuse exemplars on other
# images (as PerSAM reuses its prototypes), the crops of earlier exemplars are pasted on a
# strip to the right of the new image and their boxes on the strip are given as positive
# exemplars; detections on the strip are dropped. On a flax capsule image, three crops from
# the top half found 12 of the 13 capsules of the bottom half, where the text "capsule"
# alone found none.

# Adds the crops of `boxes` (image pixels) of `mat` to the memory (a list of raw arrays,
# most recent first), keeping at most `max_n` crops.
# `context`: margin around each object, in longest sides of the object (0: tight crop). With
# it the crop shows the object on its background and carries attr "box", the object in crop
# pixels. Small objects need it: from tight crops of 22-pixel capsules SAM 3 found none of 63
# capsules in another part of the photo (score >= 0.3); with the margin, 51.
.sam3_memory_add <- function(memory, mat, boxes, max_n = getOption("pliman.sam3_memory", 3L), context = 0) {
  if (is.null(boxes) || NROW(boxes) == 0L) return(memory)
  dims <- dim(mat)
  bx <- as.matrix(as.data.frame(boxes)[, c("xmin", "ymin", "xmax", "ymax"), drop = FALSE])
  new <- list()
  for (k in seq_len(nrow(bx))) {
    x1 <- max(1L, floor(bx[k, 1]) + 1L); x2 <- min(dims[1], ceiling(bx[k, 3]))
    y1 <- max(1L, floor(bx[k, 2]) + 1L); y2 <- min(dims[2], ceiling(bx[k, 4]))
    if (x2 - x1 < 3L || y2 - y1 < 3L) next
    if (context > 0) {
      side <- max(x2 - x1, y2 - y1) + 1
      # at most about 1/6 of the image, so that the strip does not shrink it much
      m <- round(min(context * side, max(0.1 * side, (0.16 * min(dims[1:2]) - side) / 2)))
      cx <- c(max(1L, x1 - m), min(dims[1], x2 + m)); cy <- c(max(1L, y1 - m), min(dims[2], y2 + m))
      a <- mat[cx[1]:cx[2], cy[1]:cy[2], 1:3, drop = FALSE]
      attr(a, "box") <- c(x1 - cx[1], y1 - cy[1], x2 - cx[1] + 1, y2 - cy[1] + 1)
      new[[length(new) + 1L]] <- a
      next
    }
    new[[length(new) + 1L]] <- mat[x1:x2, y1:y2, 1:3, drop = FALSE]
  }
  out <- c(new, memory)
  if (length(out) > max_n) out <- out[seq_len(max_n)]
  out
}

# Image + exemplar strip. Returns the canvas array, the strip boxes (canvas pixels) and the
# width of the original image. Crops keep their scale unless the strip would be taller than
# the image, in which case all of them are shrunk by the same factor.
.sam3_canvas <- function(mat, memory, pad = 16L) {
  dims <- dim(mat)
  w <- dims[1]
  h <- dims[2]
  hs <- vapply(memory, function(a) dim(a)[2], numeric(1))
  ws <- vapply(memory, function(a) dim(a)[1], numeric(1))
  avail <- h - pad * (length(memory) + 1L)
  sc <- min(1, avail / sum(hs), (w * 0.5) / max(ws))
  if (!is.finite(sc) || sc <= 0) sc <- 1
  rs <- function(a) {
    if (sc >= 0.999) return(a)
    nw <- max(4L, round(dim(a)[1] * sc)); nh <- max(4L, round(dim(a)[2] * sc))
    a[pmax(1L, round(seq(1, dim(a)[1], length.out = nw))), pmax(1L, round(seq(1, dim(a)[2], length.out = nh))), , drop = FALSE]
  }
  crops <- lapply(memory, rs)
  # the object in each crop: all of it, or attr "box" when the crop has a margin
  obj <- lapply(seq_along(crops), function(i) {
    d <- dim(crops[[i]]); b <- attr(memory[[i]], "box")
    if (is.null(b)) c(0, 0, d[1], d[2]) else b * rep(d[1:2] / dim(memory[[i]])[1:2], 2)
  })
  sw <- max(vapply(crops, function(a) dim(a)[1], numeric(1))) + 2L * pad
  canvas <- array(as.raw(127L), dim = c(w + sw, h, 3L))
  if (!is.raw(mat)) canvas <- array(if (max(mat, na.rm = TRUE) <= 1) 0.5 else 127, dim = c(w + sw, h, 3L))
  canvas[seq_len(w), seq_len(h), ] <- mat[, , 1:3]
  y <- pad
  sb <- matrix(numeric(0), ncol = 4)
  for (i in seq_along(crops)) {
    a <- crops[[i]]
    x0 <- w + pad
    canvas[x0 + seq_len(dim(a)[1]), y + seq_len(dim(a)[2]), ] <- a
    sb <- rbind(sb, obj[[i]] + c(x0, y, x0, y))
    y <- y + dim(a)[2] + pad
  }
  list(mat = canvas, boxes = sb, width = w)
}

# SAM 3 runner. `prompt` is a short English noun phrase ("capsule", "green leaf");
# `boxes` are exemplars on this image (positive and/or negative, see .sam3_exemplars());
# `points` / `negative_points` are clicks on objects to find (or to exclude), turned into
# exemplar boxes by SAM 2.1; `memory` holds exemplar crops from earlier images (see
# .sam3_memory_add()). With exemplars only, the text "visual" is used, as in Meta's
# reference code. With no prompt at all in an interactive session, the user clicks the
# exemplars (as with PerSAM). Returns the list returned by .run_persam() (boxes, counts,
# summary, contours, labels, mask), plus `presence`, `timing` and `exemplar_boxes` (the
# exemplar boxes used on this image, image pixels). `double_click` turns on the double-click
# mode of the interactive drawing (NULL: options(pliman.sam3_double_click), see
# .sam3_double_click()).
.run_sam3 <- function(mat,
                      prompt = NULL,
                      boxes = NULL,
                      box_labels = NULL,
                      points = NULL,
                      negative_points = NULL,
                      memory = NULL,
                      double_click = NULL,
                      conf_threshold = NULL,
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
                      dir = pliman_model_dir(),
                      variant = c("sam3", "efficientsam3")) {
  engine <- match.arg(engine)
  sam_device <- match.arg(sam_device)
  variant <- match.arg(variant)
  disp <- .sam3_display_name(variant)
  if (is.null(conf_threshold)) conf_threshold <- .sam3_default_conf(variant)
  dir <- pliman_model_dir(dir)
  ex <- .sam3_exemplars(boxes, box_labels)
  has_text <- is.character(prompt) && length(prompt) >= 1L && nzchar(trimws(prompt[1])) &&
    !identical(tolower(trimws(prompt[1])), "exemplar")
  has_memory <- is.list(memory) && length(memory) > 0L
  pts <- .sam3_parse_points(points)
  if (!has_text && nrow(ex$boxes) == 0L && nrow(pts) == 0L && !has_memory) {
    if (!base::interactive()) {
      cli::cli_abort("{disp} needs a text {.arg prompt} (e.g. {.val capsule}), exemplar clicks or exemplar {.arg boxes}.")
    }
    # the vision encoder does not depend on the exemplars: it starts in a background session
    # now, while they are marked, instead of after <Esc>
    if (.sam3_pf_early(mat, variant = variant, engine = engine, sam_device = sam_device,
                       device_id = device_id, dir = dir, verbose = verbose)) {
      on.exit(.sam3_pf_stop(), add = TRUE)
    }
    dbl <- .sam3_double_click(double_click)
    cli::cli_alert_info(paste0(if (dbl) {
      "Mark 1 or more exemplar object(s): double-click an object to mark it with a point, or click 2 opposite corners to draw a box around it"
    } else {
      "Draw a box around 1 or more exemplar object(s): click 2 opposite corners per box, or click the same spot twice to mark an object with a point"
    }, ". Press <Esc> or right-click when finished."))
    plot(as_image(mat))
    drawn <- .sam3_draw_boxes(dim(mat)[1], dim(mat)[2], verbose = verbose, points = dbl)
    drawn_pts <- attr(drawn, "points")
    if (nrow(drawn) == 0L && NROW(drawn_pts) == 0L) cli::cli_abort("No exemplar box drawn.")
    if (nrow(drawn) > 0L) {
      ex$boxes <- rbind(ex$boxes, as.matrix(drawn[, c("xmin", "ymin", "xmax", "ymax")]))
      ex$labels <- c(ex$labels, rep(1L, nrow(drawn)))
    }
    if (NROW(drawn_pts) > 0L) pts <- rbind(pts, unname(drawn_pts))
  }
  # clicks -> exemplar boxes (native tracker clicks on SAM 3 when present, else SAM 2.1)
  sam2_args <- list(threads = threads, engine = engine, sam_device = sam_device,
                    device_id = device_id, verbose = verbose, dir = dir, variant = variant)
  if (nrow(pts) > 0L) {
    pb <- do.call(.sam3_points_to_boxes, c(list(mat = mat, points = pts), sam2_args))$boxes
    if (nrow(pb) == 0L) cli::cli_alert_warning("{disp}: no object found under the click(s).")
    ex$boxes <- rbind(ex$boxes, as.matrix(pb))
    ex$labels <- c(ex$labels, rep(1L, nrow(pb)))
  }
  npts <- .sam3_parse_points(negative_points)
  if (nrow(npts) > 0L) {
    nb <- do.call(.sam3_points_to_boxes, c(list(mat = mat, points = npts), sam2_args))$boxes
    ex$boxes <- rbind(ex$boxes, as.matrix(nb))
    ex$labels <- c(ex$labels, rep(0L, nrow(nb)))
  }
  if (!has_text && nrow(ex$boxes) == 0L && !has_memory) {
    cli::cli_abort("{disp} needs a text {.arg prompt} (e.g. {.val capsule}), exemplar clicks or exemplar {.arg boxes}.")
  }
  exemplar_boxes <- if (nrow(ex$boxes) > 0L) {
    data.frame(xmin = ex$boxes[, 1], ymin = ex$boxes[, 2], xmax = ex$boxes[, 3], ymax = ex$boxes[, 4],
               positive = ex$labels == 1L, row.names = NULL)
  } else NULL
  text <- if (has_text) trimws(prompt[1]) else "visual"
  if (is.null(label)) label <- if (has_text) text else "object"

  dev <- .sam3_device(switch(sam_device, "cpu" = FALSE, "gpu" = TRUE, "auto" = (engine == "gpu")), variant)
  prec <- .sam3_precision(variant, dev)
  # the precision asked for in options(pliman.sam3_precision / pliman.efficientsam3_precision);
  # if it cannot be downloaded (offline), the other precision already in `dir` is used
  files <- .resolve_sam3_files(dir, strict = TRUE, variant = variant, precision = prec)
  if (is.null(files)) {
    other <- .resolve_sam3_files(dir, variant = variant, precision = prec)
    dl <- tryCatch(.sam3_download(dir = dir, verbose = verbose, variant = variant, precision = prec),
                   error = function(e) if (is.null(other)) stop(e) else e)
    files <- .resolve_sam3_files(dir, strict = TRUE, variant = variant, precision = prec)
    if (is.null(files)) {
      files <- other
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("{disp} {.val {prec}} graphs unavailable ({conditionMessage(dl)}); using the ones in {.path {dir}}.")
      }
    }
  }
  if (identical(variant, "sam3")) files <- .sam3_refresh(files, dir = dir, verbose = verbose)
  tok <- .sam3_tokenize(text, dir = dir, variant = variant)

  # exemplars from earlier images: strip of crops to the right of this image
  crop_w <- NULL
  if (has_memory) {
    cv <- .sam3_canvas(mat, memory)
    crop_w <- cv$width
    mat <- cv$mat
    ex$boxes <- rbind(ex$boxes, cv$boxes)
    ex$labels <- c(ex$labels, rep(1L, nrow(cv$boxes)))
  }

  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  size <- as.integer(getOption("pliman.sam3_size", 1008L))
  sam_tensor <- .preprocess_nchw(mat, target_size = size,
                                mean = c(0.5, 0.5, 0.5), std = c(0.5, 0.5, 0.5),
                                letterbox = FALSE)

  want_gpu <- !identical(dev, "cpu")
  # graphs for the CPU when the GPU cannot be used after all: int8 if present, unless the
  # user chose a precision
  cpu_files <- function() {
    if (identical(variant, "efficientsam3") || !.sam3_precision_auto()) return(files)
    f <- .resolve_sam3_files(dir, strict = TRUE, variant = variant, precision = "int8")
    if (is.null(f)) files else f
  }
  if (isTRUE(want_gpu) && identical(attr(files, "precision"), "int8")) {
    want_gpu <- FALSE
    .warn_once("sam3_int8_cpu", c("i" = "{disp} INT8 graphs run on the CPU (set {.code options(pliman.sam3_precision = \"fp16\")} or {.val fp32} for the GPU)."))
  }
  # GPU memory and exclusive stage switching.
  # Full SAM 3 needs ~3.5 GB for the vision encoder (decoder ~1.16 GB): cards just above
  # that use exclusive stage switching (low_vram), smaller ones the CPU. EfficientSAM3 FP32 vision + decoder
  # together use ~1.95 GB and stay cached on GPU with low_vram = FALSE and text on CPU (~0 MB).
  # features from the background encoder of yolo_dataset_export() (utils_sam3_prefetch.R):
  # the vision session is then never created in this process, so there is no VRAM to check
  pf_hit <- !identical(variant, "efficientsam3") && .sam3_pf_ensure(sam_tensor, size, files$vision)
  # features already cached (a re-run on the same image): the vision encoder does not run,
  # so no GPU memory is reserved for it; reserving it released the decoder and click
  # sessions on every call of a 4 GB card (fp32: 2.7 s per decoder run instead of 0.7 s)
  if (!pf_hit && !identical(variant, "efficientsam3")) {
    pf_hit <- isTRUE(tryCatch(sam3_vision_cached_cpp(sam_tensor, size, size, files$vision),
                              error = function(e) FALSE))
  }
  # the background encoder does not start a new photo while the decoder runs here
  # (after .sam3_pf_ensure(), which may itself wait for a prefetch job)
  if (.sam3_pf_busy(TRUE)) on.exit(.sam3_pf_busy(FALSE), add = TRUE)
  vr <- NULL
  if (!pf_hit && isTRUE(want_gpu) && .Platform$OS.type == "windows") {
    vis_norm <- normalizePath(files$vision, winslash = "/", mustWork = FALSE)
    dec_norm <- normalizePath(files$decoder, winslash = "/", mustWork = FALSE)
    already_hot <- FALSE
    if (identical(variant, "efficientsam3")) {
      sess <- tryCatch(onnx_session_info_cpp(), error = function(e) NULL)
      if (!is.null(sess) && is.data.frame(sess) && nrow(sess) > 0L &&
          all(c("model", "gpu") %in% names(sess))) {
        sm <- tolower(normalizePath(sess$model, winslash = "/", mustWork = FALSE))
        is_g <- !is.na(sess$gpu) & as.logical(sess$gpu)
        already_hot <- any(is_g & sm == tolower(vis_norm)) && any(is_g & sm == tolower(dec_norm))
      }
    }
    if (!isTRUE(already_hot)) {
      need_mb <- .sam3_vram_need_mb(files$vision, size, variant = variant, device = dev)
      vr <- tryCatch(onnx_reserve_vram_cpp(vis_norm, need_mb, as.integer(device_id)),
                     error = function(e) NULL)
      if (!is.null(vr) && isTRUE(verbose) && vr$evicted > 0) {
        cli::cli_alert_info("Released {vr$evicted} cached GPU session{?s} to make room for {disp}.")
      }
      if (!is.null(vr) && !isTRUE(vr$keep_cached) && is.finite(vr$budget_mb) &&
          vr$budget_mb - vr$usage_mb < need_mb) {
        want_gpu <- FALSE
        files <- cpu_files()
        .warn_once(paste0(variant, "_vram_cpu"), c(
          "!" = "Not enough GPU memory for the {disp} vision encoder ({round(vr$budget_mb - vr$usage_mb)} MB free, ~{round(need_mb)} MB needed): running on the CPU to avoid a GPU reset.",
          "i" = paste0("Set {.code options(pliman.", variant, "_vram_mb = ...)} to change the estimate.")
        ))
      }
    }
  }
  if (identical(variant, "efficientsam3")) {
    low_vram_opt <- getOption("pliman.efficientsam3_low_vram", NULL)
    low_vram <- if (!is.null(low_vram_opt)) isTRUE(low_vram_opt) else FALSE
    text_use_gpu <- isTRUE(want_gpu) && isTRUE(getOption("pliman.efficientsam3_text_gpu", FALSE))
  } else {
    low_vram_opt <- getOption("pliman.sam3_low_vram", NULL)
    low_vram <- if (!is.null(low_vram_opt)) {
      isTRUE(low_vram_opt)
    } else {
      isTRUE(want_gpu) && .sam3_low_vram(vr, dev, files)
    }
    # the text encoder runs once per prompt (~2 s on the CPU) and would fill a small GPU
    small_gpu <- !is.null(vr) && is.finite(vr$budget_mb) && vr$budget_mb < 4800
    if (pf_hit) {
      # the background session holds the encoder on the same card
      low_vram <- isTRUE(low_vram_opt)
      small_gpu <- TRUE
    }
    text_use_gpu <- isTRUE(want_gpu) && !isTRUE(low_vram) && !small_gpu
    if (!is.null(getOption("pliman.sam3_text_gpu", NULL))) {
      text_use_gpu <- isTRUE(want_gpu) && isTRUE(getOption("pliman.sam3_text_gpu"))
    }
  }
  run <- function(gpu, t_gpu = text_use_gpu, lv = low_vram) {
    run_sam3_cpp(
      tensor_vec = sam_tensor,
      img_h = size,
      img_w = size,
      orig_w = as.double(orig_w),
      orig_h = as.double(orig_h),
      vision_path = files$vision,
      text_path = files$text,
      decoder_path = files$decoder,
      lib_path = .sam3_lib(if (gpu) dev else "cpu"),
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
      device_id = as.integer(device_id),
      text_use_gpu = isTRUE(t_gpu),
      low_vram = isTRUE(lv)
    )
  }
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "{disp}: {.val {text}}{if (nrow(ex$boxes) > 0L) paste0(' + ', nrow(ex$boxes), ' exemplar box(es)') else ''} [{if (isTRUE(want_gpu)) 'GPU' else 'CPU'}]...",
      msg_done = "{disp} inference complete"
    )
  }
  # A GPU run can also "succeed" with empty outputs (device reset, exhausted memory); the
  # C++ code turns that into an error, so it is never reported as "no object found".
  res <- tryCatch(run(isTRUE(want_gpu)), error = function(e) {
    if (!isTRUE(want_gpu)) stop(e)
    msg <- conditionMessage(e)
    cli::cli_alert_warning("{disp} on the GPU failed ({msg}); repeating on the CPU.")
    .sam3_gpu_failed(msg, dev)
    want_gpu <<- FALSE
    files <<- cpu_files()
    run(FALSE, t_gpu = FALSE, lv = FALSE)
  })
  if (isTRUE(want_gpu) && identical(dev, "cuda")) .sam3_check_cuda(files$decoder)
  if (isTRUE(verbose)) cli::cli_progress_done()
  if (!is.null(crop_w) && length(res$scores) > 0L) {
    # drop what was found on the exemplar strip
    cx <- (res$boxes[, 1] + res$boxes[, 3]) / 2
    keep <- which(cx < crop_w)
    res$boxes <- res$boxes[keep, , drop = FALSE]
    res$boxes[, 3] <- pmin(res$boxes[, 3], crop_w)
    res$scores <- res$scores[keep]
    if (length(res$masks) > 0L) res$masks <- res$masks[keep]
  }
  out <- .sam3_result(res, orig_w, orig_h, label = label, mask = mask, threshold = threshold,
                      fill_hull = fill_hull, filter = filter, erode = erode, dilate = dilate,
                      opening = opening, closing = closing, min_area = min_area, crop_w = crop_w)
  out$exemplar_boxes <- exemplar_boxes
  out
}

# Converts the output of run_sam3_cpp() to the structure returned by .run_persam().
# `crop_w`: the image is the first `crop_w` columns of a wider canvas (exemplar strip);
# the label image and the masks are cut back to it.
.sam3_result <- function(res, orig_w, orig_h, label = "object", mask = TRUE, threshold = 0.5,
                         fill_hull = TRUE, filter = 0, erode = 0, dilate = 0, opening = 0,
                         closing = 0, min_area = 0, crop_w = NULL) {
  out_w <- if (is.null(crop_w)) orig_w else crop_w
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
    mask = matrix(FALSE, nrow = out_w, ncol = orig_h),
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
  if (!is.null(crop_w)) lbl <- lbl[seq_len(crop_w), , drop = FALSE]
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
.run_sam3_multi <- function(mat, prompts, ..., cross_iou = getOption("pliman.sam3_cross_iou", 0.7),
                            variant = c("sam3", "efficientsam3")) {
  variant <- match.arg(variant)
  prompts <- unlist(strsplit(as.character(prompts), "[,;]"))
  prompts <- unique(trimws(prompts[nzchar(trimws(prompts))]))
  if (length(prompts) <= 1L) return(.run_sam3(mat, prompt = prompts, ..., variant = variant))
  parts <- lapply(prompts, function(p) .run_sam3(mat, prompt = p, label = p, ..., variant = variant))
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

# Splits a SAM 3 exemplar prompt into boxes and clicks: a data frame with xmin, ymin, xmax,
# ymax (optionally `positive`), a 4-column matrix or c(xmin, ymin, xmax, ymax) are boxes;
# c(x, y), a 2-column matrix or a data frame with x and y are clicks.
.sam3_split_prompt <- function(prompt) {
  out <- list(boxes = NULL, points = NULL)
  if (is.null(prompt) || is.character(prompt)) return(out)
  if (is.data.frame(prompt) && all(c("xmin", "ymin", "xmax", "ymax") %in% names(prompt))) {
    out$boxes <- prompt
  } else if (is.matrix(prompt) && ncol(prompt) == 4L) {
    out$boxes <- prompt
  } else if (is.numeric(prompt) && !is.matrix(prompt) && length(prompt) == 4L) {
    out$boxes <- matrix(prompt, ncol = 4)
  } else {
    out$points <- prompt
  }
  out
}

# image_detect_dl(model = "sam3" / "efficientsam3"): boxes of every instance of the
# text concept(s) and/or of the exemplars, in the data frame returned by image_detect_dl().
.detect_sam3 <- function(mat, text = NULL, prompt = NULL, negative_points = NULL, memory = NULL,
                         conf_threshold = NULL, iou_threshold = 0.7, max_det = 0, threads = 0,
                         engine = "cpu", device_id = -1, plot = TRUE, verbose = TRUE,
                         dir = pliman_model_dir(), pad = 0, rainbow = TRUE, col = NULL, lwd = 2,
                         cex = 1.5, badge_pad = 1, show_text = TRUE, show_conf = TRUE,
                         show_class = TRUE, show_id = FALSE, show_box = TRUE, show_point = FALSE,
                         point_size = 1, point_pch = 16, point_col = NULL, badge = TRUE,
                         return_features = FALSE, feature_model = "yolo", plot_features = FALSE,
                         variant = c("sam3", "efficientsam3")) {
  variant <- match.arg(variant)
  if (is.null(conf_threshold)) conf_threshold <- .sam3_default_conf(variant)
  sp <- .sam3_split_prompt(prompt)
  args <- list(mat = mat, boxes = sp$boxes, points = sp$points, negative_points = negative_points,
               memory = memory, conf_threshold = conf_threshold, iou_threshold = iou_threshold,
               max_objects = if (is.null(max_det) || max_det <= 0) NULL else max_det,
               mask = FALSE, threads = threads, engine = engine, device_id = device_id,
               verbose = verbose, dir = dir, variant = variant)
  res <- if (is.character(text) && is.null(sp$boxes) && is.null(sp$points) && is.null(memory)) {
    do.call(.run_sam3_multi, c(list(prompts = text), args[-1L], list(mat = mat)))
  } else {
    do.call(.run_sam3, c(args, list(prompt = if (is.character(text)) text[1] else NULL)))
  }
  bx <- res$boxes
  df_boxes <- if (is.null(bx) || nrow(bx) == 0L) {
    data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0), xmax = numeric(0),
               ymax = numeric(0), class = character(0), label = character(0), score = numeric(0),
               stringsAsFactors = FALSE)
  } else {
    data.frame(id = seq_len(nrow(bx)), xmin = bx$xmin, ymin = bx$ymin, xmax = bx$xmax, ymax = bx$ymax,
               class = as.character(bx$label), label = as.character(bx$label),
               score = round(as.numeric(bx$score), 4), stringsAsFactors = FALSE)
  }
  if (!is.null(pad) && any(pad != 0) && nrow(df_boxes) > 0L) {
    dims <- dim(mat)
    df_boxes <- .apply_box_padding(df_boxes, pad = pad, orig_w = dims[1], orig_h = dims[2])
  }
  if (isTRUE(verbose)) {
    if (nrow(df_boxes) > 0L) {
      cli::cli_alert_success(paste0("pliman detected {.bold ", .format_detection_summary(df_boxes$class), "} in the image."))
    } else {
      cli::cli_alert_info("No objects detected above confidence threshold.")
    }
  }
  if (isTRUE(plot)) {
    plot(as_image(mat))
    if (nrow(df_boxes) > 0L) {
      pal <- .get_class_palette(labels = df_boxes$label, rainbow = rainbow, user_col = col)
      .plot_yolo_bboxes(boxes = df_boxes, palette_colors = pal, lwd = lwd, cex = cex, pad = 0,
                        badge_pad = badge_pad, show_text = show_text, show_conf = show_conf,
                        show_class = show_class, show_id = show_id, show_box = show_box,
                        show_point = show_point, point_size = point_size, point_pch = point_pch,
                        point_col = point_col, badge = badge)
    }
  }
  df_boxes <- .attach_features(df_boxes, mat = mat, boxes = df_boxes,
                               return_features = return_features, feature_model = feature_model,
                               plot_features = plot_features, verbose = verbose, dir = dir)
  attr(df_boxes, "exemplar_boxes") <- res$exemplar_boxes
  df_boxes
}
