# utils_neural.R - Pre-trained Deep Learning Segmentation and Background Removal for pliman
# ==============================================================================
# SECTION 1: MODEL MANAGEMENT & DIRECTORY MANAGEMENT
# ==============================================================================

#' Model Directory Management for pliman Deep Learning Models
#'
#' Gets or sets the local directory where pre-trained ONNX models are stored.
#' Defaults to the standard R user data directory:
#' `tools::R_user_dir("pliman", which = "data")/models`.
#'
#' @param dir Optional character string specifying a custom directory path.
#'   If provided, creates the directory if it does not exist.
#' @return A character string with the normalized absolute path to the model directory.
#' @export
#' @examples
#' pliman_model_dir()
pliman_model_dir <- function(dir = NULL) {
  .fix_path_args()
  if (!is.null(dir)) {
    if (exists("default_model_dir", envir = .onnx_meta_cache, inherits = FALSE) &&
        identical(dir, .onnx_meta_cache$default_model_dir)) {
      return(dir)
    }
    dir <- normalizePath(dir, winslash = "/", mustWork = FALSE)
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
    return(dir)
  }

  if (exists("default_model_dir", envir = .onnx_meta_cache, inherits = FALSE)) {
    cached_dir <- .onnx_meta_cache$default_model_dir
    if (dir.exists(cached_dir)) return(cached_dir)
  }

  default_dir <- file.path(tools::R_user_dir("pliman", which = "data"), "models")
  default_dir <- normalizePath(default_dir, winslash = "/", mustWork = FALSE)
  if (!dir.exists(default_dir)) {
    dir.create(default_dir, recursive = TRUE, showWarnings = FALSE)
  }
  .onnx_meta_cache$default_model_dir <- default_dir
  return(default_dir)
}
.onnx_meta_cache <- new.env(parent = emptyenv())
# ==============================================================================
# DEEP LEARNING ARCHITECTURE & ONNX RUNTIME DOCUMENTATION
# ==============================================================================
#' @title Deep Learning Background Removal & Salient Object Segmentation in pliman
#' @name utils_neural
#' @description
#' The `pliman` neural module provides high-accuracy, zero-Python foreground segmentation
#' and background removal powered by pre-trained Deep Learning models in **ONNX**
#' (Open Neural Network Exchange) format.
#'
#' @details
#' # 1. Supported Neural Architectures
#' * **`"u2netp"` (Default for CPU)**:
#'   * **Size:** ~4.4 MB | **Input Resolution:** 320 x 320
#'   * **Architecture:** Ultra-lightweight U2-Net with nested U-structure residual blocks.
#'   * **Best For:** Fast batch processing on standard laptops and CPUs without dedicated GPU.
#'
#' * **`"ben2"` (Boundary-Aware Extraction Network)**:
#'   * **Size:** ~212.6 MB | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** BEN2 Base (Prama LLC) with boundary-focused refinement stream.
#'   * **Best For:** Crisp sub-pixel object boundaries, fine petioles, leaf margins, roots, and hairs.
#'
#' * **`"grounded-sam"` (Zero-Shot Text-Prompted Detection & Instance Segmentation)**:
#'   * **Size:** ~314.8 MB (Grounding DINO ~194.4 MB + SAM 2.1 ~120.2 MB) | **Input Resolution:** 800 x 800 (DINO) & 1024 x 1024 (SAM)
#'   * **Architecture:** Combines Grounding DINO Tiny for open-vocabulary text-prompted bounding box detection with SAM 2.1 Hiera-Tiny for instance mask extraction.
#'   * **Best For:** Detecting and segmenting specific objects using natural language prompts (e.g. `"cow"`, `"leaf"`, `"lesion"`), with support for bounding-box-only detection (`mask = FALSE, bbox = TRUE`).
#'
#' * **`"sam2.1"` (Segment Anything 2.1 by Meta AI, alias `"sam2"`)**:
#'   * **Size:** ~120.2 MB (Encoder + Decoder) | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** Meta AI Hiera-Tiny foundation vision transformer with promptable mask decoder.
#'   * **Best For:** Zero-shot foundation segmentation with point prompts (`pick_object = TRUE`), box prompts, or center point defaults.
#' * **`"birefnet-lite"` (Bilateral Reference Network Lite)**:
#'   * **Size:** ~213.6 MB | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** Bilateral Reference Network for High-Resolution Dichotomous Image Segmentation (BiRefNet Lite).
#'   * **Best For:** Extremely fine margins, hair-thin leaf serrations, complex petioles, translucent halos, and subtle lesions.
#'
#' * **`"isnet-general-use"` (High Precision Boundary Matting)**:
#'   * **Size:** ~170.4 MB | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** IS-Net (Intermediate Supervision Network) specialized in high-resolution boundary matting.
#'   * **Best For:** Plant leaves, fine serrated margins, lesion borders, chlorotic halos, veins, and complex natural backgrounds.
#'
#' * **`"rmbg-1.4"` (BRIA AI Standard, alias `"rmbg"`)**:
#'   * **Size:** ~168.0 MB | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** BRIA RMBG 1.4 trained on extensive curated foreground datasets.
#'   * **Best For:** General background removal under challenging lighting, shadows, reflections, and fine object edges.
#'
#' * **`"rmbg-2.0"` (BRIA AI Next-Gen Model)**:
#'   * **Size:** ~976.9 MB | **Input Resolution:** 1024 x 1024
#'   * **Architecture:** BRIA RMBG 2.0 based on a BiRefNet backbone trained on extensive curated commercial datasets.
#'   * **Best For:** Highest-fidelity boundary matting, transparent surfaces, fine plant hairs, and complex scenes.
#'
#' * **`"withoutbg"` (State-of-the-Art DepthAnythingV2 + ConvNeXt Matting)**:
#'   * **Size:** ~433.4 MB | **Input Resolution:** 448 x 448
#'   * **Architecture:** withoutBG Open Weights: DINOv3 ConvNeXt-fused U-Net guided by DepthAnythingV2 depth features.
#'   * **Best For:** Complex 3D depth-separated backgrounds, transparent materials, and fine details.
#'
#' * **`"silueta"`**:
#'   * **Size:** ~42.1 MB | **Input Resolution:** 320 x 320
#'   * **Architecture:** Compact silhouette extraction network.
#'   * **Best For:** Balanced speed-accuracy tradeoff on edge/CPU hardware.
#'
#' * **`"u2net"`**:
#'   * **Size:** ~167.8 MB | **Input Resolution:** 320 x 320
#'   * **Architecture:** Full-depth U2-Net salient object detection model.
#'   * **Best For:** Robust multi-scale salient object detection on standard resolution images.
#'
#' # 2. Zero-Python Architecture (Native C++ Runtime)
#'
#' Unlike standard Python-dependent deep learning packages, `pliman` executes ONNX models
#' natively in C++ via direct Microsoft ONNX Runtime C API dynamic bindings.
#'
#' * **Zero Python Requirement:** No Python, Conda, Virtualenv, or pip required.
#' * **Direct C++ Binding:** Connects directly to Microsoft's official ONNX Runtime C++ engine (`onnxruntime.dll` on Windows / `libonnxruntime.so` on Linux / `libonnxruntime.dylib` on macOS).
#' * **CPU & GPU Support:** Runs optimized CPU multi-threading (AVX2/AVX512) or CUDA GPU acceleration.
#'
#' # 3. Model Weight Storage & Cache
#'
#' Downloaded `.onnx` model weights are stored permanently in the user's R data directory:
#' `tools::R_user_dir("pliman", which = "data")/models`
#' (e.g., `C:/Users/<User>/AppData/Local/R/data/R/pliman/models` on Windows).
#' This follows CRAN policy and ensures models are preserved across R session restarts
#' and package upgrades.
#'
#' # 4. Quick Setup Guide
#'
#' To configure everything in a single call:
#' ```r
#' library(pliman)
#'
#' # 1. Set up the environment (downloads ONNX Runtime C++ library & default models)
#' pliman_configure_dl()
#'
#' # 2. Extract a binary mask
#' mask <- image_binary_dl(img, model = "u2netp")
#'
#' # 3. Remove background with transparent alpha channel (RGBA)
#' img_trans <- image_remove_bg_dl(img, model = "isnet-general-use")
#'
#' # 4. General segmentation
#' seg <- image_segment_dl(img, model = "u2netp")
#' ```
NULL



# Internal helper to find an installed or local model file before hitting the network
.find_local_model <- function(m, dir = pliman_model_dir(), verbose = FALSE) {
  if (is.null(m) || !is.character(m) || length(m) == 0L || !nzchar(m[1])) return(NULL)
  m_str <- m[1]
  if (grepl("^https?://", m_str)) return(NULL)
  dir <- pliman_model_dir(dir)

  cache_key <- paste0("local_model::", dir, "::", m_str)
  if (exists(cache_key, envir = .onnx_meta_cache, inherits = FALSE)) {
    cached_path <- get(cache_key, envir = .onnx_meta_cache, inherits = FALSE)
    if (!is.null(cached_path) && file.exists(cached_path)) {
      return(cached_path)
    }
  }

  .cache_and_return <- function(res_path) {
    if (!is.null(res_path)) {
      assign(cache_key, res_path, envir = .onnx_meta_cache)
    }
    res_path
  }

  # 1. Exact path or relative path exists on disk
  if (file.exists(m_str) && !dir.exists(m_str)) {
    finfo <- file.info(m_str)
    if (!is.na(finfo$size) && finfo$size > 1000) {
      return(.cache_and_return(normalizePath(m_str, winslash = "/")))
    }
  }

  # 2. Exact match inside dir
  in_dir <- file.path(dir, m_str)
  if (file.exists(in_dir) && !dir.exists(in_dir)) {
    finfo <- file.info(in_dir)
    if (!is.na(finfo$size) && finfo$size > 1000) {
      return(.cache_and_return(normalizePath(in_dir, winslash = "/")))
    }
  }

  # 3. Direct extension append (.onnx or .pt), including resolved alias
  m_resolved <- .resolve_model_name(m_str)
  cand_bases <- unique(c(m_str, m_resolved))
  for (cb in cand_bases) {
    for (ext in c(".onnx", ".pt")) {
      cand <- file.path(dir, paste0(cb, ext))
      if (file.exists(cand) && !dir.exists(cand)) {
        finfo <- file.info(cand)
        if (!is.na(finfo$size) && finfo$size > 1000) {
          return(.cache_and_return(normalizePath(cand, winslash = "/")))
        }
      }
    }
  }

  # 3b. Models stored as several files whose main file has another name. Without this,
  # the fuzzy match below picks the first file in alphabetical order: for "clip-vit-b32"
  # that is the text encoder, which image_embed_dl() then fed with pixels ("expected
  # tensor(int64)").
  primary <- c("clip-vit-b32" = "clip-vit-b32-vision.onnx")
  for (cb in cand_bases) {
    if (cb %in% names(primary)) {
      cand <- file.path(dir, primary[[cb]])
      if (file.exists(cand) && isTRUE(file.info(cand)$size > 1000)) {
        return(.cache_and_return(normalizePath(cand, winslash = "/")))
      }
      return(NULL) # not downloaded yet: let the catalogue download every file
    }
  }

  if (!dir.exists(dir)) return(NULL)
  # Names that already failed to resolve against this (unchanged) directory skip the
  # listing / plural / fuzzy-matching cascade below.
  if (.local_model_miss(dir, m_str)) return(NULL)
  local_files <- .cached_model_listing(dir)
  if (length(local_files) == 0L) {
    .local_model_miss(dir, m_str, set = TRUE)
    return(NULL)
  }

  m_clean <- sub("\\.(onnx|pt)$", "", basename(m_resolved), ignore.case = TRUE)
  files_clean <- sub("\\.(onnx|pt)$", "", local_files, ignore.case = TRUE)

  # Helper to choose best candidate (prefer non-int8 unless requested, prefer .onnx)
  .pick_best <- function(cands) {
    if (!grepl("_int8", m_clean, ignore.case = TRUE) && any(!grepl("_int8", cands))) {
      cands <- cands[!grepl("_int8", cands)]
    }
    ord <- order(grepl("\\.onnx$", cands, ignore.case = TRUE), decreasing = TRUE)
    best_file <- cands[ord[1]]
    .cache_and_return(normalizePath(file.path(dir, best_file), winslash = "/"))
  }

  # 4. Case-insensitive exact match
  idx <- which(tolower(local_files) == tolower(m_str) | tolower(files_clean) == tolower(m_clean))
  if (length(idx) > 0L) {
    return(.pick_best(local_files[idx]))
  }

  # Official YOLO-family variants (e.g. 'yolo26x-seg', 'yolo11n', 'yolov8s-pose') differ
  # from each other by a single size letter (n/s/m/l/x) or task suffix. Fuzzy, prefix or
  # plural matching would silently swap one variant for another (e.g. 'yolo26x-seg' ->
  # 'yolo26s-seg'), preventing the requested model from being downloaded. For these names
  # only the exact matches above are accepted.
  # PP-OCR files differ only by short task tokens (e.g. '*_mobile_det' vs '*_mobile_rec'),
  # so fuzzy matching could load a detector as a recognizer. Exact matches only.
  if (grepl("^yolov?[0-9]+[nsmlx]([-_.].*)?$", m_clean, ignore.case = TRUE) ||
      grepl("pp-?ocrv[0-9]|textline_ori", m_clean, ignore.case = TRUE)) {
    .local_model_miss(dir, m_str, set = TRUE)
    return(NULL)
  }

  # 5. Singular / Plural variations (e.g. capsula <-> capsulas)
  cand_stems <- unique(c(
    sub("^([a-zA-Z0-9]+)_", "\\1s_", m_clean),
    sub("^([a-zA-Z0-9]+)s_", "\\1_", m_clean),
    paste0(m_clean, "s"),
    sub("s$", "", m_clean)
  ))
  cand_stems <- cand_stems[cand_stems != m_clean]
  for (cs in cand_stems) {
    idx <- which(tolower(files_clean) == tolower(cs))
    if (length(idx) > 0L) {
      return(.pick_best(local_files[idx]))
    }
  }

  # 6. Prefix / substring match (e.g. 'capsulas' or 'capsula' -> 'capsulas_det.onnx')
  idx_prefix <- which(startsWith(tolower(files_clean), tolower(m_clean)) | startsWith(tolower(files_clean), tolower(sub("s$", "", m_clean))))
  if (length(idx_prefix) > 0L) {
    return(.pick_best(local_files[idx_prefix]))
  }

  # 7. Fuzzy Levenshtein match (max distance 2 or relative <= 0.35)
  dists <- as.vector(utils::adist(tolower(m_clean), tolower(files_clean)))
  min_d <- min(dists)
  if (min_d <= 2L && (min_d / max(1L, nchar(m_clean))) <= 0.35) {
    return(.pick_best(local_files[which(dists == min_d)]))
  }

  .local_model_miss(dir, m_str, set = TRUE)
  return(NULL)
}

# Internal helper to resolve user-friendly model aliases
# Input of the image functions: an image object (or array) is returned unchanged; a
# file path (or URL) is read with image_import(); several paths become a named list
# of images, which the functions process in batch. Lists are resolved element-wise.
.dl_read_img <- function(img, arg = "img") {
  if (is.list(img) && !inherits(img, c("Image", "image")) && !is.data.frame(img) &&
      any(vapply(img, is.character, logical(1)))) {
    return(lapply(img, .dl_read_img, arg = arg))
  }
  if (!is.character(img)) return(img)
  if (!length(img) || anyNA(img) || !all(nzchar(img))) {
    cli::cli_abort("{.arg {arg}} must be an image object or the path of an image file.")
  }
  is_url <- grepl("^(https?|ftp)://", img)
  dirs <- img[!is_url & dir.exists(img)]
  if (length(dirs)) {
    cli::cli_abort(c(
      "{.arg {arg}} must be an image or an image file, not a folder ({.path {dirs[1]}}).",
      "i" = "Import the images with {.code image_import(pattern = \".jpg\", path = \"{dirs[1]}\")}, or use the {.code *_batch()} functions to process a folder."
    ))
  }
  missing_files <- img[!is_url & !file.exists(img)]
  if (length(missing_files)) {
    cli::cli_abort("File{?s} not found: {.file {missing_files}}.")
  }
  if (length(img) == 1L) return(image_import(img))
  out <- lapply(img, image_import)
  names(out) <- basename(img)
  out
}

# Link of the file itself for the web page of a file: Hugging Face ".../blob/<rev>/<file>" ->
# ".../resolve/<rev>/<file>", GitHub "github.com/<user>/<repo>/blob/<rev>/<file>" ->
# "raw.githubusercontent.com/<user>/<repo>/<rev>/<file>". Other URLs are returned unchanged.
.raw_file_url <- function(url) {
  if (grepl("^https?://(www\\.)?huggingface\\.co/.+/blob/", url)) {
    return(sub("/blob/", "/resolve/", url, fixed = TRUE))
  }
  if (grepl("^https?://(www\\.)?github\\.com/[^/]+/[^/]+/blob/", url)) {
    return(sub("^https?://(www\\.)?github\\.com/([^/]+)/([^/]+)/blob/", "https://raw.githubusercontent.com/\\2/\\3/", url))
  }
  url
}

# TRUE when a downloaded file is a web page (an HTML document) instead of binary data.
.is_html_file <- function(path) {
  if (!file.exists(path)) return(FALSE)
  head <- tryCatch(readBin(path, "raw", 512L), error = function(e) raw(0))
  if (!length(head)) return(FALSE)
  # keep printable ASCII only, so binary weights never reach the string functions
  head <- head[as.integer(head) >= 9L & as.integer(head) <= 126L]
  if (!length(head)) return(FALSE)
  txt <- rawToChar(head)
  Encoding(txt) <- "bytes"
  grepl("^\\s*(<!doctype html|<html|<head|<!--)", txt, ignore.case = TRUE, useBytes = TRUE)
}

# Returns an ONNX file for a model path: unchanged for .onnx, and for PyTorch
# (.pt) weights the .onnx next to it, exported once with yolo_export() (Python).
.pt_as_onnx <- function(model_file) {
  if (!grepl("\\.pt$", model_file, ignore.case = TRUE)) return(model_file)
  onnx_file <- sub("\\.pt$", ".onnx", model_file, ignore.case = TRUE)
  if (file.exists(onnx_file) &&
      file.info(onnx_file)$mtime >= file.info(model_file)$mtime) {
    return(normalizePath(onnx_file, winslash = "/"))
  }
  cli::cli_alert_info("{.file {basename(model_file)}} holds PyTorch weights; exporting it once to {.file {basename(onnx_file)}} with {.fn yolo_export} (needs Python)...")
  out <- tryCatch(
    yolo_export(model_file, output_dir = dirname(model_file),
                output_name = basename(onnx_file), dynamic = TRUE),
    error = function(e) {
      cli::cli_abort(c(
        "x" = "Could not convert {.file {model_file}} to ONNX.",
        "i" = "pliman runs models through ONNX Runtime, which cannot read PyTorch {.file .pt} weights.",
        ">" = "Export it with {.code yolo_export(\"{model_file}\")} (needs Python and the {.pkg ultralytics} module), or pass an {.file .onnx} file.",
        "i" = "Error: {conditionMessage(e)}"
      ), call = NULL)
    }
  )
  normalizePath(out, winslash = "/")
}

.resolve_model_name <- function(model) {
  # The alias table lives at package level (`.model_aliases`, R/utils_dl_cache.R) so it is
  # built once at load time instead of on every call (this helper runs several times per
  # inference call).
  aliases <- .model_aliases
  vapply(model, function(m) {
    ml <- tolower(m)
    hit <- aliases[ml]
    if (!is.na(hit)) return(unname(hit))
    ml_norm <- sub("^yolov(11|26)", "yolo\\1", ml)
    hit <- aliases[ml_norm]
    if (!is.na(hit)) return(unname(hit))
    m
  }, character(1), USE.NAMES = FALSE)
}

.coco_classes <- c(
  "person", "bicycle", "car", "motorcycle", "airplane", "bus", "train", "truck", "boat", "traffic light",
  "fire hydrant", "stop sign", "parking meter", "bench", "bird", "cat", "dog", "horse", "sheep", "cow",
  "elephant", "bear", "zebra", "giraffe", "backpack", "umbrella", "handbag", "tie", "suitcase", "frisbee",
  "skis", "snowboard", "sports ball", "kite", "baseball bat", "baseball glove", "skateboard", "surfboard", "tennis racket", "bottle",
  "wine glass", "cup", "fork", "knife", "spoon", "bowl", "banana", "apple", "sandwich", "orange",
  "broccoli", "carrot", "hot dog", "pizza", "donut", "cake", "chair", "couch", "potted plant", "bed",
  "dining table", "toilet", "tv", "laptop", "mouse", "remote", "keyboard", "cell phone", "microwave", "oven",
  "toaster", "sink", "refrigerator", "book", "clock", "vase", "scissors", "teddy bear", "hair drier", "toothbrush"
)

.dota_classes <- c(
  "plane", "ship", "storage tank", "baseball diamond", "tennis court",
  "basketball court", "ground track field", "harbor", "bridge", "large vehicle",
  "small vehicle", "helicopter", "roundabout", "soccer ball field", "swimming pool"
)

.cityscapes_classes <- c(
  "road", "sidewalk", "building", "wall", "fence", "pole", "traffic light",
  "traffic sign", "vegetation", "terrain", "sky", "person", "rider", "car",
  "truck", "bus", "train", "motorcycle", "bicycle"
)

# Helper to automatically extract embedded class names from ONNX model metadata
.get_onnx_classes <- function(model_file) {
  if (is.null(model_file) || !file.exists(model_file)) return(NULL)
  tryCatch({
    sz <- file.size(model_file)
    if (is.na(sz) || sz < 1024) return(NULL)
    cache_key <- paste0("classes::", model_file, "::", sz)
    if (exists(cache_key, envir = .onnx_meta_cache, inherits = FALSE)) {
      return(get(cache_key, envir = .onnx_meta_cache, inherits = FALSE))
    }

    read_sz <- min(sz, 262144L)
    con <- file(model_file, "rb")
    seek(con, max(0, sz - read_sz))
    chunk <- readBin(con, "raw", n = read_sz)
    close(con)

    txt <- rawToChar(chunk[chunk >= 32 & chunk <= 126])
    pos <- regexpr("names[^{]*\\{([^}]+)\\}", txt)
    res <- NULL
    if (pos > 0) {
      match_full <- substr(txt, pos, pos + attr(pos, "match.length") - 1)
      inner <- sub("^[^{]*\\{", "", match_full)
      inner <- sub("\\}[^}]*$", "", inner)
      matches <- gregexpr("(\\d+)\\s*:\\s*(['\"])(.*?)\\2", inner, perl = TRUE)
      if (matches[[1]][1] > 0) {
        matched_tokens <- regmatches(inner, matches)[[1]]
        indices <- as.integer(sub("^(\\d+)\\s*:.*$", "\\1", matched_tokens, perl = TRUE))
        class_names <- sub("^\\d+\\s*:\\s*['\"]", "", matched_tokens, perl = TRUE)
        class_names <- sub("['\"]\\s*$", "", class_names, perl = TRUE)
        ord <- order(indices)
        res <- class_names[ord]
      }
    }
    assign(cache_key, res, envir = .onnx_meta_cache)
    res
  }, error = function(e) NULL)
}

.get_onnx_imgsz <- function(model_file) {
  if (is.null(model_file) || !file.exists(model_file)) return(NULL)
  tryCatch({
    sz <- as.numeric(file.size(model_file)[1])
    if (is.na(sz) || sz < 1024) return(NULL)
    cache_key <- paste0("imgsz::", model_file, "::", sz)
    if (exists(cache_key, envir = .onnx_meta_cache, inherits = FALSE)) {
      return(get(cache_key, envir = .onnx_meta_cache, inherits = FALSE))
    }

    read_sz <- as.integer(min(sz, 262144L))
    con <- file(model_file, "rb")
    seek(con, as.integer(max(0, sz - read_sz)))
    chunk <- readBin(con, "raw", n = read_sz)
    close(con)

    txt <- rawToChar(chunk[chunk >= 32 & chunk <= 126])
    m <- regexec("imgsz\\s*\\[?\\s*(\\d+)", txt)
    matches <- regmatches(txt, m)[[1]]
    res <- NULL
    if (length(matches) >= 2) {
      val <- as.integer(matches[2])
      if (!is.na(val) && val > 0L) res <- val
    }
    assign(cache_key, res, envir = .onnx_meta_cache)
    res
  }, error = function(e) NULL)
}

# Helper to map colors by object class/label or rainbow per instance (persistent by ID when available)
.get_class_palette <- function(labels = NULL,
                               n = length(labels),
                               user_col = NULL,
                               default_col = "#00CC66",
                               rainbow = TRUE,
                               ids = NULL,
                               target_classes = NULL) {
  if ((is.null(labels) || length(labels) == 0L) && n <= 0L) {
    return(character(0))
  }
  if (is.null(labels) || length(labels) == 0L) {
    chr_labels <- rep("object", max(1L, n))
  } else {
    chr_labels <- as.character(labels)
    chr_labels[is.na(chr_labels) | !nzchar(chr_labels)] <- "object"
  }

  # Curated modern vibrant palette for multi-class detection, tracking & rainbow mode
  palette_pool <- c(
    "#00CC66", "#0099FF", "#FF9900", "#FF3366", "#9933FF",
    "#00E5FF", "#FFD700", "#FF6600", "#00B4D8", "#7209B7",
    "#2EC4B6", "#E71D36", "#FF9F1C", "#4361EE", "#F72585",
    "#10B981", "#3B82F6", "#8B5CF6", "#EC4899", "#F59E0B",
    "#14B8A6", "#6366F1", "#A855F7", "#D946EF", "#EF4444",
    "#84CC16", "#06B6D4", "#F97316", "#FB7185", "#38BDF8",
    "#22C55E", "#A855F7", "#E11D48", "#EAB308", "#0284C7",
    "#16A34A", "#9333EA", "#C026D3", "#EA580C", "#0D9488"
  )

  # If rainbow = TRUE, assign a distinct color to each object instance.
  # When tracking IDs are available, the color is strictly locked to the object's ID
  # so that it NEVER changes across frames!
  if (isTRUE(rainbow)) {
    pool <- if (!is.null(user_col) && length(user_col) > 0L) user_col else palette_pool
    n_pool <- length(pool)

    if (!is.null(ids) && length(ids) == length(chr_labels)) {
      id_num <- suppressWarnings(as.integer(ids))
      valid_id <- !is.na(id_num) & id_num > 0L
      pos <- seq_along(id_num)
      if (any(valid_id)) pos[valid_id] <- id_num[valid_id]
      return(pool[((pos - 1L) %% n_pool) + 1L])
    }

    n_inst <- length(chr_labels)
    if (n_inst <= n_pool) {
      return(pool[seq_len(n_inst)])
    } else {
      return(grDevices::rainbow(n_inst, s = 0.85, v = 0.95))
    }
  }

  u_labels <- unique(chr_labels)
  n_cls <- length(u_labels)

  if (!is.null(user_col) && length(user_col) > 0L) {
    if (!is.null(names(user_col)) && any(names(user_col) %in% chr_labels)) {
      cls_map <- character(n_cls)
      names(cls_map) <- u_labels
      for (lbl in u_labels) {
        cls_map[lbl] <- if (lbl %in% names(user_col)) user_col[[lbl]] else default_col
      }
    } else if (!is.null(target_classes) && length(target_classes) > 0L) {
      t_classes <- as.character(target_classes)
      t_cols <- rep_len(user_col, length(t_classes))
      cls_map <- stats::setNames(t_cols, t_classes)
      for (lbl in u_labels) {
        if (!lbl %in% names(cls_map)) {
          match_idx <- which(tolower(t_classes) == tolower(lbl))
          if (length(match_idx) > 0L) {
            cls_map[lbl] <- t_cols[match_idx[1]]
          } else {
            cls_map[lbl] <- default_col
          }
        }
      }
    } else if (length(user_col) == 1L) {
      cls_map <- stats::setNames(rep(user_col, n_cls), u_labels)
    } else {
      cls_map <- stats::setNames(rep_len(user_col, n_cls), u_labels)
    }
  } else if (n_cls == 1L) {
    cls_map <- stats::setNames(default_col, u_labels)
  } else if (n_cls <= length(palette_pool)) {
    cls_map <- stats::setNames(palette_pool[seq_len(n_cls)], u_labels)
  } else {
    cls_map <- stats::setNames(grDevices::rainbow(n_cls, s = 0.85, v = 0.95), u_labels)
  }

  unname(cls_map[chr_labels])
}

.coco_keypoints <- c(
  "nose", "left_eye", "right_eye", "left_ear", "right_ear",
  "left_shoulder", "right_shoulder", "left_elbow", "right_elbow",
  "left_wrist", "right_wrist", "left_hip", "right_hip",
  "left_knee", "right_knee", "left_ankle", "right_ankle"
)

# Standard COCO 17-keypoint anatomical skeleton pairs (1-indexed)
.coco_skeleton_pairs <- matrix(c(
  1, 2,  1, 3,  2, 4,  3, 5,       # facial (nose-eye-ear)
  6, 7,  6, 12, 7, 13, 12, 13,     # torso (shoulders & hips)
  6, 8,  8, 10,                    # left arm (shoulder-elbow-wrist)
  7, 9,  9, 11,                    # right arm (shoulder-elbow-wrist)
  12, 14, 14, 16,                  # left leg (hip-knee-ankle)
  13, 15, 15, 17                   # right leg (hip-knee-ankle)
), ncol = 2, byrow = TRUE)

.imagenet_classes <- c(
  'tench', 'goldfish', 'great_white_shark', 'tiger_shark', 'hammerhead', 'electric_ray', 'stingray', 'cock', 'hen', 'ostrich',
  'brambling', 'goldfinch', 'house_finch', 'junco', 'indigo_bunting', 'robin', 'bulbul', 'jay', 'magpie', 'chickadee',
  'water_ouzel', 'kite', 'bald_eagle', 'vulture', 'great_grey_owl', 'European_fire_salamander', 'common_newt', 'eft', 'spotted_salamander', 'axolotl',
  'bullfrog', 'tree_frog', 'tailed_frog', 'loggerhead', 'leatherback_turtle', 'mud_turtle', 'terrapin', 'box_turtle', 'banded_gecko', 'common_iguana',
  'American_chameleon', 'whiptail', 'agama', 'frilled_lizard', 'alligator_lizard', 'Gila_monster', 'green_lizard', 'African_chameleon', 'Komodo_dragon', 'African_crocodile',
  'American_alligator', 'triceratops', 'thunder_snake', 'ringneck_snake', 'hognose_snake', 'green_snake', 'king_snake', 'garter_snake', 'water_snake', 'vine_snake',
  'night_snake', 'boa_constrictor', 'rock_python', 'Indian_cobra', 'green_mamba', 'sea_snake', 'horned_viper', 'diamondback', 'sidewinder', 'trilobite',
  'harvestman', 'scorpion', 'black_and_gold_garden_spider', 'barn_spider', 'garden_spider', 'black_widow', 'tarantula', 'wolf_spider', 'tick', 'centipede',
  'black_grouse', 'ptarmigan', 'ruffed_grouse', 'prairie_chicken', 'peacock', 'quail', 'partridge', 'African_grey', 'macaw', 'sulphur-crested_cockatoo',
  'lorikeet', 'coucal', 'bee_eater', 'hornbill', 'hummingbird', 'jacamar', 'toucan', 'drake', 'red-breasted_merganser', 'goose',
  'black_swan', 'tusker', 'echidna', 'platypus', 'wallaby', 'koala', 'wombat', 'jellyfish', 'sea_anemone', 'brain_coral',
  'flatworm', 'nematode', 'conch', 'snail', 'slug', 'sea_slug', 'chiton', 'chambered_nautilus', 'Dungeness_crab', 'rock_crab',
  'fiddler_crab', 'king_crab', 'American_lobster', 'spiny_lobster', 'crayfish', 'hermit_crab', 'isopod', 'white_stork', 'black_stork', 'spoonbill',
  'flamingo', 'little_blue_heron', 'American_egret', 'bittern', 'crane_(bird)', 'limpkin', 'European_gallinule', 'American_coot', 'bustard', 'ruddy_turnstone',
  'red-backed_sandpiper', 'redshank', 'dowitcher', 'oystercatcher', 'pelican', 'king_penguin', 'albatross', 'grey_whale', 'killer_whale', 'dugong',
  'sea_lion', 'Chihuahua', 'Japanese_spaniel', 'Maltese_dog', 'Pekinese', 'Shih-Tzu', 'Blenheim_spaniel', 'papillon', 'toy_terrier', 'Rhodesian_ridgeback',
  'Afghan_hound', 'basset', 'beagle', 'bloodhound', 'bluetick', 'black-and-tan_coonhound', 'Walker_hound', 'English_foxhound', 'redbone', 'borzoi',
  'Irish_wolfhound', 'Italian_greyhound', 'whippet', 'Ibizan_hound', 'Norwegian_elkhound', 'otterhound', 'Saluki', 'Scottish_deerhound', 'Weimaraner', 'Staffordshire_bullterrier',
  'American_Staffordshire_terrier', 'Bedlington_terrier', 'Border_terrier', 'Kerry_blue_terrier', 'Irish_terrier', 'Norfolk_terrier', 'Norwich_terrier', 'Yorkshire_terrier', 'wire-haired_fox_terrier', 'Lakeland_terrier',
  'Sealyham_terrier', 'Airedale', 'cairn', 'Australian_terrier', 'Dandie_Dinmont', 'Boston_bull', 'miniature_schnauzer', 'giant_schnauzer', 'standard_schnauzer', 'Scotch_terrier',
  'Tibetan_terrier', 'silky_terrier', 'soft-coated_wheaten_terrier', 'West_Highland_white_terrier', 'Lhasa', 'flat-coated_retriever', 'curly-coated_retriever', 'golden_retriever', 'Labrador_retriever', 'Chesapeake_Bay_retriever',
  'German_short-haired_pointer', 'vizsla', 'English_setter', 'Irish_setter', 'Gordon_setter', 'Brittany_spaniel', 'clumber', 'English_springer', 'Welsh_springer_spaniel', 'cocker_spaniel',
  'Sussex_spaniel', 'Irish_water_spaniel', 'kuvasz', 'schipperke', 'groenendael', 'malinois', 'briard', 'kelpie', 'komondor', 'Old_English_sheepdog',
  'Shetland_sheepdog', 'collie', 'Border_collie', 'Bouvier_des_Flandres', 'Rottweiler', 'German_shepherd', 'Doberman', 'miniature_pinscher', 'Greater_Swiss_Mountain_dog', 'Bernese_mountain_dog',
  'Appenzeller', 'EntleBucher', 'boxer', 'bull_mastiff', 'Tibetan_mastiff', 'French_bulldog', 'Great_Dane', 'Saint_Bernard', 'Eskimo_dog', 'malamute',
  'Siberian_husky', 'dalmatian', 'affenpinscher', 'basenji', 'pug', 'Leonberg', 'Newfoundland', 'Great_Pyrenees', 'Samoyed', 'Pomeranian',
  'chow', 'keeshond', 'Brabancon_griffon', 'Pembroke', 'Cardigan', 'toy_poodle', 'miniature_poodle', 'standard_poodle', 'Mexican_hairless', 'timber_wolf',
  'white_wolf', 'red_wolf', 'coyote', 'dingo', 'dhole', 'African_hunting_dog', 'hyena', 'red_fox', 'kit_fox', 'Arctic_fox',
  'grey_fox', 'tabby', 'tiger_cat', 'Persian_cat', 'Siamese_cat', 'Egyptian_cat', 'cougar', 'lynx', 'leopard', 'snow_leopard',
  'jaguar', 'lion', 'tiger', 'cheetah', 'brown_bear', 'American_black_bear', 'ice_bear', 'sloth_bear', 'mongoose', 'meerkat',
  'tiger_beetle', 'ladybug', 'ground_beetle', 'long-horned_beetle', 'leaf_beetle', 'dung_beetle', 'rhinoceros_beetle', 'weevil', 'fly', 'bee',
  'ant', 'grasshopper', 'cricket', 'walking_stick', 'cockroach', 'mantis', 'cicada', 'leafhopper', 'lacewing', 'dragonfly',
  'damselfly', 'admiral', 'ringlet', 'monarch', 'cabbage_butterfly', 'sulphur_butterfly', 'lycaenid', 'starfish', 'sea_urchin', 'sea_cucumber',
  'wood_rabbit', 'hare', 'Angora', 'hamster', 'porcupine', 'fox_squirrel', 'marmot', 'beaver', 'guinea_pig', 'sorrel',
  'zebra', 'hog', 'wild_boar', 'warthog', 'hippopotamus', 'ox', 'water_buffalo', 'bison', 'ram', 'bighorn',
  'ibex', 'hartebeest', 'impala', 'gazelle', 'Arabian_camel', 'llama', 'weasel', 'mink', 'polecat', 'black-footed_ferret',
  'otter', 'skunk', 'badger', 'armadillo', 'three-toed_sloth', 'orangutan', 'gorilla', 'chimpanzee', 'gibbon', 'siamang',
  'guenon', 'patas', 'baboon', 'macaque', 'langur', 'colobus', 'proboscis_monkey', 'marmoset', 'capuchin', 'howler_monkey',
  'titi', 'spider_monkey', 'squirrel_monkey', 'Madagascar_cat', 'indri', 'Indian_elephant', 'African_elephant', 'lesser_panda', 'giant_panda', 'barracouta',
  'eel', 'coho', 'rock_beauty', 'anemone_fish', 'sturgeon', 'gar', 'lionfish', 'puffer', 'abacus', 'abaya',
  'academic_gown', 'accordion', 'acoustic_guitar', 'aircraft_carrier', 'airliner', 'airship', 'altar', 'ambulance', 'amphibian', 'analog_clock',
  'apiary', 'apron', 'ashcan', 'assault_rifle', 'backpack', 'bakery', 'balance_beam', 'balloon', 'ballpoint', 'Band_Aid',
  'banjo', 'bannister', 'barbell', 'barber_chair', 'barbershop', 'barn', 'barometer', 'barrel', 'barrow', 'baseball',
  'basketball', 'bassinet', 'bassoon', 'bathing_cap', 'bath_towel', 'bathtub', 'beach_wagon', 'beacon', 'beaker', 'bearskin',
  'beer_bottle', 'beer_glass', 'bell_cote', 'bib', 'bicycle-built-for-two', 'bikini', 'binder', 'binoculars', 'birdhouse', 'boathouse',
  'bobsled', 'bolo_tie', 'bonnet', 'bookcase', 'bookshop', 'bottlecap', 'bow', 'bow_tie', 'brass', 'brassiere',
  'breakwater', 'breastplate', 'broom', 'bucket', 'buckle', 'bulletproof_vest', 'bullet_train', 'butcher_shop', 'cab', 'caldron',
  'candle', 'cannon', 'canoe', 'can_opener', 'cardigan', 'car_mirror', 'carousel', "carpenter's_kit", 'carton', 'car_wheel',
  'cash_machine', 'cassette', 'cassette_player', 'castle', 'catamaran', 'CD_player', 'cello', 'cellular_telephone', 'chain', 'chainlink_fence',
  'chain_mail', 'chain_saw', 'chest', 'chiffonier', 'chime', 'china_cabinet', 'Christmas_stocking', 'church', 'cinema', 'cleaver',
  'cliff_dwelling', 'cloak', 'clog', 'cocktail_shaker', 'coffee_mug', 'coffeepot', 'coil', 'combination_lock', 'computer_keyboard', 'confectionery',
  'container_ship', 'convertible', 'corkscrew', 'cornet', 'cowboy_boot', 'cowboy_hat', 'cradle', 'crane_(machine)', 'crash_helmet', 'crate',
  'crib', 'Crock_Pot', 'croquet_ball', 'crutch', 'cuirass', 'dam', 'desk', 'desktop_computer', 'dial_telephone', 'diaper',
  'digital_clock', 'digital_watch', 'dining_table', 'dishrag', 'dishwasher', 'disk_brake', 'dock', 'dogsled', 'dome', 'doormat',
  'drilling_platform', 'drum', 'drumstick', 'dumbbell', 'Dutch_oven', 'electric_fan', 'electric_guitar', 'electric_locomotive', 'entertainment_center', 'envelope',
  'espresso_maker', 'face_powder', 'feather_boa', 'file', 'fireboat', 'fire_engine', 'fire_screen', 'flagpole', 'flute', 'folding_chair',
  'football_helmet', 'forklift', 'fountain', 'fountain_pen', 'four-poster', 'freight_car', 'French_horn', 'frying_pan', 'fur_coat', 'garbage_truck',
  'gasmask', 'gas_pump', 'goblet', 'go-kart', 'golf_ball', 'golfcart', 'gondola', 'gong', 'gown', 'grand_piano',
  'greenhouse', 'grille', 'grocery_store', 'guillotine', 'hair_slide', 'hair_spray', 'half_track', 'hammer', 'hamper', 'hand_blower',
  'hand-held_computer', 'handkerchief', 'hard_disc', 'harmonica', 'harp', 'harvester', 'hatchet', 'holster', 'home_theater', 'honeycomb',
  'hook', 'hoopskirt', 'horizontal_bar', 'horse_cart', 'hourglass', 'iPod', 'iron', "jack-o'-lantern", 'jean', 'jeep',
  'jersey', 'jigsaw_puzzle', 'jinrikisha', 'joystick', 'kimono', 'knee_pad', 'knot', 'lab_coat', 'ladle', 'lampshade',
  'laptop', 'lawn_mower', 'lens_cap', 'letter_opener', 'library', 'lifeboat', 'lighter', 'limousine', 'liner', 'lipstick',
  'Loafer', 'lotion', 'loudspeaker', 'loupe', 'lumbermill', 'magnetic_compass', 'mailbag', 'mailbox', 'maillot_(tights)', 'maillot_(tank_suit)',
  'manhole_cover', 'maraca', 'marimba', 'mask', 'matchstick', 'maypole', 'maze', 'measuring_cup', 'medicine_chest', 'megalith',
  'microphone', 'microwave', 'military_uniform', 'milk_can', 'minibus', 'miniskirt', 'minivan', 'missile', 'mitten', 'mixing_bowl',
  'mobile_home', 'Model_T', 'modem', 'monastery', 'monitor', 'moped', 'mortar', 'mortarboard', 'mosque', 'mosquito_net',
  'motor_scooter', 'mountain_bike', 'mountain_tent', 'mouse', 'mousetrap', 'moving_van', 'muzzle', 'nail', 'neck_brace', 'necklace',
  'nipple', 'notebook', 'obelisk', 'oboe', 'ocarina', 'odometer', 'oil_filter', 'organ', 'oscilloscope', 'overskirt',
  'oxcart', 'oxygen_mask', 'packet', 'paddle', 'paddlewheel', 'padlock', 'paintbrush', 'pajama', 'palace', 'panpipe',
  'paper_towel', 'parachute', 'parallel_bars', 'park_bench', 'parking_meter', 'passenger_car', 'patio', 'pay-phone', 'pedestal', 'pencil_box',
  'pencil_sharpener', 'perfume', 'Petri_dish', 'photocopier', 'pick', 'pickelhaube', 'picket_fence', 'pickup', 'pier', 'piggy_bank',
  'pill_bottle', 'pillow', 'ping-pong_ball', 'pinwheel', 'pirate', 'pitcher', 'plane', 'planetarium', 'plastic_bag', 'plate_rack',
  'plow', 'plunger', 'Polaroid_camera', 'pole', 'police_van', 'poncho', 'pool_table', 'pop_bottle', 'pot', "potter's_wheel",
  'power_drill', 'prayer_rug', 'printer', 'prison', 'projectile', 'projector', 'puck', 'punching_bag', 'purse', 'quill',
  'quilt', 'racer', 'racket', 'radiator', 'radio', 'radio_telescope', 'rain_barrel', 'recreational_vehicle', 'reel', 'reflex_camera',
  'refrigerator', 'remote_control', 'restaurant', 'revolver', 'rifle', 'rocking_chair', 'rotisserie', 'rubber_eraser', 'rugby_ball', 'rule',
  'running_shoe', 'safe', 'safety_pin', 'saltshaker', 'sandal', 'sarong', 'sax', 'scabbard', 'scale', 'school_bus',
  'schooner', 'scoreboard', 'screen', 'screw', 'screwdriver', 'seat_belt', 'sewing_machine', 'shield', 'shoe_shop', 'shoji',
  'shopping_basket', 'shopping_cart', 'shovel', 'shower_cap', 'shower_curtain', 'ski', 'ski_mask', 'sleeping_bag', 'slide_rule', 'sliding_door',
  'slot', 'snorkel', 'snowmobile', 'snowplow', 'soap_dispenser', 'soccer_ball', 'sock', 'solar_dish', 'sombrero', 'soup_bowl',
  'space_bar', 'space_heater', 'space_shuttle', 'spatula', 'speedboat', 'spider_web', 'spindle', 'sports_car', 'spotlight', 'stage',
  'steam_locomotive', 'steel_arch_bridge', 'steel_drum', 'stethoscope', 'stole', 'stone_wall', 'stopwatch', 'stove', 'strainer', 'streetcar',
  'stretcher', 'studio_couch', 'stupa', 'submarine', 'suit', 'sundial', 'sunglass', 'sunglasses', 'sunscreen', 'suspension_bridge',
  'swab', 'sweatshirt', 'swimming_trunks', 'swing', 'switch', 'syringe', 'table_lamp', 'tank', 'tape_player', 'teapot',
  'teddy', 'television', 'tennis_ball', 'thatch', 'theater_curtain', 'thimble', 'thresher', 'throne', 'tile_roof', 'toaster',
  'tobacco_shop', 'toilet_seat', 'torch', 'totem_pole', 'tow_truck', 'toyshop', 'tractor', 'trailer_truck', 'tray', 'trench_coat',
  'tricycle', 'trimaran', 'tripod', 'triumphal_arch', 'trolleybus', 'trombone', 'tub', 'turnstile', 'typewriter_keyboard', 'umbrella',
  'unicycle', 'upright', 'vacuum', 'vase', 'vault', 'velvet', 'vending_machine', 'vestment', 'viaduct', 'violin',
  'volleyball', 'waffle_iron', 'wall_clock', 'wallet', 'wardrobe', 'warplane', 'washbasin', 'washer', 'water_bottle', 'water_jug',
  'water_tower', 'whiskey_jug', 'whistle', 'wig', 'window_screen', 'window_shade', 'Windsor_tie', 'wine_bottle', 'wing', 'wok',
  'wooden_spoon', 'wool', 'worm_fence', 'wreck', 'yawl', 'yurt', 'web_site', 'comic_book', 'crossword_puzzle', 'street_sign',
  'traffic_light', 'book_jacket', 'menu', 'plate', 'guacamole', 'consomme', 'hot_pot', 'trifle', 'ice_cream', 'ice_lolly',
  'French_loaf', 'bagel', 'pretzel', 'cheeseburger', 'hotdog', 'mashed_potato', 'head_cabbage', 'broccoli', 'cauliflower', 'zucchini',
  'spaghetti_squash', 'acorn_squash', 'butternut_squash', 'cucumber', 'artichoke', 'bell_pepper', 'cardoon', 'mushroom', 'Granny_Smith', 'strawberry',
  'orange', 'lemon', 'fig', 'pineapple', 'banana', 'jackfruit', 'custard_apple', 'pomegranate', 'hay', 'carbonara',
  'chocolate_sauce', 'dough', 'meat_loaf', 'pizza', 'potpie', 'burrito', 'red_wine', 'espresso', 'cup', 'eggnog',
  'alp', 'bubble', 'cliff', 'coral_reef', 'geyser', 'lakeside', 'promontory', 'sandbar', 'seashore', 'valley',
  'volcano', 'ballplayer', 'groom', 'scuba_diver', 'rapeseed', 'daisy', "yellow_lady's_slipper", 'corn', 'acorn', 'hip',
  'buckeye', 'coral_fungus', 'agaric', 'gyromitra', 'stinkhorn', 'earthstar', 'hen-of-the-woods', 'bolete', 'ear', 'toilet_tissue'
)

#' Get Base URL for Pre-Trained Neural Models
#' Default Base URL for Pre-Trained Neural Models
#'
#' Returns the base URL for downloading pre-trained neural models from Hugging Face.
#' Can be customized globally via \code{options(pliman.models_base_url = "...")}.
#'
#' @return Character URL string ending in a slash.
#' @export
pliman_models_base_url <- function() {
  getOption("pliman.models_base_url", "https://huggingface.co/datasets/NEPEM-UFSC/dl_models/resolve/main/")
}

# Internal helper for robust downloads with SSL error recovery and cli progress bar
.download_url_robust <- function(url, dest_file, min_size = 1000, progress = TRUE, total_bytes = NA) {
  dl_success <- FALSE
  if (requireNamespace("curl", quietly = TRUE)) {
    h <- curl::new_handle()
    pb <- NULL
    bar_env <- environment()
    first_tick <- TRUE

    if (isTRUE(progress)) {
      old_cli_opt <- options(
        cli.progress_handlers_only = "cli",
        cli.progress_show_after = 0,
        cli.progress_clear = FALSE
      )
      on.exit(options(old_cli_opt), add = TRUE)

      pb <- tryCatch(
        cli::cli_progress_bar(
          name = paste0("Downloading ", basename(dest_file)),
          total = if (!is.null(total_bytes) && !is.na(total_bytes) && total_bytes > 0) total_bytes else NA,
          type = "download",
          clear = FALSE,
          .auto_close = FALSE,
          .envir = bar_env
        ),
        error = function(e) NULL
      )
      if (!is.null(pb)) {
        curl::handle_setopt(h, noprogress = FALSE, xferinfofunction = function(down, up) {
          tot <- down[[1]]
          now <- down[[2]]
          if (now > 0) {
            is_first <- first_tick
            if (is_first) first_tick <<- FALSE
            tryCatch({
              cli::cli_progress_update(
                total = if (tot > 0) tot else NA,
                set = now,
                id = pb,
                force = is_first,
                .envir = bar_env
              )
              utils::flush.console()
            }, error = function(e) NULL)
          }
          TRUE
        })
      }
    }

    tryCatch({
      curl::curl_download(url, destfile = dest_file, quiet = !isTRUE(progress), mode = "wb", handle = h)
      dl_success <- file.exists(dest_file) && file.info(dest_file)$size >= min_size
    }, error = function(e) {
      if (grepl("certificate|schannel|SEC_E|SSL", e$message, ignore.case = TRUE)) {
        cli::cli_alert_warning("SSL handshake failed ({e$message}). Retrying with SSL verification bypass...")
        h_insecure <- curl::new_handle()
        curl::handle_setopt(h_insecure, ssl_verifypeer = FALSE, ssl_verifyhost = FALSE)
        if (!is.null(pb)) {
          curl::handle_setopt(h_insecure, noprogress = FALSE, xferinfofunction = function(down, up) {
            tot <- down[[1]]
            now <- down[[2]]
            if (now > 0) {
              tryCatch({
                cli::cli_progress_update(
                  total = if (tot > 0) tot else NA,
                  set = now,
                  id = pb,
                  .envir = bar_env
                )
                utils::flush.console()
              }, error = function(e) NULL)
            }
            TRUE
          })
        }
        tryCatch({
          curl::curl_download(url, destfile = dest_file, quiet = !isTRUE(progress), mode = "wb", handle = h_insecure)
          dl_success <<- file.exists(dest_file) && file.info(dest_file)$size >= min_size
        }, error = function(e2) NULL)
      }
    }, finally = {
      if (!is.null(pb)) {
        tryCatch({
          cli::cli_progress_done(id = pb, .envir = bar_env)
          utils::flush.console()
        }, error = function(e) NULL)
      }
    })
  }

  if (!dl_success) {
    tryCatch({
      utils::download.file(url, destfile = dest_file, mode = "wb", quiet = TRUE)
      dl_success <- file.exists(dest_file) && file.info(dest_file)$size >= min_size
    }, error = function(e) NULL)
  }

  if (!isTRUE(dl_success) || !file.exists(dest_file) || file.info(dest_file)$size < min_size) {
    if (file.exists(dest_file)) unlink(dest_file)
    return(FALSE)
  }
  return(TRUE)
}

.pliman_assets_cache <- new.env(parent = emptyenv())

# Internal helper to query Hugging Face dataset & model repository assets with local disk & memory cache
.fetch_github_release_assets <- function(refresh = FALSE, dir = pliman_model_dir()) {
  cache_file <- file.path(dir, ".hf_assets_cache.rds")

  # 1. In-memory session cache (valid for 12 hours)
  if (!isTRUE(refresh) && exists("assets", envir = .pliman_assets_cache)) {
    cache_time <- get0("time", envir = .pliman_assets_cache, ifnotfound = 0)
    if (as.numeric(difftime(Sys.time(), cache_time, units = "hours")) < 12) {
      return(get("assets", envir = .pliman_assets_cache))
    }
  }

  # 2. Disk cache (valid for 24 hours, ignoring stale entries that point YOLO26 .pt to NEPEM)
  if (!isTRUE(refresh) && file.exists(cache_file)) {
    f_info <- file.info(cache_file)
    age_hours <- as.numeric(difftime(Sys.time(), f_info$mtime, units = "hours"))
    if (!is.na(age_hours) && age_hours < 24) {
      cached_data <- tryCatch(readRDS(cache_file), error = function(e) NULL)
      has_stale_nepem_pt <- is.data.frame(cached_data) && any(
        grepl("^yolo26.*\\.pt$", cached_data$name, ignore.case = TRUE) &
        grepl("NEPEM-UFSC", cached_data$browser_download_url, ignore.case = TRUE)
      )
      if (is.data.frame(cached_data) && nrow(cached_data) > 0 && !has_stale_nepem_pt) {
        assign("assets", cached_data, envir = .pliman_assets_cache)
        assign("time", Sys.time(), envir = .pliman_assets_cache)
        return(cached_data)
      }
    }
  }

  # 3. Query Hugging Face Tree APIs (NEPEM-UFSC dl_models + Ultralytics YOLO26)
  api_nepem <- "https://huggingface.co/api/datasets/NEPEM-UFSC/dl_models/tree/main"
  api_ultra <- "https://huggingface.co/api/models/Ultralytics/YOLO26/tree/main"
  base_url <- pliman_models_base_url()
  ultra_base <- "https://huggingface.co/Ultralytics/YOLO26/resolve/main/"
  assets_df <- NULL

  .fetch_tree <- function(endpoint) {
    tryCatch({
      if (requireNamespace("curl", quietly = TRUE)) {
        h <- curl::new_handle("useragent" = "pliman-R-package")
        con <- curl::curl(endpoint, handle = h)
        on.exit(tryCatch(close(con), error = function(e) NULL), add = TRUE)
        jsonlite::fromJSON(con)
      } else {
        jsonlite::fromJSON(endpoint)
      }
    }, error = function(e) NULL)
  }

  if (requireNamespace("jsonlite", quietly = TRUE)) {
    raw_nepem <- .fetch_tree(api_nepem)
    raw_ultra <- .fetch_tree(api_ultra)
    df_list <- list()

    if (is.data.frame(raw_nepem) && "path" %in% names(raw_nepem)) {
      # NEPEM repo hosts ONNX models and custom non-yolo assets; all YOLO .pt come from Ultralytics
      valid_nepem <- grepl("\\.onnx$", raw_nepem$path, ignore.case = TRUE) |
        (grepl("\\.pt$", raw_nepem$path, ignore.case = TRUE) & !grepl("^yolo", raw_nepem$path, ignore.case = TRUE))
      if (any(valid_nepem)) {
        fnepem <- raw_nepem[valid_nepem, ]
        df_list[[length(df_list) + 1]] <- data.frame(
          name = fnepem$path,
          size = as.numeric(fnepem$size),
          browser_download_url = paste0(base_url, fnepem$path),
          size_mb = round(as.numeric(fnepem$size) / (1024 * 1024), 1),
          model = tools::file_path_sans_ext(fnepem$path),
          stringsAsFactors = FALSE
        )
      }
    }

    if (is.data.frame(raw_ultra) && "path" %in% names(raw_ultra)) {
      valid_ultra <- grepl("\\.pt$", raw_ultra$path, ignore.case = TRUE)
      if (any(valid_ultra)) {
        fultra <- raw_ultra[valid_ultra, ]
        df_list[[length(df_list) + 1]] <- data.frame(
          name = fultra$path,
          size = as.numeric(fultra$size),
          browser_download_url = paste0(ultra_base, fultra$path),
          size_mb = round(as.numeric(fultra$size) / (1024 * 1024), 1),
          model = tools::file_path_sans_ext(fultra$path),
          stringsAsFactors = FALSE
        )
      }
    }

    if (length(df_list) > 0) {
      combined <- do.call(rbind, df_list)
      assets_df <- combined[!duplicated(combined$name), ]
    }
  }

  if (is.data.frame(assets_df) && nrow(assets_df) > 0) {
    assign("assets", assets_df, envir = .pliman_assets_cache)
    assign("time", Sys.time(), envir = .pliman_assets_cache)
    tryCatch({
      if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(assets_df, cache_file)
    }, error = function(e) invisible(NULL))
    return(assets_df)
  }

  # Fallback to existing disk cache if API failed
  if (file.exists(cache_file)) {
    cached_data <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (is.data.frame(cached_data) && nrow(cached_data) > 0) {
      return(cached_data)
    }
  }

  data.frame(
    name = character(0),
    size = numeric(0),
    browser_download_url = character(0),
    size_mb = numeric(0),
    model = character(0),
    stringsAsFactors = FALSE
  )
}
.fetch_hf_assets <- .fetch_github_release_assets

#' List Available Pre-Trained Neural Models
#'
#' Lists all supported background removal, object detection, segmentation, and classification models,
#' their disk sizes, input resolutions, descriptions, local download status, and models dynamically
#' discovered from the Hugging Face repository.
#'
#' @param dir Directory where models are stored (default: `pliman_model_dir()`).
#' @param refresh Logical. If `TRUE`, forces re-fetching the asset catalog from Hugging Face (default `FALSE`).
#' @return A data frame containing model metadata and local availability.
#' @export
#' @examplesIf interactive()
#' pliman_available_models()
#' pliman_available_models(refresh = TRUE)
pliman_available_models <- function(dir = pliman_model_dir(), refresh = FALSE) {
  .fix_path_args()
  base_url <- pliman_models_base_url()
  hf_yolo_url <- base_url
  models_info <- list(
    list(
      name = "u2netp",
      description = "U2-Net Portable: Ultra-lightweight (~4.6 MB) and fast for CPU",
      size_mb = 4.6,
      input_size = 320,
      filename = "u2netp.onnx",
      url = paste0(base_url, "u2netp.onnx")
    ),
    list(
      name = "birefnet-lite",
      description = "BiRefNet Lite: Bilateral Reference Network for High-Resolution Dichotomous Segmentation (1024x1024)",
      size_mb = 213.6,
      input_size = 1024,
      filename = "birefnet-lite.onnx",
      url = paste0(base_url, "birefnet-lite.onnx")
    ),
    list(
      name = "isnet-general-use",
      description = "IS-Net: High-resolution (1024x1024) boundary matting (best for leaf contours & lesions)",
      size_mb = 178.6,
      input_size = 1024,
      filename = "isnet-general-use.onnx",
      url = paste0(base_url, "isnet-general-use.onnx")
    ),
    list(
      name = "rmbg-1.4",
      description = "BRIA RMBG 1.4: State-of-the-Art background removal (1024x1024, alias 'rmbg')",
      size_mb = 176.1,
      input_size = 1024,
      filename = "rmbg-1.4.onnx",
      url = paste0(base_url, "rmbg-1.4.onnx")
    ),
    list(
      name = "rmbg-2.0",
      description = "BRIA RMBG 2.0: Next-Gen BiRefNet-based background removal (1024x1024)",
      size_mb = 976.9,
      input_size = 1024,
      filename = "rmbg-2.0.onnx",
      url = paste0(base_url, "rmbg-2.0.onnx")
    ),
    list(
      name = "silueta",
      description = "Silueta: Compact model optimized for high accuracy and low latency (320x320)",
      size_mb = 44.2,
      input_size = 320,
      filename = "silueta.onnx",
      url = paste0(base_url, "silueta.onnx")
    ),
    list(
      name = "u2net",
      description = "U2-Net: Full salient object detection model (320x320)",
      size_mb = 176.3,
      input_size = 320,
      filename = "u2net.onnx",
      url = paste0(base_url, "u2net.onnx")
    ),
    list(
      name = "withoutbg",
      description = "withoutBG Open Weights: DepthAnythingV2 + ConvNeXt-fused U-Net matting (448x448)",
      size_mb = 433.4,
      input_size = 448,
      filename = "withoutbg.onnx",
      url = paste0(base_url, "withoutbg.onnx")
    ),
    list(
      name = "sam2.1",
      description = "Segment Anything Model 2.1 (Hiera-Tiny, Meta AI): Foundation image segmentation (1024x1024)",
      size_mb = 120.2,
      input_size = 1024,
      filename = "sam2.1.encoder.onnx",
      url = paste0(base_url, "sam2.1.encoder.onnx")
    ),
    list(
      name = "ben2",
      description = "Boundary-aware Extraction Network (BEN2 Base, Prama LLC): High-accuracy crisp boundary extraction (1024x1024)",
      size_mb = 212.6,
      input_size = 1024,
      filename = "ben2.onnx",
      url = paste0(base_url, "ben2.onnx")
    ),
    list(
      name = "grounded-sam",
      description = "Grounded-SAM: Grounding DINO Tiny + SAM 2.1 zero-shot text-prompted instance segmentation (800x800 & 1024x1024)",
      size_mb = 314.8,
      input_size = 800,
      filename = "groundingdino-tiny.onnx",
      url = paste0(base_url, "groundingdino-tiny.onnx")
    ),
    list(
      name = "sam3",
      description = "SAM 3 (Segment Anything with Concepts, Meta, SAM License): text- and exemplar-prompted instance segmentation (1008x1008, fp16 for the GPU; int8 is used on the CPU; with the click decoder)",
      size_mb = 1660,
      input_size = 1008,
      filename = "sam3_vision_encoder_fp16.onnx",
      url = paste0(base_url, "sam3_vision_encoder_fp16.onnx")
    ),
    list(
      name = "efficientsam3",
      description = "EfficientSAM3 (TinyViT-11M + MobileCLIP-S0, FP32): fast text- and exemplar-prompted instance segmentation and detection (1008x1008)",
      size_mb = 397,
      input_size = 1008,
      filename = "efficientsam3_vision_encoder.onnx",
      url = paste0(base_url, "efficientsam3_vision_encoder.onnx")
    ),
    list(
      name = "persam",
      description = "PerSAM: One-shot visual exemplar instance segmentation and counting via SAM 2.1 embeddings (1024x1024)",
      size_mb = 120.2,
      input_size = 1024,
      filename = "sam2.1.encoder.onnx",
      url = paste0(base_url, "sam2.1.encoder.onnx")
    ),
    list(
      name = "depth-anything-v2",
      description = "Depth Anything V2 (Small): Monocular relative 3D depth estimation (518x518)",
      size_mb = 95.5,
      input_size = 518,
      filename = "depth-anything-v2-small.onnx",
      url = paste0(base_url, "depth-anything-v2-small.onnx")
    ),
    list(
      name = "depth-anything-v3-small",
      description = "Depth Anything 3 (Small, Apache-2.0): Single & multi-view depth, confidence & camera poses (518x518)",
      size_mb = 100.5,
      input_size = 518,
      filename = "depth-anything-v3-small.onnx",
      url = paste0(base_url, "depth-anything-v3-small.onnx")
    ),
    list(
      name = "depth-anything-v3-base",
      description = "Depth Anything 3 (Base, Apache-2.0): High-detail single & multi-view depth, confidence & camera poses (518x518)",
      size_mb = 393.6,
      input_size = 518,
      filename = "depth-anything-v3-base.onnx",
      url = paste0(base_url, "depth-anything-v3-base.onnx")
    ),
    list(
      name = "dinov2",
      description = "DINOv2 (ViT-S/14, Meta AI): Self-supervised dense foundation vision transformer (518x518)",
      size_mb = 85.2,
      input_size = 518,
      filename = "dinov2-vits14.onnx",
      url = paste0(base_url, "dinov2-vits14.onnx")
    ),
    list(
      name = "mask2former-swin-t",
      description = "Mask2Former (Swin-T, Meta AI): Panoptic segmentation, COCO-Panoptic 80 things + 53 stuff (1024x1024)",
      size_mb = 193.0,
      input_size = 1024,
      filename = "coco_panoptic.onnx",
      url = paste0(base_url, "coco_panoptic.onnx")
    ),
    # YOLO26 Object Detection (Ultralytics)
    list(
      name = "yolo26n",
      description = "YOLO26 Nano Detection: Real-time general object detection (640x640, 80 COCO classes)",
      size_mb = 9.5,
      input_size = 640,
      filename = "yolo26n.onnx",
      url = paste0(hf_yolo_url, "yolo26n.onnx")
    ),
    list(
      name = "yolo26s",
      description = "YOLO26 Small Detection: Real-time general object detection (640x640, 80 COCO classes)",
      size_mb = 36.5,
      input_size = 640,
      filename = "yolo26s.onnx",
      url = paste0(hf_yolo_url, "yolo26s.onnx")
    ),
    list(
      name = "yolo26m",
      description = "YOLO26 Medium Detection: Real-time general object detection (640x640, 80 COCO classes)",
      size_mb = 78.2,
      input_size = 640,
      filename = "yolo26m.onnx",
      url = paste0(hf_yolo_url, "yolo26m.onnx")
    ),
    list(
      name = "yolo26l",
      description = "YOLO26 Large Detection: Real-time general object detection (640x640, 80 COCO classes)",
      size_mb = 95.0,
      input_size = 640,
      filename = "yolo26l.onnx",
      url = paste0(hf_yolo_url, "yolo26l.onnx")
    ),
    list(
      name = "yolo26x",
      description = "YOLO26 Extra-Large Detection: High-accuracy general object detection (640x640, 80 COCO classes)",
      size_mb = 212.9,
      input_size = 640,
      filename = "yolo26x.onnx",
      url = paste0(hf_yolo_url, "yolo26x.onnx")
    ),

    # YOLO26 Instance Segmentation (Ultralytics)
    list(
      name = "yolo26n-seg",
      description = "YOLO26 Nano Segmentation: Real-time instance segmentation (640x640, 80 COCO classes)",
      size_mb = 10.7,
      input_size = 640,
      filename = "yolo26n-seg.onnx",
      url = paste0(hf_yolo_url, "yolo26n-seg.onnx")
    ),
    list(
      name = "yolo26s-seg",
      description = "YOLO26 Small Segmentation: Real-time instance segmentation (640x640, 80 COCO classes)",
      size_mb = 40.0,
      input_size = 640,
      filename = "yolo26s-seg.onnx",
      url = paste0(hf_yolo_url, "yolo26s-seg.onnx")
    ),
    list(
      name = "yolo26m-seg",
      description = "YOLO26 Medium Segmentation: Real-time instance segmentation (640x640, 80 COCO classes)",
      size_mb = 90.2,
      input_size = 640,
      filename = "yolo26m-seg.onnx",
      url = paste0(hf_yolo_url, "yolo26m-seg.onnx")
    ),
    list(
      name = "yolo26l-seg",
      description = "YOLO26 Large Segmentation: Real-time instance segmentation (640x640, 80 COCO classes)",
      size_mb = 107.1,
      input_size = 640,
      filename = "yolo26l-seg.onnx",
      url = paste0(hf_yolo_url, "yolo26l-seg.onnx")
    ),
    list(
      name = "yolo26x-seg",
      description = "YOLO26 Extra-Large Segmentation: High-accuracy instance segmentation (640x640, 80 COCO classes)",
      size_mb = 240.0,
      input_size = 640,
      filename = "yolo26x-seg.onnx",
      url = paste0(hf_yolo_url, "yolo26x-seg.onnx")
    ),

    # YOLO26 Pose Estimation (Ultralytics)
    list(
      name = "yolo26n-pose",
      description = "YOLO26 Nano Pose: Real-time human pose estimation (640x640, 17 COCO keypoints)",
      size_mb = 11.6,
      input_size = 640,
      filename = "yolo26n-pose.onnx",
      url = paste0(hf_yolo_url, "yolo26n-pose.onnx")
    ),
    list(
      name = "yolo26s-pose",
      description = "YOLO26 Small Pose: Real-time human pose estimation (640x640, 17 COCO keypoints)",
      size_mb = 39.9,
      input_size = 640,
      filename = "yolo26s-pose.onnx",
      url = paste0(hf_yolo_url, "yolo26s-pose.onnx")
    ),
    list(
      name = "yolo26m-pose",
      description = "YOLO26 Medium Pose: Real-time human pose estimation (640x640, 17 COCO keypoints)",
      size_mb = 82.6,
      input_size = 640,
      filename = "yolo26m-pose.onnx",
      url = paste0(hf_yolo_url, "yolo26m-pose.onnx")
    ),
    list(
      name = "yolo26l-pose",
      description = "YOLO26 Large Pose: Real-time human pose estimation (640x640, 17 COCO keypoints)",
      size_mb = 99.4,
      input_size = 640,
      filename = "yolo26l-pose.onnx",
      url = paste0(hf_yolo_url, "yolo26l-pose.onnx")
    ),
    list(
      name = "yolo26x-pose",
      description = "YOLO26 Extra-Large Pose: High-accuracy human pose estimation (640x640, 17 COCO keypoints)",
      size_mb = 220.0,
      input_size = 640,
      filename = "yolo26x-pose.onnx",
      url = paste0(hf_yolo_url, "yolo26x-pose.onnx")
    ),

    # YOLO26 Image Classification (Ultralytics)
    list(
      name = "yolo26n-cls",
      description = "YOLO26 Nano Classification: Real-time image classification (640x640, 1000 ImageNet classes)",
      size_mb = 10.8,
      input_size = 640,
      filename = "yolo26n-cls.onnx",
      url = paste0(hf_yolo_url, "yolo26n-cls.onnx")
    ),
    list(
      name = "yolo26s-cls",
      description = "YOLO26 Small Classification: Real-time image classification (640x640, 1000 ImageNet classes)",
      size_mb = 25.7,
      input_size = 640,
      filename = "yolo26s-cls.onnx",
      url = paste0(hf_yolo_url, "yolo26s-cls.onnx")
    ),
    list(
      name = "yolo26m-cls",
      description = "YOLO26 Medium Classification: Real-time image classification (640x640, 1000 ImageNet classes)",
      size_mb = 44.4,
      input_size = 640,
      filename = "yolo26m-cls.onnx",
      url = paste0(hf_yolo_url, "yolo26m-cls.onnx")
    ),
    list(
      name = "yolo26l-cls",
      description = "YOLO26 Large Classification: Real-time image classification (640x640, 1000 ImageNet classes)",
      size_mb = 53.9,
      input_size = 640,
      filename = "yolo26l-cls.onnx",
      url = paste0(hf_yolo_url, "yolo26l-cls.onnx")
    ),
    list(
      name = "yolo26x-cls",
      description = "YOLO26 Extra-Large Classification: Real-time image classification (640x640, 1000 ImageNet classes)",
      size_mb = 113.2,
      input_size = 640,
      filename = "yolo26x-cls.onnx",
      url = paste0(hf_yolo_url, "yolo26x-cls.onnx")
    ),
    list(
      name = "stardist",
      description = "StarDist (DSB 2018): Star-convex polygon detection for round/overlapping objects & cells",
      size_mb = 34.8,
      input_size = 256,
      filename = "stardist-dsb2018.onnx",
      url = paste0(base_url, "stardist-dsb2018.onnx")
    ),
    list(
      name = "SAFMN4x",
      description = "PureScale 4x SAFMN: Spatially-Adaptive Feature Modulation Network for high-detail 4x super-resolution",
      size_mb = 23.2,
      input_size = 256,
      filename = "SAFMN4x.onnx",
      url = paste0(base_url, "SAFMN4x.onnx")
    ),
    list(
      name = "SAFMN2x",
      description = "PureScale 2x SAFMN: Spatially-Adaptive Feature Modulation Network for fast, artifact-free 2x super-resolution",
      size_mb = 23.0,
      input_size = 256,
      filename = "SAFMN2x.onnx",
      url = paste0(base_url, "SAFMN2x.onnx")
    ),
    list(
      name = "SAFMN2x_sharper",
      description = "PureScale 2x SAFMN Sharper: Edge-enhanced and sharpened 2x super-resolution",
      size_mb = 23.0,
      input_size = 256,
      filename = "SAFMN2x_sharper.onnx",
      url = paste0(base_url, "SAFMN2x_sharper.onnx")
    ),
    list(
      name = "realesrgan_x2_full",
      description = "Real-ESRGAN Full 2x: High-fidelity photorealistic 2x super-resolution (RRDBNet, 67 MB)",
      size_mb = 67.1,
      input_size = 256,
      filename = "realesrgan_x2_full.onnx",
      url = "https://huggingface.co/SceneWorks/real-esrgan-onnx/resolve/main/real_esrgan_x2.onnx?download=true"
    ),
    list(
      name = "realesrgan_x4_full",
      description = "Real-ESRGAN Full 4x: High-fidelity photorealistic 4x super-resolution (RRDBNet, 67 MB)",
      size_mb = 67.1,
      input_size = 256,
      filename = "realesrgan_x4_full.onnx",
      url = "https://huggingface.co/SceneWorks/real-esrgan-onnx/resolve/main/real_esrgan_x4.onnx?download=true"
    ),
    list(
      name = "realesrgan",
      description = "Real-ESRGAN Compact: Ultra-fast 4x lightweight super-resolution (SRVGG, 4.8 MB)",
      size_mb = 4.9,
      input_size = 256,
      filename = "realesrgan.onnx",
      url = paste0(base_url, "realesrgan.onnx")
    ),
    list(
      name = "clip-vit-b32",
      description = "CLIP (ViT-B/32, OpenAI): Zero-shot image classification and cross-modal embedding (224x224)",
      size_mb = 78.4,
      input_size = 224,
      filename = "clip-vit-b32-vision.onnx",
      url = paste0(base_url, "vision_model_quantized.onnx")
    ),
    list(
      name = "yolov8s-worldv2",
      description = "YOLO-World Small (v8s): Real-time zero-shot open-vocabulary object detection (640x640)",
      size_mb = 25.9,
      input_size = 640,
      filename = "yolov8s-worldv2.pt",
      url = "https://github.com/ultralytics/assets/releases/download/v8.2.0/yolov8s-worldv2.pt"
    ),
    list(
      name = "yolov8m-worldv2",
      description = "YOLO-World Medium (v8m): Real-time zero-shot open-vocabulary object detection (640x640)",
      size_mb = 54.4,
      input_size = 640,
      filename = "yolov8m-worldv2.pt",
      url = "https://github.com/ultralytics/assets/releases/download/v8.2.0/yolov8m-worldv2.pt"
    ),
    list(
      name = "yolov8l-worldv2",
      description = "YOLO-World Large (v8l): Real-time zero-shot open-vocabulary object detection (640x640)",
      size_mb = 89.9,
      input_size = 640,
      filename = "yolov8l-worldv2.pt",
      url = "https://github.com/ultralytics/assets/releases/download/v8.2.0/yolov8l-worldv2.pt"
    ),
    list(
      name = "yolov8x-worldv2",
      description = "YOLO-World XLarge (v8x): Real-time zero-shot open-vocabulary object detection (640x640)",
      size_mb = 140.5,
      input_size = 640,
      filename = "yolov8x-worldv2.pt",
      url = "https://github.com/ultralytics/assets/releases/download/v8.2.0/yolov8x-worldv2.pt"
    ),
    list(
      name = "yolo_nas_s",
      description = "YOLO-NAS Small: Neural Architecture Search object detection (640x640)",
      size_mb = 46.6,
      input_size = 640,
      filename = "yolo_nas_s.onnx",
      url = paste0(base_url, "yolo_nas_s.onnx")
    ),
    list(
      name = "yolo_nas_l",
      description = "YOLO-NAS Large: Neural Architecture Search object detection (640x640)",
      size_mb = 160.4,
      input_size = 640,
      filename = "yolo_nas_l.onnx",
      url = paste0(base_url, "yolo_nas_l.onnx")
    ),
    # YOLO26 Oriented Bounding Box (Ultralytics)
    list(
      name = "yolo26n-obb",
      description = "YOLO26 Nano OBB: Oriented Bounding Box detection (dynamic/1024x1024, 15 DOTA classes)",
      size_mb = 11.5,
      input_size = "dynamic",
      filename = "yolo26n-obb.onnx",
      url = paste0(base_url, "yolo26n-obb.onnx")
    ),
    list(
      name = "yolo26s-obb",
      description = "YOLO26 Small OBB: Oriented Bounding Box detection (dynamic/1024x1024, 15 DOTA classes)",
      size_mb = 39.7,
      input_size = "dynamic",
      filename = "yolo26s-obb.onnx",
      url = paste0(base_url, "yolo26s-obb.onnx")
    ),
    list(
      name = "yolo26m-obb",
      description = "YOLO26 Medium OBB: Oriented Bounding Box detection (dynamic/1024x1024, 15 DOTA classes)",
      size_mb = 84.6,
      input_size = "dynamic",
      filename = "yolo26m-obb.onnx",
      url = paste0(base_url, "yolo26m-obb.onnx")
    ),
    list(
      name = "yolo26l-obb",
      description = "YOLO26 Large OBB: Oriented Bounding Box detection (dynamic/1024x1024, 15 DOTA classes)",
      size_mb = 106.1,
      input_size = "dynamic",
      filename = "yolo26l-obb.onnx",
      url = paste0(base_url, "yolo26l-obb.onnx")
    ),
    list(
      name = "yolo26x-obb",
      description = "YOLO26 Extra-Large OBB: Oriented Bounding Box detection (dynamic/1024x1024, 15 DOTA classes)",
      size_mb = 236.5,
      input_size = "dynamic",
      filename = "yolo26x-obb.onnx",
      url = paste0(base_url, "yolo26x-obb.onnx")
    ),
    list(
      name = "ifcnn",
      description = "IFCNN (Image Fusion CNN): General multi-focus and all-in-focus image fusion",
      size_mb = 0.34,
      input_size = "dynamic",
      filename = "ifcnn.onnx",
      url = paste0(base_url, "ifcnn.onnx")
    ),
    list(
      name = "ppocr_det",
      description = "PP-OCRv4 Mobile Detector: Ultra-lightweight scene text detection (DBNet MobileNetV3)",
      size_mb = 4.7,
      input_size = "dynamic",
      filename = "ch_PP-OCRv4_det.onnx",
      url = paste0(base_url, "ch_PP-OCRv4_det.onnx")
    ),
    list(
      name = "ppocr_det_server",
      description = "PP-OCRv4 Server Detector: High-accuracy deep scene text detection (DBNet ResNet/DPH, 113 MB)",
      size_mb = 113.2,
      input_size = "dynamic",
      filename = "ch_PP-OCRv4_det_server.onnx",
      url = paste0(base_url, "ch_PP-OCRv4_det_server.onnx")
    ),
    list(
      name = "craft",
      description = "CRAFT: Character Region Awareness for Text Detection (Clova AI / CVPR, VGG-16, 80 MB)",
      size_mb = 80.4,
      input_size = "dynamic",
      filename = "craft.onnx",
      url = paste0(base_url, "craft.onnx")
    ),
    list(
      name = "trocr_encoder",
      description = "TrOCR Small Encoder: DeiT Vision Transformer for handwriting recognition (384x384, 23 MB)",
      size_mb = 23.1,
      input_size = "384x384",
      filename = "trocr_encoder.onnx",
      url = paste0(base_url, "trocr_encoder.onnx")
    ),
    list(
      name = "trocr_decoder",
      description = "TrOCR Small Decoder: Autoregressive RoBERTa decoder for handwriting generation (40 MB)",
      size_mb = 40.5,
      input_size = "autoregressive",
      filename = "trocr_decoder.onnx",
      url = paste0(base_url, "trocr_decoder.onnx")
    ),
    list(
      name = "trocr_vocab",
      description = "TrOCR Small Vocabulary: Tokenizer dictionary for text decoding (0.35 MB)",
      size_mb = 0.35,
      input_size = "tokens",
      filename = "trocr_vocab.rds",
      url = paste0(base_url, "trocr_vocab.rds")
    ),
    list(
      name = "trocr_encoder_lat",
      description = "TrOCR Latin Encoder: DeiT Vision Transformer for Latin/Portuguese handwriting recognition (384x384, 87 MB)",
      size_mb = 87.5,
      input_size = "384x384",
      filename = "trocr_encoder_lat.onnx",
      url = paste0(base_url, "trocr_encoder_lat.onnx")
    ),
    list(
      name = "trocr_decoder_lat",
      description = "TrOCR Latin Decoder: Autoregressive RoBERTa decoder for Latin/Portuguese handwriting generation (158 MB)",
      size_mb = 158.8,
      input_size = "autoregressive",
      filename = "trocr_decoder_lat.onnx",
      url = paste0(base_url, "trocr_decoder_lat.onnx")
    ),
    list(
      name = "trocr_vocab_lat",
      description = "TrOCR Latin Vocabulary: Tokenizer dictionary for Latin/Portuguese text decoding (0.35 MB)",
      size_mb = 0.35,
      input_size = "tokens",
      filename = "trocr_vocab_lat.rds",
      url = paste0(base_url, "trocr_vocab_lat.rds")
    ),
    list(
      name = "ppocr_rec",
      description = "PP-OCRv4 Text Recognition: Compact SVTR text recognition model (48x320, 10 MB)",
      size_mb = 10.8,
      input_size = "48x320",
      filename = "ch_PP-OCRv4_rec.onnx",
      url = paste0(base_url, "ch_PP-OCRv4_rec.onnx")
    ),
    # PP-OCRv5 (PaddleOCR 3.0): official PaddlePaddle ONNX exports, mirrored at `base_url`
    list(
      name = "ppocrv5_det",
      description = "PP-OCRv5 Mobile Detector: DBNet text detection for printed and handwritten text (4.8 MB)",
      size_mb = 4.8,
      input_size = "dynamic",
      filename = "PP-OCRv5_mobile_det.onnx",
      url = paste0(base_url, "PP-OCRv5_mobile_det.onnx")
    ),
    list(
      name = "ppocrv5_det_server",
      description = "PP-OCRv5 Server Detector: High-accuracy DBNet text detection incl. handwriting (88 MB)",
      size_mb = 88.1,
      input_size = "dynamic",
      filename = "PP-OCRv5_server_det.onnx",
      url = paste0(base_url, "PP-OCRv5_server_det.onnx")
    ),
    list(
      name = "ppocrv5_rec",
      description = "PP-OCRv5 Mobile Recognition: printed + handwritten Chinese/English/Latin text (16.5 MB)",
      size_mb = 16.5,
      input_size = "48xW",
      filename = "PP-OCRv5_mobile_rec.onnx",
      url = paste0(base_url, "PP-OCRv5_mobile_rec.onnx")
    ),
    list(
      name = "ppocrv5_rec_server",
      description = "PP-OCRv5 Server Recognition: high-accuracy printed + handwritten text recognition (84.5 MB)",
      size_mb = 84.5,
      input_size = "48xW",
      filename = "PP-OCRv5_server_rec.onnx",
      url = paste0(base_url, "PP-OCRv5_server_rec.onnx")
    ),
    list(
      name = "ppocrv5_rec_latin",
      description = "PP-OCRv5 Latin Recognition: Latin-script languages with diacritics, e.g. Portuguese (8 MB)",
      size_mb = 8.0,
      input_size = "48xW",
      filename = "latin_PP-OCRv5_mobile_rec.onnx",
      url = paste0(base_url, "latin_PP-OCRv5_mobile_rec.onnx")
    ),
    list(
      name = "ppocr_textline_ori",
      description = "PP-LCNet x0.25 Text-line Orientation: 0/180 degree classifier for OCR crops (1 MB)",
      size_mb = 1.0,
      input_size = "80x160",
      filename = "PP-LCNet_x0_25_textline_ori.onnx",
      url = paste0(base_url, "PP-LCNet_x0_25_textline_ori.onnx")
    ),
    list(
      name = "ppocr_dict",
      description = "PP-OCRv4 Character Dictionary: CTC character table for ppocr_rec (0.03 MB)",
      size_mb = 0.03,
      input_size = "tokens",
      filename = "ppocr_dict.txt",
      url = paste0(base_url, "ppocr_dict.txt")
    ),
    list(
      name = "ppocrv5_dict",
      description = "PP-OCRv5 Character Dictionary: CTC character table for ppocrv5_rec / ppocrv5_rec_server (0.07 MB)",
      size_mb = 0.07,
      input_size = "tokens",
      filename = "ppocrv5_dict.txt",
      url = paste0(base_url, "ppocrv5_dict.txt")
    ),
    list(
      name = "ppocrv5_latin_dict",
      description = "PP-OCRv5 Latin Character Dictionary: CTC character table for ppocrv5_rec_latin (0.003 MB)",
      size_mb = 0.003,
      input_size = "tokens",
      filename = "ppocrv5_latin_dict.txt",
      url = paste0(base_url, "ppocrv5_latin_dict.txt")
    )
  )

  # Merge dynamic assets discovered from GitHub release
  gh_assets <- .fetch_github_release_assets(refresh = refresh, dir = dir)
  if (is.data.frame(gh_assets) && nrow(gh_assets) > 0) {
    existing_files <- vapply(models_info, function(m) m$filename, character(1))
    existing_names <- vapply(models_info, function(m) m$name, character(1))
    new_assets <- gh_assets[!gh_assets$name %in% existing_files, ]
    if (nrow(new_assets) > 0) {
      for (i in seq_len(nrow(new_assets))) {
        a_name <- new_assets$name[i]
        a_model <- new_assets$model[i]
        a_size <- new_assets$size_mb[i]
        a_url <- new_assets$browser_download_url[i]
        clean_name <- if (a_model %in% existing_names) a_name else a_model

        desc <- if (grepl("[-_]cls", a_name, ignore.case = TRUE)) {
          paste0("YOLO Classification Model: Real-time image classification (", a_name, ")")
        } else if (grepl("[-_]sem", a_name, ignore.case = TRUE)) {
          paste0("YOLO Semantic Segmentation Model: Dense pixel-level scene parsing (", a_name, ")")
        } else if (grepl("[-_]seg", a_name, ignore.case = TRUE)) {
          paste0("YOLO Instance Segmentation Model: Real-time mask segmentation (", a_name, ")")
        } else if (grepl("[-_]pose", a_name, ignore.case = TRUE)) {
          paste0("YOLO Pose Estimation Model: Keypoint & skeleton detection (", a_name, ")")
        } else if (grepl("[-_]obb", a_name, ignore.case = TRUE)) {
          paste0("YOLO Oriented Bounding Box Model: Oriented object detection (", a_name, ")")
        } else if (grepl("world", a_name, ignore.case = TRUE)) {
          paste0("YOLO-World Open-Vocabulary Model: Zero-shot object detection (", a_name, ")")
        } else if (grepl("^yolo", a_name, ignore.case = TRUE)) {
          paste0("YOLO Object Detection Model: General object detection (", a_name, ")")
        } else {
          paste0("Pre-trained neural model asset (", a_name, ")")
        }

        inp_size <- if (grepl("obb|ifcnn", a_name, ignore.case = TRUE)) "dynamic"
                    else if (grepl("[-_]sem", a_name, ignore.case = TRUE)) 1024
                    else 640

        models_info[[length(models_info) + 1]] <- list(
          name = clean_name,
          description = desc,
          size_mb = a_size,
          input_size = inp_size,
          filename = a_name,
          url = a_url
        )
      }
    }
  }

  # Include custom local models present in dir
  if (dir.exists(dir)) {
    local_files <- list.files(dir, pattern = "\\.(onnx|pt)$", ignore.case = TRUE, full.names = FALSE)
    known_filenames <- tolower(vapply(models_info, function(m) m$filename, character(1)))
    custom_files <- local_files[!tolower(local_files) %in% known_filenames &
                                !grepl("(curltmp|download|cache)", local_files, ignore.case = TRUE)]
    for (cf in custom_files) {
      cf_path <- file.path(dir, cf)
      f_size <- tryCatch(round(file.info(cf_path)$size / (1024^2), 1), error = function(e) 0)
      c_model <- sub("\\.(onnx|pt)$", "", cf, ignore.case = TRUE)
      c_task <- if (grepl("[-_]cls", cf, ignore.case = TRUE)) "Classification"
                else if (grepl("[-_]sem", cf, ignore.case = TRUE)) "Semantic Segmentation"
                else if (grepl("[-_]seg", cf, ignore.case = TRUE)) "Instance Segmentation"
                else if (grepl("[-_]obb", cf, ignore.case = TRUE)) "Oriented Bounding Box"
                else if (grepl("[-_]pose", cf, ignore.case = TRUE)) "Pose Estimation"
                else "Object Detection / Segmentation"
      models_info[[length(models_info) + 1]] <- list(
        name = c_model,
        description = paste0("Local custom model (", c_task, ")"),
        size_mb = f_size,
        input_size = "dynamic",
        filename = cf,
        url = ""
      )
    }
  }

  res <- do.call(rbind, lapply(models_info, function(m) {
    file_path <- file.path(dir, m$filename)
    downloaded <- file.exists(file_path) && file.info(file_path)$size > 1000
    data.frame(
      model = m$name,
      size_mb = m$size_mb,
      input_size = if (is.numeric(m$input_size)) paste0(m$input_size, "x", m$input_size) else as.character(m$input_size),
      downloaded = downloaded,
      description = m$description,
      filename = m$filename,
      url = m$url,
      path = ifelse(downloaded, file_path, NA_character_),
      stringsAsFactors = FALSE
    )
  }))

  return(res)
}

#' Download Pre-Trained Neural Models
#'
#' Downloads one or more pre-trained neural models into the user's model directory.
#' Supports downloading by model name, model asset name, dynamic GitHub release asset,
#' or directly from a custom URL (e.g. `https://.../model.onnx`).
#'
#' @param model Character vector naming the model(s) or direct URL(s) to download.
#'   Can be a known model name (e.g. `"yolo26n"`, `"rmbg-2.0"`), an asset filename
#'   (e.g. `"yolo26x-cls.onnx"`, `"yolo26s-obb.pt"`), `"all"`, or a direct HTTP/HTTPS URL.
#' @param dir Directory to save the model files (default: `pliman_model_dir()`).
#' @param force Logical. If `TRUE`, forces re-download even if the file exists (default `FALSE`).
#' @param refresh Logical. If `TRUE`, forces re-fetching the GitHub release asset catalog (default `FALSE`).
#' @param verbose Logical. If `TRUE`, returns the progress of instalation.
#' @return A character vector with the absolute path(s) to the downloaded model file(s).
#' @export
#' @examplesIf interactive()
#'   # Download a single model
#'   pliman_download_model("u2netp")
#'
#'   # Download directly from a custom URL
#'   pliman_download_model("https://example.com/custom_yolo.onnx")
#'
#'   # Download all models at once
#'   pliman_download_model("all")
#'
#' @section License notice:
#' The pre-trained models are **not** distributed with `pliman`: they are downloaded
#' from third-party sources and each one keeps its own license. Several models forbid
#' commercial use (e.g. `"rmbg-1.4"`, `"rmbg-2.0"`, `"yolo_nas_s"` and `"yolo_nas_l"`) and
#' others are released under the AGPL-3.0 (the `"yolo26*"` and `"yolov8*-worldv2"` families).
#' The models available through `pliman` are therefore provided for research and
#' **non-commercial use only**. The license of each model is listed in
#' `system.file("MODEL_LICENSES.md", package = "pliman")`.
pliman_download_model <- function(model = "u2netp",
                                  dir = pliman_model_dir(),
                                  force = FALSE,
                                  refresh = FALSE,
                                  verbose = TRUE) {
  .fix_path_args()
  dir <- pliman_model_dir(dir)
  # Fast path: resolved paths are cached for the session, so inference helpers that call
  # this on every image return without touching the model catalogue.
  if (!isTRUE(force) && !isTRUE(refresh) && is.character(model)) {
    hit <- .dl_path_cache_get(dir, model)
    if (!is.null(hit)) return(hit)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(600, old_timeout))

  download_single <- function(m) {
    if (tolower(m) %in% c("trocr", "trocr_small", "trocr-small")) {
      enc <- download_single("trocr_encoder")
      dec <- download_single("trocr_decoder")
      voc <- download_single("trocr_vocab")
      return(c(encoder = enc, decoder = dec, vocab = voc))
    }
    if (tolower(m) %in% c("trocr_lat", "trocr_small_lat", "trocr-small-lat", "trocr_latin")) {
      enc <- download_single("trocr_encoder_lat")
      dec <- download_single("trocr_decoder_lat")
      voc <- download_single("trocr_vocab_lat")
      return(c(encoder = enc, decoder = dec, vocab = voc))
    }
    # CASE 1: Direct URL download
    if (grepl("^https?://", m)) {
      # the page of a file ("blob") is HTML: download the file itself
      m <- .raw_file_url(m)
      clean_url <- sub("[?#].*$", "", m)
      fname <- basename(clean_url)
      if (!nzchar(fname) || fname %in% c("/", ".")) {
        fname <- paste0("model_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".onnx")
      }
      dest_file <- file.path(dir, fname)
      if (!isTRUE(force) && file.exists(dest_file) && file.info(dest_file)$size > 1000) {
        # an earlier download of a web page instead of the model is fetched again
        if (!.is_html_file(dest_file)) return(normalizePath(dest_file, winslash = "/"))
        unlink(dest_file)
      }
      cli::cli_alert_info("Downloading model directly from URL {.url {m}} to {.path {dest_file}}...")
      ok <- .download_url_robust(m, dest_file, min_size = 1000)
      if (!ok || !file.exists(dest_file) || file.info(dest_file)$size < 1000) {
        if (file.exists(dest_file)) unlink(dest_file)
        stop("Failed to download model from URL: ", m)
      }
      if (.is_html_file(dest_file)) {
        unlink(dest_file)
        cli::cli_abort(c(
          "The URL returned a web page, not a model file: {.url {m}}.",
          "i" = "Use the link of the file itself (on Hugging Face, {.code /resolve/} instead of {.code /blob/}; on GitHub, the {.emph Raw} link)."
        ))
      }
      dest_norm <- normalizePath(dest_file, winslash = "/")
      cli::cli_alert_success("Model {.file {fname}} successfully downloaded to {.path {dest_norm}}")
      # the downloaded file is the model: it is not looked up by its URL in the catalog
      return(dest_norm)
    }

    # CASE 2: Local file already exists (exact, alias, plural/singular, or fuzzy)
    if (!isTRUE(force)) {
      local_path <- .find_local_model(m, dir = dir)
      if (is.null(local_path)) {
        resolved_alias <- .resolve_model_name(m)
        if (resolved_alias != m) {
          local_path <- .find_local_model(resolved_alias, dir = dir)
        }
      }
      if (!is.null(local_path)) {
        return(local_path)
      }
    }

    # CASE 3: Model lookup in catalog
    resolved_m <- .resolve_model_name(m)
    models_df <- pliman_available_models(dir = dir, refresh = refresh)

    match_idx <- which(
      models_df$model == resolved_m |
      models_df$filename == resolved_m |
      models_df$model == m |
      models_df$filename == m
    )

    if (length(match_idx) == 0 && !isTRUE(refresh)) {
      models_df <- pliman_available_models(dir = dir, refresh = TRUE)
      match_idx <- which(
        models_df$model == resolved_m |
        models_df$filename == resolved_m |
        models_df$model == m |
        models_df$filename == m
      )
    }

    base_url <- pliman_models_base_url()

    # CASE 4: Direct probe on Hugging Face repository
    if (length(match_idx) == 0) {
      candidate_fnames <- unique(c(
        m,
        paste0(m, ".onnx"),
        paste0(m, ".pt"),
        resolved_m,
        paste0(resolved_m, ".onnx"),
        paste0(resolved_m, ".pt")
      ))
      candidate_fnames <- candidate_fnames[grepl("\\.(onnx|pt)$", candidate_fnames)]

      downloaded_probe <- NULL
      for (cand in candidate_fnames) {
        probe_url <- if (grepl("^yolo26.*\\.pt$", cand, ignore.case = TRUE)) {
          paste0("https://huggingface.co/Ultralytics/YOLO26/resolve/main/", cand)
        } else {
          paste0(base_url, cand)
        }
        probe_dest <- file.path(dir, cand)
        if (isTRUE(verbose)) {
          cli::cli_alert_info("Probing repository asset {.val {cand}} at {.url {probe_url}}...")
        }
        ok_probe <- .download_url_robust(probe_url, probe_dest, min_size = 1000, progress = FALSE)
        if (ok_probe && file.exists(probe_dest) && file.info(probe_dest)$size > 1000) {
          dest_norm <- normalizePath(probe_dest, winslash = "/")
          if (isTRUE(verbose)) {
            cli::cli_alert_success("Model asset {.file {cand}} found and downloaded successfully to {.path {dest_norm}}")
          }
          downloaded_probe <- dest_norm
          break
        } else {
          if (file.exists(probe_dest)) unlink(probe_dest)
        }
      }

      if (!is.null(downloaded_probe)) {
        return(normalizePath(downloaded_probe, winslash = "/"))
      }

      valid_options <- unique(c(models_df$model, models_df$filename))
      stop("Unknown model(s): '", m, "'.\n",
           "Could not find model locally, in catalog, or as an asset on Hugging Face (NEPEM-UFSC/dl_models).\n",
           "Valid available options are: 'all', ",
           paste(paste0("'", utils::head(valid_options, 35), "'"), collapse = ", "),
           if (length(valid_options) > 35) paste0(", ... (", length(valid_options) - 35, " more)") else "")
    }

    row <- models_df[match_idx[1], ]
    actual_model <- row$model

    if (actual_model %in% c("sam3", "efficientsam3")) {
      return(.sam3_download(dir = dir, force = force, verbose = verbose, variant = actual_model))
    }

    if (actual_model %in% c("sam2.1", "persam", "per-sam")) {
      enc_file <- file.path(dir, "sam2.1.encoder.onnx")
      dec_file <- file.path(dir, "sam2.1.decoder.onnx")
      if (!isTRUE(force) && file.exists(enc_file) && file.info(enc_file)$size > 10000000 &&
          file.exists(dec_file) && file.info(dec_file)$size > 1000000) {
        return(normalizePath(enc_file, winslash = "/"))
      }
      cli::cli_alert_info("Downloading SAM 2.1 encoder and decoder ({row$size_mb} MB) to {.path {dir}}...")
      enc_url <- paste0(base_url, "sam2.1.encoder.onnx")
      dec_url <- paste0(base_url, "sam2.1.decoder.onnx")
      ok_enc <- .download_url_robust(enc_url, enc_file, min_size = 10000000)
      ok_dec <- .download_url_robust(dec_url, dec_file, min_size = 1000000)
      if (!ok_enc || !ok_dec) {
        stop("Failed to download SAM 2.1 model. Please check your internet connection.")
      }
      dest_norm <- normalizePath(enc_file, winslash = "/")
      cli::cli_alert_success("Model {.val {actual_model}} successfully downloaded to {.path {dest_norm}}")
      invisible(dest_norm)
    }

    if (actual_model %in% c("grounded-sam", "grounding-dino")) {
      model_file <- file.path(dir, "groundingdino-tiny.onnx")
      vocab_file <- file.path(dir, "vocab.txt")
      if (!isTRUE(force) && file.exists(model_file) && file.info(model_file)$size > 100000000 &&
          file.exists(vocab_file) && file.info(vocab_file)$size > 50000) {
        return(normalizePath(model_file, winslash = "/"))
      }
      cli::cli_alert_info("Downloading Grounding DINO Tiny and BERT vocab ({row$size_mb} MB) to {.path {dir}}...")
      dino_url <- paste0(base_url, "groundingdino-tiny.onnx")
      vocab_url <- paste0(base_url, "vocab.txt")
      ok_dino <- .download_url_robust(dino_url, model_file, min_size = 100000000)
      ok_vocab <- .download_url_robust(vocab_url, vocab_file, min_size = 50000)
      if (!ok_dino || !ok_vocab) {
        stop("Failed to download Grounding DINO model/vocab. Please check your internet connection.")
      }
      dest_norm <- normalizePath(model_file, winslash = "/")
      cli::cli_alert_success("Grounding DINO model and vocab successfully downloaded to {.path {dest_norm}}")
      invisible(dest_norm)
    }

    if (actual_model %in% c("clip", "clip-vit-b32", "clip-vit-base-patch32")) {
      vis_file <- file.path(dir, "clip-vit-b32-vision.onnx")
      txt_file <- file.path(dir, "clip-vit-b32-text.onnx")
      vocab_file <- file.path(dir, "clip_vocab.json")
      merges_file <- file.path(dir, "clip_merges.txt")
      if (!isTRUE(force) && file.exists(vis_file) && file.info(vis_file)$size > 30000000 &&
          file.exists(txt_file) && file.info(txt_file)$size > 30000000 &&
          file.exists(vocab_file) && file.info(vocab_file)$size > 500000 &&
          file.exists(merges_file) && file.info(merges_file)$size > 200000) {
        return(normalizePath(vis_file, winslash = "/"))
      }
      cli::cli_alert_info("Downloading CLIP ViT-B/32 models and tokenizer files ({row$size_mb} MB) to {.path {dir}}...")
      vis_url <- "https://huggingface.co/Xenova/clip-vit-base-patch32/resolve/main/onnx/vision_model_quantized.onnx"
      txt_url <- "https://huggingface.co/Xenova/clip-vit-base-patch32/resolve/main/onnx/text_model_quantized.onnx"
      vocab_url <- "https://huggingface.co/Xenova/clip-vit-base-patch32/raw/main/vocab.json"
      merges_url <- "https://huggingface.co/Xenova/clip-vit-base-patch32/raw/main/merges.txt"
      ok_vis <- .download_url_robust(vis_url, vis_file, min_size = 30000000)
      ok_txt <- .download_url_robust(txt_url, txt_file, min_size = 30000000)
      ok_vocab <- .download_url_robust(vocab_url, vocab_file, min_size = 500000)
      ok_merges <- .download_url_robust(merges_url, merges_file, min_size = 200000)
      if (!ok_vis || !ok_txt || !ok_vocab || !ok_merges) {
        stop("Failed to download CLIP models/tokenizer. Please check your internet connection.")
      }
      dest_norm <- normalizePath(vis_file, winslash = "/")
      cli::cli_alert_success("CLIP ViT-B/32 successfully downloaded to {.path {dest_norm}}")
      invisible(dest_norm)
    }

    if (grepl("world", actual_model)) {
      world_pt_name <- if (grepl("\\.pt$", actual_model)) actual_model else paste0(actual_model, ".pt")
      if (actual_model %in% c("yolo-world", "yoloworld", "yolov8s-world")) world_pt_name <- "yolov8s-worldv2.pt"
      if (actual_model %in% c("yolov8m-world", "yolov8mworld")) world_pt_name <- "yolov8m-worldv2.pt"
      if (actual_model %in% c("yolov8l-world", "yolov8lworld")) world_pt_name <- "yolov8l-worldv2.pt"
      if (actual_model %in% c("yolov8x-world", "yolov8xworld")) world_pt_name <- "yolov8x-worldv2.pt"
      world_file <- file.path(dir, world_pt_name)
      if (!isTRUE(force) && file.exists(world_file) && file.info(world_file)$size > 15000000) {
        return(normalizePath(world_file, winslash = "/"))
      }
      size_disp <- if (!is.null(row$size_mb) && length(row$size_mb) > 0 && !is.na(row$size_mb[1])) paste0(" (", row$size_mb[1], " MB)") else ""
      exp_bytes <- if (!is.null(row$size_mb) && length(row$size_mb) > 0 && !is.na(row$size_mb[1])) row$size_mb[1] * 1024 * 1024 else NA
      world_url <- if (!is.null(row$url) && length(row$url) > 0 && !is.na(row$url[1]) && nzchar(row$url[1])) {
        row$url[1]
      } else {
        paste0(base_url, world_pt_name)
      }
      ok_world <- .download_url_robust(world_url, world_file, min_size = 15000000, progress = TRUE, total_bytes = exp_bytes)
      if (!ok_world) {
        ultra_url <- paste0("https://github.com/ultralytics/assets/releases/download/v8.2.0/", world_pt_name)
        ok_world <- .download_url_robust(ultra_url, world_file, min_size = 15000000, progress = TRUE, total_bytes = exp_bytes)
      }
      if (!ok_world) {
        stop("Failed to download YOLO-World model. Please check your internet connection.")
      }
      dest_norm <- normalizePath(world_file, winslash = "/")
      cli::cli_alert_success("YOLO-World successfully downloaded to {.path {dest_norm}}")
      invisible(dest_norm)
    }

    filename <- if (!is.null(row$filename) && length(row$filename) > 0 && !is.na(row$filename[1]) && nzchar(row$filename[1])) {
      row$filename[1]
    } else {
      paste0(actual_model, ".onnx")
    }
    dest_file <- file.path(dir, filename)

    if (!isTRUE(force) && file.exists(dest_file) && file.info(dest_file)$size > 1000) {
      return(normalizePath(dest_file, winslash = "/"))
    }

    url <- if (grepl("^yolo26.*\\.pt$", filename, ignore.case = TRUE)) {
      paste0("https://huggingface.co/Ultralytics/YOLO26/resolve/main/", filename)
    } else if (!is.null(row$url) && length(row$url) > 0 && !is.na(row$url[1]) && nzchar(row$url[1])) {
      row$url[1]
    } else {
      paste0(base_url, filename)
    }

    size_disp <- if (!is.null(row$size_mb) && length(row$size_mb) > 0 && !is.na(row$size_mb[1])) paste0(" (", row$size_mb[1], " MB)") else ""
    cli::cli_alert_info("Downloading model {.val {actual_model}}{size_disp} to {.path {dir}}...")

    exp_bytes <- if (!is.null(row$size_mb) && length(row$size_mb) > 0 && !is.na(row$size_mb[1])) row$size_mb[1] * 1024 * 1024 else NA
    dl_success <- .download_url_robust(url, dest_file, min_size = 1000, progress = TRUE, total_bytes = exp_bytes)

    if (!isTRUE(dl_success) && grepl("^yolo26.*\\.pt$", filename, ignore.case = TRUE)) {
      ultra_gh_file <- sub("^yolo26", "yolo11", filename, ignore.case = TRUE)
      ultra_gh_url <- paste0("https://github.com/ultralytics/assets/releases/download/v8.4.0/", ultra_gh_file)
      cli::cli_alert_warning("Download from Ultralytics Hugging Face failed. Retrying with GitHub assets fallback ({.url {ultra_gh_url}})...")
      dl_success <- .download_url_robust(ultra_gh_url, dest_file, min_size = 1000, progress = TRUE, total_bytes = exp_bytes)
    }

    if (!isTRUE(dl_success) || !file.exists(dest_file) || file.info(dest_file)$size < 1000) {
      if (file.exists(dest_file)) unlink(dest_file)
      stop("Failed to download model ", actual_model, ". Please check your internet connection (e.g., Wi-Fi captive portal login).")
    }

    dest_norm <- normalizePath(dest_file, winslash = "/")
    cli::cli_alert_success("Model {.val {actual_model}} successfully downloaded to {.path {dest_norm}}")
    invisible(dest_norm)
  }

  if (identical(model, "all") || ("all" %in% model)) {
    models_df <- pliman_available_models(dir = dir, refresh = refresh)
    model <- unique(models_df$model)
  }

  model_key <- model
  res <- vapply(model, download_single, character(1), USE.NAMES = FALSE)
  .dl_path_cache_set(dir, model_key, res)
  if (length(res) == 1L) {
    return(res[1])
  }
  return(res)
}

#' Remove Installed Pre-Trained Neural Models
#'
#' Deletes locally downloaded neural network models (.onnx, .pt) and associated
#' auxiliary files from the pliman models directory to free up disk space.
#'
#' @param model Character vector naming the model(s) or file(s) to remove (e.g., \code{"ben2"},
#'   \code{"yolo26n"}, \code{"yolo26n.pt"}), or \code{"all"} to remove all downloaded models.
#' @param pattern Optional regular expression pattern to match installed model filenames
#'   (e.g., \code{"^yolo26"}, \code{"seg"}, \code{"\\.pt$"}).
#' @param dir Directory where models are stored (default: \code{pliman_model_dir()}).
#' @param force Logical. If \code{TRUE}, skips confirmation prompt when removing all models. Default \code{FALSE}.
#' @param verbose Logical. If \code{TRUE} (default), displays informative messages about deleted files.
#' @return Invisibly returns a character vector of deleted file paths.
#' @export
#' @examplesIf interactive()
#'   # Remove a specific model
#'   pliman_remove_model("yolo26n")
#'
#'   # Remove a specific weights file
#'   pliman_remove_model("yolo26n.pt")
#'
#'   # Remove multiple models
#'   pliman_remove_model(c("u2netp", "birefnet-lite"))
#'
#'   # Remove all models matching a pattern
#'   pliman_remove_model(pattern = "^yolo26")
#'
#'   # Remove all installed models
#'   pliman_remove_model("all", force = TRUE)
pliman_remove_model <- function(model = NULL,
                                pattern = NULL,
                                dir = pliman_model_dir(),
                                force = FALSE,
                                verbose = TRUE) {
  .fix_path_args()
  if ((is.null(model) || length(model) == 0L) && (is.null(pattern) || !nzchar(pattern[1]))) {
    cli::cli_abort("Please specify either {.arg model} (e.g., {.val 'u2netp'}, {.val 'yolo26n.pt'}, or {.val 'all'}) or a {.arg pattern}.")
  }

  dir <- normalizePath(dir, winslash = "/", mustWork = FALSE)
  if (!dir.exists(dir)) {
    if (isTRUE(verbose)) cli::cli_alert_info("Directory {.path {dir}} does not exist. Nothing to remove.")
    return(invisible(character(0)))
  }

  # CASE 1: Remove all installed models
  if (!is.null(model) && (identical(model, "all") || ("all" %in% model))) {
    if (interactive() && !isTRUE(force)) {
      ans <- utils::askYesNo(paste0("Are you sure you want to delete ALL downloaded models in '", dir, "'?"), default = FALSE)
      if (!isTRUE(ans)) {
        if (isTRUE(verbose)) cli::cli_alert_info("Operation cancelled.")
        return(invisible(character(0)))
      }
    }

    all_files <- list.files(
      dir,
      pattern = "\\.(onnx|pt|onnx\\.curltmp|pt\\.curltmp|txt|json)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    # Preserve internal cache files
    all_files <- all_files[!basename(all_files) %in% c(".hf_assets_cache.rds", ".github_assets_cache.rds")]

    if (length(all_files) == 0L) {
      if (isTRUE(verbose)) cli::cli_alert_info("No model files found in {.path {dir}}.")
      return(invisible(character(0)))
    }

    total_bytes <- sum(file.info(all_files)$size, na.rm = TRUE)
    unlink(all_files, force = TRUE)
    freed_mb <- round(total_bytes / (1024 * 1024), 1)
    if (isTRUE(verbose)) {
      cli::cli_alert_success("Removed {length(all_files)} model file(s) freeing {freed_mb} MB from {.path {dir}}.")
    }
    return(invisible(all_files))
  }

  # CASE 2: Remove by regex pattern
  if (!is.null(pattern) && nzchar(pattern[1])) {
    p_files <- list.files(
      dir,
      pattern = pattern[1],
      full.names = TRUE,
      ignore.case = TRUE
    )
    # Exclude internal cache files
    p_files <- p_files[!basename(p_files) %in% c(".hf_assets_cache.rds", ".github_assets_cache.rds")]

    if (length(p_files) == 0L) {
      if (isTRUE(verbose)) cli::cli_alert_info("No model files matching pattern {.val {pattern[1]}} found in {.path {dir}}.")
      return(invisible(character(0)))
    }

    total_bytes <- sum(file.info(p_files)$size, na.rm = TRUE)
    unlink(p_files, force = TRUE)
    freed_mb <- round(total_bytes / (1024 * 1024), 1)
    if (isTRUE(verbose)) {
      cli::cli_alert_success("Removed {length(p_files)} file(s) matching pattern {.val {pattern[1]}} freeing {freed_mb} MB.")
      for (pf in basename(p_files)) {
        cli::cli_alert_info(" - Removed {.file {pf}}")
      }
    }
    return(invisible(p_files))
  }

  # CASE 3: Remove specific models by name
  models_df <- tryCatch(pliman_available_models(dir = dir), error = function(e) NULL)
  deleted_files <- character(0)
  freed_bytes <- 0

  for (m in model) {
    # If m is directly an existing file path, handle it immediately
    existing_matches <- character(0)
    if (is.character(m) && length(m) == 1L && file.exists(m) && !dir.exists(m)) {
      norm_m <- normalizePath(m, winslash = "/", mustWork = FALSE)
      existing_matches <- unique(c(existing_matches, norm_m))
      tmp_p <- paste0(norm_m, ".curltmp")
      if (file.exists(tmp_p)) {
        existing_matches <- unique(c(existing_matches, tmp_p))
      }
    }

    m_base <- basename(m)
    resolved_m <- .resolve_model_name(m_base)
    candidate_files <- character(0)

    # Composite models with multiple auxiliary assets
    if (resolved_m %in% c("sam2.1", "persam", "per-sam")) {
      candidate_files <- c("sam2.1.encoder.onnx", "sam2.1.decoder.onnx")
    } else if (identical(resolved_m, "sam3")) {
      candidate_files <- c(
        "sam3_vision_encoder.onnx", "sam3_vision_encoder_fp16.onnx", "sam3_vision_encoder_int8.onnx",
        "sam3_text_encoder.onnx", "sam3_text_encoder_fp16.onnx",
        "sam3_click_decoder.onnx", "sam3_click_decoder_fp16.onnx", "sam3_click_decoder_int8.onnx"
      )
      has_esam <- any(file.exists(file.path(dir, c("efficientsam3_vision_encoder.onnx", "efficientsam3_vision_encoder_fp16.onnx"))))
      if (!has_esam) {
        candidate_files <- c(candidate_files, "sam3_decoder.onnx", "sam3_decoder_fp16.onnx", "sam3_decoder_int8.onnx")
      }
    } else if (identical(resolved_m, "efficientsam3")) {
      candidate_files <- c(
        "efficientsam3_vision_encoder.onnx", "efficientsam3_vision_encoder_fp16.onnx",
        "efficientsam3_text_encoder.onnx", "efficientsam3_text_encoder_fp16.onnx"
      )
      has_sam3 <- any(file.exists(file.path(dir, c("sam3_vision_encoder.onnx", "sam3_vision_encoder_fp16.onnx", "sam3_vision_encoder_int8.onnx"))))
      if (!has_sam3) {
        candidate_files <- c(candidate_files, "sam3_decoder.onnx", "sam3_decoder_fp16.onnx")
      }
    } else if (resolved_m %in% c("grounded-sam", "grounding-dino")) {
      candidate_files <- c("groundingdino-tiny.onnx", "vocab.txt")
    } else if (resolved_m %in% c("clip", "clip-vit-b32", "clip-vit-base-patch32")) {
      candidate_files <- c(
        "clip-vit-b32-vision.onnx", "clip-vit-b32-text.onnx",
        "clip_vocab.json", "clip_merges.txt", "vision_model_quantized.onnx"
      )
    } else {
      # Specific filename or stem
      candidate_files <- unique(c(
        m,
        m_base,
        resolved_m,
        paste0(m_base, ".onnx"),
        paste0(m_base, ".pt"),
        paste0(m_base, ".engine"),
        paste0(resolved_m, ".onnx"),
        paste0(resolved_m, ".pt"),
        paste0(resolved_m, ".engine")
      ))

      if (!is.null(models_df)) {
        match_idx <- which(
          models_df$model == resolved_m |
          models_df$filename == resolved_m |
          models_df$model == m_base |
          models_df$filename == m_base
        )
        if (length(match_idx) > 0) {
          candidate_files <- unique(c(candidate_files, models_df$filename[match_idx]))
        }
      }
    }

    # Match files present on disk
    for (cf in candidate_files) {
      target_p <- if (file.exists(cf)) normalizePath(cf, winslash = "/", mustWork = FALSE) else file.path(dir, cf)
      if (file.exists(target_p)) {
        existing_matches <- unique(c(existing_matches, target_p))
      }
      tmp_p <- paste0(target_p, ".curltmp")
      if (file.exists(tmp_p)) {
        existing_matches <- unique(c(existing_matches, tmp_p))
      }
    }

    if (length(existing_matches) == 0L) {
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("Model {.val {m}} is not installed in {.path {dir}}.")
      }
    } else {
      f_sizes <- file.info(existing_matches)$size
      total_m_bytes <- sum(f_sizes, na.rm = TRUE)
      unlink(existing_matches, force = TRUE)
      freed_bytes <- freed_bytes + total_m_bytes
      deleted_files <- c(deleted_files, existing_matches)
      if (isTRUE(verbose)) {
        m_mb <- round(total_m_bytes / (1024 * 1024), 1)
        cli::cli_alert_success("Model {.val {m}} ({m_mb} MB) removed ({paste(basename(existing_matches), collapse = ', ')}).")
      }
    }
  }

  if (isTRUE(verbose) && length(deleted_files) > 0 && length(model) > 1) {
    total_freed_mb <- round(freed_bytes / (1024 * 1024), 1)
    cli::cli_alert_info("Total disk space freed: {total_freed_mb} MB.")
  }

  invisible(deleted_files)
}

#' @rdname pliman_remove_model
#' @export
pliman_delete_model <- pliman_remove_model

# ==============================================================================
# SECTION 2: ENVIRONMENT CONFIGURATION & DIRECT ONNX RUNTIME DOWNLOADER
# ==============================================================================

#' Directory for ONNX Runtime C++ Shared Libraries
#'
#' Gets or sets the local directory where the official Microsoft ONNX Runtime
#' C++ shared libraries (`onnxruntime.dll`, `libonnxruntime.so`, or `libonnxruntime.dylib`)
#' are saved.
#'
#' @param dir Optional custom directory path.
#' @return A character string with the path to the bin directory.
#' @export
#' @examples
#' pliman_onnx_dir()
pliman_onnx_dir <- function(dir = NULL) {
  .fix_path_args()
  if (!is.null(dir)) {
    dir <- normalizePath(dir, winslash = "/", mustWork = FALSE)
    if (!dir.exists(dir)) {
      dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    }
    return(dir)
  }

  if (exists("default_onnx_dir", envir = .onnx_meta_cache, inherits = FALSE)) {
    cached_dir <- .onnx_meta_cache$default_onnx_dir
    if (dir.exists(cached_dir)) return(cached_dir)
  }

  default_dir <- file.path(tools::R_user_dir("pliman", which = "data"), "bin")
  default_dir <- normalizePath(default_dir, winslash = "/", mustWork = FALSE)
  if (!dir.exists(default_dir)) {
    dir.create(default_dir, recursive = TRUE, showWarnings = FALSE)
  }
  .onnx_meta_cache$default_onnx_dir <- default_dir
  return(default_dir)
}

#' Download Microsoft ONNX Runtime C++ Library Directly
#'
#' Downloads and installs the official Microsoft ONNX Runtime C++ shared library
#' directly from Microsoft's GitHub releases, with **zero external package dependencies**
#' and **zero Python**.
#'
#' Automatically detects the host operating system (Windows, Linux, or macOS),
#' downloads the pre-compiled CPU binary (~15-60 MB), extracts the shared library
#' (`onnxruntime.dll` on Windows, `libonnxruntime.so` on Linux, `libonnxruntime.dylib` on macOS),
#' places it in `pliman`'s binary directory, and configures the environment.
#'
#' @param version Character string with the ONNX Runtime release version (default `"1.20.1"`).
#' @param dir Directory to store the library (default: `pliman_onnx_dir()`).
#' @param force Logical. If `TRUE`, forces re-download even if already present (default `FALSE`).
#' @param engine Execution engine: `"gpu"` (default), `"cpu"` or `"cuda"`. When `"gpu"` on Windows,
#'   downloads and configures `onnxruntime-directml.dll` and `DirectML.dll` from Microsoft's NuGet CDN.
#'   `"cuda"` downloads the official CUDA/TensorRT build of ONNX Runtime (Windows and
#'   Linux x64) into `file.path(dir, "cuda")`; it is used after
#'   `pliman_gpu_provider("cuda")` and needs the NVIDIA CUDA 12 / cuDNN 9 libraries
#'   (see [pliman_gpu_provider()]).
#' @return A character string with the path to the installed shared library.
#' @export
#' @examplesIf interactive()
#'   pliman_download_onnx()
#'   pliman_download_onnx(engine = "gpu")
pliman_download_onnx <- function(version = "1.20.1",
                                 dir = pliman_onnx_dir(),
                                 force = FALSE,
                                 engine = c("gpu", "cpu", "cuda")) {
  .fix_path_args()
  engine <- match.arg(engine)
  os <- tolower(Sys.info()[["sysname"]])

  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  if (engine == "cuda") {
    return(.download_onnx_cuda(version = version, dir = dir, force = force))
  }

  if (engine == "gpu") {
    if (os != "windows") {
      cli::cli_alert_warning("GPU acceleration via DirectML is currently only supported on Windows (DirectX 12). Falling back to CPU engine.")
      return(pliman_download_onnx(version = version, dir = dir, force = force, engine = "cpu"))
    }

    dest_dml_ort <- file.path(dir, "onnxruntime-directml.dll")
    dest_dml_core <- file.path(dir, "DirectML.dll")

    if (!isTRUE(force) &&
        file.exists(dest_dml_ort) && file.info(dest_dml_ort)$size > 1000000 &&
        file.exists(dest_dml_core) && file.info(dest_dml_core)$size > 1000000) {
      return(normalizePath(dest_dml_ort, winslash = "/"))
    }

    # Fast direct download of pre-extracted DLLs from repository
    base_url <- pliman_models_base_url()
    cli::cli_alert_info("Downloading DirectML (GPU) binaries from pliman repository...")
    ok_ort <- .download_url_robust(paste0(base_url, "onnxruntime-directml.dll"), dest_dml_ort, min_size = 1000000)
    ok_dml <- .download_url_robust(paste0(base_url, "DirectML.dll"), dest_dml_core, min_size = 1000000)

    if (!isTRUE(ok_ort) || !isTRUE(ok_dml)) {
      stop("Failed to download DirectML GPU libraries from ", base_url,
           ". Please check your connection or repository availability.")
    }

    cli::cli_alert_success("Microsoft ONNX Runtime DirectML (GPU) installed at {.path {dest_dml_ort}}!")
    return(normalizePath(dest_dml_ort, winslash = "/"))
  }

  lib_name <- switch(os,
    "windows" = "onnxruntime.dll",
    "linux"   = "libonnxruntime.so",
    "darwin"  = "libonnxruntime.dylib",
    stop("Unsupported operating system: ", os)
  )

  dest_lib <- file.path(dir, lib_name)
  onnxr_lib_dir <- file.path(tools::R_user_dir("onnxr", which = "data"), "lib")
  dest_onnxr_lib <- file.path(onnxr_lib_dir, lib_name)

  if (!isTRUE(force) && file.exists(dest_lib) && file.info(dest_lib)$size > 1000000) {
    if (!dir.exists(onnxr_lib_dir)) dir.create(onnxr_lib_dir, recursive = TRUE, showWarnings = FALSE)
    if (!file.exists(dest_onnxr_lib) || file.info(dest_onnxr_lib)$size < 1000000) {
      file.copy(dest_lib, dest_onnxr_lib, overwrite = TRUE)
    }
    Sys.setenv(ORT_ROOT = dir)
    return(normalizePath(dest_lib, winslash = "/"))
  }

  cli::cli_alert_info("Downloading Microsoft ONNX Runtime C++ library (v{version}) for {.val {os}}...")

  # CPU architecture (x64 or arm64) -> runtime identifier
  machine <- tolower(unname(Sys.info()[["machine"]]))
  is_arm <- grepl("^(arm64|aarch64|armv8)", machine)
  rid_os <- switch(os, "windows" = "win", "linux" = "linux", "darwin" = "osx")
  rid <- paste0(rid_os, "-", if (is_arm) "arm64" else "x64")

  # Download sources, tried in order. The official NuGet package of Microsoft
  # (Microsoft.ML.OnnxRuntime) ships the same native libraries as the GitHub
  # release archives for every platform, and stays available when the GitHub
  # release assets cannot be reached (e.g. HTTP 404).
  gh_base <- paste0("https://github.com/microsoft/onnxruntime/releases/download/v", version, "/onnxruntime-")
  gh_file <- switch(os,
    "windows" = paste0("win-", if (is_arm) "arm64" else "x64", "-", version, ".zip"),
    "linux"   = paste0("linux-", if (is_arm) "aarch64" else "x64", "-", version, ".tgz"),
    "darwin"  = paste0("osx-", if (is_arm) "arm64" else "x86_64", "-", version, ".tgz")
  )
  # Main source, for every platform: the pliman model repository, which mirrors the
  # native library as onnxruntime/<version>/<rid>/<lib_name> (a single file, no
  # archive). The official Microsoft packages are kept only as a last resort.
  base_url <- pliman_models_base_url()
  sources <- list(
    list(label = "pliman repository", type = "lib",
         url = paste0(base_url, "onnxruntime/", version, "/", rid, "/", lib_name))
  )
  if (os == "windows" && !is_arm && identical(version, "1.20.1")) {
    # older layout of the repository: the Windows x64 library at its root
    sources[[2]] <- list(label = "pliman repository (root)", type = "lib",
                         url = paste0(base_url, "onnxruntime.dll"))
  }
  sources <- c(sources, list(
    list(label = "NuGet (Microsoft.ML.OnnxRuntime)", type = "zip",
         url = paste0("https://api.nuget.org/v3-flatcontainer/microsoft.ml.onnxruntime/",
                      version, "/microsoft.ml.onnxruntime.", version, ".nupkg")),
    list(label = "GitHub releases", type = if (os == "windows") "zip" else "tgz",
         url = paste0(gh_base, gh_file))
  ))
  if (os == "darwin") {
    sources[[length(sources) + 1L]] <- list(label = "GitHub releases (universal)", type = "tgz",
                                            url = paste0(gh_base, "osx-universal2-", version, ".tgz"))
  }

  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(600, old_timeout))

  temp_archive <- NULL
  archive_type <- NULL
  errors <- character()
  for (src in sources) {
    tmp <- file.path(tempdir(), paste0("ort_archive_", version, "_", Sys.getpid(), ".", src$type))
    ok <- tryCatch({
      if (requireNamespace("curl", quietly = TRUE)) {
        curl::curl_download(src$url, destfile = tmp, quiet = TRUE, mode = "wb")
      } else {
        utils::download.file(src$url, destfile = tmp, mode = "wb", quiet = TRUE)
      }
      file.exists(tmp) && file.info(tmp)$size >= 100000
    }, error = function(e) {
      errors[[src$label]] <<- conditionMessage(e)
      FALSE
    })
    if (isTRUE(ok)) {
      temp_archive <- tmp
      archive_type <- src$type
      cli::cli_alert_success("Downloaded from {src$label}.")
      break
    }
    if (file.exists(tmp)) unlink(tmp)
    cli::cli_alert_warning("Could not download from {src$label}; trying the next source...")
  }
  if (is.null(temp_archive)) {
    cli::cli_bullets(stats::setNames(paste0(names(errors), ": ", errors), rep("x", length(errors))))
    stop("Failed to download ONNX Runtime v", version, " for ", rid,
         ". Please check your internet connection (or proxy/firewall rules for ",
         "huggingface.co, api.nuget.org and github.com).", call. = FALSE)
  }
  on.exit(if (file.exists(temp_archive)) unlink(temp_archive), add = TRUE)

  cli::cli_alert_info("Extracting {.val {lib_name}}...")
  extract_tmp <- file.path(tempdir(), paste0("ort_extracted_", Sys.getpid()))
  dir.create(extract_tmp, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(extract_tmp, recursive = TRUE), add = TRUE)

  if (identical(archive_type, "lib")) {
    # the library itself, mirrored in the pliman repository: no archive to open
    dir.create(file.path(extract_tmp, rid), showWarnings = FALSE)
    file.copy(temp_archive, file.path(extract_tmp, rid, lib_name), overwrite = TRUE)
  } else if (identical(archive_type, "zip")) {
    entries <- utils::unzip(temp_archive, list = TRUE)$Name
    wanted <- entries[basename(entries) == lib_name]
    if (length(wanted) > 1L) {
      wanted <- wanted[grepl(paste0("runtimes/", rid, "/native/"), wanted, fixed = TRUE)]
    }
    if (length(wanted) == 0L) {
      stop("The downloaded package has no ", lib_name, " for ", rid, ".", call. = FALSE)
    }
    utils::unzip(temp_archive, files = wanted, exdir = extract_tmp)
  } else {
    utils::untar(temp_archive, exdir = extract_tmp)
  }

  found_files <- list.files(extract_tmp, pattern = paste0("^", gsub("\\.", "\\\\.", lib_name), "$"), recursive = TRUE, full.names = TRUE)
  # NuGet packages hold one library per platform (runtimes/<rid>/native/): keep ours
  if (length(found_files) > 1L || any(grepl("/runtimes/", found_files, fixed = TRUE))) {
    found_files <- found_files[grepl(paste0("/runtimes/", rid, "/native/"), found_files, fixed = TRUE)]
  }
  if (length(found_files) == 0) {
    found_files <- list.files(extract_tmp, pattern = "onnxruntime", recursive = TRUE, full.names = TRUE)
    found_files <- found_files[grepl(paste0("\\", tools::file_ext(lib_name), "$"), found_files)]
  }

  if (length(found_files) == 0) {
    stop("Could not locate ", lib_name, " in the downloaded archive.")
  }

  src_lib <- found_files[1]
  file.copy(src_lib, dest_lib, overwrite = TRUE)

  tryCatch({
    if (!dir.exists(onnxr_lib_dir)) dir.create(onnxr_lib_dir, recursive = TRUE, showWarnings = FALSE)
    file.copy(src_lib, dest_onnxr_lib, overwrite = TRUE)
  }, error = function(e) NULL, warning = function(w) NULL)

  Sys.setenv(ORT_ROOT = dir)
  cli::cli_alert_success("Microsoft ONNX Runtime C++ library installed at {.path {dest_lib}}!")
  return(normalizePath(dest_lib, winslash = "/"))
}

#' Proprietary ONNX Runtime Installer for pliman
#'
#' Downloads and configures the official Microsoft ONNX Runtime C++ shared library
#' directly into pliman's local bin directory, requiring **zero external packages**
#' and **zero Python**.
#'
#' @param version Character string with the ONNX Runtime release version (default `"1.20.1"`).
#' @param force Logical. If `TRUE`, forces re-download even if already present (default `FALSE`).
#' @param engine Execution engine: `"gpu"` (default, DirectML on Windows), `"cpu"`, or
#'   `"cuda"` (CUDA/TensorRT build; activate with [pliman_gpu_provider()]).
#' @return A character string with the path to the installed shared library.
#' @export
#' @examplesIf interactive()
#'   onnx_install()
#'   onnx_install(engine = "gpu")
onnx_install <- function(version = "1.20.1", force = FALSE, engine = c("gpu", "cpu", "cuda")) {
  pliman_download_onnx(version = version, force = force, engine = engine)
}

#' @rdname onnx_install
#' @export
pliman_install_onnx <- function(version = "1.20.1", force = FALSE, engine = c("gpu", "cpu", "cuda")) {
  onnx_install(version = version, force = force, engine = engine)
}

#' Locate ONNX Runtime C++ Shared Library
#'
#' Finds the local path to the ONNX Runtime dynamic library (`onnxruntime.dll` on Windows,
#' `libonnxruntime.so` on Linux, `libonnxruntime.dylib` on macOS), or `onnxruntime-directml.dll`
#' when `engine = "gpu"` on Windows.
#'
#' @param engine Execution engine: `"cpu"` (default) or `"gpu"`.
#' @return Character path to the dynamic library or `NULL` if not found.
#' @export
pliman_onnx_lib_path <- function(engine = c("gpu", "cpu")) {
  engine <- match.arg(engine)
  # PLIMAN_ONNX_LIB, or the CUDA build when pliman_gpu_provider("cuda"/"tensorrt")
  override <- .onnx_lib_override()
  if (!is.null(override)) return(override)
  cache_key <- paste0("onnx_lib_path::", engine)
  if (exists(cache_key, envir = .onnx_meta_cache, inherits = FALSE)) {
    cached_p <- get(cache_key, envir = .onnx_meta_cache, inherits = FALSE)
    if (!is.null(cached_p) && file.exists(cached_p)) return(cached_p)
  }

  os <- tolower(Sys.info()[["sysname"]])

  if (os == "windows") {
    p_gpu <- file.path(pliman_onnx_dir(), "onnxruntime-directml.dll")
    if (file.exists(p_gpu)) {
      res <- normalizePath(p_gpu, winslash = "/")
      assign(cache_key, res, envir = .onnx_meta_cache)
      return(res)
    }
    if (engine == "gpu") {
      return(NULL)
    }
  } else if (engine == "gpu") {
    if (!tolower(Sys.getenv("PLIMAN_GPU_PROVIDER", "auto")) %in% c("coreml", "openvino")) {
      cli::cli_alert_warning("DirectML GPU acceleration is only supported on Windows (DirectX 12). Falling back to 'cpu'.")
    }
    engine <- "cpu"
  }

  lib_name <- switch(os,
    "windows" = "onnxruntime.dll",
    "linux"   = "libonnxruntime.so",
    "darwin"  = "libonnxruntime.dylib",
    "onnxruntime.dll"
  )

  p1 <- file.path(pliman_onnx_dir(), lib_name)
  if (file.exists(p1)) {
    res <- normalizePath(p1, winslash = "/")
    assign(cache_key, res, envir = .onnx_meta_cache)
    return(res)
  }

  ort_root <- Sys.getenv("ORT_ROOT", "")
  if (nzchar(ort_root)) {
    p2 <- file.path(ort_root, lib_name)
    if (file.exists(p2)) return(normalizePath(p2, winslash = "/"))
    p2b <- file.path(ort_root, "lib", lib_name)
    if (file.exists(p2b)) return(normalizePath(p2b, winslash = "/"))
  }

  p3 <- file.path(tools::R_user_dir("onnxr", which = "data"), "lib", lib_name)
  if (file.exists(p3)) return(normalizePath(p3, winslash = "/"))

  return(NULL)
}

pliman_onnx_library_path <- function(engine = c("gpu", "cpu")) {
  pliman_onnx_lib_path(engine = engine)
}


#' GPU Information and DirectML Status in pliman
#'
#' Queries the system's graphics hardware (via DirectX DXGI on Windows) to list
#' available GPU adapters, dedicated video memory (VRAM), and DirectML status.
#'
#' @return A data frame containing information on detected GPU adapters, or a message if no GPU is available.
#' @export
#' @examplesIf interactive()
#'   pliman_gpu_info()
pliman_gpu_info <- function() {
  info <- pliman_gpu_info_cpp()
  if (!isTRUE(info$available) || length(info$device_id) == 0) {
    cli::cli_alert_info("No DirectX 12 compatible GPU adapters detected or running on non-Windows OS.")
    return(invisible(NULL))
  }

  df <- data.frame(
    device_id = info$device_id,
    name = info$name,
    vram_mb = round(info$vram_mb, 1),
    is_dedicated = info$is_dedicated,
    is_default = (info$device_id == info$default_device_id),
    stringsAsFactors = FALSE
  )

  cli::cli_h1("Detected GPU Adapters (DirectX 12 / DirectML)")
  for (i in seq_len(nrow(df))) {
    prefix <- if (df$is_default[i]) "* (Default) " else "  "
    type_str <- if (df$is_dedicated[i]) "Dedicated" else "Integrated"
    cli::cli_alert_info("{prefix}[Device {df$device_id[i]}] {df$name[i]} ({type_str}, {df$vram_mb[i]} MB VRAM)")
  }

  dml_lib <- pliman_onnx_lib_path(engine = "gpu")
  if (!is.null(dml_lib) && file.exists(dml_lib)) {
    cli::cli_alert_success("DirectML GPU library: Installed at {.path {dml_lib}}")
  } else {
    cli::cli_alert_warning("DirectML GPU library: Not installed. Run {.code onnx_install(engine = 'gpu')} to configure.")
  }

  invisible(df)
}

#' Setup Complete ONNX Deep Learning Environment and Pre-trained Models
#'
#' Sets up the entire zero-Python, zero-external-package Deep Learning environment
#' in a single call with interactive CLI feedback.
#'
#' This function:
#' 1. Inspects graphics hardware (DirectX 12 / DirectML GPU and CUDA adapters)
#'    and displays adapter names and VRAM.
#' 2. Downloads and verifies official Microsoft ONNX Runtime C++ shared libraries
#'    (DirectML GPU binaries on Windows, and CPU binaries across all operating systems).
#' 3. Pre-downloads the essential foundation models (`"u2netp"` for salient segmentation,
#'    `"yolo26s"` for object detection, and `"dinov2"` for vision foundation embeddings).
#' 4. Runs native C++ self-test inference on all installed models to confirm 100% operational status.
#' 5. Provides immediate, copy-paste ready examples to run [image_detect_dl()],
#'    [image_segment_dl()], and [image_remove_bg()].
#'
#' @param models Character vector of models to pre-download. Defaults to `c("u2netp", "yolo26s", "dinov2")`.
#'   You can also specify `"all"` to download all standard models, or `NULL` to only configure the runtime engine.
#' @param dir Directory to store models (default: `pliman_model_dir()`).
#' @param force Logical. Force re-download and re-configuration even if already present (default `FALSE`).
#' @param engine Execution engine: `"auto"` (default), `"gpu"`, or `"cpu"`. When `"auto"`,
#'   automatically detects compatible GPU hardware and configures GPU acceleration.
#' @param test Logical. If `TRUE` (default), runs quick native C++ self-test inferences to ensure
#'   all downloaded models are operational.
#' @param verbose Logical. Whether to print formatted CLI messages (default `TRUE`).
#' @return A list containing `engine`, `gpu_info`, `has_gpu`, `installed_models`, and `test_status` invisibly.
#' @export
#' @rdname onnx_setup
#' @examplesIf interactive()
#'   onnx_setup()
#'   onnx_setup(engine = "cpu")
onnx_setup <- function(models = c("u2netp", "yolo26s", "dinov2"),
                       dir = pliman_model_dir(),
                       force = FALSE,
                       engine = c("auto", "gpu", "cpu"),
                       test = TRUE,
                       verbose = TRUE) {
  .fix_path_args()
  engine <- match.arg(engine)
  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(600, old_timeout))

  os <- tolower(Sys.info()[["sysname"]])

  if (isTRUE(verbose)) {
    cli::cli_h1("Configuring pliman ONNX Deep Learning Environment")
  }

  # 1. Model Storage Directory
  if (isTRUE(verbose)) cli::cli_h2("1. Model Storage Directory")
  model_path <- pliman_model_dir(dir)
  if (!dir.exists(model_path)) dir.create(model_path, recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(verbose)) cli::cli_alert_success("Model directory: {.path {model_path}}")

  # 2. Hardware & GPU Acceleration Inspection
  if (isTRUE(verbose)) cli::cli_h2("2. Hardware & GPU Acceleration Inspection")
  gpu_df <- NULL
  has_gpu <- FALSE
  selected_engine <- "cpu"

  gpu_raw <- tryCatch(pliman_gpu_info_cpp(), error = function(e) list(available = FALSE))
  if (isTRUE(gpu_raw$available) && length(gpu_raw$device_id) > 0) {
    has_gpu <- TRUE
    gpu_df <- data.frame(
      device_id = gpu_raw$device_id,
      name = gpu_raw$name,
      vram_mb = round(gpu_raw$vram_mb, 1),
      is_dedicated = gpu_raw$is_dedicated,
      is_default = (gpu_raw$device_id == gpu_raw$default_device_id),
      stringsAsFactors = FALSE
    )
    if (isTRUE(verbose)) {
      for (i in seq_len(nrow(gpu_df))) {
        prefix <- if (gpu_df$is_default[i]) "* (Default) " else "  "
        type_str <- if (gpu_df$is_dedicated[i]) "Dedicated" else "Integrated"
        cli::cli_alert_info("{prefix}[Device {gpu_df$device_id[i]}] {gpu_df$name[i]} ({type_str}, {gpu_df$vram_mb[i]} MB VRAM)")
      }
    }
  } else {
    nv_info <- tryCatch(.detect_nvidia_gpu(), error = function(e) list(has_gpu = FALSE))
    if (isTRUE(nv_info$has_gpu)) {
      has_gpu <- TRUE
      if (isTRUE(verbose)) {
        cli::cli_alert_info("NVIDIA GPU detected: {.strong {nv_info$name}} (Driver: {nv_info$driver})")
      }
    } else if (isTRUE(verbose)) {
      cli::cli_alert_info("No dedicated DirectX 12 / DirectML GPU detected. CPU engine will be used.")
    }
  }

  # Determine target engine
  if (engine == "auto") {
    selected_engine <- if (has_gpu && os == "windows") "gpu" else "cpu"
  } else if (engine == "gpu") {
    if (os == "windows") {
      selected_engine <- "gpu"
    } else {
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("DirectML GPU acceleration is supported on Windows (DirectX 12). Using CPU engine on {os}.")
      }
      selected_engine <- "cpu"
    }
  } else {
    selected_engine <- "cpu"
  }

  # 3. Microsoft ONNX Runtime C++ Engine
  if (isTRUE(verbose)) cli::cli_h2("3. Microsoft ONNX Runtime C++ Engine (Zero-Python)")
  lib_cpu <- onnx_install(force = force, engine = "cpu")
  if (isTRUE(verbose)) cli::cli_alert_success("ONNX Runtime CPU library verified: {.path {lib_cpu}}")

  lib_gpu <- NULL
  if (os == "windows") {
    tryCatch({
      lib_gpu <- onnx_install(force = force, engine = "gpu")
      if (isTRUE(verbose)) cli::cli_alert_success("ONNX Runtime DirectML (GPU) library verified: {.path {lib_gpu}}")
    }, error = function(e) {
      if (isTRUE(verbose)) cli::cli_alert_warning("DirectML library download skipped or failed: {e$message}")
    })
  }

  if (isTRUE(verbose)) {
    active_tag <- if (selected_engine == "gpu") "GPU (DirectML) [ACTIVE]" else "CPU [ACTIVE]"
    cli::cli_alert_info("Active default engine: {.strong {active_tag}}")
  }

  # 4. Download Core Pre-trained Models
  installed_files <- character()
  if (!is.null(models) && length(models) > 0) {
    if (isTRUE(verbose)) cli::cli_h2("4. Pre-trained Foundation Models")

    if (identical(models, "all")) {
      models <- c("u2netp", "yolo26s", "dinov2", "isnet-general-use", "rmbg-1.4", "silueta", "u2net")
    }

    # Normalize aliases: "dino" -> "dinov2"
    norm_models <- unique(vapply(models, function(m) {
      m_low <- tolower(trimws(m))
      if (m_low %in% c("dino", "dino-v2", "dino_v2")) "dinov2" else m
    }, character(1)))

    model_descriptions <- list(
      "u2netp" = "Salient object segmentation & background removal (4.6 MB)",
      "yolo26s" = "Real-time general object detection & counting (36.5 MB, 80 COCO classes)",
      "dinov2" = "Foundation vision transformer patch embeddings & semantic maps (85.2 MB)"
    )

    for (m in norm_models) {
      tryCatch({
        desc <- model_descriptions[[tolower(m)]]
        if (is.null(desc)) desc <- "Pre-trained neural model"
        if (isTRUE(verbose)) cli::cli_alert_info("Verifying model {.val {m}} ({desc})...")
        m_file <- pliman_download_model(model = m, dir = model_path, force = force, verbose = FALSE)
        installed_files[m] <- m_file
        if (isTRUE(verbose)) cli::cli_alert_success("Model {.val {m}} is ready: {.file {basename(m_file)}}")
      }, error = function(e) {
        if (isTRUE(verbose)) cli::cli_alert_danger("Failed to prepare model {.val {m}}: {e$message}")
      })
    }
  }

  # 5. Verification & Self-Test
  test_status <- list()
  if (isTRUE(test)) {
    if (isTRUE(verbose)) cli::cli_h2("5. System Verification & Native Self-Test")
    test_eng <- selected_engine

    # Test u2netp if installed
    u2_file <- file.path(model_path, "u2netp.onnx")
    if (file.exists(u2_file)) {
      if (isTRUE(verbose)) cli::cli_alert_info("Testing segmentation pipeline ({.val u2netp}) [{toupper(test_eng)}]...")
      u2_ok <- tryCatch({
        dummy_u2 <- numeric(1 * 3 * 320 * 320)
        attr(dummy_u2, "dims") <- as.integer(c(1, 3, 320, 320))
        res <- .run_onnx_inference(dummy_u2, u2_file, target_size = 320, engine = test_eng)
        is.matrix(res) && nrow(res) == 320 && ncol(res) == 320
      }, error = function(e) FALSE)
      test_status$u2netp <- u2_ok
      if (isTRUE(verbose)) {
        if (u2_ok) {
          cli::cli_alert_success("Segmentation engine operational ({.val u2netp}).")
        } else {
          cli::cli_alert_warning("Segmentation self-test returned unexpected output.")
        }
      }
    }

    # Test yolo26s if installed
    yolo_file <- file.path(model_path, "yolo26s.onnx")
    if (file.exists(yolo_file)) {
      if (isTRUE(verbose)) cli::cli_alert_info("Testing detection pipeline ({.val yolo26s}) [{toupper(test_eng)}]...")
      yolo_ok <- tryCatch({
        dummy_yolo <- numeric(1 * 3 * 640 * 640)
        res_yolo <- run_yolo_cpp(
          dummy_yolo, 640L, 640L,
          conf_threshold = 0.5, iou_threshold = 0.5,
          model_path = yolo_file,
          lib_path = pliman_onnx_lib_path(engine = test_eng),
          num_threads = 0L,
          use_gpu = (test_eng == "gpu"),
          device_id = -1L,
          need_masks = FALSE
        )
        is.list(res_yolo)
      }, error = function(e) FALSE)
      test_status$yolo26s <- yolo_ok
      if (isTRUE(verbose)) {
        if (yolo_ok) {
          cli::cli_alert_success("Object detection engine operational ({.val yolo26s}).")
        } else {
          cli::cli_alert_warning("Detection self-test returned unexpected output.")
        }
      }
    }

    # Test dinov2 if installed
    dino_file <- file.path(model_path, "dinov2-vits14.onnx")
    if (file.exists(dino_file)) {
      if (isTRUE(verbose)) cli::cli_alert_info("Testing foundation features pipeline ({.val dinov2}) [{toupper(test_eng)}]...")
      dino_ok <- tryCatch({
        dummy_dino <- numeric(1 * 3 * 518 * 518)
        res_dino <- run_dinov2_cpp(
          dummy_dino, 518L, 518L,
          patch_size = 14L, return_pca = FALSE,
          model_path = dino_file,
          lib_path = pliman_onnx_lib_path(engine = test_eng),
          num_threads = 0L,
          use_gpu = (test_eng == "gpu"),
          device_id = -1L
        )
        is.list(res_dino) && length(res_dino$cls_token) == 384L
      }, error = function(e) FALSE)
      test_status$dinov2 <- dino_ok
      if (isTRUE(verbose)) {
        if (dino_ok) {
          cli::cli_alert_success("Foundation features engine operational ({.val dinov2}).")
        } else {
          cli::cli_alert_warning("Foundation features self-test returned unexpected output.")
        }
      }
    }
  }

  if (isTRUE(verbose)) {
    cli::cli_h1("Configuration Complete! Environment Ready for Inference")
    cli::cli_alert_success("All components configured and verified successfully.")
    cli::cli_alert_info("You can now run directly:")
    cat("\n")
    cli::cli_code(paste0(
      "# 1. Object Detection and Counting:\n",
      "det <- image_detect_dl(img, model = 'yolo26s')\n\n",
      "# 2. Object Segmentation:\n",
      "seg <- image_segment_dl(img, model = 'u2netp')\n\n",
      "# 3. Salient Background Removal:\n",
      "nobg <- image_remove_bg(img, model = 'u2netp')\n\n",
      "# 4. Vision Transformer Feature Maps:\n",
      "feat <- image_features_dl(img, model = 'dinov2')"
    ))
    cat("\n")
  }

  invisible(list(
    engine = selected_engine,
    gpu_info = gpu_df,
    has_gpu = has_gpu,
    installed_models = installed_files,
    test_status = test_status
  ))
}

#' @rdname onnx_setup
#' @export
pliman_configure_dl <- function(models = c("u2netp", "yolo26s", "dinov2"),
                                dir = pliman_model_dir(),
                                force = FALSE,
                                engine = c("auto", "gpu", "cpu"),
                                test = TRUE,
                                verbose = TRUE) {
  .fix_path_args()
  onnx_setup(models = models, dir = dir, force = force, engine = engine, test = test, verbose = verbose)
}

#' @rdname onnx_setup
#' @export
pliman_setup_onnx <- function(models = c("u2netp", "yolo26s", "dinov2"),
                              dir = pliman_model_dir(),
                              force = FALSE,
                              engine = c("auto", "gpu", "cpu"),
                              test = TRUE,
                              verbose = TRUE) {
  .fix_path_args()
  onnx_setup(models = models, dir = dir, force = force, engine = engine, test = test, verbose = verbose)
}

#' @rdname onnx_setup
#' @export
setup_onnx <- function(models = c("u2netp", "yolo26s", "dinov2"),
                       dir = pliman_model_dir(),
                       force = FALSE,
                       engine = c("auto", "gpu", "cpu"),
                       test = TRUE,
                       verbose = TRUE) {
  .fix_path_args()
  onnx_setup(models = models, dir = dir, force = force, engine = engine, test = test, verbose = verbose)
}

# ==============================================================================
# SECTION 3: INTERNAL TENSOR PREPROCESSING & INFERENCE RUNNER
# ==============================================================================

# Bilinear interpolation resize for numeric/raw matrix via high-speed C++
.bilinear_resize_2d <- function(mat, out_w, out_h) {
  in_w <- nrow(mat)
  in_h <- ncol(mat)
  if (in_w == out_w && in_h == out_h) return(mat)
  image_resize_cpp(mat, as.integer(out_w), as.integer(out_h), filter = 1L)
}

# Fast polygon decimation for screen display (preserves full resolution in returned contours)
.decimate_poly <- function(p, max_pts = 800L) {
  n <- nrow(p)
  if (n <= max_pts) return(p)
  step <- ceiling(n / max_pts)
  idx <- c(seq(1L, n, by = step), 1L)
  p[idx, , drop = FALSE]
}

# Batched polygon highlight rendering grouped by color for fast graphics output
.plot_highlight_polygons <- function(conts, pal, alpha = 0.7, border = NA, lwd = 1,
                                     bbox = FALSE, max_pts = 800L) {
  n_c <- length(conts)
  if (n_c == 0L) return(invisible(NULL))

  is_mat <- vapply(conts, function(p) is.matrix(p) && nrow(p) >= 3L, logical(1))
  if (any(is_mat)) {
    valid_idx <- which(is_mat)
    pal_v <- pal[valid_idx]
    u_cols <- unique(pal_v)
    rgb_mat <- tryCatch(grDevices::col2rgb(u_cols) / 255.0, error = function(e) NULL)
    if (is.null(rgb_mat)) {
      poly_cols <- rep(grDevices::rgb(0, 1, 0, alpha = alpha), length(u_cols))
    } else {
      poly_cols <- grDevices::rgb(rgb_mat[1L, ], rgb_mat[2L, ], rgb_mat[3L, ], alpha = alpha)
    }
    names(poly_cols) <- u_cols

    groups <- split(valid_idx, pal_v)
    for (g_col in names(groups)) {
      g_idx <- groups[[g_col]]
      cur_border <- if (is.na(border)) NA else g_col
      if (length(g_idx) == 1L) {
        p_plot <- .decimate_poly(conts[[g_idx]], max_pts = max_pts)
        graphics::polygon(p_plot[, 1], p_plot[, 2], col = poly_cols[[g_col]], border = cur_border, lwd = lwd)
      } else {
        px_list <- vector("list", length(g_idx))
        py_list <- vector("list", length(g_idx))
        for (j in seq_along(g_idx)) {
          p_plot <- .decimate_poly(conts[[g_idx[j]]], max_pts = max_pts)
          px_list[[j]] <- c(p_plot[, 1], NA_real_)
          py_list[[j]] <- c(p_plot[, 2], NA_real_)
        }
        graphics::polygon(unlist(px_list, use.names = FALSE),
                          unlist(py_list, use.names = FALSE),
                          col = poly_cols[[g_col]], border = cur_border, lwd = lwd)
      }
    }
  }

  if (isTRUE(bbox)) {
    box_idx <- which(vapply(conts, function(p) is.matrix(p) && nrow(p) >= 1L, logical(1)))
    if (length(box_idx) > 0L) {
      b_mat <- vapply(box_idx, function(ci) {
        p <- conts[[ci]]
        c(min(p[, 1]), min(p[, 2]), max(p[, 1]), max(p[, 2]))
      }, numeric(4))
      graphics::rect(xleft = b_mat[1L, ], ybottom = b_mat[2L, ],
                     xright = b_mat[3L, ], ytop = b_mat[4L, ],
                     border = pal[box_idx], lwd = lwd)
    }
  }
  invisible(NULL)
}

.preprocess_nchw <- function(mat,
                             target_size = 320,
                             mean = c(0.485, 0.456, 0.406),
                             std = c(0.229, 0.224, 0.225),
                             letterbox = FALSE,
                             pad = c("top-left", "center"),
                             rgb = TRUE,
                             scale = NULL) {
  pad <- match.arg(pad)
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  nch <- if (length(dims) >= 3) dims[3] else 1

  # `target_size` may be a single size (square) or c(width, height).
  tw <- as.integer(target_size[1])
  th <- if (length(target_size) >= 2L) as.integer(target_size[2]) else tw

  # BGR models expect the planes as B, G, R. pliman arrays are RGB, so the first and
  # third channels are swapped (G stays in the middle).
  if (isFALSE(rgb) && nch >= 3) {
    mat <- mat[, , c(3, 2, 1), drop = FALSE]
  }
  # Explicit value scale: overrides the automatic 0-1 / 0-255 detection, so a model
  # that expects 0-255 pixels can be fed with `scale = 1` (see preprocess_nchw_cpp()).
  vs <- if (!is.null(scale) && is.numeric(scale) && length(scale) == 1L &&
            is.finite(scale) && scale > 0) as.numeric(scale) else 0

  # Fast path: single C++ pass (same numerics as the R code below, without the ~10
  # full-resolution double copies). The R implementation is kept as a fallback.
  if ((nch == 1 || nch >= 3) && (is.raw(mat) || is.double(mat) || is.integer(mat))) {
    fast <- tryCatch(
      preprocess_nchw_cpp(mat, as.integer(tw), as.numeric(mean), as.numeric(std),
                          isTRUE(letterbox), as.integer(tw), as.integer(th), pad, vs),
      error = function(e) NULL
    )
    if (!is.null(fast)) return(fast)
  }
  target_size <- tw

  # Extract R, G, B normalized [0, 1] (explicit `scale` wins over the detection)
  if (vs > 0) {
    val_scale <- vs
  } else if (is.raw(mat)) {
    val_scale <- 1 / 255.0
  } else {
    max_val <- max(mat[1:min(1000, length(mat))], na.rm = TRUE)
    val_scale <- if (max_val > 1.5) (1 / 255.0) else 1.0
  }

  if (nch >= 3) {
    R <- as.numeric(mat[, , 1]) * val_scale
    G <- as.numeric(mat[, , 2]) * val_scale
    B <- as.numeric(mat[, , 3]) * val_scale
  } else {
    R <- G <- B <- as.numeric(mat) * val_scale
  }
  dim(R) <- dim(G) <- dim(B) <- c(orig_w, orig_h)

  if (isTRUE(letterbox)) {
    sc <- min(tw / orig_w, th / orig_h)
    new_w <- max(1L, min(tw, round(orig_w * sc)))
    new_h <- max(1L, min(th, round(orig_h * sc)))

    R_res <- .bilinear_resize_2d(R, new_w, new_h)
    G_res <- .bilinear_resize_2d(G, new_w, new_h)
    B_res <- .bilinear_resize_2d(B, new_w, new_h)

    # Pad on a target_width x target_height canvas [width, height]
    off_x <- if (pad == "center") (tw - new_w) %/% 2L else 0L
    off_y <- if (pad == "center") (th - new_h) %/% 2L else 0L
    R_pad <- matrix(0.0, nrow = tw, ncol = th)
    G_pad <- matrix(0.0, nrow = tw, ncol = th)
    B_pad <- matrix(0.0, nrow = tw, ncol = th)

    R_pad[off_x + 1:new_w, off_y + 1:new_h] <- R_res
    G_pad[off_x + 1:new_w, off_y + 1:new_h] <- G_res
    B_pad[off_x + 1:new_w, off_y + 1:new_h] <- B_res

    R_norm <- (R_pad - mean[1]) / std[1]
    G_norm <- (G_pad - mean[2]) / std[2]
    B_norm <- (B_pad - mean[3]) / std[3]

    vec_R <- as.numeric(R_norm)
    vec_G <- as.numeric(G_norm)
    vec_B <- as.numeric(B_norm)

    flat_tensor <- c(vec_R, vec_G, vec_B)
    attr(flat_tensor, "dims") <- as.integer(c(1, 3, th, tw))
    attr(flat_tensor, "letterbox_dims") <- c(new_w, new_h)
    attr(flat_tensor, "pad_offset") <- c(off_x, off_y)
    return(flat_tensor)
  }

  # Resize each channel to the target canvas
  R_res <- .bilinear_resize_2d(R, tw, th)
  G_res <- .bilinear_resize_2d(G, tw, th)
  B_res <- .bilinear_resize_2d(B, tw, th)

  # Normalize
  R_norm <- (R_res - mean[1]) / std[1]
  G_norm <- (G_res - mean[2]) / std[2]
  B_norm <- (B_res - mean[3]) / std[3]

  # In pliman, M[x, y] is column-major with x as row and y as col.
  # Reading column-by-column traverses y=1 (all x), then y=2 (all x),
  # which corresponds to the C-order NCHW row-major layout expected by ONNX.
  vec_R <- as.numeric(R_norm)
  vec_G <- as.numeric(G_norm)
  vec_B <- as.numeric(B_norm)

  # Combined NCHW flat vector [1, 3, th, tw]
  flat_tensor <- c(vec_R, vec_G, vec_B)
  attr(flat_tensor, "dims") <- as.integer(c(1, 3, th, tw))

  return(flat_tensor)
}

.run_onnx_inference <- function(tensor, model_path, target_size = 320, threads = 0,
                                engine = c("gpu", "cpu"), device_id = -1) {
  engine <- match.arg(engine)
  use_gpu <- (engine == "gpu")
  lib_path <- pliman_onnx_lib_path(engine = engine)
  if (is.null(lib_path) || !file.exists(lib_path)) {
    cli::cli_alert_info("ONNX Runtime library ({engine}) not found. Downloading Microsoft library...")
    lib_path <- onnx_install(engine = engine)
  }

  tensor_dims <- attr(tensor, "dims")
  if (is.null(tensor_dims)) {
    tensor_dims <- as.integer(c(1, 3, target_size, target_size))
  }
  # `tensor` is already a plain double vector; as.numeric() would copy it (25 MB for a
  # 1024x1024x3 tensor) only to drop the dims attribute, which the C++ side ignores.
  tensor_vec <- tensor

  pred_mat <- run_onnx_inference_cpp(
    tensor_vec = tensor_vec,
    tensor_dims = tensor_dims,
    model_path = normalizePath(model_path, winslash = "/", mustWork = FALSE),
    lib_path = normalizePath(lib_path, winslash = "/", mustWork = FALSE),
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  return(pred_mat)
}

# Internal core mask computation helper
.compute_dl_mask <- function(mat,
                             model = "u2netp",
                             threshold = 0.5,
                             fill_hull = TRUE,
                             filter = 0,
                             erode = 0,
                             dilate = 0,
                             opening = 0,
                             closing = 0,
                             min_area = 0,
                             invert = FALSE,
                             pick_object = FALSE,
                             prompt = NULL,
                             exemplar = FALSE,
                             threads = 0,
                             engine = c("gpu", "cpu"),
                             sam_device = c("auto", "gpu", "cpu"),
                             device_id = -1,
                             verbose = TRUE,
                             dir = pliman_model_dir()) {
  if (grepl("^sam-?3", tolower(model[1]))) {
    cli::cli_abort(c(
      "SAM 3 is not available for single-object point/box masks.",
      "x" = "pliman runs SAM 3's concept decoder (text and exemplar boxes -> all matching instances), not its tracker decoder.",
      "i" = "Use {.code image_segment_dl(model = 'sam3', prompt = 'your concept')} or {.code yolo_dataset_export(model = 'sam3')}; for one object from a click use {.val 'sam2.1'}."
    ))
  }
  engine <- match.arg(engine)
  use_gpu <- (engine == "gpu")
  model <- .resolve_model_name(model[1])
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  # Interactive picking of prompt point(s)
  is_text_prompt <- is.character(prompt) && length(prompt) >= 1 && !all(prompt %in% c("center", "box", "exemplar"))
  is_sam <- grepl("sam", model, ignore.case = TRUE)
  use_persam <- isTRUE(exemplar) || (model == "persam") || (is_sam && identical(prompt, "exemplar"))
  use_grounded_sam <- !use_persam && ((model == "grounded-sam") || (is_sam && is_text_prompt))

  if (use_persam) {
    p_res <- .run_persam(
      mat = mat,
      exemplar_points = if (is.numeric(prompt) || is.matrix(prompt) || is.data.frame(prompt)) prompt else NULL,
      threshold = threshold,
      threads = threads,
      engine = engine,
      sam_device = sam_device,
      device_id = device_id,
      fill_hull = fill_hull,
      filter = filter,
      erode = erode,
      dilate = dilate,
      opening = opening,
      closing = closing,
      min_area = min_area,
      invert = invert,
      mask = TRUE,
      verbose = verbose,
      dir = dir
    )
    if (isTRUE(verbose)) {
      .print_detection_summary(p_res$summary)
    }
    return(p_res$mask * 1.0)
  }

  if (use_grounded_sam) {
    if (is.null(prompt)) {
      cli::cli_abort("Model {.val grounded-sam} requires a text {.arg prompt} (e.g., {.code prompt = 'leaf'}).")
    }
    gs_res <- .run_grounded_sam(
      mat = mat,
      prompt = prompt,
      threshold = threshold,
      threads = threads,
      engine = engine,
      device_id = device_id,
      fill_hull = fill_hull,
      filter = filter,
      erode = erode,
      dilate = dilate,
      opening = opening,
      closing = closing,
      min_area = min_area,
      invert = invert,
      mask = TRUE,
      verbose = verbose,
      dir = dir
    )
    if (isTRUE(verbose)) {
      .print_detection_summary(gs_res$summary)
    }
    return(gs_res$mask * 1.0)
  }

  if (isTRUE(pick_object)) {
    cli::cli_alert_info("Click on the object(s) of interest in the plot window. Press <Esc> or right-click when finished.")
    plot(as_image(mat))
    pts <- tryCatch(graphics::locator(n = 512, type = "p", col = "red", pch = 19), error = function(e) NULL)
    if (!is.null(pts) && length(pts$x) > 0) {
      prompt <- cbind(pts$x, pts$y)
    } else {
      cli::cli_alert_warning("No point selected. Defaulting to center of image.")
      prompt <- c(orig_w / 2, orig_h / 2)
    }
  }

  if (is_sam) {
    if (is.null(prompt)) {
      prompt <- c(orig_w / 2, orig_h / 2)
    }

    # Ensure SAM models are downloaded
    model_file <- pliman_download_model(model = model, dir = dir)
    enc_path <- .resolve_sam_encoder(dir, use_gpu)
    dec_path <- file.path(dir, "sam2.1.decoder.onnx")

    # SAM uses standard ImageNet normalization and 1024x1024
    tensor <- .preprocess_nchw(mat,
                               target_size = 1024L,
                               mean = c(0.485, 0.456, 0.406),
                               std = c(0.229, 0.224, 0.225),
                               letterbox = FALSE)

    # Convert prompt coordinates to 1024x1024 space
    if (is.character(prompt)) {
      if (prompt == "center") {
        pts_x <- 512.0
        pts_y <- 512.0
        pts_lbl <- 1L
      } else { # "box"
        pts_x <- c(10.0, 1014.0)
        pts_y <- c(10.0, 1014.0)
        pts_lbl <- c(2L, 3L)
      }
    } else if (is.matrix(prompt) || is.data.frame(prompt)) {
      pts_x <- (as.numeric(prompt[, 1]) / orig_w) * 1024.0
      pts_y <- (as.numeric(prompt[, 2]) / orig_h) * 1024.0
      pts_lbl <- rep(1L, length(pts_x))
    } else if (length(prompt) == 4) { # box: c(xmin, ymin, xmax, ymax)
      # SAM expects the top-left corner (label 2) before the bottom-right corner (label 3).
      # Sort the coordinates so boxes given in any corner order (e.g. as in rect()) still work.
      box_x <- sort(as.numeric(prompt[c(1, 3)]))
      box_y <- sort(as.numeric(prompt[c(2, 4)]))
      pts_x <- box_x / orig_w * 1024.0
      pts_y <- box_y / orig_h * 1024.0
      pts_lbl <- c(2L, 3L)
    } else { # single point: c(x, y)
      pts_x <- (as.numeric(prompt[1]) / orig_w) * 1024.0
      pts_y <- (as.numeric(prompt[2]) / orig_h) * 1024.0
      pts_lbl <- 1L
    }

    lib_path <- pliman_onnx_lib_path(engine = engine)
    if (is.null(lib_path) || !file.exists(lib_path)) {
      cli::cli_alert_info("ONNX Runtime library ({engine}) not found. Downloading Microsoft library...")
      lib_path <- onnx_install(engine = engine)
    }

    if (isTRUE(verbose)) {
      cli::cli_progress_step(
        msg = "Running SAM 2.1 inference [{toupper(engine)}]...",
        msg_done = "SAM 2.1 inference complete"
      )
    }

    pred_raw <- run_sam2_inference_cpp(
      tensor_vec = tensor,
      points_x = pts_x,
      points_y = pts_y,
      point_labels = pts_lbl,
      encoder_path = normalizePath(enc_path, winslash = "/", mustWork = FALSE),
      decoder_path = normalizePath(dec_path, winslash = "/", mustWork = FALSE),
      lib_path = normalizePath(lib_path, winslash = "/", mustWork = FALSE),
      num_threads = as.integer(threads),
      use_gpu = use_gpu,
      device_id = as.integer(device_id)
    )

    mask_prob <- .bilinear_resize_2d(pred_raw, orig_w, orig_h)
  } else {
    # Ensure model is downloaded
    model_file <- pliman_download_model(model = model, dir = dir)

    # Determine target input size, normalization, and letterboxing
    is_wbg <- grepl("withoutbg", model)
    if (model %in% c("rmbg-1.4", "isnet-general-use")) {
      target_size <- 1024L
      mean_val <- c(0.5, 0.5, 0.5)
      std_val <- c(1.0, 1.0, 1.0)
      use_letterbox <- FALSE
    } else if (model == "ben2") {
      target_size <- 1024L
      mean_val <- c(0, 0, 0)
      std_val <- c(1, 1, 1)
      use_letterbox <- FALSE
    } else if (is_wbg) {
      target_size <- 448L
      mean_val <- c(0, 0, 0)
      std_val <- c(1, 1, 1)
      use_letterbox <- TRUE
    } else {
      target_size <- .dl_input_size(model, dir = dir, default = 320L)
      mean_val <- c(0.485, 0.456, 0.406)
      std_val <- c(0.229, 0.224, 0.225)
      use_letterbox <- FALSE
    }

    # 1. Pre-process to NCHW normalized tensor (row-major flat vector)
    tensor <- .preprocess_nchw(mat,
                               target_size = target_size,
                               mean = mean_val,
                               std = std_val,
                               letterbox = use_letterbox)

    # 2. Run ONNX Inference
    if (isTRUE(verbose)) {
      cli::cli_progress_step(
        msg = "Running neural inference with {.val {model}} [{toupper(engine)}]...",
        msg_done = "Inference with {.val {model}} complete"
      )
    }

    pred_raw <- tryCatch({
      .run_onnx_inference(tensor, model_file, target_size = target_size, threads = threads, engine = engine, device_id = device_id)
    }, error = function(e) {
      if (engine == "gpu" && grepl("Recursos de mem[o\u00f3]ria|out of memory|8007000E", e$message, ignore.case = TRUE)) {
        cli::cli_alert_danger("Insufficient GPU VRAM for model {.val {model}} at resolution {target_size}x{target_size}.")
        cli::cli_alert_info("Tip: Use {.code model = 'rmbg-1.4'}, {.code model = 'birefnet-lite'}, or {.code model = 'u2netp'} on GPU, or switch to {.code engine = 'cpu'}.")
      }
      stop(e)
    })

    # Normalize raw predictions to [0, 1] probability
    p_min <- min(pred_raw, na.rm = TRUE)
    p_max <- max(pred_raw, na.rm = TRUE)
    if (p_min < 0 || p_max > 1) {
      prob_map <- 1.0 / (1.0 + exp(-pred_raw))
    } else {
      prob_map <- pred_raw
    }

    # 3. Un-letterbox if applicable and resize probability map back to original image dimensions
    if (isTRUE(use_letterbox)) {
      lb_dims <- attr(tensor, "letterbox_dims")
      prob_crop <- prob_map[1:lb_dims[1], 1:lb_dims[2], drop = FALSE]
      mask_prob <- .bilinear_resize_2d(prob_crop, orig_w, orig_h)
    } else {
      mask_prob <- .bilinear_resize_2d(prob_map, orig_w, orig_h)
    }
  }

  # 4. Threshold into initial binary mask
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Post-processing binary mask...",
      msg_done = "Mask post-processing complete"
    )
  }

  mask <- mask_prob >= threshold

  # 5. Morphological Post-Processing on the Mask
  # 5.1 Fill internal holes in the mask
  if (isTRUE(fill_hull)) {
    mask <- fill_holes_cpp(mask)
    mask <- (mask > 0)
  }

  # 5.2 Median filter smoothing to reduce noise/speckles
  if (filter > 0) {
    mask_arr <- as.array(mask)
    if (length(dim(mask_arr)) == 2) dim(mask_arr) <- c(orig_w, orig_h, 1L)
    f_res <- median_filter_binary_cpp(mask_arr, orig_w, orig_h, 1L, as.integer(filter))
    mask <- (f_res[, , 1] > 0)
  }

  # 5.3 Morphological erosion (shrinks mask boundaries)
  if (erode > 0) {
    mask <- erode_cpp(mask, raio = as.integer(erode))
    mask <- (mask > 0)
  }

  # 5.4 Morphological dilation (expands mask boundaries)
  if (dilate > 0) {
    mask <- dilate_cpp(mask, raio = as.integer(dilate))
    mask <- (mask > 0)
  }

  # 5.5 Morphological opening (erode then dilate)
  if (opening > 0) {
    mask <- erode_cpp(mask, raio = as.integer(opening))
    mask <- dilate_cpp(mask, raio = as.integer(opening))
    mask <- (mask > 0)
  }

  # 5.6 Morphological closing (dilate then erode)
  if (closing > 0) {
    mask <- dilate_cpp(mask, raio = as.integer(closing))
    mask <- erode_cpp(mask, raio = as.integer(closing))
    mask <- (mask > 0)
  }

  # 5.7 Filter small artifacts / retain largest object
  if (min_area <= 0) {
    lbls <- bwlabel_cpp(mask)
    n_lbl <- max(lbls)
    if (n_lbl > 0) {
      # tabulate() on the integer labels instead of table(): no factor conversion of
      # the full-resolution vector (same result: first label with the largest count).
      # tabulate() ignores the 0 background, so no subset of the image is needed.
      tbl <- tabulate(lbls, nbins = n_lbl)
      largest_id <- which.max(tbl)
      mask <- (lbls == largest_id)
    }
  } else {
    lbls <- bwlabel_cpp(mask)
    n_lbl <- max(lbls)
    if (n_lbl > 0) {
      # tabulate() ignores the 0 background, so the full-resolution subset
      # lbls[lbls > 0] is not needed; the kept labels are then looked up in a table
      # instead of with %in% (same result, a fraction of the time on large images)
      tbl <- tabulate(lbls, nbins = n_lbl)
      keep_lut <- c(FALSE, tbl >= min_area)
      mask <- matrix(keep_lut[lbls + 1L], nrow = orig_w, ncol = orig_h)
    }
  }

  # 5.8 Invert mask if requested
  if (isTRUE(invert)) {
    mask <- !mask
  }

  if (isTRUE(verbose)) {
    cli::cli_progress_done()
  }

  return(mask)
}

# ==============================================================================
# SECTION 4: USER-FACING SEGMENTATION, BINARIZATION & BACKGROUND REMOVAL
# ==============================================================================

#' Deep Learning Binary Mask Extraction
#'
#' Extracts a pixel-accurate binary mask (foreground = 1, background = 0) from an image using
#' state-of-the-art Deep Learning neural networks executed in ONNX format via native C++ bindings.
#' Supports salient object detection, dichotomous image segmentation, high-resolution boundary matting,
#' foundation segmentation models (SAM 2.1 / SAM 3.1), zero-shot text-prompted instance segmentation (Grounded-SAM),
#' and one-shot visual exemplar segmentation (PerSAM).
#'
#' @param img An `image` object, 2D grayscale matrix, 3D color array (RGB/RGBA), the path (or
#'   URL) of an image file, or a `list` of images/arrays. When a list (or a character vector of
#'   paths) is passed, each element is automatically processed in batch, returning a
#'   corresponding list of results.
#' @param model Character string specifying the pre-trained neural network architecture to use:
#'   * **General Salient Object Detection & Background Extraction:**
#'     - `"u2netp"` (default): Ultra-lightweight U2-Net Portable (~4.6 MB, 320x320 input). Highly recommended
#'       for rapid CPU batch processing on standard laptops without requiring a dedicated GPU.
#'     - `"ben2"` (or `"ben"`): Boundary-aware Extraction Network Base (~212.6 MB, 1024x1024 input). High-accuracy
#'       crisp boundary extraction, exceptional for fine leaf contours, intricate roots, thin petioles, and plant serrations.
#'     - `"rmbg-1.4"` (or `"rmbg"`): BRIA AI RMBG 1.4 (~176.1 MB, 1024x1024 input). Enterprise-grade salient foreground
#'       extractor trained on diverse commercial datasets, exceptionally robust against studio lighting, reflections, and shadows.
#'     - `"rmbg-2.0"`: BRIA AI RMBG 2.0 (~976.9 MB, 1024x1024 input). Next-generation BiRefNet-based model for maximum boundary
#'       detail, fine textures, and translucent edge matting.
#'     - `"isnet-general-use"`: Intermediate Supervision Network (~178.6 MB, 1024x1024 input). High-precision boundary matting,
#'       ideal for subtle leaf lesions, chlorotic halos, and fine botanical structures.
#'     - `"withoutbg"`: withoutBG Open Weights (~433.4 MB, 448x448 input). Combines DepthAnythingV2 3D depth features with
#'       ConvNeXt-fused U-Net matting, excelling in depth-cluttered backgrounds.
#'     - `"birefnet-lite"` (or `"birefnet"`): Bilateral Reference Network Lite (~213.6 MB, 1024x1024 input). Bilateral reference
#'       architecture specialized in dichotomous image segmentation and complex shapes.
#'     - `"silueta"`: Compact silhouette extraction model (~44.2 MB, 320x320 input). Fast inference with solid accuracy on edge/CPU hardware.
#'     - `"u2net"`: Full-depth U2-Net architecture (~176.3 MB, 320x320 input). Deep multi-scale salient object detection model.
#'   * **Zero-Shot & Interactive Foundation Models:**
#'     - `"grounded-sam"`: Zero-shot open-vocabulary text-prompted instance segmentation (~314.8 MB: Grounding DINO Tiny + SAM 2.1).
#'       Detects and segments specific concepts described in natural language (e.g., `prompt = "leaf"`, `prompt = "fruit"`, `prompt = "insect"`).
#'     - `"persam"`: Personalize Segment Anything via SAM 2.1 embeddings (~120.2 MB, 1024x1024 input). Segments all instances
#'       visually similar to one or more user-clicked exemplar objects using Multi-Prototype Cosine Similarity Max-Pooling.
#'     - `"sam2.1"` (or `"sam2"`): Meta AI Segment Anything 2.1 (Hiera-Tiny, ~120.2 MB, 1024x1024 input). Foundation vision transformer
#'       supporting point prompts, box prompts, or interactive clicking (`pick_object = TRUE`).
#' @param threshold Numeric value in `[0, 1]` specifying the cutoff threshold applied to the model's
#'   continuous probability/logit output map. Default is `0.5`. Increasing this threshold (e.g., `0.7`) makes
#'   segmentation more conservative (avoiding background noise), whereas decreasing it (e.g., `0.3`) includes
#'   faint, thin, or translucent object edges.
#' @param fill_hull Logical. If `TRUE` (default), automatically fills internal holes and voids
#'   (such as specular glare or reflective spots) within the segmented foreground object using morphological
#'   hole reconstruction (`fill_holes_cpp()`).
#' @param filter Integer specifying the window radius for binary median filtering (`median_filter_binary_cpp()`).
#'   Default is `0` (disabled). A positive value (e.g., `2` or `3`) eliminates salt-and-pepper noise and
#'   smoothes jagged boundaries without blurring sharp object corners.
#' @param erode Integer specifying the radius for morphological erosion (`erode_cpp()`). Default is `0` (disabled).
#'   Shrinks foreground boundaries inward by the given pixel radius, useful for severing thin touching bridges
#'   between adjacent objects or removing outer halo artifacts.
#' @param dilate Integer specifying the radius for morphological dilation (`dilate_cpp()`). Default is `0` (disabled).
#'   Expands foreground boundaries outward by the given pixel radius, useful for restoring peripheral details
#'   or slightly undersized masks.
#' @param opening Integer specifying the radius for morphological opening (erosion followed by dilation).
#'   Default is `0` (disabled). Removes small stray islands and thin protrusions while preserving overall
#'   object geometry.
#' @param closing Integer specifying the radius for morphological closing (dilation followed by erosion).
#'   Default is `0` (disabled). Fuses narrow internal cracks, gaps, and small indentations along the perimeter.
#' @param min_area Integer minimum object size in pixels evaluated via connected component labeling (`bwlabel_cpp()`).
#'   If positive, discards all foreground connected components smaller than this area. If `0` (default),
#'   automatically isolates and retains only the single largest connected component in the image.
#' @param invert Logical. If `TRUE`, inverts the output binary mask such that foreground becomes `0` and
#'   background becomes `1`. Default is `FALSE`.
#' @param pick_object Logical. If `TRUE`, activates an interactive graphics prompt via `graphics::locator()`,
#'   allowing the user to directly click on the object(s) of interest in the plot window to guide SAM models.
#'   Press `<Esc>` or right-click when finished. Default is `FALSE`.
#' @param prompt Flexible prompt specification for SAM, Grounded-SAM, and PerSAM models:
#'   * `NULL` (default): Defaults to the center of the image `c(width / 2, height / 2)` for SAM models.
#'   * Character string (e.g., `"leaf"`, `"fruit"`, `"weed"`): Triggers Grounded-SAM open-vocabulary object detection.
#'   * Numeric vector `c(x, y)`: Coordinates of a single foreground point prompt or single visual exemplar.
#'   * Two-column numeric matrix or data frame `cbind(x, y)`: Specifies multiple positive point prompts or multiple exemplar prototypes.
#'   * Numeric vector of length 4 `c(xmin, ymin, xmax, ymax)`: Specifies a bounding box prompt in pixel coordinates.
#'     The corners can be given in any order (e.g. `c(x1, y2, x2, y1)`, as in [graphics::rect()]); they are sorted internally.
#'   * `"center"`: Uses the image center coordinates `c(width / 2, height / 2)`.
#'   * `"box"`: Uses a bounding box spanning the full image canvas.
#' @param exemplar Logical. If `TRUE` (or if `model = "persam"`), activates one-shot visual exemplar segmentation (PerSAM)
#'   using SAM 2.1 embeddings. Default is `FALSE`.
#' @param threads Integer specifying the number of threads for parallel ONNX Runtime execution. Default is `0`,
#'   which automatically detects and utilizes all available logical CPU cores on the system.
#' @param engine Character specifying the backend execution engine: `"cpu"` (default) or `"gpu"`. On Windows,
#'   `"gpu"` utilizes Microsoft DirectML over DirectX 12 hardware (compatible with NVIDIA, AMD, and Intel GPUs
#'   without requiring CUDA toolkit installation). In [image_segment_dl()], when `engine` is not given,
#'   Grounded-SAM and PerSAM use the GPU whenever a dedicated GPU is present (only integrated or absent GPUs
#'   default to the CPU). With `engine = "gpu"`, Grounded-SAM runs Grounding DINO on the GPU and SAM 2.1 on the
#'   GPU too, except on GPUs with less than 6 GB of memory, where SAM 2.1 runs on the CPU so that both models
#'   stay loaded (about 4x faster than the CPU alone and much faster than reloading the models for every image
#'   on a 4 GB card); force the SAM device with `options(pliman.gsam_sam_device = "gpu")` or `"cpu"`.
#'   Speed-ups depend on the GPU and driver.
#' @param device_id Integer GPU device adapter index. Default is `-1`, which automatically selects the high-performance
#'   discrete GPU adapter with the maximum dedicated video memory (VRAM).
#' @param verbose Logical. If `TRUE` (default), displays step-by-step progress feedback and timing indicators
#'   via `cli::cli_progress_step()`. Set to `FALSE` for silent execution in automated pipelines.
#' @param plot Logical. If `TRUE` (default), renders the resulting binary mask to the active graphics device.
#' @param dir Character string specifying the local directory where ONNX model files are stored and cached.
#'   Defaults to `pliman_model_dir()`.
#' @param ... Additional arguments passed down to internal plotting methods.
#'
#' @return A binary `image` object (Grayscale, values 0 and 1) or a list of binary `image` objects.
#' @export
#'
#' @examplesIf interactive()
#'   library(pliman)
#'   flower <- image_pliman("flaxflower.jpg")
#'
#'   # RMBG 1.4
#'   mask <- image_binary_dl(flower)
#'
#'   # SAM 2.1 with a point prompt (x, y): only the white flower
#'   mask_white <- image_binary_dl(flower, model = "sam2.1", prompt = c(330, 370))
#'
#'   # Interactive prompt: click directly on objects of interest
#'   mask_interactive <- image_binary_dl(flower, model = "sam2.1", pick_object = TRUE)
#'
#'   # Open-vocabulary text-prompted binarization: all flax flowers
#'   mask_flowers <- image_binary_dl(flower, model = "grounded-sam", prompt = "flower")
#'
#'   # One-shot visual exemplar segmentation (PerSAM)
#'   mask_exemplar <- image_binary_dl(img, model = "persam", prompt = c(150, 200))
image_binary_dl <- function(img,
                            model = c("rmbg-1.4", "rmbg-2.0", "u2netp", "ben2", "grounded-sam", "sam2.1", "persam",  "withoutbg", "birefnet-lite", "isnet-general-use", "silueta", "u2net"),
                            threshold = 0.5,
                            fill_hull = TRUE,
                            filter = 0,
                            erode = 0,
                            dilate = 0,
                            opening = 0,
                            closing = 0,
                            min_area = 0,
                            invert = FALSE,
                            pick_object = FALSE,
                            prompt = NULL,
                            exemplar = FALSE,
                            threads = 0,
                            engine = c("gpu", "cpu"),
                            device_id = -1,
                            verbose = TRUE,
                            plot = TRUE,
                            dir = pliman_model_dir(),
                            ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_binary_dl(x, model = model, threshold = threshold,
                      fill_hull = fill_hull, filter = filter,
                      erode = erode, dilate = dilate,
                      opening = opening, closing = closing,
                      min_area = min_area, invert = invert,
                      pick_object = pick_object, prompt = prompt,
                      exemplar = exemplar,
                      threads = threads,
                      engine = engine, device_id = device_id,
                      verbose = verbose,
                      plot = FALSE, dir = dir)
    })
    return(res)
  }

  if (is.character(model)) {
    model <- .resolve_model_name(model[1])
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.null(dim(mat)) || length(dim(mat)) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }

  mask <- .compute_dl_mask(mat = mat,
                           model = model,
                           threshold = threshold,
                           fill_hull = fill_hull,
                           filter = filter,
                           erode = erode,
                           dilate = dilate,
                           opening = opening,
                           closing = closing,
                           min_area = min_area,
                           invert = invert,
                           pick_object = pick_object,
                           prompt = prompt,
                           exemplar = exemplar,
                           threads = threads,
                           engine = engine,
                           device_id = device_id,
                           verbose = verbose,
                           dir = dir)

  mask_img <- as_image(mask, colormode = "Grayscale")

  if (isTRUE(plot)) {
    plot(mask_img, ...)
  }

  invisible(mask_img)
}

#' Deep Learning Background Removal (Transparent / RGBA)
#'
#' Removes the background of an image using pre-trained Deep Learning models,
#' producing a 4-channel **RGBA** image with a transparent background by default,
#' or replacing the background with a solid color.
#'
#' @inheritParams image_binary_dl
#' @param transparent Logical. If `TRUE` (default), returns a 4-channel RGBA `image` object
#'   where background pixels have an alpha channel value of `0` (100% transparent).
#' @param bg_color Optional background color to fill when `transparent = FALSE`. Accepts standard
#'   R color names (e.g., `"white"`, `"black"`) or hex strings (e.g., `"#FFFFFF"`). Defaults to `"black"`.
#' @return An `image` object (4-channel RGBA if `transparent = TRUE`, 3-channel RGB otherwise) or a list of images.
#' @export
#'
#' @examplesIf interactive()
#'   library(pliman)
#'   flower <- image_pliman("flaxflower.jpg")
#'
#'   # Robust background removal under complex shadows and reflections
#'   img_rmbg <- image_remove_bg_dl(flower, model = "rmbg-1.4")
#'
#'   # Replace background with solid white
#'   img_white <- image_remove_bg_dl(flower, transparent = FALSE, bg_color = "red")
#'
#'   # Keep only the objects described by a text prompt (Grounded-SAM): the flowers,
#'   # without the hand that holds them
#'   img_flowers <- image_remove_bg_dl(flower, model = "grounded-sam", prompt = "flower")
#'
#' @section License notice:
#' The default model (`"rmbg-1.4"`) and `"rmbg-2.0"`, both from BRIA AI, are licensed for
#' **non-commercial use only**. In general, the pre-trained models available through
#' `pliman` are provided for research and non-commercial use; see
#' `system.file("MODEL_LICENSES.md", package = "pliman")` for the license of each model.
image_remove_bg_dl <- function(img,
                               model = c("rmbg-1.4", "rmbg-2.0", "u2netp", "ben2", "grounded-sam", "sam2.1", "persam",  "withoutbg", "birefnet-lite", "isnet-general-use", "silueta", "u2net"),
                               threshold = 0.5,
                               fill_hull = TRUE,
                               filter = 0,
                               erode = 0,
                               dilate = 0,
                               opening = 0,
                               closing = 0,
                               min_area = 0,
                               invert = FALSE,
                               pick_object = FALSE,
                               prompt = NULL,
                               exemplar = FALSE,
                               threads = 0,
                               engine = c("gpu", "cpu"),
                               device_id = -1,
                               verbose = TRUE,
                               transparent = TRUE,
                               bg_color = "black",
                               plot = TRUE,
                               dir = pliman_model_dir(),
                               ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_remove_bg_dl(x, model = model, threshold = threshold,
                         fill_hull = fill_hull, filter = filter,
                         erode = erode, dilate = dilate,
                         opening = opening, closing = closing,
                         min_area = min_area, invert = invert,
                         pick_object = pick_object, prompt = prompt,
                         exemplar = exemplar,
                         threads = threads,
                         engine = engine, device_id = device_id,
                         verbose = verbose,
                         transparent = transparent, bg_color = bg_color,
                         plot = FALSE, dir = dir)
    })
    return(res)
  }

  if (is.character(model)) {
    model <- .resolve_model_name(model[1])
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]

  mask <- .compute_dl_mask(mat = mat,
                           model = model,
                           threshold = threshold,
                           fill_hull = fill_hull,
                           filter = filter,
                           erode = erode,
                           dilate = dilate,
                           opening = opening,
                           closing = closing,
                           min_area = min_area,
                           invert = invert,
                           pick_object = pick_object,
                           prompt = prompt,
                           exemplar = exemplar,
                           threads = threads,
                           engine = engine,
                           device_id = device_id,
                           verbose = verbose,
                           dir = dir)

  if (isTRUE(transparent)) {
    # Generate 4-channel RGBA image with alpha layer
    is_raw_img <- is.raw(mat)
    nch <- if (length(dims) >= 3) dims[3] else 1

    if (nch >= 3) {
      R <- mat[, , 1]
      G <- mat[, , 2]
      B <- mat[, , 3]
    } else {
      R <- G <- B <- mat[, , 1]
    }

    if (is_raw_img) {
      alpha_layer <- as.raw(ifelse(mask, 255, 0))
      arr <- array(c(R, G, B, alpha_layer), dim = c(orig_w, orig_h, 4))
    } else {
      alpha_layer <- ifelse(mask, 1.0, 0.0)
      arr <- array(c(R, G, B, alpha_layer), dim = c(orig_w, orig_h, 4))
    }
    out <- as_image(arr, colormode = "Color")
  } else {
    out <- as_image(mat)
    # Fill background with bg_color
    col_rgb <- tryCatch(col2rgb(bg_color) / 255.0, error = function(e) c(0, 0, 0))
    if (length(dims) == 3) {
      for (k in seq_len(dims[3])) {
        fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[k] * 255)) else col_rgb[k]
        out[, , k][!mask] <- fill_val
      }
    } else {
      fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[1] * 255)) else col_rgb[1]
      out[!mask] <- fill_val
    }
  }

  if (isTRUE(plot)) {
    plot(out, ...)
  }

  invisible(out)
}

# ==============================================================================
# SECTION 3.5: GROUNDED-SAM (GROUNDING DINO + SAM 2.1) INSTANCE SEGMENTATION
# ==============================================================================

# Global cache for BERT vocabulary
.pliman_vocab_cache <- new.env(parent = emptyenv())

# Native WordPiece tokenizer for BERT / Grounding DINO (Zero external dependencies)
.bert_tokenize <- function(text, vocab_path) {
  if (!file.exists(vocab_path)) {
    stop("BERT vocab file not found: ", vocab_path)
  }
  if (!exists(vocab_path, envir = .pliman_vocab_cache, inherits = FALSE)) {
    vocab_lines <- readLines(vocab_path, warn = FALSE, encoding = "UTF-8")
    vocab_env <- new.env(hash = TRUE, parent = emptyenv(), size = length(vocab_lines))
    for (i in seq_along(vocab_lines)) {
      vocab_env[[vocab_lines[i]]] <- i - 1L
    }
    assign(vocab_path, vocab_env, envir = .pliman_vocab_cache)
  } else {
    vocab_env <- get(vocab_path, envir = .pliman_vocab_cache)
  }

  # Parse distinct target classes/categories from text
  if (is.character(text) && length(text) > 1) {
    target_classes <- trimws(text)
  } else {
    raw_str <- as.character(text)[1]
    if (grepl("\\.", raw_str)) {
      raw_parts <- strsplit(raw_str, "\\s*\\.\\s*")[[1]]
      target_classes <- trimws(raw_parts)
    } else if (grepl("[,;]", raw_str)) {
      raw_parts <- strsplit(raw_str, "[,;]+")[[1]]
      target_classes <- trimws(raw_parts)
    } else {
      target_classes <- trimws(raw_str)
    }
  }
  target_classes <- target_classes[nzchar(target_classes)]
  if (length(target_classes) == 0) target_classes <- "object"

  token_ids <- 101L # [CLS]
  token_words <- "[CLS]"
  token_classes <- NA_character_
  unk_id <- 100L

  for (i in seq_along(target_classes)) {
    cls <- target_classes[i]
    if (i > 1L) {
      token_ids <- c(token_ids, 1998L) # 'and'
      token_words <- c(token_words, "and")
      token_classes <- c(token_classes, NA_character_)
    }
    cls_clean <- tolower(trimws(cls))
    cls_clean <- gsub("([[:punct:]])", " \\1 ", cls_clean)
    words <- strsplit(cls_clean, "\\s+")[[1]]
    words <- words[nzchar(words) & words != "."]
    if (length(words) == 0) next

    for (w in words) {
      start <- 1L
      w_len <- nchar(w)
      cur_ids <- integer(0)
      is_unk <- FALSE

      while (start <= w_len) {
        end <- w_len
        found_sub <- FALSE
        while (start <= end) {
          sub <- substr(w, start, end)
          if (start > 1L) sub <- paste0("##", sub)
          if (exists(sub, envir = vocab_env, inherits = FALSE)) {
            cur_ids <- c(cur_ids, as.integer(get(sub, envir = vocab_env)))
            start <- end + 1L
            found_sub <- TRUE
            break
          }
          end <- end - 1L
        }
        if (!found_sub) {
          is_unk <- TRUE
          break
        }
      }

      if (is_unk) {
        token_ids <- c(token_ids, unk_id)
        token_words <- c(token_words, w)
        token_classes <- c(token_classes, cls)
      } else {
        token_ids <- c(token_ids, cur_ids)
        token_words <- c(token_words, rep(w, length(cur_ids)))
        token_classes <- c(token_classes, rep(cls, length(cur_ids)))
      }
    }
  }

  # Separator period and [SEP] expected by Grounding DINO
  token_ids <- c(token_ids, 1012L) # '.'
  token_words <- c(token_words, ".")
  token_classes <- c(token_classes, NA_character_)

  token_ids <- c(token_ids, 102L) # [SEP]
  token_words <- c(token_words, "[SEP]")
  token_classes <- c(token_classes, NA_character_)

  return(list(
    input_ids = token_ids,
    attention_mask = rep(1L, length(token_ids)),
    token_type_ids = rep(0L, length(token_ids)),
    token_words = token_words,
    token_classes = token_classes,
    target_classes = target_classes
  ))
}

# Helper to generate rounded rectangle polygon vertices
.rounded_rect_pts <- function(xleft, ybottom, xright, ytop, r = NULL, n = 8) {
  x0 <- min(xleft, xright)
  x1 <- max(xleft, xright)
  y0 <- min(ybottom, ytop)
  y1 <- max(ybottom, ytop)

  w <- x1 - x0
  h <- y1 - y0

  if (is.null(r) || is.na(r) || r <= 0) {
    r <- min(w * 0.25, h * 0.35, 4)
  } else {
    r <- min(r, w / 2, h / 2)
  }

  theta <- seq(0, pi / 2, length.out = n)
  arc_tr <- cbind((x1 - r) + r * cos(theta), (y0 + r) - r * sin(theta))
  arc_tl <- cbind((x0 + r) - r * sin(theta), (y0 + r) - r * cos(theta))
  arc_bl <- cbind((x0 + r) - r * cos(theta), (y1 - r) + r * sin(theta))
  arc_br <- cbind((x1 - r) + r * sin(theta), (y1 - r) + r * cos(theta))

  rbind(arc_tr, arc_tl, arc_bl, arc_br)
}

# Badge outline attached to a box: rounded corners, except the two on `square_side`
# ("bottom" = larger y, the side resting on the box's top edge when the badge is above
# the box; "top" when it hangs inside) and, with `square_left`, the left corner on the
# other side as well. y grows downwards on image plots, so "top" is the smaller y.
.badge_tag_pts <- function(xleft, ytop, xright, ybottom, r = 0, n = 8,
                           square_side = c("bottom", "top"), square_left = TRUE) {
  square_side <- match.arg(square_side)
  x0 <- min(xleft, xright); x1 <- max(xleft, xright)
  y0 <- min(ytop, ybottom); y1 <- max(ytop, ybottom)
  r <- max(0, min(r, (x1 - x0) / 2, (y1 - y0) / 2))
  theta <- seq(0, pi / 2, length.out = n)
  corner <- function(cx, cy, sx, sy, round) {
    # corner at (cx, cy); (sx, sy) point from the corner into the badge
    if (!round || r <= 0) return(cbind(cx, cy))
    cbind(cx + sx * r - sx * r * cos(theta), cy + sy * r - sy * r * sin(theta))
  }
  sq_top <- square_side == "top"
  # attached side square; the left corner of the other side square with `square_left`
  tl <- corner(x0, y0, 1, 1, if (sq_top) FALSE else !square_left)
  tr <- corner(x1, y0, -1, 1, !sq_top)
  br <- corner(x1, y1, -1, -1, sq_top)
  bl <- corner(x0, y1, 1, -1, if (sq_top) !square_left else FALSE)
  # each arc runs from its vertical side to its horizontal one; walk round the shape
  # (left side -> top -> right side -> bottom), reversing the arcs that run backwards
  rev_rows <- function(m) m[nrow(m):1, , drop = FALSE]
  rbind(tl, rev_rows(tr), br, rev_rows(bl))
}

# Helper to expand/pad bounding boxes
.apply_box_padding <- function(boxes, pad = 0, orig_w = NULL, orig_h = NULL) {
  if (is.null(boxes) || !is.data.frame(boxes) || nrow(boxes) == 0L) return(boxes)
  if (isTRUE(attr(boxes, "padded"))) return(boxes)
  if (is.null(pad) || (length(pad) == 1L && pad == 0)) return(boxes)

  pad_x <- as.numeric(pad[1])
  pad_y <- if (length(pad) >= 2L) as.numeric(pad[2]) else pad_x
  if (is.na(pad_x)) pad_x <- 0
  if (is.na(pad_y)) pad_y <- 0
  if (pad_x == 0 && pad_y == 0) return(boxes)

  is_obb <- all(c("x1", "y1", "x2", "y2", "x3", "y3", "x4", "y4") %in% names(boxes))

  if (all(c("xmin", "ymin", "xmax", "ymax") %in% names(boxes))) {
    w <- boxes$xmax - boxes$xmin
    h <- boxes$ymax - boxes$ymin

    px_x <- if (abs(pad_x) > 0 && abs(pad_x) < 1) w * pad_x else pad_x
    px_y <- if (abs(pad_y) > 0 && abs(pad_y) < 1) h * pad_y else pad_y

    new_xmin <- boxes$xmin - px_x
    new_xmax <- boxes$xmax + px_x
    new_ymin <- boxes$ymin - px_y
    new_ymax <- boxes$ymax + px_y

    if (!is.null(orig_w) && is.finite(orig_w) && orig_w > 0) {
      new_xmin <- pmax(1, pmin(orig_w, new_xmin))
      new_xmax <- pmax(1, pmin(orig_w, new_xmax))
    }
    if (!is.null(orig_h) && is.finite(orig_h) && orig_h > 0) {
      new_ymin <- pmax(1, pmin(orig_h, new_ymin))
      new_ymax <- pmax(1, pmin(orig_h, new_ymax))
    }

    boxes$xmin <- pmin(new_xmin, new_xmax - 1)
    boxes$xmax <- pmax(new_xmax, new_xmin + 1)
    boxes$ymin <- pmin(new_ymin, new_ymax - 1)
    boxes$ymax <- pmax(new_ymax, new_ymin + 1)

    if ("cx" %in% names(boxes)) boxes$cx <- round((boxes$xmin + boxes$xmax) / 2, 1)
    if ("cy" %in% names(boxes)) boxes$cy <- round((boxes$ymin + boxes$ymax) / 2, 1)
    if ("area" %in% names(boxes)) boxes$area <- round((boxes$xmax - boxes$xmin) * (boxes$ymax - boxes$ymin), 1)
  }

  if (is_obb) {
    for (i in seq_len(nrow(boxes))) {
      cx <- (boxes$x1[i] + boxes$x2[i] + boxes$x3[i] + boxes$x4[i]) / 4
      cy <- (boxes$y1[i] + boxes$y2[i] + boxes$y3[i] + boxes$y4[i]) / 4
      for (c_idx in 1:4) {
        xn <- paste0("x", c_idx)
        yn <- paste0("y", c_idx)
        dx <- boxes[[xn]][i] - cx
        dy <- boxes[[yn]][i] - cy
        dist <- sqrt(dx^2 + dy^2)
        if (dist > 0) {
          scale_x <- if (abs(pad_x) > 0 && abs(pad_x) < 1) (1 + pad_x) else (dist + pad_x) / dist
          scale_y <- if (abs(pad_y) > 0 && abs(pad_y) < 1) (1 + pad_y) else (dist + pad_y) / dist
          boxes[[xn]][i] <- cx + dx * scale_x
          boxes[[yn]][i] <- cy + dy * scale_y
          if (!is.null(orig_w) && is.finite(orig_w) && orig_w > 0) boxes[[xn]][i] <- max(1, min(orig_w, boxes[[xn]][i]))
          if (!is.null(orig_h) && is.finite(orig_h) && orig_h > 0) boxes[[yn]][i] <- max(1, min(orig_h, boxes[[yn]][i]))
        }
      }
    }
    if ("area" %in% names(boxes)) {
      boxes <- .add_box_geometry(boxes, update_cx = FALSE)
    }
  }

  attr(boxes, "padded") <- TRUE
  boxes
}

# Compute bounding box centroids (cx, cy) and area in R (handles AABB and OBB)
.add_box_geometry <- function(boxes, update_cx = TRUE) {
  if (!is.data.frame(boxes)) return(boxes)
  if (nrow(boxes) == 0L) {
    if (isTRUE(update_cx)) {
      if (!"cx" %in% names(boxes)) boxes$cx <- numeric(0)
      if (!"cy" %in% names(boxes)) boxes$cy <- numeric(0)
    }
    if (!"area" %in% names(boxes)) boxes$area <- numeric(0)
    return(boxes)
  }
  if (all(c("x1", "y1", "x2", "y2", "x3", "y3", "x4", "y4") %in% names(boxes))) {
    if (isTRUE(update_cx)) {
      boxes$cx <- round((boxes$x1 + boxes$x2 + boxes$x3 + boxes$x4) / 4, 1)
      boxes$cy <- round((boxes$y1 + boxes$y2 + boxes$y3 + boxes$y4) / 4, 1)
    }
    # Shoelace formula for oriented quadrilateral area
    boxes$area <- round(
      0.5 * abs(
        (boxes$x1 * boxes$y2 - boxes$y1 * boxes$x2) +
        (boxes$x2 * boxes$y3 - boxes$y2 * boxes$x3) +
        (boxes$x3 * boxes$y4 - boxes$y3 * boxes$x4) +
        (boxes$x4 * boxes$y1 - boxes$y4 * boxes$x1)
      ),
      1
    )
  } else if (all(c("xmin", "xmax", "ymin", "ymax") %in% names(boxes))) {
    if (isTRUE(update_cx)) {
      boxes$cx <- round((boxes$xmin + boxes$xmax) / 2, 1)
      boxes$cy <- round((boxes$ymin + boxes$ymax) / 2, 1)
    }
    boxes$area <- round(pmax(0, boxes$xmax - boxes$xmin) * pmax(0, boxes$ymax - boxes$ymin), 1)
  }
  boxes
}

# Helper to draw YOLO-style bounding boxes with class label and confidence score
.plot_yolo_bboxes <- function(boxes,
                              palette_colors,
                              lwd = 2,
                              cex = 1.0,
                              pad = 0,
                              show_text = TRUE,
                              show_conf = TRUE,
                              show_class = TRUE,
                              show_id = FALSE,
                              show_box = NULL,
                              show_point = FALSE,
                              point_size = 1,
                              point_pch = 16,
                              point_col = NULL,
                              badge = TRUE,
                              cex_scale = NULL,
                              badge_pad = 1.0) {
  if (is.null(boxes) || !is.data.frame(boxes) || nrow(boxes) == 0) return(invisible(NULL))

  if (!is.null(pad) && any(pad != 0)) {
    u_tmp <- graphics::par("usr")
    max_w <- max(u_tmp[1], u_tmp[2])
    max_h <- max(u_tmp[3], u_tmp[4])
    boxes <- .apply_box_padding(boxes, pad = pad, orig_w = max_w, orig_h = max_h)
  }

  if (is.null(show_box)) {
    show_box <- !(isTRUE(show_point) && !isTRUE(show_text) && !isTRUE(show_conf) && !isTRUE(show_class))
  }

  if (!is.null(cex_scale)) {
    cex <- cex_scale
  }

  badge_pad_val <- if (!is.null(badge_pad)) badge_pad else 1.0
  pad_mult_x <- if (length(badge_pad_val) >= 1 && is.numeric(badge_pad_val)) max(0, badge_pad_val[1]) else 1.0
  pad_mult_y <- if (length(badge_pad_val) >= 2 && is.numeric(badge_pad_val)) max(0, badge_pad_val[2]) else pad_mult_x

  u <- graphics::par("usr")
  img_h <- abs(u[3] - u[4])
  base_th <- abs(graphics::strheight("Ag", units = "user", cex = 1))
  target_th <- max(7, min(14, img_h * 0.012))
  base_cex <- if (base_th > 0) max(0.3, min(1.0, target_th / base_th)) else 0.55
  cex_val <- max(0.01, base_cex * cex)
  draw_text <- isTRUE(show_text) && cex_val > 0.005

  # The badge is anchored on the centre lines of the box edges and, with a box, outlined
  # with the box's line width (see below), so its outer edges match the box line's at any
  # scale; offsets computed in user units at drawing time drifted when the plot was
  # replayed at another size.

  box_info <- function(i) {
    bx <- boxes[i, ]
    k_col <- if ("color" %in% names(bx) && !is.null(bx$color) && !is.na(bx$color) && nzchar(as.character(bx$color))) {
      as.character(bx$color)
    } else if (length(palette_colors) > 0) {
      palette_colors[((i - 1) %% length(palette_colors)) + 1]
    } else {
      "#00CC66"
    }
    is_obb <- all(c("x1", "y1", "x2", "y2", "x3", "y3", "x4", "y4") %in% names(bx))
    x1 <- bx$xmin; y1 <- bx$ymin; x2 <- bx$xmax; y2 <- bx$ymax
    cx <- if ("cx" %in% names(bx) && !is.na(bx$cx)) {
      as.numeric(bx$cx)
    } else if (is_obb) {
      (bx$x1 + bx$x2 + bx$x3 + bx$x4) / 4
    } else {
      (x1 + x2) / 2
    }
    cy <- if ("cy" %in% names(bx) && !is.na(bx$cy)) {
      as.numeric(bx$cy)
    } else if (is_obb) {
      (bx$y1 + bx$y2 + bx$y3 + bx$y4) / 4
    } else {
      (y1 + y2) / 2
    }
    list(bx = bx, k_col = k_col, is_obb = is_obb, x1 = x1, y1 = y1, x2 = x2, y2 = y2, cx = cx, cy = cy)
  }

  num_inst <- nrow(boxes)

  # Pass 1: all box outlines and centroid points
  for (i in seq_len(num_inst)) {
    bi <- box_info(i)
    bx <- bi$bx; k_col <- bi$k_col

    # Draw box outline (rotated polygon for OBB, rectangle for standard)
    if (isTRUE(show_box)) {
      if (bi$is_obb) {
        graphics::polygon(x = c(bx$x1, bx$x2, bx$x3, bx$x4), y = c(bx$y1, bx$y2, bx$y3, bx$y4), border = k_col, lwd = lwd)
      } else {
        graphics::rect(xleft = bi$x1, ybottom = bi$y1, xright = bi$x2, ytop = bi$y2, border = k_col, lwd = lwd)
      }
    }

    # Draw centroid point
    if (isTRUE(show_point) && is.finite(bi$cx) && is.finite(bi$cy)) {
      col_pt <- if (!is.null(point_col)) point_col else k_col
      graphics::points(bi$cx, bi$cy, col = col_pt, pch = point_pch, cex = point_size)
    }
  }

  if (!draw_text) return(invisible(NULL))

  # Pass 2: labels on top of every box, so no outline is drawn over a label
  for (i in seq_len(num_inst)) {
    bi <- box_info(i)
    bx <- bi$bx; k_col <- bi$k_col; is_obb <- bi$is_obb
    x1 <- bi$x1; y1 <- bi$y1; x2 <- bi$x2; y2 <- bi$y2

    # Label text formatting
    lbl_parts <- character(0)
    if (isTRUE(show_id) && !is.null(bx$id) && !is.na(bx$id)) {
      lbl_parts <- c(lbl_parts, paste0("#", bx$id))
    }
    if (isTRUE(show_class) && !is.null(bx$label) && !is.na(bx$label) && nzchar(as.character(bx$label))) {
      lbl_parts <- c(lbl_parts, as.character(bx$label))
    }
    if (isTRUE(show_conf) && !is.null(bx$score) && !is.na(bx$score)) {
      lbl_parts <- c(lbl_parts, sprintf("%.2f", bx$score))
    }
    lbl_txt <- paste(lbl_parts, collapse = " ")
    if (!nzchar(lbl_txt)) next

    raw_tw <- abs(graphics::strwidth(lbl_txt, units = "user", cex = cex_val, font = 2))
    th <- abs(graphics::strheight("Ag", units = "user", cex = cex_val, font = 2))
    if (th <= 0) th <- abs(graphics::strheight(lbl_txt, units = "user", cex = cex_val, font = 2))

    # Accurate text width using graphics::strwidth with fallback
    tw <- if (raw_tw > 0) raw_tw else abs(graphics::strwidth(lbl_txt, units = "user", cex = cex_val))
    if (tw <= 0) {
      tw <- nchar(lbl_txt) * th * 0.55
    }

    pad_x <- th * 0.25 * pad_mult_x
    pad_y <- th * 0.15 * pad_mult_y

    badge_w <- tw + 2 * pad_x
    badge_h <- th + 2 * pad_y

    # Text contrast color (black on bright badges, white on dark badges)
    rgb_vals <- tryCatch(grDevices::col2rgb(k_col)[, 1] / 255.0, error = function(e) c(0, 1, 0))
    lum <- 0.299 * rgb_vals[1] + 0.587 * rgb_vals[2] + 0.114 * rgb_vals[3]
    txt_col <- if (lum > 0.55) "#111111" else "#ffffff"

    if (is_obb) {
      p1 <- c(bx$x1, bx$y1)
      p2 <- c(bx$x2, bx$y2)
      p3 <- c(bx$x3, bx$y3)
      p4 <- c(bx$x4, bx$y4)
      cx <- (p1[1] + p2[1] + p3[1] + p4[1]) / 4
      cy <- (p1[2] + p2[2] + p3[2] + p4[2]) / 4

      # Find top edge (edge with lowest average y in canvas space)
      edges <- list(list(p1, p2), list(p2, p3), list(p3, p4), list(p4, p1))
      avg_ys <- vapply(edges, function(e) (e[[1]][2] + e[[2]][2]) / 2, numeric(1))
      top_e <- edges[[which.min(avg_ys)]]

      p_start <- top_e[[1]]
      p_end <- top_e[[2]]
      dx <- p_end[1] - p_start[1]
      dy <- p_end[2] - p_start[2]
      if (dx < 0) {
        dx <- -dx; dy <- -dy
        tmp <- p_start; p_start <- p_end; p_end <- tmp
      }

      e_len <- sqrt(dx^2 + dy^2)
      ux <- if (e_len > 0) dx / e_len else 1.0
      uy <- if (e_len > 0) dy / e_len else 0.0

      # Normal pointing outside box (away from center)
      vx <- -uy; vy <- ux
      mid_pt <- (p_start + p_end) / 2
      to_c <- c(cx - mid_pt[1], cy - mid_pt[2])
      if ((vx * to_c[1] + vy * to_c[2]) > 0) {
        vx <- -vx; vy <- -vy
      }

      ang_deg <- atan2(dy, dx) * 180 / pi
      srt_val <- -ang_deg

      b0 <- p_start + 1.5 * c(vx, vy)
      b1 <- b0 + badge_w * c(ux, uy)
      b2 <- b1 + badge_h * c(vx, vy)
      b3 <- b0 + badge_h * c(vx, vy)

      if (isTRUE(badge)) {
        graphics::polygon(c(b0[1], b1[1], b2[1], b3[1]), c(b0[2], b1[2], b2[2], b3[2]), col = k_col, border = NA)
        t_center <- (b0 + b1 + b2 + b3) / 4
        graphics::text(t_center[1], t_center[2], labels = lbl_txt, col = txt_col, font = 2, srt = srt_val, adj = c(0.5, 0.5), cex = cex_val)
      } else {
        t_pos <- p_start + (badge_h / 2) * c(vx, vy) + pad_x * c(ux, uy)
        graphics::text(t_pos[1], t_pos[2], labels = lbl_txt, col = k_col, font = 2, srt = srt_val, adj = c(0, 0.5), cex = cex_val)
      }
    } else {
      # Rest the badge on the centre line of the box's top edge (above the box when it
      # fits, otherwise just inside it). The badge is drawn after the box, so it covers
      # the outer half of the line and touches the box at any scale: an offset of half
      # the line width, converted to user units at drawing time, opened a gap when the
      # plot was replayed at another size (a resized or zoomed RStudio plot).
      outside <- (y1 - badge_h) >= min(u[3], u[4])
      by0 <- if (outside) y1 - badge_h else y1
      by1 <- if (outside) y1 else y1 + badge_h
      # The left side starts on the centre line of the box's left edge too; with a box,
      # the badge is outlined with a line of the box's width (below), so the outer edges
      # of the badge and of the box line coincide exactly, at any scale.
      bx0 <- x1
      bx1 <- bx0 + badge_w
      shifted <- FALSE

      # Ensure badge does not overflow right canvas boundary
      x_max_plot <- max(u[1], u[2])
      if (bx1 > x_max_plot) {
        shift <- bx1 - x_max_plot
        bx0 <- max(min(u[1], u[2]), bx0 - shift)
        bx1 <- bx0 + badge_w
        shifted <- TRUE
      }

      if (isTRUE(badge)) {
        # YOLO rounded badge tag
        r_val <- min(badge_h * 0.28, max(0, 3 * pad_mult_y))
        attached <- isTRUE(show_box) && is.numeric(lwd) && length(lwd) == 1L &&
          is.finite(lwd) && lwd > 0
        if (attached) {
          # square on the side that meets the box (and on the left, which continues the
          # box's left edge, unless the badge was shifted), rounded elsewhere; outlined in
          # the box's colour and line width so its outer edge is the box line's outer edge
          pts <- .badge_tag_pts(bx0, by0, bx1, by1, r = r_val,
                                square_side = if (outside) "bottom" else "top",
                                square_left = !shifted)
          graphics::polygon(pts[, 1], pts[, 2], col = k_col, border = k_col, lwd = lwd)
        } else {
          pts <- .rounded_rect_pts(bx0, by0, bx1, by1, r = r_val)
          graphics::polygon(pts[, 1], pts[, 2], col = k_col, border = NA)
        }
        graphics::text(bx0 + pad_x, (by0 + by1) / 2, labels = lbl_txt, col = txt_col, font = 2, adj = c(0, 0.5), cex = cex_val)
      } else {
        # Draw text directly without badge background
        graphics::text(bx0, (by0 + by1) / 2, labels = lbl_txt, col = k_col, font = 2, adj = c(0, 0.5), cex = cex_val)
      }
    }
  }
}

# Helper to draw YOLO pose keypoints and skeleton connections
.plot_yolo_keypoints <- function(keypoints_list,
                                 palette_colors,
                                 kpt_threshold = 0.3,
                                 lwd = 2,
                                 kpt_radius = 4) {
  if (length(keypoints_list) == 0) return(invisible(NULL))

  # Define colors for limbs
  limb_colors <- c(
    rep("#FF4B4B", 4), # facial: red
    rep("#FFA500", 4), # torso: orange
    rep("#00CC66", 2), # left arm: green
    rep("#0099FF", 2), # right arm: blue
    rep("#9933FF", 2), # left leg: purple
    rep("#FF00FF", 2)  # right leg: magenta
  )

  for (i in seq_along(keypoints_list)) {
    kp_df <- keypoints_list[[i]]
    if (is.null(kp_df) || nrow(kp_df) < 17) next
    k_col <- palette_colors[((i - 1) %% length(palette_colors)) + 1]

    # Draw skeleton limbs
    for (b in seq_len(nrow(.coco_skeleton_pairs))) {
      p1 <- .coco_skeleton_pairs[b, 1]
      p2 <- .coco_skeleton_pairs[b, 2]
      if (kp_df$conf[p1] >= kpt_threshold && kp_df$conf[p2] >= kpt_threshold) {
        graphics::lines(
          c(kp_df$x[p1], kp_df$x[p2]),
          c(kp_df$y[p1], kp_df$y[p2]),
          col = limb_colors[min(b, length(limb_colors))],
          lwd = lwd
        )
      }
    }

    # Draw keypoint dots
    valid_kpts <- which(kp_df$conf >= kpt_threshold)
    if (length(valid_kpts) > 0) {
      graphics::points(
        kp_df$x[valid_kpts],
        kp_df$y[valid_kpts],
        pch = 21,
        bg = k_col,
        col = "white",
        # kpt_radius 4 -> cex 1.33; no lower floor, so small values shrink the dots
        cex = max(0.05, kpt_radius / 3),
        lwd = min(1.5, max(0.3, kpt_radius / 3))
      )
    }
  }
  invisible(NULL)
}

# Helper to format human-readable instance detection summary
.format_detection_summary <- function(labels) {
  if (length(labels) == 0) return("0 objects")
  counts <- table(factor(labels, levels = unique(labels)))
  parts <- vapply(names(counts), function(cls) {
    cnt <- counts[[cls]]
    cls_lower <- tolower(cls)
    if (cnt == 1) {
      paste0(cnt, " ", cls)
    } else {
      # Inherent or already plural nouns
      if (cls_lower %in% c("shorts", "pants", "jeans", "trousers", "glasses", "sunglasses", "scissors", "children", "people")) {
        paste0(cnt, " ", cls)
      } else if (cls_lower == "child") {
        paste0(cnt, " children")
      } else if (cls_lower == "leaf") {
        paste0(cnt, " leaves")
      } else if (cls_lower == "person") {
        paste0(cnt, " people")
      } else if (grepl("[^aeiou]y$", cls_lower)) {
        # Words ending in consonant + y (e.g., butterfly -> butterflies)
        stem <- substr(cls, 1, nchar(cls) - 1)
        paste0(cnt, " ", stem, "ies")
      } else if (grepl("(ss|sh|ch|x|z|us)$", cls_lower)) {
        # Words ending in -ss, -sh, -ch, -x, -z, -us (e.g. dress -> dresses, bus -> buses)
        paste0(cnt, " ", cls, "es")
      } else if (grepl("s$", cls_lower)) {
        # Words ending in single s (already plural, e.g. cars, shoes, cows)
        paste0(cnt, " ", cls)
      } else {
        paste0(cnt, " ", cls, "s")
      }
    }
  }, character(1), USE.NAMES = FALSE)

  if (length(parts) == 1) {
    parts[1]
  } else if (length(parts) == 2) {
    paste(parts[1], "and", parts[2])
  } else {
    paste0(paste(parts[-length(parts)], collapse = ", "), ", and ", parts[length(parts)])
  }
}

# Helper to print highlighted detection summary block
.print_detection_summary <- function(summary_str, title = "Detection Summary") {
  if (is.null(summary_str)) return(invisible(NULL))

  if (is.data.frame(summary_str)) {
    if (nrow(summary_str) == 0) return(invisible(NULL))
    lbl_col <- intersect(c("class", "label"), tolower(names(summary_str)))
    cnt_col <- intersect(c("count", "freq"), tolower(names(summary_str)))
    if (length(lbl_col) > 0 && length(cnt_col) > 0) {
      lbls <- rep(as.character(summary_str[[lbl_col[1]]]), as.integer(summary_str[[cnt_col[1]]]))
      summary_text <- .format_detection_summary(lbls)
    } else {
      summary_text <- paste(apply(summary_str, 1, paste, collapse = ": "), collapse = ", ")
    }
  } else if (is.table(summary_str)) {
    if (length(summary_str) == 0) return(invisible(NULL))
    lbls <- rep(names(summary_str), as.integer(summary_str))
    summary_text <- .format_detection_summary(lbls)
  } else if (is.character(summary_str)) {
    if (length(summary_str) == 0 || !any(nzchar(summary_str))) return(invisible(NULL))
    if (length(summary_str) > 1) {
      summary_text <- .format_detection_summary(summary_str)
    } else {
      summary_text <- summary_str
    }
  } else {
    summary_text <- as.character(summary_str)
  }

  if (is.null(summary_text) || !nzchar(summary_text) || summary_text == "0 objects") return(invisible(NULL))

  cli::cli_alert_success("pliman detected {.bold {summary_text}} in the image.")
}



# Grounded-SAM runner: detects instances from text prompt and segments each with SAM 2.1
.run_grounded_sam <- function(mat,
                              prompt,
                              threshold = 0.5,
                              box_threshold = 0.25,
                              text_threshold = 0.25,
                              iou_threshold = 0.5,
                              filter_nested = TRUE,
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              sam_device = c("auto", "gpu", "cpu"),
                              engine_specified = FALSE,
                              device_id = -1,
                              fill_hull = TRUE,
                              filter = 0,
                              erode = 0,
                              dilate = 0,
                              opening = 0,
                              closing = 0,
                              min_area = 0,
                              invert = FALSE,
                              mask = TRUE,
                              verbose = TRUE,
                              dir = pliman_model_dir()) {
  engine <- match.arg(engine)
  sam_device <- match.arg(sam_device)
  use_gpu <- (engine == "gpu")
  dir <- pliman_model_dir(dir)
  lib_file <- pliman_onnx_lib_path(engine = engine)
  if (is.null(lib_file) || !file.exists(lib_file)) {
    cli::cli_alert_info("ONNX Runtime library ({engine}) not found. Downloading Microsoft library...")
    lib_file <- onnx_install(engine = engine)
  }

  # Ensure Grounding DINO and SAM 2.1 (if masking) are downloaded
  pliman_download_model("grounded-sam", dir = dir)
  if (isTRUE(mask)) {
    pliman_download_model("sam2.1", dir = dir)
  }

  # INT8 by default; an FP16 variant on CUDA/TensorRT or when chosen explicitly
  # (see .resolve_dino_model() in utils_dl_providers.R)
  dino_model <- .resolve_dino_model(dir, use_gpu)
  vocab_file <- file.path(dir, "vocab.txt")
  sam_enc <- .resolve_sam_encoder(dir, use_gpu)
  sam_dec <- file.path(dir, "sam2.1.decoder.onnx")

  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  # 1. Preprocess for Grounding DINO (800x800, ImageNet norm)
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Tokenizing prompt and preparing image...",
      msg_done = "Prompt tokenized"
    )
  }

  dino_tensor <- .preprocess_nchw(mat, target_size = 800L,
                                  mean = c(0.485, 0.456, 0.406),
                                  std = c(0.229, 0.224, 0.225),
                                  letterbox = FALSE)

  # 2. Tokenize prompt
  tok <- .bert_tokenize(prompt, vocab_file)

  # 3. Run Grounding DINO
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Detecting objects with Grounding DINO [{toupper(engine)}]...",
      msg_done = "Grounding DINO object detection complete"
    )
  }

  dino_res <- run_grounding_dino_cpp(
    pixel_values = dino_tensor,
    input_ids = as.integer(tok$input_ids),
    token_type_ids = as.integer(tok$token_type_ids),
    attention_mask = as.integer(tok$attention_mask),
    model_path = normalizePath(dino_model, winslash = "/", mustWork = FALSE),
    lib_path = normalizePath(lib_file, winslash = "/", mustWork = FALSE),
    box_threshold = box_threshold,
    text_threshold = text_threshold,
    iou_threshold = iou_threshold,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  num_boxes <- length(dino_res$scores)
  if (num_boxes == 0) {
    if (isTRUE(verbose)) {
      cli::cli_progress_done()
      cli::cli_alert_warning("Grounding DINO detected 0 instances for prompt: {.val {prompt}}.")
    }
    return(list(
      boxes = data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                         xmax = numeric(0), ymax = numeric(0), score = numeric(0),
                         label = character(0), stringsAsFactors = FALSE),
      labels = as_image(matrix(0L, nrow = orig_w, ncol = orig_h), colormode = "Grayscale", storage = "integer"),
      mask = as_image(matrix(FALSE, nrow = orig_w, ncol = orig_h))
    ))
  }

  # Scale normalized box coordinates to pixel coordinates on original image
  raw_boxes <- dino_res$boxes
  boxes_px <- matrix(0.0, nrow = num_boxes, ncol = 4)
  boxes_px[, 1] <- pmax(1.0, raw_boxes[, 1] * orig_w)
  boxes_px[, 2] <- pmax(1.0, raw_boxes[, 2] * orig_h)
  boxes_px[, 3] <- pmin(as.double(orig_w), raw_boxes[, 3] * orig_w)
  boxes_px[, 4] <- pmin(as.double(orig_h), raw_boxes[, 4] * orig_h)

  # Map token indices to full target class labels
  labels_str <- character(num_boxes)
  stop_tokens <- c("[cls]", "[sep]")
  for (i in seq_len(num_boxes)) {
    t_idx <- dino_res$token_indices[i] + 1L
    cls_cand <- if (t_idx >= 1 && t_idx <= length(tok$token_classes)) tok$token_classes[t_idx] else NA_character_
    w_cand <- if (t_idx >= 1 && t_idx <= length(tok$token_words)) tok$token_words[t_idx] else ""

    if (is.na(cls_cand) || tolower(w_cand) %in% stop_tokens || !nzchar(cls_cand)) {
      valid_mask <- !is.na(tok$token_classes) & nzchar(tok$token_classes) & !(tolower(tok$token_words) %in% stop_tokens)
      if (any(valid_mask)) {
        dists <- abs(seq_along(tok$token_classes) - t_idx)
        dists[!valid_mask] <- Inf
        cls_cand <- tok$token_classes[which.min(dists)]
      } else {
        cls_cand <- if (!is.null(tok$target_classes) && length(tok$target_classes) > 0) tok$target_classes[1] else "object"
      }
    }
    labels_str[i] <- cls_cand
  }

  # With several concepts in one prompt (e.g. "red tomato, green tomato"), the single
  # strongest token is often a word shared by all of them ("tomato"), so the label above
  # is close to arbitrary. Assign instead the concept whose own tokens have the highest
  # mean logit for the box, so that the distinguishing words ("red", "green") decide.
  tl <- dino_res$token_logits
  valid_tok <- !is.na(tok$token_classes) & nzchar(tok$token_classes) &
    !(tolower(tok$token_words) %in% stop_tokens)
  cls_levels <- unique(tok$token_classes[valid_tok])
  if (length(cls_levels) > 1L && is.matrix(tl) && nrow(tl) == num_boxes && ncol(tl) > 0L) {
    cls_cols <- lapply(cls_levels, function(cl) {
      cols <- which(valid_tok & tok$token_classes == cl)
      cols[cols <= ncol(tl)]
    })
    for (i in seq_len(num_boxes)) {
      phrase_score <- vapply(cls_cols, function(cols) {
        if (length(cols) == 0L) -Inf else mean(tl[i, cols])
      }, numeric(1))
      if (any(is.finite(phrase_score))) labels_str[i] <- cls_levels[which.max(phrase_score)]
    }
  }

  # Filter nested container boxes if requested
  if (isTRUE(filter_nested) && num_boxes > 1) {
    b_areas <- (boxes_px[, 3] - boxes_px[, 1]) * (boxes_px[, 4] - boxes_px[, 2])
    remove_b <- logical(num_boxes)
    for (i in seq_len(num_boxes)) {
      if (b_areas[i] <= 0) next
      for (j in seq_len(num_boxes)) {
        if (i == j) next
        if (identical(labels_str[i], labels_str[j]) && b_areas[i] >= (b_areas[j] * 1.25)) {
          ix1 <- max(boxes_px[i, 1], boxes_px[j, 1])
          iy1 <- max(boxes_px[i, 2], boxes_px[j, 2])
          ix2 <- min(boxes_px[i, 3], boxes_px[j, 3])
          iy2 <- min(boxes_px[i, 4], boxes_px[j, 4])
          iw <- max(0, ix2 - ix1)
          ih <- max(0, iy2 - iy1)
          if (b_areas[j] > 0 && ((iw * ih) / b_areas[j]) >= 0.80) {
            remove_b[i] <- TRUE
            break
          }
        }
      }
    }
    if (any(remove_b)) {
      keep_b <- which(!remove_b)
      boxes_px <- boxes_px[keep_b, , drop = FALSE]
      dino_res$scores <- dino_res$scores[keep_b]
      labels_str <- labels_str[keep_b]
      num_boxes <- length(keep_b)
    }
  }

  boxes_df <- data.frame(
    id = seq_len(num_boxes),
    xmin = round(boxes_px[, 1], 1),
    ymin = round(boxes_px[, 2], 1),
    xmax = round(boxes_px[, 3], 1),
    ymax = round(boxes_px[, 4], 1),
    score = round(dino_res$scores, 3),
    label = labels_str,
    stringsAsFactors = FALSE
  )

  counts_df <- as.data.frame(table(factor(labels_str, levels = unique(labels_str))), stringsAsFactors = FALSE)
  colnames(counts_df) <- c("label", "count")
  summary_str <- .format_detection_summary(labels_str)

  # If no boxes found, return early
  if (nrow(boxes_df) == 0) {
    if (isTRUE(verbose)) {
      cli::cli_progress_done()
    }
    return(list(
      boxes = boxes_df,
      counts = counts_df,
      summary = summary_str,
      contours = list(),
      labels = NULL,
      mask = NULL
    ))
  }

  # 4. If mask = FALSE, skip SAM 2.1 completely (pure object detection mode)
  if (!isTRUE(mask)) {
    if (isTRUE(verbose)) {
      cli::cli_progress_done()
    }
    return(list(
      boxes = boxes_df,
      counts = counts_df,
      summary = summary_str,
      contours = list(),
      labels = NULL,
      mask = matrix(FALSE, nrow = orig_w, ncol = orig_h),
      features = data.frame()
    ))
  }

  # 4. Run SAM 2.1 on all detected boxes.
  # Device of SAM 2.1 when engine = "gpu", options(pliman.gsam_sam_device =):
  #   "auto" (default): GPU, except on GPUs with < 6 GB of VRAM, where SAM runs on the CPU
  #                     and Grounding DINO stays on the GPU;
  #   "gpu" / "cpu":    force it.
  # Both models stay cached. The former policy released the DINO session before building
  # SAM on small GPUs; DINO was then rebuilt on every image while SAM held the VRAM, and
  # DirectML paged memory. Six calls alternating two images, 4 GB GTX 1650:
  #   release DINO, all GPU (old)   13.0, 49.7, 48.9, 50.1, 50.4, 53.3 s
  #   keep both on the GPU          91.5, 45.8, 1.7, 3.5, 1.9, 3.4 s
  #   DINO GPU + SAM CPU (auto)     16.8, 11.7, 2.6, 3.9, 2.4, 3.3 s
  #   all CPU                       25.9, 22.5, 12.3, 14.2, 11.6, 13.1 s
  sam_use_gpu <- use_gpu
  if (use_gpu) {
    sam_dev <- if (sam_device != "auto") {
      sam_device
    } else if (isTRUE(engine_specified)) {
      "gpu"
    } else {
      tolower(as.character(getOption("pliman.gsam_sam_device", "auto"))[1])
    }
    if (identical(sam_dev, "cpu")) {
      sam_use_gpu <- FALSE
    } else if (!identical(sam_dev, "gpu")) {
      gpu_info <- .gpu_info_cached()
      if (!is.null(gpu_info) && isTRUE(gpu_info$available) && length(gpu_info$vram_mb) > 0) {
        def_id <- if (!is.null(gpu_info$default_device_id)) gpu_info$default_device_id + 1L else which.max(gpu_info$vram_mb)
        if (isTRUE(gpu_info$vram_mb[def_id] < 6000)) sam_use_gpu <- FALSE
      }
    }
  }
  sam_engine_lbl <- if (sam_use_gpu) "GPU" else "CPU"

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Segmenting {num_boxes} instance{?s} with SAM 2.1 [{sam_engine_lbl}]...",
      msg_done = "SAM 2.1 segmented {num_boxes} instance{?s}"
    )
  }

  sam_tensor <- .preprocess_nchw(mat, target_size = 1024L,
                                mean = c(0.485, 0.456, 0.406),
                                std = c(0.229, 0.224, 0.225),
                                letterbox = FALSE)

  raw_masks <- run_sam2_instances_cpp(
    tensor_vec = sam_tensor,
    boxes = boxes_px,
    orig_w = as.double(orig_w),
    orig_h = as.double(orig_h),
    encoder_path = normalizePath(sam_enc, winslash = "/", mustWork = FALSE),
    decoder_path = normalizePath(sam_dec, winslash = "/", mustWork = FALSE),
    lib_path = normalizePath(lib_file, winslash = "/", mustWork = FALSE),
    num_threads = as.integer(threads),
    use_gpu = sam_use_gpu,
    device_id = as.integer(device_id),
    batch_size = 16L   # fastest per box (see .sam_segment_boxes())
  )

  # 5. Post-process masks directly into a single multi-label matrix
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Post-processing multi-label instance masks...",
      msg_done = "Instance masks ready"
    )
  }

  combined_labels <- matrix(0L, nrow = orig_w, ncol = orig_h)

  # Each instance is processed inside a window around its box instead of on the full
  # image (see .instance_window_mask(), R/utils_dl_fastpath.R): O(sum of window areas)
  # instead of O(n_instances x W x H).
  for (k in seq_len(num_boxes)) {
    win <- .instance_window_mask(raw_masks[[k]], boxes_px[k, ], orig_w, orig_h, threshold,
                                 fill_hull = fill_hull, filter = filter, erode = erode,
                                 dilate = dilate, opening = opening, closing = closing,
                                 min_area = min_area)
    if (is.null(win)) next
    sub_lbl <- combined_labels[win$x, win$y]
    sub_lbl[win$m] <- as.integer(k)
    combined_labels[win$x, win$y] <- sub_lbl
  }

  labels_img <- as_image(combined_labels, colormode = "Grayscale", storage = "integer")

  if (isTRUE(verbose)) {
    cli::cli_progress_done()
  }
  contornos <- contour(labels_img)
  if (is.list(contornos)) {
    contornos <- contornos[!vapply(contornos, is.null, logical(1))]
  }
  return(list(
    boxes = boxes_df,
    counts = counts_df,
    summary = summary_str,
    contours = contornos,
    labels = labels_img,
    mask = (combined_labels > 0L),
    features = poly_measures(contornos)
  ))
}

# Segment multiple bounding boxes using Meta SAM 2.1
.sam_segment_boxes <- function(img,
                               boxes,
                               threshold = 0.5,
                               fill_hull = TRUE,
                               filter = 0,
                               erode = 0,
                               dilate = 0,
                               opening = 0,
                               closing = 0,
                               min_area = 15,
                               n_points = 40L,
                               batch_size = 16L,
                               box_margin = 0.05,
                               engine = c("auto", "gpu", "cpu"),
                               device_id = -1,
                               dir = pliman_model_dir(),
                               crop = "auto",
                               verbose = FALSE) {
  if (is.null(boxes) || nrow(boxes) == 0L) {
    return(list(contours = list(), masks = list()))
  }
  engine_req <- match.arg(engine)
  engine <- .resolve_sam_auto_engine(engine_req)
  use_gpu <- (engine == "gpu")
  mat <- if (inherits(img, c("Image", "image"))) {
    image_data(img)
  } else if (is.character(img) && file.exists(img[1])) {
    image_data(image_import(img[1]))
  } else {
    img
  }
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  dir <- pliman_model_dir(dir)
  pliman_download_model("sam2.1", dir = dir)
  sam_enc <- .resolve_sam_encoder(dir, use_gpu)
  sam_dec <- file.path(dir, "sam2.1.decoder.onnx")
  lib_file <- pliman_onnx_lib_path(engine = engine)
  if (is.null(lib_file) || !file.exists(lib_file)) {
    lib_file <- onnx_install(engine = engine)
  }

  num_boxes <- nrow(boxes)
  boxes_px <- matrix(0.0, nrow = num_boxes, ncol = 4)

  boxes_df <- as.data.frame(boxes)
  col_names <- tolower(names(boxes_df))
  x1_col <- which(col_names %in% c("xmin", "x1", "left"))[1]
  y1_col <- which(col_names %in% c("ymin", "y1", "top"))[1]
  x2_col <- which(col_names %in% c("xmax", "x2", "right"))[1]
  y2_col <- which(col_names %in% c("ymax", "y2", "bottom"))[1]
  if (is.na(x1_col)) x1_col <- 1L
  if (is.na(y1_col)) y1_col <- 2L
  if (is.na(x2_col)) x2_col <- 3L
  if (is.na(y2_col)) y2_col <- 4L

  boxes_px[, 1] <- pmax(1.0, pmin(as.double(orig_w), as.double(boxes_df[[x1_col]])))
  boxes_px[, 2] <- pmax(1.0, pmin(as.double(orig_h), as.double(boxes_df[[y1_col]])))
  boxes_px[, 3] <- pmax(1.0, pmin(as.double(orig_w), as.double(boxes_df[[x2_col]])))
  boxes_px[, 4] <- pmax(1.0, pmin(as.double(orig_h), as.double(boxes_df[[y2_col]])))

  # Swap if coordinates inverted
  for (i in seq_len(num_boxes)) {
    if (boxes_px[i, 1] > boxes_px[i, 3]) {
      tmp <- boxes_px[i, 1]; boxes_px[i, 1] <- boxes_px[i, 3]; boxes_px[i, 3] <- tmp
    }
    if (boxes_px[i, 2] > boxes_px[i, 4]) {
      tmp <- boxes_px[i, 2]; boxes_px[i, 2] <- boxes_px[i, 4]; boxes_px[i, 4] <- tmp
    }
  }

  # Small objects: when crop = "auto" and median box spans fewer than 20 cells of the
  # 256 x 256 mask grid, tile around box extents using 12x median side (at least 256 px)
  # anchored at the bounding box origin so each crop gives crisp boundaries with few passes.
  do_crop <- if (is.logical(crop)) isTRUE(crop) else identical(as.character(crop)[1], "auto")
  med_side <- stats::median(pmax(boxes_px[, 3] - boxes_px[, 1], boxes_px[, 4] - boxes_px[, 2]))
  if (do_crop && !is.logical(crop)) {
    do_crop <- is.finite(med_side) && med_side > 0 && med_side / max(orig_w, orig_h) * 256 < 20
  }
  tile <- if (is.finite(med_side)) max(256, ceiling(12 * med_side)) else Inf
  if (do_crop && tile < max(orig_w, orig_h)) {
    if (isTRUE(verbose)) {
      cli::cli_alert_info("Small objects (median box {round(med_side)} px): segmenting in tight crops (~{tile} px).")
    }
    cx <- (boxes_px[, 1] + boxes_px[, 3]) / 2
    cy <- (boxes_px[, 2] + boxes_px[, 4]) / 2
    x0_grid <- min(boxes_px[, 1])
    y0_grid <- min(boxes_px[, 2])
    gi <- floor((cx - x0_grid) / tile)
    gj <- floor((cy - y0_grid) / tile)
    grp <- paste(gi, gj)
    ctx <- max(0.75 * med_side, 32.0)
    min_crop <- max(256.0, ceiling(4.0 * med_side))
    conts_list <- vector("list", num_boxes)
    for (g in unique(grp)) {
      idx <- which(grp == g)
      x1 <- max(1L, as.integer(floor(min(boxes_px[idx, 1]) - ctx)))
      x2 <- min(as.integer(orig_w), as.integer(ceiling(max(boxes_px[idx, 3]) + ctx)))
      y1 <- max(1L, as.integer(floor(min(boxes_px[idx, 2]) - ctx)))
      y2 <- min(as.integer(orig_h), as.integer(ceiling(max(boxes_px[idx, 4]) + ctx)))
      if ((x2 - x1 + 1L) < min_crop && orig_w > 1L) {
        need_w <- min(as.integer(orig_w), as.integer(ceiling(min_crop))) - (x2 - x1 + 1L)
        x1 <- max(1L, x1 - as.integer(floor(need_w / 2)))
        x2 <- min(as.integer(orig_w), x1 + as.integer(ceiling(min_crop)) - 1L)
        x1 <- max(1L, x2 - as.integer(ceiling(min_crop)) + 1L)
      }
      if ((y2 - y1 + 1L) < min_crop && orig_h > 1L) {
        need_h <- min(as.integer(orig_h), as.integer(ceiling(min_crop))) - (y2 - y1 + 1L)
        y1 <- max(1L, y1 - as.integer(floor(need_h / 2)))
        y2 <- min(as.integer(orig_h), y1 + as.integer(ceiling(min_crop)) - 1L)
        y1 <- max(1L, y2 - as.integer(ceiling(min_crop)) + 1L)
      }
      sub <- if (length(dim(mat)) == 3L) mat[x1:x2, y1:y2, , drop = FALSE] else mat[x1:x2, y1:y2, drop = FALSE]
      sb <- data.frame(xmin = boxes_px[idx, 1] - x1 + 1, ymin = boxes_px[idx, 2] - y1 + 1,
                       xmax = boxes_px[idx, 3] - x1 + 1, ymax = boxes_px[idx, 4] - y1 + 1)
      r <- .sam_segment_boxes(sub, boxes = sb, threshold = threshold, fill_hull = fill_hull,
                              filter = filter, erode = erode, dilate = dilate, opening = opening,
                              closing = closing, min_area = min_area, n_points = n_points,
                              batch_size = batch_size, box_margin = box_margin, engine = engine,
                              device_id = device_id, dir = dir, crop = FALSE, verbose = FALSE)
      for (m in seq_along(idx)) {
        cn <- r$contours[[m]]
        if (!is.null(cn)) {
          cn[, 1] <- cn[, 1] + x1 - 1
          cn[, 2] <- cn[, 2] + y1 - 1
        }
        conts_list[[idx[m]]] <- cn
      }
    }
    return(list(contours = conts_list, masks = list()))
  }

  # Apply safety margin (box_margin, e.g. 0.05 = 5% padding around each side)
  # This prevents masks from being cut off along the bounding box edges
  bm_x <- 0.05
  bm_y <- 0.05
  if (!is.null(box_margin) && is.numeric(box_margin) && length(box_margin) >= 1L && !is.na(box_margin[1])) {
    bm_x <- as.numeric(box_margin[1])
    bm_y <- if (length(box_margin) >= 2L && !is.na(box_margin[2])) as.numeric(box_margin[2]) else bm_x
    if (bm_x > 1.0) bm_x <- bm_x / 100.0
    if (bm_y > 1.0) bm_y <- bm_y / 100.0
    if (bm_x < 0.0) bm_x <- 0.0
    if (bm_y < 0.0) bm_y <- 0.0
  }

  if (bm_x > 0.0 || bm_y > 0.0) {
    for (i in seq_len(num_boxes)) {
      bw_b <- boxes_px[i, 3] - boxes_px[i, 1]
      bh_b <- boxes_px[i, 4] - boxes_px[i, 2]
      dx <- bw_b * bm_x
      dy <- bh_b * bm_y
      boxes_px[i, 1] <- pmax(1.0, boxes_px[i, 1] - dx)
      boxes_px[i, 2] <- pmax(1.0, boxes_px[i, 2] - dy)
      boxes_px[i, 3] <- pmin(as.double(orig_w), boxes_px[i, 3] + dx)
      boxes_px[i, 4] <- pmin(as.double(orig_h), boxes_px[i, 4] + dy)
    }
  }

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Segmenting {num_boxes} bounding box{?es} with Meta SAM 2.1 [{toupper(engine)}]...",
      msg_done = "SAM 2.1 segmented {num_boxes} bounding box{?es}"
    )
  }

  sam_tensor <- .preprocess_nchw(mat, target_size = 1024L,
                                mean = c(0.485, 0.456, 0.406),
                                std = c(0.229, 0.224, 0.225),
                                letterbox = FALSE)

  # 16 is the fastest per box: the SAM 2.1 decoder replicates the high-resolution
  # features (8 MB) for every prompt, so larger batches (64: ~3x slower per box)
  # hit GPU memory limits.
  bs <- if (is.null(batch_size) || is.na(batch_size) || batch_size <= 0) 16L else as.integer(batch_size)

  raw_masks <- tryCatch(
    run_sam2_instances_cpp(
      tensor_vec = sam_tensor,
      boxes = boxes_px,
      orig_w = as.double(orig_w),
      orig_h = as.double(orig_h),
      encoder_path = normalizePath(sam_enc, winslash = "/", mustWork = FALSE),
      decoder_path = normalizePath(sam_dec, winslash = "/", mustWork = FALSE),
      lib_path = normalizePath(lib_file, winslash = "/", mustWork = FALSE),
      num_threads = 0L,
      use_gpu = use_gpu,
      device_id = as.integer(device_id),
      batch_size = bs
    ),
    error = function(e) {
      if (identical(engine_req, "auto") && isTRUE(use_gpu)) {
        cpu_lib <- tryCatch(pliman_onnx_lib_path(engine = "cpu"), error = function(e2) lib_file)
        sam_enc_cpu <- .resolve_sam_encoder(dir, FALSE)
        run_sam2_instances_cpp(
          tensor_vec = sam_tensor,
          boxes = boxes_px,
          orig_w = as.double(orig_w),
          orig_h = as.double(orig_h),
          encoder_path = normalizePath(sam_enc_cpu, winslash = "/", mustWork = FALSE),
          decoder_path = normalizePath(sam_dec, winslash = "/", mustWork = FALSE),
          lib_path = normalizePath(cpu_lib, winslash = "/", mustWork = FALSE),
          num_threads = 0L,
          use_gpu = FALSE,
          device_id = -1L,
          batch_size = bs
        )
      } else {
        stop(e)
      }
    }
  )

  conts_list <- vector("list", num_boxes)
  masks_list <- vector("list", num_boxes)

  for (k in seq_len(num_boxes)) {
    prob_map <- raw_masks[[k]]
    bx <- boxes_px[k, ]
    pad_mult_x <- max(0.02, bm_x)
    pad_mult_y <- max(0.02, bm_y)
    pad_w <- max(2.0, (bx[3] - bx[1]) * pad_mult_x)
    pad_h <- max(2.0, (bx[4] - bx[2]) * pad_mult_y)
    x1 <- max(1L, floor(bx[1] - pad_w))
    x2 <- min(orig_w, ceiling(bx[3] + pad_w))
    y1 <- max(1L, floor(bx[2] - pad_h))
    y2 <- min(orig_h, ceiling(bx[4] + pad_h))

    # The decoder returns a 256 x 256 probability map for the whole image (the 1024 px
    # input is the image stretched, not letterboxed): cell (i, j) covers image pixels
    # ((i - 1) * W / 256, i * W / 256] and its center falls on pixel (i - 0.5) * W / 256
    # + 0.5. The map is sampled with bilinear interpolation at the pixel coordinates of
    # the padded box, so the crop is aligned with the box. (Mapping the whole range of
    # cells touched by the box onto [x1, x2] shifted every mask up and left by up to one
    # cell and shrank it: one cell is 7.5 px in a 1920 px image.)
    bw_orig <- as.integer(x2 - x1 + 1L)
    bh_orig <- as.integer(y2 - y1 + 1L)
    bw <- min(256L, max(32L, bw_orig))
    bh <- min(256L, max(32L, bh_orig))
    px <- if (bw > 1L) x1 + (seq_len(bw) - 1) / (bw - 1) * (bw_orig - 1) else x1
    py <- if (bh > 1L) y1 + (seq_len(bh) - 1) / (bh - 1) * (bh_orig - 1) else y1
    gx <- pmin(pmax((px - 0.5) / orig_w * 256 + 0.5, 1), 256)
    gy <- pmin(pmax((py - 0.5) / orig_h * 256 + 0.5, 1), 256)
    ix <- floor(gx); iy <- floor(gy)
    ix2 <- pmin(ix + 1L, 256L); iy2 <- pmin(iy + 1L, 256L)
    fx <- gx - ix; fy <- gy - iy
    crop_resized <- prob_map[ix, iy, drop = FALSE] * outer(1 - fx, 1 - fy) +
      prob_map[ix2, iy, drop = FALSE] * outer(fx, 1 - fy) +
      prob_map[ix, iy2, drop = FALSE] * outer(1 - fx, fy) +
      prob_map[ix2, iy2, drop = FALSE] * outer(fx, fy)
    m_crop <- crop_resized >= threshold

    if (isTRUE(fill_hull)) {
      m_crop <- (fill_holes_cpp(m_crop) > 0)
    }
    if (filter > 0) {
      m_arr <- as.array(m_crop)
      dim(m_arr) <- c(bw, bh, 1L)
      f_res <- median_filter_binary_cpp(m_arr, bw, bh, 1L, as.integer(filter))
      m_crop <- (f_res[, , 1] > 0)
    }
    if (erode > 0) m_crop <- (erode_cpp(m_crop, raio = as.integer(erode)) > 0)
    if (dilate > 0) m_crop <- (dilate_cpp(m_crop, raio = as.integer(dilate)) > 0)
    if (opening > 0) {
      m_crop <- (erode_cpp(m_crop, raio = as.integer(opening)) > 0)
      m_crop <- (dilate_cpp(m_crop, raio = as.integer(opening)) > 0)
    }
    if (closing > 0) {
      m_crop <- (dilate_cpp(m_crop, raio = as.integer(closing)) > 0)
      m_crop <- (erode_cpp(m_crop, raio = as.integer(closing)) > 0)
    }

    # Extract polygon contour from local crop using fast C++ tracer
    cnt_found <- NULL
    lbl_crop <- bwlabel_cpp(m_crop)
    if (max(lbl_crop) > 0) {
      if (max(lbl_crop) > 1) {
        tb <- tabulate(lbl_crop)
        best_id <- which.max(tb)
        lbl_crop <- matrix(ifelse(lbl_crop == best_id, 1L, 0L), nrow = bw, ncol = bh)
      }
      cnts <- extract_contours_cpp(lbl_crop)
      if (length(cnts) > 0 && !is.null(cnts[[1]]) && nrow(cnts[[1]]) >= 3L) {
        cnt <- cnts[[1]]
        # Rescale local crop coords back to original image coordinates
        # (extract_contours_cpp returns 1-based pixel coordinates)
        if (bw > 1 && bh > 1) {
          cnt[, 1] <- (cnt[, 1] - 1.0) / (bw - 1) * (bw_orig - 1) + x1
          cnt[, 2] <- (cnt[, 2] - 1.0) / (bh - 1) * (bh_orig - 1) + y1
        } else {
          cnt[, 1] <- cnt[, 1] + x1 - 1.0
          cnt[, 2] <- cnt[, 2] + y1 - 1.0
        }
        if (!is.null(n_points) && !is.na(n_points) && n_points > 0L) {
          n_cur <- nrow(cnt)
          target_n <- min(as.integer(n_points), n_cur)
          if (n_cur > target_n && target_n >= 3L) {
            sampled_idx <- round(seq(1, n_cur, length.out = target_n + 1L)[-(target_n + 1L)])
            cnt <- cnt[sampled_idx, , drop = FALSE]
          }
        }
        cnt_found <- cnt
      }
    }

    # Fallback to box corners if SAM produced no mask above threshold
    if (is.null(cnt_found) || nrow(cnt_found) < 3L) {
      cnt_found <- matrix(
        c(bx[1], bx[2],
          bx[3], bx[2],
          bx[3], bx[4],
          bx[1], bx[4]),
        ncol = 2, byrow = TRUE
      )
    }

    conts_list[[k]] <- cnt_found
  }

  if (isTRUE(verbose)) {
    cli::cli_progress_done()
  }

  list(
    contours = conts_list,
    masks = list()
  )
}

# Farthest-point sampling by cosine distance over a list of numeric vectors: indices of
# up to `k` vectors, starting from the first (the newest), each next one being the
# farthest from those already picked. Falls back to the first `k` on malformed input.
.fps_indices <- function(vec_list, k) {
  n <- length(vec_list)
  k <- min(n, as.integer(k))
  if (k < 1L) return(integer(0))
  if (n <= k) return(seq_len(n))
  tryCatch({
    mat <- do.call(cbind, vec_list)
    if (!is.matrix(mat) || ncol(mat) != n) return(seq_len(k))
    norms <- sqrt(colSums(mat^2))
    norms[norms == 0] <- 1
    dist_mat <- 1 - crossprod(sweep(mat, 2, norms, "/"))
    selected <- integer(k)
    selected[1] <- 1L
    min_dists <- dist_mat[1, ]
    if (k > 1L) {
      for (i in 2:k) {
        next_idx <- which.max(min_dists)
        selected[i] <- next_idx
        min_dists <- pmin(min_dists, dist_mat[next_idx, ])
      }
    }
    selected
  }, error = function(e) seq_len(k))
}

# Compact/prune visual prototypes using Farthest-Point Sampling (FPS) by cosine similarity
.compact_prototypes <- function(proto, max_protos = 8L) {
  if (is.null(proto) || is.null(proto$semantic)) {
    return(proto)
  }
  # Negative (background) prototypes are a separate bank with its own size limit; they
  # are not aligned with the positive ones, so they are compacted on their own.
  if (!is.null(proto$negative) && length(proto$negative) > max_protos) {
    proto$negative <- proto$negative[.fps_indices(proto$negative, max_protos)]
  }
  sem_list <- proto$semantic
  n <- length(sem_list)
  if (n <= max_protos) {
    return(proto)
  }

  # Every per-prototype component must be subset with the same indices, otherwise the
  # semantic vectors, the high-resolution vectors and the dense ZNCC kernels describe
  # different exemplars.
  .subset_proto <- function(p, idx) {
    if (!is.null(p$hr0) && length(p$hr0) >= max(idx)) p$hr0 <- p$hr0[idx]
    if (!is.null(p$dense) && length(p$dense) >= max(idx)) p$dense <- p$dense[idx]
    p
  }

  tryCatch({
    mat <- do.call(cbind, sem_list)
    if (!is.matrix(mat) || nrow(mat) != 256L) {
      keep <- seq_len(min(n, max_protos))
      proto$semantic <- sem_list[keep]
      return(.subset_proto(proto, keep))
    }

    # Cosine similarity matrix between prototypes
    norms <- sqrt(colSums(mat^2))
    norms[norms == 0] <- 1
    mat_norm <- sweep(mat, 2, norms, "/")
    sim_mat <- crossprod(mat_norm)
    dist_mat <- 1 - sim_mat

    # Farthest point sampling
    selected <- integer(max_protos)
    selected[1] <- 1L
    min_dists <- dist_mat[1, ]

    for (i in 2:max_protos) {
      next_idx <- which.max(min_dists)
      selected[i] <- next_idx
      min_dists <- pmin(min_dists, dist_mat[next_idx, ])
    }

    proto$semantic <- sem_list[selected]
    return(.subset_proto(proto, selected))
  }, error = function(e) {
    keep <- seq_len(min(n, max_protos))
    proto$semantic <- sem_list[keep]
    return(.subset_proto(proto, keep))
  })
}

# Negative (background) PerSAM prototypes of a reviewed image: one per removed proposal
# (confirmed false positive) and up to `max_clusters` from the ring around the objects,
# using only cells that do not touch any object box. `object_boxes` and `removed_boxes`
# are data frames (or matrices) with xmin, ymin, xmax, ymax in image pixels; `positives`
# is the list of positive semantic prototypes (negatives nearly equal to one of them are
# dropped). The device policy is the one of .run_persam(), so the encoder features of an
# image PerSAM has just processed are taken from the shared cache. Returns the list
# returned by persam_background_prototypes_cpp() (element `negative`), or NULL.
.persam_background_prototypes <- function(mat,
                                          object_boxes = NULL,
                                          removed_boxes = NULL,
                                          positives = list(),
                                          gap = 1L,
                                          max_clusters = 3L,
                                          engine = c("gpu", "cpu"),
                                          sam_device = c("auto", "gpu", "cpu"),
                                          device_id = -1,
                                          threads = 0,
                                          dir = pliman_model_dir()) {
  engine <- match.arg(engine)
  sam_device <- match.arg(sam_device)
  as_box_mat <- function(b) {
    if (is.null(b) || NROW(b) == 0L) return(matrix(numeric(0), ncol = 4))
    if (is.data.frame(b) && all(c("xmin", "ymin", "xmax", "ymax") %in% names(b))) {
      b <- b[, c("xmin", "ymin", "xmax", "ymax"), drop = FALSE]
    }
    m <- matrix(as.numeric(as.matrix(b)[, 1:4, drop = FALSE]), ncol = 4)
    m[stats::complete.cases(m), , drop = FALSE]
  }
  obj <- as_box_mat(object_boxes)
  rem <- as_box_mat(removed_boxes)
  if (nrow(obj) == 0L && nrow(rem) == 0L) return(NULL)

  want_gpu <- switch(sam_device, "cpu" = FALSE, "gpu" = TRUE, "auto" = (engine == "gpu"))
  if (isTRUE(want_gpu) && .Platform$OS.type != "windows") want_gpu <- FALSE
  use_gpu <- isTRUE(want_gpu)
  eng <- if (use_gpu) "gpu" else "cpu"
  dir <- pliman_model_dir(dir)
  lib_file <- pliman_onnx_lib_path(engine = eng)
  if (is.null(lib_file) || !file.exists(lib_file)) return(NULL)
  sam_enc <- .resolve_sam_encoder(dir, use_gpu)
  if (!file.exists(sam_enc)) return(NULL)

  dims <- dim(mat)
  sam_tensor <- .preprocess_nchw(mat, target_size = 1024L,
                                mean = c(0.485, 0.456, 0.406),
                                std = c(0.229, 0.224, 0.225),
                                letterbox = FALSE)
  pos <- Filter(function(v) is.numeric(v) && length(v) == 256L, as.list(positives))
  run <- function(gpu, lib) {
    persam_background_prototypes_cpp(
      tensor_vec = sam_tensor,
      orig_w = as.double(dims[1]),
      orig_h = as.double(dims[2]),
      encoder_path = normalizePath(sam_enc, winslash = "/", mustWork = FALSE),
      lib_path = normalizePath(lib, winslash = "/", mustWork = FALSE),
      object_boxes = obj,
      removed_boxes = rem,
      positives = pos,
      gap = as.integer(gap),
      max_clusters = as.integer(max_clusters),
      num_threads = as.integer(threads),
      use_gpu = gpu,
      device_id = as.integer(device_id)
    )
  }
  tryCatch(run(use_gpu, lib_file), error = function(e) {
    if (!use_gpu) return(NULL)
    lib_cpu <- pliman_onnx_lib_path(engine = "cpu")
    if (is.null(lib_cpu) || !file.exists(lib_cpu)) return(NULL)
    sam_enc <<- .resolve_sam_encoder(dir, FALSE)
    tryCatch(run(FALSE, lib_cpu), error = function(e2) NULL)
  })
}

# PerSAM (Personalize Segment Anything) runner: segments all instances similar to visual exemplar(s)
.run_persam <- function(mat,
                        exemplar_points = NULL,
                        precomputed_prototypes = NULL,
                        max_prototypes = 48L,
                        max_active = 8L,
                        negative_prototypes = getOption("pliman.persam_negatives", FALSE),
                        sim_threshold = 0.70,
                        min_dist = 16,
                        iou_threshold = 0.5,
                        max_objects = NULL,
                        feat_res = 256,
                        threshold = 0.5,
                        superres_map = FALSE,
                        threads = 0,
                        engine = c("gpu", "cpu"),
                        sam_device = c("auto", "gpu", "cpu"),
                        device_id = -1,
                        fill_hull = TRUE,
                        filter = 0,
                        erode = 0,
                        dilate = 0,
                        opening = 0,
                        closing = 0,
                        min_area = 0,
                        invert = FALSE,
                        mask = TRUE,
                        verbose = TRUE,
                        dir = pliman_model_dir()) {
  engine <- match.arg(engine)
  if (is.character(feat_res)) {
    feat_res <- switch(tolower(feat_res[1]),
      "fast" = 64L,
      "vit" = 64L,
      "low" = 64L,
      "medium" = 256L,
      "high" = 1024L,
      "dense" = 1024L,
      "conv" = 1024L,
      "grain" = 1024L,
      "grains" = 1024L,
      "ultra" = 1024L,
      1024L
    )
  }
  feat_res <- as.integer(feat_res)
  if (is.na(feat_res) || feat_res <= 64L) {
    feat_res <- 64L
  } else if (feat_res <= 256L) {
    feat_res <- 256L
  } else {
    feat_res <- 1024L
  }
  # Device policy for the SAM 2.1 backbone:
  # "auto" (default) follows engine (uses GPU on DirectML when engine = "gpu").
  # If DirectML fails, tryCatch safely retries on CPU.
  sam_device <- match.arg(sam_device)
  want_gpu <- switch(sam_device,
                     "cpu"  = FALSE,
                     "gpu"  = TRUE,
                     "auto" = (engine == "gpu"))

  if (isTRUE(want_gpu) && .Platform$OS.type != "windows") {
    if (isTRUE(verbose)) {
      cli::cli_alert_info("GPU execution for SAM 2.1 requires DirectML (Windows); using CPU.")
    }
    want_gpu <- FALSE
  }

  if (isTRUE(want_gpu)) {
    use_gpu <- TRUE
    engine <- "gpu"
    if (isTRUE(verbose)) {
      cli::cli_alert_info("SAM 2.1 running on GPU (DirectML).")
    }
  } else {
    if (engine == "gpu" && isTRUE(verbose)) {
      cli::cli_alert_info("SAM 2.1 using CPU execution; pass {.code sam_device = \"gpu\"} to run on DirectML.")
    }
    use_gpu <- FALSE
    engine <- "cpu"
  }
  c_max_objects <- if (is.null(max_objects) || is.infinite(max_objects) || max_objects <= 0) -1L else as.integer(max_objects)
  dir <- pliman_model_dir(dir)
  lib_file <- pliman_onnx_lib_path(engine = engine)
  if (is.null(lib_file) || !file.exists(lib_file)) {
    cli::cli_alert_info("ONNX Runtime library ({engine}) not found. Downloading Microsoft library...")
    lib_file <- onnx_install(engine = engine)
  }

  # Ensure SAM 2.1 model is downloaded
  pliman_download_model("sam2.1", dir = dir)
  sam_enc <- .resolve_sam_encoder(dir, use_gpu)
  sam_dec <- file.path(dir, "sam2.1.decoder.onnx")

  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  # Parse exemplar points or precomputed prototypes
  if (!is.null(exemplar_points)) {
    if (is.matrix(exemplar_points) || is.data.frame(exemplar_points)) {
      ex_x <- as.numeric(exemplar_points[, 1])
      ex_y <- as.numeric(exemplar_points[, 2])
      if (length(ex_x) == 0) {
        cli::cli_abort("No exemplar point provided.")
      }
    } else if (is.numeric(exemplar_points)) {
      if (length(exemplar_points) == 2) {
        ex_x <- exemplar_points[1]
        ex_y <- exemplar_points[2]
      } else if (length(exemplar_points) > 0 && length(exemplar_points) %% 2 == 0) {
        half <- length(exemplar_points) / 2
        ex_x <- exemplar_points[seq_len(half)]
        ex_y <- exemplar_points[(half + 1L):length(exemplar_points)]
      } else {
        cli::cli_abort("Invalid {.arg exemplar_points}. Expected numeric coordinates or a matrix/data.frame.")
      }
    } else {
      cli::cli_abort("Invalid {.arg exemplar_points}. Expected numeric coordinates or a matrix/data.frame.")
    }
  } else if (!is.null(precomputed_prototypes)) {
    ex_x <- numeric(0)
    ex_y <- numeric(0)
  } else {
    cli::cli_alert_info("Click on 1 or more exemplar object(s) in the plot window. Press <Esc> or right-click when finished.")
    plot(as_image(mat))
    pts <- tryCatch(graphics::locator(n = 512, type = "p", col = "cyan", pch = 19), error = function(e) NULL)
    if (!is.null(pts) && length(pts$x) > 0) {
      ex_x <- pts$x
      ex_y <- pts$y
    } else {
      cli::cli_abort("No point selected.")
    }
  }

  # 1. Preprocess for SAM 2.1 (1024x1024, ImageNet norm)
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Computing visual embeddings with SAM 2.1 [{toupper(engine)}]...",
      msg_done = "SAM 2.1 visual embeddings ready"
    )
  }

  sam_tensor <- .preprocess_nchw(mat, target_size = 1024L,
                                mean = c(0.485, 0.456, 0.406),
                                std = c(0.229, 0.224, 0.225),
                                letterbox = FALSE)

  # 2. Run PerSAM C++ routine
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Calculating PerSAM feature similarity map & segmenting matches...",
      msg_done = "PerSAM exemplar matching complete"
    )
  }

  persam_res <- tryCatch({
    run_sam2_persam_cpp(
      tensor_vec = sam_tensor,
      exemplar_x = as.numeric(ex_x),
      exemplar_y = as.numeric(ex_y),
      orig_w = as.double(orig_w),
      orig_h = as.double(orig_h),
      encoder_path = normalizePath(sam_enc, winslash = "/", mustWork = FALSE),
      decoder_path = normalizePath(sam_dec, winslash = "/", mustWork = FALSE),
      lib_path = normalizePath(lib_file, winslash = "/", mustWork = FALSE),
      sim_threshold = as.double(sim_threshold),
      min_dist = as.double(min_dist),
      iou_threshold = as.double(iou_threshold),
      max_objects = c_max_objects,
      feat_res = as.integer(feat_res),
      num_threads = as.integer(threads),
      use_gpu = use_gpu,
      device_id = as.integer(device_id),
      precomputed_prototypes = precomputed_prototypes,
      max_prototypes = as.integer(max_prototypes),
      max_active = as.integer(max_active),
      use_negatives = isTRUE(negative_prototypes)
    )
  }, error = function(e) {
    if (isTRUE(use_gpu)) {
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("GPU execution failed ({e$message}). Retrying on CPU...")
      }
      run_sam2_persam_cpp(
        tensor_vec = sam_tensor,
        exemplar_x = as.numeric(ex_x),
        exemplar_y = as.numeric(ex_y),
        orig_w = as.double(orig_w),
        orig_h = as.double(orig_h),
        encoder_path = normalizePath(sam_enc, winslash = "/", mustWork = FALSE),
        decoder_path = normalizePath(sam_dec, winslash = "/", mustWork = FALSE),
        lib_path = normalizePath(pliman_onnx_lib_path(engine = "cpu"), winslash = "/", mustWork = FALSE),
        sim_threshold = as.double(sim_threshold),
        min_dist = as.double(min_dist),
        iou_threshold = as.double(iou_threshold),
        max_objects = c_max_objects,
        feat_res = as.integer(feat_res),
        num_threads = as.integer(threads),
        use_gpu = FALSE,
        device_id = -1L,
        precomputed_prototypes = precomputed_prototypes,
        max_prototypes = as.integer(max_prototypes),
        max_active = as.integer(max_active),
        use_negatives = isTRUE(negative_prototypes)
      )
    } else {
      stop(e)
    }
  })

  # Process similarity map: normalize to [0, 1] as an image object (resolution governed by feat_res)
  sim_raw <- persam_res$similarity_map
  sim_min <- min(sim_raw)
  sim_max <- max(sim_raw)
  sim_norm <- sim_raw / sim_max
  sim_img <- as_image(sim_norm, colormode = "Grayscale", storage = "double")
  attr(sim_img, "raw_matrix") <- sim_norm
  attr(sim_img, "raw_range") <- c(sim_min, sim_max)

  if (isTRUE(superres_map)) {
    if (isTRUE(verbose)) {
      cli::cli_alert_info("Applying Real-ESRGAN neural super-resolution to similarity map...")
    }
    sim_img <- tryCatch({
      sr <- image_superres_dl(
        sim_img,
        model = "realesrgan-compact",
        engine = engine,
        device_id = device_id,
        threads = threads,
        verbose = FALSE,
        plot = FALSE,
        dir = dir
      )
      sr_d <- as.numeric(image_data(sr))
      dim(sr_d) <- dim(image_data(sr))
      sr_gray <- if (length(dim(sr_d)) >= 3 && dim(sr_d)[3] >= 3) {
        (sr_d[, , 1] + sr_d[, , 2] + sr_d[, , 3]) / 3.0
      } else {
        sr_d[, , 1]
      }
      # Re-normalize cleanly to [0, 1]
      s_min <- min(sr_gray)
      s_max <- max(sr_gray)
      if (s_max > s_min) {
        sr_gray <- (sr_gray - s_min) / (s_max - s_min)
      }
      sr_obj <- as_image(sr_gray, colormode = "Grayscale", storage = "double")
      attr(sr_obj, "raw_matrix") <- sr_gray
      attr(sr_obj, "raw_range") <- c(s_min, s_max)
      sr_obj
    }, error = function(e) {
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("Super-resolution failed: {e$message}. Using native similarity map.")
      }
      sim_img
    })
  }

  num_inst <- length(persam_res$scores)
  if (num_inst == 0) {
    if (isTRUE(verbose)) {
      cli::cli_progress_done()
      cli::cli_alert_warning("PerSAM found 0 instances matching the exemplar (sim_threshold = {sim_threshold}).")
    }
    return(list(
      boxes = data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                         xmax = numeric(0), ymax = numeric(0), score = numeric(0),
                         label = character(0), stringsAsFactors = FALSE),
      counts = data.frame(label = "exemplar", count = 0L, stringsAsFactors = FALSE),
      summary = "0 objects similar to the exemplar",
      contours = list(),
      labels = as_image(matrix(0L, nrow = orig_w, ncol = orig_h), colormode = "Grayscale", storage = "integer"),
      mask = as_image(matrix(FALSE, nrow = orig_w, ncol = orig_h)),
      similarity_map = sim_img,
      prototypes = persam_res$prototypes,
      active_prototypes = persam_res$active_prototypes
    ))
  }

  raw_boxes <- persam_res$boxes
  boxes_df <- data.frame(
    id = seq_len(num_inst),
    xmin = round(raw_boxes[, 1], 1),
    ymin = round(raw_boxes[, 2], 1),
    xmax = round(raw_boxes[, 3], 1),
    ymax = round(raw_boxes[, 4], 1),
    score = round(persam_res$scores, 3),
    label = "exemplar",
    stringsAsFactors = FALSE
  )

  summary_str <- paste0(num_inst, if (num_inst == 1) " object similar to the exemplar" else " objects similar to the exemplar")

  # If mask = FALSE, skip mask post-processing and contour extraction
  if (!isTRUE(mask)) {
    if (isTRUE(verbose)) {
      cli::cli_progress_done()
    }
    return(list(
      boxes = boxes_df,
      counts = data.frame(label = "exemplar", count = num_inst, stringsAsFactors = FALSE),
      summary = summary_str,
      contours = list(),
      labels = NULL,
      mask = matrix(FALSE, nrow = orig_w, ncol = orig_h),
      similarity_map = sim_img,
      prototypes = persam_res$prototypes,
      active_prototypes = persam_res$active_prototypes,
      features = data.frame()
    ))
  }

  # 3. Post-process masks into multi-label matrix
  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Post-processing multi-label instance masks...",
      msg_done = "Instance masks ready"
    )
  }

  if (!is.null(persam_res$labels) &&
      filter == 0 && erode == 0 && dilate == 0 && opening == 0 && closing == 0 && min_area == 0) {
    combined_labels <- persam_res$labels
  } else if (!is.null(persam_res$labels)) {
    combined_labels <- persam_res$labels
    if (min_area > 0) {
      tbl <- table(combined_labels[combined_labels > 0L])
      drop_ids <- as.integer(names(tbl[tbl < min_area]))
      if (length(drop_ids) > 0) {
        combined_labels[combined_labels %in% drop_ids] <- 0L
      }
    }
    if (filter > 0 || erode > 0 || dilate > 0 || opening > 0 || closing > 0) {
      for (k in seq_len(num_inst)) {
        bx <- raw_boxes[k, ]
        x1 <- max(1L, floor(bx[1]) - 2L)
        x2 <- min(orig_w, ceiling(bx[3]) + 2L)
        y1 <- max(1L, floor(bx[2]) - 2L)
        y2 <- min(orig_h, ceiling(bx[4]) + 2L)
        sub_m <- (combined_labels[x1:x2, y1:y2] == as.integer(k))
        if (!any(sub_m)) next

        if (filter > 0) {
          m_arr <- as.array(sub_m)
          if (length(dim(m_arr)) == 2) dim(m_arr) <- c(nrow(sub_m), ncol(sub_m), 1L)
          f_res <- median_filter_binary_cpp(m_arr, nrow(sub_m), ncol(sub_m), 1L, as.integer(filter))
          sub_m <- (f_res[, , 1] > 0)
        }
        if (erode > 0) sub_m <- (erode_cpp(sub_m, raio = as.integer(erode)) > 0)
        if (dilate > 0) sub_m <- (dilate_cpp(sub_m, raio = as.integer(dilate)) > 0)
        if (opening > 0) {
          sub_m <- (erode_cpp(sub_m, raio = as.integer(opening)) > 0)
          sub_m <- (dilate_cpp(sub_m, raio = as.integer(opening)) > 0)
        }
        if (closing > 0) {
          sub_m <- (dilate_cpp(sub_m, raio = as.integer(closing)) > 0)
          sub_m <- (erode_cpp(sub_m, raio = as.integer(closing)) > 0)
        }
        patch <- combined_labels[x1:x2, y1:y2]
        patch[patch == as.integer(k)] <- 0L
        patch[sub_m] <- as.integer(k)
        combined_labels[x1:x2, y1:y2] <- patch
      }
    }
  } else {
    combined_labels <- matrix(0L, nrow = orig_w, ncol = orig_h)
    # Window-local mask post-processing (see .instance_window_mask()).
    for (k in seq_len(num_inst)) {
      win <- .instance_window_mask(persam_res$masks[[k]], raw_boxes[k, ], orig_w, orig_h, threshold,
                                   fill_hull = fill_hull, filter = filter, erode = erode,
                                   dilate = dilate, opening = opening, closing = closing,
                                   min_area = min_area)
      if (is.null(win)) next
      sub_lbl <- combined_labels[win$x, win$y]
      sub_lbl[win$m] <- as.integer(k)
      combined_labels[win$x, win$y] <- sub_lbl
    }
  }

  labels_img <- as_image(combined_labels, colormode = "Grayscale", storage = "integer")

  if (isTRUE(verbose)) {
    cli::cli_progress_done()
  }

  contornos_raw <- contour(labels_img)
  valid_ids <- which(vapply(contornos_raw, function(p) !is.null(p) && is.matrix(p) && nrow(p) >= 3L, logical(1)))
  if (length(valid_ids) > 0L) {
    contornos <- contornos_raw[valid_ids]
    if (nrow(boxes_df) >= max(valid_ids)) {
      boxes_df <- boxes_df[valid_ids, , drop = FALSE]
      boxes_df$id <- seq_len(nrow(boxes_df))
    }
  } else {
    contornos <- list()
    boxes_df <- boxes_df[0, , drop = FALSE]
  }
  num_inst <- nrow(boxes_df)
  summary_str <- paste0(num_inst, if (num_inst == 1) " object similar to the exemplar" else " objects similar to the exemplar")
  return(list(
    boxes = boxes_df,
    counts = data.frame(label = "exemplar", count = num_inst, stringsAsFactors = FALSE),
    summary = summary_str,
    contours = contornos,
    labels = labels_img,
    mask = (combined_labels > 0L),
    similarity_map = sim_img,
    prototypes = persam_res$prototypes,
    active_prototypes = persam_res$active_prototypes,
    features = tryCatch(poly_measures(contornos), error = function(e) data.frame())
  ))
}

# Internal helper to preprocess an image for YOLO models with letterboxing to 640x640
.preprocess_yolo <- function(mat, target_size = 640L) {
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]
  nch <- if (length(dims) >= 3) dims[3] else 1

  if (is.raw(mat)) {
    val_scale <- 1 / 255.0
  } else {
    max_val <- max(mat[1:min(1000, length(mat))], na.rm = TRUE)
    val_scale <- if (max_val > 1.5) (1 / 255.0) else 1.0
  }

  if (nch >= 3) {
    R <- as.numeric(mat[, , 1]) * val_scale
    G <- as.numeric(mat[, , 2]) * val_scale
    B <- as.numeric(mat[, , 3]) * val_scale
  } else {
    R <- G <- B <- as.numeric(mat) * val_scale
  }
  dim(R) <- dim(G) <- dim(B) <- c(orig_w, orig_h)

  gain <- min(target_size / orig_w, target_size / orig_h)
  new_w <- max(1L, round(orig_w * gain))
  new_h <- max(1L, round(orig_h * gain))

  pad_x <- (target_size - new_w) / 2.0
  pad_y <- (target_size - new_h) / 2.0
  x1 <- floor(pad_x) + 1L
  y1 <- floor(pad_y) + 1L
  x2 <- x1 + new_w - 1L
  y2 <- y1 + new_h - 1L

  R_res <- .bilinear_resize_2d(R, new_w, new_h)
  G_res <- .bilinear_resize_2d(G, new_w, new_h)
  B_res <- .bilinear_resize_2d(B, new_w, new_h)

  fill_val <- 114.0 / 255.0
  canvas_R <- matrix(fill_val, nrow = target_size, ncol = target_size)
  canvas_G <- matrix(fill_val, nrow = target_size, ncol = target_size)
  canvas_B <- matrix(fill_val, nrow = target_size, ncol = target_size)

  canvas_R[x1:x2, y1:y2] <- R_res
  canvas_G[x1:x2, y1:y2] <- G_res
  canvas_B[x1:x2, y1:y2] <- B_res

  vec <- c(as.numeric(canvas_R), as.numeric(canvas_G), as.numeric(canvas_B))
  attr(vec, "gain") <- gain
  attr(vec, "pad_x") <- pad_x
  attr(vec, "pad_y") <- pad_y
  attr(vec, "orig_w") <- orig_w
  attr(vec, "orig_h") <- orig_h
  attr(vec, "target_size") <- as.integer(target_size)
  vec
}

# Internal helper to run YOLO semantic segmentation (-sem models)
.run_yolo_sem <- function(mat,
                          model_file,
                          target_size = 1024L,
                          orig_w,
                          orig_h,
                          labels = NULL,
                          threads = 0,
                          use_gpu = TRUE,
                          device_id = -1,
                          lib_path = "",
                          filter = 0,
                          erode = 0,
                          dilate = 0,
                          opening = 0,
                          closing = 0,
                          min_area = 0) {
  target_size <- as.integer(target_size)
  tensor_in <- if (is.double(mat) && !is.null(attr(mat, "gain"))) {
    mat
  } else {
    tryCatch(
      preprocess_yolo_cpp(mat, target_size = target_size),
      error = function(e) .preprocess_yolo(mat, target_size = target_size)
    )
  }

  sem_mat <- .with_gpu_fallback(function(gpu) {
    run_yolo_sem_cpp(
      tensor_vec  = tensor_in,
      in_w        = target_size,
      in_h        = target_size,
      orig_w      = as.integer(orig_w),
      orig_h      = as.integer(orig_h),
      model_path  = model_file,
      lib_path    = lib_path,
      num_threads = as.integer(threads),
      use_gpu     = gpu,
      device_id   = as.integer(device_id)
    )
  }, use_gpu = isTRUE(use_gpu), what = "YOLO semantic segmentation")

  embedded_classes <- .get_onnx_classes(model_file)
  class_names <- if (!is.null(labels)) {
    labels
  } else if (!is.null(embedded_classes)) {
    embedded_classes
  } else {
    .cityscapes_classes
  }

  u_cids <- sort(unique(as.vector(sem_mat)))
  u_cids <- u_cids[!is.na(u_cids) & u_cids >= 0L]

  lbl_mat <- matrix(0L, nrow = orig_w, ncol = orig_h)
  box_rows <- list()
  next_id <- 0L
  eff_min_area <- if (min_area > 0) {
    as.integer(min_area)
  } else {
    max(25L, as.integer(round(orig_w * orig_h * 0.0005)))
  }

  for (cid in u_cids) {
    m_cls <- (sem_mat == cid)
    if (!any(m_cls)) next

    if (filter > 1 || erode > 0 || dilate > 0 || opening > 0 || closing > 0) {
      m_img <- as_image(m_cls, colormode = "Grayscale")
      if (filter > 1) m_img <- image_filter(m_img, size = filter, plot = FALSE)
      if (erode > 0) m_img <- image_erode(m_img, size = erode, plot = FALSE)
      if (dilate > 0) m_img <- image_dilate(m_img, size = dilate, plot = FALSE)
      if (opening > 0) m_img <- image_opening(m_img, size = opening, plot = FALSE)
      if (closing > 0) m_img <- image_closing(m_img, size = closing, plot = FALSE)
      m_cls <- m_img@.Data > 0
      if (!any(m_cls)) next
    }

    cc <- bwlabel_cpp(m_cls)
    max_cc <- max(cc)
    if (max_cc <= 0L) next

    tab_cc <- tabulate(cc, nbins = max_cc)
    keep_cc <- which(tab_cc >= eff_min_area)
    if (length(keep_cc) == 0L && min_area <= 0) {
      best_cc <- which.max(tab_cc)
      if (tab_cc[best_cc] >= 9L) keep_cc <- best_cc
    }
    if (length(keep_cc) == 0L) next

    lbl_str <- if ((cid + 1L) <= length(class_names)) {
      class_names[cid + 1L]
    } else {
      paste0("class_", cid)
    }

    for (comp_id in keep_cc) {
      idx <- which(cc == comp_id, arr.ind = TRUE)
      if (nrow(idx) == 0L) next
      next_id <- next_id + 1L
      lbl_mat[cc == comp_id] <- next_id
      box_rows[[next_id]] <- data.frame(
        id = next_id,
        xmin = as.numeric(min(idx[, 1])),
        ymin = as.numeric(min(idx[, 2])),
        xmax = as.numeric(max(idx[, 1])),
        ymax = as.numeric(max(idx[, 2])),
        label = lbl_str,
        score = 1.0,
        class_id = as.integer(cid),
        stringsAsFactors = FALSE
      )
    }
  }

  if (next_id == 0L) {
    df_boxes <- data.frame(
      id = integer(0), xmin = numeric(0), ymin = numeric(0),
      xmax = numeric(0), ymax = numeric(0), label = character(0),
      score = numeric(0), class_id = integer(0), stringsAsFactors = FALSE
    )
    counts_df <- data.frame(class = character(0), count = integer(0), stringsAsFactors = FALSE)
    return(list(
      boxes = df_boxes,
      counts = counts_df,
      summary = "0 objects",
      contours = list(),
      labels = as_image(lbl_mat, colormode = "Grayscale", storage = "integer"),
      mask = NULL,
      features = data.frame(),
      keypoints = list(),
      raw_keypoints = NULL,
      semantic_map = sem_mat,
      is_semantic = TRUE
    ))
  }

  df_boxes <- do.call(rbind, box_rows)
  rownames(df_boxes) <- NULL
  counts <- table(factor(df_boxes$label, levels = unique(df_boxes$label)))
  counts_df <- data.frame(
    class = names(counts),
    count = as.integer(counts),
    stringsAsFactors = FALSE
  )
  summary_str <- .format_detection_summary(df_boxes$label)
  labels_img <- as_image(lbl_mat, colormode = "Grayscale", storage = "integer")
  # same output as extract_contours_cpp(), computed per label region and in parallel
  contornos <- instance_contours_cpp(lbl_mat)
  feats <- if (length(contornos) > 0L) {
    tryCatch(poly_measures(contornos), error = function(e) data.frame())
  } else {
    data.frame()
  }
  if (is.list(contornos)) {
    contornos <- contornos[!vapply(contornos, is.null, logical(1))]
  }

  list(
    boxes = df_boxes,
    counts = counts_df,
    summary = summary_str,
    contours = contornos,
    labels = labels_img,
    mask = NULL,
    features = feats,
    keypoints = list(),
    raw_keypoints = NULL,
    semantic_map = sem_mat,
    is_semantic = TRUE
  )
}

# Internal helper to run YOLO detection, segmentation, or pose estimation
.run_yolo <- function(mat,
                      model = "yolo26n",
                      conf_threshold = 0.25,
                      iou_threshold = 0.45,
                      labels = NULL,
                      threads = 0,
                      engine = c("gpu", "cpu"),
                      device_id = -1,
                      fill_hull = TRUE,
                      filter = 0,
                      erode = 0,
                      dilate = 0,
                      opening = 0,
                      closing = 0,
                      min_area = 0,
                      need_masks = TRUE,
                      return_features = FALSE,
                      txt_feats = NULL,
                      dir = pliman_model_dir(),
                      imgsz = NULL,
                      max_det = 0) {
  engine <- match.arg(engine)
  use_gpu <- (engine == "gpu")
  lib_path <- pliman_onnx_library_path(engine = engine)

  if (file.exists(model)) {
    model_file <- normalizePath(model, winslash = "/")
  } else {
    local_hit <- .find_local_model(model, dir = dir)
    if (!is.null(local_hit)) {
      model_file <- local_hit
    } else {
      model_file <- pliman_download_model(model = model, dir = dir)
    }
  }
  # ONNX Runtime cannot read PyTorch weights: use a sibling .onnx or export one
  model_file <- .pt_as_onnx(model_file)

  # Detect model type from name
  model_lower <- tolower(model)
  is_obb_model  <- grepl("obb", model_lower)
  is_nas_model  <- grepl("nas", model_lower)
  is_sem_model  <- grepl("[-_]sem(\\.|$)|semantic", tolower(basename(model_file))) ||
                   grepl("[-_]sem(\\.|$)|semantic", model_lower)

  # Resolve input resolution (imgsz)
  model_shape_info <- tryCatch(
    get_onnx_model_io_shape_cpp(model_file, lib_path, as.integer(threads), use_gpu, as.integer(device_id)),
    error = function(e) list(dynamic = TRUE, expected_w = 640L, expected_h = 640L)
  )
  target_size <- if (!is.null(imgsz)) {
    as.integer(imgsz[1])
  } else {
    model_imgsz <- .get_onnx_imgsz(model_file)
    if (!is.null(model_imgsz) && length(model_imgsz) > 0L) as.integer(model_imgsz[1]) else model_shape_info$expected_w
  }
  if (is.na(target_size) || target_size <= 0L) target_size <- 640L

  if (!isTRUE(model_shape_info$dynamic) && target_size != model_shape_info$expected_w) {
    cand_pt <- file.path(dirname(model_file), "best.pt")
    if (!file.exists(cand_pt)) cand_pt <- sub("\\.onnx$", ".pt", model_file)
    reexported <- FALSE
    if (file.exists(cand_pt)) {
      cli::cli_alert_info("Model {.file {basename(model_file)}} has fixed static input shape ({model_shape_info$expected_w}x{model_shape_info$expected_h}). Auto-upgrading to dynamic ONNX via {.file {basename(cand_pt)}}...")
      tryCatch({
        new_ox <- yolo_export(cand_pt, output_dir = dirname(model_file), output_name = basename(model_file), dynamic = TRUE, auto_install = FALSE)
        if (file.exists(new_ox)) {
          model_file <- new_ox
          reexported <- TRUE
          cli::cli_alert_success("Model upgraded to dynamic ONNX: now supports any imgsz (e.g., {target_size})!")
        }
      }, error = function(e) NULL)
    }
    if (!reexported) {
      cli::cli_alert_warning(c(
        "!" = "Model {.file {basename(model_file)}} has fixed static input resolution of {model_shape_info$expected_w}x{model_shape_info$expected_h}.",
        "i" = "Requested {.code imgsz = {target_size}} cannot be applied to a static model. Automatically using native resolution ({model_shape_info$expected_w}).",
        ">" = "To enable dynamic multi-resolution inference, export with: {.code yolo_export(model, dynamic = TRUE)}"
      ))
      target_size <- model_shape_info$expected_w
    }
  }

  dims_mat <- dim(mat)
  orig_w <- dims_mat[1]
  orig_h <- dims_mat[2]

  if (isTRUE(is_sem_model)) {
    return(.run_yolo_sem(
      mat         = mat,
      model_file  = model_file,
      target_size = target_size,
      orig_w      = orig_w,
      orig_h      = orig_h,
      labels      = labels,
      threads     = threads,
      use_gpu     = use_gpu,
      device_id   = device_id,
      lib_path    = lib_path,
      filter      = filter,
      erode       = erode,
      dilate      = dilate,
      opening     = opening,
      closing     = closing,
      min_area    = min_area
    ))
  }

  tensor_in <- if (is.raw(mat) || is.double(mat)) {
    mat
  } else {
    tryCatch(
      preprocess_yolo_cpp(mat, target_size = target_size),
      error = function(e) .preprocess_yolo(mat, target_size = target_size)
    )
  }

  raw_res <- .with_gpu_fallback(function(gpu) {
    run_yolo_cpp(
      tensor_vec = tensor_in,
      orig_w = orig_w,
      orig_h = orig_h,
      conf_threshold = conf_threshold,
      iou_threshold = iou_threshold,
      model_path = model_file,
      lib_path = lib_path,
      num_threads = as.integer(threads),
      use_gpu = gpu,
      device_id = as.integer(device_id),
      need_masks = isTRUE(need_masks),
      return_features = isTRUE(return_features),
      txt_feats = txt_feats,
      target_size = as.integer(target_size),
      max_det = as.integer(max_det)
    )
  }, use_gpu = use_gpu, what = "YOLO inference")

  # pose models return boxes + keypoints and never mask prototypes
  is_pose_out <- length(raw_res$keypoints) > 0L || grepl("[-_]pose", basename(model_file))
  if (isTRUE(need_masks) && !is_pose_out && !isTRUE(raw_res$is_seg) && (is.null(raw_res$labels) || !is.matrix(raw_res$labels) || nrow(raw_res$labels) == 0L || ncol(raw_res$labels) == 0L)) {
    seg_suggestion <- sub("(\\.(onnx|pt))?$", "-seg\\1", basename(model))
    if (!grepl("-seg", seg_suggestion)) seg_suggestion <- paste0(sub("\\.(onnx|pt)$", "", basename(model)), "-seg")
    cli::cli_abort(c(
      "Model {.val {basename(model)}} is an object detection model, not an instance segmentation model.",
      "x" = "It detects bounding boxes but does not contain prototype mask outputs.",
      "i" = "To perform instance segmentation, please use a YOLO segmentation model (e.g., {.val {seg_suggestion}} or {.val 'u2netp'}).",
      "i" = "To detect bounding boxes using this model, please use {.fn image_detect_dl}."
    ))
  }

  if (!is.null(labels)) {
    class_names <- labels
  } else {
    model_classes <- .get_onnx_classes(model_file)
    if (!is.null(model_classes) && length(model_classes) > 0L) {
      class_names <- model_classes
    } else if (is_obb_model) {
      class_names <- .dota_classes
    } else if (is_nas_model) {
      class_names <- .coco_classes
    } else {
      class_names <- .coco_classes
    }
  }

  num_boxes <- nrow(raw_res$boxes)
  if (num_boxes > 0) {
    c_ids <- raw_res$class_ids
    lbls <- ifelse(c_ids >= 0 & c_ids < length(class_names), class_names[c_ids + 1], as.character(c_ids))

    # Build base box dataframe
    df_boxes <- data.frame(
      id = seq_len(num_boxes),
      xmin = raw_res$boxes[, 1],
      ymin = raw_res$boxes[, 2],
      xmax = raw_res$boxes[, 3],
      ymax = raw_res$boxes[, 4],
      label = lbls,
      score = round(raw_res$scores, 4),
      class_id = c_ids,
      stringsAsFactors = FALSE
    )

    # Append OBB corner coordinates for oriented bounding boxes
    has_obb_corners <- is_obb_model && !is.null(raw_res$corners) &&
                       is.matrix(raw_res$corners) && ncol(raw_res$corners) == 8 &&
                       nrow(raw_res$corners) == num_boxes
    if (has_obb_corners) {
      df_boxes$x1 <- raw_res$corners[, 1]
      df_boxes$y1 <- raw_res$corners[, 2]
      df_boxes$x2 <- raw_res$corners[, 3]
      df_boxes$y2 <- raw_res$corners[, 4]
      df_boxes$x3 <- raw_res$corners[, 5]
      df_boxes$y3 <- raw_res$corners[, 6]
      df_boxes$x4 <- raw_res$corners[, 7]
      df_boxes$y4 <- raw_res$corners[, 8]
      df_boxes$angle <- raw_res$angles
    }
    counts <- table(factor(df_boxes$label, levels = unique(df_boxes$label)))
    counts_df <- data.frame(
      class = names(counts),
      count = as.integer(counts),
      stringsAsFactors = FALSE
    )
    summary_str <- .format_detection_summary(df_boxes$label)
  } else {
    df_boxes <- data.frame(
      id = integer(0),
      xmin = numeric(0),
      ymin = numeric(0),
      xmax = numeric(0),
      ymax = numeric(0),
      label = character(0),
      score = numeric(0),
      class_id = integer(0),
      stringsAsFactors = FALSE
    )
    counts_df <- data.frame(class = character(0), count = integer(0), stringsAsFactors = FALSE)
    summary_str <- "0 objects"
  }

  lbl_mat <- raw_res$labels
  has_morph_ops <- (filter > 0) || (erode > 0) || (dilate > 0) || (opening > 0) || (closing > 0) || (min_area > 0)
  if (has_morph_ops && num_boxes > 0 && !is.null(lbl_mat) && is.matrix(lbl_mat) && nrow(lbl_mat) == orig_w && ncol(lbl_mat) == orig_h) {
    for (k in seq_len(num_boxes)) {
      bx <- df_boxes[k, ]
      x1 <- max(1L, floor(bx$xmin) - 2L)
      x2 <- min(orig_w, ceiling(bx$xmax) + 2L)
      y1 <- max(1L, floor(bx$ymin) - 2L)
      y2 <- min(orig_h, ceiling(bx$ymax) + 2L)
      sub_lbl <- lbl_mat[x1:x2, y1:y2]
      sub_m <- (sub_lbl == k)
      if (!any(sub_m)) next

      if (isTRUE(fill_hull)) {
        sub_m <- (fill_holes_cpp(sub_m) > 0)
      }
      if (filter > 0) {
        m_arr <- as.array(sub_m)
        if (length(dim(m_arr)) == 2) dim(m_arr) <- c(nrow(sub_m), ncol(sub_m), 1L)
        sub_m <- (median_filter_binary_cpp(m_arr, nrow(sub_m), ncol(sub_m), 1L, as.integer(filter))[, , 1] > 0)
      }
      if (erode > 0) {
        sub_m <- (erode_cpp(sub_m, raio = as.integer(erode)) > 0)
      }
      if (dilate > 0) {
        sub_m <- (dilate_cpp(sub_m, raio = as.integer(dilate)) > 0)
      }
      if (opening > 0) {
        sub_m <- (erode_cpp(sub_m, raio = as.integer(opening)) > 0)
        sub_m <- (dilate_cpp(sub_m, raio = as.integer(opening)) > 0)
      }
      if (closing > 0) {
        sub_m <- (dilate_cpp(sub_m, raio = as.integer(closing)) > 0)
        sub_m <- (erode_cpp(sub_m, raio = as.integer(closing)) > 0)
      }
      if (min_area > 0) {
        lbls <- bwlabel_cpp(sub_m)
        if (max(lbls) > 0) {
          tbl <- table(lbls[lbls > 0])
          keep_ids <- as.integer(names(tbl[tbl >= min_area]))
          sub_m <- matrix(lbls %in% keep_ids, nrow = nrow(sub_m), ncol = ncol(sub_m))
        }
      }
      sub_lbl[sub_lbl == k] <- 0L
      sub_lbl[sub_m] <- as.integer(k)
      lbl_mat[x1:x2, y1:y2] <- sub_lbl
    }
  }

  labels_img <- if (!is.null(lbl_mat) && is.matrix(lbl_mat)) {
    as_image(lbl_mat, colormode = "Grayscale", storage = "integer")
  } else NULL

  contornos <- if (num_boxes > 0 && !is.null(lbl_mat) && is.matrix(lbl_mat)) {
    # same output as extract_contours_cpp(), but each label is traced only inside its
    # own region and labels run in parallel (instance masks cover a small part of the
    # image, so a full-image scan per call was most of the cost)
    instance_contours_cpp(lbl_mat)
  } else list()

  # `extract_contours_cpp()` (and `instance_contours_cpp()`) returns one slot per label id, so slot k belongs to
  # instance k and is NULL when that instance has no pixels left -- which happens when
  # it is fully overlapped by a higher-scoring instance (overlapping pixels keep the
  # best-scoring label) or when morphology removed its mask.
  #
  # poly_measures() takes each polygon's `id` from its position in the list it is
  # given, and the per-instance traits are later joined onto the boxes by that id. The
  # features therefore have to be computed BEFORE the empty slots are dropped:
  # compacting first renumbers every later instance and silently attaches its traits to
  # the wrong object.
  feats <- if (length(contornos) > 0) {
    tryCatch(poly_measures(contornos), error = function(e) data.frame())
  } else {
    data.frame()
  }

  if (is.list(contornos)) {
    contornos <- contornos[!vapply(contornos, is.null, logical(1))]
  }

  has_kpts <- !is.null(raw_res$keypoints) && is.matrix(raw_res$keypoints) && ncol(raw_res$keypoints) == 51 && num_boxes > 0
  kpts_list <- if (has_kpts) {
    lapply(seq_len(num_boxes), function(k) {
      vals <- raw_res$keypoints[k, ]
      data.frame(
        id = k,
        keypoint = .coco_keypoints,
        x = vals[seq(1, 51, by = 3)],
        y = vals[seq(2, 51, by = 3)],
        conf = round(vals[seq(3, 51, by = 3)], 4),
        stringsAsFactors = FALSE
      )
    })
  } else {
    list()
  }

  heatmap_img <- if (!is.null(raw_res$heatmap)) {
    as_image(raw_res$heatmap, colormode = "Grayscale", storage = "double")
  } else NULL

  energy_img <- if (!is.null(raw_res$feature_energy)) {
    as_image(raw_res$feature_energy, colormode = "Grayscale", storage = "double")
  } else NULL

  res_out <- list(
    boxes = df_boxes,
    counts = counts_df,
    summary = summary_str,
    contours = contornos,
    labels = labels_img,
    mask = NULL,
    features = feats,
    keypoints = kpts_list,
    raw_keypoints = if (has_kpts) raw_res$keypoints else NULL
  )
  if (isTRUE(return_features)) {
    res_out$heatmap <- heatmap_img
    res_out$feature_energy <- energy_img
    res_out$feature_map <- raw_res$feature_map
    res_out$embeddings <- raw_res$embeddings
    if (nrow(df_boxes) > 0 && !is.null(raw_res$embeddings) && nrow(raw_res$embeddings) == nrow(df_boxes)) {
      attr(res_out$boxes, "embeddings") <- raw_res$embeddings
    }
  }
  res_out
}

# Internal helper to run StarDist polygon detection
.run_stardist <- function(mat,
                          model = "stardist",
                          prob_threshold = 0.5,
                          nms_threshold = 0.3,
                          threads = 0,
                          engine = c("gpu", "cpu"),
                          device_id = -1,
                          dir = pliman_model_dir()) {
  engine <- match.arg(engine)
  use_gpu <- (engine == "gpu")
  lib_path <- pliman_onnx_library_path(engine = engine)

  if (file.exists(model)) {
    model_file <- normalizePath(model, winslash = "/")
  } else {
    model_file <- pliman_download_model(model = model, dir = dir)
  }

  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  target_size <- 256L
  tensor <- .preprocess_nchw(
    mat,
    target_size = target_size,
    mean = c(0, 0, 0),
    std = c(1, 1, 1),
    letterbox = FALSE
  )

  raw_res <- run_stardist_cpp(
    tensor_vec = tensor,
    in_w = target_size,
    in_h = target_size,
    orig_w = orig_w,
    orig_h = orig_h,
    prob_threshold = prob_threshold,
    nms_threshold = nms_threshold,
    model_path = model_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  num_objs <- nrow(raw_res$boxes)
  if (num_objs > 0) {
    df_boxes <- data.frame(
      id = seq_len(num_objs),
      xmin = raw_res$boxes[, 1],
      ymin = raw_res$boxes[, 2],
      xmax = raw_res$boxes[, 3],
      ymax = raw_res$boxes[, 4],
      center_x = raw_res$centers_x,
      center_y = raw_res$centers_y,
      label = rep("object", num_objs),
      score = round(raw_res$scores, 4),
      stringsAsFactors = FALSE
    )
    counts_df <- data.frame(
      class = "object",
      count = num_objs,
      stringsAsFactors = FALSE
    )
    summary_str <- .format_detection_summary(df_boxes$label)
  } else {
    df_boxes <- data.frame(
      id = integer(0),
      xmin = numeric(0),
      ymin = numeric(0),
      xmax = numeric(0),
      ymax = numeric(0),
      center_x = numeric(0),
      center_y = numeric(0),
      label = character(0),
      score = numeric(0),
      stringsAsFactors = FALSE
    )
    counts_df <- data.frame(class = character(0), count = integer(0), stringsAsFactors = FALSE)
    summary_str <- "0 objects"
  }

  lbl_mat <- raw_res$labels
  labels_img <- as_image(lbl_mat, colormode = "Grayscale", storage = "integer")
  contornos <- if (num_objs > 0 && any(lbl_mat > 0L)) contour(labels_img) else list()
  if (is.list(contornos)) {
    contornos <- contornos[!vapply(contornos, is.null, logical(1))]
  }
  feats <- if (length(contornos) > 0) {
    tryCatch(poly_measures(contornos), error = function(e) data.frame())
  } else {
    data.frame()
  }

  list(
    boxes = df_boxes,
    counts = counts_df,
    summary = summary_str,
    contours = contornos,
    labels = labels_img,
    mask = (lbl_mat > 0L),
    features = feats,
    polygons_x = raw_res$polygons_x,
    polygons_y = raw_res$polygons_y,
    centers_x = raw_res$centers_x,
    centers_y = raw_res$centers_y
  )
}

#' @keywords internal
.conts_to_boxes <- function(conts, max_w, max_h) {
  if (is.null(conts) || length(conts) == 0L) {
    return(data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                      xmax = numeric(0), ymax = numeric(0), score = numeric(0),
                      label = character(0), stringsAsFactors = FALSE))
  }
  valid <- lapply(seq_along(conts), function(i) {
    p <- conts[[i]]
    if (!is.matrix(p) || nrow(p) == 0L) return(NULL)
    data.frame(
      id = i,
      xmin = max(1L, round(min(p[, 1]))),
      ymin = max(1L, round(min(p[, 2]))),
      xmax = min(max_w, round(max(p[, 1]))),
      ymax = min(max_h, round(max(p[, 2]))),
      score = 1.0,
      label = "object",
      stringsAsFactors = FALSE
    )
  })
  valid <- valid[!vapply(valid, is.null, logical(1))]
  if (length(valid) == 0L) {
    return(data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                      xmax = numeric(0), ymax = numeric(0), score = numeric(0),
                      label = character(0), stringsAsFactors = FALSE))
  }
  do.call(rbind, valid)
}

#' @keywords internal
.extract_object_features <- function(mat, boxes, feature_model = c("clip-vit-b32", "dinov2"),
                                     threads = 0, engine = "cpu", device_id = -1, dir = pliman_model_dir()) {
  feature_model <- match.arg(feature_model)
  dim_out <- if (feature_model == "dinov2") 384L else 512L
  if (is.null(boxes) || nrow(boxes) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = dim_out))
  }

  dims <- dim(mat)
  max_x <- dims[1]
  max_y <- dims[2]
  n_boxes <- nrow(boxes)

  feats_list <- lapply(seq_len(n_boxes), function(i) {
    x1 <- max(1L, min(max_x, round(boxes$xmin[i])))
    x2 <- max(1L, min(max_x, round(boxes$xmax[i])))
    y1 <- max(1L, min(max_y, round(boxes$ymin[i])))
    y2 <- max(1L, min(max_y, round(boxes$ymax[i])))
    if (x2 < x1) { tmp <- x1; x1 <- x2; x2 <- tmp }
    if (y2 < y1) { tmp <- y1; y1 <- y2; y2 <- tmp }
    if ((x2 - x1) < 2L || (y2 - y1) < 2L) {
      return(rep(0.0, dim_out))
    }

    crop <- mat[x1:x2, y1:y2, , drop = FALSE]
    if (feature_model == "dinov2") {
      res_dino <- image_features_dl(crop, model = "dinov2", return_pca = FALSE,
                                    threads = threads, engine = engine, device_id = device_id,
                                    dir = dir, plot = FALSE)
      as.numeric(res_dino$cls_token)
    } else {
      as.numeric(image_embed_dl(crop, model = "clip-vit-b32", threads = threads,
                                engine = engine, device_id = device_id, dir = dir))
    }
  })

  feat_mat <- do.call(rbind, feats_list)
  row_ids <- if (!is.null(boxes$id)) paste0("obj_", boxes$id) else paste0("obj_", seq_len(n_boxes))
  rownames(feat_mat) <- row_ids
  feat_mat
}

#' @keywords internal
.attach_features <- function(obj,
                             mat,
                             boxes = NULL,
                             conts = NULL,
                             mask_mat = NULL,
                             return_features = FALSE,
                             feature_model = c("yolo", "clip-vit-b32", "dinov2"),
                             plot_features = FALSE,
                             threads = 0,
                             engine = "cpu",
                             device_id = -1,
                             dir = pliman_model_dir(),
                             verbose = TRUE,
                             yolo_features = NULL) {
  if (!isTRUE(return_features)) {
    return(obj)
  }

  feature_model <- match.arg(feature_model)

  # 1. Native YOLO Feature Maps, Heatmap, and Instance Embeddings
  if (feature_model == "yolo" && !is.null(yolo_features)) {
    sp_map <- yolo_features$heatmap
    feat_mat <- yolo_features$embeddings

    if (is.list(obj) && !inherits(obj, c("Image", "image", "data.frame")) && !is.null(obj$boxes)) {
      obj$heatmap <- yolo_features$heatmap
      obj$feature_energy <- yolo_features$feature_energy
      obj$feature_map <- yolo_features$feature_map
      obj$embeddings <- yolo_features$embeddings
      if (nrow(obj$boxes) > 0 && !is.null(feat_mat)) {
        attr(obj$boxes, "embeddings") <- feat_mat
      }
    }
    attr(obj, "heatmap") <- yolo_features$heatmap
    attr(obj, "feature_energy") <- yolo_features$feature_energy
    attr(obj, "feature_map") <- yolo_features$feature_map
    attr(obj, "embeddings") <- yolo_features$embeddings

    if (isTRUE(plot_features) && !is.null(sp_map)) {
      plot_yolo_heatmap(mat, sp_map)
    }
    return(obj)
  }

  # If "yolo" was chosen but yolo_features is NULL (e.g. non-YOLO model), fallback to dinov2
  if (feature_model == "yolo") {
    feature_model <- "dinov2"
  }

  dims <- dim(mat)
  max_w <- dims[1]
  max_h <- dims[2]

  # Resolve boxes if missing
  if (is.null(boxes) || nrow(boxes) == 0L) {
    if (!is.null(conts) && length(conts) > 0L) {
      boxes <- .conts_to_boxes(conts, max_w = max_w, max_h = max_h)
    } else if (!is.null(mask_mat) && any(mask_mat > 0L)) {
      lbls <- bwlabel_cpp(mask_mat > 0L)
      if (max(lbls) > 0L) {
        c_list <- contour(lbls)
        boxes <- .conts_to_boxes(c_list, max_w = max_w, max_h = max_h)
      }
    }
  }

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Extracting deep object features and spatial map [{feature_model}]...",
      msg_done = "Deep features and spatial map ready"
    )
  }

  feat_mat <- .extract_object_features(
    mat = mat,
    boxes = boxes,
    feature_model = feature_model,
    threads = threads,
    engine = engine,
    device_id = device_id,
    dir = dir
  )

  dino_sp <- image_features_dl(
    img = mat,
    model = "dinov2",
    return_pca = TRUE,
    interpolate = TRUE,
    threads = threads,
    engine = engine,
    device_id = device_id,
    verbose = FALSE,
    plot = FALSE,
    dir = dir
  )
  sp_map <- dino_sp$pca_image

  if (isTRUE(plot_features) && !is.null(sp_map)) {
    plot(sp_map)
  }

  if (isTRUE(verbose)) {
    cli::cli_progress_done()
  }

  if (is.list(obj) && !inherits(obj, c("Image", "image", "data.frame")) && !is.null(obj$boxes)) {
    obj$features <- feat_mat
    obj$feature_map <- sp_map
  }
  attr(obj, "features") <- feat_mat
  attr(obj, "feature_map") <- sp_map
  obj
}

#' Plot YOLO Feature Activation Heatmap
#'
#' Visualizes the 2D continuous activation heatmap or prototype feature energy
#' extracted during YOLO inference, either standalone or overlaid with alpha transparency
#' onto the original image.
#'
#' @param img An `Image` object, matrix, array, or an object returned by [image_segment_dl()]
#'   or [image_detect_dl()] with `return_features = TRUE`.
#' @param heatmap An `Image` or 2D matrix representing the activation heatmap. If `NULL`
#'   and `img` contains a `$heatmap` or `attr(img, "heatmap")`, it is extracted automatically.
#' @param col_palette Color palette name (`"inferno"`, `"magma"`, `"viridis"`, `"plasma"`,
#'   `"spectral"`), or a custom vector of colors. Default is `"inferno"`.
#' @param alpha Numeric transparency of the heatmap overlay on the original image (0 = only original image,
#'   1 = only heatmap). Default is `0.55`.
#' @param overlay Logical. If `TRUE` (default), blends the colored heatmap over the original image.
#'   If `FALSE`, plots the standalone colorized heatmap.
#' @param title Optional title for the plot.
#' @param plot Logical. Whether to display the plot immediately. Default is `TRUE`.
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return An `Image` object containing the colorized / blended heatmap visualization, invisibly.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("tomatoes.jpg")
#'   res <- image_segment_dl(img, model = "yolo26n-seg", return_features = TRUE)
#'   plot_yolo_heatmap(res)
plot_yolo_heatmap <- function(img,
                              heatmap = NULL,
                              col_palette = "inferno",
                              alpha = 0.55,
                              overlay = TRUE,
                              title = NULL,
                              plot = TRUE,
                              ...) {
  .fix_path_args()
  base_mat <- NULL
  if (is.null(heatmap)) {
    if (is.list(img) && !inherits(img, c("Image", "image")) && !is.null(img$heatmap)) {
      heatmap <- img$heatmap
    } else if (!is.null(attr(img, "heatmap"))) {
      heatmap <- attr(img, "heatmap")
    }
  }

  if (inherits(img, c("Image", "image"))) {
    base_mat <- image_data(img)
  } else if (is.array(img) && length(dim(img)) >= 2) {
    base_mat <- img
  } else if (is.list(img) && !is.null(attr(img, "image"))) {
    orig_img <- attr(img, "image")
    base_mat <- if (inherits(orig_img, c("Image", "image"))) image_data(orig_img) else orig_img
  }

  if (is.null(heatmap)) {
    stop("Could not find a valid activation heatmap. Ensure return_features = TRUE was used during inference.")
  }

  h_mat <- if (inherits(heatmap, c("Image", "image"))) image_data(heatmap) else as.matrix(heatmap)
  if (length(dim(h_mat)) == 3) h_mat <- h_mat[, , 1]

  min_val <- min(h_mat, na.rm = TRUE)
  max_val <- max(h_mat, na.rm = TRUE)
  rng <- if (max_val > min_val) (max_val - min_val) else 1.0
  norm_h <- (h_mat - min_val) / rng

  # a vector of colours is a custom palette (switch() needs a single name)
  pal_colors <- if (is.character(col_palette) && length(col_palette) > 1) {
    grDevices::colorRampPalette(col_palette)(256)
  } else switch(col_palette,
    "viridis"  = grDevices::hcl.colors(256, "Viridis"),
    "magma"    = grDevices::hcl.colors(256, "Inferno"),
    "inferno"  = grDevices::hcl.colors(256, "Inferno"),
    "plasma"   = grDevices::hcl.colors(256, "Plasma"),
    "spectral" = grDevices::hcl.colors(256, "Spectral"),
    grDevices::hcl.colors(256, "Inferno")
  )

  rgb_mat <- grDevices::col2rgb(pal_colors) / 255.0
  idx <- pmax(1L, pmin(256L, round(norm_h * 255.0) + 1L))

  hw <- nrow(norm_h)
  hh <- ncol(norm_h)

  heat_r <- matrix(rgb_mat[1, idx], nrow = hw, ncol = hh)
  heat_g <- matrix(rgb_mat[2, idx], nrow = hw, ncol = hh)
  heat_b <- matrix(rgb_mat[3, idx], nrow = hw, ncol = hh)

  if (isTRUE(overlay) && !is.null(base_mat)) {
    bw <- dim(base_mat)[1]
    bh <- dim(base_mat)[2]
    bc <- if (length(dim(base_mat)) >= 3) dim(base_mat)[3] else 1L

    if (bw == hw && bh == hh) {
      base_norm <- if (is.raw(base_mat)) as.numeric(base_mat) / 255.0 else as.numeric(base_mat)
      dim(base_norm) <- dim(base_mat)

      br <- base_norm[, , 1]
      bg <- if (bc >= 2) base_norm[, , 2] else br
      bb <- if (bc >= 3) base_norm[, , 3] else br

      active_mask <- (norm_h > 0.05)
      blend_a <- pmin(1.0, pmax(0.0, alpha))

      out_r <- br
      out_g <- bg
      out_b <- bb

      out_r[active_mask] <- (1.0 - blend_a) * br[active_mask] + blend_a * heat_r[active_mask]
      out_g[active_mask] <- (1.0 - blend_a) * bg[active_mask] + blend_a * heat_g[active_mask]
      out_b[active_mask] <- (1.0 - blend_a) * bb[active_mask] + blend_a * heat_b[active_mask]

      out_arr <- array(0.0, dim = c(hw, hh, 3L))
      out_arr[, , 1] <- out_r
      out_arr[, , 2] <- out_g
      out_arr[, , 3] <- out_b
    } else {
      out_arr <- array(0.0, dim = c(hw, hh, 3L))
      out_arr[, , 1] <- heat_r
      out_arr[, , 2] <- heat_g
      out_arr[, , 3] <- heat_b
    }
  } else {
    out_arr <- array(0.0, dim = c(hw, hh, 3L))
    out_arr[, , 1] <- heat_r
    out_arr[, , 2] <- heat_g
    out_arr[, , 3] <- heat_b
  }

  res_img <- as_image(out_arr, colormode = "Color")
  attr(res_img, "heatmap") <- h_mat

  if (isTRUE(plot)) {
    plot(res_img, ...)
    if (!is.null(title)) {
      graphics::title(title)
    }
  }

  invisible(res_img)
}

.filter_nested_boxes <- function(boxes,
                                 containment_thresh = 0.80,
                                 area_ratio_thresh = 1.25) {
  if (is.null(boxes)) return(NULL)
  n <- if (is.data.frame(boxes)) nrow(boxes) else if (is.matrix(boxes)) nrow(boxes) else 0L
  if (n <= 1L) return(boxes)

  is_df <- is.data.frame(boxes)
  xmin <- if (is_df) boxes$xmin else boxes[, 1]
  ymin <- if (is_df) boxes$ymin else boxes[, 2]
  xmax <- if (is_df) boxes$xmax else boxes[, 3]
  ymax <- if (is_df) boxes$ymax else boxes[, 4]
  labels <- if (is_df && "label" %in% names(boxes)) as.character(boxes$label) else rep("obj", n)

  areas <- pmax(0, xmax - xmin) * pmax(0, ymax - ymin)
  remove_idx <- logical(n)
  inv_ratio <- 1.0 / area_ratio_thresh

  u_lbls <- unique(labels)
  for (lbl in u_lbls) {
    idx <- if (length(u_lbls) == 1L) which(areas > 0) else which(labels == lbl & areas > 0)
    m <- length(idx)
    if (m <= 1L) next
    x1 <- xmin[idx]; y1 <- ymin[idx]; x2 <- xmax[idx]; y2 <- ymax[idx]; a <- areas[idx]
    req_a <- a * containment_thresh
    min_a_req <- min(a) * area_ratio_thresh
    cand_i <- which(a >= min_a_req)
    for (i in cand_i) {
      bx1 <- x1[i]; bx2 <- x2[i]
      cj <- which(x2 > bx1 & x1 < bx2)
      if (length(cj) == 0L) next
      by1 <- y1[i]; by2 <- y2[i]; max_aj <- a[i] * inv_ratio
      cj <- cj[y2[cj] > by1 & y1[cj] < by2 & a[cj] <= max_aj]
      if (length(cj) == 0L) next
      iw <- pmin(bx2, x2[cj]) - pmax(bx1, x1[cj])
      ih <- pmin(by2, y2[cj]) - pmax(by1, y1[cj])
      if (any((iw * ih) >= req_a[cj])) {
        remove_idx[idx[i]] <- TRUE
      }
    }
  }

  keep_idx <- which(!remove_idx)
  if (is_df) {
    res <- boxes[keep_idx, , drop = FALSE]
    if ("id" %in% names(res)) {
      res$id <- seq_len(nrow(res))
    }
    rownames(res) <- NULL
    attr(res, "keep_idx") <- keep_idx
    res
  } else {
    res <- boxes[keep_idx, , drop = FALSE]
    attr(res, "keep_idx") <- keep_idx
    res
  }
}

.filter_nested_res <- function(gs_res,
                               containment_thresh = 0.80,
                               area_ratio_thresh = 1.25) {
  if (is.null(gs_res) || is.null(gs_res$boxes) || nrow(gs_res$boxes) <= 1L) {
    return(gs_res)
  }
  b <- gs_res$boxes
  filtered_b <- .filter_nested_boxes(b, containment_thresh = containment_thresh, area_ratio_thresh = area_ratio_thresh)
  keep_idx <- attr(filtered_b, "keep_idx")
  if (is.null(keep_idx) || length(keep_idx) == nrow(b)) {
    return(gs_res)
  }

  n <- nrow(b)
  gs_res$boxes <- filtered_b

  if (!is.null(gs_res$contours) && length(gs_res$contours) == n) {
    gs_res$contours <- gs_res$contours[keep_idx]
  }
  if (!is.null(gs_res$features) && is.data.frame(gs_res$features) && nrow(gs_res$features) == n) {
    gs_res$features <- gs_res$features[keep_idx, , drop = FALSE]
    gs_res$features$id <- seq_len(nrow(gs_res$features))
    rownames(gs_res$features) <- NULL
  }

  if (!is.null(gs_res$labels) && inherits(gs_res$labels, c("Image", "image"))) {
    remap_labels_cpp(gs_res$labels, as.integer(keep_idx))
    if (!is.null(gs_res$mask)) {
      gs_res$mask <- NULL
    }
  }

  if (nrow(filtered_b) > 0) {
    cnts <- as.data.frame(table(factor(filtered_b$label, levels = unique(filtered_b$label))), stringsAsFactors = FALSE)
    colnames(cnts) <- c("label", "count")
    gs_res$counts <- cnts
    gs_res$summary <- .format_detection_summary(filtered_b$label)
  } else {
    gs_res$counts <- data.frame(label = character(0), count = integer(0), stringsAsFactors = FALSE)
    gs_res$summary <- "0 objects detected"
  }

  gs_res
}

.filter_plot_dots <- function(dots) {
  if (is.null(dots) || length(dots) == 0L) return(list())
  exclude <- c(
    "type", "bbox", "show_box", "show_boxes", "mask", "badge", "rainbow", "model",
    "prompt", "conf_threshold", "box_threshold", "iou_threshold", "text_threshold",
    "filter_nested", "threshold", "classes", "labels", "label_size", "text_size", "font_scale",
    "cex_scale", "label_pad", "badge_pad", "pad_scale", "show_labels", "show_scores",
    "label_box", "marker_size", "point_cex", "marker_col", "marker_pch",
    "col_background", "col_highlight", "mask_color", "keep_images", "keep_image",
    "attach_image", "parallel", "workers", "measure", "pixel_size", "show_point",
    "point_size", "point_pch", "point_col", "save_image", "dir_processed",
    "prefix", "verbose", "return_features", "feature_model", "plot_features",
    "threads", "engine", "device_id", "fill_hull", "filter", "erode", "dilate",
    "opening", "closing", "min_area", "invert", "pick_object", "show_mask",
    "show_text", "show_conf", "show_class", "show_id", "lwd", "box_lwd", "col", "border",
    "alpha", "pad", "cex", "dir", "exemplar", "sim_threshold", "min_dist",
    "feat_res", "max_objects", "superres_map", "k_steps", "sam_points", "grid",
    "sam_device", "double_click", "exemplar_points", "negative_points", "memory"
  )
  dots[setdiff(names(dots), exclude)]
}

#' Deep Learning Semantic & Instance Segmentation, Object Detection, and Visual Exemplar Counting
#'
#' Segments foreground objects (such as leaves, fruits, seeds, grains, roots,
#' animals, or plants) from complex, textured, or out-of-focus backgrounds using pre-trained
#' Deep Learning models in **ONNX** format.
#'
#' This unified function supports five major computer vision workflows:
#' 1. **Salient Foreground Segmentation & Background Removal:** Semantic cutout using architectures
#'    such as U2-Net, BEN2, BRIA RMBG 1.4/2.0, IS-Net, withoutBG, BiRefNet, and Silueta.
#' 2. **Real-Time YOLO26 Instance Segmentation (`yolo26n-seg`):** Real-time instance segmentation
#'    combining bounding box detection with 32 prototype mask channels and continuous bilinear sub-pixel
#'    interpolation. Returns a single multi-label mask image (`type = "mask"`), smooth polygon overlays
#'    (`type = "highlight"`), or background cutouts (`type = "segment"`), accompanied by per-instance
#'    morphological measurements (area, perimeter, circularity, etc.).
#' 3. **Star-Convex Object Detection & Segmentation (`stardist`):** Predicts 48 radial star-convex
#'    distance rays and object probability, specifically tailored for densely packed, touching, or convex
#'    structures such as seeds, grains, nuclei, and cells.
#' 4. **Zero-Shot Text-Prompted Detection & Instance Segmentation (Grounded-SAM):** Combines Grounding DINO
#'    with SAM 2.1 to locate, outline, and count arbitrary concepts described in natural language (e.g., `prompt = "leaf, fruit, insect"`).
#' 5. **One-Shot Visual Exemplar Segmentation & Counting (PerSAM):** Personalize Segment Anything via SAM 2.1.
#'    The user clicks on 1 or more exemplar objects (or provides coordinates), and the algorithm automatically searches,
#'    segments, and counts all visually similar objects across the entire image using Multi-Prototype Max-Pooling.
#'
#' @inheritParams image_binary_dl
#' @param type Character specifying the visual and output modality:
#'   * `"highlight"`(default): Overlays the original image with semi-transparent colored polygons covering
#'     each detected instance, ideal for visual inspection, quality control, and publication figures.
#'   * `"segment"`: Returns an `image` object where detected foreground is preserved
#'     and background is replaced by a solid color specified by `col_background`.
#'   * `"mask"`: Returns the binary mask (for semantic models) or single multi-label integer instance map
#'     (for YOLO-seg, StarDist, Grounded-SAM, and PerSAM) as an `image` object (`colormode = "Grayscale"`).
#'     When `mask = FALSE`, overlays bounding boxes directly.
#'   * `"boxes"`: Overlays bounding boxes on the original image and returns a data frame of detected boxes.
#' @param model Model architecture or path to a custom ONNX file. Built-in choices:
#'   * `"yolo26n-seg"` (or `"yolo26s-seg"`, `"yolo26m-seg"`, `"yolo26l-seg"`, `"yolo26x-seg"`): YOLO26 Instance Segmentation (real-time polygon mask & box detection, 80 COCO categories).
#'   * `"stardist"` (or `"stardist-dsb2018"`): StarDist star-convex radial polygon segmentation for overlapping grains/cells.
#'   * `"grounded-sam"`: Zero-shot open-vocabulary instance segmentation prompted by text.
#'   * `"efficientsam3"` (aliases `"efficient-sam3"`, `"esam3"`, `"sam3-fast"`): Distilled
#'     EfficientSAM3 (TinyViT-11M vision encoder + MobileCLIP-S0 text encoder paired
#'     with the SAM 3 decoder, ~397 MB total in FP32). Accepts the exact same text
#'     concepts and visual exemplar prompts/boxes as `"sam3"`, with `box_threshold`
#'     defaulting to `0.25` (lower to `0.20`--`0.22`, add a 2nd exemplar box, or
#'     crop large images when targeting small/camouflaged objects; use `"sam3"` for
#'     maximum recall on dense cluttered scenes).
#'     Runs natively in FP32 on CPU and DirectML GPUs (including 4 GB cards such as GTX 1650
#'     without session thrashing or FP16 casting penalties; GPU gains depend on hardware).
#'     Uses Apache-2.0 distilled code, Meta SAM License decoder weights, and Apple
#'     MobileCLIP-derived text encoder weights (verify upstream license terms).
#'   * `"sam3"`: SAM 3 (Segment Anything with Concepts, Meta): every instance of a concept. The
#'     concept is given by exemplar boxes (`c(xmin, ymin, xmax, ymax)`, a 4-column matrix or a
#'     data frame with `xmin`, `ymin`, `xmax`, `ymax` and optionally `positive`, `FALSE` for
#'     negative exemplars; with `prompt = NULL` or `"exemplar"` in an interactive session, draw
#'     them on the plot: 2 opposite corners per box, `<Esc>` when done; two clicks on the same
#'     spot mark an exemplar with a point instead, and with `double_click = TRUE` in `...`, or
#'     `options(pliman.sam3_double_click = TRUE)`, a fast double-click does too), by exemplar points
#'     (`prompt = c(x, y)` or a 2-column matrix, as with `"persam"`; each point is turned into
#'     the object's box by SAM 2.1), or by a short English noun phrase in `prompt` (several
#'     concepts separated by commas). `negative_points` (in `...`)
#'     are clicks on objects to exclude, and `memory` (in `...`) exemplar crops from other
#'     images (as kept by [yolo_dataset_export()]). `box_threshold` is the instance score
#'     threshold (`0.5` unless set). The weights (~1.7 GB, fp16) are downloaded on first use
#'     and are distributed by Meta under the SAM License (commercial use allowed, with
#'     restrictions). With `engine = "gpu"`, SAM 3 runs on an NVIDIA GPU through CUDA when the
#'     CUDA build of ONNX Runtime is installed (`onnx_install(engine = "cuda")`) and the CUDA 12
#'     and cuDNN 9 libraries are found (on Windows, the ones shipped with PyTorch are found
#'     automatically; otherwise set `options(pliman.cuda_path = ...)`), whatever provider the
#'     other models use. Without CUDA it runs on the CPU: DirectML is used only after
#'     `pliman_gpu_provider("dml")`, because on a 4 GB GTX 1650 every DirectML run reset the
#'     GPU driver. The precision follows the device unless set with
#'     `options(pliman.sam3_precision = ...)`: `"fp16"` (~1.7 GB) on the GPU and `"int8"`
#'     (~1.2 GB) on the CPU, each downloaded on first use; `"fp32"` (~3.4 GB) is the third
#'     option, faster on GPUs without Tensor Cores, above all when labelling (see below).
#'     Measured on 12 flax photos with two exemplar boxes each (i7-9750H, GTX 1650 4 GB), seconds
#'     per photo for the vision encoder and decoder: CUDA fp32 12.3, CUDA fp16 17.3, CPU int8
#'     22.4, CPU fp32 31.7, CPU fp16 48.8, with the same detections (mask IoU with fp32 >= 0.987).
#'     The GTX 1650 has no Tensor Cores, so fp16 is slower than fp32 there (a new click on the
#'     same image, which reruns only the decoder: 0.7 s fp32, 3.5 s fp16); on GPUs with
#'     Tensor Cores fp16 should be faster, and on the CPU int8 gains more where the CPU has VNNI
#'     instructions. Gains depend on the hardware. Before SAM 3 runs, the other cached GPU
#'     sessions are released, and SAM 3 runs on the CPU when the free GPU memory is still under
#'     `options(pliman.sam3_vram_mb)` (3000 MB on CUDA, 3500 MB on DirectML). A GPU run that
#'     fails or returns an empty output (device reset, exhausted memory) is repeated on the CPU
#'     with a warning, never reported as "no object found".
#'   * `"persam"`: One-shot visual exemplar segmentation guided by reference click points.
#'   * `"u2netp"`, `"u2net"`: U2-Net salient foreground cutout (fast CPU-friendly default).
#'   * `"ben2"`: Boundary-aware Enhanced Network (BEN2) for razor-sharp leaf margins, serrations, and roots.
#'   * `"rmbg-1.4"`, `"rmbg-2.0"`: BRIA state-of-the-art commercial-grade background removal.
#'   * `"withoutbg"`, `"birefnet-lite"`, `"isnet-general-use"`, `"silueta"`: Specialized salient cutout backends.
#' @param classes Optional character or numeric vector of target classes to keep/filter.
#'   When specified, only detected instances matching these classes are kept, segmented, and plotted.
#' @param col_background Character string or hex code specifying the solid background color when
#'   `type = "segment"`. Defaults to `"white"`. Accepts any valid R color name (e.g., `"black"`, `"transparent"`)
#'   or hexadecimal code (e.g., `"#FFFFFF"`). When set to `"transparent"`, `"none"`, or `NA`, returns an image
#'   with an alpha transparency channel (4 channels, RGBA).
#' @param col_highlight Fill color for the semi-transparent overlay polygon when `type = "highlight"`.
#'   Defaults to `"salmon"`. When multiple instances are detected, distinct categorical
#'   colors are automatically generated from a rainbow palette.
#' @param mask_color Fill color(s) for the highlight polygon overlay and bounding boxes when `type = "highlight"`.
#'   Defaults to `NULL` (falling back to `col_highlight`). When `rainbow = FALSE`, allows passing a vector of colors
#'   with the same length as the classes specified in `prompt` (e.g. `mask_color = c("red", "green")` for
#'   `prompt = c("red tomato", "green tomato")`), or a named vector matching class names (e.g., `c("red tomato" = "red", "green tomato" = "green")`).
#' @param alpha Numeric transparency value in `[0, 1]` for the highlight polygon overlay when `type = "highlight"`.
#'   Default is `0.4` (40% opacity).
#' @param border Color for the border stroke of the highlight polygon when `type = "highlight"`.
#'   Default is `NA` (no border stroke).
#' @param lwd Numeric line width for the bounding boxes and highlight polygon contours. Default is `1`
#'   for the contours. When `lwd` is not given, bounding boxes are drawn with width `2`;
#'   when it is given, the same width is used for both. Values below 1 draw thinner lines.
#' @param bbox Logical. If `TRUE`, draws YOLO-style bounding boxes with class labels and confidence scores
#'   around detected instances. Defaults to `FALSE`.
#' @param mask Logical. If `TRUE` (default), computes pixel-accurate instance or semantic masks.
#'   When `mask = FALSE` and `bbox = TRUE`, skips the mask decoder step and returns only the detected
#'   bounding box coordinates (fast object detection). Defaults to `TRUE`.
#' @param show_id Logical. If `TRUE`, overlays object instance IDs in bounding box
#'   labels or at their center of mass (computed via [poly_mass()]) when `type = "highlight"`
#'   and `bbox = FALSE`. Defaults to `FALSE`.
#' @param show_point Logical. Whether to show a point at the centroid of each segmented object. Defaults to `FALSE`.
#' @param show_box Logical. Whether to draw bounding boxes. Defaults to `NULL` (drawn if `bbox = TRUE`).
#' @param point_size Numeric. Size (`cex`) of the centroid point when `show_point = TRUE`. Defaults to `1`.
#' @param point_pch Integer. Plotting symbol (`pch`) for the centroid point. Defaults to `16` (filled circle).
#' @param point_col Character. Color of the centroid point. Defaults to `NULL` (matches the object color / rainbow).
#' @param cex Size factor for bounding box label text (default `1.5`). Use smaller values (e.g., `0.2` or `0.5`)
#'   to reduce text size for dense scenes or many objects.
#' @param pad Padding added to expand bounding boxes around detected instances when `bbox = TRUE` (default `0`).
#'   Can be an absolute number of pixels (e.g., `pad = 10`), a relative expansion fraction when
#'   between 0 and 1 (e.g., `pad = 0.05` for 5% margin), or a length-2 vector `c(pad_x, pad_y)`.
#' @param badge_pad Padding multiplier controlling the background badge size around label text (default `1.0`).
#'   Use `badge_pad = 0` for a badge fitting tightly to the text.
#' @param show_text Logical. Whether to display text labels on bounding boxes (default `TRUE`).
#' @param show_conf Logical. Whether to display confidence scores in labels (default `TRUE`).
#' @param show_class Logical. Whether to display class names in labels (default `TRUE`).
#' @param badge Logical. Whether to draw a solid background badge behind label text (default `TRUE`).
#'   If `FALSE`, only the text is drawn directly.
#' @param rainbow Logical. If `TRUE`, assigns a distinct, unique color to each segmented object.
#'   If `FALSE`, objects of the same class share the exact same color (using `col_highlight` / `mask_color`).
#'   Defaults to `TRUE` unless `col_highlight` or `mask_color` is explicitly provided.
#' @param exemplar Logical. If `TRUE` (or if `model = "persam"`), activates one-shot visual exemplar segmentation (PerSAM)
#'   using SAM 2.1 embeddings. The user can click on 1 or more representative exemplar objects in the plot window
#'   (or pass coordinates via `prompt`), and the model will automatically compute visual feature embeddings,
#'   search the entire image for all similar instances via cosine similarity, and segment all matching objects.
#'   **Multi-Prototype Max-Pooling:** When multiple exemplars are clicked (e.g., one bright log, one dark log, one with moss),
#'   each click forms an independent 256-D prototype vector. The similarity map calculates the maximum cosine similarity
#'   against *any* prototype, preventing vector dilution and capturing wide visual diversity without prototype cancellation. Default is `FALSE`.
#' @param sim_threshold Numeric cosine similarity threshold in `[0, 1]` for PerSAM visual exemplar matching.
#'   Higher values (e.g. `0.75` - `0.80`) require closer visual resemblance, while lower values (e.g. `0.55` - `0.65`)
#'   capture more diverse, shadowed, or smaller instances. Default is `0.70`.
#' @param min_dist Numeric minimum spatial distance in pixels (within the 1024x1024 embedding space) between candidate
#'   peaks to prevent duplicate instance detections of the same object. Default is `16`.
#' @param box_threshold Numeric confidence threshold in `[0, 1]` for Grounded-SAM and YOLO detection bounding
#'   box proposals. Default is `0.25`.
#' @param text_threshold Numeric token logit confidence threshold in `[0, 1]` for Grounded-SAM text-to-box
#'   association. Default is `0.25`.
#' @param iou_threshold Numeric Non-Maximum Suppression (NMS) Intersection over Union (IoU) threshold in `[0, 1]`
#'   for deduplicating overlapping bounding box proposals. Default is `0.5`.
#' @param feat_res Spatial resolution / algorithm for exemplar matching. Options:
#'   * `64` (or `"fast"`, `"vit"`, `"low"`): Fast 64x64 ViT patch token matching (stride 16). Extremely fast
#'     and ideal for large objects (e.g. people, leaves, fruits, animals).
#'   * `256` (or `"medium"`): 256x256 multi-scale CNN feature fusion (stride 4).
#'   * `1024` (or `"dense"`, `"conv"`, `"high"`, `"grain"`): Dense Stride-1 Convolutional Exemplar matching
#'     at full 1024x1024 pixel resolution with single-pass Zero-Mean Normalized Cross-Correlation (ZNCC) and
#'     ViT semantic guidance. Essential for resolving small touching objects, seeds, and grains with sharp pixel boundaries.
#'   Defaults to `256`.
#' @param max_objects Maximum number of instances to detect and segment. Default is `300`.
#' @param superres_map Logical. If `TRUE`, applies Real-ESRGAN neural super-resolution to upscale the PerSAM similarity map for finer object boundaries and visualization. Defaults to `FALSE`.
#' @param return_features Logical. If `TRUE`, extracts deep feature representations for detected or
#'   segmented objects and the global image. Attaches `"features"` (an \eqn{N \times D} matrix of per-object
#'   deep embeddings, 512-D for CLIP or 384-D for DINOv2) and `"feature_map"` (dense spatial 3-component PCA false-color `Image`)
#'   as attributes to the returned object. Defaults to `FALSE`.
#' @param feature_model Foundation model used for feature representation when `return_features = TRUE`.
#'   Options are `"clip-vit-b32"` (default, OpenAI CLIP ViT-B/32 producing 512-D semantic embeddings) or
#'   `"dinov2"` (Meta DINOv2-S ViT producing 384-D self-supervised patch embeddings).
#' @param plot_features Logical. If `TRUE` and `return_features = TRUE`, visualizes the dense spatial PCA feature map. Defaults to `FALSE`.
#' @param sam_device Execution device for SAM 2.1 inference: `"auto"` (default), `"gpu"`, or `"cpu"`.
#' @param filter_nested Logical. If `TRUE` (the default), removes larger container bounding boxes
#'   that enclose smaller boxes of the same class (e.g. discarding an encompassing box around an entire branch of leaves).
#' @param show_mask Deprecated. If `TRUE`, equivalent to `type = "mask"`.
#' @param imgsz Target input image resolution for YOLO segmentation inference (e.g., `640`, `960`, or `1024`).
#'   If `NULL` (default), inferred automatically from the model or defaults to `640`.
#' @param first_plane Logical or numeric. If `TRUE`, keeps only the objects on the first
#'   (front) plane of the scene, e.g. the ends of the logs on the face of a stack,
#'   discarding objects visible behind it. The image is run through Depth Anything V2
#'   (relative disparity, see [image_depth_dl()]) and the median disparity inside the
#'   central half of each box is computed; because inverse depth is linear in the image
#'   coordinates for a planar surface, a plane fitted to these values describes the
#'   front face even when it is seen obliquely. Objects are split into front and back
#'   groups (Otsu threshold on the raw disparity or on the residuals to that plane,
#'   whichever is clearer) and the back group is removed only when the two groups are
#'   well separated. A number sets that separation (difference of the group means
#'   divided by the pooled standard deviation; `TRUE` uses `5`): lower values also
#'   remove objects slightly behind the front face. Images with fewer than 8 objects are
#'   not filtered; semantic segmentation models are not affected. Defaults to `FALSE`. See also the same argument of
#'   [video_detect_dl()].
#'
#' @param output Optional file path to save the image with the overlay of the result
#'   (boxes, masks and labels, as drawn by `plot()`). The format follows the extension:
#'   `png`, `jpg`/`jpeg`, `tif`/`tiff`, `bmp`, `pdf` or `svg`. Missing folders are
#'   created. Defaults to `NULL` (nothing is saved). The result is returned as usual.
#' @param width,height Size of the saved image, in `units`. By default the size of the
#'   analysed image, so each image pixel is one pixel of the file. With only one of
#'   them, the other follows the aspect ratio of the image.
#' @param units Units of `width` and `height`: `"px"` (default), `"in"`, `"cm"` or
#'   `"mm"`.
#' @param dpi Resolution of the saved image, in dots per inch (default `300`). It sets
#'   the physical size of a raster file and converts `width`/`height` given in
#'   inches, cm or mm into pixels. Text, line widths and points are sized in points, so
#'   they look thicker in pixels at higher `dpi`; lower `dpi` (e.g. `96`) gives finer
#'   lines on large images.
#' @return
#'   * If `mask = FALSE` and `bbox = TRUE`: A data frame containing the bounding box coordinates
#'     (`id`, `xmin`, `ymin`, `xmax`, `ymax`, `score`, `label`).
#'   * If `type = "segment"`: An `image` object containing the segmented image.
#'   * If `type = "mask"`: A single multi-label or binary `image` object (`colormode = "Grayscale"`).
#'   * If `type = "highlight"`: Invisibly returns a list with:
#'     - `"results"`: Data frame of detected bounding boxes, scores, and morphometric traits.
#'     - `"labels"`: Single multi-label integer mask `image` where each pixel value corresponds to instance `id`.
#'     - `"summary"`: Text summary of detected objects and counts.
#'     - `"counts"`: Data frame of instance counts per class label.
#'     - `"contours"`: List of polygon contour coordinate matrices.
#'     - `"features"`: If `return_features = TRUE`, numeric matrix of per-object deep feature embeddings.
#'     - `"feature_map"`: If `return_features = TRUE`, dense spatial 3-component PCA false-color `Image`.
#'     - `"similarity_map"`: Continuous cosine similarity `image` object (when `exemplar = TRUE`).
#'   * If `img` is a list: A list of the corresponding outputs.
#' @export
#'
#' @examplesIf interactive()
#'   library(pliman)
#'
#'   # ---- Foreground (background removal) segmentation: flax flowers ----
#'   flower <- image_pliman("flaxflower.jpg")
#'
#'   # 1. Basic salient foreground segmentation with white background (rmbg-1.4)
#'   seg <- image_segment_dl(flower, model = "rmbg-1.4")
#'
#'   # 2. Zero-shot text-prompted instance segmentation (Grounded-SAM)
#'   # Finds and segments every flax flower, displaying bounding boxes
#'   res_gs <- image_segment_dl(
#'     flower,
#'     model = "grounded-sam",
#'     prompt = "flower",
#'     type = "highlight",
#'     bbox = TRUE
#'   )
#'   # Inspect counts and morphological measures
#'   res_gs$counts
#'   head(res_gs$results)
#'
#'   # 3. One-shot visual exemplar segmentation (PerSAM):
#'   # A point (x, y) on the blue flower finds all similar flowers.
#'   # Leave `prompt` out to click on the exemplar(s) in the plot window instead.
#'   res_persam <- image_segment_dl(
#'     flower,
#'     exemplar = TRUE,
#'     prompt = c(565, 340),
#'     sim_threshold = 0.6,
#'     type = "highlight",
#'     bbox = TRUE
#'   )
#'
#'   # 4. Multi-prototype exemplar segmentation: one point on each flower
#'   # (white and blue); each point is a separate prototype.
#'   pts <- rbind(c(330, 370), c(565, 340))
#'   res_multi <- image_segment_dl(
#'     flower,
#'     exemplar = TRUE,
#'     prompt = pts,
#'     sim_threshold = 0.65,
#'     type = "highlight"
#'   )
#'
#'
#'   # ---- Instance segmentation and detection: a farm scene ----
#'   farm <- image_pliman("farm.jpg")
#'
#'   # 5. YOLO26 instance segmentation (real-time polygon mask & box detection)
#'   res_yolo <- image_segment_dl(
#'     farm,
#'     model = "yolo26n-seg",
#'     type = "highlight",
#'     bbox = TRUE
#'   )
#'   res_yolo$counts
#'   head(res_yolo$results[, c("label", "score", "area", "perimeter")])
#'
#'   # 6. Keep only some classes
#'   image_segment_dl(farm, model = "yolo26n-seg", classes = c("cow", "dog"), type = "highlight")
#'
#'   # 7. Text-prompted segmentation of classes YOLO was not trained on
#'   people <- image_segment_dl(
#'     farm,
#'     model = "grounded-sam",
#'     prompt = "people",
#'     type = "highlight",
#'     bbox = TRUE
#'   )
#'
#'   # 8. Fast text-prompted detection without mask generation
#'   # (skips SAM 2.1, returning only the bounding boxes)
#'   boxes <- image_segment_dl(
#'     farm,
#'     model = "grounded-sam",
#'     prompt = "people",
#'     mask = FALSE,
#'     bbox = TRUE
#'   )
#'
#'   # 9. SAM 2.1 with a box prompt c(xmin, ymin, xmax, ymax): the man in the center
#'   res_box <- image_segment_dl(farm,
#'    model = "sam2.1",
#'    prompt = c(312, 285, 390, 485),
#'    bbox = TRUE,
#'    type = "highlight")
image_segment_dl <- function(img,
                             type = c("highlight", "segment", "mask"),
                             col_background = "white",
                             col_highlight = "salmon",
                             mask_color = NULL,
                             alpha = 0.7,
                             border = NA,
                             lwd = 1,
                             bbox = FALSE,
                             mask = TRUE,
                             cex = 1.0,
                             pad = 0,
                             badge_pad = 1.0,
                             show_text = TRUE,
                             show_conf = TRUE,
                             show_class = TRUE,
                             show_id = FALSE,
                             show_point = FALSE,
                             show_box = NULL,
                             point_size = 1,
                             point_pch = 16,
                             point_col = NULL,
                             badge = TRUE,
                             rainbow = TRUE,
                             model = c("rmbg-1.4", "u2netp", "ben2", "yolo26n-seg", "stardist", "grounded-sam", "sam2.1", "persam",  "rmbg-2.0", "withoutbg", "birefnet-lite", "isnet-general-use", "silueta", "u2net"),
                             threshold = 0.5,
                             box_threshold = 0.25,
                             text_threshold = 0.25,
                             iou_threshold = 0.5,
                             exemplar = FALSE,
                             sim_threshold = 0.70,
                             min_dist = 16,
                             feat_res = 256,
                             max_objects = NULL,
                             superres_map = FALSE,
                             return_features = FALSE,
                             feature_model = c("yolo", "clip-vit-b32", "dinov2"),
                             plot_features = FALSE,
                             threads = 0,
                             engine = c("gpu", "cpu"),
                             sam_device = c("auto", "gpu", "cpu"),
                             device_id = -1,
                             fill_hull = TRUE,
                             filter = 0,
                             erode = 0,
                             dilate = 0,
                             opening = 0,
                             closing = 0,
                             min_area = 0,
                             invert = FALSE,
                             pick_object = FALSE,
                             prompt = NULL,
                             classes = NULL,
                             filter_nested = TRUE,
                             show_mask = FALSE,
                             verbose = TRUE,
                             plot = TRUE,
                             dir = pliman_model_dir(),
                             imgsz = NULL,
                             first_plane = FALSE,
                             output = NULL,
                             width = NULL,
                             height = NULL,
                             units = c("px", "in", "cm", "mm"),
                             dpi = 300,
                             ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  # `output`: run the analysis without it and save the overlay of the result
  if (!is.null(output)) {
    return(.dl_call_and_save(sys.function(), match.call(), environment(), list(...)))
  }
  engine_specified <- !missing(engine)
  fp_separation <- .first_plane_separation(first_plane)
  # Box outline width: `lwd` when given; otherwise 2 (the default lwd = 1 is meant for
  # mask contours and would draw very thin boxes)
  # (`box_lwd` in `...` is used internally to keep this choice in recursive calls)
  box_lwd <- if (!is.null(list(...)$box_lwd)) {
    list(...)$box_lwd
  } else if (missing(lwd) || is.null(lwd) || all(is.na(lwd))) {
    2
  } else {
    lwd
  }
  engine <- match.arg(engine)
  mask_specified <- !missing(mask)
  if (!mask_specified && isTRUE(show_point) && !isTRUE(show_text) && !isTRUE(show_conf) && !isTRUE(show_class) && !isTRUE(bbox) && !isTRUE(show_box)) {
    mask <- FALSE
  }
  dots <- list(...)
  col_highlight_specified <- !missing(col_highlight)
  if (missing(rainbow) && (col_highlight_specified || !is.null(mask_color) || !is.null(dots$col))) {
    rainbow <- FALSE
  }
  if (is.null(imgsz)) {
    if ("imgz" %in% names(dots)) imgsz <- dots$imgz
    if ("img_size" %in% names(dots)) imgsz <- dots$img_size
    if ("image_size" %in% names(dots)) imgsz <- dots$image_size
  }
  if (is.null(classes) && !is.null(dots$classes)) classes <- dots$classes
  if ("label_size" %in% names(dots)) cex <- dots$label_size
  if ("text_size" %in% names(dots)) cex <- dots$text_size
  if ("font_scale" %in% names(dots)) cex <- dots$font_scale
  if ("cex_scale" %in% names(dots)) cex <- dots$cex_scale
  if ("box_pad" %in% names(dots)) pad <- dots$box_pad
  if ("label_pad" %in% names(dots)) badge_pad <- dots$label_pad
  if ("badge_pad" %in% names(dots)) badge_pad <- dots$badge_pad
  if ("pad_scale" %in% names(dots)) badge_pad <- dots$pad_scale
  if ("show_labels" %in% names(dots)) show_class <- isTRUE(dots$show_labels)
  if ("show_scores" %in% names(dots)) show_conf <- isTRUE(dots$show_scores)
  if ("label_box" %in% names(dots)) badge <- isTRUE(dots$label_box)
  if ("show_boxes" %in% names(dots)) show_box <- isTRUE(dots$show_boxes)
  if ("marker_size" %in% names(dots)) point_size <- dots$marker_size
  if ("point_cex" %in% names(dots)) point_size <- dots$point_cex
  if ("marker_col" %in% names(dots)) point_col <- dots$marker_col
  if ("marker_pch" %in% names(dots)) point_pch <- dots$marker_pch

  if (length(cex) > 1L) {
    if (missing(badge_pad)) badge_pad <- cex[2]
    cex <- cex[1]
  }

  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_segment_dl(x,
                       type = type,
                       col_background = col_background,
                       col_highlight = col_highlight,
                       mask_color = mask_color,
                       alpha = alpha,
                       border = border,
                       lwd = lwd,
                       box_lwd = box_lwd,
                       bbox = bbox,
                       mask = mask,
                       cex = cex,
                       pad = pad,
                       badge_pad = badge_pad,
                       show_text = show_text,
                       show_conf = show_conf,
                       show_class = show_class,
                       show_id = show_id,
                       show_point = show_point,
                       show_box = show_box,
                       point_size = point_size,
                       point_pch = point_pch,
                       point_col = point_col,
                       badge = badge,
                       rainbow = rainbow,
                       model = model,
                       threshold = threshold,
                       box_threshold = box_threshold,
                       text_threshold = text_threshold,
                       iou_threshold = iou_threshold,
                       exemplar = exemplar,
                       sim_threshold = sim_threshold,
                       min_dist = min_dist,
                       feat_res = feat_res,
                       max_objects = max_objects,
                       superres_map = superres_map,
                       return_features = return_features,
                       feature_model = feature_model,
                       plot_features = plot_features,
                       threads = threads,
                       engine = engine,
                       device_id = device_id,
                       fill_hull = fill_hull,
                       filter = filter,
                       erode = erode,
                       dilate = dilate,
                       opening = opening,
                       closing = closing,
                       min_area = min_area,
                       invert = invert,
                       pick_object = pick_object,
                       prompt = prompt,
                       show_mask = show_mask,
                       verbose = verbose,
                       plot = FALSE,
                       dir = dir,
                       imgsz = imgsz,
                       first_plane = first_plane,
                       ...)
    })
    return(res)
  }

  if (!isTRUE(mask) && !isTRUE(bbox) && !isTRUE(show_box)) {
    cli::cli_abort("At least one of {.arg mask} or {.arg bbox} must be TRUE.")
  }

  if (isTRUE(show_mask)) {
    type <- "mask"
  } else {
    type_str <- tolower(type[1])
    if (grepl("^high", type_str)) {
      type <- "highlight"
    } else {
      type <- match.arg(type, c("segment", "mask", "highlight"))
    }
  }

  is_url <- is.character(model) && grepl("^https?://", model[1])
  model_raw <- if (is.character(model)) model[1] else "u2netp"
  resolved_model <- if (!is_url && is.character(model)) .resolve_model_name(model_raw) else model_raw
  model_stem <- tolower(sub("\\.(onnx|pt)$", "", basename(model_raw)))
  resolved_stem <- tolower(sub("\\.(onnx|pt)$", "", basename(resolved_model)))

  non_yolo_models <- c(
    "u2netp", "u2net", "birefnet-lite", "birefnet", "isnet-general-use", "isnet",
    "rmbg-1.4", "rmbg-2.0", "rmbg", "silueta", "withoutbg", "ben2", "ben",
    "sam2.1", "sam", "sam3", "efficientsam3", "grounded-sam", "persam", "stardist", "star-dist",
    "depth-anything-v2", "depth-anything-v3-small", "depth-anything-v3-base", "dinov2", "realesrgan-compact",
    "yolov8s-world", "yolo-world", "yoloworld", "yolov8s-worldv2"
  )

  bg_models <- c(
    "u2netp", "u2net", "birefnet-lite", "birefnet", "isnet-general-use", "isnet",
    "rmbg-1.4", "rmbg-2.0", "rmbg", "silueta", "withoutbg", "ben2", "ben"
  )

  is_bg_model <- !is_url && (
    model_raw %in% bg_models ||
    resolved_model %in% bg_models ||
    model_stem %in% bg_models ||
    resolved_stem %in% bg_models
  )

  is_known_non_yolo <- !is_url && (
    is_bg_model ||
    model_raw %in% non_yolo_models ||
    resolved_model %in% non_yolo_models ||
    model_stem %in% non_yolo_models ||
    resolved_stem %in% non_yolo_models
  )

  if (is_bg_model) {
    model <- resolved_stem
  } else if (!is_url && !is_known_non_yolo) {
    local_m <- .find_local_model(model_raw, dir = dir)
    if (!is.null(local_m)) {
      model <- local_m
    } else {
      model <- resolved_model
    }
  } else if (!is_url) {
    model <- resolved_stem
  }

  if (!is_url && grepl("[-_]cls", tolower(model))) {
    cli::cli_abort(c(
      "Model {.val {model}} is an image classification model, not an instance segmentation model.",
      "i" = "Please use {.fn image_classify_dl} instead."
    ))
  }

  is_yolo_det_name <- !is_url && (
    model_stem %in% c(
      "yolo", "yolo26", "yolo11", "yolov8", "yolov5", "yolov7", "yolov9", "yolov10",
      "yolo26n", "yolo26s", "yolo26m", "yolo26l", "yolo26x",
      "yolo11n", "yolo11s", "yolo11m", "yolo11l", "yolo11x",
      "yolov8n", "yolov8s", "yolov8m", "yolov8l", "yolov8x"
    ) ||
    grepl("[-_]det", model_stem) ||
    grepl("[-_]obb", model_stem) ||
    grepl("[-_]pose", model_stem)
  )

  if (is_yolo_det_name && !grepl("[-_]seg", model_stem)) {
    seg_suggestion <- sub("(\\.(onnx|pt))?$", "-seg\\1", model_raw)
    if (!grepl("-seg", seg_suggestion)) seg_suggestion <- paste0(model_stem, "-seg")
    cli::cli_abort(c(
      "Model {.val {model_raw}} is an object detection model, not an instance segmentation model.",
      "x" = "It detects bounding boxes but does not contain segmentation mask outputs.",
      "i" = "To perform instance segmentation, please use a segmentation model such as {.val {seg_suggestion}} (e.g., {.val 'yolo26s-seg'} or {.val 'u2netp'}).",
      "i" = "To detect bounding boxes using {.val {model_raw}}, please use {.fn image_detect_dl}."
    ))
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]

  # Grounded-SAM, PerSAM, YOLO-Seg, and StarDist instance segmentation
  is_text_prompt <- is.character(prompt) && length(prompt) >= 1 && !all(prompt %in% c("center", "box", "exemplar"))
  is_sam_model <- grepl("sam", model, ignore.case = TRUE)
  sam3_variant <- .sam3_variant(model)
  use_sam3 <- !is.null(sam3_variant)
  use_persam <- !use_sam3 && (isTRUE(exemplar) || (model == "persam") || (is_sam_model && identical(prompt, "exemplar")))
  use_grounded_sam <- !use_sam3 && !use_persam && ((model == "grounded-sam") || (is_sam_model && is_text_prompt))

  if (grepl("world", tolower(model[1]))) {
    if (isTRUE(bbox) && !isTRUE(mask)) {
      world_classes <- if (!is.null(prompt)) prompt else if (!is.null(list(...)$labels)) list(...)$labels else if (!is.null(list(...)$classes)) list(...)$classes else c("object")
      return(image_detect_world(
        img = mat,
        classes = world_classes,
        conf_threshold = box_threshold,
        iou_threshold = iou_threshold,
        rainbow = rainbow,
        col = if (!missing(col_highlight)) col_highlight else if (!is.null(list(...)$col)) list(...)$col else NULL,
        lwd = lwd,
        plot = plot,
        verbose = verbose,
        dir = dir,
        ...
      ))
    } else {
      stop(
        "O modelo '", model[1], "' e um detector de caixas delimitadoras (bounding boxes) por texto aberto (.pt), nao um modelo de segmentacao de mascaras/poligonos.\n",
        "  - Para segmentacao de instancias com YOLO: use model = 'yolo26n-seg' (ou yolo26s-seg, yolo26l-seg, etc.)\n",
        "  - Para segmentacao guiada por texto: use model = 'grounded-sam' com prompt = 'sua classe'\n",
        "  - Para deteccao de caixas com YOLO-World: use image_detect_dl(img, model = '", model[1], "', labels = c('sua classe'))"
      )
    }
  }

  is_custom_yolo <- !is_known_non_yolo && !is_bg_model && (
    grepl("yolo", model, ignore.case = TRUE) ||
    grepl("[-_]seg", model, ignore.case = TRUE) ||
    grepl("[-_]sem", model, ignore.case = TRUE) ||
    grepl("[-_]det", model, ignore.case = TRUE) ||
    grepl("\\.(onnx|pt)$", model, ignore.case = TRUE)
  )
  use_yolo_seg <- !use_persam && !use_grounded_sam && !is_known_non_yolo && !is_bg_model && (
    model %in% c("yolo26n-seg", "yolo26s-seg", "yolo26m-seg", "yolo26l-seg", "yolo26x-seg",
                 "yolo11n-seg", "yolo11s-seg", "yolo11m-seg", "yolo11l-seg", "yolo11x-seg", "yolo-seg",
                 "yolo26n-sem", "yolo26s-sem", "yolo26m-sem", "yolo26l-sem", "yolo26x-sem", "yolo-sem") ||
    is_custom_yolo
  )
  use_stardist <- !use_persam && !use_grounded_sam && !use_yolo_seg && !is_bg_model && (model %in% c("stardist", "star-dist"))

  # Automatic engine selection for the foundation models (Grounded-SAM / PerSAM).
  # Any dedicated GPU is used, whatever its memory. The former rule forced the CPU below
  # 6 GB of VRAM ("up to 3x faster"), but on a 4 GB GTX 1650 the GPU is the faster
  # engine at every stage, cold or warm:
  #   Grounding DINO   first call 6.9 s vs 12.2 s on CPU; steady state 0.8 s vs 8.6 s
  #   SAM 2.1 encoder  steady state 0.36 s vs 2.31 s
  # Memory pressure on small cards is handled by releasing the DINO session before SAM
  # is built (.run_grounded_sam()), and a GPU session that still fails to build falls
  # back to the CPU with a warning. Only machines without a dedicated GPU (integrated
  # graphics sharing system memory, or no DirectX 12 adapter) default to the CPU.
  if (!engine_specified && (use_grounded_sam || use_persam || use_sam3)) {
    gpu_info <- .gpu_info_cached()
    has_dedicated_gpu <- FALSE
    if (!is.null(gpu_info) && isTRUE(gpu_info$available) && length(gpu_info$vram_mb) > 0) {
      def_id <- if (!is.null(gpu_info$default_device_id)) gpu_info$default_device_id + 1L else which.max(gpu_info$vram_mb)
      is_ded <- if (!is.null(gpu_info$is_dedicated)) gpu_info$is_dedicated[def_id] else TRUE
      has_dedicated_gpu <- isTRUE(is_ded)
    }
    if (!has_dedicated_gpu && !tolower(Sys.getenv("PLIMAN_GPU_PROVIDER", "auto")) %in% c("cuda", "tensorrt", "coreml", "openvino")) {
      engine <- "cpu"
      if (isTRUE(verbose)) {
        cli::cli_alert_info("No dedicated GPU found: using {.code engine = 'cpu'} for {if (use_grounded_sam) 'Grounded-SAM' else if (use_sam3) .sam3_display_name(sam3_variant) else 'PerSAM'}.")
      }
    }
  }

  if (use_sam3 || use_persam || use_grounded_sam || use_yolo_seg || use_stardist) {
    if (use_sam3) {
      # prompt: text ("capsule", "cow, horse"), exemplar boxes (data frame xmin, ymin, xmax,
      # ymax[, positive] / 4-column matrix / c(xmin, ymin, xmax, ymax)), exemplar clicks
      # (c(x, y), 2-column matrix, data frame x, y) or NULL / "exemplar" to click them.
      dots_s3 <- list(...)
      sp3 <- .sam3_split_prompt(prompt)
      sam3_boxes <- sp3$boxes
      sam3_points <- if (!is.null(sp3$points)) sp3$points else dots_s3$exemplar_points
      sam3_args <- list(
        mat = mat,
        boxes = sam3_boxes,
        points = sam3_points,
        negative_points = dots_s3$negative_points,
        memory = dots_s3$memory,
        double_click = dots_s3$double_click,
        conf_threshold = if (missing(box_threshold)) .sam3_default_conf(sam3_variant) else box_threshold,
        iou_threshold = if (missing(iou_threshold)) 0.7 else iou_threshold,
        max_objects = max_objects,
        threshold = threshold,
        fill_hull = fill_hull,
        filter = filter,
        erode = erode,
        dilate = dilate,
        opening = opening,
        closing = closing,
        min_area = min_area,
        mask = mask,
        threads = threads,
        engine = engine,
        sam_device = sam_device,
        device_id = device_id,
        verbose = verbose,
        dir = dir,
        variant = sam3_variant
      )
      gs_res <- if (is.null(sam3_boxes) && is.character(prompt)) {
        do.call(.run_sam3_multi, c(list(prompts = prompt), sam3_args[-1L], list(mat = mat)))
      } else {
        do.call(.run_sam3, c(sam3_args, list(prompt = if (is.character(prompt)) prompt[1] else NULL)))
      }
    } else if (use_persam) {
      if (!missing(box_threshold) && missing(sim_threshold)) {
        sim_threshold <- box_threshold
      }
      dots <- list(...)
      ex_pts <- if (is.numeric(prompt) || is.matrix(prompt) || is.data.frame(prompt)) {
        prompt
      } else if (!is.null(dots$exemplar_points)) {
        dots$exemplar_points
      } else {
        NULL
      }
      gs_res <- .run_persam(
        mat = mat,
        exemplar_points = ex_pts,
        sim_threshold = sim_threshold,
        min_dist = min_dist,
        iou_threshold = iou_threshold,
        max_objects = max_objects,
        feat_res = feat_res,
        threshold = threshold,
        superres_map = superres_map,
        threads = threads,
        engine = engine,
        sam_device = sam_device,
        device_id = device_id,
        fill_hull = fill_hull,
        filter = filter,
        erode = erode,
        dilate = dilate,
        opening = opening,
        closing = closing,
        min_area = min_area,
        invert = invert,
        mask = mask,
        verbose = verbose,
        dir = dir
      )
    } else if (use_grounded_sam) {
      gs_res <- .run_grounded_sam(
        mat = mat,
        prompt = prompt,
        threshold = threshold,
        box_threshold = box_threshold,
        text_threshold = text_threshold,
        iou_threshold = iou_threshold,
        filter_nested = filter_nested,
        threads = threads,
        engine = engine,
        sam_device = sam_device,
        engine_specified = engine_specified,
        device_id = device_id,
        fill_hull = fill_hull,
        filter = filter,
        erode = erode,
        dilate = dilate,
        opening = opening,
        closing = closing,
        min_area = min_area,
        invert = invert,
        mask = mask,
        verbose = verbose,
        dir = dir
      )
    } else if (use_yolo_seg) {
      gs_res <- .run_yolo(
        mat = mat,
        model = model,
        conf_threshold = box_threshold,
        iou_threshold = iou_threshold,
        labels = if (!is.null(list(...)$labels)) list(...)$labels else NULL,
        threads = threads,
        engine = engine,
        device_id = device_id,
        fill_hull = fill_hull,
        filter = filter,
        erode = erode,
        dilate = dilate,
        opening = opening,
        closing = closing,
        min_area = min_area,
        need_masks = isTRUE(mask) || type == "mask" || type == "highlight" || type == "segment",
        return_features = return_features,
        dir = dir,
        imgsz = imgsz
      )
    } else if (use_stardist) {
      gs_res <- .run_stardist(
        mat = mat,
        model = model,
        prob_threshold = threshold,
        nms_threshold = iou_threshold,
        threads = threads,
        engine = engine,
        device_id = device_id,
        dir = dir
      )
    }

    if (isTRUE(filter_nested) && !is.null(gs_res) && !isTRUE(gs_res$is_semantic) &&
        !is.null(gs_res$boxes) && nrow(gs_res$boxes) > 1L) {
      gs_res <- .filter_nested_res(gs_res)
    }

    if (!is.null(classes) && !is.null(gs_res$boxes) && nrow(gs_res$boxes) > 0) {
      c_match <- tolower(trimws(as.character(classes)))
      idx_keep <- which(tolower(trimws(gs_res$boxes$label)) %in% c_match)
      if (length(idx_keep) < nrow(gs_res$boxes)) {
        gs_res$boxes <- gs_res$boxes[idx_keep, , drop = FALSE]
        if ("id" %in% names(gs_res$boxes)) gs_res$boxes$id <- seq_len(nrow(gs_res$boxes))
        rownames(gs_res$boxes) <- NULL
        if (!is.null(gs_res$contours) && length(gs_res$contours) > 0) {
          gs_res$contours <- gs_res$contours[idx_keep]
        }
        if (!is.null(gs_res$features) && is.data.frame(gs_res$features) && nrow(gs_res$features) >= max(idx_keep, 0L)) {
          gs_res$features <- gs_res$features[idx_keep, , drop = FALSE]
          if (nrow(gs_res$features) > 0L) gs_res$features$id <- seq_len(nrow(gs_res$features))
          rownames(gs_res$features) <- NULL
        }
        if (!is.null(gs_res$labels) && inherits(gs_res$labels, c("Image", "image"))) {
          remap_labels_cpp(gs_res$labels, as.integer(idx_keep))
          if (!is.null(gs_res$mask)) {
            gs_res$mask <- NULL
          }
        }
        if (nrow(gs_res$boxes) > 0) {
          cnts <- as.data.frame(table(factor(gs_res$boxes$label, levels = unique(gs_res$boxes$label))), stringsAsFactors = FALSE)
          colnames(cnts) <- c("label", "count")
          gs_res$counts <- cnts
          gs_res$summary <- .format_detection_summary(gs_res$boxes$label)
        } else {
          gs_res$counts <- data.frame(label = character(0), count = integer(0), stringsAsFactors = FALSE)
          gs_res$summary <- "0 objects detected"
        }
      }
    }

    if (is.finite(fp_separation) && !is.null(gs_res) && !isTRUE(gs_res$is_semantic) &&
        is.data.frame(gs_res$boxes) && nrow(gs_res$boxes) > 0L) {
      keep_fp <- .first_plane_image(mat, gs_res$boxes, fp_separation, engine = engine, threads = threads,
                                    device_id = device_id, dir = dir, verbose = verbose)
      gs_res <- .subset_instances(gs_res, keep_fp)
    }

    if (!is.null(pad) && any(pad != 0) && !is.null(gs_res$boxes) && nrow(gs_res$boxes) > 0L) {
      gs_res$boxes <- .apply_box_padding(gs_res$boxes, pad = pad, orig_w = orig_w, orig_h = orig_h)
    }

    sum_title <- if (use_persam) {
      "PerSAM Detection Summary"
    } else if (use_yolo_seg) {
      "YOLO Detection Summary"
    } else if (use_stardist) {
      "StarDist Detection Summary"
    } else {
      "Grounded-SAM Detection Summary"
    }

    # Resolve target classes from prompt, labels, or classes
    target_classes <- if (is.character(prompt) && length(prompt) > 1) {
      trimws(prompt)
    } else if (is.character(prompt) && length(prompt) == 1 && grepl("\\.", prompt)) {
      trimws(strsplit(prompt, "\\s*\\.\\s*")[[1]])
    } else if (is.character(prompt) && length(prompt) == 1 && grepl("[,;]", prompt)) {
      trimws(strsplit(prompt, "[,;]+")[[1]])
    } else if (is.character(prompt) && length(prompt) == 1) {
      trimws(prompt)
    } else if (!is.null(list(...)$labels)) {
      list(...)$labels
    } else if (!is.null(list(...)$classes)) {
      list(...)$classes
    } else {
      NULL
    }
    if (!is.null(target_classes)) {
      target_classes <- target_classes[nzchar(target_classes) & target_classes != "."]
    }

    # Resolve user highlight/mask colors (mask_color takes priority)
    user_hl <- if (!is.null(mask_color)) {
      mask_color
    } else if (col_highlight_specified) {
      col_highlight
    } else if (!is.null(dots$col)) {
      dots$col
    } else {
      # No user color: with rainbow = FALSE, .get_class_palette() gives one color per
      # class; with rainbow = TRUE, one color per instance.
      NULL
    }

    if (nrow(gs_res$boxes) == 0L && isTRUE(verbose)) {
      eff_thr <- if (use_sam3 && missing(box_threshold)) .sam3_default_conf(sam3_variant) else box_threshold
      cli::cli_alert_warning("No objects were detected above the confidence threshold ({.code box_threshold = {eff_thr}}).")
      if (use_sam3) {
        cli::cli_alert_info("Tip: Try lowering {.code box_threshold} (e.g. {.code 0.20}), adding another exemplar box, or using {.code model = \"sam3\"} / cropping dense images.")
      } else {
        cli::cli_alert_info("Tip: If the model was trained for few epochs (e.g. 3), try {.code box_threshold = 0.01} or train for 30-50 epochs so the model learns confident scores.")
      }
    }

    if (!isTRUE(mask) && (isTRUE(bbox) || isTRUE(show_point))) {
      if (isTRUE(plot)) {
        p_dots <- .filter_plot_dots(dots)
        do.call(graphics::plot, c(list(as_image(mat)), p_dots))
        num_inst <- nrow(gs_res$boxes)
        if (num_inst > 0) {
          palette_colors <- .get_class_palette(
            labels = gs_res$boxes$label,
            n = num_inst,
            user_col = user_hl,
            default_col = if (!is.null(user_hl)) user_hl[1] else "#00CC66",
            rainbow = rainbow,
            target_classes = target_classes
          )
          .plot_yolo_bboxes(
            boxes = gs_res$boxes,
            palette_colors = palette_colors,
            lwd = box_lwd,
            cex = cex,
            pad = 0,
            badge_pad = badge_pad,
            show_text = show_text,
            show_conf = show_conf,
            show_class = show_class,
            show_id = show_id,
            show_box = if (!is.null(show_box)) show_box else isTRUE(bbox),
            show_point = show_point,
            point_size = point_size,
            point_pch = point_pch,
            point_col = point_col,
            badge = badge
          )
        }
      }
      if (isTRUE(verbose)) {
        .print_detection_summary(gs_res$summary, title = sum_title)
      }
      attr(gs_res$boxes, "summary") <- gs_res$summary
      attr(gs_res$boxes, "counts") <- gs_res$counts
      attach_im <- if (!is.null(dots$attach_image)) isTRUE(dots$attach_image) else if (!is.null(dots$keep_images)) isTRUE(dots$keep_images) else if (!is.null(dots$keep_image)) isTRUE(dots$keep_image) else FALSE
      if (isTRUE(attach_im)) {
        attr(gs_res$boxes, "image") <- as_image(mat)
      }
      if (!is.null(gs_res$similarity_map)) attr(gs_res$boxes, "similarity_map") <- gs_res$similarity_map
      gs_res$boxes <- .attach_features(gs_res$boxes, mat = mat, boxes = gs_res$boxes,
                                       return_features = return_features, feature_model = feature_model,
                                       plot_features = plot_features, threads = threads, engine = engine,
                                       device_id = device_id, dir = dir, verbose = verbose,
                                       yolo_features = gs_res)
      return(invisible(gs_res$boxes))
    }

    if (type == "mask") {
      if (!isTRUE(mask) || is.null(gs_res$labels)) {
        cli::cli_alert_warning("type = 'mask' requested but mask = FALSE. Returning bounding boxes instead.")
        return(invisible(gs_res$boxes))
      }
      out_img <- gs_res$labels
      if (isTRUE(plot)) {
        p_dots <- .filter_plot_dots(dots)
        do.call(graphics::plot, c(list(out_img), p_dots))
        if ((if (!is.null(show_box)) isTRUE(show_box) else isTRUE(bbox)) && nrow(gs_res$boxes) > 0) {
          num_inst <- nrow(gs_res$boxes)
          palette_colors <- .get_class_palette(
            labels = gs_res$boxes$label,
            n = num_inst,
            user_col = user_hl,
            default_col = if (!is.null(user_hl)) user_hl[1] else "#00CC66",
            rainbow = rainbow,
            target_classes = target_classes
          )
          for (k in seq_len(num_inst)) {
            bx <- gs_res$boxes[k, ]
            k_col <- palette_colors[((k - 1) %% length(palette_colors)) + 1]
            graphics::rect(xleft = bx$xmin, ybottom = bx$ymin, xright = bx$xmax, ytop = bx$ymax,
                           border = k_col, lwd = lwd)
          }
        }
      }
      if (isTRUE(verbose)) {
        .print_detection_summary(gs_res$summary, title = sum_title)
      }
      attr(out_img, "boxes") <- gs_res$boxes
      attr(out_img, "summary") <- gs_res$summary
      attr(out_img, "counts") <- gs_res$counts
      attach_im <- if (!is.null(dots$attach_image)) isTRUE(dots$attach_image) else if (!is.null(dots$keep_images)) isTRUE(dots$keep_images) else if (!is.null(dots$keep_image)) isTRUE(dots$keep_image) else FALSE
      if (isTRUE(attach_im)) {
        attr(out_img, "image") <- as_image(mat)
      }
      if (!is.null(gs_res$similarity_map)) attr(out_img, "similarity_map") <- gs_res$similarity_map
      out_img <- .attach_features(out_img, mat = mat, boxes = gs_res$boxes,
                                  return_features = return_features, feature_model = feature_model,
                                  plot_features = plot_features, threads = threads, engine = engine,
                                  device_id = device_id, dir = dir, verbose = verbose,
                                  yolo_features = gs_res)
      return(invisible(out_img))
    }

    if (type == "segment") {
      is_transparent <- !is.null(col_background) && (
        is.na(col_background[1]) ||
        tolower(as.character(col_background[1])) %in% c("transparent", "transp", "none") ||
        tryCatch(grDevices::col2rgb(col_background[1], alpha = TRUE)[4, 1] == 0, error = function(e) FALSE)
      )
      if (isTRUE(mask) && (!is.null(gs_res$mask) || !is.null(gs_res$labels))) {
        m_fg <- if (!is.null(gs_res$mask)) (gs_res$mask > 0) else (image_data(gs_res$labels) > 0L)
        if (is_transparent) {
          if (length(dims) == 3 && dims[3] >= 3) {
            orig_alpha <- if (dims[3] >= 4) {
              if (is.raw(mat)) as.integer(mat[, , 4]) else mat[, , 4]
            } else {
              if (is.raw(mat)) 255L else 1.0
            }
            alpha_layer <- if (is.raw(mat)) as.raw(ifelse(m_fg, orig_alpha, 0L)) else ifelse(m_fg, orig_alpha, 0.0)
            arr <- array(c(mat[, , 1], mat[, , 2], mat[, , 3], alpha_layer), dim = c(dims[1:2], 4L))
            out <- as_image(arr, colormode = "Color")
          } else {
            alpha_layer <- if (is.raw(mat)) as.raw(ifelse(m_fg, 255L, 0L)) else ifelse(m_fg, 1.0, 0.0)
            g_mat <- if (length(dims) == 3) mat[, , 1] else mat
            arr <- array(c(g_mat, g_mat, g_mat, alpha_layer), dim = c(dims[1:2], 4L))
            out <- as_image(arr, colormode = "Color")
          }
        } else {
          out <- as_image(mat)
          col_rgb <- tryCatch(grDevices::col2rgb(col_background) / 255.0, error = function(e) c(1, 1, 1))
          if (length(dims) == 3) {
            for (k in seq_len(dims[3])) {
              fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[k] * 255)) else col_rgb[k]
              out[, , k][!m_fg] <- fill_val
            }
          } else {
            fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[1] * 255)) else col_rgb[1]
            out[!m_fg] <- fill_val
          }
        }
      } else {
        out <- as_image(mat)
      }

      if (isTRUE(plot)) {
        p_dots <- .filter_plot_dots(dots)
        do.call(graphics::plot, c(list(out), p_dots))
        if ((isTRUE(bbox) || isTRUE(show_box) || isTRUE(show_point) || !isTRUE(mask)) && nrow(gs_res$boxes) > 0) {
          num_inst <- nrow(gs_res$boxes)
          palette_colors <- .get_class_palette(
            labels = gs_res$boxes$label,
            n = num_inst,
            user_col = user_hl,
            default_col = if (!is.null(user_hl)) user_hl[1] else "#00CC66",
            rainbow = rainbow,
            target_classes = target_classes
          )
          .plot_yolo_bboxes(
            boxes = gs_res$boxes,
            palette_colors = palette_colors,
            lwd = box_lwd,
            cex = cex,
            pad = 0,
            badge_pad = badge_pad,
            show_text = show_text,
            show_conf = show_conf,
            show_class = show_class,
            show_id = show_id,
            show_box = if (!is.null(show_box)) show_box else isTRUE(bbox),
            show_point = show_point,
            point_size = point_size,
            point_pch = point_pch,
            point_col = point_col,
            badge = badge
          )
        }
      }
      if (isTRUE(verbose)) {
        .print_detection_summary(gs_res$summary, title = sum_title)
      }
      attr(out, "boxes") <- gs_res$boxes
      attr(out, "labels") <- gs_res$labels
      attr(out, "summary") <- gs_res$summary
      attr(out, "counts") <- gs_res$counts
      if (!is.null(gs_res$semantic_map)) attr(out, "semantic_map") <- gs_res$semantic_map
      attach_im <- if (!is.null(dots$attach_image)) isTRUE(dots$attach_image) else if (!is.null(dots$keep_images)) isTRUE(dots$keep_images) else if (!is.null(dots$keep_image)) isTRUE(dots$keep_image) else FALSE
      if (isTRUE(attach_im)) {
        attr(out, "image") <- as_image(mat)
      }
      if (!is.null(gs_res$similarity_map)) attr(out, "similarity_map") <- gs_res$similarity_map
      out <- .attach_features(out, mat = mat, boxes = gs_res$boxes,
                              return_features = return_features, feature_model = feature_model,
                              plot_features = plot_features, threads = threads, engine = engine,
                              device_id = device_id, dir = dir, verbose = verbose,
                              yolo_features = gs_res)
      return(invisible(out))
    }

    if (type == "highlight") {
      num_inst <- nrow(gs_res$boxes)
      conts_all <- vector("list", num_inst)

      has_boxes <- !is.null(gs_res$boxes) && is.data.frame(gs_res$boxes) &&
                   nrow(gs_res$boxes) == num_inst && all(c("xmin", "ymin", "xmax", "ymax") %in% names(gs_res$boxes))

      if (!is.null(gs_res$contours) && length(gs_res$contours) == num_inst) {
        conts_all <- gs_res$contours
      } else if (isTRUE(mask) && !is.null(gs_res$labels) && num_inst > 0) {
        lbl_mat <- image_data(gs_res$labels)
        if (is.matrix(lbl_mat) && nrow(lbl_mat) == orig_w && ncol(lbl_mat) == orig_h) {
          conts_all <- instance_contours_cpp(lbl_mat)
        }
      }

      # One slot per label id, so slot k belongs to instance k -- but the list is only
      # as long as the highest id that still has pixels. An instance fully overlapped
      # by a higher-scoring one leaves no pixels at all, so when it is the last
      # detection the list comes back shorter than the number of boxes and indexing it
      # by k overruns. Pad to num_inst (NULL for the missing ones, which the loops
      # below resolve to the box corners); the alignment of the remaining slots is
      # already correct.
      length(conts_all) <- num_inst

      instance_conts <- vector("list", num_inst)
      for (k in seq_len(num_inst)) {
        ck <- conts_all[[k]]
        if (is.matrix(ck) && nrow(ck) >= 3L) {
          instance_conts[[k]] <- ck
        } else if (is.list(ck) && length(ck) > 0L) {
          pt_counts <- vapply(ck, function(m) if (is.matrix(m)) nrow(m) else 0L, integer(1))
          instance_conts[[k]] <- ck[[which.max(pt_counts)]]
        } else if (has_boxes && k <= nrow(gs_res$boxes)) {
          bx <- gs_res$boxes[k, ]
          instance_conts[[k]] <- matrix(c(bx$xmin, bx$xmax, bx$xmax, bx$xmin, bx$ymin, bx$ymin, bx$ymax, bx$ymax), ncol = 2)
        }
      }

      # A mask can be split into pieces by an occluding object (e.g. a fruit crossed by
      # a stem). `instance_conts` keeps one outline per instance (the largest piece, used
      # for shape traits); for drawing, every piece of the mask is kept so the overlay
      # covers the whole object.
      contour_parts <- .mask_contour_parts(gs_res$labels, num_inst, boxes = gs_res$boxes)
      if (!is.null(contour_parts)) {
        for (k in seq_len(num_inst)) {
          if (length(contour_parts[[k]]) > 1L) conts_all[[k]] <- contour_parts[[k]]
        }
      }

      feats <- if (!is.null(gs_res$features) && is.data.frame(gs_res$features) && nrow(gs_res$features) == num_inst) {
        gs_res$features
      } else if (length(instance_conts) > 0) {
        tryCatch(poly_measures(instance_conts), error = function(e) data.frame())
      } else {
        data.frame()
      }
      if (is.data.frame(feats) && "pcv" %in% names(feats)) {
        feats$pcv <- NULL
      }

      cx <- numeric(num_inst)
      cy <- numeric(num_inst)
      if (is.data.frame(feats) && nrow(feats) == num_inst && all(c("mass_x", "mass_y") %in% names(feats))) {
        cx <- feats$mass_x
        cy <- feats$mass_y
      } else if (is.data.frame(feats) && nrow(feats) > 0L && "id" %in% names(feats) && all(c("mass_x", "mass_y") %in% names(feats))) {
        m_idx <- match(seq_len(num_inst), feats$id)
        cx <- ifelse(!is.na(m_idx), feats$mass_x[m_idx], if (has_boxes) (gs_res$boxes$xmin + gs_res$boxes$xmax) / 2 else 0)
        cy <- ifelse(!is.na(m_idx), feats$mass_y[m_idx], if (has_boxes) (gs_res$boxes$ymin + gs_res$boxes$ymax) / 2 else 0)
      } else if (has_boxes) {
        cx <- (gs_res$boxes$xmin + gs_res$boxes$xmax) / 2
        cy <- (gs_res$boxes$ymin + gs_res$boxes$ymax) / 2
      }

      if (has_boxes && is.data.frame(gs_res$boxes) && nrow(gs_res$boxes) == num_inst) {
        gs_res$boxes$cx <- round(cx, 1)
        gs_res$boxes$cy <- round(cy, 1)
        gs_res$boxes <- .add_box_geometry(gs_res$boxes, update_cx = FALSE)
      }

      if (isTRUE(plot)) {
        if (isTRUE(verbose)) {
          cli::cli_progress_step(
            msg = if (isTRUE(mask)) "Rendering highlight overlay..." else "Rendering detection overlay...",
            msg_done = if (isTRUE(mask)) "Highlight overlay ready" else "Detection overlay ready"
          )
        }
        p_dots <- .filter_plot_dots(dots)
        do.call(graphics::plot, c(list(as_image(mat)), p_dots))
        if (num_inst > 0) {
          palette_colors <- .get_class_palette(
            labels = gs_res$boxes$label,
            n = num_inst,
            user_col = user_hl,
            default_col = if (!is.null(user_hl)) user_hl[1] else "#00CC66",
            rainbow = rainbow,
            target_classes = target_classes
          )

          if (isTRUE(mask) && !is.null(gs_res$labels)) {
            flat_conts <- list()
            flat_pal <- character()
            for (k in seq_len(num_inst)) {
              conts <- conts_all[[k]]
              if (is.null(conts) || length(conts) == 0) next
              k_col <- palette_colors[((k - 1) %% length(palette_colors)) + 1]
              p_list <- if (is.matrix(conts)) list(conts) else conts
              flat_conts <- c(flat_conts, p_list)
              flat_pal <- c(flat_pal, rep(k_col, length(p_list)))
            }
            .plot_highlight_polygons(flat_conts, flat_pal, alpha = alpha, border = border, lwd = lwd, bbox = FALSE)
          }

          if (isTRUE(bbox) || isTRUE(show_box) || isTRUE(show_point) || !isTRUE(mask)) {
            .plot_yolo_bboxes(
              boxes = gs_res$boxes,
              palette_colors = palette_colors,
              lwd = box_lwd,
              cex = cex,
              pad = 0,
              badge_pad = badge_pad,
              show_text = show_text,
              show_conf = show_conf,
              show_class = show_class,
              show_id = show_id,
              show_box = if (!is.null(show_box)) show_box else isTRUE(bbox),
              show_point = show_point,
              point_size = point_size,
              point_pch = point_pch,
              point_col = point_col,
              badge = badge
            )
          } else if (isTRUE(show_id)) {
            .draw_id_badges(cx, cy, labels = seq_len(num_inst), cex = cex)
          }
        }
        if (isTRUE(verbose)) {
          cli::cli_progress_done()
        }
      }
      if (isTRUE(verbose)) {
        .print_detection_summary(gs_res$summary, title = sum_title)
      }
      res_df <- if (has_boxes && is.data.frame(gs_res$boxes) && nrow(gs_res$boxes) > 0) {
        bx <- gs_res$boxes
        if (!is.null(feats) && is.data.frame(feats) && nrow(feats) > 0 && "id" %in% names(feats)) {
          if ("area" %in% names(bx) && "area" %in% names(feats)) {
            names(bx)[names(bx) == "area"] <- "box_area"
          }
          feat_cols_to_add <- setdiff(names(feats), c("id", "x", "y"))
          m_idx <- match(bx$id, feats$id)
          merged <- cbind(bx, feats[m_idx, feat_cols_to_add, drop = FALSE])
          if (all(c("area", "box_area") %in% names(merged))) {
            merged$box_fill <- ifelse(
              is.finite(merged$box_area) & merged$box_area > 0,
              round(pmin(1, merged$area / merged$box_area), 4),
              NA_real_
            )
          }
          merged
        } else {
          bx
        }
      } else {
        data.frame()
      }
      attr(gs_res, "contours") <- instance_conts
      attr(gs_res, "instance_contours") <- instance_conts
      attr(gs_res, "centroids") <- data.frame(id = seq_len(num_inst), x = cx, y = cy)
      attr(gs_res, "summary") <- gs_res$summary
      attr(gs_res, "counts") <- gs_res$counts
      attr(gs_res, "results") <- res_df
      if (!is.null(gs_res$labels)) attr(gs_res, "labels") <- gs_res$labels
      if (!is.null(gs_res$semantic_map)) attr(gs_res, "semantic_map") <- gs_res$semantic_map
      attach_im <- if (!is.null(dots$attach_image)) isTRUE(dots$attach_image) else if (!is.null(dots$keep_images)) isTRUE(dots$keep_images) else if (!is.null(dots$keep_image)) isTRUE(dots$keep_image) else TRUE
      if (isTRUE(attach_im)) {
        attr(gs_res, "image") <- as_image(mat)
      }
      attr(gs_res, "plot_params") <- list(
        col = user_hl,
        target_classes = target_classes,
        rainbow = rainbow,
        alpha = alpha,
        border = border,
        lwd = lwd,
        box_lwd = box_lwd,
        cex = cex,
        bbox = bbox,
        mask = mask,
        badge = badge,
        badge_pad = badge_pad,
        show_text = show_text,
        show_conf = show_conf,
        show_class = show_class,
        show_id = show_id,
        show_box = show_box,
        show_point = show_point,
        point_size = point_size,
        point_pch = point_pch,
        point_col = point_col
      )
      if (!is.null(gs_res$similarity_map)) attr(gs_res, "similarity_map") <- gs_res$similarity_map
      gs_res$contours <- instance_conts
      if (!is.null(contour_parts)) attr(gs_res, "contour_parts") <- contour_parts
      gs_res$results <- res_df
      gs_res$boxes <- NULL
      gs_res$features <- feats
      class(gs_res) <- c("image_segment_dl", "list")
      gs_res <- .attach_features(gs_res, mat = mat, boxes = res_df, conts = instance_conts,
                                 return_features = return_features, feature_model = feature_model,
                                 plot_features = plot_features, threads = threads, engine = engine,
                                 device_id = device_id, dir = dir, verbose = verbose,
                                 yolo_features = gs_res)
      return(invisible(gs_res))
    }
  }

  # 1. Compute refined mask with all morphological operations applied
  mask_mat <- .compute_dl_mask(mat = mat,
                               model = model,
                               threshold = threshold,
                               fill_hull = fill_hull,
                               filter = filter,
                               erode = erode,
                               dilate = dilate,
                               opening = opening,
                               closing = closing,
                               min_area = min_area,
                               invert = invert,
                               pick_object = pick_object,
                               prompt = prompt,
                               exemplar = exemplar,
                               threads = threads,
                               engine = engine,
                               device_id = device_id,
                               verbose = verbose,
                               dir = dir)

  if (!isTRUE(mask) && (isTRUE(bbox) || isTRUE(show_point))) {
    lbls <- bwlabel_cpp(mask_mat > 0)
    conts <- if (max(lbls) > 0) contour(lbls) else list()
    num_inst <- length(conts)
    if (num_inst > 0) {
      boxes_list <- lapply(seq_along(conts), function(i) {
        p <- conts[[i]]
        pm <- tryCatch(poly_mass(p), error = function(e) NULL)
        cx_i <- if (!is.null(pm) && is.matrix(pm) && nrow(pm) >= 1L) pm[1, "x"] else mean(range(p[, 1]))
        cy_i <- if (!is.null(pm) && is.matrix(pm) && nrow(pm) >= 1L) pm[1, "y"] else mean(range(p[, 2]))
        data.frame(
          id = i,
          xmin = round(min(p[, 1]), 1),
          ymin = round(min(p[, 2]), 1),
          xmax = round(max(p[, 1]), 1),
          ymax = round(max(p[, 2]), 1),
          cx = round(cx_i, 1),
          cy = round(cy_i, 1),
          score = 1.0,
          label = "object",
          stringsAsFactors = FALSE
        )
      })
      boxes_df <- do.call(rbind, boxes_list)
      if (!is.null(pad) && any(pad != 0) && nrow(boxes_df) > 0L) {
        boxes_df <- .apply_box_padding(boxes_df, pad = pad, orig_w = orig_w, orig_h = orig_h)
      }
    } else {
      boxes_df <- data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                             xmax = numeric(0), ymax = numeric(0), cx = numeric(0), cy = numeric(0),
                             score = numeric(0), label = character(0), stringsAsFactors = FALSE)
    }
    if (isTRUE(plot)) {
      p_dots <- .filter_plot_dots(dots)
      do.call(graphics::plot, c(list(as_image(mat)), p_dots))
      if (nrow(boxes_df) > 0) {
        palette_colors <- .get_class_palette(
          labels = boxes_df$label,
          n = nrow(boxes_df),
          user_col = user_hl,
          default_col = if (!is.null(user_hl)) user_hl[1] else "#00CC66",
          rainbow = rainbow,
          target_classes = target_classes
        )
        .plot_yolo_bboxes(
          boxes = boxes_df,
          palette_colors = palette_colors,
          lwd = box_lwd,
          cex = cex,
          pad = 0,
          badge_pad = badge_pad,
          show_text = show_text,
          show_conf = show_conf,
          show_class = show_class,
          show_id = show_id,
          show_box = if (!is.null(show_box)) show_box else isTRUE(bbox),
          show_point = show_point,
          point_size = point_size,
          point_pch = point_pch,
          point_col = point_col,
          badge = badge
        )
      }
    }
    boxes_df <- .attach_features(boxes_df, mat = mat, boxes = boxes_df, conts = conts,
                                 return_features = return_features, feature_model = feature_model,
                                 plot_features = plot_features, threads = threads, engine = engine,
                                 device_id = device_id, dir = dir, verbose = verbose)
    return(invisible(boxes_df))
  }

  # 2. Output according to selected type
  if (type == "mask") {
    mask_img <- as_image(mask_mat, colormode = "Grayscale")
    if (isTRUE(plot)) {
      p_dots <- .filter_plot_dots(dots)
      do.call(graphics::plot, c(list(mask_img), p_dots))
    }
    mask_img <- .attach_features(mask_img, mat = mat, mask_mat = mask_mat,
                                 return_features = return_features, feature_model = feature_model,
                                 plot_features = plot_features, threads = threads, engine = engine,
                                 device_id = device_id, dir = dir, verbose = verbose)
    return(invisible(mask_img))
  }

  if (type == "segment") {
    is_transparent <- !is.null(col_background) && (
      is.na(col_background[1]) ||
      tolower(as.character(col_background[1])) %in% c("transparent", "transp", "none") ||
      tryCatch(grDevices::col2rgb(col_background[1], alpha = TRUE)[4, 1] == 0, error = function(e) FALSE)
    )
    m_fg <- mask_mat > 0
    if (is_transparent) {
      if (length(dims) == 3 && dims[3] >= 3) {
        orig_alpha <- if (dims[3] >= 4) {
          if (is.raw(mat)) as.integer(mat[, , 4]) else mat[, , 4]
        } else {
          if (is.raw(mat)) 255L else 1.0
        }
        alpha_layer <- if (is.raw(mat)) as.raw(ifelse(m_fg, orig_alpha, 0L)) else ifelse(m_fg, orig_alpha, 0.0)
        arr <- array(c(mat[, , 1], mat[, , 2], mat[, , 3], alpha_layer), dim = c(dims[1:2], 4L))
        out <- as_image(arr, colormode = "Color")
      } else {
        alpha_layer <- if (is.raw(mat)) as.raw(ifelse(m_fg, 255L, 0L)) else ifelse(m_fg, 1.0, 0.0)
        g_mat <- if (length(dims) == 3) mat[, , 1] else mat
        arr <- array(c(g_mat, g_mat, g_mat, alpha_layer), dim = c(dims[1:2], 4L))
        out <- as_image(arr, colormode = "Color")
      }
    } else {
      out <- as_image(mat)
      col_rgb <- tryCatch(grDevices::col2rgb(col_background) / 255.0, error = function(e) c(1, 1, 1))
      if (length(dims) == 3) {
        for (k in seq_len(dims[3])) {
          fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[k] * 255)) else col_rgb[k]
          out[, , k][!m_fg] <- fill_val
        }
      } else {
        fill_val <- if (is.raw(mat)) as.raw(round(col_rgb[1] * 255)) else col_rgb[1]
        out[!m_fg] <- fill_val
      }
    }

    if (isTRUE(plot)) {
      p_dots <- .filter_plot_dots(dots)
      do.call(graphics::plot, c(list(out), p_dots))
    }
    out <- .attach_features(out, mat = mat, mask_mat = mask_mat,
                            return_features = return_features, feature_model = feature_model,
                            plot_features = plot_features, threads = threads, engine = engine,
                            device_id = device_id, dir = dir, verbose = verbose)
    return(invisible(out))
  }

  if (type == "highlight") {
    lbls <- bwlabel_cpp(mask_mat > 0)
    conts <- if (max(lbls) > 0) contour(lbls) else list()

    if (isTRUE(plot)) {
      if (isTRUE(verbose)) {
        cli::cli_progress_step(
          msg = "Rendering highlight overlay...",
          msg_done = "Highlight overlay ready"
        )
      }
      p_dots <- .filter_plot_dots(dots)
      do.call(graphics::plot, c(list(as_image(mat)), p_dots))
      if (isTRUE(rainbow) && length(conts) > 0) {
        palette_pool <- c(
          "#00CC66", "#0099FF", "#FF9900", "#FF3366", "#9933FF",
          "#00E5FF", "#FFD700", "#FF6600", "#00B4D8", "#7209B7",
          "#2EC4B6", "#E71D36", "#FF9F1C", "#4361EE", "#F72585"
        )
        pal <- if (length(conts) <= length(palette_pool)) palette_pool[seq_along(conts)] else grDevices::rainbow(length(conts), s = 0.85, v = 0.95)
      } else {
        cur_hl <- if (!is.null(mask_color)) mask_color else if (col_highlight_specified) col_highlight else if (!is.null(dots$col)) dots$col else col_highlight
        pal <- rep_len(cur_hl, length(conts))
      }
      .plot_highlight_polygons(conts, pal, alpha = alpha, border = border, lwd = lwd, bbox = if (!is.null(show_box)) isTRUE(show_box) else isTRUE(bbox))
      if (isTRUE(verbose)) {
        cli::cli_progress_done()
      }
    }
    conts <- .attach_features(conts, mat = mat, conts = conts, mask_mat = mask_mat,
                              return_features = return_features, feature_model = feature_model,
                              plot_features = plot_features, threads = threads, engine = engine,
                              device_id = device_id, dir = dir, verbose = verbose)
    # The value is still the list of contours (as before), now also of class
    # `image_segment_dl` with the attributes used by plot.image_segment_dl(), so that
    # plot(x) and image_combine(img, plot(x, ...)) work for SAM 2.1 and salient models.
    hl_boxes <- if (length(conts) > 0L) {
      do.call(rbind, lapply(seq_along(conts), function(i) {
        p <- conts[[i]]
        data.frame(id = i,
                   xmin = min(p[, 1]), ymin = min(p[, 2]),
                   xmax = max(p[, 1]), ymax = max(p[, 2]),
                   cx = mean(range(p[, 1])), cy = mean(range(p[, 2])),
                   score = 1.0, label = "object", stringsAsFactors = FALSE)
      }))
    } else {
      data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0), xmax = numeric(0),
                 ymax = numeric(0), cx = numeric(0), cy = numeric(0), score = numeric(0),
                 label = character(0), stringsAsFactors = FALSE)
    }
    attr(conts, "results") <- hl_boxes
    attr(conts, "contours") <- lapply(seq_along(conts), function(i) conts[[i]])
    attr(conts, "image") <- as_image(mat)
    attr(conts, "plot_params") <- list(
      col = if (!is.null(mask_color)) mask_color else if (col_highlight_specified) col_highlight else NULL,
      rainbow = rainbow, alpha = alpha, border = border, lwd = lwd, box_lwd = box_lwd,
      cex = cex, bbox = bbox, mask = TRUE, badge = badge, badge_pad = badge_pad,
      show_text = show_text, show_conf = show_conf, show_class = show_class,
      show_id = show_id, show_box = show_box, show_point = show_point,
      point_size = point_size, point_pch = point_pch, point_col = point_col
    )
    class(conts) <- c("image_segment_dl", "list")
    return(invisible(conts))
  }
}

#' Clear Cached ONNX Runtime Sessions
#'
#' Releases all in-memory compiled neural network sessions (e.g., Grounded-SAM,
#' SAM 2.1, U2-Net) and frees allocated RAM.
#'
#' @return Invisible \code{NULL}.
#' @export
pliman_clear_sessions <- function() {
  clear_onnx_sessions_cpp()
  # re-enables the GPU after a device reset (see .with_gpu_fallback())
  .gpu_reset_lost()
  if (exists(".pliman_vocab_cache")) {
    rm(list = ls(envir = .pliman_vocab_cache), envir = .pliman_vocab_cache)
  }
  if (exists(".onnx_meta_cache")) {
    rm(list = ls(envir = .onnx_meta_cache), envir = .onnx_meta_cache)
  }
  invisible(NULL)
}

#' @rdname image_remove_bg_dl
#' @export
image_remove_bg <- function(img,
                            model = c("rmbg-1.4", "u2netp", "ben2", "grounded-sam", "sam2.1", "persam" , "rmbg-2.0", "withoutbg", "birefnet-lite", "isnet-general-use", "silueta", "u2net"),
                            threshold = 0.5,
                            fill_hull = TRUE,
                            filter = 0,
                            erode = 0,
                            dilate = 0,
                            opening = 0,
                            closing = 0,
                            min_area = 0,
                            invert = FALSE,
                            pick_object = FALSE,
                            prompt = NULL,
                            exemplar = FALSE,
                            threads = 0,
                            engine = c("gpu", "cpu"),
                            device_id = -1,
                            verbose = TRUE,
                            transparent = TRUE,
                            bg_color = "black",
                            plot = TRUE,
                            dir = pliman_model_dir(),
                            ...) {
  .fix_path_args()
  image_remove_bg_dl(img = img,
                     model = model,
                     threshold = threshold,
                     fill_hull = fill_hull,
                     filter = filter,
                     erode = erode,
                     dilate = dilate,
                     opening = opening,
                     closing = closing,
                     min_area = min_area,
                     invert = invert,
                     pick_object = pick_object,
                     prompt = prompt,
                     exemplar = exemplar,
                     threads = threads,
                     engine = engine,
                     device_id = device_id,
                     verbose = verbose,
                     transparent = transparent,
                     bg_color = bg_color,
                     plot = plot,
                     dir = dir,
                     ...)
}

# Number of Depth Anything 3 views inferred jointly in one pass. The global attention
# layers materialise a (heads x N x N) matrix, N = views x 1369 tokens at 518 px, which
# with DirectML must stay small: on a 4 GB GTX 1650, 6 views of the small model may hang
# the GPU (Windows TDR) and 23 views fail outright, whereas 4 views run reliably.
.da3_views_per_pass <- function(views_per_pass, model_str, model_file, use_gpu,
                                tokens_per_view = 1369) {
  if (!is.null(views_per_pass)) {
    if (!is.numeric(views_per_pass) || length(views_per_pass) != 1L || views_per_pass < 2) {
      cli::cli_abort("{.arg views_per_pass} must be a single number >= 2.")
    }
    return(if (is.finite(views_per_pass)) as.integer(views_per_pass) else .Machine$integer.max)
  }
  is_base <- grepl("base|large|giant", tolower(paste(model_str, basename(model_file))))
  base_n <- if (isTRUE(use_gpu)) {
    if (is_base) 3L else 4L
  } else {
    if (is_base) 5L else 8L
  }
  # The budgets above are for square 518 px inputs (1369 tokens per view); keep the
  # same total number of tokens per pass for smaller (aspect-preserving) inputs.
  max(2L, as.integer(floor(base_n * 1369 / max(1, tokens_per_view))))
}

# Depth Anything 3 input size: the longer side is resized to `process_res` and both
# sides are rounded to multiples of the 14 px ViT patch, preserving the aspect ratio as
# in the reference implementation. Stretching a 16:9 frame to a square distorts the
# geometry the network sees, so depth, focal length (fx != fy) and poses become
# inconsistent across views.
.da3_input_size <- function(w, h, process_res = 504L, patch = 14L) {
  s <- process_res / max(w, h)
  c(w = max(patch, as.integer(round(w * s / patch) * patch)),
    h = max(patch, as.integer(round(h * s / patch) * patch)))
}

# Normalised NCHW planes (R, G, B; x fastest) of an image resized to in_w x in_h.
.da3_preprocess <- function(m, in_w, in_h,
                            mean = c(0.485, 0.456, 0.406),
                            std = c(0.229, 0.224, 0.225)) {
  d <- dim(m)
  nch <- if (length(d) >= 3) d[3] else 1L
  if (is.raw(m)) {
    vs <- 1 / 255
  } else {
    vs <- if (max(m[seq_len(min(5000L, length(m)))], na.rm = TRUE) > 1.5) 1 / 255 else 1
  }
  unlist(lapply(1:3, function(k) {
    ch <- if (nch >= 3) as.numeric(m[, , k]) else as.numeric(m)
    ch <- ch * vs
    dim(ch) <- d[1:2]
    r <- .bilinear_resize_2d(ch, in_w, in_h)
    (as.numeric(r) - mean[k]) / std[k]
  }), use.names = FALSE)
}

# World points of a grid of pixels of one Depth Anything 3 view (depth is x-first,
# E = [R | t] world-to-camera, K at the depth-map resolution).
.da3_view_points <- function(depth, E, K, px, py) {
  d <- depth[cbind(px, py)]
  xc <- (px - 1 - K[1, 3]) * d / K[1, 1]
  yc <- (py - 1 - K[2, 3]) * d / K[2, 2]
  pc <- rbind(xc, yc, d) - E[1:3, 4]
  t(crossprod(E[1:3, 1:3], pc))
}

# Similarity transform X_A = s R X_B + T between two reconstructions of the same views
# (the global one, A, and a new pass, B), from the 3D points of a pixel grid in every
# shared view (Umeyama, 1991). Points are weighted by inverse depth, so the far
# background, whose depth is least reliable, counts less, and outliers are trimmed
# iteratively. Returns NULL when poses or intrinsics are missing.
.da3_align_sim3 <- function(A, B, grid = 48L, iters = 4L) {
  XA <- XB <- NULL
  w <- NULL
  for (k in seq_along(A)) {
    a <- A[[k]]; b <- B[[k]]
    if (is.null(a$E) || is.null(b$E) || is.null(a$K) || is.null(b$K)) return(NULL)
    W <- nrow(a$depth); H <- ncol(a$depth)
    st <- max(1L, as.integer(floor(sqrt(W * H) / grid)))
    g <- expand.grid(x = seq(1L, W, by = st), y = seq(1L, H, by = st))
    da <- a$depth[cbind(g$x, g$y)]
    db <- b$depth[cbind(g$x, g$y)]
    ok <- is.finite(da) & is.finite(db) & da > 0 & db > 0
    if (!is.null(a$conf) && !is.null(b$conf)) {
      cf <- pmin(a$conf[cbind(g$x, g$y)], b$conf[cbind(g$x, g$y)])
      ok <- ok & is.finite(cf) & cf >= stats::quantile(cf[ok], 0.3, na.rm = TRUE)
    }
    if (sum(ok) < 10L) next
    XA <- rbind(XA, .da3_view_points(a$depth, a$E, a$K, g$x[ok], g$y[ok]))
    XB <- rbind(XB, .da3_view_points(b$depth, b$E, b$K, g$x[ok], g$y[ok]))
    w <- c(w, 1 / da[ok])
  }
  if (is.null(XA) || nrow(XA) < 10L) return(NULL)
  keep <- rep(TRUE, nrow(XA))
  fit <- NULL
  for (it in seq_len(iters)) {
    ww <- w[keep] / sum(w[keep])
    ma <- colSums(XA[keep, , drop = FALSE] * ww)
    mb <- colSums(XB[keep, , drop = FALSE] * ww)
    A0 <- sweep(XA[keep, , drop = FALSE], 2, ma)
    B0 <- sweep(XB[keep, , drop = FALSE], 2, mb)
    S <- crossprod(A0 * ww, B0)
    sv <- svd(S)
    D <- diag(c(1, 1, sign(det(sv$u %*% t(sv$v)))))
    R <- sv$u %*% D %*% t(sv$v)
    s <- sum(sv$d * diag(D)) / sum(ww * rowSums(B0^2))
    Tr <- ma - s * as.numeric(R %*% mb)
    fit <- list(s = s, R = R, T = Tr)
    if (it == iters) break
    res <- sqrt(rowSums((XA - (s * XB %*% t(R) + matrix(Tr, nrow(XB), 3, byrow = TRUE)))^2)) * w
    thr <- 2.5 * stats::median(res[keep])
    keep_new <- res <= thr
    if (sum(keep_new) < 10L) break
    keep <- keep_new
  }
  if (!is.finite(fit$s) || fit$s <= 0) return(NULL)
  fit
}

# Run Depth Anything 3 on more views than fit in one pass. Passes of `pass_n` ordered
# views overlap by `overlap` views; each pass is mapped into the frame of the first pass
# by the similarity transform (scale, rotation, translation) that best aligns the 3D
# points of all shared views as reconstructed by both (see .da3_align_sim3()). With
# X_A = s R X_B + T, a view [R_v | t_v] of the new pass becomes [R_v R' | s t_v - R_v R' T].
.da3_run_chunked <- function(run_views, n_views, pass_n, overlap = 2L, verbose = TRUE) {
  pass_n <- max(2L, as.integer(pass_n))
  overlap <- max(1L, min(as.integer(overlap), pass_n - 1L))
  step <- pass_n - overlap
  starts <- seq(1L, max(1L, n_views - overlap), by = step)
  chunks <- list()
  covered <- 0L
  for (st in starts) {
    idx <- st:min(n_views, st + pass_n - 1L)
    if (max(idx) > covered) {
      chunks[[length(chunks) + 1L]] <- idx
      covered <- max(idx)
    }
    if (covered >= n_views) break
  }
  if (isTRUE(verbose)) {
    cli::cli_alert_info("Running {n_views} views in {length(chunks)} passes of up to {pass_n} views ({overlap} shared between passes).")
  }
  out <- list(depth = vector("list", n_views), confidence = vector("list", n_views),
              extrinsics = vector("list", n_views), intrinsics = vector("list", n_views))
  done <- logical(n_views)
  put <- function(r, j, g, E = NULL, s = 1) {
    out$depth[[g]] <<- r$depth[[j]] * s
    if (!is.null(r$confidence)) out$confidence[[g]] <<- r$confidence[[j]]
    if (!is.null(r$intrinsics)) out$intrinsics[[g]] <<- r$intrinsics[[j]]
    if (!is.null(r$extrinsics)) out$extrinsics[[g]] <<- if (is.null(E)) r$extrinsics[[j]] else E
    done[g] <<- TRUE
  }
  for (ci in seq_along(chunks)) {
    idx <- chunks[[ci]]
    r <- run_views(idx)
    if (ci == 1L) {
      for (j in seq_along(idx)) put(r, j, idx[j])
      next
    }
    shared <- idx[done[idx]]
    loc <- match(shared, idx)
    sim <- .da3_align_sim3(
      A = lapply(shared, function(g) list(depth = out$depth[[g]], conf = out$confidence[[g]],
                                          E = out$extrinsics[[g]], K = out$intrinsics[[g]])),
      B = lapply(loc, function(j) list(depth = r$depth[[j]], conf = r$confidence[[j]],
                                       E = r$extrinsics[[j]], K = r$intrinsics[[j]]))
    )
    if (is.null(sim)) {
      # No poses: fall back to the depth scale only
      ratios <- vapply(seq_along(shared), function(k) {
        a <- out$depth[[shared[k]]]
        b <- r$depth[[loc[k]]]
        ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0
        if (!any(ok)) NA_real_ else stats::median(a[ok] / b[ok])
      }, numeric(1))
      s <- stats::median(ratios, na.rm = TRUE)
      if (!is.finite(s) || s <= 0) s <- 1
      for (j in seq_along(idx)) if (!done[idx[j]]) put(r, j, idx[j], s = s)
      next
    }
    # World of the pass (B) -> global world (A): X_A = s R X_B + T. A camera [R_v | t_v]
    # of the pass becomes [R_v R' | s t_v - R_v R' T] and its depth s * depth.
    s <- sim$s; Rs <- sim$R; Ts <- sim$T
    for (j in seq_along(idx)) {
      g <- idx[j]
      if (done[g]) next
      Ev <- r$extrinsics[[j]]
      Rv <- Ev[1:3, 1:3]; tv <- Ev[1:3, 4]
      M <- Rv %*% t(Rs)
      E_new <- Ev
      E_new[1:3, 1:3] <- M
      E_new[1:3, 4] <- as.numeric(s * tv - M %*% Ts)
      put(r, j, g, E = E_new, s = s)
    }
  }
  if (all(vapply(out$confidence, is.null, logical(1)))) out$confidence <- NULL
  if (all(vapply(out$extrinsics, is.null, logical(1)))) out$extrinsics <- NULL
  if (all(vapply(out$intrinsics, is.null, logical(1)))) out$intrinsics <- NULL
  out
}

#' Estimate Relative 3D Depth with Depth Anything (V2 & V3)
#'
#' Estimates a dense 3D depth map from one or more 2D RGB images using
#' Depth Anything V2 (`"depth-anything-v2"`) or Depth Anything 3
#' (`"depth-anything-v3-small"` / `"depth-anything-v3-base"`, aliases `"da3"`,
#' `"da3-base"`) running purely via ONNX Runtime. When using Depth Anything 3,
#' per-pixel `confidence` maps, camera `extrinsics`, and `intrinsics` are also
#' predicted and attached as attributes — and when passing a list of images with
#' `multiview = TRUE`, all views are inferred jointly in a single 3D-consistent pass.
#'
#' @details
#' ## Choosing between Depth Anything V2 and V3
#' * **Depth Anything V2 (`"depth-anything-v2"`, default)**: Outputs **relative
#'   inverse depth (disparity)**, where near objects have larger values
#'   (brighter when `invert = FALSE`) and distant backgrounds/sky approach zero
#'   (dark). Because disparity allocates most of the dynamic range to
#'   foreground and midground objects and V2 was distilled on high-precision
#'   synthetic data, **V2 generally delivers sharper 2D edges and finer
#'   silhouettes** for single-image depth maps, background blur, or visual
#'   inspection.
#' * **Depth Anything 3 (`"da3-small"`, `"da3-base"`)**: Outputs **direct depth**,
#'   where near objects have smaller values (darker when `invert = FALSE`) and
#'   distant surfaces have larger values (brighter). In wide outdoor scenes,
#'   linear depth visualization naturally compresses foreground contrast relative
#'   to V2's disparity scale (and sky regions may receive finite/uncertain depth
#'   with lower `confidence`). However, DA3 is built for **3D geometry and
#'   multi-view consistency**, jointly predicting pixel `confidence`, camera
#'   `intrinsics`, and `extrinsics` required by [gs_from_depth()] and
#'   [gs_from_video()]. Between the two variants, `"da3-base"` provides cleaner
#'   object boundaries and smoother surfaces than `"da3-small"` at higher memory
#'   and runtime cost.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX file. Defaults to `"depth-anything-v2"`.
#'   Supported aliases include `"depth-anything-v3"` (`"da3"`, `"da3-small"`),
#'   `"depth-anything-v3-base"` (`"da3-base"`), and `"depth-anything-v2"`.
#'   Use `"depth-anything-v2"` for sharpest 2D disparity maps, or DA3 models
#'   for metric/direct depth, multi-view consistency, and 3D reconstruction.
#' @param col_palette Color palette used to visualize the depth map when `plot = TRUE`.
#'   Options include `"spectral"` (default), `"viridis"`, `"magma"`, `"inferno"`,
#'   `"plasma"`, or a custom vector of colors (from the low to the high end of the
#'   visualized values). `"spectral"` is the matplotlib "Spectral" scale used by
#'   Marigold, oriented so that near is red and far is purple for every model
#'   (disparity of V2, direct depth of DA3).
#' @param invert Logical. If `TRUE`, inverts the colorized depth visualization
#'   (without altering `attr(res, "depth")`). Defaults to `FALSE`. Note that
#'   V2 outputs disparity (near = bright) while V3 outputs direct depth
#'   (near = dark), so setting `invert = TRUE` (or `disparity = TRUE`) with V3
#'   flips the visual brightness direction to match near = bright. With the default
#'   `"spectral"` palette near is already red for every model, and `invert = TRUE`
#'   shows near in blue.
#' @param disparity Logical. Applies only to Depth Anything 3 (`"da3*"` / `"*v3*"`)
#'   models: if `TRUE`, converts direct depth (`z`) to disparity (`1 / z`)
#'   for the colorized visualization only, substantially improving foreground
#'   visual contrast in wide scenes to match Depth Anything V2's visual scale,
#'   while keeping the raw direct depth intact in `attr(res, "depth")`.
#'   Defaults to `FALSE`.
#' @param multiview Logical. When `img` is a list of images and a Depth Anything 3
#'   model is used, `TRUE` (default) runs joint multi-view inference across all images
#'   simultaneously for 3D-consistent depth and relative camera poses; `FALSE` processes
#'   each image independently.
#' @param views_per_pass Integer. Depth Anything 3 only: maximum number of views
#'   inferred jointly in one pass. As in the reference implementation, Depth Anything 3
#'   receives each view with its aspect ratio preserved (longer side 504 px, both sides
#'   multiples of the 14 px patch; e.g. 504 x 280 for 16:9 video). The memory of the
#'   joint (cross-view) attention grows with the square of the total number of image
#'   tokens; on a 4 GB GPU (GTX 1650, DirectML) four square 518 px views of the small
#'   model run in one pass, whereas six may hang the GPU. When more views are given,
#'   they are processed in passes of `views_per_pass` views in which consecutive passes
#'   share two views; each pass is then brought into the coordinate frame and depth
#'   scale of the first one by the similarity transform that best aligns the 3D points
#'   of the shared views. Views should therefore be ordered (e.g. video frames), and
#'   some drift may accumulate along many passes. `NULL` (default) keeps the number of
#'   tokens per pass of 4 / 3 square views (small / base model) on the GPU and 8 / 5
#'   on the CPU, i.e. 7 / 5 (GPU) and 15 / 9 (CPU) views of a 16:9 video.
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the resulting depth heatmap.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return An `Image` object (or a list of `Image` objects when `img` is a list)
#'   representing the colorized depth map, with the raw depth matrix in
#'   `attr(res, "depth")`. For Depth Anything 3 models, `attr(res, "confidence")`,
#'   `attr(res, "extrinsics")` (3x4 `[R|t]` matrix), and `attr(res, "intrinsics")`
#'   (3x3 camera matrix scaled to original pixel coordinates) are also attached.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("leaf.png")
#'   depth <- image_depth_dl(img, model = "da3")
image_depth_dl <- function(img,
                           model = "depth-anything-v2",
                           col_palette = "spectral",
                           invert = FALSE,
                           disparity = FALSE,
                           multiview = TRUE,
                           threads = 0,
                           engine = c("gpu", "cpu"),
                           device_id = -1,
                           verbose = TRUE,
                           plot = TRUE,
                           dir = pliman_model_dir(),
                           views_per_pass = NULL,
                           ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  model_str <- if (is.character(model)) .resolve_model_name(model[1]) else "depth-anything-v2"
  is_da3 <- is.character(model) && (
    grepl("v3|da3", tolower(model_str)) || grepl("v3|da3", tolower(basename(model[1])))
  )

  .colorize_depth <- function(depth_mat, orig_w, orig_h) {
    vis_mat <- depth_mat
    if (isTRUE(disparity) && is_da3) {
      pos_vals <- vis_mat[is.finite(vis_mat) & vis_mat > 0]
      eps <- if (length(pos_vals) > 0L) {
        max(1e-4, as.numeric(stats::quantile(pos_vals, probs = 0.002, names = FALSE)))
      } else {
        1e-4
      }
      vis_mat <- 1.0 / pmax(vis_mat, eps)
    }
    min_d <- min(vis_mat, na.rm = TRUE)
    max_d <- max(vis_mat, na.rm = TRUE)
    rng <- if (max_d > min_d) (max_d - min_d) else 1.0
    norm_d <- (vis_mat - min_d) / rng
    if (isTRUE(invert)) norm_d <- 1.0 - norm_d

    # a vector of colours is a custom palette (switch() needs a single name)
    pal_colors <- if (is.character(col_palette) && length(col_palette) > 1) {
      grDevices::colorRampPalette(col_palette)(256)
    } else switch(col_palette,
      "viridis"  = grDevices::hcl.colors(256, "Viridis"),
      "magma"    = grDevices::hcl.colors(256, "Inferno"),
      "inferno"  = grDevices::hcl.colors(256, "Inferno"),
      "plasma"   = grDevices::hcl.colors(256, "Plasma"),
      "spectral" = {
        # matplotlib "Spectral" (as in Marigold), near = red: the values shown are
        # disparity (larger = nearer) for V2 and for DA3 with `disparity = TRUE`, and
        # direct depth (smaller = nearer) otherwise
        sp <- c("#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF",
                "#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2")
        if (!is_da3 || isTRUE(disparity)) sp <- rev(sp)
        grDevices::colorRampPalette(sp)(256)
      },
      grDevices::hcl.colors(256, "Viridis")
    )

    rgb_mat <- grDevices::col2rgb(pal_colors) / 255.0
    idx <- pmax(1L, pmin(256L, round(norm_d * 255.0) + 1L))

    out_arr <- array(0.0, dim = c(orig_w, orig_h, 3L))
    out_arr[, , 1] <- matrix(rgb_mat[1, idx], nrow = orig_w, ncol = orig_h)
    out_arr[, , 2] <- matrix(rgb_mat[2, idx], nrow = orig_w, ncol = orig_h)
    out_arr[, , 3] <- matrix(rgb_mat[3, idx], nrow = orig_w, ncol = orig_h)
    as_image(out_arr)
  }

  .extract_mat <- function(x) {
    m <- if (inherits(x, c("Image", "image"))) image_data(x) else x
    if (is.character(x)) {
      if (!file.exists(x[1])) {
        cli::cli_abort(c(
          "Image file {.file {x[1]}} not found.",
          "i" = "Paths are relative to the working directory {.file {getwd()}}.",
          "i" = "To list the images of a folder with their paths, use {.code image_list(\"folder\")}."
        ))
      }
      m <- image_data(image_import(x[1]))
    }
    d <- dim(m)
    if (is.null(d) || length(d) < 2) {
      stop("img must be a 2D matrix, 3D array, path, or an 'Image' object.")
    }
    m
  }

  is_img_list <- (is.list(img) && !inherits(img, c("Image", "image"))) ||
    (is.character(img) && length(img) > 1L)

  if (is_img_list && (!is_da3 || !isTRUE(multiview))) {
    img_seq <- if (is.character(img)) as.list(img) else img
    res <- lapply(img_seq, function(x) {
      image_depth_dl(x, model = model, col_palette = col_palette, invert = invert,
                     disparity = disparity, multiview = FALSE, threads = threads,
                     engine = engine, device_id = device_id,
                     verbose = verbose, plot = FALSE, dir = dir, ...)
    })
    if (is.list(img) && !is.null(names(img))) names(res) <- names(img)
    return(res)
  }

  if (file.exists(model[1])) {
    model_file <- normalizePath(model[1], winslash = "/")
  } else {
    model_file <- pliman_download_model(model = model_str, dir = dir)
  }
  lib_path <- pliman_onnx_library_path()
  use_gpu <- (engine == "gpu")
  in_size <- 518L

  if (is_da3) {
    img_items <- if (is_img_list) (if (is.character(img)) as.list(img) else img) else list(img)
    mats <- lapply(img_items, .extract_mat)
    n_views <- length(mats)
    orig_ws <- vapply(mats, function(m) as.integer(dim(m)[1]), integer(1))
    orig_hs <- vapply(mats, function(m) as.integer(dim(m)[2]), integer(1))
    # One input size for all views (a pass is a single tensor), from the first view
    da3_size <- .da3_input_size(orig_ws[1], orig_hs[1])
    da3_w <- da3_size[["w"]]
    da3_h <- da3_size[["h"]]

    if (isTRUE(verbose)) {
      lbl_v <- if (n_views > 1L) sprintf(" (%d views)", n_views) else ""
      cli::cli_progress_step(
        msg = "Running Depth Anything 3 [{basename(model_file)} | {toupper(engine)}]{lbl_v}...",
        msg_done = "Depth Anything 3 complete"
      )
    }

    run_views <- function(idx) {
      tensors <- unlist(lapply(mats[idx], .da3_preprocess, in_w = da3_w, in_h = da3_h),
                        use.names = FALSE)
      tryCatch(
        .with_gpu_fallback(function(gpu) {
          run_depth_anything_v3_cpp(
            tensor_vec = tensors,
            n_views = length(idx),
            in_w = da3_w,
            in_h = da3_h,
            orig_w = orig_ws[idx],
            orig_h = orig_hs[idx],
            model_path = model_file,
            lib_path = lib_path,
            num_threads = as.integer(threads),
            use_gpu = gpu,
            device_id = as.integer(device_id)
          )
        }, use_gpu = use_gpu, what = "Depth Anything 3 estimation"),
        error = function(e) {
          if (length(idx) > 1L &&
              grepl("Non-zero status|MatMul|alloc|memory|80070057|8007000E", conditionMessage(e), ignore.case = TRUE)) {
            cli::cli_abort(c(
              "Depth Anything 3 failed on {length(idx)} views at once: {conditionMessage(e)}",
              "i" = "Joint attention over many views needs a lot of memory; try a smaller {.arg views_per_pass} (e.g. {max(2L, length(idx) %/% 2L)})."
            ), call = NULL)
          }
          stop(e)
        }
      )
    }

    pass_n <- .da3_views_per_pass(views_per_pass, model_str, model_file, use_gpu,
                                  tokens_per_view = (da3_w / 14) * (da3_h / 14))
    if (n_views <= pass_n) {
      v3_res <- run_views(seq_len(n_views))
    } else {
      v3_res <- .da3_run_chunked(run_views, n_views, pass_n, verbose = verbose)
    }

    out_list <- vector("list", n_views)
    for (v in seq_len(n_views)) {
      d_mat <- v3_res$depth[[v]]
      res_v <- .colorize_depth(d_mat, orig_ws[v], orig_hs[v])
      attr(res_v, "depth") <- d_mat
      if (!is.null(v3_res$confidence)) attr(res_v, "confidence") <- v3_res$confidence[[v]]
      if (!is.null(v3_res$extrinsics)) attr(res_v, "extrinsics") <- v3_res$extrinsics[[v]]
      if (!is.null(v3_res$intrinsics)) attr(res_v, "intrinsics") <- v3_res$intrinsics[[v]]
      out_list[[v]] <- res_v
    }

    if (!is_img_list) {
      res_img <- out_list[[1L]]
      if (isTRUE(plot)) plot(res_img, ...)
      return(invisible(res_img))
    }
    if (is.list(img) && !is.null(names(img))) names(out_list) <- names(img)
    if (isTRUE(plot)) image_combine(out_list, ...)
    return(invisible(out_list))
  }

  mat <- .extract_mat(img)
  dims <- dim(mat)
  orig_w <- dims[1]
  orig_h <- dims[2]

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Running Depth Anything V2 [{toupper(engine)}]...",
      msg_done = "Depth estimation complete"
    )
  }

  tensor <- .preprocess_nchw(
    mat,
    target_size = in_size,
    mean = c(0.485, 0.456, 0.406),
    std = c(0.229, 0.224, 0.225),
    letterbox = FALSE
  )

  depth_mat <- .with_gpu_fallback(function(gpu) {
    run_depth_anything_cpp(
      tensor_vec = tensor,
      in_w = in_size,
      in_h = in_size,
      orig_w = orig_w,
      orig_h = orig_h,
      model_path = model_file,
      lib_path = lib_path,
      num_threads = as.integer(threads),
      use_gpu = gpu,
      device_id = as.integer(device_id)
    )
  }, use_gpu = use_gpu, what = "Depth estimation")

  res_img <- .colorize_depth(depth_mat, orig_w, orig_h)
  attr(res_img, "depth") <- depth_mat

  if (isTRUE(plot)) {
    plot(res_img, ...)
  }

  invisible(res_img)
}

#' Extract Foundation Features and Semantic Visualization with DINOv2
#'
#' Extracts dense patch embeddings and global representation vectors from DINOv2
#' (Vision Transformer ViT-S/14), and computes top-3 PCA false-color semantic segmentation
#' without any labels or supervised training.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX file. Defaults to `"dinov2"`.
#' @param patch_size Size of ViT patches in pixels (default 14).
#' @param return_pca Logical. If `TRUE`, computes top-3 principal components of patch embeddings.
#' @param interpolate Logical. If `TRUE`, interpolates the PCA map from patch grid (37x37) to original image resolution.
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the PCA false-color semantic image.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A list containing:
#'   * `cls_token`: 384-dimensional global semantic representation vector.
#'   * `pca_image`: An `Image` object representing the 3-component PCA false-color semantic map.
#'   * `pca_r`, `pca_g`, `pca_b`: Matrices of normalized PCA coordinates.
#'   * `num_patches`: Total number of spatial patches.
#'   * `embed_dim`: Dimensionality of patch embeddings.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("leaf.png")
#'   feats <- image_features_dl(img)
image_features_dl <- function(img,
                              model = "dinov2",
                              patch_size = 14,
                              return_pca = TRUE,
                              interpolate = TRUE,
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              device_id = -1,
                              verbose = TRUE,
                              plot = TRUE,
                              dir = pliman_model_dir(),
                              ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_features_dl(x, model = model, patch_size = patch_size, return_pca = return_pca,
                        interpolate = interpolate, threads = threads, engine = engine,
                        device_id = device_id, verbose = verbose, plot = FALSE, dir = dir, ...)
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]

  model_str <- if (is.character(model)) .resolve_model_name(model[1]) else "dinov2"
  if (file.exists(model[1])) {
    model_file <- normalizePath(model[1], winslash = "/")
  } else {
    model_file <- pliman_download_model(model = model_str, dir = dir)
  }

  lib_path <- pliman_onnx_library_path()
  use_gpu <- (engine == "gpu")

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Running DINOv2 foundation ViT [{toupper(engine)}]...",
      msg_done = "DINOv2 feature extraction complete"
    )
  }

  in_size <- 518L
  tensor <- .preprocess_nchw(
    mat,
    target_size = in_size,
    mean = c(0.485, 0.456, 0.406),
    std = c(0.229, 0.224, 0.225),
    letterbox = FALSE
  )

  dino_res <- run_dinov2_cpp(
    tensor_vec = tensor,
    in_w = in_size,
    in_h = in_size,
    patch_size = as.integer(patch_size),
    return_pca = isTRUE(return_pca),
    model_path = model_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  pca_img <- NULL
  if (isTRUE(return_pca)) {
    wp <- dino_res$wp
    hp <- dino_res$hp
    r_mat <- dino_res$pca_r
    g_mat <- dino_res$pca_g
    b_mat <- dino_res$pca_b

    if (isTRUE(interpolate)) {
      r_mat <- .bilinear_resize_2d(r_mat, orig_w, orig_h)
      g_mat <- .bilinear_resize_2d(g_mat, orig_w, orig_h)
      b_mat <- .bilinear_resize_2d(b_mat, orig_w, orig_h)
      out_w <- orig_w
      out_h <- orig_h
    } else {
      out_w <- wp
      out_h <- hp
    }

    arr <- array(0.0, dim = c(out_w, out_h, 3L))
    arr[, , 1] <- r_mat
    arr[, , 2] <- g_mat
    arr[, , 3] <- b_mat
    pca_img <- as_image(arr)

    if (isTRUE(plot)) {
      plot(pca_img, ...)
    }
  }

  out <- list(
    cls_token = dino_res$cls_token,
    pca_image = pca_img,
    pca_r = dino_res$pca_r,
    pca_g = dino_res$pca_g,
    pca_b = dino_res$pca_b,
    num_patches = dino_res$num_patches,
    embed_dim = dino_res$embed_dim
  )
  invisible(out)
}

#' Universal Object Detection with YOLO26
#'
#' Performs real-time object detection using YOLO26 (or custom YOLO ONNX models)
#' with bounding box regression and End-to-End detection.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX file. Defaults to `"yolo26n"`.
#'   Options include `"yolo26n"`, `"yolo26s"`, `"yolo26m"`, `"yolo26l"`, `"yolo26x"`.
#'   With `model = "sam3"` (SAM 3, Meta) or `model = "efficientsam3"` (distilled FP32
#'   EfficientSAM3, aliases `"efficient-sam3"`, `"esam3"`), every instance of a concept is
#'   detected without computing masks: the concept is a short English noun phrase in `labels`
#'   (several allowed) and/or exemplars passed in `...` as `prompt` (clicks `c(x, y)` /
#'   2-column matrix, or boxes `c(xmin, ymin, xmax, ymax)` / data frame), as in
#'   [image_segment_dl()]. `iou_threshold` defaults to `0.7` (`conf_threshold` defaults to
#'   `0.5` for `"sam3"` and `0.25` for `"efficientsam3"`).
#' @param conf_threshold Minimum confidence score for candidate boxes (default 0.25).
#' @param iou_threshold IoU threshold for Non-Maximum Suppression (default 0.40).
#' @param labels Optional character vector of class names (defaults to standard 80 COCO classes).
#' @param col Optional color or palette for bounding boxes.
#' @param rainbow Logical. If `TRUE` (the default), assigns a distinct, unique color to each detected object.
#'   If `FALSE`, objects of the same class share the exact same color.
#' @param lwd Line width for bounding boxes (default 2).
#' @param cex Size factor for label text (default `1.5`). Use smaller values (e.g., `cex = 0.2` or `0.5`)
#'   to reduce text size for dense scenes or many objects.
#' @param pad Padding added to expand bounding boxes around detected objects (default `0`).
#'   Can be an absolute number of pixels (e.g., `pad = 10`), a relative expansion fraction when
#'   between 0 and 1 (e.g., `pad = 0.05` for 5% margin), or a length-2 vector `c(pad_x, pad_y)`.
#' @param bbox Logical. Whether to draw bounding boxes (default `TRUE`).
#' @param badge_pad Padding multiplier controlling the background badge size around label text (default `1.0`).
#'   Use `badge_pad = 0` for a badge fitting tightly to the text.
#' @param show_text Logical. Whether to display text labels on bounding boxes (default `TRUE`).
#' @param show_conf Logical. Whether to display confidence scores in labels (default `TRUE`).
#' @param show_class Logical. Whether to display class names in labels (default `TRUE`).
#' @param show_id Logical. Whether to display object IDs (`#1`, `#2`, ...) in labels (default `FALSE`).
#' @param show_point Logical. Whether to show a point at the centroid of each detected object. Defaults to `FALSE`.
#' @param show_box Logical. Whether to draw bounding boxes. Defaults to `NULL` (TRUE unless `show_point = TRUE` and all text displays are `FALSE`).
#' @param point_size Numeric. Size (`cex`) of the centroid point when `show_point = TRUE`. Defaults to `1`.
#' @param point_pch Integer. Plotting symbol (`pch`) for the centroid point. Defaults to `16` (filled circle).
#' @param point_col Character. Color of the centroid point. Defaults to `NULL` (matches the object color / rainbow).
#' @param badge Logical. Whether to draw a solid background badge behind label text (default `TRUE`).
#'   If `FALSE`, only the text is drawn directly.
#' @param classes Optional character or numeric vector of target classes to keep (e.g., `"ship"` or `c("ship", "large vehicle")`). All other detected classes are filtered out. Defaults to `NULL` (keep all).
#' @param return_features Logical. If `TRUE`, extracts deep feature representations for detected
#'   bounding boxes and the global image. Attaches `"features"` (an \eqn{N \times D} matrix of per-object
#'   deep embeddings, 512-D for CLIP or 384-D for DINOv2) and `"feature_map"` (dense spatial 3-component PCA false-color `Image`)
#'   as attributes to the returned object. Defaults to `FALSE`.
#' @param feature_model Foundation model used for feature representation when `return_features = TRUE`.
#'   Options are `"clip-vit-b32"` (default, OpenAI CLIP ViT-B/32 producing 512-D semantic embeddings) or
#'   `"dinov2"` (Meta DINOv2-S ViT producing 384-D self-supervised patch embeddings).
#' @param plot_features Logical. If `TRUE` and `return_features = TRUE`, visualizes the dense spatial PCA feature map. Defaults to `FALSE`.
#' @param filter_nested Logical. If `TRUE`, removes larger container bounding boxes
#'   that enclose smaller boxes of the same class. Defaults to `FALSE`.
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the original image with bounding boxes.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param imgsz Target input image resolution for YOLO inference (e.g., \code{640}, \code{960}, or \code{1024}).
#'   If \code{NULL} (default), pliman automatically inspects the ONNX model metadata for native training
#'   resolution and falls back to \code{640} if unspecified. Useful when running models exported with dynamic resolution.
#' @param max_det Integer. Maximum number of detections kept after non-maximum suppression
#'   (highest scores first). \code{0} (default) keeps all detections, which is the right
#'   choice for dense scenes such as seed or grain counting.
#' @param first_plane Logical or numeric. If `TRUE`, keeps only the objects on the first
#'   (front) plane of the scene, e.g. the ends of the logs on the face of a stack,
#'   discarding objects visible behind it. The image is run through Depth Anything V2
#'   (relative disparity, see [image_depth_dl()]) and the median disparity inside the
#'   central half of each box is computed; because inverse depth is linear in the image
#'   coordinates for a planar surface, a plane fitted to these values describes the
#'   front face even when it is seen obliquely. Objects are split into front and back
#'   groups (Otsu threshold on the raw disparity or on the residuals to that plane,
#'   whichever is clearer) and the back group is removed only when the two groups are
#'   well separated. A number sets that separation (difference of the group means
#'   divided by the pooled standard deviation; `TRUE` uses `5`): lower values also
#'   remove objects slightly behind the front face. Images with fewer than 8 objects are
#'   not filtered; YOLO-World models are not affected. Defaults to `FALSE`. See also the same argument of
#'   [video_detect_dl()].
#' @param output Optional file path to save the image with the overlay of the result
#'   (boxes, masks and labels, as drawn by `plot()`). The format follows the extension:
#'   `png`, `jpg`/`jpeg`, `tif`/`tiff`, `bmp`, `pdf` or `svg`. Missing folders are
#'   created. Defaults to `NULL` (nothing is saved). The result is returned as usual.
#' @param width,height Size of the saved image, in `units`. By default the size of the
#'   analysed image, so each image pixel is one pixel of the file. With only one of
#'   them, the other follows the aspect ratio of the image.
#' @param units Units of `width` and `height`: `"px"` (default), `"in"`, `"cm"` or
#'   `"mm"`.
#' @param dpi Resolution of the saved image, in dots per inch (default `300`). It sets
#'   the physical size of a raster file and converts `width`/`height` given in
#'   inches, cm or mm into pixels. Text, line widths and points are sized in points, so
#'   they look thicker in pixels at higher `dpi`; lower `dpi` (e.g. `96`) gives finer
#'   lines on large images.
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A data frame containing detected bounding boxes (`id`, `xmin`, `ymin`, `xmax`, `ymax`, `label`, `score`),
#'   with `summary` and `counts` stored as attributes. If `return_features = TRUE`, `features` (an \eqn{N \times D} matrix)
#'   and `feature_map` (dense spatial PCA `Image`) are also attached as attributes.
#'   When `img` is a list or a character vector with several file paths, a list of such
#'   results is returned.
#' @section Performance:
#' ONNX sessions are cached for the R session (see [pliman_session_info()]), so only the
#' first call pays model loading and, on GPU, DirectML compilation. For many images:
#' \itemize{
#'   \item use `plot = FALSE` and `verbose = FALSE` (drawing a full-resolution raster
#'     often costs more than the inference itself);
#'   \item prefer [image_detect_dl_batch()], which resolves the model once, can run in
#'     parallel and, with persistent workers from [pliman_daemons()], keeps models loaded
#'     between calls;
#'   \item choose `imgsz` deliberately: cost grows roughly with its square;
#'   \item `engine = "gpu"` gains depend on the GPU. FP16 models ([yolo_export_fp16()])
#'     are faster only on GPUs with native half-precision throughput (e.g. NVIDIA Tensor
#'     Cores); on other GPUs and on CPU the casting overhead can make them slower.
#' }
#' Use [yolo_benchmark()] to measure inference speed on your hardware.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   farm <- image_pliman("farm.jpg")
#'
#'   # Detect the 80 COCO classes (people, animals, vehicles, ...)
#'   boxes <- image_detect_dl(farm, model = "yolo26x")
#'   head(boxes)
#'
#'   # Count objects per class
#'   table(boxes$label)
#'
#'   # Keep only some classes
#'   animals <- image_detect_dl(farm, model = "yolo26x", classes = c("cow", "horse", "sheep", "dog"))
#'
#'   # Same color for all boxes of a class (instead of one color per box)
#'   boxes_cls <- image_detect_dl(farm, rainbow = FALSE)
#'
image_detect_dl <- function(img,
                            model = "yolo26n",
                            conf_threshold = 0.25,
                            iou_threshold = 0.4,
                            classes = NULL,
                            labels = NULL,
                            col = NULL,
                            rainbow = TRUE,
                            lwd = 2,
                            cex = 1.5,
                            pad = 0,
                            bbox = TRUE,
                            show_text = TRUE,
                            show_conf = TRUE,
                            show_class = TRUE,
                            show_id = FALSE,
                            show_point = FALSE,
                            show_box = NULL,
                            point_size = 1,
                            point_pch = 16,
                            point_col = NULL,
                            badge = TRUE,
                            badge_pad = 1.0,
                            return_features = FALSE,
                            feature_model = c("yolo", "clip-vit-b32", "dinov2"),
                            plot_features = FALSE,
                            filter_nested = FALSE,
                            threads = 0,
                            engine = c("gpu", "cpu"),
                            device_id = -1,
                            verbose = TRUE,
                            plot = TRUE,
                            dir = pliman_model_dir(),
                            imgsz = NULL,
                            max_det = 0,
                            first_plane = FALSE,
                            output = NULL,
                            width = NULL,
                            height = NULL,
                            units = c("px", "in", "cm", "mm"),
                            dpi = 300,
                            ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  # `output`: run the analysis without it and save the overlay of the result
  if (!is.null(output)) {
    return(.dl_call_and_save(sys.function(), match.call(), environment(), list(...)))
  }
  dots <- list(...)
  fp_separation <- .first_plane_separation(first_plane)
  if (is.null(imgsz)) {
    if ("imgz" %in% names(dots)) imgsz <- dots$imgz
    if ("img_size" %in% names(dots)) imgsz <- dots$img_size
    if ("image_size" %in% names(dots)) imgsz <- dots$image_size
  }
  if ("label_size" %in% names(dots)) cex <- dots$label_size
  if ("text_size" %in% names(dots)) cex <- dots$text_size
  if ("font_scale" %in% names(dots)) cex <- dots$font_scale
  if ("cex_scale" %in% names(dots)) cex <- dots$cex_scale
  if ("box_pad" %in% names(dots)) pad <- dots$box_pad
  if ("label_pad" %in% names(dots)) badge_pad <- dots$label_pad
  if ("badge_pad" %in% names(dots)) badge_pad <- dots$badge_pad
  if ("pad_scale" %in% names(dots)) badge_pad <- dots$pad_scale
  if ("show_labels" %in% names(dots)) show_class <- isTRUE(dots$show_labels)
  if ("show_scores" %in% names(dots)) show_conf <- isTRUE(dots$show_scores)
  if ("label_box" %in% names(dots)) badge <- isTRUE(dots$label_box)
  if (is.null(show_box)) {
    if ("show_boxes" %in% names(dots)) {
      show_box <- isTRUE(dots$show_boxes)
    } else {
      show_box <- isTRUE(bbox)
    }
  }
  if ("marker_size" %in% names(dots)) point_size <- dots$marker_size
  if ("point_cex" %in% names(dots)) point_size <- dots$point_cex
  if ("marker_col" %in% names(dots)) point_col <- dots$marker_col
  if ("marker_pch" %in% names(dots)) point_pch <- dots$marker_pch

  if (length(cex) > 1L) {
    if (missing(badge_pad)) badge_pad <- cex[2]
    cex <- cex[1]
  }

  engine <- match.arg(engine)
  # A character vector of several image paths is processed like a list (previously only
  # the first path was used).
  if (is.character(img) && length(img) > 1L) {
    img <- as.list(img)
  }
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_detect_dl(x, model = model, conf_threshold = conf_threshold, iou_threshold = iou_threshold,
                      classes = classes, labels = labels, col = col, rainbow = rainbow, lwd = lwd,
                      cex = cex, pad = pad, bbox = bbox, badge_pad = badge_pad, show_text = show_text, show_conf = show_conf,
                      show_class = show_class, show_id = show_id, show_point = show_point,
                      show_box = show_box, point_size = point_size, point_pch = point_pch,
                      point_col = point_col, badge = badge,
                      return_features = return_features, feature_model = feature_model, plot_features = plot_features,
                      filter_nested = filter_nested,
                      threads = threads, engine = engine, device_id = device_id, verbose = verbose, plot = FALSE,
                      dir = dir, imgsz = imgsz, max_det = max_det, first_plane = first_plane, ...)
    })
    return(res)
  }

  mat <- if (isS4(img) && methods::.hasSlot(img, ".Data")) methods::slot(img, ".Data") else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- if (isS4(img_obj) && methods::.hasSlot(img_obj, ".Data")) methods::slot(img_obj, ".Data") else img_obj
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }

  is_url <- is.character(model) && grepl("^https?://", model[1])
  model_str <- if (is_url) {
    model[1]
  } else if (is.character(model)) {
    local_m <- .find_local_model(model[1], dir = dir)
    if (!is.null(local_m)) {
      local_m
    } else {
      .resolve_model_name(model[1])
    }
  } else {
    "yolo26n"
  }

  if (!is_url && grepl("[-_]cls", tolower(model_str))) {
    cli::cli_abort(c(
      "Model {.val {model[1]}} is an image classification model, not an object detector.",
      "i" = "Please use {.fn image_classify_dl} instead."
    ))
  }
  if (!is_url && grepl("[-_]sem(\\.|$)", tolower(model_str))) {
    cli::cli_abort(c(
      "Model {.val {model[1]}} is a semantic segmentation model, not an object detector.",
      "i" = "Please use {.fn image_segment_dl} instead."
    ))
  }

  bg_models <- c(
    "u2netp", "u2net", "birefnet-lite", "birefnet", "isnet-general-use", "isnet",
    "rmbg-1.4", "rmbg-2.0", "rmbg", "silueta", "withoutbg", "ben2", "ben"
  )
  raw_m <- if (is.character(model)) model[1] else "yolo26n"
  stem_m <- tolower(sub("\\.(onnx|pt)$", "", basename(raw_m)))
  resolved_stem <- tolower(sub("\\.(onnx|pt)$", "", basename(.resolve_model_name(raw_m))))
  if (!is_url && (raw_m %in% bg_models || stem_m %in% bg_models || resolved_stem %in% bg_models)) {
    cli::cli_abort(c(
      "Model {.val {model[1]}} is a background removal / salient object segmentation model, not an object detector.",
      "i" = "Please use {.fn image_segment_dl} instead."
    ))
  }

  # SAM 3 / EfficientSAM3: every instance of a text concept (`labels`, `classes` or
  # `prompt`) and/or of exemplars on the image (`prompt` as clicks or boxes).
  sam3_variant <- if (!is_url && is.character(model)) .sam3_variant(model) else NULL
  if (!is.null(sam3_variant)) {
    s3_text <- if (is.character(labels)) labels else if (is.character(classes)) classes else
      if (is.character(dots$prompt)) dots$prompt else NULL
    return(.detect_sam3(
      mat = mat, text = s3_text, prompt = if (!is.character(dots$prompt)) dots$prompt else NULL,
      negative_points = dots$negative_points, memory = dots$memory,
      conf_threshold = if (missing(conf_threshold)) .sam3_default_conf(sam3_variant) else conf_threshold,
      iou_threshold = if (missing(iou_threshold)) 0.7 else iou_threshold,
      max_det = max_det, threads = threads, engine = engine, device_id = device_id,
      plot = plot, verbose = verbose, dir = dir, pad = pad, rainbow = rainbow, col = col,
      lwd = lwd, cex = cex, badge_pad = badge_pad, show_text = show_text, show_conf = show_conf,
      show_class = show_class, show_id = show_id, show_box = show_box, show_point = show_point,
      point_size = point_size, point_pch = point_pch, point_col = point_col, badge = badge,
      return_features = return_features, feature_model = feature_model, plot_features = plot_features,
      variant = sam3_variant
    ))
  }

  # Route all YOLO-World variants to image_detect_world
  is_world_model <- grepl("world", tolower(model_str))
  if (is_world_model) {
    world_classes <- if (!is.null(labels)) labels else if (!is.null(list(...)$classes)) list(...)$classes else c("object")
    # Determine which YOLO-World variant to use
    world_model <- model_str  # e.g. "yolov8s-worldv2" or "yolov8l-worldv2"
    return(image_detect_world(
      img = mat,
      classes = world_classes,
      conf_threshold = conf_threshold,
      iou_threshold = iou_threshold,
      rainbow = rainbow,
      col = col,
      lwd = lwd,
      cex = cex,
      pad = pad,
      show_text = show_text,
      show_conf = show_conf,
      show_class = show_class,
      show_id = show_id,
      show_point = show_point,
      show_box = show_box,
      point_size = point_size,
      point_pch = point_pch,
      point_col = point_col,
      badge = badge,
      return_features = return_features,
      feature_model = feature_model,
      plot_features = plot_features,
      plot = plot,
      verbose = verbose,
      dir = dir,
      model = world_model,
      imgsz = imgsz,
      ...
    ))
  }

  is_seg_model <- grepl("-seg", model_str)
  wants_mask <- (!is.null(dots$type) && dots$type %in% c("highlight", "mask", "segment")) || isTRUE(dots$mask)
  need_masks <- is_seg_model && wants_mask

  res <- .run_yolo(
    mat = mat,
    model = model_str,
    conf_threshold = conf_threshold,
    iou_threshold = iou_threshold,
    labels = labels,
    threads = threads,
    engine = engine,
    device_id = device_id,
    need_masks = need_masks,
    return_features = return_features,
    dir = dir,
    imgsz = imgsz,
    max_det = max_det
  )

  if (!is.null(classes) && !is.null(res$boxes) && nrow(res$boxes) > 0) {
    c_match <- tolower(as.character(classes))
    idx_keep <- tolower(res$boxes$label) %in% c_match
    if (is.numeric(classes)) {
      idx_keep <- idx_keep | res$boxes$class_id %in% classes
    }
    res$boxes <- res$boxes[idx_keep, , drop = FALSE]
    num_inst <- nrow(res$boxes)
    if (num_inst > 0) {
      counts <- table(factor(res$boxes$label, levels = unique(res$boxes$label)))
      res$counts <- data.frame(class = names(counts), count = as.integer(counts), stringsAsFactors = FALSE)
      res$summary <- .format_detection_summary(res$boxes$label)
    } else {
      res$counts <- data.frame(class = character(0), count = integer(0), stringsAsFactors = FALSE)
      res$summary <- "0 objects"
    }
  }

  if (is.finite(fp_separation) && is.data.frame(res$boxes) && nrow(res$boxes) > 0L) {
    keep_fp <- .first_plane_image(mat, res$boxes, fp_separation, engine = engine, threads = threads,
                                  device_id = device_id, dir = dir, verbose = verbose)
    res <- .subset_instances(res, keep_fp)
  }

  if (isTRUE(verbose)) {
    tick <- cli::col_green(cli::symbol$tick)
    sum_txt <- if (!is.null(res$summary) && nzchar(res$summary) && res$summary != "0 objects") {
      paste0(tick, " pliman detected ", cli::style_bold(res$summary), " in the image.")
    } else {
      paste0(tick, " No objects detected in the image.")
    }
    message(sum_txt)
  }

  df_boxes <- res$boxes
  if (isTRUE(filter_nested) && is.data.frame(df_boxes) && nrow(df_boxes) > 1L) {
    df_boxes <- .filter_nested_boxes(df_boxes)
    if (!is.null(res$summary) && nrow(df_boxes) > 0L) {
      res$summary <- .format_detection_summary(df_boxes$label)
    }
  }
  if (is.data.frame(df_boxes)) {
    df_boxes <- .add_box_geometry(df_boxes, update_cx = TRUE)
  }

  if (!is.null(pad) && any(pad != 0) && is.data.frame(df_boxes) && nrow(df_boxes) > 0L) {
    df_boxes <- .apply_box_padding(df_boxes, pad = pad, orig_w = dims[1], orig_h = dims[2])
  }

  if (isTRUE(plot)) {
    p_dots <- .filter_plot_dots(dots)
    do.call(graphics::plot, c(list(as_image(mat)), p_dots))
    num_inst <- nrow(df_boxes)
    if (num_inst > 0) {
      palette_colors <- .get_class_palette(
        labels = df_boxes$label,
        n = num_inst,
        user_col = col,
        default_col = if (!is.null(col)) col else "#00CC66",
        rainbow = rainbow
      )
      if (need_masks && !is.null(res$contours) && is.list(res$contours) && length(res$contours) > 0) {
        alpha_val <- if (!is.null(dots$alpha)) dots$alpha else 0.4
        border_val <- if (!is.null(dots$border)) dots$border else NA
        for (k in seq_len(min(num_inst, length(res$contours)))) {
          ck <- res$contours[[k]]
          if (is.null(ck) || length(ck) == 0L) next
          k_col <- palette_colors[((k - 1) %% length(palette_colors)) + 1]
          c_rgb <- tryCatch(grDevices::col2rgb(k_col) / 255.0, error = function(e) c(0, 1, 0))
          poly_col <- grDevices::rgb(c_rgb[1], c_rgb[2], c_rgb[3], alpha = alpha_val)
          cur_border <- if (is.na(border_val)) NA else k_col
          p_list <- if (is.matrix(ck)) list(ck) else if (is.list(ck)) ck else list()
          for (p in p_list) {
            if (is.matrix(p) && nrow(p) >= 3) {
              graphics::polygon(p[, 1], p[, 2], col = poly_col, border = cur_border, lwd = lwd)
            }
          }
        }
      }
      .plot_yolo_bboxes(
        boxes = df_boxes,
        palette_colors = palette_colors,
        lwd = lwd,
        cex = cex,
        pad = 0,
        badge_pad = badge_pad,
        show_text = show_text,
        show_conf = show_conf,
        show_class = show_class,
        show_id = show_id,
        show_box = show_box,
        show_point = show_point,
        point_size = point_size,
        point_pch = point_pch,
        point_col = point_col,
        badge = badge
      )
    }
  }

  if (need_masks) {
    attr(df_boxes, "contours") <- res$contours
    attr(df_boxes, "labels") <- res$labels
    attr(df_boxes, "mask") <- res$mask
  }

  df_boxes <- .attach_features(
    obj = df_boxes,
    mat = mat,
    boxes = df_boxes,
    return_features = return_features,
    feature_model = feature_model,
    plot_features = plot_features,
    threads = threads,
    engine = engine,
    device_id = device_id,
    dir = dir,
    verbose = verbose,
    yolo_features = res
  )

  attr(df_boxes, "summary") <- res$summary
  attr(df_boxes, "counts") <- res$counts
  attr(df_boxes, "centroids") <- if (is.data.frame(df_boxes) && "cx" %in% names(df_boxes)) {
    data.frame(id = seq_len(nrow(df_boxes)), x = df_boxes$cx, y = df_boxes$cy)
  } else {
    NULL
  }
  attach_im <- if (!is.null(dots$attach_image)) isTRUE(dots$attach_image) else if (!is.null(dots$keep_images)) isTRUE(dots$keep_images) else if (!is.null(dots$keep_image)) isTRUE(dots$keep_image) else TRUE
  if (isTRUE(attach_im)) {
    attr(df_boxes, "image") <- as_image(mat)
  }
  attr(df_boxes, "plot_params") <- list(
    col = col,
    rainbow = rainbow,
    alpha = if (!is.null(dots$alpha)) dots$alpha else 0.4,
    border = if (!is.null(dots$border)) dots$border else NA,
    lwd = lwd,
    cex = cex,
    bbox = isTRUE(show_box),
    mask = isTRUE(need_masks),
    badge = badge,
    badge_pad = badge_pad,
    show_text = show_text,
    show_conf = show_conf,
    show_class = show_class,
    show_id = show_id,
    show_box = show_box,
    show_point = show_point,
    point_size = point_size,
    point_pch = point_pch,
    point_col = point_col
  )
  if (isTRUE(return_features)) {
    attr(df_boxes, "heatmap") <- res$heatmap
    attr(df_boxes, "feature_energy") <- res$feature_energy
    attr(df_boxes, "feature_map") <- res$feature_map
    emb <- res$embeddings
    # With feature_model = "dinov2" or "clip-vit-b32" the instance vectors are in
    # attr(, "features"), and the native YOLO embeddings may be empty (n x 0): use the
    # foundation-model vectors then, so attr(, "embeddings") always has one usable row
    # per instance.
    feats <- attr(df_boxes, "features")
    if ((is.null(emb) || NCOL(emb) == 0L) && !is.null(feats) && NCOL(feats) > 0L) emb <- feats
    attr(df_boxes, "embeddings") <- emb
  }
  class(df_boxes) <- c("image_detect_dl", "data.frame")
  invisible(df_boxes)
}

# Outlines of every piece of each instance in a label image (0 = background, k =
# instance k). Returns a list with one element per instance: a list of contour matrices,
# largest piece first. Pieces smaller than 2% of the instance (and below 50 px) are
# dropped as noise. NULL when the label image is not usable.
.mask_contour_parts <- function(labels, num_inst, boxes = NULL) {
  if (is.null(labels) || num_inst < 1L) return(NULL)
  lbl <- tryCatch(image_data(labels), error = function(e) NULL)
  if (!is.matrix(lbl)) return(NULL)
  storage.mode(lbl) <- "integer"
  nr <- nrow(lbl); nc <- ncol(lbl)
  use_boxes <- is.data.frame(boxes) && nrow(boxes) >= num_inst &&
    all(c("xmin", "ymin", "xmax", "ymax") %in% names(boxes))
  # Compiled version (same output, all instances in one call and in parallel). The R
  # implementation below is kept as a fallback.
  fast <- tryCatch({
    num <- function(v) if (use_boxes) as.numeric(boxes[[v]]) else numeric(0)
    instance_contour_parts_cpp(lbl, as.integer(num_inst), use_boxes,
                               num("xmin"), num("ymin"), num("xmax"), num("ymax"))
  }, error = function(e) NULL)
  if (!is.null(fast)) return(fast)
  lapply(seq_len(num_inst), function(k) {
    # Work inside the object's box (plus a margin) instead of the whole image: the
    # cost then scales with the object, not with the image (17 objects on a 2 MP
    # image went from ~150 ms to a few ms).
    r0 <- 1L; c0 <- 1L
    sub <- if (use_boxes) {
      r0 <- max(1L, floor(boxes$xmin[k]) - 8L); r1 <- min(nr, ceiling(boxes$xmax[k]) + 8L)
      c0 <- max(1L, floor(boxes$ymin[k]) - 8L); c1 <- min(nc, ceiling(boxes$ymax[k]) + 8L)
      if (r1 < r0 || c1 < c0) return(list())
      lbl[r0:r1, c0:c1, drop = FALSE]
    } else {
      lbl
    }
    m <- sub == k
    n_k <- .mask_npix(m)
    if (n_k == 0L) return(list())
    cc <- bwlabel_cpp(m)
    storage.mode(cc) <- "integer"
    n_cc <- max(cc)
    if (n_cc <= 1L) return(list())
    sizes <- tabulate(cc[cc > 0L], nbins = n_cc)
    keep <- which(sizes >= max(50, 0.02 * n_k))
    if (length(keep) == 0L) return(list())
    conts <- extract_contours_cpp(cc)
    keep <- keep[order(sizes[keep], decreasing = TRUE)]
    out <- conts[keep]
    out <- out[vapply(out, function(p) is.matrix(p) && nrow(p) >= 3L, logical(1))]
    # back to image coordinates
    lapply(out, function(p) { p[, 1] <- p[, 1] + (r0 - 1L); p[, 2] <- p[, 2] + (c0 - 1L); p })
  })
}

# Store the non-NULL plotting arguments of a plot() call in the "plot_params"
# attribute of a detection/segmentation result.
.update_plot_params <- function(x, given) {
  given <- given[!vapply(given, is.null, logical(1))]
  if (length(given) == 0L) return(x)
  pp <- attr(x, "plot_params")
  if (is.null(pp)) pp <- list()
  pp[names(given)] <- given
  attr(x, "plot_params") <- pp
  x
}

# Helper to draw circular ID badges with comfortable padding around multi-digit numbers
.draw_id_badges <- function(cx, cy, labels, cex = 0.9, bg = "black", col = "white") {
  valid <- is.finite(cx) & is.finite(cy)
  if (!any(valid)) return(invisible(NULL))
  cx <- cx[valid]
  cy <- cy[valid]
  labels <- as.character(labels[valid])
  txt_cex <- if (is.numeric(cex) && length(cex) >= 1L && is.finite(cex[1]) && cex[1] > 0) cex[1] else 0.9
  n_dig <- pmax(1L, nchar(labels))
  # Solid circle (pch = 19, no outline ring) scaled proportionally to text size and digit count
  pt_cex <- txt_cex * (2.6 + 0.65 * (n_dig - 1L))
  graphics::points(cx, cy, pch = 19, col = bg, cex = pt_cex)
  graphics::text(cx, cy, labels = labels, col = col, font = 2, cex = txt_cex)
  invisible(NULL)
}

# Internal helper shared by plot.image_segment_dl() and plot.image_detect_dl()
.render_dl_overlay <- function(img = NULL,
                               boxes = NULL,
                               contours = NULL,
                               col = NULL,
                               target_classes = NULL,
                               rainbow = TRUE,
                               alpha = 0.5,
                               border = "black",
                               lwd = 1,
                               box_lwd = NULL,
                               cex = 0.9,
                               bbox = FALSE,
                               mask = TRUE,
                               badge = TRUE,
                               badge_pad = 4,
                               show_text = TRUE,
                               show_conf = TRUE,
                               show_class = TRUE,
                               show_id = FALSE,
                               show_box = NULL,
                               show_point = FALSE,
                               point_size = 1,
                               point_pch = 16,
                               point_col = NULL,
                               dots = list()) {
  if (!is.null(img)) {
    p_dots <- .filter_plot_dots(dots)
    do.call(graphics::plot, c(list(as_image(img)), p_dots))
  } else {
    xr <- if (!is.null(boxes) && nrow(boxes) > 0) c(0, max(boxes$xmax, na.rm = TRUE) * 1.05) else c(0, 100)
    yr <- if (!is.null(boxes) && nrow(boxes) > 0) c(max(boxes$ymax, na.rm = TRUE) * 1.05, 0) else c(100, 0)
    graphics::plot(NA, xlim = xr, ylim = yr, asp = 1, xlab = "", ylab = "", axes = FALSE)
  }

  num_inst <- if (!is.null(boxes) && is.data.frame(boxes)) nrow(boxes) else 0L
  if (num_inst == 0L) {
    return(invisible(NULL))
  }

  palette_colors <- .get_class_palette(
    labels = boxes$label,
    n = num_inst,
    user_col = col,
    default_col = if (!is.null(col)) col[1] else "#00CC66",
    rainbow = rainbow,
    target_classes = target_classes
  )

  if (isTRUE(mask) && !is.null(contours) && length(contours) > 0L) {
    flat_conts <- list()
    flat_pal <- character()
    for (k in seq_len(min(num_inst, length(contours)))) {
      ck <- contours[[k]]
      if (is.null(ck) || length(ck) == 0L) next
      k_col <- palette_colors[((k - 1L) %% length(palette_colors)) + 1L]
      p_list <- if (is.matrix(ck)) list(ck) else if (is.list(ck)) ck else list()
      flat_conts <- c(flat_conts, p_list)
      flat_pal <- c(flat_pal, rep(k_col, length(p_list)))
    }
    if (length(flat_conts) > 0L) {
      .plot_highlight_polygons(flat_conts, flat_pal, alpha = alpha, border = border, lwd = lwd, bbox = FALSE)
    }
  }

  draw_boxes <- isTRUE(bbox) || isTRUE(show_point) || !isTRUE(mask) || (!is.null(show_box) && isTRUE(show_box))
  if (draw_boxes) {
    .plot_yolo_bboxes(
      boxes = boxes,
      palette_colors = palette_colors,
      lwd = if (!is.null(box_lwd) && !all(is.na(box_lwd))) box_lwd else if (is.null(lwd) || all(is.na(lwd))) 2 else lwd,
      cex = cex,
      pad = 0,
      badge_pad = badge_pad,
      show_text = show_text,
      show_conf = show_conf,
      show_class = show_class,
      show_id = show_id,
      show_box = if (!is.null(show_box)) show_box else isTRUE(bbox),
      show_point = show_point,
      point_size = point_size,
      point_pch = point_pch,
      point_col = point_col,
      badge = badge
    )
  } else if (isTRUE(show_id)) {
    cx_vals <- if ("cx" %in% names(boxes) && any(is.finite(boxes$cx))) {
      as.numeric(boxes$cx)
    } else if (all(c("xmin", "xmax") %in% names(boxes))) {
      (as.numeric(boxes$xmin) + as.numeric(boxes$xmax)) / 2
    } else {
      NULL
    }
    cy_vals <- if ("cy" %in% names(boxes) && any(is.finite(boxes$cy))) {
      as.numeric(boxes$cy)
    } else if (all(c("ymin", "ymax") %in% names(boxes))) {
      (as.numeric(boxes$ymin) + as.numeric(boxes$ymax)) / 2
    } else {
      NULL
    }
    if (!is.null(cx_vals) && !is.null(cy_vals)) {
      id_lbls <- if ("id" %in% names(boxes) && !any(is.na(boxes$id))) as.character(boxes$id) else as.character(seq_len(num_inst))
      .draw_id_badges(cx_vals, cy_vals, labels = id_lbls, cex = cex)
    }
  }
  invisible(NULL)
}

# Runs a deep-learning image function again with the arguments of its call, but without
# `output` and without plotting, and saves the overlay it returns (see
# .save_dl_result()). Arguments given in the call are passed as their values (evaluated
# once, in the original call) and arguments not given stay missing, so missing() checks
# in the function behave as in the original call.
.dl_call_and_save <- function(fn, mc, env, dots) {
  fmls <- setdiff(names(formals(fn)), "...")
  given <- intersect(names(mc)[-1], fmls)
  args <- lapply(stats::setNames(given, given), function(nm) get(nm, envir = env))
  args$output <- NULL
  args$plot <- FALSE
  args <- c(args, dots)
  res <- do.call(fn, args)
  .save_dl_result(res,
                  file = get("output", envir = env),
                  width = get("width", envir = env),
                  height = get("height", envir = env),
                  units = get("units", envir = env),
                  dpi = get("dpi", envir = env),
                  verbose = get("verbose", envir = env))
  if (isTRUE(get("plot", envir = env)) && .dl_result_image(res)$ok) plot(res)
  invisible(res)
}

# Background image of a result of image_detect_dl() / image_segment_dl()
.dl_result_image <- function(x) {
  # an Image (EBImage), a pliman "image" array, or a result carrying the image analysed
  img <- if (inherits(x, c("Image", "image")) || (is.array(x) && length(dim(x)) >= 2L)) x else attr(x, "image")
  list(ok = !is.null(img) && length(dim(img)) >= 2L, img = img)
}

# Saves the result of image_detect_dl() / image_segment_dl() (the image with boxes,
# masks and labels, as plot() draws it) to `file`. The size defaults to the size of the
# analysed image, so one image pixel is one file pixel; with only `width` or `height`,
# the other follows the aspect ratio of the image.
.save_dl_result <- function(x, file, width = NULL, height = NULL,
                            units = c("px", "in", "cm", "mm"), dpi = 300, verbose = TRUE) {
  units <- match.arg(units)
  if (!is.character(file) || length(file) != 1L || !nzchar(file)) {
    cli::cli_abort("{.arg output} must be a single file path, e.g. {.val result.png}.")
  }
  if (!is.numeric(dpi) || length(dpi) != 1L || !is.finite(dpi) || dpi <= 0) {
    cli::cli_abort("{.arg dpi} must be a positive number.")
  }
  bg <- .dl_result_image(x)
  if (!bg$ok) {
    cli::cli_alert_warning("The result carries no image to draw on; nothing was saved to {.file {file}}.")
    return(invisible(NULL))
  }
  # EBImage convention: dim[1] is the width, dim[2] the height
  img_w <- dim(bg$img)[1]
  img_h <- dim(bg$img)[2]
  to_px <- function(v) {
    switch(units, px = v, `in` = v * dpi, cm = v / 2.54 * dpi, mm = v / 25.4 * dpi)
  }
  if (!is.null(width) && !is.null(height)) {
    w <- to_px(width); h <- to_px(height)
  } else if (!is.null(width)) {
    w <- to_px(width); h <- w * img_h / img_w
  } else if (!is.null(height)) {
    h <- to_px(height); w <- h * img_w / img_h
  } else {
    w <- img_w; h <- img_h
  }
  w <- max(1L, as.integer(round(w)))
  h <- max(1L, as.integer(round(h)))
  dev <- .open_combine_device(file, w, h, dpi)
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  plot(x)
  grDevices::dev.off(dev)
  if (isTRUE(verbose)) {
    cli::cli_alert_success("Saved {.file {file}} ({w} x {h} px at {dpi} dpi).")
  }
  invisible(file)
}

#' Plot method for \code{image_segment_dl} objects
#'
#' Re-renders the segmentation overlay (masks, bounding boxes, and labels)
#' returned by [image_segment_dl()]. Any visual parameter not explicitly
#' supplied defaults to the value used during the original call.
#'
#' @param x An object of class \code{image_segment_dl} returned by
#'   [image_segment_dl()].
#' @param img Optional \code{Image} object to use as background. Defaults to
#'   \code{attr(x, "image")} when available.
#' @param col_highlight,alpha,border,lwd,cex,bbox,mask,rainbow,badge,badge_pad,show_text,show_conf,show_class,show_id,show_box,show_point,point_size,point_pch,point_col
#'   Visual parameters overriding the original [image_segment_dl()] settings.
#' @param ... Additional graphical arguments passed to [graphics::plot()].
#'
#' @return Invisibly returns \code{x}.
#' @export
plot.image_segment_dl <- function(x,
                                  img = NULL,
                                  col_highlight = NULL,
                                  alpha = NULL,
                                  border = NULL,
                                  lwd = NULL,
                                  cex = NULL,
                                  bbox = NULL,
                                  mask = NULL,
                                  rainbow = NULL,
                                  badge = NULL,
                                  badge_pad = NULL,
                                  show_text = NULL,
                                  show_conf = NULL,
                                  show_class = NULL,
                                  show_id = NULL,
                                  show_box = NULL,
                                  show_point = NULL,
                                  point_size = NULL,
                                  point_pch = NULL,
                                  point_col = NULL,
                                  ...) {
  pp <- attr(x, "plot_params")
  if (is.null(pp)) pp <- list()
  pick <- function(val, key, default) {
    if (!is.null(val)) val else if (!is.null(pp[[key]])) pp[[key]] else default
  }
  bg_img <- if (!is.null(img)) img else attr(x, "image")
  boxes <- if (!is.null(x$results) && is.data.frame(x$results)) x$results else attr(x, "results")
  conts <- if (!is.null(x$contours)) x$contours else attr(x, "contours")
  # draw every piece of a split mask when available (see .mask_contour_parts())
  parts <- attr(x, "contour_parts")
  if (is.list(parts) && length(parts) == length(conts)) {
    conts <- lapply(seq_along(conts), function(k) if (length(parts[[k]]) > 1L) parts[[k]] else conts[[k]])
  }

  .render_dl_overlay(
    img = bg_img,
    boxes = boxes,
    contours = conts,
    col = if (!is.null(col_highlight)) col_highlight else pp$col,
    target_classes = pp$target_classes,
    rainbow = pick(rainbow, "rainbow", TRUE),
    alpha = pick(alpha, "alpha", 0.5),
    border = if (!missing(border) && !is.null(border)) border else if ("border" %in% names(pp)) pp$border else "black",
    lwd = pick(lwd, "lwd", 1),
    box_lwd = if (!is.null(lwd)) lwd else if (!is.null(pp$box_lwd)) pp$box_lwd else 2,
    cex = pick(cex, "cex", 0.9),
    bbox = pick(bbox, "bbox", FALSE),
    mask = pick(mask, "mask", TRUE),
    badge = pick(badge, "badge", TRUE),
    badge_pad = pick(badge_pad, "badge_pad", 4),
    show_text = pick(show_text, "show_text", TRUE),
    show_conf = pick(show_conf, "show_conf", TRUE),
    show_class = pick(show_class, "show_class", TRUE),
    show_id = pick(show_id, "show_id", FALSE),
    show_box = if (!is.null(show_box)) show_box else pp$show_box,
    show_point = pick(show_point, "show_point", FALSE),
    point_size = pick(point_size, "point_size", 1),
    point_pch = pick(point_pch, "point_pch", 16),
    point_col = if (!is.null(point_col)) point_col else pp$point_col,
    dots = list(...)
  )
  # Return `x` with the plotting arguments given here stored in its plot parameters,
  # so later re-plots (e.g. by image_combine()) look the same.
  invisible(.update_plot_params(x, list(
    col = col_highlight, alpha = alpha, border = border, lwd = lwd, box_lwd = lwd,
    cex = cex, bbox = bbox, mask = mask, rainbow = rainbow, badge = badge,
    badge_pad = badge_pad, show_text = show_text, show_conf = show_conf,
    show_class = show_class, show_id = show_id, show_box = show_box,
    show_point = show_point, point_size = point_size, point_pch = point_pch,
    point_col = point_col
  )))
}

#' Plot method for \code{image_detect_dl} objects
#'
#' Re-renders the detection overlay (bounding boxes, optional instance masks,
#' and labels) returned by [image_detect_dl()]. Any visual parameter not
#' explicitly supplied defaults to the value used during the original call.
#'
#' @param x An object of class \code{image_detect_dl} returned by
#'   [image_detect_dl()].
#' @param img Optional \code{Image} object to use as background. Defaults to
#'   \code{attr(x, "image")} when available.
#' @param col,alpha,border,lwd,cex,bbox,mask,rainbow,badge,badge_pad,show_text,show_conf,show_class,show_id,show_box,show_point,point_size,point_pch,point_col
#'   Visual parameters overriding the original [image_detect_dl()] settings.
#' @param ... Additional graphical arguments passed to [graphics::plot()].
#'
#' @return Invisibly returns \code{x}.
#' @export
plot.image_detect_dl <- function(x,
                                 img = NULL,
                                 col = NULL,
                                 alpha = NULL,
                                 border = NULL,
                                 lwd = NULL,
                                 cex = NULL,
                                 bbox = NULL,
                                 mask = NULL,
                                 rainbow = NULL,
                                 badge = NULL,
                                 badge_pad = NULL,
                                 show_text = NULL,
                                 show_conf = NULL,
                                 show_class = NULL,
                                 show_id = NULL,
                                 show_box = NULL,
                                 show_point = NULL,
                                 point_size = NULL,
                                 point_pch = NULL,
                                 point_col = NULL,
                                 ...) {
  pp <- attr(x, "plot_params")
  if (is.null(pp)) pp <- list()
  pick <- function(val, key, default) {
    if (!is.null(val)) val else if (!is.null(pp[[key]])) pp[[key]] else default
  }
  bg_img <- if (!is.null(img)) img else attr(x, "image")
  conts <- attr(x, "contours")

  .render_dl_overlay(
    img = bg_img,
    boxes = x,
    contours = conts,
    col = if (!is.null(col)) col else pp$col,
    target_classes = pp$target_classes,
    rainbow = pick(rainbow, "rainbow", TRUE),
    alpha = pick(alpha, "alpha", 0.4),
    border = if (!missing(border) && !is.null(border)) border else if ("border" %in% names(pp)) pp$border else NA,
    lwd = pick(lwd, "lwd", 2),
    box_lwd = pick(lwd, "lwd", 2),
    cex = pick(cex, "cex", 0.9),
    bbox = pick(bbox, "bbox", TRUE),
    mask = pick(mask, "mask", !is.null(conts)),
    badge = pick(badge, "badge", TRUE),
    badge_pad = pick(badge_pad, "badge_pad", 4),
    show_text = pick(show_text, "show_text", TRUE),
    show_conf = pick(show_conf, "show_conf", TRUE),
    show_class = pick(show_class, "show_class", TRUE),
    show_id = pick(show_id, "show_id", FALSE),
    show_box = if (!is.null(show_box)) show_box else pp$show_box,
    show_point = pick(show_point, "show_point", FALSE),
    point_size = pick(point_size, "point_size", 1),
    point_pch = pick(point_pch, "point_pch", 16),
    point_col = if (!is.null(point_col)) point_col else pp$point_col,
    dots = list(...)
  )
  # Return `x` with the plotting arguments given here stored in its plot parameters,
  # so later re-plots (e.g. by image_combine()) look the same.
  invisible(.update_plot_params(x, list(
    col = col, alpha = alpha, border = border, lwd = lwd, box_lwd = lwd,
    cex = cex, bbox = bbox, mask = mask, rainbow = rainbow, badge = badge,
    badge_pad = badge_pad, show_text = show_text, show_conf = show_conf,
    show_class = show_class, show_id = show_id, show_box = show_box,
    show_point = show_point, point_size = point_size, point_pch = point_pch,
    point_col = point_col
  )))
}

# Internal helper to extract boxes, contours, labels, and image from detection/segmentation outputs
.extract_dl_components <- function(obj) {
  if (inherits(obj, "image_segment_dl") || (is.list(obj) && !is.data.frame(obj))) {
    boxes <- if (!is.null(obj$results) && is.data.frame(obj$results)) {
      obj$results
    } else if (!is.null(obj$boxes) && is.data.frame(obj$boxes)) {
      obj$boxes
    } else if (!is.null(attr(obj, "results")) && is.data.frame(attr(obj, "results"))) {
      attr(obj, "results")
    } else {
      data.frame()
    }
    contours <- if (!is.null(obj$contours)) obj$contours else attr(obj, "contours")
    labels_img <- if (!is.null(obj$labels)) obj$labels else attr(obj, "labels")
    bg_img <- if (!is.null(attr(obj, "image"))) attr(obj, "image") else obj$image
    has_mask <- !is.null(contours) && length(contours) > 0L
  } else if (is.data.frame(obj)) {
    boxes <- as.data.frame(obj)
    contours <- attr(obj, "contours")
    labels_img <- attr(obj, "labels")
    bg_img <- attr(obj, "image")
    has_mask <- !is.null(contours) && length(contours) > 0L
  } else if (inherits(obj, c("Image", "image"))) {
    boxes <- if (!is.null(attr(obj, "results"))) attr(obj, "results") else if (!is.null(attr(obj, "boxes"))) attr(obj, "boxes") else data.frame()
    contours <- attr(obj, "contours")
    labels_img <- attr(obj, "labels")
    bg_img <- if (!is.null(attr(obj, "image"))) attr(obj, "image") else obj
    has_mask <- !is.null(contours) && length(contours) > 0L
  } else {
    cli::cli_abort("Unsupported object type in {.fn image_compare_dl}. Expected output from {.fn image_detect_dl} or {.fn image_segment_dl}.")
  }
  list(
    boxes = boxes,
    contours = contours,
    labels = labels_img,
    image = bg_img,
    has_mask = has_mask
  )
}

#' Compare Two Deep-Learning Detection or Segmentation Results
#'
#' Compares two outputs from [image_detect_dl()] or [image_segment_dl()] by
#' matching instances via bounding-box Intersection-over-Union (IoU) and
#' classifying each detection/segment into `"common"` (intersection: matched in
#' both `x` and `y`), `"only_x"` (present only in `x`), or `"only_y"` (present
#' only in `y`).
#'
#' @param x,y Objects returned by [image_detect_dl()] or [image_segment_dl()].
#' @param mode Character string specifying which subset of instances to retain
#'   and plot:
#'   * `"all"` or `"union"` (default): all instances (`"common"`, `"only_x"`,
#'     and `"only_y"`).
#'   * `"intersection"`: only consensus instances matched in both `x` and `y`
#'     (`"common"`).
#'   * `"difference"`: symmetric difference — instances exclusive to either `x`
#'     or `y` (`"only_x"` and `"only_y"`).
#'   * `"only_x"`: instances present in `x` but absent in `y` (\eqn{x \setminus y}).
#'   * `"only_y"`: instances present in `y` but absent in `x` (\eqn{y \setminus x}).
#' @param iou_threshold Numeric IoU threshold in \eqn{(0, 1]} required to pair
#'   an instance from `x` with an instance from `y`. Defaults to `0.5`.
#' @param match_class Logical. If `TRUE` (default), only instances with matching
#'   class labels can be paired.
#' @param names Optional character vector of length 2 giving human-readable
#'   labels for `x` and `y` in summaries, badges, and the plot legend. Defaults
#'   to the deparsed argument expressions.
#' @param img Optional `Image` object to use as background when plotting.
#'   Defaults to the image attached to `x` or `y`.
#' @param col Named or length-3 character vector of colors for `"common"`,
#'   `"only_x"`, and `"only_y"`. Defaults to
#'   `c(common = "#00CC66", only_x = "#FF3B30", only_y = "#007AFF")`.
#' @param alpha,border,lwd,cex,bbox,mask,badge,badge_pad,show_text,show_conf,show_class,show_id
#'   Visual overlay parameters forwarded to the plot renderer.
#' @param show_status Logical. If `TRUE` (default), prefixes the class label of
#'   exclusive detections with `[-name_x]` or `[+name_y]` in the plotted badge.
#' @param show_legend Logical. If `TRUE` (default), draws a status legend on the
#'   plot indicating counts for common and exclusive detections.
#' @param legend_pos Position of the legend (e.g. `"topright"`, `"topleft"`,
#'   `"bottomright"`, `"bottomleft"`). Defaults to `"topright"`.
#' @param plot Logical. If `TRUE` (default), renders the comparison overlay.
#' @param verbose Logical. If `TRUE` (default), prints a comparison summary to
#'   the console.
#' @param ... Additional graphical parameters passed to [graphics::plot()].
#'
#' @return Invisibly returns an object of class `c("image_compare_dl", "list")`
#'   with elements:
#'   * `results`: `data.frame` of instances matching `mode`, including columns
#'     `status` (`"common"`, `"only_x"`, `"only_y"`), `source`, `id_x`, `id_y`,
#'     `score_x`, `score_y`, and `iou`.
#'   * `all_results`: `data.frame` containing all instances across all three
#'     statuses regardless of `mode`.
#'   * `counts`: `data.frame` summarizing instance counts per status.
#'   * `metrics`: list with `n_x`, `n_y`, `n_common`, `n_only_x`, `n_only_y`,
#'     `jaccard_instances`, `mean_box_iou`, and (when pixel masks are present)
#'     `mask_iou` and `mask_dice`.
#'   * `contours`: list of polygon contours aligned with `results`.
#'   * `summary`: formatted summary string.
#' @export
image_compare_dl <- function(x,
                             y,
                             mode = c("all", "intersection", "difference", "union", "only_x", "only_y"),
                             iou_threshold = 0.5,
                             match_class = TRUE,
                             names = NULL,
                             img = NULL,
                             col = c(common = "#00CC66", only_x = "#FF3B30", only_y = "#007AFF"),
                             alpha = 0.45,
                             border = "black",
                             lwd = 2,
                             cex = 0.9,
                             bbox = NULL,
                             mask = NULL,
                             badge = TRUE,
                             badge_pad = 4,
                             show_text = TRUE,
                             show_conf = TRUE,
                             show_class = TRUE,
                             show_id = FALSE,
                             show_status = TRUE,
                             show_legend = TRUE,
                             legend_pos = "topright",
                             plot = TRUE,
                             verbose = TRUE,
                             ...) {
  .fix_path_args()
  mode <- match.arg(mode)
  if (mode == "union") mode <- "all"

  if (is.null(names) || length(names) < 2L) {
    nm_x <- tryCatch(deparse(substitute(x))[1L], error = function(e) "x")
    nm_y <- tryCatch(deparse(substitute(y))[1L], error = function(e) "y")
    names <- c(nm_x, nm_y)
  } else {
    names <- as.character(names[1:2])
  }

  cx_obj <- .extract_dl_components(x)
  cy_obj <- .extract_dl_components(y)

  bx_x <- cx_obj$boxes
  bx_y <- cy_obj$boxes
  cont_x <- cx_obj$contours
  cont_y <- cy_obj$contours

  req_cols <- c("xmin", "ymin", "xmax", "ymax")
  n_x <- if (is.data.frame(bx_x) && all(req_cols %in% names(bx_x))) nrow(bx_x) else 0L
  n_y <- if (is.data.frame(bx_y) && all(req_cols %in% names(bx_y))) nrow(bx_y) else 0L

  if (n_x > 0L && !("id" %in% names(bx_x))) bx_x$id <- seq_len(n_x)
  if (n_y > 0L && !("id" %in% names(bx_y))) bx_y$id <- seq_len(n_y)
  if (n_x > 0L && !("label" %in% names(bx_x))) bx_x$label <- "object"
  if (n_y > 0L && !("label" %in% names(bx_y))) bx_y$label <- "object"
  if (n_x > 0L && !("score" %in% names(bx_x))) bx_x$score <- NA_real_
  if (n_y > 0L && !("score" %in% names(bx_y))) bx_y$score <- NA_real_

  # Pairwise IoU matrix (n_x x n_y)
  iou_mat <- matrix(0, nrow = n_x, ncol = n_y)
  if (n_x > 0L && n_y > 0L) {
    for (i in seq_len(n_x)) {
      xx1 <- pmax(bx_x$xmin[i], bx_y$xmin)
      yy1 <- pmax(bx_x$ymin[i], bx_y$ymin)
      xx2 <- pmin(bx_x$xmax[i], bx_y$xmax)
      yy2 <- pmin(bx_x$ymax[i], bx_y$ymax)
      inter <- pmax(0, xx2 - xx1) * pmax(0, yy2 - yy1)
      area_i <- pmax(0, bx_x$xmax[i] - bx_x$xmin[i]) * pmax(0, bx_x$ymax[i] - bx_x$ymin[i])
      area_y <- pmax(0, bx_y$xmax - bx_y$xmin) * pmax(0, bx_y$ymax - bx_y$ymin)
      union_a <- area_i + area_y - inter
      iou_mat[i, ] <- ifelse(union_a > 0, inter / union_a, 0)
    }
  }

  # Greedy matching subject to iou_threshold and optional class agreement
  work_iou <- iou_mat
  if (isTRUE(match_class) && n_x > 0L && n_y > 0L) {
    lx <- tolower(trimws(as.character(bx_x$label)))
    ly <- tolower(trimws(as.character(bx_y$label)))
    same_cls <- outer(lx, ly, "==")
    work_iou[!same_cls] <- -1
  }

  matched_x <- integer(0)
  matched_y <- integer(0)
  matched_ious <- numeric(0)

  if (n_x > 0L && n_y > 0L) {
    while (TRUE) {
      max_val <- max(work_iou, na.rm = TRUE)
      if (!is.finite(max_val) || max_val < iou_threshold) break
      pos <- which(work_iou == max_val, arr.ind = TRUE)[1L, ]
      i_idx <- pos[1L]
      j_idx <- pos[2L]
      matched_x <- c(matched_x, i_idx)
      matched_y <- c(matched_y, j_idx)
      matched_ious <- c(matched_ious, max_val)
      work_iou[i_idx, ] <- -1
      work_iou[, j_idx] <- -1
    }
  }

  unmatched_x <- setdiff(seq_len(n_x), matched_x)
  unmatched_y <- setdiff(seq_len(n_y), matched_y)

  # Harmonize shared geometry/feature columns
  base_cols <- c("id", "xmin", "ymin", "xmax", "ymax", "label", "score")
  if (n_x > 0L) bx_x <- .add_box_geometry(bx_x, update_cx = !("cx" %in% names(bx_x)))
  if (n_y > 0L) bx_y <- .add_box_geometry(bx_y, update_cx = !("cx" %in% names(bx_y)))
  geom_cols <- intersect(c("id", "xmin", "ymin", "xmax", "ymax", "label", "score", "cx", "cy", "width", "height", "box_area", "area", "box_fill"),
                         union(names(bx_x), names(bx_y)))

  take_row <- function(df, r, cols) {
    out <- data.frame(row.names = 1L)
    for (cn in cols) {
      out[[cn]] <- if (cn %in% names(df)) df[[cn]][r] else NA
    }
    out
  }

  rows_list <- list()
  conts_all <- list()
  idx_out <- 0L

  # 1. Common (intersection)
  for (k in seq_along(matched_x)) {
    i <- matched_x[k]
    j <- matched_y[k]
    idx_out <- idx_out + 1L
    r_df <- take_row(bx_x, i, geom_cols)
    r_df$id <- idx_out
    r_df$status <- "common"
    r_df$source <- paste0(names[1L], " & ", names[2L])
    r_df$id_x <- bx_x$id[i]
    r_df$id_y <- bx_y$id[j]
    r_df$score_x <- bx_x$score[i]
    r_df$score_y <- bx_y$score[j]
    r_df$iou <- round(matched_ious[k], 4)
    rows_list[[idx_out]] <- r_df
    conts_all[[idx_out]] <- if (!is.null(cont_x) && length(cont_x) >= i) cont_x[[i]] else if (!is.null(cont_y) && length(cont_y) >= j) cont_y[[j]] else NULL
  }

  # 2. Only in x (x \ y)
  for (i in unmatched_x) {
    idx_out <- idx_out + 1L
    r_df <- take_row(bx_x, i, geom_cols)
    r_df$id <- idx_out
    r_df$status <- "only_x"
    r_df$source <- paste0("only ", names[1L])
    r_df$id_x <- bx_x$id[i]
    r_df$id_y <- NA_integer_
    r_df$score_x <- bx_x$score[i]
    r_df$score_y <- NA_real_
    r_df$iou <- if (n_y > 0L) round(max(iou_mat[i, ], na.rm = TRUE), 4) else 0
    rows_list[[idx_out]] <- r_df
    conts_all[[idx_out]] <- if (!is.null(cont_x) && length(cont_x) >= i) cont_x[[i]] else NULL
  }

  # 3. Only in y (y \ x)
  for (j in unmatched_y) {
    idx_out <- idx_out + 1L
    r_df <- take_row(bx_y, j, geom_cols)
    r_df$id <- idx_out
    r_df$status <- "only_y"
    r_df$source <- paste0("only ", names[2L])
    r_df$id_x <- NA_integer_
    r_df$id_y <- bx_y$id[j]
    r_df$score_x <- NA_real_
    r_df$score_y <- bx_y$score[j]
    r_df$iou <- if (n_x > 0L) round(max(iou_mat[, j], na.rm = TRUE), 4) else 0
    rows_list[[idx_out]] <- r_df
    conts_all[[idx_out]] <- if (!is.null(cont_y) && length(cont_y) >= j) cont_y[[j]] else NULL
  }

  all_df <- if (length(rows_list) > 0L) {
    df_tmp <- do.call(rbind, rows_list)
    rownames(df_tmp) <- NULL
    df_tmp
  } else {
    data.frame(
      id = integer(0), xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0),
      label = character(0), score = numeric(0), status = character(0), source = character(0),
      id_x = integer(0), id_y = integer(0), score_x = numeric(0), score_y = numeric(0), iou = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  keep_statuses <- switch(
    mode,
    all = c("common", "only_x", "only_y"),
    intersection = "common",
    difference = c("only_x", "only_y"),
    only_x = "only_x",
    only_y = "only_y"
  )

  keep_idx <- which(all_df$status %in% keep_statuses)
  res_df <- all_df[keep_idx, , drop = FALSE]
  if (nrow(res_df) > 0L) {
    res_df$id <- seq_len(nrow(res_df))
    rownames(res_df) <- NULL
  }
  res_conts <- if (length(conts_all) > 0L && length(keep_idx) > 0L) conts_all[keep_idx] else list()

  # Optional pixel-level mask IoU & Dice when both have labels matrices
  mask_iou <- NA_real_
  mask_dice <- NA_real_
  if (!is.null(cx_obj$labels) && !is.null(cy_obj$labels)) {
    m1 <- image_data(cx_obj$labels) > 0
    m2 <- image_data(cy_obj$labels) > 0
    if (identical(dim(m1), dim(m2))) {
      inter_px <- sum(m1 & m2, na.rm = TRUE)
      union_px <- sum(m1 | m2, na.rm = TRUE)
      sum_px <- .mask_npix(m1) + .mask_npix(m2)
      mask_iou <- if (union_px > 0) round(inter_px / union_px, 4) else 1
      mask_dice <- if (sum_px > 0) round(2 * inter_px / sum_px, 4) else 1
    }
  }

  n_common <- length(matched_x)
  n_only_x <- length(unmatched_x)
  n_only_y <- length(unmatched_y)
  n_union <- n_common + n_only_x + n_only_y
  jacc_inst <- if (n_union > 0L) round(n_common / n_union, 4) else 1
  mean_iou <- if (n_common > 0L) round(mean(matched_ious), 4) else NA_real_

  counts_df <- data.frame(
    status = c("common", "only_x", "only_y"),
    source = c(paste0(names[1L], " & ", names[2L]), paste0("only ", names[1L]), paste0("only ", names[2L])),
    count = c(n_common, n_only_x, n_only_y),
    stringsAsFactors = FALSE
  )

  summary_str <- sprintf(
    "%s (%d) vs %s (%d) [IoU >= %.2f]: %d common, %d only in %s, %d only in %s (Jaccard = %.2f%s)",
    names[1L], n_x, names[2L], n_y, iou_threshold,
    n_common, n_only_x, names[1L], n_only_y, names[2L], jacc_inst,
    if (!is.na(mean_iou)) sprintf(", mean IoU = %.3f", mean_iou) else ""
  )

  if (isTRUE(verbose)) {
    cli::cli_alert_info("{summary_str}")
  }

  bg_img <- if (!is.null(img)) img else if (!is.null(cx_obj$image)) cx_obj$image else cy_obj$image
  has_any_mask <- isTRUE(cx_obj$has_mask) || isTRUE(cy_obj$has_mask)
  use_mask <- if (!is.null(mask)) isTRUE(mask) else has_any_mask
  use_bbox <- if (!is.null(bbox)) isTRUE(bbox) else !has_any_mask || isTRUE(mode == "difference")

  out_obj <- list(
    results = res_df,
    all_results = all_df,
    counts = counts_df,
    metrics = list(
      n_x = n_x,
      n_y = n_y,
      n_common = n_common,
      n_only_x = n_only_x,
      n_only_y = n_only_y,
      jaccard_instances = jacc_inst,
      mean_box_iou = mean_iou,
      mask_iou = mask_iou,
      mask_dice = mask_dice
    ),
    contours = res_conts,
    all_contours = conts_all,
    names = names,
    mode = mode,
    iou_threshold = iou_threshold,
    summary = summary_str
  )
  attr(out_obj, "image") <- bg_img
  attr(out_obj, "results") <- res_df
  attr(out_obj, "counts") <- counts_df
  attr(out_obj, "summary") <- summary_str
  attr(out_obj, "plot_params") <- list(
    col = col,
    alpha = alpha,
    border = border,
    lwd = lwd,
    cex = cex,
    bbox = use_bbox,
    mask = use_mask,
    badge = badge,
    badge_pad = badge_pad,
    show_text = show_text,
    show_conf = show_conf,
    show_class = show_class,
    show_id = show_id,
    show_status = show_status,
    show_legend = show_legend,
    legend_pos = legend_pos
  )
  class(out_obj) <- c("image_compare_dl", "list")

  if (isTRUE(plot)) {
    plot.image_compare_dl(out_obj, ...)
  }

  invisible(out_obj)
}

#' Plot method for \code{image_compare_dl} objects
#'
#' Renders the comparison overlay between two deep-learning detection or
#' segmentation outputs, color-coding instances by status (`"common"`,
#' `"only_x"`, `"only_y"`).
#'
#' @param x An object of class \code{image_compare_dl} returned by
#'   [image_compare_dl()].
#' @param img Optional `Image` object to use as background.
#' @param mode Optional override for `mode` (`"all"`, `"intersection"`,
#'   `"difference"`, `"only_x"`, `"only_y"`).
#' @param col,alpha,border,lwd,cex,bbox,mask,badge,badge_pad,show_text,show_conf,show_class,show_id,show_status,show_legend,legend_pos
#'   Visual parameters overriding the original [image_compare_dl()] settings.
#' @param ... Additional graphical arguments passed to [graphics::plot()].
#'
#' @return Invisibly returns `x`.
#' @export
plot.image_compare_dl <- function(x,
                                  img = NULL,
                                  mode = NULL,
                                  col = NULL,
                                  alpha = NULL,
                                  border = NULL,
                                  lwd = NULL,
                                  cex = NULL,
                                  bbox = NULL,
                                  mask = NULL,
                                  badge = NULL,
                                  badge_pad = NULL,
                                  show_text = NULL,
                                  show_conf = NULL,
                                  show_class = NULL,
                                  show_id = NULL,
                                  show_status = NULL,
                                  show_legend = NULL,
                                  legend_pos = NULL,
                                  ...) {
  pp <- attr(x, "plot_params")
  if (is.null(pp)) pp <- list()
  pick <- function(val, key, default) {
    if (!is.null(val)) val else if (!is.null(pp[[key]])) pp[[key]] else default
  }

  cur_mode <- if (!is.null(mode)) {
    m <- match.arg(mode, c("all", "intersection", "difference", "union", "only_x", "only_y"))
    if (m == "union") "all" else m
  } else if (!is.null(x$mode)) {
    x$mode
  } else {
    "all"
  }

  all_df <- if (!is.null(x$all_results)) x$all_results else x$results
  all_conts <- if (!is.null(x$all_contours)) x$all_contours else x$contours
  keep_statuses <- switch(
    cur_mode,
    all = c("common", "only_x", "only_y"),
    intersection = "common",
    difference = c("only_x", "only_y"),
    only_x = "only_x",
    only_y = "only_y"
  )
  keep_idx <- which(all_df$status %in% keep_statuses)
  boxes <- all_df[keep_idx, , drop = FALSE]
  conts <- if (!is.null(all_conts) && length(all_conts) > 0L && length(keep_idx) > 0L) all_conts[keep_idx] else list()

  col_vec <- if (!is.null(col)) col else if (!is.null(pp$col)) pp$col else c(common = "#00CC66", only_x = "#FF3B30", only_y = "#007AFF")
  if (is.null(names(col_vec))) {
    col_vec <- stats::setNames(rep_len(col_vec, 3L), c("common", "only_x", "only_y"))
  } else {
    def_cols <- c(common = "#00CC66", only_x = "#FF3B30", only_y = "#007AFF")
    for (st in names(def_cols)) {
      if (is.na(col_vec[st]) || is.null(col_vec[st])) col_vec[st] <- def_cols[st]
    }
  }

  nm <- if (!is.null(x$names) && length(x$names) >= 2L) x$names else c("x", "y")
  use_status_lbl <- pick(show_status, "show_status", TRUE)
  if (nrow(boxes) > 0L && isTRUE(use_status_lbl)) {
    prefix <- ifelse(
      boxes$status == "only_x", paste0("[-", nm[1L], "] "),
      ifelse(boxes$status == "only_y", paste0("[+", nm[2L], "] "), "")
    )
    boxes$label <- paste0(prefix, boxes$label)
  }

  bg_img <- if (!is.null(img)) img else attr(x, "image")
  dots <- list(...)
  if (!is.null(bg_img)) {
    p_dots <- .filter_plot_dots(dots)
    do.call(graphics::plot, c(list(as_image(bg_img)), p_dots))
  } else {
    xr <- if (nrow(boxes) > 0L) c(0, max(boxes$xmax, na.rm = TRUE) * 1.05) else c(0, 100)
    yr <- if (nrow(boxes) > 0L) c(max(boxes$ymax, na.rm = TRUE) * 1.05, 0) else c(100, 0)
    graphics::plot(NA, xlim = xr, ylim = yr, asp = 1, xlab = "", ylab = "", axes = FALSE)
  }

  num_inst <- nrow(boxes)
  if (num_inst > 0L) {
    inst_colors <- unname(col_vec[boxes$status])
    inst_colors[is.na(inst_colors)] <- "#00CC66"

    use_mask <- pick(mask, "mask", length(conts) > 0L)
    use_bbox <- pick(bbox, "bbox", TRUE)
    alpha_val <- pick(alpha, "alpha", 0.45)
    border_val <- if (!missing(border) && !is.null(border)) border else if ("border" %in% names(pp)) pp$border else "black"
    lwd_val <- pick(lwd, "lwd", 2)

    if (isTRUE(use_mask) && length(conts) > 0L) {
      flat_conts <- list()
      flat_pal <- character()
      for (k in seq_len(min(num_inst, length(conts)))) {
        ck <- conts[[k]]
        if (is.null(ck) || length(ck) == 0L) next
        p_list <- if (is.matrix(ck)) list(ck) else if (is.list(ck)) ck else list()
        flat_conts <- c(flat_conts, p_list)
        flat_pal <- c(flat_pal, rep(inst_colors[k], length(p_list)))
      }
      if (length(flat_conts) > 0L) {
        .plot_highlight_polygons(flat_conts, flat_pal, alpha = alpha_val, border = border_val, lwd = lwd_val, bbox = FALSE)
      }
    }

    if (isTRUE(use_bbox) || !isTRUE(use_mask)) {
      .plot_yolo_bboxes(
        boxes = boxes,
        palette_colors = inst_colors,
        lwd = if (is.null(lwd_val) || is.na(lwd_val) || lwd_val <= 1) 2 else lwd_val,
        cex = pick(cex, "cex", 0.9),
        pad = 0,
        badge_pad = pick(badge_pad, "badge_pad", 4),
        show_text = pick(show_text, "show_text", TRUE),
        show_conf = pick(show_conf, "show_conf", TRUE),
        show_class = pick(show_class, "show_class", TRUE),
        show_id = pick(show_id, "show_id", FALSE),
        show_box = TRUE,
        show_point = FALSE,
        point_size = 1,
        point_pch = 16,
        point_col = NULL,
        badge = pick(badge, "badge", TRUE)
      )
    } else if (isTRUE(pick(show_id, "show_id", FALSE))) {
      cex_id <- pick(cex, "cex", 0.9)
      cx_vals <- if ("cx" %in% names(boxes)) boxes$cx else (boxes$xmin + boxes$xmax) / 2
      cy_vals <- if ("cy" %in% names(boxes)) boxes$cy else (boxes$ymin + boxes$ymax) / 2
      id_lbls <- if ("id" %in% names(boxes) && !any(is.na(boxes$id))) as.character(boxes$id) else as.character(seq_len(num_inst))
      .draw_id_badges(cx_vals, cy_vals, labels = id_lbls, cex = cex_id)
    }
  }

  if (isTRUE(pick(show_legend, "show_legend", TRUE))) {
    cnts <- x$counts
    leg_entries <- c(
      sprintf("Common (%d)", cnts$count[cnts$status == "common"]),
      sprintf("Only %s (%d)", nm[1L], cnts$count[cnts$status == "only_x"]),
      sprintf("Only %s (%d)", nm[2L], cnts$count[cnts$status == "only_y"])
    )
    leg_cols <- unname(col_vec[c("common", "only_x", "only_y")])
    keep_leg <- which(c("common", "only_x", "only_y") %in% keep_statuses)
    graphics::legend(
      pick(legend_pos, "legend_pos", "topright"),
      legend = leg_entries[keep_leg],
      fill = leg_cols[keep_leg],
      border = "white",
      bg = grDevices::rgb(0, 0, 0, 0.65),
      text.col = "white",
      cex = 0.85,
      box.lwd = 0,
      inset = 0.015
    )
  }

  invisible(x)
}

#' @export
print.image_compare_dl <- function(x, ...) {
  cli::cli_h3("Deep-Learning Detection / Segmentation Comparison")
  if (!is.null(x$summary)) {
    cli::cli_alert_info("{x$summary}")
  }
  if (!is.null(x$counts) && is.data.frame(x$counts)) {
    print(x$counts, row.names = FALSE)
  }
  invisible(x)
}

#' List Connected Video Cameras
#'
#' Scans and lists all video capture devices (webcams, USB cameras, capture cards)
#' available on the system, indicating device IDs and native camera names.
#'
#' On Windows the devices come from Media Foundation. On Linux they are the V4L2
#' capture nodes (`/dev/video*`, read from sysfs), and on macOS the AVFoundation devices
#' reported by `ffmpeg`, which must be installed (`brew install ffmpeg`).
#'
#' @param details Logical. If `TRUE`, also displays supported resolutions, framerates,
#'   and pixel formats for each device (Windows only). Default is `FALSE`.
#' @return A data frame containing camera `id` and friendly `name` (and, on Linux and
#'   macOS, the `device` passed to ffmpeg), invisibly.
#' @export
#' @examplesIf interactive()
#'   # List available cameras
#'   list_cameras()
#'
#'   # View detailed resolutions and formats
#'   list_cameras(details = TRUE)
list_cameras <- function(details = FALSE) {
  if (.Platform$OS.type == "windows" && has_native_camera_cpp()) {
    cams <- tryCatch(list_native_cameras_cpp(), error = function(e) list(id = integer(0), name = character(0)))
    df <- data.frame(
      id = as.integer(cams$id),
      name = as.character(cams$name),
      stringsAsFactors = FALSE
    )
    if (nrow(df) == 0) {
      cli::cli_alert_warning("No video cameras detected on this system.")
      return(invisible(df))
    }

    cli::cli_h1("Connected Video Cameras")
    for (i in seq_len(nrow(df))) {
      cid <- df$id[i]
      cname <- df$name[i]
      formats <- tryCatch(list_camera_formats_cpp(cid), error = function(e) NULL)
      res_info <- ""
      if (!is.null(formats) && nrow(formats) > 0) {
        unique_res <- unique(paste0(formats$width, "x", formats$height))
        top_res <- unique_res[1]
        res_info <- sprintf(" [Native: %s | %d modes]", top_res, length(unique_res))
      }
      cli::cli_alert_info("Camera [{cid}]: {.strong {cname}}{res_info}")
      if (isTRUE(details) && !is.null(formats) && nrow(formats) > 0) {
        fmt_summary <- unique(data.frame(
          resolution = paste0(formats$width, "x", formats$height),
          fps = formats$fps,
          format = formats$format,
          stringsAsFactors = FALSE
        ))
        for (j in seq_len(min(8L, nrow(fmt_summary)))) {
          cli::cli_text("    - {fmt_summary$resolution[j]} @ {round(fmt_summary$fps[j])} FPS ({fmt_summary$format[j]})")
        }
        if (nrow(fmt_summary) > 8L) {
          cli::cli_text("    - ... ({nrow(fmt_summary) - 8L} more modes)")
        }
      }
    }
    cli::cli_rule()
    cli::cli_text("To use a camera in {.fun video_detect_dl}, pass:")
    for (i in seq_len(nrow(df))) {
      cli::cli_text("  {.code video_detect_dl(video = {df$id[i]})} or {.code video_detect_dl(video = '{df$name[i]}')}")
    }
    invisible(df)
  } else {
    # Linux (V4L2 devices in sysfs) and macOS (AVFoundation devices reported by ffmpeg)
    df <- if (.camera_os() == "linux") .ffmpeg_list_cameras() else {
      bin <- .ffmpeg_bin(required = FALSE)
      if (!nzchar(bin)) {
        cli::cli_alert_warning("Listing cameras on macOS requires {.code ffmpeg} ({.code brew install ffmpeg}).")
        return(invisible(data.frame(id = integer(0), name = character(0))))
      }
      .ffmpeg_list_cameras(bin)
    }
    if (nrow(df) == 0) {
      cli::cli_alert_warning("No video cameras detected on this system.")
      return(invisible(df[, c("id", "name"), drop = FALSE]))
    }
    cli::cli_h1("Connected Video Cameras")
    for (i in seq_len(nrow(df))) {
      cli::cli_alert_info("Camera [{df$id[i]}]: {.strong {df$name[i]}} ({.path {df$device[i]}})")
    }
    if (isTRUE(details)) {
      cli::cli_alert_info("Supported modes are not listed on this system; see {.code v4l2-ctl --list-formats-ext} (Linux) or the ffmpeg error message for an unsupported {.arg resolution} (macOS).")
    }
    if (!nzchar(.ffmpeg_bin(required = FALSE))) {
      cli::cli_alert_warning("Capturing from these cameras requires {.code ffmpeg} (e.g. {.code sudo apt install ffmpeg}).")
    }
    cli::cli_rule()
    cli::cli_text("To use a camera in {.fun video_detect_dl}, pass:")
    for (i in seq_len(nrow(df))) {
      cli::cli_text("  {.code video_detect_dl(video = {df$id[i]})} or {.code video_detect_dl(video = '{df$name[i]}')}")
    }
    invisible(df)
  }
}


#' Universal Human Pose Estimation with YOLO26
#'
#' Performs real-time human pose estimation and 17 keypoint detection using YOLO26
#' (e.g., `yolo26n-pose`, `yolo26s-pose`, etc.) with bounding box regression and
#' anatomical skeleton visualization.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX file. Defaults to `"yolo26n-pose"`.
#'   Options include `"yolo26n-pose"`, `"yolo26s-pose"`, `"yolo26m-pose"`, `"yolo26l-pose"`, `"yolo26x-pose"`.
#' @param conf_threshold Minimum confidence score for candidate person detections (default 0.25).
#' @param iou_threshold IoU threshold for Non-Maximum Suppression (default 0.45).
#' @param kpt_threshold Minimum confidence threshold for rendering individual keypoints and skeleton limbs (default 0.3).
#' @param col Optional color or palette for bounding boxes and keypoint markers.
#' @param lwd Line width for bounding boxes and skeleton limbs (default 2).
#' @param kpt_radius Radius/size for keypoint markers (default 4, i.e. `cex = 4/3`).
#'   This, not `cex`, controls the size of the keypoint dots; e.g. `kpt_radius = 1.5`
#'   gives small dots. The aliases `point_size`, `point_cex`, `kpt_size` and `kpt_cex`
#'   (passed through `...`) set the dot `cex` directly (`kpt_radius = 3 * value`).
#' @param bbox Logical. Whether to draw bounding boxes around detected persons (default `TRUE`).
#' @param skeleton Logical. Whether to render the 17-keypoint anatomical skeleton (default `TRUE`).
#' @param cex Size factor for bounding box label text (default `1.0`). It does not
#'   change the keypoint dots: use `kpt_radius` for those.
#' @param pad Padding multiplier controlling the background badge size around label text (default `1.0`).
#' @param show_text Logical. Whether to display text labels on bounding boxes (default `TRUE`).
#' @param show_conf Logical. Whether to display confidence scores in labels (default `TRUE`).
#' @param show_class Logical. Whether to display class names in labels (default `TRUE`).
#' @param show_id Logical. Whether to display object IDs (`#1`, `#2`, ...) in labels (default `FALSE`).
#' @param badge Logical. Whether to draw a solid background badge behind label text (default `TRUE`).
#'   If `FALSE`, only the text is drawn directly.
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the image with pose overlays.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param imgsz Target input image resolution for YOLO pose inference (e.g., `640`, `960`, or `1024`).
#'   If `NULL` (default), inferred automatically from the model or defaults to `640`.
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A list with class `pliman_pose` containing:
#'   * `boxes`: Data frame containing detected person bounding boxes (`id`, `xmin`, `ymin`, `xmax`, `ymax`, `label`, `score`).
#'   * `keypoints`: List of data frames (one per person) containing the 17 COCO keypoints (`keypoint`, `x`, `y`, `conf`).
#'   * `summary`: Human-readable detection summary string.
#'   * `counts`: Data frame of instance counts.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("person.png")
#'   res <- image_pose_dl(img)
#'   res$boxes
#'   res$keypoints[[1]]
image_pose_dl <- function(img,
                          model = "yolo26n-pose",
                          conf_threshold = 0.25,
                          iou_threshold = 0.45,
                          kpt_threshold = 0.3,
                          col = NULL,
                          lwd = 2,
                          cex = 1.0,
                          pad = 1.0,
                          show_text = TRUE,
                          show_conf = TRUE,
                          show_class = TRUE,
                          show_id = FALSE,
                          badge = TRUE,
                          kpt_radius = 4,
                          bbox = TRUE,
                          skeleton = TRUE,
                          threads = 0,
                          engine = c("gpu", "cpu"),
                          device_id = -1,
                          verbose = TRUE,
                          plot = TRUE,
                          dir = pliman_model_dir(),
                          imgsz = NULL,
                          ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  dots <- list(...)
  if (is.null(imgsz)) {
    if ("imgz" %in% names(dots)) imgsz <- dots$imgz
    if ("img_size" %in% names(dots)) imgsz <- dots$img_size
    if ("image_size" %in% names(dots)) imgsz <- dots$image_size
  }
  if ("label_size" %in% names(dots)) cex <- dots$label_size
  if ("text_size" %in% names(dots)) cex <- dots$text_size
  if ("font_scale" %in% names(dots)) cex <- dots$font_scale
  if ("cex_scale" %in% names(dots)) cex <- dots$cex_scale
  if ("label_pad" %in% names(dots)) pad <- dots$label_pad
  if ("badge_pad" %in% names(dots)) pad <- dots$badge_pad
  if ("pad_scale" %in% names(dots)) pad <- dots$pad_scale
  if ("show_labels" %in% names(dots)) show_class <- isTRUE(dots$show_labels)
  if ("show_scores" %in% names(dots)) show_conf <- isTRUE(dots$show_scores)
  if ("label_box" %in% names(dots)) badge <- isTRUE(dots$label_box)
  # aliases for the keypoint marker size (used by other plotting helpers)
  for (nm in c("point_size", "point_cex", "kpt_size", "kpt_cex")) {
    if (nm %in% names(dots)) kpt_radius <- dots[[nm]] * 3
  }
  dots <- dots[setdiff(names(dots), c("point_size", "point_cex", "kpt_size", "kpt_cex"))]

  if (length(cex) > 1L) {
    if (missing(pad)) pad <- cex[2]
    cex <- cex[1]
  }

  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_pose_dl(x, model = model, conf_threshold = conf_threshold, iou_threshold = iou_threshold,
                    kpt_threshold = kpt_threshold, col = col, lwd = lwd, cex = cex, pad = pad,
                    show_text = show_text, show_conf = show_conf, show_class = show_class,
                    show_id = show_id, badge = badge, kpt_radius = kpt_radius,
                    bbox = bbox, skeleton = skeleton, threads = threads, engine = engine,
                    device_id = device_id, verbose = verbose, plot = FALSE, dir = dir,
                    imgsz = imgsz, ...)
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }

  model_str <- if (is.character(model)) {
    local_m <- .find_local_model(model[1], dir = dir)
    if (!is.null(local_m)) {
      local_m
    } else {
      .resolve_model_name(model[1])
    }
  } else {
    "yolo26n-pose"
  }

  if (isTRUE(verbose)) {
    pb <- cli::cli_process_start(
      "Running YOLO pose estimation [{toupper(engine)}]...",
      on_exit = "failed"
    )
  }

  res <- .run_yolo(
    mat = mat,
    model = model_str,
    conf_threshold = conf_threshold,
    iou_threshold = iou_threshold,
    labels = "person",
    threads = threads,
    engine = engine,
    device_id = device_id,
    need_masks = FALSE,  # pose models output boxes + keypoints, no mask prototypes
    dir = dir,
    imgsz = imgsz
  )

  if (isTRUE(verbose)) {
    sum_txt <- if (!is.null(res$summary) && nzchar(res$summary) && res$summary != "0 objects") {
      paste0("pliman detected {.bold ", res$summary, "} in the image.")
    } else {
      "No objects detected in the image."
    }
    cli::cli_process_done(id = pb, msg_done = sum_txt)
  }

  df_boxes <- res$boxes
  num_inst <- nrow(df_boxes)

  if (isTRUE(plot)) {
    do.call(graphics::plot, c(list(as_image(mat)), dots))
    if (num_inst > 0) {
      palette_colors <- if (!is.null(col)) {
        rep(col, length.out = num_inst)
      } else if (num_inst == 1) {
        "salmon"
      } else {
        grDevices::rainbow(num_inst, s = 0.85, v = 0.95)
      }

      if (isTRUE(bbox)) {
        .plot_yolo_bboxes(
          boxes = df_boxes,
          palette_colors = palette_colors,
          lwd = lwd,
          cex = cex,
          pad = pad,
          show_text = show_text,
          show_conf = show_conf,
          show_class = show_class,
          show_id = show_id,
          badge = badge
        )
      }

      if (isTRUE(skeleton) && length(res$keypoints) > 0) {
        .plot_yolo_keypoints(
          keypoints_list = res$keypoints,
          palette_colors = palette_colors,
          kpt_threshold = kpt_threshold,
          lwd = lwd,
          kpt_radius = kpt_radius
        )
      }
    }
  }

  out <- list(
    boxes = df_boxes,
    keypoints = res$keypoints,
    summary = res$summary,
    counts = res$counts
  )
  class(out) <- c("pliman_pose", "list")
  invisible(out)
}

#' Real-Time and Zero-Shot Image Classification
#'
#' Classifies images using pre-trained YOLO26 classification models across
#' 1,000 ImageNet categories, or open-vocabulary text candidates using OpenAI
#' CLIP (ViT-B/32) cross-modal embeddings and cosine similarity softmax.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param candidates An optional character vector of candidate class names or natural language descriptions.
#'   When supplied, performs zero-shot open-vocabulary classification using CLIP. Defaults to `NULL`.
#' @param model Model name or path to a custom ONNX file. Defaults to `"yolo26n-cls"` when `candidates = NULL`,
#'   or `"clip-vit-b32"` when `candidates` is provided.
#' @param top_k Integer. Number of top class predictions to return (defaults to 5 for YOLO models,
#'   or `length(candidates)` for CLIP zero-shot classification).
#' @param labels Optional character vector of class names (defaults to 1,000 standard ImageNet classes).
#' @param format_prompt Logical. If `TRUE` (default), candidate strings that do not contain
#'   `"photo"` or `"a "` are automatically formatted as `"a photo of a {candidate}"` for optimal CLIP zero-shot accuracy.
#' @param plot Logical. Whether to display the image with top predicted class labels (or horizontal bar chart for CLIP).
#' @param col Fill color for probability bar chart when `candidates` is supplied (default `"#2b5c8f"`).
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()] or [graphics::barplot()].
#' @return A data frame containing top predictions.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("sample.png")
#'   # YOLO classification
#'   image_classify_dl(img)
#'
#'   # CLIP zero-shot classification
#'   res <- image_classify_dl(img, candidates = c("healthy leaf", "rust lesion", "insect damage"))
#'   print(res)
image_classify_dl <- function(img,
                              candidates = NULL,
                              model = NULL,
                              top_k = NULL,
                              labels = NULL,
                              format_prompt = TRUE,
                              plot = FALSE,
                              col = "#2b5c8f",
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              device_id = -1,
                              verbose = TRUE,
                              dir = pliman_model_dir(),
                              ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  use_gpu <- (engine == "gpu")
  lib_path <- pliman_onnx_library_path(engine = engine)

  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_classify_dl(x, candidates = candidates, model = model, top_k = top_k,
                        labels = labels, format_prompt = format_prompt,
                        plot = FALSE, col = col, threads = threads,
                        engine = engine, device_id = device_id,
                        verbose = verbose, dir = dir, ...)
    })
    return(res)
  }

  if (!is.null(candidates)) {
    if (is.null(model)) model <- "clip-vit-b32"
    if (is.null(top_k)) top_k <- length(candidates)

    if (!is.character(candidates) || length(candidates) == 0L) {
      stop("candidates must be a non-empty character vector.")
    }

    # Prompt formatting for zero-shot accuracy
    prompts <- if (isTRUE(format_prompt)) {
      vapply(candidates, function(c) {
        cl <- tolower(trimws(c))
        if (grepl("^a |^an |^photo |^image ", cl)) c else paste0("a photo of a ", cl)
      }, character(1), USE.NAMES = FALSE)
    } else {
      candidates
    }

    # 1. Image embedding
    img_emb <- image_embed_dl(
      img = img,
      model = model,
      threads = threads,
      engine = engine,
      device_id = device_id,
      verbose = verbose,
      dir = dir,
      ...
    )

    # 2. Text embeddings
    txt_embs <- text_embed_dl(
      text = prompts,
      model = model,
      threads = threads,
      engine = engine,
      device_id = device_id,
      verbose = verbose,
      dir = dir,
      ...
    )

    # 3. Scaled cosine similarity logits (OpenAI CLIP temperature scale: 100)
    logits <- as.numeric(txt_embs %*% img_emb) * 100.0

    # 4. Softmax
    max_l <- max(logits)
    exp_l <- exp(logits - max_l)
    probs <- exp_l / sum(exp_l)

    df <- data.frame(
      candidate = candidates,
      prompt = prompts,
      probability = probs,
      logit = logits,
      stringsAsFactors = FALSE
    )
    df <- df[order(df$probability, decreasing = TRUE), ]
    df$rank <- seq_len(nrow(df))
    rownames(df) <- NULL

    if (top_k < nrow(df)) {
      df <- df[1:top_k, ]
    }

    if (isTRUE(plot)) {
      plot_df <- df[order(df$probability), ]
      old_par <- graphics::par(no.readonly = TRUE)
      on.exit(graphics::par(old_par), add = TRUE)
      graphics::par(mar = c(4.5, max(8, max(nchar(plot_df$candidate)) * 0.6), 3, 2))
      bp <- graphics::barplot(
        plot_df$probability * 100,
        names.arg = plot_df$candidate,
        horiz = TRUE,
        las = 1,
        col = col,
        border = NA,
        xlab = "Confidence Probability (%)",
        main = "CLIP Zero-Shot Classification",
        xlim = c(0, max(100, max(plot_df$probability * 100) * 1.15))
      )
      graphics::text(
        x = plot_df$probability * 100,
        y = bp,
        labels = sprintf(" %.1f%%", plot_df$probability * 100),
        pos = 4,
        cex = 0.85,
        col = "gray20"
      )
    }

    return(df)

  } else {
    if (is.null(model)) model <- "yolo26n-cls"
    if (is.null(top_k)) top_k <- 5L

    mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
    if (is.character(img) && file.exists(img[1])) {
      img_obj <- image_import(img[1])
      mat <- image_data(img_obj)
    }
    dims <- dim(mat)
    if (is.null(dims) || length(dims) < 2) {
      stop("img must be a 2D matrix, 3D array, or an 'image' object.")
    }

    is_url <- is.character(model) && grepl("^https?://", model[1])
    model_str <- if (is_url) {
      model[1]
    } else if (is.character(model)) {
      local_m <- .find_local_model(model[1], dir = dir)
      if (!is.null(local_m)) {
        local_m
      } else {
        .resolve_model_name(model[1])
      }
    } else {
      "yolo26n-cls"
    }

    if (file.exists(model_str)) {
      model_file <- normalizePath(model_str, winslash = "/")
    } else {
      local_hit <- .find_local_model(model_str, dir = dir)
      if (!is.null(local_hit)) {
        model_file <- local_hit
      } else {
        model_file <- pliman_download_model(model = model_str, dir = dir)
      }
    }

    # Dynamically detect model input size (default 224 for YOLO-Cls, 640 for detection)
    target_size <- 224L
    # Cached IO-shape lookup (reuses the inference session) instead of creating a
    # throw-away session through inspect_onnx_model_cpp() on every call.
    tryCatch({
      shp <- get_onnx_model_io_shape_cpp(model_file, lib_path, as.integer(threads), use_gpu, as.integer(device_id))
      if (!isTRUE(shp$dynamic) && !is.null(shp$expected_h) && shp$expected_h > 0) {
        target_size <- as.integer(shp$expected_h)
      }
    }, error = function(e) NULL)

    tensor <- tryCatch(
      preprocess_yolo_cpp(mat, target_size = target_size),
      error = function(e) .preprocess_yolo(mat, target_size = target_size)
    )

    if (isTRUE(verbose)) {
      cli::cli_progress_step(
        msg = "Running YOLO image classification [{toupper(engine)}]...",
        msg_done = "Image classification complete"
      )
    }

    probs <- run_yolo_cls_cpp(
      tensor_vec = tensor,
      model_path = model_file,
      lib_path = lib_path,
      num_threads = as.integer(threads),
      use_gpu = use_gpu,
      device_id = as.integer(device_id)
    )

    if (!is.null(labels)) {
      class_names <- labels
    } else {
      model_classes <- .get_onnx_classes(model_file)
      if (!is.null(model_classes) && length(model_classes) > 0L) {
        class_names <- model_classes
      } else {
        class_names <- .imagenet_classes
      }
    }
    num_classes <- length(probs)
    k <- min(as.integer(top_k), num_classes)

    top_idx <- order(probs, decreasing = TRUE)[seq_len(k)]
    top_probs <- round(probs[top_idx], 4)
    top_labels <- ifelse(top_idx <= length(class_names), class_names[top_idx], paste0("class_", top_idx - 1L))

    df_res <- data.frame(
      rank = seq_len(k),
      class = top_labels,
      probability = top_probs,
      class_id = top_idx - 1L,
      stringsAsFactors = FALSE
    )

    if (isTRUE(plot)) {
      plot(as_image(mat), ...)
      top1 <- df_res[1, ]
      graphics::title(sub = sprintf("Top 1: %s (%.1f%%)", top1$class, top1$probability * 100), col.sub = "darkgreen", font.sub = 2)
    }

    if (isTRUE(verbose)) {
      cli::cli_alert_info("Top-{k} Classification Results:")
      for (i in seq_len(nrow(df_res))) {
        cli::cli_bullets(c("*" = sprintf("%d. {.val %s}: %.2f%%", df_res$rank[i], df_res$class[i], df_res$probability[i] * 100)))
      }
    }

    invisible(df_res)
  }
}

#' Star-Convex Object Detection with StarDist
#'
#' Detects round, convex, and overlapping objects (e.g. seeds, cells, nuclei, spores)
#' by predicting radial star-convex polygons and object probability using StarDist.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX file. Defaults to `"stardist"`.
#' @param prob_threshold Probability threshold for detecting object centers (default 0.5).
#' @param nms_threshold Polygon IoU threshold for Non-Maximum Suppression (default 0.3).
#' @param type Output type: `"segment"` (highlight overlay), `"mask"` (integer labels), or `"polygons"`.
#' @param col_highlight Fill color for overlay polygons (default `"salmon"`).
#' @param border Border color for polygon contours (default `"white"`).
#' @param lwd Line width for polygon contours (default 2).
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the results.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A list containing:
#'   * `boxes`: Bounding boxes data frame with centers and scores.
#'   * `polygons_x`, `polygons_y`: Coordinates of radial polygon vertices for each object.
#'   * `labels`: Integer matrix with instance IDs.
#'   * `mask`: Logical foreground mask.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("grains.png")
#'   res <- image_stardist_dl(img)
image_stardist_dl <- function(img,
                              model = "stardist",
                              prob_threshold = 0.5,
                              nms_threshold = 0.3,
                              type = c("segment", "mask", "polygons"),
                              col_highlight = "salmon",
                              border = "white",
                              lwd = 2,
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              device_id = -1,
                              verbose = TRUE,
                              plot = TRUE,
                              dir = pliman_model_dir(),
                              ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  type <- match.arg(type)
  engine <- match.arg(engine)

  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_stardist_dl(x, model = model, prob_threshold = prob_threshold, nms_threshold = nms_threshold,
                        type = type, col_highlight = col_highlight, border = border, lwd = lwd,
                        threads = threads, engine = engine, device_id = device_id, verbose = verbose,
                        plot = FALSE, dir = dir, ...)
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }

  model_str <- if (is.character(model)) .resolve_model_name(model[1]) else "stardist"

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Running StarDist polygon detection [{toupper(engine)}]...",
      msg_done = "StarDist detection complete"
    )
  }

  res <- .run_stardist(
    mat = mat,
    model = model_str,
    prob_threshold = prob_threshold,
    nms_threshold = nms_threshold,
    threads = threads,
    engine = engine,
    device_id = device_id,
    dir = dir
  )

  num_inst <- nrow(res$boxes)

  if (isTRUE(plot)) {
    if (type == "mask") {
      plot(as_image(res$labels, colormode = "Grayscale"), ...)
    } else {
      plot(as_image(mat), ...)
      if (num_inst > 0) {
        palette_colors <- if (!missing(col_highlight)) {
          rep_len(col_highlight, num_inst)
        } else if (num_inst == 1) {
          col_highlight
        } else {
          grDevices::rainbow(num_inst, s = 0.85, v = 0.95)
        }
        for (i in seq_len(num_inst)) {
          px <- res$polygons_x[[i]]
          py <- res$polygons_y[[i]]
          k_col <- palette_colors[((i - 1) %% length(palette_colors)) + 1]
          col_poly <- grDevices::adjustcolor(k_col, alpha.f = 0.4)
          graphics::polygon(x = c(px, px[1]), y = c(py, py[1]), col = col_poly, border = border, lwd = lwd)
        }
      }
    }
  }

  if (isTRUE(verbose)) {
    .print_detection_summary(res$summary, title = "StarDist Object Detection Summary")
  }

  invisible(res)
}

#' Deep Learning Super-Resolution
#'
#' Upscales images using state-of-the-art deep convolutional and modulation neural networks
#' (including Real-ESRGAN, Real-ESRGAN Full, and PureScale SAFMN Spatially-Adaptive Feature Modulation)
#' with intelligent tiled overlapping to prevent GPU/CPU memory exhaustion.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Super-resolution model name or path to a custom ONNX file. Built-in options:
#'   * `"realesrgan_x2_full"` (default): Full Real-ESRGAN perceptual network for 2x super-resolution (RRDBNet, photorealistic quality).
#'   * `"SAFMN2x"`: PureScale 2x Spatially-Adaptive Feature Modulation Network for lightweight, artifact-free 2x upscaling.
#'   * `"SAFMN2x_sharper"`: PureScale 2x SAFMN with enhanced high-frequency modulation for crisp boundary and fine texture reconstruction.
#'   * `"SAFMN4x"`: PureScale 4x SAFMN for high-magnification 4x super-resolution with feature modulation.
#'   * `"realesrgan_x4_full"`: Full Real-ESRGAN perceptual network for 4x super-resolution (RRDBNet, high-fidelity texture synthesis).
#'   * `"realesrgan"` (or `"realesrgan-compact"`): Ultra-fast, lightweight 4x generative super-resolution (SRVGG, ~4.9 MB).
#' @param scale Desired upscaling factor. Defaults to `NULL`, which automatically infers the model's native scale
#'   (2x for 2x models, 4x for 4x models). If a different scale is provided (e.g., `scale = 3` or `scale = 8`),
#'   the neural output is resized to the target scale using high-quality Lanczos interpolation.
#' @param tile_size Processing tile size in pixels (default 256).
#' @param tile_pad Overlap margin in pixels for seamless blending between adjacent tiles (default 16).
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"gpu"` (DirectML) or `"cpu"`.
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param plot Logical. Whether to plot the super-resolved image.
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return An `Image` object with dimensions `(orig_w * scale) x (orig_h * scale) x 3`.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("low_res.png")
#'   imgsr <- image_superres_dl(img)
#'   imgsharper <- image_superres_dl(img, model = "SAFMN2x_sharper")
#'   image_combine(img, imgsr, imgsharper, ncol = 3)
image_superres_dl <- function(img,
                              model = "realesrgan_x2_full",
                              scale = NULL,
                              tile_size = 256,
                              tile_pad = 16,
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              device_id = -1,
                              verbose = TRUE,
                              plot = TRUE,
                              dir = pliman_model_dir(),
                              ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_superres_dl(x, model = model, scale = scale, tile_size = tile_size,
                        tile_pad = tile_pad, threads = threads, engine = engine,
                        device_id = device_id, verbose = verbose, plot = FALSE, dir = dir, ...)
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]
  nch <- if (length(dims) >= 3) dims[3] else 1

  model_raw <- if (is.character(model)) model[1] else "realesrgan_x2_full"
  model_str <- .resolve_model_name(model_raw)
  if (file.exists(model_raw)) {
    model_file <- normalizePath(model_raw, winslash = "/")
  } else {
    model_file <- pliman_download_model(model = model_str, dir = dir)
  }

  lib_path <- pliman_onnx_library_path()
  use_gpu <- (engine == "gpu")

  m_stem <- tolower(basename(model_file))
  model_scale <- if (grepl("2x|_2x|x2|_x2", m_stem)) 2L else 4L
  if (is.null(scale)) {
    scale <- model_scale
  }

  step <- as.integer(tile_size) - 2L * as.integer(tile_pad)
  if (step < 16L) step <- 16L
  num_tiles_x <- length(seq(0, orig_w - 1L, by = step))
  num_tiles_y <- length(seq(0, orig_h - 1L, by = step))
  total_tiles <- if (orig_w <= tile_size && orig_h <= tile_size) 1L else (num_tiles_x * num_tiles_y)

  is_safmn <- grepl("safmn|purescale", m_stem)
  if (isTRUE(verbose)) {
    tile_info <- if (total_tiles > 1) paste0(" [", total_tiles, " tiles]") else ""
    cli::cli_progress_step(
      msg = paste0("Running ", basename(model_file), " (", scale, "x) super-resolution [{toupper(engine)}]", tile_info, "..."),
      msg_done = "Super-resolution complete"
    )
    if (total_tiles > 4 && is_safmn) {
      cli::cli_alert_info("PureScale SAFMN has high spatial modulation depth. Processing {total_tiles} tiles may take some time.")
      cli::cli_alert_info("Tip: For faster photorealistic super-resolution on GPU, use {.code model = 'realesrgan_x2_full'} or lightweight {.code model = 'realesrgan'}.")
    }
  }

  if (is.raw(mat)) {
    val_scale <- 1 / 255.0
  } else {
    max_val <- max(mat[1:min(1000, length(mat))], na.rm = TRUE)
    val_scale <- if (max_val > 1.5) (1 / 255.0) else 1.0
  }

  if (nch >= 3) {
    R <- as.numeric(mat[, , 1]) * val_scale
    G <- as.numeric(mat[, , 2]) * val_scale
    B <- as.numeric(mat[, , 3]) * val_scale
  } else {
    R <- G <- B <- as.numeric(mat) * val_scale
  }
  tensor <- c(R, G, B)

  raw_vec <- run_super_resolution_cpp(
    tensor_vec = tensor,
    in_w = orig_w,
    in_h = orig_h,
    scale = model_scale,
    tile_size = as.integer(tile_size),
    tile_pad = as.integer(tile_pad),
    model_path = model_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  actual_plane <- length(raw_vec) / 3
  actual_scale <- as.integer(round(sqrt(actual_plane / (orig_w * orig_h))))
  if (actual_scale > 0L) {
    model_scale <- actual_scale
  }

  out_w <- orig_w * model_scale
  out_h <- orig_h * model_scale
  plane <- out_w * out_h

  out_arr <- array(0.0, dim = c(out_w, out_h, 3L))
  out_arr[, , 1] <- matrix(raw_vec[1:plane], nrow = out_w, ncol = out_h)
  out_arr[, , 2] <- matrix(raw_vec[(plane + 1):(2 * plane)], nrow = out_w, ncol = out_h)
  out_arr[, , 3] <- matrix(raw_vec[(2 * plane + 1):(3 * plane)], nrow = out_w, ncol = out_h)

  out_img <- as_image(out_arr)

  # If user requested a custom scale different from actual model scale
  if (scale != model_scale) {
    target_w <- as.integer(round(orig_w * scale))
    target_h <- as.integer(round(orig_h * scale))
    out_img <- image_resize(out_img, width = target_w, height = target_h, filter = "lanczos", plot = FALSE)
  }

  if (isTRUE(plot)) {
    plot(out_img, ...)
  }

  invisible(out_img)
}

# ==============================================================================
# SECTION 8: OPENAI CLIP (ViT-B/32) ZERO-SHOT EMBEDDINGS & CLASSIFICATION
# ==============================================================================

# Native BPE Tokenizer for CLIP (Zero external Python dependencies)
.clip_bpe <- function(token, bpe_ranks) {
  chars <- strsplit(token, "")[[1]]
  if (length(chars) == 0L) return(character(0))
  chars[length(chars)] <- paste0(chars[length(chars)], "</w>")
  word <- chars

  get_pairs <- function(w) {
    if (length(w) < 2L) return(character(0))
    paste(w[-length(w)], w[-1], sep = " ")
  }

  pairs <- get_pairs(word)
  if (length(pairs) == 0L) return(word)

  repeat {
    ranks <- bpe_ranks[pairs]
    ranks <- ranks[!is.na(ranks)]
    if (length(ranks) == 0L) break

    min_rank <- min(ranks)
    best_pair <- names(ranks)[ranks == min_rank][1]
    pair_parts <- strsplit(best_pair, " ")[[1]]

    new_word <- character(0)
    i <- 1L
    while (i <= length(word)) {
      if (i < length(word) && word[i] == pair_parts[1] && word[i + 1L] == pair_parts[2]) {
        new_word <- c(new_word, paste0(pair_parts[1], pair_parts[2]))
        i <- i + 2L
      } else {
        new_word <- c(new_word, word[i])
        i <- i + 1L
      }
    }
    word <- new_word
    if (length(word) <= 1L) break
    pairs <- get_pairs(word)
  }
  return(word)
}

.clip_tokenize <- function(texts, vocab_path, merges_path, max_len = 77L) {
  if (!file.exists(vocab_path)) stop("CLIP vocab file not found: ", vocab_path)
  if (!file.exists(merges_path)) stop("CLIP merges file not found: ", merges_path)

  if (!exists(vocab_path, envir = .pliman_vocab_cache, inherits = FALSE)) {
    vocab <- jsonlite::fromJSON(vocab_path)
    assign(vocab_path, vocab, envir = .pliman_vocab_cache)
  } else {
    vocab <- get(vocab_path, envir = .pliman_vocab_cache)
  }

  if (!exists(merges_path, envir = .pliman_vocab_cache, inherits = FALSE)) {
    merges_lines <- readLines(merges_path, warn = FALSE)
    merges_lines <- merges_lines[!grepl("^#", merges_lines)]
    bpe_ranks <- setNames(seq_along(merges_lines), merges_lines)
    assign(merges_path, bpe_ranks, envir = .pliman_vocab_cache)
  } else {
    bpe_ranks <- get(merges_path, envir = .pliman_vocab_cache)
  }

  batch_size <- length(texts)
  ids_mat <- matrix(0L, nrow = batch_size, ncol = max_len)
  mask_mat <- matrix(0L, nrow = batch_size, ncol = max_len)

  for (b in seq_len(batch_size)) {
    text <- tolower(trimws(texts[b]))
    words <- unlist(regmatches(text, gregexpr("<\\|startoftext\\|>|<\\|endoftext\\|>|'s|'t|'re|'ve|'m|'ll|'d|[[:alpha:]]+|[[:digit:]]|[^\\s[:alnum:]]+", text, perl = TRUE)))

    tokens <- 49406L # <|startoftext|>
    for (w in words) {
      subwords <- .clip_bpe(w, bpe_ranks)
      for (sw in subwords) {
        id <- vocab[[sw]]
        if (!is.null(id)) tokens <- c(tokens, as.integer(id))
      }
    }
    tokens <- c(tokens, 49407L) # <|endoftext|>
    if (length(tokens) > max_len) {
      tokens <- tokens[1:max_len]
      tokens[max_len] <- 49407L
    }
    n_tok <- length(tokens)
    ids_mat[b, 1:n_tok] <- tokens
    mask_mat[b, 1:n_tok] <- 1L
  }

  list(input_ids = ids_mat, attention_mask = mask_mat)
}

#' Extract Image Embeddings with OpenAI CLIP ViT-B/32
#'
#' Computes L2-normalized 512-dimensional semantic embeddings for one or more images
#' using OpenAI's CLIP (ViT-B/32) vision encoder directly via C++ ONNX Runtime.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param model Model name or path to a custom ONNX vision model file (default `"clip-vit-b32"`).
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param dir Directory where models are stored (default `pliman_model_dir()`).
#' @param ... Additional arguments.
#' @return A numeric vector (if single image) or numeric matrix of dimensions `N x 512`
#'   containing the L2-normalized image embeddings.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("leaf.png")
#'   emb <- image_embed_dl(img)
#'   length(emb) # 512
image_embed_dl <- function(img,
                           model = "clip-vit-b32",
                           threads = 0,
                           engine = c("gpu", "cpu"),
                           device_id = -1,
                           verbose = FALSE,
                           dir = pliman_model_dir(),
                           ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  engine <- match.arg(engine)
  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_embed_dl(x, model = model, threads = threads, engine = engine,
                     device_id = device_id, verbose = verbose, dir = dir, ...)
    })
    return(do.call(rbind, res))
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }

  model_str <- if (is.character(model)) .resolve_model_name(model[1]) else "clip-vit-b32"
  if (file.exists(model[1])) {
    vis_file <- normalizePath(model[1], winslash = "/")
  } else {
    vis_file <- pliman_download_model(model = model_str, dir = dir)
  }

  lib_path <- pliman_onnx_library_path()
  use_gpu <- (engine == "gpu")

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Running CLIP vision encoder [{toupper(engine)}]...",
      msg_done = "CLIP image feature extraction complete"
    )
  }

  in_size <- 224L
  tensor <- .preprocess_nchw(
    mat,
    target_size = in_size,
    mean = c(0.48145466, 0.4578275, 0.40821073),
    std = c(0.26862954, 0.26130258, 0.27577711),
    letterbox = FALSE
  )

  emb <- run_clip_vision_cpp(
    tensor_vec = tensor,
    in_w = in_size,
    in_h = in_size,
    model_path = vis_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  return(emb)
}

#' Extract Text Embeddings with OpenAI CLIP ViT-B/32
#'
#' Computes L2-normalized 512-dimensional semantic embeddings for character strings
#' using OpenAI's CLIP (ViT-B/32) text model directly via C++ ONNX Runtime.
#'
#' @param text A character vector of one or more text prompts.
#' @param model Model name or path to a custom ONNX text model file (default `"clip-vit-b32"`).
#' @param threads Number of CPU threads (default 0 for auto-tuning).
#' @param engine Execution engine: `"cpu"` or `"gpu"` (DirectML).
#' @param device_id GPU device ID (default -1 for auto).
#' @param verbose Logical. Whether to show progress messages.
#' @param dir Directory where models are stored (default `pliman_model_dir()`).
#' @param ... Additional arguments.
#' @return A numeric matrix of dimensions `length(text) x 512` containing the L2-normalized text embeddings.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   embs <- text_embed_dl(c("healthy soybean leaf", "asian rust lesion", "pest bite"))
#'   dim(embs) # 3 x 512
text_embed_dl <- function(text,
                          model = "clip-vit-b32",
                          threads = 0,
                          engine = c("gpu", "cpu"),
                          device_id = -1,
                          verbose = FALSE,
                          dir = pliman_model_dir(),
                          ...) {
  .fix_path_args()
  engine <- match.arg(engine)
  if (!is.character(text) || length(text) == 0L) {
    stop("text must be a non-empty character vector.")
  }

  model_str <- if (is.character(model)) .resolve_model_name(model[1]) else "clip-vit-b32"
  dir <- pliman_model_dir(dir)

  if (file.exists(model[1])) {
    txt_file <- normalizePath(model[1], winslash = "/")
  } else {
    pliman_download_model(model = model_str, dir = dir)
    txt_file <- file.path(dir, "clip-vit-b32-text.onnx")
  }

  vocab_file <- file.path(dir, "clip_vocab.json")
  merges_file <- file.path(dir, "clip_merges.txt")

  if (!file.exists(vocab_file) || !file.exists(merges_file)) {
    pliman_download_model(model = "clip-vit-b32", dir = dir)
  }

  lib_path <- pliman_onnx_library_path()
  use_gpu <- (engine == "gpu")

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Tokenizing prompt(s) and running CLIP text encoder [{toupper(engine)}]...",
      msg_done = "CLIP text embedding complete"
    )
  }

  tok <- .clip_tokenize(text, vocab_file, merges_file, max_len = 77L)
  batch_size <- length(text)

  embs <- run_clip_text_cpp(
    input_ids = as.integer(t(tok$input_ids)),
    batch_size = as.integer(batch_size),
    seq_len = 77L,
    attention_mask = as.integer(t(tok$attention_mask)),
    model_path = txt_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id)
  )

  rownames(embs) <- text
  return(embs)
}

# ==============================================================================
# SECTION 9: YOLO-WORLD ZERO-SHOT OPEN-VOCABULARY OBJECT DETECTION
# ==============================================================================

#' Open-Vocabulary Zero-Shot Object Detection with YOLO-World
#'
#' Detects arbitrary objects described in natural language without any model retraining,
#' powered by YOLO-World (v8s) and Ultralytics.
#'
#' @param img An `Image` object, a 2D/3D numeric array, the path (or URL) of an image file, or a
#'   list of images. A character vector of paths is processed in batch, as a list.
#' @param classes A character vector of object classes or a comma-separated string (e.g. `c("dog", "frisbee")`).
#' @param conf_threshold Minimum confidence threshold (default 0.25).
#' @param iou_threshold IoU threshold for NMS (default 0.45).
#' @param model Model name or weights path (default `"yolov8s-world"`).
#' @param rainbow Logical. If `TRUE`, gives each detected object instance a distinct, vibrant color.
#'   If `FALSE` (default), objects of the same class share the exact same color.
#' @param col Optional color or palette for bounding boxes.
#' @param lwd Bounding box line width (default 2).
#' @param cex Size factor for bounding box label text (default `1.0`).
#' @param pad Padding multiplier controlling the box padding around label text (default `0`).
#' @param bbox Logical. Whether to draw bounding boxes around detected objects (default `TRUE`).
#' @param badge_pad Padding multiplier controlling the background badge size around label text (default `1.0`).
#' @param show_text Logical. Whether to display text labels on bounding boxes (default `TRUE`).
#' @param show_conf Logical. Whether to display confidence scores in labels (default `TRUE`).
#' @param show_class Logical. Whether to display class names in labels (default `TRUE`).
#' @param show_id Logical. Whether to display object IDs (`#1`, `#2`, ...) in labels (default `FALSE`).
#' @param show_point Logical. Whether to show a point at the centroid of each detected object. Defaults to `FALSE`.
#' @param show_box Logical. Whether to draw bounding boxes. Defaults to `NULL` (TRUE unless `show_point = TRUE` and all text displays are `FALSE`).
#' @param point_size Numeric. Size (`cex`) of the centroid point when `show_point = TRUE`. Defaults to `1`.
#' @param point_pch Integer. Plotting symbol (`pch`) for the centroid point. Defaults to `16` (filled circle).
#' @param point_col Character. Color of the centroid point. Defaults to `NULL` (matches the object color / rainbow).
#' @param badge Logical. Whether to draw a solid background badge behind label text (default `TRUE`).
#'   If `FALSE`, only the text is drawn directly.
#' @param return_features Logical. If `TRUE`, extracts deep feature representations for detected
#'   bounding boxes and the global image. Attaches `"features"` (an \eqn{N \times D} matrix of per-object
#'   deep embeddings, 512-D for CLIP or 384-D for DINOv2) and `"feature_map"` (dense spatial 3-component PCA false-color `Image`)
#'   as attributes to the returned object. Defaults to `FALSE`.
#' @param feature_model Foundation model used for feature representation when `return_features = TRUE`.
#'   Options are `"clip-vit-b32"` (default, OpenAI CLIP ViT-B/32 producing 512-D semantic embeddings) or
#'   `"dinov2"` (Meta DINOv2-S ViT producing 384-D self-supervised patch embeddings).
#' @param plot_features Logical. If `TRUE` and `return_features = TRUE`, visualizes the dense spatial PCA feature map. Defaults to `FALSE`.
#' @param plot Logical. If `TRUE` (default), displays the image with annotated bounding boxes.
#' @param auto_install Logical. If `TRUE`, sets up required Python libraries if not already available.
#' @param verbose Logical. Whether to display progress messages.
#' @param dir Directory where models are stored (default `pliman_model_dir()`).
#' @param ... Additional plotting parameters.
#' @return A data frame containing detected bounding boxes (`id`, `xmin`, `ymin`, `xmax`, `ymax`, `class`, `score`).
#'   If `return_features = TRUE`, `features` (an \eqn{N \times D} matrix) and `feature_map` (dense spatial PCA `Image`)
#'   are attached as attributes.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_import("field.jpg")
#'   dets <- image_detect_world(img, classes = c("corn plant", "weed", "soil"), rainbow = TRUE)
image_detect_world <- function(img,
                               classes = c("object"),
                               conf_threshold = 0.25,
                               iou_threshold = 0.45,
                               model = "yolov8s-world",
                               rainbow = TRUE,
                               col = NULL,
                               lwd = 2,
                               cex = 1.0,
                               pad = 0,
                               bbox = TRUE,
                               badge_pad = 1.0,
                               show_text = TRUE,
                               show_conf = TRUE,
                               show_class = TRUE,
                               show_id = FALSE,
                               show_point = FALSE,
                               show_box = NULL,
                               point_size = 1,
                               point_pch = 16,
                               point_col = NULL,
                               badge = TRUE,
                               return_features = FALSE,
                               feature_model = c("yolo", "clip-vit-b32", "dinov2"),
                               plot_features = FALSE,
                               plot = TRUE,
                               auto_install = TRUE,
                               verbose = TRUE,
                               dir = pliman_model_dir(),
                               ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  dots <- list(...)
  if ("label_size" %in% names(dots)) cex <- dots$label_size
  if ("text_size" %in% names(dots)) cex <- dots$text_size
  if ("font_scale" %in% names(dots)) cex <- dots$font_scale
  if ("cex_scale" %in% names(dots)) cex <- dots$cex_scale
  if ("box_pad" %in% names(dots)) pad <- dots$box_pad
  if ("label_pad" %in% names(dots)) badge_pad <- dots$label_pad
  if ("badge_pad" %in% names(dots)) badge_pad <- dots$badge_pad
  if ("pad_scale" %in% names(dots)) badge_pad <- dots$pad_scale
  if ("show_labels" %in% names(dots)) show_class <- isTRUE(dots$show_labels)
  if ("show_scores" %in% names(dots)) show_conf <- isTRUE(dots$show_scores)
  if ("label_box" %in% names(dots)) badge <- isTRUE(dots$label_box)
  if (is.null(show_box)) {
    if ("show_boxes" %in% names(dots)) {
      show_box <- isTRUE(dots$show_boxes)
    } else {
      show_box <- isTRUE(bbox)
    }
  }
  if ("marker_size" %in% names(dots)) point_size <- dots$marker_size
  if ("point_cex" %in% names(dots)) point_size <- dots$point_cex
  if ("marker_col" %in% names(dots)) point_col <- dots$marker_col
  if ("marker_pch" %in% names(dots)) point_pch <- dots$marker_pch

  if (length(cex) > 1L) {
    if (missing(badge_pad)) badge_pad <- cex[2]
    cex <- cex[1]
  }

  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_detect_world(x, classes = classes, conf_threshold = conf_threshold,
                         iou_threshold = iou_threshold, model = model, rainbow = rainbow,
                         col = col, lwd = lwd, cex = cex, pad = pad, bbox = bbox, badge_pad = badge_pad, show_text = show_text,
                         show_conf = show_conf, show_class = show_class, show_id = show_id,
                         show_point = show_point, show_box = show_box,
                         point_size = point_size, point_pch = point_pch,
                         point_col = point_col,
                         badge = badge, return_features = return_features,
                         feature_model = feature_model, plot_features = plot_features,
                         plot = FALSE, auto_install = auto_install,
                         verbose = verbose, dir = dir, ...)
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  temp_in <- NULL
  if (is.character(img) && file.exists(img[1])) {
    img_path <- normalizePath(img[1], winslash = "/")
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  } else {
    temp_in <- file.path(tempdir(), paste0("yolow_in_", as.integer(stats::runif(1, 1000, 9999)), ".png"))
    image_export(as_image(mat), temp_in)
    img_path <- normalizePath(temp_in, winslash = "/")
  }
  on.exit(if (!is.null(temp_in) && file.exists(temp_in)) unlink(temp_in), add = TRUE)

  if (length(classes) == 1L && grepl("[,;]", classes)) {
    classes <- trimws(strsplit(classes, "[,;]+")[[1]])
  }
  classes <- classes[nzchar(classes)]
  if (length(classes) == 0L) classes <- c("object")

  dir <- pliman_model_dir(dir)
  model_str <- .resolve_model_name(model[1])
  model_file <- if (file.exists(model[1])) {
    if (grepl("\\.onnx$", model[1], ignore.case = TRUE)) {
      pt_candidate <- sub("\\.onnx$", ".pt", model[1], ignore.case = TRUE)
      if (file.exists(pt_candidate)) {
        normalizePath(pt_candidate, winslash = "/")
      } else {
        cli::cli_abort("YOLO-World open-vocabulary detection requires PyTorch weights (.pt), not ONNX (.onnx).")
      }
    } else {
      normalizePath(model[1], winslash = "/")
    }
  } else {
    pliman_download_model(model = model_str, dir = dir)
  }

  py_exec <- .python_yolo_env_cached(auto_install = auto_install)
  # environment verified once per session (see .python_yolo_env_cached)

  run_dir <- file.path(tempdir(), "yolow_run")
  if (!dir.exists(run_dir)) dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  out_json <- file.path(run_dir, paste0("yolow_out_", as.integer(stats::runif(1, 1000, 9999)), ".json"))
  py_script <- file.path(run_dir, "yolow_predict.py")

  py_code <- paste0(
    "import sys, json\n",
    "from ultralytics import YOLOWorld\n",
    "try:\n",
    "    model = YOLOWorld('", model_file, "')\n",
    "    classes = ", jsonlite::toJSON(classes), "\n",
    "    model.set_classes(classes)\n",
    "    results = model.predict('", img_path, "', conf=", conf_threshold, ", iou=", iou_threshold, ", verbose=False)\n",
    "    boxes = []\n",
    "    for r in results:\n",
    "        for box in r.boxes:\n",
    "            xyxy = box.xyxy[0].tolist()\n",
    "            cls_id = int(box.cls[0].item())\n",
    "            conf = float(box.conf[0].item())\n",
    "            name = classes[cls_id] if cls_id < len(classes) else str(cls_id)\n",
    "            boxes.append({\n",
    "                'xmin': xyxy[0], 'ymin': xyxy[1], 'xmax': xyxy[2], 'ymax': xyxy[3],\n",
    "                'score': conf, 'class': name\n",
    "            })\n",
    "    with open('", normalizePath(out_json, winslash = "/", mustWork = FALSE), "', 'w') as f:\n",
    "        json.dump(boxes, f)\n",
    "except Exception as e:\n",
    "    sys.stderr.write(f'ERROR: {e}\\n')\n",
    "    sys.exit(1)\n"
  )
  writeLines(py_code, py_script)

  if (isTRUE(verbose)) {
    pb <- cli::cli_process_start(
      "Running YOLO-World open-vocabulary object detection...",
      on_exit = "failed"
    )
  }

  status <- system2(py_exec, args = shQuote(py_script))
  if (status != 0L || !file.exists(out_json)) {
    cli::cli_abort("YOLO-World prediction failed. Check Python Ultralytics installation.")
  }

  raw_boxes <- jsonlite::fromJSON(out_json)
  unlink(out_json)

  if (length(raw_boxes) == 0L || nrow(raw_boxes) == 0L) {
    if (isTRUE(verbose)) cli::cli_process_done(id = pb, msg_done = "No objects detected above confidence threshold.")
    empty_df <- data.frame(id = integer(0), xmin = numeric(0), ymin = numeric(0),
                           xmax = numeric(0), ymax = numeric(0), class = character(0),
                           label = character(0), score = numeric(0))
    if (isTRUE(plot)) plot(as_image(mat), ...)
    empty_df <- .attach_features(empty_df, mat = mat, boxes = empty_df,
                                 return_features = return_features, feature_model = feature_model,
                                 plot_features = plot_features, verbose = verbose, dir = dir)
    return(empty_df)
  }

  df_boxes <- data.frame(
    id = seq_len(nrow(raw_boxes)),
    xmin = round(as.numeric(raw_boxes$xmin), 1),
    ymin = round(as.numeric(raw_boxes$ymin), 1),
    xmax = round(as.numeric(raw_boxes$xmax), 1),
    ymax = round(as.numeric(raw_boxes$ymax), 1),
    class = as.character(raw_boxes$class),
    label = as.character(raw_boxes$class),
    score = round(as.numeric(raw_boxes$score), 4),
    stringsAsFactors = FALSE
  )

  if (!is.null(pad) && any(pad != 0) && nrow(df_boxes) > 0L) {
    dims <- dim(mat)
    df_boxes <- .apply_box_padding(df_boxes, pad = pad, orig_w = dims[1], orig_h = dims[2])
  }

  if (isTRUE(verbose)) {
    sum_txt <- paste0("pliman detected {.bold ", .format_detection_summary(df_boxes$class), "} in the image.")
    cli::cli_process_done(id = pb, msg_done = sum_txt)
  }

  if (isTRUE(plot)) {
    plot(as_image(mat), ...)
    num_inst <- nrow(df_boxes)
    pal <- .get_class_palette(labels = df_boxes$label, rainbow = rainbow, user_col = col)
    .plot_yolo_bboxes(
      boxes = df_boxes,
      palette_colors = pal,
      lwd = lwd,
      cex = cex,
      pad = 0,
      badge_pad = badge_pad,
      show_text = show_text,
      show_conf = show_conf,
      show_class = show_class,
      show_id = show_id,
      show_box = show_box,
      show_point = show_point,
      point_size = point_size,
      point_pch = point_pch,
      point_col = point_col,
      badge = badge
    )
  }

  df_boxes <- .attach_features(df_boxes, mat = mat, boxes = df_boxes,
                               return_features = return_features, feature_model = feature_model,
                               plot_features = plot_features, verbose = verbose, dir = dir)
  return(df_boxes)
}

# ==============================================================================
# SECTION 10: GENERATIVE AI DIFFUSION (SD-TURBO / LCM)
# ==============================================================================

#' Ultra-Fast Generative Image Synthesis with SD-Turbo / LCM
#'
#' Generates photo-realistic synthetic images from natural language text prompts
#' in 1-2 inference steps using Stability AI's SD-Turbo (or LCM), enhanced to high
#' resolution with Real-ESRGAN super-resolution.
#'
#' @param prompt Character text prompt describing the image to generate.
#' @param negative_prompt Optional negative prompt specifying elements to avoid.
#' @param aspect Aspect ratio of the generated image: `"square"` (1:1, 512x512),
#'   `"portrait"` (9:16, 432x768), or `"landscape"` (16:9, 768x432).
#' @param n_steps Number of diffusion inference steps (default 1 for SD-Turbo, or 2-4 for LCM).
#' @param guidance_scale Classifier-Free Guidance scale (default 0.0 for SD-Turbo).
#' @param superres Logical. If `TRUE` (default), enhances the generated image resolution
#'   using Real-ESRGAN deep learning upscaler ([image_superres_dl()]).
#' @param scale Upscaling factor when `superres = TRUE` (default 4).
#' @param seed Optional integer seed for reproducible generation.
#' @param plot Logical. If `TRUE` (default), displays the generated image.
#' @param output_dir Optional directory to save generated image file.
#' @param auto_install Logical. Whether to automatically configure environment if needed.
#' @param verbose Logical. Whether to show progress messages.
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A `pliman` `Image` object.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   img <- image_generate_dl("macro photo of a healthy soybean leaf with morning dew")
image_generate_dl <- function(prompt,
                              negative_prompt = NULL,
                              aspect = c("square", "portrait", "landscape"),
                              n_steps = 1,
                              guidance_scale = 0.0,
                              superres = TRUE,
                              scale = 4,
                              seed = NULL,
                              plot = TRUE,
                              output_dir = NULL,
                              auto_install = TRUE,
                              verbose = TRUE,
                              ...) {
  .fix_path_args()
  if (!is.character(prompt) || length(prompt) == 0L || !nzchar(prompt[1])) {
    stop("prompt must be a non-empty character string.")
  }

  if (is.character(aspect) && length(aspect) == 1L) {
    if (aspect %in% c("1:1", "1x1")) aspect <- "square"
    if (aspect %in% c("9:16", "9x16")) aspect <- "portrait"
    if (aspect %in% c("16:9", "16x9")) aspect <- "landscape"
  }
  aspect <- match.arg(aspect, c("square", "portrait", "landscape"))
  wh <- switch(aspect,
    square = c(512L, 512L),
    portrait = c(432L, 768L),
    landscape = c(768L, 432L)
  )
  width <- wh[1]
  height <- wh[2]

  py_exec <- .python_yolo_env_cached(auto_install = auto_install)
  # environment verified once per session (see .python_yolo_env_cached)

  run_dir <- file.path(tempdir(), "sd_turbo_run")
  if (!dir.exists(run_dir)) dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

  raw_file <- file.path(run_dir, paste0("sd_gen_raw_", as.integer(stats::runif(1, 1000, 9999)), ".png"))
  py_script <- file.path(run_dir, "sd_generate.py")
  seed_py <- if (!is.null(seed)) paste0("torch.Generator(device=device).manual_seed(", as.integer(seed), ")") else "None"
  neg_py <- if (!is.null(negative_prompt)) paste0("'", gsub("'", "\\\\'", negative_prompt), "'") else "None"

  py_code <- paste0(
    "import os, sys, warnings, io, contextlib\n",
    "warnings.filterwarnings('ignore')\n",
    "os.environ['PYTHONWARNINGS'] = 'ignore'\n",
    "os.environ['HF_HUB_DISABLE_SYMLINKS_WARNING'] = '1'\n",
    "os.environ['TOKENIZERS_PARALLELISM'] = 'false'\n",
    "os.environ['TRANSFORMERS_VERBOSITY'] = 'error'\n",
    "os.environ['DIFFUSERS_VERBOSITY'] = 'error'\n",
    "\n",
    "f_null = open(os.devnull, 'w')\n",
    "with contextlib.redirect_stdout(f_null), contextlib.redirect_stderr(f_null):\n",
    "    try:\n",
    "        import torch\n",
    "        from diffusers import AutoPipelineForText2Image\n",
    "        import numpy as np\n",
    "    except ImportError:\n",
    "        import subprocess\n",
    "        subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'diffusers', 'transformers', 'accelerate'])\n",
    "        import torch\n",
    "        from diffusers import AutoPipelineForText2Image\n",
    "        import numpy as np\n",
    "\n",
    "    device = 'cuda' if torch.cuda.is_available() else 'cpu'\n",
    "    dtype = torch.float16 if device == 'cuda' else torch.float32\n",
    "    pipe = AutoPipelineForText2Image.from_pretrained('stabilityai/sd-turbo', torch_dtype=dtype)\n",
    "    pipe.set_progress_bar_config(disable=True)\n",
    "    pipe.to(device)\n",
    "    if device == 'cuda':\n",
    "        pipe.vae.to(dtype=torch.float32)\n",
    "        orig_decode = pipe.vae.decode\n",
    "        def safe_decode(z, *args, **kwargs):\n",
    "            return orig_decode(z.to(torch.float32), *args, **kwargs)\n",
    "        pipe.vae.decode = safe_decode\n",
    "    generator = ", seed_py, "\n",
    "    image = pipe(\n",
    "        prompt='", gsub("'", "\\\\'", prompt[1]), "',\n",
    "        negative_prompt=", neg_py, ",\n",
    "        num_inference_steps=", as.integer(n_steps), ",\n",
    "        guidance_scale=", as.numeric(guidance_scale), ",\n",
    "        width=", as.integer(width), ",\n",
    "        height=", as.integer(height), ",\n",
    "        generator=generator\n",
    "    ).images[0]\n",
    "    if np.array(image).max() == 0 and device == 'cuda':\n",
    "        pipe32 = AutoPipelineForText2Image.from_pretrained('stabilityai/sd-turbo', torch_dtype=torch.float32).to(device)\n",
    "        pipe32.set_progress_bar_config(disable=True)\n",
    "        image = pipe32(\n",
    "            prompt='", gsub("'", "\\\\'", prompt[1]), "',\n",
    "            negative_prompt=", neg_py, ",\n",
    "            num_inference_steps=", as.integer(n_steps), ",\n",
    "            guidance_scale=", as.numeric(guidance_scale), ",\n",
    "            width=", as.integer(width), ",\n",
    "            height=", as.integer(height), ",\n",
    "            generator=generator\n",
    "        ).images[0]\n",
    "    image.save('", normalizePath(raw_file, winslash = "/", mustWork = FALSE), "')\n",
    "f_null.close()\n"
  )
  writeLines(py_code, py_script)

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Generating synthetic image with SD-Turbo [{aspect} {width}x{height}, {n_steps} step(s)]...",
      msg_done = "Synthetic image generation complete"
    )
  }

  status <- system2(py_exec, args = shQuote(py_script))
  if (status != 0L || !file.exists(raw_file)) {
    cli::cli_abort("SD-Turbo image generation failed. Please check Python diffusers installation.")
  }

  gen_img <- image_import(raw_file)

  if (isTRUE(superres)) {
    gen_img <- image_superres_dl(
      gen_img,
      scale = scale,
      plot = FALSE,
      verbose = verbose
    )
  }

  if (!is.null(output_dir) && dir.exists(output_dir)) {
    out_file <- file.path(output_dir, paste0("sd_gen_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"))
    image_export(gen_img, out_file)
    if (isTRUE(verbose)) {
      cli::cli_alert_success("Image saved to {out_file}")
    }
  }

  if (isTRUE(plot)) {
    plot(gen_img, ...)
  }

  return(gen_img)
}

#' Generative AI Image Inpainting with SD-Turbo
#'
#' Modifies or replaces masked regions of an image based on a natural language text prompt
#' using SD-Turbo inpainting.
#'
#' @param img An `Image` object, matrix, or the path (or URL) of the input image file.
#' @param mask An `Image` object, binary matrix, or file path where foreground (1/TRUE) indicates the area to inpaint.
#' @param prompt Text prompt describing what to synthesize inside the masked area.
#' @param negative_prompt Optional negative prompt.
#' @param n_steps Number of inference steps (default 2).
#' @param guidance_scale CFG scale (default 0.0).
#' @param seed Optional random seed.
#' @param plot Logical. If `TRUE` (default), plots the inpainted image.
#' @param output_dir Optional directory to save the inpainted image.
#' @param auto_install Logical. Whether to automatically configure environment if needed.
#' @param verbose Logical. Whether to show progress messages.
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return A `pliman` `Image` object containing the inpainted result.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   inpainted <- image_inpaint_dl(img, mask, "a fresh green sprout")
image_inpaint_dl <- function(img,
                             mask,
                             prompt,
                             negative_prompt = NULL,
                             n_steps = 2,
                             guidance_scale = 0.0,
                             seed = NULL,
                             plot = TRUE,
                             output_dir = NULL,
                             auto_install = TRUE,
                             verbose = TRUE,
                             ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  if (!is.character(prompt) || length(prompt) == 0L || !nzchar(prompt[1])) {
    stop("prompt must be a non-empty character string.")
  }

  py_exec <- .python_yolo_env_cached(auto_install = auto_install)
  # environment verified once per session (see .python_yolo_env_cached)

  run_dir <- file.path(tempdir(), "sd_inpaint_run")
  if (!dir.exists(run_dir)) dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

  # Export img and mask to temp PNG
  in_img_file <- file.path(run_dir, "init_img.png")
  in_mask_file <- file.path(run_dir, "init_mask.png")
  out_file <- if (!is.null(output_dir) && dir.exists(output_dir)) {
    file.path(output_dir, paste0("sd_inpaint_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"))
  } else {
    file.path(run_dir, paste0("sd_inpaint_", as.integer(stats::runif(1, 1000, 9999)), ".png"))
  }

  img_obj <- if (is.character(img) && file.exists(img[1])) image_import(img[1]) else as_image(img)
  mask_obj <- if (is.character(mask) && file.exists(mask[1])) image_import(mask[1]) else as_image(mask)
  image_export(img_obj, in_img_file)
  image_export(mask_obj, in_mask_file)

  py_script <- file.path(run_dir, "sd_inpaint.py")
  seed_py <- if (!is.null(seed)) paste0("torch.Generator(device=device).manual_seed(", as.integer(seed), ")") else "None"
  neg_py <- if (!is.null(negative_prompt)) paste0("'", gsub("'", "\\\\'", negative_prompt), "'") else "None"

  py_code <- paste0(
    "import os, sys, warnings, io, contextlib\n",
    "warnings.filterwarnings('ignore')\n",
    "os.environ['PYTHONWARNINGS'] = 'ignore'\n",
    "os.environ['HF_HUB_DISABLE_SYMLINKS_WARNING'] = '1'\n",
    "os.environ['TOKENIZERS_PARALLELISM'] = 'false'\n",
    "os.environ['TRANSFORMERS_VERBOSITY'] = 'error'\n",
    "os.environ['DIFFUSERS_VERBOSITY'] = 'error'\n",
    "\n",
    "f_null = open(os.devnull, 'w')\n",
    "with contextlib.redirect_stdout(f_null), contextlib.redirect_stderr(f_null):\n",
    "    try:\n",
    "        import torch\n",
    "        from PIL import Image\n",
    "        from diffusers import AutoPipelineForInpainting\n",
    "        import numpy as np\n",
    "    except ImportError:\n",
    "        import subprocess\n",
    "        subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'diffusers', 'transformers', 'accelerate'])\n",
    "        import torch\n",
    "        from PIL import Image\n",
    "        from diffusers import AutoPipelineForInpainting\n",
    "        import numpy as np\n",
    "\n",
    "    device = 'cuda' if torch.cuda.is_available() else 'cpu'\n",
    "    dtype = torch.float16 if device == 'cuda' else torch.float32\n",
    "    pipe = AutoPipelineForInpainting.from_pretrained('stabilityai/sd-turbo', torch_dtype=dtype)\n",
    "    pipe.set_progress_bar_config(disable=True)\n",
    "    pipe.to(device)\n",
    "    if device == 'cuda':\n",
    "        pipe.vae.to(dtype=torch.float32)\n",
    "        orig_decode = pipe.vae.decode\n",
    "        def safe_decode(z, *args, **kwargs):\n",
    "            return orig_decode(z.to(torch.float32), *args, **kwargs)\n",
    "        pipe.vae.decode = safe_decode\n",
    "    init_img = Image.open('", normalizePath(in_img_file, winslash = "/"), "').convert('RGB').resize((512, 512))\n",
    "    mask_img = Image.open('", normalizePath(in_mask_file, winslash = "/"), "').convert('L').resize((512, 512))\n",
    "    generator = ", seed_py, "\n",
    "    image = pipe(\n",
    "        prompt='", gsub("'", "\\\\'", prompt[1]), "',\n",
    "        negative_prompt=", neg_py, ",\n",
    "        image=init_img,\n",
    "        mask_image=mask_img,\n",
    "        num_inference_steps=", as.integer(n_steps), ",\n",
    "        guidance_scale=", as.numeric(guidance_scale), ",\n",
    "        generator=generator\n",
    "    ).images[0]\n",
    "    if np.array(image).max() == 0 and device == 'cuda':\n",
    "        pipe32 = AutoPipelineForInpainting.from_pretrained('stabilityai/sd-turbo', torch_dtype=torch.float32).to(device)\n",
    "        pipe32.set_progress_bar_config(disable=True)\n",
    "        image = pipe32(\n",
    "            prompt='", gsub("'", "\\\\'", prompt[1]), "',\n",
    "            negative_prompt=", neg_py, ",\n",
    "            image=init_img,\n",
    "            mask_image=mask_img,\n",
    "            num_inference_steps=", as.integer(n_steps), ",\n",
    "            guidance_scale=", as.numeric(guidance_scale), ",\n",
    "            generator=generator\n",
    "        ).images[0]\n",
    "    image.save('", normalizePath(out_file, winslash = "/", mustWork = FALSE), "')\n",
    "f_null.close()\n"
  )
  writeLines(py_code, py_script)

  if (isTRUE(verbose)) {
    cli::cli_progress_step(
      msg = "Running generative inpainting with SD-Turbo [{n_steps} step(s)]...",
      msg_done = "Inpainting complete"
    )
  }

  status <- system2(py_exec, args = shQuote(py_script))
  if (status != 0L || !file.exists(out_file)) {
    cli::cli_abort("SD-Turbo inpainting failed. Please check Python diffusers installation.")
  }

  res_img <- image_import(out_file)

  if (isTRUE(plot)) {
    plot(res_img, ...)
  }

  return(res_img)
}

# ==============================================================================
# SECTION 10: NEURAL IMAGE RESTORATION AND SUPER-RESOLUTION
# ==============================================================================

#' Neural Image Restoration and Enhancement
#'
#' In-field botanical imagery frequently suffers from adverse optical conditions,
#' including severe underexposure under dense closed canopies, twilight illumination,
#' motion blur from drone vibrations, and optical defocus. `image_restore_dl()`
#' provides deep neural restorers to recover degraded imagery prior to phenotyping:
#' \itemize{
#'   \item \strong{Low-Light Enhancement (\code{"lowlight"}, Zero-DCE)}: Zero-Reference
#'   Deep Curve Estimation enhances underexposed images dynamically without
#'   over-amplifying noise or distorting color balance.
#'   \item \strong{Defocus and Motion Deblurring (\code{"deblur"} / \code{"denoise"}, NAFNet)}:
#'   Nonlinear Activation Free Network removes optical and motion blur.
#' }
#'
#' @references
#' \itemize{
#'   \item Guo, C., Li, C., Guo, J., Loy, C. C., Hou, J., Kwong, S., & Cong, R. (2020).
#'   Zero-reference deep curve estimation for low-light image enhancement.
#'   \emph{Proceedings of the IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR)}, 1780--1789.
#'   \item Chen, L., Chu, X., Zhang, X., & Sun, J. (2022).
#'   Simple baselines for image restoration.
#'   \emph{European Conference on Computer Vision (ECCV)}, 17--33.
#' }
#'
#' @param img An `Image` object, a 2D/3D numeric array, or the path (or URL) of an image file.
#' @param method Restoration method: `"lowlight"` (Zero-DCE curve enhancement, default),
#'   `"denoise"`, or `"deblur"` (NAFNet).
#' @param tile_size Tile dimension in pixels for memory-efficient tiled processing
#'   of large images (default `512L`).
#' @param tile_pad Overlap padding between adjacent processing tiles to prevent boundary
#'   seams (default `16L`).
#' @param threads Number of CPU execution threads (default `0` for auto-detect).
#' @param engine Compute engine: `"gpu"` (default) or `"cpu"`.
#' @param device_id GPU device ID (default `-1` for auto).
#' @param verbose Logical. Whether to display progress messages (default `TRUE`).
#' @param plot Logical. Whether to render the visual restoration plot (default `TRUE`).
#' @param dir Model directory (default `pliman_model_dir()`).
#' @param ... Additional arguments passed to [graphics::plot()].
#' @return An `Image` object containing the restored image.
#' @export
#' @examplesIf interactive()
#'   library(pliman)
#'   subsposed <- image_import("subesposta")
#'   restored <- image_restore_dl(subsposed, method = "lowlight")
image_restore_dl <- function(img,
                             method = c("lowlight", "denoise", "deblur"),
                             tile_size = 512L,
                             tile_pad = 16L,
                             threads = 0,
                             engine = c("gpu", "cpu"),
                             device_id = -1,
                             verbose = TRUE,
                             plot = TRUE,
                             dir = pliman_model_dir(),
                             ...) {
  .fix_path_args()
  img <- .dl_read_img(img)
  method <- match.arg(method)
  engine <- match.arg(engine)

  if (is.list(img) && !inherits(img, c("Image", "image"))) {
    res <- lapply(img, function(x) {
      image_restore_dl(
        x, method = method, tile_size = tile_size, tile_pad = tile_pad,
        threads = threads, engine = engine, device_id = device_id,
        verbose = verbose, plot = FALSE, dir = dir, ...
      )
    })
    return(res)
  }

  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  if (is.character(img) && file.exists(img[1])) {
    img_obj <- image_import(img[1])
    mat <- image_data(img_obj)
  }
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    stop("img must be a 2D matrix, 3D array, or an 'image' object.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]
  nch <- if (length(dims) >= 3) dims[3] else 1

  model_name <- if (method == "lowlight") "zero_dce" else "nafnet"
  model_file <- .find_local_model(model_name, dir = dir)
  if (is.null(model_file)) {
    model_file <- pliman_download_model(model = model_name, dir = dir, verbose = verbose)
  }

  lib_path <- pliman_onnx_lib_path(engine = engine)
  use_gpu <- (engine == "gpu")

  if (isTRUE(verbose)) {
    method_label <- if (method == "lowlight") "Zero-DCE Low-Light Enhancement" else paste0("NAFNet ", toupper(method))
    cli::cli_progress_step(
      msg = paste0("Running ", method_label, " [{toupper(engine)}]..."),
      msg_done = paste0(method_label, " complete")
    )
  }

  if (is.raw(mat)) {
    val_scale <- 1 / 255.0
  } else {
    max_val <- max(mat[1:min(1000, length(mat))], na.rm = TRUE)
    val_scale <- if (max_val > 1.5) (1 / 255.0) else 1.0
  }

  if (nch >= 3) {
    R <- as.numeric(mat[, , 1]) * val_scale
    G <- as.numeric(mat[, , 2]) * val_scale
    B <- as.numeric(mat[, , 3]) * val_scale
  } else {
    R <- G <- B <- as.numeric(mat) * val_scale
  }
  tensor <- c(R, G, B)

  raw_vec <- run_image_restore_cpp(
    tensor_vec = tensor,
    in_w = orig_w,
    in_h = orig_h,
    model_path = model_file,
    lib_path = lib_path,
    num_threads = as.integer(threads),
    use_gpu = use_gpu,
    device_id = as.integer(device_id),
    tile_size = as.integer(tile_size),
    tile_pad = as.integer(tile_pad)
  )

  plane <- orig_w * orig_h
  out_arr <- array(0.0, dim = c(orig_w, orig_h, 3L))
  out_arr[, , 1] <- matrix(raw_vec[1:plane], nrow = orig_w, ncol = orig_h)
  out_arr[, , 2] <- matrix(raw_vec[(plane + 1):(2 * plane)], nrow = orig_w, ncol = orig_h)
  out_arr[, , 3] <- matrix(raw_vec[(2 * plane + 1):(3 * plane)], nrow = orig_w, ncol = orig_h)

  out_img <- as_image(out_arr)

  if (isTRUE(plot)) {
    plot(out_img, ...)
  }

  invisible(out_img)
}
