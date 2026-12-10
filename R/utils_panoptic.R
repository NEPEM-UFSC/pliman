# Panoptic segmentation (Mask2Former / MaskFormer "mask classification" models)
#
# Inference and the panoptic merge run in C++ (run_panoptic_cpp(), src/onnx_inference.cpp);
# the ONNX files are produced by inst/python/export_panoptic_onnx.py, which embeds the class
# names (`names`), the thing classes (`thing_ids`) and the input size (`imgsz`) as metadata.

# Contiguous ids of the "thing" classes, read from the ONNX metadata (`thing_ids [..]`).
# Falls back to the COCO-panoptic convention (80 things first) for 133-class models.
.get_onnx_thing_ids <- function(model_file, n_classes = NULL) {
  res <- tryCatch({
    sz <- as.numeric(file.size(model_file)[1])
    cache_key <- paste0("thing_ids::", model_file, "::", sz)
    if (exists(cache_key, envir = .onnx_meta_cache, inherits = FALSE)) {
      get(cache_key, envir = .onnx_meta_cache, inherits = FALSE)
    } else {
      read_sz <- as.integer(min(sz, 262144L))
      con <- file(model_file, "rb")
      on.exit(close(con), add = TRUE)
      seek(con, as.integer(max(0, sz - read_sz)))
      chunk <- readBin(con, "raw", n = read_sz)
      txt <- rawToChar(chunk[chunk >= 32 & chunk <= 126])
      m <- regmatches(txt, regexec("thing_ids[^\\[]*\\[([0-9 ,]*)\\]", txt))[[1]]
      out <- if (length(m) >= 2) {
        v <- trimws(strsplit(m[2], ",")[[1]])
        as.integer(v[nzchar(v)])
      } else {
        NULL
      }
      assign(cache_key, out, envir = .onnx_meta_cache)
      out
    }
  }, error = function(e) NULL)
  if (is.null(res) && identical(as.integer(n_classes), 133L)) res <- 0:79
  if (is.null(res)) res <- integer(0)
  res
}

# Canonical CLIP token ids of the OneFormer task prompt "the task is <task>"
# (tokenizer openai/clip-vit-large-patch14). Fed to models that declare a
# `task_tokens` input such as the NVIDIA TAO OneFormer export.
.clip_task_tokens <- function(task = c("panoptic", "semantic", "instance")) {
  task <- match.arg(task)
  ids <- switch(
    task,
    panoptic = c(49406, 518, 10549, 533, 1072, 24755, 49407),
    semantic = c(49406, 518, 10549, 533, 29119, 1550, 49407),
    instance = c(49406, 518, 10549, 533, 34572, 49407)
  )
  as.numeric(c(ids, rep(49407, 77 - length(ids))))
}

# Pure decision, kept separate from the filesystem probes so it can be unit-tested
# on machines with either runtime (or none) installed.
.onnx_engine_choice <- function(engine = c("gpu", "cpu"), gpu_available, cpu_available) {
  engine <- match.arg(engine)
  if (engine == "gpu") {
    if (isTRUE(gpu_available)) return(list(engine = "gpu", fallback = FALSE))
    if (isTRUE(cpu_available)) return(list(engine = "cpu", fallback = TRUE))
  } else if (isTRUE(cpu_available)) {
    return(list(engine = "cpu", fallback = FALSE))
  }
  cli::cli_abort(c(
    "No ONNX Runtime library was found for engine {.val {engine}}.",
    "i" = "Run {.code onnx_install()} (or {.code onnx_install(engine = 'cpu')}) first."
  ))
}

# Resolve the requested engine to an installed library. A CPU runtime is enough for
# `engine = "gpu"`: it falls back with a warning instead of failing later with an
# opaque Rcpp "single string value" error when lib_path is NULL.
.resolve_onnx_engine <- function(engine = c("gpu", "cpu"), verbose = TRUE) {
  probe <- function(which) {
    p <- tryCatch(pliman_onnx_library_path(engine = which), error = function(e) NULL)
    if (is.null(p) || length(p) == 0L || is.na(p) || !nzchar(p) || !file.exists(p)) return(NULL)
    p
  }
  gpu_lib <- probe("gpu")
  cpu_lib <- probe("cpu")
  choice <- .onnx_engine_choice(engine, !is.null(gpu_lib), !is.null(cpu_lib))
  if (isTRUE(choice$fallback) && isTRUE(verbose)) {
    cli::cli_alert_warning(c(
      "ONNX Runtime GPU library not found: running the panoptic model on the CPU.",
      "i" = "Install it with {.code onnx_install(engine = 'gpu')} to use the GPU."
    ))
  }
  list(engine = choice$engine,
       lib_path = if (choice$engine == "gpu") gpu_lib else cpu_lib)
}

# Input inventory of the model. Returns `list(io, error)`: `io` is NULL when the graph
# cannot be inspected (no runtime, unreadable graph), and `error` keeps the reason so the
# caller can explain it instead of letting the run fail with a bare ORT message.
.panoptic_model_inputs <- function(model_file, lib_path, threads, use_gpu, device_id) {
  err <- NULL
  io <- tryCatch(
    get_onnx_model_inputs_cpp(model_file, lib_path, as.integer(threads),
                              isTRUE(use_gpu), as.integer(device_id)),
    error = function(e) {
      err <<- conditionMessage(e)
      NULL
    }
  )
  list(io = io, error = err)
}

# A graph that only TensorRT can run (TAO "deployable" artifacts embed nvidia::* plugin
# ops) fails while the session is created. Detect it so the message points at the cause
# instead of the op name, since no ONNX Runtime build can execute those nodes.
.panoptic_plugin_error <- function(error) {
  if (is.null(error) || !nzchar(error)) return(FALSE)
  grepl("is not a registered function/op|nvidia:[A-Za-z_]|TensorRT|plugin", error,
        ignore.case = TRUE)
}

# Build the `extra_inputs` list handed to run_panoptic_cpp(). Known multi-input
# models (OneFormer `task_tokens`) are filled from `task`/`task_tokens`; any other
# input must come from `extra_inputs`, otherwise a clear error is raised here
# instead of ONNX Runtime's "Missing Input" after a full model load.
.panoptic_extra_inputs <- function(io, task = NULL, task_tokens = NULL,
                                   extra_inputs = NULL, verbose = TRUE) {
  extra <- list()
  if (!is.null(extra_inputs)) {
    if (is.null(names(extra_inputs)) || any(!nzchar(names(extra_inputs)))) {
      cli::cli_abort("{.arg extra_inputs} must be a named list: names are ONNX input names.")
    }
    extra <- lapply(extra_inputs, function(v) {
      list(values = as.numeric(v),
           dims = if (!is.null(dim(v))) as.integer(dim(v)) else NULL)
    })
  }
  if (is.null(io) || is.null(io$names)) return(extra)

  needed <- as.character(io$extra_inputs)
  if (length(needed) == 0L) {
    if ((!is.null(task) || !is.null(task_tokens) || length(extra) > 0L) && isTRUE(verbose)) {
      cli::cli_alert_info("The model has a single input: {.arg task}/{.arg extra_inputs} were ignored.")
    }
    return(list())
  }

  unknown <- setdiff(names(extra), as.character(io$names))
  if (length(unknown) > 0L) {
    cli::cli_abort(c(
      "Unknown name{?s} in {.arg extra_inputs}: {.val {unknown}}.",
      "i" = "The model declares the input{?s} {.val {as.character(io$names)}}."
    ))
  }

  if ("task_tokens" %in% needed) {
    tt <- if (!is.null(task_tokens)) {
      as.numeric(task_tokens)
    } else if (!is.null(extra$task_tokens)) {
      extra$task_tokens$values
    } else {
      .clip_task_tokens(task %||% "panoptic")
    }
    expected <- io$dims[[match("task_tokens", io$names)]]
    dims <- if (length(expected) > 0L) as.integer(expected) else NULL
    # Exported models often declare a dynamic batch dimension, e.g. (-1, 77).
    if (!is.null(dims) && any(dims <= 0)) {
      known <- prod(dims[dims > 0])
      if (known > 0 && length(tt) %% known == 0) {
        dims[dims <= 0] <- length(tt) / known
        dims <- as.integer(dims)
      } else {
        dims <- NULL
      }
    }
    n_expected <- if (!is.null(dims)) prod(dims) else NA_real_
    if (!is.na(n_expected) && length(tt) != n_expected) {
      cli::cli_abort(c(
        "The model expects {n_expected} values in {.val task_tokens}, but {length(tt)} were built.",
        "i" = "Pass {.arg task_tokens} with one CLIP token id per position (77 for OneFormer)."
      ))
    }
    if (is.null(task_tokens) && is.null(task) && is.null(extra$task_tokens) && isTRUE(verbose)) {
      cli::cli_alert_info("No {.arg task} given: using {.val panoptic} for the task token.")
    }
    extra$task_tokens <- list(values = tt, dims = dims)
    needed <- setdiff(needed, "task_tokens")
  }

  missing <- setdiff(needed, names(extra))
  if (length(missing) > 0L) {
    cli::cli_abort(c(
      "The panoptic model expects additional input{?s}: {.val {missing}}.",
      "x" = "No values were supplied, so inference would fail with a raw ONNX Runtime error.",
      "i" = "Pass {.code extra_inputs = list({missing[1]} = ...)} with one value per element."
    ))
  }
  extra
}

# Canonical pixel statistics of the panoptic/mask-classification exports
# (Mask2Former, MaskFormer, OneFormer, SegFormer): RGB, ImageNet mean/std, 0-1 range.
.panoptic_preprocess <- function(preprocess = NULL) {
  cfg <- list(mean = c(0.485, 0.456, 0.406),
              std = c(0.229, 0.224, 0.225),
              scale = NULL,
              rgb = TRUE,
              pad = getOption("pliman.panoptic_pad", "top-left"))
  if (is.null(preprocess)) return(cfg)
  if (!is.list(preprocess)) {
    cli::cli_abort("{.arg preprocess} must be a list (see {.code ?image_panoptic_dl}).")
  }
  known <- c("mean", "std", "scale", "rgb", "pad")
  unknown <- setdiff(names(preprocess), known)
  if (length(unknown) > 0L) {
    cli::cli_abort(c("Unknown field{?s} in {.arg preprocess}: {.val {unknown}}.",
                     "i" = "Known fields: {.val {known}}."))
  }
  if (!is.null(preprocess$mean)) cfg$mean <- as.numeric(preprocess$mean)
  if (!is.null(preprocess$std)) cfg$std <- as.numeric(preprocess$std)
  if (!is.null(preprocess$scale)) cfg$scale <- as.numeric(preprocess$scale)
  if (!is.null(preprocess$rgb)) cfg$rgb <- isTRUE(preprocess$rgb)
  if (!is.null(preprocess$pad)) cfg$pad <- match.arg(preprocess$pad, c("top-left", "center"))
  if (length(cfg$mean) != 3L || length(cfg$std) != 3L || any(!is.finite(cfg$mean)) ||
      any(!is.finite(cfg$std)) || any(cfg$std <= 0)) {
    cli::cli_abort("{.code preprocess$mean} and {.code preprocess$std} must be 3 finite values (std > 0).")
  }
  cfg
}

# Input geometry of the image tensor: the graph's fixed W/H win (a model exported at
# 960x544 cannot receive 1024x1024), then an explicit `imgsz`, then the `imgsz`
# metadata, then the graph's dynamic hint, then 1024.
.panoptic_image_shape <- function(io = NULL, imgsz = NULL, model_file = NULL) {
  graph <- if (!is.null(io) && length(io$image_dims) == 4L) as.integer(io$image_dims) else NULL
  if (!is.null(imgsz)) {
    if (!is.numeric(imgsz) || anyNA(imgsz) || length(imgsz) == 0L) {
      cli::cli_abort("{.arg imgsz} must be a positive size, e.g. {code 1024} or {.code c(960, 544)}.")
    }
    w <- as.integer(imgsz[1])
    h <- if (length(imgsz) >= 2L) as.integer(imgsz[2]) else w
  } else {
    # Graph dims are [N, C, H, W]; a fixed axis is authoritative, a dynamic one falls
    # back to the `imgsz` metadata and then to the 1024 default.
    sz <- if (!is.null(model_file)) .get_onnx_imgsz(model_file) else NULL
    dflt <- as.integer(if (!is.null(sz)) sz else 1024L)
    if (is.na(dflt) || dflt <= 0L) dflt <- 1024L
    w <- if (!is.null(graph) && graph[4] > 0) graph[4] else dflt
    h <- if (!is.null(graph) && graph[3] > 0) graph[3] else dflt
  }
  if (is.na(w) || is.na(h) || w <= 0L || h <= 0L) {
    cli::cli_abort("{.arg imgsz} must be a positive size, e.g. {.code c(960, 544)}.")
  }
  c(w = w, h = h)
}

# Preflight of the image input, before any preprocessing: the runner builds a float32
# tensor, so a uint8/float16/double image input must fail here with an actionable
# message instead of an ONNX Runtime type error after the forward pass is set up.
.panoptic_check_image_input <- function(io) {
  if (is.null(io) || length(io$image_dims) != 4L) return(invisible(NULL))
  d <- as.integer(io$image_dims)
  tp <- as.character(io$image_type %||% "float")
  if (tp != "float") {
    cli::cli_abort(c(
      "The panoptic model expects a {.val {tp}} image input, but pliman feeds {.field float32} tensors.",
      "i" = "Re-export the model with a float32 image input (fp16/uint8 graphs are not converted on the fly).",
      "i" = "0-255 values are still supported: keep the float32 input and pass {.code preprocess = list(scale = 1/255)}."
    ))
  }
  if (d[2] > 0 && d[2] != 3L) {
    cli::cli_abort(c(
      "The panoptic model expects {d[2]} input channel{?s}, but images are RGB (3).",
      "i" = "Panoptic exports take 3-channel RGB images; re-export the model with 3 input channels."
    ))
  }
  invisible(NULL)
}

# Deterministic, well separated colors: golden-angle hues on an HCL wheel
.panoptic_colors <- function(keys, chroma = 70, luminance = 65) {
  h <- (as.numeric(keys) * 137.508 + 15) %% 360
  grDevices::hcl(h = h, c = chroma, l = luminance)
}

# Default class colors: meaningful colors for common COCO-panoptic / agricultural
# classes (matched by keyword), golden-angle hues for everything else.
.panoptic_class_colors <- function(labels, class_ids) {
  cols <- .panoptic_colors(class_ids)
  rules <- list(
    c("grass|plant|leaves|flower|crop|weed", "#7CC242"),
    c("tree|bush|vegetation|forest", "#2E8B3D"),
    c("sky", "#5BC8E6"),
    c("road|pavement|railroad|platform", "#8C8C8C"),
    c("dirt|sand|gravel|mud|soil|ground", "#C98B4B"),
    c("water|river|sea|lake|pond", "#2F6FD6"),
    c("building|house|wall|roof|bridge|tent", "#C9B48A"),
    c("fence|banner", "#8A4FD8"),
    c("mountain|rock|stone", "#9C7A5B"),
    c("snow", "#EEF3F7"),
    c("^person$", "#E8453C"),
    c("^(cow|horse|sheep|dog|cat|bird|elephant|bear|zebra|giraffe)$", "#F28C28"),
    c("^(car|truck|bus|motorcycle|bicycle|train|boat|airplane)$", "#D6336C")
  )
  lab <- tolower(labels)
  for (r in rules) {
    hit <- grepl(r[1], lab)
    cols[hit] <- r[2]
  }
  cols
}

# RGB array scaled to 0-1 (double), from raw, 0-255 or 0-1 data
.as_unit_rgb <- function(mat) {
  if (inherits(mat, c("Image", "image"))) mat <- image_data(mat)
  if (is.raw(mat)) {
    d <- dim(mat)
    mat <- array(as.numeric(mat) / 255, dim = d)
  } else if (!is.double(mat)) {
    storage.mode(mat) <- "double"
  }
  if (length(dim(mat)) == 2L) mat <- array(mat, dim = c(dim(mat), 1L))
  mx <- max(mat[seq_len(min(length(mat), 5000L))], na.rm = TRUE)
  if (is.finite(mx) && mx > 1.5) mat <- mat / 255
  mat
}

# Label anchor inside each segment: the centroid when it falls in the segment,
# otherwise the segment pixel (on a sparse grid) nearest to it.
.panoptic_anchors <- function(pan, segs) {
  W <- nrow(pan)
  H <- ncol(pan)
  ax <- round(segs$cx)
  ay <- round(segs$cy)
  ok <- is.finite(ax) & is.finite(ay)
  inside <- rep(FALSE, nrow(segs))
  inside[ok] <- pan[cbind(pmin(pmax(ax[ok], 1L), W), pmin(pmax(ay[ok], 1L), H))] == segs$id[ok]
  if (all(inside)) return(data.frame(x = ax, y = ay))
  step <- max(1L, floor(sqrt(W * H / 250000)))
  gx <- seq(1L, W, by = step)
  gy <- seq(1L, H, by = step)
  sub <- pan[gx, gy, drop = FALSE]
  for (i in which(!inside)) {
    idx <- which(sub == segs$id[i], arr.ind = TRUE)
    if (nrow(idx) == 0L) next
    px <- gx[idx[, 1]]
    py <- gy[idx[, 2]]
    j <- which.min((px - segs$cx[i])^2 + (py - segs$cy[i])^2)
    ax[i] <- px[j]
    ay[i] <- py[j]
  }
  data.frame(x = ax, y = ay)
}

# Segment labels in image (pixel) coordinates.
#   "halo" : text with a thin contrasting outline (default; no box, so it keeps its look
#            when the plot is resized/zoomed, as text is sized in points)
#   "box"  : text on a tight semi-transparent box
#   "plain": text only
.panoptic_text <- function(x, y, labels, cex = 0.7, bg = "#000000B3", col = "white",
                           style = c("halo", "box", "plain")) {
  style <- match.arg(style)
  if (length(labels) == 0L) return(invisible(NULL))
  if (style == "box") {
    w <- graphics::strwidth(labels, cex = cex, font = 2)
    h <- abs(graphics::strheight("Mg", cex = cex, font = 2))
    pad_x <- 0.25 * h
    pad_y <- 0.2 * h
    graphics::rect(x - w / 2 - pad_x, y - h / 2 - pad_y, x + w / 2 + pad_x, y + h / 2 + pad_y,
                   col = bg, border = NA)
  } else if (style == "halo") {
    d <- abs(graphics::strheight("M", cex = cex, font = 2)) * 0.09
    halo <- grDevices::adjustcolor(bg, alpha.f = 1)
    ang <- seq(0, 2 * pi, length.out = 9)[-9]
    for (a in ang) {
      graphics::text(x + d * cos(a), y + d * sin(a), labels = labels, col = halo, cex = cex, font = 2)
    }
  }
  graphics::text(x, y, labels = labels, col = col, cex = cex, font = 2)
  invisible(NULL)
}

#' Panoptic Segmentation with Mask2Former
#'
#' Performs **panoptic segmentation**: every pixel of the image receives a class
#' (*semantic* segmentation of "stuff" such as grass, sky, road, dirt or trees) and
#' every countable object (*things* such as people, cows, dogs, cars) also receives
#' its own instance id. The default model is Mask2Former (Swin-Tiny backbone,
#' Meta AI) trained on COCO-Panoptic (133 classes: 80 things and 53 stuff
#' classes).
#'
#' Pipeline:
#' 1. the image is letterboxed (aspect ratio kept) into the model input
#'    (1024 x 1024 by default), ImageNet-normalized;
#' 2. the model predicts `Q` (100) mask queries, each with a class distribution
#'    and a low-resolution mask (1/4 of the input);
#' 3. queries whose best class is not "no object" and whose probability is above
#'    `score_threshold` are kept; every pixel of the original image is assigned to
#'    the query with the largest `sigmoid(mask) * score` (masks are sampled with
#'    bilinear interpolation directly at the original resolution, letterbox undone);
#' 4. a query becomes a segment when the pixels it won cover more than
#'    `overlap_threshold` of its own mask (`sigmoid >= mask_threshold`);
#'    stuff segments of the same class are fused into one region
#'    (`fuse_stuff = TRUE`).
#'
#' This is the same procedure as `post_process_panoptic_segmentation()` in the
#' Hugging Face `transformers` library, so results match the reference implementation.
#'
#' **Custom models**: any Mask2Former/MaskFormer checkpoint (e.g. trained on your own
#' crop/weed/soil classes with `transformers`) can be exported with the script shipped
#' in `system.file("python/export_panoptic_onnx.py", package = "pliman")` and passed
#' as a file path to `model`. Class names, thing classes and input size are read from
#' the ONNX metadata.
#'
#' **Hardware**: the model runs on the GPU (DirectML/CUDA, `engine = "gpu"`) when
#' available. Speed gains depend on compatible hardware; on machines without a
#' dedicated GPU use `engine = "cpu"` (Swin-T at 1024 x 1024 takes a few seconds per image).
#' The model needs about 2.9 GB of video memory at 1024 px. Before it is loaded on the
#' GPU, the cached GPU sessions of other models are released; if it still does not fit,
#' it runs on the CPU, because overcommitting the memory of a small GPU makes Windows
#' reset the device (the screen freezes for a few seconds). If a reset still happens,
#' the call is repeated on the CPU. The estimate can be changed with
#' `options(pliman.panoptic_vram_mb = ...)`.
#'
<<<<<<< HEAD
#' @param img An `Image` object, a 3D array, the path (or URL) of an image file, or a list of
#'   these. A character vector of paths is processed in batch, as a list.
=======
#' @section Model contracts:
#' The output contract is detected from the graph, so three families of exports run
#' without conversion:
#' * query logits: `[1, Q, C + 1]` class logits (last column = "no object") and
#'   `[1, Q, h, w]` mask logits, as in Mask2Former, MaskFormer and OneFormer;
#' * dense semantic logits: a single `[1, C, H, W]` tensor (e.g. SegFormer), argmaxed
#'   per pixel;
#' * post-processed results: integer classes `[1, Q]`, float scores `[1, Q]` and
#'   binary masks `[1, Q, h, w]` (bool or 0/1), as in some TAO exports.
#'
#' The image input must be float32 (any canvas shape `[1, 3, H, W]`), and extra inputs
#' are fed from `task`/`task_tokens`/`extra_inputs`. `score_threshold`,
#' `overlap_threshold` and `mask_threshold` refine the query contract; the other two
#' use `score_threshold` only. Models with NMS-packed outputs (e.g. YOLO-seg) or
#' TensorRT `.engine` files are not supported.
#'
#' @param img An `Image` object, a 3D array, a path to an image file, or a list of these.
>>>>>>> 07c2989b790ab3b418fc795b5be10cd338e82587
#' @param model Model name or path to a panoptic ONNX file. Defaults to
#'   `"mask2former-swin-t"` (COCO-Panoptic, 133 classes, ~193 MB).
#' @param type Coloring of the overlay: `"class"` (default; one color per class, with
#'   natural colors for common classes such as vegetation, sky, soil, road and water;
#'   instances separated by borders) or `"instance"` (one color per thing instance; stuff regions
#'   keep their class color).
#' @param score_threshold Minimum class probability for a query to be kept. Default `0.8`.
#'   Lower values (e.g., `0.5`) recover more objects at the cost of more false positives.
#' @param overlap_threshold Minimum fraction of a query's own mask that must survive
#'   the pixel competition for it to become a segment. Default `0.8`.
#' @param mask_threshold Probability above which a mask pixel belongs to its own query
#'   (used in the overlap test). Default `0.5`.
#' @param fuse_stuff Logical. Fuse stuff segments of the same class into a single
#'   region (default `TRUE`).
#' @param classes Optional character vector of class names to keep. Other segments
#'   become void (id 0).
#' @param min_area Minimum segment area in pixels. Smaller segments become void. Default `0`.
#' @param alpha Opacity of the color overlay (0-1). Default `0.75`.
#' @param border Color of the segment borders, or `NA` for none. Default `"white"`.
#' @param border_width Border half-width in pixels. Default `NULL` (scaled to the image
#'   size). `0` removes the borders; values between 0 and 1 draw a 1-pixel border with
#'   proportional opacity (a thinner-looking line).
#' @param show_text Logical. Draw class labels. `FALSE` hides all labels. Default `TRUE`.
#' @param show_stuff_text Logical. Draw class labels on stuff regions. Defaults to `show_text`.
#' @param show_conf Logical. Append the score to thing labels. Default `FALSE`.
#' @param label_style Label style: `"halo"` (default; text with a thin contrasting
#'   outline), `"box"` (text on a small semi-transparent box) or `"plain"`.
#' @param cex Text size of the labels. Default `0.7`.
#' @param palette Optional named vector of colors to override class colors, e.g.
#'   `c("grass-merged" = "forestgreen", cow = "orange")`.
#' @param imgsz Optional input size, a single value (square) or `c(width, height)`.
#'   The graph shape is used when it is fixed; `imgsz` overrides it, and the
#'   `imgsz` metadata is the fallback for dynamic graphs (default 1024).
#' @param threads Number of CPU threads (0 = auto).
#' @param engine Execution engine: `"gpu"` (default) or `"cpu"`. When the GPU
#'   runtime is not installed, `"gpu"` falls back to the CPU runtime with a warning.
#' @param device_id GPU device id (-1 = auto).
#' @param verbose Logical. Show progress messages.
#' @param plot Logical. Plot the overlay.
#' @param dir Model directory (default [pliman_model_dir()]).
#' @param task Task prompt for models that declare a `task_tokens` input (OneFormer):
#'   `"panoptic"`, `"semantic"` or `"instance"`. Defaults to `"panoptic"` when the
#'   input is present; ignored by single-input models.
#' @param task_tokens Optional numeric vector with the CLIP token ids of the task
#'   prompt (77 values for OneFormer), overriding `task`.
#' @param extra_inputs Optional named list of tensors for any other input declared by
#'   the model, e.g. `list(box_prompts = c(x0, y0, x1, y1))`. Names must match the
#'   ONNX input names; values are converted to the element type the model expects.
#' @param class_names Optional character vector of class names overriding the ONNX
#'   `names` metadata. Without either, segments are labeled `class_<id>`.
#' @param thing_ids Optional integer vector (0-based) with the class ids that are
#'   countable objects, overriding the ONNX `thing_ids` metadata. Without either,
#'   every class is treated as stuff and fused into one segment per class.
#' @param preprocess Optional list overriding the input preprocessing. Fields:
#'   `mean` and `std` (3 values, default ImageNet), `scale` (value multiplier that
#'   replaces the automatic 0-1/0-255 detection: `1` feeds 0-255 pixels, as many TAO
#'   graphs expect, and `1/255` normalizes 0-255 arrays), `rgb` (`FALSE` reverses the
#'   channel order for BGR models, default `TRUE`) and `pad` (`"top-left"` or
#'   `"center"`; default from `options(pliman.panoptic_pad)`).
#' @param ... Further arguments passed to `plot()` of the image.
#'
#' @return An object of class `image_panoptic_dl`, a list with:
#'   * `panoptic`: integer `Image` with the segment id of each pixel (0 = void).
#'   * `semantic`: integer `Image` with the class of each pixel, coded as
#'     `class_id + 1` (0 = void); class names in `classes`.
#'   * `segments`: data frame with one row per segment: `id`, `label`, `class_id`,
#'     `is_thing`, `score`, `area`, `area_pct`, bounding box (`xmin`, `ymin`, `xmax`,
#'     `ymax`, 1-based pixels) and centroid (`cx`, `cy`).
#'   * `counts`: number of instances per thing class.
#'   * `coverage`: area and percentage of the image per class (things and stuff).
#'   * `classes`, `thing_ids`: class names and the contiguous ids of thing classes.
#'   * `image`: the input image data (used by [plot.image_panoptic_dl()]).
#'   * `model`, `params`: model file and the thresholds used.
#'
#' @references Cheng, B., Misra, I., Schwing, A. G., Kirillov, A., & Girdhar, R. (2022).
#'   Masked-attention Mask Transformer for Universal Image Segmentation. *CVPR 2022*.
#'   \doi{10.1109/CVPR52688.2022.00135}
#'
#'   Kirillov, A., He, K., Girshick, R., Rother, C., & Dollar, P. (2019). Panoptic
#'   Segmentation. *CVPR 2019*. \doi{10.1109/CVPR.2019.00963}
#' @seealso [image_segment_dl()] for instance/salient segmentation and
#'   [pliman_download_model()] to pre-download models.
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' img <- image_pliman("farm.jpg")
#' pan <- image_panoptic_dl(img)
#' pan$counts
#' pan$coverage
#'
#' # only animals and grass, one color per instance
#' image_panoptic_dl(img, classes = c("cow", "dog", "horse", "sheep", "grass-merged"),
#'                   type = "instance")
image_panoptic_dl <- function(img,
                              model = "mask2former-swin-t",
                              type = c("class", "instance"),
                              score_threshold = 0.8,
                              overlap_threshold = 0.8,
                              mask_threshold = 0.5,
                              fuse_stuff = TRUE,
                              classes = NULL,
                              min_area = 0,
                              alpha = 0.75,
                              border = "white",
                              border_width = NULL,
                              show_text = TRUE,
                              show_stuff_text = show_text,
                              show_conf = FALSE,
                              label_style = c("halo", "box", "plain"),
                              cex = 0.7,
                              palette = NULL,
                              imgsz = NULL,
                              threads = 0,
                              engine = c("gpu", "cpu"),
                              device_id = -1,
                              verbose = TRUE,
                              plot = TRUE,
                              dir = pliman_model_dir(),
                              task = NULL,
                              task_tokens = NULL,
                              extra_inputs = NULL,
                              class_names = NULL,
                              thing_ids = NULL,
                              preprocess = NULL,
                              ...) {
  img <- .dl_read_img(img)
  type <- match.arg(type)
  engine <- match.arg(engine)
  label_style <- match.arg(label_style)
  force(show_stuff_text)

  if (is.list(img) && !inherits(img, c("Image", "image")) && !is.array(img)) {
    res <- lapply(img, function(x) {
      image_panoptic_dl(x, model = model, type = type, score_threshold = score_threshold,
                        overlap_threshold = overlap_threshold, mask_threshold = mask_threshold,
                        fuse_stuff = fuse_stuff, classes = classes, min_area = min_area,
                        alpha = alpha, border = border, border_width = border_width,
                        show_text = show_text, show_stuff_text = show_stuff_text,
                        show_conf = show_conf, label_style = label_style, cex = cex,
                        palette = palette, imgsz = imgsz,
                        threads = threads, engine = engine, device_id = device_id,
                        verbose = verbose, plot = FALSE, dir = dir,
                        task = task, task_tokens = task_tokens, extra_inputs = extra_inputs,
                        class_names = class_names, thing_ids = thing_ids,
                        preprocess = preprocess, ...)
    })
    return(res)
  }
  if (is.character(img) && length(img) == 1L && file.exists(img)) {
    img <- image_import(img)
  }
  mat <- if (inherits(img, c("Image", "image"))) image_data(img) else img
  dims <- dim(mat)
  if (is.null(dims) || length(dims) < 2) {
    cli::cli_abort("{.arg img} must be an image, a 2D/3D array or an image file path.")
  }
  orig_w <- dims[1]
  orig_h <- dims[2]

  # ---- model --------------------------------------------------------------
  if (is.character(model) && !file.exists(model[1]) &&
      (grepl("/", model[1], fixed = TRUE) || grepl("\\", model[1], fixed = TRUE) ||
       grepl("\\.onnx$", model[1], ignore.case = TRUE)) &&
      !grepl("^https?://", model[1])) {
    cli::cli_abort(c(
      "Model file {.file {model[1]}} not found.",
      "i" = "Pass an existing {.file .onnx} path or a registered name such as {.val mask2former-swin-t}."
    ))
  }
  model_file <- if (is.character(model) && file.exists(model[1])) {
    normalizePath(model[1], winslash = "/")
  } else {
    m <- .resolve_model_name(model[1])
    local_hit <- .find_local_model(m, dir = dir)
    if (!is.null(local_hit)) local_hit else pliman_download_model(model = m, dir = dir)
  }
  eng <- .resolve_onnx_engine(engine, verbose = verbose)
  lib_path <- eng$lib_path
  use_gpu <- eng$engine == "gpu"

  class_names <- if (!is.null(class_names)) as.character(class_names) else .get_onnx_classes(model_file)
  n_cls_meta <- length(class_names)
  thing_ids <- if (!is.null(thing_ids)) as.integer(thing_ids) else .get_onnx_thing_ids(model_file, n_classes = n_cls_meta)
  if (length(class_names) == 0L) {
    cli::cli_alert_warning("The ONNX model has no {.code names} metadata: segments will be labeled {.val class_<id>}.")
    cli::cli_bullets(c("i" = "Pass {.arg class_names} to name them, or embed the metadata in the .onnx file."))
  }
  if (length(thing_ids) == 0L) {
    cli::cli_alert_warning("The ONNX model has no {.code thing_ids} metadata: every class will be treated as {.emph stuff} and fused into one segment.")
    cli::cli_bullets(c("i" = "Pass {.arg thing_ids} (0-based class ids) so countable objects keep one segment each."))
  }

  # Provisional size for the video-memory estimate; refined below from the graph.
  in_size <- if (!is.null(imgsz)) {
    as.integer(imgsz[1])
  } else {
    sz <- .get_onnx_imgsz(model_file)
    if (!is.null(sz)) {
      as.integer(sz)
    } else {
      io0 <- tryCatch(
        get_onnx_model_io_shape_cpp(model_file, lib_path, as.integer(threads), use_gpu, as.integer(device_id)),
        error = function(e) NULL
      )
      if (!is.null(io0) && isTRUE(io0$expected_w > 0)) as.integer(io0$expected_w) else 1024L
    }
  }

  pre <- .panoptic_preprocess(preprocess)

  # ---- GPU memory ---------------------------------------------------------
  # Mask2Former at 1024 px takes ~2.9 GB of video memory. On small GPUs, building it
  # next to other cached sessions overcommits the memory and Windows resets the
  # device (DXGI 887A0005/6), freezing the screen. Release the other GPU sessions
  # first, and run on the CPU if the model still does not fit.
  if (use_gpu && .gpu_lost()) {
    use_gpu <- FALSE
    lib_path <- .resolve_onnx_engine("cpu", verbose = FALSE)$lib_path
  }
  if (use_gpu) {
    need_mb <- getOption("pliman.panoptic_vram_mb", 2900) * (in_size / 1024)^2
    vr <- tryCatch(onnx_reserve_vram_cpp(model_file, need_mb, as.integer(device_id)),
                   error = function(e) NULL)
    if (!is.null(vr) && isTRUE(verbose) && vr$evicted > 0) {
      cli::cli_alert_info("Released {vr$evicted} cached GPU session{?s} to make room for the panoptic model.")
    }
    if (!is.null(vr) && !isTRUE(vr$keep_cached) && is.finite(vr$budget_mb) &&
        vr$budget_mb - vr$usage_mb < need_mb) {
      use_gpu <- FALSE
      lib_path <- .resolve_onnx_engine("cpu", verbose = FALSE)$lib_path
      cli::cli_alert_warning(c(
        "Not enough GPU memory for the panoptic model ",
        "({round(vr$budget_mb - vr$usage_mb)} MB free, ~{round(need_mb)} MB needed): running on CPU ",
        "to avoid a GPU reset."
      ))
      cli::cli_bullets(c(" " = "Use a smaller {.arg imgsz} or set {.code options(pliman.panoptic_vram_mb = ...)} to change the estimate."))
    }
  }
  run_engine <- if (use_gpu) "GPU" else "CPU"

  # ---- model inputs -------------------------------------------------------
  # Inspect the graph before preprocessing: a model with extra inputs (e.g. the
  # OneFormer `task_tokens`) otherwise fails after the whole forward setup with a raw
  # ONNX Runtime "Missing Input" error. This runs after the GPU budget check so the
  # session built here is the very one the inference reuses (same lib/engine/threads).
  inspect <- .panoptic_model_inputs(model_file, lib_path, threads, use_gpu, device_id)
  io <- inspect$io
  if (is.null(io) && !is.null(inspect$error)) {
    if (.panoptic_plugin_error(inspect$error)) {
      cli::cli_abort(c(
        "The ONNX graph uses operators that ONNX Runtime cannot run ({.field nvidia::*} TensorRT plugins).",
        "i" = "This file is a TensorRT deployment artifact (TAO {.val deployable}); export a plain ONNX with {.code tao export} (or {.code torch.onnx.export}) to run it in pliman.",
        "x" = inspect$error
      ))
    }
    if (isTRUE(verbose)) {
      cli::cli_alert_warning("Could not inspect the ONNX graph: {inspect$error}")
    }
  }
  extra <- .panoptic_extra_inputs(io, task = task, task_tokens = task_tokens,
                                  extra_inputs = extra_inputs, verbose = verbose)
  .panoptic_check_image_input(io)

  in_sz <- .panoptic_image_shape(io, imgsz = imgsz, model_file = model_file)
  in_w <- in_sz[["w"]]
  in_h <- in_sz[["h"]]

  # ---- inference ----------------------------------------------------------
  if (isTRUE(verbose)) {
    shape_txt <- paste0(in_w, "x", in_h)
    cli::cli_progress_step(
      msg = "Running panoptic segmentation ({.file {basename(model_file)}}, {shape_txt}) [{run_engine}]...",
      msg_done = "Panoptic segmentation complete [{run_engine}]",
      msg_failed = "Panoptic segmentation failed [{run_engine}]"
    )
  }
  tensor <- .preprocess_nchw(
    mat,
    target_size = c(in_w, in_h),
    mean = pre$mean,
    std = pre$std,
    letterbox = TRUE,
    pad = pre$pad,
    rgb = pre$rgb,
    scale = pre$scale
  )
  lb <- attr(tensor, "letterbox_dims")
  if (is.null(lb)) lb <- c(in_w, in_h)
  po <- attr(tensor, "pad_offset")
  if (is.null(po)) po <- c(0L, 0L)

  pan_env <- environment()
  raw <- .with_gpu_fallback(function(gpu) {
    if (!gpu && use_gpu && isTRUE(verbose)) {
      # GPU attempt failed (device reset): report the CPU rerun
      assign("run_engine", "CPU", envir = pan_env)
      cli::cli_progress_step(
        msg = "Repeating panoptic segmentation [CPU]...",
        msg_done = "Panoptic segmentation complete [CPU]",
        .envir = pan_env
      )
    }
    run_panoptic_cpp(
      tensor_vec = tensor,
      in_size = in_size,
      valid_w = as.integer(lb[1]),
      valid_h = as.integer(lb[2]),
      orig_w = as.integer(orig_w),
      orig_h = as.integer(orig_h),
      model_path = model_file,
      lib_path = lib_path,
      thing_ids = as.integer(thing_ids),
      score_threshold = as.numeric(score_threshold),
      overlap_threshold = as.numeric(overlap_threshold),
      mask_threshold = as.numeric(mask_threshold),
      fuse_stuff = isTRUE(fuse_stuff),
      num_threads = as.integer(threads),
      use_gpu = gpu,
      device_id = as.integer(device_id),
      extra_inputs = extra,
      in_w = as.integer(in_w),
      in_h = as.integer(in_h),
      off_x = as.integer(po[1]),
      off_y = as.integer(po[2])
    )
  }, use_gpu = use_gpu, what = "Panoptic segmentation",
  on_fallback = if (isTRUE(verbose)) function() {
    cli::cli_progress_done(result = "failed", .envir = pan_env)
  })
  if (isTRUE(verbose)) cli::cli_progress_done()

  pan <- raw$panoptic
  segs <- raw$segments
  if (is.null(class_names) || length(class_names) == 0L) {
    n_cls <- max(c(segs$class_id, thing_ids, -1L)) + 1L
    class_names <- paste0("class_", seq_len(max(n_cls, 1L)) - 1L)
  }
  segs$label <- ifelse(segs$class_id + 1L <= length(class_names),
                       class_names[segs$class_id + 1L],
                       paste0("class_", segs$class_id))

  # ---- optional filtering (segments become void) ---------------------------
  drop <- rep(FALSE, nrow(segs))
  if (!is.null(classes)) {
    unknown <- setdiff(classes, class_names)
    if (length(unknown) > 0L && isTRUE(verbose)) {
      cli::cli_alert_warning("Unknown class name{?s}: {.val {unknown}}. See {.code $classes} of the result.")
    }
    drop <- drop | !(segs$label %in% classes)
  }
  if (min_area > 0) drop <- drop | segs$area < min_area
  if (any(drop)) {
    new_id <- integer(nrow(segs))
    new_id[!drop] <- seq_len(sum(!drop))
    pan[] <- c(0L, new_id)[pan + 1L]
    segs <- segs[!drop, , drop = FALSE]
    segs$id <- seq_len(nrow(segs))
  }

  npx <- as.numeric(orig_w) * orig_h
  segs$area_pct <- round(100 * segs$area / npx, 3)
  segs <- segs[, c("id", "label", "class_id", "is_thing", "score", "area", "area_pct",
                   "xmin", "ymin", "xmax", "ymax", "cx", "cy")]
  rownames(segs) <- NULL

  # semantic map: class_id + 1 (0 = void)
  sem <- pan
  sem[] <- c(0L, segs$class_id + 1L)[pan + 1L]

  things <- segs[segs$is_thing, , drop = FALSE]
  counts <- if (nrow(things) > 0L) {
    tb <- table(factor(things$label, levels = unique(things$label)))
    data.frame(class = names(tb), count = as.integer(tb), stringsAsFactors = FALSE)
  } else {
    data.frame(class = character(0), count = integer(0), stringsAsFactors = FALSE)
  }
  coverage <- if (nrow(segs) > 0L) {
    ag <- stats::aggregate(area ~ label + is_thing, data = segs, FUN = sum)
    ag$area_pct <- round(100 * ag$area / npx, 3)
    ag <- ag[order(-ag$area), c("label", "is_thing", "area", "area_pct")]
    rownames(ag) <- NULL
    ag
  } else {
    data.frame(label = character(0), is_thing = logical(0), area = integer(0), area_pct = numeric(0))
  }
  void_pct <- round(100 * sum(pan == 0L) / npx, 3)

  out <- list(
    panoptic = as_image(pan, colormode = "Grayscale", storage = "integer"),
    semantic = as_image(sem, colormode = "Grayscale", storage = "integer"),
    segments = segs,
    counts = counts,
    coverage = coverage,
    void_pct = void_pct,
    classes = class_names,
    thing_ids = thing_ids,
    image = mat,
    model = model_file,
    params = list(score_threshold = score_threshold, overlap_threshold = overlap_threshold,
                  mask_threshold = mask_threshold, fuse_stuff = fuse_stuff, imgsz = in_size,
                  input_width = in_w, input_height = in_h,
                  pad = pre$pad, output_mode = raw$mode, type = type,
                  n_queries = raw$n_queries, n_kept = raw$n_kept)
  )
  class(out) <- c("image_panoptic_dl", "list")

  if (isTRUE(verbose)) {
    n_th <- sum(segs$is_thing)
    cli::cli_alert_success(
      "{nrow(segs)} segment{?s}: {n_th} thing instance{?s} and {nrow(segs) - n_th} stuff region{?s} ({void_pct}% void)."
    )
    if (nrow(counts) > 0L) {
      cli::cli_alert_info("Things: {paste0(counts$count, ' ', counts$class, collapse = ', ')}")
    }
  }

  if (isTRUE(plot)) {
    plot.image_panoptic_dl(out, type = type, alpha = alpha, border = border,
                           border_width = border_width, show_text = show_text,
                           show_stuff_text = show_stuff_text, show_conf = show_conf,
                           label_style = label_style, cex = cex, palette = palette, ...)
  }
  invisible(out)
}

#' Plot a panoptic segmentation result
#'
#' Draws the color overlay of an [image_panoptic_dl()] result on the original image.
#'
#' @param x An object of class `image_panoptic_dl`.
#' @param type `"class"` (one color per class) or `"instance"` (one color per thing
#'   instance; stuff regions keep their class color).
#'   Defaults to the `type` used in [image_panoptic_dl()].
#' @param alpha Overlay opacity (0-1).
#' @param border Border color or `NA`.
#' @param border_width Border half-width in pixels (`NULL` = scaled to image size).
#'   `0` removes the borders; values between 0 and 1 draw a 1-pixel border with
#'   proportional opacity (a thinner-looking line).
#' @param show_text Logical. Draw class labels (`FALSE` hides all labels).
#' @param show_stuff_text Logical. Draw labels on stuff regions. Defaults to `show_text`.
#' @param show_conf Append the score to thing labels.
#' @param label_style Label style: `"halo"` (default; text with a thin outline),
#'   `"box"` (text on a small semi-transparent box) or `"plain"`.
#' @param cex Label text size.
#' @param palette Optional named vector of colors by class label.
#' @param return_image Logical. If `TRUE`, returns the overlay as an `Image` instead of
#'   only plotting it.
#' @param plot Logical. Plot the overlay (default `TRUE`).
#' @param ... Further arguments passed to `plot()` of the image.
#' @return Invisibly, the overlay `Image` (or it visibly when `return_image = TRUE`).
#' @export
plot.image_panoptic_dl <- function(x,
                                   type = c("class", "instance"),
                                   alpha = 0.6,
                                   border = "white",
                                   border_width = NULL,
                                   show_text = TRUE,
                                   show_stuff_text = show_text,
                                   show_conf = FALSE,
                                   label_style = c("halo", "box", "plain"),
                                   cex = 0.7,
                                   palette = NULL,
                                   return_image = FALSE,
                                   plot = TRUE,
                                   ...) {
  # default coloring: the one used when the result was created
  if (missing(type) && !is.null(x$params$type)) type <- x$params$type
  type <- match.arg(type)
  label_style <- match.arg(label_style)
  if (is.null(show_stuff_text)) show_stuff_text <- show_text
  segs <- x$segments
  pan <- image_data(x$panoptic)
  if (!is.matrix(pan)) pan <- matrix(pan, nrow = dim(pan)[1], ncol = dim(pan)[2])
  storage.mode(pan) <- "integer"
  W <- nrow(pan)
  H <- ncol(pan)

  # "instance": one color per thing instance; stuff regions (one per class after
  # fusion) keep their class color, so grass stays green and sky stays blue.
  cols <- .panoptic_class_colors(segs$label, segs$class_id)
  if (type == "instance" && nrow(segs) > 0L) {
    th <- as.logical(segs$is_thing)
    cols[th] <- .panoptic_colors(segs$id)[th]
  }
  if (!is.null(palette) && !is.null(names(palette))) {
    hit <- match(segs$label, names(palette))
    cols[!is.na(hit)] <- palette[hit[!is.na(hit)]]
  }
  rgb <- if (length(cols) > 0L) t(grDevices::col2rgb(cols) / 255) else matrix(0, 0, 3)

  bw <- if (!is.null(border_width)) {
    max(0, as.numeric(border_width[1]))
  } else {
    max(1, round(max(W, H) / 900))
  }
  border_rgb <- if (length(border) == 1L && !is.na(border)) {
    as.numeric(grDevices::col2rgb(border) / 255)
  } else {
    numeric(0)
  }

  base <- .as_unit_rgb(x$image)
  ov <- panoptic_overlay_cpp(base, pan, rgb, alpha = alpha, border = border_rgb,
                             border_w = bw, scale = 1.0)
  ov_img <- as_image(ov)

  if (isTRUE(plot)) {
    plot(ov_img, ...)
    if ((isTRUE(show_text) || isTRUE(show_stuff_text)) && nrow(segs) > 0L) {
      anc <- .panoptic_anchors(pan, segs)
      sel <- (segs$is_thing & isTRUE(show_text)) | (!segs$is_thing & isTRUE(show_stuff_text))
      sel <- sel & is.finite(anc$x)
      if (any(sel)) {
        lab <- sub("-(merged|other-merged|other)$", "", segs$label)
        if (isTRUE(show_conf)) {
          lab[segs$is_thing] <- sprintf("%s %.2f", lab[segs$is_thing], segs$score[segs$is_thing])
        }
        bg <- ifelse(segs$is_thing, "#000000A6", "#FFFFFFA6")
        fg <- ifelse(segs$is_thing, "white", "black")
        for (i in which(sel)) {
          .panoptic_text(anc$x[i], anc$y[i], lab[i], cex = cex, bg = bg[i], col = fg[i],
                         style = label_style)
        }
      }
    }
  }
  if (isTRUE(return_image)) return(ov_img)
  invisible(ov_img)
}

#' @export
print.image_panoptic_dl <- function(x, ...) {
  segs <- x$segments
  n_th <- sum(segs$is_thing)
  d <- dim(x$panoptic)
  cli::cli_h1("Panoptic segmentation")
  cli::cli_bullets(c(
    "*" = "Model: {.file {basename(x$model)}} ({length(x$classes)} classes, input {x$params$imgsz}px)",
    "*" = "Image: {d[1]} x {d[2]} px",
    "*" = "Segments: {nrow(segs)} ({n_th} thing instance{?s}, {nrow(segs) - n_th} stuff region{?s}); void {x$void_pct}%"
  ))
  if (nrow(x$counts) > 0L) {
    cli::cli_h2("Things (instances)")
    print(x$counts, row.names = FALSE)
  }
  if (nrow(x$coverage) > 0L) {
    cli::cli_h2("Coverage (% of image)")
    print(utils::head(x$coverage, 15L), row.names = FALSE)
  }
  invisible(x)
}
