# utils_sam3_prefetch.R - SAM 3 vision encoder in a background R process
#
# In yolo_dataset_export(model = "sam3", interactive = TRUE) the vision encoder (~18 s
# per photo on a GTX 1650, ~22 s on the CPU) dominates the wait between photos, while
# reviewing a photo usually takes longer than that. A persistent background R session
# (callr) owns the vision encoder: it encodes the next photos while the user reviews the
# current one and writes their features to a temporary folder (sam3_vision_save_cpp()).
# The interactive session loads them into its feature cache (sam3_vision_load_cpp()), so
# run_sam3_cpp() / run_sam3_click_cpp() find them and never create the vision session:
# on a 4 GB card the two processes do not hold two copies of the encoder. A tensor that
# was not prefetched (a click on a photo whose exemplar strip changed, a resample with a
# new strip) is sent to the same worker, ahead of the queue, and waited for.
#
# The interactive session is blocked in graphics::locator() during the review, so it
# cannot hand jobs over then: jobs are files in a queue folder that the worker reads by
# itself, in name order ("1_" urgent, "5_" prefetch, then the submission number).
#
# The exemplar memory pastes crops of earlier photos next to the photo, so the encoder
# input of photo k depends on the review of photo k - 1. Photos are therefore encoded
# with the memory as it was when they were queued (one photo older with the default
# depth of 2); a photo queued before any memory existed is queued again once there is
# one.
#
# yolo_dataset_review(model = "sam3") uses the same worker. There a job may be a part of the
# photo (`crop`), encoded at the full input size, so small objects keep enough detail (see
# utils_sam3_review.R).
#
# In yolo_dataset_review() the worker can also run the decoder ahead (a "detect" job): right
# after encoding a part it searches it with the exemplars that part would use, so the boxes
# of the next part are ready when the user presses <Enter>. Each search is identified by its
# exemplars (.sam3_rv_key()); when the user changed the labels the next part uses as
# exemplars, the keys differ and the search runs again in the interactive session, so the
# result never differs from a search without this. options(pliman.sam3_predecode): "auto"
# (default; on with the CPU or a GPU with >= 6 GB, where the worker can hold the decoder next
# to the encoder), TRUE or FALSE.

.sam3_pf <- new.env(parent = emptyenv())

.sam3_pf_reset <- function() {
  rm(list = ls(.sam3_pf, all.names = TRUE), envir = .sam3_pf)
  .sam3_pf$active <- FALSE
  invisible(NULL)
}
.sam3_pf_reset()

.sam3_pf_active <- function() isTRUE(.sam3_pf$active)

# Number of photos encoded ahead: options(pliman.sam3_prefetch), default 2; FALSE or 0
# turns the background encoder off.
.sam3_pf_depth <- function() {
  d <- getOption("pliman.sam3_prefetch", 2L)
  if (isFALSE(d) || is.null(d)) return(0L)
  if (isTRUE(d)) return(2L)
  d <- suppressWarnings(as.integer(d[1]))
  if (is.na(d) || d < 0L) 0L else min(d, 8L)
}

# Encoder input of a photo, exactly as .run_sam3() builds it (photo, plus the exemplar
# strip of `memory` when there is one). `crop`: c(x1, x2, y1, y2), the part of the photo to
# encode (pixels, x = width); NULL is the whole photo.
.sam3_pf_tensor <- function(path, memory = NULL, size = 1008L, crop = NULL) {
  mat <- image_data(image_import(path))
  if (!is.null(crop)) mat <- .sam3_crop(mat, crop)
  if (is.list(memory) && length(memory) > 0L) mat <- .sam3_canvas(mat, memory)$mat
  .preprocess_nchw(mat, target_size = size, mean = c(0.5, 0.5, 0.5), std = c(0.5, 0.5, 0.5),
                   letterbox = FALSE)
}

# Runs in the background session until `cfg$stop_file` exists or the interactive session
# ends: takes the first job file of `cfg$queue`, encodes it and writes the features under
# a temporary name first (a file that exists is complete), or "<file>.err" on failure.
.sam3_pf_loop <- function(cfg) {
  if (!isNamespaceLoaded("pliman")) {
    if (!is.null(cfg$dev_path)) {
      suppressMessages(pkgload::load_all(cfg$dev_path, quiet = TRUE, export_all = FALSE,
                                         helpers = FALSE, attach_testthat = FALSE))
    } else {
      loadNamespace("pliman")
    }
  }
  ns <- asNamespace("pliman")
  if (!exists("sam3_vision_save_cpp", envir = ns)) {
    writeLines("the installed pliman has no sam3_vision_save_cpp(); reinstall pliman", cfg$fatal_file)
    return(FALSE)
  }
  if (length(cfg$options)) options(cfg$options)
  # the graphs were checked by the interactive session: no download check here
  try(assign("sam3_refreshed", TRUE, envir = get(".gpu_state", envir = ns)), silent = TRUE)
  # a part is decoded right after it is encoded: keep a few parts' features
  if (is.na(suppressWarnings(as.integer(Sys.getenv("PLIMAN_SAM3_CACHE", NA))))) Sys.setenv(PLIMAN_SAM3_CACHE = "4")
  lib <- get(".sam3_lib", envir = ns)(cfg$dev)
  save_fn <- get("sam3_vision_save_cpp", envir = ns)
  tensor_fn <- get(".sam3_pf_tensor", envir = ns)
  decode_fn <- get(".sam3_pf_decode", envir = ns)
  parent_alive <- function() {
    isTRUE(tryCatch(ps::ps_is_running(ps::ps_handle(cfg$parent_pid)), error = function(e) TRUE))
  }
  last_check <- Sys.time()
  writeLines("ready", cfg$ready_file)
  repeat {
    if (file.exists(cfg$stop_file)) break
    q <- sort(list.files(cfg$queue, pattern = "\\.rds$", full.names = TRUE))
    if (!length(q)) {
      if (as.numeric(difftime(Sys.time(), last_check, units = "secs")) > 2) {
        if (!parent_alive()) break
        last_check <- Sys.time()
      }
      Sys.sleep(0.05)
      next
    }
    # A prefetch job ("5_") waits while the interactive session runs its decoder or a
    # click (busy file, see .sam3_pf_busy()): sharing the GPU slowed that decoder from
    # ~1.6 s to 5-10 s. Urgent jobs ("1_") are awaited by that session and never wait;
    # a busy file older than `busy_max` s (a session that died) is ignored.
    if (startsWith(basename(q[1]), "5_") && !is.null(cfg$busy_file) && file.exists(cfg$busy_file)) {
      age <- as.numeric(difftime(Sys.time(), file.mtime(cfg$busy_file), units = "secs"))
      if (!is.na(age) && age < (if (is.null(cfg$busy_max)) 30 else cfg$busy_max)) {
        Sys.sleep(0.05)
        next
      }
    }
    jb <- tryCatch(readRDS(q[1]), error = function(e) NULL)
    unlink(q[1], force = TRUE)
    if (is.null(jb)) next
    if (identical(jb$type, "detect")) {
      # decoder ahead (yolo_dataset_review): list of .run_sam3() results, one per call
      tryCatch({
        t_start <- as.numeric(Sys.time())
        res <- decode_fn(jb)
        attr(res, "sec") <- c(start = t_start, end = as.numeric(Sys.time()))
        tmp <- paste0(jb$file, ".tmp")
        saveRDS(res, tmp, compress = FALSE)
        if (!file.rename(tmp, jb$file)) stop("could not rename ", tmp)
      }, error = function(e) {
        try(writeLines(conditionMessage(e), paste0(jb$file, ".err")), silent = TRUE)
      })
      next
    }
    tryCatch({
      t_start <- as.numeric(Sys.time())
      tensor <- if (!is.null(jb$tensor)) jb$tensor else tensor_fn(jb$path, jb$memory, cfg$size, jb$crop)
      tmp <- paste0(jb$file, ".tmp")
      r <- save_fn(tensor, cfg$size, cfg$size, cfg$vision, lib, tmp,
                   0L, isTRUE(cfg$use_gpu), as.integer(cfg$device_id))
      # timing of this encode (written before the features, so it is there when they are):
      # wall-clock start and end (seconds since 1970) and the encoder run alone
      vis <- if (is.list(r) && !is.null(r$vision_sec)) as.numeric(r$vision_sec)[1] else NA_real_
      try(writeLines(sprintf("%.3f %.3f %.3f", t_start, as.numeric(Sys.time()), vis),
                     paste0(jb$file, ".time")), silent = TRUE)
      if (!file.rename(tmp, jb$file)) stop("could not rename ", tmp)
    }, error = function(e) {
      try(writeLines(conditionMessage(e), paste0(jb$file, ".err")), silent = TRUE)
    })
  }
  TRUE
}

# Starts the background session. `files`: the SAM 3 graphs the interactive session will
# use; `dev`: "cuda" or "cpu" (DirectML is never used for the full SAM 3 here).
.sam3_pf_start <- function(files, dev, device_id = -1, verbose = TRUE) {
  .sam3_pf_stop()
  depth <- .sam3_pf_depth()
  if (depth < 1L || is.null(files) || is.null(files$vision)) return(FALSE)
  if (!dev %in% c("cuda", "cpu")) return(FALSE)
  if (!requireNamespace("callr", quietly = TRUE)) {
    .warn_once("sam3_prefetch_callr", c(
      "i" = "Install {.pkg callr} to encode the next images in the background while you review (SAM 3)."))
    return(FALSE)
  }
  use_gpu <- identical(dev, "cuda") && !identical(attr(files, "precision"), "int8")
  ns_path <- tryCatch(getNamespaceInfo(asNamespace("pliman"), "path"), error = function(e) NULL)
  dev_path <- if (!is.null(ns_path) && isNamespaceLoaded("pkgload") &&
                  isTRUE(tryCatch(pkgload::is_dev_package("pliman"), error = function(e) FALSE))) ns_path else NULL
  opt_names <- c("pliman.cuda_path", "pliman.sam3_size", "pliman.sam3_precision", "pliman.dir_models")
  opts <- Filter(Negate(is.null), stats::setNames(lapply(opt_names, getOption), opt_names))
  folder <- tempfile("pliman_sam3_prefetch_")
  queue <- file.path(folder, "queue")
  dir.create(queue, recursive = TRUE, showWarnings = FALSE)
  # the CUDA folders must be on PATH before the session starts (it inherits the environment)
  if (use_gpu) invisible(.sam3_lib("cuda"))
  cfg <- list(vision = files$vision, dev = if (use_gpu) "cuda" else "cpu",
              use_gpu = use_gpu, device_id = as.integer(device_id),
              size = as.integer(getOption("pliman.sam3_size", 1008L)),
              options = opts, dev_path = dev_path, queue = queue,
              stop_file = file.path(folder, "stop"), ready_file = file.path(folder, "ready"),
              fatal_file = file.path(folder, "fatal"), parent_pid = Sys.getpid(),
              busy_file = file.path(folder, "busy"), busy_max = 30)
  rs <- tryCatch({
    s <- callr::r_session$new(wait = TRUE)
    s$call(.sam3_pf_loop, list(cfg = cfg))
    s
  }, error = function(e) e)
  if (inherits(rs, "error")) {
    cli::cli_alert_warning("SAM 3: the background encoder could not start ({conditionMessage(rs)}); encoding in this session.")
    unlink(folder, recursive = TRUE, force = TRUE)
    return(FALSE)
  }
  .sam3_pf$rs <- rs
  .sam3_pf$dir <- folder
  .sam3_pf$depth <- depth
  .sam3_pf$cfg <- cfg
  .sam3_pf$vision_norm <- tolower(normalizePath(files$vision, winslash = "/", mustWork = FALSE))
  .sam3_pf$jobs <- list()
  .sam3_pf$spec <- list()
  .sam3_pf$next_id <- 0L
  .sam3_pf$hint <- NULL
  .sam3_pf$dec <- list()
  .sam3_pf$dec_tile <- list()
  .sam3_pf$dec_res <- list()
  .sam3_pf$predecode <- .sam3_pf_predecode_auto(use_gpu, device_id)
  .sam3_pf$load_noted <- FALSE
  .sam3_pf$active <- TRUE
  if (isTRUE(verbose)) {
    cli::cli_alert_info(paste0(
      "SAM 3: a background process encodes the next {depth} image{?s} on the ",
      if (use_gpu) "GPU (CUDA)" else "CPU",
      " while you review ({.code options(pliman.sam3_prefetch = FALSE)} turns it off)."))
  }
  TRUE
}

# image_segment_dl() / image_detect_dl() with model = "sam3" and no prompt: the user marks
# the exemplars on the image before anything runs, and the vision encoder (~18 s per image on
# a GTX 1650) used to start only after <Esc>. The encoder input does not depend on the
# exemplars, so this starts the background session and queues the image as soon as it is
# shown; .run_sam3() (and the clicks, .sam3_points_to_boxes()) then load the features through
# .sam3_pf_ensure() instead of encoding. Returns TRUE when the session was started here (the
# caller stops it when it is done); FALSE when a session is already running (e.g. inside
# yolo_dataset_export()), the background encoder is off (options(pliman.sam3_prefetch = 0)),
# the variant is not the full SAM 3 or its graphs are not downloaded yet.
.sam3_pf_early <- function(mat, variant = "sam3", engine = "gpu", sam_device = "auto",
                           device_id = -1, dir = pliman_model_dir(), verbose = TRUE) {
  if (!identical(variant, "sam3") || .sam3_pf_depth() < 1L || .sam3_pf_active()) return(FALSE)
  ok <- tryCatch({
    want <- switch(sam_device, "cpu" = FALSE, "gpu" = TRUE, "auto" = identical(engine, "gpu"))
    dev <- .sam3_device(want, "sam3", quiet = TRUE)
    files <- .resolve_sam3_files(dir, strict = TRUE, variant = "sam3", precision = .sam3_precision("sam3", dev))
    # first use: the graphs are downloaded after the exemplars are marked, as before
    if (is.null(files)) return(FALSE)
    files <- .sam3_refresh(files, dir = dir, verbose = FALSE)
    if (!isTRUE(.sam3_pf_start(files, dev, device_id = device_id, verbose = FALSE))) return(FALSE)
    size <- as.integer(getOption("pliman.sam3_size", 1008L))
    # the same encoder input as .run_sam3() builds after the exemplars (no exemplar memory
    # here: the exemplars are drawn only when there is none)
    tensor <- .preprocess_nchw(mat, target_size = size, mean = c(0.5, 0.5, 0.5),
                               std = c(0.5, 0.5, 0.5), letterbox = FALSE)
    id <- .sam3_pf_submit(tensor = as.numeric(tensor), image = 1L, urgent = TRUE)
    if (is.null(id)) {
      .sam3_pf_stop()
      return(FALSE)
    }
    .sam3_pf$spec[["1 1"]] <- list(id = id, image = 1L, has_mem = FALSE, memory = NULL, crop = NULL)
    .sam3_pf_hint(1L, 1L)
    TRUE
  }, error = function(e) {
    .sam3_pf_stop()
    FALSE
  })
  if (isTRUE(ok) && isTRUE(verbose)) {
    cli::cli_alert_info(paste0("SAM 3: the image is encoded in the background while you mark the exemplars ",
                               "({.code options(pliman.sam3_prefetch = FALSE)} turns it off)."))
  }
  isTRUE(ok)
}

# Decoder ahead (yolo_dataset_review): options(pliman.sam3_predecode) TRUE / FALSE, or "auto"
# (default): on with the CPU, and with a GPU of at least 6 GB (on smaller cards the decoder of
# the worker and the one of the interactive session (clicks, `x`) do not fit next to the
# encoder).
.sam3_pf_predecode_auto <- function(use_gpu, device_id = -1) {
  o <- getOption("pliman.sam3_predecode", "auto")
  if (isTRUE(o) || isFALSE(o)) return(o)
  if (!isTRUE(use_gpu)) return(TRUE)
  g <- .gpu_info_cached()
  mb <- if (is.list(g) && isTRUE(g$available) && length(g$vram_mb)) {
    i <- match(device_id, g$device_id)
    if (is.na(i)) max(g$vram_mb) else g$vram_mb[i]
  } else NA_real_
  isTRUE(mb >= 6000)
}

.sam3_pf_predecode <- function() .sam3_pf_active() && isTRUE(.sam3_pf$predecode)

# In the worker: runs the searches of a "detect" job on the part it describes, exactly as
# .sam3_rv_detect() would (same encoder input; the features are usually still in the cache).
.sam3_pf_decode <- function(jb) {
  mat <- image_data(image_import(jb$path))
  if (!is.null(jb$crop)) mat <- .sam3_crop(mat, jb$crop)
  sb <- matrix(numeric(0), ncol = 4)
  if (length(jb$memory)) {
    cv <- .sam3_canvas(mat, jb$memory)
    mat <- cv$mat
    sb <- cv$boxes
  }
  lapply(jb$calls, function(cl) {
    ex <- if (isTRUE(cl$strip)) sb[jb$strip_cls == cl$cid, , drop = FALSE] else cl$ex
    ex <- unname(as.matrix(ex))
    .run_sam3(mat, prompt = cl$txt,
              boxes = if (nrow(ex)) data.frame(xmin = ex[, 1], ymin = ex[, 2], xmax = ex[, 3], ymax = ex[, 4]) else NULL,
              conf_threshold = jb$floor, mask = jb$mask, label = "object",
              engine = jb$engine, device_id = jb$device_id, verbose = FALSE, variant = jb$variant)
  })
}

# Queues a "detect" job for photo `k` (searches `keys`, one per call of `job$calls`). `tile`
# names the part: a job of the same part still in the queue with other keys is dropped.
.sam3_pf_submit_decode <- function(k, tile, keys, job) {
  if (!.sam3_pf_predecode() || !length(keys)) return(invisible(NULL))
  have <- vapply(keys, function(kk) {
    m <- .sam3_pf$dec[[kk]]
    !is.null(m) && !is.null(.sam3_pf$jobs[[m$id]])
  }, logical(1))
  if (all(have)) return(invisible(NULL))
  tk <- paste(k, tile)
  old <- .sam3_pf$dec_tile[[tk]]
  if (!is.null(old) && !is.null(.sam3_pf$jobs[[old]]) && file.exists(.sam3_pf$jobs[[old]]$queue_file)) {
    .sam3_pf_cancel(old)
  }
  .sam3_pf$next_id <- .sam3_pf$next_id + 1L
  id <- sprintf("j%06d", .sam3_pf$next_id)
  job$type <- "detect"
  job$id <- id
  job$file <- file.path(.sam3_pf$dir, paste0(id, ".rds"))
  qname <- file.path(.sam3_pf$cfg$queue, paste0("5_", id, ".rds"))
  tmp <- paste0(qname, ".part")
  ok <- tryCatch({
    saveRDS(job, tmp, compress = FALSE)
    file.rename(tmp, qname)
  }, error = function(e) FALSE)
  if (!isTRUE(ok)) return(invisible(NULL))
  .sam3_pf$jobs[[id]] <- list(id = id, image = k, file = job$file, queue_file = qname,
                              status = "sent", type = "detect")
  for (i in seq_along(keys)) .sam3_pf$dec[[keys[i]]] <- list(id = id, i = i)
  .sam3_pf$dec_tile[[tk]] <- id
  invisible(id)
}

# Result of search `key` from the worker (waiting for it when it is queued or running), or
# NULL when there is none or it failed: the caller then runs the search itself.
.sam3_pf_decoded <- function(key, timeout = 300) {
  if (!.sam3_pf_active()) return(NULL)
  m <- .sam3_pf$dec[[key]]
  if (is.null(m)) return(NULL)
  jb <- .sam3_pf$jobs[[m$id]]
  if (is.null(jb)) return(NULL)
  res <- .sam3_pf$dec_res[[m$id]]
  if (is.null(res)) {
    q <- jb$queue_file
    if (startsWith(basename(q), "5_") && file.exists(q)) {
      q1 <- file.path(dirname(q), sub("^5_", "1_", basename(q)))
      if (isTRUE(suppressWarnings(file.rename(q, q1)))) .sam3_pf$jobs[[m$id]]$queue_file <- q1
    }
    t0 <- Sys.time()
    last_alive <- t0
    beat <- 0
    repeat {
      if (file.exists(jb$file)) break
      if (file.exists(paste0(jb$file, ".err"))) {
        .sam3_pf_cancel(m$id)
        return(NULL)
      }
      now <- Sys.time()
      if (as.numeric(difftime(now, last_alive, units = "secs")) > 1) {
        if (!.sam3_pf_alive()) return(NULL)
        last_alive <- now
      }
      waited <- as.numeric(difftime(now, t0, units = "secs"))
      if (waited > timeout) return(NULL)
      beat <- .sam3_pf_heartbeat(waited, beat, "searching")
      Sys.sleep(0.02)
    }
    res <- tryCatch(readRDS(jb$file), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    unlink(jb$file, force = TRUE)
    .sam3_pf$jobs[[m$id]]$status <- "loaded"
    .sam3_pf$dec_res[[m$id]] <- res
  }
  if (m$i > length(res)) NULL else res[[m$i]]
}

.sam3_pf_stop <- function() {
  if (!is.null(.sam3_pf$cfg)) try(writeLines("stop", .sam3_pf$cfg$stop_file), silent = TRUE)
  rs <- .sam3_pf$rs
  if (!is.null(rs)) {
    try(rs$kill(), silent = TRUE)
    try(rs$close(), silent = TRUE)
  }
  if (!is.null(.sam3_pf$dir)) unlink(.sam3_pf$dir, recursive = TRUE, force = TRUE)
  .sam3_pf_reset()
}

# Marks the interactive session as running SAM 3 on the GPU (`on = TRUE`) or done
# (`on = FALSE`): while the busy file exists the worker does not start a prefetch job
# (an encode already running is not interrupted). Call it after .sam3_pf_ensure(), never
# before: that call may wait for a prefetch job. Returns TRUE when the file was created.
.sam3_pf_busy <- function(on = TRUE) {
  if (!.sam3_pf_active() || is.null(.sam3_pf$cfg$busy_file)) return(FALSE)
  f <- .sam3_pf$cfg$busy_file
  # calls nest: the file goes away with the last of them
  n <- if (is.null(.sam3_pf$busy_n)) 0L else .sam3_pf$busy_n
  if (isTRUE(on)) {
    ok <- isTRUE(tryCatch(file.create(f, showWarnings = FALSE), error = function(e) FALSE))
    if (ok) .sam3_pf$busy_n <- n + 1L
    ok
  } else {
    .sam3_pf$busy_n <- max(0L, n - 1L)
    if (.sam3_pf$busy_n == 0L) unlink(f, force = TRUE)
    FALSE
  }
}

# Turns the background encoder off after a failure; the interactive session encodes again.
.sam3_pf_fail <- function(msg) {
  cli::cli_alert_warning("SAM 3: the background encoder failed ({msg}); encoding in this session from now on.")
  .sam3_pf_stop()
  FALSE
}

# FALSE (and the encoder turned off) when the background session is gone.
.sam3_pf_alive <- function() {
  if (!.sam3_pf_active()) return(FALSE)
  cfg <- .sam3_pf$cfg
  if (file.exists(cfg$fatal_file)) {
    return(.sam3_pf_fail(paste(readLines(cfg$fatal_file, warn = FALSE), collapse = " ")))
  }
  rs <- .sam3_pf$rs
  st <- tryCatch(rs$poll_process(0), error = function(e) "dead")
  if (identical(st, "ready")) {
    # the loop returned or failed: it only does that on an error or a stop
    msg <- tryCatch(rs$read(), error = function(e) list(error = e))
    why <- if (!is.null(msg$error)) conditionMessage(msg$error) else "the background loop ended"
    return(.sam3_pf_fail(why))
  }
  if (!identical(st, "timeout") || !isTRUE(tryCatch(rs$is_alive(), error = function(e) FALSE))) {
    return(.sam3_pf_fail("the background R session stopped"))
  }
  TRUE
}

.sam3_pf_submit <- function(path = NULL, memory = NULL, tensor = NULL, image = NA_integer_,
                            urgent = FALSE, crop = NULL) {
  .sam3_pf$next_id <- .sam3_pf$next_id + 1L
  id <- sprintf("j%06d", .sam3_pf$next_id)
  jb <- list(id = id, path = path, memory = memory, tensor = tensor, crop = crop,
             file = file.path(.sam3_pf$dir, paste0(id, ".s3f")))
  qname <- file.path(.sam3_pf$cfg$queue, paste0(if (isTRUE(urgent)) "1_" else "5_", id, ".rds"))
  tmp <- paste0(qname, ".part")
  ok <- tryCatch({
    saveRDS(jb, tmp, compress = FALSE)
    file.rename(tmp, qname)
  }, error = function(e) FALSE)
  if (!isTRUE(ok)) return(NULL)
  .sam3_pf$jobs[[id]] <- list(id = id, image = image, file = jb$file, queue_file = qname,
                              status = "sent")
  id
}

# Removes job `id` from the queue when the worker has not taken it yet.
.sam3_pf_cancel <- function(id) {
  jb <- .sam3_pf$jobs[[id]]
  if (is.null(jb)) return(invisible(NULL))
  if (file.exists(jb$queue_file)) unlink(jb$queue_file, force = TRUE)
  unlink(c(jb$file, paste0(jb$file, c(".err", ".time"))), force = TRUE)
  .sam3_pf$jobs[[id]] <- NULL
  .sam3_pf$dec_res[[id]] <- NULL
  invisible(NULL)
}

# Queues photo `k` (file `path`) for class `cl` with the exemplar `memory` of that class.
# Classes without memory share one job per photo. A job queued with no memory is queued
# again once the class has one (the old job is dropped if it has not started).
# With `crop` the job encodes that part of the photo and `cl` names the part; `urgent` puts
# it ahead of the photos queued for later.
.sam3_pf_request <- function(k, cl, path, memory = NULL, crop = NULL, urgent = FALSE) {
  if (!.sam3_pf_active() || !is.character(path) || !file.exists(path)) return(invisible(NULL))
  key <- paste(k, cl)
  has_mem <- is.list(memory) && length(memory) > 0L
  old <- .sam3_pf$spec[[key]]
  if (!is.null(old) && (old$has_mem || !has_mem)) return(invisible(old$id))
  if (!is.null(old)) {
    shared <- any(vapply(setdiff(names(.sam3_pf$spec), key),
                         function(s) identical(.sam3_pf$spec[[s]]$id, old$id), logical(1)))
    if (!shared) .sam3_pf_cancel(old$id)
  }
  id <- NULL
  if (!has_mem) {
    for (s in .sam3_pf$spec) {
      if (identical(s$image, k) && !s$has_mem && identical(s$crop, crop) &&
          !is.null(.sam3_pf$jobs[[s$id]])) { id <- s$id; break }
    }
  }
  if (is.null(id)) id <- .sam3_pf_submit(path = path, memory = if (has_mem) memory else NULL, image = k,
                                         urgent = urgent, crop = crop)
  if (is.null(id)) return(invisible(NULL))
  .sam3_pf$spec[[key]] <- list(id = id, image = k, has_mem = has_mem, memory = if (has_mem) memory else NULL,
                              crop = crop)
  invisible(id)
}

# The exemplar memory photo `k` / class `cl` was queued with (NULL when none).
.sam3_pf_memory <- function(k, cl) {
  if (!.sam3_pf_active()) return(NULL)
  s <- .sam3_pf$spec[[paste(k, cl)]]
  if (is.null(s)) NULL else s$memory
}

.sam3_pf_hint <- function(k, cl) {
  if (.sam3_pf_active()) .sam3_pf$hint <- list(k = k, cl = cl)
  invisible(NULL)
}

# Drops the jobs, queue entries and files of photos before `k`.
.sam3_pf_forget_before <- function(k) {
  if (!.sam3_pf_active()) return(invisible(NULL))
  for (id in names(.sam3_pf$jobs)) {
    im <- .sam3_pf$jobs[[id]]$image
    if (!is.na(im) && im < k) .sam3_pf_cancel(id)
  }
  keep <- vapply(.sam3_pf$spec, function(s) s$image >= k, logical(1))
  .sam3_pf$spec <- .sam3_pf$spec[keep]
  invisible(NULL)
}

# Drops the jobs, queue entries and files of all photos but `ks`.
.sam3_pf_forget_except <- function(ks) {
  if (!.sam3_pf_active()) return(invisible(NULL))
  for (id in names(.sam3_pf$jobs)) {
    im <- .sam3_pf$jobs[[id]]$image
    if (!is.na(im) && !im %in% ks) .sam3_pf_cancel(id)
  }
  .sam3_pf$spec <- Filter(function(s) s$image %in% ks, .sam3_pf$spec)
  invisible(NULL)
}

# Drops every job of photo `k` (encodings and searches): its parts changed (editor command
# `tiles`), so the jobs, named by part, would hand out the features of the old parts.
.sam3_pf_forget_photo <- function(k) {
  if (!.sam3_pf_active()) return(invisible(NULL))
  same <- function(im) length(im) == 1L && !is.na(im) && identical(as.character(im), as.character(k))
  for (id in names(.sam3_pf$jobs)) if (same(.sam3_pf$jobs[[id]]$image)) .sam3_pf_cancel(id)
  .sam3_pf$spec <- Filter(function(s) !same(s$image), .sam3_pf$spec)
  invisible(NULL)   # searches ahead (.sam3_pf$dec) point to cancelled jobs: read as missing
}

# Waits for the jobs of photo `k` that are still in the queue or running (`cl`: only those
# parts). `progress(done, total)` is called before each wait.
.sam3_pf_wait_photo <- function(k, progress = NULL, cl = NULL) {
  if (!.sam3_pf_active()) return(invisible(FALSE))
  # encoder jobs only (the decoder jobs are awaited by .sam3_pf_decoded())
  ids <- names(Filter(function(j) identical(j$image, k) && identical(j$status, "sent") &&
                        !identical(j$type, "detect"), .sam3_pf$jobs))
  if (!is.null(cl)) {
    ids <- intersect(ids, unlist(lapply(paste(k, cl), function(s) .sam3_pf$spec[[s]]$id)))
  }
  # a job somebody waits for goes ahead of the queue
  for (id in ids) {
    q <- .sam3_pf$jobs[[id]]$queue_file
    if (startsWith(basename(q), "5_") && file.exists(q)) {
      q1 <- file.path(dirname(q), sub("^5_", "1_", basename(q)))
      if (isTRUE(suppressWarnings(file.rename(q, q1)))) .sam3_pf$jobs[[id]]$queue_file <- q1
    }
  }
  t0 <- Sys.time()
  for (i in seq_along(ids)) {
    if (!is.null(progress) && !file.exists(.sam3_pf$jobs[[ids[i]]]$file)) progress(i, length(ids))
    if (!isTRUE(.sam3_pf_wait(ids[i], quiet = !is.null(progress))) || !.sam3_pf_active()) break
  }
  if (.sam3_pf_active()) {
    .sam3_pf$wait_acc <- .sam3_pf_wait_total() + as.numeric(difftime(Sys.time(), t0, units = "secs"))
  }
  invisible(TRUE)
}

# Waits for job `id`; TRUE when its file is ready.
.sam3_pf_wait <- function(id, timeout = 900, quiet = FALSE) {
  jb <- .sam3_pf$jobs[[id]]
  if (is.null(jb)) return(FALSE)
  t0 <- Sys.time()
  told <- FALSE
  beat <- 0
  last_alive <- t0
  repeat {
    if (file.exists(jb$file)) return(TRUE)
    err <- paste0(jb$file, ".err")
    if (file.exists(err)) {
      return(.sam3_pf_fail(paste(readLines(err, warn = FALSE), collapse = " ")))
    }
    now <- Sys.time()
    if (as.numeric(difftime(now, last_alive, units = "secs")) > 1) {
      if (!.sam3_pf_alive()) return(FALSE)
      last_alive <- now
    }
    waited <- as.numeric(difftime(now, t0, units = "secs"))
    if (!told && !isTRUE(quiet) && waited > 1.5) {
      cli::cli_alert_info("Waiting for the background SAM 3 encoder...")
      told <- TRUE
    }
    beat <- .sam3_pf_heartbeat(waited, beat)
    if (waited > timeout) return(.sam3_pf_fail("no answer after 15 minutes"))
    Sys.sleep(0.05)
  }
}

.sam3_pf_load <- function(id, vision_path) {
  jb <- .sam3_pf$jobs[[id]]
  isTRUE(tryCatch(sam3_vision_load_cpp(jb$file, vision_path), error = function(e) FALSE))
}

# The features of job `id` are in the cache: its file is no longer needed.
.sam3_pf_used <- function(id) {
  jb <- .sam3_pf$jobs[[id]]
  if (!is.null(jb)) {
    # keep the timing of the encode for the annotation log (.sam3_pf_encode_info())
    tf <- paste0(jb$file, ".time")
    tm <- suppressWarnings(tryCatch(as.numeric(strsplit(readLines(tf, warn = FALSE)[1], " ")[[1]]),
                                    error = function(e) NULL))
    if (length(tm) == 3L && !is.na(jb$image)) {
      .sam3_pf$enc <- rbind(.sam3_pf$enc, data.frame(image = jb$image, start = tm[1], end = tm[2],
                                                     vision_sec = tm[3]))
    }
    unlink(c(jb$file, tf), force = TRUE)
    .sam3_pf$jobs[[id]]$status <- "loaded"
  }
  TRUE
}

# Seconds the interactive session has waited for the background encoder so far.
.sam3_pf_wait_total <- function() {
  w <- .sam3_pf$wait_acc
  if (is.null(w)) 0 else w
}

# Background encodes used for photo `k`: list(sec, start, end), wall-clock seconds since
# 1970 (NA when photo k was not encoded in the background).
.sam3_pf_encode_info <- function(k) {
  e <- .sam3_pf$enc
  e <- if (is.null(e)) NULL else e[e$image %in% k, , drop = FALSE]
  if (is.null(e) || !nrow(e)) return(list(sec = NA_real_, start = NA_real_, end = NA_real_))
  list(sec = sum(e$end - e$start), start = min(e$start), end = max(e$end))
}

# Puts the vision features of `tensor` in this session's cache, from the background
# encoder. TRUE when they are there (the vision session is then never created here);
# FALSE when the background encoder is off or encodes another graph.
.sam3_pf_ensure <- function(tensor, size, vision_path) {
  if (!.sam3_pf_active()) return(FALSE)
  # time spent here (waiting for the background encoder and reading its features) is
  # summed in .sam3_pf$wait_acc for the annotation log
  t0 <- Sys.time()
  on.exit(.sam3_pf$wait_acc <- .sam3_pf_wait_total() +
            as.numeric(difftime(Sys.time(), t0, units = "secs")), add = TRUE)
  if (!identical(tolower(normalizePath(vision_path, winslash = "/", mustWork = FALSE)), .sam3_pf$vision_norm) ||
      !identical(as.integer(size), .sam3_pf$cfg$size)) {
    # the session moved to other graphs (e.g. the CPU after a GPU failure): the worker
    # would only hold GPU memory
    .sam3_pf_stop()
    return(FALSE)
  }
  cached <- function() isTRUE(tryCatch(sam3_vision_cached_cpp(tensor, size, size, vision_path),
                                       error = function(e) FALSE))
  if (cached()) return(TRUE)
  if (!.sam3_pf_alive()) return(FALSE)
  # the job queued for this photo and class first, then the finished jobs of the photo
  h <- .sam3_pf$hint
  if (!is.null(h)) {
    s <- .sam3_pf$spec[[paste(h$k, h$cl)]]
    if (!is.null(s) && !is.null(.sam3_pf$jobs[[s$id]]) &&
        !identical(.sam3_pf$jobs[[s$id]]$status, "loaded")) {
      if (.sam3_pf_wait(s$id) && .sam3_pf_load(s$id, vision_path) && cached()) return(.sam3_pf_used(s$id))
    }
    for (id in names(.sam3_pf$jobs)) {
      jb <- .sam3_pf$jobs[[id]]
      if (!.sam3_pf_active()) return(FALSE)
      if (is.null(jb) || !identical(jb$image, h$k) || identical(jb$status, "loaded") ||
          identical(jb$type, "detect") || !file.exists(jb$file)) next
      if (.sam3_pf_load(id, vision_path) && cached()) return(.sam3_pf_used(id))
    }
  }
  if (!.sam3_pf_active()) return(FALSE)
  # not prefetched: encode it now in the background session, ahead of the queue
  id <- .sam3_pf_submit(tensor = as.numeric(tensor),
                        image = if (!is.null(h)) h$k else NA_integer_, urgent = TRUE)
  if (is.null(id)) return(FALSE)
  .sam3_pf_wait(id) && .sam3_pf_load(id, vision_path) && cached() && .sam3_pf_used(id)
}

# While the session waits for the background process: a line after 8 s and then every
# 15 s, so a long wait (the first image, when the process also loads the encoder on the GPU,
# or a slow CPU) is not taken for a freeze. `last`: seconds of the last line (0: none yet).
.sam3_pf_heartbeat <- function(waited, last, what = "encoding") {
  if (waited < 8 || (last > 0 && waited - last < 15)) return(last)
  # the note on loading the encoder: once per background process, before anything was encoded
  first <- (is.null(.sam3_pf$enc) || !nrow(.sam3_pf$enc)) && !isTRUE(.sam3_pf$load_noted)
  if (first) .sam3_pf$load_noted <- TRUE
  cli::cli_alert_info(paste0(
    "SAM 3: the background process is still ", what, " (", round(waited), " s)",
    if (first) "; the first image also loads the encoder, which can take a minute or more on smaller GPUs and on the CPU" else "",
    "..."))
  waited
}
