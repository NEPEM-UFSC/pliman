# Live camera capture through ffmpeg (Linux, macOS and, optionally, Windows).
#
# On Windows the default camera backend is Media Foundation (native_camera.cpp). On Linux
# and macOS, and on Windows with `backend = "ffmpeg"`, frames are read from an ffmpeg
# child process that opens the device (v4l2, avfoundation or dshow) and writes raw RGB
# frames to a pipe drained by a C++ thread (ffmpeg_camera.cpp).

# Path of the ffmpeg executable: option `pliman.ffmpeg`, then the environment variable
# `PLIMAN_FFMPEG`, then `ffmpeg` on the PATH. Returns "" when none is found.
.ffmpeg_bin <- function(required = TRUE) {
  bin <- getOption("pliman.ffmpeg", Sys.getenv("PLIMAN_FFMPEG", ""))
  if (!nzchar(bin)) bin <- unname(Sys.which("ffmpeg"))
  if (nzchar(bin) && !file.exists(bin)) {
    found <- unname(Sys.which(bin))
    bin <- if (nzchar(found)) found else ""
  }
  if (!nzchar(bin) && isTRUE(required)) {
    os <- .camera_os()
    cli::cli_abort(c(
      "x" = "Live camera capture on this system requires the {.code ffmpeg} program, which was not found.",
      "i" = switch(os,
        linux = "Install it with your package manager, e.g. {.code sudo apt install ffmpeg} (Debian/Ubuntu) or {.code sudo dnf install ffmpeg} (Fedora).",
        macos = "Install it with Homebrew: {.code brew install ffmpeg}.",
        "Download a build from {.url https://ffmpeg.org/download.html} and add it to the PATH."
      ),
      "i" = "Or point pliman to the executable with {.code options(pliman.ffmpeg = \"/path/to/ffmpeg\")}."
    ))
  }
  bin
}

.camera_os <- function() {
  if (.Platform$OS.type == "windows") return("windows")
  if (identical(Sys.info()[["sysname"]], "Darwin")) return("macos")
  "linux"
}

# Runs ffmpeg and returns its standard error (where device lists and stream info go).
.ffmpeg_stderr <- function(bin, args, timeout = 20) {
  out <- suppressWarnings(tryCatch(
    system2(bin, shQuote(args), stdout = TRUE, stderr = TRUE, timeout = timeout),
    error = function(e) character(0)
  ))
  as.character(out)
}

# Parsers are separate from the system calls so that they can be tested with saved output.
.parse_avfoundation_devices <- function(lines) {
  start <- grep("AVFoundation video devices", lines, fixed = TRUE)
  if (length(start) == 0L) return(data.frame(id = integer(0), name = character(0), device = character(0)))
  end <- grep("AVFoundation audio devices", lines, fixed = TRUE)
  end <- if (length(end)) end[end > start[1]][1] else NA_integer_
  if (is.na(end)) end <- length(lines) + 1L
  seg <- lines[seq.int(start[1] + 1L, length.out = max(0L, end - start[1] - 1L))]
  m <- regmatches(seg, regexec("\\]\\s*\\[(\\d+)\\]\\s*(.+?)\\s*$", seg))
  m <- m[lengths(m) == 3L]
  ids <- as.integer(vapply(m, `[`, "", 2L))
  nms <- vapply(m, `[`, "", 3L)
  data.frame(id = ids, name = nms, device = as.character(ids), stringsAsFactors = FALSE)
}

.parse_dshow_devices <- function(lines) {
  nms <- character(0)
  tagged <- grep("\"\\s*\\(video\\)\\s*$", lines, value = TRUE)
  if (length(tagged)) {
    nms <- sub("^[^\"]*\"(.*)\"\\s*\\(video\\)\\s*$", "\\1", tagged)
  } else {
    # older ffmpeg: a "DirectShow video devices" section with one quoted name per line
    start <- grep("DirectShow video devices", lines, fixed = TRUE)
    end <- grep("DirectShow audio devices", lines, fixed = TRUE)
    if (length(start)) {
      stop_at <- if (length(end)) end[1] - 1L else length(lines)
      seg <- lines[seq.int(start[1] + 1L, length.out = max(0L, stop_at - start[1]))]
      seg <- seg[!grepl("Alternative name", seg, fixed = TRUE)]
      seg <- grep("\"[^\"]+\"", seg, value = TRUE)
      nms <- sub("^[^\"]*\"([^\"]+)\".*$", "\\1", seg)
    }
  }
  data.frame(id = seq_along(nms) - 1L, name = nms, device = if (length(nms)) paste0("video=", nms) else character(0),
             stringsAsFactors = FALSE)
}

.list_v4l2_devices <- function() {
  empty <- data.frame(id = integer(0), name = character(0), device = character(0))
  nodes <- Sys.glob("/sys/class/video4linux/video*")
  if (length(nodes)) {
    ids <- suppressWarnings(as.integer(sub("^video", "", basename(nodes))))
    keep <- !is.na(ids)
    nodes <- nodes[keep]
    ids <- ids[keep]
    rd <- function(f) {
      if (!file.exists(f)) return(NA_character_)
      x <- tryCatch(readLines(f, n = 1L, warn = FALSE), error = function(e) character(0))
      if (length(x)) trimws(x[1]) else NA_character_
    }
    nms <- vapply(file.path(nodes, "name"), rd, "")
    # each USB camera usually exposes two nodes (capture + metadata); the capture node
    # has index 0
    idx <- suppressWarnings(as.integer(vapply(file.path(nodes, "index"), rd, "")))
    keep <- is.na(idx) | idx == 0L
    df <- data.frame(id = ids[keep], name = ifelse(is.na(nms[keep]), paste0("video", ids[keep]), nms[keep]),
                     device = paste0("/dev/video", ids[keep]), stringsAsFactors = FALSE)
    return(df[order(df$id), , drop = FALSE])
  }
  devs <- Sys.glob("/dev/video*")
  ids <- suppressWarnings(as.integer(sub("^/dev/video", "", devs)))
  if (!length(devs) || all(is.na(ids))) return(empty)
  data.frame(id = ids[!is.na(ids)], name = basename(devs[!is.na(ids)]),
             device = devs[!is.na(ids)], stringsAsFactors = FALSE)
}

# Cameras visible to ffmpeg: data frame with `id`, `name` and `device` (the input given
# to ffmpeg). Linux does not need ffmpeg for the listing (sysfs).
.ffmpeg_list_cameras <- function(bin = NULL) {
  os <- .camera_os()
  if (os == "linux") return(.list_v4l2_devices())
  if (is.null(bin)) bin <- .ffmpeg_bin()
  if (os == "macos") {
    lines <- .ffmpeg_stderr(bin, c("-hide_banner", "-f", "avfoundation", "-list_devices", "true", "-i", ""))
    df <- .parse_avfoundation_devices(lines)
    # screen-capture entries are listed as video devices too; keep them last
    scr <- grepl("^Capture screen", df$name)
    return(rbind(df[!scr, , drop = FALSE], df[scr, , drop = FALSE]))
  }
  .parse_dshow_devices(.ffmpeg_stderr(bin, c("-hide_banner", "-list_devices", "true", "-f", "dshow", "-i", "dummy")))
}

# Input arguments (everything up to and including `-i <device>`).
.ffmpeg_camera_input <- function(device, width = 0L, height = 0L, fps = NULL) {
  os <- .camera_os()
  size <- if (width > 0L && height > 0L) c("-video_size", paste0(width, "x", height)) else NULL
  extra <- getOption("pliman.ffmpeg_camera_args", NULL)
  rate <- if (!is.null(fps) && is.finite(fps) && fps > 0) c("-framerate", format(fps)) else NULL
  switch(os,
    linux = c("-f", "v4l2", rate, size, extra, "-i", device),
    # avfoundation rejects its default rate (29.97) on most cameras; ask for 30
    macos = c("-f", "avfoundation", if (is.null(rate)) c("-framerate", "30") else rate, size, extra,
              "-i", paste0(device, ":none")),
    windows = c("-f", "dshow", "-rtbufsize", "64M", rate, size, extra, "-i", device)
  )
}

# Frame size delivered by a camera: decodes one frame and reads the stream line.
.ffmpeg_probe_size <- function(bin, input_args) {
  lines <- .ffmpeg_stderr(bin, c("-hide_banner", "-nostdin", input_args, "-frames:v", "1", "-f", "null", "-"))
  .parse_ffmpeg_video_size(lines)
}

.parse_ffmpeg_video_size <- function(lines) {
  st <- grep("Stream #.*Video:", lines, value = TRUE)
  for (s in st) {
    m <- regmatches(s, regexec("[^0-9A-Za-z](\\d{2,5})x(\\d{2,5})([^0-9A-Za-z]|$)", s))[[1]]
    if (length(m) >= 3L) return(list(ok = TRUE, width = as.integer(m[2]), height = as.integer(m[3]), log = lines))
  }
  list(ok = FALSE, width = 0L, height = 0L, log = lines)
}

# Opens a camera through ffmpeg. `cam` is one row of .ffmpeg_list_cameras(). Returns a
# list with the external pointer, the frame size and the backend name.
.ffmpeg_open_camera <- function(cam, width = 0L, height = 0L, fps = NULL) {
  bin <- .ffmpeg_bin()
  in_args <- .ffmpeg_camera_input(cam$device, width, height, fps)
  if (width > 0L && height > 0L) {
    out_w <- as.integer(width)
    out_h <- as.integer(height)
  } else {
    pr <- .ffmpeg_probe_size(bin, in_args)
    if (!pr$ok) {
      .ffmpeg_camera_abort(cam, pr$log)
    }
    out_w <- pr$width
    out_h <- pr$height
  }
  # the output size is forced so that the frame size read from the pipe is known even
  # when the device does not honour the requested resolution
  args <- c(bin, "-hide_banner", "-nostdin", "-loglevel", "error", in_args, "-an",
            "-vf", paste0("scale=", out_w, ":", out_h), "-pix_fmt", "rgb24",
            "-f", "rawvideo", "pipe:1")
  log_file <- tempfile("pliman_ffmpeg_cam_", fileext = ".log")
  ptr <- tryCatch(
    ffmpeg_camera_open_cpp(args, out_w, out_h, log_file,
                           timeout_ms = as.integer(getOption("pliman.camera_timeout", 15) * 1000)),
    error = function(e) {
      log <- if (file.exists(log_file)) readLines(log_file, warn = FALSE) else character(0)
      .ffmpeg_camera_abort(cam, c(conditionMessage(e), log))
    }
  )
  list(ptr = ptr, width = out_w, height = out_h, backend = "ffmpeg", log_file = log_file)
}

.ffmpeg_camera_abort <- function(cam, log) {
  log <- utils::tail(log[nzchar(trimws(log))], 6L)
  hint <- switch(.camera_os(),
    linux = "Check that {.path {cam$device}} exists and that your user can read it (group {.code video}).",
    macos = "Allow camera access for R/RStudio (or the terminal) in System Settings > Privacy & Security > Camera.",
    "Check that the camera is connected and not in use by another application."
  )
  cli::cli_abort(c(
    "x" = "Could not open camera [{cam$id}] {.strong {cam$name}} through ffmpeg.",
    "i" = hint,
    if (length(log)) c("i" = "ffmpeg reported:", stats::setNames(log, rep(" ", length(log))))
  ))
}

# Draws an RGB frame buffer on the R graphics device (used where no native window exists).
.show_frame_rdev <- function(bm, width, height) {
  nr <- rgb_buffer_to_native_raster_cpp(bm, as.integer(width), as.integer(height))
  grDevices::dev.hold()
  on.exit(grDevices::dev.flush())
  op <- graphics::par(mar = c(0, 0, 0, 0))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, width), ylim = c(0, height), xaxs = "i", yaxs = "i", asp = 1)
  graphics::rasterImage(nr, 0, 0, width, height, interpolate = FALSE)
  invisible(NULL)
}

# ---------------------------------------------------------------------------- display
# Native display window: Win32 on Windows, SDL2 on Linux and macOS (when pliman was built
# with SDL2). `options(pliman.window_backend = "sdl")` forces SDL2 on Windows (if compiled
# in) and `"none"` disables native windows (R graphics device). The window is an external
# pointer tagged with its backend.
.native_window_backend <- function() {
  pref <- tolower(getOption("pliman.window_backend", "auto"))
  if (identical(pref, "none")) return("none")
  win32 <- .Platform$OS.type == "windows"
  if (identical(pref, "sdl")) return(if (has_sdl_window_cpp()) "sdl" else if (win32) "win32" else "none")
  if (win32) return("win32")
  if (has_sdl_window_cpp()) "sdl" else "none"
}

# Creates the window or returns NULL (with a message) when none can be opened, e.g. SDL2
# missing, no display on a remote session, or R not on the main thread on macOS.
.vwin_create <- function(title, width, height, fullscreen = FALSE, verbose = TRUE) {
  be <- .native_window_backend()
  if (be == "none") {
    if (isTRUE(verbose) && .Platform$OS.type != "windows" && !has_sdl_window_cpp()) {
      cli::cli_alert_info("Frames are shown on the R graphics device (slow). Reinstall pliman with SDL2 available ({.code sudo apt install libsdl2-dev} or {.code brew install sdl2}) for a fast native window.")
    }
    return(NULL)
  }
  w <- tryCatch(
    if (be == "win32") {
      create_native_window_cpp(title = title, width = as.integer(width), height = as.integer(height),
                               fullscreen = isTRUE(fullscreen))
    } else {
      sdl_window_create_cpp(title = title, width = as.integer(width), height = as.integer(height),
                            fullscreen = isTRUE(fullscreen))
    },
    error = function(e) {
      if (isTRUE(verbose)) {
        cli::cli_alert_warning("Could not open a native window ({conditionMessage(e)}); using the R graphics device.")
      }
      NULL
    }
  )
  if (!is.null(w)) attr(w, "pliman_window") <- be
  w
}

.vwin_show <- function(win, bm) {
  if (identical(attr(win, "pliman_window"), "sdl")) {
    sdl_window_show_cpp(win, bm, preserve_aspect = TRUE)
  } else {
    show_native_frame_cpp(win, bm, preserve_aspect = TRUE)
  }
}

.vwin_poll <- function(win) {
  if (identical(attr(win, "pliman_window"), "sdl")) sdl_window_poll_cpp(win) else poll_native_window_cpp(win)
}

.vwin_close <- function(win) {
  if (is.null(win)) return(invisible(NULL))
  if (identical(attr(win, "pliman_window"), "sdl")) sdl_window_close_cpp(win) else close_native_window_cpp(win)
  invisible(NULL)
}
