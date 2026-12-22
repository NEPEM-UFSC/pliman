# Windows paths --------------------------------------------------------------
#
# R parses "\" inside a string as the start of an escape sequence. A path such as
# "F:\minneapple" is a parse error ('\m' is an unrecognized escape) that no function can
# catch, but "D:\novo\teste" parses silently into "D:" + newline + "ovo" + tab + "este".
# .fix_path() turns back slashes into forward slashes and rebuilds the letters lost to
# single-character escapes; .fix_path_args() applies it to the path-like arguments that the
# user supplied to an exported function; pliman_path() reads a path copied from the file
# explorer, so that it never has to be typed inside quotes.

# Names of arguments that hold file or folder paths (or model names/URLs, which are left
# unchanged unless they contain a back slash or a control character).
.path_arg_names <- c("path", "dir", "folder", "file", "files", "filename", "out_dir",
                     "output_dir", "dest", "dir_original", "dir_processed", "input_dir",
                     "dataset_dir", "dataset", "labels_dir", "images_dir", "image_dir", "img",
                     "image", "images", "video", "model", "weights", "model_dir", "save_dir",
                     "output_folder", "data", "datasets", "data_dir", "input", "models",
                     "output")

# Control characters produced by single-character escapes and the letter each one replaced.
.escape_letters <- c("\a" = "a", "\b" = "b", "\f" = "f", "\n" = "n", "\r" = "r",
                     "\t" = "t", "\v" = "v")

#' Normalize a path typed with Windows back slashes
#'
#' Replaces back slashes with forward slashes and, when the string holds control characters
#' left by escapes such as `\n` or `\t` (e.g. `"D:\novo\teste"`), rebuilds the original
#' letters and warns.
#' @param x A character vector; other types are returned unchanged.
#' @param arg Optional name of the argument, used in the warning.
#' @return `x` with forward slashes.
#' @noRd
.fix_path <- function(x, arg = NULL) {
  if (!is.character(x) || !length(x)) return(x)
  ok <- !is.na(x)
  ctrl <- ok & grepl("[[:cntrl:]]", x)
  if (any(ctrl)) {
    for (k in names(.escape_letters)) {
      x[ctrl] <- gsub(k, paste0("/", .escape_letters[[k]]), x[ctrl], fixed = TRUE)
    }
    x[ctrl] <- gsub("\\", "/", x[ctrl], fixed = TRUE)
    lab <- if (is.null(arg)) "A path" else paste0("Argument {.arg ", arg, "}")
    left <- grepl("[[:cntrl:]]", x[ctrl])
    cli::cli_alert_warning(paste0(
      lab, " contained control characters, probably Windows back slashes read as escape ",
      "sequences (e.g. {.code \\n}, {.code \\t}); interpreted as {.path {x[ctrl]}}."))
    if (any(left)) {
      cli::cli_alert_warning(
        "Some characters could not be recovered (e.g. octal escapes such as {.code \\1}).")
    }
    cli::cli_alert_info(paste0(
      "Write paths with {.code /}, as a raw string {.code r\"(C:\\folder)\"}, ",
      "or use {.fn pliman_path} to paste a copied path."))
  }
  has_bs <- ok & grepl("\\", x, fixed = TRUE)
  if (any(has_bs)) x[has_bs] <- gsub("\\", "/", x[has_bs], fixed = TRUE)
  x
}

#' Apply .fix_path() to the path-like arguments of the calling function
#'
#' Called as the first line of exported functions. Only arguments that the user supplied
#' (not missing) and that evaluate to character are touched, and they are reassigned only
#' when their value changes, so `missing()` and lazy defaults keep working.
#' @param names Argument names to consider.
#' @param env The frame of the calling function.
#' @return Invisibly, the names of the arguments that were changed.
#' @noRd
.fix_path_args <- function(names = .path_arg_names, env = parent.frame()) {
  fn <- sys.function(sys.parent())
  args <- intersect(names(formals(fn)), names)
  changed <- character()
  for (a in args) {
    is_missing <- tryCatch(eval(call("missing", as.name(a)), env), error = function(e) TRUE)
    if (isTRUE(is_missing)) next
    val <- tryCatch(get(a, envir = env, inherits = FALSE), error = function(e) NULL)
    if (!is.character(val) || !length(val)) next
    if (!any(grepl("\\", val, fixed = TRUE) | grepl("[[:cntrl:]]", val), na.rm = TRUE)) next
    new <- .fix_path(val, arg = a)
    attributes(new) <- attributes(val)
    if (!identical(new, val)) {
      assign(a, new, envir = env)
      changed <- c(changed, a)
    }
  }
  invisible(changed)
}

#' Paste a file or folder path copied from the file explorer
#'
#' In R, a back slash inside a string starts an escape sequence, so a Windows path pasted
#' between quotes either fails to parse (`"F:\minneapple"`: \emph{'\\m' is an unrecognized
#' escape}) or is silently corrupted (`"D:\novo\teste"` holds a newline and a tab). No
#' function can repair the first case, because the error happens before the function is
#' called. `pliman_path()` avoids typing the path: copy it in the file explorer (on Windows,
#' select the file or folder and press `Ctrl+Shift+C`, or use *Copy as path*; on macOS,
#' `Option+Command+C` in Finder) and call `pliman_path()` with no argument. The clipboard is
#' read, surrounding quotes and spaces are removed and back slashes become forward slashes.
#'
#' Every \pkg{pliman} function that takes a path (arguments such as `dir`, `path`, `file`,
#' `out_dir`, `video` or `model`) already turns back slashes into forward slashes and
#' rebuilds the letters lost to escapes such as `\n` or `\t`, with a warning. Paths can also
#' be written with forward slashes (`"F:/minneapple"`), with doubled back slashes
#' (`"F:\\\\minneapple"`) or as raw strings (`r"(F:\minneapple)"`, R >= 4.0).
#'
#' @param path A path as text. If `NULL` (default) the path is read from the clipboard.
#'   Several lines (several files copied at once) give a vector of paths.
#' @param must_exist Logical. If `TRUE`, stop when a path does not exist. Defaults to
#'   `FALSE`.
#' @return A character vector of normalized paths with forward slashes.
#' @export
#' @examples
#' pliman_path("C:\\Users\\me\\photos")
#' pliman_path('"F:\\minneapple\\detection_yolo"')   # quotes from "Copy as path"
#' \dontrun{
#' # copy a folder path in the file explorer, then
#' yolo_dataset_preview(pliman_path())
#' }
pliman_path <- function(path = NULL, must_exist = FALSE) {
  if (is.null(path)) {
    path <- .read_clipboard()
    if (!length(path) || all(!nzchar(trimws(path)))) {
      cli::cli_abort(c("The clipboard is empty.",
                       "i" = "Copy a file or folder path first (Windows: {.kbd Ctrl+Shift+C} in the file explorer)."))
    }
  }
  if (!is.character(path)) cli::cli_abort("{.arg path} must be a character vector or {.code NULL}.")
  path <- trimws(path)
  path <- path[nzchar(path)]
  path <- sub("^file:///?", "", path)
  path <- sub("^[\"'](.*)[\"']$", "\\1", path)
  path <- .fix_path(path)
  path <- sub("(.)/+$", "\\1", path)
  if (isTRUE(must_exist)) {
    miss <- path[!file.exists(path)]
    if (length(miss)) cli::cli_abort("Path{?s} not found: {.path {miss}}")
  }
  path
}

#' Read text from the system clipboard
#' @return A character vector, one element per line.
#' @noRd
.read_clipboard <- function() {
  sys <- Sys.info()[["sysname"]]
  out <- tryCatch({
    if (sys == "Windows") {
      utils::readClipboard()
    } else if (sys == "Darwin") {
      con <- pipe("pbpaste"); on.exit(close(con)); readLines(con, warn = FALSE)
    } else {
      cmd <- if (nzchar(Sys.which("wl-paste"))) "wl-paste --no-newline" else
        if (nzchar(Sys.which("xclip"))) "xclip -o -selection clipboard" else
          if (nzchar(Sys.which("xsel"))) "xsel --clipboard --output" else NA_character_
      if (is.na(cmd)) {
        cli::cli_abort(c("No clipboard tool found.", "i" = "Install {.code xclip}, {.code xsel} or {.code wl-clipboard}, or pass {.arg path}."))
      }
      con <- pipe(cmd); on.exit(close(con)); readLines(con, warn = FALSE)
    }
  }, error = function(e) {
    if (inherits(e, "rlang_error")) stop(e)
    cli::cli_abort(c("Could not read the clipboard.", "x" = conditionMessage(e)))
  })
  if (is.null(out)) character() else enc2utf8(as.character(out))
}
