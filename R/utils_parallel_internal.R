# utils_parallel_internal.R - internal helper to run independent per-image tasks in
# parallel with mirai daemons (same pattern as analyze_objects()).

# Apply FUN to every element of X, in parallel when it pays off.
#
# * Runs sequentially when there are fewer than `min_n` items, when `workers` is 1, or
#   when the daemons cannot be started.
# * Reuses daemons that are already running; otherwise starts them and stops them on exit.
# * Each worker loads pliman and is limited to one OpenMP thread, so that workers do not
#   compete for the same cores.
# * Items are sent in chunks (about three per worker) to keep communication low.
# * A chunk that fails in a worker is re-run in the current session, so a transient
#   worker error never loses work; real errors are then raised normally.
# Returns a list with one element per item of X, in the original order.
.pliman_par_map <- function(X, FUN, workers = NULL, verbose = TRUE,
                            label = "Processing", min_n = 8L) {
  n <- length(X)
  if (n == 0L) return(list())

  run_seq <- function(idx) {
    show_pb <- isTRUE(verbose) && length(idx) > 1L
    if (show_pb) {
      pb <- cli::cli_progress_bar(label, total = length(idx), clear = TRUE)
      on.exit(cli::cli_progress_done(id = pb), add = TRUE)
    }
    lapply(idx, function(i) {
      r <- FUN(X[[i]])
      if (show_pb) cli::cli_progress_update(id = pb)
      r
    })
  }

  nworkers <- if (is.null(workers)) max(1L, floor(parallel::detectCores() * 0.6)) else as.integer(workers)
  eff <- min(nworkers, n)
  if (n < min_n || eff <= 1L || !requireNamespace("mirai", quietly = TRUE)) {
    return(run_seq(seq_len(n)))
  }

  st <- tryCatch(mirai::status()$daemons, error = function(e) 0L)
  existing <- if (is.numeric(st)) st else 0L
  ok <- tryCatch({
    if (existing == 0L) {
      # protect workers from a broken .Rprofile in the working directory
      empty_prof <- tempfile()
      file.create(empty_prof)
      old_prof <- Sys.getenv("R_PROFILE_USER", unset = NA)
      Sys.setenv(R_PROFILE_USER = empty_prof)
      mirai::daemons(eff)
      if (is.na(old_prof)) Sys.unsetenv("R_PROFILE_USER") else Sys.setenv(R_PROFILE_USER = old_prof)
      unlink(empty_prof)
    }
    mirai::everywhere({
      Sys.setenv(OMP_NUM_THREADS = "1")
      .libPaths(lp)
      suppressPackageStartupMessages(library(pliman))
    }, lp = .libPaths())
    TRUE
  }, error = function(e) {
    if (isTRUE(verbose)) cli::cli_alert_warning("Parallel workers unavailable ({conditionMessage(e)}); running sequentially.")
    FALSE
  })
  if (existing == 0L) on.exit(try(mirai::daemons(0), silent = TRUE), add = TRUE)
  if (!isTRUE(ok)) return(run_seq(seq_len(n)))

  n_chunks <- min(n, eff * 3L)
  chunk_id <- rep(seq_len(n_chunks), each = ceiling(n / n_chunks), length.out = n)
  chunks <- split(seq_len(n), chunk_id)
  if (isTRUE(verbose)) cli::cli_alert_info("{label}: {n} item{?s} on {eff} parallel worker{?s}...")
  mm <- mirai::mirai_map(chunks, function(idx, X, FUN) lapply(X[idx], FUN),
                         .args = list(X = X, FUN = FUN))
  res <- if (isTRUE(verbose)) mm[.progress] else mm[]

  out <- vector("list", n)
  for (k in seq_along(chunks)) {
    r <- res[[k]]
    if (inherits(r, "errorValue") || inherits(r, "miraiError") || !is.list(r)) {
      out[chunks[[k]]] <- run_seq(chunks[[k]])   # re-run the failed chunk here
    } else {
      out[chunks[[k]]] <- r
    }
  }
  out
}
