# utils_count_ppi.R - total counts with valid uncertainty from model predictions plus a
# human review of a random sample of units (prediction-powered inference).

#' Total count with a confidence interval from detections and a reviewed sample
#'
#' @description
#' A detector applied to every unit of a survey (photos, tiles of a mosaic, plots) gives a
#' count that is fast but carries false positives and missed objects. `count_ppi()` combines
#' the model's detections on **all** units with a human review of a **random sample** of
#' them (for instance with [image_review_dl()]) to estimate the true total and give an
#' interval with the stated coverage, however good or bad the model is. This is
#' prediction-powered inference (Angelopoulos et al., 2023) for a finite population.
#'
#' @details
#' **Notation.** The survey has \eqn{N} units. For unit \eqn{i} the model returns
#' \eqn{M_i} detections. The true count is \eqn{Y_i = T_i + F_i}, where \eqn{T_i \le M_i}
#' are the true positives (so \eqn{M_i - T_i} are false positives) and \eqn{F_i} the objects
#' the model missed. A simple random sample \eqn{S} of \eqn{n} units is reviewed, which
#' reveals \eqn{T_i} and \eqn{F_i} for \eqn{i \in S}. The target is the finite-population
#' total \eqn{Y = \sum_{i=1}^N Y_i = \sum_{i \in S} Y_i + \sum_{i \notin S} Y_i}, of which
#' only the second sum is unknown.
#'
#' **`method = "bayes"` (default): hierarchical model with overdispersion.**
#' The precision and the miss rate vary between units (lighting, background, crowding), so
#' errors cluster in a few units. The model is
#' \deqn{T_i \mid M_i, p_i \sim \mathrm{Binomial}(M_i, p_i), \quad p_i \sim \mathrm{Beta}\big(\pi(1-\rho)/\rho,\ (1-\pi)(1-\rho)/\rho\big)}
#' \deqn{F_i \mid \lambda_i \sim \mathrm{Poisson}(\lambda_i E_i), \quad \lambda_i \sim \mathrm{Gamma}(1/\phi,\ \text{rate} = 1/(\phi\mu))}
#' so that marginally \eqn{T_i} is Beta-binomial with mean precision \eqn{\pi} and
#' intra-unit correlation \eqn{\rho}, and \eqn{F_i} is negative binomial with mean
#' \eqn{\mu E_i} and variance \eqn{\mu E_i (1 + \phi \mu E_i)}, where \eqn{E_i} is the
#' exposure (by default \eqn{\max(M_i, 1)}). \eqn{\rho \to 0} and \eqn{\phi \to 0} recover
#' the binomial and Poisson models. Priors: \eqn{\pi \sim \mathrm{Beta}(1/2, 1/2)}
#' (Jeffreys), \eqn{\rho \sim \mathrm{Beta}(1, b_\rho)} with \eqn{b_\rho} set so that
#' \eqn{P(\rho > 0.2) = 0.05}, \eqn{p(\mu) \propto \mu^{-1/2}} (Jeffreys, on
#' \eqn{[10^{-5}, 1]}) and a half-normal prior on the coefficient of variation
#' \eqn{\sqrt{\phi}} with \eqn{P(\sqrt{\phi} > 1.5) = 0.05}. The two parts of the likelihood
#' factorize, and each joint posterior of two hyperparameters is computed exactly on a grid
#' (no MCMC). The interval is the equal-tailed interval of the posterior predictive
#' distribution of \eqn{Y}, simulated by drawing hyperparameters from the grid posterior,
#' then \eqn{p_j, \lambda_j} and \eqn{T_j, F_j} for every unit not reviewed.
#'
#' **`method = "difference"`: design-based PPI.** The difference estimator
#' \deqn{\hat Y = \sum_{i=1}^N M_i + \frac{N}{n}\sum_{i \in S} (Y_i - M_i), \qquad
#' \widehat{\mathrm{Var}}(\hat Y) = N^2 \left(1 - \frac{n}{N}\right) \frac{s_d^2}{n}}
#' with \eqn{s_d^2} the sample variance of \eqn{d_i = Y_i - M_i} and a Student \eqn{t_{n-1}}
#' interval. It is unbiased under simple random sampling whatever the model, but with a good
#' detector most \eqn{d_i} are 0, \eqn{s_d^2} is often 0 or near it in small samples and the
#' interval is far too narrow (on 35 flax photos, 5 reviewed: 70% coverage for a nominal
#' 95%). Use it with many reviewed units or as a comparison.
#'
#' **Design.** Both methods require that the reviewed units be a simple random sample of
#' the units, drawn before looking at the detections: use [count_ppi_sample()] to draw them
#' and pass the result to `tiles` in [image_review_dl()]. Reviewing the units that look
#' worst (or best) biases the estimate.
#'
#' @param x The result of [image_review_dl()] (units are its tiles; reviewed tiles give
#'   \eqn{T_i}, \eqn{F_i}; tiles not reviewed give \eqn{M_i} only), the result of
#'   [yolo_dataset_proposals()] or the folder of a dataset labeled by
#'   [yolo_dataset_export()] with a YOLO model (units are its images; the reviewed ones are
#'   those corrected with [yolo_dataset_review()]), or a numeric vector with the number of
#'   detections \eqn{M_i} of every unit.
#' @param tp,fp,fn When `x` is numeric: true positives, false positives and missed objects
#'   of every unit, `NA` for units not reviewed (`tp + fp` must equal `x` in reviewed
#'   units). `fp` can be omitted (taken as `x - tp`).
#' @param class With an [image_review_dl()] result, the class to count (`NULL`: all).
#' @param level Interval level. Default `0.95`.
#' @param method `"bayes"` (default) or `"difference"`. See Details.
#' @param exposure Exposure \eqn{E_i} of every unit for the missed objects (e.g. tile
#'   area). `NULL` (default) uses \eqn{\max(M_i, 1)}.
#' @param draws Number of posterior predictive draws. Default `4000`.
#' @param prior_rho,prior_cv Prior upper 95% quantiles of the intra-unit correlation of
#'   the precision (\eqn{\rho}, default `0.2`) and of the coefficient of variation of the
#'   miss rate between units (\eqn{\sqrt\phi}, default `1.5`). Larger values are less
#'   informative and give wider intervals.
#' @param seed Optional seed for the predictive draws (the result is then reproducible).
#' @return An object of class `count_ppi`, a list with `estimate` (a one-row
#'   `data.frame`: `N`, `n`, `model_total`, `reviewed_model`, `reviewed_true`, `total`,
#'   `lower`, `upper`, `level`, `method`), `parameters` (posterior median and interval of
#'   \eqn{\pi}, \eqn{\rho}, \eqn{\mu}, \eqn{\phi}; for `"difference"` the standard
#'   error), `draws` (posterior predictive draws of the total, `"bayes"` only) and `units`
#'   (the data by unit).
#' @references
#' Angelopoulos, A.N., Bates, S., Fannjiang, C., Jordan, M.I., Zrnic, T. (2023).
#' Prediction-powered inference. Science 382, 669-674. \doi{10.1126/science.adi6000}
#'
#' Särndal, C.-E., Swensson, B., Wretman, J. (1992). Model Assisted Survey Sampling.
#' Springer, New York.
#'
#' Gelman, A., Carlin, J.B., Stern, H.S., Dunson, D.B., Vehtari, A., Rubin, D.B. (2013).
#' Bayesian Data Analysis, 3rd ed. CRC Press (chapter 5, hierarchical models).
#' @seealso [count_ppi_sample()], [image_review_dl()], [yolo_dataset_proposals()]
#' @export
#' @examples
#' # 20 photos; the model's counts on all of them, 5 reviewed at random
#' set.seed(1)
#' M <- rpois(20, 30)
#' rev <- count_ppi_sample(20, 5, seed = 2)
#' tp <- fn <- rep(NA, 20)
#' tp[rev] <- M[rev] - c(0, 1, 0, 0, 2)   # false positives found in the review
#' fn[rev] <- c(0, 0, 1, 0, 0)            # missed objects added in the review
#' res <- count_ppi(M, tp = tp, fn = fn, seed = 3)
#' res
#' plot(res)
#'
#' @examplesIf interactive()
#' # With a tile review of one image
#' det <- image_detect_sahi(image_pliman("farm.jpg"), model = "yolo26n", plot = FALSE)
#' rv <- image_review_dl(det, ncol = 4, nrow = 4, tiles = count_ppi_sample(16, 4))
#' count_ppi(rv)
count_ppi <- function(x,
                      tp = NULL,
                      fp = NULL,
                      fn = NULL,
                      class = NULL,
                      level = 0.95,
                      method = c("bayes", "difference"),
                      exposure = NULL,
                      draws = 4000,
                      prior_rho = 0.2,
                      prior_cv = 1.5,
                      seed = NULL) {
  method <- match.arg(method)
  u <- .ppi_units(x, tp, fp, fn, class)
  N <- nrow(u)
  rv <- !is.na(u$tp)
  n <- sum(rv)
  if (n < 2L) cli::cli_abort("At least 2 reviewed units are needed (found {n}).")
  if (!is.numeric(level) || level <= 0 || level >= 1) cli::cli_abort("{.arg level} must be in (0, 1).")
  if (is.null(exposure)) exposure <- pmax(u$M, 1)
  if (length(exposure) != N || any(!is.finite(exposure)) || any(exposure <= 0)) {
    cli::cli_abort("{.arg exposure} must have one positive value per unit ({N}).")
  }
  u$exposure <- exposure
  if (n == N) cli::cli_alert_info("Every unit was reviewed: the total is known exactly.")
  a <- (1 - level) / 2
  est <- data.frame(N = N, n = n, model_total = sum(u$M), reviewed_model = sum(u$M[rv]),
                    reviewed_true = sum(u$tp[rv] + u$fn[rv]))
  if (method == "difference") {
    d <- (u$tp + u$fn - u$M)[rv]
    total <- sum(u$M) + N * mean(d)
    se <- N * sqrt((1 - n / N) * stats::var(d) / n)
    q <- stats::qt(1 - a, df = n - 1)
    est <- cbind(est, total = total, lower = total - q * se, upper = total + q * se,
                 level = level, method = method)
    if (stats::var(d) == 0) {
      cli::cli_alert_warning(c("All reviewed units have the same error: the design-based interval ",
                               "has zero width. Use {.code method = \"bayes\"} or review more units."))
    }
    out <- list(estimate = est, parameters = data.frame(se = se, mean_difference = mean(d)),
                draws = NULL, units = u)
    class(out) <- "count_ppi"
    return(out)
  }
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  post_p <- .ppi_post_precision(u$M[rv], u$tp[rv], prior_rho)
  post_m <- .ppi_post_miss(u$fn[rv], u$exposure[rv], prior_cv)
  hp <- post_p$cells[sample.int(nrow(post_p$cells), draws, replace = TRUE, prob = post_p$w), , drop = FALSE]
  hm <- post_m$cells[sample.int(nrow(post_m$cells), draws, replace = TRUE, prob = post_m$w), , drop = FALSE]
  rest <- which(!rv)
  tot <- rep(est$reviewed_true, draws)
  if (length(rest)) {
    al <- hp[, "pi"] * (1 - hp[, "rho"]) / hp[, "rho"]
    be <- (1 - hp[, "pi"]) * (1 - hp[, "rho"]) / hp[, "rho"]
    k <- 1 / hm[, "phi"]
    # units in chunks, so that draws x units never needs much memory
    for (ch in split(rest, ceiling(seq_along(rest) / max(1L, floor(2e6 / draws))))) {
      nu <- length(ch)
      Mj <- rep(u$M[ch], each = draws)
      pj <- stats::rbeta(draws * nu, al, be)
      Tj <- stats::rbinom(draws * nu, Mj, pj)
      lam <- stats::rgamma(draws * nu, shape = k, rate = k / (hm[, "mu"] * rep(u$exposure[ch], each = draws)))
      Fj <- stats::rpois(draws * nu, lam)
      tot <- tot + rowSums(matrix(Tj + Fj, nrow = draws))
    }
  }
  q <- stats::quantile(tot, c(a, 0.5, 1 - a), names = FALSE, type = 1)
  est <- cbind(est, total = q[2], lower = q[1], upper = q[3], level = level, method = method)
  qs <- function(v) stats::quantile(v, c(0.5, a, 1 - a), names = FALSE)
  par <- data.frame(parameter = c("precision (pi)", "intra-unit correlation (rho)",
                                  "miss rate (mu)", "miss-rate dispersion (phi)"),
                    rbind(qs(hp[, "pi"]), qs(hp[, "rho"]), qs(hm[, "mu"]), qs(hm[, "phi"])))
  names(par)[2:4] <- c("median", "lower", "upper")
  out <- list(estimate = est, parameters = par, draws = tot, units = u)
  class(out) <- "count_ppi"
  out
}

#' Draw the units to review for count_ppi()
#'
#' A simple random sample without replacement of `n` of the `N` units (photos, tiles,
#' plots), the design that [count_ppi()] assumes. Draw it **before** looking at the
#' detections and review exactly these units (for tiles of [image_review_dl()], pass it to
#' `tiles`).
#' @param N Number of units.
#' @param n Number of units to review.
#' @param seed Optional seed (report it, so the sample can be reproduced).
#' @return Sorted integer vector of the units to review.
#' @seealso [count_ppi()]
#' @export
#' @examples
#' count_ppi_sample(35, 5, seed = 2026)
count_ppi_sample <- function(N, n, seed = NULL) {
  if (!is.numeric(N) || !is.numeric(n) || n < 1 || n > N) cli::cli_abort("Need 1 <= {.arg n} <= {.arg N}.")
  if (!is.null(seed)) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  sort(sample.int(as.integer(N), as.integer(n)))
}

# Units table (M, tp, fn; NA for units not reviewed) from an image_review_dl result or vectors
.ppi_units <- function(x, tp, fp, fn, class) {
  if (inherits(x, "image_review_dl")) {
    p <- x$points
    if (!is.null(class)) p <- p[p$class %in% class, , drop = FALSE]
    g <- x$state$grid
    n_tiles <- g$ncol * g$nrow
    done <- as.integer(names(x$state$tiles))
    if (!length(done) || anyNA(done)) done <- sort(unique(p$tile[p$status %in% c("TP", "FP", "FN")]))
    cnt <- function(s) tabulate(p$tile[p$status %in% s], nbins = n_tiles)
    M <- cnt(c("TP", "FP", "pending"))
    tpv <- cnt("TP"); fnv <- cnt("FN")
    rvd <- seq_len(n_tiles) %in% done
    tpv[!rvd] <- NA; fnv[!rvd] <- NA
    return(data.frame(unit = seq_len(n_tiles), M = M, tp = tpv, fn = fnv))
  }
  if (is.character(x) && length(x) == 1L && dir.exists(x)) x <- yolo_dataset_proposals(x, class = class)
  if (inherits(x, "yolo_proposals")) {
    im <- x$images
    rv <- im$reviewed
    return(data.frame(unit = seq_len(nrow(im)), M = im$proposed,
                      tp = ifelse(rv, im$tp, NA), fn = ifelse(rv, im$fn, NA)))
  }
  if (!is.numeric(x)) cli::cli_abort("{.arg x} must be an {.fn image_review_dl} or {.fn yolo_dataset_proposals} result, a dataset folder or a numeric vector of counts.")
  N <- length(x)
  if (is.null(tp) && !is.null(fp)) tp <- x - fp
  if (is.null(tp) || is.null(fn)) cli::cli_abort("Give {.arg tp} (or {.arg fp}) and {.arg fn} for the reviewed units.")
  if (length(tp) != N || length(fn) != N) cli::cli_abort("{.arg tp} and {.arg fn} must have one value per unit ({N}), NA when not reviewed.")
  if (!is.null(fp) && any(!is.na(tp) & !is.na(fp) & tp + fp != x)) {
    cli::cli_abort("In reviewed units {.code tp + fp} must equal the number of detections.")
  }
  if (!identical(is.na(tp), is.na(fn))) cli::cli_abort("{.arg tp} and {.arg fn} must be NA in the same units.")
  if (any(x < 0) || any(tp < 0, na.rm = TRUE) || any(fn < 0, na.rm = TRUE) || any(tp > x, na.rm = TRUE)) {
    cli::cli_abort("Counts must be non-negative, with {.code tp <= x}.")
  }
  data.frame(unit = seq_len(N), M = as.numeric(x), tp = as.numeric(tp), fn = as.numeric(fn))
}

# Grid posterior of (pi, rho) for the Beta-binomial true positives
.ppi_post_precision <- function(M, tp, prior_rho) {
  keep <- M > 0
  M <- M[keep]; tp <- tp[keep]
  b_rho <- log(0.05) / log(1 - prior_rho)            # P(rho > prior_rho) = 0.05 under Beta(1, b)
  lg <- seq(-3, 14, length.out = 241)                 # logit(pi)
  lr <- seq(log(1e-4), log(0.6), length.out = 70)     # log(rho)
  g <- expand.grid(l = lg, r = lr)
  pi <- stats::plogis(g$l); rho <- exp(g$r)
  # log prior on the grid scale (Jacobians of logit and log)
  lp <- stats::dbeta(pi, 0.5, 0.5, log = TRUE) + log(pi) + log1p(-pi) +
    stats::dbeta(rho, 1, b_rho, log = TRUE) + log(rho)
  ll <- 0
  if (length(M)) {
    s <- (1 - rho) / rho
    al <- pi * s; be <- (1 - pi) * s
    for (i in seq_along(M)) ll <- ll + lbeta(tp[i] + al, M[i] - tp[i] + be) - lbeta(al, be)
  }
  w <- exp(lp + ll - max(lp + ll))
  list(cells = cbind(pi = pi, rho = rho), w = w / sum(w))
}

# Grid posterior of (mu, phi) for the negative-binomial missed objects
.ppi_post_miss <- function(fn, E, prior_cv) {
  s_cv <- prior_cv / stats::qnorm(0.975)              # half-normal scale: P(sqrt(phi) > prior_cv) = 0.05
  lm <- seq(log(1e-5), log(1), length.out = 161)      # log(mu)
  lf <- seq(log(1e-3), log(25), length.out = 60)      # log(phi)
  g <- expand.grid(m = lm, f = lf)
  mu <- exp(g$m); phi <- exp(g$f)
  cv <- sqrt(phi)
  # p(mu) ~ mu^-1/2 ; half-normal on cv = sqrt(phi): p(phi) = HN(cv) / (2 cv); Jacobians of log
  lp <- -0.5 * g$m + g$m + stats::dnorm(cv, 0, s_cv, log = TRUE) - log(2 * cv) + g$f
  ll <- 0
  k <- 1 / phi
  for (i in seq_along(fn)) ll <- ll + stats::dnbinom(fn[i], size = k, mu = mu * E[i], log = TRUE)
  w <- exp(lp + ll - max(lp + ll))
  list(cells = cbind(mu = mu, phi = phi), w = w / sum(w))
}

#' @export
print.count_ppi <- function(x, digits = 3, ...) {
  e <- x$estimate
  cli::cli_h2("Total count from {e$n} reviewed of {e$N} unit{?s} ({e$method})")
  cli::cli_bullets(c(
    "*" = sprintf("Model count (all units): %d", as.integer(e$model_total)),
    "*" = sprintf("Reviewed units: model %d, true %d", as.integer(e$reviewed_model), as.integer(e$reviewed_true)),
    "v" = sprintf("Estimated total: %s (%g%% interval %s to %s)", format(round(e$total, 1)),
                  100 * e$level, format(round(e$lower, 1)), format(round(e$upper, 1)))
  ))
  if (identical(e$method, "bayes")) {
    p <- x$parameters
    p[, 2:4] <- signif(p[, 2:4], digits)
    print(p, row.names = FALSE)
  }
  invisible(x)
}

#' @export
plot.count_ppi <- function(x, ...) {
  e <- x$estimate
  if (is.null(x$draws)) {
    graphics::plot(c(e$lower, e$upper), c(1, 1), type = "l", lwd = 3, yaxt = "n", ylab = "",
                   xlab = "Total count", xlim = range(c(e$lower, e$upper, e$model_total)), ...)
    graphics::points(e$total, 1, pch = 19)
    graphics::abline(v = e$model_total, lty = 2, col = "grey40")
    return(invisible(x))
  }
  tb <- table(x$draws)
  v <- as.numeric(names(tb))
  graphics::plot(v, as.numeric(tb) / sum(tb), type = "h", col = ifelse(v >= e$lower & v <= e$upper, "#2C7FB8", "grey75"),
                 xlab = "Total count", ylab = "Posterior predictive probability",
                 xlim = range(c(v, e$model_total)), ...)
  graphics::abline(v = e$model_total, lty = 2, col = "grey40")
  graphics::abline(v = e$total, lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.85,
                   legend = c(sprintf("estimate %g", e$total), sprintf("%g%% interval", 100 * e$level), "model count"),
                   lty = c(1, 1, 2), lwd = c(2, 6, 1), col = c("black", "#2C7FB8", "grey40"))
  invisible(x)
}
