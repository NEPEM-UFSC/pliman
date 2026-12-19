test_that("count_ppi_sample draws a reproducible simple random sample", {
  a <- count_ppi_sample(35, 5, seed = 1)
  expect_identical(a, count_ppi_sample(35, 5, seed = 1))
  expect_length(unique(a), 5)
  expect_true(all(a >= 1 & a <= 35))
  expect_false(is.unsorted(a))
  expect_error(count_ppi_sample(5, 6))
})

pop <- function() {
  M <- c(20, 25, 30, 22, 40, 18, 27, 33, 21, 26)
  tp <- fn <- rep(NA_real_, 10)
  i <- c(1, 4, 7, 9)
  tp[i] <- M[i] - c(1, 0, 2, 0)
  fn[i] <- c(0, 1, 0, 0)
  list(M = M, tp = tp, fn = fn, i = i)
}

test_that("difference method matches the closed-form estimator", {
  p <- pop()
  r <- count_ppi(p$M, tp = p$tp, fn = p$fn, method = "difference")
  d <- (p$tp + p$fn - p$M)[p$i]
  N <- 10; n <- 4
  expect_equal(r$estimate$total, sum(p$M) + N * mean(d))
  se <- N * sqrt((1 - n / N) * var(d) / n)
  expect_equal(r$estimate$upper - r$estimate$total, qt(0.975, n - 1) * se)
  expect_equal(r$estimate$reviewed_true, sum((p$tp + p$fn)[p$i]))
})

test_that("bayes method gives a sensible, reproducible interval", {
  p <- pop()
  r1 <- count_ppi(p$M, tp = p$tp, fn = p$fn, seed = 5, draws = 2000)
  r2 <- count_ppi(p$M, tp = p$tp, fn = p$fn, seed = 5, draws = 2000)
  expect_identical(r1$draws, r2$draws)
  e <- r1$estimate
  expect_true(e$lower <= e$total && e$total <= e$upper)
  # the reviewed units are known exactly; the rest holds at most M + misses
  expect_true(e$lower >= e$reviewed_true)
  expect_true(abs(e$total - sum(p$M)) < 0.1 * sum(p$M))
  expect_s3_class(r1, "count_ppi")
  expect_equal(nrow(r1$parameters), 4)
  expect_output(print(r1), "precision")
})

test_that("a perfect review of a perfect model still gives a non-degenerate interval", {
  M <- rep(30, 20); tp <- fn <- rep(NA_real_, 20)
  i <- 1:5; tp[i] <- 30; fn[i] <- 0
  r <- count_ppi(M, tp = tp, fn = fn, seed = 1)
  expect_true(r$estimate$upper > r$estimate$lower)
  expect_warning(count_ppi(M, tp = tp, fn = fn, method = "difference"), NA)
})

test_that("all units reviewed gives the exact total", {
  M <- c(10, 12, 9); tp <- c(9, 12, 9); fn <- c(1, 0, 2)
  expect_message(r <- count_ppi(M, tp = tp, fn = fn, seed = 1), "exactly")
  expect_equal(c(r$estimate$lower, r$estimate$total, r$estimate$upper), rep(33, 3))
})

test_that("fp can replace tp and inputs are checked", {
  p <- pop()
  fp <- ifelse(is.na(p$tp), NA, p$M - p$tp)
  a <- count_ppi(p$M, fp = fp, fn = p$fn, method = "difference")
  b <- count_ppi(p$M, tp = p$tp, fn = p$fn, method = "difference")
  expect_equal(a$estimate$total, b$estimate$total)
  expect_error(count_ppi(p$M, tp = p$tp))
  bad <- p$tp; bad[1] <- p$M[1] + 1
  expect_error(count_ppi(p$M, tp = bad, fn = p$fn))
  one <- rep(NA_real_, 10); one[1] <- 20
  fn1 <- rep(NA_real_, 10); fn1[1] <- 0
  expect_error(count_ppi(p$M, tp = one, fn = fn1), "2 reviewed")
})

test_that("an image_review_dl result is read by tile", {
  pts <- data.frame(id = c(1, 2, 3, NA, 4, 5, 6), x = 1:7, y = 1:7, class = "a",
                    score = 0.9, tile = c(1, 1, 2, 2, 3, 4, 4), mode = "edit",
                    status = c("TP", "FP", "TP", "FN", "pending", "pending", "pending"))
  rv <- structure(list(points = pts,
                       state = list(grid = list(ncol = 2, nrow = 2),
                                    tiles = list(`1` = list(), `2` = list()))),
                  class = "image_review_dl")
  u <- pliman:::.ppi_units(rv, NULL, NULL, NULL, NULL)
  expect_equal(u$M, c(2, 1, 1, 2))
  expect_equal(u$tp, c(1, 1, NA, NA))
  expect_equal(u$fn, c(0, 1, NA, NA))
  r <- count_ppi(rv, method = "difference")
  expect_equal(r$estimate$reviewed_true, 3)
})
