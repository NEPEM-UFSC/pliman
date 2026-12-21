test_that("pliman_clock reads monotonic clock and info", {
  t0 <- pliman_clock()
  t1 <- pliman_clock(unit = "us")
  expect_true(is.numeric(t0) && length(t0) == 1L && is.finite(t0))
  expect_true(is.numeric(t1) && length(t1) == 1L && is.finite(t1))

  info <- pliman_clock(info = TRUE)
  expect_true(is.list(info))
  expect_identical(info$clock, "std::chrono::steady_clock")
  expect_true(isTRUE(info$is_steady))
  expect_true(is.numeric(info$resolution_ns) && info$resolution_ns > 0)
})

test_that("pliman_clock times expressions in C++ and returns value attribute", {
  tm <- pliman_clock(2.5698^(1.56^sqrt(3.56^2.56)), times = 10, unit = "us")
  expect_length(tm, 10L)
  expect_true(all(is.finite(tm) & tm >= 0))
  expect_equal(attr(tm, "value"), 2.5698^(1.56^sqrt(3.56^2.56)))
})

test_that("benchmark has minimal overhead and agrees closely with bench::mark", {
  empty_res <- benchmark(empty = NULL, warmup = 10, times = 100, memory = FALSE, gc = FALSE)
  expect_s3_class(empty_res, "pliman_bench")
  expect_lt(empty_res$median, 0.0005)

  res <- benchmark(a = 2.5698^(1.56^sqrt(3.56^2.56)), warmup = 10, times = 100)
  expect_lt(res$median, 0.002)
  expect_true(is.finite(res$itr_sec) && res$itr_sec > 0)

  if (requireNamespace("bench", quietly = TRUE)) {
    bm <- bench::mark(
      a = 2.5698^(1.56^sqrt(3.56^2.56)),
      iterations = 100,
      check = FALSE,
      memory = FALSE
    )
    bm_ms <- as.numeric(bm$median) * 1000
    expect_lt(abs(res$median - bm_ms), 0.001)
  }
})

test_that("benchmark check, units, and itr_sec scaling work correctly", {
  res_ok <- benchmark(
    a = 1 + 1,
    b = 2,
    times = 20,
    warmup = 2,
    unit = "us",
    memory = FALSE,
    check = TRUE
  )
  expect_equal(res_ok$same_result, c(TRUE, TRUE))
  expect_identical(attr(res_ok, "unit"), "us")
  expect_equal(res_ok$itr_sec[1], 1e3 / (res_ok$median[1] / 1000), tolerance = 1e-8)

  res_diff <- benchmark(
    a = 1 + 1,
    b = 1 + 2,
    times = 10,
    warmup = 1,
    unit = "ns",
    memory = FALSE,
    check = TRUE
  )
  expect_equal(res_diff$same_result, c(TRUE, FALSE))
  expect_equal(res_diff$itr_sec[1], 1e6 / (res_diff$median[1] / 1000), tolerance = 1e-8)

  res_s <- benchmark(a = 1 + 1, times = 10, unit = "s", memory = FALSE)
  expect_equal(res_s$itr_sec[1], 1e-3 / (res_s$median[1] / 1000), tolerance = 1e-8)
})

test_that("benchmark propagates R errors cleanly without crashing", {
  expect_error(
    benchmark(boom = stop("intentional benchmark error"), warmup = 0, times = 5, memory = FALSE),
    "intentional benchmark error"
  )
  expect_error(
    pliman_clock(stop("intentional clock error"), times = 5),
    "intentional clock error"
  )
})

test_that("benchmark advances RNG normally with rng = false C++ wrapper", {
  set.seed(123)
  expected_first <- runif(5)
  expected_last <- NULL
  for (i in seq_len(5)) expected_last <- runif(5)

  set.seed(123)
  tm <- pliman_clock(runif(5), times = 6)
  expect_equal(attr(tm, "value"), expected_last)
  expect_false(identical(attr(tm, "value"), expected_first))
})

test_that("benchmark and pliman_clock respect environment and list envir", {
  e <- new.env(parent = baseenv())
  e$x <- 21
  tm_env <- pliman_clock(x * 2, times = 5, envir = e)
  expect_equal(attr(tm_env, "value"), 42)

  tm_lst <- pliman_clock(y + 1, times = 5, envir = list(y = 9))
  expect_equal(attr(tm_lst, "value"), 10)

  res_lst <- benchmark(z = y + 1, times = 5, warmup = 1, memory = FALSE, check = TRUE, envir = list(y = 9))
  expect_equal(res_lst$same_result, TRUE)
})
