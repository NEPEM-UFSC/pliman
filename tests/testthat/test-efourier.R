# Elliptical Fourier analysis on synthetic outlines.

circ <- draw_circle(radius = 1, plot = FALSE)

test_that("efourier returns the expected structure", {
  ef <- efourier(circ, nharm = 5)
  expect_s3_class(ef, "efourier")
  expect_true(all(c("an", "bn", "cn", "dn", "a0", "c0", "nharm") %in% names(ef)))
  expect_length(ef$an, 5L)
  expect_equal(ef$nharm, 5)
})

test_that("a circle is described by the first harmonic only", {
  ef <- efourier(circ, nharm = 5)
  expect_equal(abs(ef$an[1]), 1, tolerance = 1e-4)
  expect_equal(abs(ef$dn[1]), 1, tolerance = 1e-4)
  expect_true(all(abs(c(ef$an[-1], ef$bn[-1], ef$cn[-1], ef$dn[-1])) < 1e-6))
  pw <- efourier_power(efourier(circ, nharm = 10), plot = FALSE)
  expect_equal(pw$cum_power$cum_power[1], 1, tolerance = 1e-6)
})

test_that("efourier_inv reconstructs the outline", {
  inv <- efourier_inv(efourier(circ, nharm = 5))
  expect_s3_class(inv, "iefourier")
  expect_equal(ncol(inv), 2L)
  expect_equal(unname(sqrt(rowSums(unclass(inv)^2))), rep(1, nrow(inv)),
               tolerance = 1e-4)
})

test_that("efourier_norm returns normalized coefficients", {
  nf <- efourier_norm(efourier(circ, nharm = 5))
  expect_s3_class(nf, "nefourier")
  expect_true(all(c("A", "B", "C", "D", "size") %in% names(nf)))
  expect_equal(abs(nf$A[1]), 1, tolerance = 1e-4)
})

test_that("efourier_error is small for a well-described outline", {
  ee <- efourier_error(efourier(circ, nharm = 10), plot = FALSE)
  expect_s3_class(ee$stats, "data.frame")
  expect_true(all(ee$stats$max_dev < 0.01))
})
