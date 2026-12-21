test_that("feather mosaics label objects that stay visible beyond the canvas midpoint", {
  # Four 100 x 100 images; only the first has an object, at x = 60 px (box 55-65),
  # i.e. inside the 70-px crop of the top-left quadrant (overlap 0.4) but beyond the
  # canvas midpoint (50 px), where the tile is still drawn with weight ~0.23.
  img <- array(1, dim = c(100, 100, 3))
  imgs <- rep(list(img), 4)
  lbls <- list("0 0.60 0.20 0.10 0.10", character(0), character(0), character(0))
  mk <- function(...) attr(image_mosaic(images = imgs, labels = lbls, overlap = 0.4,
                                        crop_region = "quadrant", plot = FALSE,
                                        verbose = FALSE, ...), "labels")

  # hard cut: the object lies beyond the midpoint and is dropped
  expect_length(mk(blend = "none"), 0)

  # feather over the whole zone: the object is visible (weight > 0.15) and keeps its box
  lf <- mk(blend = "feather", feather_prop = 1)
  expect_length(lf, 1)
  v <- as.numeric(strsplit(lf, " ")[[1]])
  expect_equal(v[4], 0.10, tolerance = 0.01)      # not a sliver
  expect_equal(v[2], 0.60, tolerance = 0.01)

  # a stricter visibility threshold drops it
  expect_length(mk(blend = "feather", feather_prop = 1, min_alpha = 0.3), 0)
})

test_that("feather weights replicate the linear ramps of the compositor", {
  w <- pliman:::.mosaic_feather_weight(1L, x = c(10, 30, 50, 69), y = c(10, 10, 10, 10),
                                       can_x1 = c(1L, 31L, 1L, 31L), can_x2 = c(70L, 100L, 70L, 100L),
                                       can_y1 = c(1L, 1L, 31L, 31L), can_y2 = c(70L, 70L, 100L, 100L),
                                       W_mos = 100L, H_mos = 100L)
  expect_equal(w[1:2], c(1, 1))
  expect_true(w[3] > 0.4 && w[3] < 0.6)
  expect_true(w[4] < 0.05)
})

test_that("feather_prop narrows the cross-fade to a band around the seam", {
  img <- array(1, dim = c(100, 100, 3))
  imgs <- rep(list(img), 4)
  lbls <- list("0 0.60 0.20 0.10 0.10", character(0), character(0), character(0))
  mk <- function(...) attr(image_mosaic(images = imgs, labels = lbls, overlap = 0.4,
                                        crop_region = "quadrant", blend = "feather",
                                        plot = FALSE, verbose = FALSE, ...), "labels")
  # whole-zone fade keeps the object; the default half band (x 40-59) and a 10% band
  # leave it behind the seam
  expect_length(mk(feather_prop = 1), 1)
  expect_length(mk(), 0)
  expect_length(mk(feather_prop = 0.1), 0)

  wfun <- function(x, fp) pliman:::.mosaic_feather_weight(
    1L, x = x, y = rep(10, length(x)),
    can_x1 = c(1L, 31L, 1L, 31L), can_x2 = c(70L, 100L, 70L, 100L),
    can_y1 = c(1L, 1L, 31L, 31L), can_y2 = c(70L, 70L, 100L, 100L),
    W_mos = 100L, H_mos = 100L, feather_prop = fp)
  # 40-px overlap (x 30-69), 4-px band centred at the seam (x 48-51): 1 before, 0 after
  w <- wfun(c(40, 47, 49, 50, 53, 60), 0.1)
  expect_equal(w[c(1, 2)], c(1, 1))
  expect_true(all(w[3:4] > 0 & w[3:4] < 1))
  expect_equal(w[c(5, 6)], c(0, 0))
  # feather_prop = 1 reproduces the whole-zone ramp: 1 - (x - 30) / 39
  expect_equal(wfun(c(10, 50, 60), 1), c(1, 1 - 20 / 39, 1 - 30 / 39))
})

test_that("the compositor draws only one tile outside the feather band", {
  a <- array(0, dim = c(100, 100, 3)); b <- array(1, dim = c(100, 100, 3))
  m <- image_mosaic(images = list(a, b, a, b), overlap = 0.4, crop_region = "quadrant",
                    blend = "feather", feather_prop = 0.1, plot = FALSE, verbose = FALSE)
  v <- as.numeric(m[, 25, 1]); if (max(v) > 1) v <- v / 255
  expect_equal(v[c(35, 45)], c(0, 0), tolerance = 0.01)    # left tile only
  expect_equal(v[c(55, 65)], c(1, 1), tolerance = 0.01)    # right tile only
  m1 <- image_mosaic(images = list(a, b, a, b), overlap = 0.4, crop_region = "quadrant",
                     blend = "feather", feather_prop = 1, plot = FALSE, verbose = FALSE)
  v1 <- as.numeric(m1[, 25, 1]); if (max(v1) > 1) v1 <- v1 / 255
  expect_true(v1[40] > 0.1 && v1[40] < 0.9)               # whole-zone fade
})
