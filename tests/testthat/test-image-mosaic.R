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

  # feather: the object is visible (weight > 0.15) and keeps its whole box
  lf <- mk(blend = "feather")
  expect_length(lf, 1)
  v <- as.numeric(strsplit(lf, " ")[[1]])
  expect_equal(v[4], 0.10, tolerance = 0.01)      # not a sliver
  expect_equal(v[2], 0.60, tolerance = 0.01)

  # a stricter visibility threshold drops it
  expect_length(mk(blend = "feather", min_alpha = 0.3), 0)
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
