# Object counting and measurement on the bundled soybean image
# (30 touching grains).

img <- image_pliman("soybean_touch.jpg")
res <- analyze_objects(img, index = "B", plot = FALSE, verbose = FALSE)

test_that("analyze_objects returns the documented components", {
  expect_true(all(c("results", "statistics", "contours") %in% names(res)))
  expect_s3_class(res$results, "data.frame")
  expect_true(all(c("id", "x", "y", "area", "perimeter") %in% names(res$results)))
})

test_that("watershed separates the touching grains", {
  n_ws <- res$statistics$value[res$statistics$stat == "n"]
  expect_equal(n_ws, 30)
  expect_equal(nrow(res$results), 30L)
  res_nows <- analyze_objects(img, index = "B", watershed = FALSE,
                              plot = FALSE, verbose = FALSE)
  expect_lt(nrow(res_nows$results), 30L)
})

test_that("object statistics are internally consistent", {
  st <- setNames(res$statistics$value, res$statistics$stat)
  a  <- res$results$area
  expect_equal(unname(st["sum_area"]), sum(a), tolerance = 1e-6)
  expect_equal(unname(st["min_area"]), min(a), tolerance = 1e-6)
  expect_equal(unname(st["max_area"]), max(a), tolerance = 1e-6)
  expect_true(st["coverage"] > 0 && st["coverage"] < 1)
  # grains are roughly the same size
  expect_lt(sd(a) / mean(a), 0.2)
  # centroids fall inside the image (x = width, y = height)
  expect_true(all(res$results$x > 0 & res$results$x <= dim(img)[1]))
  expect_true(all(res$results$y > 0 & res$results$y <= dim(img)[2]))
})

test_that("get_measures converts pixels to physical units using dpi", {
  gm <- get_measures(res, dpi = 100)
  expect_s3_class(gm, "measures")
  px_per_cm <- 100 / 2.54
  expect_equal(gm$area, res$results$area / px_per_cm^2, tolerance = 1e-4)
  expect_equal(gm$perimeter, res$results$perimeter / px_per_cm, tolerance = 1e-4)
})

test_that("object_contour returns one contour per object", {
  oc <- object_contour(img, index = "B", plot = FALSE)
  expect_type(oc, "list")
  expect_length(oc, 30L)
  expect_equal(ncol(oc[[1]]), 2L)
})
