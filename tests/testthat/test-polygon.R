# Geometry of synthetic polygons whose measures are known analytically.

sq   <- draw_square(side = 2, plot = FALSE)
rect <- draw_rectangle(side1 = 4, side2 = 2, plot = FALSE)
circ <- draw_circle(radius = 1, plot = FALSE)
tri  <- draw_trian_equi(side = 2, plot = FALSE)

test_that("draw_* return two-column coordinate matrices", {
  expect_true(is.matrix(sq))
  expect_equal(dim(sq), c(4L, 2L))
  expect_equal(nrow(circ), 1000L)
  hex <- draw_n_tagon(6, plot = FALSE)
  expect_equal(dim(hex), c(6L, 2L))
  # all vertices of a regular n-gon lie on the unit circle
  expect_equal(sqrt(rowSums(hex^2)), rep(1, 6), tolerance = 1e-12)
})

test_that("poly_area matches analytic areas", {
  expect_equal(poly_area(sq), 4)
  expect_equal(poly_area(rect), 8)
  expect_equal(poly_area(tri), sqrt(3), tolerance = 1e-6)
  expect_equal(poly_area(circ), pi, tolerance = 1e-4)
})

test_that("poly_area and poly_perimeter accept lists", {
  expect_equal(unname(poly_area(list(a = sq, b = rect))), c(4, 8))
  expect_length(poly_perimeter(list(sq, rect)), 2L)
})

test_that("poly_perimeter includes the closing segment", {
  # open (4 vertices) and closed (5 vertices) squares have the same perimeter
  expect_equal(poly_perimeter(sq), 8)
  expect_equal(poly_perimeter(rect), 12)
  expect_equal(poly_perimeter(tri), 6, tolerance = 1e-8)
  expect_equal(poly_perimeter(poly_close(sq)), 8)
  expect_equal(unname(poly_perimeter(list(sq, rect))), c(8, 12))
  # perimeter-based descriptors use the closed outline
  expect_equal(as.numeric(poly_measures(rect)$perimeter), 12)
  expect_equal(as.numeric(poly_circularity(rect)), 12^2 / 8)
  expect_equal(poly_circularity(sq), poly_circularity(poly_close(sq)))
})

test_that("poly_perimeter of a closed polygon matches analytic perimeter", {
  expect_equal(poly_perimeter(poly_close(sq)), 8)
  expect_equal(poly_perimeter(poly_close(rect)), 12)
  expect_equal(poly_perimeter(circ), 2 * pi, tolerance = 1e-3)
})

test_that("poly_close / poly_unclose / poly_is_closed round-trip", {
  expect_false(poly_is_closed(sq))
  closed <- poly_close(sq)
  expect_true(poly_is_closed(closed))
  expect_equal(nrow(closed), nrow(sq) + 1L)
  expect_equal(nrow(poly_unclose(closed)), nrow(sq))
})

test_that("length, width and derived shape descriptors of a rectangle", {
  lw <- poly_lw(rect)
  expect_equal(as.numeric(lw), c(4, 2))
  expect_equal(as.numeric(poly_elongation(rect)), 0.5)
  expect_equal(as.numeric(poly_solidity(rect)), 1)
  expect_equal(as.numeric(poly_convexity(rect)), 1)
  expect_equal(poly_caliper(rect), sqrt(4^2 + 2^2))
  expect_equal(as.numeric(poly_mass(rect)), c(1, 2))
  expect_equal(as.numeric(poly_limits(rect)), c(0, 2, 0, 4))
})

test_that("circularity of a circle is close to the theoretical optimum", {
  expect_equal(poly_circularity(circ), 4 * pi, tolerance = 1e-4)
  expect_equal(poly_circularity_norm(circ), 1, tolerance = 1e-4)
})

test_that("poly_measures returns one row with the expected columns", {
  pm <- poly_measures(rect)
  expect_s3_class(pm, "data.frame")
  expect_equal(nrow(pm), 1L)
  expect_true(all(c("area", "perimeter", "length", "width",
                    "solidity", "circularity") %in% names(pm)))
  expect_equal(pm$area, 8)
  expect_equal(pm$length, 4)
  expect_equal(pm$width, 2)
})

test_that("conv_hull keeps only the extreme points", {
  pts <- rbind(rect, c(1, 2))           # interior point
  hull <- conv_hull(pts)
  expect_equal(nrow(hull), 4L)
  expect_false(any(hull[, 1] == 1 & hull[, 2] == 2))
})

test_that("poly_center moves the centroid to the origin and keeps the area", {
  ctr <- as.matrix(poly_center(rect, plot = FALSE))
  expect_equal(as.numeric(colMeans(ctr)), c(0, 0))
  expect_equal(poly_area(ctr), 8)
})

test_that("poly_rotate preserves area and perimeter", {
  ro <- poly_rotate(rect, 37, plot = FALSE)
  expect_equal(poly_area(ro), 8, tolerance = 1e-8)
  expect_equal(poly_perimeter(poly_close(ro)), 12, tolerance = 1e-8)
})

test_that("poly_flip_x / poly_flip_y are involutions", {
  expect_equal(unname(poly_flip_x(poly_flip_x(rect))), unname(rect))
  expect_equal(unname(poly_flip_y(poly_flip_y(rect))), unname(rect))
})

test_that("poly_sample returns the requested number of points", {
  expect_equal(nrow(poly_sample(circ, n = 20)), 20L)
  expect_equal(nrow(poly_sample_prop(circ, prop = 0.1)), 100L)
})
