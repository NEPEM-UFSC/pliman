test_that("landmarks_dist returns the pairwise Euclidean distances", {
  x <- cbind(c(0, 3, 0), c(0, 0, 4))   # 3-4-5 right triangle
  d <- landmarks_dist(x)
  expect_equal(unname(d), matrix(c(0, 3, 4, 3, 0, 5, 4, 5, 0), 3))
})
