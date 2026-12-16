# Core image utilities on bundled example images (no models required).

img <- image_pliman("soybean_touch.jpg")
npix <- function(m) sum(as.integer(m) > 0)

test_that("image_pliman loads a width x height x 3 image", {
  expect_true(inherits(img, "image"))
  expect_equal(dim(img), c(825L, 648L, 3L))
})

test_that("image_resize, image_crop and image_rotate change dimensions as documented", {
  expect_equal(dim(image_resize(img, rel_size = 50)), c(412L, 324L, 3L))
  expect_equal(dim(image_crop(img, width = 1:100, height = 1:50, plot = FALSE)),
               c(100L, 50L, 3L))
  expect_equal(dim(image_rotate(img, 90, plot = FALSE)), c(648L, 825L, 3L))
})

test_that("reflections are involutions", {
  expect_identical(as.numeric(image_hreflect(image_hreflect(img))), as.numeric(img))
  expect_identical(as.numeric(image_vreflect(image_vreflect(img))), as.numeric(img))
  expect_false(identical(as.numeric(image_vreflect(img)), as.numeric(img)))
})

test_that("image_index computes the requested indexes with image dimensions", {
  ii <- image_index(img, index = c("R", "G", "B", "NGRDI"), plot = FALSE)
  expect_s3_class(ii, "image_index")
  expect_named(ii, c("R", "G", "B", "NGRDI"))
  expect_equal(dim(ii$NGRDI), c(825L, 648L))
  # NGRDI = (G - R) / (G + R) is bounded in [-1, 1]
  expect_true(all(ii$NGRDI >= -1 & ii$NGRDI <= 1, na.rm = TRUE))
})

test_that("pliman_indexes lists the built-in indexes", {
  idx <- pliman_indexes()
  expect_type(idx, "character")
  expect_true(all(c("R", "G", "B", "NGRDI", "GLI") %in% idx))
  expect_true(all(pliman_indexes_rgb() %in% idx))
})

test_that("image_binary returns one mask per index with image dimensions", {
  bi <- image_binary(img, index = "B", plot = FALSE)
  expect_named(bi, "B")
  expect_equal(dim(bi$B), c(825L, 648L))
  frac <- npix(bi$B) / prod(dim(bi$B))
  expect_true(frac > 0.05 && frac < 0.5)
})

test_that("image_segment keeps the image dimensions", {
  seg <- image_segment(img, index = "B", plot = FALSE)
  expect_equal(dim(seg), dim(img))
})

test_that("morphological operations follow the expected ordering", {
  m  <- image_binary(img, index = "B", plot = FALSE)$B
  n0 <- npix(m)
  er <- npix(image_erode(m, size = 5, plot = FALSE))
  di <- npix(image_dilate(m, size = 5, plot = FALSE))
  expect_lt(er, n0)
  expect_gt(di, n0)
  # opening is anti-extensive, closing and hull filling are extensive
  expect_lte(npix(image_opening(m, size = 5, plot = FALSE)), n0)
  expect_gte(npix(image_closing(m, size = 5, plot = FALSE)), n0)
  expect_gte(npix(image_fill_hull(m, plot = FALSE)), n0)
})

test_that("image_to_mat returns one row per pixel", {
  g <- image_to_mat(img)
  expect_true(all(c("row", "col", "B1", "B2", "B3") %in% names(g)))
  expect_equal(nrow(g), 825L * 648L)
})

test_that(".mask_npix counts foreground pixels for every mask storage", {
  m <- image_binary(img, index = "B", plot = FALSE)$B
  n <- sum(as.integer(m) > 0)
  expect_equal(pliman:::.mask_npix(m), n)                 # raw 0/255
  expect_equal(pliman:::.mask_npix(unclass(m) != as.raw(0)), n)   # logical
  expect_equal(pliman:::.mask_npix(matrix(c(0, 1, 2, 0), 2)), 2L) # labels
  expect_equal(pliman:::.mask_npix(c(TRUE, NA, TRUE)), 2L)
})
