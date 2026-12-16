# Disease severity on the bundled leaf image.

leaf <- image_pliman("sev_leaf.jpg")

test_that("measure_disease with sample palettes returns a valid severity", {
  sev <- measure_disease(
    leaf,
    img_healthy    = image_pliman("sev_healthy.jpg"),
    img_symptoms   = image_pliman("sev_sympt.jpg"),
    img_background = image_pliman("sev_back.jpg"),
    plot = FALSE, verbose = FALSE
  )
  expect_true(all(c("severity", "mask_disease", "mask_leaf") %in% names(sev)))
  expect_equal(sev$severity$healthy + sev$severity$symptomatic, 100,
               tolerance = 1e-6)
  expect_gt(sev$severity$symptomatic, 5)
  expect_lt(sev$severity$symptomatic, 20)
})

test_that("measure_disease with indexes returns a valid severity", {
  sev <- measure_disease(leaf, index_lb = "B", index_dh = "NGRDI",
                         plot = FALSE, verbose = FALSE)
  expect_equal(sev$severity$healthy + sev$severity$symptomatic, 100,
               tolerance = 1e-6)
  expect_gt(sev$severity$symptomatic, 5)
  expect_lt(sev$severity$symptomatic, 30)
})
