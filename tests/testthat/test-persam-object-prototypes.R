# PerSAM object-only prototypes: the positive prototype is taken from the mask interior
# and the background around each exemplar is kept as a separate bank of negative
# prototypes, compacted on its own to `max_prototypes`.

unit_vec <- function(seed) {
  set.seed(seed)
  v <- stats::rnorm(256)
  v / sqrt(sum(v^2))
}

test_that(".fps_indices keeps the newest vector and drops near duplicates", {
  a <- unit_vec(1)
  b <- unit_vec(2)
  a2 <- a + 1e-4 * unit_vec(3)
  idx <- pliman:::.fps_indices(list(a, a2, b), 2L)
  expect_equal(idx[1], 1L)
  expect_true(3L %in% idx)
  expect_equal(pliman:::.fps_indices(list(a, b), 5L), 1:2)
  expect_equal(pliman:::.fps_indices(list(), 3L), integer(0))
})

test_that(".compact_prototypes limits the negative bank independently", {
  pos <- lapply(1:3, unit_vec)
  neg <- lapply(11:22, unit_vec)
  p <- list(semantic = pos, hr0 = lapply(1:3, function(i) rep(0, 32)), negative = neg)
  out <- pliman:::.compact_prototypes(p, max_protos = 8L)
  # positives are under the limit and must be left as they are
  expect_identical(out$semantic, pos)
  expect_length(out$negative, 8L)
  expect_identical(out$negative[[1]], neg[[1]])
})

test_that(".compact_prototypes keeps working for memories without negatives", {
  pos <- lapply(1:12, unit_vec)
  out <- pliman:::.compact_prototypes(list(semantic = pos), max_protos = 8L)
  expect_length(out$semantic, 8L)
  expect_null(out$negative)
})

test_that("yolo_dataset_export defaults to an 8-prototype memory with negatives", {
  f <- formals(yolo_dataset_export)
  expect_equal(f$max_prototypes, 8L)
  expect_true(isTRUE(f$negative_prototypes))
})

skip_if_no_sam <- function() {
  lib <- tryCatch(pliman_onnx_lib_path(engine = "cpu"), error = function(e) NULL)
  skip_if(is.null(lib) || !file.exists(lib), "ONNX Runtime library not installed")
  files <- file.path(pliman_model_dir(),
                     c("sam2.1.encoder.onnx", "sam2.1.decoder.onnx"))
  skip_if(!all(file.exists(files)), "SAM 2.1 weights not cached")
  invisible(TRUE)
}

test_that("PerSAM returns a negative bank only when negatives are enabled", {
  skip_if_no_sam()
  img <- image_pliman("soybean_touch.jpg")
  m <- image_data(img)
  ex <- cbind(x = dim(m)[1] * 0.5, y = dim(m)[2] * 0.5)
  run <- function(neg) {
    pliman:::.run_persam(mat = m, exemplar_points = ex, negative_prototypes = neg,
                         engine = "cpu", sam_device = "cpu", verbose = FALSE,
                         mask = FALSE)
  }
  with_neg <- run(TRUE)
  without_neg <- run(FALSE)
  expect_true(length(with_neg$prototypes$negative) >= 1L)
  expect_length(without_neg$prototypes$negative, 0L)
  expect_length(with_neg$prototypes$negative[[1]], 256L)
  # The positive prototypes do not depend on the negatives.
  expect_equal(with_neg$prototypes$semantic, without_neg$prototypes$semantic)
  # Carrying the negatives to the next call is accepted and keeps the bank.
  again <- pliman:::.run_persam(mat = m, exemplar_points = NULL,
                                precomputed_prototypes = with_neg$prototypes,
                                negative_prototypes = TRUE,
                                engine = "cpu", sam_device = "cpu",
                                verbose = FALSE, mask = FALSE)
  expect_true(length(again$prototypes$negative) >= length(with_neg$prototypes$negative))
})

test_that(".persam_reviewed_negatives keeps the matching negatives when it cannot build any", {
  fb <- list(unit_vec(40))
  # disabled: the negatives of the matching run are returned untouched
  expect_identical(
    pliman:::.persam_reviewed_negatives(FALSE, mat = NULL, object_boxes = list(), removed_boxes = NULL,
                                        positives = list(), carried = NULL, fallback = fb,
                                        engine = "cpu", sam_device = "cpu", device_id = -1),
    fb
  )
  # nothing accepted and nothing removed: no background to learn
  expect_identical(
    pliman:::.persam_reviewed_negatives(TRUE, mat = NULL, object_boxes = list(NULL), removed_boxes = NULL,
                                        positives = list(), carried = NULL, fallback = fb,
                                        engine = "cpu", sam_device = "cpu", device_id = -1),
    fb
  )
})

test_that("reviewed negatives skip removed proposals and objects as expected", {
  skip_if_no_sam()
  img <- image_pliman("soybean_touch.jpg")
  m <- image_data(img)
  w <- dim(m)[1]
  h <- dim(m)[2]
  ex <- cbind(x = w * 0.5, y = h * 0.5)
  res <- pliman:::.run_persam(mat = m, exemplar_points = ex, engine = "cpu",
                              sam_device = "cpu", verbose = FALSE, mask = FALSE)
  # Fixed boxes, so the free ring around them does not depend on how many proposals
  # PerSAM returns (on this image some proposals span almost the whole frame, which
  # leaves no object-free cell).
  bx <- function(x0, y0, x1, y1) data.frame(xmin = w * x0, ymin = h * y0, xmax = w * x1, ymax = h * y1)
  objs <- rbind(bx(0.10, 0.10, 0.22, 0.22), bx(0.60, 0.60, 0.72, 0.72))
  removed <- bx(0.40, 0.70, 0.50, 0.80)
  bg <- pliman:::.persam_background_prototypes(
    mat = m, object_boxes = objs, removed_boxes = removed,
    positives = res$prototypes$semantic, engine = "cpu", sam_device = "cpu"
  )
  expect_false(is.null(bg))
  expect_true(bg$n_ring_cells > 0L)
  expect_lte(bg$n_ring_clusters, 3L)
  expect_true(all(vapply(bg$negative, length, integer(1)) == 256L))
  # no objects and nothing removed: nothing to compute
  expect_null(pliman:::.persam_background_prototypes(mat = m, engine = "cpu", sam_device = "cpu"))
})
