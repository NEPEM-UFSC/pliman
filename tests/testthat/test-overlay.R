# overlay_box(), overlay_mask(), overlay_label(), overlay_point() on a synthetic result
# (no model needed): a 100 x 80 gray image with two square instances.

make_fake_seg <- function() {
  w <- 100L; h <- 80L
  img <- array(0.5, dim = c(w, h, 3))                 # EBImage order: width x height
  lab <- matrix(0L, w, h)
  lab[11:30, 11:30] <- 1L                              # instance 1: x 11-30, y 11-30
  lab[61:90, 41:70] <- 2L                              # instance 2: x 61-90, y 41-70
  sq <- function(x0, x1, y0, y1) {
    cbind(x = c(x0, x1, x1, x0), y = c(y0, y0, y1, y1))
  }
  res <- data.frame(id = 1:2, xmin = c(11, 61), ymin = c(11, 41), xmax = c(30, 90),
                    ymax = c(30, 70), label = c("leaf", "fruit"), score = c(0.95, 0.55),
                    class_id = c(0L, 1L), cx = c(20.5, 75.5), cy = c(20.5, 55.5))
  out <- list(results = res, contours = list(sq(11, 30, 11, 30), sq(61, 90, 41, 70)),
              labels = lab)
  attr(out, "image") <- as_image(img)
  attr(out, "plot_params") <- list(rainbow = TRUE)
  class(out) <- c("image_segment_dl", "list")
  out
}

# Draws `expr` over the image on a PNG of the image's size and returns the pixels
# (height x width x channels, 0-1).
render_overlay <- function(x, expr) {
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 100, height = 80)
  plot(attr(x, "image"))
  force(expr)
  grDevices::dev.off()
  png::readPNG(f)
}

test_that("overlay_mask() fills only the selected instances, with alpha", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  px <- render_overlay(x, overlay_mask(x, id = 2, col = "red", alpha = 1))
  expect_equal(px[55, 75, 1:3], c(1, 0, 0), tolerance = 0.02)        # inside instance 2
  expect_equal(px[20, 20, 1:3], rep(0.5, 3), tolerance = 0.02)       # instance 1 untouched
  expect_equal(px[5, 50, 1:3], rep(0.5, 3), tolerance = 0.02)        # background untouched
  # alpha = 0.5 blends red with the gray image
  px <- render_overlay(x, overlay_mask(x, col = "red", alpha = 0.5))
  expect_equal(px[20, 20, 1:3], c(0.75, 0.25, 0.25), tolerance = 0.02)
  expect_equal(px[55, 75, 1:3], c(0.75, 0.25, 0.25), tolerance = 0.02)
})

test_that("overlay_mask() selects by score and class, and colors by class name", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  px <- render_overlay(x, overlay_mask(x, conf = 0.9, col = "blue", alpha = 1))
  expect_equal(px[20, 20, 1:3], c(0, 0, 1), tolerance = 0.02)        # score 0.95: kept
  expect_equal(px[55, 75, 1:3], rep(0.5, 3), tolerance = 0.02)       # score 0.55: dropped
  px <- render_overlay(x, overlay_mask(x, class = "FRUIT", col = c(fruit = "#00FF00"), alpha = 1))
  expect_equal(px[55, 75, 1:3], c(0, 1, 0), tolerance = 0.02)
  expect_equal(px[20, 20, 1:3], rep(0.5, 3), tolerance = 0.02)
})

test_that("an instance keeps its color whatever the selection", {
  x <- make_fake_seg()
  parts <- pliman:::.overlay_parts(x)
  pal <- pliman:::.overlay_colors(parts$boxes, rainbow = TRUE)
  ov_all <- pliman:::.overlay_colors(parts$boxes[1:2, ], rainbow = TRUE)
  expect_identical(pal, ov_all)
  expect_false(identical(pal[1], pal[2]))
})

test_that("overlay_mask() falls back to the contours without a label map", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  x$labels <- NULL
  px <- render_overlay(x, overlay_mask(x, id = 1, col = "red", alpha = 1))
  expect_equal(px[20, 20, 1:3], c(1, 0, 0), tolerance = 0.02)
  expect_equal(px[55, 75, 1:3], rep(0.5, 3), tolerance = 0.02)
})

test_that("overlay_box() draws only the outline; overlay_point() marks the centre", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  px <- render_overlay(x, overlay_box(x, id = 1, col = "red", lwd = 1, show_class = FALSE,
                                      show_conf = FALSE))
  expect_gt(px[11, 20, 1], 0.8)                                      # top edge of box 1
  expect_equal(px[20, 20, 1:3], rep(0.5, 3), tolerance = 0.02)       # inside: not filled
  expect_equal(px[41, 75, 1:3], rep(0.5, 3), tolerance = 0.02)       # box 2 not drawn
  px <- render_overlay(x, overlay_point(x, id = 2, col = "blue", size = 1))
  expect_equal(px[56, 76, 1:3], c(0, 0, 1), tolerance = 0.1)
})

test_that("overlay functions validate inputs and return x invisibly", {
  x <- make_fake_seg()
  grDevices::png(tempfile(fileext = ".png"), width = 100, height = 80)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(attr(x, "image"))
  expect_invisible(overlay_box(x))
  expect_identical(overlay_label(x, show_id = TRUE), x)
  expect_error(overlay_mask(x, alpha = 2), "alpha")
  expect_error(overlay_box(x, conf = c(0.1, 0.2, 0.3)), "conf")
  expect_error(overlay_box(x, id = "a"), "id")
  expect_error(overlay_box(list(a = 1)), "boxes")
  expect_message(overlay_box(x, id = 9), "No instance")
  expect_message(overlay_box(x, class = "cow"), "No instance")
  # a detection without masks has nothing to fill
  d <- x$results
  class(d) <- c("image_detect_dl", "data.frame")
  attr(d, "image") <- attr(x, "image")
  expect_error(overlay_mask(d), "no masks")
  expect_invisible(overlay_box(d, conf = c(0.5, 0.6)))
})

test_that("selection by id, score range and class id", {
  b <- make_fake_seg()$results
  sel <- pliman:::.overlay_select
  expect_equal(sel(b), 1:2)
  expect_equal(sel(b, id = 2), 2L)
  expect_equal(sel(b, conf = c(0.5, 0.6)), 2L)
  expect_equal(sel(b, conf = 0.6), 1L)
  expect_equal(sel(b, class = 0), 1L)
  expect_equal(sel(b, class = c("leaf", "fruit"), conf = 0.9), 1L)
})

test_that(".overlay_match pairs one to one by IoU, optionally by class", {
  a <- data.frame(xmin = c(0, 50, 200), ymin = 0, xmax = c(10, 60, 210), ymax = 10,
                  label = c("cow", "dog", "car"))
  b <- data.frame(xmin = c(51, 1, 0), ymin = 0, xmax = c(61, 11, 10), ymax = 10,
                  label = c("dog", "horse", "cow"))
  m <- pliman:::.overlay_match
  # a1 overlaps b3 exactly (IoU 1) and b2 partly: the exact one wins; a3 has no partner
  expect_equal(m(a, b), c(3L, 1L, NA))
  expect_equal(m(a, b, iou = 0.95), c(3L, NA, NA))
  b$label[3] <- "sheep"
  expect_equal(m(a, b, same_class = TRUE), c(NA, 1L, NA))
  expect_equal(m(a, b[0, ]), rep(NA_integer_, 3))
})

test_that("overlay_mask(match = ) draws the instance paired with the reference id, in its color", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  # a detection with the two objects in the opposite order (ids swapped), boxes shifted
  det <- x$results[2:1, ]
  det$id <- 1:2
  det$xmin <- det$xmin + 1; det$xmax <- det$xmax + 1
  class(det) <- c("image_detect_dl", "data.frame")
  attr(det, "image") <- attr(x, "image")
  # reference id 1 = the "fruit" square, which is id 2 in the segmentation
  px <- render_overlay(x, overlay_mask(x, match = det, id = 1, col = "red", alpha = 1))
  expect_equal(px[55, 75, 1:3], c(1, 0, 0), tolerance = 0.02)
  expect_equal(px[20, 20, 1:3], rep(0.5, 3), tolerance = 0.02)
  # without a colour given, the paired instance takes the reference colour
  grDevices::png(tempfile(fileext = ".png")); on.exit(grDevices::dev.off(), add = TRUE)
  plot(attr(x, "image"))
  ov <- pliman:::.overlay_prepare(x, id = 1, conf = NULL, class = NULL, col = NULL,
                                  rainbow = NULL, add = TRUE, dots = list(), match = det)
  ref_pal <- pliman:::.overlay_colors(det, rainbow = TRUE)
  expect_equal(ov$sel, 2L)
  expect_equal(ov$pal[2], ref_pal[1])
  # a reference instance with no partner is reported
  det2 <- det
  det2$xmin[2] <- 200; det2$xmax[2] <- 220
  expect_message(overlay_box(x, match = det2, id = 2), "No instance of")
  expect_error(overlay_box(x, match = det, match_iou = 2), "match_iou")
})

test_that("overlay_contour() draws only the outline of the selected masks", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  px <- render_overlay(x, overlay_contour(x, id = 1, col = "red", lwd = 1))
  expect_gt(px[11, 20, 1], 0.8)                                      # top edge of mask 1
  expect_lt(px[11, 20, 2], 0.2)
  expect_equal(px[20, 20, 1:3], rep(0.5, 3), tolerance = 0.02)       # inside: not filled
  expect_equal(px[41, 75, 1:3], rep(0.5, 3), tolerance = 0.02)       # mask 2 not drawn
  # a detection without masks has nothing to outline
  d <- x$results
  class(d) <- c("image_detect_dl", "data.frame")
  attr(d, "image") <- attr(x, "image")
  grDevices::png(tempfile(fileext = ".png")); on.exit(grDevices::dev.off(), add = TRUE)
  plot(attr(x, "image"))
  expect_error(overlay_contour(d), "no masks")
})

test_that("overlay_contour() traces the label map when the result has no contours", {
  skip_if_not_installed("png")
  x <- make_fake_seg()
  x$contours <- NULL
  grDevices::png(tempfile(fileext = ".png"))
  plot(attr(x, "image"))
  ov <- pliman:::.overlay_prepare(x, id = NULL, conf = NULL, class = NULL, col = NULL,
                                  rainbow = NULL, add = TRUE, dots = list())
  grDevices::dev.off()
  conts <- pliman:::.overlay_contours(ov)
  expect_length(conts, 2L)
  r <- apply(conts[[2]], 2, range)
  expect_equal(r[, "x"], c(61, 90), tolerance = 2)
  expect_equal(r[, "y"], c(41, 70), tolerance = 2)
  px <- render_overlay(x, overlay_contour(x, id = 2, col = "blue", lwd = 1))
  expect_equal(px[55, 75, 1:3], rep(0.5, 3), tolerance = 0.02)       # inside: not filled
  edge <- px[38:44, 75, 3] - px[38:44, 75, 1]                         # crossing the top edge
  expect_gt(max(edge), 0.5)
})

make_fake_pose <- function() {
  kp <- function(dx) {
    data.frame(keypoint = pliman:::.coco_keypoints,
               x = 20 + dx + c(0, -2, 2, -4, 4, -8, 8, -10, 10, -12, 12, -6, 6, -6, 6, -6, 6),
               y = c(10, 8, 8, 9, 9, 20, 20, 30, 30, 40, 40, 45, 45, 58, 58, 70, 70),
               conf = c(rep(0.9, 16), 0.1))                     # left... right_ankle low
  }
  boxes <- data.frame(id = 1:2, xmin = c(5, 55), ymin = 5, xmax = c(35, 85), ymax = 75,
                      label = "person", score = c(0.9, 0.6), class_id = 0L)
  out <- list(boxes = boxes, keypoints = list(kp(0), kp(50)))
  attr(out, "image") <- as_image(array(0.5, dim = c(100, 80, 3)))
  class(out) <- c("pliman_pose", "list")
  out
}

test_that("overlay_pose() draws the keypoints and limbs of the selected people", {
  skip_if_not_installed("png")
  x <- make_fake_pose()
  px <- render_overlay(x, overlay_pose(x, id = 2, col = "red", limb_col = "blue", lwd = 2, size = 1))
  # torso limb (left shoulder -> left hip) of person 2: x 62 -> 64, y 20 -> 45
  expect_gt(px[33, 63, 3] - px[33, 63, 1], 0.5)
  # person 1 not drawn
  expect_equal(px[33, 13, 1:3], rep(0.5, 3), tolerance = 0.02)
  # nose keypoint of person 2 filled with the instance color
  expect_gt(px[11, 71, 1] - px[11, 71, 3], 0.5)
})

test_that("overlay_pose() drops low-confidence keypoints and validates inputs", {
  skip_if_not_installed("png")
  x <- make_fake_pose()
  # right ankle (conf 0.1) of person 1 at x 26, y 70: neither the point nor the limb to it
  px <- render_overlay(x, overlay_pose(x, id = 1, col = "red", limb_col = "red", size = 1))
  expect_equal(px[71, 27, 1:3], rep(0.5, 3), tolerance = 0.05)
  px <- render_overlay(x, overlay_pose(x, id = 1, col = "red", limb_col = "red", size = 1,
                                       kpt_conf = 0.05))
  expect_gt(px[71, 27, 1] - px[71, 27, 3], 0.3)
  grDevices::png(tempfile(fileext = ".png")); on.exit(grDevices::dev.off(), add = TRUE)
  plot(attr(x, "image"))
  expect_error(overlay_pose(x, skeleton = matrix(1:3, ncol = 3)), "skeleton")
  expect_error(overlay_pose(x, kpt_conf = "a"), "kpt_conf")
  expect_invisible(overlay_pose(x, skeleton = FALSE))
  expect_invisible(overlay_pose(x, skeleton = cbind(1, 6)))
  y <- make_fake_seg()
  expect_error(overlay_pose(y), "no keypoints")
})

test_that("overlay_mask() subsamples large label maps to the device, keeping colours", {
  skip_if_not_installed("png")
  # a 400 x 320 map drawn on a 100 x 80 device: one raster pixel per 2 image pixels
  w <- 400L; h <- 320L
  lab <- matrix(0L, w, h)
  lab[41:120, 41:120] <- 1L
  lab[241:360, 161:280] <- 2L
  res <- data.frame(id = 1:2, xmin = c(41, 241), ymin = c(41, 161), xmax = c(120, 360),
                    ymax = c(120, 280), label = c("a", "b"), score = c(0.9, 0.8))
  x <- list(results = res, contours = list(), labels = lab)
  attr(x, "image") <- as_image(array(0.5, dim = c(w, h, 3)))
  class(x) <- c("image_segment_dl", "list")
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 100, height = 80)
  plot(attr(x, "image"))
  expect_equal(pliman:::.overlay_raster_step(w, h, 0.5, w + 0.5, 0.5, h + 0.5), 2L)
  overlay_mask(x, col = c(a = "red", b = "blue"), alpha = 1)
  grDevices::dev.off()
  px <- png::readPNG(f)
  expect_equal(px[20, 20, 1:3], c(1, 0, 0), tolerance = 0.02)        # inside a (x 41-120 -> 10-30)
  expect_equal(px[55, 75, 1:3], c(0, 0, 1), tolerance = 0.02)        # inside b
  expect_equal(px[70, 10, 1:3], rep(0.5, 3), tolerance = 0.02)       # background
  # vector devices keep the full resolution
  grDevices::pdf(tempfile(fileext = ".pdf"))
  plot(attr(x, "image"))
  expect_equal(pliman:::.overlay_raster_step(w, h, 0.5, w + 0.5, 0.5, h + 0.5), 1L)
  grDevices::dev.off()
})

test_that(".overlay_pack_colors packs colours as nativeRaster integers", {
  v <- pliman:::.overlay_pack_colors(c("#FF0000", "#0000FF", "#000000"), 1)
  expect_equal(v[1], -16776961L)              # 0xFF0000FF (alpha FF, blue 00, green 00, red FF)
  expect_equal(v[2], -65536L)                 # 0xFFFF0000
  expect_true(all(v != 0L))
  expect_equal(pliman:::.overlay_pack_colors("#000000", 0), 1L)   # never 0 (= unselected)
})
