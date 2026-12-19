# SAM 3 in yolo_dataset_review(): tiles, exemplars, merging and editing (no model needed;
# .run_sam3() is replaced by a fake detector).

sr_boxes <- function(xy, cid = 0L, conf = 1) {
  xy <- matrix(xy, ncol = 4, byrow = TRUE)
  data.frame(index = seq_len(nrow(xy)), xmin = xy[, 1], ymin = xy[, 2], xmax = xy[, 3], ymax = xy[, 4],
             cx = (xy[, 1] + xy[, 3]) / 2, cy = (xy[, 2] + xy[, 4]) / 2, class_id = as.integer(cid),
             class_name = "seed", conf = conf, stringsAsFactors = FALSE)
}
sr_rv <- function(task = "detect", ...) pliman:::.sam3_rv_new("sam3", "seed", 0L, task, ...)
# photo 200 x 120 (width x height), black, with white 10 x 8 objects
sr_objs <- rbind(c(20, 20, 30, 28), c(95, 50, 105, 58), c(150, 90, 160, 98), c(60, 100, 70, 108))
sr_photo <- function() {
  a <- array(as.raw(0L), c(200, 120, 3))
  for (i in seq_len(nrow(sr_objs))) a[(sr_objs[i, 1] + 1):sr_objs[i, 3], (sr_objs[i, 2] + 1):sr_objs[i, 4], ] <- as.raw(255L)
  a
}
# finds every white object that is entirely in the image it receives
sr_fake <- function(mat, boxes = NULL, conf_threshold = 0.5, ...) {
  m <- matrix(as.integer(mat[, , 1]) == 255L, nrow = dim(mat)[1])
  lab <- pliman:::bwlabel_cpp(m)
  b <- do.call(rbind, lapply(seq_len(max(lab)), function(i) {
    w <- which(lab == i, arr.ind = TRUE)
    if (diff(range(w[, 1])) < 9 || diff(range(w[, 2])) < 7) return(NULL)
    data.frame(xmin = min(w[, 1]) - 1, ymin = min(w[, 2]) - 1, xmax = max(w[, 1]), ymax = max(w[, 2]), score = 0.9)
  }))
  list(boxes = if (is.null(b)) data.frame() else b, contours = list())
}

test_that(".sam3_crop keeps x = width and gives 3 channels", {
  a <- array(seq_len(5 * 4 * 3), c(5, 4, 3))
  expect_equal(pliman:::.sam3_crop(a, c(2, 4, 1, 2)), a[2:4, 1:2, , drop = FALSE])
  g <- pliman:::.sam3_crop(a[, , 1], c(1, 5, 2, 4))
  expect_equal(dim(g), c(5, 3, 3))
  expect_equal(g[, , 3], a[, 2:4, 1])
})

test_that("the tile grid follows the object size", {
  g <- function(side, w = 1920, h = 1920, ...) {
    pliman:::.sam3_rv_grid(w, h, data.frame(xmin = 0, ymin = 0, xmax = side, ymax = side), ...)
  }
  expect_equal(g(130), c(1L, 1L))
  expect_equal(g(40), c(2L, 2L))
  expect_equal(g(5), c(3L, 3L))
  expect_equal(g(40, w = 1920, h = 900), c(2L, 1L))
  expect_equal(g(5, tiles = c(3, 2)), c(3L, 2L))
  expect_equal(g(130, tiles = 2), c(2L, 2L))
  none <- data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0))
  expect_equal(pliman:::.sam3_rv_grid(100, 100, none), c(1L, 1L))
  expect_equal(pliman:::.sam3_rv_grid(100, 100, none, last = c(2L, 2L)), c(2L, 2L))
  expect_error(g(5, tiles = 0))
  expect_error(g(5, tiles = "many"))
})

test_that("tiles cover the photo and overlap", {
  tl <- pliman:::.sam3_rv_tiles(101, 60, c(3L, 2L), 7)
  expect_length(tl, 6L)
  seen <- matrix(0L, 101, 60)
  for (t in tl) {
    cr <- t$crop
    expect_true(cr[1] >= 1 && cr[2] <= 101 && cr[3] >= 1 && cr[4] <= 60)
    seen[cr[1]:cr[2], cr[3]:cr[4]] <- seen[cr[1]:cr[2], cr[3]:cr[4]] + 1L
  }
  expect_true(all(seen >= 1L) && any(seen > 1L))
  expect_equal(sum(vapply(tl, function(t) (t$core[2] - t$core[1]) * (t$core[4] - t$core[3]), 0)), 101 * 60)
})

test_that("detections from all tiles come back in photo coordinates, once each", {
  local_mocked_bindings(.run_sam3 = sr_fake)
  rv <- sr_rv(tiles = 2)
  bx <- sr_boxes(sr_objs[1, ])
  # tiles without a label get a strip with the labelled object, whose own detection is dropped
  expect_true(pliman:::.sam3_rv_detect(rv, 1L, sr_photo(), bx))
  d <- rv$dets[order(rv$dets$xmin), ]
  o <- sr_objs[order(sr_objs[, 1]), ]
  expect_equal(unname(as.matrix(d[, 1:4])), o)
  pl <- rv$plans[["1"]]
  expect_length(pl$tiles[[1]]$strip, 0L)
  expect_length(pl$tiles[[4]]$strip, 1L)
  # only the objects without a label are added
  st <- pliman:::.sam3_rv_add(rv, list(boxes = bx, polygons = list()))
  expect_equal(nrow(st$boxes), 4L)
  expect_equal(st$boxes$index, 1:4)
  expect_equal(sum(st$boxes$conf < 1), 3L)
  # a proposal the user removed does not come back
  st2 <- pliman:::.sam3_rv_add(rv, list(boxes = bx, polygons = list()), rejected = st$boxes[2, ])
  expect_equal(nrow(st2$boxes), 3L)
  rv$threshold <- 0.95
  expect_equal(nrow(pliman:::.sam3_rv_add(rv, list(boxes = bx, polygons = list()))$boxes), 1L)
})

test_that("without labels the exemplars come from the photos reviewed before", {
  local_mocked_bindings(.run_sam3 = sr_fake)
  rv <- sr_rv(tiles = 1)
  none <- sr_boxes(1:4)[0, ]
  expect_false(pliman:::.sam3_rv_detect(rv, 2L, sr_photo(), none))
  pliman:::.sam3_rv_remember(rv, sr_photo(), sr_boxes(t(sr_objs[1:2, ])))
  expect_true(pliman:::.sam3_rv_detect(rv, 2L, sr_photo(), none))
  expect_equal(nrow(rv$dets), 4L)
})

test_that("refit moves only the chosen boxes and keeps their class", {
  rv <- sr_rv()
  rv$dets <- data.frame(xmin = c(10, 50), ymin = c(10, 50), xmax = c(20, 60), ymax = c(20, 60), class_id = 0L, score = 0.8)
  rv$dpoly <- vector("list", 2)
  st <- list(boxes = sr_boxes(c(8, 8, 21, 21, 49, 49, 62, 62, 200, 200, 210, 210)), polygons = list())
  st$boxes$class_id[1] <- 3L
  one <- pliman:::.sam3_rv_fit(rv, st, 1L)
  expect_equal(attr(one, "fitted"), 1L)
  expect_equal(as.numeric(one$boxes[1, c("xmin", "ymin", "xmax", "ymax")]), c(10, 10, 20, 20))
  expect_equal(one$boxes$cx[1], 15)
  expect_equal(one$boxes$class_id[1], 3L)
  expect_equal(one$boxes[2:3, ], st$boxes[2:3, ])
  all <- pliman:::.sam3_rv_fit(rv, st)
  expect_equal(attr(all, "fitted"), 1:2)
  expect_equal(all$boxes[3, ], st$boxes[3, ])
})

test_that("a click uses the detection under it, at any score", {
  rv <- sr_rv()
  rv$k <- 7L
  rv$dets <- data.frame(xmin = c(10, 50), ymin = c(10, 50), xmax = c(20, 60), ymax = c(20, 60), class_id = 0L, score = c(0.9, 0.2))
  rv$dpoly <- vector("list", 2)
  hit <- pliman:::.sam3_rv_click(rv, 7L, NULL, sr_boxes(c(10, 10, 20, 20)), 55, 55)
  expect_equal(hit$xy, c(50, 50, 60, 60))
})

test_that("searches made ahead by the worker give the same detections, and changed exemplars run here", {
  f <- withr::local_tempfile(fileext = ".png")
  a <- sr_photo()
  png::writePNG(aperm(array(as.integer(a) / 255, dim(a)), c(2, 1, 3)), f)
  fake <- function(mat, boxes = NULL, conf_threshold = 0.5, ...) {
    if (!is.raw(mat)) mat <- array(as.raw(ifelse(mat > 0.5, 255L, 0L)), dim(mat))
    sr_fake(mat, boxes, conf_threshold)
  }
  store <- new.env()
  local_mocked_bindings(
    .run_sam3 = fake,
    .sam3_pf_predecode = function() TRUE,
    # the worker, in this process: the job is run as the background session would run it
    .sam3_pf_submit_decode = function(k, tile, keys, job) {
      res <- pliman:::.sam3_pf_decode(job)
      for (i in seq_along(keys)) assign(keys[i], res[[i]], envir = store)
      invisible("j")
    },
    .sam3_pf_decoded = function(key, timeout = 300) if (exists(key, envir = store, inherits = FALSE)) get(key, envir = store) else NULL)
  bx <- sr_boxes(sr_objs[1, ])
  ref <- sr_rv(tiles = 2)
  expect_true(pliman:::.sam3_rv_detect(ref, 1L, sr_photo(), bx))   # nothing ahead yet
  expect_equal(ref$pd[["ahead"]], 0)
  rv <- sr_rv(tiles = 2)
  rv$paths[["1"]] <- f
  plan <- pliman:::.sam3_rv_get_plan(rv, 1L, sr_photo(), bx)
  pliman:::.sam3_rv_predecode(rv, 1L, plan, bx)
  n <- length(ls(store))
  expect_equal(n, 4L)   # one search per part
  expect_true(pliman:::.sam3_rv_detect(rv, 1L, sr_photo(), bx))
  expect_equal(rv$dets, ref$dets)
  expect_equal(rv$pd[["ahead"]], 4)
  expect_equal(rv$pd[["here"]], 0)
  # a box the model added (conf < 1) does not change the exemplars of a part with labels
  added <- rbind(bx, sr_boxes(sr_objs[2, ], conf = 0.9))
  expect_true(pliman:::.sam3_rv_detect(rv, 1L, sr_photo(), added, only = 1L))
  expect_equal(rv$pd[["here"]], 0)
  # a label the user drew in part 4: its exemplars changed, so that part is searched here
  drawn <- rbind(bx, sr_boxes(sr_objs[3, ], conf = 2))
  expect_true(pliman:::.sam3_rv_detect(rv, 1L, sr_photo(), drawn, only = 4L))
  expect_equal(rv$pd[["here"]], 1)
  expect_equal(nrow(rv$dets), 4L)
})

# Drives the editor with scripted answers and clicks (NULL click = <Esc>).
sr_review <- function(dir, answers, clicks = list(), ..., model = "sam3", env = parent.frame()) {
  ns <- asNamespace("pliman")
  local_mocked_bindings(.run_sam3 = sr_fake, .sam3_pf_depth = function() 0L, .env = env)
  e <- new.env(parent = ns)
  e$readline <- function(prompt = "") { a <- answers[1]; answers <<- answers[-1]; if (is.na(a)) "abort" else a }
  f <- pliman::yolo_dataset_review
  environment(f) <- e
  gr <- asNamespace("graphics")
  old <- graphics::locator
  set <- function(v) { unlockBinding("locator", gr); assign("locator", v, envir = gr); lockBinding("locator", gr) }
  set(function(...) { p <- if (length(clicks)) clicks[[1]] else NULL; clicks <<- clicks[-1]; p })
  on.exit(set(old), add = TRUE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  suppressMessages(utils::capture.output(r <- f(dir, image = "a.png", model = model, interactive = TRUE, ...)))
  r
}
sr_dataset <- function(lines) {
  d <- tempfile("ds_")
  dir.create(file.path(d, "images/train"), recursive = TRUE)
  dir.create(file.path(d, "labels/train"), recursive = TRUE)
  image_export(as_image(sr_photo()), "a.png", subfolder = file.path(d, "images/train"))
  writeLines(lines, file.path(d, "labels/train/a.txt"))
  writeLines(c("train: images/train", "names:", "  0: seed"), file.path(d, "data.yaml"))
  d
}
sr_line <- function(o) sprintf("0 %.6f %.6f %.6f %.6f", (o[1] + o[3]) / 400, (o[2] + o[4]) / 240, (o[3] - o[1]) / 200, (o[4] - o[2]) / 120)

test_that("the editor adds, removes, undoes, searches, refits and saves", {
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  # opening the photo adds the 3 objects without a label
  r <- sr_review(d, "c")
  expect_equal(r$n_objects, 4L)
  expect_length(readLines(file.path(d, "labels/train/a.txt")), 4L)
  # two proposals removed by clicking do not come back with x; undo brings them back
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  clk <- list(list(x = c(100, 155), y = c(54, 94)))
  expect_equal(sr_review(d, c("r", "x", "c"), clk)$n_objects, 2L)
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, c("r", "u", "c"), clk)$n_objects, 4L)
  # mode = "edit": nothing is added until asked; e takes one click per object until <Esc>
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, "c", mode = "edit")$n_objects, 1L)
  expect_equal(sr_review(d, c("x", "t 0.95", "c"), mode = "edit")$n_objects, 1L)
  expect_equal(sr_review(d, c("x", "t 0.95", "e", "c"), list(list(x = 100, y = 54), list(x = 155, y = 94), NULL), mode = "edit")$n_objects, 3L)
  # f refits the box that was clicked
  d <- sr_dataset(sr_line(c(18, 18, 33, 30)))
  r <- sr_review(d, c("f", "c"), list(list(x = 25, y = 24)), mode = "edit")
  expect_equal(as.numeric(r$boxes[1, c("xmin", "ymin", "xmax", "ymax")]), sr_objs[1, ], tolerance = 1e-4)
  # zoom: coordinates stay those of the whole photo
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  z <- list(list(x = c(90, 170), y = c(45, 110)), list(x = 100, y = 54), NULL)
  r <- sr_review(d, c("z", "e", "z off", "c"), z, mode = "edit")
  expect_equal(r$n_objects, 2L)
  expect_equal(r$boxes$xmin[2], 95, tolerance = 0.05)
  # abort leaves the file untouched
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  sr_review(d, "abort")
  expect_equal(readLines(file.path(d, "labels/train/a.txt")), sr_line(sr_objs[1, ]))
})

test_that("`model sam3` turns SAM 3 on in a review started without a model", {
  lab <- function(d) readLines(file.path(d, "labels/train/a.txt"))
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, "c", model = NULL)$n_objects, 1L)   # no model: nothing added
  # the photo is saved, opened again with SAM 3 and the 3 objects without a label are added
  d <- sr_dataset(c(sr_line(sr_objs[1, ])))
  r <- sr_review(d, c("model sam3", "c"), model = NULL)
  expect_equal(r[[length(r)]]$n_objects, 4L)
  expect_length(lab(d), 4L)
  # recorded as reviewed once, when it is saved with SAM 3
  expect_equal(pliman:::.yolo_review_log_read(d), "images/train/a.png")
  # an edit made before turning SAM 3 on is kept (it is saved before the photo opens again)
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  clk <- list(list(x = c(95, 105), y = c(50, 58)), NULL)   # object 2, drawn by hand
  r <- sr_review(d, c("a", "model sam3", "c"), clk, model = NULL)
  expect_equal(r[[length(r)]]$n_objects, 4L)
  # model off: the boxes found are kept, and the next search command is not available
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("model sam3", "model off", "x", "c"), model = NULL)
  expect_equal(r[[length(r)]]$n_objects, 4L)
  # off from the start, then on again on the same photo
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("model off", "model sam3", "c"))
  expect_equal(r[[length(r)]]$n_objects, 4L)
  # a name that is not SAM 3 is refused and the review goes on without a model
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, c("model yolo", "c"), model = NULL)$n_objects, 1L)
})

test_that("a box added by hand keeps the polygons of a segmentation dataset", {
  poly <- "0 0.100000 0.200000 0.150000 0.200000 0.150000 0.240000"
  d <- sr_dataset(poly)
  sr_review(d, c("a", "c"), list(list(x = c(90, 110), y = c(45, 60)), NULL), mode = "edit", task = "segment")
  l <- readLines(file.path(d, "labels/train/a.txt"))
  expect_equal(l[1], poly)
  expect_length(strsplit(l[2], " ")[[1]], 9L)
})

test_that("revise_tiles walks through the parts and adds objects part by part", {
  lab <- function(d) readLines(file.path(d, "labels/train/a.txt"))
  log_of <- function(d) pliman:::.yolo_review_log_read(d)
  # 2 x 2 parts, read row by row: objects 1, 2, 4 and 3 are in parts 1 to 4
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("", "", "", ""), sam3_tiles = 2, revise_tiles = TRUE)
  expect_equal(r$n_objects, 4L)
  expect_length(lab(d), 4L)
  expect_equal(log_of(d), "images/train/a.png")
  # stopping in part 2 saves what was seen and does not record the photo as reviewed
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, c("", "q"), sam3_tiles = 2, revise_tiles = TRUE)$n_objects, 2L)
  expect_length(log_of(d), 0L)
  # 'save' finishes the photo at once; p goes back without adding again; u stays in the part
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, c("", "p", "d 2", "u", "d 2", "", "", "save"), sam3_tiles = 2, revise_tiles = TRUE)$n_objects, 2L)
  expect_equal(log_of(d), "images/train/a.png")
  # replace: labels of parts not seen are kept
  d <- sr_dataset(c(sr_line(sr_objs[1, ] + c(-2, -2, 2, 2)), sr_line(sr_objs[3, ] + c(-2, -2, 2, 2))))
  r <- sr_review(d, c("", "q"), sam3_tiles = 2, revise_tiles = TRUE, mode = "replace")
  expect_equal(sort(r$boxes$xmax - r$boxes$xmin), c(10, 10, 14), tolerance = 1e-3)
})

test_that("`tiles` sets the parts of the photo on screen, and without a model every photo is in parts", {
  expect_equal(pliman:::.tile_cmd_grid(""), c(2L, 2L))
  expect_equal(pliman:::.tile_cmd_grid(" 3"), c(3L, 3L))
  expect_equal(pliman:::.tile_cmd_grid("3x2"), c(3L, 2L))
  expect_equal(pliman:::.tile_cmd_grid("3 2"), c(3L, 2L))
  expect_equal(pliman:::.tile_cmd_grid("9"), c(4L, 4L))
  expect_equal(pliman:::.tile_cmd_grid("off"), c(1L, 1L))
  expect_null(pliman:::.tile_cmd_grid("abc"))
  expect_null(pliman:::.tile_cmd_grid("2x2x2"))
  log_of <- function(d) pliman:::.yolo_review_log_read(d)
  last <- function(r) if (is.null(r$n_objects)) r[[length(r)]] else r
  # no model: the automatic grid of SAM 3 gives 1 part for these objects; now at least 2 x 2,
  # so stopping in part 2 leaves the photo not reviewed
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  sr_review(d, c("", "q"), model = NULL, revise_tiles = TRUE)
  expect_length(log_of(d), 0L)
  # `tiles off`: this photo whole
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("tiles off", "c"), model = NULL, revise_tiles = TRUE)
  expect_equal(last(r)$n_objects, 1L)
  expect_equal(log_of(d), "images/train/a.png")
  # `tiles` in a review without revise_tiles: saved, opened again in 2 x 2 parts
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  sr_review(d, c("tiles", "", "q"), model = NULL)
  expect_length(log_of(d), 0L)
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  sr_review(d, c("tiles 2x1", "", "c"), model = NULL)
  expect_equal(log_of(d), "images/train/a.png")
  # a grid not understood is refused; the photo stays whole
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(last(sr_review(d, c("tiles abc", "c"), model = NULL))$n_objects, 1L)
  expect_equal(log_of(d), "images/train/a.png")
  # SAM 3: the whole photo first (3 objects added), then the same photo in 2 x 2 parts
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("tiles", "", "", "", ""))
  expect_equal(last(r)$n_objects, 4L)
  expect_length(readLines(file.path(d, "labels/train/a.txt")), 4L)
  expect_equal(log_of(d), "images/train/a.png")
  # SAM 3 in parts, then `tiles off`: part 1 searched, then the whole photo
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("tiles off", "c"), sam3_tiles = 2, revise_tiles = TRUE)
  expect_equal(last(r)$n_objects, 4L)
  expect_equal(log_of(d), "images/train/a.png")
})

test_that("`crop` cuts the photo to its proportion and the labels follow", {
  # the area grows to the proportion of the photo (200 x 120 = 5:3) and stays inside it
  expect_equal(pliman:::.crop_rect_ratio(c(80, 180), c(40, 100), 200, 120), c(81L, 180L, 41L, 100L))
  r <- pliman:::.crop_rect_ratio(c(150, 199), c(0, 10), 200, 120)   # wide and at the corner
  expect_equal((r[2] - r[1] + 1) / (r[4] - r[3] + 1), 200 / 120, tolerance = 0.02)
  expect_true(r[1] >= 1 && r[2] <= 200 && r[3] >= 1 && r[4] <= 120)
  r <- pliman:::.crop_rect_ratio(c(10, 20), c(10, 110), 200, 120)   # tall: wider
  expect_equal((r[2] - r[1] + 1) / (r[4] - r[3] + 1), 200 / 120, tolerance = 0.02)
  # a square cut by the edge keeps the part inside
  p <- pliman:::.clip_poly_rect(c(-5, 5, 5, -5), c(0, 0, 10, 10), 100, 100)
  expect_equal(pliman:::.poly_area(p$x, p$y), 50)
  expect_null(pliman:::.clip_poly_rect(c(-9, -5, -5), c(0, 0, 5), 100, 100))
  # boxes: inside moved, cut by the edge clipped, mostly outside left out
  bx <- sr_boxes(c(95, 50, 105, 58, 76, 50, 86, 58, 72, 50, 82, 58))
  cl <- pliman:::.crop_labels(bx, list(), c(81L, 180L, 41L, 100L), 200, 120)
  expect_equal(cl$kept, 2L); expect_equal(cl$cut, 1L); expect_equal(cl$dropped, 1L)
  expect_equal(as.numeric(cl$boxes[1, c("xmin", "ymin", "xmax", "ymax")]), c(15, 10, 25, 18))
  expect_equal(as.numeric(cl$boxes[2, c("xmin", "xmax")]), c(0, 6))
  expect_equal(c(cl$w, cl$h), c(100, 60))
  # polygons (normalized in the file) come back in pixels of the cropped photo
  poly <- c(95, 50, 105, 50, 105, 58, 95, 58) / rep(c(200, 120), 4)
  cl <- pliman:::.crop_labels(bx[1, ], list(poly), c(81L, 180L, 41L, 100L), 200, 120)
  expect_equal(cl$polygons[[1]], c(15, 10, 25, 10, 25, 18, 15, 18), tolerance = 1e-9)
  # in the editor: the image file is cut, the original kept, the labels moved
  d <- sr_dataset(vapply(1:4, function(i) sr_line(sr_objs[i, ]), ""))
  clk <- list(list(x = c(80, 180), y = c(40, 100)))
  r <- sr_review(d, c("crop", "y", "c"), clk, model = NULL)
  img <- file.path(d, "images/train/a.png")
  expect_equal(dim(pliman::image_import(img))[1:2], c(100, 60))
  expect_true(file.exists(file.path(d, "crop_backup", "a.png.orig")))
  expect_equal(dim(pliman::image_import(file.path(d, "crop_backup", "a.png.orig"), )), c(200, 120, 3))
  l <- readLines(file.path(d, "labels/train/a.txt"))
  expect_length(l, 2L)
  expect_equal(as.numeric(strsplit(l[1], " ")[[1]]), c(0, 0.2, 14 / 60, 0.1, 8 / 60), tolerance = 1e-5)
  expect_equal(pliman:::.yolo_review_log_read(d), "images/train/a.png")
  # with SAM 3 the cropped photo is searched again: objects 2 and 3 are found in it
  d <- sr_dataset(sr_line(sr_objs[2, ]))
  r <- sr_review(d, c("c"), mode = "edit")   # (nothing added in edit mode)
  r <- sr_review(d, c("crop", "y", "c"), clk)
  expect_length(readLines(file.path(d, "labels/train/a.txt")), 2L)
  # answering no leaves photo and labels as they were
  d <- sr_dataset(sr_line(sr_objs[2, ]))
  sr_review(d, c("crop", "n", "c"), clk, model = NULL)
  expect_equal(dim(pliman::image_import(file.path(d, "images/train/a.png")))[1:2], c(200, 120))
  expect_false(dir.exists(file.path(d, "crop_backup")))
})

test_that("`pick` starts a photo over from boxes drawn now, and `model sam3 pick` opens straight into it", {
  lab <- function(d) readLines(file.path(d, "labels/train/a.txt"))
  wrong <- sr_line(c(100, 10, 110, 18))           # a box on the background
  draw1 <- list(list(x = c(20, 30), y = c(20, 28)), NULL)   # object 1, then <Esc>
  # no model: SAM 3 is turned on and the photo opens in pick (no search from the wrong box)
  d <- sr_dataset(wrong)
  r <- sr_review(d, c("model sam3 pick", "c"), draw1, model = NULL)
  r <- if (is.null(r$n_objects)) r[[length(r)]] else r
  expect_equal(r$n_objects, 4L)
  expect_equal(sort(r$boxes$xmin), sort(sr_objs[, 1]), tolerance = 1e-3)   # the wrong box is gone
  expect_length(lab(d), 4L)
  expect_equal(pliman:::.yolo_review_log_read(d), "images/train/a.png")
  # SAM 3 on: the wrong box stays until pick replaces it
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, "c")$n_objects, 5L)
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, c("pick", "c"), draw1)$n_objects, 4L)
  # u brings back the labels before pick; <Esc> at once keeps them
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, c("pick", "u", "c"), draw1)$n_objects, 5L)
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, c("pick", "c"), list(NULL))$n_objects, 5L)
  # without SAM 3, pick only says how to turn it on
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, c("pick", "c"), draw1, model = NULL)$n_objects, 1L)
  # in parts: only the labels of the part on screen are replaced (the wrong box is in part 2)
  d <- sr_dataset(wrong)
  r <- sr_review(d, c("pick", "", "", "", ""), draw1, sam3_tiles = 2, revise_tiles = TRUE)
  expect_equal(r$n_objects, 5L)
  expect_true(any(abs(r$boxes$xmin - 100) < 1e-6))
  # `model sam3 pick` in part 2 opens the photo again in part 2 and replaces its labels only;
  # parts seen before stay seen, the next ones are searched when shown
  d <- sr_dataset(wrong)
  draw2 <- list(list(x = c(95, 105), y = c(50, 58)), NULL)
  r <- sr_review(d, c("tiles", "", "model sam3 pick", "", "", ""), draw2, model = NULL)
  r <- if (is.null(r$n_objects)) r[[length(r)]] else r
  expect_false(any(abs(r$boxes$xmin - 100) < 1e-6))   # the wrong box is gone
  expect_equal(sort(r$boxes$xmin), c(60, 95, 150), tolerance = 1e-3)
  expect_equal(pliman:::.yolo_review_log_read(d), "images/train/a.png")
  # mode = "edit": only the part on screen is searched; part 2 keeps its box
  d <- sr_dataset(wrong)
  expect_equal(sr_review(d, c("pick", "", "", "", ""), draw1, sam3_tiles = 2, revise_tiles = TRUE, mode = "edit")$n_objects, 2L)   # object 1 + the box of part 2
})

test_that("the threshold and the search act on the part on screen", {
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  r <- sr_review(d, c("", "", "t 0.95", "x", "q"), sam3_tiles = 2, revise_tiles = TRUE)
  expect_equal(r$n_objects, 2L)   # object 4 dropped in part 3, object 2 of part 2 kept
  # edit mode: parts only enlarge the photo until x is asked for
  d <- sr_dataset(sr_line(sr_objs[1, ]))
  expect_equal(sr_review(d, c("", "", "", "x", "c"), sam3_tiles = 2, revise_tiles = TRUE, mode = "edit")$n_objects, 2L)
})
