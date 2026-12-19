# yolo_dataset_export(revise_tiles = ): tile plan, merging and the whole loop with fake
# detectors (no model needed).

# photo 200 x 120 with white 10 x 8 objects; the third one is on the limit between two parts
yt_objs <- rbind(c(20, 20, 30, 28), c(150, 90, 160, 98), c(96, 30, 106, 38), c(60, 100, 70, 108))
yt_photo <- function(objs = yt_objs) {
  a <- array(as.raw(0L), c(200, 120, 3))
  for (i in seq_len(nrow(objs))) a[(objs[i, 1] + 1):objs[i, 3], (objs[i, 2] + 1):objs[i, 4], ] <- as.raw(255L)
  a
}
yt_dir <- function(n = 1) {
  d <- tempfile("raw_")
  dir.create(d)
  for (k in seq_len(n)) image_export(as_image(yt_photo()), paste0("p", k, ".png"), subfolder = d)
  d
}
# finds the white objects that are entirely in the image it receives
yt_find <- function(mat) {
  m <- matrix(as.integer(mat[, , 1]) == 255L, nrow = dim(mat)[1])
  lab <- pliman:::bwlabel_cpp(m)
  b <- do.call(rbind, lapply(seq_len(max(lab)), function(i) {
    w <- which(lab == i, arr.ind = TRUE)
    if (diff(range(w[, 1])) < 9 || diff(range(w[, 2])) < 7) return(NULL)
    data.frame(xmin = min(w[, 1]) - 1, ymin = min(w[, 2]) - 1, xmax = max(w[, 1]), ymax = max(w[, 2]), score = 0.9)
  }))
  if (is.null(b)) return(list(boxes = data.frame(), contours = list()))
  d <- dim(mat)
  list(boxes = b, contours = lapply(seq_len(nrow(b)), function(i) {
    cbind(c(b$xmin[i], b$xmax[i], b$xmax[i], b$xmin[i]), c(b$ymin[i], b$ymin[i], b$ymax[i], b$ymax[i]))
  }))
}
yt_labels <- function(ds, name = "p1") {
  l <- readLines(list.files(file.path(ds, "labels"), paste0(name, "[.]txt$"), recursive = TRUE, full.names = TRUE))
  lapply(strsplit(l, " "), as.numeric)
}
# boxes in pixels, sorted by x
yt_px <- function(v) {
  b <- t(vapply(v, function(z) if (length(z) == 5L) {
    c((z[2] - z[4] / 2) * 200, (z[3] - z[5] / 2) * 120, (z[2] + z[4] / 2) * 200, (z[3] + z[5] / 2) * 120)
  } else {
    x <- z[-1][c(TRUE, FALSE)] * 200; y <- z[-1][c(FALSE, TRUE)] * 120
    c(min(x), min(y), max(x), max(y))
  }, numeric(4)))
  b[order(b[, 1]), , drop = FALSE]
}
yt_truth <- yt_objs[order(yt_objs[, 1]), ]
yt_export <- function(raw, ..., model = "sam3") {
  ds <- tempfile("ds_")
  suppressMessages(utils::capture.output(
    yolo_dataset_export(raw, model = model, class_names = "seed", dir = ds, move = FALSE,
                        split = c(train = 1, val = 0), ...)))
  ds
}

test_that("revise_tiles is checked", {
  f <- pliman:::.tile_option
  expect_null(f(FALSE)); expect_null(f(NULL))
  expect_equal(f(TRUE), "auto")
  expect_equal(f(2), c(2L, 2L))
  expect_equal(f(c(3, 9)), c(3L, 4L))
  expect_error(f("yes")); expect_error(f(0)); expect_error(f(1:3)); expect_error(f(NA))
})

test_that("the plan follows the photo and then the objects", {
  n <- function(...) length(pliman:::.tile_plan(...))
  expect_equal(n(4000, 3000, "auto"), 4L)
  expect_equal(n(4000, 1500, "auto"), 2L)
  expect_equal(n(1920, 1920, "auto", c(5, 6, 5)), 9L)
  one <- pliman:::.tile_plan(1920, 1920, "auto", 400)
  expect_length(one, 1L)
  expect_null(one[[1]]$crop)
  expect_equal(n(4000, 3000, c(3L, 2L), 400), 6L)
  # the margin holds an object centred on the limit
  t1 <- pliman:::.tile_plan(1000, 1000, c(2L, 2L), 60)[[1]]
  expect_gte(t1$crop[2] - t1$core[2], 60)
})

test_that("parts are merged in photo pixels, without repeated objects", {
  tl <- pliman:::.sam3_rv_tiles(200, 120, c(2L, 1L), 20)
  bx <- function(...) data.frame(xmin = c(...)[1], ymin = c(...)[2], xmax = c(...)[3], ymax = c(...)[4], conf = 0.9, class_id = 0L)
  a <- pliman:::.tile_merge(list(boxes = NULL, polys = list()), bx(90, 10, 105, 20), list(c(0.5, 0.5, 0.6, 0.5, 0.6, 0.6)), tl[[1]], 200, 120)
  off <- tl[[2]]$crop[1] - 1
  tw <- diff(tl[[2]]$crop[1:2]) + 1
  same <- bx(91 - off, 10, 105 - off, 20)
  expect_equal(nrow(pliman:::.tile_merge(a, same, list(), tl[[2]], 200, 120)$boxes), 1L)
  other <- same; other$class_id <- 1L
  expect_equal(nrow(pliman:::.tile_merge(a, other, list(), tl[[2]], 200, 120)$boxes), 2L)
  far <- pliman:::.tile_merge(a, bx(50, 50, 60, 60), list(c(50 / tw, 50 / 120, 60 / tw, 50 / 120, 60 / tw, 0.5)), tl[[2]], 200, 120)
  expect_equal(far$boxes$xmin, c(90, 50 + off))
  expect_length(far$polys, 2L)
  expect_equal(far$polys[[2]], c((50 + off) / 200, 50 / 120, (60 + off) / 200, 50 / 120, (60 + off) / 200, 0.5))
  # seen as context in the part it touches
  expect_equal(pliman:::.tile_prior(a, tl[[2]])$xmin, 90 - off)
  expect_null(pliman:::.tile_prior(list(boxes = bx(1, 1, 5, 5)), tl[[2]]))
})

test_that("exemplars of the photo go to the part that holds them", {
  tl <- pliman:::.sam3_rv_tiles(200, 120, c(2L, 1L), 20)
  p <- pliman:::.tile_prompt(cbind(c(10, 150), c(5, 60)), matrix(c(140, 10, 160, 30), 1), tl[[2]])
  off <- tl[[2]]$crop[1] - 1
  expect_equal(unname(p$points), cbind(150 - off, 60))
  expect_equal(unname(p$boxes), matrix(c(140 - off, 10, 160 - off, 30), 1))
  expect_null(pliman:::.tile_prompt(cbind(10, 5), NULL, tl[[2]])$points)
})

test_that("SAM 3 labels by parts are the labels of the whole photo", {
  seen <- list()
  fake <- function(mat, boxes = NULL, memory = NULL, ...) {
    seen[[length(seen) + 1L]] <<- list(dim = dim(mat)[1:2], n_ex = NROW(boxes), mem = length(memory))
    yt_find(mat)
  }
  local_mocked_bindings(.run_sam3 = fake)
  raw <- yt_dir(2)
  for (task in c("detect", "segment")) {
    seen <- list()
    whole <- yt_export(raw, task = task, interactive = FALSE)
    expect_length(seen, 2L)
    expect_equal(seen[[1]]$dim, c(200, 120))
    seen <- list()
    parts <- yt_export(raw, task = task, interactive = FALSE, revise_tiles = 2)
    expect_length(seen, 8L)
    expect_true(all(vapply(seen, function(s) s$dim[1] < 200 && s$dim[2] < 120, NA)))
    for (p in c("p1", "p2")) {
      expect_equal(yt_px(yt_labels(parts, p)), yt_truth, tolerance = 0.01)
      expect_equal(yt_px(yt_labels(whole, p)), yt_truth, tolerance = 0.01)
    }
    if (task == "segment") expect_true(all(lengths(yt_labels(parts)) > 5L))
    im <- image_import(list.files(file.path(parts, "images/train"), full.names = TRUE)[1])
    expect_equal(dim(im)[1:2], c(200, 120))
  }
  # exemplar boxes in photo pixels: that part goes first and feeds the memory of the others
  seen <- list()
  ds <- yt_export(raw, task = "detect", interactive = FALSE, revise_tiles = 2,
                  prompt = matrix(c(150, 90, 160, 98), 1))
  expect_equal(seen[[1]]$n_ex, 1L)
  expect_equal(vapply(seen, function(s) s$n_ex, 1)[-1], rep(0, 7))
  expect_true(all(vapply(seen, function(s) s$mem, 1)[-1] > 0))
  expect_equal(yt_px(yt_labels(ds)), yt_truth, tolerance = 0.01)
  # per photo, not per part
  ds <- yt_export(raw, task = "detect", interactive = FALSE, revise_tiles = 2, max_objects = 3)
  expect_length(yt_labels(ds), 3L)
})

test_that("PerSAM uses the parts and carries its prototypes", {
  calls <- list()
  fake <- function(mat, exemplar_points = NULL, precomputed_prototypes = NULL, ...) {
    calls[[length(calls) + 1L]] <<- list(pts = exemplar_points, pre = !is.null(precomputed_prototypes))
    c(yt_find(mat), list(prototypes = list(semantic = list(1), negative = NULL)))
  }
  local_mocked_bindings(.run_persam = fake, .compact_prototypes = function(x, ...) x,
                        .persam_reviewed_negatives = function(...) NULL)
  ds <- yt_export(yt_dir(2), model = "persam", task = "detect", interactive = FALSE, revise_tiles = 2,
                  prompt = cbind(x = c(155, 25), y = c(94, 24)))
  expect_length(calls, 8L)
  expect_equal(sum(vapply(calls, function(k) NROW(k$pts), 1)), 2)
  expect_equal(vapply(calls, function(k) k$pre, NA), c(FALSE, rep(TRUE, 7)))
  for (p in c("p1", "p2")) expect_equal(yt_px(yt_labels(ds, p)), yt_truth, tolerance = 0.01)
})

# Interactive session: scripted answer for each reviewed part.
yt_session <- function(raw, answer, ..., env = parent.frame()) {
  st <- new.env(); st$n <- 0L; st$steps <- list()
  local_mocked_bindings(
    .run_sam3 = function(mat, ...) yt_find(mat), .sam3_pf_depth = function() 0L,
    .sam3_draw_boxes = function(...) data.frame(xmin = 5, ymin = 5, xmax = 15, ymax = 15),
    .interactive_fewshot_review_step = function(curr_boxes = NULL, boxes = curr_boxes, ...) {
      a <- list(...)
      st$n <- st$n + 1L
      st$steps[[st$n]] <- list(core = a$core, next_item = a$next_item, prior = NROW(a$prior_boxes))
      res <- a$rerun_fn(0.5)
      b <- res$boxes
      if (nrow(b) > 0L) { b$conf <- b$score; b$score <- NULL; b$class_id <- 0L; b$class_name <- "seed"; b$label <- "seed" }
      list(action = answer[st$n], boxes = b, polygons = list(), conf = 0.5)
    }, .env = env)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  st$ds <- yt_export(raw, task = "detect", interactive = TRUE, ...)
  st
}

test_that("an interactive session reviews part by part", {
  s <- yt_session(yt_dir(1), rep("accept", 4), revise_tiles = 2)
  expect_equal(s$n, 4L)
  expect_equal(vapply(s$steps, function(x) x$next_item, ""), c(rep("next part", 3), "next image"))
  expect_false(any(vapply(s$steps, function(x) is.null(x$core), NA)))
  expect_equal(yt_px(yt_labels(s$ds)), yt_truth, tolerance = 0.01)
})

test_that("stopping midway keeps what was labelled; without parts nothing changes", {
  s <- yt_session(yt_dir(2), c("accept", "stop"), revise_tiles = 2)
  expect_equal(s$n, 2L)
  expect_equal(basename(list.files(file.path(s$ds, "labels"), "txt$", recursive = TRUE)), "p1.txt")
  got <- yt_px(yt_labels(s$ds))
  expect_true(nrow(got) >= 1L && nrow(got) < 4L)
  s <- yt_session(yt_dir(2), rep("accept", 2))
  expect_equal(s$n, 2L)
  expect_null(s$steps[[1]]$core)
  expect_equal(s$steps[[1]]$next_item, "next image")
})

test_that("other label sources ignore revise_tiles with a warning", {
  f <- tempfile("x_")
  expect_message(
    try(yolo_dataset_export(yt_dir(1), model = NULL, class_names = "seed", dir = f, move = FALSE,
                            interactive = FALSE, revise_tiles = TRUE), silent = TRUE),
    "revise_tiles")
})

test_that("exemplar crops can keep a margin around the object", {
  a <- yt_photo()
  b <- data.frame(xmin = 150, ymin = 90, xmax = 160, ymax = 98)
  mem <- pliman:::.sam3_memory_add(NULL, a, b, max_n = 3, context = 2.5)
  expect_true(all(dim(mem[[1]])[1:2] > c(10, 8)))
  cv <- pliman:::.sam3_canvas(a, mem)
  bx <- as.numeric(cv$boxes)
  expect_equal(bx[3:4] - bx[1:2], c(10, 8))
  expect_true(all(as.integer(cv$mat[(bx[1] + 1):bx[3], (bx[2] + 1):bx[4], 1]) == 255L))
  expect_equal(as.integer(cv$mat[bx[1], bx[2] + 1, 1]), 0L)
  # without it, the crop is the object
  expect_equal(dim(pliman:::.sam3_memory_add(NULL, a, b, max_n = 3)[[1]]), c(10, 8, 3))
})

# ---- zoom (`z`) in the interactive loops of yolo_dataset_export() ---------------------------
zm_locator <- function(clicks, env = parent.frame()) {
  gr <- asNamespace("graphics")
  old <- graphics::locator
  set <- function(v) { unlockBinding("locator", gr); assign("locator", v, envir = gr); lockBinding("locator", gr) }
  set(function(...) { p <- if (length(clicks)) clicks[[1]] else NULL; clicks <<- clicks[-1]; p })
  withr::defer(set(old), envir = env)
}

test_that("the zoom area comes from 2 clicks and stays inside the image", {
  zm_locator(list(list(x = c(150, 20), y = c(-5, 60)), NULL, list(x = c(10, 15), y = c(10, 12))))
  suppressMessages({
    expect_equal(pliman:::.zoom_pick(200, 120), c(20, 150, 0, 60))
    expect_null(pliman:::.zoom_pick(200, 120))            # <Esc>: the whole image
    expect_null(pliman:::.zoom_pick(200, 120))            # too small
  })
  # the review plot shows only the area asked
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  im <- pliman::as_image(array(0.5, c(200, 120, 3)))
  pliman:::.render_fewshot_review_plot(im, view = c(20, 150, 0, 60), badge = FALSE)
  u <- graphics::par("usr")
  expect_true(u[1] >= 15 && u[2] <= 155)
})

test_that("manual boxes can be drawn in a zoomed area, in pixels of the whole image", {
  f <- pliman:::.yolo_interactive_manual_label
  body(f) <- as.call(c(as.name("{"), as.list(body(f))[-(1:2)]))   # without the interactive() check
  answers <- c("z", "z off", "")                                # drawing starts after the zoom
  e <- new.env(parent = asNamespace("pliman"))
  e$readline <- function(prompt = "") { a <- answers[1]; answers <<- answers[-1]; if (is.na(a)) "" else a }
  environment(f) <- e
  zm_locator(list(NULL,                                     # first collection: <Esc>
                  list(x = c(100, 200), y = c(0, 60)),       # z: the area
                  list(x = 120, y = 10), list(x = 130, y = 20), NULL))   # one box, <Esc>
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  im <- pliman::as_image(array(0.5, c(200, 120, 3)))
  r <- suppressMessages(f(im, class_names = "seed", verbose = FALSE))
  expect_equal(nrow(r$boxes), 1L)
  expect_equal(as.numeric(r$boxes[1, c("xmin", "ymin", "xmax", "ymax")]), c(120, 10, 130, 20))
})

test_that("the PerSAM / SAM 3 review zooms and keeps the zoom in its redraws", {
  f <- pliman:::.interactive_fewshot_review_step
  answers <- c("z", "c")
  e <- new.env(parent = asNamespace("pliman"))
  e$readline <- function(prompt = "") { a <- answers[1]; answers <<- answers[-1]; if (is.na(a)) "c" else a }
  environment(f) <- e
  zm_locator(list(list(x = c(100, 200), y = c(0, 60))))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  im <- pliman::as_image(array(0.5, c(200, 120, 3)))
  b <- data.frame(xmin = 120, ymin = 10, xmax = 130, ymax = 20, score = 0.9)
  r <- suppressMessages(f(im, b, list(), NULL, array(0.5, c(200, 120, 3)), 200, 120, NULL,
                          task = "detect", badge = FALSE))
  expect_identical(r$action, "continue")
  u <- graphics::par("usr")
  # x shows the area; y grows only to keep the aspect ratio in the square device
  expect_true(u[1] >= 95 && u[2] <= 205 && abs(diff(u[3:4])) < 110)
})

# zoom before the exemplars: <Esc> with no exemplar, `z`, then the exemplars are given in the area
yt_exzoom <- function(model, answers, review) {
  f <- yolo_dataset_export
  e <- new.env(parent = asNamespace("pliman"))
  e$readline <- function(prompt = "") { a <- answers[1]; answers <<- answers[-1]; if (is.na(a)) "" else a }
  environment(f) <- e
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  ds <- tempfile("ds_")
  suppressMessages(utils::capture.output(
    f(yt_dir(1), model = model, class_names = "seed", dir = ds, move = FALSE, task = "detect",
      split = c(train = 1, val = 0), interactive = TRUE)))
  ds
}
yt_review_accept <- function(curr_boxes = NULL, boxes = curr_boxes, ...) {
  a <- list(...)
  b <- if (is.function(a$rerun_fn)) a$rerun_fn(0.5)$boxes else a$r_boxes   # SAM 3 / PerSAM
  if (NROW(b) > 0L) {
    b$conf <- if (is.null(b$score)) 0.9 else b$score; b$score <- NULL; b$class_id <- 0L; b$class_name <- "seed"; b$label <- "seed"
  }
  list(action = "accept", boxes = b, polygons = list(), conf = 0.5)
}

test_that("SAM 3 exemplars can be drawn in a zoomed area", {
  usr <- list()
  draws <- list(data.frame(xmin = numeric(0), ymin = numeric(0), xmax = numeric(0), ymax = numeric(0)),
                data.frame(xmin = 150, ymin = 90, xmax = 160, ymax = 98))
  ex_seen <- NULL
  local_mocked_bindings(
    .run_sam3 = function(mat, boxes = NULL, ...) { if (is.null(ex_seen)) ex_seen <<- boxes; yt_find(mat) },
    .sam3_pf_depth = function() 0L,
    .zoom_pick = function(...) c(100, 200, 0, 60),
    .sam3_draw_boxes = function(...) { usr[[length(usr) + 1L]] <<- graphics::par("usr"); d <- draws[[1]]; draws <<- draws[-1]; d },
    .interactive_fewshot_review_step = yt_review_accept)
  ds <- yt_exzoom("sam3", c("z"))
  expect_length(usr, 2L)
  expect_true(usr[[1]][1] < 10 && usr[[1]][2] > 190)     # whole photo first
  expect_true(usr[[2]][1] > 90 && usr[[2]][2] < 210)     # then the zoomed area
  expect_equal(as.numeric(unlist(ex_seen))[1:4], c(150, 90, 160, 98))   # photo pixels
  expect_equal(yt_px(yt_labels(ds)), yt_truth, tolerance = 0.01)
})

test_that("PerSAM exemplars can be clicked in a zoomed area; unknown answers do not skip", {
  usr <- list()
  pts_seen <- NULL
  clicks <- list(NULL, NULL, list(x = 155, y = 94))
  gr <- asNamespace("graphics"); old <- graphics::locator
  set <- function(v) { unlockBinding("locator", gr); assign("locator", v, envir = gr); lockBinding("locator", gr) }
  set(function(...) { usr[[length(usr) + 1L]] <<- graphics::par("usr"); p <- clicks[[1]]; clicks <<- clicks[-1]; p })
  withr::defer(set(old))
  local_mocked_bindings(
    .run_persam = function(mat, exemplar_points = NULL, ...) {
      if (is.null(pts_seen)) pts_seen <<- exemplar_points
      c(yt_find(mat), list(prototypes = list(semantic = list(1), negative = NULL)))
    },
    .compact_prototypes = function(x, ...) x, .persam_reviewed_negatives = function(...) NULL,
    .zoom_pick = function(...) c(100, 200, 0, 60),
    .interactive_fewshot_review_step = yt_review_accept)
  ds <- yt_exzoom("persam", c("zz", "z"))   # "zz" is not an option: asked again, not skipped
  expect_length(usr, 3L)
  expect_true(usr[[2]][1] < 10)                       # after "zz": whole photo again
  expect_true(usr[[3]][1] > 90 && usr[[3]][2] < 210)  # after "z": the zoomed area
  expect_equal(as.numeric(pts_seen[1, 1:2]), c(155, 94))
  expect_equal(yt_px(yt_labels(ds)), yt_truth, tolerance = 0.01)
})

test_that("PerSAM `s` in a zoomed review clicks the new exemplars in the same zoom", {
  usr <- list()
  clicks <- list(list(x = 25, y = 24), list(x = 155, y = 94))
  gr <- asNamespace("graphics"); old <- graphics::locator
  set <- function(v) { unlockBinding("locator", gr); assign("locator", v, envir = gr); lockBinding("locator", gr) }
  set(function(...) { usr[[length(usr) + 1L]] <<- graphics::par("usr"); p <- clicks[[1]]; clicks <<- clicks[-1]; p })
  withr::defer(set(old))
  n_rev <- 0L
  local_mocked_bindings(
    .run_persam = function(mat, ...) c(yt_find(mat), list(prototypes = list(semantic = list(1), negative = NULL))),
    .compact_prototypes = function(x, ...) x, .persam_reviewed_negatives = function(...) NULL,
    .interactive_fewshot_review_step = function(...) {
      n_rev <<- n_rev + 1L
      if (n_rev == 1L) return(list(action = "resample", view = c(100, 200, 0, 60)))
      yt_review_accept(...)
    })
  ds <- yt_exzoom("persam", character(0))
  expect_equal(n_rev, 2L)
  expect_length(usr, 2L)
  expect_true(usr[[1]][1] < 10)                       # first exemplars: whole photo
  expect_true(usr[[2]][1] > 90 && usr[[2]][2] < 210)  # after `s`: the zoom of the review
  expect_equal(yt_px(yt_labels(ds)), yt_truth, tolerance = 0.01)
})

test_that("yolo_dataset_review(split = ) reviews only that split", {
  ds <- tempfile("sp_")
  for (sp in c("train", "val", "test")) {
    dir.create(file.path(ds, "images", sp), recursive = TRUE); dir.create(file.path(ds, "labels", sp), recursive = TRUE)
    for (k in 1:2) {
      image_export(as_image(yt_photo()), paste0(sp, k, ".png"), subfolder = file.path(ds, "images", sp))
      writeLines("0 0.125 0.2 0.05 0.066", file.path(ds, "labels", sp, paste0(sp, k, ".txt")))
    }
  }
  writeLines(c("names:", "  0: seed"), file.path(ds, "data.yaml"))
  shown <- function(...) {
    f <- yolo_dataset_review
    e <- new.env(parent = asNamespace("pliman"))
    e$readline <- function(prompt = "") "q"
    environment(f) <- e
    m <- testthat::capture_messages(f(ds, interactive = TRUE, ...))
    unique(regmatches(m, regexpr("(train|val|test)[0-9][.]png", m)))
  }
  expect_setequal(shown(split = "val"), c("val1.png", "val2.png"))
  expect_setequal(shown(split = "test"), c("test1.png", "test2.png"))
  expect_length(shown(), 6L)                  # split not given: every split
  expect_length(shown(split = "all"), 6L)
})
