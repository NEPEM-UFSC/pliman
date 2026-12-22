# Windows paths: .fix_path(), .fix_path_args() and pliman_path()

test_that(".fix_path turns back slashes into forward slashes", {
  expect_identical(pliman:::.fix_path("C:\\Users\\me\\photos"), "C:/Users/me/photos")
  expect_identical(pliman:::.fix_path("\\\\server\\share\\x"), "//server/share/x")
  expect_identical(pliman:::.fix_path("sam3"), "sam3")
  expect_identical(pliman:::.fix_path(c("a\\b", NA)), c("a/b", NA))
  expect_identical(pliman:::.fix_path(1:3), 1:3)
  expect_identical(pliman:::.fix_path(character()), character())
})

test_that(".fix_path rebuilds letters lost to escape sequences", {
  # what R makes of "D:\novo\teste\banco\final\relatorio\alfa\verde" typed with single back slashes
  bad <- "D:\novo\teste\banco\final\relatorio\alfa\verde"
  out <- suppressMessages(pliman:::.fix_path(bad, "dir"))
  expect_message(pliman:::.fix_path(bad, "dir"), "control characters")
  expect_identical(out, "D:/novo/teste/banco/final/relatorio/alfa/verde")
})

test_that(".fix_path_args fixes supplied arguments only", {
  f <- function(dir, n = 1, model = "sam3") { pliman:::.fix_path_args(); list(dir, model) }
  expect_identical(f("C:\\a\\b"), list("C:/a/b", "sam3"))
  expect_identical(f(dir = "x/y", model = "m\\w.onnx"), list("x/y", "m/w.onnx"))
  # missing() is preserved
  g <- function(dir) { pliman:::.fix_path_args(); missing(dir) }
  expect_true(g())
  expect_false(g("a\\b"))
  # lazy defaults that use later local variables still work
  h <- function(x, out_dir = file.path(y, "o")) { pliman:::.fix_path_args(); y <- "a"; out_dir }
  expect_identical(h(1), "a/o")
  # non-character values are untouched
  k <- function(img) { pliman:::.fix_path_args(); img }
  m <- matrix(1:4, 2)
  expect_identical(k(m), m)
  # names and other attributes are kept
  v <- c(first = "a\\b")
  expect_identical(k(v), c(first = "a/b"))
})

test_that("exported functions accept paths corrupted by escapes", {
  skip_on_cran()
  base <- tempfile("pathtest")
  dir.create(file.path(base, "novo"), recursive = TRUE)
  on.exit(unlink(base, recursive = TRUE), add = TRUE)
  img <- image_pliman("sev_leaf.jpg")
  image_export(img, file.path(base, "novo", "leaf.jpg"))
  base_bs <- gsub("/", "\\", normalizePath(base, winslash = "/"), fixed = TRUE)
  bad <- paste0(base_bs, "\novo\\leaf.jpg")       # "\n" typed in "...\novo\leaf.jpg"
  expect_true(grepl("\n", bad, fixed = TRUE))
  expect_message(image_import(bad, plot = FALSE), "control characters")
  x <- suppressMessages(image_import(bad, plot = FALSE))
  expect_identical(class(x), class(img))
  expect_identical(dim(x)[1:2], dim(img)[1:2])
})

test_that("pliman_path cleans pasted paths", {
  expect_identical(pliman_path("C:\\Users\\me\\photos"), "C:/Users/me/photos")
  expect_identical(pliman_path("\"F:\\minneapple\\detection_yolo\""), "F:/minneapple/detection_yolo")
  expect_identical(pliman_path("  'D:\\data\\' "), "D:/data")
  expect_identical(pliman_path("file:///C:/x/y.jpg"), "C:/x/y.jpg")
  expect_identical(pliman_path(c("\"C:\\a\"", "", "\"C:\\b\"")), c("C:/a", "C:/b"))
  expect_identical(pliman_path("/"), "/")
  expect_error(pliman_path(file.path(tempdir(), "does_not_exist_123"), must_exist = TRUE), "not found")
  expect_error(pliman_path(1), "character")
})
