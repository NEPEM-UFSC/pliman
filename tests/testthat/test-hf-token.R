test_that("set_hf_token() sets HF_TOKEN, never prints it and can keep it in .Renviron", {
  withr::local_envvar(HF_TOKEN = NA)
  fake <- "hf_abcdefghij0123456789"
  m <- testthat::capture_messages(set_hf_token(fake, persist = FALSE))
  expect_equal(Sys.getenv("HF_TOKEN"), fake)
  expect_false(any(grepl(fake, m, fixed = TRUE)))
  # persist: replaces an existing HF_TOKEN line, keeps the others
  renv <- withr::local_tempfile(lines = c("FOO=1", "HF_TOKEN=hf_old"))
  suppressMessages(set_hf_token(fake, persist = TRUE, renviron = renv))
  expect_equal(readLines(renv), c("FOO=1", paste0("HF_TOKEN=", fake)))
  new_file <- withr::local_tempfile()
  suppressMessages(set_hf_token(fake, persist = TRUE, renviron = new_file))
  expect_equal(readLines(new_file), paste0("HF_TOKEN=", fake))
  expect_error(set_hf_token("not-a-token", persist = FALSE), "Hugging Face token")
  expect_error(set_hf_token("", persist = FALSE), "No token")
})
