# Fits stored by opal 0.1.5 to 0.2.3 hold another checksum of opal_model(), whose
# objective is the same (#356 moved the recruitment priors for simulate()).

test_that("objects stored by earlier versions read without a warning about the model", {
  skip_on_covr()  # covr edits opal_model(), so its checksum is another
  current <- opal:::.opal_model_metadata()$signature
  earlier <- opal:::.opal_equivalent_signatures$earlier
  # When opal_model() changes, compare its values with those of `earlier` again
  # before updating `current`.
  expect_true(current %in% opal:::.opal_equivalent_signatures$current)
  file <- system.file("extdata", "assessment_example.rds", package = "opal")
  expect_no_warning(x <- opal_read(file))
  expect_true(x$model$signature %in% earlier)
  # rebuild = TRUE compares the stored objective with the model's.
  expect_no_warning(opal_read(file, rebuild = TRUE))
})

test_that("the checksums of both line ends count, on either system", {
  # .opal_text_checksum() writes CRLF line ends on Windows.
  skip_on_covr()
  text <- enc2utf8(opal:::.opal_function_text(opal_model))
  checksum <- function(end) {
    file <- withr::local_tempfile()
    con <- file(file, "wb")
    writeChar(paste0(gsub("\n", end, text, fixed = TRUE), end), con, eos = NULL, useBytes = TRUE)
    close(con)
    unname(tools::md5sum(file))
  }
  equivalent <- opal:::.opal_equivalent_signatures
  expect_identical(c(lf = checksum("\n"), crlf = checksum("\r\n")), equivalent$current)
  for (current in equivalent$current) for (saved in unlist(equivalent)) {
    expect_true(opal:::.opal_signature_matches(saved, current))
  }
  # An object of 0.2.3 on Windows holds the other checksum. Its value cannot be
  # calculated from this version's text, so it is stated again here.
  x <- opal_build(small_opal_object(FALSE))
  y <- unclass(x)
  y$model$signature <- "aa398708a97d185c3bed357074a7b8bc"
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  expect_no_warning(opal_read(file))
})

test_that("any other checksum still warns", {
  current <- opal:::.opal_model_metadata()$signature
  matches <- opal:::.opal_signature_matches
  expect_true(matches(current, current))
  expect_false(matches("other", current))
  expect_false(matches(NULL, current))
  # The earlier checksum is not accepted by another opal_model().
  for (earlier in opal:::.opal_equivalent_signatures$earlier) {
    expect_false(matches(earlier, "other"))
  }
  x <- opal_build(small_opal_object(FALSE))
  y <- unclass(x)
  y$model$signature <- "other"
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  expect_warning(opal_read(file), "implementation checksum differs")
})
