# Fits stored by opal 0.1.5 to 0.2.3 hold another checksum of opal_model(), whose
# objective is the same (#356 moved the recruitment priors for simulate()).

test_that("objects stored by earlier versions read without a warning about the model", {
  skip_on_covr()  # covr edits opal_model(), so its checksum is another
  current <- opal:::.opal_model_metadata()$signature
  earlier <- opal:::.opal_equivalent_signatures$earlier
  # When opal_model() changes, compare its values with those of `earlier` again
  # before updating `current`.
  expect_identical(current, opal:::.opal_equivalent_signatures$current)
  file <- system.file("extdata", "assessment_example.rds", package = "opal")
  expect_no_warning(x <- opal_read(file))
  expect_identical(x$model$signature, earlier)
  # rebuild = TRUE compares the stored objective with the model's.
  expect_no_warning(opal_read(file, rebuild = TRUE))
})

test_that("any other checksum still warns", {
  current <- opal:::.opal_model_metadata()$signature
  matches <- opal:::.opal_signature_matches
  expect_true(matches(current, current))
  expect_false(matches("other", current))
  expect_false(matches(NULL, current))
  # The earlier checksum is not accepted by another opal_model().
  expect_false(matches(opal:::.opal_equivalent_signatures$earlier, "other"))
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
