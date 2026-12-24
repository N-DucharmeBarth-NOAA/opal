# Spec tests (#338 A1, A4, A5, A6): non-finite catch wording, validation on
# every path that evaluates the model, negative-changes-fleet error, bundled
# models. From the brief and the accepted design only.

issues_of <- function(values, fleet = 1L) {
  a <- array(100, dim = c(5, 1, 2))
  for (i in seq_along(values)) a[i, 1, fleet] <- values[[i]]
  opal:::.opal_catch_observation_issues(a)
}

test_that("A1: NA, NaN and +Inf warn 'cannot be evaluated', per value, as kind non-finite", {
  for (value in list(NA_real_, NaN, Inf)) {
    issues <- issues_of(list(value))
    expect_identical(issues$kind, "non-finite")
    w <- opal:::.opal_catch_observation_warning(issues)
    expect_length(w, 1L)
    expect_match(w, "The model cannot be evaluated with this value.", fixed = TRUE)
    expect_false(grepl("as if the fleet had no catch", w, fixed = TRUE))
    expect_match(w, "finite catch, or 0 for no catch", fixed = TRUE)
    expect_match(w, "fails `catch_observations_valid`", fixed = TRUE)
  }
  w <- opal:::.opal_catch_observation_warning(issues_of(list(NA_real_, NaN, Inf)))
  expect_length(w, 1L)
  expect_match(w, "cannot be evaluated with these values", fixed = TRUE)
  expect_match(w, "give the cells a finite catch, or 0 for no catch", fixed = TRUE)
})

test_that("A1: -Inf warns that the compositions are predicted as if the fleet had no catch", {
  issues <- issues_of(list(-Inf))
  expect_identical(issues$kind, "non-finite")
  w <- opal:::.opal_catch_observation_warning(issues)
  expect_length(w, 1L)
  expect_match(w, "-Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch",
               fixed = TRUE)
  expect_false(grepl("cannot be evaluated", w, fixed = TRUE))
  expect_match(w, "finite catch, or 0 for no catch", fixed = TRUE)
  expect_match(w, "fails `catch_observations_valid`", fixed = TRUE)
  # Several -Inf cells: the same sentence, plural cells.
  w <- opal:::.opal_catch_observation_warning(issues_of(list(-Inf, -Inf)))
  expect_length(w, 1L)
  expect_match(w, "-Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch",
               fixed = TRUE)
  expect_match(w, "give the cells a finite catch", fixed = TRUE)
})

test_that("A1: both groups give two warnings, in order; the error is one message", {
  issues <- issues_of(list(-Inf, NA_real_))
  expect_identical(issues$kind, c("non-finite", "non-finite"))
  w <- opal:::.opal_catch_observation_warning(issues)
  expect_length(w, 2L)
  expect_match(w[[1L]], "cannot be evaluated with this value", fixed = TRUE)
  expect_match(w[[2L]], "-Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch", fixed = TRUE)
  for (message in w) expect_match(message, "finite catch, or 0 for no catch", fixed = TRUE)
  a <- array(100, dim = c(5, 1, 2))
  a[1, 1, 1] <- -Inf
  a[2, 1, 1] <- NaN
  err <- tryCatch(opal:::.opal_validate_catch_observations(list(catch_obs_ysf = a)),
                  error = identity)
  expect_s3_class(err, "opal_data_catch_invalid")
  message <- conditionMessage(err)
  first <- regexpr("cannot be evaluated with this value", message, fixed = TRUE)
  second <- regexpr("-Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch",
                    message, fixed = TRUE)
  expect_gt(first, 0)
  expect_gt(second, first)
  expect_match(message, "finite catch, or 0 for no catch", fixed = TRUE)
  # One message, not two.
  expect_length(message, 1L)
})

test_that("A1: the error carries the per-value wording for each value", {
  data <- list(catch_obs_ysf = array(100, dim = c(5, 1, 2)))
  for (value in list(NA_real_, NaN, Inf, -Inf)) {
    data$catch_obs_ysf[2, 1, 2] <- value
    err <- tryCatch(opal:::.opal_validate_catch_observations(data), error = identity)
    expect_s3_class(err, "opal_data_catch_invalid")
    expect_match(conditionMessage(err), "fleet 2, year 2, season 1, step 2: ", fixed = TRUE)
    if (identical(value, -Inf)) {
      expect_match(conditionMessage(err), "as if the fleet had no catch", fixed = TRUE)
      expect_false(grepl("cannot be evaluated", conditionMessage(err), fixed = TRUE))
    } else {
      expect_match(conditionMessage(err), "cannot be evaluated with", fixed = TRUE)
      expect_false(grepl("as if the fleet had no catch", conditionMessage(err), fixed = TRUE))
    }
  }
  # Valid input next to the rule: negative and zero catch are not rejected.
  for (value in c(-1, 0)) {
    data$catch_obs_ysf[2, 1, 2] <- value
    expect_no_error(opal:::.opal_validate_catch_observations(data))
  }
})

test_that("A1: the warning is emitted by opal_check whatever it decides, and still fails the check", {
  fit <- spec338_stored(suppressWarnings(suppressMessages(opal_fit(small_opal_object(), check = FALSE))), -Inf)
  res <- spec338_conditions(opal_check(fit))
  expect_match(res$warnings, "-Inf makes the total catch of the fleet -Inf, so the model predicts its compositions as if the fleet had no catch",
               fixed = TRUE, all = FALSE)
  expect_false(any(grepl("cannot be evaluated", res$warnings, fixed = TRUE)))
  d <- opal_diagnose(fit)
  expect_false(d$checks[["catch_observations_valid"]])
  expect_false(d$passes)
  expect_identical(d$invalid_catch$kind, "non-finite")
  expect_equal(d$invalid_catch$value, -Inf)
  expect_named(d$invalid_catch, c("fleet", "year", "season", "step", "value", "kind"))
})

# A4 ---------------------------------------------------------------------------

stored_inf <- function(random = FALSE) {
  x <- small_opal_object(random)
  suppressMessages(suppressWarnings(
    list(valid = x, unbuilt = spec338_stored(x),
         built = spec338_stored(opal_build(x)),
         fitted = spec338_stored(opal_fit(x, check = FALSE)))))
}

test_that("A4: a stored -Inf object fails to build, fit, profile and rebuild with the classed error", {
  s <- stored_inf()
  expect_error(opal_build(s$unbuilt), class = "opal_data_catch_invalid")
  # Ruling 1: also an object stored as built or fitted.
  expect_error(opal_build(s$built), class = "opal_data_catch_invalid")
  expect_error(opal_build(s$fitted), class = "opal_data_catch_invalid")
  expect_error(opal_fit(s$unbuilt), class = "opal_data_catch_invalid")
  expect_error(opal_fit(s$built), class = "opal_data_catch_invalid")
  expect_error(opal_fit(s$fitted), class = "opal_data_catch_invalid")
  # The message names the cell and the remedy.
  err <- tryCatch(opal_build(s$unbuilt), error = identity)
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "fleet 1, year 2, season 1, step 2: -Inf", fixed = TRUE)
  expect_match(conditionMessage(err), "finite catch, or 0 for no catch", fixed = TRUE)
})

test_that("A4: opal_profile() fails up front with the classed error, not one row per value", {
  s <- stored_inf()
  expect_error(opal_profile(s$fitted, "log_B0", c(15, 16)), class = "opal_data_catch_invalid")
  # A valid object profiles (the rule rejects only invalid catch).
  fit <- opal_fit(s$valid, check = FALSE)
  profile <- opal_profile(fit, "log_B0", 15)
  expect_s3_class(profile, "opal_obj")
})

test_that("A4: opal_read(): reads without rebuild, rejects with rebuild = TRUE", {
  s <- stored_inf()
  for (name in c("unbuilt", "built", "fitted")) {
    file <- tempfile(fileext = ".rds")
    spec338_write(s[[name]], file)
    expect_s3_class(opal_read(file), "opal_obj")
    expect_s3_class(opal_read(file, rebuild = FALSE), "opal_obj")
    expect_error(opal_read(file, rebuild = TRUE), class = "opal_data_catch_invalid",
                 info = name)
    unlink(file)
  }
  # Valid input next to the rule: negative and zero catch rebuild.
  for (value in c(-1, 0)) {
    file <- tempfile(fileext = ".rds")
    spec338_write(spec338_stored(opal_build(small_opal_object()), value), file)
    expect_s3_class(opal_read(file, rebuild = TRUE), "opal_obj")
    unlink(file)
  }
})

test_that("A4: a stored -Inf object still diagnoses, checks, reports and updates priors, lambdas, control", {
  s <- stored_inf()
  fitted <- s$fitted
  d <- opal_diagnose(fitted)
  expect_false(d$checks[["catch_observations_valid"]])
  expect_no_error(summary(fitted))
  expect_no_error(opal_report(fitted))
  expect_no_error(opal_rtmb(fitted))
  checked <- spec338_conditions(opal_check(fitted))
  expect_null(checked$error)
  expect_match(checked$warnings, "-Inf makes the total catch", fixed = TRUE, all = FALSE)
  expect_s3_class(opal_update(fitted, control = list(eval.max = 50L)), "opal_obj")
  lambdas <- get_lambdas(fitted$data)
  lambdas$penalty <- 2
  expect_s3_class(opal_update(fitted, lambdas = lambdas), "opal_obj")
  # Supplying the invalid data is still refused by opal_update().
  expect_error(opal_update(fitted, data = fitted$data), class = "opal_data_catch_invalid")
})

test_that("A4: the same on an object with random effects, after opal_update(), with supplied map/bounds", {
  r <- stored_inf(random = TRUE)
  expect_error(opal_build(r$unbuilt), class = "opal_data_catch_invalid")
  expect_error(opal_fit(r$fitted), class = "opal_data_catch_invalid")
  expect_error(opal_profile(r$fitted, "log_B0", 15), class = "opal_data_catch_invalid")
  # Supplied map, bounds and parameters travel with the stored object.
  x <- small_opal_object()
  expect_true(!is.null(x$map) && !is.null(x$bounds) && !is.null(x$parameters))
  updated <- opal_update(x, parameters = x$parameters, map = x$map, bounds = x$bounds)
  expect_error(opal_build(spec338_stored(updated)), class = "opal_data_catch_invalid")
  # Valid neighbour: the random-effect object builds and fits.
  expect_s3_class(opal_build(r$valid), "opal_obj")
})

test_that("A4: every bundled model's stored object fails to build with the classed error", {
  for (name in names(spec338_bundled_objects())) {
    x <- spec338_bundled_objects()[[name]]
    expect_error(opal_build(spec338_stored(x, -Inf, c(2L, 1L, 1L))),
                 class = "opal_data_catch_invalid", info = name)
    expect_error(opal_build(spec338_stored(x, NA_real_, c(2L, 1L, 1L))),
                 class = "opal_data_catch_invalid", info = name)
  }
})

# A5 -------------------------------------------------------------------------------

test_that("A5: a negative-changes-fleet cell is compared with 0 in max_relative_catch_error", {
  x <- small_opal_object()
  data <- x$data
  data$catch_obs_ysf[, , 1] <- 0
  data$catch_obs_ysf[1, 1, 1] <- 1e-4
  data$catch_obs_ysf[2, 1, 1] <- 0
  zero <- opal_update(x, data = data)
  object <- opal_rtmb(zero, fresh = TRUE)
  report <- object$report(object$env$last.par.best)
  flipped <- data
  flipped$catch_obs_ysf[2, 1, 1] <- -1
  expect_identical(opal:::.opal_catch_observation_issues(flipped$catch_obs_ysf)$kind,
                   "negative-changes-fleet")
  # The engine removes nothing in the cell: the error is 0, and the check
  # still fails (the model differs from the one with zeros).
  d <- opal:::.opal_diagnose_report(flipped, zero$parameters, report)
  expect_equal(d$metrics$max_relative_catch_error, 0)
  expect_false(d$checks[["catch_observations_valid"]])
  expect_false(d$passes)
  # A prediction other than 0 in the cell is an error against 0 (as for the
  # warning-only kind), so the error is no longer ignored.
  bad <- report
  bad$catch_pred_ysf[2, 1, 1] <- 1
  d <- opal:::.opal_diagnose_report(flipped, zero$parameters, bad)
  expect_equal(d$metrics$max_relative_catch_error, 1)
  expect_false(d$checks[["catch_reconstruction"]])
})

test_that("A5: with the right prediction nothing else changes (valid input next to the rule)", {
  x <- small_opal_object()
  object <- opal_rtmb(x, fresh = TRUE)
  report <- object$report(object$env$last.par.best)
  d <- opal:::.opal_diagnose_report(x$data, x$parameters, report)
  expect_true(d$passes)
  expect_equal(d$metrics$max_relative_catch_error, 0)
})

test_that("A5: ?opal_diagnose says how the negative-changes-fleet cells are compared", {
  text <- spec338_read("man", "opal_diagnose.Rd")
  text <- gsub("\\s+", " ", text)
  expect_match(text, "negative-changes-fleet", fixed = TRUE)
  expect_false(grepl("the negative cells of kind `negative` with 0", text, fixed = TRUE))
})

# A6 -------------------------------------------------------------------------------

test_that("A6: bundled data: no invalid catch except the -1 of wcpo_bet (fleet 12)", {
  for (name in c("opaka_data", "io_yft_data", "opal_baseline_data")) {
    issues <- opal:::.opal_catch_observation_issues(get(name)$catch_obs_ysf)
    expect_equal(nrow(issues), 0L, info = name)
    expect_length(opal:::.opal_catch_observation_warning(issues), 0L)
  }
  issues <- opal:::.opal_catch_observation_issues(wcpo_bet_data$catch_obs_ysf)
  expect_identical(issues$kind, "negative")
  expect_identical(issues$fleet, 12L)
  expect_equal(issues$value, -1)
})

test_that("A6: opaka diagnoses clean; the diagnosis of a clean object has no warnings", {
  inputs <- opaka_quickstart_inputs()
  d <- opal_diagnose(opal_obj(inputs$data, inputs$parameters, inputs$map))
  expect_true(d$passes)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(nrow(d$invalid_catch), 0L)
  expect_identical(d$warnings, character(0))
})

test_that("A6: io_yft and opal_baseline objects accept their clean data (opal_obj and the build guard)", {
  objects <- spec338_bundled_objects()
  for (name in c("io_yft", "opal_baseline")) {
    expect_no_error(opal:::.opal_validate_catch_observations(objects[[name]]$data))
  }
  # The negative -1 of wcpo_bet is not rejected by the build guard.
  expect_no_error(opal:::.opal_validate_catch_observations(objects$wcpo_bet$data))
})

test_that("A1: -Inf does to the model what its message says", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  data$catch_obs_ysf[2L, 1L, 1L] <- 0
  zero <- opal_obj(data, inputs$parameters, inputs$map)
  minus <- zero
  minus$data$catch_obs_ysf[2L, 1L, 1L] <- -Inf
  minus <- .opal_obj_seal(minus)
  a <- opal_report(opal_build(zero))
  # opal_build() refuses it; opal_report() shows a stored object.
  expect_error(opal_build(minus), class = "opal_data_catch_invalid")
  b <- opal_report(minus)
  # The other cells remove the same catch from the same stock.
  expect_gt(b$catch_pred_ysf[1L, 1L, 1L], 0)
  expect_identical(b$catch_pred_ysf, a$catch_pred_ysf)
  expect_identical(b$number_ysa, a$number_ysa)
  # The compositions of fleet 1 are predicted otherwise, those of fleet 2 not.
  expect_false(isTRUE(all.equal(b$lf_pred[[1L]], a$lf_pred[[1L]])))
  expect_identical(b$lf_pred[[2L]], a$lf_pred[[2L]])
})
