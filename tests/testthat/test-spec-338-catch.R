# Tests of #338 A1, A4, A5 and A6: the wording for non-finite catch, the warning
# on the paths that build the model, the error of cells of kind
# negative-changes-fleet, and the bundled models.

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

test_that("A4: a stored -Inf object still builds, fits, samples and rebuilds, with one warning each", {
  # As with 0.2.3, which said nothing: the model treats the fleet as uncaught.
  s <- stored_inf()
  calls <- list(
    build = quote(opal_build(s$unbuilt)), built = quote(opal_build(s$built)),
    fitted = quote(opal_build(s$fitted)), fit = quote(opal_fit(s$unbuilt, check = FALSE)),
    refit = quote(opal_fit(s$fitted, check = FALSE)),
    jitter = quote(opal_jitter(s$fitted, 1)),
    multistart = quote(opal_multistart(s$fitted, start = list(a = 15, b = 15.1), check = FALSE)),
    mcmc = quote(opal_mcmc(s$fitted, sampler = mock_opal_sampler, check = FALSE, chains = 2L)),
    profile = quote(opal_profile(s$fitted, "log_B0", c(15, 16))),
    project = quote(opal:::.opal_projection_input(s$fitted)),
    grid = quote(opal_grid(s$fitted, list(a = list(), b = list()))))
  value <- NULL
  for (name in names(calls)) {
    found <- spec338_catch_warnings(value <- eval(calls[[name]]))
    expect_identical(length(found), 1L, info = name)
    expect_false(is.null(value), info = name)
  }
  # The message names the cell and the remedy.
  expect_match(found, "fleet 1, year 2, season 1, step 2: -Inf", fixed = TRUE)
  expect_match(found, "finite catch, or 0 for no catch", fixed = TRUE)
  expect_match(found, "opal_update(x, data = )", fixed = TRUE)
  # Valid catch: nothing is said.
  expect_length(spec338_catch_warnings(opal_fit(s$valid, check = FALSE)), 0L)
})

test_that("A4: the values of a stored -Inf object are those of the engine", {
  x <- stored_inf()$unbuilt
  built <- suppressWarnings(opal_build(x))
  direct <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, x$data), x$parameters,
                                             map = x$map, silent = TRUE))
  expect_equal(built$build$objective, as.numeric(direct$fn(direct$par)), tolerance = 1e-12)
})

test_that("A4: opal_read() reads without a warning, and warns with rebuild = TRUE", {
  s <- stored_inf()
  for (name in c("unbuilt", "built", "fitted")) {
    file <- withr::local_tempfile(fileext = ".rds")
    spec338_write(s[[name]], file)
    expect_no_warning(expect_s3_class(opal_read(file), "opal_obj"))
    expect_length(spec338_catch_warnings(x <- opal_read(file, rebuild = TRUE)), 1L)
    expect_s3_class(x, "opal_obj")
  }
  # Negative and zero catch rebuild in silence.
  for (value in c(-1, 0)) {
    file <- withr::local_tempfile(fileext = ".rds")
    spec338_write(spec338_stored(opal_build(small_opal_object()), value), file)
    expect_length(spec338_catch_warnings(opal_read(file, rebuild = TRUE)), 0L)
  }
})

test_that("A4: inspecting a stored -Inf object does not raise the build's warning", {
  fitted <- stored_inf()$fitted
  expect_length(spec338_catch_warnings({
    summary(fitted)
    opal_report(fitted)
    opal_rtmb(fitted)
    expect_s3_class(plot_catch(fitted), "ggplot")
    expect_false(opal_diagnose(fitted)$checks[["catch_observations_valid"]])
    expect_s3_class(opal_update(fitted, control = list(eval.max = 50L)), "opal_obj")
  }), 0L)
  checked <- spec338_conditions(opal_check(fitted))
  expect_null(checked$error)
  expect_match(checked$warnings, "-Inf makes the total catch", fixed = TRUE, all = FALSE)
  # Supplying the invalid data is still refused, without the stored-object remedy.
  err <- expect_error(opal_update(fitted, data = fitted$data), class = "opal_data_catch_invalid")
  expect_false(grepl("opal_update(x, data", conditionMessage(err), fixed = TRUE))
})

test_that("a legacy fit with -Inf catch is refused with the way to fit it again", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  cell <- matrix(c(3L, 1L, 1L), 1L)
  good <- data$catch_obs_ysf[cell]
  expect_gt(good, 0)
  data$catch_obs_ysf[cell] <- -Inf
  obj <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, data), inputs$parameters,
                                          map = inputs$map, silent = TRUE))
  opt <- list(par = obj$par, objective = obj$fn(obj$par), convergence = 0L, message = "")
  free <- function(value) stats::setNames(rep(value, length(obj$par)), names(obj$par))
  fit <- opal_fit(data = data, obj = obj, opt = opt,
                  bounds = list(lower = free(-Inf), upper = free(Inf)))
  file <- withr::local_tempfile(fileext = ".rds")
  save_opal_fit(fit, file)
  for (call in list(quote(opal_read(file)), quote(opal_save(fit, tempfile(fileext = ".rds"))),
                    quote(opal_from_fit(fit)))) {
    message <- conditionMessage(expect_error(eval(call), class = "opal_data_catch_invalid"))
    expect_match(message, "estimates belong to the invalid catch", fixed = TRUE)
    expect_match(message, "use your own starting parameters", fixed = TRUE)
    expect_identical(grepl("where `x` is `readRDS(file)`", message, fixed = TRUE),
                     identical(call, quote(opal_read(file))))
  }
  # The printed code runs on the fit with the cell corrected.
  code <- sub("^.*e\\.g\\. `(.*)`, and fit it again.*$", "\\1", message)
  expect_false(identical(code, message))
  env <- new.env()
  env$x <- fit
  env$x$data$catch_obs_ysf[cell] <- good * 0.5
  eval(parse(text = code), envir = env)
  expect_s3_class(env$obj, "opal_obj")
  expect_true(is.finite(opal_build(env$obj)$build$objective))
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

# A6 -------------------------------------------------------------------------------

test_that("A6: bundled data without invalid catch give no warning; the -1 cells are kept", {
  for (name in c("opaka_data", "io_yft_data")) {
    issues <- opal:::.opal_catch_observation_issues(get(name)$catch_obs_ysf)
    expect_equal(nrow(issues), 0L, info = name)
    expect_length(opal:::.opal_catch_observation_warning(issues), 0L)
  }
  for (name in c("wcpo_bet_data", "opal_baseline_data")) {
    issues <- opal:::.opal_catch_observation_issues(get(name)$catch_obs_ysf)
    expect_identical(issues$kind, "negative")
    expect_identical(issues$fleet, 12L)
    expect_equal(issues$value, -1)
    expect_no_condition(opal:::.opal_warn_catch_observations(get(name)))
  }
})

test_that("A6: opaka diagnoses clean; the diagnosis of a clean object has no warnings", {
  inputs <- opaka_quickstart_inputs()
  d <- opal_diagnose(opal_obj(inputs$data, inputs$parameters, inputs$map))
  expect_true(d$passes)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(nrow(d$invalid_catch), 0L)
  expect_identical(d$warnings, character(0))
})

test_that("A6: the bundled objects do not raise the build's warning", {
  for (x in spec338_bundled_objects()) {
    expect_no_condition(opal:::.opal_warn_catch_observations(x$data))
  }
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
  b <- suppressWarnings(opal_report(opal_build(minus)), classes = "opal_data_catch_invalid")
  # The other cells remove the same catch from the same stock.
  expect_gt(b$catch_pred_ysf[1L, 1L, 1L], 0)
  expect_identical(b$catch_pred_ysf, a$catch_pred_ysf)
  expect_identical(b$number_ysa, a$number_ysa)
  # The compositions of fleet 1 are predicted otherwise, those of fleet 2 not.
  expect_false(isTRUE(all.equal(b$lf_pred[[1L]], a$lf_pred[[1L]])))
  expect_identical(b$lf_pred[[2L]], a$lf_pred[[2L]])
})
