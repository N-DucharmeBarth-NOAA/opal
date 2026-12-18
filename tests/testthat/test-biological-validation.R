test_that("converged but constrained initial equilibrium fails biological acceptance", {
  d <- make_opal_fit_data()
  d$catch_obs_ysf[] <- 0
  d$sel_fa_external <- matrix(1, d$n_fishery, d$n_age)
  p <- make_opal_fit_parameters(d)
  p$log_init_F_f <- rep(log(0.4), d$n_fishery)
  m <- make_opal_fit_map(p)
  m$log_B0 <- factor(NA)
  m$log_init_F_f <- factor(rep(NA, d$n_fishery))
  m$log_cpue_q <- NULL
  x <- opal_fit(opal_obj(d, p, m), check = FALSE)
  expect_warning(checked <- opal_check(x), "check failed")
  expect_lt(checked$validation$fit$metrics$max_gradient, 1e-3)
  expect_false(checked$validation$fit$passes)
  expect_false(checked$validation$fit$metrics$biology$checks[["initial_equilibrium"]])
  expect_gt(opal_report(x)$lp_init_penalty, 1)
})

test_that("biological validation checks catch, harvest, mortality, and steepness", {
  x <- opal_fit(small_opal_object())
  expect_true(opal_diagnose(x)$passes)
  r <- opal_report(x)
  diagnose <- function(r, p = x$fit$parameters) opal:::.opal_diagnose_report(x$data, p, r)
  bad <- r; bad$catch_pred_ysf[1] <- 0
  expect_false(diagnose(bad)$checks[["catch_reconstruction"]])
  bad <- r; bad$hrate_ysa[1] <- 1.01
  expect_false(diagnose(bad)$checks[["harvest"]])
  bad <- r; bad$M_a[1] <- -0.1
  expect_false(diagnose(bad)$checks[["mortality"]])
  p <- x$fit$parameters; p$log_h <- 0.7
  expect_false(diagnose(r, p)$checks[["steepness"]])
  expect_true(opal:::.opal_validation_current(x, "fit"))
  stale <- x; stale$validation$fit$version <- "old"
  expect_identical(summary(stale)$checks$fit, "stale")
  stale <- x; stale$validation$fit$settings$catch_tolerance <- 1
  expect_identical(summary(stale)$checks$fit, "stale")
})

test_that("posterior checks inspect every retained joint draw and report identities", {
  x <- opal_fit(small_opal_object())
  m <- mock_opal_sampler(opal_rtmb(x), num_samples = 120)
  m$samples[12, 2, 1] <- 100
  y <- opal_attach_mcmc(x, m, check = FALSE)
  expect_warning(y <- opal_check(y, "mcmc", min_ess = 1), "check failed")
  biology <- y$validation$mcmc$metrics$biology
  expect_equal(biology$checked, 240L)
  expect_true(any(biology$failures$iteration == 12 & biology$failures$chain == 2))
  expect_match(biology$failures$reason[biology$failures$iteration == 12], "bounds")
  expect_false(y$validation$mcmc$passes)
  random <- opal_fit(small_opal_object(TRUE), check = FALSE)
  random <- opal_attach_mcmc(random, mock_opal_sampler(opal_rtmb(random)), check = FALSE)
  expect_error(opal:::.opal_posterior_context(random), "complete joint")
})

# Observed catch with invalid cells (#322).
catch_edit_object <- function(value, cell = c(2L, 1L, 1L)) {
  data <- make_opal_fit_data()
  data$catch_obs_ysf[matrix(cell, 1L)] <- value
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  opal_obj(data, parameters, make_opal_fit_map(parameters),
           bounds = list(lower = c(log_B0 = 13), upper = c(log_B0 = 22)))
}

diagnose_catch_edit <- function(value, cell = c(2L, 1L, 1L)) {
  x <- catch_edit_object(0, cell)
  p <- x$parameters
  obj <- opal_rtmb(x, fresh = TRUE)
  report <- obj$report(obj$env$last.par.best)
  x$data$catch_obs_ysf[matrix(cell, 1L)] <- value
  opal:::.opal_diagnose_report(x$data, p, report)
}

test_that("a negative observed catch warns by cell and does not fail the check", {
  for (value in c(-1, -3)) {
    d <- diagnose_catch_edit(value)
    expect_true(d$passes)
    expect_true(d$checks[["catch_observations_valid"]])
    expect_true(d$checks[["catch_reconstruction"]])
    expect_equal(d$metrics$max_relative_catch_error, 0)
    expect_equal(d$invalid_catch$fleet, 1L)
    expect_equal(d$invalid_catch$step, 2L)
    expect_equal(d$invalid_catch$value, value)
    expect_match(d$warnings, "fleet 1, year 2, season 1, step 2: ", fixed = TRUE)
    expect_match(d$warnings, "would not change the model's treatment")
    expect_equal(d$invalid_catch$kind, "negative")
    expect_identical(rownames(d$invalid_catch), "1")
    expect_equal(grepl("MFCL", d$warnings), value == -1)
  }
  # The engine treats the negative cell as zero: same objective as a 0.
  expect_equal(opal_rtmb(catch_edit_object(-1), fresh = TRUE)$fn(),
               opal_rtmb(catch_edit_object(0), fresh = TRUE)$fn())
})

test_that("a negative catch that changes its fleet's catch status fails the check", {
  x <- catch_edit_object(0)
  obj <- opal_rtmb(x, fresh = TRUE)
  report <- obj$report(obj$env$last.par.best)
  data <- x$data
  # Fleet 1 keeps a positive total of 1e-4 over its other cells; the -1 takes
  # its sum to <= 0, so the model treats the fleet as having no catch.
  data$catch_obs_ysf[, , 1] <- 0
  data$catch_obs_ysf[1, 1, 1] <- 1e-4
  data$catch_obs_ysf[2, 1, 1] <- -1
  d <- opal:::.opal_diagnose_report(data, x$parameters, report)
  expect_false(d$passes)
  expect_false(d$checks[["catch_observations_valid"]])
  expect_equal(d$invalid_catch$kind, "negative-changes-fleet")
  expect_match(d$warnings, "fails `catch_observations_valid`", fixed = TRUE)
  expect_match(d$warnings, "differently from the model with this cell at 0")
  # The reason is real: the engine's fleet test sees different totals.
  zeroed <- data$catch_obs_ysf
  zeroed[zeroed < 0] <- 0
  expect_true(sum(zeroed[, , 1]) > 0 && sum(data$catch_obs_ysf[, , 1]) <= 0)
  # With a total that stays positive the same -1 only warns.
  data$catch_obs_ysf[1, 1, 1] <- 5
  d <- opal:::.opal_diagnose_report(data, x$parameters, report)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(d$invalid_catch$kind, "negative")
  # Fleet 2 with a negative that flips nothing does not borrow fleet 1's status.
  data$catch_obs_ysf[1, 1, 1] <- 1e-4
  data$catch_obs_ysf[2, 1, 2] <- -1
  expect_equal(opal:::.opal_catch_observation_issues(data$catch_obs_ysf)$kind,
               c("negative-changes-fleet", "negative"))
})

test_that("the reviewer's case: a flipped fleet changes the objective on opaka data", {
  x <- opaka_quickstart_inputs()
  data <- x$data
  f <- 1L
  data$catch_obs_ysf[, , f] <- data$catch_obs_ysf[, , f] *
    1e-4 / sum(data$catch_obs_ysf[, , f])
  at <- which(data$catch_obs_ysf[, , f, drop = FALSE] > 0)[1L]
  zero <- minus <- data
  zero$catch_obs_ysf[, , f][at] <- 0
  minus$catch_obs_ysf[, , f][at] <- -1
  expect_true(sum(minus$catch_obs_ysf[, , f]) <= 0)
  issues <- opal:::.opal_catch_observation_issues(minus$catch_obs_ysf)
  expect_equal(issues$kind, "negative-changes-fleet")
  objective <- function(d) {
    inputs <- x
    inputs$data <- d
    opal_rtmb(do.call(opal_obj, list(d, inputs$parameters, inputs$map)), fresh = TRUE)$fn()
  }
  expect_false(isTRUE(all.equal(objective(zero), objective(minus))))
})

test_that("NA, NaN and Inf observed catch fail the validity check by cell", {
  for (value in c(NA, NaN, Inf, -Inf)) {
    d <- diagnose_catch_edit(value, c(2L, 1L, 2L))
    expect_false(d$passes)
    expect_false(d$checks[["catch_observations_valid"]])
    expect_equal(d$invalid_catch$fleet, 2L)
    expect_equal(d$invalid_catch$step, 2L)
    expect_equal(d$invalid_catch$kind, "non-finite")
    expect_match(d$warnings, "fails `catch_observations_valid`", fixed = TRUE)
    # Valid cells still give a finite error.
    expect_true(is.finite(d$metrics$max_relative_catch_error))
  }
})

test_that("opal_obj() and opal_update() reject non-finite observed catch with a classed error", {
  for (value in c(NA, NaN, Inf, -Inf)) {
    expect_error(catch_edit_object(value, c(2L, 1L, 2L)), class = "opal_data_catch_invalid")
  }
  expect_error(catch_edit_object(NA, c(2L, 1L, 2L)),
               "fleet 2, year 2, season 1, step 2: NA")
  x <- catch_edit_object(0)
  data <- x$data
  data$catch_obs_ysf[1:2, 1, 1] <- c(Inf, NA)
  err <- tryCatch(opal_update(x, data = data), error = identity)
  expect_s3_class(err, "opal_data_catch_invalid")
  expect_match(conditionMessage(err), "fleet 1, year 1, season 1, step 1: Inf")
  expect_match(conditionMessage(err), "fleet 1, year 2, season 1, step 2: NA")
  # A negative value is not rejected.
  expect_s3_class(opal_update(x, data = replace(data, "catch_obs_ysf",
    list(replace(x$data$catch_obs_ysf, 1L, -1)))), "opal_obj")
})

test_that("valid observed catch is unchanged and an all-NA array stays Inf", {
  d <- diagnose_catch_edit(0)
  expect_true(d$passes)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(nrow(d$invalid_catch), 0L)
  expect_length(d$warnings, 0L)
  x <- small_opal_object()
  r <- opal_report(opal_fit(x, check = FALSE))
  data <- x$data
  data$catch_obs_ysf[] <- NA_real_
  all_bad <- opal:::.opal_diagnose_report(data, x$parameters, r)
  expect_identical(all_bad$metrics$max_relative_catch_error, Inf)
  expect_false(all_bad$checks[["catch_reconstruction"]])
})

test_that("opal_check warns about negative catch and draw checks ignore it", {
  x <- opal_fit(catch_edit_object(-1), check = FALSE)
  expect_warning(checked <- opal_check(x), "Observed catch is negative.*fleet 1, year 2, season 1, step 2")
  expect_true(checked$validation$fit$passes)
  expect_match(checked$validation$fit$metrics$biology$warnings, "set it to 0")
  m <- mock_opal_sampler(opal_rtmb(x), num_samples = 20)
  y <- opal_attach_mcmc(x, m, check = FALSE)
  expect_warning(y <- opal_check(y, "mcmc", min_ess = 1), "Observed catch is negative")
  biology <- y$validation$mcmc$metrics$biology
  expect_equal(nrow(biology$failures), 0L)
  expect_match(biology$warnings, "fleet 1, year 2, season 1, step 2")
})

# Bundled models (#322): the bundled wcpo_bet data keep MFCL's missing-catch
# code (-1) at fleet 12, step 265. It is a warning, not a failure. The
# diagnosis is of the configured object at its stored parameters (no fit;
# log_B0 = 15 as in dev/vignettes/bet.qmd, because the likelihoods are not
# finite from the bundled start of 12). The bundled data list needs its length
# compositions attached to be a runnable model.
wcpo_bet_runnable_object <- function() {
  w <- get_data("wcpo_bet", include_parameters = TRUE)
  lf_wide <- wcpo_bet_lf |>
    tidyr::pivot_wider(id_cols = c(fishery, year, month, ts), names_from = bin,
                       values_from = value, values_fill = 0) |>
    dplyr::arrange(fishery, ts)
  data <- suppressMessages(prep_lf_data(w$data, lf_wide, lf_keep_fisheries = c(8, 9)))
  p <- w$parameters
  p$log_B0 <- 15
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(data, list(first_year = 1952, dt = 0.25), p, get_map(p))))
  suppressMessages(suppressWarnings(opal_obj(opal_setup(cfg))))
}

test_that("wcpo_bet's missing-catch -1 is a warning naming fleet 12 (observed catch only)", {
  skip_if_not_installed("tidyr")
  x <- wcpo_bet_runnable_object()
  issues <- opal:::.opal_catch_observation_issues(x$data$catch_obs_ysf)
  expect_identical(issues$fleet, 12L)
  expect_identical(issues$step, 265L)
  expect_identical(issues$kind, "negative")
  expect_match(opal:::.opal_catch_observation_warning(issues), "fleet 12", fixed = TRUE)
})

# Slow (about 40 s: two evaluations of the wcpo_bet model and a diagnosis of
# both bundled models), so skipped on CRAN like the package's other heavy tests.
test_that("wcpo_bet's -1 passes the biology check with a warning; opal_baseline has none", {
  skip_on_cran()
  skip_if_not_installed("tidyr")
  d <- opal_diagnose(wcpo_bet_runnable_object())
  expect_true(d$passes)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_true(d$checks[["catch_reconstruction"]])
  expect_identical(d$invalid_catch$fleet, 12L)
  expect_length(d$warnings, 1L)
  expect_match(d$warnings, "fleet 12", fixed = TRUE)

  # opal_baseline has 0 at fleet 12, step 265 (#324): no invalid catch, no warning.
  b <- opal_diagnose(baseline_obj())
  expect_equal(nrow(b$invalid_catch), 0L)
  expect_length(b$warnings, 0L)
  expect_true(b$checks[["catch_observations_valid"]])
  expect_true(b$checks[["catch_reconstruction"]])
  expect_true(b$passes)
})

test_that("all-negative catch behaves as all zeros: finite error, reconstruction passes (Gemini S3)", {
  x <- small_opal_object()
  zero_data <- x$data
  zero_data$catch_obs_ysf[] <- 0
  x <- opal_update(x, data = zero_data)
  zero <- opal_fit(x, check = FALSE)
  r <- opal_report(zero)
  data <- x$data
  data$catch_obs_ysf[] <- -1
  # The engine treats all -1 as all zeros: same objective.
  expect_equal(opal_rtmb(opal_update(x, data = data), fresh = TRUE)$fn(),
               opal_rtmb(x, fresh = TRUE)$fn())
  d <- opal:::.opal_diagnose_report(data, x$parameters, r)
  expect_equal(d$metrics$max_relative_catch_error, 0)
  expect_true(d$checks[["catch_reconstruction"]])
  expect_true(d$passes)
  # A positive prediction where the cell is negative fails the reconstruction.
  bad <- r
  bad$catch_pred_ysf[1] <- 1
  d <- opal:::.opal_diagnose_report(data, x$parameters, bad)
  expect_false(d$checks[["catch_reconstruction"]])
  expect_gt(d$metrics$max_relative_catch_error, 0)
})

test_that("a logical all-NA catch array is invalid (Gemini S1)", {
  x <- catch_edit_object(0)
  na_array <- array(NA, dim = dim(x$data$catch_obs_ysf))
  data <- x$data
  data$catch_obs_ysf <- na_array
  expect_error(opal_update(x, data = data), class = "opal_data_catch_invalid")
  expect_error(opal:::.opal_validate_catch_observations(data), "has \\d+ cell\\(s\\) that are NA")
  obj <- opal_rtmb(x, fresh = TRUE)
  d <- opal:::.opal_diagnose_report(data, x$parameters, obj$report(obj$env$last.par.best))
  expect_false(d$checks[["catch_observations_valid"]])
  expect_false(d$passes)
  expect_equal(nrow(d$invalid_catch), length(na_array))
  expect_identical(d$metrics$max_relative_catch_error, Inf)
  # A logical array of FALSE is a valid zero catch.
  data$catch_obs_ysf <- array(FALSE, dim = dim(na_array))
  expect_equal(nrow(opal:::.opal_catch_observation_issues(data$catch_obs_ysf)), 0L)
})

test_that("opal_check emits one warning per catch message (Gemini S2)", {
  x <- catch_edit_object(0)
  data <- x$data
  data$catch_obs_ysf[, , 1] <- 0
  data$catch_obs_ysf[1, 1, 1] <- 1e-4
  data$catch_obs_ysf[2, 1, 1] <- -1
  data$catch_obs_ysf[2, 1, 2] <- -1
  expect_equal(opal:::.opal_catch_observation_issues(data$catch_obs_ysf)$kind,
               c("negative-changes-fleet", "negative"))
  messages <- opal:::.opal_catch_observation_warning(
    opal:::.opal_catch_observation_issues(data$catch_obs_ysf))
  expect_length(messages, 2L)
  fitted <- opal_fit(opal_update(x, data = data), check = FALSE)
  seen <- character()
  withCallingHandlers(opal_check(fitted), warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  catch_seen <- grep("Observed catch is negative", seen, value = TRUE)
  expect_length(catch_seen, 2L)
  expect_false(any(grepl("set them to 0\\.Observed", seen)))
  expect_true(all(grepl("[.]$", catch_seen)))
})

test_that("catch messages use singular and plural wording and the data frame has character kinds (Gemini N2, N4)", {
  one <- array(0, c(2, 1, 2)); one[1, 1, 1] <- -1; one[2, 1, 1] <- 5
  w <- opal:::.opal_catch_observation_warning(opal:::.opal_catch_observation_issues(one))
  expect_match(w, "negative in 1 cell: ", fixed = TRUE)
  expect_match(w, "setting this cell to 0 would not change the model's treatment of its fleet; set it to 0.", fixed = TRUE)
  many <- array(5, c(3, 1, 2)); many[1:2, 1, 1] <- -1; many[1, 1, 2] <- -1
  w <- opal:::.opal_catch_observation_warning(opal:::.opal_catch_observation_issues(many))
  expect_match(w, "negative in 3 cells: ", fixed = TRUE)
  expect_match(w, "these cells to 0 would not change the model's treatment of their fleets; set them to 0.", fixed = TRUE)
  flip <- array(0, c(2, 1, 1)); flip[1, 1, 1] <- 1e-4; flip[2, 1, 1] <- -1
  w <- opal:::.opal_catch_observation_warning(opal:::.opal_catch_observation_issues(flip))
  expect_match(w, "The negative value makes the total catch of fleet 1 zero or less although its other cells are positive", fixed = TRUE)
  nf <- array(5, c(2, 1, 1)); nf[1] <- NA
  w <- opal:::.opal_catch_observation_warning(opal:::.opal_catch_observation_issues(nf))
  expect_match(w, "NA, NaN or +Inf in 1 cell: fleet 1, year 1, season 1, step 1: NA. The model cannot be evaluated with this value.", fixed = TRUE)
  expect_false(is.factor(opal:::.opal_catch_observation_issues(many)$kind))
  expect_type(opal:::.opal_catch_observation_issues(many)$kind, "character")
  expect_type(opal:::.opal_catch_observation_issues(array(1, c(1, 1, 1)))$kind, "character")
})
