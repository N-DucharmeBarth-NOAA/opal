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
    expect_match(d$warnings, "fleet 1, step 2 (year 2, season 1)", fixed = TRUE)
    expect_match(d$warnings, "fishes a negative catch as zero")
    expect_equal(grepl("MFCL", d$warnings), value == -1)
  }
  # The engine treats the negative cell as zero: same objective as a 0.
  expect_equal(opal_rtmb(catch_edit_object(-1), fresh = TRUE)$fn(),
               opal_rtmb(catch_edit_object(0), fresh = TRUE)$fn())
})

test_that("NA, NaN and Inf observed catch fail the validity check by cell", {
  for (value in c(NA, NaN, Inf)) {
    d <- diagnose_catch_edit(value, c(2L, 1L, 2L))
    expect_false(d$passes)
    expect_false(d$checks[["catch_observations_valid"]])
    expect_equal(d$invalid_catch$fleet, 2L)
    expect_equal(d$invalid_catch$step, 2L)
    expect_equal(d$invalid_catch$kind, "non-finite")
    expect_length(d$warnings, 0L)
    # Valid cells still give a finite error.
    expect_true(is.finite(d$metrics$max_relative_catch_error))
  }
  # The engine cannot evaluate them, which is why they fail rather than warn.
  expect_error(opal_rtmb(catch_edit_object(NA), fresh = TRUE)$fn(), "TRUE/FALSE")
  expect_error(opal_rtmb(catch_edit_object(Inf), fresh = TRUE)$fn(), "not finite")
})

test_that("valid observed catch is unchanged and an all-invalid array stays Inf", {
  d <- diagnose_catch_edit(0)
  expect_true(d$passes)
  expect_true(d$checks[["catch_observations_valid"]])
  expect_equal(nrow(d$invalid_catch), 0L)
  expect_length(d$warnings, 0L)
  x <- small_opal_object()
  r <- opal_report(opal_fit(x, check = FALSE))
  data <- x$data
  data$catch_obs_ysf[] <- -1
  all_bad <- opal:::.opal_diagnose_report(data, x$parameters, r)
  expect_identical(all_bad$metrics$max_relative_catch_error, Inf)
  expect_false(all_bad$checks[["catch_reconstruction"]])
})

test_that("opal_check warns about negative catch and draw checks ignore it", {
  x <- opal_fit(catch_edit_object(-1), check = FALSE)
  expect_warning(checked <- opal_check(x), "Observed catch is negative.*fleet 1, step 2")
  expect_true(checked$validation$fit$passes)
  expect_match(checked$validation$fit$metrics$biology$warnings, "set these cells to 0")
  m <- mock_opal_sampler(opal_rtmb(x), num_samples = 20)
  y <- opal_attach_mcmc(x, m, check = FALSE)
  expect_warning(y <- opal_check(y, "mcmc", min_ess = 1), "Observed catch is negative")
  biology <- y$validation$mcmc$metrics$biology
  expect_equal(nrow(biology$failures), 0L)
  expect_match(biology$warnings, "fleet 1, step 2")
})
