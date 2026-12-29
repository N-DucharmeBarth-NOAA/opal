# opal_tune_sigma_r() (#377) where it has no answer: an error with its reason and the
# refits, never a value. See helper-tune-sigma-r.R.

test_that("a sigma_r that collapses is an error, and no value is returned", {
  # Almost no variation of recruitment and a poor index.
  fit <- tune_fit(tune_data(sd = 0.1, cv = 0.4))
  for (method in c("update", "ss3")) {
    e <- tune_error(fit, method)
    expect_s3_class(e, "opal_tune_sigma_r_collapsed")
    expect_match(conditionMessage(e), "lower limit of 0.05")
    expect_match(conditionMessage(e), "random effects")
    expect_equal(tail(e$path$sigma_r, 2), c(0.05, 0.05))
    expect_lt(tail(e$path$implied, 1), 0.05)
    expect_identical(e$method, method)
  }
})

test_that("a search that has not settled, or runs to a limit, is an error", {
  fit <- tune_base()
  e <- tune_error(fit, max_refits = 2)
  expect_s3_class(e, "opal_tune_sigma_r_not_settled")
  expect_match(conditionMessage(e), "after 2 refits")
  expect_identical(nrow(e$path), 2L)
  # The last refit comes with the error, marked as no estimate.
  last <- e$last_fit
  validate_opal_obj(last)
  expect_equal(exp(last$fit$parameters$log_sigma_r[1]), e$path$sigma_r[2])
  expect_identical(tuning(last)$sigma_r, NA_real_)
  expect_identical(tuning(last)$outcome, "not_settled")
  expect_match(tuning(last)$note, "without an estimate")
  e <- tune_error(fit, limits = c(0.05, 0.3))
  expect_s3_class(e, "opal_tune_sigma_r_upper_limit")
  expect_match(conditionMessage(e), "upper limit of 0.3")
  e <- tune_error(fit, limits = c(0.55, 3))
  expect_s3_class(e, "opal_tune_sigma_r_collapsed")
})

test_that("a refit without valid standard errors is an error that says so", {
  e <- tune_error(tune_base(), newton_steps = 0L, n_passes = 1L,
                  control = list(iter.max = 1L, eval.max = 2L))
  expect_s3_class(e, "opal_tune_sigma_r_failed")
  expect_match(conditionMessage(e), "refit 1, with `sigma_r` = 0.6: .*not converged")
  expect_null(e$last_fit)
})

test_that("fits that the formula does not apply to are refused under this name", {
  random <- small_opal_object(TRUE)
  expect_error(tune_quiet(opal_tune_sigma_r(tune_quiet(opal_fit(random, check = FALSE)))),
               "^opal_tune_sigma_r", class = "opal_bias_adjust_random")
  inputs <- tune_data()
  inputs$map$rdev_y <- factor(rep(1:15, each = 2))
  expect_error(tune_quiet(opal_tune_sigma_r(tune_fit(inputs))), class = "opal_bias_adjust_shared")
  expect_error(opal_tune_sigma_r(1), class = "opal_bias_adjust_argument")
})
