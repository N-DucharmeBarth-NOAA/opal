# The message about an estimated sigma_r (#377), and the result of opal_tune_sigma_r()
# in a configuration.

estimated_said <- function(expr) "opal_fit_sigma_r_estimated" %in% names(tune_messages(expr))

short_fit <- function(x, ...) {
  opal_fit(x, check = FALSE, n_passes = 1L, control = list(iter.max = 1L, eval.max = 2L), ...)
}

test_that("a penalised fit that estimates sigma_r says so, and only that one", {
  inputs <- tune_data()
  object <- function(map = list(), ...) {
    inputs$map[names(map)] <- map
    opal_obj(inputs$data, inputs$parameters, inputs$map, ...)
  }
  expect_false(estimated_said(short_fit(object())))
  inputs$map$log_sigma_r <- NULL
  said <- tune_messages(short_fit(object()))
  expect_match(said[["opal_fit_sigma_r_estimated"]], "random effects.*opal_tune_sigma_r\\(\\)")
  # opal_tune_sigma_r() is named only where it accepts the fit.
  advice <- function(x) tune_messages(short_fit(x))[["opal_fit_sigma_r_estimated"]]
  shared <- list(rdev_y = factor(rep(1:15, each = 2)))
  one <- list(rdev_y = factor(replace(rep(NA, 30), 12, 1)), init_rdev_a = factor(rep(NA, 5)))
  for (x in list(object(shared), object(random = "rdev_y"), object(one))) {
    expect_match(advice(x), "random effects, or fix `sigma_r`\\.\\s*$")
  }
  fixed <- list(rdev_y = factor(rep(NA, 30)), init_rdev_a = factor(rep(NA, 5)))
  # No deviation is estimated; all are random; only the initial ones are penalised.
  expect_false(estimated_said(short_fit(object(fixed))))
  expect_false(estimated_said(short_fit(object(random = c("rdev_y", "init_rdev_a")))))
  expect_true(estimated_said(short_fit(object(random = "rdev_y"))))
  expect_false(estimated_said(short_fit(object(fixed["init_rdev_a"], random = "rdev_y"))))
  # A penalty with weight 0 does not pull it down.
  inputs$data$lambdas <- list(rec = 0)
  expect_match(advice(object()), "or fix `sigma_r`\\.\\s*$")
  inputs$data$lambdas$init_rec <- 0
  expect_false(estimated_said(short_fit(object())))
})

test_that("the message comes once for many starts and for a profile", {
  inputs <- tune_data()
  inputs$map$log_sigma_r <- NULL
  x <- tune_quiet(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)))
  start <- opal_rtmb(x)$par
  short <- list(iter.max = 1L, eval.max = 2L)
  expect_identical(tune_count(opal_multistart(x, list(start, start, start), check = FALSE,
                                         n_passes = 1L, control = short)), 1L)
  fit <- tune_quiet(short_fit(x))
  expect_identical(tune_count(opal_profile(fit, "log_B0", c(16.9, 17, 17.1),
                                      fit_args = list(n_passes = 1L, control = short))), 1L)
})

test_that("the sequence of ?opal_tune_sigma_r carries the result into the configuration", {
  cfg <- parameter_values(setup_legacy_config("opakapaka"), "sigma_r", estimate = TRUE)
  fit <- tune_quiet(opal_fit(opal_obj(opal_setup(cfg)), newton_steps = 5L, check = FALSE))
  tuned <- tune_quiet(opal_tune_sigma_r(fit, start = 0.46, tolerance = 0.01, check = FALSE))
  tune_quiet({
    cfg <- init_from(cfg, tuned)
    cfg <- parameter_values(cfg, "sigma_r", estimate = FALSE)
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment", init = tuned$data$bias_adj_y)
    cfg <- parameter_values(cfg, "initial_bias_adjustment", init = tuned$data$init_bias_adj_a)
    rebuilt <- opal_obj(opal_setup(cfg))
  })
  object <- opal_rtmb(tune_quiet(opal_build(rebuilt)))
  expect_identical(names(object$par), names(tuned$fit$opt$par))
  expect_equal(object$fn(object$par), tuned$fit$opt$objective, tolerance = 1e-8)
  # The configured object's names and tables still describe the result.
  estimates <- tune_quiet(opal_estimates(tuned))
  expect_equal(nrow(estimates), length(tuned$fit$opt$par))
  expect_true("B0" %in% estimates$label)
})
