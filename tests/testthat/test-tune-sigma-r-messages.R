# The messages about an estimated sigma_r (#377), a prior on it, and the result of
# opal_tune_sigma_r() in a configuration.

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
  fixed <- list(rdev_y = factor(rep(NA, 30)), init_rdev_a = factor(rep(NA, 5)))
  # No deviation is estimated; all are random; only the initial ones are penalised.
  expect_false(estimated_said(short_fit(object(fixed))))
  expect_false(estimated_said(short_fit(object(random = c("rdev_y", "init_rdev_a")))))
  expect_true(estimated_said(short_fit(object(random = "rdev_y"))))
  expect_false(estimated_said(short_fit(object(fixed["init_rdev_a"], random = "rdev_y"))))
})

test_that("the message comes once for many starts and for a profile", {
  inputs <- tune_data()
  inputs$map$log_sigma_r <- NULL
  count <- function(expr) {
    n <- 0L
    withCallingHandlers(suppressWarnings(expr), message = function(m) {
      if (inherits(m, "opal_fit_sigma_r_estimated")) n <<- n + 1L
      invokeRestart("muffleMessage")
    })
    n
  }
  x <- tune_quiet(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)))
  start <- opal_rtmb(x)$par
  short <- list(iter.max = 1L, eval.max = 2L)
  expect_identical(count(opal_multistart(x, list(start, start, start), check = FALSE,
                                         n_passes = 1L, control = short)), 1L)
  fit <- tune_quiet(short_fit(x))
  expect_identical(count(opal_profile(fit, "log_B0", c(16.9, 17, 17.1),
                                      fit_args = list(n_passes = 1L, control = short))), 1L)
})

test_that("a prior on sigma_r counts for \"ss3\" only, and \"update\" says so", {
  inputs <- tune_data()
  inputs$data$priors <- c(inputs$data$priors, list(list(
    type = "normal", par1 = log(0.9), par2 = 0.05,
    index = match("log_sigma_r", names(inputs$parameters)))))
  fit <- tune_fit(inputs)
  said <- tune_messages(x <- opal_tune_sigma_r(fit, check = FALSE))
  expect_match(said[["opal_tune_sigma_r_prior"]], "\"update\"")
  expect_equal(tuning(x)$sigma_r, tuning(tune_result("update"))$sigma_r, tolerance = 3e-3)
  said <- tune_messages(x <- opal_tune_sigma_r(fit, "ss3", check = FALSE))
  expect_false("opal_tune_sigma_r_prior" %in% names(said))
  # Close to the narrow prior, and the minimum of the hand-made objective with it.
  expect_gt(tuning(x)$sigma_r, 0.8)
  ss3 <- tune_ss3_objective(x)
  k <- which(names(ss3$par) == "log_sigma_r")
  away <- ss3$gr(replace(ss3$par, k, ss3$par[[k]] + 0.01))[k]
  expect_lt(abs(ss3$gr(ss3$par)[k] / away), 0.1)
  expect_false("opal_tune_sigma_r_prior" %in%
                 names(tune_messages(opal_tune_sigma_r(tune_base(), check = FALSE))))
})

test_that("the sequence of ?opal_tune_sigma_r carries the result into the configuration", {
  cfg <- parameter_values(setup_legacy_config("opakapaka"), "sigma_r", estimate = TRUE)
  fit <- tune_quiet(opal_fit(opal_obj(opal_setup(cfg)), newton_steps = 5L, check = FALSE))
  tuned <- tune_quiet(opal_tune_sigma_r(fit, start = 0.4, check = FALSE))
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
  expect_equal(nrow(tune_quiet(opal_estimates(tuned))), length(tuned$fit$opt$par))
})
