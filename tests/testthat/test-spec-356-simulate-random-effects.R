# Spec tests of #356: opal_rtmb(x)$simulate() with random recruitment or
# initial-age deviations. Written from the issue and the accepted design only.
# test-simulate-random-effects.R covers the opakapaka cases.

spec356_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

spec356_runtime <- function(x) spec356_quiet(opal_rtmb(opal_build(x)))

spec356_sim <- function(object, seed = 1L, ...) {
  set.seed(seed)
  object$simulate(...)
}

# The recruitment deviations that the reported numbers at age were built with
# (one season a step, Beverton-Holt with the lognormal correction).
spec356_implied_rdev <- function(rep, bias_adj_y) {
  n <- length(bias_adj_y)
  s <- rep$spawning_biomass_y[-1L]
  log(rep$number_ysa[-1L, 1L, 1L] / (rep$alpha * s / (rep$beta + s))) +
    bias_adj_y[seq_len(n)] * 0.5 * rep$sigma_r^2
}

test_that("random effects set by opal_update() simulate (#356)", {
  fixed <- spec356_quiet(opal_build(small_opal_object(FALSE)))
  map <- fixed$map
  map$rdev_y <- NULL
  x <- spec356_quiet(opal_update(fixed, map = map, random = "rdev_y"))
  sim <- spec356_sim(spec356_runtime(x))
  expect_length(sim$rdev_y, x$data$n_year)
  expect_equal(spec356_implied_rdev(sim, rep(1, x$data$n_year)),
               as.numeric(sim$rdev_y), tolerance = 1e-8)
})

test_that("a fitted random-effect object simulates, with and without `par` (#356)", {
  x <- spec356_quiet(opal_fit(small_opal_object(TRUE)))
  object <- opal_rtmb(x)
  expect_true("log_B0" %in% names(x$fit$opt$par))
  for (sim in list(spec356_sim(object),
                   spec356_sim(object, par = object$env$last.par.best))) {
    expect_length(sim$rdev_y, x$data$n_year)
    expect_true(all(is.finite(sim$rdev_y)))
    expect_true(all(is.finite(sim$cpue_log_obs)))
    expect_equal(spec356_implied_rdev(sim, rep(1, x$data$n_year)),
                 as.numeric(sim$rdev_y), tolerance = 1e-8)
  }
})

test_that("the bundled io_yft model with random deviations simulates (#356)", {
  # Two deviations are free: the tape of the random-effect Hessian takes about
  # 0.1 GB for each.
  map <- io_yft_map
  n <- length(io_yft_parameters$rdev_y)
  free <- n - c(23L, 20L)
  levels <- rep(NA_integer_, n)
  levels[free] <- seq_along(free)
  map$rdev_y <- factor(levels)
  object <- spec356_runtime(spec356_quiet(opal_obj(
    io_yft_data, io_yft_parameters, map, random = "rdev_y")))
  sim <- spec356_sim(object)
  expect_true(all(is.finite(sim$rdev_y)))
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_true(all(is.finite(sim$lf_obs_flat)))
})

# Reference values of upstream/dev b69f483b (R 4.6.2). The golden tests cover
# the fixed-effect objective and gradient, not these.
test_that("the random-effect objective and gradient do not change (#356)", {
  object <- spec356_runtime(small_opal_object(TRUE))
  expect_equal(as.numeric(object$fn(object$par)), -1.157643265369, tolerance = 1e-6)
  # Close to zero, so the tolerance (2e-8 absolute) allows for the inner solve.
  expect_equal(sum(abs(object$gr(object$par))), 0.000234523422, tolerance = 1e-4)
})

test_that("fixed-effect simulation does not change (#356)", {
  sim <- spec356_sim(opaka_obj(opaka_fixed_inputs()), seed = 42L)
  expect_equal(c(sum(sim$cpue_log_obs), sum(sim$cpue_log_obs^2),
                 sum(sim$lf_obs_flat * seq_along(sim$lf_obs_flat))),
               c(-324.966995262416, 1329.653020494147, 9162904), tolerance = 1e-10)
})
