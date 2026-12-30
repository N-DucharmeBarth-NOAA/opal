# What the answer of opal_tune_sigma_r() (#377) depends on: a prior on sigma_r, and not the
# start. A model that knows sigma_r from its prior alone; deviations with a weight of 0.

test_that("the answer does not depend on the start", {
  for (method in c("update", "ss3")) {
    answer <- tuning(tune_result(method))$sigma_r
    start <- c(update = 0.15, ss3 = 1.5)[[method]]
    again <- tune_quiet(opal_tune_sigma_r(tune_base(), method, start = start, check = FALSE))
    expect_equal(tuning(again)$path$sigma_r[1], start)
    expect_equal(log(tuning(again)$sigma_r), log(answer), tolerance = 3e-3)
  }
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
  expect_message(.opal_inform_sigma_r_prior(fit, "f"), class = "opal_tune_sigma_r_prior")
  expect_silent(.opal_inform_sigma_r_prior(tune_base(), "f"))
})

test_that("a prior stronger than the deviations does not stop \"ss3\"", {
  # Four deviations and a prior with a standard deviation of 0.02: the slope of the
  # objective is far larger than their number at a few percent from the answer.
  inputs <- tune_data(n = 4L)
  inputs$map$init_rdev_a <- factor(rep(NA, 5))
  inputs$data$priors <- c(inputs$data$priors, list(list(
    type = "normal", par1 = log(0.6), par2 = 0.02,
    index = match("log_sigma_r", names(inputs$parameters)))))
  said <- tune_messages(x <- opal_tune_sigma_r(tune_fit(inputs), "ss3", check = FALSE))
  expect_equal(log(tuning(x)$sigma_r), log(0.6), tolerance = 0.02)
  # As ratios: next to a value below its tolerance, expect_equal() takes the plain difference.
  expect_equal(tuning(x)$approximate_se / 0.02, 1, tolerance = 0.03)
  expect_equal(tuning(x)$se_log_sigma_r / 0.02, 1, tolerance = 0.03)
  expect_match(said[["opal_tune_sigma_r_found"]], "include the prior on `sigma_r`")
})

test_that("a prior that all but fixes sigma_r gives no numbers that are too large", {
  inputs <- tune_data(n = 6L)
  inputs$data$priors <- c(inputs$data$priors, list(list(
    type = "normal", par1 = log(0.6), par2 = 0.001,
    index = match("log_sigma_r", names(inputs$parameters)))))
  x <- tune_quiet(opal_tune_sigma_r(tune_fit(inputs), "ss3", start = 0.5, check = FALSE))
  expect_equal(tuning(x)$sigma_r, 0.6, tolerance = 1e-3)
  expect_equal(tuning(x)$approximate_se / 0.001, 1, tolerance = 0.03)
})

test_that("a deviation that reaches its bound beside the answer does not spoil it", {
  # Simulated with sigma_r 2.9 and opal's own bounds of -5 and 5: the first refit 5%
  # above the answer has a deviation at its bound, and its adjustment jumps to 0.
  x <- tune_quiet(opal_tune_sigma_r(tune_fit(tune_data(sd = 2.9, seed = 493L)), "ss3",
                                    start = 0.6, check = FALSE))
  record <- tuning(x)
  # The other route: the slope of the objective at the answer, and at two values below it
  # with b settled by opal_bias_adjust() (above it the adjustment goes round there).
  slope_of <- function(y) {
    ss3 <- tune_ss3_objective(y)
    ss3$gr(ss3$par)[names(ss3$par) == "log_sigma_r"]
  }
  below <- vapply(c(2.65, 2.71), function(sigma_r) {
    parameters <- x$fit$parameters
    parameters$log_sigma_r[] <- log(sigma_r)
    y <- tune_quiet(opal_fit(opal_update(x, parameters = parameters), newton_steps = 3L,
                             check = FALSE))
    slope_of(tune_quiet(opal_bias_adjust(y, max_refits = 8, check = FALSE)))
  }, numeric(1))
  curvature <- diff(below) / log(2.71 / 2.65)
  expect_lt(abs(slope_of(x) / curvature), 1e-3)
  expect_equal(record$sigma_r, 2.71 * exp(-below[2] / curvature), tolerance = 2e-3)
  expect_equal(record$approximate_se * sqrt(curvature), 1, tolerance = 0.1)
  expect_lte(max(record$probe$b_change), 0.1)
})

test_that("\"ss3\" leaves out fixed deviations whose penalty has weight 0", {
  inputs <- tune_data()
  inputs$map$init_rdev_a <- factor(rep(NA, 5))
  inputs$parameters$init_rdev_a <- c(1.5, -1.5, 0, -1.2, 1)
  with_weight <- function(weight) {
    inputs$data$lambdas$init_rec <- weight
    tune_fit(inputs)
  }
  fit <- with_weight(1)
  expect_identical(.opal_sigma_fixed(fit)$initial, c(TRUE, TRUE, FALSE, TRUE, TRUE))
  fit <- with_weight(0)
  expect_false(any(unlist(.opal_sigma_fixed(fit))))
  estimated <- .opal_bias_check_fit(fit, "f")
  mt <- .opal_bias_compute(fit, "f", estimated)
  expect_identical(nrow(.opal_sigma_deviations(fit, mt, "ss3")), 30L)
  # Another weight changes the prior that the method counts them with.
  local_mocked_bindings(.opal_sigma_refit = function(...) stop("a refit"))
  expect_error(opal_tune_sigma_r(with_weight(2), "ss3"), "init_rec` is 2",
               class = "opal_bias_adjust_prior")
})
