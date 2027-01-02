# opal_tune_sigma_r() (#377) on a small model: the answers against other routes.
# The cases without an answer are in test-tune-sigma-r-no-estimate.R. See
# helper-tune-sigma-r.R.

test_that("\"update\" gives the sigma_r and b that its own fit implies", {
  x <- tune_result("update")
  record <- tuning(x)
  tape <- opal_rtmb(x, fresh = TRUE)
  par <- x$fit$opt$par
  expect_false("log_sigma_r" %in% names(par))
  expect_lt(max(abs(tape$gr(par))), 1e-3)
  se <- sqrt(diag(solve(tape$he(par))))
  is_dev <- names(par) %in% c("rdev_y", "init_rdev_a")
  implied <- sqrt(var(par[is_dev]) + mean(se[is_dev]^2))
  sigma_r <- tape$report(par)$sigma_r
  expect_equal(record$sigma_r, sigma_r)
  expect_equal(log(implied), log(sigma_r), tolerance = 1e-3)
  expect_lt(max(abs(c(x$data$bias_adj_y, x$data$init_bias_adj_a) -
                      pmax(1 - se[is_dev]^2 / sigma_r^2, 0))), 1.1e-3)
  expect_identical(record$n_deviations, 35L)
  expect_true(is.na(record$se_log_sigma_r))
  # The slope of the change between the refits beside the answer gives the information.
  change <- log(record$probe$implied / record$probe$sigma_r)
  expect_equal(record$approximate_se,
               1 / sqrt(-2 * 35 * diff(change) / diff(log(record$probe$sigma_r))), tolerance = 1e-10)
  # The truth is 0.5; opal's own estimate is far below.
  expect_gt(sigma_r, 0.4)
  expect_lt(sigma_r, 0.6)
})

test_that("the answer lies between fixed values that ask for a higher and a lower one", {
  # The other route: sigma_r fixed, b settled by opal_bias_adjust().
  implied_over_given <- function(sigma_r) {
    inputs <- tune_data()
    inputs$parameters$log_sigma_r <- log(sigma_r)
    fit <- tune_quiet(opal_bias_adjust(tune_fit(inputs), max_refits = 10, check = FALSE))
    bias <- methot_taylor_ramp(fit)
    dev <- c(fit$fit$parameters$rdev_y, fit$fit$parameters$init_rdev_a)
    sqrt(var(dev) + mean(c(bias$se_y, bias$se_a)^2)) / sigma_r
  }
  answer <- tuning(tune_result("update"))$sigma_r
  expect_gt(implied_over_given(answer * 0.97), 1)
  expect_lt(implied_over_given(answer * 1.03), 1)
})

test_that("\"ss3\" is the minimum of Stock Synthesis's objective, with its standard error", {
  x <- tune_result("ss3")
  record <- tuning(x)
  ss3 <- tune_ss3_objective(x)
  k <- which(names(ss3$par) == "log_sigma_r")
  # As an SS3 run: every parameter and sigma_r together, b held, from elsewhere.
  start <- ss3$par
  start[k] <- log(0.7)
  low <- replace(rep(-Inf, length(start)), k, log(0.05))
  run <- nlminb(start, ss3$fn, ss3$gr, lower = low, control = list(rel.tol = 1e-14))
  expect_equal(run$par[[k]], log(record$sigma_r), tolerance = 2e-3)
  expect_equal(unname(run$par[-k]), unname(x$fit$opt$par), tolerance = 1e-2)
  expect_equal(record$se_log_sigma_r, sqrt(diag(solve(ss3$he(ss3$par))))[[k]], tolerance = 1e-6)
  # b is well determined here, so it matters little whether it is held.
  expect_equal(record$approximate_se, record$se_log_sigma_r, tolerance = 0.1)
  expect_equal(record$sum_b, sum(x$data$bias_adj_y, x$data$init_bias_adj_a), tolerance = 1e-3)
  expect_false(isTRUE(all.equal(record$sigma_r, tuning(tune_result("update"))$sigma_r,
                                tolerance = 5e-3)))
})

test_that("the penalty of \"ss3\" is SS3's formula, and opal's own with b = 1", {
  dev <- c(-0.4, 0.1, 0.7)
  b <- c(0.2, 0.9, 0.5)
  # recr_like = sd_offset_rec * log(sigmaR) + sum(dev^2) / (2 sigmaR^2)
  penalty <- function(log_sigma) 1.6 * log_sigma + 0.66 / (2 * exp(2 * log_sigma))
  h <- 1e-5
  expect_equal(.opal_sigma_penalty_slope(dev, sum(b), 0.5),
               (penalty(log(0.5) + h) - penalty(log(0.5) - h)) / (2 * h), tolerance = 1e-8)

  x <- tune_base()
  dev <- c(x$fit$parameters$rdev_y, x$fit$parameters$init_rdev_a)
  tape <- tune_free_tape(x)
  k <- which(names(tape$par) == "log_sigma_r")
  slope <- function(b) .opal_sigma_ss3_slope(x, data.frame(dev = dev, b = b, weight = 1), 0.6)
  expect_equal(slope(rep(1, 35)), tape$gr(tape$par)[k], tolerance = 1e-10)
  expect_equal(slope(rep(0.4, 35)), tape$gr(tape$par)[k] - 0.6 * 35, tolerance = 1e-10)

  # Opal's penalty is taken out as the objective has it: a lambda on a block that
  # the map fixes at values other than 0 changes nothing.
  counted <- data.frame(dev = x$fit$parameters$rdev_y, b = 0.4, weight = 1)
  x$parameters$init_rdev_a[] <- x$fit$parameters$init_rdev_a[] <- c(0.5, -0.3, 0, 0.2, 0.1)
  x$map$init_rdev_a <- factor(rep(NA, 5))
  full <- .opal_sigma_ss3_slope(x, counted, 0.6)
  x$data$lambdas$init_rec <- 0.25
  expect_equal(.opal_sigma_ss3_slope(x, counted, 0.6), full, tolerance = 1e-10)
})

test_that("a refit starts with the recruitment of the last one, within the bounds", {
  x <- tune_base()
  b <- list(bias_adj_y = rep(0.8, 30), init_bias_adj_a = rep(0.3, 5))
  start <- .opal_sigma_start(x, b, 1.2)
  # exp(dev - b sigma_r^2 / 2) at sigma_r 0.6 with b = 1, and at 1.2 with the new b.
  expect_equal(start$parameters$rdev_y - 0.8 * 1.44 / 2,
               x$fit$parameters$rdev_y - 0.36 / 2, tolerance = 1e-12)
  expect_equal(start$parameters$init_rdev_a - 0.3 * 1.44 / 2,
               x$fit$parameters$init_rdev_a - 0.36 / 2, tolerance = 1e-12)
  expect_equal(start$parameters$log_sigma_r, log(1.2))
  expect_identical(start$data[names(b)], b)
  par <- start$fit$opt$par
  expect_equal(unname(par[names(par) == "rdev_y"]), start$parameters$rdev_y)
  built <- opal_build(opal_obj(start$data, start$parameters, start$map))
  expect_equal(tail(opal_rtmb(built)$report()$number_ysa[, 1, 1], -1),
               tail(opal_report(x)$number_ysa[, 1, 1], -1), tolerance = 1e-10)

  k <- which(names(par) == "rdev_y")
  x$bounds$upper[k] <- 0.1
  x$bounds$lower[k] <- -0.1
  start <- .opal_sigma_start(x, b, 1.2)
  expect_identical(range(start$parameters$rdev_y), c(-0.1, 0.1))
  expect_identical(range(start$fit$opt$par[k]), c(-0.1, 0.1))
})

test_that("the result is an ordinary fit and the input is left alone", {
  fit <- tune_base()
  before <- fit
  x <- tune_quiet(opal_tune_sigma_r(fit))
  expect_identical(fit, before)
  expect_s3_class(x, "opal_obj")
  validate_opal_obj(x)
  expect_identical(summary(x)$checks$fit, "passed")
  expect_true(all(is.na(x$map$log_sigma_r)))
  record <- tuning(x)
  expect_gte(record$n_refits, nrow(record$path) + 2L)
  expect_identical(record$outcome, "settled")
  expect_false(record$several)
  # The refits beside the answer point back to it.
  expect_lt(max(abs(log(record$probe$sigma_r / record$sigma_r) - c(-0.05, 0.05))), 0.025)
  expect_true(all((record$probe$implied > record$probe$sigma_r) == c(TRUE, FALSE)))
  expect_identical(record$first$par, fit$fit$opt$par)
  expect_equal(record$first$sigma_r, 0.6)
  expect_equal(record$first$B0, opal_report(fit)$B0)
  expect_equal(record$sigma_r, tail(record$path$sigma_r, 1))
  expect_identical(record$bias_adj_y, x$data$bias_adj_y)
  # Fitting it again changes nothing.
  again <- tune_quiet(opal_fit(x, newton_steps = 5L, check = FALSE))
  expect_equal(again$fit$opt$par, x$fit$opt$par, tolerance = 1e-6)
})

test_that("a fit that estimates sigma_r gives the same answer, with sigma_r fixed", {
  inputs <- tune_data()
  inputs$map$log_sigma_r <- NULL
  phases <- list(log_sigma_r = 2, rdev_y = rep(3, 30))
  fit <- tune_fit(inputs, phases = phases)
  own <- exp(fit$fit$opt$par[["log_sigma_r"]])
  x <- tune_quiet(opal_tune_sigma_r(fit, check = FALSE))
  record <- tuning(x)
  expect_lt(own, record$sigma_r)
  expect_equal(record$path$sigma_r[1], 0.6)
  expect_equal(log(record$sigma_r), log(tuning(tune_result("update"))$sigma_r), tolerance = 3e-3)
  expect_true(all(x$configuration$origins[c("parameters", "map")] == "supplied"))
  expect_false("log_sigma_r" %in% names(x$fit$opt$par))
  expect_identical(names(x$bounds$lower), .opal_expand_parameter_names(names(x$fit$opt$par)))
  expect_identical(x$phases, list(rdev_y = rep(2, 30)))
  # A change of the data later keeps sigma_r where it is.
  data <- x$data
  data$cpue_data$se <- 0.2
  later <- tune_quiet(opal_build(opal_update(x, data = data)))
  expect_true(all(is.na(later$map$log_sigma_r)))
  expect_equal(exp(later$parameters$log_sigma_r), record$sigma_r)
})

test_that("fixed deviations and those at a bound do not count, but \"ss3\" has fixed values", {
  inputs <- tune_data()
  # A deviation that is held where the data contradict it pulls at the sigma_r of
  # "ss3". So the index says nothing on steps 4 and 20, and step 9 has the simulated
  # recruitment, at sigma_r 0.5 with an adjustment of 0.3 (the data: 0.6 and 1).
  step <- 20
  inputs$data$cpue_data$se[c(4, step) + 1L] <- 100  # it sees recruits a step later
  fixed <- inputs$truth[9] - 0.6^2 / 2 + 0.3 * 0.5^2 / 2
  inputs$parameters$rdev_y[c(4, 9, step)] <- c(0, fixed, -0.3)
  inputs$map$rdev_y <- factor(replace(1:30, c(4, 9), NA))
  inputs$map$init_rdev_a <- factor(c(1, 2, NA, 3, 4))
  inputs$data$bias_adj_y[9] <- 0.3
  # Without data the deviation of `step` would be 0: its bound holds it at -0.2.
  bounds <- tune_quiet(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)))$bounds
  held <- 1L + step - 2L  # after log_B0, without steps 4 and 9
  bounds$upper[held] <- -0.2
  fit <- tune_fit(inputs, bounds = bounds)
  # The estimated deviations that count, in the order of rdev_y and init_rdev_a.
  count <- setdiff(1:35, c(4, 9, step, 33))
  for (method in c("update", "ss3")) {
    x <- tune_quiet(opal_tune_sigma_r(fit, method, max_refits = 15, check = FALSE))
    record <- tuning(x)
    expect_identical(record$n_deviations, length(count))
    # The approximate standard error counts the same ones, also for "ss3".
    slope <- diff(log(record$probe$implied / record$probe$sigma_r)) /
      diff(log(record$probe$sigma_r))
    expect_equal(record$approximate_se, 1 / sqrt(-2 * length(count) * slope))
    expect_equal(x$fit$opt$par[[held]], bounds$upper[[held]])
    expect_identical(x$data$bias_adj_y[c(4, 9, step)], c(0, 0.3, 0))
    expect_identical(x$data$init_bias_adj_a[3], 0)
    expect_identical(x$fit$parameters$rdev_y[c(4, 9)], c(0, fixed))
    b <- c(x$data$bias_adj_y, x$data$init_bias_adj_a)
    dev <- c(x$fit$parameters$rdev_y, x$fit$parameters$init_rdev_a)[count]
    if (method == "update") {
      expect_equal(record$sum_b, sum(b[count]), tolerance = 1e-3)
      tape <- opal_rtmb(x, fresh = TRUE)
      variance <- solve(tape$he(x$fit$opt$par)[-held, -held])
      is_dev <- names(x$fit$opt$par)[-held] %in% c("rdev_y", "init_rdev_a")
      expect_equal(log(record$sigma_r),
                   log(sqrt(var(dev) + mean(diag(variance)[is_dev]))), tolerance = 1e-3)
    } else {
      # Stock Synthesis counts step 9, fixed at a value, and not those fixed at 0.
      expect_equal(record$sum_b, sum(b[c(count, 9)]), tolerance = 1e-3)
      estimated <- .opal_bias_check_fit(x, "f")
      counted <- .opal_sigma_deviations(x, .opal_bias_compute(x, "f", estimated), "ss3")
      expect_identical(counted$dev, c(x$fit$parameters$rdev_y,
                                      x$fit$parameters$init_rdev_a)[sort(c(count, 9L))])
      # The step divides by the estimated ones only, as its slope in the test does.
      change <- .opal_sigma_ss3(x, counted, record$sigma_r * 1.1)
      expect_equal(change, -.opal_sigma_ss3_slope(x, counted, record$sigma_r * 1.1) /
                     (2 * length(count)))
      ss3 <- tune_ss3_objective(x, c(count, 9))
      k <- which(names(ss3$par) == "log_sigma_r")
      # A slope of 0, against the slope 0.01 away.
      away <- ss3$gr(replace(ss3$par, k, ss3$par[[k]] + 0.01))[k]
      expect_lt(abs(ss3$gr(ss3$par)[k] / away), 0.1)
      hessian <- ss3$he(ss3$par)
      at_bound <- held + (k <= held)
      kk <- k - (at_bound < k)
      expect_equal(record$se_log_sigma_r,
                   sqrt(diag(solve(hessian[-at_bound, -at_bound])))[[kk]], tolerance = 1e-6)
      # Also where the gradient at the bound is within the tolerance: it does not count.
      mt <- .opal_bias_compute(x, "f", estimated, gradient_tolerance = 1e6)
      counted <- .opal_sigma_deviations(x, mt, "ss3")
      expect_equal(.opal_sigma_ss3_se(x, counted, record$sigma_r, tolerance = 1e6)$se,
                   record$se_log_sigma_r, tolerance = 1e-6)
    }
  }
})

test_that("the deviations count when only one block is estimated", {
  inputs <- tune_data()
  inputs$map$init_rdev_a <- factor(rep(NA, 5))
  said <- tune_messages(x <- opal_tune_sigma_r(tune_fit(inputs), check = FALSE))
  expect_identical(tuning(x)$n_deviations, 30L)
  expect_identical(x$data$init_bias_adj_a, rep(0, 5))
  expect_match(said[["opal_bias_adjust_fixed"]], "^opal_tune_sigma_r\\(\\): .*5 initial deviations")
})

test_that("a model on default values keeps the sigma_r that was found", {
  x <- tune_base()
  x$configuration$origins[] <- "default"
  fixed <- .opal_sigma_fix(x)
  data <- x$data
  data$cpue_data$se <- 0.2
  expect_identical(opal_update(fixed, data = data)$parameters, x$parameters)
  expect_null(opal_update(x, data = data)$parameters)
  # Default bounds are made again for another map or random effects.
  tuned <- tune_result("update")
  expect_identical(tuned$configuration$origins[["bounds"]], "default")
  map <- tuned$map
  map$log_B0 <- factor(NA)
  built <- tune_quiet(opal_build(opal_update(tuned, map = map)))
  expect_false("log_B0" %in% names(opal_rtmb(built)$par))
  expect_equal(built$parameters$log_sigma_r[[1]], log(tuning(tuned)$sigma_r))
  random <- opal_update(tuned, random = c("rdev_y", "init_rdev_a"))
  expect_identical(unique(names(opal_rtmb(tune_quiet(opal_build(random)))$par)), "log_B0")
})
