# Spec tests for #359: `max_refits` and `tolerance`. The default of `max_refits`
# (one refit) is tested in test-bias-adjustment-one-refit.R; every call here gives it.

test_that("the loop stops within `tolerance`, or at `max_refits` with a message", {
  first <- spec359_b_one_fit()
  run <- function(max_refits, tolerance, from = first) {
    seen <- spec359_conditions(opal_bias_adjust(from, max_refits = max_refits,
                                                tolerance = tolerance, newton_steps = 5L))
    list(fit = seen$value, record = seen$value$fit$diagnostics$bias_adjustment,
         told = sum(vapply(seen$conditions, inherits, logical(1), "opal_bias_adjust_tolerance")),
         approximate = sum(vapply(seen$conditions, inherits, logical(1),
                                  "opal_bias_adjust_approximate")))
  }
  one <- spec359_adjusted("values")
  change1 <- one$fit$diagnostics$bias_adjustment$max_change

  two <- run(2, 0)
  expect_equal(two$record$n_refits, 2)
  expect_false(two$record$tolerance_met)
  expect_equal(two$told, 1L)
  expect_equal(two$approximate, 0L)
  expect_lt(two$record$max_change, change1)
  # Two refits in one call are two calls of one refit.
  again <- run(1, 0, from = one)
  # A single refit short of the tolerance says that it is approximate.
  expect_equal(again$told, 0L)
  expect_equal(again$approximate, 1L)
  expect_equal(two$fit$data$bias_adj_y, again$fit$data$bias_adj_y, tolerance = 1e-8)
  expect_equal(two$fit$data$init_bias_adj_a, again$fit$data$init_bias_adj_a, tolerance = 1e-8)
  # The record is of the last refit's input, and max_change of its result.
  b_of <- function(se) unname(pmin(pmax(1 - se^2 / two$record$sigma_r^2, 0), 1))
  expect_equal(unname(two$record$bias_adj_y), b_of(two$record$se_y), tolerance = 1e-8)
  expect_equal(two$record$bias_adj_y, two$fit$data$bias_adj_y)
  expect_equal(two$record$first$par, first$fit$opt$par)
  ref <- spec359_independent(two$fit)
  expect_equal(unname(two$record$max_change),
               max(abs(c(ref$b_y - unname(two$record$bias_adj_y),
                         ref$b_a - unname(two$record$init_bias_adj_a)))), tolerance = 1e-6)

  # A tolerance met at the second refit, and at the first.
  for (case in list(list(tolerance = two$record$max_change * 1.001, n = 2, same = two$fit),
                    list(tolerance = change1 * 1.001, n = 1, same = one))) {
    met <- run(5, case$tolerance)
    expect_equal(met$record$n_refits, case$n)
    expect_true(met$record$tolerance_met)
    expect_lte(met$record$max_change, case$tolerance)
    expect_equal(met$told, 0L)
    expect_equal(met$approximate, 0L)
    expect_equal(met$fit$data$bias_adj_y, case$same$data$bias_adj_y, tolerance = 1e-8)
  }
})

test_that("an invalid `max_refits` or `tolerance` is refused", {
  fit <- spec359_base_fit()
  for (bad in list(0, 1.5, NA_real_, c(1, 2))) {
    expect_error(opal_bias_adjust(fit, max_refits = bad), class = "opal_bias_adjust_argument")
  }
  for (bad in list(-1, NA_real_, "small")) {
    expect_error(opal_bias_adjust(fit, max_refits = 1, tolerance = bad),
                 class = "opal_bias_adjust_argument")
  }
})

test_that("fixed initial deviations get b = 0 at 0, and keep their b elsewhere", {
  map <- opaka_inputs()$map
  map$init_rdev_a <- factor(rep(NA, 44L))
  first <- spec359_polished(spec359_opaka_x(map = map))
  out <- spec359_quiet(opal_bias_adjust(first, max_refits = 1, newton_steps = 5L))
  zero <- first$parameters$init_rdev_a == 0
  expect_true(any(zero) && !all(zero))
  expect_identical(out$data$init_bias_adj_a,
                   ifelse(zero, 0, first$data$init_bias_adj_a))
  expect_gt(max(out$data$bias_adj_y), 0.5)
  expect_equal(unname(out$data$bias_adj_y), unname(methot_taylor_ramp(first)$b_y),
               tolerance = 1e-8)
})

test_that("a multistart fit can be adjusted", {
  x <- spec359_b_one_fit()
  starts <- list(here = x$fit$opt$par)
  multi <- spec359_quiet(opal_multistart(x, starts, newton_steps = 5L))
  out <- spec359_quiet(opal_bias_adjust(multi$fit, max_refits = 1, newton_steps = 5L))
  expect_gt(max(out$data$bias_adj_y), 0.5)
  expect_equal(unname(out$data$bias_adj_y), unname(methot_taylor_ramp(multi$fit)$b_y),
               tolerance = 1e-8)
})
