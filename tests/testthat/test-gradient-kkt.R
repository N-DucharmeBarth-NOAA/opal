# Issue #183: gradient vector and KKT-masked maximum gradient.

test_that("the KKT mask drops only at-bound components with an outward gradient", {
  par <- c(a = 0, b = 1, c = 0.5, d = 0, d = 1)
  lower <- c(0, 0, 0, 0, 0)
  upper <- c(1, 1, 1, 1, 1)
  # a: at lower, g > 0 (outward) -> masked; b: at upper, g < 0 (outward) ->
  # masked; c: interior; d[1]: at lower, g < 0 (inward) -> kept; d[2]: at
  # upper, g > 0 (inward) -> kept.
  gradient <- c(5, -4, 1e-3, -2e-3, 3e-3)
  out <- opal:::.opal_kkt_gradient(par, gradient, lower, upper)
  expect_identical(out$max_gradient, 5)
  expect_identical(out$max_gradient_kkt, 3e-3)
  expect_identical(out$kkt_masked, c("a", "b"))

  # Within the tolerance of a bound (1e-6 of the bound range since #288)
  # counts as at the bound; beyond it does not.
  near <- opal:::.opal_kkt_gradient(c(a = 1e-7, b = 2e-6), c(2, 1), c(0, 0), c(1, 1))
  expect_identical(near$kkt_masked, "a")
  expect_identical(near$max_gradient_kkt, 1)

  # Vector parameters are named by element; no bounds masks nothing.
  vec <- opal:::.opal_kkt_gradient(c(x = 0, x = 0), c(1, 2), c(0, 0), c(1, 1))
  expect_identical(vec$kkt_masked, c("x[1]", "x[2]"))
  expect_identical(vec$max_gradient_kkt, 0)
  free <- opal:::.opal_kkt_gradient(c(x = 0, x = 0), c(1, -2))
  expect_identical(free$kkt_masked, character())
  expect_identical(free$max_gradient_kkt, free$max_gradient)
})

test_that("opal_fit() stores the gradient at the final point", {
  fitted <- opal_fit(small_opal_object(), check = FALSE)
  record <- fitted$fit$diagnostics$optimisation
  expect_identical(names(record), c("n_passes", "passes", "gradient", "max_gradient",
                                    "max_gradient_kkt", "kkt_masked", "elapsed"))
  par <- fitted$fit$opt$par
  expect_identical(names(record$gradient), names(par))
  expect_equal(record$gradient,
               setNames(as.vector(opal_rtmb(fitted, fresh = TRUE)$gr(par)), names(par)))
  expect_identical(record$max_gradient, max(abs(record$gradient)))
  # Nothing is at a bound: the masked value is the raw one.
  expect_identical(record$kkt_masked, character())
  expect_identical(record$max_gradient_kkt, record$max_gradient)

  checked <- opal_check(fitted)
  metrics <- checked$validation$fit$metrics
  expect_equal(metrics$max_gradient, record$max_gradient)
  expect_equal(metrics$max_gradient_kkt, metrics$max_gradient)
  expect_identical(metrics$kkt_masked, character())
})

test_that("an active bound is masked in the diagnostics and the check, which passes at bounds (#288)", {
  base <- opal_fit(small_opal_object(), check = FALSE)
  par <- base$fit$opt$par
  bounds <- base$bounds
  # Hold the first parameter above its optimum (and below its start): the
  # gradient there pushes outward through the lower bound.
  i <- 1L
  bounds$lower[i] <- par[[i]] + 0.3
  expect_lt(bounds$lower[i], bounds$upper[i])
  expect_gte(opal_build(small_opal_object())$parameters[[names(par)[i]]][1L],
             bounds$lower[i])
  x <- opal_update(base, bounds = bounds)
  held <- suppressWarnings(opal_fit(x, newton_steps = 5L, check = FALSE))
  record <- held$fit$diagnostics$optimisation
  label <- opal:::.opal_expand_parameter_names(names(par))[i]
  expect_equal(held$fit$opt$par[[i]], bounds$lower[[i]])
  expect_gt(record$gradient[[i]], 0)
  expect_identical(record$kkt_masked, label)
  # The fixture is flat in this parameter, so use a tight tolerance.
  tolerance <- 1e-5
  expect_gt(record$max_gradient, tolerance)
  expect_lt(record$max_gradient_kkt, tolerance)

  # Before #288 the check failed on the raw gradient; it now accepts the
  # constrained optimum and warns.
  expect_warning(checked <- opal_check(held, gradient_tolerance = tolerance),
                 class = "opal_converged_at_bounds")
  metrics <- checked$validation$fit$metrics
  expect_true(checked$validation$fit$passes)
  expect_identical(metrics$status, "converged at bounds")
  expect_identical(metrics$at_bounds$parameter, label)
  expect_identical(metrics$kkt_masked, label)
  expect_gt(metrics$max_gradient, tolerance)
  expect_lt(metrics$max_gradient_kkt, tolerance)
})
