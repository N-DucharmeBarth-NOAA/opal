# Cases found at the reconciliation of the two sets of #379 tests: values,
# bias adjustments and settings that a rebuild must not change.

spec379_short_fit <- function(cfg) {
  spec379_quiet(opal_fit(opal_obj(opal_setup(cfg)), check = FALSE,
                         control = list(iter.max = 2, eval.max = 3)))
}

test_that("init_from() with the model's own parameter list leaves the model as it was", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "recruitment_deviation",
                                        estimate = FALSE))
  # Fixed at another value: parameter_values() leaves b at 0.
  cfg <- spec379_quiet(parameter_values(cfg, "recruitment_deviation",
                                        init = c(0.3, -0.2, 0.1, 0, 0, 0)))
  x <- spec379_build(cfg)
  value <- spec379_quiet(init_from(cfg, x$parameters, fixed = "replace"))
  expect_identical(spec379_b(value), spec379_b(cfg))
  expect_equal(spec379_build(value)$build$objective, x$build$objective, tolerance = 1e-8)
})

test_that("the printed initial_state() call keeps the bounds and phase of a row", {
  cfg <- spec379_quiet(initial_state(spec379_config(), initial_f = c(ll = 0.05)))
  cfg <- spec379_quiet(parameter_values(cfg, "initial_f", lower = 0.01, upper = 0.5,
                                        phase = 3))
  fit <- spec379_build(spec379_config())$parameters
  fit$log_init_F_f <- log(c(0.1, 0.2, 1e-8))
  # F rows with their own bounds are named; the initial ages get the call.
  fit$init_rdev_a <- rep(0.1, 24)
  out <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  calls <- spec379_calls(out$text)
  expect_length(calls, 1L)
  expect_match(calls, "deviations = TRUE", fixed = TRUE)
  expect_no_match(calls, "initial_f")
  cfg2 <- spec379_run(calls, out$value)
  row <- function(x) {
    r <- spec379_rows(x, "initial_f")
    r <- r[r$target == "ll", c("init", "lower", "upper", "estimate", "phase")]
    row.names(r) <- NULL
    r
  }
  expect_equal(row(cfg2), row(out$value))
})

test_that("a fit's b is not lost where cfg has no initial bias adjustment rows", {
  original <- spec379_quiet(initial_state(spec379_config(), deviations = rep(0.1, 24)))
  x <- spec379_short_fit(original)
  cfg <- original
  p <- cfg$parameters
  p$init[p$parameter == "initial_deviation"] <- 0
  cfg$parameters <- p[p$parameter != "initial_bias_adjustment", ]
  said <- character()
  value <- withCallingHandlers(suppressWarnings(init_from(cfg, x, fixed = "replace")), message = function(m) {
    said <<- c(said, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  same <- abs(spec379_build(value)$build$objective - x$fit$opt$objective) < 1e-8
  # Either the model is the fit's, or a message says what was not carried over.
  expect_true(same || any(grepl("bias adjustment", said)))
})
