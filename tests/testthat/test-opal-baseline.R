# The bundled WCPO bigeye model: the WCPFC SC22 retained 15-fishery model (#321).

baseline_objective <- 4087.164083

baseline_obj <- function() {
  if (is.null(.opal_test_cache$baseline_obj)) {
    .opal_test_cache$baseline_obj <- suppressMessages(suppressWarnings(
      opal_obj(data = opal_baseline_data, parameters = opal_baseline_parameters,
               map = opal_baseline_map)))
  }
  .opal_test_cache$baseline_obj
}

test_that("the bundled model reproduces the SC22 objective at its stored estimates", {
  obj <- opal_rtmb(baseline_obj(), fresh = TRUE)
  expect_equal(obj$fn(obj$par), baseline_objective, tolerance = 1e-9)
  expect_equal(opal_baseline$nll, obj$fn(obj$par), tolerance = 1e-12)
  expect_identical(names(obj$par), names(opal_baseline_bounds$lower))
  expect_identical(names(obj$par), names(opal_baseline_bounds$upper))
  expect_length(obj$par, 294L)
})

test_that("the bundled model has no MFCL missing-catch code and four indices", {
  expect_false(any(opal_baseline_data$catch_obs_ysf < 0))
  expect_identical(opal_baseline_data$catch_obs_ysf[265, 1, 12], 0)
  # wcpo_bet_data is the raw input and keeps the -1 (#242 restores it).
  expect_identical(wcpo_bet_data$catch_obs_ysf[265, 1, 12], -1)
  expect_identical(opal_baseline_data$n_index, 4L)
  expect_length(opal_baseline_data$priors, 0L)
  # Same catch as the raw input everywhere else.
  raw <- wcpo_bet_data$catch_obs_ysf
  raw[raw < 0] <- 0
  expect_identical(opal_baseline_data$catch_obs_ysf, raw)
})

test_that("the bounds contain the stored estimates and are valid", {
  par <- opal_rtmb(baseline_obj(), fresh = TRUE)$par
  expect_true(all(opal_baseline_bounds$lower <= par))
  expect_true(all(par <= opal_baseline_bounds$upper))
  expect_true(all(opal_baseline_bounds$lower < opal_baseline_bounds$upper))
  expect_identical(opal_baseline_bounds$lower[["log_B0"]], 12)
  expect_identical(opal_baseline_bounds$upper[["log_B0"]], 22)
})

test_that("a quickstart refit with opal_baseline_bounds stays at the optimum and passes opal_check()", {
  skip_on_cran()
  # Three selectivity slots end on their bounds, which opal_check() accepts with a
  # warning (#288); count it instead of letting it through.
  at_bounds <- 0L
  count_bounds <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      if (grepl("converged at bounds", conditionMessage(w), fixed = TRUE)) {
        at_bounds <<- at_bounds + 1L
        invokeRestart("muffleWarning")
      }
    })
  }
  x <- opal_update(baseline_obj(), bounds = opal_baseline_bounds)
  fit <- suppressMessages(count_bounds(opal_fit(x, newton_steps = 5L)))
  expect_equal(fit$fit$opt$objective, baseline_objective, tolerance = 1e-8)
  expect_identical(fit$fit$opt$convergence, 0L)
  check <- count_bounds(opal_check(fit))
  expect_gte(at_bounds, 1L)
  expect_true(check$validation$fit$passes)
  expect_true(check$validation$fit$metrics$biology$passes)
  expect_lt(check$validation$fit$metrics$biology$metrics$max_relative_catch_error, 1e-6)
})

