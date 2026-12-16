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

test_that("the stored report is at the stored estimates (what baseline.qmd compares with)", {
  obj <- opal_rtmb(baseline_obj(), fresh = TRUE)
  rep <- obj$report(obj$par)
  expect_equal(rep$spawning_biomass_y, opal_baseline$report$spawning_biomass_y, tolerance = 1e-12)
  expect_equal(rep$catch_pred_fya, opal_baseline$report$catch_pred_fya, tolerance = 1e-12)
  expect_equal(rep$lp_cpue, opal_baseline$report$lp_cpue, tolerance = 1e-12)
  expect_equal(unname(obj$par), unname(opal_baseline$par_values))
})

test_that("an edited copy of the bundled data keeps its four indices (S2)", {
  d <- get_data("opal_baseline")
  d$lf_var_adjust[5] <- 1
  expect_identical(.resolve_bundled_model(data = d), "opal_baseline")
  expect_length(get_parameters(data = d)$log_cpue_q, 4L)
  x <- opal_build(suppressMessages(suppressWarnings(opal_obj(d, get_parameters(data = d)))))
  expect_true(is.finite(opal_rtmb(x)$fn()))
  # The raw wcpo_bet list is told apart, and an ambiguous shape is refused.
  expect_identical(.resolve_bundled_model(data = wcpo_bet_data), "wcpo_bet")
  d$n_index <- 3L
  expect_error(.resolve_bundled_model(data = d), "Could not infer")
})

test_that("model = \"baseline\" with no map or bounds is the SC22 model", {
  x <- opal_build(opal_obj(opal_baseline_data, model = "baseline"))
  expect_identical(x$map, opal_baseline_map)
  expect_identical(unname(x$bounds$lower), unname(opal_baseline_bounds$lower))
  expect_identical(unname(x$bounds$upper), unname(opal_baseline_bounds$upper))
  expect_identical(x$configuration$origins$map, "default")
  expect_identical(x$configuration$origins$bounds, "default")
  expect_equal(opal_rtmb(x)$fn(), baseline_objective, tolerance = 1e-9)
  # A supplied map is used as given: the bundled bounds then do not apply.
  z <- opal_obj(opal_baseline_data, model = "baseline", map = get_map(opal_baseline_parameters))
  expect_false(identical(unname(opal_build(z)$bounds$lower), unname(opal_baseline_bounds$lower)))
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
    withCallingHandlers(expr, opal_converged_at_bounds = function(w) {
      at_bounds <<- at_bounds + 1L
      invokeRestart("muffleWarning")
    })
  }
  x <- opal_update(baseline_obj(), bounds = opal_baseline_bounds)
  fit <- suppressMessages(count_bounds(opal_fit(x, newton_steps = 5L)))
  expect_equal(fit$fit$opt$objective, baseline_objective, tolerance = 1e-8)
  expect_identical(fit$fit$opt$convergence, 0L)
  check <- count_bounds(opal_check(fit))
  expect_gte(at_bounds, 1L)
  expect_setequal(check$validation$fit$metrics$at_bounds$parameter,
                  c("par_sel[6]", "par_sel[16]", "par_sel[19]"))
  expect_true(check$validation$fit$passes)
  expect_true(check$validation$fit$metrics$biology$passes)
  expect_lt(check$validation$fit$metrics$biology$metrics$max_relative_catch_error, 1e-6)
})

