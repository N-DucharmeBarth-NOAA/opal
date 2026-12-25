# The refits of opal_bias_adjust() with its own settings, and the cases it
# refuses or reports (#359).

# The opakapaka quickstart fit with a bias adjustment of 1, of helper-spec-359.R.
defaults_opaka <- function() spec359_b_one_fit()

defaults_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("with only max_refits given the adjustment settles and the fit passes its check", {
  y <- defaults_quiet(opal_bias_adjust(defaults_opaka(), max_refits = 5))
  record <- y$fit$diagnostics$bias_adjustment
  expect_true(record$tolerance_met)
  expect_gt(record$n_refits, 1L)
  expect_true(y$validation$fit$passes)
})

test_that("the refits keep the gradient tolerance of the first fit's check", {
  inputs <- opaka_quickstart_inputs()
  data <- defaults_opaka()$data
  x <- defaults_quiet(opal_fit(opal_obj(data, inputs$parameters, inputs$map),
                               check_args = list(gradient_tolerance = 0.05)))
  expect_true(x$validation$fit$passes)
  # Without Newton steps the refits end above the default tolerance.
  for (check in c(TRUE, FALSE)) {
    y <- defaults_quiet(opal_bias_adjust(x, max_refits = 5, newton_steps = 0L, check = check))
    expect_true(y$fit$diagnostics$bias_adjustment$tolerance_met)
    if (check) expect_identical(y$validation$fit$settings$gradient_tolerance, 0.05)
  }
  # A tolerance in `check_args` wins over the first fit's.
  y <- defaults_quiet(opal_bias_adjust(x, max_refits = 1,
                                       check_args = list(gradient_tolerance = 0.02)))
  expect_identical(y$validation$fit$settings$gradient_tolerance, 0.02)
})

test_that("a max_change of NA is reported, also after a single refit", {
  expect_message(
    y <- suppressWarnings(opal_bias_adjust(defaults_opaka(), max_refits = 1, check = FALSE,
                                           newton_steps = 0L,
                                           control = list(iter.max = 1L, eval.max = 2L))),
    class = "opal_bias_adjust_tolerance")
  expect_identical(y$fit$diagnostics$bias_adjustment$max_change, NA_real_)
})

test_that("a lambda other than 1, or a prior, on estimated deviations is refused", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  refused <- function(data) {
    y <- defaults_quiet(opal_update(x, data = data))
    y <- defaults_quiet(opal_fit(y, check = FALSE, control = list(iter.max = 1L, eval.max = 2L)))
    expect_error(methot_taylor_ramp(y), class = "opal_bias_adjust_prior")
    expect_error(opal_bias_adjust(y), class = "opal_bias_adjust_prior")
  }
  for (name in c("rec", "init_rec")) {
    data <- x$data
    data$lambdas <- stats::setNames(list(2), name)
    refused(data)
  }
  for (parameter in c("rdev_y", "init_rdev_a")) {
    data <- x$data
    data$priors[[parameter]] <- list(type = "normal", par1 = 0, par2 = 1,
                                     index = which(names(x$parameters) == parameter))
    refused(data)
  }
})

test_that("a lambda on deviations that are not estimated is not refused", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init_free = FALSE,
                      data = list(lambdas = list(init_rec = 2)))
  expect_no_error(methot_taylor_ramp(x))
})

test_that("a deviation weakly active at a bound gets no SE, and the others keep theirs", {
  x <- defaults_opaka()
  opt <- x$fit$opt
  free <- methot_taylor_ramp(x)
  position <- which(names(opt$par) == "rdev_y")[20]
  # The bound is 1e-6 inside the optimum, so the gradient there points out of it
  # (about -6e-6: held, and within the tolerance) on every platform. At the
  # optimum itself the gradient is rounding error, of either sign.
  bounds <- get_bounds(opal_rtmb(x), x$parameters)
  bounds$upper[position] <- opt$par[[position]] - 1e-6
  opt$par[position] <- bounds$upper[position]
  opt$objective <- opal_rtmb(x)$fn(opt$par)
  expect_lt(opal_rtmb(x)$gr(opt$par)[position], -1e-7)
  # The start has to be inside the bounds.
  parameters <- x$parameters
  parameters$rdev_y[20] <- opt$par[[position]]
  y <- defaults_quiet(opal_obj(x$data, parameters, x$map, bounds = bounds))
  y <- defaults_quiet(opal_attach_fit(y, opt))
  mt <- methot_taylor_ramp(y)
  expect_identical(mt$at_bound$rdev_y, 20L)
  expect_identical(mt$se_y[20], NA_real_)
  expect_identical(mt$b_y[20], 0)
  # Not strictly active, so it stays in the Hessian.
  expect_equal(mt$se_y[-20], free$se_y[-20], tolerance = 1e-4)
})

test_that("a start within opal_attach_fit()'s slack outside a bound is refitted", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  for (side in c("lower", "upper")) {
    inward <- if (side == "lower") 1 else -1
    bounds <- get_bounds(opal_rtmb(x), x$parameters)
    bounds[[side]][1] <- x$fit$opt$par[[1]] + inward * 1e-10
    parameters <- x$parameters
    parameters$log_B0 <- bounds[[side]][[1]] + inward * 0.1
    y <- defaults_quiet(opal_obj(x$data, parameters, x$map, bounds = bounds))
    y <- defaults_quiet(opal_attach_fit(y, x$fit$opt, check = FALSE))
    expect_no_error(defaults_quiet(opal_bias_adjust(y, max_refits = 1, check = FALSE)))
  }
})

test_that("invalid refit arguments are errors before any refit", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  adjust <- function(...) defaults_quiet(opal_bias_adjust(x, max_refits = 1, ...))
  expect_error(adjust(check = FALSE, check_args = list(gradient_tolerance = -1)),
               class = "opal_bias_adjust_argument")
  testthat::local_mocked_bindings(opal_fit = function(...) stop("refitted"), .package = "opal")
  expect_error(adjust(check = NA), "check")
  expect_error(adjust(check_args = list(x = 1)), "cannot override")
  # opal_check()'s own names and values.
  for (bad in list(list(foo = 1), list(max_rhat = -1), list(min_ess = NA),
                   list(stop_on_failure = "yes"), list(penalty_tolerance = -1))) {
    expect_error(adjust(check_args = bad), class = "opal_bias_adjust_argument")
  }
})

test_that("with the check at the end, no refit says that it is not run", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  lines <- function(...) {
    found <- character()
    withCallingHandlers(suppressWarnings(opal_bias_adjust(x, max_refits = 1, verbose = 1L, ...)),
                        message = function(m) {
                          found <<- c(found, conditionMessage(m))
                          invokeRestart("muffleMessage")
                        })
    grep("^opal_fit: done in ", found, value = TRUE)
  }
  expect_length(lines(), 1L)
  expect_false(any(grepl("check not run", lines())))
  expect_match(lines(check = FALSE), "check not run")
  # A shortened name is opal_check()'s, as in a call of it.
  y <- defaults_quiet(opal_bias_adjust(x, max_refits = 1, check_args = list(gradient_tol = 0.01)))
  expect_identical(y$validation$fit$settings$gradient_tolerance, 0.01)
})

test_that("a Hessian that cannot be factorised is the classed error", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  testthat::local_mocked_bindings(.opal_hessian_pd = function(...) stop("LAPACK"),
                                  .package = "opal")
  expect_error(methot_taylor_ramp(x), class = "opal_bias_adjust_hessian")
})

test_that("the fit check runs once, on the last refit", {
  x <- small_bias_fit(rec_free = c(TRUE, TRUE))
  runs <- 0L
  check <- opal:::.opal_run_check
  testthat::local_mocked_bindings(.opal_run_check = function(x, scope, args) {
    runs <<- runs + 1L
    check(x, scope, args)
  }, .package = "opal")
  y <- defaults_quiet(opal_bias_adjust(x, max_refits = 2, tolerance = 0))
  expect_identical(y$fit$diagnostics$bias_adjustment$n_refits, 2L)
  expect_identical(runs, 1L)
  expect_true(y$validation$fit$passes)
  expect_true(opal:::.opal_validation_current(y, "fit"))
})

test_that("a converted legacy fit whose optimum is just outside a bound is refitted", {
  fit <- small_bias_fit(rec_free = c(TRUE, TRUE))
  bounds <- fit$bounds
  bounds$lower[1L] <- fit$fit$opt$par[[1L]] + 1e-10
  legacy <- small_bias_quiet(opal_fit(fit$data, opal_rtmb(fit, fresh = TRUE), fit$fit$opt,
                                      bounds = bounds))
  converted <- opal_from_fit(legacy)
  expect_lt(converted$parameters[[names(fit$fit$opt$par)[1L]]], converted$bounds$lower[[1L]])
  file <- withr::local_tempfile(fileext = ".rds")
  save_opal_fit(legacy, file)
  control <- list(eval.max = 5000L, iter.max = 5000L)
  results <- list(small_bias_quiet(opal_bias_adjust(converted)),
                  small_bias_quiet(opal_bias_adjust(opal_read(file), max_refits = 2L)),
                  small_bias_quiet(opal_bias_adjust(converted, control = control)))
  for (adjusted in results) {
    expect_identical(adjusted$parameters, converted$parameters)
    expect_identical(adjusted$bounds, converted$bounds)
    expect_true(all(adjusted$fit$opt$par >= adjusted$bounds$lower))
    expect_equal(adjusted$data$bias_adj_y[1:2], methot_taylor_ramp(converted)$b_y, tolerance = 0.05)
    # The result can be fitted and saved like any other.
    expect_no_error(small_bias_quiet(opal_fit(adjusted, check = FALSE)))
  }
  # Such a start is still an error in a first fit.
  expect_error(opal_build(opal_obj(converted$data, converted$parameters, converted$map,
                                   bounds = converted$bounds)), "outside the bounds")
})

test_that("adjustments that are all 0 are written, without the note on an absent vector", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  # Hardly any information on the initial deviations: SE above sigma_R.
  data$lf_switch <- data$wf_switch <- 0L
  data$cpue_data <- data$cpue_data[data$cpue_data$ts >= 19, ]
  data$cpue_data$se <- 0.5
  data$init_bias_adj_a <- NULL
  parameters <- inputs$parameters
  parameters$init_rdev_a <- rep(0, data$n_age)
  map <- inputs$map
  map$rdev_y <- map$init_rdev_a <- NULL
  fit <- small_bias_quiet(opal_fit(opal_obj(data, parameters, map), newton_steps = 5L))
  expect_identical(methot_taylor_ramp(fit)$b_a, numeric(data$n_age))
  notes <- 0L
  adjusted <- small_bias_quiet(withCallingHandlers(opal_bias_adjust(fit),
    opal_init_bias_adj_default = function(m) notes <<- notes + 1L))
  expect_identical(notes, 0L)
  expect_identical(adjusted$data$init_bias_adj_a, numeric(data$n_age))
  record <- adjusted$fit$diagnostics$bias_adjustment
  expect_identical(record$init_bias_adj_a, numeric(data$n_age))
  expect_null(record$previous$init_bias_adj_a)
  # A block that is not estimated keeps its absent vector where that is the same.
  map$init_rdev_a <- factor(rep(NA, data$n_age))
  fit <- small_bias_quiet(opal_fit(opal_obj(data, parameters, map), newton_steps = 5L))
  expect_null(small_bias_quiet(opal_bias_adjust(fit))$data$init_bias_adj_a)
})

test_that("a prior on the deviations that counts for nothing is no reason to refuse", {
  fit <- small_bias_fit(rec_free = c(TRUE, FALSE), rec = c(0, 0.1))
  expected <- methot_taylor_ramp(fit)
  index <- which(names(fit$parameters) == "rdev_y")
  with_prior <- function(lambda = NULL, lambdas = NULL) {
    data <- fit$data
    data$priors$rdev_y <- list(type = "normal", par1 = 0.1, par2 = 1, lambda = lambda, index = index)
    data$lambdas <- lambdas
    small_bias_quiet(opal_fit(opal_obj(data, fit$parameters, fit$map), newton_steps = 5L,
                              check = FALSE))
  }
  # Without weight: for the element, for all priors, or on the fixed step only,
  # where the prior is a constant.
  for (y in list(with_prior(0), with_prior(c(0, 0)), with_prior(c(0, 2)),
                 with_prior(1, list(prior = 0)),
                 with_prior(c(0, 2), list(prior_mapped_only = TRUE)))) {
    expect_equal(methot_taylor_ramp(y)$b_y, expected$b_y, tolerance = 1e-5)
    expect_no_error(small_bias_quiet(opal_bias_adjust(y)))
  }
  expect_no_error(methot_taylor_ramp(small_bias_quiet(opal_fit(
    opal_set_prior_lambda(with_prior(1), "rdev_y", 0), newton_steps = 5L))))
  for (y in list(with_prior(), with_prior(1), with_prior(c(0.1, 0)),
                 with_prior(1, list(prior = 0.1)),
                 with_prior(1, list(prior_mapped_only = TRUE)))) {
    expect_error(methot_taylor_ramp(y), class = "opal_bias_adjust_prior")
    expect_error(opal_bias_adjust(y), class = "opal_bias_adjust_prior")
  }
})
