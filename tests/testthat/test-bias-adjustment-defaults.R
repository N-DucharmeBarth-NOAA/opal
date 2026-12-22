# The refits of opal_bias_adjust() with its own settings, and the cases it
# refuses or reports (#359).

# The opakapaka quickstart fit with a bias adjustment of 1, computed once.
defaults_opaka <- function() {
  if (is.null(.opal_test_cache$defaults_opaka)) {
    inputs <- opaka_quickstart_inputs()
    data <- inputs$data
    data$bias_adj_y <- rep(1, data$n_year)
    data$init_bias_adj_a <- rep(1, data$n_age)
    .opal_test_cache$defaults_opaka <- suppressWarnings(suppressMessages(
      opal_fit(opal_obj(data, inputs$parameters, inputs$map), newton_steps = 5L)))
  }
  .opal_test_cache$defaults_opaka
}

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
  x <- defaults_opaka()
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
  x <- defaults_opaka()
  data <- x$data
  data$lambdas <- list(init_rec = 2)
  map <- x$map
  map$init_rdev_a <- factor(rep(NA, length(x$parameters$init_rdev_a)))
  y <- defaults_quiet(opal_fit(opal_update(x, data = data, map = map), newton_steps = 5L))
  expect_no_error(methot_taylor_ramp(y))
})

test_that("a deviation weakly active at a bound gets no SE, and the others keep theirs", {
  x <- defaults_opaka()
  par <- x$fit$opt$par
  free <- methot_taylor_ramp(x)
  position <- which(names(par) == "rdev_y")[20]
  bounds <- get_bounds(opal_rtmb(x), x$parameters)
  bounds$upper[position] <- par[[position]]
  # The start has to be inside the bounds.
  parameters <- x$parameters
  parameters$rdev_y[20] <- par[[position]]
  y <- defaults_quiet(opal_obj(x$data, parameters, x$map, bounds = bounds))
  y <- defaults_quiet(opal_attach_fit(y, x$fit$opt))
  mt <- methot_taylor_ramp(y)
  expect_identical(mt$at_bound$rdev_y, 20L)
  expect_identical(mt$se_y[20], NA_real_)
  expect_identical(mt$b_y[20], 0)
  # Not strictly active, so it stays in the Hessian.
  expect_equal(mt$se_y[-20], free$se_y[-20], tolerance = 1e-8)
})

test_that("opal_setup() is silent for a ramp with a maximum of 1", {
  cfg <- setup_legacy_config("opakapaka")
  n <- sum(cfg$parameters$parameter == "recruitment_bias_adjustment")
  ramp <- get_bias_adj_vector(seq_len(n), TRUE, c(-5, 20, 60, n), 1)
  expect_true(any(ramp == 1) && any(ramp < 1))
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- ramp
  expect_no_message(suppressWarnings(opal_setup(cfg)),
                    class = "opal_setup_bias_adjustment")
})
