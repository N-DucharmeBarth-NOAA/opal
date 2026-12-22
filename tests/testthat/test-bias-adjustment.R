# Recruitment bias adjustment by estimation mode (#359).

# The opakapaka quickstart fit, penalised recruitment deviations, computed once.
bias_opaka <- function() {
  if (is.null(.opal_test_cache$bias_opaka)) {
    inputs <- opaka_quickstart_inputs()
    .opal_test_cache$bias_opaka <- suppressWarnings(suppressMessages(
      opal_fit(opal_obj(inputs$data, inputs$parameters, inputs$map), newton_steps = 3L)))
  }
  .opal_test_cache$bias_opaka
}

# The warnings of one class raised by `code`.
bias_warnings <- function(code, class = "opal_bias_adjust_below_one") {
  found <- list()
  withCallingHandlers(code, warning = function(w) {
    if (inherits(w, class)) found[[length(found) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  found
}

test_that("methot_taylor_ramp() is 1 - SE^2 / sigma_r^2 from the inverse Hessian", {
  x <- bias_opaka()
  obj <- opal_rtmb(x, fresh = TRUE)
  se <- sqrt(diag(solve(obj$he(x$fit$opt$par))))
  names(se) <- names(x$fit$opt$par)
  sigma_r <- exp(x$parameters$log_sigma_r)
  mt <- methot_taylor_ramp(x)
  expect_identical(mt$sigma_r, sigma_r)
  expect_equal(mt$se_y, unname(se[names(se) == "rdev_y"]), tolerance = 1e-8)
  expect_equal(mt$b_y, pmin(pmax(1 - mt$se_y^2 / sigma_r^2, 0), 1), tolerance = 1e-10)
  expect_equal(mt$b_a, pmin(pmax(1 - unname(se[names(se) == "init_rdev_a"])^2 / sigma_r^2, 0), 1),
               tolerance = 1e-8)
  expect_equal(mt$ramp_y, get_bias_adj_vector(seq_along(mt$b_y), TRUE, mt$ramp$bias_years,
                                             mt$ramp$max_bias_adj))
  expect_equal(mt$rmse, sqrt(mean((mt$ramp_y - mt$b_y)^2)))
  # Better than the best flat line, so the breakpoints are doing something.
  expect_lt(mt$rmse, stats::sd(mt$b_y))
  expect_null(mt$note)
})

test_that("the ramp fit recovers a five-parameter ramp", {
  truth <- get_bias_adj_vector(1:60, TRUE, c(5, 25, 45, 55), 0.8)
  fitted <- opal:::.opal_fit_bias_ramp(truth, 1:60, 60L)
  expect_equal(fitted$values, truth, tolerance = 1e-3)
  expect_equal(fitted$ramp$max_bias_adj, 0.8, tolerance = 1e-3)
})

test_that("a deviation fixed by the map gets b = 0", {
  inputs <- opaka_quickstart_inputs()
  map <- inputs$map
  map$rdev_y <- factor(c(seq_len(length(inputs$parameters$rdev_y) - 1L), NA))
  x <- suppressWarnings(suppressMessages(
    opal_fit(opal_obj(inputs$data, inputs$parameters, map), newton_steps = 3L, check = FALSE)))
  mt <- methot_taylor_ramp(x)
  n <- length(mt$b_y)
  expect_identical(mt$b_y[n], 0)
  expect_true(is.na(mt$se_y[n]))
  expect_identical(mt$ramp_y[n], 0)
  expect_true(all(mt$b_y[-n] > 0))
})

test_that("opal_bias_adjust() sets the values, refits and records how", {
  x <- bias_opaka()
  mt <- methot_taylor_ramp(x)
  before <- x$data
  y <- suppressMessages(opal_bias_adjust(x, max_refits = 1, newton_steps = 3L))
  expect_identical(x$data, before)
  expect_identical(y$data$bias_adj_y, mt$b_y)
  expect_identical(y$data$init_bias_adj_a, mt$b_a)
  expect_identical(y$map, x$map)
  expect_identical(y$parameters, x$parameters)
  expect_true(y$validation$fit$passes)
  record <- y$fit$diagnostics$bias_adjustment
  expect_identical(record$form, "values")
  expect_identical(record$previous$bias_adj_y, before$bias_adj_y)
  expect_identical(record$first$objective, x$fit$opt$objective)
  expect_equal(record$first$B0, opal_report(x)$B0)
  expect_identical(record$n_refits, 1L)
  expect_false(record$tolerance_met)
  # One refit is close to, but not at, the fixed point; a second call is closer.
  expect_gt(record$max_change, 0)
  expect_lt(record$max_change, 0.05)
  z <- suppressMessages(opal_bias_adjust(y, max_refits = 1, newton_steps = 3L))
  expect_lt(z$fit$diagnostics$bias_adjustment$max_change, record$max_change / 5)
  # The record survives saving and reading.
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  opal_save(y, path)
  expect_identical(opal_read(path)$fit$diagnostics$bias_adjustment, record)
})

test_that("form = \"ramp\" uses the ramp, and keeps the phases", {
  x <- bias_opaka()
  x <- opal_update(x, phases = list(rdev_y = rep(2, length(x$parameters$rdev_y)),
                                    init_rdev_a = rep(2, length(x$parameters$init_rdev_a))))
  mt <- methot_taylor_ramp(x)
  y <- suppressMessages(opal_bias_adjust(x, "ramp", max_refits = 1, newton_steps = 3L))
  expect_identical(y$data$bias_adj_y, mt$ramp_y)
  expect_identical(y$data$init_bias_adj_a, mt$b_a)
  expect_identical(y$phases, x$phases)
  expect_null(y$fit$diagnostics$optimisation$phases)
  expect_identical(y$fit$diagnostics$bias_adjustment$ramp, mt$ramp)
  expect_lt(y$fit$diagnostics$bias_adjustment$max_change, 0.05)
})

test_that("opal_bias_adjust() refits until the adjustment settles", {
  x <- bias_opaka()
  # No message: a single refit asks for no tolerance.
  expect_no_message(opal_bias_adjust(x, max_refits = 1, newton_steps = 3L),
                    class = "opal_bias_adjust_tolerance")
  y <- opal_bias_adjust(x, newton_steps = 3L, tolerance = 1e-4)
  record <- y$fit$diagnostics$bias_adjustment
  expect_gt(record$n_refits, 1L)
  expect_lte(record$max_change, 1e-4)
  expect_true(record$tolerance_met)
  expect_identical(y$data$bias_adj_y, record$bias_adj_y)
  # The values of the last refit's input are those its Hessian would give again.
  expect_equal(methot_taylor_ramp(y)$b_y, record$bias_adj_y, tolerance = 1e-3)
  expect_message(z <- opal_bias_adjust(x, max_refits = 2, tolerance = 0, newton_steps = 3L),
                 class = "opal_bias_adjust_tolerance")
  expect_identical(z$fit$diagnostics$bias_adjustment$n_refits, 2L)
  expect_false(z$fit$diagnostics$bias_adjustment$tolerance_met)
  expect_error(opal_bias_adjust(x, max_refits = 0), class = "opal_bias_adjust_argument")
  expect_error(opal_bias_adjust(x, tolerance = -1), class = "opal_bias_adjust_argument")
})

test_that("an argument that is not a fit, and a bad option, are errors", {
  inputs <- opaka_quickstart_inputs()
  unfitted <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  expect_error(methot_taylor_ramp(unfitted), class = "opal_bias_adjust_argument")
  expect_error(opal_bias_adjust(1), class = "opal_bias_adjust_argument")
  x <- bias_opaka()
  expect_error(opal_bias_adjust(x, "both"), class = "opal_fn_option")
  expect_error(opal_bias_adjust(x, start = x$fit$opt$par), class = "opal_bias_adjust_argument")
})

test_that("a fit with random effects, or with no deviations, is refused", {
  random <- suppressWarnings(suppressMessages(opal_fit(small_opal_object(TRUE), check = FALSE)))
  expect_error(methot_taylor_ramp(random), class = "opal_bias_adjust_random")
  expect_error(opal_bias_adjust(random), class = "opal_bias_adjust_random")
  none <- small_opal_object(FALSE)
  none <- opal_update(none, map = utils::modifyList(
    none$map, list(rdev_y = factor(rep(NA, length(none$parameters$rdev_y))))))
  none <- suppressWarnings(suppressMessages(opal_fit(none, check = FALSE)))
  expect_error(methot_taylor_ramp(none), class = "opal_bias_adjust_no_deviations")
})

test_that("a fit that has not converged is refused", {
  inputs <- opaka_quickstart_inputs()
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  obj <- opal_rtmb(x)
  opt <- list(par = obj$par, objective = obj$fn(obj$par), convergence = 0L)
  x <- opal_attach_fit(x, opt, check = FALSE)
  expect_error(methot_taylor_ramp(x), class = "opal_bias_adjust_not_converged")
  expect_error(opal_bias_adjust(x), class = "opal_bias_adjust_not_converged")
})

test_that("a Hessian that is not positive definite is an error", {
  x <- bias_opaka()
  testthat::local_mocked_bindings(
    .opal_hessian_pd = function(hessian) list(positive = FALSE, method = "none"),
    .package = "opal")
  expect_error(methot_taylor_ramp(x), class = "opal_bias_adjust_hessian")
})

test_that("parameters at bounds: left out of the SEs; a deviation there gets 0", {
  x <- bias_opaka()
  par <- x$fit$opt$par
  lower <- x$bounds$lower
  upper <- x$bounds$upper
  # Hold the largest recruitment deviation and log_B0 below their optimum.
  k <- which(names(par) == "rdev_y")[which.max(par[names(par) == "rdev_y"])]
  upper[k] <- par[k] - 0.1
  upper["log_B0"] <- par["log_B0"] - 0.05
  start <- pmin(pmax(par, lower), upper)
  step <- unname(k - which(names(par) == "rdev_y")[1] + 1L)
  parameters <- x$fit$parameters
  parameters$rdev_y[step] <- upper[k]
  parameters$log_B0 <- unname(upper["log_B0"])
  y <- opal_update(x, parameters = parameters, bounds = list(lower = lower, upper = upper))
  y <- suppressWarnings(suppressMessages(opal_fit(y, start = start, n_passes = 4L)))
  # Polish the free parameters so the fit is inside the tolerance.
  expect_true(y$validation$fit$passes)
  expect_true("log_B0" %in% y$validation$fit$metrics$at_bounds$parameter)
  mt <- methot_taylor_ramp(y)
  expect_identical(mt$at_bound$rdev_y, step)
  expect_true(is.na(mt$se_y[step]))
  expect_identical(mt$b_y[step], 0)
  expect_identical(mt$ramp_y[step], 0)
  expect_type(mt$note, "character")
  # The SEs are those of the Hessian without the parameters held at bounds.
  obj <- opal_rtmb(y, fresh = TRUE)
  gradient <- as.vector(obj$gr(y$fit$opt$par))
  keep <- !(y$fit$opt$par >= upper - 1e-6 & abs(gradient) > 1e-3)
  se <- sqrt(diag(solve(obj$he(y$fit$opt$par)[keep, keep])))
  expect_equal(mt$se_y[-step], unname(se[names(y$fit$opt$par)[keep] == "rdev_y"]),
               tolerance = 1e-8)
})

test_that("opal_setup() says once that penalised deviations with b = 1 overstate B0", {
  inputs <- opaka_quickstart_inputs()
  calendar <- list(first_year = 1949, dt = 1)
  setup_messages <- function(data, random = FALSE) {
    cfg <- suppressMessages(suppressWarnings(
      opal_from_legacy(data, calendar, inputs$parameters, inputs$map)))
    if (random) {
      cfg$parameters$random[cfg$parameters$parameter %in%
                              c("recruitment_deviation", "initial_deviation")] <- TRUE
    }
    setup <- setup_quiet(cfg)
    sum(setup$messages$id %in% "setup_bias_adjustment")
  }
  ones <- inputs$data
  ones$bias_adj_y <- rep(1, ones$n_year)
  ones$init_bias_adj_a <- rep(1, ones$n_age)
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(ones, calendar, inputs$parameters, inputs$map)))
  expect_message(suppressWarnings(opal_setup(cfg)), class = "opal_setup_bias_adjustment")
  expect_identical(setup_messages(ones), 1L)
  expect_identical(setup_messages(inputs$data), 0L)
  expect_identical(setup_messages(ones, random = TRUE), 0L)
})

test_that("a random-effect fit warns once that b below 1 needs to be 1", {
  x <- small_opal_object(TRUE)
  data <- x$data
  data$bias_adj_y <- rep(0.5, data$n_year)
  low <- opal_update(x, data = data)
  expect_length(bias_warnings(opal_fit(low, check = FALSE)), 1L)
  data$bias_adj_y <- rep(1, data$n_year)
  expect_length(bias_warnings(opal_fit(opal_update(x, data = data), check = FALSE)), 0L)
  # The same values in a penalised fit need no warning.
  penalised <- opal_update(low, random = character(), bounds = NULL)
  expect_length(bias_warnings(opal_fit(penalised, check = FALSE)), 0L)
  # Once for all starts of a multistart, and not once more in its table.
  starts <- list(a = opal_rtmb(low)$par, b = opal_rtmb(low)$par)
  result <- NULL
  expect_length(bias_warnings(result <- opal_multistart(low, starts, check = FALSE)), 1L)
  expect_false(any(grepl("Bias adjustment", result$table$warning)))
})

test_that("a deviation the map fixes does not count", {
  x <- small_opal_object(TRUE)
  data <- x$data
  data$bias_adj_y <- c(1, 0.5)
  map <- x$map
  map$rdev_y <- factor(c(1, NA))
  x <- opal_update(x, data = data, map = map)
  expect_length(bias_warnings(opal_fit(x, check = FALSE)), 0L)
})

test_that("initial deviations without the vector have b = 0 and warn", {
  x <- small_opal_object(FALSE)
  parameters <- x$parameters
  parameters$init_rdev_a <- rep(0, x$data$n_age)
  map <- x$map
  map$init_rdev_a <- factor(seq_len(x$data$n_age))
  x <- opal_obj(x$data, parameters, map, random = "init_rdev_a", bounds = x$bounds)
  # The note of opal_check() about the absent vector is not repeated.
  testthat::local_mocked_bindings(
    .opal_run_check = function(x, scope, args) {
      message(structure(class = c("opal_init_bias_adj_default", "message", "condition"),
                        list(message = "note\n", call = NULL)))
      x
    }, .package = "opal")
  notes <- 0L
  warnings <- bias_warnings(withCallingHandlers(
    opal_fit(x), opal_init_bias_adj_default = function(m) notes <<- notes + 1L))
  expect_length(warnings, 1L)
  expect_identical(notes, 0L)
})

test_that("opal_mcmc() warns once for any sampled deviation with b below 1", {
  x <- small_opal_object(FALSE)
  data <- x$data
  data$bias_adj_y <- rep(0.5, data$n_year)
  map <- x$map
  map$rdev_y <- NULL
  x <- opal_update(x, data = data, map = map, bounds = NULL)
  expect_length(bias_warnings(opal_mcmc(x, mock_opal_sampler, check = FALSE, chains = 2L)), 1L)
  data$bias_adj_y <- rep(1, data$n_year)
  x <- opal_update(x, data = data)
  expect_length(bias_warnings(opal_mcmc(x, mock_opal_sampler, check = FALSE, chains = 2L)), 0L)
})
