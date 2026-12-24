# Spec tests of #358: an absent `init_bias_adj_a` stays 0 everywhere, the same
# as supplied zeros; opal_check() says so when initial deviations are estimated.
# Written from the issue, the accepted design and the user's ruling only.
# The message's cases for fixed-effect fits are in test-initial-devs.R.

spec358_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

spec358_initial <- function(init_rdev_a = NULL, ...) {
  get_initial_numbers(B0 = 1000, h = 0.8, M_a = rep(0.2, 5),
                      spawning_potential_a = c(0, 0, 10, 20, 30),
                      init_rdev_a = init_rdev_a, sigma_r = 0.5, ...)
}

# opakapaka (all 44 initial deviations estimated) with `data$init_bias_adj_a`
# set to `vector`; NULL removes it.
spec358_opaka_data <- function(vector = NULL, data = opaka_inputs()$data) {
  data$init_bias_adj_a <- vector
  data
}

spec358_opaka <- function(vector = NULL, parameters = opaka_inputs()$parameters,
                          map = opaka_inputs()$map) {
  spec358_quiet(opal_obj(spec358_opaka_data(vector), parameters, map))
}

spec358_eval <- function(x) {
  object <- spec358_quiet(opal_rtmb(opal_build(x)))
  list(value = as.numeric(object$fn(object$par)), report = object$report())
}

spec358_expect_same <- function(a, b) {
  expect_equal(a$value, b$value, tolerance = 1e-10)
  expect_equal(a$report$number_ysa, b$report$number_ysa, tolerance = 1e-10)
}

# The small synthetic model with estimated initial deviations.
spec358_small <- function(vector = NULL, deviations = TRUE, free = TRUE,
                          random = character()) {
  data <- make_opal_fit_data()
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  data$init_bias_adj_a <- vector
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  if (deviations) parameters$init_rdev_a <- rep(0, data$n_age)
  map <- make_opal_fit_map(parameters)
  if (deviations) {
    map$init_rdev_a <- if (free) factor(seq_len(data$n_age)) else
      factor(rep(NA, data$n_age))
  }
  if ("init_rdev_a" %in% random) map$init_rdev_a <- NULL
  opal_obj(data, parameters, map, random = random)
}

# opal_check() with its messages of class opal_init_bias_adj_default.
spec358_check <- function(x) {
  said <- character()
  checked <- withCallingHandlers(
    spec358_quiet_warnings(opal_check(x)),
    message = function(m) {
      if (inherits(m, "opal_init_bias_adj_default")) {
        said <<- c(said, conditionMessage(m))
      }
      invokeRestart("muffleMessage")
    })
  record <- checked$validation$fit
  list(passes = record$passes, error = record$error, said = length(said) > 0L,
       text = said)
}

spec358_quiet_warnings <- function(expr) suppressWarnings(expr)

spec358_fit <- function(x) spec358_quiet(opal_fit(x, check = FALSE))

test_that("get_initial_numbers() takes an absent init_bias_adj_a as 0 (#358)", {
  dev <- c(0.1, -0.2, 0.5, 0, 0.3)
  absent <- spec358_initial(dev)
  expect_equal(absent, spec358_initial(dev, init_bias_adj_a = rep(0, 5)))
  base <- spec358_initial()
  expect_equal(absent$Ninit, base$Ninit * exp(dev))
  expect_equal(absent$Ninit0, base$Ninit0 * exp(dev))
  expect_equal(absent$R0, base$R0)
})

# opakapaka with `parameters$init_rdev_a` at nonzero values and the elements
# `free` of it estimated.
spec358_mapped <- function(vector, free) {
  inputs <- opaka_inputs()
  n_age <- inputs$data$n_age
  parameters <- inputs$parameters
  parameters$log_sigma_r <- log(0.8)
  parameters$init_rdev_a <- seq(-0.5, 0.5, length.out = n_age)
  map <- inputs$map
  levels <- rep(NA_integer_, n_age)
  levels[free] <- seq_along(free)
  map$init_rdev_a <- factor(levels)
  spec358_opaka(vector, parameters, map)
}

test_that("a supplied map, partly or wholly fixed, takes it as zeros (#358)", {
  n_age <- opaka_inputs()$data$n_age
  for (free in list(1:10, integer())) {
    spec358_expect_same(spec358_eval(spec358_mapped(NULL, free)),
                        spec358_eval(spec358_mapped(rep(0, n_age), free)))
  }
})

test_that("opal_model() itself takes it as zeros, simulation included (#358)", {
  n_age <- opaka_inputs()$data$n_age
  direct <- function(vector) {
    object <- opaka_obj(data = spec358_opaka_data(vector))
    set.seed(42)
    list(value = as.numeric(object$fn(object$par)), sim = object$simulate())
  }
  absent <- direct(NULL)
  zeros <- direct(rep(0, n_age))
  expect_equal(absent$value, zeros$value, tolerance = 1e-10)
  expect_equal(absent$sim$cpue_log_obs, zeros$sim$cpue_log_obs, tolerance = 1e-10)
  expect_equal(absent$sim$lf_obs_flat, zeros$sim$lf_obs_flat, tolerance = 1e-10)
})

test_that("random init_rdev_a takes an absent init_bias_adj_a as zeros (#358)", {
  evaluate <- function(vector) {
    spec358_eval(spec358_small(vector, random = "init_rdev_a"))$value
  }
  expect_equal(evaluate(NULL), evaluate(rep(0, 5)), tolerance = 1e-10)
})

test_that("removing init_bias_adj_a with opal_update() gives zeros (#358)", {
  n_age <- opaka_inputs()$data$n_age
  built <- spec358_quiet(opal_build(spec358_opaka(opaka_inputs()$data$init_bias_adj_a)))
  updated <- spec358_quiet(opal_update(built, data = spec358_opaka_data()))
  spec358_expect_same(spec358_eval(updated),
                      spec358_eval(spec358_opaka(rep(0, n_age))))
})

test_that("opal_check() signals it for random initial deviations too (#358)", {
  absent <- spec358_check(spec358_fit(spec358_small(random = "init_rdev_a")))
  given <- spec358_check(spec358_fit(spec358_small(rep(0, 5), random = "init_rdev_a")))
  expect_true(absent$said)
  expect_false(given$said)
  expect_identical(absent$passes, given$passes)
})
