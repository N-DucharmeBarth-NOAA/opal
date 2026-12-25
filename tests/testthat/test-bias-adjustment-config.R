# The bias adjustment in a configuration: the opal_setup() message, and the
# adjusted values carried back (#359).

defaults_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("opal_setup() is silent for a ramp with a maximum of 1", {
  cfg <- setup_legacy_config("opakapaka")
  n <- sum(cfg$parameters$parameter == "recruitment_bias_adjustment")
  ramp <- get_bias_adj_vector(seq_len(n), TRUE, c(-5, 20, 60, n), 1)
  expect_true(any(ramp == 1) && any(ramp < 1))
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- ramp
  expect_no_message(suppressWarnings(opal_setup(cfg)),
                    class = "opal_setup_bias_adjustment")
})

test_that("opal_setup() does not advise opal_bias_adjust() where it would refuse", {
  cfg <- setup_legacy_config("opakapaka")
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 1
  said <- function(cfg) {
    found <- 0L
    withCallingHandlers(suppressWarnings(opal_setup(cfg)), message = function(m) {
      if (inherits(m, "opal_setup_bias_adjustment")) found <<- found + 1L
      invokeRestart("muffleMessage")
    })
    found
  }
  expect_identical(said(cfg), 1L)
  for (other in list(weights(cfg, "recruitment", lambda = 0),
                     weights(cfg, "recruitment", lambda = 2),
                     priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 1))) {
    expect_identical(said(other), 0L)
  }
  # A prior without weight does not count.
  expect_identical(said(priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0,
                               par2 = 1, lambda = 0)), 1L)
  expect_identical(said(weights(priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0,
                                       par2 = 1), "prior", lambda = 0)), 1L)
  # And not for a b above 1, which is not "a bias adjustment of 1".
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 2
  expect_identical(said(cfg), 0L)
})

test_that("the sequence of ?opal_bias_adjust carries the values into the configuration", {
  cfg <- parameter_values(setup_legacy_config("opakapaka"), "recruitment_bias_adjustment",
                          init = 1)
  fit <- defaults_quiet(opal_fit(opal_obj(opal_setup(cfg)), newton_steps = 5L))
  adjusted <- defaults_quiet(opal_bias_adjust(fit, max_refits = 1))
  defaults_quiet({
    cfg <- init_from(cfg, adjusted)
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment",
                            init = adjusted$data$bias_adj_y)
    cfg <- parameter_values(cfg, "initial_bias_adjustment",
                            init = adjusted$data$init_bias_adj_a)
    rebuilt <- opal_obj(opal_setup(cfg))
  })
  object <- opal_rtmb(defaults_quiet(opal_build(rebuilt)))
  expect_equal(object$fn(object$par), adjusted$fit$opt$objective, tolerance = 1e-8)
})

test_that("opal_setup() is silent when another parameter is random", {
  cfg <- setup_legacy_config("opakapaka")
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 1
  row <- cfg$parameters$parameter == "catchability"
  expect_true(any(row))
  cfg$parameters$random[row] <- TRUE
  setup <- NULL
  expect_no_message(suppressWarnings(setup <- opal_setup(cfg)),
                    class = "opal_setup_bias_adjustment")
  expect_true("log_cpue_q" %in% setup$inputs$random)
})
