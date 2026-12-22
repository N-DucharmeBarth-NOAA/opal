# Spec tests for #359: the setup message and the warning of random-effect and
# MCMC fits.

quiet <- function(expr) suppressMessages(suppressWarnings(expr))
quiet_messages <- function(expr) suppressMessages(expr)

# The small synthetic model (2 recruitment and 5 initial deviations, all
# estimated) with chosen bias adjustments (`init_b` NULL: no vector). `fix_rec`
# and `fix_init` are positions fixed by the map.
bias_obj <- function(b = 1, init_b = 1, random = character(), fix_rec = integer(),
                     fix_init = integer()) {
  x <- small_opal_object()
  d <- x$data
  d$bias_adj_y <- rep(b, length.out = 2L)
  d$init_bias_adj_a <- if (is.null(init_b)) NULL else rep(init_b, length.out = d$n_age)
  p <- x$parameters
  p$init_rdev_a <- rep(0, d$n_age)
  level <- function(n, fix) {
    out <- seq_len(n)
    out[fix] <- NA
    factor(out)
  }
  map <- x$map
  map$rdev_y <- level(2L, fix_rec)
  map$init_rdev_a <- level(d$n_age, fix_init)
  quiet(opal_obj(d, p, map, random = random))
}

below_one <- function(expr) spec359_raised(expr, "bias_adjust_below_one")

sample_once <- function(x) {
  opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE, chains = 2L)
}

test_that("a random-effect fit with b below 1 warns once per call, values unchanged", {
  x <- bias_obj(b = 0.8, random = "rdev_y")
  for (call in 1:2) {
    run <- spec359_conditions(spec359_start(x))
    hit <- Filter(function(c) inherits(c, "opal_bias_adjust_below_one"), run$conditions)
    expect_length(hit, 1L)
    expect_s3_class(hit[[1L]], "warning")
    expect_match(conditionMessage(hit[[1L]]), "bias_adj_y")
    expect_identical(run$value$data, x$data)
  }
})

test_that("penalised initial deviations in a random-effect fit do not count", {
  for (init_b in list(NULL, 0.5)) {
    x <- bias_obj(init_b = init_b, random = "rdev_y")
    expect_length(below_one(spec359_start(x)), 0L)
  }
})

test_that("opal_mcmc() warns once for any sampled deviation with b below 1", {
  cases <- list(
    recruitment = bias_obj(b = 0.8),
    initial = bias_obj(init_b = 0.5),
    absent_initial = bias_obj(init_b = NULL))
  for (name in names(cases)) {
    x <- cases[[name]]
    run <- spec359_conditions(sample_once(x))
    hit <- Filter(function(c) inherits(c, "opal_bias_adjust_below_one"), run$conditions)
    expect_length(hit, 1L)
    expect_identical(run$value$data, x$data, info = name)
    expect_false(is.null(run$value$mcmc), info = name)
  }
})

test_that("opal_mcmc() is silent with b = 1, or when the low b is only on fixed deviations", {
  expect_length(below_one(sample_once(bias_obj())), 0L)
  expect_length(below_one(sample_once(bias_obj(init_b = NULL, fix_init = 1:5))), 0L)
})

# The bundled models -------------------------------------------------------------

# Three recruitment deviations only: taping 75 random effects takes too long.
test_that("a random-effect opakapaka fit warns once", {
  inputs <- opaka_inputs()
  map <- inputs$map
  level <- rep(NA, 75L)
  level[73:75] <- 1:3
  map$rdev_y <- factor(level)
  x <- quiet(opal_obj(inputs$data, inputs$parameters, map, random = "rdev_y"))
  run <- spec359_conditions(spec359_start(x))
  hit <- Filter(function(c) inherits(c, "opal_bias_adjust_below_one"), run$conditions)
  expect_length(hit, 1L)
  expect_identical(run$value$data$bias_adj_y, inputs$data$bias_adj_y)
})

test_that("opal_mcmc() warns once for the bundled opakapaka ramp", {
  inputs <- opaka_inputs()
  x <- quiet(opal_obj(inputs$data, inputs$parameters, inputs$map))
  expect_length(below_one(sample_once(x)), 1L)
})

test_that("opal_mcmc() warns for the bundled io_yft ramp", {
  # Building io_yft is slow, so the call stops at the warning.
  y <- quiet(opal_obj(io_yft_data, io_yft_parameters, io_yft_map))
  no_sampling <- function(obj, ...) stop("no sampling")
  hit <- tryCatch(quiet_messages(opal_mcmc(y, sampler = no_sampling, check = FALSE)),
                  opal_bias_adjust_below_one = identity)
  expect_s3_class(hit, "opal_bias_adjust_below_one")
  expect_s3_class(hit, "warning")
})

# The setup message ------------------------------------------------------------

opaka_cfg <- function() setup_legacy_config("opakapaka")

one <- function(cfg, parameter = "recruitment_bias_adjustment") {
  cfg$parameters$init[cfg$parameters$parameter == parameter] <- 1
  cfg
}

setup_said <- function(cfg) spec359_raised(opal_setup(cfg), "setup_bias_adjustment")

test_that("opal_setup() says once that penalised deviations with b = 1 overstate B0", {
  cfg <- one(opaka_cfg())
  run <- spec359_conditions(opal_setup(cfg))
  hit <- Filter(function(c) inherits(c, "opal_setup_bias_adjustment"), run$conditions)
  expect_length(hit, 1L)
  expect_s3_class(hit[[1L]], "message")
  expect_match(conditionMessage(hit[[1L]]), "opal_bias_adjust")
  expect_match(conditionMessage(hit[[1L]]), "B0")
  expect_identical(sum(run$value$messages$id %in% "setup_bias_adjustment"), 1L)
  expect_true(all(run$value$inputs$data$bias_adj_y == 1))
})

test_that("initial deviations with b = 1 are enough for the message", {
  cfg <- one(opaka_cfg(), "initial_bias_adjustment")
  expect_message(suppressWarnings(opal_setup(cfg)),
                 class = "opal_setup_bias_adjustment")
})

test_that("opal_setup() is silent without b = 1, and for random or fixed deviations", {
  # The model's own ramp is below 1 everywhere.
  expect_length(setup_said(opaka_cfg()), 0L)
  dev <- c("recruitment_deviation", "initial_deviation")
  cfg <- one(one(opaka_cfg()), "initial_bias_adjustment")
  fixed <- cfg
  fixed$parameters$estimate[fixed$parameters$parameter %in% dev] <- FALSE
  expect_length(setup_said(fixed), 0L)
  random <- cfg
  random$parameters$random[random$parameters$parameter %in% dev] <- TRUE
  expect_length(setup_said(random), 0L)
})

test_that("a configured fit does not repeat the setup message", {
  x <- quiet(opal_obj(opal_setup(one(opaka_cfg()))))
  expect_length(spec359_raised(spec359_start(x), "setup_bias_adjustment"), 0L)
})
