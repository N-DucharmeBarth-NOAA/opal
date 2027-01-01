# Recruitment deviations that are shared, fixed or one per year (#361, #373): simulate() and
# init_from(). The map itself is in test-deviation-map.R.

yearly_object <- function(...) s301_attach(deviation_config(years = TRUE, ...))

# simulate() ---------------------------------------------------------------------------------

draws_of <- function(e, n = 200L, start = e$parameters) {
  e$random <- "rdev_est"
  obj <- .opal_engine_object(e, .opal_engine_objective, start, silent = TRUE)
  set.seed(361)
  t(vapply(seq_len(n), function(i) suppressWarnings(obj$simulate())$rdev_est,
           numeric(length(start$rdev_est))))
}

test_that("simulate() draws a shared deviation once, with the SD of the density", {
  skip_on_cran()
  z <- draws_of(deviation_inputs(edit = tied_end))
  expect_identical(z[, 18], z[, 19])
  expect_identical(z[, 18], z[, 20])
  expect_identical(unique(z[, 2]), 0.7)
  expect_identical(unique(z[, 3]), 0)
  # Five standard errors of a standard deviation.
  sd_is <- function(x, sd) expect_lt(abs(stats::sd(x) / sd - 1), 5 / sqrt(2 * length(x)))
  sd_is(z[, c(1, 4:18)], 0.6)
  sd_is(z[, 18], 0.6)
  # Neighbours are not shared.
  expect_lt(abs(stats::cor(z[, 17], z[, 18])), 0.4)
  # Each step counts under the legacy preset: SD sigma_r / sqrt(3).
  z <- draws_of(deviation_inputs(edit = tied_end, preset = "legacy"))
  sd_is(z[, 18], 0.6 / sqrt(3))
  sd_is(z[, c(1, 4:17)], 0.6)
  expect_identical(z[, 18], z[, 20])
  # A weight of 4 halves it.
  z <- draws_of(deviation_inputs(edit = function(cfg) {
    weights(tied_end(cfg), "recruitment", lambda = 4)
  }))
  sd_is(z[, 18], 0.3)
})

test_that("simulate() draws from the prior of the deviations where that is their density", {
  cfg <- deviation_config(function(cfg) {
    cfg <- weights(deviation_share(cfg, 18:20), "recruitment", lambda = 0)
    cfg <- priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0.1, par2 = 0.3)
    cfg$parameters$random[deviation_rows(cfg)] <- TRUE
    cfg
  })
  obj <- opal_rtmb(s301_object(cfg))
  set.seed(5)
  z <- t(vapply(1:200, function(i) suppressWarnings(obj$simulate())$rdev_est, numeric(20)))
  expect_equal(z[, 18], z[, 20])
  # 3,600 draws: the standard error of the mean is 0.005.
  expect_lt(abs(mean(z[, 1:18]) - 0.1), 0.02)
  expect_lt(abs(stats::sd(z[, 1:18]) - 0.3), 0.02)
  # The legacy preset counts the prior of each of the three steps: one density, 0.3 / sqrt(3).
  cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
  obj <- opal_rtmb(s301_object(cfg))
  z <- t(vapply(1:200, function(i) suppressWarnings(obj$simulate())$rdev_est, numeric(20)))
  expect_lt(abs(mean(z[, 18]) - 0.1), 0.04)
  expect_lt(abs(stats::sd(z[, 18]) - 0.3 / sqrt(3)), 0.03)
  expect_lt(abs(stats::sd(z[, 1:17]) - 0.3), 0.02)
})

test_that("simulate() draws from the joint density of the deviations and their normal prior", {
  drawn <- function(edit, preset = "default", n = 100) {
    obj <- opal_rtmb(s301_object(deviation_config(function(cfg) {
      cfg <- edit(cfg)
      cfg$parameters$random[deviation_rows(cfg)] <- TRUE
      cfg
    }, preset = preset)))
    set.seed(8)
    t(vapply(seq_len(n), function(i) suppressWarnings(obj$simulate())$rdev_est, numeric(20)))
  }
  prior <- function(cfg, ...) {
    priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0.1, par2 = 0.3, ...)
  }
  # Precisions 1 / 0.36 and 1 / 0.09 with weight 1, and half the first with 0.5.
  # The default preset refuses such a model.
  for (lambda in c(1, 0.5)) {
    z <- drawn(function(cfg) prior(weights(cfg, "recruitment", lambda = lambda)), "legacy")
    total <- lambda / 0.36 + 1 / 0.09
    expect_lt(abs(mean(z) - 0.1 / 0.09 / total), 0.02)
    expect_lt(abs(stats::sd(z) - 1 / sqrt(total)), 0.02)
  }
  # A prior of some: the others have the SD sigma_r.
  z <- drawn(function(cfg) prior(cfg, index = 1:10), "legacy")
  expect_lt(abs(stats::sd(z[, 1:10]) - 1 / sqrt(1 / 0.36 + 1 / 0.09)), 0.03)
  expect_lt(abs(stats::sd(z[, 11:20]) - 0.6), 0.03)
  # One that is fixed keeps its value, and its prior, of any form, does not count.
  held <- function(cfg) {
    cfg <- prior(weights(cfg, "recruitment", lambda = 0))
    cfg <- priors(cfg, "recruitment_deviation", index = 1, prior = "student", par1 = 0, par2 = 1)
    parameter_values(cfg, "recruitment_deviation", index = 1, init = 0.7, estimate = FALSE)
  }
  for (preset in c("default", "legacy")) {
    z <- drawn(held, preset)
    expect_equal(z[, 1], rep(0.7, 100))
    expect_lt(abs(stats::sd(z[, -1]) - 0.3), 0.02)
  }
  # No warning on the weight of 0: every one that is drawn has its prior.
  cfg <- deviation_config(held, preset = "legacy")
  cfg$parameters$random[deviation_rows(cfg)] <- TRUE
  said <- s301_conditions(opal_rtmb(s301_object(cfg))$simulate())
  expect_length(grep("without their weight", said$text), 0L)
  expect_error(drawn(function(cfg) {
    priors(cfg, "recruitment_deviation", prior = "student", par1 = 0, par2 = 1)
  }, "legacy"), "a prior of these random effects is not normal")
})

test_that("simulate() draws other random effects from their normal or lognormal prior", {
  object <- function(edit) {
    cfg <- edit(s301_config(estimate = c("B0", "catchability")))
    cfg$parameters$random[cfg$parameters$parameter == "catchability"] <- TRUE
    opal_rtmb(s301_object(cfg))
  }
  log_q <- function(obj, n = 500) {
    set.seed(4)
    vapply(seq_len(n), function(i) suppressWarnings(obj$simulate())$log_cpue_q, 1)
  }
  q <- log_q(object(function(cfg) s301_lognormal(cfg, "catchability", 2, 0.5)))
  expect_lt(abs(mean(q) - log(2)), 0.08)
  expect_lt(abs(stats::sd(q) - 0.5), 0.06)
  # The index is then simulated with the drawn value.
  obj <- object(function(cfg) s301_lognormal(cfg, "catchability", 2, 0.5))
  set.seed(6)
  x <- t(vapply(1:100, function(i) {
    x <- suppressWarnings(obj$simulate())
    c(x$log_cpue_q, mean(x$index_obs))
  }, c(0, 0)))
  expect_gt(stats::cor(x[, 1], x[, 2]), 0.9)
  # Without a prior there is no density to draw from.
  expect_error(log_q(object(identity), 1), "some have no prior, so they have no density")
  # A lognormal prior to the power w on the scale of the value itself: against integration.
  inputs <- list(map = list(), options = list(lambda_prior = 1), priors = data.frame(
    parameter = "x", position = 1L, distribution = "lognormal", par1 = 0.2, par2 = 0.5,
    lambda = 0.4, use = TRUE))
  d <- .opal_priors_as_normal(inputs, "x", 1L)
  f <- function(x) stats::dlnorm(x, 0.2, 0.5)^0.4
  moment <- function(g) stats::integrate(function(u) g(u) * f(exp(u)) * exp(u), -15, 15)$value
  expect_equal(d$mean, moment(identity) / moment(function(u) 1), tolerance = 1e-5)
  expect_equal(1 / d$precision, moment(function(u) (u - d$mean)^2) / moment(function(u) 1),
               tolerance = 1e-5)
})

test_that("the simulated data come from the shared value", {
  e <- deviation_inputs(edit = tied_end)
  e$random <- "rdev_est"
  e$index_records$sd_log <- 1e-6
  obj <- .opal_engine_object(e, .opal_engine_objective, e$parameters, silent = TRUE)
  set.seed(1)
  x <- suppressWarnings(obj$simulate())
  p <- replace(e$parameters, "rdev_est", list(x$rdev_est))
  expected <- .opal_index_expected(.opal_engine(p, e)$vulnerable, p, e)$mean
  expect_lt(max(abs(x$index_obs - expected)), 1e-5)
})

test_that("profiles, phases and jitter take the names of a year and of its steps", {
  x <- yearly_object()
  year <- "recruitment_deviation[2003]"
  step <- "recruitment_deviation[2003, step 2]"
  at <- function(...) .opal_profile_estimate(x, ..., values = c(0, 0.1))
  by_year <- expect_silent(at(year))
  expect_message(by_step <- at(step), "'recruitment_deviation[2003, step 2]' has the deviation of the whole year",
                 fixed = TRUE, class = "opal_profile_shared")
  expect_identical(by_step, by_year)
  expect_identical(by_year$labels, year)
  # The internal form: the third of the vector, and nothing said of a year.
  internal <- expect_silent(at("rdev_est", element = 3, names = "internal"))
  expect_identical(internal[c("members", "removed")], by_year[c("members", "removed")])
  expect_error(at("recruitment_deviation[2003, step 5]"), "there is no 'recruitment_deviation",
               class = "opal_profile_parameter")
  phases <- function(...) .opal_phases_plain(opal_phases(x, ...))
  expect_identical(phases("recruitment_deviation[2003]" = 2), list(rdev_est = c(1L, 1L, 2L, 1L, 1L)))
  expect_identical(phases("recruitment_deviation[2003, step 2]" = 2),
                   phases("recruitment_deviation[2003]" = 2))
  expect_identical(phases(rdev_est = 2, names = "internal"), phases(recruitment_deviation = 2))
  expect_error(opal_phases(x, "recruitment_deviation[2003, step 1]" = 2,
                           "recruitment_deviation[2003, step 2]" = 3), class = "opal_parameter_twice")
  e <- .opal_fit_elements(x, .opal_names_context_v7(x))
  sd <- function(name) .opal_values_by_estimate("opal_jitter", stats::setNames(list(0.2), name), e,
                                                "readable")
  expect_identical(sd(step), sd(year))
  expect_identical(which(sd(year) == 0.2), match(year, e$label))
  # The names of the table select in the same way.
  table <- opal_parameter_names(x)
  expect_true(year %in% table$label)
})

# init_from() --------------------------------------------------------------------------------

test_that("init_from() places the deviations of years on steps and back", {
  z <- c(0.3, -0.2, 0.5, 0.1, -0.4)
  given <- function(cfg) parameter_values(cfg, "recruitment_deviation", init = z)
  yearly <- yearly_object(given)
  value <- function(cfg) cfg$parameters$init[deviation_rows(cfg)]
  start <- function(cfg, fit) engine_quiet(init_from(cfg, fit))
  expect_equal(value(start(deviation_config(years = TRUE), yearly)), z)
  expect_equal(value(start(deviation_config(), yearly)), rep(z, each = 4))
  # Every value has a place, so none is named as lost.
  expect_length(s301_said(init_from(deviation_config(), yearly), "init_from_no_rows"), 0L)
  # An annual model, both ways.
  annual <- engine_quiet(parameter_values(engine_config(engine_biology(), engine_data()),
                                          "B0", init = 1e5))
  expect_equal(value(start(annual, yearly)), z)
  expect_equal(value(start(deviation_config(years = TRUE), s301_attach(given(annual)))), z)
  # From years to years nothing is lost, so nothing is said of their steps.
  expect_length(s301_said(init_from(deviation_config(years = TRUE), yearly), "init_from_no_rows"), 0L)
  # Steps with one value, here because they share an estimate, give it to their year; and the bias
  # adjustment goes with it.
  shared <- s301_attach(deviation_config(function(cfg) {
    cfg <- parameter_values(cfg, "recruitment_deviation", init = rep(z, each = 4))
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment", init = rep(1:5 / 10, each = 4))
    cfg$parameters$share[deviation_rows(cfg)] <- rep(letters[1:5], each = 4)
    cfg
  }))
  to <- start(deviation_config(years = TRUE), shared)
  expect_equal(value(to), z)
  expect_equal(to$parameters$init[deviation_rows(to, "recruitment_bias_adjustment")], 1:5 / 10)
  expect_length(s301_said(init_from(deviation_config(years = TRUE), shared), "init_from_no_rows"), 0L)
  # An adjustment that differs within the year is that of no year: `cfg` keeps its own.
  within <- shared
  within$config$parameters$init[deviation_rows(shared$config, "recruitment_bias_adjustment")] <-
    rep(1:4 / 10, 5)
  within <- s301_attach(within$config)
  to <- start(deviation_config(years = TRUE), within)
  expect_equal(value(to), z)
  expect_equal(to$parameters$init[deviation_rows(to, "recruitment_bias_adjustment")], rep(1, 5))
  # Values that differ between the steps of a year have no place in one per year: said.
  steps <- s301_attach(deviation_config(function(cfg) {
    parameter_values(cfg, "recruitment_deviation", init = 1:20 / 50)
  }))
  expect_match(s301_said(init_from(deviation_config(years = TRUE), steps), "init_from_no_rows"),
               "recruitment_deviation[2001, step 1]", fixed = TRUE)
})

test_that("init_from() places deviations between annual, half-yearly and quarterly models", {
  z <- c(0.3, -0.2, 0.5, 0.1, -0.4)
  model <- function(dt, years = FALSE, value = NULL, share = FALSE) {
    cfg <- if (dt == 1) engine_config(engine_biology(), engine_data()) else
      engine_config(engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5),
                                   n_age = 8), engine_data(month = 8L), dt = dt)
    engine_quiet({
      cfg <- parameter_values(cfg, "B0", init = 1e5)
      if (years) cfg <- recruitment(cfg, deviations = "per_year")
      if (!is.null(value)) cfg <- parameter_values(cfg, "recruitment_deviation", init = value)
    })
    if (share) cfg$parameters$share[deviation_rows(cfg)] <- rep(letters[1:5], each = 1 / dt)
    cfg
  }
  moved <- function(to, from) {
    said <- s301_conditions(cfg <- init_from(to, s301_attach(from)))
    list(value = cfg$parameters$init[deviation_rows(cfg)],
         lost = said$text[said$class == "opal_init_from_no_rows"],
         kept = said$text[said$class == "opal_init_from_no_values"])
  }
  every <- function(x, n) {
    expect_equal(x$value, rep(z, each = n))
    expect_length(grep("recruitment_deviation", c(x$lost, x$kept)), 0L)
  }
  every(moved(model(0.25), model(1, value = z)), 4)
  every(moved(model(0.25), model(1, years = TRUE, value = z)), 4)
  every(moved(model(0.25), model(0.5, years = TRUE, value = z)), 4)
  every(moved(model(0.5), model(0.25, years = TRUE, value = z)), 2)
  every(moved(model(1), model(0.25, value = rep(z, each = 4), share = TRUE)), 1)
  every(moved(model(1), model(0.25, years = TRUE, value = z)), 1)
  # Quarters that differ have no place in halves of a year: the first two are not these.
  x <- moved(model(0.5), model(0.25, value = 1:20 / 100))
  expect_equal(x$value, rep(0, 10))
  expect_match(x$lost, "recruitment_deviation[2001, step 1]", fixed = TRUE)
  # Steps of one length keep their own values.
  expect_equal(moved(model(0.25), model(0.25, value = 1:20 / 100))$value, 1:20 / 100)
})

test_that("init_from() gives a model per year no steps of a parameter list of 0.2.0", {
  cfg <- deviation_config(years = TRUE)
  fit <- names_attach(deviation_config(preset = "legacy"), "0.2.0")
  values <- fit$fit$parameters
  # The quarters of 2001 and 2003 are equal, those of the others are not.
  values$rdev_y <- c(rep(0.3, 4), 5:8 / 100, rep(-0.2, 4), 13:20 / 100)
  said <- s301_conditions(to <- init_from(cfg, values))
  expect_equal(to$parameters$init[deviation_rows(to)], c(0.3, 0, -0.2, 0, 0))
  text <- said$text[said$class == "opal_init_from_no_rows"]
  expect_length(text, 1L)
  expect_match(text, "differ between the steps of 2002, 2004 and 2005", fixed = TRUE)
  expect_no_match(text, "add rows")
  expect_s3_class(s301_setup(to), "opal_setup")
  # A model of one year: its one value is not that of each step.
  one <- function(...) {
    cfg <- deviation_config(...)
    cfg$data$catch <- cfg$data$catch[cfg$data$catch$year == 2001, ]
    cfg$data$indices <- cfg$data$indices[cfg$data$indices$year == 2001, ]
    cfg$calendar <- cfg$calendar[cfg$calendar$year == 2001, ]
    cfg$parameters <- cfg$parameters[!grepl("^recruitment_", cfg$parameters$parameter) |
                                       cfg$parameters$index <= 4, ]
    engine_quiet(recruitment(cfg, deviations = cfg$recruitment$deviations[1]))
  }
  said <- s301_conditions(to <- init_from(one(years = TRUE), list(rdev_y = rep(0.3, 4))))
  expect_equal(to$parameters$init[deviation_rows(to)], 0.3)
  expect_false("opal_init_from_no_rows" %in% said$class)
  # A fit without a configuration goes the same way, with its bias adjustment for fixed deviations.
  bare <- fit
  bare$configuration$setup <- NULL
  expect_null(.opal_init_elements(bare))
  bare$fit$parameters <- values
  bare$data$bias_adj_y <- c(rep(0.4, 4), rep(1, 4), 1:4 / 10, rep(1, 8))
  held <- engine_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE))
  to <- s301_quiet(init_from(held, bare, fixed = "replace"))
  expect_equal(to$parameters$init[deviation_rows(to)], c(0.3, 0, -0.2, 0, 0))
  expect_equal(to$parameters$init[deviation_rows(to, "recruitment_bias_adjustment")],
               c(0.4, 0, 0, 0, 0))
})
