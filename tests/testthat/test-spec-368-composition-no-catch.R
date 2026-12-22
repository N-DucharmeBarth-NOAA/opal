# Spec tests for #368: composition samples in steps where their fleet has no
# catch.

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# Opakapaka: fleet 1 has a length sample in each of its 75 steps; fleet 3 has
# seven samples and no catch at all.
opaka_no_catch <- function(edit = function(d) d, parameters = opaka_inputs()$parameters,
                           map = opaka_inputs()$map) {
  quiet(opal_obj(edit(opaka_inputs()$data), parameters, map))
}

zero <- function(steps, value = 0) {
  function(d) {
    d$catch_obs_ysf[steps, 1L, 1L] <- value
    d
  }
}

no_catch <- function(expr) spec359_raised(expr, "composition_no_catch")

fit_warns <- function(x) no_catch(spec359_start(x))

test_that("a negative catch cell is no catch, by the engine's rule", {
  expect_length(fit_warns(opaka_no_catch(zero(10L, -1))), 1L)
  # A total that is not positive: predicted from numbers, so no warning.
  all_negative <- function(d) {
    d$catch_obs_ysf[, 1L, 1L] <- 0
    d$catch_obs_ysf[10L, 1L, 1L] <- -1
    d
  }
  expect_length(fit_warns(opaka_no_catch(all_negative)), 0L)
})

test_that("a step with catch in any season is not warned about", {
  seasons <- function(d) {
    old <- d$catch_obs_ysf
    d$n_season <- 2L
    d$catch_obs_ysf <- array(0, c(dim(old)[1L], 2L, dim(old)[3L]))
    d$catch_obs_ysf[, 1L, ] <- old[, 1L, ] / 2
    d$catch_obs_ysf[, 2L, ] <- old[, 1L, ] / 2
    d$catch_obs_ysf[10L, 1L, 1L] <- 0
    d
  }
  expect_length(fit_warns(opaka_no_catch(seasons)), 0L)
  empty <- function(d) {
    d <- seasons(d)
    d$catch_obs_ysf[12L, , 1L] <- 0
    d
  }
  hit <- fit_warns(opaka_no_catch(empty))
  expect_length(hit, 1L)
  expect_match(conditionMessage(hit[[1L]]), "step 12\\b")
})

test_that("only samples the engine uses are counted", {
  cases <- list(
    composition_off = function(d) { d$lf_switch <- 0L; d },
    fleet_removed = function(d) { d$removal_switch_f[1L] <- 1L; d },
    no_sample_size = function(d) { d$lf_n_fi[["1"]][10L] <- 0; d },
    lambda_zero = function(d) { d$lambdas <- list(lf = c(0, 1, 1)); d })
  for (name in names(cases)) {
    edit <- function(d) cases[[name]](zero(10L)(d))
    expect_length(fit_warns(opaka_no_catch(edit)), 0L)
  }
})

test_that("a Dirichlet-multinomial sample with integer size 0 is not counted", {
  dm <- function(size) {
    function(d) {
      d <- zero(10L)(d)
      d$lf_switch <- 3L
      if (size == 0L) d$lf_n_int_fi[["1"]][10L] <- 0L
      d
    }
  }
  expect_length(fit_warns(opaka_no_catch(dm(1L))), 1L)
  expect_length(fit_warns(opaka_no_catch(dm(0L))), 0L)
})

# Weight samples of fleet 1 in steps 2 and 3.
add_weights <- function(d) {
  d$wt_bin_start <- 0
  d$wt_bin_width <- 1
  d$n_wt <- 30L
  wf <- data.frame(fishery = 1, year = 1950, month = 1, ts = c(2, 3), `1` = c(5, 5),
                   `2` = c(3, 3), check.names = FALSE)
  d <- prep_wf_data(d, wf, wf_keep_fisheries = 1)
  d$wf_switch <- 1L
  d
}

weight_obj <- function(edit) {
  p <- opaka_inputs()$parameters
  map <- opaka_inputs()$map
  p$log_wf_tau <- rep(log(0.1), 3L)
  map$log_wf_tau <- factor(rep(NA, 3L))
  opaka_no_catch(function(d) edit(quiet(add_weights(d))), p, map)
}

test_that("weight samples are warned about, in one warning with the length samples", {
  expect_length(fit_warns(weight_obj(identity)), 0L)
  off <- function(d) {
    d <- zero(2L)(d)
    d$lf_switch <- 0L
    d
  }
  expect_length(fit_warns(weight_obj(off)), 1L)
  expect_length(fit_warns(weight_obj(zero(c(2L, 10L)))), 1L)
})

test_that("opal_mcmc() does not raise it", {
  x <- opaka_no_catch(zero(10L))
  expect_length(no_catch(opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE,
                                   chains = 2L)), 0L)
})

test_that("the bundled io_yft data warn", {
  setup <- no_catch(opal_setup(setup_legacy_config("io_yft")))
  expect_length(setup, 1L)
  text <- conditionMessage(setup[[1L]])
  for (key in c("fleet_10", "fleet_12", "fleet_13", "\\b69\\b")) expect_match(text, key)
})

# opal_setup() -----------------------------------------------------------------

# Quarterly data, 2001-2004. Fleet "ll" has no catch in 2002 season 3 (step 7);
# fleet "surv" is a survey without catch.
quarterly_cfg <- function(samples) {
  catch <- expand.grid(season = 1:4, year = 2001:2004)
  catch <- catch[!(catch$year == 2002 & catch$season == 3), ]
  catch <- data.frame(fleet = "ll", year = catch$year, season = catch$season, value = 100,
                      units = "t")
  comps <- do.call(rbind, lapply(samples, function(s) {
    data.frame(fleet = s[[1L]], type = "length", year = s[[2L]], season = s[[3L]],
               bin_lower = c(40, 50, 60), bin_upper = c(50, 60, 70), count = c(5, 12, 4))
  }))
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  quiet(opal_config(opal_data(catch = catch, compositions = comps), dt = 0.25,
                    catch_method = "harvest_rate", biology = bio))
}

test_that("opal_setup() warns once with fleet ids and calendar steps", {
  cfg <- quarterly_cfg(list(list("ll", 2002, 1), list("ll", 2002, 3), list("surv", 2003, 2)))
  run <- spec359_conditions(opal_setup(cfg))
  hit <- Filter(function(c) inherits(c, "opal_composition_no_catch"), run$conditions)
  expect_length(hit, 1L)
  expect_s3_class(hit[[1L]], "warning")
  text <- conditionMessage(hit[[1L]])
  expect_match(text, "\\bll\\b")
  expect_match(text, "step 7\\b")
  expect_match(text, "2002")
  expect_match(text, "step 3 of 4")
  expect_false(grepl("\\bsurv\\b", text))
  expect_identical(sum(run$value$messages$id %in% "composition_no_catch"), 1L)
  # A configured fit does not warn again.
  x <- quiet(opal_obj(run$value))
  expect_length(fit_warns(x), 0L)
})

test_that("an object whose data were replaced counts as a fit from a data list", {
  x <- quiet(opal_obj(opal_setup(setup_legacy_config("opakapaka"))))
  d <- x$data
  d$catch_obs_ysf[10L, 1L, 1L] <- 0
  y <- quiet(opal_update(x, data = d, parameters = x$parameters, map = x$map, bounds = x$bounds))
  expect_length(fit_warns(y), 1L)
})

test_that("opal_bias_adjust() warns at most once per call", {
  x <- quiet(opal_fit(opaka_no_catch(zero(10L)), newton_steps = 5L))
  hit <- no_catch(opal_bias_adjust(x, max_refits = 3, tolerance = 0, newton_steps = 5L))
  expect_lte(length(hit), 1L)
})
