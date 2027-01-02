# The setting `catchability_unit` (#302, R/config-catchability.R): what the rows of catchability
# are in each unit, the starts, the conversion, configurations of format 2, and what the other
# functions make of it. The numbers by hand come from the model in plain R of helper-spec-301.R:
# unfished numbers 100, 80 and 100, together 280, and with the weights 1, 3 and 4 a biomass of 740.
# The engine adds 1e-6 to what an index sees.

cu_value <- c(1.3, 1.1, 0.9, 0.8, 1)
cu_rows <- function(cfg) {
  p <- cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
  row.names(p) <- NULL
  p
}
cu_unit <- function(cfg, unit = "uncentred") s301_quiet(setting(cfg, "catchability_unit", unit))
cu_restart <- function(cfg, index = "cpue") {
  s301_quiet(form(cfg, "catchability", index, "estimated"))
}
# The unit edited in the table, without the rows.
cu_edited <- function(cfg, unit = "uncentred") {
  cfg$settings$value[cfg$settings$setting == "catchability_unit"] <- list(unit)
  cfg
}
cu_format_2 <- function(cfg) {
  cfg$settings$value[cfg$settings$setting == "config_format"] <- list(2L)
  cfg$settings <- cfg$settings[!cfg$settings$setting %in% c("catchability_unit", "average_catchability"), ]
  row.names(cfg$settings) <- NULL
  cfg
}
cu_runtime <- function(cfg) opal_rtmb(s301_quiet(opal_build(s301_object(cfg))))
cu_start_objective <- function(cfg) {
  r <- cu_runtime(cfg)
  as.numeric(r$fn(r$par))
}
# Runs the R code of a message that begins with `cfg <-`, with `cfg` and `fit`.
cu_run_advice <- function(text, cfg, fit = NULL) {
  code <- regmatches(text, gregexpr("cfg <- [a-z_]+\\((?:[^()]|\\([^()]*\\))*\\)", text,
                                    perl = TRUE))[[1L]]
  expect_gt(length(code), 0L)
  env <- list2env(list(cfg = cfg, fit = fit), parent = asNamespace("opal"))
  s301_quiet(for (line in code) eval(parse(text = line), env))
  env$cfg
}
# Two surveys of the stock of s301_config(), "early" and "late", that see it in years 1 to 3 and 4
# to 5, each with a q of its own, or with `one_q` with that of "early".
cu_two <- function(one_q = FALSE, value = cu_value, units = "numbers") {
  cfg <- s301_config()
  d <- cfg$data
  d$indices$index <- rep(c("early", "late"), c(3, 2))
  d$indices$value <- value
  d$indices$units <- units
  data <- s301_quiet(opal_data(catch = d$catch, indices = d$indices, fleets = d$fleets))
  bio <- biology(
    natural_mortality = -log(c(0.8, 0.5, 0.6)),
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 3),
    growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.75, sigma_r = 0.6, n_age = 3)
  new <- s301_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio))
  new <- s301_quiet(form(new, "selectivity_age", form = "logistic"))
  other <- new$parameters$parameter %in% c("catchability", "index_creep", "index_extra_sd",
                                           "index_hyperstability")
  old <- cfg$parameters$parameter %in% new$parameters$parameter[other]
  new$parameters <- rbind(new$parameters[other, ], cfg$parameters[!old, ])
  row.names(new$parameters) <- NULL
  new$parameters$prior <- "none"
  new$parameters$prior_par1 <- new$parameters$prior_par2 <- NA_real_
  new <- weights(new, "recruitment", lambda = 0)
  if (one_q) {
    k <- new$version_map$quantity == "catchability" & new$version_map$target %in% "late"
    new$version_map$version[k] <- "early"
    new$versions <- new$versions[!(new$versions$quantity == "catchability" &
                                     new$versions$version == "late"), ]
    new$parameters <- new$parameters[!(new$parameters$parameter == "catchability" &
                                         new$parameters$version %in% "late"), ]
    new <- cu_restart(new, "early")
    new$parameters$prior[new$parameters$parameter == "catchability"] <- "none"
    new$parameters$prior_par1[new$parameters$parameter == "catchability"] <- NA_real_
    new$parameters$prior_par2[new$parameters$parameter == "catchability"] <- NA_real_
  }
  new
}

# Starts and conversion ------------------------------------------------------------------------

test_that("the start is the level of the index over the unfished stock, in numbers or weight", {
  for (units in c("numbers", "weight")) {
    seen <- if (units == "weight") 740 else 280
    cfg <- s301_config(index_units = units, units = "numbers")
    q <- cu_rows(cu_restart(cu_unit(cfg)))
    level <- exp(mean(log(cu_value)))
    expect_equal(q$init, level / (seen + 1e-6), tolerance = 1e-12, info = units)
    expect_equal(c(q$lower, q$upper), c(0.001, 1000) * q$init, tolerance = 1e-12)
    # The default prior in this unit, SD 5; 1.5 in the other one.
    expect_identical(c(q$prior, q$prior_par2), c("lognormal", "5"))
    expect_equal(q$prior_par1, q$init, tolerance = 1e-12)
    # From the default start of the other unit it is the same, and back.
    centred <- cu_restart(cfg)
    expect_equal(cu_rows(centred)$init, level, tolerance = 1e-14)
    there <- cu_unit(centred)
    expect_equal(cu_rows(there)$init, q$init, tolerance = 1e-12)
    expect_identical(cu_rows(there)$prior_par2, 5)
    expect_equal(cu_unit(there, "centred"), centred, tolerance = 1e-14)
  }
})

test_that("a start that the catches bring to nothing does not move the default start", {
  # B0 of 150 for catches of up to 80 fish of 64 (280 * 150 / 660): nothing is left.
  cfg <- s301_config()
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <- 150
  q <- cu_rows(cu_restart(cu_unit(cu_restart(s301_config()))))
  low <- cu_restart(cu_edited(cfg))
  expect_equal(cu_rows(low)$init, exp(mean(log(cu_value))) / (280 * 150 / 660 + 1e-6),
               tolerance = 1e-10)
  expect_equal(cu_rows(low)$init / q$init, 660 / 150, tolerance = 1e-6)
  # The limit is 1% of the unfished stock.
  left <- function(share) data.frame(version = "cpue", centre = log(share), unfished = 0)
  expect_no_error(.opal_refuse_collapsed(left(0.0101)))
  expect_error(.opal_refuse_collapsed(left(0.0099)), "0.0099 of the unfished one", fixed = TRUE,
               class = "opal_verb_catchability_unit")
  # A value of the user cannot be converted there, where an index sees the last years only.
  late <- s301_config(index_years = 4:5, value = cu_value[4:5], sd = c(0.1, 0.4))
  expect_no_error(cu_unit(late))
  late$parameters$init[late$parameters$parameter == "B0"] <- 150
  expect_error(setting(late, "catchability_unit", "uncentred"), "leave almost nothing of the stock",
               class = "opal_verb_catchability_unit")
  expect_no_error(cu_unit(cu_restart(late)))
})

test_that("the default bounds have room for a stock that is down to a few percent", {
  # An index of q = 0.002 without error, while the stock falls to 1.5% of the unfished one; the
  # start of B0 is 3 times too high.
  catch <- c(260, 56, 16, 6, 3)
  V <- s301_walk(catch = catch)$V
  expect_lt(min(V) / 280, 0.02)
  cfg <- s301_config(catch = catch, value = 0.002 * V, sd = rep(0.1, 5),
                     estimate = c("B0", "catchability"))
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <- 2000
  cfg <- cu_restart(cu_unit(cu_restart(cfg)))
  fit <- s301_fit(cfg)
  expect_equal(exp(s301_par(fit, "log_B0")), 660, tolerance = 1e-3)
  expect_equal(exp(s301_par(fit, "log_cpue_q")), 0.002, tolerance = 1e-3)
  # 10 times the start would not do.
  expect_gt(0.002 / cu_rows(cfg)$init, 20)
})

test_that("a value that the user gave is converted at the starting values, exactly", {
  cfg <- s301_config()
  cfg <- s301_lognormal(cfg, "catchability", 2, 0.7)
  seen <- mean(s301_walk()$V + 1e-6)
  said <- s301_said(out <- setting(cfg, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_match(said, sprintf("cpue %s (was 1)", signif(1 / seen, 4)), fixed = TRUE)
  q <- cu_rows(out)
  expect_equal(c(q$init, q$lower, q$upper, q$prior_par1), c(1, 1e-4, 1e4, 2) / seen,
               tolerance = 1e-10)
  # The SD of a prior that is not the default one stays.
  expect_identical(q$prior_par2, 0.7)
  expect_identical(setting(out, "catchability_unit"), "uncentred")
  # Nothing else changes, and the way back gives the same table.
  other <- out$parameters$parameter != "catchability"
  expect_identical(out$parameters[other, ], cfg$parameters[other, ])
  expect_equal(cu_unit(out, "centred"), cfg, tolerance = 1e-14)
  # So does a default start, whatever its digits.
  for (value in list(cu_value, c(0.31, 0.2, 0.17, 0.14, 0.4), cu_value * 1234.5, cu_value / 7,
                     cu_value^3, exp(-cu_value))) {
    own <- cu_restart(s301_config(value = value))
    expect_equal(cu_unit(cu_unit(own), "centred"), own, tolerance = 1e-14)
  }
  # So does a value of the user, but for its last digits.
  for (q in c(0.3, 1.7e-5, 123.456, 0.0123456789, 1 / 3, pi)) {
    own <- s301_quiet(parameter_values(cfg, "catchability", init = q, lower = q / 7, upper = 3 * q))
    back <- cu_rows(cu_unit(cu_unit(own), "centred"))
    expect_equal(back, cu_rows(own), tolerance = 1e-14)
  }
  expect_identical(cu_unit(cfg, "centred"), cfg)
  expect_equal(cu_start_objective(out), cu_start_objective(cfg), tolerance = 1e-12)
})

test_that("a bound that the user gave to a default start stays where it was, relative to it", {
  cfg <- cu_restart(s301_config())
  k <- cfg$parameters$parameter == "catchability"
  cfg$parameters$upper[k] <- 4 * cfg$parameters$init[k]
  q <- cu_rows(cu_unit(cfg))
  expect_equal(q$upper / q$init, 4, tolerance = 1e-12)
  expect_equal(cu_unit(cu_unit(cfg), "centred"), cfg, tolerance = 1e-12)
})

test_that("bounds without a limit stay without one", {
  cfg <- s301_quiet(parameter_values(s301_config(), "catchability", lower = 0, upper = Inf))
  q <- cu_rows(cu_unit(cfg))
  expect_identical(c(q$lower, q$upper), c(0, Inf))
})

test_that("both units give the same fit without a prior, and the prior is on what it says", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  centred <- s301_fit(cfg)
  uncentred <- s301_fit(cu_unit(cfg))
  expect_equal(uncentred$fit$opt$objective, centred$fit$opt$objective, tolerance = 1e-10)
  expect_equal(s301_par(uncentred, "log_B0"), s301_par(centred, "log_B0"), tolerance = 1e-6)
  seen <- s301_walk(s301_par(centred, "log_B0"))$V + 1e-6
  expect_equal(s301_par(uncentred, "log_cpue_q"),
               s301_par(centred, "log_cpue_q") - log(mean(seen)), tolerance = 1e-6)
  # The likelihood of the index by hand, with the prior on q over the stock itself.
  prior <- s301_lognormal(cu_unit(s301_config()), "catchability", 0.01, 0.5)
  seen <- s301_walk()$V + 1e-6
  q <- cu_rows(prior)$init
  expect_equal(cu_start_objective(prior),
               s301_normal(log(cu_value), log(q) + log(seen), c(0.1, 0.2, 0.2, 0.1, 0.4)) +
                 s301_normal(log(q), log(0.01), 0.5), tolerance = 1e-10)
})

test_that("the default prior and bounds are those of the unit, also when the start has moved", {
  start <- cu_restart(s301_config(estimate = c("B0", "catchability")))
  k <- start$parameters$parameter == "catchability"
  from_fit <- s301_quiet(init_from(start, s301_fit(start)))
  edited <- start
  edited$parameters$init[k] <- 1.05 * edited$parameters$init[k]
  for (cfg in list(start, from_fit, edited)) {
    said <- s301_said(out <- setting(cfg, "catchability_unit", "uncentred"),
                      "verb_catchability_unit")
    expect_match(said, "The default prior has an SD of 5 in this unit", fixed = TRUE)
    q <- cu_rows(out)
    expect_identical(q$prior_par2, 5)
    expect_equal(q$upper / q$lower, 1e6, tolerance = 1e-10)
    expect_equal(q$prior_par1, q$lower / 0.001, tolerance = 1e-10)
    expect_equal(cu_unit(out, "centred"), cfg, tolerance = 1e-12)
  }
  # Also known by its centre alone, when the user has changed the lower bound.
  for (lower in c(1e-5, 0)) {
    wide <- s301_quiet(parameter_values(start, "catchability", lower = lower, upper = Inf))
    moved <- function(cfg) {
      cfg$parameters$init[k] <- 1.05 * cfg$parameters$init[k]
      cfg
    }
    out <- cu_unit(moved(wide))
    expect_identical(cu_rows(out)$prior_par2, 5)
    expect_identical(cu_rows(out)$upper, Inf)
    # And in the other direction.
    expect_identical(cu_rows(cu_unit(moved(cu_unit(wide)), "centred"))$prior_par2, 1.5)
  }
  # After a change of B0 the start is that of another stock, but the prior is still the default one.
  moved <- cu_unit(start)
  moved$parameters$init[moved$parameters$parameter == "B0"] <- 2000
  back <- cu_rows(cu_unit(moved, "centred"))
  expect_identical(back$prior_par2, 1.5)
  expect_equal(back$upper / back$lower, 1e4, tolerance = 1e-10)
  # A prior and bounds of the user stay, also with the SD of the default one.
  own <- s301_quiet(priors(from_fit, "catchability", prior = "lognormal", par1 = 0.2, par2 = 1.5))
  own <- s301_quiet(parameter_values(own, "catchability", lower = 0.01, upper = 30))
  said <- s301_said(out <- setting(own, "catchability_unit", "uncentred"), "verb_catchability_unit")
  expect_no_match(said, "The default prior", fixed = TRUE)
  expect_match(said, "The prior of 'cpue' has another centre than the default one and keeps its SD",
               fixed = TRUE)
  expect_identical(cu_rows(out)$prior_par2, 1.5)
  expect_equal(cu_rows(out)$upper / cu_rows(out)$lower, 3000, tolerance = 1e-10)
  # The legacy preset has no default prior.
  legacy <- s301_config(preset = "legacy")
  legacy <- s301_quiet(priors(legacy, "catchability", prior = "lognormal", par1 = "init",
                              par2 = 1.5))
  expect_identical(cu_rows(cu_unit(legacy))$prior_par2, 1.5)
  # Numbers this small are told apart.
  expect_identical(.opal_same_number(c(2e-13, 1e-13, 0), c(1e-13, 1e-13, 0)), c(FALSE, TRUE, TRUE))
})

test_that("creep and hyperstability are part of what the index sees", {
  cfg <- s301_config()
  set <- function(cfg, parameter, value) {
    cfg$parameters$init[cfg$parameters$parameter == parameter] <- value
    cfg
  }
  cfg <- set(set(cfg, "index_creep", 0.1), "index_hyperstability", 1.4)
  creep <- 1 + 0.1 * 0:4
  out <- cu_unit(cfg)
  # Hyperstability relative to the unfished 280 fish.
  expect_equal(1 / cu_rows(out)$init, 280 * mean(creep * (s301_walk()$V / 280)^1.4),
               tolerance = 1e-7)
  expect_equal(cu_start_objective(out), cu_start_objective(cfg), tolerance = 1e-12)
  expect_equal(1 / cu_rows(cu_restart(out))$init * exp(mean(log(cu_value))),
               mean(creep * 280), tolerance = 1e-7)
})

# Estimated hyperstability ---------------------------------------------------------------------

# A model with the index of a stock that is fished down, made with the exponent `omega` and errors,
# B0, q and omega estimated, without a prior or bounds on q. `blocks`: the survey sees the older
# fish only from the third year on.
cu_power <- function(omega = 0.6, blocks = FALSE, estimate = TRUE) {
  catch <- c(90, 100, 80, 40, 10, 5, 5)
  error <- c(0.02, -0.03, 0.01, 0.03, -0.02, 0.01, -0.02)
  seen <- s301_walk(catch = catch)$V
  cfg <- s301_config(catch = catch, value = (seen / mean(seen))^omega * exp(error),
                     sd = rep(0.05, 7), estimate = c("B0", "catchability"))
  if (blocks) {
    cfg <- s301_quiet(vary(cfg, "selectivity_age", "srv", by_blocks(2003)))
    late <- cfg$parameters$quantity == "selectivity_age" & grepl("2003", cfg$parameters$version) &
      cfg$parameters$index == 1L
    stopifnot(sum(late) == 1L)
    cfg$parameters$init[late] <- 1.8
  }
  power <- cfg$parameters$parameter == "index_hyperstability"
  cfg$parameters$init[power] <- omega
  cfg$parameters$lower[power] <- 0.01
  cfg$parameters$upper[power] <- 10
  cfg$parameters$estimate[power] <- estimate
  q <- cfg$parameters$parameter == "catchability"
  cfg$parameters$lower[q] <- 0
  cfg$parameters$upper[q] <- Inf
  cfg
}
# The prediction relative to the mean of what the index sees instead of the unfished stock.
cu_relative_to_mean <- function(vulnerable, parameters, inputs, unfished = NULL) {
  r <- inputs$index_records
  omega <- exp(parameters$log_cpue_omega[r$hyperstability])
  list(mean = parameters$log_cpue_q[1] + (1 - omega) * log(mean(vulnerable)) +
         omega * log(vulnerable), sd = r$sd_log)
}
# The fit of `inputs` of cu_power() by RTMB alone, with catchability in `unit`: opal_setup() has no
# selectivity that changes in time before stage 5, but the engine runs it.
cu_power_fit <- function(inputs, unit, expected = .opal_index_expected) {
  local_mocked_bindings(.opal_index_expected = expected)
  inputs$options$catchability_unit <- unit
  if (unit == "uncentred") {
    centre <- .opal_catchability_centres(inputs$parameters, inputs)$centre
    inputs$parameters$log_cpue_q <- inputs$parameters$log_cpue_q - centre
  }
  r <- .opal_engine_object(inputs, .opal_engine_objective, silent = TRUE)
  best <- s301_optimum(r)
  parameters <- r$env$parList(best$par)
  walk <- .opal_engine(parameters, inputs)
  list(par = best$par, objective = best$objective, stock = walk$spawning_output,
       predicted = .opal_index_expected(walk$vulnerable, parameters, inputs,
                                        walk$vulnerable_unfished)$mean)
}

test_that("an estimated hyperstability is the same relative to any stock, and centred", {
  for (blocks in c(FALSE, TRUE)) {
    inputs <- s301_quiet(.opal_engine_inputs(cu_power(blocks = blocks)))
    expect_length(unique(inputs$index_records$selectivity), 1L + blocks)
    centred <- cu_power_fit(inputs, "centred")
    unfished <- cu_power_fit(inputs, "uncentred")
    average <- cu_power_fit(inputs, "uncentred", cu_relative_to_mean)
    for (other in list(unfished, average)) {
      expect_equal(other$objective, centred$objective, tolerance = 1e-9, info = blocks)
      expect_equal(other$predicted, centred$predicted, tolerance = 1e-6, info = blocks)
      expect_equal(other$stock, centred$stock, tolerance = 1e-6, info = blocks)
      same <- c("log_B0", "log_cpue_omega")
      expect_equal(other$par[same], centred$par[same], tolerance = 1e-6, info = blocks)
    }
    # They are not the same q, and omega is not 1.
    expect_gt(abs(unfished$par[["log_cpue_q"]] - average$par[["log_cpue_q"]]), 0.05)
    expect_gt(abs(centred$par[["log_cpue_omega"]]), 0.1)
  }
  # Through opal_fit(), with the setting.
  cfg <- cu_power()
  centred <- s301_fit(cfg)
  unfished <- s301_fit(cu_unit(cfg))
  same <- c("log_B0", "log_cpue_omega")
  expect_equal(unfished$fit$opt$par[same], centred$fit$opt$par[same], tolerance = 1e-6)
  expect_equal(opal_catchability(unfished), opal_catchability(centred), tolerance = 1e-6)
})

test_that("the unfished stock of an index is one number, by hand", {
  # The older block sees 1 / (1 + 19^((1.8 - age) / 0.5)) of an age class.
  walk <- function(cfg, unit = "uncentred") {
    inputs <- s301_quiet(.opal_engine_inputs(cfg))
    inputs$options$catchability_unit <- unit
    .opal_engine(inputs$parameters, inputs)
  }
  seen <- walk(cu_power(blocks = TRUE))
  expect_equal(seen$vulnerable_unfished, rep(280, 7), tolerance = 1e-7)
  expect_null(walk(cu_power(), "centred")$vulnerable_unfished)
  # It is that of the first record of each index: here the first one sees the older fish.
  late <- cu_power(blocks = TRUE)
  late$data$indices <- late$data$indices[late$data$indices$year >= 2003, ]
  late$data <- s301_quiet(opal_data(late$data))
  late$timing <- late$timing[!(late$timing$process == "index" & late$timing$year %in% 2001:2002), ]
  older <- 1 / (1 + 19^((1.8 - 1:3) / 0.5))
  expect_equal(walk(late)$vulnerable_unfished, rep(sum(c(100, 80, 100) * older), 5),
               tolerance = 1e-7)
  # In weight.
  weight <- s301_config(index_units = "weight", units = "numbers")
  expect_equal(walk(weight)$vulnerable_unfished, rep(740, 5), tolerance = 1e-7)
  # Without fishing the prediction is q times that, whatever the exponent.
  inputs <- .opal_without_fishing(s301_setup(cu_unit(cu_power(omega = 0.4)))$engine_inputs)
  still <- .opal_engine(inputs$parameters, inputs)
  expect_equal(.opal_index_expected(still$vulnerable, inputs$parameters, inputs,
                                    still$vulnerable_unfished)$mean,
               rep(inputs$parameters$log_cpue_q + log(280), 7), tolerance = 1e-7)
  # The engine does not go on without it.
  expect_error(.opal_index_expected(still$vulnerable, inputs$parameters, inputs),
               "hyperstability needs", fixed = TRUE)
})

test_that("with an exponent of 1 nothing changes, to the last bit", {
  cfg <- cu_unit(cu_power(omega = 1, estimate = FALSE))
  inputs <- s301_setup(cfg)$engine_inputs
  objective <- function(expected) {
    local_mocked_bindings(.opal_index_expected = expected)
    r <- .opal_engine_object(inputs, .opal_engine_objective, silent = TRUE)
    p <- r$par + 0.01
    list(r$fn(p), r$gr(p))
  }
  plain <- function(vulnerable, parameters, inputs, unfished = NULL) {
    omega <- exp(parameters$log_cpue_omega[inputs$index_records$hyperstability])
    list(mean = omega * log(vulnerable) + parameters$log_cpue_q[1],
         sd = inputs$index_records$sd_log)
  }
  expect_identical(objective(.opal_index_expected), objective(plain))
})

test_that("the q of a 0.2.0 fit with hyperstability is converted in the configuration", {
  cfg <- cu_power(estimate = FALSE)
  old <- s301_quiet(opal_fit(s301_object(cfg, engine = "0.2.0"), newton_steps = 3))
  new <- s301_fit(cfg)
  target <- cu_unit(cfg)
  target$parameters$init[target$parameters$parameter == "B0"] <- 2000
  target <- s301_lognormal(target, "catchability", 0.005, 0.3)
  said <- s301_said(start <- init_from(target, old), "init_from_catchability")
  expect_match(said, "converted in `cfg` at the values of the fit", fixed = TRUE)
  expect_length(s301_said(init_from(target, old), "init_from_no_values"), 0L)
  # The q of the new engine's fit, whose estimates are the same; prior and bounds stay.
  expect_equal(cu_rows(start)$init, opal_catchability(new)$q, tolerance = 1e-5)
  kept <- c("lower", "upper", "prior", "prior_par1", "prior_par2")
  expect_identical(cu_rows(start)[kept], cu_rows(target)[kept])
  # A start at which the catches take everything is no obstacle.
  low <- target
  low$parameters$init[low$parameters$parameter == "B0"] <- 150
  expect_equal(cu_rows(s301_quiet(init_from(low, old)))$init, cu_rows(start)$init,
               tolerance = 1e-10)
  # One of the new engine goes by its own estimates.
  free <- cu_unit(cfg)
  start <- s301_quiet(init_from(free, new))
  expect_equal(cu_start_objective(start), new$fit$opt$objective, tolerance = 1e-8)
})

test_that("the start has no deviations and no initial fishing in it", {
  cfg <- s301_config()
  k <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$init[k] <- c(0.5, -0.4, 0.9, 0, 0.3)
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 1
  cfg <- s301_quiet(initial_state(cfg, initial_f = c(a = 0.4), deviations = c(0.3, -0.2, 0.4)))
  expect_equal(cu_rows(cu_restart(cu_unit(cfg)))$init, exp(mean(log(cu_value))) / (280 + 1e-6),
               tolerance = 1e-10)
  # Nor where some are fixed and some are one value (#361).
  cfg$parameters$estimate[which(k)[1]] <- FALSE
  cfg$parameters$init[which(k)[2:3]] <- 0.6
  cfg$parameters$share[which(k)[2:3]] <- "one"
  expect_equal(cu_rows(cu_restart(cu_unit(cfg)))$init, exp(mean(log(cu_value))) / (280 + 1e-6),
               tolerance = 1e-10)
})

test_that("every version of catchability has its own conversion", {
  cfg <- s301_quiet(vary(s301_config(), "catchability", "cpue", by_blocks(2004)))
  V <- s301_walk()$V + 1e-6
  q <- cu_rows(cu_unit(cfg))
  expect_identical(nrow(q), 2L)
  expect_equal(1 / q$init, c(mean(V[1:3]), mean(V[4:5])), tolerance = 1e-10)
  expect_equal(cu_start_objective(cu_unit(cfg)), cu_start_objective(cfg), tolerance = 1e-12)
  # Tied by a `share` label they are one value, from all rows, and the model is another.
  cfg$parameters$share[cfg$parameters$parameter == "catchability"] <- "one"
  said <- s301_said(tied <- setting(cfg, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_match(said, "stands for several series", fixed = TRUE)
  centre <- (3 * log(mean(V[1:3])) + 2 * log(mean(V[4:5]))) / 5
  expect_equal(cu_rows(tied)$init, rep(exp(-centre), 2), tolerance = 1e-10)
})

test_that("a tied version without observations goes with its label", {
  cfg <- s301_config(index_years = 1:3, value = cu_value[1:3], sd = c(0.1, 0.2, 0.2))
  cfg <- s301_quiet(vary(cfg, "catchability", "cpue", by_blocks(2004)))
  cfg$parameters$share[cfg$parameters$parameter == "catchability"] <- "one"
  said <- s301_said(out <- setting(cfg, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_no_match(said, "Not converted", fixed = TRUE)
  q <- cu_rows(out)
  expect_equal(1 / q$init, rep(mean(s301_walk()$V[1:3] + 1e-6), 2), tolerance = 1e-10)
  expect_identical(q[1, c("init", "lower", "upper")], q[2, c("init", "lower", "upper")],
                   ignore_attr = TRUE)
  expect_no_error(s301_setup(out))
})

test_that("versions with one label are converted alike, whatever start each would have", {
  # The row of "early" for both, as an import has them.
  tied <- cu_two()
  k <- which(tied$parameters$parameter == "catchability")
  tied <- cu_restart(cu_restart(tied, "early"), "late")
  columns <- c("init", "lower", "upper", "prior", "prior_par1", "prior_par2")
  tied$parameters[k[2], columns] <- tied$parameters[k[1], columns]
  tied$parameters$share[k] <- "one"
  s301_setup(tied)
  wide <- s301_quiet(parameter_values(tied, "catchability", lower = 0, upper = Inf))
  wide$parameters$init[k] <- 0.95
  for (cfg in list(tied, wide)) {
    out <- cu_unit(cfg)
    expect_no_error(s301_setup(out))
    q <- cu_rows(out)
    expect_identical(q[1, columns], q[2, columns], ignore_attr = TRUE)
    expect_equal(cu_unit(out, "centred"), cfg, tolerance = 1e-12)
  }
  # And setup names them as shared.
  expect_match(s301_said(opal_setup(tied), "setup_catchability_centred"),
               "shared by several indices: 'early' and 'late'", fixed = TRUE)
})

test_that("a block starts at the level of its own years", {
  value <- c(100, 100, 100, 0.01, 0.01)
  cfg <- s301_quiet(vary(s301_config(value = value), "catchability", "cpue", by_blocks(2004)))
  expect_equal(cu_rows(cu_restart(cfg))$init, c(100, 0.01), tolerance = 1e-12)
  out <- cu_restart(cu_edited(cfg))
  expect_equal(cu_rows(out)$init, c(100, 0.01) / 280, tolerance = 1e-7)
  expect_equal(cu_rows(cu_unit(cu_restart(cfg)))$init, cu_rows(out)$init, tolerance = 1e-12)
  expect_length(s301_said(opal_setup(out, engine = "event_walk"), "setup_catchability_start"), 0L)
})

test_that("a default row that no observation uses stays as it is", {
  data <- engine_data()
  data$indices <- data$indices[data$indices$year <= 2003, ]
  cfg <- engine_config(data = engine_quiet(opal_data(data)))
  cfg <- engine_quiet(vary(cfg, "catchability", "cpue", by_blocks(2004)))
  before <- cu_rows(cfg)
  after <- cu_rows(cu_unit(cfg))
  expect_identical(after[2, ], before[2, ])
  expect_identical(after$prior_par2, c(5, 1.5))
  # form() on it: 1, and no advice to do it again.
  said <- s301_said(out <- form(cu_unit(cfg), "catchability", "cpue", "estimated"),
                    "catchability_start_unknown")
  expect_match(said, "no observation uses it.", fixed = TRUE)
  expect_no_match(said, "calculate it with", fixed = TRUE)
  # No observation at all inside the calendar.
  none <- engine_config(data = {
    data$indices$year <- data$indices$year - 20L
    engine_quiet(opal_data(data))
  }, first_year = 2001, last_year = 2005)
  said <- s301_said(out <- setting(none, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_match(said, "over the vulnerable stock (\"uncentred\"). Not converted", fixed = TRUE)
  expect_identical(cu_rows(out), cu_rows(none))
})

test_that("one value of indices at very different levels does not ask for a start that it has", {
  cfg <- cu_restart(cu_edited(cu_two(one_q = TRUE, value = c(100, 100, 100, 0.01, 0.01))), "early")
  expect_length(s301_said(opal_setup(cfg, engine = "event_walk"), "setup_catchability_start"), 0L)
})

test_that("the calls of setup give default bounds that are known again", {
  cfg <- cu_restart(cu_unit(s301_config()))
  cfg$parameters$prior[cfg$parameters$parameter == "catchability"] <- "none"
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <- 660 * 20
  text <- s301_said(opal_setup(cfg, engine = "event_walk"), "setup_catchability_start")
  out <- cu_run_advice(text, cfg)
  out$parameters$init[out$parameters$parameter == "catchability"] <- 2e-4
  q <- cu_rows(cu_unit(out, "centred"))
  expect_equal(q$upper / q$lower, 1e4, tolerance = 1e-5)
})

test_that("a format 2 table that is no table of settings is an error of the format", {
  bad <- s301_config()
  bad$settings <- data.frame(setting = "config_format", value = I(list(2L)))
  expect_s3_class(tryCatch(s301_quiet(opal_setup(bad)), error = identity), "opal_setup_errors")
})

test_that("with random recruitment the units are two models, but one joint density", {
  cfg <- s301_random(s301_config(rec_lambda = 1,
                                 estimate = c("B0", "catchability", "recruitment_deviation")))
  inputs <- s301_setup(cfg)$engine_inputs
  marginal <- function(unit, random) {
    inputs$options$catchability_unit <- unit
    if (unit == "uncentred") {
      inputs$parameters$log_cpue_q <- inputs$parameters$log_cpue_q -
        .opal_catchability_centres(inputs$parameters, inputs)$centre
    }
    inputs$random <- random
    r <- .opal_engine_object(inputs, .opal_engine_objective, silent = TRUE)
    vapply(log(c(700, 1700, 10000)), function(log_B0) {
      if ("log_cpue_q" %in% random) return(as.numeric(r$fn(log_B0)))
      stats::nlminb(r$par[["log_cpue_q"]], function(q) as.numeric(r$fn(c(log_B0, q))))$objective
    }, 1)
  }
  # q outside the integral, as in a Laplace fit: not the same, nor by a constant.
  difference <- marginal("uncentred", "rdev_est") - marginal("centred", "rdev_est")
  expect_gt(min(abs(difference)), 0.1)
  expect_gt(diff(range(difference)), 1e-3)
  # So through the configuration, with `random` in the rows of catchability.
  cfg$parameters$random[cfg$parameters$parameter == "catchability"] <- TRUE
  fits <- lapply(list(cfg, cu_unit(cfg)), s301_fit, newton_steps = 3L)
  expect_equal(fits[[2]]$fit$opt$objective, fits[[1]]$fit$opt$objective, tolerance = 1e-7)
  expect_equal(s301_par(fits[[2]], "log_B0"), s301_par(fits[[1]], "log_B0"), tolerance = 1e-5)
  expect_equal(opal_catchability(fits[[2]])$q, opal_catchability(fits[[1]])$q, tolerance = 1e-5)
  # q integrated too, with a flat prior on its log.
  both <- c("rdev_est", "log_cpue_q")
  expect_equal(marginal("uncentred", both), marginal("centred", both), tolerance = 1e-7)
})

test_that("Opakapaka: the default start is near the fitted q, and the default prior moves nothing", {
  skip_on_cran()
  cfg <- s301_quiet(walk_config("opakapaka"))
  cfg$settings$value[cfg$settings$setting == "preset"] <- list("default")
  cfg$parameters$origin[cfg$parameters$parameter == "B0"] <- "data"
  cfg <- s301_quiet(.opal_config_b0(cfg)$cfg)
  cfg <- cu_edited(cfg)
  for (index in unique(cfg$data$indices$index)) cfg <- cu_restart(cfg, index)
  expect_identical(cu_rows(cfg)$prior_par2, c(5, 5))
  fit <- s301_fit(cfg)
  q <- opal_catchability(fit)$q / cu_rows(cfg)$init
  expect_true(all(q > 1 / 3 & q < 3))
  without <- s301_fit(s301_quiet(priors(cfg, "catchability", prior = "none")))
  expect_lt(abs(s301_par(fit, "log_B0") - s301_par(without, "log_B0")), 1e-3)
})

test_that("one q for an index in weight and one in numbers is an error under \"uncentred\"", {
  mixed <- cu_two(one_q = TRUE, units = c("weight", "weight", "weight", "numbers", "numbers"))
  expect_error(setting(mixed, "catchability_unit", "uncentred"),
               "'early' and 'late' are in weight and in numbers",
               class = "opal_setup_catchability_mixed")
  expect_no_error(s301_setup(mixed))
  error <- tryCatch(s301_setup(cu_edited(mixed)), error = identity)
  expect_s3_class(error, "opal_setup_catchability_mixed")
  # The advice: the call, and rows of its own for the index in numbers.
  back <- cu_run_advice(conditionMessage(error), cu_edited(mixed))
  expect_identical(setting(back, "catchability_unit"), "centred")
  expect_no_error(s301_setup(back))
  own <- mixed
  for (table in c("versions", "parameters")) {
    new <- own[[table]][own[[table]]$quantity == "catchability", ]
    new$version <- "late"
    own[[table]] <- rbind(own[[table]], new)
  }
  own$version_map$version[own$version_map$quantity == "catchability" &
                            own$version_map$target %in% "late"] <- "late"
  expect_no_error(s301_setup(cu_unit(own)))
  # Also when a label makes them one; not with a q for each.
  two <- cu_two(units = c("weight", "weight", "weight", "numbers", "numbers"))
  expect_no_error(s301_setup(cu_unit(two)))
  k <- two$parameters$parameter == "catchability"
  two$parameters$share[k] <- "one"
  two$parameters$init[k] <- two$parameters$init[k][1]
  expect_error(setting(two, "catchability_unit", "uncentred"),
               class = "opal_setup_catchability_mixed")
})

test_that("one q of two indices is one value from all their rows, and the message says so", {
  V <- s301_walk()$V + 1e-6
  own <- cu_two()
  q <- cu_rows(cu_unit(own))
  expect_identical(q$version, c("early", "late"))
  expect_equal(q$init, c(exp(mean(log(cu_value[1:3]))), exp(mean(log(cu_value[4:5])))) /
                 (280 + 1e-6), tolerance = 1e-10)
  cfg <- s301_quiet(parameter_values(cu_two(one_q = TRUE), "catchability", init = 1))
  said <- s301_said(out <- setting(cfg, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_match(said, "'early' stands for several series", fixed = TRUE)
  centre <- (3 * log(mean(V[1:3])) + 2 * log(mean(V[4:5]))) / 5
  expect_equal(cu_rows(out)$init, exp(-centre), tolerance = 1e-10)
  expect_length(s301_said(setting(own, "catchability_unit", "uncentred"),
                          "verb_catchability_unit"), 1L)
  expect_no_match(s301_said(setting(own, "catchability_unit", "uncentred"),
                            "verb_catchability_unit"), "several series")
})

test_that("a fixed value is not converted, and the advice works", {
  cfg <- s301_config(estimate = character())
  error <- tryCatch(setting(cfg, "catchability_unit", "uncentred"), error = identity)
  expect_s3_class(error, "opal_verb_catchability_fixed")
  out <- cu_run_advice(conditionMessage(error), cfg)
  expect_identical(setting(out, "catchability_unit"), "uncentred")
  expect_true(cu_rows(out)$estimate)
  # Also from "uncentred".
  expect_error(setting(cu_edited(cfg), "catchability_unit", "centred"),
               class = "opal_verb_catchability_fixed")
})

test_that("an index that the likelihood leaves out is converted too, one without a value is not", {
  cfg <- cu_two()
  off <- s301_quiet(weights(cfg, "index", "late", use = FALSE))
  expect_equal(cu_rows(cu_unit(off)), cu_rows(cu_unit(cfg)), tolerance = 1e-14)
  expect_identical(cu_unit(off)$likelihood, off$likelihood)
  # A block without observations.
  blocks <- s301_quiet(vary(s301_config(index_years = 1:3, value = cu_value[1:3],
                                        sd = c(0.1, 0.2, 0.2)),
                            "catchability", "cpue", by_blocks(2004)))
  empty <- cu_rows(blocks)$version[2]
  said <- s301_said(out <- setting(blocks, "catchability_unit", "uncentred"),
                    "verb_catchability_unit")
  expect_match(said, sprintf("Not converted, because no observation uses it: '%s'", empty),
               fixed = TRUE)
  expect_identical(cu_rows(out)$init[2], cu_rows(blocks)$init[2])
})

test_that("a model that cannot be calculated gives the reason, and nothing is changed", {
  cfg <- s301_config()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "steepness", ]
  expect_error(setting(cfg, "catchability_unit", "uncentred"), "steepness",
               class = "opal_verb_catchability_unit")
  # form() goes on with 1, and says how to get the start later.
  said <- s301_said(out <- form(cu_edited(cfg), "catchability", "cpue", "estimated"),
                    "catchability_start_unknown")
  expect_match(said, "steepness", fixed = TRUE)
  expect_equal(unlist(cu_rows(out)[c("init", "lower", "upper")], use.names = FALSE),
               c(1, 0.001, 1000), tolerance = 1e-14)
  whole <- s301_config()
  whole$settings <- out$settings
  expect_equal(cu_rows(cu_run_advice(said, whole))$init,
               exp(mean(log(cu_value))) / (280 + 1e-6), tolerance = 1e-10)
  # The setting takes one of two values.
  expect_error(setting(s301_config(), "catchability_unit", "scaled"), class = "opal_setup_setting")
  expect_error(setting(s301_config(), "catchability_unit", "uncentred", target = "cpue"))
})

test_that("a default prior follows a new start with the SD of its unit", {
  cfg <- cu_restart(cu_unit(s301_config()))
  out <- s301_quiet(parameter_values(cfg, "catchability", init = 0.002))
  expect_identical(unlist(cu_rows(out)[c("prior_par1", "prior_par2")], use.names = FALSE),
                   c(0.002, 5))
  # One with the SD of the other unit is a user's.
  own <- s301_quiet(priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5))
  out <- s301_quiet(parameter_values(own, "catchability", init = 0.002))
  expect_identical(cu_rows(out)$prior_par1, cu_rows(own)$prior_par1)
})

# Presets --------------------------------------------------------------------------------------

test_that("both presets write \"centred\", in one place, and the default one can change", {
  data <- s301_config()$data
  config <- function(...) s301_quiet(opal_config(engine_data(), dt = 1,
                                                 catch_method = "harvest_rate", ...))
  for (preset in c("default", "legacy")) {
    cfg <- config(biology = engine_biology(), preset = preset)
    expect_identical(setting(cfg, "catchability_unit"), "centred", info = preset)
    expect_equal(cu_rows(cfg)$init, exp(mean(log(seq(1.2, 0.8, length.out = 5)))),
                 tolerance = 1e-14)
    expect_false("catchability_unit" %in% summary(cfg)$settings$setting)
    expect_true("catchability_unit" %in% summary(cu_unit(cfg))$settings$setting)
  }
  now <- config(biology = engine_biology())
  local_mocked_bindings(.opal_preset_catchability_unit = c(default = "uncentred",
                                                           legacy = "centred"))
  said <- s301_conditions(
    cfg <- opal_config(engine_data(), dt = 1, catch_method = "harvest_rate",
                       biology = engine_biology()))
  # As if the user had changed the setting.
  expect_equal(cfg, cu_unit(now), tolerance = 1e-12)
  expect_equal(cu_rows(cfg)$upper / cu_rows(cfg)$init, 1000, tolerance = 1e-12)
  expect_match(paste(said$text[said$class == "opal_config_default_derived"], collapse = " "),
               "over the unfished vulnerable stock at the starting values", fixed = TRUE)
  expect_match(said$text[said$class == "opal_config_default_priors"],
               "catchability lognormal SD 5", fixed = TRUE)
  expect_identical(setting(config(biology = engine_biology(), preset = "legacy"),
                           "catchability_unit"), "centred")
  # Without biology there is no stock to calculate.
  said <- s301_said(cfg <- opal_config(engine_data(), dt = 1, catch_method = "harvest_rate"),
                    "catchability_start_unknown")
  expect_length(said, 1L)
  expect_equal(cu_rows(cfg)$init, 1, tolerance = 1e-14)
  expect_identical(cu_rows(cfg)$prior_par2, 5)
  expect_identical(cu_rows(cfg)$origin, "default")
  said <- s301_said(opal_config(engine_data(), dt = 1, catch_method = "harvest_rate"),
                    "config_default_derived")
  expect_no_match(said, "catchability cpue", fixed = TRUE)
})

# opal_setup() ---------------------------------------------------------------------------------

test_that("setup says what the unit is, and 0.2.0's engine refuses \"uncentred\"", {
  cfg <- s301_config()
  out <- cu_unit(cfg)
  expect_length(s301_said(opal_setup(cfg, engine = "event_walk"), "setup_catchability_unit"), 0L)
  expect_match(s301_said(s <- opal_setup(out, engine = "event_walk"), "setup_catchability_unit"),
               "(catchability_unit = \"uncentred\"; the default preset has \"centred\")",
               fixed = TRUE)
  expect_identical(s$engine_inputs$options$catchability_unit, "uncentred")
  expect_message(suppressWarnings(opal_setup(out, engine = "event_walk")),
                 "Catchability is the index over the vulnerable stock",
                 class = "opal_setup_catchability_unit")
  expect_match(s301_said(old <- opal_setup(out), "setup_new_engine_only"),
               "the setting catchability_unit = \"uncentred\"", fixed = TRUE)
  expect_null(old$inputs)
  expect_error(s301_quiet(opal_obj(old)), "catchability_unit", class = "opal_condition")
  # An unknown unit does not run.
  inputs <- s$engine_inputs
  for (unit in list(NULL, "other")) {
    inputs$options["catchability_unit"] <- list(unit)
    expect_error(.opal_index_expected(rep(1, 5), inputs$parameters, inputs),
                 "catchability_unit is missing or unknown", fixed = TRUE)
  }
})

test_that("a fixed or shared value under \"centred\" gives advice that works", {
  cfg <- s301_config(estimate = character())
  said <- s301_said(opal_setup(cfg), "setup_catchability_centred")
  expect_match(said, "fixed: 'cpue'", fixed = TRUE)
  expect_identical(setting(cu_run_advice(said, cfg), "catchability_unit"), "uncentred")
  shared <- cu_two(one_q = TRUE)
  said <- s301_said(opal_setup(shared), "setup_catchability_centred")
  expect_match(said, "shared by several indices: 'early'", fixed = TRUE)
  out <- cu_run_advice(said, shared)
  expect_length(s301_said(opal_setup(out, engine = "event_walk"), "setup_catchability_centred"), 0L)
})

test_that("setup says when a start or its bounds are far from the level of the index", {
  id <- "setup_catchability_start"
  said <- function(cfg) s301_said(opal_setup(cfg, engine = "event_walk"), id)
  B0 <- function(cfg, value) {
    cfg$parameters$init[cfg$parameters$parameter == "B0"] <- value
    cfg
  }
  cfg <- cu_restart(cu_unit(s301_config()))
  expect_length(said(cfg), 0L)
  expect_length(said(B0(cfg, 660 * 5)), 0L)
  text <- said(B0(cfg, 660 * 20))
  expect_message(suppressWarnings(opal_setup(B0(cfg, 660 * 20), engine = "event_walk")),
                 "far from the level of the index", class = "opal_setup_catchability_start")
  expect_match(text, "cpue starts at", fixed = TRUE)
  again <- cu_run_advice(text, B0(cfg, 660 * 20))
  # The message gives 4 digits.
  expect_equal(cu_rows(again)$init, cu_rows(cfg)$init / 20, tolerance = 1e-3)
  expect_equal(cu_rows(again)$prior_par1, cu_rows(again)$init, tolerance = 1e-14)
  expect_equal(cu_rows(again)$upper / cu_rows(again)$init, 1000, tolerance = 1e-3)
  expect_length(said(again), 0L)
  # The unit edited in the table only: a value of 1, where 1 / 280 is the level.
  expect_length(said(cu_edited(s301_config())), 1L)
  # Bounds that leave the level out, on either side, with a start that is near it.
  q <- cu_rows(cfg)$init
  expect_length(said(s301_quiet(parameter_values(cfg, "catchability", init = q / 5, lower = q / 9,
                                                 upper = q / 4))), 1L)
  expect_length(said(s301_quiet(parameter_values(cfg, "catchability", init = q * 6, lower = q * 5,
                                                 upper = q * 9))), 1L)
  # A stock above the unfished one at the start, from strong recruitment: its level is lower.
  high <- cfg
  k <- high$parameters$parameter == "recruitment_deviation"
  high$parameters$init[k] <- 3
  seen <- s301_walk(rdev = rep(3, 5))$V
  expect_gt(mean(seen), 280 * 5)
  level <- exp(mean(log(cu_value))) / mean(seen)
  near <- s301_quiet(parameter_values(high, "catchability", init = level / 9))
  expect_length(said(near), 0L)
  expect_length(said(s301_quiet(parameter_values(high, "catchability", init = level / 11))), 1L)
  # The advice keeps a label, a prior and the bounds of the user where they hold the new start.
  tied <- s301_quiet(vary(cfg, "catchability", "cpue", by_blocks(2004)))
  k <- tied$parameters$parameter == "catchability"
  tied$parameters$share[k] <- "one"
  tied$parameters[k, c("prior_par1", "prior_par2")] <- list(0.004, 0.3)
  tied$parameters$upper[k] <- 0.5
  tied <- B0(tied, 660 * 20)
  text <- said(tied)
  new <- cu_run_advice(text, tied)
  expect_length(said(new), 0L)
  expect_identical(cu_rows(new)[c("share", "prior_par1", "prior_par2", "upper")],
                   cu_rows(tied)[c("share", "prior_par1", "prior_par2", "upper")])
  expect_identical(cu_rows(new)$init[1], cu_rows(new)$init[2])
  expect_lt(cu_rows(new)$init[1], cu_rows(tied)$init[1] / 10)
  # Two tied blocks, far from their mean level, the first not from its own: the calls move both.
  part <- s301_config(value = c(1.3, 1.1, 0.9, 0.05, 0.05))
  part <- s301_quiet(vary(part, "catchability", "cpue", by_blocks(2004)))
  part <- cu_edited(part)
  k <- part$parameters$parameter == "catchability"
  part$parameters$share[k] <- "one"
  part$parameters$init[k] <- 9 * exp(mean(log(c(1.3, 1.1, 0.9)))) / 280
  part$parameters$lower[k] <- 0.001 * part$parameters$init[k]
  part$parameters$upper[k] <- 1000 * part$parameters$init[k]
  text <- said(part)
  expect_match(text, "cpue_2001 starts at .* and cpue_2004 starts at")
  new <- cu_rows(cu_run_advice(text, part))
  expect_identical(new[1, c("init", "lower", "upper")], new[2, c("init", "lower", "upper")],
                   ignore_attr = TRUE)
  level <- (3 * mean(log(c(1.3, 1.1, 0.9))) + 2 * log(0.05)) / 5
  expect_equal(new$init[1], exp(level) / 280, tolerance = 1e-3)
  expect_no_error(s301_setup(cu_run_advice(text, part)))
  # One version of two indices: one call.
  two <- cu_edited(cu_two(one_q = TRUE))
  text <- said(two)
  expect_length(gregexpr("parameter_values(", text, fixed = TRUE)[[1L]], 1L)
  expect_length(said(cu_run_advice(text, two)), 0L)
  # Not for a stock that the catches have brought low, nor for a fixed value or the other unit.
  low <- s301_config(catch = c(150, 90, 60, 45, 40), value = c(1.3, 0.7, 0.4, 0.2, 0.1))
  expect_length(said(cu_unit(low)), 0L)
  late <- s301_config(catch = c(260, 56, 16, 6, 3), index_years = 4:5, value = cu_value[4:5],
                      sd = c(0.1, 0.4))
  expect_lt(mean(s301_walk(catch = c(260, 56, 16, 6, 3))$V[4:5]), 280 / 10)
  expect_length(said(cu_unit(late)), 0L)
  fixed <- cu_edited(s301_config(estimate = character()))
  expect_length(said(fixed), 0L)
  expect_length(said(B0(s301_config(), 660 * 20)), 0L)
})

# Format 2 -------------------------------------------------------------------------------------

test_that("a configuration of format 2 is the same model, with a message", {
  for (preset in c("default", "legacy")) {
    cfg <- s301_config(preset = preset)
    old <- cu_format_2(cfg)
    for (engine in c("0.2.0", "event_walk")) {
      said <- s301_said(s <- opal_setup(old, engine = engine), "setup_config_migrated")
      expect_match(said, "its model does not change", fixed = TRUE)
      expect_identical(s$messages$id[1L], "setup_config_migrated")
      new <- s301_setup(cfg, engine)
      expect_identical(s$config, cfg)
      expect_identical(s[["engine_inputs"]], new[["engine_inputs"]])
      expect_identical(s[["inputs"]], new[["inputs"]])
      expect_length(s301_said(opal_setup(cfg, engine = engine), "setup_config_migrated"), 0L)
    }
    expect_identical(setting(cu_run_advice(said, old), "catchability_unit"), "uncentred")
  }
  expect_message(suppressWarnings(opal_setup(cu_format_2(s301_config()))), "in format 2",
                 class = "opal_setup_config_migrated")
  # Also when the preset has the other unit: the q of the table is what it was.
  local_mocked_bindings(.opal_preset_catchability_unit = c(default = "uncentred",
                                                           legacy = "centred"))
  cfg <- s301_quiet(opal_setup(cu_format_2(s301_config()), engine = "event_walk"))$config
  expect_identical(setting(cfg, "catchability_unit"), "centred")
})

test_that("the change of unit makes a configuration of format 2 one of format 3", {
  cfg <- s301_config()
  expect_identical(cu_unit(cu_format_2(cfg)), cu_unit(cfg))
  # A unit that the table has already stays.
  given <- cu_unit(cfg)
  given$settings$value[given$settings$setting == "config_format"] <- list(2L)
  expect_identical(s301_setup(given)$config, cu_unit(cfg))
  # Format 1 and formats of a later opal are refused as before.
  for (format in c(1L, 4L)) {
    bad <- cu_format_2(cfg)
    bad$settings$value[bad$settings$setting == "config_format"] <- list(format)
    expect_error(s301_quiet(opal_setup(bad)), class = "opal_setup_config_format")
  }
})

test_that("a fit that was stored with format 2 works, also beside the new configuration", {
  cfg <- s301_config()
  fit <- s301_attach(cfg)
  # As an opal that knew format 2 only stored it.
  old <- local({
    local_mocked_bindings(.opal_config_format = 2L, .opal_migrate_config = function(cfg, ...) cfg)
    s301_attach(cu_format_2(cfg))
  })
  expect_null(setting(old$config, "catchability_unit"))
  expect_identical(old$fit$opt$objective, fit$fit$opt$objective)
  expect_equal(opal_catchability(old), opal_catchability(fit), tolerance = 1e-14)
  expect_no_error(s301_quiet(opal_estimates(old, cfg = cfg, sdreport = FALSE)))
  expect_error(s301_quiet(opal_estimates(old, cfg = cu_unit(cfg), sdreport = FALSE)),
               class = "opal_config_mismatch")
})

# opal_catchability() ----------------------------------------------------------------------------

test_that("opal_catchability() is the same in both units, by hand", {
  cfg <- s301_config()
  seen <- s301_walk()$V + 1e-6
  by_hand <- data.frame(index = 1L, fishery = 2L, rows = 5L, log_q_centred = 0.3,
                        centre = log(mean(seen)), q = exp(0.3) / mean(seen), index_name = "cpue",
                        fishery_name = "srv")
  centred <- s301_attach(cfg, 0.3)
  uncentred <- s301_attach(cu_unit(cfg), 0.3)
  expect_equal(opal_catchability(centred), by_hand, tolerance = 1e-10)
  expect_equal(opal_catchability(uncentred), by_hand, tolerance = 1e-10)
  # As the engine of 0.2.0 has it.
  expect_equal(opal_catchability(s301_quiet(opal_fit(s301_object(cfg, engine = "0.2.0")))),
               opal_catchability(s301_fit(cfg)), tolerance = 1e-5)
})

test_that("opal_catchability() has a row for each index and version, in their order", {
  fit <- s301_attach(cu_unit(cu_two()))
  q <- opal_catchability(fit)
  expect_identical(q$index_name, c("early", "late"))
  expect_identical(q$rows, 3:2)
  expect_equal(q$q, cu_rows(fit$config)$init, tolerance = 1e-12)
  # One q, two means.
  one <- opal_catchability(s301_attach(cu_unit(cu_two(one_q = TRUE))))
  expect_equal(one$q[1], one$q[2], tolerance = 1e-12)
  V <- s301_walk()$V + 1e-6
  expect_equal(one$centre, log(c(mean(V[1:3]), mean(V[4:5]))), tolerance = 1e-10)
  blocks <- s301_quiet(vary(s301_config(), "catchability", "cpue", by_blocks(2004)))
  expect_identical(opal_catchability(s301_attach(blocks))$index_name,
                   sprintf("cpue (%s)", cu_rows(blocks)$version))
  none <- s301_attach(cu_unit(cfg <- s301_quiet(weights(s301_config(estimate = "B0"), "index",
                                                        use = FALSE)), "centred"))
  expect_error(opal_catchability(none), class = "opal_catchability_no_index")
})

# Other functions ------------------------------------------------------------------------------

test_that("init_from() converts catchability at the estimates of the fit", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  other <- cu_unit(cfg)
  fits <- list(centred = s301_fit(cfg), uncentred = s301_fit(other),
               old = s301_quiet(opal_fit(s301_object(cfg, engine = "0.2.0"))))
  for (name in names(fits)) {
    fit <- fits[[name]]
    target <- if (name == "uncentred") cfg else other
    said <- s301_said(start <- init_from(target, fit), "init_from_catchability")
    expect_length(said, 1L)
    q <- opal_catchability(fit)
    expect_equal(cu_rows(start)$init, if (name == "uncentred") exp(q$log_q_centred) else q$q,
                 tolerance = 1e-12, info = name)
    # The start is the fit.
    expect_equal(cu_start_objective(start), fit$fit$opt$objective, tolerance = 1e-8, info = name)
    same <- if (name == "uncentred") other else cfg
    expect_length(s301_said(init_from(same, fit), "init_from_catchability"), 0L)
  }
})

test_that("init_from() converts catchability and takes the bias adjustment of one fit", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"))
  bias <- cfg$parameters$parameter == "recruitment_bias_adjustment"
  adjusted <- cfg
  adjusted$parameters$init[bias] <- c(0.1, 0.5, 0.8, 0.6, 0.2)
  fit <- s301_fit(adjusted)
  start <- s301_quiet(init_from(cu_unit(cfg), fit))
  expect_equal(start$parameters$init[bias], adjusted$parameters$init[bias], tolerance = 1e-12)
  expect_equal(cu_rows(start)$init, opal_catchability(fit)$q, tolerance = 1e-12)
  expect_equal(cu_start_objective(start), fit$fit$opt$objective, tolerance = 1e-8)
  # A catchability that `cfg` holds fixed stays, unless asked for.
  held <- cu_unit(cfg)
  q <- held$parameters$parameter == "catchability"
  held$parameters$estimate[q] <- FALSE
  expect_identical(cu_rows(s301_quiet(init_from(held, fit)))$init, cu_rows(held)$init)
  expect_equal(cu_rows(s301_quiet(init_from(held, fit, fixed = "replace")))$init,
               opal_catchability(fit)$q, tolerance = 1e-12)
})

test_that("init_from() converts the q of a parameter list in the configuration", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  old <- s301_quiet(opal_fit(s301_object(cfg, engine = "0.2.0"), newton_steps = 3))
  target <- cu_unit(cfg)
  # A poor start of B0, and a prior and bounds of the user: they stay.
  target$parameters$init[target$parameters$parameter == "B0"] <- 2000
  target <- s301_lognormal(target, "catchability", 0.005, 0.3)
  nameless <- old
  nameless$configuration <- NULL
  for (fit in list(old$fit$parameters, nameless)) {
    said <- s301_said(out <- init_from(target, fit), "init_from_catchability")
    expect_match(said, "converted in `cfg` at the values of the fit", fixed = TRUE)
    expect_equal(cu_rows(out)$init, opal_catchability(old)$q, tolerance = 1e-6)
    kept <- c("lower", "upper", "prior", "prior_par1", "prior_par2")
    expect_identical(cu_rows(out)[kept], cu_rows(target)[kept])
  }
  # Without catchability in it, there is nothing to convert.
  expect_length(s301_said(init_from(target, old$fit$parameters["log_B0"]),
                          "init_from_catchability"), 0L)
  # A model that cannot be calculated: the value of `cfg` stays, with the reason.
  broken <- target
  broken$parameters$init[broken$parameters$parameter == "natural_mortality"] <- -1
  said <- s301_said(out <- init_from(broken, old$fit$parameters), "init_from_catchability")
  expect_match(said, "'cpue' keeps the value of `cfg`, because the model cannot be calculated",
               fixed = TRUE)
  expect_identical(cu_rows(out)$init, cu_rows(broken)$init)
})

test_that("init_from() keeps or replaces a fixed q of the other unit as `fixed` says", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  target <- cu_unit(cfg)
  target$parameters$estimate[target$parameters$parameter == "catchability"] <- FALSE
  old <- s301_quiet(opal_fit(s301_object(cfg, engine = "0.2.0")))
  q <- opal_catchability(old)$q
  # A fit by name, one by position, and a parameter list.
  for (fit in list(s301_fit(cfg), old, old$fit$parameters)) {
    said <- s301_said(kept <- init_from(target, fit), "init_from_fixed")
    expect_match(said, "keeps its fixed values.*catchability")
    expect_identical(cu_rows(kept), cu_rows(target))
    given <- s301_quiet(init_from(target, fit, fixed = "replace"))
    expect_equal(cu_rows(given)$init, q, tolerance = 1e-4)
    expect_false(cu_rows(given)$estimate)
  }
})

test_that("init_from() gives a shared q one value in the other unit, whatever the fit had", {
  own <- cu_two()
  own <- s301_free(own, c("B0", "catchability"))
  # Versions of one value: 3 observations of "early", 2 of "late".
  one <- function(cfg) {
    k <- cfg$parameters$parameter == "catchability"
    first <- cu_rows(cfg)[1, ]
    for (name in c("init", "lower", "upper", "prior_par1", "prior_par2")) {
      cfg$parameters[[name]][k] <- first[[name]]
    }
    cfg$parameters$share[k] <- "one"
    cfg
  }
  configs <- list(centred = one(own), uncentred = one(cu_unit(own)))
  weight <- c(3, 2) / 5
  for (unit in names(configs)) {
    target <- configs[[setdiff(names(configs), unit)]]
    # A fit that shares q as well, and one with a value for each index.
    for (fit in list(s301_fit(configs[[unit]]), s301_fit(cu_unit(own, unit)))) {
      said <- s301_said(start <- init_from(target, fit), "init_from_catchability")
      expect_match(said, "In `cfg` 'early' and 'late' share a value", fixed = TRUE)
      q <- opal_catchability(fit)
      q <- if (unit == "centred") log(q$q) else q$log_q_centred
      expect_gt(abs(diff(q)), 0.01)
      expect_equal(log(cu_rows(start)$init), rep(sum(weight * q), 2), tolerance = 1e-10)
    }
  }
  # The fit has observations of one of them only: both take its value.
  fit <- s301_fit(own)
  few <- .opal_converted_catchability(c(early = 2, late = 3), data.frame(
    version = "early", rows = 3L, centre = log(4)), cu_rows(configs$uncentred), "uncentred")
  expect_identical(few$version, c("early", "late"))
  expect_equal(few$q, c(0.5, 0.5))
  # A parameter list with a value for each index, which is converted in `cfg`.
  old <- s301_quiet(opal_fit(s301_object(own, engine = "0.2.0"), newton_steps = 3))
  start <- s301_quiet(init_from(configs$uncentred, old$fit$parameters))
  expect_equal(cu_rows(start)$init, rep(exp(sum(weight * log(opal_catchability(old)$q))), 2),
               tolerance = 1e-6)
  # Without a share each keeps its own.
  start <- s301_quiet(init_from(cu_unit(own), fit))
  expect_equal(cu_rows(start)$init, opal_catchability(fit)$q, tolerance = 1e-10)
})

test_that("a fit without index observations leaves the value of the configuration", {
  cfg <- s301_config(estimate = "B0")
  cfg$data$indices$year <- cfg$data$indices$year - 10L
  cfg$data <- s301_quiet(opal_data(cfg$data))
  cfg$timing <- cfg$timing[cfg$timing$process != "index", ]
  old <- s301_attach(s301_object(cfg, engine = "0.2.0"))
  target <- cu_unit(s301_config())
  out <- s301_quiet(init_from(target, old))
  expect_identical(cu_rows(out)$init, cu_rows(target)$init)
})

test_that("a version without observations in the fit keeps the value of the configuration", {
  years <- s301_config(index_years = 1:3, value = cu_value[1:3], sd = c(0.1, 0.2, 0.2))
  blocks <- s301_quiet(vary(years, "catchability", "cpue", by_blocks(2004)))
  target <- cu_unit(blocks)
  said <- s301_said(start <- init_from(target, s301_attach(blocks, 0.2)), "init_from_no_values")
  expect_match(said, cu_rows(blocks)$version[2], fixed = TRUE)
  expect_identical(cu_rows(start)$init[2], cu_rows(target)$init[2])
  expect_false(cu_rows(start)$init[1] == cu_rows(target)$init[1])
})

test_that("opal_estimates() and opal_compare() know the unit", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  fits <- list(a = s301_fit(cfg), b = s301_fit(cu_unit(cfg)))
  unit <- function(fit) {
    e <- s301_quiet(opal_estimates(fit, sdreport = FALSE))
    e$unit[e$parameter == "catchability"]
  }
  expect_identical(unit(fits$a), NA_character_)
  expect_identical(unit(fits$b), "per 1000s")
  weight <- cu_unit(s301_config(index_units = "weight"))
  expect_identical(unit(s301_attach(weight)), "per t")
  said <- s301_said(out <- opal_compare(a = fits$a, b = fits$b, parameters = TRUE),
                    "compare_estimates")
  expect_match(said, "cpue:catchability (per 1000s, no unit)", fixed = TRUE)
  expect_equal(out$max_abs_par_diff[2], 0, tolerance = 1e-5)
  expect_output(print(out), "catchability unit: centred (a); uncentred (b)", fixed = TRUE)
  # A prior with the same numbers is on another quantity.
  prior <- lapply(list(a = cfg, b = cu_edited(cfg)), function(x) {
    s301_attach(s301_lognormal(x, "catchability", 1, 1.5))
  })
  expect_match(s301_quiet(opal_compare(prior, what = "objective"))$differs[2], "prior",
               fixed = TRUE)
  # Alone, the unit changes nothing in the objective.
  expect_lt(abs(diff(out$objective)), 1e-8)
})
