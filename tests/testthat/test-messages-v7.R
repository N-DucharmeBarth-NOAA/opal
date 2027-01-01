# Messages of opal_setup(engine = "event_walk") and of the import (#301, last part;
# design section 7). Each has an id, a row in CONFIG-SPEC and advice that works as printed.

# The conditions of `id` that `expr` gives, as text.
said <- function(expr, id) {
  text <- character()
  withCallingHandlers(expr, opal_condition = function(c) {
    if (inherits(c, paste0("opal_", id))) text <<- c(text, conditionMessage(c))
    if (inherits(c, "message")) invokeRestart("muffleMessage")
    if (inherits(c, "warning")) invokeRestart("muffleWarning")
  })
  text
}

walk <- function(cfg) opal_setup(cfg, engine = "event_walk")

# A stock with weight at age, with or without the length-weight relationship, that a fleet with
# selectivity at length fishes. Three ages, lengths of 50, 75 and 90 cm.
weight_at_age_config <- function(length_weight = NULL, units = "t", preset = "default") {
  data <- opal_data(
    catch = data.frame(fleet = c("net", "line"), year = rep(2001:2003, each = 2), value = 5,
                       units = units),
    indices = data.frame(index = "cpue", fleet = "line", year = 2001:2003,
                         value = c(1.2, 1, 0.9), sd_log = 0.2))
  bio <- biology(natural_mortality = 0.4, growth = c(L1 = 50, L2 = 90, k = 0.5, A1 = 1, A2 = 3),
                 growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5),
                 weight = c(1, 3, 4), length_weight = length_weight, steepness = 0.75, n_age = 3)
  s301_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                         preset = preset, length_bins = c(start = 20, width = 5, count = 25)))
}

test_that("setup says when weight at age hides that a fleet takes the longer fish of an age", {
  text <- said(walk(weight_at_age_config()), "setup_weight_of_selected")
  expect_length(text, 1L)
  expect_match(text, "'line' and 'net' select by length within an age class, but", fixed = TRUE)
  expect_match(text, "Give biology() `length_weight` as well as `weight`.", fixed = TRUE)
  suppressWarnings(expect_message(walk(weight_at_age_config()),
                                  class = "opal_setup_weight_of_selected"))
  # The advice works.
  relationship <- c(a = 1e-5, b = 3)
  expect_length(said(walk(weight_at_age_config(relationship)), "setup_weight_of_selected"), 0L)
  # Nothing in weight, selectivity at age, and the rule of 0.2.0: nothing to say.
  numbers <- weight_at_age_config(units = "numbers")
  numbers$data$indices$units <- "numbers"
  expect_length(said(walk(numbers), "setup_weight_of_selected"), 0L)
  by_age <- s301_quiet(form(weight_at_age_config(), "selectivity_age", form = "logistic"))
  expect_length(said(walk(by_age), "setup_weight_of_selected"), 0L)
  expect_length(said(walk(weight_at_age_config(preset = "legacy")), "setup_weight_of_selected"),
                0L)
})

# The selectivity at length of one fleet of weight_at_age_config(), given by hand.
with_curve <- function(cfg, version, l50, width = 5) {
  k <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == version
  cfg$parameters$init[k] <- c(l50, width)
  cfg$parameters$lower[k] <- c(-1e4, 0)
  cfg$parameters$upper[k] <- 1e4
  cfg
}

test_that("the message on selected fish names the fleets for which it matters", {
  logistic <- s301_quiet(form(weight_at_age_config(), "selectivity_length", form = "logistic"))
  text <- function(cfg) said(walk(cfg), "setup_weight_of_selected")
  # A curve that takes everything has nothing to select.
  all <- with_curve(with_curve(logistic, "net", 1), "line", 1)
  expect_length(text(all), 0L)
  one <- text(with_curve(all, "net", 70))
  expect_match(one, "'net' selects by length within an age class, but", fixed = TRUE)
  expect_no_match(one, "line")
  # Only an index in weight: the fleet's catch is in numbers.
  index <- with_curve(all, "line", 70)
  index$data$catch$units <- "numbers"
  index$data$fleets$units <- "numbers"
  index$data$indices$units <- "t"
  expect_match(text(index), "'line' selects by length", fixed = TRUE)
  # A weight by length knows the longer fish.
  by_length <- with_curve(all, "net", 70)
  by_length$versions$basis[by_length$versions$quantity == "weight"] <- "length"
  weight <- by_length$parameters[by_length$parameters$quantity == "weight", ][1, ]
  by_length$parameters <- rbind(
    by_length$parameters[by_length$parameters$quantity != "weight", ],
    do.call(rbind, lapply(1:25, function(i) {
      weight$index <- i
      weight$init <- 1e-5 * (17.5 + 5 * i)^3
      weight
    })))
  expect_length(text(by_length), 0L)
})

test_that("a curve that takes nothing on the length bins is not the error that setup reports", {
  # The logistic curve is 0 in every bin: 400 cm, with bins to 145 cm.
  cfg <- s301_quiet(form(weight_at_age_config(), "selectivity_length", form = "logistic"))
  cfg <- with_curve(with_curve(cfg, "net", 400, 1), "line", 1)
  expect_s3_class(s301_setup(cfg), "opal_setup")
  expect_length(said(walk(cfg), "setup_weight_of_selected"), 0L)
  # Beside a fleet that does select.
  cfg <- with_curve(cfg, "line", 70)
  expect_match(said(walk(cfg), "setup_weight_of_selected"), "only. 'line' selects", fixed = TRUE)
})

test_that("a fleet that takes the shorter fish of an age selects by length too", {
  inputs <- s301_setup(weight_at_age_config())$engine_inputs
  local_mocked_bindings(.opal_engine_selectivity_curve = function(version, parameters, inputs) {
    1 / (1 + exp((inputs$length_bins$mid - 60) / 3))
  })
  expect_gt(length(.opal_selects_by_length(inputs)), 0L)
})

test_that("a curve is judged with the growth of the partitions and steps that it is used in", {
  inputs <- s301_setup(weight_at_age_config())$engine_inputs
  # Two partitions, each with its growth and its curve. `long` has all its fish in one bin, where
  # no curve can select, and `wide` a curve that takes all.
  inputs$partition_sets <- list(all = 1:2, wide = 1L, long = 2L)
  inputs$biology <- inputs$biology[c(1, 1), ]
  inputs$biology$partition_set <- 2:3
  uses <- .opal_engine_selectivity_uses(inputs)
  number <- uses$selectivity[uses$in_weight][1]
  curve <- inputs$selectivity[inputs$selectivity$selectivity == number, ][c(1, 1), ]
  curve$partition_set <- 2:3
  curve$at_length <- c(101L, 102L)
  inputs$selectivity <- curve
  one <- uses[uses$in_weight & uses$selectivity == number, ][1, ]
  bins <- nrow(inputs$length_bins)
  steep <- 102L
  local_mocked_bindings(
    .opal_engine_selectivity_uses = function(inputs) one,
    .opal_engine_growth_at_age = function(row, parameters, inputs, ...) row$partition_set,
    .opal_engine_key = function(growth, inputs) {
      key <- matrix(0, bins, 3)
      if (growth == 2L) key[1:2, ] <- 0.5 else key[bins, ] <- 1
      key
    },
    .opal_engine_selectivity_curve = function(version, parameters, inputs) {
      if (version == steep) seq_len(bins) else rep(1, bins)
    })
  expect_length(.opal_selects_by_length(inputs), 0L)
  steep <- 101L
  expect_length(.opal_selects_by_length(inputs), 1L)
})

test_that("an age class of which a fleet takes almost nothing does not count", {
  inputs <- s301_setup(weight_at_age_config())$engine_inputs
  bins <- nrow(inputs$length_bins)
  # Age 1 is half in the first and half in the second bin, the others in the last one. Of the
  # second bin the fleet takes `few` and of the first a third of that, so its fish of age 1 are
  # longer than the average one.
  key <- matrix(0, bins, 3)
  key[1:2, 1] <- 0.5
  key[bins, 2:3] <- 1
  few <- 0.001
  local_mocked_bindings(
    .opal_engine_key = function(growth, inputs) key,
    .opal_engine_selectivity_curve = function(version, parameters, inputs) {
      c(few / 3, few, rep(1, bins - 2))
    })
  expect_length(.opal_selects_by_length(inputs), 0L)
  few <- 0.1
  expect_gt(length(.opal_selects_by_length(inputs)), 0L)
})

test_that("what the message says is what the engine does", {
  curves <- function(cfg) {
    inputs <- .opal_object_inputs(s301_object(cfg))
    .opal_engine_curves(inputs$parameters, inputs)
  }
  without <- curves(weight_at_age_config())
  at_age <- without$selectivity[[1L]][[1L]][, 1L]
  expect_equal(without$selected_weight[[1L]][[1L]][, 1L], at_age * c(1, 3, 4), tolerance = 1e-12)
  with <- curves(weight_at_age_config(c(a = 1e-5, b = 3)))
  expect_equal(with$selectivity[[1L]][[1L]][, 1L], at_age)
  # A logistic curve takes the longer fish of the youngest age, which weigh more than 1.
  expect_gt(with$selected_weight[[1L]][[1L]][1L, 1L], 1.01 * at_age[1L])
})

test_that("setup refuses a prior on random deviations, under the default preset", {
  cfg <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)
  with_prior <- function(cfg, ...) {
    s301_quiet(priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 0.6, ...))
  }
  errors <- tryCatch(s301_quiet(walk(with_prior(s301_random(cfg)))), opal_setup_errors = identity)
  expect_match(conditionMessage(errors), "'recruitment_deviation' has 5 elements with a prior")
  expect_s3_class(errors, "opal_setup_prior_random")
  # The call that it prints, as printed.
  cfg <- with_prior(s301_random(cfg))
  eval(parse(text = sub(".*Remove the prior: (.*)\\.\\s*$", "\\1",
                        grep("Remove the prior", strsplit(conditionMessage(errors), "\n")[[1L]],
                             value = TRUE))))
  expect_no_error(s301_setup(cfg))
  # A penalised deviation may have one; so may a random one whose prior has no weight.
  free <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)
  expect_no_error(s301_setup(with_prior(free)))
  expect_no_error(s301_setup(with_prior(s301_random(free), lambda = 0)))
  off <- weights(with_prior(s301_random(free)), "prior", lambda = 0)
  expect_no_error(s301_setup(off))
  # One that is held is a constant; a single one is "1 element".
  held <- function(k) {
    cfg <- with_prior(s301_random(free))
    dev <- which(cfg$parameters$parameter == "recruitment_deviation")
    cfg$parameters$estimate[dev[k]] <- FALSE
    tryCatch(s301_setup(cfg), opal_setup_errors = conditionMessage)
  }
  expect_match(held(1L), "has 4 elements with a prior")
  expect_match(held(1:4), "has 1 element with a prior")
  expect_s3_class(held(1:5), "opal_setup")
  # The fits of 0.2.0 stay.
  legacy <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1,
                        preset = "legacy")
  expect_no_error(s301_setup(with_prior(s301_random(legacy))))
  expect_no_error(s301_setup(with_prior(s301_random(free)), engine = "0.2.0"))
})

test_that("a prior that is the only density of random effects is accepted", {
  # Catchability as a random effect has no other distribution than its prior.
  q <- s301_lognormal(s301_config(estimate = c("B0", "catchability")), "catchability", 1, 0.5)
  q$parameters$random[q$parameters$parameter == "catchability"] <- TRUE
  expect_no_error(s301_setup(q))
  # The density of the deviations as their prior, with their own at 0, is the usual model: with
  # sigma_r 0.6 and no bias adjustment both are normal(0, 0.6).
  model <- function(rec_lambda, prior) {
    cfg <- s301_random(s301_config(estimate = c("B0", "recruitment_deviation"),
                                   rec_lambda = rec_lambda))
    cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 0
    if (prior) {
      cfg <- s301_quiet(priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0,
                               par2 = 0.6))
    }
    obj <- opal_rtmb(s301_object(cfg))
    as.numeric(obj$fn(obj$par))
  }
  expect_equal(model(0, TRUE), model(1, FALSE), tolerance = 1e-8)
  expect_error(model(1, TRUE), class = "opal_setup_prior_random")
})

test_that("each kind of deviation is judged by the weight of its own density", {
  deviation <- function(parameter, n) {
    data.frame(parameter = rep(parameter, n), random = TRUE, estimate = TRUE, prior = "normal",
               prior_lambda = 1)
  }
  refused <- function(recruitment, initial) {
    cfg <- s301_config()
    cfg$parameters <- rbind(deviation("recruitment_deviation", 5), deviation("initial_deviation", 2))
    cfg <- weights(cfg, "recruitment", lambda = recruitment)
    cfg <- weights(cfg, "initial_recruitment", lambda = initial)
    text <- character()
    .opal_setup_check_prior_random(cfg, function(id, x) text <<- c(text, x))
    c(any(grepl("^'recruitment_deviation' has 5", text)),
      any(grepl("^'initial_deviation' has 2", text)), length(text) > 2L)
  }
  expect_identical(refused(1, 1), c(TRUE, TRUE, FALSE))
  expect_identical(refused(0, 1), c(FALSE, TRUE, FALSE))
  expect_identical(refused(1, 0), c(TRUE, FALSE, FALSE))
  expect_identical(refused(0, 0), c(FALSE, FALSE, FALSE))
})

test_that("setup says what the youngest age class leaves out, on the new engine only", {
  # Survival 0.8 and 0.5, plus group 1 / (1 - 0.6): numbers 1, 0.8, 0.4 / 0.4 = 1. Spawning
  # output 1 x 1, 0.8 x 2 and 1 x 5, so 1 of 7.6 is 13%.
  cfg <- s301_config()
  k <- cfg$parameters$parameter == "fecundity"
  cfg$parameters$init[k] <- c(1, 2, 5)
  text <- said(walk(cfg), "setup_spawning_youngest")
  expect_match(text, "the youngest age class, 13% of", fixed = TRUE)
  expect_length(said(opal_setup(cfg), "setup_spawning_youngest"), 0L)
  expect_length(said(walk(s301_config()), "setup_spawning_youngest"), 0L)
  cfg$parameters$init[k] <- c(1, 1e-9, 0)
  expect_match(said(walk(cfg), "setup_spawning_youngest"), "class, over 99% of", fixed = TRUE)
  cfg$parameters$init[k] <- c(1, 0, 0)
  expect_error(s301_setup(cfg), class = "opal_setup_spawning_youngest_only")
  # 199 of 200, a share of exactly 0.995.
  cfg <- s301_config()
  cfg$parameters$init[cfg$parameters$parameter == "natural_mortality"] <- c(0, 0, log(2))
  cfg$parameters$init[k] <- c(199, 1, 0)
  expect_match(said(walk(cfg), "setup_spawning_youngest"), "class, over 99% of", fixed = TRUE)
  # Without mortality the plus group has no end: one problem, not two.
  cfg <- s301_config()
  cfg$parameters$init[cfg$parameters$parameter == "natural_mortality"] <- 0
  errors <- tryCatch(s301_setup(cfg), opal_setup_errors = identity)
  expect_match(conditionMessage(errors), "Natural mortality at the terminal age is 0")
  expect_no_match(conditionMessage(errors), "youngest")
})

test_that("a stock without spawning output is an error on both engines, which names what it has", {
  cfg <- s301_config()
  set <- function(cfg, parameter, value) {
    cfg$parameters$init[cfg$parameters$parameter == parameter] <- value
    cfg
  }
  none <- set(set(cfg, "maturity", c(0, 0, 1)), "fecundity", c(1, 1, 0))
  for (engine in c("event_walk", "0.2.0")) {
    errors <- tryCatch(s301_setup(none, engine), opal_setup_errors = conditionMessage)
    expect_match(errors, "Spawning output is zero at every age", info = engine)
    expect_match(errors, "Maturity, fecundity and the sex ratio", info = engine)
  }
  # The youngest class alone is enough for 0.2.0.
  expect_s3_class(s301_setup(set(cfg, "fecundity", c(1, 0, 0)), "0.2.0"), "opal_setup")
  # A spawning potential takes the place of the three.
  given <- given0 <- s301_setup(cfg)$engine_inputs
  given$biology$spawning_potential <- 1L
  curves <- .opal_engine_curves
  potential <- c(0, 0, 0)
  local_mocked_bindings(.opal_engine_curves = function(...) {
    out <- curves(given0$parameters, given0)
    out$biology[[1L]]$spawning_potential[] <- potential
    out
  })
  expect_error(.opal_engine_youngest_spawning(given), "`spawning_potential`")
  potential <- c(1, 0, 0)
  expect_error(.opal_engine_youngest_spawning(given), "Check the spawning potential at age")
  expect_error(.opal_engine_youngest_spawning(given0), "Check maturity and fecundity at age")
})

test_that("weight samples out of use need no length-weight relationship on the new engine", {
  cfg <- weight_at_age_config()
  cfg$data$compositions <- opal_data(
    catch = data.frame(fleet = "net", year = 2001, value = 5, units = "t"),
    compositions = data.frame(fleet = "net", type = "weight", year = 2002, bin_lower = c(0, 2, 4),
                              bin_upper = c(2, 4, 8), count = c(5, 9, 2)))$compositions
  use <- function(cfg, use) {
    row <- s301_quiet(opal_config(opal_data(
      catch = cfg$data$catch[cfg$data$catch$fleet == "net", ],
      compositions = cfg$data$compositions), dt = 1, catch_method = "harvest_rate"))$likelihood
    row <- row[row$component == "weight_composition", ]
    row$use <- use
    cfg$likelihood <- rbind(cfg$likelihood, row)
    cfg$timing <- rbind(cfg$timing, s301_quiet(opal_config(opal_data(
      catch = cfg$data$catch[cfg$data$catch$fleet == "net", ],
      compositions = cfg$data$compositions), dt = 1, catch_method = "harvest_rate"))$timing |>
        subset(process == "composition"))
    cfg
  }
  expect_no_error(s301_setup(use(cfg, FALSE)))
  used <- tryCatch(s301_setup(use(cfg, TRUE)), opal_setup_errors = identity)
  expect_match(conditionMessage(used), "No length_weight version applies")
  old <- tryCatch(s301_setup(use(cfg, FALSE), engine = "0.2.0"), opal_setup_errors = identity)
  expect_match(conditionMessage(old), "No length_weight version applies")
})

test_that("weight samples ask for a length-weight relationship only where the model uses them", {
  model <- function(year, use = c(net = TRUE, line = TRUE)) {
    data <- opal_data(
      catch = data.frame(fleet = c("net", "line"), year = rep(2001:2003, each = 2), value = 5,
                         units = "t"),
      compositions = data.frame(fleet = rep(c("net", "line"), each = 3), type = "weight",
                                year = rep(year, each = 3), bin_lower = c(0, 2, 4),
                                bin_upper = c(2, 4, 8), count = c(5, 9, 2)))
    bio <- biology(natural_mortality = 0.4, growth = c(L1 = 50, L2 = 90, k = 0.5, A1 = 1, A2 = 3),
                   growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
                   length_weight = NULL, steepness = 0.75, n_age = 3)
    cfg <- s301_quiet(opal_config(data, first_year = 2001, last_year = 2003, dt = 1,
                                  catch_method = "harvest_rate", biology = bio,
                                  length_bins = c(start = 20, width = 5, count = 25)))
    for (fleet in names(use)) {
      cfg <- s301_quiet(weights(cfg, "weight_composition", target = fleet, use = use[[fleet]]))
    }
    found <- character()
    .opal_setup_check_biology(cfg, function(id, text) found <<- c(found, text), new = TRUE)
    any(grepl("No length_weight version", found))
  }
  expect_true(model(c(2002, 2002)))
  expect_true(model(c(2002, 2002), c(net = TRUE, line = FALSE)))
  expect_true(model(c(2002, 2002), c(net = FALSE, line = TRUE)))
  expect_false(model(c(2002, 2002), c(net = FALSE, line = FALSE)))
  # Samples of a year before the model are not used, whatever the likelihood row says.
  expect_false(model(c(2000, 2000)))
  expect_true(model(c(2000, 2002)))
  expect_false(model(c(2000, 2002), c(net = TRUE, line = FALSE)))
})

test_that("the import names catches below 0, which it leaves out", {
  source <- setup_legacy_sources()$opakapaka
  import <- function(data) {
    opal_from_legacy(data, source$calendar, source$parameters, source$map)
  }
  expect_length(said(import(source$data), "legacy_catch_negative"), 0L)
  data <- source$data
  # Step 3 is 1951. A catch of 0 is a catch of nothing and needs no message.
  data$catch_obs_ysf[3, 1, 2] <- -1
  data$catch_obs_ysf[4, 1, 2] <- 0
  text <- said(cfg <- import(data), "legacy_catch_negative")
  expect_match(text, "1 catch value below 0 is not imported: 'fleet_2' in 1951, month 1 (-1).",
               fixed = TRUE)
  expect_false(any(cfg$data$catch$fleet == "fleet_2" & cfg$data$catch$year %in% 1951:1952))
  data$catch_obs_ysf[2, 1, 1] <- -99
  expect_match(said(import(data), "legacy_catch_negative"),
               "2 catch values below 0 are not imported: 'fleet_1' in 1950, month 1 (-99) and",
               fixed = TRUE)
  # By fleet, then by time: the later step of the first fleet comes first.
  data <- source$data
  data$catch_obs_ysf[2, 1, 2] <- data$catch_obs_ysf[3, 1, 1] <- -1
  expect_match(said(import(data), "legacy_catch_negative"),
               "'fleet_1' in 1951, month 1 (-1) and 'fleet_2' in 1950", fixed = TRUE)
})

test_that("the import says when creep would follow rows and not time", {
  source <- setup_legacy_sources()$opakapaka
  import <- function(data, creep, map = source$map) {
    parameters <- source$parameters
    parameters$cpue_creep[] <- creep
    opal_from_legacy(data, source$calendar, parameters, map)
  }
  data <- source$data
  first <- which(data$cpue_data$index == 1)[1:2]
  data$cpue_data[first, ] <- data$cpue_data[rev(first), ]
  expect_length(said(import(source$data, 0.01), "legacy_creep_order"), 0L)
  expect_length(said(import(data, 0), "legacy_creep_order"), 0L)
  text <- said(cfg <- import(data, 0.01), "legacy_creep_order")
  expect_match(text, "The rows of 'index_1' are not in order of time", fixed = TRUE)
  expect_match(text, "sort `data$cpue_data` by `ts` before opal_from_legacy()", fixed = TRUE)
  # The source may have no months, and the advice works there.
  months <- data
  months$cpue_data$month <- NULL
  expect_match(said(import(months, 0.01), "legacy_creep_order"), "by `ts` before", fixed = TRUE)
  # An index that no engine uses makes no difference.
  unused <- data
  unused$cpue_switch <- 0
  expect_length(said(import(unused, 0.01), "legacy_creep_order"), 0L)
  cfg <- s301_quiet(weights(import(data, 0.01), "index", target = "index_1", use = FALSE))
  expect_length(said(opal_setup(cfg), "legacy_creep_order"), 0L)
  # Creep that is estimated from 0 is creep too.
  cfg <- s301_quiet(import(data, 0))
  k <- cfg$parameters$parameter == "index_creep" & cfg$parameters$target == "index_1"
  expect_length(said(opal_setup(cfg), "legacy_creep_order"), 0L)
  cfg$parameters$estimate[k] <- TRUE
  expect_length(said(.opal_legacy_message_creep(cfg), "legacy_creep_order"), 1L)
  # Given after the import, setup says it, for both engines.
  cfg$parameters$estimate[k] <- FALSE
  cfg$parameters$init[k] <- 0.01
  expect_length(said(opal_setup(cfg), "legacy_creep_order"), 1L)
  expect_length(said(walk(cfg), "legacy_creep_order"), 1L)
  # Not where the adapter sorts the rows: of a configuration that is no import, or not any more.
  other <- cfg
  other$legacy <- NULL
  expect_length(said(opal_setup(other), "legacy_creep_order"), 0L)
  other <- cfg
  other$data$indices <- other$data$indices[-nrow(other$data$indices), ]
  expect_length(said(opal_setup(other), "legacy_creep_order"), 0L)
  cfg <- s301_quiet(import(data, 0.01))
  # Creep in the other index only.
  expect_length(said(import(data, c(0, 0.01)), "legacy_creep_order"), 0L)
  # The message is right: the engines differ, and sorted as it advises they agree.
  start <- function(cfg, engine) {
    obj <- opal_rtmb(s301_object(cfg, engine = engine))
    as.numeric(obj$fn(obj$par))
  }
  expect_gt(abs(start(cfg, "event_walk") - start(cfg, "0.2.0")), 1e-4)
  data$cpue_data <- data$cpue_data[order(data$cpue_data$index, data$cpue_data$ts), ]
  sorted <- s301_quiet(import(data, 0.01))
  expect_equal(start(sorted, "event_walk"), start(sorted, "0.2.0"), tolerance = 1e-10)
})

# Opakapaka with two values of index 1 in the first step, of the months `months`, in this order, and
# creep. `after`: a later step comes before them.
creep_in_step <- function(months, year_start = 1, after = FALSE) {
  source <- setup_legacy_sources()$opakapaka
  rows <- source$data$cpue_data
  first <- which(rows$index == 1)[1]
  two <- rows[c(first, first), ]
  two$month <- months
  two$value <- two$value * c(1, 1.3)
  rest <- rows[-first, ]
  source$data$cpue_data <- if (after) {
    later <- which(rest$index == 1)[1]
    rbind(rest[later, ], two, rest[-later, ])
  } else rbind(two, rest)
  source$parameters$cpue_creep[] <- 0.05
  source$calendar <- list(first_year = 1949, dt = 1, year_start_month = year_start)
  source
}
creep_import <- function(x) opal_from_legacy(x$data, x$calendar, x$parameters, x$map)
start_value <- function(cfg, engine) {
  obj <- opal_rtmb(s301_object(cfg, engine = engine))
  as.numeric(obj$fn(obj$par))
}
engines_differ <- function(cfg) {
  abs(start_value(cfg, "event_walk") - start_value(cfg, "0.2.0")) > 1e-6
}

test_that("months of one step count for the order of creep, and the advice works on them", {
  for (start in c(1, 10)) {
    # February of 1949 is after October of 1948 in a model year that starts in October.
    wrong <- if (start == 1) c(8, 2) else c(2, 10)
    x <- creep_in_step(wrong, start)
    text <- said(cfg <- creep_import(x), "legacy_creep_order")
    expect_match(text, "by `ts`, and within a step from its first month to its last, before",
                 fixed = TRUE)
    expect_true(engines_differ(cfg))
    # Sorted as it says.
    d <- x$data$cpue_data
    x$data$cpue_data <- d[order(d$index, d$ts, (d$month - start) %% 12), ]
    expect_length(said(cfg <- creep_import(x), "legacy_creep_order"), 0L)
    expect_false(engines_differ(cfg))
  }
})

test_that("an import keeps the order of its source also where a step has several values", {
  x <- creep_in_step(c(2, 8), after = TRUE)
  expect_length(said(cfg <- creep_import(x), "legacy_creep_order"), 1L)
  given <- s301_setup(cfg, "0.2.0")$inputs$data$cpue_data
  expect_identical(given$value, x$data$cpue_data$value)
  expect_true(engines_differ(cfg))
})

test_that("rows of a configuration count creep in order of time, within a step too, on both engines", {
  data <- opal_data(
    catch = data.frame(fleet = "net", year = 2001:2004, value = 5, units = "t"),
    indices = data.frame(index = "cpue", fleet = "net", year = c(2001, 2001, 2002:2004),
                         month = c(8, 3, 6, 6, 6), value = c(1.3, 1, 1.1, 0.9, 0.8), sd_log = 0.2,
                         units = "t"))
  bio <- biology(natural_mortality = 0.4, growth = c(L1 = 50, L2 = 90, k = 0.5, A1 = 1, A2 = 3),
                 growth_cv = 0.1, maturity = c(0, 1, 1), length_weight = c(a = 1e-5, b = 3),
                 steepness = 0.75, n_age = 3)
  cfg <- s301_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                                preset = "legacy",
                                length_bins = c(start = 20, width = 5, count = 25)))
  expect_false(engines_differ(cfg))
  cfg$parameters$init[cfg$parameters$parameter == "index_creep"] <- 0.1
  expect_length(said(opal_setup(cfg), "legacy_creep_order"), 0L)
  given <- s301_setup(cfg, "0.2.0")$inputs$data$cpue_data
  expect_identical(given$month, c(3, 8, 6, 6, 6))
  expect_false(engines_differ(cfg))
})

test_that("the warning on mortality off the bins compares with the bin at the right end", {
  cfg <- engine_mortality_at_length(engine_config())
  engine <- .opal_engine_inputs(cfg)
  engine$length_bins$lower <- seq(300, by = 10, length.out = nrow(engine$length_bins))
  engine$length_bins$upper <- engine$length_bins$lower + 10
  engine$length_bins$mid <- engine$length_bins$lower + 5
  # Mortality by length that is 0.2 in the first bin and 0.4 in the last: all fish are below.
  local_mocked_bindings(.opal_engine_quantity_curve = function(...) {
    seq(0.2, 0.4, length.out = nrow(engine$length_bins))
  })
  m <- rep(0.19999, engine$options$n_age)
  expect_match(.opal_setup_mortality_off_bins(engine, 1L, m, TRUE), "gets 0.19999", fixed = TRUE)
  m[] <- 0.39999
  expect_match(.opal_setup_mortality_off_bins(engine, 1L, m, TRUE), "gets 0.4 ?", perl = TRUE)
})

test_that("a mortality just below the one given is not shown as the same number", {
  expect_identical(unname(.opal_format_apart(c(0.129, 0.13499, 0.135), c(0.135, 0.135, 0.135))),
                   c("0.129", "0.13499", "0.135"))
  expect_identical(unname(.opal_format_apart(0.1349996, 0.135)), "0.1349996")
})

test_that("the summary of an object names the forms of its curves", {
  x <- s301_object(setup_legacy_config("opakapaka"))
  forms <- summary(x)$forms
  expect_identical(forms$form[forms$quantity == "growth"], "von_bertalanffy")
  expect_identical(forms$form[forms$name == "fleet_3"], "double_normal")
  expect_output(print(summary(x)), paste(
    "Forms: growth von_bertalanffy; growth variability cv; selectivity length logistic",
    "('fleet_1' and 'fleet_2'); selectivity length double_normal ('fleet_3')"), fixed = TRUE)
  old <- summary(s301_object(setup_legacy_config("opakapaka"), engine = "0.2.0"))
  expect_null(old$forms)
  expect_false(any(grepl("Forms", capture.output(print(old)))))
})

test_that("a tape without random effects is given none, not an empty set of names", {
  seen <- list()
  testthat::local_mocked_bindings(MakeADFun = function(..., random) {
    seen <<- c(seen, list(random))
    stop("enough")
  }, .package = "RTMB")
  x <- s301_object(s301_config(), engine = "0.2.0")
  build <- function(random) {
    try(.opal_make_tape(x, x$parameters, x$map, random, silent = TRUE), silent = TRUE)
  }
  build(character())
  build("rdev_y")
  expect_identical(seen, list(NULL, "rdev_y"))
  # The new engine also leaves out a block of which every element is fixed.
  seen <- list()
  fixed <- s301_object(s301_random(s301_config(preset = "legacy")))
  expect_identical(fixed$random, "rdev_est")
  try(opal_rtmb(fixed, fresh = TRUE), silent = TRUE)
  free <- s301_object(s301_random(s301_config(estimate = "recruitment_deviation", preset = "legacy")))
  try(opal_rtmb(free, fresh = TRUE), silent = TRUE)
  expect_null(seen[[1L]])
  expect_identical(seen[[length(seen)]], "rdev_est")
})

test_that("empty Dirichlet bins are listed in the order of the samples in every language", {
  records <- lapply(1:3, function(i) list(sample = i, empty = i))
  samples <- data.frame(type = "length", fleet = c("b", "a", "B"))
  lik <- data.frame(add_to_comp = rep(1e-8, 3), lambda = 1)
  expect_message(.opal_engine_message_empty(records, samples, lik),
                 "1 in the length samples of 'b', 2 in the length samples of 'a' and 3 in",
                 class = "opal_setup_dirichlet_empty", fixed = TRUE)
})
