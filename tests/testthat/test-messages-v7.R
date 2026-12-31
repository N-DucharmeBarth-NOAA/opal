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
  expect_match(text, "length-based selectivity of 'line' and 'net' takes", fixed = TRUE)
  expect_match(text, "give biology() both `length_weight` and `weight`", fixed = TRUE)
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
  expect_match(conditionMessage(errors), "'recruitment_deviation' has 5 elements that are random")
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
  # The fits of 0.2.0 stay.
  legacy <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1,
                        preset = "legacy")
  expect_no_error(s301_setup(with_prior(s301_random(legacy))))
  expect_no_error(s301_setup(with_prior(s301_random(free)), engine = "0.2.0"))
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
  cfg$parameters$init[k] <- c(1, 0, 0)
  expect_error(s301_setup(cfg), class = "opal_setup_spawning_youngest_only")
  # Without mortality the plus group has no end: one problem, not two.
  cfg <- s301_config()
  cfg$parameters$init[cfg$parameters$parameter == "natural_mortality"] <- 0
  errors <- tryCatch(s301_setup(cfg), opal_setup_errors = identity)
  expect_match(conditionMessage(errors), "Natural mortality at the terminal age is 0")
  expect_no_match(conditionMessage(errors), "youngest")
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
  expect_match(text, "the rows of 'index_1' are not in order of time", fixed = TRUE)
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

test_that("a mortality just below the one given is not shown as the same number", {
  expect_identical(unname(.opal_format_apart(c(0.129, 0.13499, 0.135), c(0.135, 0.135, 0.135))),
                   c("0.129", "0.13499", "0.135"))
  expect_identical(unname(.opal_format_apart(0.1349996, 0.135)), "0.1349996")
})

test_that("the summary of an object names the forms of its curves", {
  x <- s301_object(setup_legacy_config("opakapaka"))
  forms <- summary(x)$forms
  expect_identical(forms[["growth"]], "von_bertalanffy")
  expect_identical(forms[["selectivity length of 'fleet_3'"]], "double_normal")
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
})

test_that("empty Dirichlet bins are listed in the order of the samples in every language", {
  records <- lapply(1:3, function(i) list(sample = i, empty = i))
  samples <- data.frame(type = "length", fleet = c("b", "a", "B"))
  lik <- data.frame(add_to_comp = rep(1e-8, 3), lambda = 1)
  expect_message(.opal_engine_message_empty(records, samples, lik),
                 "1 in the length samples of 'b', 2 in the length samples of 'a' and 3 in",
                 class = "opal_setup_dirichlet_empty", fixed = TRUE)
})
