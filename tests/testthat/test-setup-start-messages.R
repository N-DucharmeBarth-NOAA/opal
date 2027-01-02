# Setup and start messages that replication meets (#347): a non-finite start
# names its cause, several composition samples of a fleet in a step are a
# classed setup error, the composition-n and integerisation messages fit the
# model, the width message is setup's alone, and `years =` / `step_in_year =`
# select step-indexed rows.

capture_messages <- function(expr) {
  out <- character()
  withCallingHandlers(
    try(suppressWarnings(expr), silent = TRUE),
    message = function(m) {
      out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  out
}

opaka_cfg <- function() setup_legacy_config("opakapaka")

# The legacy baseline (length and weight compositions) with the three or four
# samples around the median size of each fleet and type: opal_setup() of all
# 1762 samples takes 9 s. Each fleet keeps its median sample size, the figure
# the large-n message goes by. A sum over a fleet's samples in its place is not
# caught on so few, so the rule itself also runs on the whole tables.
baseline_small_cfg <- function() {
  if (is.null(.opal_test_cache$baseline_small_cfg)) {
    cfg <- setup_legacy_config("opal_baseline")
    d <- cfg$data$compositions
    sample <- paste(d$fleet, d$type, d$year, d$month, d$season, d$sex)
    total <- rowsum(d$count, sample, reorder = FALSE)[, 1L]
    first <- d[!duplicated(sample), c("fleet", "type")]
    by_fleet <- split(seq_along(total), list(first$fleet, first$type), drop = TRUE)
    keep <- unlist(lapply(by_fleet, function(i) {
      n <- length(i)
      i[order(total[i])][intersect(seq(ceiling(n / 2) - 1, floor(n / 2) + 2), seq_len(n))]
    }))
    cfg$data$compositions <- d[sample %in% names(total)[keep], ]
    cfg$data <- opal_data(cfg$data)
    .opal_test_cache$baseline_small_cfg <- cfg
  }
  .opal_test_cache$baseline_small_cfg
}

# 1. A start that is not finite names its cause ------------------------------------------

test_that("a non-finite start names the terms, the first step over the biomass and B0", {
  skip_on_cran()
  cfg <- parameter_values(opaka_cfg(), "B0", init = 1)
  x <- opal_obj(setup_quiet(cfg))
  for (run in list(function() opal_fit(x), function() opal_report(x))) {
    e <- tryCatch(suppressWarnings(run()), error = function(e) e)
    expect_s3_class(e, "opal_start_not_finite")
    expect_match(conditionMessage(e), "Initial objective or gradient is not finite.", fixed = TRUE)
    expect_match(conditionMessage(e), "Not finite at the start: lp_cpue", fixed = TRUE)
    expect_match(conditionMessage(e), "The catches first exceed the vulnerable biomass in step 1 (model year 1949): the fleets' harvest rates sum to",
                 fixed = TRUE)
    expect_match(conditionMessage(e), "B0 starts at 1 (its parameters row has origin \"user\": set with parameter_values(), priors() or init_from())", fixed = TRUE)
  }
})

test_that("opal_diagnose() reports a non-finite start instead of stopping", {
  skip_on_cran()
  x <- opal_obj(setup_quiet(parameter_values(opaka_cfg(), "B0", init = 1)))
  d <- suppressWarnings(opal_diagnose(x))
  expect_false(d$passes)
  expect_false(d$checks[["start_finite"]])
  expect_match(d$start[1], "Not finite at the start", fixed = TRUE)
  expect_match(d$start[length(d$start)], "B0 starts at 1", fixed = TRUE)
})

test_that("the diagnosis survives a report that fails at the start (Dirichlet-multinomial)", {
  skip_on_cran()
  cfg <- suppressMessages(weights(opaka_cfg(), "length_composition",
                                  distribution = "dirichlet_multinomial"))
  x <- opal_obj(setup_quiet(parameter_values(cfg, "B0", init = 1)))
  # The report itself stops under the Dirichlet-multinomial once predictions
  # are NaN, the situation of the default preset.
  runtime <- opal:::.opal_obj_make_runtime(x, check = FALSE)
  suppressWarnings(expect_error(runtime$report(runtime$par), "alpha must be positive"))
  e <- tryCatch(suppressWarnings(opal_fit(x)), error = function(e) e)
  expect_s3_class(e, "opal_start_not_finite")
  expect_match(conditionMessage(e), "evaluated as multinomial", fixed = TRUE)
  expect_match(conditionMessage(e), "The catches first exceed the vulnerable biomass", fixed = TRUE)
  expect_match(conditionMessage(e), "B0 starts at 1", fixed = TRUE)
  d <- suppressWarnings(opal_diagnose(x))
  expect_false(d$passes)
  expect_match(d$start[length(d$start)], "B0 starts at 1", fixed = TRUE)
})

test_that("the default preset's Dirichlet-multinomial start is diagnosed (io_yft, B0 / 20)", {
  skip_on_cran()
  bio <- biology(natural_mortality = 0.6, growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
                 growth_cv = 0.1, maturity = c(length_50 = 75, length_95 = 100),
                 length_weight = c(a = 2.459e-05, b = 2.9667), steepness = 0.8)
  config <- function(...) suppressMessages(opal_config(
    io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio, ...))
  # The run ends in 1988, soon after the step the message names (1986): the
  # model is taped twice, and the whole period takes three times as long. It
  # starts from the whole period's values. The warning muffled is for the rows
  # after `last_year`.
  full <- config()
  cfg <- suppressWarnings(config(last_year = 1988))
  key <- function(t) paste(t$quantity, t$parameter, t$version, t$target, t$group, t$index)
  row <- match(key(cfg$parameters), key(full$parameters))
  expect_false(anyNA(row))
  cfg$parameters$init <- full$parameters$init[row]
  b0 <- cfg$parameters$init[cfg$parameters$parameter == "B0"]
  x <- opal_obj(setup_quiet(parameter_values(cfg, "B0", init = b0 / 20)))
  e <- tryCatch(suppressWarnings(opal_fit(x)), error = function(e) e)
  expect_s3_class(e, "opal_start_not_finite")
  expect_match(conditionMessage(e), "Not finite at the start: lp_cpue", fixed = TRUE)
  expect_match(conditionMessage(e), "model year 1986, step 1 of 4", fixed = TRUE)
  expect_match(conditionMessage(e), "B0 starts at", fixed = TRUE)
})

test_that("the B0 origin is not printed once the start has been changed (opal_update, profiles)", {
  skip_on_cran()
  cfg <- opaka_cfg()
  cfg$parameters$origin[cfg$parameters$parameter == "B0"] <- "data"
  x <- opal_obj(setup_quiet(cfg))
  p <- x$parameters
  p$log_B0 <- log(1)
  changed <- opal_update(x, parameters = p)
  e <- tryCatch(suppressWarnings(opal_rtmb(changed, fresh = TRUE)), error = function(e) e)
  expect_s3_class(e, "opal_start_not_finite")
  expect_match(conditionMessage(e), "B0 starts at 1.", fixed = TRUE)
  expect_no_match(conditionMessage(e), "data-derived")
  # Unchanged, the configuration's start keeps its origin.
  init <- cfg$parameters$init[cfg$parameters$parameter == "B0"][1]
  object <- list(report = function(p) stop("no report"), par = NULL)
  y <- list(parameters = list(log_B0 = log(init)), fit = list(),
            configuration = list(setup = list(b0_origin = "data", b0_init = init)))
  expect_match(opal:::.opal_start_findings(object, y), "has origin \"data\": the data-derived default unless the row was edited", fixed = TRUE)
  # A direct edit of the table is a record, not a value: the wording says so.
  edited <- parameter_values(cfg, "B0", init = 1)
  edited$parameters$origin[edited$parameters$parameter == "B0"] <- "data"
  e2 <- tryCatch(suppressWarnings(opal_rtmb(opal_obj(setup_quiet(edited)), fresh = TRUE)), error = function(e) e)
  expect_match(conditionMessage(e2), "unless the row was edited", fixed = TRUE)
})

test_that("a harvest rate that is not finite is not called an excess", {
  h <- array(NA_real_, c(2, 1, 2, 2))
  object <- list(report = function(p) list(hrate_ysfa = h, lp_cpue = NaN), par = NULL)
  lines <- opal:::.opal_start_findings(object, list(parameters = list(log_B0 = log(5)), fit = list()))
  expect_true(any(lines == "The harvest rates are not finite in step 1."))
})

test_that("a term is named when only some of its values are not finite", {
  object <- list(report = function(p) list(lp_lf = c(1, NaN, 2), B0 = 10), par = NULL)
  lines <- opal:::.opal_start_findings(object, list(parameters = list(log_B0 = log(10)), fit = list()))
  expect_true(any(startsWith(lines, "Not finite at the start: lp_lf (1 of 3 values)")))
})

test_that("the B0 line needs no report", {
  object <- list(report = function(p) stop("no report"), par = NULL)
  x <- list(parameters = list(log_B0 = log(250)), fit = list(),
            configuration = list(setup = list(b0_origin = "data")))
  expect_identical(opal:::.opal_start_findings(object, x),
                   "B0 starts at 250 (its parameters row has origin \"data\": the data-derived default unless the row was edited).")
})

test_that("the step is the one where the fleets' rates sum above 1, named by the calendar", {
  # Two fleets, each below 1 in step 2, together 1.4; the calendar has year_start_month-like labels.
  hrate <- array(0, c(3, 1, 2, 2))
  hrate[2, 1, 1, ] <- c(0.7, 0.2)
  hrate[2, 1, 2, ] <- c(0.5, 0.1)
  hrate[3, 1, 1, ] <- c(1.5, 0)
  object <- list(report = function(p) list(hrate_ysfa = hrate, B0 = 10), par = NULL)
  calendar <- data.frame(step = 1:3, year = c(1967L, 1967L, 1968L), step_in_year = c(3L, 4L, 1L))
  x <- list(parameters = list(log_B0 = log(10)), fit = list(),
            configuration = list(setup = list(fleets = c("A", "B"), calendar = calendar,
                                              b0_origin = "user")))
  lines <- opal:::.opal_start_findings(object, x)
  expect_match(lines[1], "in step 2 (model year 1967, step 4 of 4): the fleets' harvest rates sum to 1.2 ('A' 0.7 and 'B' 0.5)",
               fixed = TRUE)
})

test_that("a finite start prints nothing new", {
  skip_on_cran()
  x <- opal_obj(setup_quiet(opaka_cfg()))
  expect_no_message(suppressWarnings(d <- opal_diagnose(x)))
  expect_null(d$start)
  expect_no_error(suppressWarnings(opal_rtmb(x, fresh = TRUE)))
})

# 2. Several composition samples of a fleet in one step ----------------------------------

test_that("two samples of a fleet in one step are setup_composition_samples", {
  cfg <- opaka_cfg()
  d <- cfg$data$compositions
  s1 <- d[d$fleet == "fleet_1" & d$year == 1949, , drop = FALSE]
  s2 <- s1
  s2$month <- 2L
  cfg$data$compositions <- rbind(d, s2)
  t1 <- cfg$timing[cfg$timing$process == "composition" & cfg$timing$target == "fleet_1" &
                     cfg$timing$year == 1949, , drop = FALSE]
  t1$month <- 2L
  cfg$timing <- rbind(cfg$timing, t1)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_composition_samples")
  expect_match(conditionMessage(e), "Fleet 'fleet_1' has several length composition samples in step 1.",
               fixed = TRUE)
  expect_match(conditionMessage(e), "step 1 (model year 1949) has 2: year 1949, month 1; year 1949, month 2",
               fixed = TRUE)
  expect_match(conditionMessage(e), "this changes the weighting", fixed = TRUE)
})

test_that("samples that differ by sex are the stage message's, not several samples", {
  cfg <- opaka_cfg()
  d <- cfg$data$compositions
  male <- female <- d
  male$sex <- "male"
  female$sex <- "female"
  cfg$data$compositions <- rbind(male, female)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_stage_sex")
  expect_false(inherits(e, "opal_setup_composition_samples"))
})

# 3. Message fixes -------------------------------------------------------------------------

test_that("setup_composition_n tests the effective n after n_cap and var_adjust", {
  cfg <- baseline_small_cfg()
  rows <- cfg$likelihood$component %in% c("length_composition", "weight_composition")
  # The baseline's own var_adjust (10000-40000) already gives a small effective
  # n, so no message: the one it gave on dev recommended what was already set.
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(cfg)))))
  cfg$likelihood$var_adjust[rows] <- 1
  expect_true(any(grepl("large input sample sizes", capture_messages(opal_setup(cfg)))))
  adjusted <- cfg
  adjusted$likelihood$var_adjust[rows] <- 1e6
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(adjusted)))))
  capped <- cfg
  capped$likelihood$n_cap[rows] <- 50
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(capped)))))
  # The same four cases on the whole tables, by the rule alone (about 1 s): with
  # n capped at 50 a sum over a fleet's samples passes 1000 only with over 20.
  whole <- setup_legacy_config("opal_baseline")
  large <- function(likelihood) {
    whole$likelihood <- likelihood
    any(grepl("large input sample sizes",
              capture_messages(opal:::.opal_setup_message_composition_n(whole))))
  }
  expect_false(large(whole$likelihood))
  expect_true(large(cfg$likelihood))
  expect_false(large(adjusted$likelihood))
  expect_false(large(capped$likelihood))
})

test_that("the integerisation message is the Dirichlet-multinomial's", {
  cfg <- opaka_cfg()
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- 1e12
  multinomial <- capture_messages(opal_setup(cfg))
  expect_false(any(grepl("Dirichlet-multinomial rounding", multinomial)))
  dm <- suppressMessages(weights(cfg, "length_composition", distribution = "dirichlet_multinomial",
                                 var_adjust = 1e12))
  expect_message(suppressWarnings(opal_setup(dm)), class = "opal_setup_dm_integerization")
  expect_true(any(grepl("Dirichlet-multinomial rounding",
                        capture_messages(opal_setup(dm)))))
})

# 4. years and step_in_year ------------------------------------------------------------------

test_that("years and step_in_year select step-indexed rows; index stays the model step", {
  cfg <- setup_legacy_config("io_yft")   # dt = 0.25: four steps a year
  dev <- function(cfg) cfg$parameters[cfg$parameters$parameter == "recruitment_deviation", ]
  # A calendar year matches all its steps.
  y2 <- parameter_values(cfg, "recruitment_deviation", years = 2, init = 0.5)
  expect_identical(dev(y2)$index[dev(y2)$init == 0.5], 5:8)
  # With step_in_year, one step of the year.
  s3 <- parameter_values(cfg, "recruitment_deviation", years = 2, step_in_year = 3, init = 0.5)
  expect_identical(dev(s3)$index[dev(s3)$init == 0.5], 7L)
  # priors() takes the same keys.
  p <- priors(cfg, "recruitment_deviation", years = c(1, 3), prior = "normal", par1 = 0, par2 = 1)
  expect_identical(dev(p)$index[dev(p)$prior %in% "normal"], c(1:4, 9:12))
  # `index` is the model step, as before.
  i <- parameter_values(cfg, "recruitment_deviation", index = 7, init = 0.5)
  expect_identical(dev(i)$index[dev(i)$init == 0.5], 7L)
})

test_that("years and step_in_year errors name the valid range", {
  cfg <- setup_legacy_config("io_yft")
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2021, init = 0),
               "outside the model years (1-64)", class = "opal_verb_value", fixed = TRUE)
  expect_error(parameter_values(cfg, "recruitment_deviation", step_in_year = 5, init = 0),
               "outside the steps of a year (1-4)", class = "opal_verb_value", fixed = TRUE)
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2, index = 5, init = 0),
               "not both", class = "opal_verb_value")
  expect_error(priors(cfg, "catchability", years = 2, prior = "none"),
               "not indexed by step", class = "opal_verb_value")
  expect_error(parameter_values(cfg, "selectivity", slot = "peak", step_in_year = 1),
               "`step_in_year` must be NULL with `slot`", class = "opal_verb_value")
})

test_that("years need one deviation per step or per year", {
  dat <- opal_data(catch = data.frame(fleet = "longline", year = 2001:2003,
                                      value = c(120, 135, 110), units = "t"))
  cfg <- suppressMessages(opal_config(dat, dt = 0.25, catch_method = "harvest_rate"))
  yearly <- suppressMessages(recruitment(cfg, deviations = "per_year"))
  expect_no_error(parameter_values(yearly, "recruitment_deviation", years = 2001, init = 0.5))
  several <- suppressMessages(recruitment(cfg, delay = 0:1, share = 0.5, deviations = "per_event"))
  expect_error(parameter_values(several, "recruitment_deviation", years = 2001, init = 0.5),
               "need one row per model step or model year", class = "opal_verb_value")
  expect_no_error(parameter_values(cfg, "recruitment_deviation", years = 2001, init = 0.5))
})

# 5. Seasons within a step -------------------------------------------------------------------

test_that("seasons within a step are refused as out of scope for stage 1a", {
  src <- setup_legacy_sources()$opakapaka
  d <- src$data
  d$n_season <- 2
  expect_error(opal_from_legacy(d, src$calendar), "out of scope for stage 1a",
               class = "opal_legacy_not_imported")
})

# Gemini fixes (PR 354) -------------------------------------------------------------------

mn_bio <- function() {
  biology(natural_mortality = 0.2, growth = c(L1 = 12, L2 = 28, k = 0.3, A1 = 1, A2 = 5),
          growth_cv = 0.1, maturity = c(length_50 = 18, length_95 = 22),
          length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
}

test_that("opal_diagnose() keeps its usual list under the Dirichlet-multinomial (B1)", {
  skip_on_cran()
  cfg <- suppressMessages(weights(opaka_cfg(), "length_composition",
                                  distribution = "dirichlet_multinomial"))
  x <- opal_obj(setup_quiet(parameter_values(cfg, "B0", init = 1)))
  data <- x$data
  data$catch_obs_ysf[1, 1, 1] <- -5
  x <- suppressWarnings(opal_update(x, data = data))
  d <- suppressWarnings(opal_diagnose(x))
  expect_false(d$passes)
  expect_gt(length(d$checks), 5L)
  expect_type(d$warnings, "character")
  expect_s3_class(d$invalid_catch, "data.frame")
  expect_gt(length(d$metrics), 0L)
  expect_true(!is.null(d$start))
  # Bad tolerances stop, whatever the start.
  expect_error(opal_diagnose(x, penalty_tolerance = -1), "non-negative finite scalars")
  expect_error(opal_diagnose(x, catch_tolerance = NA), "non-negative finite scalars")
})

test_that("the multinomial fallback changes only switches above 1 (S1)", {
  built <- 0L
  local_mocked_bindings(.opal_obj_make_runtime = function(x, ...) {
    built <<- built + 1L
    stop("not built here")
  }, .package = "opal")
  failing <- list(report = function(p) stop("no report"), par = NULL)
  for (sw in list(c(0L, 0L), c(1L, 0L))) {
    out <- opal:::.opal_start_report(failing, list(data = list(lf_switch = sw[1], wf_switch = sw[2])))
    expect_null(out$report)
  }
  expect_identical(built, 0L)   # nothing to downgrade, nothing rebuilt
  opal:::.opal_start_report(failing, list(data = list(lf_switch = 3L, wf_switch = 0L)))
  expect_identical(built, 1L)
})

test_that("a term whose weight is 0 is not blamed (S2)", {
  skip_on_cran()
  x <- opal_obj(setup_quiet(parameter_values(opaka_cfg(), "B0", init = 1)))
  lambdas <- x$lambdas
  lambdas$cpue <- rep(0, x$data$n_index)
  x <- opal_update(x, lambdas = lambdas)
  e <- tryCatch(suppressWarnings(opal_rtmb(x, fresh = TRUE)), error = function(e) e)
  expect_s3_class(e, "opal_start_not_finite")
  expect_no_match(conditionMessage(e), "lp_cpue")
  expect_match(conditionMessage(e), "lp_lf", fixed = TRUE)
})

test_that("setup_composition_n looks at the rows the model uses (S3)", {
  catch <- data.frame(fleet = "f1", year = 2001:2005, value = 100, units = "t")
  comp <- function(year, count) {
    data.frame(fleet = "f1", type = "length", year = rep(year, each = 2),
               bin_lower = rep(c(10, 20), length(year)), bin_upper = rep(c(20, 30), length(year)),
               count = count)
  }
  build <- function(inside, outside) {
    dat <- suppressWarnings(opal_data(catch = catch, compositions = rbind(
      comp(1981:1990, outside), comp(2001:2005, inside))))
    cfg <- suppressWarnings(suppressMessages(opal_config(
      dat, first_year = 2001, last_year = 2005, dt = 1, catch_method = "harvest_rate",
      length_bins = c(start = 10, width = 10, count = 2), biology = mn_bio())))
    suppressMessages(weights(cfg, "length_composition", distribution = "multinomial",
                             n_cap = NA, var_adjust = 1))
  }
  # Large in the model years, small outside them: flagged (it was not).
  expect_true(any(grepl("large input sample sizes", capture_messages(opal_setup(build(2500, 10))))))
  # Small in the model years, large outside them: not flagged (it was).
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(build(10, 2500))))))
})

test_that("setup_composition_n goes by each fleet's median sample, against 1000", {
  catch <- data.frame(fleet = "f1", year = 2001:2005, value = 100, units = "t")
  # One sample a year, of two bins; `n` is the fish in each sample.
  said <- function(n) {
    comp <- data.frame(fleet = "f1", type = "length", year = rep(2001:2005, each = 2),
                       bin_lower = rep(c(10, 20), 5), bin_upper = rep(c(20, 30), 5),
                       count = rep(n / 2, each = 2))
    cfg <- suppressWarnings(suppressMessages(opal_config(
      opal_data(catch = catch, compositions = comp), dt = 1, catch_method = "harvest_rate",
      length_bins = c(start = 10, width = 10, count = 2), biology = mn_bio())))
    cfg <- suppressMessages(weights(cfg, "length_composition", distribution = "multinomial",
                                    n_cap = NA, var_adjust = 1))
    capture_messages(opal:::.opal_setup_message_composition_n(cfg))
  }
  # Median above 1000 with the smallest sample below it; 2000 is well under 5000.
  expect_match(said(c(100, 100, 2000, 2000, 2000)), "'f1' length (median 2000)",
               fixed = TRUE, all = FALSE)
  # Median below 1000 with the largest sample above it.
  expect_false(any(grepl("large input sample sizes", said(c(100, 100, 100, 9000, 9000)))))
})

test_that("the integerisation message leaves out fleets that are not fitted (S4)", {
  catch <- data.frame(fleet = rep(c("f1", "f2"), each = 3), year = rep(2001:2003, 2),
                      value = 100, units = "t")
  comp <- data.frame(fleet = rep(c("f1", "f2"), each = 6), type = "length",
                     year = rep(rep(2001:2003, each = 2), 2),
                     bin_lower = rep(c(10, 20), 6), bin_upper = rep(c(20, 30), 6), count = 50)
  cfg <- suppressWarnings(suppressMessages(opal_config(
    suppressWarnings(opal_data(catch = catch, compositions = comp)), dt = 1,
    catch_method = "harvest_rate", length_bins = c(start = 10, width = 10, count = 2),
    biology = mn_bio())))
  cfg <- suppressMessages(weights(cfg, "length_composition", distribution = "dirichlet_multinomial"))
  cfg <- suppressMessages(weights(cfg, "length_composition", "f2", use = FALSE, var_adjust = 1e12))
  expect_false(any(grepl("Dirichlet-multinomial rounding", capture_messages(opal_setup(cfg)))))
  # The same fleet fitted: reported.
  cfg <- suppressMessages(weights(cfg, "length_composition", "f2", use = TRUE))
  expect_true(any(grepl("Dirichlet-multinomial rounding", capture_messages(opal_setup(cfg)))))
})

test_that("an infinite B0 start is named, and a non-finite gradient too (S5)", {
  skip_on_cran()
  x <- opal_obj(setup_quiet(opaka_cfg()))
  p <- x$parameters
  p$log_B0 <- 1000
  e <- tryCatch(suppressWarnings(opal_rtmb(opal_update(x, parameters = p), fresh = TRUE)),
                error = function(e) e)
  expect_match(conditionMessage(e), "B0 starts at Inf.", fixed = TRUE)
  object <- list(report = function(p) stop("no report"), par = c(a = 1, b = 2, b = 3))
  lines <- opal:::.opal_start_findings(object, list(parameters = list(log_B0 = 0), fit = list()),
                                       value = 1, gradient = c(0, NaN, Inf))
  expect_match(lines[1], "The objective is finite but its gradient is not, for: b (2).", fixed = TRUE)
})

test_that("the add_to_comp note is in the user-facing help (S6)", {
  man <- test_path("..", "..", "man")
  skip_if_not(dir.exists(man), "man/ is not in this tree")
  for (topic in c("weights.opal_config", "opal_config_likelihood", "get_length_like", "get_weight_like")) {
    expect_true(any(grepl("#352", readLines(file.path(man, paste0(topic, ".Rd")), warn = FALSE),
                          fixed = TRUE)), info = topic)
  }
})

test_that("samples of one sex are the example, and a single step is singular (S7)", {
  cfg <- opaka_cfg()
  d <- cfg$data$compositions
  d <- d[d$fleet == "fleet_1" & d$year == 1949, , drop = FALSE]
  rows <- function(sex, month) {
    r <- d
    r$sex <- sex
    r$month <- month
    r
  }
  cfg$data$compositions <- rbind(rows("female", 1L), rows("female", 2L), rows("male", 1L), rows("male", 2L))
  text <- NULL
  opal:::.opal_setup_check_composition_samples(cfg, function(id, msg) text <<- msg)
  expect_match(text, "in step 1. For example step 1 (model year 1949) has 2: year 1949, month 1 (female); year 1949, month 2 (female).",
               fixed = TRUE)
  expect_match(text, "combine them into one sample (for example, sum the counts by bin; this changes the weighting)",
               fixed = TRUE)
})

test_that("a step without a calendar names the year and season; a single fleet's rate is not above the sum (N1)", {
  h <- array(0, c(3, 4, 1, 2))
  h[2, 3, 1, ] <- c(1.5, 0)
  object <- list(report = function(p) list(hrate_ysfa = h), par = NULL)
  lines <- opal:::.opal_start_findings(object, list(parameters = list(log_B0 = 0), fit = list()))
  expect_match(lines[1], "in year 2, season 3 of 4: the fleets' harvest rates sum to 1.5 (fleet 1 1.5)",
               fixed = TRUE)
})

test_that("a one-year model's range errors are readable (N2)", {
  dat <- opal_data(catch = data.frame(fleet = "f1", year = 2001, value = 100, units = "t"))
  cfg <- suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate"))
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2005, init = 0),
               "outside the model years (only 2001)", fixed = TRUE)
  expect_error(parameter_values(cfg, "recruitment_deviation", step_in_year = 2, init = 0),
               "(only 1: dt = 1 has one step per year)", fixed = TRUE)
})

test_that("no option is left after a setup that recomputes both composition types (G1)", {
  cfg <- baseline_small_cfg()   # length and weight compositions
  cfg$data$compositions$count[1] <- cfg$data$compositions$count[1] + 1
  expect_null(getOption("opal.dm_report_fisheries"))
  setup_quiet(cfg)
  expect_null(getOption("opal.dm_report_fisheries"))
  # A direct call afterwards reports every fleet, as before.
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 2L)
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `10` = c(0.1, 0.1),
                     `20` = c(0.1, 0.1), check.names = FALSE)
  expect_message(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial",
                              lf_var_adjust = c(1e12, 1e12)),
                 class = "opal_setup_dm_integerization")
})

test_that("opal_diagnose() without any report keeps its types and checks its tolerances (G2)", {
  skip_on_cran()
  cfg <- parameter_values(opaka_cfg(), "B0", init = 1)
  x <- opal_obj(setup_quiet(cfg))
  data <- x$data
  data$catch_obs_ysf[1, 1, 1] <- -5
  x <- suppressWarnings(opal_update(x, data = data))
  local_mocked_bindings(.opal_start_report = function(object, x = NULL) {
    list(report = NULL, runtime = object, note = "")
  }, .package = "opal")
  d <- suppressWarnings(opal_diagnose(x))
  expect_false(d$passes)
  expect_named(d$checks, c("start_finite", "catch_observations_valid"))
  expect_type(d$warnings, "character")
  expect_s3_class(d$invalid_catch, "data.frame")
  expect_identical(nrow(d$invalid_catch), 1L)
  expect_true(length(d$start) > 0L)
  expect_error(opal_diagnose(x, penalty_tolerance = -1), "non-negative finite scalars")
})

# Dirichlet-multinomial rounding of small samples -----------------------------------------

# The messages of class opal_setup_dm_integerization that `expr` raises.
dm_messages <- function(expr) {
  out <- character()
  withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      if (inherits(m, "opal_setup_dm_integerization")) out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  out
}

# Fleets f1, f2, ... with one length sample a year in bins [10, 20) and
# [20, 30): `counts` is a list by fleet of lists of the two counts.
dm_cfg <- function(counts, distribution = "dirichlet_multinomial",
                   fleet = paste0("f", seq_along(counts))) {
  comp <- do.call(rbind, lapply(seq_along(counts), function(f) {
    do.call(rbind, lapply(seq_along(counts[[f]]), function(s) {
      data.frame(fleet = fleet[f], type = "length", year = 2000 + s, bin_lower = c(10, 20),
                 bin_upper = c(20, 30), count = counts[[f]][[s]])
    }))
  }))
  catch <- data.frame(fleet = rep(fleet, each = 3), year = rep(2001:2003, length(fleet)),
                      value = 100, units = "t")
  cfg <- suppressWarnings(suppressMessages(opal_config(
    suppressWarnings(opal_data(catch = catch, compositions = comp)), dt = 1,
    catch_method = "harvest_rate", length_bins = c(start = 10, width = 10, count = 2),
    biology = mn_bio())))
  suppressMessages(weights(cfg, "length_composition", distribution = distribution))
}

# Shares of a sample of 5 lost to the second bin: 0, 6% and 8%.
whole <- c(3, 2)
lose6 <- c(4.7, 0.3)
lose8 <- c(4.6, 0.4)

test_that("the rounding message names only the fleets with a quarter above 5% or a sample left out", {
  cfg <- dm_cfg(list(
    list(whole, whole, c(3, 2)),       # silent: whole fish
    list(whole, lose6, lose8),         # two of three above 5%
    list(lose8, whole, whole, whole, whole),  # silent: one of five above 5%
    list(c(0.2, 0.1), whole, whole)))  # one of three left out
  said <- dm_messages(opal_setup(cfg))
  expect_length(said, 1L)
  expect_match(said, "LF Dirichlet-multinomial rounding", fixed = TRUE)
  expect_match(said, "the fitted distribution can be too narrow", fixed = TRUE)
  expect_match(said, paste0(
    "Affected (median sample size; samples that lose more than 5% of their fish, their median loss): ",
    "f2 (5; 66.7%, 7%), f4 (5; 1 of 3 samples left out). Ways out:"),
    fixed = TRUE)
  # Theta is estimated here: nothing about it.
  expect_match(said, paste0(
    "Ways out:\n* use the number of fish measured as the sample size\n",
    "* combine length bins of the composition data (can help)\n* or use the multinomial:\n",
    "    cfg <- weights(cfg, \"length_composition\", distribution = \"multinomial\")"), fixed = TRUE)
  expect_no_match(said, "theta", fixed = TRUE)
  # The message is setup's: it is kept with the object.
  object <- setup_quiet(cfg)
  expect_identical(sum(object$messages$id %in% "setup_dm_integerization"), 1L)
})

test_that("the rounding message says only what applies", {
  narrow <- "the fitted distribution can be too narrow"
  left <- "Samples whose size rounds to 0 are left out of the fit."
  tiny <- c(0.2, 0.1)
  # Above 5% only.
  said <- dm_messages(opal_setup(dm_cfg(list(list(lose6)))))
  expect_match(said, narrow, fixed = TRUE)
  expect_match(said, "combine length bins", fixed = TRUE)
  expect_no_match(said, "left out", fixed = TRUE)
  # A sample left out only.
  said <- dm_messages(opal_setup(dm_cfg(list(list(tiny, whole, whole)))))
  expect_match(said, paste0(left, " Affected (median sample size): f1 (5; 1 of 3 samples left out)."),
               fixed = TRUE)
  expect_match(said, paste0("as the sample size\n* or use the multinomial:\n",
                            "    cfg <- weights(cfg, \"length_composition\", distribution = \"multinomial\")"),
               fixed = TRUE)
  expect_no_match(said, "narrow|combine")
  # Both, from two fleets.
  said <- dm_messages(opal_setup(dm_cfg(list(list(lose6), list(tiny)))))
  expect_match(said, paste(narrow, left, sep = ". "), fixed = TRUE)
  expect_match(said, "combine length bins", fixed = TRUE)
})

test_that("the rounding message is silent for exactly 5%, other distributions and unused fleets", {
  five <- c(4.75, 0.25)
  expect_length(dm_messages(opal_setup(dm_cfg(list(list(five))))), 0L)
  affected <- list(list(lose6), list(c(0.2, 0.1)))
  cfg <- dm_cfg(affected)
  expect_match(dm_messages(opal_setup(cfg)), "f1 \\(.*f2 \\(")
  for (distribution in c("multinomial", "dirichlet")) {
    expect_length(dm_messages(opal_setup(dm_cfg(affected, distribution))), 0L)
  }
  cfg <- suppressMessages(weights(cfg, "length_composition", "f2", use = FALSE))
  said <- dm_messages(opal_setup(cfg))
  expect_match(said, "f1 (", fixed = TRUE)
  expect_no_match(said, "f2", fixed = TRUE)
})

# A minimal direct call, fisheries 1, 2, ... with one sample each.
dm_direct <- function(counts, ...) {
  x <- do.call(rbind, counts)
  wide <- data.frame(fishery = seq_along(counts), year = 1, month = 1, ts = 1,
                     `10` = x[, 1], `20` = x[, 2], check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = length(counts))
  dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial", ...))
}

test_that("a direct prep_lf_data() call gives the rounding message by fishery number", {
  said <- dm_direct(list(whole, lose6, c(0.2, 0.1)))
  expect_length(said, 1L)
  expect_match(said, paste0(
    "Affected (median sample size; samples that lose more than 5% of their fish, their median loss): ",
    "fishery 2 (5; 100%, 6%), fishery 3 (0.3; 1 of 1 samples left out)."),
    fixed = TRUE)
  expect_match(said, "with lf_var_adjust 1 for these fisheries", fixed = TRUE)
  expect_match(said, paste0(
    "* combine length bins of the composition data (can help)\n",
    "* or use the multinomial: lf_switch = \"multinomial\", with log_lf_tau fixed in the map (NA)\n"),
    fixed = TRUE)
  # Exactly 5% is silent; the sample size is the one after lf_var_adjust.
  expect_length(dm_direct(list(c(4.75, 0.25))), 0L)
  said <- dm_direct(list(c(47, 3)), lf_var_adjust = 10)
  expect_match(said, "fishery 1 (5; 100%, 6%)", fixed = TRUE)
  expect_match(said, paste0(
    "(can help, but no cure where var_adjust or a cap has scaled the sizes down)\n",
    "* or use the multinomial, which lf_var_adjust is meant for: lf_switch = \"multinomial\", ",
    "with log_lf_tau fixed in the map (NA)\n"), fixed = TRUE)
})

test_that("the multinomial has no information on tau, so a direct call's message says to fix it", {
  small <- small_opal_object(FALSE)
  data <- small$data
  bins <- matrix(5, 2L, data$n_len, dimnames = list(NULL, data$len_lower))
  data <- prep_lf_data(data, cbind(data.frame(fishery = 1L, year = 1:2, month = 1L, ts = 1:2), bins),
                       lf_switch = "multinomial")
  data$priors <- NULL
  map <- small$map
  map$log_lf_tau <- NULL
  object <- opal_rtmb(opal_build(opal_obj(data, small$parameters, map)))
  expect_true("log_lf_tau" %in% names(object$par))
  expect_true(all(object$gr()[names(object$par) == "log_lf_tau"] == 0))
  # Fixed as the message says.
  map$log_lf_tau <- factor(rep(NA, length(small$parameters$log_lf_tau)))
  object <- opal_rtmb(opal_build(opal_obj(data, small$parameters, map)))
  expect_false("log_lf_tau" %in% names(object$par))
})

test_that("the cap is named and removed where one is set", {
  cfg <- dm_cfg(list(list(c(94, 6)), list(c(60, 40))))
  # Unequal caps do not set up on this engine: the same cap for both fleets.
  capped <- suppressMessages(weights(cfg, "length_composition", n_cap = 5))
  expect_match(dm_messages(opal_setup(capped)), paste0(
    "cfg <- weights(cfg, \"length_composition\", n_cap = NA)",
    "  # removes the cap for all fleets, also those not named"), fixed = TRUE)
  # A cap above the fish measured changes nothing: no call.
  small <- suppressMessages(weights(dm_cfg(list(list(lose6))), "length_composition", n_cap = 100))
  expect_no_match(dm_messages(opal_setup(small)), "n_cap", fixed = TRUE)
  expect_no_match(dm_direct(list(lose6)), "lf_cap", fixed = TRUE)
  expect_match(dm_direct(list(lose6), lf_cap = 100),
               "with lf_var_adjust 1 for these fisheries and no lf_cap, and estimate log_lf_tau only", fixed = TRUE)
})

test_that("bins that hold only addtocomp do not count as lost", {
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1)
  for (lower in seq(10, 400, by = 10)) wide[[as.character(lower)]] <- c(0, 0)
  wide[["10"]] <- c(3, 4.7)
  wide[["20"]] <- c(0, 0.3)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 40L, n_fishery = 2L)
  said <- dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial",
                                   lf_addtocomp = 0.002))
  expect_length(said, 1L)
  expect_no_match(said, "fishery 1 ", fixed = TRUE)
  expect_match(said, "fishery 2 (5; 100%, 6%)",
               fixed = TRUE)
})

test_that("a direct prep_wf_data() call gives the weight component's rounding message", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 1L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  said <- dm_messages(prep_wf_data(data, wide, wf_switch = "dirichlet_multinomial"))
  expect_length(said, 1L)
  expect_match(said, "WF Dirichlet-multinomial rounding", fixed = TRUE)
  expect_match(said, "fishery 1 (5; 100%, 6%)",
               fixed = TRUE)
  expect_match(said, "with wf_var_adjust 1 for these fisheries", fixed = TRUE)
  expect_match(said, paste0("with wf_var_adjust 1 for these fisheries, and estimate log_wf_tau only for fitted fisheries with samples ",
                            "(NA in the map for the others)\n",
                            "* combine weight bins of the composition data, with wf_upper_edge the upper edge of the last bin (can help)\n* or use the multinomial: ",
                            "wf_switch = \"multinomial\", with log_wf_tau fixed in the map (NA)\n"), fixed = TRUE)
  # The way out by wider bins: the last one ends where the message says.
  fine <- coarse <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  fine[as.character(1:20)] <- as.list(c(8, rep(0.1, 9), 0.2, rep(0.1, 9)))
  coarse[c("1", "11")] <- list(8.9, 1.1)
  data[c("wt_bin_start", "wt_bin_width", "n_wt")] <- list(1, 1, 20L)
  expect_match(dm_messages(prep_wf_data(data, fine, wf_switch = "dirichlet_multinomial")),
               "combine weight bins of the composition data, with wf_upper_edge", fixed = TRUE)
  expect_length(dm_messages(prepared <- prep_wf_data(
    data, coarse, wf_switch = "dirichlet_multinomial", wf_upper_edge = 21)), 0L)
  expect_equal(prepared$wf_scheme_edges, list(c(1, 11, 21)))
})

test_that("an unchanged import reports rounding from its stored composition fields", {
  src <- setup_legacy_sources()$opakapaka
  data <- src$data
  e <- new.env()
  utils::data("opaka_lf", package = "opal", envir = e)
  wide <- tidyr::pivot_wider(e$opaka_lf, id_cols = c("fishery", "year", "month", "ts"),
                             names_from = "bin", values_from = "value", values_fill = 0)
  wide <- wide[order(wide$fishery, wide$ts), ]
  direct <- dm_messages(data <- prep_lf_data(
    data, wide, lf_keep_fisheries = c(1, 3), lf_switch = "dirichlet_multinomial",
    lf_var_adjust = rep(50, data$n_fishery), lf_addtocomp = 1e-10))
  expect_length(direct, 1L)
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(data, src$calendar, src$parameters, src$map)))
  # The stored fields are used: nothing is prepared again.
  opal_prep_lf <- opal::prep_lf_data
  local_mocked_bindings(prep_lf_data = function(...) stop("compositions prepared again"),
                        .package = "opal")
  said <- dm_messages(opal_setup(cfg))
  expect_length(said, 1L)
  # The same fleets and figures as the direct call, by fleet name.
  figures <- function(x) sub("\\. Ways out:.*", "", sub(".*Affected [^:]*: ", "", x))
  expected <- figures(direct)
  for (f in c(1L, 3L)) {
    expected <- sub(paste0("fishery ", f, " "), paste0(cfg$data$fleets$fleet[f], " "),
                    expected, fixed = TRUE)
  }
  expect_identical(figures(said), expected)
  # The stored fields may have been capped before the import.
  expect_match(said, "var_adjust = 1)", fixed = TRUE)
  # Prepared again from edited tables, no cap is set: with the sizes as the
  # counts, only theta is left to say.
  d <- cfg$data$compositions
  cfg$data$compositions$count <- d$count / 50
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- 1
  testthat::local_mocked_bindings(prep_lf_data = opal_prep_lf, .package = "opal")
  again <- dm_messages(opal_setup(cfg))
  expect_length(again, 1L)
  expect_match(again, "parameter_values", fixed = TRUE)
  expect_no_match(again, "n_cap|var_adjust")
})

# An Opakapaka 0.2.0 data list with Dirichlet-multinomial compositions of
# fisheries 1 and 3 (lengths, and weights with `weight`), and its sources.
dm_legacy <- function(weight = FALSE) {
  src <- setup_legacy_sources()$opakapaka
  e <- new.env()
  utils::data("opaka_lf", package = "opal", envir = e)
  wide <- tidyr::pivot_wider(e$opaka_lf, id_cols = c("fishery", "year", "month", "ts"),
                             names_from = "bin", values_from = "value", values_fill = 0)
  wide <- wide[order(wide$fishery, wide$ts), ]
  data <- src$data
  suppressMessages(suppressWarnings({
    data <- prep_lf_data(data, wide, lf_keep_fisheries = c(1, 3),
                         lf_switch = "dirichlet_multinomial",
                         lf_var_adjust = rep(50, data$n_fishery), lf_addtocomp = 1e-10)
    if (weight) {
      data$wt_bin_start <- 1
      data$wt_bin_width <- 1
      data$n_wt <- 30L
      wf <- data.frame(fishery = c(1, 1, 3), year = c(1, 2, 1), month = 1, ts = c(1, 2, 1))
      for (lower in 1:30) wf[[as.character(lower)]] <- 0
      # 100 fish a sample, 6% of them in the second bin, scaled down to 5.
      wf[["1"]] <- 94
      wf[["2"]] <- 6
      data <- prep_wf_data(data, wf, wf_switch = "dirichlet_multinomial",
                           wf_var_adjust = rep(20, data$n_fishery))
      # The weight theta, fixed as in an opal 0.2.0 model.
      src$parameters$log_wf_tau <- rep(0, data$n_fishery)
      src$map$log_wf_tau <- factor(rep(NA, data$n_fishery))
    }
  }))
  src$data <- data
  src
}

dm_import <- function(src) {
  suppressMessages(suppressWarnings(
    opal_from_legacy(src$data, src$calendar, src$parameters, src$map)))
}

# The configuration a printed call leaves, run as written.
run_call <- function(call, cfg) {
  env <- list2env(list(cfg = cfg), parent = globalenv())
  suppressMessages(eval(parse(text = call), env))
  env$cfg
}

# The calls a message prints, one per line, as written.
printed_calls <- function(said) {
  grep("^ *cfg <- ", strsplit(said, "\n", fixed = TRUE)[[1]], value = TRUE)
}

# Runs the sizes and theta calls of the `type` message (not the multinomial's),
# then checks them: the setup works, theta of the fleets named is estimated,
# their sample sizes are the counts, and the message is gone.
expect_way_out <- function(cfg, type = "length") {
  prefix <- if (type == "length") "lf" else "wf"
  parameter <- paste0("log_", prefix, "_tau")
  said <- dm_messages(opal_setup(cfg))
  said <- said[startsWith(said, toupper(prefix))]
  expect_length(said, 1L)
  fleets <- cfg$data$fleets$fleet
  named <- fleets[vapply(fleets, function(f) grepl(paste0("[ :] ?", f, " \\("), said), logical(1))]
  expect_gt(length(named), 0L)
  calls <- printed_calls(said)
  multinomial <- grepl("\"multinomial\")", calls, fixed = TRUE)
  expect_identical(sum(multinomial), 1L)
  done <- cfg
  for (call in calls[!multinomial]) done <- run_call(call, done)
  x <- opal_obj(setup_quiet(done))
  at <- match(named, fleets)
  tau <- x$map[[parameter]]
  if (!is.null(tau)) expect_false(anyNA(tau[at]), info = type)
  expect_false(is.null(x$parameters[[parameter]]), info = type)
  lik <- done$likelihood[done$likelihood$component == paste0(type, "_composition"), ]
  expect_true(all(lik$var_adjust[match(named, lik$target)] == 1), info = type)
  d <- done$data$compositions
  d <- d[d$type == type & d$fleet %in% named, ]
  # The engine's sample sizes are the counts of the tables.
  total <- tapply(d$count, paste(d$fleet, d$year), sum)
  n <- x$data[[paste0(prefix, "_n_fi")]]
  fishery <- x$data[[paste0(prefix, "_fishery_f")]]
  expect_equal(sort(unlist(n[fishery %in% at])), sort(as.vector(total)),
               ignore_attr = TRUE, info = type)
  after <- dm_messages(opal_setup(done))
  expect_false(any(startsWith(after, toupper(prefix))), info = type)
  # The multinomial call, from the configuration as it was.
  other <- run_call(calls[multinomial], cfg)
  s <- setup_quiet(other)
  expect_identical(s$inputs$data[[paste0(prefix, "_switch")]], 1L)
  list(said = said, calls = calls, cfg = done, object = x)
}

# 100 fish a sample, 6% of them in the second bin, scaled down to 5
# (var_adjust divides the sample size).
scaled_cfg <- function(fleet = c("f1", "f2"), var_adjust = 20) {
  cfg <- dm_cfg(rep(list(list(c(94, 6))), length(fleet)), fleet = fleet)
  suppressMessages(weights(cfg, "length_composition", var_adjust = var_adjust))
}

fixed_theta <- function(cfg, ...) {
  suppressMessages(parameter_values(cfg, "length_comp_theta", ..., estimate = FALSE))
}

no_theta_rows <- function(cfg, targets, type = "length") {
  drop <- cfg$parameters$parameter == paste0(type, "_comp_theta") &
    cfg$parameters$target %in% targets
  cfg$parameters <- cfg$parameters[!drop, ]
  cfg
}

# A default configuration has no weight grid on this engine, so weights are
# tested on the legacy preset below.
test_that("the printed calls work on a default configuration", {
  out <- expect_way_out(scaled_cfg())
  expect_match(out$said, "(can help, but no cure where var_adjust or a cap has scaled the sizes down)",
               fixed = TRUE)
  expect_match(out$said, "which var_adjust is meant for", fixed = TRUE)
  # theta is estimated already: the sizes call alone.
  expect_identical(sum(grepl("parameter_values", out$calls)), 0L)
})

test_that("the printed calls work where theta is fixed, for all fleets or some", {
  for (fixed in list(c("f1", "f2"), "f2")) {
    out <- expect_way_out(fixed_theta(scaled_cfg(), target = fixed))
    expect_match(out$said, "(run both: one alone does not help)", fixed = TRUE)
    expect_no_match(out$said, "before the import", fixed = TRUE)
    # Without the rows opal_setup() stops (#427).
    expect_error(setup_quiet(no_theta_rows(scaled_cfg(), fixed)),
                 class = "opal_setup_dispersion_missing")
  }
  # theta fixed with the rows there and the sizes as counted: the theta call alone.
  cfg <- fixed_theta(dm_cfg(list(list(lose6))))
  said <- dm_messages(opal_setup(cfg))
  expect_length(printed_calls(said), 2L)
  expect_no_match(said, "var_adjust = 1", fixed = TRUE)
  # Without the row opal_setup() stops (#427); weights() adds it, estimated.
  cfg <- no_theta_rows(cfg, "f1")
  expect_error(setup_quiet(cfg), class = "opal_setup_dispersion_missing")
  cfg <- suppressMessages(weights(cfg, "length_composition",
                                  distribution = "dirichlet_multinomial"))
  x <- opal_obj(setup_quiet(cfg))
  expect_false(anyNA(x$map$log_lf_tau))
  expect_false(is.null(x$parameters$log_lf_tau))
})

test_that("a fixed theta shared with a fleet not named is estimated for both", {
  cfg <- dm_cfg(list(list(c(94, 6)), list(c(60, 40))))
  cfg <- suppressMessages(weights(cfg, "length_composition", "f1", var_adjust = 20))
  cfg <- fixed_theta(cfg)
  cfg$parameters$share[cfg$parameters$parameter == "length_comp_theta"] <- "s"
  out <- expect_way_out(cfg)
  expect_no_match(out$said, "f2 (", fixed = TRUE)
  expect_match(out$calls, "target = c(\"f1\", \"f2\"), estimate = TRUE)  # with the fleets that share theta",
               fixed = TRUE, all = FALSE)
  theta <- out$cfg$parameters[out$cfg$parameters$parameter == "length_comp_theta", ]
  expect_true(all(theta$estimate))
})

test_that("the printed calls work with a cap and with names that need quoting", {
  fleet <- c("long \"line\"", "o'ring")
  cfg <- fixed_theta(scaled_cfg(fleet, var_adjust = 1))
  cfg <- suppressMessages(weights(cfg, "length_composition", n_cap = 5))
  calls <- printed_calls(dm_messages(opal_setup(cfg)))
  expect_match(calls[1], "n_cap = NA)  # removes the cap for all fleets, also those not named", fixed = TRUE)
  done <- cfg
  for (call in calls[-length(calls)]) done <- run_call(call, done)
  expect_length(dm_messages(object <- opal_setup(done)), 0L)
  expect_true(all(object$inputs$data$lf_n == 100))
})

test_that("a cap is removed only where it holds a size below the fish measured", {
  # A cap that holds nothing: no cap call, and the sizes call leaves it alone.
  cfg <- suppressMessages(weights(scaled_cfg(), "length_composition", n_cap = 1000))
  out <- expect_way_out(cfg)
  expect_no_match(out$said, "n_cap", fixed = TRUE)
  # 100 fish scaled to 5: a cap of 50 holds them only once var_adjust is 1.
  cfg <- suppressMessages(weights(fixed_theta(scaled_cfg()), "length_composition", n_cap = 50))
  out <- expect_way_out(cfg)
  expect_length(out$calls, 4L)
  expect_match(out$said, "(run all, in order: one alone does not help)", fixed = TRUE)
  # The cap applies before var_adjust: 5 fish, var_adjust 0.9, a cap of 5.5.
  cfg <- dm_cfg(list(list(lose6)))
  cfg <- suppressMessages(weights(cfg, "length_composition", var_adjust = 0.9, n_cap = 5.5))
  expect_no_match(dm_messages(opal_setup(cfg)), "n_cap", fixed = TRUE)
  # The cap of a fleet that is not fitted is not the one in use, in any order.
  for (on in c("f1", "f2")) {
    off <- setdiff(c("f1", "f2"), on)
    cfg <- scaled_cfg(var_adjust = 1)
    cfg <- suppressMessages(weights(cfg, "length_composition", off, use = FALSE, n_cap = 50000))
    cfg <- suppressMessages(weights(cfg, "length_composition", on, n_cap = 5))
    said <- dm_messages(opal_setup(cfg))
    expect_match(said, paste0(on, " (5; 100%, 6%)"), fixed = TRUE, info = on)
    expect_match(said, "n_cap = NA)", fixed = TRUE, info = on)
  }
})

# The Opakapaka fish measured, a sample per row, and an import whose length
# sizes were scaled down (`divide`) or capped before it, theta fixed.
dm_measured <- function(divide = 1, cap = NULL) {
  src <- setup_legacy_sources()$opakapaka
  e <- new.env()
  utils::data("opaka_lf", package = "opal", envir = e)
  wide <- tidyr::pivot_wider(e$opaka_lf, id_cols = c("fishery", "year", "month", "ts"),
                             names_from = "bin", values_from = "value", values_fill = 0)
  wide <- wide[order(wide$fishery, wide$ts), ]
  wide <- wide[wide$fishery %in% c(1, 3), ]
  bins <- setdiff(names(wide), c("fishery", "year", "month", "ts"))
  fish <- data.frame(fishery = wide$fishery, n = rowSums(wide[bins]))
  wide[bins] <- wide[bins] / divide
  src$data <- suppressMessages(suppressWarnings(
    prep_lf_data(src$data, wide, lf_keep_fisheries = c(1, 3),
                 lf_switch = "dirichlet_multinomial", lf_cap = cap, lf_addtocomp = 1e-10)))
  list(cfg = dm_import(src), fish = fish)
}

test_that("an import with a cap in its table is told to remove it", {
  # 100 fish scaled to 5 before the import: a cap of 50 holds nothing until the
  # counts are corrected.
  cfg <- dm_measured(divide = 50)$cfg
  cfg <- suppressMessages(weights(cfg, "length_composition", n_cap = 50))
  expect_match(printed_calls(dm_messages(opal_setup(cfg)))[1], "n_cap = NA)", fixed = TRUE)
})

test_that("sizes scaled or capped before an import are corrected in the table, as the message says", {
  for (case in list(dm_measured(divide = 50), dm_measured(cap = 5))) {
    cfg <- case$cfg
    said <- dm_messages(opal_setup(cfg))
    expect_match(said, paste0(
      "as the sample size (first, if sizes were scaled or capped before the import, make each ",
      "sample's counts in cfg$data$compositions sum to it), and estimate theta\n"), fixed = TRUE)
    # weights() could change nothing: only theta, and the multinomial.
    calls <- printed_calls(said)
    expect_length(calls, 2L)
    expect_match(calls[1], "parameter_values", fixed = TRUE)
    # First the counts of each sample: they sum to the fish measured.
    d <- cfg$data$compositions
    for (fishery in c(1, 3)) {
      rows <- which(d$type == "length" & d$fleet == paste0("fleet_", fishery))
      sample <- match(d$year[rows], sort(unique(d$year[rows])))
      total <- as.vector(tapply(d$count[rows], sample, sum))
      measured <- case$fish$n[case$fish$fishery == fishery]
      expect_length(total, length(measured))
      d$count[rows] <- d$count[rows] * (measured / total)[sample]
    }
    cfg$data$compositions <- d
    cfg <- run_call(calls[1], cfg)
    expect_length(dm_messages(object <- opal_setup(cfg)), 0L)
    # The sizes are the fish measured.
    expect_equal(sort(unname(unlist(object$inputs$data$lf_n_fi))), sort(case$fish$n))
  }
})

test_that("the theta call leaves out a fleet whose theta is estimated", {
  cfg <- dm_cfg(list(list(lose6), list(lose6), list(lose6)))
  cfg <- fixed_theta(cfg, target = c("f1", "f2"))
  said <- dm_messages(opal_setup(cfg))
  expect_match(said, "target = c(\"f1\", \"f2\"), estimate = TRUE", fixed = TRUE)
})

test_that("the printed calls work on a legacy preset, an import unchanged and edited", {
  unchanged <- dm_import(dm_legacy(weight = TRUE))
  edited <- unchanged
  edited$data$compositions$count[1] <- edited$data$compositions$count[1] + 1
  for (cfg in list(unchanged, edited)) {
    for (type in c("length", "weight")) {
      out <- expect_way_out(cfg, type)
      expect_identical(length(out$calls), 3L)
    }
  }
  # theta rows added again, for one fleet or all, or shared, on the legacy preset
  # (weights() adds them fixed). Without them opal_setup() stops (#427).
  for (type in c("length", "weight")) {
    for (targets in list("fleet_3", unchanged$data$fleets$fleet)) {
      removed <- no_theta_rows(unchanged, targets, type)
      expect_error(setup_quiet(removed), class = "opal_setup_dispersion_missing")
      added <- suppressMessages(weights(removed, paste0(type, "_composition"),
                                        distribution = "dirichlet_multinomial"))
      expect_way_out(added, type)
    }
    shared <- unchanged
    rows <- shared$parameters$parameter == paste0(type, "_comp_theta") &
      shared$parameters$target %in% c("fleet_1", "fleet_2")
    shared$parameters$share[rows] <- "s"
    out <- expect_way_out(shared, type)
    expect_match(out$calls, "target = c(\"fleet_1\", \"fleet_2\", \"fleet_3\"), estimate = TRUE",
                 fixed = TRUE, all = FALSE)
  }
})

test_that("an import without log_wf_tau is refused, and told to add and estimate theta", {
  src <- dm_legacy(weight = TRUE)
  src$parameters$log_wf_tau <- NULL
  src$map$log_wf_tau <- NULL
  cfg <- dm_import(src)
  expect_false("weight_comp_theta" %in% cfg$parameters$parameter)
  # Unchanged, such an import did not build; with an edited parameter it ran on 0.2.0 with
  # theta = 1 (#427).
  e <- expect_error(setup_quiet(cfg), class = "opal_setup_dispersion_missing")
  expect_match(conditionMessage(e), "imported from has no log_wf_tau", fixed = TRUE)
  cfg <- suppressMessages(weights(cfg, "weight_composition",
                                  distribution = "dirichlet_multinomial"))
  cfg <- suppressMessages(parameter_values(cfg, "weight_comp_theta",
                                           target = c("fleet_1", "fleet_3"), estimate = TRUE))
  expect_way_out(cfg, "weight")
})

test_that("short or NA removal flags hide no fleet and give no warning", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 2L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L)
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  for (flags in list(0L, c(0L, NA))) {
    data$removal_switch_f <- flags
    expect_no_warning(said <- suppressMessages(
      dm_messages(prep_wf_data(data, wide, wf_switch = "dirichlet_multinomial"))))
    d <- suppressMessages(prep_wf_data(data, wide, wf_switch = "dirichlet_multinomial"))
    expect_identical(opal:::.opal_dm_rounding(d, "wf")$fishery, 1:2)
  }
})

test_that("a component with no samples gives no rounding message", {
  data <- dm_legacy(weight = TRUE)$data
  for (prefix in c("lf", "wf")) {
    for (n in list(0L, NULL)) {
      d <- data
      d[[paste0("n_", prefix)]] <- n
      expect_null(opal:::.opal_dm_rounding(d, prefix))
    }
  }
})

test_that("the share is printed with three digits", {
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 4L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1, `10` = 9496, `20` = 168,
                     `30` = 168, `40` = 168, check.names = FALSE)
  expect_match(dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial",
                                        lf_var_adjust = 1000)),
               "fishery 1 (10; 100%, 5.04%)", fixed = TRUE)
})

# One fishery with `lost` samples that lose 6% of their fish, then `clean`
# samples of 100 whole fish, and `other` samples.
dm_samples <- function(lost, clean, other = list()) {
  x <- do.call(rbind, c(rep(list(lose6), lost), rep(list(c(60, 40)), clean), other))
  wide <- data.frame(fishery = 1, year = seq_len(nrow(x)), month = 1, ts = seq_len(nrow(x)),
                     `10` = x[, 1], `20` = x[, 2], check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 1L)
  dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial"))
}

test_that("a fleet is named when at least a quarter of its samples lose more than 5%", {
  # The median sample loses nothing here.
  expect_match(dm_samples(19, 21), "fishery 1 (100; 47.5%, 6%).", fixed = TRUE)
  expect_match(dm_samples(5, 15), "fishery 1 (100; 25%, 6%).", fixed = TRUE)
  expect_length(dm_samples(5, 16), 0L)
  # A sample that loses exactly 5% does not count.
  expect_length(dm_samples(4, 15, list(c(4.75, 0.25))), 0L)
  # Samples left out are not counted: 4 of 16, not 4 of 20.
  said <- dm_samples(4, 12, rep(list(c(0.2, 0.1)), 4))
  expect_match(said, "fishery 1 (100; 25%, 6%; 4 of 20 samples left out).", fixed = TRUE)
  # All left out: named for that alone, with no share.
  said <- dm_samples(0, 0, rep(list(c(0.2, 0.1)), 3))
  expect_match(said, "(median sample size): fishery 1 (0.3; 3 of 3 samples left out).", fixed = TRUE)
})

test_that("one constant sets the fraction of samples", {
  expect_length(dm_samples(5, 15), 1L)
  local_mocked_bindings(.opal_dm_rounding_samples = 0.5, .package = "opal")
  expect_length(dm_samples(5, 15), 0L)
})

test_that("an import without the per-fleet sample sizes sets up and reports the same", {
  src <- dm_legacy(weight = TRUE)
  full <- dm_messages(opal_setup(dm_import(src)))
  expect_length(full, 2L)
  # Lists of older opal versions: opal_model() splits lf_n and wf_n itself.
  src$data[c("lf_n_fi", "lf_n_int_fi", "wf_n_fi", "wf_n_int_fi")] <- NULL
  cfg <- dm_import(src)
  said <- dm_messages(object <- opal_setup(cfg))
  expect_identical(said, full)
  x <- suppressMessages(suppressWarnings(opal_obj(object)))
  expect_true(is.finite(suppressWarnings(opal_rtmb(x, fresh = TRUE))$fn()))
})

test_that("fields that are missing or do not fit give no rounding message, not an error", {
  data <- dm_legacy(weight = TRUE)$data
  for (prefix in c("lf", "wf")) {
    check <- function(d) opal:::.opal_dm_rounding(d, prefix)
    full <- check(data)
    expect_false(is.null(full))
    name <- function(x) paste0(prefix, "_", x)
    # opal_model()'s fallbacks.
    d <- data
    d[name(c("n_fi", "n_int_fi", "scheme", "rebin_s", "nbins_i", "addtocomp"))] <- NULL
    d$removal_switch_f <- NULL
    expect_identical(check(d)$fishery, full$fishery)
    expect_identical(check(d)$median_n, full$median_n)
    drop <- list("switch", "obs_flat", "obs_ints", "n_f", "fishery_f", c("n_fi", "n"),
                 c("nbins_i", "minbin"), c("n_fi", "fishery"))
    for (fields in drop) {
      d <- data
      d[name(fields)] <- NULL
      expect_null(check(d), info = paste(c(prefix, fields), collapse = " "))
    }
    for (field in c("obs_flat", "obs_ints", "nbins_i", "n_fi", "n_int_fi", "n_f")) {
      d <- data
      d[[name(field)]] <- utils::head(d[[name(field)]], -1L)
      expect_null(check(d), info = paste(prefix, "short", field))
    }
    d <- data
    d[[name("obs_flat")]] <- as.character(d[[name("obs_flat")]])
    expect_null(check(d))
  }
})

test_that("a removed fleet is not named by a direct weight call", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 2L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L,
               removal_switch_f = c(1L, 0L))
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  said <- dm_messages(prep_wf_data(data, wide, wf_switch = "dirichlet_multinomial"))
  expect_match(said, "): fishery 2 (", fixed = TRUE)
  expect_no_match(said, "fishery 1", fixed = TRUE)
})

test_that("exactly 5% stays silent when floating point puts it above", {
  # 3 fish, 5% of them in seven bins that round to 0: the computed share is
  # 0.05 + 7e-18.
  data <- list(len_bin_start = 10, len_bin_width = 1, n_len = 30L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  wide[as.character(10:39)] <- as.list(c(133, rep(1, 7), rep(0, 22)) * 3 / 140)
  expect_length(dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial",
                                         lf_addtocomp = 0)), 0L)
})

test_that("large sample sizes are printed as plain numbers", {
  # One sample left out, two of 100,000 fish.
  wide <- data.frame(fishery = 1, year = 1:3, month = 1, ts = 1:3, `10` = c(1e5, 1e5, 0.1),
                     `20` = c(0, 0, 0.1), check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 1L)
  said <- dm_messages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial"))
  expect_match(said, "fishery 1 (100000; 1 of 3", fixed = TRUE)
})

test_that("a stored addtocomp above what was added does not hide lost bins", {
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 40L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  for (lower in seq(10, 400, by = 10)) wide[[as.character(lower)]] <- 0
  wide[["10"]] <- 4.7
  wide[["20"]] <- 0.3
  d <- suppressMessages(prep_lf_data(data, wide, lf_switch = "dirichlet_multinomial"))
  d$lf_addtocomp <- 0.002
  expect_identical(opal:::.opal_dm_rounding(d, "lf")$fishery, 1L)
})

