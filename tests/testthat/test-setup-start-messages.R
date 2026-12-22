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
  cfg <- suppressMessages(opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio))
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
  cfg <- setup_legacy_config("opal_baseline")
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
})

test_that("the integerisation message is the Dirichlet-multinomial's", {
  cfg <- opaka_cfg()
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- 1e12
  multinomial <- capture_messages(opal_setup(cfg))
  expect_false(any(grepl("integerization", multinomial)))
  dm <- suppressMessages(weights(cfg, "length_composition", distribution = "dirichlet_multinomial",
                                 var_adjust = 1e12))
  expect_message(suppressWarnings(opal_setup(dm)), class = "opal_setup_dm_integerization")
  expect_true(any(grepl("Dirichlet-multinomial integerization skipped",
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

test_that("years need the per-step deviation map", {
  dat <- opal_data(catch = data.frame(fleet = "longline", year = 2001:2003,
                                      value = c(120, 135, 110), units = "t"))
  cfg <- suppressMessages(opal_config(dat, dt = 0.25, catch_method = "harvest_rate"))
  yearly <- suppressMessages(recruitment(cfg, deviations = "per_year"))
  expect_error(parameter_values(yearly, "recruitment_deviation", years = 2001, init = 0.5),
               "need the \"per_step\" deviation map", class = "opal_verb_value")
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
  expect_false(any(grepl("integerization", capture_messages(opal_setup(cfg)))))
  # The same fleet fitted: reported.
  cfg <- suppressMessages(weights(cfg, "length_composition", "f2", use = TRUE))
  expect_true(any(grepl("integerization", capture_messages(opal_setup(cfg)))))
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
  cfg <- setup_legacy_config("opal_baseline")   # length and weight compositions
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
