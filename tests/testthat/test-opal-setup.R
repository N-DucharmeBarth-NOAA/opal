# opal_setup() (#243): validation in phases, the engine inputs, opal_obj(setup).

expect_setup_error <- function(cfg, class, regexp = NULL) {
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_errors")
  expect_s3_class(e, paste0("opal_", class))
  if (!is.null(regexp)) expect_match(conditionMessage(e), regexp, fixed = TRUE)
  invisible(e)
}

expect_setup_message <- function(cfg, class, regexp = NULL) {
  out <- NULL
  expect_message(out <- suppressWarnings(opal_setup(cfg)), class = paste0("opal_", class))
  ids <- out$messages$id
  expect_true(class %in% ids)
  if (!is.null(regexp)) {
    expect_match(out$messages$text[ids == class][1], regexp, fixed = TRUE)
  }
  invisible(out)
}

opaka <- function() setup_legacy_config("opakapaka")

# Legacy acceptance ------------------------------------------------------------------

for (model in c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft")) {
  test_that(sprintf("opal_setup() gives %s's 0.2.0 inputs and objective", model), {
    skip_on_cran()
    src <- setup_legacy_sources()[[model]]
    cfg <- setup_legacy_config(model)
    setup <- setup_quiet(cfg)
    expect_s3_class(setup, "opal_setup")
    expect_identical(setup$inputs$data, src$data)
    expect_identical(setup$inputs$parameters, src$parameters)
    expect_identical(setup$inputs$map, src$map)
    # wcpo_bet's bundled start is not feasible (raw inputs, see get_data()), so
    # its identity is the check above; test-length-grid.R builds a short one.
    if (model != "wcpo_bet") {
      via_setup <- suppressWarnings(opal_rtmb(opal_obj(setup)))
      direct <- suppressWarnings(opal_rtmb(opal_obj(src$data, src$parameters, src$map)))
      expect_identical(via_setup$par, direct$par)
      expect_identical(via_setup$fn(direct$par), direct$fn(direct$par))
      expect_identical(via_setup$gr(direct$par), direct$gr(direct$par))
    }
  })
}

test_that("opal_obj() keeps its 0.2.0 form and takes a setup's inputs", {
  setup <- setup_quiet(opaka())
  x <- opal_obj(setup, control = list(eval.max = 10), metadata = list(run = "a"))
  expect_identical(x$data, setup$inputs$data)
  expect_identical(x$control, list(eval.max = 10))
  expect_identical(x$provenance$metadata, list(run = "a"))
  expect_error(opal_obj(setup, parameters = setup$inputs$parameters),
               "`parameters` come from the configuration", class = "opal_setup_argument")
  expect_error(opal_obj(setup, map = list(), bounds = NULL), "`map` and `bounds`",
               class = "opal_setup_argument")
  expect_error(opal_setup(list()), "must be an opal_config object",
               class = "opal_setup_argument")
})

test_that("print() shows the setup and its messages", {
  setup <- setup_quiet(opaka())
  out <- capture.output(print(setup))
  expect_match(out[1], "<opal_setup> for the opal 0.2.0 engine")
  expect_true(any(grepl("^Parameters: \\d+ rows, \\d+ estimated", out)))
  expect_true(any(grepl("^Messages", out)))
  expect_s3_class(setup$messages, "data.frame")
  expect_identical(names(setup$messages), c("phase", "id", "kind", "text"))
})

# Collected errors -------------------------------------------------------------------

test_that("errors of one phase are collected; later phases do not run", {
  cfg <- opaka()
  cfg$parameters$version[cfg$parameters$parameter == "B0"] <- "nowhere"
  cfg$likelihood$target[cfg$likelihood$component == "index"][1] <- "no_index"
  # An engine-phase problem as well: not reported while references fail.
  cfg <- setting(cfg, "catch_method", "pope")
  e <- expect_setup_error(cfg, "setup_reference")
  expect_identical(e$phase, "references")
  expect_identical(nrow(e$problems), 2L)
  expect_match(conditionMessage(e), "found 2 problems")
  expect_match(conditionMessage(e), "stock_recruit version 'nowhere'", fixed = TRUE)
  expect_match(conditionMessage(e), "index 'no_index'", fixed = TRUE)
  expect_false(inherits(e, "opal_stage_catch_method"))
})

test_that("one phase reports every stage a configuration needs", {
  cfg <- suppressMessages(setting(opaka(), "catch_method", "pope"))
  cfg$versions$deviation[cfg$versions$quantity == "catchability"] <- "iid"
  e <- expect_setup_error(cfg, "stage_catch_method", "until stage 6")
  expect_s3_class(e, "opal_stage_deviations")
  expect_identical(e$phase, "engine")
})

# Section 9.4: validation ------------------------------------------------------------

test_that("setup_config_format: a configuration from a newer opal", {
  cfg <- opaka()
  cfg$settings$value[[which(cfg$settings$setting == "config_format")]] <- 99L
  expect_setup_error(cfg, "setup_config_format", "format 99")
})

test_that("setup_setting: unknown settings, bad values and targets (A8)", {
  cfg <- opaka()
  cfg$settings$value[[which(cfg$settings$setting == "dt")]] <- "one"
  expect_setup_error(cfg, "setup_setting", "Setting 'dt' must be one finite number")
  cfg <- opaka()
  i <- which(cfg$settings$setting == "f_cap")
  cfg$settings$target[i] <- "fleet_1"
  expect_setup_error(cfg, "setup_setting", "takes no target")
})

test_that("setup_calendar: an edited calendar, and stale split catch rows", {
  cfg <- opaka()
  cfg$calendar$year[1] <- 1800L
  expect_setup_error(cfg, "setup_calendar", "The calendar does not match")
  # Split catch rows (#239) whose steps no longer match the calendar.
  data <- suppressMessages(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001, season = 1L, value = 100, units = "t"),
    seasons = data.frame(season = 1L, month = 1:6)))
  cfg <- suppressMessages(opal_config(data, dt = 0.25, catch_method = "harvest_rate"))
  split <- which(cfg$timing$process == "catch" & !is.na(cfg$timing$year))
  expect_length(split, 2L)
  cfg$timing$step[split] <- cfg$timing$step[split] + 1L
  expect_setup_error(cfg, "setup_calendar", "split catch rows of 'a'")
})

test_that("setup_reference and setup_duplicate on parameters, likelihood and phases", {
  cfg <- opaka()
  cfg$parameters$parameter[1] <- "no_such"
  expect_setup_error(cfg, "setup_reference", "parameter 'no_such'")
  cfg <- opaka()
  cfg$parameters <- rbind(cfg$parameters, cfg$parameters[1, ])
  expect_setup_error(cfg, "setup_duplicate", "`parameters` has 2 rows")
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "initial_f")[1]
  cfg$parameters$target[i] <- "nobody"
  expect_setup_error(cfg, "setup_reference", "fleet 'nobody'")
  cfg <- opaka()
  cfg$likelihood$target[cfg$likelihood$component == "recruitment"] <- "x"
  expect_setup_error(cfg, "setup_reference", "a component without targets")
  cfg <- opaka()
  cfg$structure_unused <- NULL
  cfg$versions$version[cfg$versions$quantity == "stock_recruit"] <- NA
  expect_setup_error(cfg, "setup_reference")
})

test_that("setup_option: unknown option names", {
  cfg <- opaka()
  cfg$likelihood$tails[!is.na(cfg$likelihood$tails)][1] <- "cut"
  expect_setup_error(cfg, "setup_option", "`likelihood`$tails is 'cut'")
  cfg <- opaka()
  cfg$parameters$prior[1] <- "uniform"
  expect_setup_error(cfg, "setup_option", "`parameters`$prior is 'uniform'")
})

test_that("setup_integer_code: integer codes in option columns", {
  cfg <- opaka()
  cfg$versions$form[cfg$versions$quantity == "selectivity_length"][1] <- "2"
  expect_setup_error(cfg, "setup_integer_code", "not the integer code 2")
})

test_that("setup_parameter_value: values, bounds, stale row counts (U6)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$init[i] <- NA
  expect_setup_error(cfg, "setup_parameter_value", "missing (init NA)")
  cfg <- opaka()
  cfg$parameters$init[i] <- cfg$parameters$upper[i] * 2
  expect_setup_error(cfg, "setup_parameter_value", "outside its bounds")
  cfg <- opaka()
  rd <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters <- cfg$parameters[-rd[length(rd)], ]
  expect_setup_error(cfg, "setup_parameter_value", "needs one per step")
  cfg <- opaka()
  cfg$parameters$index[rd[1]] <- 9999L
  expect_setup_error(cfg, "setup_parameter_value", "outside 1-")
  cfg <- opaka()
  sel <- which(cfg$parameters$parameter == "selectivity")
  cfg$parameters <- cfg$parameters[-sel[6], ]
  expect_setup_error(cfg, "setup_parameter_value", "slot")
})

test_that("setup_transform, setup_share_conflict and setup_prior", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$transform[i] <- "logit"
  expect_setup_error(cfg, "setup_transform", "reserved for a later stage")
  cfg$parameters$transform[i] <- "none"
  expect_setup_error(cfg, "setup_transform", "estimated on the log scale")
  cfg <- opaka()
  sel <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$estimate)
  cfg$parameters$share[sel[1:2]] <- "shared"
  cfg$parameters$upper[sel[2]] <- 6
  expect_setup_error(cfg, "setup_share_conflict", "differ in bounds")
  cfg <- opaka()
  cfg$parameters$prior[i] <- "normal"
  cfg$parameters$prior_par1[i] <- 1
  cfg$parameters$prior_par2[i] <- 1
  expect_setup_error(cfg, "setup_prior", "no form on its estimation scale")
  cfg$parameters$prior[i] <- "lognormal"
  cfg$parameters$prior_par2[i] <- -1
  expect_setup_error(cfg, "setup_prior", "must be > 0")
})

test_that("setup_share_conflict: every column, one message per label, in the order of the rows", {
  problems <- function(cfg) {
    out <- character()
    .opal_setup_check_shares(cfg, function(id, text) out <<- c(out, text))
    out
  }
  # Two recruitment deviations with one label that differ in one column.
  for (case in list(list("estimate", FALSE, "estimate"), list("lower", -9, "bounds"),
                    list("upper", 9, "bounds"), list("transform", "log", "transform"),
                    list("random", TRUE, "random"))) {
    cfg <- engine_config()
    i <- which(cfg$parameters$parameter == "recruitment_deviation")[1:2]
    cfg$parameters$share[i] <- "tie"
    expect_identical(problems(cfg), character(), label = case[[1]])
    cfg$parameters[[case[[1]]]][i[2]] <- case[[2]]
    expect_identical(problems(cfg), sprintf(
      "Parameter 'recruitment_deviation' elements sharing 'tie' differ in %s.", case[[3]]))
  }
  # Two labels, the first with three rows.
  cfg <- engine_config()
  i <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$share[i[1:5]] <- c("one", "one", "one", "two", "two")
  cfg$parameters$upper[i[c(3, 5)]] <- 9
  expect_identical(problems(cfg), sprintf(
    "Parameter 'recruitment_deviation' elements sharing '%s' differ in bounds.", c("one", "two")))

  # Selectivity at length for fleet a, at age for fleet b.
  mixed <- engine_quiet(form(engine_config(), "selectivity_age", "b", "logistic"))
  rows <- function(cfg, quantity) {
    which(cfg$parameters$quantity == quantity & cfg$parameters$estimate)
  }
  at_length <- rows(mixed, "selectivity_length")
  at_age <- rows(mixed, "selectivity_age")
  # Fixed rows are not parameters: their labels tie nothing, across quantities.
  cfg <- mixed
  cfg$parameters$share[c(at_length[1], at_age[1])] <- "tie"
  expect_match(problems(cfg), "'tie' is used by")
  cfg$parameters$estimate[c(at_length[1], at_age[1])] <- FALSE
  expect_identical(problems(cfg), character())
  # Two labels across the two quantities, the first with three rows.
  cfg <- mixed
  extra <- cfg$parameters[at_length[1], ]
  extra$version <- "extra"
  cfg$parameters <- rbind(cfg$parameters, extra)
  cfg$parameters$share[c(at_length[1], at_age[1], nrow(cfg$parameters))] <- "one"
  cfg$parameters$share[c(at_length[2], at_age[2])] <- "two"
  expect_identical(sub(" is used by.*", "", problems(cfg)),
                   sprintf("The share label '%s'", c("one", "two")))
  # Parameters that the 0.2.0 engine does not have are apart by quantity.
  cfg <- engine_config()
  extra <- cfg$parameters[1:2, ]
  extra$quantity <- c("first", "second")
  extra$parameter <- "own"
  extra$estimate <- TRUE
  extra$share <- "tie"
  cfg$parameters <- rbind(cfg$parameters, extra)
  expect_identical(problems(cfg), character())
})

test_that("setup_likelihood and setup_bins", {
  cfg <- opaka()
  j <- which(cfg$likelihood$component == "length_composition")[1]
  cfg$likelihood$var_adjust[j] <- 0
  expect_setup_error(cfg, "setup_likelihood", "var_adjust 0")
  cfg <- opaka()
  cfg$likelihood$min_size[j] <- 0.5 + .opal_setting(cfg, "length_bin_start")
  expect_setup_error(cfg, "setup_likelihood", "is not the lower edge of a model length bin")
  cfg <- opaka()
  comps <- cfg$data$compositions
  comps$bin_upper[which.max(comps$bin_upper)] <- comps$bin_upper[which.max(comps$bin_upper)] + 500
  cfg$data$compositions <- comps
  cfg$data <- suppressMessages(opal_data(cfg$data))
  expect_setup_error(cfg, "setup_bins", "outside the grid")
})

test_that("setup_bins_rebinned replaces prep_lf_data()'s warning", {
  cfg <- opaka()
  comps <- cfg$data$compositions
  first <- comps$fleet == comps$fleet[1] & comps$year == comps$year[1]
  k <- which(first)[2]
  comps$bin_lower[k] <- comps$bin_lower[k] + 0.4 * (comps$bin_upper[k] - comps$bin_lower[k])
  comps$bin_upper[k - 1L] <- comps$bin_lower[k]
  cfg$data$compositions <- comps
  cfg$data <- suppressMessages(opal_data(cfg$data))
  out <- NULL
  # prep_lf_data()'s other warning (a bin narrower than the grid's) is not
  # setup's concern here.
  narrower <- function(w) if (grepl("narrower than the model grid", conditionMessage(w)))
    invokeRestart("muffleWarning")
  withCallingHandlers(
    expect_no_warning(expect_message(out <- opal_setup(cfg),
                                     class = "opal_setup_bins_rebinned"),
                      message = "misaligned"),
    warning = narrower)
  expect_true("setup_bins_rebinned" %in% out$messages$id)
  # prep_lf_data()'s own warning (the narrower bin) is recorded with id NA.
  engine <- out$messages[is.na(out$messages$id), , drop = FALSE]
  expect_identical(unique(engine$kind), "warning")
  expect_identical(unique(engine$phase), "inputs")
  expect_true(any(grepl("narrower than the model grid", engine$text)))
  strict <- cfg
  strict$settings$value[[which(strict$settings$setting == "composition_require_aligned")]] <- TRUE
  expect_setup_error(strict, "setup_bins", "composition_require_aligned is TRUE")
})

test_that("setup_phases and setup_phase_table (A14)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$phase[i] <- 3L
  expect_setup_error(cfg, "setup_phases", "Phase 2: no parameter starts in it")
  cfg <- opaka()
  cfg$phases <- data.frame(phase = 1L, quantity = "stock_recruit", parameter = "B0",
                           version = "nowhere", target = NA_character_, group = "all",
                           index = 1L, free = FALSE)
  expect_setup_error(cfg, "setup_phases", "names no row of `parameters`")
  cfg <- opaka()
  cfg$phases <- data.frame(phase = 1:2, quantity = "stock_recruit", parameter = "B0",
                           version = "stock", target = NA_character_, group = "all",
                           index = 1L, free = c(FALSE, TRUE))
  cfg$parameters$phase[i] <- 2L
  expect_setup_message(cfg, "setup_phase_table", "replaces the phase column")
})

test_that("setup_phases: hyperparameters of phased random effects (R1)", {
  cfg <- opaka()
  rd <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate
  cfg$parameters$random[rd] <- TRUE
  cfg$parameters$phase[cfg$parameters$parameter == "B0"] <- 2L
  s <- cfg$parameters$parameter == "sigma_r"
  cfg$parameters$estimate[s] <- TRUE
  expect_setup_error(cfg, "setup_phases", "'sigma_r' is free while the random effects")
})

test_that("setup_partition_group, setup_pool_share, setup_fraction, setup_timing_missing", {
  cfg <- opaka()
  cfg$partition_groups <- rbind(cfg$partition_groups,
                                data.frame(group = "g", partition = "nope", origin = "user"))
  expect_setup_error(cfg, "setup_partition_group")
  cfg <- opaka()
  cfg$recruitment$share <- 0.5
  expect_setup_error(cfg, "setup_pool_share", "sum to 0.5")
  cfg <- opaka()
  cfg$timing$fraction[cfg$timing$process == "spawning"] <- 1.5
  expect_setup_error(cfg, "setup_fraction", "has fraction 1.5")
  cfg <- opaka()
  cfg$timing <- cfg$timing[cfg$timing$process != "spawning", ]
  expect_setup_error(cfg, "setup_timing_missing", "No timing for spawning")
})

test_that("setup_no_version: a configuration without biology", {
  data <- suppressMessages(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001:2003, value = 1, units = "t")))
  cfg <- suppressMessages(opal_config(data, dt = 1, catch_method = "harvest_rate"))
  cfg <- suppressMessages(form(cfg, "selectivity_length", NULL, "logistic"))
  e <- expect_setup_error(cfg, "setup_no_version", "No growth, growth_variability")
  expect_s3_class(e, "opal_setup_setting")
})

test_that("setup_no_version and setup_version_overlap", {
  cfg <- opaka()
  cfg$version_map <- cfg$version_map[cfg$version_map$quantity != "catchability", ]
  expect_setup_error(cfg, "setup_no_version", "No catchability version applies")
})

test_that("setup_units_converted lists observation conversions", {
  cfg <- opaka()
  fleet <- cfg$data$fleets$fleet[1]
  data <- cfg$data
  data$fleets$units[1] <- "kg"
  data$catch$units[data$catch$fleet == fleet] <- "kg"
  cfg$data <- suppressMessages(opal_data(data))
  e <- tryCatch(suppressWarnings(opal_setup(cfg)),
                opal_setup_units_converted = function(m) m)
  expect_s3_class(e, "opal_setup_units_converted")
  expect_match(conditionMessage(e), sprintf("catch of '%s': kg to t (x 0.001)", fleet),
               fixed = TRUE)
})

test_that("setup_composition_n flags large multinomial samples", {
  cfg <- setup_legacy_config("opal_baseline")
  # The baseline's own var_adjust (10000-40000) already takes the effective n
  # well below the limit (#347): reset it to see the raw sample sizes flagged.
  cfg$likelihood$var_adjust[grepl("_composition$", cfg$likelihood$component)] <- 1
  expect_setup_message(cfg, "setup_composition_n", "large input sample sizes")
})

test_that("setup_catchability_centred, setup_version_no_data, setup_defaults", {
  cfg <- opaka()
  cfg$parameters$estimate[cfg$parameters$parameter == "catchability"] <- FALSE
  expect_setup_message(cfg, "setup_catchability_centred", "centred unit")
  cfg <- opaka()
  i <- cfg$parameters$parameter == "B0"
  cfg$parameters$origin[i] <- "default"
  expect_setup_message(cfg, "setup_defaults", "stock_recruit 1")
  # A catchability version with no index rows in its steps.
  cfg <- opaka()
  index <- unique(cfg$data$indices$index)[1]
  first_year <- .opal_setting(cfg, "first_year")
  first <- first_year + 10L
  # The index starts ten years later; two catchability blocks, the first
  # (from the first model year) without index rows.
  data <- cfg$data
  data$indices <- data$indices[data$indices$year >= first, , drop = FALSE]
  cfg$data <- suppressMessages(opal_data(data))
  cfg <- suppressMessages(vary(cfg, "catchability", index, by_blocks(first)))
  w <- NULL
  withCallingHandlers(
    tryCatch(opal_setup(cfg), opal_setup_errors = function(e) NULL),
    opal_setup_version_no_data = function(x) {
      w <<- x
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage"))
  expect_s3_class(w, "opal_setup_version_no_data")
  expect_match(conditionMessage(w), sprintf("Catchability version '%s_%d'", index, first_year),
               fixed = TRUE)
})

test_that("setup_bins_grid_short when the grid ends below the largest fish", {
  cfg <- opaka()
  i <- cfg$parameters$parameter == "growth_L2"
  cfg$parameters$init[i] <- cfg$parameters$init[i] * 3
  cfg$parameters$upper[i] <- Inf
  expect_setup_message(cfg, "setup_bins_grid_short", "mean length + 2 SD of the oldest age")
})

test_that("setup_legacy_recomputed and setup_legacy_random_bounds pass through", {
  cfg <- opaka()
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <-
    cfg$parameters$init[cfg$parameters$parameter == "B0"] * 1.1
  expect_setup_message(cfg, "setup_legacy_recomputed", "Parameters changed since import")
})

# Section 9.5: not available on this engine ---------------------------------------------

test_that("catch method, timing and intervals", {
  cfg <- suppressMessages(setting(opaka(), "catch_method", "continuous"))
  expect_setup_error(cfg, "stage_catch_method", "until stage 10 (continuous F)")
  cfg <- opaka()
  k <- which(cfg$timing$process == "catch")[1]
  cfg$timing$fraction[k] <- 0.5
  e <- expect_setup_error(cfg, "stage_catch_timing", "until stage 6")
  expect_s3_class(e, "opal_stage_biology_timing")
  cfg$timing$fraction_end[k] <- 0.9
  expect_setup_error(cfg, "setup_catch_interval", paste(
    "`timing`: catch of 'fleet_1' has fraction_end = 0.9, but catch_method \"harvest_rate\" takes",
    "the catch at one instant. Remove fraction_end."))
  cfg <- opaka()
  k <- which(cfg$timing$process == "index")[1]
  cfg$timing$fraction_end[k] <- 0.5
  expect_setup_error(cfg, "stage_catch_interval", "until stage 10")
  cfg$timing$fraction_end[k] <- NA
  cfg$timing$fraction[k] <- 0.5
  expect_setup_error(cfg, "stage_observation_timing", "Observation timing")
  j <- which(cfg$likelihood$component == "length_composition")
  cfg$likelihood$form[j] <- "catch_weighted"
  expect_setup_error(cfg, "stage_composition_form", "Catch-weighted")
})

test_that("spawning and recruitment", {
  cfg <- opaka()
  cfg$timing$fraction[cfg$timing$process == "spawning"] <- 0.5
  expect_setup_error(cfg, "stage_spawning", "until stage 7")
  cfg <- opaka()
  cfg$recruitment$deviations <- "per_year"
  expect_setup_error(cfg, "stage_recruitment", "until stage 7")
  cfg <- opaka()
  rd <- which(cfg$parameters$parameter == "recruitment_deviation")
  extra <- cfg$parameters[rd, ]
  extra$target <- "stock"
  cfg$parameters <- rbind(cfg$parameters, extra)
  expect_setup_error(cfg, "stage_recruitment", "by pool or settlement group")
})

test_that("versions, forms, deviations and random effects", {
  cfg <- opaka()
  fleet <- cfg$data$fleets$fleet[1]
  cfg <- suppressMessages(vary(cfg, "selectivity_length", fleet,
                               by_blocks(.opal_setting(cfg, "first_year") + 5L)))
  expect_setup_error(cfg, "stage_versions", "until stage 5")
  cfg <- opaka()
  cfg <- suppressMessages(form(cfg, "selectivity_length", fleet, "fixed"))
  expect_setup_error(cfg, "stage_selectivity_form", "form \"fixed\"")
  cfg <- opaka()
  cfg$versions$form[cfg$versions$quantity == "catchability"][1] <- "analytic"
  expect_setup_error(cfg, "stage_catchability_form", "until stage 8")
  cfg <- opaka()
  cfg$versions$deviation[cfg$versions$quantity == "growth"] <- "random_walk"
  expect_setup_error(cfg, "stage_deviations", "until stage 5")
  cfg <- opaka()
  cfg$versions$effect[cfg$versions$quantity == "growth"] <- "random"
  expect_setup_error(cfg, "stage_random_effects", "Random effects on versions")
  cfg <- opaka()
  cfg$versions <- rbind(cfg$versions, data.frame(
    quantity = "survival", version = "base", form = "none", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  cfg$version_map <- rbind(cfg$version_map, cfg$version_map[1, ])
  n <- nrow(cfg$version_map)
  cfg$version_map[n, c("quantity", "target", "version")] <- list("survival", NA, "base")
  expect_setup_error(cfg, "stage_survival_error", "survival process error")
})

test_that("phased random effects are stage 1b (R1)", {
  cfg <- opaka()
  rd <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate
  cfg$parameters$random[rd] <- TRUE
  cfg$parameters$phase[cfg$parameters$parameter == "B0"] <- 2L
  expect_setup_error(cfg, "stage_random_effects", "until stage 1b")
})

test_that("initial state, partitions, areas, morphs and outputs", {
  cfg <- suppressMessages(initial_state(opaka(), "depletion", depletion = 0.5))
  expect_setup_error(cfg, "stage_initial_state", "until stage 9")
  cfg <- suppressMessages(partition(opaka(), sex = c("female", "male")))
  expect_setup_error(cfg, "stage_sex", "until stage 11a")
  cfg <- suppressMessages(partition(opaka(), areas = c("north", "south")))
  expect_setup_error(cfg, "stage_area", "until stage 11b")
  cfg <- opaka()
  cfg$partitions$morph <- "slow"
  expect_setup_error(cfg, "stage_morph", "Growth-morph")
  cfg <- opaka()
  cfg$outputs$adreport[5] <- TRUE
  expect_setup_error(cfg, "stage_outputs", "until stage 1b")
})

test_that("likelihood components and distributions reserved for later", {
  cfg <- opaka()
  extra <- cfg$likelihood[cfg$likelihood$component == "length_composition", ][1, ]
  extra$component <- "catch"
  cfg$likelihood <- rbind(cfg$likelihood, extra)
  expect_setup_error(cfg, "stage_catch_likelihood", "catch with error")
  cfg <- opaka()
  j <- which(cfg$likelihood$component == "length_composition")
  cfg$likelihood$distribution[j] <- "dirichlet_multinomial_linear"
  expect_setup_error(cfg, "stage_distribution", "not scheduled")
  cfg <- opaka()
  extra$component <- "age_composition"
  cfg$likelihood <- rbind(cfg$likelihood, extra)
  expect_setup_error(cfg, "stage_age_data", "age data")
  cfg <- opaka()
  extra$component <- "discard"
  cfg$likelihood <- rbind(cfg$likelihood, extra)
  expect_setup_error(cfg, "stage_retention", "retention and discards")
})

test_that("reserved parameters are stage messages, not format errors", {
  cfg <- opaka()
  fleet <- cfg$data$fleets$fleet[1]
  version <- cfg$version_map$version[cfg$version_map$quantity == "selectivity_length" &
                                       cfg$version_map$target == fleet][1]
  row <- cfg$parameters[cfg$parameters$parameter == "selectivity" &
                          cfg$parameters$version == version, ][1, ]
  row$parameter <- "selectivity_spline_knot"
  row$estimate <- FALSE
  row$prior <- "none"
  row$prior_par1 <- row$prior_par2 <- NA_real_
  row$lower <- -Inf
  row$upper <- Inf
  cfg$parameters <- rbind(cfg$parameters, row)
  expect_setup_error(cfg, "stage_selectivity_form", "selectivity_spline_knot")
  cfg <- opaka()
  row$parameter <- "catch_sd"
  row$quantity <- "catch_observation"
  row$version <- NA_character_
  row$target <- fleet
  row$transform <- "log"
  row$init <- 0.05
  row$lower <- 0
  cfg$parameters <- rbind(cfg$parameters, row)
  expect_setup_error(cfg, "stage_catch_likelihood", "The parameter 'catch_sd'")
})

test_that("setup_catch_shares: pulses of a fleet and step sum to 1", {
  cfg <- opaka()
  k <- which(cfg$timing$process == "catch")[1]
  cfg$timing$share[k] <- 0.7
  expect_setup_error(cfg, "setup_catch_shares", "sum to 0.7")
})

test_that("reserved quantities, forms, outputs and step 0 reach their stage", {
  add_version <- function(cfg, quantity, form, target = NA_character_, step = NA_integer_,
                          version = "base") {
    cfg$versions <- rbind(cfg$versions, data.frame(
      quantity = quantity, version = version, form = form, basis = NA_character_,
      deviation = "none", effect = "fixed", origin = "user"))
    row <- cfg$version_map[1, ]
    row$quantity <- quantity
    row$target <- target
    row$step <- step
    row$version <- version
    cfg$version_map <- rbind(cfg$version_map, row)
    cfg
  }
  cfg <- add_version(opaka(), "recruitment_distribution", "shares", target = "stock")
  expect_setup_error(cfg, "stage_area", "form \"shares\" (version 'base')")
  fleet <- opaka()$data$fleets$fleet[1]
  cfg <- add_version(opaka(), "retention", "logistic", target = fleet, version = "ret")
  expect_setup_error(cfg, "stage_retention", "not scheduled")
  cfg <- add_version(opaka(), "ageing_error", "normal", target = fleet, version = "reader")
  expect_setup_error(cfg, "stage_age_data", "ageing_error")
  cfg <- opaka()
  v <- cfg$versions$quantity == "selectivity_length" & cfg$versions$form != "none"
  cfg$versions$form[which(v)[1]] <- "cubic_spline"
  e <- expect_setup_error(cfg, "stage_selectivity_form", "cubic_spline")
  cfg <- opaka()
  cfg$outputs <- rbind(cfg$outputs, cfg$outputs[1, ])
  n <- nrow(cfg$outputs)
  cfg$outputs$quantity[n] <- "vulnerable_biomass"
  cfg$outputs$target[n] <- fleet
  expect_setup_error(cfg, "stage_outputs", "until stage 1b")
  cfg <- opaka()
  i <- which(cfg$version_map$quantity == "selectivity_length" & cfg$version_map$target == fleet)
  row <- cfg$version_map[i[1], ]
  row$step <- 0L
  cfg$version_map <- rbind(cfg$version_map, row)
  expect_setup_error(cfg, "stage_initial_state", "initial cycle (step 0)")
})

test_that("phased random effects are found with a `phases` table too (R1)", {
  cfg <- opaka()
  rd <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate
  cfg$parameters$random[rd] <- TRUE
  # B0 held in phase 1 and free in phase 2: two phases, the deviations free
  # from phase 1.
  cfg$phases <- data.frame(phase = 1:2, quantity = "stock_recruit", parameter = "B0",
                           version = "stock", target = NA_character_, group = "all",
                           index = 1L, free = c(FALSE, TRUE))
  expect_setup_error(cfg, "stage_random_effects", "until stage 1b")
  # sigma_r free in phase 1, while the deviations are still fixed effects.
  s <- cfg$parameters$parameter == "sigma_r"
  cfg$parameters$estimate[s] <- TRUE
  expect_setup_error(cfg, "setup_phases", "Phase 1: 'sigma_r' is free while the random effects")
})

test_that("a row with an unknown version is not also counted as missing (no cascade)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "selectivity")[1]
  cfg$parameters$version[i] <- "nowhere"
  e <- expect_setup_error(cfg, "setup_reference", "selectivity_length version 'nowhere'")
  expect_identical(e$phase, "references")
  expect_identical(nrow(e$problems), 1L)
  expect_false(inherits(e, "opal_setup_parameter_value"))
  # The same row count problem on its own, worded per slot.
  cfg <- opaka()
  cfg$parameters <- cfg$parameters[-i, ]
  e <- expect_setup_error(cfg, "setup_parameter_value",
                          "needs one per slot of form \"logistic\" (6); element 1 is missing")
  expect_identical(e$phase, "counts")
})

test_that("problems of one parameter are listed five at most, then counted", {
  cfg <- opaka()
  rd <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$init[rd] <- NA
  e <- expect_setup_error(cfg, "setup_parameter_value", "more rows with problems")
  expect_identical(nrow(e$problems), 6L)
})

# Copilot review of PR 313 (C1-C21) ---------------------------------------------

test_that("C1: deviation rows on a version without deviations are stage_deviations", {
  cfg <- opaka()
  row <- cfg$parameters[cfg$parameters$parameter == "growth_L1", ][1, ]
  row$parameter <- "growth_deviation"
  row$index <- 1L
  row$init <- 0
  row$estimate <- FALSE
  row$transform <- "none"
  row$lower <- -Inf
  row$upper <- Inf
  row$prior <- "none"
  row$prior_par1 <- row$prior_par2 <- NA_real_
  cfg$parameters <- rbind(cfg$parameters, row)
  expect_setup_error(cfg, "stage_deviations", "growth_deviation")
})

test_that("C2: observations without their timing rows are setup_timing_missing", {
  cfg <- opaka()
  k <- which(cfg$timing$process == "index")[3]
  cfg$timing <- cfg$timing[-k, ]
  expect_setup_error(cfg, "setup_timing_missing", "No timing for index")
  cfg <- opaka()
  k <- which(cfg$timing$process == "composition")[2]
  cfg$timing <- cfg$timing[-k, ]
  expect_setup_error(cfg, "setup_timing_missing", "No timing for composition")
  cfg <- opaka()
  k <- which(cfg$timing$process == "index")[3]
  cfg$timing$step[k] <- cfg$timing$step[k] + 1L
  expect_setup_error(cfg, "setup_calendar", "index")
})

test_that("C3: a required parameter with no rows is setup_parameter_value", {
  cfg <- opaka()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "B0", ]
  expect_setup_error(cfg, "setup_parameter_value", "Parameter 'B0' (version 'stock'")
  cfg <- opaka()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "growth_L1", ]
  expect_setup_error(cfg, "setup_parameter_value", "Parameter 'growth_L1'")
})

test_that("C4: split rows of a catch row inside the calendar sum to 1", {
  data <- suppressMessages(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001, season = 1L, value = 100, units = "t"),
    seasons = data.frame(season = 1L, month = 1:6)))
  cfg <- suppressMessages(opal_config(data, dt = 0.25, catch_method = "harvest_rate"))
  split <- which(cfg$timing$process == "catch" & !is.na(cfg$timing$year))
  cfg$timing$share[split] <- 0.2
  expect_setup_error(cfg, "setup_catch_shares", "sum to 0.4")
})

test_that("C5: estimating a fixed input of this engine is setup_parameter_value", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "natural_mortality")[1]
  cfg$parameters$estimate[i] <- TRUE
  expect_setup_error(cfg, "setup_parameter_value", "a fixed input on this engine")
})

test_that("C6: elements sharing a level are free in the same phases", {
  cfg <- opaka()
  sel <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$estimate)
  cfg$parameters$share[sel[1:2]] <- "shared"
  cfg$parameters$phase[sel[2]] <- 2L
  expect_setup_error(cfg, "setup_share_conflict", "differ in phases")
})

test_that("C7: weight-composition min_size and max_size are on the weight grid", {
  cfg <- setup_legacy_config("opal_baseline")
  j <- which(cfg$likelihood$component == "weight_composition")[1]
  cfg$likelihood$min_size[j] <- .opal_setting(cfg, "weight_bin_start") +
    0.5 * .opal_setting(cfg, "weight_bin_width")
  expect_setup_error(cfg, "setup_likelihood", "weight bin")
  cfg$likelihood$min_size[j] <- -100
  expect_setup_error(cfg, "setup_likelihood", "weight bin")
  # Both on the grid, min above max (fix check 2, G2).
  start <- .opal_setting(cfg, "weight_bin_start")
  width <- .opal_setting(cfg, "weight_bin_width")
  cfg$likelihood$min_size[j] <- start + 2 * width
  cfg$likelihood$max_size[j] <- start + width
  expect_setup_error(cfg, "setup_likelihood", "is above max_size")
})

test_that("C8: an estimated element held in the last phase is setup_phases", {
  cfg <- opaka()
  cfg$phases <- data.frame(phase = 1:2, quantity = "stock_recruit", parameter = "B0",
                           version = "stock", target = NA_character_, group = "all",
                           index = 1L, free = c(TRUE, FALSE))
  expect_setup_error(cfg, "setup_phases", "held in the last phase")
})

test_that("C9: phases are taken from estimated rows only", {
  cfg <- opaka()
  est <- cfg$parameters$estimate
  cfg$parameters$phase[est] <- 2L
  expect_setup_error(cfg, "setup_phases", "Phase 1: no parameter starts in it")
  cfg <- opaka()
  cfg$parameters$phase[which(cfg$parameters$parameter == "B0")] <- 0L
  e <- expect_setup_error(cfg, "setup_phases", "Phase 0: phases are numbered from 1")
  expect_false(grepl("Phase NA", conditionMessage(e)))
})

test_that("C10: a retention version with form \"none\" is a no-op", {
  cfg <- opaka()
  fleet <- cfg$data$fleets$fleet[1]
  cfg$versions <- rbind(cfg$versions, data.frame(
    quantity = "retention", version = "keep_all", form = "none", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  row <- cfg$version_map[1, ]
  row[c("quantity", "target", "version")] <- list("retention", fleet, "keep_all")
  row$step <- NA_integer_
  cfg$version_map <- rbind(cfg$version_map, row)
  setup <- setup_quiet(cfg)
  # Recomputed from the tables (the versions changed): selectivity equal to
  # rounding of the natural-unit round trip.
  base <- setup_quiet(opaka())$inputs$parameters
  expect_identical(setup$inputs$parameters[setdiff(names(base), "par_sel")],
                   base[setdiff(names(base), "par_sel")])
  expect_equal(setup$inputs$parameters$par_sel, base$par_sel, tolerance = 1e-13)
})

test_that("C11: a malformed table stops the format phase with its own problem", {
  cfg <- opaka()
  cfg$settings <- 1L
  e <- expect_setup_error(cfg, "config_structure")
  expect_identical(e$phase, "format")
})

test_that("C12: version-driven recruitment shares reach their stage message", {
  cfg <- opaka()
  cfg$versions <- rbind(cfg$versions, data.frame(
    quantity = "recruitment_distribution", version = "split", form = "shares",
    basis = NA_character_, deviation = "none", effect = "fixed", origin = "user"))
  row <- cfg$version_map[1, ]
  row[c("quantity", "target", "version")] <- list("recruitment_distribution", "stock", "split")
  row$step <- NA_integer_
  cfg$version_map <- rbind(cfg$version_map, row)
  cfg$recruitment$share <- NA_real_
  expect_setup_error(cfg, "stage_area", "recruitment_distribution")
})

test_that("C13: a parameter row with no index is setup_parameter_value", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "recruitment_deviation")[1]
  cfg$parameters$index[i] <- NA_integer_
  expect_setup_error(cfg, "setup_parameter_value", "no index")
  # Any parameter, not only recruitment deviations (fuzz group G4).
  for (p in c("natural_mortality", "initial_bias_adjustment", "selectivity")) {
    cfg <- opaka()
    i <- which(cfg$parameters$parameter == p)[1]
    cfg$parameters$index[i] <- NA_integer_
    expect_setup_error(cfg, "setup_parameter_value", sprintf("Parameter '%s'", p))
  }
})

test_that("C14: recruitment deviations per year reach stage_recruitment", {
  cfg <- setup_legacy_config("opal_baseline")
  cfg <- suppressMessages(recruitment(cfg, deviations = "per_year"))
  e <- expect_setup_error(cfg, "stage_recruitment", "until stage 7")
  expect_false(inherits(e, "opal_setup_parameter_value"))
})

test_that("C15: initial deviations are counted per age class, not per step", {
  cfg <- opaka()
  # A calendar shorter than the age classes: initial deviations (per age)
  # are not per-step deviations.
  cfg$calendar <- cfg$calendar[seq_len(30L), ]
  problems <- character()
  .opal_setup_check_row_counts(cfg, function(id, text) problems <<- c(problems, text))
  expect_false(any(grepl("initial_deviation", problems)))
})

test_that("C16: movement rows between areas reach stage_area", {
  cfg <- suppressMessages(partition(opaka(), areas = c("north", "south")))
  cfg <- suppressMessages(move(cfg, from = "north", to = "south"))
  e <- expect_setup_error(cfg, "stage_area", "until stage 11b")
  expect_false(inherits(e, "opal_setup_parameter_value"))
})

test_that("C17: values on a log scale are not negative", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "growth_L1")
  cfg$parameters$estimate[i] <- FALSE
  cfg$parameters$init[i] <- -1
  cfg$parameters$lower[i] <- -Inf
  expect_setup_error(cfg, "setup_parameter_value", "negative")
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$lower[i] <- -1
  expect_setup_error(cfg, "setup_parameter_value", "negative")
  # 0 on a log scale: a value only where the engine takes -Inf (G1).
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "growth_L1")
  cfg$parameters$estimate[i] <- FALSE
  cfg$parameters$init[i] <- 0
  expect_setup_error(cfg, "setup_parameter_value", "0 on its log scale")
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "index_extra_sd")
  cfg$parameters$estimate[i] <- FALSE
  cfg$parameters$init[i] <- 0
  setup <- setup_quiet(cfg)
  expect_true(is.infinite(setup$inputs$parameters$log_cpue_tau[1]))
})

test_that("C18: an estimated row with transform NA keeps its option problem", {
  # Estimated from its lower bound 0 on a log scale: the scale check would
  # meet transform NA after the option problem is recorded.
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "index_extra_sd")[1]
  cfg$parameters$estimate[i] <- TRUE
  cfg$parameters$init[i] <- 0
  cfg$parameters$transform[i] <- NA_character_
  e <- expect_setup_error(cfg, "setup_option", "`parameters`$transform is 'NA'")
  expect_false(grepl("could not run", conditionMessage(e)))
})

test_that("C19: missing var_adjust or add_to_comp on a composition row", {
  cfg <- opaka()
  j <- which(cfg$likelihood$component == "length_composition")[1]
  cfg$likelihood$var_adjust[j] <- NA_real_
  expect_setup_error(cfg, "setup_likelihood", "var_adjust is missing")
  cfg <- opaka()
  cfg$likelihood$add_to_comp[j] <- NA_real_
  expect_setup_error(cfg, "setup_likelihood", "add_to_comp is missing")
})

test_that("C21: phases rows with no phase, a phase below 1 or no free flag", {
  cfg <- opaka()
  ph <- data.frame(phase = 1:2, quantity = "stock_recruit", parameter = "B0",
                   version = "stock", target = NA_character_, group = "all",
                   index = 1L, free = c(FALSE, TRUE))
  cfg$phases <- ph
  cfg$phases$phase[1] <- NA_integer_
  expect_setup_error(cfg, "setup_phases", "`phases` row 1 has no phase")
  cfg$phases <- ph
  cfg$phases$phase[1] <- 0L
  expect_setup_error(cfg, "setup_phases", "phases are numbered from 1")
  cfg$phases <- ph
  cfg$phases$free[2] <- NA
  expect_setup_error(cfg, "setup_phases", "no `free` flag")
})

test_that("an unclassed error after collected problems keeps the problems", {
  # Safety net: a later check failing with an ordinary R error does not hide
  # the problems already found in its phase.
  cfg <- opaka()
  cfg$parameters$version[cfg$parameters$parameter == "B0"] <- "nowhere"
  state <- new.env(parent = emptyenv())
  state$messages <- .opal_setup_messages_empty()
  state$cfg <- cfg
  e <- tryCatch(.opal_setup_phase(state, "references", list(
    .opal_setup_check_parameter_references, function(cfg, issue) stop("boom"))),
    opal_setup_errors = function(e) e)
  expect_s3_class(e, "opal_setup_reference")
  expect_match(conditionMessage(e), "could not run")
})

# Copilot's re-review of PR 313 (R1-R16) ------------------------------------------------

test_that("R1: catch, index and composition fractions are validated before their stage", {
  for (process in c("catch", "index", "composition")) {
    for (bad in c(NA, -0.2, 1.5, 1)) {
      cfg <- opaka()
      i <- which(cfg$timing$process == process)[1]
      cfg$timing$fraction[i] <- bad
      expect_setup_error(cfg, "setup_fraction", "fraction")
    }
  }
  # An interval end must be finite, above the start and at most 1.
  for (end in c(Inf, 0, -0.5, 1.5)) {
    cfg <- opaka()
    i <- which(cfg$timing$process == "catch")[1]
    cfg$timing$fraction_end[i] <- end
    expect_setup_error(cfg, "setup_fraction", "interval")
  }
  # A valid interval does not fit a method that takes the catch at one instant.
  cfg <- opaka()
  i <- which(cfg$timing$process == "catch")[1]
  cfg$timing$fraction_end[i] <- 0.5
  expect_setup_error(cfg, "setup_catch_interval", "takes the catch at one instant")
})

test_that("R2: observed indices and composition fleets need a likelihood row", {
  cfg <- opaka()
  cfg$likelihood <- cfg$likelihood[cfg$likelihood$component != "index", ]
  e <- expect_setup_error(cfg, "setup_likelihood", "Likelihood for index of 'index_1'")
  expect_match(conditionMessage(e), "index_2", fixed = TRUE)
  cfg <- opaka()
  cfg$likelihood <- cfg$likelihood[!(cfg$likelihood$component == "length_composition" &
                                       cfg$likelihood$target == "fleet_1"), ]
  expect_setup_error(cfg, "setup_likelihood", "length_composition of 'fleet_1'")
  # use = FALSE leaves the observations out on purpose.
  cfg <- opaka()
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  expect_s3_class(setup_quiet(cfg), "opal_setup")
})

test_that("R3: the recruitment deviation series is required", {
  cfg <- opaka()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "recruitment_deviation", ]
  expect_setup_error(cfg, "setup_parameter_value", "'recruitment_deviation' has no rows")
})

test_that("R4: a single value has one row, element 1", {
  for (p in c("B0", "growth_L1", "length_weight_a")) {
    cfg <- opaka()
    i <- which(cfg$parameters$parameter == p)
    cfg$parameters$index[i] <- 2L
    expect_setup_error(cfg, "setup_parameter_value", sprintf("Parameter '%s'", p))
    cfg <- opaka()
    cfg$parameters <- rbind(cfg$parameters, transform(cfg$parameters[i, ], index = 2L))
    expect_setup_error(cfg, "setup_parameter_value", "outside 1-1")
  }
})

test_that("R5: a timing row without a step, or a step for a dropped observation", {
  cfg <- opaka()
  i <- which(cfg$timing$process == "index" & cfg$timing$target == "index_1")[3]
  cfg$timing$step[i] <- NA_integer_
  expect_setup_error(cfg, "setup_timing_missing", "has no step")
  # An observation outside the calendar keeps no step.
  cfg <- opaka()
  cfg$data$indices$year[cfg$data$indices$index == "index_1"][1] <- 1900L
  i <- which(cfg$timing$process == "index" & cfg$timing$target == "index_1" &
               cfg$timing$year == cfg$data$indices$year[cfg$data$indices$index == "index_1"][2])
  cfg$timing$year[i] <- 1900L
  cfg$timing$step[i] <- 3L
  expect_setup_error(cfg, "setup_calendar", "outside the calendar")
})

test_that("R6: a fecundity version is required", {
  cfg <- opaka()
  cfg$versions <- cfg$versions[cfg$versions$quantity != "fecundity", ]
  cfg$version_map <- cfg$version_map[cfg$version_map$quantity != "fecundity", ]
  cfg$parameters <- cfg$parameters[cfg$parameters$quantity != "fecundity", ]
  expect_setup_error(cfg, "setup_no_version", "fecundity")
})

test_that("R7: natural mortality at the terminal age is positive", {
  cfg <- opaka()
  n_age <- .opal_setting(cfg, "n_age")
  i <- which(cfg$parameters$parameter == "natural_mortality" & cfg$parameters$index == n_age)
  cfg$parameters$init[i] <- 0
  cfg$parameters$estimate[i] <- FALSE
  expect_setup_error(cfg, "setup_parameter_value", "terminal age")
})

test_that("R8: growth reference ages differ and Richards' exponent is nonzero", {
  cfg <- opaka()
  a1 <- cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_1"]
  cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_2"] <- a1
  expect_setup_error(cfg, "setup_parameter_value", "same reference age")
  cfg <- opaka()
  cfg$versions$form[cfg$versions$quantity == "growth"] <- "richards"
  cfg$parameters <- rbind(cfg$parameters, data.frame(
    quantity = "growth", parameter = "growth_richards_b", version = "base", target = NA_character_,
    group = "all", index = 1L, init = 0, lower = -Inf, upper = Inf, transform = "none",
    estimate = FALSE, random = FALSE, share = NA_character_, phase = NA_integer_,
    prior = "none", prior_par1 = NA_real_, prior_par2 = NA_real_, prior_lambda = 1,
    origin = "user"))
  expect_setup_error(cfg, "setup_parameter_value", "growth_richards_b = 0")
})

test_that("R9: one share label across age and length selectivity is a conflict", {
  cfg <- opaka()
  fleet <- cfg$data$fleets$fleet[1]
  cfg$versions$form[cfg$versions$quantity == "selectivity_age" & cfg$versions$version == fleet] <-
    "logistic"
  sel <- cfg$parameters[cfg$parameters$quantity == "selectivity_length" &
                          cfg$parameters$version == fleet, ]
  sel$quantity <- "selectivity_age"
  sel$estimate <- TRUE
  cfg$parameters$share[cfg$parameters$quantity == "selectivity_length" &
                         cfg$parameters$version == fleet & cfg$parameters$index == 1L] <- "tie"
  sel$share <- ifelse(sel$index == 1L, "tie", NA_character_)
  cfg$parameters <- rbind(cfg$parameters, sel)
  expect_setup_error(cfg, "setup_share_conflict", "'tie' is used by")
})

test_that("R10: weight samples keep the overlap check with the weight grid", {
  cfg <- setup_legacy_config("opal_baseline")
  expect_true(any(cfg$data$compositions$type == "weight"))
  expect_false(is.null(.opal_setup_length_weight(cfg)))
  i <- which(cfg$data$compositions$type == "weight")
  cfg$data$compositions$bin_lower[i] <- 1e9 + seq_along(i)
  cfg$data$compositions$bin_upper[i] <- 1e9 + seq_along(i) + 0.5
  expect_setup_error(cfg, "setup_bins", "no overlap")
})

test_that("R11: a phases table with an empty phase is setup_phases", {
  cfg <- opaka()
  est <- cfg$parameters[cfg$parameters$estimate, ]
  ph <- data.frame(
    phase = rep(1:2, each = nrow(est)), quantity = rep(est$quantity, 2),
    parameter = rep(est$parameter, 2), version = rep(est$version, 2),
    target = rep(est$target, 2), group = rep(est$group, 2), index = rep(est$index, 2),
    free = rep(c(FALSE, TRUE), each = nrow(est)))
  cfg$phases <- ph
  expect_setup_error(cfg, "setup_phases", "Phase 1: no parameter is free")
})

test_that("R12: a weight version satisfies the length-weight requirement", {
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  bio <- biology(natural_mortality = 0.8, growth = c(Linf = 170, k = 0.3, t0 = -0.5),
                 growth_cv = 0.1, maturity = c(length_50 = 100, length_95 = 130),
                 length_weight = NULL, weight = rep(50, 41), steepness = 0.8, n_age = 41)
  cfg <- suppressMessages(suppressWarnings(
    opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio)))
  expect_s3_class(setup_quiet(cfg), "opal_setup")
})

test_that("R13: initial_f = 0 (unfished equilibrium) is allowed", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "initial_f")
  expect_true(length(i) > 0L)
  cfg$parameters$estimate[i] <- FALSE
  cfg$parameters$init[i] <- 0
  setup <- setup_quiet(cfg)
  expect_true(all(is.infinite(setup$inputs$parameters$log_init_F_f)))
  # An estimated row still needs a finite start.
  cfg$parameters$estimate[i[1]] <- TRUE
  expect_setup_error(cfg, "setup_parameter_value", "initial_f")
  # The bundled models import and set up.
  for (model in c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft")) {
    expect_s3_class(setup_quiet(setup_legacy_config(model)), "opal_setup")
  }
})

test_that("R14: composition rows not used still need var_adjust and add_to_comp", {
  cfg <- opaka()
  j <- which(cfg$likelihood$component == "length_composition")[1]
  cfg$likelihood$use[j] <- FALSE
  cfg$likelihood$var_adjust[j] <- NA_real_
  expect_setup_error(cfg, "setup_likelihood", "var_adjust is missing")
  cfg <- opaka()
  cfg$likelihood$use[j] <- FALSE
  cfg$likelihood$add_to_comp[j] <- NA_real_
  expect_setup_error(cfg, "setup_likelihood", "add_to_comp is missing")
})

test_that("R15: missing tails is setup_option", {
  cfg <- opaka()
  j <- which(cfg$likelihood$component == "length_composition")[1]
  cfg$likelihood$tails[j] <- NA_character_
  expect_setup_error(cfg, "setup_option", "`likelihood`$tails")
})

test_that("the index observation terms are required for every index (fuzz F206)", {
  for (p in c("index_extra_sd", "index_hyperstability")) {
    cfg <- opaka()
    cfg$parameters <- cfg$parameters[cfg$parameters$parameter != p, ]
    expect_setup_error(cfg, "setup_parameter_value", sprintf("Parameter '%s' has no rows", p))
  }
})

# Selectivity in natural units (#337; CONFIG-SPEC 5.12a) ------------------------------------

# Set the natural value (or another column) of a slot of a selectivity version.
sel_set <- function(cfg, version, slot, ..., form = NULL) {
  v <- cfg$versions
  form <- form %||% v$form[v$quantity == "selectivity_length" & v$version == version]
  index <- match(slot, .opal_form_slots("selectivity_length", form)$slot)
  i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version == version &
               cfg$parameters$index == index)
  values <- list(...)
  for (column in names(values)) cfg$parameters[[column]][i] <- values[[column]]
  cfg
}

test_that("setup_selectivity_value: a natural value without a slot", {
  cfg <- opaka()
  # fleet_3 is the double normal.
  negative <- sel_set(cfg, "fleet_3", "ascending_width", init = -1)
  expect_setup_error(negative, "setup_selectivity_value",
                     "Selectivity 'ascending_width' of 'fleet_3' is -1 cm; it must be > 0")
  one <- sel_set(cfg, "fleet_3", "plateau_fraction", init = 1)
  expect_setup_error(one, "setup_selectivity_value", "use 1e-4 or 0.999, or the logistic form")
  zero <- sel_set(cfg, "fleet_1", "l95_minus_l50", init = 0)
  expect_setup_error(zero, "setup_selectivity_value", "must be > 0")
  # The grid-edge singularity of the double normal: peak at the smallest bin.
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  edge <- sel_set(cfg, "fleet_3", "peak", init = grid$xmin)
  expect_setup_error(edge, "setup_selectivity_value", "move the peak off the grid edge")
  # Slots have their own transforms: a log row written with the engine's.
  wrong <- sel_set(cfg, "fleet_1", "l95_minus_l50", transform = "none")
  expect_setup_error(wrong, "setup_transform")
})

test_that("setup_selectivity_plateau, _outside_grid and _implausible_width are messages", {
  cfg <- opaka()
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  limit <- 0.99 * grid$xmax - grid$bw
  peak <- sel_set(cfg, "fleet_3", "peak", init = limit + 1)
  expect_setup_message(peak, "setup_selectivity_plateau", "plateau_fraction has no plateau meaning")
  above <- sel_set(cfg, "fleet_1", "l50", init = grid$xmax + 10)
  expect_setup_message(above, "setup_selectivity_outside_grid",
                       "the curve is monotone over the grid")
  below <- sel_set(cfg, "fleet_3", "peak", init = grid$xmin - 10)
  expect_setup_message(below, "setup_selectivity_outside_grid",
                       "the curve has one limb over the grid")
  # An estimated width the grid cannot inform; a fixed one is intentional.
  wide <- sel_set(cfg, "fleet_1", "l95_minus_l50", init = 2 * grid$span, estimate = TRUE)
  expect_setup_message(wide, "setup_selectivity_implausible_width",
                       "lies above the largest grid value")
  fixed <- sel_set(cfg, "fleet_1", "l95_minus_l50", init = 2 * grid$span, estimate = FALSE)
  out <- suppressWarnings(suppressMessages(opal_setup(fixed)))
  expect_false("setup_selectivity_implausible_width" %in% out$messages$id)
  dn <- sel_set(cfg, "fleet_3", "ascending_width", init = 2 * grid$span, estimate = TRUE)
  expect_setup_message(dn, "setup_selectivity_implausible_width",
                       "the width exceeds the grid span")
})

test_that("setup_selectivity_no_grid and setup_selectivity_grid", {
  cfg <- opaka()
  # No grid: fewer than two model length bins, or age selectivity without
  # age classes (the grid is read by the check; a configuration with one
  # length bin fails the row-count checks first).
  testthat::with_mocked_bindings(
    {
      e0 <- expect_setup_error(cfg, "setup_selectivity_no_grid",
                               "Selectivity versions 'fleet_1', 'fleet_2' and 'fleet_3' need at least two model length bins to convert natural units")
      # One problem for the quantity, not one per version.
      expect_identical(sum(e0$problems$id == "setup_selectivity_no_grid"), 1L)
    },
    .opal_sel_grids = function(cfg) list(selectivity_length = NULL, selectivity_age = NULL))
  # One model length bin: the row-count check reports it once, for all versions.
  one <- cfg
  one$settings$value[[which(one$settings$setting == "length_bin_count")]] <- 1L
  one$parameters <- one$parameters[one$parameters$parameter != "selectivity", ]
  e1 <- setup_error(one)
  expect_true("setup_selectivity_no_grid" %in% e1$problems$id)
  expect_match(paste(e1$problems$text, collapse = "\n"),
               "Selectivity versions 'fleet_1', 'fleet_2' and 'fleet_3' need at least two model length bins",
               fixed = TRUE)
  # A double normal on an unequal grid cannot arise on this engine's
  # configurations; the check itself is exercised with a grid it reports.
  testthat::with_mocked_bindings(
    expect_setup_error(cfg, "setup_selectivity_grid", "needs equally spaced length bins"),
    .opal_sel_grids = function(cfg) {
      g <- .opal_sel_grid_of(c(10, 14, 19, 25, 32, 40), "cm")
      list(selectivity_length = g, selectivity_age = NULL)
    })
})

test_that("setup converts selectivity rows and the engine bounds are recognised", {
  cfg <- opaka()
  out <- setup_quiet(cfg)
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  # Default bounds are 0.2.0's: no bounds written.
  expect_null(out$inputs$bounds)
  # A bound at the natural conversion of the engine bound is the engine bound (B4).
  edited <- cfg
  i <- which(edited$parameters$parameter == "selectivity" & edited$parameters$version == "fleet_3" &
               edited$parameters$index == 2L)
  edited$parameters$upper[i] <- plogis(7)
  edited$parameters$init[i] <- plogis(7)
  out2 <- setup_quiet(edited)
  expect_identical(out2$inputs$parameters$par_sel[3, 2], 7)
  # Infinite bounds stay infinite.
  inf <- sel_set(cfg, "fleet_1", "l95_minus_l50", lower = 0, upper = Inf)
  b <- setup_quiet(inf)$inputs$bounds
  expect_true(any(is.infinite(b$lower)) && any(is.infinite(b$upper)))
  # A prior family other than the slot's is a setup_prior problem.
  bad <- sel_set(cfg, "fleet_3", "peak", prior = "student", prior_par1 = 50, prior_par2 = 10)
  expect_setup_error(bad, "setup_prior", "reserved for selectivity")
})

# opakapaka in the default tier; io_yft and opal_baseline (about a minute more) are extended.
natural_objective_identity <- function(models) {
  for (model in models) {
    cfg <- setup_legacy_config(model)
    src <- setup_legacy_sources()[[model]]
    recomputed <- cfg
    recomputed$legacy <- NULL
    obj_record <- suppressWarnings(opal_rtmb(opal_obj(setup_quiet(cfg))))
    s_natural <- setup_quiet(recomputed)
    obj_natural <- suppressWarnings(opal_rtmb(opal_obj(s_natural)))
    # Each at its own start: recomputing from the tables lists the parameters in
    # the adapter's order, so the vectors differ in layout, not in value.
    expect_equal(obj_natural$fn(obj_natural$par), obj_record$fn(obj_record$par),
                 tolerance = 1e-13)
    expect_equal(s_natural$inputs$parameters$par_sel, src$parameters$par_sel, tolerance = 1e-13)
  }
}

test_that("a configuration in natural units has the objective of the engine configuration", {
  skip_on_cran()
  natural_objective_identity("opakapaka")
})

test_that("natural-unit objective identity on io_yft and opal_baseline (extended)", {
  skip_on_cran()
  skip_unless_extended()
  natural_objective_identity(c("io_yft", "opal_baseline"))
})

# Review fixes of #337 step (b) ------------------------------------------------------------

test_that("selectivity rows sharing a label must be of the same slot kind (S1)", {
  cfg <- opaka()
  # A width and a double normal width: different kinds.
  mixed <- sel_set(cfg, "fleet_1", "l95_minus_l50", share = "w", lower = 1, upper = 100,
                   estimate = TRUE)
  mixed <- sel_set(mixed, "fleet_3", "ascending_width", share = "w", lower = 1, upper = 100,
                   estimate = TRUE)
  e <- expect_setup_error(mixed, "setup_share_conflict", "different slot kinds")
  expect_match(conditionMessage(e), "fleet_1:l95_minus_l50", fixed = TRUE)
  # The same kind on the same grid keeps working: two locations.
  same <- sel_set(cfg, "fleet_1", "l50", share = "loc", estimate = TRUE, lower = 0, upper = 300)
  same <- sel_set(same, "fleet_2", "l50", share = "loc", estimate = TRUE, lower = 0, upper = 300)
  out <- setup_quiet(same)
  expect_s3_class(out, "opal_setup")
})

test_that("a logit-row bound outside [0, 1] is an error (S5)", {
  cfg <- opaka()
  bad <- sel_set(cfg, "fleet_3", "plateau_fraction", lower = -0.2, upper = 1.5)
  expect_setup_error(bad, "setup_parameter_value", "outside [0, 1]")
  ok <- sel_set(cfg, "fleet_3", "plateau_fraction", lower = 0, upper = 1)
  expect_s3_class(setup_quiet(ok), "opal_setup")
})

test_that("a format-1 configuration is rejected with the rebuild message (S7)", {
  cfg <- opaka()
  cfg$settings$value[[which(cfg$settings$setting == "config_format")]] <- 1L
  expect_setup_error(cfg, "setup_config_format", "rebuild it with opal_config()")
})

test_that("the engine prior spread follows the slope of each slot's conversion (S7)", {
  cfg <- opaka()
  cfg$legacy <- NULL
  pr <- setup_quiet(cfg)$inputs$data$priors$par_sel
  p <- cfg$parameters[cfg$parameters$parameter == "selectivity", ]
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  s2 <- matrix(rep_len(pr$par2, 18), 3)
  # fleet_1 (logistic): a location divides by s, a width keeps its SD; fleet_3 (double
  # normal): a width doubles.
  nat <- function(v, i) p$prior_par2[p$version == v & p$index == i]
  expect_equal(s2[1, 1], nat("fleet_1", 1) / grid$s)
  expect_equal(s2[1, 2], nat("fleet_1", 2))
  expect_equal(s2[3, 3], 2 * nat("fleet_3", 3))
  expect_equal(s2[3, 2], nat("fleet_3", 2))
})

test_that("age selectivity converts on the grid in years (S7)", {
  skip_on_cran()
  bio <- biology(natural_mortality = 0.6, growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
                 growth_cv = 0.1, maturity = c(length_50 = 75, length_95 = 100),
                 length_weight = c(a = 2.459e-05, b = 2.9667), steepness = 0.8)
  cfg <- suppressMessages(opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio))
  cfg <- suppressMessages(form(cfg, "selectivity_age", "fishing_ll_1", "logistic"))
  cfg <- parameter_values(cfg, "selectivity", quantity = "selectivity_age",
                          version = "fishing_ll_1", slot = "l50", init = 3)
  out <- suppressMessages(suppressWarnings(opal_setup(cfg)))
  years <- out$inputs$data$age_a * 0.25
  f <- match("fishing_ll_1", cfg$data$fleets$fleet)
  expect_equal(out$inputs$parameters$par_sel[f, 1], (3 - mean(years)) / stats::sd(years),
               tolerance = 1e-12)
})

# Round-2 review fixes ------------------------------------------------------------------------

test_that("the default priors on a fresh double normal are 0.2.0's normal(., 2) on every engine slot", {
  cfg <- setup_small_config(opal_data(
    catch = data.frame(fleet = "ll", year = 2001:2010, value = 100, units = "t"),
    compositions = data.frame(fleet = "ll", type = "length", year = 2002,
                              bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
                              count = c(5, 12, 4))))
  cfg <- suppressMessages(form(cfg, "selectivity_length", "ll", "double_normal"))
  p <- cfg$parameters[cfg$parameters$parameter == "selectivity", ]
  ctx <- .opal_sel_context(cfg, p)
  engine <- .opal_sel_priors_to_engine(p, ctx)
  expect_equal(engine$par2, rep(2, 6))
  expect_identical(p$prior_par2[3:4], c(1, 1))   # the double normal's widths: SD 1 of the log
})

test_that("a double normal whose plateau ends at the top of the grid is a value error", {
  cfg <- opaka()
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  # peak above the plateau limit, plateau_fraction chosen so that peak2 is the top midpoint.
  peak <- grid$xmax - 0.5 * grid$bw
  room <- 0.99 * grid$xmax - peak - grid$bw
  pf <- (grid$xmax - peak - grid$bw) / room
  edge <- sel_set(cfg, "fleet_3", "peak", init = peak)
  edge <- sel_set(edge, "fleet_3", "plateau_fraction", init = pf)
  expect_setup_error(edge, "setup_selectivity_value", "Selectivity 'peak2' of 'fleet_3'")
})

test_that("the Richards descending offset past the span says the curve is still rising", {
  cfg <- opaka()
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  cfg <- suppressMessages(form(cfg, "selectivity_length", "fleet_1", "double_richards"))
  cfg$parameters$origin[1] <- "user"
  long <- sel_set(cfg, "fleet_1", "descending_offset", init = 2 * grid$span, estimate = TRUE)
  expect_setup_message(long, "setup_selectivity_implausible_width", "still rising")
})

test_that("setup_transform on a selectivity row names the slot and the version (N1)", {
  cfg <- opaka()
  wrong <- sel_set(cfg, "fleet_1", "l95_minus_l50", transform = "none")
  expect_setup_error(wrong, "setup_transform", "(slot 'l95_minus_l50' of version 'fleet_1')")
})

# Gemini review fixes of #337 step (b)

test_that("finite natural values that are not finite on the engine slot scale are errors (B3)", {
  cfg <- opaka()
  subnormal <- sel_set(cfg, "fleet_1", "l95_minus_l50", init = 5e-324, lower = 0, estimate = FALSE)
  expect_setup_error(subnormal, "setup_parameter_value", "not finite on the engine's slot scale")
  prior_tiny <- sel_set(cfg, "fleet_1", "l95_minus_l50", prior = "lognormal",
                        prior_par1 = 5e-324, prior_par2 = 1)
  expect_setup_error(prior_tiny, "setup_prior", "not finite on the engine's slot scale")
  prior_huge <- sel_set(cfg, "fleet_3", "ascending_width", prior = "lognormal",
                        prior_par1 = 20, prior_par2 = 1e308)
  expect_setup_error(prior_huge, "setup_prior", "not finite on the engine's slot scale")
})

test_that("partition-group offset rows are not checked as natural values (DQ1)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "fleet_3")
  cfg$parameters$group[i] <- "female"
  cfg$parameters$init[i[3]] <- -5   # a negative width, as an offset would be
  problems <- character()
  .opal_setup_check_selectivity(cfg, function(id, text) problems <<- c(problems, id))
  expect_length(problems, 0L)
  expect_false("fleet_3" %in% summary(cfg)$selectivity$version)
})

test_that("slot with a form that has no named slots says so (N2)", {
  cfg <- opaka()
  cfg$versions$form[cfg$versions$quantity == "selectivity_length" &
                      cfg$versions$version == "fleet_1"] <- "cubic_spline"
  expect_error(parameter_values(cfg, "selectivity", version = "fleet_1", slot = "l50", init = 1),
               class = "opal_verb_value", regexp = "no named slots")
})

test_that("NA bounds on selectivity rows are reported alone and the later checks still run (FG2)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "fleet_1")
  cfg$parameters$lower[i[1]] <- NA_real_
  cfg$parameters$upper[i[2]] <- NA_real_
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_errors")
  expect_true(all(e$problems$id == "setup_parameter_value"))
  expect_false(any(grepl("later check", e$problems$text, fixed = TRUE)))
  expect_gte(nrow(e$problems), 2L)
})

# Every problem of a phase, and nothing that follows from another (#316) -------------------

# The problems of the condition opal_setup() stops with.
setup_problems <- function(cfg) setup_error(cfg)$problems

set_setting <- function(cfg, name, value) {
  cfg$settings$value[[which(cfg$settings$setting == name)]] <- value
  cfg
}

test_that("the format phase reports every bad setting and table", {
  cfg <- set_setting(set_setting(opaka(), "dt", 0.7), "catch_method", "none")
  e <- setup_error(cfg)
  expect_identical(e$phase, "format")
  expect_identical(sub("' .*", "", e$problems$text), c("Setting 'catch_method", "Setting 'dt"))
  cfg <- opaka()
  cfg$versions$basis <- NULL
  cfg$outputs$target <- NULL
  p <- setup_problems(cfg)
  expect_identical(p$id, rep("config_structure", 2L))
  expect_identical(substr(p$text, 1, 10), c("`versions`", "`outputs` "))
  # opal_config() still stops at the first, with the same text.
  expect_error(opal_config(cfg), p$text[1], fixed = TRUE, class = "opal_config_structure")
  # The calendar is not compared on settings that are wrong.
  cfg <- set_setting(set_setting(opaka(), "year_start_month", 13L), "last_year", 1900L)
  expect_identical(sub("' .*", "", setup_problems(cfg)$text),
                   c("Setting 'year_start_month", "Setting 'first_year"))
})

test_that("one mistake in a setting is one problem", {
  one <- function(cfg, text) {
    p <- setup_problems(cfg)
    expect_identical(nrow(p), 1L)
    expect_match(p$text, text, fixed = TRUE)
  }
  for (name in c("dt", "f_cap")) {
    cfg <- opaka()
    cfg$settings$target[cfg$settings$setting == name] <- "fleet_1"
    one(cfg, if (name == "dt") "is a global setting" else "takes no target")
  }
  cfg <- opaka()
  cfg$settings$setting[cfg$settings$setting == "dt"] <- "dtt"
  one(cfg, "Setting 'dtt' is not a setting")
  one(set_setting(opaka(), "length_bin_width", -1), "Setting 'length_bin_width' must be > 0")
})

test_that("one wrong value in a row is one problem", {
  cfg <- opaka()
  i <- which(cfg$likelihood$component == "length_composition")[1]
  for (column in c("tails", "add_to_comp", "distribution")) {
    x <- cfg
    x$likelihood[[column]][i] <- NA
    expect_identical(nrow(setup_problems(x)), 1L)
  }
  # Two accepted values that differ are still reported.
  cfg$likelihood$tails[i] <- "truncate"
  expect_match(setup_problems(cfg)$text, "tails take one value", fixed = TRUE)
  cfg <- opaka()
  cfg$parameters$index[which(cfg$parameters$parameter == "recruitment_deviation")[1]] <- NA
  p <- setup_problems(cfg)
  expect_identical(nrow(p), 1L)
  expect_match(p$text, "has no index (NA)", fixed = TRUE)
})

test_that("the structure phase reports every problem", {
  cfg <- opaka()
  cfg$spawning$output <- "none"
  cfg$versions$deviation[1:2] <- c("first", "second")
  cfg$version_map$step[1] <- 9999L
  cfg$outputs$adreport[1] <- NA
  e <- setup_error(cfg)
  expect_identical(e$phase, "structure")
  expect_identical(e$problems$id, c("setup_option", "setup_option", "setup_option",
                                    "setup_reference", "setup_option"))
  expect_s3_class(e, "opal_setup_reference")
})

test_that("a name that does not exist is not also reported as missing", {
  # A renamed pool: the three rows that name it, and nothing about what it lacks.
  cfg <- opaka()
  cfg$spawning$pool <- "other"
  p <- setup_problems(cfg)
  expect_identical(sub(" row .*", "", p$text), c("`recruitment`", "`timing`", "`version_map`"))
  expect_true(all(grepl("refers to pool 'stock', which does not exist", p$text)))
  one <- function(cfg, class) {
    p <- setup_problems(cfg)
    expect_identical(p$id, class)
  }
  cfg <- opaka()
  cfg$recruitment$pool <- "other"
  one(cfg, "setup_reference")
  # One cell, one problem: a version without a name, a version of an unknown
  # quantity, an unknown quantity in the map, an unknown target in the map.
  cfg <- opaka()
  cfg$versions$version[1] <- NA
  one(cfg, "setup_reference")
  cfg <- opaka()
  cfg$versions$quantity[1] <- "other"
  one(cfg, "setup_option")
  cfg <- opaka()
  cfg$version_map$quantity[1] <- "other"
  one(cfg, "setup_option")
  cfg <- opaka()
  cfg$version_map$target[1] <- "other"
  one(cfg, "setup_reference")
  # Duplicated rows are not also shares that sum to 2.
  cfg <- opaka()
  cfg$recruitment <- cfg$recruitment[c(1, 1), ]
  one(cfg, "setup_duplicate")
  cfg <- opaka()
  cfg$spawning <- cfg$spawning[c(1, 1), ]
  one(cfg, "setup_duplicate")
  cfg <- opaka()
  i <- which(cfg$timing$process == "index")[1]
  cfg$timing$fraction[i] <- 1.5
  cfg$timing$fraction_end[i] <- 1.2
  one(cfg, "setup_fraction")
})

test_that("setup_duplicate: every duplicated key of each table", {
  cfg <- opaka()
  extra <- which(cfg$parameters$parameter %in% c("B0", "index_extra_sd"))[1:2]
  cfg$parameters <- rbind(cfg$parameters, cfg$parameters[extra, ])
  cfg$likelihood <- rbind(cfg$likelihood, cfg$likelihood[1:2, ])
  p <- setup_problems(cfg)
  expect_identical(p$id, rep("setup_duplicate", 4L))
  expect_match(p$text, "has 2 rows with the same", fixed = TRUE)
  # Keys that a row's name does not tell apart are one problem; many are counted.
  cfg <- opaka()
  cfg$parameters <- rbind(cfg$parameters,
                          cfg$parameters[cfg$parameters$parameter == "initial_deviation", ])
  p <- setup_problems(cfg)
  expect_identical(p$id, "setup_duplicate")
  expect_match(p$text, "`parameters` has 88 rows with the same", fixed = TRUE)
  cfg <- opaka()
  cfg$versions <- rbind(cfg$versions, cfg$versions[1:8, ])
  p <- setup_problems(cfg)
  expect_identical(nrow(p), 6L)
  expect_identical(p$text[6],
                   "`versions` has 6 more rows with the same quantity and version.")
})

test_that("setup_bins: every fleet's failing samples, with how many", {
  cfg <- opaka()
  cfg <- set_setting(cfg, "length_bin_start", 30)
  p <- setup_problems(cfg)
  expect_identical(p$id, rep("setup_bins", 2L))
  expect_match(p$text[1], "^Length bins of 'fleet_1' in .* outside the grid")
  expect_match(p$text[2], "^Length bins of 'fleet_3' in .* outside the grid")
  comps <- cfg$data$compositions
  n <- vapply(c("fleet_1", "fleet_3"), function(f) {
    nrow(unique(comps[comps$fleet == f, c("year", "month", "season")]))
  }, integer(1))
  expect_match(p$text[1], sprintf("%d more length samples of 'fleet_1' have the same kind",
                                  n[["fleet_1"]] - 1L), fixed = TRUE)
  # One sample alone keeps its text.
  cfg <- opaka()
  comps <- cfg$data$compositions
  comps$bin_upper[which.max(comps$bin_upper)] <- max(comps$bin_upper) + 500
  cfg$data$compositions <- comps
  cfg$data <- suppressMessages(opal_data(cfg$data))
  p <- setup_problems(cfg)
  expect_identical(nrow(p), 1L)
  expect_match(p$text, "outside the grid, [0-9.]+-[0-9.]+ cm\\)\\.$")
})

test_that("one mistake in a structure table stops nothing else from being named twice", {
  one <- function(cfg, id, text) {
    p <- setup_problems(cfg)
    expect_identical(p$id, id)
    expect_identical(p$text, text)
  }
  # A duplicated partitions row: versions are not looked up over it.
  cfg <- opaka()
  cfg$partitions <- cfg$partitions[c(1, 1), ]
  one(cfg, "setup_duplicate",
      "`partitions` has 2 rows with the same partition (first: (all, NA, NA, NA)).")
  # One quantity or process of NA (`==` made rows of NA from it).
  cfg <- opaka()
  cfg$versions$quantity[1] <- NA
  expect_identical(setup_problems(cfg)$id, "setup_option")
  text <- paste("`timing`$process is 'NA'; use \"catch\", \"index\", \"composition\",",
                "\"spawning\" or \"movement\".")
  cfg <- opaka()
  cfg$timing$process[1] <- NA
  one(cfg, "setup_option", text)
  cfg <- opaka()
  cfg$timing <- rbind(cfg$timing, cfg$timing[1, ])
  cfg$timing$process[nrow(cfg$timing)] <- NA
  one(cfg, "setup_option", text)
  # An unnamed group and its rows: no share sum of the group "".
  cfg <- opaka()
  cfg$partition_groups$group <- ""
  cfg$spawning$group <- ""
  cfg$spawning$share <- 0.5
  expect_identical(setup_problems(cfg)$id, "setup_reference")
})

test_that("duplicated keys are counted whatever the rows and the key hold", {
  duplicates <- function(cfg) {
    p <- setup_problems(cfg)
    p$text[p$id == "setup_duplicate"]
  }
  # One key, three rows named differently.
  cfg <- opaka()
  n <- nrow(cfg$versions)
  cfg$versions <- cfg$versions[c(seq_len(n), 1, 1), ]
  cfg$versions$form[n + 1:2] <- c("double_normal", "none")
  text <- duplicates(cfg)
  expect_length(text, 1L)
  expect_match(text, "`versions` has 3 rows", fixed = TRUE)
  cfg <- opaka()
  cfg$partitions <- cfg$partitions[c(1, 1, 1), ]
  cfg$partitions$sex <- c("female", "male", NA)
  text <- duplicates(cfg)
  expect_length(text, 1L)
  expect_match(text, "`partitions` has 3 rows", fixed = TRUE)
  # Keys that are not names of a table().
  for (key in c("NaN", "")) {
    cfg <- opaka()
    n <- nrow(cfg$likelihood)
    cfg$likelihood <- cfg$likelihood[c(seq_len(n), 1), ]
    cfg$likelihood$component[c(1, n + 1)] <- key
    expect_match(duplicates(cfg), "`likelihood` has 2 rows", fixed = TRUE)
  }
  # Two keys at once, each counted by itself.
  cfg <- opaka()
  n <- nrow(cfg$versions)
  cfg$versions <- cfg$versions[c(seq_len(n), 1, 2, 2), ]
  text <- duplicates(cfg)
  expect_length(text, 2L)
  expect_match(text[1], "has 2 rows", fixed = TRUE)
  expect_match(text[2], "has 3 rows", fixed = TRUE)
})

test_that("a missing origin or a name the engine cannot sort is no R error", {
  cfg <- opaka()
  cfg$parameters$origin <- NA_character_
  other <- cfg
  other$parameters$origin <- "user"
  expect_identical(setup_quiet(cfg)$inputs, setup_quiet(other)$inputs)
  # Bytes that are no text in a UTF-8 session.
  skip_if_not(l10n_info()$`UTF-8`)
  bad <- "a\n\xff"
  cfg <- opaka()
  cfg$partition_groups$group[1] <- bad
  p <- setup_problems(cfg)
  expect_identical(p$id, "setup_partition_group")
  expect_match(p$text, "`partition_groups`$group 'a\n<ff>' is not valid text", fixed = TRUE)
  cfg <- opaka()
  cfg$partitions$partition <- bad
  cfg$partition_groups$partition <- bad
  expect_true(all(setup_problems(cfg)$id == "setup_partition_group"))
})

test_that("names with accents work without an encoding mark, as read.csv() gives them (#316)", {
  skip_if_not(l10n_info()$`UTF-8`)
  name <- rawToChar(as.raw(c(0x67, 0xc3, 0xa9)))
  expect_identical(Encoding(name), "unknown")
  renamed <- function(name) {
    cfg <- opaka()
    cfg$partitions$partition[cfg$partitions$partition == cfg$partitions$partition[1]] <- name
    cfg$partition_groups$partition <- name
    cfg
  }
  marked <- name
  Encoding(marked) <- "UTF-8"
  s <- setup_quiet(renamed(name))
  expect_identical(Encoding(s$config$partitions$partition), "UTF-8")
  expect_identical(s$inputs, setup_quiet(renamed(marked))$inputs)
  # Nothing else of a configuration changes, and plain text is left alone.
  cfg <- opaka()
  expect_identical(opal:::.opal_mark_utf8(cfg), cfg)
})

test_that("a model for the 0.2.0 engine needs the term rows of an unused index too (#316)", {
  cfg <- opaka()
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "index_extra_sd", ]
  p <- setup_problems(cfg)
  expect_identical(nrow(p), 1L)
  expect_match(p$text, "'index_extra_sd' has no rows; the model needs one per index", fixed = TRUE)
  # One index without its row is enough.
  cfg <- opaka()
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  i <- which(cfg$parameters$parameter == "index_extra_sd")
  cfg$parameters$target[i[1]] <- NA
  e <- setup_error(cfg)
  expect_identical(nrow(e$problems), 1L)
  expect_identical(e$phase, "counts")
  expect_match(e$problems$text, "index_extra_sd")
})

test_that("a spawning row without its process is one problem (#316)", {
  cfg <- opaka()
  cfg$timing$process[match("spawning", cfg$timing$process)] <- NA
  p <- setup_problems(cfg)
  expect_identical(nrow(p), 1L)
  expect_match(p$text, "process")
})

test_that("every wrong row of its kind is named", {
  cfg <- opaka()
  cfg$settings <- cfg$settings[!cfg$settings$setting %in%
                                 c("length_bin_width", "length_bin_count"), ]
  expect_identical(sub("' .*", "", setup_problems(cfg)$text),
                   c("Setting 'length_bin_width", "Setting 'length_bin_count"))
  cfg <- opaka()
  cfg$version_map$month[1:2] <- 13L
  expect_identical(nrow(setup_problems(cfg)), 2L)
  cfg <- opaka()
  cfg$outputs$target[1:2] <- c("nothing", "no_one")
  expect_identical(nrow(setup_problems(cfg)), 2L)
})

test_that("versions are not looked up over rows that are not sound", {
  # Each of these leaves a target without a version of its own. A mistake in a
  # later table shows that the checks went on.
  one <- function(cfg, id) {
    expect_identical(setup_problems(cfg)$id, id)
    cfg$outputs$adreport[1] <- NA
    expect_identical(setup_problems(cfg)$id, c(id, "setup_option"))
  }
  vm <- opaka()$version_map
  i <- which(vm$quantity == "selectivity_length")
  # An unknown group on a fleet's only row.
  cfg <- opaka()
  cfg$version_map$group[i[1]] <- "nowhere"
  one(cfg, "setup_reference")
  # A step that does not exist, which every lookup would report again.
  cfg <- opaka()
  cfg$version_map$step[i[1]] <- -1L
  one(cfg, "setup_reference")
  # An unnamed partition.
  cfg <- opaka()
  cfg$partitions$partition <- ""
  one(cfg, "setup_partition_group")
  # One fleet's row given the other's name: a duplicate, not also a gap.
  cfg <- opaka()
  cfg$version_map$target[i[2]] <- cfg$version_map$target[i[1]]
  one(cfg, "setup_duplicate")
})

test_that("a wrong step or sex does not hide a gap of another quantity (#316)", {
  gap <- function(cfg) {
    vm <- cfg$version_map
    cfg$version_map <- vm[!(vm$quantity == "catchability" & vm$target == "index_1"), ]
    cfg
  }
  cfg <- gap(opaka())
  cfg$version_map$step[which(cfg$version_map$quantity == "selectivity_length")[1]] <- 9999L
  expect_identical(setup_problems(cfg)$id, c("setup_reference", "setup_no_version"))
  for (edit in list(c("sex", "both"), c("area", ""))) {
    cfg <- gap(opaka())
    cfg$partitions[[edit[1]]][1] <- edit[2]
    expect_identical(setup_problems(cfg)$id, c("setup_option", "setup_no_version"))
  }
})

test_that("a process that is no name of one is reported as that (#316)", {
  cfg <- opaka()
  cfg$timing$process[match("spawning", cfg$timing$process)] <- "spawn"
  p <- setup_problems(cfg)
  expect_identical(p$id, "setup_option")
  expect_match(p$text, "`timing`$process is 'spawn'; use \"catch\"", fixed = TRUE)
  # A row that no check would read.
  cfg <- opaka()
  row <- cfg$timing[1, ]
  row$process <- "bogus"
  cfg$timing <- rbind(cfg$timing, row)
  expect_identical(setup_problems(cfg)$id, "setup_option")
  cfg$timing$process[nrow(cfg$timing)] <- "1"
  expect_identical(setup_problems(cfg)$id, "setup_integer_code")
})

test_that("a mistake in `parameters` is not reported again for `phases` (#316)", {
  cfg <- opaka()
  i <- which(cfg$parameters$parameter == "B0")
  deviation <- which(cfg$parameters$parameter == "recruitment_deviation")[1]
  columns <- c("quantity", "parameter", "version", "target", "group", "index")
  rows <- cfg$parameters[c(i, deviation), columns]
  ph <- cfg$phases[rep(NA_integer_, 2L), ]
  ph[columns] <- rows
  ph$phase <- 1:2
  ph$free <- TRUE
  cfg$phases <- ph
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  for (column in c("version", "parameter", "quantity")) {
    wrong <- cfg
    wrong$parameters[[column]][i] <- "wrong"
    expect_identical(setup_problems(wrong)$id, "setup_reference")
  }
  wrong <- cfg
  wrong$parameters$index[deviation] <- NA
  p <- setup_problems(wrong)
  expect_identical(p$id, "setup_parameter_value")
  expect_match(p$text, "has no index (NA)", fixed = TRUE)
  # An element in two phases, and the last of its series.
  wrong <- cfg
  wrong$phases <- cfg$phases[c(1, 1), ]
  wrong$phases$phase <- 1:2
  expect_s3_class(setup_quiet(wrong), "opal_setup")
  wrong$parameters$version[i] <- "wrong"
  expect_identical(setup_problems(wrong)$id, "setup_reference")
  last <- max(which(cfg$parameters$parameter == "recruitment_deviation"))
  for (column in c("group", "target")) {
    wrong <- cfg
    wrong$phases$index[2] <- cfg$parameters$index[last]
    wrong$parameters[[column]][last] <- "wrong"
    expect_identical(setup_problems(wrong)$id, "setup_reference")
  }
  # An index given twice in place of the next.
  wrong <- cfg
  wrong$phases$index[2] <- 2L
  wrong$parameters$index[deviation + 1L] <- 1L
  expect_identical(setup_problems(wrong)$id, "setup_duplicate")
  # A mistake of `phases` itself is reported, also next to one in `parameters`
  # from which it differs in one column.
  wrong <- cfg
  wrong$parameters$index[deviation + 1L] <- NA
  for (index in c(9999L, 0L)) {
    wrong$phases$index[2] <- index
    expect_identical(setup_problems(wrong)$id, "setup_phases")
  }
  wrong <- cfg
  wrong$phases$index[2] <- NA
  expect_identical(setup_problems(wrong)$id, "setup_phases")
  terms <- which(cfg$parameters$parameter == "index_extra_sd")
  wrong <- cfg
  wrong$phases[2, columns] <- cfg$parameters[terms[1], columns]
  wrong$phases$target[2] <- "nobody"
  wrong$parameters$target[terms[1]] <- "wrong"
  expect_identical(setup_problems(wrong)$id, c("setup_reference", "setup_phases"))
  # A version that no target uses is not counted, so its NA explains nothing.
  wrong <- cfg
  spare <- cfg$versions[cfg$versions$quantity == "stock_recruit", ][1, ]
  spare$version <- "spare"
  wrong$versions <- rbind(cfg$versions, spare)
  rows <- cfg$parameters[cfg$parameters$quantity == "stock_recruit", ]
  rows$version <- "spare"
  rows$index[rows$parameter == "B0"] <- NA
  wrong$parameters <- rbind(cfg$parameters, rows)
  wrong$phases$version[1] <- "spare"
  expect_identical(setup_problems(wrong)$id, "setup_phases")
  wrong <- cfg
  wrong$phases$index[2] <- 9999L
  expect_identical(setup_problems(wrong)$id, "setup_phases")
  wrong$parameters$version[i] <- "wrong"
  expect_setequal(setup_problems(wrong)$id, c("setup_reference", "setup_phases"))
})

test_that("the format phase goes on past bad data, factors and numbers with a class (#316)", {
  cfg <- opaka()
  cfg$data$catch$value[1] <- -1
  expect_identical(setup_problems(cfg)$id, "data_catch_negative")
  expect_identical(tryCatch(opal_config(cfg), error = function(e) e$id), "data_catch_negative")
  cfg$timing$share <- NULL
  expect_identical(setup_problems(cfg)$id, c("data_catch_negative", "config_structure"))
  cfg <- opaka()
  cfg$settings$setting <- factor(cfg$settings$setting,
                                 levels = c(cfg$settings$setting, paste0("x", 1:30)))
  cfg$settings$setting[1] <- "x30"
  cfg$settings$target[1] <- "fleet_1"
  expect_identical(setup_problems(cfg)$id, "config_structure")
  cfg <- opaka()
  cfg$timing$fraction <- as.Date(cfg$timing$fraction, origin = "1970-01-01")
  expect_identical(setup_problems(cfg)$id, "config_structure")
  cfg <- set_setting(opaka(), "f_cap", as.Date("2020-01-01"))
  expect_identical(setup_problems(cfg)$id, "setup_setting")
  # Numbers whose class changes nothing stay numbers.
  cfg <- opaka()
  cfg$parameters$init <- I(cfg$parameters$init)
  class(cfg$timing$fraction) <- c("labelled", "numeric")
  cfg <- set_setting(cfg, "f_cap", I(opal:::.opal_setting(cfg, "f_cap")))
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  # A calendar of another kind of data frame is the same calendar.
  cfg <- opaka()
  class(cfg$calendar) <- c("tbl_df", "tbl", "data.frame")
  expect_identical(setup_quiet(cfg)$inputs, setup_quiet(opaka())$inputs)
})

test_that("no empty list of forms is given for an unknown quantity (#316)", {
  cfg <- opaka()
  cfg$versions$quantity[1] <- "unknown"
  cfg$versions$form[1] <- "2"
  p <- setup_problems(cfg)
  expect_true(all(p$id == "setup_option"))
  expect_false(any(grepl("()", p$text, fixed = TRUE)))
})

# Index terms and the parameters of data components (#316) ---------------------------------

test_that("each index needs its own index term rows", {
  drop_row <- function(cfg, p, index) {
    cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == p &
                                         cfg$parameters$target %in% index), ]
    cfg
  }
  cfg <- drop_row(opaka(), "index_extra_sd", "index_2")
  cfg <- drop_row(cfg, "index_hyperstability", "index_1")
  cfg <- drop_row(cfg, "index_creep", "index_2")
  e <- setup_error(cfg)
  expect_identical(e$phase, "counts")
  expect_identical(e$problems$text, sprintf(
    "Parameter '%s' has no row for index '%s'; the model needs one per index (opal_config() writes them).",
    c("index_creep", "index_extra_sd", "index_hyperstability"),
    c("index_2", "index_2", "index_1")))
  # Without any index_creep row there is no creep, as before.
  cfg <- drop_row(opaka(), "index_creep", c("index_1", "index_2"))
  expect_s3_class(setup_quiet(cfg), "opal_setup")
})

test_that("an index that is not used needs no term rows where only the new engine runs", {
  data <- engine_data(compositions = FALSE)
  data$indices <- rbind(data$indices, transform(data$indices, index = "cpue2", fleet = "b"))
  cfg <- engine_config(engine_biology(weight = data.frame(age = 1:6, value = 1:6)), data)
  cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", form = "logistic")))
  terms <- c("index_creep", "index_extra_sd", "index_hyperstability")
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter %in% terms &
                                       cfg$parameters$target %in% "cpue2"), ]
  # In use, it needs them.
  expect_match(setup_problems(cfg)$text, "no row for index 'cpue2'", fixed = TRUE)
  cfg$likelihood$use[cfg$likelihood$component == "index" &
                       cfg$likelihood$target %in% "cpue2"] <- FALSE
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  # Two indices lacking rows are both named.
  data$indices <- rbind(data$indices,
                        transform(data$indices[data$indices$index == "cpue2", ], index = "cpue3"))
  cfg <- engine_config(engine_biology(weight = data.frame(age = 1:6, value = 1:6)), data)
  cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", form = "logistic")))
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "index_extra_sd" &
                                       cfg$parameters$target %in% c("cpue2", "cpue3")), ]
  expect_match(setup_problems(cfg)$text, "no row for indices 'cpue2' and 'cpue3'",
               fixed = TRUE)
})

test_that("the theta of weight compositions that are not used is held", {
  cfg <- setup_legacy_config("opal_baseline")
  theta <- cfg$parameters$parameter == "weight_comp_theta"
  expect_true(any(theta))
  cfg$parameters$estimate[theta] <- TRUE
  expect_false(any(.opal_setup_unused_dispersion(cfg)[theta]))
  weight <- cfg$likelihood$component == "weight_composition"
  cfg$likelihood$use[weight] <- FALSE
  unused <- theta & cfg$parameters$target %in% cfg$likelihood$target[weight]
  expect_true(any(unused))
  expect_identical(.opal_setup_unused_dispersion(cfg), unused)
})

test_that("the parameters of a data component are held when its data are left out", {
  owned <- lapply(.opal_likelihood_components, `[[`, "parameters")
  expect_identical(unlist(owned), c(length_composition = "length_comp_theta",
                                    weight_composition = "weight_comp_theta"))
  # They are parameters of the registry that take a fleet or index.
  for (p in unlist(owned)) expect_false(is.null(.opal_parameter_spec_row(p)))
})
