# opal_from_legacy(), the legacy preset and the adapter (#242; CONFIG-SPEC 8).

legacy_sources <- function() {
  if (is.null(.opal_test_cache$legacy_sources)) {
    quick <- opaka_fixed_inputs()
    wcpo <- get_data("wcpo_bet", include_parameters = TRUE)
    .opal_test_cache$legacy_sources <- list(
      opal_baseline = list(data = opal_baseline_data, parameters = opal_baseline_parameters,
                           map = opal_baseline_map,
                           calendar = list(first_year = 1952, dt = 0.25)),
      opakapaka = list(data = quick$data, parameters = quick$parameters, map = quick$map,
                       calendar = list(first_year = 1949, dt = 1)),
      wcpo_bet = list(data = wcpo$data, parameters = wcpo$parameters,
                      map = get_map(wcpo$parameters),
                      calendar = list(first_year = 1952, dt = 0.25)),
      io_yft = list(data = io_yft_data, parameters = io_yft_parameters, map = io_yft_map,
                    calendar = list(first_year = 1, dt = 0.25)))
  }
  .opal_test_cache$legacy_sources
}

legacy_config <- function(model) {
  key <- paste0("legacy_cfg_", model)
  if (is.null(.opal_test_cache[[key]])) {
    src <- legacy_sources()[[model]]
    .opal_test_cache[[key]] <- opal_from_legacy(src$data, src$calendar, src$parameters,
                                                src$map)
  }
  .opal_test_cache[[key]]
}

# Row order of the recomputed index table: by index, then step.
legacy_index_order <- function(cpue) {
  index <- if ("index" %in% names(cpue)) cpue[["index"]] else rep(1L, nrow(cpue))
  order(index, cpue$ts)
}

legacy_objective <- function(x) {
  suppressWarnings(RTMB::MakeADFun(func = cmb(opal_model, x$data), parameters = x$parameters,
                                   map = x$map, silent = TRUE))
}

# Fields of the recompute path that differ from the source (CONFIG-SPEC 8.5).
legacy_recompute_exceptions <- list(
  opal_baseline = character(),
  opakapaka = character(),
  wcpo_bet = character(),
  io_yft = c("lf_obs_ints", "lf_n_int", "lf_n_int_fi"))

for (model in c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft")) {
  test_that(sprintf("the adapter reproduces %s's 0.2.0 inputs exactly", model), {
    src <- legacy_sources()[[model]]
    cfg <- legacy_config(model)
    expect_s3_class(cfg, "opal_config")
    expect_identical(opal_config(cfg), cfg)
    expect_identical(.opal_setting(cfg, "preset"), "legacy")
    out <- expect_silent(.opal_adapter(cfg))
    expect_identical(out$data, src$data)
    expect_identical(out$parameters, src$parameters)
    expect_identical(out$map, src$map)
    expect_null(out$bounds)
    expect_identical(out$random, character())
    expect_null(out$phases)
  })

  test_that(sprintf("%s's inputs recomputed from the tables equal the source", model), {
    src <- legacy_sources()[[model]]
    cfg <- legacy_config(model)
    cfg$legacy <- NULL
    out <- suppressWarnings(.opal_adapter(cfg))
    skip_fields <- c(legacy_recompute_exceptions[[model]], "cpue_data", "priors",
                     "first_yr", "last_yr", "years", "catch_obs_ysf")
    # MFCL's missing-catch code (-1) is no catch: 0 without the record.
    catch <- src$data$catch_obs_ysf
    catch[catch < 0] <- 0
    expect_equal(out$data$catch_obs_ysf, catch, ignore_attr = TRUE, tolerance = 0)
    # The tables hold var_adjust per composition sample, so a fleet without samples
    # comes back as 1 (the bundled SC22 model sets 400 and 10000 on fleets with none).
    sampled <- list(lf_var_adjust = unique(src$data$lf_fishery),
                    wf_var_adjust = unique(src$data$wf_fishery))
    for (field in intersect(names(sampled), names(src$data))) {
      keep <- seq_along(src$data[[field]]) %in% sampled[[field]]
      expect_equal(out$data[[field]][keep], src$data[[field]][keep], ignore_attr = TRUE,
                   tolerance = 1e-12, label = paste0(model, " data$", field))
      expect_true(all(out$data[[field]][!keep] == 1), label = paste(model, field, "unsampled"))
      if (model != "opal_baseline") {
        expect_true(all(src$data[[field]][!keep] == 1), label = paste(model, field, "source"))
      }
    }
    skip_fields <- c(skip_fields, names(sampled))
    for (field in setdiff(names(src$data), skip_fields)) {
      expect_true(field %in% names(out$data), label = field)
      expect_equal(out$data[[field]], src$data[[field]], ignore_attr = TRUE,
                   tolerance = 1e-12, label = paste0(model, " data$", field))
    }
    for (field in legacy_recompute_exceptions[[model]]) {
      if (!(field %in% names(src$data))) next
      a <- unlist(out$data[[field]], use.names = FALSE)
      b <- unlist(src$data[[field]], use.names = FALSE)
      expect_identical(length(a), length(b))
      if (is.integer(b)) {
        # Integer counts for the Dirichlet-multinomial: off by at most 1.
        expect_lte(max(abs(a - b)), 1L)
      } else {
        expect_equal(a, b, tolerance = 1e-5, label = paste0(model, " data$", field))
      }
    }
    # The index table is grouped by index (then step); a source with several
    # indices interleaves them by step (bundled SC22 bigeye: four seasonal indices).
    columns <- c("ts", "fishery", "units", "value", "se")
    src_cpue <- as.data.frame(src$data$cpue_data)
    src_cpue <- src_cpue[legacy_index_order(src_cpue), ]
    expect_equal(as.data.frame(out$data$cpue_data)[columns], src_cpue[columns],
                 ignore_attr = TRUE)
    # Priors: types, indices and values (par1 shapes come from the record).
    # Without the record the parameter list is in the adapter's order, so
    # entries are compared by name and their index by the name it points to.
    # opal_baseline has no priors (names() of an empty list is NULL).
    expect_setequal(names(out$data$priors) %||% character(), names(src$data$priors) %||% character())
    for (name in names(src$data$priors)) {
      a <- out$data$priors[[name]]
      b <- src$data$priors[[name]]
      n <- max(length(a$par1), length(b$par1))
      expect_identical(a$type, b$type)
      expect_identical(names(out$parameters)[a$index], names(src$parameters)[b$index])
      expect_equal(rep_len(as.vector(a$par1), n), rep_len(as.vector(b$par1), n),
                   tolerance = 1e-14, label = paste(model, name, "par1"))
      expect_equal(rep_len(a$par2, n), rep_len(b$par2, n), tolerance = 1e-14)
    }
    # Parameter list and map have no recompute exception.
    # The tables hold q = exp(log_cpue_q), so opal_baseline's estimated log_cpue_q is
    # rebuilt as log(exp(source)): exact, but up to a few ulps from the source for a
    # value that is not round (#321).
    par_names <- names(src$parameters)
    if (model == "opal_baseline") {
      expect_identical(out$parameters$log_cpue_q, log(exp(src$parameters$log_cpue_q)))
      par_names <- setdiff(par_names, "log_cpue_q")
    }
    # Selectivity is written in natural units and converted back: equal to
    # rounding of the slot (CONFIG-SPEC 5.12a), not bit for bit.
    sel_names <- intersect(par_names, "par_sel")
    expect_identical(out$parameters[setdiff(par_names, sel_names)],
                     src$parameters[setdiff(par_names, sel_names)])
    for (name in sel_names) {
      expect_equal(out$parameters[[name]], src$parameters[[name]], tolerance = 1e-13)
    }
    for (name in names(src$map)) {
      expect_identical(as.integer(out$map[[name]]), as.integer(src$map[[name]]),
                       label = paste(model, "map", name))
    }
    expect_null(out$bounds)
  })
}

test_that("the golden Opakapaka model built through opal_from_legacy() is 0.2.0's", {
  src <- legacy_sources()$opakapaka
  out <- .opal_adapter(legacy_config("opakapaka"))
  direct <- legacy_objective(src)
  adapted <- legacy_objective(out)
  expect_identical(adapted$par, direct$par)
  expect_identical(adapted$fn(direct$par), direct$fn(direct$par))
  expect_identical(adapted$gr(direct$par), direct$gr(direct$par))
  ref <- readRDS(test_path("_reference", "opaka-quickstart.rds"))
  expect_equal(adapted$fn(ref$mle$par), ref$mle$nll, tolerance = reference_tolerance())
})

test_that("edited tables are recomputed, with a message", {
  cfg <- legacy_config("opakapaka")
  i <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$init[i] <- exp(9.5)
  expect_message(out <- .opal_adapter(cfg), class = "opal_setup_legacy_recomputed")
  expect_equal(out$parameters$log_B0, 9.5)
  # The prior on B0 stays where it was.
  expect_equal(out$data$priors$log_B0$par1, legacy_sources()$opakapaka$data$priors$log_B0$par1)
  # An edited composition table recomputes the compositions only.
  cfg <- legacy_config("opakapaka")
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"][1] <- 2
  expect_message(out <- .opal_adapter(cfg), "Compositions changed",
                 class = "opal_setup_legacy_recomputed")
  expect_identical(out$parameters, legacy_sources()$opakapaka$parameters)
  expect_identical(out$data$lf_var_adjust[1], 2)
})

test_that("bounds, random effects and phases round-trip", {
  src <- legacy_sources()$opakapaka
  # opal_obj()'s bounds cover obj$par: the fixed effects only.
  obj <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, src$data), src$parameters,
                                          map = src$map, random = "rdev_y", silent = TRUE))
  bounds <- get_bounds(obj, src$parameters)[c("lower", "upper")]
  bounds$upper[1] <- 20
  phases <- list(rdev_y = 2L)
  cfg <- opal_from_legacy(src$data, src$calendar, src$parameters, src$map, bounds = bounds,
                          random = "rdev_y", phases = phases)
  out <- .opal_adapter(cfg)
  expect_identical(out$bounds, bounds)
  expect_identical(out$random, "rdev_y")
  expect_identical(out$phases, phases)
  b0 <- cfg$parameters[cfg$parameters$parameter == "B0", ]
  expect_equal(b0$upper, exp(20))
  expect_true(all(cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"]))
  # From the tables alone.
  cfg$legacy <- NULL
  out <- suppressWarnings(.opal_adapter(cfg))
  # Without the record the parameters are in the adapter's order.
  expect_equal(sort(out$bounds$lower), sort(bounds$lower))
  expect_equal(sort(out$bounds$upper), sort(bounds$upper))
  expect_identical(out$bounds$upper[1], 20)
  expect_identical(out$random, "rdev_y")
  expect_equal(as.vector(out$phases$rdev_y), rep(2L, length(src$parameters$rdev_y)))
  # The explicit form goes to the phases table.
  explicit <- list(list(rdev_y = FALSE), list())
  cfg <- opal_from_legacy(src$data, src$calendar, src$parameters, src$map, phases = explicit)
  expect_true(nrow(cfg$phases) > 0)
  expect_false(any(cfg$phases$free[cfg$phases$phase == 1 &
                                      cfg$phases$parameter == "recruitment_deviation"]))
  cfg$legacy <- NULL
  out <- suppressWarnings(.opal_adapter(cfg))
  expect_length(out$phases, 2L)
  expect_false(any(out$phases[[1]]$rdev_y))
})

test_that("missing-catch codes are not catch rows and come back from the record", {
  cfg <- legacy_config("wcpo_bet")
  expect_true(all(cfg$data$catch$value > 0))
  expect_identical(.opal_adapter(cfg)$data$catch_obs_ysf[265, 1, 12], -1)
  cfg$legacy <- NULL
  expect_identical(suppressWarnings(.opal_adapter(cfg))$data$catch_obs_ysf[265, 1, 12], 0)
})

test_that("an import is in the legacy preset with preset origins", {
  cfg <- legacy_config("io_yft")
  for (table in c("partitions", "partition_groups", "timing", "versions", "version_map",
                  "recruitment", "spawning", "parameters", "likelihood", "outputs")) {
    expect_true(all(cfg[[table]]$origin == "preset"), label = table)
  }
  expect_identical(cfg$data$fleets$fleet[1:3], c("fleet_01", "fleet_02", "fleet_03"))
  expect_identical(unique(cfg$data$indices$index), paste0("index_", 1:4))
  expect_identical(.opal_setting(cfg, "catch_method"), "harvest_rate")
  expect_true(all(cfg$timing$fraction[cfg$timing$process != "spawning"] == 0))
  sel <- cfg$versions[cfg$versions$quantity == "selectivity_length", ]
  expect_identical(sel$form, c("logistic", "double_normal",
                               "double_richards")[io_yft_data$sel_type_f])
  expect_true(all(cfg$versions$form[cfg$versions$quantity == "selectivity_age"] == "none"))
  expect_true("growth" %in% cfg$versions$quantity)
})

test_that("opal_config(preset = 'legacy') writes the import's structure", {
  cfg <- legacy_config("opal_baseline")
  pre <- suppressMessages(suppressWarnings(opal_config(
    cfg$data, dt = 0.25, catch_method = "harvest_rate", preset = "legacy",
    first_year = 1952, last_year = 2018,
    length_bins = c(start = opal_baseline_data$len_bin_start,
                    width = opal_baseline_data$len_bin_width,
                    count = opal_baseline_data$n_len))))
  for (table in c("calendar", "partitions", "partition_groups", "timing", "recruitment",
                  "spawning", "outputs")) {
    expect_identical(pre[[table]], cfg[[table]], label = table)
  }
  keep <- cfg$versions$version != "base"
  expect_identical(pre$versions[c("quantity", "version", "basis", "deviation", "effect",
                                  "origin")],
                   `row.names<-`(cfg$versions[keep, c("quantity", "version", "basis",
                                                       "deviation", "effect", "origin")],
                                 NULL))
  expect_identical(pre$version_map, `row.names<-`(cfg$version_map[!is.na(cfg$version_map$target), ],
                                                  NULL))
  # Rows written as defaults are the preset's; values derived from the data
  # (catchability, selectivity starts; #246) keep "data".
  expect_true(all(pre$parameters$origin %in% c("preset", "data")))
  expect_false(any(pre$parameters$origin == "default"))
  expect_true(all(pre$likelihood$origin == "preset"))
  def <- suppressMessages(suppressWarnings(opal_config(cfg$data, dt = 0.25)))
  expect_true(all(def$parameters$origin %in% c("default", "data")))
})

test_that("an index with seasonal catchability versions is written as separate indices (U1)", {
  cfg <- legacy_config("io_yft")
  cfg$legacy <- NULL
  quarter <- cfg$calendar$step_in_year
  steps <- cfg$timing[cfg$timing$process == "index", ]
  # io_yft's four series are the four quarters of the longline index.
  q_of <- tapply(quarter[steps$step], steps$target, unique)
  expect_identical(as.vector(q_of), 1:4)
  # Separate series, all from one fleet: the reference.
  ind <- cfg$data$indices
  ind$fleet <- "fleet_17"
  separate <- cfg
  separate$data <- opal_data(fleets = cfg$data$fleets, catch = cfg$data$catch, indices = ind,
                             compositions = cfg$data$compositions)
  # One series with a catchability version per quarter.
  ind$index <- "llcpue"
  one <- separate
  one$data <- opal_data(fleets = cfg$data$fleets, catch = cfg$data$catch, indices = ind,
                        compositions = cfg$data$compositions)
  one$timing$target[one$timing$process == "index"] <- "llcpue"
  vm <- one$version_map[one$version_map$quantity != "catchability", ]
  n_step <- nrow(one$calendar)
  vm <- rbind(vm, .opal_data_frame(list(
    quantity = rep("catchability", n_step), target = rep("llcpue", n_step),
    step = seq_len(n_step), month = rep(NA_integer_, n_step), group = rep("all", n_step),
    version = paste0("index_", quarter), origin = rep("user", n_step)), n_step))
  one$version_map <- vm
  pt <- one$parameters
  obs <- pt$quantity == "index_observation"
  pt <- pt[!obs | pt$target == "index_1", ]
  pt$target[pt$quantity == "index_observation"] <- "llcpue"
  one$parameters <- pt
  lik <- one$likelihood
  lik <- lik[lik$component != "index" | lik$target == "index_1", ]
  lik$target[lik$component == "index"] <- "llcpue"
  one$likelihood <- lik
  a <- suppressWarnings(.opal_adapter(separate))
  b <- suppressWarnings(.opal_adapter(one))
  expect_identical(b$data$n_index, 4L)
  expect_identical(b$data$cpue_data, a$data$cpue_data)
  expect_identical(b$parameters$log_cpue_q, a$parameters$log_cpue_q)
  expect_identical(b$parameters$log_cpue_tau, a$parameters$log_cpue_tau)
  expect_identical(b$data$lambdas, a$data$lambdas)
  oa <- legacy_objective(a)
  ob <- legacy_objective(b)
  expect_identical(ob$par, oa$par)
  expect_identical(ob$fn(oa$par), oa$fn(oa$par))
  # Creep counts rows of a 0.2.0 index: not available with split series.
  one$parameters$init[one$parameters$parameter == "index_creep"] <- 0.01
  expect_error(.opal_adapter(one), class = "opal_stage_versions")
})

test_that("a mirror written as version_map rows shares the version's map levels (A1)", {
  src <- legacy_sources()$opal_baseline
  cfg <- legacy_config("opal_baseline")
  cfg$legacy <- NULL
  fleets <- cfg$data$fleets$fleet
  sel <- cfg$parameters$parameter == "selectivity"
  # Fleet 2 mirrors fleet 1: its own version and rows are removed.
  vm <- cfg$version_map
  vm$version[vm$quantity == "selectivity_length" & vm$target == fleets[2]] <- fleets[1]
  cfg$version_map <- vm
  cfg$versions <- cfg$versions[!(cfg$versions$quantity == "selectivity_length" &
                                   cfg$versions$version == fleets[2]), ]
  cfg$parameters <- cfg$parameters[!(sel & cfg$parameters$version %in% fleets[2]), ]
  i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version == fleets[1])
  cfg$parameters$estimate[i[1:2]] <- TRUE
  cfg$parameters$share[i] <- NA_character_
  out <- suppressWarnings(.opal_adapter(cfg))
  expect_identical(out$parameters$par_sel[2, ], out$parameters$par_sel[1, ])
  m <- matrix(as.character(out$map$par_sel), length(fleets), 6)
  expect_identical(m[2, ], m[1, ])
  expect_false(anyNA(m[1, 1:2]))
  # The mirror's levels are those of fleet 1 only: its two estimated slots, plus
  # the slots the source estimates on the other fleets (SC22 bigeye estimates 19).
  others <- matrix(as.character(src$map$par_sel), length(fleets), 6)[-(1:2), , drop = FALSE]
  obj <- legacy_objective(out)
  expect_identical(sum(names(obj$par) == "par_sel"), 2L + sum(!is.na(others)))
  expect_true(is.finite(obj$fn(obj$par)))
})

test_that("init_from() writes estimates into parameters.init", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  start <- src$parameters
  start$log_B0 <- 9.5
  start$rdev_y[3] <- 0.25
  cfg2 <- init_from(cfg, start)
  b0 <- cfg2$parameters[cfg2$parameters$parameter == "B0", ]
  expect_equal(b0$init, exp(9.5))
  expect_identical(b0$origin, "user")
  rd <- cfg2$parameters[cfg2$parameters$parameter == "recruitment_deviation", ]
  expect_identical(rd$init[3], 0.25)
  expect_identical(sum(cfg2$parameters$origin == "user"), 2L)
  out <- suppressMessages(.opal_adapter(cfg2))
  expect_identical(out$parameters$log_B0, 9.5)
  expect_identical(out$parameters$rdev_y, start$rdev_y)
  expect_identical(init_from(cfg, src$parameters)$parameters, cfg$parameters)
  expect_error(init_from(cfg, list(log_X = 1)), "unknown parameter",
               class = "opal_legacy_argument")
  expect_error(init_from(list(), start), class = "opal_legacy_argument")

})

test_that("opal_from_legacy() messages and errors", {
  src <- legacy_sources()$opakapaka
  expect_error(opal_from_legacy(src$data, list(first_year = 1949, dt = 0.25)),
               class = "opal_legacy_calendar")
  cal <- legacy_config("opakapaka")$calendar
  expect_error(opal_from_legacy(src$data, cal[-1, ]), class = "opal_legacy_calendar")
  cfg <- opal_from_legacy(src$data, cal, src$parameters, src$map)
  expect_identical(.opal_adapter(cfg)$parameters, src$parameters)
  base <- legacy_sources()$opal_baseline
  d <- base$data
  d$cpue_data$month[1] <- 8
  expect_message(cfg <- opal_from_legacy(d, base$calendar, base$parameters, base$map),
                 class = "opal_legacy_month_outside_step")
  expect_identical(cfg$data$indices$month[1], 1L)
  d <- src$data
  d$n_season <- 2
  expect_error(opal_from_legacy(d, src$calendar), class = "opal_legacy_not_imported")
  expect_error(opal_from_legacy(src$data, "1949"), class = "opal_legacy_argument")
  expect_error(opal_from_legacy(list(), src$calendar), class = "opal_legacy_argument")
  expect_error(opal_from_legacy(src$data, src$calendar, list(log_X = 1)),
               class = "opal_legacy_argument")
  d <- src$data
  d$lf_year[2] <- d$lf_year[1]
  d$lf_fishery[2] <- d$lf_fishery[1]
  expect_error(opal_from_legacy(d, src$calendar, src$parameters, src$map),
               class = "opal_legacy_sample_collision")
})

test_that("an invalid growth_model is a classed error that names the valid ones (#297)", {
  src <- setup_legacy_sources()$opakapaka
  cases <- list("1" = 1, "'unknown'" = "unknown", "NA" = NA, "a factor" = factor("cessation"),
                "character(0)" = character(0), "numeric(0)" = numeric(0))
  for (got in names(cases)) {
    data <- src$data
    data$growth_model <- cases[[got]]
    e <- expect_error(suppressMessages(opal_from_legacy(data, src$calendar)),
                      class = "opal_legacy_argument")
    expect_match(conditionMessage(e), paste0(
      "`growth_model` must be \"vonB\", \"richards\" or \"cessation\"; got ", got, "."),
      fixed = TRUE)
  }
})

test_that("edited likelihood weights reach the engine when the source has lambdas", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  d$lambdas <- list(rec = 0.5, lf = 1)
  cfg <- opal_from_legacy(d, src$calendar, src$parameters, src$map)
  expect_identical(expect_silent(.opal_adapter(cfg))$data, d)
  lik <- cfg$likelihood
  edited <- cfg
  edited$likelihood$lambda[lik$component == "recruitment"] <- 2
  edited$likelihood$lambda[lik$component == "index"] <- 3
  expect_message(out <- .opal_adapter(edited), "Weights",
                 class = "opal_setup_legacy_recomputed")
  expect_identical(out$data$lambdas$rec, 2)
  expect_identical(out$data$lambdas$cpue, c(3, 3))
  expect_identical(out$parameters, src$parameters)
  edited <- cfg
  edited$likelihood$lambda[lik$component == "length_composition" &
                             lik$target == "fleet_1"] <- 7
  expect_message(out <- .opal_adapter(edited), "Compositions and weights changed",
                 class = "opal_setup_legacy_recomputed")
  expect_identical(out$data$lambdas$lf, c(7, 1, 1))
})

test_that("a fleet whose compositions are all unused gets removal_switch_f 1", {
  cfg <- legacy_config("opal_baseline")
  lik <- cfg$likelihood
  lf <- lik$target[lik$component == "length_composition"]
  wf <- lik$target[lik$component == "weight_composition"]
  f <- setdiff(lf, wf)[1]
  cfg$likelihood$use[lik$component == "length_composition" & lik$target == f] <- FALSE
  out <- suppressMessages(suppressWarnings(.opal_adapter(cfg)))
  k <- match(f, cfg$data$fleets$fleet)
  expect_identical(out$data$removal_switch_f[k], 1L)
  expect_true(k %in% out$data$lf_fishery)
  expect_identical(sum(out$data$removal_switch_f), 1L)
})

test_that("prior weights other than 1 are written to the 0.2.0 prior lambda", {
  cfg <- legacy_config("opakapaka")
  cfg$parameters$prior_lambda[cfg$parameters$parameter == "B0"] <- 0.5
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$data$priors$log_B0$lambda, 0.5)
  expect_null(out$data$priors$log_cpue_q$lambda)
})

test_that("an index row keeps its own month inside a multi-month step", {
  base <- legacy_sources()$opal_baseline
  cfg <- legacy_config("opal_baseline")
  expect_identical(cfg$data$indices$month, as.integer(base$data$cpue_data$month))
  cfg$legacy <- NULL
  out <- suppressWarnings(.opal_adapter(cfg))
  # The table is grouped by index, then step.
  expect_identical(out$data$cpue_data$month, as.numeric(base$data$cpue_data$month[legacy_index_order(base$data$cpue_data)]))
})

test_that("missing-catch codes are not restored after the catch table changes", {
  cfg <- legacy_config("wcpo_bet")
  cfg$data$catch$value[1] <- cfg$data$catch$value[1] * 2
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$data$catch_obs_ysf[265, 1, 12], 0)
})

test_that("init_from() takes an opal_obj's fitted parameter list", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  start <- src$parameters
  start$log_B0 <- 9.5
  x <- suppressWarnings(opal_obj(src$data, src$parameters, src$map))
  expect_error(init_from(cfg, x), "no fit", class = "opal_legacy_argument")
  x$fit$parameters <- start
  expect_identical(init_from(cfg, x)$parameters, init_from(cfg, start)$parameters)
})

# The verbs (#244) on an imported configuration ------------------------------------------

test_that("verbs keep the legacy record, and their edits reach the adapter", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  fleets <- cfg$data$fleets$fleet
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))

  # form(): the new form and its default slots, recomputed from the tables.
  edited <- quiet(form(cfg, "selectivity_length", fleets[2], "double_normal"))
  expect_identical(edited$legacy, cfg$legacy)
  expect_identical(names(edited), names(cfg))
  expect_message(out <- .opal_adapter(edited), "Parameters changed",
                 class = "opal_setup_legacy_recomputed")
  expect_identical(out$data$sel_type_f[2], 2)
  # The double normal starts from the fleet's compositions (#246); slots 5-6 at -9.
  p <- edited$parameters
  grid <- .opal_sel_grid(edited, "selectivity_length")
  expect_equal(out$parameters$par_sel[2, ],
               .opal_sel_to_engine(
                 p$init[p$quantity == "selectivity_length" & p$version %in% fleets[2]],
                 .opal_form_slots("selectivity_length", "double_normal")$kind, grid$mu, grid$s), tolerance = 1e-13)
  expect_equal(out$parameters$par_sel[2, 5:6], c(-9, -9), tolerance = 1e-13)
  m <- matrix(as.character(out$map$par_sel), length(fleets), 6)
  expect_false(anyNA(m[2, 1:4]))
  expect_true(all(is.na(m[2, 5:6])))
  expect_equal(out$parameters$par_sel[-2, ], src$parameters$par_sel[-2, ], tolerance = 1e-13)
  expect_true(is.finite(legacy_objective(out)$fn()))
  # Its reset rows have no prior: weight 0 in the 0.2.0 prior on par_sel.
  pr <- out$data$priors$par_sel
  lambda <- matrix(rep_len(pr$lambda, length(fleets) * 6), length(fleets), 6)
  expect_true(all(lambda[2, ] == 0))
  expect_true(all(lambda[-2, ] == 1))
  ps <- out$parameters$par_sel
  m1 <- matrix(rep_len(pr$par1, length(ps)), nrow(ps))
  s2 <- matrix(rep_len(pr$par2, length(ps)), nrow(ps))
  expected <- -sum(stats::dnorm(ps[-2, ], m1[-2, ], s2[-2, ], log = TRUE))
  expect_equal(evaluate_priors(out$parameters, list(par_sel = pr)), expected,
               tolerance = 1e-14)
  # A form this engine does not run is rejected.
  fixed <- quiet(form(cfg, "selectivity_length", fleets[2], "fixed"))
  expect_error(.opal_adapter(fixed), class = "opal_setup_option")

  # priors(): the 0.2.0 prior on the engine scale.
  edited <- quiet(priors(cfg, "B0", prior = "lognormal", par1 = exp(10), par2 = 0.5,
                         lambda = 2))
  expect_identical(edited$legacy, cfg$legacy)
  out <- quiet(.opal_adapter(edited))
  expect_identical(out$data$priors$log_B0$par1, 10)
  expect_identical(out$data$priors$log_B0$par2, 0.5)
  expect_identical(out$data$priors$log_B0$lambda, 2)

  # parameter_values(): values, estimation and bounds.
  edited <- quiet(parameter_values(cfg, "catchability", init = 0.5))
  edited <- quiet(parameter_values(edited, "recruitment_deviation", estimate = FALSE))
  edited <- quiet(parameter_values(edited, "B0", upper = exp(20)))
  expect_identical(edited$legacy, cfg$legacy)
  out <- quiet(.opal_adapter(edited))
  expect_identical(out$parameters$log_cpue_q, rep(log(0.5), 2))
  expect_true(all(is.na(out$map$rdev_y)))
  expect_identical(out$bounds$upper[1], 20)

  # weights(): composition options and the dispersion rows.
  edited <- quiet(weights(cfg, "length_composition", var_adjust = 2,
                          distribution = "dirichlet"))
  expect_identical(edited$legacy, cfg$legacy)
  expect_message(out <- .opal_adapter(edited), "Compositions",
                 class = "opal_setup_legacy_recomputed")
  expect_identical(out$data$lf_switch, 2L)
  used <- unique(out$data$lf_fishery)
  expect_identical(out$data$lf_var_adjust[used], rep(2, length(used)))
  expect_true(is.finite(legacy_objective(out)$fn()))
  edited <- quiet(weights(cfg, "index", lambda = 0.5))
  out <- quiet(.opal_adapter(edited))
  expect_identical(out$data$lambdas$cpue, c(0.5, 0.5))

  # vary(by_mirror()): copies of the mirrored version's slots, shared levels.
  edited <- quiet(vary(cfg, "selectivity_length", fleets[3], by_mirror(fleets[1])))
  expect_identical(edited$legacy, cfg$legacy)
  out <- quiet(.opal_adapter(edited))
  expect_identical(out$parameters$par_sel[3, ], out$parameters$par_sel[1, ])
  expect_identical(out$data$sel_type_f[3], out$data$sel_type_f[1])
  m <- matrix(as.character(out$map$par_sel), length(fleets), 6)
  expect_identical(m[3, ], m[1, ])
  obj <- legacy_objective(out)
  expect_true(is.finite(obj$fn()))

  # Verbs whose rows this engine cannot run are rejected by the adapter.
  edited <- quiet(timing(cfg, "catch", fraction = 0.5))
  expect_identical(edited$legacy, cfg$legacy)
  expect_error(.opal_adapter(edited), class = "opal_stage_observation_timing")
  edited <- quiet(vary(cfg, "selectivity_length", fleets[1], by_blocks(1980)))
  expect_error(.opal_adapter(edited), class = "opal_stage_versions")
  edited <- quiet(vary(cfg, "selectivity_length", fleets[1], by_devs()))
  expect_error(.opal_adapter(edited), class = "opal_stage_deviations")

  # setting(): a setting the engine reads.
  edited <- quiet(setting(cfg, "first_catch_step", 2L))
  expect_identical(edited$legacy, cfg$legacy)
  out <- quiet(.opal_adapter(edited))
  expect_equal(out$data$first_yr_catch, src$data$first_yr + 1)
})

# Second review of the rebased branch ---------------------------------------------------------

test_that("the record restores list elements by name when verbs change which exist", {
  src <- legacy_sources()$opakapaka
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  # Data fields: lambdas removed, priors added.
  d <- src$data
  d$priors <- NULL
  d$lambdas <- list(rec = 0.5)
  cfg <- opal_from_legacy(d, src$calendar, src$parameters, src$map)
  expect_identical(.opal_adapter(cfg)$data, d)
  cfg <- quiet(weights(cfg, "recruitment", lambda = 1))
  cfg <- quiet(priors(cfg, "B0", prior = "lognormal", par1 = exp(src$parameters$log_B0),
                      par2 = 1))
  out <- quiet(.opal_adapter(cfg))
  expect_null(out$data$lambdas)
  expect_identical(names(out$data$priors), "log_B0")
  common <- setdiff(names(d), c("lambdas", "priors"))
  expect_identical(out$data[common], d[common])
  expect_true(is.finite(legacy_objective(out)$fn()))
  # Priors: one removed, another added, the same count.
  cfg <- legacy_config("opakapaka")
  cfg <- quiet(priors(cfg, "B0", prior = "none"))
  cfg <- quiet(priors(cfg, "sigma_r", prior = "lognormal", par1 = 0.6, par2 = 0.2))
  out <- quiet(.opal_adapter(cfg))
  expect_false("log_B0" %in% names(out$data$priors))
  for (name in names(out$data$priors)) {
    expect_identical(names(out$parameters)[out$data$priors[[name]]$index], name)
  }
  expect_identical(out$data$priors$log_sigma_r$par1, log(0.6))
  expect_true(is.finite(legacy_objective(out)$fn()))
})

test_that("recomputed inputs keep first_yr_catch on the source's calendar years", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  d$first_yr <- 1949L
  d$last_yr <- 1949 + d$n_year - 1
  d$years <- seq(1949L, length.out = d$n_year)
  d$first_yr_catch <- 1953L
  cfg <- opal_from_legacy(d, src$calendar, src$parameters, src$map)
  expect_identical(.opal_adapter(cfg)$data, d)
  b0 <- cfg$parameters$parameter == "B0"
  cfg$parameters$init[b0] <- cfg$parameters$init[b0] * (1 + 1e-12)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_equal(out$data$first_yr_catch, 1953)
  expect_identical(out$data$first_yr, d$first_yr)
  direct <- legacy_objective(list(data = d, parameters = out$parameters, map = out$map))
  expect_identical(legacy_objective(out)$fn(), direct$fn())
})

test_that("weights(distribution = 'multinomial') keeps an imported model runnable", {
  src <- legacy_sources()$opakapaka
  cfg <- suppressMessages(weights(legacy_config("opakapaka"), "length_composition",
                                  distribution = "multinomial"))
  expect_lt(sum(cfg$parameters$parameter == "length_comp_theta"), 3L)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_length(out$parameters$log_lf_tau, 3L)
  expect_true(all(is.na(out$map$log_lf_tau)))
  # The same model, less the prior terms of the removed (fixed) dispersion
  # elements: 0.2.0 counts priors on fixed parameters.
  direct <- legacy_objective(src)
  removed <- setdiff(cfg$data$fleets$fleet,
                     cfg$parameters$target[cfg$parameters$parameter == "length_comp_theta"])
  k <- match(removed, cfg$data$fleets$fleet)
  pr <- src$data$priors$log_lf_tau
  terms <- -sum(stats::dnorm(src$parameters$log_lf_tau[k], pr$par1, pr$par2, log = TRUE))
  expect_equal(legacy_objective(out)$fn(direct$par), direct$fn(direct$par) - terms,
               tolerance = 1e-12)
})

test_that("cpue_data's engine-unused columns follow the tables after a split", {
  src <- legacy_sources()$opal_baseline
  cfg <- legacy_config("opal_baseline")
  idx <- unique(cfg$data$indices$index)
  cfg <- suppressMessages(vary(cfg, "catchability", idx[1], by_seasons()))
  out <- suppressMessages(suppressWarnings(.opal_adapter(cfg)))
  cpue <- out$data$cpue_data
  expect_identical(nrow(cpue), nrow(src$data$cpue_data))
  expect_equal(cpue$year, 1952 + (cpue$ts - 1) %/% 4)
  key <- paste(src$data$cpue_data$ts, src$data$cpue_data$month)
  expect_setequal(paste(cpue$ts, cpue$month), key)
})

test_that("random effects on some elements of a 0.2.0 parameter are rejected", {
  cfg <- legacy_config("opakapaka")
  rd <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$random[rd[1]] <- TRUE
  expect_error(suppressMessages(.opal_adapter(cfg)), class = "opal_stage_random_effects")
  cfg$parameters$random[rd] <- TRUE
  expect_identical(suppressMessages(.opal_adapter(cfg))$random, "rdev_y")
})

test_that("a random flag on a fixed row only is ignored, and the bounds stay (#242 review 3, N3; Gemini B1)", {
  cfg <- legacy_config("opakapaka")
  rd <- which(cfg$parameters$parameter == "recruitment_deviation")
  expect_true(all(cfg$parameters$estimate[rd]))
  cfg$parameters$estimate[rd[1]] <- FALSE
  cfg$parameters$random[rd[1]] <- TRUE
  out <- suppressMessages(suppressWarnings(.opal_adapter(cfg)))
  expect_false("rdev_y" %in% out$random)
  # A non-default bound makes the adapter return bounds: they cover every
  # fixed-effect element, rdev_y included, and the model builds.
  b0 <- which(cfg$parameters$parameter == "B0")
  cfg$parameters$lower[b0[1]] <- cfg$parameters$lower[b0[1]] + 0.5
  out <- suppressMessages(suppressWarnings(.opal_adapter(cfg)))
  expect_false("rdev_y" %in% out$random)
  expect_false(is.null(out$bounds))
  built <- suppressMessages(suppressWarnings(opal_build(opal_obj(
    out$data, out$parameters, out$map, out$random, out$bounds))))
  expect_s3_class(built, "opal_obj")
  expect_gt(length(built$bounds$lower), 100L)
})

test_that("parameter_values(phase = ) says when the phases table replaces it", {
  src <- legacy_sources()$opakapaka
  cfg <- opal_from_legacy(src$data, src$calendar, src$parameters, src$map,
                          phases = list(list(rdev_y = FALSE), list()))
  expect_message(parameter_values(cfg, "B0", phase = 2L), class = "opal_verb_phase_table")
  expect_no_message(parameter_values(legacy_config("opakapaka"), "B0", phase = 2L))
})

# Copilot review of PR 287 ------------------------------------------------------------------

test_that("an import keeps index numbering and row order of unsorted cpue_data", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  cpue <- d$cpue_data
  o <- c(rev(which(cpue$index == 2)), rev(which(cpue$index == 1)))
  d$cpue_data <- cpue[o, ]
  p <- src$parameters
  p$cpue_creep <- c(0.01, -0.02)
  cfg <- opal_from_legacy(d, src$calendar, p, src$map)
  out <- .opal_adapter(cfg)
  expect_identical(out$data, d)
  direct <- legacy_objective(list(data = d, parameters = p, map = src$map))
  expect_identical(legacy_objective(out)$fn(), direct$fn())
  # After an edit of the parameters, the series keep their values.
  b0 <- cfg$parameters$parameter == "B0"
  cfg$parameters$init[b0] <- cfg$parameters$init[b0] * (1 + 1e-12)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$data$cpue_data, d$cpue_data)
  expect_identical(out$parameters$log_cpue_q, p$log_cpue_q)
  expect_identical(out$parameters$cpue_creep, p$cpue_creep)
})

test_that("bounds exclude random effects (import and adapter)", {
  src <- legacy_sources()$opakapaka
  obj <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, src$data), src$parameters,
                                          map = src$map, random = "rdev_y", silent = TRUE))
  bounds <- get_bounds(obj, src$parameters)[c("lower", "upper")]
  bounds$upper[1] <- 20
  cfg <- opal_from_legacy(src$data, src$calendar, src$parameters, src$map, bounds = bounds,
                          random = "rdev_y")
  expect_identical(.opal_adapter(cfg)$bounds, bounds)
  cfg$legacy <- NULL
  out <- suppressWarnings(.opal_adapter(cfg))
  expect_length(out$bounds$lower, length(obj$par))
  expect_setequal(out$bounds$upper, bounds$upper)
})

test_that("a per-index value recycled from one stays one element", {
  src <- legacy_sources()$opakapaka
  p <- src$parameters
  p$log_cpue_q <- p$log_cpue_q[1]
  d <- src$data
  d$priors$log_cpue_q$par1 <- p$log_cpue_q
  cfg <- opal_from_legacy(d, src$calendar, p, src$map)
  q <- cfg$parameters[cfg$parameters$parameter == "catchability", ]
  expect_identical(nrow(q), 2L)
  expect_identical(length(unique(q$share)), 1L)
  expect_false(anyNA(q$share))
  expect_identical(.opal_adapter(cfg)$parameters, p)
  b0 <- cfg$parameters$parameter == "B0"
  cfg$parameters$init[b0] <- cfg$parameters$init[b0] * (1 + 1e-12)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$parameters$log_cpue_q, p$log_cpue_q)
  expect_null(out$map$log_cpue_q)
  direct <- legacy_objective(list(data = d, parameters = out$parameters, map = out$map))
  expect_identical(legacy_objective(out)$fn(), direct$fn())
  # init_from() writes a recycled value to every index.
  start <- src$parameters
  start$log_cpue_q <- -1
  q <- init_from(legacy_config("opakapaka"), start)$parameters
  expect_identical(q$init[q$parameter == "catchability"], rep(exp(-1), 2))
})

test_that("spawning output other than the legacy one is rejected", {
  cfg <- suppressMessages(spawning(legacy_config("opakapaka"), output = "mature_biomass"))
  expect_error(.opal_adapter(cfg), class = "opal_stage_spawning")
})

test_that("a phase on an estimated element without a share label is kept", {
  cfg <- suppressMessages(parameter_values(legacy_config("opakapaka"), "B0", phase = 2L))
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$phases$log_B0, 2L)
})

test_that("biology vectors come from the version version_map selects", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  m <- cfg$parameters[cfg$parameters$parameter == "natural_mortality", ]
  m$version <- "unused"
  m$init <- m$init * 2
  cfg$parameters <- rbind(cfg$parameters, m)
  v <- cfg$versions[cfg$versions$quantity == "natural_mortality", ]
  v$version <- "unused"
  cfg$versions <- rbind(cfg$versions, v)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$data$M, src$data$M)
})

test_that("a model without index observations runs through the adapter", {
  cfg <- legacy_config("opakapaka")
  cfg$legacy <- NULL
  cfg$data <- opal_data(fleets = cfg$data$fleets, catch = cfg$data$catch,
                        compositions = cfg$data$compositions)
  cfg$timing <- cfg$timing[cfg$timing$process != "index", ]
  # The series' catchability and likelihood rows left in place, then removed.
  out <- suppressWarnings(.opal_adapter(cfg))
  expect_identical(nrow(out$data$cpue_data), 0L)
  expect_identical(out$data$cpue_switch, 0)
  expect_null(out$parameters$log_cpue_q)
  expect_true(is.finite(legacy_objective(out)$fn()))
  cfg$versions <- cfg$versions[cfg$versions$quantity != "catchability", ]
  cfg$version_map <- cfg$version_map[cfg$version_map$quantity != "catchability", ]
  cfg$parameters <- cfg$parameters[!(cfg$parameters$quantity %in%
                                       c("catchability", "index_observation")), ]
  cfg$likelihood <- cfg$likelihood[cfg$likelihood$component != "index", ]
  out <- suppressWarnings(.opal_adapter(cfg))
  expect_identical(out$data$cpue_switch, 0)
  expect_true(is.finite(legacy_objective(out)$fn()))
})

test_that("unused scalar likelihood terms get weight 0", {
  cfg <- legacy_config("opakapaka")
  for (component in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    edited <- suppressMessages(weights(cfg, component, use = FALSE))
    out <- suppressMessages(.opal_adapter(edited))
    name <- c(recruitment = "rec", initial_recruitment = "init_rec", prior = "prior",
              penalty = "penalty")[[component]]
    expect_identical(out$data$lambdas[[name]], 0, label = component)
  }
})

test_that("a composition cap on some fleets only is rejected", {
  cfg <- legacy_config("opakapaka")
  lf <- which(cfg$likelihood$component == "length_composition")
  cfg$likelihood$n_cap[lf[1]] <- 100
  expect_error(suppressMessages(.opal_adapter(cfg)), class = "opal_setup_likelihood")
  cfg$likelihood$n_cap[lf] <- 100
  out <- suppressMessages(.opal_adapter(cfg))
  expect_lte(max(out$data$lf_n), 100)
})

# Review of the Copilot fixes -----------------------------------------------------------------

test_that("a recycled value written as one value has one phase entry", {
  src <- legacy_sources()$opakapaka
  p <- src$parameters
  p$log_cpue_q <- p$log_cpue_q[1]
  d <- src$data
  d$priors$log_cpue_q$par1 <- p$log_cpue_q
  phases <- list(list(log_cpue_q = FALSE, rdev_y = FALSE), list())
  cfg <- opal_from_legacy(d, src$calendar, p, src$map, phases = phases)
  expect_identical(.opal_adapter(cfg)$phases, phases)
  b0 <- cfg$parameters$parameter == "B0"
  cfg$parameters$init[b0] <- cfg$parameters$init[b0] * (1 + 1e-12)
  out <- suppressMessages(.opal_adapter(cfg))
  expect_length(out$phases[[1]]$log_cpue_q, 1L)
  expect_no_error(.opal_obj_phases(out$phases, out$parameters, out$map, out$random))
})

test_that("edited index values keep an unsorted source's row order", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  cpue <- d$cpue_data
  d$cpue_data <- cpue[c(rev(which(cpue$index == 2)), rev(which(cpue$index == 1))), ]
  p <- src$parameters
  p$cpue_creep <- c(0.01, -0.02)
  cfg <- opal_from_legacy(d, src$calendar, p, src$map)
  k <- which(cfg$data$indices$index == "index_2")[1]
  cfg$data$indices$value[k] <- cfg$data$indices$value[k] * 1.01
  out <- suppressMessages(.opal_adapter(cfg))
  edited <- d
  j <- which(edited$cpue_data$index == 2 &
               edited$cpue_data$ts == out$data$cpue_data$ts[out$data$cpue_data$value !=
                                                              d$cpue_data$value])
  expect_length(j, 1L)
  edited$cpue_data$value[j] <- edited$cpue_data$value[j] * 1.01
  expect_identical(out$data$cpue_data, edited$cpue_data)
  direct <- legacy_objective(list(data = edited, parameters = p, map = src$map))
  expect_identical(legacy_objective(out)$fn(), direct$fn())
})

test_that("an edited row of a recycled value keeps one start and one prior", {
  src <- legacy_sources()$opakapaka
  p <- src$parameters
  p$log_cpue_q <- p$log_cpue_q[1]
  d <- src$data
  d$priors$log_cpue_q$par1 <- p$log_cpue_q
  cfg <- opal_from_legacy(d, src$calendar, p, src$map)
  q <- which(cfg$parameters$parameter == "catchability")
  cfg$parameters$init[q[2]] <- cfg$parameters$init[q[2]] * 1.1
  out <- suppressMessages(.opal_adapter(cfg))
  expect_identical(out$parameters$log_cpue_q, p$log_cpue_q)
  expect_length(out$data$priors$log_cpue_q$par1, 1L)
})

test_that("bounds on a random effect say they are not used", {
  cfg <- legacy_config("opakapaka")
  rd <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$random[rd] <- TRUE
  expect_no_message(.opal_adapter(cfg), class = "opal_setup_legacy_random_bounds")
  cfg$parameters$lower[rd] <- -3
  expect_message(.opal_adapter(cfg), class = "opal_setup_legacy_random_bounds")
})

# Selectivity in natural units on import (#337; CONFIG-SPEC 5.12a) ------------------------

test_that("config_selectivity_clamped: sentinels beyond the natural range are set to its limit", {
  src <- legacy_sources()$opakapaka
  pars <- src$parameters
  # fleet_3 is the double normal: slot 3 (a log slot) and slot 5 (a logit slot).
  pars$par_sel[3, 3] <- -999
  pars$par_sel[3, 5] <- -999
  expect_message(
    cfg <- opal_from_legacy(src$data, src$calendar, pars, src$map),
    class = "opal_config_selectivity_clamped")
  p <- cfg$parameters
  p <- p[p$parameter == "selectivity" & p$version == "fleet_3", ]
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  expect_equal(p$init[3], .opal_sel_to_natural(-700, "dnwidth", grid$mu, grid$s))
  expect_equal(p$init[5], plogis(-700))
  # A prior centred on the sentinel (as get_priors() keeps one) is centred on the limit.
  expect_true(all(p$prior_par1[c(3, 5)] > 0))
  # The legacy record keeps the exact engine values: unedited import is exact.
  expect_identical(setup_quiet(cfg)$inputs$parameters$par_sel[3, c(3, 5)], c(-999, -999))
  # A row the user edits is recomputed from the table: the limit.
  edited <- parameter_values(cfg, "selectivity", version = "fleet_3", slot = "peak", init = 100)
  out <- setup_quiet(edited)$inputs$parameters$par_sel[3, c(3, 5)]
  expect_equal(out, c(-700, -700), tolerance = 1e-9)
})

test_that("init_from() writes natural values, clamps init only and reproduces the objective", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  # The bundled start: natural values that convert back to the engine's.
  cfg2 <- init_from(cfg, src$parameters)
  expect_identical(cfg2$parameters, cfg$parameters)
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  p <- cfg2$parameters[cfg2$parameters$parameter == "selectivity", ]
  ctx <- .opal_sel_context(cfg2, p)
  engine <- .opal_sel_to_engine(p$init, ctx$kind, ctx$mu, ctx$s)
  fleets <- cfg$data$fleets$fleet
  for (f in seq_along(fleets)) {
    j <- p$version == fleets[f]
    expect_equal(engine[j][order(p$index[j])], unname(src$parameters$par_sel[f, ]),
                 tolerance = 1e-13)
  }
  # A sentinel in a fit: init only is clamped, with the message without the record clause.
  start <- src$parameters
  start$par_sel[3, 3] <- -999
  m <- NULL
  withCallingHandlers(init_from(cfg, start, fixed = "replace"), opal_config_selectivity_clamped = function(c) {
    m <<- conditionMessage(c)
    invokeRestart("muffleMessage")
  })
  expect_match(m, "set to its limit", fixed = TRUE)
  expect_no_match(m, "legacy record", fixed = TRUE)
})

test_that("init_from() on bundled 0.2.0 fits reproduces their objective from the tables", {
  skip_on_cran()
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  # opakapaka: the stored quickstart fit.
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  example <- opaka_quickstart_inputs()
  cfg <- quiet(opal_from_legacy(example$data, list(first_year = 1949, dt = 1),
                                example$parameters, example$map))
  cfg <- init_from(cfg, fit)
  cfg$legacy <- NULL   # recomputed from the natural-unit tables
  obj <- suppressWarnings(opal_rtmb(opal_obj(quiet(opal_setup(cfg)))))
  expect_equal(obj$fn(obj$par), fit$fit$opt$objective, tolerance = 1e-13)
})

test_that("init_from() on the io_yft fit C2 reproduces its objective from the tables (extended)", {
  skip_on_cran()
  skip_unless_extended()
  quiet <- function(expr) suppressMessages(suppressWarnings(expr))
  # io_yft: fit C2 of the cross-model article (objective 14406.5847983).
  cache <- readRDS(system.file("extdata", "io_yft_new_interface_cache.rds", package = "opal"))
  cfg <- legacy_config("io_yft")
  cfg <- init_from(cfg, cache$c2$parameters)
  cfg$legacy <- NULL
  obj <- suppressWarnings(opal_rtmb(opal_obj(quiet(opal_setup(cfg)))))
  expect_equal(obj$fn(obj$par), cache$c2$objective, tolerance = 1e-13)
})

# Review fixes of #337 step (b) ------------------------------------------------------------

test_that("a legacy list whose len_mid is not the uniform grid is not imported (S4)", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  mids <- d$len_bin_start + (seq_len(d$n_len) - 0.5) * d$len_bin_width
  d$len_mid <- mids
  expect_no_error(suppressMessages(suppressWarnings(
    opal_from_legacy(d, src$calendar, src$parameters, src$map))))
  d$len_mid[d$n_len] <- d$len_mid[d$n_len] + 3
  expect_error(opal_from_legacy(d, src$calendar, src$parameters, src$map),
               class = "opal_legacy_not_imported", regexp = "uniform grid")
})

test_that("config_selectivity_clamped reports the objective change of an off-centre prior (S6)", {
  src <- legacy_sources()$opakapaka
  pars <- src$parameters
  pars$par_sel[3, 5] <- -999   # fleet_3 start, fixed; the prior stays normal(0, 2)
  m <- NULL
  cfg <- withCallingHandlers(
    opal_from_legacy(src$data, src$calendar, pars, src$map),
    opal_config_selectivity_clamped = function(c) {
      m <<- conditionMessage(c)
      invokeRestart("muffleMessage")
    })
  expect_match(m, "prior is not centred on the sentinel", fixed = TRUE)
  claimed <- as.numeric(sub(".*objective changes by (-?[0-9.e+]+)\\..*", "\\1", m))
  obj <- function(x) suppressWarnings(opal_rtmb(opal_obj(setup_quiet(x))))
  before <- obj(cfg)
  edited <- cfg
  edited$parameters$origin[1] <- "user"   # any edit: the record no longer applies
  after <- obj(edited)
  expect_equal(after$fn(after$par) - before$fn(before$par), claimed, tolerance = 1e-3)
})

test_that("init_from() clamps a logit slot beyond the range and says so (S7)", {
  src <- legacy_sources()$opakapaka
  cfg <- legacy_config("opakapaka")
  start <- src$parameters
  start$par_sel[3, 5] <- 20
  m <- NULL
  out <- withCallingHandlers(init_from(cfg, start, fixed = "replace"), opal_config_selectivity_clamped = function(c) {
    m <<- conditionMessage(c)
    invokeRestart("muffleMessage")
  })
  p <- out$parameters
  expect_equal(p$init[p$parameter == "selectivity" & p$version == "fleet_3" & p$index == 5L],
               plogis(15))
  expect_match(m, "1 selectivity slot of 'fleet_3' lies beyond", fixed = TRUE)
})

# Gemini review fixes of #337 step (b) ------------------------------------------------------

clamp_objective_change <- function(lambdas) {
  src <- legacy_sources()$opakapaka
  d <- src$data
  d$lambdas <- lambdas
  pars <- src$parameters
  pars$par_sel[3, 5] <- -999   # fleet_3 start: fixed, prior normal(0, 2)
  m <- NULL
  cfg <- withCallingHandlers(
    opal_from_legacy(d, src$calendar, pars, src$map),
    opal_config_selectivity_clamped = function(c) {
      m <<- conditionMessage(c)
      invokeRestart("muffleMessage")
    })
  obj <- function(x) suppressWarnings(opal_rtmb(opal_obj(setup_quiet(x))))
  before <- obj(cfg)
  edited <- cfg
  edited$parameters$origin[1] <- "user"
  after <- obj(edited)
  list(message = m, measured = after$fn(after$par) - before$fn(before$par))
}

test_that("the clamp message's objective change includes lambdas$prior and prior_mapped_only (S2)", {
  weighted <- clamp_objective_change(list(prior = 2))
  claimed <- as.numeric(sub(".*objective changes by (-?[0-9.e+]+)\\..*", "\\1", weighted$message))
  expect_equal(claimed, weighted$measured, tolerance = 1e-3)
  # Under prior_mapped_only the fixed slot's prior does not count: no change is claimed.
  mapped <- clamp_objective_change(list(prior = 1, prior_mapped_only = TRUE))
  expect_no_match(mapped$message, "objective changes", fixed = TRUE)
  expect_equal(mapped$measured, 0, tolerance = 1e-6)
})

test_that("a len_mid without the length-bin fields is a classed error (N1)", {
  src <- legacy_sources()$opakapaka
  d <- src$data
  d$len_mid <- d$len_bin_start + (seq_len(d$n_len) - 0.5) * d$len_bin_width
  d$len_bin_start <- NULL
  expect_error(opal_from_legacy(d, src$calendar, src$parameters, src$map),
               class = "opal_legacy_not_imported", regexp = "len_bin_start")
})

test_that("a prior centred on the sentinel claims no objective change (FG3: S2c)", {
  src <- legacy_sources()$opakapaka
  pars <- src$parameters
  pars$par_sel[3, 5] <- -999
  d <- src$data
  pr <- d$priors$par_sel
  pr$par1 <- matrix(rep_len(pr$par1, length(pars$par_sel)), nrow(pars$par_sel))
  pr$par1[3, 5] <- -999   # as get_priors() centres a sentinel on itself
  d$priors$par_sel <- pr
  m <- NULL
  cfg <- withCallingHandlers(
    opal_from_legacy(d, src$calendar, pars, src$map),
    opal_config_selectivity_clamped = function(c) {
      m <<- conditionMessage(c)
      invokeRestart("muffleMessage")
    })
  expect_no_match(m, "objective changes", fixed = TRUE)
  obj <- function(x) suppressWarnings(opal_rtmb(opal_obj(setup_quiet(x))))
  before <- obj(cfg)
  edited <- cfg
  edited$parameters$origin[1] <- "user"
  after <- obj(edited)
  expect_equal(after$fn(after$par), before$fn(before$par), tolerance = 1e-9)
})

test_that("row names do not count as a change since import, a changed value does", {
  recomputed <- function(cfg) {
    note <- NULL
    out <- withCallingHandlers(suppressWarnings(.opal_adapter(cfg)),
                               opal_setup_legacy_recomputed = function(m) {
                                 note <<- conditionMessage(m)
                                 invokeRestart("muffleMessage")
                               })
    list(note = note, out = out)
  }
  rename <- function(table) {
    if (is.data.frame(table) && nrow(table)) rownames(table) <- paste0("r", seq_len(nrow(table)))
    table
  }
  # wcpo_bet has a missing-catch code, which only the record gives back.
  src <- legacy_sources()$wcpo_bet
  src$data$lambdas <- list(cpue = 1)
  cfg <- opal_from_legacy(src$data, src$calendar, src$parameters, src$map)
  source <- recomputed(cfg)
  expect_null(source$note)
  renamed <- cfg
  for (table in setdiff(names(cfg), c("data", "calendar", "legacy"))) {
    renamed[[table]] <- rename(cfg[[table]])
  }
  expect_identical(attr(renamed$parameters, "row.names")[1L], "r1")
  after <- recomputed(renamed)
  expect_null(after$note)
  expect_identical(after$out, source$out)
  hashes <- list(.opal_legacy_hash_values, .opal_legacy_hash_derived, .opal_legacy_hash_catch,
                 .opal_legacy_hash_cpue, .opal_legacy_hash_weights)
  # The data tables too, although opal_setup() accepts them only as opal_data() stores them.
  renamed$data[] <- lapply(cfg$data, rename)
  for (hash in hashes) expect_identical(hash(renamed), hash(cfg))

  # A changed value, or a changed row order, is a change.
  value <- cfg
  i <- which(value$parameters$quantity == "length_weight")[1L]
  value$parameters$init[i] <- value$parameters$init[i] * 1.01
  expect_match(recomputed(value)$note, "Parameters and compositions changed since import")
  # (wcpo_bet's data have no compositions.)
  count <- legacy_config("opakapaka")
  count$data$compositions$count[1L] <- count$data$compositions$count[1L] + 1
  expect_match(recomputed(count)$note, "Compositions changed since import")
  order <- cfg
  order$data$catch <- order$data$catch[rev(seq_len(nrow(order$data$catch))), ]
  expect_false(identical(.opal_legacy_hash_catch(order), .opal_legacy_hash_catch(cfg)))
  weight <- cfg
  weight$likelihood$lambda[1L] <- 0.5
  expect_false(identical(.opal_legacy_hash_weights(weight), .opal_legacy_hash_weights(cfg)))

  # Records of development versions before 0.2.4 hold hashes with row names.
  old <- cfg
  old$legacy$values$hash <- .opal_legacy_hash_values(cfg, row_names = TRUE)
  old$legacy$derived$hash <- .opal_legacy_hash_derived(cfg, row_names = TRUE)
  expect_false(identical(old$legacy$derived$hash, cfg$legacy$derived$hash))
  expect_null(recomputed(old)$note)
})

test_that("adding initial_bias_adjustment rows at 0 keeps an import's objective (#358)", {
  # Dirichlet-multinomial: its integer counts change when the compositions are
  # recomputed (CONFIG-SPEC 8.5).
  src <- legacy_sources()$io_yft
  src$data$lf_switch <- 3L
  src$map$init_rdev_a <- factor(seq_along(src$parameters$init_rdev_a))
  cfg <- suppressWarnings(opal_from_legacy(src$data, src$calendar, src$parameters, src$map))
  rows <- initial_state(cfg, deviations = TRUE)$parameters
  rows <- rows[rows$parameter == "initial_bias_adjustment", ]
  added <- cfg
  added$parameters <- rbind(cfg$parameters, rows)
  added <- parameter_values(added, "initial_bias_adjustment", init = rep(0, src$data$n_age))
  out <- suppressMessages(.opal_adapter(added))
  expect_identical(out$data$init_bias_adj_a, rep(0, src$data$n_age))
  fields <- grep("^lf_", names(src$data), value = TRUE)
  expect_identical(out$data[fields], src$data[fields])
  # The value without the vector, which means 0.
  expect_equal(legacy_objective(out)$fn(), 35078.4448993, tolerance = 1e-10)
})
