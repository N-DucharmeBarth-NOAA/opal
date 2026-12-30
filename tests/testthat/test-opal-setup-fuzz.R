# Fuzz (property) test for opal_setup() (#243).
#
# Start from valid configurations (the four bundled models through
# opal_from_legacy(), the default preset on io_yft_obs, and a small model with
# weight compositions, set up for the new engine), apply ONE random edit to one
# table, and check the property:
#
#   opal_setup(cfg) either signals a condition inheriting from
#   "opal_setup_errors" or from an opal_* classed error, or returns a setup
#   from which opal_obj(setup) builds with a finite objective and gradient
#   (and the catch passed to the engine is the catch of the data).
#
# Anything else is a finding: an unclassed error, a NaN/Inf, an opal_obj()
# error after setup passed, silent loss of catch, or setup's safety net (an
# ordinary R error after classed problems, reported as "A later check ...").
#
# The cases are fixed (set.seed(fuzz_seed), `fuzz_n_cases`), and each carries a
# description naming the model, table, row, column and edit.
#
# Random single edits rarely reach the classes of invalid input of issue #316,
# so `fuzz_targeted` has an edit for each: each is applied alone, and in fixed
# pairs, to opakapaka (legacy preset) and to a small configuration built with
# the verbs (default preset), with the same property; an edit alone gives no
# more problems than `fuzz_max_problems` says, each with an id that
# `fuzz_expected_ids` allows, and pairs of the harmless edits build. The edits
# alone are also applied to the model with weight compositions.
#
# Known failures: cases that fail today are listed in `fuzz_known_failures`
# (id -> reason) and are skipped with that reason, never weakened. Remove an
# entry when its fix lands. `OPAL_FUZZ_ALL=true` runs the known ones too, and
# `OPAL_FUZZ_RDS=<file>` saves every case's result (for the findings report).

# Exploratory runs may override these (OPAL_FUZZ_N, OPAL_FUZZ_SEED); the known
# failures below and the pinned cases belong to the defaults.
fuzz_n_cases <- as.integer(Sys.getenv("OPAL_FUZZ_N", "240"))
fuzz_seed <- as.integer(Sys.getenv("OPAL_FUZZ_SEED", "243"))
fuzz_defaults <- fuzz_n_cases == 240L && fuzz_seed == 243L
fuzz_models <- c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft", "io_yft_obs", "weights")
# opakapaka is cheap (about 0.2 s a case); the larger models take 1-3 s a
# case, and their objectives 20 s to build, so they get few cases and each
# builds at most `fuzz_big_builds` objectives per run (all of them when
# OPAL_FUZZ_ALL=true).
fuzz_model_weights <- c(opal_baseline = 0.02, opakapaka = 0.86, wcpo_bet = 0.01,
                        io_yft = 0.01, io_yft_obs = 0.02, weights = 0.08)
fuzz_big_builds <- 0L
fuzz_tables <- c("timing", "versions", "version_map", "recruitment", "spawning",
                 "parameters", "likelihood", "outputs", "partitions", "phases", "settings",
                 "partition_groups")
fuzz_table_weights <- c(timing = 2, versions = 1, version_map = 1.5, recruitment = 0.5,
                        spawning = 0.5, parameters = 4, likelihood = 2, outputs = 0.5,
                        partitions = 0.3, phases = 0.3, settings = 1, partition_groups = 0.3)
fuzz_kinds <- c("drop_row", "na_cell", "negate", "zero", "out_of_range", "dup_row",
                "unknown_key", "flip", "swap_transform", "fraction", "drop_all",
                "wrong_option", "wrong_type")

# Known failures: case id -> reason (filled from the run on 37cc2b9; see
# orchestration/opal-milestone-1/prs/243-setup/fuzz-findings.md). Empty: the
# eight found there (G1-G6: F026, P01-P07) are fixed by the Copilot round of
# PR 313 (C2, C3, C13, C19) and now end in classed errors.
fuzz_known_failures <- stats::setNames(character(), character())

# A default-preset model built with the verbs: two fleets, two indices, split
# catch, a double normal, initial F, a second phase.
fuzz_verbs_config <- function() {
  years <- 2001:2004
  edges <- seq(10, 100, by = 10)
  comps <- expand.grid(bin = 1:9, year = years, fleet = c("a", "b"), stringsAsFactors = FALSE)
  index <- data.frame(index = rep(c("cpue", "survey"), each = 4L), fleet = rep(c("a", "b"), each = 4L),
                      year = years, season = 1L, value = seq(1.2, 0.8, length.out = 8L),
                      sd_log = 0.2)
  data <- opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(c("a", "b"), each = 4L), year = years, season = 1L,
                       value = 100, units = "t"),
    indices = index,
    compositions = data.frame(fleet = comps$fleet, type = "length", year = comps$year,
                              season = 1L, bin_lower = edges[comps$bin],
                              bin_upper = edges[comps$bin + 1L],
                              count = c(1, 4, 9, 16, 20, 14, 8, 3, 1)[comps$bin]),
    seasons = data.frame(season = 1L, month = 1:6))
  bio <- biology(natural_mortality = 0.2, growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 1.5),
                 growth_cv = c(0.1, 0.12), maturity = c(age_50 = 2, age_95 = 4), fecundity = 1,
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 6)
  cfg <- opal_config(data, dt = 0.25, catch_method = "harvest_rate", biology = bio)
  cfg <- form(cfg, "selectivity_length", "b", "double_normal")
  cfg <- initial_state(cfg, initial_f = c(a = 0.1, b = 0.1))
  pt <- cfg$parameters
  k <- which(pt$parameter %in% c("B0", "recruitment_deviation"))
  cfg$phases <- .opal_data_frame(c(
    list(phase = ifelse(pt$parameter[k] == "B0", 1L, 2L)),
    pt[k, c("quantity", "parameter", "version", "target", "group", "index")],
    list(free = rep(TRUE, length(k)))), length(k))
  cfg
}

# Length and weight compositions of one fleet, default preset: only the new engine
# builds it.
fuzz_weights_config <- function() {
  data <- engine_data()
  weight <- expand.grid(bin = 1:4, year = 2001:2005, stringsAsFactors = FALSE)
  edges <- c(0, 1, 2, 4, 12)
  weight <- data.frame(fleet = "a", type = "weight", year = weight$year, month = NA_integer_,
                       bin_lower = edges[weight$bin], bin_upper = edges[weight$bin + 1L],
                       count = 5)
  data <- opal_data(fleets = data$fleets, catch = data$catch, indices = data$indices,
                    compositions = rbind(data$compositions[names(weight)], weight))
  engine_config(data = data)
}

fuzz_engine <- function(model) if (model == "weights") "event_walk" else "0.2.0"

fuzz_base_config <- function(model) {
  key <- paste0("fuzz_cfg_", model)
  if (is.null(.opal_test_cache[[key]])) {
    .opal_test_cache[[key]] <- if (model == "weights") {
      suppressMessages(suppressWarnings(fuzz_weights_config()))
    } else if (model == "verbs") {
      suppressMessages(suppressWarnings(fuzz_verbs_config()))
    } else if (model == "io_yft_obs") {
      bio <- biology(natural_mortality = 0.8, growth = c(Linf = 170, k = 0.3, t0 = -0.5),
                     growth_cv = 0.1, maturity = c(length_50 = 100, length_95 = 130),
                     length_weight = c(a = 2e-5, b = 3), steepness = 0.8)
      suppressMessages(suppressWarnings(
        opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate", biology = bio)))
    } else {
      setup_legacy_config(model)
    }
  }
  .opal_test_cache[[key]]
}

fuzz_row_label <- function(tb, r) {
  nm <- names(tb)
  keep <- intersect(nm, c("quantity", "process", "component", "partition", "parameter",
                          "version", "target", "group", "pool", "step", "year", "index",
                          "phase"))
  paste(vapply(keep, function(k) paste0(k, "=", format(tb[[k]][r])), ""), collapse = ",")
}

# Build one edit for a configuration: a list(table, kind, row, col, value, desc),
# or NULL if the draw is not applicable (the caller redraws).
fuzz_draw_edit <- function(cfg, table, kind) {
  tb <- cfg[[table]]
  if (!is.data.frame(tb) || nrow(tb) == 0L) return(NULL)
  r <- sample.int(nrow(tb), 1L)
  nm <- setdiff(names(tb), "origin")
  num <- nm[vapply(nm, function(k) is.numeric(tb[[k]]), TRUE)]
  chr <- intersect(nm, c("version", "target", "group", "parameter", "quantity", "component",
                         "pool", "partition", "process"))
  chr <- chr[vapply(chr, function(k) is.character(tb[[k]]), TRUE)]
  mk <- function(col = NA_character_, value = NA, what = kind) {
    list(table = table, kind = kind, row = r, col = col, value = value,
         desc = sprintf("%s row %d [%s] column %s: %s", table, r, fuzz_row_label(tb, r),
                        if (is.na(col)) "-" else col, what))
  }
  pick <- function(x) if (length(x)) x[sample.int(length(x), 1L)] else NULL
  # A setting's value is a list column: its numbers are edited like a number column.
  if (table == "settings" && is.numeric(tb$value[[r]]) && kind %in% c("negate", "zero")) {
    return(mk("value", list(if (kind == "zero") 0 else -tb$value[[r]]), paste(kind, "the value")))
  }
  switch(kind,
    drop_row = mk(what = "drop the row"),
    dup_row = mk(what = "duplicate the row"),
    drop_all = {
      # Every row of the same quantity and parameter, component, process and
      # target, or quantity: a required input or series left out entirely.
      key <- switch(table, parameters = c("quantity", "parameter"),
                    likelihood = "component", timing = c("process", "target"),
                    versions = "quantity", version_map = "quantity", NULL)
      if (is.null(key)) return(NULL)
      same <- rep(TRUE, nrow(tb))
      for (k in key) same <- same & (tb[[k]] == tb[[k]][r])
      e <- mk(what = sprintf("drop all %d rows with the same %s", sum(same),
                             paste(key, collapse = "/")))
      e$rows <- which(same)
      e
    },
    na_cell = {
      col <- pick(nm); if (is.null(col)) return(NULL)
      mk(col, NA, "set the cell to NA")
    },
    negate = {
      col <- pick(num[!is.na(vapply(num, function(k) tb[[k]][r], 0))])
      if (is.null(col)) return(NULL)
      mk(col, -tb[[col]][r], sprintf("negate %s", format(tb[[col]][r])))
    },
    zero = {
      col <- pick(num[!is.na(vapply(num, function(k) tb[[k]][r], 0))])
      if (is.null(col)) return(NULL)
      mk(col, 0, sprintf("set %s to zero", format(tb[[col]][r])))
    },
    out_of_range = {
      cand <- list(timing = list(step = c(9999L, -3L), month = c(13L, 0L), year = c(99999L, -5L),
                                 fraction = c(1.5, -0.2, 1), fraction_end = c(Inf, 0, 1.5), season = 99L),
                   version_map = list(step = c(9999L, 0L), month = c(13L, 0L)),
                   parameters = list(phase = c(0L, -1L, 99L), index = c(9999L, 0L, 2L),
                                     lower = 1e9, upper = -1e9),
                   recruitment = list(delay = c(-1L, 999L), fraction = c(-1, 2)),
                   likelihood = list(lambda = -1, n_cap = -5, min_size = 1e9, max_size = -1,
                                     var_adjust = -1),
                   outputs = list(age_lower = 999, age_upper = -1),
                   phases = list(phase = c(0L, -1L), index = 9999L),
                   spawning = list(share = c(1.5, -1)),
                   partitions = list())[[table]]
      cand <- cand[intersect(names(cand), nm)]
      if (!length(cand)) return(NULL)
      col <- pick(names(cand)); v <- cand[[col]]
      v <- v[sample.int(length(v), 1L)]
      mk(col, v, sprintf("out of range value %s", format(v)))
    },
    unknown_key = {
      col <- pick(chr); if (is.null(col)) return(NULL)
      mk(col, "zz_unknown", "change the key to an unknown name")
    },
    wrong_option = {
      col <- pick(intersect(nm, c("form", "deviation", "effect", "basis", "tails",
                                  "distribution", "length_time", "transform", "prior", "sex",
                                  "process", "output", "deviations", "origin")))
      if (table == "settings" && is.character(tb$value[[r]])) col <- "value"
      if (is.null(col)) return(NULL)
      mk(col, if (col == "value") list("zz_option") else "zz_option", "an option that is not one")
    },
    wrong_type = {
      col <- pick(nm); if (is.null(col)) return(NULL)
      x <- tb[[col]]
      value <- if (is.character(x)) factor(x) else if (is.list(x)) {
        x[r] <- list(format(x[[r]]))
        x
      } else as.character(x)
      mk(col, value, sprintf("the column as %s", class(value)[1]))
    },
    flip = {
      col <- pick(intersect(nm, c("estimate", "random", "use", "adreport", "by_partition",
                                  "free")))
      if (is.null(col)) return(NULL)
      mk(col, !tb[[col]][r], sprintf("flip %s", format(tb[[col]][r])))
    },
    swap_transform = {
      if (!"transform" %in% nm) return(NULL)
      cur <- tb$transform[r]
      v <- pick(setdiff(c("log", "identity", "logit", "bogus"), cur))
      mk("transform", v, sprintf("transform %s -> %s", format(cur), v))
    },
    fraction = {
      col <- pick(intersect(nm, c("share", "fraction", "fraction_end", "lambda")))
      if (is.null(col) || !is.numeric(tb[[col]])) return(NULL)
      v <- pick(c(0.5, 0.2, 0.9))
      mk(col, v, sprintf("set to the fraction %s", format(v)))
    })
}

fuzz_apply_edit <- function(cfg, e) {
  tb <- cfg[[e$table]]
  if (e$kind == "drop_all") {
    tb <- tb[-e$rows, , drop = FALSE]
  } else if (e$kind == "drop_row") {
    tb <- tb[-e$row, , drop = FALSE]
  } else if (e$kind == "wrong_type") {
    tb[[e$col]] <- e$value
  } else if (e$kind == "dup_row") {
    tb <- rbind(tb[seq_len(e$row), , drop = FALSE], tb[e$row:nrow(tb), , drop = FALSE])
  } else {
    tb[e$row, e$col] <- e$value
  }
  rownames(tb) <- NULL
  cfg[[e$table]] <- tb
  cfg
}

# Targeted edits (#316) --------------------------------------------------------------

# `value` in `column` of the rows of `table` that match `...`: all of them, or
# the first `n`. NULL when no row matches.
fuzz_set <- function(table, column, value, ..., n = Inf) {
  force(value)
  where <- list(...)
  function(cfg) {
    i <- fuzz_where(cfg[[table]], where, n)
    if (!length(i)) return(NULL)
    cfg[[table]][[column]][i] <- value
    cfg
  }
}
fuzz_drop <- function(table, ..., n = Inf) {
  where <- list(...)
  function(cfg) {
    i <- fuzz_where(cfg[[table]], where, n)
    if (!length(i)) return(NULL)
    cfg[[table]] <- cfg[[table]][-i, , drop = FALSE]
    cfg
  }
}
fuzz_twice <- function(table, ..., n = Inf) {
  where <- list(...)
  function(cfg) {
    i <- fuzz_where(cfg[[table]], where, n)
    if (!length(i)) return(NULL)
    cfg[[table]] <- rbind(cfg[[table]], cfg[[table]][i, , drop = FALSE])
    cfg
  }
}
fuzz_where <- function(tb, where, n) {
  keep <- rep(TRUE, nrow(tb))
  for (k in names(where)) keep <- keep & tb[[k]] %in% where[[k]]
  utils::head(which(keep), n)
}
fuzz_first <- function(table, column, ...) {
  where <- list(...)
  function(cfg) cfg[[table]][[column]][fuzz_where(cfg[[table]], where, 1L)]
}
fuzz_setting <- function(name, value) {
  force(value)
  fuzz_set("settings", "value", list(value), setting = name)
}

# `value` for a setting the calendar is made from, with the calendar made again:
# past the check of the calendar, to the timing rows made for the old one.
fuzz_recalendar <- function(name, value) {
  force(name)
  force(value)
  function(cfg) {
    cfg <- fuzz_setting(name, value)(cfg)
    s <- function(x) cfg$settings$value[[which(cfg$settings$setting == x)]]
    cfg$calendar <- .opal_calendar(s("first_year"), s("last_year"), s("dt"), s("year_start_month"))
    cfg
  }
}
# A column of the rows of `table` that match, times `by`.
fuzz_scaled <- function(table, column, by, ..., n = Inf) {
  force(by)
  where <- list(...)
  function(cfg) {
    i <- fuzz_where(cfg[[table]], where, n)
    if (!length(i)) return(NULL)
    cfg[[table]][[column]][i] <- cfg[[table]][[column]][i] * by
    cfg
  }
}

# `name` replaced by one in Windows-1252 wherever it is a name.
fuzz_rename <- function(x, name) {
  bad <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xe9)))
  if (is.character(x)) {
    x[x %in% name] <- bad
  } else if (is.list(x)) {
    kept <- attributes(x)
    x <- lapply(unclass(x), fuzz_rename, name)
    attributes(x) <- kept
  }
  x
}

# Each observed length bin split in two halves of half the count: the observed bins are then
# narrower than the model's.
fuzz_narrow_bins <- function(cfg) {
  comps <- cfg$data$compositions
  halves <- ifelse(comps$type == "length", 2L, 1L)
  if (all(halves == 1L)) return(NULL)
  # Each half in the place of its bin, so that the rows stay in the stored order.
  out <- comps[rep(seq_len(nrow(comps)), halves), , drop = FALSE]
  second <- sequence(halves) == 2L
  first <- c(second[-1L], FALSE)
  mid <- (out$bin_lower + out$bin_upper) / 2
  out$bin_upper[first] <- mid[first]
  out$bin_lower[second] <- mid[second]
  out$count[first | second] <- out$count[first | second] / 2
  attr(out, "row.names") <- .set_row_names(nrow(out))
  cfg$data$compositions <- out
  cfg
}

# Edits that leave a configuration valid: in pairs they reach an objective.
fuzz_harmless <- list(
  harmless_B0 = fuzz_scaled("parameters", "init", 1.1, parameter = "B0"),
  harmless_steepness = fuzz_scaled("parameters", "init", 0.95, parameter = "steepness"),
  harmless_sigma_r = fuzz_scaled("parameters", "init", 1.1, parameter = "sigma_r"),
  harmless_lambda = fuzz_set("likelihood", "lambda", 0.5, component = "index")
)

fuzz_targeted <- list(
  # Required rows missing.
  no_index_likelihood = fuzz_drop("likelihood", component = "index", n = 1),
  no_comp_likelihood = fuzz_drop("likelihood", component = "length_composition", n = 1),
  no_recruitment_deviation = fuzz_drop("parameters", parameter = "recruitment_deviation"),
  no_fecundity = fuzz_drop("parameters", parameter = "fecundity"),
  no_B0 = fuzz_drop("parameters", parameter = "B0"),
  no_growth_k = fuzz_drop("parameters", parameter = "growth_k"),
  one_index_no_extra_sd = fuzz_drop("parameters", parameter = "index_extra_sd", n = 1),
  one_index_no_hyperstability = fuzz_drop("parameters", parameter = "index_hyperstability", n = 1),
  one_index_no_creep = fuzz_drop("parameters", parameter = "index_creep", n = 1),
  no_index_creep = fuzz_drop("parameters", parameter = "index_creep"),
  no_initial_f = fuzz_drop("parameters", parameter = "initial_f"),
  one_fleet_no_initial_f = fuzz_drop("parameters", parameter = "initial_f", n = 1),
  no_comp_theta = fuzz_drop("parameters", parameter = "length_comp_theta"),
  no_initial_deviation = fuzz_drop("parameters", parameter = "initial_deviation"),
  # Cardinality.
  second_B0 = fuzz_twice("parameters", parameter = "B0"),
  B0_element_2 = fuzz_set("parameters", "index", 2L, parameter = "B0"),
  step_outside = fuzz_set("timing", "step", 9999L, process = "index", n = 1),
  selectivity_slot_outside = fuzz_set("parameters", "index", 99L, parameter = "selectivity", n = 1),
  age_outside = fuzz_set("parameters", "index", 99L, parameter = "initial_deviation", n = 1),
  no_element = fuzz_set("parameters", "index", NA_integer_, parameter = "recruitment_deviation",
                        n = 1),
  # Values the engine cannot use.
  zero_B0 = fuzz_set("parameters", "init", 0, parameter = "B0"),
  negative_sigma_r = fuzz_set("parameters", "init", -0.6, parameter = "sigma_r"),
  negative_extra_sd = fuzz_set("parameters", "init", -1, parameter = "index_extra_sd", n = 1),
  zero_mortality = fuzz_set("parameters", "init", 0, parameter = "natural_mortality"),
  equal_reference_ages = function(cfg) {
    age <- fuzz_first("parameters", "init", parameter = "growth_ref_age_1")(cfg)
    fuzz_set("parameters", "init", age, parameter = "growth_ref_age_2")(cfg)
  },
  richards_zero = function(cfg) {
    cfg <- tryCatch(suppressMessages(form(cfg, "growth", form = "richards")),
                    opal_condition = function(e) NULL)
    if (!is.null(cfg)) fuzz_set("parameters", "init", 0, parameter = "growth_richards_b")(cfg)
  },
  # Timing.
  fraction_NA = fuzz_set("timing", "fraction", NA_real_, process = "index", n = 1),
  fraction_outside = fuzz_set("timing", "fraction", 1.5, process = "catch", n = 1),
  step_NA = fuzz_set("timing", "step", NA_integer_, process = "composition", n = 1),
  stale_year_start = fuzz_setting("year_start_month", 7L),
  stale_dt = fuzz_setting("dt", 0.5),
  stale_steps = fuzz_recalendar("year_start_month", 4L),
  split_shares = fuzz_set("timing", "share", 0.9, process = "catch", n = 1),
  # Flags.
  estimate_data_input = fuzz_set("parameters", "estimate", TRUE, parameter = "natural_mortality"),
  estimate_NA = fuzz_set("parameters", "estimate", NA, parameter = "B0"),
  phase_zero = fuzz_set("parameters", "phase", 0L, parameter = "B0"),
  phase_late = fuzz_set("parameters", "phase", 9L, parameter = "B0"),
  phases_empty_first = function(cfg) {
    if (nrow(cfg$phases)) fuzz_set("phases", "phase", 3L)(cfg) else
      fuzz_set("parameters", "phase", 2L)(cfg)
  },
  phase_free_NA = fuzz_set("phases", "free", NA, n = 1),
  # Missing options, also on rows not used.
  transform_NA = fuzz_set("parameters", "transform", NA_character_, parameter = "B0"),
  tails_NA = fuzz_set("likelihood", "tails", NA_character_, component = "length_composition",
                      n = 1),
  # The gaps of #427: theta rows, second sets of rows, timing keys, length-weight, names.
  one_fleet_no_comp_theta = fuzz_drop("parameters", parameter = "length_comp_theta", n = 1),
  theta_without_target = fuzz_set("parameters", "target", NA_character_,
                                  parameter = "length_comp_theta", n = 1),
  version_on_unversioned = fuzz_set("parameters", "version", "v2",
                                    parameter = "index_extra_sd"),
  second_initial_deviation = function(cfg) {
    rows <- cfg$parameters[cfg$parameters$parameter == "initial_deviation", ]
    if (!nrow(rows)) return(NULL)
    rows$version <- "v2"
    cfg$parameters <- rbind(cfg$parameters, rows)
    cfg
  },
  duplicate_index_timing = fuzz_twice("timing", process = "index", n = 1),
  duplicate_composition_timing = fuzz_twice("timing", process = "composition", n = 1),
  duplicate_catch_timing = fuzz_twice("timing", process = "catch", n = 1),
  zero_length_weight = fuzz_set("parameters", "init", 0, parameter = "length_weight_a"),
  negative_length_weight = fuzz_set("parameters", "init", -3, parameter = "length_weight_b"),
  unreadable_fleet = function(cfg) fuzz_rename(cfg, cfg$data$fleets$fleet[1]),
  unreadable_index = function(cfg) fuzz_rename(cfg, cfg$data$indices$index[1]),
  unreadable_pool = function(cfg) fuzz_rename(cfg, cfg$spawning$pool[1]),
  narrow_bins = fuzz_narrow_bins,
  unused_var_adjust_NA = function(cfg) {
    i <- fuzz_where(cfg$likelihood, list(component = "length_composition"), 1L)
    cfg$likelihood$use[i] <- FALSE
    cfg$likelihood$var_adjust[i] <- NA
    cfg
  },
  unused_add_to_comp_NA = function(cfg) {
    i <- fuzz_where(cfg$likelihood, list(component = "length_composition"), 1L)
    cfg$likelihood$use[i] <- FALSE
    cfg$likelihood$add_to_comp[i] <- NA
    cfg
  },
  # The checks that collect problems (#316): tables, names, keys and bins.
  bad_setting = fuzz_setting("catch_method", "none"),
  bad_dt = fuzz_setting("dt", 0.7),
  bad_width = fuzz_setting("length_bin_width", 0),
  settings_target = fuzz_set("settings", "target", "a", setting = "f_cap"),
  table_column = function(cfg) {
    cfg$versions$basis <- NULL
    cfg
  },
  pool_renamed = fuzz_set("spawning", "pool", "other"),
  pool_unnamed = fuzz_set("spawning", "pool", NA_character_),
  version_unnamed = fuzz_set("versions", "version", NA_character_, n = 1),
  unknown_form = fuzz_set("versions", "form", "other", n = 1),
  unknown_quantity = fuzz_set("versions", "quantity", "other", n = 1),
  unknown_map_target = fuzz_set("version_map", "target", "other",
                                quantity = "selectivity_length", n = 1),
  no_map_row = fuzz_drop("version_map", quantity = "catchability", n = 1),
  no_spawning = fuzz_drop("spawning"),
  duplicate_spawning = fuzz_twice("spawning"),
  duplicate_recruitment = fuzz_twice("recruitment"),
  duplicate_version = fuzz_twice("versions", n = 3),
  duplicate_map_row = fuzz_twice("version_map", n = 3),
  duplicate_parameters = fuzz_twice("parameters", parameter = "natural_mortality"),
  duplicate_likelihood = fuzz_twice("likelihood", n = 3),
  duplicate_partitions = fuzz_twice("partitions"),
  unnamed_partition = fuzz_set("partitions", "partition", ""),
  unknown_sex = fuzz_set("partitions", "sex", "both"),
  quantity_NA = fuzz_set("versions", "quantity", NA_character_, n = 1),
  process_NA = fuzz_set("timing", "process", NA_character_, n = 1),
  origin_NA = fuzz_set("parameters", "origin", NA_character_),
  two_grid_settings = fuzz_drop("settings",
                                setting = c("length_bin_width", "length_bin_count")),
  bins_outside = fuzz_setting("length_bin_start", 30),
  bins_off_grid = function(cfg) {
    cfg <- fuzz_setting("length_bin_start", 4.5)(cfg)
    s <- cfg$settings
    cfg$settings <- s[s$setting != "composition_require_aligned", , drop = FALSE]
    tryCatch(setting(cfg, "composition_require_aligned", TRUE), opal_condition = function(e) NULL)
  }
)
fuzz_targeted <- c(fuzz_targeted, fuzz_harmless)

# The most problems one edit may give, where one is not enough: the rows or
# settings it breaks that are each to be put right.
fuzz_max_problems <- c(
  # Phase rows left naming no parameter, one each, up to the cap.
  no_recruitment_deviation = 5L,
  # One row per element of the parameter, up to five and one for the rest.
  estimate_data_input = 6L,
  # The rows that refer to the pool, one of each table.
  pool_renamed = 3L,
  # The keys duplicated, one each.
  duplicate_version = 3L, duplicate_map_row = 3L, duplicate_likelihood = 3L,
  # Two settings missing.
  two_grid_settings = 2L,
  # One for each fleet whose samples are off the grid.
  bins_outside = 2L, bins_off_grid = 2L,
  # One for each kind of stale row of each fleet or index.
  stale_steps = 12L,
  # Fecundity and maturity at length, one row each past the last bin (opakapaka).
  narrow_bins = 1L)
# The legacy configuration has fewer rows that one edit can break.
fuzz_max_problems_opakapaka <- c(no_recruitment_deviation = 1L, stale_steps = 2L)

# The ids of the problems each edit gives, over all models. An edit that is not
# listed leaves a configuration that builds.
fuzz_expected_ids <- list(
  no_fecundity = "setup_parameter_value", no_growth_k = "setup_parameter_value",
  one_index_no_extra_sd = "setup_parameter_value",
  one_index_no_hyperstability = "setup_parameter_value",
  one_index_no_creep = "setup_parameter_value",
  one_fleet_no_initial_f = "setup_parameter_value",
  selectivity_slot_outside = "setup_parameter_value", age_outside = "setup_parameter_value",
  no_element = "setup_parameter_value", zero_B0 = "setup_parameter_value",
  negative_sigma_r = "setup_parameter_value", negative_extra_sd = "setup_parameter_value",
  zero_mortality = "setup_parameter_value", equal_reference_ages = "setup_parameter_value",
  richards_zero = "setup_parameter_value", estimate_data_input = "setup_parameter_value",
  estimate_NA = "setup_parameter_value", zero_length_weight = "setup_parameter_value",
  negative_length_weight = "setup_parameter_value", narrow_bins = character(),
  no_index_likelihood = "setup_likelihood", no_comp_likelihood = "setup_likelihood",
  unused_var_adjust_NA = "setup_likelihood", unused_add_to_comp_NA = "setup_likelihood",
  no_comp_theta = "setup_dispersion_missing",
  one_fleet_no_comp_theta = "setup_dispersion_missing", second_B0 = "setup_duplicate",
  duplicate_index_timing = "setup_duplicate", duplicate_composition_timing = "setup_duplicate",
  duplicate_catch_timing = "setup_duplicate", duplicate_spawning = "setup_duplicate",
  duplicate_recruitment = "setup_duplicate", duplicate_version = "setup_duplicate",
  duplicate_map_row = "setup_duplicate", duplicate_parameters = "setup_duplicate",
  duplicate_likelihood = "setup_duplicate", duplicate_partitions = "setup_duplicate",
  theta_without_target = "setup_reference", version_on_unversioned = "setup_reference",
  second_initial_deviation = "setup_reference", pool_renamed = "setup_reference",
  pool_unnamed = "setup_reference", version_unnamed = "setup_reference",
  unknown_map_target = "setup_reference", no_spawning = "setup_reference",
  step_outside = "setup_calendar", stale_year_start = "setup_calendar",
  stale_dt = "setup_calendar", stale_steps = "setup_calendar", fraction_NA = "setup_fraction",
  fraction_outside = "setup_fraction", step_NA = "setup_timing_missing",
  split_shares = "setup_catch_shares", phase_zero = "setup_phases", phase_late = "setup_phases",
  phases_empty_first = "setup_phases", phase_free_NA = "setup_phases",
  transform_NA = "setup_option", tails_NA = "setup_option", unknown_form = "setup_option",
  unknown_quantity = "setup_option", unknown_sex = "setup_option", quantity_NA = "setup_option",
  process_NA = "setup_option", unreadable_fleet = "setup_name_text",
  unreadable_index = "setup_name_text", unreadable_pool = "setup_name_text",
  bad_setting = "setup_setting", bad_dt = "setup_setting", bad_width = "setup_setting",
  settings_target = "setup_setting", two_grid_settings = "setup_setting",
  no_map_row = "setup_no_version", unnamed_partition = "setup_partition_group",
  bins_outside = "setup_bins", bins_off_grid = "setup_bins", table_column = "config_structure",
  no_recruitment_deviation = c("setup_parameter_value", "setup_phases"),
  no_B0 = c("setup_parameter_value", "setup_phases"),
  B0_element_2 = c("setup_parameter_value", "setup_phases"))

# Every edit alone, then `fuzz_n_pairs` fixed pairs, on both models.
fuzz_n_pairs <- 60L

# Where a model takes an edit otherwise: `verbs` has a `phases` table, whose rows then
# refer to nothing; opakapaka's compositions are multinomial and need no theta; the
# `weights` model has no index with creep.
fuzz_expected_ids_on <- list(
  opakapaka = list(
    no_recruitment_deviation = "setup_parameter_value", no_B0 = "setup_parameter_value",
    B0_element_2 = "setup_parameter_value", no_comp_theta = character(),
    one_fleet_no_comp_theta = character()),
  verbs = list(
    no_recruitment_deviation = "setup_phases", no_B0 = "setup_phases",
    B0_element_2 = "setup_phases", phase_late = character()),
  weights = list(
    no_recruitment_deviation = "setup_parameter_value", no_B0 = "setup_parameter_value",
    B0_element_2 = "setup_parameter_value", one_index_no_creep = character()))

fuzz_targeted_cases <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(316)
  names <- names(fuzz_targeted)
  pairs <- utils::combn(names, 2L, simplify = FALSE)
  pairs <- c(pairs[sample.int(length(pairs), fuzz_n_pairs)],
             utils::combn(names(fuzz_harmless), 2L, simplify = FALSE))
  sets <- c(as.list(names), pairs)
  cases <- list()
  for (model in c("opakapaka", "verbs", "weights")) {
    if (model == "weights") sets <- as.list(names)
    for (k in seq_along(sets)) {
      cases[[length(cases) + 1L]] <- list(
        id = sprintf("T-%s-%s", model, paste(sets[[k]], collapse = "+")), model = model,
        targeted = sets[[k]], desc = sprintf("%s: %s", model, paste(sets[[k]], collapse = " + ")))
    }
  }
  cases
}

# The configuration of a targeted case, or NULL when an edit does not apply.
fuzz_targeted_config <- function(e) {
  cfg <- fuzz_base_config(e$model)
  for (name in e$targeted) {
    cfg <- fuzz_targeted[[name]](cfg)
    if (is.null(cfg)) return(NULL)
  }
  cfg
}

.fuzz_state <- new.env()
.fuzz_state$built <- integer()

fuzz_cases <- function() {
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(fuzz_seed)
  cases <- vector("list", fuzz_n_cases)
  for (i in seq_len(fuzz_n_cases)) {
    repeat {
      model <- sample(fuzz_models, 1L, prob = fuzz_model_weights)
      table <- sample(fuzz_tables, 1L, prob = fuzz_table_weights)
      kind <- sample(fuzz_kinds, 1L)
      e <- fuzz_draw_edit(fuzz_base_config(model), table, kind)
      if (!is.null(e)) break
    }
    e$id <- sprintf("F%03d", i)
    e$model <- model
    e$desc <- sprintf("%s %s: %s", e$id, model, e$desc)
    cases[[i]] <- e
  }
  if (fuzz_defaults) cases <- c(cases, fuzz_pinned())
  cases
}

# Pinned cases: edits that found a problem in exploratory runs (other seeds,
# 1500 cases), on opakapaka; (table, parameter/key, kind, column, value).
fuzz_pinned <- function() {
  cfg <- fuzz_base_config("opakapaka")
  tm <- cfg$timing; pa <- cfg$parameters; li <- cfg$likelihood
  row_of <- function(tb, ...) {
    k <- list(...); ok <- rep(TRUE, nrow(tb))
    for (n in names(k)) ok <- ok & (tb[[n]] == k[[n]] & !is.na(tb[[n]]))
    which(ok)[1]
  }
  mk <- function(id, table, kind, row, col, value, what) {
    tb <- cfg[[table]]
    list(id = id, model = "opakapaka", table = table, kind = kind, row = row, col = col,
         value = value, desc = sprintf("%s opakapaka: %s row %d [%s] column %s: %s", id,
                                       table, row, fuzz_row_label(tb, row),
                                       if (is.na(col)) "-" else col, what))
  }
  i1 <- row_of(tm, process = "index", target = "index_1", step = 14L)
  # Classes of the second Copilot round (R2-R7, R14-R15): one edit each.
  drop_all <- function(id, table, rows, what) {
    list(id = id, model = "opakapaka", table = table, kind = "drop_all", row = rows[1],
         rows = rows, col = NA_character_, value = NA,
         desc = sprintf("%s opakapaka: %s: %s", id, table, what))
  }
  n_age <- .opal_setting(cfg, "n_age")
  list(
    mk("P01", "timing", "negate", i1, "step", -14L, "negate the step"),
    mk("P02", "timing", "out_of_range", i1, "step", 9999L, "step 9999 beyond the calendar"),
    mk("P03", "likelihood", "na_cell", row_of(li, component = "length_composition",
                                              target = "fleet_1"), "var_adjust", NA_real_,
       "set the cell to NA"),
    mk("P04", "parameters", "na_cell", row_of(pa, parameter = "initial_bias_adjustment",
                                              index = 42L), "index", NA_integer_,
       "set the index to NA"),
    mk("P05", "parameters", "na_cell", row_of(pa, parameter = "natural_mortality", index = 29L),
       "index", NA_integer_, "set the index to NA"),
    mk("P06", "parameters", "drop_row", row_of(pa, parameter = "growth_L2"), NA_character_, NA,
       "drop the row"),
    mk("P07", "parameters", "drop_row", row_of(pa, parameter = "growth_ref_age_1"),
       NA_character_, NA, "drop the row"),
    drop_all("P08", "likelihood", which(li$component == "index"),
             "drop every index likelihood row"),
    drop_all("P09", "parameters", which(pa$parameter == "recruitment_deviation"),
             "drop every recruitment deviation row"),
    mk("P10", "parameters", "out_of_range", row_of(pa, parameter = "B0"), "index", 2L,
       "B0 with element index 2"),
    mk("P11", "timing", "na_cell", i1, "step", NA_integer_, "set the step to NA"),
    drop_all("P12", "parameters", which(pa$parameter == "fecundity"),
             "drop every fecundity row"),
    mk("P13", "parameters", "zero", row_of(pa, parameter = "natural_mortality", index = n_age),
       "init", 0, "natural mortality at the terminal age set to zero"),
    mk("P14", "parameters", "out_of_range", row_of(pa, parameter = "growth_ref_age_2"), "init",
       pa$init[row_of(pa, parameter = "growth_ref_age_1")], "equal growth reference ages"),
    mk("P15", "likelihood", "na_cell", row_of(li, component = "length_composition",
                                              target = "fleet_1"), "tails", NA_character_,
       "set the tails to NA"))
}

fuzz_is_opal_error <- function(e) {
  inherits(e, "opal_setup_errors") || any(startsWith(class(e), "opal_"))
}

# The base setup of each model: inputs and the total catch, built once.
fuzz_base_setup <- function(model) {
  key <- paste0("fuzz_base_", model)
  if (is.null(.opal_test_cache[[key]])) {
    s <- suppressMessages(suppressWarnings(
      opal_setup(fuzz_base_config(model), engine = fuzz_engine(model))))
    .opal_test_cache[[key]] <- list(inputs = s$inputs, engine_inputs = s$engine_inputs,
                                    catch = sum(s$inputs$data$catch_obs_ysf, na.rm = TRUE))
  }
  .opal_test_cache[[key]]
}

# NULL when the property holds, else a one-line description of the finding.
fuzz_check <- function(e) {
  out <- NULL
  ids <- character()
  res <- fuzz_check_(e, function(x) out <<- x, function(x) ids <<- x)
  list(finding = res, outcome = if (is.null(out)) NA_character_ else out, problems = length(ids),
       ids = ids)
}

fuzz_check_ <- function(e, note, say) {
  cfg <- if (is.null(e$targeted)) fuzz_apply_edit(fuzz_base_config(e$model), e) else
    fuzz_targeted_config(e)
  if (is.null(cfg)) {
    note("does not apply")
    return(NULL)
  }
  base <- fuzz_base_setup(e$model)
  setup <- tryCatch(suppressMessages(suppressWarnings(
    opal_setup(cfg, engine = fuzz_engine(e$model)))), error = function(err) err)
  if (inherits(setup, "error")) {
    if (!is.null(setup$problems)) say(setup$problems$id)
    # A safety-net problem (an ordinary R error after classed problems,
    # reported as setup_errors "A later check ...") is a finding too.
    if (fuzz_is_opal_error(setup) && !is.null(setup$problems) &&
        any(startsWith(setup$problems$text, "A later check"))) {
      note("safety net")
      return(sprintf("safety net fired: %s", conditionMessage(setup)))
    }
    if (fuzz_is_opal_error(setup)) { note("classed error"); return(NULL) }
    note("unclassed error")
    return(sprintf("unclassed error [%s]: %s", paste(class(setup), collapse = "/"),
                   substr(gsub("\\s+", " ", conditionMessage(setup)), 1, 160)))
  }
  note("setup passed")
  catch <- sum(setup$inputs$data$catch_obs_ysf, na.rm = TRUE)
  if (!isTRUE(all.equal(catch, base$catch, tolerance = 1e-8))) {
    return(sprintf("silent catch loss: engine catch %.6g, data catch %.6g", catch, base$catch))
  }
  # The same inputs as the base model: the base objective is checked elsewhere.
  if (identical(setup$inputs, base$inputs) &&
      identical(setup$engine_inputs, base$engine_inputs)) {
    note("same inputs as base")
    return(NULL)
  }
  # wcpo_bet's bundled list is not a runnable model (no len_lower; pre-existing).
  if (e$model == "wcpo_bet") { note("not built (wcpo_bet)"); return(NULL) }
  if (!(e$model %in% c("opakapaka", "verbs", "weights")) && !identical(Sys.getenv("OPAL_FUZZ_ALL"), "true")) {
    n <- .fuzz_state$built[e$model]
    if (is.na(n)) n <- 0L
    if (n >= fuzz_big_builds) { note("not built (build cap)"); return(NULL) }
    .fuzz_state$built[e$model] <- n + 1L
  }
  note("built")
  obj <- tryCatch(suppressMessages(suppressWarnings(opal_rtmb(opal_obj(setup)))),
                  error = function(err) err)
  if (inherits(obj, "error")) {
    return(sprintf("opal_obj() failed after setup passed [%s]: %s",
                   paste(class(obj), collapse = "/"),
                   substr(gsub("\\s+", " ", conditionMessage(obj)), 1, 160)))
  }
  f <- tryCatch(suppressWarnings(obj$fn(obj$par)), error = function(err) err)
  if (inherits(f, "error")) return(paste("objective failed:", conditionMessage(f)))
  g <- tryCatch(suppressWarnings(obj$gr(obj$par)), error = function(err) err)
  if (inherits(g, "error")) return(paste("gradient failed:", conditionMessage(g)))
  if (!is.finite(f)) return(sprintf("non-finite objective: %s", format(f)))
  if (!all(is.finite(g))) return(sprintf("non-finite gradient (%d of %d)", sum(!is.finite(g)),
                                         length(g)))
  NULL
}

fuzz_run_all <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cases <- fuzz_cases()
      run_known <- identical(Sys.getenv("OPAL_FUZZ_ALL"), "true") || !fuzz_defaults
      cache <<- lapply(cases, function(e) {
        if (!run_known && e$id %in% names(fuzz_known_failures)) {
          return(list(case = e, result = NA_character_, ran = FALSE))
        }
        t0 <- Sys.time()
        r <- fuzz_check(e)
        list(case = e, result = r$finding, ran = TRUE, outcome = r$outcome,
             secs = as.numeric(Sys.time() - t0, units = "secs"))
      })
      rds <- Sys.getenv("OPAL_FUZZ_RDS")
      if (nzchar(rds)) saveRDS(cache, rds)
    }
    cache
  }
})

test_that("the fuzz cases are fixed and described", {
  skip_on_cran()
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  cases <- fuzz_cases()
  # The pinned cases are appended for the default count and seed only (R16).
  n_pinned <- if (fuzz_defaults) length(fuzz_pinned()) else 0L
  expect_length(cases, fuzz_n_cases + n_pinned)
  expect_identical(vapply(cases, `[[`, "", "id"),
                   c(sprintf("F%03d", seq_len(fuzz_n_cases)),
                     if (n_pinned) sprintf("P%02d", seq_len(n_pinned))))
  expect_true(all(nzchar(vapply(cases, `[[`, "", "desc"))))
  expect_true(all(names(fuzz_known_failures) %in% vapply(cases, `[[`, "", "id")))
  expect_true(all(nzchar(fuzz_known_failures)))
  # The configurations the edits start from set up and build.
  for (m in c("opal_baseline", "opakapaka", "io_yft_obs")) {
    expect_s3_class(setup_quiet(fuzz_base_config(m)), "opal_setup")
  }
})

test_that("opal_setup() errors are classed and passing setups build (fuzz)", {
  skip_on_cran()
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  res <- fuzz_run_all()
  for (x in res) {
    e <- x$case
    if (!x$ran) {
      next
    }
    expect(is.null(x$result), sprintf("%s -> %s", e$desc, x$result))
  }
  known <- Filter(function(x) !x$ran, res)
  if (length(known)) {
    skip(sprintf("%d known failures not run (fuzz_known_failures): %s", length(known),
                 paste(vapply(known, function(x) x$case$id, ""), collapse = " ")))
  }
})

test_that("targeted edits, alone and in pairs, give classed errors or a finite objective", {
  skip_on_cran()
  skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  cases <- fuzz_targeted_cases()
  expect_false(anyDuplicated(vapply(cases, `[[`, "", "id")) > 0L)
  res <- lapply(cases, function(e) c(fuzz_check(e), list(case = e)))
  # Every edit applies to at least one of the two models.
  applied <- unlist(lapply(res, function(x) {
    if (!identical(x$outcome, "does not apply") && length(x$case$targeted) == 1L) x$case$targeted
  }))
  expect_identical(setdiff(names(fuzz_targeted), applied), character())
  for (x in res) expect(is.null(x$finding), sprintf("%s -> %s", x$case$desc, x$finding))
  # One edit is one mistake: no more problems than its class allows.
  for (x in res) {
    if (length(x$case$targeted) > 1L) next
    max <- c(if (x$case$model == "opakapaka") fuzz_max_problems_opakapaka,
             fuzz_max_problems)[x$case$targeted]
    if (is.na(max)) max <- 1L
    expect(x$problems <= max,
           sprintf("%s -> %d problems, at most %d", x$case$desc, x$problems, max))
  }
  # One edit gives the problem it is about, and no other.
  expect_identical(setdiff(names(fuzz_expected_ids), names(fuzz_targeted)), character())
  # On each model the edit applies to.
  for (x in res) {
    if (length(x$case$targeted) > 1L || identical(x$outcome, "does not apply")) next
    expected <- as.character(fuzz_expected_ids_on[[x$case$model]][[x$case$targeted]] %||%
                               fuzz_expected_ids[[x$case$targeted]])
    expect(setequal(x$ids, expected),
           sprintf("%s -> %s, not %s", x$case$desc, toString(x$ids), toString(expected)))
  }
  # The edit that only draws a message gives it.
  for (model in c("opakapaka", "verbs", "weights")) {
    cfg <- fuzz_narrow_bins(fuzz_base_config(model))
    setup <- suppressWarnings(suppressMessages(opal_setup(cfg, engine = fuzz_engine(model))))
    expect_true("setup_bins_narrow" %in% setup$messages$id, info = model)
  }
  # Pairs of harmless edits build and have a finite objective.
  for (x in res) {
    if (length(x$case$targeted) < 2L || !all(x$case$targeted %in% names(fuzz_harmless))) next
    expect(identical(x$outcome, "built"),
           sprintf("%s -> %s, not built", x$case$desc, x$outcome))
  }
  rds <- Sys.getenv("OPAL_FUZZ_TARGETED_RDS")
  if (nzchar(rds)) saveRDS(res, rds)
})
