# Configuration verbs (#244) -----------------------------------------------------------
#
# dev/CONFIG-SPEC.md section 6.2 (the rows each verb writes) and 9.3 (their
# messages). Every verb takes an opal_config first and returns it, holds no
# state, and only writes the rows listed in its documentation (DESIGN.md
# principle 1, invariant 10): each is equivalent to a direct edit of the
# tables. Rows a verb writes or changes get origin "user". Options today's
# engine cannot run are written as rows; opal_setup() (#243) rejects them
# with the stage that adds them.
#
# Row placement (so a direct edit can reproduce a verb exactly): rows a verb
# replaces are removed and the new rows go where the first removed row was;
# rows with nothing to replace are appended after the last row of the same
# kind (or at the end of the table). Row names are reset.
#
# This file: shared helpers, timing(), recruitment(), spawning(), weights(),
# priors(), parameter_values(), setting(), initial_state(), partition(),
# move() and process_error(). form() is in R/opal-verbs-form.R, vary() and
# its `by` constructors in R/opal-verbs-vary.R.

# Helpers -------------------------------------------------------------------------------

.opal_verb_cfg <- function(cfg, verb) {
  if (!inherits(cfg, "opal_config")) {
    .opal_abort("verb_value", sprintf(
      "%s(): `cfg` must be an opal_config object (see opal_config()), not %s.", verb,
      class(cfg)[1]))
  }
  invisible(cfg)
}

.opal_verb_value <- function(verb, argument, rule) {
  .opal_abort("verb_value", sprintf("%s(): `%s` must be %s.", verb, argument, rule))
}

.opal_verb_option <- function(verb, value, option, names) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !(value %in% names)) {
    shown <- if (is.character(value) && length(value) == 1L) value else
      paste(format(value), collapse = ", ")
    .opal_abort("verb_option", sprintf(
      "%s(): '%s' is not a %s; use %s.", verb, shown, option,
      .opal_enumerate(dQuote(names, FALSE), max = 20L, conjunction = "or")))
  }
  value
}

.opal_verb_targets <- function(verb, target, kind, known) {
  if (!is.character(target) || !length(target) || anyNA(target)) {
    .opal_verb_value(verb, "target", sprintf("one or more %s names", kind))
  }
  bad <- setdiff(target, known)
  if (length(bad)) {
    .opal_abort("verb_unknown_target", sprintf(
      "%s(): '%s' is not a %s; known: %s.", verb, bad[1], kind,
      if (length(known)) .opal_enumerate(known, max = 20L, quote = TRUE) else "none"))
  }
  target
}

.opal_verb_string <- function(verb, x, argument) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
    .opal_verb_value(verb, argument, "one name (a non-empty string)")
  }
  x
}

# A numeric argument of length 1 or n (NULL passes through).
.opal_verb_numeric <- function(verb, x, argument, n = 1L, na_ok = FALSE, finite = TRUE,
                               rule = "a number") {
  if (is.null(x)) return(NULL)
  if (na_ok && is.logical(x) && all(is.na(x))) x <- as.numeric(x)
  ok <- is.numeric(x) && length(x) %in% unique(c(1L, n)) &&
    (if (na_ok) TRUE else !anyNA(x)) && (if (finite) all(is.finite(x[!is.na(x)])) else TRUE)
  if (!ok) {
    .opal_verb_value(verb, argument, if (n > 1L) sprintf("%s (one, or one per matched row: %d)",
                                                         rule, n) else rule)
  }
  as.numeric(x)
}

.opal_verb_logical <- function(verb, x, argument, n = 1L) {
  if (is.null(x)) return(NULL)
  if (!is.logical(x) || !length(x) %in% unique(c(1L, n)) || anyNA(x)) {
    .opal_verb_value(verb, argument, "TRUE or FALSE")
  }
  x
}

.opal_verb_whole <- function(x) is.numeric(x) && !anyNA(x) && all(is.finite(x)) && all(x == round(x))

# Fleets, indices, pools and partition groups of a configuration.
.opal_config_fleets <- function(cfg) cfg$data$fleets$fleet
.opal_config_fisheries <- function(cfg) {
  cfg$data$fleets$fleet[cfg$data$fleets$type == "fishery"]
}
.opal_config_indices <- function(cfg) unique(cfg$data$indices$index)
.opal_config_pools <- function(cfg) unique(cfg$spawning$pool)
.opal_config_groups <- function(cfg) unique(c(.opal_default_group, cfg$partition_groups$group))

# Replaces the rows of `x` where `drop` is TRUE by `new`: the new rows go where
# the first dropped row was; with nothing dropped they go after row `after`
# (the end of the table when NULL or 0-length). Row names are reset.
.opal_replace_rows <- function(x, drop, new, after = NULL) {
  drop <- as.logical(drop)
  n <- nrow(x)
  at <- if (any(drop)) which(drop)[1] - 1L else if (length(after) && !is.na(after)) after else n
  keep <- which(!drop)
  before <- keep[keep <= at]
  rest <- keep[keep > at]
  out <- rbind(x[before, , drop = FALSE], new, x[rest, , drop = FALSE])
  row.names(out) <- NULL
  out
}

# The last row of `x` where `which` is TRUE, or NULL.
.opal_last_row <- function(which) {
  i <- which(which)
  if (length(i)) i[length(i)] else NULL
}

# Rows of `parameters` matched by the verbs' keys (NULL matches any value;
# `version`, `target`, `group` and `index` may be vectors).
.opal_parameter_match <- function(cfg, verb, parameter, quantity = NULL, version = NULL,
                                  target = NULL, group = NULL, index = NULL,
                                  years = NULL, step_in_year = NULL) {
  p <- cfg$parameters
  parameter <- .opal_verb_string(verb, parameter, "parameter")
  if (!(parameter %in% p$parameter)) {
    .opal_abort("verb_unknown_parameter", sprintf(
      "%s(): no parameter '%s' in the parameters table. %s", verb, parameter,
      .opal_right_parameter_text(parameter, unique(p$parameter))))
  }
  match <- p$parameter == parameter
  criteria <- character()
  by <- function(column, value) {
    if (is.null(value)) return()
    if (!is.atomic(value) || !length(value)) .opal_verb_value(verb, column, "a vector of values")
    match <<- match & p[[column]] %in% value
    criteria <<- c(criteria, sprintf("%s %s", column, .opal_enumerate(value, quote = is.character(value))))
  }
  by("quantity", quantity)
  by("version", version)
  by("target", target)
  by("group", group)
  if (!is.null(index) && !.opal_verb_whole(index)) .opal_verb_value(verb, "index", "whole numbers")
  by("index", if (is.null(index)) NULL else as.integer(index))
  if (!is.null(years) || !is.null(step_in_year)) {
    steps <- .opal_parameter_steps(cfg, verb, parameter, index, years, step_in_year)
    match <- match & p$index %in% steps
    if (!is.null(years)) criteria <- c(criteria, sprintf("years %s", .opal_enumerate(years)))
    if (!is.null(step_in_year)) {
      criteria <- c(criteria, sprintf("step_in_year %s", .opal_enumerate(step_in_year)))
    }
  }
  if (!any(match)) {
    .opal_abort("verb_no_rows", sprintf(
      "%s(): no rows of parameter '%s' match %s.%s", verb, parameter,
      paste(criteria, collapse = ", "),
      .opal_other_key_text(p[p$parameter == parameter, , drop = FALSE], version, target)))
  }
  match
}

# Short names that are common in stock assessment, in lower case, for a parameter of `cfg`.
.opal_common_names <- c(
  h = "steepness", m = "natural_mortality", q = "catchability", k = "growth_k",
  sb0 = "B0", ssb0 = "B0", sigmar = "sigma_r", rec_dev = "recruitment_deviation",
  recdev = "recruitment_deviation", rec_devs = "recruitment_deviation", sel = "selectivity")

# What to use for `name`, which is none of the parameters `known` of a configuration.
.opal_right_parameter_text <- function(name, known) {
  engine <- sub("\\[[0-9]+\\]$", "", name)
  vectors <- .opal_parameter_spec$engine
  own <- !is.na(vectors) & (vectors == engine | .opal_vector_name(vectors) == engine)
  own <- .opal_parameter_spec$parameter[own]
  absent <- if (length(own) && !any(own %in% known)) own
  own <- intersect(own, known)
  # Selectivity at age has a for l: a50.
  slots <- names(.opal_slot_meanings)
  slot <- tolower(name) %in% c(slots, gsub("l(50|95|05)", "a\\1", slots)) && "selectivity" %in% known
  common <- intersect(.opal_common_names[tolower(name)], known)
  nearest <- .opal_nearest_name(name, known)
  # Of no use when it has little in common with the name.
  near <- utils::adist(name, nearest, ignore.case = TRUE)[1L] <= max(1, nchar(name) / 2)
  paste(if (length(own)) {
    sprintf("'%s' is the engine's name of %s, here in its own unit.", name,
            .opal_enumerate(own, quote = TRUE, conjunction = "or"))
  } else if (length(absent)) {
    sprintf("'%s' is the engine's name of %s, which this configuration does not have.", name,
            .opal_enumerate(absent, quote = TRUE, conjunction = "or"))
  } else if (slot) {
    sprintf("It is a slot of selectivity: use \"selectivity\" with slot = \"%s\".", tolower(name))
  } else if (length(common)) {
    sprintf("Use '%s'.", common)
  } else if (near) {
    sprintf("The nearest name is '%s'.", nearest)
  } else {
    sprintf("There are %s.", .opal_enumerate(known, 8L, quote = TRUE))
  }, "opal_parameter_names() has all names.")
}

# For `rows` of a parameter of which none has the keys: the key that the name belongs to.
.opal_other_key_text <- function(rows, version, target) {
  quoted <- function(x) {
    if (length(x) == 1L) sprintf("\"%s\"", x) else
      sprintf("c(%s)", paste(sprintf("\"%s\"", x), collapse = ", "))
  }
  if (length(target) && !anyNA(target) && all(target %in% rows$version)) {
    return(sprintf(" Use version = %s in place of `target`.", quoted(target)))
  }
  if (length(version) && !anyNA(version) && all(version %in% rows$target)) {
    return(sprintf(" Use target = %s in place of `version`.", quoted(version)))
  }
  has <- unique(rows$version[!is.na(rows$version)])
  if (length(version) && length(has)) {
    return(sprintf(" It has the version%s %s.", if (length(has) > 1L) "s" else "",
                   .opal_enumerate(has, 8L, quote = TRUE)))
  }
  ""
}

# The parameters whose `index` is a model step: the deviations of a
# quantity (`recruitment_deviation`, `<quantity>_deviation`) and the
# recruitment bias adjustment. `initial_deviation` is indexed by age class.
.opal_parameter_step_indexed <- function(parameter) {
  (grepl("_deviation$", parameter) & parameter != "initial_deviation") |
    parameter == "recruitment_bias_adjustment"
}

# `years =` and `step_in_year =` of parameter_values() and priors() (#347): the
# model steps of the calendar that fall in `years` and, when given, are step
# `step_in_year` of their year. `index` of a step-indexed row is the model step
# (CONFIG-SPEC 5.1 `calendar$step`), so the two cannot be given together.
.opal_parameter_steps <- function(cfg, verb, parameter, index, years, step_in_year) {
  if (!is.null(index)) {
    .opal_abort("verb_value", sprintf(
      "%s(): give `index` (the model step) or `years` and `step_in_year`, not both.", verb))
  }
  if (!.opal_parameter_step_indexed(parameter)) {
    .opal_abort("verb_value", sprintf(
      "%s(): `years` and `step_in_year` select rows indexed by model step (the deviations of a quantity and recruitment_bias_adjustment); '%s' is not indexed by step.",
      verb, parameter))
  }
  # With the "per_year" deviation map a row is a model year (R34).
  by_year <- FALSE
  if (parameter %in% c("recruitment_deviation", "recruitment_bias_adjustment")) {
    map <- unique(cfg$recruitment$deviations)
    by_year <- identical(map, "per_year")
    if (by_year && !is.null(step_in_year)) {
      .opal_abort("verb_value", sprintf(paste(
        "%s(): recruitment() has `deviations = \"per_year\"`: a deviation is that of a whole",
        "year, so `step_in_year` selects nothing. Use `years` alone."), verb))
    }
    # One settlement in a step: "per_event" is one row per step too.
    if (length(map) > 1L || (identical(map, "per_event") && nrow(cfg$recruitment) > 1L)) {
      .opal_abort("verb_value", sprintf(paste(
        "%s(): `years` and `step_in_year` need one row per model step or model year;",
        "recruitment() has `deviations = \"%s\"`. Use `index`."),
        verb, paste(map[map != "per_step"], collapse = "\", \"")))
    }
  }
  cal <- cfg$calendar
  year_range <- range(cal$year)
  per_year <- max(cal$step_in_year)
  if (!is.null(years)) {
    if (!.opal_verb_whole(years) || !length(years)) .opal_verb_value(verb, "years", "whole numbers")
    out <- setdiff(years, cal$year)
    if (length(out)) {
      .opal_abort("verb_value", sprintf(
        "%s(): `years` %s outside the model years (%s).", verb, .opal_enumerate(out),
        if (year_range[1] == year_range[2]) sprintf("only %d", year_range[1]) else
          sprintf("%d-%d", year_range[1], year_range[2])))
    }
  }
  if (!is.null(step_in_year)) {
    if (!.opal_verb_whole(step_in_year) || !length(step_in_year)) {
      .opal_verb_value(verb, "step_in_year", "whole numbers")
    }
    out <- setdiff(step_in_year, seq_len(per_year))
    if (length(out)) {
      .opal_abort("verb_value", sprintf(
        "%s(): `step_in_year` %s outside the steps of a year (%s).", verb, .opal_enumerate(out),
        if (per_year == 1L) "only 1: dt = 1 has one step per year" else sprintf("1-%d", per_year)))
    }
  }
  keep <- rep(TRUE, nrow(cal))
  if (!is.null(years)) keep <- keep & cal$year %in% years
  if (!is.null(step_in_year)) keep <- keep & cal$step_in_year %in% step_in_year
  if (by_year) unique(.opal_deviation_index(cfg, cal$step[keep])) else cal$step[keep]
}

# `slot =` of parameter_values() and priors() (CONFIG-SPEC 5.12a): the rows
# of a selectivity parameter whose slot name is in `slot`. Returns
# list(i, slot): the matched rows (logical over the table) and the slot name
# of each matched row, in table order. `slot` is the names of the form
# registry, case-sensitive; every name must exist in the form of every
# matched version; duplicated names are an error.
.opal_parameter_match_slot <- function(cfg, verb, parameter, quantity, version, target, group,
                                       index, slot) {
  if (!is.null(index)) {
    .opal_abort("verb_value", sprintf("%s(): give `slot` or `index`, not both.", verb))
  }
  if (!is.character(slot) || !length(slot) || anyNA(slot)) {
    .opal_verb_value(verb, "slot", "one or more slot names")
  }
  if (anyDuplicated(slot)) .opal_verb_value(verb, "slot", "distinct slot names (no duplicates)")
  parameter <- .opal_verb_string(verb, parameter, "parameter")
  if (!identical(parameter, "selectivity")) {
    .opal_verb_value(verb, "slot", sprintf(
      "used with parameter \"selectivity\" only ('%s' has no named slots; use `index`)",
      parameter))
  }
  all_rows <- .opal_parameter_match(cfg, verb, parameter, quantity, version, target, group, NULL)
  p <- cfg$parameters
  ctx <- .opal_sel_context(cfg, p[all_rows, , drop = FALSE], grids = list())
  versions <- unique(data.frame(quantity = p$quantity[all_rows], version = p$version[all_rows],
                                form = ctx$form, stringsAsFactors = FALSE))
  for (k in seq_len(nrow(versions))) {
    tab <- .opal_form_slots(versions$quantity[k], versions$form[k])
    age <- versions$quantity[k] == "selectivity_age"
    # The engine's places that the form does not use have names, but mean nothing: no slots. An
    # import writes the rows itself and keeps their values (#390).
    tab <- tab[tab$kind != "unused", , drop = FALSE]
    have <- tab$slot
    miss <- setdiff(slot, c(have, if (age) tab$age))
    if (length(miss) && !length(have)) {
      .opal_abort("verb_value", sprintf(
        "%s(): version '%s' has form \"%s\", which has no named slots; use `index`.", verb,
        versions$version[k], versions$form[k]))
    }
    if (length(miss)) {
      .opal_abort("verb_value", sprintf(
        "%s(): '%s' is not a slot of form \"%s\" (version '%s'); slots: %s.%s", verb, miss[1],
        versions$form[k], versions$version[k],
        paste(if (age) tab$age else have, collapse = ", "),
        .opal_versions_with_slot(versions, miss[1])))
    }
  }
  # The name each row is matched by: the slot as shown, or, for selectivity_age,
  # also the length name it replaces.
  rows <- p[all_rows, , drop = FALSE]
  used <- vapply(seq_len(nrow(rows)), function(r) {
    names <- ctx$slot[r]
    if (rows$quantity[r] == "selectivity_age") {
      tab <- .opal_form_slots(rows$quantity[r], ctx$form[r])
      names <- c(names, tab$slot[match(ctx$slot[r], tab$age)])
    }
    hit <- intersect(slot, names)
    if (length(hit) > 1L) {
      .opal_verb_value(verb, "slot", sprintf("distinct slots ('%s' and '%s' are one slot)",
                                             hit[1L], hit[2L]))
    }
    if (length(hit)) hit else NA_character_
  }, character(1))
  i <- all_rows
  i[all_rows] <- !is.na(used)
  list(i = i, slot = used[!is.na(used)])
}

# Which of several `versions` have `slot`, as advice: without `version` a call is for all of them.
.opal_versions_with_slot <- function(versions, slot) {
  has <- vapply(seq_len(nrow(versions)), function(k) {
    tab <- .opal_form_slots(versions$quantity[k], versions$form[k])
    tab <- tab[tab$kind != "unused", , drop = FALSE]
    slot %in% c(tab$slot, if (versions$quantity[k] == "selectivity_age") tab$age)
  }, NA)
  if (!any(has)) return("")
  sprintf(" Choose the versions that have it: version = %s.", deparse1(unique(versions$version[has])))
}

# A value of a verb given per slot (length 1, or one value per name of
# `slot` in the order given) as one value per matched row, in table order.
.opal_slot_values <- function(verb, x, argument, matched, slot, rule) {
  if (is.null(x) || length(x) == 1L) return(x)
  if (length(x) != length(slot)) {
    .opal_verb_value(verb, argument, sprintf("one value, or one per slot (%d: %s) in that order",
                                             length(slot), paste(slot, collapse = ", ")))
  }
  x[match(matched$slot, slot)]
}

# Upserts global or targeted settings rows (`values` a named list).
.opal_set_settings <- function(settings, values, target = NA_character_) {
  for (name in names(values)) {
    i <- which(settings$setting == name &
                 (if (is.na(target)) is.na(settings$target) else
                   (!is.na(settings$target) & settings$target == target)))
    if (length(i)) {
      settings$value[[i[1]]] <- values[[name]]
    } else {
      settings <- .opal_data_frame(list(
        setting = c(settings$setting, name), target = c(settings$target, target),
        value = c(settings$value, list(values[[name]]))), nrow(settings) + 1L)
    }
  }
  settings
}

# Recruitment and initial-state element counts: the number of steps, model
# years or age classes.
.opal_n_step <- function(cfg) nrow(cfg$calendar)

# timing() --------------------------------------------------------------------------------

#' Set the timing of catch, observations, spawning and movement
#'
#' `timing()` writes rows of `cfg$timing`, the fraction of the step at which
#' each catch pulse, observation, spawning event or movement happens
#' (CONFIG-SPEC section 5.4). A fraction `f` places the event at
#' `t_start + f * dt`; `f = 1` is the step boundary after ageing, allowed for
#' spawning and movement only.
#'
#' **Rows written** (in `cfg$timing`, origin `"user"`):
#' * `process = "catch"`: with `steps = NULL`, the fleet's rows without a
#'   `year` are replaced by one row per pulse with `step = NA` (every step);
#'   the fleet's split rows (catch rows whose months span several steps, with
#'   the data row's `year`, `month` and `season`) keep their shares and take
#'   the new fractions (one split row per pulse, its share times the pulse's
#'   share). With `steps`, the rows without a `year` for those steps are
#'   replaced or added (one per pulse); split rows are not changed.
#' * `"index"`, `"composition"`: the fraction of the target's observation
#'   rows (one per observation time), all of them or those in `steps`.
#' * `"spawning"`, `"movement"`: with `steps = NULL`, the target's rows are
#'   replaced by one row with `step = NA`; with `steps`, rows for those steps
#'   are replaced or added.
#'
#' Only `"harvest_rate"` timing (every catch and observation at the start of
#' its step, spawning at `f = 1`) runs on this version of the engine; other
#' fractions are kept and `opal_setup()` (#243) reports the stage that adds them.
#'
#' Direct edit: change or add the rows of `cfg$timing` above (`fraction`,
#' `fraction_end`, `share`, `origin = "user"`).
#'
#' @param cfg An [opal_config()] object.
#' @param process `"catch"`, `"index"`, `"composition"`, `"spawning"` or
#'   `"movement"`.
#' @param target Fleets (catch, composition), index series (index) or
#'   spawning pools (spawning); `NULL` for every target of the process with
#'   timing rows. Must be `NULL` for movement.
#' @param fraction The fraction of the step, in `[0, 1)` (`[0, 1]` for
#'   spawning and movement). Catch takes several, one per pulse.
#' @param steps Steps (rows of `cfg$calendar`) to set; `NULL` for every step.
#' @param fraction_end For catch only: the end of each catch interval
#'   (continuous F, stage 10), above `fraction` and at most 1.
#' @param share For catch only: the share of the step's catch in each pulse,
#'   summing to 1. Needed when there are several pulses; default 1.
#' @return The configuration, with its `timing` rows changed.
#' @family configuration verbs
#' @seealso [opal_config()], CONFIG-SPEC section 5.4.
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' # Two catch pulses per year: 60% at the start, 40% at mid-year.
#' cfg <- timing(cfg, "catch", "longline", fraction = c(0, 0.5),
#'               share = c(0.6, 0.4))
#' cfg$timing[cfg$timing$process == "catch", ]
#' @export
timing <- function(cfg, process, target = NULL, fraction, steps = NULL, fraction_end = NULL,
                   share = NULL) {
  verb <- "timing"
  .opal_verb_cfg(cfg, verb)
  process <- .opal_verb_option(verb, process, "process",
                               .opal_structure_options$process)
  one <- process %in% c("spawning", "movement")
  if (missing(fraction) || !is.numeric(fraction) || !length(fraction) || anyNA(fraction)) {
    .opal_verb_value(verb, "fraction", "one or more numbers")
  }
  if (process != "catch" && length(fraction) != 1L) {
    .opal_verb_value(verb, "fraction", sprintf("one number for %s", process))
  }
  if (anyDuplicated(fraction)) .opal_verb_value(verb, "fraction", "distinct pulse times")
  bad <- fraction < 0 | fraction > 1 | (!one & fraction == 1)
  if (any(bad)) {
    .opal_abort("verb_fraction", sprintf(
      "timing(): fraction must be in %s; got %s.",
      if (one) "[0, 1] (1: the step boundary after ageing)" else "[0, 1)",
      format(fraction[bad][1])))
  }
  k <- length(fraction)
  if (!is.null(fraction_end)) {
    if (process != "catch") .opal_verb_value(verb, "fraction_end", "NULL except for catch")
    if (!is.numeric(fraction_end) || length(fraction_end) != k || anyNA(fraction_end)) {
      .opal_verb_value(verb, "fraction_end", "one number per pulse")
    }
    bad <- fraction_end <= fraction | fraction_end > 1
    if (any(bad)) {
      .opal_abort("verb_fraction", sprintf(
        "timing(): fraction_end must be above fraction and at most 1; got %s after %s.",
        format(fraction_end[bad][1]), format(fraction[bad][1])))
    }
  } else {
    fraction_end <- rep(NA_real_, k)
  }
  if (process == "catch") {
    if (is.null(share)) {
      if (k > 1L) .opal_verb_value(verb, "share", "given for several pulses (one per pulse)")
      share <- 1
    }
    if (!is.numeric(share) || length(share) != k || anyNA(share) || any(share < 0)) {
      .opal_verb_value(verb, "share", "one number >= 0 per pulse")
    }
    if (abs(sum(share) - 1) > 1e-8) {
      .opal_abort("verb_share", sprintf(
        "timing(): shares for %s sum to %s, not 1.",
        if (is.null(target)) "the catch" else .opal_enumerate(target, quote = TRUE),
        format(signif(sum(share), 6))))
    }
  } else if (!is.null(share)) {
    .opal_verb_value(verb, "share", "NULL except for catch")
  }
  n_step <- .opal_n_step(cfg)
  if (!is.null(steps)) {
    if (!.opal_verb_whole(steps) || !length(steps) || any(steps < 1 | steps > n_step)) {
      .opal_verb_value(verb, "steps", sprintf("whole numbers in 1-%d (rows of `calendar`)",
                                              n_step))
    }
    steps <- sort(unique(as.integer(steps)))
  }

  tm <- cfg$timing
  of_process <- tm$process == process
  if (process == "movement") {
    if (!is.null(target)) .opal_verb_value(verb, "target", "NULL for movement")
    targets <- NA_character_
  } else {
    kind <- switch(process, catch = "fishery", composition = "fleet", index = "index series",
                   spawning = "spawning pool")
    known <- switch(process, catch = .opal_config_fisheries(cfg),
                    composition = .opal_config_fleets(cfg), index = .opal_config_indices(cfg),
                    spawning = .opal_config_pools(cfg))
    targets <- if (is.null(target)) unique(tm$target[of_process]) else
      unique(.opal_verb_targets(verb, target, kind, known))
  }

  for (t in targets) {
    tm <- cfg$timing
    mine <- tm$process == process & (if (is.na(t)) is.na(tm$target) else
      (!is.na(tm$target) & tm$target == t))
    after <- .opal_last_row(tm$process == process)
    if (process %in% c("index", "composition")) {
      i <- mine & (if (is.null(steps)) TRUE else (!is.na(tm$step) & tm$step %in% steps))
      tm$fraction[i] <- fraction
      tm$origin[i] <- "user"
      cfg$timing <- tm
      next
    }
    pulses <- function(step) {
      s <- rep(step, each = k)
      .opal_timing_rows(process, rep(t, length(s)), s, NA_integer_, NA_integer_, NA_integer_,
                        rep(fraction, length(step)),
                        if (process == "catch") rep(share, length(step)) else NA_real_,
                        "user")
    }
    if (is.null(steps)) {
      if (process == "catch") {
        new <- pulses(NA_integer_)
        new$fraction_end <- fraction_end
        tm <- .opal_replace_rows(tm, mine & is.na(tm$year), new, after)
        if (any(split <- tm$process == "catch" & !is.na(tm$target) & tm$target == t &
                !is.na(tm$year))) {
          # One part per data row and step (summing the shares of earlier
          # pulses), then one row per new pulse.
          old <- tm[split, , drop = FALSE]
          part <- paste(old$year, old$month, old$season, old$step, sep = "\r")
          total <- as.vector(rowsum(old$share, part, reorder = FALSE))
          old <- old[!duplicated(part), , drop = FALSE]
          old$share <- total
          rows <- old[rep(seq_len(nrow(old)), each = k), , drop = FALSE]
          rows$fraction <- rep(fraction, nrow(old))
          rows$fraction_end <- rep(fraction_end, nrow(old))
          rows$share <- rows$share * rep(share, nrow(old))
          rows$origin <- "user"
          row.names(rows) <- NULL
          tm <- .opal_replace_rows(tm, split, rows)
        }
      } else {
        tm <- .opal_replace_rows(tm, mine, pulses(NA_integer_), after)
      }
    } else {
      drop <- mine & !is.na(tm$step) & tm$step %in% steps &
        (if (process == "catch") is.na(tm$year) else TRUE)
      new <- pulses(steps)
      new$fraction_end <- rep(fraction_end, length(steps))
      tm <- .opal_replace_rows(tm, drop, new, .opal_last_row(mine) %||% after)
    }
    cfg$timing <- tm
  }
  cfg
}

# recruitment() ---------------------------------------------------------------------------

#' Set the spawning-to-settlement link
#'
#' `recruitment()` writes the rows of `cfg$recruitment` for one spawning pool
#' (CONFIG-SPEC section 5.7): when its recruits settle (`delay` steps after
#' the spawning event, at `fraction` of the settlement step), into which
#' partition group and with which share, and how recruitment deviations are
#' mapped.
#'
#' **Rows written** (origin `"user"`):
#' * `recruitment`: the pool's rows are replaced by one row per entry
#'   (`delay`, `fraction`, `group` and `share` are recycled to a common
#'   length).
#' * `parameters`: when `deviations` changes the number of recruitment
#'   deviations (`"per_step"`: one per step; `"per_year"`: one per model year;
#'   `"per_event"`: one per step and settlement time), the
#'   `recruitment_deviation` rows are rewritten (one per deviation, `init` 0,
#'   `estimate` as the existing rows) and so are the
#'   `recruitment_bias_adjustment` rows (`init` 1, or 0 where the deviations
#'   are fixed; fixed).
#'
#' With settlement at the spawning event, the default, the new engine
#' (`opal_setup(engine = "event_walk")`) runs every `deviations`; that of opal
#' 0.2.0 runs `"per_step"` only. Other rows are kept, and `opal_setup()` reports
#' the stage that adds them (stage 7).
#'
#' **Deviations per year** (`"per_year"`): all steps of a model year take one
#' deviation, so `sigma_r` is the standard deviation of a whole year. One
#' deviation for the four quarters of a year varies recruitment of the year more
#' than four independent ones with the same `sigma_r`, whose errors partly
#' cancel: a `sigma_r` of 0.6 for quarters is about 0.32 for years.
#'
#' @param cfg An [opal_config()] object.
#' @param pool The spawning pool (a pool of `cfg$spawning`).
#' @param delay Steps from spawning to settlement, whole numbers `>= 0`.
#' @param fraction Settlement fraction of the settlement step, in `[0, 1]`;
#'   `NULL` uses the pool's spawning fraction.
#' @param group Partition groups the recruits enter.
#' @param share Share of the pool's output in each entry, summing to 1.
#' @param deviations `"per_step"`, `"per_year"` or `"per_event"`. Random effects
#'   are chosen elsewhere: `parameter_values(cfg, "recruitment_deviation",
#'   random = TRUE)`.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#' cfg <- recruitment(cfg, deviations = "per_year")
#' cfg$recruitment
#' sum(cfg$parameters$parameter == "recruitment_deviation")
#' @export
recruitment <- function(cfg, pool = "stock", delay = 0L, fraction = NULL, group = "all",
                        share = 1, deviations = "per_step") {
  verb <- "recruitment"
  .opal_verb_cfg(cfg, verb)
  pool <- .opal_verb_string(verb, pool, "pool")
  .opal_verb_targets(verb, pool, "spawning pool", .opal_config_pools(cfg))
  deviations <- .opal_verb_option(verb, deviations, "deviation map",
                                  .opal_structure_options$recruitment_deviations)
  if (is.null(fraction)) {
    tm <- cfg$timing
    i <- which(tm$process == "spawning" & tm$target %in% pool & is.na(tm$step))
    fraction <- if (length(i)) tm$fraction[i[1]] else 1
  }
  lengths <- c(length(delay), length(fraction), length(group), length(share))
  n <- max(lengths)
  if (any(lengths == 0L) || any(n %% lengths != 0L) || any(!lengths %in% c(1L, n))) {
    .opal_verb_value(verb, "delay, fraction, group and share", "of length 1 or one common length")
  }
  if (!.opal_verb_whole(delay) || any(delay < 0)) {
    .opal_verb_value(verb, "delay", "whole numbers of steps >= 0")
  }
  if (!is.numeric(fraction) || anyNA(fraction) || any(fraction < 0 | fraction > 1)) {
    .opal_abort("verb_fraction", sprintf(
      "recruitment(): fraction must be in [0, 1] (1: the step boundary after ageing); got %s.",
      paste(format(fraction), collapse = ", ")))
  }
  .opal_verb_targets(verb, group, "partition group", .opal_config_groups(cfg))
  if (!is.numeric(share) || anyNA(share) || any(share < 0)) {
    .opal_verb_value(verb, "share", "numbers >= 0")
  }
  share <- rep_len(as.numeric(share), n)
  if (abs(sum(share) - 1) > 1e-8) {
    .opal_abort("verb_share", sprintf("recruitment(): shares for '%s' sum to %s, not 1.", pool,
                                      format(signif(sum(share), 6))))
  }
  rows <- .opal_data_frame(list(
    pool = rep(pool, n), delay = rep_len(as.integer(delay), n),
    fraction = rep_len(as.numeric(fraction), n), group = rep_len(group, n), share = share,
    deviations = rep(deviations, n), origin = rep("user", n)), n)
  key <- paste(rows$delay, rows$fraction, rows$group, sep = "\r")
  if (anyDuplicated(key)) .opal_verb_value(verb, "delay, fraction and group", "distinct entries")
  cfg$recruitment <- .opal_replace_rows(cfg$recruitment, cfg$recruitment$pool == pool, rows)

  # Recruitment deviations: one per deviation of the new map.
  n_step <- .opal_n_step(cfg)
  n_dev <- switch(deviations, per_step = n_step,
                  per_year = length(unique(cfg$calendar$year)),
                  per_event = n_step * nrow(unique(rows[c("delay", "fraction")])))
  p <- cfg$parameters
  dev <- p$parameter == "recruitment_deviation"
  if (sum(dev) != n_dev) {
    dt <- .opal_setting(cfg, "dt")
    estimate <- if (any(dev)) p$estimate[dev][1] else TRUE
    new <- rbind(
      .opal_parameter_rows("recruitment_deviation", "recruitment_deviation", rep(0, n_dev), dt,
                           index = seq_len(n_dev), estimate = estimate, origin = "user"),
      # Fixed (at 0) deviations have no variance to correct for (#359).
      .opal_parameter_rows("recruitment_deviation", "recruitment_bias_adjustment",
                           rep(as.numeric(estimate), n_dev), dt, index = seq_len(n_dev),
                           origin = "user"))
    cfg$parameters <- .opal_replace_rows(
      p, p$parameter %in% c("recruitment_deviation", "recruitment_bias_adjustment"), new)
  }
  cfg
}

# spawning() ------------------------------------------------------------------------------

#' Set the spawning contribution of a partition group
#'
#' `spawning()` writes the row of `cfg$spawning` for one partition group and
#' spawning pool (CONFIG-SPEC section 5.8): what the group contributes
#' (`"spawning_potential"` or `"mature_biomass"`) and its share of the
#' group's output in that pool.
#'
#' **Rows written** (origin `"user"`):
#' * `spawning`: the row of (`group`, `pool`), replaced or added.
#' * `timing`: with `fraction`, the pool's spawning rows are replaced by one
#'   row with `step = NA` (as [timing()]).
#' * `timing`: for a pool new to `cfg$spawning` without `fraction` and with
#'   no spawning rows, one row with `fraction = 1` (the step boundary after
#'   ageing, as `opal_config()`'s pool).
#' * `versions`, `version_map`: for a pool new to `cfg$spawning`, its
#'   stock-recruit version (named after the pool, form `"beverton_holt"`) and
#'   one `version_map` row (every step, group `"all"`).
#'
#' A new pool also needs a settlement row: call [recruitment()] for it, or
#' `opal_setup()` (#243) reports the pool (`setup_reference`).
#'
#' The shares of a group sum to 1 over pools; `opal_setup()` (#243) checks them.
#' Several pools and spawning fractions other than 1 run from stage 7.
#'
#' @param cfg An [opal_config()] object.
#' @param pool Spawning pool name.
#' @param group Partition group contributing.
#' @param fraction Spawning fraction of the step, in `[0, 1]`; `NULL` leaves
#'   the pool's timing rows unchanged.
#' @param output `"spawning_potential"` or `"mature_biomass"`.
#' @param share Share of the group's output in this pool.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- spawning(cfg, output = "mature_biomass")
#' cfg$spawning
#' @export
spawning <- function(cfg, pool = "stock", group = "all", fraction = NULL,
                     output = "spawning_potential", share = 1) {
  verb <- "spawning"
  .opal_verb_cfg(cfg, verb)
  pool <- .opal_verb_string(verb, pool, "pool")
  group <- .opal_verb_string(verb, group, "group")
  .opal_verb_targets(verb, group, "partition group", .opal_config_groups(cfg))
  output <- .opal_verb_option(verb, output, "spawning output",
                              .opal_structure_options$spawning_output)
  if (!is.numeric(share) || length(share) != 1L || is.na(share) || share < 0 || share > 1) {
    .opal_verb_value(verb, "share", "one number in [0, 1]")
  }
  new_pool <- !(pool %in% cfg$spawning$pool)
  sp <- cfg$spawning
  row <- .opal_data_frame(list(group = group, pool = pool, output = output,
                               share = as.numeric(share), origin = "user"), 1L)
  cfg$spawning <- .opal_replace_rows(sp, sp$group == group & sp$pool == pool, row)
  if (new_pool) {
    v <- cfg$versions
    if (!any(v$quantity == "stock_recruit" & v$version == pool)) {
      cfg$versions <- .opal_replace_rows(
        v, rep(FALSE, nrow(v)),
        .opal_data_frame(list(quantity = "stock_recruit", version = pool,
                              form = "beverton_holt", basis = NA_character_, deviation = "none",
                              effect = "fixed", origin = "user"), 1L),
        .opal_last_row(v$quantity == "stock_recruit"))
    }
    vm <- cfg$version_map
    if (!any(vm$quantity == "stock_recruit" & vm$target %in% pool)) {
      cfg$version_map <- .opal_replace_rows(
        vm, rep(FALSE, nrow(vm)),
        .opal_data_frame(list(quantity = "stock_recruit", target = pool, step = NA_integer_,
                              month = NA_integer_, group = .opal_default_group, version = pool,
                              origin = "user"), 1L),
        .opal_last_row(vm$quantity == "stock_recruit"))
    }
  }
  # A new pool without spawning timing spawns at the step boundary after
  # ageing (f = 1), as opal_config()'s default pool.
  if (is.null(fraction) && new_pool &&
      !any(cfg$timing$process == "spawning" & cfg$timing$target %in% pool)) {
    fraction <- 1
  }
  if (!is.null(fraction)) cfg <- timing(cfg, "spawning", pool, fraction)
  cfg
}

# weights() -------------------------------------------------------------------------------

#' Set likelihood weights and composition options
#'
#' `weights()` writes columns of `cfg$likelihood` (CONFIG-SPEC section 5.10)
#' for a data component, its targets and a partition group: whether the data
#' are used, their weight (`lambda`), the distribution, and for compositions
#' the sample-size adjustments, the robustifying constant, tail pooling and
#' the composition form. It is the `opal_config` method of
#' [stats::weights()], so loading opal masks nothing.
#'
#' **Rows written** (origin `"user"`):
#' * `likelihood`: the columns given, in the rows of (`component`, each
#'   target, `group`); a target with no row for the group gets one (with the
#'   component's defaults) after the component's last row.
#' * `parameters`: a composition `distribution` that needs a dispersion
#'   parameter (`"dirichlet"`, `"dirichlet_multinomial"`) adds the fleet's
#'   `composition_dispersion` row (`length_comp_theta` or
#'   `weight_comp_theta`, `target` the fleet, the row's `group`, `init` 1)
#'   when it has none, after the last `composition_dispersion` row (or at
#'   the end of the table); `"multinomial"` removes it, and without `target`
#'   also the rows of fleets that have no likelihood row for the component.
#'
#' The row added depends on the preset. Under the default preset it is
#' estimated with the default prior (lognormal, median 1, SD 2 of the log:
#' opal 0.2.0's normal(0, 2) on log theta), for the Dirichlet and the
#' Dirichlet-multinomial alike: the row [opal_config()] writes for its
#' default Dirichlet-multinomial (the saturating form, `"dirichlet_multinomial"`),
#' so `weights(distribution = "multinomial")`
#' and back restores the default model. Under the legacy preset it is fixed
#' at 1 with no prior, as opal 0.2.0's `log_lf_tau` and `log_wf_tau` (0 on
#' the log scale, fixed by [get_map()]). An existing row (a change between
#' the two Dirichlet distributions, or the same distribution again) is kept
#' as it is. Change it with `parameter_values(cfg, "length_comp_theta",
#' target = , estimate = )` and [priors()]. By way of the multinomial the row
#' is a new one: a start, a prior, bounds or a `share` of your own are lost and have to
#' be given again.
#'
#' **One value per target.** `lambda`, `var_adjust` and `n_cap` take a single
#' value (every target), a vector the length of `target` (in its order), or
#' a vector named by target. With `target = NULL` a vector of several values
#' must be named (the table's row order carries no meaning). A named vector sets those targets only and
#' leaves the others as they are; its names must be in `target`, or, with
#' `target = NULL`, may be any fleet (index series), which then gets a row
#' when it has none. The result is the configuration the same calls for each
#' target in a loop give. With `target = NULL` and a named vector, every
#' argument of the call (`use`, `distribution`, ...) applies to the named
#' targets only; the others keep their rows as they are. An unknown name, or a vector of another length,
#' stops with the known targets or both sizes; so do an empty vector and a
#' duplicated `target`. A target with no row gets one: a new composition row
#' takes `distribution`, `n_cap`, `add_to_comp` and `tails` from the
#' component's first fitted row, else from any row, else the preset's defaults, and with the distribution its dispersion
#' row; values given in the call override them.
#'
#' **Leaving a fleet out.** `use = FALSE` also leaves the fleet's
#' dispersion parameter (`length_comp_theta`, `weight_comp_theta`) out of
#' the fit: the table keeps the row as it is, and `opal_setup()` does not
#' estimate it while every likelihood row of the fleet's component is
#' `use = FALSE` (message `setup_dispersion_unused`); `use = TRUE` estimates
#' it again, with no further edit.
#'
#' **A likelihood for each fleet.** On the new engine (`opal_setup(engine =
#' "event_walk")`) each fleet has its own `distribution`, `n_cap`, `add_to_comp`
#' and `tails`. A case for it is a fleet whose theta of the Dirichlet-multinomial
#' ends at its upper bound: its samples scatter no more than random samples of
#' fish, which is what the multinomial says. Give that fleet the multinomial, and
#' the others keep their theta. Fleets with the Dirichlet and with the
#' Dirichlet-multinomial cannot share a theta, which means something else in each
#' (`opal_setup_share_conflict`):
#'
#' `cfg <- weights(cfg, "length_composition", target = "trawl", distribution = "multinomial")`
#'
#' The engine of opal 0.2.0 takes one value of each for all fitted fleets of a
#' component, and `opal_setup()` stops where they differ (`opal_setup_likelihood`);
#' the table holds them as written.
#'
#' **Fish outside the size range.** For samples on the model's bins, the data's
#' counts outside `min_size` to `max_size` are added to the end bins, whatever
#' `tails` is. The range does not apply to samples on bins of their own.
#' * `"accumulate"` does the same in the prediction: the end bins are minus
#'   and plus groups. Right for most models.
#' * `"truncate"` leaves the fish outside out of the prediction. Use it only
#'   when the data hold no fish outside the range, for example when fish below
#'   a minimum landing size were not sampled reliably and were left out. With
#'   fish outside, the end bins compare different things: in a simulation from
#'   the Opakapaka model (100 data sets, `sigma_R` fixed at its true value)
#'   with 5, 15 and 30% of the fish outside, B0 was 86%, 11% and 606% too high,
#'   against 1 to 2% with `"accumulate"`.
#'
#' [opal_setup()] warns (`opal_setup_truncate_tails`) when a fitted fleet has
#' fish outside the range under `"truncate"`, with the share of its fish. For
#' an [opal_from_legacy()] import the share is of the counts in its tables,
#' whose samples may have been capped before the import. A prepared data list
#' given straight to [opal_obj()] is not checked.
#'
#' On the new engine (`opal_setup(cfg, engine = "event_walk")`), under the
#' default preset, `"truncate"` leaves the fish outside the range out of the
#' data as well, so both sides compare the same bins and there is no warning.
#' The legacy preset keeps the rule above on both engines.
#'
#' **Choosing a composition likelihood.** An empty bin means something else to
#' each distribution.
#' * The multinomial reads the fish that there are; with the default
#'   `add_to_comp` an empty bin adds next to nothing.
#' * The Dirichlet-multinomial reads a trace of fish in an empty bin as
#'   evidence. Keep the small default of `add_to_comp`: a large one biases the
#'   fit.
#' * The Dirichlet cannot have a proportion of 0. An empty bin gets
#'   `add_to_comp`, which then counts as a measured proportion: the smaller the
#'   constant, the smaller the sample size that such a sample seems to support.
#'   For example, with expected shares of 0.10, 0.33, 0.41, 0.155 and 0.005 in
#'   five bins and 0.10, 0.35, 0.40, 0.15 and 0 observed, the sample supports a
#'   sample size of 315 with a constant of 1e-3, 81 with 1e-5 and 37 with 1e-8,
#'   and 1,454 with the last two bins pooled. These are the numbers of the new
#'   engine (`opal_setup(cfg, engine = "event_walk")`), which adds the constant
#'   once; that of opal 0.2.0 adds it twice.
#'   So pool the tails (`min_size` and `max_size` with `tails = "accumulate"`),
#'   use wider bins when bins in the middle are empty, or choose the constant
#'   knowing this. With an empty bin and `add_to_comp = 0` the likelihood is
#'   not finite, and [opal_setup()] stops.
#'
#' The Dirichlet is a density of proportions, the other two are probabilities
#' of numbers of fish, so objective values of a model with the one and with the
#' other cannot be compared.
#'
#' @param object An [opal_config()] object.
#' @param component `"index"`, `"length_composition"`,
#'   `"weight_composition"`, `"recruitment"`, `"initial_recruitment"`,
#'   `"prior"` or `"penalty"` (`"catch"` is reserved).
#' @param target Index series (index) or fleets (compositions); `NULL` for
#'   every row of the component and group. Must be `NULL` for the scalar
#'   components.
#' @param group Partition group whose data the rows cover.
#' @param lambda Likelihood weight, `>= 0`: one value for every target, one
#'   per target (in `target` order), or a vector named by target (see
#'   below).
#' @param var_adjust Compositions: effective sample size divisor, `> 0`; one
#'   value per target as for `lambda`.
#' @param n_cap Compositions: cap on the sample size before `var_adjust`
#'   (`NA` for none); one value per target as for `lambda`.
#' @param distribution Index `"lognormal"`; compositions `"multinomial"`,
#'   `"dirichlet"` or `"dirichlet_multinomial"`, the saturating
#'   Dirichlet-multinomial (SS3 `CompError 2`: concentration theta x the
#'   predicted proportions, effective sample size n (1 + theta) / (n + theta),
#'   at most 1 + theta). The linear form (SS3 `CompError 1`) is reserved as
#'   `"dirichlet_multinomial_linear"` and is not available yet.
#'   Its counts are rounded to whole numbers, which can narrow small samples;
#'   [opal_setup()] names the fitted fleets where this is noticeable
#'   (`opal_setup_dm_integerization`).
#'   See "Choosing a composition likelihood".
#' @param use `FALSE` leaves the target's data out of the likelihood.
#' @param add_to_comp Compositions: constant added to proportions, `>= 0`. On
#'   this engine the predicted side adds it to the predicted catch in the
#'   model's number unit (`count_units`) before normalising, not to proportions,
#'   so its effect depends on that unit; the correction is planned for stage 1b
#'   (#352). On the new engine (`opal_setup(cfg, engine = "event_walk")`),
#'   under the default preset, it is added to proportions: observed and
#'   predicted for the multinomial and the Dirichlet, only predicted for the
#'   Dirichlet-multinomial, which reads a trace of fish in an empty bin as
#'   evidence. Stock Synthesis adds it to the data of that one as well.
#' @param min_size,max_size Compositions: lower edges of the first and last
#'   model bins kept (`NA`: the grid's ends).
#' @param tails Compositions: what the prediction does with fish outside
#'   `min_size` to `max_size`; `"accumulate"` (default) or `"truncate"`. See
#'   "Fish outside the size range".
#' @param form Compositions: `"auto"`, `"snapshot"` or `"catch_weighted"`.
#' @param length_time Compositions: `"observation"` or `"pulse"`.
#' @param ... Not used; must be empty.
#' @return The configuration.
#' @family configuration verbs
#' @importFrom stats weights
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   compositions = data.frame(fleet = "longline", type = "length", year = 2002,
#'                             bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
#'                             count = c(5, 12, 4)))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- weights(cfg, "length_composition", "longline", var_adjust = 2,
#'                distribution = "dirichlet_multinomial")
#' cfg$likelihood[1, c("target", "distribution", "var_adjust")]
#' cfg$parameters[cfg$parameters$quantity == "composition_dispersion", 1:7]
#' # One value per fleet: by name, or in `target` order.
#' dat2 <- opal_data(
#'   catch = data.frame(fleet = rep(c("longline", "seine"), each = 3),
#'                      year = rep(2001:2003, 2), value = c(120, 135, 110, 50, 60, 55),
#'                      units = "t"),
#'   compositions = data.frame(fleet = rep(c("longline", "seine"), each = 3),
#'                             type = "length", year = 2002,
#'                             bin_lower = rep(c(50, 60, 70), 2),
#'                             bin_upper = rep(c(60, 70, 80), 2),
#'                             count = c(5, 12, 4, 6, 9, 3)))
#' cfg2 <- opal_config(dat2, dt = 1, catch_method = "harvest_rate")
#' cfg2 <- weights(cfg2, "length_composition", var_adjust = c(longline = 0.4, seine = 1.1))
#' cfg2$likelihood[cfg2$likelihood$component == "length_composition",
#'                 c("target", "var_adjust")]
#' # On the new engine one fleet can have another likelihood; its theta goes with it.
#' cfg2 <- weights(cfg2, "length_composition", "seine", distribution = "multinomial")
#' cfg2$parameters[cfg2$parameters$quantity == "composition_dispersion", 1:7]
#' @references The cap `n_cap` follows that of MULTIFAN-CL:
#'
#'   Fournier, D.A., Hampton, J. and Sibert, J.R. 1998. MULTIFAN-CL: a
#'   length-based, age-structured model for fisheries stock assessment, with
#'   application to South Pacific albacore, *Thunnus alalunga*. Can. J. Fish.
#'   Aquat. Sci. 55: 2105-2116. \doi{10.1139/f98-100}
#' @export
weights.opal_config <- function(object, component, target = NULL, group = "all", lambda = NULL,
                                var_adjust = NULL, n_cap = NULL, distribution = NULL,
                                use = NULL, add_to_comp = NULL, min_size = NULL,
                                max_size = NULL, tails = NULL, form = NULL,
                                length_time = NULL, ...) {
  verb <- "weights"
  cfg <- object
  if (...length()) {
    .opal_abort("verb_value", sprintf(
      "weights(): unknown argument(s) %s; see ?weights.opal_config.",
      .opal_enumerate(names(list(...)) %||% "(unnamed)", quote = TRUE)))
  }
  component <- .opal_verb_option(verb, component, "likelihood component",
                                 setdiff(names(.opal_likelihood_components), "catch"))
  spec <- .opal_likelihood_components[[component]]
  composition <- component %in% c("length_composition", "weight_composition")
  group <- .opal_verb_string(verb, group, "group")
  .opal_verb_targets(verb, group, "partition group", .opal_config_groups(cfg))
  lk <- cfg$likelihood
  if (is.na(spec$target)) {
    if (!is.null(target)) .opal_verb_value(verb, "target", sprintf("NULL for %s", component))
    targets <- NA_character_
  } else if (is.null(target)) {
    targets <- unique(lk$target[lk$component == component & lk$group == group])
    # With no rows yet, the targets come from a named vector (below).
    named <- any(vapply(list(lambda, var_adjust, n_cap), function(x) !is.null(names(x)), logical(1)))
    if (!length(targets) && !named) {
      .opal_abort("verb_no_rows", sprintf(
        "weights(): `likelihood` has no %s rows for group '%s'; name the targets (`target`, or values named by target).",
        component, group))
    }
  } else {
    known <- if (spec$target == "index") .opal_config_indices(cfg) else .opal_config_fleets(cfg)
    if (is.character(target) && anyDuplicated(target)) {
      .opal_verb_value(verb, "target", "distinct targets (one value per target takes them by position)")
    }
    targets <- unique(.opal_verb_targets(verb, target, if (spec$target == "index")
      "index series" else "fleet", known))
  }

  # Values.
  composition_only <- c("var_adjust", "n_cap", "add_to_comp", "min_size", "max_size", "tails",
                        "form", "length_time")
  given <- list(lambda = lambda, var_adjust = var_adjust, n_cap = n_cap,
                distribution = distribution, use = use, add_to_comp = add_to_comp,
                min_size = min_size, max_size = max_size, tails = tails, form = form,
                length_time = length_time)
  given <- given[!vapply(given, is.null, logical(1))]
  if (!length(given)) {
    .opal_verb_value(verb, "...", "at least one of lambda, var_adjust, n_cap, distribution, use, add_to_comp, min_size, max_size, tails, form or length_time")
  }
  for (name in intersect(names(given), composition_only)) {
    if (!composition) .opal_verb_value(verb, name, "NULL except for compositions")
  }
  if (!is.null(distribution)) {
    if (is.null(spec$distributions)) .opal_verb_value(verb, "distribution", sprintf("NULL for %s", component))
    .opal_verb_option(verb, distribution, sprintf("%s distribution", gsub("_", " ", component)),
                      spec$distributions)
  }
  .opal_verb_logical(verb, use, "use")
  num <- function(x, name, ok, rule, na_ok = FALSE) {
    x <- .opal_verb_numeric(verb, x, name, na_ok = na_ok, rule = rule)
    if (!is.null(x) && !is.na(x) && !ok(x)) .opal_verb_value(verb, name, rule)
    x
  }
  # lambda, var_adjust and n_cap take one value per target: one value (all
  # targets), one per target in `targets` order, or a vector named by target.
  vec <- function(x, name, ok, rule, na_ok = FALSE) {
    if (is.null(x)) return(NULL)
    if (!length(x)) {
      .opal_verb_value(verb, name, sprintf("%s, not empty (one value, one per target, or named by target)", rule))
    }
    nm <- names(x)
    if (!is.null(nm) && (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm))) {
      .opal_verb_value(verb, name, sprintf("%s, one value per target (a vector named by distinct targets, or unnamed)",
                                           rule))
    }
    if (na_ok && is.logical(x) && all(is.na(x))) x <- as.numeric(x)
    if (!is.numeric(x) || (!na_ok && anyNA(x)) || any(!is.finite(x[!is.na(x)])) ||
        any(!is.na(x) & !ok(x))) {
      .opal_verb_value(verb, name, rule)
    }
    y <- as.numeric(x)
    names(y) <- nm
    y
  }
  given$lambda <- vec(lambda, "lambda", function(x) x >= 0, "numbers >= 0")
  given$var_adjust <- vec(var_adjust, "var_adjust", function(x) x > 0, "numbers > 0")
  given$n_cap <- vec(n_cap, "n_cap", function(x) x > 0, "numbers > 0, or NA for no cap",
                     na_ok = TRUE)
  per_target <- intersect(c("lambda", "var_adjust", "n_cap"), names(given))
  # Resolve each per-target argument to one value (or none) for every target.
  # A named vector names fleets (index series) of `target`; with no `target`
  # it may also name others, which get rows.
  values <- list()
  for (name in per_target) {
    x <- given[[name]]
    if (!is.null(names(x))) {
      if (is.na(spec$target)) .opal_verb_value(verb, name, sprintf("one unnamed number for %s", component))
      known_targets <- if (spec$target == "index") .opal_config_indices(cfg) else .opal_config_fleets(cfg)
      kind <- if (spec$target == "index") "index series" else "fleet"
      if (is.null(target)) {
        .opal_verb_targets(verb, names(x), kind, known_targets)
        targets <- union(targets, names(x))
      } else if (length(bad <- setdiff(names(x), targets))) {
        .opal_abort("verb_unknown_target", sprintf(
          "%s(): `%s` names '%s', which is not in `target`; `target`: %s.", verb, name, bad[1],
          .opal_enumerate(targets, max = 20L, quote = TRUE)))
      }
      values[[name]] <- as.list(x)
    } else if (length(x) == 1L) {
      values[[name]] <- NULL
    } else {
      if (is.na(spec$target)) {
        .opal_verb_value(verb, name, sprintf("one number for %s", component))
      }
      if (is.null(target)) {
        .opal_verb_value(verb, name, sprintf(
          "one number, or named by %s when `target` is NULL (rows have no order of their own); name the values (e.g. `c(%s = %s)`) or give `target`",
          if (spec$target == "index") "index series" else "fleet",
          if (length(targets) && !is.na(targets[1])) targets[1] else
            (if (spec$target == "index") .opal_config_indices(cfg) else .opal_config_fleets(cfg))[1],
          format(x[1])))
      }
      if (length(x) != length(targets)) {
        .opal_abort("verb_value", sprintf(
          "%s(): `%s` has %d values but there %s %d target%s (%s); give one value, one per target in order, or a vector named by target.",
          verb, name, length(x), if (length(targets) == 1L) "is" else "are", length(targets),
          if (length(targets) == 1L) "" else "s", .opal_enumerate(targets, max = 20L, quote = TRUE)))
      }
      values[[name]] <- as.list(stats::setNames(unname(x), targets))
    }
  }
  given$add_to_comp <- num(add_to_comp, "add_to_comp", function(x) x >= 0, "one number >= 0")
  given$min_size <- num(min_size, "min_size", function(x) x >= 0,
                        "one number >= 0, or NA for the grid's first bin", na_ok = TRUE)
  given$max_size <- num(max_size, "max_size", function(x) x >= 0,
                        "one number >= 0, or NA for the grid's last bin", na_ok = TRUE)
  for (name in c("tails", "form", "length_time")) {
    if (!is.null(given[[name]])) {
      .opal_verb_option(verb, given[[name]], gsub("_", " ", name), .opal_likelihood_options[[name]])
    }
  }
  given <- given[!vapply(given, is.null, logical(1))]

  only <- NULL
  if (is.null(target) && !is.na(spec$target)) {
    only <- unique(unlist(lapply(values, names)))
  }
  for (t in targets) {
    lk <- cfg$likelihood
    i <- lk$component == component & lk$group == group &
      (if (is.na(t)) is.na(lk$target) else (!is.na(lk$target) & lk$target == t))
    dist_t <- distribution
    if (!any(i)) {
      row <- .opal_likelihood_rows(component, t, group = group, origin = "user")
      # A new composition row takes the columns that 0.2.0's engine has once for a
      # component (distribution, n_cap, add_to_comp, tails)
      # from the component's fitted (use = TRUE) rows, else from any row,
      # else the preset's defaults; a value given in this call overrides it.
      # With the distribution goes its dispersion row (below).
      same <- which(lk$component == component & lk$group == group)
      if (composition && length(same)) {
        from <- if (any(lk$use[same] %in% TRUE)) same[lk$use[same] %in% TRUE][1] else same[1]
        for (column in c("distribution", "n_cap", "add_to_comp", "tails")) row[[column]] <- lk[[column]][from]
      } else if (composition) {
        # No sibling: the preset's default, as opal_config() writes it
        # (Dirichlet-multinomial under the default preset), whatever the order
        # the targets come in.
        if (.opal_setting(cfg, "preset") == "default") row$distribution <- "dirichlet_multinomial"
      }
      if (composition && is.null(distribution)) dist_t <- row$distribution
      lk <- .opal_replace_rows(lk, rep(FALSE, nrow(lk)), row,
                               .opal_last_row(lk$component == component))
      i <- lk$component == component & lk$group == group &
        (if (is.na(t)) is.na(lk$target) else (!is.na(lk$target) & lk$target == t))
    }
    # With `target = NULL` and a named vector, every argument applies to the
    # named targets only: the others are left as they are.
    if (!is.null(only) && !(t %in% only)) next
    written <- FALSE
    for (name in names(given)) {
      v <- if (name %in% names(values)) values[[name]][[t]] else given[[name]]
      if (!is.null(v)) {
        lk[[name]][i] <- v
        written <- TRUE
      }
    }
    if (!written) next
    if (any(!is.na(lk$min_size[i]) & !is.na(lk$max_size[i]) & lk$min_size[i] > lk$max_size[i])) {
      .opal_verb_value(verb, "min_size", "at most max_size")
    }
    lk$origin[i] <- "user"
    cfg$likelihood <- lk

    # Dispersion rows of the Dirichlet distributions.
    if (composition && !is.null(dist_t)) {
      parameter <- if (component == "length_composition") "length_comp_theta" else
        "weight_comp_theta"
      p <- cfg$parameters
      have <- p$quantity == "composition_dispersion" & p$parameter == parameter &
        !is.na(p$target) & p$target == t & p$group == group
      # One rule per preset (project lead, 2026-12-15): under the default
      # preset every dispersion row is estimated with the default prior,
      # under the legacy preset fixed with none. Only rows weights() adds are
      # written; an existing row (Dirichlet <-> Dirichlet-multinomial) is
      # kept as it is, so the user's parameter_values() edits survive.
      if (dist_t == "multinomial") {
        if (any(have)) cfg$parameters <- .opal_replace_rows(p, have, p[0, , drop = FALSE])
      } else if (!any(have)) {
        cfg$parameters <- .opal_replace_rows(
          p, rep(FALSE, nrow(p)),
          .opal_form_priors(cfg, .opal_parameter_rows(
            "composition_dispersion", parameter, 1, .opal_setting(cfg, "dt"), target = t,
            group = group, origin = "user",
            estimate = .opal_setting(cfg, "preset") == "default")),
          .opal_last_row(p$quantity == "composition_dispersion"))
      }
    }
    # For the whole component, the multinomial also removes the theta rows of fleets without
    # a likelihood row (an import may hold them), which nothing else would map off.
    if (composition && is.null(target) && identical(distribution, "multinomial")) {
      p <- cfg$parameters
      orphan <- p$quantity == "composition_dispersion" &
        p$parameter == spec$parameters &
        p$group == group & !is.na(p$target) &
        !(p$target %in% cfg$likelihood$target[cfg$likelihood$component == component])
      if (any(orphan)) cfg$parameters <- .opal_replace_rows(p, orphan, p[0, , drop = FALSE])
    }
  }
  cfg
}

# priors() and parameter_values() ----------------------------------------------------------

#' Set priors on parameters
#'
#' `priors()` writes the prior columns of matched rows of `cfg$parameters`
#' (CONFIG-SPEC section 5.9): `prior`, `prior_par1`, `prior_par2` and
#' `prior_lambda`. Rows are matched by `parameter` and, when given, by
#' `quantity`, `version`, `target`, `group` and `index`; vectors of
#' `par1`, `par2` or `lambda` apply to the matched rows in table order.
#'
#' Priors are in table units (fishery terms): normal (mean, SD), lognormal
#' (median, SD of log), student (location, scale; 3 df) or beta (mean,
#' precision). A log-transformed parameter (e.g. `catchability`, `B0`,
#' growth rates) takes only a lognormal prior (a normal prior on its
#' estimation scale); `opal_setup()` (#243) rejects other combinations.
#'
#' A normal prior on recruitment deviations that are random effects or sampled is a
#' second density beside that of `sigma_r`, and on the new engine their bias adjustment
#' follows both. `sigma_r` has to be fixed then. The adjustment does not follow a prior
#' of another form. A mean other than 0 moves mean recruitment off the
#' curve.
#'
#' **Rows written:** `parameters`: `prior`, `prior_par1`, `prior_par2`,
#' `prior_lambda` and `origin = "user"` of the matched rows. `prior = "none"`
#' sets `prior_par1` and `prior_par2` to `NA`.
#'
#' @param cfg An [opal_config()] object.
#' @param parameter Parameter name (column `parameter`), e.g.
#'   `"catchability"` or `"selectivity"`.
#' @param target,version Keys of the rows (per-target or versioned
#'   parameters); `NULL` matches any.
#' @param prior `"none"`, `"normal"`, `"lognormal"`, `"logitnormal"` (a
#'   probability on its logit scale: `par1` in (0, 1), `par2` the SD on the
#'   logit scale), `"student"` or `"beta"`. Selectivity takes `"normal"`
#'   (locations), `"lognormal"` (widths, offsets, shapes) and `"logitnormal"`
#'   (probabilities); Student and beta are reserved for it.
#' @param par1,par2 Prior parameters in table units: one value, or one per
#'   matched row. `par1 = "init"` centres each row's prior on its `init`.
#' @param lambda Prior weight, `>= 0` (one, or one per matched row).
#' @param index Elements (column `index`); `NULL` matches any. For a
#'   step-indexed parameter (a quantity's deviations and
#'   `recruitment_bias_adjustment`) `index` is the **model step**
#'   (`cfg$calendar$step`), not a year; with
#'   [recruitment()]`(deviations = "per_year")` it is the number of the model year.
#' @param years,step_in_year For step-indexed parameters, instead of
#'   `index`: the model years (`cfg$calendar$year`) of the rows and, with
#'   `dt < 1`, the step within the year (`cfg$calendar$step_in_year`, `1` to
#'   `1 / dt`); `years` alone matches every step of the year. `step_in_year`
#'   does not apply to the recruitment deviations of whole years. A year or step
#'   outside the model, a parameter that is not step-indexed, deviations of
#'   several settlements in a step (`"per_event"`, see [recruitment()]), and
#'   `index` given with either are errors. Values given for the matched rows (`init`,
#'   `lower`, ...) are in table order, as with `index`, not paired with
#'   `years`.
#' @param quantity Quantity (e.g. `"selectivity_length"` or
#'   `"selectivity_age"`, which share the parameter name `"selectivity"`);
#'   `NULL` matches any.
#' @param group Partition group; `NULL` matches any.
#' @param slot Selectivity slot names of the version's form (e.g.
#'   `"peak"`, `c("peak", "plateau_fraction")`; case-sensitive, no
#'   duplicates), instead of `index`. Values given with several names are
#'   matched to the names in the order given. A name must exist in the form
#'   of every matched version. For `selectivity_age` the names are the age ones
#'   (`a50`, `a95_minus_a50`, `ascending_a50`, ...); the length names are
#'   accepted too. The values are in the slot's natural unit
#'   (a length in `length_units`, an age in years, a width, a shape or a
#'   probability); see `dev/CONFIG-SPEC.md` section 5.12a.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' # opal 0.2.0's default prior on q: normal on log(q), SD 1.5, centred on
#' # the start value.
#' cfg <- priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5)
#' # A prior on the recruitment deviations of one model year:
#' cfg <- priors(cfg, "recruitment_deviation", years = 2002, prior = "normal",
#'               par1 = 0, par2 = 0.6)
#' cfg$parameters[1, c("parameter", "init", "prior", "prior_par1", "prior_par2")]
#' @export
priors <- function(cfg, parameter, target = NULL, version = NULL, prior, par1 = NULL,
                   par2 = NULL, lambda = 1, index = NULL, quantity = NULL, group = NULL,
                   slot = NULL, years = NULL, step_in_year = NULL) {
  verb <- "priors"
  .opal_verb_cfg(cfg, verb)
  matched <- NULL
  if (is.null(slot)) {
    i <- .opal_parameter_match(cfg, verb, parameter, quantity, version, target, group, index,
                               years, step_in_year)
  } else {
    if (!is.null(years) || !is.null(step_in_year)) {
      .opal_verb_value(verb, if (!is.null(years)) "years" else "step_in_year",
                       "NULL with `slot` (selectivity is not indexed by step)")
    }
    matched <- .opal_parameter_match_slot(cfg, verb, parameter, quantity, version, target, group,
                                          index, slot)
    i <- matched$i
  }
  n <- sum(i)
  if (missing(prior)) .opal_verb_value(verb, "prior", "given")
  prior <- .opal_verb_option(verb, prior, "prior", c("none", "normal", "lognormal", "logitnormal",
                                                     "student", "beta"))
  if (prior %in% c("student", "beta") && any(cfg$parameters$parameter[i] == "selectivity")) {
    .opal_verb_value(verb, "prior", sprintf(
      "\"normal\", \"lognormal\" or \"logitnormal\" for selectivity (\"%s\" is reserved until stage 1b)",
      prior))
  }
  if (!is.null(matched)) {
    if (!is.character(par1)) par1 <- .opal_slot_values(verb, par1, "par1", matched, slot)
    par2 <- .opal_slot_values(verb, par2, "par2", matched, slot)
    lambda <- .opal_slot_values(verb, lambda, "lambda", matched, slot)
  }
  lambda <- .opal_verb_numeric(verb, lambda, "lambda", n, rule = "numbers >= 0")
  if (any(lambda < 0)) .opal_verb_value(verb, "lambda", "numbers >= 0")
  p <- cfg$parameters
  if (prior == "none") {
    if (!is.null(par1) || !is.null(par2)) .opal_verb_value(verb, "par1 and par2", "NULL for prior \"none\"")
    par1 <- NA_real_
    par2 <- NA_real_
  } else {
    if (identical(par1, "init")) par1 <- p$init[i]
    par1 <- .opal_verb_numeric(verb, par1, "par1", n, rule = "a number, or \"init\"")
    par2 <- .opal_verb_numeric(verb, par2, "par2", n, rule = "a number")
    if (is.null(par1) || is.null(par2)) .opal_verb_value(verb, "par1 and par2", sprintf("given for prior \"%s\"", prior))
  }
  p$prior[i] <- prior
  p$prior_par1[i] <- par1
  p$prior_par2[i] <- par2
  p$prior_lambda[i] <- lambda
  p$origin[i] <- .opal_origin_by_user(p[i, ])
  cfg$parameters <- p
  cfg
}

#' Set starting values, bounds, estimation and phases of parameters
#'
#' `parameter_values()` writes `init`, `lower`, `upper`, `estimate`, `phase`
#' and `random` of matched rows of `cfg$parameters` (CONFIG-SPEC section 5.9), in
#' table units (fishery terms, see [opal_config_parameters]). Rows are
#' matched as in [priors()]: by `parameter` and, when given, `quantity`,
#' `version`, `target`, `group` and `index`; vectors apply to the matched
#' rows in table order.
#'
#' **Rows written:** `parameters`: the columns given, and `origin = "user"`,
#' of the matched rows. Values are checked by `opal_setup()` (#243) (e.g. `init`
#' inside its bounds). Two other things follow, each with a message:
#'
#' * **Bias adjustment of deviations.** A recruitment or initial-age deviation
#'   that the call leaves fixed at 0 (`estimate` or `init` given) gets a bias
#'   adjustment of 0: it has no variance to correct for. One that was fixed at 0
#'   with an adjustment of 0 and is estimated again, or fixed at another value,
#'   gets 1. Any other adjustment stays. So a ramp is not kept through fixing
#'   a deviation at 0 and freeing it: fixing writes 0, freeing 1. Nor through
#'   fixing at 0 and then giving a value: that sets the adjustment to 1. Only
#'   the matched deviations are changed; rows that the call adds are 1 for the
#'   others. Without `initial_bias_adjustment` rows the model takes 0, also for
#'   an initial-age deviation given another value. A
#'   configuration without recruitment bias adjustment rows (1 everywhere) gets
#'   them when recruitment deviations are fixed at 0.
#' * **Default priors.** Under the default preset, a prior that is still the
#'   default one (the default type and SD, weight 1, centred on the old starting
#'   value) is centred on the new `init`. Any other prior stays. A prior set
#'   with [priors()] that is identical to the default one cannot be told apart
#'   and moves too. To centre a moved prior elsewhere, set it with [priors()]
#'   (e.g. `par1` the old value). The message names the rows; its condition
#'   (class `opal_verb_prior_moved`) carries in `restore` the [priors()] call
#'   that centres the first of them on its old value again.
#'
#' @inheritParams priors
#' @param init Starting (or fixed) value. For `"fecundity"`, `NA` restores the
#'   default, the weight of the fish (see [biology()]), at the elements that have it.
#' @param lower,upper Bounds (`-Inf`, `Inf` for none).
#' @param estimate `TRUE` to estimate, `FALSE` to fix at `init`.
#' @param phase First phase in which the element is free (`NA` is phase 1).
#' @param random `TRUE` to make the estimated elements random effects, which are
#'   integrated out, `FALSE` for fixed effects. All estimated elements of a
#'   parameter must be the same. It is meant for recruitment and initial deviations;
#'   with random recruitment deviations (`"recruitment_deviation"`) `sigma_r` can be
#'   estimated. `"catchability"` can be integrated out beside them, with a flat prior on
#'   its logarithm where it has no prior. Any other parameter has its prior as its
#'   density: a message says so, and [opal_setup()] stops when there is none
#'   (`opal_setup_random_density`). An element that is not estimated stays fixed.
#' @return The configuration.
#' @seealso [opal_parameter_names()] for all names of parameters.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- parameter_values(cfg, "catchability", init = 0.5, lower = 0.01, upper = 5)
#' cfg <- parameter_values(cfg, "recruitment_deviation", estimate = FALSE)
#' # Step-indexed rows by model year (`index` is the model step):
#' cfg <- parameter_values(cfg, "recruitment_deviation", years = 2002, estimate = TRUE)
#' # Recruitment deviations as random effects:
#' cfg <- parameter_values(cfg, "recruitment_deviation", random = TRUE)
#' cfg$parameters[1:2, c("parameter", "version", "index", "init", "lower", "upper", "estimate")]
#' @export
parameter_values <- function(cfg, parameter, target = NULL, version = NULL, init = NULL,
                             lower = NULL, upper = NULL, estimate = NULL, phase = NULL,
                             index = NULL, quantity = NULL, group = NULL, slot = NULL,
                             years = NULL, step_in_year = NULL, random = NULL) {
  verb <- "parameter_values"
  .opal_verb_cfg(cfg, verb)
  matched <- NULL
  if (is.null(slot)) {
    i <- .opal_parameter_match(cfg, verb, parameter, quantity, version, target, group, index,
                               years, step_in_year)
  } else {
    if (!is.null(years) || !is.null(step_in_year)) {
      .opal_verb_value(verb, if (!is.null(years)) "years" else "step_in_year",
                       "NULL with `slot` (selectivity is not indexed by step)")
    }
    matched <- .opal_parameter_match_slot(cfg, verb, parameter, quantity, version, target, group,
                                          index, slot)
    i <- matched$i
  }
  n <- sum(i)
  if (!is.null(matched)) {
    init <- .opal_slot_values(verb, init, "init", matched, slot)
    lower <- .opal_slot_values(verb, lower, "lower", matched, slot)
    upper <- .opal_slot_values(verb, upper, "upper", matched, slot)
    estimate <- .opal_slot_values(verb, estimate, "estimate", matched, slot)
    phase <- .opal_slot_values(verb, phase, "phase", matched, slot)
    random <- .opal_slot_values(verb, random, "random", matched, slot)
  }
  if (is.null(init) && is.null(lower) && is.null(upper) && is.null(estimate) && is.null(phase) &&
      is.null(random)) {
    .opal_verb_value(verb, "...", "at least one of init, lower, upper, estimate, phase or random")
  }
  # NA restores the default fecundity, which opal_setup() calculates, at each element with it.
  takes_na <- identical(parameter, "fecundity") && is.null(cfg$legacy) &&
    (is.numeric(init) || is.logical(init))
  restore <- if (takes_na) is.na(init) & !is.nan(init) else FALSE
  init <- .opal_verb_numeric(verb, if (any(restore)) replace(init, restore, 0) else init, "init",
                             n, rule = "a finite number")
  if (any(restore)) init[restore] <- NA
  lower <- .opal_verb_numeric(verb, lower, "lower", n, finite = FALSE, rule = "a number (-Inf for none)")
  upper <- .opal_verb_numeric(verb, upper, "upper", n, finite = FALSE, rule = "a number (Inf for none)")
  estimate <- .opal_verb_logical(verb, estimate, "estimate", n)
  random <- .opal_verb_logical(verb, random, "random", n)
  if (!is.null(phase)) {
    ok <- is.numeric(phase) || all(is.na(phase))
    ok <- ok && length(phase) %in% c(1L, n) &&
      all(is.na(phase) | (phase == round(phase) & phase >= 1))
    if (!ok) .opal_verb_value(verb, "phase", "whole numbers >= 1, or NA (phase 1)")
    phase <- as.integer(phase)
  }
  default_prior <- if (!is.null(init)) .opal_has_default_prior(cfg, i)
  p <- cfg$parameters
  old <- p
  if (!is.null(init)) p$init[i] <- init
  if (!is.null(lower)) p$lower[i] <- lower
  if (!is.null(upper)) p$upper[i] <- upper
  if (!is.null(estimate)) p$estimate[i] <- estimate
  if (!is.null(random)) {
    p$random[i] <- random
    if (any(random) && !any(p$estimate[i] & p$random[i])) {
      .opal_inform("verb_random_fixed", sprintf(paste(
        "%s(): '%s' is not estimated, so random = TRUE has no effect yet. Add estimate = TRUE to",
        "make it a random effect."), verb, parameter))
    } else if (any(random) && parameter == "catchability") {
      .opal_inform("verb_random_prior", sprintf(paste(
        "%s(): catchability will be integrated out, with a flat prior on its logarithm where it has",
        "no prior, and is no longer one of the estimates. For an estimate use random = FALSE."), verb))
    } else if (any(random) && !.opal_is_deviation(parameter)) {
      .opal_inform("verb_random_prior", sprintf(paste(
        "%s(): '%s' is not a deviation. As a random effect it is integrated out, with its prior as",
        "its density, and is no longer one of the estimates. That is another model, and it needs a",
        "prior. To estimate '%s' as usual, use estimate = TRUE and random = FALSE."),
        verb, parameter, parameter))
    }
  }
  if (!is.null(phase)) {
    p$phase[i] <- phase
    # The explicit phases table replaces the phase column when it has rows
    # (CONFIG-SPEC 5.14), e.g. after opal_from_legacy() of explicit phases.
    if (nrow(cfg$phases)) {
      .opal_inform("verb_phase_table", sprintf(
        "%s(): `phase` written, but `cfg$phases` has rows and replaces the phase column; edit `cfg$phases` (or empty it) for the phases to change.",
        verb))
    }
  }
  if (any(p$lower[i] > p$upper[i])) .opal_verb_value(verb, "lower", "at most upper")
  if (any(restore)) p$origin[i][is.na(p$init[i])] <- .opal_default_origin(cfg)
  p$origin[i] <- .opal_origin_by_user(p[i, ], valued = !is.null(init))
  if (!is.null(init) || !is.null(estimate)) p <- .opal_verb_deviation_bias(cfg, p, old, i)
  cfg$parameters <- p
  if (!is.null(init)) cfg <- .opal_verb_move_priors(cfg, default_prior)
  cfg
}

# setting() --------------------------------------------------------------------------------

# Settings fixed when the configuration is created (gap review U6): the
# calendar, the ages and the model grids set the number of per-step,
# per-age and per-bin rows, which a later change would leave stale. The
# value is how to change them.
.opal_settings_read_only <- c(
  preset = "rebuild the configuration with opal_config(preset = )",
  dt = "rebuild the configuration with opal_config(dt = )",
  first_year = "rebuild the configuration with opal_config(first_year = )",
  last_year = "rebuild the configuration with opal_config(last_year = )",
  year_start_month = "rebuild the configuration with opal_config(year_start_month = )",
  n_age = "n_age is written by opal_config(biology = ); rebuild the configuration to change it",
  min_age = "rebuild the configuration with opal_config(min_age = )",
  growth_first_age = "opal_from_legacy() writes it, and otherwise growth follows min_age: rebuild the configuration with opal_config(min_age = )",
  length_bin_start = "rebuild the configuration with opal_config(length_bins = )",
  length_bin_width = "rebuild the configuration with opal_config(length_bins = )",
  length_bin_count = "rebuild the configuration with opal_config(length_bins = )",
  weight_bin_start = "the weight grid is written by the legacy preset (opal_from_legacy(), from #242); rebuild the configuration to change it",
  weight_bin_width = "the weight grid is written by the legacy preset (opal_from_legacy(), from #242); rebuild the configuration to change it",
  weight_bin_count = "the weight grid is written by the legacy preset (opal_from_legacy(), from #242); rebuild the configuration to change it")

#' Read or change a setting
#'
#' `setting(cfg, name)` returns the value of a setting of `cfg$settings`
#' (CONFIG-SPEC section 5.2), `NULL` when it is absent; `setting(cfg, name,
#' value)` changes it. `cfg$settings` holds each value in a list column, so
#' this is easier than a direct edit, which it equals.
#'
#' **Rows written:** `settings`: the row of (`name`, `target`), replaced or
#' added (`value` a length-one value of the setting's type; whole numbers are
#' stored as integers for integer settings). The settings are then checked
#' as `opal_setup()` (#243) checks them (`setup_setting`).
#'
#' **The unit of catchability.** `setting(cfg, "catchability_unit", )` also
#' converts the `catchability` rows of `parameters` (`init`, bounds and the
#' centre of a prior), and a message gives the new values. A start that opal
#' calculated becomes that of the new unit (see [opal_config_parameters]). A
#' value that you or a fit gave is converted at the starting values of the
#' model, so that the predictions there stay the same; so is an `"uncentred"` start
#' that opal calculated before B0, the biology or selectivity was changed. Default bounds and a
#' default prior become those of the new unit, also when the start has moved since.
#' After [init_from()] the centre of a default prior stays where it was, in
#' either unit. So the model has to be complete: change the
#' unit after the biology, B0 and selectivity. When B0 or another start is
#' changed later, the start of catchability, its bounds and the centre of its
#' prior stay where they were: `form(cfg, "catchability", index,
#' "estimated")` calculates them again, without a `share` label or a prior of yours.
#' [opal_setup()] says when they are far off (`opal_setup_catchability_start`),
#' with calls that keep these. A fixed value is not converted
#' (`opal_verb_catchability_fixed`): the size of the stock at the starting
#' values would decide it. One value for several indices is converted at the mean
#' of theirs, and the model changes. It cannot be `"uncentred"` for an index in weight and
#' one in numbers (`opal_setup_catchability_mixed`).
#'
#' The calendar, age and grid settings (`dt`, `first_year`, `last_year`,
#' `year_start_month`, `min_age`, `growth_first_age`, `n_age`, the `length_bin_*` and
#' `weight_bin_*` settings) and `preset` are fixed once they are set:
#' per-step, per-age and per-bin rows depend on them. Rebuild the
#' configuration with [opal_config()] to change them. One that has no row
#' yet (e.g. `n_age` of a configuration built without [biology()]) may be set
#' once, before rows depend on it. `config_format`, the format of the
#' tables, is never changed by hand.
#'
#' @param cfg An [opal_config()] object.
#' @param name Setting name, e.g. `"catch_method"`, `"growth_plus_group"`.
#' @param value The new value; omit to read the setting.
#' @param target `NA` (a global setting), or the fleet, quantity or pool the
#'   setting applies to.
#' @return With `value`, the configuration; without, the setting's value.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' setting(cfg, "growth_plus_group")
#' cfg <- setting(cfg, "growth_plus_group", "ss3_approximation")
#' setting(cfg, "growth_plus_group")
#' # In a model with random effects: estimate catchability like B0 instead of
#' # averaging over it with the random effects (see opal_config()).
#' cfg <- setting(cfg, "average_catchability", "no")
#' @export
setting <- function(cfg, name, value, target = NA_character_) {
  verb <- "setting"
  .opal_verb_cfg(cfg, verb)
  name <- .opal_verb_string(verb, name, "name")
  spec <- .opal_settings_spec[[name]]
  if (is.null(spec)) {
    .opal_abort("verb_unknown_setting", sprintf(
      "setting(): '%s' is not a setting; known: %s.", name,
      .opal_enumerate(names(.opal_settings_spec), max = 40L, quote = TRUE)))
  }
  if (!(is.atomic(target) && length(target) == 1L && (is.na(target) || is.character(target)))) {
    .opal_verb_value(verb, "target", "NA or one name")
  }
  target <- as.character(target)
  s <- cfg$settings
  if (missing(value)) {
    i <- which(s$setting == name & (if (is.na(target)) is.na(s$target) else
      (!is.na(s$target) & s$target == target)))
    return(if (length(i)) s$value[[i[1]]] else NULL)
  }
  # A read-only setting that has no row yet may be set: no rows depend on
  # it (e.g. n_age before biology(), #246).
  present <- any(s$setting == name & (if (is.na(target)) is.na(s$target) else
    (!is.na(s$target) & s$target == target)))
  if (name == "config_format") {
    .opal_abort("verb_setting_read_only", sprintf(
      "setting(): 'config_format' records the format the configuration's tables were written in (%d in this version of opal); it is not changed by hand.",
      .opal_config_format))
  }
  # `growth_first_age` is an import's only.
  if (name %in% names(.opal_settings_read_only) && (present || name == "growth_first_age")) {
    .opal_abort("verb_setting_read_only", sprintf(
      "setting(): '%s' is fixed once it is set (the calendar, ages and grids set the per-step, per-age and per-bin rows); %s.",
      name, .opal_settings_read_only[[name]]))
  }
  if (spec$type == "int" && is.double(value) && length(value) == 1L && !is.na(value) &&
      is.finite(value) && value == round(value)) {
    value <- as.integer(value)
  }
  before <- cfg
  cfg$settings <- .opal_set_settings(s, stats::setNames(list(value), name), target)
  .opal_check_settings(cfg$settings)
  if (name == "catchability_unit") return(.opal_change_catchability_unit(before, value))
  if (name == "catch_method" && value != "harvest_rate") {
    .opal_inform("config_catch_method_stage", sprintf(
      "catch_method \"%s\" is not available on this engine until stage %s; the configuration is kept and will run then (opal_setup() stops until then).",
      value, .opal_catch_method_stage[[value]]))
  }
  cfg
}

# initial_state() ---------------------------------------------------------------------------

#' Set the initial state of the population
#'
#' `initial_state()` writes the setting `initial_state` and the parameter
#' rows of the initial state (CONFIG-SPEC sections 5.2, 5.9, 5.12): the
#' initial fishing mortality per fishery, deviations of the initial numbers
#' per age class, and the initial depletion.
#'
#' **Rows written** (origin `"user"`):
#' * `settings`: `initial_state` = `method`.
#' * `parameters`, `quantity = "initial_state"`:
#'   * `initial_f` (annual F; `target` = fishery, fixed): with `initial_f`
#'     given, one row per fishery, replacing the existing rows;
#'   * `initial_deviation` (`index` = age class, fixed) and
#'     `initial_bias_adjustment` (fixed): with `deviations` `TRUE` (0) or
#'     numbers (one per age class), replacing the existing rows; `FALSE`
#'     removes them. The bias adjustment is 0 where the deviation is 0 (it has
#'     no variance to correct for) and 1 where it is not;
#'     [parameter_values()] with `estimate = TRUE` sets it to 1 again;
#'   * `initial_depletion` (proportion of unfished, fixed): with `depletion`
#'     given, one row.
#'
#' Each argument replaces all rows of its parameter: `initial_f = c(ps =
#' 0.2)` leaves one `initial_f` row, for `ps`, and removes the other
#' fisheries' rows (give every fishery to keep them). A fleet with no
#' positive catch in the model years (an index fleet) needs no row:
#' `opal_setup()` fills its slot with the engine's fixed 1e-8; a fishery with
#' positive catch in the model years and no row is reported.
#'
#' Rows are fixed (`estimate = FALSE`, as opal 0.2.0's [get_map()]); use
#' [parameter_values()] to estimate them. Only `"equilibrium"` runs on this
#' version of the engine; other methods are kept and `opal_setup()` (#243) reports
#' the stage that adds them (stage 9).
#'
#' @param cfg An [opal_config()] object.
#' @param method `"equilibrium"`, `"equilibrium_catch"`, `"solve_initial_f"`,
#'   `"depletion"` or `"spin_up"`.
#' @param initial_f Annual initial fishing mortality, `>= 0` (0: the unfished
#'   equilibrium; fixed, as `opal_setup()` allows): one value, one
#'   per fishery (in `fleets` order), or a vector named by fishery; `NULL`
#'   leaves the rows unchanged.
#' @param deviations `TRUE`, `FALSE` or one value per age class (the
#'   setting `n_age`); `NULL` leaves the rows unchanged.
#' @param depletion Initial depletion (proportion of unfished), `> 0`;
#'   `NULL` leaves the row unchanged.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- initial_state(cfg, "equilibrium_catch", initial_f = 0.1)
#' setting(cfg, "initial_state")
#' cfg$parameters[cfg$parameters$quantity == "initial_state", 1:9]
#' @export
initial_state <- function(cfg, method = "equilibrium", initial_f = NULL, deviations = NULL,
                          depletion = NULL) {
  verb <- "initial_state"
  .opal_verb_cfg(cfg, verb)
  method <- .opal_verb_option(verb, method, "initial-state method",
                              .opal_settings_spec$initial_state$options)
  cfg$settings <- .opal_set_settings(cfg$settings, list(initial_state = method))
  dt <- .opal_setting(cfg, "dt")
  put <- function(cfg, parameters, new) {
    p <- cfg$parameters
    drop <- p$quantity == "initial_state" & p$parameter %in% parameters
    cfg$parameters <- .opal_replace_rows(p, drop, new,
                                         .opal_last_row(p$quantity == "initial_state"))
    cfg
  }
  if (!is.null(initial_f)) {
    fisheries <- .opal_config_fisheries(cfg)
    if (!is.numeric(initial_f) || anyNA(initial_f) || any(initial_f < 0) ||
        any(!is.finite(initial_f))) {
      .opal_verb_value(verb, "initial_f", "annual fishing mortality >= 0")
    }
    if (!is.null(names(initial_f))) {
      .opal_verb_targets(verb, names(initial_f), "fishery", fisheries)
      fleets <- names(initial_f)
      if (anyDuplicated(fleets)) .opal_verb_value(verb, "initial_f", "named by distinct fisheries")
    } else {
      if (!length(initial_f) %in% c(1L, length(fisheries))) {
        .opal_verb_value(verb, "initial_f", sprintf("one value or one per fishery (%d)",
                                                    length(fisheries)))
      }
      fleets <- fisheries
      initial_f <- rep_len(initial_f, length(fisheries))
    }
    cfg <- put(cfg, "initial_f", .opal_parameter_rows(
      "initial_state", "initial_f", as.numeric(initial_f), dt, target = fleets,
      origin = "user"))
  }
  if (!is.null(deviations)) {
    if (isFALSE(deviations)) {
      cfg <- put(cfg, c("initial_deviation", "initial_bias_adjustment"),
                 cfg$parameters[0, , drop = FALSE])
    } else {
      n_age <- .opal_setting(cfg, "n_age")
      values <- if (isTRUE(deviations)) {
        if (is.null(n_age)) {
          .opal_verb_value(verb, "deviations", "one value per age class (the setting n_age is not set; set it with setting(), or with opal_config(biology = biology(...)))")
        }
        rep(0, n_age)
      } else {
        if (!is.numeric(deviations) || anyNA(deviations) || any(!is.finite(deviations)) ||
            (!is.null(n_age) && length(deviations) != n_age)) {
          .opal_verb_value(verb, "deviations", sprintf(
            "TRUE, FALSE or one number per age class%s",
            if (is.null(n_age)) "" else sprintf(" (%d)", n_age)))
        }
        as.numeric(deviations)
      }
      k <- length(values)
      cfg <- put(cfg, c("initial_deviation", "initial_bias_adjustment"), rbind(
        .opal_parameter_rows("initial_state", "initial_deviation", values, dt,
                             index = seq_len(k), origin = "user"),
        # No variance to correct for where the deviation is fixed at 0 (#359).
        .opal_parameter_rows("initial_state", "initial_bias_adjustment",
                             as.numeric(values != 0), dt, index = seq_len(k), origin = "user")))
    }
  }
  if (!is.null(depletion)) {
    if (!is.numeric(depletion) || length(depletion) != 1L || is.na(depletion) ||
        depletion <= 0 || !is.finite(depletion)) {
      .opal_verb_value(verb, "depletion", "one number > 0 (a proportion of unfished)")
    }
    cfg <- put(cfg, "initial_depletion", .opal_parameter_rows(
      "initial_state", "initial_depletion", depletion, dt, origin = "user"))
  }
  cfg
}

# partition() and move() ---------------------------------------------------------------------

#' Split the population into partitions
#'
#' `partition()` writes `cfg$partitions` and `cfg$partition_groups`
#' (CONFIG-SPEC section 5.3): one partition per combination of the levels
#' given (sex, area, growth morph), and one partition group per level, so
#' that tables can address "all females" or "the north area".
#'
#' **Rows written** (origin `"user"`):
#' * `partitions`: replaced by one row per combination, named by its levels
#'   joined with `"_"` (e.g. `"female_north"`); with no levels, the single
#'   partition `"all"`. Level names that give the same partition name
#'   (e.g. areas `"north_east"` and `"north"` with morphs `"small"` and
#'   `"east_small"`) are an error.
#' * `partition_groups`: replaced by group `"all"` (every partition) and one
#'   group per level, named by the level (e.g. `"female"`, `"north"`),
#'   holding the partitions with that level.
#'
#' Rows of other tables that name groups are not changed; `opal_setup()` (#243)
#' checks them. Sex partitions run from stage 11a, areas from 11b, morphs are
#' not scheduled.
#'
#' @param cfg An [opal_config()] object.
#' @param sex `TRUE` for `"female"` and `"male"` (or a subset of them);
#'   `NULL` or `FALSE` for no split by sex.
#' @param areas Area names; `NULL` for one area.
#' @param morphs Growth-morph names; `NULL` for one morph.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- partition(cfg, sex = TRUE, areas = c("north", "south"))
#' cfg$partitions
#' cfg$partition_groups
#' @export
partition <- function(cfg, sex = NULL, areas = NULL, morphs = NULL) {
  verb <- "partition"
  .opal_verb_cfg(cfg, verb)
  if (isTRUE(sex)) sex <- .opal_structure_options$sex
  if (isFALSE(sex)) sex <- NULL
  if (!is.null(sex)) {
    for (s in sex) .opal_verb_option(verb, s, "sex", .opal_structure_options$sex)
  }
  names_ok <- function(x, argument) {
    if (is.null(x)) return(NULL)
    if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
      .opal_verb_value(verb, argument, "distinct non-empty names")
    }
    x
  }
  areas <- names_ok(areas, "areas")
  morphs <- names_ok(morphs, "morphs")
  sex <- names_ok(sex, "sex")
  levels <- c(sex, areas, morphs)
  if (.opal_default_group %in% levels || anyDuplicated(levels)) {
    .opal_verb_value(verb, "sex, areas and morphs", sprintf(
      "distinct level names other than \"%s\" (each level names a partition group)",
      .opal_default_group))
  }
  # Sex varies fastest, then area, then morph.
  grid <- expand.grid(sex = if (is.null(sex)) NA_character_ else sex,
                      area = if (is.null(areas)) NA_character_ else areas,
                      morph = if (is.null(morphs)) NA_character_ else morphs,
                      stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  n <- nrow(grid)
  name <- if (!length(levels)) .opal_default_group else apply(grid, 1, function(r) {
    paste(r[!is.na(r)], collapse = "_")
  })
  name <- unname(name)
  # Names join the levels with "_", so distinct combinations can collide
  # (areas "north_east" and "north" with morphs "small" and "east_small").
  if (anyDuplicated(name)) {
    .opal_verb_value(verb, "sex, areas and morphs", sprintf(
      "levels whose combinations give distinct partition names; '%s' arises twice (levels are joined with \"_\")",
      name[duplicated(name)][1]))
  }
  cfg$partitions <- .opal_data_frame(list(
    partition = name, sex = grid$sex, area = grid$area, morph = grid$morph,
    natal_origin = rep(NA_character_, n), origin = rep("user", n)), n)
  groups <- c(list(data.frame(group = .opal_default_group, partition = name)),
              lapply(levels, function(level) {
                hit <- name[grid$sex %in% level | grid$area %in% level | grid$morph %in% level]
                data.frame(group = rep(level, length(hit)), partition = hit)
              }))
  g <- do.call(rbind, groups)
  cfg$partition_groups <- .opal_data_frame(list(
    group = as.character(g$group), partition = as.character(g$partition),
    origin = rep("user", nrow(g))), nrow(g))
  cfg
}

#' Add movement between areas
#'
#' `move()` writes movement between areas (CONFIG-SPEC sections 5.4-5.6,
#' 5.9, 5.12): the time of the movement in the step, a version of the
#' quantity `"movement"`, and one movement rate per pair of areas. Areas
#' come from [partition()].
#'
#' **Rows written** (origin `"user"`):
#' * `timing`: the movement rows, replaced by one row (`process =
#'   "movement"`, `target` `NA`, `step` `NA`, `fraction`), as [timing()].
#' * `versions`, `version_map`: version `"base"` of `"movement"` (form
#'   `"matrix"`) and its `version_map` row (target `NA`, every step, group
#'   `"all"`), when movement has no version in use.
#' * `parameters`: one `movement` row per pair and movement version in use
#'   (`"base"` unless [vary()] made others; `group` the area moved from,
#'   `target` the name of the area moved to, `index` the age class, 1 for a
#'   rate at every age under form `"matrix"`; annual rate `init` 0.1,
#'   estimated), replacing an existing row of the pair. Rows name both areas,
#'   so reordering the areas (e.g. calling [partition()] again with the areas
#'   in another order) changes nothing. Age-specific rates (form
#'   `"matrix_at_age"`, one row per age class) are reserved for stage 11b.
#' * with `by`, the rows [vary()] writes for `"movement"`.
#'
#' Movement runs from stage 11b.
#'
#' @param cfg An [opal_config()] object.
#' @param from,to Areas moved from and to (recycled to pairs).
#' @param fraction Time of the movement in the step, in `[0, 1]` (1: the
#'   step boundary after ageing).
#' @param by `NULL`, or a pattern for [vary()] (e.g. `by_seasons()`).
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- partition(cfg, areas = c("north", "south"))
#' cfg <- move(cfg, from = c("north", "south"), to = c("south", "north"))
#' cfg$parameters[cfg$parameters$quantity == "movement", 1:9]
#' @export
move <- function(cfg, from, to, fraction = 1, by = NULL) {
  verb <- "move"
  .opal_verb_cfg(cfg, verb)
  areas <- unique(cfg$partitions$area[!is.na(cfg$partitions$area)])
  .opal_verb_targets(verb, from, "area", areas)
  .opal_verb_targets(verb, to, "area", areas)
  n <- max(length(from), length(to))
  if (n %% length(from) || n %% length(to)) .opal_verb_value(verb, "from and to", "of lengths that recycle to pairs")
  from <- rep_len(from, n)
  to <- rep_len(to, n)
  if (any(from == to)) .opal_verb_value(verb, "to", "a different area from `from`")
  if (anyDuplicated(paste(from, to))) .opal_verb_value(verb, "from and to", "distinct pairs")
  if (!all(from %in% .opal_config_groups(cfg))) {
    .opal_verb_value(verb, "from", "an area with its partition group (see partition())")
  }
  cfg <- timing(cfg, "movement", fraction = fraction)
  # Version "base" unless movement already has versions in use (e.g. after
  # vary()); the rate goes into every version in use.
  vm <- cfg$version_map
  versions <- unique(vm$version[vm$quantity == "movement"])
  if (!length(versions)) {
    versions <- "base"
    v <- cfg$versions
    if (!any(v$quantity == "movement" & v$version == "base")) {
      cfg$versions <- .opal_replace_rows(v, rep(FALSE, nrow(v)), .opal_data_frame(list(
        quantity = "movement", version = "base", form = "matrix", basis = NA_character_,
        deviation = "none", effect = "fixed", origin = "user"), 1L))
    }
    cfg$version_map <- .opal_replace_rows(vm, rep(FALSE, nrow(vm)), .opal_data_frame(list(
      quantity = "movement", target = NA_character_, step = NA_integer_, month = NA_integer_,
      group = .opal_default_group, version = "base", origin = "user"), 1L))
  }
  dt <- .opal_setting(cfg, "dt")
  # Keyed by name (CONFIG-SPEC sections 1, 5.9; reservation R2): group the
  # area moved from, target the area moved to, index the age class (1: the
  # rate at every age, form "matrix").
  for (version in versions) {
    for (k in seq_len(n)) {
      p <- cfg$parameters
      drop <- p$quantity == "movement" & p$parameter == "movement" & p$version %in% version &
        p$group == from[k] & p$target %in% to[k] & p$index == 1L
      cfg$parameters <- .opal_replace_rows(p, drop, .opal_parameter_rows(
        "movement", "movement", 0.1, dt, version = version, target = to[k], group = from[k],
        index = 1L, estimate = TRUE, origin = "user"), .opal_last_row(p$quantity == "movement"))
    }
  }
  if (!is.null(by)) cfg <- vary(cfg, "movement", by = by)
  cfg
}

# process_error() ------------------------------------------------------------------------------

#' Add process error to a quantity
#'
#' `process_error()` adds deviations to every version of a varying quantity
#' (selectivity, catchability, growth, natural mortality, ...), as random
#' effects by default, or survival deviations on numbers at age (quantity
#' `"survival"`). It is [vary()] with [by_devs()] for every target at once, with
#' the deviations' SD fixed at `sigma` or estimated.
#'
#' **Rows written** (origin `"user"`):
#' * `versions`: `deviation` = `type` and `effect` of every version of the
#'   quantity; for `"survival"` without a version, version `"base"` (form
#'   `"none"`) and its `version_map` row (target `NA`, every step, group
#'   `"all"`).
#' * `parameters`, per version: `<quantity>_deviation` (one per step, `index`
#'   = step, `init` 0, estimated, `random` = `effect == "random"`) and one
#'   `<quantity>_deviation_sd` (`init` `sigma`, fixed; or, when `sigma` is
#'   `NULL`, `init` 0.2, estimated for random effects and fixed for
#'   penalised ones), replacing existing deviation rows. `type = "none"`
#'   removes them.
#'
#' Deviations on varying quantities run from stage 5; survival deviations
#' and random effects beyond recruitment deviations are not scheduled.
#'
#' @param cfg An [opal_config()] object.
#' @param quantity A versioned quantity (CONFIG-SPEC section 7.2) or
#'   `"survival"`.
#' @param type `"iid"`, `"random_walk"`, `"ar1"` or `"none"`.
#' @param effect `"random"` (integrated out) or `"fixed"` (penalised).
#' @param sigma SD of the deviations on the quantity's estimation scale;
#'   `NULL` starts it at 0.2, estimated when `effect = "random"`.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- process_error(cfg, "catchability", sigma = 0.1)
#' cfg$versions[cfg$versions$quantity == "catchability", ]
#' @export
process_error <- function(cfg, quantity, type = "iid", effect = "random", sigma = NULL) {
  verb <- "process_error"
  .opal_verb_cfg(cfg, verb)
  quantity <- .opal_verb_quantity(verb, quantity)
  type <- .opal_verb_option(verb, type, "deviation type", .opal_structure_options$deviation)
  effect <- .opal_verb_option(verb, effect, "effect", .opal_structure_options$effect)
  if (!is.null(sigma) && (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) ||
                          sigma <= 0 || !is.finite(sigma))) {
    .opal_verb_value(verb, "sigma", "one number > 0, or NULL to estimate it")
  }
  if (quantity == "survival" && !any(cfg$versions$quantity == "survival")) {
    v <- cfg$versions
    cfg$versions <- .opal_replace_rows(v, rep(FALSE, nrow(v)), .opal_data_frame(list(
      quantity = "survival", version = "base", form = "none", basis = NA_character_,
      deviation = "none", effect = "fixed", origin = "user"), 1L))
    vm <- cfg$version_map
    cfg$version_map <- .opal_replace_rows(vm, rep(FALSE, nrow(vm)), .opal_data_frame(list(
      quantity = "survival", target = NA_character_, step = NA_integer_, month = NA_integer_,
      group = .opal_default_group, version = "base", origin = "user"), 1L))
  }
  versions <- cfg$versions$version[cfg$versions$quantity == quantity]
  if (!length(versions)) {
    .opal_abort("verb_no_rows", sprintf(
      "process_error(): %s has no versions; add one with form()%s.", quantity,
      if (is.na(.opal_form_target(quantity))) " or with opal_config(biology = biology(...))" else ""))
  }
  .opal_write_deviations(cfg, quantity, versions, type, effect, sigma, steps = NULL)
}

# Deviations of versions (by_devs() and process_error()): versions columns and
# the deviation rows of each version, per step in `steps` (NULL: every step).
.opal_write_deviations <- function(cfg, quantity, versions, type, effect, sigma, steps) {
  v <- cfg$versions
  i <- v$quantity == quantity & v$version %in% versions
  v$deviation[i] <- type
  v$effect[i] <- effect
  v$origin[i] <- "user"
  cfg$versions <- v
  dt <- .opal_setting(cfg, "dt")
  steps <- steps %||% seq_len(.opal_n_step(cfg))
  dev <- paste0(quantity, "_deviation")
  dev_sd <- paste0(quantity, "_deviation_sd")
  for (version in versions) {
    p <- cfg$parameters
    drop <- p$quantity == quantity & p$parameter %in% c(dev, dev_sd) & p$version %in% version
    new <- if (type == "none") p[0, , drop = FALSE] else {
      rows <- .opal_parameter_rows(quantity, dev, rep(0, length(steps)), dt, version = version,
                                   index = steps, estimate = TRUE, origin = "user")
      rows$random <- rep(effect == "random", nrow(rows))
      rbind(rows, .opal_parameter_rows(quantity, dev_sd, sigma %||% 0.2, dt, version = version,
                                       estimate = is.null(sigma) && effect == "random",
                                       origin = "user"))
    }
    cfg$parameters <- .opal_replace_rows(
      p, drop, new, .opal_last_row(p$quantity == quantity & p$version %in% version))
  }
  cfg
}

# A versioned quantity (CONFIG-SPEC section 7.2).
.opal_verb_quantity <- function(verb, quantity) {
  known <- .opal_form_quantities(reserved = FALSE)
  if (!is.character(quantity) || length(quantity) != 1L || is.na(quantity) ||
      !(quantity %in% known)) {
    .opal_abort("verb_unknown_quantity", sprintf(
      "%s(): '%s' is not a varying quantity; known: %s.", verb,
      paste(format(quantity), collapse = ", "), .opal_enumerate(known, max = 20L, quote = TRUE)))
  }
  quantity
}
