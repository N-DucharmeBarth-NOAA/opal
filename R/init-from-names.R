# init_from() by name (#301) ------------------------------------------------------------
#
# A fit of the new engine has its values in the order of the names of versions and fleets, and
# its configuration can be of another calendar, or have other versions, than the one that is
# to start from it. So each value goes to the row of the same name: the same version, fleet or
# index, slot, year and step, or age (CONFIG-SPEC 5.12a). A fit of 0.2.0's engine goes this
# way too where the rows of `cfg` are not those of the fit; otherwise its values are placed by
# position (init_from(), R/opal-legacy.R), which gives the same rows.

# `cfg` with the values of `fit`, an opal_obj with names, as `init`. `named` and `to`: the
# elements of the fit (.opal_init_elements()) and the rows of `cfg` for them. `fixed`: what happens
# to the rows that `cfg` holds fixed, see init_from().
.opal_init_by_name <- function(cfg, fit, named, to, fixed = "keep") {
  before <- cfg
  from <- .opal_years_for(cfg, .opal_named_values(named), named$dt)
  centred <- NULL
  if (.opal_init_converts_in_config(cfg, fit, fit$fit$parameters, named)) {
    k <- from$parameter == "catchability"
    centred <- stats::setNames(from$natural[k], from$version[k])
    from <- from[!k, , drop = FALSE]
  } else {
    from <- .opal_init_catchability(from, cfg, fit)
  }
  at <- match(.opal_element_key(to), .opal_element_key(from))
  k <- which(!is.na(at))
  row <- to$row[k]
  old <- cfg$parameters$init[row]
  new <- from$natural[at[k]]
  # The way to the engine's scale and back changes last digits. A location is the grid's mean
  # plus a part of its SD, so its rounding is relative to these.
  size <- pmax(abs(old), ifelse(is.na(to$mu[k]), 0, abs(to$mu[k]) + to$s[k]), na.rm = TRUE)
  changed <- is.na(old) | abs(new - old) > 1e-12 * size
  cfg$parameters$init[row[changed]] <- new[changed]
  cfg$parameters$origin[row[changed]] <- "user"
  cfg <- .opal_init_centred_catchability(cfg, centred)

  .opal_init_inform_held(fit, from$label[at[k]][to$estimate[k]])
  .opal_init_inform_fixed(before, cfg, fixed, to)
  if (fixed == "keep") {
    cfg <- .opal_init_keep_fixed(before, cfg)
    k <- k[to$estimate[k]]
  }
  .opal_init_inform_clamped(from[at[k], , drop = FALSE])
  .opal_init_inform_lost(cfg, fit, from[setdiff(seq_len(nrow(from)), at), , drop = FALSE])
  unnamed <- .opal_init_inform_unnamed(named$elements)
  explained <- to$parameter == "catchability" & to$version %in% names(centred)
  .opal_init_inform_kept(to$label[is.na(at) & to$estimate & !(to$parameter %in% unnamed) &
                                    !explained])
  cfg <- .opal_init_take_bias(cfg, from[at[k], , drop = FALSE], to[k, , drop = FALSE], fixed)
  .opal_init_inform_bias(cfg, fit)
  cfg
}

# `cfg` with the bias adjustment that a fit of the new engine used for its deviations (#373):
# without it the same values give other recruits, and an adjusted fit loses its adjustment. `from`
# and `to`: the elements of the fit and the rows of `cfg` that took their values. A deviation that
# the fit held at 0 has none; where `cfg` estimates it, `cfg` keeps its own.
#
# The adjustment of random effects follows from their being that, so `cfg` keeps its own where the
# fit has them and `cfg` penalises them, and where `cfg` has random ones none is read. With `fixed`
# "keep" it also keeps a set of them, all or none, that has other values than the 0 and 1 of an
# unadjusted model: a ramp has some of these too, so half of it would be left (decided 2026-12-31).
.opal_init_take_bias <- function(cfg, from, to, fixed) {
  known <- !is.na(from$bias) & !(to$estimate & is.na(from$position) & from$value %in% 0)
  said <- kept <- of_random <- character()
  for (deviation in names(.opal_deviation_bias)) {
    k <- which(known & to$parameter == deviation)
    p <- cfg$parameters[cfg$parameters$parameter == deviation, , drop = FALSE]
    if (!length(k) || any(p$random & p$estimate)) next
    setting <- .opal_deviation_bias[[deviation]]
    rows <- cfg$parameters[cfg$parameters$parameter == setting, , drop = FALSE]
    adjusted <- any(!is.na(rows$init) & !rows$init %in% c(0, 1))
    before <- rows$init[match(to$index[k], rows$index)]
    before[is.na(before)] <- if (deviation == "recruitment_deviation") 1 else 0
    now <- from$bias[k]
    changed <- abs(now - before) > 1e-12
    text <- function(i, form) {
      number <- function(x) format(signif(mean(x), 2))
      sprintf(form, sum(i), .opal_deviation_noun[[deviation]], setting, number(now[i]),
              number(before[i]))
    }
    random <- changed & from$bias_of_random[k]
    set <- changed & !random & fixed == "keep" & adjusted
    taken <- changed & !random & !set
    if (any(random)) of_random <- c(of_random, .opal_deviation_noun[[deviation]])
    if (any(set)) {
      kept <- c(kept, text(set, "%1$d %2$s deviation(s) (`%3$s`, mean %5$s, in the fit %4$s)"))
    }
    if (any(taken)) {
      cfg <- .opal_write_bias(cfg, setting, to$index[k][taken], now[taken])
      said <- c(said, text(taken, "%1$d %2$s deviation(s) (`%3$s`, mean %4$s, was %5$s)"))
    }
  }
  if (length(of_random)) {
    .opal_inform("init_from_bias_kept", sprintf(paste(
      "init_from(): `cfg` keeps its bias adjustment of the %s deviations. They are random effects in",
      "the fit, and the adjustment of these is not one for a penalised fit."),
      paste(of_random, collapse = " and ")))
  }
  if (length(kept)) {
    .opal_inform("init_from_bias_kept", sprintf(paste(
      "init_from(): `cfg` keeps its own bias adjustment, which has other values than 0 and 1, where",
      "the fit has another one: %s. To take that of the fit: init_from(cfg, fit, fixed =",
      "\"replace\")."), paste(kept, collapse = " and ")))
  }
  if (length(said)) {
    .opal_inform("init_from_bias_taken", sprintf(paste(
      "init_from(): took the bias adjustment that the fit used for %s, as values and adjustment",
      "belong together. For a penalised fit opal_bias_adjust() works it out again after a refit."),
      paste(said, collapse = " and ")))
  }
  cfg
}

# `from`, the values of a fit by name, with catchability in the unit of `cfg`, converted at the
# estimates of the fit.
.opal_init_catchability <- function(from, cfg, fit) {
  unit <- .opal_catchability_unit(cfg)
  k <- which(from$parameter == "catchability")
  if (!length(k) || unit == .opal_fit_catchability_unit(fit)) return(from)
  rows <- cfg$parameters[.opal_catchability_rows(cfg), , drop = FALSE]
  q <- .opal_converted_catchability(stats::setNames(from$natural[k], from$version[k]),
                                    .opal_centres_by_name(fit, from[k, , drop = FALSE]), rows, unit)
  if (nrow(q)) {
    .opal_inform("init_from_catchability", paste(c(sprintf(paste(
      "init_from(): catchability of the fit is \"%s\", that of `cfg` \"%s\"",
      "(catchability_unit). It is converted at the estimates of the fit: %s."),
      .opal_fit_catchability_unit(fit), unit,
      .opal_enumerate(paste(q$version, signif(q$q, 4)), 10L)),
      .opal_averaged_q_text(q)), collapse = " "))
  }
  # A version of `cfg` without an observation in the fit cannot be converted and keeps its value,
  # unless it is one value with another that has some. What `cfg` does not have stays as it is.
  own <- match(q$version, from$version[k])
  own[is.na(own)] <- 1L
  converted <- from[k[own], , drop = FALSE]
  converted$version <- q$version
  converted$natural <- q$q
  rbind(from[!(from$parameter == "catchability" & from$version %in% rows$version), , drop = FALSE],
        converted)
}

# The catchability `q` of a fit, by version, in the other unit, `unit`, for the `rows` of a
# configuration: the `version` and `q` of each whose value has observations. `centres`: those of the
# observations (`version`, `rows` and `centre`). Each version is converted with its own centre. Those
# that are one value in the configuration get the mean of the logarithm over their observations, as
# at a change of the unit; `averaged` where it stands for different values.
.opal_converted_catchability <- function(q, centres, rows, unit) {
  centres <- centres[centres$version %in% names(q), , drop = FALSE]
  sign <- if (unit == "uncentred") -1 else 1
  centres$centre <- log(unname(q[centres$version])) + sign * centres$centre
  out <- .opal_version_centres(centres, rows)
  versions <- unique(centres$version)
  own <- .opal_version_centres(centres, data.frame(version = versions,
                                                   share = rep(NA_character_, length(versions))))
  value <- .opal_catchability_value(own$version, rows)
  spread <- tapply(own$centre, factor(value, unique(value)), function(x) diff(range(x)))
  data.frame(version = out$version, q = exp(out$centre),
             averaged = as.numeric(spread[out$value]) > 1e-8)
}

# What a message adds for values of .opal_converted_catchability() that are means, else NULL.
.opal_averaged_q_text <- function(q) {
  if (!any(q$averaged)) return(NULL)
  sprintf("In `cfg` %s share a value: the mean over their observations, on the log scale.",
          .opal_enumerate(q$version[q$averaged], 10L, quote = TRUE))
}

# The centres of a fit of either engine by the version of catchability, whose elements in the
# fit are `q`.
.opal_centres_by_name <- function(fit, q) {
  if (.opal_is_v7(fit)) return(.opal_fit_centres(fit))
  if (!NROW(.opal_data_of(fit)$cpue_data)) {
    return(data.frame(version = character(), rows = integer(), centre = numeric()))
  }
  centres <- opal_catchability(fit)
  versions <- fit$configuration$setup$index_versions
  if (is.null(versions)) versions <- q$version
  data.frame(version = versions[centres$index], rows = centres$rows, centre = centres$centre)
}

# Whether the "centred" catchability of `fit` cannot be converted at its own estimates to the
# "uncentred" one of `cfg`: a parameter list and a fit without names do not give the centre, and a fit
# of 0.2.0's engine with hyperstability gives that of a stock to a power, not relative to the
# unfished one. Its centred q is the same quantity in both engines, so it is converted in `cfg`,
# once that has the other values of the fit (.opal_init_centred_catchability()).
.opal_init_converts_in_config <- function(cfg, fit, values, named) {
  if (.opal_catchability_unit(cfg) == "centred" || .opal_is_v7(fit)) return(FALSE)
  is.null(named) || any((values$log_cpue_omega %||% 0) != 0)
}

# `cfg`, which has the other values of a fit, with its "centred" catchability `q` (by version),
# converted at these. Bounds and priors stay.
.opal_init_centred_catchability <- function(cfg, q) {
  rows <- .opal_catchability_rows(cfg)
  k <- rows[cfg$parameters$version[rows] %in% names(q)]
  if (!length(k)) return(cfg)
  reason <- NULL
  centres <- tryCatch(.opal_start_centres(cfg), error = function(e) {
    reason <<- conditionMessage(e)
    data.frame(version = character(), rows = integer(), centre = numeric())
  })
  new <- .opal_converted_catchability(q, centres, cfg$parameters[rows, , drop = FALSE], "uncentred")
  left <- setdiff(cfg$parameters$version[k], new$version)
  k <- rows[match(new$version, cfg$parameters$version[rows])]
  cfg$parameters$init[k] <- new$q
  cfg$parameters$origin[k] <- "user"
  .opal_inform("init_from_catchability", paste(c(
    "init_from(): catchability of the fit is \"centred\", that of `cfg` \"uncentred\" (catchability_unit).",
    if (length(k)) sprintf("It is converted in `cfg` at the values of the fit: %s.",
                           .opal_enumerate(paste(new$version, signif(new$q, 4)), 10L)),
    .opal_averaged_q_text(new),
    if (length(left)) sprintf("%s keeps the value of `cfg`, because %s.",
                              .opal_enumerate(left, 10L, quote = TRUE),
                              if (is.null(reason)) "no observation uses it" else paste(
                                "the model cannot be calculated at the values of the fit:",
                                sub("[.]?\\s*$", "", reason)))), collapse = " "))
  cfg
}

# The rows of `cfg` that take a value of a fit, by name, with their number in the table (`row`)
# and whether the model estimates them.
.opal_init_rows <- function(cfg) {
  rows <- .opal_parameter_list_rows(cfg, .opal_engine_versions(cfg))
  cbind(.opal_row_elements(rows, cfg), rows[c("row", "estimate")])
}

# The elements of a fit with their names, and its `dt`; NULL for a fit without names.
.opal_init_elements <- function(fit) {
  .opal_init_parameter_list(fit)
  ctx <- tryCatch(.opal_names_context(fit, .opal_sel_fit_context(fit)), error = function(e) NULL)
  if (is.null(ctx)) return(NULL)
  elements <- .opal_fit_elements(fit, ctx)
  elements$bias <- rep(NA_real_, nrow(elements))
  if (.opal_is_v7(fit)) {
    b <- .opal_object_bias(fit)
    for (name in names(b)) elements$bias[elements$block == name] <- b[[name]]
    elements$bias_of_random <- elements$block %in% fit$random
  }
  list(elements = elements, dt = ctx$dt)
}

# Stops where the tables of `cfg` and the `fit` are in other units: a value would be placed as
# that many of the other unit, and what else depends on it cannot be converted with it.
.opal_init_check_units <- function(cfg, fit) {
  units <- c("length_units", "mass_units", "count_units")
  theirs <- fit$configuration$setup
  if (.opal_is_v7(fit)) {
    theirs <- lapply(stats::setNames(nm = units), function(u) .opal_setting(fit[["config"]], u))
  }
  differ <- Filter(function(u) {
    own <- .opal_setting(cfg, u)
    !is.null(own) && !is.null(theirs[[u]]) && !identical(as.character(own),
                                                         as.character(theirs[[u]]))
  }, units)
  if (!length(differ)) return(invisible())
  .opal_abort("init_from_units", sprintf(paste(
    "init_from(): the fit and `cfg` are in other units: %s. Values are not converted: give the",
    "values of `cfg` in the units of the fit, and set these first: %s."),
    .opal_enumerate(vapply(differ, function(u) {
      sprintf("%s \"%s\" in the fit, \"%s\" in `cfg`", u, theirs[[u]], .opal_setting(cfg, u))
    }, "")),
    paste(sprintf("cfg <- setting(cfg, \"%s\", \"%s\")", differ, unlist(theirs[differ])),
          collapse = "; ")))
}

# The reference ages of growth in years, counted as the ages of the model are; NULL without
# two of them. Growth can start at another age than the model (.opal_first_growth_age()).
.opal_init_reference_ages <- function(cfg) {
  p <- cfg$parameters
  ages <- p$init[c(.opal_rows_in_use(cfg, "growth_ref_age_1"),
                   .opal_rows_in_use(cfg, "growth_ref_age_2"))]
  if (length(ages) != 2L) return(NULL)
  ages + (.opal_first_age(cfg) - .opal_first_growth_age(cfg)) * .opal_setting(cfg, "dt")
}

# Whether all growth curves in use take the lengths L1 and L2, which cessation growth does not.
.opal_growth_by_lengths <- function(cfg) {
  v <- cfg$versions
  form <- v$form[v$quantity == "growth" & v$version %in% .opal_versions_in_use(cfg, "growth")]
  length(form) > 0L && all(vapply(form, function(f) {
    "growth_L1" %in% .opal_form_required("growth", f)
  }, NA))
}

# Whether `cfg` has one of the values of a fit for these parameters when init_from() is done: where
# it estimates the parameter, or takes or already has that value in a row that it holds `fixed`.
# `given`: the values of the fit, on the engine's log scale, by the name of the parameter.
.opal_init_gets <- function(cfg, fixed, given) {
  if (fixed == "replace") return(TRUE)
  p <- cfg$parameters
  any(vapply(names(given), function(name) {
    rows <- .opal_rows_in_use(cfg, name)
    same <- outer(p$init[rows], exp(as.vector(given[[name]])), function(own, theirs) {
      abs(own - theirs) <= 1e-8 * abs(theirs)
    })
    any(!.opal_init_fixed(p)[rows]) || any(same, na.rm = TRUE)
  }, NA))
}

# The lengths L1 and L2 of a fit are those at its reference ages. Says so where `cfg` has them at
# other ages: growth is then another curve. Not where `cfg` keeps lengths of its own.
.opal_init_inform_reference_ages <- function(cfg, fit, named, values, fixed) {
  lengths <- list(growth_L1 = values$log_L1, growth_L2 = values$log_L2)
  if (!.opal_init_gets(cfg, fixed, lengths)) return(invisible())
  new <- .opal_is_v7(fit)
  d <- if (!new) .opal_data_of(fit)
  by_lengths <- if (new) .opal_growth_by_lengths(fit[["config"]]) else
    !identical(d$growth_model, "cessation")
  own <- .opal_init_reference_ages(cfg)
  theirs <- if (new) .opal_init_reference_ages(fit[["config"]]) else
    # 0.2.0 counts the ages of growth from 1.
    (c(d$A1, d$A2) + (d$min_age %||% 1) - 1) * named$dt
  if (!by_lengths || !.opal_growth_by_lengths(cfg) || is.null(own) || length(theirs) != 2L ||
        all(abs(own - theirs) < 1e-8)) return(invisible())
  years <- function(x) paste(vapply(x, format, "", digits = 6), collapse = " and ")
  .opal_inform("init_from_reference_ages", sprintf(paste(
    "init_from(): the lengths growth_L1 and growth_L2 of the fit are at the ages %s years, those",
    "of `cfg` at %s years, so growth is another curve than in the fit. %s"),
    years(theirs), years(own), .opal_init_ages_advice(cfg, theirs)))
}

# The calls that give `cfg` the reference ages `ages` of a fit, or why it cannot have them: with K
# multipliers the curve is built class by class from the first one.
.opal_init_ages_advice <- function(cfg, ages) {
  dt <- .opal_setting(cfg, "dt")
  first <- .opal_first_growth_age(cfg)
  ages <- ages + (first - .opal_first_age(cfg)) * dt
  class <- .opal_whole_steps(ages[1] / dt) - first + 1
  if (length(.opal_rows_in_use(cfg, "growth_k_multiplier")) &&
        !(class %in% seq_len(.opal_setting(cfg, "n_age")))) {
    return(paste0(
      "`cfg` cannot have those of the fit: with K multipliers the first one has to be the age of ",
      "one of its age classes. Give `cfg` growth_L1 and growth_L2 at its own ages",
      if (class == 0) ", or build it with opal_config(min_age = 0)", "."))
  }
  sprintf(paste(
    "To have that of the fit: cfg <- parameter_values(cfg, \"growth_ref_age_1\", init = %s);",
    "cfg <- parameter_values(cfg, \"growth_ref_age_2\", init = %s)."),
    format(ages[1], digits = 15), format(ages[2], digits = 15))
}

# The rule for the CV of length outside the reference ages of a configuration, as .opal_cv_rule()
# gives that of a fit: from the same tables of the new engine.
.opal_init_cv_rule <- function(cfg) {
  versions <- .opal_engine_versions(cfg)
  values <- .opal_engine_parameters(cfg, versions)
  .opal_cv_rule_v7(list(
    options = .opal_engine_options(cfg), versions = versions,
    version_values = values$version_values, constants = values$constants,
    biology = .opal_engine_biology(cfg, versions, .opal_engine_version_index(cfg, versions))$biology))
}

# Says so where the CV of length outside the reference ages goes by one rule in the fit and by
# another in `cfg`, as from an import to a model of the default preset. Two equal CVs are the
# same by both, and a `cfg` that keeps CVs of its own has no value that means another thing here.
.opal_init_inform_cv_rule <- function(cfg, fit, values, fixed) {
  cvs <- list(growth_cv_1 = values$log_CV1, growth_cv_2 = values$log_CV2)
  if (!.opal_init_gets(cfg, fixed, cvs)) return(invisible())
  own <- .opal_init_cv_rule(cfg)
  theirs <- .opal_cv_rule(fit)
  if (is.null(own) || is.null(theirs) || own == theirs ||
        !any(abs(values$log_CV1 - values$log_CV2) > 1e-8)) return(invisible())
  what <- c(held = "that of the nearest reference age",
            line = "on the straight line through both")
  .opal_inform("init_from_cv_rule", sprintf(paste(
    "init_from(): outside the reference ages the CV of length is %s in the fit, and %s in `cfg`",
    "(the %s preset). The values of the fit therefore give another SD of length at these ages,",
    "and another objective than the fit had."),
    what[[theirs]], what[[own]], .opal_setting(cfg, "preset")))
}

# Whether the values of a fit of 0.2.0's engine, with the elements `e`, go to the same rows of
# the configuration (`to`) by position as by name, and on the same grid of a selectivity.
# `row_at` is a function(name, n) with the rows of a vector of the engine by position.
.opal_init_same_rows <- function(e, to, row_at) {
  # One value for several indices has no row of its own by name.
  for (name in unique(e$block[!is.na(e$parameter) & is.na(e$also)])) {
    b <- e[e$block == name, , drop = FALSE]
    row <- row_at(name, nrow(b))
    used <- !(b$kind %in% "unused")
    at <- match(.opal_element_key(b), .opal_element_key(to))
    if (length(row) != nrow(b) || !identical(row[used], to$row[at][used])) return(FALSE)
    if (!isTRUE(all.equal(b[used, c("mu", "s")], to[at[used], c("mu", "s")],
                          check.attributes = FALSE))) return(FALSE)
  }
  TRUE
}

# The values `from` of a fit with the time step `dt`, with its recruitment deviations named as `cfg`
# has them. The deviation of a year, or of a step of an annual model, is that of the year: with one
# deviation per step in `cfg` it goes to each step of it. Steps that all have one value, as when they
# share an estimate, give it to their year where `cfg` has one per year or steps of another length.
# Other steps have no place in such a model.
.opal_years_for <- function(cfg, from, dt) {
  deviation <- function() from$quantity == "recruitment_deviation"
  # A fit with one per year has the names of its steps too.
  from <- from[!(deviation() & !is.na(from$also) & !is.na(from$step_in_year)), , drop = FALSE]
  if (!any(deviation())) return(from)
  by_year <- .opal_deviations_by_year(cfg)
  if (by_year || dt != .opal_setting(cfg, "dt")) {
    if (dt == 1) from$step_in_year[deviation()] <- NA else
      from <- .opal_steps_as_years(from, which(deviation()), 1 / dt)
    # Step 1 of a quarterly model is not that of a half-yearly one: a number that no step has.
    k <- which(deviation() & !is.na(from$step_in_year))
    from$step_in_year[k] <- -from$step_in_year[k]
  }
  if (by_year) return(from)
  calendar <- cfg$calendar
  rows <- lapply(seq_len(nrow(from)), function(i) i)
  steps <- lapply(seq_len(nrow(from)), function(i) from$step_in_year[i])
  for (i in which(deviation() & is.na(from$step_in_year))) {
    of_year <- calendar$step_in_year[calendar$year == from$year[i]]
    if (!length(of_year)) next
    rows[[i]] <- rep(i, length(of_year))
    steps[[i]] <- of_year
  }
  from <- from[unlist(rows), , drop = FALSE]
  from$step_in_year <- unlist(steps)
  from
}

# The deviations `rdev` of a parameter list of 0.2.0's engine, one for each step, for a `cfg` with one
# per model year: the `value` of each year whose steps have `one`. The others are named. `bias`, the
# adjustment that the fit had for the steps, by year; where it differs in a year, that of `cfg`.
.opal_list_deviations_by_year <- function(cfg, rdev, bias) {
  if (length(rdev) == 1L) rdev <- rep(rdev, nrow(cfg$calendar))
  year <- cfg$calendar$year
  first <- !duplicated(year)
  one <- function(x) vapply(split(x, factor(year, year[first])), .opal_one_value, NA)
  has <- unname(one(rdev))
  if (any(!has)) {
    .opal_inform("init_from_no_rows", sprintf(paste(
      "init_from(): the recruitment deviations of the fit differ between the steps of %s. `cfg` has",
      "one for each model year (deviations = \"per_year\"), so those of these years are not carried",
      "over. See ?init_from."), .opal_enumerate(year[first][!has], 10L)))
  }
  if (length(bias) == length(year)) {
    b <- .opal_configured_bias(cfg$parameters, data.frame(index = seq_len(sum(first))), "rdev_est")
    bias <- ifelse(unname(one(bias)), bias[first], b)
  }
  list(value = ifelse(has, rdev[first], NA_real_), one = has, bias = bias)
}

.opal_one_value <- function(x) diff(range(x)) <= 1e-12 * max(1, abs(x))

# `from` with the deviations `k`, one for each of the `n_step` steps of a year, as those of whole years
# where all steps of a year have the same value; the others stay as they are.
.opal_steps_as_years <- function(from, k, n_step) {
  # Not the further names of a deviation that is that of a year already.
  k <- k[!is.na(from$step_in_year[k]) & is.na(from$also[k])]
  drop <- integer()
  for (steps in split(k, from$year[k])) {
    if (length(steps) != round(n_step) || !.opal_one_value(from$value[steps])) next
    from$step_in_year[steps[1L]] <- NA
    # A ramp can have several values in a year: then none is that of the year.
    if (!anyNA(from$bias[steps]) && !.opal_one_value(from$bias[steps])) from$bias[steps[1L]] <- NA
    drop <- c(drop, steps[-1L])
  }
  if (length(drop)) from[-drop, , drop = FALSE] else from
}

# Every element of a fit by name, fixed and random ones too, with its value in table units
# (`natural`). Fleets of 0.2.0's engine that share a version have the same values: one row.
.opal_named_values <- function(named) {
  e <- named$elements
  e <- .opal_of_every_index(e[!is.na(e$parameter) & !(e$kind %in% "unused"), , drop = FALSE])
  e <- e[!duplicated(.opal_element_key(e)), , drop = FALSE]
  e$beyond <- !is.na(e$kind)
  e$beyond[e$beyond] <- .opal_sel_beyond(e$value[e$beyond], e$kind[e$beyond])
  k <- !is.na(e$kind)
  e$value[k] <- .opal_sel_clamp(e$value[k], e$kind[k])
  e$natural <- .opal_table_values(e, named$dt)$estimate
  e
}

# What says that two elements, perhaps of different models, are the same quantity. A place in
# time or age is a year or an age, not the number of a step: those differ between calendars.
.opal_element_key <- function(e) {
  place <- ifelse(is.na(e$year) & is.na(e$age) & is.na(e$slot), e$index, NA)
  .opal_key(e$quantity, e$parameter, e$version, e$target, e$group, e$slot, e$kind, place, e$year,
            e$step_in_year, signif(e$age, 8))
}

# Messages --------------------------------------------------------------------------------

.opal_init_inform_clamped <- function(placed) {
  beyond <- placed[placed$beyond, , drop = FALSE]
  if (!nrow(beyond)) return(invisible())
  .opal_inform("config_selectivity_clamped", sprintf(paste(
    "init_from(): selectivity values beyond the range that their natural unit can express were",
    "set to its limit: %s."), .opal_enumerate(beyond$label, 10L)))
}

# A point of a profile: what it holds is no estimate. `estimated` has the names of the values that went
# to a row that `cfg` estimates.
.opal_init_inform_held <- function(fit, estimated) {
  held <- .opal_held_text(fit)
  if (is.null(held) || !any(fit[["pinned"]]$at$label %in% estimated)) return(invisible())
  .opal_inform("init_from_held", sprintf(paste(
    "init_from(): the fit is a point of a profile, which holds %s. That is now only a starting",
    "value: a row of `cfg` that is estimated will be estimated. To keep it, fix the row with",
    "parameter_values(cfg, ..., estimate = FALSE)."), held))
}

# The values of the fit for which `cfg` has no row. Those that a verb can make rows for are
# named with the call, as for a fit of 0.2.0's engine.
.opal_init_inform_lost <- function(cfg, fit, lost) {
  # What the model takes without a row, as in .opal_init_lost().
  same <- lost$parameter %in% c("recruitment_deviation", "initial_deviation",
                                "growth_k_multiplier") & abs(lost$value) <= 1e-8 |
    lost$parameter == "initial_f" & exp(lost$value) <= 1e-8 * (1 + 1e-6)
  lost <- lost[!same, , drop = FALSE]
  # The distribution of each dispersion's fleet in the fit; without one it is not used.
  theta <- c(length_comp_theta = "length", weight_comp_theta = "weight")
  k <- lost$parameter %in% names(theta)
  lost$distribution <- rep(NA_character_, nrow(lost))
  if (any(k)) {
    data <- .opal_term_data(fit)
    used <- do.call(rbind, lapply(names(theta), function(p) {
      d <- .opal_counted(data[[paste0(theta[[p]], "_composition")]])
      if (nrow(d)) cbind(parameter = p, d[c("of", "distribution")])
    }))
    at <- match(.opal_key(lost$parameter, lost$target), .opal_key(used$parameter, used$of))
    lost$distribution[k] <- used$distribution[at[k]] %||% NA_character_
  }
  lost <- lost[!k | !(lost$distribution %in% c("multinomial", NA)), , drop = FALSE]
  if (!nrow(lost)) return(invisible())
  p <- cfg$parameters
  addable <- vapply(seq_len(nrow(lost)), function(i) {
    parameter <- lost$parameter[i]
    switch(parameter,
           initial_f = lost$target[i] %in% .opal_config_fisheries(cfg),
           initial_deviation = !any(p$parameter == parameter),
           length_comp_theta = , weight_comp_theta =
             lost$target[i] %in% .opal_used_compositions(cfg, theta[[parameter]]),
           FALSE)
  }, NA)
  if (any(addable)) {
    items <- lapply(split(lost[addable, ], lost$parameter[addable]), function(x) {
      c(list(name = .opal_engine_name(x$parameter[1L])),
        as.list(x[c("version", "target", "index", "distribution")]),
        list(parameter = x$parameter[1L], by_name = TRUE, by_fleet = .opal_is_v7(fit)))
    })
    # The number that .opal_init_calls() reads for the distribution of a fit of 0.2.0's engine,
    # which has one.
    code <- function(parameter) {
      match(lost$distribution[lost$parameter == parameter][1L],
            c("multinomial", "dirichlet", "dirichlet_multinomial"))
    }
    .opal_init_message(cfg, unname(items), list(lf_switch = code("length_comp_theta"),
                                                wf_switch = code("weight_comp_theta")))
  }
  if (any(!addable)) {
    .opal_inform("init_from_no_rows", sprintf(paste(
      "init_from(): `cfg` has no row of the same version, fleet or index, slot, year or age for",
      "some values of the fit, so these are not carried over: %s. See ?init_from."),
      .opal_enumerate(lost$label[!addable], 10L)))
  }
}

# The parameters of `elements` of a fit of 0.2.0's engine that its record does not name, such as
# the selectivities of fleets that shared a version until opal_update() made them others.
.opal_init_inform_unnamed <- function(elements) {
  block <- unique(elements$block[is.na(elements$parameter)])
  if (!length(block)) return(character())
  label <- .opal_init_labels[block]
  .opal_inform("init_from_no_rows", sprintf(paste(
    "init_from(): the fit does not say of which version, fleet or age its values of %s are (it",
    "was changed after opal_setup()), so these are not carried over. See ?init_from."),
    .opal_enumerate(ifelse(is.na(label), block, sprintf("%s (%s)", label, block)))))
  vapply(block, function(name) .opal_legacy_spec(name)$parameter, "")
}

# Which rows of the parameters `p` hold a value that is fixed. The bias adjustments are not a
# choice of the user but go with their deviations.
.opal_init_fixed <- function(p) {
  !(p$estimate %in% TRUE) & !(p$parameter %in% .opal_engine_in_tables)
}

# `after`, the configuration `before` with the values of a fit, with the fixed ones of `before`.
.opal_init_keep_fixed <- function(before, after) {
  k <- .opal_init_fixed(before$parameters)
  after$parameters[k, c("init", "origin")] <- before$parameters[k, c("init", "origin")]
  after
}

# The fixed values of `before` that differ from those of the fit, which `after` has. `fixed`: what
# init_from() does with them. The bias adjustments, which
# go with their deviations, have a message of their own. `to`: .opal_init_rows(before).
.opal_init_inform_fixed <- function(before, after, fixed, to = .opal_init_rows(before)) {
  old <- before$parameters$init
  new <- after$parameters$init
  row <- which(.opal_init_fixed(before$parameters) &
                 abs(new - old) > 1e-8 * pmax(abs(old), abs(new)))
  if (!length(row)) return(invisible())
  label <- to$label[match(row, to$row)]
  values <- .opal_enumerate(sprintf("%s (%s in `cfg`, %s in the fit)", label,
                                    signif(old[row], 6), signif(new[row], 6)), 10L)
  .opal_inform("init_from_fixed", if (fixed == "keep") {
    sprintf(paste("init_from(): `cfg` keeps its fixed values where the fit has others: %s. To take",
                  "those of the fit: init_from(cfg, fit, fixed = \"replace\")."), values)
  } else {
    sprintf(paste("init_from(): the values of the fit replace fixed values of `cfg`: %s. To keep",
                  "those of `cfg`: init_from(cfg, fit, fixed = \"keep\")."), values)
  })
}

.opal_init_inform_kept <- function(labels) {
  if (!length(labels)) return(invisible())
  .opal_inform("init_from_no_values", sprintf(paste(
    "init_from(): the fit has no value for some parameters that `cfg` estimates, which keep",
    "their `init`: %s."), .opal_enumerate(labels, 10L)))
}

# The bias adjustments of a fit of 0.2.0's engine are not taken: said where they are others than
# those of `cfg`, because a fixed deviation then stands for another recruitment.
.opal_init_inform_bias <- function(cfg, fit) {
  if (.opal_is_v7(fit)) return(invisible())
  own <- .opal_bias_by_time(cfg)
  theirs <- .opal_fit_bias(fit)
  both <- intersect(names(own), names(theirs))
  differ <- both[abs(own[both] - theirs[both]) > 1e-8]
  if (!length(differ)) return(invisible())
  .opal_inform("init_from_bias_kept", sprintf(paste(
    "init_from(): the bias adjustment is not taken from the fit, and %d of its values differ from",
    "those of `cfg` (first: %s). The objective of `cfg` at its start is then not that of the fit.",
    "Set them with parameter_values(cfg, \"recruitment_bias_adjustment\", init = ) or",
    "\"initial_bias_adjustment\".%s"), length(differ), differ[1L],
    .opal_init_bias_rows_text(cfg$parameters, differ)))
}

# The calls that add the rows of the adjustments in `differ` where `p`, the parameters table,
# has none: parameter_values() makes them when it fixes a deviation, and gives an estimated one
# an adjustment of 1.
.opal_init_bias_rows_text <- function(p, differ) {
  deviation <- c(recruitment = "recruitment_deviation", initial = "initial_deviation")
  deviation <- deviation[names(deviation) %in% sub(" .*", "", differ) &
                           !(.opal_deviation_bias[deviation] %in% p$parameter) &
                           deviation %in% p$parameter]
  if (!length(deviation)) return("")
  calls <- vapply(deviation, function(name) {
    call <- sprintf("cfg <- parameter_values(cfg, \"%s\", %s)", name, c(
      "estimate = FALSE", "index = %s, estimate = TRUE"))
    index <- p$index[p$parameter == name & p$estimate]
    if (!length(index)) return(call[1L])
    paste0(call[1L], "; ", sprintf(call[2L], paste(deparse(as.integer(index)), collapse = "")))
  }, "")
  sprintf(" `cfg` has no such rows; to add them first: %s.", paste(calls, collapse = "; "))
}

# The bias adjustments of a configuration, named by year or age: without a row 1 for the
# recruitment of a step and 0 for an initial deviation.
.opal_bias_by_time <- function(cfg) {
  p <- cfg$parameters
  of <- function(parameter, index, default) {
    rows <- p[p$parameter == parameter, , drop = FALSE]
    value <- rows$init[match(index, rows$index)]
    ifelse(is.na(value), default, value)
  }
  step <- .opal_deviation_index(cfg, cfg$calendar$step)
  age <- p$index[p$parameter == "initial_deviation"]
  .opal_named_bias(cfg$calendar$step, of("recruitment_bias_adjustment", step, 1),
                   age, of("initial_bias_adjustment", age, 0),
                   cfg$calendar, .opal_setting(cfg, "min_age"), .opal_setting(cfg, "dt"))
}

# Those that a fit used, with the same names: also where its configuration has no rows. A fit of
# 0.2.0's engine that was not made from a configuration gives no names.
.opal_fit_bias <- function(fit) {
  if (.opal_is_v7(fit)) {
    cfg <- fit[["config"]]
    recruitment <- fit[["engine_inputs"]]$settlement
    initial <- fit[["engine_inputs"]]$initial_ages
    return(.opal_named_bias(recruitment$step, recruitment$bias_adjustment, initial$age_class,
                            initial$bias_adjustment, cfg$calendar,
                            .opal_setting(cfg, "min_age"), .opal_setting(cfg, "dt")))
  }
  # Without them in its data, 0.2.0's engine takes 1 for recruitment and 0 for the initial ages
  # (get_recruitment_prior()).
  d <- .opal_data_of(fit)
  recruitment <- as.vector(d$bias_adj_y %||% rep(1, d$n_year))
  initial <- as.vector(d$init_bias_adj_a %||% rep(0, d$n_age))
  ctx <- .opal_names_context(fit)
  if (is.null(ctx)) return(c(recruitment, initial))
  .opal_named_bias(seq_along(recruitment), recruitment, seq_along(initial), initial,
                   ctx$calendar, ctx$min_age * ctx$dt, ctx$dt)
}

.opal_named_bias <- function(step, recruitment, age_class, initial, calendar, min_age, dt) {
  at <- match(step, calendar$step)
  stats::setNames(c(recruitment, initial), c(
    paste("recruitment", calendar$year, calendar$step_in_year)[at],
    sprintf("initial age %s", signif(min_age + (age_class - 1) * dt, 8))))
}
