# The unit of catchability (#302) --------------------------------------------------------
#
# dev/ENGINE-SPEC.md section 8, dev/CONFIG-SPEC.md section 5.12. The setting
# `catchability_unit` says what the `catchability` rows of the parameters table are, with their
# bounds and the centre of their prior:
#
#   "uncentred"  log prediction = log q + log V,
#   "centred"    log prediction = log q + log V - centre, as opal 0.2.0.
#
# V is what the index sees of the stock (biomass or numbers), with creep, and `centre` the log of
# the mean of V over the rows of the index that use the same version of catchability. So log q
# "uncentred" = log q "centred" - centre. With hyperstability omega, V is V0 (v / V0)^omega, where v
# is what the index sees and V0 the same of the unfished stock; opal 0.2.0 has v^omega. For one
# index the two differ by a factor, which the centre takes up. The centre depends on the
# other parameters: a conversion is exact at the values it is made at, here the starting values
# of the configuration, or the estimates of a fit (init_from()).
#
# A start is a number in the table, also under "uncentred": bounds and the prior go with it, and
# a prior that followed the start would make another model of each new start.

# The value that each preset writes, the only place that says so. The default preset gets
# "uncentred" together with the new engine as the default engine, because the 0.2.0 engine
# cannot run it.
.opal_preset_catchability_unit <- c(default = "centred", legacy = "centred")

# The unit of a configuration. One without the setting was written when there was only this one.
.opal_catchability_unit <- function(cfg) .opal_setting(cfg, "catchability_unit", "centred")

# The unit of a fit of either engine.
.opal_fit_catchability_unit <- function(fit) {
  if (.opal_is_v7(fit)) fit[["engine_inputs"]]$options$catchability_unit else "centred"
}

# The unit of a version of catchability under "uncentred" in a table of estimates: the index per
# unit of biomass or per unit of numbers. The centred one has none.
.opal_uncentred_unit <- function(cfg, version) {
  vm <- cfg$version_map
  targets <- vm$target[vm$quantity == "catchability" & vm$version %in% version]
  units <- cfg$data$indices$units[cfg$data$indices$index %in% targets]
  count <- .opal_setting(cfg, "count_units")
  # An index has one unit, and indices with one catchability have the same kind.
  paste("per", if (.opal_engine_in_weight(units[1L])) {
    .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), count)
  } else {
    count
  })
}

# The upper bound of a default row, as a multiple of its start; the lower one is 0.001 times it.
# The start under "uncentred" is that of an unfished stock, so the fitted value is above it by 1
# over the mean depletion, and by more where the start of B0 is too high: 10 times is too near
# for a stock that is down to a few percent.
.opal_catchability_upper <- c(centred = 10, uncentred = 1000)

# The centres ----------------------------------------------------------------------------

# A row for each index and version of catchability with observations, in the order of
# `index_records`: `index`, `version` (name), `rows`, `position` in `log_cpue_q`, `centre`, and
# `level`, the mean of the log observations; at `parameters`, whatever the unit of `inputs`.
.opal_catchability_centres <- function(parameters, inputs) {
  r <- inputs$index_records
  # Without q and without a centre: the log of V.
  parameters$log_cpue_q <- 0 * parameters$log_cpue_q
  inputs$options$catchability_unit <- "uncentred"
  walk <- .opal_engine(parameters, inputs)
  log_v <- .opal_index_expected(walk$vulnerable, parameters, inputs, walk$vulnerable_unfished)$mean
  group <- .opal_key(r$index, r$catchability)
  first <- which(!duplicated(group))
  by_group <- function(f) vapply(first, function(i) f(which(group == group[i])), 1)
  values <- inputs$version_values
  values <- values[values$parameter == "log_cpue_q", , drop = FALSE]
  .opal_data_frame(list(
    index = r$index[first], version = inputs$versions$name[r$catchability[first]],
    rows = as.integer(by_group(length)),
    position = values$position[match(r$catchability[first], values$version)],
    centre = by_group(function(k) log(mean(exp(log_v[k])))),
    level = by_group(function(k) mean(inputs$index_obs[r$obs[k]]))), length(first))
}

# The centres of `inputs` at the starting values, with those of a stock at its unfished equilibrium
# (`unfished`): that one does not depend on the catches, which can bring a stock with a poor start
# of B0 to nothing.
.opal_start_and_unfished <- function(inputs) {
  out <- .opal_catchability_centres(inputs$parameters, inputs)
  without <- .opal_without_fishing(inputs)
  out$unfished <- .opal_catchability_centres(without$parameters, without)$centre
  out
}

# `inputs` of the unfished equilibrium: no catch, no initial fishing, and every recruitment that of
# the stock-recruit curve.
.opal_without_fishing <- function(inputs) {
  inputs$removals$catch <- 0 * inputs$removals$catch
  inputs$initial_removals <- inputs$initial_removals[0L, , drop = FALSE]
  for (name in intersect(c("rdev_est", "init_rdev_a"), names(inputs$parameters))) {
    inputs$parameters[[name]] <- 0 * inputs$parameters[[name]]
  }
  inputs$deviation_map$r0 <- 0 * inputs$deviation_map$r0
  inputs$settlement$bias_adjustment <- 0 * inputs$settlement$bias_adjustment
  inputs$initial_ages$bias_adjustment <- 0 * inputs$initial_ages$bias_adjustment
  inputs
}

# The centres of a configuration at its starting values, also those of an index that the
# likelihood leaves out. An error with the reason when the model cannot be set up or has no
# finite values there.
.opal_start_centres <- function(cfg) {
  cfg$likelihood$use[cfg$likelihood$component %in% "index"] <- TRUE
  # The centres are the same in both units, but some models are an error in one of them.
  cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", "centred")
  setup <- suppressMessages(suppressWarnings(opal_setup(cfg, engine = "event_walk")))
  out <- .opal_start_and_unfished(setup$engine_inputs)
  if (!all(is.finite(c(out$centre, out$unfished)))) {
    stop("the stock that an index sees is not finite at the starting values", call. = FALSE)
  }
  out
}

# The centre of each version in `centres`, by its name: for a version, or versions with one
# `share` label in the rows `q`, that stand for several centres, their mean by observation
# (`several`).
.opal_version_centres <- function(centres, q) {
  label <- q$share[match(centres$version, q$version)]
  value <- ifelse(is.na(label), .opal_key("version", centres$version), .opal_key("share", label))
  total <- function(x) as.numeric(tapply(x, value, sum)[value])
  centres$several <- unname(as.integer(table(value)[value])) > 1L
  for (name in intersect(c("centre", "unfished"), names(centres))) {
    over_rows <- total(centres[[name]] * centres$rows) / total(centres$rows)
    centres[[name]] <- ifelse(centres$several, over_rows, centres[[name]])
  }
  centres[!duplicated(centres$version), , drop = FALSE]
}

# Changing the rows ------------------------------------------------------------------------

# `cfg` with the catchability of each version in `shift` (names) multiplied by exp(shift): start,
# bounds and centre of the prior. A version without a shift takes that of its `share` label.
.opal_shift_catchability <- function(cfg, shift) {
  p <- cfg$parameters
  k <- which(p$parameter == "catchability")
  by <- unname(shift[p$version[k]])
  for (label in unique(stats::na.omit(p$share[k]))) {
    tied <- p$share[k] %in% label
    by[tied & is.na(by)] <- stats::na.omit(by[tied])[1L]
  }
  k <- k[!is.na(by)]
  by <- exp(by[!is.na(by)])
  for (column in c("init", "lower", "upper")) p[[column]][k] <- p[[column]][k] * by
  centred <- p$prior[k] == "lognormal"
  p$prior_par1[k[centred]] <- p$prior_par1[k[centred]] * by[centred]
  cfg$parameters <- p
  cfg
}

# Which rows of the parameters table have the default bounds of catchability, and which its default
# prior, in the unit of `cfg`. Both were written around one start, which `init` can have left
# since, as after init_from(): it is known by the lower bound, 0.001 times it, or by the rule that
# gives the start, for which the `centres` are needed. `other`: the versions with a lognormal prior
# of the default SD and another centre, which is taken for the user's.
.opal_default_catchability <- function(cfg, centres) {
  p <- cfg$parameters
  rows <- p$parameter == "catchability"
  start <- p$lower / 0.001
  same <- function(x, y) abs(x / y - 1) < 1e-6
  is_start <- same(start, p$init) | same(start, p$prior_par1) %in% TRUE |
    rows & .opal_start_by_rule(cfg, start, centres)
  sd <- .opal_default_prior_rule("catchability", cfg)$sd
  like_default <- rows & .opal_setting(cfg, "preset") == "default" & p$prior == "lognormal" &
    p$prior_par2 %in% sd & p$prior_lambda %in% 1
  prior <- like_default & (same(p$prior_par1, start) | same(p$prior_par1, p$init) |
                             .opal_start_by_rule(cfg, p$prior_par1, centres)) %in% TRUE
  upper <- .opal_catchability_upper[[.opal_catchability_unit(cfg)]] * start
  list(upper = which(rows & is_start & same(p$upper, upper)), prior = which(prior),
       other = p$version[like_default & !prior])
}

# setting(cfg, "catchability_unit", unit): the setting and the rows, with a message. A start that
# opal_config() or form() has written becomes that of the new unit, by its rule there
# (.opal_uncentred_start()); one that a user or a fit gave is converted at the starting values,
# so the predictions there stay as they are. Default bounds and a default prior become those of the
# new unit.
.opal_change_catchability_unit <- function(cfg, unit) {
  cfg <- .opal_migrate_config(cfg, inform = FALSE)
  from <- .opal_catchability_unit(cfg)
  set <- function(cfg) {
    cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", unit)
    cfg
  }
  q <- cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
  if (from == unit || !nrow(q) || !nrow(cfg$data$indices)) return(set(cfg))
  mixed <- if (unit == "uncentred") .opal_mixed_catchability(cfg)
  if (length(mixed)) .opal_abort("setup_catchability_mixed", mixed)
  centres <- tryCatch(.opal_start_centres(cfg), error = function(e) {
    .opal_abort("verb_catchability_unit", sprintf(paste(
      "setting(): catchability is converted to \"%s\" at the starting values of the model, which",
      "cannot be calculated: %s\nChange catchability_unit when the model is complete."),
      unit, conditionMessage(e)))
  })
  .opal_refuse_fixed_catchability(q, centres, unit)
  of_version <- .opal_version_centres(centres, q)
  row <- match(.opal_key("catchability", of_version$version),
               .opal_key(cfg$parameters$parameter, cfg$parameters$version))
  by_rule <- .opal_start_by_rule(cfg, cfg$parameters$init, centres)[row]
  .opal_refuse_collapsed(of_version[!by_rule, , drop = FALSE])
  default <- .opal_default_catchability(cfg, centres)
  centre <- ifelse(by_rule, of_version$unfished, of_version$centre)
  sign <- if (unit == "uncentred") -1 else 1
  out <- set(.opal_shift_catchability(cfg, stats::setNames(sign * centre, of_version$version)))
  p <- out$parameters
  p$upper[default$upper] <- .opal_catchability_upper[[unit]] * p$lower[default$upper] / 0.001
  p$prior_par2[default$prior] <- .opal_default_prior_rule("catchability", out)$sd
  out$parameters <- p
  .opal_inform_catchability_unit(q, out, of_version, unit, default)
  out
}

# Whether `value`, one for each row of the parameters table, is the start that the rule of the unit
# of `cfg` gives: the level of the index, under "uncentred" over the unfished stock, for which
# it needs the `centres`.
.opal_start_by_rule <- function(cfg, value, centres = NULL) {
  p <- cfg$parameters
  rule <- rep(NA_real_, nrow(p))
  k <- which(p$parameter == "catchability")
  rule[k] <- vapply(p$version[k], function(v) .opal_index_scale(cfg, v) %||% NA_real_, 1)
  if (.opal_catchability_unit(cfg) == "uncentred") {
    of_version <- if (is.null(centres)) NULL else .opal_version_centres(centres, p[k, ])
    unfished <- of_version$unfished[match(p$version[k], of_version$version)]
    rule[k] <- if (is.null(unfished)) NA_real_ else rule[k] / exp(unfished)
  }
  (abs(value / rule - 1) < 1e-6) %in% TRUE
}

# One value for an index in weight and one in numbers: under "uncentred" it would be per unit of
# biomass and per unit of numbers at once. The text of the error, or NULL.
.opal_mixed_catchability <- function(cfg) {
  q <- cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
  vm <- cfg$version_map[cfg$version_map$quantity == "catchability", , drop = FALSE]
  d <- cfg$data$indices
  in_weight <- .opal_engine_in_weight(d$units[match(vm$target, d$index)])
  label <- q$share[match(vm$version, q$version)]
  value <- ifelse(is.na(label), .opal_key("version", vm$version), .opal_key("share", label))
  kinds <- tapply(in_weight, value, function(x) length(unique(x)))
  k <- which(value %in% names(kinds)[kinds > 1L])
  if (!length(k)) return(NULL)
  sprintf(paste(
    "The indices %s are in weight and in numbers and have one catchability. With",
    "catchability_unit = \"uncentred\" that is the index per unit of the stock, which cannot be",
    "one number for both. Give the ones in numbers a catchability of their own: a row in",
    "`cfg$versions` and in `cfg$parameters`, without a common `share` label, and its version in",
    "`cfg$version_map`. Or take the other unit:",
    "cfg <- setting(cfg, \"catchability_unit\", \"centred\")."),
    .opal_enumerate(vm$target[k], 10L, quote = TRUE))
}

.opal_setup_check_mixed_catchability <- function(cfg, issue) {
  if (.opal_catchability_unit(cfg) != "uncentred") return(invisible())
  text <- .opal_mixed_catchability(cfg)
  if (length(text)) issue("setup_catchability_mixed", text)
}

# Stops where the catches leave next to nothing of the stock at the starting values: a value
# converted there, and its bounds, would be too large by as much.
.opal_refuse_collapsed <- function(centres) {
  left <- exp(centres$centre - centres$unfished)
  k <- which(left < 0.01)
  if (!length(k)) return(invisible())
  .opal_abort("verb_catchability_unit", sprintf(paste(
    "setting(): catchability is converted at the starting values of the model, and there the",
    "catches leave almost nothing of the stock that %s stands for (%s of the unfished one). Give a",
    "higher start of B0 first, with parameter_values(cfg, \"B0\", init = )."),
    .opal_enumerate(centres$version[k], 10L, quote = TRUE), format(signif(min(left[k]), 2))))
}

# A fixed value has no other unit: converted at the start, it would hold the stock at the size it
# has there.
.opal_refuse_fixed_catchability <- function(q, centres, unit) {
  fixed <- q$version[!(q$estimate %in% TRUE) & q$version %in% centres$version]
  if (!length(fixed)) return(invisible())
  versions <- paste(deparse(fixed), collapse = "")
  .opal_abort("verb_catchability_fixed", sprintf(paste(
    "setting(): catchability of %s is fixed, and a fixed value cannot be converted to \"%s\":",
    "the size of the stock at the starting values would decide it. Estimate it before the change:",
    "cfg <- parameter_values(cfg, \"catchability\", version = %s, estimate = TRUE);",
    "cfg <- setting(cfg, \"catchability_unit\", \"%s\"). To fix it again, give a value in the new",
    "unit with parameter_values(), as `init` with estimate = FALSE."),
    .opal_enumerate(fixed, 10L, quote = TRUE), unit, versions, unit))
}

.opal_inform_catchability_unit <- function(before, cfg, of_version, unit, default) {
  after <- cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
  k <- match(of_version$version, before$version)
  now <- after$init[match(of_version$version, after$version)]
  several <- of_version$version[of_version$several]
  tied <- before$share[!is.na(before$share) & before$version %in% of_version$version]
  left <- before$version[!(before$version %in% of_version$version | before$share %in% tied)]
  .opal_inform("verb_catchability_unit", paste(c(
    sprintf("setting(): catchability is now %s (\"%s\"): %s.",
            .opal_catchability_unit_text(unit), unit,
            .opal_enumerate(sprintf("%s %s (was %s)", of_version$version, signif(now, 4),
                                    signif(before$init[k], 4)), 10L)),
    paste("Bounds and the centres of priors are converted with it, and stay when the start of B0",
          "changes."),
    if (length(default$prior)) sprintf("The default prior has an SD of %s in this unit.",
                                       .opal_default_prior_rule("catchability", cfg)$sd),
    if (length(default$other)) sprintf(paste(
      "The prior of %s has another centre than the default one and keeps its SD; the default one",
      "here has %s."), .opal_enumerate(default$other, 10L, quote = TRUE),
      .opal_default_prior_rule("catchability", cfg)$sd),
    if (length(several)) sprintf(paste(
      "%s stands for several series, each with a mean of its own, so the model changes:",
      "\"centred\" lets their levels differ, \"uncentred\" does not."),
      .opal_enumerate(several, 10L, quote = TRUE)),
    if (length(left)) sprintf("Not converted, because no observation uses it: %s.",
                              .opal_enumerate(left, 10L, quote = TRUE))), collapse = " "))
}

.opal_catchability_unit_text <- function(unit) {
  if (unit == "uncentred") "the index over the vulnerable stock" else
    "the index over the mean of its predictions"
}

# Starts under "uncentred" -----------------------------------------------------------------

# The rows of `versions`, with the start of the unit "centred" (the geometric mean of the index),
# as a start of the unit "uncentred": the level of the index over the unfished stock at the
# starting values (ENGINE-SPEC R38). That is too low by the mean depletion of the stock, but it is
# right within a small factor also where the catches bring the stock to nothing at a poor
# start of B0. Where the model has no values yet, or no observation uses a version, q is 1,
# with a message.
.opal_uncentred_start <- function(cfg, versions) {
  if (!length(versions)) return(cfg)
  rows <- function(cfg) cfg$parameters[cfg$parameters$parameter == "catchability" &
                                         cfg$parameters$version %in% versions, , drop = FALSE]
  reason <- NULL
  centres <- tryCatch(.opal_start_centres(cfg), error = function(e) {
    reason <<- conditionMessage(e)
    data.frame(version = character())
  })
  shift <- stats::setNames(-log(rows(cfg)$init), rows(cfg)$version)
  if (nrow(centres)) {
    of_version <- .opal_version_centres(centres, rows(cfg))
    known <- of_version$version %in% versions
    shift[of_version$version[known]] <- -of_version$unfished[known]
  }
  none <- setdiff(versions, centres$version)
  if (length(none)) {
    .opal_inform("catchability_start_unknown", sprintf(paste(
      "Catchability of %s starts at 1, with bounds of 0.001 and 1000: its level is that of the",
      "index over the unfished stock at the starting values, %s. When the model is complete,",
      "calculate it with %s."),
      .opal_enumerate(none, 10L, quote = TRUE),
      if (is.null(reason)) "and no observation uses it" else
        paste("which cannot be calculated:", sub("[.]?\\s*$", "", reason)),
      .opal_catchability_restart_call(cfg, none)))
  }
  cfg <- .opal_shift_catchability(cfg, shift)
  k <- cfg$parameters$parameter == "catchability" & cfg$parameters$version %in% versions
  cfg$parameters$upper[k] <- .opal_catchability_upper[["uncentred"]] * cfg$parameters$init[k]
  cfg
}

# The calls that give `versions` their start again.
.opal_catchability_restart_call <- function(cfg, versions) {
  vm <- cfg$version_map
  index <- unique(vm$target[vm$quantity == "catchability" & vm$version %in% versions])
  paste(sprintf("cfg <- form(cfg, \"catchability\", \"%s\", \"estimated\")", index),
        collapse = "; ")
}

# opal_setup() -----------------------------------------------------------------------------

# A `catchability_unit` that is not the preset's (ENGINE-SPEC 9.1).
.opal_setup_message_catchability_unit <- function(cfg, issue) {
  unit <- .opal_catchability_unit(cfg)
  of_preset <- .opal_setting_of_preset(cfg, "catchability_unit")
  if (is.null(of_preset) || unit == of_preset || !nrow(cfg$data$indices)) return(invisible())
  .opal_inform("setup_catchability_unit", sprintf(
    "Catchability is %s (catchability_unit = \"%s\"; the %s preset has \"%s\").",
    .opal_catchability_unit_text(unit), unit, .opal_setting(cfg, "preset"), of_preset))
}

# Estimated values under "uncentred" that are far from the level of their index, or whose bounds
# leave it out: B0, growth or selectivity was changed after q was calculated, or the setting was
# edited in the table, without the rows. The level is that of the index over a stock between the
# unfished one and the one at the starting values; far is a factor of 10 beyond both.
.opal_setup_message_catchability_start <- function(cfg, inputs) {
  if (.opal_catchability_unit(cfg) != "uncentred" || is.null(inputs) ||
        !nrow(inputs$index_records) || length(inputs$not_run)) return(invisible())
  centres <- .opal_informing(.opal_start_and_unfished(inputs))
  if (is.null(centres)) return(invisible())
  p <- cfg$parameters
  q <- p[match(.opal_key("catchability", centres$version), .opal_key(p$parameter, p$version)), ]
  low <- exp(centres$level - pmax(centres$centre, centres$unfished))
  high <- exp(centres$level - pmin(centres$centre, centres$unfished))
  far <- q$init < low / 10 | q$init > high * 10 | q$lower > high | q$upper < low
  k <- which(q$estimate & far)
  if (!length(k)) return(invisible())
  number <- function(x) vapply(signif(x[k], 3), format, "")
  .opal_inform("setup_catchability_start", sprintf(paste(
    "The start of catchability, or its bounds, are far from the level of the index over the stock:",
    "%s. B0 or another start may have been changed after catchability was calculated. A start at",
    "the level of the index over the unfished stock: %s. A prior that is still centred on the",
    "start moves with it; another prior, and a `share` label, stay."),
    .opal_enumerate(sprintf("%s starts at %s in %s to %s, the level is %s to %s",
                            centres$version[k], number(q$init), number(q$lower), number(q$upper),
                            number(low), number(high)), 10L),
    .opal_catchability_start_calls(cfg, centres, centres$version[k])))
}

# The calls that move `versions` to the level of their index over the unfished stock, with bounds
# where theirs are the default ones or leave the new start out. Rows with one `share` label, and
# a version of several indices, get one value, the mean by observation, as in a conversion.
.opal_catchability_start_calls <- function(cfg, centres, versions) {
  q <- cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
  value_of <- function(version) {
    label <- q$share[match(version, q$version)]
    ifelse(is.na(label), .opal_key("version", version), .opal_key("share", label))
  }
  of_centre <- value_of(centres$version)
  log_start <- tapply((centres$level - centres$unfished) * centres$rows, of_centre, sum) /
    tapply(centres$rows, of_centre, sum)
  q <- q[value_of(q$version) %in% value_of(versions), , drop = FALSE]
  start <- signif(exp(as.numeric(log_start[value_of(q$version)])), 4)
  upper <- .opal_catchability_upper[["uncentred"]]
  move <- abs(q$upper / q$lower / (upper / 0.001) - 1) < 1e-6 | start < q$lower | start > q$upper
  bounds <- ifelse(move %in% TRUE, sprintf(", lower = %s, upper = %s", signif(0.001 * start, 4),
                                           signif(upper * start, 4)), "")
  paste(sprintf("cfg <- parameter_values(cfg, \"catchability\", version = \"%s\", init = %s%s)",
                q$version, start, bounds), collapse = "; ")
}

# Migration ----------------------------------------------------------------------------------

# A configuration of format 2 in format 3: with `catchability_unit`, and "centred", because that
# is what its catchability means. Its model does not change. Any other is returned as it is.
.opal_migrate_config <- function(cfg, inform = TRUE) {
  if (!identical(as.numeric(.opal_stored_config_format(cfg)), 2)) return(cfg)
  if (!("catchability_unit" %in% cfg$settings$setting)) {
    cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", "centred")
  }
  cfg$settings <- .opal_place_setting(cfg$settings, "config_format", .opal_config_format)
  if (inform) {
    .opal_inform("setup_config_migrated", sprintf(paste(
      "This configuration was written by an earlier version of opal, in format 2. It is read as",
      "format %d with catchability_unit = \"%s\", so its model does not change. For catchability",
      "as the index over the vulnerable stock, which needs engine = \"event_walk\":",
      "cfg <- setting(cfg, \"catchability_unit\", \"uncentred\")."),
      .opal_config_format, .opal_catchability_unit(cfg)))
  }
  cfg
}

# `settings` with a global setting at `value`, in the order in which opal_config() writes them.
.opal_place_setting <- function(settings, name, value) {
  settings <- .opal_set_settings(settings, stats::setNames(list(value), name))
  settings <- settings[order(match(settings$setting, names(.opal_settings_spec))), , drop = FALSE]
  row.names(settings) <- NULL
  settings
}
