# Comparing fits of both engines (#301) -------------------------------------------------
#
# What opal_compare() needs when a fit of the new engine is among the fits: which terms of the
# objective can be compared, the rules and forms in which the models differ, and estimates
# matched by name. Fits of 0.2.0's engine alone are compared by position (R/opal-compare.R).

# Terms of the objective ------------------------------------------------------------------

# What opal_compare() says of the objectives of `fits` beside that of the `reference`, a row for
# each: `values`, the terms, NA for one that the fit does not have; `comparable`; `differs`,
# the names of what differs separated by ", ", or NA: of a fit that cannot be compared, what
# keeps it from that (.opal_observations); and `rounded`, those of `differs` whose observations
# are the same only within the rounding to whole fish.
.opal_compare_objectives <- function(fits, reference) {
  fits <- unname(fits)
  # First, because it stops at a stored fit that this version of the engine reads otherwise.
  values <- lapply(fits, .opal_term_values)
  data <- lapply(fits, function(fit) c(.opal_term_data(fit), .opal_other_data(fit)))
  # The penalty on catch that is not there is only a guard: two rules for it are no difference
  # between two fits in which it is nothing.
  penalty <- vapply(values, `[[`, 1, "penalty") > formals(opal_check)$penalty_tolerance
  how <- lapply(seq_along(fits), function(i) {
    out <- .opal_table_differences(data[[i]], data[[reference]])
    if (!penalty[i] && !penalty[reference]) out[["penalty"]] <- "no"
    out
  })
  comparable <- !vapply(how, function(x) any(x == "observations"), NA)
  named <- function(kinds) {
    vapply(how, function(x) {
      if (any(x %in% kinds)) paste(names(x)[x %in% kinds], collapse = ", ") else NA_character_
    }, "")
  }
  values <- Map(function(value, data) {
    value[!vapply(data[names(value)], function(d) nrow(.opal_counted(d)), 1L)] <- NA
    as.data.frame(as.list(value))
  }, values, data)
  list(values = do.call(rbind, values), comparable = comparable,
       differs = ifelse(comparable, named(c("note", "rounding")), named("observations")),
       rounded = ifelse(comparable, named("rounding"), NA),
       # For the message: " of 'a'", by term, where only some of its fleets or series differ.
       where = lapply(seq_along(fits), function(i) {
         vapply(stats::setNames(nm = names(how[[i]])), function(name) {
           # The priors and the rest are of no fleet or series.
           named <- c("index", "length_composition", "weight_composition")
           if (how[[i]][[name]] == "no" || !name %in% named) return("")
           of <- .opal_differing(data[[i]][[name]], data[[reference]][[name]],
                                 if (how[[i]][[name]] == "observations") .opal_observations[[name]])
           if (length(of)) paste(" of", .opal_enumerate(of, quote = TRUE)) else ""
         }, "")
       }))
}

# `see`: whether to name the call that shows the terms.
.opal_inform_objectives <- function(compared, labels, reference, see) {
  # "'b' (index and prior)" for each fit in `k`.
  named <- function(k, differs = compared$differs) {
    what <- vapply(k, function(i) {
      terms <- strsplit(differs[i], ", ", fixed = TRUE)[[1L]]
      .opal_enumerate(paste0(gsub("_", " ", terms), compared$where[[i]][terms]), max = 10L)
    }, "")
    .opal_enumerate(sprintf("'%s' (%s)", labels[k], what), 10L)
  }
  no <- which(!compared$comparable)
  note <- which(compared$comparable & !is.na(compared$differs))
  rounded <- which(!is.na(compared$rounded))
  if (!length(c(no, note))) return(invisible())
  .opal_inform("compare_objective", paste(c(
    "opal_compare():",
    if (length(no)) sprintf(paste(
      "The objective cannot be compared for %s: the observations, their distribution or the",
      "random effects in parentheses are not those of '%s'."), named(no), labels[[reference]]),
    if (length(note)) sprintf(paste(
      "A difference in the objective is not only a difference in fit for %s: the weights, sample",
      "sizes, SDs, priors, rules, deviations or fixed inputs of what is in parentheses are not",
      "those of '%s'."), named(note), labels[[reference]]),
    if (length(rounded)) sprintf(paste(
      "The observations may differ too for %s, by no more than the rounding to whole fish."),
      named(rounded, compared$rounded)),
    if (see) "See opal_compare(..., what = \"objective\")."),
    collapse = " "))
}

# Rules and forms -------------------------------------------------------------------------

# How 0.2.0's engine does what the new engine has a choice of (its `options`): the rules of the
# "legacy" preset and the only catch method and initial state it has.
.opal_rules_v6 <- c(spawning_classes = "all", penalty_reads = "sum_of_rates",
                    length_within_age = "average", length_grid_tails = "renormalise",
                    catchability_unit = "centred",
                    catch_method = "harvest_rate", initial_state = "equilibrium")

# The rules and forms of a fit by name, as text: the engine, its rules, and the form of each
# curve; "(unknown)" for all selectivities of a fit that does not name them.
.opal_fit_rules <- function(fit) {
  c(engine = .opal_engine_of(fit), `held by a profile` = .opal_held_text(fit),
    if (.opal_is_v7(fit)) .opal_rules_of_v7(fit) else .opal_rules_of_v6(fit))
}

.opal_rules_of_v7 <- function(fit) {
  inputs <- fit[["engine_inputs"]]
  rules <- c(names(.opal_rules_v6), "growth_plus_group")
  # Rules on the length bins say nothing of a model without them.
  if (is.null(inputs$length_bins)) rules <- setdiff(rules, c("length_grid_tails", "length_within_age"))
  forms <- .opal_curve_forms(fit)
  averages <- if (length(inputs$averaged)) "yes" else "no"
  c(unlist(inputs$options[rules]), average_catchability = averages, .opal_named_cv_rule(fit),
    stats::setNames(forms$form, .opal_form_label(forms)))
}

# The growth and selectivity curves: `quantity`, the `name` of the version and its `form`.
.opal_curve_forms <- function(x) {
  v <- x[["engine_inputs"]]$versions
  v <- v[v$quantity %in% c("growth", "growth_variability", "selectivity_length",
                           "selectivity_age") & v$form != "none", c("quantity", "name", "form")]
  row.names(v) <- NULL
  v
}

# These as one line: "growth von_bertalanffy; selectivity length logistic ('a' and 'b')".
.opal_forms_text <- function(forms) {
  what <- paste(gsub("_", " ", forms$quantity), forms$form)
  who <- vapply(split(forms$name, factor(what, unique(what))), .opal_enumerate, "", quote = TRUE)
  named <- forms$quantity[match(names(who), what)] %in%
    c(forms$quantity[duplicated(forms$quantity)], "selectivity_length", "selectivity_age")
  paste0(names(who), ifelse(named, paste0(" (", who, ")"), ""), collapse = "; ")
}

# "growth" for the only version of a quantity, else "growth of 'female'"; that of a fleet or
# survey is always named. Words are apart, but for those in the name of a version.
.opal_form_label <- function(versions) {
  one <- !(versions$quantity %in% versions$quantity[duplicated(versions$quantity)]) &
    !grepl("^selectivity", versions$quantity)
  quantity <- gsub("_", " ", versions$quantity)
  ifelse(one, quantity, sprintf("%s of '%s'", quantity, versions$name))
}

# The rule for the CV outside the reference ages as text, NULL where there is nothing for it.
.opal_cv_rule_v7 <- function(inputs) {
  o <- inputs$options
  rows <- function(version, name) {
    v <- inputs$version_values
    v[v$version == version & v$parameter == name, , drop = FALSE]
  }
  # Each growth curve with the variability that goes with it. An unfinished configuration given to
  # init_from() can lack one of them.
  used <- unique(inputs$biology[c("growth", "growth_variability")])
  used <- used[!is.na(used$growth) &
                 inputs$versions$form[used$growth_variability] %in% "cv", , drop = FALSE]
  outside <- vapply(used$growth, function(growth) {
    place <- function(name) {
      inputs$constants[[name]][rows(growth, name)$position] - o$first_growth_age + 1
    }
    .opal_growth_has_outside(place("A1"), place("A2"), o$n_age, o$growth_plus_group,
                             nrow(rows(growth, "log_k_mult")))
  }, NA)
  if (any(outside)) o$growth_cv_outside
}
.opal_cv_rule_v6 <- function(data) {
  plus_group <- if (isTRUE(data$growth_plus_group_adjust)) "ss3_approximation" else "none"
  if (!identical(data$growth_sd_model %||% "cv", "cv") || is.null(data$A1) || is.null(data$A2) ||
        !.opal_growth_has_outside(data$A1, data$A2, data$n_age, plus_group,
                                  length(data$k_mult_ages))) return(NULL)
  if (isTRUE(data$growth_cv_hold)) "held" else "line"
}
.opal_cv_rule <- function(fit) {
  if (.opal_is_v7(fit)) .opal_cv_rule_v7(fit[["engine_inputs"]]) else
    .opal_cv_rule_v6(.opal_data_of(fit))
}
.opal_cv_rule_name <- "CV of length outside the reference ages"
.opal_named_cv_rule <- function(fit) {
  rule <- .opal_cv_rule(fit)
  if (!is.null(rule)) stats::setNames(rule, .opal_cv_rule_name)
}

# The only rule in which fits of 0.2.0's engine can differ, as .opal_compare_rules() gives those
# of others; NULL when they do not.
.opal_compare_cv_rule <- function(fits) {
  rule <- lapply(fits, function(fit) .opal_cv_rule(fit) %||% NA_character_)
  if (!all(c("held", "line") %in% unlist(rule))) return(NULL)
  out <- data.frame(rule = .opal_cv_rule_name, rule, stringsAsFactors = FALSE, check.names = FALSE)
  names(out) <- c("rule", names(fits))
  out
}

.opal_rules_of_v6 <- function(fit) {
  d <- .opal_data_of(fit)
  sel <- .opal_sel_fit_context(fit)
  forms <- if (!is.null(sel)) {
    of <- data.frame(quantity = sel$sel_quantity, name = sel$sel_version, form = sel$sel_form)
    of <- unique(of)
    stats::setNames(of$form, .opal_form_label(of))
  }
  growth <- .opal_form_codes("growth")
  growth <- growth[match(d$growth_model %||% "vonB", growth)]
  c(.opal_rules_v6, average_catchability = "no",
    growth_plus_group = if (isTRUE(d$growth_plus_group_adjust)) "ss3_approximation" else "none",
    .opal_named_cv_rule(fit), growth = names(growth),
    `growth variability` = d$growth_sd_model %||% "cv", forms)
}

# The rules in which the fits differ: a data frame with a row for each, `rule`, and a column for
# each fit; NA for a fit that has no such curve.
.opal_compare_rules <- function(fits) {
  rules <- lapply(fits, .opal_fit_rules)
  names <- unique(unlist(lapply(rules, names)))
  values <- Map(function(x, fit) {
    x <- unname(x[names])
    if (!.opal_is_v7(fit) && is.null(.opal_sel_fit_context(fit))) {
      x[startsWith(names, "selectivity")] <- "(unknown)"
    }
    x
  }, rules, fits)
  same <- vapply(seq_along(names), function(i) {
    length(unique(vapply(values, `[`, "", i))) == 1L
  }, NA)
  out <- data.frame(rule = names, values, stringsAsFactors = FALSE, check.names = FALSE)
  names(out) <- c("rule", names(fits))
  out <- out[!same, , drop = FALSE]
  row.names(out) <- NULL
  out
}

# "Differ in" and a line for each rule above that differs: its values, each with the fits that
# have it.
.opal_print_rules <- function(rules) {
  if (!NROW(rules)) return(invisible())
  cat("Differ in\n")
  fits <- names(rules)[-1L]
  for (i in seq_len(nrow(rules))) {
    value <- unlist(rules[i, -1L])
    value[is.na(value)] <- "(none)"
    by_value <- split(fits, factor(value, unique(value)))
    rule <- rules$rule[i]
    cat("  ", if (grepl(" of '", rule)) rule else gsub("_", " ", rule), ": ",
        paste0(names(by_value), " (", vapply(by_value, .opal_enumerate, ""), ")", collapse = "; "),
        "\n", sep = "")
  }
}

# Estimates -------------------------------------------------------------------------------

# The estimated fixed effects of a fit by label: a row for each quantity and label, so several
# for an estimate that several rows of the configuration share. NULL where the fit has no names.
.opal_named_estimates <- function(fit) {
  named <- .opal_named_rows(fit)
  e <- named$elements
  if (is.null(e)) return(NULL)
  e <- .opal_of_every_index(e[!is.na(e$position) & !is.na(e$parameter), , drop = FALSE])
  # Length and age selectivity can have slots of one name.
  e$key <- .opal_key(e$quantity, e$label)
  list(elements = e[!duplicated(e$key), , drop = FALSE], dt = named$dt)
}

# The elements `e` of a fit, with a row for each name of an estimate with several: the indices
# where 0.2.0's engine has one value for several of them, and the steps of a year with one
# recruitment deviation, after the year itself.
.opal_of_every_index <- function(e) {
  # A point of a profile can have nothing left to estimate.
  if (!nrow(e)) return(e)
  also <- strsplit(ifelse(is.na(e$also), "", e$also), "; ", fixed = TRUE)
  label <- as.character(unlist(Map(c, e$label, also), use.names = FALSE))
  e <- e[rep(seq_len(nrow(e)), 1L + lengths(also)), , drop = FALSE]
  number <- sequence(1L + lengths(also)) - 1L
  e$label <- label
  k <- !is.na(e$also) & e$quantity %in% "recruitment_deviation"
  e$step_in_year[k & number > 0L] <- number[k & number > 0L]
  k <- !is.na(e$also) & !k
  of <- substr(label, 1L, nchar(label) - nchar(e$parameter) - 1L)
  e$version[k & !is.na(e$version)] <- of[k & !is.na(e$version)]
  e$target[k & !is.na(e$target)] <- of[k & !is.na(e$target)]
  e
}

# The values of `estimates` on the engine scale of `reference`, rows of the same labels: the
# grid of a selectivity curve and the length of a step can be others in another model.
.opal_on_reference_scale <- function(estimates, dt, reference, reference_dt) {
  value <- estimates$value
  same <- (estimates$mu == reference$mu & estimates$s == reference$s) %in% TRUE |
    (is.na(reference$kind) & dt == reference_dt)
  natural <- .opal_table_values(estimates, dt)$estimate
  k <- which(!same & !is.na(reference$kind))
  value[k] <- .opal_sel_to_engine(natural[k], reference$kind[k], reference$mu[k], reference$s[k])
  for (i in which(!same & is.na(reference$kind))) {
    value[i] <- .opal_parameter_to_engine(natural[i], reference$parameter[i], reference_dt)
  }
  value
}

# The columns of opal_compare(parameters = TRUE): the largest difference from the reference
# over the estimates that both have, found by their labels. What only one of them estimates,
# or both in other units, has no difference: `n_compared` counts the others, and a message
# names it.
.opal_compare_estimates <- function(fits, reference) {
  estimates <- lapply(unname(fits), .opal_named_estimates)
  ref <- estimates[[reference]]
  only <- units <- list()
  rows <- lapply(seq_along(fits), function(i) {
    own <- estimates[[i]]
    none <- data.frame(max_abs_par_diff = NA_real_, largest_diff = NA_character_,
                       largest_diff_label = NA_character_, n_compared = 0L)
    a <- own$elements
    b <- ref$elements
    key <- intersect(b$key, a$key)
    alone <- rbind(.opal_not_compared(b, key), .opal_not_compared(a, key))
    twice <- alone$label %in% alone$label[duplicated(alone$label)]
    only[[i]] <<- paste0(alone$label, ifelse(twice, sprintf(" (%s)", alone$quantity), ""))
    a <- a[match(key, a$key), , drop = FALSE]
    b <- b[match(key, b$key), , drop = FALSE]
    # Without a unit B0 is spawning output, with one it is biomass; catchability is relative to
    # the mean prediction, or to the stock.
    other <- (a$unit != b$unit) %in% TRUE |
      b$parameter %in% c("B0", "catchability") & is.na(a$unit) != is.na(b$unit)
    unit <- function(e) ifelse(is.na(e$unit), "no unit", e$unit)
    units[[i]] <<- sprintf("%s (%s, %s)", b$label, unit(a), unit(b))[other]
    a <- a[!other, , drop = FALSE]
    b <- b[!other, , drop = FALSE]
    if (!nrow(b)) return(none)
    difference <- abs(.opal_on_reference_scale(a, own$dt, b, ref$dt) - b$value)
    worst <- which.max(difference)
    differs <- difference[worst] > 0
    data.frame(max_abs_par_diff = difference[worst],
               largest_diff = if (differs) b$engine_name[worst] else NA_character_,
               largest_diff_label = if (differs) b$label[worst] else NA_character_,
               n_compared = length(unique(b$engine_name)))
  })
  unnamed <- names(fits)[vapply(estimates, is.null, NA)]
  .opal_inform_estimates(only, units, names(fits), reference, unnamed)
  do.call(rbind, rows)
}

# The rows of `e` whose names (`key`) the other fit does not have. The deviation of a year is
# compared when its steps are.
.opal_not_compared <- function(e, key) {
  found <- e$key %in% key
  by_step <- !is.na(e$also) & e$quantity %in% "recruitment_deviation" &
    e$engine_name %in% e$engine_name[found]
  e[!found & !by_step, , drop = FALSE]
}

.opal_inform_estimates <- function(only, units, labels, reference, unnamed) {
  if (length(unnamed)) {
    .opal_inform("compare_estimates", sprintf(paste(
      "opal_compare(): the estimates of %s have no names, because the fit was not made from a",
      "configuration, so they cannot be compared with those of another engine."),
      .opal_enumerate(unnamed, 10L, quote = TRUE)))
    return(invisible())
  }
  for (i in which(lengths(only) > 0L)) {
    n <- length(only[[i]])
    .opal_inform("compare_estimates", sprintf(paste(
      "opal_compare(): %d %s in only one of '%s' and '%s', and %s not compared: %s."), n,
      if (n == 1L) "estimate is" else "estimates are", labels[[i]], labels[[reference]],
      if (n == 1L) "is" else "are", .opal_enumerate(only[[i]], 5L)))
  }
  for (i in which(lengths(units) > 0L)) {
    .opal_inform("compare_estimates", sprintf(paste(
      "opal_compare(): estimates that have another unit in '%s' than in '%s' are not compared:",
      "%s."), labels[[i]], labels[[reference]], .opal_enumerate(units[[i]], 5L)))
  }
}
