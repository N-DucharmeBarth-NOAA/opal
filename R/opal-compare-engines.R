# Comparing fits of both engines (#301) -------------------------------------------------
#
# What opal_compare() needs when a fit of the new engine is among the fits: which terms of the
# objective can be compared, the rules and forms in which the models differ, and estimates
# matched by name. Fits of 0.2.0's engine alone are compared by position (R/opal-compare.R).

# Terms of the objective ------------------------------------------------------------------

# Whether two fits with other data that belong to no term (.opal_other_data(): catches, fixed
# sigma_r and bias adjustments) can be compared by their objective. If FALSE, `delta` is NA for
# them as for another term; if TRUE it is given and the difference is named.
.opal_other_data_comparable <- TRUE

# What opal_compare() says of the objectives of `fits` beside that of the `reference`, a row for
# each: `values`, the terms, NA for one that the fit does not have; `not_comparable`, what keeps
# the objectives from being compared; and `other_data`, what else differs. The last two have
# the names separated by ", ", or NA.
.opal_compare_objectives <- function(fits, reference) {
  fits <- unname(fits)
  # First, because it stops at a stored fit that this version of the engine reads otherwise.
  values <- lapply(fits, .opal_term_values)
  terms <- lapply(fits, .opal_term_data)
  other <- lapply(fits, .opal_other_data)
  random <- lapply(fits, .opal_random_parameters)
  # The penalty on catch that is not there is only a guard: two rules for it are no difference
  # between two fits in which it is nothing.
  penalty <- vapply(values, `[[`, 1, "penalty") > formals(opal_check)$penalty_tolerance
  differ <- lapply(seq_along(fits), function(i) {
    out <- .opal_tables_that_differ(terms[[i]], terms[[reference]])
    if (!penalty[i] && !penalty[reference]) out <- setdiff(out, "penalty")
    # The objective of a fit with random effects is an integral over them.
    c(out, if (!setequal(random[[i]], random[[reference]])) "random_effects")
  })
  others <- lapply(other, .opal_tables_that_differ, other[[reference]])
  if (!.opal_other_data_comparable) {
    differ <- Map(c, differ, others)
    others <- lapply(others, function(x) character())
  }
  text <- function(x) {
    vapply(x, function(y) if (length(y)) paste(y, collapse = ", ") else NA_character_, "")
  }
  values <- Map(function(value, data) {
    value[!vapply(data, nrow, 1L)] <- NA
    as.data.frame(as.list(value))
  }, values, terms)
  list(values = do.call(rbind, values), not_comparable = text(differ), other_data = text(others))
}

# The random effects of a fit by the names of the configuration's `parameters`.
.opal_random_parameters <- function(fit) {
  .opal_parameter_spec$parameter[match(.opal_present_name(fit$random), .opal_parameter_spec$engine)]
}

.opal_inform_objectives <- function(compared, labels, reference) {
  # "'b' (index and prior)" for each fit with a text.
  named <- function(x) {
    k <- which(!is.na(x))
    what <- vapply(strsplit(gsub("_", " ", x[k]), ", "), .opal_enumerate, "", max = 10L)
    .opal_enumerate(sprintf("'%s' (%s)", labels[k], what), 10L)
  }
  if (!all(is.na(compared$not_comparable))) {
    .opal_inform("compare_objective", sprintf(paste(
      "opal_compare(): the objective of %s cannot be compared with that of '%s', so `delta` is NA:",
      "what is in parentheses is not the same in both (of a term: its data, weights, priors or",
      "rules). opal_compare(..., what = \"objective\") shows each term."),
      named(compared$not_comparable), labels[[reference]]))
  }
  # Where there is no `delta`, the table names them.
  other <- ifelse(is.na(compared$not_comparable), compared$other_data, NA)
  if (!all(is.na(other))) {
    .opal_inform("compare_other_data", sprintf(paste(
      "opal_compare(): %s %s other values than '%s' of what is in parentheses. They are no term",
      "of the objective but change it, so `delta` is not only a difference in fit."),
      named(other), if (sum(!is.na(other)) == 1L) "has" else "have", labels[[reference]]))
  }
}

# Rules and forms -------------------------------------------------------------------------

# How 0.2.0's engine does what the new engine has a choice of (its `options`): the rules of the
# "legacy" preset and the only catch method and initial state it has.
.opal_rules_v6 <- c(spawning_classes = "all", penalty_reads = "sum_of_rates",
                    length_within_age = "average", catchability_unit = "centred",
                    catch_method = "harvest_rate", initial_state = "equilibrium")

# The rules and forms of a fit by name, as text: the engine, its rules, and the form of each
# curve. NA where the fit does not say.
.opal_fit_rules <- function(fit) {
  c(engine = .opal_engine_of(fit),
    if (.opal_is_v7(fit)) .opal_rules_of_v7(fit) else .opal_rules_of_v6(fit))
}

.opal_rules_of_v7 <- function(fit) {
  inputs <- fit[["engine_inputs"]]
  rules <- c(names(.opal_rules_v6), "growth_plus_group")
  v <- inputs$versions
  form <- v[v$quantity %in% c("growth", "growth_variability", "selectivity_length",
                              "selectivity_age") & v$form != "none", ]
  c(unlist(inputs$options[rules]), stats::setNames(form$form, .opal_form_label(form)))
}

# "growth" for the only version of a quantity, else "growth of 'female'"; that of a fleet or
# survey is always named.
.opal_form_label <- function(versions) {
  one <- !(versions$quantity %in% versions$quantity[duplicated(versions$quantity)]) &
    !grepl("^selectivity", versions$quantity)
  ifelse(one, versions$quantity, sprintf("%s of '%s'", versions$quantity, versions$name))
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
  c(.opal_rules_v6,
    growth_plus_group = if (isTRUE(d$growth_plus_group_adjust)) "ss3_approximation" else "none",
    growth = names(growth), growth_variability = d$growth_sd_model %||% "cv", forms)
}

# The rules in which the fits differ: a data frame with a row for each, `rule`, and a column for
# each fit; NA for a fit that has no such curve or does not say.
.opal_compare_rules <- function(fits) {
  rules <- lapply(fits, .opal_fit_rules)
  names <- unique(unlist(lapply(rules, names)))
  values <- lapply(rules, function(x) unname(x[names]))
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
    cat("  ", gsub("_", " ", rules$rule[i]), ": ",
        paste0(names(by_value), " (", vapply(by_value, .opal_enumerate, ""), ")", collapse = "; "),
        "\n", sep = "")
  }
}

# Estimates -------------------------------------------------------------------------------

# The estimated fixed effects of a fit by label: a row for each label, so several for an
# estimate that several rows of the configuration share. NULL where the fit has no names.
.opal_named_estimates <- function(fit) {
  named <- .opal_named_rows(fit)
  e <- named$elements
  if (is.null(e)) return(NULL)
  e <- e[!is.na(e$position) & e$label != e$engine_name, , drop = FALSE]
  # One value of 0.2.0's engine for several indices.
  also <- strsplit(ifelse(is.na(e$also), "", e$also), "; ", fixed = TRUE)
  row <- rep(seq_len(nrow(e)), 1L + lengths(also))
  label <- unlist(Map(c, e$label, also), use.names = FALSE)
  e <- e[row, , drop = FALSE]
  e$label <- as.character(label)
  list(elements = e[!duplicated(e$label), , drop = FALSE], dt = named$dt)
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
# over the estimates that both have, found by their labels. What only one of them estimates
# has no difference: `n_compared` counts the others, and a message names it.
.opal_compare_estimates <- function(fits, reference) {
  estimates <- lapply(unname(fits), .opal_named_estimates)
  ref <- estimates[[reference]]
  only <- list()
  rows <- lapply(seq_along(fits), function(i) {
    own <- estimates[[i]]
    none <- data.frame(max_abs_par_diff = NA_real_, largest_diff = NA_character_,
                       largest_diff_label = NA_character_, n_compared = 0L)
    a <- own$elements
    b <- ref$elements
    label <- intersect(b$label, a$label)
    only[[i]] <<- setdiff(union(a$label, b$label), label)
    if (!length(label)) return(none)
    a <- a[match(label, a$label), , drop = FALSE]
    b <- b[match(label, b$label), , drop = FALSE]
    difference <- abs(.opal_on_reference_scale(a, own$dt, b, ref$dt) - b$value)
    worst <- which.max(difference)
    differs <- difference[worst] > 0
    data.frame(max_abs_par_diff = difference[worst],
               largest_diff = if (differs) b$engine_name[worst] else NA_character_,
               largest_diff_label = if (differs) b$label[worst] else NA_character_,
               n_compared = length(unique(b$engine_name)))
  })
  unnamed <- names(fits)[vapply(estimates, is.null, NA)]
  .opal_inform_estimates(only, names(fits), reference, unnamed)
  do.call(rbind, rows)
}

.opal_inform_estimates <- function(only, labels, reference, unnamed) {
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
}
