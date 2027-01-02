# The curves of the new engine (#299) ------------------------------------------------
#
# dev/ENGINE-SPEC.md sections 3.3 and 4.2. The engine makes every curve of a model before
# the walk, once per version: mean length and SD at age, the age-length key, weight,
# natural mortality, spawning potential and selectivity at age. A curve is made for a row of
# `biology` or `selectivity`; at the end the curves at age are put side by side, one column
# per partition.
#
# First the process functions, one per form. The form registry (R/opal-forms.R) names
# them in the field `engine`, with their arguments: `f(x, par, options)`. The rest of this
# file calls what the registry names and has no list of forms, so a new form of growth,
# natural mortality or recruitment is an entry of the registry and a function (#384).
# Ages are in steps and rates per step.
#
# Sources
# * Growth: von Bertalanffy curve as parameterised by Schnute (1981); Richards (1959), as
#   in Schnute (1981) and Stock Synthesis; growth cessation of Maunder et al. (2018). K at
#   age and the plus-group length (SS_biofxn.tpl) and SD at age (CV_Growth_Pattern 0 and 2,
#   SS_ALK.tpl): Stock Synthesis (Methot and Wetzel 2013). The curves are those of opal 0.2.0
#   (R/growth.R, with the full references in the help of get_growth()).
# * Age-length key, a normal distribution of length at age: as in Stock Synthesis and
#   MULTIFAN-CL (Fournier, Hampton and Sibert 1998); get_pla() of opal 0.2.0. Fish beyond the
#   bins counted in the end bins: Stock Synthesis (calc_ALK() in SS_ALK.tpl).
# * Recruitment: Beverton and Holt (1957), with the steepness of Mace and Doonan (1988);
#   the code follows opal 0.2.0 (get_initial_numbers(), get_recruitment()), which Darcy
#   Webber ported from their package sbt.
# * Selectivity: R/selectivity.R, with its sources (SS_selex.tpl; Maunder 2025).

# Process functions ------------------------------------------------------------------

# Growth: `x` is the ages, one per age class. `par` has the values of the version by name,
# as 0.2.0 names them; `options$index$log_k_mult` is the index of each K multiplier.
.opal_growth_von_bertalanffy <- function(x, par, options) {
  L1 <- exp(par$log_L1)
  L2 <- exp(par$log_L2)
  multiplier_ages <- if (length(par$log_k_mult)) {
    .opal_k_multiplier_ages(options$index$log_k_mult, x[1])
  }
  list(length = .growth_vb(length(x), par$A1, par$A2, L1, L2, par$log_k, min_age = x[1],
                           log_k_mult = par$log_k_mult, k_mult_ages = multiplier_ages,
                           plus_group_adjust = options$plus_group == "ss3_approximation"),
       reference_age = list(par$A1, par$A2), reference_length = list(L1, L2))
}

.opal_growth_richards <- function(x, par, options) {
  L1 <- exp(par$log_L1)
  L2 <- exp(par$log_L2)
  list(length = .growth_richards(length(x), par$A1, par$A2, L1, L2, par$log_k,
                                 b = par$richards_b, min_age = x[1]),
       reference_age = list(par$A1, par$A2), reference_length = list(L1, L2))
}

# This curve has no lengths among its parameters: those at the reference ages, which the
# SD at age needs, are read from it.
.opal_growth_cessation <- function(x, par, options) {
  length <- .growth_cessation(length(x), exp(par$log_L0), par$log_rmax, par$log_k_gc,
                              par$t50_gc, min_age = x[1],
                              age_offset = par$growth_age_offset %||% 0)
  list(length = length, reference_age = list(par$A1, par$A2),
       reference_length = list(length[match(par$A1, x)], length[match(par$A2, x)]))
}

# Growth variability: the SD of length at age, `x` being the mean length at age. The CV,
# or the SD, is linear in the mean length between the reference ages and constant outside
# them, except for the CV when `options$cv_outside` is "line".
.opal_growth_sd_cv <- function(x, par, options) {
  L <- options$reference_length
  class <- if (options$cv_outside == "held") .opal_reference_classes(options)
  get_sd_at_age(x, L[[1]], L[[2]], par$log_CV1, par$log_CV2, A1 = class[[1]], A2 = class[[2]])
}

# The reference ages as get_sd_at_age() takes them: it counts age classes from 1.
.opal_reference_classes <- function(options) {
  lapply(options$reference_age, function(age) age - options$age[1] + 1)
}

.opal_growth_sd_sd <- function(x, par, options) {
  L <- options$reference_length
  class <- .opal_reference_classes(options)
  get_sd_at_age(x, L[[1]], L[[2]], sd_model = "sd", log_SD1 = par$log_SD1,
                log_SD2 = par$log_SD2, A1 = class[[1]], A2 = class[[2]])
}

# A vector: its values are those at `x`, one per age class or length bin. A single value holds
# at every `x`.
.opal_vector_at <- function(x, par, options) {
  v <- par[[1]]
  if (length(v) == 1L) v[rep(1L, length(x))] else v
}

.opal_length_weight <- function(x, par, options) {
  get_weight_at_length(x, par$lw_a, par$lw_b)
}

# Beverton-Holt recruitment from the unfished spawning output B0 and the steepness h, the
# part of R0 that recruits at 0.2 B0:
#   R = alpha SB / (beta + SB),  alpha = 4 h R0 / (5 h - 1),  beta = B0 (1 - h) / (5 h - 1).
# `equilibrium` is the recruitment that maintains itself when a recruit gives the spawning
# output phi over its life: SB = phi R in the equation above.
.opal_beverton_holt <- function(x = NULL, par, options) {
  B0 <- exp(par$log_B0)
  h <- exp(par$log_h)
  R0 <- B0 / options$spawning_per_recruit
  alpha <- (4 * h * R0) / (5 * h - 1)
  beta <- (B0 * (1 - h)) / (5 * h - 1)
  list(B0 = B0, R0 = R0, alpha = alpha, beta = beta,
       recruits = function(SB) (alpha * SB) / (beta + SB),
       equilibrium = function(phi) alpha - beta / phi)
}

# Curves of a model ------------------------------------------------------------------

# The values of a version, by the name of the vector that holds them: `par`; `options`, the
# option rows of its form, by the name of the option; and `index`, the index of each value.
.opal_engine_version_values <- function(version, parameters, inputs) {
  rows <- inputs$version_values
  rows <- rows[rows$version == version, , drop = FALSE]
  rows <- rows[order(rows$index), , drop = FALSE]
  by <- split(rows, factor(rows$parameter, unique(rows$parameter)))
  value <- lapply(by, function(r) {
    held <- parameters[[r$parameter[1]]]
    if (is.null(held)) held <- inputs$constants[[r$parameter[1]]]
    held[r$position]
  })
  v <- inputs$versions[version, ]
  option <- names(value) %in% names(.opal_form(v$quantity, v$form)$options)
  list(par = value[!option], options = value[option], index = lapply(by, `[[`, "index"))
}

# An error when the function of a form does not return what R/opal-forms.R lists: R would
# recycle a curve of another length. `n` values are wanted, or a list with the `names`, which
# are those the engine uses. Names, types and lengths only: the values may be on the tape.
.opal_check_form_value <- function(value, v, n = NULL) {
  vector_of <- function(x, n) {
    !is.list(x) && !is.function(x) && is.null(dim(x)) && length(x) == n
  }
  two_values <- function(x) {
    is.list(x) && length(x) == 2L && vector_of(x[[1L]], 1L) && vector_of(x[[2L]], 1L)
  }
  names <- switch(v$quantity,
    growth = c("length", "reference_age", "reference_length"),
    stock_recruit = c("R0", "recruits", "equilibrium"))
  missing <- setdiff(names, if (is.list(value)) names(value))
  what <- function(x) {
    if (is.list(x)) "a list" else if (is.function(x)) "a function" else if (is.null(dim(x)))
      length(x) else paste("a matrix of", paste(dim(x), collapse = " by "))
  }
  wrong <- if (length(missing)) {
    paste0("a list with ", .opal_enumerate(names, 6L), "; missing: ",
           .opal_enumerate(missing, 6L))
  } else if (v$quantity == "growth") {
    if (!vector_of(value$length, n)) {
      sprintf("a mean length for each of the %d ages, not %s", n, what(value$length))
    } else if (!two_values(value$reference_age) || !two_values(value$reference_length)) {
      "two reference ages and two reference lengths, each a list of two single values"
    }
  } else if (v$quantity == "stock_recruit") {
    if (!vector_of(value$R0, 1L)) {
      "one value of R0"
    } else if (!is.function(value$recruits) || !is.function(value$equilibrium)) {
      "`recruits` and `equilibrium` as functions"
    }
  } else if (!vector_of(value, n)) {
    sprintf("a vector with one value for each of its %d points, not %s", n, what(value))
  }
  if (length(wrong)) {
    stop(sprintf("The function of the form \"%s\" of %s (version '%s') has to return %s.",
                 v$form, v$quantity, v$name, wrong), call. = FALSE)
  }
  value
}

# The curve of a version at `x`, by the function of its form.
.opal_engine_curve <- function(version, x, parameters, inputs, options = list()) {
  v <- inputs$versions[version, ]
  values <- .opal_engine_version_values(version, parameters, inputs)
  f <- .opal_form_function(v$quantity, v$form, "engine")
  .opal_check_form_value(
    f(x, values$par, c(options, values$options, list(index = values$index))), v, length(x))
}

# A curve at length as the mean over the lengths of each age class (its column of `key`).
.opal_engine_at_age <- function(key, at_length) as.vector(t(key) %*% at_length)

# A store of curves: `once(key, value)` calculates `value` at the first call with `key` only
# (R evaluates an argument when it is used), and returns it at each.
.opal_once <- function() {
  kept <- list()
  function(key, value) {
    if (is.null(kept[[key]])) kept[[key]] <<- value
    kept[[key]]
  }
}

# The growth curve of a biology row, once per version: mean length at age and the reference
# ages and lengths.
.opal_engine_growth_curve <- function(row, parameters, inputs, once) {
  o <- inputs$options
  once(paste("growth", row$growth), .opal_engine_curve(
    row$growth, o$first_growth_age + seq_len(o$n_age) - 1, parameters, inputs,
    list(plus_group = o$growth_plus_group)))
}

# Mean length and SD at age of a biology row.
.opal_engine_growth_at_age <- function(row, parameters, inputs, once = .opal_once()) {
  o <- inputs$options
  age <- o$first_growth_age + seq_len(o$n_age) - 1
  g <- .opal_engine_growth_curve(row, parameters, inputs, once)
  sd <- .opal_engine_curve(row$growth_variability, g$length, parameters, inputs, list(
    age = age, reference_age = g$reference_age, reference_length = g$reference_length,
    cv_outside = o$growth_cv_outside))
  list(length = g$length, sd = sd)
}

# The share of each age class at each length, [length bin, age class], with fish shorter than
# the bins in the first and longer ones in the last. With P the normal distribution of length
# at age and l[i] the lower edge of bin i, the share of bin i is P(l[i + 1]) - P(l[i]), where
# P is 0 at the lower edge of the first bin and 1 at the upper edge of the last. So the shares of
# an age sum to 1 without a division, however few of its fish are on the bins.
.opal_accumulated_key <- function(lower, mean, sd) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  key <- array(0, dim = c(length(lower), length(mean)))
  # One bin has every fish.
  if (length(lower) == 1L) return(key + 1)
  # Without its sign, as get_pla(), whose division cancels that of a negative SD, and at least
  # 1e-30, max(sd, 1e-30) without a branch: an SD of 0 has no slope. The SD of a model is exact.
  sd <- abs(sd)
  sd <- (sd + 1e-30 + abs(sd - 1e-30)) / 2
  for (a in seq_along(mean)) {
    shorter <- c(0, pnorm((lower[-1L] - mean[a]) / sd[a]), 1)
    key[, a] <- shorter[-1L] - shorter[-length(shorter)]
  }
  key
}

# The age-length key [length bin, age class] by the rule `tails`, a value of the setting
# `length_grid_tails` (#304), for the engine and for what setup calculates with a key.
.opal_length_key <- function(lower, upper, mean, sd, tails) {
  switch(tails,
         renormalise = get_pla(lower, upper, mean, sd),
         accumulate = .opal_accumulated_key(lower, mean, sd),
         stop("internal: unknown length_grid_tails \"", tails, "\".", call. = FALSE))
}

# The age-length key of a biology row.
.opal_engine_key <- function(growth, inputs) {
  .opal_length_key(inputs$length_bins$lower, inputs$length_bins$upper, growth$length, growth$sd,
                   inputs$options$length_grid_tails)
}

# Mean length at age and the share of each age class within the length bins, which get_pla()
# divides by, at the starting values. Without its sign: that of a negative SD cancels in the key.
.opal_engine_share_on_bins <- function(row, inputs) {
  g <- .opal_engine_growth_at_age(row, inputs$parameters, inputs)
  below <- function(edge) stats::pnorm((edge - g$length) / g$sd)
  list(length = g$length,
       share = abs(below(max(inputs$length_bins$upper)) - below(min(inputs$length_bins$lower))))
}

# The mean of a curve at length over the lengths of each age class, once per version and key.
.opal_engine_mean_at_age <- function(version, at_length, row, growth, once) {
  once(paste("at age", version, row$growth, row$growth_variability),
       .opal_engine_at_age(growth$key, at_length))
}

# Whether the curve of a version of a biology row is at length.
.opal_engine_is_at_length <- function(version, inputs) {
  v <- inputs$versions[version, ]
  v$quantity == "length_weight" || identical(v$basis, "length")
}

# The curve of a version of a biology row, at the midpoints of the length bins or at the ages.
# The function of a form may read the mean length at age, so it is made once per version and
# growth curve; the length-weight relationship reads the bins alone.
.opal_engine_quantity_curve <- function(version, row, growth, parameters, inputs, once) {
  o <- inputs$options
  x <- if (.opal_engine_is_at_length(version, inputs)) inputs$length_bins$mid else
    o$first_age + seq_len(o$n_age) - 1
  of_bins <- inputs$versions$quantity[version] == "length_weight"
  once(paste("curve", version, if (!of_bins) row$growth), .opal_engine_curve(
    version, x, parameters, inputs, list(length = growth$length)))
}

# One quantity at age of a biology row, or NULL when the model has no version of it.
.opal_engine_quantity_at_age <- function(quantity, row, growth, parameters, inputs, once) {
  version <- row[[quantity]]
  if (is.na(version)) return(NULL)
  y <- .opal_engine_quantity_curve(version, row, growth, parameters, inputs, once)
  if (.opal_engine_is_at_length(version, inputs)) {
    .opal_engine_mean_at_age(version, y, row, growth, once)
  } else {
    y
  }
}

# The curves at age of a biology row, as vectors. `growth` is NULL without length bins: then
# nothing in the model is at length. `with_maturity` adds maturity, which only a check reads.
.opal_engine_biology_at_age <- function(row, growth, parameters, inputs, once,
                                        with_maturity = FALSE) {
  o <- inputs$options
  at_age <- function(quantity) {
    .opal_engine_quantity_at_age(quantity, row, growth, parameters, inputs, once)
  }
  weight <- at_age("weight")
  if (is.null(weight) && !is.na(row$length_weight)) {
    weight <- at_age("length_weight")
  }
  spawning_potential <- at_age("spawning_potential")
  if (is.null(spawning_potential)) {
    mature <- at_age("maturity")
    sex_ratio <- at_age("sex_ratio")
    if (!is.null(sex_ratio)) mature <- sex_ratio * mature
    spawning_potential <- mature * at_age("fecundity")
  }
  # Fish do not spawn in the step in which they recruit (R23).
  if (o$spawning_classes == "from_second") {
    spawning_potential <- spawning_potential * as.numeric(seq_len(o$n_age) > 1)
  }
  c(list(length = growth$length, sd = growth$sd, weight = weight,
         natural_mortality = at_age("natural_mortality"),
         spawning_potential = spawning_potential),
    if (with_maturity) list(maturity = at_age("maturity")))
}

# The curve of a selectivity version: at the ages, or at the midpoints of the length bins.
# `par` is the vector of the form's slots.
.opal_engine_selectivity_curve <- function(version, parameters, inputs) {
  v <- inputs$versions[version, ]
  o <- inputs$options
  values <- .opal_engine_version_values(version, parameters, inputs)
  f <- .opal_form_function(v$quantity, v$form, "engine")
  # Empty for a form without parameters.
  par <- if (length(values$par)) values$par[[1]] else numeric()
  x <- if (v$quantity == "selectivity_age") o$first_age + seq_len(o$n_age) - 1 else
    inputs$length_bins$mid
  y <- if (length(values$options)) f(x, par, values$options) else f(x, par)
  .opal_check_form_value(y, v, length(x))
}

# Selectivity times weight at age, for catch and indices in weight (R58). `selectivity` and
# `weight` are the curves at age, and `at_length` the curve at length of a fleet that takes
# the selected fish of each age, else NULL.
.opal_engine_selected_weight <- function(selectivity, at_length, weight, row, growth, parameters,
                                         inputs, once) {
  # Weight at length: the weight itself when it is given there, else the relationship.
  given <- identical(inputs$versions$basis[row$weight], "length")
  version <- if (given) row$weight else row$length_weight
  if (is.null(at_length) || is.na(version)) return(selectivity * weight)
  of_length <- .opal_engine_quantity_curve(version, row, growth, parameters, inputs, once)
  selected <- .opal_engine_at_age(growth$key, at_length * of_length)
  if (given || is.na(row$weight)) return(selected)
  # With a weight at age as well, a fleet that takes all lengths alike has fish of that weight.
  # `share` is 1, except for an age class with almost no fish on the length bins, where the key
  # of get_pla() falls to 0. It is in `selected` and in `mean_weight`, and has to stay in the
  # result, as it does in selectivity at age. Where all three are 0, the small number, in the unit
  # of the weight, keeps the result and its gradient at 0.
  share <- .opal_engine_at_age(growth$key, rep(1, nrow(growth$key)))
  mean_weight <- .opal_engine_mean_at_age(version, of_length, row, growth, once)
  share * selected * weight / (mean_weight + 1e-30 * mean(of_length))
}

# The numbers of `biology` and `selectivity` that the walk or the initial state uses together;
# `in_weight` where a catch or an index in weight does.
.opal_engine_selectivity_uses <- function(inputs) {
  e <- inputs$events
  snapshot <- e[e$kind == "snapshot", , drop = FALSE]
  index <- e[e$kind == "index", , drop = FALSE]
  initial <- inputs$initial_removals$selectivity
  unique(data.frame(
    biology = c(e$biology[match(inputs$removals$event, e$event)], snapshot$biology,
                index$biology, rep(.opal_engine_first_biology(e), length(initial))),
    selectivity = c(inputs$removals$selectivity, inputs$accumulators$selectivity[snapshot$ref],
                    inputs$index_records$selectivity[index$ref], initial),
    in_weight = c(inputs$removals$in_weight, rep(FALSE, nrow(snapshot)),
                  inputs$index_records$in_weight[index$ref], rep(FALSE, length(initial)))))
}

# The biology of step 1, which the record of the initial state names.
.opal_engine_first_biology <- function(events) events$biology[events$kind == "spawning"][1]

# Curves at age side by side, [age, partition]: `at_age(p)` is the vector of partition p. NULL
# when no partition has one.
.opal_side_by_side <- function(n_partition, at_age) {
  "[<-" <- ADoverload("[<-")
  curves <- lapply(seq_len(n_partition), at_age)
  none <- vapply(curves, is.null, NA)
  if (all(none)) return(NULL)
  if (any(none)) {
    stop("internal: partition ", which(none)[1L], " has no version of a quantity that others ",
         "have.", call. = FALSE)
  }
  out <- matrix(0, length(curves[[1L]]), n_partition)
  for (p in seq_len(n_partition)) out[, p] <- curves[[p]]
  out
}

# The biology under one number, from the curves `by_row` of the rows of `biology`: `row_of` is
# the row of each partition, `growth_of` the first row with its growth. The curves at age are
# [age, partition]. `key` is a list with one element for each growth among the partitions: the
# `partitions` that have it and the age-length key, `value`. Partitions share a key when the
# tables give them the same versions of growth; keys are never compared.
.opal_engine_biology_by_partition <- function(by_row, row_of, growth_of, growth) {
  at_age <- lapply(stats::setNames(nm = names(by_row[[1L]])), function(name) {
    .opal_side_by_side(length(row_of), function(p) by_row[[row_of[p]]][[name]])
  })
  key <- lapply(unique(growth_of[row_of]), function(g) {
    list(partitions = which(growth_of[row_of] == g), value = growth[[g]]$key)
  })
  c(at_age, list(key = if (!is.null(at_age$length)) key))
}

# Selectivity at age, and times weight, of the partitions that have row `s` of `selectivity` and
# row `b` of `biology`, with the `growth` of that row.
.opal_engine_selectivity_of_rows <- function(s, b, in_weight, growth, weight, parameters, inputs,
                                             once) {
  selectivity <- inputs$selectivity[s, ]
  row <- inputs$biology[b, ]
  by_length <- !is.na(selectivity$at_length)
  version <- if (by_length) selectivity$at_length else selectivity$at_age
  # Neither: the fleet takes every fish alike.
  if (is.na(version)) {
    return(list(at_age = rep(1, inputs$options$n_age), in_weight = if (in_weight) weight))
  }
  curve <- once(paste("selectivity", version),
                .opal_engine_selectivity_curve(version, parameters, inputs))
  at_age <- if (by_length) .opal_engine_mean_at_age(version, curve, row, growth, once) else curve
  if (!in_weight) return(list(at_age = at_age))
  keeps <- by_length && inputs$options$length_within_age == "selected"
  # The versions that the product depends on: maturity, for example, can change without it.
  id <- unlist(row[c("growth", "growth_variability", "weight", "length_weight")])
  list(at_age = at_age, in_weight = once(
    paste(c("selected weight", version, id), collapse = " "),
    .opal_engine_selected_weight(at_age, if (keeps) curve, weight, row, growth, parameters,
                                 inputs, once)))
}

# The curves at length under one number of `selectivity`, for a fleet that takes the selected
# fish of each age (R58), else NULL. As the keys: one element for each row of the table, with
# its `partitions` and the curve, `value`. Partitions that share a curve are one row.
.opal_engine_curves_at_length <- function(number, parameters, inputs, once) {
  rows <- which(inputs$selectivity$selectivity == number)
  version <- inputs$selectivity$at_length[rows]
  if (all(is.na(version)) || inputs$options$length_within_age != "selected") return(NULL)
  lapply(seq_along(rows), function(k) {
    list(partitions = inputs$partition_sets[[inputs$selectivity$partition_set[rows[k]]]],
         # Beside a curve at length, a partition without one is taken alike at every length.
         value = if (is.na(version[k])) rep(1, nrow(inputs$length_bins)) else
           once(paste("selectivity", version[k]),
                .opal_engine_selectivity_curve(version[k], parameters, inputs)))
  })
}

# Every curve of the model. By number of `biology`, `biology`: length, SD, weight, natural
# mortality and spawning potential [age, partition], and the keys. By number of `biology`
# and of `selectivity`, both [age, partition]: `selectivity`, and `selected_weight`,
# selectivity times weight, where a catch or an index in weight uses it. By number of
# `selectivity`, `selectivity_at_length` (R58). Rows with the same growth share one key, and a
# curve that several rows use is made once (R15). `with_maturity` adds maturity to `biology`. `uses`:
# the numbers that go together, for a table of curves that the walk has no use for.
.opal_engine_curves <- function(parameters, inputs, with_maturity = FALSE,
                                uses = .opal_engine_selectivity_uses(inputs)) {
  once <- .opal_once()
  n_partition <- nrow(inputs$partitions)
  rows <- inputs$biology
  same_growth <- paste(rows$growth, rows$growth_variability)
  growth_of <- match(same_growth, same_growth)
  growth <- vector("list", nrow(rows))
  if (!is.null(inputs$length_bins)) for (b in unique(growth_of)) {
    g <- .opal_engine_growth_at_age(rows[b, ], parameters, inputs, once)
    g$key <- .opal_engine_key(g, inputs)
    growth[[b]] <- g
  }
  by_row <- lapply(seq_len(nrow(rows)), function(b) {
    .opal_engine_biology_at_age(rows[b, ], growth[[growth_of[b]]], parameters, inputs, once,
                                with_maturity)
  })
  row_of <- function(table, number) {
    .opal_engine_row_of_partition(inputs[[table]], table, number, inputs$partition_sets,
                                  n_partition)
  }
  biology <- vector("list", max(rows$biology))
  for (number in unique(rows$biology)) {
    biology[[number]] <- .opal_engine_biology_by_partition(by_row, row_of("biology", number),
                                                           growth_of, growth)
  }

  at_length <- vector("list", max(0L, uses$selectivity))
  for (number in unique(uses$selectivity)) {
    at_length[number] <- list(.opal_engine_curves_at_length(number, parameters, inputs, once))
  }
  selectivity <- selected_weight <- rep(list(vector("list", length(at_length))), length(biology))
  for (k in seq_len(nrow(uses))) {
    b <- row_of("biology", uses$biology[k])
    s <- row_of("selectivity", uses$selectivity[k])
    of <- lapply(seq_len(n_partition), function(p) {
      # A partition that the fleet does not fish.
      if (is.na(s[p])) return(list(at_age = numeric(inputs$options$n_age),
                                   in_weight = numeric(inputs$options$n_age)))
      .opal_engine_selectivity_of_rows(s[p], b[p], uses$in_weight[k], growth[[growth_of[b[p]]]],
                                       by_row[[b[p]]]$weight, parameters, inputs, once)
    })
    selectivity[[uses$biology[k]]][[uses$selectivity[k]]] <-
      .opal_side_by_side(n_partition, function(p) of[[p]]$at_age)
    if (uses$in_weight[k]) {
      selected_weight[[uses$biology[k]]][[uses$selectivity[k]]] <-
        .opal_side_by_side(n_partition, function(p) of[[p]]$in_weight)
    }
  }
  list(biology = biology, selectivity = selectivity, selected_weight = selected_weight,
       selectivity_at_length = at_length)
}

# Natural mortality at age of each biology row at the starting values, for opal_setup()'s
# check: a list. Of growth it makes what M can read: the key only for M at length.
.opal_engine_mortality_at_start <- function(inputs) {
  once <- .opal_once()
  p <- inputs$parameters
  lapply(seq_len(nrow(inputs$biology)), function(b) {
    row <- inputs$biology[b, ]
    growth <- NULL
    if (identical(inputs$versions$basis[row$natural_mortality], "length")) {
      growth <- .opal_engine_growth_at_age(row, p, inputs, once)
      growth$key <- .opal_engine_key(growth, inputs)
    } else if (!is.null(inputs$length_bins)) {
      growth <- .opal_engine_growth_curve(row, p, inputs, once)
    }
    .opal_engine_quantity_at_age("natural_mortality", row, growth, p, inputs, once)
  })
}
