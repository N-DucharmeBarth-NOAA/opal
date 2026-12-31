# The form registry (#243, #297) -----------------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.9, 5.12, 5.12a and 7.2. The one place for the
# facts of each functional form: its parameters and slots, their starts, bounds
# and default estimation, its option rows, the functions that belong to it and
# the stage from which the engine runs it ("1a": the 0.2.0 engine runs it now).
# The verbs, opal_config()'s defaults, biology(), opal_setup(), the fit outputs
# and the adapter read it through the accessors below, when they are called.
# To add a selectivity form, add its entry here and its functions. A form of
# another quantity whose rows form() must write also needs code in
# .opal_form_defaults() (R/opal-verbs-form.R).

# One entry. Functions are given by name (or, in a test, as a function), so
# reading the registry loads nothing and needs no RTMB.
#
# * `parameters`: every parameter that is not an option; "selectivity" for a
#   selectivity form with slots. `own`: those only this form uses (added to
#   `parameters`), which form() removes when the form changes. `optional`: those a
#   version may leave out; setup reports an `own` one of these on another form.
# * `slots`: named slots (.opal_form_slot_table()). Without them, `count` says
#   how many elements a version has: a number, "age" (one per age class),
#   "length" (one per model length bin), or the name of the option whose rows
#   set it (one value per spline knot). NA: one value each, or set by the basis
#   of a "vector" form.
# * `options`: option parameters (fixed inputs of the form, never estimated;
#   reservation R6) with their default rows; numeric(): no default.
# * `init`, `estimate`: without slots, the start of each element and the names
#   of the parameters estimated by default.
# * `transform`: of parameters and options that .opal_parameter_spec does not
#   hold, by name ("none" when not named).
# * `start(g)`: starts on the engine scale from the compositions, one per slot.
#   `g` is list(x, mu, sd, step, left, peak, right, slots): the grid, its mean, SD
#   and step; the composition's mode and the lengths (ages) at half the mode below
#   and above it; the slot table. Starts of estimated slots are kept inside their
#   bounds.
# * `check(version, value, grid, issue)`: setup's checks of this form only. `value`
#   holds the natural values by slot name (`grid$quantity` names the quantity);
#   `issue(id, text)` reports a problem, with `id` a message of CONFIG-SPEC 9.4
#   without "opal_".
#   `derived(value, grid, quantity)`: the derived quantity summary() shows.
#   `engine`: the function of the form, for the stage 1b engine (R/engine-curves.R).
#   Selectivity: f(x, par), or f(x, par, options) for a form with options. `x` is the
#   midpoints of the length bins, or the ages in steps; `par` the vector of the slots,
#   one element per slot and nothing else, on the estimation scale of the slot's kind
#   (.opal_sel_to_engine()): a "loc" is (value - mean(x)) / sd(x), a "width" log(value /
#   sd(x)), so the function takes mean(x) and sd(x) itself, as sel_logistic() does. Without
#   slots `par` has the version's values, on the parameter's estimation scale;
#   `options` a named list of numeric vectors in `index` order.
#   Every other quantity: f(x, par, options). `par` is a list of the version's values on
#   the estimation scale, each a vector in `index` order, named as in the parameter list
#   (0.2.0's names, e.g. log_L1; the parameter's own name if 0.2.0 has none). `options`
#   is a list with the option rows, `index` (as `par`: the index of each value), and
#   what the table gives. All values may be on RTMB's tape: no branch on them.
#     quantity             x                    options                      value
#     growth               ages                 first_age (of the model),    list(length =
#                                               plus_group                   mean length at x,
#                                               ("none",                     reference_age =,
#                                               "ss3_approximation")         reference_length =)
#     growth_variability   mean length at age   age, reference_age,          SD at age
#                                               reference_length, cv_outside
#                                               ("held", "line")
#     natural_mortality,   ages, or the bin     length (mean length at age;  value at x
#     maturity, fecundity, midpoints when the   NULL without length bins)
#     weight, sex_ratio,   version's basis is
#     spawning_potential   "length"
#     length_weight        bin midpoints        none                         weight
#     stock_recruit        NULL                 spawning_per_recruit         list(B0, R0,
#                                               (spawning output of one      alpha, beta,
#                                               recruit, unfished)           recruits = f(SB),
#                                                                            equilibrium =
#                                                                            f(spawning output
#                                                                            of one recruit))
#   `reference_age` and `reference_length` are lists of two.
#   Of stock_recruit the engine uses R0, recruits and equilibrium. B0, alpha and beta are only
#   reported: a form without them may leave them out, and the engine's output then has none.
#   The engine checks names, types and lengths (.opal_check_form_value()). A curve is a vector:
#   a matrix is refused, also with one column. `par` of a selectivity form without parameters
#   is empty (numeric()).
# * `width_checks`: slot -> finding, in message order. "never95": the location
#   plus this width lies above the grid (the form has exactly one "loc" slot);
#   "flat", "rising": the width exceeds the grid's span, so the curve is nearly
#   flat, or still rising. `equal_grid`: the curve needs an equally spaced grid.
# * `code`: the 0.2.0 engine's code, for the adapter only; #309 removes it.
# * `reserved`: valid in the tables, but not offered by form().
# * `stage`, `title`, `id`: the stage that adds the form and its message.
.opal_form_entry <- function(parameters = character(), own = character(),
                             optional = character(), slots = NULL, count = NA,
                             options = list(), init = 0, estimate = character(),
                             transform = character(), start = NULL, check = NULL,
                             derived = NULL, engine = NULL, width_checks = character(),
                             equal_grid = FALSE, code = NULL, reserved = FALSE, stage = "1a",
                             title = NA_character_, id = "stage_versions") {
  parameters <- c(parameters, own)
  as.list(environment())
}

# The named slots of a form (CONFIG-SPEC section 5.12a), one row each; the row
# number is the `index` of the parameter row. `slot`: the name a user writes;
# `kind`: fixes the natural unit, row transform, prior family and conversion
# (.opal_sel_kinds). With p the engine value, mu and s the grid's mean and SD:
#   "loc"      a length or age, mu + s * p;
#   "width"    a width, s * exp(p);
#   "dnwidth"  a double normal's half-width at half height, s * sqrt(log(2) * exp(p));
#   "shape"    exp(p);
#   "prob"     a proportion, 1 / (1 + exp(-p));
#   "unused"   p, a slot the curve does not read.
# `age`: the name summary() shows for age selectivity;
# `init`, `lower`, `upper`: opal 0.2.0's start and bounds on the engine scale
# (-7 and 7 are also the bounds of `selectivity` in .opal_parameter_spec).
.opal_form_slot_table <- function(slot, kind, age = slot, init = 0, estimate = FALSE,
                                  lower = -7, upper = 7) {
  data.frame(slot = slot, kind = kind, age = age, init = init, estimate = estimate,
             lower = lower, upper = upper, stringsAsFactors = FALSE)
}

.opal_forms <- local({
  e <- .opal_form_entry
  # Stage 5: values given, and splines with any number of knots. The options come
  # from two platforms: the gradients at the end knots from Stock Synthesis
  # selectivity pattern 27; the non-decreasing form (fish flag 16) and the ages or
  # lengths at zero or held constant (fish flags 75, 16 and 3) from MULTIFAN-CL.
  later <- function(...) e(..., stage = "5", title = "selectivity",
                           id = "stage_selectivity_form")
  spline <- function() later(
    "selectivity_spline_value", count = "selectivity_spline_knot", reserved = TRUE,
    options = list(selectivity_spline_knot = numeric(),
                   selectivity_spline_gradient_low = numeric(),
                   selectivity_spline_gradient_high = numeric(),
                   selectivity_zero_below = numeric(), selectivity_zero_above = numeric(),
                   selectivity_constant_above = numeric()))
  selectivity <- function(fixed, count) list(target = "fleet", forms = list(
    # The 0.2.0 engine reads six slots and its prior counts the unused ones.
    logistic = e(
      "selectivity", code = 1L, engine = "sel_logistic",
      slots = .opal_form_slot_table(
        slot = c("l50", "l95_minus_l50", paste0("unused_", 3:6)),
        kind = c("loc", "width", rep("unused", 4L)),
        age = c("a50", "a95_minus_a50", paste0("unused_", 3:6)),
        estimate = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)),
      start = ".opal_start_logistic", check = ".opal_check_logistic",
      derived = ".opal_derived_logistic", width_checks = c(l95_minus_l50 = "never95")),
    # Stock Synthesis size selectivity pattern 24 (Methot and Wetzel 2013).
    # `start` and `end` are fixed at -9 (logit, about 0), as SS3's -999
    # converts; their lower bound is -10 so the start lies inside.
    double_normal = e(
      "selectivity", code = 2L, engine = "sel_double_normal", equal_grid = TRUE,
      slots = .opal_form_slot_table(
        slot = c("peak", "plateau_fraction", "ascending_width", "descending_width", "start",
                 "end"),
        kind = c("loc", "prob", "dnwidth", "dnwidth", "prob", "prob"),
        init = c(0, 0, 0, 0, -9, -9), estimate = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
        lower = c(-7, -7, -7, -7, -10, -10)),
      start = ".opal_start_double_normal", check = ".opal_check_double_normal",
      derived = ".opal_derived_double_normal",
      width_checks = c(ascending_width = "flat", descending_width = "flat")),
    # Maunder (2025), see sel_double_richards(). The shapes start at 0, a
    # double logistic, and are fixed.
    double_richards = e(
      "selectivity", code = 3L, engine = "sel_double_richards",
      slots = .opal_form_slot_table(
        slot = c("ascending_l50", "ascending_l95_minus_l50", "ascending_shape",
                 "descending_offset", "descending_l05_minus_l50", "descending_shape"),
        kind = c("loc", "width", "shape", "width", "width", "shape"),
        age = c("ascending_a50", "ascending_a95_minus_a50", "ascending_shape",
                "descending_offset", "descending_a05_minus_a50", "descending_shape"),
        estimate = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE)),
      start = ".opal_start_double_richards", check = ".opal_check_double_richards",
      derived = ".opal_derived_double_richards",
      width_checks = c(ascending_l95_minus_l50 = "never95", descending_l05_minus_l50 = "flat",
                       descending_offset = "rising")),
    fixed = later(fixed, count = count, init = 1),
    cubic_spline = spline(),
    cubic_spline_monotone = spline(),
    none = e()))
  vector <- function(parameter) list(
    target = NA_character_, forms = list(vector = e(parameter, engine = ".opal_vector_at")))
  growth <- c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1", "growth_ref_age_2",
              "growth_age_offset")
  cessation <- c("growth_L0", "growth_rmax", "growth_k_cessation", "growth_t50")
  areas <- function(...) e(..., stage = "11b", title = "areas", id = "stage_area")
  discards <- function(...) e(..., reserved = TRUE, stage = "not scheduled",
                              title = "retention and discards", id = "stage_retention")
  list(
    selectivity_length = selectivity("selectivity_at_length", "length"),
    selectivity_age = selectivity("selectivity_at_age", "age"),
    catchability = list(target = "index", forms = list(
      estimated = e("catchability", count = 1L, init = 1, estimate = "catchability"),
      analytic = e(stage = "8", title = "catchability", id = "stage_catchability_form"))),
    # The sources of the curves are cited in get_growth()'s help: Richards
    # (1959) as parameterised by Schnute (1981) and Stock Synthesis, and the
    # growth cessation model of Maunder et al. (2018), whose curve does not
    # use L1, L2 and k. Only von Bertalanffy takes K multipliers (Stock
    # Synthesis GrowthModel 3). Default estimation is 0.2.0's get_map().
    growth = list(target = NA_character_, forms = list(
      von_bertalanffy = e(growth, own = "growth_k_multiplier",
                          optional = c("growth_k_multiplier", "growth_age_offset"),
                          engine = ".opal_growth_von_bertalanffy", code = "vonB"),
      richards = e(growth, own = "growth_richards_b", optional = "growth_age_offset",
                   engine = ".opal_growth_richards", code = "richards"),
      cessation = e(growth, own = cessation, estimate = cessation,
                    optional = c("growth_L1", "growth_L2", "growth_k", "growth_age_offset"),
                    engine = ".opal_growth_cessation", code = "cessation"))),
    growth_variability = list(target = NA_character_, forms = list(
      cv = e(c("growth_cv_1", "growth_cv_2"), engine = ".opal_growth_sd_cv"),
      sd = e(c("growth_cv_1", "growth_cv_2"), own = c("growth_sd_1", "growth_sd_2"),
             optional = c("growth_cv_1", "growth_cv_2"), engine = ".opal_growth_sd_sd"))),
    natural_mortality = vector("natural_mortality"),
    maturity = vector("maturity"),
    fecundity = vector("fecundity"),
    weight = vector("weight"),
    spawning_potential = vector("spawning_potential"),
    sex_ratio = vector("sex_ratio"),
    length_weight = list(target = NA_character_, forms = list(
      power = e(c("length_weight_a", "length_weight_b"), engine = ".opal_length_weight"))),
    stock_recruit = list(target = "pool", forms = list(
      beverton_holt = e(c("B0", "steepness", "sigma_r"), engine = ".opal_beverton_holt"))),
    survival = list(target = NA_character_, forms = list(
      none = e(stage = "not scheduled", title = "survival process error",
               id = "stage_survival_error"))),
    movement = list(target = NA_character_, forms = list(
      matrix = areas("movement", count = 1L),
      matrix_at_age = areas("movement", count = "age", reserved = TRUE))),
    # Reservation R5: an estimated split of recruitment among settlement
    # groups (versioned per pool).
    recruitment_distribution = list(target = "pool", forms = list(
      shares = areas("recruitment_share", transform = c(recruitment_share = "logit"),
                     reserved = TRUE))),
    # Reservation R10: ageing error, mapped to the fleets whose age data use it.
    ageing_error = list(target = "fleet", forms = list(
      normal = e(c("ageing_error_bias", "ageing_error_sd"),
                 transform = c(ageing_error_sd = "log"), reserved = TRUE,
                 stage = "not scheduled", title = "age data", id = "stage_age_data"))),
    # Reservation R13: retention and discard mortality, per fleet.
    retention = list(target = "fleet", forms = list(
      none = e(reserved = TRUE),
      logistic = discards(c("retention", "retention_asymptote")))),
    discard_mortality = list(target = "fleet", forms = list(
      vector = discards("discard_mortality"))))
})

# Accessors ---------------------------------------------------------------------------
#
# An unknown quantity or form gives NULL.

# One registry entry.
.opal_form <- function(quantity, form) .opal_forms[[quantity]]$forms[[form]]

# The versioned quantities (CONFIG-SPEC section 7.2). `reserved = FALSE`: without
# those whose forms all belong to later stages, which are valid configuration
# content that opal_setup() rejects with a stage message.
.opal_form_quantities <- function(reserved = TRUE) {
  offered <- vapply(names(.opal_forms), function(q) length(.opal_form_names(q, FALSE)) > 0L,
                    logical(1))
  names(.opal_forms)[reserved | offered]
}

# The forms of a quantity. `reserved = FALSE`: those form() offers.
.opal_form_names <- function(quantity, reserved = TRUE) {
  forms <- .opal_forms[[quantity]]$forms
  names(forms)[reserved | !vapply(forms, function(entry) entry$reserved, logical(1))]
}

# What a version_map target of a quantity names (CONFIG-SPEC section 5.6):
# "fleet", "index", "pool", or NA for a population quantity.
.opal_form_target <- function(quantity) .opal_forms[[quantity]]$target

.opal_form_slots <- function(quantity, form) .opal_form(quantity, form)$slots

# The number of elements of each parameter of a version, or NULL when its form
# does not set one or the setting it needs is missing.
.opal_form_count <- function(cfg, quantity, version) {
  v <- cfg$versions
  entry <- .opal_form(quantity, v$form[v$quantity == quantity & v$version == version][1])
  if (!is.null(entry$slots)) return(nrow(entry$slots))
  count <- entry$count
  if (is.null(count) || is.na(count)) return(NULL)
  if (is.numeric(count)) return(as.integer(count))
  if (count == "age") return(.opal_setting(cfg, "n_age"))
  if (count == "length") return(.opal_setting(cfg, "length_bin_count"))
  p <- cfg$parameters
  sum(p$quantity == quantity & p$version %in% version & p$parameter == count &
        p$group %in% .opal_default_group)
}

# The optional parameters that only one form of a quantity uses (the K
# multipliers of von Bertalanffy growth): no default, and not for another form.
.opal_form_own_optional <- function(quantity) {
  unlist(lapply(.opal_form_names(quantity), function(form) {
    entry <- .opal_form(quantity, form)
    intersect(entry$own, entry$optional)
  }))
}

# The parameters a version of a form must have rows of.
.opal_form_required <- function(quantity, form) {
  entry <- .opal_form(quantity, form)
  c(setdiff(entry$parameters, entry$optional), intersect(names(entry$options), entry$count))
}

# The 0.2.0 codes of a quantity's forms, named by form. For the adapter and
# the deprecated integer-code arguments only; #309 removes it.
.opal_form_codes <- function(quantity) {
  unlist(lapply(.opal_forms[[quantity]]$forms, function(entry) entry$code))
}

# A function of a form (`field`: "start", "check", "derived" or "engine"), or
# NULL when it has none.
.opal_form_function <- function(quantity, form, field) {
  f <- .opal_form(quantity, form)[[field]]
  if (is.character(f)) get(f, envir = environment(.opal_form_function)) else f
}

# The specification, as .opal_parameter_spec_row() gives it, of a parameter
# that is not in .opal_parameter_spec, with the stage message of a reserved one.
.opal_unlisted_parameter <- function(parameter, quantity, transform = "none", reserved = TRUE,
                                     id, stage, title) {
  list(parameter = parameter, quantity = quantity, engine = NA_character_, source = "parameter",
       transform = transform, scale = "none", engine_lower = -Inf, engine_upper = Inf,
       reserved = reserved, id = id, stage = stage, title = title)
}

# The specification of a parameter or option that only the form registry
# holds, else NULL. Of the forms that share it, one this engine runs counts.
.opal_form_parameter <- function(parameter) {
  if (parameter %in% .opal_parameter_spec$parameter) return(NULL)
  quantities <- character()
  found <- NULL
  for (q in names(.opal_forms)) for (entry in .opal_forms[[q]]$forms) {
    if (!(parameter %in% c(entry$parameters, names(entry$options)))) next
    quantities <- union(quantities, q)
    if (is.null(found) || (found$stage != "1a" && entry$stage == "1a")) found <- entry
  }
  if (is.null(found)) return(NULL)
  transform <- if (parameter %in% names(found$transform)) found$transform[[parameter]] else "none"
  .opal_unlisted_parameter(parameter, quantities, transform, found$stage != "1a", found$id,
                           found$stage, found$title)
}

# Reservations outside the forms -------------------------------------------------------

# Parameters reserved for later stages that belong to no form.
.opal_reserved_parameters <- list(
  selectivity_scale = .opal_unlisted_parameter(
    "selectivity_scale", c("selectivity_length", "selectivity_age"), id = "stage_sex",
    stage = "11a", title = "partitions"),
  initial_catch = .opal_unlisted_parameter(
    "initial_catch", "initial_state", id = "stage_initial_state", stage = "9",
    title = "initial states"),
  initial_recruitment_offset = .opal_unlisted_parameter(
    "initial_recruitment_offset", "initial_state", id = "stage_initial_state", stage = "9",
    title = "initial states"),
  catch_sd = .opal_unlisted_parameter(
    "catch_sd", "catch_observation", "log", id = "stage_catch_likelihood",
    stage = "not scheduled", title = "catch with error"))

# Likelihood components and distributions reserved for later stages.
.opal_reserved_components <- list(
  age_composition = list(id = "stage_age_data", stage = "not scheduled", title = "age data"),
  conditional_age_at_length = list(id = "stage_age_data", stage = "not scheduled",
                                   title = "age data"),
  discard = list(id = "stage_retention", stage = "not scheduled",
                 title = "retention and discards"),
  retained_composition = list(id = "stage_retention", stage = "not scheduled",
                              title = "retention and discards"),
  initial_catch = list(id = "stage_initial_state", stage = "9", title = "initial states"),
  catch = list(id = "stage_catch_likelihood", stage = "not scheduled",
               title = "catch with error"))
.opal_reserved_distributions <- list(
  dirichlet_multinomial_linear = list(id = "stage_distribution", stage = "not scheduled",
                                          title = "composition likelihood options"))
# `"dirichlet_multinomial"` is the saturating form (SS3 CompError 2, opal
# 0.2.0's); the reservation is the linear form (SS3 CompError 1).

# Transforms: those this engine estimates on, and those reserved (R11).
.opal_transforms <- c("none", "log")
.opal_reserved_transforms <- c("logit")

# Output quantities reserved for later stages (reservation R8, #285).
.opal_reserved_outputs <- c("fishing_mortality_apical", "fishing_mortality_average",
                            "vulnerable_biomass")

# Option names of the 0.2.0 integer codes (CONFIG-SPEC section 7.1, #245). The
# engine's data list keeps the integer codes; this is the one place that maps
# a code to its name and back, for the adapter and for the exported functions
# that accept either. Selectivity's codes are the form registry's.
.opal_option_codes <- function(option) {
  switch(option,
         sel_type_f = names(.opal_form_codes("selectivity_length")),
         sel_basis_f = c("length", "age"),
         distribution = c("multinomial", "dirichlet", "dirichlet_multinomial"))
}

# Resolve an option argument to names. Names are checked against the codes'
# names; integer codes (the 0.2.0 interface) map to their names, with the
# classed warning `opal_fn_integer_code_deprecated` unless `warn = FALSE`
# (the engine's own data list, which keeps integer codes). `fn` and `arg`
# name the function and argument in the message. Anything else is the
# classed error `opal_fn_option`: a form without a code (a cubic spline)
# does not run on the 0.2.0 engine.
.opal_option_names <- function(x, option, fn, arg = option, warn = TRUE) {
  choices <- .opal_option_codes(option)
  if (is.factor(x)) x <- as.character(x)
  must_be <- function(shown) .opal_abort("fn_option", sprintf(
    "%s(): `%s` must be %s; got %s.", fn, arg,
    .opal_enumerate(dQuote(choices, FALSE), conjunction = "or"), shown))
  if (is.character(x)) {
    bad <- is.na(x) | !(x %in% choices)
    if (any(bad)) must_be(.opal_enumerate(x[bad], quote = TRUE))
    return(x)
  }
  if (is.numeric(x) && length(x) && all(!is.na(x) & x == round(x) & x %in% seq_along(choices))) {
    out <- choices[x]
    if (warn) {
      .opal_warn("fn_integer_code_deprecated", sprintf(
        "%s(): integer %s codes are deprecated; use %s.", fn, arg,
        if (length(x) == 1L) dQuote(out, FALSE) else
          paste0("c(", paste(dQuote(out, FALSE), collapse = ", "), ")")))
    }
    return(out)
  }
  must_be(.opal_enumerate(x, quote = is.character(x)))
}

# The composition likelihood argument of prep_lf_data() and prep_wf_data():
# one distribution name, resolved to the engine's integer code for the data
# list. The integers 1-3 are deprecated; 0 (the likelihood is skipped) has no
# name and is accepted. Anything else is the classed error `opal_fn_option`.
.opal_composition_switch <- function(x, fn, arg) {
  if (length(x) != 1L) {
    .opal_abort("fn_option", sprintf("%s(): `%s` must be a single distribution name.", fn, arg))
  }
  if (is.numeric(x) && !is.na(x) && x == 0) return(0L)
  match(.opal_option_names(x, "distribution", fn, arg), .opal_option_codes("distribution"))
}

# One form per row of the matrix a converter reads.
.opal_check_form_count <- function(forms, n, fn, arg, rows) {
  if (length(forms) != n) {
    .opal_abort("fn_option_length", sprintf(
      "%s(): `%s` must have one form per row of `%s` (%d), not %d.", fn, arg, rows, n,
      length(forms)))
  }
}
