# The form registry (#243) -----------------------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.9, 5.12, 7.2 and 9.5. One entry per
# functional form of a quantity: the parameter rows the form uses, how many
# elements (slots) each version has, the option rows that are fixed inputs
# of the form rather than parameters (reservation R6), which slots are
# estimated by default, and the stage from which the engine runs it ("1a":
# the 0.2.0 engine runs it now). opal_setup() reads it for its checks of
# slot counts and of what this engine runs (section 9.5), and the structure
# check reads the forms of each quantity from it.
#
# Not yet read from here (they keep their own lists, which a test checks
# against this registry): the verbs' defaults (`.opal_selectivity_forms`,
# `.opal_form_parameters`, R/opal-verbs-form.R), the data-driven defaults
# (#246) and the adapter's form-to-code map (`.opal_legacy_sel_forms`).
# Moving them onto this registry is the first task of stage 1b (DESIGN.md
# end-of-wave proposals, "form registry").

# One entry. `slots`: a number of elements per version (selectivity's 6
# engine slots), NA for vector forms (one element per age class, length bin
# or step, checked against the grid by setup), or "options" when the option
# rows set the count (spline knots: one value per knot). `stage`: "1a" or
# the stage that adds the form, with its title.
# `optional`: parameters of the form a version may leave out (setup checks
# that the others have rows).
.opal_form_entry <- function(parameters = character(), slots = NA, options = character(),
                             estimate = logical(), stage = "1a", title = NA_character_,
                             id = "stage_versions", optional = character()) {
  list(parameters = parameters, slots = slots, options = options, estimate = estimate,
       stage = stage, title = title, id = id, optional = optional)
}

.opal_forms <- local({
  e <- .opal_form_entry
  spline_options <- c("selectivity_spline_knot", "selectivity_spline_gradient_low",
                      "selectivity_spline_gradient_high", "selectivity_zero_below",
                      "selectivity_zero_above", "selectivity_constant_above")
  selectivity <- function(fixed_parameter) list(
    logistic = e("selectivity", 6L, estimate = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)),
    double_normal = e("selectivity", 6L, estimate = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)),
    double_richards = e("selectivity", 6L, estimate = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE)),
    fixed = e(fixed_parameter, NA, stage = "5", title = "selectivity",
              id = "stage_selectivity_form"),
    # Reservation R6: splines with any number of knots; the knots and the
    # other options are fixed parameter rows of the version.
    cubic_spline = e("selectivity_spline_value", "options", options = spline_options,
                     stage = "5", title = "selectivity", id = "stage_selectivity_form"),
    cubic_spline_monotone = e("selectivity_spline_value", "options", options = spline_options,
                              stage = "5", title = "selectivity",
                              id = "stage_selectivity_form"),
    none = e())
  vector <- function(parameter) list(vector = e(parameter, NA))
  list(
    selectivity_length = selectivity("selectivity_at_length"),
    selectivity_age = selectivity("selectivity_at_age"),
    catchability = list(
      estimated = e("catchability", 1L, estimate = TRUE),
      analytic = e(stage = "8", title = "catchability", id = "stage_catchability_form")),
    growth = list(
      von_bertalanffy = e(c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                            "growth_ref_age_2", "growth_k_multiplier", "growth_age_offset"),
                          optional = c("growth_k_multiplier", "growth_age_offset")),
      richards = e(c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                     "growth_ref_age_2", "growth_k_multiplier", "growth_age_offset",
                     "growth_richards_b"),
                   optional = c("growth_k_multiplier", "growth_age_offset")),
      # Cessation growth's curve does not use L1, L2 and k (0.2.0).
      cessation = e(c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                      "growth_ref_age_2", "growth_k_multiplier", "growth_age_offset",
                      "growth_L0", "growth_rmax", "growth_k_cessation", "growth_t50"),
                    optional = c("growth_L1", "growth_L2", "growth_k", "growth_k_multiplier",
                                 "growth_age_offset"))),
    growth_variability = list(cv = e(c("growth_cv_1", "growth_cv_2")),
                              sd = e(c("growth_cv_1", "growth_cv_2", "growth_sd_1",
                                       "growth_sd_2"),
                                     optional = c("growth_cv_1", "growth_cv_2"))),
    natural_mortality = vector("natural_mortality"),
    maturity = vector("maturity"),
    fecundity = vector("fecundity"),
    weight = vector("weight"),
    spawning_potential = vector("spawning_potential"),
    sex_ratio = vector("sex_ratio"),
    length_weight = list(power = e(c("length_weight_a", "length_weight_b"))),
    stock_recruit = list(beverton_holt = e(c("B0", "steepness", "sigma_r"))),
    survival = list(none = e(stage = "not scheduled", title = "survival process error",
                             id = "stage_survival_error")),
    movement = list(
      matrix = e("movement", 1L, stage = "11b", title = "areas", id = "stage_area"),
      matrix_at_age = e("movement", NA, stage = "11b", title = "areas", id = "stage_area")),
    # Reservation R5: an estimated split of recruitment among settlement
    # groups (versioned per pool).
    recruitment_distribution = list(
      shares = e("recruitment_share", NA, stage = "11b", title = "areas", id = "stage_area")),
    # Reservation R10: ageing error, mapped to the fleets whose age data use it.
    ageing_error = list(
      normal = e(c("ageing_error_bias", "ageing_error_sd"), NA, stage = "not scheduled",
                 title = "age data", id = "stage_age_data")),
    # Reservation R13: retention and discard mortality, per fleet.
    retention = list(
      none = e(),
      logistic = e(c("retention", "retention_asymptote"), NA, stage = "not scheduled",
                   title = "retention and discards", id = "stage_retention")),
    discard_mortality = list(
      vector = e("discard_mortality", NA, stage = "not scheduled",
                 title = "retention and discards", id = "stage_retention")))
})

# Slot names and kinds of the parametric selectivity forms (CONFIG-SPEC
# section 5.12a; conversions in R/opal-selectivity-units.R). `slot` is the
# name a user writes (`slot = "peak"`), `kind` fixes the natural unit, row
# transform, prior family and conversion, `age` the name `summary()` shows
# for a `selectivity_age` version. Row `index` is the engine slot number.
.opal_selectivity_slots <- list(
  logistic = data.frame(
    slot = c("l50", "l95_minus_l50", paste0("unused_", 3:6)),
    kind = c("loc", "width", rep("unused", 4L)),
    age = c("A50", "A95_minus_A50", paste0("unused_", 3:6)), stringsAsFactors = FALSE),
  double_normal = data.frame(
    slot = c("peak", "plateau_fraction", "ascending_width", "descending_width", "start", "end"),
    kind = c("loc", "prob", "dnwidth", "dnwidth", "prob", "prob"),
    age = c("peak", "plateau_fraction", "ascending_width", "descending_width", "start", "end"),
    stringsAsFactors = FALSE),
  double_richards = data.frame(
    slot = c("ascending_l50", "ascending_l95_minus_l50", "ascending_shape", "descending_offset",
             "descending_l05_minus_l50", "descending_shape"),
    kind = c("loc", "width", "shape", "width", "width", "shape"),
    age = c("ascending_a50", "ascending_a95_minus_a50", "ascending_shape", "descending_offset",
            "descending_a05_minus_a50", "descending_shape"), stringsAsFactors = FALSE))

# What a version_map target of each quantity names (CONFIG-SPEC section
# 5.6): a fleet, an index, a pool, or NA for population quantities.
.opal_form_targets <- c(
  selectivity_length = "fleet", selectivity_age = "fleet", catchability = "index",
  growth = NA, growth_variability = NA, natural_mortality = NA, maturity = NA, fecundity = NA,
  weight = NA, spawning_potential = NA, sex_ratio = NA, length_weight = NA,
  stock_recruit = "pool", survival = NA, movement = NA, recruitment_distribution = "pool",
  ageing_error = "fleet", retention = "fleet", discard_mortality = "fleet")

# Quantities reserved for later stages (the first stage that adds any of
# their forms): rows of these quantities are valid configuration content,
# and opal_setup() rejects them with a stage message, never a format error.
.opal_reserved_quantities <- c("recruitment_distribution", "ageing_error", "retention",
                               "discard_mortality")

# Parameters reserved for later stages that are not in the parameter
# registry (R/config-parameters.R) yet: the quantity they belong to, the
# transform their table value is estimated on, and the stage message.
# Option rows of the spline forms are fixed inputs (transform "none").
.opal_reserved_parameters <- local({
  r <- function(quantity, transform = "none", id, stage, title) {
    list(quantity = quantity, transform = transform, id = id, stage = stage, title = title)
  }
  sel <- c("selectivity_length", "selectivity_age")
  spline <- function() r(sel, "none", "stage_selectivity_form", "5", "selectivity")
  list(
    selectivity_spline_value = spline(),
    selectivity_spline_knot = spline(),
    selectivity_spline_gradient_low = spline(),
    selectivity_spline_gradient_high = spline(),
    selectivity_zero_below = spline(),
    selectivity_zero_above = spline(),
    selectivity_constant_above = spline(),
    selectivity_scale = r(sel, "none", "stage_sex", "11a", "partitions"),
    recruitment_share = r("recruitment_distribution", "logit", "stage_area", "11b", "areas"),
    ageing_error_bias = r("ageing_error", "none", "stage_age_data", "not scheduled",
                          "age data"),
    ageing_error_sd = r("ageing_error", "log", "stage_age_data", "not scheduled", "age data"),
    retention = r("retention", "none", "stage_retention", "not scheduled",
                  "retention and discards"),
    retention_asymptote = r("retention", "none", "stage_retention", "not scheduled",
                            "retention and discards"),
    discard_mortality = r("discard_mortality", "none", "stage_retention", "not scheduled",
                          "retention and discards"),
    initial_catch = r("initial_state", "none", "stage_initial_state", "9", "initial states"),
    initial_recruitment_offset = r("initial_state", "none", "stage_initial_state", "9",
                                   "initial states"),
    catch_sd = r("catch_observation", "log", "stage_catch_likelihood",
                 "not scheduled", "catch with error"))
})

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
# that accept either. Add a new named form here and to `.opal_forms`.
.opal_option_codes <- list(
  sel_type_f = c("logistic", "double_normal", "double_richards"),
  sel_basis_f = c("length", "age"),
  distribution = c("multinomial", "dirichlet", "dirichlet_multinomial"))

# Resolve an option argument to names. Names are checked against the codes'
# names; integer codes (the 0.2.0 interface) map to their names, with the
# classed warning `opal_fn_integer_code_deprecated` unless `warn = FALSE`
# (the engine's own data list, which keeps integer codes). `fn` and `arg`
# name the function and argument in the message. Anything else is the
# classed error `opal_fn_option`. A name is checked against this list, the
# forms the engine runs by integer code; a form with no code (a new one, e.g.
# a cubic spline) is added here when the engine runs it by name.
.opal_option_names <- function(x, option, fn, arg = option, warn = TRUE) {
  choices <- .opal_option_codes[[option]]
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
  match(.opal_option_names(x, "distribution", fn, arg), .opal_option_codes$distribution)
}

# One form per row of the matrix a converter reads.
.opal_check_form_count <- function(forms, n, fn, arg, rows) {
  if (length(forms) != n) {
    .opal_abort("fn_option_length", sprintf(
      "%s(): `%s` must have one form per row of `%s` (%d), not %d.", fn, arg, rows, n,
      length(forms)))
  }
}

# The forms of a quantity, every form the registry holds (reserved ones
# included), or NULL for a quantity it does not know.
.opal_form_names <- function(quantity) names(.opal_forms[[quantity]])

# One registry entry, or NULL.
.opal_form <- function(quantity, form) {
  forms <- .opal_forms[[quantity]]
  if (is.null(forms)) return(NULL)
  forms[[form]]
}
