# The `parameters` table (#240) ----------------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.9, 5.12, 5.14, 8.2 and 8.3. One row per
# element of every estimated or fixed numeric input, in table (fishery-term)
# units; setup converts each value to the engine's per-step estimation scale
# with the parameter's conversion below. opal_config() writes the rows whose
# defaults are set by the data's structure (catchability and the index
# observation terms per index, # composition dispersions per fleet, recruitment deviations per step);
# biology(), the data-derived starting values and selectivity (#246), the
# verbs (#244) and opal_from_legacy() (#242) write the others.

# The parameters of CONFIG-SPEC section 5.12, one row each: the quantities it
# may belong to, the 0.2.0 name it maps to (NA: not in 0.2.0's parameter or
# data lists), whether that name is a parameter or a data field, the
# estimation transform, the time scaling (`rate`: engine = table x dt, an
# annual rate to a per-step one; `age`: engine = table / dt, years to steps),
# and 0.2.0's bounds on the engine scale (get_bounds(); -Inf, Inf where it
# sets none), and whether a version or target has one value of it (`single`;
# setup's row counts). `<quantity>_deviation` and `<quantity>_deviation_sd` of a
# versioned quantity are added by .opal_parameter_spec_row().
.opal_parameter_spec <- local({
  row <- function(parameter, quantity, engine, source = "parameter", transform = "none",
                  scale = "none", lower = -Inf, upper = Inf, single = FALSE) {
    list(parameter = parameter, quantity = quantity, engine = engine, source = source,
         transform = transform, scale = scale, engine_lower = lower, engine_upper = upper,
         single = single)
  }
  one <- function(...) row(..., single = TRUE)
  selectivity <- c("selectivity_length", "selectivity_age")
  rows <- list(
    one("B0", "stock_recruit", "log_B0", transform = "log", lower = log(1), upper = 22),
    one("steepness", "stock_recruit", "log_h", transform = "log", lower = log(0.21),
        upper = log(1)),
    one("sigma_r", "stock_recruit", "log_sigma_r", transform = "log", lower = log(0.1),
        upper = log(2)),
    row("recruitment_deviation", "recruitment_deviation", "rdev_y", lower = -5, upper = 5),
    row("recruitment_bias_adjustment", "recruitment_deviation", "bias_adj_y", source = "data"),
    one("initial_f", "initial_state", "log_init_F_f", transform = "log", scale = "rate",
        lower = log(1e-12), upper = log(3)),
    row("initial_deviation", "initial_state", "init_rdev_a", lower = -5, upper = 5),
    row("initial_bias_adjustment", "initial_state", "init_bias_adj_a", source = "data"),
    row("initial_depletion", "initial_state", NA_character_, transform = "log"),
    row("catchability", "catchability", "log_cpue_q", transform = "log", lower = log(0.001),
        upper = log(10)),
    one("index_creep", "index_observation", "cpue_creep"),
    one("index_extra_sd", "index_observation", "log_cpue_tau", transform = "log"),
    one("index_hyperstability", "index_observation", "log_cpue_omega", transform = "log"),
    one("length_comp_theta", "composition_dispersion", "log_lf_tau", transform = "log",
        lower = -9, upper = 9),
    one("weight_comp_theta", "composition_dispersion", "log_wf_tau", transform = "log",
        lower = -9, upper = 9),
    row("selectivity", selectivity, "par_sel", lower = -7, upper = 7),
    row("selectivity_at_age", "selectivity_age", "sel_fa_external", source = "data"),
    # Fixed selectivity at length (form "fixed"): no 0.2.0 field; runs from stage 5.
    row("selectivity_at_length", "selectivity_length", NA_character_, source = "data"),
    one("growth_L1", "growth", "log_L1", transform = "log"),
    one("growth_L2", "growth", "log_L2", transform = "log"),
    one("growth_L0", "growth", "log_L0", transform = "log"),
    one("growth_k", "growth", "log_k", transform = "log", scale = "rate"),
    row("growth_k_multiplier", "growth", "log_k_mult", transform = "log"),
    one("growth_rmax", "growth", "log_rmax", transform = "log", scale = "rate"),
    one("growth_k_cessation", "growth", "log_k_gc", transform = "log", scale = "rate"),
    one("growth_t50", "growth", "t50_gc", scale = "age", lower = 0, upper = Inf),
    one("growth_age_offset", "growth", "growth_age_offset", source = "data", scale = "age"),
    one("growth_ref_age_1", "growth", "A1", source = "data", scale = "age"),
    one("growth_ref_age_2", "growth", "A2", source = "data", scale = "age"),
    one("growth_richards_b", "growth", "richards_b"),
    one("growth_cv_1", "growth_variability", "log_CV1", transform = "log"),
    one("growth_cv_2", "growth_variability", "log_CV2", transform = "log"),
    one("growth_sd_1", "growth_variability", "log_SD1", transform = "log"),
    one("growth_sd_2", "growth_variability", "log_SD2", transform = "log"),
    row("natural_mortality", "natural_mortality", "M", source = "data", scale = "rate"),
    row("maturity", "maturity", "maturity", source = "data"),
    row("fecundity", "fecundity", "fecundity", source = "data"),
    row("weight", "weight", "weight", source = "data"),
    row("spawning_potential", "spawning_potential", "spawning_potential", source = "data"),
    row("sex_ratio", "sex_ratio", "sex_ratio", source = "data"),
    one("length_weight_a", "length_weight", "lw_a", source = "data"),
    one("length_weight_b", "length_weight", "lw_b", source = "data"),
    row("survival_deviation", "survival", NA_character_),
    row("survival_deviation_sd", "survival", NA_character_, transform = "log"),
    row("movement", "movement", NA_character_, scale = "rate"))
  out <- lapply(names(rows[[1]]), function(column) {
    values <- lapply(rows, `[[`, column)
    if (column == "quantity") values else unlist(values)
  })
  names(out) <- names(rows[[1]])
  # Built when the package is loaded, before .opal_data_frame() (opal-data.R).
  structure(out, class = "data.frame", row.names = .set_row_names(length(rows)))
})

# The vectors that the new engine names otherwise than 0.2.0 (`engine` above), and than it did
# itself before: c(present = "former"). opal_read() gives a stored fit the present names.
.opal_former_names <- c(rdev_est = "rdev_y")

# The registry row of one parameter as a list, or NULL when the name is not
# a parameter. Deviations of a versioned quantity (`<quantity>_deviation`:
# on the quantity's estimation scale, untransformed; `<quantity>_deviation_sd`:
# log) are not engine parameters before stage 5. A parameter that only a form
# this engine runs declares comes from the form registry.
.opal_parameter_spec_row <- function(parameter) {
  i <- match(parameter, .opal_parameter_spec$parameter)
  if (!is.na(i)) {
    out <- lapply(.opal_parameter_spec, `[[`, i)
    return(out)
  }
  for (q in .opal_form_quantities(reserved = FALSE)) {
    for (suffix in c("_deviation", "_deviation_sd")) {
      if (identical(parameter, paste0(q, suffix))) {
        return(list(parameter = parameter, quantity = q, engine = NA_character_,
                    source = "parameter",
                    transform = if (suffix == "_deviation_sd") "log" else "none",
                    scale = "none", engine_lower = -Inf, engine_upper = Inf))
      }
    }
  }
  spec <- .opal_form_parameter(parameter)
  if (isTRUE(spec$reserved)) NULL else spec
}

.opal_parameter_spec_get <- function(parameter) {
  spec <- .opal_parameter_spec_row(parameter)
  if (is.null(spec)) stop("Unknown parameter '", parameter, "'.", call. = FALSE)
  spec
}

# Table units to the engine's estimation scale (CONFIG-SPEC section 5.12),
# elementwise: `rate` parameters are multiplied by dt, `age` parameters
# divided by it, then log-transformed parameters are logged. Used for `init`,
# `lower` and `upper`.
.opal_parameter_to_engine <- function(x, parameter, dt) {
  spec <- .opal_parameter_spec_get(parameter)
  y <- switch(spec$scale, rate = x * dt, age = x / dt, x)
  if (spec$transform == "log") log(y) else y
}

# A reference age in steps that is a whole number but for rounding, as that number:
# 7 / 12 years by steps of 1 / 12 is 7 + 1e-15 steps. The curves that are read at an age
# class (cessation, K multipliers) compare exactly.
.opal_whole_steps <- function(x) {
  near <- !is.na(x) & abs(x - round(x)) <= 1e-8
  x[near] <- round(x[near])
  x
}

# The inverse: an engine value (0.2.0's parameter list or data field) in
# table units.
.opal_parameter_from_engine <- function(x, parameter, dt) {
  spec <- .opal_parameter_spec_get(parameter)
  y <- if (spec$transform == "log") exp(x) else x
  switch(spec$scale, rate = y / dt, age = y * dt, y)
}

# A prior in table units to 0.2.0's prior on the engine value (type, par1,
# par2). On a log-transformed parameter a "lognormal" prior (median, SD of
# log) is a normal prior on the estimation scale; on an untransformed one
# "normal" and "student" (location, scale) convert linearly, and "lognormal"
# (median, SD of log) and "beta" (proportions, unscaled parameters only) keep
# their shape. Returns NULL for a combination the table cannot convert
# (setup_prior, #243). `prior` and `parameter` are one value each; `par1` and
# `par2` may be vectors (the elements of one parameter). Student priors are
# location and scale (3 df, 0.2.0's dt2()); beta priors mean and precision
# (0.2.0's dbeta2()).
.opal_prior_to_engine <- function(prior, par1, par2, parameter, dt) {
  stopifnot(length(prior) == 1L, length(parameter) == 1L)
  spec <- .opal_parameter_spec_get(parameter)
  if (prior == "none") return(NULL)
  factor <- switch(spec$scale, rate = dt, age = 1 / dt, 1)
  if (spec$transform == "log") {
    if (prior != "lognormal") return(NULL)
    return(list(type = "normal", par1 = .opal_parameter_to_engine(par1, parameter, dt),
                par2 = par2))
  }
  switch(prior,
         normal = , student = list(type = prior, par1 = par1 * factor, par2 = par2 * factor),
         lognormal = list(type = "lognormal", par1 = log(par1 * factor), par2 = par2),
         beta = if (factor == 1) list(type = "beta", par1 = par1, par2 = par2) else NULL,
         NULL)
}

# The inverse, for imports (opal_from_legacy(), #242; CONFIG-SPEC section
# 8.2): a 0.2.0 prior on an engine value as table prior columns, or NULL when
# the table cannot hold it (a type other than normal on a log-transformed
# parameter, or beta on a time-scaled one). `type` and `parameter` are one
# value each.
.opal_prior_from_engine <- function(type, par1, par2, parameter, dt) {
  stopifnot(length(type) == 1L, length(parameter) == 1L)
  spec <- .opal_parameter_spec_get(parameter)
  factor <- switch(spec$scale, rate = dt, age = 1 / dt, 1)
  if (spec$transform == "log") {
    if (type != "normal") return(NULL)
    return(list(prior = "lognormal", par1 = .opal_parameter_from_engine(par1, parameter, dt),
                par2 = par2))
  }
  switch(type,
         normal = , student = list(prior = type, par1 = par1 / factor, par2 = par2 / factor),
         lognormal = list(prior = "lognormal", par1 = exp(par1) / factor, par2 = par2),
         beta = if (factor == 1) list(prior = "beta", par1 = par1, par2 = par2) else NULL,
         NULL)
}

# Rows of the parameters table: the given columns, every other column at its
# default (CONFIG-SPEC section 5.9). `lower`/`upper` default to 0.2.0's
# get_bounds() values in table units, and `transform` to the parameter's.
.opal_parameter_rows <- function(quantity, parameter, init, dt, version = NA_character_,
                                 target = NA_character_, group = "all", index = 1L,
                                 estimate = FALSE, lower = NULL, upper = NULL,
                                 origin = "default") {
  n <- length(init)
  spec <- .opal_parameter_spec_get(parameter)
  bound <- function(x) {
    if (!length(x) %in% c(1L, n)) stop("Bounds must have length 1 or ", n, ".", call. = FALSE)
    rep_len(as.numeric(x), n)
  }
  .opal_data_frame(list(
    quantity = rep_len(quantity, n), parameter = rep_len(parameter, n),
    version = rep_len(as.character(version), n), target = rep_len(as.character(target), n),
    group = rep_len(group, n), index = rep_len(as.integer(index), n),
    init = as.numeric(init), transform = rep_len(spec$transform, n),
    lower = bound(lower %||% .opal_parameter_from_engine(spec$engine_lower, parameter, dt)),
    upper = bound(upper %||% .opal_parameter_from_engine(spec$engine_upper, parameter, dt)),
    estimate = rep_len(as.logical(estimate), n), share = rep(NA_character_, n),
    phase = rep(NA_integer_, n), random = rep(FALSE, n), prior = rep("none", n),
    prior_par1 = rep(NA_real_, n), prior_par2 = rep(NA_real_, n), prior_lambda = rep(1, n),
    origin = rep_len(origin, n)), n)
}

# Default rows from the data (CONFIG-SPEC section 5.9; opal_config()):
# * per index series: `catchability` 1, estimated (version = the index
#   name, as #241's default catchability versions); the index observation
#   terms `index_creep` 0, `index_extra_sd` 0 and `index_hyperstability` 1,
#   fixed (target = the index name: they describe the series, so varying
#   catchability does not multiply them; 0.2.0's values that switch each
#   off);
# * no composition dispersion rows here: only the Dirichlet likelihoods use
#   them; the default preset adds them for its Dirichlet-multinomial
#   (.opal_config_compositions(), #246), and weights() adds them (#244);
# * one recruitment deviation per step, 0 and estimated, and its bias
#   adjustment, 1 and fixed (one deviation per settlement step, the
#   `recruitment` default "per_step").
# Every row is for partition group "all", with origin "default" (structural
# defaults; no value is taken from the data's magnitudes).
.opal_config_parameters <- function(data, calendar) {
  dt <- calendar$dt[1]
  indices <- unique(data$indices$index)
  n_step <- nrow(calendar)
  rows <- list(
    .opal_parameter_rows("catchability", "catchability", rep(1, length(indices)), dt,
                         version = indices, estimate = TRUE),
    .opal_parameter_rows("index_observation", "index_creep", rep(0, length(indices)), dt,
                         target = indices),
    .opal_parameter_rows("index_observation", "index_extra_sd", rep(0, length(indices)), dt,
                         target = indices),
    .opal_parameter_rows("index_observation", "index_hyperstability",
                         rep(1, length(indices)), dt, target = indices))
  rows[[length(rows) + 1L]] <- .opal_parameter_rows(
    "recruitment_deviation", "recruitment_deviation", rep(0, n_step), dt,
    index = seq_len(n_step), estimate = TRUE)
  rows[[length(rows) + 1L]] <- .opal_parameter_rows(
    "recruitment_deviation", "recruitment_bias_adjustment", rep(1, n_step), dt,
    index = seq_len(n_step))
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

# The tables #240 writes, from opal_config()'s one call: parameters,
# likelihood and phases (empty by default, CONFIG-SPEC section 5.14).
.opal_config_parameter_tables <- function(data, calendar) {
  list(parameters = .opal_config_parameters(data, calendar),
       likelihood = .opal_config_likelihood(data),
       phases = .opal_config_empty("phases"))
}

#' The parameters table
#'
#' `cfg$parameters` holds every estimated or fixed numeric input of the model,
#' one row per element: its starting value, bounds, whether it is estimated,
#' its phase and its prior. Values are in fishery terms (annual rates, ages
#' in years, lengths and weights in the model's units, see [opal_config()]);
#' setting up the model converts them to the engine's scale.
#'
#' **Columns.** A row is identified by `quantity` (e.g. `"catchability"`,
#' `"growth"`), `parameter` (e.g. `"catchability"`, `"growth_k"`),
#' `version` (the version of a quantity that has versions, such as the
#' catchability of one index or the selectivity of one fleet; `NA`
#' otherwise), `target` (the fleet or index of a per-target parameter of a
#' quantity without versions, such as `length_comp_theta` or `index_creep`;
#' `NA` otherwise), `group`
#' (the partition group, `"all"` unless the population is split by sex or
#' area) and `index` (the element: age class, length bin, step, or slot).
#' The other columns are `init` (the value), `transform` (the scale the
#' parameter is estimated on, `"log"`, `"logit"` or `"none"`, fixed per parameter
#' in this version, and per slot for selectivity), `lower` and `upper` (bounds), `estimate` (`TRUE` to
#' estimate), `share` (elements with the same `share` label within a
#' parameter are estimated as one), `phase` (the first estimation phase in
#' which the element is free; `NA` is phase 1), `random` (integrated out as a
#' random effect), `prior` (`"none"`, `"normal"`, `"lognormal"`,
#' `"logitnormal"`, `"student"` or `"beta"`), `prior_par1` and `prior_par2`
#' (normal: mean and SD; lognormal: median and SD of the log; logitnormal:
#' centre as a probability and SD on the logit scale; student: location and
#' scale, 3 degrees of freedom; beta: mean and precision) and `prior_lambda` (the
#' weight of the prior), and `origin` (who wrote the row: `"default"`,
#' `"data"`, `"preset"` or `"user"`; informational, as in `cfg$timing`).
#'
#' **Units.** Natural mortality, growth rates and initial fishing mortality
#' are annual; reference ages are in years; catchability is relative to the
#' mean prediction of its index, or with the setting `catchability_unit =
#' "uncentred"` the index over the vulnerable stock (see [opal_config()]);
#' recruitment deviations are on the log scale.
#' **Selectivity** is in the natural unit of each named slot of its form (a
#' length in `length_units` or an age in years for `l50` (`a50` for
#' `selectivity_age`), `peak` and the widths, a proportion for
#' `plateau_fraction`, `start` and `end`, a shape), independent of the length
#' grid; `opal_setup()` converts it to the engine's
#' slots (CONFIG-SPEC section 5.12a). Choose a slot with `slot =` in
#' [parameter_values()] and [priors()]; choose rows indexed by step (the
#' deviations of a quantity, `recruitment_bias_adjustment`) by model year with
#' `years =` and `step_in_year =` there (`index` is the model step).
#' A log-transformed parameter takes a `"lognormal"` prior on its value
#' (a normal prior on the estimation scale).
#'
#' **Defaults.** [opal_config()] writes, from the data:
#' * for each index series, `catchability` (estimated, with the index name
#'   as `version`), and the index's observation terms `index_creep` 0,
#'   `index_extra_sd` 0 and `index_hyperstability` 1 (fixed, with the index
#'   name as `target`). `index_extra_sd` 0 is no added variance; give it a
#'   positive `init` before estimating it;
#' * one recruitment deviation per step (0, estimated, bounds -5 to 5) and its
#'   bias adjustment (1, fixed).
#'
#' Bounds are opal 0.2.0's defaults (those of [get_bounds()]) converted to
#' table units, else unbounded. Composition dispersion parameters
#' (`length_comp_theta`, `weight_comp_theta`, per fleet) are needed only by
#' the Dirichlet likelihoods: the legacy preset writes none, and the default
#' preset writes them for its Dirichlet-multinomial (see Compositions below).
#'
#' **Biology** (with `opal_config(biology = biology(...))`): growth, growth
#' variability, natural mortality, maturity, fecundity, sex ratio and
#' length-weight rows of version `"base"` from the inputs (see [biology()]),
#' and per spawning pool `B0` (estimated), `steepness` and `sigma_r`
#' (fixed). Rules fill what the inputs leave out: fecundity is the weight
#' (spawning output is mature biomass; `init` is `NA`, because [opal_setup()]
#' calculates it, see [biology()]), the sex ratio 1, the growth
#' SDs (growth variability `"sd"`) the CVs times the curve's lengths at the
#' reference ages, and cessation growth starts at the cessation curve
#' closest to the von Bertalanffy curve of the inputs.
#'
#' **Starting values from the data.** `B0` is the spawning output of an
#' unfished population whose total biomass is 20 times the largest catch of
#' a model year (unfished numbers at age from natural mortality, weight and
#' spawning output at age from the biology rows). The multiple, 20, is
#' calibrated on the bundled models (it errs high: too low a B0 crashes the
#' start); catch in numbers is weighed at the unfished mean weight, which
#' also errs high.
#'
#' **Compositions.** Under the default preset every composition uses the
#' Dirichlet-multinomial, with one dispersion row per fleet and type
#' (`length_comp_theta`, `weight_comp_theta`; `init` 1, estimated), so the
#' data weigh themselves: a sample of size n counts as n (1 + theta) / (n +
#' theta). [opal_data_weights()] shows the weights after a fit. Each selectivity version
#' with a form starts from the pooled composition of the fleets that use
#' it (all fleets' when they have none): its mode and the lengths where it
#' is half the mode below and above give the logistic's 50% (lower half)
#' and 95% (mode) points, the double normal's peak and widths, and the
#' double Richards' 50% points. Catchability starts at the geometric mean of
#' the index (q is relative to the index's centred prediction, so this
#' matches the data's level in any units), with 0.2.0's bounds (0.001 to 10)
#' scaled by it. With `catchability_unit = "uncentred"` it starts at that level
#' over the unfished vulnerable stock (biomass for an index in weight, else
#' numbers) at the starting values, with bounds of 0.001 to 1000 times it. Rows
#' set this way have origin `"data"`.
#'
#' **Default priors.** Under the default preset, opal 0.2.0's prior types
#' and SDs ([get_priors()]), centred on the starting values (0.2.0 centres
#' selectivity on 0): `B0` lognormal with SD 1
#' (of the log), `catchability` lognormal 1.5 (5 with `catchability_unit =
#' "uncentred"`, because it is then also a prior on the size of the stock), `selectivity` the same prior
#' on each slot's estimation scale, in natural units (a location: normal, SD
#' twice the grid's SD; a width, offset or shape: lognormal, SD 2 of the log, 1
#' for the double normal's widths; a probability: logit-normal, SD 2),
#' growth lognormal (`growth_L1` 0.1, `growth_L2` 0.2, `growth_k` 0.3, ...),
#' composition dispersion (`length_comp_theta`, `weight_comp_theta`)
#' lognormal 2. A `B0` the catch rule cannot derive (no positive catch)
#' starts at 1 with no prior, and a message says so.
#' A prior applies on the parameter's estimation scale (a lognormal prior on
#' a log-transformed parameter is a normal prior on its log), with no
#' Jacobian, as in opal 0.2.0. Change them with [priors()], e.g.
#' `priors(cfg, "B0", prior = "none")`.
#'
#' **Phases.** `cfg$phases` is empty by default. When it has rows (one per
#' phase and element, with `free` `TRUE` or `FALSE`), it replaces the `phase`
#' column: it expresses an element held in a middle phase, which a first
#' free phase cannot.
#'
#' Edit the table directly (`cfg$parameters$estimate[i] <- TRUE`), or with
#' the verbs that write the same rows: [parameter_values()] (starting values,
#' bounds, estimation, phases), [priors()], [form()] and [vary()].
#' @name opal_config_parameters
#' @seealso [opal_config()], [opal_config_likelihood]
#' @examples
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg$parameters[, c("quantity", "parameter", "version", "index", "init",
#'                    "lower", "upper", "estimate")]
NULL
