# Two configurations of one stock for the tests of `min_age` (#360): `min_age = 0`, and one step
# with every age one step higher.

age0_data <- function(years = 2001:2004) engine_data(years = years, fleets = c("a", "b"))

# Lengths 30 and 80 at `ages`, so that a fish of age 0 has a length above 0.
age0_biology <- function(shift = 0, form = "von_bertalanffy", variability = "cv", dt = 1) {
  growth <- c(L1 = 30, L2 = 80, k = 0.3, A1 = 1 + shift, A2 = 5 + shift)
  at_age <- function(age, value) data.frame(age = age + shift, value = value)
  engine_biology(
    growth = if (form == "richards") c(growth, b = 0.6) else growth, growth_form = form,
    growth_variability = variability, n_age = 6 / dt,
    natural_mortality = at_age(c(0, 2, 5), c(0.8, 0.3, 0.2)),
    maturity = c(age_50 = 2 + shift, age_95 = 4 + shift),
    fecundity = at_age(c(0, 3.5), c(1, 4)), weight = at_age(c(0.5, 4), c(1, 6)))
}

# The configuration with the first class at `min_age`: 0 or `dt`. Ages are those of the model
# with `min_age = 0`, plus `min_age`. Fleet a has selectivity at age.
age0_config <- function(min_age, dt = 1, form = "von_bertalanffy", ..., bio = age0_biology(
                          min_age, form, dt = dt, ...)) {
  cfg <- engine_config(bio, age0_data(), dt = dt, min_age = min_age)
  engine_quiet(form(cfg, "selectivity_age", "a", form = "logistic"))
}

# Its inputs without the values that are ages themselves: the first ages and those of growth.
age0_inputs <- function(cfg) {
  e <- engine_quiet(.opal_engine_inputs(cfg))
  e$constants[c("A1", "A2", "growth_age_offset")] <- NULL
  e$options[c("first_age", "first_growth_age")] <- NULL
  e
}

age0_curves <- function(cfg) {
  e <- engine_quiet(.opal_engine_inputs(cfg))
  .opal_engine_curves(e$parameters, e)
}

age0_setup <- function(cfg) engine_quiet(opal_setup(cfg, engine = "event_walk"))

# A model of opal 0.2.0 with the first age `first`, in steps, made from the inputs of `cfg`, and
# its import.
engine_source <- function(cfg, first) {
  source <- setup_quiet(cfg)$inputs
  # 0.2.0 has no CV held outside the reference ages.
  source$data$growth_cv_hold <- NULL
  shift <- first - source$data$min_age
  source$data$min_age <- first
  source$data$age_a <- source$data$age_a + shift
  if (!is.null(source$data$k_mult_ages)) {
    source$data$k_mult_ages <- as.integer(source$data$k_mult_ages + shift)
  }
  source
}
engine_import <- function(cfg, first, source = engine_source(cfg, first)) {
  engine_quiet(opal_from_legacy(
    source$data, list(first_year = cfg$calendar$year[1], dt = .opal_setting(cfg, "dt")),
    source$parameters, source$map))
}
