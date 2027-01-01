# Models for the tests of the deviation map (#361): test-deviation-map.R.

# Five years in quarters with recruitment deviations and three estimated initial ages; `edit`
# changes the configuration. Preset "legacy" has the density of opal 0.2.0.
deviation_config <- function(edit = identity, preset = "default", years = FALSE) {
  cfg <- engine_config(engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5),
                                      n_age = 8), engine_data(month = 8L), dt = 0.25)
  cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- preset
  engine_quiet({
    cfg <- parameter_values(cfg, "B0", init = 1e5)
    if (years) cfg <- recruitment(cfg, deviations = "per_year")
    edit(cfg)
  })
}

# The rows `index` of a parameter as one estimate: a direct edit of the table.
deviation_share <- function(cfg, index, label = "tie", parameter = "recruitment_deviation") {
  k <- cfg$parameters$parameter == parameter & cfg$parameters$index %in% index
  cfg$parameters$share[k] <- label
  cfg
}
deviation_rows <- function(cfg, parameter = "recruitment_deviation") {
  which(cfg$parameters$parameter == parameter)
}

# The seven terms of the engine at the values of `p` that are named in `...`.
deviation_terms <- function(e, ...) {
  unlist(.opal_engine_terms(utils::modifyList(e$parameters, list(...)), e))
}
deviation_density <- function(x, sd) -sum(stats::dnorm(x, 0, sd, log = TRUE))

# Edits of deviation_config() for the tests of the bias adjustment: weights and several together.
weight <- function(lambda, component = "recruitment") {
  function(cfg) weights(cfg, component, lambda = lambda)
}
both_edits <- function(...) function(cfg) Reduce(function(cfg, f) f(cfg), list(...), cfg)

deviation_inputs <- function(...) engine_quiet(.opal_engine_inputs(deviation_config(...)))

# Steps 18 to 20 share an estimate, step 2 is fixed at 0.7, step 3 at 0.
tied_end <- function(cfg) {
  cfg <- parameter_values(cfg, "recruitment_deviation", index = 2, init = 0.7, estimate = FALSE)
  cfg <- parameter_values(cfg, "recruitment_deviation", index = 3, init = 0, estimate = FALSE)
  deviation_share(cfg, 18:20)
}
