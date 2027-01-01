# The model of helper-spec-301.R with length compositions, for the tests of get_composition_fit()
# and get_index_fit() (#311), and its expected compositions in plain R.

# Samples of fleet "a", a column of `count` for each of `years`, on bins `edges`.
fit_samples <- function(years, count, edges = seq(0, 120, by = 20), ...) {
  n <- length(edges) - 1L
  do.call(rbind, lapply(seq_along(years), function(j) data.frame(
    fleet = "a", type = "length", year = years[j], bin_lower = edges[-n - 1L],
    bin_upper = edges[-1L], count = as.matrix(count)[, min(j, NCOL(count))], ...)))
}

# The configuration of s301_config() with `samples`, under the likelihood `...` (arguments of
# weights()).
fit_config <- function(samples, ..., theta = NULL) {
  base <- s301_config(estimate = character())
  data <- opal_data(fleets = base$data$fleets, catch = base$data$catch,
                    indices = base$data$indices, compositions = samples)
  bio <- biology(
    natural_mortality = -log(c(0.8, 0.5, 0.6)), growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 3),
    growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.75, sigma_r = 0.6, n_age = 3)
  s301_quiet({
    cfg <- opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                       first_year = 2001, last_year = 2005)
    cfg <- form(cfg, "selectivity_age", form = "logistic")
    cfg <- parameter_values(cfg, "selectivity", slot = "a50", init = -20, estimate = FALSE)
    cfg <- parameter_values(cfg, "selectivity", slot = "a95_minus_a50", init = 0.5, estimate = FALSE)
    cfg <- parameter_values(cfg, "B0", init = 660, lower = 1, upper = 1e6, estimate = FALSE)
    cfg <- parameter_values(cfg, "catchability", init = 1, lower = 1e-4, upper = 1e4)
    cfg <- parameter_values(cfg, "recruitment_deviation", init = 0, estimate = FALSE)
    if (...length()) cfg <- weights(cfg, "length_composition", ...)
    if (!is.null(theta)) cfg <- parameter_values(cfg, "length_comp_theta", init = theta)
  })
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  cfg
}

# The expected proportions of fleet "a" in the bins `edges` in step `s`, without a constant: the
# fish at the start of the step, all of them selected, spread over lengths by a normal
# distribution on the grid from 0 to 120 cm.
fit_expected <- function(s, edges = seq(0, 120, by = 20)) {
  length <- 30 + 50 * (1 - exp(-0.3 * 0:2)) / (1 - exp(-0.3 * 2))
  p <- vapply(length, function(L) diff(pnorm(edges, L, 0.1 * L)), numeric(length(edges) - 1))
  y <- drop(p %*% s301_walk(cap = TRUE)$N[[s]])
  y / sum(y)
}

# The values of sample `k`.
fit_sample <- function(table, k) table[table$sample == k, ]

# A model of the legacy preset on both engines, whose fleet "a" has no catch in 2003 but a sample.
flat_models <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      d <- engine_data()
      d$catch <- d$catch[!(d$catch$fleet == "a" & d$catch$year == 2003), ]
      cfg <- engine_config(data = engine_quiet(opal_data(d)), preset = "legacy")
      kept <<- list(new = engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk"))),
                    old = engine_quiet(opal_build(opal_obj(opal_setup(cfg)))))
    }
    kept
  }
})
