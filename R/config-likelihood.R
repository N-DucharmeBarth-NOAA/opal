# The `likelihood` table (#240) ----------------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.10, 7.1 and 8.3. One row per data component
# and target: whether the target's data enter the likelihood, its weight
# (lambda) and, for compositions, the sample-size adjustments and options.
# Weights of priors are `prior_lambda` in the parameters table (DESIGN.md
# section 9).

# The distributions of compositions whose dispersion (theta) is a parameter.
.opal_dirichlet_distributions <- c("dirichlet", "dirichlet_multinomial")

# The components and, for each, the target kind, the allowed distributions
# and the default one (CONFIG-SPEC sections 5.10 and 7.1). "catch" is
# reserved for catch with error (not scheduled).
.opal_likelihood_components <- list(
  index = list(target = "index", distributions = "lognormal", default = "lognormal"),
  length_composition = list(target = "fleet",
                            distributions = c("multinomial", "dirichlet",
                                              "dirichlet_multinomial"),
                            default = "multinomial", parameters = "length_comp_theta"),
  weight_composition = list(target = "fleet",
                            distributions = c("multinomial", "dirichlet",
                                              "dirichlet_multinomial"),
                            default = "multinomial", parameters = "weight_comp_theta"),
  recruitment = list(target = NA_character_),
  initial_recruitment = list(target = NA_character_),
  prior = list(target = NA_character_),
  penalty = list(target = NA_character_),
  catch = list(target = "fleet"))

# Option values of the likelihood table's text columns (CONFIG-SPEC section
# 5.10), for opal_setup()'s checks (#243).
.opal_likelihood_options <- list(
  tails = c("accumulate", "truncate"),
  form = c("auto", "snapshot", "catch_weighted"),
  length_time = c("observation", "pulse"))

# Rows of the likelihood table: the given columns, the others at their
# defaults. Composition rows take the composition defaults (multinomial,
# var_adjust 1, no cap, add_to_comp 1e-8, the model grid's ends, accumulated
# tails, form "auto", lengths at the observation time); index rows the index
# distribution (lognormal); the scalar components only `use` and `lambda`.
.opal_likelihood_rows <- function(component, target = NA_character_, use = TRUE, lambda = 1,
                                  group = "all", origin = "default") {
  n <- length(target)
  spec <- .opal_likelihood_components[[component]]
  comp <- component %in% c("length_composition", "weight_composition")
  fill <- function(value, na) rep(if (comp) value else na, n)
  .opal_data_frame(list(
    component = rep(component, n), target = as.character(target), group = rep_len(group, n),
    use = rep_len(as.logical(use), n), lambda = rep_len(as.numeric(lambda), n),
    distribution = rep(spec$default %||% NA_character_, n),
    var_adjust = fill(1, NA_real_), n_cap = rep(NA_real_, n),
    add_to_comp = fill(1e-8, NA_real_), min_size = rep(NA_real_, n),
    max_size = rep(NA_real_, n), tails = fill("accumulate", NA_character_),
    form = fill("auto", NA_character_), length_time = fill("observation", NA_character_),
    origin = rep_len(origin, n)), n)
}

# Default rows from the data (CONFIG-SPEC section 5.10; opal_config()): one
# row per index series, one per fleet with length compositions and one per
# fleet with weight compositions (fleets in the order of `fleets`), and one
# each for the recruitment, initial-recruitment, prior and penalty terms;
# every row used, with weight 1, for partition group "all". `min_size` and `max_size` NA are the ends
# of the model's length (weight) grid, so the rows hold when the grid changes.
.opal_config_likelihood <- function(data) {
  comps <- data$compositions
  comp_fleets <- function(type) {
    used <- unique(comps$fleet[comps$type == type])
    data$fleets$fleet[data$fleets$fleet %in% used]
  }
  rows <- list(
    .opal_likelihood_rows("index", unique(data$indices$index)),
    .opal_likelihood_rows("length_composition", comp_fleets("length")),
    .opal_likelihood_rows("weight_composition", comp_fleets("weight")))
  for (component in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    rows[[length(rows) + 1L]] <- .opal_likelihood_rows(component)
  }
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

#' The likelihood table
#'
#' `cfg$likelihood` says how each data set enters the objective function:
#' one row per data component and target (an index series, or a fleet's
#' length or weight compositions), plus one row each for the recruitment,
#' initial-recruitment, prior and penalty terms. Weights of individual priors
#' are in the parameters table ([opal_config_parameters]).
#'
#' **Columns.** `component` (`"index"`, `"length_composition"`,
#' `"weight_composition"`, `"recruitment"`, `"initial_recruitment"`,
#' `"prior"` or `"penalty"`), `target` (the index or fleet; `NA` for the
#' scalar terms), `group` (the partition group whose data the row covers,
#' `"all"` unless the population is split by sex or area), `use` (`FALSE` leaves the target's data out), `lambda`
#' (the likelihood weight, `>= 0`), `distribution` (indices `"lognormal"`;
#' compositions `"multinomial"`, `"dirichlet"` or
#' `"dirichlet_multinomial"`), and for compositions: `var_adjust` and `n_cap`
#' (the effective sample size is `min(n, n_cap) / var_adjust`), `add_to_comp`
#' (a small constant added to proportions; on the predicted side of this engine
#' it is added to the predicted catch in `count_units` before normalising, so
#' its effect depends on that unit, #352, planned for stage 1b), `min_size` and `max_size` (the
#' lower edges of the first and last model bins kept; observed counts outside
#' them are pooled into those end bins), `tails` (the predicted proportions
#' outside them: `"accumulate"` adds them to the end bins, `"truncate"` drops
#' them and is only for data without fish outside; see
#' [weights()][weights.opal_config()]), `form` (`"auto"`, `"snapshot"` or `"catch_weighted"`) and
#' `length_time` (`"observation"` or `"pulse"`), and `origin` (who wrote
#' the row: `"default"`, `"data"`, `"preset"` or `"user"`; informational).
#'
#' **Defaults.** [opal_config()] writes one row per index series, one per
#' fleet with length compositions and one per fleet with weight compositions,
#' each used with weight 1 and for partition group `"all"`: indices lognormal; compositions multinomial with
#' `var_adjust` 1, no cap, `add_to_comp` 1e-8, `min_size` and `max_size` `NA`
#' (the ends of the model's grid), accumulated tails, form `"auto"` and
#' lengths at the observation time. The recruitment, initial-recruitment,
#' prior and penalty terms have weight 1.
#'
#' On the new engine (`opal_setup(engine = "event_walk")`) `distribution`,
#' `n_cap`, `add_to_comp` and `tails` can differ between fleets. The engine of
#' opal 0.2.0 takes one value of each per composition component.
#'
#' Edit the table directly (`cfg$likelihood$lambda[i] <- 0.5`), or with
#' [weights()][weights.opal_config()], which writes the same rows.
#' @name opal_config_likelihood
#' @seealso [opal_config()], [opal_config_parameters]
#' @examples
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg$likelihood[, c("component", "target", "use", "lambda", "distribution")]
NULL
