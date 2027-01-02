# The fit to the data: observed and expected values (#311) ------------------------------
#
# dev/ENGINE-SPEC.md R63. For an object of the new engine: the tables of what the likelihoods
# compare, which plot_composition() and plot_cpue() read. Every number comes from the engine's
# inputs and from the functions of the objective (.opal_composition_expected(),
# .opal_index_expected()); nothing of a likelihood is written a second time here, but for the
# variances of the proportions, which no density needs.

#' Observed and expected compositions and indices of a model
#'
#' The fit to the data as tables: what the model expects beside what was observed, as the
#' likelihood compares them, with their uncertainty and their weight. [plot_composition()] and
#' [plot_cpue()] draw these tables.
#'
#' The values are those at the fit or, for an object that is not fitted, at its starting
#' values.
#'
#' Both tables have every observation that the model reads. Observations with a likelihood
#' weight (`lambda`) of 0 do not change the fit and are in the tables too, so that a model can
#' be compared with data that it was not fitted to. Left out are data with `use = FALSE` in the
#' table `likelihood`, data outside the model years, and samples without fish inside their size
#' range.
#'
#' **Compositions.** `observed` and `expected` are proportions that sum to 1 over the bins of a
#' sample. Both are as in the likelihood: fish outside the size range (`min_size`, `max_size`)
#' are in the end bins or left out, by the setting `tails`, and the constant `add_to_comp` is
#' where the likelihood has it (see [weights.opal_config()]). `n` is the sample size after `n_cap` and
#' `var_adjust`. `sd` is the standard deviation that the likelihood gives to an observed
#' proportion, with p the expected one: the root of `p (1 - p) / (n * lambda)` for the
#' multinomial, of `p (1 - p) / n * (n + theta) / (1 + theta)` for the Dirichlet-multinomial, and
#' of `p (1 - p) / (n * theta + 1)` for the Dirichlet. It leaves out that `add_to_comp` narrows
#' the scatter, which matters for a constant of about 0.01 or more. With an effective sample size
#' (`n * lambda`) below one fish `sd` can be above 1: it is then the weight of the sample in the likelihood, not a
#' spread that proportions can have.
#'
#' In a model imported from opal 0.2.0 (the legacy preset) a sample in a step without catch of its
#' fleet is compared with equal proportions in all bins, whatever the estimates are: it does not
#' inform the fit. The column `flat` marks these samples. [opal_setup()] names them in a warning.
#'
#' **Indices.** `observed` and `expected` are on the scale of the data. The index is lognormal
#' and `expected` is its median, without a correction to the mean. `sd_log_total` is the
#' standard deviation of the log of an observation in the likelihood: `sd_log` of the data and
#' the extra standard deviation of the index together, `sqrt((sd_log^2 + extra^2) / lambda)`.
#'
#' **Standard deviations** are those of the observations, as `simulate()` would draw them, and do
#' not hold the uncertainty of the estimates. A weight `lambda` of an index or a multinomial
#' sample is the same as more or fewer data, and is in them; a weight of 0 counts as 1 there. The
#' two Dirichlet likelihoods have no distribution with another weight than 1, so with one `sd` is
#' `NA`.
#'
#' @param x An [opal_obj()] of the new engine, made with
#'   `opal_obj(opal_setup(cfg, engine = "event_walk"))`.
#' @return A data frame. Both tables begin with the time of the observation: `year` (model
#'   year), `step` and `t`, in calendar years, as the table `timing` of the configuration has
#'   it. Then follows which fish it covers: `partition` (`"all"`, or the name of the part),
#'   `sex`, `area` and `morph`, `NA` where the model is not split or the observation covers
#'   more than one. The other columns are
#'
#'   * for `get_composition_fit()`, with one row for each sample and bin, samples in order of
#'     time: `type` (`"length"` or `"weight"`), `fleet`, `sample` (its number), `bin_lower` and
#'     `bin_upper`, `units` (of the bins), `observed`, `expected`, `sd`, `n`, `theta` (the
#'     dispersion, `NA` for the multinomial), `distribution`, `lambda` and `flat`. An end bin that holds the fish
#'     outside the size range reaches to the last bin that the sample has on that side;
#'   * for `get_index_fit()`, with one row for each observation: `index`, `fleet`, `row` (of
#'     `x$config$data$indices`), `observed`, `expected`, `sd_log`, `sd_log_total` and `lambda`.
#'
#'   A model without such data gives a table without rows.
#' @seealso [get_mean_size_fit()] and [plot_mean_size()] for the mean size of each sample;
#'   [plot_composition()], [plot_cpue()], [opal_data_weights()]
#' @family assessment diagnostics
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' x <- opal_obj(opal_setup(cfg, engine = "event_walk"))
#' \donttest{
#' x <- opal_fit(x, newton_steps = 5)
#' head(get_index_fit(x))
#'
#' # The mean length of each sample, observed and expected: of the bins that the likelihood
#' # compares, not of `bin_lower` and `bin_upper`, which reach further at the ends.
#' head(get_mean_size_fit(x))
#' }
#' @name data_fit
NULL

#' @rdname data_fit
#' @export
get_composition_fit <- function(x) {
  .opal_check_new_object(x, "get_composition_fit")
  # Stops where the model has no finite start, or the stored fit is not that of the object.
  opal_rtmb(x)
  .opal_composition_fit(x)
}

#' @rdname data_fit
#' @export
get_index_fit <- function(x) {
  .opal_check_new_object(x, "get_index_fit")
  opal_rtmb(x)
  .opal_index_fit(x)
}

# Stops unless `x` is an object of the new engine.
.opal_check_new_object <- function(x, fn) {
  .opal_refuse_point(x)
  if (inherits(x, "opal_obj") && .opal_is_v7(x)) return(invisible())
  .opal_abort("new_engine_only", paste0(
    fn, "(): `x` must be an object of the new engine, made with ",
    "opal_obj(opal_setup(cfg, engine = \"event_walk\")).", if (inherits(x, "opal_obj")) paste0(
      " This one is of the engine of opal 0.2.0: opal_report(x) has its values, and the ",
      "plots, such as plot_composition(x) and plot_biomass_spawning(x), draw them.")))
}

# The tables of an object that has been checked; `pass` is its numeric pass.
.opal_composition_fit <- function(x, pass = .opal_object_pass(x)) {
  cfg <- x[["config"]]
  inputs <- .opal_object_inputs(x)
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  r <- inputs$composition_records
  bins <- r$obs_end - r$obs_start + 1L
  of <- rep(seq_len(nrow(r)), bins)
  p <- lapply(.opal_composition_expected(r, pass, inputs), `[[`, "p")
  theta <- vapply(.opal_composition_theta(r, parameters), function(v) v %||% NA_real_, 1)
  # Counts, or proportions for the Dirichlet: both divided by their sum.
  observed <- lapply(seq_len(nrow(r)), function(i) {
    obs <- inputs$comp_obs[r$obs_start[i]:r$obs_end[i]]
    obs / sum(obs)
  })
  edges <- .opal_sample_edges(cfg, inputs, r)
  when <- .opal_observed_when(cfg, inputs, "composition", r$fleet, r)
  units <- c(length = .opal_setting(cfg, "length_units") %||% NA_character_,
             weight = .opal_setting(cfg, "mass_units") %||% NA_character_)[r$type]
  p <- as.numeric(unlist(p))
  .opal_data_frame(c(
    lapply(c(when, .opal_covered_partitions(r$partition_set, inputs)), `[`, of),
    list(type = r$type[of], fleet = r$fleet[of], sample = of,
         bin_lower = as.numeric(unlist(lapply(edges, `[[`, "lower"))),
         bin_upper = as.numeric(unlist(lapply(edges, `[[`, "upper"))), units = unname(units)[of],
         observed = as.numeric(unlist(observed)), expected = p,
         sd = .opal_proportion_sd(p, r$n[of], theta[of], r$distribution[of], r$lambda[of]),
         n = r$n[of], theta = theta[of], distribution = r$distribution[of],
         lambda = r$lambda[of], flat = .opal_flat_samples(inputs)[of])), length(of))
}

.opal_index_fit <- function(x, pass = .opal_object_pass(x)) {
  cfg <- x[["config"]]
  inputs <- .opal_object_inputs(x)
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  r <- inputs$index_records
  n <- nrow(r)
  data <- cfg$data$indices[r$row, , drop = FALSE]
  expected <- if (n) .opal_index_expected(pass$vulnerable, parameters, inputs,
                                                pass$vulnerable_unfished) else
    list(mean = numeric(), sd = numeric())
  when <- .opal_observed_when(cfg, inputs, "index", r$index, data)
  # An index sees all the fish that its fleet selects.
  all <- .opal_covered_partitions(rep(1L, n), list(
    partitions = inputs$partitions, partition_sets = list(inputs$partitions$partition)))
  .opal_data_frame(c(when, all, list(
    index = r$index, fleet = data$fleet, row = r$row, observed = exp(inputs$index_obs[r$obs]),
    expected = exp(expected$mean), sd_log = r$sd_log, sd_log_total = .opal_index_sd(expected$sd, r$lambda),
    lambda = r$lambda)), n)
}

# The SD of an observed proportion by its likelihood, `p` expected.
.opal_proportion_sd <- function(p, n, theta, distribution, lambda = 1) {
  sqrt(p * (1 - p) * .opal_sampling_factor(n, theta, distribution, lambda))
}

# What the likelihood of each sample multiplies `p (1 - p)` with for the variance of a proportion,
# and the variance of size for that of a mean: 1 / n for the multinomial. Its inverse is the
# effective sample size. Weights as simulate() draws the data (ENGINE-SPEC section 6): lambda
# times as many fish for the multinomial, and 1 for a lambda of 0. NA for the Dirichlet kinds
# with another weight, which is no distribution.
.opal_sampling_factor <- function(n, theta, distribution, lambda = 1) {
  lambda <- .opal_drawn_lambda(rep_len(lambda, length(n)))
  factor <- ifelse(distribution == "multinomial", 1 / (n * lambda),
                   ifelse(distribution == "dirichlet", 1 / (n * theta + 1),
                          (n + theta) / (n * (1 + theta))))
  replace(factor, distribution != "multinomial" & lambda != 1, NA)
}

# The SD of the log of an index observation with the weight `lambda`.
.opal_index_sd <- function(sd, lambda) sd / sqrt(.opal_drawn_lambda(lambda))

# Whether each composition record is compared with equal proportions: no event adds to its
# expected numbers (R18, legacy preset).
.opal_flat_samples <- function(inputs) {
  a <- inputs$accumulators
  is.na(a$open[match(inputs$composition_records$accumulator, a$accumulator)])
}

# When observations are: the model year, the step, and the calendar time by the table `timing`.
# `target` and the calendar columns of `data` are their key in it.
.opal_observed_when <- function(cfg, inputs, process, target, data) {
  timing <- cfg$timing[cfg$timing$process == process, , drop = FALSE]
  row <- match(.opal_engine_time_key(target, data), .opal_engine_time_key(timing$target, timing))
  k <- match(timing$step[row], inputs$steps$step)
  list(year = inputs$steps$year[k], step = inputs$steps$step[k],
       t = inputs$steps$t_start[k] + timing$fraction[row] * inputs$steps$dt[k])
}

# The partition columns (R61) of observations of the partitions `inputs$partition_sets[set]`:
# "all", the one partition, or for several of them what they have in common, e.g. "female".
.opal_covered_partitions <- function(set, inputs) {
  p <- inputs$partitions
  split <- c("sex", "area", "morph")
  of_set <- lapply(inputs$partition_sets, function(members) {
    shared <- vapply(split, function(column) {
      value <- unique(p[[column]][members])
      if (length(value) == 1L) as.character(value) else NA_character_
    }, "")
    name <- if (length(members) == nrow(p)) "all" else if (length(members) == 1L) p$name[members] else
      paste(shared[!is.na(shared)], collapse = "_")
    c(partition = name, shared)
  })
  lapply(stats::setNames(nm = c("partition", split)), function(column) {
    unname(vapply(of_set, `[[`, "", column))[set]
  })
}

# The `lower` and `upper` edges of the bins of each of `records`. Where the fish outside the size
# range are in the end bins, these reach to the end of the sample's own bins.
.opal_sample_edges <- function(cfg, inputs, records) {
  d <- cfg$data$compositions
  key <- function(x) .opal_key(x$fleet, x$type, x$year, x$month, x$season, x$sex)
  rows <- split(seq_len(nrow(d)), factor(key(d), unique(key(records))))
  model_units <- c(length = .opal_setting(cfg, "length_units"),
                   weight = .opal_setting(cfg, "mass_units"))
  lapply(seq_len(nrow(records)), function(i) {
    scheme <- inputs$schemes[[records$scheme[i]]]
    edges <- scheme$edges
    if (scheme$tails != "truncate") {
      b <- rows[[key(records[i, ])]]
      own <- range(d$bin_lower[b], d$bin_upper[b])
      units <- d$bin_units[b[1L]] %||% NA
      if (!is.na(units)) own <- .opal_unit_convert(own, units, model_units[[scheme$type]])
      tol <- 1e-6 * min(diff(edges))
      if (own[1L] < edges[1L] - tol) edges[1L] <- own[1L]
      if (own[2L] > edges[length(edges)] + tol) edges[length(edges)] <- own[2L]
    }
    list(lower = edges[-length(edges)], upper = edges[-1L])
  })
}
