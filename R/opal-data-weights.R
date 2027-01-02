# opal_data_weights(): what each data set weighs in a fit (#246) -------------------------
#
# A diagnostic for the default Dirichlet-multinomial weighting (project lead,
# 2026-12-15): per likelihood component and target, the weighted negative
# log-likelihood and its share of the objective, and for compositions the
# input and effective sample sizes and the dispersion. Plain R after the fit;
# writes nothing. The terms are those of R/objective-terms.R.

#' How much each data set weighs in a fit
#'
#' `opal_data_weights()` shows, for a fitted model, the contribution of each
#' likelihood component and each fleet or index to the objective, and for
#' compositions how much each sample counts. Use it to see what the
#' composition weighting does, in particular the Dirichlet-multinomial that
#' [opal_config()] uses by default, whose dispersion `theta` sets each
#' fleet's effective sample size.
#'
#' For each index series: the number of observations, the negative
#' log-likelihood and its share of the objective, and the median SD of log
#' index (the input `sd_log` with any extra SD). For each fleet's length and
#' weight compositions: the number of samples, the negative log-likelihood and
#' its share, the median input sample size `n` (after `var_adjust` and
#' `n_cap`), the median effective sample size, and `theta`:
#' * multinomial: effective n = n;
#' * Dirichlet-multinomial, `"dirichlet_multinomial"`, the saturating form
#'   (SS3 `CompError 2`; concentration `theta` times the predicted
#'   proportions): effective n = n (1 + theta) / (n + theta), at most
#'   `1 + theta`;
#' * Dirichlet (concentration n x theta x the predicted proportions):
#'   effective n = n x theta + 1.
#'
#' `theta_at_bound` is `TRUE` when log theta is at a bound of the fit (the
#' dispersion rows' `lower` and `upper`; 0.2.0's -9 and 9 by default):
#' at the upper bound the data are no more dispersed than the multinomial
#' (effective n is n), at the lower bound each sample counts as about one
#' fish. Only the samples the likelihood uses are counted (not those of a
#' fleet whose catch is a removal, nor those with no fish: under the
#' Dirichlet-multinomial, an integer n of 0), and `input_n` is the integer
#' n under the Dirichlet-multinomial, as it uses. Recruitment, initial
#' recruitment, prior and penalty terms are rows of their own. Every term is
#' weighted (its likelihood weight, `lambda`), and the shares are of the
#' objective, the sum of the weighted terms (invariant 6).
#'
#' With random effects, such as recruitment deviations, the terms are those of the joint objective at
#' the fitted random effects, and the shares are of their sum. The fit minimises another number, the
#' objective with the random effects integrated out, which is not a sum of terms; the printout gives
#' both. So compare the data sets of one fit with each other, not with those of a penalised fit.
#'
#' @param fit A fitted model: the result of [opal_fit()].
#' @param cfg Optional: the [opal_config()] the fit was set up from, to name
#'   fleets and indices; otherwise they are named by their position
#'   (`"fleet_1"`, `"index_1"`). A fit set up with `engine = "event_walk"` has
#'   its own configuration and needs none; there a `cfg` that is not the fit's
#'   is an error (`opal_config_mismatch`).
#' @return A data frame (class `opal_data_weights`) with columns
#'   `component`, `target`, `n_obs`, `nll`, `share`, `distribution`,
#'   `input_n`, `effective_n`, `theta`, `theta_at_bound` and `sd_log`;
#'   printed as a table.
#' @seealso [weights.opal_config()], [opal_config()]
#' @examples
#' \donttest{
#' inputs <- opaka_quickstart_inputs()
#' fit <- opal_fit(opal_obj(inputs$data, inputs$parameters, inputs$map))
#' opal_data_weights(fit)
#' }
#' @export
opal_data_weights <- function(fit, cfg = NULL) {
  .opal_refuse_point(fit)
  if (inherits(fit, "opal_fit") && !inherits(fit, "opal_obj")) {
    # A fit from opal_fit()'s legacy constructor (data, obj, opt) holds its
    # objective outside the object, so its report cannot be rebuilt from the
    # stored inputs alone (Copilot C6 on PR 289).
    .opal_abort("weights_fit", paste0(
      "opal_data_weights(): fits made with opal_fit(data, obj, opt) (the legacy constructor) ",
      "are not supported; fit the model with opal_fit(opal_obj(...))."))
  }
  if (!inherits(fit, "opal_obj") || !is.list(fit$fit) || is.null(fit$fit$opt$par)) {
    .opal_abort("weights_fit", "opal_data_weights(): `fit` must be a fitted model from opal_fit().")
  }
  if (.opal_is_v7(fit)) validate_opal_obj(fit)
  .opal_check_fit_config("opal_data_weights", cfg, fit, "weights_fit")
  par <- fit$fit$opt$par
  rt <- opal_rtmb(fit)
  weighed <- if (.opal_is_v7(fit)) .opal_weigh_v7(fit) else .opal_weigh_v6(fit, rt, cfg)
  # The objective is the sum of the seven weighted terms (invariant 6). With random effects that is
  # the joint objective at their fitted values; the one that is minimised integrates them out.
  total <- sum(vapply(weighed$terms, sum, numeric(1)))
  # Guard: a term added to the engine's objective and missing here would
  # make the shares wrong without notice.
  marginal <- as.numeric(rt$fn(par))
  joint <- .opal_obj_has_random(fit)
  objective <- if (joint) as.numeric(rt$env$f(.opal_weights_par(fit, rt))) else marginal
  if (!is.finite(total) || !is.finite(objective)) {
    .opal_abort("weights_fit", sprintf(
      "opal_data_weights(): the objective or its weighted terms are not finite at the fitted values (objective %s, terms %s).",
      format(objective), format(total)))
  }
  if (abs(total - objective) > 1e-8 * max(1, abs(objective))) {
    .opal_abort("weights_fit", sprintf(
      "opal_data_weights(): the weighted terms sum to %s, not the objective %s; the diagnostic does not know every term of this model.",
      format(total, digits = 10), format(objective, digits = 10)))
  }
  out <- .opal_weights_table(weighed, total, .opal_dispersion_bounds(fit, par))
  structure(out, class = c("opal_data_weights", "data.frame"), objective = total,
            marginal = if (joint) marginal)
}

# The vector at which the terms are taken, as the tape `rt` has it: the estimates, with random effects
# also their fitted values.
.opal_weights_par <- function(fit, rt) {
  if (.opal_obj_has_random(fit)) fit$fit$last_par_best else fit$fit$opt$par
}

# The rows of opal_data_weights() from what .opal_weigh_v6() and .opal_weigh_v7() return, a list
# of
# * `terms`: the values of each term of .opal_objective_terms;
# * `index`: a row per observation, its `target`, `nll` and `sd_log`;
# * `compositions`: a row per sample, its `component`, `target`, `nll`, size `n`,
#   `distribution`, and the element `dispersion` and value `theta` of its dispersion (NA for a
#   distribution without one).
# Series and fleets are in the order of the rows.
.opal_weights_table <- function(weighed, total, bound_of) {
  row <- function(component, target, n_obs, nll, distribution = NA_character_,
                  input_n = NA_real_, effective_n = NA_real_, theta = NA_real_,
                  at_bound = NA, sd_log = NA_real_) {
    data.frame(component = component, target = target, n_obs = as.integer(n_obs), nll = nll,
               share = nll / total, distribution = distribution, input_n = input_n,
               effective_n = effective_n, theta = theta, theta_at_bound = at_bound,
               sd_log = sd_log, stringsAsFactors = FALSE)
  }
  out <- list()
  index <- weighed$index
  for (target in unique(index$target)) {
    i <- index[index$target == target, ]
    out[[length(out) + 1L]] <- row("index", target, nrow(i), sum(i$nll), "lognormal",
                                   sd_log = stats::median(i$sd_log))
  }
  samples <- weighed$compositions
  dispersions <- c(length_composition = .opal_engine_name("length_comp_theta"),
                   weight_composition = .opal_engine_name("weight_comp_theta"))
  id <- .opal_key(samples$component, samples$target)
  for (k in unique(id)) {
    s <- samples[id == k, ]
    theta <- s$theta[1L]
    effective_n <- switch(s$distribution[1L], multinomial = s$n, dirichlet = s$n * theta + 1,
                          dirichlet_multinomial = s$n * (1 + theta) / (s$n + theta))
    out[[length(out) + 1L]] <- row(
      s$component[1L], s$target[1L], nrow(s), sum(s$nll), s$distribution[1L],
      input_n = stats::median(s$n), effective_n = stats::median(effective_n), theta = theta,
      at_bound = if (is.na(theta)) NA else
        bound_of(dispersions[[s$component[1L]]], s$dispersion[1L], log(theta)))
  }
  for (component in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    value <- weighed$terms[[component]]
    out[[length(out) + 1L]] <- row(component, NA_character_, length(value), sum(value))
  }
  out <- do.call(rbind, out)
  row.names(out) <- NULL
  out
}

# A series with several versions of catchability is several indices, named with the version.
.opal_index_label <- function(index, version, several) {
  ifelse(several, sprintf("%s (%s)", index, version), index)
}

# The parts of the objective of a fit of the new engine, by the names of its configuration.
.opal_weigh_v7 <- function(fit) {
  inputs <- .opal_object_inputs(fit)
  cfg <- fit[["config"]]
  parameters <- fit$fit$parameters
  pass <- .opal_numeric_pass(parameters, inputs)
  i <- inputs$index_records
  used <- unique(i[c("index", "catchability")])
  index <- if (nrow(i)) {
    data.frame(target = .opal_index_label(i$index, inputs$versions$name[i$catchability],
                                          i$index %in% used$index[duplicated(used$index)]),
               nll = .opal_index_terms(inputs$index_obs, pass$vulnerable, parameters, inputs,
                                       pass$vulnerable_unfished),
               sd_log = .opal_index_expected(pass$vulnerable, parameters, inputs,
                                             pass$vulnerable_unfished)$sd,
               lambda = i$lambda)
  }
  # As the configuration lists its series and fleets; the versions of a series by time.
  index <- index[order(match(i$index, unique(cfg$data$indices$index))), ]
  r <- inputs$composition_records
  theta <- .opal_composition_theta(r, parameters)
  compositions <- if (nrow(r)) {
    data.frame(component = r$component, target = r$fleet,
               nll = .opal_composition_terms(inputs$comp_obs, pass, parameters, inputs), n = r$n,
               distribution = r$distribution, dispersion = r$dispersion,
               theta = vapply(theta, function(x) x %||% NA_real_, 1), lambda = r$lambda)
  }
  compositions <- compositions[order(r$component, match(r$fleet, cfg$data$fleets$fleet)), ]
  list(terms = as.list(pass$objective_terms), index = index, compositions = compositions)
}

# Those of a fit of 0.2.0's engine from its runtime `rt`. Its data have numbers for fleets and
# indices; `cfg` names them.
.opal_weigh_v6 <- function(fit, rt, cfg) {
  par <- .opal_weights_par(fit, rt)
  report <- rt$report(par)
  parameters <- if (.opal_obj_has_random(fit)) rt$env$parList(par = par) else rt$env$parList(par)
  d <- .opal_data_of(fit)
  # Names: the adapter's own order of fleets and engine indices (an
  # import keeps its source's index numbering; an index with several
  # catchability versions is several engine indices), so the labels follow
  # the engine (Copilot C7 on PR 289).
  ctx <- if (!is.null(cfg)) tryCatch(.opal_adapter_context(cfg), error = function(e) NULL)
  fleets <- if (!is.null(ctx)) ctx$fleets else if (!is.null(cfg)) cfg$data$fleets$fleet
  fleet_name <- function(f) {
    ifelse(f <= length(fleets), as.character(fleets)[f], paste0("fleet_", f))
  }
  split <- ctx$index_split
  index_name <- function(i) {
    several <- split$index %in% split$index[duplicated(split$index)]
    label <- .opal_index_label(split$index, split$version, several)
    ifelse(i <= length(label), as.character(label)[i], paste0("index_", i))
  }
  # Only when the index likelihood is on (Copilot C8 on PR 289: with
  # cpue_switch 0 the report has a scalar 0 and no SDs).
  index <- .opal_index_data_v6(d)
  n <- nrow(index)
  index <- if (n && length(report$lp_cpue_w) == n && length(report$cpue_sigma) == n) {
    data.frame(target = index_name(index$index), nll = report$lp_cpue_w,
               sd_log = report$cpue_sigma)[order(index$index), ]
  }
  compositions <- lapply(c(length_composition = "lf", weight_composition = "wf"), function(type) {
    s <- .opal_samples_v6(d, type)
    nll <- report[[paste0("lp_", type, "_w")]]
    if (is.null(s) || length(nll) != nrow(s$samples)) return(NULL)
    tau <- parameters[[paste0("log_", type, "_tau")]]
    fishery <- s$samples$fishery
    theta <- if (s$distribution == "multinomial") rep(NA_real_, length(fishery)) else
      exp(tau[fishery])
    data.frame(component = paste0(c(lf = "length", wf = "weight")[[type]], "_composition"),
               target = fleet_name(fishery), nll = nll, n = s$samples$n,
               distribution = s$distribution, dispersion = fishery,
               theta = theta)[order(fishery), ][s$samples$included[order(fishery)], ]
  })
  list(terms = lapply(.opal_objective_terms, function(name) as.numeric(report[[name]] %||% 0)),
       index = index, compositions = do.call(rbind, unname(compositions)))
}

# A function(name, f, value) telling whether element f of the 0.2.0 vector
# `name` (log_lf_tau, log_wf_tau) is at a bound of the fit, within 1e-6.
# The element's active position: the map's level k for f (f itself
# without a map), the k-th element named `name` in `par` (opt$par order,
# the order of fit$bounds; a name carries "[k]" only when there are
# several, so names are not looked up). A fixed element is at no bound.
.opal_dispersion_bounds <- function(fit, par) {
  lower <- as.numeric(fit$bounds$lower)
  upper <- as.numeric(fit$bounds$upper)
  function(name, f, value) {
    m <- fit$map[[name]]
    k <- if (is.null(m)) f else as.integer(m)[f]
    if (is.na(k)) return(FALSE)
    pos <- which(names(par) == name)[k]
    if (is.na(pos)) return(FALSE)
    lo <- if (length(lower) >= pos && !is.na(lower[pos])) lower[pos] else -Inf
    hi <- if (length(upper) >= pos && !is.na(upper[pos])) upper[pos] else Inf
    value <= lo + 1e-6 || value >= hi - 1e-6
  }
}

#' @export
print.opal_data_weights <- function(x, digits = 3, ...) {
  # A column subset keeps the class but not the columns: print it plainly.
  columns <- c("component", "target", "nll", "share", "distribution", "input_n",
               "effective_n", "theta", "theta_at_bound", "sd_log")
  if (!all(columns %in% names(x)) || is.null(attr(x, "objective"))) {
    print(as.data.frame(unclass(x), stringsAsFactors = FALSE), ...)
    return(invisible(x))
  }
  marginal <- attr(x, "marginal")
  value <- format(attr(x, "objective"), digits = 8)
  cat(if (is.null(marginal)) sprintf("Data weights (objective %s):\n", value) else sprintf(paste0(
    "Data weights, as shares of the joint objective at the fitted random effects (%s).\n",
    "The fit minimises the objective with the random effects integrated out (%s).\n"),
    value, format(marginal, digits = 8)))
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  attr(y, "objective") <- NULL
  y$share <- sprintf("%.1f%%", 100 * y$share)
  for (column in c("nll", "input_n", "effective_n", "theta", "sd_log")) {
    y[[column]] <- ifelse(is.na(y[[column]]), "", format(signif(y[[column]], digits)))
  }
  y$theta_at_bound <- ifelse(is.na(y$theta_at_bound), "", ifelse(y$theta_at_bound, "AT BOUND", ""))
  y$target[is.na(y$target)] <- ""
  y$distribution[is.na(y$distribution)] <- ""
  print(y, row.names = FALSE, right = FALSE)
  if (any(x$theta_at_bound %in% TRUE)) {
    cat("theta at a bound: the data of that fleet are no more (or far more) dispersed than the distribution allows.\n")
  }
  invisible(x)
}
