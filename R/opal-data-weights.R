# opal_data_weights(): what each data set weighs in a fit (#246) -------------------------
#
# A diagnostic for the default Dirichlet-multinomial weighting (project lead,
# 2026-12-15): per likelihood component and target, the weighted negative
# log-likelihood and its share of the objective, and for compositions the
# input and effective sample sizes and the dispersion. Reads the fit's
# report only (plain R after the fit); writes nothing.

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
#' @param fit A fitted model without random effects: the result of
#'   [opal_fit()]. A fit with random effects is an error (`weights_fit`):
#'   its objective is the Laplace marginal, not the sum of the terms.
#' @param cfg Optional: the [opal_config()] the fit was set up from, to name
#'   fleets and indices; otherwise they are named by their position
#'   (`"fleet_1"`, `"index_1"`).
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
  .opal_gate("opal_data_weights", list(fit))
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
  if (length(fit$random)) {
    # opt$par holds only the fixed effects and fn() is the Laplace marginal,
    # not the sum of the joint terms (review 4, S2).
    .opal_abort("weights_fit", sprintf(
      "opal_data_weights(): fits with random effects (%s) are not supported yet; the weights of the joint terms at the fitted random effects are not the Laplace objective.",
      paste(fit$random, collapse = ", ")))
  }
  par <- fit$fit$opt$par
  rt <- opal_rtmb(fit)
  rep <- rt$report(par)
  pars <- rt$env$parList(par)
  d <- .opal_data_of(fit)
  # The objective is the sum of the seven weighted terms (R/model.R;
  # invariant 6).
  weighted <- c("lp_prior_w", "lp_penalty_w", "lp_rec_w", "lp_init_rec_w", "lp_cpue_w",
                "lp_lf_w", "lp_wf_w")
  total <- sum(vapply(weighted, function(n) sum(as.numeric(rep[[n]] %||% 0)), numeric(1)))
  # Guard: a term added to the engine's objective and missing here would
  # make the shares wrong without notice.
  objective <- as.numeric(rt$fn(par))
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
  bound_of <- .opal_dispersion_bounds(fit, par)
  # Names: the adapter's own order of fleets and engine indices (an
  # import keeps its source's index numbering; an index with several
  # catchability versions is several engine indices), so the labels follow
  # the engine (Copilot C7 on PR 289).
  ctx <- if (!is.null(cfg)) tryCatch(.opal_adapter_context(cfg), error = function(e) NULL)
  fleets <- if (!is.null(ctx)) ctx$fleets else if (!is.null(cfg)) cfg$data$fleets$fleet
  split <- ctx$index_split
  fleet_name <- function(f) if (!is.null(fleets) && f <= length(fleets)) fleets[f] else
    paste0("fleet_", f)
  index_name <- function(i) {
    if (is.null(split) || i > nrow(split)) return(paste0("index_", i))
    several <- sum(split$index == split$index[i]) > 1L
    if (several) sprintf("%s (%s)", split$index[i], split$version[i]) else split$index[i]
  }
  row <- function(component, target, n_obs, nll, distribution = NA_character_,
                  input_n = NA_real_, effective_n = NA_real_, theta = NA_real_,
                  at_bound = NA, sd_log = NA_real_) {
    data.frame(component = component, target = target, n_obs = as.integer(n_obs), nll = nll,
               share = nll / total, distribution = distribution, input_n = input_n,
               effective_n = effective_n, theta = theta, theta_at_bound = at_bound,
               sd_log = sd_log, stringsAsFactors = FALSE)
  }
  out <- list()
  # Indices.
  # Only when the index likelihood is on (Copilot C8 on PR 289: with
  # cpue_switch 0 the report has a scalar 0 and no SDs).
  cd <- d$cpue_data
  if (!is.null(cd) && nrow(cd) && isTRUE(d$cpue_switch > 0) &&
      length(rep$lp_cpue_w) == nrow(cd) && length(rep$cpue_sigma) == nrow(cd)) {
    idx <- if (is.null(cd$index)) rep(1L, nrow(cd)) else cd$index
    for (i in sort(unique(idx))) {
      k <- idx == i
      out[[length(out) + 1L]] <- row("index", index_name(i), sum(k), sum(rep$lp_cpue_w[k]),
                                     "lognormal", sd_log = stats::median(rep$cpue_sigma[k]))
    }
  }
  # Compositions.
  for (type in c("lf", "wf")) {
    lp <- rep[[paste0("lp_", type, "_w")]]
    switch_ <- d[[paste0(type, "_switch")]]
    if (!length(lp) || is.null(switch_) || switch_ == 0) next
    # Per sample: its fleet and input n, from the per-fleet lists that every
    # prepared data list has (prep_lf_data(), prep_wf_data()). The
    # Dirichlet-multinomial uses the integer n.
    ff <- d[[paste0(type, "_fishery_f")]]
    nfi <- d[[paste0(type, "_n_fi")]]
    # The engine's fallback (opal_model()): the per-fleet lists from the
    # per-sample n and fleet (Copilot C9 on PR 289).
    if (is.null(nfi) && !is.null(d[[paste0(type, "_n")]]) && !is.null(d[[paste0(type, "_fishery")]])) {
      nfi <- split(d[[paste0(type, "_n")]], d[[paste0(type, "_fishery")]])
    }
    if (!length(ff) || length(nfi) != length(ff)) next
    fishery <- rep(ff, lengths(nfi))
    n <- as.numeric(unlist(nfi, use.names = FALSE))
    if (length(lp) != length(n)) next
    n_int <- d[[paste0(type, "_n_int_fi")]]
    n_int <- if (length(n_int) == length(ff)) as.numeric(unlist(n_int, use.names = FALSE)) else
      floor(n + 0.5)
    if (switch_ == 3L) n <- n_int
    # Samples the likelihood uses (likelihoods.R): fleets that are not
    # removals, with a positive n.
    removal <- d$removal_switch_f
    included <- (if (is.null(removal)) TRUE else removal[fishery] == 0) & n > 0
    tau <- pars[[paste0("log_", type, "_tau")]]
    distribution <- c("multinomial", "dirichlet", "dirichlet_multinomial")[switch_]
    component <- if (type == "lf") "length_composition" else "weight_composition"
    for (f in sort(unique(fishery))) {
      k <- fishery == f & included
      if (!any(k)) next
      theta <- if (switch_ > 1L && length(tau) >= f) exp(tau[f]) else NA_real_
      neff <- switch(distribution, multinomial = n[k], dirichlet = n[k] * theta + 1,
                     dirichlet_multinomial = n[k] * (1 + theta) / (n[k] + theta))
      out[[length(out) + 1L]] <- row(
        component, fleet_name(f), sum(k), sum(lp[k]), distribution,
        input_n = stats::median(n[k]), effective_n = stats::median(neff), theta = theta,
        at_bound = if (is.na(theta)) NA else bound_of(paste0("log_", type, "_tau"), f, log(theta)))
    }
  }
  terms <- c(recruitment = "lp_rec_w", initial_recruitment = "lp_init_rec_w",
             prior = "lp_prior_w", penalty = "lp_penalty_w")
  for (component in names(terms)) {
    value <- as.numeric(rep[[terms[[component]]]] %||% 0)
    out[[length(out) + 1L]] <- row(component, NA_character_, length(value), sum(value))
  }
  out <- do.call(rbind, out)
  row.names(out) <- NULL
  structure(out, class = c("opal_data_weights", "data.frame"), objective = total)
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
  cat(sprintf("Data weights (objective %s):\n", format(attr(x, "objective"), digits = 8)))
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
