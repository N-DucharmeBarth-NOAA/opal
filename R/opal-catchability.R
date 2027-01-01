# Catchability after a fit, centred and uncentred (#285) ----------------------------
#
# dev/CONFIG-SPEC.md section 5.12. opal 0.2.0's engine centres each index's
# log predictions (get_cpue_like()):
#
#   log pred_i = log(adjust_i) + omega * log(sum_n_i) - centre + log_cpue_q,
#   centre     = log(mean_i(adjust_i * sum_n_i^omega)) over the index's rows,
#
# so the fitted log_cpue_q is the centred q, and the uncentred q (the index's
# prediction is q times its vulnerable quantity) is log_cpue_q - centre. The
# centre is computed here from the fit's report, with no engine change.

#' Catchability of a fitted model
#'
#' `opal_catchability()` returns each index's catchability at the fit, both
#' as the engine estimates it and as the uncentred q.
#'
#' The engine of opal 0.2.0, and the new one with the setting
#' `catchability_unit = "centred"`, centre the log predictions of each index: the predicted
#' index is `exp(log_cpue_q)` times the vulnerable quantity relative to its
#' mean over the index's rows, so the estimated `log_cpue_q` is the centred
#' q. The uncentred q is the factor between the vulnerable quantity
#' (biomass for an index in weight, numbers otherwise, raised to the
#' hyperstability exponent and multiplied by the creep multiplier) and the
#' predicted index: `log q = log_cpue_q - centre`, where `centre` is the log
#' of the mean of those vulnerable quantities over the index's rows. The
#' centre is computed at the estimates of the fit, so the
#' model is evaluated once and not changed. With
#' `catchability_unit = "uncentred"` (see [setting()]) the engine estimates
#' `log q` itself, and `log_q_centred` is `log q + centre`. Its standard error
#' in [opal_estimates()] is then larger, because it holds that of the size of the
#' stock. For the same reason a q at one of its bounds ([opal_check()]) can mean a wrong B0,
#' and a profile over it ([opal_profile()]) lets B0 follow.
#'
#' With hyperstability other than 1, `q` of the new engine is the index over the vulnerable stock
#' when that is unfished, `"centred"` or not (see [opal_config()]); that of a fit of the engine of
#' opal 0.2.0 is the index over the vulnerable stock raised to the exponent.
#'
#' @param x A fitted [opal_obj()] (see [opal_fit()]).
#' @return A data frame with one row per index: `index` (the index number of
#'   `cpue_data$index`), `fishery` (the fleet of its first row), `rows` (its
#'   number of rows), `log_q_centred` (the centred `log q`), `centre`
#'   and `q` (the uncentred q, `exp(log_q_centred - centre)`, in index units
#'   per unit of vulnerable biomass or numbers). A model built from a
#'   configuration (`opal_obj(opal_setup(cfg))`) also has `index_name` (with the
#'   catchability version where an index is split) and `fishery_name` (the
#'   fleet's label).
#' @details Errors are conditions of class `opal_catchability_argument`
#'   (not a fitted `opal_obj`) and `opal_catchability_no_index` (the model
#'   has no index rows).
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' opal_catchability(assessment)
#' @export
opal_catchability <- function(x) {
  if (!inherits(x, "opal_obj")) {
    .opal_abort("catchability_argument",
                "opal_catchability(): `x` must be a fitted opal_obj (see opal_fit()).")
  }
  if (!is.list(x$fit) || is.null(x$fit$parameters)) {
    .opal_abort("catchability_argument",
                "opal_catchability(): `x` has no fit; fit it first with opal_fit().")
  }
  if (.opal_is_v7(x)) return(.opal_catchability_v7(x))
  cpue <- .opal_data_of(x)$cpue_data
  if (!is.data.frame(cpue) || !nrow(cpue)) {
    .opal_abort("catchability_no_index",
                "opal_catchability(): the model has no index rows (`cpue_data` is empty).")
  }
  out <- .opal_catchability_table(.opal_data_of(x), x$fit$parameters, opal_report(x))
  named <- .opal_diagnostic_names(x)
  if (!is.null(named)) {
    out$index_name <- named$index[out$index]
    out$fishery_name <- named$fleet_labels[out$fishery]
  }
  out
}

# opal_catchability() of a fit of the new engine: the same columns under both values of
# `catchability_unit`. The indices are numbered as the configuration lists them, the versions of
# one by time, as those of 0.2.0's engine.
.opal_catchability_v7 <- function(x) {
  if (!nrow(x[["engine_inputs"]]$index_records)) {
    .opal_abort("catchability_no_index",
                "opal_catchability(): the model has no index observations.")
  }
  q <- .opal_fit_centres(x)
  cfg <- x[["config"]]
  q <- q[order(match(q$index, unique(cfg$data$indices$index))), , drop = FALSE]
  fleets <- as.character(cfg$data$fleets$fleet)
  fishery <- match(cfg$data$indices$fleet[match(q$index, cfg$data$indices$index)], fleets)
  data.frame(index = seq_len(nrow(q)), fishery = fishery, rows = q$rows,
             log_q_centred = q$log_q_centred, centre = q$centre,
             q = exp(q$log_q_centred - q$centre),
             index_name = .opal_index_label(q$index, q$version,
                                            q$index %in% q$index[duplicated(q$index)]),
             fishery_name = .opal_plot_fleet_labels(cfg$data$fleets, fleets)[fishery])
}

# The centres of a fit of the new engine (.opal_catchability_centres()) with its
# `log_q_centred`.
.opal_fit_centres <- function(x) {
  # Stops where the stored fit is not that of the object, as for opal_report().
  opal_rtmb(x)
  inputs <- .opal_object_inputs(x)
  parameters <- x$fit$parameters
  q <- .opal_catchability_centres(parameters, inputs)
  log_q <- parameters$log_cpue_q[q$position]
  centred <- .opal_fit_catchability_unit(x) == "centred"
  q$log_q_centred <- if (centred) log_q else log_q + q$centre
  q
}

# The table of opal_catchability() from the data list, the fitted parameter
# list and a report at those parameters (number_ysa, sel_fya,
# weight_fya_mod).
.opal_catchability_table <- function(data, parameters, report) {
  cpue <- data$cpue_data
  index <- if ("index" %in% names(cpue)) as.integer(cpue$index) else rep(1L, nrow(cpue))
  # The number of indices and the recycling of per-index values as
  # get_cpue_like() does them.
  n_index <- max(c(index, data$n_index, length(parameters$log_cpue_q),
                   length(parameters$log_cpue_tau), length(parameters$log_cpue_omega),
                   length(parameters$cpue_creep), 1L))
  per_index <- function(v, default) rep_len(as.numeric(v %||% default), n_index)
  log_q <- per_index(parameters$log_cpue_q, 0)
  omega <- exp(per_index(parameters$log_cpue_omega, 0))
  creep <- per_index(parameters$cpue_creep, 0)
  number_ysa <- report$number_ysa
  n_season <- dim(number_ysa)[2L]
  log_vulnerable <- numeric(nrow(cpue))
  for (k in unique(index)) {
    rows <- which(index == k)
    # The creep multiplier, added row by row as get_cpue_like() adds it.
    adjust <- numeric(length(rows))
    adjust[1] <- 1
    for (j in seq_along(rows)[-1]) adjust[j] <- adjust[j - 1L] + creep[k]
    for (j in seq_along(rows)) {
      i <- rows[j]
      y <- (cpue$ts[i] - 1L) %/% n_season + 1L
      s <- (cpue$ts[i] - 1L) %% n_season + 1L
      f <- cpue$fishery[i]
      n <- number_ysa[y, s, ] * report$sel_fya[f, y, ]
      if (cpue$units[i] == 1) n <- n * report$weight_fya_mod[f, y, ]
      log_vulnerable[i] <- log(adjust[j]) + omega[k] * log(sum(n) + 1e-6)
    }
  }
  indices <- sort(unique(index))
  centre <- vapply(indices, function(k) log(mean(exp(log_vulnerable[index == k]))), numeric(1))
  data.frame(index = indices,
             fishery = vapply(indices, function(k) as.integer(cpue$fishery[index == k][1]),
                              integer(1)),
             rows = vapply(indices, function(k) sum(index == k), integer(1)),
             log_q_centred = log_q[indices], centre = centre,
             q = exp(log_q[indices] - centre))
}
