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
#' opal's engine centres the log predictions of each index: the predicted
#' index is `exp(log_cpue_q)` times the vulnerable quantity relative to its
#' mean over the index's rows, so the estimated `log_cpue_q` is the centred
#' q. The uncentred q is the factor between the vulnerable quantity
#' (biomass for an index in weight, numbers otherwise, raised to the
#' hyperstability exponent and multiplied by the creep multiplier) and the
#' predicted index: `log q = log_cpue_q - centre`, where `centre` is the log
#' of the mean of those vulnerable quantities over the index's rows. The
#' centre is computed from the fit's report ([opal_report()]), so the
#' model is evaluated once and not changed.
#'
#' @param x A fitted [opal_obj()] (see [opal_fit()]).
#' @return A data frame with one row per index: `index` (the index number of
#'   `cpue_data$index`), `fishery` (the fleet of its first row), `rows` (its
#'   number of rows), `log_q_centred` (the fitted `log_cpue_q`), `centre`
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
  .opal_gate("opal_catchability", list(x))
  if (!inherits(x, "opal_obj")) {
    .opal_abort("catchability_argument",
                "opal_catchability(): `x` must be a fitted opal_obj (see opal_fit()).")
  }
  if (!is.list(x$fit) || is.null(x$fit$parameters)) {
    .opal_abort("catchability_argument",
                "opal_catchability(): `x` has no fit; fit it first with opal_fit().")
  }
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
