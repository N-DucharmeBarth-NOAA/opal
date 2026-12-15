# The stored catchability unit (#285, reservation D5) ---------------------------------
#
# dev/CONFIG-SPEC.md section 5.12. A `catchability` row holds the uncentred
# q: the index's prediction is q times its vulnerable quantity. opal 0.2.0
# centres each index's log predictions instead (get_cpue_like()):
#
#   log pred_i = log(adjust_i) + omega * log(sum_n_i) - centre + log_cpue_q,
#   centre     = log(mean_i(adjust_i * sum_n_i^omega)) over the index's rows,
#
# so log_cpue_q (the centred q) = log(uncentred q) + centre. The centre
# depends on every parameter but q (numbers at age, selectivity, weight,
# creep, omega): the conversion holds at one parameter vector, not as a
# constant. These helpers are the only place it is made, for the adapter
# (uncentred to centred, at the adapter's start values), opal_from_legacy()
# and init_from() (centred to uncentred, at the source's or the fit's
# values). They go with the adapter in stage 1b, whose engine does not
# centre.

# The centre of each 0.2.0 index (`cpue_data$index`, 1..n_index) at
# `parameters`: one report of the 0.2.0 model with every element fixed.
# Returns a numeric vector of length n_index (NA for an index without rows,
# NaN where the model is not evaluable at `parameters`), or NULL when the
# data have no index rows.
.opal_catchability_centre <- function(data, parameters) {
  cpue <- data$cpue_data
  if (!is.data.frame(cpue) || !nrow(cpue)) return(NULL)
  index <- if ("index" %in% names(cpue)) cpue$index else rep(1L, nrow(cpue))
  n_index <- max(c(index, data$n_index, length(parameters$log_cpue_q), 1L))
  map <- lapply(parameters, function(p) factor(rep(NA, length(p))))
  # The model reports what the CPUE likelihood reads. Priors do not change
  # it (dropped); the length bins default to the uniform grid, as the
  # adapter writes them; warnings of the objective are not this helper's.
  data$priors <- NULL
  if (is.null(data$len_lower) && !is.null(data$len_bin_start)) {
    lower <- data$len_bin_start + (seq_len(data$n_len) - 1) * data$len_bin_width
    data$len_lower <- lower
    data$len_upper <- lower + data$len_bin_width
    data$len_mid <- lower + data$len_bin_width / 2
  }
  rep <- withCallingHandlers({
    obj <- RTMB::MakeADFun(cmb(opal_model, data), parameters, map = map, silent = TRUE)
    obj$report()
  }, warning = function(w) invokeRestart("muffleWarning"))
  number_ysa <- rep$number_ysa
  sel_fya <- rep$sel_fya
  weight_fya <- rep$weight_fya_mod
  n_season <- dim(number_ysa)[2L]
  recycle <- function(x, default) {
    if (is.null(x)) x <- default
    rep_len(as.numeric(x), n_index)
  }
  omega <- exp(recycle(parameters$log_cpue_omega, 0))
  creep <- recycle(parameters$cpue_creep, 0)
  # As get_cpue_like(): the multiplier per row of the index, in row order,
  # and the vulnerable quantity at the row's step.
  log_pred <- numeric(nrow(cpue))
  adjust <- numeric(nrow(cpue))
  for (k in seq_len(n_index)) {
    rows <- which(index == k)
    if (length(rows)) adjust[rows[1]] <- 1
    if (length(rows) > 1L) {
      for (j in 2:length(rows)) adjust[rows[j]] <- adjust[rows[j - 1L]] + creep[k]
    }
  }
  for (i in seq_len(nrow(cpue))) {
    y <- (cpue$ts[i] - 1L) %/% n_season + 1L
    s <- (cpue$ts[i] - 1L) %% n_season + 1L
    f <- cpue$fishery[i]
    n <- number_ysa[y, s, ] * sel_fya[f, y, ]
    if (cpue$units[i] == 1) n <- n * weight_fya[f, y, ]
    # NaN where the model is not evaluable at `parameters` (e.g. negative
    # numbers at age): that index's centre is then not finite.
    log_pred[i] <- suppressWarnings(log(adjust[i]) + omega[index[i]] * log(sum(n) + 1e-6))
  }
  vapply(seq_len(n_index), function(k) {
    rows <- which(index == k)
    if (!length(rows)) return(NA_real_)
    log(mean(exp(log_pred[rows])))
  }, numeric(1))
}

# Rescales the `catchability` rows of a parameters table between the
# uncentred unit (the table's) and the centred one (0.2.0's): `direction`
# "centred" multiplies init, bounds and the prior median by exp(centre),
# "uncentred" divides by it. `centre` is per 0.2.0 index (ctx's
# `index_split` order, .opal_catchability_centre()); a catchability version
# takes the centre of the first 0.2.0 index that uses it. Other rows,
# versions no index uses, and versions whose centre is not finite (the
# model not evaluable at those values, as wcpo_bet at its bundled start
# values) are unchanged.
.opal_catchability_rescale <- function(pt, ctx, centre, direction = c("centred", "uncentred")) {
  direction <- match.arg(direction)
  if (is.null(centre) || !length(centre)) return(pt)
  lay <- .opal_legacy_slots("log_cpue_q", length(centre), ctx)
  sign <- if (direction == "centred") 1 else -1
  rows <- which(pt$quantity == "catchability" & pt$parameter == "catchability")
  for (i in rows) {
    k <- match(pt$version[i], lay$version)
    if (is.na(k) || !is.finite(centre[k])) next
    factor <- exp(sign * centre[k])
    pt$init[i] <- pt$init[i] * factor
    pt$lower[i] <- pt$lower[i] * factor
    pt$upper[i] <- pt$upper[i] * factor
    # Priors on q are lognormal (section 5.9): par1 is the median.
    if (identical(pt$prior[i], "lognormal")) pt$prior_par1[i] <- pt$prior_par1[i] * factor
  }
  # Rows sharing one estimated element (a share label across indices, e.g.
  # a 0.2.0 q recycled over its indices) are one centred q: they take the
  # first row's centred value, bounds and prior, which the conversion gives
  # each of them only to within rounding.
  if (direction == "centred") {
    shared <- rows[pt$estimate[rows] & !is.na(pt$share[rows])]
    for (label in unique(pt$share[shared])) {
      j <- shared[pt$share[shared] == label]
      columns <- c("init", "lower", "upper", "prior_par1")
      pt[j[-1], columns] <- pt[rep(j[1], length(j) - 1L), columns]
    }
  }
  pt
}
