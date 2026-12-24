#' CPUE index likelihood (multi-index)
#'
#' Computes the likelihood for one or more standardised CPUE/survey indices
#' using a log-linear model. Each index has its own catchability (q),
#' extra variance (tau), power parameter (omega), and effort creep.
#' Mean-centering of predicted CPUE is performed within each index.
#' Time steps are one-based: `(year_index - 1) * n_season + season_index`.
#'
#' @param cpue_data a \code{list} of data inputs. Must contain:
#'   \describe{
#'     \item{cpue_data}{data.frame with columns \code{ts}, \code{fishery},
#'       \code{value}, \code{se}, \code{units}, and \code{index}.}
#'     \item{cpue_switch}{integer switch (0 = skip likelihood).}
#'     \item{n_index}{integer number of distinct indices.}
#'   }
#' @param parameters a \code{list} of parameter values. Must contain:
#'   \describe{
#'     \item{log_cpue_q}{numeric vector \code{[n_index]}.}
#'     \item{log_cpue_tau}{numeric vector \code{[n_index]}.}
#'     \item{log_cpue_omega}{numeric vector \code{[n_index]}.}
#'   }
#' @param number_ysa a 3D \code{array} `[n_year, n_season, n_age]` of numbers-at-age.
#' @param sel_fya a 3D \code{array} `[n_fishery, n_year, n_age]` of selectivity by fishery, year, and age.
#' @param weight_fya a 3D \code{array} `[n_fishery, n_year, n_age]` of weight-at-age by fishery and year.
#' @param cpue_switch boolean flag to calculate the cpue likelihood.
#' @return numeric vector of length \code{nrow(cpue_data)} with per-observation
#'   negative log-likelihood contributions.
#' @importFrom RTMB ADoverload dnorm OBS REPORT
#' @export
#' 
get_cpue_like <- function(cpue_data, parameters, number_ysa, sel_fya, weight_fya, cpue_switch = 1L) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  data_n_index <- NULL
  if (is.list(cpue_data) && !is.data.frame(cpue_data) && !is.null(cpue_data$cpue_data)) {
    if (!is.null(cpue_data$cpue_switch)) cpue_switch <- cpue_data$cpue_switch
    data_n_index <- cpue_data$n_index
    cpue_data <- cpue_data$cpue_data
  }
  log_cpue_q <- parameters$log_cpue_q
  log_cpue_tau <- parameters$log_cpue_tau
  log_cpue_omega <- parameters$log_cpue_omega
  cpue_creep <- parameters$cpue_creep
  n_cpue <- nrow(cpue_data)
  n_season <- dim(number_ysa)[2L]
  n_year <- dim(sel_fya)[2L]
  if (any(!is.finite(cpue_data$ts)) || any(cpue_data$ts != floor(cpue_data$ts)) ||
      any(cpue_data$ts < 1L | cpue_data$ts > n_year * n_season)) {
    stop("CPUE time step must be an integer between 1 and n_year * n_season.", call. = FALSE)
  }
  if (!("index" %in% names(cpue_data))) cpue_data$index <- rep(1L, n_cpue)
  n_index <- max(
    cpue_data$index,
    length(log_cpue_q),
    length(log_cpue_tau),
    length(log_cpue_omega),
    if (is.null(cpue_creep)) 1L else length(cpue_creep),
    if (is.null(data_n_index)) 1L else data_n_index
  )
  if (is.null(cpue_creep)) cpue_creep <- rep(0, n_index)
  if (length(log_cpue_q) == 1L && n_index > 1L) log_cpue_q <- rep(log_cpue_q, n_index)
  if (length(log_cpue_tau) == 1L && n_index > 1L) log_cpue_tau <- rep(log_cpue_tau, n_index)
  if (length(log_cpue_omega) == 1L && n_index > 1L) log_cpue_omega <- rep(log_cpue_omega, n_index)
  if (length(cpue_creep) == 1L && n_index > 1L) cpue_creep <- rep(cpue_creep, n_index)
  cpue_log_pred <- cpue_adjust <- cpue_sigma <- lp <- numeric(n_cpue)
  for (idx in seq_len(n_index)) {
    rows <- which(cpue_data$index == idx)
    if (length(rows) == 0) next
    cpue_adjust[rows[1]] <- 1
    if (length(rows) > 1) {
      for (j in 2:length(rows)) {
        cpue_adjust[rows[j]] <- cpue_adjust[rows[j - 1]] + cpue_creep[idx]
      }
    }
  }
  for (i in seq_len(n_cpue)) {
    y <- (cpue_data$ts[i] - 1L) %/% n_season + 1L
    s <- (cpue_data$ts[i] - 1L) %% n_season + 1L
    f <- cpue_data$fishery[i]
    idx <- cpue_data$index[i]
    cpue_n <- number_ysa[y, s, ] * sel_fya[f, y, ]
    if (cpue_data$units[i] == 1) cpue_n <- cpue_n * weight_fya[f, y,] # 1=weight, 2=numbers
    sum_n <- sum(cpue_n) + 1e-6
    cpue_log_pred[i] <- log(cpue_adjust[i]) + exp(log_cpue_omega[idx]) * log(sum_n)
  }
  for (idx in seq_len(n_index)) {
    rows <- which(cpue_data$index == idx)
    if (length(rows) == 0) next
    centre <- log(mean(exp(cpue_log_pred[rows])))
    cpue_log_pred[rows] <- cpue_log_pred[rows] - centre + log_cpue_q[idx]
    tau_idx <- exp(log_cpue_tau[idx])
    cpue_sigma[rows] <- sqrt(cpue_data$se[rows]^2 + tau_idx^2)
  }
  cpue_log_obs <- log(cpue_data$value)
  cpue_log_obs <- OBS(cpue_log_obs)
  if (cpue_switch > 0) {
    cpue_log_mean <- cpue_log_pred
    shift <- .opal_osa_scale$index_shift # 0 except in .opal_osa_index()
    if (shift != 0) cpue_log_mean <- cpue_log_mean + shift
    lp[] <- -dnorm(x = cpue_log_obs, mean = cpue_log_mean, sd = cpue_sigma, log = TRUE)
  }
  cpue_pred <- exp(cpue_log_pred)
  REPORT(cpue_pred)
  REPORT(cpue_sigma)
  return(lp = lp)
}

#' Length Composition Likelihood
#'
#' Computes likelihood for observed length compositions using a probability-of-length-at-age
#' (PLA) matrix. Gradients propagate through to growth parameters when they are estimated.
#'
#' @param lf_obs_flat numeric vector of unrounded length composition counts (used when lf_switch=1).
#' @param lf_obs_ints integer vector of integer length composition counts (used when lf_switch=3).
#' @param lf_obs_prop numeric vector of length composition proportions (used when lf_switch=2).
#' @param catch_pred_fya 3D \code{array} `[n_fishery, n_year, n_age]` of predicted
#'   catch-at-age from \code{do_dynamics()}.
#' @param pla matrix `[n_len, n_age]` probability-of-length-at-age from
#'   \code{get_pla()}. On the AD tape when growth parameters are estimated.
#' @param lf_n_f integer vector `[n_fishery]` of number of observations per fishery.
#' @param lf_fishery_f integer vector of fishery indices for each observation group.
#' @param lf_year_fi list of integer vectors of year indices for each observation.
#' @param lf_n_fi list of integer vectors of sample sizes for each observation.
#' @param lf_n_int_fi optional list of integer Dirichlet-multinomial sample sizes.
#' @param lf_minbin integer vector `[n_fishery]` of minimum bin index per fishery.
#' @param lf_maxbin integer vector `[n_fishery]` of maximum bin index per fishery.
#' @param removal_switch_f integer vector `[n_fishery]` indicating if fishery is removed (0=included, 1=removed).
#' @param lf_switch integer likelihood type selector (1=multinomial, 2=dirichlet, 3=dirichlet-multinomial).
#' @param n_len integer number of length bins.
#' @param n_lf integer total number of length composition observations.
#' @param log_lf_tau numeric vector `[n_fishery]` of log-scale variance adjustment parameters.
#' @param lf_addtocomp small non-negative numeric constant added to the
#'   predicted catch in number units (not to proportions) before the
#'   prediction is normalised, to robustify zero bins. Its effect therefore
#'   depends on the model's number unit (`count_units`: individuals in 0.2.0 models, thousands from
#'   [opal_setup()]); the correction is planned for stage 1b (#352).
#'   Default \code{1e-08}.
#' @param lf_rebin_s optional list of prediction-only rebinning matrices, each
#'   `[n_bins, n_len]`, mapping population lengths to an observation scheme.
#' @param lf_scheme optional integer scheme indices in fishery-grouped flat order.
#' @param lf_nbins_i optional integer bin counts in fishery-grouped flat order.
#' @return a \code{numeric} vector of negative log-likelihood contributions, one per observation.
#'   Reports \code{lf_pred_row}, a list of predictions in fishery-grouped row
#'   order, and \code{lf_pred}, per-fishery matrices for single schemes or row
#'   lists for mixed schemes. Without scheme inputs, legacy bin pooling is used.
#' @details For Dirichlet, concentration is `pred * n_i * exp(log_lf_tau[f])`;
#'   for Dirichlet-multinomial, it is `pred * exp(log_lf_tau[f])`. The
#'   multinomial branch uses fractional counts unrounded (the multinomial
#'   kernel with a gamma-function normalising constant). The
#'   Dirichlet-multinomial is intended for real counts with variance adjustment
#'   equal to one; use Dirichlet for fractional effective sample sizes.
#' @importFrom RTMB ADoverload dmultinom OBS REPORT
#' @importFrom RTMBdist ddirichlet ddirmult
#' @export
#' 
#         # if (lf_switch == 9) { # Multinomial offset form
#         #   #   -n_eff * sum(obs * log(pred)) + n_eff * sum(obs * log(obs))
#         #   # Equivalent to n_eff * KL(obs || pred); minimum NLL = 0 when pred == obs.
#         #   # Small constant added to both terms for numerical safety and exact
#         #   # cancellation at perfect fit.
#         #   n_eff <- lf_n[i] * exp(log_lf_tau[f])
#         #   lp[i] <- -n_eff * sum(obs * log(pred + lf_addtocomp))
#         #   lp[i] <- lp[i] + n_eff * sum(obs * log(obs + lf_addtocomp))
get_length_like <- function(lf_obs_flat, lf_obs_ints, lf_obs_prop,
                            catch_pred_fya, pla,
                            lf_n_f, lf_fishery_f, lf_year_fi, lf_n_fi,
                            lf_minbin, lf_maxbin, removal_switch_f,
                            lf_switch, n_len, n_lf, log_lf_tau,
                            lf_addtocomp = 1e-08,
                            lf_n_int_fi = NULL,
                            lf_rebin_s = NULL, lf_scheme = NULL,
                            lf_nbins_i = NULL) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  
  n_f <- length(lf_n_f)
  lf_pred <- vector("list", n_f)
  lf_pred_row <- vector("list", n_lf)
  use_schemes <- !is.null(lf_rebin_s) && !is.null(lf_scheme) && !is.null(lf_nbins_i)
  lp <- numeric(n_lf)
  
  # OBS-mark only the vector used by the active likelihood
  lf_input_ints <- lf_obs_ints
  lf_input_flat <- lf_obs_flat
  if (lf_switch == 1) lf_obs_flat <- OBS(lf_obs_flat) # unrounded counts
  if (lf_switch == 2) lf_obs_prop <- OBS(lf_obs_prop) # proportions
  if (lf_switch == 3) lf_obs_ints <- OBS(lf_obs_ints) # integer counts
  
  idx <- 0L
  obs_offset <- 0L
  for (j in seq_len(n_f)) {
    f    <- lf_fishery_f[j]
    ys   <- lf_year_fi[[j]]            # all observed years for fishery f
  
    # ONE matmul: [n_obs_f x n_age] %*% [n_age x n_len] -> [n_obs_f x n_len]
    catch_ya <- catch_pred_fya[f, ys, ]    # [n_obs_f x n_age]
    pred_yl  <- .opal_matmul(catch_ya, t(pla)) # [n_obs_f x n_len]

    if (use_schemes) {
      rows <- idx + seq_len(lf_n_f[j])
      single_scheme <- length(unique(lf_scheme[rows])) == 1L
      lf_pred[[j]] <- if (single_scheme) matrix(0, lf_n_f[j], lf_nbins_i[rows[1L]]) else vector("list", lf_n_f[j])
    } else {
      bmin <- lf_minbin[f]
      bmax <- lf_maxbin[f]
      nbins <- bmax - bmin + 1L
      lf_pred[[j]] <- matrix(0, lf_n_f[j], nbins)
    }
    for (i in seq_len(lf_n_f[j])) {
      idx <- idx + 1L
      y <- lf_year_fi[[j]][i]
      pred <- pred_yl[i, ]                 # simple row slice, no matvec
      if (use_schemes) {
        nbins <- lf_nbins_i[idx]
        pred <- c(lf_rebin_s[[lf_scheme[idx]]] %*% pred)
      } else {
        if (bmin > 1) pred[bmin] <- sum(pred[1:bmin])
        if (bmax < n_len) pred[bmax] <- sum(pred[bmax:n_len])
        pred <- pred[bmin:bmax]
      }
      pred <- pred + lf_addtocomp
      pred <- pred / sum(pred)
      lf_pred_row[[idx]] <- pred
      if (use_schemes && !single_scheme) {
        lf_pred[[j]][[i]] <- pred
      } else {
        lf_pred[[j]][i, ] <- pred
      }
      n_i <- lf_n_fi[[j]][i]
      n_int_i <- if (is.null(lf_n_int_fi)) as.integer(floor(n_i + 0.5)) else lf_n_int_fi[[j]][i]
      include <- removal_switch_f[f] == 0 & if (lf_switch == 3) n_int_i > 0 else n_i > 0
      if (include) {
        if (lf_switch == 1) { # Multinomial
          obs_i <- lf_obs_flat[(obs_offset + 1):(obs_offset + nbins)]
          # `size` serves OSA residuals only, whose counts are rounded (opal_osa()).
          lp[idx] <- -.opal_dmultinom(x = obs_i, prob = pred, log = TRUE,
            size = sum(floor(lf_input_flat[(obs_offset + 1):(obs_offset + nbins)] + 0.5)))
        }
        if (lf_switch == 2) { # Dirichlet
          obs_i <- lf_obs_prop[(obs_offset + 1):(obs_offset + nbins)]
          alpha_i <- pred * n_i * exp(log_lf_tau[f])
          lp[idx] <- -.opal_ddirichlet(x = obs_i, alpha = alpha_i, log = TRUE)
        }
        if (lf_switch == 3) { # Dirichlet-multinomial
          obs_i <- lf_obs_ints[(obs_offset + 1):(obs_offset + nbins)]
          if (sum(lf_input_ints[(obs_offset + 1):(obs_offset + nbins)]) != n_int_i) {
            stop("Dirichlet-multinomial length counts must sum to the integer sample size. Re-prepare data with prep_lf_data().", call. = FALSE)
          }
          alpha_i <- pred * exp(log_lf_tau[f])
          lp[idx] <- -.opal_ddirmult(x = obs_i, size = n_int_i, alpha = alpha_i, log = TRUE)
        }
      }
      obs_offset <- obs_offset + nbins
    }
  }
  REPORT(lf_pred)
  REPORT(lf_pred_row)
  return(lp)
}

#' Weight Composition Likelihood
#'
#' Computes likelihood for observed weight compositions using the PLA
#' matrix and a precomputed rebinning matrix. The prediction pipeline is:
#' catch_at_age -> PLA -> pred_at_length -> rebin_matrix -> pred_at_weight.
#' Gradients propagate through PLA to growth parameters when estimated.
#'
#' @param wf_obs_flat numeric vector of unrounded weight comp counts (wf_switch=1).
#' @param wf_obs_ints integer vector of integer weight comp counts (wf_switch=3).
#' @param wf_obs_prop numeric vector of weight comp proportions (wf_switch=2).
#' @param catch_pred_fya 3D array `[n_fishery, n_year, n_age]` of predicted
#'   catch-at-age from do_dynamics().
#' @param pla matrix `[n_len, n_age]` probability-of-length-at-age from
#'   get_pla(). On the AD tape when growth parameters are estimated.
#' @param wf_rebin_matrix matrix `[n_wt, n_len]` precomputed rebinning weights
#'   from prep_wf_data().
#' @param wf_n_f integer vector `[n_fishery]` of observation counts per fishery.
#' @param wf_fishery_f integer vector of fishery indices with WF data.
#' @param wf_year_fi list of integer vectors of year indices per fishery.
#' @param wf_n_fi list of integer vectors of sample sizes per fishery.
#' @param wf_n_int_fi optional list of integer Dirichlet-multinomial sample sizes.
#' @param wf_minbin integer vector `[n_fishery]` minimum weight bin index.
#' @param wf_maxbin integer vector `[n_fishery]` maximum weight bin index.
#' @param removal_switch_f integer vector `[n_fishery]` removal flags.
#' @param wf_switch integer likelihood type (1=multinomial, 2=Dirichlet, 3=DM).
#' @param n_wt integer number of weight bins.
#' @param n_wf integer total number of WF observations.
#' @param log_wf_tau numeric vector `[n_fishery]` log-scale variance adjustment.
#' @param wf_addtocomp small non-negative numeric constant added to the
#'   predicted catch in number units (not to proportions) before the
#'   prediction is normalised, to robustify zero bins. Its effect therefore
#'   depends on the model's number unit (`count_units`: individuals in 0.2.0 models, thousands from
#'   [opal_setup()]); the correction is planned for stage 1b (#352).
#'   Default \code{1e-08}.
#' @param wf_rebin_s optional list of prediction-only rebinning matrices, each
#'   `[n_bins, n_len]`, mapping population lengths directly to weight schemes.
#' @param wf_scheme optional integer scheme indices in fishery-grouped flat order.
#' @param wf_nbins_i optional integer bin counts in fishery-grouped flat order.
#' @return numeric vector of negative log-likelihood contributions, one per observation.
#'   Reports \code{wf_pred_row}, a list of predictions in fishery-grouped row
#'   order, and \code{wf_pred}, per-fishery matrices for single schemes or row
#'   lists for mixed schemes. Without scheme inputs, legacy bin pooling is used.
#' @details For Dirichlet, concentration is `pred * n_i * exp(log_wf_tau[f])`;
#'   for Dirichlet-multinomial, it is `pred * exp(log_wf_tau[f])`. The
#'   multinomial branch uses fractional counts unrounded (the multinomial
#'   kernel with a gamma-function normalising constant). The
#'   Dirichlet-multinomial is intended for real counts with variance adjustment
#'   equal to one; use Dirichlet for fractional effective sample sizes.
#' @importFrom RTMB ADoverload dmultinom OBS REPORT
#' @importFrom RTMBdist ddirichlet ddirmult
#' @export
#' 
get_weight_like <- function(wf_obs_flat, wf_obs_ints, wf_obs_prop,
                            catch_pred_fya, pla, wf_rebin_matrix,
                            wf_n_f, wf_fishery_f, wf_year_fi, wf_n_fi,
                            wf_minbin, wf_maxbin, removal_switch_f,
                            wf_switch, n_wt, n_wf, log_wf_tau,
                            wf_addtocomp = 1e-08,
                            wf_n_int_fi = NULL,
                            wf_rebin_s = NULL, wf_scheme = NULL,
                            wf_nbins_i = NULL) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  wf_input_ints <- wf_obs_ints
  wf_input_flat <- wf_obs_flat
  n_f <- length(wf_n_f)
  wf_pred <- vector("list", n_f)
  wf_pred_row <- vector("list", n_wf)
  use_schemes <- !is.null(wf_rebin_s) && !is.null(wf_scheme) && !is.null(wf_nbins_i)
  lp <- numeric(n_wf)

  # OBS-mark only the vector used by the active likelihood
  if (wf_switch == 1) wf_obs_flat <- OBS(wf_obs_flat) # unrounded counts
  if (wf_switch == 2) wf_obs_prop <- OBS(wf_obs_prop) # proportions
  if (wf_switch == 3) wf_obs_ints <- OBS(wf_obs_ints) # integer counts

  idx <- 0L
  obs_offset <- 0L
  # Precompute combined age-to-weight projection once per likelihood call.
  # rebin_pla: [n_wt x n_age] = wf_rebin_matrix [n_wt x n_len] %*% pla [n_len x n_age]
  if (!use_schemes) rebin_pla <- wf_rebin_matrix %*% pla
  for (j in seq_len(n_f)) {
    f <- wf_fishery_f[j]
    if (use_schemes) {
      rows <- idx + seq_len(wf_n_f[j])
      single_scheme <- length(unique(wf_scheme[rows])) == 1L
      wf_pred[[j]] <- if (single_scheme) matrix(0, wf_n_f[j], wf_nbins_i[rows[1L]]) else vector("list", wf_n_f[j])
    } else {
      bmin <- wf_minbin[f]
      bmax <- wf_maxbin[f]
      nbins <- bmax - bmin + 1L
      wf_pred[[j]] <- matrix(0, wf_n_f[j], nbins)
    }
    # ONE matmul per fishery: [n_obs_f x n_age] %*% [n_age x n_wt] -> [n_obs_f x n_wt]
    ys <- wf_year_fi[[j]]
    catch_ya <- catch_pred_fya[f, ys, ] # [n_obs_f x n_age]
    if (use_schemes) {
      pred_yl <- .opal_matmul(catch_ya, t(pla))
    } else {
      pred_yw <- .opal_matmul(catch_ya, t(rebin_pla)) # [n_obs_f x n_wt]
    }
    for (i in seq_len(wf_n_f[j])) {
      idx <- idx + 1L
      if (use_schemes) {
        nbins <- wf_nbins_i[idx]
        pred <- c(wf_rebin_s[[wf_scheme[idx]]] %*% pred_yl[i, ])
      } else {
        pred_at_weight <- pred_yw[i, ] # simple row slice, no matvec
        if (bmin > 1) pred_at_weight[bmin] <- sum(pred_at_weight[1:bmin])
        if (bmax < n_wt) pred_at_weight[bmax] <- sum(pred_at_weight[bmax:n_wt])
        pred <- pred_at_weight[bmin:bmax]
      }
      pred <- pred + wf_addtocomp
      pred <- pred / sum(pred)
      wf_pred_row[[idx]] <- pred
      if (use_schemes && !single_scheme) {
        wf_pred[[j]][[i]] <- pred
      } else {
        wf_pred[[j]][i, ] <- pred
      }
      n_i <- wf_n_fi[[j]][i]
      n_int_i <- if (is.null(wf_n_int_fi)) as.integer(floor(n_i + 0.5)) else wf_n_int_fi[[j]][i]
      include <- removal_switch_f[f] == 0 & if (wf_switch == 3) n_int_i > 0 else n_i > 0
      if (include) {
        if (wf_switch == 1) { # Multinomial
          obs_i <- wf_obs_flat[(obs_offset + 1):(obs_offset + nbins)]
          # `size` serves OSA residuals only, whose counts are rounded (opal_osa()).
          lp[idx] <- -.opal_dmultinom(x = obs_i, prob = pred, log = TRUE,
            size = sum(floor(wf_input_flat[(obs_offset + 1):(obs_offset + nbins)] + 0.5)))
        }
        if (wf_switch == 2) { # Dirichlet
          obs_i <- wf_obs_prop[(obs_offset + 1):(obs_offset + nbins)]
          alpha_i <- pred * n_i * exp(log_wf_tau[f])
          lp[idx] <- -.opal_ddirichlet(x = obs_i, alpha = alpha_i, log = TRUE)
        }
        if (wf_switch == 3) { # Dirichlet-multinomial
          obs_i <- wf_obs_ints[(obs_offset + 1):(obs_offset + nbins)]
          if (sum(wf_input_ints[(obs_offset + 1):(obs_offset + nbins)]) != n_int_i) {
            stop("Dirichlet-multinomial weight counts must sum to the integer sample size. Re-prepare data with prep_wf_data().", call. = FALSE)
          }
          alpha_i <- pred * exp(log_wf_tau[f])
          lp[idx] <- -.opal_ddirmult(x = obs_i, size = n_int_i, alpha = alpha_i, log = TRUE)
        }
      }
      obs_offset <- obs_offset + nbins
    }
  }
  REPORT(wf_pred)
  REPORT(wf_pred_row)
  return(lp)
}
