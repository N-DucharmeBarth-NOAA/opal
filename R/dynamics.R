#' Compute unfished equilibrium quantities from natural mortality only
#'
#' Internal helper used by \code{\link{get_initial_numbers}} to calculate
#' unfished survivorship-per-recruit, \eqn{R_0}, and Beverton-Holt parameters.
#'
#' @param B0 Unfished spawning biomass.
#' @param h Beverton-Holt steepness parameter.
#' @param M_a a \code{vector} of natural mortality at age.
#' @param spawning_potential_a a \code{vector} of spawning potential at age
#'   (maturity x fecundity).
#' @return A list with \code{rel_N}, \code{R0}, \code{alpha}, and \code{beta}.
#' @importFrom RTMB ADoverload
#' @keywords internal
#' 
get_unfished_init <- function(B0, h, M_a, spawning_potential_a) {
  "[<-" <- ADoverload("[<-")
  n_age <- length(M_a)
  rel_N <- numeric(n_age)
  rel_N[1] <- 1
  if (n_age > 1) {
    for (a in 2:n_age) rel_N[a] <- rel_N[a - 1] * exp(-M_a[a - 1])
  }
  rel_N[n_age] <- rel_N[n_age] / (1 - exp(-M_a[n_age]))
  R0    <- B0 / sum(spawning_potential_a * rel_N)
  alpha <- (4 * h * R0) / (5 * h - 1)
  beta  <- (B0 * (1 - h)) / (5 * h - 1)
  return(list(rel_N = rel_N, R0 = R0, alpha = alpha, beta = beta))
}

#' Initial numbers and Beverton-Holt parameters
#'
#' Computes the initial equilibrium numbers-at-age, unfished recruitment (R0),
#' and Beverton-Holt stock-recruitment parameters.
#'
#' @param B0 Unfished spawning biomass.
#' @param h Beverton-Holt steepness parameter.
#' @param M_a a \code{vector} of natural mortality at age.
#' @param spawning_potential_a a \code{vector} of spawning potential at age
#'   (maturity x fecundity).
#' @param init_F_f an optional \code{vector} of initial fishing mortality by
#'   fishery.
#' @param sel_fa an optional matrix of selectivity-at-age with dimensions
#'   \code{[n_fishery, n_age]}.
#' @param n_season Number of seasons used to translate annual initial fishing
#'   mortality into seasonal harvest fractions.
#' @param init_rdev_a an optional \code{vector} of initial age deviations.
#' @param sigma_r recruitment standard deviation used in lognormal correction.
#' @param init_bias_adj_a an optional \code{vector} of bias adjustment scalars
#'   for initial age deviations. Defaults to zero so fixed zero initial
#'   deviations do not alter the equilibrium initial age structure.
#' @details Seasonal survival and equilibrium recruitment relative to \eqn{R_0}
#'   are continued smoothly below \code{0.001} to keep trial initial states
#'   positive. The continuation is \code{eps / (2 - x / eps)} and adds
#'   \code{(eps - x)^2 / eps} to the penalty when \code{x < eps}.
#'   Values at or above the threshold are unchanged. A positive penalty marks
#'   a constrained trial state, not a valid fished equilibrium, and must be
#'   included in the fitting objective (as it is in \code{opal_model()}).
#' @return A list containing:
#' \describe{
#'   \item{Ninit}{Initial numbers-at-age (vector).}
#'   \item{Ninit0}{Initial unfished numbers-at-age (vector).}
#'   \item{R0}{Unfished recruitment (scalar).}
#'   \item{alpha}{BH alpha parameter.}
#'   \item{beta}{BH beta parameter.}
#'   \item{lp_penalty}{Penalty for constrained initial survival or recruitment.}
#' }
#' @importFrom RTMB ADoverload
#' @details Steepness is that of Mace and Doonan (1988): recruitment at 20% of
#'   unfished spawning biomass as a fraction of \eqn{R_0}, on the curve of
#'   Beverton and Holt (1957).
#' @references Beverton, R.J.H. and Holt, S.J. 1957. On the dynamics of exploited
#'   fish populations. Fishery Investigations Series II, 19. Reprinted 1993,
#'   \doi{10.1007/978-94-011-2106-4}
#'
#'   Mace, P.M. and Doonan, I.J. 1988. A generalised bioeconomic simulation model
#'   for fish population dynamics. New Zealand Fisheries Assessment Research
#'   Document 88/4.
#' @export
#'
get_initial_numbers <- function(B0, h, M_a, spawning_potential_a,
                                init_F_f = NULL, sel_fa = NULL,
                                n_season = 1L,
                                init_rdev_a = NULL, sigma_r = 0.6,
                                init_bias_adj_a = NULL) {
  "[<-" <- ADoverload("[<-")
  n_age <- length(M_a)

  # Rational positive continuation without parameter-dependent R branching.
  # Both tails stay finite, unlike an exponential floor at severe violations.
  constrain_initial <- function(x, eps = 0.001) {
    distance <- x - eps
    shortfall <- (abs(distance) - distance) / 2
    excess <- (abs(distance) + distance) / 2
    list(value = (eps + excess) / (1 + shortfall / eps),
         penalty = sum(shortfall^2) / eps)
  }

  # Unfished survivorship for R0, alpha, beta
  rel_N0 <- numeric(n_age) + B0 * 0
  rel_N0[1] <- 1
  if (n_age > 1) {
    for (a in 2:n_age) rel_N0[a] <- rel_N0[a - 1] * exp(-M_a[a - 1])
  }
  rel_N0[n_age] <- rel_N0[n_age] / (1 - exp(-M_a[n_age]))

  SPR0  <- sum(spawning_potential_a * rel_N0)
  R0    <- B0 / SPR0
  alpha <- (4 * h * R0) / (5 * h - 1)
  beta  <- (B0 * (1 - h)) / (5 * h - 1)

  # Fished survivorship for Ninit
  lp_penalty <- B0 * 0
  survival_a <- exp(-M_a)
  if (!is.null(init_F_f) && !is.null(sel_fa)) {
    u_f <- 1 - exp(-init_F_f / n_season)
    seasonal_survival_a <- numeric(n_age) + B0 * 0
    seasonal_survival_a[] <- 1
    if (is.null(dim(sel_fa))) {
      # A single-fishery sel_fa may be passed as a vector rather than a matrix.
      seasonal_survival_a <- seasonal_survival_a - u_f[1L] * sel_fa
    } else {
      for (f in seq_along(init_F_f)) {
        seasonal_survival_a <- seasonal_survival_a - u_f[f] * sel_fa[f, ]
      }
    }
    # Constrain before taking the power: even season counts would otherwise
    # hide negative seasonal survival.
    safe_survival <- constrain_initial(seasonal_survival_a)
    seasonal_survival_a <- safe_survival$value
    lp_penalty <- lp_penalty + safe_survival$penalty
    survival_a <- survival_a * seasonal_survival_a^n_season
  }

  rel_N <- numeric(n_age) + B0 * 0
  rel_N[1] <- 1
  if (n_age > 1) {
    for (a in 2:n_age) rel_N[a] <- rel_N[a - 1] * survival_a[a - 1]
  }
  rel_N[n_age] <- rel_N[n_age] / (1 - survival_a[n_age])

  # Fished equilibrium recruitment
  SPR_eq <- sum(spawning_potential_a * rel_N)
  R_eq   <- alpha - (beta / SPR_eq)

  # Excessive fishing may also eliminate a positive BH equilibrium even when
  # seasonal survival is positive. Keep that trial state finite and penalised.
  safe_recruitment <- constrain_initial(R_eq / R0)
  R_eq <- R0 * safe_recruitment$value
  lp_penalty <- lp_penalty + safe_recruitment$penalty

  Ninit <- R_eq * rel_N
  Ninit0 <- R0 * rel_N0

  if (!is.null(init_rdev_a)) {
    if (is.null(init_bias_adj_a)) init_bias_adj_a <- rep(0.0, n_age)
    for (a in seq_len(n_age)) {
      Ninit[a] <- Ninit[a] * exp(init_rdev_a[a] - init_bias_adj_a[a] * 0.5 * sigma_r^2)
      Ninit0[a] <- Ninit0[a] * exp(init_rdev_a[a] - init_bias_adj_a[a] * 0.5 * sigma_r^2)
    }
  }

  return(list(Ninit = Ninit, Ninit0 = Ninit0, R0 = R0, alpha = alpha, beta = beta,
              lp_penalty = lp_penalty))
}

#' Population dynamics
#'
#' Runs the core age- and season-structured population dynamics loop. Starts
#' from initial equilibrium numbers (derived from B0 and h),
#' applies seasonal harvest, natural mortality, spawning, and recruitment
#' (Beverton-Holt with log-normal deviates), and computes predicted catches and
#' harvest rates.
#'
#' All derived biology arrays (\code{M_a}, \code{spawning_potential_a},
#' \code{weight_fya}) are passed as explicit arguments rather than read from
#' \code{data}. This ensures that AD gradients propagate correctly if any of
#' these quantities carry estimated parameters in the future (e.g., growth
#' parameters estimated via the PLA, or natural mortality via the Lorenzen
#' equation).
#'
#' @param data A \code{list} of model data.  Must contain at minimum:
#'   \code{first_yr}, \code{first_yr_catch}, \code{n_year}, \code{n_season},
#'   \code{n_fishery}, \code{n_age}, \code{catch_obs_ysf},
#'   \code{catch_units_f}.
#' @param parameters A \code{list} of model parameters.  Must contain at
#'   minimum: \code{rdev_y}.
#' @param B0 Numeric. Unfished equilibrium spawning biomass.
#' @param R0 Numeric. Unfished equilibrium recruitment.
#' @param alpha Numeric. Beverton-Holt stock-recruitment alpha parameter.
#' @param beta Numeric. Beverton-Holt stock-recruitment beta parameter.
#' @param h Numeric (0.2–1). Steepness of the Beverton-Holt
#'   stock-recruitment relationship.
#' @param sigma_r Numeric > 0. Standard deviation of log recruitment
#'   deviations.
#' @param M_a Numeric vector of length \code{n_age}. Natural mortality at age.
#'   Passed explicitly so AD gradients propagate if M is ever estimated.
#' @param spawning_potential_a Numeric vector of length \code{n_age}. Spawning
#'   potential at age (maturity x fecundity). Passed explicitly so AD gradients
#'   propagate if growth is ever estimated.
#' @param weight_fya Numeric array \code{[n_fishery, n_year, n_age]}. Mean
#'   weight at age by fishery and year.  Passed explicitly so AD gradients
#'   propagate if growth is ever estimated.
#' @param init_number_a Numeric vector of length \code{n_age}. Initial
#'   equilibrium numbers-at-age (from \code{\link{get_initial_numbers}}).
#' @param init_number0_a Numeric vector of length \code{n_age}. Initial
#'   unfished equilibrium numbers-at-age (from \code{\link{get_initial_numbers}}).
#' @param sel_fya Numeric array \code{[n_fishery, n_year, n_age]}.
#'   Fishery-specific selectivity at age by year (from
#'   \code{\link{sel_length}}).
#' @param bias_adj_y Numeric vector of length \code{n_year}. Recruitment bias
#'   adjustment scalar by year.
#' @return A named list with:
#' \describe{
#'   \item{number_ysa}{Numbers-at-age array \code{[n_year+1, n_season, n_age]}.}
#'   \item{number0_ysa}{Unfished numbers-at-age array \code{[n_year+1, n_season, n_age]}.}
#'   \item{lp_penalty}{Total penalty from \code{\link{posfun}} (harvest rate constraints).}
#'   \item{catch_pred_fya}{Predicted catch-at-age array \code{[n_fishery, n_year, n_age]}.}
#'   \item{hrate_ysfa}{Harvest rate array by year, season, fishery, and age
#'     \code{[n_year+1, n_season, n_fishery, n_age]}.}
#'   \item{hrate_ysa}{Total harvest rate array by year, season, and age
#'     \code{[n_year+1, n_season, n_age]}.}
#'   \item{catch_pred_ysf}{Predicted catch array by year, season, and fishery
#'     \code{[n_year, n_season, n_fishery]}.}
#'   \item{spawning_biomass_y}{Spawning biomass trajectory under fishing.}
#'   \item{spawning_biomass0_y}{Spawning biomass trajectory in the dynamic unfished state.}
#'   \item{static_depletion_y}{Static depletion trajectory \code{spawning_biomass_y / B0}.}
#'   \item{dynamic_depletion_y}{Dynamic depletion trajectory \code{spawning_biomass_y / spawning_biomass0_y}.}
#' }
#' @importFrom RTMB ADoverload
#' @export
#'
do_dynamics <- function(data, parameters,
                        B0, R0, alpha, beta, h = 0.95, sigma_r = 0.6,
                        M_a, spawning_potential_a, weight_fya,
                        init_number_a, init_number0_a, sel_fya, bias_adj_y = NULL) {
  
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  getAll(data, parameters, warn = FALSE)
  if (!all(catch_units_f %in% c(1, 2))) {
    stop("`catch_units_f` must contain only 1 (weight) or 2 (numbers).", call. = FALSE)
  }
  if (is.null(bias_adj_y)) bias_adj_y <- rep(1.0, n_year)
  fy <- first_yr_catch - first_yr + 1
  n_age1 <- n_age - 1
  S_a <- exp(-M_a / n_season)
  number_ysa <- array(0, dim = c(n_year + 1, n_season, n_age))
  number_ysa[1, 1,] <- init_number_a
  spawning_biomass_y <- numeric(n_year + 1)
  spawning_biomass_y[1] <- sum(number_ysa[1, 1,] * spawning_potential_a)
  number0_ysa <- array(0, dim = c(n_year + 1, n_season, n_age))
  number0_ysa[1, 1,] <- init_number0_a
  spawning_biomass0_y <- numeric(n_year + 1)
  spawning_biomass0_y[1] <- sum(number0_ysa[1, 1,] * spawning_potential_a)
  hrate_ysa  <- array(0, dim = c(n_year + 1, n_season, n_age))
  hrate_ysfa  <- array(0, dim = c(n_year + 1, n_season, n_fishery, n_age))
  catch_pred_fya <- array(0, dim = c(n_fishery, n_year, n_age))
  catch_pred_ysf <- array(0, dim = c(n_year, n_season, n_fishery))
  lp_penalty <- 0
  eps_denom <- 1e-6
  F_f <- numeric(n_fishery)
  h_rate_fa <- array(0, dim = c(n_fishery, n_age))
  f_weight <- which(catch_units_f == 1)
  f_numbers <- which(catch_units_f != 1)
  
  for (y in seq_len(n_year)) {
    for (s in seq_len(n_season)) {
      if (y >= fy) {
        F_f[] <- 0
        h_rate_fa[] <- 0
        N_ys <- number_ysa[y, s,]

        for (f in f_weight) {
          if (catch_obs_ysf[y, s, f] > 0) {
            sel_N <- N_ys * sel_fya[f, y,]
            Nsum <- sum(sel_N * weight_fya[f, y,]) + eps_denom
            F_f[f] <- catch_obs_ysf[y, s, f] / Nsum
            h_rate_fa[f,] <- F_f[f] * sel_fya[f, y,]
          }
        }
        for (f in f_numbers) {
          if (catch_obs_ysf[y, s, f] > 0) {
            sel_N <- N_ys * sel_fya[f, y,]
            Nsum <- sum(sel_N) + eps_denom
            F_f[f] <- catch_obs_ysf[y, s, f] / Nsum
            h_rate_fa[f,] <- F_f[f] * sel_fya[f, y,]
          }
        }

        sum_F <- sum(F_f)
        tmp <- posfun(x = 1 - sum_F, eps = 0.001)
        lp_penalty <- lp_penalty + tmp$penalty
        hrate_ysfa[y, s,,] <- h_rate_fa
        hrate_ysa[y, s,] <- colSums(h_rate_fa)

        for (f in f_weight) {
          if (catch_obs_ysf[y, s, f] > 0) {
            catch_at_age_fs <- h_rate_fa[f,] * N_ys
            catch_pred_fya[f, y,] <- catch_pred_fya[f, y,] + catch_at_age_fs
            catch_pred_ysf[y, s, f] <- sum(catch_at_age_fs * weight_fya[f, y,])
          }
        }
        for (f in f_numbers) {
          if (catch_obs_ysf[y, s, f] > 0) {
            catch_at_age_fs <- h_rate_fa[f,] * N_ys
            catch_pred_fya[f, y,] <- catch_pred_fya[f, y,] + catch_at_age_fs
            catch_pred_ysf[y, s, f] <- sum(catch_at_age_fs)
          }
        }
      }
      if (s < n_season) {
        number_ysa[y, s + 1,] <- number_ysa[y, s,] * (1 - hrate_ysa[y, s,]) * S_a
        number0_ysa[y, s + 1,] <- number0_ysa[y, s,] * S_a
      }
    }

    number_ysa[y + 1, 1, 2:n_age] <- number_ysa[y, n_season, 1:n_age1] * (1 - hrate_ysa[y, n_season, 1:n_age1]) * S_a[1:n_age1]
    number_ysa[y + 1, 1, n_age] <- number_ysa[y + 1, 1, n_age] + (number_ysa[y, n_season, n_age] * (1 - hrate_ysa[y, n_season, n_age]) * S_a[n_age])
    spawning_biomass_y[y + 1] <- sum(number_ysa[y + 1, 1,] * spawning_potential_a)
    number0_ysa[y + 1, 1, 2:n_age] <- number0_ysa[y, n_season, 1:n_age1] * S_a[1:n_age1]
    number0_ysa[y + 1, 1, n_age] <- number0_ysa[y + 1, 1, n_age] + (number0_ysa[y, n_season, n_age] * S_a[n_age])
    spawning_biomass0_y[y + 1] <- sum(number0_ysa[y + 1, 1,] * spawning_potential_a)

    number_ysa[y + 1, 1, 1] <- .opal_v6_recruitment(sbio = spawning_biomass_y[y + 1], rdev = rdev_y[y], B0 = B0, alpha = alpha, beta = beta, sigma_r = sigma_r, bias_adj = bias_adj_y[y])
    number0_ysa[y + 1, 1, 1] <- .opal_v6_recruitment(sbio = spawning_biomass0_y[y + 1], rdev = rdev_y[y], B0 = B0, alpha = alpha, beta = beta, sigma_r = sigma_r, bias_adj = bias_adj_y[y])
  }
  static_depletion_y <- spawning_biomass_y / B0
  dynamic_depletion_y <- spawning_biomass_y / spawning_biomass0_y
  
  REPORT(catch_pred_ysf)
  REPORT(catch_pred_fya)
  REPORT(hrate_ysa)
  REPORT(hrate_ysfa)
  REPORT(number0_ysa)
  REPORT(spawning_biomass_y)
  REPORT(spawning_biomass0_y)
  REPORT(static_depletion_y)
  REPORT(dynamic_depletion_y)
  ADREPORT(spawning_biomass_y)
  ADREPORT(spawning_biomass0_y)
  ADREPORT(static_depletion_y)
  ADREPORT(dynamic_depletion_y)
  
  return(list(number_ysa = number_ysa, number0_ysa = number0_ysa, lp_penalty = lp_penalty,
              catch_pred_fya = catch_pred_fya,
              hrate_ysfa = hrate_ysfa, hrate_ysa = hrate_ysa,
              catch_pred_ysf = catch_pred_ysf,
              spawning_biomass_y = spawning_biomass_y,
              spawning_biomass0_y = spawning_biomass0_y,
              static_depletion_y = static_depletion_y,
              dynamic_depletion_y = dynamic_depletion_y))
}

#' Harvest rate calculation
#'
#' Computes age-specific harvest rates by fishery for a single year-season
#' combination, using a Pope-type exploitation fraction.
#'
#' \code{weight_fya} is passed as an explicit argument (not read from
#' \code{data}) so that AD gradients propagate correctly if growth parameters
#' are estimated in the future.
#'
#' @param data A \code{list} of model data.  Must contain: \code{n_fishery},
#'   \code{n_age}, \code{catch_obs_ysf}, \code{catch_units_f}.
#' @param y Integer. Year index (1-based).
#' @param s Integer. Season index (1-based).
#' @param number_ysa Numeric array \code{[n_year+1, n_season, n_age]}.
#'   Current numbers-at-age.
#' @param sel_fya Numeric array \code{[n_fishery, n_year, n_age]}.
#'   Selectivity at age by fishery and year.
#' @param weight_fya Numeric array \code{[n_fishery, n_year, n_age]}. Mean
#'   weight at age by fishery and year.  Passed explicitly so AD gradients
#'   propagate if growth is ever estimated.
#' @return A named list with:
#' \describe{
#'   \item{h_rate_fa}{Harvest rate array \code{[n_fishery, n_age]}.}
#'   \item{h_rate_a}{Total harvest rate vector (length \code{n_age}).}
#'   \item{penalty}{Penalty from \code{\link{posfun}} for harvest-rate constraint.}
#' }
#' @importFrom RTMB ADoverload colSums
#' @export
#'
get_harvest_rate <- function(data, y, s, number_ysa, sel_fya, weight_fya) {
  "[<-" <- ADoverload("[<-")
  n_fishery <- data$n_fishery
  n_age <- data$n_age
  catch_obs_ysf <- data$catch_obs_ysf
  catch_units_f <- data$catch_units_f
  if (!all(catch_units_f %in% c(1, 2))) {
    stop("`catch_units_f` must contain only 1 (weight) or 2 (numbers).", call. = FALSE)
  }
  eps_denom <- 1e-6
  F_f <- numeric(n_fishery)
  h_rate_fa <- array(0, dim = c(n_fishery, n_age))
  for (f in seq_len(n_fishery)) {
    if (catch_obs_ysf[y, s, f] > 0) {
      if (catch_units_f[f] == 1) { # weight
        Nsum <- sum(number_ysa[y, s,] * sel_fya[f, y,] * weight_fya[f, y,]) + eps_denom
      } else if (catch_units_f[f] == 2) { # numbers
        Nsum <- sum(number_ysa[y, s,] * sel_fya[f, y,]) + eps_denom
      }
      F_f[f] <- catch_obs_ysf[y, s, f] / Nsum
      h_rate_fa[f,] <- F_f[f] * sel_fya[f, y,]
    }
  }
  sum_F <- sum(F_f)
  tmp <- posfun(x = 1 - sum_F, eps = 0.001)
  h_rate_a <- colSums(h_rate_fa)
  return(list(h_rate_fa = h_rate_fa, h_rate_a = h_rate_a, penalty = tmp$penalty))
}
