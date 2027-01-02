utils::globalVariables(c(
  "log_B0", "log_h", "log_sigma_r", "sigma_r", 
  "log_cpue_q", "log_cpue_omega",  
  "cpue_creep",
  "rdev_y", 
  "par_sel",
  "log_L1", "log_L2", "log_k", "log_k_mult", "k_mult_ages",
  "growth_plus_group_adjust", "log_CV1", "log_CV2",
  "growth_sd_model", "growth_cv_hold", "log_SD1", "log_SD2",
  "growth_model", "growth_age_offset", "richards_b",
  "log_L0", "log_rmax", "log_k_gc", "t50_gc",
  "n_age", "min_age", "max_age", 
  "first_yr", "last_yr", "first_yr_catch", "n_year", "n_season", "n_fishery",
  "M",
  "A1", "A2", "lw_a", "lw_b", "maturity", "fecundity", "len_bin_start", "len_bin_width",
  "length_m50", "length_m95", "length_mu_ysa", "length_sd_a",
  "removal_switch_f", "alk_ysal", "dl_yal", "catch_obs_ysf", "af_sliced_ysfa",
  "cpue_switch", "cpue_data", "n_index",
  "lf_switch", "lf_year", "lf_season", "lf_fishery", "lf_minbin", "lf_maxbin", "lf_obs", "lf_n",
  "lf_var_adj", "lf_addtocomp", "lf_n_int", "lf_n_int_fi",
  "lf_scheme_edges", "lf_rebin_s", "lf_scheme", "lf_nbins_i",
  "wf_switch", "wf_obs_flat", "wf_obs_ints", "wf_obs_prop",
  "wf_n_f", "wf_fishery_f", "wf_fishery", "wf_year", "wf_n",
  "wf_minbin", "wf_maxbin", "wf_rebin_matrix", "n_wf", "n_wt",
  "wt_bin_start", "wt_bin_width",
  "log_wf_tau", "wf_addtocomp", "wf_n_int", "wf_n_int_fi",
  "wf_scheme_edges", "wf_rebin_s", "wf_scheme", "wf_nbins_i",
  "priors", "lambdas", "sel_fa_external", "sel_basis_f"
))

#' The opal globals
#' 
#' @return a \code{list} of functions, and the objects they read, to be passed to \code{sample_sparse_tmb} when doing MCMC.
#' @export
#' 
opal_globals <- function() {
  list(
    posfun = posfun, 
    do_dynamics = do_dynamics,
    log1pexp = log1pexp,
    log_2pow_m1 = log_2pow_m1,
    get_growth = get_growth,
    .growth_vb = .growth_vb,
    .growth_richards = .growth_richards,
    .growth_cessation = .growth_cessation,
    .is_growth_model = .is_growth_model,
    .validate_growth_options = .validate_growth_options,
    get_sd_at_age = get_sd_at_age,
    .hold_outside = .hold_outside,
    .is_growth_sd_model = .is_growth_sd_model,
    get_weight_at_length = get_weight_at_length,
    get_maturity_at_age = get_maturity_at_age,
    resolve_bio_vector = resolve_bio_vector,
    .opal_v6_selectivity = .opal_v6_selectivity,
    .validate_sel_basis = .validate_sel_basis,
    .opal_option_names = .opal_option_names,
    .opal_option_codes = .opal_option_codes,
    .opal_form_codes = .opal_form_codes,
    .opal_forms = .opal_forms,
    .opal_enumerate = .opal_enumerate,
    .opal_warn = .opal_warn,
    .opal_abort = .opal_abort,
    .opal_check_form_count = .opal_check_form_count,
    .opal_condition = .opal_condition,
    sel_logistic = sel_logistic,
    sel_double_normal = sel_double_normal,
    sel_double_richards = sel_double_richards,
    sel_length = sel_length,
    get_pla = get_pla,
    get_initial_numbers = get_initial_numbers, 
    .opal_v6_recruitment = .opal_v6_recruitment,
    get_harvest_rate = get_harvest_rate, 
    get_length_like = get_length_like, 
    get_weight_like = get_weight_like,
    rebin_counts = rebin_counts,
    rebin_matrix = rebin_matrix,
    .opal_matmul = .opal_matmul,
    get_cpue_like = get_cpue_like, 
    get_lambdas = get_lambdas,
    .opal_validate_lambdas = .opal_validate_lambdas,
    .opal_weight_likelihood = .opal_weight_likelihood,
    get_recruitment_prior = get_recruitment_prior, 
    evaluate_priors = evaluate_priors,
    .opal_validate_priors = .opal_validate_priors,
    .opal_ddirmult = .opal_ddirmult,
    .opal_dmultinom = .opal_dmultinom,
    .opal_ddirichlet = .opal_ddirichlet,
    .opal_dcounts_osa = .opal_dcounts_osa,
    .opal_osa_scale = .opal_osa_scale)
}

#' The opal model
#' 
#' Obtain the negative log-likelihood (NLL) value from the opal model.
#' 
#' @param parameters a \code{list} of parameter values.
#' @param data a \code{list} of data inputs.
#' @return the negative log-likelihood (NLL) value.
#' @importFrom RTMB ADoverload getAll REPORT ADREPORT
#' @export
#' 
opal_model <- function(parameters, data) {
  "[<-" <- ADoverload("[<-")
  "c" <- ADoverload("c")
  "diag<-" <- ADoverload("diag<-")
  getAll(data, parameters, warn = FALSE)
  lam <- get_lambdas(data)
  has_init_rdev_a <- exists("init_rdev_a", inherits = FALSE) && !is.null(init_rdev_a)
  has_init_bias_adj_a <- exists("init_bias_adj_a", inherits = FALSE) && !is.null(init_bias_adj_a)
  if (!exists("cpue_switch", inherits = FALSE)) cpue_switch <- 0L
  if (!exists("lf_switch", inherits = FALSE)) lf_switch <- 0L
  if (!exists("n_lf", inherits = FALSE)) n_lf <- 0L
  if (!exists("lf_addtocomp", inherits = FALSE)) lf_addtocomp <- 1e-08
  if (!exists("wf_switch", inherits = FALSE)) wf_switch <- 0L
  if (!exists("n_wf", inherits = FALSE)) n_wf <- 0L
  if (!exists("wf_addtocomp", inherits = FALSE)) wf_addtocomp <- 1e-08
  if (!exists("log_init_F_f", inherits = FALSE)) log_init_F_f <- rep(log(1e-8), n_fishery)
  if (!has_init_rdev_a) init_rdev_a <- NULL
  if (!exists("bias_adj_y", inherits = FALSE)) bias_adj_y <- rep(1.0, n_year)
  if (!has_init_bias_adj_a) init_bias_adj_a <- NULL
  if (!exists("sex_ratio", inherits = FALSE)) sex_ratio <- rep(1.0, n_age)
  
  # Growth module ----

  # Module 1: Mean length-at-age ("vonB" = Schnute VB, "richards",
  # "cessation"). Growth ages are 1, ..., n_age (the get_growth() default
  # min_age) for all three.
  growth_model <- if (exists("growth_model", inherits = FALSE)) growth_model else "vonB"

  if (identical(growth_model, "cessation")) {
    mu_a <- get_growth(
      n_age, A1, A2, growth_model = "cessation",
      L0 = exp(log_L0), log_rmax = log_rmax, log_k_gc = log_k_gc, t50 = t50_gc,
      age_offset = if (exists("growth_age_offset", inherits = FALSE)) growth_age_offset else 0
    )
    # No L1/L2 parameters: CVs refer to the predicted lengths at A1 and A2.
    L_ref1 <- mu_a[A1]
    L_ref2 <- mu_a[A2]
  } else {
    # Back-transform growth/variability parameters
    L1 <- exp(log_L1)
    L2 <- exp(log_L2)
    mu_a <- get_growth(
      n_age, A1, A2, L1, L2, log_k,
      log_k_mult = if (exists("log_k_mult", inherits = FALSE)) log_k_mult else NULL,
      k_mult_ages = if (exists("k_mult_ages", inherits = FALSE)) k_mult_ages else NULL,
      plus_group_adjust = if (exists("growth_plus_group_adjust", inherits = FALSE)) growth_plus_group_adjust else FALSE,
      growth_model = growth_model,
      b = if (identical(growth_model, "richards")) richards_b else NULL
    )
    L_ref1 <- L1
    L_ref2 <- L2
  }

  # Module 2: SD of length-at-age. "cv" (default): CV linear in mean length
  # (SS3 CV_Growth_Pattern 0). "sd": SD linear in mean length, held constant
  # below A1 and from A2 (SS3 CV_Growth_Pattern 2). `growth_cv_hold`: so is the CV.
  growth_sd_model <- if (exists("growth_sd_model", inherits = FALSE)) growth_sd_model else "cv"
  if (identical(growth_sd_model, "sd")) {
    sd_a <- get_sd_at_age(mu_a, L_ref1, L_ref2, sd_model = "sd",
                          log_SD1 = log_SD1, log_SD2 = log_SD2, A1 = A1, A2 = A2)
  } else {
    hold <- exists("growth_cv_hold", inherits = FALSE) && isTRUE(growth_cv_hold)
    sd_a <- get_sd_at_age(mu_a, L_ref1, L_ref2, log_CV1, log_CV2,
                          A1 = if (hold) A1, A2 = if (hold) A2)
  }

  # Shared PLA — computed once and reused for weight, maturity, selectivity
  pla <- get_pla(len_lower, len_upper, mu_a, sd_a)

  # Module 3: Weight-at-age ----
  # If a pre-computed weight vector is supplied in the data , use it directly via resolve_bio_vector.
  # This allows age-basis vectors (length n_age) to pass through unchanged,
  # or length-basis vectors (length n_len) to be converted via the PLA.
  # Otherwise, derive weight-at-age internally from the length-weight
  # relationship and the PLA.
  if (exists("weight", inherits = FALSE)) {
    weight_a <- resolve_bio_vector(weight, n_age, n_len, pla, "weight")
  } else {
    wt_at_len <- get_weight_at_length(len_mid, lw_a, lw_b)
    weight_a <- c(t(pla) %*% wt_at_len)
  }

  # Replicate weight across fisheries and years (AD-safe: use loop + [<- overload)
  weight_fya_mod <- array(0, dim = c(n_fishery, n_year, n_age))
  for (f in seq_len(n_fishery)) {
    for (y in seq_len(n_year)) {
      weight_fya_mod[f, y, ] <- weight_a
    }
  }

  # Module 4: Resolve biology vectors to age-basis via PLA ----
  # Accepts either age-basis (length n_age) or length-basis (length n_len)
  # vectors. Length-basis vectors are converted using: vec_a = t(pla) %*% vec_l
  maturity_a <- resolve_bio_vector(maturity, n_age, n_len, pla, "maturity")
  M_a <- resolve_bio_vector(M, n_age, n_len, pla, "M")
  fecundity_a <- resolve_bio_vector(fecundity, n_age, n_len, pla, "fecundity")
  sex_ratio_a <- resolve_bio_vector(sex_ratio, n_age, n_len, pla, "sex_ratio")

  # Spawning potential-at-age ----
  # If a pre-computed spawning_potential vector is supplied in the data (e.g.,
  # platoon-weighted and sex-ratio-adjusted average from SS3), use it directly
  # via resolve_bio_vector.
  #
  # Otherwise, compute spawning potential from its components:
  #   spawning_potential_a = sex_ratio_a * maturity_a * fecundity_a
  # where sex_ratio is the fraction female at age (typically 0.5 for all ages).
  # This requires a sex_ratio vector in the data object.
  if (exists("spawning_potential", inherits = FALSE)) {
    spawning_potential_a <- resolve_bio_vector(spawning_potential, n_age, n_len, pla, "spawning_potential")
  } else {
    spawning_potential_a <- sex_ratio_a * maturity_a * fecundity_a
  }
  
  # Selectivity ----
  if (exists("sel_fa_external", inherits = FALSE) && !is.null(sel_fa_external)) {
    sel_dims <- dim(sel_fa_external)
    if (is.null(sel_dims)) {
      stop("'sel_fa_external' must be a matrix or 3-D array.")
    } else if (length(sel_dims) == 2L) {
      if (!all(dim(sel_fa_external) == c(n_fishery, n_age))) {
        stop("'sel_fa_external' must have dimensions [n_fishery, n_age].")
      }
      sel_fya <- array(0, dim = c(n_fishery, n_year, n_age))
      for (f in seq_len(n_fishery)) {
        for (y in seq_len(n_year)) {
          sel_fya[f, y, ] <- sel_fa_external[f, ]
        }
      }
    } else if (length(sel_dims) == 3L) {
      if (!all(sel_dims == c(n_fishery, n_year, n_age))) {
        stop("'sel_fa_external' must have dimensions [n_fishery, n_year, n_age].")
      }
      sel_fya <- sel_fa_external
    } else {
      stop("'sel_fa_external' must be a matrix or 3-D array.")
    }
  } else {
    # mu_a and sd_a from growth module so AD gradients propagate if growth is estimated.
    # Age-based fisheries (sel_basis_f == 2) evaluate their curve on age_a instead.
    sel_min_age <- if (exists("min_age", inherits = FALSE)) min_age else 1L
    sel_age_a <- seq(sel_min_age, by = 1, length.out = n_age)
    sel_fya <- .opal_v6_selectivity(data, par_sel, pla, len_mid, age_a = sel_age_a)
  }
  
  # Main population loop ----
  
  B0 <- exp(log_B0)
  h <- exp(log_h)
  sigma_r <- exp(log_sigma_r)
  # Recruitment priors come before the dynamics: under obj$simulate() these
  # dnorm() calls fill the random deviations, which must precede any use.
  # `fixed_deviations` (.opal_fixed_deviations()) are kept, not drawn.
  if (!exists("fixed_deviations", inherits = FALSE)) fixed_deviations <- NULL
  lp_rec <- get_recruitment_prior(rdev_y, sigma_r, fixed_deviations$rdev_y)
  # simulate() returns a simulated block itself, so it is not reported as well.
  # Asked here, because the prior below fills the block.
  init_rdev_simulated <- inherits(init_rdev_a, "simref")
  if (has_init_rdev_a) {
    lp_init_rec <- get_recruitment_prior(init_rdev_a, sigma_r, fixed_deviations$init_rdev_a)
  } else {
    lp_init_rec <- 0
  }
  init_F_f <- exp(log_init_F_f)
  init <- get_initial_numbers(B0 = B0, h = h, M_a = M_a, spawning_potential_a = spawning_potential_a,
                              init_F_f = init_F_f, sel_fa = sel_fya[, 1, ],
                              n_season = n_season,
                              init_rdev_a = init_rdev_a, sigma_r = sigma_r,
                              init_bias_adj_a = init_bias_adj_a)
  R0 <- init$R0
  alpha <- init$alpha
  beta <- init$beta
  
  dyn <- do_dynamics(data, parameters,
                     B0 = B0, R0 = R0, alpha = alpha, beta = beta, h = h, sigma_r = sigma_r,
                     M_a = M_a, spawning_potential_a = spawning_potential_a, weight_fya = weight_fya_mod,
                     init_number_a = init$Ninit, init_number0_a = init$Ninit0,
                     sel_fya = sel_fya, bias_adj_y = bias_adj_y)
  
  number_ysa <- dyn$number_ysa
  lp_init_penalty <- init$lp_penalty
  lp_penalty <- dyn$lp_penalty + lp_init_penalty
  catch_pred_fya <- dyn$catch_pred_fya
  comp_pred_fya <- catch_pred_fya
  for (f in seq_len(n_fishery)) {
    if (sum(catch_obs_ysf[, , f]) <= 0) {
      for (y in seq_len(n_year)) {
        comp_pred_fya[f, y, ] <- number_ysa[y, 1, ] * sel_fya[f, y, ]
      }
    }
  }
  
  # plot(spawning_biomass_y)
  # plot(rowSums(dyn$number_ysa[,1,]))
  # plot(catch_obs_ysf - catch_pred_ysf)
  # points(catch_pred_ysf, pch = 2, col = 2)
  
  # Priors ----
  
  if (exists("priors", inherits = FALSE) && !is.null(priors) && length(priors) > 0) {
    if (isTRUE(lam$prior_mapped_only) &&
        !isTRUE(attr(priors, "opal_mapped_only_resolved"))) {
      warning("`lambdas$prior_mapped_only` is TRUE, but the priors were not ",
              "resolved against the parameter map, so priors on mapped elements ",
              "still count. Build the model with opal_obj() and opal_build().",
              call. = FALSE)
    }
    lp_prior <- evaluate_priors(parameters, priors)
  } else {
    lp_prior <- 0
  }
  
  # Likelihoods ----
  
  # CPUE likelihood ----
  if (cpue_switch > 0) {
    lp_cpue <- get_cpue_like(cpue_data, parameters, number_ysa, sel_fya, weight_fya_mod,cpue_switch)
  } else {
    lp_cpue <- 0
  }
  
  # Length composition likelihood ----
  if (lf_switch > 0 && n_lf > 0) {
    if (!exists("lf_year_fi", inherits = FALSE)) lf_year_fi <- split(lf_year, lf_fishery)
    if (!exists("lf_n_fi", inherits = FALSE)) lf_n_fi <- split(lf_n, lf_fishery)
    if (!exists("lf_n_int_fi", inherits = FALSE)) lf_n_int_fi <- NULL
    lp_lf <- get_length_like(
      lf_obs_flat = lf_obs_flat,
      lf_obs_ints = lf_obs_ints,
      lf_obs_prop = lf_obs_prop,
      catch_pred_fya = comp_pred_fya,
      pla = pla,
      lf_n_f = lf_n_f,
      lf_fishery_f = lf_fishery_f,
      lf_year_fi = lf_year_fi,
      lf_n_fi = lf_n_fi,
      lf_minbin = lf_minbin,
      lf_maxbin = lf_maxbin,
      removal_switch_f = removal_switch_f,
      lf_switch = lf_switch,
      n_len = n_len,
      n_lf = n_lf, log_lf_tau = log_lf_tau,
      lf_addtocomp = lf_addtocomp,
      lf_n_int_fi = lf_n_int_fi,
      lf_rebin_s = if (exists("lf_rebin_s", inherits = FALSE)) lf_rebin_s else NULL,
      lf_scheme = if (exists("lf_scheme", inherits = FALSE)) lf_scheme else NULL,
      lf_nbins_i = if (exists("lf_nbins_i", inherits = FALSE)) lf_nbins_i else NULL
    )
  } else {
    lp_lf <- 0
  }
  # Weight composition likelihood ----
  if (wf_switch > 0 && n_wf > 0) {
    if (!exists("wf_year_fi", inherits = FALSE)) wf_year_fi <- split(wf_year, wf_fishery)
    if (!exists("wf_n_fi", inherits = FALSE)) wf_n_fi <- split(wf_n, wf_fishery)
    if (!exists("wf_n_int_fi", inherits = FALSE)) wf_n_int_fi <- NULL
    lp_wf <- get_weight_like(
      wf_obs_flat = wf_obs_flat,
      wf_obs_ints = wf_obs_ints,
      wf_obs_prop = wf_obs_prop,
      catch_pred_fya = comp_pred_fya,
      pla = pla,
      wf_rebin_matrix = wf_rebin_matrix,
      wf_n_f = wf_n_f,
      wf_fishery_f = wf_fishery_f,
      wf_year_fi = wf_year_fi,
      wf_n_fi = wf_n_fi,
      wf_minbin = wf_minbin,
      wf_maxbin = wf_maxbin,
      removal_switch_f = removal_switch_f,
      wf_switch = wf_switch,
      n_wt = n_wt,
      n_wf = n_wf,
      log_wf_tau = log_wf_tau,
      wf_addtocomp = wf_addtocomp,
      wf_n_int_fi = wf_n_int_fi,
      wf_rebin_s = if (exists("wf_rebin_s", inherits = FALSE)) wf_rebin_s else NULL,
      wf_scheme = if (exists("wf_scheme", inherits = FALSE)) wf_scheme else NULL,
      wf_nbins_i = if (exists("wf_nbins_i", inherits = FALSE)) wf_nbins_i else NULL
    )
  } else {
    lp_wf <- 0
  }
  # Per-observation lambdas follow the order of each likelihood vector: CPUE
  # rows, then composition rows grouped by fishery. Switched-off components
  # are a scalar 0 and need no weighting.
  lp_cpue_w <- lp_cpue
  if (cpue_switch > 0) {
    cpue_index <- if ("index" %in% names(cpue_data)) cpue_data$index else
      rep(1L, nrow(cpue_data))
    lp_cpue_w <- .opal_weight_likelihood(lp_cpue, lam$cpue[cpue_index])
  }
  lp_lf_w <- lp_lf
  if (lf_switch > 0 && n_lf > 0) {
    lp_lf_w <- .opal_weight_likelihood(lp_lf, lam$lf[rep(lf_fishery_f, lf_n_f)])
  }
  lp_wf_w <- lp_wf
  if (wf_switch > 0 && n_wf > 0) {
    lp_wf_w <- .opal_weight_likelihood(lp_wf, lam$wf[rep(wf_fishery_f, wf_n_f)])
  }
  lp_rec_w <- .opal_weight_likelihood(lp_rec, lam$rec)
  lp_init_rec_w <- .opal_weight_likelihood(lp_init_rec, lam$init_rec)
  lp_prior_w <- .opal_weight_likelihood(lp_prior, lam$prior)
  lp_penalty_w <- .opal_weight_likelihood(lp_penalty, lam$penalty)
  nll <- lp_prior_w + lp_penalty_w + lp_rec_w + lp_init_rec_w +
    sum(lp_cpue_w) + sum(lp_lf_w) + sum(lp_wf_w)
  
  # Reporting ----
  
  REPORT(number_ysa)
  REPORT(sel_fya)
  
  REPORT(lp_prior)
  REPORT(lp_penalty)
  REPORT(lp_init_penalty)
  REPORT(lp_rec)
  REPORT(lp_init_rec)
  REPORT(lp_cpue)
  REPORT(lp_lf)
  REPORT(lp_wf)
  lambdas <- lam
  REPORT(lambdas)
  REPORT(lp_prior_w)
  REPORT(lp_penalty_w)
  REPORT(lp_rec_w)
  REPORT(lp_init_rec_w)
  REPORT(lp_cpue_w)
  REPORT(lp_lf_w)
  REPORT(lp_wf_w)
  
  REPORT(B0)
  REPORT(R0)
  REPORT(alpha)
  REPORT(beta)
  REPORT(sigma_r)
  REPORT(maturity_a)
  REPORT(fecundity_a)
  REPORT(spawning_potential_a)
  REPORT(M_a)
  REPORT(weight_fya_mod)
  REPORT(init_F_f)
  if (!has_init_rdev_a) init_rdev_a <- rep(0.0, n_age)
  if (!init_rdev_simulated) REPORT(init_rdev_a)
  
  return(nll)
}
