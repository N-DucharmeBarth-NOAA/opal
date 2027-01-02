# Tests for selectivity integration into opal_model
library(RTMB)

# Test selectivity configuration in data ----

test_that("data includes all required selectivity elements", {
  # Load the complete assessment data object
  wcpo_bet_data <- get_data("wcpo_bet")
  
  # Verify selectivity type configuration
  expect_true("sel_type_f" %in% names(wcpo_bet_data))
  expect_equal(length(wcpo_bet_data$sel_type_f), wcpo_bet_data$n_fishery)
  expect_true(all(wcpo_bet_data$sel_type_f %in% c(1L, 2L)))
  
  # Verify scalar length-bin fields
  expect_true("len_bin_start" %in% names(wcpo_bet_data))
  expect_true("len_bin_width" %in% names(wcpo_bet_data))
  expect_true("n_len" %in% names(wcpo_bet_data))
  
  # Derived bin vectors should match expected values
  len_lower <- seq(wcpo_bet_data$len_bin_start, by = wcpo_bet_data$len_bin_width, 
                   length.out = wcpo_bet_data$n_len)
  len_upper <- len_lower + wcpo_bet_data$len_bin_width
  len_mid   <- len_lower + wcpo_bet_data$len_bin_width / 2
  
  expect_equal(length(len_lower), wcpo_bet_data$n_len)
  expect_true(all(len_upper > len_lower))
  
  # Bins should cover bigeye tuna size range
  expect_true(min(len_lower) <= 20)
  expect_true(max(len_upper) >= 200)
})

# Test par_sel parameter structure ----

test_that("par_sel has correct structure and dimensions", {
  # Create test SS3 parameters
  ss3_selex_pars <- matrix(NA, nrow = 15, ncol = 6)
  
  # F01-F07: Longline fleets (double-normal)
  for (f in 1:7) {
    ss3_selex_pars[f, ] <- c(100, -5, 0, 0, -999, 9)
  }
  
  # F08-F09: Purse seine fleets (double-normal)
  for (f in 8:9) {
    ss3_selex_pars[f, ] <- c(40, -5, 0, 0, -999, -9)
  }
  
  # F10: Domestic misc fisheries (double-normal)
  ss3_selex_pars[10, ] <- c(40, -5, 0, 0, 0, -999)
  
  # F11: Domestic handline (logistic)
  ss3_selex_pars[11, ] <- c(100, 10, NA, NA, NA, NA)
  
  # F12-F14: PL and JP PS (double-normal)
  for (f in 12:14) {
    ss3_selex_pars[f, ] <- c(40, -5, 0, 0, -999, -9)
  }
  
  # F15: Index fishery (logistic)
  ss3_selex_pars[15, ] <- c(100, 10, NA, NA, NA, NA)
  
  # Selectivity types
  sel_type_f <- rep(2L, 15)
  sel_type_f[c(11, 15)] <- 1L
  
  # Length bins
  sel_lengths <- seq(11, 199, by = 2)
  
  # Convert to RTMB parameterization
  par_sel <- convert_ss3_selex_to_rtmb(
    ss3_pars = ss3_selex_pars,
    sel_type_f = sel_form_names(sel_type_f),
    sel_lengths = sel_lengths
  )
  
  # Verify structure
  expect_true(is.matrix(par_sel))
  expect_equal(dim(par_sel), c(15, 6))
  expect_true(all(is.finite(par_sel)))
})

# Test priors include par_sel ----

test_that("get_priors includes selectivity parameters", {
  par_sel <- matrix(0, nrow = 15, ncol = 6)
  par_sel[3, 6] <- -495
  
  parameters <- list(
    log_B0 = 13,
    log_h = log(0.8),
    log_sigma_r = log(0.6),
    log_cpue_q = log(1),
    cpue_creep = 0,
    log_cpue_tau = log(0.2),
    log_cpue_omega = log(1),
    rdev_y = rnorm(268, 0, 0.1),
    par_sel = par_sel
  )
  
  priors <- get_priors(parameters)
  
  expect_true("par_sel" %in% names(priors))
  expect_equal(priors$par_sel$type, "normal")
  expect_equal(dim(priors$par_sel$par1), dim(par_sel))
  expect_equal(priors$par_sel$par1[1, 1], 0)
  expect_equal(priors$par_sel$par1[3, 6], -495)
  expect_equal(priors$par_sel$par2, 2)
})

# Test model globals include selectivity functions ----

test_that("opal_globals includes selectivity functions", {
  globals <- opal_globals()
  
  expect_true(".opal_v6_selectivity" %in% names(globals))
  expect_true("sel_logistic" %in% names(globals))
  expect_true("sel_double_normal" %in% names(globals))
  expect_true("get_pla" %in% names(globals))
})
