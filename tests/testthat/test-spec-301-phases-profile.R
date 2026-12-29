# The tests of phases need part B2 (`301-fits`), those of opal_profile() part C.
# Topic 6: constants that come from the map (design section 5, R9; ENGINE-SPEC R35).

free <- c("B0", "catchability", "recruitment_deviation")
value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
five <- 5 * (log(0.6) + 0.5 * log(2 * pi))  # the density of five deviations of 0

s301_phased_config <- function(mapped_only) {
  cfg <- s301_config(estimate = free, rec_lambda = 1)
  cfg <- s301_lognormal(cfg, "B0", 800, 0.5)
  cfg <- setting(cfg, "prior_mapped_only", mapped_only)
  cfg <- s301_quiet(parameter_values(cfg, "B0", init = 500, lower = 350, phase = 2))
  s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2))
}

test_that("prior_mapped_only leaves out the prior of a fixed value only (R9)", {
  value_of <- function(mapped_only) {
    cfg <- s301_lognormal(s301_config(), "steepness", 0.75, 0.1)
    cfg <- s301_lognormal(cfg, "catchability", 1, 1)
    x <- s301_quiet(opal_build(s301_object(setting(cfg, "prior_mapped_only", mapped_only))))
    as.numeric(opal_rtmb(x)$fn(0))
  }
  # The density of steepness at its median: log(0.1) + log(2 pi) / 2.
  expect_equal(value_of(FALSE) - value_of(TRUE), log(0.1) + 0.5 * log(2 * pi),
               tolerance = 1e-9, scale = 1)
})

test_that("what a phase holds keeps its prior, density and bias adjustment (R9)", {
  # Phase 1 estimates q alone. B0 is held at 500, the deviations at 0 with b = 1: recruitment is
  # exp(-0.18) times the curve. A program that takes the held deviations for fixed ones has b = 0,
  # one that makes the constants from the phase's map loses the prior of B0.
  walk <- s301_walk(log_B0 = log(500), b = rep(1, 5))
  q <- s301_q_by_hand(walk$V, value, sd)
  first <- q$index + five + s301_normal(log(500), log(800), 0.5)
  wrong_b <- s301_q_by_hand(s301_walk(log_B0 = log(500))$V, value, sd)
  expect_gt(abs(wrong_b$index - q$index), 0.01)
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  last <- s301_optimum(s301_tape(joint))
  for (mapped_only in c(TRUE, FALSE)) {
    fit <- s301_fit(s301_phased_config(mapped_only))
    records <- opal_phase_records(fit)
    expect_equal(nrow(records), 2L)
    expect_identical(records$n_free[1], 1L)
    expect_equal(records$objective[1], first, tolerance = 1e-6, scale = 1,
                 info = paste("prior_mapped_only", mapped_only))
    at <- records$par[[1]]
    expect_equal(at[["log_cpue_q"]], q$log_q, tolerance = 1e-4, scale = 1)
    expect_equal(at[["log_B0"]], log(500), tolerance = 1e-12)
    # The last phase estimates everything: the optimum of a fit in one phase.
    expect_equal(fit$fit$opt$objective, last$objective, tolerance = 1e-7, scale = 1)
    expect_equal(s301_par(fit, "log_B0"), last$par[["log_B0"]], tolerance = 1e-5, scale = 1)
  }
})

test_that("random deviations are held before the last phase and integrated in it (opal_fit())", {
  cfg <- s301_random(s301_phased_config(TRUE))
  fit <- s301_fit(cfg, newton_steps = 0L, n_passes = 3L)
  q <- s301_q_by_hand(s301_walk(log_B0 = log(500), b = rep(1, 5))$V, value, sd)
  # Phase 1 is the joint objective at deviations of 0 (help of opal_fit()).
  expect_equal(opal_phase_records(fit)$objective[1],
               q$index + five + s301_normal(log(500), log(800), 0.5), tolerance = 1e-6, scale = 1)
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  last <- s301_optimum(s301_tape(joint, random = "rdev_y"))
  expect_equal(fit$fit$opt$objective, last$objective, tolerance = 1e-6, scale = 1)
})
