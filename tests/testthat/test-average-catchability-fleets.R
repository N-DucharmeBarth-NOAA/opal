# Averaging over catchability (#444) with a composition likelihood for each fleet (#300): weights,
# residuals and simulation.

test_that("an averaged q goes with a likelihood for each fleet: fit, weights and residuals (#300)", {
  fits <- lapply(c(averaged = "auto", outside = "no"), function(average) {
    s301_quiet(opal_fit(s301_object(ac_by_fleet(average)), check = FALSE))
  })
  expect_identical(fits$averaged$engine_inputs$averaged, "log_cpue_q")
  # The weights are those of the joint objective, with the averaged q at its fitted value.
  weights <- lapply(fits, opal_data_weights)
  lengths <- weights$averaged[weights$averaged$component == "length_composition", ]
  expect_identical(lengths$distribution, c("dirichlet_multinomial", "multinomial"))
  expect_equal(weights$averaged$nll, weights$outside$nll, tolerance = 1e-3)
  q <- exp(fits$averaged$fit$last_par_best[["log_cpue_q"]])
  inputs <- .opal_object_inputs(fits$averaged)
  seen <- .opal_engine(fits$averaged$fit$parameters, inputs)$vulnerable
  expect_equal(weights$averaged$nll[weights$averaged$component == "index"],
               -sum(stats::dnorm(inputs$index_obs, log(q * seen), 0.2, log = TRUE)),
               tolerance = 1e-6)
  expect_equal(attr(weights$averaged, "marginal"), fits$averaged$fit$opt$objective, tolerance = 1e-8)
  # The residuals of both fleets hardly depend on the averaging; only the first index value goes.
  osa <- lapply(fits, function(fit) {
    opal_derived(s301_quiet(opal_osa(fit, method = "one_step", progress = FALSE)), "osa")$residuals
  })
  expect_identical(which(osa$averaged$include != osa$outside$include), 1L)
  expect_match(osa$averaged$reason[1], "^informs catchability")
  for (fleet in c("a", "b")) {
    k <- osa$averaged$type == "length" & osa$averaged$fleet == fleet & osa$averaged$include
    expect_gt(sum(k), 30)
    expect_gt(stats::cor(osa$averaged$residual[k], osa$outside$residual[k]), 0.995)
  }
  # The fast ones take the averaged q at the draw too.
  drawn <- opal_derived(s301_quiet(opal_osa(fits$averaged, method = "draw", progress = FALSE)), "osa")
  expect_identical(drawn$random_effects$parameter, c(rep("rdev_est", 5), "log_cpue_q"))
  expect_true(all(is.finite(drawn$residuals$residual[drawn$residuals$include])))
})

test_that("simulate() keeps an averaged q and draws a random sigma_r, with a likelihood for each fleet", {
  drawn <- lapply(c(averaged = "auto", outside = "no"), function(average) {
    cfg <- s301_quiet(priors(ac_by_fleet(average), "sigma_r", prior = "lognormal", par1 = 0.5,
                             par2 = 0.4))
    cfg <- s301_quiet(parameter_values(cfg, "sigma_r", init = 0.5, estimate = TRUE, random = TRUE))
    # Without a prior there is nothing to draw q from.
    k <- cfg$parameters$parameter == "catchability"
    cfg$parameters$prior[k] <- "none"
    cfg$parameters$prior_par1[k] <- cfg$parameters$prior_par2[k] <- NA_real_
    r <- opal_rtmb(s301_object(cfg), fresh = TRUE)
    set.seed(1)
    s301_quiet(r$simulate())
  })
  expect_false("log_cpue_q" %in% names(drawn$averaged))
  expect_true(all(c("log_sigma_r", "rdev_est", "index_obs", "comp_obs") %in% names(drawn$averaged)))
  # The same numbers give the same stock and data as with a q that is no random effect.
  expect_equal(drawn$averaged, drawn$outside, tolerance = 1e-10)
  # The deviations have the SD that was drawn with them.
  set.seed(1)
  log_sigma_r <- stats::rnorm(1, log(0.5), 0.4)
  expect_equal(drawn$averaged$log_sigma_r, log_sigma_r)
  expect_equal(drawn$averaged$rdev_est, stats::rnorm(5, 0, exp(log_sigma_r)))
})
