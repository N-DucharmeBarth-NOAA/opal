# The bias adjustment of draws that are attached to an object: that of opal_mcmc(), or their own.

attached_samples <- function(draws) mcmc_with_bias(draws, NULL)$samples
attached_ramp <- c(0.1, 0.5, 0.9, 0.3, 0.7)
attached_model <- function() {
  s301_attach(s301_quiet(parameter_values(mcmc_config(), "recruitment_bias_adjustment",
                                          init = attached_ramp)))
}
# The mean spawning biomass over the draws, from opal and by hand with the adjustments `b`.
attached_biomass <- function(y) {
  opal_derived(s301_quiet(opal_posterior(y, "spawning_biomass")), "posterior")$reports$mean
}
biomass_by_hand <- function(draws, b) {
  unname(rowMeans(apply(draws, 1L, function(p) {
    s301_walk(log_B0 = p[["log_B0"]], rdev = p[sprintf("rdev_est[%d]", 1:5)], b = b)$SB
  })))
}

test_that("attached draws are evaluated with the adjustment of opal_mcmc(), not that of the fit", {
  x <- attached_model()
  draws <- mcmc_draws(x, n = 6L, sd = 0.2)
  full <- biomass_by_hand(draws, rep(1, 5))
  # The ramp of the fit would give other numbers.
  expect_gt(max(abs(biomass_by_hand(draws, attached_ramp) / full - 1)), 0.05)
  for (given in list(draws, attached_samples(draws), list(samples = attached_samples(draws)))) {
    said <- s301_said(y <- opal_attach_mcmc(x, given, check = FALSE), "mcmc_attached_bias")
    expect_match(said, paste("so the recruitment deviations have the one of opal_mcmc(), not that",
                             "of the penalised fit (mean 0.5, now 1). If they had another one"),
                 fixed = TRUE)
    expect_identical(y$mcmc$bias_adjustment, list(recruitment = rep(1, 5), initial = numeric()))
    expect_equal(attached_biomass(y), full, tolerance = 1e-6)
  }
  # As the draws of opal_mcmc() are, also when they come back as a list.
  sampled <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 2, num_samples = 5L, check = FALSE)
  m <- sampled$mcmc
  again <- mcmc_attach(x, list(samples = m$samples, warmup = m$warmup))
  expect_identical(attached_biomass(again), attached_biomass(sampled))
  fit <- opal_as_tmbfit(m)
  # The sampler of this test has no lp__.
  fit$samples <- fit$samples[, , m$par_names]
  expect_identical(mcmc_attach(x, fit)$mcmc$bias_adjustment, m$bias_adjustment)
  # Nothing is said when the fit has the same.
  plain <- s301_attach(mcmc_config())
  expect_length(s301_said(opal_attach_mcmc(plain, draws, check = FALSE), "mcmc_attached_bias"), 0L)
})

test_that("an adjustment that is given with the draws is used", {
  x <- attached_model()
  draws <- mcmc_draws(x, n = 6L, sd = 0.2)
  with_bias <- function(b) mcmc_with_bias(draws, b)
  # The one of the fit, as the help says it for draws of its own runtime.
  own <- list(recruitment = x$engine_inputs$settlement$bias_adjustment,
              initial = x$engine_inputs$initial_ages$bias_adjustment)
  said <- s301_said(y <- opal_attach_mcmc(x, with_bias(own), check = FALSE), "mcmc_attached_bias")
  expect_length(said, 0L)
  expect_equal(attached_biomass(y), biomass_by_hand(draws, attached_ramp), tolerance = 1e-6)
  other <- c(0, 0.25, 0.5, 0.75, 1)
  y <- mcmc_attach(x, with_bias(list(recruitment = other)))
  expect_identical(y$mcmc$bias_adjustment, list(recruitment = other, initial = numeric()))
  expect_equal(attached_biomass(y), biomass_by_hand(draws, other), tolerance = 1e-6)
  for (wrong in list(list(recruitment = 1), list(recruitment = c(Inf, rep(1, 4))), other,
                     list(recruitment = rep(-0.1, 5)), list(recruitment = c(NA, rep(1, 4))),
                     list(recruitment = rep("1", 5)), list(rec = rep(1, 5)), list(),
                     list(recruitment = rep(1, 5), initial = 1),
                     list(recruitment = rep(1, 5), recruits = 1))) {
    expect_error(opal_attach_mcmc(x, with_bias(wrong), check = FALSE),
                 "finite numbers, 0 or more: 5 for recruitment, one for each settlement, and 0 for",
                 class = "opal_mcmc_given_bias")
  }
  # The error for changed draws gives a list that keeps theirs.
  m <- mcmc_attach(x, with_bias(list(recruitment = other)))$mcmc
  m$samples[1] <- m$samples[1] + 0.01
  expect_error(opal_attach_mcmc(x, m), "bias_adjustment = mcmc$bias_adjustment)", fixed = TRUE,
               class = "opal_mcmc_changed")
  y <- mcmc_attach(x, list(samples = m$samples, warmup = m$warmup,
                           bias_adjustment = m$bias_adjustment))
  expect_identical(y$mcmc$bias_adjustment$recruitment, other)
})

test_that("the adjustment follows the weight and the prior, as in opal_mcmc()", {
  # Weight 4: the variance of the deviations is sigma_r^2 / 4. A prior of SD 0.3 beside sigma_r 0.6
  # and no weight: 0.3^2 / 0.6^2.
  cfg <- function(lambda) s301_config(estimate = c("catchability", "recruitment_deviation"),
                                      rec_lambda = lambda)
  prior <- s301_quiet(priors(cfg(0), "recruitment_deviation", prior = "normal", par1 = 0,
                             par2 = 0.3))
  # Weight 0.5: more than 1.
  for (case in list(list(cfg(4), 0.25), list(prior, 0.25), list(cfg(1), 1), list(cfg(0.5), 2))) {
    x <- s301_object(s301_quiet(parameter_values(case[[1]], "recruitment_bias_adjustment",
                                                 init = attached_ramp)))
    y <- mcmc_attach(x)
    expect_equal(y$mcmc$bias_adjustment$recruitment, rep(case[[2]], 5))
    sampled <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 1, num_samples = 2L, check = FALSE)
    expect_identical(y$mcmc$bias_adjustment, sampled$mcmc$bias_adjustment)
    # The list that the error for changed draws recommends.
    mcmc <- sampled$mcmc
    again <- mcmc_attach(x, list(samples = mcmc$samples, warmup = mcmc$warmup,
                                 bias_adjustment = mcmc$bias_adjustment))
    expect_identical(again$mcmc$bias_adjustment, mcmc$bias_adjustment)
  }
  # And by hand, with 2.
  draws <- mcmc_draws(x, n = 4L, sd = 0.1)
  by_hand <- rowMeans(apply(draws, 1L, function(p) {
    s301_walk(rdev = p[sprintf("rdev_est[%d]", 1:5)], b = rep(2, 5))$SB
  }))
  expect_equal(attached_biomass(mcmc_attach(x, draws)), unname(by_hand), tolerance = 1e-6)
  # Weight 2, so 0.5 for all, and a ramp with the same mean.
  x <- s301_object(s301_quiet(parameter_values(cfg(2), "recruitment_bias_adjustment",
                                               init = attached_ramp)))
  said <- s301_said(opal_attach_mcmc(x, mcmc_draws(x), check = FALSE), "mcmc_attached_bias")
  expect_match(said, "a penalised fit (4 of 5 values differ). If", fixed = TRUE)
  # Wrong names are an error before anything is said.
  wrong <- mcmc_draws(x)
  colnames(wrong)[1] <- "other"
  expect_identical(s301_conditions(opal_attach_mcmc(x, wrong))$class %in% "opal_mcmc_attached_bias",
                   FALSE)
  # opal_mcmc() refuses deviations without a density, so opal does not know theirs.
  x <- s301_object(s301_quiet(parameter_values(cfg(0), "recruitment_bias_adjustment",
                                               init = attached_ramp)))
  said <- s301_said(y <- opal_attach_mcmc(x, mcmc_draws(x), check = FALSE), "mcmc_attached_bias")
  expect_match(said, "opal_mcmc() does not sample this model, so they have that of the model. If",
               fixed = TRUE)
  expect_identical(y$mcmc$bias_adjustment$recruitment, attached_ramp)
})

test_that("the initial ages have their own, and random deviations are as in the fit", {
  ages <- function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    s301_random(parameter_values(cfg, "initial_bias_adjustment", init = 0.3))
  }
  x <- s301_object(deviation_config(ages))
  said <- s301_said(y <- opal_attach_mcmc(x, mcmc_draws(x, n = 2L), check = FALSE),
                    "mcmc_attached_bias")
  expect_match(said, paste("so the initial-age deviations have the one of opal_mcmc(), not that of",
                           "the configuration"), fixed = TRUE)
  sampled <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 1, num_samples = 2L, check = FALSE)
  expect_identical(y$mcmc$bias_adjustment, sampled$mcmc$bias_adjustment)
  expect_identical(y$mcmc$bias_adjustment$initial,
                   rep(1, length(x$engine_inputs$initial_ages$bias_adjustment)))
})

test_that("on the engine of 0.2.0 draws keep the adjustment of the data", {
  cfg <- s301_quiet(parameter_values(mcmc_config(), "recruitment_bias_adjustment",
                                     init = attached_ramp))
  x <- s301_object(cfg, engine = "0.2.0")
  new <- s301_object(cfg)
  draws <- mcmc_draws(new, n = 6L, sd = 0.2)
  names <- .opal_expand_parameter_names(names(s301_quiet(opal_rtmb(x))$par))
  given <- draws[, match(sub("rdev_y", "rdev_est", names), colnames(draws))]
  colnames(given) <- names
  said <- s301_conditions(y <- opal_attach_mcmc(x, given, check = FALSE))
  expect_false(any(grepl("bias", said$text)))
  # opal_mcmc() samples with it too.
  r <- opal_derived(opal_posterior(y, "spawning_biomass_y"), "posterior")$reports
  expect_equal(r$mean, biomass_by_hand(draws, attached_ramp), tolerance = 1e-6)
  expect_error(opal_attach_mcmc(x, list(samples = attached_samples(given),
                                        bias_adjustment = list(recruitment = rep(1, 5)))),
               "is for the new engine", class = "opal_mcmc_given_bias")
})
