# Needs part B2 (`301-fits`).
# Topic 4: fits whose answer is known (ENGINE-SPEC sections 4 and 6; R30, R33, R35, R52).

value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)

test_that("the hand model has round numbers", {
  walk <- s301_walk()
  expect_equal(walk$N[[1]], c(100, 80, 100), tolerance = 1e-12)
  # One step by hand. Harvest rate 40 / 280 = 1 / 7; survivors 100 * 6/7 * 0.8 = 68.571 and
  # 80 * 6/7 * 0.5 + 100 * 6/7 * 0.6 = 85.714; spawning output 2 * 68.571 + 5 * 85.714 = 565.71.
  # alpha = 4 * 0.75 * 100 / 2.75, beta = 660 * 0.25 / 2.75 = 60.
  expect_equal(walk$SB[2], 565.7142857, tolerance = 1e-8)
  expect_equal(walk$N[[2]], c(300 / 2.75 * 565.7142857 / 625.7142857, 480 / 7, 600 / 7),
               tolerance = 1e-8)
  # Without catch the stock stays where it is (invariant 11).
  still <- s301_walk(catch = rep(0, 5))
  expect_equal(still$V, rep(280, 5), tolerance = 1e-12)
  expect_equal(still$SB, rep(660, 6), tolerance = 1e-12)
})

test_that("catchability is the weighted mean of the log ratios (section 6)", {
  fit <- s301_fit(s301_config())
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd)
  expect_named(fit$fit$opt$par, "log_cpue_q")
  # Notices weights 1 / sd instead of 1 / sd^2, and an index taken after the catch.
  expect_equal(s301_par(fit, "log_cpue_q"), by_hand$log_q, tolerance = 1e-7, scale = 1)
  # The constants of the density are kept: only the index is in this objective.
  expect_equal(fit$fit$opt$objective, by_hand$index, tolerance = 1e-9, scale = 1)
  # The second derivative of a normal in its mean: the sum of 1 / sd^2 = 100+25+25+100+6.25.
  H <- opal_rtmb(fit, fresh = TRUE)$he(fit$fit$opt$par)
  expect_equal(as.numeric(H), 256.25, tolerance = 1e-8)
  terms <- opal_report(fit)$objective_terms
  expect_setequal(names(terms), c("recruitment", "initial_recruitment", "prior", "penalty",
                                  "index", "length_composition", "weight_composition"))
  expect_equal(unname(terms["index"]), by_hand$index, tolerance = 1e-9, scale = 1)
  expect_equal(unname(terms[names(terms) != "index"]), rep(0, 6))
})

test_that("a prior is one more observation of log q (sections 6 and 5.9)", {
  cfg <- s301_lognormal(s301_config(), "catchability", 2, 0.1)
  fit <- s301_fit(cfg)
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd, median = 2, prior_sd = 0.1)
  # Notices a prior centred on the median instead of its log, and a Jacobian.
  expect_equal(s301_par(fit, "log_cpue_q"), by_hand$log_q, tolerance = 1e-7, scale = 1)
  expect_equal(fit$fit$opt$objective, by_hand$total, tolerance = 1e-9, scale = 1)
  H <- opal_rtmb(fit, fresh = TRUE)$he(fit$fit$opt$par)
  expect_equal(as.numeric(H), 356.25, tolerance = 1e-8)
  terms <- opal_report(fit)$objective_terms
  expect_equal(unname(terms["prior"]), s301_normal(by_hand$log_q, log(2), 0.1),
               tolerance = 1e-7, scale = 1)
  expect_equal(sum(terms), fit$fit$opt$objective, tolerance = 1e-10)
})

test_that("a biomass index and a catch in weight use weight at age (section 4.2)", {
  # Biomass 1 * 100 + 3 * 80 + 4 * 100 = 740 at the start.
  catch <- c(100, 150, 200, 150, 50)
  walk <- s301_walk(catch = catch, w = c(1, 3, 4))
  expect_equal(walk$V[1], 740, tolerance = 1e-12)
  fit <- s301_fit(s301_config(catch = catch, units = "t"))
  by_hand <- s301_q_by_hand(walk$V, value, sd)
  expect_equal(s301_par(fit, "log_cpue_q"), by_hand$log_q, tolerance = 1e-7, scale = 1)
  expect_equal(fit$fit$opt$objective, by_hand$index, tolerance = 1e-9, scale = 1)
  # The numbers by step of the report are those before the catch of the step.
  numbers <- opal_report(fit)$numbers
  for (s in 1:5) {
    expect_equal(as.numeric(numbers[s, , 1]), walk$N[[s]], tolerance = 1e-9, info = paste(s))
  }
  expect_equal(as.numeric(opal_report(fit)$spawning_output), walk$SB, tolerance = 1e-9)
  expect_equal(as.numeric(opal_report(fit)$spawning_output_unfished), rep(660, 6),
               tolerance = 1e-9)
})

test_that("an exact index gives back the B0 it was made with (sections 4 and 5)", {
  # The index is the prediction at B0 = 660 and q = 1, so there the residuals are 0.
  eta <- function(log_B0) s301_log_pred(s301_walk(log_B0)$V)
  cfg <- s301_config(value = exp(eta(log(660))), estimate = "B0")
  cfg <- s301_quiet(parameter_values(cfg, "B0", init = 500, lower = 350))
  fit <- s301_fit(cfg)
  expect_equal(s301_par(fit, "log_B0"), log(660), tolerance = 1e-6, scale = 1)
  expect_equal(fit$fit$opt$objective, sum(log(sd)) + 2.5 * log(2 * pi), tolerance = 1e-9,
               scale = 1)
  # At residuals of 0 the second derivative is the sum of (slope / sd)^2. The slopes come from
  # the hand model by central differences.
  slope <- (eta(log(660) + 1e-5) - eta(log(660) - 1e-5)) / 2e-5
  H <- opal_rtmb(fit, fresh = TRUE)$he(fit$fit$opt$par)
  expect_equal(1 / sqrt(as.numeric(H)), 1 / sqrt(sum((slope / sd)^2)), tolerance = 1e-5)
})

test_that("a penalised fit of B0, q and the deviations is that of the hand model (R33, R35)", {
  free <- c("B0", "catchability", "recruitment_deviation")
  cfg <- s301_lognormal(s301_config(estimate = free, rec_lambda = 1), "B0", 800, 0.5)
  cfg <- s301_quiet(parameter_values(cfg, "B0", lower = 350))
  fit <- s301_fit(cfg)
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  by_hand <- s301_optimum(s301_tape(joint))
  expect_equal(fit$fit$opt$objective, by_hand$objective, tolerance = 1e-8, scale = 1)
  for (name in c("log_B0", "log_cpue_q", "rdev_y")) {
    expect_equal(s301_par(fit, name), unname(by_hand$par[names(by_hand$par) == name]),
                 tolerance = 1e-5, scale = 1, info = name)
  }
  # A model without the bias adjustment has another optimum, so the test above sees it.
  without <- s301_optimum(s301_tape(s301_joint(prior = list(log_B0 = c(log(800), 0.5)))))
  expect_gt(abs(without$par[["log_B0"]] - by_hand$par[["log_B0"]]), 0.01)
})

test_that("deviations that no data touch integrate to 1 (Laplace, closed form)", {
  # The only index value is in step 1, before any deviation acts. A normal density integrates
  # to 1, so the marginal objective is that of the index alone.
  cfg <- s301_config(value = 1.3, sd = 0.1, rec_lambda = 1,
                     estimate = c("catchability", "recruitment_deviation"))
  cfg <- s301_lognormal(cfg, "catchability", 2, 0.1)
  # q: two observations with one SD, log(1.3) and log(2). One index row, so its centre is itself.
  by_hand <- s301_q_by_hand(280, 1.3, 0.1, median = 2, prior_sd = 0.1)
  expect_equal(by_hand$log_q, if (s301_centred()) (log(1.3) + log(2)) / 2 else
    (log(1.3 / 280) + log(2)) / 2, tolerance = 1e-7)
  fit <- s301_fit(s301_random(cfg), newton_steps = 0L)
  expect_named(fit$fit$opt$par, "log_cpue_q")
  expect_equal(s301_par(fit, "log_cpue_q"), by_hand$log_q, tolerance = 1e-5, scale = 1)
  expect_equal(fit$fit$opt$objective, by_hand$total, tolerance = 1e-8, scale = 1)
  expect_equal(fit$fit$parameters$rdev_y, rep(0, 5), tolerance = 1e-6, scale = 1)
  # Penalised, the density at 0 stays: five times log(0.6) + log(2 pi) / 2.
  penalised <- s301_fit(cfg)
  expect_equal(penalised$fit$opt$objective,
               by_hand$total + 5 * (log(0.6) + 0.5 * log(2 * pi)), tolerance = 1e-8, scale = 1)

  # A weight of 0.25 multiplies the log density (section 6). Its integral, for each deviation, is
  # (2 pi sigma^2)^(-lambda / 2) * sqrt(2 pi sigma^2 / lambda).
  weighted <- s301_fit(s301_random(weights(cfg, "recruitment", lambda = 0.25)), newton_steps = 0L)
  v <- 2 * pi * 0.6^2
  expect_equal(weighted$fit$opt$objective,
               by_hand$total + 5 * (0.125 * log(v) - 0.5 * log(v / 0.25)), tolerance = 1e-8,
               scale = 1)
})

test_that("a fixed deviation that is not 0 is in the density of recruitment (R33 until #361)", {
  # Nothing but q is estimated. The deviation of step 2 is 0.4. Corrected: the test took a bias
  # adjustment of 0, but parameter_values() sets it to 1 for a fixed deviation that is not 0
  # (its help, #359). So the recruits that enter step 3 are exp(0.4 - 0.6^2 / 2) = exp(0.22)
  # times those of the curve. With the row set back to 0 by hand they are exp(0.4) times those,
  # as the test had it.
  cfg <- s301_config(rec_lambda = 1)
  cfg <- s301_quiet(parameter_values(cfg, "recruitment_deviation", index = 2, init = 0.4,
                                     estimate = FALSE))
  row <- which(cfg$parameters$parameter == "recruitment_bias_adjustment" &
                 cfg$parameters$index == 2)
  expect_identical(cfg$parameters$init[row], 1)
  zero <- cfg
  zero$parameters$init[row] <- 0
  # Five densities with SD 0.6: 5 * (log(0.6) + log(2 pi) / 2) + 0.4^2 / (2 * 0.36) = 2.262787.
  density <- 5 * (log(0.6) + 0.5 * log(2 * pi)) + 0.16 / 0.72
  expect_equal(density, 2.262787, tolerance = 1e-5)
  for (case in list(list(cfg = cfg, b = 1), list(cfg = zero, b = 0))) {
    fit <- s301_fit(case$cfg)
    b <- c(0, case$b, 0, 0, 0)
    by_hand <- s301_q_by_hand(s301_walk(rdev = c(0, 0.4, 0, 0, 0), b = b)$V, value, sd)
    terms <- opal_report(fit)$objective_terms
    expect_lt(abs(terms[["recruitment"]] - density), 1e-9)
    expect_lt(abs(s301_par(fit, "log_cpue_q") - by_hand$log_q), 1e-7)
    expect_lt(abs(fit$fit$opt$objective - (by_hand$index + density)), 1e-8)
    # The deviation acts on the stock, so a wrong step is seen, and so is the other adjustment.
    late <- s301_walk(rdev = c(0, 0, 0.4, 0, 0), b = b[c(1, 3, 2, 4, 5)])$V
    other <- s301_walk(rdev = c(0, 0.4, 0, 0, 0), b = c(0, 1 - case$b, 0, 0, 0))$V
    expect_gt(abs(by_hand$index - s301_q_by_hand(s301_walk()$V, value, sd)$index), 0.1)
    expect_gt(abs(by_hand$index - s301_q_by_hand(late, value, sd)$index), 0.1)
    expect_gt(abs(by_hand$index - s301_q_by_hand(other, value, sd)$index), 0.1)
  }
})

test_that("with data on the deviations the marginal likelihood is that of a bare tape", {
  free <- c("B0", "catchability", "recruitment_deviation")
  cfg <- s301_lognormal(s301_config(estimate = free, rec_lambda = 1), "B0", 800, 0.5)
  cfg <- s301_quiet(parameter_values(s301_random(cfg), "B0", lower = 350))
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  tape <- s301_tape(joint, random = "rdev_y")
  x <- s301_quiet(opal_build(s301_object(cfg)))
  runtime <- opal_rtmb(x, fresh = TRUE)
  at <- list(c(log_B0 = log(660), log_cpue_q = 0), c(log_B0 = log(900), log_cpue_q = 0.2))
  for (p in at) {
    q <- p[names(runtime$par)]
    expect_equal(as.numeric(runtime$fn(q)), as.numeric(tape$fn(p)), tolerance = 1e-8, scale = 1)
    expect_equal(as.numeric(runtime$gr(q)), as.numeric(tape$gr(p))[match(names(q), names(p))],
                 tolerance = 1e-6, scale = 1)
  }
  fit <- s301_fit(x, newton_steps = 0L, n_passes = 3L)
  by_hand <- s301_optimum(tape)
  expect_equal(fit$fit$opt$objective, by_hand$objective, tolerance = 1e-7, scale = 1)
  expect_equal(s301_par(fit, "log_B0"), by_hand$par[["log_B0"]], tolerance = 1e-3, scale = 1)
  expect_equal(s301_par(fit, "log_cpue_q"), by_hand$par[["log_cpue_q"]], tolerance = 1e-3,
               scale = 1)
  # The deviations that are stored are the modes at the estimates.
  tape$fn(s301_named(fit$fit$opt$par, tape$par))
  expect_equal(fit$fit$parameters$rdev_y,
               unname(tape$env$last.par[names(tape$env$last.par) == "rdev_y"]),
               tolerance = 1e-5, scale = 1)
  # Penalised, the same model gives another B0, so the test sees what is integrated.
  penalised <- s301_optimum(s301_tape(joint))
  expect_gt(abs(penalised$par[["log_B0"]] - by_hand$par[["log_B0"]]), 0.005)
})
