# Needs part B2 (`301-fits`).
# Topic 8: opal_check(), opal_diagnose() and catch that is not taken (design sections 6 and 7;
# ENGINE-SPEC R26, R29, R53).

s301_checks <- c("initial_equilibrium", "harvest_penalty", "population", "mortality", "maturity",
                 "spawning_potential", "weight", "selectivity", "steepness", "recruitment",
                 "spawning_output", "depletion", "harvest", "catch_reconstruction",
                 "catch_observations_valid")

s301_failed <- function(x) {
  if (inherits(x, "opal_config")) x <- s301_object(x)
  d <- s301_quiet(opal_diagnose(x))
  checks <- d$checks
  expect_identical(d$passes, all(checks))
  names(checks)[!checks]
}

# A model with one fixed number changed by hand.
s301_with <- function(parameter, value, row) {
  cfg <- s301_config()
  at <- which(cfg$parameters$parameter == parameter)[row]
  cfg$parameters$init[at] <- value
  cfg
}

# One fishery, one catch in step 1, when 280 fish are there. `hmax` = catch / 280.
s301_one_catch <- function(catch) s301_config(catch = c(catch, 0, 0, 0, 0))

test_that("a sound model passes every check, under both presets (section 6)", {
  for (preset in c("default", "legacy")) {
    d <- s301_quiet(opal_diagnose(s301_object(s301_config(preset = preset))))
    expect_setequal(names(d$checks), s301_checks)
    expect_identical(unname(d$checks), rep(TRUE, 15L), info = preset)
    expect_true(d$passes)
  }
  fit <- s301_quiet(opal_check(s301_fit(s301_config())))
  expect_true(fit$validation$fit$passes)
  expect_identical(fit$validation$fit$metrics$status, "converged")
})

test_that("each check of an input fails alone in a model that breaks it (section 6)", {
  # opal_setup() takes these numbers. None of them changes a catch in numbers or a survival.
  expect_identical(s301_failed(s301_with("steepness", 1.05, 1)), "steepness")
  expect_identical(s301_failed(s301_with("maturity", 1.5, 3)), "maturity")
  # The oldest class, so a check that reads the first class only passes and is noticed here.
  expect_identical(s301_failed(s301_with("weight", -1, 3)), "weight")
  expect_identical(s301_failed(s301_with("fecundity", -0.1, 2)), "spawning_potential")
})

test_that("a high initial F fails the initial state and nothing else (section 6, R23)", {
  # F = 3 in the initial state only: there is no catch. Survivorship falls to 1, 0.8 e^-3,
  # 0.4 e^-6 / (1 - 0.6 e^-3), spawning output per recruit to 0.085 from 6.6. The equilibrium
  # needs alpha > beta / 0.085, and 109 < 60 / 0.085: the floor and its penalty act.
  x <- exp(-3)
  per_recruit <- 2 * 0.8 * x + 5 * 0.4 * x^2 / (1 - 0.6 * x)
  expect_lt(300 / 2.75, 60 / per_recruit)
  cfg <- s301_quiet(initial_state(s301_config(catch = rep(0, 5)), initial_f = c(a = 3)))
  expect_identical(s301_failed(cfg), "initial_equilibrium")
  # Half of the limit of steepness 0.75 is no problem.
  low <- s301_quiet(initial_state(s301_config(catch = rep(0, 5)), initial_f = c(a = 0.1)))
  expect_length(s301_failed(low), 0L)
})

test_that("a catch just cut by the cap fails by the catch lost and by the penalty (R26, R29, R53)", {
  # Corrected: the test took the penalty to be 0 up to a rate of 0.999. It is smooth, and at 0.995
  # it is 0.001 * log(1 + exp(-4))^2 = 3.29e-7 (R29), above its tolerance of 1e-10. And the harvest
  # rate has 1e-6 in its denominator (section 5), which the test's cap left out.
  # The factor is 1 / (1 + 0.001 log(1 + exp(-4.31))) = 1 - 1.3e-5: more is lost than 1e-6.
  hmax <- 0.995 * 280 / (280 + 1e-6)
  factor <- s301_cap(hmax)
  expect_gt(1 - factor, 1.2e-5)
  expect_lt(1 - factor, 1.5e-5)
  x <- s301_object(s301_one_catch(0.995 * 280))
  expect_setequal(s301_failed(x), c("harvest_penalty", "catch_reconstruction"))
  penalty <- 0.001 * log(1 + exp(-4))^2
  expect_equal(penalty, 3.29e-7, tolerance = 2e-3)
  expect_equal(opal_diagnose(x)$metrics$total_penalty, penalty, tolerance = 1e-4)
  report <- opal_report(x)
  expect_equal(report$catch_not_taken[1] / (0.995 * 280), 1 - factor * 280 / (280 + 1e-6),
               tolerance = 1e-4)
  expect_equal(report$cap[1], factor, tolerance = 1e-12)
  # At 0.96 the factor is 1 to rounding.
  expect_length(s301_failed(s301_one_catch(0.96 * 280)), 0L)
  # The tolerance is an argument. The penalty still fails, so the check itself is asked.
  loose <- opal_diagnose(x, catch_tolerance = 1e-4)
  expect_true(loose$checks[["catch_reconstruction"]])
  expect_false(loose$checks[["harvest_penalty"]])
  expect_false(loose$passes)
})

test_that("a catch above the fish: the share by hand (R26, R29, R53)", {
  # 350 fish are to be taken from 280: hmax = 1.25.
  x <- s301_object(s301_one_catch(350))
  failed <- s301_failed(x)
  expect_true(all(c("harvest", "harvest_penalty", "catch_reconstruction") %in% failed))
  report <- opal_report(x)
  hmax <- 350 / (280 + 1e-6)
  factor <- s301_cap(hmax)
  expect_equal(report$cap[1], factor, tolerance = 1e-10)
  # The rate that is asked for, before the cap. After it, it would be 0.9993.
  expect_equal(report$largest_harvest_rate[1], hmax, tolerance = 1e-10)
  # The model takes catch * V / (V + 1e-6) * cap: all but 0.07% of the 280, so 20.1% is missing.
  not_taken <- 350 - 280 * hmax * factor
  expect_equal(report$catch_not_taken[1], not_taken, tolerance = 1e-9)
  expect_equal(not_taken / 350, 0.2005, tolerance = 1e-2)
  # posfun(1 - 1.25): (0.001 + 0.25)^2 / 0.001. The lost-catch term is 0 at V = 280.
  expect_equal(unname(report$objective_terms["penalty"]), 0.251^2 / 0.001, tolerance = 1e-6)
})

test_that("the check of the harvest rate reads it before the cap (section 6)", {
  # 279.72 of 280 fish: a rate of 0.999. 280.28 fish: 1.001, although no more than 280 are taken.
  below <- s301_object(s301_one_catch(0.999 * 280))
  above <- s301_object(s301_one_catch(1.001 * 280))
  expect_true(opal_diagnose(below)$checks[["harvest"]])
  expect_false(opal_diagnose(above)$checks[["harvest"]])
  expect_equal(opal_report(below)$largest_harvest_rate[1], 0.999, tolerance = 1e-8)
  expect_equal(opal_report(above)$largest_harvest_rate[1], 1.001, tolerance = 1e-8)
  # Two fleets ask for 168 fish each, a rate of 0.6 by fleet. The same fish are meant, so the rate
  # at age is 1.2. A program that looks at one fleet at a time passes this.
  both <- s301_object(s301_config(catch = c(168, 0, 0, 0, 0), fleets = c("a", "b")))
  expect_equal(opal_report(both)$largest_harvest_rate[1], 1.2, tolerance = 1e-8)
  expect_false(opal_diagnose(both)$checks[["harvest"]])
})

test_that("the fit names the fleet, the year and the percentage of the catch (R53)", {
  given <- s301_said(fit <- opal_fit(s301_object(s301_one_catch(350))), "fit_catch_not_taken")
  expect_length(given, 1L)
  expect_match(given, "2001", fixed = TRUE)
  expect_match(given, "\\ba\\b")
  # 100 * (350 - 280 * 0.9993) / 350 = 20.06, with two significant digits 20.
  expect_match(given, "(^|[^0-9.])20 ?%")
  expect_no_match(given, "200[2-5]")
  # Above and below the limit of 1e-6 of the catch: rates of 0.995 (1.3e-5) and 0.98 (4e-12).
  small <- s301_said(opal_fit(s301_object(s301_one_catch(0.995 * 280))), "fit_catch_not_taken")
  expect_length(small, 1L)
  # 1.335e-5 of the catch is 0.001335%: two significant digits, not two decimals.
  expect_match(small, "(0\\.0013|1\\.3e-0?3) ?%")
  expect_lt(1 - s301_cap(0.98), 1e-7)
  expect_length(s301_said(opal_fit(s301_object(s301_one_catch(0.98 * 280))),
                          "fit_catch_not_taken"), 0L)
  # The old engine has no such message.
  expect_length(s301_said(opal_fit(s301_object(s301_one_catch(350), engine = "0.2.0")),
                          "fit_catch_not_taken"), 0L)
})

# Fleet "b" selects fish around age 10 in a stock of three ages: 1 / (1 + 19^(10 - age)). Its
# catch is tiny, so it does not change the stock.
s301_blind_sel <- 1 / (1 + 19^(10 - 1:3))

s301_blind_fleet <- function(years = 5L) {
  cfg <- s301_config(catch = rep(20, years), value = rep(1, 5), fleets = c("a", "b"))
  cfg$data$catch$value[cfg$data$catch$fleet == "b"] <- 1e-7
  s301_quiet(parameter_values(cfg, "selectivity", version = "b",
                              slot = c("a50", "a95_minus_a50"), init = c(10, 1)))
}

test_that("a fleet that finds no fish fails by the penalty, and is named (R29, R53)", {
  x <- s301_object(s301_blind_fleet())
  walk <- s301_walk(catch = rep(20, 5))
  V <- vapply(walk$N, function(N) sum(N * s301_blind_sel), 0)
  expect_equal(V[1], 1.2e-7, tolerance = 0.05)
  # The missing 9e-8 is below the tolerance of the reconstruction, which divides by
  # pmax(1, catch); the rate at age is tiny. Only the lost-catch term sees it.
  expect_identical(s301_failed(x), "harvest_penalty")
  excess <- log((V + 1e-6) / (V + 1e-24)) - 1e-6
  expect_equal(unname(opal_report(x)$objective_terms["penalty"]), sum(excess^2 / 0.001),
               tolerance = 1e-6)
  given <- s301_said(opal_fit(x), "fit_catch_not_taken")
  expect_length(given, 1L)
  expect_match(given, "\\bb\\b")
  # "Whatever the reason": it is not catch * (1 - cap), which is 0 here. 1e-6 / (V + 1e-6), with two
  # significant digits, is 90% in the first year and 92% in the last.
  expect_identical(signif(100 * 1e-6 / (V[c(1, 5)] + 1e-6), 2), c(90, 92))
  expect_match(given, "(^|[^0-9.])90 ?%")
  expect_match(given, "(^|[^0-9.])92 ?%")
})

test_that("the message lists the worst five and counts the rest (section 7)", {
  walk <- s301_walk(catch = rep(20, 7))
  V <- vapply(walk$N, function(N) sum(N * s301_blind_sel), 0)
  worst <- 2000 + order(V)[1:5]
  others <- setdiff(2001:2007, worst)
  # The fifth and sixth are apart, so rounding does not decide.
  expect_gt(diff(sort(V)[5:6]) / sort(V)[5], 1e-3)
  given <- s301_said(opal_fit(s301_object(s301_blind_fleet(7L))), "fit_catch_not_taken")
  expect_length(given, 1L)
  for (year in worst) expect_match(given, as.character(year), fixed = TRUE)
  for (year in others) expect_no_match(given, as.character(year), fixed = TRUE)
  expect_match(given, "2 more", fixed = TRUE)
})

test_that("a fit that is not at its optimum fails by the gradient (help of opal_check())", {
  # 0.01 from the optimum the slope is 0.01 * 256.25, the sum of 1 / sd^2.
  fit <- s301_fit(s301_config())
  opt <- fit$fit$opt
  opt$par <- opt$par + 0.01
  opt$objective <- opt$objective + 256.25 * 0.01^2 / 2
  y <- s301_quiet(opal_attach_fit(s301_object(s301_config()), opt))
  record <- y$validation$fit
  expect_false(record$passes)
  expect_equal(record$metrics$max_gradient, 2.5625, tolerance = 1e-6)
  expect_true(all(record$metrics$biology$checks))
  # An objective that is not that of the point is refused.
  opt$objective <- opt$objective + 0.1
  expect_error(s301_quiet(opal_attach_fit(s301_object(s301_config()), opt)),
               class = "opal_attach_eval_error")
})
