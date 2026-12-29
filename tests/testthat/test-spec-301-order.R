# Needs part B2 (`301-fits`); the last test needs B3 (`301-names`).
# Topic 5: each estimated value has its own bound and its own name (design section 5, "Bounds").
#
# The only index value is in step 1, so nothing but its own density or prior acts on B0 and on
# the deviations: each goes to the end of its interval that is nearest to its centre. The
# intervals do not hold the centres, so the answer is one bound per element, all different.

s301_bounded_config <- function(random = FALSE) {
  cfg <- s301_config(value = 1.3, sd = 0.1, rec_lambda = 1,
                     estimate = c("B0", "catchability", "recruitment_deviation"))
  cfg <- s301_lognormal(cfg, "B0", 660, 0.5)
  set <- function(cfg, index, ...) {
    s301_quiet(parameter_values(cfg, "recruitment_deviation", index = index, ...))
  }
  cfg <- s301_quiet(parameter_values(cfg, "B0", init = 500, lower = 400, upper = 600))
  if (random) return(s301_random(cfg))
  cfg <- set(cfg, 1:2, init = 0.5, lower = 0.05, upper = 2)
  shared <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$index %in% 1:2
  cfg$parameters$share[shared] <- "first_two"
  cfg <- set(cfg, 3, init = 0.3, estimate = FALSE)
  cfg <- set(cfg, 4, init = 0.5, lower = 0.2, upper = 1)
  set(cfg, 5, init = -0.5, lower = -1, upper = -0.1)
}

# The objective at those bounds: index, prior of B0 and five densities. Until #361 the fixed
# deviation counts, and the shared one twice.
s301_bounded_objective <- function() {
  s301_q_by_hand(280, 1.3, 0.1)$index + s301_normal(log(600), log(660), 0.5) +
    s301_normal(c(0.05, 0.05, 0.3, 0.2, -0.1), 0, 0.6)
}

test_that("a shared, a fixed and three free deviations go to their own bounds (section 5)", {
  fit <- s301_fit(s301_bounded_config(), newton_steps = 0L)
  par <- fit$fit$opt$par
  expect_identical(sort(names(par)), c("log_B0", "log_cpue_q", rep("rdev_y", 3)))
  # Notices bounds taken by row of the bounds table: the fixed step 3 and the second element of
  # the shared pair have rows there and no element here.
  expect_equal(s301_par(fit, "rdev_y"), c(0.05, 0.2, -0.1), tolerance = 1e-7, scale = 1)
  expect_equal(s301_par(fit, "log_B0"), log(600), tolerance = 1e-7, scale = 1)
  expect_equal(s301_par(fit, "log_cpue_q"), s301_q_by_hand(280, 1.3, 0.1)$log_q,
               tolerance = 1e-5, scale = 1)
  expect_equal(fit$fit$opt$objective, s301_bounded_objective(), tolerance = 1e-7, scale = 1)
  # The whole vector, with the shared value twice and the fixed one in its place.
  expect_equal(fit$fit$parameters$rdev_y, c(0.05, 0.05, 0.3, 0.2, -0.1), tolerance = 1e-7,
               scale = 1)
})

test_that("the check names the values that are held at a bound (section 5)", {
  fit <- s301_fit(s301_bounded_config(), newton_steps = 0L)
  fit <- s301_quiet(opal_check(fit))
  at <- fit$validation$fit$metrics$at_bounds
  # The deviations are held at the lower, lower and upper end, B0 at its upper end.
  expect_equal(nrow(at), 4L)
  rdev <- at[grepl("^rdev_y", at$parameter), ]
  expect_equal(sort(rdev$bound_value), c(-0.1, 0.05, 0.2), tolerance = 1e-12)
  expect_identical(rdev$bound[order(rdev$bound_value)], c("upper", "lower", "lower"))
  B0 <- at[at$parameter == "log_B0", ]
  expect_identical(B0$bound, "upper")
  expect_equal(B0$bound_value, log(600), tolerance = 1e-12)
  # The slope there: of the prior on log B0, (log(600) - log(660)) / 0.5^2.
  expect_equal(B0$gradient, log(600 / 660) / 0.25, tolerance = 1e-6, scale = 1)
  # The slope of a deviation is x / sigma^2. Until #361 the shared one counts for both elements.
  expect_equal(rdev$gradient[order(rdev$bound_value)], c(-0.1, 2 * 0.05, 0.2) / 0.36,
               tolerance = 1e-5, scale = 1)
  expect_identical(fit$validation$fit$metrics$status, "converged at bounds")
})

test_that("random effects leave the bounds of the others in their places (section 5)", {
  fit <- s301_fit(s301_bounded_config(random = TRUE), newton_steps = 0L)
  expect_setequal(names(fit$fit$opt$par), c("log_B0", "log_cpue_q"))
  expect_equal(s301_par(fit, "log_B0"), log(600), tolerance = 1e-7, scale = 1)
  expect_equal(s301_par(fit, "log_cpue_q"), s301_q_by_hand(280, 1.3, 0.1)$log_q,
               tolerance = 1e-5, scale = 1)
  # The deviations are integrated without bounds: the marginal is that of index and prior.
  expect_equal(fit$fit$opt$objective,
               s301_q_by_hand(280, 1.3, 0.1)$index + s301_normal(log(600), log(660), 0.5),
               tolerance = 1e-7, scale = 1)
})

test_that("the order of the rows and the share label change no value (R19, invariant 8)", {
  cfg <- s301_bounded_config()
  turned <- cfg
  turned$parameters <- turned$parameters[rev(seq_len(nrow(turned$parameters))), ]
  row.names(turned$parameters) <- NULL
  turned$parameters$share[turned$parameters$share %in% "first_two"] <- "another_name"
  fit <- s301_fit(turned, newton_steps = 0L)
  expect_equal(fit$fit$parameters$rdev_y, c(0.05, 0.05, 0.3, 0.2, -0.1), tolerance = 1e-7,
               scale = 1)
  expect_equal(s301_par(fit, "log_B0"), log(600), tolerance = 1e-7, scale = 1)
  expect_equal(s301_par(fit, "log_cpue_q"), s301_q_by_hand(280, 1.3, 0.1)$log_q,
               tolerance = 1e-5, scale = 1)
  expect_equal(fit$fit$opt$objective, s301_bounded_objective(), tolerance = 1e-7, scale = 1)
})

test_that("two indices have each their own q and bounds (section 5)", {
  # Index "early" is the same survey with values of its own; q of "cpue" is held at its bound.
  cfg <- s301_config(value = 1.3, sd = 0.1)
  data <- cfg$data
  data$indices <- rbind(data$indices, data$indices)
  data$indices$index[2] <- "another"
  data$indices$value[2] <- 5
  two <- s301_quiet(opal_config(opal_data(data), dt = 1, catch_method = "harvest_rate",
                                biology = biology(
    natural_mortality = -log(c(0.8, 0.5, 0.6)),
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 3),
    growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.75, n_age = 3)))
  two <- s301_quiet(form(two, "selectivity_age", form = "logistic"))
  two$parameters$estimate <- FALSE
  two$parameters$prior <- "none"
  two$parameters$prior_par1 <- two$parameters$prior_par2 <- NA_real_
  two <- s301_quiet(parameter_values(two, "selectivity", slot = "a50", init = -20))
  two <- s301_quiet(parameter_values(two, "catchability", version = "cpue", init = 1, lower = 0.5,
                                     upper = 1.2, estimate = TRUE))
  two <- s301_quiet(parameter_values(two, "catchability", version = "another", init = 1,
                                     lower = 0.1, upper = 50, estimate = TRUE))
  skip_if_not(s301_centred())
  fit <- s301_fit(two, newton_steps = 0L)
  # One row per index: centred, q is the value itself. 1.3 is above the bound of 1.2.
  # Changed: opal_estimates(), which names them, comes with part B3 of #301, and the test with it
  # then. Until then both are read from the fitted parameters. Which is which is asked of the
  # table that setup makes of the configuration: it numbers the versions by name, not by row.
  versions <- fit$engine_inputs$versions
  q_of <- versions$name[versions$quantity == "catchability"]
  expect_setequal(q_of, c("cpue", "another"))
  q <- stats::setNames(exp(fit$fit$parameters$log_cpue_q), q_of)
  expect_lt(abs(q[["cpue"]] - 1.2), 1e-6)
  expect_lt(abs(q[["another"]] - 5), 1e-4)
  # Each bound stands beside its own parameter, also in the object.
  k <- names(fit$fit$opt$par) == "log_cpue_q"
  expect_equal(stats::setNames(exp(fit$bounds$lower[k]), q_of),
               c(cpue = 0.5, another = 0.1)[q_of], tolerance = 1e-12)
  expect_equal(stats::setNames(exp(fit$bounds$upper[k]), q_of),
               c(cpue = 1.2, another = 50)[q_of], tolerance = 1e-12)
})
