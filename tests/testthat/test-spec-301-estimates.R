# Needs part B3 (`301-names`).
# Topic 11: opal_estimates(), opal_data_weights(), opal_compare() and init_from() read the stored
# configuration (design sections 4 and 6; ENGINE-SPEC R5).

value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)

test_that("estimates have names, units and standard errors without `cfg` (R5)", {
  cfg <- s301_lognormal(s301_config(), "catchability", 2, 0.1)
  fit <- s301_quiet(opal_check(s301_fit(cfg)))
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd, median = 2, prior_sd = 0.1)
  e <- s301_quiet(opal_estimates(fit))
  expect_equal(nrow(e), 1L)
  expect_identical(e$label, "cpue:catchability")
  expect_identical(e$version, "cpue")
  expect_identical(e$engine_name, "log_cpue_q")
  # Table units: exp(log q), and its SE by the delta method, q / sqrt(356.25).
  expect_equal(e$estimate, exp(by_hand$log_q), tolerance = 1e-6)
  expect_equal(e$se, exp(by_hand$log_q) / sqrt(356.25), tolerance = 1e-5)
  expect_identical(s301_quiet(opal_estimates(fit, cfg)), e)
  expect_identical(s301_quiet(opal_estimates(fit, s301_setup(cfg))), e)
})

test_that("each deviation has its own year, bounds and value (R5)", {
  # As in the topic on order: no data on the deviations, so each is at its own bound. The labels
  # must not follow the position in the vector.
  cfg <- s301_config(value = 1.3, sd = 0.1, rec_lambda = 1,
                     estimate = c("catchability", "recruitment_deviation"))
  row <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$init[row] <- c(0.5, 0.5, 0.3, 0.5, -0.5)
  cfg$parameters$lower[row] <- c(0.05, 0.05, -5, 0.2, -1)
  cfg$parameters$upper[row] <- c(2, 2, 5, 1, -0.1)
  cfg$parameters$estimate[row] <- c(TRUE, TRUE, FALSE, TRUE, TRUE)
  cfg$parameters$share[row] <- c("first_two", "first_two", NA, NA, NA)
  fit <- s301_quiet(opal_check(s301_fit(cfg, newton_steps = 0L)))
  e <- s301_quiet(opal_estimates(fit))
  d <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(as.integer(d$year), c(2001L, 2004L, 2005L))
  expect_equal(d$estimate, c(0.05, 0.2, -0.1), tolerance = 1e-7, scale = 1)
  expect_identical(d$at_bound, rep(TRUE, 3))
  expect_match(d$label[1], "recruitment_deviation[2001", fixed = TRUE)
  expect_match(d$shared[1], "2002", fixed = TRUE)
  expect_true(all(is.na(d$shared[2:3])))
  # A held parameter: no standard error at all (help of opal_estimates()).
  expect_true(all(is.na(e$se)))
})

test_that("the weights of the data come from the terms, by name (section 6)", {
  cfg <- s301_lognormal(s301_config(rec_lambda = 1), "catchability", 2, 0.1)
  fit <- s301_fit(cfg)
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd, median = 2, prior_sd = 0.1)
  w <- opal_data_weights(fit)
  index <- w[w$component == "index", ]
  # The stored tables know the name of the series: no "index_1".
  expect_identical(index$target, "cpue")
  expect_equal(index$n_obs, 5)
  expect_equal(index$nll, by_hand$index, tolerance = 1e-7, scale = 1)
  expect_equal(index$sd_log, 0.2, tolerance = 1e-12)
  expect_equal(w$nll[w$component == "prior"], by_hand$total - by_hand$index, tolerance = 1e-7,
               scale = 1)
  expect_equal(w$nll[w$component == "penalty"], 0)
  expect_equal(sum(w$nll), fit$fit$opt$objective, tolerance = 1e-10)
  expect_equal(index$share, index$nll / fit$fit$opt$objective, tolerance = 1e-10)
  expect_identical(opal_data_weights(fit, cfg), w)
})

test_that("a configuration that is not the fit's is refused by both (section 6)", {
  cfg <- s301_config()
  fit <- s301_quiet(opal_check(s301_fit(cfg)))
  # The structure of the first two is the fit's: only a number differs, which 0.2.0 lets pass.
  others <- list(
    mortality = {
      x <- cfg
      x$parameters$init[x$parameters$parameter == "natural_mortality"][1] <- 0.3
      x
    },
    catch = { x <- cfg; x$data$catch$value[1] <- 41; x },
    lambda = weights(cfg, "index", lambda = 2),
    years = s301_config(catch = rep(20, 6)))
  for (name in names(others)) {
    expect_error(s301_quiet(opal_estimates(fit, others[[name]])),
                 class = "opal_config_mismatch", info = name)
    expect_error(s301_quiet(opal_data_weights(fit, others[[name]])),
                 class = "opal_config_mismatch", info = name)
  }
  # "As hashed in section 4": phases and origin are not the model.
  same <- cfg
  same$parameters$origin <- "user"
  same$parameters$phase[same$parameters$parameter == "catchability"] <- 1L
  expect_identical(s301_quiet(opal_estimates(fit, same)$estimate),
                   s301_quiet(opal_estimates(fit)$estimate))
  expect_no_error(opal_data_weights(fit, same))
})

# Two fisheries with other curves, so that values in the wrong rows are seen.
s301_two_curves <- function() {
  cfg <- s301_config(fleets = c("a", "b"), catch = rep(10, 5),
                     estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  set <- function(cfg, version, init) {
    s301_quiet(parameter_values(cfg, "selectivity", version = version,
                                slot = c("a50", "a95_minus_a50"), init = init, lower = c(-1, 0.1),
                                upper = c(4, 5), estimate = TRUE))
  }
  cfg <- set(set(set(cfg, "a", c(1.1, 0.7)), "b", c(1.9, 1.3)), "srv", c(0.4, 2.1))
  s301_quiet(parameter_values(cfg, "recruitment_deviation", index = 1:5,
                              init = c(0.1, -0.2, 0.3, 0.05, -0.15)))
}

test_that("a configuration given its own start values does not change (section 4)", {
  cfg <- s301_two_curves()
  # The start as a "fit", without an optimisation.
  fit <- s301_attach(cfg)
  y <- s301_quiet(init_from(cfg, fit))
  # Every row, so also the 18 of selectivity: B0, bounds, priors and labels stay.
  expect_equal(y$parameters$init, cfg$parameters$init, tolerance = 1e-12)
  rest <- setdiff(names(cfg$parameters), c("init", "origin"))
  expect_identical(y$parameters[rest], cfg$parameters[rest])
  expect_identical(y[setdiff(names(y), "parameters")], cfg[setdiff(names(cfg), "parameters")])
})

test_that("init_from() writes each estimate into its own row (section 4)", {
  cfg <- s301_two_curves()
  fit <- s301_attach(cfg)
  # Another point, different in every element: element k of the vector is moved by k / 100.
  move <- seq_along(fit$fit$opt$par) / 100
  moved <- s301_attach(cfg, shift = move)
  y <- s301_quiet(init_from(cfg, moved))
  shift <- function(name) move[names(fit$fit$opt$par) == name]
  init <- function(cfg, p) cfg$parameters$init[cfg$parameters$parameter == p]
  # Table units: a factor exp(shift) for a value on the log scale, the shift itself for a deviation.
  expect_equal(init(y, "B0"), 660 * exp(shift("log_B0")), tolerance = 1e-10)
  expect_equal(init(y, "catchability"), exp(shift("log_cpue_q")), tolerance = 1e-10)
  expect_equal(init(y, "recruitment_deviation"),
               c(0.1, -0.2, 0.3, 0.05, -0.15) + shift("rdev_est"), tolerance = 1e-10)
  # The widths are logs of a ratio to the SD of the ages (CONFIG-SPEC 5.12a), so they are moved
  # by a factor too: all six moves of the selectivity vector must be found again.
  old <- cfg$parameters[cfg$parameters$parameter == "selectivity" & cfg$parameters$estimate, ]
  new <- y$parameters[y$parameters$parameter == "selectivity" & y$parameters$estimate, ]
  age_sd <- stats::sd(1:3)
  seen <- ifelse(old$index == 1, (new$init - old$init) / age_sd, log(new$init / old$init))
  expect_equal(sort(seen), sort(shift("par_sel")), tolerance = 1e-8, scale = 1)
  # Within a fleet, the 50% age comes before the width.
  expect_true(all(tapply(seen, old$version, function(x) x[1] < x[2])))
  # And the new configuration starts where the fit was: the same objective there.
  again <- s301_attach(y)
  expect_equal(again$fit$opt$objective, moved$fit$opt$objective, tolerance = 1e-9, scale = 1)
})

test_that("opal_compare() labels by name and says when the engines differ (section 3)", {
  cfg <- s301_config()
  new <- s301_quiet(opal_check(s301_fit(cfg)))
  other <- s301_quiet(opal_check(s301_fit(weights(cfg, "index", lambda = 4))))
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd)
  table <- opal_compare(one = new, two = other, parameters = TRUE)
  # A weight on the only term moves no estimate, and multiplies the objective by 4.
  expect_equal(table$objective, by_hand$index * c(1, 4), tolerance = 1e-8, scale = 1)
  expect_equal(table$max_abs_par_diff, c(0, 0), tolerance = 1e-6, scale = 1)
  old <- s301_quiet(opal_check(s301_fit(s301_object(cfg, engine = "0.2.0"))))
  text <- function(...) {
    out <- NULL
    said <- s301_conditions(out <- utils::capture.output(print(opal_compare(...))))
    paste(c(out, said$text), collapse = "\n")
  }
  both <- text(new = new, old = old)
  expect_match(both, "event_walk", fixed = TRUE)
  expect_match(both, "0.2.0", fixed = TRUE)
})
