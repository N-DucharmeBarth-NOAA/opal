# opal_msy() on the new engine (#312): R/opal-msy-v7.R. The equilibrium: test-engine-equilibrium.R.

msy_of <- function(x, ...) opal_derived(s301_quiet(opal_msy(x, ...)), "msy")

test_that("MSY of three ages is that worked out by hand, with the status of the stock", {
  # Survival 0.8, 0.5, 0.6; fecundity 0, 2, 5; weight 1, 3, 4; selectivity 1; B0 = 660, h = 0.75.
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  by_hand <- function(u) {
    s <- c(0.8, 0.5, 0.6) * (1 - u)
    n <- c(1, s[1], s[1] * s[2] / (1 - s[3]))
    phi <- sum(n * c(0, 2, 5))
    R0 <- 660 / sum(c(1, 0.8, 1) * c(0, 2, 5))
    R <- max(0, (3 * R0 * phi - 165) / (2.75 * phi))
    c(u * R * sum(n * c(1, 3, 4)), R * phi, R)
  }
  grid <- seq(0, 1, by = 1e-4)
  at <- by_hand(grid[which.max(vapply(grid, function(u) by_hand(u)[1], 1))])
  r <- msy_of(x)
  d <- r$draws
  expect_equal(d$msy, at[1], tolerance = 1e-6)
  expect_equal(c(d$b_msy, d$r_msy), at[2:3], tolerance = 1e-3)
  expect_equal(by_hand(d$u_msy), c(d$msy, d$b_msy, d$r_msy), tolerance = 1e-10)
  expect_equal(d$depletion_msy, d$b_msy / 660, tolerance = 1e-10)
  pass <- .opal_object_pass(x)
  expect_equal(d$terminal_b_bmsy, pass$spawning_output[6] / d$b_msy, tolerance = 1e-12)
  # The factor on the harvest rate of the last year.
  expect_equal(d$f_multiplier * pass$harvest_rate[5], d$u_msy, tolerance = 1e-12)
  expect_true(d$resolved)
  expect_identical(r$probability_below_bmsy, as.numeric(d$terminal_b_bmsy < 1))
  expect_identical(r$period$year, 2005L)
  expect_match(r$units, "^Yield: t per year")
  # A limit on the rate below the best one.
  low <- msy_of(x, u_max = 0.05)$draws
  expect_equal(low$u_msy, 0.05, tolerance = 1e-5)
  expect_true(low$at_upper_bound && !low$resolved)
})

test_that("the period decides the mix, and weights by hand replace it", {
  x <- s301_attach(s301_config(estimate = "B0", units = "t", fleets = c("a", "b")))
  rate <- .opal_object_pass(x)$harvest_rate
  fleet <- x$engine_inputs$removals$fleet
  # Fleet "a" has five times the catch of "b" in the first years.
  cfg <- x$config
  early <- cfg$data$catch$year <= 2003 & cfg$data$catch$fleet == "b"
  cfg$data$catch$value[early] <- cfg$data$catch$value[early] / 5
  x <- s301_attach(cfg)
  rate <- .opal_object_pass(x)$harvest_rate
  year <- rep(2001:2005, each = 2)
  mix <- function(years) {
    u <- tapply(rate[year %in% years], fleet[year %in% years], mean)
    as.numeric(u / sum(u))
  }
  expect_equal(unname(msy_of(x)$fleet_weights), mix(2005), tolerance = 1e-10)
  expect_equal(unname(msy_of(x, period = c(2001, 2003))$fleet_weights), mix(2001:2003), tolerance = 1e-10)
  expect_equal(unname(msy_of(x, period = list(2001, c(2004, 2005)))$fleet_weights), mix(c(2001, 2004, 2005)),
               tolerance = 1e-10)
  hand <- msy_of(x, c(0.9, 0.1))
  expect_equal(hand$fleets$share, c(0.9, 0.1), tolerance = 1e-10)
  expect_identical(hand$draws, msy_of(x, c(b = 1, a = 9))$draws)
  expect_equal(msy_of(x, c(a = 2))$fleets$share, c(1, 0))
  expect_equal(sum(hand$fleets$yield), hand$draws$msy, tolerance = 1e-12)
  # The mix of the period given as weights is the same.
  same <- setdiff(names(hand$draws), "f_multiplier")
  expect_equal(msy_of(x, mix(2005))$draws$msy, msy_of(x)$draws$msy, tolerance = 1e-12)
  # At its top the yield hardly changes: the harvest rate there is known to about 1e-8.
  expect_equal(msy_of(x, mix(2005))$draws[same], msy_of(x)$draws[same], tolerance = 1e-6)
  # With the mix of the period all fleets have one factor, with weights each has its own.
  own <- msy_of(x)
  expect_equal(own$fleets$f_multiplier, rep(own$draws$f_multiplier, 2), tolerance = 1e-12)
  expect_identical(hand$draws$f_multiplier, NA_real_)
  expect_equal(hand$fleets$f_multiplier, hand$draws$u_msy * c(0.9, 0.1) / hand$fleets$harvest_rate, tolerance = 1e-10)
  expect_equal(sum(hand$fleets$harvest_rate_msy), hand$draws$u_msy, tolerance = 1e-12)
  expect_identical(c(own$weights_given, hand$weights_given), c(FALSE, TRUE))
  expect_output(print(hand), "Mix of fleets: by the weights given")
  expect_no_match(paste(utils::capture.output(print(hand)), collapse = " "), "times those of the period")
  for (bad in list(c(1, 2, 3), c(-1, 2), c(0, 0), c(nobody = 1), "a")) {
    expect_error(opal_msy(x, bad), class = "opal_msy_weights", "'a' and 'b'")
  }
})

test_that("in a model with seasons each season has its own steps and the fleets their pattern", {
  x <- s301_attach(engine_config(dt = 0.5))
  r <- msy_of(x, period = c(2004, 2005))
  expect_identical(r$period$step_in_year, c(1L, 2L, 1L, 2L))
  rate <- .opal_object_pass(x)$harvest_rate
  i <- x$engine_inputs
  step <- i$events$step[match(i$removals$event, i$events$event)]
  inside <- step %in% r$period$step
  # Mean by season and fleet, then over the two steps of a year.
  by_hand <- vapply(c("a", "b"), function(f) sum(rate[inside & i$removals$fleet == f]) / 2 / 2, 1)
  expect_equal(r$fleets$harvest_rate, unname(by_hand), tolerance = 1e-10)
  expect_equal(r$draws$u_msy, r$draws$f_multiplier * sum(by_hand), tolerance = 1e-10)
  # The spawning output is that of the season in which the model ends.
  setup <- .opal_equilibrium_setup(x$fit$parameters, i, rate, r$period$step)
  at <- .opal_equilibrium_at(setup, r$draws$f_multiplier * setup$removals$rate)
  expect_equal(r$draws$b_msy, at$spawning[2], tolerance = 1e-10)
  expect_gt(abs(at$spawning[1] / at$spawning[2] - 1), 1e-3)
  # Weights by hand keep each fleet's pattern of the seasons: "a" the same rate in both, "b" three
  # times as much in the second.
  pass <- .opal_object_pass(x)
  pass$harvest_rate <- ifelse(i$removals$fleet == "b" & step %% 2 == 0, 0.03, 0.01)
  given <- .opal_msy_one(x$fit$parameters, pass, i, 9:10, 9:10, list(fleet = c("a", "b"), weight = c(0.5, 0.5)),
                         1, 41L)
  both <- .opal_equilibrium_maximum(setup, c(1, 0.5, 1, 1.5))
  expect_identical(setup$removals$fleet, c("a", "b", "a", "b"))
  expect_equal(given$row$msy, sum(both$yield), tolerance = 1e-8)
  expect_equal(given$fleets$share, c(0.5, 0.5))
  # Times with decimals stand for the step that holds them, both ends included.
  used <- function(period) msy_of(x, period = period)$period[c("year", "step_in_year")]
  expect_equal(used(c(2003.5, 2005.5)), data.frame(year = c(2003L, 2004L, 2004L, 2005L, 2005L),
                                                   step_in_year = c(2L, 1L, 2L, 1L, 2L)), ignore_attr = TRUE)
  expect_equal(used(c(2003.5, 2004)), used(c(2003.9, 2004.1)))
  expect_equal(used(c(2003.5, 2004)), data.frame(year = 2003:2004, step_in_year = 2:1), ignore_attr = TRUE)
  expect_equal(used(list(2003.5, 2005)), data.frame(year = c(2003L, 2005L, 2005L), step_in_year = c(2L, 1L, 2L)),
               ignore_attr = TRUE)
  # A table of steps, such as that of a result.
  expect_equal(used(used(c(2003.5, 2005.5))), used(c(2003.5, 2005.5)))
  expect_error(opal_msy(x, period = data.frame(year = 2004, step_in_year = 3)), class = "opal_msy_period",
               "year 2004 step 3")
  expect_error(opal_msy(x, period = c(2004.5, 2004.9)), class = "opal_msy_period", "no step of season 1")
  # Outside the model: times are answered with times, years with years.
  expect_error(opal_msy(x, period = c(2004.5, 2006.5)), class = "opal_msy_period",
               "the time 2004.5 to 2006.5, .*from 2001 to 2006 in calendar time")
  expect_error(opal_msy(x, period = c(2004, 2007)), class = "opal_msy_period", "the model years are 2001 to 2005")
  # A period of its own for the biology.
  expect_identical(msy_of(x, biology_period = 2001)$biology_period$year, c(2001L, 2001L))
  for (bad in list(1990, c(2004, 2099), c(2005, 2001), "2004", 2004.5, c(2004.5, 2006.5), c(1999.5, 2004), NA_real_, list())) {
    expect_error(opal_msy(x, period = bad), class = "opal_msy_period")
  }
})

test_that("the result prints the steps that were used and its units", {
  steps <- data.frame(step = 1:16, year = rep(2015:2018, each = 4), step_in_year = rep(1:4, 4))
  # The example of the help: a quarterly model.
  quarters <- data.frame(steps, t_start = 2015 + (0:15) / 4, dt = 0.25)
  k <- .opal_period_steps(c(2015.5, 2018.25), quarters, "period")
  expect_length(k, 12L)
  expect_identical(.opal_period_text(steps[k, ]), "2015 step 3 to 2018 step 2")
  # 2016.0 is 2016 for R: all of it, also as the end of a stretch. One first quarter to another by a table.
  expect_identical(.opal_period_steps(2016.0, quarters, "period"), 5:8)
  expect_length(.opal_period_steps(c(2015.0, 2018.0), quarters, "period"), 16L)
  first <- rbind(steps[1:12, 2:3], data.frame(year = 2018, step_in_year = 1))
  expect_identical(.opal_period_steps(first, quarters, "period"), 1:13)
  expect_identical(.opal_period_text(steps[c(1:4, 9:16), ]), "2015, 2017 to 2018")
  expect_identical(.opal_period_text(steps[c(4:6, 11), ]), "2015 step 4 to 2016 step 2, 2017 step 3")
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  expect_output(print(msy_of(x, period = c(2004, 2005), biology_period = 2003)),
                "Period: 2004 to 2005.*biology: 2003.*MSY: [0-9.]+ t per year.*times those of the period")
})

test_that("the result says when it is not MSY and when the fit failed its check", {
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  r <- msy_of(x, u_max = 0.05)
  expect_output(print(r), "Here this is not MSY: the yield still grows .*u_max = 0.05")
  expect_no_match(paste(utils::capture.output(print(msy_of(x))), collapse = " "), "not MSY|failed")
  r$validation <- "failed"
  expect_output(print(r), "failed its check \\(the fit\\): see opal_check")
  r$draws <- r$draws[c(1, 1, 1), ]
  r$draws$at_upper_bound <- c(TRUE, FALSE, FALSE)
  r$draws$resolved <- c(FALSE, FALSE, TRUE)
  expect_output(print(r), "In 1 of 3 draws this is not MSY.*In 1 of 3 draws no harvest rate")
})

test_that("catch that may be incomplete is named, with a period without the gap", {
  # `has[year, season]`: whether fleet "a" has catch; "b" has it always.
  gaps <- function(has) {
    steps <- expand.grid(step_in_year = seq_len(ncol(has)), year = 2000L + seq_len(nrow(has)))
    steps$step <- seq_len(nrow(steps))
    n <- nrow(steps)
    list(steps = steps, events = data.frame(event = 1:n, step = 1:n),
         removals = data.frame(event = rep(1:n, 2), fleet = rep(c("a", "b"), each = n),
                               catch = c(as.numeric(t(has)), rep(1, n))))
  }
  annual <- function(...) {
    m <- gaps(matrix(c(...), ncol = 1))
    .opal_catch_gaps(m, m$removals$catch)$year
  }
  expect_identical(annual(1, 1, 1, 1, 0), 2005L)
  expect_identical(annual(1, 1, 1, 0, 0), 2004:2005)
  expect_identical(annual(1, 1, 0, 1, 1), 2003L)
  # Stopped for longer, not yet begun, every other year, complete.
  expect_length(annual(1, 1, 0, 0, 0), 0L)
  expect_length(annual(0, 0, 1, 1, 1), 0L)
  expect_length(annual(1, 0, 1, 0, 1, 0), 0L)
  expect_length(annual(1, 0, 0, 1, 0), 0L)
  expect_length(annual(1, 1, 1, 1, 1), 0L)
  has <- matrix(1, 6, 4)
  has[6, 2:4] <- 0
  quarters <- gaps(has)
  inform <- function(fished, own = TRUE, rate = quarters$removals$catch) {
    .opal_inform_msy_incomplete(quarters, rate, fished, own)
  }
  said <- function(...) conditionMessage(tryCatch(inform(...), message = identity))
  expect_match(said(21:24), "the catch of 2006 may be incomplete.*'a' in 2006 steps 2, 3 and 4[.] .*period = 2005[.]")
  expect_match(said(9:24), "period = c(2003, 2005).", fixed = TRUE)
  expect_silent(expect_identical(inform(9:20), character()))
  # "a" has 3 of 8 parts of a year's harvest rate in these steps. With less than 2% in all it is not
  # named, with 1% in each of three steps it is.
  a <- quarters$removals$fleet == "a"
  expect_silent(inform(21:24, rate = ifelse(a, 0.006 / (1 - 0.024), 0.25)))
  expect_match(said(21:24, rate = ifelse(a, 0.01 / (1 - 0.04), 0.25)), "'a' in 2006 steps 2, 3 and 4")
  # No fleet has catch in the last steps, however long.
  none <- quarters
  quarters$removals$catch[quarters$removals$event > 14] <- 0
  expect_match(said(21:24), "of 2006 may .*: all fleets in 2006 steps 1, 2, 3 and 4[.] .*period = 2003[.]")
  # Unless the season was closed before.
  quarters$removals$catch[quarters$removals$event %in% c(8, 12)] <- 0
  expect_match(said(21:24), "all fleets in 2006 steps 1, 2 and 3[.]")
  quarters <- none
  # A season in which the fleet never fishes is no gap, and one of the last steps is.
  has[, 3] <- 0
  has[6, 2] <- 1
  quarters <- gaps(has)
  expect_match(said(21:24), "'a' in 2006 step 4[.]")
  has[3, 1] <- 0
  quarters <- gaps(has)
  expect_match(said(1:24), "2003 and 2006 may .*'a' in 2003 step 1 and 2006 step 4[.].*list[(]c[(]2001, 2002[)], c[(]2004, 2005[)][)]")
  # From opal_msy(), also with the default period.
  cfg <- s301_config(estimate = "B0", units = "t", fleets = c("a", "b"))
  cfg$data$catch$value[cfg$data$catch$fleet == "b" & cfg$data$catch$year == 2005] <- 0
  x <- s301_attach(cfg)
  expect_message(opal_msy(x), class = "opal_msy_incomplete", "'b' in 2005[.] MSY is calculated without 'b'[.] .*period = 2004")
  # Once is enough.
  expect_no_message(opal_msy(x), class = "opal_msy_no_catch")
  expect_match(said(21:24, FALSE), "'a' in 2006 step 4[.] A period without")
  expect_no_message(opal_msy(x, period = 2004), class = "opal_msy_incomplete")
  # No whole year without a gap: no advice.
  expect_identical(.opal_msy_other_period(quarters$steps, data.frame(year = 2001:2006), 21:24), "")
})

test_that("without a yield that lasts there is no harvest rate at MSY", {
  m <- eq_late()
  # From 2004 on so few fish survive that the stock cannot maintain itself, even without fishing.
  new <- seq(length(m$inputs$constants$M) / 2 + 1, length(m$inputs$constants$M))
  m$inputs$constants$M[new] <- 5
  pass <- .opal_numeric_pass(m$parameters, m$inputs)
  fleets <- list(fleet = unique(m$inputs$removals$fleet))
  for (n_grid in c(41L, 101L)) {
    one <- .opal_msy_one(m$parameters, pass, m$inputs, 4:5, 4:5, fleets, 1, n_grid)
    expect_identical(unlist(one$row[c("msy", "b_msy", "r_msy")], use.names = FALSE), c(0, 0, 0))
    expect_identical(unlist(one$row[c("u_msy", "f_multiplier")], use.names = FALSE), c(NA_real_, NA_real_))
    expect_true(all(is.na(one$fleets$harvest_rate_msy)))
    expect_false(one$row$resolved)
  }
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  r <- msy_of(x)
  r$draws[names(one$row)] <- one$row
  said <- paste(utils::capture.output(print(r)), collapse = " ")
  expect_match(said, "no harvest rate has a yield that lasts")
  expect_no_match(said, "times those of the period")
})

test_that("a selectivity of 0 at every age is an error for a fit and no MSY for a draw", {
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  inputs <- .opal_object_inputs(x)
  parameters <- x$fit$parameters
  pass <- .opal_object_pass(x)
  one <- function(...) {
    .opal_msy_one(parameters, pass, inputs, 5L, 5L, list(fleet = "a"), 1, 41L, ...)
  }
  real <- .opal_equilibrium_setup
  testthat::local_mocked_bindings(.opal_equilibrium_setup = function(...) {
    setup <- real(...)
    setup$selectivity <- lapply(setup$selectivity, `*`, 0)
    setup$weight <- lapply(setup$weight, `*`, 0)
    setup
  }, .package = "opal")
  expect_error(one(), class = "opal_msy_argument", "0 at every age")
  row <- one(draw = TRUE)$row
  expect_false(row$resolved)
  expect_identical(c(row$msy, row$u_msy), c(0, NA_real_))
})

test_that("a period without any catch is refused at once, and no unfished year is proposed", {
  cfg <- s301_config(estimate = "B0", units = "t", fleets = c("a", "b"))
  none <- cfg
  none$data$catch$value[none$data$catch$year == 2005] <- 0
  said <- character()
  expect_error(withCallingHandlers(opal_msy(s301_attach(none)),
                                   message = function(m) said <<- c(said, conditionMessage(m))),
               class = "opal_msy_argument", "no fleet has catch in `period` \\(2005\\)")
  expect_length(said, 0L)
  # Nothing in 2001; a gap of "b" in 2004.
  cfg$data$catch$value[cfg$data$catch$year == 2001 |
                         (cfg$data$catch$year == 2004 & cfg$data$catch$fleet == "b")] <- 0
  x <- s301_attach(cfg)
  message <- function(...) {
    out <- NULL
    suppressMessages(withCallingHandlers(opal_msy(x, ...), opal_msy_incomplete = function(m) out <<- conditionMessage(m)))
    out
  }
  expect_match(message(period = list(2001, 2004)), "period = 2003.", fixed = TRUE)
  expect_match(message(period = c(2001, 2004)), "period = c(2002, 2003).", fixed = TRUE)
  # A fleet with the weight 0 is not spoken of.
  expect_null(message(c(a = 1, b = 0), period = 2004))
  inputs <- engine_quiet(.opal_engine_inputs(names_late()))
  expect_silent(.opal_inform_msy_period(inputs, 1:5, 1:5, FALSE, character(), "b"))
})

test_that("a step without the later ones of its catches is a gap", {
  steps <- data.frame(step = 1:5, year = 2001:2005, step_in_year = 1L)
  inputs <- list(steps = steps, events = data.frame(event = 1:10, step = rep(1:5, each = 2), fraction = c(0, 0.5)),
                 removals = data.frame(event = 1:10, fleet = "a", catch = c(rep(1, 9), 0)))
  expect_identical(.opal_catch_gaps(inputs, rep(0.1, 10))$year, 2005L)
  inputs$removals$catch <- 1
  expect_length(.opal_catch_gaps(inputs, rep(0.1, 10))$year, 0L)
  # Other times in other years are no gap.
  inputs$events$fraction[9:10] <- c(0.1, 0.7)
  expect_length(.opal_catch_gaps(inputs, rep(0.1, 10))$year, 0L)
})

test_that("opal says which fleets have no part and what changes within the period", {
  cfg <- s301_config(estimate = "B0", units = "t", fleets = c("a", "b"))
  cfg$data$catch$value[cfg$data$catch$fleet == "b" & cfg$data$catch$year >= 2003] <- 0
  x <- s301_attach(cfg)
  expect_message(opal_msy(x), class = "opal_msy_no_catch", "'b' has no catch.*without it")
  expect_no_message(opal_msy(x, period = c(2001, 2005)), class = "opal_msy_no_catch")
  expect_no_message(opal_msy(x, period = c(2001, 2002)))
  expect_equal(msy_of(x)$fleets$share, c(1, 0))
  expect_error(opal_msy(x, c(1, 1)), class = "opal_msy_weights", "'b' has no catch in `period`")
  # Curves over time need stage 8 of opal_setup(); the engine has them.
  inputs <- engine_quiet(.opal_engine_inputs(names_late()))
  expect_message(.opal_inform_msy_period(inputs, 1:5, 1:5, TRUE), class = "opal_msy_changes",
                 "the selectivity of 'a' changes within")
  expect_silent(.opal_inform_msy_period(inputs, 4:5, 1:5, TRUE))
  k <- inputs$events$step >= 4 & !is.na(inputs$events$biology)
  inputs$events$biology[k] <- 2L
  expect_message(.opal_inform_msy_period(inputs, 1:5, 1:5, TRUE), class = "opal_msy_changes",
                 "the selectivity of 'a' and the biology change within")
})

test_that("draws give an MSY each, with the probability to be below it", {
  object <- s301_object(mcmc_config(units = "t"))
  x <- mcmc_attach(object, mcmc_draws(object, n = 8L, sd = 0.1))
  r <- msy_of(x, uncertainty = "mcmc", draws = c(2, 5, 7))
  expect_identical(r$draws$draw, c(2L, 5L, 7L))
  # One of them by itself: the model at the values of the draw.
  parameters <- .opal_draw_parameters(x)(x$mcmc$samples[5, 1, x$mcmc$par_names])
  inputs <- .opal_object_inputs(x)
  one <- .opal_msy_one(parameters, .opal_numeric_pass(parameters, inputs), inputs, 5L, 5L,
                       list(fleet = "a"), 1, 41L)
  expect_equal(r$draws[2, names(one$row)], one$row, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(r$probability_below_bmsy, mean(r$draws$terminal_b_bmsy < 1))
  # A draw without an MSY does not take away the harvest rates of the others.
  calls <- 0L
  real <- .opal_msy_one
  testthat::local_mocked_bindings(.opal_msy_one = function(...) {
    out <- real(...)
    calls <<- calls + 1L
    if (calls == 2L) {
      out$row[c("msy", "u_msy", "f_multiplier")] <- list(0, NA_real_, NA_real_)
      out$row$resolved <- FALSE
      out$fleets[c("harvest_rate_msy", "f_multiplier")] <- NA_real_
    }
    out
  }, .package = "opal")
  some <- msy_of(x, uncertainty = "mcmc", draws = c(2, 5, 7))
  expect_equal(some$fleets$f_multiplier, stats::median(r$draws$f_multiplier[c(1, 3)]), tolerance = 1e-12)
  expect_equal(some$fleets$harvest_rate_msy, stats::median(r$draws$u_msy[c(1, 3)]), tolerance = 1e-12)
  expect_identical(some$probability_below_bmsy, NA_real_)
  expect_output(print(some), "times those of the period.*In 1 of 3 draws no harvest rate")
})

test_that("two sexes: a long run of the engine at the MSY rates settles at MSY", {
  inputs <- engine_quiet(.opal_engine_inputs(names_parts()))
  expect_gt(nrow(inputs$partitions), 1L)
  parameters <- inputs$parameters
  pass <- .opal_numeric_pass(parameters, inputs)
  last <- inputs$steps$step[inputs$steps$year == max(inputs$steps$year)]
  fleets <- list(fleet = unique(inputs$removals$fleet))
  r <- .opal_msy_one(parameters, pass, inputs, last, last, fleets, 1, 41L)$row
  rows <- inputs$removals$event %in% inputs$events$event[inputs$events$step %in% last]
  long <- eq_long_run(list(inputs = inputs, parameters = parameters), r$f_multiplier * pass$harvest_rate[rows])
  expect_equal(sum(long$yield), r$msy, tolerance = 1e-7)
  expect_equal(long$spawning[length(long$spawning)], r$b_msy, tolerance = 1e-7)
  # More or less fishing gives less.
  for (factor in c(0.9, 1.1)) {
    other <- .opal_equilibrium_setup(parameters, inputs, pass$harvest_rate, last)
    expect_lt(sum(.opal_equilibrium_at(other, factor * r$f_multiplier * other$removals$rate)$yield), r$msy)
  }
})

test_that("the arguments of one engine are refused by the other", {
  x <- s301_attach(s301_config(estimate = "B0", units = "t"))
  expect_error(opal_msy(x, year = 3), class = "opal_msy_argument", "period = 2020")
  expect_error(opal_msy(x, u_max = 2), class = "opal_msy_argument")
  expect_error(opal_msy(x, draws = 1), class = "opal_msy_argument", "mcmc")
  expect_error(opal_msy(x, grid_size = 3), class = "opal_msy_argument")
  expect_error(opal_msy(s301_object(s301_config())), class = "opal_msy_argument", "opal_fit")
  inputs <- opal_example_inputs()
  old <- s301_quiet(opal_fit(opal_obj(inputs$data, inputs$parameters, inputs$map), check = FALSE))
  expect_error(opal_msy(old, c(0.5, 0.5), period = 3), class = "opal_msy_argument", "event_walk")
  # As before, with its own grid.
  expect_identical(opal_derived(opal_msy(old, c(0.4, 0.6)), "msy"),
                   opal_derived(opal_msy(old, c(0.4, 0.6), grid_size = 201L), "msy"))
})
