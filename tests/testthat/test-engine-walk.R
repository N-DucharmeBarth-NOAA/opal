# The initial state and the walk of the new engine (#299; dev/ENGINE-SPEC.md section 4)
# against hand calculations on model T (helper-engine-walk.R): R/engine-walk.R. The answers
# are worked out next to each case. The 1e-6 in 0.2.0's denominators moves them by up to 1e-8.

tol <- 1e-7
remove_at <- function(fraction = 0, ...) list(kind = "removal", fraction = fraction, ...)
catches <- function(events, catch, in_weight = FALSE, selectivity = 1L, accumulator = NA_integer_,
                    event = events$event[events$kind == "removal"]) {
  data.frame(event = event, catch = catch, in_weight = in_weight, selectivity = selectivity,
             accumulator = accumulator)
}

test_that("survivorship, ageing and settlement", {
  L <- c(1, 0.5, 0.5 * 0.5 / (1 - 0.5))
  expect_equal(.opal_survivorship(rep(0.5, 3), 1), cbind(L), ignore_attr = TRUE)
  # Partitions with their own survival and share.
  S <- cbind(rep(0.5, 3), c(0.8, 0.5, 0.2))
  expect_equal(.opal_survivorship(S, c(0.3, 0.7)),
               cbind(0.3 * L, 0.7 * c(1, 0.8, 0.8 * 0.5 / 0.8)), ignore_attr = TRUE)
  expect_equal(.opal_walk_ageing(cbind(c(10, 20, 30))), cbind(c(0, 10, 50)))
  expect_equal(.opal_walk_ageing(cbind(c(10, 20), c(1, 2))), cbind(c(0, 30), c(0, 3)))
  # Settlement adds to the class.
  expect_equal(.opal_walk_settlement(matrix(1, 3, 2), c(5, 7)), cbind(c(6, 1, 1), c(8, 1, 1)))
  sets <- list(all = 1:2, second = 2L)
  settling <- data.frame(partition_set = 1:2, share = c(0.6, 0.4))
  expect_equal(.opal_settling_share(settling, sets, 2L), c(0.3, 0.7))
})

test_that("the smooth floor is x from eps on, positive below, and penalised there", {
  x <- c(-0.1, 0, 0.001, 0.5)
  value <- vapply(x, function(x) .opal_smooth_floor(x)$value, 1)
  penalty <- vapply(x, function(x) .opal_smooth_floor(x)$penalty, 1)
  expect_equal(value, c(0.001 / (2 + 100), 0.0005, 0.001, 0.5), tolerance = 1e-12)
  expect_equal(penalty, c(0.101^2 / 0.001, 0.001, 0, 0), tolerance = 1e-12)
  # Each age class has its own: 0.010201 / 0.001 + 0.040401 / 0.001.
  expect_equal(.opal_smooth_floor(c(-0.1, -0.2, 0.5))$penalty, 50.602, tolerance = 1e-12)
})

test_that("an unfished stock stays at B0 when the youngest class does not spawn", {
  w <- walk_run(walk_model(walk_events(4)))
  # Numbers per recruit (1, 1/2, 1/2) give 1.5 of spawning output.
  expect_equal(unlist(w[c("B0", "R0", "alpha", "beta")], use.names = FALSE), c(150, 100, 120, 30))
  expect_equal(w$numbers, array(c(100, 50, 50), c(3, 1, 5)), tolerance = 1e-12)
  expect_equal(w$numbers_unfished, w$numbers)
  expect_equal(w$spawning_output, rep(150, 5), tolerance = 1e-12)
  expect_equal(w$penalty, 0)
  expect_identical(w$vulnerable, numeric())
  expect_identical(w$compositions, list())
  # When it spawns, B0 counts it, but the later records are taken before settlement, as in
  # 0.2.0: (1 + 1/2 + 1) R0 = 150, then 30 + 2 x 30 = 90.
  w <- walk_run(walk_model(walk_events(1), spawning_potential = c(1, 1, 2)))
  expect_equal(w$numbers[, 1, 1], c(60, 30, 30))
  expect_equal(w$spawning_output, c(150, 90))
  alpha <- 4 * 0.6 * 60 / 2
  expect_equal(w$recruits, alpha * 90 / (30 + 90))
})

test_that("two steps of catch by two fleets", {
  events <- walk_events(2, list(
    list(list(kind = "index", ref = 1L), list(kind = "snapshot", ref = 1L), remove_at()),
    list(remove_at())))
  at <- events$event[events$kind == "removal"]
  # Fleet a takes 50 and 44 in weight, fleet b 24.5 in numbers, in step 2.
  removals <- catches(events, c(50, 44, 24.5), c(TRUE, TRUE, FALSE), c(1L, 1L, 2L),
                      c(2L, 3L, NA), at[c(1, 2, 2)])
  index <- data.frame(selectivity = 1L, in_weight = TRUE)
  model <- walk_model(events, removals, index = index, n_accumulator = 4L)
  # The snapshot is of fleet b.
  model$inputs$accumulators$selectivity[1] <- 2L
  w <- walk_run(model)
  # Step 1: a fifth of ages 2 and 3; (100, 40, 40) survive as (50, 20, 20).
  SB1 <- 50 * 1 + 40 * 2
  R1 <- 120 * SB1 / (30 + SB1)
  # Step 2: u = 44 / (50 x 2 + 40 x 3) and 24.5 / (R1 + 50 / 2).
  u <- c(44 / 220, 24.5 / (R1 + 25))
  expect_equal(R1, 97.5)
  N <- c(R1, 50, 40) * (1 - c(u[2], u[1] + u[2] / 2, u[1])) / 2
  SB2 <- N[1] * 1 + (N[2] + N[3]) * 2
  R2 <- 120 * SB2 / (30 + SB2)
  expect_equal(w$harvest_rate, c(0.2, u), tolerance = tol)
  expect_equal(w$numbers[, 1, ], cbind(c(100, 50, 50), c(R1, 50, 40), c(R2, N[1], N[2] + N[3])),
               tolerance = tol)
  expect_equal(w$numbers_unfished, array(c(100, 50, 50), c(3, 1, 3)))
  expect_equal(w$spawning_output, c(150, SB1, SB2), tolerance = tol)
  expect_equal(w$recruits, c(R1, R2), tolerance = tol)
  expect_equal(w$recruits_unfished, c(100, 100))
  expect_equal(w$catch, c(50, 44, 24.5), tolerance = tol)
  # The 1e-6 beside the vulnerable stock V leaves catch x 1e-6 / (V + 1e-6).
  expect_equal(w$catch_not_taken, c(50, 44, 24.5) * 1e-6 / (c(250, 220, R1 + 25) + 1e-6),
               tolerance = 1e-6)
  expect_equal(w$vulnerable, 250 + 1e-6)
  # The snapshot, the catch at age of fleet a, and an accumulator that nothing adds to.
  expect_equal(w$compositions, list(cbind(c(100, 25, 0)), cbind(c(0, 10, 10)),
                                    cbind(c(0, 10, 8)), cbind(c(0, 0, 0))), tolerance = tol)
  expect_equal(w$catch_at_age[[3]], cbind(u[2] * c(1, 0.5, 0) * c(R1, 50, 40)), tolerance = tol)
  expect_equal(w$numbers_end, cbind(w$numbers[, 1, 3]))
  # Fish of step 1: 200 = 20 caught + 90 dead + 90 that are one year older.
  expect_equal(200 - sum(w$catch_at_age[[1]]) - 90, sum(w$numbers[2:3, 1, 2]), tolerance = tol)

  # The order of the rows of an event does not matter.
  shuffled <- model
  shuffled$inputs$removals <- removals[c(3, 1, 2), ]
  s <- walk_run(shuffled)
  expect_equal(s$numbers, w$numbers, tolerance = 1e-14)
  expect_equal(s$catch, w$catch[c(3, 1, 2)], tolerance = 1e-14)
  # Without history: the same records.
  tape <- walk_run(model, keep_history = FALSE)
  expect_null(tape$numbers)
  same <- c("spawning_output", "spawning_output_unfished", "vulnerable", "compositions",
            "penalty", "numbers_end", "numbers_unfished_end")
  expect_identical(tape[same], w[same])

  # Two equal partitions: half of the fish in each.
  model <- walk_model(events, removals, index = index, n_accumulator = 4L, partitions = 2L)
  two <- walk_run(model)
  half <- function(x) x[, c(1, 1), , drop = FALSE] / 2
  expect_equal(two$numbers, half(w$numbers), tolerance = 1e-12)
  for (name in c("spawning_output", "vulnerable", "harvest_rate", "recruits", "R0")) {
    expect_equal(two[[name]], w[[name]], tolerance = 1e-12, label = name)
  }
  # Two settlement rows, one per partition: each has its share throughout.
  settling <- data.frame(partition_set = c("p1", "p2"), share = c(0.3, 0.7))
  model <- walk_model(events, removals, index = index, n_accumulator = 4L, partitions = 2L,
                      settling = settling)
  two <- walk_run(model)
  expect_equal(two$numbers[, 1, ], 0.3 * w$numbers[, 1, ], tolerance = 1e-12)
  expect_equal(two$numbers[, 2, ], 0.7 * w$numbers[, 1, ], tolerance = 1e-12)
  expect_equal(two$spawning_output, w$spawning_output, tolerance = 1e-12)
})

test_that("catch within the step: the survival before and after it", {
  end <- function(w) {
    # Back from the start of step 2 to the end of step 1: ages 1 and 2 + 3.
    c(w$numbers[2, 1, 2], w$numbers[3, 1, 2])
  }
  run <- function(times, index = FALSE) {
    within <- lapply(times, remove_at)
    if (index) within <- c(list(list(kind = "index", fraction = 0.5, ref = 1L)), within)
    events <- walk_events(1, list(within))
    walk_run(walk_model(events, catches(events, 20, accumulator = 1L), n_accumulator = 1L,
                        index = if (index) data.frame(selectivity = 1L, in_weight = FALSE)))
  }
  half <- sqrt(0.5)
  expect_equal(end(run(0)), c(50, 2 * 50 * 0.8 / 2), tolerance = tol)
  # At half the step 70.71 fish of ages 2 and 3 are left.
  expect_equal(end(run(0.5)), c(50, (100 * half - 20) * half), tolerance = tol)
  # Both: 80 after the first, 56.57 at half the step, which is what the index sees.
  w <- run(c(0, 0.5), index = TRUE)
  expect_equal(end(w), c(50, (80 * half - 20) * half), tolerance = tol)
  expect_equal(w$vulnerable, 80 * half, tolerance = tol)
  # The accumulator has the fish of both.
  expect_equal(w$compositions[[1]], cbind(c(0, 20, 20)), tolerance = tol)
  expect_equal(w$numbers_unfished[, 1, 2], c(100, 50, 50))
})

test_that("a removal that owns its interval applies the natural mortality itself (R12)", {
  # Baranov (1918), for the test only: F = log 2 where selectivity is 1.
  baranov <- function(N, catch, in_weight, selectivity, selected_weight, mortality_in_interval,
                      options) {
    F <- catch * selectivity[[1]]
    Z <- F + mortality_in_interval
    list(numbers = N * exp(-Z), catch_at_age = list(N * F / Z * (1 - exp(-Z))),
         available = list(N * catch / Z * (1 - exp(-Z))), catch = sum(N * F / Z * (1 - exp(-Z))),
         harvest_rate = catch, cap = 1, penalty = 0)
  }
  events <- walk_events(1, list(list(remove_at(end = 1))))
  expect_identical(events$fished[events$kind == "survival"], FALSE)
  model <- walk_model(events, catches(events, log(2), accumulator = 1L), n_accumulator = 1L)
  w <- walk_run(model, removal = baranov)
  # Z = log 4 at ages 2 and 3, half of the dead are caught.
  expect_equal(w$compositions[[1]], cbind(c(0, 0.5 * 0.75 * 50, 0.5 * 0.75 * 50)))
  expect_equal(w$numbers[2:3, 1, 2], c(50, 2 * 12.5))
  expect_equal(w$numbers_unfished[, 1, 2], c(100, 50, 50))
})

test_that("an owned interval is followed by the survival of the rest of the step", {
  # The removal owns the first half of the step and takes no fish: F is 0 there.
  only_mortality <- function(N, catch, in_weight, selectivity, selected_weight,
                             mortality_in_interval, options) {
    list(numbers = N * exp(-mortality_in_interval) / 2, catch_at_age = list(N / 2),
         available = list(N / 2), catch = sum(N / 2),
         harvest_rate = 0.5, cap = 1, penalty = 0)
  }
  events <- walk_events(1, list(list(remove_at(end = 0.5), list(kind = "snapshot",
                                                               fraction = 0.5, ref = 1L))))
  expect_identical(events$fraction_end[events$kind == "survival"], c(0.5, 1))
  events$fished[events$kind == "survival"] <- c(FALSE, TRUE)
  model <- walk_model(events, catches(events, 1), n_accumulator = 1L)
  w <- walk_run(model, removal = only_mortality)
  # Half are caught and a factor sqrt(1/2) survives each half step.
  expect_equal(w$compositions[[1]], cbind(c(0, 25, 25) * sqrt(0.5)))
  expect_equal(w$numbers[2:3, 1, 2], c(25, 25))
  expect_equal(w$numbers_unfished[, 1, 2], c(100, 50, 50))
})

test_that("survival factors: by biology, one for intervals that differ by rounding", {
  events <- data.frame(kind = c("survival", "removal", "survival", "survival", "survival"),
                       fraction = c(0, 0.4, 0.9999, 0.9999, 0), biology = c(1L, 1L, 1L, 2L, 1L),
                       fraction_end = c(0.0001, NA, 1, 1, 1))
  expect_false(1 - 0.9999 == 0.0001)
  curves <- list(biology = list(list(natural_mortality = c(1, 2)),
                                list(natural_mortality = c(3, 4))))
  x <- .opal_walk_survival_factors(events, curves)
  expect_identical(x$id, c(1L, NA, 1L, 2L, 3L))
  expect_equal(x$factor, list(exp(-1e-4 * 1:2), exp(-1e-4 * 3:4), exp(-1:-2)))
})

test_that("rows of settlement: their shares and their deviations", {
  inputs <- list(
    partitions = data.frame(partition = 1:2), partition_sets = list(all = 1:2, second = 2L),
    settlement = data.frame(step = c(1L, 1L, 2L), partition_set = c(1L, 2L, 2L),
                            share = c(0.25, 0.75, 1), deviation = c(2L, 1L, 2L),
                            bias_adjustment = c(0, 1, 0)),
    # Deviation 1 is half of parameter 2; deviation 2 is parameters 1 and 3.
    deviation_map = list(entries = data.frame(row = c(1, 2, 2), column = c(2, 1, 3),
                                              weight = c(0.5, 1, 1))))
  expect_equal(.opal_first_entry(inputs), c(0.125, 0.875))
  expect_equal(.opal_recruitment_multiplier(list(rdev_est = c(0.1, 0.5, 0.2), log_sigma_r = log(0.4)),
                                            inputs), exp(c(0.3, 0.25 - 0.08, 0.3)))
})

test_that("the penalty adds that of every removal; the unfished numbers at the end", {
  events <- walk_events(1, list(list(remove_at(), remove_at(0.5))))
  # 200 of the 100 fish of age 1, then three times what is left at ages 2 and 3.
  model <- walk_model(events, catches(events, c(200, 3 * 100 * sqrt(0.5)), selectivity = 2:1),
                      selectivity = list(c(0, 1, 1), c(1, 0, 0)), deviation = 0.3)
  w <- walk_run(model)
  expect_equal(w$removal_penalty, c(1.001, 2.001)^2 / 0.001, tolerance = tol,
               ignore_attr = TRUE)
  expect_equal(w$penalty, (1.001^2 + 2.001^2) / 0.001, tolerance = tol)
  expect_equal(w$numbers_unfished_end, cbind(c(100 * exp(0.3), 50, 50)))
})

test_that("a constant initial F, a deviation of one initial age and a later snapshot", {
  events <- walk_events(2, list(list(remove_at()), list(list(kind = "snapshot", ref = 1L))))
  model <- walk_model(events, catches(events, 50, TRUE), n_accumulator = 1L)
  w <- walk_run(model)
  # A fifth of ages 2 and 3 is caught: 50 and 40 fish of 50 and 50 at the start of step 2.
  expect_equal(w$compositions[[1]], cbind(c(0, 50, 40)), tolerance = tol)

  fished <- walk_model(walk_events(1), initial_f = 0.5)
  constant <- fished
  constant$inputs$initial_removals$source <- "constants"
  constant$inputs$constants <- fished$inputs$parameters["log_init_F_f"]
  constant$inputs$parameters$log_init_F_f <- log(2)
  expect_identical(walk_run(constant)$numbers, walk_run(fished)$numbers)
  expect_lt(walk_run(fished)$numbers[3, 1, 1], 50)

  oldest <- walk_model(walk_events(1), initial_deviation = log(2))
  oldest$inputs$initial_ages$age_class <- 3L
  expect_equal(walk_run(oldest)$numbers[, 1, 1], c(100, 50, 100))
})

test_that("initial F, with one pulse and with two", {
  F <- -log(0.8)
  one <- walk_events(1)
  start <- function(..., events = one) walk_run(walk_model(events, initial_f = F, ...))
  # Survival (0.5, 0.4, 0.4): per recruit (1, 1/2, 1/3), spawning output 7/6.
  R1 <- 120 - 30 / (7 / 6)
  w <- start()
  expect_equal(w$numbers[, 1, 1], R1 * c(1, 1 / 2, 1 / 3), tolerance = 1e-12)
  expect_equal(w$spawning_output[1], 110, tolerance = 1e-12)
  expect_equal(w$initial_penalty, 0)
  # It is the equilibrium of the walk: with that catch the stock stays.
  C <- 0.2 * R1 * (1 / 2 + 1 / 3)
  events <- walk_events(3, rep(list(list(remove_at())), 3))
  w <- walk_run(walk_model(events, catches(events, C), initial_f = F))
  expect_equal(w$numbers, array(R1 * c(1, 1 / 2, 1 / 3), c(3, 1, 4)), tolerance = tol)
  # Two pulses that each leave sqrt(0.8), with the F shared between them.
  events <- walk_events(3, rep(list(list(remove_at(0), remove_at(0.5))), 3))
  u <- 1 - sqrt(0.8)
  at_2 <- (1 / 2 + 1 / 3) * R1
  C <- c(u * at_2, u * at_2 * sqrt(0.8) * sqrt(0.5))
  w <- walk_run(walk_model(events, catches(events, rep(C, 3)), initial_f = F, n_pulse = 2L))
  expect_equal(w$numbers, array(R1 * c(1, 1 / 2, 1 / 3), c(3, 1, 4)), tolerance = tol)

  # Partly selected fish: one pulse leaves 1 - 0.5 x 0.2, two (1 - 0.5 (1 - sqrt(0.8)))^2.
  for (n_pulse in 1:2) {
    x <- (1 - 0.5 * (1 - 0.8^(1 / n_pulse)))^n_pulse
    S <- 0.5 * x
    L <- c(1, S, S^2 / (1 - S))
    phi <- L[2] + 2 * L[3]
    w <- start(selectivity = list(rep(0.5, 3)), n_pulse = n_pulse)
    expect_equal(w$numbers[, 1, 1], (120 - 30 / phi) * L, tolerance = 1e-12)
  }
  # An F that leaves no equilibrium: recruitment has its floor, and a penalty.
  S <- 0.5 * exp(-5)
  w <- walk_run(walk_model(one, initial_f = 5, selectivity = list(rep(1, 3))))
  L <- c(1, S, S^2 / (1 - S))
  x <- (120 - 30 / (L[2] + 2 * L[3])) / 100
  expect_lt(x, 0)
  expect_equal(w$numbers[1, 1, 1], 100 * 0.001 / (2 - x / 0.001), tolerance = 1e-10)
  expect_equal(w$initial_penalty, (0.001 - x)^2 / 0.001, tolerance = 1e-10)
  expect_equal(w$penalty, w$initial_penalty)
})

test_that("deviations of recruitment and of the initial ages", {
  w <- walk_run(walk_model(walk_events(1), deviation = 0.3, bias = 1))
  first <- 100 * exp(0.3 - 0.6^2 / 2)
  expect_equal(w$numbers[, 1, 2], c(first, 50, 50))
  expect_equal(w$numbers_unfished, w$numbers)
  # Two ages have an initial deviation, the plus group has none.
  w <- walk_run(walk_model(walk_events(1), bias = 0.5, initial_deviation = c(0.2, -0.1)))
  start <- c(100, 50, 50) * exp(c(0.2 - 0.25 * 0.36, -0.1 - 0.25 * 0.36, 0))
  expect_equal(w$numbers[, 1, 1], start)
  expect_equal(w$numbers_unfished[, 1, 1], start)

  # The map: M z, with a row that two elements make.
  inputs <- walk_model(walk_events(3))$inputs
  inputs$deviation_map <- list(entries = data.frame(row = c(2, 1, 2, 3), column = 1:4,
                                                    weight = c(0.5, 1, 2, 1)))
  parameters <- replace(inputs$parameters, "rdev_est", list(c(0.1, 0.2, 0.3, 0.7)))
  expect_equal(.opal_recruitment_multiplier(parameters, inputs),
               exp(c(0.2, 0.05 + 0.6, 0.7)))
})

test_that("the walk goes on from any state, a step at a time", {
  events <- walk_events(3, rep(list(list(remove_at())), 3))
  model <- walk_model(events, catches(events, c(10, 20, 30), accumulator = 1:3), n_accumulator = 3L)
  w <- walk_run(model)
  initial <- .opal_initial_state(model$inputs$parameters, model$inputs, model$curves)
  state <- initial$state
  for (s in 0:3) {
    part <- .opal_walk(state, events[events$step == s, ], model$inputs, model$curves,
                       initial$stock_recruit, rep(1, 3), keep_history = s > 0)
    state <- part$state
    if (s == 2) {
      expect_equal(part$numbers, w$numbers[, , 2:3, drop = FALSE])
      expect_equal(part$compositions[[2]], w$compositions[[2]])
      expect_identical(is.na(part$harvest_rate), c(TRUE, FALSE, TRUE))
      # Every record has its full length, NA where the steps walked so far do not reach.
      for (name in c("spawning_output", "spawning_output_unfished")) {
        expect_identical(part[[name]], c(w[[name]][1:3], NA), label = name)
      }
      for (name in c("cap", "removal_penalty", "recruits", "catch")) {
        expect_identical(unname(part[[name]]), c(NA, unname(w[[name]][2]), NA), label = name)
      }
      expect_identical(names(part$cap), names(w$cap))
      expect_true(all(is.na(part$compositions[[1]])) && all(is.na(part$compositions[[3]])))
    }
  }
  expect_identical(state$numbers, w$numbers_end)
  expect_identical(unlist(state$spawning_output), w$spawning_output)
})

test_that("a composition is NA where the walk did not reach it, and 0 without an event", {
  # A snapshot in step 1, the same with a removal in step 2, and an accumulator without events.
  events <- walk_events(2, list(list(list(kind = "snapshot", fraction = 0, ref = 1L)),
                                list(remove_at())))
  model <- walk_model(events, catches(events, 10, accumulator = 2L), n_accumulator = 3L)
  initial <- .opal_initial_state(model$inputs$parameters, model$inputs, model$curves)
  walk <- function(state, step) {
    .opal_walk(state, events[events$step == step, ], model$inputs, model$curves,
               initial$stock_recruit, rep(1, 2))
  }
  none <- matrix(NA_real_, 3, 1)
  start <- walk(initial$state, 0)
  expect_identical(start$compositions, list(none, none, matrix(0, 3, 1)))
  first <- walk(start$state, 1)
  # Selectivity 0, 1, 1 on 100, 50, 50.
  expect_equal(first$compositions, list(matrix(c(0, 50, 50)), none, matrix(0, 3, 1)))
  second <- walk(first$state, 2)
  expect_identical(second$compositions[c(1, 3)], list(none, matrix(0, 3, 1)))
  expect_equal(sum(second$compositions[[2]]), 10, tolerance = 1e-6)
})

test_that("catch that cannot be taken is reported by fleet and step (R53)", {
  events <- walk_events(2, rep(list(list(remove_at())), 2))
  at <- events$event[events$kind == "removal"]
  model <- walk_model(events, catches(events, c(200, 75, 1), c(TRUE, FALSE, FALSE), c(1L, 2L, 2L),
                                      1:3, at[c(1, 1, 2)]), n_accumulator = 3L)
  w <- walk_run(model)
  cap <- (1 - 0.001 * log(2)) / 1.1
  expect_equal(w$cap, c(cap, 1), tolerance = tol, ignore_attr = TRUE)
  x <- .opal_catch_not_taken(w, model$inputs)
  expect_identical(x$step, c(1L, 1L))
  expect_identical(x$fleet, c("a", "b"))
  expect_equal(x$not_taken, c(200, 75) * (1 - cap), tolerance = 1e-6)
  expect_equal(w$catch, c(200 * cap, 75 * cap, 1), tolerance = tol)
  # The accumulators have the catch that was taken.
  expect_equal(w$compositions[[1]], cbind(0.8 * cap * c(0, 50, 50)), tolerance = tol)
  expect_equal(w$compositions[[2]], cbind(0.6 * cap * c(100, 25, 0)), tolerance = tol)
  expect_equal(sum(w$removal_penalty), w$penalty)
  expect_identical(nrow(.opal_catch_not_taken(w, model$inputs, tolerance = 0.5)), 0L)
})

test_that("catch that a fleet finds no fish for is not taken, with a factor of 1 (R53)", {
  # 50 fish from 200 with the selectivity s at every age: the rate at age is
  # 50 s / (200 s + 1e-6), at most 1/4, and 200 times it is taken.
  for (s in c(1e-8, 1e-10, 0)) {
    events <- walk_events(1, list(list(remove_at())))
    model <- walk_model(events, catches(events, 50), selectivity = list(rep(s, 3)))
    w <- walk_run(model)
    taken <- 50 * 200 * s / (200 * s + 1e-6)
    expect_equal(w$cap, 1, ignore_attr = TRUE)
    # The rate at age is low, so only the penalty on lost catch sees it (R29).
    expect_gt(w$lost_catch_penalty, 0)
    expect_equal(w$penalty - w$lost_catch_penalty, 0, tolerance = 1e-8)
    expect_equal(w$catch, taken, tolerance = 1e-9)
    expect_equal(w$catch_not_taken, 50 - taken, tolerance = 1e-9)
    expect_equal(.opal_catch_not_taken(w, model$inputs)$not_taken, 50 - taken, tolerance = 1e-9)
  }

  # A fleet whose selectivity has moved above the largest fish.
  e <- .opal_engine_inputs(engine_config())
  p <- e$parameters
  p$log_B0 <- log(5000)
  expect_identical(nrow(.opal_catch_not_taken(.opal_engine(p, e, keep_history = TRUE), e)), 0L)
  p$par_sel[1] <- p$par_sel[1] + 9
  w <- .opal_engine(p, e, keep_history = TRUE)
  x <- .opal_catch_not_taken(w, e)
  expect_identical(x$fleet, rep("a", 5))
  expect_equal(sum(x$not_taken), 500 - sum(w$catch[e$removals$fleet == "a"]))
  expect_gt(sum(x$not_taken), 400)
})

test_that("a removal function that returns something else is an error (R12)", {
  events <- walk_events(1, list(list(remove_at())))
  model <- walk_model(events, catches(events, c(10, 5), selectivity = 1:2,
                                      event = events$event[events$kind == "removal"]))
  returns <- function(change) function(...) change(.opal_harvest_rate_removal(...))
  expect_error(walk_run(model, removal = returns(function(x) {
    names(x)[names(x) == "catch_at_age"] <- "catch"
    x
  })), "missing: catch_at_age.", fixed = TRUE)
  expect_error(walk_run(model, removal = returns(function(x) x$numbers)),
               "missing: numbers, catch_at_age, available, catch, harvest_rate, cap and penalty.",
               fixed = TRUE)
  expect_error(walk_run(model, removal = returns(function(x) {
    x$catch_at_age <- x$catch_at_age[1]
    x
  })), "`catch_at_age` as a list with one element per fleet (2 here), not 1", fixed = TRUE)
  expect_error(walk_run(model, removal = returns(function(x) {
    x$harvest_rate <- sum(x$harvest_rate)
    x
  })), "`harvest_rate` as a vector with one element per fleet (2 here), not 1", fixed = TRUE)
  # The lost-catch part of the penalty may be left out; when it is there, it is by fleet.
  expect_identical(walk_run(model, removal = returns(function(x) {
    x$lost_penalty <- NULL
    x
  }))$lost_catch_penalty, c(0, 0))
  for (keep_history in c(FALSE, TRUE)) {
    expect_error(walk_run(model, keep_history, removal = returns(function(x) {
      x$lost_penalty <- sum(x$lost_penalty)
      x
    })), "`lost_penalty` as a vector with one element per fleet (2 here), not 1", fixed = TRUE)
  }
})

test_that("a model without a length grid equals the same model with one", {
  cfg <- engine_config_at_age()
  none <- .opal_engine_inputs(cfg)
  expect_null(none$length_bins)
  with_grid <- cfg
  with_grid$settings <- rbind(with_grid$settings, engine_config()$settings[
    grepl("^length_bin_|^length_edge", engine_config()$settings$setting), ])
  grid <- .opal_engine_inputs(with_grid)
  expect_false(is.null(grid$length_bins))
  a <- .opal_engine(none$parameters, none, keep_history = TRUE)
  b <- .opal_engine(grid$parameters, grid, keep_history = TRUE)
  expect_null(a$biology[[1]]$key)
  expect_identical(dim(b$biology[[1]]$key[[1]]$value)[2], 6L)
  b$biology[[1]][c("length", "sd", "key")] <- list(NULL)
  expect_identical(a, b)
})

test_that("the walk calls the functions of forms that a user registers", {
  forms <- .opal_forms
  # A curve with one more slot than the logistic, and M at age from length.
  forms$selectivity_age$forms$toy <- .opal_form_entry(
    "selectivity", engine = function(x, par) par[3] / (1 + exp(-(x - par[1]) * par[2])))
  forms$natural_mortality$forms$toy <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, options) par$M[1] * x[1] / x)
  local_mocked_bindings(.opal_forms = forms)
  e <- .opal_engine_inputs(engine_config_at_age())
  s <- which(e$versions$quantity == "selectivity_age")
  e$versions$form[s] <- "toy"
  e$versions$form[e$versions$quantity == "natural_mortality"] <- "toy"
  e$parameters$par_sel <- rep(c(3, 1.5, 0.9), length(s))
  e$version_values <- rbind(
    e$version_values[!(e$version_values$version %in% s), ],
    data.frame(version = rep(s, each = 3), index = rep(1:3, length(s)), parameter = "par_sel",
               position = seq_len(3 * length(s))))
  w <- .opal_engine(e$parameters, e)
  expect_equal(c(w$biology[[1]]$natural_mortality), 0.2 / (1:6))
  used <- e$removals$selectivity[1]
  expect_equal(c(w$selectivity[[1]][[used]]), 0.9 / (1 + exp(-(1:6 - 3) * 1.5)))
})

test_that("a stock-recruit form without B0, alpha and beta runs, and they are not reported", {
  # Recruitment is R0 whatever the spawning output.
  forms <- .opal_forms
  forms$stock_recruit$forms$constant <- .opal_form_entry(
    c("B0", "steepness", "sigma_r"), engine = function(x, par, options) {
      R0 <- exp(par$log_B0) / options$spawning_per_recruit
      list(R0 = R0, recruits = function(SB) R0, equilibrium = function(phi) R0)
    })
  local_mocked_bindings(.opal_forms = forms)
  events <- walk_events(2, rep(list(list(remove_at())), 2))
  model <- walk_model(events, catches(events, c(50, 0), TRUE))
  model$inputs$versions$form <- "constant"
  w <- walk_run(model)
  # R0 = 150 / 1.5. A fifth of ages 2 and 3 is caught: 50 and 20 + 20 fish are left.
  expect_equal(w$recruits, c(100, 100))
  expect_equal(w$numbers[, 1, 2], c(100, 50, 40), tolerance = tol)
  expect_equal(w$spawning_output, c(150, 130, 50 + 2 * 45), tolerance = tol)
  expect_equal(w[["R0"]], 100)
  expect_false(any(c("B0", "alpha", "beta") %in% names(w)))
  expect_false(anyNA(names(w)) || any(names(w) == ""))
  # On the tape: spawning output is 1.5 R0, less the catch of 20 fish; its derivative by log B0
  # is that of the unfished stock, 150.
  p <- model$inputs$parameters
  F <- RTMB::MakeTape(function(x) {
    walk_run(model, FALSE, replace(p, "log_B0", list(x)))$spawning_output[2]
  }, p$log_B0)
  expect_equal(F$jacobian(p$log_B0)[1], 150, tolerance = 1e-6)
})

test_that("the walk takes the biology of each step", {
  e <- .opal_engine_inputs(engine_late_mortality())
  w <- .opal_engine(e$parameters, e, keep_history = TRUE)
  gone <- w$numbers_unfished[2, 1, 2:6] / w$numbers_unfished[1, 1, 1:5]
  expect_equal(-log(gone), c(0.2, 0.2, 0.4, 0.4, 0.4), tolerance = 1e-12)
  # The initial state is in equilibrium with the biology of step 1.
  expect_equal(w$numbers_unfished[, 1, 1] / w$R0,
               exp(-0.2 * 0:5) / c(1, 1, 1, 1, 1, 1 - exp(-0.2)), tolerance = 1e-12)
})

# 5 / 12 and 7 / 12 of a year by steps of 1 month, and 10 / 12 and 14 / 12 by steps of 2, are
# not exactly 5 and 7 steps. Every whole number of steps of a quarter is exact.
test_that("a first age that is a whole number of steps but for rounding is one", {
  expect_true(all((1:24 * 3 / 12) / (3 / 12) == 1:24))
  for (months in 1:2) for (first in c(5, 7)) {
    dt <- months / 12
    label <- paste("first age", first, "by", months, "months")
    expect_false((first * months / 12) / dt == first)
    # The lengths are those of the first and of the last class.
    bio <- engine_biology(growth = c(L1 = 30, L2 = 60, k = 0.3, A1 = first * dt,
                                     A2 = (first + 11) * dt), maturity = 1, n_age = 12)
    cfg <- engine_multipliers(engine_config(bio, engine_data(years = 2001:2002), dt = dt), 2:4)
    cfg <- engine_quiet(form(cfg, "selectivity_age", form = "logistic"))
    cfg$settings$value[[which(cfg$settings$setting == "min_age")]] <- first * months / 12
    e <- .opal_engine_inputs(cfg)
    expect_identical(e$options$first_age, first, label = label)
    w <- .opal_engine(e$parameters, e, keep_history = TRUE)
    # Everything that the engine makes, numbers at age included, is that of the whole number.
    whole <- e
    whole$options$first_age <- first
    expect_identical(w, .opal_engine(e$parameters, whole, keep_history = TRUE), label = label)

    # The K multipliers act from the second to the fourth age class of the model.
    growth <- get_growth(12, first, first + 11, 30, 60, log(0.3 * dt), min_age = first,
                         log_k_mult = log(c(0.9, 1.1, 1.2)), k_mult_ages = first + 1:3)
    expect_equal(c(w$biology[[1]]$length), growth, tolerance = 1e-12, label = label)
    number <- .opal_engine_selectivity_at(e, "a", 1L)
    version <- engine_selectivity_version(e, number)
    expect_identical(e$versions$quantity[version], "selectivity_age")
    par <- .opal_engine_version_values(version, e$parameters, e)$par[[1]]
    expect_identical(c(w$selectivity[[1]][[number]]), sel_logistic(first + 0:11, par),
                     label = label)
  }
})

# M = log 2 and three classes: unfished numbers per recruit (1, 1/2, 1/2). Spawning
# potential at age `potential`, B0 150 and steepness 0.6.
engine_youngest <- function(potential, preset = "default") {
  bio <- engine_biology(natural_mortality = log(2), n_age = 3, steepness = 0.6,
                        growth = c(L1 = 20, L2 = 60, k = 0.3, A1 = 1, A2 = 3),
                        maturity = data.frame(age = 1:3, value = 1),
                        fecundity = data.frame(age = 1:3, value = potential))
  cfg <- engine_config(bio, preset = preset)
  e <- .opal_engine_inputs(engine_quiet(cfg))
  e$parameters$log_B0 <- log(150)
  # Deviations of 0 are then mean recruitment.
  e$settlement$bias_adjustment[] <- 0
  e
}

test_that("an unfished stock stays at B0 when the youngest class could spawn (R23)", {
  # The youngest class is as fecund as the next. It is left out: (1/2 + 2 x 1/2) R0 = 150.
  e <- engine_youngest(c(1, 1, 2))
  expect_identical(e$options$spawning_classes, "from_second")
  w <- .opal_engine(e$parameters, e, keep_history = TRUE)
  expect_equal(c(w$biology[[1]]$spawning_potential), c(0, 1, 2))
  expect_equal(w$R0, 100)
  steps <- nrow(e$steps)
  expect_equal(w$spawning_output_unfished, rep(150, steps + 1L), tolerance = 1e-12)
  expect_equal(w$numbers_unfished, array(c(100, 50, 50), c(3, 1, steps + 1L)), tolerance = 1e-12)

  # As in 0.2.0 it counts in B0, (1 + 1/2 + 2 x 1/2) R0 = 150, but not later, when it is
  # still empty: 30 + 2 x 30 = 90. With alpha 4 x 0.6 x 60 / 2 = 72 and beta 30 there are
  # 72 x 90 / 120 = 54 recruits. Then 27 + 2 x 30 = 87, 72 x 87 / 117 = 53.538462 recruits,
  # and 53.538462 / 2 + 2 x (27 + 30) / 2 = 83.769231.
  e <- engine_youngest(c(1, 1, 2), preset = "legacy")
  expect_identical(e$options$spawning_classes, "all")
  w <- .opal_engine(e$parameters, e, keep_history = TRUE)
  expect_equal(w$R0, 60)
  expect_equal(w$spawning_output_unfished[1:4], c(150, 90, 87, 83.769231), tolerance = 1e-8)
  expect_equal(w$recruits_unfished[1:2], c(54, 53.538462), tolerance = 1e-8)
})

test_that("setup can say how much spawning output of the youngest class is left out", {
  # 1 of 1 + 1/2 + 2 x 1/2 = 2.5: 40%.
  expect_message(share <- .opal_engine_spawning_message(engine_youngest(c(1, 1, 2))),
                 "the youngest age class, 40% of.*Shorter time steps",
                 class = "opal_setup_spawning_youngest")
  expect_equal(share, 0.4)
  # 0.1% and less is not worth a message, and the rule of 0.2.0 leaves nothing out.
  expect_no_message(.opal_engine_spawning_message(engine_youngest(c(0.0009, 1, 1))))
  expect_message(.opal_engine_spawning_message(engine_youngest(c(0.0015, 0.5, 0.5))), "0.3%")
  expect_no_message(.opal_engine_spawning_message(engine_youngest(c(1, 1, 2), "legacy")))
  # opal_setup() says it for the new engine only (test-messages-v7.R).
  setup <- setup_quiet(engine_config(engine_biology(maturity = 1)))
  expect_false(any(grepl("^setup_spawning_youngest", setup$messages$id)))

  # The columns that are named are those of the biology of the initial state, here the first; the
  # other one is given the other way.
  two <- engine_youngest(c(1, 1, 2))
  two$biology <- two$biology[c(1, 1), ]
  two$biology$biology <- 1:2
  text <- function(given, potential) {
    two$biology$spawning_potential <- if (given) c(1L, NA) else c(NA, 1L)
    local_mocked_bindings(.opal_engine_curves = function(...) {
      list(biology = rep(list(list(natural_mortality = matrix(0.2, 3L),
                                   spawning_potential = matrix(potential, 3L))), 2L))
    })
    conditionMessage(expect_error(.opal_engine_youngest_spawning(two)))
  }
  expect_match(text(TRUE, 0), "(`spawning_potential`)", fixed = TRUE)
  expect_match(text(FALSE, 0), "Maturity, fecundity and the sex ratio", fixed = TRUE)
  expect_match(text(TRUE, c(1, 0, 0)), "Check the spawning potential", fixed = TRUE)
  expect_match(text(FALSE, c(1, 0, 0)), "Check maturity and fecundity", fixed = TRUE)

  only <- engine_youngest(c(1, 0, 0))
  expect_error(.opal_engine_spawning_message(only), "No age class but the youngest",
               class = "opal_setup_spawning_youngest_only")
  expect_error(.opal_engine_object(only, function(p, inputs) .opal_engine(p, inputs)$penalty),
               class = "opal_setup_spawning_youngest_only")
})
