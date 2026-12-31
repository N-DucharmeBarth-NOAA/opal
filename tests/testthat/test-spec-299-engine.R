# Spec tests of opal #299, part 1: the walk and the initial state. Written from
# dev/ENGINE-SPEC.md sections 4 and 5 and the accepted design's names, not from the
# engine. Every expected value is worked out in the test; helper-spec-299.R has the
# hand-written input tables and an independent walk in plain R.
#
# Most tests use "model H": 3 ages, survival over a step S = (0.8, 0.5, 0.6), weight
# w = (1, 3, 4), spawning potential f = (0, 2, 5), h = 0.75, B0 = 660, sigma_r = 0.6.
#   survivorship L = (1, 0.8, 0.8 * 0.5 / (1 - 0.6) = 1)
#   phi0 = 2 * 0.8 + 5 * 1 = 6.6, so R0 = 660 / 6.6 = 100
#   alpha = 4 h R0 / (5h - 1) = 300 / 2.75 = 1200 / 11
#   beta  = B0 (1 - h) / (5h - 1) = 165 / 2.75 = 60
#   unfished numbers (100, 80, 100), spawning output 2 * 80 + 5 * 100 = 660

s299_alpha <- 1200 / 11
s299_beta <- 60
s299_bh <- function(SB) s299_alpha * SB / (s299_beta + SB)

# Every call to an engine function ------------------------------------------------------

s299_engine <- function(x, keep_history = TRUE, parameters = x$parameters, ...) {
  .opal_engine(parameters, x, keep_history = keep_history, ...)
}
s299_tape <- function(x, objective, ...) .opal_engine_object(x, objective, ...)
s299_L <- function(survival, entry) .opal_survivorship(survival, entry)
s299_floor <- function(value) .opal_smooth_floor(value)
# The operator takes the survival over the interval, exp(-M d).
s299_survive <- function(N, mortality, interval) {
  .opal_walk_survival(N, exp(-mortality * interval))
}
s299_age <- function(N) .opal_walk_ageing(N)
s299_settle <- function(N, recruits) .opal_walk_settlement(N, recruits)    # by partition
s299_options <- function(penalty_reads = "largest_rate") {
  list(penalty_reads = penalty_reads, cap_eps = 0.001, catch_penalty_eps = 0.001)
}
# `selectivity`: one curve per fleet, each a vector or [age, partition]; a matrix here
# is [age, fleet] and is split.
s299_remove <- function(N, catch, in_weight, selectivity, weight) {
  if (is.matrix(selectivity)) {
    selectivity <- lapply(seq_len(ncol(selectivity)), function(r) selectivity[, r])
  }
  .opal_harvest_rate_removal(N, catch, in_weight, selectivity,
                             lapply(selectivity, `*`, weight), NULL, s299_options())
}

s299_num <- function(x) as.numeric(unname(x))
s299_equal <- function(x, y, tolerance = 1e-10, label = NULL) {
  expect_equal(s299_num(x), s299_num(y), tolerance = tolerance, label = label)
}

s299_catch <- function(step, fraction, fleet, catch, ...) {
  data.frame(step = step, fraction = fraction, fleet = fleet, catch = catch, ...)
}

# The hand-written tables -------------------------------------------------------------

test_that("3: the hand-written tables have the names and columns of #298's", {
  skip_on_cran()
  cfg <- engine_config_at_age(n_age = 3)
  cfg <- engine_quiet(initial_state(cfg, initial_f = c(a = 0.1), deviations = c(0.1, 0, 0)))
  real <- engine_quiet(.opal_engine_inputs(cfg))
  s299_register()
  x <- s299_model(n_step = 2, initial_f = c(a = 0.1), z = c(0, 0, 0),
                  catch = s299_catch(1, 0, "a", 1),
                  index = data.frame(step = 1, fraction = 0, fleet = "a"),
                  snapshot = data.frame(step = 1, fraction = 0, fleet = "a"))
  expect_true(all(names(real) %in% names(x)))
  # The design adds these to #298's tables (design section 4).
  extra <- list(accumulators = "selectivity", settlement = "spawning_record",
                initial_removals = "source")
  for (table in c("steps", "events", "removals", "index_records", "accumulators", "versions",
                  "version_index", "version_values", "biology", "initial_removals",
                  "initial_ages", "settlement", "partitions")) {
    expect_true(all(names(real[[table]]) %in% names(x[[table]])), label = table)
    expect_true(all(setdiff(names(x[[table]]), names(real[[table]])) %in% extra[[table]]),
                label = table)
  }
  expect_true(all(names(real$options) %in% names(x$options)))
  # The events run in R10's order, numbered in that order.
  expect_equal(x$events$kind[x$events$step == 1],
               c("index", "snapshot", "removal", "survival", "ageing", "spawning",
                 "settlement"))
  expect_equal(x$events$event, seq_len(nrow(x$events)))
})

# Each operator alone ---------------------------------------------------------------------

test_that("R23/R24: survivorship with a plus group, and by partition", {
  # L = (1, 0.8, 0.8 * 0.5 / (1 - 0.6)); partitions get 0.25 and 0.75 of the recruit.
  s299_equal(s299_L(c(0.8, 0.5, 0.6), 1), c(1, 0.8, 1))
  s299_equal(s299_L(c(0.8, 0.5, 0.6), c(0.25, 0.75)), c(0.25, 0.2, 0.25, 0.75, 0.6, 0.75))
})

test_that("4.2 survival: exp(-M d) over part of a step, every partition", {
  M <- -log(c(0.81, 0.25, 0.16))
  N <- cbind(c(100, 80, 100), c(10, 20, 30))
  # Half a step: survival sqrt = (0.9, 0.5, 0.4).
  s299_equal(s299_survive(N, M, 0.5), c(90, 40, 40, 9, 10, 12))
  # A quarter: fourth roots.
  s299_equal(s299_survive(N, M, 0.25), N * c(0.81, 0.25, 0.16)^0.25)
  s299_equal(s299_survive(N, M, 1), c(81, 20, 16, 8.1, 5, 4.8))
})

test_that("4.2 ageing: each class moves up, the last is a plus group", {
  N <- cbind(c(7, 11, 13), c(1, 2, 3))
  s299_equal(s299_age(N), c(0, 7, 24, 0, 1, 5))
  s299_equal(s299_age(matrix(c(5, 4, 3, 2, 1), 5, 1)), c(0, 5, 4, 3, 3))
})

test_that("4.2 settlement: recruits are added to age class 1 of their partitions", {
  N <- cbind(c(1, 2, 3), c(4, 5, 6))
  s299_equal(s299_settle(N, c(0, 30)), c(1, 2, 3, 34, 5, 6))
  s299_equal(s299_settle(N, c(10, 20)), c(11, 2, 3, 24, 5, 6))
})

test_that("R23: the smooth floor, value and penalty", {
  # Below eps = 0.001: eps / (2 - x / eps), penalty (eps - x)^2 / eps.
  # x = -0.3: 0.001 / 302, penalty 0.301^2 / 0.001 = 90.601.
  # x = 0.0005: 0.001 / 1.5, penalty 0.00025. At and above eps: x, no penalty.
  for (case in list(c(-0.3, 0.001 / 302, 90.601), c(0.0005, 0.001 / 1.5, 0.00025),
                    c(0.001, 0.001, 0), c(0.7, 0.7, 0))) {
    out <- s299_floor(case[1])
    s299_equal(out$value, case[2])
    s299_equal(out$penalty, case[3])
  }
})

test_that("5 removal: one fleet, catch in weight and in numbers", {
  N <- matrix(c(100, 80, 100), 3, 1)
  w <- c(1, 3, 4)
  sel <- matrix(c(0, 0.5, 1), 3, 1)
  # Weight: vulnerable biomass 0 + 0.5 * 80 * 3 + 100 * 4 = 520; u = 104 / (520 + 1e-6).
  u <- 104 / (520 + 1e-6)
  out <- s299_remove(N, 104, TRUE, sel, w)
  s299_equal(out$harvest_rate, u)
  s299_equal(out$cap, 1)
  s299_equal(out$numbers, c(100, 80 * (1 - 0.5 * u), 100 * (1 - u)))
  s299_equal(out$catch_at_age[[1]], c(0, 40 * u, 100 * u))   # about (0, 8, 20)
  # Numbers: vulnerable numbers 40 + 100 = 140; u = 14 / (140 + 1e-6), about 0.1.
  u <- 14 / (140 + 1e-6)
  out <- s299_remove(N, 14, FALSE, sel, w)
  s299_equal(out$harvest_rate, u)
  s299_equal(out$catch_at_age[[1]], c(0, 40 * u, 100 * u))
  s299_equal(out$penalty, 0, tolerance = 1e-12)
})

test_that("5 removal: two fleets, both rates from the numbers before the removal", {
  N <- matrix(c(100, 80, 100), 3, 1)
  sel <- cbind(c(0, 0.5, 1), c(1, 0.5, 0))
  # Fleet a in weight (as above), fleet b in numbers: 100 + 40 = 140.
  ua <- 104 / (520 + 1e-6)
  ub <- 14 / (140 + 1e-6)
  H <- c(ub, 0.5 * ua + 0.5 * ub, ua)                        # about (0.1, 0.15, 0.2)
  out <- s299_remove(N, c(104, 14), c(TRUE, FALSE), sel, c(1, 3, 4))
  s299_equal(out$harvest_rate, c(ua, ub))
  s299_equal(out$numbers, N * (1 - H))                       # about (90, 68, 80)
  s299_equal(out$catch_at_age[[1]], N * ua * sel[, 1])
  s299_equal(out$catch_at_age[[2]], N * ub * sel[, 2])
})

test_that("R20/5: one rate over two partitions that differ", {
  N <- cbind(c(60, 30, 20), c(40, 50, 80))                   # totals (100, 80, 100)
  u <- 14 / (140 + 1e-6)
  sel <- c(0, 0.5, 1)
  out <- s299_remove(N, 14, FALSE, matrix(sel, 3, 1), c(1, 3, 4))
  s299_equal(out$harvest_rate, u)
  s299_equal(out$numbers, N * (1 - u * sel))
  s299_equal(out$catch_at_age[[1]], N * u * sel)
})

# The initial state (R23) -------------------------------------------------------------

test_that("R23/R24: an unfished model starts at equilibrium and stays there", {
  s299_register()
  r <- s299_engine(s299_model(n_step = 40))
  s299_equal(c(r$B0, r$R0, r$alpha, r$beta, r$sigma_r), c(660, 100, s299_alpha, 60, 0.6))
  s299_equal(r$spawning_output, rep(660, 41))
  s299_equal(r$spawning_output_unfished, rep(660, 41))
  s299_equal(r$numbers, rep(c(100, 80, 100), 41))
  s299_equal(r$numbers_unfished, rep(c(100, 80, 100), 41))
  s299_equal(r$recruits, rep(100, 40))
  s299_equal(r$numbers_end, c(100, 80, 100))
  s299_equal(r$biology[[1]]$natural_mortality, -log(c(0.8, 0.5, 0.6)))
  s299_equal(r$biology[[1]]$spawning_potential, c(0, 2, 5))
  s299_equal(c(r$penalty, r$initial_penalty), c(0, 0), tolerance = 1e-12)
})

test_that("R23: initial F, one application, is at its own equilibrium", {
  s299_register()
  # exp(-F) = 0.6 per step, selectivity (0, 0.5, 1): x = 1 - 0.4 sel = (1, 0.8, 0.6).
  # Survival (0.8, 0.4, 0.36): L = (1, 0.8, 0.8 * 0.4 / 0.64 = 0.5), phi = 1.6 + 2.5 = 4.1.
  # R1 = alpha - beta / phi (= 94.45...); N = R1 (1, 0.8, 0.5); unfished (100, 80, 100).
  R1 <- s299_alpha - 60 / 4.1
  r <- s299_engine(s299_model(initial_f = c(a = -log(0.6))))
  s299_equal(r$numbers[, 1, 1], R1 * c(1, 0.8, 0.5))
  s299_equal(r$numbers_unfished[, 1, 1], c(100, 80, 100))
  s299_equal(r$spawning_output[1], 4.1 * R1)
  s299_equal(r$spawning_output_unfished[1], 660)
  s299_equal(s299_bh(4.1 * R1), R1)      # the curve gives the recruitment back
  s299_equal(r$initial_penalty, 0, tolerance = 1e-12)
})

test_that("R23: two applications (legacy), and two fleets", {
  s299_register()
  F_a <- -log(0.6)
  # k = 2: each takes 1 - sqrt(0.6) of the selected fish. Age 2 (selectivity 0.5):
  # x = 1 - 0.5 (1 - sqrt(0.6)) = (1 + sqrt(0.6)) / 2, twice; age 3: x^2 = 0.6.
  q <- (1 + sqrt(0.6)) / 2
  S <- c(0.8, 0.5 * q^2, 0.36)
  L <- c(1, 0.8, 0.8 * S[2] / 0.64)
  phi <- 2 * L[2] + 5 * L[3]
  r <- s299_engine(s299_model(initial_f = c(a = F_a), initial_f_pulses = 2))
  s299_equal(r$numbers[, 1, 1], (s299_alpha - 60 / phi) * L)
  # Two fleets, one application: exp(-F) = 0.8 for "one" (all ages) and 0.6 for "a":
  # x = 1 - 0.2 - 0.4 (0, 0.5, 1) = (0.8, 0.6, 0.4); the removals add, not multiply.
  S <- c(0.64, 0.3, 0.24)
  L <- c(1, 0.64, 0.64 * 0.3 / 0.76)
  phi <- 2 * L[2] + 5 * L[3]
  r <- s299_engine(s299_model(initial_f = c(a = F_a, one = -log(0.8))))
  s299_equal(r$numbers[, 1, 1], (s299_alpha - 60 / phi) * L)
})

test_that("R23: under the default preset initial_f does not depend on the catch pulses", {
  s299_register()
  one <- s299_model(initial_f = c(a = 0.3), catch = s299_catch(1, 0, "one", 10))
  two <- s299_model(initial_f = c(a = 0.3),
                    catch = s299_catch(c(1, 1), c(0, 0.5), "one", c(5, 5)))
  s299_equal(s299_engine(two)$numbers[, 1, 1], s299_engine(one)$numbers[, 1, 1])
})

test_that("R23: the floor on initial survival, and its penalty", {
  s299_register()
  # Two fleets on age 3 alone, each taking 1 - exp(-F) = 0.6: x3 = -0.2, floored to
  # 0.001 / (2 + 200), penalty 0.201^2 / 0.001 = 40.401.
  x <- s299_model(sel = list(c = c(0, 0, 1), d = c(0, 0, 1)),
                  initial_f = c(c = -log(0.4), d = -log(0.4)))
  r <- s299_engine(x)
  floored <- 0.001 / 202
  L <- c(1, 0.8, 0.4 / (1 - 0.6 * floored))
  R1 <- s299_alpha - 60 / (2 * L[2] + 5 * L[3])
  s299_equal(r$initial_penalty, 40.401)
  s299_equal(r$penalty, 40.401)
  s299_equal(r$numbers[, 1, 1], R1 * L)
})

test_that("R23: the floor on equilibrium recruitment, and its penalty", {
  s299_register()
  # One fleet on all ages taking 0.99: x = 0.01, survival (0.008, 0.005, 0.006).
  # alpha - beta / phi is far below 0, so R_eq / R0 = r is floored.
  r <- s299_engine(s299_model(initial_f = c(one = -log(0.01))))
  L <- s299_survivorship(c(0.008, 0.005, 0.006))
  ratio <- (s299_alpha - 60 / (2 * L[2] + 5 * L[3])) / 100
  expect_lt(ratio, 0)
  R1 <- 100 * 0.001 / (2 - ratio / 0.001)
  s299_equal(r$numbers[, 1, 1], R1 * L)
  s299_equal(r$initial_penalty, (0.001 - ratio)^2 / 0.001)
})

test_that("R23: initial-age deviations multiply the fished and the unfished numbers", {
  s299_register()
  z <- c(0.2, -0.1, 0.3)
  b <- c(1, 0, 0.5)
  # d = exp(z - b sigma^2 / 2) with sigma = 0.6.
  d <- exp(c(0.2 - 0.18, -0.1, 0.3 - 0.09))
  r <- s299_engine(s299_model(z = z, z_bias = b))
  s299_equal(r$numbers[, 1, 1], c(100, 80, 100) * d)
  s299_equal(r$numbers_unfished[, 1, 1], c(100, 80, 100) * d)
  s299_equal(r$spawning_output[1], 160 * d[2] + 500 * d[3])
})

test_that("R23: the initial state is unchanged by a walked step, one pulse and two", {
  s299_register()
  F_init <- -log(0.6)
  S <- c(0.8, 0.5, 0.6)
  sel <- c(0, 0.5, 1)
  # One pulse: the step takes u = 1 - exp(-F) = 0.4 of the selected fish of the initial
  # state R1 (1, 0.8, 0.5); ages 2 and 3, plus group included, must come back.
  N <- (s299_alpha - 60 / 4.1) * c(1, 0.8, 0.5)
  x <- s299_model(initial_f = c(a = F_init),
                  catch = s299_catch(1, 0, "a", 0.4 * (sum(N * sel) + 1e-6)))
  r <- s299_engine(x)
  s299_equal(r$numbers[, 1, 1], N)
  s299_equal(r$harvest_rate, 0.4)
  s299_equal(r$numbers_end, N)
  # Two pulses (legacy): u = 1 - sqrt(0.6) each, the second after half the survival.
  u <- 1 - sqrt(0.6)
  # Age 1 is not selected, age 2 half, age 3 fully.
  L <- c(1, 0.8, 0.8 * 0.5 * (1 - 0.5 * u)^2 / (1 - 0.6 * (1 - u)^2))
  N <- (s299_alpha - 60 / (2 * L[2] + 5 * L[3])) * c(1, L[2], L[3])
  half <- N * (1 - u * sel) * sqrt(S)
  catch <- u * c(sum(N * sel) + 1e-6, sum(half * sel) + 1e-6)
  x <- s299_model(initial_f = c(a = F_init), initial_f_pulses = 2,
                  catch = s299_catch(c(1, 1), c(0, 0.5), c("a", "a"), catch))
  r <- s299_engine(x)
  s299_equal(r$numbers[, 1, 1], N)
  s299_equal(r$harvest_rate, c(u, u))
  s299_equal(r$numbers_end, N)
})

# Settlement and spawning ---------------------------------------------------------------

test_that("4.2: recruits use the spawning output at the boundary, age class 1 empty", {
  s299_register()
  # f = (1, 2, 5): phi0 = 7.6, so B0 = 760 gives R0 = 100; alpha = 1200 / 11 as before,
  # beta = 760 * 0.25 / 2.75 = 760 / 11. The initial record counts age class 1 (760);
  # at the end of step 1 it is empty: 660, and recruits are below 100.
  # The legacy form: the youngest class counts in B0.
  r <- s299_engine(s299_model(f = c(1, 2, 5), B0 = 760, n_step = 2, youngest = "in"))
  R1 <- (1200 / 11) * 660 / (760 / 11 + 660)
  s299_equal(r$spawning_output[1:2], c(760, 660))
  s299_equal(r$recruits[1], R1)
  # (R1, 80, 100) survives and ages to (0, 0.8 R1, 40 + 60).
  s299_equal(r$spawning_output[3], 2 * 0.8 * R1 + 5 * 100)
  s299_equal(r$numbers[1, 1, 2], R1)
})

test_that("4.2/R33: rdev = M z, with the bias adjustment of the settlement row", {
  s299_register()
  x <- s299_model(n_step = 2, rdev = c(0.5, -0.2), bias = c(1))
  x$deviation_map <- list(entries = data.frame(row = c(1, 1, 1, 2), column = c(2, 1, 3, 1),
                                               weight = c(1, 0.5, 1, 1)))
  # A third value, 0.1, that only step 1 takes.
  x$parameters$rdev_est <- c(x$parameters$rdev_est, 0.1)
  x$settlement$bias_adjustment <- c(1, 0.5)
  # rdev_1 = 0.1 + (-0.2) + 0.5 * 0.5 = 0.15; rdev_2 = 0 + 0.5.
  r <- s299_engine(x)
  R1 <- 100 * exp(0.15 - 0.18)          # SB at the end of step 1 is 660 = B0
  s299_equal(r$recruits[1], R1)
  s299_equal(r$numbers_unfished[1, 1, 2], R1)
  # Step 2: numbers (R1, 80, 100) age to (0, 0.8 R1, 40 + 60).
  SB2 <- 1.6 * R1 + 500
  s299_equal(r$spawning_output[3], SB2)
  s299_equal(r$recruits[2], s299_bh(SB2) * exp(0.5 - 0.5 * 0.18))
})

# The walk with catch -------------------------------------------------------------------

# Step 1: fleet a takes 104 in weight and b 14 in numbers; step 2: a takes 109 in weight.
s299_two_steps <- function(...) {
  catch <- s299_catch(c(1, 1, 2), 0, c("a", "b", "a"), c(104, 14, 109),
                      in_weight = c(TRUE, FALSE, TRUE))
  s299_model(n_step = 2, catch = catch, ...)
}

test_that("4.2/5: two steps by hand, records, recruits, catch and mass balance", {
  s299_register()
  index <- data.frame(step = c(1, 2), fraction = 0, fleet = c("a", "one"),
                      in_weight = c(TRUE, FALSE))
  r <- s299_engine(s299_two_steps(index = index))
  ua <- 104 / (520 + 1e-6)
  ub <- 14 / (140 + 1e-6)
  H <- c(ub, 0.5 * ua + 0.5 * ub, ua)
  N <- c(100, 80, 100) * (1 - H)                      # about (90, 68, 80)
  n2 <- N[1] * 0.8                                    # about 72
  n3 <- N[2] * 0.5 + N[3] * 0.6                       # about 82
  SB1 <- 2 * n2 + 5 * n3                              # about 554
  R1 <- s299_bh(SB1)
  # Step 2: vulnerable biomass 0.5 n2 3 + n3 4 (about 436), u about 0.25.
  u2 <- 109 / (1.5 * n2 + 4 * n3 + 1e-6)
  M2 <- c(R1, n2 * (1 - 0.5 * u2), n3 * (1 - u2))
  end <- c(0.8 * M2[1], 0.5 * M2[2] + 0.6 * M2[3])
  SB2 <- 2 * end[1] + 5 * end[2]
  R2 <- s299_bh(SB2)

  s299_equal(r$numbers[, 1, 2], c(R1, n2, n3))
  s299_equal(r$numbers[, 1, 3], c(R2, end))
  s299_equal(r$numbers_end, c(R2, end))
  s299_equal(r$spawning_output, c(660, SB1, SB2))
  s299_equal(r$spawning_output_unfished, rep(660, 3))
  s299_equal(r$numbers_unfished, rep(c(100, 80, 100), 3))
  s299_equal(r$recruits, c(R1, R2))
  s299_equal(r$recruits_unfished, c(100, 100))
  s299_equal(r$harvest_rate, c(ua, ub, u2))
  s299_equal(r$catch_at_age[[1]], c(0, 40 * ua, 100 * ua))
  s299_equal(r$catch_at_age[[2]], c(100 * ub, 40 * ub, 0))
  s299_equal(r$catch_at_age[[3]], c(0, 0.5 * u2 * n2, u2 * n3))
  s299_equal(r$catch, c(104, 14, 109), tolerance = 1e-7)
  s299_equal(r$cap, c(1, 1))
  # V of step 1: biomass of fleet a, 520; of step 2: numbers of every age.
  s299_equal(r$vulnerable, c(520 + 1e-6, R1 + n2 + n3 + 1e-6))
  # Mass balance: end = start - catch - natural deaths + recruits.
  for (s in 1:2) {
    caa <- Reduce(`+`, r$catch_at_age[if (s == 1) 1:2 else 3])
    start <- r$numbers[, 1, s]
    deaths <- (start - caa) * (1 - c(0.8, 0.5, 0.6))
    s299_equal(sum(r$numbers[, 1, s + 1]),
               sum(start) - sum(caa) - sum(deaths) + r$recruits[s], label = paste("step", s))
  }
})

test_that("mass balance in every step of a longer run, and the independent walk", {
  s299_register()
  n <- 8
  x <- s299_model(n_step = n, rdev = 0.3 * sin(seq_len(n)), bias = 1,
                  initial_f = c(one = 0.2),
                  catch = s299_catch(rep(seq_len(n), 2), 0, rep(c("a", "b"), each = n),
                                     c(30 + 5 * seq_len(n), 10 + seq_len(n)),
                                     in_weight = rep(c(TRUE, FALSE), each = n)))
  r <- s299_engine(x)
  for (s in seq_len(n)) {
    rows <- which(x$removals$event %in% x$events$event[x$events$step == s])
    caa <- Reduce(`+`, r$catch_at_age[rows])
    start <- r$numbers[, 1, s]
    deaths <- (start - caa) * (1 - c(0.8, 0.5, 0.6))
    s299_equal(sum(r$numbers[, 1, s + 1]),
               sum(start) - sum(caa) - sum(deaths) + r$recruits[s], label = paste("step", s))
  }
  loop <- s299_loop(x)
  for (name in c("spawning_output", "spawning_output_unfished", "numbers", "numbers_unfished", "recruits",
                 "harvest_rate", "penalty")) {
    s299_equal(r[[name]], loop[[name]], label = name)
  }
})

test_that("R21: without catch the fished state equals the unfished state", {
  s299_register()
  r <- s299_engine(s299_model(n_step = 6, rdev = 0.4 * cos(1:6), bias = 1,
                              z = c(0.1, -0.2, 0.3)))
  s299_equal(r$numbers, r$numbers_unfished)
  s299_equal(r$spawning_output, r$spawning_output_unfished)
  s299_equal(r$recruits, r$recruits_unfished)
  expect_gt(diff(range(r$spawning_output)), 1)      # it does move
})

test_that("R21: fishing does not change the unfished trajectory", {
  s299_register()
  dev <- c(0.3, -0.4)
  fished <- s299_engine(s299_two_steps(rdev = dev, bias = 1))
  unfished <- s299_engine(s299_model(n_step = 2, rdev = dev, bias = 1))
  s299_equal(fished$numbers_unfished, unfished$numbers_unfished)
  s299_equal(fished$spawning_output_unfished, unfished$spawning_output_unfished)
  expect_lt(fished$spawning_output[3], fished$spawning_output_unfished[3])
})

# The youngest age class in spawning output (decision of 2026-12-24) -------------------

# The youngest class as fecund as the next: f = (2, 2, 5). Default form ("out"): it
# counts nowhere, so phi0 = 2 * 0.8 + 5 = 6.6 and B0 = 660 give model H's R0 = 100.
# Legacy form ("in"): phi0 = 2 + 1.6 + 5 = 8.6, so B0 = 860 gives R0 = 100, alpha =
# 1200 / 11 and beta = 860 * 0.25 / 2.75 = 860 / 11.
test_that("youngest class, default: R0 by hand and an unfished stock stays at B0", {
  s299_register()
  r <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 660, n_step = 12, youngest = "out"))
  s299_equal(c(r$R0, r$alpha, r$beta), c(100, s299_alpha, 60))
  s299_equal(r$numbers_unfished, rep(c(100, 80, 100), 13))
  s299_equal(r$numbers, rep(c(100, 80, 100), 13))
  s299_equal(r$spawning_output, rep(660, 13))
  s299_equal(r$spawning_output_unfished, rep(660, 13))
  s299_equal(r$recruits, rep(100, 12))
})

test_that("youngest class, legacy: it counts in B0 only, and the stock falls below B0", {
  s299_register()
  r <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 860, n_step = 12, youngest = "in"))
  bh <- function(SB) (1200 / 11) * SB / (860 / 11 + SB)
  s299_equal(c(r$R0, r$alpha, r$beta), c(100, 1200 / 11, 860 / 11))
  s299_equal(r$numbers_unfished[, 1, 1], c(100, 80, 100))
  # Start: all classes, 860. End of step 1, before recruitment: (0, 80, 100), 660.
  R1 <- bh(660)                               # 72000 * 11 / 8120 = 97.54
  # (R1, 80, 100) -> (0, 0.8 R1, 100).
  SB2 <- 1.6 * R1 + 500
  R2 <- bh(SB2)
  # (R2, 0.8 R1, 100) -> (0, 0.8 R2, 0.4 R1 + 60).
  SB3 <- 1.6 * R2 + 5 * (0.4 * R1 + 60)
  R3 <- bh(SB3)
  s299_equal(r$spawning_output_unfished[1:4], c(860, 660, SB2, SB3))
  s299_equal(r$spawning_output[1:4], c(860, 660, SB2, SB3))
  s299_equal(r$recruits[1:3], c(R1, R2, R3))
  s299_equal(r$numbers[, 1, 4], c(R3, 0.8 * R2, 0.4 * R1 + 60))
  expect_true(all(r$spawning_output[-1] < 860))
  expect_true(all(r$recruits < 100))
})

test_that("youngest class: under initial F the two forms differ in phi and beta", {
  s299_register()
  # exp(-F) = 0.6 on selectivity (0, 0.5, 1): N = R1 (1, 0.8, 0.5), as above.
  F_a <- -log(0.6)
  out <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 660, initial_f = c(a = F_a),
                                youngest = "out"))
  s299_equal(out$numbers[, 1, 1], (s299_alpha - 60 / 4.1) * c(1, 0.8, 0.5))
  s299_equal(out$spawning_output[1], 4.1 * (s299_alpha - 60 / 4.1))
  # Legacy: phi = 2 + 1.6 + 2.5 = 6.1.
  R1 <- 1200 / 11 - (860 / 11) / 6.1
  inn <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 860, initial_f = c(a = F_a),
                                youngest = "in"))
  s299_equal(inn$numbers[, 1, 1], R1 * c(1, 0.8, 0.5))
  s299_equal(inn$spawning_output[1], 6.1 * R1)
})

test_that("youngest class: both forms agree when it has no spawning output", {
  s299_register()
  run <- function(youngest) {
    s299_engine(s299_two_steps(rdev = c(0.3, -0.2), bias = 1, initial_f = c(one = 0.1),
                               youngest = youngest))
  }
  out <- run("out")
  inn <- run("in")
  for (name in c("B0", "R0", "alpha", "beta", "numbers", "numbers_unfished",
                 "spawning_output", "spawning_output_unfished", "recruits",
                 "harvest_rate", "penalty")) {
    s299_equal(inn[[name]], out[[name]], label = name)
  }
})

test_that("youngest class, two partitions: left out of both, or counted in both", {
  s299_register()
  shares <- c(0.3, 0.7)
  r <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 660, n_step = 10, shares = shares,
                              youngest = "out"))
  for (p in 1:2) {
    s299_equal(r$numbers_unfished[, p, ], rep(shares[p] * c(100, 80, 100), 11))
    s299_equal(r$numbers[, p, ], rep(shares[p] * c(100, 80, 100), 11))
  }
  s299_equal(r$R0, 100)
  s299_equal(r$spawning_output, rep(660, 11))
  q <- s299_engine(s299_model(f = c(2, 2, 5), B0 = 860, n_step = 2, shares = shares,
                              youngest = "in"))
  R1 <- (1200 / 11) * 660 / (860 / 11 + 660)
  s299_equal(q$spawning_output, c(860, 660, 1.6 * R1 + 500))
  s299_equal(q$numbers[1, , 2], shares * R1)
})

test_that("youngest class, default: an error when only it spawns", {
  skip_on_cran()
  # Maturity by age class: at the youngest two (the control), then at the youngest only.
  build <- function(value) {
    bio <- engine_biology(weight = data.frame(age = 1:6, value = 1:6),
                          maturity = data.frame(age = 1:6, value = value))
    cfg <- engine_config(bio, engine_data(compositions = FALSE), preset = "default")
    cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", form = "logistic")))
    x <- engine_quiet(.opal_engine_inputs(engine_quiet(opal_setup(cfg))$config))
    # The tape builder makes this check; opal_setup() will when the new engine is the default.
    s299_tape(x, function(p, x) sum(s299_engine(x, FALSE, p)$spawning_output), silent = TRUE)
  }
  expect_type(build(c(1, 1, 0, 0, 0, 0)), "list")
  expect_error(build(c(1, 0, 0, 0, 0, 0)), "spawn|youngest", ignore.case = TRUE)
})

# Order (R10, R11) ----------------------------------------------------------------------

# 28 fish of all ages from the unfished (100, 80, 100).
s299_one_pulse <- function(fraction) {
  s299_model(catch = s299_catch(1, fraction, "one", 28))
}
# The end of step 1 after rate u: ages (0.8 (1-u) 100, (1-u) (80 * 0.5 + 100 * 0.6)).
s299_after <- function(u) c((1 - u) * 80, (1 - u) * 100)

test_that("R10: a removal before and after survival takes different rates", {
  s299_register()
  at0 <- s299_engine(s299_one_pulse(0))
  u <- 28 / (280 + 1e-6)
  s299_equal(at0$harvest_rate, u)
  s299_equal(at0$numbers_end[2:3], s299_after(u))                # about (72, 90)
  # At 0.5 the numbers are N sqrt(S): 100 sqrt(.8) + 80 sqrt(.5) + 100 sqrt(.6).
  half <- s299_engine(s299_one_pulse(0.5))
  u5 <- 28 / (100 * sqrt(0.8) + 80 * sqrt(0.5) + 100 * sqrt(0.6) + 1e-6)
  s299_equal(half$harvest_rate, u5)                              # about 0.125
  s299_equal(half$numbers_end[2:3], s299_after(u5))
})

test_that("4.2: two removals in one step, the second from what the first left", {
  s299_register()
  r <- s299_engine(s299_model(catch = s299_catch(c(1, 1), c(0, 0.5), "one", c(28, 28))))
  u1 <- 28 / (280 + 1e-6)
  u2 <- 28 / ((1 - u1) * (100 * sqrt(0.8) + 80 * sqrt(0.5) + 100 * sqrt(0.6)) + 1e-6)
  s299_equal(r$harvest_rate, c(u1, u2))
  s299_equal(r$numbers_end[2:3], (1 - u1) * s299_after(u2))
  expect_length(r$cap, 2)
})

test_that("R10/R11: the walk runs the rows of events as given and never sorts", {
  s299_register()
  x <- s299_one_pulse(0)
  swapped <- x
  i <- which(x$events$kind == "removal")
  j <- which(x$events$kind == "survival")
  swapped$events[c(i, j), ] <- x$events[c(j, i), ]
  # Survival first: the catch comes from (80, 40, 60), u = 28 / 180.
  u <- 28 / (180 + 1e-6)
  r <- s299_engine(swapped)
  s299_equal(r$harvest_rate, u)
  s299_equal(r$numbers_end[2:3], c(80 * (1 - u), 100 * (1 - u)))
  # Shuffled and sorted again by `event`, the table gives the same result.
  set.seed(299)
  shuffled <- x
  shuffled$events <- x$events[sample(nrow(x$events)), ]
  shuffled$events <- shuffled$events[order(shuffled$events$event), ]
  s299_equal(s299_engine(shuffled)$numbers_end, s299_engine(x)$numbers_end)
})

test_that("3.2: the order of the rows of one removal event changes nothing", {
  s299_register()
  x <- s299_two_steps()
  y <- x
  y$removals <- x$removals[c(2, 1, 3), ]
  r <- s299_engine(x)
  q <- s299_engine(y)
  s299_equal(q$numbers, r$numbers)
  s299_equal(q$spawning_output, r$spawning_output)
  s299_equal(q$harvest_rate, r$harvest_rate[c(2, 1, 3)])
})

# Records and accumulators --------------------------------------------------------------

test_that("R10/R11: index records before and after a removal and within a step", {
  s299_register()
  index <- data.frame(step = 1, fraction = c(0, 0.25, 0.5), fleet = c("a", "one", "one"),
                      in_weight = c(FALSE, FALSE, TRUE))
  r <- s299_engine(s299_model(index = index, catch = s299_catch(1, 0, "one", 28)))
  u <- 28 / (280 + 1e-6)
  S <- c(0.8, 0.5, 0.6)
  # At 0 the index comes before the removal: 40 + 100 = 140 fish.
  s299_equal(r$vulnerable,
             c(140 + 1e-6,
               (1 - u) * sum(c(100, 80, 100) * S^0.25) + 1e-6,
               (1 - u) * sum(c(100, 80, 100) * S^0.5 * c(1, 3, 4)) + 1e-6))
  # Splitting the survival changes nothing at the end of the step.
  s299_equal(r$numbers_end[2:3], s299_after(u))
})

test_that("R18: a snapshot is N sel; a catch-weighted accumulator adds the catch", {
  s299_register()
  x <- s299_model(
    n_step = 1,
    catch = s299_catch(c(1, 1), c(0, 0.5), "one", c(28, 28), weighted = TRUE),
    snapshot = data.frame(step = 1, fraction = c(0, 0.5), fleet = "a"))
  r <- s299_engine(x)
  u1 <- 28 / (280 + 1e-6)
  half <- (1 - u1) * c(100, 80, 100) * sqrt(c(0.8, 0.5, 0.6))
  u2 <- 28 / (sum(half) + 1e-6)
  expect_length(r$compositions, 3)
  s299_equal(r$compositions[[1]], c(0, 40, 100))
  s299_equal(r$compositions[[2]], half * c(0, 0.5, 1))
  s299_equal(r$compositions[[3]], u1 * c(100, 80, 100) + u2 * half)
})

test_that("R18: an accumulator that nothing adds to stays 0", {
  s299_register()
  x <- s299_model()
  x$accumulators <- data.frame(accumulator = 1L, fleet = "a", form = "catch_weighted",
                               open = NA_integer_, close = NA_integer_,
                               selectivity = NA_integer_)
  s299_equal(s299_engine(x)$compositions[[1]], c(0, 0, 0))
})

# Partitions (R20) ------------------------------------------------------------------------

test_that("R20: two identical partitions equal one", {
  s299_register()
  index <- data.frame(step = c(1, 2), fraction = 0, fleet = "a", in_weight = TRUE)
  args <- list(rdev = c(0.3, -0.2), bias = 1, initial_f = c(one = 0.1), index = index,
               z = c(0.1, 0, -0.1))
  one <- s299_engine(do.call(s299_two_steps, args))
  two <- s299_engine(do.call(s299_two_steps, c(args, list(shares = c(0.5, 0.5)))))
  expect_equal(dim(two$numbers), c(3, 2, 3))
  for (p in 1:2) {
    s299_equal(two$numbers[, p, ], one$numbers[, 1, ] / 2, label = paste("partition", p))
    s299_equal(two$numbers_unfished[, p, ], one$numbers_unfished[, 1, ] / 2)
    s299_equal(two$catch_at_age[[1]][, p], one$catch_at_age[[1]] / 2)
  }
  for (name in c("spawning_output", "spawning_output_unfished", "vulnerable", "harvest_rate",
                 "cap", "penalty", "R0")) {
    s299_equal(two[[name]], one[[name]], label = name)
  }
  # One row per settlement row, R before the share.
  s299_equal(two$recruits, rep(one$recruits, each = 2))
})

test_that("R20: two different partitions, each walked from the shared spawning output", {
  s299_register()
  # Shares 0.25 and 0.75; in step 1 each takes its own deviation.
  x <- s299_model(shares = c(0.25, 0.75), rdev = c(0.3, -0.2))
  x$deviation_map$entries$column <- 1:2
  r <- s299_engine(x)
  s299_equal(r$numbers[, , 1], c(25, 20, 25, 75, 60, 75))
  s299_equal(r$numbers_end[2:3, ], c(20, 25, 60, 75))      # two separate walks
  s299_equal(r$numbers_end[1, ], c(25 * exp(0.3), 75 * exp(-0.2)))
})

test_that("R20: unequal entries 0.3 and 0.7 split every quantity of the one partition", {
  s299_register()
  args <- list(rdev = c(0.3, -0.2), bias = 1, initial_f = c(one = 0.1), z = c(0.1, 0, -0.1))
  one <- s299_engine(do.call(s299_two_steps, args))
  two <- s299_engine(do.call(s299_two_steps, c(args, list(shares = c(0.3, 0.7)))))
  for (p in 1:2) {
    share <- c(0.3, 0.7)[p]
    s299_equal(two$numbers[, p, ], share * one$numbers[, 1, ], label = paste("partition", p))
    s299_equal(two$numbers_unfished[, p, ], share * one$numbers_unfished[, 1, ])
  }
  s299_equal(two$spawning_output, one$spawning_output)
  s299_equal(two$harvest_rate, one$harvest_rate)
})

test_that("R20: selectivity and weight that differ between two partitions", {
  N <- cbind(c(100, 80, 100), c(50, 40, 20))
  sel <- cbind(c(0, 0.5, 1), c(1, 0.5, 0))         # [age, partition], one fleet
  w <- cbind(c(1, 3, 4), c(2, 2, 2))
  # Vulnerable biomass: 0.5 * 80 * 3 + 100 * 4 = 520 and 50 * 2 + 0.5 * 40 * 2 = 140.
  u <- 132 / (660 + 1e-6)                          # about 0.2, one rate for the fleet
  out <- s299_remove(N, 132, TRUE, list(sel), w)
  s299_equal(out$harvest_rate, u)
  s299_equal(out$numbers, N * (1 - u * sel))
  s299_equal(out$catch_at_age[[1]], u * sel * N)
  s299_equal(out$cap, 1)
  # The cap reads the largest rate over ages and partitions: u is 594 / 660 = 0.9 where
  # selectivity is 1, so a second fleet of 0.5 on age 1 of partition 2 gives 1.4 there.
  other <- cbind(c(0, 0, 0), c(1, 0, 0))
  out <- s299_remove(N, c(594, 25), c(TRUE, FALSE), list(sel, other), w)
  u <- c(594 / (660 + 1e-6), 25 / (50 + 1e-6))
  H <- u[1] * sel + u[2] * other
  cap <- s299_cap_by_hand(max(H))
  expect_lt(cap, 0.8)
  s299_equal(out$cap, cap)
  s299_equal(out$numbers, N * (1 - H * cap))
})

test_that("design 8.3: one settlement row over a set of two partitions is split equally", {
  s299_register()
  x <- s299_model(n_step = 2, shares = c(0.5, 0.5))
  rows <- x
  drop <- x$settlement$event[c(2, 4)]
  x$events <- x$events[!(x$events$event %in% drop), ]
  x$settlement <- x$settlement[c(1, 3), ]
  x$settlement$settlement <- 1:2
  x$settlement$deviation <- 1:2
  x$settlement$partition_set <- 1L
  x$settlement$share <- 1
  x$events$ref[x$events$kind == "settlement"] <- 1:2
  x$deviation_map <- list(entries = data.frame(row = 1:2, column = 1:2, weight = 1))
  r <- s299_engine(x)
  s299_equal(r$numbers, s299_engine(rows)$numbers)
  s299_equal(r$numbers[, 1, 3], c(50, 40, 50))
})

# A removal that owns its interval (R12) ----------------------------------------------

# Test only: `catch` holds the fleet's fishing mortality over the interval (Baranov).
s299_baranov <- function(N, catch, in_weight, selectivity, selected_weight, mortality_in_interval,
                         options) {
  F_a <- catch[1] * selectivity[[1]]        # one fleet
  Z <- mortality_in_interval + F_a
  dead <- N * (1 - exp(-Z))
  list(numbers = N * exp(-Z),
       catch_at_age = list(dead * (F_a / Z)), available = list(dead * (catch[1] / Z)),
       catch = sum(dead * (F_a / Z)),
       harvest_rate = catch, cap = 1, penalty = 0)
}

test_that("R12: an owned interval over the whole step, unfished numbers included", {
  s299_register()
  Fa <- log(1.25)
  x <- s299_model(catch = s299_catch(1, 0, "a", Fa, fraction_end = 1))
  expect_false(x$events$fished[x$events$kind == "survival"])
  r <- s299_engine(x, removal = s299_baranov)
  # Z = M + F sel; numbers after = N S exp(-F sel).
  end <- c(100 * 0.8, 80 * 0.5 / sqrt(1.25), 100 * 0.6 / 1.25)
  s299_equal(r$numbers_end[2:3], c(end[1], end[2] + end[3]))     # M applied once
  Z <- -log(c(0.8, 0.5, 0.6)) + Fa * c(0, 0.5, 1)
  s299_equal(r$catch_at_age[[1]],
             c(100, 80, 100) * (1 - exp(-Z)) * Fa * c(0, 0.5, 1) / Z)
  s299_equal(r$numbers_unfished[, 1, 2], c(100, 80, 100))
  s299_equal(r$spawning_output[2], 2 * end[1] + 5 * (end[2] + end[3]))
})

test_that("R12: an owned half step, then survival of the fished numbers", {
  s299_register()
  Fa <- log(1.25)
  index <- data.frame(step = 1, fraction = 0.5, fleet = "one")
  x <- s299_model(catch = s299_catch(1, 0, "a", Fa, fraction_end = 0.5), index = index)
  r <- s299_engine(x, removal = s299_baranov)
  S <- c(0.8, 0.5, 0.6)
  kept <- exp(-Fa * c(0, 0.5, 1))
  s299_equal(r$vulnerable, sum(c(100, 80, 100) * sqrt(S) * kept) + 1e-6)
  end <- c(100, 80, 100) * S * kept
  s299_equal(r$numbers_end[2:3], c(end[1], end[2] + end[3]))
  s299_equal(r$numbers_unfished_end, c(100, 80, 100))
})

# Time steps and seasons against 0.2.0 ----------------------------------------------------

test_that("two seasons with pulses at 0 and 0.5 equal 0.2.0 with n_season = 2", {
  s299_register()
  n <- 4
  F_init <- c(a = 0.2, b = 0.1)
  catch <- expand.grid(step = seq_len(n), fraction = c(0, 0.5), fleet = c("a", "b"),
                       stringsAsFactors = FALSE)
  catch$catch <- 8 + seq_len(nrow(catch))
  catch$in_weight <- catch$fleet == "a"
  rdev <- 0.2 * sin(seq_len(n))
  x <- s299_model(n_step = n, catch = catch, rdev = rdev, bias = 1, initial_f = F_init,
                  initial_f_pulses = 2)
  r <- s299_engine(x)

  sel <- rbind(c(0, 0.5, 1), c(1, 0.5, 0))
  M <- -log(c(0.8, 0.5, 0.6))
  init <- get_initial_numbers(660, 0.75, M, c(0, 2, 5), init_F_f = unname(F_init),
                              sel_fa = sel, n_season = 2)
  obs <- array(0, c(n, 2, 2))
  obs[cbind(catch$step, ifelse(catch$fraction == 0, 1, 2),
            match(catch$fleet, c("a", "b")))] <- catch$catch
  sel_fya <- array(0, c(2, n, 3))
  w_fya <- array(0, c(2, n, 3))
  for (y in seq_len(n)) {
    sel_fya[, y, ] <- sel
    w_fya[, y, ] <- rbind(c(1, 3, 4), c(1, 3, 4))
  }
  old <- do_dynamics(
    data = list(first_yr = 1, first_yr_catch = 1, n_year = n, n_season = 2, n_fishery = 2,
                n_age = 3, catch_obs_ysf = obs, catch_units_f = c(1, 2)),
    parameters = list(rdev_y = rdev), B0 = 660, R0 = init$R0, alpha = init$alpha,
    beta = init$beta, sigma_r = 0.6, M_a = M, spawning_potential_a = c(0, 2, 5),
    weight_fya = w_fya, init_number_a = init$Ninit, init_number0_a = init$Ninit0,
    sel_fya = sel_fya, bias_adj_y = rep(1, n))

  for (a in 1:3) {
    s299_equal(r$numbers[a, 1, ], old$number_ysa[, 1, a], label = paste("age", a))
    s299_equal(r$numbers_unfished[a, 1, ], old$number0_ysa[, 1, a])
  }
  s299_equal(r$spawning_output, old$spawning_biomass_y)
  s299_equal(r$spawning_output_unfished, old$spawning_biomass0_y)
  s299_equal(r$penalty, old$lp_penalty + init$lp_penalty, tolerance = 1e-12)
  # Catch of each row of `removals`.
  step <- x$events$step[x$removals$event]
  season <- ifelse(x$events$fraction[x$removals$event] == 0, 1, 2)
  fleet <- match(x$removals$fleet, c("a", "b"))
  s299_equal(r$catch, old$catch_pred_ysf[cbind(step, season, fleet)])
})

# Quarterly data, dt = 1/4, from the configuration tables. Annual rates 0.8 give 0.2 per
# quarter; ages of 0.25 to 1 year are the age classes 1 to 4.
s299_quarterly <- function() {
  data <- engine_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = rep(2001:2002, each = 4),
                       month = rep(c(2, 5, 8, 11), 2), value = 10 * (1:8), units = "t")))
  bio <- engine_biology(
    natural_mortality = 0.8, growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 1),
    maturity = data.frame(age = (1:4) / 4, value = c(0, 0.2, 0.6, 1)),
    weight = data.frame(age = (1:4) / 4, value = 1:4), n_age = 4)
  cfg <- engine_config(bio, data, dt = 0.25, preset = "legacy")
  cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", "a", "logistic")))
  engine_quiet(.opal_engine_inputs(engine_quiet(opal_setup(cfg))$config))
}

test_that("dt = 1/4 with quarters as steps equals 0.2.0 with quarters as years", {
  skip_on_cran()
  x <- s299_quarterly()
  expect_equal(nrow(x$steps), 8L)
  expect_equal(x$constants$M, rep(0.2, 4))
  # The 0.2.0 calls below have no initial F. The legacy preset writes a constant one of
  # 1e-8, which moves the start by about 1e-8, so it is taken out of the engine's tables.
  expect_equal(x$constants$log_init_F_f, log(1e-8))
  x$initial_removals <- x$initial_removals[0, ]
  p <- x$parameters
  p$rdev_est <- 0.3 * sin(1:8)
  r <- s299_engine(x, parameters = p)

  M <- rep(0.2, 4)
  sp <- c(0, 0.2, 0.6, 1)
  B0 <- exp(p$log_B0)
  h <- exp(p$log_h)
  sigma <- exp(p$log_sigma_r)
  sel <- sel_logistic(1:4, p$par_sel[1:2])
  init <- get_initial_numbers(B0, h, M, sp)
  old <- do_dynamics(
    data = list(first_yr = 1, first_yr_catch = 1, n_year = 8, n_season = 1, n_fishery = 1,
                n_age = 4, catch_obs_ysf = array(10 * (1:8), c(8, 1, 1)), catch_units_f = 1),
    parameters = list(rdev_y = p$rdev_est), B0 = B0, R0 = init$R0, alpha = init$alpha,
    beta = init$beta, sigma_r = sigma, M_a = M, spawning_potential_a = sp,
    weight_fya = array(rep(1:4, each = 8), c(1, 8, 4)), init_number_a = init$Ninit,
    init_number0_a = init$Ninit0, sel_fya = array(rep(sel, each = 8), c(1, 8, 4)),
    bias_adj_y = x$settlement$bias_adjustment)
  for (a in 1:4) s299_equal(r$numbers[a, 1, ], old$number_ysa[, 1, a], label = paste("age", a))
  s299_equal(r$spawning_output, old$spawning_biomass_y)
  s299_equal(r$spawning_output_unfished, old$spawning_biomass0_y)
  s299_equal(r$catch, old$catch_pred_ysf[, 1, 1])
  expect_lt(r$spawning_output[9], r$spawning_output_unfished[9])
})

test_that("R50: Opakapaka under the legacy preset equals opal_model()", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  x <- engine_quiet(.opal_engine_inputs(setup_quiet(cfg)$config))
  src <- setup_legacy_sources()$opakapaka
  obj <- opaka_obj(list(data = src$data, parameters = src$parameters, map = src$map))
  perturbed <- src$parameters
  perturbed$log_B0 <- perturbed$log_B0 - 0.1
  perturbed$log_cpue_q <- perturbed$log_cpue_q + 0.05
  perturbed$rdev_y <- perturbed$rdev_y + 0.1 * sin(seq_along(perturbed$rdev_y))
  for (point in list(src$parameters, perturbed)) {
    p <- x$parameters
    for (name in c("log_B0", "log_cpue_q", "rdev_y")) p[[engine_vector(name)]][] <- point[[name]]
    free <- obj$par
    for (name in c("log_B0", "log_cpue_q", "rdev_y")) {
      at <- names(free) == name
      stopifnot(sum(at) == length(point[[name]]))
      free[at] <- point[[name]]
    }
    old <- obj$report(free)
    r <- s299_engine(x, parameters = p)
    s299_equal(r$spawning_output, old$spawning_biomass_y)
    s299_equal(r$spawning_output_unfished, old$spawning_biomass0_y)
    s299_equal(aperm(r$numbers, c(3, 2, 1)), old$number_ysa)
    s299_equal(r$penalty, old$lp_penalty, tolerance = 1e-10)
    s299_equal(c(r$B0, r$R0, r$alpha, r$beta), c(old$B0, old$R0, old$alpha, old$beta))
  }
})

# Curves ----------------------------------------------------------------------------------

# Model H with a grid of five bins of width 20 and growth A1 = 1, A2 = 3.
s299_with_grid <- function(x) {
  x$length_bins <- data.frame(bin = 1:5, lower = 20 * (0:4), upper = 20 * (1:5),
                              mid = 20 * (0:4) + 10)
  x
}

test_that("3.3: a model without a length grid equals the same model with one", {
  s299_register()
  x <- s299_two_steps()
  r <- s299_engine(x)
  g <- s299_engine(s299_with_grid(x))
  for (name in c("spawning_output", "numbers", "harvest_rate", "penalty")) {
    s299_equal(g[[name]], r[[name]], label = name)
  }
})

test_that("R15/3.3: weight at length is converted by the key, by its basis", {
  s299_register()
  # A constant weight of 3 in every bin is a weight of 3 at every age (the key's columns
  # sum to 1 over a grid that holds every fish), whatever the number of bins.
  x <- s299_with_grid(s299_model(w = rep(3, 3), catch = s299_catch(1, 0, "one", 84,
                                                                  in_weight = TRUE)))
  id <- x$biology$weight
  x$versions$basis[id] <- "length"
  x$constants$weight <- rep(3, 5)
  rows <- x$version_values[x$version_values$version == id, ]
  x$version_values <- rbind(x$version_values[x$version_values$version != id, ],
                            data.frame(version = id, index = 1:5, parameter = "weight",
                                       position = 1:5))
  s299_equal(s299_engine(x)$harvest_rate, 84 / (3 * 280 + 1e-6), tolerance = 1e-8)
})

# The registry (#384) ------------------------------------------------------------------------

test_that("#384: the engine calls the function that a form's registry entry names", {
  s299_register()
  calls <- new.env()
  forms <- .opal_forms
  forms$natural_mortality$forms$s299_twice <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, ...) {
      calls$mortality <- TRUE
      2 * unlist(par, use.names = FALSE)[seq_along(x)]
    })
  forms$stock_recruit$forms$s299_constant <- .opal_form_entry(
    c("B0", "steepness", "sigma_r"), engine = function(x = NULL, par, options) {
      calls$recruit <- TRUE
      R0 <- exp(par[["log_B0"]]) / options$spawning_per_recruit
      list(R0 = R0, alpha = R0, beta = 0 * R0, recruits = function(SB) R0,
           equilibrium = function(phi) R0)
    })
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal")
  x <- s299_model(S = sqrt(c(0.8, 0.5, 0.6)), n_step = 2,
                  catch = s299_catch(1, 0, "one", 28))
  # The table holds M = -log(sqrt(S)); the form doubles it, so survival is model H's.
  x$versions$form[x$biology$natural_mortality] <- "s299_twice"
  x$versions$form[x$versions$quantity == "stock_recruit"] <- "s299_constant"
  r <- s299_engine(x)
  expect_true(isTRUE(calls$mortality))
  expect_true(isTRUE(calls$recruit))
  s299_equal(r$numbers[, 1, 1], c(100, 80, 100))
  s299_equal(r$recruits, c(100, 100))          # constant recruitment, whatever SB is
  expect_lt(r$spawning_output[2], 660)
})

# Taping mode (R25) -------------------------------------------------------------------

# Four steps with everything that moves: deviations, initial F, initial ages, two
# fleets, an index, a catch-weighted accumulator; no catch near the cap.
s299_full <- function() {
  catch <- s299_catch(rep(1:4, 2), 0, rep(c("a", "b"), each = 4),
                      c(60, 70, 50, 80, 10, 12, 14, 16),
                      in_weight = rep(c(TRUE, FALSE), each = 4),
                      weighted = rep(c(TRUE, FALSE), each = 4))
  s299_model(n_step = 4, catch = catch, rdev = c(0.3, -0.2, 0.1, 0.4), bias = 1,
             initial_f = c(one = 0.15), z = c(0.1, -0.1, 0.2), z_bias = 1,
             index = data.frame(step = 1:4, fraction = 0.5, fleet = "a", in_weight = TRUE))
}

s299_total <- function(e) {
  total <- sum(log(e$spawning_output)) + 0.5 * sum(log(e$spawning_output_unfished)) +
    sum(c(1, -2, 3, 0.5) * log(e$vulnerable)) + e$penalty
  for (k in seq_along(e$compositions)) total <- total + 1e-3 * sum(e$compositions[[k]] * k)
  total
}

s299_objective <- function(p, x) {
  e <- s299_engine(x, keep_history = FALSE, parameters = p)
  RTMB::REPORT(e)
  s299_total(e)
}

test_that("R25: the numeric pass gives the values on the tape", {
  s299_register()
  x <- s299_full()
  numeric <- s299_engine(x, keep_history = TRUE)
  obj <- s299_tape(x, s299_objective)
  p <- obj$par
  for (point in list(p, p + 0.02 * sin(seq_along(p)))) {
    taped <- obj$report(point)$e
    at <- s299_engine(x, keep_history = TRUE, parameters = obj$env$parList(point))
    for (name in c("spawning_output", "spawning_output_unfished", "vulnerable", "numbers_end",
                   "numbers_unfished_end", "penalty", "initial_penalty", "B0", "R0",
                   "alpha", "beta", "sigma_r")) {
      s299_equal(taped[[name]], at[[name]], label = name)
    }
    for (k in seq_along(at$compositions)) {
      s299_equal(taped$compositions[[k]], at$compositions[[k]])
    }
    expect_null(taped$numbers)
    expect_null(taped$catch_at_age)
    s299_equal(obj$fn(point), s299_total(at))
  }
  s299_equal(numeric$numbers[, 1, 5], numeric$numbers_end)
})

test_that("gradient of records and penalty equals central differences", {
  s299_register()
  x <- s299_full()
  obj <- s299_tape(x, s299_objective)
  p <- obj$par + 0.02 * sin(seq_along(obj$par))
  g <- s299_num(obj$gr(p))
  eps <- 1e-6
  numeric <- vapply(seq_along(p), function(i) {
    d <- replace(numeric(length(p)), i, eps)
    (obj$fn(p + d) - obj$fn(p - d)) / (2 * eps)
  }, 1)
  expect_true(all(is.finite(g)))
  expect_lt(max(abs(g - numeric)), 1e-5 * max(1, abs(g)))
})

test_that("#232: a Laplace value does not depend on earlier evaluations", {
  s299_register()
  x <- s299_full()
  objective <- function(p, x) {
    # The density of the deviations comes before the walk (4.2).
    nll <- -sum(RTMB::dnorm(p$rdev_est, 0, exp(p$log_sigma_r), log = TRUE))
    e <- s299_engine(x, keep_history = FALSE, parameters = p)
    nll + sum((log(e$vulnerable) - 6)^2) / (2 * 0.2^2) + e$penalty
  }
  map <- lapply(x$parameters[setdiff(names(x$parameters), c("log_B0", "rdev_est"))],
                function(v) factor(rep(NA, length(v))))
  make <- function() s299_tape(x, objective, map = map, random = "rdev_est", silent = TRUE)
  obj <- make()
  value <- obj$fn(obj$par)
  expect_true(is.finite(value))
  for (step in c(0.3, -0.5, 0.1)) obj$fn(obj$par + step)
  expect_equal(obj$fn(obj$par), value, tolerance = 1e-9)
  expect_equal(make()$fn(obj$par), value, tolerance = 1e-9)
})

# Added after mutation testing: nothing above or in the worker's tests failed when these
# were broken (SD at age, sex ratio, the ages a selectivity curve is read at, and the age
# class of an initial deviation).
test_that("SD at age, spawning potential and selectivity at age by hand, first age 2", {
  forms <- .opal_forms
  forms$selectivity_age$forms$s299_reads_age <- .opal_form_entry(
    "selectivity", engine = function(x, par) x / 10)
  local_mocked_bindings(.opal_forms = forms)
  bio <- engine_biology(
    maturity = data.frame(age = 1:6, value = c(0.5, 0.6, 0.7, 0.8, 0.9, 1)),
    fecundity = data.frame(age = 1:6, value = c(2, 3, 4, 5, 6, 7)),
    sex_ratio = data.frame(age = 1:6, value = c(0.5, 0.5, 0.4, 0.3, 0.2, 0.1)))
  x <- engine_quiet(.opal_engine_inputs(engine_quiet(opal_setup(
    engine_quiet(form(engine_config(bio), "selectivity_age", form = "logistic"))))$config))
  w <- s299_engine(x)
  # L1 = 20 at age 1, L2 = 80 at age 5, k = 0.3; the CV is linear in length from 0.1 to 0.12
  # between them and, as in 0.2.0, goes on outside under the CV form (age 6 is longer than L2).
  r <- exp(-0.3)
  L <- 20 + 60 * (1 - r^(0:5)) / (1 - r^4)
  s299_equal(w$biology[[1]]$sd, L * (0.1 + 0.02 * (L - 20) / 60))
  # Sex ratio x maturity x fecundity, without the youngest class.
  s299_equal(w$biology[[1]]$spawning_potential,
             c(0, 0.5 * 0.6 * 3, 0.4 * 0.7 * 4, 0.3 * 0.8 * 5, 0.2 * 0.9 * 6, 0.1 * 1 * 7))

  # A form is given the ages, not the numbers of the classes.
  x$options$first_age <- 2
  s <- unique(x$removals$selectivity)[1]
  x$versions$form[engine_selectivity_version(x, s)] <- "s299_reads_age"
  s299_equal(s299_engine(x)$selectivity[[1]][[s]], (2:7) / 10)
})

test_that("an initial deviation belongs to its age class, not to its place in the vector", {
  x <- s299_model()
  x$initial_ages <- s299_df(age_class = 2L, deviation = 1L, bias_adjustment = 0.5)
  x$parameters$init_rdev_a <- 0.2
  w <- s299_engine(x)
  # Model H: N0 = (100, 80, 100), sigma 0.6.
  by_hand <- c(100, 80 * exp(0.2 - 0.25 * 0.36), 100)
  s299_equal(w$numbers[, 1, 1], by_hand)
  s299_equal(w$numbers_unfished[, 1, 1], by_hand)
})

test_that("weight and selectivity at length are read at the bin midpoints, then by the key", {
  forms <- .opal_forms
  forms$selectivity_length$forms$s299_reads_length <- .opal_form_entry(
    "selectivity", engine = function(x, par) x / 100)
  local_mocked_bindings(.opal_forms = forms)
  x <- engine_quiet(.opal_engine_inputs(engine_quiet(opal_setup(engine_config()))$config))
  s <- unique(x$removals$selectivity)[1]
  version <- engine_selectivity_version(x, s)
  expect_identical(x$versions$quantity[version], "selectivity_length")
  x$versions$form[version] <- "s299_reads_length"
  w <- s299_engine(x)
  key <- w$biology[[1]]$key[[1]]$value
  mid <- (x$length_bins$lower + x$length_bins$upper) / 2
  # engine_biology(): weight = 1e-5 length^3.
  s299_equal(w$biology[[1]]$weight, colSums(key * (1e-5 * mid^3)))
  s299_equal(w$selectivity[[1]][[s]], colSums(key * (mid / 100)))
})
