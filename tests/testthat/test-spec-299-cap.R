# Spec tests of opal #299, part 2: the cap of #351, the penalty and catch not taken.
# Written from dev/ENGINE-SPEC.md section 5 (R26 to R29, R53) and the #351 row of
# section 12, not from the engine; the MCMC test is not here. helper-spec-299.R has the
# hand-written input tables. In section 5, with eps = 0.001:
#   hlim = 1 - eps log 2 = 0.99930685...
#   cap  = 1 / (1 + eps log(1 + exp((hmax / hlim - 1) / eps)))
#   penalty = v^2 / eps,  v = eps log(1 + exp((eps - (1 - demand)) / eps))
# s299_cap_by_hand() is the cap in plain numbers.
#
# Model H (helper): survival (0.8, 0.5, 0.6), numbers (100, 80, 100) at the start.

# Every call to an engine function ------------------------------------------------------

s299c_engine <- function(x, keep_history = TRUE, parameters = x$parameters, ...) {
  .opal_engine(parameters, x, keep_history = keep_history, ...)
}
s299c_tape <- function(x, objective, ...) .opal_engine_object(x, objective, ...)
s299c_cap <- function(hmax, eps = 0.001) .opal_harvest_cap(hmax, eps)
s299c_penalty <- function(harvest_rate, hmax, reads) {
  .opal_catch_penalty(harvest_rate, hmax, s299c_options(reads))
}
s299c_not_taken <- function(walk, x) .opal_catch_not_taken(walk, x)
s299c_options <- function(penalty_reads = "largest_rate") {
  list(penalty_reads = penalty_reads, cap_eps = 0.001, catch_penalty_eps = 0.001)
}
# `selectivity`: one curve per fleet, each a vector or [age, partition]; a matrix here
# is [age, fleet] and is split.
s299c_remove <- function(N, catch, in_weight, selectivity, weight) {
  if (is.matrix(selectivity)) {
    selectivity <- lapply(seq_len(ncol(selectivity)), function(r) selectivity[, r])
  }
  .opal_harvest_rate_removal(N, catch, in_weight, selectivity,
                             lapply(selectivity, `*`, weight), NULL, s299c_options())
}

s299c_num <- function(x) as.numeric(unname(x))
s299c_equal <- function(x, y, tolerance = 1e-10, label = NULL) {
  expect_equal(s299c_num(x), s299c_num(y), tolerance = tolerance, label = label)
}
# Relative, also for values that are tiny or huge.
s299c_ratio <- function(x, y, tolerance = 1e-10) {
  expect_lt(max(abs(s299c_num(x) / s299c_num(y) - 1)), tolerance)
}

s299c_penalty_by_hand <- function(demand, eps = 0.001) {
  z <- (eps - (1 - demand)) / eps
  v <- eps * (pmax(z, 0) + log1p(exp(-abs(z))))
  v^2 / eps
}

s299c_catch <- function(step, fleet, catch, ...) {
  data.frame(step = step, fraction = 0, fleet = fleet, catch = catch, ...)
}

# The factor ---------------------------------------------------------------------------

test_that("R26/R29: setup writes both eps, 0.001, in the options", {
  skip_on_cran()
  o <- engine_quiet(.opal_engine_inputs(engine_config_at_age(n_age = 3)))$options
  expect_equal(o$cap_eps, 0.001)
  expect_equal(o$catch_penalty_eps, 0.001)
  expect_equal(o$penalty_reads, "largest_rate")
})

test_that("R29: the engine takes each eps from the options", {
  s299_register()
  u <- 252 / (280 + 1e-6)                             # about 0.9
  x <- s299_model(catch = s299c_catch(1, "one", 252), cap_eps = 0.05,
                  catch_penalty_eps = 0.2)
  r <- s299c_engine(x)
  s299c_equal(r$cap, s299_cap_by_hand(u, 0.05))       # about 0.985: the softer cap acts
  # The penalty reads the rate that takes the whole catch: 1e-24 where the cap has 1e-6.
  s299c_equal(r$penalty, s299c_penalty_by_hand(252 / (280 + 1e-24), 0.2))
})

test_that("#351: the factor is exactly 1 at 0 and 1e-13, and up to 0.96", {
  for (h in c(0, 1e-13, 0.5, 0.9, 0.95, 0.96)) {
    expect_identical(s299c_num(s299c_cap(h)), 1, label = paste("hmax", h))
  }
})

test_that("R26: the factor where it binds; the capped rate rises towards hlim", {
  h <- c(0.97, 0.99, 0.999306852819440, 1, 1.5, 3, 100)
  cap <- vapply(h, function(y) s299c_num(s299c_cap(y)), 1)
  s299c_equal(cap, s299_cap_by_hand(h), tolerance = 1e-12)
  # At hmax = hlim the logarithm is log 2.
  s299c_equal(cap[3], 1 / (1 + 0.001 * log(2)), tolerance = 1e-9)
  expect_true(all(diff(h * cap) >= -1e-15))
  expect_true(all(h * cap < 1))
  # Far above the limit the capped rate is hlim.
  s299c_equal(h[5:7] * cap[5:7], rep(1 - 0.001 * log(2), 3), tolerance = 1e-12)
})

test_that("#351: finite and positive at 1e13, 1e200 and at sharpness 20", {
  hlim <- function(eps) 1 - eps * log(2)
  for (h in c(1e13, 1e200)) {
    s299c_ratio(s299c_cap(h), hlim(0.001) / h)
    s299c_ratio(s299c_cap(h, eps = 0.05), hlim(0.05) / h)     # sharpness 1 / eps = 20
  }
  for (h in c(0, 1e-13, 0.9, 1)) {
    s299c_equal(s299c_cap(h, eps = 0.05), s299_cap_by_hand(h, 0.05), tolerance = 1e-12)
  }
})

test_that("#351: the gradient of the factor is finite, and right where it moves", {
  for (eps in c(0.001, 0.05)) {
    tape <- RTMB::MakeTape(function(h) s299c_cap(h, eps = eps), 0.5)
    for (h in c(0, 1e-13, 0.9, 0.99, 1, 1.5)) {
      numeric <- (s299_cap_by_hand(h + 1e-7, eps) - s299_cap_by_hand(h - 1e-7, eps)) / 2e-7
      expect_lt(abs(s299c_num(tape$jacobian(h)) - numeric), 1e-4)
    }
    for (h in c(1e13, 1e200)) expect_true(is.finite(tape$jacobian(h)[1]))
  }
})

# The removal ------------------------------------------------------------------------------

test_that("R26: a catch below 0.96 is taken in full", {
  s299_register()
  r <- s299c_engine(s299_model(catch = s299c_catch(1, "one", 0.95 * 280)))
  u <- 266 / (280 + 1e-6)
  expect_identical(s299c_num(r$cap), 1)
  s299c_equal(r$harvest_rate, u)
  # The 1e-6 of u; the difference of two catches has fewer digits.
  s299c_equal(r$catch_not_taken, 266 * 1e-6 / (280 + 1e-6), tolerance = 1e-6)
  s299c_equal(r$numbers_end[2:3], (1 - u) * c(80, 100))
  s299c_equal(r$penalty, 0, tolerance = 1e-12)
})

# Fleet c takes 55% of ages 1 and 2 (99 of 180), fleet d 55% of age 3 (55 of 100).
s299c_disjoint <- function(reads) {
  s299_model(sel = list(c = c(1, 1, 0), d = c(0, 0, 1)), penalty_reads = reads,
             catch = s299c_catch(c(1, 1), c("c", "d"), c(99, 55)))
}

test_that("R27/R29: fleets that share no ages at 55% each are not capped", {
  s299_register()
  u <- c(99 / (180 + 1e-6), 55 / (100 + 1e-6))
  r <- s299c_engine(s299c_disjoint("largest_rate"))
  expect_identical(s299c_num(r$cap), 1)
  s299c_equal(r$harvest_rate, u)
  s299c_equal(r$catch, c(99, 55), tolerance = 1e-7)
  s299c_equal(r$penalty, 0, tolerance = 1e-12)
  # Legacy: the penalty reads sum(u), about 1.1: v = 0.101, penalty 10.2. The factor
  # and the numbers are the same.
  q <- s299c_engine(s299c_disjoint("sum_of_rates"))
  expect_identical(s299c_num(q$cap), 1)
  s299c_equal(q$numbers_end, r$numbers_end)
  s299c_equal(q$penalty, s299c_penalty_by_hand(sum(u)))
  s299c_equal(q$penalty, 10.201, tolerance = 1e-5)
})

# Like NPO blue shark O2: five fleets, each mostly on its own age. Survival 0.8 at all
# five ages: L = (1, .8, .64, .512, 2.048), f = (0, 0, 1, 1, 1), phi0 = 3.2, B0 = 320,
# R0 = 100, numbers (100, 80, 64, 51.2, 204.8). Each fleet takes 0.21 of what it selects:
# sum(u) = 1.05, while the largest rate at age is 0.21 (1 + 4 * 0.05) = 0.252.
s299c_shark <- function(reads) {
  N <- c(100, 80, 64, 51.2, 204.8)
  sel <- stats::setNames(lapply(1:5, function(a) replace(rep(0.05, 5), a, 1)),
                         paste0("g", 1:5))
  catch <- vapply(sel, function(s) 0.21 * sum(N * s), 1)
  s299_model(S = rep(0.8, 5), w = rep(1, 5), f = c(0, 0, 1, 1, 1), B0 = 320, sel = sel,
             penalty_reads = reads, catch = s299c_catch(rep(1, 5), names(sel), unname(catch)))
}

test_that("#351: many small rates with sum(u) near 1 are not capped", {
  s299_register()
  r <- s299c_engine(s299c_shark("largest_rate"))
  s299c_equal(r$numbers[, 1, 1], c(100, 80, 64, 51.2, 204.8))
  expect_identical(s299c_num(r$cap), 1)
  s299c_equal(r$harvest_rate, rep(0.21, 5), tolerance = 1e-7)
  # Of each catch, 0.21 V, the 1e-6 of u leaves 0.21 V 1e-6 / (V + 1e-6).
  s299c_equal(r$catch_not_taken, rep(0.21 * 1e-6, 5), tolerance = 1e-6)
  s299c_equal(r$penalty, 0, tolerance = 1e-12)
  q <- s299c_engine(s299c_shark("sum_of_rates"))
  expect_identical(s299c_num(q$cap), 1)
  s299c_equal(q$penalty, s299c_penalty_by_hand(sum(r$harvest_rate)))
  expect_gt(s299c_num(q$penalty), 2.5)                  # about 0.051^2 / 0.001 = 2.6
})

# Fleet g: selectivity (0, 0.5, 1), 126 of 140 (u = 0.9). Fleet k: (0.4, 1, 0.5), 119 of
# 170 (u = 0.7). Rates at age (0.28, 1.15, 1.25): they overlap at every age.
test_that("R26/R53: a cap on two overlapping fleets: accumulators, balance, penalties", {
  s299_register()
  sel <- list(g = c(0, 0.5, 1), k = c(0.4, 1, 0.5))
  N <- c(100, 80, 100)
  u <- c(126 / (140 + 1e-6), 119 / (170 + 1e-6))
  H <- u[1] * sel$g + u[2] * sel$k
  cap <- s299_cap_by_hand(max(H))                        # about 0.8
  for (reads in c("largest_rate", "sum_of_rates")) {
    x <- s299_model(sel = sel, penalty_reads = reads,
                    catch = s299c_catch(c(1, 1), c("g", "k"), c(126, 119), weighted = TRUE))
    r <- s299c_engine(x)
    expect_length(r$cap, 1)                              # one factor for both fleets
    s299c_equal(r$cap, cap)
    s299c_equal(r$harvest_rate, u * cap)
    taken <- list(N * u[1] * cap * sel$g, N * u[2] * cap * sel$k)
    for (f in 1:2) {
      s299c_equal(r$catch_at_age[[f]], taken[[f]])
      s299c_equal(r$compositions[[f]], taken[[f]])       # after the cap
    }
    # Taken: u cap V = catch cap V / (V + 1e-6), with V 140 and 170.
    left_over <- c(126, 119) * (1 - cap * c(140, 170) / (c(140, 170) + 1e-6))
    s299c_equal(r$catch_not_taken, left_over)
    s299c_equal(r$catch + r$catch_not_taken, c(126, 119), tolerance = 1e-7)
    # Every age is scaled, age 1 too: left = N (1 - H cap).
    left <- N * (1 - H * cap)
    s299c_equal(r$numbers_end[2:3], c(0.8 * left[1], 0.5 * left[2] + 0.6 * left[3]))
    # Balance: start - catch - natural deaths + recruits = end.
    caa <- taken[[1]] + taken[[2]]
    deaths <- (N - caa) * (1 - c(0.8, 0.5, 0.6))
    s299c_equal(sum(r$numbers_end), sum(N) - sum(caa) - sum(deaths) + r$recruits)
    expect_true(all(r$numbers_end > 0))
    # Default preset: the largest rate, and for each fleet what the 1e-6 keeps from the
    # rate that takes its whole catch, at its largest selectivity (1 for both), with 1e-24
    # in place of 1e-6. Legacy: the sum of the rates with the 1e-6.
    missing <- c(126, 119) * 1e-6 / ((c(140, 170) + 1e-24) * (c(140, 170) + 1e-6))
    demand <- if (reads == "largest_rate") max(H) + sum(missing) else sum(u)
    s299c_equal(r$penalty, s299c_penalty_by_hand(demand))
    out <- s299c_not_taken(r, x)
    expect_equal(out$fleet, c("g", "k"))
    s299c_equal(out$not_taken, left_over)
  }
})

test_that("R26: the largest rate is over ages, with the numbers over partitions", {
  N <- cbind(c(60, 30, 20), c(40, 50, 80))
  sel <- matrix(c(0.4, 0, 1), 3, 1)
  out <- s299c_remove(N, 280, FALSE, sel, c(1, 1, 1))
  u <- 280 / (140 + 1e-6)
  cap <- s299_cap_by_hand(u)
  s299c_equal(out$cap, cap)
  s299c_equal(out$harvest_rate, u * cap)
  s299c_equal(out$numbers, N * (1 - u * cap * c(0.4, 0, 1)))
  expect_true(all(out$numbers > 0))
  # The penalty reads the rate that takes the whole catch, with 1e-24 in place of 1e-6.
  s299c_equal(out$penalty, s299c_penalty_by_hand(280 / (140 + 1e-24)))
})

# Catch that cannot be taken ------------------------------------------------------------

# 840 fish of all ages from 280: hmax about 3.
s299c_infeasible <- function(catch = 840, reads = "largest_rate", ...) {
  s299_model(catch = s299c_catch(1, "one", catch), penalty_reads = reads, ...)
}

test_that("#351: an infeasible catch leaves positive numbers, under both demands", {
  s299_register()
  u <- 840 / (280 + 1e-6)
  cap <- s299_cap_by_hand(u)
  left <- c(100, 80, 100) * (1 - u * cap)          # about 0.000693 of each age
  for (reads in c("largest_rate", "sum_of_rates")) {
    r <- s299c_engine(s299c_infeasible(reads = reads))
    s299c_equal(r$cap, cap)
    s299c_equal(r$catch_not_taken, 840 * (1 - cap * 280 / (280 + 1e-6)))
    s299c_ratio(r$numbers_end[2:3], c(0.8 * left[1], 0.5 * left[2] + 0.6 * left[3]), 1e-8)
    expect_true(all(r$numbers_end > 0 & is.finite(r$numbers_end)))
    # One fleet on all ages: v = demand - 0.999, penalty about 4004. The default preset's
    # demand has 1e-24 in the denominator, the legacy preset's is u.
    demand <- if (reads == "largest_rate") 840 / (280 + 1e-24) else u
    s299c_equal(r$penalty, s299c_penalty_by_hand(demand))
    s299c_equal(r$penalty, 4004.001, tolerance = 1e-6)
    s299c_equal(r$removal_penalty, r$penalty)
  }
})

test_that("#351: finite and positive at an hmax of 1e13 and of 1e200", {
  s299_register()
  for (h in c(1e13, 1e200)) {
    r <- s299c_engine(s299c_infeasible(catch = 280 * h))
    s299c_ratio(r$cap, (1 - 0.001 * log(2)) / h, 1e-7)
    expect_true(all(is.finite(r$numbers)) && all(is.finite(r$numbers_end)))
    expect_true(all(r$numbers_end > 0))
    expect_true(all(is.finite(r$spawning_output) & r$spawning_output > 0))
    # The penalty is about hmax^2 / eps, which no double holds at 1e200.
    if (h == 1e13) s299c_ratio(r$penalty, h^2 / 0.001, 1e-7)
  }
})

s299c_objective <- function(p, x) {
  e <- s299c_engine(x, keep_history = FALSE, parameters = p)
  sum(log(e$spawning_output)) + sum(log(e$numbers_end)) + e$penalty * x$penalty_weight
}

test_that("#351: the gradient where the cap acts equals central differences", {
  s299_register()
  # At hmax about 0.999 the factor itself changes with B0, and at about 3 the penalty.
  # One age has the largest rate: where two tie, the maximum has a kink (R27). Selected
  # numbers 0.3 * 100 + 0.6 * 80 + 100 = 178.
  for (catch in c(0.999 * 178, 3 * 178)) {
    x <- s299_model(sel = list(s = c(0.3, 0.6, 1)), n_step = 2,
                    catch = s299c_catch(1, "s", catch))
    x$penalty_weight <- 1e-3
    obj <- s299c_tape(x, s299c_objective)
    p <- obj$par
    g <- s299c_num(obj$gr(p))
    numeric <- vapply(seq_along(p), function(i) {
      d <- replace(numeric(length(p)), i, 1e-7)
      (obj$fn(p + d) - obj$fn(p - d)) / 2e-7
    }, 1)
    expect_true(all(is.finite(g)))
    expect_lt(max(abs(g - numeric)), 1e-4 * max(1, abs(g)))
  }
})

test_that("#351: the gradient is finite at an hmax of 1e13", {
  s299_register()
  x <- s299c_infeasible(catch = 280e13, n_step = 2)
  x$penalty_weight <- 1e-25
  obj <- s299c_tape(x, s299c_objective)
  expect_true(is.finite(obj$fn(obj$par)))
  expect_true(all(is.finite(obj$gr(obj$par))))
})

# The penalty (R29) -----------------------------------------------------------------------

test_that("R29: the penalty reads the uncapped hmax, or sum(u)", {
  u <- c(0.55, 0.55)
  s299c_equal(s299c_penalty(u, 0.55, "largest_rate"), 0, tolerance = 1e-12)
  s299c_equal(s299c_penalty(u, 0.55, "sum_of_rates"), 10.201, tolerance = 1e-8)
  # At a demand of 1: v = eps log(1 + e).
  s299c_equal(s299c_penalty(1, 1, "largest_rate"), 0.001 * log(1 + exp(1))^2)
  s299c_equal(s299c_penalty(c(0.2, 0.3), 1.2, "largest_rate"), s299c_penalty_by_hand(1.2))
  s299c_ratio(s299c_penalty(1e13, 1e13, "largest_rate"), 1e29, 1e-7)
})

test_that("R29: one term per removal event, added to the reported penalty", {
  s299_register()
  # Two pulses of fleets c and d in one step, and a floored initial state.
  catch <- data.frame(step = 1, fraction = c(0, 0, 0.5, 0.5), fleet = c("c", "d", "c", "d"),
                      catch = c(60, 30, 30, 4))
  sel <- list(c = c(1, 1, 0), d = c(0, 0, 1), i = c(0, 0, 1), j = c(0, 0, 1))
  x <- s299_model(sel = sel, initial_f = c(i = -log(0.4), j = -log(0.4)), catch = catch,
                  penalty_reads = "sum_of_rates")
  r <- s299c_engine(x)
  # Initial state: fleets i and j take 0.6 of age 3 each, so x = -0.2 there and the floor
  # is 0.001 / (2 + 200), with a penalty of 0.201^2 / 0.001.
  s299c_equal(r$initial_penalty, 40.401)
  S <- c(0.8, 0.5, 0.6)
  L <- c(1, 0.8, 0.8 * 0.5 / (1 - 0.6 * 0.001 / 202))
  R <- 1200 / 11 - 60 / sum(L * c(0, 2, 5))
  N <- R * L
  # First pulse: c sees ages 1 and 2, d age 3. About 0.361 and 0.811: below the cap each,
  # 1.17 together, which is what this preset's penalty reads.
  V <- c(N[1] + N[2], N[3])
  u <- c(60, 30) / (V + 1e-6)
  # Half a step of survival, then the second pulse: about 0.348 and 0.741, 1.09 together.
  N <- N * (1 - c(u[1], u[1], u[2])) * sqrt(S)
  V2 <- c(N[1] + N[2], N[3])
  u2 <- c(30, 4) / (V2 + 1e-6)
  s299c_equal(r$cap, c(1, 1))
  s299c_equal(r$harvest_rate, c(u, u2))
  s299c_equal(r$removal_penalty, s299c_penalty_by_hand(c(sum(u), sum(u2))))
  expect_gt(min(s299c_num(r$removal_penalty)), 5)
  s299c_equal(r$penalty, 40.401 + sum(s299c_penalty_by_hand(c(sum(u), sum(u2)))))
})

# Catch not taken (R53) ---------------------------------------------------------------

test_that("R53: the factor and the catch not taken are reported per event and fleet", {
  s299_register()
  x <- s299_model(n_step = 2, catch = s299c_catch(c(1, 2), c("one", "one"), c(28, 2800)))
  r <- s299c_engine(x)
  # Step 1: 280 fish, a rate of 0.1. (100, 80, 100) are left as (90, 72, 90), survive as
  # (72, 36, 54) and age to (0, 72, 90). Spawning output 72 x 2 + 90 x 5 = 594, recruits
  # 1200/11 x 594 / (60 + 594).
  u1 <- 28 / (280 + 1e-6)
  left <- c(100, 80, 100) * (1 - u1) * c(0.8, 0.5, 0.6)
  SB <- 2 * left[1] + 5 * (left[2] + left[3])
  V <- c(280, 1200 / 11 * SB / (60 + SB) + left[1] + left[2] + left[3])
  # Step 2: 2800 of about 261 fish, a rate of about 10.7, cut to hlim.
  u <- c(28, 2800) / (V + 1e-6)
  cap <- c(1, s299_cap_by_hand(u[2]))
  s299c_equal(colSums(r$numbers[, 1, 1:2]), V)
  s299c_equal(r$cap, cap)
  s299c_equal(r$harvest_rate, u * cap)
  left_over <- c(28, 2800) * (1 - cap * V / (V + 1e-6))
  s299c_equal(r$catch_not_taken, left_over, tolerance = 1e-6)
  out <- s299c_not_taken(r, x)
  expect_equal(nrow(out), 1L)
  expect_equal(out$step, 2L)
  expect_equal(out$fleet, "one")
  s299c_equal(out$catch, 2800)
  s299c_equal(out$not_taken, left_over[2])
})

test_that("R53: named only when more than 1e-6 of a fleet's catch is not taken", {
  s299_register()
  # At hmax 0.99 the factor is 1 - 9e-8, at 0.995 it is 1 - 1.3e-5.
  rows <- function(h) {
    x <- s299_model(catch = s299c_catch(1, "one", h * 280))
    r <- s299c_engine(x)
    expect_lt(s299c_num(r$cap), 1)
    nrow(s299c_not_taken(r, x))
  }
  expect_equal(rows(0.99), 0L)
  expect_equal(rows(0.995), 1L)
})
