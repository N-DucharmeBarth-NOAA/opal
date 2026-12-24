# Spec tests of opal #299, addition: the penalty for catch that a fleet cannot find (#351,
# decision of 2026-12-24). Written from the rule, not from the engine. For each fleet with a
# catch above 0 in a removal event, V = sum(N sel w) before the removal (without w for a
# catch in numbers), over ages and partitions, without the 1e-6, and
#   L       = log((V + 1e-6) / (V + 1e-24))
#   excess  = max(0, L - 1e-6)
#   penalty = excess^2 / eps,   eps = catch_penalty_eps = 0.001
# is added to the event's penalty, under the default preset only. helper-spec-299.R has the
# hand-written input tables and the reference walk, which has the rule too.
#
# Numbers at age in the direct calls, (100, 80, 100) with weight (1, 3, 4): 740 in weight and
# 280 in numbers, so a selectivity s at every age gives V = 740 s or 280 s.

# The options that setup writes for a preset, so that whatever tells the engine the preset
# is there.
s299l_options <- function(preset = "default") {
  engine_quiet(.opal_engine_inputs(engine_quiet(opal_setup(
    engine_config(preset = preset)))$config))$options
}

s299l_remove <- function(N, catch, in_weight, selectivity, weight = c(1, 3, 4),
                         preset = "default", options = s299l_options(preset)) {
  .opal_harvest_rate_removal(as.matrix(N), catch, in_weight, selectivity, weight, NULL, options)
}

# The new term by hand.
s299l_term <- function(V) {
  max(0, log((V + 1e-6) / (V + 1e-24)) - 1e-6)^2 / 0.001
}
# Its derivative with respect to log(selectivity) at every age, where V moves as V does.
s299l_slope <- function(V) {
  2 * max(0, log((V + 1e-6) / (V + 1e-24)) - 1e-6) / 0.001 *
    (V / (V + 1e-6) - V / (V + 1e-24))
}
# The penalty of section 5 on a demand.
s299l_rate <- function(demand) {
  z <- (0.001 - (1 - demand)) / 0.001
  (0.001 * (max(z, 0) + log1p(exp(-abs(z)))))^2 / 0.001
}
# Relative: the values range from 1e-9 to 1e18.
s299l_ratio <- function(x, y, tolerance = 1e-8) {
  expect_lt(max(abs(as.numeric(unname(x)) / as.numeric(unname(y)) - 1)), tolerance)
}

N_H <- c(100, 80, 100)
flat <- function(s) rep(s, 3)

test_that("a fleet that finds almost nothing: catch taken, share lost and penalty", {
  skip_on_cran()
  x <- s299l_remove(N_H, 104, TRUE, list(flat(1e-9)))
  # V = 7.4e-7, so 0.74 / 1.74 of the catch is found: L = log(174 / 74) = 0.854990.
  V <- 7.4e-7
  L <- log(1.74 / 0.74)
  expect_identical(x$cap, 1)
  s299l_ratio(sum(x$catch_at_age[[1]] * c(1, 3, 4)), 104 * 0.74 / 1.74)
  s299l_ratio(1 - sum(x$catch_at_age[[1]] * c(1, 3, 4)) / 104, 1 / 1.74)
  s299l_ratio(x$penalty, (L - 1e-6)^2 / 0.001)
  s299l_ratio(x$penalty, s299l_term(V))
  expect_gt(x$penalty, 730)
  expect_lt(x$penalty, 732)
  # A catch above 0, however small, is charged the same.
  s299l_ratio(s299l_remove(N_H, 1e-7, TRUE, list(flat(1e-9)))$penalty, s299l_term(V))
})

test_that("the gradient pushes the selectivity back, at 1e-9 and at 1e-20", {
  skip_on_cran()
  options <- s299l_options()
  penalty <- function(p) {
    "c" <- RTMB::ADoverload("c")
    s <- exp(p[1])
    s299l_remove(N_H, 104, TRUE, list(c(s, s, s)), options = options)$penalty
  }
  tape <- RTMB::MakeTape(penalty, log(1e-9))
  # -2 excess / eps times the share lost, 1e-6 / (V + 1e-6): about -983.
  by_hand <- -2 * (log(1.74 / 0.74) - 1e-6) / 0.001 / 1.74
  g <- c(tape$jacobian(log(1e-9)))
  expect_lt(g, 0)
  s299l_ratio(g, by_hand)
  s299l_ratio(g, s299l_slope(7.4e-7))
  # The same tape at 1e-20: almost all is lost. V = 7.4e-18, and the guard 1e-24 is 1.4e-7 of
  # it: L = log((V + 1e-6) / (V + 1e-24)) = 25.63, and the slope, -2 (L - 1e-6) / eps times
  # V / (V + 1e-24) - V / (V + 1e-6), is about -51259. It does not vanish.
  g <- c(tape$jacobian(log(1e-20)))
  by_hand <- -2 * (log((7.4e-18 + 1e-6) / (7.4e-18 + 1e-24)) - 1e-6) / 0.001 *
    (7.4e-18 / (7.4e-18 + 1e-24) - 7.4e-18 / (7.4e-18 + 1e-6))
  s299l_ratio(g, by_hand, 1e-6)
  expect_lt(g, -51000)
  s299l_ratio(tape(log(1e-20)), s299l_term(7.4e-18))
  # A factor of 10 lower adds log(10) to L, less what the guard takes back, about 1.2e-7.
  s299l_ratio(sqrt(c(tape(log(1e-20))) * 0.001) - sqrt(c(tape(log(1e-19))) * 0.001),
              log((7.4e-18 + 1e-6) / (7.4e-18 + 1e-24)) -
                log((7.4e-17 + 1e-6) / (7.4e-17 + 1e-24)), 1e-8)
})

test_that("V about the limit: exactly 0 above it, the small value below", {
  skip_on_cran()
  # Four fish and selectivity V / 4 at every age: V is what the fleet can take.
  at <- function(V) s299l_remove(c(2, 1, 1), 0.4 * V, FALSE, list(flat(V / 4)))$penalty
  for (V in c(2, 1.001, 1)) expect_identical(as.numeric(at(V)), 0, label = paste("V =", V))
  # L = log(1 + 2e-6) = 2e-6 - 2e-12, so the excess is 9.99998e-7.
  s299l_ratio(at(0.5), (log1p(2e-6) - 1e-6)^2 / 0.001, 1e-6)
  s299l_ratio(at(0.5), 9.99996e-10, 1e-5)
  s299l_ratio(at(0.999), (log1p(1e-6 / 0.999) - 1e-6)^2 / 0.001, 1e-3)
  # Above the limit the gradient is exactly 0 as well.
  options <- s299l_options()
  tape <- RTMB::MakeTape(function(p) {
    "c" <- RTMB::ADoverload("c")
    s <- exp(p[1])
    s299l_remove(c(2, 1, 1), 0.4, FALSE, list(c(s, s, s)), options = options)$penalty
  }, log(0.5))
  expect_identical(c(tape$jacobian(log(0.5))), 0)
})

test_that("a fleet that takes its catch has a penalty of exactly 0", {
  skip_on_cran()
  # V = 80 x 0.5 x 3 + 100 x 4 = 520.
  x <- s299l_remove(N_H, 104, TRUE, list(c(0, 0.5, 1)))
  expect_identical(as.numeric(x$penalty), 0)
  s299l_ratio(x$harvest_rate, 104 / (520 + 1e-6))
  x <- s299l_remove(N_H, c(104, 14), c(TRUE, FALSE), list(c(0, 0.5, 1), c(1, 0.5, 0)))
  expect_identical(as.numeric(x$penalty), 0)
})

test_that("a high rate at an ordinary V: only the penalty on the rate", {
  skip_on_cran()
  # 800 fish of 400.
  x <- s299l_remove(rep(100, 4), 800, FALSE, list(rep(1, 4)), weight = rep(1, 4))
  s299l_ratio(x$penalty, 1002.001, 1e-7)
  s299l_ratio(x$penalty, s299l_rate(800 / (400 + 1e-6)))
  s299l_ratio(x$cap, (1 - 0.001 * log(2)) / 2, 1e-7)
})

test_that("both losses in one event add up", {
  skip_on_cran()
  # V = 7.4e-7 and a catch of 3480: the rate at every age is 3480 x 1e-9 / 1.74e-6 = 2.
  x <- s299l_remove(N_H, 3480, TRUE, list(flat(1e-9)))
  hmax <- 3480 * 1e-9 / (7.4e-7 + 1e-6)
  s299l_ratio(x$penalty, s299l_rate(hmax) + s299l_term(7.4e-7))
  s299l_ratio(x$penalty, 1002.001 + 731.0, 1e-4)
  s299l_ratio(x$cap, (1 - 0.001 * log(2)) / 2, 1e-7)
  # The two factors are two losses: found x cap of the catch is taken.
  s299l_ratio(sum(x$catch_at_age[[1]] * c(1, 3, 4)), 3480 * (0.74 / 1.74) * x$cap)
})

test_that("each fleet is charged from its own V", {
  skip_on_cran()
  good <- c(0, 0.5, 1)
  # Fleet b finds nothing: V = 280 x 1e-9 numbers. Fleet a has 520.
  x <- s299l_remove(N_H, c(104, 14), c(TRUE, FALSE), list(good, flat(1e-9)))
  s299l_ratio(x$penalty, s299l_term(2.8e-7))
  s299l_ratio(x$penalty, (log(1.28 / 0.28) - 1e-6)^2 / 0.001)
  y <- s299l_remove(N_H, c(14, 104), c(FALSE, TRUE), list(flat(1e-9), good))
  s299l_ratio(y$penalty, x$penalty)
  # Both find nothing: the two terms, not one term from the two V.
  x <- s299l_remove(N_H, c(104, 14), c(TRUE, FALSE), list(flat(2e-9), flat(1e-9)))
  s299l_ratio(x$penalty, s299l_term(1.48e-6) + s299l_term(2.8e-7))
})

test_that("no catch, no penalty, whatever the fleet can find", {
  skip_on_cran()
  good <- c(0, 0.5, 1)
  for (s in c(0, 1e-9)) {
    x <- s299l_remove(N_H, c(104, 0), c(TRUE, FALSE), list(good, flat(s)))
    expect_identical(as.numeric(x$penalty), 0, label = paste("selectivity", s))
    x <- s299l_remove(N_H, 0, TRUE, list(flat(s)))
    expect_identical(as.numeric(x$penalty), 0, label = paste("alone, selectivity", s))
    expect_identical(c(x$numbers), N_H)
  }
})

test_that("V is over partitions, and in numbers or in weight as the catch is", {
  skip_on_cran()
  # Half of the fish in each of two partitions: the same V, and one term.
  N <- cbind(N_H, N_H) / 2
  x <- s299l_remove(N, 104, TRUE, list(flat(1e-9)))
  s299l_ratio(x$penalty, s299l_term(7.4e-7))
  # A curve that finds nothing in the second partition: half of V.
  x <- s299l_remove(N, 104, TRUE, list(cbind(flat(1e-9), flat(0))))
  s299l_ratio(x$penalty, s299l_term(3.7e-7))
  # Selectivity 1 where one partition has all that the fleet sees: nothing is charged.
  x <- s299l_remove(N, 14, FALSE, list(cbind(flat(1), flat(0))))
  expect_identical(as.numeric(x$penalty), 0)
  # In numbers V = 280 s, in weight 740 s.
  s299l_ratio(s299l_remove(N_H, 104, FALSE, list(flat(1e-9)))$penalty, s299l_term(2.8e-7))
  s299l_ratio(s299l_remove(N_H, 104, TRUE, list(flat(1e-9)))$penalty, s299l_term(7.4e-7))
})

test_that("selectivity exactly 0: a finite penalty and gradient", {
  skip_on_cran()
  x <- s299l_remove(N_H, 104, TRUE, list(flat(0)))
  # L = log(1e-6 / 1e-24) = 18 log(10).
  s299l_ratio(x$penalty, (18 * log(10) - 1e-6)^2 / 0.001)
  expect_true(all(is.finite(x$numbers)))
  expect_equal(c(x$numbers), N_H, tolerance = 1e-14)
  options <- s299l_options()
  tape <- RTMB::MakeTape(function(p) {
    "c" <- RTMB::ADoverload("c")
    s299l_remove(N_H, 104, TRUE, list(c(p[1], p[1], p[1])), options = options)$penalty
  }, 1e-3)
  expect_true(is.finite(tape(0)) && is.finite(c(tape$jacobian(0))))
})

test_that("the legacy preset is unchanged", {
  skip_on_cran()
  # A catch so small that the sum of the rates is 0.06, of which 1 / 1.74 is lost.
  for (s in c(1e-9, 0)) {
    x <- s299l_remove(N_H, 1e-7, TRUE, list(flat(s)), preset = "legacy")
    expect_identical(as.numeric(x$penalty), 0, label = paste("selectivity", s))
  }
  # A catch of 104: the penalty on the sum of the rates, as before.
  x <- s299l_remove(N_H, 104, TRUE, list(flat(1e-9)), preset = "legacy")
  s299l_ratio(x$penalty, s299l_rate(104 / (7.4e-7 + 1e-6)), 1e-12)
  x <- s299l_remove(N_H, 800, FALSE, list(flat(1)), preset = "legacy")
  s299l_ratio(x$penalty, s299l_rate(800 / (280 + 1e-6)), 1e-12)
})

# The walk ---------------------------------------------------------------------------------

# A model of the helper with the options of a preset.
s299l_model <- function(..., preset = "default") {
  legacy <- preset == "legacy"
  x <- s299_model(..., penalty_reads = if (legacy) "sum_of_rates" else "largest_rate",
                  youngest = if (legacy) "in" else "out")
  real <- s299l_options(preset)
  x$options <- c(x$options, real[setdiff(names(real), names(x$options))])
  x
}
s299l_catch <- function(step, fleet, catch, in_weight = TRUE) {
  data.frame(step = step, fraction = 0, fleet = fleet, catch = catch, in_weight = in_weight)
}
s299l_sel <- function(s) list(a = c(0, 0.5, 1), b = c(1, 0.5, 0), one = c(s, s, s))

test_that("walk: the term is in the engine's penalty, and the catch is reported", {
  skip_on_cran()
  s299_register()
  x <- s299l_model(catch = s299l_catch(1, c("a", "one"), c(104, 14)), sel = s299l_sel(1e-9))
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)
  V <- 1e-9 * sum(r$numbers[, 1, 1] * c(1, 3, 4))
  s299l_ratio(r$penalty, s299l_term(V))
  s299l_ratio(.opal_engine(x$parameters, x)$penalty, s299l_term(V))
  s299l_ratio(r$penalty, s299_loop(x)$penalty)
  s299l_ratio(r$catch_not_taken[x$removals$fleet == "one"], 14 * 1e-6 / (V + 1e-6))
  lost <- .opal_catch_not_taken(r, x)
  expect_identical(lost$fleet, "one")
  # A model that takes its catch.
  x <- s299l_model(n_step = 2L, catch = s299l_catch(c(1, 2), "a", 104))
  expect_identical(as.numeric(.opal_engine(x$parameters, x)$penalty), 0)
})

test_that("walk: two events are charged one by one", {
  skip_on_cran()
  s299_register()
  x <- s299l_model(n_step = 2L, catch = s299l_catch(c(1, 2), "one", c(14, 14)),
                   sel = s299l_sel(1e-9))
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)
  by_hand <- vapply(1:2, function(s) {
    s299l_term(1e-9 * sum(r$numbers[, 1, s] * c(1, 3, 4)))
  }, 1)
  s299l_ratio(r$penalty, sum(by_hand))
  s299l_ratio(r$penalty, s299_loop(x)$penalty)
})

test_that("walk: the tape's gradient pushes the selectivity back", {
  skip_on_cran()
  s299_register()
  # One step: the numbers before the removal do not depend on the selectivity.
  for (s in c(1e-9, 1e-20)) {
    x <- s299l_model(catch = s299l_catch(1, "one", 104), sel = s299l_sel(s))
    obj <- .opal_engine_object(x, function(p, x) .opal_engine(p, x)$penalty, silent = TRUE)
    of_one <- 7:9
    expect_equal(unname(obj$par[names(obj$par) == "par_sel"])[of_one], rep(s, 3))
    d <- obj$gr(obj$par)[names(obj$par) == "par_sel"]
    V <- s * sum(.opal_engine(x$parameters, x, keep_history = TRUE)$numbers[, 1, 1] *
                   c(1, 3, 4))
    expect_true(all(is.finite(d)) && all(d[of_one] < 0))
    s299l_ratio(sum(d[of_one]) * s, s299l_slope(V), 1e-6)
    s299l_ratio(obj$fn(obj$par), s299l_term(V))
  }
})

test_that("walk: the legacy preset has no such term", {
  skip_on_cran()
  s299_register()
  x <- s299l_model(catch = s299l_catch(1, "one", 1e-7), sel = s299l_sel(1e-9),
                   preset = "legacy")
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)
  expect_identical(as.numeric(r$penalty), 0)
  # The catch is still reported.
  expect_identical(.opal_catch_not_taken(r, x)$fleet, "one")
})
