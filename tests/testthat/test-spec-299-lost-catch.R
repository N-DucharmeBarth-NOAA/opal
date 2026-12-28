# Spec tests of opal #299, addition: the penalty for catch that a fleet cannot find (#351,
# decision of 2026-12-24). Written from the rule, not from the engine. For each fleet with a
# catch above 0 in a removal event, V = sum(N sel w) before the removal (without w for a
# catch in numbers), over ages and partitions, without the 1e-6, and
#   L       = log((V + 1e-6) / (V + 1e-24))
#   excess  = max(0, L - 1e-6)
#   penalty = excess^2 / eps,   eps = catch_penalty_eps = 0.001
# is added to the event's penalty, under the default preset only. After the review, the rate
# that the penalty on high rates reads under that preset is a bound on the one that would take
# the whole catch:
#   hmax + sum over fleets of catch max(sel) 1e-6 / ((V + 1e-24) (V + 1e-6))
# with hmax the largest rate with 1e-6 and max(sel) the fleet's own largest selectivity. It is
# the exact rate for one fleet. The cap, the harvest rates and the catch keep the 1e-6.
# helper-spec-299.R has the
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
  .opal_harvest_rate_removal(as.matrix(N), catch, in_weight, selectivity,
                             lapply(selectivity, `*`, weight), NULL, options)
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
  s299l_ratio(x$penalty, s299l_rate(800 / (400 + 1e-24)))
  s299l_ratio(x$cap, (1 - 0.001 * log(2)) / 2, 1e-7)
})

test_that("both losses in one event add up", {
  skip_on_cran()
  # V = 7.4e-7 and a catch of 3480: the rate at every age is 3480 x 1e-9 / 1.74e-6 = 2, which
  # the cap reads. The penalty reads 3480 x 1e-9 / 7.4e-7 = 3480 / 740.
  x <- s299l_remove(N_H, 3480, TRUE, list(flat(1e-9)))
  hmax <- 3480 * 1e-9 / (7.4e-7 + 1e-6)
  s299l_ratio(x$penalty, s299l_rate(3480 / 740) + s299l_term(7.4e-7))
  s299l_ratio(x$penalty, 13717.41 + 731.01, 1e-5)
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

# The rate that the penalty reads (after the review) --------------------------------------

# 100 fish. The harvest rates, the cap and the catch keep the 1e-6: `u` and `hmax` here.
N_100 <- c(40, 30, 30)

# Cap, rates and catch at age of an event, from the rates with 1e-6.
s299l_expect_taken <- function(x, N, catch, selectivity, weight = c(1, 1, 1)) {
  u <- vapply(seq_along(catch), function(r) {
    catch[r] / (sum(N * selectivity[[r]] * weight) + 1e-6)
  }, 1)
  H <- Reduce(`+`, Map(`*`, u, selectivity))
  cap <- s299_cap_by_hand(max(H))
  s299l_ratio(x$cap, cap, 1e-10)
  s299l_ratio(x$harvest_rate, u * cap, 1e-10)
  expect_equal(c(x$numbers), N * (1 - H * cap), tolerance = 1e-10)
  for (r in seq_along(catch)) {
    expect_equal(c(x$catch_at_age[[r]]), u[r] * cap * selectivity[[r]] * N,
                 tolerance = 1e-10)
  }
}

# The whole penalty at log selectivity, and its derivative, on the tape.
s299l_of_log <- function(N, catch, shape, weight = c(1, 1, 1), options = s299l_options()) {
  RTMB::MakeTape(function(p) {
    "c" <- RTMB::ADoverload("c")
    s <- exp(p[1])
    s299l_remove(N, catch, FALSE, list(c(s * shape[1], s * shape[2], s * shape[3])),
                 weight = weight, options = options)$penalty
  }, 0)
}

test_that("a catch of three times the fish: moving off them never lowers the penalty", {
  skip_on_cran()
  one <- s299l_remove(N_100, 300, FALSE, list(flat(1)), weight = c(1, 1, 1))
  off <- s299l_remove(N_100, 300, FALSE, list(flat(1e-8)), weight = c(1, 1, 1))
  # The rate that takes it all is 3 at both: (0.001 + 2)^2 / 0.001.
  s299l_ratio(one$penalty, 4004.001)
  # V = 1e-6 at 1e-8, half of the catch is lost as well: log(2).
  s299l_ratio(off$penalty, 4004.001 + (log(2) - 1e-6)^2 / 0.001)
  expect_gt(off$penalty, one$penalty)
  expect_identical(as.numeric(one$lost_penalty), 0)
  s299l_ratio(off$lost_penalty, (log(2) - 1e-6)^2 / 0.001)
  # As before: cap hlim / 3 on the fish, hlim / 1.5 off them.
  s299l_expect_taken(one, N_100, 300, list(flat(1)))
  s299l_expect_taken(off, N_100, 300, list(flat(1e-8)))
  s299l_ratio(c(one$cap, off$cap), (1 - 0.001 * log(2)) / c(3, 1.5), 1e-7)
  # The derivative with respect to log selectivity: the first part has none, the second
  # -(log(2) - 1e-6) / 0.001, about -693.
  tape <- s299l_of_log(N_100, 300, c(1, 1, 1))
  s299l_ratio(tape$jacobian(log(1e-8)), -(log(2) - 1e-6) / 0.001, 1e-6)
  expect_lt(abs(c(tape$jacobian(0))), 1e-9)
  expect_true(all(diff(vapply(10^-(0:14), function(s) tape(log(s)), 1)) > -1e-8))
})

test_that("the same with a curve that is not flat", {
  skip_on_cran()
  shape <- c(0.2, 1, 0.5)
  w <- c(1, 3, 4)
  # In weight: 100 x 0.2 + 80 x 3 + 100 x 0.5 x 4 = 460, and a catch of 1380.
  one <- s299l_remove(N_H, 1380, TRUE, list(shape))
  s <- 1e-6 / 460
  off <- s299l_remove(N_H, 1380, TRUE, list(s * shape))
  # The largest rate, at age 2 where the curve is 1, is 3 at both.
  s299l_ratio(one$penalty, 4004.001)
  s299l_ratio(off$penalty, 4004.001 + (log(2) - 1e-6)^2 / 0.001)
  s299l_expect_taken(one, N_H, 1380, list(shape), w)
  s299l_expect_taken(off, N_H, 1380, list(s * shape), w)
  s299l_ratio(off$cap, (1 - 0.001 * log(2)) / 1.5, 1e-7)
  tape <- RTMB::MakeTape(function(p) {
    "c" <- RTMB::ADoverload("c")
    v <- exp(p[1])
    s299l_remove(N_H, 1380, TRUE, list(c(0.2 * v, v, 0.5 * v)),
                 options = s299l_options())$penalty
  }, log(s))
  s299l_ratio(tape$jacobian(log(s)), -(log(2) - 1e-6) / 0.001, 1e-6)
})

test_that("two fleets, one off the fish, both on the same age", {
  skip_on_cran()
  # Fleet b has V = 100 x 1e-8. Rates that take it all: 1.5 + 1.5 = 3 at every age. The cap
  # reads 1.5 + 0.75 = 2.25.
  sel <- list(flat(1), flat(1e-8))
  x <- s299l_remove(N_100, c(150, 150), c(FALSE, FALSE), sel, weight = c(1, 1, 1))
  s299l_ratio(x$penalty, 4004.001 + (log(2) - 1e-6)^2 / 0.001)
  s299l_expect_taken(x, N_100, c(150, 150), sel)
  s299l_ratio(x$cap, (1 - 0.001 * log(2)) / 2.25, 1e-7)

  # Curves that differ: a has (0, 0.5, 1), V = 140, catch 280: rates 1 and 2 at ages 2 and
  # 3. b has 1e-8 (1, 1, 0), V = 1.8e-6, catch 270: rate 270 / 280 at ages 1 and 2 with the
  # 1e-6, and 1.5 to take it all. The cap's largest rate is 2, at age 3. The bound adds there
  # what b misses, 1.5 - 270 / 280, though b does not fish age 3: the exact rate is 2.5.
  sel <- list(c(0, 0.5, 1), 1e-8 * c(1, 1, 0))
  x <- s299l_remove(N_H, c(280, 270), c(FALSE, FALSE), sel, weight = c(1, 1, 1))
  bound <- 2 + 270e-8 / 1.8e-6 - 270e-8 / 2.8e-6
  s299l_ratio(x$penalty, s299l_rate(bound) + (log(2.8 / 1.8) - 1e-6)^2 / 0.001)
  s299l_expect_taken(x, N_H, c(280, 270), sel)
  s299l_ratio(x$cap, (1 - 0.001 * log(2)) / 2, 1e-7)
})

test_that("an ordinary V below the limit: exactly 0; a high rate there keeps its value", {
  skip_on_cran()
  # A rate of 0.2: the penalty on the rate underflows to 0.
  x <- s299l_remove(N_100, 20, FALSE, list(flat(1)), weight = c(1, 1, 1))
  expect_identical(as.numeric(x$penalty), 0)
  # 1e-6 of 100 fish makes no difference that shows beyond 1e-7.
  x <- s299l_remove(N_100, 300, FALSE, list(flat(1)), weight = c(1, 1, 1))
  s299l_ratio(x$penalty, s299l_rate(300 / (100 + 1e-6)), 1e-7)
  # A fleet with a catch of 0 adds nothing to the rate or the rest.
  x <- s299l_remove(N_100, c(300, 0), c(FALSE, FALSE), list(flat(1), flat(0)),
                    weight = c(1, 1, 1))
  s299l_ratio(x$penalty, 4004.001)
})

test_that("legacy preset: the rates of the penalty keep the 1e-6", {
  skip_on_cran()
  # u = 300 / (V + 1e-6) = 1.5e8.
  x <- s299l_remove(N_100, 300, FALSE, list(flat(1e-8)), weight = c(1, 1, 1),
                    preset = "legacy")
  s299l_ratio(x$penalty, s299l_rate(300 * 1 / (100 * 1e-8 + 1e-6)), 1e-12)
  s299l_expect_taken(x, N_100, 300, list(flat(1e-8)))
})

test_that("cap_eps and catch_penalty_eps are each used in their own place", {
  skip_on_cran()
  options <- s299l_options()
  options$cap_eps <- 0.05
  options$catch_penalty_eps <- 0.002
  x <- s299l_remove(N_100, 300, FALSE, list(flat(1e-8)), weight = c(1, 1, 1),
                    options = options)
  # The cap, softer, on 1.5 (the rate with 1e-6).
  s299l_ratio(x$cap, s299_cap_by_hand(300e-8 / 2e-6, 0.05), 1e-10)
  # Both parts of the penalty with 0.002: (0.002 + 2)^2 / 0.002 and (log(2) - 1e-6)^2 / 0.002.
  lost <- (log(2) - 1e-6)^2 / 0.002
  s299l_ratio(x$lost_penalty, lost)
  s299l_ratio(x$penalty, 2004.002 + lost)
})

test_that("walk: the lost-catch penalty is reported for each fleet and event of its own", {
  skip_on_cran()
  s299_register()
  # a takes its catch; b and `one` find almost nothing, by different amounts, in two steps.
  catch <- s299l_catch(rep(1:2, each = 3), rep(c("a", "b", "one"), 2),
                       c(104, 14, 14, 50, 7, 7))
  sel <- list(a = c(0, 0.5, 1), b = 1e-9 * c(1, 0.5, 0), one = 3e-8 * c(1, 1, 1))
  x <- s299l_model(n_step = 2L, catch = catch, sel = sel)
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)
  # The rows of `removals` are in the order of `catch`.
  expect_identical(x$removals$fleet, catch$fleet)
  by_hand <- vapply(seq_len(6), function(i) {
    s299l_term(sum(r$numbers[, 1, catch$step[i]] * sel[[catch$fleet[i]]] * c(1, 3, 4)))
  }, 1)
  expect_identical(as.numeric(r$lost_catch_penalty[c(1, 4)]), c(0, 0))
  s299l_ratio(r$lost_catch_penalty[-c(1, 4)], by_hand[-c(1, 4)])
  expect_gt(min(abs(diff(by_hand[c(2, 3, 5, 6)]))), 1)
  s299l_ratio(r$penalty, sum(by_hand))
  s299l_ratio(r$penalty, s299_loop(x)$penalty)
})

test_that("walk: a catch beyond the fish, off them: the reference walk and the gradient", {
  skip_on_cran()
  s299_register()
  for (s in c(1, 1e-8)) {
    # Model H, 280 fish: three times as many to be caught.
    x <- s299l_model(catch = s299l_catch(1, "one", 840, FALSE), sel = s299l_sel(s))
    r <- .opal_engine(x$parameters, x, keep_history = TRUE)
    s299l_ratio(r$penalty, s299_loop(x)$penalty)
    V <- s * sum(r$numbers[, 1, 1])
    s299l_ratio(r$penalty, s299l_rate(3) + s299l_term(V))
  }
  obj <- .opal_engine_object(x, function(p, x) .opal_engine(p, x)$penalty, silent = TRUE)
  d <- obj$gr(obj$par)[names(obj$par) == "par_sel"]
  expect_lt(sum(d[7:9]) * 1e-8, -100)
})

test_that("two fleets on different ages: the penalty's rate is a bound on the exact one", {
  skip_on_cran()
  w <- c(1, 1, 1)
  # a has the 30 oldest fish and 60 to take: a rate of 2. b has 1e-8 on the 70 others,
  # V = 7e-7, and 17 to take: 0.1 with the 1e-6, 17e-8 / 7e-7 to take it all.
  sel <- list(c(0, 0, 1), c(1e-8, 1e-8, 0))
  x <- s299l_remove(N_100, c(60, 17), c(FALSE, FALSE), sel, weight = w)
  lost <- (log(1.7 / 0.7) - 1e-6)^2 / 0.001
  # The exact rate is 2, at age 3. The bound has b's missing part, 1 / 7, on top.
  bound <- 2 + 17e-8 / 7e-7 - 17e-8 / 1.7e-6
  s299l_ratio(bound, 2 + 1 / 7, 1e-12)
  s299l_ratio(x$penalty, s299l_rate(bound) + lost)
  s299l_ratio(x$lost_penalty[2], lost)
  expect_gt(x$penalty, s299l_rate(2) + lost)
  s299l_expect_taken(x, N_100, c(60, 17), sel)

  # Both off the fish: a has 1e-8 on age 3, V = 3e-7, 39 to take (0.3 with the 1e-6, 1.3 to
  # take it all). The missing parts of both add to the largest rate, 0.3 at age 3.
  sel <- list(c(0, 0, 1e-8), c(1e-8, 1e-8, 0))
  x <- s299l_remove(N_100, c(39, 17), c(FALSE, FALSE), sel, weight = w)
  both <- (log(1.3 / 0.3) - 1e-6)^2 / 0.001 + lost
  bound <- 0.3 + (1.3 - 0.3) + 1 / 7
  s299l_ratio(x$penalty, s299l_rate(bound) + both)
  expect_gt(x$penalty, s299l_rate(1.3) + both)
  s299l_expect_taken(x, N_100, c(39, 17), sel)
})
