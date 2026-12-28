# Spec tests of opal #299: the demand of the penalty on high rates under the default preset
# (`penalty_reads = "largest_rate"`), after the second review (finding S1, 2026-12-25). The
# rate that would take the whole catch is
#   demand = catch s_max / (V + 1e-24),   V the vulnerable stock, s_max the largest selectivity,
# and the lost-catch term has the same guard:
#   L = log((V + 1e-6) / (V + 1e-24)),   lost = (L - 1e-6)^2 / eps.
# Every value here is from those two lines and the penalty on a demand, by hand. (A guard of
# 1e-40 in the demand was tried: at catches of 2 and 5 times the fish, fits from curves that
# find no fish recovered less often.)
#
# 100 fish in three ages, (40, 30, 30), a catch in numbers and selectivity s at every age:
# V = 100 s and demand = catch s / (100 s + 1e-24) = u t, with u = catch / 100, the catch over
# the fish at full height, and t = V / (V + 1e-24).
#
# How far moving off the fish is penalized. With g = 1e-24, V far below 1e-6 and the excess
# x = log(1e-6 / (V + g)) = 18 log(10) + log(1 - t), the total moves with log V as
#   (2 / eps) [(u t - 1 + eps) u t (1 - t) - x t],
# so that it never falls as s falls while u (u t - 1 + eps) (1 - t) - log(1 - t) stays at or
# below 18 log(10) = 41.45 (less 1e-6) at every t. The largest value over t reaches that at
# u = 13.75 (at t = 0.54). Far off the fish the demand is 0 and the total is the largest lost
# term; on the fish it is (u - 1 + eps)^2 / eps, which is larger from u = 42.45 on.

s299d_options <- list(penalty_reads = "largest_rate", cap_eps = 0.001,
                      catch_penalty_eps = 0.001)
s299d_total <- function(s, catch) {
  "c" <- RTMB::ADoverload("c")
  .opal_harvest_rate_removal(matrix(c(40, 30, 30), 3, 1), catch, FALSE, list(c(s, s, s)),
                             list(NULL), NULL, s299d_options)$penalty
}
# The penalty on a demand (posfun of 1 - demand), and on the share of the catch found.
s299d_rate <- function(demand) {
  z <- (0.001 - (1 - demand)) / 0.001
  (0.001 * (max(z, 0) + log1p(exp(-abs(z)))))^2 / 0.001
}
s299d_lost <- function(V) max(0, log((V + 1e-6) / (V + 1e-24)) - 1e-6)^2 / 0.001
s299d_equal <- function(x, y, tolerance = 1e-9) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}

# The smallest step of the total, over its size, from s = 1 to 1e-35.
s299d_smallest_step <- function(catch) {
  s <- 10^-seq(0, 35, by = 0.02)
  total <- vapply(s, s299d_total, numeric(1), catch = catch)
  stopifnot(all(is.finite(total)))
  min(diff(total) / total[-1L])
}

# A control: passes on 50122a44.
test_that("a catch below 13.75 times the fish: moving off them never lowers the penalty", {
  for (catch in c(120, 1000, 1350)) {
    expect_gt(s299d_smallest_step(catch), -1e-12, label = paste("catch", catch))
  }
})

# A control: passes on 50122a44.
test_that("the stated limit: above 13.75 times the fish the penalty does fall somewhere", {
  expect_lt(s299d_smallest_step(1450), -1e-6)
})

# A control: passes on 50122a44.
test_that("the total by hand at V of 1e-23, 1e-24 and 1e-25, with the guard of 1e-24", {
  # Demand 2000 s / (V + 1e-24): 200 / 11, 10 and 20 / 11.
  s299d_equal(s299d_total(1e-25, 2000), s299d_rate(200 / 11) + s299d_lost(1e-23))
  s299d_equal(s299d_total(1e-26, 2000), 9.001^2 / 0.001 + s299d_lost(1e-24))
  s299d_equal(s299d_total(1e-27, 2000), s299d_rate(20 / 11) + s299d_lost(1e-25))
})

# A control: passes on 50122a44.
test_that("the stated limit does not hold: catch 2000, s of 1e-27 is cheaper than 1e-25", {
  expect_lt(s299d_total(1e-27, 2000), s299d_total(1e-25, 2000))
  # The slope in log(s) between them is positive: (2 / eps) (9.001 x 10 / 2 - x / 2).
  tape <- RTMB::MakeTape(function(p) s299d_total(exp(p[1]), 2000), log(1e-26))
  x <- log(1e-6 / 2e-24) - 1e-6
  s299d_equal(tape$jacobian(log(1e-26)), (9.001 * 10 - x) / 0.001, tolerance = 1e-7)
})

# A control: passes on 50122a44.
test_that("the stated limit does not hold: catch 4300, s of 0 is cheaper than s of 1", {
  # On the fish the demand is 43; at 0 it is 0 and only the lost catch is charged.
  s299d_equal(s299d_total(1, 4300), 42.001^2 / 0.001)
  s299d_equal(s299d_total(0, 4300), (18 * log(10) - 1e-6)^2 / 0.001)
  expect_lt(s299d_total(0, 4300), s299d_total(1, 4300))
})

# A control: passes on 50122a44.
test_that("a catch of 1.2 times the fish at an ordinary V", {
  # V = 100: demand 1.2, nothing lost. 0.201^2 / 0.001.
  s299d_equal(s299d_total(1, 120), 40.401)
})

# A control: passes on 50122a44.
test_that("at s of 0 the total is the lost-catch term alone, finite with a finite slope", {
  lost <- (18 * log(10) - 1e-6)^2 / 0.001
  s299d_equal(s299d_total(0, 4300), lost)
  for (built in c(0, 0.5)) {
    tape <- RTMB::MakeTape(function(p) s299d_total(p[1], 4300), built)
    s299d_equal(tape(0), lost)
    expect_true(is.finite(c(tape$jacobian(0))), label = paste("tape built at", built))
  }
})
