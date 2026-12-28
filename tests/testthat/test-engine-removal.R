# Catch, the cap and its penalty (#299, #351; dev/ENGINE-SPEC.md section 5):
# R/engine-removal.R. The answers are worked out next to each case.

eps <- 0.001
limit <- 1 - eps * log(2)
# The penalty is (rate - posfun_limit)^2 / eps for a rate well above 1.
posfun_limit <- 1 - eps
options_for <- function(reads = "largest_rate") {
  list(penalty_reads = reads, cap_eps = eps, catch_penalty_eps = eps)
}
# Harvest at one instant of catch in numbers, unless `in_weight`.
harvest <- function(N, catch, selectivity, in_weight = rep(FALSE, length(catch)), weight = NULL,
                    reads = "largest_rate") {
  .opal_harvest_rate_removal(as.matrix(N), catch, in_weight, selectivity,
                             lapply(selectivity, `*`, weight), NULL, options_for(reads))
}

test_that("one fleet, two fleets and fish that a fleet cannot take", {
  # Fleet a takes 50 in weight of 50 x 2 + 50 x 3 = 250: a fifth of ages 2 and 3.
  x <- harvest(c(100, 50, 50), 50, list(c(0, 1, 1)), TRUE, 1:3)
  expect_equal(x$harvest_rate, 0.2, tolerance = 1e-7)
  expect_equal(x$catch_at_age[[1]], cbind(c(0, 10, 10)), tolerance = 1e-7)
  expect_equal(x$numbers, cbind(c(100, 40, 40)), tolerance = 1e-7)
  # Both fleets take their catch from the same numbers.
  x <- harvest(c(97.5, 50, 40), c(44, 24.5), list(c(0, 1, 1), c(1, 0.5, 0)), c(TRUE, FALSE), 1:3)
  expect_equal(x$harvest_rate, c(44 / 220, 24.5 / 122.5), tolerance = 1e-7)
  expect_equal(x$numbers, cbind(c(97.5, 50, 40) * (1 - c(0.2, 0.3, 0.2))), tolerance = 1e-7)
  expect_identical(x$cap, 1)
  # A curve that differs between partitions: the second has no fish for the fleet.
  x <- harvest(matrix(100, 2, 2), 50, list(cbind(c(1, 1), c(0, 0))))
  expect_equal(x$numbers, cbind(c(75, 75), c(100, 100)), tolerance = 1e-7)
})

test_that("the cap leaves catch that can be taken alone (R27)", {
  # Two fleets that share no age take 55% of theirs.
  sel <- list(c(1, 1, 0, 0), c(0, 0, 1, 1))
  x <- harvest(rep(100, 4), c(110, 110), sel)
  expect_identical(x$cap, 1)
  expect_equal(x$numbers, cbind(rep(45, 4)), tolerance = 1e-7)
  expect_lt(x$penalty, 1e-300)
  old <- harvest(rep(100, 4), c(110, 110), sel, reads = "sum_of_rates")
  expect_identical(old$numbers, x$numbers)
  expect_equal(old$penalty, (eps * log1p(exp((eps - (1 - 1.1)) / eps)))^2 / eps, tolerance = 1e-5)
  # Many small rates: ten fleets that each take a tenth of what they see. The largest rate
  # at age is 0.1 (0.12 + 9 x 0.02) = 0.03, though the rates add to 1.
  sel <- lapply(1:10, function(i) replace(rep(0.02, 10), i, 0.12))
  x <- harvest(rep(100, 10), rep(3, 10), sel)
  expect_identical(x$cap, 1)
  expect_equal(x$numbers, cbind(rep(97, 10)), tolerance = 1e-7)
  expect_equal(sum(x$harvest_rate), 1, tolerance = 1e-6)
  expect_lt(x$penalty, 1e-300)
  expect_equal(harvest(rep(100, 10), rep(3, 10), sel, reads = "sum_of_rates")$penalty,
               eps * log(1 + exp(1))^2, tolerance = 1e-4)
})

test_that("a catch that cannot be taken is cut, for all fleets by one factor (R26)", {
  # 800 fish of 400: a rate of 2.
  x <- harvest(rep(100, 4), 800, list(rep(1, 4)))
  expect_equal(x$cap, limit / 2, tolerance = 1e-7)
  expect_equal(x$numbers, cbind(rep(100 * (1 - limit), 4)), tolerance = 1e-4)
  expect_true(all(x$numbers > 0))
  expect_equal(x$penalty, 1.001^2 / eps, tolerance = 1e-6)

  # Two fleets on (100, 50, 50): a takes 200 in weight with (0, 1, 1), b 75 fish with
  # (1, 0.5, 0). Their rates, 0.8 and 0.6, add to 1.1 at age 2.
  N <- c(100, 50, 50)
  sel <- list(c(0, 1, 1), c(1, 0.5, 0))
  u <- c(200 / 250, 75 / 125)
  cap <- limit / 1.1
  H <- c(0.6, 1.1, 0.8)
  for (reads in c("largest_rate", "sum_of_rates")) {
    x <- harvest(N, c(200, 75), sel, c(TRUE, FALSE), 1:3, reads)
    demand <- if (reads == "largest_rate") 1.1 else 1.4
    expect_equal(x$cap, cap, tolerance = 1e-7)
    expect_equal(x$harvest_rate, u * cap, tolerance = 1e-7)
    # Relative to the numbers before: at age 2 almost nothing is left.
    expect_equal(c(x$numbers) / N, 1 - H * cap, tolerance = 1e-7)
    expect_equal(c(x$catch_at_age[[1]]), u[1] * cap * sel[[1]] * N, tolerance = 1e-7)
    expect_equal(c(x$catch_at_age[[2]]), u[2] * cap * sel[[2]] * N, tolerance = 1e-7)
    # Before selectivity, but after the cap (R58).
    for (f in 1:2) expect_equal(c(x$available[[f]]), u[f] * cap * N, tolerance = 1e-7)
    expect_equal(x$penalty, (eps - (1 - demand))^2 / eps, tolerance = 1e-5)
    # No fish are lost.
    expect_equal(sum(x$numbers) + sum(unlist(x$catch_at_age)), 200, tolerance = 1e-12)
  }
})

test_that("the factor is 1 below the limit and finite at any rate", {
  for (h in c(0, 1e-13, 0.5, 0.9, 0.95)) expect_identical(.opal_harvest_cap(h, eps), 1)
  # ENGINE-SPEC: 1 to rounding below about 0.96.
  expect_lt(1 - .opal_harvest_cap(0.96, eps), 1e-15)
  for (h in c(2, 1e13, 1e200)) {
    expect_equal(.opal_harvest_cap(h, eps) * h, limit, tolerance = 1e-12)
  }
  # The softer cap of sharpness 20.
  soft <- 1 - 0.05 * log(2)
  expect_equal(.opal_harvest_cap(1e13, 0.05) * 1e13, soft, tolerance = 1e-12)
  h <- seq(0, 3, by = 0.01)
  for (e in c(eps, 0.05)) {
    capped <- h * .opal_harvest_cap(h, e)
    expect_true(all(diff(capped) > -1e-12) && all(capped < 1))
  }
  # Fish that are almost gone: the denominator is the 1e-6 of 0.2.0.
  x <- harvest(rep(1e-30, 3), 1e7, list(rep(1, 3)))
  expect_true(is.finite(x$penalty) && x$cap > 0 && all(x$numbers > 0))
  x <- harvest(rep(1, 3), 1e200, list(rep(1, 3)))
  expect_true(x$cap > 0 && all(x$numbers > 0))
})

test_that("the gradient is right where the cap acts, also when ages tie for the largest rate", {
  value <- function(N, catch, selectivity, in_weight, reads) {
    x <- .opal_harvest_rate_removal(cbind(N), catch, in_weight, selectivity,
                                    lapply(selectivity, function(s) s * 1:3), NULL,
                                    options_for(reads))
    at_age <- 0
    for (a in x$catch_at_age) at_age <- at_age + sum(a * c(0.4, 0.7, 1.3))
    sum(x$numbers * c(1, 2, 3)) + at_age + 1e-3 * x$penalty
  }
  # Tape against central differences, for a function of a parameter vector.
  expect_gradient <- function(f, p) {
    F <- RTMB::MakeTape(f, p)
    central <- vapply(seq_along(p), function(i) {
      d <- replace(0 * p, i, 1e-6)
      (f(p + d) - f(p - d)) / 2e-6
    }, 1)
    gradient <- c(F$jacobian(p))
    expect_true(all(is.finite(gradient)))
    expect_equal(gradient, central, tolerance = 1e-6)
  }
  sel <- list(c(0, 1, 1), c(1, 0.5, 0))
  for (reads in c("largest_rate", "sum_of_rates")) {
    # Numbers at age as the parameters, on the log scale: one fleet, then two.
    expect_gradient(function(p) value(exp(p), 800, list(c(0.9, 1, 0.8)), FALSE, reads),
                    log(c(100, 50, 50)))
    expect_gradient(function(p) value(exp(p), c(200, 75), sel, c(TRUE, FALSE), reads),
                    log(c(100, 50, 50)))
    # Ages that tie for the largest rate, the normal case of a flat top: for one fleet the
    # rates of these ages are one function, so there is no kink. A later way to take the
    # maximum has to keep this.
    expect_gradient(function(p) value(exp(p[1]) * c(4, 2, 1), exp(p[2]), list(rep(1, 3)), FALSE,
                                      reads), log(c(50, 500)))
    # A logistic curve that has reached 1 to rounding at ages 2 and 3.
    flat <- function(p) 1 / (1 + exp(-(c(0, 60, 80) - p[2]) * 2))
    top <- flat(c(0, 5))
    expect_identical(top[2:3], c(1, 1))
    expect_gradient(function(p) value(exp(p[1]) * c(4, 2, 1), 500, list(flat(p)), FALSE, reads),
                    c(log(50), 5))
  }
  # A second fleet that fishes only one of two tied ages, at the point where it takes
  # nothing yet: the maximum has a true kink there (R27), and no gradient is the right one.
  # It has to be finite.
  F <- RTMB::MakeTape(function(p) {
    "c" <- RTMB::ADoverload("c")
    value(exp(p[1]) * c(4, 2, 1), c(500, p[2]), list(c(0, 1, 1), c(0, 0, 1)), c(FALSE, FALSE),
          "largest_rate")
  }, c(log(50), 0))
  expect_true(is.finite(F(c(log(50), 0))) && all(is.finite(F$jacobian(c(log(50), 0)))))
})

test_that("the largest rate is over ages and partitions", {
  # Selectivity 0.5 in one partition and 1 in the other: 600 of 300 is a rate of 2 in the
  # second, 1 in the first.
  N <- cbind(c(100, 50, 50), c(100, 50, 50))
  x <- harvest(N, 600, list(cbind(rep(0.5, 3), rep(1, 3))))
  expect_equal(x$cap, limit / 2, tolerance = 1e-7)
  expect_equal(x$numbers / N, cbind(rep(1 - limit / 2, 3), rep(1 - limit, 3)), tolerance = 1e-7)
})

test_that("the penalty has its own eps", {
  options <- options_for()
  options$cap_eps <- 0.05
  # Demand 2: 1.001 beyond 1 - eps.
  expect_equal(.opal_catch_penalty(2, 2, options), 1.001^2 / eps, tolerance = 1e-6)
})

test_that("only the methods that exist run", {
  expect_identical(.opal_removal_method("harvest_rate"), .opal_harvest_rate_removal)
  expect_error(.opal_removal_method("continuous"), "no catch method \"continuous\"")
  expect_error(.opal_harvest_rate_removal(cbind(1), 1, FALSE, list(1), list(NULL), 0.2,
                                          options_for()),
               "not over an interval")
})

test_that("the 1e-24 bounds what the penalty can say about a curve off the fish (R29)", {
  # 100 fish and a flat curve of height s: V = 100 s. Above a V of 1e-24 the rate that takes the
  # whole catch is catch / 100 whatever s; at 1e-24 it is half of that, and at 0 it is 0.
  total <- function(s, catch) harvest(c(40, 30, 30), catch, list(rep(s, 3)))$penalty
  lost <- function(V) (log((V + 1e-6) / (V + 1e-24)) - 1e-6)^2 / eps
  expect_equal(total(1e-26, 300), (1.5 - posfun_limit)^2 / eps + lost(1e-24), tolerance = 1e-9)
  expect_equal(total(1e-14, 300), (3 - posfun_limit)^2 / eps + lost(1e-12), tolerance = 1e-9)
  # A catch of 20 times the fish: past the 1e-24 the total falls again.
  expect_equal(total(1e-25, 2000), (20 / 1.1 - posfun_limit)^2 / eps + lost(1e-23),
               tolerance = 1e-9)
  expect_equal(total(1e-27, 2000), (20 / 11 - posfun_limit)^2 / eps + lost(1e-25),
               tolerance = 1e-9)
  # It rises all the way down to a V of 1e-20 there.
  s <- 10^-(0:22)
  expect_true(all(diff(vapply(s, total, 1, catch = 2000)) >= 0))
  # Without any fish only the lost-catch term is left, (18 log(10) - 1e-6)^2 / eps. That is less
  # than on the fish from a catch of 1 + 18 log(10) = 42.4 times the fish.
  expect_equal(total(0, 4300), (18 * log(10) - 1e-6)^2 / eps, tolerance = 1e-9)
  expect_lt(total(1, 4200), total(0, 4200))
  expect_gt(total(1, 4300), total(0, 4300))
})

test_that("the value of a removal function has the types of its description", {
  value <- list(numbers = matrix(1, 3, 1), catch_at_age = list(matrix(1, 3, 1), matrix(1, 3, 1)),
                available = list(matrix(1, 3, 1), matrix(1, 3, 1)), catch = c(3, 3),
                harvest_rate = c(0.1, 0.2), cap = 1, penalty = 0, lost_penalty = c(0, 0))
  check <- function(...) .opal_check_removal(utils::modifyList(value, list(...)), 2L, c(3L, 1L))
  expect_silent(check())
  stops <- function(text, ...) expect_error(check(...), text, fixed = TRUE)
  expect_error(.opal_check_removal(
    c(numbers = 1, catch_at_age = 2, harvest_rate = 3, cap = 4, penalty = 5), 1L, c(1L, 1L)),
    "missing: numbers, catch_at_age, available, catch, harvest_rate, cap and penalty.",
    fixed = TRUE)
  stops("`numbers` with the ages", numbers = structure(as.list(1:3), dim = c(3L, 1L)))
  stops("`catch_at_age` as a list with one element per fleet (2 here), not a vector.",
        catch_at_age = c(1, 2))
  stops("`harvest_rate` as a vector with one element per fleet (2 here), not a list.",
        harvest_rate = list(0.1, 0.2))
  stops("`lost_penalty` as a vector with one element per fleet (2 here), not a list.",
        lost_penalty = list(0, 0))
  stops("`available` as a list with one element per fleet (2 here), not a vector.",
        available = c(1, 2))
  short <- value
  short$available[[2]] <- c(1, 1, 1)
  expect_error(.opal_check_removal(short, 2L, c(3L, 1L)),
               "`available` with the ages and partitions of `N` for each fleet.", fixed = TRUE)
  stops("`catch` as a vector with one element per fleet (2 here), not 1.", catch = 3)
  stops("(2 here), not a function.", harvest_rate = function() 1)
  stops("(2 here), not a function.", catch_at_age = function() 1)
  for (wrong in list(list(1), function() 1, c(1, 1))) {
    stops("`cap` and `penalty` as one value each", cap = wrong)
    stops("`cap` and `penalty` as one value each", penalty = wrong)
  }
})

test_that("catch not taken is listed above the tolerance, not at it", {
  inputs <- list(events = data.frame(event = 1L, step = 1L),
                 removals = data.frame(event = 1L, fleet = "a", catch = 4))
  # 1 of a catch of 4 is a quarter.
  listed <- function(tolerance) {
    nrow(.opal_catch_not_taken(list(catch_not_taken = 1), inputs, tolerance))
  }
  expect_identical(listed(0.25), 0L)
  expect_identical(listed(0.2), 1L)
})
