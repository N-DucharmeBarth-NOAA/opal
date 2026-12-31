# The search of opal_tune_sigma_r() (#377) without a model: `change(value)` stands
# for the refits, with value = log(sigma_r).

search <- function(change, value = log(0.6), b_change = 0, n = 100, tolerance = 1e-3,
                   max_refits = 40, limits = log(c(0.05, 3))) {
  k <- 0
  .opal_sigma_search(function(value, state, share) {
    k <<- k + 1
    list(change = change(value), b_change = if (is.function(b_change)) b_change(k) else b_change,
         n = n, state = NULL)
  }, value, NULL, limits, tolerance, max_refits)
}

test_that("the search finds the answer of slow and curved relations", {
  answer <- log(0.3)
  for (rate in c(0.9, 0.2, 0.03)) {
    found <- search(function(v) rate * (answer - v))
    expect_identical(found$outcome, "settled")
    expect_equal(found$value, answer, tolerance = 2e-3)
    expect_lte(nrow(found$path), 6)
  }
  # As the update behaves: s^2 -> a s^2 / (s^2 + c), whose answer is s^2 = a - c.
  for (start in log(c(0.1, 0.6, 2.5))) {
    found <- search(function(v) log(0.5 / (exp(2 * v) + 0.25)) / 2, start)
    expect_identical(found$outcome, "settled")
    expect_equal(exp(found$value), 0.5, tolerance = 2e-3)
  }
})

test_that("a small change far from the answer does not settle", {
  # 0.5% of the way per refit: the first change is 0.0005, the answer is 0.1 away.
  answer <- log(0.6) - 0.1
  found <- search(function(v) 0.005 * (answer - v), n = 1000)
  expect_identical(found$outcome, "settled")
  expect_equal(found$value, answer, tolerance = 2e-3)
  expect_lt(abs(found$path$implied[1] / found$path$sigma_r[1] - 1), 1e-3)
})

test_that("a change that vanishes towards 0 is a collapse", {
  # As without information: the change is below any tolerance long before 0.
  found <- search(function(v) -1e-3 * exp(2 * v))
  expect_identical(found$outcome, "collapsed")
  expect_equal(exp(tail(found$path$sigma_r, 1)), exp(0.05))
  expect_lt(max(abs(log(found$path$implied / found$path$sigma_r))), 1e-3)
})

test_that("a value that the refits move away from is no answer", {
  found <- search(function(v) 0.4 * (v - log(0.5)))
  expect_identical(found$outcome, "upper_limit")
  found <- search(function(v) 0.4 * (v - log(0.5)), log(0.499))
  expect_identical(found$outcome, "collapsed")
})

test_that("an answer that nothing holds in place is uninformed", {
  # The approximate standard error 1 / sqrt(2 n rate) of n = 100, with a limit of 0.5.
  for (rate in c(0.0025, 0.015, 0.025)) {
    found <- search(function(v) rate * (log(0.3) - v))
    expect_equal(found$probe_se, 1 / sqrt(200 * rate), tolerance = 1e-6)
    expect_identical(found$outcome, if (rate < 0.02) "uninformed" else "settled")
  }
})

test_that("an answer is a minimum: refits on both sides point back to it", {
  found <- search(function(v) 0.5 * (log(0.3) - v))
  expect_lt(max(abs(log(found$probe$sigma_r) - (found$value + c(-0.05, 0.05)))), 0.025)
  expect_equal(log(found$probe$implied / found$probe$sigma_r), c(0.025, -0.025), tolerance = 0.05)
  # The change is 0 at 0.3, but on one side of it everything fits as well.
  none <- c("uninformed", "not_settled", "collapsed", "upper_limit")
  expect_true(search(function(v) -0.5 * max(v - log(0.3), 0))$outcome %in% none)
  expect_true(search(function(v) 0.5 * max(log(0.3) - v, 0), log(0.2))$outcome %in% none)
  # Refits beside the answer that both point the same way, or both away from it.
  for (sides in list(c(-1, -2), c(2, 1), c(-1, 1))) {
    k <- 0
    found <- search(function(v) {
      k <<- k + 1
      if (k <= 3) 0.5 * (log(0.3) - v) else 0.03 * sides[if (v < log(0.3)) 1 else 2]
    })
    expect_true(found$outcome %in% none)
  }
  k <- 0
  found <- .opal_sigma_search(function(value, state, share) {
    k <<- k + 1
    if (k > 3) return(list(failed = "no Hessian"))
    list(change = 0.5 * (log(0.3) - value), b_change = 0, n = 100, state = k)
  }, log(0.6), NULL, log(c(0.05, 3)), 1e-3, 40)
  expect_identical(found$outcome, "failed")
  expect_match(found$reason, "to test the answer near it, failed: no Hessian")
  expect_identical(found$state, 3)
})

test_that("both refits beside an answer have to point back to it", {
  held <- function(below, above, at = 0) {
    probe <- .opal_sigma_probe(function(value, state, share) {
      list(change = if (value < 0) below else above, b_change = 0, state = NULL)
    }, value = 0, NULL, n = 100, step = 0.05, tolerance = 1e-3)
    .opal_sigma_held(probe, at)
  }
  expect_true(held(0.02, -0.02))
  expect_false(held(0.04, 0.01))
  expect_false(held(-0.01, -0.04))
  expect_false(held(-0.02, 0.02))
  # The approximate standard error of log(sigma_r) is 0.58 and 0.41 here.
  expect_false(held(7.5e-4, -7.5e-4))
  expect_true(held(1.5e-3, -1.5e-3))
  # The change at the answer lies between the two.
  expect_true(held(0.02, -0.02, 0.01))
  expect_false(held(0.02, -0.02, 0.03))
  expect_false(held(0.02, -0.02, -0.03))
})

test_that("the change at the value itself decides whether it has settled", {
  # The line through the refits 5% below and above 0.5075 has its zero there, but the
  # relation is curved and its own zero is 0.5.
  change <- function(v) {
    d <- v - log(0.5)
    -0.5 * d + 4 * d^2 - 30 * d^3
  }
  found <- search(change, log(0.6127))
  expect_identical(found$outcome, "settled")
  expect_lte(abs(found$value - log(0.5)), 1e-3)
  expect_lte(abs(change(found$value)), 1e-3)
})

test_that("the refits beside the answer do not start with a small `share`", {
  # The first adjustment goes round and brings `share` down. The second follows the value,
  # and until it is there the change looks steeper. The true slope is -0.02.
  evaluate <- function(value, state, share) {
    used <- state$used + share * (state$asked - state$used)
    asked <- c(max(0.1 - 3 * used[1], 0), value)
    list(change = 0.02 * (log(0.5) - value) - 0.25 * (value - used[2]), n = 100,
         b_change = max(abs(asked - used)), state = list(used = used, asked = asked))
  }
  start <- list(used = c(1, log(0.6)), asked = c(1, log(0.6)))
  found <- .opal_sigma_search(evaluate, log(0.6), start, log(c(0.05, 3)), 1e-3, 60)
  expect_equal(found$probe_se, 1 / sqrt(2 * 100 * 0.02), tolerance = 0.02)
})

test_that("two refits almost at the same value give no line", {
  # At the answer, while the bias adjustment moves: the changes differ by 4e-4 at most.
  k <- 0
  found <- search(function(v) {
    k <<- k + 1
    0.5 * (log(0.3) - v) + 2e-4 * (k %% 3)
  }, b_change = function(k) if (k < 12) 0.02 else 0)
  expect_identical(found$outcome, "settled")
  expect_lt(max(abs(log(found$path$sigma_r[-(1:3)] / 0.3))), 2e-3)
})

test_that("a nearly flat relation is measured with the bias adjustment settled", {
  # The bias adjustment `b` goes three quarters of the way to its value per refit,
  # and until it is there the change looks steeper than it is by up to 0.01.
  lagged <- function(rate, n = 1000) {
    .opal_sigma_search(function(value, state, share) {
      b <- state$b
      list(change = rate * (log(0.4) - value) - 0.01 * (value - b),
           b_change = 0.75 * abs(value - b), n = n, state = list(b = b + 0.75 * (value - b)))
    }, log(0.6), list(b = log(0.6)), log(c(0.05, 3)), 1e-3, 60)
  }
  for (rate in c(0.2, 0.02, 0.006)) {
    found <- lagged(rate)
    expect_identical(found$outcome, "settled")
    expect_lt(abs(found$value - log(0.4)), 2e-3)
    slope <- diff(log(found$probe$implied / found$probe$sigma_r)) / diff(log(found$probe$sigma_r))
    expect_equal(slope, -rate, tolerance = 0.15)
    expect_gte(found$n_refits, nrow(found$path) + 4L)
  }
  expect_identical(lagged(0.006, n = 100)$outcome, "uninformed")
})

# As .opal_sigma_refit(), for one bias adjustment b: a refit that uses b asks for `asked(b)`.
# `log` collects what each refit was given.
b_refits <- function(asked, change, log = new.env()) {
  log$share <- numeric()
  function(value, state, share) {
    log$share <- c(log$share, share)
    b <- state$used + share * (state$asked - state$used)
    list(change = change(value, b), b_change = abs(asked(b) - b), n = 100,
         state = list(used = b, asked = asked(b)))
  }
}

b_search <- function(evaluate) {
  .opal_sigma_search(evaluate, log(0.6), list(used = 1, asked = 1), log(c(0.05, 3)), 1e-3, 40)
}

test_that("a bias adjustment that goes round is averaged until it settles", {
  change <- function(v, b) 0.5 * (log(0.4) - v) + 0.01 * (b - 0.056)
  # The bundled bigeye model: 0 asks for 0.113, and 0.113 for less than 0. Then slopes
  # below -1, where each refit asks for more than the last.
  for (asked in list(function(b) max(0.113 - 2 * b, 0), function(b) 0.056 - 1.2 * (b - 0.056),
                     function(b) min(max(0.056 - 4 * (b - 0.056), 0), 1))) {
    found <- b_search(b_refits(asked, change))
    expect_identical(found$outcome, "settled")
    # The adjustment that the last refit used is the one it asks for.
    expect_lte(abs(asked(found$state$used) - found$state$used), 1e-3)
    fixed <- uniroot(function(b) asked(b) - b, c(0, 1), tol = 1e-10)$root
    expect_equal(found$state$used, fixed, tolerance = 1e-3 / fixed)
    expect_equal(found$value, uniroot(change, c(-3, 1), b = fixed, tol = 1e-10)$root,
                 tolerance = 3e-3)
    # The refits beside the answer settle too.
    expect_lt(max(found$probe$b_change), 0.03)
  }
})

test_that("averaging does not settle an adjustment that jumps, and leaves others alone", {
  change <- function(v, b) 0.5 * (log(0.4) - v)
  # On and off a bound: there is no adjustment that a refit both uses and asks for.
  found <- b_search(b_refits(function(b) if (b > 0.5) 0 else 1, change))
  expect_identical(found$outcome, "not_settled")
  expect_gt(tail(found$path$b_change, 1), 0.1)
  # One that settles by itself, from either side or to and fro, is never averaged.
  for (slope in c(-0.8, -0.3, 0, 0.5)) {
    log <- new.env()
    found <- b_search(b_refits(function(b) 0.5 + slope * (b - 0.5), change, log))
    expect_identical(found$outcome, "settled")
    expect_true(all(log$share == 1))
  }
})

test_that("a refit goes `share` of the way to the bias adjustment asked for", {
  share <- .opal_sigma_share
  expect_identical(share(1, 0.1, 0.1, 0, 1e-3), 0.5)
  expect_identical(share(0.5, 0.2, 0.1, 0, 1e-3), 0.25)
  expect_identical(share(1 / 8, 0.2, 0.1, 0, 1e-3), 1 / 8)
  expect_identical(share(0.5, 0.05, 0.1, 0, 1e-3), 0.5)
  # Small enough; after a larger move of sigma_r; without a refit before.
  expect_identical(share(1, 1e-4, 1e-4, 0, 1e-3), 1)
  expect_identical(share(1, 0.1, 0.1, -0.05, 1e-3), 1)
  expect_identical(share(1, 0.1, NULL, numeric(), 1e-3), 1)

  x <- tune_base()
  asked <- list(bias_adj_y = seq(0, 1, length.out = 30), init_bias_adj_a = seq(0, 1, 0.25))
  expect_identical(.opal_sigma_between(x, asked, 1), asked)
  part <- .opal_sigma_between(x, asked, 0.25)
  expect_equal(part$bias_adj_y, 0.75 + 0.25 * asked$bias_adj_y)
  expect_equal(part$init_bias_adj_a, 0.75 + 0.25 * asked$init_bias_adj_a)
  expect_null(.opal_sigma_between(x, asked["bias_adj_y"], 0.25)$init_bias_adj_a)
})

test_that("the refits at one value go on until the adjustment settles there, averaged", {
  settle <- function(asked) {
    log <- new.env()
    evaluate <- b_refits(asked, function(v, b) 1e-4, log)
    fit <- .opal_sigma_settle_b(evaluate, log(0.4), list(used = 1, asked = 1), 1e-3)
    list(used = fit$state$used, n = fit$n_refits, b_change = fit$b_change, share = log$share)
  }
  # A slow one, which is never averaged.
  slow <- settle(function(b) 0.5 + 0.4 * (b - 0.5))
  expect_gt(slow$n, 5L)
  expect_lte(slow$b_change, 1e-3)
  expect_true(all(slow$share == 1))
  # One that goes round: without averaging it would do so for all 10 refits.
  round <- settle(function(b) 0.5 - (b - 0.5))
  expect_lt(round$n, 10L)
  expect_equal(round$used, 0.5, tolerance = 2e-3)
  expect_lte(round$b_change, 1e-3)
})

test_that("a refit beside the answer whose adjustment jumps for ever is a failure", {
  # Above 0.51 a deviation is at its bound: used off the bound its adjustment is 0, and
  # used at 0 it is 1. The change jumps with it. The answer is 0.5.
  evaluate <- function(value, state, share) {
    used <- state$used + share * (state$asked - state$used)
    above <- value > log(0.51)
    asked <- if (above && used > 0.5) 0 else 1
    list(change = -0.5 * (value - log(0.5)) - if (above && used <= 0.5) 1 else 0, n = 30,
         b_change = abs(asked - used), state = list(used = used, asked = asked))
  }
  start <- list(used = 1, asked = 1)
  found <- .opal_sigma_search(evaluate, log(0.4), start, log(c(0.05, 3)), 1e-3, 40)
  expect_identical(found$outcome, "failed")
  expect_match(found$reason, "to test the answer near it, failed: its bias adjustment does not")

  # With the deviation at the bound named, where there is one.
  x <- tune_base()
  b <- .opal_sigma_bias_of(x)
  b$bias_adj_y[8] <- 0
  state <- list(x = x, vectors = b, mt = list(at_bound = list(rdev_y = 8L)))
  fit <- .opal_sigma_settle_b(function(value, state, share) {
    list(change = -1, b_change = 1, n = 30, state = state)
  }, 0, state, 1e-3)
  expect_match(fit$advice, "'rdev_y[8]' is 0 at a bound", fixed = TRUE)
  expect_match(fit$advice, "Widen the bounds")

  # Also when it was at its bound in the first refit of the test only, and also for the
  # search, when the test itself has settled.
  refits <- function(settles) {
    k <- 0L
    function(value, state, share) {
      k <<- k + 1L
      list(change = -0.5 * value, b_change = if (settles && k > 1L) 0 else 1, n = 30,
           state = list(x = x, vectors = b, was_at_bound = .opal_sigma_bounds_met(state),
                        mt = list(at_bound = list(rdev_y = if (k == 1L) 8L else integer()))))
    }
  }
  start <- list(x = x, vectors = b)
  expect_match(.opal_sigma_settle_b(refits(FALSE), 0, start, 1e-3)$advice, "'rdev_y[8]' is",
               fixed = TRUE)
  probe <- .opal_sigma_probe(refits(TRUE), 0, start, 30, 0.05, 1e-3)
  expect_null(probe$failed)
  expect_identical(probe$met$rdev_y, 8L)
})

test_that("a refit on part of the way reports all that is left to go, and the bounds before", {
  fit <- tune_base()
  estimated <- .opal_bias_check_fit(fit, "f")
  state <- .opal_sigma_first_state(fit, "f", estimated, 1e-3)
  state$mt <- list(at_bound = list(rdev_y = 8L, init_rdev_a = 2L))
  state$was_at_bound <- list(rdev_y = 3L)
  args <- replace(.opal_bias_refit_args(fit, "f"), "check", FALSE)
  refit <- tune_quiet(.opal_sigma_refit(log(0.6), state, 0.25, "update", estimated, args, "f"))
  used <- .opal_sigma_between(state$x, state$vectors, 0.25)
  expect_equal(refit$state$x$data$bias_adj_y, used$bias_adj_y)
  left <- c(refit$state$vectors$bias_adj_y - used$bias_adj_y,
            refit$state$vectors$init_bias_adj_a - used$init_bias_adj_a)
  expect_equal(refit$b_change, max(abs(left)))
  # Those of the refit before and of any earlier one.
  expect_identical(refit$state$was_at_bound, list(rdev_y = c(3L, 8L), init_rdev_a = 2L))
})

test_that("a refit that points away from the answer shows a second one", {
  # Answers at 0.2 and 1, and a maximum at 0.5 between them.
  zeros <- log(c(0.2, 0.5, 1))
  change <- function(v) -0.4 * (v - zeros[1]) * (v - zeros[2]) * (v - zeros[3])
  one <- search(change, log(0.21))
  other <- search(change, log(0.9))
  expect_equal(exp(c(one$value, other$value)), c(0.2, 1), tolerance = 2e-3)
  expect_length(.opal_sigma_away(one$path, one$value), 0)
  path <- rbind(.opal_sigma_path_row(log(0.4), change(log(0.4)), NA, 0), other$path)
  expect_equal(.opal_sigma_away(path, other$value), 0.4)
  path <- rbind(.opal_sigma_path_row(log(0.7), change(log(0.7)), NA, 0), one$path)
  expect_equal(.opal_sigma_away(path, one$value), 0.7)
  found <- list(path = path, value = one$value)
  expect_warning(expect_true(.opal_sigma_warn_several(found, "f", "ss3")),
                 "may have more than one answer.*sigma_r` = 0.2, but the refit at 0.7", class = "opal_tune_sigma_r_several")
  expect_false(.opal_sigma_warn_several(one, "f", "ss3"))
  # Values that round to the same are named once.
  found$path <- rbind(path, .opal_sigma_path_row(log(0.7001), 0.1, NA, 0))
  expect_warning(.opal_sigma_warn_several(found, "f", "ss3"), "the refit at 0.7 pointed",
                 class = "opal_tune_sigma_r_several")
  found$path <- rbind(path, .opal_sigma_path_row(log(c(0.7001, 0.8)), 0.1, NA, 0))
  expect_warning(.opal_sigma_warn_several(found, "f", "ss3"), "refits at 0.7 and 0.8 pointed",
                 class = "opal_tune_sigma_r_several")
})

test_that("the bias adjustment has to settle too, and b of a limit is used once more", {
  found <- search(function(v) 0.5 * (log(0.3) - v), b_change = function(k) if (k < 9) 0.01 else 0)
  expect_identical(found$outcome, "settled")
  expect_gte(found$n_refits, 9L)
  expect_identical(tail(found$path$b_change, 1), 0)
  found <- search(function(v) 0.5 * (log(0.3) - v), b_change = 0.01)
  expect_identical(found$outcome, "not_settled")
  expect_identical(nrow(found$path), 40L)
  # Beyond the limit with the first b only: the search goes on from there.
  k <- 0
  found <- search(function(v) {
    k <<- k + 1
    if (k <= 5) -0.5 else 0.5 * (log(0.1) - v)
  })
  expect_identical(found$outcome, "settled")
  expect_equal(exp(found$value), 0.1, tolerance = 2e-3)
})

test_that("a line spoiled by a bias adjustment that still moved is replaced", {
  # The first changes of an Opakapaka data set (simulated, sigma_r 0.6): the third
  # is almost 0 by chance, so the line through it and the fourth rises.
  answer <- log(0.6946)
  k <- 0
  found <- search(function(v) {
    k <<- k + 1
    if (k <= 3) c(0.0300, 0.0194, 0.000235)[k] else 0.2 * (answer - v)
  }, b_change = function(k) if (k < 5) 0.02 else 0)
  expect_gt(found$path$implied[4] / found$path$sigma_r[4],
            found$path$implied[3] / found$path$sigma_r[3])
  expect_identical(found$outcome, "settled")
  expect_equal(found$value, answer, tolerance = 2e-3)
  expect_lte(nrow(found$path), 8)
})

test_that("steps are limited to a factor of 2 and stay within the limits", {
  found <- search(function(v) 5 * (log(0.055) - v), log(2.9))
  ratio <- abs(diff(log(found$path$sigma_r)))
  expect_lte(max(ratio), log(2) + 1e-12)
  expect_gte(min(found$path$sigma_r), 0.05)
  expect_identical(found$outcome, "settled")
})

test_that("invalid arguments are errors before any refit", {
  fit <- tune_base()
  bad <- list(list(start = 0), list(start = c(0.5, 0.6)), list(start = 5), list(start = "0.5"),
              list(max_refits = 1), list(max_refits = 2.5), list(tolerance = 0),
              list(tolerance = NA_real_), list(limits = 0.05), list(limits = c(1, 0.5)),
              list(limits = c(0, 1)))
  for (args in bad) {
    expect_error(do.call(opal_tune_sigma_r, c(list(fit), args)),
                 class = "opal_tune_sigma_r_argument")
  }
  expect_error(opal_tune_sigma_r(fit, "laplace"), class = "opal_fn_option")
  expect_error(opal_tune_sigma_r(fit, check_args = list(nothing = 1)),
               "^opal_tune_sigma_r", class = "opal_bias_adjust_argument")
  # Those of opal_fit(), for both functions that refit, before the first refit.
  local_mocked_bindings(.opal_bias_refit = function(...) stop("a refit"))
  bad <- list(list(iter_max = 100), list(n_passes = 0), list(newton_steps = -1),
              list(control = 3), list(verbose = "a"), list(data = list()), list(3))
  for (args in bad) {
    expect_error(do.call(opal_bias_adjust, c(list(fit, "values", 1L, 1e-3), args)),
                 "^opal_bias_adjust", class = "opal_bias_adjust_argument")
    expect_error(do.call(opal_tune_sigma_r, c(list(fit, "ss3", NULL, 40L, 1e-3, c(0.05, 3)), args)),
                 "^opal_tune_sigma_r", class = "opal_bias_adjust_argument")
  }
})

test_that("phase plans without sigma_r keep their other phases", {
  parameters <- list(log_sigma_r = 0, rdev_y = c(0, 0, 0), log_B0 = 0)
  map <- list(log_sigma_r = factor(NA))
  drop <- function(phases) .opal_sigma_phases(phases, parameters, map)
  expect_null(drop(NULL))
  expect_null(drop(list(log_sigma_r = 2)))
  expect_identical(drop(list(rdev_y = c(NA, 2, 2))), list(rdev_y = c(NA, 2, 2)))
  expect_identical(drop(list(log_sigma_r = 2, rdev_y = c(NA, 3, 4))), list(rdev_y = c(NA, 2, 3)))
  expect_identical(
    drop(list(list(log_sigma_r = FALSE, rdev_y = c(FALSE, FALSE)), list(log_sigma_r = FALSE), list())),
    list(list(rdev_y = c(FALSE, FALSE)), list()))
  # sigma_r was alone in the first phase: the others move up.
  expect_identical(drop(list(log_sigma_r = 1, log_B0 = 2, rdev_y = c(3, 3, 3))),
                   list(log_B0 = 1, rdev_y = c(2, 2, 2)))
  fixed <- list(log_B0 = FALSE, rdev_y = c(FALSE, FALSE, FALSE))
  expect_identical(drop(list(fixed, fixed["rdev_y"], list())), list(fixed["rdev_y"], list()))
  for (phases in list(list(log_sigma_r = 1, log_B0 = 2, rdev_y = c(3, 3, 3)),
                      list(fixed, fixed["rdev_y"], list()))) {
    expect_length(.opal_phase_sets(drop(phases), parameters, map), 2)
  }
})
