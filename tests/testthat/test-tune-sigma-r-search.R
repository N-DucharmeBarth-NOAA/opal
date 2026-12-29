# The search of opal_tune_sigma_r() (#377) without a model: `change(value)` stands
# for the refits, with value = log(sigma_r).

search <- function(change, value = log(0.6), b_change = 0, n = 100, tolerance = 1e-3,
                   max_refits = 40, limits = log(c(0.05, 3))) {
  k <- 0
  .opal_sigma_search(function(value, state) {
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
  # The approximate standard error 1 / sqrt(2 n rate): 1.4 and 0.7 of n = 100.
  expect_identical(search(function(v) 0.0025 * (log(0.3) - v))$outcome, "uninformed")
  expect_identical(search(function(v) 0.01 * (log(0.3) - v))$outcome, "settled")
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
  for (sides in list(c(-1, -1), c(1, 1), c(-1, 1))) {
    k <- 0
    found <- search(function(v) {
      k <<- k + 1
      if (k <= 3) 0.5 * (log(0.3) - v) else 0.03 * sides[if (v < log(0.3)) 1 else 2]
    })
    expect_true(found$outcome %in% none)
  }
  k <- 0
  found <- .opal_sigma_search(function(value, state) {
    k <<- k + 1
    if (k > 3) return(list(failed = "no Hessian"))
    list(change = 0.5 * (log(0.3) - value), b_change = 0, n = 100, state = k)
  }, log(0.6), NULL, log(c(0.05, 3)), 1e-3, 40)
  expect_identical(found$outcome, "failed")
  expect_match(found$reason, "to test the answer near it, failed: no Hessian")
  expect_identical(found$state, 3)
})

test_that("both refits beside an answer have to point back to it", {
  held <- function(below, above) {
    .opal_sigma_probe(function(value, state) {
      list(change = if (value < 0) below else above, b_change = 0, state = NULL)
    }, value = 0, NULL, n = 100, step = 0.05, tolerance = 1e-3)$held
  }
  expect_true(held(0.02, -0.02))
  expect_false(held(0.04, 0.01))
  expect_false(held(-0.01, -0.04))
  expect_false(held(-0.02, 0.02))
  # The approximate standard error of log(sigma_r) is 1.1 here.
  expect_false(held(2e-4, -2e-4))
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
  lagged <- function(rate, tolerance = 1e-3) {
    .opal_sigma_search(function(value, state) {
      list(change = rate * (log(0.4) - value) - 0.01 * (value - state),
           b_change = 0.75 * abs(value - state), n = 100, state = state + 0.75 * (value - state))
    }, log(0.6), log(0.6), log(c(0.05, 3)), tolerance, 60)
  }
  for (rate in c(0.2, 0.02, 0.006)) {
    found <- lagged(rate)
    expect_identical(found$outcome, "settled")
    expect_lt(abs(found$value - log(0.4)), 2e-3)
    slope <- diff(log(found$probe$implied / found$probe$sigma_r)) / diff(log(found$probe$sigma_r))
    expect_equal(slope, -rate, tolerance = 0.15)
    expect_gte(found$n_refits, nrow(found$path) + 4L)
  }
  expect_identical(lagged(0.004)$outcome, "uninformed")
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
                 "sigma_r` = 0.2, but the refit at 0.7", class = "opal_tune_sigma_r_several")
  expect_false(.opal_sigma_warn_several(one, "f", "ss3"))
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
})

test_that("phase plans without sigma_r keep their other phases", {
  drop <- .opal_sigma_phases
  expect_null(drop(NULL))
  expect_null(drop(list(log_sigma_r = 2)))
  expect_identical(drop(list(rdev_y = c(NA, 2, 2))), list(rdev_y = c(NA, 2, 2)))
  expect_identical(drop(list(log_sigma_r = 2, rdev_y = c(NA, 3, 4))), list(rdev_y = c(NA, 2, 3)))
  expect_identical(
    drop(list(list(log_sigma_r = FALSE, rdev_y = c(FALSE, FALSE)), list(log_sigma_r = FALSE), list())),
    list(list(rdev_y = c(FALSE, FALSE)), list()))
})
