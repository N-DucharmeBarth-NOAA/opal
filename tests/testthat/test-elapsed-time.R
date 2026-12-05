# Issue #182: elapsed time per pass and in total.

test_that("opal_fit() stores one elapsed time per pass and a total", {
  fitted <- opal_fit(small_opal_object(), n_passes = 3L, check = FALSE)
  record <- fitted$fit$diagnostics$optimisation
  elapsed <- record$elapsed
  expect_identical(names(elapsed), c("build", "passes", "total"))
  expect_true(is.finite(elapsed$build) && elapsed$build >= 0)
  expect_type(elapsed$passes, "double")
  expect_length(elapsed$passes, 3L)
  expect_true(all(is.finite(elapsed$passes) & elapsed$passes >= 0))
  expect_true(is.finite(elapsed$total))
  expect_gte(elapsed$total + 0.01, elapsed$build + sum(elapsed$passes))
  expect_null(record$newton)
})

test_that("the Newton polish has its own elapsed time, included in the total", {
  fitted <- opal_fit(small_opal_object(), n_passes = 1L, newton_steps = 2L,
                     check = FALSE)
  record <- fitted$fit$diagnostics$optimisation
  newton <- record$newton$elapsed
  expect_length(newton, 1L)
  expect_true(is.finite(newton) && newton >= 0)
  # Each time is a difference of proc.time() readings (1 ms resolution).
  expect_gte(record$elapsed$total + 0.01,
             record$elapsed$build + sum(record$elapsed$passes) + newton)
})

test_that("elapsed times do not change the fit or its identity", {
  x <- small_opal_object()
  a <- opal_fit(x, check = FALSE)
  b <- opal_fit(x, check = FALSE)
  expect_identical(a$fit$opt, b$fit$opt)
  expect_identical(a$identity, b$identity)
})
