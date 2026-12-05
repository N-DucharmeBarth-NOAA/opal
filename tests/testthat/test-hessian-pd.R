# chol() with an eigen() fallback for positive definiteness (OpenBLAS 0.3.20
# "Cooperlake" kernels make chol() fail on positive-definite Hessians).

failing_chol <- function(x) stop("mocked chol() failure")

pd_matrix <- function(n = 5L, seed = 1L) {
  set.seed(seed)
  a <- matrix(stats::rnorm(n * n), n)
  crossprod(a) + diag(n)
}

test_that("a positive-definite Hessian is decided by chol() when it succeeds", {
  h <- pd_matrix()
  pd <- opal:::.opal_hessian_pd(h)
  expect_true(pd$positive)
  expect_identical(pd$method, "chol")
  expect_identical(pd$factor, chol(h))
  expect_null(pd$eigen)
})

test_that("eigen() confirms positive definiteness when chol() fails", {
  local_mocked_bindings(.opal_chol = failing_chol)
  h <- pd_matrix()
  pd <- opal:::.opal_hessian_pd(h)
  expect_true(pd$positive)
  expect_identical(pd$method, "eigen")
  expect_equal(pd$eigen$values, eigen(h, symmetric = TRUE)$values)

  # A slightly asymmetric (numerical) Hessian is judged on its symmetric part.
  asym <- h
  asym[1L, 2L] <- asym[1L, 2L] + 1e-6
  expect_true(opal:::.opal_hessian_pd(asym)$positive)

  # Badly conditioned but positive definite (condition 1e12) is accepted.
  expect_true(opal:::.opal_hessian_pd(diag(c(1e6, 1, 1e-6)))$positive)
})

test_that("indefinite, singular and non-finite Hessians are rejected on both paths", {
  indefinite <- diag(c(2, 1, -1e-3))
  v <- c(1, 2, 3)
  singular <- tcrossprod(v) + tcrossprod(c(0, 1, -1))   # rank 2
  # Positive, but below n * eps * max|eigenvalue|: chol() (unchanged) accepts
  # it; the eigen() fallback cannot tell it from singular and rejects it.
  near_singular <- diag(c(1, 1, 1e-18))
  nonfinite <- diag(3)
  nonfinite[2L, 2L] <- NaN
  check <- function() {
    for (h in list(indefinite, singular, nonfinite,
                   matrix(numeric(), 0L, 0L))) {
      expect_false(opal:::.opal_hessian_pd(h)$positive)
    }
  }
  check()
  expect_true(opal:::.opal_hessian_pd(near_singular)$positive)
  local_mocked_bindings(.opal_chol = failing_chol)
  check()
  expect_false(opal:::.opal_hessian_pd(near_singular)$positive)
  expect_identical(opal:::.opal_hessian_pd(nonfinite)$method, "none")
  expect_identical(opal:::.opal_hessian_pd(singular)$method, "eigen")
})

test_that("the eigen() solve matches the chol() solve", {
  h <- pd_matrix(6L, seed = 2L)
  b <- seq(-2, 3, length.out = 6L)
  by_chol <- opal:::.opal_hessian_solve(opal:::.opal_hessian_pd(h), b)
  expect_equal(by_chol, solve(h, b))
  local_mocked_bindings(.opal_chol = failing_chol)
  pd <- opal:::.opal_hessian_pd(h)
  expect_identical(pd$method, "eigen")
  expect_equal(opal:::.opal_hessian_solve(pd, b), by_chol, tolerance = 1e-10)
})

quadratic <- function(hessian, centre) {
  list(fn = function(p) 0.5 * drop(crossprod(p - centre, hessian %*% (p - centre))),
       gr = function(p) drop(hessian %*% (p - centre)),
       he = function(p) hessian, env = list(random = NULL))
}

test_that("the Newton polish steps through the eigen() path when chol() fails", {
  obj <- quadratic(matrix(c(4, 1, 1, 3), 2), c(a = 1, b = -2))
  by_chol <- opal:::.opal_newton_polish(obj, c(a = 0, b = 0))
  local_mocked_bindings(.opal_chol = failing_chol)
  by_eigen <- opal:::.opal_newton_polish(obj, c(a = 0, b = 0))
  expect_identical(by_eigen$stopped, "target")
  expect_identical(by_eigen$steps, by_chol$steps)
  expect_equal(by_eigen$par, by_chol$par, tolerance = 1e-12)
  expect_equal(by_eigen$par, c(a = 1, b = -2))

  # Still stops on a genuinely indefinite Hessian.
  indefinite <- quadratic(diag(c(1, -1)), c(a = 0, b = 0))
  out <- opal:::.opal_newton_polish(indefinite, c(a = 1, b = 1))
  expect_identical(out$stopped, "not_pd")
  expect_identical(out$par, c(a = 1, b = 1))
})

test_that("opal_check() reports a positive-definite Hessian when chol() fails", {
  fitted <- opal_fit(small_opal_object(), check = FALSE)
  healthy <- opal_check(fitted)
  expect_true(healthy$validation$fit$metrics$positive_hessian)
  local_mocked_bindings(.opal_chol = failing_chol)
  mocked <- opal_check(fitted)
  expect_true(mocked$validation$fit$metrics$positive_hessian)
  expect_identical(mocked$validation$fit$passes, healthy$validation$fit$passes)
})

test_that("the bundled Opakapaka fit passes the check and polishes when chol() fails", {
  skip_on_cran()
  # The Hessian that chol() rejected on OpenBLAS 0.3.20's Cooperlake kernels
  # (smallest eigenvalue 3.2, largest 3.7e4).
  fit <- suppressWarnings(opal_read(
    system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")
  ))
  local_mocked_bindings(.opal_chol = failing_chol)
  checked <- opal_check(fit, scope = "fit")
  expect_true(checked$validation$fit$metrics$positive_hessian)
  expect_true(checked$validation$fit$passes)

  inputs <- opaka_inputs()
  obj <- opaka_obj(inputs)
  opt <- suppressWarnings(fit_quickstart(obj, inputs$parameters))
  bounds <- get_bounds(obj, inputs$parameters)
  out <- opal:::.opal_newton_polish(obj, opt$par, bounds$lower, bounds$upper)
  expect_identical(out$stopped, "target")
  expect_lt(out$max_gradient_after, 1e-6)
  expect_lte(out$objective_after, opt$objective + 1e-10)
})
