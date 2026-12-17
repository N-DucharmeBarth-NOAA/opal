# Failure paths that diagnose a faulty BLAS library (#284); the start check's
# own test is in test-random-effect-validation.R (#274).

test_that("the CI script and .opal_blas_faulty() make the same checks (#284)", {
  script <- testthat::test_path("..", "..", ".github", "scripts", "check-blas.R")
  skip_if_not(file.exists(script), ".github/scripts/check-blas.R is not available")
  env <- new.env()
  sys.source(script, envir = env)
  kinds <- c(gemm = "matrix product", syrk = "cross product", chol = "Cholesky factorisation")
  in_opal <- function(faults) {
    vapply(strsplit(faults, " n="), function(p) {
      paste0(kinds[[p[1]]], " (n = ", p[2], ")")
    }, character(1))
  }
  # Runs both checks on the same results function; returns the faults of each
  # and the matrices each passed to it.
  run <- function(results) {
    seen <- list(script = list(), opal = list())
    record <- function(who) function(a, b) {
      seen[[who]][[length(seen[[who]]) + 1L]] <<- list(a = a, b = b)
      results(a, b)
    }
    from_script <- env$blas_faults(record("script"))
    local_mocked_bindings(.opal_blas_results = record("opal"), .package = "opal")
    list(script = from_script, opal = opal:::.opal_blas_faulty(), seen = seen)
  }
  true <- function(a, b) {
    s <- crossprod(a) + diag(ncol(a))
    list(ab = a %*% b, s = s, r = chol(s))
  }
  # Matrices and sizes: the same inputs reach the results function.
  healthy <- run(true)
  expect_identical(healthy$script, character())
  expect_identical(healthy$opal, character())
  expect_length(healthy$seen$script, 2L)
  expect_identical(healthy$seen$script, healthy$seen$opal)
  # Tolerances: an error of half and twice each tolerance (relative to the
  # largest reference element, which the true results equal to rounding) is
  # found by both or neither.
  perturb <- function(what, factor) function(a, b) {
    out <- true(a, b)
    tol <- 1e-8 * max(abs(out[[if (what == "ab") "ab" else "s"]]))
    if (what == "r") {
      r11 <- out$r[1, 1]
      out$r[1, 1] <- sqrt(r11^2 + factor * tol)
    } else {
      out[[what]][1, 1] <- out[[what]][1, 1] + factor * tol
    }
    out
  }
  for (what in c("ab", "s", "r")) {
    half <- run(perturb(what, 0.5))
    expect_identical(half$script, character(), info = what)
    expect_identical(half$opal, character(), info = what)
    double <- run(perturb(what, 2))
    expect_length(double$script, 2L)
    expect_identical(in_opal(double$script), double$opal, info = what)
  }
  # Failure handling: NA, a missing Cholesky factor.
  na <- run(function(a, b) { out <- true(a, b); out$s[1, 1] <- NA; out })
  expect_length(na$script, 2L)
  expect_identical(in_opal(na$script), na$opal)
  none <- run(function(a, b) { out <- true(a, b); out$r <- NULL; out })
  expect_length(none$script, 2L)
  expect_identical(in_opal(none$script), none$opal)
  # The results themselves: equal on this machine's BLAS, and both turn a
  # failing chol() into NULL.
  a <- matrix(sin(seq_len(16) * 0.7), 4)
  b <- matrix(cos(seq_len(16) * 0.5), 4)
  expect_identical(env$blas_results(a, b), opal:::.opal_blas_results(a, b))
  env$chol <- function(...) stop("mocked chol() failure")
  local_mocked_bindings(.opal_chol = function(...) stop("mocked chol() failure"),
                        .package = "opal")
  expect_null(env$blas_results(a, b)$r)
  expect_null(opal:::.opal_blas_results(a, b)$r)
})

test_that("the advice names the faults, the library and the remedy (#284)", {
  advice <- opal:::.opal_blas_advice("matrix product (n = 40)", "the inversion fail")
  expect_match(advice, "^The BLAS library gives wrong results on this machine \\(matrix product \\(n = 40\\)(; .*)?\\), which makes the inversion fail\\. With OpenBLAS, set the environment variable OPENBLAS_CORETYPE \\(e\\.g\\. to Haswell\\) before starting R, or use another BLAS library\\.$")
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  expect_identical(opal:::.opal_blas_note("x"), "")
  # A check that fails is unknown, not healthy, and adds no advice.
  local_mocked_bindings(.opal_blas_faulty = function() stop("broke"), .package = "opal")
  expect_identical(opal:::.opal_blas_check(), NA_character_)
  expect_identical(opal:::.opal_blas_note("x"), "")
})

test_that("a Hessian that is not invertible names a faulty BLAS (#284)", {
  singular <- list(par = c(a = 1, b = 2), he = function(...) matrix(0, 2, 2),
                   env = new.env())
  fn <- function() get_cor_pairs(singular, h = matrix(0, 2, 2), include = "all")
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  expect_error(fn(), "Hessian is singular and cannot be inverted\\. Run check_estimability\\(\\) to diagnose non-estimable parameters\\.$")
  local_mocked_bindings(.opal_blas_faulty = function() "matrix product (n = 40)",
                        .package = "opal")
  expect_error(fn(), "check_estimability\\(\\) to diagnose non-estimable parameters\\.\nThe BLAS library gives wrong results.*makes the inversion fail")
})

test_that("the MVN projection's inversion error names a faulty BLAS (#284)", {
  x <- opal_fit(small_opal_object())
  obj <- opal_rtmb(x, fresh = TRUE)
  obj$he <- function() matrix(0, 1, 1)
  n <- 2L
  run <- function() project_dynamics(data = x$data, object = obj, n_proj = 2L, n_iter = n,
                                     rdev_y = matrix(0, n, 2),
                                     sel_fya = project_selectivity(x, n_proj = 2, n_iter = n),
                                     catch_ysf = array(0, c(2, 1, 2)))
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  expect_error(run(), "Hessian is singular.*parameters\\.$")
  local_mocked_bindings(.opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  expect_error(run(), "Hessian is singular.*\nThe BLAS library gives wrong results.*Cholesky factorisation \\(n = 40\\).*makes the inversion fail")
})

test_that("a non-finite objective at attach names a faulty BLAS (#284)", {
  x <- opal_fit(small_opal_object(TRUE), check = FALSE)
  object <- opal_rtmb(x, fresh = TRUE)
  object$fn <- function(...) NaN
  attach <- function() opal_fit(data = x$data, obj = object, opt = x$fit$opt, bounds = x$bounds)
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  err <- expect_error(attach(), "this usually means the inner optimisation failed there\\.$")
  local_mocked_bindings(.opal_blas_faulty = function() "matrix product (n = 40)",
                        .package = "opal")
  expect_error(attach(), "failed there\\.\nThe BLAS library gives wrong results.*makes the inner optimisation fail\\. With OpenBLAS")
})

test_that("opal_check() probes the BLAS library only when the Hessian test fails (#284)", {
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  calls <- 0L
  local_mocked_bindings(.opal_blas_faulty = function() {
    calls <<- calls + 1L
    "Cholesky factorisation (n = 40)"
  }, .package = "opal")
  # A healthy Hessian: no probe, no entry.
  checked <- suppressWarnings(opal_check(x))
  expect_identical(calls, 0L)
  expect_false("blas" %in% names(checked$validation$fit$metrics))
  # A Hessian that fails the test: probed once, recorded and named in the warning.
  local_mocked_bindings(.opal_hessian_pd = function(hessian) list(positive = FALSE, method = "none"),
                        .package = "opal")
  expect_warning(checked <- opal_check(x),
                 "The fit check failed; results are retained\\.\nThe BLAS library gives wrong results.*makes the Hessian test fail")
  expect_identical(calls, 1L)
  expect_identical(checked$validation$fit$metrics$blas, "Cholesky factorisation (n = 40)")
  # A probe that fails is recorded as unknown, and the warning says so.
  local_mocked_bindings(.opal_blas_faulty = function() stop("broke"), .package = "opal")
  expect_warning(checked <- opal_check(x), "The BLAS check itself failed")
  expect_identical(checked$validation$fit$metrics$blas, NA_character_)
  # A healthy BLAS library is recorded as such, without advice.
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  w <- testthat::capture_warnings(checked <- opal_check(x))
  expect_identical(checked$validation$fit$metrics$blas, character())
  expect_false(any(grepl("BLAS", w)))
})

test_that("a Newton polish that stops on a Hessian that is not positive definite names a faulty BLAS (#284)", {
  quadratic <- function(hessian) list(
    fn = function(p) 0.5 * sum(p * (hessian %*% p)), gr = function(p) drop(hessian %*% p),
    he = function(p) hessian, env = list(random = NULL))
  indefinite <- quadratic(diag(c(1, -1)))
  opt <- list(par = c(a = 1, b = 1), objective = 0, message = "", iterations = 1L)
  polish <- function() opal:::.opal_optimise_polish(indefinite, opt, list(lower = c(-5, -5),
                                                                          upper = c(5, 5)), 2L, verbose = 1L)
  local_mocked_bindings(.opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  expect_message(polish(), "opal_fit: The BLAS library gives wrong results.*makes the Hessian test fail")
  # Silent runs do not probe.
  expect_no_message(opal:::.opal_optimise_polish(indefinite, opt, list(lower = c(-5, -5),
                                                                       upper = c(5, 5)), 2L, verbose = 0L))
})

test_that("a factorisation error in the Hessian test fails the check and is probed (#284)", {
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  local_mocked_bindings(.opal_hessian_pd = function(hessian) stop("mocked LAPACK failure"),
                        .opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  expect_warning(checked <- opal_check(x),
                 "The fit check failed; results are retained\\. The Hessian test failed: mocked LAPACK failure\nThe BLAS library gives wrong results")
  record <- checked$validation$fit
  expect_false(record$passes)
  expect_null(record$error)
  expect_false(record$metrics$positive_hessian)
  expect_identical(record$metrics$blas, "Cholesky factorisation (n = 40)")
  expect_identical(record$metrics$hessian_error, "mocked LAPACK failure")
})

test_that("faults found from an estimability error are warned about when the check passes (#284)", {
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  local_mocked_bindings(check_estimability = function(...) stop("mocked dpotrf failure"),
                        .opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  expect_warning(checked <- opal_check(x),
                 "The BLAS library gives wrong results.*makes the estimability check fail")
  expect_true(checked$validation$fit$passes)
  expect_identical(checked$validation$fit$metrics$blas, "Cholesky factorisation (n = 40)")
  # A healthy library: no warning.
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  expect_no_warning(opal_check(x))
})

test_that("BLAS advice names the test that failed (#328)", {
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  local_mocked_bindings(check_estimability = function(...) stop("mocked dpotrf failure"),
                        .opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  # The Hessian test passes but another criterion fails: the estimability check.
  w <- testthat::capture_warnings(checked <- opal_check(x, gradient_tolerance = 1e-14))
  record <- checked$validation$fit
  expect_false(record$passes)
  expect_true(record$metrics$positive_hessian)
  failed <- grep("The fit check failed", w, value = TRUE)
  expect_match(failed, "makes the estimability check fail", fixed = TRUE)
  expect_false(grepl("makes the Hessian test fail", failed, fixed = TRUE))
})

test_that("a fit check that catches an evaluation error has the status check failed (#328)", {
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  local_mocked_bindings(.opal_kkt_held = function(...) stop("mocked gradient failure"),
                        .package = "opal")
  expect_warning(checked <- opal_check(x), "mocked gradient failure")
  record <- checked$validation$fit
  expect_identical(record$error, "mocked gradient failure")
  expect_identical(record$metrics$status, "check failed")
})

test_that("an errored MCMC check keeps its metrics empty; only a fit check reads check failed (#328)", {
  skip_if_not_installed("posterior")
  x <- opal_fit(small_opal_object(FALSE), check = FALSE)
  sampled <- opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE)
  local_mocked_bindings(.opal_check_draws = function(...) stop("mocked draws failure"),
                        .package = "opal")
  expect_warning(failed <- opal_check(sampled, scope = "mcmc"), "The mcmc check failed")
  record <- failed$validation$mcmc
  expect_false(record$passes)
  expect_identical(record$error, "mocked draws failure")
  expect_identical(record$metrics, list())
})
