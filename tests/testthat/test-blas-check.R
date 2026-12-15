# Failure paths that diagnose a faulty BLAS library (#284); the start check's
# own test is in test-random-effect-validation.R (#274).

test_that("the CI script and .opal_blas_faulty() make the same checks (#284)", {
  script <- testthat::test_path("..", "..", ".github", "scripts", "check-blas.R")
  skip_if_not(file.exists(script), ".github/scripts/check-blas.R is not available")
  env <- new.env()
  sys.source(script, envir = env)
  compare <- function(results) {
    local_mocked_bindings(.opal_blas_results = results, .package = "opal")
    from_script <- env$blas_faults(results)
    kinds <- c(gemm = "matrix product", syrk = "cross product", chol = "Cholesky factorisation")
    expected <- vapply(strsplit(from_script, " n="), function(p) {
      paste0(kinds[[p[1]]], " (n = ", p[2], ")")
    }, character(1))
    expect_identical(opal:::.opal_blas_faulty(), expected)
    from_script
  }
  true <- function(a, b) {
    s <- crossprod(a) + diag(ncol(a))
    list(ab = a %*% b, s = s, r = chol(s))
  }
  expect_identical(compare(true), character())
  # An error above the tolerance is a fault in both, one below is not.
  expect_length(compare(function(a, b) {
    out <- true(a, b); out$ab[1, 1] <- out$ab[1, 1] + 1e-5; out
  }), 2L)
  expect_identical(compare(function(a, b) {
    out <- true(a, b); out$ab[1, 1] <- out$ab[1, 1] + 1e-12; out
  }), character())
  expect_length(compare(function(a, b) {
    out <- true(a, b); out$s[1, 1] <- NA; out
  }), 2L)
  expect_length(compare(function(a, b) {
    out <- true(a, b); out$r <- NULL; out
  }), 2L)
})

test_that("the advice names the faults, the library and the remedy (#284)", {
  advice <- opal:::.opal_blas_advice("matrix product (n = 40)", "the inversion fail")
  expect_match(advice, "^The BLAS library gives wrong results on this machine \\(matrix product \\(n = 40\\)(; .*)?\\), which makes the inversion fail\\. With OpenBLAS, set the environment variable OPENBLAS_CORETYPE \\(e\\.g\\. to Haswell\\) before starting R, or use another BLAS library\\.$")
  local_mocked_bindings(.opal_blas_faulty = function() character(), .package = "opal")
  expect_identical(opal:::.opal_blas_note("x"), "")
  local_mocked_bindings(.opal_blas_faulty = function() stop("broke"), .package = "opal")
  expect_identical(opal:::.opal_blas_note("x"), "")
})

test_that("the check runs once per memo (#284)", {
  calls <- 0L
  local_mocked_bindings(.opal_blas_faulty = function() { calls <<- calls + 1L; "chol" },
                        .package = "opal")
  memo <- new.env()
  opal:::.opal_blas_check(memo); opal:::.opal_blas_check(memo)
  opal:::.opal_blas_note("x", memo)
  expect_identical(calls, 1L)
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
