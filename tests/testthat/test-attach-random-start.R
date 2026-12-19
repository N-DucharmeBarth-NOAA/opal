test_that("the attach starts from the configured random effects and retries from the given modes only after an error", {
  inputs <- opaka_inputs()
  parameters <- inputs$parameters
  parameters$rdev_y[] <- 0
  map <- inputs$map
  map$log_sigma_r <- NULL
  x <- suppressMessages(opal_build(opal_obj(inputs$data, parameters, map,
                                            random = "rdev_y")))
  object <- opal_rtmb(x, fresh = TRUE)
  random <- object$env$random
  expect_length(random, length(parameters$rdev_y))
  opt <- list(par = object$par, objective = as.numeric(object$fn(object$par)),
              convergence = 0L)
  modes <- seq_along(random) / 100

  # The attach starts from the configured random effects; only if that fails
  # does it retry from `random_start`.
  starts <- list()
  testthat::local_mocked_bindings(
    opal_fit = function(data, obj, opt, ...) {
      starts[[length(starts) + 1L]] <<- unname(obj$env$last.par.best[obj$env$random])
      stop("non-finite objective (mock)")
    },
    .package = "opal"
  )
  expect_message(
    expect_error(opal:::.opal_attach_fit(x, opt, check = FALSE,
                                         random_start = modes),
                 "failed from the configured random effects.*again from the fitted"),
    "Retrying from the fitted random effects")
  expect_length(starts, 2L)
  expect_equal(starts[[1]], rep(0, length(random)))
  expect_equal(starts[[2]], modes)
  # no retry without a start (the public function); a wrong-length start errors
  # from the retry, after the first attempt failed
  starts <- list()
  expect_error(opal_attach_fit(x, opt, check = FALSE), "mock")
  expect_length(starts, 1L)
  expect_error(suppressMessages(opal:::.opal_attach_fit(
    x, opt, check = FALSE, random_start = modes[-1])), "length")
})

test_that("a successful attach does not depend on the start offered for a retry", {
  inputs <- opaka_inputs()
  parameters <- inputs$parameters
  parameters$rdev_y[] <- 0
  map <- inputs$map
  map$log_sigma_r <- NULL
  x <- suppressMessages(opal_build(opal_obj(inputs$data, parameters, map,
                                            random = "rdev_y")))
  object <- opal_rtmb(x, fresh = TRUE)
  opt <- list(par = object$par, objective = as.numeric(object$fn(object$par)),
              convergence = 0L)
  plain <- suppressWarnings(opal_attach_fit(x, opt, check = FALSE))
  offered <- suppressWarnings(opal:::.opal_attach_fit(
    x, opt, check = FALSE,
    random_start = rep(5, length(object$env$random))))
  expect_identical(offered$fit$last_par_best, plain$fit$last_par_best)
})

test_that("opal_fit() retries a failed final attach from the fitted modes and records it", {
  x <- small_opal_object(TRUE)
  plain <- suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L))
  expect_null(plain$fit$diagnostics$optimisation$attach)

  original <- opal::opal_fit
  calls <- list()
  testthat::local_mocked_bindings(
    opal_fit = function(...) {
      args <- list(...)
      if (is.null(args$obj)) return(original(...))   # the outer, object-level call
      calls[[length(calls) + 1L]] <<- unname(args$obj$env$last.par.best[args$obj$env$random])
      if (length(calls) == 1L) stop("first attach fails (mock)")
      original(...)
    },
    .package = "opal"
  )
  expect_message(
    retried <- suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L)),
    "Retrying from the fitted random effects", class = "opal_fit_attach_retry")
  expect_length(calls, 2L)
  expect_equal(calls[[1]], rep(0, length(calls[[1]])))
  # the retry starts from the optimised runtime's modes, not from zero
  expect_true(any(calls[[2]] != 0))
  plain_modes <- unname(plain$fit$last_par_best[names(plain$fit$last_par_best) == "rdev_y"])
  expect_lt(max(abs(unname(calls[[2]]) - plain_modes)), 1e-6)
  expect_identical(retried$fit$opt, plain$fit$opt)
  # path-dependent after a retry, but only in the last digits
  expect_lt(max(abs(retried$fit$last_par_best - plain$fit$last_par_best)), 1e-6)
  expect_identical(retried$fit$diagnostics$optimisation$attach,
                   list(retried = TRUE, error = "first attach fails (mock)"))
})

test_that("an error while building the runtime is not retried", {
  x <- small_opal_object(TRUE)
  built <- 0L
  testthat::local_mocked_bindings(
    .opal_refit_runtime = function(...) {
      built <<- built + 1L
      stop("taping failed (mock)")
    },
    .package = "opal")
  opt <- list(par = c(log_B0 = 15), objective = 1, convergence = 0L)
  expect_error(opal:::.opal_attach_fit(x, opt, check = FALSE, random_start = 0),
               "taping failed \\(mock\\)")
  expect_identical(built, 1L)
})

test_that("opal_compare() shows a retried attach", {
  x <- small_opal_object(TRUE)
  plain <- suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L))
  original <- opal::opal_fit
  n <- 0L
  testthat::local_mocked_bindings(
    opal_fit = function(...) {
      args <- list(...)
      if (is.null(args$obj)) return(original(...))
      n <<- n + 1L
      if (n == 1L) stop("first attach fails (mock)")
      original(...)
    },
    .package = "opal")
  retried <- suppressMessages(suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L)))
  d <- opal_compare(plain = plain, retried = retried, what = "diagnostics")
  expect_identical(d$attach_retried, c(FALSE, TRUE))
})

test_that("the stored retry record keeps only the first line of the error", {
  x <- small_opal_object(TRUE)
  original <- opal::opal_fit
  n <- 0L
  testthat::local_mocked_bindings(
    opal_fit = function(...) {
      args <- list(...)
      if (is.null(args$obj)) return(original(...))
      n <<- n + 1L
      if (n == 1L) stop("first line\nsecond line (BLAS note)")
      original(...)
    },
    .package = "opal")
  retried <- suppressMessages(suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L)))
  expect_identical(retried$fit$diagnostics$optimisation$attach,
                   list(retried = TRUE, error = "first line"))
})
