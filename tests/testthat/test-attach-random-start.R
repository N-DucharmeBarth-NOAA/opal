# opal_fit()'s final attach retries from the fitted random effects (#350).
# The mocks replace the check of the fitted point, which the attach of both engines calls.
# Everything here uses the small two-year model (`small_opal_object(TRUE)`), so
# the file runs in seconds.

# The error opal_fit() raises when the attach evaluation fails at `opt$par`.
attach_eval_error <- function(text) {
  stop(opal:::.opal_condition("attach_eval_error", text, "error"))
}

small_attach_inputs <- function() {
  x <- suppressMessages(opal_build(small_opal_object(TRUE)))
  object <- opal_rtmb(x, fresh = TRUE)
  list(x = x, random = object$env$random,
       opt = list(par = object$par, objective = as.numeric(object$fn(object$par)),
                  convergence = 0L))
}

test_that("the attach starts from the configured random effects and retries from the given modes only after an evaluation error", {
  s <- small_attach_inputs()
  modes <- seq_along(s$random) / 100

  # The attach starts from the configured random effects; only if its
  # evaluation fails does it retry from `random_start`.
  starts <- list()
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) {
      starts[[length(starts) + 1L]] <<- unname(obj$env$last.par.best[obj$env$random])
      attach_eval_error("non-finite objective (mock)")
    },
    .package = "opal"
  )
  expect_message(
    failed <- expect_error(opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                                                   random_start = modes),
                           "failed from the configured random effects.*again from the fitted",
                           class = "opal_fit_attach_failed"),
    "Retrying from the fitted random effects")
  # Classed like the other conditions; the text is that of the unclassed error.
  expect_s3_class(failed, "opal_condition")
  expect_identical(conditionMessage(failed), paste0(
    "The final attach failed from the configured random effects (non-finite ",
    "objective (mock)) and again from the fitted random effects (the second ",
    "attach evaluation): non-finite objective (mock)"))
  expect_null(conditionCall(failed))
  expect_length(starts, 2L)
  expect_equal(starts[[1]], rep(0, length(s$random)))
  expect_equal(starts[[2]], modes)

  # no retry without a start (the public function)
  starts <- list()
  expect_error(opal_attach_fit(s$x, s$opt, check = FALSE), "mock")
  expect_length(starts, 1L)

  # a bad start is an error before the first attempt, even if that would succeed
  starts <- list()
  expect_error(opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                                       random_start = modes[-1]), "length")
  expect_error(opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                                       random_start = c(NA, modes[-1])), "finite")
  expect_length(starts, 0L)
})

test_that("only a failed attach evaluation is retried, not an input error", {
  s <- small_attach_inputs()
  starts <- 0L
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) {
      starts <<- starts + 1L
      stop("`opt$objective` must be one finite numeric value.", call. = FALSE)
    },
    .package = "opal"
  )
  expect_silent(expect_error(
    opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                            random_start = rep(0.01, length(s$random))),
    "must be one finite numeric value"))
  expect_identical(starts, 1L)
})

test_that("an invalid optimiser result is not retried (real constructor)", {
  s <- small_attach_inputs()
  opt <- s$opt
  opt$objective <- Inf
  expect_silent(expect_error(
    opal:::.opal_attach_fit(s$x, opt, check = FALSE,
                            random_start = rep(0.01, length(s$random))),
    "finite numeric value"))
})

test_that("an objective that does not reproduce is an attach evaluation error", {
  s <- small_attach_inputs()
  opt <- s$opt
  opt$objective <- opt$objective + 1
  expect_error(
    opal_fit(data = s$x$data, obj = opal_rtmb(s$x, fresh = TRUE), opt = opt),
    "does not reproduce", class = "opal_attach_eval_error")
})

test_that("opal_fit()'s attach offers no retry start when the modes are not finite", {
  x <- suppressMessages(opal_build(small_opal_object(TRUE)))
  object <- opal_rtmb(x, fresh = TRUE)
  opt <- list(par = object$par, objective = as.numeric(object$fn(object$par)),
              convergence = 0L)
  object$gr(opt$par)
  offered <- list()
  testthat::local_mocked_bindings(
    .opal_attach_fit = function(x, ..., random_start = NULL) {
      offered <<- list(random_start)
      x
    },
    .package = "opal")
  attach_from <- function(value) {
    object$env$last.par.best[object$env$random] <- value
    # keep the gradient call from replacing the best point
    object$env$value.best <- -Inf
    opal:::.opal_optimise_attach(x, object, opt, control = list(),
                                 n_passes = 1L, passes = list(), newton = NULL,
                                 check = FALSE, check_args = list())
    offered[[1L]]
  }
  expect_equal(unname(attach_from(0.1)), rep(0.1, length(object$env$random)))
  expect_null(attach_from(NaN))
})

test_that("a successful attach does not depend on the start offered for a retry", {
  s <- small_attach_inputs()
  plain <- suppressWarnings(opal_attach_fit(s$x, s$opt, check = FALSE))
  offered <- suppressWarnings(opal:::.opal_attach_fit(
    s$x, s$opt, check = FALSE, random_start = rep(5, length(s$random))))
  expect_identical(offered$fit$last_par_best, plain$fit$last_par_best)
  expect_null(offered$fit$diagnostics$optimisation$attach)
})

test_that("opal_fit() retries a failed final attach from the fitted modes and records it", {
  x <- small_opal_object(TRUE)
  plain <- suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L))
  expect_null(plain$fit$diagnostics$optimisation$attach)

  original <- opal:::.opal_check_fit_point
  calls <- list()
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) {
      calls[[length(calls) + 1L]] <<- unname(obj$env$last.par.best[obj$env$random])
      if (length(calls) == 1L) attach_eval_error("first attach fails (mock)")
      original(obj, opt, bounds)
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

  # opal_compare() shows it
  d <- opal_compare(plain = plain, retried = retried, what = "diagnostics")
  expect_identical(d$attach_retried, c(FALSE, TRUE))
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

test_that("the retry message and the stored record keep only the first line of the error", {
  s <- small_attach_inputs()
  n <- 0L
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) {
      n <<- n + 1L
      if (n == 1L) attach_eval_error("first line\nsecond line (BLAS note)")
      stop("second attempt fails\nand again")
    },
    .package = "opal")
  messages <- character()
  expect_error(withCallingHandlers(
    opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                            random_start = rep(0.01, length(s$random))),
    opal_fit_attach_retry = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }), "(first line).*again from the fitted")
  expect_false(any(grepl("BLAS", messages)))
  expect_match(messages, "first line Retrying")
})

test_that("the stored retry record keeps only the first line of the error", {
  x <- small_opal_object(TRUE)
  original <- opal:::.opal_check_fit_point
  n <- 0L
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) {
      n <<- n + 1L
      if (n == 1L) attach_eval_error("first line\nsecond line (BLAS note)")
      original(obj, opt, bounds)
    },
    .package = "opal")
  retried <- suppressMessages(suppressWarnings(opal_fit(x, check = FALSE, verbose = 0L)))
  expect_identical(retried$fit$diagnostics$optimisation$attach,
                   list(retried = TRUE, error = "first line"))
})

test_that("opal_compare() gives NA for fits without opal_fit()'s record and does not fail on odd records", {
  x <- opal_build(small_opal_object())
  rt <- opal_rtmb(x, fresh = TRUE)
  opt <- list(par = rt$par, objective = as.numeric(rt$fn(rt$par)), convergence = 0L)
  custom <- opal_attach_fit(x, opt, check = FALSE,
    diagnostics = list(optimisation = list(optimiser = "custom", elapsed = 12.5)))
  atomic_attach <- opal_attach_fit(x, opt, check = FALSE,
    diagnostics = list(optimisation = list(elapsed = 12.5, attach = "external")))
  atomic <- opal_attach_fit(x, opt, check = FALSE,
    diagnostics = list(optimisation = "custom"))
  bare <- opal_attach_fit(x, opt, check = FALSE)
  d <- opal_compare(custom = custom, atomic_attach = atomic_attach,
                    atomic = atomic, bare = bare, what = "diagnostics")
  expect_identical(d$attach_retried, rep(NA, 4L))
  # the default `what` (fit columns included) and the phase records too
  d <- opal_compare(custom = custom, atomic_attach = atomic_attach,
                    atomic = atomic, bare = bare)
  expect_identical(d$max_gradient, rep(NA_real_, 4L))
  expect_identical(nrow(opal_compare(custom = custom, atomic = atomic,
                                     what = "phases")), 2L)
  expect_identical(nrow(opal_phase_records(atomic)), 1L)
})

test_that("a retry starts every random.start expression from the given modes", {
  for (start_expression in list(expression(last.par.best[random]),
                                expression(last.par1[random]),
                                expression(last.par2[random]),
                                expression(par[random]))) {
    x <- suppressMessages(opal_build(opal_update(
      small_opal_object(TRUE), makeadfun_args = list(random.start = start_expression))))
    object <- opal_rtmb(x, fresh = TRUE)
    modes <- c(0.1, -0.2)[seq_along(object$env$random)]
    opal:::.opal_runtime_reset_random(object, modes)
    expect_equal(unname(eval(object$env$random.start, object$env)), modes,
                 info = deparse(start_expression))
    # without a start the configured random effects, as before
    object <- opal_rtmb(x, fresh = TRUE)
    opal:::.opal_runtime_reset_random(object)
    expect_equal(unname(eval(object$env$random.start, object$env)),
                 rep(0, length(modes)), info = deparse(start_expression))
  }
})

test_that("a genuinely failed fresh-start attach is retried end to end", {
  # The inner optimisation starts from NaN (a failing start) until the retry
  # message is seen; the retry then succeeds. Nothing is mocked: the failed
  # fresh start is a real non-finite Laplace evaluation at the optimum.
  plain <- suppressWarnings(opal_fit(small_opal_object(TRUE), check = FALSE, verbose = 0L))
  modes <- unname(plain$fit$last_par_best[names(plain$fit$last_par_best) == "rdev_y"])
  old <- options(opal.test.bad_start = FALSE, opal.test.need_modes = FALSE)
  on.exit(options(old), add = TRUE)
  bad <- suppressMessages(opal_build(opal_update(small_opal_object(TRUE),
    makeadfun_args = list(random.start = expression(
      if (isTRUE(getOption("opal.test.bad_start"))) rep(NaN, length(random))
      else if (isTRUE(getOption("opal.test.need_modes")) && all(par[random] == 0))
        rep(NaN, length(random))
      else par[random])))))
  options(opal.test.bad_start = TRUE)
  expect_error(opal_attach_fit(bad, plain$fit$opt, check = FALSE),
               "non-finite objective", class = "opal_attach_eval_error")

  retried <- withCallingHandlers(
    suppressWarnings(opal:::.opal_attach_fit(bad, plain$fit$opt, check = TRUE,
                                             random_start = modes)),
    opal_fit_attach_retry = function(m) {
      # the retry only succeeds if it gave the modes to every start slot,
      # `par[random]` included
      options(opal.test.bad_start = FALSE, opal.test.need_modes = TRUE)
      invokeRestart("muffleMessage")
    })
  options(opal.test.need_modes = FALSE)
  expect_true(retried$fit$diagnostics$optimisation$attach$retried)
  expect_match(retried$fit$diagnostics$optimisation$attach$error, "non-finite objective")
  expect_true(isTRUE(retried$validation$fit$passes))
  expect_equal(retried$fit$opt$objective, plain$fit$opt$objective)

  # save and read (rebuilt from the stored modes), and the stored record
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  opal_save(retried, path)
  opal_clear_cache()
  back <- opal_read(path, rebuild = TRUE)
  expect_equal(back$fit$last_par_best, retried$fit$last_par_best)
  expect_true(back$fit$diagnostics$optimisation$attach$retried)

  # the public attach has no retry: it fails from the failing start
  options(opal.test.bad_start = TRUE)
  expect_error(opal_attach_fit(back, back$fit$opt, check = FALSE),
               "non-finite objective", class = "opal_attach_eval_error")
})

test_that("the retry's garbage collection is silent under options(verbose = TRUE)", {
  s <- small_attach_inputs()
  testthat::local_mocked_bindings(
    .opal_check_fit_point = function(obj, opt, bounds) attach_eval_error("fails (mock)"),
    .package = "opal")
  old <- options(verbose = TRUE)
  on.exit(options(old), add = TRUE)
  # gc(verbose = TRUE) reports on stderr; capture both streams
  output <- utils::capture.output(try(
    opal:::.opal_attach_fit(s$x, s$opt, check = FALSE,
                            random_start = rep(0.01, length(s$random))),
    silent = TRUE), type = "message")
  expect_false(any(grepl("Garbage collection", output)))
})
