test_that("random-effect fits pass checks using the marginal Hessian", {
  x <- opal_fit(small_opal_object(TRUE), check = FALSE)
  original_fit <- x$fit
  original_report <- opal_report(x)
  object <- opal_rtmb(x, fresh = TRUE)
  hessian <- stats::optimHess(x$fit$opt$par, object$fn, object$gr)
  expect_true(all(eigen(hessian, symmetric = TRUE)$values > 0))

  checked <- opal_check(x, stop_on_failure = TRUE)
  expect_true(checked$validation$fit$passes)
  expect_null(checked$validation$fit$error)
  expect_true(checked$validation$fit$metrics$positive_hessian)
  expect_true(checked$validation$fit$metrics$biology$passes)
  expect_lt(checked$validation$fit$metrics$max_gradient, 1e-3)
  expect_identical(checked$fit$opt, original_fit$opt)
  expect_identical(checked$fit$parameters, original_fit$parameters)
  expect_identical(checked$fit$last_par_best, original_fit$last_par_best)
  expect_equal(opal_report(checked), original_report)
  expect_true(opal_fit(small_opal_object(TRUE))$validation$fit$passes)
})

test_that("random-effect checking still rejects an unsuccessful optimiser", {
  x <- opal_fit(small_opal_object(TRUE), check = FALSE)
  opt <- x$fit$opt
  opt$convergence <- 1L
  x <- opal_attach_fit(x, opt, check = FALSE)
  expect_warning(x <- opal_check(x), "fit check failed")
  expect_false(x$validation$fit$passes)
  expect_null(x$validation$fit$error)
  expect_identical(x$validation$fit$metrics$convergence, 1L)
  expect_true(x$validation$fit$metrics$positive_hessian)
  expect_true(x$validation$fit$metrics$biology$passes)
})

test_that("accepted random-effect grid fits proceed to joint sampling", {
  grid <- opal_grid(small_opal_object(TRUE), list(base = list()))
  expect_true(grid$summary$passes)
  calls <- 0L
  sampler <- function(obj, ...) {
    calls <<- calls + 1L
    mock_opal_sampler(obj, ...)
  }
  sampled <- opal_grid_mcmc(grid, sampler = sampler, chains = 2L,
                           num_samples = 20L, seed = 41L, check = FALSE)
  expect_identical(calls, 1L)
  expect_s3_class(sampled$models$base$mcmc, "opal_mcmc")
  expect_identical(sampled$models$base$mcmc$parameter_scope, "complete")
  expect_identical(sampled$models$base$fit, grid$models$base$fit)
})

test_that("older validation checkpoints are not reused after the Hessian fix", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  x <- small_opal_object(TRUE)
  old <- testthat::with_mocked_bindings(
    opal_grid(x, list(base = list()), directory),
    .opal_validation_version = "opal_validation_v2", .package = "opal")
  expect_identical(summary(old$models$base)$checks$fit, "stale")
  current <- opal_grid(x, list(base = list()), directory)
  expect_false(current$summary$reused)
  expect_true(current$summary$passes)
  expect_true(opal_grid(x, list(base = list()), directory)$summary$reused)
})

test_that("a fresh random-effect runtime starts its inner optimisation from the configured start (#232)", {
  x <- opal_build(small_opal_object(TRUE))
  for (object in list(opal_rtmb(x, fresh = TRUE), opal_rtmb(x))) {
    env <- object$env
    # The finiteness check evaluated the start; its inner optimum must not
    # become the next evaluation's inner start.
    expect_identical(env$last.par.best, env$par)
    expect_identical(env$last.par, env$par)
    expect_identical(env$value.best, Inf)
    expect_null(attr(object, "opal_start_objective"))
  }
  # The build records the start's objective from the runtime's own check.
  object <- opal_rtmb(x, fresh = TRUE)
  expect_identical(x$build$objective, as.numeric(object$fn(object$par)))
  fixed <- opal_build(small_opal_object(FALSE))
  expect_identical(opal_rtmb(fixed, fresh = TRUE)$env$value.best,
                   as.numeric(fixed$build$objective))
})

test_that("attaching a random-effect point does not depend on the start check (#232)", {
  # The end-to-end failure in #232 (a NaN inner solve after opal_fit() on
  # Opakapaka) depends on platform numerics at an extreme start; this checks
  # the mechanism instead. With the start check's inner optimum as the inner
  # start, the attached state differs from a newly constructed object's.
  fitted <- opal_fit(small_opal_object(TRUE), check = FALSE)
  par <- fitted$fit$opt$par
  x <- opal_build(small_opal_object(TRUE))
  plain <- do.call(RTMB::MakeADFun, c(list(
    func = cmb(opal_model, opal:::.opal_runtime_data(x$data, x$map, x$parameters)),
    parameters = x$parameters, map = x$map, random = x$random, silent = TRUE),
    x$makeadfun_args))
  expected <- as.numeric(plain$fn(par))
  attached <- opal_attach_fit(x, list(par = par, objective = expected, convergence = 0L),
                              check = FALSE)
  expect_identical(attached$fit$last_par_best, plain$env$last.par.best)
  expect_identical(as.numeric(opal_rtmb(x, fresh = TRUE)$fn(par)), expected)
})

test_that("a refit optimises and attaches independently of the earlier fit (#261)", {
  # A fitted object's runtime starts its inner optimisations from the stored
  # fit's random effects. A refit's must not: its optimisation is a first
  # fit's from the same start, and its attached state is that of a newly
  # constructed object evaluated at the new optimum.
  x <- opal_build(small_opal_object(TRUE))
  plain_fn <- function(par) {
    plain <- do.call(RTMB::MakeADFun, c(list(
      func = cmb(opal_model, opal:::.opal_runtime_data(x$data, x$map, x$parameters)),
      parameters = x$parameters, map = x$map, random = x$random, silent = TRUE),
      x$makeadfun_args))
    list(objective = as.numeric(plain$fn(par)), last_par_best = plain$env$last.par.best)
  }
  fitted <- opal_fit(x, check = FALSE)
  # An earlier "fit" whose random effects are far from the optimum's: the
  # start shifted in log_B0, attached with its own inner solution.
  away <- fitted$fit$opt$par
  away[["log_B0"]] <- away[["log_B0"]] + 2
  expected_away <- plain_fn(away)
  old <- opal_attach_fit(x, list(par = away, objective = expected_away$objective,
                                 convergence = 0L), check = FALSE)
  random <- names(fitted$fit$last_par_best) == "rdev_y"
  expect_gt(max(abs(old$fit$last_par_best[random] - fitted$fit$last_par_best[random])),
            1e-5)
  # opal_attach_fit() on the fitted object.
  par <- fitted$fit$opt$par
  expected <- plain_fn(par)
  attached <- opal_attach_fit(old, list(par = par, objective = expected$objective,
                                        convergence = 0L), check = FALSE)
  expect_identical(attached$fit$last_par_best, expected$last_par_best)
  expect_identical(as.numeric(opal_rtmb(attached)$env$value.best), expected$objective)
  # opal_fit() from a start on the fitted object: the same attach as from the
  # unfitted object at the optimum it reaches (the stored objective is the
  # optimiser's; the attach runtime's own value is checked).
  refit <- opal_fit(old, start = away, check = FALSE)
  first <- opal_fit(x, start = away, check = FALSE)
  expect_identical(refit$fit$opt, first$fit$opt)
  expected <- plain_fn(refit$fit$opt$par)
  expect_identical(refit$fit$last_par_best, expected$last_par_best)
  expect_identical(as.numeric(opal_rtmb(refit)$env$value.best), expected$objective)
  # Without `start`, a refit still starts at the fitted optimum.
  again <- opal_fit(old, n_passes = 1L, check = FALSE)
  expect_null(again$fit$diagnostics$optimisation$start)
  expect_identical(again$fit$opt,
                   opal_fit(x, n_passes = 1L, start = away, check = FALSE)$fit$opt)
  # The stored refit rebuilds (from its own random effects) and checks.
  expect_true(isTRUE(opal_check(refit)$validation$fit$passes))
})

test_that("a refit's optimiser starts inner solves from the configured random effects (#261)", {
  x <- opal_build(small_opal_object(TRUE))
  fitted <- opal_fit(x, check = FALSE)
  away <- fitted$fit$opt$par
  away[["log_B0"]] <- away[["log_B0"]] + 2
  old <- opal_attach_fit(x, list(par = away, objective = opal_rtmb(x, fresh = TRUE)$fn(away),
                                 convergence = 0L), check = FALSE)
  seen <- NULL
  passes <- opal:::.opal_optimise_passes
  # A refit evaluates nothing at the configured start: a start check that
  # would fail there does not stop it.
  local_mocked_bindings(
    .opal_optimise_passes = function(object, ...) {
      if (is.null(seen)) seen <<- object$env$last.par.best[object$env$random]
      passes(object, ...)
    },
    .opal_runtime_start_check = function(object, ...) stop("start check run"),
    .package = "opal")
  refit <- opal_fit(old, start = fitted$fit$opt$par, n_passes = 1L, check = FALSE)
  expect_identical(unname(seen), unname(as.numeric(x$parameters$rdev_y)))
  expect_false(identical(unname(seen),
                         unname(old$fit$last_par_best[names(old$fit$last_par_best) == "rdev_y"])))
  expect_s3_class(refit, "opal_obj")
})

test_that("a failure to tape the Hessian on a refit is reported as at the start (#261)", {
  fitted <- opal_fit(small_opal_object(TRUE), check = FALSE)
  calls <- 0L
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    calls <<- calls + 1L
    stop("Caught exception 'std::bad_alloc' in function 'MakeADHessObject2'")
  }, .package = "opal")
  expect_error(opal_fit(fitted, start = fitted$fit$opt$par, check = FALSE),
               paste0("Taping the Hessian of the random effects \\(rdev_y\\) failed, ",
                      "even when retried: .*bad_alloc.*lack of memory: free memory"))
  expect_identical(calls, 2L)
  expect_error(opal_attach_fit(fitted, fitted$fit$opt, check = FALSE),
               "Taping the Hessian of the random effects \\(rdev_y\\) failed, even when retried")
})

test_that("a refit's Hessian taping that fails once succeeds when retried (#261)", {
  fitted <- opal_fit(small_opal_object(TRUE), check = FALSE)
  tape <- opal:::.opal_runtime_tape_hessian
  calls <- 0L
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    calls <<- calls + 1L
    if (calls == 1L) stop("Caught exception 'std::bad_alloc' in function 'MakeADHessObject2'")
    tape(object)
  }, .package = "opal")
  expect_message(refit <- opal_fit(fitted, n_passes = 1L, check = FALSE),
                 "Taping the Hessian of the random effects \\(rdev_y\\) failed once .*bad_alloc.*succeeded when retried")
  expect_equal(refit$fit$opt$objective, fitted$fit$opt$objective, tolerance = 1e-10)
})

test_that("a fixed-effect refit attaches on the fitted runtime as before (#261)", {
  fitted <- opal_fit(small_opal_object(FALSE), check = FALSE)
  attached <- opal_attach_fit(fitted, fitted$fit$opt, check = FALSE)
  expect_identical(attached$fit$last_par_best, fitted$fit$last_par_best)
  expect_identical(attached$fit$opt$objective, fitted$fit$opt$objective)
})

test_that("a failed inner optimisation is reported as such when attaching (#232)", {
  x <- opal_fit(small_opal_object(TRUE), check = FALSE)
  object <- opal_rtmb(x, fresh = TRUE)
  object$fn <- function(...) NaN
  expect_error(opal_fit(data = x$data, obj = object, opt = x$fit$opt, bounds = x$bounds),
               "with random effects \\(rdev_y\\) this usually means the inner optimisation failed")
})

test_that("an all-mapped random-effect block is left alone and keeps the generic error (#232)", {
  fixed <- small_opal_object(FALSE)
  expect_true(all(is.na(fixed$map$rdev_y)))
  x <- opal_build(opal_obj(fixed$data, fixed$parameters, fixed$map, random = "rdev_y",
                           bounds = fixed$bounds))
  object <- opal_rtmb(x, fresh = TRUE)
  expect_length(object$env$random, 0L)
  expect_identical(object$env$value.best, as.numeric(x$build$objective))
  fitted <- opal_fit(x, check = FALSE)
  object <- opal_rtmb(fitted, fresh = TRUE)
  object$fn <- function(...) NaN
  expect_error(opal_fit(data = fitted$data, obj = object, opt = fitted$fit$opt,
                        bounds = fitted$bounds),
               "does not reproduce")
})

test_that("a failed inner optimisation at the start is reported as such (#267)", {
  x <- small_opal_object(TRUE)
  # A gradient limit no inner gradient meets: every inner Newton drops out.
  failing <- opal_obj(x$data, x$parameters, x$map, random = "rdev_y", bounds = x$bounds,
                      makeadfun_args = list(inner.control = list(mgcmax = 1e-12)))
  expect_error(opal_build(failing),
               paste0("not finite: the start evaluation of the random effects ",
                      "\\(rdev_y\\) failed, even when retried ",
                      "\\(Newton dropout because inner gradient too steep"))
  # Fixed-effect objects keep the generic first line, and add what the
  # report says (#347) but no random-effect explanation.
  fixed <- small_opal_object(FALSE)
  local_mocked_bindings(cmb = function(f, d) function(p) f(p, d) + NaN, .package = "opal")
  expect_error(opal_build(fixed), "^Initial objective or gradient is not finite\\.(\n|$)")
  e <- tryCatch(opal_build(fixed), error = function(e) e)
  expect_no_match(conditionMessage(e), "start evaluation of the random effects")
})

test_that("a failed start attempt is retried once from the configured random effects (#267)", {
  x <- small_opal_object(TRUE)
  expected <- opal_build(x)$build$objective
  real <- opal:::.opal_runtime_start_value
  calls <- 0L
  local_mocked_bindings(.opal_runtime_start_value = function(object) {
    calls <<- calls + 1L
    if (calls > 1L) return(real(object))
    # A real failed first attempt: every inner Newton drops out.
    control <- object$env$inner.control
    on.exit(object$env$inner.control <- control)
    object$env$inner.control$mgcmax <- 1e-12
    real(object)
  }, .package = "opal")
  expect_message(built <- opal_build(x),
                 paste0("random effects \\(rdev_y\\) failed once \\(the inner ",
                        "optimisation failed: Newton dropout.*succeeded when retried"))
  expect_identical(calls, 2L)
  expect_identical(built$build$objective, expected)
})

test_that("a failure to tape the random-effect Hessian is reported as such (#267)", {
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    stop("Caught exception 'std::bad_alloc' in function 'MakeADHessObject2'")
  }, .package = "opal")
  expect_error(opal_build(small_opal_object(TRUE)),
               paste0("Taping the Hessian of the random effects \\(rdev_y\\) failed at ",
                      "the start, even when retried: .*bad_alloc.*lack of memory: free memory"))
})

test_that("rebuilding a fit names a Hessian that cannot be taped, not its objective (#411)", {
  fitted <- opal_fit(small_opal_object(TRUE), check = FALSE)
  rebuilt <- opal_rtmb(fitted, fresh = TRUE)
  expect_equal(as.numeric(rebuilt$fn(rebuilt$par)), as.numeric(fitted$fit$opt$objective),
               tolerance = 1e-10)
  # The real failure: TMB catches it in the inner optimisation and returns NaN.
  local_mocked_bindings(sparseHessianFun = function(...) {
    stop("Caught exception 'std::bad_alloc' in function 'MakeADHessObject2'")
  }, .package = "TMB")
  expect_error(opal_rtmb(fitted, fresh = TRUE),
               "Taping the Hessian of the random effects \\(rdev_y\\) failed, even when retried",
               class = "opal_hessian_taping")
})

test_that("start attempts that fail differently are both reported (#267)", {
  x <- small_opal_object(TRUE)
  failing <- opal_obj(x$data, x$parameters, x$map, random = "rdev_y", bounds = x$bounds,
                      makeadfun_args = list(inner.control = list(mgcmax = 1e-12)))
  real <- opal:::.opal_runtime_tape_hessian
  calls <- 0L
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    calls <<- calls + 1L
    if (calls == 1L) stop("Caught exception 'std::bad_alloc'")
    real(object)
  }, .package = "opal")
  expect_error(opal_build(failing),
               paste0("failed, even when retried \\(first: taping the Hessian failed: ",
                      ".*bad_alloc'; retry: the inner optimisation failed: Newton dropout"))
})

test_that("a specific gradient-side error is kept, without starting-value advice (#267)", {
  real <- opal:::.opal_runtime_tape_hessian
  gradient_error <- NULL
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    real(object)
    # TMB's gr() calls ff(x, order = 1) inside try(); make it fail after the
    # objective has succeeded.
    env <- object$env
    ff <- env$ff
    env$ff <- function(par.fixed, order = 0, ...) {
      if (order == 1) stop(gradient_error, call. = FALSE)
      ff(par.fixed, order = order, ...)
    }
  }, .package = "opal")
  x <- small_opal_object(TRUE)
  gradient_error <- "Laplace check: gradient of the random effects is not zero"
  err <- expect_error(opal_build(x),
                      paste0("failed, even when retried \\(the gradient evaluation failed: ",
                             "Laplace check: gradient of the random effects is not zero\\)\\.$"))
  expect_false(grepl("Start from other values", conditionMessage(err), fixed = TRUE))
  # TMB's generic error for a failed inner Newton keeps the advice.
  gradient_error <- "inner newton optimization failed during gradient calculation"
  expect_error(opal_build(x),
               paste0("\\(the inner optimisation of the gradient evaluation failed\\)\\.\n",
                      "Start from other values"))
})

test_that("a start check that fails on a faulty BLAS library says so (#274)", {
  # This machine's BLAS is correct. Deliberately strict: on a machine with a
  # faulty BLAS (e.g. a Xeon 6973P-C without OPENBLAS_CORETYPE) the suite
  # should fail here, where the cause is named, as well as in the fits.
  expect_identical(opal:::.opal_blas_faulty(), character())
  x <- small_opal_object(TRUE)
  # A gradient limit no inner gradient meets stands in for the Newton dropout
  # that a faulty BLAS causes (Ubuntu 22.04's OpenBLAS 0.3.20 on an Intel Xeon
  # 6973P-C); the BLAS check is mocked.
  failing <- opal_obj(x$data, x$parameters, x$map, random = "rdev_y", bounds = x$bounds,
                      makeadfun_args = list(inner.control = list(mgcmax = 1e-12)))
  local_mocked_bindings(.opal_blas_faulty = function() "Cholesky factorisation (n = 40)",
                        .package = "opal")
  err <- expect_error(opal_build(failing),
                      paste0("failed, even when retried \\(Newton dropout because inner ",
                             "gradient too steep\\)\\.\nThe BLAS library gives wrong results ",
                             "on this machine \\(Cholesky factorisation \\(n = 40\\)(; .*)?\\), which ",
                             "makes the inner optimisation fail\\. With OpenBLAS, set the ",
                             "environment variable OPENBLAS_CORETYPE"))
  expect_false(grepl("Start from other values", conditionMessage(err), fixed = TRUE))
})

test_that("a non-finite BLAS result is a fault, not an error of the check (#274)", {
  nan <- function(n) matrix(NaN, n, n)
  local_mocked_bindings(.opal_blas_results = function(a, b) {
    list(ab = nan(nrow(a)), s = nan(nrow(a)), r = nan(nrow(a)))
  }, .package = "opal")
  faults <- expect_no_error(opal:::.opal_blas_faulty())
  expect_identical(faults, c(
    "matrix product (n = 40)", "cross product (n = 40)", "Cholesky factorisation (n = 40)",
    "matrix product (n = 120)", "cross product (n = 120)", "Cholesky factorisation (n = 120)"))
  # Through the start check: the Newton failure and the BLAS remedy are
  # reported, not an error of the check.
  x <- small_opal_object(TRUE)
  failing <- opal_obj(x$data, x$parameters, x$map, random = "rdev_y", bounds = x$bounds,
                      makeadfun_args = list(inner.control = list(mgcmax = 1e-12)))
  expect_error(opal_build(failing),
               paste0("Newton dropout because inner gradient too steep\\)\\.\n",
                      "The BLAS library gives wrong results on this machine ",
                      "\\(matrix product \\(n = 40\\), cross product"))
})

test_that("an error inside the BLAS check does not replace the start check's error (#274)", {
  x <- small_opal_object(TRUE)
  failing <- opal_obj(x$data, x$parameters, x$map, random = "rdev_y", bounds = x$bounds,
                      makeadfun_args = list(inner.control = list(mgcmax = 1e-12)))
  local_mocked_bindings(.opal_blas_faulty = function() stop("BLAS check broke"),
                        .package = "opal")
  err <- expect_error(opal_build(failing), "Newton dropout because inner gradient too steep")
  expect_false(grepl("BLAS check broke", conditionMessage(err), fixed = TRUE))
  expect_match(conditionMessage(err), "Start from other values")
})

# Counts the start checks (#267) run while `expr` is evaluated.
count_start_checks <- function(expr) {
  real <- opal:::.opal_runtime_start_check
  n <- 0L
  local_mocked_bindings(.opal_runtime_start_check = function(object, ...) {
    n <<- n + 1L
    real(object, ...)
  }, .package = "opal")
  force(expr)
  n
}

test_that("a first random-effect fit runs the start check once (#279)", {
  x <- small_opal_object(TRUE)
  # opal_build() checks the start; the optimiser and attach runtimes do not.
  n <- count_start_checks(fit <- opal_fit(x, check = FALSE))
  expect_identical(n, 1L)
  # A fit of a built object reuses its check.
  built <- opal_build(x)
  expect_identical(count_start_checks(refit <- opal_fit(built, check = FALSE)), 0L)
  expect_identical(refit$fit$opt$objective, fit$fit$opt$objective)
  expect_identical(refit$fit$last_par_best, fit$fit$last_par_best)
  # The fit equals one on runtimes that each ran the check (0.2.1).
  real <- opal:::.opal_refit_runtime
  local_mocked_bindings(.opal_refit_runtime = function(x) {
    if (is.null(x$fit$opt)) opal_rtmb(x, fresh = TRUE) else real(x)
  }, .package = "opal")
  checked <- opal_fit(built, check = FALSE)
  expect_identical(checked$fit$opt$objective, fit$fit$opt$objective)
  expect_identical(checked$fit$last_par_best, fit$fit$last_par_best)
})

test_that("a two-phase random-effect fit runs the start check once (#279)", {
  n <- count_start_checks({
    x <- opal_build(small_opal_object(TRUE))
    phased <- opal_update(x, phases = opal_phases(x, rdev_y = 2))
    fit <- opal_fit(phased, check = FALSE)
  })
  expect_identical(n, 1L)
  expect_s3_class(fit, "opal_obj")
})

test_that("opal_jitter() around a fitted random-effect start evaluates nothing (#279)", {
  x <- small_opal_object(TRUE)
  fit <- opal_fit(x, check = FALSE)
  expected <- opal_rtmb(opal_build(x), fresh = TRUE)$par
  # A configured start that fails the start check does not stop the jitter.
  local_mocked_bindings(.opal_runtime_start_check = function(object, ...) {
    stop("the start check must not run", call. = FALSE)
  }, .package = "opal")
  jitters <- opal_jitter(fit, 2, seed = 1)
  expect_identical(jitters$start, expected)
  expect_length(jitters, 3L)
})
