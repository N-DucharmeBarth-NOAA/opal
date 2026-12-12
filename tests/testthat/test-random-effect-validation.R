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
    expect_identical(env$value.best, Inf)
  }
  fixed <- opal_build(small_opal_object(FALSE))
  expect_identical(opal_rtmb(fixed, fresh = TRUE)$env$value.best,
                   as.numeric(fixed$build$objective))
})

test_that("a random-effect objective at a distant point does not depend on the start check (#232)", {
  skip_on_cran()
  # The end-to-end opal_fit() path takes ~2 min, so this checks the mechanism.
  # Opakapaka with sigma_R estimated: the start (objective ~67,000) puts the
  # recruitment deviations' inner optimum far from the one near the fitted
  # point, and an inner Newton started from there returned NaN.
  inputs <- opaka_inputs()
  map <- inputs$map
  map$log_sigma_r <- factor(1)
  x <- opal_build(opal_obj(inputs$data, inputs$parameters, map,
                           random = c("init_rdev_a", "rdev_y")))
  fresh <- opal_rtmb(x, fresh = TRUE)
  fitted <- suppressWarnings(opal_read(
    system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")))
  near <- fitted$fit$opt$par
  par <- fresh$par
  names_par <- opal:::.opal_expand_parameter_names(names(par))
  names_near <- opal:::.opal_expand_parameter_names(names(near))
  shared <- names_par %in% names_near
  par[shared] <- near[match(names_par[shared], names_near)]
  plain <- RTMB::MakeADFun(cmb(opal_model, x$data), x$parameters, map = x$map,
                           random = x$random, silent = TRUE)
  expected <- as.numeric(plain$fn(par))
  expect_true(is.finite(expected))
  expect_equal(as.numeric(fresh$fn(par)), expected, tolerance = 1e-8)
})

test_that("a failed inner optimisation is reported as such when attaching (#232)", {
  x <- opal_fit(small_opal_object(TRUE), check = FALSE)
  object <- opal_rtmb(x, fresh = TRUE)
  object$fn <- function(...) NaN
  expect_error(opal_fit(data = x$data, obj = object, opt = x$fit$opt, bounds = x$bounds),
               "usually means the inner optimisation failed")
})
