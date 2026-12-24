# A fit whose optimum lies on a parameter bound converges at bounds (#288).

quickstart_fits <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    inputs <- opaka_quickstart_inputs()
    x <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
    # (nlminb() may warn about a non-finite evaluation on its way.)
    interior <- suppressWarnings(opal_fit(x, check = FALSE, newton_steps = 5L))
    # log_B0's upper bound below its optimum: the optimum moves onto it.
    bounds <- interior$bounds
    i <- which(names(bounds$upper) == "log_B0")
    bounds$upper[i] <- interior$fit$opt$par[["log_B0"]] - 0.05
    parameters <- inputs$parameters
    parameters$log_B0 <- bounds$upper[i] - 0.1
    bounded <- opal_build(opal_update(x, parameters = parameters, bounds = bounds))
    at_bound <- suppressWarnings(opal_fit(bounded, check = FALSE, newton_steps = 5L))
    cached <<- list(interior = interior, bounded = bounded, at_bound = at_bound, i = i)
    cached
  }
})

test_that("an interior optimum is checked as before (#288)", {
  fits <- quickstart_fits()
  expect_no_warning(checked <- opal_check(fits$interior))
  metrics <- checked$validation$fit$metrics
  expect_true(checked$validation$fit$passes)
  expect_identical(metrics$status, "converged")
  expect_identical(nrow(metrics$at_bounds), 0L)
  expect_identical(metrics$max_gradient_kkt, metrics$max_gradient)
  expect_identical(metrics$positive_hessian, metrics$positive_hessian_full)
})

test_that("a fit converged at a bound passes with a warning naming the parameter (#288)", {
  fits <- quickstart_fits()
  warned <- expect_warning(checked <- opal_check(fits$at_bound),
                           class = "opal_converged_at_bounds")
  expect_s3_class(warned, "opal_condition")
  expect_null(conditionCall(warned))
  expect_warning(opal_check(fits$at_bound),
                 paste0("converged at bounds: log_B0 at its upper bound .*\n",
                        "As in SS3, fix the parameter or change its bounds"))
  record <- checked$validation$fit
  expect_true(record$passes)
  metrics <- record$metrics
  expect_identical(metrics$status, "converged at bounds")
  expect_identical(metrics$at_bounds$parameter, "log_B0")
  expect_identical(metrics$at_bounds$bound, "upper")
  expect_equal(metrics$at_bounds$bound_value, fits$at_bound$bounds$upper[[fits$i]])
  expect_lt(metrics$at_bounds$gradient, 0)
  # The raw gradient is large; the free parameters' gradient is small.
  expect_gt(metrics$max_gradient, 1)
  expect_lte(metrics$max_gradient_kkt, 1e-3)
  expect_output(print(checked), "Fit check: passed \\(at bounds: log_B0\\)")
  # summary() keeps the result machine-readable: opal_grid() compares it with
  # "passed" (Copilot, PR 292).
  expect_identical(summary(checked)$checks$fit, "passed")
  expect_identical(summary(checked)$at_bounds, "log_B0")
  # Fitted values are not changed by the check.
  expect_identical(checked$fit$opt, fits$at_bound$fit$opt)
})

test_that("a gradient pointing into the feasible range at a bound still fails (#288)", {
  fits <- quickstart_fits()
  # The same point, with log_B0 now at its lower bound: its gradient (negative)
  # points into the bounds, so the point is not an optimum.
  bounds <- fits$at_bound$bounds
  value <- fits$at_bound$fit$opt$par[["log_B0"]]
  bounds$lower[fits$i] <- value
  bounds$upper[fits$i] <- value + 1
  parameters <- fits$bounded$parameters
  parameters$log_B0 <- value + 0.5
  moved <- opal_update(fits$bounded, parameters = parameters, bounds = bounds)
  expect_warning(failed <- opal_attach_fit(moved, fits$at_bound$fit$opt),
                 "The fit check failed")
  metrics <- failed$validation$fit$metrics
  expect_false(failed$validation$fit$passes)
  expect_identical(metrics$status, "check failed")
  expect_identical(nrow(metrics$at_bounds), 0L)
  expect_gt(metrics$max_gradient_kkt, 1)
})

test_that("a fit at a bound still fails on the other criteria (#288)", {
  fits <- quickstart_fits()
  opt <- fits$at_bound$fit$opt
  opt$convergence <- 1L
  warnings <- character()
  failed <- withCallingHandlers(opal_attach_fit(fits$bounded, opt), warning = function(w) {
    warnings <<- c(warnings, class(w)[1L])
    invokeRestart("muffleWarning")
  })
  expect_false(failed$validation$fit$passes)
  # A failed check reads "check failed"; the parameter at its bound is still named.
  expect_identical(failed$validation$fit$metrics$status, "check failed")
  expect_identical(failed$validation$fit$metrics$at_bounds$parameter, "log_B0")
  expect_true("opal_converged_at_bounds" %in% warnings)
  expect_output(print(failed), "Fit check: failed \\(at bounds: log_B0\\)")
  expect_identical(summary(failed)$checks$fit, "failed")
  # A failed check's at-bounds warning claims no convergence (Copilot, PR 292).
  message <- NULL
  withCallingHandlers(opal_attach_fit(fits$bounded, opt), warning = function(w) {
    if (inherits(w, "opal_converged_at_bounds")) message <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  })
  expect_match(message, "^The fit has parameters at bounds: log_B0")
  expect_false(grepl("converged|constrained optimum", message))
})

test_that("the Hessian criterion uses the parameters not held at a bound (#288)", {
  fits <- quickstart_fits()
  n <- length(fits$at_bound$fit$opt$par)
  real <- opal:::.opal_hessian_pd
  # The full Hessian is not positive definite; the free block is.
  local_mocked_bindings(.opal_hessian_pd = function(hessian) {
    if (nrow(as.matrix(hessian)) == n) list(positive = FALSE, method = "none") else real(hessian)
  }, .package = "opal")
  checked <- suppressWarnings(opal_check(fits$at_bound))
  expect_true(checked$validation$fit$passes)
  expect_false(checked$validation$fit$metrics$positive_hessian_full)
  expect_true(checked$validation$fit$metrics$positive_hessian)
  # Without a parameter at a bound the full Hessian decides.
  checked <- suppressWarnings(opal_check(fits$interior))
  expect_false(checked$validation$fit$passes)
})

test_that("a passing check at bounds does not probe the BLAS library (#288, #284)", {
  fits <- quickstart_fits()
  n <- length(fits$at_bound$fit$opt$par)
  real <- opal:::.opal_hessian_pd
  probes <- 0L
  local_mocked_bindings(
    .opal_hessian_pd = function(hessian) {
      if (nrow(as.matrix(hessian)) == n) list(positive = FALSE, method = "none") else real(hessian)
    },
    .opal_blas_faulty = function() {
      probes <<- probes + 1L
      "Cholesky factorisation (n = 40)"
    }, .package = "opal")
  checked <- suppressWarnings(opal_check(fits$at_bound))
  expect_true(checked$validation$fit$passes)
  expect_identical(probes, 0L)
  expect_false("blas" %in% names(checked$validation$fit$metrics))
})

test_that("at a bound means within 1e-6 of the bound range, gradient outward (#288)", {
  held <- opal:::.opal_kkt_held
  expect_equal(opal:::.opal_bound_tolerance(c(0, -Inf, 5), c(10, 3, Inf)),
               c(1e-5, 3e-8, 5e-8))
  # Range 10: within 1e-5 counts, 2e-5 does not.
  expect_identical(unname(held(c(10 - 9e-6, 10 - 2e-5), c(-1, -1), c(0, 0), c(10, 10))),
                   c(TRUE, FALSE))
  # The gradient must point out of the bounds.
  expect_identical(unname(held(c(0, 0), c(1, -1), c(0, 0), c(10, 10))), c(TRUE, FALSE))
  expect_identical(unname(held(1, 1, -Inf, Inf)), FALSE)
})

test_that("opal_mcmc() warns about posteriors of parameters at bounds (#288)", {
  skip_if_not_installed("posterior")
  fits <- quickstart_fits()
  checked <- suppressWarnings(opal_check(fits$at_bound))
  warned <- expect_warning(opal_mcmc(checked, sampler = mock_opal_sampler, check = FALSE),
                           class = "opal_posterior_at_bounds")
  expect_s3_class(warned, "opal_condition")
  expect_null(conditionCall(warned))
  # Not for an interior fit.
  interior <- opal_check(fits$interior)
  expect_no_warning(opal_mcmc(interior, sampler = mock_opal_sampler, check = FALSE),
                    class = "opal_posterior_at_bounds")
})

test_that("a weakly active parameter at a bound stays in the Hessian test (#288 review)", {
  fits <- quickstart_fits()
  interior <- fits$interior
  par <- interior$fit$opt$par
  gradient <- as.vector(opal_rtmb(interior, fresh = TRUE)$gr(par))
  # log_B0 parked on a bound at the interior optimum, on the outward side of
  # its (rounding-level) gradient: held, but weakly active.
  i <- fits$i
  expect_lt(abs(gradient[i]), 1e-3)
  bounds <- interior$bounds
  if (gradient[i] > 0) bounds$lower[i] <- par[[i]] else bounds$upper[i] <- par[[i]]
  parked <- opal_update(interior, parameters = interior$fit$parameters, bounds = bounds)
  parked <- opal_attach_fit(parked, interior$fit$opt, check = FALSE)
  n <- length(par)
  real <- opal:::.opal_hessian_pd
  local_mocked_bindings(.opal_hessian_pd = function(hessian) {
    if (nrow(as.matrix(hessian)) == n) list(positive = FALSE, method = "none") else real(hessian)
  }, .package = "opal")
  checked <- suppressWarnings(opal_check(parked))
  metrics <- checked$validation$fit$metrics
  expect_true("log_B0" %in% metrics$kkt_masked)
  # Reported as at its bound (Copilot, PR 292), but kept in the Hessian test.
  expect_identical(metrics$at_bounds$parameter, "log_B0")
  expect_false(metrics$positive_hessian)
  expect_false(checked$validation$fit$passes)
  expect_identical(metrics$status, "check failed")
})

test_that("long lists of parameters at bounds are shortened in messages (#288 review)", {
  at_bounds <- data.frame(parameter = paste0("p[", 1:7, "]"), value = 1:7,
                          bound = "upper", bound_value = c(1, 2, 3, 4, 5, 6, 700000),
                          gradient = -1, stringsAsFactors = FALSE)
  expect_identical(opal:::.opal_at_bounds_names(at_bounds),
                   "p[1], p[2], p[3], p[4], p[5] and 2 more")
  message <- conditionMessage(opal:::.opal_at_bounds_warning(at_bounds))
  expect_match(message, "p[1] at its upper bound (1), p[2]", fixed = TRUE)
  expect_match(message, "and 2 more (see metrics$at_bounds)", fixed = TRUE)
  # Without a fit check that holds the list, the pointer is left out (#328).
  message <- conditionMessage(opal:::.opal_at_bounds_warning(at_bounds, context = "posterior",
                                                             listed = FALSE))
  expect_match(message, "The fitted point has parameters at bounds: p[1] at its upper bound (1)",
               fixed = TRUE)
  expect_match(message, "and 2 more.", fixed = TRUE)
  expect_false(grepl("metrics$at_bounds", message, fixed = TRUE))
  message <- conditionMessage(opal:::.opal_at_bounds_warning(at_bounds, context = "posterior"))
  expect_match(message, "The fit check lists parameters at bounds: p[1]", fixed = TRUE)
  expect_match(message, "and 2 more (see metrics$at_bounds)", fixed = TRUE)
})

test_that("opal_profile() judges conditional fits on the free parameters (#288 review)", {
  fits <- quickstart_fits()
  checked <- suppressWarnings(opal_check(fits$at_bound))
  value <- checked$fit$parameters$log_cpue_q[1]
  profiled <- suppressWarnings(opal_profile(checked, "log_cpue_q", value,
                                            fit_args = list(newton_steps = 5L)))
  table <- opal_derived(profiled, "profile")$table
  expect_true(all(c("max_gradient", "max_gradient_kkt") %in% names(table)))
  # log_B0 stays on its bound in the conditional fit: the raw gradient is large.
  expect_gt(table$max_gradient, 1)
  expect_lte(table$max_gradient_kkt, 1e-3)
  expect_true(table$passes)
})

test_that("a held parameter with a small outward gradient is reported and warned about (Copilot, PR 292)", {
  fits <- quickstart_fits()
  interior <- fits$interior
  par <- interior$fit$opt$par
  gradient <- as.vector(opal_rtmb(interior, fresh = TRUE)$gr(par))
  i <- fits$i
  bounds <- interior$bounds
  if (gradient[i] > 0) bounds$lower[i] <- par[[i]] else bounds$upper[i] <- par[[i]]
  parked <- opal_update(interior, parameters = interior$fit$parameters, bounds = bounds)
  expect_warning(checked <- opal_attach_fit(parked, interior$fit$opt),
                 class = "opal_converged_at_bounds")
  metrics <- checked$validation$fit$metrics
  expect_true(checked$validation$fit$passes)
  expect_identical(metrics$status, "converged at bounds")
  expect_identical(metrics$at_bounds$parameter, "log_B0")
})

test_that("opal_mcmc() finds parameters at bounds without a fit check (Copilot, PR 292)", {
  skip_if_not_installed("posterior")
  fits <- quickstart_fits()
  # Fitted with check = FALSE: no validation record.
  expect_null(fits$at_bound$validation$fit)
  expect_warning(opal_mcmc(fits$at_bound, sampler = mock_opal_sampler, check = FALSE),
                 "log_B0 at its upper bound", class = "opal_posterior_at_bounds")
  # The same from the fitted point without a stored gradient (older fits).
  old <- fits$at_bound
  old$fit$diagnostics$optimisation$gradient <- NULL
  expect_identical(opal:::.opal_fit_at_bounds(old)$parameter, "log_B0")
  expect_identical(nrow(opal:::.opal_fit_at_bounds(fits$interior)), 0L)
})

test_that("opal_profile() also needs a finite raw gradient (Copilot, PR 292)", {
  fits <- quickstart_fits()
  checked <- suppressWarnings(opal_check(fits$at_bound))
  value <- checked$fit$parameters$log_cpue_q[1]
  # An infinite outward gradient at a bound is masked from max_gradient_kkt.
  local_mocked_bindings(.opal_kkt_gradient = function(...) {
    list(max_gradient = Inf, max_gradient_kkt = 0, kkt_masked = "log_B0")
  }, .package = "opal")
  profiled <- suppressWarnings(opal_profile(checked, "log_cpue_q", value,
                                            fit_args = list(newton_steps = 5L)))
  table <- opal_derived(profiled, "profile")$table
  expect_identical(table$max_gradient, Inf)
  expect_false(table$passes)
})

test_that("opal_grid() counts a fit converged at a bound as passing (Copilot, PR 292)", {
  x <- small_opal_object(FALSE)
  # log_B0's upper bound below its optimum (about 14.52).
  bounds <- list(lower = c(log_B0 = 13), upper = c(log_B0 = 14.4))
  parameters <- x$parameters
  parameters$log_B0 <- 14
  x <- opal_update(x, parameters = parameters, bounds = bounds)
  grid <- suppressWarnings(opal_grid(x, list(base = list())))
  expect_identical(grid$models$base$validation$fit$metrics$status, "converged at bounds")
  expect_true(grid$summary$passes)
  # opal_grid_mcmc() samples it rather than skipping it.
  skip_if_not_installed("posterior")
  sampled <- suppressWarnings(opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 1,
                                             chains = 2))
  expect_false(is.null(sampled$models$base$mcmc))
})

test_that("the posterior warning does not cite a fit check that does not exist (#328)", {
  skip_if_not_installed("posterior")
  fits <- quickstart_fits()
  expect_null(fits$at_bound$validation$fit)
  w <- testthat::capture_warnings(
    opal_mcmc(fits$at_bound, sampler = mock_opal_sampler, check = FALSE))
  w <- grep("posterior", w, value = TRUE)
  expect_length(w, 1L)
  expect_match(w, "The fitted point has parameters at bounds: log_B0", fixed = TRUE)
  expect_false(grepl("fit check", w, fixed = TRUE))
  expect_false(grepl("metrics$at_bounds", w, fixed = TRUE))
  # With a current fit check the pointer stays.
  checked <- suppressWarnings(opal_check(fits$at_bound))
  w <- testthat::capture_warnings(
    opal_mcmc(checked, sampler = mock_opal_sampler, check = FALSE))
  expect_match(grep("posterior", w, value = TRUE), "The fit check lists parameters at bounds",
               fixed = TRUE)
  # A stale fit check (the fit changed since) and one that errored hold no list
  # to point to (#328).
  posterior_warning <- function(x) {
    w <- testthat::capture_warnings(
      opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE))
    grep("posterior", w, value = TRUE)
  }
  stale <- checked
  stale$validation$fit$identity <- "stale"
  expect_false(opal:::.opal_validation_current(stale, "fit"))
  w <- posterior_warning(stale)
  expect_match(w, "The fitted point has parameters at bounds: log_B0", fixed = TRUE)
  expect_false(grepl("metrics$at_bounds", w, fixed = TRUE))
  errored <- testthat::with_mocked_bindings(
    suppressWarnings(opal_check(fits$at_bound)),
    .opal_kkt_held = function(...) stop("mocked gradient failure"), .package = "opal")
  expect_identical(errored$validation$fit$error, "mocked gradient failure")
  expect_true(opal:::.opal_validation_current(errored, "fit"))
  w <- posterior_warning(errored)
  expect_match(w, "The fitted point has parameters at bounds: log_B0", fixed = TRUE)
  expect_false(grepl("fit check", w, fixed = TRUE))
  # The warning comes after the argument checks: an invalid setting errors first.
  warned <- FALSE
  expect_error(withCallingHandlers(
    opal_mcmc(fits$at_bound, sampler = mock_opal_sampler, check = FALSE,
              extra = function() 1),
    warning = function(w) {
      if (inherits(w, "opal_posterior_at_bounds")) warned <<- TRUE
      invokeRestart("muffleWarning")
    }))
  expect_false(warned)
})

test_that("a full-Hessian error does not describe a reduced-Hessian test that passes (#328)", {
  fits <- quickstart_fits()
  x <- fits$at_bound
  n_par <- length(x$fit$opt$par)
  # LAPACK fails on the full Hessian only; the reduced Hessian (the deciding
  # test, parameters at bounds) factorises. A tight gradient tolerance fails
  # the check on another criterion.
  real_pd <- opal:::.opal_hessian_pd
  local_mocked_bindings(.opal_hessian_pd = function(hessian) {
    if (nrow(hessian) == n_par) stop("mocked LAPACK failure") else real_pd(hessian)
  }, .opal_blas_faulty = function() "Cholesky factorisation (n = 40)", .package = "opal")
  w <- testthat::capture_warnings(checked <- opal_check(x, gradient_tolerance = 1e-14))
  record <- checked$validation$fit
  expect_false(record$passes)
  expect_true(record$metrics$positive_hessian)
  expect_false(record$metrics$positive_hessian_full)
  expect_null(record$metrics$hessian_error)
  failed <- grep("The fit check failed", w, value = TRUE)
  expect_length(failed, 1L)
  expect_false(grepl("The Hessian test failed", failed, fixed = TRUE))
  # A deciding test that errors is still recorded.
  local_mocked_bindings(.opal_hessian_pd = function(hessian) stop("mocked LAPACK failure"),
                        .package = "opal")
  suppressWarnings(checked <- opal_check(x))
  expect_identical(checked$validation$fit$metrics$hessian_error, "mocked LAPACK failure")
})
