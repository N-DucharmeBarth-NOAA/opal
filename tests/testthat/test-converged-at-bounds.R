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
  expect_warning(checked <- opal_check(fits$at_bound),
                 class = "opal_converged_at_bounds")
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
  expect_output(print(checked), "Fit check: passed \\(converged at bounds: log_B0\\)")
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
  expect_identical(metrics$status, "converged")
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
  expect_identical(failed$validation$fit$metrics$status, "converged at bounds")
  expect_true("opal_converged_at_bounds" %in% warnings)
  expect_output(print(failed), "Fit check: failed \\(converged at bounds: log_B0\\)")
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
  expect_warning(opal_mcmc(checked, sampler = mock_opal_sampler, check = FALSE),
                 class = "opal_posterior_at_bounds")
  # Not for an interior fit.
  interior <- opal_check(fits$interior)
  expect_no_warning(opal_mcmc(interior, sampler = mock_opal_sampler, check = FALSE),
                    class = "opal_posterior_at_bounds")
})
