# Bounded Newton polish after nlminb (issue #178).

quadratic_obj <- function(hessian, centre, random = NULL) {
  force(hessian)
  force(centre)
  list(
    fn = function(p) 0.5 * drop(crossprod(p - centre, hessian %*% (p - centre))),
    gr = function(p) drop(hessian %*% (p - centre)),
    he = function(p) hessian,
    env = list(random = random)
  )
}

test_that("Newton polish reaches the minimum of a quadratic in one step", {
  obj <- quadratic_obj(matrix(c(4, 1, 1, 3), 2), c(a = 1, b = -2))
  out <- opal:::.opal_newton_polish(obj, c(a = 0, b = 0))
  expect_identical(out$stopped, "target")
  expect_identical(out$steps, 1L)
  expect_equal(out$par, c(a = 1, b = -2))
  expect_lt(out$max_gradient_after, 1e-8)
  expect_lte(out$objective_after, out$objective_before)
})

test_that("Newton polish holds parameters at an active bound and stays inside", {
  # The unconstrained minimum (1, -2) is below the lower bound on b.
  obj <- quadratic_obj(diag(c(2, 5)), c(a = 1, b = -2))
  out <- opal:::.opal_newton_polish(obj, c(a = 0, b = -1),
                                    lower = c(-Inf, -1), upper = c(Inf, Inf))
  expect_identical(out$stopped, "target")
  expect_equal(out$par, c(a = 1, b = -1))
  # From inside the bounds, the step is cut at the bound.
  inside <- opal:::.opal_newton_polish(obj, c(a = 0, b = 0),
                                       lower = c(-Inf, -1), upper = c(Inf, Inf))
  expect_gte(inside$par[["b"]], -1)
  expect_equal(inside$par[["a"]], 1)
  expect_lte(inside$objective_after, inside$objective_before)
})

test_that("Newton polish keeps the point when it cannot step safely", {
  indefinite <- quadratic_obj(diag(c(1, -1)), c(a = 0, b = 0))
  out <- opal:::.opal_newton_polish(indefinite, c(a = 1, b = 1))
  expect_identical(out$stopped, "not_pd")
  expect_identical(out$steps, 0L)
  expect_identical(out$par, c(a = 1, b = 1))

  random <- quadratic_obj(diag(2), c(a = 0, b = 0), random = 3L)
  out <- opal:::.opal_newton_polish(random, c(a = 1, b = 1))
  expect_identical(out$stopped, "random_effects")
  expect_identical(out$par, c(a = 1, b = 1))

  # A Hessian that points uphill in the objective: no halving helps.
  uphill <- quadratic_obj(diag(2), c(a = 0, b = 0))
  uphill$he <- function(p) diag(c(1e-8, 1e-8))
  uphill$gr <- function(p) -p
  out <- opal:::.opal_newton_polish(uphill, c(a = 1, b = 1), max_halvings = 5L)
  expect_identical(out$stopped, "no_decrease")
  expect_identical(out$par, c(a = 1, b = 1))
})

test_that("Newton polish takes the quickstart fit far below the gradient tolerance", {
  skip_on_cran()
  inputs <- opaka_inputs()
  obj <- opaka_obj(inputs)
  opt <- suppressWarnings(fit_quickstart(obj, inputs$parameters))
  bounds <- get_bounds(obj, inputs$parameters)
  out <- opal:::.opal_newton_polish(obj, opt$par, bounds$lower, bounds$upper)
  expect_identical(out$stopped, "target")
  expect_lt(out$max_gradient_after, 1e-6)
  expect_lte(out$objective_after, opt$objective + 1e-10)
  expect_true(all(out$par >= bounds$lower & out$par <= bounds$upper))
  expect_identical(names(out$par), names(opt$par))
})

test_that("opal_fit() takes Newton steps only when asked", {
  skip_on_cran()
  inputs <- opaka_inputs()
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  plain <- suppressWarnings(opal_fit(x, check = FALSE))
  expect_null(plain$fit$diagnostics$optimisation$newton)
  expect_identical(plain$fit$opt$par,
                   plain$fit$diagnostics$optimisation$passes[[2L]]$par)

  polished <- suppressWarnings(opal_fit(x, newton_steps = 5L))
  newton <- polished$fit$diagnostics$optimisation$newton
  expect_identical(newton$stopped, "target")
  expect_gte(newton$steps, 1L)
  expect_lte(polished$fit$opt$objective, plain$fit$opt$objective + 1e-10)
  expect_match(polished$fit$opt$message, "Newton polish")
  expect_true(polished$validation$fit$passes)
  expect_lt(polished$validation$fit$metrics$max_gradient, 1e-6)
  expect_equal(opal_rtmb(polished, fresh = TRUE)$fn(polished$fit$opt$par),
               polished$fit$opt$objective)

  expect_error(opal_fit(x, newton_steps = -1), "non-negative integer")
  expect_error(opal_fit(x, newton_steps = 1.5), "non-negative integer")
})

test_that("opal_fit() leaves random-effect fits unchanged with newton_steps", {
  x <- small_opal_object(random = TRUE)
  fit_warnings <- function(...) {
    messages <- character()
    fit <- withCallingHandlers(opal_fit(x, check = FALSE, ...), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(fit = fit, warnings = messages)
  }
  plain <- fit_warnings()
  expect_false(any(grepl("newton_steps", plain$warnings)))
  plain <- plain$fit
  asked <- fit_warnings(newton_steps = 3L)
  expect_true(any(grepl("`newton_steps` is ignored for models with random effects",
                        asked$warnings, fixed = TRUE)))
  asked <- asked$fit
  newton <- asked$fit$diagnostics$optimisation$newton
  expect_identical(newton$stopped, "random_effects")
  expect_identical(newton$steps, 0L)
  expect_identical(asked$fit$opt$par, plain$fit$opt$par)
  expect_identical(asked$fit$opt$objective, plain$fit$opt$objective)
  expect_identical(asked$fit$opt$message, plain$fit$opt$message)
})

test_that("the bundled Opakapaka fit passes the fit check with margin", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(
    system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")
  ))
  checked <- opal_check(fit, scope = "fit")
  expect_true(checked$validation$fit$passes)
  expect_lt(checked$validation$fit$metrics$max_gradient, 1e-5)
})
