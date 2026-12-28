# What the tapes built from an opal_obj share (.opal_make_tape(), #301): prior
# weights from the object's map, the object's `makeadfun_args`, and the values given.

test_that("a phase tape takes mapped-only prior weights from the object's map", {
  x <- small_opal_object()
  data <- x$data
  index <- function(name) which(names(x$parameters) == name)
  # log_B0 is estimated, log_h is fixed by the object's map.
  data$priors <- list(
    log_B0 = list(type = "normal", par1 = 14, par2 = 1, index = index("log_B0")),
    log_h = list(type = "normal", par1 = 2, par2 = 1, index = index("log_h")))
  data$lambdas <- list(prior_mapped_only = TRUE)
  x <- opal_update(x, data = data)
  lp_prior <- opal_rtmb(x)$report()$lp_prior
  expect_equal(lp_prior, -stats::dnorm(x$parameters$log_B0, 14, 1, log = TRUE))
  map <- x$map
  map$log_B0 <- factor(NA)
  phase <- opal:::.opal_phase_runtime(x, x$parameters, map)
  expect_false("log_B0" %in% names(phase$par))
  expect_equal(phase$report()$lp_prior, lp_prior)
})

test_that("the object's, a phase's and the joint MCMC tape get makeadfun_args", {
  x <- small_opal_object(random = TRUE)
  x <- opal_update(x, makeadfun_args = list(inner.control = list(maxit = 7)))
  runtime <- opal_rtmb(x)
  expect_identical(runtime$env$inner.control$maxit, 7)
  phase <- opal:::.opal_phase_runtime(x, x$parameters, x$map)
  expect_identical(phase$env$inner.control$maxit, 7)
  # Only the object's own tape integrates over the random effects.
  expect_length(runtime$env$random, 2L)
  expect_false("rdev_y" %in% names(runtime$par))
  expect_length(phase$env$random, 0L)
  expect_identical(sum(names(phase$par) == "rdev_y"), 2L)
  captured <- NULL
  capture <- function(obj, ...) {
    captured <<- list(random = obj$env$random, maxit = obj$env$inner.control$maxit)
    stop("captured")
  }
  suppressMessages(expect_warning(opal_mcmc(x, sampler = capture), "captured"))
  expect_length(captured$random, 0L)
  expect_identical(captured$maxit, 7)
})

test_that("the joint MCMC tape of a fitted object starts at the fit, not at the start values", {
  x <- small_opal_object(random = TRUE)
  data <- x$data
  data$cpue_data$value <- c(1.35, 0.72)  # a contrast that moves the random effects
  x <- suppressWarnings(suppressMessages(opal_fit(opal_update(x, data = data), check = FALSE)))
  start <- NULL
  capture <- function(obj, ...) {
    start <<- obj$env$last.par.best
    stop("captured")
  }
  suppressMessages(expect_warning(opal_mcmc(x, sampler = capture), "captured"))
  estimated <- c(unique(names(x$fit$opt$par)), x$random)
  for (name in estimated) {
    expect_equal(unname(start[names(start) == name]), as.vector(x$fit$parameters[[name]]),
                 tolerance = 1e-8)
  }
  # The fit is away from the start values, so the two cannot be confused.
  moved <- vapply(estimated, function(name) {
    max(abs(x$fit$parameters[[name]] - x$parameters[[name]]))
  }, numeric(1L))
  expect_gt(min(moved), 0.01)
})

test_that("the fixed deviations are recorded on the object's own tape only; silent is passed on", {
  x <- small_opal_object(random = TRUE)
  map <- x$map
  map$rdev_y <- factor(c(1, NA))
  x <- opal_update(x, map = map)
  recorded <- function(tape) environment(attr(tape$env$data, "func"))$d$fixed_deviations
  runtime <- opal:::.opal_obj_make_runtime(x, silent = FALSE, check = FALSE)
  expect_identical(recorded(runtime), opal:::.opal_fixed_deviations(x$map, x$parameters, x$random))
  expect_false(is.null(recorded(runtime)))
  expect_false(runtime$env$silent)
  phase <- opal:::.opal_phase_runtime(x, x$parameters, x$map)
  expect_null(recorded(phase))
  expect_true(phase$env$silent)
  joint <- NULL
  capture <- function(obj, ...) {
    joint <<- obj
    stop("captured")
  }
  suppressMessages(expect_warning(opal_mcmc(x, sampler = capture), "captured"))
  expect_true("rdev_y" %in% names(joint$par))
  expect_null(recorded(joint))
})
