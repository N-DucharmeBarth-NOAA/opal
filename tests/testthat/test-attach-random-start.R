test_that("opal_fit's attach starts its inner optimisations from the fitted modes", {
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
                                         random_start = modes), "mock"),
    "retrying from the fitted random effects")
  expect_length(starts, 2L)
  expect_equal(starts[[1]], rep(0, length(random)))
  expect_equal(starts[[2]], modes)
  # no retry without a start (the public function), and no retry of a length error
  starts <- list()
  expect_error(opal_attach_fit(x, opt, check = FALSE), "mock")
  expect_length(starts, 1L)
  expect_error(opal:::.opal_attach_fit(x, opt, check = FALSE,
                                       random_start = modes[-1]), "length")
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
