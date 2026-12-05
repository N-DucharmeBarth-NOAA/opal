# Issue #181: opal_attach_fit(diagnostics = ).

attach_point <- function(x) {
  object <- opal_rtmb(x, fresh = TRUE)
  list(par = object$par, objective = as.numeric(object$fn(object$par)),
       convergence = 0L, message = "external")
}

test_that("opal_attach_fit() stores diagnostics and they survive save and read", {
  x <- opal_build(small_opal_object())
  diagnostics <- list(optimisation = list(optimiser = "custom", elapsed = c(1.5, 0.25),
                                          gradient = c(a = 1e-4, b = -2e-5)),
                      starts = data.frame(start = 1:2, objective = c(10, 11)))
  attached <- opal_attach_fit(x, attach_point(x), check = FALSE,
                              diagnostics = diagnostics)
  expect_identical(attached$fit$diagnostics, diagnostics)
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(attached, file)
  expect_identical(opal_read(file)$fit$diagnostics, diagnostics)

  # Diagnostics are not part of the fit identity.
  plain <- opal_attach_fit(x, attach_point(x), check = FALSE)
  expect_identical(plain$fit$diagnostics, list())
  expect_identical(plain$identity, attached$identity)

  # Reattaching replaces the diagnostics rather than merging them.
  again <- opal_attach_fit(attached, attached$fit$opt, check = FALSE,
                           diagnostics = list(note = "second"))
  expect_identical(again$fit$diagnostics, list(note = "second"))
})

test_that("opal_attach_fit() rejects invalid diagnostics", {
  x <- opal_build(small_opal_object())
  opt <- attach_point(x)
  expect_error(opal_attach_fit(x, opt, check = FALSE, diagnostics = 1),
               "`diagnostics` must be a list")
  expect_error(opal_attach_fit(x, opt, check = FALSE, diagnostics = list(1, 2)),
               "non-empty, unique names")
  expect_error(opal_attach_fit(x, opt, check = FALSE,
                               diagnostics = list(a = 1, a = 2)),
               "non-empty, unique names")
  expect_error(opal_attach_fit(x, opt, check = FALSE,
                               diagnostics = list(f = function() 1)),
               "non-portable")
})

test_that("opal_fit() records its optimisation diagnostics through opal_attach_fit()", {
  fitted <- opal_fit(small_opal_object(), n_passes = 2L, check = FALSE)
  diagnostics <- fitted$fit$diagnostics
  expect_identical(names(diagnostics), "optimisation")
  expect_identical(names(diagnostics$optimisation)[1:2], c("n_passes", "passes"))
  expect_identical(diagnostics$optimisation$n_passes, 2L)
  expect_length(diagnostics$optimisation$passes, 2L)
  expect_identical(fitted$fit$opt$par, diagnostics$optimisation$passes[[2L]]$par)

  polished <- opal_fit(small_opal_object(), n_passes = 1L, newton_steps = 2L,
                       check = FALSE)
  expect_identical(names(polished$fit$diagnostics$optimisation)[1:3],
                   c("n_passes", "passes", "newton"))
  expect_null(polished$fit$diagnostics$optimisation$newton$par)

  # A supplied start (#193) is recorded through the same argument.
  x <- small_opal_object()
  start <- opal_rtmb(opal_build(x))$par + 0.1
  started <- opal_fit(x, start = start, newton_steps = 1L, check = FALSE)
  record <- started$fit$diagnostics$optimisation
  expect_identical(names(record)[1:4], c("n_passes", "passes", "start", "newton"))
  expect_equal(record$start$par, start)
})
