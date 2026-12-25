# The reference fits with random effects and MCMC of the Indian Ocean yellowfin model
# (#340), in small: dev/vignettes/io-yft-random-effects.qmd has the full ones, and
# data-raw/generate-io-yft-random-effects-reference.R (stage test-reference) made the
# stored values. The tolerances are far below what a change of the model would give (the
# recruitment terms alone move the objective by units), and above what another compiler
# or BLAS gives.

io_yft_re_reference <- function() {
  readRDS(test_path("_reference", "io-yft-random-effects.rds"))
}

# The model is set up once for the file (17 of its 60 s).
io_yft_re_shared <- new.env(parent = emptyenv())
io_yft_re_model <- function() {
  if (is.null(io_yft_re_shared$x)) io_yft_re_shared$x <- io_yft_re_object()
  io_yft_re_shared$x
}

# RTMB's tape of the random-effect Hessian is much smaller with this option.
local_compressed_hessian <- function(env = parent.frame()) {
  old <- TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
  utils::capture.output(TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB"))
  withr::defer(utils::capture.output(
    TMB::config(tmbad.sparse_hessian_compress = old, DLL = "RTMB")), envir = env)
}

test_that("the Laplace objective of the yellowfin model is the stored one (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  local_compressed_hessian()
  reference <- io_yft_re_reference()
  laplace <- io_yft_re_laplace(io_yft_re_model(), reference)
  expect_identical(laplace$random, 20L)
  expect_equal(laplace$objective, reference$laplace$objective, tolerance = 1e-8)
  # the gradient's largest element is about 160
  expect_lt(max(abs(laplace$gradient - reference$laplace$gradient)), 1e-3)
})

test_that("the log posterior and a short NUTS chain are the stored ones (extended)", {
  skip_on_cran()
  skip_unless_extended()
  skip_if_not_installed("SparseNUTS")
  skip_if_not_installed("StanEstimators")
  io_yft_require_article()
  reference <- io_yft_re_reference()
  obj <- suppressWarnings(opal_rtmb(io_yft_re_model()))
  values <- t(apply(reference$draws, 1L, function(p) {
    report <- obj$report(p)
    c(objective = obj$fn(p), B0 = report$B0, depletion = io_yft_terminal_depletion(report))
  }))
  expect_equal(values, reference$draw_values, tolerance = 1e-8)

  # MSY quantities at the first draw. optimise() finds U_MSY within about 1e-9, but the yield
  # is flat there, so another platform may stop a little further away.
  msy <- io_yft_re_msy(io_yft_re_model(), obj, reference$draws[1L, ], reference$fleet_weights)
  expect_equal(msy, reference$msy, tolerance = 1e-6)

  # Same seed, start and metric. Rounding differences grow along a chain, so the draws are
  # compared in posterior standard deviations and with a wide tolerance. A new version of
  # SparseNUTS, StanEstimators or Stan may change the draws without an error in opal: check
  # that the expectations above still pass, then store them again (stage test-reference).
  nuts <- io_yft_re_nuts(obj, reference)
  expect_equal(nuts$sampler$n_leapfrog__, reference$nuts$sampler$n_leapfrog__)
  expect_equal(nuts$sampler$divergent__, reference$nuts$sampler$divergent__)
  sd <- sqrt(reference$metric)
  p <- seq_along(sd)
  difference <- sweep(nuts$draws[, p] - reference$nuts$draws[, p], 2L, sd, "/")
  expect_lt(max(abs(difference)), 1e-3)
})
