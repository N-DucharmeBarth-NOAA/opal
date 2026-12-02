atomic_matmul_pair <- function(build) {
  previous <- options(opal.atomic_matmul = FALSE)
  on.exit(options(previous))
  scalar <- build()
  options(opal.atomic_matmul = NULL)
  list(scalar = scalar, atomic = build())
}

# Number of operations on an object's objective tape.
tape_size <- function(obj) {
  info <- get("InfoADFunObject", asNamespace("RTMB"))
  .Call(info, obj$env$ADFun$ptr)$opstack_size
}

# The option must change the taping, otherwise every comparison below would
# compare two atomic tapes.
expect_scalar_and_atomic_tapes <- function(pair) {
  expect_lt(tape_size(pair$atomic), tape_size(pair$scalar))
}

# Compare at `par` and at three perturbed vectors in independent directions.
# obj$report() evaluates the model without a tape, so the report comparison
# checks the numeric path of .opal_matmul() only.
expect_atomic_matmul_agreement <- function(pair, par, report = TRUE,
                                           scale = 0.02) {
  i <- seq_along(par)
  for (k in 0:3) {
    p <- par + if (k == 0) 0 else scale * sin(k * i + k)
    f0 <- pair$scalar$fn(p)
    expect_true(is.finite(f0))
    expect_equal(pair$atomic$fn(p), f0, tolerance = 1e-12)
    g0 <- pair$scalar$gr(p)
    g1 <- pair$atomic$gr(p)
    expect_lt(max(abs(g1 - g0)) / (1 + max(abs(g0))), 1e-10)
    if (report) {
      expect_equal(pair$atomic$report(p), pair$scalar$report(p),
                   tolerance = 1e-12)
    }
  }
}

test_that("atomic matmul restores RTMB tape settings, including on error", {
  previous <- options(opal.atomic_matmul = NULL)
  on.exit(options(previous), add = TRUE)
  config <- RTMB::TapeConfig(list(matmul = "NA"))
  on.exit(RTMB::TapeConfig(list(matmul = config$matmul)), add = TRUE)
  RTMB::TapeConfig(list(matmul = "plain"))
  initial <- RTMB::TapeConfig(list(matmul = "NA"))
  product <- opal:::.opal_matmul
  expect_identical(product(1:2, diag(2)), (1:2) %*% diag(2))
  expect_identical(RTMB::TapeConfig(list(matmul = "NA")), initial)
  expect_error(product(1:2, diag(3)), "non-conformable")
  expect_identical(RTMB::TapeConfig(list(matmul = "NA")), initial)
})

test_that("atomic length composition products preserve bundled fits and derivatives", {
  for (file in c("opaka_quickstart_fit.rds", "io_yft_age_sf_fit.rds")) {
    fit <- suppressWarnings(opal_read(
      system.file("extdata", file, package = "opal"), strict = FALSE
    ))
    # Both files represent complete fits, not the initial benchmark inputs.
    pair <- atomic_matmul_pair(function() {
      suppressWarnings(opal_rtmb(fit, fresh = TRUE))
    })
    p <- fit$fit$opt$par
    expect_identical(names(pair$atomic$par), names(p))
    expect_scalar_and_atomic_tapes(pair)
    expect_atomic_matmul_agreement(pair, p)

    if (file == "opaka_quickstart_fit.rds") {
      expect_equal(pair$atomic$he(p), pair$scalar$he(p), tolerance = 1e-8)
    } else {
      # 2.88 million operations with scalar taping (issue #172).
      expect_gt(tape_size(pair$scalar), 2.5e6)
      expect_lt(tape_size(pair$atomic), 1.2e6)
    }

    parameters <- pair$scalar$env$parList(p)
    unmapped <- atomic_matmul_pair(function() {
      suppressWarnings(RTMB::MakeADFun(
        cmb(opal_model, fit$data), parameters, map = list(), silent = TRUE
      ))
    })
    expect_gt(length(unmapped$atomic$par), length(p))
    expect_scalar_and_atomic_tapes(unmapped)
    expect_atomic_matmul_agreement(unmapped, unmapped$scalar$par, report = FALSE)
  }
})

test_that("atomic weight composition products agree on legacy and scheme paths", {
  d <- synth_full_data(wf_switch = 1L, lf_switch = 0L)
  d$wf_n_f <- d$n_wf
  legacy <- atomic_matmul_pair(function() synth_obj(d))
  expect_scalar_and_atomic_tapes(legacy)
  expect_atomic_matmul_agreement(legacy, legacy$scalar$par)

  d$wf_rebin_s <- list(d$wf_rebin_matrix)
  d$wf_scheme <- rep(1L, d$n_wf)
  d$wf_nbins_i <- rep(d$n_wt, d$n_wf)
  schemes <- atomic_matmul_pair(function() synth_obj(d))
  expect_scalar_and_atomic_tapes(schemes)
  expect_atomic_matmul_agreement(schemes, schemes$scalar$par)
})
