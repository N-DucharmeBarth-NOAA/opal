# Needs part B2 (`301-fits`).
# Topic 7: global settings are left as they were (ENGINE-SPEC R8; design section 5).

s301_settings <- function() {
  list(tape = RTMB::TapeConfig(), tmb = TMB::config(DLL = "RTMB"))
}

s301_random_config <- function(...) {
  free <- c("B0", "catchability", "recruitment_deviation")
  cfg <- s301_lognormal(s301_config(estimate = free, rec_lambda = 1, ...), "B0", 800, 0.5)
  s301_random(s301_quiet(parameter_values(cfg, "B0", lower = 350)))
}

s301_compress <- function(value) TMB::config(tmbad.sparse_hessian_compress = value, DLL = "RTMB")

test_that("a build, a fit and a check put every global setting back (R8)", {
  withr::defer(s301_compress(0))
  # With both values: a program that always writes 0 at the end passes with the default only.
  for (compress in 0:1) {
    s301_compress(compress)
    before <- s301_settings()
    expect_equal(as.numeric(before$tmb$tmbad.sparse_hessian_compress), compress)
    opal_clear_cache()
    x <- s301_quiet(opal_build(s301_object(s301_random_config())))
    expect_identical(s301_settings(), before, info = "build")
    opal_rtmb(x, fresh = TRUE)$fn()
    expect_identical(s301_settings(), before, info = "first value")
    fit <- s301_fit(x, newton_steps = 0L)
    expect_identical(s301_settings(), before, info = "fit")
    s301_quiet(opal_check(fit))
    opal_report(fit)
    expect_identical(s301_settings(), before, info = "check and report")
    s301_fit(s301_config())
    expect_identical(s301_settings(), before, info = "without random effects")
  }
})

test_that("a build that fails puts them back too (R8)", {
  withr::defer(s301_compress(0))
  # An SD of 1e-200 is allowed, and its square is 0: the objective is not finite.
  broken <- s301_object(s301_random_config(sd = 1e-200))
  for (compress in 0:1) {
    s301_compress(compress)
    before <- s301_settings()
    expect_error(s301_quiet(opal_build(broken)), class = "opal_inner_failed")
    expect_identical(s301_settings(), before)
    expect_error(s301_quiet(opal_fit(broken)), class = "opal_inner_failed")
    expect_identical(s301_settings(), before)
  }
})

test_that("a matrix product that the caller has set is put back, not the usual one (R8)", {
  usual <- RTMB::TapeConfig()[["matmul"]]
  withr::defer(RTMB::TapeConfig(matmul = usual))
  # The engine itself uses "atomic"; RTMB has these two.
  for (matmul in c("atomic", "plain")) {
    RTMB::TapeConfig(matmul = matmul)
    before <- s301_settings()
    expect_identical(as.character(before$tape[["matmul"]]), matmul)
    opal_clear_cache()
    x <- s301_quiet(opal_build(engine_quiet(
      opal_obj(opal_setup(engine_config(), engine = "event_walk")))))
    expect_identical(s301_settings(), before, info = "build")
    opal_rtmb(x, fresh = TRUE)$gr()
    expect_identical(s301_settings(), before, info = "gradient")
    s301_fit(s301_config())
    expect_identical(s301_settings(), before, info = "fit")
  }
})

# Section 5 also says that the compression cannot be switched off. That needs the settings that
# a build puts back (R8), so it is checked with them in part B2, not here.
test_that("the compression changes neither the objective nor its gradient (section 5)", {
  withr::defer(s301_compress(0))
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  # A bare tape without the compression is the reference.
  s301_compress(0)
  tape <- s301_tape(joint, random = "rdev_y")
  p <- c(log_B0 = log(700), log_cpue_q = 0.1)
  value <- as.numeric(tape$fn(p))
  gradient <- stats::setNames(as.numeric(tape$gr(p)), names(p))
  for (compress in 0:1) {
    s301_compress(compress)
    opal_clear_cache()
    x <- s301_quiet(opal_build(s301_object(s301_random_config())))
    r <- opal_rtmb(x, fresh = TRUE)
    at <- p[names(r$par)]
    # In absolute terms, for each number.
    expect_lt(abs(as.numeric(r$fn(at)) - value), 1e-9)
    expect_length(r$gr(at), 2L)
    expect_lt(max(abs(as.numeric(r$gr(at)) - gradient[names(at)])), 1e-7)
  }
})
