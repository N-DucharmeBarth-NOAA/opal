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
