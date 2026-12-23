# Specification tests of #379, point 3: a default prior moves with a new `init`
# (id `verb_prior_moved`); a prior the user set stays. Written from the issue
# and the accepted design only.

spec379_prior_columns <- c("prior", "prior_par1", "prior_par2", "prior_lambda")

spec379_priors_of <- function(cfg, parameter) {
  r <- spec379_rows(cfg, parameter)[, spec379_prior_columns]
  row.names(r) <- NULL
  r
}

# The priors the default rule writes for the rows' present `init`.
spec379_rule <- function(cfg, parameter) {
  p <- cfg$parameters
  i <- p$parameter == parameter
  p$prior[i] <- "none"
  p$prior_par1[i] <- p$prior_par2[i] <- NA_real_
  p$prior_lambda[i] <- 1
  cfg$parameters <- opal:::.opal_default_priors(p, 1, cfg)$rows
  spec379_priors_of(cfg, parameter)
}

test_that("every selectivity slot kind is rewritten by the default rule", {
  cfg <- spec379_quiet(form(spec379_config(), "selectivity_length", "ll", "double_normal"))
  p <- cfg$parameters
  i <- p$parameter == "selectivity" & p$version == "ll"
  expect_identical(sort(unique(p$prior[i])), c("logitnormal", "lognormal", "normal"))
  new <- c(60, 0.2, 25, 12, 0.05, 0.1)
  out <- spec379_capture(
    parameter_values(cfg, "selectivity", version = "ll", init = new), "verb_prior_moved")
  expect_identical(out$n, 1L)
  expect_equal(spec379_priors_of(out$value, "selectivity"),
               spec379_rule(out$value, "selectivity"))
  expect_equal(out$value$parameters$prior_par1[i], new, tolerance = 1e-10)
})

test_that("several rows with different old centres get their own new ones", {
  cfg <- spec379_config()
  first <- spec379_quiet(parameter_values(cfg, "length_comp_theta", init = c(2, 3, 4)))
  expect_identical(spec379_rows(first, "length_comp_theta")$prior_par1, c(2, 3, 4))
  out <- spec379_capture(parameter_values(first, "length_comp_theta", init = c(5, 6, 7)),
                         "verb_prior_moved")
  expect_identical(out$n, 1L)
  expect_match(out$text, "'ll'", fixed = TRUE)
  expect_match(out$text, "'survey'", fixed = TRUE)
  expect_identical(spec379_rows(out$value, "length_comp_theta")$prior_par1, c(5, 6, 7))
  calls <- spec379_calls(out$text)
  expect_identical(length(calls), 1L)
  back <- spec379_run(calls, out$value)
  expect_equal(spec379_rows(back, "length_comp_theta")$prior_par1, c(2, 6, 7),
               tolerance = 1e-6)
})

test_that("a prior the user set stays, silently", {
  cfg <- spec379_config()
  old <- spec379_rows(cfg, "catchability")$init
  users <- list(
    priors(cfg, "catchability", prior = "lognormal", par1 = 5, par2 = 1.5),
    priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 0.5),
    priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5, lambda = 0.5),
    priors(cfg, "catchability", prior = "normal", par1 = "init", par2 = 1.5),
    priors(cfg, "catchability", prior = "none"))
  for (user in users) {
    out <- spec379_capture(parameter_values(user, "catchability", init = 2 * old),
                           "verb_prior_moved")
    expect_identical(out$n, 0L)
    expect_identical(spec379_priors_of(out$value, "catchability"),
                     spec379_priors_of(user, "catchability"))
  }
})

test_that("no `init`, no move", {
  cfg <- spec379_config()
  out <- spec379_capture(
    parameter_values(cfg, "catchability", lower = 0.01, upper = 100, phase = 2),
    "verb_prior_moved")
  expect_identical(out$n, 0L)
  expect_identical(spec379_priors_of(out$value, "catchability"),
                   spec379_priors_of(cfg, "catchability"))
})
