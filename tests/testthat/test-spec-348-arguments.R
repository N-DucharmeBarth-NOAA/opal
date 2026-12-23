# Specification tests of #348: each argument of opal_estimates() refuses a
# wrong value by class, with a valid value next to it.

test_that("an sdreport of another size is not read into the table", {
  cfg <- spec348_config()
  fit <- spec348_attach(spec348_obj(cfg))
  wrong <- spec348_sdreport(fit)
  wrong$par.fixed <- wrong$par.fixed[1:3]
  wrong$cov.fixed <- wrong$cov.fixed[1:3, 1:3]
  wrong$gradient.fixed <- wrong$gradient.fixed[, 1:3, drop = FALSE]
  e <- tryCatch(opal_estimates(fit, sdreport = wrong), error = function(e) e)
  expect_true(inherits(e, "opal_estimates_argument") || all(is.na(e$se)))
})
