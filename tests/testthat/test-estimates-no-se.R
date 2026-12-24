# opal_estimates() says when the standard errors it was asked for cannot be
# used (#388).

test_that("an indefinite Hessian that can be inverted is reported", {
  for (check in c(FALSE, TRUE)) {
    fit <- no_se_indefinite(check)
    if (check) expect_false(fit$validation$fit$metrics$positive_hessian)
    z <- no_se_message(opal_estimates(fit), "opal_estimates_hessian")
    # sdreport() itself gives some ordinary-looking values here; none is shown.
    raw <- no_se_quiet(summary(no_se_sdreport(fit), "fixed"))[, "Std. Error"]
    expect_true(any(is.finite(raw)) && anyNA(raw))
    expect_true(all(is.na(z$value$se)) && all(is.na(z$value$se_method)))
    expect_true(all(is.finite(z$value$estimate)))
    expect_length(z$text, 1L)
    expect_match(z$text, "not positive definite", fixed = TRUE)
    expect_match(z$text, sprintf("All %d standard errors are NA", nrow(z$value)), fixed = TRUE)
    expect_match(z$text, "opal_check()", fixed = TRUE)
  }
})

test_that("a given sdreport of a point that is no minimum is reported", {
  fit <- no_se_indefinite()
  report <- no_se_sdreport(fit)
  expect_false(report$pdHess)
  z <- no_se_message(opal_estimates(fit, sdreport = report), "opal_estimates_hessian")
  expect_length(z$text, 1L)
  expect_true(all(is.na(z$value$se)))
})

test_that("a singular Hessian is reported with no standard error at all", {
  fit <- no_se_singular()
  z <- no_se_message(opal_estimates(fit), "opal_estimates_hessian")
  expect_true(all(is.na(z$value$se)))
  expect_length(z$text, 1L)
  expect_match(z$text, sprintf("All %d standard errors are NA", nrow(z$value)), fixed = TRUE)
})

test_that("a failing sdreport() is reported", {
  fit <- no_se_good()
  local_mocked_bindings(.opal_estimates_sdreport = function(fit) stop("no tape here"),
                        .package = "opal")
  z <- no_se_message(opal_estimates(fit), "opal_estimates_no_se")
  expect_true(all(is.na(z$value$se)))
  expect_length(z$text, 1L)
  expect_match(z$text, "failed (no tape here)", fixed = TRUE)
})

test_that("no finite standard error with a positive-definite Hessian is reported", {
  fit <- no_se_good()
  report <- no_se_sdreport(fit)
  report$cov.fixed[] <- NaN
  expect_true(report$pdHess)
  z <- no_se_message(opal_estimates(fit, sdreport = report), "opal_estimates_no_se")
  expect_match(z$text, "gave no finite standard error", fixed = TRUE)
})

test_that("a good fit is quiet, also with a single NA standard error", {
  fit <- no_se_good()
  expect_no_message(e <- opal_estimates(fit))
  expect_false(anyNA(e$se))
  report <- no_se_sdreport(fit)
  report$cov.fixed[1L, 1L] <- NaN
  expect_no_message(e <- opal_estimates(fit, sdreport = report))
  expect_identical(sum(is.na(e$se)), 1L)
})

test_that("sdreport = FALSE is quiet", {
  expect_no_message(opal_estimates(no_se_indefinite(), sdreport = FALSE))
})

test_that("a parameter held at a bound: no standard errors, and the advice gives them", {
  fit <- no_se_bounded()
  report <- no_se_sdreport(fit)
  expect_true(report$pdHess)
  for (check in c(FALSE, TRUE)) {
    if (check) {
      fit <- suppressWarnings(opal_check(fit))
      expect_true(fit$validation$fit$passes)
    }
    expect_no_message(z <- no_se_message(opal_estimates(fit, sdreport = report),
                                         "opal_estimates_at_bound"))
    expect_length(z$text, 1L)
    expect_match(z$text, "log_cpue_q at its upper bound (engine value -0.05)", fixed = TRUE)
    expect_match(z$text, "bounds = lapply(fit$bounds, function(b) unname(b)[-2])", fixed = TRUE)
    expect_match(z$text, "opal_update() with parameters = fit$fit$parameters", fixed = TRUE)
    expect_no_match(z$text, "parameter_values", fixed = TRUE)
    expect_match(z$text, "given the fixed value", fixed = TRUE)
    expect_true(all(is.na(z$value$se)) && all(is.na(z$value$se_method)))
    expect_identical(z$value$at_bound, z$value$engine_name == "log_cpue_q")
  }
  # The advice, for a model without a configuration, with the printed `bounds`.
  bounds <- no_se_bounds(z$text, fit)
  map <- fit$map
  map$log_cpue_q <- factor(NA)
  fixed <- no_se_quiet(opal_build(opal_update(fit, parameters = fit$fit$parameters, map = map,
                                              bounds = bounds)))
  fixed <- no_se_quiet(opal_fit(fixed, check = FALSE, newton_steps = 5L))
  expect_no_message(e <- opal_estimates(fixed))
  expect_true(all(is.finite(e$se)))
})

test_that("a configured model names the parameter at its bound in table units", {
  fit <- spec348_attach(spec348_obj(spec348_config()))
  par <- fit$fit$opt$par
  # log_B0 parked on a bound.
  parked <- no_se_park(fit, match("log_B0", names(par)))
  fit <- parked$fit
  side <- parked$side
  z <- no_se_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)),
                     "opal_estimates_at_bound")
  expect_true(all(is.na(z$value$se)))
  b0 <- z$value[z$value$engine_name == "log_B0", ]
  expect_true(b0$at_bound)
  expect_match(z$text, sprintf("B0 (log_B0) at its %s bound (init = %s, in %s)", side,
                               format(exp(par[["log_B0"]]), digits = 10), b0$unit), fixed = TRUE)
})

test_that("a parameter held at a bound and a Hessian that is not positive definite: both", {
  x <- no_se_park(no_se_indefinite(), 1L)$fit
  seen <- character()
  e <- withCallingHandlers(opal_estimates(x), message = function(m) {
    seen <<- c(seen, class(m)[1L])
    invokeRestart("muffleMessage")
  })
  expect_identical(seen, c("opal_estimates_hessian", "opal_estimates_at_bound"))
  expect_true(all(is.na(e$se)))
})

test_that("several parameters at bounds: each named, their positions in the bounds code", {
  x <- no_se_indefinite()
  x <- no_se_park(no_se_park(x, 1L)$fit, 3L)$fit
  z <- no_se_message(suppressMessages(opal_estimates(x), classes = "opal_estimates_hessian"),
                     "opal_estimates_at_bound")
  expect_match(z$text, "parameters are held at a bound: log_B0 at its", fixed = TRUE)
  expect_match(z$text, ", log_cpue_q at its", fixed = TRUE)
  expect_identical(no_se_bounds(z$text, x), lapply(x$bounds, function(b) unname(b)[2L]))
})

test_that("the Hessian test leaves out a parameter held at a bound, as opal_check() does", {
  fit <- no_se_bounded()
  real <- opal:::.opal_hessian_pd
  blocks <- integer()
  local_mocked_bindings(.opal_hessian_pd = function(hessian) {
    blocks <<- c(blocks, nrow(as.matrix(hessian)))
    # As where the curvature of the held parameter is negative: the whole
    # Hessian fails the test, the free block passes it.
    if (nrow(as.matrix(hessian)) == 2L) list(positive = FALSE, method = "none") else real(hessian)
  }, .package = "opal")
  expect_no_message(no_se_message(opal_estimates(fit), "opal_estimates_at_bound"))
  expect_identical(blocks, 1L)
  # A current check's answer is used, and no Hessian is tested again.
  checked <- suppressWarnings(opal_check(fit))
  expect_true(checked$validation$fit$metrics$positive_hessian)
  blocks <- integer()
  expect_no_message(no_se_message(opal_estimates(checked), "opal_estimates_at_bound"))
  expect_length(blocks, 0L)
})

test_that("random effects: the fixed-effect Hessian decides", {
  x <- no_se_quiet(opal_build(small_opal_object(random = TRUE)))
  fit <- no_se_quiet(opal_fit(x, check = FALSE))
  expect_no_message(opal_estimates(fit))
  away <- fit$fit$opt
  away$par[] <- away$par + 1.5
  away$objective <- as.numeric(opal_rtmb(x)$fn(away$par))
  moved <- no_se_quiet(opal_attach_fit(x, away, check = FALSE))
  z <- no_se_message(opal_estimates(moved), "opal_estimates_hessian")
  expect_length(z$text, 1L)
  expect_true(any(z$value$effect == "random"))
  expect_true(all(is.na(z$value$se)))
})

test_that("summary() names every reason the stored fit check has", {
  unchecked <- no_se_indefinite()
  expect_identical(summary(unchecked)$failed_on, character())
  expect_output(print(unchecked), "Fit check: not run  |", fixed = TRUE)
  checked <- no_se_indefinite(check = TRUE)
  expect_identical(summary(checked)$failed_on, "Hessian not positive definite")
  expect_identical(summary(checked)$checks$fit, "failed")
  expect_output(print(checked),
                "Failed on: Hessian not positive definite", fixed = TRUE)
  both <- suppressWarnings(opal_check(no_se_park(unchecked, 1L)$fit))
  expect_output(print(both), "Fit check: failed \\(at bounds: log_B0\\)")
  expect_output(print(both), "Hessian not positive definite", fixed = TRUE)
  good <- suppressWarnings(opal_check(no_se_good()))
  expect_identical(summary(good)$failed_on, character())
  expect_output(print(good), "Fit check: passed  |", fixed = TRUE)
  # Several reasons at once.
  away <- no_se_at(no_se_obj("log_cpue_q"), c(14.5, 1))
  away <- suppressWarnings(opal_check(away))
  expect_output(print(away), "Failed on: gradient above 0.001", fixed = TRUE)
  # The optimiser.
  x <- no_se_good()
  opt <- x$fit$opt
  opt$convergence <- 1L
  stopped <- suppressWarnings(opal_attach_fit(x, opt))
  expect_identical(summary(stopped)$failed_on, "the optimiser did not report convergence")
})

test_that("following the advice works: a scalar", {
  cfg <- parameter_values(spec348_config(), "B0", init = 4000.123, lower = 3456.789123,
                          upper = 1e6)
  no_se_follow(cfg, list("B0"), "log_B0", 1L)
})

test_that("following the advice works: one element of par_sel", {
  cfg <- parameter_values(spec348_config(), "selectivity", version = "Long line A",
                          slot = "l50", init = 31, upper = 32)
  no_se_follow(cfg, list("selectivity", version = "Long line A", slot = "l50"), "par_sel", 1L)
})

test_that("following the advice works: a slot mirrored by another fleet", {
  cfg <- no_se_quiet(vary(spec348_config(), "selectivity_length", "1",
                          by = by_mirror("Long line A")))
  cfg <- parameter_values(cfg, "selectivity", version = "Long line A", slot = "l50",
                          init = 31, upper = 32)
  # The mirroring fleet's element shares the level, so it goes too.
  fit <- no_se_fit_cfg(cfg)
  level <- as.integer(fit$map$par_sel)
  no_se_follow(cfg, list("selectivity", version = "Long line A", slot = "l50"), "par_sel",
               which(level %in% level[1L]))
})

test_that("a given sdreport is judged by its own pdHess on an unchecked fit", {
  fit <- no_se_good()
  report <- no_se_sdreport(fit)
  report$pdHess <- FALSE
  expect_message(opal_estimates(fit, sdreport = report), class = "opal_estimates_hessian")
  # A current check decides instead.
  checked <- suppressWarnings(opal_check(fit))
  expect_no_message(opal_estimates(checked, sdreport = report))
})

# A fit so flat that a numerical Hessian calls it positive definite and the
# exact one does not.
test_that("nearly flat: a given numerical sdreport shows values until the fit is checked", {
  for (free in list(c("log_cpue_q", "log_cpue_omega"), c("log_k", "log_L2"),
                    c("cpue_creep", "log_cpue_q"))) {
    fit <- no_se_quiet(opal_fit(no_se_obj(free), check = FALSE, newton_steps = 5L))
    report <- no_se_sdreport(fit)
    expect_true(report$pdHess)
    # opal's own sdreport has the exact Hessian: blank without a check.
    z <- no_se_message(opal_estimates(fit), "opal_estimates_hessian")
    expect_true(all(is.na(z$value$se)))
    expect_no_message(e <- opal_estimates(fit, sdreport = report))
    expect_true(all(is.finite(e$se)))
    checked <- suppressWarnings(opal_check(fit))
    expect_false(checked$validation$fit$metrics$positive_hessian)
    for (given in list(NULL, report)) {
      z <- no_se_message(opal_estimates(checked, sdreport = given), "opal_estimates_hessian")
      expect_length(z$text, 1L)
      expect_true(all(is.na(z$value$se)))
    }
  }
})

test_that("opal's own sdreport is given opal_check()'s Hessian", {
  fit <- no_se_good()
  se <- opal_estimates(fit)$se
  real <- opal:::.opal_fit_hessian
  local_mocked_bindings(.opal_fit_hessian = function(obj, par) 4 * as.matrix(real(obj, par)),
                        .package = "opal")
  expect_equal(opal_estimates(fit)$se, se / 2, tolerance = 1e-6)
})

test_that("the Hessian is computed once, and not for a given sdreport", {
  fit <- no_se_good()
  report <- no_se_sdreport(fit)
  checked <- suppressWarnings(opal_check(fit))
  bad <- no_se_indefinite()
  real <- opal:::.opal_fit_hessian
  calls <- 0L
  local_mocked_bindings(.opal_fit_hessian = function(obj, par) {
    calls <<- calls + 1L
    real(obj, par)
  }, .package = "opal")
  for (x in list(fit, bad, checked)) {
    calls <- 0L
    no_se_quiet(opal_estimates(x))
    expect_identical(calls, 1L)
  }
  calls <- 0L
  opal_estimates(checked, sdreport = report)
  opal_estimates(fit, sdreport = report)
  expect_identical(calls, 0L)
})

test_that("a stale fit check is not used", {
  good <- no_se_good()
  bad <- no_se_indefinite(check = TRUE)
  expect_false(bad$validation$fit$metrics$positive_hessian)
  good$validation$fit <- bad$validation$fit
  expect_false(opal:::.opal_validation_current(good, "fit"))
  expect_identical(summary(good)$failed_on, character())
  expect_no_message(e <- opal_estimates(good))
  expect_true(all(is.finite(e$se)))
})

test_that("near a bound is not at it", {
  x <- no_se_good()
  par <- x$fit$opt$par
  gradient <- as.vector(opal_rtmb(x)$gr(par))
  # log_cpue_q 0.001 inside the bound its gradient points towards.
  bounds <- x$bounds
  side <- if (gradient[[2L]] < 0) "upper" else "lower"
  bounds[[side]][2L] <- par[[2L]] + if (side == "upper") 1e-3 else -1e-3
  near <- no_se_quiet(opal_update(x, parameters = x$fit$parameters, bounds = bounds))
  near <- no_se_quiet(opal_attach_fit(near, x$fit$opt, check = FALSE))
  expect_no_message(e <- opal_estimates(near))
  expect_true(all(is.finite(e$se)))
  expect_false(any(e$at_bound))
})

test_that("a stored 'not positive definite' is said although sdreport() fails", {
  fit <- no_se_indefinite(check = TRUE)
  local_mocked_bindings(.opal_estimates_sdreport = function(fit) stop("no tape here"),
                        .package = "opal")
  seen <- character()
  withCallingHandlers(opal_estimates(fit), message = function(m) {
    seen <<- c(seen, class(m)[1L])
    invokeRestart("muffleMessage")
  })
  expect_identical(seen, "opal_estimates_hessian")
})
