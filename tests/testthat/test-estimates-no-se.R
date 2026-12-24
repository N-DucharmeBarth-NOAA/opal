# opal_estimates() says when the standard errors it was asked for cannot be
# used (#388).

no_se_quiet <- function(x) suppressMessages(suppressWarnings(x))

# small_opal_object()'s data with the parameters named in `free` estimated as
# well as log_B0 (log_B0 alone has a well-determined optimum).
no_se_obj <- function(free = character()) {
  data <- make_opal_fit_data()
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  map <- make_opal_fit_map(parameters)
  for (name in free) map[[name]] <- NULL
  no_se_quiet(opal_build(opal_obj(data, parameters, map)))
}

# A fit attached at `par` (no optimisation, no check).
no_se_at <- function(x, par, check = FALSE) {
  obj <- opal_rtmb(x)
  start <- obj$par
  start[] <- par
  opt <- list(par = start, objective = as.numeric(obj$fn(start)), convergence = 0L,
              message = "test")
  no_se_quiet(opal_attach_fit(x, opt, check = check))
}

# log_B0, log_h, log_cpue_q at a point that is no minimum: the Hessian has
# negative eigenvalues and can be inverted.
no_se_indefinite <- function(check = FALSE) {
  no_se_at(no_se_obj(c("log_h", "log_cpue_q")), c(16, log(0.75), 0), check = check)
}

# log_wf_tau without weight compositions: a flat parameter, a singular Hessian.
no_se_singular <- function() {
  no_se_at(no_se_obj("log_wf_tau"), c(14.52, 0, 0))
}

# The optimum of log_B0 and log_cpue_q.
no_se_good <- function(...) {
  no_se_quiet(opal_fit(no_se_obj("log_cpue_q"), check = FALSE, newton_steps = 5L, ...))
}

no_se_sdreport <- function(fit) {
  no_se_quiet(RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par))
}

# The message of the class, and its text.
no_se_message <- function(code, class) {
  text <- NULL
  value <- withCallingHandlers(code, message = function(m) {
    if (inherits(m, class)) {
      text <<- c(text, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  })
  list(value = value, text = text)
}

# The `bounds = ` code the message prints, run on `fit`.
no_se_bounds <- function(text, fit) {
  code <- regmatches(text, regexpr("lapply\\(fit\\$bounds, .*?\\]\\)", text, perl = TRUE))
  eval(parse(text = code), list(fit = fit))
}

# The `init = ` values the message prints, in the order it names the parameters.
no_se_inits <- function(text) {
  as.numeric(regmatches(text, gregexpr("(?<=init = )[-0-9.e+]+", text, perl = TRUE))[[1L]])
}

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

# The optimum with log_cpue_q's upper bound below it: held, with a clear gradient.
no_se_bounded <- function() {
  x <- no_se_good()
  bounds <- x$bounds
  bounds$upper[["log_cpue_q"]] <- -0.05
  parameters <- x$fit$parameters
  parameters$log_cpue_q <- -0.1
  bounded <- no_se_quiet(opal_build(opal_update(x, parameters = parameters, bounds = bounds)))
  no_se_quiet(opal_fit(bounded, check = FALSE, newton_steps = 5L))
}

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
    expect_match(z$text, "estimate = FALSE", fixed = TRUE)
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

# `fit` with the bound of its estimate `i` moved onto the estimate, on the side
# its gradient points out of.
no_se_park <- function(fit, i) {
  par <- fit$fit$opt$par
  gradient <- as.vector(opal_rtmb(fit)$gr(par))
  side <- if (gradient[i] < 0) "upper" else "lower"
  bounds <- fit$bounds
  bounds[[side]][i] <- par[[i]]
  parked <- no_se_quiet(opal_update(fit, parameters = fit$fit$parameters, bounds = bounds))
  list(fit = no_se_quiet(opal_attach_fit(parked, fit$fit$opt, check = FALSE)), side = side)
}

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

test_that("summary() says why where the stored fit check knows", {
  unchecked <- no_se_indefinite()
  expect_false(summary(unchecked)$hessian_not_pd)
  expect_output(print(unchecked), "Fit check: not run  |", fixed = TRUE)
  checked <- no_se_indefinite(check = TRUE)
  expect_true(summary(checked)$hessian_not_pd)
  expect_identical(summary(checked)$checks$fit, "failed")
  expect_output(print(checked), "Fit check: failed (Hessian not positive definite)",
                fixed = TRUE)
  both <- suppressWarnings(opal_check(no_se_park(unchecked, 1L)$fit))
  expect_output(print(both),
                "Fit check: failed \\(Hessian not positive definite; at bounds: log_B0\\)")
  good <- suppressWarnings(opal_check(no_se_good()))
  expect_output(print(good), "Fit check: passed  |", fixed = TRUE)
})

# A fit of the configured model with the rows written by `bound` held at a bound.
no_se_fit_cfg <- function(cfg) {
  obj <- no_se_quiet(opal_build(opal_obj(no_se_quiet(opal_setup(cfg)))))
  no_se_quiet(opal_fit(obj, check = FALSE, newton_steps = 10L))
}

# Follow the printed advice for a configured model, both ways, and expect
# standard errors: `key` are the arguments of parameter_values() for the row.
no_se_follow <- function(cfg, key, block, element) {
  fit <- no_se_fit_cfg(cfg)
  z <- no_se_message(opal_estimates(fit), "opal_estimates_at_bound")
  expect_length(z$text, 1L)
  expect_true(all(is.na(z$value$se)))
  expect_identical(sum(z$value$at_bound %in% TRUE), 1L)
  expect_match(z$text, "parameter_values(..., init = <the bound>, estimate = FALSE)",
               fixed = TRUE)
  init <- no_se_inits(z$text)
  expect_length(init, 1L)
  # With a configuration.
  fixed <- do.call(parameter_values, c(list(cfg), key, list(init = init, estimate = FALSE)))
  refit <- no_se_fit_cfg(fixed)
  expect_no_message(e <- opal_estimates(refit))
  expect_true(all(is.finite(e$se)))
  expect_identical(nrow(e), nrow(z$value) - 1L)
  # The model is the one at the bound: the same objective.
  expect_equal(refit$fit$opt$objective, fit$fit$opt$objective, tolerance = 1e-6)
  # By the map: the fitted value, NA in the map, and out of `bounds`.
  map <- fit$map
  level <- if (is.null(map[[block]])) seq_along(fit$parameters[[block]]) else {
    as.integer(map[[block]])
  }
  level[element] <- NA
  map[[block]] <- factor(level)
  bounds <- no_se_bounds(z$text, fit)
  mapped <- no_se_quiet(opal_update(fit, parameters = fit$fit$parameters, map = map,
                                    bounds = bounds))
  mapped <- no_se_quiet(opal_fit(opal_build(mapped), check = FALSE, newton_steps = 10L))
  expect_no_message(e <- opal_estimates(mapped))
  expect_true(all(is.finite(e$se)))
}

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
  expect_false(summary(good)$hessian_not_pd)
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
