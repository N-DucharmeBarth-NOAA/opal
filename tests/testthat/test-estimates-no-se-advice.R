# More of opal_estimates()' withheld standard errors (#388): what a given
# sdreport may be, the printed advice, and failing checks.

no_se_classes <- function(code) {
  seen <- character()
  value <- withCallingHandlers(code, message = function(m) {
    seen <<- c(seen, class(m)[1L])
    invokeRestart("muffleMessage")
  })
  list(value = value, seen = seen)
}

no_se_random <- function() {
  x <- no_se_quiet(opal_build(small_opal_object(random = TRUE)))
  no_se_quiet(opal_fit(x, check = FALSE))
}

no_se_ignored <- function(fit) {
  no_se_quiet(RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par,
                             ignore.parm.uncertainty = TRUE))
}

test_that("ignore.parm.uncertainty = TRUE: no standard error of zero for a fixed effect", {
  fit <- no_se_random()
  checked <- suppressWarnings(opal_check(fit))
  for (x in list(fit, checked)) {
    z <- no_se_classes(opal_estimates(x, sdreport = no_se_ignored(x)))
    fixed <- z$value$effect == "fixed"
    expect_true(all(is.na(z$value$se[fixed])) && all(is.na(z$value$se_method[fixed])))
    expect_true(all(z$value$se[!fixed] > 0))
    expect_identical(z$seen, character())
  }
  good <- no_se_good()
  z <- no_se_message(opal_estimates(good, sdreport = no_se_ignored(good)),
                     "opal_estimates_no_se")
  expect_match(z$text, "ignore.parm.uncertainty = TRUE", fixed = TRUE)
  expect_true(all(is.na(z$value$se)))
})

test_that("ignore.parm.uncertainty = TRUE says nothing about the Hessian", {
  x <- no_se_random()
  away <- x$fit$opt
  away$par[] <- away$par + 1.5
  away$objective <- as.numeric(opal_rtmb(x)$fn(away$par))
  moved <- no_se_quiet(opal_attach_fit(x, away, check = FALSE))
  report <- no_se_ignored(moved)
  expect_true(report$pdHess)
  z <- no_se_classes(opal_estimates(moved, sdreport = report))
  expect_identical(z$seen, "opal_estimates_hessian")
  expect_true(all(is.na(z$value$se)))
  # The same on a fit of fixed effects only.
  bad <- no_se_indefinite()
  z <- no_se_classes(opal_estimates(bad, sdreport = no_se_ignored(bad)))
  expect_identical(z$seen, "opal_estimates_hessian")
})

test_that("an sdreport of another fit is refused", {
  refused <- function(fit, report) {
    expect_error(opal_estimates(fit, sdreport = report), class = "opal_estimates_argument")
  }
  fit <- no_se_good()
  report <- no_se_sdreport(fit)
  # Other estimated parameters at the same values.
  other <- report
  names(other$par.fixed) <- c("log_B0", "log_wf_tau")
  refused(fit, other)
  # Another value of a parameter that is not estimated.
  other <- report
  # A copy: `env` is shared with `report`.
  parameters <- report$env$parameters
  attr(parameters$log_h, "shape") <- log(0.9)
  other$env <- list2env(list(parameters = parameters))
  refused(fit, other)
  # A point 1e-6 away.
  other <- report
  other$par.fixed[1L] <- other$par.fixed[1L] + 1e-6
  refused(fit, other)
  random <- no_se_random()
  other <- no_se_sdreport(random)
  names(other$par.random) <- rep("other", length(other$par.random))
  refused(random, other)
})

test_that("a true sdreport of the fit is accepted, also when saved and read", {
  for (fit in list(no_se_good(), no_se_random())) {
    file <- tempfile()
    saveRDS(list(fit = fit, report = no_se_sdreport(fit)), file)
    read <- readRDS(file)
    expect_no_message(e <- opal_estimates(read$fit, sdreport = read$report))
    expect_true(all(is.finite(e$se)))
  }
  configured <- spec348_quiet(opal_fit(spec348_obj(spec348_config()), check = FALSE))
  expect_no_error(no_se_quiet(opal_estimates(configured,
                                             sdreport = no_se_sdreport(configured))))
})

# `fit` of a configured model with the estimate of `engine` parked on a bound.
no_se_parked_cfg <- function(cfg, engine) {
  fit <- spec348_attach(spec348_obj(cfg))
  i <- match(engine, spec348_names(fit$fit$opt$par))
  no_se_park(fit, i)$fit
}

# The text of the at-bound message, whatever else is said.
no_se_bound_message <- function(code) no_se_message(suppressMessages(code,
  classes = "opal_estimates_hessian"), "opal_estimates_at_bound")$text

test_that("a given `cfg` puts the printed bound in table units", {
  cfg <- spec348_config()
  fit <- no_se_parked_cfg(cfg, "log_B0")
  bare <- no_se_quiet(opal_update(opal_obj(fit$data, fit$fit$parameters, fit$map),
                                  bounds = fit$bounds))
  bare <- no_se_quiet(opal_attach_fit(opal_build(bare), fit$fit$opt, check = FALSE))
  text <- no_se_bound_message(opal_estimates(bare, cfg, sdreport = spec348_sdreport(bare)))
  b0 <- exp(fit$fit$opt$par[["log_B0"]])
  expect_equal(no_se_inits(text), b0, tolerance = 1e-9)
  expect_match(text, "parameter_values(", fixed = TRUE)
  # Without `cfg` there is no table: the engine's value and the map's advice.
  text <- no_se_bound_message(opal_estimates(bare, sdreport = spec348_sdreport(bare)))
  expect_match(text, "engine value", fixed = TRUE)
  expect_match(text, "opal_update()", fixed = TRUE)
  expect_no_match(text, "parameter_values", fixed = TRUE)
  # With one the verb only.
  text <- no_se_bound_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
  expect_no_match(text, "opal_update", fixed = TRUE)
})

test_that("equal bounds: the side opal_check() names", {
  cfg <- parameter_values(spec348_config(), "B0", init = 4000, lower = 4000, upper = 4000)
  fit <- spec348_attach(spec348_obj(cfg))
  checked <- suppressWarnings(opal_check(fit))
  side <- checked$validation$fit$metrics$at_bounds$bound
  expect_identical(side, "upper")
  for (x in list(fit, checked)) {
    text <- no_se_bound_message(opal_estimates(x, sdreport = spec348_sdreport(x)))
    expect_match(text, "B0 (log_B0) at its upper bound", fixed = TRUE)
  }
})

test_that("a shared estimate: the message names all that take its value", {
  cfg <- spec348_config()
  theta <- cfg$parameters$parameter == "length_comp_theta"
  cfg$parameters$share[theta] <- "theta"
  fit <- no_se_parked_cfg(cfg, "log_lf_tau")
  text <- no_se_bound_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
  expect_match(text, "shared with PS 'big' \"x\":length_comp_theta; 1:length_comp_theta",
               fixed = TRUE)
  # The advice, followed for every one of them, gives a model that sets up.
  fixed <- parameter_values(cfg, "length_comp_theta", target = spec348_fleets,
                            init = no_se_inits(text), estimate = FALSE)
  expect_no_error(spec348_obj(fixed))
})

test_that("a bound just inside (0, 1) is not printed as 0 or 1", {
  cfg <- no_se_quiet(form(spec348_config(), "selectivity_length", "Long line A",
                          "double_normal"))
  near <- 0.99999999999
  cfg <- parameter_values(cfg, "selectivity", version = "Long line A",
                          slot = "plateau_fraction", init = near, upper = near)
  fit <- spec348_attach(spec348_obj(cfg))
  par <- fit$fit$opt$par
  gradient <- as.vector(opal_rtmb(fit)$gr(par))
  i <- which(abs(par - fit$bounds$upper) < 1e-8 & spec348_names(par) != "log_B0" &
               grepl("par_sel", spec348_names(par)) & par > 10)
  expect_length(i, 1L)
  report <- spec348_sdreport(fit)
  report$gradient.fixed[i] <- -1
  text <- no_se_bound_message(opal_estimates(fit, sdreport = report))
  init <- no_se_inits(text)
  expect_length(init, 1L)
  expect_lt(init, 1)
  expect_no_error(spec348_obj(parameter_values(cfg, "selectivity", version = "Long line A",
    slot = "plateau_fraction", init = init, estimate = FALSE)))
})

test_that("the map's advice says to drop unused levels", {
  fit <- no_se_bounded()
  text <- no_se_message(opal_estimates(fit), "opal_estimates_at_bound")$text
  expect_match(text, "a map made with factor()", fixed = TRUE)
})

test_that("the only parameter at a bound: no advice about others", {
  x <- no_se_quiet(opal_fit(no_se_obj(), check = FALSE, newton_steps = 5L))
  fit <- no_se_park(x, 1L)$fit
  z <- no_se_classes(opal_estimates(fit))
  expect_identical(z$seen, "opal_estimates_at_bound")
  text <- no_se_message(opal_estimates(fit), "opal_estimates_at_bound")$text
  expect_match(text, "The standard error is NA.", fixed = TRUE)
  expect_match(text, "No other parameter is estimated", fixed = TRUE)
  expect_no_match(text, "refit|others|opal_update")
})

test_that("a Hessian that fails is not replaced by a numerical one", {
  fit <- no_se_good()
  local_mocked_bindings(.opal_fit_hessian = function(obj, par) stop("no second derivatives"),
                        .package = "opal")
  z <- no_se_classes(opal_estimates(fit))
  expect_identical(z$seen, "opal_estimates_no_se")
  expect_true(all(is.na(z$value$se)))
  text <- no_se_message(opal_estimates(fit), "opal_estimates_no_se")$text
  expect_match(text, "failed (no second derivatives)", fixed = TRUE)
})

test_that("a fit check that ended in an error has not passed", {
  fit <- no_se_good()
  report <- no_se_sdreport(fit)
  errored <- local({
    local_mocked_bindings(.opal_fit_hessian = function(obj, par) stop("no second derivatives"),
                          .package = "opal")
    suppressWarnings(opal_check(fit))
  })
  expect_identical(errored$validation$fit$error, "no second derivatives")
  for (given in list(NULL, report)) {
    z <- no_se_classes(opal_estimates(errored, sdreport = given))
    expect_identical(z$seen, "opal_estimates_no_se")
    expect_true(all(is.na(z$value$se)))
  }
  text <- no_se_message(opal_estimates(errored), "opal_estimates_no_se")$text
  expect_match(text, "opal_check() of this fit ended in an error (no second derivatives)",
               fixed = TRUE)
  expect_identical(summary(errored)$failed_on, "the check ended in an error")
})

test_that("a parameter at a bound blanks the random effects too", {
  fit <- no_se_park(no_se_random(), 1L)$fit
  z <- no_se_classes(opal_estimates(fit))
  expect_identical(z$seen, "opal_estimates_at_bound")
  expect_true(any(z$value$effect == "random"))
  expect_true(all(is.na(z$value$se)))
})

test_that("a weakly active bound stays in the Hessian test", {
  fit <- no_se_park(no_se_good(), 2L)$fit
  local_mocked_bindings(.opal_fit_hessian = function(obj, par) diag(c(1, -1)),
                        .package = "opal")
  z <- no_se_classes(opal_estimates(fit))
  expect_true(z$value$at_bound[2L])
  expect_identical(z$seen, c("opal_estimates_hessian", "opal_estimates_at_bound"))
  expect_match(no_se_message(suppressMessages(opal_estimates(fit),
    classes = "opal_estimates_hessian"), "opal_estimates_at_bound")$text,
    "then check the refit with opal_check()", fixed = TRUE)
})

test_that("all parameters strictly held: the Hessian test has nothing to fail", {
  x <- no_se_quiet(opal_fit(no_se_obj(), check = FALSE, newton_steps = 5L))
  bounds <- x$bounds
  bounds$upper[1L] <- x$fit$opt$par[[1L]] - 1
  parameters <- x$fit$parameters
  parameters$log_B0 <- bounds$upper[[1L]]
  held <- no_se_quiet(opal_build(opal_update(x, parameters = parameters, bounds = bounds)))
  held <- no_se_at(held, bounds$upper[[1L]])
  # Strictly held: the gradient is above opal_check()'s tolerance.
  expect_gt(abs(opal_rtmb(held)$gr(held$fit$opt$par)), 1e-3)
  local_mocked_bindings(.opal_hessian_pd = function(hessian) list(positive = FALSE),
                        .package = "opal")
  z <- no_se_classes(opal_estimates(held))
  expect_identical(z$seen, "opal_estimates_at_bound")
})

test_that("held parameters and no finite standard error: one message", {
  fit <- no_se_bounded()
  report <- no_se_sdreport(fit)
  report$cov.fixed[] <- NaN
  z <- no_se_classes(opal_estimates(fit, sdreport = report))
  expect_identical(z$seen, "opal_estimates_at_bound")
})

test_that("more than five at bounds: five named and the rest counted", {
  fit <- spec348_attach(spec348_obj(spec348_config()))
  for (i in 1:7) fit <- no_se_park(fit, i)$fit
  text <- no_se_bound_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
  expect_match(text, " and 2 more. ", fixed = TRUE)
  expect_length(no_se_inits(text), 5L)
})

test_that("an sdreport starts at the fit's point, whatever the start of the inner solve", {
  fit <- no_se_random()
  obj <- opal_rtmb(fit)
  no_se_quiet(obj$fn(fit$fit$opt$par + 1))
  before <- mget(c("last.par", "last.par.best"), envir = obj$env)
  seen <- opal:::.opal_at_fit(fit, function(obj) {
    mget(c("last.par", "last.par.best"), envir = obj$env)
  })
  expect_identical(seen$last.par, fit$fit$last_par_best)
  expect_identical(seen$last.par.best, fit$fit$last_par_best)
  expect_identical(mget(c("last.par", "last.par.best"), envir = obj$env), before)
})
