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

test_that("an indefinite Hessian that can be inverted is reported", {
  for (check in c(FALSE, TRUE)) {
    fit <- no_se_indefinite(check)
    if (check) expect_false(fit$validation$fit$metrics$positive_hessian)
    z <- no_se_message(opal_estimates(fit), "opal_estimates_hessian")
    se <- z$value$se
    # Some standard errors look ordinary, others are NA; they stay as they are.
    expect_true(any(is.finite(se)) && anyNA(se))
    expect_length(z$text, 1L)
    expect_match(z$text, "not positive definite", fixed = TRUE)
    expect_match(z$text, sprintf("%d of %d standard errors are NA", sum(is.na(se)), length(se)),
                 fixed = TRUE)
    expect_match(z$text, "opal_check()", fixed = TRUE)
  }
})

test_that("a given sdreport of a point that is no minimum is reported", {
  fit <- no_se_indefinite()
  report <- no_se_sdreport(fit)
  expect_false(report$pdHess)
  expect_message(opal_estimates(fit, sdreport = report), class = "opal_estimates_hessian")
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

test_that("a parameter held at a bound is left out of the Hessian test, as in opal_check()", {
  x <- no_se_good()
  # log_cpue_q's upper bound below its optimum: held, with a clear gradient.
  bounds <- x$bounds
  bounds$upper[["log_cpue_q"]] <- -0.05
  parameters <- x$fit$parameters
  parameters$log_cpue_q <- -0.1
  bounded <- no_se_quiet(opal_build(opal_update(x, parameters = parameters, bounds = bounds)))
  fit <- no_se_at(bounded, c(x$fit$opt$par[["log_B0"]], -0.05))
  report <- no_se_sdreport(fit)
  # As where the curvature of the held parameter is negative: the whole Hessian
  # fails the test, the free block passes it.
  report$pdHess <- FALSE
  real <- opal:::.opal_hessian_pd
  blocks <- integer()
  local_mocked_bindings(.opal_hessian_pd = function(hessian) {
    blocks <<- c(blocks, nrow(as.matrix(hessian)))
    if (nrow(as.matrix(hessian)) == 2L) list(positive = FALSE, method = "none") else real(hessian)
  }, .package = "opal")
  expect_no_message(opal_estimates(fit, sdreport = report))
  expect_identical(blocks, 1L)
  # A current check's answer is used, and no Hessian is computed again.
  checked <- suppressWarnings(opal_check(fit))
  expect_true(checked$validation$fit$metrics$positive_hessian)
  blocks <- integer()
  expect_no_message(opal_estimates(checked, sdreport = report))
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
  expect_true(all(is.na(z$value$se[z$value$effect == "fixed"])))
  expect_true(any(is.finite(z$value$se[z$value$effect == "random"])))
})
