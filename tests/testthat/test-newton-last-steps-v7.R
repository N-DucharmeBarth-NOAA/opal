# The last Newton steps that opal_fit() takes by itself on the new engine (ENGINE-SPEC R63).

steps_config <- function() {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  s301_lognormal(cfg, "B0", 800, 0.5)
}
# nlminb() stops early, and reports convergence.
steps_short <- list(rel.tol = 1e-3)
steps_fit <- function(x, ...) {
  if (inherits(x, "opal_config")) x <- s301_object(x)
  s301_quiet(opal_fit(x, n_passes = 1L, control = steps_short, ...))
}
steps_record <- function(fit) fit$fit$diagnostics$optimisation$newton

test_that("steps are taken where the gradient is above the limit, and recorded", {
  cfg <- steps_config()
  off <- steps_fit(cfg, newton_steps = 0)
  expect_null(steps_record(off))
  expect_false(off$validation$fit$passes)
  largest <- off$validation$fit$metrics$max_gradient_kkt
  said <- s301_said(fit <- opal_fit(s301_object(cfg), n_passes = 1L, control = steps_short),
                    "fit_newton_steps")
  record <- steps_record(fit)
  expect_true(fit$validation$fit$passes)
  expect_true(record$automatic)
  expect_gt(record$steps, 0L)
  expect_equal(record$max_gradient_kkt_before, largest)
  expect_equal(record$max_gradient_kkt_after, fit$validation$fit$metrics$max_gradient_kkt)
  expect_lt(record$max_gradient_kkt_after, 1e-6)
  expect_lte(fit$fit$opt$objective, off$fit$opt$objective)
  # The same as five steps that the user asks for, whose record does not say that opal did it.
  asked <- steps_fit(cfg, newton_steps = 5)
  expect_identical(fit$fit$opt$par, asked$fit$opt$par)
  expect_false(steps_record(asked)$automatic)
  expect_identical(steps_record(asked)[c("steps", "max_gradient_kkt_before", "max_gradient_kkt_after")],
                   record[c("steps", "max_gradient_kkt_before", "max_gradient_kkt_after")])
  expect_identical(summary(asked)$newton$by, "user")
  expect_output(print(asked), sprintf("Newton steps: %d, as asked; largest gradient", record$steps),
                fixed = TRUE)
  expect_length(s301_said(opal_fit(s301_object(cfg), newton_steps = 5), "fit_newton_steps"), 0L)
  # Below the target of the steps (1e-8) none is taken. nlminb() gets no iteration here: its first
  # ones do not know the curvature, and can raise a gradient just below the target above it again.
  expect_identical(steps_record(asked)$stopped, "target")
  again <- s301_quiet(opal_fit(asked, n_passes = 1L, control = list(iter.max = 0), newton_steps = 5))
  expect_identical(again$fit$opt$par, asked$fit$opt$par)
  expect_identical(steps_record(again)$steps, 0L)
  expect_output(print(again), "Newton steps: 0, as asked (gradient below target); ", fixed = TRUE)
  expect_identical(summary(fit)$newton$by, "opal")
  # In the message, the summary, the print and the comparison.
  expect_length(said, 1L)
  expect_match(said, sprintf("largest gradient of %s, above 0.001, so opal took %d Newton step",
                             .opal_format_apart(largest, 1e-3, 2L), record$steps), fixed = TRUE)
  expect_match(said, "newton_steps = 0 switches this off", fixed = TRUE)
  expect_identical(summary(fit)$newton[c("steps", "before")],
                   list(steps = record$steps, before = record$max_gradient_kkt_before))
  expect_output(print(fit), sprintf("Newton steps: %d, taken by opal; largest gradient %s before, ",
                                    record$steps, format(signif(largest, 2))), fixed = TRUE)
  expect_identical(opal_compare(a = fit, b = off)$newton_steps, c(record$steps, NA_integer_))
  # After saving.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(fit, file)
  expect_identical(steps_record(opal_read(file)), record)
  expect_output(print(opal_read(file)), "taken by opal")
})

test_that("none below the limit, which is the one of the check that applies to the fit", {
  cfg <- steps_config()
  off <- steps_fit(cfg, newton_steps = 0)
  largest <- off$validation$fit$metrics$max_gradient_kkt
  above <- steps_fit(cfg, check_args = list(gradient_tolerance = 2 * largest))
  expect_null(steps_record(above))
  expect_identical(above$fit$opt, off$fit$opt)
  expect_null(summary(above)$newton)
  expect_true(steps_record(steps_fit(cfg, check_args = list(gradient_tolerance = largest / 2)))$automatic)
  # A fit does not depend on whether it is checked.
  unchecked <- steps_fit(cfg, check = FALSE)
  expect_identical(unchecked$fit$opt$par, steps_fit(cfg)$fit$opt$par)
  # The limit decides also without a check, so a wrong one is an error there too.
  for (wrong in list("a", NA, -1, c(1e-3, 1e-4))) {
    expect_error(opal_fit(s301_object(cfg), check = FALSE, check_args = list(gradient_tolerance = wrong)),
                 "positive finite")
  }
  # `0` and `NULL` are the only ways to say so; a wrong value is an error.
  expect_error(opal_fit(s301_object(cfg), newton_steps = -1), "non-negative integer")
  expect_error(opal_fit(s301_object(cfg), newton_steps = NA), "non-negative integer")
})

test_that("none on the engine of 0.2.0 and none with random effects, without a warning", {
  old <- s301_object(steps_config(), engine = "0.2.0")
  by_default <- steps_fit(old)
  expect_null(steps_record(by_default))
  expect_identical(by_default$fit$opt, steps_fit(old, newton_steps = 0)$fit$opt)
  random <- s301_object(s301_random(steps_config()))
  text <- s301_conditions(fit <- opal_fit(random, n_passes = 1L, control = steps_short))$text
  expect_null(steps_record(fit))
  expect_no_match(text, "newton|Newton")
  expect_match(s301_conditions(opal_fit(random, newton_steps = 1))$text, "`newton_steps` is ignored",
               all = FALSE)
})

test_that("a parameter held at its bound does not ask for steps, and stays there", {
  cfg <- s301_quiet(parameter_values(steps_config(), "B0", upper = 600, init = 500))
  fit <- s301_quiet(opal_fit(s301_object(cfg), newton_steps = 5))
  expect_gt(fit$validation$fit$metrics$max_gradient, 1e-3)
  expect_lt(fit$validation$fit$metrics$max_gradient_kkt, 1e-3)
  again <- s301_quiet(opal_fit(fit))
  expect_null(steps_record(again))
  short <- steps_fit(cfg)
  if (!is.null(steps_record(short))) expect_lt(steps_record(short)$max_gradient_kkt_after, 1e-3)
  expect_equal(short$fit$opt$par[["log_B0"]], log(600), tolerance = 1e-8)
  expect_true(short$validation$fit$passes)
})

test_that("a step that fails leaves the fit of the optimiser, and the check says that it was tried", {
  cfg <- steps_config()
  off <- steps_fit(cfg, newton_steps = 0)
  for (reason in c("not_pd", "no_decrease")) {
    local_mocked_bindings(.opal_newton_polish = function(obj, par, ...) {
      list(par = par * 2, objective = 0, steps = 0L, stopped = reason, max_gradient_before = 1,
           max_gradient_after = 1)
    })
    said <- s301_conditions(fit <- opal_fit(s301_object(cfg), n_passes = 1L, control = steps_short))
    expect_identical(fit$fit$opt$par, off$fit$opt$par)
    expect_identical(fit$fit$opt$objective, off$fit$opt$objective)
    expect_false(fit$validation$fit$passes)
    why <- .opal_newton_stop_reason(reason)
    expect_match(said$text, sprintf("so opal tried a Newton step, which was not possible (%s)", why),
                 fixed = TRUE, all = FALSE)
    failed <- grep("fit check failed", said$text, value = TRUE)
    expect_match(failed, sprintf("Newton steps were tried (0 taken; %s)", why), fixed = TRUE)
    expect_no_match(failed, "Try x <-")
    expect_output(print(fit), sprintf("Newton steps: 0 (opal tried: %s)", why), fixed = TRUE)
  }
})

test_that("no steps after the limit of iterations, and the way to go on", {
  cfg <- steps_config()
  for (control in list(list(iter.max = 2), list(eval.max = 3))) {
    said <- s301_conditions(fit <- opal_fit(s301_object(cfg), n_passes = 1L, control = control))
    expect_match(fit$fit$opt$message, "limit reached")
    expect_null(steps_record(fit))
    expect_false("opal_fit_newton_steps" %in% said$class)
    failed <- grep("fit check failed", said$text, value = TRUE)
    expect_match(failed, "stopped at its limit of iterations or evaluations", fixed = TRUE)
    expect_no_match(failed, "newton_steps")
    # Steps that are asked for are taken.
    expect_gt(steps_record(s301_quiet(opal_fit(s301_object(cfg), n_passes = 1L, control = control,
                                               newton_steps = 5)))$steps, 0L)
  }
  # Going on works, as often as it takes.
  fit <- s301_quiet(opal_fit(s301_object(cfg), n_passes = 1L, control = list(iter.max = 5)))
  expect_false(fit$validation$fit$passes)
  for (i in 1:20) if (!fit$validation$fit$passes) {
    fit <- s301_quiet(eval(parse(text = "opal_fit(x)"), list(x = fit)))
  }
  expect_true(fit$validation$fit$passes)
  # Another message that is no convergence does not keep them away.
  passes <- .opal_optimise_passes
  local_mocked_bindings(.opal_optimise_passes = function(...) {
    out <- passes(...)
    out$opt$convergence <- 1L
    out$opt$message <- "false convergence (8)"
    out
  })
  expect_gt(steps_record(steps_fit(cfg))$steps, 0L)
})

test_that("a profile whose fits stop at their limit says so", {
  fit <- s301_fit(steps_config())
  said <- s301_said(opal_profile(fit, "B0", c(400, 1200), fit_args = list(
    n_passes = 1L, control = list(iter.max = 1))), "profile_gradient")
  expect_match(said, "allow more with fit_args = list(control = list(iter.max = , eval.max = ))", fixed = TRUE)
  expect_no_match(said, "Newton")
})

test_that("the message for several fits says in how many no step was possible", {
  cfg <- steps_config()
  x <- s301_object(cfg)
  starts <- opal_jitter(x, n = 3, seed = 1)
  polish <- .opal_newton_polish
  said <- function(possible) {
    k <- 0L
    local_mocked_bindings(.opal_newton_polish = function(obj, par, ...) {
      k <<- k + 1L
      if (possible[k]) return(polish(obj, par, ...))
      list(par = par, objective = obj$fn(par), steps = 0L, stopped = "not_pd", max_gradient_before = 1,
           max_gradient_after = 1)
    })
    s301_said(opal_multistart(x, starts, n_passes = 1L, control = steps_short), "fit_newton_steps")
  }
  all <- said(rep(TRUE, 9L))
  tried <- as.integer(sub(".*in ([0-9]+) of [0-9]+ fits.*", "\\1", all))
  expect_gt(tried, 1L)
  expect_match(all, "opal took Newton steps there.", fixed = TRUE)
  expect_match(said(c(FALSE, rep(TRUE, 8L))), sprintf(
    "opal took Newton steps in %d of them; in 1 no step was possible.", tried - 1L), fixed = TRUE)
  expect_match(said(rep(FALSE, 9L)), "opal tried Newton steps there, but none was possible.", fixed = TRUE)
})

test_that("the message gives the time of steps that take long", {
  cfg <- steps_config()
  polish <- .opal_optimise_polish
  local_mocked_bindings(.opal_optimise_polish = function(...) {
    out <- polish(...)
    out$newton$elapsed <- 56
    out
  })
  said <- s301_said(opal_fit(s301_object(cfg), n_passes = 1L, control = steps_short), "fit_newton_steps")
  expect_match(said, sprintf("Newton steps in %s: now", .opal_format_seconds(56)), fixed = TRUE)
})

test_that("with phases the steps come after the last one only", {
  cfg <- steps_config()
  k <- cfg$parameters$parameter == "catchability"
  cfg$parameters$phase[k] <- 1L
  cfg$parameters$phase[cfg$parameters$estimate & !k] <- 2L
  polish <- .opal_newton_polish
  calls <- 0L
  local_mocked_bindings(.opal_newton_polish = function(obj, par, ...) {
    calls <<- calls + 1L
    expect_length(par, 7L)
    polish(obj, par, ...)
  })
  fit <- steps_fit(cfg)
  expect_length(fit$fit$diagnostics$optimisation$phases, 2L)
  expect_identical(calls, 1L)
  expect_true(steps_record(fit)$automatic)
})

test_that("profiles, grids and several starts go the same way, and say it once", {
  cfg <- steps_config()
  fit <- s301_fit(cfg)
  args <- list(n_passes = 1L, control = steps_short)
  said <- s301_said(profile <- opal_profile(fit, "B0", c(600, 700, 800), fit_args = args),
                    "fit_newton_steps")
  expect_length(said, 1L)
  expect_match(said, "opal_profile\\(\\): in [123] of 3 fits")
  result <- opal_derived(profile, "profile")
  expect_true(all(result$table$passes))
  taken <- vapply(result$fits, function(f) isTRUE(steps_record(f)$automatic), NA)
  expect_match(said, sprintf("in %d of 3", sum(taken)), fixed = TRUE)
  folder <- withr::local_tempdir()
  grid <- function(...) s301_quiet(opal_grid(fit, list(a = cfg), directory = folder, fit_args = c(args, ...)))
  both <- function(...) opal_grid(fit, list(a = cfg, b = cfg), fit_args = c(args, ...))
  said <- s301_said(both(), "fit_newton_steps")
  expect_length(said, 1L)
  expect_match(said, "opal_grid(): in 2 of 2 fits", fixed = TRUE)
  expect_length(s301_said(both(list(newton_steps = 0)), "fit_newton_steps"), 0L)
  first <- grid()
  expect_true(steps_record(first$models$a)$automatic)
  expect_true(grid()$summary$reused)
  # A checkpoint without the steps is another fit, also one from before they were automatic.
  expect_identical(.opal_grid_key_args(list(n_passes = 1L), TRUE),
                   list(n_passes = 1L, newton_steps = "automatic"))
  expect_identical(.opal_grid_key_args(list(newton_steps = 0), TRUE), list(newton_steps = 0))
  expect_identical(.opal_grid_key_args(list(n_passes = 1L)), list(n_passes = 1L))
  expect_false(grid(list(newton_steps = 0))$summary$reused)
  x <- s301_object(cfg)
  said <- s301_said(starts <- opal_multistart(x, opal_jitter(x, n = 3, seed = 1), n_passes = 1L,
                                              control = steps_short, keep = "all"), "fit_newton_steps")
  expect_length(said, 1L)
  taken <- vapply(starts$fits, function(f) isTRUE(steps_record(f)$automatic), NA)
  expect_match(said, sprintf("opal_multistart(): in %d of %d fits", sum(taken), length(taken)),
               fixed = TRUE)
})
