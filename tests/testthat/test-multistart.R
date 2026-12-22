# opal_multistart() (issue #194, part of #190).

# A stand-in for opal_fit() on a one-parameter objective with two minima,
# f(p) = (p^2 - 1)^2 + 0.1 p: the lower near p = -1, the other near p = 1.
# Starts labelled "bad" error; starts labelled "slow" stop after one iteration.
synthetic_opal_fit <- function(passes = TRUE) {
  function(data, start, ..., verbose = 0L) {
    label <- names(start)
    if (identical(label, "bad")) stop("synthetic failure")
    fn <- function(p) (p^2 - 1)^2 + 0.1 * p
    gr <- function(p) 4 * p * (p^2 - 1) + 0.1
    control <- if (identical(label, "slow")) list(iter.max = 1L) else list()
    opt <- stats::nlminb(start[[1L]], fn, gr, control = control)
    if (identical(label, "slow")) opt$convergence <- 1L
    if (opt$par > 0) warning("synthetic check warning")
    list(fit = list(opt = opt),
         validation = list(fit = list(passes = passes,
           metrics = list(max_gradient = abs(gr(opt$par)), positive_hessian = TRUE))))
  }
}

test_that("end points are grouped into minima and the lowest is chosen", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  starts <- list(a = c(p = -2), b = c(p = 2), c = c(p = -0.5), d = c(p = 0.7),
                 e = c(p = 1.5))
  result <- opal_multistart(x, starts, keep = "minima")
  expect_s3_class(result, "opal_multistart")
  expect_identical(result$table$start, names(starts))
  expect_identical(nrow(result$minima), 2L)
  expect_identical(result$minima$n_starts, c(2L, 3L))
  expect_lt(result$minima$objective[[1L]], result$minima$objective[[2L]])
  expect_equal(result$minima$delta[[1L]], 0)
  expect_identical(result$table$minimum, c(1L, 2L, 1L, 2L, 2L))
  expect_lt(result$fit$fit$opt$par, 0)
  expect_identical(result$settings$selected, "a")
  expect_identical(names(result$fits), c("minimum_1", "minimum_2"))
  expect_identical(result$table$warning[[2L]], "synthetic check warning")
  expect_true(all(is.na(result$table$error)))
  expect_output(print(result), "5 starts, 2 minima")
})

test_that("errors and non-convergence are recorded and not chosen", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  starts <- list(bad = c(p = -1), slow = c(p = -1.2), ok = c(p = 2))
  result <- opal_multistart(x, starts, keep = "all")
  expect_identical(result$table$error[[1L]], "synthetic failure")
  expect_true(is.na(result$table$objective[[1L]]))
  expect_identical(result$table$convergence[[2L]], 1L)
  expect_true(all(is.na(result$table$minimum[1:2])))
  expect_identical(result$table$minimum[[3L]], 1L)
  expect_identical(result$settings$selected, "ok")
  expect_null(result$fits$bad)
  expect_identical(names(result$fits), names(starts))
  expect_output(print(result), "1 errored, 1 did not converge")

  expect_warning(none <- opal_multistart(x, list(bad = c(p = 0))), "No start converged")
  expect_null(none$fit)
  expect_identical(nrow(none$minima), 0L)
})

test_that("a passing check is preferred, then the lowest converged fit", {
  x <- small_opal_object()
  starts <- list(a = c(p = -2), b = c(p = 2))
  local_mocked_bindings(opal_fit = function(data, start, ...) {
    fit <- synthetic_opal_fit()(data, start)
    # Only the higher minimum passes the check.
    fit$validation$fit$passes <- fit$fit$opt$par > 0
    fit
  }, .package = "opal")
  result <- suppressWarnings(opal_multistart(x, starts))
  expect_identical(result$settings$selected, "b")
  expect_null(result$fits)
})

test_that("summarise columns appear in both tables and can split minima", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  starts <- list(a = c(p = -2), b = c(p = -1.5), c = c(p = 2))
  # Equal objectives with different summaries: grouped only by objective
  # unless summarise_tolerance is given.
  summarise <- function(fit) c(p = fit$fit$opt$par[[1L]], tag = match(TRUE, TRUE))
  result <- suppressWarnings(opal_multistart(x, starts, summarise = summarise))
  expect_true(all(c("p", "tag") %in% names(result$table)))
  expect_true(all(c("p", "tag") %in% names(result$minima)))
  expect_identical(nrow(result$minima), 2L)

  calls <- 0L
  split <- function(fit) {
    calls <<- calls + 1L
    c(label = calls)
  }
  together <- suppressWarnings(opal_multistart(x, starts[1:2], summarise = split))
  expect_identical(nrow(together$minima), 1L)
  calls <- 0L
  apart <- suppressWarnings(opal_multistart(x, starts[1:2], summarise = split,
                                            summarise_tolerance = 0.01))
  expect_identical(nrow(apart$minima), 2L)
})

test_that("verbose = 1 reports one line per start", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  starts <- list(c(p = -2), bad = c(p = 0), c(p = 2))
  messages <- character()
  result <- withCallingHandlers(
    suppressWarnings(opal_multistart(x, starts, verbose = 1L)),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_identical(result$table$start, c("start_1", "bad", "start_3"))
  expect_length(messages, 3L)
  expect_match(messages[[1L]], "^opal_multistart: 1/3 start_1: objective -?[0-9.]+, convergence 0, check passed, [0-9.]+ s")
  expect_match(messages[[2L]], "^opal_multistart: 2/3 bad: error: synthetic failure")
  expect_silent(opal_multistart(x, starts[1L]))
})

test_that("invalid arguments error", {
  x <- small_opal_object()
  expect_error(opal_multistart(x, list()), "non-empty list")
  expect_error(opal_multistart(x, list(c(p = 1)), data = 1), "cannot set")
  expect_error(opal_multistart(x, list(a = 1, a = 2)), "unique")
  expect_error(opal_multistart(x, list(1), tolerance = -1), "tolerance")
  expect_error(opal_multistart(x, list(1), summarise = 1), "function")
  expect_error(opal_multistart(x, list(1), verbose = 5), "`verbose` must be")
})

test_that("Opakapaka jittered starts are grouped and the lowest passing fit is chosen", {
  skip_on_cran()
  inputs <- opaka_inputs()
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  # The benchmark's first four starts. They do not all reach one minimum:
  # jitter_1 and jitter_2 end about 0.74 below the bundled fit's objective.
  starts <- opal_jitter(x, n = 3L, scale = 0.1, method = "uniform", seed = 174L)
  result <- suppressMessages(opal_multistart(x, starts, newton_steps = 5L, keep = "all",
    summarise = function(fit) c(log_B0 = fit$fit$opt$par[["log_B0"]])))
  expect_identical(sum(result$minima$n_starts), 4L)
  expect_true(all(result$table$check_passed))
  expect_true(all(result$table$max_gradient < 1e-6))
  for (id in result$minima$minimum) {
    members <- result$table$objective[result$table$minimum == id]
    expect_lte(diff(range(members)), 1e-4)
  }
  expect_identical(result$fit$fit$opt$objective, min(result$table$objective))
  expect_identical(result$minima$objective[[1L]], min(result$table$objective))
  expect_true(result$fit$validation$fit$passes)
  expect_identical(result$fit$identity$target, opal_build(x)$identity$target)
  expect_identical(result$fit$parameters, x$parameters)
  expect_length(result$fits, 4L)
  expect_identical(result$fits$start$fit$diagnostics$optimisation$start$label, "start")
  expect_true("log_B0" %in% names(result$minima))
})

test_that("summarise() names may not clash with the output columns", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  starts <- list(a = c(p = -2), b = c(p = 2))
  # A summary named `objective` would otherwise replace the optimiser's
  # objective and could select the higher minimum.
  expect_error(opal_multistart(x, starts, summarise = function(fit) c(objective = 0)),
               "clash with opal_multistart\\(\\) columns: objective")
  expect_error(opal_multistart(x, starts, summarise = function(fit) c(delta = 1, b0 = 2)),
               "clash with opal_multistart\\(\\) columns: delta")
  expect_error(opal_multistart(x, starts, summarise = function(fit) c(n_starts = 1)),
               "n_starts")
  expect_error(opal_multistart(x, starts, summarise = function(fit) c(a = 1, a = 2)),
               "unique names")
  expect_error(opal_multistart(x, starts, summarise = function(fit) 1), "named numeric")
})

test_that("an empty minima table keeps the summarise() columns", {
  local_mocked_bindings(opal_fit = synthetic_opal_fit(), .package = "opal")
  x <- small_opal_object()
  summarise <- function(fit) c(p_end = fit$fit$opt$par[[1L]], tag = 1)
  some <- suppressWarnings(opal_multistart(x, list(a = c(p = -2), b = c(p = 2)),
                                           summarise = summarise))
  expect_warning(none <- opal_multistart(x, list(slow = c(p = -2)),
                                         summarise = summarise), "No start converged")
  expect_identical(nrow(none$minima), 0L)
  expect_identical(names(none$minima), names(some$minima))
  expect_identical(vapply(none$minima, typeof, ""), vapply(some$minima, typeof, ""))
  expect_identical(none$minima[, c("objective", "p_end")], some$minima[0L, c("objective", "p_end")])
  expect_true("p_end" %in% names(none$table))
})

test_that("a start whose final attach retried is recorded in the table, kept or not", {
  base <- synthetic_opal_fit()
  local_mocked_bindings(
    opal_fit = function(data, start, ..., verbose = 0L) {
      if (identical(names(start), "b")) {
        opal:::.opal_inform("fit_attach_retry", "Retrying from the fitted random effects.")
      }
      base(data, start, ..., verbose = verbose)
    },
    .package = "opal")
  x <- small_opal_object()
  expect_silent(result <- suppressWarnings(
    opal_multistart(x, list(a = c(p = -2), b = c(p = 2)), keep = "best")))
  expect_identical(result$table$attach_retried, c(FALSE, TRUE))
})

test_that("opal_multistart() gives the init_bias_adj_a message once, not per start (#358)", {
  x <- small_opal_object()
  n_age <- x$data$n_age
  x <- opal_build(opal_obj(
    x$data, c(x$parameters, list(init_rdev_a = rep(0, n_age))), x$map,
    bounds = list(lower = c(13, rep(-5, n_age)), upper = c(22, rep(5, n_age)))))
  par <- opal_rtmb(x)$par
  starts <- list(a = par, b = par + 0.01, c = par - 0.01)
  notes <- function(...) {
    n <- 0L
    result <- suppressWarnings(withCallingHandlers(
      opal_multistart(x, starts, ...),
      opal_init_bias_adj_default = function(m) {
        n <<- n + 1L
        invokeRestart("muffleMessage")
      }))
    expect_true(all(is.na(result$table$error)))
    n
  }
  expect_identical(notes(), 1L)
  # As in opal_fit(), nothing without the check.
  expect_identical(notes(check = FALSE), 0L)
})
