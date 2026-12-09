# opal_fit(verbose = ): progress output while fitting (issue #195).

fit_messages <- function(expr) {
  messages <- character()
  output <- utils::capture.output(value <- withCallingHandlers(expr,
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) invokeRestart("muffleWarning")))
  list(value = value, messages = sub("\n$", "", messages), output = output)
}

fit_result <- function(x) {
  # Elapsed times (#182) are measurements, not results: left out.
  optimisation <- x$fit$diagnostics$optimisation
  optimisation$elapsed <- NULL
  if (!is.null(optimisation$newton)) optimisation$newton$elapsed <- NULL
  list(opt = x$fit$opt, optimisation = optimisation,
       control = x$control, last_par_best = x$fit$last_par_best)
}

test_that("verbose = 0 is silent and every level gives the same fit", {
  for (random in c(FALSE, TRUE)) {
    x <- small_opal_object(random)
    quiet <- fit_messages(opal_fit(x, check = FALSE))
    expect_length(quiet$messages, 0L)
    expect_length(quiet$output, 0L)
    for (level in 1:2) {
      loud <- fit_messages(opal_fit(x, check = FALSE, verbose = level))
      expect_gt(length(loud$messages), 0L)
      # Same optimum, passes and nlminb() evaluation counts; nothing stored.
      expect_identical(fit_result(loud$value), fit_result(quiet$value))
      expect_identical(loud$value$fit$opt$evaluations, quiet$value$fit$opt$evaluations)
    }
  }
})

test_that("verbose = 1 reports one line per pass, the polish and the check", {
  x <- small_opal_object()
  run <- fit_messages(opal_fit(x, n_passes = 3L, newton_steps = 2L, verbose = 1L))
  expect_length(run$output, 0L)
  passes <- grep("^opal_fit: pass ", run$messages, value = TRUE)
  expect_length(passes, 3L)
  expect_match(passes, paste0("^opal_fit: pass [1-3]/3: objective -?[0-9.]+, ",
                              "convergence [0-9]+, max gradient [0-9.]+e[-+][0-9]+, ",
                              "[0-9]+ iterations, [0-9.]+ s$"))
  newton <- grep("^opal_fit: Newton polish: ", run$messages, value = TRUE)
  expect_length(newton, 1L)
  expect_match(newton, "[0-9]+ steps?, max gradient .+ -> .+, stopped: ")
  ours <- grep("^opal_fit: ", run$messages, value = TRUE)
  expect_match(ours[[length(ours)]],
               "^opal_fit: done in [0-9.]+ s; check (passed|failed) \\(max gradient ")
  expect_length(ours, 5L)

  skipped <- fit_messages(opal_fit(x, check = FALSE, verbose = TRUE))
  expect_length(skipped$messages, 3L)
  expect_match(skipped$messages[[3L]], "check not run \\(check = FALSE\\)$")

  expect_silent(suppressMessages(opal_fit(x, check = FALSE, verbose = 1L)))
})

test_that("verbose = 1 reports the max gradient of random-effect passes", {
  run <- fit_messages(opal_fit(small_opal_object(TRUE), check = FALSE, verbose = 1L))
  passes <- grep("^opal_fit: pass ", run$messages, value = TRUE)
  expect_length(passes, 2L)
  expect_match(passes, "max gradient ([0-9.]+e[-+][0-9]+|n/a), ")
})

test_that("verbose = 2 adds the optimiser traces for this call only", {
  x <- small_opal_object()
  run <- fit_messages(opal_fit(x, check = FALSE, verbose = 2L))
  expect_gt(length(run$output), 0L)
  expect_null(run$value$control$trace)
  expect_identical(run$value$control, list(eval.max = 10000L, iter.max = 10000L))

  # A trace in the stored controls keeps working as before.
  traced <- opal_update(x, control = list(eval.max = 10000L, iter.max = 10000L,
                                          trace = 5L))
  quiet <- fit_messages(opal_fit(traced, check = FALSE))
  expect_length(quiet$messages, 0L)
  expect_gt(length(quiet$output), 0L)
  loud <- fit_messages(opal_fit(traced, check = FALSE, verbose = 2L))
  expect_identical(loud$value$control$trace, 5L)

  random <- small_opal_object(TRUE)
  inner <- fit_messages(opal_fit(random, check = FALSE, verbose = 2L))
  plain <- fit_messages(opal_fit(random, check = FALSE, verbose = 1L))
  expect_gt(length(inner$output), length(plain$output))
  # The cached runtime stays silent afterwards.
  expect_length(fit_messages(opal_fit(random, check = FALSE))$output, 0L)
})

test_that("options(opal.verbose) sets the default and invalid levels error", {
  x <- small_opal_object()
  old <- options(opal.verbose = 1L)
  on.exit(options(old), add = TRUE)
  expect_gt(length(fit_messages(opal_fit(x, check = FALSE))$messages), 0L)
  expect_length(fit_messages(opal_fit(x, check = FALSE, verbose = 0L))$messages, 0L)
  options(opal.verbose = 3L)
  expect_error(opal_fit(x, check = FALSE), "`verbose` must be 0, 1 or 2")
  for (bad in list(-1, 1.5, NA, "1", c(1, 1), NULL)) {
    expect_error(opal_fit(x, check = FALSE, verbose = bad), "`verbose` must be 0, 1 or 2")
  }
})
