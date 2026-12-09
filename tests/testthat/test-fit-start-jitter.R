# opal_fit(start = ) and opal_jitter() (issue #193, part of #190).

fit_core <- function(x) {
  list(opt = x$fit$opt, passes = x$fit$diagnostics$optimisation$passes,
       control = x$control, parameters = x$parameters)
}

test_that("start = NULL, or the object's own start, gives the default fit", {
  for (random in c(FALSE, TRUE)) {
    x <- small_opal_object(random)
    plain <- opal_fit(x, check = FALSE)
    same <- opal_fit(x, check = FALSE, start = NULL)
    expect_identical(fit_core(same), fit_core(plain))
    expect_null(plain$fit$diagnostics$optimisation$start)
    own <- opal_fit(x, check = FALSE, start = opal_rtmb(opal_build(x))$par)
    expect_identical(own$fit$opt$par, plain$fit$opt$par)
    expect_identical(own$fit$opt$evaluations, plain$fit$opt$evaluations)
  }
})

test_that("a fit from another start is attached to the object itself", {
  x <- opal_build(small_opal_object())
  starts <- opal_jitter(x, n = 2L, scale = 0.2, seed = 3L)
  plain <- opal_fit(x, check = FALSE)
  moved <- opal_fit(x, check = FALSE, start = starts["jitter_2"])
  expect_identical(moved$parameters, x$parameters)
  expect_identical(moved$identity$target, plain$identity$target)
  recorded <- moved$fit$diagnostics$optimisation$start
  expect_identical(recorded$label, "jitter_2")
  expect_identical(recorded$par, starts$jitter_2)
  unlabelled <- opal_fit(x, check = FALSE, start = starts$jitter_2)
  expect_null(unlabelled$fit$diagnostics$optimisation$start$label)
  expect_identical(unlabelled$fit$opt, moved$fit$opt)
  # The first pass started there: it differs from the default fit's first pass.
  first <- function(fit) {
    fit$fit$diagnostics$optimisation$passes[[1L]][c("par", "iterations", "evaluations")]
  }
  expect_false(identical(first(moved), first(plain)))
  expect_equal(moved$fit$opt$objective, plain$fit$opt$objective, tolerance = 1e-6)
})

test_that("invalid starts error", {
  x <- opal_build(small_opal_object())
  par <- opal_rtmb(x)$par
  expect_error(opal_fit(x, start = unname(par)), "named numeric")
  expect_error(opal_fit(x, start = par[-1L]), "names and length")
  renamed <- par
  names(renamed)[[1L]] <- "not_a_parameter"
  expect_error(opal_fit(x, start = renamed), "names and length")
  bad <- par
  bad[[1L]] <- NA
  expect_error(opal_fit(x, start = bad), "finite")
  outside <- par
  outside[["log_B0"]] <- 30
  expect_error(opal_fit(x, start = outside), "inside the bounds")
  expect_error(opal_fit(x, start = list(par, par)), "one named vector")
  expect_error(opal_fit(x, start = list(par)), "one named vector")
})

test_that("opal_jitter() is reproducible and restores the RNG state", {
  x <- small_opal_object()
  set.seed(99L)
  before <- .Random.seed
  a <- opal_jitter(x, n = 3L, seed = 5L)
  expect_identical(.Random.seed, before)
  b <- opal_jitter(x, n = 3L, seed = 5L)
  expect_identical(a, b)
  expect_identical(names(a), c("start", "jitter_1", "jitter_2", "jitter_3"))
  expect_identical(a$start, opal_rtmb(opal_build(x))$par)
  expect_identical(names(opal_jitter(x, n = 2L, include_start = FALSE, seed = 1L)),
                   c("jitter_1", "jitter_2"))
  expect_false(identical(opal_jitter(x, n = 3L, seed = 6L), a))
  expect_length(opal_jitter(x, n = 0L), 1L)

  normal <- opal_jitter(x, n = 50L, scale = 0.05, method = "normal", seed = 5L)
  expect_false(identical(normal$jitter_1, a$jitter_1))

  rm(".Random.seed", envir = globalenv())
  opal_jitter(x, n = 1L, seed = 5L)
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
})

test_that("opal_jitter() moves only the named parameters and stays in bounds", {
  x <- opal_build(small_opal_object())
  centre <- opal_rtmb(x)$par
  only <- opal_jitter(x, n = 5L, scale = 0.3, parameters = "log_B0", seed = 2L)
  for (s in only[-1L]) {
    moved <- s != centre
    expect_true(all(names(s)[moved] == "log_B0"))
    expect_true(any(moved))
  }
  named <- opal_jitter(x, n = 5L, scale = c(log_B0 = 0.3), seed = 2L)
  expect_identical(named, only)

  wide <- opal_jitter(x, n = 20L, scale = 10, seed = 1L)
  for (s in wide) {
    expect_true(all(s >= x$bounds$lower & s <= x$bounds$upper))
    expect_identical(names(s), names(centre))
  }
  expect_true(any(vapply(wide[-1L], function(s) any(s == x$bounds$lower |
                                                     s == x$bounds$upper), logical(1))))

  expect_error(opal_jitter(x, n = 1L, parameters = "nope"), "Unknown or fixed")
  expect_error(opal_jitter(x, n = 1L, scale = c(nope = 1)), "Unknown or fixed")
  expect_error(opal_jitter(x, n = 1L, scale = c(0.1, 0.2)), "one number")
  expect_error(opal_jitter(x, n = 1L, scale = -1), "non-negative")
  expect_error(opal_jitter(x, n = -1L), "non-negative integer")
  expect_error(opal_jitter(x, n = 1L, seed = 1.5), "one integer")
  expect_error(opal_jitter(x, n = 1L, around = "fit"), "fitted object")
})

test_that("opal_jitter() works in the space of obj$par, with mapped elements tied", {
  x <- opal_build(small_opal_object())
  centre <- opal_rtmb(x)$par
  starts <- opal_jitter(x, n = 2L, seed = 4L)
  # One element per free (or mapped-together) parameter: nothing else to move.
  expect_length(starts$jitter_1, length(centre))
  fit <- opal_fit(x, check = FALSE, start = starts["jitter_1"])
  expect_identical(names(fit$fit$opt$par), names(centre))
})

test_that("opal_jitter(around = 'fit') centres on the optimum, 'start' on parameters", {
  x <- opal_fit(small_opal_object(), check = FALSE)
  at_fit <- opal_jitter(x, n = 1L, around = "fit", seed = 1L)
  expect_identical(at_fit$start, x$fit$opt$par)
  at_start <- opal_jitter(x, n = 1L, seed = 1L)
  expect_identical(at_start$start, opal_rtmb(opal_build(small_opal_object()))$par)
})

test_that("opal_jitter() reproduces the benchmark harness's Opakapaka starts", {
  skip_on_cran()
  inputs <- opaka_inputs()
  obj <- benchmark_objective(inputs)
  # The harness's own start code, with its fits stubbed out.
  harness_starts <- benchmark_fit_starts
  environment(harness_starts) <- list2env(list(
    benchmark_fit = function(obj, parameters, ...) {
      list(opt = list(objective = 0, convergence = 0L),
           counts = c(fn_evals = 0L, gr_evals = 0L, iterations = 0L))
    }), parent = environment(benchmark_fit_starts))
  expected <- attr(harness_starts(obj, inputs$parameters), "parameters")
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
  starts <- opal_jitter(x, n = 7L, scale = 0.1, method = "uniform", seed = 174L)
  expect_identical(unname(starts), expected)
})

test_that("verbose = 1 names a supplied start", {
  x <- opal_build(small_opal_object())
  starts <- opal_jitter(x, n = 1L, seed = 2L)
  lines <- character()
  withCallingHandlers(opal_fit(x, check = FALSE, start = starts["jitter_1"], verbose = 1L),
    message = function(m) {
      lines <<- c(lines, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_identical(sum(grepl("^opal_fit: start jitter_1\n$", lines)), 1L)
  lines <- character()
  withCallingHandlers(opal_fit(x, check = FALSE, verbose = 1L),
    message = function(m) {
      lines <<- c(lines, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_false(any(grepl("^opal_fit: start", lines)))
})

test_that("opal_jitter(seed = ) leaves the caller's later draws unchanged", {
  x <- opal_build(small_opal_object())
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[[1L]], old_kind[[2L]], old_kind[[3L]]), add = TRUE)
  RNGkind(normal.kind = "Inversion")
  set.seed(11L)
  invisible(rnorm(3L))
  reference <- list(u = runif(5L), n = rnorm(5L))
  set.seed(11L)
  invisible(rnorm(3L))
  expect_no_warning(opal_jitter(x, n = 2L, seed = 5L))
  expect_no_warning(opal_jitter(x, n = 2L, method = "normal", seed = 5L))
  expect_identical(list(u = runif(5L), n = rnorm(5L)), reference)
})

test_that("opal_jitter(seed = ) warns under the Box-Muller normal generator", {
  x <- opal_build(small_opal_object())
  old_kind <- RNGkind()
  on.exit(RNGkind(old_kind[[1L]], old_kind[[2L]], old_kind[[3L]]), add = TRUE)
  RNGkind(normal.kind = "Box-Muller")
  set.seed(11L)
  expect_warning(starts <- opal_jitter(x, n = 2L, seed = 5L), "Box-Muller")
  expect_length(starts, 3L)
  expect_no_warning(opal_jitter(x, n = 2L))
})
