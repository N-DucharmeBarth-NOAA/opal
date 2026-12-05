# Phased estimation settings (#185): stored and validated, not yet fitted.

phases_fixture <- function(random = FALSE) {
  x <- small_opal_object()
  map <- x$map
  # The first two selectivity parameters, each shared by both fleets.
  map$par_sel <- factor(c(1, 1, 2, 2, rep(NA, 8)))
  if (random) map$rdev_y <- NULL
  bounds <- list(lower = c(13, 1, 0.1), upper = c(22, 100, 50))
  list(data = x$data, parameters = x$parameters, map = map,
       bounds = if (random) NULL else bounds,
       random = if (random) "rdev_y" else character())
}

phases_obj <- function(f, phases, ...) {
  opal_obj(f$data, f$parameters, f$map, random = f$random, bounds = f$bounds,
           phases = phases, ...)
}

sel_phase <- function(f, value) {
  out <- rep(if (is.logical(value)) NA else NA_real_, length(f$parameters$par_sel))
  out[!is.na(f$map$par_sel)] <- value
  out
}

test_that("NULL, all-ones and equivalent cumulative and explicit forms agree", {
  f <- phases_fixture()
  sets <- opal:::.opal_phase_sets(NULL, f$parameters, f$map)
  expect_length(sets, 1L)
  expect_identical(sets[[1L]]$log_B0, TRUE)
  expect_identical(sets[[1L]]$par_sel, as.vector(!is.na(f$map$par_sel)))
  expect_false(any(sets[[1L]]$log_h))
  expect_identical(opal:::.opal_phase_sets(list(), f$parameters, f$map), sets)
  expect_identical(opal:::.opal_phase_sets(list(log_B0 = 1, par_sel = sel_phase(f, 1)),
                                           f$parameters, f$map), sets)

  cumulative <- list(par_sel = sel_phase(f, 2))
  explicit <- list(list(par_sel = sel_phase(f, FALSE)), list())
  a <- opal:::.opal_phase_sets(cumulative, f$parameters, f$map)
  b <- opal:::.opal_phase_sets(explicit, f$parameters, f$map)
  expect_identical(a, b)
  expect_length(a, 2L)
  expect_identical(a[[1L]]$log_B0, TRUE)
  expect_false(any(a[[1L]]$par_sel))
  expect_identical(a[[2L]], sets[[1L]])

  # Explicit sets can hold a parameter again in a middle phase.
  three <- opal:::.opal_phase_sets(list(list(), list(log_B0 = FALSE), list()),
                                   f$parameters, f$map)
  expect_identical(vapply(three, function(s) s$log_B0, logical(1L)), c(TRUE, FALSE, TRUE))
  expect_identical(opal:::.opal_phases_count(cumulative), 2L)
  expect_identical(opal:::.opal_phases_count(NULL), 1L)

  # Shape: a matrix-shaped entry matching the parameter is accepted.
  m <- array(sel_phase(f, 2), dim(f$parameters$par_sel))
  expect_identical(opal:::.opal_phase_sets(list(par_sel = m), f$parameters, f$map), a)
})

test_that("phases are stored on the object and validated", {
  f <- phases_fixture()
  x <- phases_obj(f, list(par_sel = sel_phase(f, 2)))
  expect_identical(x$phases, list(par_sel = sel_phase(f, 2)))
  expect_null(phases_obj(f, NULL)$phases)
  expect_true("phases" %in% names(phases_obj(f, NULL)))

  expect_error(phases_obj(f, "a"), "must be NULL or a list")
  expect_error(phases_obj(f, list(2)), "non-empty, unique names")
  expect_error(phases_obj(f, list(log_B0 = 0)), "positive whole")
  expect_error(phases_obj(f, list(log_B0 = 1.5)), "positive whole")
  expect_error(phases_obj(f, list(log_B0 = factor(1))), "positive whole")
  expect_error(phases_obj(f, list(log_B0 = 1, list(log_B0 = TRUE))), "not a mixture")
  expect_error(phases_obj(f, list(list(log_B0 = 1))), "must be logical")
  expect_error(phases_obj(f, list(a = list(log_B0 = TRUE))), "unnamed list")
  expect_error(phases_obj(f, list(absent = 1)), "unknown parameters: absent")
  expect_error(phases_obj(f, list(list(absent = TRUE))), "unknown parameters: absent")
  # Shape and map pattern.
  expect_error(phases_obj(f, list(par_sel = c(1, 1))), "shape differs")
  expect_error(phases_obj(f, list(par_sel = array(sel_phase(f, 1), c(4, 3)))),
               "shape differs")
  expect_error(phases_obj(f, list(par_sel = rep(1, 12))), "NA exactly where")
  expect_error(phases_obj(f, list(log_h = 1)), "NA exactly where")
  expect_error(phases_obj(f, list(list(log_h = TRUE), list())), "NA exactly where")
  # Shared map levels.
  shared <- sel_phase(f, 1)
  shared[which(!is.na(shared))[1L]] <- 2
  expect_error(phases_obj(f, list(par_sel = shared)), "share a map level")
  # Contiguous phases, each freeing something.
  expect_error(phases_obj(f, list(par_sel = sel_phase(f, 3))), "contiguous from 1; .* 1, 3")
  expect_error(phases_obj(f, list(log_B0 = 2, par_sel = sel_phase(f, 2))),
               "contiguous from 1; .* 2")
  held <- list(log_B0 = FALSE, par_sel = sel_phase(f, FALSE))
  expect_error(phases_obj(f, list(held, list())), "Phase 1 frees no parameter")
  # The last phase estimates everything.
  expect_error(phases_obj(f, list(list(), list(log_B0 = FALSE))),
               "last phase must estimate .*`log_B0`")
})

test_that("random effects are free only in the last phase, and then fully", {
  f <- phases_fixture(random = TRUE)
  n <- length(f$parameters$rdev_y)
  ok <- phases_obj(f, list(rdev_y = rep(2, n)))
  sets <- opal:::.opal_phase_sets(ok$phases, ok$parameters, ok$map, ok$random)
  expect_false(any(sets[[1L]]$rdev_y))
  expect_true(all(sets[[2L]]$rdev_y))
  expect_identical(
    opal:::.opal_phase_sets(list(list(rdev_y = rep(FALSE, n)), list()),
                            ok$parameters, ok$map, ok$random), sets)
  expect_no_error(phases_obj(f, NULL))
  expect_no_error(phases_obj(f, list()))
  # Omitted means phase 1, which is not the last phase here.
  expect_error(phases_obj(f, list(log_B0 = 2)), "`rdev_y` can be free only in the last phase")
  expect_error(phases_obj(f, list(rdev_y = c(1, rep(2, n - 1L)))),
               "`rdev_y` can be free only in the last phase")
  expect_error(phases_obj(f, list(list(), list(rdev_y = c(TRUE, rep(FALSE, n - 1L))))),
               "`rdev_y` can be free only in the last phase")
  expect_error(phases_obj(f, list(list(rdev_y = rep(FALSE, n)),
                                  list(rdev_y = c(TRUE, rep(FALSE, n - 1L))))),
               "last phase must estimate .*`rdev_y`")
})

test_that("phases are checked once the parameters and map resolve", {
  f <- phases_fixture()
  phases <- list(par_sel = sel_phase(f, 2))
  pending <- opal_obj(f$data, map = f$map, bounds = f$bounds, phases = phases)
  expect_identical(summary(pending)$stage, "data")
  expect_output(print(pending), "Phases: 2 \\(resolved when")
  configured <- opal_update(pending, parameters = f$parameters)
  expect_identical(configured$phases, phases)
  expect_error(opal_obj(f$data, map = f$map, phases = list(par_sel = 0)), "positive whole")
  bad <- opal_obj(f$data, map = f$map, phases = list(absent = 2))
  expect_error(opal_update(bad, parameters = f$parameters), "unknown parameters")
  # A map change that contradicts the stored phases is refused.
  x <- phases_obj(f, phases)
  map <- f$map
  map$par_sel <- factor(rep(NA, 12))
  expect_error(opal_update(x, map = map), "NA exactly where")
  expect_identical(opal_update(x, map = map, phases = NULL)$phases, NULL)
})

test_that("phases are not part of the identity and survive updates and saves", {
  f <- phases_fixture()
  x <- opal_fit(phases_obj(f, NULL), check = FALSE)
  phases <- list(par_sel = sel_phase(f, 2))
  y <- opal_update(x, phases = phases)
  expect_identical(y$identity, x$identity)
  expect_identical(y$fit, x$fit)
  expect_identical(y$build, x$build)
  expect_identical(y$phases, phases)
  expect_identical(opal_update(y, phases = NULL)$phases, NULL)
  expect_identical(opal_update(y, phases = NULL)$identity, x$identity)
  expect_error(opal_update(x, phases = list(log_B0 = 3)), "contiguous")

  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  opal_save(y, path)
  restored <- opal_read(path, rebuild = TRUE)
  expect_identical(restored$phases, phases)
  expect_identical(restored$identity, y$identity)

  # Objects saved before `phases` existed have no such element and still read.
  legacy <- unclass(y)
  legacy$phases <- NULL
  legacy <- structure(legacy, class = class(y))
  expect_false("phases" %in% names(legacy))
  expect_no_error(validate_opal_obj(legacy))
  expect_null(summary(legacy)$phases)
})

test_that("summary() reports the phases and what each frees", {
  f <- phases_fixture()
  expect_null(summary(phases_obj(f, NULL))$phases)
  x <- phases_obj(f, list(list(par_sel = sel_phase(f, FALSE)),
                          list(log_B0 = FALSE), list()))
  s <- summary(x)$phases
  expect_identical(s$n, 3L)
  expect_identical(s$changes[[1L]], list(freed = "log_B0", held = character()))
  expect_identical(s$changes[[2L]], list(freed = "par_sel", held = "log_B0"))
  expect_identical(s$changes[[3L]], list(freed = "log_B0", held = character()))
  out <- capture.output(print(x))
  expect_true(any(grepl("^Phases: 3", out)))
  expect_true(any(grepl("^  1: \\+ log_B0$", out)))
  expect_true(any(grepl("^  2: \\+ par_sel; - log_B0$", out)))
  expect_false(any(grepl("Phases", capture.output(print(phases_obj(f, NULL))))))
})

# Fitting in phases (#186) ----------------------------------------------------

opaka_phases_obj <- function(phases = NULL) {
  inputs <- opaka_quickstart_inputs()
  opal_obj(inputs$data, inputs$parameters, inputs$map, phases = phases)
}

# Cumulative phases with the named parameters in phase `k`.
opaka_phase <- function(x, k, names) {
  lapply(stats::setNames(nm = names), function(p) {
    v <- rep(k, length(x$parameters[[p]]))
    if (!is.null(x$map[[p]])) v[is.na(x$map[[p]])] <- NA
    v
  })
}

# Opakapaka fits warn "NA/NaN function evaluation" from nlminb(), phased or not.
fit_quiet <- function(...) suppressWarnings(opal_fit(...))

# Each phase's `par` and `active`: free elements are the last pass's `par`,
# held ones the previous phase's (phase 1: the start), and the last phase's
# `par` is its last pass's.
expect_phase_points <- function(fit, start) {
  opt <- fit$fit$diagnostics$optimisation
  previous <- start
  for (p in opt$phases) {
    last <- p$passes[[length(p$passes)]]$par
    expect_identical(names(p$par), names(fit$fit$opt$par))
    expect_identical(names(p$active), names(fit$fit$opt$par))
    expect_type(p$active, "logical")
    expect_identical(sum(p$active), p$n_free)
    expect_identical(unname(p$par[p$active]), unname(last))
    expect_identical(unname(p$par[!p$active]), unname(previous[!p$active]))
    previous <- p$par
  }
  final <- opt$phases[[length(opt$phases)]]
  expect_true(all(final$active))
  expect_identical(unname(final$par), unname(opt$passes[[length(opt$passes)]]$par))
}

strip_elapsed <- function(record) {
  record$elapsed <- NULL
  record$newton$elapsed <- NULL
  record
}

test_that("one phase takes the unphased path exactly", {
  base <- fit_quiet(opaka_phases_obj(), check = FALSE)
  x <- opaka_phases_obj()
  ones <- opal_update(x, phases = opaka_phase(x, 1, c("par_sel", "rdev_y")))
  for (y in list(ones, opal_update(x, phases = list()))) {
    fit <- fit_quiet(y, check = FALSE)
    expect_identical(fit$fit$opt, base$fit$opt)
    expect_identical(strip_elapsed(fit$fit$diagnostics$optimisation),
                     strip_elapsed(base$fit$diagnostics$optimisation))
    expect_null(fit$fit$diagnostics$optimisation$phases)
  }
})

test_that("a phased Opakapaka fit reaches the one-phase optimum and passes the check", {
  x <- opaka_phases_obj()
  one <- fit_quiet(x, newton_steps = 5L)
  phased <- opal_update(x, phases = opaka_phase(x, 2, c("par_sel", "rdev_y")))
  messages <- testthat::capture_messages(
    two <- fit_quiet(phased, newton_steps = 5L, verbose = 1L))
  expect_true(any(grepl(
    "phase 1/2: 47 of 127 parameters free (log_B0, log_cpue_q, init_rdev_a)",
    messages, fixed = TRUE)))
  expect_true(any(grepl("phase 2/2: all 127 parameters free", messages, fixed = TRUE)))
  expect_equal(two$fit$opt$objective, one$fit$opt$objective, tolerance = 1e-8)
  expect_true(two$validation$fit$passes)
  expect_identical(two$identity$target, one$identity$target)
  opt <- two$fit$diagnostics$optimisation
  expect_length(opt$phases, 2L)
  expect_identical(vapply(opt$phases, `[[`, 0L, "phase"), 1:2)
  expect_identical(opt$phases[[1L]]$free, c("log_B0", "log_cpue_q", "init_rdev_a"))
  expect_identical(opt$phases[[1L]]$n_free, 47L)
  expect_identical(opt$phases[[2L]]$n_free, length(two$fit$opt$par))
  expect_length(opt$phases[[1L]]$passes, 2L)
  # The last phase's passes are the fit's own; the polish follows them.
  expect_identical(opt$phases[[2L]]$passes, opt$passes)
  expect_identical(opt$phases[[2L]]$objective, opt$passes[[2L]]$objective)
  expect_false(is.null(opt$newton))
  expect_lt(opt$max_gradient, 1e-8)
  # Phase 1 fits fewer parameters to the same objective, so it ends higher.
  expect_gt(opt$phases[[1L]]$objective, opt$phases[[2L]]$objective)
  for (p in opt$phases) {
    expect_true(is.finite(p$max_gradient) && p$max_gradient_kkt <= p$max_gradient)
    expect_named(p$elapsed, c("build", "passes", "total"))
    expect_length(p$elapsed$passes, 2L)
  }
  expect_gte(opt$elapsed$total, sum(vapply(opt$phases, function(p) p$elapsed$total, 0)))
  expect_phase_points(two, opal_rtmb(opal_build(phased), fresh = TRUE)$par)
  expect_identical(sum(!opt$phases[[1L]]$active), 80L)

  # The equivalent explicit form gives the same fit.
  held <- lapply(opaka_phase(x, 1, c("par_sel", "rdev_y")), function(v) v != 1)
  explicit <- list(held, list())
  again <- fit_quiet(opal_update(x, phases = explicit), newton_steps = 5L, check = FALSE)
  expect_identical(again$fit$opt, two$fit$opt)
})

test_that("held elements keep their values through a phase", {
  x <- opal_build(opaka_phases_obj())
  x <- opal_update(x, phases = opaka_phase(x, 2, "rdev_y"))
  object <- opal_rtmb(x, fresh = TRUE)
  sets <- opal:::.opal_phase_sets(x$phases, x$parameters, x$map, x$random)
  active <- opal:::.opal_phase_active(sets[[1L]], x$parameters, x$map)
  expect_identical(sum(!active), sum(names(object$par) == "rdev_y"))
  control <- list(eval.max = 10000L, iter.max = 10000L)
  out <- suppressWarnings(opal:::.opal_optimise_phases(x, object, sets, object$par, control, 1L))
  expect_identical(out$par[!active], object$par[!active])
  expect_false(isTRUE(all.equal(out$par[active], object$par[active])))
  # A phase's objective is the full objective with the held elements fixed.
  expect_equal(object$fn(out$par), out$records[[1L]]$objective, tolerance = 1e-10)
})

test_that("phases combine with start, a middle phase that holds again, and verbose", {
  x <- opaka_phases_obj()
  x <- opal_update(x, phases = opaka_phase(x, 2, "rdev_y"))
  starts <- opal_jitter(opal_build(x), n = 1L, seed = 1L, include_start = FALSE)
  fit <- fit_quiet(x, start = starts[1L], check = FALSE, newton_steps = 5L)
  opt <- fit$fit$diagnostics$optimisation
  expect_identical(opt$start$label, names(starts)[1L])
  expect_length(opt$phases, 2L)
  expect_phase_points(fit, starts[[1L]])
  expect_false(identical(unname(opt$phases[[1L]]$par[!opt$phases[[1L]]$active]),
                         unname(opal_rtmb(opal_build(x), fresh = TRUE)$par[
                           !opt$phases[[1L]]$active])))
  expect_equal(fit$fit$opt$objective, fit_quiet(opaka_phases_obj(), newton_steps = 5L,
                                               check = FALSE)$fit$opt$objective,
               tolerance = 1e-6)

  # Three explicit phases: log_B0 held again in the middle one.
  y <- opaka_phases_obj()
  held <- lapply(opaka_phase(y, 1, c("par_sel", "rdev_y")), function(v) v != 1)
  y <- opal_update(y, phases = list(held, list(log_B0 = FALSE), list()))
  messages <- testthat::capture_messages(
    three <- fit_quiet(y, check = FALSE, newton_steps = 5L, verbose = TRUE))
  expect_identical(sum(grepl("^opal_fit: phase [123]/3", messages)), 3L)
  expect_identical(sum(grepl("^opal_fit: pass ", messages)), 6L)
  rec <- three$fit$diagnostics$optimisation$phases
  expect_phase_points(three, opal_rtmb(opal_build(y), fresh = TRUE)$par)
  expect_false(rec[[2L]]$active[["log_B0"]])
  expect_identical(rec[[2L]]$par[["log_B0"]], rec[[1L]]$par[["log_B0"]])
  expect_false("log_B0" %in% rec[[2L]]$free)
  expect_true("log_B0" %in% rec[[3L]]$free)
  expect_equal(three$fit$opt$objective, fit$fit$opt$objective, tolerance = 1e-6)
})

test_that("phased fits of random-effect models are refused for now", {
  x <- small_opal_object(random = TRUE)
  phased <- opal_update(x, phases = list(rdev_y = rep(2, length(x$parameters$rdev_y))))
  expect_error(fit_quiet(phased, check = FALSE), "random effects is not yet supported")
  one <- fit_quiet(opal_update(x, phases = list()), check = FALSE)
  expect_identical(one$fit$opt, fit_quiet(x, check = FALSE)$fit$opt)
})
