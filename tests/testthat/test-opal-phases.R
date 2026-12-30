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
  # The error says so, with a list that works as it is printed.
  advised <- function(f, phases) {
    text <- tryCatch(phases_obj(f, phases), error = conditionMessage)
    expect_match(text, fixed = TRUE,
                 "A parameter that is given no phase is free from phase 1. Use phases = list(")
    copied <- eval(parse(text = sub(".*Use phases = (.*)\\.$", "\\1", text)))
    expect_no_error(phases_obj(f, copied))
    copied
  }
  expect_identical(advised(f, list(log_B0 = 2)), list(log_B0 = 2, rdev_y = rep(2, n)))
  # The random effects alone in a middle phase: the phase after them moves up.
  sel <- sel_phase(f, 3)
  expect_identical(advised(f, list(par_sel = sel, rdev_y = rep(2, n))),
                   list(par_sel = sel_phase(f, 2), rdev_y = rep(2, n)))
  # A fixed deviation has no phase, and without a parameter left in phase 1 there is one phase.
  few <- f
  few$map$par_sel <- factor(rep(NA, length(f$parameters$par_sel)))
  few$map$rdev_y <- factor(c(NA, seq_len(n - 1L)))
  few_free <- names(few$parameters)[vapply(names(few$parameters), function(name) {
    is.null(few$map[[name]]) || !all(is.na(few$map[[name]]))
  }, NA)]
  expect_setequal(few_free, c("log_B0", "rdev_y"))
  expect_identical(advised(few, list(log_B0 = 2)), list(log_B0 = 1, rdev_y = c(NA, rep(1, n - 1L))))
  # R cuts a message at 1000 characters: a long vector is written in runs of equal values.
  long <- function(fixed) {
    level <- replace(seq_len(300L), fixed, NA)
    text <- tryCatch(.opal_phase_sets(list(log_B0 = 2), list(log_B0 = 0, rdev_y = numeric(300)),
                                      list(rdev_y = factor(level)), "rdev_y"),
                     error = conditionMessage)
    expect_lt(nchar(text), 500L)
    copied <- eval(parse(text = sub(".*Use phases = (.*)\\.$", "\\1", text)))
    expect_identical(copied, list(log_B0 = 1, rdev_y = ifelse(is.na(level), NA, 1)))
  }
  long(1L)
  long(c(1:6, 150L, 299:300))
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

test_that("random effects are estimated in the last phase only (#187)", {
  x <- small_opal_object(random = TRUE)
  n <- length(x$parameters$rdev_y)
  phased <- opal_update(x, phases = list(rdev_y = rep(2, n)))
  one <- fit_quiet(x)
  messages <- testthat::capture_messages(two <- fit_quiet(phased, verbose = 1L))
  expect_true(any(grepl("phase 1/2: 1 of 1 parameters free (log_B0)", messages,
                        fixed = TRUE)))
  expect_true(any(grepl("phase 2/2: all 1 parameters free (random effects rdev_y integrated out)",
                        messages, fixed = TRUE)))
  # The one-phase random-effects optimum, and the same check result.
  expect_equal(two$fit$opt$objective, one$fit$opt$objective, tolerance = 1e-6)
  expect_equal(two$fit$opt$par, one$fit$opt$par, tolerance = 1e-4)
  expect_equal(two$fit$parameters$rdev_y, one$fit$parameters$rdev_y, tolerance = 1e-4)
  expect_identical(two$validation$fit$passes, one$validation$fit$passes)
  expect_identical(two$identity$target, one$identity$target)
  opt <- two$fit$diagnostics$optimisation
  expect_length(opt$phases, 2L)
  expect_identical(opt$phases[[1L]]$free, "log_B0")
  expect_identical(opt$phases[[2L]]$free, c("log_B0", "rdev_y"))
  # par and active cover the fixed effects, as opt$par does.
  expect_phase_points(two, opal_rtmb(opal_build(phased), fresh = TRUE)$par)
  # The last phase's gradient is the final point's (the polish never moves a
  # random-effect fit), not a second Laplace gradient.
  expect_identical(opt$phases[[2L]]$par, two$fit$opt$par)
  expect_identical(opt$phases[[2L]][c("max_gradient", "max_gradient_kkt", "kkt_masked")],
                   opt[c("max_gradient", "max_gradient_kkt", "kkt_masked")])

  # Phase 1 is the fixed-effect fit with the random effects held at their
  # starting values: the same as fitting that model with rdev_y fixed by its
  # map.
  map <- x$map
  map$rdev_y <- factor(rep(NA, n))
  manual <- fit_quiet(opal_obj(x$data, x$parameters, map, bounds = x$bounds), check = FALSE)
  p1 <- opt$phases[[1L]]
  expect_identical(lapply(p1$passes, `[[`, "par"),
                   lapply(manual$fit$diagnostics$optimisation$passes, `[[`, "par"))
  expect_identical(p1$objective, manual$fit$opt$objective)
  # A random effect free before the last phase is still refused.
  expect_error(opal_update(x, phases = list(log_B0 = 2)),
               "`rdev_y` can be free only in the last phase")
})

test_that("tied random effects are held at their level's mean in earlier phases", {
  # Review of #208: RTMB starts a map level shared by random-effect entries
  # at the mean of their starting values, so the earlier phases hold them
  # there too, not at the entries' own values.
  x <- small_opal_object(random = TRUE)
  n <- length(x$parameters$rdev_y)
  parameters <- x$parameters
  parameters$rdev_y[1:2] <- c(0.2, 0.6)
  map <- x$map
  map$rdev_y <- factor(c(1, 1, seq_len(n - 2L) + 1L))
  tied <- opal_obj(x$data, parameters, map, random = "rdev_y", bounds = x$bounds,
                   phases = list(rdev_y = rep(2, n)))
  object <- opal_rtmb(opal_build(tied), fresh = TRUE)
  held <- opal:::.opal_phase_parameters(tied, object, object$par)$rdev_y
  expect_identical(held[1:2], c(0.4, 0.4))
  # Phase 1 equals the fixed-effect fit with rdev_y fixed at those values.
  fixed <- parameters
  fixed$rdev_y[1:2] <- 0.4
  map_fixed <- map
  map_fixed$rdev_y <- factor(rep(NA, n))
  manual <- fit_quiet(opal_obj(x$data, fixed, map_fixed, bounds = x$bounds), check = FALSE)
  fit <- fit_quiet(tied, check = FALSE)
  p1 <- fit$fit$diagnostics$optimisation$phases[[1L]]
  expect_identical(lapply(p1$passes, `[[`, "par"),
                   lapply(manual$fit$diagnostics$optimisation$passes, `[[`, "par"))
  expect_identical(p1$objective, manual$fit$opt$objective)
  # Entries the map fixes keep their own values.
  map$rdev_y <- factor(c(1, NA, seq_len(n - 2L) + 1L))
  part <- opal_obj(x$data, parameters, map, random = "rdev_y", bounds = x$bounds,
                   phases = list(rdev_y = c(2, NA, rep(2, n - 2L))))
  object <- opal_rtmb(opal_build(part), fresh = TRUE)
  expect_identical(opal:::.opal_phase_parameters(part, object, object$par)$rdev_y[1:2],
                   c(0.2, 0.6))
})

test_that("a phased random-effect fit attaches the optimiser's random effects", {
  # Review of #208: attachment re-solves the random effects on a fresh tape
  # (as for a one-phase fit); they match the optimiser tape's at opt$par.
  x <- small_opal_object(random = TRUE)
  n <- length(x$parameters$rdev_y)
  y <- opal_build(opal_update(x, phases = list(rdev_y = rep(2, n))))
  object <- opal_rtmb(y, fresh = TRUE)
  sets <- opal:::.opal_phase_sets(y$phases, y$parameters, y$map, y$random)
  control <- list(eval.max = 10000L, iter.max = 10000L)
  start <- suppressWarnings(opal:::.opal_optimise_phases(y, object, sets, object$par,
                                                         control, 1L))$par
  opt <- suppressWarnings(stats::nlminb(start, object$fn, object$gr, lower = y$bounds$lower,
                                        upper = y$bounds$upper, control = control))
  invisible(object$fn(opt$par))
  random <- object$env$random
  attached <- opal_attach_fit(y, opt, check = FALSE)
  expect_lt(max(abs(attached$fit$last_par_best[random] - object$env$last.par.best[random])),
            1e-8)
  expect_identical(attached$fit$opt$objective, opt$objective)
})

test_that("random-effect phases combine with start, newton_steps and one phase", {
  x <- small_opal_object(random = TRUE)
  n <- length(x$parameters$rdev_y)
  phased <- opal_update(x, phases = list(rdev_y = rep(2, n)))
  # One phase (list(), all ones not possible with log_B0 alone) is the
  # unphased random-effects fit, record included.
  base <- fit_quiet(x, check = FALSE)
  flat <- fit_quiet(opal_update(x, phases = list()), check = FALSE)
  expect_identical(flat$fit$opt, base$fit$opt)
  expect_identical(strip_elapsed(flat$fit$diagnostics$optimisation),
                   strip_elapsed(base$fit$diagnostics$optimisation))
  # newton_steps: the #178 warning, no steps, and the last phase recorded.
  expect_warning(
    polished <- opal_fit(phased, check = FALSE, newton_steps = 3L),
    "`newton_steps` is ignored for models with random effects")
  opt <- polished$fit$diagnostics$optimisation
  expect_identical(opt$newton$stopped, "random_effects")
  expect_identical(opt$newton$steps, 0L)
  expect_identical(opt$phases[[2L]]$par, polished$fit$opt$par)
  expect_false(is.null(opt$phases[[2L]]$max_gradient))
  # start: phase 1 starts there; the fit reaches the same optimum.
  start <- list(moved = c(log_B0 = 16))
  started <- fit_quiet(phased, check = FALSE, start = start)
  so <- started$fit$diagnostics$optimisation
  expect_identical(so$start$label, "moved")
  expect_phase_points(started, start[[1L]])
  expect_equal(started$fit$opt$objective, base$fit$opt$objective, tolerance = 1e-6)
})


# Review of #206: map level order and names in the phase records ------------

# small_opal_object() with par_sel (2 x 6, column-major) mapped by `levels`
# (one per element, NA fixed) and optionally rdev_y by `rdev`. Its
# selectivity is external, so par_sel does not change the objective: these
# cases check the phase map, the layout and the records; the Opakapaka cases
# below check that estimates land on the right elements.
reordered_obj <- function(levels, lower, upper, phases = NULL, par_sel = NULL,
                          rdev = NULL) {
  x <- small_opal_object()
  map <- x$map
  map$par_sel <- factor(c(levels, rep(NA, 12L - length(levels))))
  if (!is.null(rdev)) map$rdev_y <- factor(c(rdev, rep(NA, length(x$parameters$rdev_y) -
                                                         length(rdev))))
  parameters <- x$parameters
  if (!is.null(par_sel)) parameters$par_sel[seq_along(par_sel)] <- par_sel
  opal_obj(x$data, parameters, map, bounds = list(lower = lower, upper = upper),
           phases = phases)
}

# Phase 1 of `phased` against a one-phase fit of the same model with the
# held elements fixed by its map (`manual`, its own bounds): the same passes,
# and the record's par/active/bounds on the right elements.
expect_phase_one_matches <- function(phased, manual, n_held) {
  fit <- fit_quiet(phased, check = FALSE, n_passes = 1L)
  ref <- fit_quiet(manual, check = FALSE, n_passes = 1L)
  p1 <- fit$fit$diagnostics$optimisation$phases[[1L]]
  expect_identical(sum(!p1$active), n_held)
  expect_identical(unname(p1$passes[[1L]]$par), unname(ref$fit$opt$par))
  expect_identical(p1$passes[[1L]]$objective, ref$fit$opt$objective)
  expect_identical(unname(p1$par[p1$active]), unname(ref$fit$opt$par))
  start <- opal_rtmb(opal_build(phased), fresh = TRUE)$par
  expect_identical(unname(p1$par[!p1$active]), unname(start[!p1$active]))
  expect_phase_points(fit, start)
  # Bounds subset on the right elements: the phase point is inside them.
  b <- opal_build(phased)$bounds
  expect_true(all(p1$par >= b$lower & p1$par <= b$upper))
  fit
}

test_that("phase maps keep the map's level order (reordered levels)", {
  # par_sel elements 1-3 have levels 2, 1, 3; elements 1 and 2 free first.
  # Active order: log_B0, level 1 (element 2), level 2 (element 1), level 3.
  lower <- c(13, 30, 20, 0.1)
  upper <- c(22, 60, 55, 50)
  phases <- list(par_sel = c(1, 1, 2, rep(NA, 9)))
  for (par_sel in list(NULL, c(42, 42))) {
    phased <- reordered_obj(c(2, 1, 3), lower, upper, phases, par_sel)
    expect_identical(
      opal:::.opal_phase_map(opal:::.opal_phase_sets(phased$phases, phased$parameters,
                                                     phased$map)[[1L]],
                             phased$parameters, phased$map)$par_sel,
      factor(c(2, 1, NA, rep(NA, 9)), levels = c("1", "2")))
    manual <- reordered_obj(c(2, 1, NA), lower[1:3], upper[1:3], NULL, par_sel)
    fit <- expect_phase_one_matches(phased, manual, 1L)
    p1 <- fit$fit$diagnostics$optimisation$phases[[1L]]
    expect_identical(unname(p1$active), c(TRUE, TRUE, TRUE, FALSE))
    # The explicit equivalent gives the same fit.
    explicit <- list(list(par_sel = c(TRUE, TRUE, FALSE, rep(NA, 9))), list())
    again <- fit_quiet(opal_update(phased, phases = explicit), check = FALSE, n_passes = 1L)
    expect_identical(again$fit$opt, fit$fit$opt)
    expect_identical(again$fit$diagnostics$optimisation$phases[[1L]]$par, p1$par)
  }
})

test_that("phase maps keep the map's level order (shared levels)", {
  # Levels 3, 3, 1, 1, 2, 2 on par_sel elements 1-6; levels 3 and 1 free
  # first. Active order: log_B0, level 1, level 2, level 3.
  lower <- c(13, 1, 0.1, 1)
  upper <- c(22, 20, 10, 60)
  phases <- list(par_sel = c(1, 1, 1, 1, 2, 2, rep(NA, 6)))
  for (par_sel in list(c(40, 40, 5, 5, 1, 1), c(4, 4, 4, 4, 4, 4))) {
    phased <- reordered_obj(c(3, 3, 1, 1, 2, 2), lower, upper, phases, par_sel)
    manual <- reordered_obj(c(3, 3, 1, 1, NA, NA), lower[c(1, 2, 4)], upper[c(1, 2, 4)],
                            NULL, par_sel)
    fit <- expect_phase_one_matches(phased, manual, 1L)
    p1 <- fit$fit$diagnostics$optimisation$phases[[1L]]
    expect_identical(unname(p1$active), c(TRUE, TRUE, FALSE, TRUE))
    explicit <- list(list(par_sel = c(rep(TRUE, 4), FALSE, FALSE, rep(NA, 6))), list())
    again <- fit_quiet(opal_update(phased, phases = explicit), check = FALSE, n_passes = 1L)
    expect_identical(again$fit$opt, fit$fit$opt)
  }
})

# Opakapaka with par_sel's estimated elements (1, 3, 4, 12, 18) mapped to
# `levels`, `values` as their starting values, the levels `first` free in
# phase 1 (with init_rdev_a, log_B0, log_cpue_q) and the other par_sel levels
# and rdev_y in phase 2; and the phase 1 model fitted on its own (`manual`:
# par_sel's other levels and rdev_y fixed by its map, the phase's bounds).
opaka_reordered_case <- function(levels, first, values = NULL) {
  x <- opal_build(opaka_phases_obj())
  estimated <- which(!is.na(x$map$par_sel))
  level <- rep(NA_character_, length(x$map$par_sel))
  level[estimated] <- as.character(levels)
  map <- x$map
  map$par_sel <- factor(level)
  parameters <- x$parameters
  if (!is.null(values)) parameters$par_sel[estimated] <- values
  base <- opal_build(opal_obj(x$data, parameters, map))
  phases <- list(par_sel = ifelse(is.na(level), NA, ifelse(level %in% first, 1, 2)),
                 rdev_y = rep(2, length(parameters$rdev_y)))
  phased <- opal_update(base, phases = phases)
  sets <- opal:::.opal_phase_sets(phased$phases, phased$parameters, phased$map)
  active <- opal:::.opal_phase_active(sets[[1L]], phased$parameters, phased$map)
  manual_map <- map
  manual_map$par_sel <- factor(ifelse(level %in% first, level, NA),
                               levels = intersect(levels(map$par_sel), first))
  manual_map$rdev_y <- factor(rep(NA, length(parameters$rdev_y)))
  manual <- opal_obj(x$data, parameters, manual_map,
                     bounds = list(lower = unname(base$bounds$lower[active]),
                                   upper = unname(base$bounds$upper[active])))
  list(phased = phased, manual = manual, n_held = sum(!active))
}

test_that("Opakapaka par_sel maps out of element order phase correctly", {
  # Opakapaka's own map: elements 1, 3, 4, 12, 18 have levels 1, 3, 2, 4, 5,
  # so freeing levels 3 and 2 (elements 3 and 4) first lists them in the
  # opposite order to their positions. Unequal starts, then equal ones (a
  # swap of the two would then pass any check on starting values).
  start <- c(-0.4523274, -1.0670909, -1.8515694, -2.3168230, -1.5227950)
  for (values in list(NULL, replace(start, 2:3, -1.5))) {
    case <- opaka_reordered_case(c(1, 3, 2, 4, 5), c("3", "2"), values)
    expect_phase_one_matches(case$phased, case$manual, 78L)
  }
  # Shared levels: elements 1 and 3 share level 3, elements 12 and 18 level 2;
  # levels 3 and 1 free first. Starts unequal across the free levels, then
  # equal.
  for (values in list(c(-0.8, -0.8, -1.8, -2, -2), c(-1.2, -1.2, -1.2, -2, -2))) {
    case <- opaka_reordered_case(c(3, 3, 1, 2, 2), c("3", "1"), values)
    expect_phase_one_matches(case$phased, case$manual, 76L)
  }
})

test_that("a phase's KKT record names elements as in the full layout", {
  expect_identical(
    opal:::.opal_kkt_gradient(c(a = 0, b = 1), c(1, 0), lower = c(0, 0),
                              labels = c("rdev_y[2]", "log_B0"))$kkt_masked,
    "rdev_y[2]")
  # rdev_y[1] and rdev_y[2] estimated; only rdev_y[2] free in phase 1, started
  # at 0.3 (where the recruitment penalty's gradient is about 0.8) inside a
  # bound interval narrower than the KKT tolerance, so it is held there.
  lower <- c(13, -1, 0.3 - 1e-10)
  upper <- c(22, 1, 0.3 + 1e-10)
  x <- small_opal_object()
  parameters <- x$parameters
  parameters$rdev_y[2] <- 0.3
  map <- x$map
  map$rdev_y <- factor(c(1, 2, rep(NA, length(x$parameters$rdev_y) - 2L)))
  phases <- list(list(rdev_y = c(FALSE, TRUE, rep(NA, length(x$parameters$rdev_y) - 2L))),
                 list())
  phased <- opal_obj(x$data, parameters, map, bounds = list(lower = lower, upper = upper),
                     phases = phases)
  fit <- fit_quiet(phased, check = FALSE, n_passes = 1L)
  p1 <- fit$fit$diagnostics$optimisation$phases[[1L]]
  expect_identical(names(p1$active)[p1$active], c("log_B0", "rdev_y"))
  expect_identical(p1$kkt_masked, "rdev_y[2]")
  expect_gt(p1$max_gradient, 0.1)
  expect_lt(p1$max_gradient_kkt, p1$max_gradient)
})

# opal_phases() (#188) ---------------------------------------------------------

test_that("opal_phases() builds a cumulative phases list from parameter names", {
  x <- opal_build(opaka_phases_obj())
  phases <- opal_phases(x, par_sel = 2, rdev_y = 3)
  expect_named(phases, c("par_sel", "rdev_y"))
  expect_identical(dim(phases$par_sel), dim(x$parameters$par_sel))
  expect_identical(is.na(as.vector(phases$par_sel)), as.vector(is.na(x$map$par_sel)))
  expect_true(all(phases$par_sel[!is.na(phases$par_sel)] == 2L))
  expect_identical(phases$rdev_y, rep(3L, 75L))
  # Same phase sets as the hand-written list; opal_update() accepts it.
  sets <- opal:::.opal_phase_sets(phases, x$parameters, x$map)
  expect_length(sets, 3L)
  expect_identical(sets, opal:::.opal_phase_sets(
    c(opaka_phase(x, 2, "par_sel"), opaka_phase(x, 3, "rdev_y")), x$parameters, x$map))
  y <- opal_update(x, phases = phases)
  expect_identical(y$phases, phases)
  expect_identical(y$identity, x$identity)
  expect_identical(opal_phases(x), list())
  expect_identical(opal_phases(x, log_B0 = 1)$log_B0, 1L)
})

test_that("opal_phases() rejects invalid input", {
  x <- opal_build(opaka_phases_obj())
  expect_error(opal_phases(opal_obj(opaka_quickstart_inputs()$data), log_B0 = 2),
               "opal_build\\(\\) first")
  expect_error(opal_phases(x, 2), "non-empty, unique names")
  expect_error(opal_phases(x, absent = 2), "Unknown parameters: absent")
  expect_error(opal_phases(x, par_sel = 0), "whole numbers of at least 1: par_sel")
  expect_error(opal_phases(x, par_sel = 1.5), "whole numbers")
  expect_error(opal_phases(x, par_sel = c(1, 2)), "whole numbers")
  expect_error(opal_phases(x, log_h = 2), "`log_h` is fixed by the map")
  expect_error(opal_phases(x, par_sel = 3), "contiguous from 1")
  r <- small_opal_object(random = TRUE)
  expect_error(opal_phases(r, log_B0 = 2), "`rdev_y` can be free only in the last phase")
  expect_identical(opal_phases(r, rdev_y = 2)$rdev_y, rep(2L, length(r$parameters$rdev_y)))
})

test_that("profiles of a phased fit use one phase when the plan names the parameter", {
  f <- phases_fixture()
  x <- suppressWarnings(opal_fit(phases_obj(f, list(par_sel = sel_phase(f, 2))),
                                 check = FALSE))
  value <- x$fit$parameters$par_sel[1]
  x <- opal_profile(x, "par_sel", value + c(0, 0.05))
  result <- opal_derived(x, "profile")
  expect_true(all(is.na(result$table$error)))
  expect_equal(result$table$delta[1], 0, tolerance = 1e-6)
  expect_null(result$fits[[1]]$phases)
  expect_null(result$fits[[1]]$fit$diagnostics$optimisation$phases)
  expect_identical(x$phases, list(par_sel = sel_phase(f, 2)))
})
