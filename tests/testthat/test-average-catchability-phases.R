# Phases where opal averages over catchability (#444, R/average-catchability.R). The other tests are in
# test-average-catchability.R and test-average-catchability-uses.R.

test_that("the phases before the last estimate q, and the last starts from there", {
  cfg <- ac_edit(ac_config(), init = 0.002)
  cfg <- s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2))
  x <- s301_object(cfg)
  starts <- list()
  passes <- .opal_optimise_passes
  local_mocked_bindings(.opal_optimise_passes = function(object, start, ...) {
    starts[[length(starts) + 1L]] <<- list(par = start, all = object$env$last.par.best)
    passes(object, start, ...)
  })
  fit <- ac_fit(x)
  records <- opal_phase_records(fit)
  expect_identical(records$n_free, c(2L, 1L))
  # Phase 1 by hand: deviations of 0 with a bias adjustment of 1.
  joint <- s301_joint(b = rep(1, 5))
  hand <- s301_optimum(s301_tape(joint, log_B0 = log(900), map = list(rdev_y = factor(rep(NA, 5)))))
  first <- records$par[[1]]
  expect_named(first, c("log_B0", "log_cpue_q"))
  expect_within(records$objective[1], hand$objective, tolerance = 1e-7)
  expect_within(first[["log_B0"]], hand$par[["log_B0"]], tolerance = 1e-3)
  # The last phase starts where phase 1 ended, in B0 and in q.
  last <- starts[[length(starts)]]
  expect_identical(last$par[["log_B0"]], first[["log_B0"]])
  expect_identical(last$all[["log_cpue_q"]], first[["log_cpue_q"]])
  expect_gt(abs(first[["log_cpue_q"]] - log(ac_q(cfg)$init)), 0.1)
  # And gives the fit in one phase.
  expect_equal(fit$fit$opt$objective, ac_fit(ac_config())$fit$opt$objective, tolerance = 1e-8)
  expect_named(fit$fit$opt$par, "log_B0")
})

test_that("a phased refit from a given start begins as the first fit from it does", {
  for (average in c("auto", "no")) {
    cfg <- ac_edit(ac_config(average = average), init = 0.05)
    cfg <- s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2))
    x <- s301_object(cfg)
    fit <- ac_fit(x)
    start <- s301_quiet(opal_jitter(fit, 1, scale = 0.2, around = "start", seed = 1))[[1]]
    again <- opal_phase_records(ac_fit(fit, start = start))
    first <- opal_phase_records(ac_fit(x, start = start))
    expect_identical(again$objective, first$objective, info = average)
    expect_identical(again$par, first$par, info = average)
    # Without a start it goes on from the fit, also in the deviations.
    on <- opal_phase_records(ac_fit(fit))
    expect_gt(abs(on$objective[1] - first$objective[1]), 0.01)
  }
  many <- s301_quiet(opal_multistart(fit, list(a = start)))
  expect_equal(many$table$objective, fit$fit$opt$objective, tolerance = 1e-6)
  # The engine of 0.2.0 still holds the deviations at those of the fit.
  old <- s301_quiet(opal_obj(opal_setup(ac_set(cfg, "centred"), engine = "0.2.0")))
  fit <- ac_fit(old)
  start <- s301_quiet(opal_rtmb(opal_build(old)))$par
  objective <- function(x) opal_phase_records(ac_fit(x, start = start))$objective[1]
  expect_gt(abs(objective(fit) - objective(old)), 0.01)
})

test_that("phases with several values, one shared and one fixed, keep the places", {
  cfg <- ac_edit(ac_share(ac_three(), c(1L, 3L)), init = 0.007, rows = 2L)
  x <- s301_object(s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2)))
  x <- s301_quiet(opal_build(x))
  object <- opal_rtmb(x)
  model <- .opal_phase_model(x, object, object$par)
  expect_identical(model$x$random, "rdev_est")
  expect_named(model$par, c("log_B0", "log_cpue_q", "log_cpue_q"))
  level <- as.integer(x$map$log_cpue_q)
  expect_equal(unname(model$par[-1]), log(c(0.003, 0.007))[order(level[1:2])], tolerance = 1e-9)
  # It starts where opal_fit() is told to, not at the start of the object.
  expect_equal(.opal_phase_model(x, object, object$par + 0.3)$par[["log_B0"]], log(900) + 0.3,
               tolerance = 1e-12)
  # B0 keeps its bounds, q has none.
  expect_identical(unname(model$x$bounds$lower), c(unname(x$bounds$lower), -Inf, -Inf))
  expect_identical(unname(model$x$bounds$upper), c(unname(x$bounds$upper), Inf, Inf))
  after <- .opal_phase_last_start(x, object, replace(model$par, 2:3, c(-6, -5)))
  expect_named(after, "log_B0")
  random <- object$env$last.par.best
  expect_identical(unname(random[names(random) == "log_cpue_q"]), c(-6, -5))
  expect_identical(unname(random[names(random) == "rdev_est"]), rep(0, 5))
  expect_lt(ac_fit(x)$fit$max_gradient %||% 0, 1e-3)
})

test_that("q can wait for the last phase too, and other random effects must", {
  x <- s301_quiet(opal_build(s301_object(ac_config(average = "yes"))))
  late <- opal_update(x, phases = opal_phases(x, log_cpue_q = 2, rdev_est = 2, names = "internal"))
  expect_equal(ac_fit(late)$fit$opt$objective, ac_fit(x)$fit$opt$objective, tolerance = 1e-8)
  expect_error(opal_phases(x, log_cpue_q = 2, names = "internal"), "can be free only in the last phase")
  # One that the user made random must wait as well.
  own <- s301_quiet(opal_build(s301_object(ac_edit(ac_config(average = "no"), random = TRUE))))
  expect_error(opal_phases(own, rdev_est = 2, names = "internal"), "`log_cpue_q` can be free only in the last phase")
})

test_that("opal_phases() takes an averaged q by name in an early phase, other random effects not", {
  x <- s301_object(ac_config())
  q <- grep("catchability", opal_parameter_names(x)$label, value = TRUE)
  give <- function(x, ...) opal_phases(x, B0 = 2, ..., recruitment_deviation = 3)
  phases <- do.call(give, c(list(x), stats::setNames(list(1), q)))
  y <- s301_quiet(opal_update(x, phases = phases))
  expect_identical(opal_phase_records(ac_fit(y))$n_free, c(1L, 2L, 1L))
  # summary() shows the same phases.
  shown <- utils::capture.output(print(summary(y)))
  expect_true(any(grepl("catchability", shown)))
  # The advice moves the deviations and leaves q where it is.
  said <- tryCatch(do.call(opal_phases, c(list(x, B0 = 2, recruitment_deviation = 1),
                                          stats::setNames(list(1), q))),
                   opal_phases_random = conditionMessage)
  expect_match(said, "'recruitment_deviation.*' is a random effect")
  call <- regmatches(said, regexpr("opal_phases\\(x, .*\\)", said))
  right <- eval(parse(text = call), list(x = x), asNamespace("opal"))
  expect_identical(lapply(.opal_phases_plain(right), unique)[c("log_cpue_q", "log_B0", "rdev_est")],
                   list(log_cpue_q = 1L, log_B0 = 2L, rdev_est = 2L))
  # One that the user made random waits as well.
  random <- s301_object(ac_edit(ac_config(), random = TRUE))
  expect_error(do.call(give, c(list(random), stats::setNames(list(1), q))),
               class = "opal_phases_random")
})
