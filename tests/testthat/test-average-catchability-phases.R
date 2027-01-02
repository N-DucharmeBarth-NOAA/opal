# Phases, and what uses a fit, where opal averages over catchability (#444,
# R/average-catchability.R). The other tests are in test-average-catchability.R.

# Phases ----------------------------------------------------------------------------------------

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

test_that("a model whose sigma_r is tuned keeps its phases, with an averaged q in an early one", {
  cfg <- deviation_config(function(cfg) parameter_values(
    initial_state(cfg, deviations = TRUE), "initial_deviation", estimate = TRUE, random = TRUE,
    phase = 3))
  cfg <- ac_set(s301_quiet(parameter_values(cfg, "sigma_r", estimate = TRUE, phase = 2)))
  x <- s301_object(cfg)
  expect_identical(x$engine_inputs$averaged, "log_cpue_q")
  par <- opal_rtmb(x)$par
  x$fit$parameters <- x$parameters
  x$fit$opt$par <- par
  tuned <- .opal_sigma_fix(x)
  expect_identical(unique(tuned$phases$init_rdev_a), 2L)
  expect_identical(opal_obj(s301_setup(tuned$config))$phases, tuned$phases)
})

# After the fit -----------------------------------------------------------------------------------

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

test_that("tables and functions take q as a random effect with its value and standard error", {
  x <- ac_fit(ac_config())
  q <- ac_row(x, "cpue:catchability")
  expect_identical(as.character(q$effect), "random")
  expect_equal(q$estimate, exp(x$fit$last_par_best[["log_cpue_q"]]), tolerance = 1e-10)
  # The standard error also has the uncertainty of B0: it is that of the joint precision.
  r <- opal_rtmb(x)
  report <- RTMB::sdreport(r, getJointPrecision = TRUE)
  joint <- solve(as.matrix(report$jointPrecision))
  at <- rownames(joint) == "log_cpue_q"
  expect_equal(q$se / q$estimate, sqrt(joint[at, at]), tolerance = 1e-4)
  expect_equal(opal_catchability(x)$q, q$estimate, tolerance = 1e-10)
  # Jitter moves the fixed effects only, and every start comes to this fit.
  starts <- s301_quiet(opal_jitter(x, 2, seed = 1))
  for (start in starts) expect_named(start, "log_B0")
  many <- s301_quiet(opal_multistart(x, starts))
  expect_lt(diff(range(many$table$objective)), 1e-5)
  # A profile says how to get one.
  error <- expect_error(opal_profile(x, "cpue:catchability", 0.002),
                        class = "opal_profile_parameter")
  expect_match(conditionMessage(error), "only fixed effects have a profile", fixed = TRUE)
  off <- ac_advice(conditionMessage(error), x$config)
  expect_identical(ac_inputs(off)$random, "rdev_est")
  expect_false(grepl("average", conditionMessage(expect_error(
    opal_profile(x, "recruitment_deviation[2003]", 0)))))
  # The values go into another configuration, in its unit.
  there <- s301_quiet(init_from(ac_config("centred"), x))
  centre <- opal_catchability(x)$centre
  expect_equal(ac_q(there)$init, q$estimate * exp(centre), tolerance = 1e-6)
  # Saved and read, it is the same fit.
  file <- withr::local_tempfile(fileext = ".rds")
  s301_quiet(opal_save(x, file))
  y <- s301_quiet(opal_read(file, rebuild = TRUE))
  expect_identical(y$fit$opt, x$fit$opt)
  expect_identical(y[["engine_inputs"]]$averaged, "log_cpue_q")
  # The check passes.
  expect_true(opal_check(x)$validation$passes %||% TRUE)
})

test_that("opal_compare() says that objectives with and without averaging do not compare", {
  a <- ac_fit(ac_config())
  b <- ac_fit(ac_config(average = "no"))
  seen <- s301_conditions(out <- opal_compare(averaged = a, outside = b, what = "objective"))
  expect_true(any(grepl("random", c(seen$text, utils::capture.output(print(out))))))
  # And names what they differ in.
  rules <- attr(s301_quiet(opal_compare(averaged = a, outside = b)), "rules")
  expect_identical(rules$rule, "average_catchability")
  expect_identical(unlist(rules[-1]), c(averaged = "yes", outside = "no"))
})

test_that("simulate() keeps what the setting averages over, with a prior or without", {
  plain <- ac_config()
  prior <- s301_lognormal(plain, "catchability", ac_q(plain)$init, 0.3)
  for (cfg in list(plain, prior, ac_set(prior, "centred", "yes"))) {
    r <- opal_rtmb(s301_quiet(opal_build(s301_object(cfg))))
    set.seed(1)
    drawn <- r$simulate()
    expect_false("log_cpue_q" %in% names(drawn))
    expect_true(all(c("rdev_est", "index_obs") %in% names(drawn)))
    # The observations are around the predictions of the drawn stock with this q.
    off <- opal_rtmb(s301_quiet(opal_build(s301_object(ac_set(
      cfg, setting(cfg, "catchability_unit"), "no")))))
    set.seed(1)
    expect_equal(drawn$index_obs, off$simulate()$index_obs, tolerance = 1e-10)
  }
})

test_that("simulate() draws a q that the user made random from its prior, and stops without one", {
  plain <- ac_config()
  prior <- s301_lognormal(plain, "catchability", 0.002, 0.3)
  draws <- function(cfg, n) {
    r <- opal_rtmb(s301_quiet(opal_build(s301_object(ac_edit(cfg, random = TRUE)))))
    set.seed(1)
    vapply(seq_len(n), function(i) s301_quiet(r$simulate())$log_cpue_q, 1)
  }
  q <- draws(prior, 300)
  expect_lt(abs(mean(q) - log(0.002)), 0.06)
  expect_lt(abs(stats::sd(q) - 0.3), 0.04)
  expect_error(draws(plain, 1), "some have no prior, so they have no density")
})

test_that("joint sampling has the bounds of q and the posterior of a model that does not average", {
  given <- function(cfg) mcmc_given(s301_object(cfg))
  q <- ac_edit(ac_three(), lower = c(1e-5, 2e-5, 3e-5), upper = c(0.1, 0.2, 0.3))
  # The order of the tape is that of the map: one value for the first and last index.
  shared <- ac_edit(ac_share(q, c(1L, 3L)), init = 0.007, rows = 2L)
  for (cfg in list(q, shared, ac_edit(q, estimate = FALSE, rows = 2L))) {
    auto <- given(cfg)
    no <- given(ac_set(cfg, average = "no"))
    expect_identical(names(auto$obj$par), names(no$obj$par))
    expect_identical(auto[c("lower", "upper")], no[c("lower", "upper")])
    for (by in c(0, 0.05)) {
      expect_identical(auto$obj$fn(auto$obj$par + by), no$obj$fn(no$obj$par + by))
    }
  }
  expect_true(any(abs(given(q)$upper - log(0.3)) < 1e-12))
  # With laplace = TRUE there are none of q.
  x <- s301_object(ac_edit(ac_config(), lower = 0.001, upper = 0.01))
  expect_length(mcmc_given(x, laplace = TRUE, metric = "unit")$lower, 1L)
  # A draw outside them fails the check of the draws, as without averaging.
  check <- function(average) {
    y <- s301_quiet(opal_build(s301_object(ac_edit(ac_config(average = average), lower = 0.001,
                                                   upper = 0.01))))
    draws <- mcmc_draws(y, n = 3L, sd = 0)
    draws[2L, "log_cpue_q"] <- log(0.011)
    .opal_check_draws(mcmc_attach(y, draws), 1e-6, 1e-3)$biology$failures
  }
  expect_match(check("auto")$reason, "bounds")
  expect_identical(check("auto")$reason, check("no")$reason)
})

test_that("chains start inside bounds that leave out the fitted q, with a message", {
  bounded <- function(lower, upper) {
    ac_edit(ac_config(), lower = lower, upper = upper, init = min(2 * lower, upper))
  }
  start <- function(lower, upper) {
    x <- ac_fit(bounded(lower, upper))
    seen <- s301_conditions(opal_mcmc(x, sampler = function(obj, ...) {
      at <<- obj$env$last.par.best
      stop("enough")
    }, seed = 1))
    list(q = at[["log_cpue_q"]], fit = x$fit$last_par_best[["log_cpue_q"]],
         said = "opal_mcmc_averaged_start" %in% seen$class)
  }
  at <- NULL
  high <- start(1e-5, 1e-3)
  expect_equal(high$q, log(1e-3) - 0.01 * log(100), tolerance = 1e-12)
  expect_gt(high$fit, log(1e-3))
  expect_true(high$said)
  expect_equal(start(0.01, 0.1)$q, log(0.01) + 0.01 * log(10), tolerance = 1e-12)
  expect_equal(start(0.01, Inf)$q, log(0.01) + 0.01, tolerance = 1e-12)
  inside <- start(1e-5, 1)
  expect_identical(inside$q, inside$fit)
  expect_false(inside$said)
  x <- ac_fit(bounded(1e-5, 1e-3))
  expect_message(opal_mcmc_quiet_warnings(x), class = "opal_mcmc_averaged_start")
  said <- function(x, ...) {
    seen <- s301_conditions(opal_mcmc(x, sampler = function(...) stop("enough"), seed = 1, ...))
    seen$text[seen$class == "opal_mcmc_averaged_start"]
  }
  expect_match(said(x), "the fitted catchability of 'cpue'", fixed = TRUE)
  expect_match(said(x, init = "last.par.best"), "the fitted catchability", fixed = TRUE)
  # Chains that do not start at the fit are not moved.
  expect_length(said(x, init = "random"), 0L)
  # Without a fit it is the start of the model, here on its bound.
  unfitted <- s301_object(ac_edit(ac_config(), init = 0.001, lower = 0.001, upper = 0.01))
  expect_match(said(unfitted), "the starting catchability of 'cpue' is on or outside", fixed = TRUE)
  # Equal bounds leave no room inside.
  equal <- ac_edit(ac_config(), init = 1e-3, lower = 1e-3, upper = 1e-3)
  expect_length(said(s301_object(equal)), 0L)
  # The chains themselves run there, and stay inside.
  skip_if_not_installed("SparseNUTS")
  cfg <- s301_lognormal(bounded(1e-5, 1e-3), "B0", 900, 0.5)
  y <- mcmc_quiet(ac_fit(cfg), seed = 1, chains = 1, cores = 1, num_warmup = 100,
                  num_samples = 50, check = FALSE)
  q <- y$mcmc$samples[, 1, "log_cpue_q"]
  expect_gt(stats::sd(q), 0)
  expect_true(all(q >= log(1e-5) & q <= log(1e-3)))
})

test_that("with laplace = TRUE the chain is on the fixed effects, with the density of the fit", {
  skip_if_not_installed("SparseNUTS")
  cfg <- s301_lognormal(ac_config(), "B0", 900, 0.5)
  cfg$parameters$lower[cfg$parameters$parameter == "B0"] <- 0
  cfg$parameters$upper[cfg$parameters$parameter == "B0"] <- Inf
  x <- ac_fit(cfg)
  y <- mcmc_quiet(x, laplace = TRUE, metric = "unit", seed = 2, chains = 1, cores = 1,
                  num_warmup = 30, num_samples = 10, check = FALSE)
  expect_identical(y$mcmc$par_names, "log_B0")
  i <- c(33, 38)
  f <- s301_quiet(opal_rtmb(x, fresh = TRUE))
  lp <- vapply(i, function(k) -f$fn(y$mcmc$samples[k, 1, "log_B0"]), 1)
  expect_equal(diff(lp), unname(diff(y$mcmc$samples[i, 1, "lp__"])), tolerance = 1e-3)
})
