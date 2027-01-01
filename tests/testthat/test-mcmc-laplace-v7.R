# Sampling the marginal density, and what the sampler is not given (#301, part C3).

test_that("Laplace sampling with the unit metric keeps draws and starts at the fit (#301)", {
  cfg <- mcmc_config(random = TRUE, preset = "legacy")
  cfg$parameters$lower <- ifelse(cfg$parameters$lower < 0, -Inf, 0)
  cfg$parameters$upper <- Inf
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_fit(s301_object(cfg, engine = engine), newton_steps = 0L)
    before <- TMB::config(DLL = "RTMB")
    y <- with_mocked_bindings(
      mcmc_quiet(x, laplace = TRUE, metric = "unit", seed = 2, chains = 2, cores = 1,
                 num_warmup = 30, num_samples = 10, check = FALSE),
      nlminb = function(...) stop("optimised"), .package = "stats")
    expect_identical(TMB::config(DLL = "RTMB"), before)
    expect_identical(y$mcmc$par_names, names(x$fit$opt$par))
    expect_identical(y$mcmc$parameter_scope, "active")
    expect_equal(y$mcmc$inits[[2L]], unname(x$fit$opt$par))
    expect_true(isTRUE(y$mcmc$settings$laplace) && y$mcmc$settings$metric == "unit")
    expect_gt(stats::sd(y$mcmc$samples[, , "log_B0"]), 0.01)
    # The draws have the marginal density.
    i <- c(35, 38)
    f <- s301_quiet(opal_rtmb(x, fresh = TRUE))
    lp <- vapply(i, function(k) -f$fn(y$mcmc$samples[k, 1, y$mcmc$par_names]), 1)
    expect_equal(diff(lp), unname(diff(y$mcmc$samples[i, 1, "lp__"])), tolerance = 1e-3)
    expect_error(opal_posterior(y), "joint draws")
    # The convergence of such draws is checked, their biology not.
    expect_warning(z <- opal_check(y, "mcmc"), "biology of the draws was not checked")
    expect_identical(z$validation$mcmc$metrics$biology$scope, "not checked")
    expect_identical(z$validation$mcmc$metrics$parameters$variable, y$mcmc$par_names)
    expect_false(z$validation$mcmc$passes)
  }
})

test_that("the marginal is evaluated under the compression, which is put back (#411)", {
  x <- s301_object(mcmc_config(random = TRUE))
  runtime <- s301_quiet(opal_rtmb(opal_build(x), fresh = TRUE))
  before <- TMB::config(DLL = "RTMB")
  now <- function(...) TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
  expect_equal(.opal_in_tape_settings(now)(), 1)
  expect_error(.opal_in_tape_settings(function(...) stop("no"))(), "no")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  run <- .opal_laplace_run(x, runtime, list(laplace = TRUE, metric = "unit",
                                            skip_optimization = TRUE))
  # As in a new process: the tapes are gone, and the first value makes them again.
  expect_equal(as.numeric(run$obj$fn(run$obj$par + 0.1)), as.numeric(runtime$fn(run$obj$par + 0.1)))
  # Both functions that the sampler gets run under it, and put it back after an error too.
  mock <- runtime
  mock$fn <- now
  mock$gr <- function(...) stop("at ", now())
  given <- .opal_laplace_run(x, mock, list(laplace = TRUE, metric = "unit",
                                           skip_optimization = TRUE))$obj
  expect_equal(given$fn(1), 1)
  expect_error(given$gr(1), "at 1")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  expect_identical(names(run$obj$env$last.par.best), names(runtime$par))
})

test_that("what SparseNUTS cannot sample stops before it, on both engines (#301)", {
  cfg <- mcmc_config(random = TRUE, preset = "legacy")
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(cfg, engine = engine)
    for (metric in c("dense", "diag", "auto")) {
      expect_error(s301_quiet(opal_mcmc(x, cores = 1, laplace = TRUE, metric = metric)),
                   "use metric = \"unit\"", class = "opal_mcmc_laplace_metric")
    }
    for (wrong in list(list(cores = NA), list(cores = c(2, 2)), list(chains = 0),
                       list(num_samples = 1.5), list(seed = 1e10))) {
      expect_error(s301_quiet(do.call(opal_mcmc, c(list(x), wrong))), names(wrong),
                   class = "opal_mcmc_argument")
    }
  }
  # Stan reads 1e5 as 1.
  args <- .opal_snuts_counts(list(num_samples = 1e5, chains = 2, cores = NULL, seed = 1e5))
  expect_identical(args[c("num_samples", "chains", "seed", "cores")],
                   list(num_samples = 100000L, chains = 2L, seed = 100000L, cores = 2L))
})

test_that("a bound on one side samples where it can, else the warning names it (#406)", {
  without <- function(parameter, side) {
    cfg <- s301_config(estimate = c("B0", "catchability"), preset = "legacy")
    cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 800, 0.5), "catchability", 2, 0.1)
    cfg$parameters[[side]][cfg$parameters$parameter == parameter] <- if (side == "upper") Inf else 0
    cfg
  }
  sample <- function(x, ...) opal_mcmc(x, seed = 3, cores = 1, check = FALSE, ...)
  for (engine in c("event_walk", "0.2.0")) {
    # log q is near 0, so its start is only moved.
    x <- s301_object(without("catchability", "upper"), engine = engine)
    x <- mcmc_quiet(x, seed = 3, chains = 2, cores = 1, num_warmup = 300, num_samples = 700,
                    check = FALSE)
    draws <- x$mcmc$samples[301:1000, , "log_cpue_q"]
    # The prior has 100 of the precision of 356, as in test-spec-301-mcmc.R.
    expect_equal(stats::sd(draws), 1 / sqrt(356.25), tolerance = 0.15)
    # A log B0 of 6.5 is moved to the bound + exp(6.5).
    y <- s301_object(without("B0", "upper"), engine = engine)
    failed <- s301_conditions(utils::capture.output(
      z <- sample(y, chains = 1, num_warmup = 5, num_samples = 5)))
    text <- grep("MCMC failed", failed$text, value = TRUE)
    expect_length(text, 1L)
    expect_match(text, if (engine == "event_walk") "'B0' has a bound on one side only" else
      "'log_B0' has a bound on one side only", fixed = TRUE)
    expect_match(text, if (engine == "event_walk") "parameter_values(cfg" else "opal_update(x",
                 fixed = TRUE)
    expect_null(z$mcmc)
  }
})

test_that("random deviations that are all fixed are no random effects, on both engines (#301)", {
  cfg <- s301_random(mcmc_config(preset = "legacy"))
  cfg <- s301_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE))
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(cfg, engine = engine)
    expect_length(x$random, 1L)
    said <- s301_conditions(y <- opal_mcmc(x, sampler = mock_opal_sampler, seed = 1))
    expect_false(any(grepl("not checked", said$text)))
    expect_true(y$validation$mcmc$passes)
    expect_gt(y$validation$mcmc$metrics$biology$checked, 0L)
    expect_silent(opal_derived(s301_quiet(opal_posterior(y)), "posterior"))
    expect_error(s301_quiet(opal_mcmc(x, laplace = TRUE, metric = "unit", cores = 1)),
                 "no random effect is estimated", class = "opal_mcmc_laplace_effects")
  }
})

test_that("Laplace sampling needs both kinds of effects, and no optimisation past a bound (#301)", {
  only <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  x <- s301_object(only)
  expect_error(s301_quiet(opal_mcmc(x, laplace = TRUE, metric = "unit", cores = 1)),
               "no fixed effect is estimated", class = "opal_mcmc_laplace_effects")
  # The joint density has them.
  expect_length(mcmc_given(x)$obj$par, 5L)
  none <- s301_object(s301_config(estimate = c("B0", "catchability")))
  for (metric in c("unit", "stan")) {
    expect_error(s301_quiet(opal_mcmc(none, laplace = TRUE, metric = metric, cores = 1)),
                 class = "opal_mcmc_laplace_effects")
  }
  bounded <- s301_object(mcmc_config(random = TRUE))
  expect_error(s301_quiet(opal_mcmc(bounded, laplace = TRUE, metric = "unit", cores = 1,
                                    skip_optimization = FALSE)),
               "leave skip_optimization at TRUE", class = "opal_mcmc_laplace_metric")
})
