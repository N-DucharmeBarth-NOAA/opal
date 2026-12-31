# Sampling on the new engine (#301, part C3). The posteriors worked out by hand are in
# test-spec-301-mcmc.R, the tests of the draws in test-mcmc-draws-v7.R.

test_that("the sampler gets the objective of the model and its bounds (#301)", {
  names_all_stages()
  models <- mcmc_models()
  for (name in names(models)) {
    x <- s301_object(models[[name]])
    given <- mcmc_given(x)
    runtime <- s301_quiet(opal_rtmb(x, fresh = TRUE))
    expect_identical(names(given$obj$par), names(runtime$env$last.par.best), info = name)
    set.seed(3)
    for (i in 1:3) {
      p <- runtime$env$last.par.best + stats::rnorm(length(given$obj$par), sd = 0.02)
      # Of a model with random effects the joint density, not the marginal one.
      expect_equal(as.numeric(given$obj$fn(p)), as.numeric(runtime$env$f(p)), tolerance = 1e-12,
                   info = name)
      expect_equal(as.numeric(given$obj$gr(p)), as.numeric(runtime$env$f(p, order = 1)),
                   tolerance = 1e-10, info = name)
    }
    # Of every estimate its bounds in the table of the engine's inputs, in the order of the tape.
    fixed <- !names(given$obj$par) %in% x$random
    expect_identical(given$lower[fixed], unname(x$bounds$lower), info = name)
    expect_identical(given$upper[fixed], unname(x$bounds$upper), info = name)
    expect_true(all(is.infinite(c(given$lower[!fixed], given$upper[!fixed]))), info = name)
  }
})

test_that("a posterior cut by a bound is that of an integration (#301)", {
  catch <- c(12, 18, 24, 18, 6)
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  value <- c(1.3, 1.1, 0.9, 0.8, 1)
  cfg <- s301_config(catch = catch, sd = sd, estimate = c("B0", "catchability"))
  cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 800, 0.5), "catchability", 2, 0.1)
  cfg <- s301_quiet(parameter_values(cfg, "B0", lower = 350, upper = 900))
  # The density of log B0: log q is normal at each, with one SD, so its integral is a constant.
  at <- seq(log(350), log(900), length.out = 401)
  f <- vapply(at, function(b) {
    s301_q_by_hand(s301_walk(log_B0 = b, catch = catch)$V, value, sd, 2, 0.1)$total +
      s301_normal(b, log(800), 0.5)
  }, 1)
  w <- exp(min(f) - f) * c(0.5, rep(1, 399), 0.5)
  w <- w / sum(w)
  mean <- sum(w * at)
  # The bound matters: without it the mean would be another by several SDs of the error below.
  expect_gt(w[400] / max(w), 0.3)
  x <- mcmc_quiet(s301_object(cfg), seed = 5, chains = 2, cores = 1, num_warmup = 500,
                  num_samples = 1500, check = FALSE)
  draws <- as.vector(x$mcmc$samples[501:2000, , "log_B0"])
  expect_true(all(draws > log(350) & draws < log(900)))
  n <- posterior::ess_mean(matrix(draws, ncol = 2))
  expect_gt(n, 300)
  expect_lt(abs(mean(draws) - mean), 4 * sqrt(sum(w * (at - mean)^2) / n))
  for (p in c(0.1, 0.5, 0.9)) {
    q <- at[which(cumsum(w) >= p)[1]]
    expect_lt(abs(mean(draws <= q) - p), 4 * sqrt(p * (1 - p) / n) + 0.005)
  }
})

test_that("the chains are those of 0.2.0's engine under the legacy preset (#301)", {
  # Two parameters that both engines have in one order.
  cfg <- s301_config(estimate = c("B0", "catchability"), preset = "legacy")
  cfg <- s301_lognormal(cfg, "B0", 800, 0.5)
  draws <- lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
    x <- mcmc_quiet(s301_object(cfg, engine = engine), seed = 7, chains = 1, cores = 1,
                    num_warmup = 20, num_samples = 5, check = FALSE)
    x$mcmc$samples[, 1L, ]
  })
  # The same path for the first iterations; rounding makes them part later.
  expect_equal(draws$new[1:15, ], draws$old[1:15, ], tolerance = 1e-5)
  expect_gt(stats::sd(draws$new[1:15, "log_B0"]), 0.01)
})

test_that("a point of a profile is sampled with what it holds (#301)", {
  fit <- s301_fit(mcmc_config())
  x <- s301_quiet(opal_profile(fit, "recruitment_deviation[2003]", c(0.1, 0.4)))
  point <- opal_derived(x, "profile")$fits[[2L]]
  y <- s301_quiet(opal_mcmc(point, sampler = mock_opal_sampler, check = TRUE))
  expect_length(y$mcmc$par_names, 6L)
  expect_false("recruitment_deviation[2003]" %in% y$validation$mcmc$metrics$parameters$label)
  expect_true("recruitment_deviation[2004]" %in% y$validation$mcmc$metrics$parameters$label)
  expect_true(y$validation$mcmc$passes)
  p <- .opal_draw_parameters(y)(y$mcmc$samples[20, 1, y$mcmc$par_names])
  expect_identical(p$rdev_est[3], 0.4)
  expect_error(opal_attach_mcmc(fit, y$mcmc), class = "opal_mcmc_other_model")
})

test_that("a model in which nothing is estimated has no posterior (#301)", {
  x <- s301_object(s301_config(estimate = character()))
  expect_error(opal_mcmc(x, sampler = mock_opal_sampler), class = "opal_mcmc_nothing_estimated")
})

test_that("only a weight that acts tempers the posterior, on both engines (#410)", {
  says <- function(cfg, engine) {
    x <- s301_object(cfg, engine = engine)
    s301_said(opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE), "mcmc_tempered")
  }
  # A fleet without compositions: the prior of its dispersion has weight 0 in 0.2.0's data.
  plain <- setup_legacy_config("opakapaka")
  cfg <- mcmc_config()
  cases <- list(
    prior_half = list(s301_lognormal(cfg, "B0", 800, 0.5, lambda = 0.5), "the prior of B0"),
    prior_0 = list(s301_lognormal(cfg, "B0", 800, 0.5, lambda = 0), "the prior of B0"),
    all_priors = list(weights(cfg, "prior", lambda = 0.5), "the prior of B0 and the prior of cpue"),
    index = list(weights(cfg, "index", lambda = 0.5), "index 'cpue'"),
    penalty = list(weights(cfg, "penalty", lambda = 2), "the penalty on catch"),
    recruitment = list(weights(cfg, "recruitment", lambda = 0.5), "the recruitment deviations"))
  for (engine in c("event_walk", "0.2.0")) {
    expect_length(says(cfg, engine), 0L)
    for (name in names(cases)) {
      text <- says(cases[[name]][[1L]], engine)
      expect_length(text, 1L)
      if (engine == "event_walk") expect_match(text, cases[[name]][[2L]], fixed = TRUE)
    }
  }
  for (case in list(list("length_composition", "length compositions of fleet"),
                    list("initial_recruitment", "the initial deviations"))) {
    weighted <- weights(setup_legacy_config("opakapaka"), case[[1L]], lambda = 0.5)
    for (engine in c("event_walk", "0.2.0")) expect_length(says(weighted, engine), 1L)
    expect_match(says(weighted, "event_walk"), case[[2L]], fixed = TRUE)
  }
  # A weight on what is not estimated is a constant.
  fixed <- s301_lognormal(cfg, "B0", 800, 0.5, lambda = 0.5)
  fixed <- s301_quiet(parameter_values(fixed, "B0", estimate = FALSE))
  for (engine in c("event_walk", "0.2.0")) expect_length(says(fixed, engine), 0L)
  no_deviations <- weights(s301_config(), "recruitment", lambda = 0.5)
  expect_length(says(no_deviations, "event_walk"), 0L)
})

test_that("a default configuration with a fleet without compositions does not warn (#410)", {
  data <- engine_data()
  data$compositions <- data$compositions[data$compositions$fleet != "b", ]
  cfg <- engine_config(data = data)
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(cfg, engine = engine)
    if (engine == "0.2.0") {
      # The case of the issue is in this model: an unused prior with weight 0.
      weight <- unlist(lapply(x$data$priors, function(p) min(p$lambda %||% 1)))
      expect_true(any(weight == 0))
    }
    expect_length(s301_said(opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE),
                            "mcmc_tempered"), 0L)
  }
})

test_that("Laplace sampling with the unit metric keeps draws and starts at the fit (#301)", {
  cfg <- mcmc_config(random = TRUE, preset = "legacy")
  cfg$parameters$lower <- ifelse(cfg$parameters$lower < 0, -Inf, 0)
  cfg$parameters$upper <- Inf
  before <- TMB::config(DLL = "RTMB")
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_fit(s301_object(cfg, engine = engine), newton_steps = 0L)
    y <- with_mocked_bindings(
      mcmc_quiet(x, laplace = TRUE, metric = "unit", seed = 2, chains = 2, cores = 1,
                 num_warmup = 30, num_samples = 10, check = FALSE),
      nlminb = function(...) stop("optimised"), .package = "stats")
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
  expect_identical(TMB::config(DLL = "RTMB"), before)
})

test_that("the marginal is evaluated under the compression, which is put back (#411)", {
  x <- s301_object(mcmc_config(random = TRUE))
  runtime <- s301_quiet(opal_rtmb(opal_build(x), fresh = TRUE))
  before <- TMB::config(DLL = "RTMB")
  now <- function(...) TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
  expect_equal(.opal_compressed(now)(), 1)
  expect_error(.opal_compressed(function(...) stop("no"))(), "no")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  run <- .opal_laplace_run(x, runtime, list(laplace = TRUE, metric = "unit",
                                            skip_optimization = TRUE))
  # As in a new process: the tapes are gone, and the first value makes them again.
  expect_equal(as.numeric(run$obj$fn(run$obj$par + 0.1)), as.numeric(runtime$fn(run$obj$par + 0.1)))
  expect_false(identical(body(run$obj$fn), body(runtime$fn)))
  expect_false(identical(body(run$obj$gr), body(runtime$gr)))
  expect_identical(names(run$obj$env$last.par.best), names(runtime$par))
})

test_that("sampling leaves TMB's settings as they were, also when it fails (#301)", {
  old <- TMB::config(DLL = "RTMB")
  withr::defer(do.call(TMB::config, c(old, list(DLL = "RTMB"))))
  x <- s301_quiet(opal_build(s301_object(mcmc_config())))
  TMB::config(trace.atomic = 1, trace.optimize = 1, DLL = "RTMB")
  before <- TMB::config(DLL = "RTMB")
  mcmc_quiet(x, seed = 1, chains = 1, cores = 1, num_warmup = 5, num_samples = 5, check = FALSE)
  expect_identical(TMB::config(DLL = "RTMB"), before)
  s301_quiet(opal_mcmc(x, sampler = function(...) {
    TMB::config(trace.atomic = 0, DLL = "RTMB")
    stop("no")
  }))
  expect_identical(TMB::config(DLL = "RTMB"), before)
})

test_that("Opakapaka has the posterior of 0.2.0's engine (#301)", {
  skip_unless_extended()
  cfg <- setup_legacy_config("opakapaka")
  x <- lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
    mcmc_quiet(s301_fit(s301_object(cfg, engine = engine), newton_steps = 0L), seed = 11,
               chains = 2, cores = 1, num_warmup = 400, num_samples = 400, check = FALSE)$mcmc
  })
  for (name in c("log_B0", "log_cpue_q[1]", "init_rdev_a[1]")) {
    draws <- lapply(x, function(m) m$samples[401:800, , name])
    error <- vapply(draws, posterior::mcse_mean, 1)
    expect_lt(abs(mean(draws$new) - mean(draws$old)), 4 * sqrt(sum(error^2)))
    expect_lt(abs(log(stats::sd(draws$new) / stats::sd(draws$old))), 0.25)
  }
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
