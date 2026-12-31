# Sampling on the new engine, and its draws (#301, part C3). The posteriors worked out by hand are
# in test-spec-301-mcmc.R.

mcmc_quiet <- function(...) {
  utils::capture.output(x <- s301_quiet(opal_mcmc(...)))
  x
}
# Draws around the start, without sampling.
mcmc_draws <- function(x, n = 20L, sd = 0.01, seed = 1L) {
  layout <- .opal_draw_layout(x)$env$last.par.best
  at <- s301_quiet(opal_rtmb(x, fresh = TRUE))$env$last.par.best
  set.seed(seed)
  out <- t(at + matrix(stats::rnorm(n * length(at), sd = sd), length(at)))
  colnames(out) <- .opal_expand_parameter_names(names(layout))
  out
}
mcmc_attach <- function(x, draws = mcmc_draws(x), ...) {
  s301_quiet(opal_attach_mcmc(x, draws, ..., check = FALSE))
}
# What opal_mcmc() gives to a sampler.
mcmc_given <- function(x, ...) {
  given <- NULL
  s301_quiet(opal_mcmc(x, sampler = function(...) {
    given <<- list(...)
    stop("captured")
  }, seed = 1, ...))
  given
}
mcmc_config <- function(random = FALSE, preset = "default", ...) {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = preset, ...)
  cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 800, 0.5), "catchability", 1, 1)
  if (random) s301_random(cfg) else cfg
}
mcmc_names <- function(x) .opal_expand_parameter_names(names(.opal_draw_layout(x)$env$last.par.best))

# Several versions of curves, partitions, shared and fixed deviations, a bundled model.
mcmc_models <- function() {
  shared <- mcmc_config(preset = "legacy")
  k <- which(shared$parameters$parameter == "recruitment_deviation")
  shared$parameters$share[k[c(2, 4)]] <- "two"
  shared$parameters$estimate[k[1]] <- FALSE
  list(shared = shared, random = mcmc_config(random = TRUE), parts = names_parts(),
       late = names_late(), opakapaka = setup_legacy_config("opakapaka"))
}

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

test_that("each draw is judged as by the numeric pass (#301)", {
  names_all_stages()
  models <- mcmc_models()
  for (name in names(models)) {
    x <- s301_object(models[[name]])
    place <- .opal_draw_parameters(x)
    draws <- mcmc_draws(x, n = 3L)
    runtime <- s301_quiet(opal_rtmb(x, fresh = TRUE))
    y <- mcmc_attach(x, draws)
    expect_identical(y$mcmc$par_names, mcmc_names(x))
    context <- .opal_posterior_context(y)
    for (i in 1:3) {
      p <- place(draws[i, ])
      expect_equal(p, runtime$env$parList(par = draws[i, ]), tolerance = 0, info = name,
                   ignore_attr = TRUE)
      pass <- .opal_numeric_pass(p, .opal_object_inputs(x))
      by_report <- .opal_report_values(pass, x[["engine_inputs"]])
      report <- context$report(draws[i, ], "objective_terms")
      expect_identical(names(report), names(by_report))
      small <- names(by_report) != "catch_not_taken"
      expect_equal(report[small], by_report[small], tolerance = 1e-11, info = name)
      expect_lt(max(abs(report$catch_not_taken - by_report$catch_not_taken) /
                      pmax(1, by_report$catch)), 1e-9)
      expect_equal(context$diagnose(draws[i, ], 1e-10, 1e-6),
                   .opal_diagnose_pass(pass, p, .opal_object_inputs(x)), tolerance = 1e-8,
                   info = name)
    }
  }
})

test_that("the check names every draw that fails, and why (#301)", {
  x <- s301_object(mcmc_config())
  draws <- mcmc_draws(x, n = 40L)
  draws[7, "log_B0"] <- log(150)   # not enough fish for the catch
  draws[21, "log_B0"] <- log(2e6)  # above the bound
  draws[33, "rdev_est[2]"] <- 800  # recruits without end
  x <- s301_quiet(opal_check(mcmc_attach(x, draws), "mcmc"))
  metrics <- x$validation$mcmc$metrics
  expect_null(x$validation$mcmc$error)
  expect_identical(metrics$biology$checked, 40L)
  expect_identical(metrics$biology$failures$draw, c(7L, 21L, 33L))
  reason <- metrics$biology$failures$reason
  expect_match(reason[1], "harvest_penalty")
  expect_match(reason[1], "harvest;", fixed = TRUE)
  expect_match(reason[1], "catch_reconstruction")
  expect_identical(reason[2], "bounds")
  expect_match(reason[3], "population|report")
  # The names of the user beside those of the engine.
  expect_identical(metrics$parameters$variable, mcmc_names(x))
  by_hand <- c(log_B0 = "B0", log_cpue_q = "cpue:catchability",
               stats::setNames(sprintf("recruitment_deviation[%d]", 2001:2005),
                               sprintf("rdev_est[%d]", 1:5)))
  expect_identical(metrics$parameters$label, unname(by_hand[metrics$parameters$variable]))
})

test_that("the walk is taped once for all draws (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  engine <- .opal_engine
  calls <- 0L
  local_mocked_bindings(.opal_engine = function(...) {
    calls <<- calls + 1L
    engine(...)
  })
  s301_quiet(opal_check(x, "mcmc"))
  expect_identical(calls, 1L)
})

test_that("labels are those of the estimates, with shared and fixed elements (#301)", {
  names_all_stages()
  models <- mcmc_models()
  for (name in names(models)) {
    x <- s301_object(models[[name]])
    e <- as.data.frame(opal_estimates(s301_attach(x), sdreport = FALSE))
    if (name == "random") next
    expect_identical(.opal_draw_labels(x, mcmc_names(x)), e$label, info = name)
  }
  x <- s301_object(models$random)
  expect_setequal(.opal_draw_labels(x, mcmc_names(x)),
                  c("B0", "cpue:catchability", sprintf("recruitment_deviation[%d]", 2001:2005)))
  expect_identical(.opal_draw_labels(x, "rdev_est[3]"), "recruitment_deviation[2003]")
})

test_that("draws keep the bias adjustment they were sampled with (#301)", {
  cfg <- s301_quiet(parameter_values(mcmc_config(), "recruitment_bias_adjustment",
                                     init = c(1, 0.5, 1, 1, 1)))
  x <- s301_object(cfg)
  said <- s301_said(utils::capture.output(opal_mcmc(
    x, sampler = mock_opal_sampler, check = FALSE)), "bias_adjust_value")
  expect_length(said, 1L)
  expect_length(s301_said(opal_mcmc(s301_object(mcmc_config()), sampler = mock_opal_sampler,
                                    check = FALSE), "bias_adjust_value"), 0L)
  draws <- mcmc_draws(x, n = 2L, sd = 0.1)
  y <- mcmc_attach(x, draws)
  expect_identical(y$mcmc$bias_adjustment, list(recruitment = c(1, 0.5, 1, 1, 1),
                                                initial = numeric()))
  mean_output <- function(y) {
    r <- opal_derived(s301_quiet(opal_posterior(y, "spawning_output")), "posterior")$reports
    r$mean
  }
  by_hand <- function(b) {
    unname(rowMeans(apply(draws, 1L, function(p) {
      s301_walk(log_B0 = p[["log_B0"]], rdev = p[sprintf("rdev_est[%d]", 1:5)], b = b)$SB
    })))
  }
  expect_equal(mean_output(y), by_hand(c(1, 0.5, 1, 1, 1)), tolerance = 1e-6)
  # Draws that were sampled with another adjustment than the model has now (#361).
  old <- y$mcmc
  old$bias_adjustment$recruitment <- rep(0, 5)
  z <- mcmc_attach(x, old)
  expect_identical(z$mcmc$bias_adjustment$recruitment, rep(0, 5))
  expect_equal(mean_output(z), by_hand(rep(0, 5)), tolerance = 1e-6)
})

test_that("draws of another model are refused, and kept with their own (#301)", {
  cfg <- mcmc_config()
  x <- s301_object(cfg)
  y <- mcmc_attach(x)
  expect_identical(mcmc_attach(x, y$mcmc)$mcmc$samples, y$mcmc$samples)
  others <- list(prior = s301_lognormal(cfg, "B0", 700, 0.5),
                 bound = s301_quiet(parameter_values(cfg, "B0", upper = 5e5)),
                 data = within(cfg, data$catch$value[1] <- 41))
  for (other in others) {
    expect_error(opal_attach_mcmc(s301_object(other), y$mcmc), "another model",
                 class = "opal_mcmc_other_model")
  }
  # Put there by hand.
  z <- s301_object(others$prior)
  z$mcmc <- y$mcmc
  expect_error(validate_opal_obj(z), "does not belong to this model")
  # Names of another layout, and draws that lack the random effects.
  draws <- mcmc_draws(x)
  expect_error(mcmc_attach(x, draws[, -1]), "do not match")
  # The phases are not the model.
  expect_identical(opal_update(y, phases = opal_phases(y, log_B0 = 2))$mcmc, y$mcmc)
  # Saved and read.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(y, file)
  expect_identical(s301_quiet(opal_read(file))$mcmc, y$mcmc)
})

test_that("draws of an engine that has changed are not judged by this one (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  x$model$signature <- "another"
  x$engine_inputs$options$cap_eps <- 0.01
  x$identity <- .opal_obj_identity(x)
  x$mcmc$target_id <- x$identity$target
  x$mcmc$payload_id <- .opal_obj_hash(unclass(x$mcmc)[setdiff(names(x$mcmc), "payload_id")])
  expect_error(s301_quiet(opal_check(x, "mcmc")), class = "opal_engine_inputs_changed")
  expect_error(s301_quiet(opal_posterior(x)), class = "opal_engine_inputs_changed")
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
    recruitment = list(weights(cfg, "recruitment", lambda = 0.5), "the recruitment deviations"))
  for (engine in c("event_walk", "0.2.0")) {
    expect_length(says(cfg, engine), 0L)
    for (name in names(cases)) {
      text <- says(cases[[name]][[1L]], engine)
      expect_length(text, 1L)
      if (engine == "event_walk") expect_match(text, cases[[name]][[2L]], fixed = TRUE)
    }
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
  run <- .opal_laplace_run(x, runtime, .opal_sampler_args("auto", list(laplace = TRUE,
                                                                       metric = "unit")))
  # As in a new process: the tapes are gone, and the first value makes them again.
  expect_equal(as.numeric(run$obj$fn(run$obj$par + 0.1)), as.numeric(runtime$fn(run$obj$par + 0.1)))
  expect_false(identical(body(run$obj$fn), body(runtime$fn)))
  expect_false(identical(body(run$obj$gr), body(runtime$gr)))
  expect_identical(names(run$obj$env$last.par.best), names(runtime$par))
  # The other metrics need SparseNUTS's optimisation.
  expect_false(.opal_sampler_args("auto", list(laplace = TRUE, metric = "dense"))$skip_optimization)
  expect_true(.opal_sampler_args("auto", list())$skip_optimization)
})

test_that("parallel chains need the opal that is loaded (#301)", {
  x <- s301_object(mcmc_config())
  elsewhere <- withr::local_tempdir()
  paths <- .libPaths()
  withr::defer(assign(".lib.loc", paths, envir = environment(.libPaths)))
  assign(".lib.loc", c(elsewhere, .Library), envir = environment(.libPaths))
  expect_error(opal_mcmc(x, seed = 1, cores = 2, chains = 2), "sample with cores = 1",
               class = "opal_mcmc_installed_opal")
  dir.create(file.path(elsewhere, "opal", "Meta"), recursive = TRUE)
  writeLines(c("Package: opal", "Version: 0.2.0"), file.path(elsewhere, "opal", "DESCRIPTION"))
  saveRDS(list(DESCRIPTION = c(Package = "opal", Version = "0.2.0")),
          file.path(elsewhere, "opal", "Meta", "package.rds"))
  expect_error(.opal_check_installed(2), "that is not the one loaded here",
               class = "opal_mcmc_installed_opal")
  # One core, and a sampler of the user, start no such process.
  expect_silent(.opal_check_installed(1))
  given <- mcmc_given(x, cores = 2)
  expect_identical(given$cores, 2)
})

test_that("chains in processes of their own give the draws of one process (#301)", {
  installed <- tryCatch(.opal_check_installed(2), error = function(e) FALSE)
  skip_if(identical(installed, FALSE), "The loaded opal is not the installed one.")
  for (laplace in c(FALSE, TRUE)) {
    x <- s301_object(mcmc_config(random = TRUE))
    run <- function(cores) {
      mcmc_quiet(x, seed = 4, chains = 2, cores = cores, num_warmup = 20, num_samples = 5,
                 laplace = laplace, metric = if (laplace) "unit" else "stan", check = FALSE)$mcmc
    }
    two <- run(2)
    expect_identical(dim(two$samples)[2L], 2L)
    expect_gt(stats::sd(two$samples[, , "log_B0"]), 0.01)
    # The chains of one process have other seeds: compared is the first, which has the same.
    expect_equal(two$samples[1:10, 1, "log_B0"], run(1)$samples[1:10, 1, "log_B0"],
                 tolerance = 1e-5)
  }
})

test_that("a grid is sampled member by member, and its draws are balanced (#301)", {
  cfg <- mcmc_config()
  low <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(base = cfg, low = low),
                               fit_args = list(newton_steps = 5L)))
  grid <- s301_quiet(opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3, chains = 2))
  expect_true(all(grid$summary$mcmc_passes))
  for (m in grid$models) expect_identical(m$mcmc$target_id, m$identity$target)
  draws <- opal_grid_draws(grid, n_per_model = 6, seed = 1)
  expect_identical(as.vector(table(draws$model, draws$chain)), rep(3L, 4))
  expect_equal(draws$weight, rep(1 / 12, 12))
  # A member that was evaluated only.
  fixed <- s301_config(estimate = character())
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(fixed = fixed, base = cfg),
                               fit_args = list(newton_steps = 5L)))
  expect_true(all(grid$summary$passes))
  said <- s301_said(grid <- opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3),
                    "grid_mcmc_fixed")
  expect_match(said, "scenario 'fixed'", fixed = TRUE)
  expect_identical(grid$summary$mcmc_passes, c(FALSE, TRUE))
  expect_error(opal_grid_draws(grid, 2), "current passing posterior")
})

test_that("opal_posterior() gives the quantities of each draw (#301)", {
  x <- s301_object(mcmc_config(random = TRUE))
  draws <- mcmc_draws(x, n = 5L, sd = 0.1)
  y <- s301_quiet(opal_posterior(mcmc_attach(x, draws), draws = c(2, 4, 5)))
  out <- opal_derived(y, "posterior")
  expect_identical(unique(out$reports$quantity), c("spawning_output", "spawning_output_unfished"))
  SB <- apply(draws[c(2, 4, 5), ], 1L, function(p) {
    s301_walk(log_B0 = p[["log_B0"]], rdev = p[sprintf("rdev_est[%d]", 1:5)], b = rep(1, 5))$SB
  })
  SB <- unname(SB)
  k <- out$reports$quantity == "spawning_output"
  expect_equal(out$reports$mean[k], rowMeans(SB), tolerance = 1e-6)
  # The times: the start of each step and the end of the last.
  expect_equal(out$reports$year[k], 2001:2006)
  expect_equal(out$reports$step[k], 1:6)
  expect_equal(out$reports$q0.500[k], apply(SB, 1L, stats::median), tolerance = 1e-6)
  expect_identical(out$parameters$label, .opal_draw_labels(x, out$parameters$parameter))
  expect_equal(out$parameters$mean, unname(colMeans(draws[c(2, 4, 5), ])))
  expect_error(opal_posterior(y, "removals"), "numeric model reports")
  expect_error(opal_posterior(y, "spawning_biomass_y"), "numeric model reports")
})

test_that("summaries of reports have the times of their elements (#301)", {
  bio <- engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 1.5))
  x <- s301_object(engine_config(bio, engine_data(years = 2001:2002), dt = 0.25))
  inputs <- x[["engine_inputs"]]
  report <- opal_report(x)
  at <- function(quantity) .opal_report_times(quantity, report, inputs$steps)
  expect_identical(at("spawning_output")$year, c(rep(2001:2002, each = 4), 2003L))
  expect_identical(at("spawning_output")$step_in_year, c(rep(1:4, 2), 1L))
  numbers <- at("numbers")
  expect_identical(nrow(numbers), length(report$numbers))
  expect_identical(array(numbers$step, dim(report$numbers))[, 3, 1], 1:9)
  expect_identical(at("catch")[c("step", "year")], report$removals[c("step", "year")])
  expect_identical(at("cap")$step, report$removal_events$step)
  expect_true(all(is.na(at("objective_terms"))))
})

test_that("SparseNUTS's tools take the draws, as the refusal of the object says (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  expect_error(opal_as_tmbfit(x), "opal_as_tmbfit(x$mcmc)", fixed = TRUE,
               class = "opal_engine_unsupported")
  expect_s3_class(opal_as_tmbfit(x$mcmc), "tmbfit")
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
