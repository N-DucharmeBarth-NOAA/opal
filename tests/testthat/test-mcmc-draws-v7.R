# What is done with the draws of a model of the new engine: names, check, summary, and beside other results (#301,
# part C3).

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
      walk <- context$walk(draws[i, ])
      terms <- unlist(.opal_engine_terms(p, .opal_object_inputs(x), walk))
      expect_equal(terms, pass$objective_terms, tolerance = 1e-11, info = name)
      walk$objective_terms <- terms
      report <- .opal_report_values(walk, x[["engine_inputs"]])
      expect_identical(names(report), names(by_report))
      small <- names(by_report) != "catch_not_taken"
      expect_equal(report[small], by_report[small], tolerance = 1e-11, info = name)
      expect_lt(max(abs(report$catch_not_taken - by_report$catch_not_taken) /
                      pmax(1, by_report$catch)), 1e-9)
      expect_equal(walk$records, pass$records, tolerance = 1e-11, info = name)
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
    if (name %in% c("random", "held")) next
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
  # opal_mcmc() samples with 1 (#361); draws from elsewhere are those of the model as it is.
  utils::capture.output(said <- s301_said(
    y <- opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE), "mcmc_bias_adjustment"))
  expect_match(said, "not with that of the configuration, which is for a penalised fit (mean 0.9, now 1)",
               fixed = TRUE)
  expect_identical(y$mcmc$bias_adjustment$recruitment, rep(1, 5))
  expect_length(s301_said(opal_mcmc(s301_object(mcmc_config()), sampler = mock_opal_sampler,
                                    check = FALSE), "mcmc_bias_adjustment"), 0L)
  draws <- mcmc_draws(x, n = 2L, sd = 0.1)
  y <- mcmc_attach(x, draws)
  expect_identical(y$mcmc$bias_adjustment, list(recruitment = c(1, 0.5, 1, 1, 1),
                                                initial = numeric()))
  mean_output <- function(y) {
    r <- opal_derived(s301_quiet(opal_posterior(y, "spawning_biomass")), "posterior")$reports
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

test_that("opal_posterior() gives the rows of `outputs` for the draws (#301)", {
  cfg <- mcmc_config(random = TRUE)
  x <- s301_object(cfg)
  draws <- mcmc_draws(x, n = 5L, sd = 0.1)
  k <- c(2, 4, 5)
  y <- mcmc_attach(x, draws)
  # Each row of every kind, by the model by hand, in the order of the table.
  by_hand <- unname(apply(draws[k, ], 1L, function(p) {
    outputs_by_hand(p[["log_B0"]], p[sprintf("rdev_est[%d]", 1:5)])
  }))
  z <- s301_quiet(opal_update(y, outputs = outputs_table(cfg)))
  expect_identical(z$mcmc, y$mcmc)
  out <- opal_derived(s301_quiet(opal_posterior(z, draws = k, probs = c(0.1, 0.5))), "posterior")
  expect_equal(out$reports$mean, rowMeans(by_hand), tolerance = 1e-6)
  expect_equal(out$reports$sd, apply(by_hand, 1L, stats::sd), tolerance = 1e-5)
  expect_equal(out$reports$q0.1, apply(by_hand, 1L, stats::quantile, 0.1, names = FALSE),
               tolerance = 1e-6)
  # The columns and rows are those of the outputs of a fit.
  fit <- opal_derived(s301_quiet(opal_update(s301_attach(x), outputs = outputs_table(cfg))),
                      "outputs")
  keys <- setdiff(names(fit), c("value", "se"))
  expect_identical(out$reports[keys], fit[keys])
  expect_identical(names(out$reports), c(keys, "mean", "sd", "q0.1", "q0.5"))
  # By default the rows that a fit reports; by name also others.
  quantities <- function(...) {
    unique(opal_derived(s301_quiet(opal_posterior(y, ...)), "posterior")$reports$quantity)
  }
  expect_identical(quantities(), c("spawning_biomass", "dynamic_unfished_spawning_biomass",
                                   "static_depletion", "dynamic_depletion"))
  expect_identical(quantities("recruitment"), "recruitment")
  for (wrong in list("spawning_biomass_y", c("numbers", "numbers"), 1, character())) {
    expect_error(opal_posterior(y, wrong), "'static_depletion'", class = "opal_posterior_quantities")
  }
  expect_error(opal_posterior(y, "spawning_output"), "Not 'spawning_output'", fixed = TRUE)
  expect_identical(out$parameters$label, .opal_draw_labels(x, out$parameters$parameter))
  expect_equal(out$parameters$mean, unname(colMeans(draws[k, ])))
  # A draw with a value that is not finite is an error, not left out.
  draws[3, "rdev_est[2]"] <- 800
  expect_error(s301_quiet(opal_posterior(mcmc_attach(x, draws))), "retained draw 3")
  # Also in the first draw, and where it is Inf / Inf.
  draws <- draws[c(3, 1, 2), ]
  for (quantity in c("dynamic_depletion", "spawning_biomass")) {
    expect_error(s301_quiet(opal_posterior(mcmc_attach(x, draws), quantity)),
                 paste0("retained draw 1: ", quantity))
  }
})

test_that("SparseNUTS's tools take the draws, as the refusal of the object says (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  expect_error(opal_as_tmbfit(x), "opal_as_tmbfit(x$mcmc)", fixed = TRUE,
               class = "opal_engine_unsupported")
  expect_s3_class(opal_as_tmbfit(x$mcmc), "tmbfit")
  expect_error(opal_as_tmbfit(s301_object(mcmc_config())), "x <- opal_mcmc(x)", fixed = TRUE)
})

test_that("draws keep the bias adjustment of the initial ages too (#301)", {
  x <- s301_object(setup_legacy_config("opakapaka"))
  y <- mcmc_attach(x, mcmc_draws(x, n = 2L))
  old <- y$mcmc
  expect_gt(length(old$bias_adjustment$initial), 0L)
  old$bias_adjustment$initial <- rep(1, length(old$bias_adjustment$initial))
  z <- mcmc_attach(x, old)
  inputs <- .opal_object_inputs(x)
  inputs$initial_ages$bias_adjustment <- old$bias_adjustment$initial
  place <- .opal_draw_parameters(x)
  p <- z$mcmc$samples[1L, 1L, z$mcmc$par_names]
  expect_equal(.opal_posterior_context(z)$walk(p)$spawning_output,
               .opal_engine(place(p), inputs)$spawning_output, tolerance = 1e-12)
  expect_gt(max(abs(.opal_posterior_context(z)$walk(p)$spawning_output /
                      .opal_posterior_context(y)$walk(p)$spawning_output - 1)), 1e-3)
})

test_that("a draw that is an error on the tape is judged in plain numbers (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  local_mocked_bindings(.opal_with_values = function(...) stop("tape"))
  context <- .opal_posterior_context(x)
  p <- context$values[1L, ]
  expect_true(context$diagnose(p, 1e-10, 1e-6)$passes)
  p[["log_B0"]] <- log(150)
  result <- context$diagnose(p, 1e-10, 1e-6)
  expect_false(result$passes)
  expect_false(result$checks[["harvest"]])
})

test_that("a failed check says how many draws and why (#301)", {
  x <- s301_object(mcmc_config())
  draws <- mcmc_draws(x, n = 40L)
  draws[c(7, 21), "log_B0"] <- log(2e6)
  y <- mcmc_attach(x, draws)
  expect_warning(opal_check(y, "mcmc"),
                 "2 of 40 draws fail the checks of biology and bounds; the first is draw 7: bounds.",
                 fixed = TRUE)
})

test_that("0.2.0's engine refuses draws of the new one (#301)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  y <- mcmc_attach(s301_object(cfg))
  expect_error(opal_attach_mcmc(s301_object(cfg, engine = "0.2.0"), y$mcmc),
               class = "opal_mcmc_other_model")
})

test_that("draws in a fit of the class of 0.2.0 are not taken by the new engine (#301)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  old <- s301_quiet(opal_mcmc(s301_fit(s301_object(cfg, engine = "0.2.0")),
                              sampler = mock_opal_sampler, check = FALSE))
  fit <- s301_quiet(opal_fit(old$data, opal_rtmb(old, fresh = TRUE), old$fit$opt, mcmc = old$mcmc))
  expect_null(fit$mcmc$target_id)
  expect_error(opal_attach_mcmc(s301_object(cfg), fit$mcmc), class = "opal_mcmc_other_model")
  # An object of 0.2.0 takes them as before.
  expect_s3_class(s301_quiet(opal_attach_mcmc(old, fit$mcmc, check = FALSE)), "opal_obj")
})

test_that("a partition that does not spawn has no depletion in any draw (#301)", {
  names_all_stages()
  # One without spawning output: a maturity of 0 for the males.
  row <- list(quantity = "static_depletion", by_partition = TRUE)
  walk <- list(spawning_output = c(3, 2), spawning_output_unfished = c(4, 4),
               records = list(spawning_output = list(c(3, 0), c(2, 0)),
                              spawning_output_unfished = list(c(4, 0), c(4, 0)),
                              unfished_equilibrium = c(4, 0)))
  for (quantity in c("static_depletion", "dynamic_depletion")) {
    row$quantity <- quantity
    expect_identical(.opal_output_numbers(row, walk, list()), c(0.75, 0.5, NA, NA))
    # What is no number for another reason stays, for the caller to stop at.
    infinite <- walk
    infinite$records$spawning_output[[2L]][1L] <- Inf
    infinite$records$spawning_output_unfished[[2L]][1L] <- Inf
    infinite$records$unfished_equilibrium[1L] <- Inf
    expect_true(is.nan(.opal_output_numbers(row, infinite, list())[2L]))
  }
})

test_that("a draw close to a tolerance is judged in plain numbers (#301)", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  engine <- .opal_engine
  calls <- 0L
  local_mocked_bindings(.opal_engine = function(...) {
    calls <<- calls + 1L
    engine(...)
  })
  context <- .opal_posterior_context(x)
  p <- context$values[1L, ]
  error <- context$diagnose(p, 1e-10, 1e-6)$metrics$max_relative_catch_error
  expect_gt(error, 0)
  expect_identical(calls, 1L)
  expect_true(context$diagnose(p, 1e-10, error * 1.005)$passes)
  expect_identical(calls, 2L)
  expect_true(context$diagnose(p, 1e-10, error * 1.05)$passes)
  expect_identical(calls, 2L)
  expect_false(context$diagnose(p, 1e-10, error * 0.95)$passes)
})

test_that("a table of outputs keeps draws, and a point of a profile takes it from the fit (#303)", {
  fit <- s301_fit(mcmc_config())
  x <- s301_quiet(opal_profile(fit, "B0", c(700, 900)))
  y <- s301_quiet(opal_update(mcmc_attach(x), outputs = outputs_table(mcmc_config())))
  expect_silent(validate_opal_obj(y, results = TRUE))
  expect_s3_class(opal_attach_mcmc(y, y$mcmc, check = FALSE), "opal_obj")
  x <- s301_quiet(opal_update(x, outputs = outputs_table(mcmc_config())))
  point <- opal_derived(x, "profile")$fits[[2L]]
  expect_silent(validate_opal_obj(point, results = TRUE))
  expect_identical(point$configuration$outputs_id, x$configuration$outputs_id)
  expect_null(point$derived$outputs)
  expect_equal(opal_report(point)$spawning_output[1L], 900)
})

test_that("sampling keeps what was made from the fit, and not what was made from draws (#301)", {
  for (engine in c("event_walk", "0.2.0")) {
    v7 <- engine == "event_walk"
    fit <- s301_fit(s301_object(mcmc_config(), engine = engine))
    x <- s301_quiet(if (v7) opal_profile(fit, "B0", c(700, 900)) else
      opal_profile(fit, "log_B0", log(c(700, 900))))
    if (v7) x <- s301_quiet(opal_update(x, outputs = x$config$outputs))
    kept <- x$derived
    expect_length(kept, 1L + v7)
    sampled <- s301_quiet(opal_mcmc(x, sampler = mock_opal_sampler, seed = 1))
    expect_identical(sampled$derived, kept)
    for (name in names(kept)) {
      expect_identical(opal_derived(sampled, name), opal_derived(x, name))
    }
    y <- s301_quiet(opal_posterior(sampled))
    expect_setequal(names(y$derived), c(names(kept), "posterior"))
    again <- s301_quiet(opal_mcmc(y, sampler = mock_opal_sampler, seed = 2))
    expect_identical(again$derived, kept)
    # Draws that are not selected change nothing.
    left <- s301_quiet(opal_mcmc(y, sampler = mock_opal_sampler, seed = 2, check = FALSE))
    expect_identical(left$derived, y$derived)
  }
})
