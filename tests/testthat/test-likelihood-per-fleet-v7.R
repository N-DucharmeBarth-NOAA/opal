# A composition likelihood for each fleet on the new engine (ENGINE-SPEC section 1).

fleet_quiet <- function(x) suppressMessages(suppressWarnings(x))
# The two models: `fleets` with length samples, those of `a` (the first) get another option.
fleet_models <- function() {
  list(default = list(cfg = engine_config(), fleets = c("a", "b")),
       legacy = list(cfg = setup_legacy_config("opakapaka"), fleets = c("fleet_1", "fleet_3")))
}
fleet_weights <- function(cfg, ...) fleet_quiet(weights(cfg, "length_composition", ...))
# The objective and the gradient at the start moved by `shift`, by the names of the estimates.
fleet_runtime <- function(cfg, shift = 0.05) {
  obj <- fleet_quiet(opal_rtmb(opal_obj(opal_setup(cfg, engine = "event_walk")), fresh = TRUE))
  par <- obj$par + shift
  list(value = as.numeric(obj$fn(par)),
       gradient = stats::setNames(as.numeric(obj$gr(par)), .opal_expand_parameter_names(names(par))))
}
# The terms of the samples by fleet at the start.
fleet_terms <- function(cfg) {
  inputs <- fleet_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
  pass <- .opal_numeric_pass(inputs$parameters, inputs)
  tapply(.opal_composition_terms(inputs$comp_obs, pass, inputs$parameters, inputs),
         inputs$composition_records$fleet, sum)
}
# Opakapaka with the Dirichlet-multinomial for one fleet and the multinomial for the other.
fleet_mixed_fit <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      cfg <- fleet_weights(setup_legacy_config("opakapaka"), target = "fleet_1",
                           distribution = "dirichlet_multinomial")
      cfg <- fleet_quiet(parameter_values(cfg, "length_comp_theta", target = "fleet_1", init = 1,
                                          estimate = TRUE))
      kept <<- fleet_quiet(opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk"))))
    }
    kept
  }
})

test_that("each fleet has its own distribution, cap, constant and tails: terms, objective, gradient", {
  # A range for both fleets, so that the tails are something.
  options <- list(list(distribution = "multinomial"), list(distribution = "dirichlet", add_to_comp = 0.01),
                  list(distribution = "dirichlet_multinomial"), list(n_cap = 3),
                  list(add_to_comp = 0.05), list(tails = "truncate"))
  for (model in fleet_models()) {
    first <- model$fleets[1L]
    second <- model$fleets[2L]
    grid <- .opal_grid_edges(model$cfg)
    base <- fleet_weights(model$cfg, min_size = grid[4L], max_size = grid[length(grid) - 4L])
    # The thetas are held, so that models with and without one have the same estimates.
    hold <- function(cfg) {
      if (!any(cfg$parameters$parameter == "length_comp_theta")) return(cfg)
      fleet_quiet(parameter_values(cfg, "length_comp_theta", init = 2, estimate = FALSE))
    }
    changed <- 0L
    for (option in options) {
      set <- function(cfg, target) hold(do.call(fleet_weights, c(list(cfg, target = target), option)))
      mixed <- set(base, first)
      info <- paste(.opal_setting(base, "preset"), names(option)[1L], option[[1L]])
      # By fleet: the term of the model in which all have the option, or none.
      of <- fleet_terms(mixed)
      all <- fleet_terms(set(base, model$fleets))
      none <- fleet_terms(hold(base))
      expect_identical(of[[first]], all[[first]], info = info)
      expect_identical(of[[second]], none[[second]], info = info)
      if (abs(all[[first]] - none[[first]]) > 1e-6) changed <- changed + 1L
      # The whole: the model without the option, with the terms of the first fleet exchanged.
      # Without the second fleet the rest of the two models is the same.
      alone <- function(cfg) fleet_runtime(fleet_weights(cfg, target = second, use = FALSE))
      parts <- list(fleet_runtime(hold(base)), alone(mixed), alone(hold(base)))
      got <- fleet_runtime(mixed)
      expect_equal(got$value, parts[[1L]]$value + parts[[2L]]$value - parts[[3L]]$value,
                   tolerance = 1e-10, info = info)
      expect_identical(names(got$gradient), names(parts[[1L]]$gradient), info = info)
      expect_equal(got$gradient, parts[[1L]]$gradient + parts[[2L]]$gradient - parts[[3L]]$gradient,
                   tolerance = 1e-8, info = info)
    }
    # One of the distributions is the one that the model has.
    expect_identical(changed, length(options) - 1L)
  }
})

test_that("theta follows the distribution of its fleet", {
  cfg <- engine_config()
  theta <- function(cfg) cfg$parameters$target[cfg$parameters$parameter == "length_comp_theta"]
  expect_identical(theta(cfg), c("a", "b"))
  mixed <- fleet_weights(cfg, target = "a", distribution = "multinomial")
  expect_identical(theta(mixed), "b")
  x <- fleet_quiet(opal_obj(opal_setup(mixed, engine = "event_walk")))
  expect_length(x$parameters$log_lf_tau, 1L)
  names <- opal_parameter_names(x)
  expect_identical(names$target[names$parameter %in% "length_comp_theta"], "b")
  records <- x$engine_inputs$composition_records
  expect_true(all(is.na(records$dispersion[records$fleet == "a"])))
  expect_true(all(records$dispersion[records$fleet == "b"] == 1L))
  back <- fleet_weights(mixed, target = "a", distribution = "dirichlet_multinomial")
  expect_setequal(theta(back), c("a", "b"))
})

test_that("the engine of 0.2.0 refuses, and names the new one", {
  cfg <- engine_config()
  expect_refused <- function(cfg, what) {
    error <- expect_error(fleet_quiet(opal_setup(cfg)), class = "opal_setup_errors")
    expect_match(conditionMessage(error), what, fixed = TRUE)
    expect_match(conditionMessage(error), "opal_setup(cfg, engine = \"event_walk\")", fixed = TRUE)
    expect_s3_class(fleet_quiet(opal_setup(cfg, engine = "event_walk")), "opal_setup")
    # The adapter, without the check before it.
    expect_error(fleet_quiet(.opal_adapter(cfg)), what, fixed = TRUE, class = "opal_setup_likelihood")
  }
  expect_refused(fleet_weights(cfg, target = "a", distribution = "multinomial"),
                 "distribution takes one value per composition component")
  expect_refused(fleet_weights(cfg, target = "a", n_cap = 3, add_to_comp = 0.01),
                 "n_cap and add_to_comp take one value per composition component")
  # What does not run there is not sent there.
  x <- fleet_quiet(opal_obj(opal_setup(fleet_weights(cfg, target = "a", n_cap = 3),
                                       engine = "event_walk")))
  expect_error(plot_cpue(x), "cannot run this model", class = "opal_engine_unsupported")
  # A wrong value is one on both engines.
  cfg$likelihood$n_cap[cfg$likelihood$target %in% "a" &
                         cfg$likelihood$component == "length_composition"] <- -1
  expect_error(fleet_quiet(opal_setup(cfg, engine = "event_walk")), "n_cap -1")
})

test_that("a missing theta and one at its bound name the multinomial for that fleet only", {
  cfg <- engine_config()
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter == "length_comp_theta" &
                                       cfg$parameters$target %in% "a"), ]
  call <- "weights(cfg, \"length_composition\", target = \"a\", distribution = \"multinomial\")"
  error <- expect_error(fleet_quiet(opal_setup(cfg, engine = "event_walk")), call, fixed = TRUE)
  expect_match(conditionMessage(error), "or use the multinomial for it,", fixed = TRUE)
  repaired <- eval(parse(text = call), list(cfg = cfg), asNamespace("opal"))
  expect_s3_class(fleet_quiet(opal_setup(repaired, engine = "event_walk")), "opal_setup")
  old <- expect_error(fleet_quiet(opal_setup(cfg)), "the multinomial for every fleet", fixed = TRUE)
  expect_match(conditionMessage(old), "weights(cfg, \"length_composition\", distribution = \"multinomial\")",
               fixed = TRUE)
  at <- data.frame(parameter = "log_lf_tau", bound = "upper", bound_value = 9)
  x <- fleet_mixed_fit()
  text <- .opal_theta_at_upper(x, at)$text
  expect_match(text, "multinomial for this fleet: weights(cfg, \"length_composition\", target = \"fleet_1\"",
               fixed = TRUE)
})

test_that("a mixed fit: weights, comparison, starting values, and the file", {
  fit <- fleet_mixed_fit()
  expect_true(fit$validation$fit$passes)
  w <- opal_data_weights(fit)
  w <- w[w$component == "length_composition", ]
  expect_identical(w$target, c("fleet_1", "fleet_3"))
  expect_identical(w$distribution, c("dirichlet_multinomial", "multinomial"))
  e <- opal_estimates(fit, sdreport = FALSE)
  theta <- e$estimate[e$parameter == "length_comp_theta"]
  expect_equal(w$theta, c(theta, NA))
  expect_lt(w$effective_n[1L], w$input_n[1L])
  expect_equal(w$effective_n[2L], w$input_n[2L])
  # The observations of fleet_1 have another distribution than in the model with one for all.
  one <- fleet_quiet(opal_fit(opal_obj(opal_setup(setup_legacy_config("opakapaka"),
                                                  engine = "event_walk"))))
  both <- fleet_quiet(opal_compare(mixed = fit, one = one))
  expect_identical(both$comparable, c(TRUE, FALSE))
  expect_match(both$differs[2L], "length_composition")
  expect_true(all(fleet_quiet(opal_compare(a = fit, b = fit))$comparable))
  # A cap for one fleet changes the sample size, not the observations.
  capped <- fleet_weights(fit$config, target = "fleet_3", n_cap = 20)
  capped <- fleet_quiet(opal_fit(opal_obj(opal_setup(capped, engine = "event_walk"))))
  note <- fleet_quiet(opal_compare(mixed = fit, capped = capped))
  expect_true(all(note$comparable))
  expect_match(note$differs[2L], "length_composition")
  # Starting values: what the fit has goes in, and a theta without a row gets the call.
  start <- fleet_quiet(init_from(fit$config, fit))
  k <- start$parameters$parameter == "length_comp_theta" & start$parameters$target == "fleet_1"
  expect_equal(start$parameters$init[k], theta)
  without <- fleet_weights(fit$config, target = "fleet_1", distribution = "multinomial")
  said <- expect_message(suppressWarnings(init_from(without, fit)), class = "opal_init_from_no_rows")
  expect_match(conditionMessage(said),
               "target = c(\"fleet_1\"), distribution = \"dirichlet_multinomial\")", fixed = TRUE)
  # The object is the same after saving.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(fit, file)
  again <- fleet_quiet(opal_read(file, rebuild = TRUE))
  expect_identical(again$identity, fit$identity)
  expect_false(identical(fit$identity$target, one$identity$target))
  expect_equal(opal_data_weights(again)$nll, opal_data_weights(fit)$nll)
})

test_that("the calls of init_from() are by distribution where the thetas of a fit differ in it", {
  cfg <- engine_config()
  item <- list(name = "log_lf_tau", parameter = "length_comp_theta", by_name = TRUE, by_fleet = TRUE,
               version = NA, index = 1L, target = c("a", "b"),
               distribution = c("dirichlet_multinomial", "dirichlet"))
  calls <- .opal_init_calls(cfg, list(item), list())$calls
  expect_length(calls, 2L)
  expect_match(calls[1L], "target = c(\"a\"), distribution = \"dirichlet_multinomial\"", fixed = TRUE)
  expect_match(calls[2L], "target = c(\"b\"), distribution = \"dirichlet\"", fixed = TRUE)
})

test_that("simulated data and residuals are those of each fleet's distribution", {
  fit <- fleet_mixed_fit()
  inputs <- .opal_object_inputs(fit)
  r <- inputs$composition_records
  set.seed(1)
  sim <- fleet_quiet(opal_rtmb(fit, fresh = TRUE)$simulate())$comp_obs
  expect_length(sim, length(inputs$comp_obs))
  n <- vapply(seq_len(nrow(r)), function(i) sum(sim[r$obs_start[i]:r$obs_end[i]]), 1)
  # As many fish as the sample has, whole ones.
  expect_true(all(abs(n - r$n) < 1))
  for (fleet in c("fleet_1", "fleet_3")) expect_gt(stats::sd(sim[r$obs_start[r$fleet == fleet][1L] + 0:20]), 0)
  # The residuals of a fleet are those that it has in a model with its distribution for all, and
  # do not depend on that of the other.
  residuals <- function(cfg, fleet) {
    e <- s300_inputs(cfg)
    set.seed(1)
    fleet_quiet(.opal_engine_composition_residuals(e, NULL, e$parameters, fleets = fleet))$residual
  }
  all <- function(distribution) {
    out <- fleet_weights(fit$config, distribution = distribution)
    fleet_quiet(parameter_values(out, "length_comp_theta", init = 1))
  }
  mixed <- residuals(fit$config, "fleet_3")
  expect_gt(sum(is.finite(mixed)), 50)
  expect_identical(mixed, residuals(fleet_weights(fit$config, distribution = "multinomial"), "fleet_3"))
  expect_identical(residuals(fit$config, "fleet_1"), residuals(all("dirichlet_multinomial"), "fleet_1"))
  expect_false(identical(mixed, residuals(all("dirichlet_multinomial"), "fleet_3")))
})
