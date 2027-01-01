# Values, checks and messages of a fit on the new engine (R/opal-values-v7.R and the parts of
# opal_fit(), opal_attach_fit(), opal_check() and opal_diagnose() that depend on the engine).
# The small model is that of helper-spec-301.R, whose stock has round numbers.

v7_diagnose <- function(x, parameters = x$parameters, inputs = .opal_object_inputs(x)) {
  .opal_diagnose_pass(.opal_numeric_pass(parameters, inputs), parameters, inputs)
}
v7_failed <- function(d) names(d$checks)[!d$checks]
# `cfg` after the calls in the warning on a weight of 0, run as they are printed.
v7_run_advice <- function(x, cfg) {
  text <- tryCatch(.opal_warn_unidentified(x), warning = conditionMessage)
  calls <- sub("\\.$", "", sub(".*in the configuration: ", "", text))
  for (call in strsplit(calls, "; ", fixed = TRUE)[[1L]]) s301_quiet(eval(parse(text = call)))
  cfg
}

# opal_report() ------------------------------------------------------------------------------

test_that("the numeric pass gives the objective of the tape, and the report its terms", {
  # The legacy preset and the default one, the second with catch in weight and two fleets.
  for (cfg in list(walk_config("opakapaka"), engine_config())) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
    tape <- opal_rtmb(x)
    r <- opal_report(x)
    expect_equal(sum(r$objective_terms), as.numeric(tape$fn(tape$par)), tolerance = 1e-12)
    expect_identical(names(r$objective_terms),
                     c("recruitment", "initial_recruitment", "prior", "penalty", "index",
                       "length_composition", "weight_composition"))
    expect_true(is.numeric(r$objective_terms))
  }
})

test_that("the report names steps, ages, partitions, fleets and removals (R61)", {
  cfg <- s301_config(catch = c(40, 60, 0, 60, 20), fleets = c("a", "b"))
  cfg$data$catch$value[cfg$data$catch$fleet == "b"] <- c(10, 0, 0, 5, 0)
  x <- s301_object(cfg)
  r <- opal_report(x)
  expect_identical(dimnames(r$numbers), list(step = as.character(1:6), age = as.character(1:3),
                                             partition = "all"))
  expect_identical(dimnames(r$numbers_unfished), dimnames(r$numbers))
  expect_equal(as.vector(r$numbers_unfished), rep(c(100, 80, 100), each = 6), tolerance = 1e-12)
  expect_equal(r$partitions, data.frame(partition = "all", sex = NA_character_,
                                        area = NA_character_, morph = NA_character_))
  n <- nrow(r$removals)
  expect_true(all(lengths(r[c("harvest_rate", "catch", "catch_not_taken")]) == n))
  expect_named(r$removals, c("step", "year", "step_in_year", "fleet", "in_weight"))
  expect_identical(r$removals$year, 2000L + r$removals$step)
  # The catch of the data by fleet and year, in the order that the table says.
  given <- cfg$data$catch
  at <- match(paste(r$removals$fleet, r$removals$year), paste(given$fleet, given$year))
  expect_equal(r$catch, given$value[at], tolerance = 1e-8)
  expect_equal(r$catch + r$catch_not_taken, given$value[at], tolerance = 1e-14)
  expect_true(all(given$value[-at] == 0))
  events <- nrow(r$removal_events)
  expect_true(all(lengths(r[c("cap", "largest_harvest_rate")]) == events))
  # Everything is selected fully: the two fleets take 50 of 280 fish in 2001.
  expect_equal(r$largest_harvest_rate[r$removal_events$year == 2001], 50 / 280, tolerance = 1e-8)
  expect_length(r$spawning_output, 6L)
})

test_that("the report of a model with partitions has one slice for each, by name (R61)", {
  parts_register()
  inputs <- parts_inputs(parts_config(), parts_values())
  inputs$parameters$log_B0 <- log(3000)
  pass <- .opal_numeric_pass(inputs$parameters, inputs)
  r <- .opal_report_values(pass, inputs)
  names <- c("female_big", "female_small", "male_big", "male_small")
  expect_identical(dimnames(r$numbers)$partition, names)
  for (p in 1:4) {
    expect_identical(unname(r$numbers[2, , names[p]]), pass$numbers[, p, 2])
    expect_identical(unname(r$numbers_unfished[3, , p]), pass$numbers_unfished[, p, 3])
  }
  expect_identical(r$partitions$partition, names)
  expect_identical(r$partitions$sex, rep(c("female", "male"), each = 2))
  expect_identical(r$partitions$morph, rep(c("big", "small"), 2))
})

test_that("the report of a fit is at the fit, that of an unfitted object at its start", {
  cfg <- s301_lognormal(s301_config(estimate = c("B0", "catchability")), "B0", 800, 0.5)
  x <- s301_object(cfg)
  fit <- s301_fit(x)
  expect_equal(opal_report(x)$spawning_output_unfished[1], 660, tolerance = 1e-12)
  expect_equal(opal_report(fit)$spawning_output_unfished[1], exp(s301_par(fit, "log_B0")),
               tolerance = 1e-12)
  # A stored fit that is not that of the model is refused, as on 0.2.0.
  opal_clear_cache()
  broken <- fit
  broken$fit$opt$objective <- broken$fit$opt$objective + 1
  expect_error(opal_report(.opal_obj_seal(broken)), "differs from the saved fitted objective")
  # An unfitted object whose start gives no finite value.
  start <- s301_object(s301_config(catch = c(1e308, 0, 0, 0, 0), estimate = "B0"))
  expect_error(opal_report(start), class = "opal_start_not_finite")
})

test_that("a random fit's report is at its modes", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  cfg <- s301_random(s301_lognormal(cfg, "B0", 800, 0.5))
  fit <- s301_fit(cfg, newton_steps = 0L)
  walk <- s301_walk(log_B0 = s301_par(fit, "log_B0"), rdev = fit$fit$parameters$rdev_est, b = rep(1, 5))
  expect_gt(max(abs(fit$fit$parameters$rdev_est)), 0.01)
  expect_equal(unname(t(opal_report(fit)$numbers[1:5, , 1])), do.call(cbind, walk$N), tolerance = 1e-9)
})

# Checks ---------------------------------------------------------------------------------------

test_that("both engines give the same checks and metrics", {
  for (catch in list(c(40, 60, 80, 60, 20), c(270, 0, 0, 0, 0))) {
    d <- lapply(c("event_walk", "0.2.0"), function(engine) {
      s301_quiet(opal_diagnose(s301_object(s301_config(catch = catch, preset = "legacy"),
                                           engine = engine)))
    })
    expect_identical(d[[1]]$checks, d[[2]]$checks)
    expect_identical(names(d[[1]]), names(d[[2]]))
    expect_identical(names(d[[1]]$metrics), names(d[[2]]$metrics))
    expect_equal(d[[1]]$metrics$max_harvest, d[[2]]$metrics$max_harvest, tolerance = 1e-8)
    expect_identical(d[[1]]$invalid_catch, d[[2]]$invalid_catch)
    expect_identical(d[[1]]$warnings, d[[2]]$warnings)
  }
})

test_that("near the cap the penalty starts with the catch that is cut, on both engines (R26, R29)", {
  # At a rate of 0.995 posfun() is about 0.001 log(1 + exp(-4))^2 = 3.3e-7: over its tolerance.
  x <- s301_object(s301_config(catch = c(0.995 * 280, 0, 0, 0, 0)))
  d <- opal_diagnose(x)
  expect_identical(v7_failed(d), c("harvest_penalty", "catch_reconstruction"))
  expect_equal(d$metrics$total_penalty, 0.001 * log1p(exp(-4))^2, tolerance = 1e-4)
  old <- s301_object(s301_config(catch = c(0.995 * 280, 0, 0, 0, 0)), engine = "0.2.0")
  expect_identical(v7_failed(s301_quiet(opal_diagnose(old))), "harvest_penalty")
  rate <- 0.995 * 280 / (280 + 1e-6)
  expect_equal(opal_report(x)$cap[1], s301_cap(rate), tolerance = 1e-13)
  expect_true(opal_diagnose(x, catch_tolerance = 1e-4, penalty_tolerance = 1e-6)$passes)
})

test_that("a check reads every version and partition, not the first one", {
  parts_register()
  inputs <- parts_inputs(parts_config(late = TRUE), parts_values(late = TRUE))
  inputs$parameters$log_B0 <- log(3000)
  # Fleet "b" gets no value of initial F here; what is asked is which check fails.
  base <- .opal_numeric_pass(inputs$parameters, inputs)
  failed <- function(pass = base, p = inputs$parameters) {
    v7_failed(.opal_diagnose_pass(pass, p, inputs))
  }
  expect_identical(failed(), character())
  last <- length(base$biology)
  expect_gt(last, 1L)
  for (case in list(list("natural_mortality", -0.1, "mortality"), list("maturity", 1.5, "maturity"),
                    list("spawning_potential", -1, "spawning_potential"),
                    list("weight", NaN, "weight"))) {
    for (version in c(1L, last)) {
      pass <- base
      pass$biology[[version]][[case[[1]]]][6, 4] <- case[[2]]
      expect_identical(failed(pass), case[[3]])
    }
  }
  pass <- base
  pass$selectivity[[last]][[2]][6, 4] <- 1.01
  expect_identical(failed(pass), "selectivity")
  pass <- base
  pass$numbers[6, 4, 6] <- -1e-9
  expect_identical(failed(pass), "population")
  pass <- base
  pass$numbers_unfished[6, 4, 6] <- NA
  expect_identical(failed(pass), "population")
  pass <- base
  pass$spawning_output[6] <- NA
  expect_identical(failed(pass), c("spawning_output", "depletion"))
  pass <- base
  pass$spawning_output_unfished[6] <- 0
  expect_identical(failed(pass), c("spawning_output", "depletion"))
  pass <- base
  pass$sigma_r <- 0
  expect_identical(failed(pass), "recruitment")
  # Steepness is between 0.2 and 1, not between 0 and 1.
  p <- inputs$parameters
  for (h in c(0.15, 1.01)) {
    p$log_h <- log(h)
    expect_identical(failed(p = p), "steepness")
  }
  # A catch method that does not give the rate before the cap leaves it unknown.
  pass <- base
  pass$largest_harvest_rate[] <- NA
  expect_identical(failed(pass), "harvest")
  pass <- base
  n <- length(pass$catch_not_taken)
  # More than the data say is as wrong as less, and a small catch is judged by its size.
  pass$catch_not_taken[n] <- -2e-6 * inputs$removals$catch[n]
  expect_identical(failed(pass), "catch_reconstruction")
  pass <- base
  pass$removal_penalty[length(pass$removal_penalty)] <- 1e-9
  expect_identical(failed(pass), "harvest_penalty")
  pass <- base
  pass$initial_penalty <- 1e-9
  expect_identical(failed(pass), "initial_equilibrium")
})

test_that("a model without catch, weight or maturity passes: nothing of it is wrong", {
  d <- opal_diagnose(s301_object(s301_config(catch = rep(0, 5))))
  expect_identical(v7_failed(d), character())
  expect_identical(d$metrics$max_harvest, 0)
  expect_identical(d$metrics$max_relative_catch_error, 0)
  x <- s301_object(s301_config())
  pass <- .opal_object_pass(x)
  inputs <- .opal_object_inputs(x)
  for (b in seq_along(pass$biology)) pass$biology[[b]][c("weight", "maturity")] <- list(NULL)
  expect_identical(v7_failed(.opal_diagnose_pass(pass, x$parameters, inputs)), character())
})

test_that("maturity is made for the check only, by version and at the values of the pass", {
  x <- s301_object(s301_config())
  inputs <- .opal_object_inputs(x)
  expect_null(.opal_engine(x$parameters, inputs)$biology[[1]]$maturity)
  expect_equal(.opal_object_pass(x)$biology[[1]]$maturity, matrix(1, 3, 1))
})

test_that("a check judges the fit, not the start", {
  # The catches cannot be taken at the start, B0 = 120, and can at the estimates.
  cfg <- engine_quiet(parameter_values(engine_config(), "B0", init = 120))
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  start <- opal_diagnose(x)
  expect_true(all(c("harvest", "catch_reconstruction") %in% v7_failed(start)))
  expect_gt(start$metrics$max_harvest, 1)
  fit <- engine_quiet(opal_fit(x, newton_steps = 5L))
  expect_true(fit$validation$fit$passes)
  largest <- max(opal_report(fit)$largest_harvest_rate)
  expect_lt(largest, 1)
  expect_equal(fit$validation$fit$metrics$biology$metrics$max_harvest, largest, tolerance = 1e-12)
})

test_that("the check of a fit is that of its values, with the numbers at age", {
  fit <- s301_quiet(opal_check(s301_fit(s301_config())))
  m <- fit$validation$fit$metrics
  expect_true(m$valid_population)
  expect_identical(m$biology, opal_diagnose(fit))
  # A pass with negative numbers is no valid population.
  bad <- .opal_object_pass(fit)
  bad$numbers[1] <- -1
  local_mocked_bindings(.opal_numeric_pass = function(...) bad)
  y <- s301_quiet(opal_check(fit))
  expect_false(y$validation$fit$metrics$valid_population)
  expect_false(y$validation$fit$passes)
})

test_that("the engine is asked in a numeric pass whether it runs the model", {
  x <- s301_object(s301_config())
  inputs <- .opal_object_inputs(x)
  inputs$not_run <- "two-headed fish"
  expect_error(.opal_numeric_pass(x$parameters, inputs), "two-headed fish")
})

test_that("a start that is not finite says why, and is diagnosed", {
  # An SD of 1e-200, whose square is 0; and 300 fish to be taken from fewer in 2002.
  x <- s301_object(s301_config(estimate = "B0", sd = rep(1e-200, 5), catch = c(40, 200, 80, 60, 20),
                               fleets = c("a", "b")))
  error <- tryCatch(opal_fit(x), error = identity)
  expect_s3_class(error, "opal_start_not_finite")
  text <- conditionMessage(error)
  expect_match(text, "Not finite at the start: index.", fixed = TRUE)
  # 40 fish of each of two fleets are gone from 280, so 252 are not there in 2002... as many as
  # the hand model says.
  V <- s301_walk(catch = 2 * c(40, 200, 80, 60, 20))$V[2]
  expect_match(text, sprintf(paste0("in step 2 (model year 2002): the largest harvest rate at age ",
                                    "is %s ('a' %s and 'b' %s)."), format(signif(400 / V, 3)),
                             format(signif(200 / V, 3)), format(signif(200 / V, 3))), fixed = TRUE)
  expect_match(text, "B0 starts at 660", fixed = TRUE)
  d <- opal_diagnose(x)
  expect_false(d$passes)
  expect_identical(v7_failed(d), c("start_finite", "harvest_penalty", "harvest",
                                   "catch_reconstruction"))
  expect_true(all(vapply(d$start, grepl, NA, x = text, fixed = TRUE)))
  # When not even the pass can be made, what is known is still said.
  local_mocked_bindings(.opal_object_pass = function(x) stop("no pass"))
  d <- opal_diagnose(x)
  expect_identical(d$checks, c(start_finite = FALSE, catch_observations_valid = TRUE))
  expect_identical(nrow(d$invalid_catch), 0L)
})

test_that("the harvest rate of a start that is not finite, and that of a fleet by its curve", {
  x <- s301_object(s301_config())
  pass <- .opal_object_pass(x)
  inputs <- .opal_object_inputs(x)
  expect_null(.opal_start_harvest_v7(pass, inputs))
  pass$largest_harvest_rate[3] <- NaN
  expect_identical(.opal_start_harvest_v7(pass, inputs),
                   "The harvest rates are not finite in step 3 (model year 2003).")
  # Just over 1 is over, and 1 is not.
  pass$largest_harvest_rate[2:3] <- c(1, 1.001)
  expect_match(.opal_start_harvest_v7(pass, inputs), "in step 3 (model year 2003)", fixed = TRUE)
  pass$largest_harvest_rate[2] <- 1.5
  pass$cap[2] <- 0.5
  pass$harvest_rate[2] <- 1
  b <- inputs$events$biology[inputs$events$kind == "removal"][2]
  s <- inputs$removals$selectivity[2]
  pass$selectivity[[b]][[s]] <- matrix(c(0.1, 0.75, 0.2))
  # 1 after the cap is 2 before it, times 0.75 at the age that is selected most.
  expect_match(.opal_start_harvest_v7(pass, inputs), "in step 2 .*at age is 1.5 \\('a' 1.5\\)")
})

test_that("get_bounds() of a runtime gives each element the bounds of 0.2.0", {
  bounds <- lapply(c("event_walk", "0.2.0"), function(engine) {
    x <- engine_quiet(opal_obj(opal_setup(walk_config("opakapaka"), engine = engine)))
    object <- opal_rtmb(x)
    b <- get_bounds(object, x$parameters)
    b[order(.opal_expand_parameter_names(engine_vector(names(object$par)))), ]
  })
  expect_identical(bounds[[1]]$lower, bounds[[2]]$lower)
  expect_identical(bounds[[1]]$upper, bounds[[2]]$upper)
})

# Attaching ------------------------------------------------------------------------------------

test_that("a point that is no fit of the object is refused as on 0.2.0", {
  bad <- function(opt) {
    list(list(), utils::modifyList(opt, list(par = unname(opt$par))),
         utils::modifyList(opt, list(par = opt$par * NA)),
         utils::modifyList(opt, list(objective = NA_real_)),
         utils::modifyList(opt, list(convergence = 0.5)),
         utils::modifyList(opt, list(par = c(x = 1))),
         utils::modifyList(opt, list(objective = opt$objective + 1)),
         c(opt, list(f = function(x) x)))
  }
  said <- lapply(c("event_walk", "0.2.0"), function(engine) {
    x <- s301_object(s301_config(), engine = engine)
    opt <- s301_fit(x)$fit$opt
    lapply(bad(opt), function(o) {
      e <- tryCatch(opal_attach_fit(x, o, check = FALSE), error = identity)
      list(class = class(e), text = conditionMessage(e))
    })
  })
  expect_identical(said[[1]], said[[2]])
  expect_true("opal_attach_eval_error" %in% said[[1]][[7]]$class)
  # Outside the bounds: q of 1e5 with an upper bound of 1e4, at its right objective.
  x <- s301_quiet(opal_build(s301_object(s301_config())))
  far <- c(log_cpue_q = log(1e5))
  expect_error(opal_attach_fit(x, list(par = far, convergence = 0L,
                                       objective = as.numeric(opal_rtmb(x, fresh = TRUE)$fn(far)))),
               "outside the supplied bounds", fixed = TRUE)
})

test_that("a model without anything to estimate stops the fit in plain words", {
  cfg <- s301_config()
  cfg$parameters$estimate <- FALSE
  x <- s301_object(cfg)
  e <- expect_error(opal_fit(x), class = "opal_fit_nothing_estimated")
  expect_match(conditionMessage(e), "every parameter of the model is fixed. ", fixed = TRUE)
  # What the message names works on this object.
  expect_length(opal_report(x)$objective_terms, 7L)
  expect_identical(v7_failed(opal_diagnose(x)), character())
  # An empty fit cannot be attached either.
  none <- list(par = stats::setNames(numeric(0), character(0)), convergence = 0L,
               objective = sum(opal_report(x)$objective_terms))
  e <- expect_error(opal_attach_fit(x, none), class = "opal_fit_nothing_estimated")
  expect_match(conditionMessage(e), "opal_attach_fit(): there is nothing", fixed = TRUE)
  # Random effects alone are integrated out, but there is still nothing to optimise.
  random <- function(weight) {
    cfg <- s301_config(rec_lambda = weight)
    cfg$parameters$estimate <- cfg$parameters$parameter == "recruitment_deviation"
    s301_object(s301_random(cfg))
  }
  x <- random(1)
  e <- expect_error(opal_fit(x), class = "opal_fit_nothing_estimated")
  expect_match(conditionMessage(e), "fixed or a random effect. opal_report(x) and", fixed = TRUE)
  expect_true(is.finite(opal_rtmb(x)$fn(numeric(0))))
  expect_length(opal_report(x)$objective_terms, 7L)
  expect_identical(v7_failed(opal_diagnose(x)), character())
  # Deviations without a density (weight 0) have no Laplace objective; the fit says the same.
  x <- random(0)
  expect_error(opal_fit(x), class = "opal_fit_nothing_estimated")
  expect_error(opal_rtmb(x), class = "opal_inner_failed")
})

test_that("the bias adjustment of a deviation is that of its own step", {
  inputs <- .opal_object_inputs(s301_object(s301_config()))
  inputs$settlement$bias_adjustment <- seq_len(5L) / 10
  adjustment <- function(inputs) .opal_bias_engine_inputs(inputs)$data$bias_adj_y
  # Orders that are neither their own inverse nor symmetric. Step 3 has row 1 of the map (R33).
  changed <- inputs
  changed$settlement$deviation <- c(2L, 3L, 1L, 5L, 4L)
  expect_identical(adjustment(changed), c(3, 1, 2, 5, 4) / 10)
  # Row 2 of the map is element 1 of the parameter.
  changed <- inputs
  changed$deviation_map$entries$column <- c(3L, 1L, 2L, 5L, 4L)
  expect_identical(adjustment(changed), c(2, 3, 1, 5, 4) / 10)
  # Both, and a step 1 without a deviation.
  changed <- inputs
  changed$settlement$deviation <- c(2L, 3L, 1L, 5L, 4L)
  changed$parameters$rdev_est <- numeric(4)
  changed$deviation_map$entries <- data.frame(row = c(1L, 3:5), column = 1:4, weight = 1)
  expect_identical(adjustment(changed), c(3, 2, 5, 4) / 10)
})

test_that("every fit asks whether the stored inputs are those of this version (G2)", {
  x <- s301_object(s301_config())
  built <- s301_quiet(opal_build(x))
  fit <- s301_fit(x)
  local_mocked_bindings(.opal_check_engine_inputs = function(x) stop("asked"))
  # Also where the build is there already, and for a random model.
  for (y in list(x, built, fit)) expect_error(s301_quiet(opal_fit(y)), "asked")
  expect_error(s301_quiet(opal_attach_fit(built, fit$fit$opt)), "asked")
  random <- s301_object(s301_random(s301_config(estimate = c("catchability",
                                                             "recruitment_deviation"),
                                                rec_lambda = 1)))
  expect_error(s301_quiet(opal_fit(random)), "asked")
})

# Compression (R8, #411) -----------------------------------------------------------------------

v7_random <- function() {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  s301_random(s301_lognormal(cfg, "B0", 800, 0.5))
}
v7_compress <- function(value = NULL) {
  if (!is.null(value)) TMB::config(tmbad.sparse_hessian_compress = value, DLL = "RTMB")
  TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
}

test_that("the user cannot switch the compression off, and finds the own setting again", {
  withr::defer(v7_compress(0))
  seen <- integer()
  tape <- .opal_runtime_tape_hessian
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    seen <<- c(seen, v7_compress())
    tape(object)
  })
  x <- s301_object(v7_random())
  for (own in 0:1) {
    v7_compress(own)
    seen <- integer()
    object <- .opal_make_tape(x, x$parameters, x$map, x$random, TRUE)
    expect_identical(seen, 1L)
    expect_equal(v7_compress(), own)
    # The Hessian is there: its next use tapes nothing.
    expect_true(is.function(object$env$spHess))
  }
  # A model of fixed effects, as in a phase, has no such Hessian.
  seen <- integer()
  .opal_make_tape(x, x$parameters, x$map, character(), TRUE)
  expect_length(seen, 0L)
})

test_that("the settings of TMB come back after an error and an interruption", {
  before <- TMB::config(DLL = "RTMB")
  expect_error(.opal_with_tape_settings(stop("taping")), "taping")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  interrupt <- structure(class = c("interrupt", "condition"), list(message = "", call = NULL))
  stopped <- tryCatch(.opal_with_tape_settings(signalCondition(interrupt)), interrupt = identity)
  expect_s3_class(stopped, "interrupt")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  expect_equal(.opal_with_tape_settings(v7_compress()), 1)
})

# Messages -------------------------------------------------------------------------------------

test_that("a bias adjustment below 1 of integrated deviations is said once, without 0.2.0's advice", {
  cfg <- v7_random()
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- c(0.5, 1, 1, 1, 1)
  given <- s301_said(opal_fit(s301_object(cfg)), "bias_adjust_value")
  expect_length(given, 1L)
  expect_match(given, "1 of 5 recruitment deviations (recruitment_bias_adjustment, mean 0.9)",
               fixed = TRUE)
  expect_match(given, "make a new object with opal_obj().", fixed = TRUE)
  expect_no_match(given, "opal_update|data\\$")
  expect_length(s301_said(opal_fit(s301_object(v7_random())), "bias_adjust_value"), 0L)
  # Penalised deviations need no 1.
  cfg$parameters$random <- FALSE
  expect_length(s301_said(opal_fit(s301_object(cfg)), "bias_adjust_value"), 0L)
})

test_that("the warning on a bias adjustment gives calls that run, also where its rows are missing", {
  both <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  both <- s301_quiet(initial_state(s301_lognormal(both, "B0", 800, 0.5), deviations = TRUE))
  both$parameters$estimate[both$parameters$parameter == "initial_deviation"] <- TRUE
  both <- s301_random(both)
  both$parameters$random[both$parameters$parameter == "initial_deviation"] <- TRUE
  text <- function(cfg) .opal_bias_below_one(s301_object(cfg), sampled = FALSE)$text
  # The indented lines of the warning, run on the configuration.
  run <- function(cfg) {
    lines <- grep("^  ", strsplit(text(cfg), "\n")[[1L]], value = TRUE)
    env <- list2env(list(cfg = cfg), parent = globalenv())
    s301_quiet(eval(parse(text = lines), env))
    env$cfg
  }
  adjustment <- function(cfg, name) cfg$parameters$init[cfg$parameters$parameter == name]
  names <- c("recruitment_bias_adjustment", "initial_bias_adjustment")
  given <- both
  given$parameters$init[given$parameters$parameter %in% names] <- 0.5
  # No rows: 0 for initial deviations, and 1 for recruitment, which is too much where steps share.
  missing <- both
  missing$parameters <- missing$parameters[!(missing$parameters$parameter %in% names), ]
  shared <- missing
  shared$parameters$share[which(shared$parameters$parameter == "recruitment_deviation")[1:2]] <- "d"
  for (cfg in list(given, missing)) {
    fixed <- run(cfg)
    expect_identical(unique(adjustment(fixed, "initial_bias_adjustment")), 1)
    expect_null(text(fixed))
  }
  expect_identical(adjustment(run(given), "recruitment_bias_adjustment"), rep(1, 5))
  expect_no_match(text(given), "It has no", fixed = TRUE)
  expect_no_match(text(given), "1/m, and 1", fixed = TRUE)
  expect_match(text(shared), "It has no recruitment_bias_adjustment yet", fixed = TRUE)
  expect_match(text(shared), "one value per step or age class: 1/m, and 1 for the others",
               fixed = TRUE)
  fixed <- run(shared)
  expect_identical(adjustment(fixed, "recruitment_bias_adjustment"), rep(1, 5))
  # The rows are copied from those of the deviations, without what makes those estimates.
  added <- fixed$parameters[fixed$parameters$parameter == "recruitment_bias_adjustment", ]
  expect_false(any(added$estimate | added$random))
  expect_true(all(is.na(added$share) & is.na(added$phase) & added$prior == "none"))
  fixed <- s301_quiet(parameter_values(fixed, "recruitment_bias_adjustment",
                                       init = c(0.5, 0.5, 1, 1, 1)))
  expect_null(text(fixed))
})

test_that("initial deviations without a bias adjustment are said on both engines", {
  cfg <- s301_quiet(initial_state(s301_config(), deviations = TRUE))
  p <- cfg$parameters
  p$estimate[p$parameter == "initial_deviation"] <- TRUE
  said <- function(p, engine) {
    cfg$parameters <- p
    s301_said(opal_fit(s301_object(cfg, engine = engine)), "init_bias_adj_default")
  }
  expect_length(said(p, "event_walk"), 0L)
  none <- p[p$parameter != "initial_bias_adjustment", ]
  new <- said(none, "event_walk")
  expect_length(new, 1L)
  expect_match(new, "the configuration has no initial_bias_adjustment, so 0 applies. Zero is about",
               fixed = TRUE)
  expect_match(new, "share.\nIn a configuration `cfg`", fixed = TRUE)
  expect_no_match(new, "init_bias_adj_a|bias_adj_y")
  expect_match(said(none, "0.2.0"), "the data have no init_bias_adj_a, so 0 applies", fixed = TRUE)
  none$estimate[none$parameter == "initial_deviation"] <- FALSE
  expect_length(said(none, "event_walk"), 0L)
})

test_that("a weight of 0 that leaves an estimate unidentified is said by name", {
  cfg <- s301_lognormal(s301_config(estimate = c("B0", "catchability")), "B0", 800, 0.5)
  issues <- function(cfg) s301_quiet(.opal_warn_unidentified(s301_object(cfg)))
  expect_identical(issues(cfg), character())
  zero <- weights(cfg, "index", lambda = 0)
  expect_warning(.opal_warn_unidentified(s301_object(zero)), "unidentified \\(index 'cpue'\\); fix")
  fit <- s301_quiet(opal_fit(s301_object(zero)))
  expect_identical(fit$validation$fit$metrics$lambda_identifiability, "index 'cpue'")
  # A fixed catchability is no problem, and the call in the warning, copied, fixes it.
  expect_identical(issues(v7_run_advice(s301_object(zero), zero)), character())
  # The uses of a parameter, and the one that another index with a weight shares.
  x <- s301_object(zero)
  inputs <- .opal_object_inputs(x)
  inputs$index_records$lambda[5] <- 1
  x$engine_inputs$index_records <- inputs$index_records
  expect_identical(s301_quiet(.opal_warn_unidentified(x)), character())
  uses <- .opal_weighted_uses(inputs)
  expect_identical(uses$lambda[uses$parameter == "log_cpue_q"], c(0, 0, 0, 0, 1))
})

test_that("the advice on a weight of 0 fixes that index only, and counts what it leaves out", {
  data <- s301_config()$data
  data$indices <- rbind(data$indices, transform(data$indices, index = "another"))
  cfg <- engine_config(data = opal_data(data))
  cfg <- engine_quiet(weights(cfg, "index", "another", lambda = 0))
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  expect_identical(s301_quiet(.opal_warn_unidentified(x)), "index 'another'")
  fixed <- v7_run_advice(x, cfg)$parameters
  fixed <- fixed[fixed$parameter == "catchability", ]
  expect_identical(fixed$estimate[match(c("cpue", "another"), fixed$version)], c(TRUE, FALSE))
  # Five calls at most: here every parameter of the model.
  rows <- .opal_engine_parameter_rows(x$config, x$engine_inputs$versions)
  text <- .opal_fix_calls(x, data.frame(parameter = rows$name, position = rows$position))
  n <- nrow(unique(rows[c("parameter", "version", "target")]))
  expect_length(gregexpr("parameter_values(", text, fixed = TRUE)[[1L]], 5L)
  expect_match(text, sprintf("; and %d more$", n - 5L))
})

test_that("the advice on a weight of 0 fixes every row that shares the value, used or not", {
  # As printed, the calls give a configuration that opal_setup() takes and nothing left to say.
  fixes <- function(cfg, parameter, n) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
    fixed <- v7_run_advice(x, cfg)
    p <- fixed$parameters[fixed$parameters$parameter == parameter, ]
    expect_identical(p$estimate, rep(FALSE, n))
    x <- engine_quiet(opal_obj(opal_setup(fixed, engine = "event_walk")))
    expect_identical(s301_quiet(.opal_warn_unidentified(x)), character())
  }
  data <- s301_config()$data
  # More indices than the calls that a message shows: a shared value is one call.
  names <- c("another", paste0("i", 1:6))
  data$indices <- do.call(rbind, c(list(data$indices), lapply(names, function(name) {
    transform(data$indices, index = name)
  })))
  cfg <- engine_config(data = opal_data(data))
  for (index in setdiff(c("cpue", names), "another")) {
    cfg <- engine_quiet(weights(cfg, "index", index, lambda = 0))
  }
  cfg <- engine_quiet(weights(cfg, "index", "another", use = FALSE))
  # And a version that no index has.
  spare <- function(rows) {
    transform(rows[rows$quantity == "catchability" & rows$version == "cpue", ], version = "spare")
  }
  cfg$versions <- rbind(cfg$versions, spare(cfg$versions))
  cfg$parameters <- rbind(cfg$parameters, spare(cfg$parameters))
  cfg$parameters$share[cfg$parameters$parameter == "catchability"] <- "q"
  fixes(cfg, "catchability", 9L)
  # A dispersion of two fleets, one of them not used.
  cfg <- engine_config()
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <-
    "dirichlet_multinomial"
  cfg$parameters$share[cfg$parameters$parameter == "length_comp_theta"] <- "th"
  cfg <- engine_quiet(weights(cfg, "length_composition", "a", lambda = 0))
  cfg <- engine_quiet(weights(cfg, "length_composition", "b", use = FALSE))
  fixes(cfg, "length_comp_theta", sum(cfg$parameters$parameter == "length_comp_theta"))
})

test_that("a weight of 0 is said also of observations outside the model's years", {
  cfg <- s301_lognormal(s301_config(estimate = c("B0", "catchability")), "B0", 800, 0.5)
  cfg$data$indices$year <- 1990:1994
  cfg$data <- opal_data(cfg$data)
  issues <- function(cfg, engine = "event_walk") {
    s301_quiet(.opal_warn_unidentified(s301_object(cfg, engine = engine)))
  }
  expect_identical(issues(cfg), character())
  zero <- s301_quiet(weights(cfg, "index", lambda = 0))
  expect_identical(issues(zero, "0.2.0"), "CPUE index 1")
  expect_identical(issues(zero), "index 'cpue'")
  expect_identical(issues(v7_run_advice(s301_object(zero), zero)), character())
  zero <- s301_quiet(parameter_values(zero, "catchability", estimate = FALSE))
  expect_identical(issues(zero), character())
  zero <- s301_quiet(parameter_values(zero, "index_extra_sd", init = 0.1, estimate = TRUE))
  expect_identical(issues(zero, "0.2.0"), "CPUE index 1")
  expect_identical(issues(zero), "index 'cpue'")
  # The dispersions; with the multinomial there is none.
  dispersion <- function(distribution, engine) {
    cfg <- engine_config()
    comp <- cfg$likelihood$component == "length_composition"
    cfg$likelihood$distribution[comp] <- distribution
    cfg$parameters$estimate[cfg$parameters$parameter == "length_comp_theta"] <- TRUE
    cfg$data$compositions$year <- cfg$data$compositions$year - 50
    cfg$data <- opal_data(cfg$data)
    cfg <- engine_quiet(weights(cfg, "length_composition", lambda = 0))
    engine_quiet(.opal_warn_unidentified(opal_obj(opal_setup(cfg, engine = engine))))
  }
  expect_identical(dispersion("dirichlet_multinomial", "0.2.0"), c("LF fleet 1", "LF fleet 2"))
  expect_identical(dispersion("dirichlet_multinomial", "event_walk"),
                   sprintf("length compositions of fleet '%s'", c("a", "b")))
  expect_identical(dispersion("multinomial", "event_walk"), character())
})

test_that("a weight of 0 is said of a version of catchability without an observation", {
  cfg <- s301_lognormal(s301_config(estimate = c("B0", "catchability")), "B0", 800, 0.5)
  cfg <- vary(cfg, "catchability", "cpue", by = by_blocks(2003))
  cfg$data$indices <- cfg$data$indices[cfg$data$indices$year < 2003, ]
  cfg <- weights(cfg, "index", lambda = 0)
  q <- cfg$parameters$parameter == "catchability"
  expect_identical(sum(q), 2L)
  said <- function(cfg) {
    text <- NULL
    withCallingHandlers(.opal_warn_unidentified(s301_object(cfg)), warning = function(w) {
      text <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    })
    text
  }
  # Both are estimated, or only the one that has no observation: every one is fixed by its call.
  for (estimate in list(c(TRUE, TRUE), c(FALSE, TRUE))) {
    cfg$parameters$estimate[q] <- estimate
    text <- said(cfg)
    for (version in cfg$parameters$version[q][estimate]) {
      expect_match(text, sprintf("version = \"%s\"", version), fixed = TRUE)
      cfg <- parameter_values(cfg, "catchability", version = version, estimate = FALSE)
    }
    expect_null(said(cfg))
  }
})

test_that("a shared estimate is identified when one of its fleets has a weight, on both engines", {
  said <- function(engine, lambda, share = "th") {
    cfg <- engine_config()
    cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <-
      "dirichlet_multinomial"
    theta <- cfg$parameters$parameter == "length_comp_theta"
    cfg$parameters$share[theta] <- share
    cfg <- engine_quiet(weights(cfg, "length_composition", "a", lambda = lambda[1]))
    cfg <- engine_quiet(weights(cfg, "length_composition", "b", lambda = lambda[2]))
    x <- engine_quiet(opal_build(opal_obj(opal_setup(cfg, engine = engine))))
    s301_quiet(.opal_warn_unidentified(x))
  }
  for (engine in c("event_walk", "0.2.0")) {
    of <- if (engine == "0.2.0") c("LF fleet 1", "LF fleet 2") else
      sprintf("length compositions of fleet '%s'", c("a", "b"))
    expect_identical(said(engine, c(1, 0)), character(), info = engine)
    expect_identical(said(engine, c(0, 1)), character(), info = engine)
    expect_identical(said(engine, c(0, 0)), of, info = engine)
    expect_identical(said(engine, c(1, 0), NA), of[2], info = engine)
  }
})

test_that("the dispersion of a composition without weight is named by fleet and type", {
  cfg <- engine_config()
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <-
    "dirichlet_multinomial"
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  uses <- .opal_weighted_uses(.opal_object_inputs(x))
  k <- uses$parameter == "log_lf_tau"
  expect_true(any(k))
  expect_identical(uses$position[k], x$engine_inputs$composition_records$dispersion)
  first <- x$engine_inputs$composition_records$fleet[1]
  x$engine_inputs$composition_records$lambda[
    x$engine_inputs$composition_records$fleet == first] <- 0
  x$map$log_lf_tau <- NULL
  issues <- s301_quiet(.opal_warn_unidentified(x))
  expect_true(sprintf("length compositions of fleet '%s'", first) %in% issues)
  fixed <- v7_run_advice(x, cfg)
  theta <- fixed$parameters[fixed$parameters$parameter == "length_comp_theta", ]
  expect_false(any(theta$estimate[theta$target == first]))
  expect_true(all(theta$estimate[theta$target != first]))
  x$map$log_lf_tau <- factor(rep(NA, length(x$parameters$log_lf_tau)))
  expect_false(any(grepl("compositions", s301_quiet(.opal_warn_unidentified(x)))))
})

test_that("an estimate at a bound is advised to change in the configuration only", {
  cfg <- s301_config(value = 1.3, sd = 0.1)
  cfg <- s301_quiet(parameter_values(cfg, "catchability", init = 1, lower = 0.5, upper = 1.2))
  x <- s301_conditions(fit <- opal_fit(s301_object(cfg)))
  text <- x$text[x$class == "opal_converged_at_bounds"]
  expect_match(text, "cpue:catchability (log_cpue_q) at its upper bound", fixed = TRUE)
  expect_match(text, "widen the bounds (lower/upper in parameter_values()) or fix it (parameter_values(",
               fixed = TRUE)
  expect_no_match(text, "opal_update|map to NA")
  # Nothing that a fit of the new engine says names a function that refuses its object.
  refused <- names(.opal_engine_functions)[.opal_engine_functions != "works"]
  for (fn in refused) expect_no_match(paste(x$text, collapse = " "), paste0(fn, "("), fixed = TRUE)
  old <- s301_said(opal_fit(s301_object(cfg, engine = "0.2.0")), "converged_at_bounds")
  expect_match(old, "opal_update(x, bounds = ...), or lower/upper", fixed = TRUE)
  expect_match(old, "(map to NA, or parameter_values(", fixed = TRUE)
})

test_that("catch that is not taken: once per fit, by share, without its check too", {
  cfg <- s301_config(catch = c(350, 0, 0, 0, 0))
  x <- s301_object(cfg)
  s <- s301_conditions(fit <- opal_fit(x, check = FALSE))
  expect_identical(s$class[grepl("warning", s$all)], "opal_fit_catch_not_taken")
  expect_match(s$text[1], "Not taken: 20% of the catch of fleet 'a' in step 1 (model year 2001). ",
               fixed = TRUE)
  # A fit of another program is one too; a check says it by failing.
  given <- s301_said(opal_attach_fit(x, fit$fit$opt), "fit_catch_not_taken")
  expect_length(given, 1L)
  expect_length(s301_said(opal_check(fit), "fit_catch_not_taken"), 0L)
})

test_that("the worst catches come first, also those of a small catch", {
  x <- s301_object(s301_config())
  lost <- data.frame(step = c(1L, 2L, 3L, 4L, 5L, 5L, 1L), fleet = c("a", "a", "a", "a", "a", "b", "b"),
                     catch = c(1000, 10, 10, 10, 10, 10, 10),
                     not_taken = c(1, 9, 0.5, 2, 3, 0.012345, 0.7))
  local_mocked_bindings(.opal_catch_not_taken = function(...) lost)
  text <- tryCatch(.opal_warn_catch_not_taken(x), warning = conditionMessage)
  listed <- c("90% of the catch of fleet 'a' in step 2", "30% of the catch of fleet 'a' in step 5",
              "20% of the catch of fleet 'a' in step 4", "7% of the catch of fleet 'b' in step 1",
              "5% of the catch of fleet 'a' in step 3")
  at <- vapply(listed, function(p) regexpr(p, text, fixed = TRUE)[1], 1)
  expect_true(all(at > 0))
  expect_false(is.unsorted(at))
  expect_match(text, "; and 2 more. The rest", fixed = TRUE)
  lost <- lost[6, ]
  expect_warning(.opal_warn_catch_not_taken(x), "Not taken: 0.12% of the catch of fleet 'b'",
                 fixed = TRUE)
  lost <- lost[0, ]
  expect_no_warning(.opal_warn_catch_not_taken(x))
})

# Both engines ---------------------------------------------------------------------------------

test_that("a fixed deviation that is not 0 acts with a bias adjustment of 1", {
  # test-spec-301-fit.R has the same model with 0: parameter_values() sets 1 with the value, and
  # says so (opal_parameter_values message on the bias adjustment, #359).
  cfg <- s301_quiet(parameter_values(s301_config(rec_lambda = 1), "recruitment_deviation",
                                     index = 2, init = 0.4, estimate = FALSE))
  fit <- s301_fit(cfg)
  V <- s301_walk(rdev = c(0, 0.4, 0, 0, 0), b = c(0, 1, 0, 0, 0))$V
  by_hand <- s301_q_by_hand(V, c(1.3, 1.1, 0.9, 0.8, 1), c(0.1, 0.2, 0.2, 0.1, 0.4))
  expect_lt(abs(s301_par(fit, "log_cpue_q") - by_hand$log_q), 1e-7)
  density <- 5 * (log(0.6) + 0.5 * log(2 * pi)) + 0.16 / 0.72
  expect_lt(abs(fit$fit$opt$objective - by_hand$index - density), 1e-8)
})

# `b` in the order of `a`, by name and element.
v7_like <- function(a, b) {
  names(a) <- .opal_expand_parameter_names(names(a))
  names(b) <- .opal_expand_parameter_names(engine_vector(names(b)))
  expect_setequal(names(a), names(b))
  b[names(a)]
}

# Both engines fit `model` with Newton steps: the same checks, objective, estimates (in standard
# errors) and standard errors. Returns the fit of the new engine and its standard errors.
expect_same_fit <- function(model) {
  fits <- lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
    x <- engine_quiet(opal_obj(opal_setup(walk_config(model), engine = engine)))
    engine_quiet(opal_fit(x, newton_steps = 5L))
  })
  expect_true(fits$new$validation$fit$passes)
  expect_identical(fits$new$validation$fit$metrics$biology$checks,
                   fits$old$validation$fit$metrics$biology$checks)
  expect_lt(abs(fits$new$fit$opt$objective - fits$old$fit$opt$objective), 1e-7)
  se <- lapply(fits, function(f) {
    par <- f$fit$opt$par
    stats::setNames(sqrt(diag(solve(as.matrix(opal_rtmb(f, fresh = TRUE)$he(par))))), names(par))
  })
  a <- fits$new$fit$opt$par
  expect_lt(max(abs(a - v7_like(a, fits$old$fit$opt$par)) / se$new), 1e-4)
  expect_lt(max(abs(se$new / v7_like(se$new, se$old) - 1)), 1e-5)
  list(fit = fits$new, se = se$new)
}

test_that("Opakapaka: both engines fit to the same point, with and without phases", {
  skip_on_cran()
  new <- expect_same_fit("opakapaka")
  x <- engine_quiet(opal_obj(opal_setup(walk_config("opakapaka"), engine = "event_walk")))
  x <- opal_update(x, phases = opal_phases(x, par_sel = 2, rdev_est = 3, names = "internal"))
  phased <- engine_quiet(opal_fit(x, newton_steps = 5L))
  expect_equal(nrow(opal_phase_records(phased)), 3L)
  expect_lt(abs(new$fit$fit$opt$objective - phased$fit$opt$objective), 1e-7)
  expect_lt(max(abs(new$fit$fit$opt$par - phased$fit$opt$par) / new$se), 1e-4)
})

test_that("IO yellowfin: both engines fit to the same point", {
  skip_unless_extended()
  expect_same_fit("io_yft")
})

test_that("Opakapaka with random recruitment: one Laplace objective and gradient", {
  skip_on_cran()
  cfg <- walk_config("opakapaka")
  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- TRUE
  tapes <- lapply(c("event_walk", "0.2.0"), function(engine) {
    engine_quiet(opal_rtmb(opal_obj(opal_setup(cfg, engine = engine))))
  })
  p <- tapes[[1]]$par
  for (at in list(p, p + 0.02 * sin(seq_along(p)))) {
    b <- tapes[[2]]$par
    b[] <- v7_like(b, at)
    expect_equal(as.numeric(tapes[[1]]$fn(at)), as.numeric(tapes[[2]]$fn(b)), tolerance = 1e-9)
    g <- lapply(list(tapes[[1]]$gr(at), tapes[[2]]$gr(b)), as.vector)
    names(g[[1]]) <- names(p)
    names(g[[2]]) <- names(b)
    expect_equal(unname(g[[1]]), unname(v7_like(g[[1]], g[[2]])), tolerance = 1e-6)
  }
})

test_that("a check hides no negative rate and no curve at length", {
  x <- engine_quiet(opal_obj(opal_setup(engine_config(), engine = "event_walk")))
  inputs <- .opal_object_inputs(x)
  pass <- .opal_object_pass(x)
  diagnose <- function(...) .opal_diagnose_pass(utils::modifyList(pass, list(...)),
                                                x$parameters, inputs)
  good <- diagnose()
  expect_true(good$checks[["harvest"]] && good$checks[["selectivity"]])
  expect_identical(good$metrics$max_harvest, max(pass$largest_harvest_rate))
  for (value in c(-0.5, -Inf, NaN)) {
    bad <- diagnose(largest_harvest_rate = replace(pass$largest_harvest_rate, 1L, value))
    expect_false(bad$checks[["harvest"]], info = value)
    expect_identical(bad$metrics$max_harvest, NA_real_)
  }
  # As opal 0.2.0: an error that is no number is infinite.
  bad <- diagnose(catch_not_taken = replace(pass$catch_not_taken, 1L, NaN))
  expect_identical(bad$metrics$max_relative_catch_error, Inf)
  expect_false(bad$checks[["catch_reconstruction"]])
  for (value in c(1.5, -0.2)) {
    curves <- pass$selectivity_at_length
    curves[[1L]][[1L]]$value[1L] <- value
    bad <- pass
    bad$selectivity_at_length <- curves
    bad <- .opal_diagnose_pass(bad, x$parameters, inputs)
    expect_false(bad$checks[["selectivity"]], info = value)
  }
  # A model without catch has no rate.
  none <- diagnose(largest_harvest_rate = numeric(), catch_not_taken = numeric())
  expect_true(none$checks[["harvest"]] && none$checks[["catch_reconstruction"]])
})

test_that("the steepness of every version is checked", {
  x <- s301_object(s301_config())
  inputs <- .opal_object_inputs(x)
  pass <- .opal_object_pass(x)
  k <- which(inputs$versions$quantity == "stock_recruit")
  steepness <- exp(x$parameters$log_h)
  expect_equal(.opal_check_values_v7(pass, x$parameters, inputs)$steepness, steepness)
  # opal_setup() makes one version only until stages 7 and 8: a second one by hand.
  second <- nrow(inputs$versions) + 1L
  values <- inputs$version_values[inputs$version_values$version == k, ]
  values$version <- second
  values$position[values$parameter == "log_h"] <- 2L
  inputs$versions <- rbind(inputs$versions, transform(inputs$versions[k, ], version = second))
  inputs$version_values <- rbind(inputs$version_values, values)
  x$parameters$log_h <- c(x$parameters$log_h, log(0.1))
  expect_equal(.opal_check_values_v7(pass, x$parameters, inputs)$steepness, c(steepness, 0.1))
  expect_false(.opal_diagnose_pass(pass, x$parameters, inputs)$checks[["steepness"]])
})

test_that("a model with random effects only has empty bounds and no estimability", {
  cfg <- s301_config(rec_lambda = 1)
  cfg$parameters$estimate <- cfg$parameters$parameter == "recruitment_deviation"
  x <- s301_object(s301_random(cfg))
  runtime <- s301_quiet(opal_rtmb(x))
  bounds <- get_bounds(runtime, x$parameters)
  expect_identical(dim(bounds), c(0L, 4L))
  expect_named(bounds, c("parameter", "init", "lower", "upper"))
  at <- check_bounds(runtime, numeric(), numeric())
  expect_identical(dim(at), c(0L, 5L))
  expect_named(at, c("par", "lb", "value", "ub", "index"))
  expect_error(check_estimability(runtime), "no fixed effect to estimate",
               class = "opal_estimability_nothing_estimated")
})

test_that("a cap of 0 leaves the harvest rates by fleet out of the message", {
  x <- s301_object(s301_config(catch = c(1e308, 0, 0, 0, 0), estimate = "B0"))
  e <- expect_error(opal_fit(x), class = "opal_start_not_finite")
  expect_match(conditionMessage(e), "in step 1 (model year 2001): the largest harvest rate at age is",
               fixed = TRUE)
  expect_match(conditionMessage(e), "e+305 ('a').", fixed = TRUE)
  expect_no_match(conditionMessage(e), "NA|NaN")
})

test_that("a changed object or one of a later contract is told that before anything else", {
  cfg <- s301_config()
  cfg$parameters$estimate <- FALSE
  x <- s301_object(cfg)
  changed <- x
  changed$parameters$log_B0 <- 1
  later <- x
  later$model$scientific_version <- "opal_model_contract_v8"
  later <- .opal_obj_seal(later)
  for (run in list(opal_fit, function(x) opal_attach_fit(x, list()))) {
    expect_error(run(x), class = "opal_fit_nothing_estimated")
    expect_error(run(changed), "was modified directly")
    expect_error(run(later), "different scientific model contract (opal_model_contract_v8",
                 fixed = TRUE)
  }
})
