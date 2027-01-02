# What a new user met first on the new engine: messages with the next call, and results with names
# and values that belong together (#301).

usable_config <- function(...) {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1, ...)
  s301_lognormal(cfg, "B0", 800, 0.5)
}
# A fit stopped early: `tolerance` leaves a gradient above the limit and reports convergence.
usable_short_fit <- function(cfg = usable_config(), shift = 0.002, convergence = 0L) {
  fit <- s301_fit(cfg)
  par <- fit$fit$opt$par + shift
  value <- as.numeric(opal_rtmb(fit, fresh = TRUE)$fn(par))
  opt <- list(par = par, objective = value, convergence = convergence)
  s301_quiet(opal_attach_fit(s301_object(cfg), opt, check = FALSE))
}

test_that("a check that fails on the gradient names it, its limit and the way to lower it", {
  fit <- usable_short_fit()
  text <- grep("fit check failed", s301_conditions(x <- opal_check(fit))$text, value = TRUE)
  expect_match(text, "The largest gradient is [0-9.]+, above 0.001. Try x <- opal_fit\\(x, newton_steps = 5\\)")
  expect_identical(summary(x)$failed_on, "gradient above 0.001")
  expect_equal(summary(x)$max_gradient, x$validation$fit$metrics$max_gradient_kkt)
  expect_output(print(x), "Largest gradient: [0-9.]+ \\n")
  # The advice works.
  code <- regmatches(text, regexpr("x <- opal_fit\\([^)]*\\)", text))
  s301_quiet(eval(parse(text = code)))
  expect_true(x$validation$fit$passes)
  expect_no_match(s301_conditions(opal_check(x))$text, "gradient")
  # The limit is the one that was asked for, and Newton steps are not advised twice.
  strict <- grep("check failed", s301_conditions(opal_check(x, gradient_tolerance = 1e-30))$text,
                 value = TRUE)
  expect_match(strict, "above 1e-30", fixed = TRUE)
  expect_match(strict, "Newton steps were tried \\([0-9] taken; gradient below target\\)")
  expect_no_match(strict, "newton_steps")
  # Nor where something else failed too.
  stopped <- usable_short_fit(convergence = 1L)
  text <- grep("check failed", s301_conditions(opal_check(stopped))$text, value = TRUE)
  expect_match(text, "The largest gradient is")
  expect_no_match(text, "newton_steps")
  # With random effects there are no Newton steps.
  random <- usable_short_fit(s301_random(usable_config()), shift = 0.02)
  text <- grep("check failed", s301_conditions(opal_check(random))$text, value = TRUE)
  expect_match(text, "The largest gradient is [0-9.]+, above 0.001")
  expect_no_match(text, "newton_steps")
})

test_that("a profile whose points fail on the gradient says what to give", {
  result <- function(gradient, passes, ...) {
    table <- data.frame(value = c(600, 800), objective = c(2, 1), delta = c(1, 0),
                        max_gradient = gradient, max_gradient_kkt = gradient, passes = passes,
                        error = NA_character_)
    s301_said(.opal_inform_profile(list(table = table, labels = "B0", unit = "t"), "profile", ...),
              "profile_gradient")
  }
  text <- result(c(0.012, 1e-5), c(FALSE, TRUE), random = FALSE)
  expect_match(text, "1 of 2 values did not pass: their largest gradient, up to 0.012, is above 0.001",
               fixed = TRUE)
  expect_match(text, "Newton steps did not bring it down", fixed = TRUE)
  expect_no_match(result(c(0.012, 1), c(FALSE, FALSE), random = TRUE), "Newton|newton")
  expect_match(result(c(0.012, 1), c(FALSE, FALSE), random = FALSE, newton = 0),
               "without newton_steps = 0", fixed = TRUE)
  expect_length(result(c(1e-5, 1e-5), c(FALSE, TRUE), random = FALSE), 0L)
  expect_length(result(c(NA, NA), c(FALSE, FALSE), random = FALSE), 0L)
  expect_match(result(c(0.00101, 1e-5), c(FALSE, TRUE), random = FALSE), "up to 0.00101, is above 0.001",
               fixed = TRUE)
  # From a profile itself: short fits, then the advice.
  fit <- s301_fit(usable_config())
  short <- list(n_passes = 1L, control = list(rel.tol = 1e-3), newton_steps = 0)
  expect_length(s301_said(opal_profile(fit, "B0", c(600, 800), fit_args = short), "profile_gradient"), 1L)
  expect_length(s301_said(opal_profile(fit, "B0", c(600, 800), fit_args = short[1:2]),
                          "profile_gradient"), 0L)
})

test_that("plot(), fitted() and residuals() of an object say that there is none", {
  x <- s301_object(usable_config())
  old <- s301_object(usable_config(), engine = "0.2.0")
  issue <- c(plot = "#311", fitted = "#311", residuals = "#312")
  for (fn in names(issue)) {
    call <- switch(fn, plot = plot, fitted = stats::fitted, residuals = stats::residuals)
    error <- expect_error(call(x), class = "opal_engine_unsupported")
    expect_identical(error$fn, fn)
    expect_match(conditionMessage(error), paste0(fn, "() does not work"), fixed = TRUE)
    expect_match(conditionMessage(error), issue[[fn]], fixed = TRUE)
    expect_error(call(old), paste0(fn, "\\(\\): opal does not give"), class = "opal_no_method")
  }
})

test_that("parameter_values(random = ) makes random effects, and the print counts them", {
  cfg <- usable_config()
  random <- parameter_values(cfg, "recruitment_deviation", random = TRUE)
  by_hand <- s301_random(cfg)
  k <- cfg$parameters$parameter == "recruitment_deviation"
  by_hand$parameters$origin[k] <- "user"
  expect_identical(random, by_hand)
  expect_identical(parameter_values(random, "recruitment_deviation", random = FALSE)$parameters$random,
                   cfg$parameters$random)
  set <- s301_quiet(opal_setup(random, engine = "event_walk"))
  expect_output(print(set), "7 estimated (2 fixed effects, 5 random effects; a shared element counts once)",
                fixed = TRUE)
  expect_output(print(s301_quiet(opal_setup(cfg))), "7 estimated (a shared element", fixed = TRUE)
  expect_identical(s301_object(random)$random, "rdev_est")
  # Its checks.
  for (wrong in list(NA, "yes", 1, c(TRUE, FALSE))) {
    expect_error(parameter_values(cfg, "recruitment_deviation", random = wrong), "`random` must be",
                 class = "opal_verb_value")
  }
  expect_error(parameter_values(cfg, "recruitment_deviation"), "phase or random",
               class = "opal_verb_value")
  some <- parameter_values(cfg, "recruitment_deviation", years = 2003, random = TRUE)
  expect_error(s301_quiet(opal_setup(some, engine = "event_walk")), class = "opal_stage_random_effects")
  expect_message(parameter_values(cfg, "steepness", random = TRUE), "Add estimate = TRUE",
                 class = "opal_verb_random_fixed")
  expect_no_message(parameter_values(cfg, "steepness", random = FALSE))
  expect_no_message(parameter_values(cfg, "recruitment_deviation", random = TRUE))
})

test_that("a random effect that is not a deviation is said, and needs a prior", {
  cfg <- usable_config()
  expect_message(random <- parameter_values(cfg, "B0", random = TRUE), "'B0' is not a deviation",
                 class = "opal_verb_random_prior")
  # B0 has a prior here, which is its density.
  expect_s3_class(s301_object(random), "opal_obj")
  refused <- function(cfg, parameter, engine = "event_walk") {
    error <- expect_error(s301_quiet(opal_setup(cfg, engine = engine)),
                          class = "opal_setup_random_density")
    text <- conditionMessage(error)
    expect_match(text, sprintf("'%s' is a random effect without a density", parameter), fixed = TRUE)
    code <- regmatches(text, regexpr("cfg <- parameter_values\\([^)]*\\)", text))
    s301_quiet(eval(parse(text = code)))
    expect_false(any(cfg$parameters$random[cfg$parameters$parameter == parameter]))
  }
  free <- priors(random, "B0", prior = "none")
  for (engine in c("event_walk", "0.2.0")) refused(free, "B0", engine)
  refused(priors(random, "B0", prior = "normal", par1 = 800, par2 = 100, lambda = 0), "B0")
  # A prior that is there needs its weight, by the call in the message.
  for (off in list(weights(random, "prior", use = FALSE), weights(random, "prior", lambda = 0))) {
    refused(off, "B0")
    text <- conditionMessage(expect_error(s301_quiet(opal_setup(off, engine = "event_walk"))))
    call <- regmatches(text, regexpr("weights\\(cfg[^)]*\\)", text))
    expect_no_match(text, "priors(cfg", fixed = TRUE)
    expect_s3_class(s301_object(eval(parse(text = call), list(cfg = off), asNamespace("opal"))), "opal_obj")
  }
  steepness <- s301_quiet(parameter_values(cfg, "steepness", estimate = TRUE, random = TRUE))
  refused(priors(steepness, "steepness", prior = "none"), "steepness")
  # Catchability is integrated out with a flat prior on its logarithm, when it has no other.
  expect_message(q <- parameter_values(s301_random(cfg), "catchability", random = TRUE),
                 "flat prior on its logarithm", class = "opal_verb_random_prior")
  q <- s301_object(priors(q, "catchability", prior = "none"))
  expect_setequal(q$random, c("rdev_est", "log_cpue_q"))
  # Deviations have their own density, a fixed row needs none, and an import stays as it is.
  deviations <- priors(s301_random(cfg), "recruitment_deviation", prior = "none")
  expect_s3_class(s301_object(deviations), "opal_obj")
  fixed <- s301_quiet(parameter_values(free, "B0", estimate = FALSE))
  expect_s3_class(s301_object(fixed), "opal_obj")
  legacy <- priors(s301_quiet(parameter_values(usable_config(preset = "legacy"), "B0", random = TRUE)),
                   "B0", prior = "none")
  expect_s3_class(s301_object(legacy), "opal_obj")
})

test_that("a configuration given too early gets the calls that are missing", {
  cfg <- usable_config()
  setup <- s301_quiet(opal_setup(cfg))
  run <- function(expr, text) {
    error <- expect_error(expr, class = "opal_object_steps")
    expect_match(conditionMessage(error), paste0("Run ", text, ","), fixed = TRUE)
    s301_quiet(eval(parse(text = text), list(cfg = cfg, setup = setup), asNamespace("opal")))
  }
  expect_false(is.null(run(opal_fit(cfg), "opal_fit(opal_obj(opal_setup(cfg)))")$fit$opt))
  expect_false(is.null(run(opal_fit(setup), "opal_fit(opal_obj(setup))")$fit$opt))
  expect_s3_class(run(opal_obj(cfg), "opal_obj(opal_setup(cfg))"), "opal_obj")
  # Functions that take an object say how to make one.
  for (fn in list(opal_build, opal_check, opal_rtmb, opal_mcmc, opal_report, opal_estimates)) {
    for (given in c("cfg", "setup")) {
      error <- expect_error(fn(get(given)), class = "opal_object_steps")
      code <- regmatches(conditionMessage(error),
                         regexpr("x <- opal_obj\\((?:[^()]|\\((?:[^()]|\\([^()]*\\))*\\))*\\)",
                                 conditionMessage(error), perl = TRUE))
      expect_s3_class(s301_quiet(eval(parse(text = code), list(cfg = cfg, setup = setup),
                                      asNamespace("opal"))), "opal_obj")
    }
  }
  # A model that the engine of 0.2.0 cannot run.
  local_mocked_bindings(.opal_adapter_limits = function(cfg) "a reason")
  expect_error(opal_fit(cfg), "opal_setup(cfg, engine = \"event_walk\")", fixed = TRUE)
})

test_that("the printed comparison has what compares the models, and the data frame all", {
  cfg <- usable_config()
  one <- s301_fit(cfg)
  two <- s301_fit(s301_quiet(weights(cfg, "index", lambda = 0.5)))
  both <- s301_quiet(opal_compare(one = one, two = two))
  expect_true(all(c("fn_evals", "attach_retried", "convergence", "engine") %in% names(both)))
  shown <- utils::capture.output(print(both))
  header <- grep("objective", shown, value = TRUE)[1L]
  expect_identical(strsplit(trimws(header), " +")[[1L]],
                   c("fit", "objective", "delta", "n_par", "check_passed", "max_gradient", "differs"))
  expect_false(anyNA(both$delta))
  # The note on `delta` stands with the table.
  expect_match(shown, "`delta` is not only a difference in fit", fixed = TRUE, all = FALSE)
  expect_match(shown, sprintf("(%d more columns", length(both) - 7L), fixed = TRUE, all = FALSE)
  same <- utils::capture.output(print(s301_quiet(opal_compare(a = one, b = one, parameters = TRUE))))
  expect_no_match(same, "differs")
  expect_match(same, "max_abs_par_diff", all = FALSE)
  # What was asked for is all shown.
  asked <- utils::capture.output(print(s301_quiet(opal_compare(a = one, what = "diagnostics"))))
  expect_match(asked, "fn_evals", all = FALSE)
  expect_match(utils::capture.output(print(both[, c("fit", "fn_evals")])), "fn_evals", all = FALSE)
})

test_that("a posterior has readable names with natural values, or internal ones with the engine's", {
  for (cfg in mcmc_models()[c("shared", "random", "held", "opakapaka")]) {
    x <- if (inherits(cfg, "opal_config")) s301_object(cfg) else cfg
    draws <- mcmc_draws(x)
    y <- s301_quiet(opal_posterior(mcmc_attach(x, draws), probs = c(0.1, 0.5)))
    readable <- opal_derived(y, "posterior")$parameters
    internal <- opal_derived(y, "posterior", names = "internal")$parameters
    expect_equal(internal$mean, unname(colMeans(draws)))
    expect_identical(readable$label, internal$label)
    expect_identical(readable$internal, internal$parameter)
    expect_false("internal" %in% names(opal_derived(y, "posterior")))
    # Each draw as opal_estimates() would show it.
    ctx <- .opal_names_context_v7(x)
    rows <- .opal_draw_elements(x, colnames(draws), ctx)
    natural <- t(apply(draws, 1L, function(d) {
      rows$value <- d
      .opal_table_values(rows, ctx$dt)$estimate
    }))
    expect_equal(readable$mean, colMeans(natural))
    expect_equal(readable$sd, apply(natural, 2L, stats::sd))
    expect_equal(readable$q0.1, unname(apply(natural, 2L, stats::quantile, 0.1)))
    expect_identical(readable$unit, rows$unit)
  }
  b0 <- readable[readable$label == "B0", ]
  expect_equal(b0$mean, mean(exp(draws[, "log_B0"])))
  expect_error(opal_derived(y, "posterior", names = "other"), class = "opal_names_argument")
  # One of an earlier version has internal values only.
  old <- opal_derived(y, "posterior", names = "internal")
  expect_identical(.opal_posterior_shown(old), old)
  expect_error(.opal_posterior_shown(old, "readable"), "opal_posterior(x)", fixed = TRUE,
               class = "opal_names_argument")
})

test_that("rates and ages of a model with quarterly steps are per year and in years", {
  cfg <- s301_quiet(parameter_values(setup_legacy_config("io_yft"), "growth_k", estimate = TRUE))
  x <- s301_object(cfg)
  at <- .opal_draw_layout(x)$env$last.par.best
  name <- .opal_expand_parameter_names(names(at))
  values <- matrix(0, 3L, length(at), dimnames = list(NULL, name))
  # The engine has the logarithm of K for a step.
  k <- cfg$parameters$init[cfg$parameters$parameter == "growth_k"]
  values[, "log_k"] <- log(k / 4 * c(0.9, 1, 1.1))
  out <- .opal_posterior_readable(x, values, 0.5)
  out <- out[out$label == "growth_k", ]
  expect_equal(c(out$mean, out$q0.5), c(k, k))
  expect_equal(out$sd, 0.1 * k)
  expect_match(out$unit, "yr")
})

test_that("nothing is said where there is nothing to say, and an unbuilt object has its number", {
  expect_no_match(s301_conditions(fit <- opal_fit(s301_object(usable_config()), newton_steps = 5))$text,
                  "estimable")
  expect_no_match(as.character(fit$fit$estimability$status), "error")
  withr::with_options(list(opal.verbose = 1L), expect_match(
    s301_conditions(opal_check(fit))$text, "All parameters are estimable", all = FALSE))
  # A call of one's own is answered.
  expect_message(check_estimability(opal_rtmb(fit, fresh = TRUE)), "All parameters are estimable")
  for (engine in c("event_walk", "0.2.0")) {
    for (cfg in list(usable_config(), s301_random(usable_config()), s301_config())) {
      x <- s301_object(cfg, engine = engine)
      built <- s301_quiet(opal_build(x))
      expect_null(x$build)
      expect_identical(summary(x)$parameters, length(built$build$active_names))
      expect_no_match(utils::capture.output(print(x)), "NA")
    }
  }
  inputs <- opaka_quickstart_inputs()
  open <- opal_obj(inputs$data, inputs$parameters)
  expect_identical(summary(open)$parameters, NA_integer_)
  expect_output(print(open), "Active parameters: not known before opal_build()", fixed = TRUE)
})

test_that("a wrong name or key of a parameter gets the right one", {
  cfg <- usable_config()
  for (verb in list(function(...) parameter_values(..., init = 1),
                    function(...) priors(..., prior = "none"))) {
    said <- function(...) conditionMessage(expect_error(verb(cfg, ...)))
    expect_match(said("h"), "Use 'steepness'.", fixed = TRUE)
    expect_match(said("log_B0"), "'log_B0' is the engine's name of 'B0'", fixed = TRUE)
    expect_match(said("rdev_est[2]"), "engine's name of 'recruitment_deviation'", fixed = TRUE)
    expect_match(said("rdev_y"), "engine's name of 'recruitment_deviation'", fixed = TRUE)
    expect_match(said("par_sel"), "engine's name of 'selectivity'", fixed = TRUE)
    expect_match(said("init_rdev_a"),
                 "'init_rdev_a' is the engine's name of 'initial_deviation', which this configuration does not have",
                 fixed = TRUE)
    expect_match(said("l50"), "use \"selectivity\" with slot = \"l50\"", fixed = TRUE)
    expect_match(said("a50"), "use \"selectivity\" with slot = \"a50\"", fixed = TRUE)
    expect_match(said("steepnes"), "The nearest name is 'steepness'.", fixed = TRUE)
    expect_match(said("zzzzzzzzzzzz"), "There are 'B0', 'steepness'", fixed = TRUE)
    expect_match(said("selectivity", target = "a"), "Use version = \"a\" in place of `target`", fixed = TRUE)
    expect_match(said("selectivity", target = c("a", "srv")), "version = c(\"a\", \"srv\")", fixed = TRUE)
    expect_match(said("index_creep", version = "cpue"), "Use target = \"cpue\"", fixed = TRUE)
    expect_match(said("selectivity", version = "b"), "It has the versions 'a' and 'srv'.", fixed = TRUE)
  }
  expect_true(all(.opal_common_names %in% .opal_parameter_spec$parameter))
})

test_that("biology() says which name is wrong", {
  call <- function(...) {
    inputs <- utils::modifyList(list(
      natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0), growth_cv = 0.1,
      maturity = c(length_50 = 50, length_95 = 60), length_weight = c(a = 1e-5, b = 3),
      steepness = 0.8), list(...))
    conditionMessage(expect_error(do.call(biology, inputs), class = "opal_config_biology"))
  }
  expect_match(call(growth = c(Linf = 100, K = 0.2, t0 = 0)), "`K` is not one of these names", fixed = TRUE)
  expect_match(call(growth = list(linf = 100, K = 0.2, t0 = 0)), "`linf` and `K` are not among", fixed = TRUE)
  expect_match(call(length_weight = c(A = 1e-5, b = 3)), "`A` is not one of these names", fixed = TRUE)
  expect_match(call(maturity = c(L50 = 50, L95 = 60)), "`L50` and `L95` are not among", fixed = TRUE)
  # Where the names are right, or there are none, nothing is said of them.
  expect_no_match(call(growth = c(Linf = 100, k = -1, t0 = 0)), "these names")
  expect_no_match(call(growth = c(100, 0.2, 0)), "these names")
  expect_no_match(call(maturity = 1.5), "these names")
  expect_no_match(call(maturity = data.frame(x = 1, value = 1)), "these names")
})

test_that("the content of a saved file names the function that reads it", {
  file <- withr::local_tempfile(fileext = ".rds")
  x <- s301_object(usable_config())
  opal_save(x, file)
  for (fn in list(opal_fit, opal_build, summary.opal_obj, opal_estimates)) {
    expect_error(fn(readRDS(file)), "opal_read(file)", fixed = TRUE, class = "opal_obj_saved_file")
  }
  expect_error(opal_build(list(a = 1)), "Invalid or unsupported opal_obj schema")
})

test_that("a theta at its upper bound gets advice that helps, not wider bounds", {
  at <- function(parameter, bound, engine) {
    data.frame(parameter = engine, label = parameter, bound = bound, bound_value = 9, value = 9)
  }
  rows <- function(parameter, target, engine) {
    data.frame(engine_name = engine, parameter = parameter, target = target, kind = NA, mu = NA, s = NA,
               value = 1, unit = NA_character_)
  }
  named <- rbind(rows("length_comp_theta", "a", "log_lf_tau[1]"),
                 rows("length_comp_theta", "srv", "log_lf_tau[2]"), rows("B0", NA, "log_B0"))
  local_mocked_bindings(.opal_named_rows = function(x) list(rows = named, dt = 1))
  text <- function(at_bounds) {
    conditionMessage(.opal_at_bounds_warning(at_bounds, v7 = TRUE,
                                             theta = .opal_theta_at_upper(NULL, at_bounds)))
  }
  one <- at("theta", "upper", "log_lf_tau[1]")
  expect_match(text(one), paste("At theta = 8103, its upper bound, the Dirichlet-multinomial for the length",
                                "samples of 'a' has the variance of a multinomial, to within 0.1%"), fixed = TRUE)
  # A value at the bound does not show that there is no optimum further up.
  expect_match(text(one), "parameter_values(cfg, \"length_comp_theta\", target = \"a\", upper = 81000), fit again",
               fixed = TRUE)
  expect_no_match(text(one), "no finite optimum|do not help")
  expect_match(text(one), paste(
    "parameter_values(cfg, \"length_comp_theta\", target = \"a\", init = 8103, estimate = FALSE)"),
    fixed = TRUE)
  expect_match(text(one), "weights(cfg, \"length_composition\", distribution = \"multinomial\")",
               fixed = TRUE)
  expect_no_match(text(one), "widen")
  # Two of them, and another parameter, which keeps the usual advice.
  all <- rbind(one, at("theta", "upper", "log_lf_tau[2]"), at("B0", "lower", "log_B0"))
  expect_match(text(all), "target = c(\"a\", \"srv\")", fixed = TRUE)
  expect_match(text(all), "fix the other parameter or change its bounds", fixed = TRUE)
  # Below the default bound a wider one can help.
  low <- transform(one, bound_value = log(12))
  expect_null(.opal_theta_at_upper(NULL, low))
  expect_match(text(low), "widen the bounds", fixed = TRUE)
  # At its lower bound it is as any other.
  expect_null(.opal_theta_at_upper(NULL, at("theta", "lower", "log_lf_tau[1]")))
  expect_match(text(at("theta", "lower", "log_lf_tau[1]")), "widen the bounds", fixed = TRUE)
})

test_that("the calls for a theta at its bound work on a configuration", {
  cfg <- setup_legacy_config("opakapaka")
  fixed <- s301_quiet(parameter_values(cfg, "length_comp_theta", target = c("fleet_1", "fleet_3"),
                                       init = 8103, estimate = FALSE))
  other <- s301_quiet(weights(cfg, "length_composition", distribution = "multinomial"))
  higher <- s301_quiet(parameter_values(cfg, "length_comp_theta", target = c("fleet_1", "fleet_3"),
                                        upper = 81000))
  for (model in list(fixed, other, higher)) {
    expect_s3_class(s301_quiet(opal_setup(model, engine = "event_walk")), "opal_setup")
  }
  expect_identical(unique(other$likelihood$distribution[other$likelihood$component ==
                                                          "length_composition"]), "multinomial")
})

test_that("the advice to use the engine of 0.2.0 says what is different there", {
  text <- function(cfg) {
    conditionMessage(expect_error(opal_project(s301_object(cfg)), class = "opal_engine_unsupported"))
  }
  expect_match(text(usable_config()), "another model, with other rules", fixed = TRUE)
  expect_no_match(text(usable_config()), "default rows")
  legacy <- usable_config(preset = "legacy")
  expect_no_match(text(legacy), "another model")
  legacy$outputs$adreport[5] <- TRUE
  expect_match(text(legacy), "default rows of cfg$outputs", fixed = TRUE)
  expect_no_match(text(legacy), " $|  ")
})
