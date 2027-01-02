# Points of a profile on the new engine, and what a user reads of them (#301, part C1).

test_that("a stored point says where the whole one is", {
  fit <- s301_fit(profile_config())
  x <- profile_quiet(fit, "B0", 812.4)
  stored <- x$derived$profile$result$fits[[1]]
  for (f in list(opal_report, opal_check, opal_estimates, opal_fit, validate_opal_obj,
                 function(p) opal_save(p, tempfile()), function(p) opal_compare(fit, p),
                 function(p) init_from(fit$config, p), opal_data_weights, check_estimability,
                 function(p) get_bounds(p, NULL), opal_compare, opal_mcmc, plot_cpue, opal_osa,
                 function(p) plot_cpue(list(fit, p)),
                 function(p) opal_grid(p, list(a = fit$config)))) {
    expect_error(f(stored), "opal_derived(x, name)$fits", fixed = TRUE, class = "opal_stored_point")
  }
  expect_identical(capture.output(print(summary(stored))), capture.output(print(stored)))
  text <- capture.output(print(stored))
  expect_length(text, 2L)
  expect_match(text[1], "holds B0 = 812.4.", fixed = TRUE)
  # What describes the configuration is that of the fit, also when it has changed since.
  x$configuration$outputs_id <- "another"
  expect_identical(.opal_point_whole(stored, x)$configuration, x$configuration)
})

test_that("a change of a point's model is refused with advice that keeps what is held", {
  fit <- s301_fit(profile_config())
  point <- profile_of(fit, "B0", 812.4)$fits[[1]]
  error <- expect_error(opal_update(point, map = list()), class = "opal_update_configured")
  expect_match(conditionMessage(error), "without what is held (B0 = 812.4)", fixed = TRUE)
  expect_match(conditionMessage(error), "run opal_profile() again", fixed = TRUE)
  expect_no_match(conditionMessage(expect_error(opal_update(fit, map = list()))), "profile")
  changed <- point
  changed$parameters$log_h <- 0
  expect_error(validate_opal_obj(changed), "without what is held (B0 = ", fixed = TRUE)
})

test_that("stored points get the present names with the object that has them", {
  # A prior on a deviation has its name in the engine's inputs too.
  cfg <- profile_config()
  k <- which(cfg$parameters$parameter == "recruitment_deviation")[5]
  cfg$parameters$prior[k] <- "normal"
  cfg$parameters[k, c("prior_par1", "prior_par2")] <- list(0, 1)
  fit <- s301_quiet(opal_check(s301_fit(cfg)))
  expect_true("rdev_est" %in% fit$engine_inputs$priors$parameter)
  x <- profile_quiet(fit, "recruitment_deviation[2003]", c(0.1, 0.2))
  whole <- opal_derived(x, "profile")
  # As stored while the engine had another name: the object, its points and their record.
  former <- names_former(fit)
  former$derived$profile <- x$derived$profile
  record <- former$derived$profile
  record$result$fits <- lapply(whole$fits, function(p) .opal_point_store(names_former(p)))
  record$identity <- former$identity
  record$payload_id <- .opal_obj_hash(record[setdiff(names(record), "payload_id")])
  former$derived$profile <- record
  expect_true("rdev_y" %in% names(record$result$fits[[1]]$parameters))
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(format = "opal_obj", version = 1L, object = former,
               checksum = .opal_obj_hash(former)), file)
  back <- opal_derived(s301_quiet(opal_read(file)), "profile")
  for (i in 1:2) {
    expect_silent(validate_opal_obj(back$fits[[i]], results = TRUE))
    expect_identical(back$fits[[i]]$identity, whole$fits[[i]]$identity)
    expect_identical(back$fits[[i]]$pinned, whole$fits[[i]]$pinned)
  }
})

test_that("a point passes only if each of its checks does", {
  fit <- s301_fit(profile_config(), newton_steps = 5L)
  at <- exp(as.numeric(fit$fit$parameters$log_B0) + 0.1)
  passes <- function(...) profile_of(fit, "B0", at, ...)$table$passes
  expect_true(passes(fit_args = list(newton_steps = 5L)))
  # The optimiser has not converged, though the Newton steps end at the optimum.
  expect_false(passes(fit_args = list(control = list(iter.max = 1), newton_steps = 5L)))
  # It has converged by its own rule, with a gradient that is too large.
  loose <- profile_of(fit, "B0", at, fit_args = list(control = list(rel.tol = 1e-2), n_passes = 1L,
                                                     newton_steps = 0L))
  expect_identical(loose$fits[[1]]$fit$opt$convergence, 0L)
  expect_gt(loose$table$max_gradient_kkt, 1e-3)
  expect_true(opal_diagnose(loose$fits[[1]])$passes)
  expect_false(loose$table$passes)
  local_mocked_bindings(opal_diagnose = function(x) list(passes = FALSE))
  expect_false(passes(fit_args = list(newton_steps = 5L)))
})

test_that("a plot is labelled with the estimate, and a point has no results of its fit", {
  fit <- s301_quiet(opal_check(s301_fit(profile_config())))
  x <- profile_quiet(fit, "B0", 800, name = "first")
  x <- profile_quiet(x, "recruitment_deviation[2003]", 0.1, name = "second")
  labels <- plot_opal_profile(x, "second")$labels
  expect_identical(labels$x, "recruitment_deviation[2003]")
  expect_identical(labels$y, "Change in penalised objective")
  # The name that was given, and the unit.
  shared <- profile_quiet(fit, "recruitment_deviation[2004]", 0.1)
  shared$derived$profile$result$unit <- "t"
  local({
    local_mocked_bindings(opal_derived = function(x, name, names) x$derived[[name]]$result)
    expect_identical(plot_opal_profile(shared)$labels$x, "recruitment_deviation[2004] (t)")
  })
  expect_null(labels$subtitle)
  point <- opal_derived(x, "second")$fits[[1]]
  expect_length(point$derived, 0L)
  expect_length(point$validation, 0L)
  # Also before it is fitted.
  pinned <- .opal_pin(x, .opal_profile_estimate(x, "B0", 800), 1L)
  expect_length(c(pinned$derived, pinned$validation), 0L)
  # 0.2.0's plot is labelled as before.
  old <- s301_fit(s301_object(profile_config(), engine = "0.2.0"))
  old <- profile_quiet(old, "log_B0", old$fit$parameters$log_B0)
  expect_identical(plot_opal_profile(old)$labels$x, "log_B0[1]")
  expect_null(plot_opal_profile(old)$labels$subtitle)
})

test_that("an estimate with a unit has it in every result (#301)", {
  # Without a fecundity of its own spawning output is biomass, in tonnes.
  bio <- biology(
    natural_mortality = 0.2, growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5),
    growth_cv = c(0.1, 0.12), maturity = c(age_50 = 2, age_95 = 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 6)
  cfg <- engine_config(bio)
  cfg$parameters$estimate <- cfg$parameters$parameter %in% c("B0", "catchability")
  fit <- s301_fit(cfg)
  e <- opal_estimates(fit, sdreport = FALSE)
  unit <- e$unit[e$label == "B0"]
  expect_identical(unit, "t")
  at <- signif(e$estimate[e$label == "B0"] * 1.1, 4)
  x <- profile_quiet(fit, "B0", at)
  held <- sprintf("B0 = %s t", format(signif(at, 5)))
  expect_identical(plot_opal_profile(x)$labels$x, "B0 (t)")
  expect_output(print(opal_derived(x, "profile")$fits[[1]]), held, fixed = TRUE)
  expect_output(print(x$derived$profile$result$fits[[1]]), held, fixed = TRUE)
  expect_error(opal_profile(fit, "B0", 1e-6), " t, its bounds", fixed = TRUE)
  below <- s301_conditions(.opal_inform_profile(
    list(table = data.frame(value = at, delta = -1, objective = 1, error = NA,
                                   max_gradient_kkt = 0, passes = TRUE), labels = "B0",
         unit = unit), "profile", random = FALSE))
  expect_match(below$text, paste0(" = ", format(signif(at, 5)), " t the objective"), fixed = TRUE)
  expect_match(below$text, "newton_steps", fixed = TRUE)
  # With random effects opal_fit() takes no Newton steps.
  below <- s301_conditions(.opal_inform_profile(
    list(table = data.frame(value = at, delta = -1, objective = 1, error = NA,
                                   max_gradient_kkt = 0, passes = TRUE), labels = "B0",
         unit = unit), "profile", random = TRUE))
  expect_no_match(below$text, "newton_steps", fixed = TRUE)
})

test_that("a point in which no fixed effect is left can be read, and says so (#301)", {
  cfg <- s301_random(s301_lognormal(
    s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1, preset = "legacy"),
    "B0", 800, 0.5))
  fit <- s301_fit(cfg, newton_steps = 0L)
  point <- profile_of(fit, "B0", 800)$fits[[1]]
  e <- s301_quiet(opal_estimates(point))
  # The random deviations are left, with their standard errors.
  expect_match(e$label, "^recruitment_deviation")
  expect_true(all(is.finite(e$se)))
  both <- s301_quiet(opal_compare(fit = fit, point = point, parameters = TRUE))
  expect_identical(both$n_par, c(1L, 0L))
  refused <- function(name) conditionMessage(expect_error(
    opal_profile(point, name, 1), class = "opal_profile_parameter"))
  expect_match(refused("foo"), "no fixed effect is estimated in this point of a profile",
               fixed = TRUE)
  expect_match(refused("log_B0"), "`log_B0` is 'B0', held by this point of a profile", fixed = TRUE)
  # Only a point says what it holds.
  expect_identical(summary(point)$held, "B0 = 800")
  expect_false("held" %in% names(summary(fit)))
  expect_false("held" %in% names(summary(s301_object(cfg, engine = "0.2.0"))))
})

test_that("small things of a profile (#301)", {
  fit <- s301_fit(profile_config())
  x <- profile_quiet(fit, "B0", 800)
  point <- opal_derived(x, "profile")$fits[[1]]
  # The message on what was held is for a row that is estimated again.
  held <- function(cfg) s301_said(init_from(cfg, point), "init_from_held")
  expect_length(held(fit$config), 1L)
  expect_length(held(s301_quiet(parameter_values(fit$config, "B0", estimate = FALSE))), 0L)
  # An element that a user added to the object does no harm to the points.
  x$extra <- "ok"
  whole <- opal_derived(x, "profile")$fits[[1]]
  expect_false(anyNA(names(whole)))
  expect_silent(validate_opal_obj(whole))
  for (call in list(function() opal_jitter(fit, 1, parameters = "rdev_y", names = "internal"),
                    function() opal_jitter(fit, 1, scale = c(rdev_y = 0.1), names = "internal"))) {
    expect_error(call(), "on the new engine `rdev_y` is `rdev_est`", fixed = TRUE)
  }
  # The arguments of the fits are checked before the values, as before.
  old <- s301_fit(s301_object(profile_config(), engine = "0.2.0"))
  expect_error(opal_profile(old, "log_B0", -999, fit_args = list(check = TRUE)), "cannot override")
})

test_that("the results show the bound that is held for one given as it is printed (#301)", {
  cfg <- s301_quiet(parameter_values(profile_config(), "B0", lower = 350.123456))
  fit <- s301_fit(cfg)
  x <- profile_quiet(fit, "B0", c(350.12, 800))
  result <- opal_derived(x, "profile")
  held <- c(350.123456, 800)
  expect_equal(result$table$value, held, tolerance = 1e-12)
  expect_equal(unique(result$components$value), held, tolerance = 1e-12)
  expect_equal(plot_opal_profile(x)$data$value, held, tolerance = 1e-12)
  point <- result$fits[[1]]
  expect_equal(point$pinned$at$value, held[1], tolerance = 1e-12)
  expect_equal(exp(as.numeric(point$fit$parameters$log_B0)), held[1], tolerance = 1e-12)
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
