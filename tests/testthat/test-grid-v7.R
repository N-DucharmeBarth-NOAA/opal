# Grids on the new engine (#301, part C).

grid_quiet <- function(...) s301_quiet(opal_grid(...))
grid_config <- function(...) s301_lognormal(
  s301_config(estimate = c("B0", "catchability"), ...), "B0", 800, 0.5)

test_that("a grid is that of 0.2.0's engine for the same models", {
  cfg <- grid_config(preset = "legacy")
  half <- cfg
  half$data$catch$value <- cfg$data$catch$value / 2
  low <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  scenarios <- list(base = cfg, half = half, low = low)
  x <- lapply(c(new = "event_walk", old = "0.2.0"), function(e) s301_object(cfg, engine = e))
  new <- grid_quiet(x$new, scenarios, fit_args = list(newton_steps = 5L))
  inputs <- lapply(scenarios, function(s) s301_setup(s, "0.2.0")$inputs)
  old <- grid_quiet(x$old, list(base = list(), half = list(data = inputs$half$data),
                                low = list(parameters = inputs$low$parameters)),
                    fit_args = list(newton_steps = 5L))
  expect_s3_class(new, "opal_grid")
  expect_identical(names(new), names(old))
  expect_equal(new$summary, old$summary, tolerance = 1e-9)
  expect_true(all(new$summary$passes))
  expect_gt(min(dist(new$summary$objective)), 1e-4)
  # Each is the fit that the configuration alone gives.
  alone <- s301_fit(low, newton_steps = 5L)
  expect_identical(new$models$low$fit$opt, alone$fit$opt)
  expect_identical(s301_target(new$models$low), s301_target(alone))
})

test_that("a scenario has the settings of x, and its own phases", {
  cfg <- grid_config()
  x <- s301_quiet(opal_obj(s301_setup(cfg), control = list(iter.max = 77),
                           makeadfun_args = list(inner.method = "BFGS"),
                           metadata = list(label = "mine")))
  x <- opal_update(x, phases = opal_phases(x, log_B0 = 2))
  phased <- s301_quiet(parameter_values(cfg, "B0", phase = 2))
  grid <- grid_quiet(x, list(plain = cfg, phased = phased))
  for (m in grid$models) {
    expect_identical(m$control, list(iter.max = 77))
    expect_identical(m$makeadfun_args, list(inner.method = "BFGS"))
    expect_identical(m$provenance$metadata, list(label = "mine"))
  }
  expect_null(grid$models$plain$phases)
  expect_identical(nrow(opal_phase_records(grid$models$phased)), 2L)
  # A fitted x, or one with another model, gives the same grid.
  again <- grid_quiet(s301_fit(x), list(plain = cfg))
  expect_identical(again$models$plain$fit$opt, grid$models$plain$fit$opt)
})

test_that("what is no configuration is refused before the first fit", {
  error <- NULL
  cfg <- grid_config()
  x <- s301_object(cfg)
  scenarios <- list(ok = cfg, a = list(), b = s301_setup(cfg))
  # An error inside a scenario is only a row of the table, so what was called is counted.
  called <- 0L
  count <- function(...) {
    called <<- called + 1L
    stop("called")
  }
  local({
    local_mocked_bindings(opal_setup = count, opal_fit = count)
    error <<- expect_error(opal_grid(x, scenarios), class = "opal_grid_scenarios")
  })
  expect_identical(called, 0L)
  expect_match(conditionMessage(error), "'a' and 'b' are not", fixed = TRUE)
  # The example runs.
  low <- parameter_values(x$config, "steepness", init = 0.7)
  expect_s3_class(low, "opal_config")
  # A point of a profile, whose scenarios would not have what it holds.
  point <- x
  point$pinned <- list(at = data.frame(label = "B0", value = 800))
  local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
  expect_error(opal_grid(point, list(a = cfg)), "is a point of a profile", class = "opal_grid_point")
  # One configuration in place of the list; an unknown argument of the fit.
  expect_error(opal_grid(x, cfg), "is one configuration", class = "opal_grid_scenarios")
  expect_error(opal_grid(x, list(a = cfg), fit_args = list(n_pass = 1)), "'n_pass'", fixed = TRUE)
  # Configurations for 0.2.0's engine.
  old <- s301_object(cfg, engine = "0.2.0")
  for (scenarios in list(list(a = cfg), list(base = list(), a = cfg), cfg)) {
    expect_error(opal_grid(old, scenarios), class = "opal_grid_scenarios")
  }
  expect_error(opal_grid(old, list(a = cfg)), "engine = \"event_walk\"", fixed = TRUE)
  # The errors of every grid stay.
  expect_error(opal_grid(x, list(cfg)), "names")
  expect_error(opal_grid(x, list(a = cfg), fit_args = list(check = FALSE)), "cannot override")
})

test_that("a scenario that cannot be set up or fitted is a row with its error", {
  cfg <- grid_config()
  bad <- cfg
  bad$parameters$init[bad$parameters$parameter == "B0"] <- -5
  grid <- grid_quiet(s301_object(cfg), list(bad = bad, good = cfg))
  expect_match(grid$summary$error[1], "'B0'", fixed = TRUE)
  expect_identical(grid$summary$passes, c(FALSE, TRUE))
  expect_null(grid$models$bad)
  expect_identical(names(grid$models), c("bad", "good"))
})

test_that("a model in which nothing is estimated is evaluated and checked", {
  fixed <- s301_config(estimate = character())
  random <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  cfg <- grid_config()
  dir <- withr::local_tempdir()
  run <- function() grid_quiet(s301_object(cfg), list(fixed = fixed, random = random), dir)
  grid <- run()
  expect_true(all(is.na(grid$summary$error)))
  expect_identical(grid$summary$passes, c(TRUE, TRUE))
  for (name in names(grid$models)) {
    m <- grid$models[[name]]
    x <- s301_quiet(opal_build(s301_object(list(fixed = fixed, random = random)[[name]])))
    expect_equal(grid$summary$objective[match(name, grid$summary$model)],
                 as.numeric(opal_rtmb(x)$fn(numeric())), tolerance = 1e-10)
    expect_length(m$fit$opt$par, 0L)
    metrics <- m$validation$fit$metrics
    expect_identical(metrics$status, "converged")
    expect_identical(c(metrics$max_gradient, metrics$max_gradient_kkt), c(0, 0))
    expect_silent(validate_opal_obj(m, results = TRUE))
  }
  expect_true(all(run()$summary$reused))
  # The check is done with the arguments given for it.
  loose <- grid_quiet(s301_object(cfg), list(fixed = fixed),
                      fit_args = list(check_args = list(catch_tolerance = 0.5)))
  expect_identical(loose$models$fixed$validation$fit$settings$catch_tolerance, 0.5)
  # A model that is not sound does not pass because it has no gradient.
  much <- fixed
  much$data$catch$value <- 100 * much$data$catch$value
  grid <- grid_quiet(s301_object(cfg), list(much = much))
  expect_false(grid$summary$passes)
  # Its reported quantities have values and no standard errors, and the text says why (#303).
  fixed$outputs$adreport[5] <- TRUE
  said <- s301_said(grid <- opal_grid(x, list(fixed = fixed)), "outputs_no_se")
  expect_match(said, "nothing is estimated in this model", fixed = TRUE)
  table <- opal_derived(grid$models$fixed, "outputs")
  expect_equal(table$value[table$quantity == "spawning_biomass"],
               opal_report(grid$models$fixed)$spawning_output)
  expect_true(all(is.na(table$se)))
  # Elsewhere such a model is an error as before.
  expect_error(opal_fit(s301_object(fixed)), class = "opal_fit_nothing_estimated")
  expect_error(opal_attach_fit(s301_object(fixed), list(par = numeric(), objective = 0,
                                                        convergence = 0L)),
               class = "opal_fit_nothing_estimated")
})

test_that("a checkpoint is one of the same model, settings and outputs", {
  dir <- withr::local_tempdir()
  cfg <- grid_config()
  x <- s301_object(cfg)
  reused <- function(cfg, x. = x, ...) {
    summary <- grid_quiet(x., list(a = cfg), dir, ...)$summary
    expect_identical(summary$error, NA_character_)
    summary$reused
  }
  expect_false(reused(cfg))
  expect_true(reused(cfg))
  # Who wrote a row is no other model; the outputs, phases and settings are.
  origin <- cfg
  origin$parameters$origin <- "user"
  expect_true(reused(origin))
  others <- cfg
  others$outputs$adreport[5] <- TRUE
  expect_false(reused(others))
  expect_false(reused(s301_quiet(parameter_values(cfg, "B0", phase = 2))))
  expect_false(reused(cfg, opal_update(x, control = list(iter.max = 99))))
  expect_false(reused(cfg, fit_args = list(newton_steps = 1L)))
  expect_false(reused(cfg, resume = FALSE))
  expect_length(list.files(dir), 5L)
  # Of another version of the engine it is not used.
  local({
    local_mocked_bindings(.opal_engine_signature = function() "another")
    expect_false(reused(cfg))
  })
  # What is reused has the scenario's rows and the metadata of `x`.
  labelled <- opal_update(x, metadata = list(label = "new"))
  again <- grid_quiet(labelled, list(a = origin), dir)
  expect_true(again$summary$reused)
  expect_identical(again$models$a$provenance$metadata$label, "new")
  expect_identical(again$models$a$config$parameters$origin, origin$parameters$origin)
  expect_silent(validate_opal_obj(again$models$a, results = TRUE))
  # It is found without building the model.
  local({
    local_mocked_bindings(opal_build = function(...) stop("built"), opal_fit = function(...) stop())
    expect_true(reused(cfg))
  })
  # The file of another scenario, also with its key written over, and one that is not valid.
  low <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  two <- withr::local_tempdir()
  files <- lapply(list(cfg, low), function(s) {
    before <- list.files(two, full.names = TRUE)
    grid_quiet(x, list(a = s), two)
    setdiff(list.files(two, full.names = TRUE), before)
  })
  refused <- function(saved) {
    saveRDS(saved, files[[1]])
    grid_quiet(x, list(a = cfg), two)$summary$error
  }
  own <- readRDS(files[[1]])
  other <- readRDS(files[[2]])
  text <- refused(other)
  expect_match(text, "Invalid grid checkpoint '", fixed = TRUE)
  expect_match(text, basename(files[[1]]), fixed = TRUE)
  expect_match(text, "resume = FALSE", fixed = TRUE)
  other$key <- own$key
  expect_match(refused(other), "Invalid grid checkpoint")
  # The same model, fitted with other settings.
  changed <- own
  changed$key <- "another"
  expect_match(refused(changed), "Invalid grid checkpoint")
  changed <- own
  changed$model$parameters$log_h <- 0
  changed$payload_id <- .opal_obj_hash(changed$model)
  expect_match(refused(changed), "Invalid grid checkpoint")
  expect_match(refused(1), "Invalid grid checkpoint")
  expect_identical(refused(own), NA_character_)
  # A changed file is an error of its row.
  for (file in list.files(dir, full.names = TRUE)) {
    saved <- readRDS(file)
    saved$model$fit$opt$objective <- 1
    saveRDS(saved, file)
  }
  expect_match(grid_quiet(x, list(a = cfg), dir)$summary$error, "Invalid grid checkpoint")
})

test_that("a text of the set-up that scenarios share is given once", {
  cfg <- grid_config()
  low <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  x <- s301_object(cfg)
  local_mocked_bindings(opal_setup = local({
    real <- opal_setup
    function(cfg, ...) {
      own <- cfg$parameters$init[cfg$parameters$parameter == "steepness"]
      message("the same")
      message("its own ", own)
      warning("a warning")
      suppressMessages(real(cfg, ...))
    }
  }))
  # With warnings as errors none is held back: each scenario fails, not the first only.
  strict <- withr::with_options(list(warn = 2), suppressMessages(
    opal_grid(x, list(a = cfg, b = cfg))))
  expect_match(strict$summary$error, "a warning", all = TRUE)
  said <- s301_conditions(opal_grid(x, list(a = cfg, b = cfg, c = low)))
  # Each scenario is named before what it says.
  names <- which(said$class == "opal_grid_scenario")
  expect_identical(trimws(said$text[names]),
                   sprintf("opal_grid(): scenario '%s' (%d of 3)", c("a", "b", "c"), 1:3))
  expect_identical(names[1], 1L)
  count <- function(text) sum(grepl(text, said$text, fixed = TRUE))
  expect_identical(count("the same"), 1L)
  expect_identical(count("a warning"), 1L)
  expect_identical(count("its own"), 2L)
})

test_that("a directory that takes no file is refused at once, and a lost file loses no fit", {
  cfg <- grid_config()
  x <- s301_object(cfg)
  old <- s301_object(cfg, engine = "0.2.0")
  file <- withr::local_tempfile()
  writeLines("a", file)
  dir <- withr::local_tempdir()
  called <- 0L
  local({
    local_mocked_bindings(opal_fit = function(...) {
      called <<- called + 1L
      stop("fitted")
    })
    for (wrong in list(file, "", character(), c(dir, dir), 123, NA_character_, TRUE)) {
      expect_error(opal_grid(x, list(a = cfg), wrong), class = "opal_grid_directory")
      expect_error(opal_grid(old, list(a = list()), wrong), class = "opal_grid_directory")
    }
  })
  expect_identical(called, 0L)
  expect_true(file.exists(file))
  # The directory goes while the model is fitted.
  local_mocked_bindings(opal_fit = local({
    real <- opal_fit
    function(...) {
      out <- real(...)
      unlink(dir, recursive = TRUE)
      out
    }
  }))
  for (one in list(list(x, cfg), list(old, list()))) {
    if (!dir.exists(dir)) dir.create(dir)
    said <- s301_conditions(grid <- opal_grid(one[[1]], list(a = one[[2]]), dir))
    expect_match(said$text[said$class == "opal_grid_checkpoint"], "scenario 'a' could not be written",
                 fixed = TRUE)
    expect_true(grid$summary$passes)
    expect_s3_class(grid$models$a, "opal_obj")
  }
})

test_that("a grid prints its table, and stores no configuration twice", {
  cfg <- grid_config()
  bad <- cfg
  bad$parameters$init[bad$parameters$parameter == "B0"] <- -5
  grid <- grid_quiet(s301_object(cfg), list(good = cfg, bad = bad))
  expect_identical(names(grid$settings), c("fit_args", "directory"))
  text <- withr::with_options(list(width = 200), capture.output(print(grid)))
  expect_identical(text[1], "<opal_grid> 2 scenarios, 1 passed the fit check")
  expect_length(text, 4L)
  one <- capture.output(print(grid_quiet(s301_object(cfg), list(good = cfg))))
  expect_identical(one[1], "<opal_grid> 1 scenario, 1 passed the fit check")
  expect_no_match(one, "error")
  expect_error(do.call(opal_compare, grid$models), "scenario of opal_grid()", fixed = TRUE)
  # 0.2.0's scenarios are arguments, which the models do not have.
  old <- grid_quiet(s301_object(cfg, engine = "0.2.0"), list(base = list()))
  expect_identical(old$settings$scenarios, list(base = list()))
})

test_that("only the texts named are held back in a fit, and every one in a set-up", {
  give <- function(said, ...) .opal_say_once(message("a text"), said, ...)
  said <- new.env()
  expect_message(give(said), "a text")
  expect_message(give(said), "a text")
  said <- new.env()
  expect_message(give(said, every = TRUE), "a text")
  expect_no_message(give(said, every = TRUE))
})

test_that("models without a fixed effect are read and compared beside others (#301)", {
  cfg <- grid_config()
  random <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  grid <- grid_quiet(s301_object(cfg), list(
    fitted = cfg, fixed = s301_config(estimate = character()), random = random))
  expect_identical(nrow(s301_quiet(opal_estimates(grid$models$fixed))), 0L)
  e <- s301_quiet(opal_estimates(grid$models$random))
  expect_identical(e$label, sprintf("recruitment_deviation[%d]", 2001:2005))
  expect_true(all(is.finite(e$se)))
  for (reference in 1:3) {
    table <- s301_quiet(do.call(opal_compare, c(grid$models, list(parameters = TRUE,
                                                                  reference = reference))))
    expect_identical(table$n_par, c(2L, 0L, 0L))
  }
})

test_that("a checkpoint is known again when only its circumstances differ (#301)", {
  cfg <- grid_config()
  dir <- withr::local_tempdir()
  x <- s301_object(cfg)
  run <- function(x, ...) grid_quiet(x, list(a = cfg), dir, ...)
  expect_false(run(x)$summary$reused)
  # opal_fit() writes the default control on the object; and how much is printed.
  expect_true(run(s301_fit(x))$summary$reused)
  expect_true(run(x, fit_args = list(verbose = 1L))$summary$reused)
  # What the set-up recorded is that of this grid.
  mine <- cfg
  mine$parameters$origin[mine$parameters$parameter == "B0"] <- "data"
  reused <- grid_quiet(x, list(a = mine), dir)
  expect_true(reused$summary$reused)
  expect_identical(reused$models$a$configuration, s301_object(mine)$configuration)
  # A file that cannot be replaced: one warning, and the fit.
  file <- list.files(dir, full.names = TRUE)
  unlink(file)
  dir.create(file.path(file, "in"), recursive = TRUE)
  said <- s301_conditions(grid <- opal_grid(x, list(a = cfg), dir, resume = FALSE))
  expect_identical(sum(grepl("Warning|warning", said$all)), 1L)
  expect_true("opal_grid_checkpoint" %in% said$class)
  expect_true(grid$summary$passes)
  # One that cannot be read: the cause is in the error.
  unlink(file, recursive = TRUE)
  writeLines("a", file)
  expect_match(run(x)$summary$error, "Invalid grid checkpoint .* \\(.+\\)\\. Delete the file")
})

test_that("the arguments of a grid are checked before the first scenario (#301)", {
  fixed <- s301_config(estimate = character())
  x <- s301_object(grid_config())
  for (wrong in list(list(n_pass = 1L), list(bounds = list()), list(n_passes = "bad"),
                     list(newton_steps = -1), list(verbose = 9), list(control = 3),
                     list(check_args = list(x = 1)))) {
    expect_error(grid_quiet(x, list(a = fixed), fit_args = wrong), info = names(wrong))
  }
  expect_error(opal_grid(x, list(a = fixed), fit_args = list(n_passes = 2L, n_pass = 1L)),
               "Unknown arguments in `fit_args` for opal_fit(): 'n_pass'.", fixed = TRUE)
  expect_error(opal_grid(x, stats::setNames(list(fixed, fixed), c("a", NA))), "unique names")
  expect_error(opal_grid(x, s301_setup(fixed)), "is the value of opal_setup()", fixed = TRUE,
               class = "opal_grid_scenarios")
  later <- x
  later$model$scientific_version <- "opal_model_contract_v8"
  later$identity <- .opal_obj_identity(later)
  expect_error(opal_grid(later, list(a = fixed)), "different scientific model contract")
  # A bias adjustment that random deviations do not take is said here too (#361).
  low <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  low <- s301_quiet(parameter_values(low, "recruitment_bias_adjustment", init = 0.5))
  expect_length(s301_said(opal_grid(x, list(a = low)), "setup_bias_adjustment_unused"), 1L)
})

test_that("a long error is cut with a mark, and print() passes its arguments on (#301)", {
  cfg <- grid_config()
  bad <- cfg
  bad$parameters$init[bad$parameters$parameter == "B0"] <- -5
  grid <- grid_quiet(s301_object(cfg), list(good = cfg, bad = bad))
  text <- withr::with_options(list(width = 200), capture.output(print(grid, digits = 3)))
  expect_match(text[4], "[.]{3}$")
  objective <- grid$summary$objective[1]
  expect_match(text[3], format(objective, digits = 3), fixed = TRUE)
  expect_no_match(text[3], format(objective, digits = 7), fixed = TRUE)
})

test_that("rules on length bins are not compared in a model without them (#301)", {
  cfg <- s301_no_grid(grid_config())
  other <- setting(cfg, "length_grid_tails", "renormalise")
  fits <- lapply(list(a = cfg, b = other), function(cfg) s301_attach(cfg))
  expect_false(any(grepl("length", names(.opal_rules_of_v7(fits$a)))[1:2]))
  expect_no_match(paste(capture.output(print(s301_quiet(do.call(opal_compare, fits)))), collapse = " "),
                  "length grid tails", fixed = TRUE)
})

test_that("a start that is for no scenario is said before the first fit (#301)", {
  cfg <- grid_config()
  fewer <- s301_quiet(parameter_values(cfg, "B0", estimate = FALSE))
  x <- s301_object(cfg)
  start <- s301_quiet(opal_rtmb(opal_build(x)))$par
  run <- function(start, ...) opal_grid(x, list(...), fit_args = list(start = start))
  called <- 0L
  local({
    local_mocked_bindings(opal_setup = function(...) called <<- called + 1L)
    for (wrong in list(start[1], unname(start), c(start, start))) {
      expect_error(run(wrong, a = cfg, b = cfg), "of any scenario", class = "opal_grid_start")
    }
  })
  expect_identical(called, 0L)
  said <- s301_said(grid <- run(start, a = cfg, b = fewer), "grid_start")
  expect_match(said, "of 'b', which cannot be fitted", fixed = TRUE)
  expect_identical(is.na(grid$summary$error), c(TRUE, FALSE))
  expect_length(s301_said(run(list(mine = start), a = cfg), "grid_start"), 0L)
})

test_that("an object from before the rename is named by the member that it is (#301)", {
  fit <- s301_quiet(opal_check(s301_fit(s301_config(
    estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1))))
  former <- names_former(fit)
  grid <- structure(list(models = list(now = fit, then = former),
                         summary = data.frame(model = c("now", "then"))), class = "opal_grid")
  said <- s301_said(sampled <- opal_grid_mcmc(grid, sampler = mock_opal_sampler), "grid_mcmc_failed")
  expect_match(said, "scenario 'then': This object was made", fixed = TRUE)
  expect_false(is.null(sampled$models$now$mcmc))
  grid$models <- grid$models["then"]
  expect_error(s301_quiet(opal_grid_mcmc(grid, sampler = mock_opal_sampler)),
               "scenario 'then': This object was made", class = "opal_engine_inputs_changed")
  expect_error(opal_compare(now = fit, then = former), "`then`: This object was made",
               class = "opal_engine_inputs_changed")
})

test_that("outputs of a model with random effects only have standard errors (#301, #303)", {
  cfg <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  cfg$outputs <- outputs_table(cfg)
  said <- s301_said(grid <- opal_grid(s301_object(cfg), list(a = cfg)), "outputs_no_se")
  expect_length(said, 0L)
  x <- grid$models$a
  out <- opal_derived(x, "outputs")
  # By hand: the modes, and the covariance of the deviations from the joint density.
  joint <- RTMB::MakeADFun(s301_joint(b = rep(1, 5)),
                           list(log_B0 = log(660), log_cpue_q = 0, rdev_y = x$fit$parameters$rdev_est),
                           map = list(log_B0 = factor(NA), log_cpue_q = factor(NA)), silent = TRUE)
  f <- function(rdev) unname(outputs_by_hand(log(660), rdev))
  se <- outputs_se(f, joint$par, solve(joint$he(joint$par)))
  expect_equal(out$value, f(joint$par), tolerance = 1e-9)
  moved <- se > 1e-8
  expect_equal(out$se[moved], se[moved], tolerance = 1e-5)
  expect_true(all(is.na(out$se[!moved])))
})
