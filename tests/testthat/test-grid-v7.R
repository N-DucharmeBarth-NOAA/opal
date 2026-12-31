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
  cfg <- grid_config()
  x <- s301_object(cfg)
  local_mocked_bindings(opal_fit = function(...) stop("fitted"))
  error <- expect_error(opal_grid(x, list(ok = cfg, a = list(), b = s301_setup(cfg))),
                        class = "opal_grid_scenarios")
  expect_match(conditionMessage(error), "'a' and 'b' are not", fixed = TRUE)
  # The example runs.
  low <- parameter_values(x$config, "steepness", init = 0.7)
  expect_s3_class(low, "opal_config")
  # A point of a profile, whose scenarios would not have what it holds.
  point <- x
  point$pinned <- list(at = data.frame(label = "B0", value = 800))
  local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
  expect_error(opal_grid(point, list(a = cfg)), "is a point of a profile", class = "opal_grid_point")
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
  local({
    # Other outputs than the default ones come with #303.
    real <- .opal_grid_object
    local_mocked_bindings(.opal_grid_object = function(...) {
      out <- real(...)
      out$configuration$outputs_id <- "others"
      out
    })
    expect_false(reused(cfg))
  })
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
  said <- s301_conditions(opal_grid(x, list(a = cfg, b = cfg, c = low)))
  count <- function(text) sum(grepl(text, said$text, fixed = TRUE))
  expect_identical(count("the same"), 1L)
  expect_identical(count("a warning"), 1L)
  expect_identical(count("its own"), 2L)
})
