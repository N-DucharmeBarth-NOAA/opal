# Draws beside the other results of a model of the new engine: grids, profiles and outputs (#301,
# part C3).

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
  said <- s301_conditions(grid <- opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3))
  expect_match(said$text[said$class == "opal_grid_mcmc_fixed"], "scenario 'fixed'", fixed = TRUE)
  expect_identical(trimws(said$text[said$class == "opal_grid_mcmc_scenario"]),
                   sprintf("opal_grid_mcmc(): scenario '%s' (%d of 2)", c("fixed", "base"), 1:2))
  expect_identical(grid$summary$mcmc_passes, c(FALSE, TRUE))
  expect_error(opal_grid_draws(grid, 2), "current passing posterior check; 'fixed' has none")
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

test_that("an error in one member of a grid keeps the draws of the others (#301)", {
  cfg <- mcmc_config()
  low <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(a = cfg, b = low, c = cfg),
                               fit_args = list(newton_steps = 5L)))
  target <- grid$models$b$identity$target
  real <- opal_mcmc
  local_mocked_bindings(opal_mcmc = function(x, ...) {
    if (x$identity$target == target) stop("no draws")
    real(x, ...)
  })
  run <- function(grid) opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3)
  said <- s301_said(sampled <- run(grid), "grid_mcmc_failed")
  expect_match(said, "scenario 'b' was not sampled: no draws", fixed = TRUE)
  expect_identical(sampled$summary$mcmc_passes, c(TRUE, FALSE, TRUE))
  expect_false(is.null(sampled$models$a$mcmc))
  # Before any draws it is the error.
  grid$models <- grid$models[c("b", "a", "c")]
  expect_error(s301_quiet(run(grid)), "no draws")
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

test_that("the members of a grid keep their outputs when they are sampled (#301, #303)", {
  cfg <- mcmc_config()
  cfg$outputs$adreport[5] <- TRUE
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(a = cfg),
                               fit_args = list(newton_steps = 5L)))
  before <- opal_derived(grid$models$a, "outputs")
  grid <- s301_quiet(opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3))
  expect_true(grid$summary$mcmc_passes)
  expect_identical(opal_derived(grid$models$a, "outputs"), before)
})
