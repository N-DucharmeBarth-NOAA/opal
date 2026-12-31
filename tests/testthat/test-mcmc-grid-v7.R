# Grids of models of the new engine that are sampled (#301, part C3).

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
