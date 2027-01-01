# Grids of models of the new engine that are sampled, and what a failed check says (#301, part C3).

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

test_that("a failed check of the chains says why, on both engines (#301)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(cfg, engine = engine)
    label <- if (engine == "event_walk") "B0" else "log_B0"
    good <- mock_opal_sampler(s301_quiet(opal_rtmb(x)), num_samples = 150L)
    # Few draws, so with the limit for them.
    why <- function(change, check_args = list(min_ess = 100)) {
      m <- change(good)
      text <- s301_conditions(opal_attach_mcmc(x, m, check_args = check_args))$text
      grep("mcmc check failed", text, value = TRUE)
    }
    expect_length(why(identity), 0L)
    divergent <- why(function(m) { m$sampler_params[[1]][11:13, "divergent__"] <- 1; m })
    expect_match(divergent, "The chains: 3 divergences.", fixed = TRUE)
    deep <- why(function(m) { m$sampler_params[[2]][20, "treedepth__"] <- 10; m })
    expect_match(deep, "1 iterations at the largest tree depth", fixed = TRUE)
    # One chain elsewhere.
    apart <- why(function(m) { m$samples[, 2, "log_B0"] <- m$samples[, 2, "log_B0"] + 0.1; m })
    expect_match(apart, sprintf("R-hat up to [0-9.]+ \\('%s'\\), above 1.01", label))
    expect_match(why(identity, check_args = list(min_ess = 1e5)),
                 "effective sample size down to [0-9.e+]+ .*, below 1e\\+05")
    expect_match(why(function(m) { m$sampler_params <- NULL; m }), "are not known", fixed = TRUE)
  }
})

test_that("a member that cannot be read or sampled does not cost the others (#301)", {
  cfg <- mcmc_config()
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(a = cfg, b = cfg),
                               fit_args = list(newton_steps = 5L)))
  run <- function(grid, sampler = mock_opal_sampler) opal_grid_mcmc(grid, sampler = sampler, seed = 3)
  changed <- grid
  changed$models$b$parameters$log_h <- 0
  said <- s301_said(sampled <- run(changed), "grid_mcmc_failed")
  expect_match(said, "scenario 'b' was not sampled: Model state was modified", fixed = TRUE)
  expect_false(is.null(sampled$models$a$mcmc))
  # As long as no member has draws, an error stops: a failed sampler gives none.
  expect_error(s301_quiet(run(changed, function(...) stop("fails"))), "modified directly")
  none <- s301_quiet(run(grid, function(...) stop("fails")))
  expect_identical(none$summary$mcmc_passes, c(FALSE, FALSE))
  expect_null(none$models$a$mcmc)
})

test_that("the members after one that did not pass its check of the fit are sampled (#301)", {
  cfg <- mcmc_config()
  grid <- s301_quiet(opal_grid(s301_object(cfg), list(a = cfg, b = cfg),
                               fit_args = list(newton_steps = 5L)))
  grid$models$a <- s301_object(cfg)
  grid <- s301_quiet(opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 3))
  expect_null(grid$models$a$mcmc)
  expect_false(is.null(grid$models$b$mcmc))
})
