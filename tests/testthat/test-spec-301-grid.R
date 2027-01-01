# opal_grid() (design section 4).

value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)

test_that("a scenario of a grid is a configuration (section 4)", {
  cfg <- s301_config()
  x <- s301_object(cfg, control = list(iter.max = 150))
  lower <- cfg
  lower$data$catch$value <- lower$data$catch$value / 2
  grid <- s301_quiet(opal_grid(x, list(base = cfg, half = lower),
                               fit_args = list(newton_steps = 5L)))
  expect_identical(grid$summary$model, c("base", "half"))
  full <- s301_q_by_hand(s301_walk()$V, value, sd)
  half <- s301_q_by_hand(s301_walk(catch = c(40, 60, 80, 60, 20) / 2)$V, value, sd)
  expect_gt(abs(full$index - half$index), 0.1)
  expect_within(grid$summary$objective, c(full$index, half$index), tolerance = 1e-8)
  for (m in grid$models) {
    expect_identical(m[["model"]]$scientific_version, "opal_model_contract_v7")
    expect_equal(m[["control"]]$iter.max, 150)
  }
  expect_identical(grid$models$half[["config"]], lower)
  # x is not changed by the scenarios.
  expect_identical(x[["config"]], cfg)
})

test_that("arguments of opal_update() are refused as a scenario, with the way out (section 4)", {
  x <- s301_object(s301_config())
  error <- expect_error(s301_quiet(
    opal_grid(x, list(a = list(parameters = x[["parameters"]])))))
  expect_match(conditionMessage(error), "opal_config")
})

test_that("a checkpoint is used for its own scenario only", {
  dir <- withr::local_tempdir()
  cfg <- s301_config()
  other <- cfg
  other$data$indices$value[1] <- 1.6
  x <- s301_object(cfg)
  run <- function(scenario) {
    s301_quiet(opal_grid(x, list(a = scenario), directory = dir,
                         fit_args = list(newton_steps = 5L)))
  }
  expect_false(run(cfg)$summary$reused)
  expect_true(run(cfg)$summary$reused)
  again <- run(other)
  expect_false(again$summary$reused)
  expect_within(again$summary$objective,
                s301_q_by_hand(s301_walk()$V, c(1.6, value[-1]), sd)$index, tolerance = 1e-8)
})
