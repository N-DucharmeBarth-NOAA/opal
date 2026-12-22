test_that("Initial Age Deviations correctly modify equilibrium without breaking R0", {
  M_a <- rep(0.2, 5)
  spawn_pot <- c(0, 0, 10, 20, 30)

  init_base <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot
  )

  init_test <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = c(0, 0, 0.5, 0, 0),
    sigma_r = 0.5,
    init_bias_adj_a = rep(0.0, 5)
  )
  init_test_bias <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = c(0, 0, 0.5, 0, 0),
    sigma_r = 0.5,
    init_bias_adj_a = c(0, 0, 1.0, 0, 0)
  )
  init_fixed_zero <- get_initial_numbers(
    B0 = 1000,
    h = 0.8,
    M_a = M_a,
    spawning_potential_a = spawn_pot,
    init_rdev_a = rep(0, 5),
    sigma_r = 0.5
  )

  expect_equal(init_base$R0, init_test$R0)
  expect_equal(init_fixed_zero$Ninit, init_base$Ninit)
  expect_equal(init_fixed_zero$Ninit0, init_base$Ninit0)
  expect_equal(init_test$Ninit[3], init_base$Ninit[3] * exp(0.5))
  expect_equal(init_test$Ninit[c(1, 2, 4, 5)], init_base$Ninit[c(1, 2, 4, 5)])
  expect_equal(init_test_bias$Ninit[3], init_base$Ninit[3] * exp(0.5 - 1.0 * 0.5 * 0.5^2))
})

# opal_check()'s note on an absent init_bias_adj_a (#358) ------------------------------

test_that("opal_check() says when estimated initial deviations have no init_bias_adj_a", {
  n_age <- small_opal_object()$data$n_age
  fit <- function(bias, map = list(), n_free = n_age) {
    x <- small_opal_object()
    data <- x$data
    data$init_bias_adj_a <- bias
    obj <- opal_obj(data, c(x$parameters, list(init_rdev_a = rep(0, n_age))), c(x$map, map),
                    bounds = list(lower = c(13, rep(-5, n_free)), upper = c(22, rep(5, n_free))))
    suppressMessages(opal_fit(obj, check = FALSE))
  }
  check <- function(fit) {
    notes <- character()
    x <- withCallingHandlers(opal_check(fit), opal_init_bias_adj_default = function(m) {
      notes <<- c(notes, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    list(notes = notes, validation = x$validation$fit)
  }
  absent_fit <- fit(NULL)
  zero_fit <- fit(rep(0, n_age))
  # The default is 0.
  expect_identical(absent_fit$fit$opt$objective, zero_fit$fit$opt$objective)
  absent <- check(absent_fit)
  zero <- check(zero_fit)
  expect_length(absent$notes, 1L)
  expect_match(absent$notes, "no init_bias_adj_a, so 0 applies", fixed = TRUE)
  expect_match(absent$notes, "random-effect and MCMC fits need 1", fixed = TRUE)
  expect_match(absent$notes, "initial_bias_adjustment in a configuration", fixed = TRUE)
  expect_true(absent$validation$passes)
  expect_identical(absent$validation$metrics, zero$validation$metrics)

  # Some deviations estimated: said. The vector supplied, every deviation
  # fixed by the map, or no deviations: not said.
  some <- list(init_rdev_a = factor(c(1, 2, rep(NA, n_age - 2L))))
  expect_length(check(fit(NULL, some, 2L))$notes, 1L)
  expect_length(zero$notes, 0L)
  none <- list(init_rdev_a = factor(rep(NA, n_age)))
  expect_length(check(fit(NULL, none, 0L))$notes, 0L)
  expect_length(check(suppressMessages(opal_fit(small_opal_object(), check = FALSE)))$notes, 0L)
})
