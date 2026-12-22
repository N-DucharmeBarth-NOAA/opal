# obj$simulate() with random recruitment deviations (#356): the densities that
# fill the simulated deviations come before the dynamics that use them.

# sigma_r = 1, so that the simulated deviations move the CPUE predictions by more
# than the observation error.
simulation_inputs <- function() {
  inputs <- opaka_inputs()
  inputs$parameters$log_sigma_r <- 0
  inputs
}

# `staged` builds the model with opal_rtmb(), whose start check tapes the
# Hessian of the random effects: about 16 MB for each free deviation, so the
# models with every deviation free are built directly.
simulate_opaka <- function(random, seed = 1L, map = list(), staged = FALSE) {
  inputs <- simulation_inputs()
  inputs$map <- utils::modifyList(inputs$map, map)
  obj <- if (staged) {
    suppressMessages(opal_rtmb(opal_obj(inputs$data, inputs$parameters, inputs$map,
                                        random = random), fresh = TRUE))
  } else {
    opaka_obj(inputs, random = random)
  }
  set.seed(seed)
  list(obj = obj, sim = obj$simulate())
}

# The fixed-effect model's report at the start values with the given deviations.
report_at <- function(deviations) {
  inputs <- simulation_inputs()
  parameters <- utils::modifyList(inputs$parameters, deviations)
  opaka_obj(inputs, parameters = parameters)$report()
}

test_that("a model with random rdev_y simulates, and the observations use the simulated deviations", {
  x <- simulate_opaka("rdev_y")
  sim <- x$sim
  inputs <- simulation_inputs()
  expect_length(sim$rdev_y, length(inputs$parameters$rdev_y))
  expect_true(all(is.finite(sim$rdev_y)))
  # Drawn from N(0, sigma_r), not left at the start values.
  expect_false(isTRUE(all.equal(as.numeric(sim$rdev_y), inputs$parameters$rdev_y)))
  expect_lt(abs(stats::sd(sim$rdev_y) - 1), 0.3)
  expect_true(all(is.finite(sim$cpue_log_obs)))
  expect_true(all(is.finite(sim$lf_obs_flat)))

  # The dynamics are those of the simulated deviations.
  at_sim <- report_at(list(rdev_y = as.numeric(sim$rdev_y)))
  expect_equal(sim$number_ysa, at_sim$number_ysa, tolerance = 1e-10)
  # So are the simulated CPUE observations: their standardised residuals are
  # N(0, 1) about the predictions at the simulated deviations only.
  residual_sd <- function(report) {
    stats::sd((sim$cpue_log_obs - log(report$cpue_pred)) / report$cpue_sigma)
  }
  expect_lt(abs(residual_sd(at_sim) - 1), 0.25)
  expect_gt(residual_sd(report_at(list())), 1.5)

  set.seed(1)
  expect_identical(x$obj$simulate(), sim)
  set.seed(2)
  other <- x$obj$simulate()
  expect_false(isTRUE(all.equal(other$rdev_y, sim$rdev_y)))
})

test_that("random init_rdev_a simulates, alone and with rdev_y", {
  for (random in list("init_rdev_a", c("rdev_y", "init_rdev_a"))) {
    sim <- simulate_opaka(random)$sim
    drawn <- lapply(sim[random], as.numeric)
    expect_true(all(is.finite(sim$cpue_log_obs)))
    expect_false(isTRUE(all.equal(drawn$init_rdev_a, opaka_inputs()$parameters$init_rdev_a)))
    expect_equal(sim$number_ysa, report_at(drawn)$number_ysa, tolerance = 1e-10)
  }
})

test_that("simulate() keeps the random deviations that the map fixes", {
  start <- lapply(simulation_inputs()$parameters[c("rdev_y", "init_rdev_a")], as.numeric)
  free <- list(rdev_y = c(4:8, 60:69), init_rdev_a = 2:6)
  # A map that fixes every deviation of the block but `free`.
  fix <- function(name, free) {
    level <- rep(NA_integer_, length(start[[name]]))
    level[free] <- seq_along(free)
    factor(level)
  }
  expect_kept <- function(sim, name, free) {
    drawn <- as.numeric(sim[[name]])
    fixed <- setdiff(seq_along(start[[name]]), free)
    expect_identical(drawn[fixed], start[[name]][fixed])
    expect_true(all(drawn[free] != start[[name]][free]))
  }

  # Both blocks partly fixed.
  some <- list(rdev_y = fix("rdev_y", free$rdev_y), init_rdev_a = fix("init_rdev_a", free$init_rdev_a))
  random <- c("rdev_y", "init_rdev_a")
  x <- simulate_opaka(random, map = some, staged = TRUE)
  for (name in random) expect_kept(x$sim, name, free[[name]])
  drawn <- lapply(x$sim[random], as.numeric)
  expect_equal(x$sim$number_ysa, report_at(drawn)$number_ysa, tolerance = 1e-10)

  # The objective is that of the model built directly, without the fixed values.
  inputs <- simulation_inputs()
  direct <- opaka_obj(inputs, map = utils::modifyList(inputs$map, some), random = random)
  p <- direct$env$last.par
  expect_identical(x$obj$env$f(p), direct$env$f(p))
  rm(x, direct)
  gc()

  # A block that the map fixes entirely.
  none <- list(rdev_y = some$rdev_y, init_rdev_a = fix("init_rdev_a", integer()))
  sim <- simulate_opaka(random, map = none, staged = TRUE)$sim
  expect_kept(sim, "rdev_y", free$rdev_y)
  expect_identical(as.numeric(sim$init_rdev_a), start$init_rdev_a)
  expect_equal(sim$number_ysa, report_at(list(rdev_y = as.numeric(sim$rdev_y)))$number_ysa,
               tolerance = 1e-10)
})
