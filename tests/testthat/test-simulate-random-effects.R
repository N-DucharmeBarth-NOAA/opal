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
    x <- simulate_opaka(random)
    sim <- x$sim
    # Once each, and still in the report.
    expect_identical(sum(names(sim) == "init_rdev_a"), 1L)
    expect_identical(as.numeric(x$obj$report()$init_rdev_a),
                     as.numeric(simulation_inputs()$parameters$init_rdev_a))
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

test_that("a rebuilt legacy fit keeps the random deviations that the map fixes", {
  x <- small_opal_object(TRUE)
  n <- length(x$parameters$rdev_y)
  x$parameters$rdev_y[1L] <- 0.3
  map <- x$map
  map$rdev_y <- factor(c(NA, seq_len(n - 1L)))
  # As the engine sees it, without the fixed values.
  raw <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, x$data), x$parameters, map = map,
                                          random = "rdev_y", silent = TRUE))
  opt <- suppressWarnings(nlminb(raw$par, raw$fn, raw$gr))
  fit <- suppressWarnings(suppressMessages(opal_fit(x$data, raw, opt)))
  rebuilt <- suppressWarnings(rebuild_opal_object(fit, silent = TRUE, cache = FALSE))
  set.seed(1)
  sim <- rebuilt$simulate()
  expect_identical(as.numeric(sim$rdev_y)[1L], 0.3)
  expect_true(all(as.numeric(sim$rdev_y)[-1L] != fit$parameters$rdev_y[-1L]))
  expect_true(all(is.finite(sim$cpue_log_obs)))

  # The same through opal_fit_object(), whether or not the fit is cached: the
  # caller's object, which redraws the fixed deviation, is not used.
  for (use in c("first", "cached", "fresh")) {
    object <- suppressWarnings(opal_fit_object(fit, fresh = use == "fresh"))
    set.seed(1)
    expect_identical(object$simulate()$rdev_y, sim$rdev_y, info = use)
  }

  # The stored data and the model are unchanged.
  expect_false("fixed_deviations" %in% names(fit$data))
  joint <- rebuilt$env$last.par
  expect_identical(rebuilt$env$f(joint), raw$env$f(joint))
  expect_identical(rebuilt$env$f(joint, order = 1), raw$env$f(joint, order = 1))
  expect_equal(as.numeric(rebuilt$fn(opt$par)), as.numeric(raw$fn(opt$par)), tolerance = 1e-12)
  expect_equal(as.numeric(rebuilt$gr(opt$par)), as.numeric(raw$gr(opt$par)), tolerance = 1e-8)
})

test_that("legacy fits without fixed random deviations keep the caller's object", {
  x <- small_opal_object(TRUE)
  raw <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, x$data), x$parameters, map = x$map,
                                          random = "rdev_y", silent = TRUE))
  opt <- suppressWarnings(nlminb(raw$par, raw$fn, raw$gr))
  fit <- suppressWarnings(suppressMessages(opal_fit(x$data, raw, opt)))
  expect_identical(opal_fit_object(fit)$env, raw$env)
})

test_that("get_recruitment_prior() pairs a vector sigma_r with the free deviations", {
  sigma_r <- c(0.1, 0.5, 2)
  model <- function(parameters) {
    rdev <- parameters$rdev
    get_recruitment_prior(rdev, sigma_r, fixed = list(index = 1L, value = 0.25))
  }
  obj <- RTMB::MakeADFun(model, list(rdev = c(0.25, 0, 0)), map = list(rdev = factor(c(NA, 1, 2))),
                         random = "rdev", silent = TRUE)
  set.seed(1)
  sim <- as.numeric(obj$simulate()$rdev)
  set.seed(1)
  expect_equal(sim, c(0.25, stats::rnorm(2, 0, sigma_r[2:3])))
})

test_that("the runtime data have fixed deviations only when the map fixes some", {
  parameters <- list(rdev_y = c(0.1, 0.2, 0.3))
  some <- list(rdev_y = factor(c(NA, 1, 2)))
  expect_null(.opal_fixed_deviations(list(), parameters, character()))
  expect_null(.opal_fixed_deviations(list(), parameters, "rdev_y"))
  expect_null(.opal_fixed_deviations(some, parameters, character()))
  expect_identical(.opal_fixed_deviations(some, parameters, "rdev_y"),
                   list(rdev_y = list(index = 1L, value = 0.1)))
})

test_that("a legacy fit that cannot be rebuilt keeps the caller's object, with one warning", {
  # The stored data are not those of the object, which 0.2.3 accepted.
  x <- small_opal_object(TRUE)
  n <- length(x$parameters$rdev_y)
  map <- x$map
  map$rdev_y <- factor(c(NA, seq_len(n - 1L)))
  raw <- suppressWarnings(RTMB::MakeADFun(cmb(opal_model, x$data), x$parameters, map = map,
                                          random = "rdev_y", silent = TRUE))
  opt <- suppressWarnings(nlminb(raw$par, raw$fn, raw$gr))
  other <- x$data
  other$catch_obs_ysf <- other$catch_obs_ysf * 1.01
  fit <- suppressWarnings(suppressMessages(opal_fit(other, raw, opt)))
  expect_warning(object <- opal_fit_object(fit), class = "opal_fit_object_not_rebuilt")
  expect_identical(object$env, raw$env)
  expect_no_warning(again <- opal_fit_object(fit))
  expect_identical(again$env, raw$env)
  expect_identical(opal_fit_report(fit), raw$report(raw$env$last.par.best))
})
