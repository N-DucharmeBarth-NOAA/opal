# The new engine against opal 0.2.0 (#299; dev/ENGINE-SPEC.md R50): numbers, records,
# penalties and gradients, at the start values and with every parameter changed. The
# 0.2.0 inputs come from the adapter, the new ones from .opal_engine_inputs(); see
# helper-engine-equality.R. The differences are rounding: the largest found was 5e-14. In a
# gradient, elements that are nearly 0 beside the largest one differ by up to 2e-10 of
# themselves; the others by 2e-12 or less.

expect_equal_engines <- function(both, parameters = both$parameters, tolerance = 1e-12,
                                 exact = character(), except = character()) {
  d <- walk_differences(both, parameters)
  d <- d[setdiff(names(d), except)]
  expect_identical(d[d > tolerance], d[character()], label = "differences from 0.2.0")
  expect_identical(d[exact], 0 * d[exact], label = "differences from 0.2.0")
}

# Where 0.2.0 does the same operations, nothing may differ.
unfished <- c("numbers_unfished", "spawning_output_unfished", "R0", "alpha", "beta",
              "recruits_unfished", "natural_mortality", "spawning_potential",
              "initial_penalty", "cap")

# The engine's index quantities and compositions, read by 0.2.0's own likelihoods: its model
# with the new walk in the place of do_dynamics().
expect_equal_likelihoods <- function(both, parameters = both$parameters) {
  old <- old_engine(parameters, both$data)
  w <- .opal_engine(walk_parameters(both, parameters), both$e, keep_history = TRUE)
  numbers <- 0 * old$number_ysa
  numbers[, 1, ] <- t(w$numbers[, 1, ])
  catch <- 0 * old$catch_pred_fya
  for (j in which(both$e$accumulators$form == "catch_weighted")) {
    y <- both$accumulator_step[j]
    if (!is.na(y)) catch[both$accumulator_fleet[j], y, ] <- w$compositions[[j]]
  }
  new <- old_engine(parameters, both$data, list(do_dynamics = function(...) {
    list(number_ysa = numbers, catch_pred_fya = catch,
         lp_penalty = w$penalty - w$initial_penalty)
  }))
  for (name in intersect(c("objective", "lp_cpue", "lp_lf", "lp_wf", "cpue_pred", "lf_pred",
                           "wf_pred"), names(old))) {
    expect_equal(new[[name]], old[[name]], tolerance = 1e-11, label = name)
  }
}

test_that("Opakapaka equals 0.2.0", {
  both <- walk_both(walk_config("opakapaka"))
  for (p in list(both$parameters, walk_perturbed(both))) {
    expect_equal_engines(both, p, exact = unfished)
    expect_equal_likelihoods(both, p)
  }
  points <- list(both$parameters, walk_perturbed(both))
  for (g in walk_gradients(both, points)) {
    expect_equal(g$new, g$old, tolerance = 1e-12)
    expect_lt(walk_gradient_difference(g$gradient, floor = 1e-8), 1e-9)
    # The curves of growth, M and the stock-recruit curve have a gradient too.
    expect_true(all(c("log_B0", "log_h", "log_L1", "log_k", "log_CV1", "par_sel", "rdev_y") %in%
                      g$gradient$name[g$gradient$value_new != 0]))
  }

  # Against central differences, with the parameters the model estimates.
  e <- both$e
  obj <- .opal_engine_object(e, walk_scalar_new, silent = TRUE)
  p <- obj$par + 0.05 * sin(seq_along(obj$par))
  k <- c(which(names(p) != "rdev_est"), which(names(p) == "rdev_est")[c(1, 20)])
  central <- vapply(k, function(i) {
    d <- replace(0 * p, i, 1e-5)
    (obj$fn(p + d) - obj$fn(p - d)) / 2e-5
  }, 1)
  expect_equal(c(obj$gr(p))[k], central, tolerance = 1e-6)

  # The numeric pass gives the values on the tape (R25).
  records <- c("spawning_output", "spawning_output_unfished", "vulnerable", "penalty",
               "numbers_end", "R0")
  reporting <- .opal_engine_object(e, function(p, inputs) {
    w <- .opal_engine(p, inputs)
    values <- w[records]
    RTMB::REPORT(values)
    sum(w$spawning_output)
  }, silent = TRUE)
  reporting$fn(p)
  w <- .opal_engine(reporting$env$parList(p), e, keep_history = TRUE)
  expect_equal(lapply(reporting$report(p)$values, as.numeric), lapply(w[records], as.numeric),
               tolerance = 1e-13)
})

test_that("the other bundled models equal 0.2.0", {
  skip_on_cran()
  for (model in c("io_yft", "opal_baseline", "wcpo_bet")) {
    both <- walk_both(walk_config(model))
    for (p in list(both$parameters, walk_perturbed(both))) {
      expect_equal_engines(both, p, exact = unfished)
      expect_equal_likelihoods(both, p)
    }
  }
})

test_that("the gradients of the other bundled models equal 0.2.0's", {
  skip_unless_extended()
  for (model in c("io_yft", "opal_baseline", "wcpo_bet")) {
    both <- walk_both(walk_config(model))
    points <- list(both$parameters, walk_perturbed(both))
    for (g in walk_gradients(both, points)) {
      expect_equal(g$new, g$old, tolerance = 1e-12, label = model)
      expect_lt(walk_gradient_difference(g$gradient, floor = 1e-8), 1e-9, label = model)
    }
  }
})

test_that("quarterly steps, K multipliers, other growth and a mirror equal 0.2.0", {
  quarterly <- engine_config(
    engine_biology(growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 0.25, A2 = 5), n_age = 24),
    engine_data(month = 8L), dt = 0.25)
  richards <- engine_config(engine_biology(
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 5, b = 1.4), growth_form = "richards"))
  cessation <- engine_config(engine_biology(growth_form = "cessation",
                                            growth_variability = "sd"))
  configs <- list(quarterly = quarterly, richards = richards, cessation = cessation,
                  swordfish = engine_swordfish(), albacore = engine_albacore())
  for (name in names(configs)) {
    cfg <- configs[[name]]
    cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
    both <- walk_both(cfg)
    # A stock large enough for the catch, with deviations.
    both$parameters$log_B0 <- log(1e5)
    expect_equal_engines(both, exact = unfished)
    expect_equal_engines(both, walk_perturbed(both), exact = unfished)
  }
})

test_that("two pulses in a step equal two seasons of 0.2.0", {
  both <- walk_both(walk_config("opakapaka"))
  parts <- c(0.6, 0.4)
  # An initial F that matters, so that its two parts are compared too.
  both$parameters$log_init_F_f <- rep(log(0.1), length(both$fleets))
  e <- both$e
  initial <- e$initial_removals$source == "constants"
  e$constants$log_init_F_f <- rep(log(0.1), sum(initial))
  later <- seq(1, nrow(e$index_records), by = 2)
  two <- both
  two$e <- walk_two_pulses(e, parts, later)
  expect_identical(sum(two$e$events$kind == "removal"), 2L * sum(e$events$kind == "removal"))

  data <- both$data
  data$n_season <- 2L
  catch <- data$catch_obs_ysf
  data$catch_obs_ysf <- array(0, c(dim(catch)[1], 2, dim(catch)[3]))
  for (s in 1:2) data$catch_obs_ysf[, s, ] <- parts[s] * catch[, 1, ]
  data$cpue_data$ts <- 2L * (data$cpue_data$ts - 1L) + 1L
  old <- old_engine(both$parameters, data)
  new <- .opal_engine(walk_parameters(both), two$e, keep_history = TRUE)
  close <- function(x, y, label) expect_lt(walk_difference(x, y), 1e-12, label = label)
  close(t(new$numbers[, 1, ]), old$number_ysa[, 1, ], "numbers")
  close(new$spawning_output, old$spawning_biomass_y, "spawning output")
  close(new$spawning_output_unfished, old$spawning_biomass0_y, "unfished spawning output")
  close(new$initial_penalty, old$lp_init_penalty, "initial penalty")
  close(new$penalty, old$lp_penalty, "penalty")
  n <- nrow(e$removals)
  for (s in 1:2) {
    at <- cbind(both$removal_step, s, both$removal_fleet)
    close(new$catch[seq_len(n) + (s - 1) * n], old$catch_pred_ysf[at], "catch")
  }
  # Index rows at the middle of the step see 0.2.0's second season, the others its first.
  V <- vapply(seq_along(both$index_step), function(i) {
    f <- both$index_fleet[i]
    y <- both$index_step[i]
    x <- old$number_ysa[y, 1 + i %in% later, ] * old$sel_fya[f, y, ]
    if (e$index_records$in_weight[i]) x <- x * old$weight_fya_mod[f, y, ]
    sum(x) + 1e-6
  }, 1)
  close(new$vulnerable, V, "index quantities")
  A <- old_records(both, old)$compositions
  weighted <- which(e$accumulators$form == "catch_weighted")
  close(unlist(new$compositions[weighted]), unlist(A[weighted]), "compositions")
  # The initial numbers of one pulse and of two differ only through the shares of F.
  one <- .opal_engine(walk_parameters(both), e, keep_history = TRUE)
  expect_gt(walk_difference(one$numbers[, 1, 1], new$numbers[, 1, 1]), 1e-6)
})

test_that("the default preset differs from 0.2.0 only where the specification says", {
  # The youngest class has no spawning output here: where it has some, the two differ (R23).
  bio <- engine_biology(maturity = data.frame(age = 1:6, value = c(0, 0.5, 0.9, 1, 1, 1)))
  cfg <- engine_quiet(initial_state(engine_config(bio), initial_f = c(a = 0.05, b = 0.02)))
  both <- walk_both(cfg)
  # 0.2.0 has the mean of a curve at length over each age; the default preset keeps the curve
  # (R58), for the catch in weight as well.
  expect_identical(both$e$options$length_within_age, "selected")
  both$e$options$length_within_age <- "average"
  both$parameters$log_B0 <- log(1e5)
  expect_equal_engines(both, exact = unfished)
  # Without a row there is no initial F: the start is the unfished equilibrium.
  both <- walk_both(engine_config())
  w <- .opal_engine(both$e$parameters, both$e, keep_history = TRUE)
  expect_equal(w$numbers[, , 1], w$numbers_unfished[, , 1], tolerance = 1e-14)
})

test_that("the penalty of the default preset leaves catch alone that can be taken (R29)", {
  skip_on_cran()
  # ENGINE-SPEC R29: with log B0 lowered by 0.05 the rates of the fleets of opal_baseline add
  # to more than 1, while the largest rate at age is about a half.
  both <- walk_both(walk_config("opal_baseline"))
  both$parameters$log_B0 <- both$parameters$log_B0 - 0.05
  expect_equal_engines(both, exact = "cap")
  run <- function(reads) {
    e <- both$e
    e$options$penalty_reads <- reads
    .opal_engine(walk_parameters(both), e, keep_history = TRUE)
  }
  legacy <- run("sum_of_rates")
  default <- run("largest_rate")
  expect_gt(legacy$penalty, 100)
  expect_lt(default$penalty, 1e-100)
  expect_identical(default$numbers, legacy$numbers)
})

test_that("a Laplace value does not depend on earlier evaluations (#232)", {
  skip_on_cran()
  both <- walk_both(walk_config("opakapaka"))
  objective <- function(p, inputs) {
    # The density of the deviations comes before the walk (section 4.2).
    nll <- -sum(RTMB::dnorm(p$rdev_est, 0, exp(p$log_sigma_r), log = TRUE))
    w <- .opal_engine(p, inputs)
    target <- log(w$B0) - 0.02 * seq_along(w$spawning_output)
    nll - sum(RTMB::dnorm(log(w$spawning_output), target, 0.3, log = TRUE)) + w$penalty
  }
  build <- function() {
    .opal_engine_object(both$e, objective, random = "rdev_est", silent = TRUE)
  }
  obj <- build()
  expect_false("rdev_est" %in% names(obj$par))
  p <- obj$par
  first <- c(obj$fn(p))
  elsewhere <- obj$fn(p + 0.1)
  expect_true(is.finite(first) && is.finite(elsewhere))
  expect_equal(c(obj$fn(p)), first, tolerance = 1e-9)
  expect_equal(c(build()$fn(p + 0.1)), c(elsewhere), tolerance = 1e-9)
  expect_true(all(is.finite(obj$gr(p))))
})
