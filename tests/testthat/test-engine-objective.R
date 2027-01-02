# The objective of the new engine (#300; dev/ENGINE-SPEC.md section 6) through the walk:
# R/engine-objective.R, and the compositions of R/engine-likelihood.R in it. The hand-worked
# values of single terms are in test-spec-300-likelihoods.R.

# Two fleets, 2001 to 2005: an index of 'a', length samples of both and weight samples of
# 'b', with a distribution by fleet and type. `edit` changes the configuration.
objective_config <- function(length = c(a = "multinomial", b = "dirichlet_multinomial"),
                             weight = c(b = "dirichlet"), edit = identity) {
  data <- engine_data()
  heavy <- data$compositions[data$compositions$fleet == "b", ]
  heavy$type <- "weight"
  k <- heavy$bin_lower < 60
  heavy <- heavy[k, ]
  heavy[c("bin_lower", "bin_upper")] <- heavy[c("bin_lower", "bin_upper")] / 10 - 1
  tables <- lapply(unclass(data)[c("fleets", "catch", "indices")], as.data.frame)
  data <- engine_quiet(do.call(opal_data, c(tables, list(
    compositions = rbind(as.data.frame(data$compositions), as.data.frame(heavy))))))
  cfg <- engine_config(data = data)
  for (type in c("length", "weight")) {
    d <- get(type)
    k <- which(cfg$likelihood$component == paste0(type, "_composition"))
    for (i in k[cfg$likelihood$target[k] %in% names(d)]) {
      cfg$likelihood$distribution[i] <- d[[cfg$likelihood$target[i]]]
    }
  }
  edit(cfg)
}
objective_inputs <- function(...) engine_quiet(.opal_engine_inputs(objective_config(...)))
objective_object <- function(e, parameters = e$parameters) {
  .opal_engine_object(e, .opal_engine_objective, parameters, silent = TRUE)
}
objective_cells <- function(e, i) {
  r <- e$composition_records
  r$obs_start[i]:r$obs_end[i]
}
# Random recruitment deviations, of which the map fixes `fixed`.
objective_random <- function(e, fixed = 3L) {
  n <- length(e$parameters$rdev_est)
  e$map$rdev_est <- factor(replace(seq_len(n), fixed, NA))
  e$random <- "rdev_est"
  e
}

test_that("the objective is the sum of the seven reported terms, each by its records", {
  e <- objective_inputs()
  p <- e$parameters
  p$rdev_est <- c(0.3, -0.2, 0.5, 0, -0.4)
  # A catch of 0.99 of the stock and more, so that there is a penalty.
  p$log_B0 <- log(60)
  obj <- objective_object(e, p)
  value <- obj$fn()
  terms <- unlist(obj$report()$objective_terms)
  expect_named(terms, c("recruitment", "initial_recruitment", "prior", "penalty", "index",
                        "length_composition", "weight_composition"))
  expect_equal(value, sum(terms), tolerance = 1e-14)
  walk <- .opal_engine(p, e)
  expect_gt(walk$penalty, 0)
  expect_equal(terms[["penalty"]], walk$penalty, tolerance = 1e-12)
  each <- .opal_composition_terms(e$comp_obs, walk, p, e)
  weight <- e$composition_records$type == "weight"
  expect_equal(terms[["length_composition"]], sum(each[!weight]), tolerance = 1e-12)
  expect_equal(terms[["weight_composition"]], sum(each[weight]), tolerance = 1e-12)
  expect_equal(terms[["recruitment"]], -sum(stats::dnorm(p$rdev_est, 0, 0.6, log = TRUE)),
               tolerance = 1e-12)
  # The weights of the four that have no records.
  names <- c("recruitment", "initial_recruitment", "prior", "penalty")
  e$options[paste0("lambda_", names)] <- list(0.5, 2, 3, 0.25)
  weighted <- unlist(.opal_engine_terms(p, e))
  expect_equal(weighted, terms * c(0.5, 2, 3, 0.25, 1, 1, 1), tolerance = 1e-12)
  e$options[paste0("lambda_", names)] <- list(0, 0, 0, 0)
  expect_identical(unlist(.opal_engine_terms(p, e))[names],
                   c(recruitment = 0, initial_recruitment = 0, prior = 0, penalty = 0))
})

test_that("the penalty of the initial state counts once", {
  walk <- list(penalty = 5, initial_penalty = 2)
  inputs <- list(options = list(lambda_penalty = 3), index_records = data.frame(),
                 composition_records = data.frame())
  expect_identical(.opal_sum_terms(walk, numeric(), numeric(), list(), inputs, list())$penalty, 15)
})

test_that("a fit draws no random number, and R options change nothing", {
  e <- objective_inputs()
  set.seed(1)
  seed <- .Random.seed
  obj <- objective_object(e)
  value <- c(obj$fn(), obj$gr())
  expect_identical(.Random.seed, seed)
  old <- options(opal.matmul_atomic = FALSE, digits = 3, OutDec = ",")
  on.exit(options(old))
  other <- objective_object(e)
  expect_identical(c(other$fn(), other$gr()), value)
})

test_that("simulate() draws the deviations first, and the data from the stock they give", {
  e <- objective_random(objective_inputs())
  e$index_records$sd_log <- 1e-6
  e$options$lambda_recruitment <- 4
  p <- e$parameters
  # Built at another value of the fixed deviation than the configuration's.
  p$rdev_est[3] <- 0.7
  obj <- objective_object(e, p)
  set.seed(1)
  x <- lapply(1:300, function(i) obj$simulate())
  z <- vapply(x, `[[`, numeric(5), "rdev_est")
  expect_identical(z[3, ], rep(0.7, 300))
  # sigma_r of 0.6 with a weight of 4: SD 0.3, within five standard errors.
  expect_lt(abs(stats::sd(z[-3, ]) / 0.3 - 1), 5 / sqrt(2 * 1200))
  expect_lt(abs(mean(z[-3, ])), 5 * 0.3 / sqrt(1200))
  for (i in 1:3) {
    q <- p
    q$rdev_est <- z[, i]
    pred <- .opal_index_expected(.opal_engine(q, e)$vulnerable, q, e)$mean
    expect_true(all(abs(x[[i]]$index_obs - pred) < 1e-5))
  }
  r <- e$composition_records
  sums <- vapply(seq_len(nrow(r)), function(i) sum(x[[1]]$comp_obs[objective_cells(e, i)]), 1)
  expect_equal(sums, ifelse(r$distribution == "dirichlet", 1, r$n))
  set.seed(1)
  expect_identical(obj$simulate(), x[[1]])
})

test_that("simulate() draws a random sigma_r before the deviations, which follow it", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  random <- function(cfg) {
    s301_object(s301_quiet(parameter_values(cfg, "recruitment_deviation", random = TRUE)))
  }
  # Without other random effects the deviations are the first numbers drawn, as before.
  obj <- opal_rtmb(random(cfg), fresh = TRUE)
  set.seed(1)
  z <- s301_quiet(obj$simulate())$rdev_est
  set.seed(1)
  expect_equal(z, stats::rnorm(5, 0, 0.6))
  cfg <- s301_quiet(priors(cfg, "sigma_r", prior = "lognormal", par1 = 0.5, par2 = 0.4))
  cfg <- s301_quiet(parameter_values(cfg, "sigma_r", init = 0.5, estimate = TRUE, random = TRUE))
  x <- random(cfg)
  obj <- opal_rtmb(x, fresh = TRUE)
  draws <- lapply(1:400, function(i) s301_quiet(obj$simulate()))
  log_sigma_r <- vapply(draws, `[[`, 1, "log_sigma_r")
  z <- vapply(draws, `[[`, numeric(5), "rdev_est")
  # Within five standard errors. With one SD for all deviations the last would be 1.17.
  expect_lt(abs(mean(log_sigma_r) - log(0.5)), 5 * 0.4 / sqrt(400))
  expect_lt(abs(stats::sd(log_sigma_r) / 0.4 - 1), 5 / sqrt(800))
  standard <- z / rep(exp(log_sigma_r), each = 5)
  expect_lt(abs(sqrt(mean(standard^2)) - 1), 5 / sqrt(4000))
  # With deviations that are not random, too.
  only <- opal_rtmb(s301_object(cfg), fresh = TRUE)
  expect_true(is.finite(s301_quiet(only$simulate())$log_sigma_r))
  # The fast residuals take both at one draw.
  fit <- s301_quiet(opal_fit(x))
  drawn <- opal_derived(s301_quiet(opal_osa(fit, method = "draw", progress = FALSE)), "osa")$random_effects
  expect_identical(drawn$parameter, c("log_sigma_r", rep("rdev_est", 5)))
  expect_equal(drawn$standard[-1], drawn$value[-1] / exp(drawn$value[1]))
})

test_that("Opakapaka simulates with random recruitment and initial deviations", {
  e <- walk_both(walk_config("opakapaka"))$e
  e$random <- c("rdev_est", "init_rdev_a")
  # Its priors on the initial deviations, if any, would stop simulate().
  e$priors <- e$priors[!e$priors$parameter %in% e$random, ]
  n <- length(e$parameters$init_rdev_a)
  e$map$init_rdev_a <- factor(c(seq_len(n - 1L), NA))
  p <- e$parameters
  p$init_rdev_a[n] <- 0.4
  e$index_records$sd_log <- 1e-6
  obj <- objective_object(e, p)
  set.seed(1)
  x <- suppressWarnings(lapply(1:40, function(i) obj$simulate()))
  z <- vapply(x, `[[`, numeric(n), "init_rdev_a")
  expect_identical(z[n, ], rep(0.4, 40))
  drawn <- c(z[-n, ], vapply(x, `[[`, numeric(length(p$rdev_est)), "rdev_est"))
  expect_lt(abs(stats::sd(drawn) / exp(p$log_sigma_r) - 1), 5 / sqrt(2 * length(drawn)))
  p[c("rdev_est", "init_rdev_a")] <- x[[1]][c("rdev_est", "init_rdev_a")]
  extra <- exp(p$log_cpue_tau[e$index_records$extra_sd])
  extra[is.na(extra)] <- 0
  pred <- .opal_index_expected(.opal_engine(p, e)$vulnerable, p, e)$mean
  expect_true(all(abs(x[[1]]$index_obs - pred) <= 5 * extra + 1e-5))
})

test_that("simulate() stops where the draws would be wrong, and says why", {
  e <- objective_random(objective_inputs())
  prior <- e$priors[1, ]
  prior[c("parameter", "distribution")] <- c("rdev_est", "student")
  prior[c("position", "par1", "par2", "lambda", "use")] <- list(1L, 0, 1, 1, TRUE)
  with_prior <- e
  with_prior$priors <- prior
  obj <- objective_object(with_prior)
  expect_true(is.finite(obj$fn()))
  expect_error(obj$simulate(), "cannot draw 'rdev_est': a prior of these random effects is not normal")
})

test_that("a weight of 0 on deviations: drawn without it, with a warning", {
  e <- objective_random(objective_inputs())
  e$options$lambda_recruitment <- 0
  obj <- objective_object(e)
  expect_warning(obj$simulate(), "'rdev_est' are simulated without their weight \\(lambda\\) of 0")
})

test_that("two indices with their own catchability, creep, hyperstability and extra SD", {
  tables <- list(
    index_records = data.frame(
      index = c("x", "x", "y", "x", "y"), sd_log = c(0.1, 0.2, 0.3, 0.4, 0.5), lambda = 1,
      creep_step = c(0, 1, 0, 2, 1), creep = c(1L, 1L, NA, 1L, NA), obs = 1:5,
      hyperstability = c(NA, NA, 1L, NA, 1L), extra_sd = c(NA, NA, 2L, NA, 2L),
      catchability = c(1L, 1L, 2L, 1L, 2L)),
    versions = data.frame(quantity = "catchability", form = "estimated", name = c("q1", "q2")),
    version_values = data.frame(version = 1:2, parameter = "log_cpue_q", position = 2:1,
                                index = 1L),
    options = list(catchability_unit = "uncentred"))
  p <- list(cpue_creep = 0.5, log_cpue_omega = log(2), log_cpue_tau = c(9, log(0.3)),
            log_cpue_q = log(c(3, 10)))
  V <- c(1, 2, 3, 4, 5)
  got <- .opal_index_expected(V, p, tables, rep(1, 5))
  # x: q 10, creep 0.5 per step, no other; y: q 3, V squared.
  expect_equal(exp(got$mean), c(10, 10 * 1.5 * 2, 3 * 9, 10 * 2 * 4, 3 * 25), tolerance = 1e-14)
  expect_equal(got$sd, c(0.1, 0.2, sqrt(0.09 + 0.09), 0.4, sqrt(0.25 + 0.09)), tolerance = 1e-14)
  # Centred: divided by the mean of the rows of the index with the same version.
  tables$options$catchability_unit <- "centred"
  x <- c(1, 3, 8)
  y <- c(9, 25)
  expect_equal(exp(.opal_index_expected(V, p, tables, rep(1, 5))$mean),
               c(10 * x / mean(x), 3 * y / mean(y))[c(1, 2, 4, 3, 5)], tolerance = 1e-14)
})

test_that("index residuals through the engine: the SD of the weight, the choice, weight 0", {
  cfg <- objective_config()
  e <- engine_quiet(.opal_engine_inputs(cfg))
  e$index_records$lambda <- 0.25
  residuals <- function(e, ...) {
    .opal_index_residuals(e, e$parameters, cfg$data$indices, ...)
  }
  quarter <- residuals(e)
  double <- e
  double$index_records$lambda <- 1
  double$index_records$sd_log <- 2 * e$index_records$sd_log
  expect_equal(quarter$residual, residuals(double)$residual, tolerance = 1e-14)
  vulnerable <- .opal_engine(e$parameters, e)$vulnerable
  log_pred <- log(vulnerable) + e$parameters$log_cpue_q
  if (e$options$catchability_unit == "centred") log_pred <- log_pred - log(mean(vulnerable))
  expect_equal(quarter$residual, (log(quarter$observed) - log_pred) / 0.4, tolerance = 1e-12)
  expect_equal(quarter$observed, seq(1.2, 0.8, length.out = 5))
  some <- residuals(e, years = c(2002, 2005))
  expect_identical(some$reason == "", some$year %in% c(2002, 2005))
  expect_identical(some$residual[c(2, 5)], quarter$residual[c(2, 5)])
  expect_true(all(residuals(e, fleets = "b")$reason == "not calculated"))
  e$index_records$lambda[4] <- 0
  expect_identical(residuals(e)$reason, c("", "", "", "lambda = 0", ""))
  # An extra SD of 0.3 beside the 0.2 of the data, at a weight of 1.
  extra <- double
  extra$index_records$sd_log <- 0.2
  extra$parameters$log_cpue_tau <- log(0.3)
  expect_equal(residuals(extra)$residual, quarter$residual * 0.4 / sqrt(0.13), tolerance = 1e-12)
  # With random recruitment of almost no variance: the same, at weights of 0.25 and 0.
  e$parameters$log_sigma_r <- log(1e-5)
  exact <- residuals(e, years = c(2001:2002, 2004:2005))
  e$random <- "rdev_est"
  random <- residuals(e, years = c(2001:2002, 2004:2005))
  expect_equal(random, exact, tolerance = 1e-4)
  expect_identical(random$reason, c("", "", "not calculated", "lambda = 0", ""))
  # A blank residual keeps its reason in the table.
  far <- e
  far$index_records$lambda <- 1
  far$index_obs[3] <- e$index_obs[3] + 12
  far <- residuals(far)
  expect_identical(far$include, c(TRUE, TRUE, FALSE, TRUE, TRUE))
  expect_identical(is.na(far$residual), !far$include)
  expect_match(far$reason[3], "extreme outlier.*far above")
  # With a variance: a value with weight 0 says nothing about the others, and the records may
  # be in any order.
  e$parameters$log_sigma_r <- log(0.6)
  e$composition_records <- e$composition_records[0, ]
  e$index_records$lambda <- c(0, 1, 1, 1, 1)
  zero <- residuals(e)
  without <- e
  without$index_obs[1] <- e$index_obs[1] + 1
  mixed <- e
  mixed$index_records <- e$index_records[c(4, 1, 5, 3, 2), ]
  testthat::local_mocked_bindings(.opal_engine = local({
    engine <- .opal_engine
    function(parameters, inputs) {
      walk <- engine(parameters, e)
      walk$vulnerable <- walk$vulnerable[inputs$index_records$obs]
      walk
    }
  }), .package = "opal")
  expect_equal(residuals(without)$residual, zero$residual, tolerance = 1e-6)
  shuffled <- residuals(mixed)
  expect_equal(shuffled[order(shuffled$year), ], zero, tolerance = 1e-6, ignore_attr = TRUE)
  e$index_records$lambda[1] <- 1
  expect_gt(max(abs(residuals(e)$residual[-1] - zero$residual[-1])), 0.01)
})

test_that("index residuals with random effects are given the SD that the weight implies", {
  cfg <- objective_config()
  e <- engine_quiet(.opal_engine_inputs(cfg))
  e$random <- "rdev_est"
  e$index_records$sd_log <- c(0.1, 0.2, 0.3, 0.4, 0.5)
  e$index_records$lambda <- c(1, 0.25, 4, 0, 1)
  e$index_records <- e$index_records[c(4, 1, 5, 3, 2), ]
  got <- NULL
  testthat::local_mocked_bindings(.opal_predict_index = function(object, cells, others, sd, given) {
    got <<- list(cells = cells, others = others, sd = sd, given = given)
    data.frame(residual = 0 * cells, reason = "")
  }, .package = "opal")
  .opal_index_residuals(e, e$parameters, cfg$data$indices, years = c(2001:2004))
  expect_equal(got, list(cells = 1:3, others = 5L, sd = c(0.1, 0.4, 0.15), given = integer()))
})

test_that("an index with weight 0 is simulated without it, with a warning by name", {
  e <- objective_inputs()
  e$index_records$lambda <- 0
  obj <- objective_object(e)
  set.seed(1)
  expect_warning(zero <- obj$simulate()$index_obs, "weight \\(lambda\\) of 0 of cpue")
  e$index_records$lambda <- 1
  set.seed(1)
  expect_identical(objective_object(e)$simulate()$index_obs, zero)
})

test_that("a sample that is left out does not move the data of the others (#403)", {
  leave <- function(cfg) {
    k <- cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "a"
    cfg$likelihood$use[k] <- FALSE
    d <- cfg$data$compositions
    k <- d$fleet == "b" & d$type == "length" & d$year == 2003
    cfg$data$compositions$count[k] <- 0
    cfg
  }
  e <- objective_inputs(edit = leave)
  r <- e$composition_records
  expect_identical(paste(r$fleet, r$type, r$year),
                   paste("b", c("length", "weight")[c(1, 2, 1, 2, 2, 1, 2, 1, 2)],
                         c(2001, 2001, 2002, 2002, 2003, 2004, 2004, 2005, 2005)))
  # Sizes that tell the samples apart.
  r$n <- 100 * seq_len(nrow(r))
  e$composition_records <- r
  obj <- objective_object(e)
  set.seed(1)
  x <- suppressMessages(obj$simulate())$comp_obs
  expect_length(x, sum(ifelse(r$type == "length", 9, 5)))
  sums <- vapply(seq_len(nrow(r)), function(i) sum(x[objective_cells(e, i)]), 1)
  expect_equal(sums, ifelse(r$type == "length", r$n, 1))
  counts <- .opal_simulated_counts(r, x)
  expect_equal(as.numeric(tapply(counts$count, counts$record, sum)), r$n)
  expect_identical(counts$bin, sequence(r$obs_end - r$obs_start + 1L))
})

test_that("simulated data written to a configuration give the same sizes and weights", {
  lambda <- c(a = 0.25, b = 0.5)
  edit <- function(cfg) {
    k <- which(cfg$likelihood$component == "length_composition")
    cfg$likelihood$lambda[k] <- lambda[cfg$likelihood$target[k]]
    cfg$likelihood$n_cap[k] <- 60
    cfg$likelihood$var_adjust[k] <- 1.5
    cfg
  }
  cfg <- objective_config(edit = edit)
  e <- engine_quiet(.opal_engine_inputs(cfg))
  r <- e$composition_records
  set.seed(1)
  x <- suppressMessages(suppressWarnings(objective_object(e)$simulate()))$comp_obs
  fish <- vapply(seq_len(nrow(r)), function(i) sum(x[objective_cells(e, i)]), 1)
  # n is 60 / 1.5 = 40: 10 fish of the multinomial, 40 of the Dirichlet-multinomial.
  expect_equal(fish, unname(c(multinomial = 10, dirichlet_multinomial = 40,
                              dirichlet = 1)[r$distribution]))
  counts <- .opal_simulated_counts(r, x)
  again <- cfg
  k <- grepl("composition", again$likelihood$component)
  again$likelihood$n_cap[k] <- NA
  again$likelihood$var_adjust[k] <- 1
  again$likelihood$add_to_comp[k] <- 0
  d <- again$data$compositions
  row <- match(paste(d$fleet, d$type, d$year), paste(r$fleet, r$type, r$year))
  for (i in seq_len(nrow(r))) {
    j <- which(row == i)
    again$data$compositions$count[j[order(d$bin_lower[j])]] <- counts$count[counts$record == i]
  }
  f <- engine_quiet(.opal_engine_inputs(again))
  expect_equal(f$composition_records$n, r$n)
  # The multinomial counts are fish / lambda, so lambda x counts are the fish again.
  weight <- ifelse(r$distribution == "multinomial", r$lambda, 1)
  bins <- r$obs_end - r$obs_start + 1L
  expect_equal(f$comp_obs * rep(weight, bins), x, tolerance = 1e-12)
})

test_that("setup says which Dirichlet samples have empty bins", {
  empty <- function(cfg) {
    d <- cfg$data$compositions
    k <- d$type == "weight" & d$year %in% 2001:2002 & d$bin_lower %in% c(0, 4)
    cfg$data$compositions$count[k] <- 0
    k <- d$type == "length" & d$bin_lower == 10
    cfg$data$compositions$count[k] <- 0
    cfg
  }
  text <- "add_to_comp: 4 in the weight samples of 'b'. "
  expect_message(.opal_engine_inputs(objective_config(edit = empty)), text, fixed = TRUE,
                 class = "opal_setup_dirichlet_empty")
  expect_no_message(suppressWarnings(.opal_engine_inputs(objective_config(
    weight = c(b = "multinomial"), edit = empty))), class = "opal_setup_dirichlet_empty")
  # Not from setup while the model runs on the 0.2.0 engine.
  old <- engine_config()
  old$likelihood$distribution[old$likelihood$component == "length_composition"] <- "dirichlet"
  old$data$compositions$count[old$data$compositions$bin_lower == 10] <- 0
  expect_message(.opal_engine_inputs(old), "5 in the length samples of 'a' and 5 in the",
                 class = "opal_setup_dirichlet_empty")
  expect_false("setup_dirichlet_empty" %in% setup_quiet(old)$messages$id)
  # A constant of 0 there is an error under both presets, on both engines; with a weight of 0
  # the samples do not count, and there is nothing to say.
  k <- old$likelihood$component == "length_composition"
  old$likelihood$add_to_comp[k] <- 0
  for (preset in c("default", "legacy")) {
    old$settings$value[old$settings$setting == "preset"] <- list(preset)
    expect_error(engine_quiet(opal_setup(old)), "add_to_comp is 0: 5 in the length samples of 'a'")
  }
  expect_error(engine_quiet(.opal_engine_inputs(old)), class = "opal_setup_dirichlet_zero")
  old$likelihood$lambda[k] <- 0
  expect_no_message(suppressWarnings(.opal_engine_inputs(old)),
                    class = "opal_setup_dirichlet_empty")
})

test_that("0.2.0's engine runs a Dirichlet whose empty bins only the new engine has (SF-2)", {
  # Fish below min_size and none in the first bin above it: 0.2.0 pools them there also with
  # tails = "truncate", the new engine leaves the bin empty.
  config <- function(tails, empty = 20) {
    data <- engine_data()
    data$compositions$count[data$compositions$bin_lower == empty] <- 0
    cfg <- engine_config(data = data)
    k <- cfg$likelihood$component == "length_composition"
    cfg$likelihood[k, c("min_size", "max_size", "add_to_comp")] <- rep(c(20, 70, 0), each = sum(k))
    cfg$likelihood$distribution[k] <- "dirichlet"
    cfg$likelihood$tails[k] <- tails
    cfg
  }
  value <- function(cfg) {
    obj <- engine_quiet(opal_rtmb(opal_build(opal_obj(opal_setup(cfg)))))
    expect_true(all(is.finite(obj$gr())))
    obj$fn()
  }
  # The value is from before the CV of length was held outside the reference ages (#360).
  local_mocked_bindings(.opal_growth_cv_outside = function(cfg) "line")
  cfg <- config("truncate")
  # The objective is that of the commit before #300 (38afc87e), and the observations of the 0.2.0
  # engine are those of the pooled tails.
  expect_equal(value(cfg), -7.7991630947, tolerance = 1e-8)
  observed <- function(tails) engine_quiet(opal_setup(config(tails)))$inputs$data$lf_obs_prop
  expect_equal(observed("truncate"), observed("accumulate"))
  expect_false(any(grepl("dirichlet", setup_quiet(cfg)$messages$id)))
  expect_error(engine_quiet(.opal_engine_inputs(cfg)), class = "opal_setup_dirichlet_zero")
  # A bin in the middle is empty on both engines. Without weight it does not count.
  for (tails in c("accumulate", "truncate")) {
    expect_error(engine_quiet(opal_setup(config(tails, 40))), "add_to_comp is 0: 5 in the")
  }
  # Fleet 'b' has an empty bin on both engines but no weight, 'a' only on the new one.
  cfg$data$compositions$count[cfg$data$compositions$fleet == "b" &
                                cfg$data$compositions$bin_lower == 40] <- 0
  b <- cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "b"
  expect_error(engine_quiet(opal_setup(cfg)), "add_to_comp is 0")
  cfg$likelihood$lambda[b] <- 0
  expect_no_error(engine_quiet(opal_setup(cfg)))
})

test_that("a Dirichlet-multinomial with tiny concentrations puts the fish in bins as p says", {
  p <- c(0.5, 0.3, 0.2)
  set.seed(1)
  draw <- function(theta) {
    vapply(1:4000, function(i) exp(.opal_log_dirichlet_draw(theta * p)), numeric(3))
  }
  x <- draw(1e-4)
  expect_true(all(is.finite(x)) && max(abs(colSums(x) - 1)) < 1e-12)
  # One bin has everything; which one is a draw with the probabilities p.
  expect_gt(mean(apply(x, 2, max) > 1 - 1e-6), 0.99)
  expect_true(all(abs(rowMeans(x) - p) < 5 * sqrt(p * (1 - p) / 4000)))
  # And at a common concentration the Dirichlet's mean and variance.
  x <- draw(5)
  v <- p * (1 - p) / 6
  expect_true(all(abs(rowMeans(x) - p) < 5 * sqrt(v / 4000)))
  expect_true(all(abs(apply(x, 1, stats::var) / v - 1) < 0.15))
})

test_that("the bins in turn give the density of the sample", {
  x <- c(3, 0, 4, 2)
  p <- c(0.2, 0.1, 0.4, 0.3)
  in_turn <- function(bin, theta) {
    sum(vapply(1:3, function(i) bin(x[i], sum(x[i:4]), p[i], sum(p[(i + 1):4]), theta), 1))
  }
  expect_equal(in_turn(.opal_multinomial_bin, NULL), stats::dmultinom(x, prob = p, log = TRUE),
               tolerance = 1e-13)
  a <- 5 * p
  dm <- lfactorial(9) - sum(lfactorial(x)) + lgamma(5) - lgamma(14) + sum(lgamma(x + a) - lgamma(a))
  expect_equal(in_turn(.opal_dirichlet_multinomial_bin, 5), dm, tolerance = 1e-13)
})

test_that("a simulated Dirichlet has the concentration n x theta, and a small one is said", {
  e <- objective_inputs()
  r <- e$composition_records
  i <- which(r$distribution == "dirichlet")[1]
  p <- e$parameters
  p$log_wf_tau <- log(2)
  q <- .opal_composition_expected(r, .opal_engine(p, e), e)[[i]]$p
  small <- min(vapply(which(r$distribution == "dirichlet"), function(j) {
    min(r$n[j] * .opal_composition_expected(r, .opal_engine(p, e), e)[[j]]$p)
  }, 1))
  p$log_wf_tau <- log(0.02 / small)
  expect_no_message(objective_object(e, p)$simulate())
  p$log_wf_tau <- log(0.005 / small)
  expect_message(objective_object(e, p)$simulate(), "of 'b' have bins with a concentration",
                 class = "opal_simulate_dirichlet_concentration")
  p$log_wf_tau <- log(2)
  obj <- objective_object(e, p)
  set.seed(1)
  x <- suppressMessages(vapply(1:600, function(k) obj$simulate()$comp_obs[objective_cells(e, i)],
                               numeric(length(q))))
  k <- which.max(q)
  v <- q[k] * (1 - q[k]) / (2 * r$n[i] + 1)
  expect_lt(abs(mean(x[k, ]) - q[k]), 5 * sqrt(v / 600))
  # The SD of a variance estimate from 600 draws is about 6%.
  expect_lt(abs(stats::var(x[k, ]) / v - 1), 0.3)
})

test_that("a lognormal prior is a density of the value, without a Jacobian", {
  priors <- data.frame(parameter = "x", position = 1:2, distribution = "lognormal",
                       par1 = c(0, 1), par2 = c(0.5, 2), lambda = c(1, 0.5), use = TRUE)
  x <- c(2, 3)
  by_hand <- log(x * priors$par2 * sqrt(2 * pi)) + (log(x) - priors$par1)^2 / (2 * priors$par2^2)
  expect_equal(.opal_prior_term(list(x = x), priors, 3), 3 * sum(c(1, 0.5) * by_hand),
               tolerance = 1e-14)
})

test_that("exact residuals of the two Dirichlet distributions, through the engine", {
  # A constant that is large enough to change p.
  e <- objective_inputs(length = c(a = "dirichlet", b = "dirichlet_multinomial"),
                        edit = function(cfg) {
    cfg$likelihood$add_to_comp[grepl("composition", cfg$likelihood$component)] <- 0.02
    cfg
  })
  p <- e$parameters
  p$log_lf_tau <- log(c(0.5, 7))
  p$log_wf_tau <- log(3)
  r <- e$composition_records
  theta <- ifelse(r$type == "weight", 3, ifelse(r$fleet == "a", 0.5, 7))
  set.seed(2)
  table <- .opal_engine_composition_residuals(e, .opal_engine_objective, p)
  expected <- .opal_composition_expected(r, .opal_engine(p, e), e)
  for (i in 1:3) {
    q <- expected[[i]]$p
    x <- table$observed[table$record == i]
    z <- table$residual[table$record == i]
    for (k in which(!is.na(z))) {
      after <- (k + 1):length(x)
      if (r$distribution[i] == "dirichlet") {
        a <- r$n[i] * theta[i]
        u <- stats::pbeta(x[k] / sum(x[k:length(x)]), a * q[k], a * sum(q[after]))
        expect_equal(z[k], stats::qnorm(u), tolerance = 1e-8)
      } else {
        left <- sum(x[k:length(x)])
        m <- 0:left
        a <- theta[i] * q[k]
        b <- theta[i] * sum(q[after])
        prob <- exp(lchoose(left, m) + lbeta(m + a, left - m + b) - lbeta(a, b))
        range <- c(0, cumsum(prob))[x[k] + 1:2]
        u <- stats::pnorm(z[k])
        expect_true(u >= range[1] - 1e-10 && u <= range[2] + 1e-10)
      }
    }
  }
  # With random recruitment of almost no variance: the same residuals, the three distributions
  # in one model.
  e$composition_records$distribution[e$composition_records$type == "weight"] <- "multinomial"
  again <- function(e, ...) {
    set.seed(2)
    .opal_engine_composition_residuals(e, .opal_engine_objective, p, ...)
  }
  p$log_sigma_r <- log(1e-5)
  exact <- again(e)
  e$random <- "rdev_est"
  random <- again(e)
  expect_identical(random$reason, exact$reason)
  expect_equal(random$residual, exact$residual, tolerance = 1e-4)
  some <- again(e, fleets = "b")
  chosen <- r$fleet[some$record] == "b"
  expect_equal(some[chosen, ], random[chosen, ], tolerance = 1e-5)
  expect_true(any(some$include) && !any(some$include[!chosen]))
})

test_that("weights of the Dirichlet distributions: the fit has them, the rest warns", {
  e <- objective_inputs()
  r <- e$composition_records
  e$composition_records$lambda <- ifelse(r$fleet == "b", 0.5, 1)
  walk <- .opal_engine(e$parameters, e)
  full <- .opal_composition_terms(e$comp_obs, walk, e$parameters,
                                  utils::modifyList(e, list(composition_records = r)))
  expect_equal(.opal_composition_terms(e$comp_obs, walk, e$parameters, e),
               full * ifelse(r$fleet == "b", 0.5, 1), tolerance = 1e-14)
  text <- "without the weight \\(lambda\\) of the length samples of b and weight samples of b"
  expect_warning(objective_object(e)$simulate(), paste("simulated", text))
  expect_warning(.opal_engine_composition_residuals(e, .opal_engine_objective, e$parameters),
                 paste("calculated", text))
})

# The seven terms by the names of opal 0.2.0's report.
objective_terms_old <- c(
  recruitment = "lp_rec_w", initial_recruitment = "lp_init_rec_w", prior = "lp_prior_w",
  penalty = "lp_penalty_w", index = "lp_cpue_w", length_composition = "lp_lf_w",
  weight_composition = "lp_wf_w")

# The terms and the gradient of a bundled model against 0.2.0, legacy preset, at its start
# values and with every parameter changed. The largest differences found were 2e-14 of a term
# (an index of opal_baseline) and 6e-10 of a gradient whose largest element is 1e5.
expect_equal_objective <- function(model) {
  both <- walk_both(walk_config(model))
  changed <- walk_perturbed(both)
  # A negative creep would make a prediction negative.
  changed$cpue_creep <- both$parameters$cpue_creep + 0.02 * seq_along(both$parameters$cpue_creep)
  for (p in list(both$parameters, changed)) {
    old <- old_engine(p, both$data)
    q <- walk_parameters(both, p)
    new <- unlist(.opal_engine_terms(q, both$e))
    expect_equal(new, vapply(objective_terms_old, function(n) sum(old[[n]]), 1),
                 tolerance = 1e-12, label = model)
    expect_equal(.opal_engine_objective(q, both$e), old$objective, tolerance = 1e-13,
                 label = model)
    # All elements, also those that the map fixes. The new engine has one element where
    # several of 0.2.0's share a value; its gradient is the sum of theirs.
    gradient <- function(f, x) {
      obj <- RTMB::MakeADFun(f, x, silent = TRUE)
      utils::relist(as.numeric(obj$gr(obj$par)), x)
    }
    g <- gradient(function(p) .opal_engine_objective(p, both$e), q)
    before <- gradient(function(p) opal_model(p, both$data), p)
    for (name in names(both$positions)) {
      at <- factor(both$positions[[name]])
      sums <- as.numeric(tapply(as.numeric(before[[name]]), at, sum))
      expect_length(g[[engine_vector(name)]], nlevels(at))
      expect_lt(max(0, abs(g[[engine_vector(name)]][as.integer(levels(at))] - sums)) / max(abs(unlist(before))),
                1e-13)
    }
    expect_gt(sum(unlist(g) != 0), 100)
  }
}

test_that("the objective of Opakapaka equals 0.2.0's: terms, sum and gradient", {
  expect_equal_objective("opakapaka")
})

test_that("the objectives of the other bundled models equal 0.2.0's", {
  skip_unless_extended()
  for (model in c("io_yft", "opal_baseline", "wcpo_bet")) expect_equal_objective(model)
})

test_that("the random effects given to the composition residuals are only a start (#300, SF-1)", {
  e <- objective_random(objective_inputs(length = c(a = "dirichlet", b = "dirichlet_multinomial")))
  r <- e$composition_records
  other <- c(-2, 2, 0, -2, 2)
  compare <- function(years = NULL) {
    p <- e$parameters
    p$log_sigma_r <- log(0.6)
    k <- which(r$fleet == "a" & (is.null(years) | r$year %in% years))
    share <- function(rdev) {
      p$rdev_est <- rdev
      min(vapply(.opal_composition_expected(r, .opal_engine(p, e), e)[k], function(x) min(x$p), 1))
    }
    # The two starts are on different sides of a concentration of 1e-4 in some bin.
    low <- range(share(0 * other), share(other))
    expect_gt(low[2] / low[1], 1.2)
    p$log_lf_tau[r$dispersion[k[1]]] <- log(1e-4 / (sqrt(prod(low)) * min(r$n[k])))
    run <- function(rdev) {
      p$rdev_est <- rdev
      set.seed(4)
      suppressWarnings(.opal_engine_composition_residuals(e, .opal_engine_objective, p,
                                                          fleets = "a", years = years))
    }
    one <- run(0 * other)
    two <- run(other)
    expect_true(any(one$include))
    expect_identical(two$reason, one$reason)
    expect_equal(two$residual, one$residual, tolerance = 1e-5)
  }
  compare(2002)
  # The five years take 160 s.
  if (identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true")) compare()
  # Every year with a deviation before it, each at its own limit, without RTMB's integrals, which take the time: the
  # start could change which bins have a residual.
  testthat::local_mocked_bindings(.opal_predict_compositions = function(...) function(k) {
    data.frame(below = rep(log(0.5), length(k)), at = -Inf, above = log(0.5), reason = "")
  }, .package = "opal")
  for (year in 2002:2005) compare(year)
})
