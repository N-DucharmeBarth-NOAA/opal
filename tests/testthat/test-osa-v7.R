# opal_osa() and its plots on the new engine (#312): R/opal-residuals-v7.R. The calculations are
# tested in test-engine-predict.R, test-engine-objective.R and test-engine-likelihood.R.

osa_table <- function(x, name = "osa") opal_derived(x, name)$residuals
osa_quiet <- function(x, ...) s301_quiet(opal_osa(x, method = "one_step", ...))

# An index without compositions, and random recruitment deviations with an SD of almost 0, so that
# the stock is known and only catchability is uncertain.
osa_known_stock <- function(sd = c(0.1, 0.2, 0.2, 0.1, 0.4), ...) {
  cfg <- s301_random(s301_config(sd = sd, estimate = c("B0", "recruitment_deviation"),
                                 rec_lambda = 1, ...))
  cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", "uncentred")
  cfg$parameters$init[cfg$parameters$parameter == "catchability"] <- 0.003
  cfg$parameters$init[cfg$parameters$parameter == "sigma_r"] <- 1e-5
  cfg
}
osa_random_q <- function(cfg) {
  q <- cfg$parameters$parameter == "catchability"
  cfg$parameters$estimate[q] <- cfg$parameters$random[q] <- TRUE
  cfg
}
# The log of what the survey sees in each year with the deviations at 0.
osa_log_stock <- function(x) {
  inputs <- .opal_object_inputs(x)
  inputs$parameters <- x$fit$parameters
  log(.opal_engine(inputs$parameters, inputs)$vulnerable)
}

test_that("with a catchability that is averaged the residuals are those of a normal by hand (#415)", {
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  x <- s301_attach(osa_random_q(osa_known_stock(sd)))
  table <- osa_table(osa_quiet(x))
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  # log q has a normal distribution after the values before: their weighted mean.
  by_hand <- vapply(2:5, function(i) {
    w <- 1 / sd[seq_len(i - 1)]^2
    (d[i] - sum(w * d[seq_len(i - 1)]) / sum(w)) / sqrt(sd[i]^2 + 1 / sum(w))
  }, 1)
  expect_equal(table$residual, c(NA, by_hand), tolerance = 1e-3)
  expect_identical(table$include, c(FALSE, rep(TRUE, 4)))
  expect_match(table$reason[1], "^informs catchability")
  # A choice of years changes no number, and the first value stays the one that informs.
  some <- osa_table(osa_quiet(x, years = c(2001L, 2004L)))
  expect_equal(some$residual[4], table$residual[4], tolerance = 1e-5)
  expect_identical(some$reason[-4], c(table$reason[1], rep("not calculated", 3))[c(1, 2, 3, 4)])
  # A first value without weight informs nothing: the second takes its place.
  cfg <- osa_random_q(osa_known_stock(sd))
  inputs <- s301_setup(cfg)$engine_inputs
  inputs$index_records$lambda[1] <- 0
  expect_identical(which(.opal_informs_catchability(inputs)), 2L)
})

test_that("values before the first one of another averaged catchability have their residuals (#415)", {
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  cfg <- osa_random_q(osa_known_stock(sd))
  x <- s301_attach(cfg)
  inputs <- .opal_object_inputs(x)
  # Another catchability for the values of 2003 and 2005.
  q <- inputs$index_records$catchability[1]
  inputs$index_records$catchability[c(3, 5)] <- nrow(inputs$versions) + 1L
  own <- inputs$version_values$parameter == "log_cpue_q" & inputs$version_values$version == q
  second <- inputs$version_values[own, ]
  second$version <- nrow(inputs$versions) + 1L
  second$position <- 2L
  inputs$version_values <- rbind(inputs$version_values, second)
  version <- inputs$versions[q, ]
  version$version <- second$version
  version$name <- "later"
  inputs$versions <- rbind(inputs$versions, version)
  inputs$parameters$log_cpue_q <- rep(log(0.003), 2)
  inputs$map$log_cpue_q <- NULL
  r <- .opal_index_residuals(inputs, inputs$parameters, cfg$data$indices)
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  after <- function(i, before) {
    w <- 1 / sd[before]^2
    (d[i] - sum(w * d[before]) / sum(w)) / sqrt(sd[i]^2 + 1 / sum(w))
  }
  expect_equal(r$residual, c(NA, after(2, 1), NA, after(4, 1:2), after(5, 3)), tolerance = 1e-3)
  expect_identical(grepl("^informs catchability", r$reason), c(TRUE, FALSE, TRUE, FALSE, FALSE))
})

test_that("a prior of the user on an averaged catchability gives the first value a residual", {
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  with_prior <- function(median, prior_sd) {
    cfg <- osa_random_q(osa_known_stock(sd))
    q <- cfg$parameters$parameter == "catchability"
    cfg$parameters$prior[q] <- "lognormal"
    cfg$parameters$prior_par1[q] <- median
    cfg$parameters$prior_par2[q] <- prior_sd
    s301_attach(cfg)
  }
  x <- with_prior(0.003, 0.5)
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  by_hand <- vapply(1:5, function(i) {
    w <- c(1 / 0.5^2, 1 / sd[seq_len(i - 1)]^2)
    (d[i] - sum(w * c(log(0.003), d[seq_len(i - 1)])) / sum(w)) / sqrt(sd[i]^2 + 1 / sum(w))
  }, 1)
  expect_equal(osa_table(osa_quiet(x))$residual, by_hand, tolerance = 1e-3)
  # A catchability that is almost known: the residuals of one that is not averaged.
  expect_equal(osa_table(osa_quiet(with_prior(0.003, 1e-3)))$residual,
               osa_table(osa_quiet(s301_attach(osa_known_stock(sd))))$residual, tolerance = 1e-2)
})

test_that("the first value informs by value of catchability, and the default prior counts as none", {
  cfg <- osa_random_q(osa_known_stock())
  inputs <- s301_setup(cfg)$engine_inputs
  two <- inputs
  two$index_records$obs <- c(3L, 1L, 2L, 5L, 4L)
  two$index_records$catchability <- c(1L, 2L, 1L, 2L, 2L)
  two$version_values <- rbind(
    inputs$version_values[inputs$version_values$parameter == "log_cpue_q", ][1L, ],
    transform(inputs$version_values[inputs$version_values$parameter == "log_cpue_q", ][1L, ],
              version = 2L, position = 2L))
  two$version_values$version <- 1:2
  two$version_values$position <- 1:2
  two$parameters$log_cpue_q <- c(0, 0)
  two$map$log_cpue_q <- NULL
  expect_identical(which(.opal_informs_catchability(two)), 2:3)
  # Two versions that share one value have one first observation.
  two$map$log_cpue_q <- factor(c(1, 1))
  expect_identical(which(.opal_informs_catchability(two)), 2L)
  # A fixed value needs none, and so does one with a prior that counts.
  two$map$log_cpue_q <- factor(c(NA, 1))
  expect_identical(which(.opal_informs_catchability(two)), 2L)
  two$map$log_cpue_q <- factor(c(1, NA))
  expect_identical(which(.opal_informs_catchability(two)), 3L)
  two$priors <- data.frame(parameter = "log_cpue_q", position = 1L, distribution = "normal",
                           par1 = 0, par2 = 1, lambda = 1, use = TRUE)
  two$options$lambda_prior <- 1
  expect_false(any(.opal_informs_catchability(two)))
  expect_identical(which(.opal_informs_catchability(two, weak = 1L)), 3L)
  two$options$lambda_prior <- 0
  expect_identical(which(.opal_informs_catchability(two)), 3L)

  # opal's own wide prior, and one that the user gave.
  cfg <- s301_quiet(setting(engine_config(), "catchability_unit", "uncentred"))
  q <- cfg$parameters$parameter == "catchability"
  expect_identical(cfg$parameters$prior[q], "lognormal")
  cfg$parameters$random[q] <- TRUE
  default <- s301_setup(cfg)
  expect_identical(.opal_default_prior_catchability(default$config, default$engine_inputs), 1L)
  user <- s301_setup(s301_quiet(priors(cfg, "catchability", prior = "lognormal", par1 = 0.01,
                                       par2 = 0.5)))
  expect_length(.opal_default_prior_catchability(user$config, user$engine_inputs), 0L)
})

test_that("the table has a row for every observation, with the reason where there is no residual", {
  cfg <- setup_legacy_config("opakapaka")
  x <- s301_attach(cfg)
  x <- osa_quiet(x)
  result <- opal_derived(x, "osa")
  table <- result$residuals
  d <- cfg$data
  expect_identical(sum(table$type == "index"), nrow(d$indices))
  length <- table[table$type == "length", ]
  expect_identical(length(unique(length$sample)), nrow(unique(d$compositions[c("fleet", "year", "month")])))
  expect_identical(table$include, is.finite(table$residual))
  expect_identical(table$include, table$reason == "")
  # Proportions, as the likelihood has them, and whole fish.
  by_sample <- function(column) as.numeric(tapply(length[[column]], length$sample, sum))
  expect_equal(by_sample("predicted"), rep(1, 82))
  expect_equal(by_sample("observed"), rep(1, 82))
  n <- as.numeric(tapply(length$n, length$sample, `[`, 1))
  expect_equal(by_sample("fish"), floor(n + 0.5))
  expect_true(all(length$bin_lower < length$bin_upper))
  expect_identical(names(result$summary)[1:6],
                   c("dataset", "family", "source", "excluded", "failures", "n"))
  expect_equal(result$summary$excluded,
               as.numeric(tapply(!table$include, factor(table$dataset, unique(table$dataset)), sum)))
  expect_equal(result$summary$sdnr,
               as.numeric(tapply(table$residual, factor(table$dataset, unique(table$dataset)),
                                 stats::sd, na.rm = TRUE)))

  # Residuals of the index: those of the 0.2.0 engine at the same estimates.
  old <- s301_quiet(opal_obj(opal_setup(cfg, engine = "0.2.0")))
  old <- osa_table(osa_quiet(s301_attach(old)))
  index <- table[table$type == "index", ]
  cpue <- old[old$type == "cpue", ]
  expect_equal(index$residual[order(index$dataset, index$year)],
               cpue$residual[order(cpue$dataset, cpue$year)], tolerance = 1e-8)
  # And the predicted proportions.
  key <- function(z) order(z$fleet %||% paste0("fleet_", z$fishery), z$year, z$bin_lower)
  was <- old[old$type == "lf", ]
  expect_equal(length$predicted[key(length)],
               (was$predicted / stats::ave(was$predicted, was$row, FUN = sum))[key(was)],
               tolerance = 1e-8)

  # Left out of the fit: a row with the reason.
  out <- cfg
  out$likelihood$use[out$likelihood$component == "index"][1] <- FALSE
  out$likelihood$use[out$likelihood$component == "length_composition" &
                       out$likelihood$target == length$fleet[1]] <- FALSE
  left <- osa_table(osa_quiet(s301_attach(out)))
  gone <- left$reason == "not used in the fit (use = FALSE)"
  expect_identical(nrow(left), nrow(table))
  expect_setequal(unique(left$dataset[gone]), c("CPUE index_1", length$dataset[1]))
  expect_false(any(left$include[gone]))
  expect_true(all(is.na(left$predicted[gone])))

  # The plots draw every residual, in the order of the table.
  p <- plot_osa_residuals(x)
  expect_identical(nrow(p$data), sum(table$include))
  expect_identical(levels(p$data$dataset), unique(table$dataset))
  expect_s3_class(ggplot2::ggplot_build(p), "ggplot_built")
  expect_s3_class(ggplot2::ggplot_build(plot_osa_residuals(x, type = "qq")), "ggplot_built")
  expect_silent(ggplot2::ggplot_build(plot_osa_sdnr(x)))
})

test_that("a choice of fleets or years changes no number, and an unknown one is an error", {
  x <- s301_attach(setup_legacy_config("opakapaka"))
  all <- osa_table(osa_quiet(x))
  some <- osa_table(osa_quiet(x, fleets = "fleet_1", years = 1960:1990))
  chosen <- some$fleet == "fleet_1" & some$year %in% 1960:1990
  expect_identical(some$residual[chosen], all$residual[chosen])
  expect_true(all(some$reason[!chosen & all$include] == "not calculated"))
  expect_error(opal_osa(x, fleets = "nobody"), class = "opal_osa_argument", "fleet_1")
  expect_error(opal_osa(x, years = 1800), class = "opal_osa_argument")
  expect_error(opal_osa(x, types = "weight"), class = "opal_osa_argument", "index and length")
  index <- osa_table(osa_quiet(x, types = "index"))
  expect_identical(index$residual[index$type == "index"], all$residual[all$type == "index"])
  expect_false(any(index$include[index$type == "length"]))
  length <- osa_table(osa_quiet(x, types = "length"))
  expect_identical(length$residual[length$type == "length"], all$residual[all$type == "length"])
  expect_false(any(length$include[length$type == "index"]))
  expect_error(opal_osa(x, max_hours = 0), class = "opal_osa_argument")
  expect_error(opal_osa(s301_object(setup_legacy_config("opakapaka"))), class = "opal_osa_argument",
               "opal_fit")
  old <- s301_attach(s301_quiet(opal_obj(opal_setup(setup_legacy_config("opakapaka"),
                                                    engine = "0.2.0"))))
  expect_error(opal_osa(old, fleets = "fleet_1"), class = "opal_osa_argument", "event_walk")
  expect_error(opal_osa(old, method = "draw"), class = "opal_osa_argument", "event_walk")
  # The caller's random numbers stay.
  set.seed(4)
  before <- .Random.seed
  osa_quiet(x)
  expect_identical(.Random.seed, before)
})

test_that("the expected time is shown or stops a model with random effects, and none without", {
  x <- s301_attach(osa_known_stock())
  testthat::local_mocked_bindings(
    .opal_time_evaluation = function(...) list(tape = 10, evaluation = 60), .package = "opal")
  expect_error(opal_osa(x, method = "one_step", max_hours = 1), class = "opal_osa_too_long", "5 residuals.*max_hours = Inf")
  expect_message(s <- opal_osa(x, method = "one_step"), class = "opal_osa_expected_time", "about 5.*hours")
  # The same numbers, although the long run is cut into parts.
  testthat::local_mocked_bindings(
    .opal_time_evaluation = function(...) list(tape = 0, evaluation = 1e-4), .package = "opal")
  expect_no_message(quick <- opal_osa(x, method = "one_step", max_hours = 1))
  expect_equal(osa_table(s)$residual, osa_table(quick)$residual, tolerance = 1e-6)
  known <- s301_attach(s301_config(estimate = "B0"))
  expect_no_message(opal_osa(known, max_hours = 1e-9))
  expect_identical(.opal_format_duration(5400), "1.5 hours")
  expect_identical(.opal_format_duration(12), "12 seconds")
  expect_identical(.opal_format_duration(19 * 86400), "19 days")
})

test_that("the progress counts what is done, and the calculation leaves TMB's settings (#411)", {
  clock <- list2env(list(each = list(index_obs = c(30, 30), comp_obs = 40),
                         left = list(index_obs = c(60, 60), comp_obs = 40), total = 160,
                         seconds = 1, part = 60, show = TRUE, said = -1e6,
                         started = proc.time()[["elapsed"]]), parent = emptyenv())
  expect_message(.opal_clock_tick(clock, "index_obs", 1:2), class = "opal_osa_progress", "37%")
  expect_silent(.opal_clock_tick(clock, "index_obs", 1:2))
  # A repeat of an outlier does not count again.
  .opal_clock_tick(clock, "index_obs", 1L)
  expect_identical(.opal_clock_left(clock), 40)
  object <- list(env = list2env(list(opal_clock = clock)))
  clock$each$comp_obs <- rep(25, 6)
  expect_identical(.opal_clock_parts(object, "comp_obs", 1:6), c(0, 0, 1, 1, 2, 2))

  before <- TMB::config(DLL = "RTMB")
  seen <- NULL
  testthat::local_mocked_bindings(.opal_predict_index = function(object, cells, ...) {
    seen <<- TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
    data.frame(residual = 0 * cells, reason = "")
  }, .package = "opal")
  osa_quiet(s301_attach(osa_known_stock()))
  expect_equal(seen, 1)
  expect_identical(TMB::config(DLL = "RTMB"), before)
})

test_that("with random recruitment the residuals are those of the 0.2.0 engine in the same order", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  inputs$map$rdev_y <- NULL
  data$sel_fa_external <- NULL
  data$n_season <- 1L
  data$catch_obs_ysf <- data$catch_obs_ysf[, 1L, , drop = FALSE] * 0.2
  # In order of time, which is the order of the new engine.
  data$cpue_data <- data$cpue_data[data$cpue_data$ts <= 12L, ]
  data$cpue_data <- data$cpue_data[order(data$cpue_data$ts, data$cpue_data$index), ]
  data[grep("^wf_", names(data))] <- NULL
  length <- cbind(data.frame(fishery = 1L, year = 2001:2012, month = 1L, ts = 1:12)[c(2, 5, 9), ],
                  `20` = c(3, 0, 5), `40` = 9, `60` = c(4, 6, 0))
  data <- s301_quiet(prep_lf_data(data, length, lf_switch = "multinomial"))
  cfg <- s301_random(s301_quiet(opal_from_legacy(data, list(first_year = 2001, dt = 1),
                                                 inputs$parameters, inputs$map)))
  one <- function(engine) {
    fit <- s301_quiet(opal_fit(opal_obj(opal_setup(cfg, engine = engine)), check = FALSE))
    osa_table(osa_quiet(fit))
  }
  old <- one("0.2.0")
  new <- one("event_walk")
  expect_identical(unique(new$source), "RTMB marginal OSA")
  of <- function(z, type) z$residual[z$type == type][order(z$dataset[z$type == type],
                                                           z$year[z$type == type],
                                                           z$bin_lower[z$type == type])]
  expect_equal(of(new, "index"), of(old, "cpue"), tolerance = 1e-4)
  # Whole numbers of fish are not rounded, so the random points in their ranges are the same too.
  expect_equal(of(new, "length"), of(old, "lf"), tolerance = 1e-4)
})

test_that("the time of an observation is that of the table `timing`, the middle of an interval", {
  cfg <- engine_config()
  k <- which(cfg$timing$process == "index")
  cfg$timing$fraction[k] <- c(0, 0.25, 0.5, 0.2, 0)
  cfg$timing$fraction_end[k] <- c(NA, NA, NA, 0.6, 1)
  cfg$timing$step[k[5]] <- NA
  d <- cfg$data$indices
  when <- .opal_osa_when(cfg, "index", d$index, d)
  expect_equal(when$t, c(2001, 2002.25, 2003.5, 2004.4, NA))
  expect_identical(when$step, c(1:4, NA))
  expect_identical(.opal_osa_unused(c(FALSE, TRUE, TRUE), c(1L, NA, 1L)),
                   c("not used in the fit (use = FALSE)", "outside the model years",
                     "no fish in the size range, or a sample size of 0"))
})

# Fast residuals: R/opal-osa-draw.R --------------------------------------------------------------

test_that("the draw has the distribution given all data, and the residuals are those at it", {
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  x <- s301_attach(osa_random_q(osa_known_stock(sd)))
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  # log q given all data is normal: the weighted mean of the values, with SD 1 / sqrt(sum(w)).
  w <- 1 / sd^2
  target <- .opal_draw_target(.opal_object_inputs(x), x$fit$parameters, .opal_engine_objective)
  chains <- .opal_draw_chains(target, 600L, 3L)
  q <- chains$samples[-seq_len(600), , "log_cpue_q"]
  expect_true(chains$settled)
  # Four standard errors of 300 independent draws.
  expect_equal(mean(q), sum(w * d) / sum(w), tolerance = 4 / sqrt(300 * sum(w)) / abs(mean(q)))
  expect_equal(stats::sd(q) * sqrt(sum(w)), 1, tolerance = 4 / sqrt(600))

  before <- TMB::config(DLL = "RTMB")
  expect_message(y <- opal_osa(x, seed = 5), class = "opal_osa_draw", "one_step")
  expect_identical(TMB::config(DLL = "RTMB"), before)
  result <- opal_derived(y, "osa")
  drawn <- result$random_effects
  log_q <- drawn$value[drawn$parameter == "log_cpue_q"]
  # Every value has a residual, the first one too.
  expect_equal(result$residuals$residual, (d - log_q) / sd, tolerance = 1e-3)
  expect_identical(unique(result$residuals$source), "one draw of the random effects")
  rdev <- drawn[drawn$parameter == "rdev_est", ]
  expect_equal(rdev$standard, rdev$value / 1e-5)
  expect_true(all(is.na(drawn$standard[drawn$parameter == "log_cpue_q"])))
  # The seed gives the draw.
  expect_identical(opal_derived(s301_quiet(opal_osa(x, seed = 5)), "osa")$residuals, result$residuals)
  other <- opal_derived(s301_quiet(opal_osa(x, seed = 6)), "osa")$random_effects
  expect_false(isTRUE(all.equal(other$value, drawn$value)))
  # The plots say what they show.
  expect_identical(plot_osa_residuals(y)$labels$y, "Residual at one draw of the random effects")
  expect_match(plot_osa_sdnr(y)$labels$x, "one draw of the random effects")
  expect_identical(plot_osa_residuals(osa_quiet(x))$labels$y, "OSA residual")
})

test_that("a draw that does not settle gives no residuals, after a longer try", {
  x <- s301_attach(osa_random_q(osa_known_stock()))
  tried <- integer()
  settled_at <- Inf
  testthat::local_mocked_bindings(.opal_draw_chains = function(target, n, seed) {
    tried <<- c(tried, n)
    list(last = target$object$par, rhat = 1.4, ess = 7, settled = n >= settled_at)
  }, .package = "opal")
  expect_error(opal_osa(x), class = "opal_osa_draw_unsettled", "R-hat is 1.4.*draws 7.*one_step")
  expect_identical(tried, .opal_draw_lengths)
  tried <- integer()
  settled_at <- 600L
  expect_message(opal_osa(x), class = "opal_osa_draw")
  expect_identical(tried, c(150L, 600L))
  # A model without random effects draws nothing.
  tried <- integer()
  expect_no_message(opal_osa(s301_attach(s301_config(estimate = "B0"))))
  expect_length(tried, 0L)
})

test_that("chains that disagree are not taken for settled", {
  target <- list(object = list(par = c(a = 0)))
  testthat::local_mocked_bindings(.package = "SparseNUTS", sample_snuts = function(...) {
    list(monitor = data.frame(rhat = now[1], ess_bulk = now[2]), samples = array(0, c(4, 2, 2)))
  })
  settled <- function(rhat, ess) {
    now <<- c(rhat, ess)
    .opal_draw_chains(target, 2L, 1L)$settled
  }
  now <- NULL
  expect_true(settled(1.05, 60))
  expect_false(settled(1.2, 60))
  expect_false(settled(1.05, 30))
  expect_false(settled(NA, 60))
})
