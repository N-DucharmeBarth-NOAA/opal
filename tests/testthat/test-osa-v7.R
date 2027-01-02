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
# Random recruitment with an index and length samples of two fleets.
osa_small_config <- function() {
  cfg <- s301_random(engine_config())
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- "multinomial"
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

test_that("residuals with and without averaging over catchability agree (#444)", {
  sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  known <- function(average, init = 0.003) {
    cfg <- ac_edit(osa_known_stock(sd), estimate = TRUE, init = init)
    s301_attach(ac_set(cfg, average = average))
  }
  x <- known("auto")
  expect_identical(x$engine_inputs$averaged, "log_cpue_q")
  averaged <- osa_table(osa_quiet(x))
  # The setting and `random = TRUE` in the table give the same ones.
  expect_equal(averaged, osa_table(osa_quiet(s301_attach(osa_random_q(osa_known_stock(sd))))))
  expect_match(averaged$reason[1], "^informs catchability")
  # As a fixed effect at its best value: for a normal the five residuals have the sum of squares of the
  # other four, and the first has one.
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  fixed <- osa_table(osa_quiet(known("no", exp(sum(d / sd^2) / sum(1 / sd^2)))))
  expect_true(all(fixed$include))
  expect_equal(sum(averaged$residual[-1]^2), sum(fixed$residual^2), tolerance = 1e-4)
  # In a model with length samples of 2 fleets the other data have nearly the same residuals.
  fitted <- function(average) {
    cfg <- parameter_values(osa_small_config(), "catchability", estimate = TRUE)
    osa_table(osa_quiet(s301_quiet(opal_fit(s301_object(ac_set(cfg, average = average)),
                                            check = FALSE))))
  }
  a <- fitted("auto")
  b <- fitted("no")
  expect_identical(a[c("type", "year", "bin", "observed")], b[c("type", "year", "bin", "observed")])
  expect_identical(which(a$include != b$include), 1L)
  length <- a$type == "length" & a$include
  expect_gt(sum(length), 50)
  expect_gt(stats::cor(a$residual[length], b$residual[length]), 0.999)
  expect_lt(stats::median(abs(a$residual - b$residual)[length]), 0.01)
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

test_that("a random effect without a distribution or a prior stops the residuals", {
  cfg <- osa_known_stock()
  # Catchability stays a fixed effect, also when opal averages over an uncentred one (#444).
  cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", "centred")
  b0 <- cfg$parameters$parameter == "B0"
  cfg$parameters$random[b0] <- TRUE
  cfg$parameters$estimate[cfg$parameters$parameter == "catchability"] <- TRUE
  # opal_setup() refuses such a model (#361). An object can still have one, by an older version or by
  # hand: here the priors are taken from the inputs of a model with them.
  expect_error(s301_setup(cfg), class = "opal_setup_random_density")
  x <- s301_attach(s301_lognormal(cfg, "B0", 660, 0.5))
  real <- .opal_object_inputs
  without <- function(change) {
    testthat::local_mocked_bindings(.opal_object_inputs = function(x) change(real(x)), .package = "opal",
                                    .env = parent.frame())
  }
  without(function(inputs) {
    inputs$priors$use <- rep(FALSE, nrow(inputs$priors))
    inputs
  })
  expect_error(osa_quiet(x), class = "opal_osa_no_prior", "log_B0.*is random")
  # Also the fast ones, and before anything is drawn.
  testthat::with_mocked_bindings(
    expect_error(opal_osa(x), class = "opal_osa_no_prior", "log_B0.*neither fast nor exact"),
    .opal_draw_random_effects = function(...) stop("drawn"), .package = "opal")
  # Recruitment without weight, which the chains did not settle on, with advice that led nowhere.
  free <- s301_attach(s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)))
  without(function(inputs) {
    inputs$options$lambda_recruitment <- 0
    inputs
  })
  for (method in c("draw", "one_step")) {
    expect_error(opal_osa(free, method = method), class = "opal_osa_no_prior", "rdev_est.*is random")
  }
  without(identity)
  inputs <- .opal_object_inputs(x)
  inputs$priors <- data.frame(parameter = "log_B0", position = 1L, distribution = "normal",
                              par1 = 6, par2 = 1, lambda = 1, use = TRUE)
  expect_silent(.opal_osa_check_priors(inputs))
  inputs$priors$lambda <- 0
  expect_error(.opal_osa_check_priors(inputs), class = "opal_osa_no_prior")
  # Deviations whose distribution has no weight are no different.
  inputs$random <- "rdev_est"
  expect_silent(.opal_osa_check_priors(inputs))
  inputs$options$lambda_recruitment <- 0
  expect_error(.opal_osa_check_priors(inputs), class = "opal_osa_no_prior", "rdev_est")
})

test_that("blank residuals are counted as failures and in one warning", {
  table <- data.frame(dataset = "CPUE a", distribution = "lognormal", source = "s",
                      residual = c(0.1, NA, NA, NA, -0.4, NA), include = c(TRUE, rep(FALSE, 3), TRUE, FALSE),
                      reason = c("", .opal_reason$steps, .opal_reason$nonfinite,
                                 .opal_reason_outlier(TRUE), "", "lambda = 0"))
  summary <- .opal_osa_summary(table, 0.95)
  expect_identical(summary$failures, 2L)
  expect_identical(summary$excluded, 4L)
  expect_warning(.opal_osa_warn(table), class = "opal_osa_blank",
                 "3 of 5 residuals are blank.*1: could not.*1: non-finite.*1: extreme outlier")
  expect_silent(.opal_osa_warn(table[c(1, 5, 6), ]))
  # From opal_osa() itself: an index value 20 SDs off, with its walk cut short.
  x <- s301_attach(osa_known_stock())
  testthat::local_mocked_bindings(.opal_predict_index = function(object, cells, ...) {
    data.frame(residual = NA_real_, reason = rep(.opal_reason$steps, length(cells)))
  }, .package = "opal")
  expect_warning(suppressMessages(opal_osa(x, method = "one_step")), class = "opal_osa_blank", "5 of 5")
})

test_that("the summary has the mean with its limit, for an index also of its last 20 years", {
  year <- 1991:2020
  z <- data.frame(dataset = "CPUE a", type = "index", distribution = "lognormal", source = "s",
                  year = year, step = seq_along(year), residual = ifelse(year > 2000, 0.5, -0.1), include = TRUE, reason = "")
  z[z$year == 2005, c("residual", "include", "reason")] <- list(NA, FALSE, "not calculated")
  comps <- transform(z, dataset = "LF a", type = "length")
  s <- .opal_osa_summary(rbind(z, comps), 0.95)
  expect_equal(s$mean, rep((19 * 0.5 - 10 * 0.1) / 29, 2))
  expect_equal(s$mean_limit, rep(1.959964 / sqrt(29), 2), tolerance = 1e-6)
  expect_equal(s$mean_late, c(0.5, NA))
  expect_equal(s$mean_late_limit, c(1.959964 / sqrt(19), NA), tolerance = 1e-6)
  none <- .opal_osa_summary(transform(z, residual = NA_real_, include = FALSE), 0.95)
  expect_true(all(is.na(none[c("mean", "mean_limit", "mean_late", "mean_late_limit")])))
})

test_that("the last 20 years are those of the index, also where they were not calculated", {
  table <- data.frame(dataset = "CPUE a", distribution = "lognormal", type = "index", source = "s",
                      year = 1991:2020, step = 1:30, residual = NA_real_, include = FALSE,
                      reason = "not calculated")
  early <- table$year <= 2000
  table$residual[early] <- -0.8
  table$include[early] <- TRUE
  table$reason[early] <- ""
  late <- function(table) unlist(.opal_osa_summary(table, 0.95)[c("mean_late", "mean_late_limit")], use.names = FALSE)
  expect_identical(late(table), c(NA_real_, NA_real_))
  table[11:12, c("residual", "include", "reason")] <- list(0.5, TRUE, "")
  expect_equal(late(table), c(0.5, qnorm(0.975) / sqrt(2)))
  # Years that are not in the fit do not count.
  table$reason[21:30] <- "lambda = 0"
  expect_equal(late(table), c(mean(rep(c(-0.8, 0.5), c(10, 2))), qnorm(0.975) / sqrt(12)))
  table$reason[21:30] <- rep(c(.opal_osa_unused(FALSE, 1L), "outside the model years"), 5)
  table$step[seq(22, 30, 2)] <- NA
  expect_equal(late(table)[2], qnorm(0.975) / sqrt(12))
})

test_that("an index with two versions of catchability is two datasets", {
  cfg <- vary(engine_config(), "catchability", "cpue", by = by_blocks(2003))
  x <- s301_attach(s301_quiet(cfg))
  y <- osa_quiet(x)
  table <- osa_table(y)
  index <- table[table$type == "index", ]
  names <- rep(c("CPUE cpue (cpue_2001)", "CPUE cpue (cpue_2003)"), 2:3)
  expect_identical(index$dataset[order(index$year)], names)
  # The same names as in the table of weights.
  w <- s301_quiet(opal_data_weights(y))
  expect_true(all(sub("^CPUE ", "", unique(names)) %in% unlist(lapply(w, as.character))))
  expect_identical(opal_derived(y, "osa")$summary$n[1:2], 2:3)
  # Values that are not in the fit have the name of their time.
  unused <- cfg
  unused$likelihood$use[unused$likelihood$component == "index"] <- FALSE
  index <- osa_table(osa_quiet(s301_attach(s301_quiet(unused))))
  index <- index[index$type == "index", ]
  expect_identical(index$dataset[order(index$year)], names)
})

test_that("the only value of an averaged catchability has no residual, fast or exact", {
  cfg <- osa_random_q(osa_known_stock(sd = 0.2, value = 1.1, index_years = 3L))
  x <- s301_attach(cfg)
  for (method in c("draw", "one_step")) {
    y <- s301_quiet(opal_osa(x, method = method))
    table <- osa_table(y)
    expect_identical(table$reason, .opal_reason$only)
    expect_identical(table$residual, NA_real_)
    for (type in c("time", "qq")) {
      expect_error(plot_osa_residuals(y, type = type), class = "opal_osa_nothing_to_plot",
                   "none of the 1 observations.*1: informs catchability")
    }
  }
  inputs <- .opal_object_inputs(s301_attach(osa_random_q(osa_known_stock())))
  expect_identical(.opal_catchability_reason(inputs), c(.opal_reason$catchability, rep("", 4)))
  # One whose other values have no weight is the only one too.
  inputs$index_records$lambda[-4] <- 0
  expect_identical(.opal_catchability_reason(inputs), c("", "", "", .opal_reason$only, ""))
})

test_that("parts calculated apart make the table of one calculation", {
  x <- s301_attach(osa_small_config())
  all <- osa_table(osa_quiet(x))
  parts <- list(list(types = "index"), list(types = "length", years = 2001:2002),
                list(types = "length", years = 2003:2005))
  tables <- lapply(parts, function(p) osa_table(do.call(osa_quiet, c(list(x), p))))
  key <- c("dataset", "year", "bin")
  joined <- do.call(rbind, lapply(tables, function(t) t[t$reason != "not calculated", ]))
  joined <- unique(joined[c(key, "residual", "reason")])
  found <- merge(all[key], joined, sort = FALSE, all.x = TRUE)
  expect_identical(nrow(joined), nrow(all))
  k <- match(.opal_key(all$dataset, all$year, all$bin), .opal_key(joined$dataset, joined$year, joined$bin))
  expect_equal(joined$residual[k], all$residual, tolerance = 1e-6)
  expect_identical(joined$reason[k], all$reason)
})

test_that("bins of samples that are not in the fit are in order", {
  cfg <- osa_small_config()
  rows <- sample(nrow(cfg$data$compositions))
  cfg$likelihood$use[cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "b"] <- FALSE
  x <- s301_attach(cfg)
  x$config$data$compositions <- x$config$data$compositions[rows, ]
  inputs <- x$engine_inputs
  inputs$composition_records <- inputs$composition_records[0, ]
  table <- .opal_osa_composition_table(x, inputs, x$fit$parameters, NULL, NULL)
  by <- split(table, table$sample)
  expect_true(all(vapply(by, function(s) identical(s$bin, seq_len(nrow(s))) && !is.unsorted(s$bin_lower), NA)))
})

test_that("the message on a draw gives the call for the last 20 years of the indices", {
  said <- function(years, evaluation = 1e-3, max_hours = 24) {
    conditionMessage(tryCatch(.opal_inform_draw(years, evaluation, max_hours), message = identity))
  }
  expect_match(said(1950:2020), 'types = "index", years = 2001:2020).', fixed = TRUE)
  expect_match(said(2010:2020), "years = 2010:2020).", fixed = TRUE)
  expect_match(said(integer()), 'method = "one_step").', fixed = TRUE)
  # 20 values x 63 evaluations x 10 s, near enough to a limit of 10 hours to lift it.
  expect_match(said(1950:2020, 10), "years = 2001:2020), which will take at least 3.5 hours.", fixed = TRUE)
  expect_match(said(1950:2020, 10, 10),
               "years = 2001:2020, max_hours = Inf, directory = \"osa_exact\"), which will take at least 3.5 hours.", fixed = TRUE)
})

test_that("the call that lifts the limit repeats what was asked for", {
  expect_identical(.opal_osa_call(123, 0.95, "osa", NULL, NULL, NULL),
                   'opal_osa(x, method = "one_step", max_hours = Inf)')
  expect_identical(.opal_osa_call(NULL, 0.9, "late", "index", c("a", "b"), 2001:2020), paste0(
    'opal_osa(x, method = "one_step", seed = NULL, conf = 0.9, name = "late", types = "index", ',
    'fleets = c("a", "b"), years = 2001:2020, max_hours = Inf)'))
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
  two$options$lambda_prior <- 1
  two$priors$lambda <- 0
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
  expect_error(opal_osa(x, method = "exact"), class = "opal_osa_argument", "one_step")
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

test_that("years without data between those with data are ignored, so that the printed call runs", {
  cfg <- s301_config(estimate = "B0")
  cfg$data$indices <- cfg$data$indices[cfg$data$indices$year %in% c(2001, 2003, 2005), ]
  row.names(cfg$data$indices) <- NULL
  x <- s301_attach(cfg)
  expect_identical(osa_table(osa_quiet(x, years = 2001:2005)), osa_table(osa_quiet(x)))
  some <- osa_table(osa_quiet(x, years = 2002:2005))
  expect_identical(some$year[some$include], c(2003L, 2005L))
  expect_error(opal_osa(x, years = c(2002, 2004)), class = "opal_osa_argument", "2001, 2003")
  # Outside the range of the data a year is a mistake, as is one that is no year.
  expect_error(opal_osa(x, years = 2003:2006), class = "opal_osa_argument", "Not '2006'")
  expect_error(opal_osa(x, years = c(2001, 2002.5)), class = "opal_osa_argument", "2002.5")
  expect_error(opal_osa(x, years = c("2001", "then")), class = "opal_osa_argument", "then")
  expect_error(opal_osa(x, years = integer()), class = "opal_osa_argument")
})

test_that("the message on a draw has the years of the index values in the fit", {
  cfg <- s301_random(s301_config(value = c(1.3, 0.9, 1), sd = c(0.1, 0.2, 0.2), index_years = c(1L, 3L, 5L),
                                 estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))
  said <- function(cfg) {
    text <- NULL
    withCallingHandlers(s301_quiet(withCallingHandlers(
      x <- opal_osa(s301_attach(cfg)),
      opal_osa_draw = function(m) text <<- conditionMessage(m))))
    call <- regmatches(text, regexpr("opal_osa[(]x.*?[)](?=[.,])", text, perl = TRUE))
    # The call runs.
    y <- s301_quiet(eval(parse(text = call)[[1L]], list(x = x), asNamespace("opal")))
    expect_true("osa_exact" %in% names(y$derived))
    call
  }
  expect_match(said(cfg), "years = 2001:2005", fixed = TRUE)
  # A value after the last model year.
  late <- cfg
  late$data$indices <- rbind(cfg$data$indices, transform(cfg$data$indices[3, ], year = 2009L))
  k <- which(late$timing$process == "index")
  late$timing <- rbind(late$timing, transform(late$timing[k[3], ], year = 2009L, step = NA_integer_))
  row.names(late$data$indices) <- row.names(late$timing) <- NULL
  inputs <- .opal_object_inputs(s301_attach(cfg))
  expect_identical(.opal_osa_when(late, "index", late$data$indices$index, late$data$indices)$step[4], NA_integer_)
  testthat::local_mocked_bindings(.opal_draw_random_effects = function(inputs, parameters, ...) {
    list(parameters = parameters, evaluation = 0)
  }, .package = "opal")
  # No index in the fit: the call for all.
  none <- cfg
  none$likelihood$lambda[none$likelihood$component == "index"] <- 0
  expect_message(opal_osa(s301_attach(none)), class = "opal_osa_draw", "method = \"one_step\")", fixed = TRUE)
})

test_that("the expected time is shown or stops a model with random effects, and none without", {
  x <- s301_attach(osa_known_stock())
  testthat::local_mocked_bindings(
    .opal_time_evaluation = function(...) 1e-4, .opal_time_residuals = function(..., each, quick) {
      list(seconds = list(index_obs = 60, comp_obs = 60), tape = 10)
    }, .package = "opal")
  expect_error(opal_osa(x, method = "one_step", max_hours = 1), class = "opal_osa_too_long",
               "5 residuals.*about 5.*hours.*max_hours = Inf")
  # 5 values x 63 evaluations x 60 s, and the taping.
  expect_message(s <- opal_osa(x, method = "one_step"), class = "opal_osa_expected_time", "about 5.5 hours")
  # The same numbers, although the long run is cut into parts.
  testthat::local_mocked_bindings(
    .opal_time_residuals = function(..., each, quick) {
      list(seconds = list(index_obs = 1e-4, comp_obs = 1e-4), tape = 0)
    }, .package = "opal")
  expect_no_message(quick <- opal_osa(x, method = "one_step", max_hours = 1))
  expect_equal(osa_table(s)$residual, osa_table(quick)$residual, tolerance = 1e-6)
  # Where one evaluation is already too slow no residual is tried.
  testthat::local_mocked_bindings(
    .opal_time_evaluation = function(...) 60,
    .opal_time_residuals = function(...) stop("not to be called"), .package = "opal")
  expect_error(opal_osa(x, method = "one_step", max_hours = 1), class = "opal_osa_too_long", "more than 5.*hours")
  known <- s301_attach(s301_config(estimate = "B0"))
  expect_no_message(opal_osa(known, max_hours = 1e-9))
  expect_identical(.opal_format_duration(5400), "1.5 hours")
  expect_identical(.opal_format_duration(12), "12 seconds")
  expect_identical(.opal_format_duration(19 * 86400), "19 days")
})

test_that("the time of a residual comes from calls for one and for three of them", {
  asked <- list()
  testthat::local_mocked_bindings(
    .opal_trial = function(name, ...) function(cells) asked[[length(asked) + 1L]] <<- cells,
    # 2 s for the tape and 0.1 s for each evaluation.
    .opal_seconds = function(code) {
      force(code)
      2 + 0.1 * sum(each$comp_obs[asked[[length(asked)]]])
    }, .package = "opal")
  each <- list(index_obs = c(22, 22), comp_obs = c(0, 4, 8, 6, 0, 10, 3, 5))
  timed <- .opal_time_residuals(NULL, NULL, NULL, each, 0.01)
  expect_identical(asked, list(4L, 4L, c(2L, 4L, 7L)))
  expect_equal(timed, list(seconds = list(index_obs = 0.01, comp_obs = 0.1), tape = 2))

})

test_that("the time of a residual is measured for both kinds of data", {
  cfg <- osa_small_config()
  x <- s301_attach(cfg)
  inputs <- .opal_object_inputs(x)
  chosen <- list(indices = cfg$data$indices)
  walk <- .opal_engine(x$fit$parameters, inputs)
  e <- .opal_expected_evaluations(inputs, x$fit$parameters, walk, chosen, integer())
  expect_equal(e$all$index_obs, rep(63, 5))
  expect_identical(e$before, 0)
  # Every bin that has a residual, and no other.
  table <- osa_table(osa_quiet(x))
  expect_identical(sum(e$each$comp_obs > 0), sum(table$include & table$type == "length"))
  # The trial calls are real, but the clock is not, so that a busy machine changes nothing: 2 s for the
  # tape and 0.1 s for each observation that RTMB gives a value.
  real <- .opal_predict
  calls <- list()
  testthat::local_mocked_bindings(
    .opal_predict = function(object, name, subset, ...) {
      q <- real(object, name, subset, ...)
      calls[[length(calls) + 1L]] <<- list(name = name, subset = subset, done = sum(q$reason == ""))
      q
    },
    .opal_seconds = function(code) {
      before <- length(calls)
      force(code)
      expect_length(calls, before + 1L)
      2 + 0.1 * calls[[length(calls)]]$done
    }, .package = "opal")
  timed <- s301_quiet(.opal_time_residuals(inputs, x$fit$parameters, chosen, e$each, 1e-6, walk))
  # For each kind one observation twice and then three, each with a value.
  of <- vapply(calls, `[[`, "", "name")
  expect_identical(of, rep(c("index_obs", "comp_obs"), each = 3))
  expect_equal(vapply(calls, `[[`, 1, "done"), rep(c(1, 1, 3), 2))
  for (name in names(e$each)) {
    three <- calls[[max(which(of == name))]]$subset
    expect_equal(timed$seconds[[name]], 0.2 / sum(e$each[[name]][three[-2L]]), tolerance = 1e-10)
  }
})

test_that("the trial calls are those of the calculation", {
  sd <- rep(0.02, 5)
  cfg <- osa_random_q(osa_known_stock(sd))
  x <- s301_attach(cfg)
  inputs <- .opal_object_inputs(x)
  # The last value has a catchability of its own: without it no value has a finite integral (Gemini SF4).
  q <- inputs$index_records$catchability[1]
  new <- nrow(inputs$versions) + 1L
  inputs$index_records$catchability[5] <- new
  own <- inputs$version_values$parameter == "log_cpue_q" & inputs$version_values$version == q
  inputs$version_values <- rbind(inputs$version_values,
                                 transform(inputs$version_values[own, ], version = new, position = 2L))
  inputs$versions <- rbind(inputs$versions, transform(inputs$versions[q, ], version = new, name = "later"))
  inputs$parameters$log_cpue_q <- rep(log(0.003), 2)
  inputs$map$log_cpue_q <- NULL
  walk <- .opal_engine(inputs$parameters, inputs)
  ask <- .opal_trial("index_obs", inputs, inputs$parameters, list(), walk, integer())
  expect_identical(.opal_with_tape_settings(ask(3L))$reason, "")
  # The step is half the SD with the weight and the extra SD.
  steps <- NULL
  testthat::local_mocked_bindings(.opal_predict = function(..., h) steps <<- c(steps, h), .package = "opal")
  ask(3L)
  inputs$index_records$lambda[3] <- 0.25
  .opal_trial("index_obs", inputs, inputs$parameters, list(), walk, integer())(3L)
  expect_equal(steps, c(0.01, 0.02))
  # Of counts and shares only one kind is asked for.
  asked <- list()
  testthat::local_mocked_bindings(
    .opal_trial = function(...) structure(function(cells) asked[[length(asked) + 1L]] <<- cells,
                                          counts = rep(c(TRUE, FALSE), 4)),
    .opal_seconds = function(code) { force(code); 9 }, .package = "opal")
  .opal_time_residuals(NULL, NULL, NULL, list(comp_obs = rep(c(20, 300), 4)), 0.01)
  expect_true(all(unlist(asked) %% 2 == 0))
})

test_that("the expected number of counts follows the length of the sums", {
  cfg <- s301_random(engine_config())
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- "dirichlet_multinomial"
  # A bin without fish: from 0 on the sum has to get past all the counts between.
  cfg$data$compositions$count[cfg$data$compositions$bin_lower == 30] <- 0
  x <- s301_attach(cfg)
  inputs <- .opal_object_inputs(x)
  walk <- .opal_engine(x$fit$parameters, inputs)
  data <- s301_quiet(.opal_residual_data(inputs$composition_records, inputs$comp_obs))
  usual <- .opal_expected_count_walk(data, inputs, x$fit$parameters, walk)
  small <- x$fit$parameters
  small$log_lf_tau[] <- -30
  expect_gt(.opal_expected_count_walk(data, inputs, small, walk), usual + 10)
  evaluations <- function() {
    sum(.opal_expected_evaluations(inputs, small, walk, list(indices = cfg$data$indices), integer())$each$comp_obs)
  }
  long <- evaluations()
  testthat::local_mocked_bindings(.opal_expected_count_walk = function(...) 25, .package = "opal")
  expect_gt(long, evaluations() + 100)
})

test_that("quantities with standard errors are not on the tapes of residuals", {
  cfg <- s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))
  x <- s301_attach(cfg)
  seen <- NULL
  real <- .opal_engine_object
  opal_rtmb(x)
  testthat::local_mocked_bindings(.opal_engine_object = function(inputs, ...) {
    seen <<- c(seen, length(inputs$outputs))
    real(inputs, ...)
    # The time of an evaluation is taken with the runtime of the object, which leaves them out itself.
  }, .opal_time_evaluation = function(...) 1e-4, .package = "opal")
  expect_gt(length(.opal_object_inputs(x)$outputs), 0L)
  osa_quiet(x)
  s301_quiet(opal_osa(x))
  expect_gt(length(seen), 2L)
  expect_true(all(seen == 0))
})

test_that("the progress counts what is done, and the calculation leaves TMB's settings (#411)", {
  clock <- list2env(list(each = list(index_obs = c(30, 30), comp_obs = 40),
                         left = list(index_obs = c(60, 60), comp_obs = 40), total = 160,
                         part = 60, show = TRUE, said = -1e6,
                         started = proc.time()[["elapsed"]]), parent = emptyenv())
  expect_message(.opal_clock_tick(clock, "index_obs", 1:2), class = "opal_osa_progress", "37%")
  expect_silent(.opal_clock_tick(clock, "index_obs", 1:2))
  clock$left$before <- c(5, 5)
  .opal_clock_before(clock)
  expect_identical(clock$left$before, 5)
  clock$left$before <- NULL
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
  seen <- NULL
  testthat::local_mocked_bindings(.opal_given_before = function(..., expected) {
    seen <<- TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
    stop("enough")
  }, .package = "opal")
  cfg <- osa_small_config()
  x <- s301_attach(cfg)
  inputs <- .opal_object_inputs(x)
  expect_error(s301_quiet(.opal_engine_composition_residuals(
    inputs, .opal_engine_objective, x$fit$parameters)), "enough")
  expect_equal(seen, 1)
  expect_identical(TMB::config(DLL = "RTMB"), before)
})

test_that("with random recruitment the residuals are those of the 0.2.0 engine in the same order", {
  inputs <- opal_example_inputs()
  data <- inputs$data
  inputs$map$rdev_y <- NULL
  data$sel_fa_external <- NULL
  data$n_season <- 1L
  # The new engine gives integrated deviations the full adjustment (#361), 0.2.0 what the data say.
  data$bias_adj_y <- rep(1, length(data$bias_adj_y))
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
  before <- TMB::config(DLL = "RTMB")
  # A fit away from the starting values: the residuals are at the fit.
  x <- s301_attach(osa_random_q(osa_known_stock(sd)), shift = 0.4)
  expect_equal(x$fit$parameters$log_B0, x$parameters$log_B0 + 0.4)
  d <- log(c(1.3, 1.1, 0.9, 0.8, 1)) - osa_log_stock(x)
  # log q given all data is normal: the weighted mean of the values, with SD 1 / sqrt(sum(w)).
  w <- 1 / sd^2
  target <- .opal_draw_target(.opal_object_inputs(x), x$fit$parameters, .opal_engine_objective)
  set.seed(3)
  chains <- .opal_draw_chains(target, 600L)
  q <- chains$samples[-seq_len(600), , "log_cpue_q"]
  expect_true(chains$settled)
  expect_identical(chains$last, unname(chains$samples[1200, 1, seq_along(target$object$par)]))
  # Four standard errors of 300 independent draws.
  expect_equal(mean(q), sum(w * d) / sum(w), tolerance = 4 / sqrt(300 * sum(w)) / abs(mean(q)))
  expect_equal(stats::sd(q) * sqrt(sum(w)), 1, tolerance = 4 / sqrt(600))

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

test_that("a shared deviation is one drawn value, with the SD of its density", {
  drawn <- function(preset, ...) {
    cfg <- s301_random(s301_config(sd = rep(100, 5), estimate = c("B0", "recruitment_deviation"), rec_lambda = 1,
                                   preset = preset))
    rdev <- which(cfg$parameters$parameter == "recruitment_deviation")
    cfg$parameters$share[rdev[2:5]] <- "tied"
    inputs <- .opal_object_inputs(s301_object(cfg))
    parameters <- inputs$parameters
    parameters$rdev_est <- c(0.6, rep(-0.9, 4))
    # The density of the objective itself says what the SD is: a unit of `standard` is half a unit of it.
    term <- function(z) {
      .opal_deviation_term(c(0, rep(z, 4)), "rdev_est", exp(parameters$log_sigma_r), inputs,
                           inputs$options$lambda_recruitment)
    }
    out <- .opal_drawn_effects(inputs, parameters)
    expect_equal(out$standard[2]^2 / 2, term(-0.9) - term(0), tolerance = 1e-10)
    out
  }
  one <- drawn("default")
  expect_identical(one$element, 1:2)
  expect_equal(one$value, c(0.6, -0.9))
  expect_equal(one$standard, c(0.6, -0.9) / 0.6, tolerance = 1e-10)
  # opal 0.2.0 counts every element: the SD of four is half as large.
  expect_equal(drawn("legacy")$standard, c(0.6, -0.9 * 2) / 0.6, tolerance = 1e-10)
  # A weight and a normal prior of their own.
  inputs <- .opal_object_inputs(s301_object(s301_random(
    s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))))
  inputs$options$lambda_recruitment <- 0.25
  parameters <- inputs$parameters
  parameters$rdev_est <- c(0.3, 0.6, 0, 0, 0)
  expect_equal(.opal_drawn_effects(inputs, parameters)$standard[1:2], c(0.3, 0.6) / 1.2, tolerance = 1e-10)
  inputs$priors <- data.frame(parameter = "rdev_est", position = 1L, distribution = "normal", par1 = 1,
                              par2 = 1.2, lambda = 1, use = TRUE)
  expect_equal(.opal_drawn_effects(inputs, parameters)$standard[1], (0.3 - 0.5) / (1.2 / sqrt(2)),
               tolerance = 1e-10)
})

test_that("a draw that does not settle gives no residuals, after a longer try", {
  x <- s301_attach(osa_random_q(osa_known_stock()))
  tried <- integer()
  settled_at <- Inf
  testthat::local_mocked_bindings(.opal_draw_chains = function(target, n) {
    tried <<- c(tried, n)
    list(last = target$object$par, rhat = 1.4, ess = 7, settled = n >= settled_at)
  }, .package = "opal")
  expect_error(opal_osa(x), class = "opal_osa_draw_unsettled", "R-hat is 1.4.*draws 7.*one_step")
  expect_identical(tried, .opal_draw_lengths)
  tried <- integer()
  settled_at <- 600L
  expect_message(opal_osa(x), class = "opal_osa_draw")
  expect_identical(tried, .opal_draw_lengths)
  # A model without random effects draws nothing.
  tried <- integer()
  expect_no_message(opal_osa(s301_attach(s301_config(estimate = "B0"))))
  expect_length(tried, 0L)
})

test_that("a draw that takes long says so first", {
  target <- list(object = list(par = 0, gr = function(par) 0))
  testthat::local_mocked_bindings(.opal_seconds = function(code) 3 * 0.05, .package = "opal")
  # 2 chains x 300 steps x 20 gradients of 0.05 s.
  expect_message(.opal_inform_draw_time(target, 150L), class = "opal_osa_expected_time", "10 minutes")
  testthat::local_mocked_bindings(.opal_seconds = function(code) 3 * 0.001, .package = "opal")
  expect_silent(.opal_inform_draw_time(target, 150L))
})

test_that("chains that disagree are not taken for settled", {
  target <- list(object = list(par = c(a = 0)), variance = matrix(1))
  testthat::local_mocked_bindings(.package = "SparseNUTS", sample_snuts = function(...) {
    TMB::config(optimize.instantly = 1L - before$optimize.instantly, DLL = "RTMB")
    list(monitor = data.frame(rhat = now[1], ess_bulk = now[2]), samples = array(1:16, c(4, 2, 2)))
  })
  settled <- function(rhat, ess) {
    now <<- c(rhat, ess)
    .opal_draw_chains(target, 2L)$settled
  }
  now <- NULL
  # A sampler that changes the settings of TMB leaves them as they were.
  before <- TMB::config(DLL = "RTMB")
  expect_true(settled(1.05, 60))
  expect_identical(TMB::config(DLL = "RTMB"), before)
  # The draw is the last step: the first half of the steps are the warm-up.
  expect_equal(.opal_draw_chains(target, 2L)$last, 4)
  expect_false(settled(1.2, 60))
  expect_false(settled(1.05, 30))
  expect_false(settled(NA, 60))
  # What is known of the others is in the message (Gemini N2).
  testthat::local_mocked_bindings(.package = "SparseNUTS", sample_snuts = function(...) {
    list(monitor = data.frame(rhat = c(NA, 1.6, 1), ess_bulk = c(NA, 7, 90)), samples = array(0, c(4, 2, 2)))
  })
  chains <- .opal_draw_chains(target, 2L)
  expect_identical(chains[c("rhat", "ess", "settled")], list(rhat = 1.6, ess = 7, settled = FALSE))
})

test_that("the sampler gets the scale that was calculated and makes none itself", {
  x <- s301_attach(s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)))
  target <- .opal_draw_target(.opal_object_inputs(x), x$fit$parameters, .opal_engine_objective)
  by_sampler <- RTMB::sdreport(target$object, skip.delta.method = TRUE)$cov.fixed
  expect_equal(target$variance, unname(by_sampler), tolerance = 1e-5)
  testthat::local_mocked_bindings(sdreport = function(...) stop("calculated again"), .package = "RTMB")
  expect_length(.opal_draw_chains(target, 20L)$last, 5L)
  # Without a shape of the density at its top there is no draw.
  testthat::local_mocked_bindings(.opal_engine_object = function(...) {
    list(par = 1, fn = function(par) 1, env = list(last.par = c(1, 1), spHess = function(...) diag(c(1, 0))))
  }, .package = "opal")
  expect_error(.opal_draw_target(.opal_object_inputs(x), x$fit$parameters, .opal_engine_objective),
               class = "opal_osa_draw_unsettled", "not positive definite")
})

test_that("seed = NULL goes on with the caller's random numbers, and each try has its own", {
  x <- s301_attach(s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)))
  # Two seeds whose first number in 1 to 1e6 is the same left the same state (Gemini B3).
  after <- function(seed) {
    set.seed(seed)
    s301_quiet(opal_osa(x, seed = NULL))
    stats::runif(3)
  }
  expect_false(identical(after(68), after(895)))
  expect_identical(after(68), after(68))
  # The caller's stream goes on, by one number for the chains.
  set.seed(68)
  sample.int(.Machine$integer.max, 1L)
  next_numbers <- stats::runif(3)
  expect_identical(after(68), next_numbers)
  seeds <- integer()
  testthat::local_mocked_bindings(.package = "SparseNUTS", sample_snuts = function(..., seed) {
    seeds <<- c(seeds, seed)
    list(monitor = data.frame(rhat = 2, ess_bulk = 5), samples = array(0, c(4, 2, 6)))
  })
  expect_error(s301_quiet(opal_osa(x)), class = "opal_osa_draw_unsettled")
  expect_length(unique(seeds), 2L)
})
