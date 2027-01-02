# The trend in the recruitment deviations (#311, ENGINE-SPEC R64).

trend_fit <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      cfg <- setup_legacy_config("opakapaka")
      kept <<- engine_quiet(opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5))
    }
    kept
  }
})

test_that("the line, its test and the autocorrelation are those of lm() and acf()", {
  withr::local_seed(4)
  d <- data.frame(label = paste0("d", 1:20), t = 2001:2020, estimate = rnorm(20) + 0.05 * (1:20),
                  informed = TRUE)
  trend <- .opal_trend_test(d, 0.6)
  m <- summary(stats::lm(estimate ~ t, d))$coefficients
  expect_equal(c(trend$slope, trend$se, trend$p), unname(c(10 * m[2, 1:2], m[2, 4])))
  expect_equal(trend$autocorrelation, stats::acf(d$estimate, plot = FALSE)$acf[2])
  expect_equal(c(trend$sd, trend$sigma_r, trend$n, trend$n_informed), c(stats::sd(d$estimate), 0.6, 20, 20))
  # Those the data do not inform are left out; across them there is no neighbour.
  d$informed[c(1, 10)] <- FALSE
  k <- d[d$informed, ]
  trend <- .opal_trend_test(d, 0.6)
  expect_equal(trend$p, summary(stats::lm(estimate ~ t, k))$coefficients[2, 4])
  z <- k$estimate - mean(k$estimate)
  expect_equal(trend$autocorrelation, sum((z[-18] * z[-1])[-8]) / sum(z^2))
  expect_identical(c(trend$n, trend$n_informed), c(20L, 18L))
  few <- .opal_trend_test(d[1:3, ], 0.6)
  expect_true(is.na(few$slope) && is.na(few$p))
  line <- .opal_trend_line(list(trend = .opal_trend_test(d, 0.6), deviations = d))
  fitted <- stats::predict(stats::lm(estimate ~ t, k), data.frame(t = c(2002, 2020)))
  expect_equal(line$t, c(2002, 2020))
  expect_equal(line$y, unname(fitted))
})

test_that("the deviations of a fit: estimates, intervals, and which ones the data inform", {
  skip_on_cran()
  x <- trend_fit()
  r <- get_recruitment_trend(x)
  e <- opal_estimates(x)
  e <- e[e$parameter == "recruitment_deviation", ]
  d <- r$deviations
  expect_identical(d$label, e$label)
  expect_equal(d$estimate, e$estimate)
  expect_equal(d$se, e$se)
  expect_equal(d$high - d$low, 2 * 1.959964 * e$se, tolerance = 1e-6)
  expect_equal(d$t, 1949:2023)
  expect_identical(d$informed, e$se <= 0.8 * 0.52)
  # The last deviation has no data at all: its error is sigma_r.
  expect_equal(d$se[75], 0.52, tolerance = 1e-6)
  expect_equal(r$trend$sigma_r, 0.52, tolerance = 1e-9)
  s <- get_ssb(x)
  s <- s$value[s$quantity == "dynamic_unfished_spawning_biomass"]
  expect_equal(r$unfished$value, s / exp(x$fit$parameters$log_B0), tolerance = 1e-9)
  p <- plot_recruitment_trend(x)
  expect_identical(nrow(ggplot2::ggplot_build(p)$layout$layout), 2L)
  expect_match(p$labels$subtitle, "Trend")
  # Models of a list have the upper panel only, also those of a grid.
  models <- list(one = x, two = x)
  for (many in list(models, structure(list(models = models), class = "opal_grid"))) {
    p <- plot_recruitment_trend(many)
    expect_identical(nrow(ggplot2::ggplot_build(p)$layout$layout), 2L)
    expect_match(levels(p$data$model), "^(one|two)\n")
    expect_identical(as.character(unique(p$data$panel)), "Recruitment deviations")
  }
})

test_that("shared deviations count once, fixed ones not", {
  cfg <- mcmc_config()
  k <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$share[k[2:3]] <- "two"
  cfg$parameters$estimate[k[5]] <- FALSE
  x <- s301_fit(cfg)
  d <- s301_quiet(get_recruitment_trend(x))$deviations
  expect_equal(d$t, c(2001, 2002.5, 2004))
  z <- x$fit$parameters$rdev_est
  expect_equal(d$estimate, z[c(1, 2, 4)])
  # A weight makes the density of a deviation wider or narrower.
  wide <- s301_fit(s301_quiet(weights(mcmc_config(), "recruitment", lambda = 0.25)))
  w <- s301_quiet(get_recruitment_trend(wide))$deviations
  expect_identical(w$informed, is.na(w$se) | w$se <= 0.8 * 1.2)
})

test_that("random deviations, and the draws of a chain", {
  skip_on_cran()
  x <- s301_fit(mcmc_config(random = TRUE))
  d <- s301_quiet(get_recruitment_trend(x))$deviations
  expect_equal(d$estimate, x$fit$parameters$rdev_est)
  expect_false(anyNA(d$se))
  m <- mcmc_attach(s301_object(mcmc_config()))
  r <- get_recruitment_trend(m, source = "mcmc")
  values <- .opal_posterior_context(m)$values
  z <- values[, grepl("^rdev_est", colnames(values))]
  expect_equal(r$deviations$estimate, unname(colMeans(z)))
  expect_equal(r$deviations$low, unname(apply(z, 2, stats::quantile, 0.025)))
  s <- get_ssb(m, source = "mcmc")
  at <- s$step == 3
  ratio <- s$value[at & s$quantity == "dynamic_unfished_spawning_biomass"] /
    exp(values[, "log_B0"])
  expect_equal(unlist(r$unfished[3, c("low", "value", "high")], use.names = FALSE),
               unname(stats::quantile(ratio, c(0.025, 0.5, 0.975))), tolerance = 1e-9)
  # The model of each draw with deviations of 0.
  context <- .opal_posterior_context(m)
  none <- vapply(seq_len(nrow(values)), function(i) {
    p <- .opal_draw_parameters(m)(values[i, ])
    p$rdev_est <- 0 * p$rdev_est
    s <- .opal_table_ssb(.opal_engine(p, context$inputs, keep_history = TRUE), p, context$inputs,
                         m$config, "step")
    s$value[s$quantity == "dynamic_unfished_spawning_biomass"][3] / exp(p$log_B0)
  }, 1)
  expect_equal(r$unfished$no_deviations[3], stats::median(none), tolerance = 1e-6)
  expect_no_error(ggplot2::ggplot_build(plot_recruitment_trend(m, source = "mcmc")))
})

test_that("the dark line is the model with all deviations 0, and falls by the bias adjustment", {
  # Estimated, shared, fixed at another value, and initial deviations: all are 0 in the line.
  x <- trend_fit()
  r <- get_recruitment_trend(x)$unfished
  cfg <- engine_quiet(init_from(x$config, x))
  k <- cfg$parameters$parameter %in% c("recruitment_deviation", "initial_deviation")
  expect_true(all(c("recruitment_deviation", "initial_deviation") %in% cfg$parameters$parameter[k]))
  cfg$parameters$init[k] <- 0
  s <- get_ssb(engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk"))))
  s <- s$value[s$quantity == "dynamic_unfished_spawning_biomass"] / exp(x$fit$parameters$log_B0)
  expect_equal(r$no_deviations, s, tolerance = 1e-8)
  expect_within(r$no_deviations[76], 0.88, 0.005)
  expect_identical(names(r), c("year", "step", "t", "value", "low", "high", "no_deviations"))
  cfg <- mcmc_config()
  k <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$estimate[k[5]] <- FALSE
  cfg$parameters$init[k[5]] <- 1
  fixed <- s301_attach(cfg)
  all <- fixed
  all$fit$parameters$rdev_est <- 0 * all$fit$parameters$rdev_est
  line <- s301_quiet(get_recruitment_trend(fixed))$unfished$no_deviations
  s <- .opal_table_ssb(.opal_object_pass(all), all$fit$parameters, .opal_object_inputs(all), all$config,
                       "step")
  s <- s$value[s$quantity == "dynamic_unfished_spawning_biomass"]
  expect_equal(line, s / exp(all$fit$parameters$log_B0), tolerance = 1e-9)
  # Both lines and the area between them are drawn.
  drawn <- ggplot2::ggplot_build(plot_recruitment_trend(x))$data
  area <- Filter(function(d) all(c("ymin", "ymax") %in% names(d)) && nrow(d) == 76, drawn)[[1]]
  expect_equal(area$ymin, r$no_deviations)
  expect_equal(area$ymax, r$value)
})

test_that("the dark line of draws: the median, also where a deviation is fixed at another value", {
  skip_on_cran()
  # The bias adjustment, and with it the line, changes with the sigma_r of each draw.
  cfg <- s301_free(mcmc_config(), "sigma_r")
  k <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$estimate[k[2]] <- FALSE
  cfg$parameters$init[k[2]] <- 1
  x <- s301_object(cfg)
  m <- mcmc_attach(x, mcmc_draws(x, sd = 0.2))
  context <- .opal_posterior_context(m)
  values <- context$values
  none <- vapply(seq_len(nrow(values)), function(i) {
    p <- .opal_draw_parameters(m)(values[i, ])
    p$rdev_est <- 0 * p$rdev_est
    s <- .opal_table_ssb(.opal_engine(p, context$inputs, keep_history = TRUE), p, context$inputs,
                         m$config, "step")
    s$value[s$quantity == "dynamic_unfished_spawning_biomass"][6] / exp(p$log_B0)
  }, 1)
  expect_gt(diff(range(none)), 0.01)
  expect_equal(get_recruitment_trend(m, source = "mcmc")$unfished$no_deviations[6],
               stats::median(none), tolerance = 1e-6)
})

test_that("sigma_r is that of the fit", {
  cfg <- s301_free(mcmc_config(), "sigma_r")
  x <- s301_attach(cfg, shift = 0.2)
  expect_false(isTRUE(all.equal(x$fit$parameters$log_sigma_r, x$parameters$log_sigma_r)))
  r <- s301_quiet(get_recruitment_trend(x))
  expect_equal(r$trend$sigma_r, exp(x$fit$parameters$log_sigma_r))
  # Away from the optimum there are no standard errors: the plot says that all deviations count.
  expect_true(all(is.na(r$deviations$se)) && all(r$deviations$informed))
  p <- s301_quiet(plot_recruitment_trend(x))
  expect_match(p$labels$caption, "no valid standard errors, so\nall deviations are in the line")
  expect_no_match(p$labels$caption, "pale")
})

test_that("the line is red below 0.1, points without information are pale", {
  part <- function(p) {
    list(trend = data.frame(slope = 1, p = p),
         deviations = data.frame(t = 1:3, estimate = 1:3, informed = TRUE))
  }
  expect_identical(.opal_trend_line(part(0.07))$found, c(TRUE, TRUE))
  expect_identical(.opal_trend_line(part(0.12))$found, c(FALSE, FALSE))
  skip_on_cran()
  x <- trend_fit()
  d <- get_recruitment_trend(x)$deviations
  drawn <- ggplot2::ggplot_build(plot_recruitment_trend(x))$data[[3]]
  expect_equal(drawn$alpha, ifelse(d$informed, 1, 0.3))
  expect_true(any(drawn$alpha < 1))
})

test_that("deviations that are all equal have no trend", {
  d <- data.frame(label = letters[1:5], t = 1:5, estimate = 0.1, informed = TRUE)
  trend <- .opal_trend_test(d, 0.6)
  expect_identical(trend$p, 1)
  expect_equal(trend$slope, 0)
  expect_true(is.na(trend$autocorrelation))
  expect_match(.opal_trend_text(trend), "p = 1.000")
  expect_false(.opal_trend_line(list(trend = trend, deviations = d))$found[1])
})

test_that("several recruitments a year have a point each, at their time", {
  cfg <- engine_config(engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5)),
                       engine_data(years = 2001:2002, month = 2L), dt = 0.25)
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  e <- .opal_trend_deviations(mcmc_attach(x), "mcmc")$table
  expect_equal(e$t, 2001 + 0:7 / 4)
})

test_that("what has no trend to show says so", {
  none <- s301_fit(s301_config())
  expect_error(plot_recruitment_trend(none), class = "opal_no_deviations")
  expect_identical(get_recruitment_trend(none)$trend$n, 0L)
  expect_error(get_recruitment_trend(s301_object(mcmc_config())), class = "opal_trend_no_fit")
  old <- s301_object(s301_config(), engine = "0.2.0")
  expect_error(plot_recruitment_trend(old), class = "opal_new_engine_only")
  expect_error(plot_recruitment_trend(list(1)), class = "opal_new_engine_only")
})
