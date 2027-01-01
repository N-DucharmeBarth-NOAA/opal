# The mean size of the samples, observed and expected (#311): get_mean_size_fit() and
# plot_mean_size().

counts <- cbind(c(2, 30, 20, 40, 7, 1), c(1, 7, 40, 20, 30, 2))
middle <- seq(10, 110, by = 20)

test_that("means, their SD and the residual, by hand for each likelihood", {
  p <- fit_expected(2)
  expected <- sum(p * middle)
  observed <- sum(counts[, 1] * middle) / 100
  variance <- sum(p * middle^2) - expected^2
  # Of 100 fish 40 count: n_cap 60, divided by 1.5.
  size <- function(...) get_mean_size_fit(s301_object(fit_config(
    fit_samples(c(2002, 2004), counts), n_cap = 60, var_adjust = 1.5, ...)))
  m <- size(distribution = "multinomial")
  expect_identical(names(m), c(
    "year", "step", "t", "partition", "sex", "area", "morph", "type", "fleet", "sample", "units",
    "observed", "expected", "sd", "residual", "n", "theta", "distribution", "lambda",
    "flat", "observed_q10", "observed_q50", "observed_q90", "expected_q10", "expected_q50",
    "expected_q90"))
  expect_identical(m$year, c(2002L, 2004L))
  expect_equal(m$observed[1], observed, tolerance = 1e-6)
  expect_equal(m$expected[1], expected, tolerance = 1e-6)
  expect_equal(m$sd[1], sqrt(variance / 40), tolerance = 1e-6)
  expect_within(m$residual[1], (observed - expected) / sqrt(variance / 40), 1e-5)
  dm <- size(distribution = "dirichlet_multinomial", theta = 9)
  expect_equal(dm$sd[1], sqrt(variance / 40 * 49 / 10), tolerance = 1e-6)
  d <- size(distribution = "dirichlet", theta = 0.5)
  expect_equal(d$sd[1], sqrt(variance / 21), tolerance = 1e-6)
})

test_that("the SD is that of the mean of simulated samples", {
  skip_on_cran()
  withr::local_seed(2)
  p <- c(0.5, 0.3, 0.2)
  size <- c(10, 20, 40)
  share <- function(a) {
    g <- matrix(stats::rgamma(3 * 40000, a), 3)
    t(g) / colSums(g)
  }
  drawn <- list(
    multinomial = t(stats::rmultinom(40000, 12, p)) / 12,
    dirichlet_multinomial = t(apply(share(4 * p), 1, function(s) stats::rmultinom(1, 12, s))) / 12,
    dirichlet = share(12 * 4 * p))
  for (distribution in names(drawn)) {
    bins <- data.frame(row = 1, middle = size, bin_lower = size - 5, bin_upper = size + 5,
                       observed = p, predicted = p, n = 12, theta = 4, distribution = distribution,
                       lambda = 1, flat = FALSE)
    expect_equal(.opal_mean_sizes(bins)$sd, stats::sd(drawn[[distribution]] %*% size),
                 tolerance = 0.02, info = distribution)
  }
})

test_that("the variance by fleet and its multiplier are those of Francis (2011)", {
  years <- c(2001, 2002, 2004, 2005)
  set <- function(...) s301_object(fit_config(
    fit_samples(years, counts[, c(1, 2, 1, 2)]), var_adjust = 2, ...))
  x <- set(distribution = "multinomial")
  m <- get_mean_size_fit(x)
  # (observed - expected) / sqrt(v / n), with the sample size in use, 50 of 100 fish.
  p <- vapply(c(1, 2, 4, 5), fit_expected, numeric(6))
  E <- colSums(p * middle)
  v <- colSums(p * middle^2) - E^2
  z <- (colSums(counts[, c(1, 2, 1, 2)] * middle) / 100 - E) / sqrt(v / 50)
  f <- get_mean_size_fit(x, by = "fleet")
  expect_identical(names(f), c("type", "fleet", "distribution", "samples", "variance", "multiplier"))
  expect_identical(f$samples, 4L)
  expect_equal(f$variance, stats::var(z), tolerance = 1e-5)
  expect_equal(f$multiplier, 1 / stats::var(z), tolerance = 1e-5)
  # The division that the help advises gives a variance of 1, here where nothing is fitted again.
  again <- s301_object(fit_config(fit_samples(years, counts[, c(1, 2, 1, 2)]),
                                  distribution = "multinomial", var_adjust = 2 / f$multiplier))
  expect_equal(get_mean_size_fit(again, by = "fleet")$variance, 1, tolerance = 1e-5)
  dm <- get_mean_size_fit(set(distribution = "dirichlet_multinomial", theta = 9), by = "fleet")
  expect_false(is.na(dm$variance))
  expect_true(is.na(dm$multiplier))
  # Weight 0 and samples without a prediction do not count, and two fleets are apart.
  m$lambda[1] <- 0
  m$residual[2] <- NA
  two <- .opal_mean_size_by_fleet(rbind(m, transform(m, fleet = "b", residual = 1:4, lambda = 1)))
  expect_identical(two$samples, c(2L, 4L))
  expect_equal(two$variance, c(stats::var(m$residual[3:4]), stats::var(1:4)))
  one <- .opal_mean_size_by_fleet(m[3, ])
  expect_true(is.na(one$variance) && is.na(one$multiplier))
  expect_identical(nrow(.opal_mean_size_by_fleet(m[0, ])), 0L)
})

test_that("the variance by fleet is near 1 when the model is true", {
  skip_on_cran()
  withr::local_seed(8)
  p <- vapply(1:5, fit_expected, numeric(6))
  variance <- vapply(1:40, function(i) {
    drawn <- vapply(1:5, function(j) stats::rmultinom(1, 60, p[, j])[, 1], numeric(6))
    get_mean_size_fit(s301_object(fit_config(fit_samples(2001:2005, drawn),
                                             distribution = "multinomial")), by = "fleet")$variance
  }, 1)
  # The mean of 40 variances of five values has a standard error of 0.11.
  expect_within(mean(variance), 1, 0.25)
})

test_that("each sample is judged by its own likelihood", {
  # A likelihood for each fleet: the tables read the sample's, not that of the type.
  x <- s301_object(fit_config(fit_samples(c(2002, 2004), counts), theta = 9,
                              distribution = "dirichlet_multinomial"))
  r <- x$engine_inputs$composition_records
  x$engine_inputs$composition_records[1, c("distribution", "dispersion")] <- list("multinomial", NA)
  fit <- .opal_composition_fit(x)
  p <- fit$expected
  expect_equal(fit$theta, rep(c(NA, 9), each = 6))
  expect_equal(fit$sd, sqrt(p * (1 - p) / 100 * rep(c(1, 109 / 10), each = 6)), tolerance = 1e-12)
})

test_that("pooled end bins: a fish has the size of the bin it is counted into", {
  pooled <- get_mean_size_fit(s301_object(fit_config(
    fit_samples(2002, counts[, 1]), distribution = "multinomial", min_size = 20, max_size = 60)))
  # Bins 20 to 40 (with the 2 fish below), 40 to 60, and 60 to 80 (with the 8 above).
  expect_equal(pooled$observed, (32 * 30 + 20 * 50 + 48 * 70) / 100, tolerance = 1e-6)
  p <- fit_expected(2)
  expect_equal(pooled$expected, (p[1] + p[2]) * 30 + p[3] * 50 + sum(p[4:6]) * 70, tolerance = 1e-6)
})

test_that("quantiles of a binned composition", {
  q <- function(p, at, lower = c(0, 10, 20), upper = c(10, 20, 40), middle = (lower + upper) / 2) {
    .opal_binned_quantiles(p, middle, lower, upper, at)
  }
  # 0.2 below 10, 0.5 from 10 to 20, 0.3 from 20 to 40.
  expect_equal(q(c(0.2, 0.5, 0.3), c(0.1, 0.5, 0.9)), c(5, 16, 20 + 20 * 2 / 3))
  # At the edge of a bin, in empty bins, and all fish in one bin.
  expect_equal(q(c(0.2, 0.5, 0.3), 0.7), 20)
  expect_equal(q(c(0, 1, 0), c(0, 0.5, 1)), c(10, 15, 20))
  expect_equal(q(c(0.5, 0, 0.5), 0.5), 10)
  # Of an end bin widened to 0, the bin itself is 20 to 40.
  expect_equal(q(c(0.5, 0.5), c(0.25, 0.75), c(0, 40), c(40, 60), c(30, 50)), c(30, 50))
  # All fish in one bin, also one that was widened: its middle, as their mean.
  expect_equal(.opal_binned_quantiles(1, 110, 0, 120, c(0.1, 0.5, 0.9)), rep(110, 3))
})

test_that("plot_mean_size() draws the table, with weight 0 as open points", {
  x <- s301_object(fit_config(fit_samples(c(2002, 2004), counts), distribution = "multinomial"))
  p <- plot_mean_size(x)
  m <- get_mean_size_fit(x)
  expect_equal(p$data$shown, m$observed)
  expect_equal(p$data$line, m$expected)
  expect_equal(p$data$high - p$data$low, 2 * 1.959964 * m$sd, tolerance = 1e-6)
  expect_equal(p$data$time, c(2002, 2004))
  expect_identical(p$labels$y, "Mean length (cm)")
  expect_identical(unique(p$data$kind), "fitted")
  q <- plot_mean_size(x, show = "quantiles")
  expect_equal(unlist(q$data[c("low", "shown", "high")], use.names = FALSE),
               unlist(m[c("observed_q10", "observed_q50", "observed_q90")], use.names = FALSE))
  expect_equal(q$data$line, m$expected_q50)
  # The band is the expected composition, the bars the observed one.
  band <- ggplot2::ggplot_build(q)$data
  expect_equal(band[[1]][c("ymin", "ymax")], m[c("expected_q10", "expected_q90")],
               ignore_attr = TRUE)
  expect_equal(band[[2]][c("ymin", "ymax")], m[c("observed_q10", "observed_q90")],
               ignore_attr = TRUE)
  off <- plot_mean_size(s301_object(fit_config(fit_samples(c(2002, 2004), counts), lambda = 0,
                                               distribution = "multinomial")))
  expect_equal(off$data$shown, m$observed)
  expect_identical(unique(off$data$kind), "left out")
  expect_identical(unique(ggplot2::ggplot_build(off)$data[[2]]$shape), 21)
  expect_match(off$labels$caption, "Open points")
  # One sample: a mark for the expected mean, since a line needs two.
  one <- ggplot2::ggplot_build(plot_mean_size(x, years = 2002))$data
  expect_equal(one[[length(one)]]$y, m$expected[1])
  expect_error(plot_mean_size(x, years = 2003), class = "opal_plot_no_composition")
  expect_error(plot_mean_size(x, fishery = "b"), "plot_mean_size()", fixed = TRUE,
               class = "opal_composition_argument")
  expect_error(plot_mean_size(x, "weight"), class = "opal_plot_no_composition")
})

test_that("a sample without a prediction or an interval is a point alone", {
  for (x in flat_models()) {
    p <- plot_mean_size(x)
    flat <- p$data[p$data$flat, ]
    expect_identical(nrow(flat), 1L)
    expect_equal(flat$year, 2003)
    expect_true(is.finite(flat$shown) && is.na(flat$line) && is.na(flat$low))
    expect_match(p$labels$caption, "Crosses: no catch in the step")
    drawn <- ggplot2::ggplot_build(p)$data
    expect_identical(sum(drawn[[2]]$shape == 4), 1L)
    # The bars and the line leave it out; the line goes on over one missing year.
    expect_identical(nrow(drawn[[1]]), 9L)
    expect_identical(nrow(drawn[[3]]), 9L)
    expect_identical(length(unique(drawn[[3]]$group)), 2L)
  }
  # Also where the fleet has a weight of 0, on both engines.
  d <- flat_models()$new$config
  off <- engine_quiet(weights(d, "length_composition", "a", lambda = 0))
  for (engine in c("event_walk", "0.2.0")) {
    p <- plot_mean_size(engine_quiet(opal_obj(opal_setup(off, engine = engine))))
    a <- p$data[p$data$fleet == "a", ]
    expect_identical(a$kind, ifelse(a$year == 2003, "flat", "left out"), info = engine)
  }
  m <- get_mean_size_fit(flat_models()$new)
  expect_true(all(is.na(m[m$flat, c("expected", "sd", "residual", "expected_q50")])))
  expect_false(anyNA(m[!m$flat, c("expected", "sd", "residual", "expected_q50")]))
  # A Dirichlet-multinomial with a weight has no distribution.
  x <- s301_object(fit_config(fit_samples(2002:2003, counts), lambda = 0.5,
                              distribution = "dirichlet_multinomial"))
  p <- plot_mean_size(x)
  expect_true(all(is.na(p$data$low)) && !anyNA(p$data$line))
  expect_match(p$labels$caption, "No bar")
  expect_no_warning(ggplot2::ggplot_build(p))
  # All fish in one bin: no scatter, and no residual.
  one <- get_mean_size_fit(s301_object(fit_config(
    fit_samples(2002, counts[, 1]), distribution = "multinomial", min_size = 100, max_size = 100)))
  expect_equal(unlist(one[c("observed", "expected", "observed_q10", "expected_q90")]), rep(110, 4),
               ignore_attr = TRUE)
  expect_identical(one$residual, NA_real_)
})

test_that("single samples draw without a message, and each sex has a panel", {
  x <- s301_object(fit_config(fit_samples(c(2001, 2005), counts), distribution = "multinomial"))
  withr::local_pdf(NULL)
  expect_no_message(ggplot2::ggplotGrob(plot_mean_size(x)))
  df <- data.frame(fleet = "a", sex = rep(c("female", "male"), each = 3), row = 1:6, time = 1:3,
                   observed = 50, expected = 51, sd = 2, lambda = 1, flat = FALSE)
  p <- .opal_draw_mean_size(df, "mean", "length", "cm")
  expect_identical(nrow(ggplot2::ggplot_build(p)$layout$layout), 2L)
  expect_identical(names(p$facet$params$facets), c("fleet", "sex"))
})

test_that("the expected line breaks where samples are missing for more than a year", {
  df <- data.frame(fleet = "a", row = 1:7, time = c(2001, 2002, 2004, 2007, 2010, 2011, 2012),
                   observed = 50, expected = 51, sd = 2, lambda = 1, flat = FALSE, observed_q10 = 40,
                   observed_q50 = 50, observed_q90 = 60, expected_q10 = 41, expected_q50 = 51,
                   expected_q90 = 61)
  for (show in c("mean", "quantiles")) {
    p <- .opal_draw_mean_size(rbind(df, transform(df, fleet = "b", row = row + 7L)), show, "length",
                              "cm")
    # One missing year, 2003, does not break it.
    expect_identical(p$data$run, c(1L, 1L, 1L, 2L, 3L, 3L, 3L, 4L, 4L, 4L, 5L, 6L, 6L, 6L))
    drawn <- ggplot2::ggplot_build(p)$data
    # 2007 alone has a mark.
    expect_equal(drawn[[length(drawn)]]$x, c(2007, 2007))
  }
})

test_that("seasons are columns in the order of the year", {
  years <- rep(2001:2002, each = 4)
  quarter <- rep(1:4, 2)
  samples <- do.call(rbind, lapply(seq_along(years), function(i) data.frame(
    fleet = "a", type = "length", year = years[i], season = quarter[i],
    bin_lower = seq(10, 90, by = 20), bin_upper = seq(30, 110, by = 20), count = c(i, 9, 20, 9, 1))))
  d <- opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = years, season = quarter, value = 100, units = "t"),
    compositions = samples, seasons = data.frame(season = rep(1:4, each = 3), month = 1:12))
  x <- engine_quiet(opal_obj(opal_setup(engine_config(engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5)), d, dt = 0.25),
                                        engine = "event_walk")))
  p <- plot_mean_size(x)
  expect_s3_class(p$facet, "FacetGrid")
  expect_identical(levels(p$data$season), sprintf("Season %d (%s)", 1:4,
                                                  c("Jan-Mar", "Apr-Jun", "Jul-Sep", "Oct-Dec")))
  drawn <- p$data[order(p$data$time), ]
  expect_equal(drawn$time, 2001 + 0:7 / 4)
  expect_equal(drawn$shown, vapply(1:8, function(i) {
    sum(c(i, 9, 20, 9, 1) * seq(20, 100, by = 20)) / (39 + i)
  }, 1), tolerance = 1e-6)
})

test_that("both engines give the same mean sizes", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  # Also with tails in the end bins, which both engines widen in their tables.
  pooled <- engine_quiet(weights(cfg, "length_composition", min_size = 30, max_size = 65))
  for (model in list(cfg, pooled)) {
    both <- lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
      engine_quiet(opal_obj(opal_setup(model, engine = engine)))
    })
    for (show in c("mean", "quantiles")) {
      shown <- lapply(both, function(x) {
        plot_mean_size(x, show = show)$data[c("fleet", "time", "low", "shown", "high", "line")]
      })
      expect_equal(shown$new, shown$old, tolerance = 1e-10, ignore_attr = "row.names")
    }
  }
  widths <- get_composition_fit(both$new)
  expect_gt(max(widths$bin_upper - widths$bin_lower), 5)
  # A model without a configuration: numbers for names.
  inputs <- opaka_quickstart_inputs()
  plain <- plot_mean_size(opal_obj(inputs$data, inputs$parameters, inputs$map))
  expect_identical(all.vars(rlang::quo_get_expr(plain$facet$params$facets[[1]])), "fishery")
  configured <- plot_mean_size(engine_quiet(opal_obj(opal_setup(cfg))))$data
  expect_equal(plain$data[c("fishery", "shown", "line", "low")],
               configured[c("fishery", "shown", "line", "low")], tolerance = 1e-10,
               ignore_attr = "row.names")
})
