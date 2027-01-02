# plot_composition() and plot_cpue() on both engines, and their arguments of #389 (#311).

counts <- cbind(c(2, 30, 20, 40, 7, 1), c(1, 7, 40, 20, 30, 2), c(0, 10, 20, 10, 5, 5))

fit_plot_model <- function(years = c(2001, 2002, 2004), ...) {
  s301_object(fit_config(fit_samples(years, counts), distribution = "multinomial", ...))
}

# The two engines on the quickstart model, and the bundled example of plots by season.
both_engines <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      cfg <- setup_legacy_config("opakapaka")
      kept <<- list(new = engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk"))),
                    old = engine_quiet(opal_build(opal_obj(opal_setup(cfg)))))
    }
    kept
  }
})

test_that("plot_composition() draws the table of a model of the new engine", {
  x <- fit_plot_model()
  p <- plot_composition(x, by = "sample")
  fit <- get_composition_fit(x)
  expect_equal(p$data$observed, fit$observed)
  expect_equal(p$data$predicted, fit$expected)
  expect_equal(p$data$bin_mid, (fit$bin_lower + fit$bin_upper) / 2)
  expect_identical(names(p$facet$params$facets), c("fleet", "when"))
  expect_identical(levels(p$data$when), c("2001", "2002", "2004"))
  expect_identical(p$labels$x, "Length (cm)")
  expect_identical(p$labels$y, "Proportion")
  expect_no_error(ggplot2::ggplot_build(p))
  for (type in c("lf", "length")) expect_equal(plot_composition(x, type, by = "sample")$data, p$data)
  for (type in c("wf", "weight")) {
    expect_error(plot_composition(x, type), class = "opal_plot_no_composition")
  }
})

test_that("years and fishery choose samples, and say when there are none", {
  x <- fit_plot_model()
  p <- plot_composition(x, years = 2002:2004, fishery = "a", by = "sample")
  expect_identical(unique(p$data$year), c(2002L, 2004L))
  expect_error(plot_composition(x, years = 2003), class = "opal_plot_no_composition")
  expect_error(plot_composition(x, fishery = "srv"), class = "opal_plot_no_composition")
  expect_error(plot_composition(x, fishery = "b"), class = "opal_composition_argument")
  for (years in list("2002", NA, numeric(), Inf)) {
    expect_error(plot_composition(x, years = years), class = "opal_composition_argument")
  }
  # Without compositions, or with a weight of 0, which leaves them out of the fit.
  expect_error(plot_composition(s301_object(s301_config())), class = "opal_plot_no_composition")
  expect_error(plot_composition(fit_plot_model(lambda = 0)), class = "opal_plot_no_composition")
  expect_error(plot_mean_size(s301_object(s301_config())), class = "opal_plot_no_composition")
})

test_that("the samples of a fleet are added with their sample sizes", {
  x <- fit_plot_model(n_cap = 80)
  p <- plot_composition(x)
  expect_equal(plot_composition(x, by = "fleet")$data, p$data)
  expect_match(p$labels$caption, "plot_mean_size()", fixed = TRUE)
  # The samples have 100, 100 and 50 fish: 80, 80 and 50 in the likelihood.
  n <- c(80, 80, 50)
  share <- sweep(counts, 2, colSums(counts), "/")
  expect_within(p$data$observed, drop(share %*% n) / 210, 1e-7)
  expected <- vapply(c(1, 2, 4), fit_expected, numeric(6))
  expect_within(p$data$predicted, drop(expected %*% n) / 210, 2e-7)
  expect_identical(nrow(p$data), 6L)
  expect_identical(unique(p$data$n), 210)
  expect_identical(unique(p$data$samples), "3 samples")
  expect_identical(names(p$facet$params$facets), c("fleet", "samples"))
  # After the choice of years.
  one <- plot_composition(x, by = "fleet", years = 2002)
  expect_identical(unique(one$data$samples), "1 sample")
  expect_equal(one$data$observed, plot_composition(x, years = 2002, by = "sample")$data$observed)
})

test_that("a sample counts in the sum for what it counts in the fit", {
  # 1000 fish and 40 in each of three samples. With theta 5 they count nearly alike:
  # n (1 + theta) / (n + theta) is 5.97 and 5.33.
  many <- cbind(c(0, 10, 20, 300, 500, 170), c(5, 20, 10, 3, 2, 0), c(5, 20, 10, 3, 2, 0),
                c(5, 20, 10, 3, 2, 0))
  sum_of <- function(distribution, ...) plot_composition(s301_object(fit_config(
    fit_samples(2001:2004, many), distribution = distribution, ...)))$data$observed
  share <- sweep(many, 2, colSums(many), "/")
  n <- c(1000, 40, 40, 40)
  by <- function(w) drop(share %*% w) / sum(w)
  expect_equal(sum_of("dirichlet_multinomial", theta = 5), by(n * 6 / (n + 5)), tolerance = 1e-6)
  expect_equal(sum_of("dirichlet", theta = 0.5, add_to_comp = 1e-8), by(n * 0.5 + 1), tolerance = 1e-6)
  expect_equal(sum_of("multinomial"), by(n), tolerance = 1e-6)
  # The same weight for all does not change it.
  expect_equal(sum_of("multinomial", lambda = 0.5), by(n), tolerance = 1e-6)
})

test_that("samples that do not inform the fit are left out of the sum, and named", {
  for (x in flat_models()) {
    p <- plot_composition(x)
    expect_identical(unique(p$data$samples), c("4 samples", "5 samples"))
    expect_match(p$labels$caption, "no catch in the step, so compared with\nequal proportions: a (1)",
                 fixed = TRUE)
    one <- plot_composition(x, by = "sample", fishery = "a")
    expect_identical(length(unique(one$data$row)), 5L)
    expect_match(one$labels$caption, "No prediction, no catch in the step")
    expect_no_match(one$labels$caption, "Left out")
    expect_error(plot_composition(x, fishery = "a", years = 2003), "no catch in the step",
                 class = "opal_plot_no_composition")
  }
  # A weight of 0: the fleet is named, and alone it is the reason for an error.
  for (engine in c("event_walk", "0.2.0")) {
    cfg <- engine_config(preset = "legacy")
    cfg <- engine_quiet(weights(cfg, "length_composition", "b", lambda = 0))
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
    p <- plot_composition(x)
    expect_identical(as.character(unique(p$data$fleet)), "a")
    expect_match(p$labels$caption, "Left out, not fitted (weight 0): b (5)", fixed = TRUE)
    expect_error(plot_composition(x, fishery = "b"), "weight 0", class = "opal_plot_no_composition")
  }
})

test_that("samples with the same bins in the likelihood are added, whatever rows they have", {
  # The second sample has no row for its empty last bin.
  s <- rbind(fit_samples(2001, counts[, 1]), fit_samples(2002, counts[, 2])[1:5, ])
  x <- s301_object(fit_config(s, distribution = "multinomial", max_size = 80))
  expect_length(x$engine_inputs$schemes, 1L)
  p <- plot_composition(x)
  expect_identical(unique(p$data$samples), "2 samples")
  # Drawn to the end of the widest.
  expect_equal(c(p$data$bin_lower[1], p$data$bin_upper), c(0, 20, 40, 60, 80, 120))
})

test_that("samples with other bins are not added", {
  wide <- fit_samples(2003, c(32, 60, 8), edges = seq(0, 120, by = 40))
  two <- s301_object(fit_config(rbind(fit_samples(2001:2002, counts), wide),
                                distribution = "multinomial"))
  p <- plot_composition(two, by = "fleet")
  expect_identical(as.vector(table(p$data$row)), c(6L, 3L))
  expect_equal(as.vector(tapply(p$data$observed * (p$data$bin_upper - p$data$bin_lower),
                                p$data$row, sum)), c(1, 1))
  expect_identical(p$labels$y, "Density")
  # As many samples of each: the bins tell the panels apart.
  two <- s301_object(fit_config(rbind(fit_samples(2001, counts), wide), distribution = "multinomial"))
  p <- plot_composition(two, by = "fleet")
  expect_identical(unique(p$data$samples), c("1 sample, 6 bins (set 1)", "1 sample, 3 bins (set 2)"))
  expect_identical(nrow(unique(ggplot2::ggplot_build(p)$layout$layout["PANEL"])), 2L)
})

test_that("a sum by sex has a panel for each sex", {
  df <- data.frame(fishery = 1L, fleet = "a", row = rep(1:4, each = 2), step = rep(1:4, each = 2),
                   sex = rep(c("female", "male"), each = 4), bin = 1:2, bin_lower = c(0, 10),
                   bin_upper = c(10, 20), observed = c(1, 0, 0, 1, 0.5, 0.5, 0.2, 0.8),
                   predicted = 0.5, n = rep(c(1, 3, 2, 2), each = 2), theta = NA,
                   distribution = "multinomial", middle = c(5, 15), width = 10)
  sum <- .opal_plot_sum_samples(df)
  expect_identical(sum$sex, rep(c("female", "male"), each = 2))
  expect_equal(sum$observed, c(0.25, 0.75, 0.35, 0.65))
  facets <- function(...) all.vars(.opal_plot_composition_facets(...))
  expect_identical(facets(sum, "fleet"), c("fleet", "sex", "samples"))
  df$when <- factor(df$step)
  expect_identical(facets(df, "sample"), c("fleet", "when", "sex"))
  # Two samples of one fleet, time and sex: the row says which.
  df$when <- factor(1)
  expect_identical(facets(df, "sample"), c("fleet", "when", "sex", "row"))
})

test_that("both engines give the same plots", {
  skip_on_cran()
  m <- both_engines()
  shown <- c("fishery", "fleet", "when", "year", "bin_lower", "bin_upper", "observed", "predicted")
  for (by in c("sample", "fleet")) {
    frames <- lapply(m, function(x) {
      df <- plot_composition(x, by = by)$data
      df[order(df$step %||% df$row, df$fishery, df$bin_lower), intersect(shown, names(df))]
    })
    expect_equal(frames$new, frames$old, tolerance = 1e-10, ignore_attr = "row.names")
  }
  for (relative in c(FALSE, TRUE)) {
    frames <- lapply(m, function(x) {
      plot_cpue(x, relative = relative)$data[c("panel", "time", "value", "pred", "sigma")]
    })
    expect_equal(frames$new, frames$old, tolerance = 1e-10, ignore_attr = "row.names")
  }
  # In one plot, in either order.
  p <- plot_cpue(m, labels = c("new", "old"), relative = FALSE)
  expect_identical(as.vector(table(p$data$Model)), rep(nrow(get_index_fit(m$new)), 2))
  expect_equal(p$data$pred[p$data$Model == "new"], p$data$pred[p$data$Model == "old"],
               tolerance = 1e-10)
  expect_identical(sum(p$data$is_obs), nrow(get_index_fit(m$new)))
  expect_identical(levels(plot_cpue(rev(m), labels = c("old", "new"))$data$panel),
                   levels(p$data$panel))
})

test_that("each likelihood gives the same samples on both engines", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  # 35 fish and more, divided by 80: some samples of whole fish are rounded to none.
  for (case in list(list("dirichlet_multinomial", 2, 1), list("dirichlet", 2, 1),
                    list("dirichlet_multinomial", 80, 0), list("multinomial", 2, 0.5))) {
    model <- cfg
    k <- grepl("composition", model$likelihood$component)
    model$likelihood$distribution[k] <- case[[1]]
    model$likelihood$var_adjust[k] <- case[[2]]
    model$likelihood$lambda[k] <- case[[3]]
    model$likelihood$add_to_comp[k] <- 1e-4
    model$parameters$estimate[model$parameters$parameter == "length_comp_theta"] <- FALSE
    x <- lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
      engine_quiet(opal_obj(opal_setup(model, engine = engine)))
    })
    new <- engine_quiet(.opal_plot_samples_new(x$new, "lf", .opal_diagnostic_names(x$new)))
    old <- engine_quiet(.opal_plot_samples_old(x$old, "lf"))
    old <- old[order(old$step, old$fishery, old$bin_lower), ]
    columns <- c("fishery", "step", "middle", "width", "observed", "predicted", "n", "theta", "distribution",
                 "lambda", "flat")
    expect_equal(new[columns], old[columns], tolerance = 1e-9, ignore_attr = "row.names",
                 info = paste(case, collapse = " "))
    if (case[[2]] == 80) expect_lt(length(unique(new$row)), 82)
  }
})

test_that("the points and bars of plot_cpue()", {
  cfg <- s301_quiet(parameter_values(s301_config(), "index_extra_sd", init = 0.3))
  drawn <- function(x) ggplot2::ggplot_build(plot_cpue(x))$data
  sd <- sqrt(c(0.1, 0.2, 0.2, 0.1, 0.4)^2 + 0.09)
  value <- c(1.3, 1.1, 0.9, 0.8, 1)
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(cfg, engine = engine)
    d <- drawn(x)
    expect_equal(d[[1]]$ymin, value * exp(-1.959964 * sd), tolerance = 1e-6)
    expect_equal(d[[1]]$ymax, value * exp(1.959964 * sd), tolerance = 1e-6)
    expect_identical(unique(d[[3]]$shape), 16)
    expect_match(plot_cpue(x)$labels$caption, "95% interval")
    off <- s301_object(s301_quiet(weights(cfg, "index", lambda = 0)), engine = engine)
    expect_identical(unique(drawn(off)[[3]]$shape), 21)
    expect_match(plot_cpue(off)$labels$caption, "Open points: not fitted (weight 0)", fixed = TRUE)
    part <- s301_object(s301_quiet(weights(cfg, "index", lambda = 0.25)), engine = engine)
    expect_equal(log(drawn(part)[[1]]$ymax / value), 1.959964 * 2 * sd, tolerance = 1e-6)
  }
  # With an extra SD a thick bar shows that of the data alone, in the weight too.
  plain <- s301_config()
  given <- c(0.1, 0.2, 0.2, 0.1, 0.4)
  for (engine in c("event_walk", "0.2.0")) for (lambda in c(1, 0.25)) {
    weighted <- function(cfg) s301_object(s301_quiet(weights(cfg, "index", lambda = lambda)),
                                          engine = engine)
    d <- drawn(weighted(cfg))
    expect_length(d, 4L)
    expect_equal(log(d[[2]]$ymax / value), 1.959964 * given / sqrt(lambda), tolerance = 1e-6)
    expect_equal(log(d[[2]]$ymin / value), -1.959964 * given / sqrt(lambda), tolerance = 1e-6)
    expect_gt(min(d[[2]]$linewidth), max(d[[1]]$linewidth))
    expect_match(plot_cpue(weighted(cfg))$labels$caption, "Thick bar: the standard deviation given")
    # Without one there is one bar, and no word of two.
    expect_length(drawn(weighted(plain)), 3L)
    expect_no_match(plot_cpue(weighted(plain))$labels$caption, "Thick bar")
  }
  # The shared scale of an index has room for its expected line too.
  df <- data.frame(time = 1:2, value = c(1, 1), sigma = 0.1, pred = c(1, 5), series = "a", is_obs = TRUE,
                   panel = c("a | 1", "a | 2"))
  expect_equal(.opal_plot_index_limits(df)$data$top, c(5, 5))
})

test_that("plot_cpue() draws the table of a model of the new engine", {
  cfg <- s301_quiet(parameter_values(s301_config(value = c(1.3, 0.9), sd = c(0.1, 0.2),
                                                 index_years = c(1, 4)), "index_extra_sd", init = 0.3))
  x <- s301_object(cfg)
  p <- plot_cpue(x)
  fit <- get_index_fit(x)
  expect_equal(p$data$value, fit$observed)
  expect_equal(p$data$pred, fit$expected)
  expect_equal(p$data$sigma, fit$sd_log_total)
  expect_equal(p$data$time, c(2001, 2004))
  expect_no_error(ggplot2::ggplot_build(p))
  one <- plot_cpue(s301_object(s301_config(value = 1.1, sd = 0.2, index_years = 4)))
  expect_identical(nrow(one$data), 1L)
  # A line through one point would not be seen: its expected value has a mark.
  drawn <- ggplot2::ggplot_build(one)$data
  expect_length(drawn, 4L)
  expect_equal(drawn[[4]]$y, get_index_fit(s301_object(
    s301_config(value = 1.1, sd = 0.2, index_years = 4)))$expected)
  cfg$likelihood$use[cfg$likelihood$component == "index"] <- FALSE
  expect_error(plot_cpue(s301_object(cfg)), class = "opal_plot_no_cpue")
})

test_that("several indices have a scale each, the seasons of one share it", {
  free <- function(p) p$facet$params$free$y
  for (x in both_engines()) {
    expect_identical(length(unique(plot_cpue(x)$data$panel)), 2L)
    expect_true(free(plot_cpue(x)))
    expect_false(free(plot_cpue(x, scales = "fixed")))
    expect_false(free(plot_cpue(x, relative = TRUE)))
    expect_true(free(plot_cpue(x, relative = TRUE, scales = "free")))
  }
  expect_false(free(plot_cpue(s301_object(s301_config()))))
  inputs <- opaka_quickstart_inputs()
  expect_true(free(plot_cpue(opal_obj(inputs$data, inputs$parameters, inputs$map))))
  for (scales in list("y", NA, c("fixed", "free"), 1)) {
    expect_error(plot_cpue(both_engines()$old, scales = scales), "scales")
  }
})

test_that("the seasons of an index keep one scale beside another index", {
  years <- rep(2001:2003, each = 4)
  quarter <- rep(1:4, 3)
  d <- opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = years, season = quarter, value = 100, units = "t"),
    indices = rbind(
      data.frame(index = "small", fleet = "a", year = years, season = quarter,
                 value = c(1, 2, 3, 4), sd_log = 0.1),
      data.frame(index = "large", fleet = "a", year = 2001:2003, season = 1, value = 1000,
                 sd_log = 0.1)),
    seasons = data.frame(season = rep(1:4, each = 3), month = 1:12))
  x <- engine_quiet(opal_obj(opal_setup(engine_config(engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5)), d, dt = 0.25),
                                        engine = "event_walk")))
  top <- function(p) {
    built <- ggplot2::ggplot_build(p)$layout
    limits <- vapply(built$panel_scales_y, function(s) s$range$range[2], 1)
    top <- stats::setNames(limits[built$layout$SCALE_Y], sub(" .*", "", built$layout$panel))
    top[order(names(top), decreasing = TRUE)]
  }
  own <- top(plot_cpue(x))
  expect_identical(names(own), c(rep("small", 4), "large"))
  expect_identical(length(unique(own[1:4])), 1L)
  expect_true(own[1] >= 4 * exp(0.1) && own[1] < 20 && own[5] > 1000)
  # Beside a model that gives the index little weight, whose wide bars are not drawn.
  low <- engine_quiet(opal_obj(opal_setup(engine_quiet(weights(x$config, "index", "small", lambda = 0.01)),
                                          engine = "event_walk")))
  both <- plot_cpue(list(x, low), labels = c("base", "low"), relative = FALSE)
  expect_equal(top(both)[1:4], own[1:4], tolerance = 1e-9)
  # Asked for, each panel has its own.
  expect_identical(length(unique(top(plot_cpue(x, scales = "free_y")))), 5L)
})

test_that("a runtime of the new engine is refused in place of its object", {
  m <- both_engines()
  r <- engine_quiet(opal_rtmb(m$new))
  expect_error(plot_cpue(list(), r), class = "opal_plot_runtime")
  expect_error(plot_cpue(m$old, r), class = "opal_plot_runtime")
  expect_error(plot_cpue(r), class = "opal_plot_runtime")
  expect_error(plot_cpue(list(m$new, r)), class = "opal_plot_runtime")
  expect_error(plot_composition(r), class = "opal_plot_runtime")
  expect_error(plot_mean_size(r), class = "opal_plot_runtime")
  expect_error(plot_cpue(m$new, engine_quiet(opal_rtmb(m$old))), "separate objective")
})

test_that("a fleet out of use is not drawn, whatever its weight", {
  cfg <- engine_config(preset = "legacy")
  k <- cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "b"
  cfg$likelihood$use[k] <- FALSE
  cfg$likelihood$lambda[k] <- 0
  for (engine in c("event_walk", "0.2.0")) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
    expect_identical(as.character(unique(plot_mean_size(x)$data$fleet)), "a")
    expect_no_match(plot_composition(x)$labels$caption, "Left out")
  }
})

test_that("a sample without catch is no prediction on either engine, also with a weight of 0", {
  for (x in flat_models()) {
    cfg <- engine_quiet(weights(flat_models()$new[["config"]], "length_composition", "a", lambda = 0))
    engine <- if (.opal_is_v7(x)) "event_walk" else "0.2.0"
    d <- plot_mean_size(engine_quiet(opal_obj(opal_setup(cfg, engine = engine))), fishery = "a")$data
    expect_identical(d$flat, d$year == 2003)
    expect_identical(is.na(d$line), d$flat)
    expect_identical(is.na(d$low), d$flat)
  }
})

test_that("samples of one year with other bins are densities, also in two seasons", {
  years <- rep(2001:2002, each = 4)
  quarter <- rep(1:4, 2)
  bins <- function(season, lower, upper) data.frame(
    fleet = "a", type = "length", year = 2001, season = season, bin_lower = lower, bin_upper = upper,
    count = 10)
  d <- engine_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = years, season = quarter, value = 100, units = "t"),
    compositions = rbind(bins(1, seq(20, 100, 20), seq(40, 120, 20)), bins(2, c(20, 50, 80), c(50, 80, 110))),
    seasons = data.frame(season = rep(1:4, each = 3), month = 1:12)))
  cfg <- engine_config(engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5)),
                       d, dt = 0.25)
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  expect_identical(plot_composition(x, by = "sample")$labels$y, "Density")
  # A season alone has bins of one width.
  expect_identical(plot_composition(x, by = "sample", scale = "proportion")$labels$y, "Proportion")
})

test_that("two samples of one bin with the same middle are two sets of bins", {
  one <- function(year, lower, upper) data.frame(fleet = "a", type = "length", year = year,
                                                 bin_lower = lower, bin_upper = upper, count = 50)
  cfg <- fit_config(rbind(one(2001, 20, 40), one(2002, 0, 60)), distribution = "multinomial",
                    tails = "truncate")
  for (engine in c("event_walk", "0.2.0")) {
    d <- plot_composition(s301_object(cfg, engine = engine))$data
    expect_identical(d$samples, c("1 sample, 1 bin (set 1)", "1 sample, 1 bin (set 2)"))
    expect_equal(d$bin_lower, c(20, 0))
    expect_equal(d$bin_upper, c(40, 60))
  }
})

# An index seen twice in each of four annual steps, in March and September or in seasons 1 and 3, without
# the rows `drop`.
twice_a_year <- function(drop = integer(), engine = "event_walk", by = "month") {
  d <- engine_data()
  index <- data.frame(index = "cpue", fleet = d$indices$fleet[1], year = rep(2001:2004, each = 2),
                      value = seq(1, 1.7, by = 0.1), sd_log = 0.2, units = d$indices$units[1])
  index[[by]] <- if (by == "month") c(3L, 9L) else c(1L, 3L)
  data <- engine_quiet(opal_data(fleets = d$fleets, catch = d$catch, indices = index[setdiff(1:8, drop), ],
                                 seasons = data.frame(season = rep(1:4, each = 3), month = 1:12)))
  engine_quiet(opal_obj(opal_setup(engine_config(data = data), engine = engine)))
}

test_that("plot_cpue() draws every observation of several in one step, once", {
  engines <- c("event_walk", "0.2.0")
  # The first model lacks September, or March, of the last year.
  # By month, by season, and one model with each.
  times <- list(c("month", "month"), c("season", "season"), c("month", "season"))
  for (by in times) for (drop in 8:7) for (first in engines) for (second in engines) {
    p <- plot_cpue(list(twice_a_year(drop, first, by[1]), twice_a_year(engine = second, by = by[2])),
                   labels = c("a", "b"), relative = FALSE)
    expect_equal(sort(p$data$value[p$data$is_obs]), seq(1, 1.7, by = 0.1))
    expect_identical(as.character(p$data$Model[p$data$is_obs & abs(p$data$value - 0.9 - drop / 10) < 1e-9]), "b")
  }
  # Of no common time: by value, and where the units differ by order.
  of <- function(value, when = NA_character_) data.frame(cell = "x", value = value, when = when)
  drawn <- function(...) lapply(.opal_plot_first_seen(list(...)), `[[`, "is_obs")
  expect_identical(drawn(of(2), of(1:2))[[2]], c(TRUE, FALSE))
  expect_identical(drawn(of(c(10, 20)), of(1:3))[[2]], c(FALSE, FALSE, TRUE))
  expect_identical(drawn(of(5, "month 3"), of(1:2, c("month 3", "month 9")))[[2]], c(FALSE, TRUE))
  expect_identical(drawn(of(5, "month 9"), of(1, "month 3"), of(2:3, c("month 3", "month 9")))[[3]],
                   c(TRUE, FALSE))
  # Months in one model and seasons in the other: a revised value is not drawn beside the old one, ...
  months <- c("month 3", "month 9")
  seasons <- c("season 1", "season 3")
  expect_identical(drawn(of(5:6, months), of(c(5, 7), seasons))[[2]], c(FALSE, FALSE))
  expect_identical(drawn(of(5:6, months), of(c(7, 6), seasons))[[2]], c(FALSE, FALSE))
  # ... and of two equal values the one that the first model does not have is drawn.
  expect_identical(drawn(of(5, "month 3"), of(c(5, 5), seasons))[[2]], c(FALSE, TRUE))
  expect_identical(drawn(of(6, "month 9"), of(5:6, seasons))[[2]], c(TRUE, FALSE))
  # One observation in a step is the same one, whatever its month or value.
  expect_false(drawn(of(5, "month 3"), of(6, "month 4"))[[2]])
  # The expected value of an index with one time has a mark, also of two observations.
  one <- plot_cpue(twice_a_year(3:8))
  expect_length(ggplot2::ggplot_build(one)$data, 4L)
  withr::local_pdf(NULL)
  expect_no_message(ggplot2::ggplotGrob(one))
})

test_that("plot_mean_size() draws a sample at its time within the step", {
  x <- fit_plot_model()
  expect_equal(plot_mean_size(x)$data$time, c(2001, 2002, 2004))
  fit <- .opal_composition_fit(x)
  fit$t <- fit$t + 0.5
  local_mocked_bindings(.opal_composition_fit = function(...) fit)
  expect_equal(plot_mean_size(x)$data$time, c(2001.5, 2002.5, 2004.5))
})

test_that("samples of both sexes have a name beside those of one", {
  x <- fit_plot_model(years = 2001:2003)
  fit <- .opal_composition_fit(x)
  fit$sex <- c("female", "male", NA)[fit$sample]
  local_mocked_bindings(.opal_composition_fit = function(...) fit)
  strips <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$sex)
  for (p in list(plot_mean_size(x), plot_composition(x), plot_composition(x, by = "sample"))) {
    expect_setequal(strips(p), c("female", "male", "sexes combined"))
  }
  # Alone they need none.
  expect_true(all(is.na(plot_composition(x, years = 2003)$data$sex)))
  expect_null(ggplot2::ggplot_build(plot_mean_size(x, years = 2003))$layout$layout$sex)
})

test_that("a data list without the SD of its index has the SD of the model alone", {
  d <- list(first_yr = 2001L, n_year = 4L, n_season = 2L,
            cpue_data = data.frame(ts = 1:4, fishery = 1L, value = c(1, 1.2, 0.9, 1.1)))
  r <- list(report = function() list(cpue_pred = rep(1, 4), cpue_sigma = rep(0.1, 4)))
  p <- plot_cpue(d, r)
  expect_equal(p$data$given, rep(0.1, 4))
  expect_no_match(p$labels$caption, "Thick bar")
  d$cpue_data$season <- c("S1", "S2")
  expect_equal(plot_cpue(d, r)$data$given, rep(0.1, 4))
})

test_that("one observation draws without a message, and the key of an index of weight 0 is open", {
  one <- plot_cpue(s301_object(s301_config(value = 1, sd = 0.2, index_years = 4)))
  withr::local_pdf(NULL)
  expect_no_message(ggplot2::ggplotGrob(one))
  key <- function(lambda) {
    cfg <- s301_quiet(weights(s301_config(), "index", lambda = lambda))
    plot_cpue(s301_object(cfg))$guides$guides$colour$params$override.aes$shape
  }
  expect_identical(key(0), 21)
  expect_null(key(1))
})
