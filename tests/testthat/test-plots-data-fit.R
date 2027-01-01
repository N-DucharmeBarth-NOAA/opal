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
                   predicted = 0.5, n = rep(c(1, 3, 2, 2), each = 2))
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
  expect_error(plot_cpue(m$new, engine_quiet(opal_rtmb(m$old))), "separate objective")
})
