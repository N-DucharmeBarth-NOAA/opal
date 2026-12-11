# plot.opal_data() (#256) -------------------------------------------------------

plot_types <- c("availability", "catch", "indices", "compositions", "mean_size")

# A ggplot that builds without warnings or messages.
expect_plot <- function(p) {
  expect_s3_class(p, "ggplot")
  expect_no_warning(built <- ggplot2::ggplot_build(p))
  invisible(built)
}

small_data <- function() {
  catch <- data.frame(fleet = rep(c("ll", "hl"), each = 3), year = rep(2001:2003, 2),
                      value = c(120, 135, 110, 40, 42, 39), units = "weight")
  indices <- data.frame(index = "ll_cpue", fleet = "ll", year = 2001:2003, month = 6,
                        value = c(1.2, 1, 0.9), sd_log = 0.2)
  comps <- data.frame(fleet = "hl", type = "length", year = rep(2002:2003, each = 5),
                      month = 3, bin_lower = seq(20, 60, by = 10),
                      bin_upper = seq(30, 70, by = 10),
                      count = c(5, 22, 31, 12, 2, 3, 15, 30, 20, 6))
  fleets <- data.frame(fleet = c("ll", "hl"), label = c("Longline", "Handline"))
  opal_data(fleets = fleets, catch = catch, indices = indices, compositions = comps)
}

test_that("each type returns a ggplot on a small data set", {
  dat <- small_data()
  for (type in plot_types) expect_plot(plot(dat, type))
  expect_identical(plot(dat)$data, plot(dat, "availability")$data)
})

test_that("each type works on the bundled observations", {
  data(io_yft_data, package = "opal", envir = environment())
  tables <- legacy_observation_tables(io_yft_data, 1, 4)
  dat <- suppressMessages(do.call(opal_data, tables))
  for (type in plot_types) expect_plot(plot(dat, type))
  data(wcpo_bet_data, package = "opal", envir = environment())
  data(wcpo_bet_lf, package = "opal", envir = environment())
  data(wcpo_bet_wf, package = "opal", envir = environment())
  tables <- legacy_observation_tables(wcpo_bet_data, 1952, 4, lf = wcpo_bet_lf, wf = wcpo_bet_wf)
  dat <- suppressMessages(do.call(opal_data, tables))
  for (type in plot_types) expect_plot(plot(dat, type))
})

test_that("times are at month and season midpoints and annual rows at mid-year", {
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "f", year = 2000L, month = c(1L, 7L), value = 1, units = "weight"),
    indices = data.frame(index = "i", fleet = "f", year = 2000L, season = c(1L, 2L),
                         value = 1, sd_log = 0.1),
    compositions = data.frame(fleet = "f", type = "length", year = 2001L, bin_lower = 0,
                              bin_upper = 1, count = 1),
    seasons = data.frame(season = c(1L, 1L, 2L, 2L), month = c(1L, 2L, 7L, 8L))))
  expect_equal(plot(dat, "catch")$data$time, c(2000 + 0.5 / 12, 2000 + 6.5 / 12))
  expect_equal(plot(dat, "indices")$data$time, c(2000 + 1 / 12, 2000 + 7 / 12))
  expect_equal(plot(dat, "mean_size")$data$time, 2001.5)
})

test_that("a season that wraps the year end is placed at its own midpoint", {
  expect_equal(.opal_season_midpoint(c(12, 1, 2)), 0.5 / 12)
  expect_equal(.opal_season_midpoint(c(1, 2, 3)), 1.5 / 12)
  expect_equal(.opal_season_midpoint(c(11, 12, 1)), -0.5 / 12)
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "f", year = 2000L, season = 1L, value = 1, units = "weight"),
    seasons = data.frame(season = c(1L, 1L, 1L, 2L), month = c(12L, 1L, 2L, 6L))))
  expect_equal(plot(dat, "catch")$data$time, 2000 + 0.5 / 12)
})

test_that("fleet labels are used and fleets select fleets", {
  dat <- small_data()
  p <- plot(dat, "catch")
  expect_identical(levels(p$data$fleet_label), c("Longline", "Handline"))
  p <- plot(dat, "catch", fleets = "hl")
  expect_identical(unique(as.character(p$data$fleet)), "hl")
  expect_plot(p)
  av <- plot(dat, fleets = "ll")
  expect_true(all(grepl("^Longline", levels(av$data$row))))
  err <- tryCatch(plot(dat, fleets = "zz"), error = identity)
  expect_s3_class(err, "opal_plot_unknown_fleet")
  err <- tryCatch(plot(dat, "bars"), error = identity)
  expect_s3_class(err, "opal_plot_type")
})

test_that("composition bins are drawn at their own edges", {
  comps <- data.frame(fleet = "f", type = "length", year = 2000L, month = 1L,
                      bin_lower = c(10, 20, 40), bin_upper = c(20, 40, 80), count = c(10, 20, 40))
  dat <- opal_data(compositions = comps)
  p <- plot(dat, "compositions")
  expect_equal(p$data$xmin, c(10, 20, 40))
  expect_equal(p$data$xmax, c(20, 40, 80))
  expect_equal(sum((p$data$xmax - p$data$xmin) * p$data$density), 1)
  # Equal counts per unit of size give a flat density.
  expect_equal(p$data$density, rep(p$data$density[1], 3))
  # Samples on different bins are pooled on the union of the edges.
  two <- rbind(comps, data.frame(fleet = "f", type = "length", year = 2001L, month = 1L,
                                 bin_lower = c(10, 30), bin_upper = c(30, 80), count = c(5, 5)))
  p <- plot(opal_data(compositions = two), "compositions")
  expect_equal(p$data$xmin, c(10, 20, 30, 40))
  expect_equal(sum((p$data$xmax - p$data$xmin) * p$data$density), 1)
  expect_equal(unique(p$data$samples), 2L)
})

test_that("sexes get their own panels", {
  comps <- data.frame(fleet = "f", type = "length", year = 2000L, month = 1L,
                      sex = rep(c("female", "male"), each = 2), bin_lower = c(10, 20),
                      bin_upper = c(20, 30), count = c(1, 2, 3, 4))
  dat <- opal_data(compositions = comps)
  expect_length(levels(plot(dat, "compositions")$data$panel), 2L)
  expect_identical(sort(unique(plot(dat, "mean_size")$data$panel)),
                   c("Mean length (female)", "Mean length (male)"))
  expect_plot(plot(dat))
  expect_plot(plot(dat, "compositions"))
})

test_that("types with no data give a message and an empty plot", {
  dat <- suppressMessages(opal_data(catch = data.frame(fleet = "f", year = 2000:2001,
                                                       value = 1, units = "weight")))
  for (type in c("indices", "compositions", "mean_size")) {
    expect_message(p <- plot(dat, type), class = "opal_plot_no_data")
    expect_plot(p)
  }
  expect_plot(plot(dat, "catch"))
  empty <- opal_data()
  for (type in plot_types) {
    expect_message(p <- plot(empty, type), class = "opal_plot_no_data")
    expect_plot(p)
  }
  dat <- small_data()
  expect_message(plot(dat, "compositions", fleets = "ll"), class = "opal_plot_no_data")
})

test_that("one fleet, annual-only and mixed resolutions plot", {
  annual <- opal_data(catch = data.frame(fleet = "f", year = 1990:2000, value = 1:11,
                                         units = "numbers"))
  for (type in c("availability", "catch")) expect_plot(plot(annual, type))
  mixed <- suppressMessages(opal_data(
    catch = data.frame(fleet = c("a", "a", "b"), year = c(2000L, 2001L, 2001L),
                       month = c(NA, 3L, NA), season = c(NA, NA, 2L), value = 1, units = "weight"),
    indices = data.frame(index = c("i", "i", "j"), fleet = "a", year = c(2000L, 2001L, 2001L),
                         month = c(NA, 5L, 5L), value = 1, sd_log = 0.3)))
  for (type in plot_types[1:3]) expect_plot(plot(mixed, type))
  # Catch in weight and in numbers: one panel per unit.
  two <- opal_data(catch = data.frame(fleet = c("a", "b"), year = 2000L, value = 1,
                                      units = c("weight", "numbers")))
  expect_length(unique(plot(two, "catch")$data$panel), 2L)
})
