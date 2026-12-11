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
  expect_equal(plot(dat)$data$time[1:2], c(2000 + 0.5 / 12, 2000 + 6.5 / 12))
  expect_equal(plot(dat, "indices")$data$time, c(2000 + 1 / 12, 2000 + 7 / 12))
  expect_equal(plot(dat, "mean_size")$data$time, 2001.5)
})

test_that("a season that wraps the year end is placed at its own midpoint", {
  expect_equal(.opal_season_midpoint(c(12, 1, 2)), 0.5 / 12)
  expect_equal(.opal_season_midpoint(c(1, 2, 3)), 1.5 / 12)
  expect_equal(.opal_season_midpoint(c(11, 12, 1)), -0.5 / 12)
  # Separate months keep their year.
  expect_equal(.opal_season_midpoint(c(1, 7)), mean(c(0.5, 6.5)) / 12)
  expect_equal(.opal_season_midpoint(c(4, 10)), mean(c(3.5, 9.5)) / 12)
  expect_equal(.opal_season_period(c(12, 1, 2)), c(start = -1 / 12, end = 2 / 12, mid = 0.5 / 12))
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "f", year = 2000L, season = 1L, value = 1, units = "weight"),
    seasons = data.frame(season = c(1L, 1L, 1L, 2L), month = c(12L, 1L, 2L, 6L))))
  expect_equal(plot(dat)$data$time, 2000 + 0.5 / 12)
  expect_equal(plot(dat)$data$start, 2000 - 1 / 12)
})

test_that("catch is stacked bars per calendar year, sub-year rows summed", {
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = c("a", "a", "a", "b", "b"), year = c(2000L, 2000L, 2001L, 2000L, 2002L),
                       month = c(1L, 2L, NA, 5L, NA), value = c(10, 20, 5, 7, 3), units = "weight")))
  p <- plot(dat, "catch")
  d <- p$data
  expect_equal(d$value[d$fleet_label == "a" & d$year == 2000], 30)
  expect_equal(d$value[d$fleet_label == "a" & d$year == 2001], 5)
  expect_equal(sum(d$value), 45)
  expect_s3_class(p$layers[[1]]$geom, "GeomBar")
  expect_match(p$labels$caption, "summed to the year")
  expect_null(plot(small_data(), "catch")$labels$caption)
  # Weight and numbers get their own panels.
  two <- opal_data(catch = data.frame(fleet = c("a", "b"), year = 2000L, value = 1,
                                      units = c("weight", "numbers")))
  expect_length(unique(plot(two, "catch")$data$panel), 2L)
})

test_that("availability bubbles are relative within the row and never vanish", {
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "f", year = 2000L, month = c(1L, 2L, 3L, 4L, 5L),
                       value = c(0, 10, 1000, 1, 5), units = "weight"),
    indices = data.frame(index = "i", fleet = "f", year = c(2000L, 2001L), value = 1, sd_log = 0.1)))
  p <- plot(dat)
  d <- p$data
  catch <- d[d$kind == "Catch", ]
  expect_identical(nrow(catch), 4L)                       # zero catch left out
  expect_equal(max(catch$size), 1)
  expect_equal(sort(catch$size), sort(c(10, 1000, 1, 5) / 1000))
  expect_true(all(d$size[d$kind == "Index"] == 0.4))
  expect_s3_class(p$layers[[1]]$geom, "GeomPoint")
  built <- ggplot2::ggplot_build(p)
  expect_gte(min(built$data[[1]]$size), 0.8)
})

test_that("the clean theme and the palettes are applied", {
  dat <- small_data()
  for (type in plot_types) {
    theme <- plot(dat, type)$theme
    expect_identical(theme$panel.background$fill, "white")
    expect_identical(theme$strip.background$fill, "white")
    expect_identical(theme$panel.grid.major$linetype, "dotted")
  }
  expect_identical(.opal_palette(2), unname(.opal_colours[c("teal", "navy")]))
  expect_true(all(.opal_palette(6) %in% .opal_colours))
  expect_length(unique(.opal_palette(6)), 6L)
  expect_s3_class(.opal_scale_fill(3), "ScaleDiscrete")
  expect_s3_class(.opal_scale_fill(8), "ScaleDiscrete")
  few <- plot(dat, "catch")
  built <- ggplot2::ggplot_build(few)
  expect_true(all(built$data[[1]]$fill %in% .opal_colours))
  # Many fleets use turbo, not the brand colours.
  many <- opal_data(catch = data.frame(fleet = paste0("f", 1:9), year = 2000L, value = 1,
                                       units = "weight"))
  fills <- unique(ggplot2::ggplot_build(plot(many, "catch"))$data[[1]]$fill)
  expect_length(fills, 9L)
  expect_false(any(fills %in% .opal_colours))
})

test_that("availability adds the sexes of one time", {
  comps <- data.frame(fleet = "f", type = "length", year = 2000L, month = 1L,
                      sex = rep(c("female", "male"), each = 2), bin_lower = c(10, 20),
                      bin_upper = c(20, 30), count = c(1, 2, 3, 4))
  d <- plot(opal_data(compositions = comps))$data
  expect_identical(nrow(d), 1L)
  expect_equal(d$size, 1)
})

test_that("index intervals, mean sizes and duplicate labels are computed", {
  dat <- small_data()
  d <- plot(dat, "indices")$data
  expect_equal(d$lower, exp(log(d$value) - 1.96 * d$sd_log))
  expect_equal(d$upper, exp(log(d$value) + 1.96 * d$sd_log))
  s <- plot(dat, "mean_size")$data
  expect_equal(s$mean, c(sum(c(25, 35, 45, 55, 65) * c(5, 22, 31, 12, 2)) / 72,
                         sum(c(25, 35, 45, 55, 65) * c(3, 15, 30, 20, 6)) / 74))
  one <- opal_data(compositions = data.frame(fleet = "f", type = "weight", year = 2000L,
                                             bin_lower = c(0, 10), bin_upper = c(10, 40),
                                             count = c(1, 1)))
  expect_equal(plot(one, "mean_size")$data$mean, 15)
  same <- opal_data(fleets = data.frame(fleet = c("a", "b"), label = "Same"),
                    catch = data.frame(fleet = c("a", "b"), year = 2000L, value = 1, units = "weight"))
  expect_identical(levels(plot(same, "catch")$data$fleet_label), c("Same (a)", "Same (b)"))
})

test_that("fleet labels are used and fleets select fleets", {
  dat <- small_data()
  p <- plot(dat, "catch")
  expect_identical(levels(p$data$fleet_label), c("Longline", "Handline"))
  p <- plot(dat, "catch", fleets = "hl")
  expect_identical(unique(as.character(p$data$fleet_label)), "Handline")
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
  # Sample 1 is flat (1 per unit); sample 2 has 0.25 per unit on [10,30) and 0.1 on [30,80).
  cell_width <- c(10, 10, 10, 40)
  pooled <- c(10 + 2.5, 10 + 2.5, 10 + 1, 40 + 4)
  expect_equal(p$data$density, pooled / sum(pooled) / cell_width)
})

test_that("misspelt arguments and types are errors", {
  expect_error(plot(small_data(), "catch", fleet_name = "x"), class = "opal_plot_unknown_argument")
  expect_error(plot(small_data(), plot_types), class = "opal_plot_type")
  expect_error(plot(small_data(), "comp"), class = "opal_plot_type")
})

test_that("sexes get their own panels", {
  comps <- data.frame(fleet = "f", type = "length", year = 2000L, month = 1L,
                      sex = rep(c("female", "male"), each = 2), bin_lower = c(10, 20),
                      bin_upper = c(20, 30), count = c(1, 2, 3, 4))
  dat <- opal_data(compositions = comps)
  expect_length(levels(plot(dat, "compositions")$data$panel), 2L)
  expect_match(levels(plot(dat, "compositions")$data$panel)[1], "\n", fixed = TRUE)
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

test_that("no-data messages say what is missing", {
  dat <- small_data()
  expect_message(plot(dat, "compositions", fleets = "ll"), "no compositions to plot for the chosen fleets",
                 class = "opal_plot_no_data")
  expect_message(plot(opal_data(), "catch"), "plot\\(\\): no catch to plot\\.",
                 class = "opal_plot_no_data")
  expect_message(plot(dat, "indices", fleets = "hl"), "no indices to plot for the chosen fleets")
  expect_message(plot(dat, fleets = character(0)), "no observations to plot for the chosen fleets")
  # Zero catch is no catch.
  zero <- opal_data(catch = data.frame(fleet = "f", year = 2000:2001, value = 0, units = "weight"))
  expect_message(plot(zero, "catch"), class = "opal_plot_no_data")
})

test_that("the fleets argument is checked", {
  dat <- small_data()
  expect_error(plot(dat, fleets = 1), class = "opal_plot_fleets")
  expect_error(plot(dat, fleets = c("ll", NA)), class = "opal_plot_fleets")
  err <- tryCatch(plot(dat, fleets = "zz"), error = identity)
  expect_match(conditionMessage(err), "'zz'")
  err <- tryCatch(plot(opal_data(), fleets = "zz"), error = identity)
  expect_s3_class(err, "opal_plot_unknown_fleet")
  expect_match(conditionMessage(err), "fleets table is empty")
  expect_identical(.opal_enumerate(character(0), quote = TRUE), "")
  expect_s3_class(plot(dat, "catch", fleets = factor("ll")), "ggplot")
})

test_that("fleet labels are unique and blank labels fall back to the fleet", {
  fleets <- data.frame(fleet = c("a", "b", "c"), label = c("Longline", "Longline", "Longline (a)"))
  dat <- opal_data(fleets = fleets, catch = data.frame(
    fleet = c("a", "b", "c"), year = 2000L, value = 1, units = "weight"))
  labels <- levels(plot(dat, "catch")$data$fleet_label)
  expect_identical(anyDuplicated(labels), 0L)
  expect_length(labels, 3L)
  blank <- opal_data(fleets = data.frame(fleet = c("a", "b"), label = c("", NA)),
                     catch = data.frame(fleet = c("a", "b"), year = 2000L, value = 1, units = "weight"))
  expect_identical(levels(plot(blank, "catch")$data$fleet_label), c("a", "b"))
})

test_that("catch bars stay within one year and axes start at zero", {
  dat <- opal_data(catch = data.frame(fleet = "f", year = c(2000L, 2005L), value = c(1, 2),
                                      units = "weight"))
  p <- plot(dat, "catch")
  built <- ggplot2::ggplot_build(p)
  expect_true(all(built$data[[1]]$xmax - built$data[[1]]$xmin <= 1))
  expect_equal(built$layout$panel_params[[1]]$y.range[1], 0)
  breaks <- built$layout$panel_params[[1]]$x$breaks
  breaks <- breaks[!is.na(breaks)]
  expect_true(all(breaks == round(breaks)))
  whole <- .opal_plot_whole_breaks(c(1999.55, 2003.45))
  expect_true(all(whole == round(whole)) && length(whole) >= 4L)
  # One calendar year of monthly data: ticks at the year's ends.
  one <- suppressMessages(opal_data(
    indices = data.frame(index = "i", fleet = "f", year = 2000L, month = 1:6, value = 1, sd_log = 0.1)))
  b <- ggplot2::ggplot_build(plot(one, "indices"))
  breaks <- b$layout$panel_params[[1]]$x$breaks
  expect_true(all(breaks[!is.na(breaks)] == round(breaks[!is.na(breaks)])))
  expect_equal(b$layout$panel_params[[1]]$y.range[1] <= 0, TRUE)
})

test_that("panels are ordered by fleet, type and sex; series by appearance", {
  comps <- rbind(
    data.frame(fleet = "b", type = "weight", year = 2000L, sex = "male", bin_lower = 0, bin_upper = 1, count = 1),
    data.frame(fleet = "b", type = "length", year = 2000L, sex = "female", bin_lower = 0, bin_upper = 1, count = 1),
    data.frame(fleet = "a", type = "length", year = 2000L, sex = "female", bin_lower = 0, bin_upper = 1, count = 1))
  dat <- opal_data(fleets = data.frame(fleet = c("b", "a"), label = c("Bee", "Ay")), compositions = comps)
  panels <- levels(plot(dat, "compositions")$data$panel)
  expect_true(all(mapply(grepl, c("^Bee\nLength", "^Bee\nWeight", "^Ay\nLength"), panels)))
  indices <- data.frame(index = paste0("index_", c(2, 10)), fleet = "f", year = 2000L, value = 1,
                        sd_log = 0.1)
  panels <- levels(plot(opal_data(indices = indices), "indices")$data$panel)
  expect_true(all(mapply(grepl, c("^index_2", "^index_10"), panels)))
  mixed <- opal_data(compositions = comps)
  expect_identical(plot(mixed, "compositions")$labels$x, "Length or weight (see panel)")
  expect_identical(plot(opal_data(compositions = comps[3, ]), "compositions")$labels$x, "Length")
})

test_that("panel titles wrap above 25 characters", {
  title <- paste(rep("Long fleet name", 4), collapse = " ")
  lines <- strsplit(.opal_plot_wrap(title), "\n")[[1]]
  expect_gt(length(lines), 1L)
  expect_true(all(nchar(lines) <= 25))
  expect_identical(.opal_plot_wrap("abc\n3 samples"), "abc\n3 samples")
})

test_that("narrow composition bins are kept", {
  comps <- data.frame(fleet = "f", type = "length", year = 2000L, bin_lower = 1e6 + c(0, 1e-4),
                      bin_upper = 1e6 + c(1e-4, 2e-4), count = c(1, 3))
  cells <- plot(opal_data(compositions = comps), "compositions")$data
  expect_identical(nrow(cells), 2L)
  expect_equal(cells$density[2] / cells$density[1], 3)
})

test_that("many categories use turbo, few the brand colours", {
  expect_true(all(.opal_palette(6) %in% .opal_colours))
  expect_s3_class(.opal_scale_colour(9), "ScaleDiscrete")
  expect_match(deparse(.opal_scale_colour(9)$palette)[1], "function", fixed = TRUE)
  many <- opal_data(compositions = data.frame(
    fleet = paste0("f", 1:9), type = "length", year = 2000L, month = 1L, bin_lower = 0, bin_upper = 1, count = 1))
  cols <- unique(ggplot2::ggplot_build(plot(many, "mean_size"))$data[[1]]$colour)
  expect_length(cols, 9L)
  expect_false(any(cols %in% .opal_colours))
  expect_identical(plot(many, "mean_size")$layers[[1]]$aes_params$alpha, 0.7)
})

test_that("only the tables a plot needs are read, and levels are dropped", {
  dat <- small_data()
  p <- plot(dat, "mean_size", fleets = "hl")
  expect_identical(levels(p$data$fleet_label), "Handline")
})

test_that("availability rows are ordered by fleet and kind, sizes relative per row", {
  dat <- small_data()
  p <- plot(dat)
  expect_identical(rev(levels(p$data$row)),
                   c("Longline | Catch", "Longline | Index: ll_cpue", "Handline | Catch",
                     "Handline | Length composition"))
  # Two rows of different magnitude: each has a largest of 1.
  catch <- p$data[p$data$kind == "Catch", ]
  expect_equal(tapply(catch$size, catch$row, max)[["Longline | Catch"]], 1)
  expect_equal(tapply(catch$size, catch$row, max)[["Handline | Catch"]], 1)
  expect_equal(catch$size[catch$row == "Handline | Catch"], c(40, 42, 39) / 42)
})

# Named units (#255) ---------------------------------------------------------------

test_that("catch in t, kg and lb stacks in one panel in tonnes", {
  dat <- opal_data(catch = data.frame(
    fleet = c("a", "b", "b", "c", "d", "e", "f"), year = 2000L,
    month = c(NA, 1L, 2L, NA, NA, NA, NA), value = c(2, 500, 1500, 2204.62262184878, 7, 300, 4),
    units = c("t", "kg", "kg", "lb", "numbers", "n", "1000s")))
  p <- plot(dat, "catch")
  expect_plot(p)
  bars <- p$data
  # Mass units stack in tonnes; numbers and each count unit keep their own panel.
  expect_setequal(unique(bars$panel),
                  c("Catch (t)", "Catch (numbers)", "Catch (n)", "Catch (1000s)"))
  t <- bars[bars$panel == "Catch (t)", ]
  expect_equal(sort(t$value), c(1, 2, 2))
  expect_identical(t$value[t$fleet_label == "b"], 2)       # 500 + 1500 kg, exactly
  expect_identical(bars$value[bars$panel == "Catch (n)"], 300)
  expect_identical(bars$value[bars$panel == "Catch (1000s)"], 4)
  # Unnamed weight stays in the model's units, in its own panel.
  mixed <- opal_data(catch = data.frame(fleet = c("a", "b"), year = 2000L, value = 1,
                                        units = c("weight", "t")))
  expect_plot(plot(mixed, "catch"))
  expect_setequal(unique(plot(mixed, "catch")$data$panel), c("Catch (weight)", "Catch (t)"))
})

test_that("composition bins are converted to one unit per type before pooling", {
  comp <- function(fleet, lower, units, type = "length", month = 3L) {
    data.frame(fleet = fleet, type = type, year = 2002L, month = month,
               bin_lower = lower, bin_upper = lower + diff(lower)[1], count = c(5, 22, 31),
               bin_units = units)
  }
  comps <- rbind(comp("a", c(200, 300, 400), "mm"), comp("a", c(20, 30, 40), "cm", month = 4L),
                 comp("a", c(20, 30, 40), NA, month = 5L),
                 comp("a", c(2, 3, 4), "kg", "weight"),
                 comp("a", c(4000, 6000, 8000), "lb", "weight", month = 4L),
                 comp("b", c(20, 30, 40), NA),
                 comp("c", c(10, 20, 30), "in"), comp("c", c(0.002, 0.003, 0.004), "t", "weight"))
  dat <- opal_data(compositions = comps)
  p <- plot(dat, "compositions")
  expect_plot(p)
  cells <- p$data
  len <- cells[cells$fleet_label == "a" & cells$type == "length" & cells$size_units == "cm", ]
  # The mm sample (20-50 cm) and the cm sample pool onto the same cm edges;
  # the model-unit sample of the same fleet is not pooled with them.
  expect_identical(sort(unique(c(len$xmin, len$xmax))), c(20, 30, 40, 50))
  expect_match(as.character(len$panel[1]), "Length \\(cm\\), 2 samples")
  a_model <- cells[cells$fleet_label == "a" & cells$size_units == "model units", ]
  expect_match(as.character(a_model$panel[1]), "Length \\(model units\\), 1 sample")
  wt <- cells[cells$fleet_label == "a" & cells$type == "weight", ]
  # Edges are pooled to 1e-3 of the smallest bin width (here 1 kg).
  expect_equal(range(c(wt$xmin, wt$xmax)), c(2, 10000 * 0.45359237), tolerance = 1e-6)
  expect_match(as.character(wt$panel[1]), "Weight \\(kg\\), 2 samples")
  model <- cells[cells$fleet_label == "b", ]
  expect_match(as.character(model$panel[1]), "Length \\(model units\\)")
  # Inches to cm, tonnes to kg.
  c_len <- cells[cells$fleet_label == "c" & cells$type == "length", ]
  expect_equal(range(c(c_len$xmin, c_len$xmax)), c(25.4, 101.6))
  c_wt <- cells[cells$fleet_label == "c" & cells$type == "weight", ]
  expect_equal(range(c(c_wt$xmin, c_wt$xmax)), c(2, 5))
  expect_identical(p$labels$x, "Length or weight (see panel)")
  # Panels: fleet, type, named units before model units, whatever the row order.
  levels_a <- levels(cells$panel)[startsWith(levels(cells$panel), "a\n")]
  expect_identical(sub("\n.*", "", sub("^a\n", "", levels_a)),
                   c("Length (cm), 2 samples", "Length (model units), 1 sample",
                     "Weight (kg), 2 samples"))
  # Fleet order follows the fleets table; within fleet "a", reverse the rows.
  a_rows <- which(comps$fleet == "a")
  shuffled <- opal_data(compositions = comps[c(rev(a_rows), setdiff(seq_len(nrow(comps)), a_rows)), ])
  expect_identical(levels(plot(shuffled, "compositions")$data$panel), levels(cells$panel))
  # One type in named and model units: "Length (see panel)"; one unit: its label.
  lengths <- comps[comps$type == "length", ]
  expect_identical(plot(opal_data(compositions = lengths), "compositions")$labels$x,
                   "Length (see panel)")
  expect_identical(plot(opal_data(compositions = lengths[lengths$fleet == "c", ]),
                        "compositions")$labels$x, "Length (cm)")
  # Mean size in cm: mm and cm samples of the same fish agree.
  ms <- plot(dat, "mean_size")
  expect_plot(ms)
  s <- ms$data
  a_len <- s[s$fleet_label == "a" & s$type == "length" & s$size_units == "cm", ]
  expect_identical(a_len$mean[1], a_len$mean[2])
  expect_setequal(unique(s$panel), c("Mean length (cm)", "Mean weight (kg)",
                                     "Mean length (model units)"))
  # Without bin_units the plots are as before.
  comps$bin_units <- NULL
  comps <- comps[comps$fleet == "b", ]
  p <- plot(opal_data(compositions = comps), "compositions")
  expect_plot(p)
  expect_identical(p$labels$x, "Length")
  expect_identical(unique(plot(opal_data(compositions = comps), "mean_size")$data$panel), "Mean length")
})
