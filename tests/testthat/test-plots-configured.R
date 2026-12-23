# Plots of configured models (#342): calendar time, seasons and names.

plots_configured_obj <- function(index_scale = 1) {
  key <- paste0("plots_configured_", index_scale)
  if (is.null(.opal_test_cache[[key]])) {
    years <- 2001:2006
    yr <- rep(years, each = 4)
    q <- rep(1:4, length(years))
    bio <- biology(natural_mortality = 0.4, growth = c(L1 = 45, L2 = 150, k = 0.3, A1 = 1, A2 = 10),
                   growth_cv = c(0.15, 0.08), maturity = c(length_50 = 100, length_95 = 120),
                   length_weight = c(a = 2e-5, b = 3), steepness = 0.8, n_age = 12)
    d <- opal_data(
      fleets = data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                          units = c("t", NA)),
      catch = data.frame(fleet = "longline", year = yr, season = q, value = 1000, units = "t"),
      indices = data.frame(index = "ll_cpue", fleet = "longline", year = yr, season = q,
                           value = index_scale * (1 + 0.2 * (q - 2.5)), sd_log = 0.2),
      seasons = data.frame(season = rep(1:4, each = 3), month = 1:12))
    cfg <- suppressMessages(opal_config(d, dt = 0.25, catch_method = "harvest_rate", biology = bio))
    setup <- suppressWarnings(suppressMessages(opal_setup(cfg)))
    .opal_test_cache[[key]] <- opal_build(opal_obj(setup))
  }
  .opal_test_cache[[key]]
}

# 0.2.0 objects, built once: the opaka quickstart, and a copy whose CPUE years are
# shifted (the same panels at other times).
plots_legacy_obj <- function(variant = c("opaka", "shifted")) {
  variant <- match.arg(variant)
  key <- paste0("plots_legacy_", variant)
  if (is.null(.opal_test_cache[[key]])) {
    inputs <- opaka_quickstart_inputs()
    x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
    if (variant == "shifted") {
      data <- x$data
      data$cpue_data$year <- data$cpue_data$year + 100
      x <- suppressWarnings(opal_update(x, data = data))
    }
    .opal_test_cache[[key]] <- opal_build(x)
  }
  .opal_test_cache[[key]]
}

test_that("a configured object keeps the tables that name its steps, fleets and indices", {
  x <- plots_configured_obj()
  meta <- .opal_plot_meta(x)
  expect_equal(meta$fleets, c("longline", "survey"))
  expect_equal(meta$index_names, "ll_cpue")
  expect_equal(meta$per_year, 4L)
  expect_equal(meta$slots[c(1, 4)], c("Season 1 (Jan-Mar)", "Season 4 (Oct-Dec)"))
  expect_equal(.opal_plot_time(meta)[1:5], c(2001, 2001.25, 2001.5, 2001.75, 2002))
  expect_equal(length(.opal_plot_time(meta, nrow(meta$calendar) + 1L)), nrow(meta$calendar) + 1L)
  # Only raw scalars and short vectors are stored (the memory gate): the
  # calendar is derived when a plot needs it, and no table is kept.
  s <- x$configuration$setup
  expect_false(any(vapply(s, is.data.frame, logical(1))))
  expect_null(s$calendar)
  expect_equal(s[c("first_year", "dt", "year_start_month")], list(first_year = 2001L, dt = 0.25, year_start_month = 1L))
  # Not part of the model identity: the object still validates.
  expect_silent(validate_opal_obj(x))
})

test_that("the plot tables survive opal_save() and opal_read()", {
  x <- plots_configured_obj()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  suppressMessages(opal_save(x, file))
  y <- suppressMessages(opal_read(file))
  expect_identical(.opal_plot_meta(y), .opal_plot_meta(x))
})

test_that("spawning biomass and recruitment are drawn in calendar time", {
  x <- plots_configured_obj()
  p <- plot_biomass_spawning(x)
  expect_equal(range(p$data$year), c(2001, 2007))
  expect_equal(nrow(p$data), 25L)
  expect_equal(p$data$year[1:3], c(2001, 2001.25, 2001.5))
  r <- plot_recruitment(x)
  expect_equal(range(r$data$year), c(2001, 2007))
  # Overlaying two models keeps the labels.
  p2 <- plot_biomass_spawning(list(x, x), labels = c("a", "b"))
  expect_equal(levels(p2$data$Model), c("a", "b"))
  expect_equal(range(p2$data$year), c(2001, 2007))
})

test_that("plot_cpue has one named panel per season, with the line within each", {
  x <- plots_configured_obj()
  p <- plot_cpue(x)
  expect_equal(levels(p$data$panel), sprintf("ll_cpue | Season %d (%s)", 1:4,
                                             c("Jan-Mar", "Apr-Jun", "Jul-Sep", "Oct-Dec")))
  expect_equal(range(p$data$time), c(2001, 2006.75))
  # Each panel has one observation a year, at that season's time.
  per_panel <- split(p$data$time, p$data$panel)
  expect_equal(lengths(per_panel, use.names = FALSE), rep(6L, 4))
  expect_equal(per_panel[[2]], 2001:2006 + 0.25)
  expect_true(all(vapply(per_panel, function(t) !is.unsorted(t), logical(1))))
  expect_s3_class(p$facet, "FacetWrap")
  expect_equal(names(p$facet$params$facets), "panel")
  # Observations are grey, the fit is the first brand colour.
  scale <- p$scales$get_scales("colour")
  expect_equal(unname(scale$palette(2)), unname(c(.opal_colours[["truth"]], .opal_discrete_colours[1])))
  expect_equal(unique(as.character(p$data$Model)), "Predicted")
})

test_that("models keep their label and colour across plots, whatever the order", {
  x <- plots_configured_obj()
  labels <- c("First", "Second", "Third")
  models <- list(x, x, x)
  # Line colours by label, from the built layer (group = order of the labels).
  line_colours <- function(p, layer, lab = labels) {
    d <- ggplot2::ggplot_build(p)$data[[layer]]
    d <- d[!duplicated(d$group), ]
    stats::setNames(d$colour[order(d$group)][seq_along(lab)], lab)
  }
  expected <- .opal_label_colours(labels)
  b <- plot_biomass_spawning(models, labels = labels)
  r <- plot_recruitment(models, labels = labels)
  cp <- plot_cpue(models, labels = labels)
  expect_equal(levels(r$data$Model), labels)
  expect_equal(levels(cp$data$Model), labels)
  expect_equal(line_colours(b, 1), expected)
  expect_equal(line_colours(r, 2), expected)
  # plot_cpue() and plot_recruitment() map the same labels to the same colours,
  # and the legend names the models.
  d <- ggplot2::ggplot_build(cp)$data[[3]]
  expect_setequal(unique(d$colour), unname(expected))
  one <- function(p, layer) unique(ggplot2::ggplot_build(p)$data[[layer]]$colour)
  for (lab in labels) {
    expect_equal(one(plot_cpue(list(x), labels = lab), 3), one(plot_recruitment(list(x), labels = lab), 2))
  }
  expect_false(anyNA(cp$data$panel))
  expect_equal(one(plot_cpue(models[1:2], labels = labels[1:2]), 3)[1:2], unname(expected[1:2]))
  # The recruitment mean is a dotted line in the model's colour.
  expect_equal(unique(ggplot2::ggplot_build(r)$data[[1]]$linetype), "dotted")
  expect_equal(unique(ggplot2::ggplot_build(r)$data[[2]]$linetype), 1)
  # The same label gives the same colour whatever the order it is drawn in,
  # when the colours are given by label.
  b2 <- plot_biomass_spawning(models[3:1], labels = labels[3:1], colours = expected)
  expect_equal(line_colours(b2, 1, labels[3:1]), expected[labels[3:1]])
  # More than six models use turbo.
  expect_length(unique(.opal_label_colours(paste("m", 1:8))), 8L)
  expect_error(plot_recruitment(models, labels = "a"), "one entry")
})

test_that("catch, harvest rate and initial numbers use names and calendar time", {
  x <- plots_configured_obj()
  p <- suppressMessages(plot_catch(x))
  expect_equal(levels(p$data$fishery)[1], "longline (t)")
  expect_equal(range(p$data$year), c(2001, 2006.75))
  expect_false(any(grepl("Season:", names(p$facet$params$facets))))
  h <- plot_hrate(x)
  expect_equal(range(h$data$year), c(2001, 2006.75))
  expect_equal(h$labels$x, "Age (years)")
  expect_equal(max(h$data$age), 3)
  i <- plot_initial_numbers(x)
  expect_equal(i$labels$x, "Age (years)")
  expect_equal(max(i$data$age), 3)
})

test_that("a model with one step a year has season labels that span the year", {
  cal <- data.frame(step = 1:3, year = 2001:2003, step_in_year = 1L, t_start = 2001:2003, dt = 1)
  expect_equal(.opal_plot_slot_labels(cal, NULL), "Jan-Dec")
  expect_equal(.opal_plot_slot_labels(cal, data.frame(season = 1L, month = 1:12)), "Season 1 (Jan-Dec)")
})

test_that("0.2.0 objects plot as before", {
  x <- plots_legacy_obj()
  expect_null(.opal_plot_meta(x))
  d <- x$data
  p <- plot_biomass_spawning(x)
  expect_equal(unique(p$data$year), d$first_yr:(d$last_yr + 1))
  expect_equal(p$labels$x, "Year")
  r <- plot_recruitment(x)
  expect_equal(r$data$year, d$first_yr:(d$last_yr + 1))
  c0 <- suppressWarnings(plot_cpue(x))
  # The strips are the engine's numbers, as before: season / fishery / index.
  expect_match(levels(c0$data$panel)[1], "^1 / [0-9]+ / [0-9]+$")
})

test_that("models that share the index name are never rescaled; relative = TRUE keeps what the data say (D4)", {
  x <- plots_configured_obj()
  # A model fitted to a revised index: the same name, values 1000 times larger.
  y <- plots_configured_obj(1000)
  for (models in list(list(x, y), list(y, x))) {
    labels <- if (identical(models[[1]], x)) c("raw", "revised") else c("revised", "raw")
    p <- plot_cpue(models, labels = labels)
    expect_equal(p$labels$y, "CPUE (relative to series mean)")
    d <- p$data
    # One divisor for the panel (the first model's observations): the revised
    # model's line stays 1000 times the other's, not moved onto it.
    ratio <- mean(d$pred[d$Model == "revised"]) / mean(d$pred[d$Model == "raw"])
    expect_equal(ratio, 1000, tolerance = 0.1)
    # The panel's observations are the first model's: mean 1.
    o <- ggplot2::ggplot_build(p)$data[[1]]
    expect_equal(tapply(o$y, o$PANEL, mean)[[1]], 1)
  }
  # One model stays in raw units unless asked; either way can be set.
  expect_equal(plot_cpue(x)$labels$y, "CPUE")
  expect_equal(plot_cpue(x, relative = TRUE)$labels$y, "CPUE (relative to series mean)")
  expect_equal(plot_cpue(list(x, y), relative = FALSE)$labels$y, "CPUE")
  expect_error(plot_cpue(x, relative = NA), "relative")
})


test_that("`colours` keeps each model's colour when a subset is plotted", {
  x <- plots_configured_obj()
  all_labels <- c("First", "Second", "Third")
  colours <- .opal_label_colours(all_labels)
  line_colour <- function(p, layer) unique(ggplot2::ggplot_build(p)$data[[layer]]$colour)
  # Without `colours` the colour follows the position in `labels` ...
  expect_equal(line_colour(plot_recruitment(list(x), labels = "Third"), 2), unname(.opal_label_colours("Third")))
  expect_false(identical(unname(.opal_label_colours("Third")), unname(colours[["Third"]])))
  # ... with it, a subset keeps the colour of the full set, in all three plots.
  expect_equal(line_colour(plot_biomass_spawning(list(x), labels = "Third", colours = colours), 1),
               unname(colours[["Third"]]))
  expect_equal(line_colour(plot_recruitment(list(x), labels = "Third", colours = colours), 2),
               unname(colours[["Third"]]))
  expect_equal(line_colour(plot_cpue(list(x), labels = "Third", colours = colours), 3),
               unname(colours[["Third"]]))
  both <- plot_cpue(list(x, x), labels = c("Third", "First"), colours = colours)
  expect_setequal(line_colour(both, 3), unname(colours[c("Third", "First")]))
  # Errors name the problem.
  expect_error(plot_recruitment(list(x), labels = "Fourth", colours = colours), "no colour for: Fourth")
  expect_error(plot_recruitment(list(x), labels = "Third", colours = unname(colours)), "character vector")
})

# Small configured models with chosen index series (#342 review) ---------------------

# `indices`: a named list, one entry per index: fleet, quarters, years, scale.
# `years` are the model's catch years; `per_year` steps (and seasons) a year;
# `blocks` the first year of a second catchability version of the first index;
# `count_units` the model's count units.
plots_model <- function(indices, catch_from = 2001L, fleets_label = NULL, years = 2001:2004,
                        per_year = 4L, blocks = NULL, count_units = NULL, year_start_month = 1L,
                        catch_unit = "t") {
  key <- paste0("plots_model_", paste(deparse(list(indices, catch_from, fleets_label, years, per_year,
                                                  blocks, count_units, year_start_month, catch_unit)), collapse = ""))
  if (is.null(.opal_test_cache[[key]])) {
    quarters <- seq_len(per_year)
    rows <- do.call(rbind, lapply(names(indices), function(nm) {
      i <- indices[[nm]]
      yr <- rep(i$years %||% years, each = length(i$quarters %||% quarters))
      q <- rep(i$quarters %||% quarters, length(i$years %||% years))
      data.frame(index = nm, fleet = i$fleet %||% "longline", year = yr, season = q,
                 value = (i$scale %||% 1) * (1 + 0.1 * q + if (isTRUE(i$flat)) 0 else 0.05 * (yr - 2000)) *
                   (if (is.null(i$jump)) 1 else ifelse(yr >= i$jump[1], i$jump[2], 1)), sd_log = 0.2)
    }))
    fleets <- data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                         units = c(catch_unit, NA))
    if (!is.null(fleets_label)) fleets$label <- fleets_label
    catch_years <- years[years >= catch_from]
    bio <- biology(natural_mortality = 0.4, growth = c(L1 = 45, L2 = 150, k = 0.3, A1 = 1, A2 = 10),
                   growth_cv = c(0.15, 0.08), maturity = c(length_50 = 100, length_95 = 120),
                   length_weight = c(a = 2e-5, b = 3), steepness = 0.8, n_age = 12)
    month <- 1:12
    d <- opal_data(
      fleets = fleets,
      catch = data.frame(fleet = "longline", year = rep(catch_years, each = per_year),
                         season = rep(quarters, length(catch_years)), value = 1000, units = catch_unit),
      indices = rows,
      seasons = data.frame(season = ((month - year_start_month) %% 12) %/% (12 / per_year) + 1,
                           month = month))
    cfg <- suppressMessages(opal_config(d, dt = 1 / per_year, catch_method = "harvest_rate", biology = bio,
                                        year_start_month = year_start_month))
    if (catch_from > years[1]) {
      cfg <- suppressMessages(setting(cfg, "first_catch_step", (catch_from - years[1]) * per_year + 1L))
    }
    if (!is.null(count_units)) cfg <- suppressMessages(setting(cfg, "count_units", count_units))
    if (!is.null(blocks)) cfg <- suppressMessages(vary(cfg, "catchability", names(indices)[1], by_blocks(blocks)))
    setup <- suppressWarnings(suppressMessages(opal_setup(cfg)))
    # Built once: the plots take the built object (opal_build() keeps the record).
    .opal_test_cache[[key]] <- opal_build(opal_obj(setup))
  }
  .opal_test_cache[[key]]
}

two_series <- list(ll_cpue = list(fleet = "longline"), survey = list(fleet = "survey", scale = 3))

test_that("several models share panels by index name and step (B1)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  a <- plots_model(two_series)
  b <- plots_model(two_series["survey"])
  p <- plot_cpue(list(a, b), labels = c("A", "B"), relative = FALSE)
  expect_false(anyNA(p$data$panel))
  # B has only the survey series: its rows are in the survey panels, none in ll_cpue's.
  b_panels <- unique(as.character(p$data$panel[p$data$Model == "B"]))
  expect_true(all(grepl("^survey", b_panels)))
  expect_equal(sum(p$data$Model == "B"), 16L)
  expect_equal(sum(p$data$Model == "A"), 32L)
  # B's predictions are the survey's, not the ll_cpue series': about 3 times larger.
  d <- ggplot2::ggplot_build(p)$data[[3]]
  expect_equal(nlevels(p$data$panel), 8L)
  by_model <- tapply(p$data$pred, list(p$data$Model, grepl("^survey", p$data$panel)), mean)
  expect_gt(by_model["B", "TRUE"], 2 * by_model["A", "FALSE"])
})

test_that("panels are the union of the models' indices, in any order (N2)", {
  a <- plots_model(two_series)
  few <- plots_model(list(ll_cpue = list(years = 2001:2002)))
  for (models in list(list(a, few), list(few, a))) {
    labels <- if (identical(models[[1]], a)) c("A", "C") else c("C", "A")
    p <- plot_cpue(models, labels = labels, relative = FALSE)
    expect_false(anyNA(p$data$panel))
    # Both indices have their four season panels, whatever the order.
    expect_equal(nlevels(p$data$panel), 8L)
    # C has only ll_cpue, in 2001-02: no line in the survey panels.
    c_rows <- p$data[p$data$Model == "C", ]
    expect_true(all(grepl("^ll_cpue", as.character(c_rows$panel))))
    expect_equal(range(c_rows$time), c(2001, 2002.75))
    expect_equal(sum(p$data$Model == "A"), 32L)
  }
  # The same index with other years is drawn where it has values.
  later <- plots_model(list(ll_cpue = list(years = 2003:2004)))
  expect_false(anyNA(plot_cpue(list(few, later), labels = c("C", "D"))$data$panel))
})

test_that("a model with differently named quarterly series matches by step only when one series per step (B1)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  one <- plots_model(list(ll_cpue = list()))
  quarterly <- plots_model(setNames(lapply(1:4, function(q) list(quarters = q)), paste0("q", 1:4)))
  p <- suppressMessages(plot_cpue(list(one, quarterly), labels = c("one", "quarterly")))
  expect_false(anyNA(p$data$panel))
  expect_equal(nlevels(p$data$panel), 4L)
  expect_equal(as.numeric(table(p$data$Model)), c(16, 16))
  # The two models' observations are the same numbers, so they coincide after
  # scaling, and the y label says what the axis is.
  expect_equal(p$labels$y, "CPUE (relative to series mean)")
  expect_equal(sort(p$data$value[p$data$Model == "one"]), sort(p$data$value[p$data$Model == "quarterly"]))
  # With two series in a month on the first model the month alone is ambiguous:
  # nothing is mapped, and the quarterly series have their own panels.
  two <- plots_model(two_series)
  p2 <- expect_silent(plot_cpue(list(two, quarterly), labels = c("two", "quarterly")))
  expect_equal(nlevels(p2$data$panel), 12L)
  expect_false(anyNA(p2$data$panel))
})

test_that("a mix of configured and 0.2.0 models stops with one error (S1)", {
  x <- plots_configured_obj()
  x0 <- plots_legacy_obj()
  for (f in list(function(l) plot_biomass_spawning(l, labels = c("a", "b")),
                 function(l) plot_recruitment(l, labels = c("a", "b")),
                 function(l) plot_cpue(l, labels = c("a", "b")))) {
    err <- tryCatch(suppressWarnings(f(list(x, x0))), error = identity)
    expect_s3_class(err, "opal_plot_model_mix")
    expect_match(conditionMessage(err), "opal_from_legacy()", fixed = TRUE)
    expect_s3_class(tryCatch(suppressWarnings(f(list(x0, x))), error = identity), "opal_plot_model_mix")
  }
})

test_that("strips use the fleets table's label, falling back to the id (S2)", {
  m <- plots_model(two_series, fleets_label = c("Longline, area 1", "Survey"))
  expect_equal(.opal_plot_meta(m)$fleet_labels, c("Longline, area 1", "Survey"))
  expect_equal(.opal_plot_meta(m)$fleets, c("longline", "survey"))
  p <- suppressMessages(plot_catch(m))
  expect_equal(levels(p$data$fishery)[1], "Longline, area 1 (t)")
  # No label set: the id. A label that two fleets have gets the id added.
  expect_equal(.opal_plot_meta(plots_configured_obj())$fleet_labels, c("longline", "survey"))
  expect_equal(.opal_plot_fleet_labels(data.frame(fleet = c("a", "b"), label = c("x", "x")), c("a", "b")),
               c("x (a)", "x (b)"))
})

test_that("plot_hrate() shows steps from the first catch on, and takes calendar years", {
  m <- plots_model(two_series, catch_from = 2003L)
  h <- plot_hrate(m)
  expect_gte(min(h$data$year), 2003)
  expect_equal(max(h$data$year), 2004.75)
  # The default keeps every step, also when the model year starts in October:
  # the first step starts in 1951.75.
  oct <- suppressWarnings(suppressMessages(opal_obj(opal_setup(opal_config(
    opal_data(fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
              catch = data.frame(fleet = "longline", year = rep(2001:2003, each = 4), season = rep(1:4, 3),
                                 value = 1000, units = "t"),
              indices = data.frame(index = "ll", fleet = "longline", year = rep(2001:2003, each = 4),
                                   season = rep(1:4, 3), value = 1, sd_log = 0.2),
              seasons = data.frame(season = ((1:12 - 10) %% 12) %/% 3 + 1, month = 1:12)),
    dt = 0.25, catch_method = "harvest_rate", year_start_month = 10L,
    biology = biology(natural_mortality = 0.4, growth = c(L1 = 45, L2 = 150, k = 0.3, A1 = 1, A2 = 10),
                      growth_cv = c(0.15, 0.08), maturity = c(length_50 = 100, length_95 = 120),
                      length_weight = c(a = 2e-5, b = 3), steepness = 0.8, n_age = 12))))))
  times <- .opal_plot_time(.opal_plot_meta(oct))
  expect_false(isTRUE(all.equal(times[1], floor(times[1]))))
  expect_equal(min(plot_hrate(oct)$data$year), times[1])
  # `years` are calendar years: every quarter of them is shown.
  all_years <- plot_hrate(plots_model(two_series), years = 2002:2003)
  expect_equal(sort(unique(all_years$data$year)), seq(2002, 2003.75, by = 0.25))
})

test_that("labels must be unique and the label Observed is reserved (N2, N3)", {
  x <- plots_configured_obj()
  expect_error(plot_biomass_spawning(list(x, x), labels = c("A", "A")), "unique")
  expect_error(plot_recruitment(list(x, x), labels = c("A", NA)), "missing")
  expect_error(plot_cpue(list(x, x), labels = c("Observed", "B")), "Observed")
})

test_that("changing the data of a configured object drops its plot tables (N7)", {
  x <- plots_configured_obj()
  same <- opal_update(x, metadata = list(note = "kept"))
  expect_false(is.null(.opal_plot_meta(same)))
  data <- x$data
  data$cpue_data$value[1] <- data$cpue_data$value[1] * 2
  changed <- suppressWarnings(opal_update(x, data = data))
  expect_null(.opal_plot_meta(changed))
  expect_s3_class(suppressWarnings(plot_cpue(changed)), "ggplot")
})

test_that("numbers are shown in millions of fish in the model's count units (B1, Gemini)", {
  m <- plots_model(two_series)
  report <- opal_report(m)
  for (units in c("1000s", "n")) {
    mu <- m
    mu$configuration$setup$count_units <- units
    factor <- if (units == "n") 1 else 1000
    expect_equal(.opal_plot_meta(mu)$count_factor, factor)
    r <- plot_recruitment(mu)
    expect_equal(r$data$value, report$number_ysa[, 1, 1] * factor / 1e6)
    expect_equal(unique(r$data$R0), report$R0 * factor / 1e6)
    i <- plot_initial_numbers(mu)
    expect_equal(i$data$value, report$number_ysa[1, 1, ] * factor / 1e6)
  }
  # The catch label follows the mass and count units: kg x 1000s is tonnes,
  # kg x n is kilograms.
  expect_equal(levels(suppressMessages(plot_catch(m))$data$fishery)[1], "longline (t)")
  mn <- m
  mn$configuration$setup$count_units <- "n"
  expect_equal(levels(suppressMessages(plot_catch(mn))$data$fishery)[1], "longline (kg)")
})

test_that("several models are matched on calendar time, not on step numbers (B2)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  a <- plots_model(two_series["ll_cpue"])
  # A model that starts a year later (its step 1 is 2002.0) ...
  later <- plots_model(two_series["ll_cpue"], years = 2002:2003)
  p <- plot_cpue(list(a, later), labels = c("A", "late"), relative = FALSE)
  d <- p$data
  # ... draws its rows at its own times, in the panel of the same season.
  expect_equal(sort(unique(d$time[d$Model == "late"])), seq(2002, 2003.75, by = 0.25))
  panel_month <- function(panel) c(1, 4, 7, 10)[as.integer(sub("^ll_cpue \\| Season ([0-9]).*", "\\1", panel))]
  month <- round((d$time - floor(d$time)) * 12) + 1
  expect_equal(panel_month(as.character(d$panel)), month)
  # A model that covers other years is drawn where it has values (see the union
  # test below); only a series that no earlier model has is an error.
  # Different step lengths cannot share panels.
  half <- plots_model(two_series["ll_cpue"], per_year = 2L)
  err <- tryCatch(plot_cpue(list(a, half), labels = c("A", "half")), error = identity)
  expect_s3_class(err, "opal_plot_dt_mismatch")
  expect_match(conditionMessage(err), "'half'")
  # The same observations in a model year that starts in October are matched to
  # the same calendar months.
  oct <- plots_model(two_series["ll_cpue"], year_start_month = 10L)
  po <- plot_cpue(list(a, oct), labels = c("A", "oct"), relative = FALSE)
  d <- po$data
  month <- round((d$time - floor(d$time)) * 12) + 1
  expect_equal(panel_month(as.character(d$panel)), month)
  expect_false(anyNA(d$panel))
})

test_that("panels are one for each index and season, whatever the catchability versions (B3)", {
  blocked <- plots_model(two_series["ll_cpue"], blocks = 2003L)
  single <- plots_model(two_series["ll_cpue"])
  expect_equal(.opal_plot_meta(blocked)$index_names, c("ll_cpue", "ll_cpue"))
  p <- plot_cpue(blocked)
  expect_equal(nlevels(p$data$panel), 4L)
  expect_equal(levels(p$data$panel), levels(plot_cpue(single)$data$panel))
  # Relative scaling is by index and season, not by version block, and does not
  # depend on the order of the models.
  for (models in list(list(blocked, single), list(single, blocked))) {
    q <- plot_cpue(models, labels = c("one", "two"))
    by_panel <- tapply(q$data$value, list(q$data$Model, q$data$panel), mean)
    expect_equal(as.numeric(by_panel), rep(1, 8))
    expect_equal(nlevels(q$data$panel), 4L)
    expect_false(anyNA(q$data$panel))
  }
  # Strips do not repeat version names.
  expect_false(any(grepl("block|version|\\(", gsub("\\(Jan-Mar\\)|\\(Apr-Jun\\)|\\(Jul-Sep\\)|\\(Oct-Dec\\)", "", levels(p$data$panel)))))
})

test_that("plot_cpue() without CPUE stops with a classed error (S3)", {
  x <- plots_configured_obj()
  no_index <- plots_model(list(), catch_from = 2001L)
  expect_error(plot_cpue(no_index), class = "opal_plot_no_cpue")
  err <- tryCatch(plot_cpue(list(x, no_index), labels = c("with", "without")), error = identity)
  expect_s3_class(err, "opal_plot_no_cpue")
  expect_match(conditionMessage(err), "'without'")
})

test_that("an imported model's first catch year is read from its own first_yr (S1)", {
  q <- opaka_quickstart_inputs()
  d <- q$data
  d$first_yr <- 1949
  d$last_yr <- 1949 + d$n_year - 1
  d$years <- seq(1949, by = 1, length.out = d$n_year)
  d$first_yr_catch <- 1949 + 3
  cfg <- suppressMessages(suppressWarnings(opal_from_legacy(d, list(first_year = 1949, dt = 1), q$parameters, q$map)))
  obj <- opal_obj(setup_quiet(cfg))
  expect_equal(c(obj$data$first_yr, obj$data$first_yr_catch), c(1949, 1952))
  h <- plot_hrate(obj)
  expect_gt(nrow(h$data), 0L)
  expect_equal(min(h$data$year), 1952)
})

test_that("season labels use all the months a step covers (S2)", {
  cal <- data.frame(step = 1:2, year = 2001L, step_in_year = 1:2, t_start = c(2001, 2001.5), dt = 0.5)
  quarters <- data.frame(season = rep(1:4, each = 3), month = 1:12)
  # A half-year step covers two seasons: labelled by its months.
  expect_equal(.opal_plot_slot_labels(cal, quarters), c("Jan-Jun", "Jul-Dec"))
  halves <- data.frame(season = rep(1:2, each = 6), month = 1:12)
  expect_equal(.opal_plot_slot_labels(cal, halves), c("Season 1 (Jan-Jun)", "Season 2 (Jul-Dec)"))
  # A year that starts in February: steps of a quarter run Feb-Apr, ...
  feb <- data.frame(step = 1:4, year = 2001L, step_in_year = 1:4, t_start = 2001 + c(1, 4, 7, 10) / 12,
                    dt = 0.25)
  expect_equal(.opal_plot_slot_labels(feb, quarters), c("Feb-Apr", "May-Jul", "Aug-Oct", "Nov-Jan"))
})

test_that("colours must be a clean named character vector (S5)", {
  x <- plots_configured_obj()
  ok <- c(a = "#27A7BE")
  expect_s3_class(plot_recruitment(list(x), labels = "a", colours = ok), "ggplot")
  expect_error(plot_recruitment(list(x), labels = "a", colours = c(a = NA_character_)), "missing or empty")
  expect_error(plot_recruitment(list(x), labels = "a", colours = c(a = "")), "missing or empty")
  expect_error(plot_recruitment(list(x), labels = "a", colours = c(a = "red", a = "blue")), "character vector")
  expect_error(plot_recruitment(list(x), labels = "a", colours = factor(c(a = "red"))), "character")
  expect_error(plot_recruitment(list(x), labels = "a", colours = c("red")), "character vector")
})

test_that("a missing model list and the report point (S4, N3)", {
  expect_error(plot_biomass_spawning(list()), "at least one model")
  expect_error(plot_recruitment(list()), "at least one model")
  # Every plot reports at the best point: a fake objective with an environment.
  seen <- character()
  object <- list(env = list(last.par.best = c(a = 1)),
                 report = function(par = NULL) { seen <<- c(seen, if (is.null(par)) "none" else "best"); list(catch_pred_ysf = array(1, c(1, 1, 1))) })
  invisible(.opal_plot_report(object))
  expect_equal(seen, "best")
  expect_error(plot_recruitment(list(plots_configured_obj(), plots_configured_obj()), labels = c("A", "A", "B")), "one entry")
  expect_error(plot_recruitment(list(plots_configured_obj(), plots_configured_obj()), labels = c("A", "A")),
               "'A' is given more than once")
})

test_that("models whose years partly overlap are drawn where each has values, in either order (R2)", {
  early <- plots_model(two_series["ll_cpue"], years = 2001:2004)
  late <- plots_model(two_series["ll_cpue"], years = 2003:2006)
  for (models in list(list(early, late), list(late, early))) {
    labels <- if (identical(models[[1]], early)) c("early", "late") else c("late", "early")
    p <- plot_cpue(models, labels = labels, relative = FALSE)
    d <- p$data
    expect_false(anyNA(d$panel))
    expect_equal(nlevels(d$panel), 4L)
    expect_equal(range(d$time[d$Model == "early"]), c(2001, 2004.75))
    expect_equal(range(d$time[d$Model == "late"]), c(2003, 2006.75))
    # The observations are drawn once where the models coincide (2003-04), and
    # where only one has them.
    o <- ggplot2::ggplot_build(p)$data[[1]]
    expect_equal(nrow(o), 6 * 4)
    # Every row is in the panel of its own season.
    month <- round((d$time - floor(d$time)) * 12) + 1
    expect_equal(c(1, 4, 7, 10)[as.integer(sub("^ll_cpue \\| Season ([0-9]).*", "\\1", as.character(d$panel)))], month)
  }
  # An index that only one model has gets its own panels, in either order.
  surveyed <- plots_model(two_series["survey"], years = 2003:2006)
  for (models in list(list(early, surveyed), list(surveyed, early))) {
    p <- plot_cpue(models, labels = c("a", "b"))
    expect_equal(nlevels(p$data$panel), 8L)
    expect_false(anyNA(p$data$panel))
  }
  # Different step lengths still stop.
  expect_error(plot_cpue(list(early, plots_model(two_series["ll_cpue"], per_year = 2L)), labels = c("a", "b")),
               class = "opal_plot_dt_mismatch")
})

test_that("relative values are scaled by index and season, not by catchability block (R3)", {
  # Two blocks whose levels differ by a factor of 3.
  spec <- list(ll_cpue = list(flat = TRUE, jump = c(2003, 3)))
  blocked <- plots_model(spec, blocks = 2003L)
  p <- plot_cpue(blocked, relative = TRUE)
  d <- p$data[p$data$panel == levels(p$data$panel)[1], ]
  low <- d$value[d$time < 2003]
  high <- d$value[d$time >= 2003]
  # Scaled by the panel's mean: the blocks keep their ratio (3), instead of
  # both being 1 as when each block is scaled by its own mean.
  expect_equal(mean(high) / mean(low), 3)
  expect_equal(mean(d$value), 1)
  expect_false(isTRUE(all.equal(mean(low), 1)))
})

test_that("catch in numbers is labelled with the count unit, and biomass with the mass unit (R1)", {
  m <- plots_model(two_series, catch_unit = "1000s")
  expect_equal(levels(suppressMessages(plot_catch(m))$data$fishery)[1], "longline (1000s of fish)")
  mn <- m
  mn$configuration$setup$count_units <- "n"
  expect_equal(levels(suppressMessages(plot_catch(mn))$data$fishery)[1], "longline (numbers)")
  # Absolute spawning output takes the biomass unit; `units` still overrides it,
  # and 0.2.0 models keep "model units".
  expect_equal(plot_biomass_spawning(m, relative = FALSE)$labels$y, "Spawning output (t)")
  expect_equal(plot_biomass_spawning(m, relative = FALSE, units = "eggs")$labels$y, "Spawning output (eggs)")
  x0 <- plots_legacy_obj()
  expect_equal(plot_biomass_spawning(x0, relative = FALSE)$labels$y, "Spawning output (model units)")
})

test_that("a mapped split-year model says so (F1)", {
  a <- plots_model(list(ll_cpue = list()))
  # Two surveys that sample different quarters look like one index split by quarter.
  sa <- plots_model(list(spring = list(quarters = 2), autumn = list(quarters = 4)))
  expect_message(p <- plot_cpue(list(a, sa), labels = c("A", "SA")), class = "opal_plot_series_mapped")
  msg <- tryCatch(plot_cpue(list(a, sa), labels = c("A", "SA")), message = function(m) conditionMessage(m))
  expect_match(msg, "Model 'SA'")
  expect_match(msg, "'spring' and 'autumn'")
  expect_match(msg, "'ll_cpue'")
  expect_equal(unique(sub(" \\|.*", "", as.character(p$data$panel))), "ll_cpue")
  # A C2-like quarterly model does too.
  quarterly <- plots_model(setNames(lapply(1:4, function(q) list(quarters = q)), paste0("q", 1:4)))
  expect_message(plot_cpue(list(a, quarterly), labels = c("A", "Q")), class = "opal_plot_series_mapped")
  # Models that share an index name map nothing: no message.
  expect_silent(plot_cpue(list(a, a), labels = c("A", "B")))
})

test_that("0.2.0 models draw the observations of their own panels too (G1)", {
  a <- plots_legacy_obj()
  b <- plots_legacy_obj("shifted")
  cells <- function(x) {
    d <- as.data.frame(x$data$cpue_data)
    n_season <- x$data$n_season
    season <- if ("season" %in% names(d)) d$season else (d$ts - 1L) %% n_season + 1L
    year <- if ("year" %in% names(d)) d$year else x$data$first_yr + (d$ts - 1L) %/% n_season
    index <- if ("index" %in% names(d)) d$index else 1L
    paste(paste(season, d$fishery, index, sep = " / "), year)
  }
  for (models in list(list(a, b), list(b, a))) {
    p <- suppressWarnings(plot_cpue(models, labels = c("one", "two"), relative = FALSE))
    expect_false(anyNA(p$data$panel))
    # Every (panel, time) of either model has an observation point, once.
    obs <- ggplot2::ggplot_build(p)$data[[1]]
    expect_equal(nrow(obs), length(unique(unlist(lapply(models, cells)))))
    # The panels are the union, and each model has lines in its own.
    own <- lapply(seq_along(models), function(j) unique(as.character(p$data$panel[p$data$Model == c("one", "two")[j]])))
    expect_equal(nlevels(p$data$panel), length(unique(unlist(own))))
  }
})

test_that("relative scaling has one divisor for each panel when years partly overlap (S1, round 2)", {
  early <- plots_model(two_series["ll_cpue"], years = 2001:2004)
  late <- plots_model(two_series["ll_cpue"], years = 2003:2006)
  p <- plot_cpue(list(early, late), labels = c("early", "late"))
  o <- ggplot2::ggplot_build(p)$data[[1]]
  first_panel <- o[o$PANEL == 1, ]
  first_panel <- first_panel[order(first_panel$x), ]
  # Season 1 observations: 1 + 0.1 + 0.05 (year - 2000), one series 2001-06,
  # divided by its mean over the union of the times.
  raw <- 1.1 + 0.05 * (2001:2006 - 2000)
  expect_equal(first_panel$x, 2001:2006)
  expect_equal(first_panel$y, raw / mean(raw))
  # Each model's predictions are divided by the same number: the means of the
  # two lines differ from 1 by how the models differ, not by their own means.
  d <- p$data[p$data$panel == levels(p$data$panel)[1], ]
  expect_false(isTRUE(all.equal(mean(d$pred[d$Model == "early"]), 1)))
})

test_that("a split-year model maps by month of the year, whatever its years (N1, round 2)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  sa <- plots_model(list(spring = list(quarters = 2), autumn = list(quarters = 4)))
  sb <- plots_model(list(s2 = list(quarters = 2), s4 = list(quarters = 4)), years = 2003:2006)
  expect_message(p <- plot_cpue(list(sa, sb), labels = c("sa", "sb")), class = "opal_plot_series_mapped")
  expect_equal(nlevels(p$data$panel), 2L)
  expect_false(anyNA(p$data$panel))
})

test_that("annual models whose years start in different months get distinct strips (N3, round 2)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  jan <- plots_model(list(ll_cpue = list()), per_year = 1L)
  jul <- plots_model(list(ll_cpue = list()), per_year = 1L, year_start_month = 7L)
  p <- plot_cpue(list(jan, jul), labels = c("jan", "jul"), relative = FALSE)
  expect_equal(nlevels(p$data$panel), 2L)
  expect_true(any(grepl("Jul-Jun", levels(p$data$panel))))
  # One annual model keeps the plain strip.
  expect_equal(levels(plot_cpue(jan)$data$panel), "ll_cpue")
})

test_that("lines of several models differ in width so that overlaps stay visible (N5, round 2)", {
  skip_unless_extended() # a combination: its rule has a default-tier test above or below
  x <- plots_configured_obj()
  models <- list(x, x, x)
  labels <- c("a", "b", "c")
  widths <- function(p, layer) sort(unique(ggplot2::ggplot_build(p)$data[[layer]]$linewidth), decreasing = TRUE)
  expect_length(widths(plot_biomass_spawning(models, labels = labels), 1), 3L)
  expect_length(widths(plot_recruitment(models, labels = labels), 2), 3L)
  expect_length(widths(plot_cpue(models, labels = labels), 3), 3L)
  expect_length(widths(plot_biomass_spawning(list(x), labels = "a"), 1), 1L)
  # The legend is titled Model in all three plots.
  expect_equal(plot_cpue(models, labels = labels)$labels$colour, "Model")
})

test_that("a mapped model in other units is rescaled against all the models before it (F1, F2)", {
  a <- plots_model(list(ll_cpue = list()), years = 2001:2002)
  names_of <- function(prefix) paste0(prefix, 1:4)
  split <- function(prefix, years, scale) {
    plots_model(setNames(lapply(1:4, function(q) list(quarters = q, scale = scale)), names_of(prefix)),
                years = years)
  }
  b <- split("q", 2001:2006, 1000)
  c <- split("r", 2005:2008, 1000)
  # C shares times with B but not with A: its units come from B, which comes from A.
  p <- suppressMessages(plot_cpue(list(a, b, c), labels = c("A", "B", "C")))
  o <- ggplot2::ggplot_build(p)$data[[1]]
  expect_lt(max(o$y), 2)
  expect_gt(min(o$y), 0.5)
  d <- p$data
  expect_lt(max(d$pred[d$Model == "C"]), 2)
  # The ratio is in the message.
  msgs <- character()
  classes <- character()
  withCallingHandlers(plot_cpue(list(a, b, c), labels = c("A", "B", "C")),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); classes <<- c(classes, class(m)[1]); invokeRestart("muffleMessage") })
  expect_equal(classes, rep("opal_plot_series_mapped", 2))
  expect_length(msgs, 2L)
  expect_match(msgs[1], "Model 'B'")
  expect_match(msgs[1], "scale of about 1000 times")
  expect_match(msgs[2], "Model 'C'")
  expect_match(msgs[2], "scale of about 1000 times")
  # A mapped model that shares no times with the models before it says its
  # units are assumed equal.
  far <- split("f", 2005:2008, 1000)
  msg <- tryCatch(plot_cpue(list(a, far), labels = c("A", "far")), message = function(m) conditionMessage(m))
  expect_match(msg, "Model 'far'")
  expect_match(msg, "all panels it shares no times")
})

test_that("plots of a configured model with stored -Inf catch are inspection and do not refuse (#338)", {
  x <- plots_configured_obj()
  y <- unclass(x)
  y$data$catch_obs_ysf[3, 1, 1] <- -Inf
  y$identity <- opal:::.opal_obj_identity(y)
  stored <- structure(y, class = class(x))
  # Stored as an earlier version left it: its build record is that of the -Inf data.
  runtime <- opal:::.opal_obj_make_runtime(stored, check = FALSE)
  y$build$objective <- as.numeric(runtime$fn(runtime$par))
  y$identity <- opal:::.opal_obj_identity(y)
  stored <- structure(y, class = class(x))
  expect_error(opal_build(stored), class = "opal_data_catch_invalid")
  expect_false(opal_diagnose(stored)$checks[["catch_observations_valid"]])
  for (plot in list(plot_cpue, plot_biomass_spawning, plot_recruitment)) {
    expect_s3_class(suppressWarnings(suppressMessages(plot(stored))), "ggplot")
  }
})
