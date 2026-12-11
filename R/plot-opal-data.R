# plot.opal_data(): see the observations before any model (#256) ----------------
#
# Plots read the observation tables only (dev/DESIGN.md invariant 8: no model
# indices) and draw them in the user's terms: fleet labels, calendar time and
# the units of the tables. No assumption of one sex, area or season.

.opal_plot_types <- c("availability", "catch", "indices", "compositions", "mean_size")

#' Plot observation data
#'
#' Draws the observations of an [opal_data()] object in calendar time, to see
#' what data there are, when, and how they look before any model is set up.
#' An observation covers its period: a month, a season (its months, from
#' `x$seasons`) or, for an annual row, the year. A season whose months run
#' across the year end (December, January, February) starts in December of
#' the previous calendar year; which year such rows belong to is settled
#' with the configuration's year start (#239).
#'
#' The plot types are:
#'
#' * `"availability"` (default): one row per fleet and kind of data (catch,
#'   each index series, length compositions, weight compositions), with a
#'   bubble at the time of each observation. Bubble area is the catch, or the
#'   total count of the composition sample, relative to the largest in the
#'   same row (so rows in different units are not compared, and every
#'   observation stays visible); index bubbles are all of one mid size. Rows
#'   with zero catch are left out, as zero catch and no row both mean no
#'   catch.
#' * `"catch"`: catch per calendar year, stacked by fleet, one panel per unit.
#'   Catch in a named mass unit (`"t"`, `"kg"`, `"lb"`; see [opal_units()]) is
#'   converted to tonnes, so those fleets stack in one "Catch (t)" panel;
#'   `"weight"`, `"numbers"` and the count units keep their own panels. Catch rows within a year (months, seasons) are
#'   summed to the year; zero catch is left out, as a zero row and no row
#'   both mean no catch.
#' * `"indices"`: each index series over time, one panel per series, with an
#'   interval of 1.96 standard deviations of the log value (`sd_log`) on
#'   either side of the value.
#' * `"compositions"`: the compositions of each fleet, type and sex, pooled
#'   over time (counts added over samples, each sample's counts spread evenly
#'   within its bins over the union of the samples' bin edges, so samples are
#'   weighted by their total count). Bars are drawn
#'   at the bins' own edges, and their height is the proportion per unit of
#'   size, so bins of different widths are not misread. When
#'   `compositions$bin_units` is given, bin edges are converted before
#'   pooling to cm (lengths) or kg (weights) and panels name the unit;
#'   samples without a unit are in the model's units and are shown in panels
#'   of their own.
#' * `"mean_size"`: the mean length or weight of each composition sample over
#'   time, by fleet, using bin midpoints (in cm or kg when `bin_units` is
#'   given, as for `"compositions"`). Panels are by type (and unit) and,
#'   where the data have sexes, by sex.
#'
#' Colours are the opal brand colours for up to six categories and the turbo
#' palette for more; panels use a white theme.
#'
#' A type with no data (an empty table, or none for the chosen fleets) gives a
#' message (`opal_plot_no_data`) and an empty plot with a note.
#'
#' @param x An [opal_data()] object.
#' @param type What to plot: `"availability"` (default), `"catch"`,
#'   `"indices"`, `"compositions"` or `"mean_size"`. The name must be given in
#'   full (no partial matching).
#' @param fleets Names of the fleets to plot (the `fleet` column of
#'   `x$fleets`; text, no missing values), or `NULL` for all. Plots are labelled with `x$fleets$label`.
#' @param ... Unused; an argument given here is an error
#'   (`opal_plot_unknown_argument`), for example a misspelt `fleets`.
#' @return A `ggplot` object.
#' @seealso [opal_data()], [summary.opal_data()]
#' @examples
#' catch <- data.frame(
#'   fleet = rep(c("longline", "handline"), each = 3),
#'   year = rep(2001:2003, 2),
#'   value = c(120, 135, 110, 40, 42, 39), units = "weight")
#' indices <- data.frame(
#'   index = "longline_cpue", fleet = "longline", year = 2001:2003,
#'   month = 6, value = c(1.2, 1.0, 0.9), cv = 0.2)
#' compositions <- data.frame(
#'   fleet = "handline", type = "length", year = rep(2002:2003, each = 5),
#'   month = 3, bin_lower = seq(20, 60, by = 10), bin_upper = seq(30, 70, by = 10),
#'   count = c(5, 22, 31, 12, 2, 3, 15, 30, 20, 6))
#' dat <- opal_data(catch = catch, indices = indices, compositions = compositions)
#' plot(dat)
#' plot(dat, "catch")
#' plot(dat, "indices")
#' plot(dat, "compositions", fleets = "handline")
#' plot(dat, "mean_size")
#' @export
plot.opal_data <- function(x, type = c("availability", "catch", "indices", "compositions",
                                         "mean_size"), fleets = NULL, ...) {
  dots <- list(...)
  if (length(dots)) {
    given <- names(dots)
    given <- if (is.null(given)) "(unnamed)" else ifelse(nzchar(given), given, "(unnamed)")
    .opal_abort("plot_unknown_argument", sprintf(
      "plot(): unused argument %s; the arguments are type and fleets.",
      .opal_enumerate(given, quote = TRUE)))
  }
  if (missing(type)) type <- "availability"
  if (!is.character(type) || length(type) != 1L || !(type %in% .opal_plot_types)) {
    n <- length(.opal_plot_types)
    .opal_abort("plot_type", sprintf(
      "plot(): type must be one of %s, or %s.",
      paste0("'", .opal_plot_types[-n], "'", collapse = ", "), paste0("'", .opal_plot_types[n], "'")))
  }
  need <- switch(type, availability = c("catch", "indices", "compositions"), catch = "catch",
                 indices = "indices", "compositions")
  data <- .opal_plot_data(x, fleets, need)
  switch(type,
         availability = .opal_plot_availability(data),
         catch = .opal_plot_catch(data),
         indices = .opal_plot_indices(data),
         compositions = .opal_plot_compositions(data),
         mean_size = .opal_plot_mean_size(data))
}

# Selected fleets, labelled, with the observations of the tables a plot
# needs placed in time.
.opal_plot_data <- function(x, fleets, need) {
  table <- x$fleets
  filtered <- !is.null(fleets)
  if (filtered) {
    if (!(is.character(fleets) || is.factor(fleets)) || anyNA(fleets)) {
      .opal_abort("plot_fleets", "plot(): fleets must be fleet names (text, with no missing values).")
    }
    fleets <- as.character(fleets)
    unknown <- setdiff(fleets, table$fleet)
    if (length(unknown)) {
      .opal_abort("plot_unknown_fleet", sprintf(
        "plot(): fleet %s is not in the fleets table (%s).",
        .opal_enumerate(unknown, quote = TRUE),
        if (nrow(table)) paste("fleets:", .opal_enumerate(table$fleet, quote = TRUE))
        else "the fleets table is empty"))
    }
    table <- table[table$fleet %in% fleets, , drop = FALSE]
  }
  labels <- table$label
  blank <- is.na(labels) | !nzchar(labels)
  labels[blank] <- table$fleet[blank]
  twice <- labels %in% labels[duplicated(labels)]
  labels[twice] <- paste0(labels[twice], " (", table$fleet[twice], ")")
  labels <- make.unique(labels, sep = " ")
  prepare <- function(d) {
    d <- d[d$fleet %in% table$fleet, , drop = FALSE]
    d <- cbind(d, .opal_plot_period(d, x$seasons))
    d$fleet_label <- factor(labels[match(d$fleet, table$fleet)], levels = labels)
    d
  }
  out <- list(fleets = table, labels = labels, filtered = filtered)
  for (name in need) out[[name]] <- prepare(x[[name]])
  out
}

# Start, end and middle (`time`) of each row's period in calendar years: a
# month, a season (its months, from the season table) or the year.
.opal_plot_period <- function(d, seasons) {
  start <- rep(0, nrow(d))
  end <- rep(1, nrow(d))
  time <- rep(0.5, nrow(d))
  monthly <- !is.na(d$month)
  start[monthly] <- (d$month[monthly] - 1) / 12
  end[monthly] <- d$month[monthly] / 12
  time[monthly] <- (d$month[monthly] - 0.5) / 12
  seasonal <- !monthly & !is.na(d$season)
  if (any(seasonal)) {
    periods <- lapply(split(seasons$month, seasons$season), .opal_season_period)
    p <- do.call(rbind, periods[as.character(d$season[seasonal])])
    start[seasonal] <- p[, "start"]
    end[seasonal] <- p[, "end"]
    time[seasonal] <- p[, "mid"]
  }
  data.frame(start = d$year + start, end = d$year + end, time = d$year + time)
}

# Start, end and midpoint of a season, as fractions of its year, from its
# months. A season whose months form one run across the year end (12, 1, 2)
# puts its December in month 0, so its midpoint is mid-January; a season of
# separate months keeps its year. Which calendar year a wrapping season
# belongs to is an open question for #239; this helper may change with it.
.opal_season_period <- function(months) {
  months <- sort(unique(months))
  starts <- months[!(((months - 2L) %% 12L) + 1L) %in% months]
  if (length(starts) == 1L && starts > months[1]) {
    months[months >= starts] <- months[months >= starts] - 12L
  }
  c(start = (min(months) - 1) / 12, end = max(months) / 12, mid = mean(months - 0.5) / 12)
}

.opal_season_midpoint <- function(months) .opal_season_period(months)[["mid"]]

# Whole-year breaks (the middle year if the span holds none).
.opal_plot_whole_breaks <- function(limits) {
  b <- pretty(limits)
  whole <- b[b == round(b)]
  if (length(whole)) whole else round(mean(limits))
}

# The time axis of a plot: whole-year breaks; spans under three years are
# widened to whole years, so there are ticks at both ends.
.opal_plot_x <- function(times) {
  r <- range(times)
  limits <- if (diff(r) < 3) c(floor(r[1]), max(ceiling(r[2]), floor(r[1]) + 1))
  scale_x_continuous(breaks = .opal_plot_whole_breaks, limits = limits)
}

# Panel titles: the first line is wrapped, later lines are kept.
.opal_plot_wrap <- function(x, width = 25) {
  vapply(strsplit(x, "\n", fixed = TRUE), function(p) {
    paste(c(strwrap(p[1], width), p[-1]), collapse = "\n")
  }, character(1))
}

.opal_plot_labeller <- function(width = 25) as_labeller(function(x) .opal_plot_wrap(x, width))

.opal_plot_capital <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))

.opal_plot_empty <- function(type, why) {
  .opal_inform("plot_no_data", sprintf("plot(): no %s to plot%s.", type, why))
  ggplot() +
    annotate("text", x = 0, y = 0, label = paste0("No ", type, " to plot")) +
    labs(x = NULL, y = NULL) +
    theme_void()
}

.opal_plot_why <- function(data) if (data$filtered) " for the chosen fleets" else ""

# Named units for plots (#255): catch in a mass unit (t, kg, lb) is shown in
# tonnes, so those fleets stack in one panel; "weight", "numbers" and the
# count names keep their own panels.
.opal_plot_catch_units <- function(d) {
  named_mass <- !is.na(d$units) & d$units %in% .opal_unit_names("mass")
  for (u in setdiff(unique(d$units[named_mass]), "t")) {
    rows <- named_mass & d$units == u
    d$value[rows] <- .opal_unit_convert(d$value[rows], u, "t")
  }
  d$units[named_mass] <- "t"
  d
}

# Composition bin edges in one unit per type before pooling (#255): when
# `bin_units` is given, named lengths go to cm and named weights to kg;
# samples without a unit stay in the model's units and are not pooled with
# them. `size_units` is the label ("cm", "kg", "model units"), or NA when the
# table has no `bin_units` column (plots as before named units).
.opal_plot_bin_units <- function(d) {
  if (is.null(d$bin_units)) {
    d$size_units <- rep(NA_character_, nrow(d))
    return(d)
  }
  target <- ifelse(d$type == "length", "cm", "kg")
  named <- !is.na(d$bin_units)
  for (key in unique(paste(d$bin_units, target)[named])) {
    rows <- named & paste(d$bin_units, target) == key
    from <- d$bin_units[rows][1]
    to <- target[rows][1]
    d$bin_lower[rows] <- .opal_unit_convert(d$bin_lower[rows], from, to)
    d$bin_upper[rows] <- .opal_unit_convert(d$bin_upper[rows], from, to)
  }
  d$size_units <- ifelse(named, target, "model units")
  d
}

# " (cm)" for a label, "" when the table has no bin units.
.opal_plot_unit_suffix <- function(units) ifelse(is.na(units), "", paste0(" (", units, ")"))

# One row per sample of a composition table, with its total count and mean size.
.opal_plot_samples <- function(comps) {
  key <- c("fleet", "type", "year", "month", "season", "sex")
  sample <- .opal_comp_sample(comps)
  first <- !duplicated(sample)
  out <- comps[first, intersect(c(key, "start", "end", "time", "fleet_label", "size_units"),
                                names(comps)), drop = FALSE]
  out$total <- as.vector(tapply(comps$count, sample, sum))
  mid <- (comps$bin_lower + comps$bin_upper) / 2
  out$mean <- as.vector(tapply(mid * comps$count, sample, sum)) / out$total
  out
}

.opal_plot_availability <- function(data) {
  kinds <- c("Catch", "Index", "Length composition", "Weight composition")
  rows <- list()
  add <- function(d, kind, label, size) {
    if (!nrow(d)) return()
    rows[[length(rows) + 1L]] <<- data.frame(
      fleet_label = d$fleet_label, kind = kind, label = label, start = d$start, end = d$end,
      time = d$time, size = size, stringsAsFactors = FALSE)
  }
  catch <- data$catch[data$catch$value > 0, , drop = FALSE]
  add(catch, "Catch", "Catch", catch$value)
  add(data$indices, "Index", paste("Index:", data$indices$index), NA_real_)
  if (nrow(data$compositions)) {
    samples <- .opal_plot_samples(data$compositions)
    # Sexes of one time are one observation of the fleet.
    key <- paste(samples$fleet, samples$type, samples$start, samples$end, sep = "\r")
    total <- tapply(samples$total, key, sum)
    samples <- samples[!duplicated(key), ]
    samples$total <- as.vector(total[key[!duplicated(key)]])
    for (type in c("length", "weight")) {
      d <- samples[samples$type == type, , drop = FALSE]
      kind <- paste(.opal_plot_capital(type), "composition")
      add(d, kind, kind, d$total)
    }
  }
  if (!length(rows)) return(.opal_plot_empty("observations", .opal_plot_why(data)))
  d <- do.call(rbind, rows)
  d$row <- paste(d$fleet_label, d$label, sep = " | ")
  order_row <- unique(d[order(as.integer(d$fleet_label), match(d$kind, kinds), d$label),
                        "row"])
  d$row <- factor(d$row, levels = rev(order_row))
  top <- tapply(d$size, d$row, max)[as.character(d$row)]
  # Index observations have no size: a mid-size bubble, so gaps show.
  d$size <- ifelse(is.na(d$size), 0.4, d$size / top)
  d$kind <- droplevels(factor(d$kind, levels = kinds))
  ggplot(d, aes(x = .data$time, y = .data$row, colour = .data$kind, size = .data$size)) +
    geom_point(alpha = 0.6) +
    scale_size(range = c(0.8, 4), limits = c(0, 1), guide = "none") +
    .opal_scale_colour(nlevels(d$kind)) +
    .opal_plot_x(d$time) +
    .opal_theme() +
    labs(x = "Year", y = NULL, colour = NULL,
         caption = "Bubble area is relative to the largest observation in the row.")
}

.opal_plot_catch <- function(data) {
  d <- data$catch
  # A zero row and a missing row both mean no catch.
  d <- d[d$value > 0, , drop = FALSE]
  if (!nrow(d)) return(.opal_plot_empty("catch", .opal_plot_why(data)))
  sub_year <- any(!is.na(d$month) | !is.na(d$season))
  d$fleet_label <- droplevels(d$fleet_label)
  d <- .opal_plot_catch_units(d)
  d$panel <- paste0("Catch (", d$units, ")")
  key <- paste(d$fleet_label, d$year, d$panel, sep = "\r")
  first <- !duplicated(key)
  total <- tapply(d$value, factor(key, unique(key)), sum)
  bars <- d[first, c("fleet_label", "year", "panel"), drop = FALSE]
  bars$value <- as.vector(total)
  ggplot(bars, aes(x = .data$year, y = .data$value, fill = .data$fleet_label)) +
    geom_col(width = 0.9) +
    .opal_scale_fill(nlevels(bars$fleet_label)) +
    scale_x_continuous(breaks = .opal_plot_whole_breaks) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    .opal_theme() +
    labs(x = "Year", y = NULL, fill = NULL,
         caption = if (sub_year) "Catch within a year (months, seasons) is summed to the year.")
}

.opal_plot_indices <- function(data) {
  d <- data$indices
  if (!nrow(d)) return(.opal_plot_empty("indices", .opal_plot_why(data)))
  d$panel <- paste0(d$index, "\n", d$fleet_label, ", ", d$units)
  # Panels by fleet, then in order of first appearance of the series.
  o <- order(as.integer(d$fleet_label), match(d$index, unique(d$index)))
  d$panel <- factor(d$panel, levels = unique(d$panel[o]))
  d$lower <- exp(log(d$value) - 1.96 * d$sd_log)
  d$upper <- exp(log(d$value) + 1.96 * d$sd_log)
  ggplot(d, aes(x = .data$time, y = .data$value)) +
    geom_pointrange(aes(ymin = .data$lower, ymax = .data$upper)) +
    .opal_plot_x(d$time) +
    expand_limits(y = 0) +
    facet_wrap(vars(.data$panel), scales = "free_y", labeller = .opal_plot_labeller()) +
    .opal_theme() +
    labs(x = "Year", y = "Index value",
         caption = "Intervals are 1.96 standard deviations of the log value either side.")
}

.opal_plot_compositions <- function(data) {
  d <- data$compositions
  if (!nrow(d)) return(.opal_plot_empty("compositions", .opal_plot_why(data)))
  d <- .opal_plot_bin_units(d)
  d$sex <- ifelse(is.na(d$sex), "combined", d$sex)
  group <- paste(d$fleet, d$type, d$sex, d$size_units, sep = "\r")
  sample <- .opal_comp_sample(d)
  cells <- lapply(split(seq_len(nrow(d)), match(group, unique(group))), function(i) {
    g <- d[i, , drop = FALSE]
    # Edges equal within a tolerance of the smallest bin width are one edge.
    tol <- 1e-3 * min(g$bin_upper - g$bin_lower)
    lower <- round(g$bin_lower / tol) * tol
    upper <- round(g$bin_upper / tol) * tol
    edges <- sort(unique(c(lower, upper)))
    first <- match(lower, edges)
    n_cell <- match(upper, edges) - first
    cell <- sequence(n_cell, from = first)
    width <- diff(edges)
    share <- rep(g$count / (upper - lower), n_cell) * width[cell]
    pooled <- as.vector(tapply(share, factor(cell, seq_along(width)), sum, default = 0))
    pooled[is.na(pooled)] <- 0
    data.frame(xmin = edges[-length(edges)], xmax = edges[-1],
               density = pooled / sum(pooled) / width,
               fleet_label = g$fleet_label[1], type = g$type[1], sex = g$sex[1],
               size_units = g$size_units[1], samples = length(unique(sample[i])))
  })
  n_bins <- max(vapply(cells, nrow, integer(1)))
  cells <- do.call(rbind, cells)
  # Panels by fleet, then length before weight, named units before the
  # model's units, then sex.
  cells <- cells[order(as.integer(cells$fleet_label), match(cells$type, c("length", "weight")),
                       match(cells$size_units, c("cm", "kg", "model units")),
                       match(cells$sex, c("female", "male", "combined"))), , drop = FALSE]
  cells$panel <- sprintf("%s\n%s%s%s, %d %s", cells$fleet_label, .opal_plot_capital(cells$type),
                         .opal_plot_unit_suffix(cells$size_units),
                         ifelse(cells$sex == "combined", "", paste0(" (", cells$sex, ")")),
                         cells$samples, ifelse(cells$samples == 1L, "sample", "samples"))
  cells$panel <- factor(cells$panel, levels = unique(cells$panel))
  types <- unique(paste0(.opal_plot_capital(cells$type), .opal_plot_unit_suffix(cells$size_units)))
  xlab <- if (length(types) == 1L) types else if (length(unique(cells$type)) == 1L)
    paste(.opal_plot_capital(cells$type[1]), "(see panel)") else "Length or weight (see panel)"
  ggplot(cells, aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = .data$density,
                    fill = .data$sex)) +
    # Fine bins keep their colour: borders only when the bins are few.
    geom_rect(colour = if (n_bins <= 25L) "gray30" else NA, linewidth = 0.2) +
    .opal_scale_fill(length(unique(cells$sex))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(vars(.data$panel), scales = "free", labeller = .opal_plot_labeller()) +
    .opal_theme() +
    labs(x = xlab, y = "Proportion per unit of size", fill = NULL) +
    theme(legend.position = if (length(unique(cells$sex)) > 1L) "right" else "none")
}

.opal_plot_mean_size <- function(data) {
  d <- data$compositions
  if (!nrow(d)) return(.opal_plot_empty("compositions", .opal_plot_why(data)))
  s <- .opal_plot_samples(.opal_plot_bin_units(d))
  s$fleet_label <- droplevels(s$fleet_label)
  s$panel <- paste0("Mean ", s$type, .opal_plot_unit_suffix(s$size_units),
                    ifelse(is.na(s$sex), "", paste0(" (", s$sex, ")")))
  ggplot(s, aes(x = .data$time, y = .data$mean, colour = .data$fleet_label)) +
    geom_point(alpha = 0.7) +
    .opal_scale_colour(nlevels(s$fleet_label)) +
    .opal_plot_x(s$time) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    .opal_theme() +
    labs(x = "Year", y = NULL, colour = NULL)
}
