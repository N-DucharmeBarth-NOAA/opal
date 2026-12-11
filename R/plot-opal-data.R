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
#' Observations are placed at the middle of their month; a season is placed at
#' the midpoint of its months (from `x$seasons`) and an annual row
#' at mid-year.
#'
#' The plot types are:
#'
#' * `"availability"` (default): one row per fleet and kind of data (catch,
#'   each index series, length compositions, weight compositions), with a
#'   point at the time of each observation. Point area is the catch, or the
#'   total count of the composition sample, relative to the largest in the
#'   same row, so rows in different units are not compared; index points are
#'   all the same size.
#' * `"catch"`: catch by fleet over time, one panel per unit (weight or
#'   numbers).
#' * `"indices"`: each index series over time, one panel per series, with an
#'   interval of 1.96 standard deviations of the log value (`sd_log`) on
#'   either side of the value.
#' * `"compositions"`: the compositions of each fleet, type and sex, pooled
#'   over time (counts added over samples, each sample's counts spread evenly
#'   within its bins over the union of the samples' bin edges). Bars are drawn
#'   at the bins' own edges, and their height is the proportion per unit of
#'   size, so bins of different widths are not misread.
#' * `"mean_size"`: the mean length or weight of each composition sample over
#'   time, by fleet, using bin midpoints. Panels are by type and, where the
#'   data have sexes, by sex.
#'
#' A type with no data (an empty table, or none for the chosen fleets) gives a
#' message (`opal_plot_no_data`) and an empty plot with a note.
#'
#' @param x An [opal_data()] object.
#' @param type What to plot: `"availability"` (default), `"catch"`,
#'   `"indices"`, `"compositions"` or `"mean_size"`.
#' @param fleets Names of the fleets to plot (the `fleet` column of
#'   `x$fleets`), or `NULL` for all. Plots are labelled with `x$fleets$label`.
#' @param ... Unused.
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
plot.opal_data <- function(x, type = .opal_plot_types, fleets = NULL, ...) {
  if (identical(type, .opal_plot_types)) type <- type[1]
  if (!is.character(type) || length(type) != 1L || !(type %in% .opal_plot_types)) {
    .opal_abort("plot_type", sprintf(
      "plot(): type must be one of %s.", .opal_enumerate(.opal_plot_types, quote = TRUE)))
  }
  data <- .opal_plot_data(x, fleets)
  switch(type,
         availability = .opal_plot_availability(data),
         catch = .opal_plot_catch(data),
         indices = .opal_plot_indices(data),
         compositions = .opal_plot_compositions(data),
         mean_size = .opal_plot_mean_size(data))
}

# Selected fleets, labelled, with each table's observations placed in time.
.opal_plot_data <- function(x, fleets) {
  table <- x$fleets
  if (!is.null(fleets)) {
    fleets <- as.character(fleets)
    unknown <- setdiff(fleets, table$fleet)
    if (length(unknown)) {
      .opal_abort("plot_unknown_fleet", sprintf(
        "plot(): fleet %s is not in the fleets table (fleets: %s).",
        .opal_enumerate(unknown, quote = TRUE), .opal_enumerate(table$fleet, quote = TRUE)))
    }
    table <- table[table$fleet %in% fleets, , drop = FALSE]
  }
  labels <- table$label
  labels[is.na(labels)] <- table$fleet[is.na(labels)]
  twice <- labels %in% labels[duplicated(labels)]
  labels[twice] <- paste0(labels[twice], " (", table$fleet[twice], ")")
  prepare <- function(d) {
    d <- d[d$fleet %in% table$fleet, , drop = FALSE]
    d$time <- .opal_plot_time(d, x$seasons)
    d$fleet_label <- factor(labels[match(d$fleet, table$fleet)], levels = labels)
    d
  }
  list(fleets = table, labels = labels, catch = prepare(x$catch),
       indices = prepare(x$indices), compositions = prepare(x$compositions))
}

# Calendar time of each row: the year plus the middle of its month, the mean
# of the middles of its season's months, or one half for an annual row.
.opal_plot_time <- function(d, seasons) {
  fraction <- rep(0.5, nrow(d))
  monthly <- !is.na(d$month)
  fraction[monthly] <- (d$month[monthly] - 0.5) / 12
  seasonal <- !monthly & !is.na(d$season)
  if (any(seasonal)) {
    middle <- tapply(seasons$month, seasons$season, .opal_season_midpoint)
    fraction[seasonal] <- as.numeric(middle[as.character(d$season[seasonal])])
  }
  d$year + fraction
}

# Midpoint of a season, as a fraction of its year, from its months. A season
# that wraps the year end (12, 1, 2) puts its December in month 0 of the same
# row's year, so its midpoint is mid-January. Which calendar year such rows
# belong to is an open question for #239; this helper may change with it.
.opal_season_midpoint <- function(months) {
  months <- sort(unique(months))
  if (length(months) > 1L && diff(range(months)) + 1L > length(months)) {
    start <- months[!((months - 2L) %% 12L + 1L) %in% months]
    months[months >= start[1]] <- months[months >= start[1]] - 12L
  }
  mean(months - 0.5) / 12
}

.opal_plot_empty <- function(type, why) {
  .opal_inform("plot_no_data", sprintf("plot(): no %s to plot%s.", type, why))
  ggplot() +
    annotate("text", x = 0, y = 0, label = paste0("No ", type, " to plot")) +
    labs(x = NULL, y = NULL) +
    theme_void()
}

.opal_plot_why <- function(data) {
  if (nrow(data$fleets)) "" else " for the chosen fleets"
}

# One row per time of a composition table's samples (sexes added together).
.opal_plot_samples <- function(comps) {
  key <- c("fleet", "type", "year", "month", "season", "sex")
  sample <- .opal_comp_sample(comps)
  first <- !duplicated(sample)
  out <- comps[first, c(key, "time", "fleet_label"), drop = FALSE]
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
      fleet_label = d$fleet_label, kind = kind, label = label, time = d$time,
      size = size, stringsAsFactors = FALSE)
  }
  add(data$catch, "Catch", "Catch", data$catch$value)
  add(data$indices, "Index", paste("Index:", data$indices$index), 1)
  if (nrow(data$compositions)) {
    samples <- .opal_plot_samples(data$compositions)
    # Sexes of one time are one observation of the fleet.
    key <- paste(samples$fleet, samples$type, samples$time, sep = "\r")
    total <- tapply(samples$total, key, sum)
    samples <- samples[!duplicated(key), ]
    samples$total <- as.vector(total[key[!duplicated(key)]])
    for (type in c("length", "weight")) {
      d <- samples[samples$type == type, , drop = FALSE]
      kind <- paste(paste0(toupper(substr(type, 1, 1)), substr(type, 2, nchar(type))), "composition")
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
  d$size <- ifelse(top > 0, d$size / top, 1)
  d$kind <- factor(d$kind, levels = kinds)
  ggplot(d, aes(x = .data$time, y = .data$row, colour = .data$kind, size = .data$size)) +
    geom_point(alpha = 0.7) +
    scale_size_area(max_size = 4, limits = c(0, 1), guide = "none") +
    scale_colour_discrete(drop = TRUE) +
    scale_x_continuous(breaks = pretty_breaks()) +
    labs(x = "Year", y = NULL, colour = NULL,
         caption = "Point area is relative to the largest observation in the row.")
}

.opal_plot_catch <- function(data) {
  d <- data$catch
  if (!nrow(d)) return(.opal_plot_empty("catch", .opal_plot_why(data)))
  d$panel <- paste0("Catch (", d$units, ")")
  ggplot(d, aes(x = .data$time, y = .data$value, colour = .data$fleet_label)) +
    geom_line() +
    geom_point() +
    scale_x_continuous(breaks = pretty_breaks()) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    labs(x = "Year", y = "Catch", colour = NULL)
}

.opal_plot_indices <- function(data) {
  d <- data$indices
  if (!nrow(d)) return(.opal_plot_empty("indices", .opal_plot_why(data)))
  d$panel <- paste0(d$index, " (", d$fleet_label, ", ", d$units, ")")
  d$lower <- exp(log(d$value) - 1.96 * d$sd_log)
  d$upper <- exp(log(d$value) + 1.96 * d$sd_log)
  ggplot(d, aes(x = .data$time, y = .data$value)) +
    geom_pointrange(aes(ymin = .data$lower, ymax = .data$upper)) +
    scale_x_continuous(breaks = pretty_breaks()) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    labs(x = "Year", y = "Index value (with 1.96 sd of the log)")
}

# Panel titles: "fleet: type" or "fleet: type (sex)".
.opal_plot_panel <- function(d) {
  paste0(d$fleet_label, ": ", d$type, ifelse(is.na(d$sex), "", paste0(" (", d$sex, ")")))
}

.opal_plot_compositions <- function(data) {
  d <- data$compositions
  if (!nrow(d)) return(.opal_plot_empty("compositions", .opal_plot_why(data)))
  d$sex <- ifelse(is.na(d$sex), "combined", d$sex)
  group <- paste(d$fleet, d$type, d$sex, sep = "\r")
  sample <- .opal_comp_sample(d)
  cells <- lapply(split(seq_len(nrow(d)), match(group, unique(group))), function(i) {
    g <- d[i, , drop = FALSE]
    lower <- signif(g$bin_lower, 10)
    upper <- signif(g$bin_upper, 10)
    edges <- sort(unique(c(lower, upper)))
    first <- match(lower, edges)
    n_cell <- match(upper, edges) - first
    cell <- sequence(n_cell, from = first)
    width <- diff(edges)
    share <- rep(g$count / (upper - lower), n_cell) * width[cell]
    pooled <- as.vector(tapply(share, factor(cell, seq_along(width)), sum, default = 0))
    pooled[is.na(pooled)] <- 0
    out <- data.frame(xmin = edges[-length(edges)], xmax = edges[-1],
                      density = pooled / sum(pooled) / width,
                      fleet_label = g$fleet_label[1], type = g$type[1], sex = g$sex[1],
                      samples = length(unique(sample[i])))
    out
  })
  cells <- do.call(rbind, cells)
  cells$sex <- ifelse(cells$sex == "combined", NA_character_, cells$sex)
  cells$panel <- .opal_plot_panel(cells)
  cells$panel <- sprintf("%s, %d %s", cells$panel, cells$samples,
                         ifelse(cells$samples == 1L, "sample", "samples"))
  cells$panel <- factor(cells$panel, levels = unique(cells$panel))
  cells$sex <- ifelse(is.na(cells$sex), "combined", cells$sex)
  ggplot(cells, aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = .data$density,
                    fill = .data$sex)) +
    geom_rect(colour = "grey30", linewidth = 0.2) +
    facet_wrap(vars(.data$panel), scales = "free") +
    labs(x = "Size (length or weight, as in the data)", y = "Proportion per unit of size",
         fill = NULL) +
    theme(legend.position = if (length(unique(cells$sex)) > 1L) "right" else "none")
}

.opal_plot_mean_size <- function(data) {
  d <- data$compositions
  if (!nrow(d)) return(.opal_plot_empty("compositions", .opal_plot_why(data)))
  s <- .opal_plot_samples(d)
  s$panel <- paste0("Mean ", s$type, ifelse(is.na(s$sex), "", paste0(" (", s$sex, ")")))
  ggplot(s, aes(x = .data$time, y = .data$mean, colour = .data$fleet_label)) +
    geom_point() +
    scale_x_continuous(breaks = pretty_breaks()) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    labs(x = "Year", y = "Mean size per sample", colour = NULL)
}
