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
#'   tile over the period of each observation. The shade is the square root
#'   of the catch, or of the total count of the composition sample, relative
#'   to the largest in the same row (so rows in different units are not
#'   compared, and small observations stay visible); index tiles are all
#'   the same shade. Rows with zero catch are left out, as zero catch and no
#'   row both mean no catch.
#' * `"catch"`: catch by fleet over time, one panel per unit (weight or
#'   numbers). Lines join consecutive periods of one time resolution only:
#'   they break where a period has no row and between annual, seasonal and
#'   monthly rows.
#' * `"indices"`: each index series over time, one panel per series, with an
#'   interval of 1.96 standard deviations of the log value (`sd_log`) on
#'   either side of the value.
#' * `"compositions"`: the compositions of each fleet, type and sex, pooled
#'   over time (counts added over samples, each sample's counts spread evenly
#'   within its bins over the union of the samples' bin edges, so samples are
#'   weighted by their total count). Bars are drawn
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
#'   `"indices"`, `"compositions"` or `"mean_size"`. The name must be given in
#'   full (no partial matching).
#' @param fleets Names of the fleets to plot (the `fleet` column of
#'   `x$fleets`), or `NULL` for all. Plots are labelled with `x$fleets$label`.
#' @param ... Unused; an argument given here is an error (for example a
#'   misspelt `fleets`).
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
  rlang::check_dots_empty()
  if (identical(type, .opal_plot_types)) type <- type[1]
  if (!is.character(type) || length(type) != 1L || !(type %in% .opal_plot_types)) {
    n <- length(.opal_plot_types)
    .opal_abort("plot_type", sprintf(
      "plot(): type must be one of %s, or %s.",
      paste0("'", .opal_plot_types[-n], "'", collapse = ", "), paste0("'", .opal_plot_types[n], "'")))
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
    d <- cbind(d, .opal_plot_period(d, x$seasons))
    d$fleet_label <- factor(labels[match(d$fleet, table$fleet)], levels = labels)
    d
  }
  list(fleets = table, labels = labels, catch = prepare(x$catch),
       indices = prepare(x$indices), compositions = prepare(x$compositions))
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

# Whole-year breaks for spans over two years, pretty breaks otherwise.
.opal_plot_year_breaks <- function(limits) {
  b <- pretty(limits)
  if (diff(limits) > 2) b[b == round(b)] else b
}

# Panel titles: the first line is wrapped, later lines are kept.
.opal_plot_labeller <- function(width = 25) {
  as_labeller(function(x) {
    vapply(strsplit(x, "\n", fixed = TRUE), function(p) {
      paste(c(strwrap(p[1], width), p[-1]), collapse = "\n")
    }, character(1))
  })
}

.opal_plot_capital <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))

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

# One row per sample of a composition table, with its total count and mean size.
.opal_plot_samples <- function(comps) {
  key <- c("fleet", "type", "year", "month", "season", "sex")
  sample <- .opal_comp_sample(comps)
  first <- !duplicated(sample)
  out <- comps[first, c(key, "start", "end", "time", "fleet_label"), drop = FALSE]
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
  relative <- ifelse(is.na(d$size), 1, d$size / top)
  d$size <- relative
  d$shade <- 0.2 + 0.8 * sqrt(relative)
  d$width <- d$end - d$start
  d$kind <- factor(d$kind, levels = kinds)
  ggplot(d, aes(x = (.data$start + .data$end) / 2, y = .data$row, fill = .data$kind,
                alpha = .data$shade)) +
    geom_tile(aes(width = .data$width), height = 0.8) +
    scale_alpha_identity() +
    scale_x_continuous(breaks = .opal_plot_year_breaks) +
    labs(x = "Year", y = NULL, fill = NULL,
         caption = "Shade is the square root of the size relative to the largest observation in the row.")
}

# Break each fleet's catch into runs of consecutive periods of one time
# resolution: no line across a missing period or a change of resolution.
.opal_plot_runs <- function(d) {
  d$resolution <- factor(.opal_time_kind(d), c("monthly", "seasonal", "annual"))
  d <- d[order(d$fleet_label, d$resolution, d$start), , drop = FALSE]
  n <- nrow(d)
  same <- d$fleet_label[-1] == d$fleet_label[-n] & d$resolution[-1] == d$resolution[-n] &
    d$start[-1] - d$end[-n] < 1e-9
  d$run <- cumsum(c(TRUE, !same))
  d
}

.opal_plot_catch <- function(data) {
  d <- data$catch
  if (!nrow(d)) return(.opal_plot_empty("catch", .opal_plot_why(data)))
  d <- .opal_plot_runs(d)
  d$panel <- paste0("Catch (", d$units, ")")
  p <- ggplot(d, aes(x = .data$time, y = .data$value, colour = .data$fleet_label,
                     group = .data$run)) +
    geom_line() +
    scale_x_continuous(breaks = .opal_plot_year_breaks) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    labs(x = "Year", y = NULL, colour = NULL)
  if (nlevels(droplevels(d$resolution)) > 1L) {
    p + geom_point(aes(shape = .data$resolution)) + labs(shape = NULL)
  } else p + geom_point()
}

.opal_plot_indices <- function(data) {
  d <- data$indices
  if (!nrow(d)) return(.opal_plot_empty("indices", .opal_plot_why(data)))
  d$panel <- paste0(d$index, "\n", d$fleet_label, ", ", d$units)
  d$lower <- exp(log(d$value) - 1.96 * d$sd_log)
  d$upper <- exp(log(d$value) + 1.96 * d$sd_log)
  ggplot(d, aes(x = .data$time, y = .data$value)) +
    geom_pointrange(aes(ymin = .data$lower, ymax = .data$upper)) +
    scale_x_continuous(breaks = .opal_plot_year_breaks) +
    facet_wrap(vars(.data$panel), scales = "free_y", labeller = .opal_plot_labeller()) +
    labs(x = "Year", y = "Index value",
         caption = "Intervals are 1.96 standard deviations of the log value either side.")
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
    data.frame(xmin = edges[-length(edges)], xmax = edges[-1],
               density = pooled / sum(pooled) / width,
               fleet_label = g$fleet_label[1], type = g$type[1], sex = g$sex[1],
               samples = length(unique(sample[i])))
  })
  cells <- do.call(rbind, cells)
  cells$panel <- sprintf("%s\n%s%s, %d %s", cells$fleet_label, .opal_plot_capital(cells$type),
                         ifelse(cells$sex == "combined", "", paste0(" (", cells$sex, ")")),
                         cells$samples, ifelse(cells$samples == 1L, "sample", "samples"))
  cells$panel <- factor(cells$panel, levels = unique(cells$panel))
  ggplot(cells, aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0, ymax = .data$density,
                    fill = .data$sex)) +
    geom_rect(colour = "grey30", linewidth = 0.2) +
    facet_wrap(vars(.data$panel), scales = "free", labeller = .opal_plot_labeller()) +
    labs(x = NULL, y = "Proportion per unit of size", fill = NULL) +
    theme(legend.position = if (length(unique(cells$sex)) > 1L) "right" else "none")
}

.opal_plot_mean_size <- function(data) {
  d <- data$compositions
  if (!nrow(d)) return(.opal_plot_empty("compositions", .opal_plot_why(data)))
  s <- .opal_plot_samples(d)
  s$panel <- paste0("Mean ", s$type, ifelse(is.na(s$sex), "", paste0(" (", s$sex, ")")))
  ggplot(s, aes(x = .data$time, y = .data$mean, colour = .data$fleet_label)) +
    geom_point() +
    scale_x_continuous(breaks = .opal_plot_year_breaks) +
    facet_wrap(vars(.data$panel), scales = "free_y") +
    labs(x = "Year", y = NULL, colour = NULL)
}
