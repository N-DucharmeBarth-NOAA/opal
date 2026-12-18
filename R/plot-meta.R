# Plot metadata of a configured model (#342) -------------------------------------------
#
# `opal_obj(opal_setup(cfg))` keeps the tables that name the engine's integer
# time steps, fleets and indices under `x$configuration$setup`: the calendar
# (step, year, step_in_year, t_start, dt), the seasons table, the fleet names
# and the engine's index map. Nothing else about the configuration is stored
# on the object, and nothing here enters its identity. The plot functions
# derive their time axis, seasons and labels from it; an object without it
# (a 0.2.0 object, a legacy fit, a data list) plots as before.

.opal_setup_plot_tables <- function(setup) {
  cfg <- setup$config
  ctx <- .opal_adapter_context(cfg)
  split <- ctx$index_split
  n_of <- table(split$index)
  label <- ifelse(n_of[split$index] > 1L, paste0(split$index, " (", split$version, ")"),
                  split$index)
  list(calendar = as.data.frame(cfg$calendar[c("step", "year", "step_in_year", "t_start", "dt")]),
       seasons = if (is.null(cfg$data$seasons)) NULL else as.data.frame(cfg$data$seasons),
       fleets = as.character(ctx$fleets),
       fleet_labels = .opal_plot_fleet_labels(cfg$data$fleets, ctx$fleets),
       indices = data.frame(index = split$index, version = split$version,
                            label = as.character(label), stringsAsFactors = FALSE))
}

# The fleets' display names: the fleets table's `label` where set, else the id.
# Labels that are not unique fall back to the ids, so strips stay distinct.
.opal_plot_fleet_labels <- function(fleets, ids) {
  label <- as.character(fleets$label[match(ids, fleets$fleet)])
  label[is.na(label) | !nzchar(label)] <- as.character(ids)[is.na(label) | !nzchar(label)]
  if (anyDuplicated(label)) label <- as.character(ids)
  label
}

# Season label of each step of the year: the months the step starts in, with
# the season of the configuration's seasons table when it has one.
.opal_plot_slot_labels <- function(calendar, seasons) {
  per_year <- max(calendar$step_in_year)
  first <- calendar[!duplicated(calendar$step_in_year), , drop = FALSE]
  first <- first[order(first$step_in_year), , drop = FALSE]
  month <- as.integer(round((first$t_start - floor(first$t_start + 1e-9)) * 12)) %% 12L + 1L
  span <- as.integer(round(first$dt * 12))
  vapply(seq_len(per_year), function(k) {
    m <- (month[k] - 1L + seq_len(max(span[k], 1L)) - 1L) %% 12L + 1L
    months <- if (length(m) == 1L) month.abb[m] else paste(month.abb[m[1]], month.abb[m[length(m)]],
                                                          sep = "-")
    season <- NULL
    if (!is.null(seasons)) {
      s <- seasons$season[match(month[k], seasons$month)]
      if (!is.na(s)) season <- paste("Season", s)
    }
    if (is.null(season)) months else paste0(season, " (", months, ")")
  }, character(1))
}

# The metadata a plot needs, or NULL for an object that has none.
.opal_plot_meta <- function(x) {
  if (!inherits(x, "opal_obj")) return(NULL)
  s <- x$configuration$setup
  if (is.null(s) || is.null(s$calendar) || !nrow(s$calendar)) return(NULL)
  cal <- s$calendar
  list(calendar = cal, dt = cal$dt[1], per_year = max(cal$step_in_year),
       slots = .opal_plot_slot_labels(cal, s$seasons), fleets = s$fleets,
       fleet_labels = if (is.null(s$fleet_labels)) s$fleets else s$fleet_labels,
       indices = s$indices)
}

# Calendar time of the engine's steps; `n` is the number of values asked for
# (n_step + 1 for states at step starts, whose last value is the end of the
# final step).
.opal_plot_time <- function(meta, n = nrow(meta$calendar)) {
  t <- meta$calendar$t_start
  if (n > length(t)) t <- c(t, utils::tail(t, 1L) + meta$dt)
  t[seq_len(n)]
}
