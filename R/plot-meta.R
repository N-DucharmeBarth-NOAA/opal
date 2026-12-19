# Plot metadata of a configured model (#342) -------------------------------------------
#
# `opal_obj(opal_setup(cfg))` keeps a small record under
# `x$configuration$setup`, built from the configuration itself: raw scalars
# and short vectors only (start year, dt, year_start_month, the seasons as two
# vectors, the fleet ids and labels, the index names of the engine's indices,
# and the count and mass units). No table is stored and nothing enters the
# object's identity. The plot functions derive the calendar and the labels
# from it when they draw (`.opal_plot_meta()`); an object without it (a 0.2.0
# object, a legacy fit, a data list) plots as before.

.opal_plot_tables <- function(cfg) {
  # The engine's indices are the configuration's indices, split by catchability
  # version in the order .opal_adapter_context() uses (a recorded order from an
  # import first). The split is looked up only for an index with more than one
  # catchability version in the version map.
  indices <- unique(as.character(cfg$data$indices$index))
  recorded <- cfg$legacy$columns$index_order
  if (!is.null(recorded) && all(indices %in% recorded)) indices <- recorded[recorded %in% indices]
  # With one catchability version in all, no index can split (the common case,
  # and the cheap one: the version map is not read).
  n_version <- rep(1L, length(indices))
  if (sum(cfg$versions$quantity == "catchability") > 1L) {
    vm <- cfg$version_map
    q <- which(vm$quantity == "catchability")
    target <- vm$target[q]
    version <- vm$version[q]
    for (k in seq_along(indices)) {
      if (length(unique(version[target %in% indices[k]])) > 1L) {
        n_version[k] <- length(unique(.opal_version_lookup(cfg, "catchability", indices[k])$version))
      }
    }
  }
  seasons <- cfg$data$seasons
  fleets <- as.character(cfg$data$fleets$fleet)
  list(first_year = .opal_setting(cfg, "first_year"), dt = .opal_setting(cfg, "dt"),
       year_start_month = .opal_setting(cfg, "year_start_month"),
       seasons = if (is.null(seasons)) NULL else list(season = seasons$season, month = seasons$month),
       fleets = fleets, fleet_labels = .opal_plot_fleet_labels(cfg$data$fleets, fleets),
       index_names = rep(indices, n_version),
       count_units = .opal_setting(cfg, "count_units"), mass_units = .opal_setting(cfg, "mass_units"),
       # What names a fit's selectivity elements (CONFIG-SPEC 5.12a, "Fit outputs"): each
       # fleet's active selectivity version and the length units. The forms, the bases and
       # the grids are in the engine's data.
       sel_versions = .opal_sel_active_versions(cfg),
       length_units = .opal_setting(cfg, "length_units"))
}

# The active selectivity version of each fleet (the one whose form is not "none"), in the
# fleets' order; NULL when a fleet has none or several (setup rejects those).
.opal_sel_active_versions <- function(cfg) {
  fleets <- as.character(cfg$data$fleets$fleet)
  v <- cfg$versions
  vm <- cfg$version_map
  # This assumes the maps the verbs write (a fleet's rows all name its version, or a fill row
  # with step rows of the same version); a hand-built map whose step rows override a fill row
  # of another version gives NULL here (engine labels), not a wrong label.
  # Straight from the version map (opal_setup() has already required one version per fleet and
  # component); .opal_version_lookup() would expand every step and cost memory per fleet.
  pick <- function(q) {
    m <- vm$quantity == q
    u <- split(as.character(vm$version[m]), as.character(vm$target[m]))
    vapply(fleets, function(f) {
      x <- unique(u[[f]])
      if (length(x) == 1L) x else NA_character_
    }, character(1), USE.NAMES = FALSE)
  }
  vl <- pick("selectivity_length")
  va <- pick("selectivity_age")
  fl <- v$form[v$quantity == "selectivity_length"][match(vl, v$version[v$quantity == "selectivity_length"])]
  out <- ifelse(!is.na(fl) & fl == "none", va, vl)
  if (anyNA(out)) NULL else out
}

# The fleets' display names: the fleets table's `label` where set, else the id.
# Labels that are not unique fall back to the ids, so strips stay distinct.
.opal_plot_fleet_labels <- function(fleets, ids) {
  label <- as.character(fleets$label[match(ids, fleets$fleet)])
  label[is.na(label) | !nzchar(label)] <- as.character(ids)[is.na(label) | !nzchar(label)]
  if (anyDuplicated(label)) label <- as.character(ids)
  label
}

# Label of each step of the year. A step covers the months from its start for
# `dt` of a year; it takes the name of a season only when all its months fall in
# that one season (a step of two quarters, or one that straddles a season
# boundary, is labelled by its months).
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
      s <- unique(seasons$season[match(m, seasons$month)])
      if (length(s) == 1L && !is.na(s)) season <- paste("Season", s)
    }
    if (is.null(season)) months else paste0(season, " (", months, ")")
  }, character(1))
}

# The metadata a plot needs, or NULL for an object that has none.
.opal_plot_meta <- function(x) {
  if (!inherits(x, "opal_obj")) return(NULL)
  s <- x$configuration$setup
  if (is.null(s)) return(NULL)
  n_step <- x$data$n_year
  if (is.null(n_step) || !length(n_step)) return(NULL)
  per_year <- as.integer(round(1 / s$dt))
  cal <- .opal_calendar(s$first_year, s$first_year + ceiling(n_step / per_year) - 1L, s$dt,
                        s$year_start_month)
  cal <- as.data.frame(cal[c("step", "year", "step_in_year", "t_start", "dt")])
  seasons <- if (is.null(s$seasons)) NULL else as.data.frame(s$seasons)
  names <- as.character(s$index_names)
  list(calendar = cal, dt = s$dt, per_year = per_year, year_start_month = s$year_start_month,
       slots = .opal_plot_slot_labels(cal, seasons), fleets = s$fleets,
       fleet_labels = s$fleet_labels, index_names = names,
       count_units = s$count_units, mass_units = s$mass_units,
       count_factor = .opal_unit_factor(s$count_units, "count"))
}

# Calendar time of the engine's steps; `n` is the number of values asked for
# (n_step + 1 for states at step starts, whose last value is the end of the
# final step).
.opal_plot_time <- function(meta, n = nrow(meta$calendar)) {
  t <- meta$calendar$t_start
  if (n > length(t)) t <- c(t, utils::tail(t, 1L) + meta$dt)
  t[seq_len(n)]
}
