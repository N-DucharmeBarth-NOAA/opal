# Legacy preset, import and adapter (#242) -------------------------------------------
#
# dev/CONFIG-SPEC.md section 8. opal_from_legacy() turns an opal 0.2.0 model
# (data list, parameter list, map, bounds, random effects, phases) into an
# opal_config with the legacy preset; .opal_adapter() turns a configuration
# back into the 0.2.0 lists that opal_obj() takes. The adapter is internal
# and temporary: stage 1b's engine reads the tables directly and the adapter
# is removed with it. init_from() writes fitted estimates into the
# parameters table.
#
# The legacy record (cfg$legacy, section 8.4) holds what the tables do not:
# the lists' layout (names, order, storage modes, attributes), the map's
# factor levels, engine-unused columns, and hash-guarded copies of the
# engine-scale values and the derived composition fields, so the round trip
# is bit-exact. Every engine-read entry is either derived from the tables or
# used only while the hash of the rows it came from matches.

# 0.2.0 parameter-list names in the order the adapter writes them when no
# record gives the source's order.
.opal_legacy_parameter_order <- c(
  "log_B0", "log_h", "log_sigma_r", "log_cpue_q", "cpue_creep", "log_cpue_tau",
  "log_cpue_omega", "log_lf_tau", "log_wf_tau", "rdev_y", "init_rdev_a", "log_init_F_f",
  "par_sel", "log_L1", "log_L2", "log_L0", "log_k", "log_k_mult", "log_rmax", "log_k_gc",
  "t50_gc", "richards_b", "log_CV1", "log_CV2", "log_SD1", "log_SD2")

# 0.2.0 data fields that are parameters rows (fixed inputs; CONFIG-SPEC 8.3,
# biology and growth). sel_fa_external (form "fixed") is not imported.
.opal_legacy_data_fields <- c("M", "maturity", "fecundity", "sex_ratio", "weight",
                              "spawning_potential", "lw_a", "lw_b", "A1", "A2",
                              "growth_age_offset", "bias_adj_y", "init_bias_adj_a")

# Biology vectors with a basis (age or length), their quantities.
.opal_legacy_vectors <- c(M = "natural_mortality", maturity = "maturity",
                          fecundity = "fecundity", sex_ratio = "sex_ratio", weight = "weight",
                          spawning_potential = "spawning_potential")

# The columns of `par_sel`: the 0.2.0 engine reads six slots of every fleet.
# Goes with #309.
.opal_legacy_sel_slots <- 6L

# Names (CONFIG-SPEC 8.2).
.opal_legacy_fleet_names <- function(n) sprintf("fleet_%0*d", nchar(n), seq_len(n))
.opal_legacy_index_names <- function(n) paste0("index_", seq_len(n))

#' Import an opal 0.2.0 model as a configuration
#'
#' `opal_from_legacy()` turns the inputs of an opal 0.2.0 model (the data
#' list, parameter list and map that [opal_obj()] takes, with its bounds,
#' random effects and phases) into an [opal_config()] object with the legacy
#' preset: the data as [opal_data()] tables in calendar time, and every value,
#' bound, prior, map level and likelihood weight as rows of the
#' configuration tables. Setting the configuration up gives back the same
#' model: the inputs are reproduced exactly, so the objective function and
#' its gradient are those of opal 0.2.0.
#'
#' **Names.** Fleets are named `"fleet_01"`, `"fleet_02"`, ... (zero-padded
#' to the widest number) in the order of the data list, indices `"index_1"`,
#' ..., the spawning pool `"stock"`; each fleet's selectivity version is the
#' fleet's name, each index's catchability version the index's name, and
#' the biological versions are `"base"`.
#'
#' **Time.** opal 0.2.0's model "year" is a step of the calendar: give the
#' calendar as `list(first_year = , dt = )` (for example
#' `list(first_year = 1952, dt = 0.25)` for a quarterly model starting in
#' 1952), or as a calendar table with one row per step. Catch is placed at
#' the first month of its step, an index row at its own month when that
#' month lies in its step (else at the step's first month, with a message),
#' and a composition sample at the first month of its step. Catch and
#' observations are taken at the start of their step (`fraction = 0`), and
#' spawning and settlement at the step boundary after ageing
#' (`fraction = 1`), as in opal 0.2.0.
#'
#' **Values.** Parameters are written in table units (annual rates, ages in
#' years; see [opal_config_parameters]); the map becomes `estimate` and
#' `share` (elements sharing a map level share a `share` label), the bounds
#' `lower` and `upper` (opal 0.2.0's [get_bounds()] values when `bounds` is
#' `NULL`), the phases `phase` (or the `phases` table for the explicit form),
#' and the random effects `random`. Composition counts are the effective
#' sample sizes times the proportions (`count = obs * n * var_adjust`). From a
#' data list that has only the prepared counts, without the observed
#' proportions (`lf_obs_in`, `wf_obs_in`), these are worked out, with a message;
#' where that is not possible and the model fits them, the import stops
#' (`opal_legacy_compositions_lost`).
#'
#' The object also keeps an internal record (`legacy`) of what the tables
#' do not hold, such as the storage modes of the 0.2.0 lists, so the lists
#' are reproduced bit for bit. When the tables are edited, the inputs that
#' depend on the edited rows are recomputed from the tables, with a message.
#'
#' The import is silent apart from any warnings and these messages:
#' `legacy_compositions_restored` (above), `legacy_month_outside_step` (an index row whose month is outside its step),
#' `legacy_catch_negative` (catches below 0, which are left out) and
#' `legacy_creep_order` (creep of an index whose rows are not in order of
#' time, on which the two engines differ). The
#' messages [opal_data()] and [opal_config()] give while it runs describe
#' choices the import makes, not the user's, and are not shown.
#'
#' @param data An opal 0.2.0 data list.
#' @param calendar `list(first_year = , dt = , year_start_month = 1)`, or a
#'   calendar table (as `cfg$calendar`) with one row per model step of
#'   `data`.
#' @param parameters The 0.2.0 parameter list.
#' @param map The 0.2.0 map (a list of factors); `NULL` estimates every
#'   element. A name that is no parameter of opal 0.2.0 is an error, here and
#'   in `parameters`, `random` and `phases`.
#' @param bounds `NULL` (opal 0.2.0's default bounds), or the bounds given to
#'   [opal_obj()]: a data frame or list with `lower` and `upper` in active
#'   parameter order, over the fixed effects only (random effects excluded,
#'   as in `obj$par`).
#' @param random Names of random-effect parameters, as in opal 0.2.0's
#'   `parameters`.
#' @param phases `NULL`, or a phases setting as [opal_obj()] takes it.
#' @details **First age class.** opal 0.2.0 counts the ages of growth from 1,
#'   whatever `data$min_age` is, while selectivity at age and the ages that are
#'   shown start at `min_age`. An import keeps this, on both engines: when
#'   `min_age` is not 1 the setting `growth_first_age` holds the age of growth,
#'   and [opal_setup()] says that the two differ. In a configuration made with
#'   [opal_config()] all ages follow its `min_age`.
#' @return An [opal_config()] object with the legacy preset.
#' @seealso [opal_config()], [init_from()]
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' cfg
#' head(cfg$parameters[, c("quantity", "parameter", "version", "init", "estimate")])
#' @export
opal_from_legacy <- function(data, calendar, parameters = NULL, map = NULL, bounds = NULL,
                             random = character(), phases = NULL) {
  if (!is.list(data) || is.null(data$n_year) || is.null(data$n_fishery) ||
      is.null(data$catch_obs_ysf)) {
    .opal_abort("legacy_argument", paste0(
      "opal_from_legacy(): `data` must be an opal 0.2.0 data list ",
      "(with n_year, n_fishery and catch_obs_ysf)."))
  }
  if (!is.null(parameters) && (!is.list(parameters) || is.null(names(parameters)))) {
    .opal_abort("legacy_argument", "opal_from_legacy(): `parameters` must be a named list.")
  }
  if (is.null(parameters)) parameters <- list()
  if (is.null(map)) map <- list()
  if (!is.character(random)) {
    .opal_abort("legacy_argument", "opal_from_legacy(): `random` must be parameter names.")
  }
  if (length(map) && (!is.list(map) || is.null(names(map)) || !all(nzchar(names(map))))) {
    .opal_abort("legacy_argument", "opal_from_legacy(): `map` must be a named list.")
  }
  # A name that is none would be left out below, and the model be another one without a word.
  # The phases are a list by parameter, or one such list for each phase.
  given <- list(random = random, parameters = names(parameters), map = names(map),
                phases = names(phases) %||% unlist(lapply(phases, names)))
  for (what in names(given)) {
    unknown <- setdiff(given[[what]], .opal_legacy_parameter_order)
    if (!length(unknown)) next
    .opal_abort("legacy_argument", paste0(
      "opal_from_legacy(): unknown parameter(s) in `", what, "`: ", .opal_enumerate(unknown), ".",
      .opal_former_name_text(unknown, .opal_legacy_parameter_order, "0.2.0")))
  }
  if (!is.null(data$sel_fa_external)) {
    .opal_abort("legacy_not_imported", paste0(
      "opal_from_legacy(): fixed selectivity at age (`sel_fa_external`) is not imported ",
      "in this version."))
  }
  if (isTRUE(data$growth_cv_hold)) {
    .opal_abort("legacy_not_imported", paste0(
      "opal_from_legacy(): a CV of length that is held outside the reference ages ",
      "(`growth_cv_hold`) is not imported: the legacy preset has that of opal 0.2.0. ",
      "Use the configuration that the data were made from."))
  }
  n_season <- data$n_season %||% 1
  if (n_season != 1) {
    .opal_abort("legacy_not_imported", paste0(
      "opal_from_legacy(): models with n_season > 1 (seasons within a step) are not imported: ",
      "seasons within a step are out of scope for stage 1a."))
  }
  # Selectivity is written in natural units on the settings' uniform grid
  # (CONFIG-SPEC 5.12a), and the engine runs on the grid's vectors: a list that
  # does not define the uniform grid, or whose vectors are another one, would be
  # converted on the wrong lengths. Vectors the list lacks are filled from the
  # uniform grid when the model is built (R/length-grid.R).
  usable <- .opal_length_grid_fields(data)
  if (!all(usable)) {
    bad <- names(usable)[!usable]
    .opal_abort("legacy_not_imported", sprintf(
      "opal_from_legacy(): %s %s missing or not valid; the import needs the model's length bins, given by `len_bin_start`, `len_bin_width` (positive) and `n_len` (a whole number).",
      .opal_enumerate(paste0("`", bad, "`")), if (length(bad) == 1L) "is" else "are"))
  }
  off <- .opal_length_grid_off(data)
  if (length(off)) {
    .opal_abort("legacy_not_imported", sprintf(
      "opal_from_legacy(): %s %s not the uniform grid of `len_bin_start`, `len_bin_width` and `n_len`; selectivity is written in natural units on that grid, so a model with other length bins is not imported in this version.",
      .opal_enumerate(paste0("`", off, "`")), if (length(off) == 1L) "is" else "are"))
  }
  length_bins <- c(start = unname(data$len_bin_start), width = unname(data$len_bin_width),
                   count = unname(data$n_len))
  cal <- .opal_legacy_calendar(calendar, data$n_year)
  dt <- cal$dt[1]
  ctx <- .opal_legacy_context(data, parameters, cal)

  # The tables are made of `full`; the record keeps what was given.
  full <- data
  for (prefix in c("lf", "wf")) full <- .opal_legacy_observed(full, prefix, ctx)
  odata <- .opal_legacy_data(full, ctx)
  first_year <- cal$year[1]
  last_year <- cal$year[nrow(cal)]
  cfg <- withCallingHandlers(
    opal_config(odata, dt = dt, catch_method = "harvest_rate", preset = "legacy",
                year_start_month = ctx$year_start_month, first_year = first_year,
                last_year = last_year, length_bins = length_bins),
    opal_condition = function(c) {
      if (inherits(c, "message")) invokeRestart("muffleMessage")
    })

  cfg$settings <- .opal_legacy_settings(cfg$settings, data, ctx)
  cfg$versions <- .opal_legacy_versions(cfg$versions, data, ctx)
  cfg$version_map <- .opal_legacy_version_map(cfg$versions, cfg$version_map, ctx)
  ctx$versions <- cfg$versions
  ctx$sel_grids <- .opal_sel_grids(cfg)
  pt <- .opal_legacy_parameters(data, parameters, map, bounds, random, phases, ctx)
  cfg$parameters <- pt$parameters
  cfg$phases <- pt$phases
  cfg$likelihood <- .opal_legacy_likelihood(full, parameters, ctx)
  for (table in c("timing", "parameters", "likelihood")) {
    cfg[[table]]$origin[cfg[[table]]$origin == "default"] <- "preset"
  }
  cfg$legacy <- .opal_legacy_record(cfg, data, parameters, map, bounds, random, phases)
  .opal_legacy_message_creep(cfg)
  cfg
}

# Catches below 0, a code for "not known" in some sources, have no row in the table `catch`.
.opal_legacy_message_catch <- function(catch, fleets, steps) {
  at <- which(catch < 0, arr.ind = TRUE)
  if (!nrow(at)) return(invisible(NULL))
  at <- at[order(at[, 3], at[, 1]), , drop = FALSE]
  where <- sprintf("'%s' in %d, month %d (%s)", fleets[at[, 3]], steps$year[at[, 1]],
                   steps$month[at[, 1]], vapply(catch[at], format, ""))
  .opal_inform("legacy_catch_negative", sprintf(paste(
    "opal_from_legacy(): %d catch %s below 0 %s not imported: %s. opal 0.2.0 takes no catch",
    "there either. If the catch is not known, put an estimate in `data$catch_obs_ysf` before",
    "the import."), nrow(at), if (nrow(at) == 1L) "value" else "values",
    if (nrow(at) == 1L) "is" else "are", .opal_enumerate(where)))
}

# Creep follows time on the new engine and the order of the rows on that of 0.2.0 (ENGINE-SPEC
# 3.4), so an index with creep whose rows are out of order is another model there.
.opal_legacy_message_creep <- function(cfg) {
  creep <- cfg$parameters[cfg$parameters$parameter == "index_creep", , drop = FALSE]
  lik <- cfg$likelihood[cfg$likelihood$component == "index", , drop = FALSE]
  creep <- creep[(creep$estimate | creep$init != 0) & creep$target %in% lik$target[lik$use %in% TRUE], ,
                 drop = FALSE]
  d <- cfg$data$indices
  month <- 12 * d$year + d$month
  step <- (month - .opal_setting(cfg, "year_start_month", 1)) %/%
    as.integer(round(12 * .opal_setting(cfg, "dt")))
  unsorted <- function(time) vapply(creep$target, function(index) is.unsorted(time[d$index == index]), NA)
  index <- creep$target[unsorted(month)]
  if (!length(index)) return(invisible(NULL))
  # Within a step the months are in order of the model year, which need not start in January.
  within <- vapply(index, function(i) {
    any(vapply(split(month[d$index == i], step[d$index == i]), is.unsorted, NA))
  }, NA)
  .opal_inform("legacy_creep_order", sprintf(paste(
    "The rows of %s are not in order of time. The engine of opal 0.2.0 lets `index_creep` grow",
    "from row to row, and the new engine from time to time, so the two engines give different",
    "results. If creep should follow time, sort `data$cpue_data` by `ts`%s before",
    "opal_from_legacy()."), .opal_enumerate(index, quote = TRUE),
    if (any(within)) ", and within a step from its first month to its last," else ""))
}

# The calendar: a table with one row per 0.2.0 step, or the list form.
.opal_legacy_calendar <- function(calendar, n_year) {
  if (is.data.frame(calendar)) {
    if (nrow(calendar) != n_year) {
      .opal_abort("legacy_calendar", sprintf(
        "The calendar has %d steps but the data have %d model years.", nrow(calendar),
        as.integer(n_year)))
    }
    first_year <- calendar$year[1]
    dt <- calendar$dt[1]
    ysm <- 1L
    if (!is.null(calendar$t_start)) {
      month <- round((calendar$t_start[1] - floor(calendar$t_start[1])) * 12) + 1
      ysm <- as.integer(month)
    }
  } else if (is.list(calendar) && !is.null(calendar$first_year) && !is.null(calendar$dt)) {
    first_year <- calendar$first_year
    dt <- calendar$dt
    ysm <- calendar$year_start_month %||% 1L
  } else {
    .opal_abort("legacy_argument", paste0(
      "opal_from_legacy(): `calendar` must be list(first_year = , dt = ) or a calendar ",
      "table with one row per model step."))
  }
  dt <- .opal_config_dt(dt)
  ysm <- .opal_config_whole(ysm, "year_start_month", 1L, 12L)
  first_year <- .opal_config_whole(first_year, "first_year", 1L, 9999L)
  per_year <- as.integer(round(1 / dt))
  n_model_years <- ceiling(n_year / per_year)
  last_year <- first_year + n_model_years - 1L
  out <- .opal_calendar(first_year, as.integer(last_year), dt, ysm)
  if (nrow(out) != n_year) {
    .opal_abort("legacy_calendar", sprintf(
      "The calendar has %d steps but the data have %d model years.", nrow(out),
      as.integer(n_year)))
  }
  if (is.data.frame(calendar) && !isTRUE(all.equal(calendar$t_start, out$t_start))) {
    .opal_abort("legacy_calendar",
                "The calendar table does not match first_year, dt and year_start_month.")
  }
  out$year_start_month <- ysm
  out
}

# Calendar year and month of the first month of each step.
.opal_legacy_step_months <- function(cal) {
  dt <- cal$dt[1]
  ysm <- cal$year_start_month[1]
  k <- ysm + (cal$step_in_year - 1L) * as.integer(round(12 * dt))
  year <- cal$year - as.integer(ysm > 1L & k <= 12L)
  month <- as.integer(ifelse(k > 12L, k - 12L, k))
  list(year = as.integer(year), month = month, n_month = as.integer(round(12 * dt)))
}

# What both directions need: names, positions and the calendar.
.opal_legacy_context <- function(data, parameters, cal) {
  n_fishery <- as.integer(data$n_fishery)
  cpue <- data$cpue_data
  index_col <- if (is.data.frame(cpue) && "index" %in% names(cpue)) cpue$index else NULL
  n_index <- as.integer(max(c(data$n_index, index_col, length(parameters$log_cpue_q), 1L)))
  basis <- data$sel_basis_f %||% rep(1L, n_fishery)
  list(fleets = .opal_legacy_fleet_names(n_fishery), n_fishery = n_fishery,
       indices = .opal_legacy_index_names(n_index), n_index = n_index,
       sel_quantity = ifelse(rep_len(basis, n_fishery) == 2, "selectivity_age",
                             "selectivity_length"),
       cal = cal, dt = cal$dt[1], year_start_month = cal$year_start_month[1],
       steps = .opal_legacy_step_months(cal), n_age = as.integer(data$n_age),
       min_age = data$min_age %||% 1L, k_mult_ages = data$k_mult_ages)
}

# opal_data() tables -------------------------------------------------------------

.opal_legacy_data <- function(data, ctx) {
  fleets <- ctx$fleets
  units <- c("weight", "numbers")[as.integer(data$catch_units_f)]
  steps <- ctx$steps
  # Catch: positive entries only (0.2.0 removes catch where > 0).
  c3 <- data$catch_obs_ysf
  pos <- which(c3 > 0, arr.ind = TRUE)
  pos <- pos[order(pos[, 3], pos[, 1]), , drop = FALSE]
  catch <- data.frame(fleet = fleets[pos[, 3]], year = steps$year[pos[, 1]],
                      month = steps$month[pos[, 1]], value = c3[pos],
                      units = units[pos[, 3]], stringsAsFactors = FALSE)
  .opal_legacy_message_catch(c3, fleets, steps)

  # Indices: at the step of ts, the row's month when it lies in that step.
  cpue <- as.data.frame(data$cpue_data)
  indices <- NULL
  if (nrow(cpue)) {
    ts <- as.integer(cpue$ts)
    idx <- if ("index" %in% names(cpue)) as.integer(cpue$index) else rep(1L, nrow(cpue))
    first <- steps$month[ts]
    month <- if ("month" %in% names(cpue)) as.integer(cpue$month) else first
    offset <- (month - first) %% 12L
    inside <- !is.na(offset) & offset < steps$n_month
    if (any(!inside)) {
      .opal_inform("legacy_month_outside_step", sprintf(
        "%d index rows have a month outside their step; placed at the step's first month.",
        sum(!inside)))
    }
    year <- steps$year[ts] + as.integer(inside & first + offset > 12L)
    month <- ifelse(inside, (first - 1L + offset) %% 12L + 1L, first)
    cunits <- if ("units" %in% names(cpue)) cpue$units else rep(1, nrow(cpue))
    indices <- data.frame(index = ctx$indices[idx], fleet = fleets[as.integer(cpue$fishery)],
                          year = as.integer(year), month = as.integer(month),
                          value = as.numeric(cpue$value), sd_log = as.numeric(cpue$se),
                          units = c("weight", "numbers")[as.integer(cunits)],
                          stringsAsFactors = FALSE)
  }

  comps <- list()
  for (prefix in c("lf", "wf")) {
    rows <- .opal_legacy_comp_rows(data, prefix, ctx)
    if (!is.null(rows)) comps[[prefix]] <- rows
  }
  comps <- if (length(comps)) do.call(rbind, unname(comps)) else NULL
  if (!is.null(comps)) row.names(comps) <- NULL
  fleet_table <- data.frame(fleet = fleets, type = rep("fishery", length(fleets)),
                            units = units, stringsAsFactors = FALSE)
  withCallingHandlers(
    opal_data(fleets = fleet_table, catch = catch, indices = indices, compositions = comps),
    opal_condition = function(c) {
      if (inherits(c, "message")) invokeRestart("muffleMessage")
    })
}

# `data` with the observed proportions of its compositions, `<prefix>_obs_in`, also where it has
# only what prep_lf_data() or prep_wf_data() made of them, which is all that the engine of 0.2.0
# reads. These are the counts p' = (p + c) / (1 + K c) x n of the K bins of a sample, with the
# constant c, so p comes back. Fish outside the size range stay in the end bins, where the
# engine has them. Stops where the model would be another one.
.opal_legacy_observed <- function(data, prefix, ctx) {
  field <- function(name) data[[paste0(prefix, "_", name)]]
  if (length(field("obs_in"))) return(data)
  kinds <- c("obs_flat", "obs_prop", "obs_ints")
  if (!any(lengths(lapply(kinds, field)))) return(data)
  what <- if (prefix == "lf") "length" else "weight"
  name <- function(x) paste0("`", prefix, "_", x, "`")
  used <- isTRUE(field("switch") > 0)
  cannot <- function(why) {
    if (!used) {
      .opal_inform("legacy_compositions_lost", sprintf(paste(
        "opal_from_legacy(): the %s compositions, which the model does not use, are left out: `data`",
        "has no %s, and %s."), what, name("obs_in"), why))
      return(data)
    }
    .opal_abort("legacy_compositions_lost", sprintf(paste(
      "opal_from_legacy(): the model fits %s compositions, but `data` has no %s, the observed",
      "proportions, and %s. Without them it would be another model. Prepare the compositions again",
      "with prep_%s_data() in this version of opal, and import that data list."),
      what, name("obs_in"), why, prefix))
  }
  value <- if (length(field("obs_flat"))) field("obs_flat") else field("obs_prop")
  if (!length(value)) {
    return(cannot(sprintf("whole numbers of fish (%s) do not give them", name("obs_ints"))))
  }
  fleets <- field("fishery_f") %||% sort(unique(field("fishery")))
  by_fleet <- function(name, all) {
    x <- field(name) %||% (if (length(field(all))) split(field(all), factor(field("fishery"), fleets)))
    as.numeric(unlist(x, use.names = FALSE))
  }
  size <- field("n_f") %||% lengths(field("n_fi"))
  if (!length(size)) size <- as.vector(table(factor(field("fishery"), fleets)))
  n <- by_fleet("n_fi", "n")
  step <- by_fleet("year_fi", "year")
  fishery <- rep(as.integer(fleets), size)
  lower <- field("minbin")
  upper <- field("maxbin")
  grid <- if (prefix == "lf") c(data$len_bin_start, data$len_bin_width, data$n_len) else
    c(data$wt_bin_start, data$wt_bin_width, data$n_wt)
  absent <- c(if (!length(n)) name("n"), if (!length(step)) name("year"),
              if (!length(fishery)) name("fishery"), if (!length(lower)) name("minbin"),
              if (!length(upper)) name("maxbin"),
              if (length(grid) != 3L) "the model's bins")
  if (length(absent)) return(cannot(sprintf("%s missing too", .opal_enumerate(absent))))
  # The bins of each sample: those of the model in its size range, or those of its scheme.
  edges <- grid[1L] + (0:grid[3L]) * grid[2L]
  range <- lapply(fishery, function(f) lower[f]:upper[f])
  scheme <- field("scheme")
  bins <- field("nbins_i") %||% lengths(range)
  own <- logical(length(fishery))
  if (length(scheme) == length(fishery) && length(field("scheme_edges"))) {
    tolerance <- (field("edge_tol") %||% 0) + 1e-8 * grid[2L]
    own <- vapply(seq_along(fishery), function(i) {
      e <- field("scheme_edges")[[scheme[i]]]
      r <- range[[i]]
      length(e) != length(r) + 1L || any(abs(e - edges[c(r, max(r) + 1L)]) > tolerance)
    }, NA)
  }
  if (length(step) != length(fishery) || length(n) != length(fishery) ||
      sum(bins) != length(value)) {
    return(cannot("its prepared fields do not fit together"))
  }
  counted <- as.vector(rowsum(as.numeric(value), rep(seq_along(bins), bins)))
  if (length(field("obs_flat")) && any(abs(counted - n) > 1e-6 * pmax(1, n))) {
    return(cannot(sprintf("the sums of %s are not the sample sizes", name("obs_flat"))))
  }
  constant <- field("addtocomp") %||% 1e-8
  # obs_prop has the constant twice.
  times <- if (length(field("obs_flat"))) 1L else 2L
  back <- lapply(split(as.numeric(value), rep(seq_along(bins), bins)), function(x) {
    if (!sum(x) > 0) return(0 * x)
    p <- x / sum(x)
    for (k in seq_len(times)) p <- p * (1 + length(p) * constant) - constant
    # An empty bin but for rounding, which is relative to the constant. The Dirichlet feels more.
    p[abs(p) < 1e-12 * constant] <- 0
    p
  })
  # A bin below 0 had no constant added to it.
  if (any(unlist(back) < 0)) {
    return(cannot(sprintf("%s was not made with the constant %s", name(if (times == 1L) "obs_flat" else
      "obs_prop"), name("addtocomp"))))
  }
  data[[paste0(prefix, "_obs_in")]] <- lapply(seq_along(back), function(i) {
    if (own[i]) return(unname(back[[i]]))
    full <- numeric(grid[3L])
    full[range[[i]]] <- back[[i]]
    full
  })
  data[paste0(prefix, "_", c("n", "fishery", "year", "native_i"))] <-
    list(n, fishery, as.integer(step), !own)
  data[[paste0(prefix, "_row_fi")]] <- split(seq_along(fishery), factor(fishery, fleets))
  cut <- unique(fishery[!own & lengths(range) < grid[3L]])
  .opal_inform("legacy_compositions_restored", sprintf(paste(
    "opal_from_legacy(): `data` has no %s, so the observed proportions of %d %s samples were worked",
    "out from %s, which the engine of opal 0.2.0 fits.%s"), name("obs_in"), length(fishery), what,
    name(if (times == 1L) "obs_flat" else "obs_prop"),
    if (length(cut)) sprintf(" Fish outside the size range of %s stay in its end bins.",
                             .opal_enumerate(ctx$fleets[cut], quote = TRUE)) else ""))
  data
}

# Composition samples of one kind as long rows: count = obs * n * var_adjust
# (the effective counts), at the first month of the sample's step.
.opal_legacy_comp_rows <- function(data, prefix, ctx) {
  obs <- data[[paste0(prefix, "_obs_in")]]
  if (is.null(obs) || !length(obs)) return(NULL)
  n_rows <- if (is.matrix(obs)) nrow(obs) else length(obs)
  if (!n_rows) return(NULL)
  is_lf <- prefix == "lf"
  start <- if (is_lf) data$len_bin_start else data$wt_bin_start
  width <- if (is_lf) data$len_bin_width else data$wt_bin_width
  n_bin <- if (is_lf) data$n_len else data$n_wt
  model_edges <- start + (0:n_bin) * width
  fishery <- as.integer(data[[paste0(prefix, "_fishery")]])
  step <- as.integer(data[[paste0(prefix, "_year")]])
  n <- data[[paste0(prefix, "_n")]]
  adjust <- data[[paste0(prefix, "_var_adjust")]] %||% rep(1, ctx$n_fishery)
  # Edges of each row: the model grid, or the row's scheme (flat order).
  scheme <- data[[paste0(prefix, "_scheme")]]
  scheme_edges <- data[[paste0(prefix, "_scheme_edges")]]
  native <- data[[paste0(prefix, "_native_i")]]
  edges_of <- vector("list", n_rows)
  if (!is.null(scheme) && !is.null(scheme_edges)) {
    flat <- unlist(data[[paste0(prefix, "_row_fi")]] %||%
                     split(seq_len(n_rows), factor(fishery, levels = sort(unique(fishery)))),
                   use.names = FALSE)
    for (k in seq_along(flat)) {
      i <- flat[k]
      edges_of[[i]] <- if (!is.null(native) && isTRUE(native[k])) model_edges else
        scheme_edges[[scheme[k]]]
    }
  }
  key <- paste(fishery, step)
  if (anyDuplicated(key)) {
    i <- which(duplicated(key))[1]
    .opal_abort("legacy_sample_collision", sprintf(
      "Fleet '%s' has %d %s compositions in step %d; opal_from_legacy() cannot place them at distinct times.",
      ctx$fleets[fishery[i]], sum(key == key[i]), if (is_lf) "length" else "weight", step[i]))
  }
  out <- vector("list", n_rows)
  for (i in seq_len(n_rows)) {
    p <- if (is.matrix(obs)) obs[i, ] else obs[[i]]
    e <- edges_of[[i]] %||% model_edges
    if (length(e) != length(p) + 1L) {
      .opal_abort("legacy_argument", sprintf(
        "opal_from_legacy(): %s row %d has %d bins but its edges give %d.", prefix, i,
        length(p), length(e) - 1L))
    }
    m <- length(p)
    out[[i]] <- data.frame(
      fleet = rep(ctx$fleets[fishery[i]], m), type = rep(if (is_lf) "length" else "weight", m),
      year = rep(ctx$steps$year[step[i]], m), month = rep(ctx$steps$month[step[i]], m),
      bin_lower = e[-length(e)], bin_upper = e[-1L],
      count = as.numeric(p) * n[i] * adjust[fishery[i]], stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# Configuration tables ---------------------------------------------------------------

.opal_legacy_settings <- function(settings, data, ctx) {
  set <- function(settings, name, value) {
    i <- which(settings$setting == name & is.na(settings$target))
    if (length(i)) {
      settings$value[[i]] <- value
    } else {
      settings <- rbind(settings, .opal_data_frame(list(
        setting = name, target = NA_character_, value = list(value)), 1L))
    }
    settings
  }
  dt <- ctx$dt
  settings <- set(settings, "first_catch_step",
                  as.integer(data$first_yr_catch - (data$first_yr %||% 1L) + 1L))
  settings <- set(settings, "n_age", as.integer(data$n_age))
  settings <- set(settings, "min_age", as.numeric(ctx$min_age) * dt)
  # opal 0.2.0 counts the ages of growth from one step, whatever `min_age` is.
  if (ctx$min_age != 1) settings <- set(settings, "growth_first_age", dt)
  if (!is.null(data$lf_edge_tol)) {
    settings <- set(settings, "length_edge_tol", as.numeric(data$lf_edge_tol))
  }
  if (isTRUE(data$growth_plus_group_adjust)) {
    settings <- set(settings, "growth_plus_group", "ss3_approximation")
  }
  lambdas <- data$lambdas
  if (!is.null(lambdas$prior_mapped_only)) {
    settings <- set(settings, "prior_mapped_only", isTRUE(lambdas$prior_mapped_only))
  }
  if (!is.null(data$wt_bin_start) && !is.null(data$wt_bin_width) && !is.null(data$n_wt)) {
    settings <- set(settings, "weight_bin_start", as.numeric(data$wt_bin_start))
    settings <- set(settings, "weight_bin_width", as.numeric(data$wt_bin_width))
    settings <- set(settings, "weight_bin_count", as.integer(data$n_wt))
    settings <- set(settings, "weight_edge_tol",
                    as.numeric(data$wf_edge_tol %||% (1e-8 * data$wt_bin_width)))
  }
  # Keep the order of the settings specification.
  out <- settings[order(match(settings$setting, names(.opal_settings_spec))), , drop = FALSE]
  row.names(out) <- NULL
  out
}

.opal_legacy_versions <- function(versions, data, ctx) {
  # Selectivity forms per fleet: the active component takes sel_type_f's
  # form, the other "none".
  forms <- .opal_option_codes("sel_type_f")[as.integer(data$sel_type_f)]
  for (f in seq_len(ctx$n_fishery)) {
    for (q in c("selectivity_length", "selectivity_age")) {
      i <- which(versions$quantity == q & versions$version == ctx$fleets[f])
      versions$form[i] <- if (q == ctx$sel_quantity[f]) forms[f] else "none"
    }
  }
  rows <- list(versions)
  add <- function(quantity, form, basis = NA_character_) {
    rows[[length(rows) + 1L]] <<- .opal_data_frame(list(
      quantity = quantity, version = "base", form = form, basis = basis, deviation = "none",
      effect = "fixed", origin = "preset"), 1L)
  }
  growth_model <- data$growth_model %||% "vonB"
  growth_codes <- .opal_form_codes("growth")
  if (!.is_growth_model(growth_model)) {
    plain <- is.character(growth_model) || is.numeric(growth_model) || is.logical(growth_model)
    .opal_abort("legacy_argument", sprintf(
      "opal_from_legacy(): `growth_model` must be %s; got %s.",
      .opal_enumerate(dQuote(growth_codes, FALSE), conjunction = "or"),
      if (plain && !length(growth_model)) paste0(class(growth_model)[1], "(0)") else
        if (plain) .opal_enumerate(growth_model, quote = is.character(growth_model)) else
        paste("a", class(growth_model)[1])))
  }
  add("growth", names(growth_codes)[[match(growth_model, growth_codes)]])
  add("growth_variability", data$growth_sd_model %||% "cv")
  for (field in names(.opal_legacy_vectors)) {
    v <- data[[field]]
    if (is.null(v)) next
    basis <- if (length(v) == data$n_age) "age" else if (length(v) == data$n_len) "length" else
      .opal_abort("legacy_argument", sprintf(
        "opal_from_legacy(): `%s` has length %d, neither n_age nor n_len.", field, length(v)))
    add(.opal_legacy_vectors[[field]], "vector", basis)
  }
  if (!is.null(data$lw_a)) add("length_weight", "power")
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

# Population quantities' versions apply at every step (target NA).
.opal_legacy_version_map <- function(versions, version_map, ctx) {
  extra <- versions[versions$version == "base", , drop = FALSE]
  if (!nrow(extra)) return(version_map)
  out <- rbind(version_map, .opal_data_frame(list(
    quantity = extra$quantity, target = rep(NA_character_, nrow(extra)),
    step = rep(NA_integer_, nrow(extra)), month = rep(NA_integer_, nrow(extra)),
    group = rep(.opal_default_group, nrow(extra)),
    version = extra$version, origin = rep("preset", nrow(extra))), nrow(extra)))
  row.names(out) <- NULL
  out
}

# Where each element of a 0.2.0 field goes (CONFIG-SPEC 8.3): quantity,
# version, target and index per element. `ctx` gives the fleets' selectivity
# (quantity and version), the 0.2.0 indices (index name, catchability
# version), the stock-recruit and biology versions.
.opal_legacy_slots <- function(name, n, ctx) {
  spec <- .opal_legacy_spec(name)
  p <- spec$parameter
  q <- spec$quantity[[1]][1]
  out <- list(quantity = rep(q, n), version = rep(NA_character_, n),
              target = rep(NA_character_, n), index = rep(1L, n))
  splits <- ctx$index_split %||% data.frame(index = ctx$indices, version = ctx$indices,
                                             stringsAsFactors = FALSE)
  if (p %in% c("B0", "steepness", "sigma_r")) {
    out$version <- rep(ctx$stock_version %||% .opal_default_pool, n)
  } else if (q == "catchability") {
    out$version <- rep_len(splits$version, n)
  } else if (q == "index_observation") {
    out$target <- rep_len(splits$index, n)
  } else if (p %in% c("length_comp_theta", "weight_comp_theta", "initial_f")) {
    out$target <- ctx$fleets[seq_len(n)]
  } else if (q %in% c("recruitment_deviation", "initial_state")) {
    out$index <- seq_len(n)
  } else if (p == "selectivity") {
    f <- rep(seq_len(ctx$n_fishery), length.out = n)
    out$quantity <- ctx$sel_quantity[f]
    out$version <- (ctx$sel_version %||% ctx$fleets)[f]
    out$index <- as.integer((seq_len(n) - 1L) %/% ctx$n_fishery + 1L)
  } else if (p == "growth_k_multiplier") {
    out$version <- rep(ctx$base_version[["growth"]] %||% "base", n)
    # 0.2.0 counts the ages of growth from 1, whatever `min_age` is: they number the classes.
    out$index <- as.integer(ctx$k_mult_ages)
  } else {
    out$version <- rep(ctx$base_version[[q]] %||% "base", n)
    out$index <- seq_len(n)
  }
  out
}

# Registry row of a 0.2.0 name (parameter list or data field).
.opal_legacy_spec <- function(name) {
  i <- which(.opal_parameter_spec$engine == name)
  if (length(i) != 1L) stop("No parameter for 0.2.0 field '", name, "'.", call. = FALSE)
  .opal_parameter_spec_row(.opal_parameter_spec$parameter[i])
}

# Number of elements a 0.2.0 parameter has in the configuration: per index
# and per-index observation terms are written per index even when the
# source recycles one value.
.opal_legacy_count <- function(name, value, ctx) {
  q <- .opal_legacy_spec(name)$quantity[[1]][1]
  if (q %in% c("catchability", "index_observation")) nrow(ctx$index_split %||%
                                                            data.frame(x = ctx$indices))
  else length(value)
}

# The active (obj$par) position of each element: map levels in level order,
# or every element.
.opal_legacy_active <- function(parameters, map) {
  out <- list()
  offset <- 0L
  for (name in names(parameters)) {
    n <- length(parameters[[name]])
    m <- map[[name]]
    if (is.null(m)) {
      pos <- offset + seq_len(n)
      offset <- offset + n
    } else {
      m <- rep_len(m, n)
      pos <- offset + as.integer(m)
      offset <- offset + nlevels(m)
    }
    out[[name]] <- pos
  }
  out
}

.opal_legacy_parameters <- function(data, parameters, map, bounds, random, phases, ctx) {
  dt <- ctx$dt
  rows <- list()
  clamped <- character()
  off_n <- 0L
  off_change <- 0
  # Bounds are per fixed-effect element of obj$par: random effects excluded.
  active <- .opal_legacy_active(parameters[!(names(parameters) %in% random)], map)
  if (!is.null(bounds)) {
    if (is.data.frame(bounds) || is.list(bounds)) {
      lower <- as.numeric(bounds$lower)
      upper <- as.numeric(bounds$upper)
    }
    total <- max(c(0L, unlist(active)), na.rm = TRUE)
    if (length(lower) != total || length(upper) != total) {
      .opal_abort("legacy_argument", paste0(
        "opal_from_legacy(): `bounds` must have one lower and upper value per active ",
        "parameter (", total, "; random effects excluded, as in obj$par)."))
    }
  }
  explicit <- !is.null(phases) && is.null(names(phases)) && length(phases)
  priors <- data$priors
  prior_of <- function(name) {
    for (pr in priors) if (identical(names(parameters)[pr$index], name)) return(pr)
    NULL
  }
  phase_rows <- list()
  add <- function(name, value, estimate, share, prior, phase, is_random, lo, hi) {
    spec <- .opal_legacy_spec(name)
    k <- .opal_legacy_count(name, value, ctx)
    v <- rep_len(as.vector(value), k)
    lay <- .opal_legacy_slots(name, k, ctx)
    # Selectivity slots become natural values on their version's grid
    # (CONFIG-SPEC 5.12a); the legacy record keeps the engine values.
    sel <- if (name == "par_sel") {
      .opal_import_selectivity(lay, ctx, v, lo, hi, prior, estimate = rep_len(estimate, k),
                               lambdas = get_lambdas(data))
    } else NULL
    if (!is.null(sel)) {
      clamped <<- c(clamped, sel$clamped)
      off_n <<- off_n + sel$off_centre
      off_change <<- off_change + sel$off_change
      prior <- sel$prior
    }
    r <- .opal_parameter_rows(lay$quantity[1], spec$parameter,
                              if (is.null(sel)) .opal_parameter_from_engine(v, spec$parameter, dt) else sel$init,
                              dt,
                              version = lay$version, target = lay$target, index = lay$index,
                              estimate = rep_len(estimate, k), origin = "preset")
    r$quantity <- lay$quantity
    r$share <- rep_len(share, k)
    if (!is.null(sel)) {
      r$transform <- sel$transform
      r$lower <- sel$lower
      r$upper <- sel$upper
    } else if (!is.null(lo)) {
      r$lower <- .opal_parameter_from_engine(rep_len(lo, k), spec$parameter, dt)
      r$upper <- .opal_parameter_from_engine(rep_len(hi, k), spec$parameter, dt)
    }
    if (!is.null(phase)) r$phase <- as.integer(rep_len(phase, k))
    r$random <- rep(is_random, k)
    if (!is.null(prior)) {
      conv <- if (!is.null(sel)) prior else
        .opal_prior_from_engine(prior$type, rep_len(as.vector(prior$par1), k),
                                rep_len(as.vector(prior$par2), k), spec$parameter, dt)
      if (is.null(conv)) {
        .opal_abort("legacy_not_imported", sprintf(
          "opal_from_legacy(): the %s prior on %s cannot be written in table units.",
          prior$type, name))
      }
      r$prior <- if (is.null(sel)) rep(conv$prior, k) else conv$prior
      r$prior_par1 <- conv$par1
      r$prior_par2 <- conv$par2
      if (!is.null(prior$lambda)) r$prior_lambda <- rep_len(as.numeric(prior$lambda), k)
    }
    rows[[length(rows) + 1L]] <<- r
    r
  }
  for (name in names(parameters)) {
    value <- parameters[[name]]
    k <- .opal_legacy_count(name, value, ctx)
    m <- map[[name]]
    if (is.null(m)) {
      estimate <- TRUE
      # One value recycled over the indices is one element: one share label.
      share <- if (length(value) == 1L && k > 1L) "1" else NA_character_
    } else {
      level <- rep_len(as.character(m), k)
      estimate <- !is.na(level)
      share <- level
    }
    lo <- hi <- NULL
    if (!is.null(bounds) && !(name %in% random)) {
      pos <- rep_len(active[[name]], k)
      lo <- ifelse(is.na(pos), -Inf, lower[pos])
      hi <- ifelse(is.na(pos), Inf, upper[pos])
    }
    phase <- NULL
    if (!is.null(phases) && !explicit && !is.null(phases[[name]])) {
      phase <- rep_len(as.integer(phases[[name]]), k)
      phase[!estimate] <- NA_integer_
    }
    r <- add(name, value, estimate, share, prior_of(name), phase, name %in% random, lo, hi)
    if (explicit) {
      for (j in seq_along(phases)) {
        free <- phases[[j]][[name]]
        free <- if (is.null(free)) rep(TRUE, k) else rep_len(as.logical(free), k)
        keep <- r$estimate & !is.na(free)
        if (!any(keep)) next
        phase_rows[[length(phase_rows) + 1L]] <- .opal_data_frame(list(
          phase = rep(as.integer(j), sum(keep)), quantity = r$quantity[keep],
          parameter = r$parameter[keep], version = r$version[keep],
          target = r$target[keep], group = r$group[keep], index = r$index[keep],
          free = free[keep]), sum(keep))
      }
    }
  }
  for (name in intersect(.opal_legacy_data_fields, names(data))) {
    add(name, data[[name]], FALSE, NA_character_, NULL, NULL, FALSE, NULL, NULL)
  }
  if (length(clamped)) {
    .opal_inform("config_selectivity_clamped", sprintf(
      "%d selectivity %s of %s %s beyond the range %s natural unit can express and %s set to its limit; the legacy record keeps the exact values.%s",
      length(clamped), if (length(clamped) == 1L) "slot" else "slots", .opal_enumerate(unique(sub("\r.*", "", clamped)), quote = TRUE, max = 10L),
      if (length(clamped) == 1L) "lies" else "lie", if (length(clamped) == 1L) "its" else "their",
      if (length(clamped) == 1L) "was" else "were",
      if (off_n > 0L) sprintf(
        " For %d of them the prior is not centred on the sentinel, so once the tables are recomputed (any edit of the configuration) the objective changes by %s.",
        off_n, format(signif(off_change, 4))) else if (off_change != 0) sprintf(
        " Once the tables are recomputed (any edit of the configuration) the objective changes by %s, as a prior centre was clamped.",
        format(signif(off_change, 4))) else ""))
  }
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  phase_table <- if (length(phase_rows)) do.call(rbind, phase_rows) else
    .opal_config_empty("phases")
  row.names(phase_table) <- NULL
  list(parameters = out, phases = phase_table)
}

.opal_legacy_likelihood <- function(data, parameters, ctx) {
  lambdas <- get_lambdas(data)
  rows <- list(.opal_likelihood_rows("index", ctx$indices,
                                     use = isTRUE(data$cpue_switch > 0),
                                     lambda = rep_len(lambdas$cpue, ctx$n_index)))
  removal <- data$removal_switch_f %||% rep(0L, ctx$n_fishery)
  for (prefix in c("lf", "wf")) {
    switch_value <- data[[paste0(prefix, "_switch")]] %||% 0L
    used <- sort(unique(data[[paste0(prefix, "_fishery")]]))
    if (!length(used)) next
    component <- if (prefix == "lf") "length_composition" else "weight_composition"
    r <- .opal_likelihood_rows(component, ctx$fleets[used],
                               use = switch_value > 0 & removal[used] == 0,
                               lambda = lambdas[[prefix]][used])
    if (switch_value > 0) r$distribution <- .opal_option_codes("distribution")[switch_value]
    adjust <- data[[paste0(prefix, "_var_adjust")]]
    if (!is.null(adjust)) r$var_adjust <- rep_len(as.numeric(adjust), ctx$n_fishery)[used]
    add <- data[[paste0(prefix, "_addtocomp")]]
    if (!is.null(add)) r$add_to_comp <- rep(as.numeric(add), nrow(r))
    tails <- data[[paste0(prefix, "_tails")]]
    if (!is.null(tails)) r$tails <- rep(tails, nrow(r))
    lower <- if (prefix == "lf") {
      data$len_lower %||% (data$len_bin_start + (seq_len(data$n_len) - 1) * data$len_bin_width)
    } else {
      data$wt_lower %||% (data$wt_bin_start + (seq_len(data$n_wt) - 1) * data$wt_bin_width)
    }
    for (end in c("min", "max")) {
      bins <- data[[paste0(prefix, "_", end, "bin")]]
      if (is.null(bins)) next
      bins <- rep_len(as.integer(bins), ctx$n_fishery)[used]
      default <- if (end == "min") 1L else length(lower)
      r[[paste0(end, "_size")]] <- ifelse(bins == default, NA_real_, lower[bins])
    }
    rows[[length(rows) + 1L]] <- r
  }
  for (component in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    name <- c(recruitment = "rec", initial_recruitment = "init_rec", prior = "prior",
              penalty = "penalty")[[component]]
    rows[[length(rows) + 1L]] <- .opal_likelihood_rows(component, lambda = lambdas[[name]])
  }
  out <- do.call(rbind, rows)
  out$origin <- rep("preset", nrow(out))
  row.names(out) <- NULL
  out
}

# The legacy record (CONFIG-SPEC 8.4) ---------------------------------------------------

# Shape of a value: storage mode and attributes, recursively for lists.
.opal_legacy_shape <- function(x) {
  if (is.list(x)) {
    return(list(list = TRUE, attributes = attributes(x),
                children = lapply(unname(x), .opal_legacy_shape)))
  }
  list(list = FALSE, mode = storage.mode(x), attributes = attributes(x), length = length(x))
}

# Restore a recorded shape where it fits: names and order of list elements,
# storage modes (integer only for whole numbers), attributes when the length
# (and dimensions) agree.
.opal_legacy_apply_shape <- function(x, shape) {
  if (is.null(shape) || is.null(x)) return(x)
  if (isTRUE(shape$list)) {
    if (!is.list(x)) return(x)
    rec_names <- shape$attributes$names
    if (!is.null(rec_names)) {
      if (is.null(names(x))) return(x)
      if (!setequal(rec_names, names(x)) || length(rec_names) != length(x) ||
          anyDuplicated(rec_names)) {
        # Elements changed since import (a verb added or removed one): restore
        # each element that still exists by its name, never by position, and
        # keep the current names and the list's own attributes.
        for (nm in intersect(names(x), rec_names)) {
          x[[nm]] <- .opal_legacy_apply_shape(x[[nm]], shape$children[[match(nm, rec_names)]])
        }
        return(x)
      }
      x <- x[rec_names]
    } else if (!is.null(names(x)) || length(x) != length(shape$children)) {
      return(x)
    }
    x <- lapply(seq_along(x), function(i) .opal_legacy_apply_shape(x[[i]], shape$children[[i]]))
    attrs <- shape$attributes
    if (!is.null(attrs$row.names) && length(x) && is.atomic(x[[1]])) {
      rn <- attrs$row.names
      n_rec <- if (is.integer(rn) && length(rn) == 2L && is.na(rn[1])) abs(rn[2]) else length(rn)
      if (n_rec != length(x[[1]])) attrs$row.names <- .set_row_names(length(x[[1]]))
    }
    attributes(x) <- attrs
    return(x)
  }
  if (!is.atomic(x) || length(x) != shape$length) return(x)
  if (shape$mode != storage.mode(x)) {
    if (shape$mode == "integer" && is.numeric(x)) {
      if (all(is.na(x) | x == round(x))) storage.mode(x) <- "integer"
    } else if (shape$mode %in% c("double", "logical", "character")) {
      storage.mode(x) <- shape$mode
    }
  }
  attrs <- shape$attributes
  if (!is.null(attrs$dim) && prod(attrs$dim) != length(x)) return(x)
  if (!is.null(attrs$levels)) return(x)
  attributes(x) <- attrs
  x
}

# Hashes of the rows each record entry came from. Row names are left out (#358):
# rbind() and subsetting change them, and the adapter does not read them.
# `row_names = TRUE` is the hash of records written by development versions
# before 0.2.4 (no release has the import); it matches while the row names are
# unchanged too.
.opal_legacy_hash <- function(x, row_names = FALSE) {
  if (!row_names) {
    x <- lapply(x, function(table) {
      if (is.data.frame(table)) attr(table, "row.names") <- .set_row_names(nrow(table))
      table
    })
  }
  rlang::hash(x)
}

# TRUE while the rows of a record entry are unchanged; `hash` is the entry's
# function below.
.opal_legacy_unchanged <- function(recorded, hash, cfg) {
  identical(recorded, hash(cfg)) || identical(recorded, hash(cfg, row_names = TRUE))
}

# Whether `cfg` is an import whose compositions, and what is set for them, are unchanged.
.opal_compositions_as_imported <- function(cfg) {
  !is.null(cfg$legacy) &&
    .opal_legacy_unchanged(cfg$legacy$derived$hash, .opal_legacy_hash_derived, cfg)
}

# Whether `cfg` is an import whose index rows are unchanged: then the engine of 0.2.0 gets them
# in the order of the source.
.opal_indices_as_imported <- function(cfg) {
  recorded <- cfg$legacy$columns$cpue_hash
  !is.null(recorded) && .opal_legacy_unchanged(recorded, .opal_legacy_hash_cpue, cfg)
}

.opal_legacy_hash_values <- function(cfg, row_names = FALSE) {
  s <- cfg$settings
  grid <- s[s$setting %in% c("dt", "min_age", "n_age", "first_year", "first_catch_step",
                             "length_bin_start", "length_bin_width", "length_bin_count",
                             "growth_plus_group", "prior_mapped_only"), , drop = FALSE]
  .opal_legacy_hash(list(cfg$parameters, cfg$phases, grid, cfg$versions, cfg$version_map,
                         cfg$data$fleets$fleet, unique(cfg$data$indices$index)), row_names)
}

.opal_legacy_hash_derived <- function(cfg, row_names = FALSE) {
  s <- cfg$settings
  grid <- s[grepl("^(length|weight)_(bin|edge)", s$setting) |
              s$setting %in% c("dt", "first_year", "composition_require_aligned"), , drop = FALSE]
  lik <- cfg$likelihood[cfg$likelihood$component %in%
                          c("length_composition", "weight_composition"), , drop = FALSE]
  lw <- cfg$parameters[cfg$parameters$quantity == "length_weight", , drop = FALSE]
  .opal_legacy_hash(list(cfg$data$compositions, cfg$data$fleets, lik, grid, lw), row_names)
}

.opal_legacy_hash_catch <- function(cfg, row_names = FALSE) {
  s <- cfg$settings[cfg$settings$setting %in% c("dt", "first_year", "year_start_month"), ,
                    drop = FALSE]
  .opal_legacy_hash(list(cfg$data$catch, cfg$data$fleets, s,
                         cfg$timing[cfg$timing$process == "catch", , drop = FALSE]), row_names)
}

# The index rows and what places them in cpue_data.
# Only the columns that place a row (series, fleet, time): an edited value
# or SD stays on its row.
.opal_legacy_hash_cpue <- function(cfg, row_names = FALSE) {
  vm <- cfg$version_map[cfg$version_map$quantity == "catchability", , drop = FALSE]
  key <- cfg$data$indices[c("index", "fleet", "year", "month", "season")]
  .opal_legacy_hash(list(key, cfg$data$fleets$fleet,
                         cfg$timing[cfg$timing$process == "index", , drop = FALSE], vm), row_names)
}

# Weights: the likelihood rows, prior_mapped_only and what places indices.
.opal_legacy_hash_weights <- function(cfg, row_names = FALSE) {
  s <- cfg$settings[cfg$settings$setting == "prior_mapped_only", , drop = FALSE]
  vm <- cfg$version_map[cfg$version_map$quantity == "catchability", , drop = FALSE]
  .opal_legacy_hash(list(cfg$likelihood, s, vm, cfg$data$fleets$fleet,
                         unique(cfg$data$indices$index)), row_names)
}

.opal_legacy_derived_fields <- function(data) {
  names(data)[grepl("^(lf|wf)_", names(data)) |
                names(data) %in% c("n_lf", "n_wf", "removal_switch_f", "len_lower", "len_upper",
                                   "len_mid", "wt_lower", "wt_upper", "wt_mid",
                                   "wt_bin_edges")]
}

.opal_legacy_record <- function(cfg, data, parameters, map, bounds, random, phases) {
  cpue <- data$cpue_data
  value_fields <- intersect(c(.opal_legacy_data_fields, "min_age", "age_a", "k_mult_ages",
                              "priors", "growth_plus_group_adjust", "growth_model",
                              "growth_sd_model", "first_yr_catch",
                              "n_age", "sel_type_f", "sel_basis_f"),
                            names(data))
  derived <- .opal_legacy_derived_fields(data)
  catch <- data$catch_obs_ysf
  codes <- which(catch < 0, arr.ind = FALSE)
  list(
    layout = list(data = .opal_legacy_shape(data), parameters = .opal_legacy_shape(parameters),
                  map_names = names(map)),
    levels = lapply(map, levels),
    columns = list(first_yr = data$first_yr,
                   cpue = if (is.data.frame(cpue))
                     as.list(cpue)[intersect(c("year", "month", "metric"), names(cpue))],
                   cpue_hash = .opal_legacy_hash_cpue(cfg),
                   index_order = unique(c(.opal_legacy_index_names(
                     max(c(data$n_index, length(parameters$log_cpue_q), 1L))),
                     unique(cfg$data$indices$index)))),
    values = list(hash = .opal_legacy_hash_values(cfg), parameters = parameters,
                  data = data[value_fields], bounds = bounds, random = random,
                  phases = phases, map = map),
    derived = list(hash = .opal_legacy_hash_derived(cfg), data = data[derived]),
    catch = list(hash = .opal_legacy_hash_catch(cfg), cells = codes, values = catch[codes]),
    weights = list(hash = .opal_legacy_hash_weights(cfg), present = !is.null(data$lambdas),
                   lambdas = data$lambdas))
}

# The adapter (CONFIG-SPEC 8.1, 8.3) ------------------------------------------------------

# The 0.2.0 inputs of a configuration: list(data, parameters, map, bounds,
# random, phases) for opal_obj(). Internal and temporary (removed in stage
# 1b). Fields are derived from the tables; the legacy record, when present,
# restores the source's layout and engine-unused columns, and its values
# while the rows they came from are unchanged. opal_setup() has checked the
# configuration's structure (.opal_config_check()).
.opal_adapter <- function(cfg, on_context = NULL) {
  .opal_adapter_supported(cfg)
  cfg <- .opal_fill_default_fecundity(cfg)
  record <- cfg$legacy
  ctx <- .opal_adapter_context(cfg)
  # The caller may keep what the context says of the model (opal_setup() keeps each fleet's
  # selectivity version for the fit outputs, so that it is derived once).
  if (is.function(on_context)) on_context(ctx)
  dt <- ctx$dt

  # Parameters, map, bounds, random effects and phases from the table.
  pars <- .opal_adapter_parameters(cfg, ctx, record)
  # The record's composition fields apply while their rows are unchanged:
  # prep_lf_data() and prep_wf_data() then do not run.
  derived_ok <- .opal_compositions_as_imported(cfg)
  data <- .opal_adapter_data(cfg, ctx, pars, compositions = !derived_ok)

  recomputed <- character()
  if (!is.null(record)) {
    if (.opal_legacy_unchanged(record$values$hash, .opal_legacy_hash_values, cfg)) {
      v <- record$values
      # The recorded map is the source's. A dispersion row setup maps off
      # (a fleet left out through `use`, at import or since) is not in it, so
      # the parameters are then built from the table, as when it changed.
      if (!any(.opal_setup_unused_dispersion(cfg))) {
        pars$parameters <- v$parameters
        pars$map <- v$map
        pars$bounds <- v$bounds
        pars$random <- v$random
        pars$phases <- v$phases
      }
      data[names(v$data)] <- v$data
    } else {
      recomputed <- c(recomputed, "parameters")
    }
    if (derived_ok) {
      drop <- setdiff(.opal_legacy_derived_fields(data), names(record$derived$data))
      data[drop] <- NULL
      data[names(record$derived$data)] <- record$derived$data
    } else {
      recomputed <- c(recomputed, "compositions")
    }
    if (.opal_legacy_unchanged(record$catch$hash, .opal_legacy_hash_catch, cfg) &&
        length(record$catch$cells)) {
      data$catch_obs_ysf[record$catch$cells] <- record$catch$values
    }
    if (!is.null(record$weights)) {
      if (.opal_legacy_unchanged(record$weights$hash, .opal_legacy_hash_weights, cfg)) {
        data$lambdas <- if (isTRUE(record$weights$present)) record$weights$lambdas
      } else if (isTRUE(record$weights$present)) {
        recomputed <- c(recomputed, "weights")
      }
    }
    if (length(recomputed)) {
      what <- .opal_capitalise(.opal_enumerate(tolower(recomputed)))
      .opal_inform("setup_legacy_recomputed", sprintf(
        "%s changed since import: their engine inputs are recomputed from the tables.", what))
    }
    # The source's first_yr (the engine counts first_yr_catch from it), and
    # first_yr_catch from the table's first_catch_step on that scale.
    data$first_yr <- record$columns$first_yr %||% data$first_yr
    if (!is.null(data$first_yr)) {
      data$last_yr <- data$first_yr + data$n_year - 1
      data$years <- seq(data$first_yr, by = 1, length.out = data$n_year)
      data$first_yr_catch <- .opal_setting(cfg, "first_catch_step") + data$first_yr - 1
    }
    # Engine-unused cpue columns, while the index rows are unchanged (else
    # the tables' calendar year, month and "cpue").
    if (!is.null(record$columns$cpue) && nrow(data$cpue_data) &&
        .opal_legacy_unchanged(record$columns$cpue_hash, .opal_legacy_hash_cpue, cfg)) {
      for (column in names(record$columns$cpue)) {
        value <- record$columns$cpue[[column]]
        if (length(value) == nrow(data$cpue_data)) data$cpue_data[[column]] <- value
      }
    }
    # Fields the source did not have, at the engine's defaults.
    data <- .opal_legacy_drop_defaults(data, record$layout$data)
    # Layout: names, order, storage modes and attributes.
    data <- .opal_legacy_apply_shape(data, record$layout$data)
    pars$parameters <- .opal_legacy_apply_shape(pars$parameters, record$layout$parameters)
    if (!is.null(record$layout$map_names) && setequal(record$layout$map_names, names(pars$map)))
      pars$map <- pars$map[record$layout$map_names]
  }
  .opal_adapter_dm_message(data, pars, cfg, ctx, stored = derived_ok)
  if (derived_ok) {
    lik <- cfg$likelihood
    for (type in c("length", "weight")) {
      off <- lik$target[lik$component == paste0(type, "_composition") & !lik$use]
      .opal_truncate_warning_stored(data, if (type == "length") "lf" else "wf",
                                    ifelse(ctx$fleets %in% off, NA, ctx$fleets))
    }
  }
  pars$data <- data
  pars[c("data", "parameters", "map", "bounds", "random", "phases")]
}

# Optional 0.2.0 fields the source did not have, dropped when they hold the
# value the engine assumes without them.
.opal_legacy_drop_defaults <- function(data, shape) {
  source_names <- shape$attributes$names
  if (is.null(source_names)) return(data)
  extra <- setdiff(names(data), source_names)
  grid <- function(start, width, n) start + (seq_len(n) - 1) * width
  default <- list(
    n_index = function(x) isTRUE(x == 1),
    min_age = function(x) isTRUE(x == 1),
    len_lower = function(x) isTRUE(all.equal(x, grid(data$len_bin_start, data$len_bin_width,
                                                      data$n_len))),
    len_upper = function(x) isTRUE(all.equal(x, grid(data$len_bin_start, data$len_bin_width,
                                                      data$n_len) + data$len_bin_width)),
    len_mid = function(x) isTRUE(all.equal(x, grid(data$len_bin_start, data$len_bin_width,
                                                    data$n_len) + data$len_bin_width / 2)),
    removal_switch_f = function(x) all(x == 0L),
    priors = function(x) !length(x))
  for (name in intersect(extra, names(default))) {
    if (default[[name]](data[[name]])) data[[name]] <- NULL
  }
  k <- match("cpue_data", source_names)
  cpue_shape <- if (is.na(k)) NULL else shape$children[[k]]
  if (is.data.frame(data$cpue_data) && "index" %in% names(data$cpue_data) &&
      !is.null(cpue_shape) && !("index" %in% cpue_shape$attributes$names) &&
      all(data$cpue_data$index == 1L)) {
    data$cpue_data$index <- NULL
  }
  data
}

# What this engine runs (CONFIG-SPEC 9.5), for the adapter. opal_setup()
# (#243) owns the full validation; the adapter stops on what it cannot
# write.
.opal_adapter_supported <- function(cfg) {
  stage <- function(id, what, n, title) {
    .opal_abort(id, sprintf(
      "%s is not available on this engine until stage %s (%s); the configuration is kept and will run then.",
      what, n, title))
  }
  if (.opal_setting(cfg, "catch_method") != "harvest_rate") {
    stage("stage_catch_method", sprintf("catch_method \"%s\"", .opal_setting(cfg, "catch_method")),
          if (.opal_setting(cfg, "catch_method") == "pope") 6 else 10, "catch methods")
  }
  tm <- cfg$timing
  if (any(tm$process %in% c("catch", "index", "composition") & tm$fraction != 0)) {
    stage("stage_observation_timing", "Catch or observation timing other than the step start",
          6, "data-driven timing")
  }
  if (any(!is.na(tm$fraction_end))) {
    stage("stage_catch_interval", "Catch intervals (fraction_end)", 10, "continuous F")
  }
  sp <- tm[tm$process == "spawning", , drop = FALSE]
  if (nrow(cfg$spawning) != 1L || cfg$spawning$output[1] != "spawning_potential" ||
      cfg$spawning$share[1] != 1 || any(sp$fraction != 1) || nrow(cfg$recruitment) != 1L ||
      cfg$recruitment$fraction != 1 || cfg$recruitment$delay != 0L ||
      cfg$recruitment$deviations != "per_step") {
    stage("stage_spawning", "Spawning or recruitment other than the legacy rows", 7,
          "spawning and recruitment")
  }
  if (nrow(cfg$partitions) != 1L) {
    stage("stage_sex", "More than one partition", "11a", "partitions")
  }
  if (any(cfg$versions$deviation != "none")) {
    stage("stage_deviations", "Deviations on versions", 5, "deviations")
  }
  if (.opal_setting(cfg, "initial_state") != "equilibrium") {
    stage("stage_initial_state", "An initial state other than equilibrium", 9,
          "initial states")
  }
  if (nrow(cfg$data$compositions) && any(!is.na(cfg$data$compositions$sex))) {
    stage("stage_sex", "Compositions by sex", "11a", "partitions")
  }
  invisible(TRUE)
}

# Why the 0.2.0 engine cannot run a configuration that the new engine will run
# (dev/ENGINE-SPEC.md section 3.3): opal_setup() accepts it with `inputs` NULL, and
# opal_obj() stops. Goes with the 0.2.0 engine (#309).
.opal_adapter_limits <- function(cfg) {
  n_age <- .opal_setting(cfg, "n_age")
  n_len <- .opal_setting(cfg, "length_bin_count")
  if (is.null(n_len)) return("it has no length bins")
  # 0.2.0 tells age from length by a vector's length (resolve_bio_vector()).
  at_length <- .opal_vectors_at_length(cfg)
  # 0.2.0 takes weight samples through a weight grid of the model. Under the legacy preset
  # a missing grid stays the adapter's error (`setup_bins`): the model of that preset is
  # 0.2.0's. With engine = "event_walk" such a model is set up, without that grid.
  grid <- c("weight_bin_start", "weight_bin_width", "weight_bin_count")
  c(if (!is.null(n_age) && n_age == n_len && length(at_length)) {
      sprintf("biology vectors at length (%s) on a length grid with as many bins as there are age classes (%d)",
              .opal_enumerate(at_length), as.integer(n_age))
    },
    if (!all(cfg$recruitment$deviations %in% "per_step")) {
      sprintf("the setting deviations = \"%s\" of recruitment()",
              setdiff(cfg$recruitment$deviations, "per_step")[1L])
    },
    # 0.2.0 counts the ages of growth from one step.
    if (.opal_first_growth_age(cfg) != 1) {
      sprintf("the setting min_age = %s", format(.opal_setting(cfg, "min_age")))
    },
    if (.opal_length_grid_tails(cfg) != "renormalise") {
      sprintf("the setting length_grid_tails = \"%s\"", .opal_length_grid_tails(cfg))
    },
    if (.opal_catchability_unit(cfg) != "centred") {
      sprintf("the setting catchability_unit = \"%s\"", .opal_catchability_unit(cfg))
    } else if (.opal_average_acts(cfg)) {
      "the setting average_catchability = \"yes\""
    },
    if (!identical(.opal_setting(cfg, "preset"), "legacy") &&
          any(cfg$data$compositions$type == "weight") && !all(grid %in% cfg$settings$setting)) {
      sprintf("weight compositions without the settings %s", .opal_enumerate(grid))
    })
}

# Positions, versions and the 0.2.0 indices of a configuration.
.opal_adapter_context <- function(cfg) {
  fleets <- cfg$data$fleets$fleet
  indices <- unique(cfg$data$indices$index)
  # An import keeps the source's index numbering (whatever order its rows
  # are in), so the record's per-index values stay with their series.
  recorded <- cfg$legacy$columns$index_order
  if (!is.null(recorded) && all(indices %in% recorded)) indices <- recorded[recorded %in% indices]
  cal <- cfg$calendar
  dt <- .opal_setting(cfg, "dt")
  versions <- cfg$versions
  vm <- cfg$version_map
  one_version <- function(quantity, target) {
    row <- which(vm$quantity == quantity & vm$target %in% target)
    # One row for every step and partition, the usual case, needs no lookup.
    if (length(row) == 1L && is.na(vm$step[row]) && is.na(vm$month[row]) &&
        vm$group[row] == .opal_default_group) return(vm$version[row])
    v <- unique(.opal_version_lookup(cfg, quantity, target)$version)
    if (length(v) != 1L) {
      .opal_abort("stage_versions", sprintf(
        "Several %s versions for '%s' are not available on this engine until stage %s (varying quantities); the configuration is kept and will run then.",
        quantity, if (is.na(target)) "the population" else target,
        if (grepl("^selectivity", quantity)) "5" else "8"))
    }
    v
  }
  form_of <- function(quantity, version) {
    versions$form[versions$quantity == quantity & versions$version == version][1]
  }
  # Selectivity: the active component of each fleet.
  sel_quantity <- sel_version <- sel_form <- character(length(fleets))
  for (f in seq_along(fleets)) {
    vl <- one_version("selectivity_length", fleets[f])
    va <- one_version("selectivity_age", fleets[f])
    fl <- form_of("selectivity_length", vl)
    fa <- form_of("selectivity_age", va)
    if (fl != "none" && fa != "none") {
      .opal_abort("stage_versions", sprintf(
        "Length and age selectivity both active for '%s' is not available on this engine until stage 5 (selectivity); the configuration is kept and will run then.",
        fleets[f]))
    }
    # Not both "none": .opal_setup_check_fleet_selectivity().
    active_age <- fl == "none"
    sel_quantity[f] <- if (active_age) "selectivity_age" else "selectivity_length"
    sel_version[f] <- if (active_age) va else vl
    sel_form[f] <- if (active_age) fa else fl
    if (!(sel_form[f] %in% .opal_option_codes("sel_type_f"))) {
      .opal_abort("setup_option", sprintf(
        "Selectivity form '%s' of '%s' is not available on this engine.", sel_form[f], fleets[f]))
    }
  }
  # Catchability: each index's versions, by step. Several versions of one
  # index become separate 0.2.0 indices (gap U1): identical while the index
  # observation terms are fixed and the weights equal.
  splits <- list()
  index_of_step <- list()
  for (i in indices) {
    lk <- .opal_version_lookup(cfg, "catchability", i)
    vs <- unique(lk$version)
    for (v in vs) {
      if (form_of("catchability", v) != "estimated") {
        .opal_abort("setup_option", sprintf(
          "Catchability form '%s' of '%s' is not available on this engine.",
          form_of("catchability", v), i))
      }
    }
    splits[[i]] <- data.frame(index = rep(i, length(vs)), version = vs,
                              stringsAsFactors = FALSE)
    index_of_step[[i]] <- lk$version
  }
  split <- if (length(splits)) do.call(rbind, unname(splits)) else
    data.frame(index = character(), version = character(), stringsAsFactors = FALSE)
  row.names(split) <- NULL
  pool <- .opal_default_pool
  stock_version <- one_version("stock_recruit", cfg$spawning$pool[1])
  base_version <- list()
  # Quantities reserved for later stages are not written: opal_setup() rejects
  # them by stage, except retention "none" (all retained), which is 0.2.0's
  # model and has per-fleet versions (#243, C10).
  for (q in unique(versions$quantity[!(versions$quantity %in%
                                         c("selectivity_length", "selectivity_age",
                                           "catchability", "stock_recruit",
                                           setdiff(.opal_form_quantities(),
                                                   .opal_form_quantities(reserved = FALSE))))])) {
    base_version[[q]] <- one_version(q, NA_character_)
  }
  n_age <- .opal_setting(cfg, "n_age")
  min_age <- .opal_first_age(cfg)
  km <- cfg$parameters$index[.opal_rows_in_use(cfg, "growth_k_multiplier")]
  k_mult_ages <- if (length(km)) .opal_k_multiplier_ages(km, .opal_first_growth_age(cfg))
  list(fleets = fleets, n_fishery = length(fleets), indices = indices,
       index_split = split, index_of_step = index_of_step,
       sel_quantity = sel_quantity, sel_version = sel_version, sel_form = sel_form,
       stock_version = stock_version, base_version = base_version,
       cal = cal, dt = dt, n_year = nrow(cal), n_age = n_age, min_age = min_age,
       k_mult_ages = k_mult_ages, sel_grids = .opal_sel_grids(cfg))
}

# The parameters table as the adapter reads it: 0.2.0 holds the composition
# dispersion (log_lf_tau, log_wf_tau) for every fleet whenever there are
# compositions of that type, so fleets without a row (multinomial, after
# weights() removed it) get 1 (0 on the log scale), fixed, as get_map() does.
.opal_adapter_parameter_table <- function(cfg, ctx) {
  pt <- cfg$parameters
  comps <- cfg$data$compositions
  for (type in c("length", "weight")) {
    parameter <- paste0(type, "_comp_theta")
    has <- pt$parameter == parameter
    if (!any(comps$type == type) && !any(has)) next
    missing <- setdiff(ctx$fleets, pt$target[has])
    if (!length(missing)) next
    pt <- rbind(pt, .opal_parameter_rows("composition_dispersion", parameter,
                                         rep(1, length(missing)), ctx$dt, target = missing,
                                         origin = "preset"))
  }
  # Initial F: a fleet with no positive catch in the model years needs no row
  # (the verb writes the fisheries'); the engine's own value (1e-8, fixed)
  # fills it. A fleet with catch and no row stays missing and is reported.
  has <- pt$parameter == "initial_f"
  if (any(has)) {
    missing <- setdiff(ctx$fleets, pt$target[has])
    missing <- setdiff(missing, .opal_setup_fished_fleets(cfg, missing))
    if (length(missing)) {
      pt <- rbind(pt, .opal_parameter_rows(
        "initial_state", "initial_f",
        .opal_parameter_from_engine(rep(log(1e-8), length(missing)), "initial_f", ctx$dt), ctx$dt,
        target = missing, origin = "preset"))
    }
  }
  # A dispersion row of a fleet whose likelihood rows are all use = FALSE is
  # not estimated (setup_dispersion_unused).
  pt$estimate <- .opal_setup_effective_estimate(cfg, pt)
  row.names(pt) <- NULL
  pt
}

# The length of a parameter in the source's parameter list (the record's
# layout), or NULL.
.opal_legacy_recorded_length <- function(record, name) {
  shape <- record$layout$parameters
  if (is.null(shape)) return(NULL)
  k <- match(name, shape$attributes$names)
  if (is.na(k)) return(NULL)
  as.integer(shape$children[[k]]$length)
}

# init_from()'s size check (legacy_shape): every element of `values` with
# another size than the configuration's, in one error.
.opal_legacy_check_shapes <- function(values, ctx) {
  noun <- function(name) {
    switch(name,
           log_cpue_q = , cpue_creep = , log_cpue_tau = , log_cpue_omega =
             "index series (one per catchability version after a seasonal or block split)",
           log_lf_tau = , log_wf_tau = , log_init_F_f = , par_sel = "fleets",
           rdev_y = "steps", init_rdev_a = "age classes", log_k_mult = "multiplier ages",
           "values")
  }
  bad <- vapply(values[intersect(names(values), .opal_legacy_parameter_order)], function(x) {
    !is.numeric(x) || anyNA(x)
  }, logical(1))
  if (any(bad)) {
    .opal_abort("legacy_argument", sprintf(
      "init_from(): %s must be numbers without NA.",
      .opal_enumerate(sprintf("`%s`", names(bad)[bad]))))
  }
  problems <- character()
  dims <- function(x) paste(if (is.null(dim(x))) length(x) else dim(x), collapse = " x ")
  for (name in intersect(names(values), .opal_legacy_parameter_order)) {
    given <- values[[name]]
    n <- length(as.vector(given))
    expected <- .opal_legacy_size(name, ctx)
    if (length(expected) != 1L || is.na(expected)) {
      problems <- c(problems, sprintf(
        "`%s` cannot be placed: the configuration does not say how many %s it has (set it with biology() or setting())",
        name, noun(name)))
      next
    }
    if (name == "par_sel") {
      # A matrix of fleets x 6 slots; a vector of the right length is read in
      # that order. A transposed or reshaped array of the same size is not.
      want <- c(ctx$n_fishery, .opal_legacy_sel_slots)
      bad <- if (is.null(dim(given))) n != prod(want) && n != 1L else !identical(as.integer(dim(given)), want)
      if (bad) {
        problems <- c(problems, sprintf(
          "`par_sel` has %s %s but the configuration needs a matrix of %d rows (fleets) x 6 (%d values)",
          dims(given), if (is.null(dim(given))) "values" else "(rows x columns)", want[1], prod(want)))
      }
      next
    }
    if (length(dim(given)) > 1L) {
      problems <- c(problems, sprintf(
        "`%s` has dimensions %s but is a vector of %d (%s)", name, dims(given), expected, noun(name)))
      next
    }
    if (expected == 0L) {
      if (n == 0L) next
      problems <- c(problems, sprintf("`%s` has %s value%s but the configuration has no %s", name,
                                      dims(given), if (n == 1L) "" else "s", noun(name)))
    } else if (n != 1L && n != expected) {
      problems <- c(problems, sprintf("`%s` has %s value%s but the configuration needs %d (%s)",
                                      name, dims(given), if (n == 1L) "" else "s", expected, noun(name)))
    }
  }
  if (length(problems)) {
    .opal_abort("legacy_shape", sprintf(
      "init_from(): %s. The fit came from a configuration of another size; rebuild it from this one, or slice the elements to it.",
      paste(problems, collapse = "; ")))
  }
  invisible(NULL)
}

# The number of elements of a 0.2.0 parameter for a configuration.
.opal_legacy_size <- function(name, ctx) {
  switch(name,
         log_cpue_q = , cpue_creep = , log_cpue_tau = , log_cpue_omega = nrow(ctx$index_split),
         log_lf_tau = , log_wf_tau = , log_init_F_f = ctx$n_fishery,
         rdev_y = ctx$n_year, init_rdev_a = ctx$n_age,
         par_sel = ctx$n_fishery * .opal_legacy_sel_slots,
         log_k_mult = length(ctx$k_mult_ages), 1L)
}

# The map of a parameter's elements: a factor (NA when fixed), or NULL when every
# element is estimated by itself. Rows with one `share` label are one level, and
# so are elements that one row serves (`row`, its number). `recorded`: the level
# order to keep when the labels are the same. Also used by R/engine-inputs.R.
.opal_parameter_map <- function(estimate, share, row, recorded = NULL) {
  if (all(estimate) && all(is.na(share)) && !anyDuplicated(row)) return(NULL)
  label <- ifelse(estimate, share, NA_character_)
  fresh <- estimate & is.na(share)
  whole <- suppressWarnings(as.numeric(unique(label[!is.na(label)])))
  next_label <- max(c(0, whole[is.finite(whole) & whole == round(whole)]))
  label[fresh] <- as.character(next_label + match(row[fresh], unique(row[fresh])))
  levels <- unique(label[!is.na(label)])
  if (!is.null(recorded) && setequal(recorded, levels)) {
    levels <- recorded
  } else {
    num <- suppressWarnings(as.numeric(levels))
    if (length(levels) && all(is.finite(num) & num == round(num))) levels <- levels[order(num)]
  }
  factor(label, levels = levels)
}

# Whether a parameter is a random effect. A random flag on a fixed row is ignored
# when estimated rows exist (#338); a parameter fixed throughout and flagged random
# still is one. Also used by R/engine-inputs.R.
.opal_parameter_random <- function(estimate, random, parameter) {
  flagged <- random[estimate]
  if (any(random) && length(flagged) && any(flagged) && !all(flagged)) {
    .opal_abort("stage_random_effects", sprintf(
      "Random effects on some elements of '%s' only are not available on this engine (not scheduled; 0.2.0 integrates out whole parameters); the configuration is kept.",
      parameter))
  }
  any(random) && (!length(flagged) || any(flagged))
}

# Parameter list, map, bounds, random effects and phases from the table.
.opal_adapter_parameters <- function(cfg, ctx, record) {
  pt <- .opal_adapter_parameter_table(cfg, ctx)
  dt <- ctx$dt
  if (any(pt$group != .opal_default_group)) {
    .opal_abort("stage_sex", paste0(
      "Parameters by partition group are not available on this engine until stage 11a ",
      "(partitions); the configuration is kept and will run then."))
  }
  key <- function(quantity, parameter, version, target, index) {
    paste(quantity, parameter, version, target, index, sep = "\r")
  }
  row_key <- key(pt$quantity, pt$parameter, pt$version, pt$target, pt$index)
  engine <- .opal_parameter_spec$engine[match(unique(pt$parameter), .opal_parameter_spec$parameter)]
  names_present <- intersect(.opal_legacy_parameter_order, engine)
  # Without index observations there is no 0.2.0 index: rows of the
  # per-index parameters (left from a removed series) are not written.
  if (!nrow(ctx$index_split)) {
    names_present <- setdiff(names_present, c("log_cpue_q", "cpue_creep", "log_cpue_tau",
                                              "log_cpue_omega"))
  }
  order <- record$layout$parameters$attributes$names
  if (!is.null(order) && setequal(order, names_present)) names_present <- order
  n_index <- nrow(ctx$index_split)
  size <- function(name) .opal_legacy_size(name, ctx)
  parameters <- map <- list()
  lower <- upper <- list()
  random <- character()
  phase_list <- list()
  # Labels of estimated rows without a share: fresh labels shared by every
  # element the row serves (a mirrored version's slots, gap A1).
  for (name in names_present) {
    spec <- .opal_legacy_spec(name)
    n <- size(name)
    lay <- .opal_legacy_slots(name, n, ctx)
    i <- match(key(lay$quantity, spec$parameter, lay$version, lay$target, lay$index), row_key)
    if (anyNA(i)) {
      j <- which(is.na(i))[1]
      .opal_abort("setup_parameter_value", sprintf(
        "Parameter '%s' (%s%s, element %d) is missing from the parameters table.",
        spec$parameter, if (is.na(lay$version[j])) "" else paste0("version '", lay$version[j], "'"),
        if (is.na(lay$target[j])) "" else paste0("target '", lay$target[j], "'"), lay$index[j]))
    }
    r <- pt[i, , drop = FALSE]
    # Selectivity rows are in natural units (CONFIG-SPEC 5.12a): converted
    # on their version's grid, slot by slot.
    sel <- if (name == "par_sel") .opal_adapter_selectivity(cfg, ctx, r) else NULL
    value <- if (is.null(sel)) .opal_parameter_to_engine(r$init, spec$parameter, dt) else sel$init
    if (name == "par_sel") value <- matrix(value, ctx$n_fishery, .opal_legacy_sel_slots)
    parameters[[name]] <- value
    # Map: share labels, fresh labels per row, NA when fixed.
    map[[name]] <- .opal_parameter_map(r$estimate, r$share, i, record$levels[[name]])
    label <- if (is.null(map[[name]])) rep(NA_character_, n) else as.character(map[[name]])
    # A per-index parameter the source recycled from one value is written as
    # one value again while every index's row is the same element (one
    # share, or all fixed, with equal values and priors): the same objective,
    # and its prior counted once, as in the source.
    if (spec$quantity[[1]][1] %in% c("catchability", "index_observation") && n > 1L &&
        identical(.opal_legacy_recorded_length(record, name), 1L) &&
        length(unique(label)) == 1L && (!is.na(label[1]) || length(unique(value)) == 1L) &&
        nrow(unique(r[c("prior", "prior_par1", "prior_par2", "prior_lambda", "lower",
                        "upper")])) == 1L) {
      # Rows of one estimated element are one value: the first row's (a
      # shared element has one start, as RTMB would otherwise average them).
      parameters[[name]] <- value[1]
      r <- r[1, , drop = FALSE]
      label <- label[1]
      n <- 1L
      if (!is.null(map[[name]])) {
        map[[name]] <- if (is.na(label) || !is.null(record$levels[[name]])) {
          factor(label, levels = levels(map[[name]]))
        } else NULL
      }
    }
    # Bounds per active (fixed-effect) element, engine scale: opal_obj()'s
    # bounds cover obj$par, which holds no random effects.
    lo <- if (is.null(sel)) .opal_parameter_to_engine(r$lower, spec$parameter, dt) else sel$lower
    hi <- if (is.null(sel)) .opal_parameter_to_engine(r$upper, spec$parameter, dt) else sel$upper
    act <- if (is.null(map[[name]])) seq_len(n) else
      match(levels(map[[name]]), as.character(map[[name]]))
    # Decided once, before the bounds: a fixed-effect parameter keeps its bounds.
    is_random <- .opal_parameter_random(r$estimate, r$random, spec$parameter)
    if (!is_random) {
      lower[[name]] <- lo[act]
      upper[[name]] <- hi[act]
    } else {
      if (any(lo != spec$engine_lower | hi != spec$engine_upper)) {
        .opal_inform("setup_legacy_random_bounds", sprintf(
          "Bounds of '%s' are not used: it is a random effect, and the engine bounds fixed effects only.",
          spec$parameter))
      }
      random <- c(random, name)
    }
    if (any(!is.na(r$phase) & r$phase > 1L)) {
      ph <- ifelse(!r$estimate, NA_integer_, ifelse(is.na(r$phase), 1L, r$phase))
      phase_list[[name]] <- if (name == "par_sel") {
        matrix(ph, ctx$n_fishery, .opal_legacy_sel_slots)
      } else ph
    }
  }
  # Bounds: NULL (get_bounds()) when every active bound is 0.2.0's.
  default <- TRUE
  for (name in names(lower)) {
    spec <- .opal_legacy_spec(name)
    if (any(lower[[name]] != spec$engine_lower) || any(upper[[name]] != spec$engine_upper)) {
      default <- FALSE
    }
  }
  bounds <- if (default) NULL else
    data.frame(lower = unlist(lower, use.names = FALSE), upper = unlist(upper, use.names = FALSE))
  phases <- NULL
  if (nrow(cfg$phases)) {
    ph <- cfg$phases
    phases <- lapply(sort(unique(ph$phase)), function(k) {
      rows <- ph[ph$phase == k, , drop = FALSE]
      out <- list()
      for (name in unique(.opal_parameter_spec$engine[match(rows$parameter,
                                                             .opal_parameter_spec$parameter)])) {
        if (is.null(map[[name]]) && is.null(parameters[[name]])) next
        spec <- .opal_legacy_spec(name)
        # The written parameter's length (a recycled per-index value written
        # as one value has one phase entry).
        n <- length(parameters[[name]])
        lay <- .opal_legacy_slots(name, n, ctx)
        rk <- key(rows$quantity, rows$parameter, rows$version, rows$target, rows$index)
        j <- match(key(lay$quantity, spec$parameter, lay$version, lay$target, lay$index), rk)
        free <- ifelse(is.na(j), TRUE, rows$free[j])
        if (!is.null(map[[name]])) free[is.na(map[[name]])] <- NA
        out[[name]] <- free
      }
      out
    })
  } else if (length(phase_list)) {
    phases <- phase_list
  }
  list(parameters = parameters, map = map, bounds = bounds, random = random,
       phases = phases, k_mult_ages = ctx$k_mult_ages)
}

# The 0.2.0 data list from the tables.
.opal_adapter_data <- function(cfg, ctx, pars, compositions = TRUE) {
  dt <- ctx$dt
  cal <- ctx$cal
  s <- function(name) .opal_setting(cfg, name)
  pt <- cfg$parameters
  fleets <- ctx$fleets
  n_year <- nrow(cal)
  data <- list()
  min_age <- ctx$min_age
  data$age_a <- seq(min_age, by = 1, length.out = ctx$n_age)
  data$n_age <- ctx$n_age
  data$min_age <- min_age
  data$n_season <- 1
  data$n_fishery <- length(fleets)
  data$n_year <- n_year
  data$first_yr <- 1
  data$last_yr <- data$first_yr + n_year - 1
  data$years <- seq_len(n_year)
  data$first_yr_catch <- s("first_catch_step") + data$first_yr - 1
  data$len_bin_start <- s("length_bin_start")
  data$len_bin_width <- s("length_bin_width")
  data$n_len <- s("length_bin_count")
  # Catch per step and fleet (fraction 0), converted to the model's units.
  units <- cfg$data$fleets$units
  code <- rep(1, length(fleets))
  code[!is.na(units) & (units == "numbers" |
                          vapply(units, function(u) !is.na(u) && !(u %in% c("weight", "numbers")) &&
                                   .opal_unit_dimension(u) == "count", logical(1)))] <- 2
  data$catch_units_f <- code
  catch <- .opal_catch_steps(cfg)
  c3 <- array(0, c(n_year, 1L, length(fleets)))
  if (nrow(catch)) {
    f <- match(catch$fleet, fleets)
    value <- catch$value
    for (u in setdiff(units[f], c(NA, "weight", "numbers"))) {
      k <- which(units[f] == u)
      value[k] <- if (.opal_unit_dimension(u) == "mass") {
        .opal_unit_to_biomass(value[k], u, s("mass_units"), s("count_units"))
      } else .opal_unit_convert(value[k], u, s("count_units"))
    }
    for (k in seq_along(value)) c3[catch$step[k], 1L, f[k]] <- c3[catch$step[k], 1L, f[k]] + value[k]
  }
  data$catch_obs_ysf <- c3
  # Indices.
  lik <- cfg$likelihood
  idx_rows <- lik[lik$component == "index", , drop = FALSE]
  data$cpue_switch <- if (any(idx_rows$use) && nrow(cfg$data$indices)) 1 else 0
  data$n_index <- nrow(ctx$index_split)
  data$cpue_data <- .opal_adapter_cpue(cfg, ctx)
  # Biology and growth from the parameters table.
  field <- function(name) {
    spec <- .opal_legacy_spec(name)
    r <- pt[pt$parameter == spec$parameter, , drop = FALSE]
    # The version version_map selects (an unused version is not read).
    version <- ctx$base_version[[spec$quantity[[1]][1]]]
    if (!is.null(version)) r <- r[!is.na(r$version) & r$version == version, , drop = FALSE]
    if (!nrow(r)) return(NULL)
    r <- r[order(r$index), , drop = FALSE]
    .opal_parameter_to_engine(r$init, spec$parameter, dt)
  }
  for (name in .opal_legacy_data_fields) {
    v <- field(name)
    if (!is.null(v)) data[[name]] <- if (name %in% c("A1", "A2")) .opal_whole_steps(v) else v
  }
  if (!is.null(pars$k_mult_ages)) data$k_mult_ages <- as.integer(pars$k_mult_ages)
  if (s("growth_plus_group") == "ss3_approximation") data$growth_plus_group_adjust <- TRUE
  versions <- cfg$versions
  growth <- ctx$base_version$growth
  if (!is.null(growth)) {
    form <- versions$form[versions$quantity == "growth" & versions$version == growth][1]
    codes <- .opal_form_codes("growth")
    if (!(form %in% names(codes))) {
      .opal_abort("setup_option", sprintf(
        "Growth form '%s' is not available on this engine.", form))
    }
    if (form != "von_bertalanffy") data$growth_model <- codes[[form]]
  }
  gv <- ctx$base_version$growth_variability
  if (!is.null(gv)) {
    form <- versions$form[versions$quantity == "growth_variability" & versions$version == gv][1]
    if (form != "cv") data$growth_sd_model <- form
    # Only where it matters, so that the data of other models are those of 0.2.0.
    if (form == "cv" && .opal_growth_cv_outside(cfg) == "held" &&
          .opal_growth_has_outside(data$A1, data$A2, ctx$n_age, s("growth_plus_group"),
                                   length(data$k_mult_ages))) {
      data$growth_cv_hold <- TRUE
    }
  }
  data$sel_type_f <- match(ctx$sel_form, .opal_option_codes("sel_type_f"))
  if (any(ctx$sel_quantity == "selectivity_age")) {
    data$sel_basis_f <- ifelse(ctx$sel_quantity == "selectivity_age", 2L, 1L)
  }
  data$priors <- .opal_adapter_priors(cfg, ctx, pars)
  data <- .opal_adapter_lambdas(data, cfg, ctx)
  # Weight grid (legacy preset).
  if (!is.null(s("weight_bin_start"))) {
    data$wt_bin_start <- s("weight_bin_start")
    data$wt_bin_width <- s("weight_bin_width")
    data$n_wt <- s("weight_bin_count")
  }
  if (compositions) data <- .opal_adapter_compositions(data, cfg, ctx)
  # opal_setup()'s checks report a missing length grid first.
  .opal_fill_length_grid(data)
}

# cpue_data rows: one per index row, ordered by 0.2.0 index and then time.
.opal_adapter_cpue <- function(cfg, ctx) {
  ind <- cfg$data$indices
  empty <- data.frame(year = numeric(), month = numeric(), ts = integer(),
                      fishery = integer(), index = integer(), metric = character(),
                      units = numeric(), value = numeric(), se = numeric())
  if (!nrow(ind)) return(empty)
  tm <- cfg$timing[cfg$timing$process == "index", , drop = FALSE]
  key <- function(target, x) paste(target, x$year, x$month, x$season, sep = "\r")
  step <- tm$step[match(key(ind$index, ind), key(tm$target, tm))]
  keep <- !is.na(step)
  ind <- ind[keep, , drop = FALSE]
  step <- step[keep]
  split <- ctx$index_split
  version <- vapply(seq_len(nrow(ind)), function(k) ctx$index_of_step[[ind$index[k]]][step[k]],
                    character(1))
  pos <- match(paste(ind$index, version), paste(split$index, split$version))
  # Creep counts rows: an import keeps the order of its source while the index rows are unchanged,
  # also where a step has several. Other rows are in order of time, within a step too.
  o <- if (.opal_indices_as_imported(cfg) && all(keep)) seq_len(nrow(ind)) else
    order(pos, step, .opal_engine_midpoint(cfg, ind), ind$month, ind$season)
  ind <- ind[o, , drop = FALSE]
  units <- ind$units
  is_mass <- units == "weight" | vapply(units, function(u) !(u %in% c("weight", "numbers")) &&
                                         .opal_unit_dimension(u) == "mass", logical(1))
  out <- data.frame(year = as.numeric(cfg$calendar$year[step[o]]),
                    month = as.numeric(ind$month), ts = as.integer(step[o]),
                    fishery = match(ind$fleet, ctx$fleets), index = as.integer(pos[o]),
                    metric = rep("cpue", nrow(ind)), units = ifelse(is_mass, 1, 2),
                    value = ind$value, se = ind$sd_log, stringsAsFactors = FALSE)
  # Creep counts rows of a 0.2.0 index: splitting a series changes it.
  pt <- cfg$parameters
  creep <- pt[pt$parameter == "index_creep", , drop = FALSE]
  for (i in unique(split$index[duplicated(split$index)])) {
    r <- creep[creep$target == i, , drop = FALSE]
    if (any(r$estimate | r$init != 0)) {
      .opal_abort("stage_versions", sprintf(
        "Index creep with several catchability versions of '%s' is not available on this engine until stage 8 (varying quantities); the configuration is kept and will run then.",
        i))
    }
  }
  out
}

# The engine slots of selectivity rows (`r`, one per element of par_sel):
# list(init, lower, upper). Rows of a version without a grid are an error
# (setup_selectivity_no_grid, reported by opal_setup()'s checks first).
.opal_adapter_selectivity <- function(cfg, ctx, r) {
  sc <- .opal_sel_context(cfg, r, ctx$sel_grids)
  if (anyNA(sc$s) || anyNA(sc$kind)) {
    .opal_abort("setup_selectivity_no_grid", sprintf(
      "Selectivity version '%s' needs a grid to convert natural units (at least two model length bins, or the age classes).",
      r$version[which(is.na(sc$s) | is.na(sc$kind))[1]]))
  }
  .opal_sel_rows_to_engine(r, sc)
}

# The engine prior of selectivity rows: list(type, par1, par2) on the slots,
# the placeholder of rows without a prior being the first prior's.
.opal_adapter_selectivity_priors <- function(cfg, ctx, r, has, first) {
  sc <- .opal_sel_context(cfg, r, ctx$sel_grids)
  cv <- .opal_sel_priors_to_engine(r, sc)
  if (any(cv$bad)) {
    j <- which(cv$bad)[1]
    .opal_abort("setup_prior", sprintf(
      "Prior on 'selectivity' is %s with no form for slot '%s' of version '%s' in stage 1a (use \"%s\").",
      r$prior[j], sc$slot[j], r$version[j], cv$want[j]))
  }
  list(type = "normal", par1 = ifelse(has, cv$par1, cv$par1[first]),
       par2 = ifelse(has, cv$par2, cv$par2[first]))
}

# The natural-unit rows of par_sel elements imported from the engine's
# slots `v` (`lo`, `hi` and `prior` as the source gives them, or NULL):
# list(init, lower, upper, transform, prior, clamped). Slots beyond the
# range of their natural unit are clamped together with their bounds and
# prior centre (CONFIG-SPEC 5.12a, "Engine values that do not invert"); a
# slot clamped is named in `clamped`.
.opal_import_selectivity <- function(lay, ctx, v, lo, hi, prior, estimate = rep(TRUE, length(v)),
                                        lambdas = list(prior = 1, prior_mapped_only = FALSE)) {
  k <- length(v)
  rows <- data.frame(quantity = lay$quantity, version = lay$version, index = lay$index,
                     stringsAsFactors = FALSE)
  sc <- .opal_sel_context(list(versions = ctx$versions), rows, ctx$sel_grids)
  if (anyNA(sc$s) || anyNA(sc$kind)) {
    .opal_abort("legacy_not_imported", paste0(
      "opal_from_legacy(): selectivity of '", lay$version[which(is.na(sc$s) | is.na(sc$kind))[1]],
      "' needs a parametric form and at least two model length bins (or the age classes) to be ",
      "written in natural units."))
  }
  nat <- function(x) .opal_sel_to_natural(rep_len(as.numeric(x), k), sc$kind, sc$mu, sc$s,
                                          clamp = TRUE)
  beyond <- .opal_sel_beyond(v, sc$kind)
  out <- list(init = nat(v), transform = vapply(sc$kind, function(z) .opal_sel_kinds[[z]]$transform,
                                                character(1), USE.NAMES = FALSE))
  if (!is.null(lo)) {
    lo <- rep_len(lo, k)
    hi <- rep_len(hi, k)
    beyond <- beyond | .opal_sel_beyond(lo, sc$kind) | .opal_sel_beyond(hi, sc$kind)
    out$lower <- nat(lo)
    out$upper <- nat(hi)
  } else {
    out$lower <- .opal_sel_to_natural(rep(-7, k), sc$kind, sc$mu, sc$s)
    out$upper <- .opal_sel_to_natural(rep(7, k), sc$kind, sc$mu, sc$s)
  }
  out$prior <- NULL
  if (!is.null(prior)) {
    if (!identical(prior$type, "normal")) {
      .opal_abort("legacy_not_imported", sprintf(
        "opal_from_legacy(): the %s prior on par_sel cannot be written in natural units (stage 1a reads normal priors on selectivity).",
        prior$type))
    }
    p1 <- rep_len(as.vector(prior$par1), k)
    p2 <- rep_len(as.vector(prior$par2), k)
    beyond <- beyond | .opal_sel_beyond(p1, sc$kind)
    out$prior <- list(
      prior = vapply(sc$kind, function(z) .opal_sel_kinds[[z]]$prior, character(1),
                     USE.NAMES = FALSE),
      par1 = nat(p1), par2 = p2 / .opal_sel_slope(sc$kind, sc$s), lambda = prior$lambda)
  }
  out$clamped <- paste(lay$version[beyond], lay$index[beyond], sep = "\r")
  # The prior term changes once the tables are recomputed when a clamped
  # slot's value moves and its prior does not move with it: the change in
  # -log density (normal on the engine slot) over the elements whose prior
  # counts (all of them, or the estimated ones under prior_mapped_only),
  # times the prior's weight and lambdas$prior.
  out$off_centre <- 0L
  out$off_change <- 0
  if (!is.null(prior)) {
    c0 <- rep_len(as.vector(prior$par1), k)
    s1 <- rep_len(as.vector(prior$par2), k)
    w <- rep_len(as.numeric(prior$lambda %||% 1), k) * (lambdas$prior %||% 1)
    counts <- if (isTRUE(lambdas$prior_mapped_only)) estimate %in% TRUE else rep(TRUE, k)
    xc <- .opal_sel_clamp(v, sc$kind)
    c1 <- .opal_sel_clamp(c0, sc$kind)
    moved <- (.opal_sel_beyond(v, sc$kind) | .opal_sel_beyond(c0, sc$kind)) & counts
    change <- w * (((xc - c1)^2 - (v - c0)^2) / (2 * s1^2))
    off <- moved & !.opal_sel_beyond(c0, sc$kind) & .opal_sel_beyond(v, sc$kind)
    out$off_centre <- sum(off)
    out$off_change <- sum(change[moved])
  }
  out
}

# 0.2.0 prior entries from the prior columns: one per parameter with a prior,
# in parameter-list order, `index` its position in the list.
.opal_adapter_priors <- function(cfg, ctx, pars) {
  pt <- .opal_adapter_parameter_table(cfg, ctx)
  out <- list()
  dt <- ctx$dt
  key <- function(quantity, parameter, version, target, index) {
    paste(quantity, parameter, version, target, index, sep = "\r")
  }
  row_key <- key(pt$quantity, pt$parameter, pt$version, pt$target, pt$index)
  for (k in seq_along(pars$parameters)) {
    name <- names(pars$parameters)[k]
    spec <- .opal_legacy_spec(name)
    value <- pars$parameters[[name]]
    lay <- .opal_legacy_slots(name, length(value), ctx)
    r <- pt[match(key(lay$quantity, spec$parameter, lay$version, lay$target, lay$index),
                  row_key), , drop = FALSE]
    if (all(r$prior == "none")) next
    # 0.2.0 takes one prior type per parameter. Elements without a prior
    # (e.g. a fleet whose selectivity form() reset) get the type with weight
    # 0, at the first prior element's parameters (a placeholder valid for it).
    has <- r$prior != "none"
    types <- unique(r$prior[has])
    # Selectivity priors are of one family per slot kind, all normal on the
    # engine slot.
    if (name == "par_sel") types <- "normal"
    if (length(types) != 1L) {
      .opal_abort("setup_prior", sprintf(
        "Prior on '%s' is %s with different types across its elements; this engine takes one prior type per parameter.",
        spec$parameter, .opal_enumerate(types)))
    }
    first <- which(has)[1]
    par1_table <- ifelse(has, r$prior_par1, r$prior_par1[first])
    par2_table <- ifelse(has, r$prior_par2, r$prior_par2[first])
    lambda <- ifelse(has, r$prior_lambda, 0)
    conv <- if (name == "par_sel") {
      .opal_adapter_selectivity_priors(cfg, ctx, r, has, first)
    } else {
      .opal_prior_to_engine(types, par1_table, par2_table, spec$parameter, dt)
    }
    if (is.null(conv)) {
      .opal_abort("setup_prior", sprintf(
        "Prior on '%s' is %s with no form on its estimation scale.", spec$parameter, types))
    }
    par1 <- conv$par1
    if (is.matrix(value)) par1 <- matrix(par1, nrow(value), ncol(value))
    par2 <- if (length(unique(conv$par2)) == 1L) conv$par2[1] else conv$par2
    if (is.matrix(value) && length(par2) == length(value)) par2 <- matrix(par2, nrow(value), ncol(value))
    entry <- list(type = conv$type, par1 = par1, par2 = par2, index = k)
    if (any(lambda != 1)) {
      entry$lambda <- if (length(unique(lambda)) == 1L) lambda[1] else lambda
    }
    out[[name]] <- entry
  }
  out
}

# The weight of a likelihood term without targets (recruitment,
# initial_recruitment, prior, penalty): 0 when it is not used, 1 without a row.
.opal_scalar_lambda <- function(likelihood, component) {
  i <- match(component, likelihood$component)
  if (is.na(i)) return(1)
  if (isTRUE(likelihood$use[i])) likelihood$lambda[i] else 0
}

# Likelihood weights to 0.2.0's lambdas; written only when one is not 1.
.opal_adapter_lambdas <- function(data, cfg, ctx) {
  lik <- cfg$likelihood
  lambda <- function(component, targets = NULL) {
    if (is.null(targets)) return(.opal_scalar_lambda(lik, component))
    r <- lik[lik$component == component, , drop = FALSE]
    v <- r$lambda[match(targets, r$target)]
    v[is.na(v)] <- 1
    v
  }
  split <- ctx$index_split
  cpue <- if (nrow(split)) lambda("index", split$index) else 1
  idx <- lik[lik$component == "index", , drop = FALSE]
  if (any(idx$use) && any(!idx$use)) {
    cpue[split$index %in% idx$target[!idx$use]] <- 0
  }
  out <- list(cpue = cpue, lf = lambda("length_composition", ctx$fleets),
              wf = lambda("weight_composition", ctx$fleets), rec = lambda("recruitment"),
              init_rec = lambda("initial_recruitment"), prior = lambda("prior"),
              penalty = lambda("penalty"))
  pmo <- .opal_setting(cfg, "prior_mapped_only")
  if (any(unlist(out) != 1) || isTRUE(pmo)) {
    if (isTRUE(pmo)) out$prior_mapped_only <- TRUE
    data$lambdas <- out
  }
  data
}

# prep_lf_data() / prep_wf_data() without their Dirichlet-multinomial rounding
# message: .opal_adapter() reports from its final data list, by fleet name
# (their signatures are exported and stay as they are). `fleets` are the names
# for the warning about "truncate" (.opal_truncate_warning()), NA for a fleet
# that is not fitted. The options are set for this one call and restored on
# any exit (#347, #369, #380).
.opal_prepare_quietly <- function(prepare, args, fleets) {
  old <- options(opal.dm_report_fisheries = integer(0), opal.setup_fleets = fleets)
  on.exit(options(old))
  do.call(prepare, args)
}

# The Dirichlet-multinomial rounding message of each component, from the engine
# inputs: prepared now or a legacy import's stored fields. A stored field may
# have been capped before the import, which the tables do not say: the message
# then allows for a cap.
.opal_adapter_dm_message <- function(data, pars, cfg, ctx, stored) {
  for (prefix in c("lf", "wf")) {
    fleets <- .opal_informing(.opal_adapter_dm_fleets(prefix, pars, cfg, ctx, stored))
    if (!is.null(fleets)) .opal_dm_rounding_message(data, prefix, fleets)
  }
}

# What the ways out of the message need of the configuration, one row per fleet.
.opal_adapter_dm_fleets <- function(prefix, pars, cfg, ctx, stored) {
  lik <- cfg$likelihood
  n <- length(ctx$fleets)
  type <- if (prefix == "lf") "length" else "weight"
  r <- lik[lik$component == paste0(type, "_composition"), , drop = FALSE]
  at <- match(r$target, ctx$fleets)
  theta <- cfg$parameters[cfg$parameters$parameter == paste0(type, "_comp_theta"), ,
                          drop = FALSE]
  row <- match(ctx$fleets, theta$target)
  # The cap in use is the fitted fleets' (.opal_adapter_compositions()).
  cap <- r$n_cap[r$use %in% TRUE & !is.na(r$n_cap)][1]
  fleets <- data.frame(name = ctx$fleets, capped = rep(FALSE, n),
                       table_cap = rep(cap, n),
                       import = rep(!is.null(cfg$legacy), n),
                       theta_row = !is.na(row), share = theta$share[row])
  fleets$capped[at] <- stored | !is.na(r$n_cap)
  # theta is estimated where the engine has the parameter and its map does
  # not fix it (no map: every fleet's is estimated).
  tau <- paste0("log_", prefix, "_tau")
  map <- pars$map[[tau]]
  fleets$estimated <- if (is.null(pars$parameters[[tau]])) rep(FALSE, n) else
    if (is.null(map)) rep(TRUE, n) else !is.na(map)
  fleets
}

# Compositions through prep_lf_data() and prep_wf_data() (CONFIG-SPEC 8.3).
.opal_adapter_compositions <- function(data, cfg, ctx) {
  comps <- cfg$data$compositions
  lik <- cfg$likelihood
  tm <- cfg$timing[cfg$timing$process == "composition", , drop = FALSE]
  fleets <- ctx$fleets
  removal <- rep(0L, length(fleets))
  has_rows <- active <- list()
  for (type in c("length", "weight")) {
    prefix <- if (type == "length") "lf" else "wf"
    component <- paste0(type, "_composition")
    d <- comps[comps$type == type, , drop = FALSE]
    if (!nrow(d)) next
    if (type == "weight" && is.null(data$wt_bin_start)) {
      .opal_abort("setup_bins", paste0(
        "Weight compositions need the weight grid settings (weight_bin_start, ",
        "weight_bin_width, weight_bin_count) on this engine."))
    }
    r <- lik[lik$component == component, , drop = FALSE]
    key <- function(target, x) paste(target, x$year, x$month, x$season, sep = "\r")
    step <- tm$step[match(key(d$fleet, d), key(tm$target, tm))]
    d <- d[!is.na(step), , drop = FALSE]
    step <- step[!is.na(step)]
    fishery <- match(d$fleet, fleets)
    used <- r$use[match(fleets, r$target)]
    used[is.na(used)] <- TRUE
    has_rows[[type]] <- unique(fishery)
    # Edges in the model's units.
    lower <- d$bin_lower
    upper <- d$bin_upper
    bu <- d$bin_units %||% rep(NA_character_, nrow(d))
    target_units <- if (type == "length") .opal_setting(cfg, "length_units") else
      .opal_setting(cfg, "mass_units")
    for (u in setdiff(bu, NA)) {
      k <- which(bu == u)
      lower[k] <- .opal_unit_convert(lower[k], u, target_units)
      upper[k] <- .opal_unit_convert(upper[k], u, target_units)
    }
    long <- data.frame(fishery = fishery, year = step, month = rep(1, nrow(d)), ts = step,
                       bin_lower = lower, bin_upper = upper, count = d$count)
    sample <- paste(fishery, step, sep = "\r")
    o <- order(fishery, step, lower)
    long <- long[o, , drop = FALSE]
    dist <- unique(r$distribution[r$use])
    if (length(dist) > 1L) {
      .opal_abort("setup_likelihood", sprintf(
        "Likelihood for %s of %s: one distribution per composition component on this engine (the fitted fleets differ).",
        component, .opal_enumerate(r$target[r$use], quote = TRUE)))
    }
    # The distribution's name: the prep functions take names, not codes (#245).
    switch_value <- if (length(dist)) dist[1] else 0L
    active[[type]] <- length(dist) > 0L
    # A fleet unused here but used in the other component is left out.
    other_component <- lik[lik$component == setdiff(c("length_composition",
                                                       "weight_composition"), component), ,
                           drop = FALSE]
    other <- intersect(r$target[!r$use], other_component$target[other_component$use])
    width <- if (type == "length") data$len_bin_width else data$wt_bin_width
    n_bin <- if (type == "length") data$n_len else data$n_wt
    start <- if (type == "length") data$len_bin_start else data$wt_bin_start
    lower_grid <- start + (seq_len(n_bin) - 1) * width
    bin_of <- function(size, default) {
      v <- rep(default, length(fleets))
      i <- match(r$target, fleets)
      x <- size
      k <- !is.na(x)
      v[i[k]] <- as.integer(round((x[k] - start) / width)) + 1L
      v
    }
    var_adjust <- rep(1, length(fleets))
    var_adjust[match(r$target, fleets)] <- r$var_adjust
    # One cap per component on this engine; NA (no cap) counts as a value.
    # Only the fleets fitted (use = TRUE) must agree; a disabled fleet's
    # values are not read (with no fleet fitted the component is not read,
    # as in opal_setup(): the first row's values stand in).
    fitted <- if (any(r$use)) r[r$use, , drop = FALSE] else r[1L, , drop = FALSE]
    cap <- unique(fitted$n_cap)
    add <- unique(fitted$add_to_comp)
    tails <- unique(fitted$tails)
    if (length(add) > 1L || length(tails) > 1L || length(cap) > 1L) {
      what <- c(n_cap = length(cap), add_to_comp = length(add), tails = length(tails))
      .opal_abort("setup_likelihood", sprintf(
        "Likelihood for %s of %s: %s take one value per composition component on this engine (they differ between fleets).",
        component, .opal_enumerate(fitted$target, quote = TRUE),
        .opal_enumerate(names(what)[what > 1L])))
    }
    args <- list(data, long,
                 switch_value, bin_of(r$min_size, 1L), bin_of(r$max_size, n_bin),
                 var_adjust, if (length(cap) == 1L && !is.na(cap)) cap else NULL, add, NULL,
                 tails)
    names(args) <- c("data", paste0(prefix, c("_wide", "_switch", "_minbin", "_maxbin",
                                               "_var_adjust", "_cap", "_addtocomp",
                                               "_upper_edge", "_tails")))
    partial_keep <- setdiff(seq_along(fleets), match(other, fleets))
    if (length(other)) args[[paste0(prefix, "_keep_fisheries")]] <- partial_keep
    tol <- .opal_setting(cfg, if (type == "length") "length_edge_tol" else "weight_edge_tol")
    if (!is.null(tol)) args[[paste0(prefix, "_edge_tol")]] <- tol
    named <- ifelse(used, fleets, NA_character_)
    if (type == "length") {
      args$lf_allow_misaligned <- !isTRUE(.opal_setting(cfg, "composition_require_aligned"))
      data <- .opal_prepare_quietly(prep_lf_data, args, named)
    } else {
      data <- .opal_prepare_quietly(prep_wf_data, args, named)
    }
  }
  # removal_switch_f: 1 for a fleet whose every composition component with
  # data is unused.
  if (!is.null(data$removal_switch_f) || length(has_rows)) {
    for (f in seq_along(fleets)) {
      comps_f <- lik[lik$target %in% fleets[f] &
                       lik$component %in% c("length_composition", "weight_composition"), ,
                     drop = FALSE]
      with_data <- vapply(comps_f$component, function(cpt) {
        type <- sub("_composition", "", cpt)
        f %in% has_rows[[type]] && isTRUE(active[[type]])
      }, logical(1))
      if (length(with_data) && any(with_data) && all(!comps_f$use[with_data])) removal[f] <- 1L
    }
    data$removal_switch_f <- removal
  }
  data
}

#' Starting values from a fit
#'
#' `init_from()` writes the estimates of a fitted model into the `init`
#' column of a configuration's parameters table, so a model can be refitted
#' from them or changed and refitted (for example, after adding a version of
#' catchability). Values that `cfg` holds fixed, a steepness say, stay as they are
#' unless you ask for those of the fit: see `fixed`.
#'
#' @param cfg An [opal_config()] object.
#' @param fit The fitted model: an [opal_obj()] with a fit (its fitted
#'   parameter list, `fit$parameters`, is used), or a 0.2.0 parameter list on
#'   the engine scale (as `obj$env$parList()` returns it). The bare list of a
#'   fit with `engine = "event_walk"` is an error: give the fit.
#' @param fixed What happens to the parameters that `cfg` holds fixed
#'   (`estimate` `FALSE`): `"keep"` (the default) leaves their values, `"replace"`
#'   takes those of the fit. See Details.
#' @details **Fixed values: `"keep"` or `"replace"`.** Every parameter that `cfg`
#'   estimates starts from the value of the fit. For those that it holds fixed there
#'   are two purposes:
#'   * `fixed = "keep"`: start my model from that fit. Use it for a sensitivity run:
#'     `cfg` is the base model with another steepness, natural mortality or
#'     `sigma_r`, and only its estimates should start from the base fit.
#'   * `fixed = "replace"`: land on the fitted model. Use it when `cfg` has to give the
#'     stock of the fit, for example before you change its structure, or to keep the
#'     `sigma_r` that [opal_tune_sigma_r()] has found.
#'
#'   Either way a message (`opal_init_from_fixed`) names the fixed values that differ,
#'   with both numbers, and the other option. A fixed deviation that keeps its value
#'   keeps its bias adjustment too. The examples show both.
#'
#'   **When to call it.** Before changing the structure the fit was
#'   made with (for example, before adding catchability or selectivity
#'   versions with [vary()]): a version added afterwards
#'   copies the values of the version it comes from. One that `cfg` already has
#'   but the fit does not keeps its `init`, because the fit has no value of that
#'   name, and a message says so. The same goes for a selectivity whose form was
#'   changed with [form()].
#'
#'   **Give the fitted object** (`fit`, an [opal_obj()] with a fit) where you
#'   can: it says how the model was set up. A bare parameter list (for fits
#'   made with opal 0.2.0) has no bias adjustment and no composition
#'   distribution.
#'
#'   **Parameters without rows.** A value of the fit that the configuration
#'   has no row for is not carried over, and a message names it, with the call
#'   that adds its rows without changing anything else, or the rows to add
#'   (unless it is the value the model takes without a row, e.g. an initial
#'   fishing mortality of 0 or 1e-8). A fitted Dirichlet or
#'   Dirichlet-multinomial model has every dispersion without a row named, with
#'   the [weights()] call that adds them (it sets the distribution of those
#'   fleets: check it is the one you want); a fitted multinomial model uses
#'   none. For a parameter list the message names the dispersion values other
#'   than 0 and prints no call: they matter only if the fitted model was
#'   Dirichlet(-multinomial). The call for the initial state is
#'   [initial_state()]; other rows come from [form()], `opal_config(biology = )`
#'   or a direct edit.
#'
#'   **By name.** A fitted object that was made from a configuration has names.
#'   Its values go to the rows of the same name: the same version, fleet or
#'   index, slot, year and step, or age. So `cfg` can have other years, fleets,
#'   versions or length bins than the fit. Values without a row are named
#'   (`opal_init_from_no_rows`), and so are the estimated rows for which the fit
#'   has no value (`opal_init_from_no_values`). Selectivities that the fit does
#'   not name, because [opal_update()] gave fleets with one version other
#'   values, are not carried over, and a message says so. From a fit of the
#'   new engine (`opal_setup(engine = "event_walk")`) the deviations take the
#'   bias adjustment that the fit used too, so that an adjusted model stays
#'   adjusted; a message (`opal_init_from_bias_taken`) gives the values before
#'   and after. `cfg` keeps its own, with the message `opal_init_from_bias_kept`, when
#'   the deviations are random effects in the fit, and, with `fixed = "keep"`, when its
#'   own adjustment has any value other than 0 and 1, such as a ramp: that stays as a
#'   whole, for recruitment and for the initial state each. So it does after an earlier
#'   `init_from()`; `fixed = "replace"` takes that of the newer fit. From
#'   a fit of 0.2.0's engine none is taken, and the same message
#'   says where those of the fit are others.
#'
#'   **Units.** A fit that was made from a configuration with another unit of
#'   length, mass or numbers is an error (`opal_init_from_units`): its values
#'   are not converted. Give the values of `cfg` in the units of the fit and
#'   set these with [setting()]. Catchability is converted where the setting
#'   `catchability_unit` of the fit is another than that of `cfg`: at the estimates of
#'   the fit, with a message (`opal_init_from_catchability`). That of a bare list, of a
#'   fit without a configuration and of a fit of opal 0.2.0 with hyperstability is
#'   converted in `cfg`, when it has the other values. Versions that share one
#'   value in `cfg` get the mean over their observations, on the log scale.
#'   Bounds and priors of `cfg` stay.
#'
#'   **By position.** The values of a bare list, and of a fit without a
#'   configuration, are placed by their position. So are those of a fit of
#'   0.2.0's engine whose rows are the same as those of `cfg`, where the name
#'   gives the same row. The paragraphs on
#'   the bias adjustment and on sizes are about these.
#'
#'   **Bias adjustment.** A fixed deviation and its adjustment belong together.
#'   With `fixed = "replace"` and a fitted object, every fixed deviation that is not 0 after the call,
#'   or changed in it, takes the fit's adjustment (`bias_adj_y` or
#'   `init_bias_adj_a`; without them, 1 for recruitment and 0 for initial
#'   ages), whatever `cfg` had; one that was 0 and stays 0 keeps its own, so a
#'   configuration given its own fit does not change. Where `cfg` has no bias
#'   adjustment rows and the fit's differs, the message names it. A deviation
#'   that is 0 in the fit and held at 0 in `cfg` (fixed, or without a row) with
#'   another adjustment than the fit's is named too: no number changes, but the
#'   starting objective can differ from the fit's. From a
#'   parameter list, a fixed deviation that goes from 0 to another value has an
#'   adjustment of 0 replaced by 1, as [parameter_values()] gives it, one that
#'   goes to 0 gets 0, and all others stay. The adjustment of **estimated**
#'   deviations is not taken from the fit: set it with
#'   [parameter_values()]`(cfg, "recruitment_bias_adjustment", init = )` or
#'   `"initial_bias_adjustment"`. A deviation added with
#'   `initial_state(deviations = TRUE)` is fixed. If the fit estimated it, use
#'   `parameter_values(cfg, "initial_deviation", estimate = TRUE)`; that turns
#'   an adjustment of 0 into 1, so if the fit used 0 (the engine's default for
#'   initial ages) then run
#'   `parameter_values(cfg, "initial_bias_adjustment", init = 0)`.
#'
#'   **Priors** stay as they are in `cfg`, so they add no difference from the
#'   fitted model's objective only if `cfg` has the fit's priors.
#'
#'   The list form is the one of opal 0.2.0's engine, keyed by its
#'   parameter names (`log_B0`, `par_sel`, ...). A form keyed by the
#'   parameters table's columns follows with the stage 1b engine, whose
#'   parameters have no 0.2.0 names.
#'
#'   **Sizes.** Each element must have the size the configuration gives it
#'   (`par_sel` a matrix of fleets x 6, or a vector of that many values read
#'   in column order, all fleets' first slot first; `log_lf_tau`, `log_wf_tau` and
#'   `log_init_F_f` one value per fleet; `rdev_y` one per model step, which
#'   is one per year only when `dt = 1`; `init_rdev_a` one per age class;
#'   the per-index elements one per catchability version, which is one per
#'   index series unless [vary()] split it by season or block). The other
#'   elements are plain vectors, not matrices. A single value is
#'   recycled to the element's whole size. Any other size, a reshaped
#'   `par_sel`, or an element the configuration has none of stops with an
#'   error of class `opal_legacy_shape` listing every such element, so a fit
#'   from a model with another set of fleets (for example, one with an index
#'   series split into mirrored fisheries) is sliced to the configuration
#'   before it is placed, not placed into the wrong rows.
#' @return `cfg` with `init` updated (and `origin` `"user"` on changed rows).
#' @seealso [opal_from_legacy()], [opal_config_parameters]
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' start <- inputs$parameters
#' start$log_B0 <- 9.5
#' init_from(cfg, start)$parameters[1, c("parameter", "init")]
#' \donttest{
#' # A base model with steepness fixed at 0.8, and a sensitivity with 0.7.
#' steepness <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "steepness"]
#' base <- parameter_values(cfg, "steepness", init = 0.8, estimate = FALSE)
#' fit <- opal_fit(opal_obj(opal_setup(base)), newton_steps = 5)
#' low <- parameter_values(base, "steepness", init = 0.7)
#'
#' # Start the sensitivity from the base fit: it keeps its own steepness.
#' steepness(init_from(low, fit))
#'
#' # Land on the fitted model instead: its steepness replaces that of `low`.
#' steepness(init_from(low, fit, fixed = "replace"))
#' }
#' @export
init_from <- function(cfg, fit, fixed = c("keep", "replace")) {
  if (missing(fixed)) fixed <- "keep"
  if (!is.character(fixed) || length(fixed) != 1L || !fixed %in% c("keep", "replace")) {
    .opal_abort("fn_option", "init_from(): `fixed` must be \"keep\" or \"replace\".")
  }
  if (!inherits(cfg, "opal_config")) {
    .opal_abort("legacy_argument", "init_from(): `cfg` must be an opal_config object.")
  }
  .opal_refuse_point(fit)
  if (inherits(fit, "opal_fit") && !inherits(fit, "opal_obj")) {
    .opal_abort("legacy_argument", paste0(
      "init_from(): `fit` is an old opal_fit object; read it with opal_read() (which migrates it) ",
      "and pass the opal_obj, or pass its parameter list (`fit$parameters`)."))
  }
  values <- if (inherits(fit, "opal_obj")) .opal_init_parameter_list(fit) else fit
  if (!is.list(values) || is.null(names(values))) {
    .opal_abort("legacy_argument",
                "init_from(): `fit` must be an opal_obj with a fit, or a named parameter list.")
  }
  .opal_setup_check_fleet_selectivity(cfg)
  # The list of a fit of the new engine: mostly the same names, other places and scales.
  if (identical(attr(fit, "engine"), "event_walk")) {
    .opal_abort("legacy_argument", paste(
      "init_from(): `fit` is the parameter list of a model of the engine \"event_walk\", which",
      "does not say what its values are of. Give the fitted object: init_from(cfg, fit)."))
  }
  if (inherits(fit, "opal_obj")) .opal_init_inform_cv_rule(cfg, fit, values, fixed)
  named <- if (inherits(fit, "opal_obj")) .opal_init_elements(fit)
  if (!is.null(named)) {
    .opal_init_check_units(cfg, fit)
    to <- .opal_init_rows(cfg)
    .opal_init_inform_reference_ages(cfg, fit, named, values, fixed)
  }
  if (.opal_is_v7(fit)) return(.opal_init_by_name(cfg, fit, named, to, fixed))
  ctx <- tryCatch(.opal_adapter_context(cfg), error = identity)
  pt <- cfg$parameters
  key <- function(quantity, parameter, version, target, index) {
    paste(quantity, parameter, version, target, index, sep = "\r")
  }
  row_key <- key(pt$quantity, pt$parameter, pt$version, pt$target, pt$index)
  # The place and the row of each of the `n` elements of a vector of 0.2.0's engine.
  place <- function(name, n) {
    lay <- .opal_legacy_slots(name, n, ctx)
    parameter <- .opal_legacy_spec(name)$parameter
    c(lay, list(row = match(key(lay$quantity, parameter, lay$version, lay$target, lay$index),
                            row_key)))
  }
  # A fit with names goes by them where only the new engine can run `cfg`, where its catchability
  # has another unit, or where the rows of `cfg` are others than the fit's.
  if (!is.null(named) &&
      (inherits(ctx, "error") || .opal_catchability_unit(cfg) != "centred" ||
         !.opal_init_same_rows(named$elements, to, function(name, n) {
           if (n == .opal_legacy_size(name, ctx)) place(name, n)$row
         }))) {
    return(.opal_init_by_name(cfg, fit, named, to, fixed))
  }
  if (inherits(ctx, "error")) stop(ctx)
  if (anyNA(names(values)) || any(!nzchar(names(values))) || anyDuplicated(names(values))) {
    .opal_abort("legacy_argument", paste0(
      "init_from(): every element of `fit` needs its own parameter name (no empty or duplicated ",
      "names)."))
  }
  unknown <- setdiff(names(values), .opal_legacy_parameter_order)
  if (length(unknown)) {
    .opal_abort("legacy_argument", paste0(
      "init_from(): unknown parameter(s) ", paste(unknown, collapse = ", "), ".",
      .opal_former_name_text(unknown, .opal_legacy_parameter_order, "0.2.0")))
  }
  # An element of another size than the configuration's writes into the
  # wrong rows: stop, listing every such element (a single value is
  # recycled, below).
  .opal_legacy_check_shapes(values, ctx)
  # Values the configuration has no rows for, to say so once (#379).
  lost <- list()
  b_up <- b_down <- integer()
  b_kept <- list()
  fit_data <- if (inherits(fit, "opal_obj")) .opal_data_of(fit)
  years <- if (!is.null(values$rdev_y) && .opal_deviations_by_year(cfg)) {
    .opal_list_deviations_by_year(cfg, as.vector(values$rdev_y), fit_data$bias_adj_y)
  }
  if (!is.null(years) && !is.null(fit_data)) fit_data$bias_adj_y <- years$bias
  # The q of 0.2.0 is converted when `cfg` has the other values.
  centred <- NULL
  if (!is.null(values$log_cpue_q) && .opal_init_converts_in_config(cfg, fit, values, named)) {
    q <- rep_len(as.vector(values$log_cpue_q), .opal_legacy_size("log_cpue_q", ctx))
    at <- place("log_cpue_q", length(q))
    centred <- stats::setNames(exp(q), at$version)[!is.na(at$row) & !duplicated(at$row)]
    values$log_cpue_q <- NULL
  }
  for (name in names(values)) {
    spec <- .opal_legacy_spec(name)
    given <- values[[name]]
    value <- as.vector(given)
    if (name == "rdev_y" && !is.null(years)) value <- years$value
    # One value recycled over the indices goes to every index (the import's
    # rule).
    if (length(value) == 1L && (name != "rdev_y" || is.null(years))) {
      value <- rep_len(value, .opal_legacy_size(name, ctx))
    }
    lay <- place(name, length(value))
    i <- lay$row
    # A year whose steps have several values was named above.
    if (name == "rdev_y" && !is.null(years)) i[!years$one] <- NA
    keep <- !is.na(i) & !duplicated(i)
    gone <- .opal_init_lost(name, value, lay, is.na(i), cfg, ctx, fit_data)
    if (name == "rdev_y" && !is.null(years)) gone <- gone & years$one
    if (any(gone)) lost <- c(lost, list(.opal_init_item(name, lay, gone)))
    new <- if (name == "par_sel") {
      sc <- .opal_sel_context(cfg, pt[i[keep], , drop = FALSE], ctx$sel_grids)
      ok <- !is.na(sc$kind) & !is.na(sc$s)
      out <- value[keep]
      if (any(ok)) {
        out[ok] <- .opal_sel_to_natural(out[ok], sc$kind[ok], sc$mu[ok], sc$s[ok], clamp = TRUE)
        # Of a fixed row only where it takes the value.
        beyond <- .opal_sel_beyond(value[keep][ok], sc$kind[ok]) &
          (fixed == "replace" | pt$estimate[i[keep]][ok] %in% TRUE)
        if (any(beyond)) {
          .opal_inform("config_selectivity_clamped", sprintf(
            "%d selectivity %s of %s %s beyond the range %s natural unit can express and %s set to its limit.",
            sum(beyond), if (sum(beyond) == 1L) "slot" else "slots",
            .opal_enumerate(pt$version[i[keep]][ok][beyond], quote = TRUE, max = 10L),
            if (sum(beyond) == 1L) "lies" else "lie", if (sum(beyond) == 1L) "its" else "their",
            if (sum(beyond) == 1L) "was" else "were"))
        }
      }
      out
    } else {
      .opal_parameter_from_engine(value[keep], spec$parameter, ctx$dt)
    }
    changed <- !identical(pt$init[i[keep]], new)
    rows <- i[keep][pt$init[i[keep]] != new | is.na(pt$init[i[keep]])]
    pt$init[i[keep]] <- new
    if (changed) pt$origin[rows] <- "user"
    if (name %in% c("rdev_y", "init_rdev_a")) {
      # A fixed deviation that keeps its value keeps its adjustment.
      taken <- keep & (fixed == "replace" | pt$estimate[i] %in% TRUE)
      bias <- .opal_init_deviation_bias(pt, cfg$parameters, i[taken], which(taken), fit_data)
      pt <- bias$table
      if (!is.null(bias$lost)) lost <- c(lost, list(bias$lost))
      deviation <- if (name == "rdev_y") "recruitment_deviation" else "initial_deviation"
      if (bias$up) b_up[[deviation]] <- bias$up
      if (bias$down) b_down[[deviation]] <- bias$down
      if (!is.null(fit_data)) {
        b_kept[[deviation]] <- .opal_init_kept_bias(pt, cfg$parameters, i, value, name, fit_data)
      }
    }
  }
  if (length(b_up) || length(b_down)) .opal_init_bias_message(b_up, b_down, fit_data)
  .opal_init_kept_bias_message(b_kept)
  before <- cfg
  # After the edit: the printed calls keep what is now in the rows.
  cfg$parameters <- pt
  cfg <- .opal_init_centred_catchability(cfg, centred)
  .opal_init_inform_fixed(before, cfg, fixed)
  if (fixed == "keep") cfg <- .opal_init_keep_fixed(before, cfg)
  if (length(lost)) .opal_init_message(cfg, lost, fit_data)
  cfg
}

# The full parameter list (engine scale) at an opal_obj's fit, as the fit
# stores it (`fit$parameters`, from `obj$env$parList(opt$par)`).
.opal_init_parameter_list <- function(x) {
  if (is.null(x$fit$parameters)) {
    .opal_abort("legacy_argument", "init_from(): the opal_obj has no fit; fit it first.")
  }
  # The names only: the values of a fit can have been changed for this.
  .opal_check_present_names(x)
  x$fit$parameters
}
