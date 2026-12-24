# opal_data(): observations in calendar time (#238) ----------------------------
#
# The tables of dev/CONFIG-SPEC.md section 3 and the messages of section 9.1.
# Data hold observations only, with no model indices (dev/DESIGN.md
# invariant 8); everything else is configuration (opal_config(), #239).

# Columns of each table, in order, with their types (CONFIG-SPEC.md section
# 1: chr, int, dbl), the required ones and the key.
.opal_data_schema <- list(
  fleets = list(
    columns = c(fleet = "chr", type = "chr", units = "chr", label = "chr", area = "chr"),
    required = "fleet", key = "fleet"),
  catch = list(
    columns = c(fleet = "chr", year = "int", month = "int", season = "int",
                value = "dbl", units = "chr"),
    required = c("fleet", "year", "value"),
    key = c("fleet", "year", "month", "season")),
  indices = list(
    columns = c(index = "chr", fleet = "chr", year = "int", month = "int",
                season = "int", value = "dbl", sd_log = "dbl", units = "chr"),
    required = c("index", "fleet", "year", "value"),
    key = c("index", "year", "month", "season")),
  compositions = list(
    columns = c(fleet = "chr", type = "chr", year = "int", month = "int",
                season = "int", sex = "chr", bin_lower = "dbl", bin_upper = "dbl",
                count = "dbl"),
    required = c("fleet", "type", "year", "bin_lower", "bin_upper", "count"),
    key = c("fleet", "type", "year", "month", "season", "sex", "bin_lower")),
  seasons = list(
    columns = c(season = "int", month = "int"),
    required = c("season", "month"), key = c("season", "month"))
)

# Columns that are stored only when the input has them (after the schema's
# columns): an object built without them stays as it was before they existed.
.opal_data_optional <- list(
  indices = c(cv = "dbl"),
  compositions = c(bin_units = "chr"))

# Tables that opal_data() does not hold in this contract (#234), by the
# argument names a user might try, with the kind of data each is.
.opal_data_planned <- c(
  caal = "Conditional age-at-length", conditional_age_length = "Conditional age-at-length",
  age_length = "Conditional age-at-length", ages = "Age composition",
  age_compositions = "Age composition",
  covariates = "Environmental covariate", tags = "Tagging",
  tag_releases = "Tagging", tag_recaptures = "Tagging", releases = "Tagging",
  recaptures = "Tagging", genetics = "Genetic (close-kin)",
  genetic_samples = "Genetic (close-kin)", close_kin = "Genetic (close-kin)")

.opal_fleet_types <- c("fishery", "survey")
.opal_comp_types <- c("length", "weight")
.opal_sexes <- c("female", "male")

#' Observation data in calendar time
#'
#' `opal_data()` builds and checks the observation tables of an assessment:
#' catch, abundance indices, length and weight compositions, and the fleets
#' that collected them. The tables hold observations only, dated in calendar
#' time, with no model indices: the same data serve a model with any step
#' length. Everything about how the model uses them (step length, timing,
#' selectivity, likelihood weights) is configuration, set later by
#' `opal_config()`.
#'
#' Each table is a `data.frame` (a `data.table` or tibble is accepted and
#' stored as a `data.frame`), one row per observation, with the columns below
#' in any order. Optional columns may be left out; unknown columns are an
#' error. Every reference between tables is by name.
#'
#' **Time in opal.** `year` is the integer calendar year (2001), never a model
#' step and never a fractional year (2001.25). Timing within the year is
#' `month` (1-12) or `season` (a row of the `seasons` table), and `NA` for
#' annual data. The data hold calendar time only: `opal_config(dt = ,
#' year_start_month = )` maps it to model steps and fractions of a step, so a
#' quarterly catch is written with `season = 1:4` (or `month`) and the same
#' table serves an annual or a quarterly model (`dt = 1` or `dt = 0.25`).
#'
#' **Time.** A row is dated by `year` (the calendar year, an integer) plus
#' either `month` (1-12) or `season`, or neither for annual data. `month` and `season` may
#' not both be set in one row. Seasons are defined by the `seasons` table;
#' when a table uses seasons and none is given, `opal_data()` assumes `n`
#' equal seasons of consecutive months from January, `n` the largest season
#' number, and says so. A season is one run of consecutive months
#' (December, January and February count as consecutive). A season whose
#' months cross the year end is named by the calendar year it ends in:
#' year 2001, season December-February, is December 2000 to February 2001.
#' Times may not cover the same calendar month twice within one catch fleet,
#' one index series, or one composition fleet, type and sex: an annual row
#' and a monthly row of the same year, a month inside a seasonal row's
#' months, or December 2000 and a December-February season of 2001, is an
#' error.
#'
#' **`fleets`**: `fleet` (name used in every other table); `type`
#' (`"fishery"`, which may remove catch, or `"survey"`, which does not;
#' default `"fishery"` if the fleet has catch rows, else `"survey"`); `units`
#' (catch units, see **Units**; default from `catch`, `NA` allowed for a
#' fleet without catch rows); `label` (long description; default the fleet name);
#' `area` (reserved for spatial models; `NA`, the only area). With
#' `fleets = NULL`, the fleets are those named in `catch`, then `indices`,
#' then `compositions`, in order of first appearance.
#'
#' **`catch`**: `fleet`, `year` (the integer calendar year), `month`, `season`
#' (within-year timing; `NA` for annual catch), `value` (catch, `>= 0`; a
#' zero row and a missing row both mean no catch) and `units` (a mass or count
#' unit, one per fleet; default the fleet's `units`; required, in `catch` or
#' `fleets`, for every fleet with catch rows).
#'
#' **`indices`**: `index` (series name), `fleet` (the fleet that collected the
#' series, whose selectivity the index uses by default), `year` (the integer
#' calendar year), `month`, `season` (within-year timing; `NA` for an annual
#' index), `value` (`> 0`), `sd_log` (standard deviation of log(value),
#' `> 0`) or instead `cv` (converted to `sd_log = sqrt(log(1 + cv^2))`, with
#' a message), and `units` (a count unit, `"numbers"` by default, or a mass
#' unit for a biomass index; only the kind matters to the fit, since
#' catchability absorbs the scale). A series has one fleet and one unit.
#'
#' **`compositions`**: length and weight compositions in long form, `fleet`
#' (fishery or survey), `type` (`"length"` or `"weight"`), `year` (the
#' integer calendar year), `month`, `season` (within-year timing; `NA` for
#' annual samples), `sex` (reserved: `"female"`, `"male"`, or `NA` for sexes
#' combined; the set is fixed until sex partitions arrive), `bin_lower`,
#' `bin_upper` (bin edges), `count` (count or pseudo-count, `>= 0`) and
#' optionally `bin_units` (the units of the bin edges, one per sample: a
#' length unit for length compositions, a mass unit for weight compositions,
#' `NA` for the model's units). A sample is the set of rows
#' sharing fleet, type, time and sex. Each sample has its own bins
#' (generalised size compositions): within a sample the bins must be
#' contiguous and increasing, but samples may use different bins. Bin edges
#' are finite: a plus group gets a finite upper edge (pooling the tails is
#' configuration). Samples with no fish are dropped, with a message.
#'
#' **Units.** Units are named (see [opal_units()]): mass `"t"`, `"kg"`,
#' `"lb"`; count `"n"`, `"1000s"`; length `"cm"`, `"mm"`, `"in"`. Catch and
#' fleet units are a mass or a count, index units likewise. `"weight"` and
#' `"numbers"` mean the data are already in the model's units (weight in the
#' units of the length-weight relationship times those of recruitment,
#' numbers in the units of recruitment, as in opal 0.2.0) and are never
#' converted. Bin edges without `bin_units` are likewise in the model's units
#' (cm for lengths unless the model's length units are changed). Named units
#' are stored as given; setup converts them to the model's units declared in
#' the configuration.
#' Different fleets may use different units.
#'
#' **`seasons`**: `season` (a whole number from 1) and `month`, one row per
#' month of a season; each month belongs to at most one season, and a
#' season's months are consecutive.
#'
#' Conditional age-at-length, age compositions, covariates, tagging and
#' genetic data are not
#' `opal_data()` tables yet; passing one is an error naming it as planned.
#'
#' Problems are reported in the terms of the tables (table, rows, fleet,
#' index). Every error and message is a condition with classes `opal_<id>`
#' and `opal_condition`, where `<id>` is the message id, for example
#' `opal_data_unknown_fleet` or `opal_data_index_cv`; catch one with
#' `tryCatch()` or `withCallingHandlers()` and that class.
#'
#' @param fleets Fleets table, or `NULL` to list the fleets named in the
#'   other tables. An `opal_data` object (with no other argument) is checked
#'   again and returned unchanged, e.g. after editing one of its tables.
#' @param catch Catch table, or `NULL` for no catch. `year` is the integer
#'   calendar year; within-year timing is `month` or `season` (`NA` for annual
#'   catch), never a model step or a fractional year.
#' @param indices Index table, or `NULL` for no indices. Time columns as in
#'   `catch`.
#' @param compositions Length and weight composition table, or `NULL`. Time
#'   columns as in `catch`.
#' @param seasons Season-to-month table, needed only when a table uses
#'   `season`; `NULL` for equal seasons from January.
#' @param ... Not used; a table that `opal_data()` does not hold (such as
#'   conditional age-at-length) is an error.
#' @return An `opal_data` object: a list of the five tables (`fleets`,
#'   `catch`, `indices`, `compositions`, `seasons`), each a `data.frame` with
#'   every column in the order above (empty tables have zero rows);
#'   `compositions$bin_units` is stored, after `count`, only when given.
#' @seealso [summary.opal_data()], [opal_units()]
#' @examples
#' catch <- data.frame(
#'   fleet = rep(c("longline", "handline"), each = 3),
#'   year = rep(2001:2003, 2),
#'   value = c(120, 135, 110, 40000, 42000, 39000),
#'   units = rep(c("t", "kg"), each = 3))
#' indices <- data.frame(
#'   index = "longline_cpue", fleet = "longline", year = 2001:2003,
#'   month = 6, value = c(1.2, 1.0, 0.9), cv = 0.2)
#' compositions <- data.frame(
#'   fleet = "handline", type = "length", year = 2002, month = 3,
#'   bin_lower = seq(200, 600, by = 100), bin_upper = seq(300, 700, by = 100),
#'   count = c(5, 22, 31, 12, 2), bin_units = "mm")
#' dat <- opal_data(catch = catch, indices = indices,
#'                  compositions = compositions)
#' dat
#' summary(dat)
#' # Time is calendar time: `year` is the calendar year and `season` (or
#' # `month`) the timing within it, never 2001.25 or a model step.
#' quarterly <- data.frame(fleet = "longline", year = rep(2001:2002, each = 4),
#'                         season = rep(1:4, 2), value = c(30, 28, 35, 27, 33, 31, 30, 29),
#'                         units = "t")
#' opal_data(catch = quarterly)
#' # opal_config() maps calendar time to model steps.
#' # (`t_start` there is the model's internal step time, not a data column.)
#' opal_config(opal_data(catch = quarterly), dt = 0.25)$calendar[1:4, ]
#' @export
opal_data <- function(fleets = NULL, catch = NULL, indices = NULL,
                      compositions = NULL, seasons = NULL, ...) {
  .opal_data_check_dots(list(...))
  if (inherits(fleets, "opal_data")) {
    if (!is.null(catch) || !is.null(indices) || !is.null(compositions) || !is.null(seasons)) {
      .opal_abort("data_unknown_argument",
                  "opal_data(): give an opal_data object on its own, or the tables.")
    }
    x <- unclass(fleets)
    tables <- c("fleets", "catch", "indices", "compositions", "seasons")
    if (!is.list(x) || !all(vapply(x[tables], function(t) is.null(t) || is.data.frame(t),
                                   logical(1)))) {
      .opal_abort("data_column_type",
                  "An opal_data object must be a list of the tables as data frames.")
    }
    if (!is.null(x$seasons) && !nrow(x$seasons)) x$seasons <- NULL
    return(opal_data(fleets = x$fleets, catch = x$catch, indices = x$indices,
                     compositions = x$compositions, seasons = x$seasons))
  }
  tables <- list(
    catch = .opal_data_table(catch, "catch"),
    indices = .opal_data_table(indices, "indices"),
    compositions = .opal_data_table(compositions, "compositions"),
    seasons = if (!is.null(seasons)) .opal_data_table(seasons, "seasons"))
  for (name in c("catch", "indices", "compositions")) .opal_data_check_time(tables[[name]], name)
  tables$seasons <- .opal_data_seasons(tables$seasons, tables[c("catch", "indices", "compositions")])
  tables$fleets <- .opal_data_fleets(fleets, tables)
  tables$catch <- .opal_data_catch(tables$catch, tables$fleets)
  tables$fleets <- .opal_data_fleet_units(tables$fleets, tables$catch)
  tables$indices <- .opal_data_indices(tables$indices, tables$fleets)
  tables$compositions <- .opal_data_compositions(tables$compositions, tables$fleets)
  .opal_data_check_overlap(tables$catch, "catch", "fleet", tables$seasons)
  .opal_data_check_overlap(tables$indices, "indices", "index", tables$seasons)
  .opal_data_check_overlap(tables$compositions, "compositions", c("fleet", "type", "sex"),
                           tables$seasons)
  structure(tables[c("fleets", "catch", "indices", "compositions", "seasons")],
            class = c("opal_data", "list"))
}

# Tables and checks shared by every table ----------------------------------------

.opal_data_check_dots <- function(dots) {
  if (!length(dots)) return(invisible())
  nms <- names(dots)
  if (is.null(nms) || any(!nzchar(nms))) {
    .opal_abort("data_unknown_argument", paste0(
      "opal_data(): every table must be named (fleets, catch, indices, ",
      "compositions, seasons)."))
  }
  planned <- nms[nms %in% names(.opal_data_planned)]
  if (length(planned)) {
    .opal_abort("data_table_planned", sprintf(
      "`%s` is not an opal_data table. %s data are planned for a later version (dev/DESIGN.md \u00a77).",
      planned[1], .opal_data_planned[[planned[1]]]))
  }
  .opal_abort("data_unknown_argument", paste0(
    "opal_data(): unknown argument(s) ", .opal_enumerate(nms, quote = TRUE),
    "; tables are fleets, catch, indices, compositions and seasons."))
}

# Check a user table's class and columns, coerce the column types, add the
# optional columns, and return a plain data.frame in the schema's order.
# Columns of `.opal_data_optional` are kept only when given: `indices` may
# carry `cv` in place of `sd_log` (dropped by .opal_data_indices()), and
# `compositions` may carry `bin_units` (#255; stored after `count`).
.opal_data_table <- function(x, table) {
  schema <- .opal_data_schema[[table]]
  columns <- schema$columns
  if (is.null(x)) return(.opal_data_empty(table))
  if (!is.data.frame(x)) {
    .opal_abort("data_column_type", sprintf(
      "`%s` must be a data frame (or data.table or tibble), not %s.",
      table, class(x)[1]))
  }
  n <- nrow(x)
  repeated <- unique(names(x)[duplicated(names(x))])
  if (length(repeated)) {
    .opal_abort("data_extra_column", sprintf(
      "`%s` has column(s) %s more than once.", table, .opal_enumerate(repeated, max = 10L)))
  }
  x <- stats::setNames(lapply(names(x), function(name) x[[name]]), names(x))
  optional <- .opal_data_optional[[table]]
  allowed <- c(names(columns), names(optional))
  missing <- setdiff(schema$required, names(x))
  if (length(missing)) {
    .opal_abort("data_missing_column", sprintf(
      "`%s` needs column(s) %s.", table, .opal_enumerate(missing, max = 10L)))
  }
  extra <- setdiff(names(x), allowed)
  if (length(extra)) {
    .opal_abort("data_extra_column", sprintf(
      "`%s` has unknown column(s) %s; allowed: %s.", table,
      .opal_enumerate(extra, max = 10L), .opal_enumerate(allowed, max = 20L)))
  }
  types <- c(columns, optional)
  out <- lapply(names(types), function(name) {
    if (is.null(x[[name]])) return(.opal_na(types[[name]], n))
    .opal_data_coerce(x[[name]], types[[name]], table, name)
  })
  names(out) <- names(types)
  for (name in names(optional)) if (is.null(x[[name]])) out[[name]] <- NULL
  .opal_data_frame(out, n)
}

.opal_data_empty <- function(table) {
  columns <- .opal_data_schema[[table]]$columns
  .opal_data_frame(lapply(columns, .opal_na, n = 0L), 0L)
}

# A data frame of `n` rows without data.frame()'s conversions.
.opal_data_frame <- function(columns, n) {
  if (any(lengths(columns) != n)) {
    stop("internal: a table of ", n, " rows has columns of other lengths.", call. = FALSE)
  }
  structure(columns, class = "data.frame", row.names = .set_row_names(n))
}

.opal_na <- function(type, n) {
  switch(type, chr = rep(NA_character_, n), int = rep(NA_integer_, n),
         dbl = rep(NA_real_, n), lgl = rep(NA, n), list = vector("list", n))
}

# Coerce one column to its schema type: factors to text (or to numbers when
# the column is numeric and every level is a number, as from
# read.csv(stringsAsFactors = TRUE)), whole-number doubles to integer. A column of the wrong kind (text in `year`) is an
# error; values that are of the right kind but out of range are checked
# later with their own messages.
.opal_data_coerce <- function(value, type, table, column) {
  original <- class(value)[1]
  if (is.factor(value)) {
    value <- as.character(value)
    if (type != "chr") {
      number <- suppressWarnings(as.numeric(value))
      if (all(is.na(value) | !is.na(number))) value <- number
    }
  }
  if (is.list(value) || !is.null(dim(value))) {
    .opal_abort("data_column_type", sprintf(
      "`%s`$%s must be a plain vector, not a %s.", table, column, class(value)[1]))
  }
  if (is.logical(value) && all(is.na(value))) return(.opal_na(type, length(value)))
  ok <- switch(type, chr = is.character(value), int = , dbl = is.numeric(value))
  if (!ok) {
    .opal_abort("data_column_type", sprintf(
      "`%s`$%s must be %s, not %s.", table, column,
      switch(type, chr = "text", int = "whole numbers", dbl = "numbers"),
      original))
  }
  switch(type, chr = as.character(value), dbl = as.numeric(value),
         int = .opal_data_integer(value, table, column))
}

# Whole numbers to integer; other values are left as doubles here (and
# reported by the time checks).
.opal_data_integer <- function(value, table, column) {
  if (is.integer(value)) return(as.integer(value))
  whole <- (is.na(value) & !is.nan(value)) | (is.finite(value) & value == round(value) & abs(value) <= .Machine$integer.max)
  if (all(whole)) return(as.integer(value))
  value
}

# Row numbers or other values for a message.
.opal_rows <- function(i) .opal_enumerate(i, max = 5L)

# "row 2 has" / "rows 2 and 3 have": row numbers with the verb agreeing.
.opal_rows_verb <- function(i, verb) {
  singular <- c(have = "has", give = "gives", name = "names")[[verb]]
  one <- length(unique(i)) == 1L
  paste(if (one) "row" else "rows", .opal_rows(i), if (one) singular else verb)
}

.opal_data_missing_value <- function(x, table, columns) {
  for (column in columns) {
    bad <- is.na(x[[column]]) | (is.character(x[[column]]) & !nzchar(x[[column]]))
    if (any(bad)) {
      .opal_abort("data_missing_value", sprintf(
        "`%s` %s no %s.", table, .opal_rows_verb(which(bad), "have"), column))
    }
  }
}

# Time: year plus month, or season, or neither (CONFIG-SPEC.md section 3).
.opal_data_check_time <- function(x, table) {
  if (!nrow(x)) return(invisible())
  bad <- is.na(x$year)
  if (!is.integer(x$year)) bad <- bad | !is.finite(x$year) | x$year != round(x$year)
  if (any(bad)) {
    .opal_abort("data_year", sprintf(
      "`%s` %s years that are not whole numbers.", table, .opal_rows_verb(which(bad), "have")))
  }
  bad <- x$year < 1 | x$year > 9999
  if (any(bad)) {
    .opal_abort("data_year", sprintf(
      "`%s` %s years outside 1-9999.", table, .opal_rows_verb(which(bad), "have")))
  }
  bad <- !is.na(x$month) & !is.na(x$season)
  if (any(bad)) {
    .opal_abort("data_time_both", sprintf(
      "`%s` %s both a month and a season; give one, or neither for annual data.",
      table, .opal_rows_verb(which(bad), "give")))
  }
  .opal_data_check_month(x$month, table)
  .opal_data_check_season(x$season, table)
  invisible()
}

# Months and seasons are whole numbers in 1-12 (a season holds at least one
# month); NA means not given, NaN (e.g. a computed 0/0) is invalid.
.opal_data_check_month <- function(month, table) {
  bad <- (!is.na(month) | is.nan(month)) & !(month %in% 1:12)
  if (any(bad)) {
    .opal_abort("data_month_range", sprintf(
      "`%s` %s months that are not whole numbers in 1-12.", table,
      .opal_rows_verb(which(bad), "have")))
  }
}

.opal_data_check_season <- function(season, table) {
  # An upper bound keeps seasons integer (whole doubles above it stay double).
  bad <- is.nan(season) | (!is.na(season) & !(is.finite(season) & season >= 1 &
                                                 season <= .Machine$integer.max &
                                                 season == round(season)))
  if (any(bad)) {
    .opal_abort("data_season_range", sprintf(
      "`%s` %s seasons that are not whole numbers from 1.", table,
      .opal_rows_verb(which(bad), "have")))
  }
}

# Seasons ---------------------------------------------------------------------

.opal_data_seasons <- function(seasons, tables) {
  used <- sort(unique(unlist(lapply(tables, function(x) x$season[!is.na(x$season)]))))
  if (is.null(seasons)) {
    if (!length(used)) return(.opal_data_empty("seasons"))
    n <- max(used)
    if (n > 12 || 12L %% n != 0L) {
      .opal_abort("data_seasons_uneven", sprintf(
        "%s seasons cannot be equal whole months; supply a season table.", format(n, scientific = FALSE)))
    }
    n <- as.integer(n)
    seasons <- .opal_data_frame(list(season = rep(seq_len(n), each = 12L %/% n),
                                     month = 1:12), 12L)
    ranges <- vapply(seq_len(n), function(s) {
      m <- seasons$month[seasons$season == s]
      label <- if (length(m) == 1L) month.abb[m] else paste0(month.abb[min(m)], "-", month.abb[max(m)])
      sprintf("season %d = %s", s, label)
    }, character(1))
    .opal_inform("data_seasons_default", sprintf(
      "No season table given: using %d equal %s from January (%s).",
      n, if (n == 1L) "season" else "seasons", paste(ranges, collapse = ", ")))
    return(seasons)
  }
  .opal_data_missing_value(seasons, "seasons", c("season", "month"))
  .opal_data_check_month(seasons$month, "seasons")
  .opal_data_check_season(seasons$season, "seasons")
  .opal_data_check_duplicates(seasons, "seasons")
  twice <- unique(seasons$month[duplicated(seasons$month)])
  if (length(twice)) {
    m <- twice[1]
    .opal_abort("data_seasons_overlap", sprintf(
      "Month %d is in seasons %s; each month belongs to at most one season.",
      m, .opal_enumerate(sort(unique(seasons$season[seasons$month == m])))))
  }
  # A season is one run of consecutive months, circularly (#239): Dec-Jan-Feb
  # is consecutive and named by the calendar year it ends in.
  for (s in sort(unique(seasons$season))) {
    m <- seasons$month[seasons$season == s]
    if (!.opal_season_consecutive(m)) {
      .opal_abort("data_seasons_noncontiguous", sprintf(
        "Season %d has months %s, which are not consecutive; a season is one run of consecutive months (December, January and February count as consecutive).",
        s, .opal_enumerate(month.abb[sort(m)], max = 12L)))
    }
  }
  unknown <- setdiff(used, seasons$season)
  if (length(unknown)) {
    table <- names(tables)[vapply(tables, function(x) any(x$season %in% unknown), logical(1))][1]
    .opal_abort("data_season_unknown", sprintf(
      "`%s` uses season %s, which is not in the season table.", table,
      .opal_enumerate(unknown)))
  }
  seasons
}

# Overlapping times ---------------------------------------------------------------

# Within one key (catch fleet; index series; composition fleet, type and sex),
# the distinct times must not cover a calendar month twice: an annual row
# covers the months of its year, a seasonal row its season's months (a
# season across the year end reaches into the previous year, #239), a
# monthly row its month. Exact duplicates are data_duplicate.
.opal_data_check_overlap <- function(x, table, key, seasons) {
  if (!nrow(x)) return(invisible())
  time_cols <- c(key, "year", "month", "season")
  id <- do.call(paste, c(unname(as.list(x[time_cols])), sep = "\r"))
  first <- !duplicated(id)
  times <- x[first, time_cols, drop = FALSE]
  covered <- .opal_row_months(times, seasons)
  group <- do.call(paste, c(unname(as.list(times[key])), sep = "\r"))
  n <- lengths(covered)
  months <- data.frame(group = rep(group, n),
                       month = 12L * rep(times$year, n) + unlist(covered),
                       time = rep(seq_len(nrow(times)), n))
  twice <- duplicated(months[c("group", "month")])
  if (!any(twice)) return(invisible())
  # The first calendar month covered twice, and only the rows covering it.
  g <- months$group[twice][1]
  m <- months$month[twice][1]
  clash <- unique(months$time[months$group == g & months$month == m])
  i <- clash[1]
  describe <- vapply(key, function(k) {
    v <- times[[k]][i]
    if (k == "type") v else if (is.na(v)) "sexes combined" else if (k == "sex") v else
      sprintf("%s '%s'", k, v)
  }, character(1))
  rows <- which(id %in% id[first][clash])
  m <- m - 1L  # months are 12 * year + month
  .opal_abort("data_time_overlap", sprintf(
    "`%s` rows %s for %s cover the same calendar month (%s %d); give each calendar month once per %s.",
    table, .opal_rows(rows), paste(describe, collapse = ", "), month.name[m %% 12L + 1L],
    m %/% 12L, paste(key, collapse = ", ")))
}

# Duplicated keys -----------------------------------------------------------------

.opal_data_check_duplicates <- function(x, table) {
  key <- .opal_data_schema[[table]]$key
  if (nrow(x) < 2L) return(invisible())
  dup <- duplicated(x[key]) | duplicated(x[key], fromLast = TRUE)
  if (any(dup)) {
    first <- which(duplicated(x[key]))[1]
    example <- paste(vapply(key, function(k) {
      v <- x[[k]][first]
      if (is.character(v) && !is.na(v)) sprintf("%s '%s'", k, v) else sprintf("%s %s", k, format(v))
    }, character(1)), collapse = ", ")
    .opal_abort("data_duplicate", sprintf(
      "`%s` has %d rows with the same %s (first: %s).", table, sum(dup),
      .opal_enumerate(key, max = 10L), example))
  }
  invisible()
}

# Fleets ------------------------------------------------------------------------

.opal_data_fleets <- function(fleets, tables) {
  named <- unique(c(tables$catch$fleet, tables$indices$fleet, tables$compositions$fleet))
  named <- named[!is.na(named) & nzchar(named)]
  fleets <- if (is.null(fleets)) {
    .opal_data_frame(list(fleet = named, type = .opal_na("chr", length(named)),
                          units = .opal_na("chr", length(named)), label = .opal_na("chr", length(named)),
                          area = .opal_na("chr", length(named))), length(named))
  } else .opal_data_table(fleets, "fleets")
  .opal_data_missing_value(fleets, "fleets", "fleet")
  bad <- !is.na(fleets$area) & !nzchar(fleets$area)
  if (any(bad)) {
    .opal_abort("data_missing_value", sprintf(
      "`fleets` %s no area (use NA for the only area).", .opal_rows_verb(which(bad), "have")))
  }
  .opal_data_check_duplicates(fleets, "fleets")
  bad <- !is.na(fleets$type) & !(fleets$type %in% .opal_fleet_types)
  if (any(bad)) {
    i <- which(bad)[1]
    .opal_abort("data_fleet_type", sprintf(
      "Fleet '%s' has type '%s'; use \"fishery\" or \"survey\".", fleets$fleet[i], fleets$type[i]))
  }
  .opal_data_check_units(fleets$units, "fleets")
  with_catch <- fleets$fleet %in% tables$catch$fleet
  fleets$type[is.na(fleets$type)] <- ifelse(with_catch[is.na(fleets$type)], "fishery", "survey")
  no_label <- is.na(fleets$label) | !nzchar(fleets$label)
  fleets$label[no_label] <- fleets$fleet[no_label]
  fleets
}

# Catch, fleet and index units: a name of the unit catalogue (opal_units())
# of dimension mass or count, or "weight" / "numbers" (the model's units).
.opal_data_check_units <- function(units, table) {
  dimension <- .opal_unit_dimension(units)
  bad <- !is.na(units) & is.na(dimension)
  if (any(bad)) {
    .opal_abort("data_units", sprintf("Units '%s' are not allowed; use %s.", units[bad][1],
                                      .opal_units_allowed()))
  }
  bad <- !is.na(units) & !(dimension %in% c("mass", "count"))
  if (any(bad)) {
    u <- units[bad][1]
    .opal_abort("data_units_dimension", sprintf(
      "`%s` %s units '%s', a %s; %s units are a mass or a count.", table,
      .opal_rows_verb(which(units == u), "have"), u, dimension[bad][1],
      if (table == "indices") "index" else "catch"))
  }
}

# The catch and index units, for messages.
.opal_units_allowed <- function() {
  sprintf("\"weight\" or \"numbers\" (the model's units) or a unit name: %s (mass), %s (count)",
          paste(.opal_unit_names("mass"), collapse = ", "),
          paste(.opal_unit_names("count"), collapse = ", "))
}

# "a and b" for a units message: "both weight and numbers", "t, kg and lb".
.opal_units_list <- function(units) {
  units <- unique(units)
  paste0(if (length(units) == 2L) "both " else "", .opal_enumerate(units))
}

.opal_data_unknown_fleet <- function(x, table, fleets) {
  bad <- !(x$fleet %in% fleets$fleet)
  if (any(bad)) {
    fleet <- x$fleet[bad][1]
    .opal_abort("data_unknown_fleet", sprintf(
      "`%s` %s fleet '%s', which is not in `fleets`.", table,
      .opal_rows_verb(which(x$fleet == fleet), "name"), fleet))
  }
}

# Catch units: one per fleet, from `catch`, else the fleet's `units` (one of
# them is required for a fleet with catch). Fleets without catch keep their
# given units (NA when none).
.opal_data_fleet_units <- function(fleets, catch) {
  from_catch <- tapply(catch$units, factor(catch$fleet, levels = fleets$fleet),
                       function(u) u[1])
  fill <- is.na(fleets$units) & !is.na(from_catch[fleets$fleet])
  fleets$units[fill] <- unname(from_catch[fleets$fleet[fill]])
  fleets
}

# Catch -------------------------------------------------------------------------

.opal_data_catch <- function(catch, fleets) {
  if (!nrow(catch)) return(catch)
  .opal_data_missing_value(catch, "catch", "fleet")
  .opal_data_unknown_fleet(catch, "catch", fleets)
  survey <- fleets$fleet[fleets$type == "survey"]
  bad <- catch$fleet %in% survey
  if (any(bad)) {
    .opal_abort("data_survey_catch", sprintf(
      "Fleet '%s' is a survey but has catch rows; make it a fishery or remove the catch.",
      catch$fleet[bad][1]))
  }
  bad <- !is.finite(catch$value) | catch$value < 0
  if (any(bad)) {
    lines <- vapply(unique(catch$fleet[bad]), function(f) sprintf(
      "Catch for fleet '%s' is negative or missing in %s.", f,
      .opal_enumerate(catch$year[bad & catch$fleet == f])), character(1))
    .opal_abort("data_catch_negative", paste(lines, collapse = "\n"))
  }
  .opal_data_check_units(catch$units, "catch")
  fleet_units <- fleets$units[match(catch$fleet, fleets$fleet)]
  missing <- character()
  for (f in unique(catch$fleet)) {
    rows <- catch$fleet == f
    given <- unique(catch$units[rows][!is.na(catch$units[rows])])
    if (length(given) > 1L) {
      .opal_abort("data_units_mixed", sprintf(
        "Fleet '%s' has catch in %s; use one unit per fleet.", f, .opal_units_list(given)))
    }
    declared <- fleet_units[rows][1]
    if (length(given) && !is.na(declared) && given != declared) {
      .opal_abort("data_units_mixed", sprintf(
        "Fleet '%s' has units \"%s\" in `fleets` but catch in \"%s\"; use one unit per fleet.",
        f, declared, given))
    }
    units <- unique(c(declared, given))
    units <- units[!is.na(units)]
    if (!length(units)) {
      missing <- c(missing, f)
      next
    }
    catch$units[rows] <- units
  }
  if (length(missing)) {
    .opal_abort("data_units_missing", sprintf(
      "No catch units given for %s %s; set `units` in `catch` or `fleets`: %s.",
      if (length(missing) == 1L) "fleet" else "fleets",
      .opal_enumerate(missing, quote = TRUE), .opal_units_allowed()))
  }
  .opal_data_check_duplicates(catch, "catch")
  catch
}

# Indices -----------------------------------------------------------------------

.opal_data_indices <- function(indices, fleets) {
  has_cv <- "cv" %in% names(indices)
  if (!nrow(indices)) {
    indices$cv <- NULL
    return(indices)
  }
  .opal_data_missing_value(indices, "indices", c("index", "fleet"))
  bad <- !(indices$fleet %in% fleets$fleet)
  if (any(bad)) {
    i <- which(bad)[1]
    .opal_abort("data_index_fleet", sprintf(
      "Index '%s' names fleet '%s', which is not in `fleets`.", indices$index[i], indices$fleet[i]))
  }
  bad <- !is.finite(indices$value) | indices$value <= 0
  if (any(bad)) {
    lines <- vapply(unique(indices$index[bad]), function(s) sprintf(
      "Index '%s' has values that are zero, negative or missing in %s.", s,
      .opal_enumerate(indices$year[bad & indices$index == s])), character(1))
    .opal_abort("data_index_value", paste(lines, collapse = "\n"))
  }
  given_sd <- !is.na(indices$sd_log)
  given_cv <- if (has_cv) !is.na(indices$cv) else rep(FALSE, nrow(indices))
  spread <- ifelse(given_sd, indices$sd_log, if (has_cv) indices$cv else NA_real_)
  bad <- given_sd == given_cv | !(spread > 0) | !is.finite(spread)
  bad[is.na(bad)] <- TRUE
  # Both columns in use (even in different rows) is an error.
  if (any(given_sd) && any(given_cv)) bad <- bad | given_cv
  if (any(bad)) {
    .opal_abort("data_index_sd", sprintf(
      "Index '%s' needs one of `cv` or `sd_log`, positive.", indices$index[bad][1]))
  }
  if (any(given_cv)) {
    indices$sd_log[given_cv] <- sqrt(log1p(indices$cv[given_cv]^2))
    bad <- given_cv & !(is.finite(indices$sd_log) & indices$sd_log > 0)
    if (any(bad)) {
      .opal_abort("data_index_sd", sprintf(
        "Index '%s' needs one of `cv` or `sd_log`, positive.", indices$index[bad][1]))
    }
    .opal_inform("data_index_cv",
                 "Index CVs converted to SDs of log(value): sd_log = sqrt(log(1 + cv^2)).")
  }
  indices$cv <- NULL
  .opal_data_check_units(indices$units, "indices")
  indices$units <- .opal_data_index_units(indices)
  .opal_data_check_series(indices)
  .opal_data_check_duplicates(indices, "indices")
  indices
}

# NA units of a series take the series' given unit; an all-NA series is
# "numbers". Mixed given units are left for .opal_data_check_series().
.opal_data_index_units <- function(indices) {
  units <- indices$units
  for (s in unique(indices$index)) {
    rows <- indices$index == s
    given <- unique(units[rows & !is.na(units)])
    if (length(given) <= 1L) units[rows & is.na(units)] <- if (length(given)) given else "numbers"
  }
  units
}

# One series has one unit and one fleet (one catchability per series).
.opal_data_check_series <- function(indices) {
  for (s in unique(indices$index)) {
    rows <- indices$index == s
    units <- unique(indices$units[rows & !is.na(indices$units)])
    if (length(units) > 1L) {
      .opal_abort("data_index_units_mixed", sprintf(
        "Index '%s' has rows in %s; use one unit per series.", s, .opal_units_list(units)))
    }
    fleets <- unique(indices$fleet[rows])
    if (length(fleets) > 1L) {
      .opal_abort("data_index_fleet_mixed", sprintf(
        "Index '%s' has rows from fleets %s; use one fleet per series.", s,
        .opal_enumerate(fleets, quote = TRUE)))
    }
  }
}

# Compositions ------------------------------------------------------------------

# The sample of each row: rows sharing fleet, type, time and sex.
.opal_comp_sample <- function(x) {
  key <- c("fleet", "type", "year", "month", "season", "sex")
  id <- do.call(paste, c(unname(as.list(x[key])), sep = "\r"))
  match(id, unique(id))
}

.opal_comp_time <- function(x, i) {
  time <- sprintf("year %d", x$year[i])
  if (!is.na(x$month[i])) time <- sprintf("%s, month %d", time, x$month[i])
  if (!is.na(x$season[i])) time <- sprintf("%s, season %s", time, format(x$season[i]))
  if (!is.na(x$sex[i])) time <- sprintf("%s (%s)", time, x$sex[i])
  time
}

.opal_data_compositions <- function(comps, fleets) {
  if (!nrow(comps)) return(comps)
  .opal_data_missing_value(comps, "compositions", c("fleet", "type", "bin_lower", "bin_upper"))
  .opal_data_unknown_fleet(comps, "compositions", fleets)
  bad <- !(comps$type %in% .opal_comp_types)
  if (any(bad)) {
    .opal_abort("data_comp_type", sprintf(
      "Composition type '%s' is not allowed; use \"length\" or \"weight\".", comps$type[bad][1]))
  }
  bad <- !is.na(comps$sex) & !(comps$sex %in% .opal_sexes)
  if (any(bad)) {
    .opal_abort("data_comp_sex", sprintf(
      "Composition sex '%s' is not allowed; use \"female\", \"male\", or NA for sexes combined.",
      comps$sex[bad][1]))
  }
  bad <- is.na(comps$count) | comps$count < 0 | !is.finite(comps$count)
  if (any(bad)) {
    i <- which(bad)[1]
    .opal_abort("data_comp_count", sprintf(
      "Composition counts must be zero or positive (fleet '%s', %s).",
      comps$fleet[i], .opal_comp_time(comps, i)))
  }
  .opal_data_check_duplicates(comps, "compositions")
  sample <- .opal_comp_sample(comps)
  .opal_data_check_bin_units(comps, sample)
  .opal_data_check_bins(comps, sample)
  totals <- tapply(comps$count, sample, sum)
  empty <- which(totals == 0)
  if (length(empty)) {
    drop <- sample %in% empty
    first <- !duplicated(sample) & drop
    .opal_inform("data_comp_empty", sprintf(
      "%d composition %s with no fish %s dropped (%s).", length(empty),
      if (length(empty) == 1L) "sample" else "samples",
      if (length(empty) == 1L) "was" else "were",
      .opal_enumerate(comps$fleet[first], quote = TRUE)))
    comps <- comps[!drop, , drop = FALSE]
    row.names(comps) <- NULL
  }
  comps
}

# Bin units (#255), when the column is given: a length unit for length
# samples, a mass unit for weight samples, NA for the model's units; one per
# sample.
.opal_data_check_bin_units <- function(comps, sample) {
  units <- comps$bin_units
  if (is.null(units)) return(invisible())
  dimension <- .opal_unit_dimension(units)
  bad <- !is.na(units) & (is.na(dimension) | units %in% .opal_unit_keywords)
  if (any(bad)) {
    .opal_abort("data_units", sprintf(
      "Units '%s' are not allowed as bin units; use %s (lengths), %s (weights), or NA for the model's units.",
      units[bad][1], paste(.opal_unit_names("length"), collapse = ", "),
      paste(.opal_unit_names("mass"), collapse = ", ")))
  }
  mixed <- tapply(units, sample, function(u) length(unique(u)) > 1L)
  if (any(mixed)) {
    s <- as.integer(names(mixed)[mixed][1])
    i <- which(sample == s)[1]
    shown <- unique(units[sample == s])
    shown[is.na(shown)] <- "the model's units (NA)"
    .opal_abort("data_comp_bin_units_mixed", sprintf(
      "The %s composition for fleet '%s' in %s has bins in %s; use one bin unit per sample.",
      comps$type[i], comps$fleet[i], .opal_comp_time(comps, i), .opal_units_list(shown)))
  }
  wanted <- ifelse(comps$type == "length", "length", "mass")
  bad <- !is.na(units) & dimension != wanted
  if (any(bad)) {
    i <- which(bad)[1]
    .opal_abort("data_units_dimension", sprintf(
      "The %s composition for fleet '%s' in %s has bin units '%s', a %s; %s bins take %s.",
      comps$type[i], comps$fleet[i], .opal_comp_time(comps, i), units[i], dimension[i],
      comps$type[i], .opal_enumerate(.opal_unit_names(wanted[i]), max = 10L)))
  }
  invisible()
}

# Within a sample, bins sorted by lower edge must be non-empty and each must
# start where the previous one ends (up to rounding).
.opal_data_check_bins <- function(comps, sample) {
  o <- order(sample, comps$bin_lower)
  lower <- comps$bin_lower[o]
  upper <- comps$bin_upper[o]
  s <- sample[o]
  open <- !is.finite(lower) | !is.finite(upper)
  if (any(open)) {
    i <- o[which(open)[1]]
    .opal_abort("data_comp_bins", sprintf(
      "The %s composition for fleet '%s' in %s has bin edges that are not finite; give the plus group a finite upper edge.",
      comps$type[i], comps$fleet[i], .opal_comp_time(comps, i)))
  }
  negative <- lower < 0
  if (any(negative)) {
    i <- o[which(negative)[1]]
    .opal_abort("data_comp_bins", sprintf(
      "The %s composition for fleet '%s' in %s has negative bin edges; bin edges must be non-negative.",
      comps$type[i], comps$fleet[i], .opal_comp_time(comps, i)))
  }
  bad <- upper <= lower
  n <- length(o)
  if (n > 1L) {
    same <- s[-1] == s[-n]
    width <- upper - lower
    tol <- 1e-8 * pmax(abs(upper[-n]), pmin(width[-n], width[-1]))
    gap <- same & abs(lower[-1] - upper[-n]) > tol
    bad[-1] <- bad[-1] | gap
  }
  if (any(bad)) {
    i <- o[which(bad)[1]]
    .opal_abort("data_comp_bins", sprintf(
      "The %s composition for fleet '%s' in %s has bins that overlap or leave gaps.",
      comps$type[i], comps$fleet[i], .opal_comp_time(comps, i)))
  }
}

# Print and summary -----------------------------------------------------------

.opal_time_kind <- function(x) {
  ifelse(!is.na(x$month), "monthly", ifelse(!is.na(x$season), "seasonal", "annual"))
}

.opal_years <- function(year) {
  if (!length(year)) return(NA_character_)
  if (all(is.na(year))) return(NA_character_)
  r <- range(year, na.rm = TRUE)
  if (r[1] == r[2]) as.character(r[1]) else paste0(r[1], "-", r[2])
}

#' Summarise observation data
#'
#' `summary()` of an [opal_data()] object gives one row per fleet (type,
#' units, catch, index and composition counts and years, and the bin units
#' of its composition samples when `compositions$bin_units` is given,
#' `"model"` for the model's units) and one row per index series; `print()`
#' shows an overview of each table.
#'
#' @param object,x An `opal_data` object, or its summary.
#' @param ... Unused.
#' @return `summary()` returns a `summary.opal_data` list with data frames
#'   `fleets` and `indices`; the print methods return their argument
#'   invisibly.
#' @examples
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2003,
#'                      value = c(120, 135, 110), units = "weight"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9),
#'                        sd_log = 0.2))
#' summary(dat)
#' @export
summary.opal_data <- function(object, ...) {
  fleets <- object$fleets
  catch <- object$catch
  comps <- object$compositions
  sample <- if (nrow(comps)) .opal_comp_sample(comps) else integer()
  first <- !duplicated(sample)
  samples <- function(f, type) sum(first & comps$fleet == f & comps$type == type)
  per_fleet <- .opal_data_frame(list(
    fleet = fleets$fleet,
    type = fleets$type,
    units = fleets$units,
    catch_rows = vapply(fleets$fleet, function(f) sum(catch$fleet == f), integer(1), USE.NAMES = FALSE),
    catch_years = vapply(fleets$fleet, function(f) .opal_years(catch$year[catch$fleet == f]),
                         character(1), USE.NAMES = FALSE),
    catch_total = vapply(fleets$fleet, function(f) sum(catch$value[catch$fleet == f]),
                         numeric(1), USE.NAMES = FALSE),
    index_rows = vapply(fleets$fleet, function(f) sum(object$indices$fleet == f), integer(1),
                        USE.NAMES = FALSE),
    length_samples = vapply(fleets$fleet, samples, integer(1), type = "length", USE.NAMES = FALSE),
    weight_samples = vapply(fleets$fleet, samples, integer(1), type = "weight", USE.NAMES = FALSE)),
    nrow(fleets))
  if (!is.null(comps$bin_units)) {
    # Bin units of the fleet's samples (only when the column was given).
    shown <- ifelse(is.na(comps$bin_units), "model", comps$bin_units)
    per_fleet$bin_units <- vapply(fleets$fleet, function(f) {
      u <- shown[first & comps$fleet == f]
      if (length(u)) .opal_enumerate(u, max = 10L) else NA_character_
    }, character(1), USE.NAMES = FALSE)
  }
  indices <- object$indices
  series <- unique(indices$index)
  per_index <- .opal_data_frame(list(
    index = series,
    fleet = vapply(series, function(s) .opal_enumerate(indices$fleet[indices$index == s]),
                   character(1), USE.NAMES = FALSE),
    units = vapply(series, function(s) .opal_enumerate(indices$units[indices$index == s]),
                   character(1), USE.NAMES = FALSE),
    rows = vapply(series, function(s) sum(indices$index == s), integer(1), USE.NAMES = FALSE),
    years = vapply(series, function(s) .opal_years(indices$year[indices$index == s]),
                   character(1), USE.NAMES = FALSE),
    mean_sd_log = vapply(series, function(s) mean(indices$sd_log[indices$index == s]),
                         numeric(1), USE.NAMES = FALSE)),
    length(series))
  structure(list(fleets = per_fleet, indices = per_index),
            class = c("summary.opal_data", "list"))
}

#' @rdname summary.opal_data
#' @export
print.summary.opal_data <- function(x, ...) {
  cat("<opal_data> fleets\n")
  if (nrow(x$fleets)) print(x$fleets, row.names = FALSE) else cat("  none\n")
  cat("\nIndices\n")
  if (nrow(x$indices)) print(x$indices, row.names = FALSE) else cat("  none\n")
  invisible(x)
}

#' @rdname summary.opal_data
#' @export
print.opal_data <- function(x, ...) {
  describe_time <- function(table) {
    if (!nrow(table)) return("")
    kinds <- unique(.opal_time_kind(table))
    years <- .opal_years(table$year)
    sprintf(", %s %s (%s)", if (grepl("-", years)) "years" else "year", years,
            paste(kinds, collapse = ", "))
  }
  fleets <- x$fleets
  n_fishery <- sum(fleets$type == "fishery", na.rm = TRUE)
  cat("<opal_data>\n")
  cat(sprintf("Fleets: %d (%d %s, %d %s)\n", nrow(fleets),
              n_fishery, if (n_fishery == 1L) "fishery" else "fisheries",
              nrow(fleets) - n_fishery, if (nrow(fleets) - n_fishery == 1L) "survey" else "surveys"))
  cat(sprintf("Catch: %d rows%s\n", nrow(x$catch), describe_time(x$catch)))
  cat(sprintf("Indices: %d series, %d rows%s\n", length(unique(x$indices$index)),
              nrow(x$indices), describe_time(x$indices)))
  comps <- x$compositions
  if (nrow(comps)) {
    sample <- .opal_comp_sample(comps)
    first <- !duplicated(sample)
    cat(sprintf("Compositions: %d length and %d weight samples, %d rows%s\n",
                sum(first & comps$type == "length"), sum(first & comps$type == "weight"),
                nrow(comps), describe_time(comps)))
  } else cat("Compositions: none\n")
  if (nrow(x$seasons)) {
    cat(sprintf("Seasons: %d (season-to-month table)\n", length(unique(x$seasons$season))))
  }
  invisible(x)
}
