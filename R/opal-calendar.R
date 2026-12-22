# Calendar time of data rows, model years and steps (#239) ---------------------
#
# dev/CONFIG-SPEC.md section 4 (time) and 5.1 (calendar). One set of helpers
# places every data row in time, for opal_config(), opal_data()'s overlap
# check and plot.opal_data(), so the three agree:
#
# * A row covers months: its month, its season's months (from the season
#   table) or, for an annual row, the twelve months of its calendar year.
# * A season is one run of consecutive months, circularly (opal_data()
#   rejects others). A season whose months cross the year end is named by
#   the calendar year it ends in: "year Y, season Dec-Feb" is December Y-1
#   to February Y. Its months are unwrapped, December as month 0 of Y, so its
#   midpoint is mid-January of Y.
# * Months are counted on one absolute scale, 12 * year + month - 1 (so
#   December Y-1 is 12 * Y - 1), and steps are whole months
#   (12 * dt is whole), which keeps every step lookup exact.

# The months of a season in run order, unwrapped: in a season whose months
# cross the year end (12, 1, 2), the months before the year end become 0,
# -1, ... (December = 0). Months that are not one run (opal_data() rejects
# them) are returned sorted, as given.
.opal_season_months <- function(months) {
  months <- sort(unique(as.integer(months)))
  if (length(months) == 12L) return(months)
  starts <- months[!(((months - 2L) %% 12L) + 1L) %in% months]
  if (length(starts) == 1L && starts > months[1]) {
    months[months >= starts] <- months[months >= starts] - 12L
    months <- sort(months)
  }
  months
}

# Do these months form one run of consecutive months (circularly)?
.opal_season_consecutive <- function(months) {
  months <- unique(as.integer(months))
  length(months) == 12L || sum(!(((months - 2L) %% 12L) + 1L) %in% months) == 1L
}

# The (unwrapped) months each row of a data table covers: a list with one
# integer vector per row.
.opal_row_months <- function(d, seasons) {
  n <- nrow(d)
  out <- rep(list(1:12), n)
  monthly <- which(!is.na(d$month))
  out[monthly] <- as.list(as.integer(d$month[monthly]))
  seasonal <- which(is.na(d$month) & !is.na(d$season))
  if (length(seasonal)) {
    by_season <- lapply(split(seasons$month, seasons$season), .opal_season_months)
    out[seasonal] <- by_season[as.character(d$season[seasonal])]
  }
  out
}

# Absolute month of the start of model year `year` (12 * calendar year +
# month - 1): a model year runs from year_start_month and is named by the
# calendar year it ends in (October 2020 - September 2021 is 2021 when
# year_start_month = 10).
.opal_year_origin <- function(year, year_start_month) {
  12L * (as.integer(year) - (year_start_month != 1L)) + as.integer(year_start_month) - 1L
}

# The calendar table (CONFIG-SPEC section 5.1): one row per step of model
# years first_year to last_year.
.opal_calendar <- function(first_year, last_year, dt, year_start_month) {
  per_year <- as.integer(round(1 / dt))
  k <- 12L %/% per_year
  n <- (as.integer(last_year) - as.integer(first_year) + 1L) * per_year
  step <- seq_len(n)
  origin <- .opal_year_origin(first_year, year_start_month)
  .opal_data_frame(list(
    step = step,
    year = as.integer(first_year) + (step - 1L) %/% per_year,
    step_in_year = (step - 1L) %% per_year + 1L,
    t_start = (origin + (step - 1L) * k) / 12,
    dt = rep(1 / per_year, n)), n)
}

# The timing of each data row on a calendar (CONFIG-SPEC section 4, with the
# rules of #239):
#
# * `split = FALSE` (indices, compositions): one part per row, in the step
#   that contains the midpoint of the row's months, at its exact fraction.
# * `split = TRUE` (catch): one part per step that the row's months fall in;
#   `share` is the share of the row's months in that step (months inside /
#   months of the row) and `fraction` the midpoint of those months within
#   the step. A row inside one step is one part with share 1.
#
# Steps are numbered from the calendar's first step (model year
# `first_year`); parts before or after the calendar get steps < 1 or beyond
# its end, and their model years accordingly. Returns a data frame with one
# row per part: `row` (row of `d`), `step`, `year` (model year),
# `step_in_year`, `t` (calendar time of the part's midpoint), `fraction`,
# `share` and `months` (number of the row's months in the part).
.opal_row_timing <- function(d, seasons, first_year, dt, year_start_month, split = FALSE) {
  per_year <- as.integer(round(1 / dt))
  k <- 12L %/% per_year
  origin <- .opal_year_origin(first_year, year_start_month)
  if (!nrow(d)) {
    return(.opal_data_frame(list(row = integer(), step = integer(), year = integer(),
                                 step_in_year = integer(), t = numeric(), fraction = numeric(),
                                 share = numeric(), months = integer()), 0L))
  }
  months <- .opal_row_months(d, seasons)
  n_months <- lengths(months)
  row <- rep(seq_len(nrow(d)), n_months)
  # Month midpoints, in months from the calendar start.
  mid <- 12 * rep(as.integer(d$year), n_months) + unlist(months) - 1L - origin + 0.5
  if (split) {
    step <- as.integer(floor(mid / k)) + 1L
    new <- c(TRUE, row[-1] != row[-length(row)] | step[-1] != step[-length(step)])
    part <- cumsum(new)
    count <- tabulate(part)
    centre <- as.vector(rowsum(mid, part, reorder = FALSE)) / count
    row <- row[new]
    step <- step[new]
    share <- count / n_months[row]
  } else {
    centre <- as.vector(rowsum(mid, row, reorder = FALSE)) / n_months
    row <- unique(row)
    step <- as.integer(floor(centre / k)) + 1L
    count <- n_months[row]
    share <- rep(1, length(row))
  }
  .opal_data_frame(list(
    row = row, step = step,
    year = as.integer(first_year) + (step - 1L) %/% per_year,
    step_in_year = (step - 1L) %% per_year + 1L,
    t = (origin + centre) / 12,
    fraction = (centre - (step - 1L) * k) / k,
    share = share, months = as.integer(count)), length(row))
}

# One catch pulse per fleet and step from the parts of its rows (#239,
# decision 3; CONFIG-SPEC section 4.3 "finer"): the step's catch is the sum
# of value x share, taken at the catch-weighted mean of the parts' fractions.
# For the data-driven timing of later stages (stage 6); stage 1a writes
# f = 0 (section 5.13). `parts` is .opal_row_timing(catch, split = TRUE).
.opal_catch_pulses <- function(catch, parts) {
  # Catch rows with value 0 mean no catch (CONFIG-SPEC section 3.2).
  parts <- parts[catch$value[parts$row] > 0, , drop = FALSE]
  value <- catch$value[parts$row] * parts$share
  if (!nrow(parts)) {
    return(.opal_data_frame(list(fleet = character(), step = integer(), year = integer(),
                                 value = numeric(), fraction = numeric()), 0L))
  }
  key <- paste(catch$fleet[parts$row], parts$step, sep = "\r")
  first <- !duplicated(key)
  total <- as.vector(rowsum(value, key, reorder = FALSE))
  weighted <- as.vector(rowsum(value * parts$fraction, key, reorder = FALSE))
  .opal_data_frame(list(fleet = catch$fleet[parts$row][first], step = parts$step[first],
                        year = parts$year[first], value = total, fraction = weighted / total),
                   sum(first))
}

# "step 56 (model year 1967, step 4 of 4)": a model step named by the
# calendar's model year and, with several steps a year, its step within the
# year (#347). `calendar` has `step`, `year` and `step_in_year`; without it
# (a 0.2.0 object built without a configuration) only the step.
.opal_step_label <- function(step, calendar = NULL) {
  i <- if (is.null(calendar)) NA_integer_ else match(step, calendar$step)
  if (is.na(i)) return(sprintf("step %d", step))
  per_year <- max(calendar$step_in_year)
  if (per_year > 1L) {
    sprintf("step %d (model year %d, step %d of %d)", step, calendar$year[i],
            calendar$step_in_year[i], per_year)
  } else {
    sprintf("step %d (model year %d)", step, calendar$year[i])
  }
}
