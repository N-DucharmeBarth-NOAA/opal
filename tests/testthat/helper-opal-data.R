# The observations of an opal 0.2.0 data list as opal_data() tables (#238).
# A test helper only: opal_from_legacy() (#242) is the supported conversion.
# Step `y` of a model with `steps_per_year` steps is dated at the first month
# of its step (annual steps: no month), from calendar year `first_year`.
legacy_observation_tables <- function(data, first_year, steps_per_year,
                                      lf = NULL, wf = NULL) {
  stopifnot(data$n_season == 1)
  n_fleet <- data$n_fishery
  names <- sprintf(paste0("fleet_%0", nchar(n_fleet), "d"), seq_len(n_fleet))
  year_of <- function(y) as.integer(first_year + (y - 1) %/% steps_per_year)
  month_of <- function(y) {
    if (steps_per_year == 1) NA_integer_ else
      as.integer(12 / steps_per_year * ((y - 1) %% steps_per_year) + 1)
  }
  units <- c("weight", "numbers")

  # Positive entries only: wcpo_bet holds -1 (MFCL's missing-catch code;
  # opal_baseline has it set to 0 since #321) for fleet 12 in step 265, which the 0.2.0 engine
  # treats as no catch (it removes catch only where catch_obs_ysf > 0).
  # which(arr.ind = TRUE) keeps the dimensions with one step or one fishery.
  where <- which(data$catch_obs_ysf > 0, arr.ind = TRUE)
  catch <- data.frame(y = where[, 1], f = where[, 3], value = data$catch_obs_ysf[where])
  catch <- data.frame(fleet = names[catch$f], year = year_of(catch$y),
                      month = month_of(catch$y), value = catch$value,
                      units = units[data$catch_units_f[catch$f]])

  cpue <- data$cpue_data
  indices <- data.frame(
    index = paste0("index_", if ("index" %in% names(cpue)) cpue[["index"]] else 1L),
    fleet = names[cpue$fishery], year = year_of(cpue$ts), month = month_of(cpue$ts),
    value = cpue$value, sd_log = cpue$se, units = units[cpue$units])

  comps <- list()
  if (!is.null(data$lf_obs_in)) {
    comps$length <- matrix_compositions(data$lf_obs_in * data$lf_n, data$len_lower,
                                        data$len_upper, names[data$lf_fishery],
                                        data$lf_year, "length", year_of, month_of)
  } else if (!is.null(lf)) {
    comps$length <- long_compositions(lf, data$len_bin_width, names, "length", year_of, month_of)
  }
  if (!is.null(data$wf_obs_in)) {
    comps$weight <- matrix_compositions(data$wf_obs_in * data$wf_n, data$wt_lower,
                                        data$wt_upper, names[data$wf_fishery],
                                        data$wf_year, "weight", year_of, month_of)
  } else if (!is.null(wf)) {
    comps$weight <- long_compositions(wf, 1, names, "weight", year_of, month_of)
  }
  compositions <- if (length(comps)) do.call(rbind, unname(comps))

  fleets <- data.frame(fleet = names, type = "fishery", units = units[data$catch_units_f])
  list(fleets = fleets, catch = catch, indices = indices, compositions = compositions)
}

# Samples in rows, bins in columns (0.2.0's lf_obs_in, wf_obs_in).
matrix_compositions <- function(counts, lower, upper, fleet, step, type, year_of, month_of) {
  n_bin <- length(lower)
  counts <- matrix(counts, ncol = n_bin)
  data.frame(fleet = rep(fleet, each = n_bin), type = type,
             year = rep(year_of(step), each = n_bin),
             month = rep(month_of(step), each = n_bin),
             bin_lower = rep(lower, nrow(counts)), bin_upper = rep(upper, nrow(counts)),
             count = as.vector(t(counts)))
}

# The long MFCL extracts (wcpo_bet_lf, wcpo_bet_wf): one row per fishery,
# step and bin, `bin` the lower edge.
long_compositions <- function(x, width, names, type, year_of, month_of) {
  data.frame(fleet = names[x$fishery], type = type, year = year_of(x$ts),
             month = month_of(x$ts), bin_lower = x$bin, bin_upper = x$bin + width,
             count = x$value)
}
