# opal_config(), the calendar and data-row timing (#239) ----------------------------

# Muffles the warning about model years with part of the catch, which data of a few months
# give; its own tests are at the end.
part_years <- function(x) suppressWarnings(x, classes = "opal_config_years_incomplete")

quiet_config <- function(...) part_years(suppressMessages(opal_config(...)))

# Muffles the length-grid message (#241) of data with length compositions.
quiet_grid <- function(expr) {
  withCallingHandlers(expr, opal_config_default_derived = function(m) {
    invokeRestart("muffleMessage")
  })
}

annual_data <- function() {
  opal_data(catch = data.frame(fleet = "ll", year = 2001:2003, value = c(120, 135, 110),
                               units = "t"),
            indices = data.frame(index = "cpue", fleet = "ll", year = 2001:2003, month = 5,
                                 value = c(1.2, 1, 0.9), sd_log = 0.2))
}

# Seasons: 1 = Dec-Feb (across the year end), 2 = Mar-May, 3 = Jun-Aug, 4 = Sep-Nov.
djf_seasons <- data.frame(season = rep(1:4, each = 3), month = c(12, 1:11))

test_that("the calendar has one row per step, model years named by their end", {
  cal <- .opal_calendar(2001L, 2003L, 0.25, 1L)
  expect_identical(names(cal), c("step", "year", "step_in_year", "t_start", "dt"))
  expect_identical(cal$step, 1:12)
  expect_identical(cal$year, rep(2001:2003, each = 4))
  expect_identical(cal$step_in_year, rep(1:4, 3))
  expect_equal(cal$t_start, 2001 + (0:11) / 4)
  expect_identical(cal$dt, rep(0.25, 12))
  # October-September years: model year 2021 starts in October 2020.
  cal <- .opal_calendar(2021L, 2022L, 1, 10L)
  expect_equal(cal$t_start, c(2020.75, 2021.75))
  cal <- .opal_calendar(2001L, 2001L, 1 / 3, 1L)
  expect_equal(cal$t_start, 2001 + c(0, 4, 8) / 12)
})

test_that("opal_config() builds every table with the spec's columns", {
  expect_message(expect_message(cfg <- opal_config(annual_data()),
                                class = "opal_config_dt_default"),
                 class = "opal_config_catch_method_default")
  expect_s3_class(cfg, "opal_config")
  expect_identical(names(cfg), c("data", names(.opal_config_schema)))
  for (table in names(.opal_config_schema)) {
    expect_identical(names(cfg[[table]]), names(.opal_config_schema[[table]]), info = table)
  }
  # #241 fills the structure tables (test-opal-structure.R), #240 parameters
  # and likelihood.
  for (table in c("phases")) {
    expect_identical(nrow(cfg[[table]]), 0L, info = table)
  }
  expect_identical(.opal_setting(cfg, "dt"), 1)
  expect_identical(.opal_setting(cfg, "catch_method"), "harvest_rate")
  expect_identical(.opal_setting(cfg, "first_year"), 2001L)
  expect_identical(.opal_setting(cfg, "last_year"), 2003L)
  expect_identical(.opal_setting(cfg, "length_units"), "cm")
  expect_identical(.opal_setting(cfg, "mass_units"), "kg")
  expect_identical(.opal_setting(cfg, "count_units"), "1000s")
  expect_identical(.opal_setting(cfg, "min_age"), 1)
  expect_identical(.opal_setting(cfg, "catch_newton_steps"), 3L)
  expect_null(.opal_setting(cfg, "newton_steps"))
  expect_true(all(is.na(cfg$settings$target)))
  expect_identical(cfg$data, annual_data())
  expect_output(print(cfg), "model years 2001-2003, 1 step per year")
  expect_output(print(cfg), "biomass t")
})

test_that("an opal_config round-trips through opal_config() unchanged", {
  cfg <- quiet_config(annual_data(), dt = 0.25)
  expect_identical(opal_config(cfg), cfg)
  expect_silent(opal_config(data = cfg))
  expect_error(opal_config(cfg, dt = 1), class = "opal_config_argument")
  edited <- cfg
  edited$calendar$t_start[2] <- 0
  expect_error(opal_config(edited), "The calendar does not match", class = "opal_setup_calendar")
  edited <- cfg
  edited$timing$fraction <- as.integer(edited$timing$fraction)
  expect_error(opal_config(edited), "`timing` must be a data frame with columns",
               class = "opal_config_structure")
  edited <- cfg
  edited$versions <- NULL
  expect_error(opal_config(edited), class = "opal_config_structure")
  edited <- cfg
  edited$settings$value[[match("mass_units", edited$settings$setting)]] <- "cm"
  expect_error(opal_config(edited), "Setting 'mass_units' is 'cm'; use a mass unit",
               class = "opal_setup_setting")
  edited <- cfg
  edited$settings$setting[1] <- "step_length"
  expect_error(opal_config(edited), "Setting 'step_length' is not a setting",
               class = "opal_setup_setting")
  edited <- cfg
  edited$settings$value[[match("dt", edited$settings$setting)]] <- 0.3
  expect_error(opal_config(edited), class = "opal_setup_setting")
  edited <- cfg
  edited$data$fleets$type <- NA_character_
  expect_error(opal_config(edited), class = "opal_config_structure")
})

test_that("calendars for annual, half-yearly and quarterly steps on the bundled data", {
  # Opakapaka: annual steps from 1949; quarterly-step models from 1952.
  opaka <- suppressMessages(do.call(opal_data, legacy_observation_tables(opaka_data, 1949, 1)))
  # The quarterly-from-1952 model is opal_baseline's: its four seasonal indices and
  # catch, and a slice of its compositions (one length and one weight fleet, three
  # years each, quarterly samples), which keeps every timing path of the full data
  # at about 1 s instead of the 8 s the 290,000 composition rows cost.
  tables <- legacy_observation_tables(opal_baseline_data, 1952, 4)
  comp <- tables$compositions
  tables$compositions <- comp[(comp$type == "length" & comp$fleet == "fleet_08" &
                                 comp$year %in% 1988:1990) |
                                (comp$type == "weight" & comp$fleet == "fleet_01" &
                                   comp$year %in% 1957:1959), ]
  expect_setequal(unique(tables$compositions$type), c("length", "weight"))
  expect_setequal(unique(tables$compositions$month), c(1, 4, 7, 10))
  expect_length(unique(tables$indices$index), 4L)
  base <- suppressMessages(do.call(opal_data, tables))
  for (dt in c(1, 1 / 2, 1 / 4)) {
    cfg <- quiet_config(opaka, dt = dt, catch_method = "harvest_rate")
    per_year <- round(1 / dt)
    years <- range(c(opaka$catch$year, opaka$indices$year, opaka$compositions$year))
    expect_identical(nrow(cfg$calendar), as.integer(diff(years) + 1) * as.integer(per_year))
    expect_identical(range(cfg$calendar$year), as.integer(years))
    catch <- cfg$timing[cfg$timing$process == "catch", ]
    # Annual catch is split across the steps of its year in equal shares.
    split <- catch[!is.na(catch$step), ]
    expect_identical(nrow(split), if (dt == 1) 0L else nrow(opaka$catch) * as.integer(per_year))
    if (dt < 1) expect_equal(split$share, rep(dt, nrow(split)))
    expect_identical(opal_config(cfg), cfg)

    cfg <- quiet_config(base, dt = dt, catch_method = "harvest_rate")
    years <- range(c(base$catch$year, base$indices$year, base$compositions$year))
    expect_identical(range(cfg$calendar$year), as.integer(years))
    expect_identical(nrow(cfg$calendar), as.integer(diff(years) + 1) * as.integer(per_year))
    # Quarterly data in coarser or equal steps: no catch split.
    expect_true(all(is.na(cfg$timing$step[cfg$timing$process == "catch"])))
    idx <- cfg$timing[cfg$timing$process == "index", ]
    expect_identical(nrow(idx), nrow(unique(base$indices[c("index", "year", "month", "season")])))
    expect_true(all(idx$fraction == 0))
    expect_identical(opal_config(cfg), cfg)
  }
  expect_message(quiet <- opal_config(opaka, dt = 0.25, catch_method = "harvest_rate"),
                 class = "opal_config_catch_split")
})

test_that("a season across the year end is named by its end year, midpoint mid-January", {
  catch <- data.frame(fleet = "a", year = 2001, season = 1, value = 300, units = "t")
  dat <- opal_data(catch = catch, seasons = djf_seasons)
  # Annual steps: the season's midpoint is mid-January 2001.
  p <- .opal_row_timing(dat$catch, dat$seasons, 2001L, 1, 1L)
  expect_equal(p$t, 2001 + 0.5 / 12)
  expect_identical(p$year, 2001L)
  expect_equal(p$fraction, 0.5 / 12)
  # Catch in quarterly steps from January: 100 t in Q4 of 2000 at 0.833,
  # 200 t in Q1 of 2001 at 1/3 (decision 3).
  parts <- .opal_row_timing(dat$catch, dat$seasons, 2000L, 0.25, 1L, split = TRUE)
  expect_identical(parts$step, c(4L, 5L))
  expect_identical(parts$year, c(2000L, 2001L))
  expect_identical(parts$step_in_year, c(4L, 1L))
  expect_equal(parts$share, c(1, 2) / 3)
  expect_equal(parts$fraction, c(2.5 / 3, 1 / 3))
  expect_equal(dat$catch$value[parts$row] * parts$share, c(100, 200))
  # The plots use the same months.
  expect_equal(.opal_plot_period(dat$catch, dat$seasons)$time, 2001 + 0.5 / 12)
  expect_equal(.opal_plot_period(dat$catch, dat$seasons)$start, 2000 + 11 / 12)
})

test_that("catch is split by month share and written to timing; indices are not split", {
  catch <- data.frame(fleet = "a", year = c(2001, 2001), season = c(1, 2),
                      value = c(300, 600), units = "t")
  indices <- data.frame(index = "cpue", fleet = "a", year = 2001, season = 1, value = 1,
                        sd_log = 0.2)
  dat <- opal_data(catch = catch, indices = indices, seasons = djf_seasons)
  build <- function() part_years(opal_config(dat, dt = 0.25, catch_method = "harvest_rate"))
  expect_message(cfg <- suppressMessages(build(), classes = "opal_config_years_extended"),
                 "Catch of 'a' is reported for periods that span more than one step",
                 class = "opal_config_catch_split")
  expect_identical(.opal_setting(cfg, "first_year"), 2000L)
  expect_message(suppressMessages(build(), classes = "opal_config_catch_split"),
                 "Model years start in 2000, before the data's first year \\(2001\\)",
                 class = "opal_config_years_extended")
  tm <- cfg$timing[cfg$timing$process != "spawning", ]
  catch_rows <- tm[tm$process == "catch", ]
  expect_identical(catch_rows$step, c(NA, 4L, 5L, 5L, 6L))
  expect_identical(catch_rows$season, c(NA, 1L, 1L, 2L, 2L))
  expect_equal(catch_rows$share, c(1, 1 / 3, 2 / 3, 1 / 3, 2 / 3))
  expect_identical(catch_rows$origin, c("default", rep("data", 4)))
  expect_true(all(tm$fraction == 0))
  # Shares sum to 1 per data row.
  expect_equal(as.vector(tapply(catch_rows$share[-1], catch_rows$season[-1], sum)), c(1, 1))
  # The index is not split: the step of its midpoint (Q1 2001), at 1/6.
  idx <- tm[tm$process == "index", ]
  expect_identical(idx$step, 5L)
  p <- .opal_row_timing(dat$indices, dat$seasons, 2000L, 0.25, 1L)
  expect_identical(p$step, 5L)
  expect_equal(p$fraction, 0.5 / 3)
  # Parts of one fleet in one step combine into one pulse at the
  # catch-weighted mean: Q1 2001 holds 200 t of Dec-Feb at 1/3 and 200 t of
  # March at 0.833.
  parts <- .opal_row_timing(dat$catch, dat$seasons, 2000L, 0.25, 1L, split = TRUE)
  pulses <- .opal_catch_pulses(dat$catch, parts)
  expect_identical(pulses$step, 4:6)
  expect_equal(pulses$value, c(100, 400, 400))
  expect_equal(pulses$fraction, c(2.5 / 3, (1 / 3 + 2.5 / 3) / 2, 1 / 3))
})

test_that("worked examples of the specification", {
  d <- data.frame(year = 2001L, month = c(7L, NA, 2L, 3L), season = NA_integer_)
  seasons <- .opal_data_empty("seasons")
  expect_equal(.opal_row_timing(d[1:2, ], seasons, 2001L, 1, 1L)$fraction, c(6.5 / 12, 0.5))
  q <- .opal_row_timing(d[3:4, ], seasons, 2001L, 0.25, 1L)
  expect_identical(q$step, c(1L, 1L))
  expect_equal(q$fraction, c(0.5, 2.5 / 3))
  m <- .opal_row_timing(data.frame(year = 2001L, month = 1:12, season = NA_integer_),
                        seasons, 2001L, 1 / 12, 1L)
  expect_identical(m$step, 1:12)
  expect_equal(m$fraction, rep(0.5, 12))
  # A season midpoint on a step boundary belongs to the later step.
  s <- data.frame(season = c(1, 1), month = c(3, 4))
  b <- .opal_row_timing(data.frame(year = 2001L, month = NA, season = 1L), s, 2001L, 0.25, 1L)
  expect_identical(b$step, 2L)
  expect_equal(b$fraction, 0)
})

test_that("year_start_month moves rows to the next model year and splits years", {
  catch <- data.frame(fleet = "a", year = 2020, month = c(9, 10, 11), value = 1, units = "t")
  dat <- opal_data(catch = catch)
  expect_message(cfg <- part_years(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                               year_start_month = 10)),
                 "Model years run from October to September and are named by the calendar year they end in; 0 observations moved to the next model year.",
                 class = "opal_config_year_start")
  expect_identical(c(.opal_setting(cfg, "first_year"), .opal_setting(cfg, "last_year")),
                   c(2020L, 2021L))
  expect_equal(cfg$calendar$t_start, c(2019.75, 2020.75))
  # An annual catch row in an October-September year is split 9:3.
  dat <- opal_data(catch = data.frame(fleet = "a", year = 2021, value = 120, units = "t"))
  cfg <- quiet_config(dat, dt = 1, catch_method = "harvest_rate", year_start_month = 10)
  split <- cfg$timing[!is.na(cfg$timing$step), ]
  expect_identical(cfg$calendar$year[split$step], c(2021L, 2022L))
  expect_equal(split$share, c(9, 3) / 12)
  parts <- .opal_row_timing(dat$catch, dat$seasons, 2021L, 1, 10L, split = TRUE)
  expect_equal(parts$fraction, c(mean(3:11 + 0.5) / 12, mean(0:2 + 0.5) / 12))
})

test_that("data outside the model years are dropped with a warning", {
  dat <- annual_data()
  expect_warning(cfg <- quiet_config(dat, dt = 1, catch_method = "harvest_rate",
                                     first_year = 2002, last_year = 2003),
                 "1 row of `catch` falls outside model years 2002-2003 and is not used.\n1 row of `indices`",
                 class = "opal_config_outside_calendar")
  expect_false(2001L %in% cfg$timing$year)
  dat <- opal_data(catch = data.frame(fleet = "a", year = 2001, value = 1, units = "t"))
  expect_warning(quiet_config(dat, dt = 0.5, catch_method = "harvest_rate",
                              first_year = 2000, last_year = 2000),
                 class = "opal_config_outside_calendar")
  expect_warning(cfg <- quiet_config(dat, dt = 0.5, catch_method = "harvest_rate",
                                     year_start_month = 7, first_year = 2001, last_year = 2001),
                 "1 row of `catch` falls partly outside model years 2001-2001; only the months inside are used.",
                 class = "opal_config_outside_calendar")
  expect_equal(cfg$timing$share[!is.na(cfg$timing$step)], 0.5)
})

test_that("argument errors and messages", {
  dat <- annual_data()
  expect_error(opal_config(dat, dt = 0.3), "dt = 0.3 does not divide the year into whole months",
               class = "opal_config_dt")
  expect_error(opal_config(dat, dt = 5 / 12), class = "opal_config_dt")
  expect_error(opal_config(dat, dt = "1"), class = "opal_config_dt")
  expect_identical(.opal_setting(quiet_config(dat, dt = 0.25000000001), "dt"), 0.25)
  expect_error(opal_config(dat, dt = 1, catch_method = "baranov"),
               "catch_method 'baranov' is not known", class = "opal_config_catch_method")
  expect_error(opal_config(dat, dt = 1, preset = "ss3"), "preset 'ss3' is not known",
               class = "opal_config_preset")
  expect_message(cfg <- opal_config(dat, dt = 1, catch_method = "pope"),
                 "until stage 6", class = "opal_config_catch_method_stage")
  expect_identical(.opal_setting(cfg, "catch_method"), "pope")
  expect_message(suppressMessages(opal_config(dat, dt = 1, catch_method = "continuous",
                                              preset = "legacy"),
                                  classes = "opal_config_catch_method_stage"),
                 class = "opal_config_legacy_method")
  # The legacy preset says only what it derives from the data (#246), and
  # writes no default priors.
  expect_message(opal_config(dat, dt = 1, catch_method = "harvest_rate", preset = "legacy"),
                 class = "opal_config_default_derived")
  expect_error(opal_config(dat$catch), "must be an opal_data object",
               class = "opal_config_argument")
  expect_error(opal_config(dat, biology = list()), class = "opal_config_argument")
  expect_error(quiet_config(dat, dt = 1, year_start_month = 13), class = "opal_config_calendar")
  expect_error(quiet_config(dat, dt = 1, first_year = 2003, last_year = 2001),
               "first_year \\(2003\\) is after last_year \\(2001\\)", class = "opal_config_calendar")
  expect_error(quiet_config(opal_data(), dt = 1), "the data have no rows",
               class = "opal_config_calendar")
  cfg <- quiet_config(opal_data(), dt = 1, first_year = 2000, last_year = 2001)
  expect_identical(sum(cfg$timing$process != "spawning"), 0L)
  expect_identical(opal_config(cfg), cfg)
})

test_that("fleets without data are kept, with a message", {
  comps <- data.frame(fleet = c("a", "b"), type = "length", year = 2001, bin_lower = 10,
                      bin_upper = 20, count = c(5, 0))
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "a", year = 2001, value = 1, units = "t"), compositions = comps))
  expect_identical(dat$fleets$fleet, c("a", "b"))
  expect_message(quiet_grid(cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")),
                 "Fleet 'b' has no catch, index or composition data; kept in the configuration.",
                 class = "opal_config_fleet_no_data")
  expect_identical(cfg$data$fleets$fleet, c("a", "b"))
  comp <- cfg$timing[cfg$timing$process == "composition", ]
  expect_identical(comp$target, "a")
})

test_that("seasons must be consecutive months; Dec-Jan-Feb is", {
  catch <- data.frame(fleet = "a", year = 2001, season = 1, value = 1, units = "t")
  expect_error(opal_data(catch = catch, seasons = data.frame(season = c(1, 1), month = c(1, 3))),
               "Season 1 has months Jan and Mar, which are not consecutive",
               class = "opal_data_seasons_noncontiguous")
  expect_no_error(opal_data(catch = catch, seasons = djf_seasons))
  expect_no_error(opal_data(catch = catch, seasons = data.frame(season = 1, month = 1:12)))
  expect_identical(.opal_season_months(c(1, 2, 12)), c(0L, 1L, 2L))
  expect_identical(.opal_season_months(c(11, 12, 1)), c(-1L, 0L, 1L))
  expect_identical(.opal_season_months(4:6), 4:6)
})

test_that("overlap checks use calendar months: Dec-Feb of 2001 holds December 2000", {
  seasons <- data.frame(season = c(1, 1, 1), month = c(12, 1, 2))
  catch <- data.frame(fleet = "a", year = c(2001, 2000), month = c(NA, 12), season = c(1, NA),
                      value = 1, units = "t")
  expect_error(opal_data(catch = catch, seasons = seasons), class = "opal_data_time_overlap")
  catch$year[2] <- 2001
  expect_no_error(opal_data(catch = catch, seasons = seasons))
})

test_that("overlaps across years name the calendar month", {
  seasons <- data.frame(season = c(1, 1, 1), month = c(12, 1, 2))
  catch <- data.frame(fleet = "a", year = c(2001, 2002), month = NA, season = c(NA, 1),
                      value = 1, units = "t")
  expect_error(opal_data(catch = catch, seasons = seasons),
               "`catch` rows 1 and 2 for fleet 'a' cover the same calendar month (December 2001); give each calendar month once per fleet.",
               fixed = TRUE, class = "opal_data_time_overlap")
})

test_that("global settings take no target; the preset is recorded", {
  cfg <- quiet_config(annual_data(), dt = 1, preset = "legacy")
  expect_identical(.opal_setting(cfg, "preset"), "legacy")
  expect_identical(.opal_setting(quiet_config(annual_data(), dt = 1), "preset"), "default")
  expect_identical(opal_config(cfg), cfg)
  for (name in c("dt", "catch_method", "mass_units", "year_start_month")) {
    edited <- cfg
    i <- match(name, edited$settings$setting)
    extra <- edited$settings[i, , drop = FALSE]
    extra$target <- "ll"
    edited$settings <- rbind(edited$settings, extra)
    expect_error(opal_config(edited), sprintf("Setting '%s' is a global setting; its target must be NA, not 'll'", name),
                 class = "opal_setup_setting", info = name)
  }
  edited <- cfg
  edited$settings$value[[match("preset", edited$settings$setting)]] <- "ss3"
  expect_error(opal_config(edited), "Setting 'preset' is 'ss3'", class = "opal_setup_setting")
})

test_that("config_years_extended names the rows, not only catch", {
  seasons <- data.frame(season = 1, month = c(9:12, 1))
  dat <- opal_data(indices = data.frame(index = "i", fleet = "s", year = 2002, season = 1,
                                        value = 1, sd_log = 0.2), seasons = seasons)
  expect_message(suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate"),
                                  classes = "opal_config_fleet_no_data"),
                 "Model years start in 2001, before the data's first year (2002): rows of 2002 cover months of model year 2001",
                 fixed = TRUE, class = "opal_config_years_extended")
})

test_that("config_year_start counts composition samples once", {
  dat <- opal_data(
    catch = data.frame(fleet = "a", year = 2020, month = 11, value = 1, units = "t"),
    compositions = data.frame(fleet = "a", type = "length", year = 2020, month = 11,
                              bin_lower = c(10, 20, 30), bin_upper = c(20, 30, 40), count = 1))
  expect_message(quiet_grid(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                        year_start_month = 10)),
                 "1 observation moved to the next model year", class = "opal_config_year_start")
})

test_that("split rows apply to their data row and win over fleet-and-step rows", {
  catch <- data.frame(fleet = "a", year = 2001, month = c(NA, 3), season = c(1, NA),
                      value = c(300, 100), units = "t")
  dat <- opal_data(catch = catch, seasons = djf_seasons)
  cfg <- quiet_config(dat, dt = 0.25, catch_method = "harvest_rate")
  # Q4 2000 (step 4): 100 t of Dec-Feb; Q1 2001 (step 5): 200 t of Dec-Feb
  # and the March row, both at f = 0 (the step-NA row).
  expect_equal(.opal_catch_steps(cfg)$value, c(100, 300))
  expect_identical(.opal_catch_steps(cfg)$step, 4:5)
  # A fleet-and-step row (no year) for step 5 applies to the March row only:
  # the Dec-Feb row keeps its split row at f = 0.
  edited <- cfg
  user <- edited$timing[1, ]
  user$step <- 5L
  user$fraction <- 0.5
  user$origin <- "user"
  edited$timing <- rbind(edited$timing, user)
  out <- .opal_catch_steps(edited)
  expect_identical(out$step, c(4L, 5L, 5L))
  expect_equal(out$fraction, c(0, 0, 0.5))
  expect_equal(out$value, c(100, 200, 100))
  # Edited shares move catch between steps.
  edited$timing$share[edited$timing$step %in% 4:5 & !is.na(edited$timing$year)] <- c(0.5, 0.5)
  expect_equal(.opal_catch_steps(edited)$value, c(150, 150, 100))
  # Without its split rows a row spanning two steps has no timing.
  edited$timing <- edited$timing[is.na(edited$timing$year), ]
  expect_error(.opal_catch_steps(edited), "No timing for catch of 'a' in 2001",
               class = "opal_setup_timing_missing")
})

test_that("data_time_overlap lists only the rows covering the first clashing month", {
  catch <- data.frame(fleet = "a", year = c(2000, 2000, 2001, 2001), month = c(NA, 3, NA, 7),
                      value = 1, units = "t")
  expect_error(opal_data(catch = catch),
               "`catch` rows 1 and 2 for fleet 'a' cover the same calendar month (March 2000)",
               fixed = TRUE, class = "opal_data_time_overlap")
})

test_that("seasons above the integer range are rejected", {
  catch <- data.frame(fleet = "a", year = 2000, season = 3e9, value = 1, units = "t")
  expect_error(opal_data(catch = catch, seasons = data.frame(season = 3e9, month = 1)),
               class = "opal_data_season_range")
  expect_error(opal_data(catch = catch), class = "opal_data_season_range")
})

test_that("model years outside 1-9999 are named, and given years are checked first", {
  djf <- data.frame(season = 1, month = c(12, 1, 2))
  dat <- opal_data(catch = data.frame(fleet = "a", year = 1, season = 1, value = 1, units = "t"),
                   seasons = djf)
  expect_no_message(expect_error(opal_config(dat, dt = 1, catch_method = "harvest_rate"),
                                 "the data reach model year 0, outside 1-9999",
                                 class = "opal_config_calendar"))
  # Giving first_year drops the December part instead.
  expect_warning(cfg <- suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                                     first_year = 1)),
                 class = "opal_config_outside_calendar")
  expect_equal(cfg$timing$share[!is.na(cfg$timing$step)], 2 / 3)
  dat <- opal_data(catch = data.frame(fleet = "a", year = 9999, month = 11, value = 1, units = "t"))
  expect_error(suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                            year_start_month = 10)),
               "the data reach model year 10000", class = "opal_config_calendar")
  expect_error(opal_config(annual_data(), dt = 1, catch_method = "harvest_rate", first_year = 0),
               "`first_year` must be one whole number in 1-9999", class = "opal_config_calendar")
  expect_error(opal_config(annual_data(), dt = 1, catch_method = "harvest_rate", last_year = 1e5),
               "`last_year` must be one whole number in 1-9999", class = "opal_config_calendar")
})

test_that("the structure check wants the tables in order, then legacy only", {
  cfg <- quiet_config(annual_data(), dt = 1)
  with_legacy <- cfg
  with_legacy$legacy <- list()
  expect_identical(opal_config(with_legacy), with_legacy)
  twice <- unclass(cfg)
  twice <- structure(c(twice, list(legacy = list(), legacy = list())), class = class(cfg))
  expect_error(opal_config(twice), class = "opal_config_structure")
  moved <- structure(c(list(legacy = list()), unclass(cfg)), class = class(cfg))
  expect_error(opal_config(moved), class = "opal_config_structure")
  swapped <- structure(unclass(cfg)[c(1, 3, 2, 4:length(cfg))], class = class(cfg))
  expect_error(opal_config(swapped), class = "opal_config_structure")
})

test_that("catch steps: split rows need a step and stay inside the calendar", {
  catch <- data.frame(fleet = "a", year = 2001, season = 1, value = 300, units = "t")
  cfg <- quiet_config(opal_data(catch = catch, seasons = djf_seasons), dt = 0.25,
                      catch_method = "harvest_rate")
  edited <- cfg
  edited$timing$step[2] <- NA
  expect_error(.opal_catch_steps(edited), "needs its step", class = "opal_setup_timing_missing")
  edited <- cfg
  edited$timing$step[2] <- 99L
  expect_identical(.opal_catch_steps(edited)$step, 5L)
  # A catch row inside one step with no row for its fleet and step.
  monthly <- quiet_config(opal_data(catch = data.frame(fleet = "a", year = 2001, month = 2,
                                                       value = 1, units = "t")), dt = 0.25,
                          catch_method = "harvest_rate")
  monthly$timing <- monthly$timing[0, ]
  expect_error(.opal_catch_steps(monthly), "No timing for catch of 'a' in 2001.",
               fixed = TRUE, class = "opal_setup_timing_missing")
})

test_that("config_year_start counts rows against January-start model years", {
  # Season Nov-Jan of 2001 (midpoint December 2000) is model year 2000 with
  # January years and 2001 with October years: one observation moved.
  seasons <- data.frame(season = 1, month = c(11, 12, 1))
  dat <- opal_data(indices = data.frame(index = "i", fleet = "a", year = 2001, season = 1, value = 1,
                                        sd_log = 0.2, units = "t"),
                   seasons = seasons)
  expect_message(suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                              year_start_month = 10),
                                  classes = "opal_config_years_extended"),
                 "1 observation moved to the next model year", class = "opal_config_year_start")
})

test_that("zero-row inputs give typed zero-row frames", {
  none <- data.frame(year = integer(), month = integer(), season = integer())
  seasons <- .opal_data_empty("seasons")
  for (split in c(FALSE, TRUE)) {
    p <- .opal_row_timing(none, seasons, 2000L, 1, 1L, split = split)
    expect_identical(nrow(p), 0L)
    expect_identical(names(p), c("row", "step", "year", "step_in_year", "t", "fraction",
                                 "share", "months"))
    expect_type(p$step, "integer")
  }
  pulses <- .opal_catch_pulses(data.frame(fleet = character(), value = numeric()),
                               .opal_row_timing(none, seasons, 2000L, 1, 1L, split = TRUE))
  expect_identical(nrow(pulses), 0L)
  expect_type(pulses$step, "integer")
})

test_that("catch rows with value 0 set no year, split, timing row or pulse", {
  catch <- data.frame(fleet = c("a", "a", "b"), year = c(2000, 2001, 2001), value = c(0, 5, 0),
                      units = "t")
  dat <- opal_data(catch = catch)
  cfg <- quiet_config(dat, dt = 0.25, catch_method = "harvest_rate")
  expect_identical(.opal_setting(cfg, "first_year"), 2001L)
  tm <- cfg$timing[cfg$timing$process != "spawning", ]
  expect_identical(unique(tm$target), "a")
  expect_identical(tm$year, c(NA, rep(2001L, 4)))
  expect_equal(.opal_catch_steps(cfg)$value, rep(1.25, 4))
  parts <- .opal_row_timing(dat$catch, dat$seasons, 2000L, 0.25, 1L, split = TRUE)
  pulses <- .opal_catch_pulses(dat$catch, parts)
  expect_identical(pulses$year, rep(2001L, 4))
})

test_that("timing rows are in time order within a step, and print agrees in number", {
  indices <- data.frame(index = "i", fleet = "a", year = 2001, month = c(3, 1, 2), value = 1,
                        sd_log = 0.2)
  cfg <- quiet_config(opal_data(indices = indices), dt = 0.25, catch_method = "harvest_rate")
  expect_identical(cfg$timing$month[cfg$timing$process == "index"], 1:3)
  out <- capture.output(print(cfg))
  expect_match(out, "model year 2001, 4 steps per year", all = FALSE)
  expect_match(out, "1 fleet, 0 catch rows, 1 index series, 0 composition rows", all = FALSE)
})

test_that("opal_config() runs end to end for two-monthly and monthly steps", {
  catch <- data.frame(fleet = "a", year = 2001, season = 1:4, value = c(40, 60, 80, 20),
                      units = "t")
  dat <- opal_data(catch = catch, seasons = djf_seasons,
                   indices = data.frame(index = "i", fleet = "a", year = 2001, month = 5,
                                        value = 1, sd_log = 0.2))
  for (dt in c(1 / 6, 1 / 12)) {
    cfg <- quiet_config(dat, dt = dt, catch_method = "harvest_rate")
    per_year <- round(1 / dt)
    expect_identical(nrow(cfg$calendar), 2L * as.integer(per_year))
    expect_identical(opal_config(cfg), cfg)
    steps <- .opal_catch_steps(cfg)
    expect_equal(sum(steps$value), 200)
    # The index in May: step of May 2001.
    idx <- cfg$timing[cfg$timing$process == "index", ]
    expect_identical(cfg$calendar$step_in_year[idx$step], if (dt == 1 / 6) 3L else 5L)
    expect_identical(cfg$calendar$year[idx$step], 2001L)
  }
})

# Incomplete model years (#298) ------------------------------------------------------

test_that("a first or last model year with part of the catch gives a warning", {
  config <- function(catch, ...) {
    suppressMessages(opal_config(opal_data(catch = data.frame(fleet = "a", units = "t", catch)),
                                 catch_method = "harvest_rate", ...))
  }
  incomplete <- function(...) {
    said <- character()
    withCallingHandlers(config(...), opal_config_years_incomplete = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    said
  }
  annual <- data.frame(year = 2001:2015, value = 100)
  # October 2000 to September 2001 has January to September of the first row, and October
  # 2015 to September 2016 has October to December of the last.
  expect_identical(incomplete(annual, dt = 1, year_start_month = 10), paste(
    "The catch covers 9 of the 12 months of model year 2001 and 3 of the 12 months of model",
    "year 2016. The harvest rate of a year with catch missing is too low. Give first_year =",
    "2002 and last_year = 2015 to leave them out; if nothing was caught in the other months,",
    "add catch rows with value 0."))
  expect_length(incomplete(annual, dt = 1), 0L)
  # The remedy, and one end at a time: a given year is not reported.
  expect_length(suppressWarnings(incomplete(annual, dt = 1, year_start_month = 10,
                                            first_year = 2002, last_year = 2015)), 0L)
  one <- suppressWarnings(incomplete(annual, dt = 1, year_start_month = 10, first_year = 2002))
  expect_match(one, paste("covers 3 of the 12 months of model year 2016. The harvest rate of a year",
                          "with catch missing is too low. Give last_year = 2015 to leave it out;"),
               fixed = TRUE)
  expect_no_match(one, "2001|first_year")

  # Monthly catch from March 2001 to June 2004, whatever the step length.
  monthly <- expand.grid(month = 1:12, year = 2001:2004)
  monthly <- monthly[-c(1:2, 43:48), ]
  monthly$value <- 1
  for (dt in c(1, 0.25)) {
    expect_match(incomplete(monthly, dt = dt), paste(
      "10 of the 12 months of model year 2001 and 6 of the 12 months of model year 2004"))
  }
  # Months without catch that are in the data as 0 are covered.
  zero <- data.frame(month = c(1:2, 7:12), year = rep(c(2001, 2004), c(2, 6)), value = 0)
  expect_length(incomplete(rbind(monthly, zero), dt = 1), 0L)

  # Quarterly catch that ends with the second quarter.
  quarterly <- data.frame(season = c(rep(1:4, 3), 1:2), year = c(rep(2001:2003, each = 4), 2004, 2004),
                          value = 1)
  expect_match(incomplete(quarterly, dt = 0.25), "covers 6 of the 12 months of model year 2004")

  # A fishery open from April to September has no gap; one that ends in June 2004 has.
  open <- expand.grid(month = 4:9, year = 2001:2004)
  open$value <- 1
  expect_length(incomplete(open, dt = 1), 0L)
  expect_match(incomplete(open[1:21, ], dt = 1),
               "covers 3 of the 6 fishing months of model year 2004")
})

test_that("empty months inside the first and last model year give no warning", {
  # Monthly catch 2001 to 2005 without the months `empty` (counted from January 2001).
  config <- function(empty) {
    catch <- expand.grid(month = 1:12, year = 2001:2005)[-empty, ]
    dat <- opal_data(catch = data.frame(fleet = "a", catch, value = 1, units = "t"))
    suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate"))
  }
  incomplete <- "opal_config_years_incomplete"
  # February and November 2001, March and November 2005: the data cover both years.
  expect_no_warning(config(c(2, 11, 51, 59)), class = incomplete)
  # January 2001: the data can have started in February.
  expect_warning(config(1), "covers 11 of the 12 months of model year 2001. .*first_year = 2002 ",
                 class = incomplete)
  # December 2005: they can have stopped in November.
  expect_warning(config(60), "covers 11 of the 12 months of model year 2005. .*last_year = 2004 ",
                 class = incomplete)
  # Catch that stops in June 2005: 2004 is suggested although its May is empty.
  expect_warning(config(c(41, 55:60)),
                 "covers 6 of the 12 months of model year 2005. .*last_year = 2004 ",
                 class = incomplete)
  # No month has catch in half of the years: nothing is expected.
  scattered <- data.frame(fleet = "a", year = 2001:2003, month = c(1, 5, 9), value = 1, units = "t")
  expect_no_warning(suppressMessages(opal_config(opal_data(catch = scattered), dt = 1)))
})

test_that("the suggested model years are not incomplete themselves", {
  catch <- data.frame(fleet = "a", year = 2001:2015, value = 200, units = "t")
  config <- function(index_years, ...) {
    index <- data.frame(index = "i", fleet = "a", year = index_years, value = 1, sd_log = 0.2,
                        units = "t")
    suppressMessages(opal_config(opal_data(catch = catch, indices = index), dt = 1,
                                 year_start_month = 10, ...))
  }
  # Model year 2016 has October to December 2015 only, and 2001 January to September.
  expect_warning(config(2001:2017), paste("9 of the 12 months of model year 2001 and 0 of the 12",
                                          "months of model year 2017. .*first_year = 2002 and",
                                          "last_year = 2015 to leave them out"),
                 class = "opal_config_years_incomplete")
  expect_warning(config(1999:2015), paste("0 of the 12 months of model year 1999 and 3 of the 12",
                                          "months of model year 2016. .*first_year = 2002 and",
                                          "last_year = 2015 to leave them out"),
                 class = "opal_config_years_incomplete")
})

test_that("a model year that only observations reach has no catch", {
  catch <- data.frame(fleet = "a", year = 2001:2010, value = 1, units = "t")
  index <- data.frame(index = "i", fleet = "a", year = 2001:2012, value = 1, sd_log = 0.2,
                      units = "t")
  expect_warning(suppressMessages(opal_config(opal_data(catch = catch, indices = index), dt = 1)),
                 "covers 0 of the 12 months of model year 2012.*Give last_year = 2010 to leave",
                 class = "opal_config_years_incomplete")
  # Without catch there is nothing to complete.
  expect_no_warning(suppressMessages(opal_config(opal_data(indices = index), dt = 1)))
  # One calendar year of catch has no complete model year.
  expect_warning(suppressMessages(opal_config(opal_data(catch = catch[1, ]), dt = 1,
                                              year_start_month = 10)),
                 "Add the missing catch, or give first_year and last_year;",
                 class = "opal_config_years_incomplete")
})

test_that("the suggested model years give no second warning, and one month is singular", {
  fish <- function(year, month) data.frame(fleet = "a", year = year, month = month, value = 1,
                                           units = "t")
  # February in every year, June in 2002 to 2004, January in 2003 and 2004. Of the five
  # years, 3 have June (a fishing month) and 2 January (none). 2005 has no June. In 2001 to
  # 2004 January has 2 of 4 years: a fishing month, which 2001 does not have. So 2003.
  data <- opal_data(catch = rbind(fish(2001:2005, 2L), fish(2002:2004, 6L), fish(2003:2004, 1L)))
  config <- function(...) suppressMessages(opal_config(data, dt = 1, ...))
  # The years given leave catch rows out, which is another warning.
  other_years <- function(x) suppressWarnings(x, classes = "opal_config_outside_calendar")
  expect_warning(config(), paste("covers 1 of the 2 fishing months of model year 2005. .*Give",
                                 "first_year = 2003 and last_year = 2004 to leave every",
                                 "incomplete year out;"),
                 class = "opal_config_years_incomplete")
  expect_no_warning(other_years(config(first_year = 2003, last_year = 2004)),
                    class = "opal_config_years_incomplete")
  # A first year that the user gives is not moved.
  expect_warning(config(first_year = 2001), "Give last_year = 2004 to leave it out;",
                 class = "opal_config_years_incomplete")
  expect_no_warning(other_years(config(first_year = 2001, last_year = 2004)),
                    class = "opal_config_years_incomplete")
  # Catch in July only: one fishing month.
  july <- opal_data(catch = fish(2001:2003, 7L),
                    indices = data.frame(index = "i", fleet = "a", year = 2001:2004, value = 1,
                                         sd_log = 0.2, units = "t"))
  expect_warning(suppressMessages(opal_config(july, dt = 1)),
                 "0 of the 1 fishing month of model year 2004.", fixed = TRUE,
                 class = "opal_config_years_incomplete")
})
