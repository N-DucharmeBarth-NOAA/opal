# opal_config(), the calendar and data-row timing (#239) ----------------------------

quiet_config <- function(...) suppressMessages(opal_config(...))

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
  for (table in c("partitions", "partition_groups", "versions", "version_map", "recruitment",
                  "spawning", "parameters", "likelihood", "outputs", "phases")) {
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
  base <- suppressMessages(do.call(opal_data, legacy_observation_tables(
    opal_baseline_data, 1952, 4)))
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
  expect_message(cfg <- suppressMessages(opal_config(dat, dt = 0.25, catch_method = "harvest_rate"),
                                         classes = "opal_config_years_extended"),
                 "Catch of 'a' is reported for periods that span more than one step",
                 class = "opal_config_catch_split")
  expect_identical(.opal_setting(cfg, "first_year"), 2000L)
  expect_message(suppressMessages(opal_config(dat, dt = 0.25, catch_method = "harvest_rate"),
                                  classes = "opal_config_catch_split"),
                 "Model years start in 2000, before the data's first year \\(2001\\)",
                 class = "opal_config_years_extended")
  tm <- cfg$timing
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
  expect_message(cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                    year_start_month = 10),
                 "Model years run from October to September and are named by the calendar year they end in; 2 rows moved to the next model year.",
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
  expect_no_message(opal_config(dat, dt = 1, catch_method = "harvest_rate", preset = "legacy"))
  expect_error(opal_config(dat$catch), "must be an opal_data object",
               class = "opal_config_argument")
  expect_error(opal_config(dat, biology = list()), class = "opal_config_argument")
  expect_error(quiet_config(dat, dt = 1, year_start_month = 13), class = "opal_config_calendar")
  expect_error(quiet_config(dat, dt = 1, first_year = 2003, last_year = 2001),
               "first_year \\(2003\\) is after last_year \\(2001\\)", class = "opal_config_calendar")
  expect_error(quiet_config(opal_data(), dt = 1), "the data have no rows",
               class = "opal_config_calendar")
  cfg <- quiet_config(opal_data(), dt = 1, first_year = 2000, last_year = 2001)
  expect_identical(nrow(cfg$timing), 0L)
  expect_identical(opal_config(cfg), cfg)
})

test_that("fleets without data are kept, with a message", {
  comps <- data.frame(fleet = c("a", "b"), type = "length", year = 2001, bin_lower = 10,
                      bin_upper = 20, count = c(5, 0))
  dat <- suppressMessages(opal_data(
    catch = data.frame(fleet = "a", year = 2001, value = 1, units = "t"), compositions = comps))
  expect_identical(dat$fleets$fleet, c("a", "b"))
  expect_message(cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate"),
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
  expect_message(opal_config(dat, dt = 1, catch_method = "harvest_rate", year_start_month = 10),
                 "2 rows moved to the next model year", class = "opal_config_year_start")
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
