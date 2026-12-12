# opal_data() (#238): tables, defaults and every message of
# dev/CONFIG-SPEC.md section 9.1.

catch_table <- function() {
  data.frame(fleet = rep(c("longline", "handline"), each = 3),
             year = rep(2001:2003, 2), value = c(120, 135, 110, 40, 42, 39),
             units = "weight")
}

index_table <- function() {
  data.frame(index = "cpue", fleet = "longline", year = 2001:2003,
             month = 6, value = c(1.2, 1, 0.9), sd_log = 0.2)
}

comp_table <- function(fleet = "handline", year = 2002, month = 3) {
  data.frame(fleet = fleet, type = "length", year = year, month = month,
             bin_lower = c(20, 30, 40), bin_upper = c(30, 40, 50),
             count = c(5, 22, 31))
}

test_that("opal_data() stores the tables with every column in spec order", {
  dat <- opal_data(catch = catch_table(), indices = index_table(),
                   compositions = comp_table())
  expect_s3_class(dat, "opal_data")
  expect_named(dat, c("fleets", "catch", "indices", "compositions", "seasons"))
  expect_named(dat$fleets, c("fleet", "type", "units", "label", "area"))
  expect_named(dat$catch, c("fleet", "year", "month", "season", "value", "units"))
  expect_named(dat$indices, c("index", "fleet", "year", "month", "season", "value",
                              "sd_log", "units"))
  expect_named(dat$compositions, c("fleet", "type", "year", "month", "season", "sex",
                                   "bin_lower", "bin_upper", "count"))
  expect_named(dat$seasons, c("season", "month"))
  expect_identical(nrow(dat$seasons), 0L)
  expect_type(dat$catch$year, "integer")
  expect_type(dat$catch$month, "integer")
  expect_type(dat$indices$month, "integer")
  expect_type(dat$compositions$count, "double")
  for (table in dat) expect_identical(class(table), "data.frame")
})

test_that("opal_data() derives fleets in order of first appearance", {
  dat <- opal_data(catch = catch_table(), indices = index_table(),
                   compositions = comp_table(fleet = "survey"))
  expect_identical(dat$fleets$fleet, c("longline", "handline", "survey"))
  expect_identical(dat$fleets$type, c("fishery", "fishery", "survey"))
  expect_identical(dat$fleets$units, c("weight", "weight", NA))
  expect_identical(dat$fleets$label, dat$fleets$fleet)
  expect_identical(dat$fleets$area, rep(NA_character_, 3))
  expect_identical(dat$catch$units, rep("weight", 6))
  expect_identical(dat$indices$units, rep("numbers", 3))
})

test_that("catch units come from the fleets table or the catch table", {
  fleets <- data.frame(fleet = c("longline", "handline"), units = c("numbers", NA),
                       label = c("Longline", NA))
  catch <- catch_table()
  catch$units <- ifelse(catch$fleet == "handline", "weight", NA)
  dat <- opal_data(fleets = fleets, catch = catch)
  expect_identical(dat$fleets$units, c("numbers", "weight"))
  expect_identical(dat$catch$units, rep(c("numbers", "weight"), each = 3))
  expect_identical(dat$fleets$label, c("Longline", "handline"))
})

test_that("a fishery may have no catch rows; given types are kept", {
  fleets <- data.frame(fleet = c("longline", "handline", "trawl"),
                       type = c("fishery", "fishery", "fishery"))
  dat <- opal_data(fleets = fleets, catch = catch_table())
  expect_identical(dat$fleets$type, rep("fishery", 3))
  expect_identical(dat$fleets$units, c("weight", "weight", NA))
})

test_that("data.table and tibble inputs are stored as data.frames", {
  skip_if_not_installed("data.table")
  dat <- opal_data(catch = data.table::as.data.table(catch_table()))
  expect_identical(class(dat$catch), "data.frame")
  expect_null(attr(dat$catch, ".internal.selfref"))
  skip_if_not_installed("tibble")
  dat <- opal_data(catch = tibble::as_tibble(catch_table()))
  expect_identical(class(dat$catch), "data.frame")
})

test_that("index CVs are converted to sd_log with a message", {
  indices <- index_table()
  indices$sd_log <- NULL
  indices$cv <- 0.2
  expect_message(dat <- opal_data(indices = indices), class = "opal_data_index_cv")
  expect_equal(dat$indices$sd_log, rep(sqrt(log(1 + 0.2^2)), 3))
  expect_false("cv" %in% names(dat$indices))
})

test_that("compositions keep each sample's own bins", {
  first <- comp_table()
  second <- data.frame(fleet = "handline", type = "length", year = 2003, month = 3,
                       bin_lower = c(10, 25, 45), bin_upper = c(25, 45, 80),
                       count = c(1, 2, 3))
  weights <- data.frame(fleet = "handline", type = "weight", year = 2002, month = 3,
                        bin_lower = 0:2, bin_upper = 1:3, count = 1)
  dat <- opal_data(catch = catch_table(), compositions = rbind(first, second, weights))
  expect_identical(nrow(dat$compositions), 9L)
  expect_equal(dat$compositions$bin_upper[4:6], c(25, 45, 80))
  s <- summary(dat)
  expect_identical(s$fleets$length_samples, c(0L, 2L))
  expect_identical(s$fleets$weight_samples, c(0L, 1L))
})

test_that("sexes are separate samples", {
  comps <- rbind(transform(comp_table(), sex = "female"), transform(comp_table(), sex = "male"))
  dat <- opal_data(compositions = comps)
  expect_identical(dat$compositions$sex, rep(c("female", "male"), each = 3))
  expect_identical(summary(dat)$fleets$length_samples, 2L)
})

test_that("seasons use the given table or a stated default", {
  catch <- data.frame(fleet = "longline", year = 2001, season = 1:4, value = 10,
                      units = "weight")
  expect_message(dat <- opal_data(catch = catch), class = "opal_data_seasons_default")
  expect_identical(dat$seasons$season, rep(1:4, each = 3))
  expect_identical(dat$seasons$month, 1:12)
  expect_message(opal_data(catch = catch), "season 1 = Jan-Mar")
  seasons <- data.frame(season = c(1, 1, 2, 3, 4), month = c(12, 1, 4, 7, 10))
  expect_no_message(dat <- opal_data(catch = catch, seasons = seasons))
  expect_identical(dat$seasons$month, c(12L, 1L, 4L, 7L, 10L))
})

test_that("an empty call gives empty tables", {
  dat <- opal_data()
  expect_identical(vapply(dat, nrow, integer(1)),
                   c(fleets = 0L, catch = 0L, indices = 0L, compositions = 0L, seasons = 0L))
  expect_output(print(dat), "Fleets: 0")
})

test_that("print() and summary() describe the tables", {
  dat <- opal_data(catch = catch_table(), indices = index_table(),
                   compositions = comp_table())
  expect_output(print(dat), "Fleets: 2 \\(2 fisheries, 0 surveys\\)")
  expect_output(print(dat), "Catch: 6 rows, years 2001-2003 \\(annual\\)")
  expect_output(print(dat), "Indices: 1 series, 3 rows, years 2001-2003 \\(monthly\\)")
  expect_output(print(dat), "Compositions: 1 length and 0 weight samples, 3 rows, year 2002 \\(monthly\\)")
  expect_output(expect_invisible(print(dat)))
  s <- summary(dat)
  expect_s3_class(s, "summary.opal_data")
  expect_identical(s$fleets$catch_rows, c(3L, 3L))
  expect_equal(s$fleets$catch_total, c(365, 121))
  expect_identical(s$fleets$catch_years, c("2001-2003", "2001-2003"))
  expect_identical(s$indices$rows, 3L)
  expect_output(print(s), "longline")
  expect_output(print(s), "cpue")
})

# Messages of CONFIG-SPEC.md section 9.1 -----------------------------------------

test_that("data_missing_column", {
  expect_error(opal_data(catch = data.frame(fleet = "a", year = 2000)),
               "`catch` needs column\\(s\\) value", class = "opal_data_missing_column")
  expect_error(opal_data(compositions = comp_table()[c("fleet", "year")]),
               class = "opal_data_missing_column")
})

test_that("data_extra_column", {
  catch <- transform(catch_table(), area = "north")
  expect_error(opal_data(catch = catch), "`catch` has unknown column\\(s\\) area",
               class = "opal_data_extra_column")
  repeated <- cbind(catch_table(), year = 1999)
  expect_error(opal_data(catch = repeated), "`catch` has column\\(s\\) year more than once.",
               class = "opal_data_extra_column")
})

test_that("data_table_planned", {
  caal <- data.frame(fleet = "a", year = 2000, age = 1, length = 10, count = 1)
  expect_error(opal_data(catch = catch_table(), caal = caal),
               "`caal` is not an opal_data table. Conditional age-at-length data are planned",
               class = "opal_data_table_planned")
  expect_error(opal_data(tags = caal), class = "opal_data_table_planned")
  expect_error(opal_data(ages = caal), "Age composition data are planned",
               class = "opal_data_table_planned")
  expect_error(opal_data(nonsense = caal), "unknown argument",
               class = "opal_data_unknown_argument")
  expect_error(opal_data(NULL, NULL, NULL, NULL, NULL, caal), "must be named",
               class = "opal_data_unknown_argument")
})

test_that("data_unknown_fleet", {
  fleets <- data.frame(fleet = "longline")
  expect_error(opal_data(fleets = fleets, catch = catch_table()),
               "`catch` rows 4, 5 and 6 name fleet 'handline', which is not in `fleets`.",
               class = "opal_data_unknown_fleet")
  expect_error(opal_data(fleets = fleets, compositions = comp_table()),
               class = "opal_data_unknown_fleet")
})

test_that("data_fleet_type", {
  fleets <- data.frame(fleet = c("longline", "handline"), type = c("fishery", "trawl"))
  expect_error(opal_data(fleets = fleets),
               "Fleet 'handline' has type 'trawl'", class = "opal_data_fleet_type")
})

test_that("data_survey_catch", {
  fleets <- data.frame(fleet = c("longline", "handline"), type = c("fishery", "survey"))
  expect_error(opal_data(fleets = fleets, catch = catch_table()),
               "Fleet 'handline' is a survey but has catch rows", class = "opal_data_survey_catch")
})

test_that("data_duplicate", {
  catch <- rbind(catch_table(), catch_table()[2, ])
  expect_error(opal_data(catch = catch),
               "`catch` has 2 rows with the same fleet, year, month and season \\(first: fleet 'longline', year 2002",
               class = "opal_data_duplicate")
  expect_error(opal_data(fleets = data.frame(fleet = c("a", "a"))), class = "opal_data_duplicate")
  expect_error(opal_data(indices = rbind(index_table(), index_table()[1, ])),
               class = "opal_data_duplicate")
  expect_error(opal_data(compositions = rbind(comp_table(), comp_table()[1, ])),
               class = "opal_data_duplicate")
  catch <- data.frame(fleet = "a", year = 2000, season = 1, value = 1)
  expect_error(opal_data(catch = catch, seasons = data.frame(season = c(1, 1), month = c(1, 1))),
               class = "opal_data_duplicate")
})

test_that("data_time_both", {
  catch <- transform(catch_table(), month = 1, season = c(1, NA, NA, NA, NA, 2))
  expect_error(opal_data(catch = catch), "`catch` rows 1 and 6 give both a month and a season",
               class = "opal_data_time_both")
})

test_that("data_month_range", {
  expect_error(opal_data(indices = transform(index_table(), month = c(0, 6, 13))),
               "`indices` rows 1 and 3 have months that are not whole numbers in 1-12.",
               class = "opal_data_month_range")
  expect_error(opal_data(catch = transform(catch_table(), month = 2.5)),
               class = "opal_data_month_range")
  catch <- data.frame(fleet = "a", year = 2000, season = 1, value = 1)
  expect_error(opal_data(catch = catch, seasons = data.frame(season = 1, month = 14)),
               "`seasons` row 1 has months that are not whole numbers in 1-12.",
               class = "opal_data_month_range")
  expect_error(opal_data(catch = transform(catch_table(), month = c(NaN, 1, 1, 1, 1, 1))),
               "`catch` row 1 has months", class = "opal_data_month_range")
})

test_that("data_year", {
  expect_error(opal_data(catch = transform(catch_table(), year = year + 0.25)),
               "`catch` rows 1, 2, 3, 4, 5 and 1 more have years that are not whole numbers.",
               class = "opal_data_year")
  catch <- catch_table()
  catch$year[2] <- NA
  expect_error(opal_data(catch = catch), class = "opal_data_year")
  catch$year[2] <- 3e9
  expect_error(opal_data(catch = catch), "`catch` row 2 has years outside 1-9999.",
               class = "opal_data_year")
  catch$year[2] <- 0
  expect_error(opal_data(catch = catch), class = "opal_data_year")
})

test_that("data_season_unknown", {
  catch <- data.frame(fleet = "a", year = 2000, season = c(1, 5), value = 1)
  expect_error(opal_data(catch = catch, seasons = data.frame(season = 1:4, month = c(1, 4, 7, 10))),
               "`catch` uses season 5, which is not in the season table.",
               class = "opal_data_season_unknown")
})

test_that("data_season_range", {
  catch <- data.frame(fleet = "a", year = 2000, season = c(1, 0), value = 1, units = "weight")
  expect_error(opal_data(catch = catch),
               "`catch` row 2 has seasons that are not whole numbers from 1.",
               class = "opal_data_season_range")
  for (bad in c(1.5, -2, NaN)) {
    catch$season <- c(1, bad)
    expect_error(opal_data(catch = catch), class = "opal_data_season_range")
  }
  catch$season <- 1
  expect_error(opal_data(catch = catch, seasons = data.frame(season = c(1, 1.5), month = 1:2)),
               "`seasons` row 2 has seasons", class = "opal_data_season_range")
  # Large season numbers get the catalogue messages, not a range error.
  catch$season <- c(1, 15)
  expect_error(opal_data(catch = catch), "15 seasons cannot be equal whole months",
               class = "opal_data_seasons_uneven")
  # Seasons above the integer range are not whole numbers we can hold (#239).
  catch$season <- c(1, 3e9)
  expect_error(opal_data(catch = catch), "`catch` row 2 has seasons that are not whole numbers",
               class = "opal_data_season_range")
  catch$season <- c(1, 99)
  expect_error(opal_data(catch = catch, seasons = data.frame(season = 1:4, month = c(1, 4, 7, 10))),
               "uses season 99", class = "opal_data_season_unknown")
})

test_that("data_seasons_default", {
  indices <- transform(index_table(), month = NA, season = 2)
  expect_message(opal_data(indices = indices),
                 "No season table given: using 2 equal seasons from January \\(season 1 = Jan-Jun, season 2 = Jul-Dec\\).",
                 class = "opal_data_seasons_default")
})

test_that("data_seasons_uneven", {
  catch <- data.frame(fleet = "a", year = 2000, season = 5, value = 1)
  expect_error(opal_data(catch = catch),
               "5 seasons cannot be equal whole months; supply a season table.",
               class = "opal_data_seasons_uneven")
})

test_that("data_seasons_overlap", {
  catch <- data.frame(fleet = "a", year = 2000, season = 1, value = 1)
  seasons <- data.frame(season = c(1, 1, 2), month = c(1, 2, 2))
  expect_error(opal_data(catch = catch, seasons = seasons),
               "Month 2 is in seasons 1 and 2", class = "opal_data_seasons_overlap")
})

test_that("data_catch_negative", {
  catch <- catch_table()
  catch$value[c(2, 3)] <- c(-1, NA)
  expect_error(opal_data(catch = catch),
               "Catch for fleet 'longline' is negative or missing in 2002 and 2003.",
               class = "opal_data_catch_negative")
  catch <- catch_table()
  catch$value[4] <- Inf
  expect_error(opal_data(catch = catch), "fleet 'handline'", class = "opal_data_catch_negative")
})

test_that("data_units", {
  expect_error(opal_data(catch = transform(catch_table(), units = "tonnes")),
               "Units 'tonnes' are not allowed", class = "opal_data_units")
  expect_error(opal_data(fleets = data.frame(fleet = "a", units = "kilo")),
               class = "opal_data_units")
  expect_error(opal_data(indices = transform(index_table(), units = "biomass")),
               class = "opal_data_units")
})

test_that("data_units_mixed", {
  catch <- transform(catch_table(), units = c("weight", "numbers", rep("weight", 4)))
  expect_error(opal_data(catch = catch),
               "Fleet 'longline' has catch in both weight and numbers",
               class = "opal_data_units_mixed")
  fleets <- data.frame(fleet = c("longline", "handline"), units = "numbers")
  expect_error(opal_data(fleets = fleets, catch = transform(catch_table(), units = "weight")),
               "Fleet 'longline' has units \"numbers\" in `fleets` but catch in \"weight\"",
               class = "opal_data_units_mixed")
})

test_that("data_index_value", {
  indices <- index_table()
  indices$value[c(1, 3)] <- c(0, NA)
  expect_error(opal_data(indices = indices),
               "Index 'cpue' has values that are zero, negative or missing in 2001 and 2003.",
               class = "opal_data_index_value")
  indices <- index_table()
  indices$value[2] <- Inf
  expect_error(opal_data(indices = indices), "in 2002", class = "opal_data_index_value")
})

test_that("data_index_sd", {
  expect_error(opal_data(indices = transform(index_table(), sd_log = c(0.2, 0, 0.2))),
               "Index 'cpue' needs one of `cv` or `sd_log`, positive.",
               class = "opal_data_index_sd")
  expect_error(opal_data(indices = transform(index_table(), cv = 0.2)),
               class = "opal_data_index_sd")
  indices <- index_table()
  indices$sd_log <- NULL
  expect_error(opal_data(indices = indices), class = "opal_data_index_sd")
  expect_error(opal_data(indices = transform(index_table(), sd_log = NA)),
               class = "opal_data_index_sd")
  expect_error(opal_data(indices = transform(index_table(), sd_log = Inf)),
               class = "opal_data_index_sd")
  indices <- index_table()
  names(indices)[names(indices) == "sd_log"] <- "cv"
  indices$cv <- Inf
  expect_error(opal_data(indices = indices), class = "opal_data_index_sd")
  # A zero-row table needs neither column.
  empty <- index_table()[0, ]
  empty$sd_log <- NULL
  expect_identical(nrow(opal_data(indices = empty)$indices), 0L)
})

test_that("data_index_cv", {
  indices <- index_table()
  names(indices)[names(indices) == "sd_log"] <- "cv"
  expect_message(opal_data(indices = indices),
                 "Index CVs converted to SDs of log\\(value\\)", class = "opal_data_index_cv")
})

test_that("data_index_fleet", {
  expect_error(opal_data(fleets = data.frame(fleet = "handline"), indices = index_table()),
               "Index 'cpue' names fleet 'longline', which is not in `fleets`.",
               class = "opal_data_index_fleet")
})

test_that("data_comp_type", {
  expect_error(opal_data(compositions = transform(comp_table(), type = "age")),
               "Composition type 'age' is not allowed", class = "opal_data_comp_type")
})

test_that("data_comp_bins", {
  gap <- comp_table()
  gap$bin_lower[3] <- 41
  expect_error(opal_data(compositions = gap),
               "The length composition for fleet 'handline' in year 2002, month 3 has bins that overlap or leave gaps.",
               class = "opal_data_comp_bins")
  overlap <- comp_table()
  overlap$bin_upper[1] <- 35
  expect_error(opal_data(compositions = overlap), class = "opal_data_comp_bins")
  empty_bin <- comp_table()
  empty_bin$bin_upper[3] <- 40
  expect_error(opal_data(compositions = empty_bin), class = "opal_data_comp_bins")
  small_gap <- comp_table()
  small_gap$bin_lower[3] <- 40.01
  expect_error(opal_data(compositions = small_gap), class = "opal_data_comp_bins")
  open <- comp_table()
  open$bin_upper[3] <- Inf
  expect_error(opal_data(compositions = open),
               "bin edges that are not finite; give the plus group a finite upper edge",
               class = "opal_data_comp_bins")
  # Rounding in computed edges is not a gap.
  floats <- data.frame(fleet = "a", type = "weight", year = 2000, bin_lower = c(0, 0.1 + 0.2),
                       bin_upper = c(0.3, 0.6), count = 1)
  expect_no_error(opal_data(compositions = floats))
  # Row order within a sample does not matter.
  expect_no_error(opal_data(compositions = comp_table()[3:1, ]))
})

test_that("data_comp_count", {
  comps <- comp_table()
  comps$count[2] <- -1
  expect_error(opal_data(compositions = comps),
               "Composition counts must be zero or positive \\(fleet 'handline', year 2002, month 3\\).",
               class = "opal_data_comp_count")
  comps$count[2] <- NA
  expect_error(opal_data(compositions = comps), class = "opal_data_comp_count")
  comps$count[2] <- Inf
  expect_error(opal_data(compositions = comps), class = "opal_data_comp_count")
})

test_that("data_comp_empty", {
  comps <- rbind(transform(comp_table(year = 2003), count = 0), comp_table())
  expect_message(dat <- opal_data(compositions = comps),
                 "1 composition sample with no fish was dropped \\('handline'\\).",
                 class = "opal_data_comp_empty")
  expect_identical(dat$compositions$year, rep(2002L, 3))
  expect_identical(row.names(dat$compositions), as.character(1:3))
})

# Additions to the catalogue (notes for #238) --------------------------------------

test_that("data_column_type", {
  expect_error(opal_data(catch = list(fleet = "a", year = 2000, value = 1)),
               "`catch` must be a data frame", class = "opal_data_column_type")
  expect_error(opal_data(catch = transform(catch_table(), year = "2001")),
               "`catch`\\$year must be whole numbers, not character",
               class = "opal_data_column_type")
  expect_error(opal_data(catch = transform(catch_table(), value = "1")),
               class = "opal_data_column_type")
  expect_error(opal_data(fleets = data.frame(fleet = 1)), class = "opal_data_column_type")
})

test_that("data_index_units_mixed", {
  expect_error(opal_data(indices = transform(index_table(), units = c("weight", "numbers", "weight"))),
               "Index 'cpue' has rows in both weight and numbers; use one unit per series.",
               class = "opal_data_index_units_mixed")
})

test_that("data_index_fleet_mixed", {
  expect_error(opal_data(indices = transform(index_table(), fleet = c("longline", "handline", "longline"))),
               "Index 'cpue' has rows from fleets 'longline' and 'handline'; use one fleet per series.",
               class = "opal_data_index_fleet_mixed")
})

test_that("factor columns are converted", {
  catch <- catch_table()
  catch$fleet <- factor(catch$fleet)
  catch$year <- factor(catch$year)
  dat <- opal_data(catch = catch)
  expect_identical(dat$catch$year, rep(2001:2003, 2))
  expect_identical(dat$catch$fleet, catch_table()$fleet)
  catch$year <- factor(c("a", "b", "c", "a", "b", "c"))
  expect_error(opal_data(catch = catch), "must be whole numbers, not factor",
               class = "opal_data_column_type")
})

test_that("data_comp_sex", {
  expect_error(opal_data(compositions = transform(comp_table(), sex = "both")),
               "Composition sex 'both' is not allowed", class = "opal_data_comp_sex")
})

test_that("data_missing_value", {
  catch <- catch_table()
  catch$fleet[2] <- NA
  expect_error(opal_data(fleets = data.frame(fleet = c("longline", "handline")), catch = catch),
               "`catch` row 2 has no fleet.", class = "opal_data_missing_value")
  expect_error(opal_data(fleets = data.frame(fleet = c("a", ""))),
               class = "opal_data_missing_value")
  comps <- comp_table()
  comps$bin_upper[1] <- NA
  expect_error(opal_data(compositions = comps), class = "opal_data_missing_value")
})

test_that("data_units_missing", {
  catch <- catch_table()
  catch$units <- NULL
  expect_error(opal_data(catch = catch),
               "No catch units given for fleets 'longline' and 'handline'; set `units` in `catch` or `fleets`: \"weight\" or \"numbers\"",
               class = "opal_data_units_missing")
  expect_no_message(opal_data(catch = transform(catch_table(), units = "numbers")))
  # Only the fleets without units are named; units from `fleets` are enough.
  fleets <- data.frame(fleet = c("longline", "handline"), units = c("numbers", NA))
  expect_error(opal_data(fleets = fleets, catch = catch),
               "No catch units given for fleet 'handline';", class = "opal_data_units_missing")
  fleets$units[2] <- "weight"
  dat <- expect_no_message(opal_data(fleets = fleets, catch = catch))
  expect_identical(dat$catch$units, rep(c("numbers", "weight"), each = 3))
  # NA rows in `catch` take the fleet's units from the other rows.
  catch <- transform(catch_table(), units = c("t", NA, NA, NA, NA, "kg"))
  expect_identical(opal_data(catch = catch)$catch$units, rep(c("t", "kg"), each = 3))
})

test_that("an opal_data object rebuilds identically and silently", {
  indices <- index_table()
  names(indices)[names(indices) == "sd_log"] <- "cv"
  comps <- transform(comp_table(), month = NA, season = 2)
  comps <- rbind(comps, transform(comps, year = 2003, count = 0))
  dat <- suppressMessages(opal_data(catch = catch_table(), indices = indices,
                                    compositions = comps))
  expect_no_message(again <- do.call(opal_data, unclass(dat)))
  expect_identical(again, dat)
})

test_that("opal_data(<opal_data>) re-validates and returns it unchanged", {
  dat <- suppressMessages(opal_data(catch = catch_table(), indices = index_table(),
                                    compositions = transform(comp_table(), month = NA, season = 2)))
  expect_no_message(again <- opal_data(dat))
  expect_identical(again, dat)
  edited <- dat
  edited$catch$value[1] <- -5
  expect_error(opal_data(edited), class = "opal_data_catch_negative")
  expect_error(opal_data(dat, catch = catch_table()), class = "opal_data_unknown_argument")
})

test_that("data_time_overlap", {
  catch <- data.frame(fleet = "a", year = 2000, month = c(NA, 3), value = 1, units = "weight")
  expect_error(opal_data(catch = catch),
               "`catch` rows 1 and 2 for fleet 'a' cover the same calendar month (March 2000); give each calendar month once per fleet.",
               fixed = TRUE,
               class = "opal_data_time_overlap")
  catch <- data.frame(fleet = "a", year = 2000, month = c(NA, NA), season = c(NA, 1),
                      value = 1, units = "weight")
  expect_error(suppressMessages(opal_data(catch = catch)), class = "opal_data_time_overlap")
  # A month inside a season's months, by the season table (Dec-Feb of 2000
  # covers December 1999 to February 2000, #239).
  catch <- data.frame(fleet = "a", year = 2000, month = c(NA, 1), season = c(1, NA),
                      value = 1, units = "weight")
  seasons <- data.frame(season = c(1, 1, 1, 2), month = c(12, 1, 2, 3))
  expect_error(opal_data(catch = catch, seasons = seasons), class = "opal_data_time_overlap")
  catch$month[2] <- 3
  expect_no_error(opal_data(catch = catch, seasons = seasons))
  # Indices: within one series.
  indices <- transform(index_table(), month = c(6, NA, 6), year = c(2001, 2001, 2002))
  expect_error(opal_data(indices = indices), "`indices` rows 1 and 2 for index 'cpue' cover the same calendar month \\(June 2001\\)",
               class = "opal_data_time_overlap")
  # Compositions: within one fleet, type and sex.
  comps <- rbind(comp_table(), transform(comp_table(), month = NA))
  expect_error(opal_data(compositions = comps),
               "`compositions` rows 1, 2, 3, 4, 5 and 1 more for fleet 'handline', length, sexes combined cover the same calendar month \\(March 2002\\)",
               class = "opal_data_time_overlap")
  # Not overlapping: other years, other series, other types or sexes.
  catch <- data.frame(fleet = "a", year = c(2000, 2001, 2001), month = c(NA, 3, 4),
                      value = 1, units = "weight")
  expect_no_error(opal_data(catch = catch))
  comps <- transform(comp_table(), sex = NA_character_)
  comps <- rbind(comps, transform(comps, month = NA, type = "weight"),
                 transform(comps, month = NA, sex = "female"))
  expect_no_error(opal_data(compositions = comps))
  indices <- rbind(index_table(), transform(index_table(), index = "survey", month = NA))
  expect_no_error(opal_data(indices = indices))
})

test_that("data_time_overlap names only the overlapping rows", {
  catch <- data.frame(fleet = "a", year = 2000, month = c(1:5, 7, NA), season = c(rep(NA, 6), 3),
                      value = 1, units = "weight")
  quarters <- data.frame(season = rep(1:4, each = 3), month = 1:12)
  expect_error(opal_data(catch = catch, seasons = quarters),
               "`catch` rows 6 and 7 for fleet 'a' cover the same calendar month \\(July 2000\\)", class = "opal_data_time_overlap")
  catch$month[6] <- 6
  expect_no_error(opal_data(catch = catch, seasons = quarters))
})

test_that("index CVs are converted precisely; cv and sd_log are not mixed", {
  indices <- index_table()
  names(indices)[names(indices) == "sd_log"] <- "cv"
  indices$cv <- 1e-9
  dat <- suppressMessages(opal_data(indices = indices))
  expect_equal(dat$indices$sd_log, rep(1e-9, 3), tolerance = 1e-12)
  expect_identical(opal_data(dat), dat)
  indices$cv <- 1e200
  expect_error(suppressMessages(opal_data(indices = indices)), "Index 'cpue' needs one of",
               class = "opal_data_index_sd")
  # Both columns: error, also when used in different rows.
  mixed <- transform(index_table(), cv = c(NA, 0.2, NA), sd_log = c(0.2, NA, 0.2))
  expect_error(opal_data(indices = mixed), class = "opal_data_index_sd")
  # Neither column: the message names the index.
  neither <- index_table()
  neither$sd_log <- NULL
  expect_error(opal_data(indices = neither), "Index 'cpue' needs one of",
               class = "opal_data_index_sd")
})

test_that("bin edges are non-negative and gaps are relative to the bins", {
  comps <- data.frame(fleet = "a", type = "weight", year = 2000, bin_lower = c(-10, 0),
                      bin_upper = c(0, 10), count = 1)
  expect_error(opal_data(compositions = comps), "bin edges must be non-negative",
               class = "opal_data_comp_bins")
  tiny <- data.frame(fleet = "a", type = "weight", year = 2000, bin_lower = c(0, 5e-9),
                     bin_upper = c(1e-8, 2e-8), count = 1)
  expect_error(opal_data(compositions = tiny), class = "opal_data_comp_bins")
})

test_that("re-validation checks the object's tables and derives seasons afresh", {
  dat <- opal_data(catch = catch_table())
  broken <- dat
  broken$catch <- list(1)
  expect_error(opal_data(broken), class = "opal_data_column_type")
  edited <- dat
  edited$catch <- rbind(edited$catch, data.frame(fleet = "longline", year = 2004L, month = NA_integer_,
                                                 season = 2L, value = 5, units = "weight"))
  expect_message(again <- opal_data(edited), class = "opal_data_seasons_default")
  expect_identical(nrow(again$seasons), 12L)
})

test_that("integer columns drop classes; empty areas and labels", {
  catch <- catch_table()
  catch$year <- I(catch$year)
  dat <- opal_data(catch = catch)
  expect_identical(dat$catch$year, rep(2001:2003, 2))
  expect_error(opal_data(fleets = data.frame(fleet = "a", area = "")),
               class = "opal_data_missing_value")
  dat <- opal_data(fleets = data.frame(fleet = c("a", "b"), label = c("", "B")))
  expect_identical(dat$fleets$label, c("a", "B"))
})

test_that("fleet order, matrix and list columns, monthly seasons, print of an edit", {
  dat <- opal_data(catch = catch_table()[1:3, ], indices = transform(index_table(), fleet = "survey"),
                   compositions = comp_table(fleet = "trawl"))
  expect_identical(dat$fleets$fleet, c("longline", "survey", "trawl"))
  expect_identical(dat$fleets$type, c("fishery", "survey", "survey"))
  catch <- catch_table()
  catch$value <- matrix(catch$value)
  expect_error(opal_data(catch = catch), class = "opal_data_column_type")
  catch <- catch_table()
  catch$fleet <- as.list(catch$fleet)
  expect_error(opal_data(catch = catch), class = "opal_data_column_type")
  catch <- data.frame(fleet = "a", year = 2000, season = 1:12, value = 1, units = "weight")
  expect_message(opal_data(catch = catch), "using 12 equal seasons from January \\(season 1 = Jan,",
                 class = "opal_data_seasons_default")
  expect_message(opal_data(catch = transform(catch[1, ], season = 1)), "using 1 equal season from",
                 class = "opal_data_seasons_default")
  dat <- opal_data(catch = catch_table())
  dat$catch$year[1] <- NA
  dat$fleets$type[1] <- NA
  expect_output(print(dat), "Catch: 6 rows, years 2001-2003")
})

test_that("zero-row tables are accepted", {
  dat <- opal_data(catch = catch_table()[0, ], compositions = comp_table()[0, ])
  expect_identical(nrow(dat$catch), 0L)
  expect_identical(nrow(dat$compositions), 0L)
  expect_named(dat$compositions, c("fleet", "type", "year", "month", "season", "sex",
                                   "bin_lower", "bin_upper", "count"))
  expect_type(dat$catch$year, "integer")
})

test_that("conditions carry their id", {
  err <- tryCatch(opal_data(catch = transform(catch_table(), units = "kilo")),
                  error = identity)
  expect_s3_class(err, "opal_condition")
  expect_identical(err$id, "data_units")
  expect_null(conditionCall(err))
})

# Bundled models ------------------------------------------------------------------

# Every bundled model's observations build a valid opal_data object, with the
# same catch, index values and composition samples as the 0.2.0 data list.
# The full round trip through the configuration is #242's.
expect_bundled_observations <- function(data, first_year, steps_per_year, lf = NULL, wf = NULL) {
  tables <- legacy_observation_tables(data, first_year, steps_per_year, lf = lf, wf = wf)
  dat <- suppressMessages(do.call(opal_data, tables))
  expect_s3_class(dat, "opal_data")
  expect_identical(dat$fleets$fleet, tables$fleets$fleet)
  removed <- pmax(data$catch_obs_ysf, 0)
  expect_equal(sum(dat$catch$value), sum(removed))
  expect_equal(as.vector(tapply(dat$catch$value, factor(dat$catch$fleet, dat$fleets$fleet), sum,
                             default = 0)),
               unname(apply(removed, 3, sum)))
  expect_identical(nrow(dat$indices), nrow(data$cpue_data))
  expect_equal(dat$indices$sd_log, data$cpue_data$se)
  invisible(dat)
}

count_samples <- function(dat, type) {
  comps <- dat$compositions[dat$compositions$type == type, ]
  nrow(unique(comps[c("fleet", "year", "month", "season", "sex")]))
}

test_that("the observations of opal_baseline build an opal_data object", {
  data(opal_baseline_data, package = "opal", envir = environment())
  dat <- expect_bundled_observations(opal_baseline_data, 1952, 4)
  expect_identical(count_samples(dat, "length"), sum(opal_baseline_data$lf_n > 0))
  expect_identical(count_samples(dat, "weight"), sum(opal_baseline_data$wf_n > 0))
})

test_that("the observations of wcpo_bet build an opal_data object", {
  data(wcpo_bet_data, package = "opal", envir = environment())
  data(wcpo_bet_lf, package = "opal", envir = environment())
  data(wcpo_bet_wf, package = "opal", envir = environment())
  dat <- expect_bundled_observations(wcpo_bet_data, 1952, 4, lf = wcpo_bet_lf, wf = wcpo_bet_wf)
  expect_gt(count_samples(dat, "length"), 0)
  expect_gt(count_samples(dat, "weight"), 0)
})

test_that("the observations of io_yft build an opal_data object", {
  data(io_yft_data, package = "opal", envir = environment())
  dat <- expect_bundled_observations(io_yft_data, 1, 4)
  expect_identical(count_samples(dat, "length"), sum(io_yft_data$lf_n > 0))
})

test_that("the observations of the Opakapaka quickstart build an opal_data object", {
  skip_if_not_installed("tidyr")
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  dat <- expect_bundled_observations(data, 1949, 1)
  expect_identical(count_samples(dat, "length"), sum(data$lf_n > 0))
  expect_true(all(is.na(dat$catch$month)))
})
