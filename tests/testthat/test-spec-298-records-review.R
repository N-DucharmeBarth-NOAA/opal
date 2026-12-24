# Hand-worked tests of the new engine's records (#298 part 2) after the review by
# Gemini (2026-12-24). Gemini's review is the source of the findings (B1-B4, S1, S2,
# N1, D1) and of the untested behaviours (S3, "M" numbers); every expected value here
# was worked from dev/ENGINE-SPEC.md, dev/CONFIG-SPEC.md and 0.2.0's rule.

rv_quiet <- function(x) suppressMessages(suppressWarnings(x))

rv_bins <- function(fleet, year, edges, count, type = "length", month = NA_integer_,
                    bin_units = NULL) {
  n <- length(edges) - 1L
  d <- data.frame(fleet = fleet, type = type, year = year, month = month,
                  bin_lower = edges[-(n + 1L)], bin_upper = edges[-1L], count = count)
  if (!is.null(bin_units)) d$bin_units <- bin_units
  d
}

rv_data <- function(compositions = NULL, fleets = "a", years = 2001:2002, ...) {
  rv_quiet(opal_data(
    fleets = data.frame(fleet = fleets, type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(fleets, each = length(years)), year = years, value = 10,
                       units = "t"),
    compositions = compositions, ...))
}

rv_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0), growth_cv = c(0.1, 0.1),
    maturity = c(age_50 = 2, age_95 = 3), length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    n_age = n_age), list(...), keep.null = TRUE)
  do.call(biology, args)
}

rv_config <- function(data, bio = rv_bio(), preset = "default", dt = 1,
                      grid = c(start = 10, width = 10, count = 4), ...) {
  rv_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                       biology = bio, length_bins = grid, ...))
}

rv_set <- function(cfg, name, value) {
  k <- which(cfg$settings$setting == name)
  if (length(k)) {
    cfg$settings$value[[k]] <- value
  } else {
    row <- cfg$settings[1, ]
    row$setting <- name
    row$value <- list(value)
    cfg$settings <- rbind(cfg$settings, row)
  }
  cfg
}

rv_weight_grid <- function(cfg, start, width, count) {
  cfg <- rv_set(cfg, "weight_bin_start", start)
  cfg <- rv_set(cfg, "weight_bin_width", width)
  rv_set(cfg, "weight_bin_count", as.integer(count))
}

# Multinomial composition rows without a constant, so that observations are counts.
rv_comp <- function(cfg, type = "length", tails = "accumulate", min_size = NA_real_,
                    max_size = NA_real_) {
  k <- cfg$likelihood$component == paste0(type, "_composition")
  stopifnot(any(k))
  cfg$likelihood$distribution[k] <- "multinomial"
  cfg$likelihood$add_to_comp[k] <- 0
  cfg$likelihood$n_cap[k] <- NA_real_
  cfg$likelihood$var_adjust[k] <- 1
  cfg$likelihood$tails[k] <- tails
  cfg$likelihood$min_size[k] <- min_size
  cfg$likelihood$max_size[k] <- max_size
  cfg$parameters <- cfg$parameters[cfg$parameters$quantity != "composition_dispersion", ]
  cfg
}

rv_build <- function(cfg) rv_quiet(.opal_engine_inputs(cfg))
rv_obs <- function(x, k) x$comp_obs[x$composition_records$obs_start[k]:x$composition_records$obs_end[k]]
rv_scheme <- function(x, k) x$schemes[[x$composition_records$scheme[k]]]
rv_rebin <- function(x, k) unname(as.matrix(rv_scheme(x, k)$rebin))

# The share of each model bin (columns, edges `from`) in each sample bin (rows, edges
# `to`): the part of the model bin's span that lies in the sample bin. This is the
# arithmetic of the test; a test says where it pools the ends.
rv_overlap <- function(from, to) {
  outer(seq_len(length(to) - 1L), seq_len(length(from) - 1L), function(i, j) {
    pmax(0, pmin(to[i + 1L], from[j + 1L]) - pmax(to[i], from[j])) / (from[j + 1L] - from[j])
  })
}

rv_expect_error <- function(expr, class) {
  e <- tryCatch(rv_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
}

# B1: edges and size limits within the tolerance of a grid edge ------------------------------
# 0.2.0: a sample whose edges equal the model's within the tolerance is on the model's
# bins; min_size and max_size name the model bin with that lower edge (within the
# tolerance); the observed counts are pooled into those bins.

rv_near_length <- function(preset, tails = "accumulate") {
  data <- rv_data(rv_bins("a", 2001, c(10.3, 20.3, 30.3, 40.3, 50.3), c(10, 20, 30, 40)))
  cfg <- rv_set(rv_config(data, preset = preset), "length_edge_tol", 0.5)
  rv_comp(cfg, tails = tails, min_size = 19.7, max_size = 30.3)
}

test_that("B1: length edges and limits near a grid edge keep 0.2.0's bins", {
  skip_on_cran()
  for (preset in c("legacy", "default")) {
    x <- rv_build(rv_near_length(preset))
    # Bins 2 and 3 (lower edges 20 and 30): 10 + 20 and 30 + 40.
    expect_equal(rv_scheme(x, 1)$edges, c(20, 30, 40), label = preset)
    expect_equal(rv_obs(x, 1), c(30, 70), label = preset)
    expect_equal(x$composition_records$n, 100, label = preset)
    expect_equal(rv_rebin(x, 1), rbind(c(1, 1, 0, 0), c(0, 0, 1, 1)), label = preset)
  }
})

test_that("B1: the legacy truncate near a grid edge drops the predicted fish only", {
  skip_on_cran()
  x <- rv_build(rv_near_length("legacy", "truncate"))
  expect_equal(rv_obs(x, 1), c(30, 70))
  expect_equal(rv_rebin(x, 1), rbind(c(0, 1, 0, 0), c(0, 0, 1, 0)))
})

test_that("B1: weight edges and limits near a grid edge use the model's weight bins", {
  skip_on_cran()
  # Weight bins 0-2, ..., 8-10; the sample's edges are within 0.05 of them.
  data <- rv_data(rv_bins("a", 2001, c(0, 2.04, 4.04, 6.04, 8.04, 10), c(5, 10, 20, 30, 35),
                          type = "weight"))
  grid <- c(start = 10, width = 20, count = 5)
  # Length bins 10-30, ..., 90-110 weigh a L^3.
  w <- 1e-5 * c(10, 30, 50, 70, 90, 110)^3
  full <- rv_overlap(w, c(0, 2, 4, 6, 8, 10))
  cfg <- rv_weight_grid(rv_config(data, preset = "legacy", grid = grid), 0, 2, 5)
  cfg <- rv_set(cfg, "weight_edge_tol", 0.05)
  x <- rv_build(rv_comp(cfg, "weight"))
  # Fish heavier than the weight grid are in no bin (0.2.0).
  expect_equal(rv_rebin(x, 1), full)
  expect_equal(rv_obs(x, 1), c(5, 10, 20, 30, 35))
  # min_size 1.96 is the bin from 2: the first two bins are pooled.
  x <- rv_build(rv_comp(cfg, "weight", min_size = 1.96))
  expect_equal(rv_obs(x, 1), c(15, 20, 30, 35))
  expect_equal(rv_rebin(x, 1), rbind(full[1, ] + full[2, ], full[3:5, ]))
})

# B2: grids only for the types in use ---------------------------------------------------------

rv_at_age <- function(compositions, ...) {
  cfg <- rv_config(rv_data(compositions, years = 2001:2003), bio = rv_bio(weight = 1:5),
                   first_year = 2001, last_year = 2003, ...)
  cfg <- rv_quiet(form(cfg, "selectivity_age", "a", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  cfg
}

rv_expect_clean <- function(cfg) {
  warnings <- testthat::capture_warnings(setup <- suppressMessages(opal_setup(cfg)))
  expect_length(warnings, 0L)
  expect_false(anyNA(setup$messages$id))
}

test_that("B2: unused and out-of-calendar weight samples raise no warning", {
  skip_on_cran()
  cfg <- rv_at_age(rv_bins("a", 2002, c(0, 1, 2), c(4, 6), type = "weight"))
  cfg$likelihood$use[cfg$likelihood$component == "weight_composition"] <- FALSE
  rv_expect_clean(cfg)
  rv_expect_clean(rv_at_age(rv_bins("a", 1999, c(0, 1, 2), c(4, 6), type = "weight")))
})

test_that("B2: weight samples with a weight grid but no length_weight are a setup error", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(0, 1, 2), c(4, 6), type = "weight"))
  cfg <- rv_config(data, bio = rv_bio(length_weight = NULL, weight = 1:5))
  cfg <- rv_weight_grid(cfg, 0, 1, 2)
  e <- tryCatch(rv_quiet(opal_setup(cfg)), error = function(e) e)
  expect_s3_class(e, "opal_setup_errors")
  expect_match(if (inherits(e, "condition")) conditionMessage(e) else "", "length_weight",
               fixed = TRUE)
})

# B3: max_size with weight_edge_tol = 0 --------------------------------------------------------

test_that("B3: max_size keeps its bin when weight_edge_tol is 0", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(0, 2, 4, 6, 8), c(5, 10, 15, 20), type = "weight"))
  cfg <- rv_set(rv_config(data), "weight_edge_tol", 0)
  # max_size is the lower edge of the last bin kept: bins 2-4 and 4-6, 10 + 15 fish.
  x <- rv_build(rv_comp(cfg, "weight", "truncate", min_size = 2, max_size = 4))
  expect_equal(x$composition_records$n, 25)
  expect_equal(rv_scheme(x, 1)$edges, c(2, 4, 6))
  expect_equal(rv_obs(x, 1), c(10, 15))
  # One bin.
  x <- rv_build(rv_comp(cfg, "weight", "truncate", min_size = 2, max_size = 2))
  expect_equal(x$composition_records$n, 10)
  expect_equal(rv_scheme(x, 1)$edges, c(2, 4))
})

# B4: the cache of schemes ---------------------------------------------------------------------

test_that("B4: edges that differ by more than the tolerance have their own scheme", {
  skip_on_cran()
  grid <- c(start = 100, width = 1, count = 20)
  for (off_year in 2001:2002) {
    on_year <- 4003 - off_year
    data <- rv_data(rbind(rv_bins("a", on_year, c(100, 101, 120), c(3, 7)),
                          rv_bins("a", off_year, c(100, 101 + 4e-8, 120), c(3, 7))))
    x <- rv_build(rv_comp(rv_config(data, grid = grid)))
    expect_length(x$schemes, 2L)
    on <- which(x$composition_records$year == on_year)
    off <- which(x$composition_records$year == off_year)
    # Length bin 101-102: all in the second sample bin, or 4e-8 of it in the first.
    expect_equal(rv_rebin(x, on)[, 2], c(0, 1), tolerance = 1e-12)
    expect_equal(rv_rebin(x, off)[, 2], c(4e-8, 1 - 4e-8), tolerance = 1e-10)
    expect_equal(rv_rebin(x, off)[1, 2] / 4e-8, 1, tolerance = 1e-5)
  }
})

# S1: records of a step are in order of time (R17) ----------------------------------------------

test_that("S1: an October model puts November before the February that follows", {
  skip_on_cran()
  data <- rv_data(rbind(rv_bins("a", 2002, c(10, 30, 50), c(3, 7), month = 2L),
                        rv_bins("a", 2001, c(10, 30, 50), c(4, 6), month = 11L)))
  x <- rv_build(rv_comp(rv_config(data, year_start_month = 10L)))
  r <- x$composition_records
  expect_equal(r$year, c(2001, 2002))
  expect_equal(r$month, c(11, 2))
})

test_that("S1: a first-quarter sample comes before a November sample of its year", {
  skip_on_cran()
  quarter <- rv_bins("a", 2001, c(10, 30, 50), c(3, 7))
  quarter$season <- 1L
  month <- rv_bins("a", 2001, c(10, 30, 50), c(4, 6), month = 11L)
  month$season <- NA_integer_
  data <- rv_data(rbind(month, quarter),
                  seasons = data.frame(season = rep(1:4, each = 3), month = 1:12))
  r <- rv_build(rv_comp(rv_config(data)))$composition_records
  expect_equal(r$season, c(1, NA))
  expect_equal(r$month, c(NA, 11))
})

# S2: size limits ------------------------------------------------------------------------------

test_that("S2: a size limit that is not a finite number from 0 is a setup error", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(0, 2, 4, 6), c(5, 10, 15), type = "weight"))
  base <- rv_comp(rv_config(data), "weight")
  for (column in c("min_size", "max_size")) {
    for (value in c(-5, Inf, -Inf, NaN)) {
      cfg <- base
      cfg$likelihood[[column]][cfg$likelihood$component == "weight_composition"] <- value
      e <- tryCatch(rv_quiet(opal_setup(cfg)), error = function(e) e)
      expect_true(inherits(e, "opal_setup_likelihood"), label = paste(column, "=", value))
    }
  }
})

test_that("S2: a range that leaves a fleet without any fish is said", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(0, 2, 4, 6), c(5, 10, 15), type = "weight"))
  cfg <- rv_comp(rv_config(data), "weight", "truncate", min_size = 100, max_size = 200)
  expect_equal(nrow(rv_build(cfg)$composition_records), 0L)
  # No message id is specified: some message names the fleet and the limits.
  text <- rv_quiet(opal_setup(cfg))$messages$text
  expect_true(any(grepl("'a'", text, fixed = TRUE) & grepl("min_size|max_size", text)))
})

# N1: the plural of one month ------------------------------------------------------------------

test_that("N1: one fishing month is singular", {
  skip_on_cran()
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "a", year = 2001:2003, month = 7L, value = 10, units = "t"),
    indices = data.frame(index = "srv", fleet = "b", year = 2004, month = 1L, value = 1,
                         sd_log = 0.2, units = "numbers")))
  text <- NULL
  withCallingHandlers(
    suppressMessages(opal_config(data, dt = 1)),
    warning = function(w) {
      if (inherits(w, "opal_config_years_incomplete")) text <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    })
  expect_match(paste(text, collapse = ""), "of the 1 fishing month of model year 2004",
               fixed = TRUE)
})

# D1 and M07, M08, M31: index records ----------------------------------------------------------

rv_index_config <- function() {
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = "f", type = "fishery", units = "t"),
    catch = data.frame(fleet = "f", year = 2001:2002, value = 10, units = "t"),
    indices = data.frame(index = c("a1", "b1", "c1", "d1"), fleet = "f", year = 2001L,
                         value = c(10, 20, 30, 40), sd_log = 0.2,
                         units = c("kg", "n", "lb", "1000s"))))
  cfg <- rv_config(data)
  # Names in the order a, b, c, d; times in the order b, d, a, c.
  times <- c(a1 = 0.5, b1 = 0, c1 = 0.75, d1 = 0.25)
  k <- cfg$timing$process == "index"
  cfg$timing$fraction[k] <- unname(times[cfg$timing$target[k]])
  cfg
}

test_that("D1, M07: each index record points to the event of its own observation", {
  skip_on_cran()
  x <- rv_build(rv_index_config())
  r <- x$index_records
  expect_equal(r$index, c("b1", "d1", "a1", "c1"))
  event <- x$events[match(r$event, x$events$event), ]
  expect_equal(event$kind, rep("index", 4))
  expect_equal(event$fraction, c(0, 0.25, 0.5, 0.75))
  expect_equal(event$ref, r$obs)
  expect_equal(exp(x$index_obs[r$obs]), c(20, 40, 10, 30))
})

test_that("M08, M31: index units in weight or numbers; a series of one row has no creep", {
  skip_on_cran()
  r <- rv_build(rv_index_config())$index_records
  expect_equal(r$in_weight[match(c("a1", "b1", "c1", "d1"), r$index)],
               c(TRUE, FALSE, TRUE, FALSE))
  expect_equal(r$creep_step, c(0, 0, 0, 0))
  # One index record in the whole model.
  cfg <- rv_index_config()
  cfg$likelihood$use[cfg$likelihood$component == "index" & cfg$likelihood$target != "a1"] <- FALSE
  r <- rv_build(cfg)$index_records
  expect_equal(r$index, "a1")
  expect_equal(r$creep_step, 0)
})

# Settings and units (M03-M05, M09-M11, M13) ----------------------------------------------------

rv_units_config <- function() {
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = c("mass", "count"), type = "fishery", units = c("kg", "1000s")),
    catch = data.frame(fleet = rep(c("mass", "count"), each = 2), year = rep(2001:2002, 2),
                       value = c(10, 10, 2, 2), units = rep(c("kg", "1000s"), each = 2)),
    compositions = rbind(
      rv_bins("mass", 2001, c(10, 20, 30), c(3, 7), bin_units = "cm"),
      rv_bins("mass", 2001, c(0, 1, 2), c(4, 6), type = "weight", bin_units = "kg"))))
  cfg <- rv_config(data, grid = c(start = 100, width = 100, count = 3))
  cfg <- rv_set(cfg, "length_units", "mm")
  cfg <- rv_set(cfg, "mass_units", "lb")
  rv_set(cfg, "count_units", "n")
}

test_that("units: catch and bins in mm, lb and single fish", {
  skip_on_cran()
  x <- rv_build(rv_units_config())
  r <- x$removals
  # 1 lb = 0.45359237 kg; 2 thousand fish are 2000 fish.
  expect_equal(r$catch[r$fleet == "mass"], rep(10 / 0.45359237, 2))
  expect_equal(r$catch[r$fleet == "count"], c(2000, 2000))
  k <- x$composition_records
  expect_equal(rv_scheme(x, which(k$type == "length"))$edges, c(100, 200, 300))
  expect_equal(rv_scheme(x, which(k$type == "weight"))$edges, c(0, 1, 2) / 0.45359237)
})

test_that("M11: weight_edge_tol decides whether a sample is on the model's weight bins", {
  skip_on_cran()
  # Edge 2.02 is within 0.05 of the model edge 2, and not within the default tolerance.
  # Only a sample on the model's bins has a size range under the legacy preset.
  data <- rv_data(rv_bins("a", 2001, c(0, 2.02, 4, 6), c(3, 4, 5), type = "weight"))
  cfg <- rv_config(data, preset = "legacy", grid = c(start = 10, width = 20, count = 5))
  cfg <- rv_weight_grid(rv_comp(cfg, "weight", min_size = 2), 0, 2, 3)
  expect_equal(rv_obs(rv_build(rv_set(cfg, "weight_edge_tol", 0.05)), 1), c(7, 5))
  expect_equal(rv_obs(rv_build(rv_set(cfg, "weight_edge_tol", 1e-8)), 1), c(3, 4, 5))
})

test_that("M27: monthly steps", {
  skip_on_cran()
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001L, value = 120, units = "t"),
    indices = data.frame(index = "srv", fleet = "a", year = 2001L, month = c(1L, 7L, 12L),
                         value = c(2, 4, 8), sd_log = 0.2, units = "t")))
  bio <- rv_bio(growth = c(L1 = 10, L2 = 40, k = 0.3, A1 = 1 / 12, A2 = 2), n_age = 24)
  x <- rv_build(rv_config(data, bio = bio, dt = 1 / 12))
  expect_equal(x$removals$catch, rep(10, 12))
  expect_equal(x$events$step[match(x$index_records$event, x$events$event)], c(1, 7, 12))
})

# Times, catch timing and intervals (M01, M02, M20) ----------------------------------------------

test_that("M01: times of a step that agree to 1e-9 are one time (R10)", {
  skip_on_cran()
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001L, value = 10, units = "t"),
    indices = data.frame(index = c("i", "j"), fleet = "a", year = 2001L, value = 1,
                         sd_log = 0.2, units = "t")))
  cfg <- rv_config(data)
  # "agree to 1e-9" is read as including a difference of exactly 1e-9.
  for (gap in c(5e-10, 1e-9)) {
    cfg$timing$fraction[cfg$timing$process == "index" & cfg$timing$target == "j"] <- gap
    x <- rv_build(cfg)
    e <- x$events[x$events$kind == "index", ]
    expect_identical(e$fraction, c(0, 0), label = paste("gap", gap))
  }
})

test_that("M02: a split catch row that the user owns does not follow the method (R12)", {
  skip_on_cran()
  # Annual catch in model years from October is split over two steps.
  cfg <- rv_config(rv_data(), year_start_month = 10L)
  split <- which(cfg$timing$process == "catch" & !is.na(cfg$timing$year))
  expect_true(all(cfg$timing$origin[split] == "data"))
  continuous <- rv_set(cfg, "catch_method", "continuous")
  expect_no_error(rv_build(continuous))
  continuous$timing$origin[split[1]] <- "user"
  rv_expect_error(.opal_engine_inputs(continuous), "setup_catch_interval")
})

test_that("M20: another fleet's catch inside an owned interval is an error (R12)", {
  skip_on_cran()
  cfg <- rv_set(rv_config(rv_data(fleets = c("a", "b"))), "catch_method", "continuous")
  b <- which(cfg$timing$process == "catch" & cfg$timing$target == "b")
  cfg$timing$fraction[b] <- 0.5
  cfg$timing$fraction_end[b] <- 1
  cfg$timing$origin[b] <- "user"
  rv_expect_error(.opal_engine_inputs(cfg), "setup_catch_interval")
})

# Compositions (M13, M14, M17, M23) --------------------------------------------------------------

test_that("M23: max_size alone", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(10, 20, 30, 40, 50), c(10, 20, 30, 40)))
  x <- rv_build(rv_comp(rv_config(data), tails = "truncate", max_size = 30))
  # Bins up to the one that starts at 30: 10 + 20 + 30 fish.
  expect_equal(rv_scheme(x, 1)$edges, c(10, 20, 30, 40))
  expect_equal(x$composition_records$n, 60)
  expect_equal(rv_obs(x, 1), c(10, 20, 30))
})

rv_no_catch_both <- function() {
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = "fishery", units = "t"),
    catch = data.frame(fleet = c("a", "b", "b"), year = c(2001L, 2001L, 2002L), value = 10,
                       units = "t"),
    compositions = rbind(rv_bins("a", 2002L, c(10, 20, 30), c(3, 7)),
                         rv_bins("a", 2002L, c(0, 1, 2), c(4, 6), type = "weight"))))
  rv_config(data)
}

test_that("M14: one snapshot message for each composition type (R18)", {
  skip_on_cran()
  cfg <- rv_no_catch_both()
  cfg$likelihood$form[grepl("_composition$", cfg$likelihood$component)] <- "catch_weighted"
  text <- character()
  rv_quiet(withCallingHandlers(
    .opal_engine_inputs(cfg),
    opal_setup_composition_snapshot = function(m) {
      text <<- c(text, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  expect_length(text, 2L)
  expect_equal(sum(grepl("1 length composition sample of 'a'", text, fixed = TRUE)), 1L)
  expect_equal(sum(grepl("1 weight composition sample of 'a'", text, fixed = TRUE)), 1L)
})

test_that("M17: a catch-weighted accumulator, which has no time, comes after the snapshot", {
  skip_on_cran()
  # A reading: ENGINE-SPEC 3.4 orders accumulators by step, fleet and time, and does not
  # say where one without a time goes.
  cfg <- rv_no_catch_both()
  cfg$data$catch <- rbind(cfg$data$catch, cfg$data$catch[1, ])
  cfg$data$catch$year[nrow(cfg$data$catch)] <- 2002L
  cfg$timing$fraction[cfg$timing$process == "composition"] <- 0.5
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "catch_weighted"
  cfg$likelihood$form[cfg$likelihood$component == "weight_composition"] <- "snapshot"
  expect_equal(rv_build(cfg)$accumulators$form, c("snapshot", "catch_weighted"))
})

test_that("M13: length bins in another unit than the model's are converted", {
  skip_on_cran()
  data <- rv_data(rv_bins("a", 2001, c(100, 200, 300), c(3, 7), bin_units = "mm"))
  x <- rv_build(rv_comp(rv_config(data)))
  expect_equal(rv_scheme(x, 1)$edges, c(10, 20, 30))
})

# Fractional rebinning (S4) ------------------------------------------------------------------------

# Length bins 10-20, ..., 40-50 weigh 1e-5 L^3: 0.01-0.08, 0.08-0.27, 0.27-0.64 and
# 0.64-1.25 (width 0.61).
rv_fraction_config <- function(width, count) {
  edges <- seq(0, width * count, by = width)
  data <- rv_data(rv_bins("a", 2001, edges, seq_len(count), type = "weight"))
  rv_weight_grid(rv_comp(rv_config(data), "weight"), 0, width, count)
}

test_that("S4: the heaviest length bin splits 36/61 and 25/61 over two weight bins", {
  skip_on_cran()
  x <- rv_build(rv_fraction_config(1, 2))
  # Of 0.64-1.25, 0.36 lies below 1 and 0.25 above.
  expect_equal(rv_rebin(x, 1), rbind(c(1, 1, 1, 36 / 61), c(0, 0, 0, 25 / 61)))
})

test_that("S4: weight bins narrower than a length bin share its column", {
  skip_on_cran()
  x <- rv_build(rv_fraction_config(0.25, 6))
  # Weight bins of 0.25 from 0 to 1.5.
  expect_equal(rv_rebin(x, 1), cbind(
    c(1, 0, 0, 0, 0, 0),                      # 0.01-0.08
    c(17, 2, 0, 0, 0, 0) / 19,                # 0.08-0.27
    c(0, 23, 14, 0, 0, 0) / 37,               # 0.27-0.64
    c(0, 0, 11, 25, 25, 0) / 61))             # 0.64-1.25
})

# opal_config(): model years (M29, M30) --------------------------------------------------------

test_that("M29: the one complete model year is named when it is the only one", {
  skip_on_cran()
  # Annual catch 2001 and 2002, model years from October: 2001 has 9 of its months,
  # 2002 all 12 and 2003 3.
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001:2002, value = 10, units = "t")))
  text <- NULL
  withCallingHandlers(
    suppressMessages(opal_config(data, dt = 1, year_start_month = 10L)),
    warning = function(w) {
      if (inherits(w, "opal_config_years_incomplete")) text <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    })
  expect_match(paste(text, collapse = ""), "Give first_year = 2002 and last_year = 2002",
               fixed = TRUE)
})

test_that("M30: a length and a weight sample that move to the next year are two", {
  skip_on_cran()
  data <- rv_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001L, month = c(1L, 11L), value = 10, units = "t"),
    compositions = rbind(
      rv_bins("a", 2001, c(10, 20, 30), c(3, 7), month = 11L),
      rv_bins("a", 2001, c(0, 1, 2), c(4, 6), type = "weight", month = 11L))))
  text <- NULL
  withCallingHandlers(
    suppressWarnings(opal_config(data, dt = 1, year_start_month = 10L)),
    message = function(m) {
      if (inherits(m, "opal_config_year_start")) text <<- conditionMessage(m)
      invokeRestart("muffleMessage")
    })
  # November 2001 lies in model year 2002.
  expect_match(paste(text, collapse = ""), "2 observations moved", fixed = TRUE)
})
