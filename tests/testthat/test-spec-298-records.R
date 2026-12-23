# Spec tests of opal #298, part 2 (design.md section 9): events, removals,
# catch timing, model years, accumulators, records, observations, settlement.
# Written from dev/ENGINE-SPEC.md, dev/CONFIG-SPEC.md and the accepted design,
# not from the builder. Expected values are worked out by hand in the comments,
# except in the tests marked "as 0.2.0".

r298_quiet <- function(x) suppressMessages(suppressWarnings(x))

r298_bins <- function(fleet, year, count, month = NA_integer_, type = "length",
                      edges = c(10, 20, 30, 40, 50)) {
  data.frame(fleet = fleet, type = type, year = year, month = month,
             bin_lower = edges[-length(edges)], bin_upper = edges[-1], count = count)
}

# The base data: model years 2001-2003; longline and seine (catch in t) and a
# survey (numbers). Length compositions of the longline in every year and of the
# survey in 2002 and 2003, so that steps 2 and 3 have one snapshot each and
# step 1 has none under the legacy preset (ENGINE-SPEC 3.1's event numbers).
r298_counts <- list(longline = list(c(10, 20, 30, 40), c(0, 50, 25, 25), c(5, 5, 80, 10)),
                    survey = list(NULL, c(25, 25, 25, 25), c(10, 40, 40, 10)))

r298_data <- function(seine = c(5, 6, 7), two_indices = FALSE) {
  indices <- data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = c(1, 2, 4),
                        sd_log = 0.2, units = "numbers")
  if (two_indices) {
    indices <- rbind(indices, data.frame(index = "cpue", fleet = "longline", year = 2002:2003,
                                         value = c(5, 8), sd_log = 0.3, units = "t"))
  }
  r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine", "survey"),
                        type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", "numbers")),
    catch = data.frame(fleet = rep(c("longline", "seine"), each = 3), year = rep(2001:2003, 2),
                       value = c(10, 20, 30, seine), units = "t"),
    indices = indices,
    compositions = rbind(
      r298_bins("longline", 2001, r298_counts$longline[[1]]),
      r298_bins("longline", 2002, r298_counts$longline[[2]]),
      r298_bins("longline", 2003, r298_counts$longline[[3]]),
      r298_bins("survey", 2002, r298_counts$survey[[2]]),
      r298_bins("survey", 2003, r298_counts$survey[[3]]))))
}

r298_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0), growth_cv = c(0.1, 0.1),
    maturity = c(age_50 = 2, age_95 = 3), length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    n_age = n_age), list(...), keep.null = TRUE)
  do.call(biology, args)
}

r298_config <- function(data = r298_data(), dt = 1, preset = "legacy", bio = r298_bio(), ...) {
  r298_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                         biology = bio, length_bins = c(start = 10, width = 10, count = 4), ...))
}

# The engine inputs of a configuration that opal_setup() accepts.
r298_inputs <- function(cfg) {
  setup <- r298_quiet(opal_setup(cfg))
  r298_quiet(.opal_engine_inputs(setup$config))
}
# Below setup: for configurations that the 0.2.0 engine cannot run.
r298_build <- function(cfg) r298_quiet(.opal_engine_inputs(cfg))

r298_version <- function(x, quantity, name) {
  v <- x$versions$version[x$versions$quantity == quantity & x$versions$name == name]
  stopifnot(length(v) == 1L)
  v
}

r298_method <- function(cfg, method) r298_quiet(setting(cfg, "catch_method", method))

# The catch rows of `timing` of a fleet that apply to every step.
r298_catch_row <- function(cfg, fleet) {
  which(cfg$timing$process == "catch" & cfg$timing$target == fleet & is.na(cfg$timing$year))
}

# Two pulses of the longline in step 1: 0.3 at fraction 0 and 0.7 at 0.5.
r298_two_pulses <- function(cfg) {
  row <- cfg$timing[r298_catch_row(cfg, "longline"), ]
  rows <- rbind(row, row)
  rows$step <- 1L
  rows$fraction <- c(0, 0.5)
  rows$share <- c(0.3, 0.7)
  rows$origin <- "user"
  cfg$timing <- rbind(cfg$timing, rows)
  cfg
}

r298_events <- function(x, step, kind) {
  x$events[x$events$step == step & x$events$kind == kind, ]
}

# The removals of one step, with the fraction of their event.
r298_removals <- function(x, step = NULL) {
  r <- x$removals
  e <- match(r$event, x$events$event)
  r$step <- x$events$step[e]
  r$fraction <- x$events$fraction[e]
  r$fraction_end <- x$events$fraction_end[e]
  if (!is.null(step)) r <- r[r$step == step, ]
  r[order(r$step, r$fraction, r$fleet), ]
}

# R11: the survival rows of every step cover 0 to 1 without gaps or overlaps.
r298_expect_survival <- function(x, n_step) {
  for (s in seq_len(n_step)) {
    e <- r298_events(x, s, "survival")
    e <- e[order(e$fraction), ]
    expect_gt(nrow(e), 0L)
    expect_equal(c(e$fraction, 1), c(0, e$fraction_end), label = paste("survival of step", s))
  }
}

r298_expect_error <- function(expr, class, ...) {
  e <- tryCatch(r298_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
  text <- if (inherits(e, "condition")) conditionMessage(e) else ""
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
  invisible(e)
}

r298_mask_rtmb <- function(env = parent.frame()) {
  stopper <- function(name) {
    force(name)
    function(...) stop("RTMB function called by the builder: ", name)
  }
  mask <- function(names, package) {
    bindings <- stats::setNames(lapply(names, stopper), names)
    do.call(testthat::local_mocked_bindings, c(bindings, list(.package = package, .env = env)))
  }
  mask(c("MakeADFun", "MakeTape", "ADoverload", "AD", "advector", "OBS", "ADREPORT", "REPORT",
         "getAll", "logspace_add", "sdreport", "DataEval"), "RTMB")
  mask(c("ADoverload", "OBS", "ADREPORT", "REPORT", "getAll", "logspace_add"), "opal")
}

# Events ------------------------------------------------------------------------------

test_that("R3: events and records are made with no RTMB call", {
  skip_on_cran()
  setup <- r298_quiet(opal_setup(r298_config()))
  r298_mask_rtmb()
  x <- r298_quiet(.opal_engine_inputs(setup$config))
  expect_true(all(c("steps", "events", "removals", "index_records", "accumulators",
                    "composition_records", "schemes", "index_obs", "comp_obs", "settlement",
                    "deviation_map") %in% names(x)))
})

test_that("design section 2: the steps are the calendar", {
  skip_on_cran()
  s <- r298_inputs(r298_config())$steps
  expect_equal(s$step, 1:3)
  expect_equal(s$year, 2001:2003)
  expect_equal(s$step_in_year, c(1, 1, 1))
  expect_equal(s$t_start, c(2001, 2002, 2003))
  expect_equal(s$dt, c(1, 1, 1))
})

test_that("R10, R13: the full event table of a three-step model (ENGINE-SPEC 3.1)", {
  skip_on_cran()
  x <- r298_inputs(r298_config())
  e <- x$events
  expect_identical(names(e), c("event", "step", "fraction", "fraction_end", "kind", "ref",
                               "biology", "fished"))
  expect_type(e$event, "integer")
  expect_type(e$step, "integer")
  expect_type(e$fraction, "double")
  expect_type(e$fraction_end, "double")
  expect_type(e$kind, "character")
  expect_type(e$ref, "integer")
  expect_type(e$biology, "integer")
  expect_type(e$fished, "logical")
  # The initial spawning record; step 1 (no snapshot); steps 2 and 3; terminal.
  first <- c("index", "removal", "survival", "ageing", "spawning", "settlement")
  full <- append(first, "snapshot", after = 1L)
  expect_equal(e$event, 1:22)
  expect_equal(e$kind, c("spawning", first, full, full, "terminal"))
  expect_equal(e$step, c(0, rep(1, 6), rep(2, 7), rep(3, 7), 3))
  at <- function(kind) e$kind == kind
  expect_equal(e$fraction, ifelse(e$kind %in% c("ageing", "settlement", "terminal") |
                                    e$kind == "spawning", 1, 0))
  expect_equal(e$fraction_end, ifelse(at("survival"), 1, NA_real_))
  expect_equal(e$fished, ifelse(at("survival"), TRUE, NA))
  expect_equal(e$biology,
               ifelse(e$kind %in% c("ageing", "settlement", "terminal"), NA_integer_, 1L))
  expect_equal(e$ref[at("spawning")], 1:4)
  expect_equal(e$ref[at("index")], 1:3)
  expect_equal(e$ref[at("removal")], c(1, 3, 5))       # first of two rows each
  expect_equal(e$ref[at("settlement")], 1:3)
  expect_true(all(is.na(e$ref[at("survival") | at("ageing") | at("terminal")])))
  snap <- e[at("snapshot"), ]
  expect_equal(x$accumulators$fleet[snap$ref], c("survey", "survey"))
  expect_equal(x$accumulators$open[snap$ref], snap$event)
  expect_equal(x$accumulators$close[snap$ref], snap$event)
  # Step 3, events 15-21, as in ENGINE-SPEC 3.1.
  expect_equal(e$kind[15:21], full)
  expect_equal(e$ref[c(15, 17, 20, 21)], c(3, 5, 4, 3))
})

test_that("R10, R11: quarterly steps, annual catch and an annual index", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "longline", year = 2001, value = 40, units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001, value = 3, sd_log = 0.2,
                         units = "numbers")))
  x <- r298_inputs(r298_config(data, dt = 0.25, preset = "default"))
  expect_equal(x$steps$t_start, c(2001, 2001.25, 2001.5, 2001.75))
  expect_equal(x$steps$step_in_year, 1:4)
  expect_equal(x$steps$dt, rep(0.25, 4))
  # The annual index's midpoint, 2001.5, is a step boundary: step 3.
  plain <- c("removal", "survival", "ageing", "spawning", "settlement")
  expect_equal(x$events$kind, c("spawning", plain, plain, "index", plain, plain, "terminal"))
  expect_equal(r298_events(x, 3, "index")$fraction, 0)
  expect_equal(r298_removals(x)$catch, rep(10, 4))      # 40 t by month share
  r298_expect_survival(x, 4)
})

# Removals ------------------------------------------------------------------------------

test_that("ENGINE-SPEC 3.2: removals by fleet, with selectivity and accumulator", {
  skip_on_cran()
  x <- r298_inputs(r298_config())
  r <- r298_removals(x)
  expect_equal(r$step, c(1, 1, 2, 2, 3, 3))
  expect_equal(r$fleet, rep(c("longline", "seine"), 3))
  expect_equal(r$catch, c(10, 5, 20, 6, 30, 7))
  expect_true(all(r$in_weight))
  for (fleet in c("longline", "seine")) {
    expect_equal(r$selectivity[r$fleet == fleet],
                 rep(r298_version(x, "selectivity_length", fleet), 3))
  }
  # Legacy preset: the longline's compositions are catch-weighted, the seine has none.
  expect_true(all(is.na(r$accumulator[r$fleet == "seine"])))
  a <- r$accumulator[r$fleet == "longline"]
  expect_equal(x$accumulators$form[a], rep("catch_weighted", 3))
  expect_equal(x$accumulators$fleet[a], rep("longline", 3))
  expect_equal(x$accumulators$open[a], r$event[r$fleet == "longline"])
  expect_equal(x$accumulators$close[a], r$event[r$fleet == "longline"])
})

test_that("ENGINE-SPEC 3.2: catch in numbers and in another mass unit", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine"), type = "fishery",
                        units = c("numbers", "kg")),
    catch = data.frame(fleet = c("longline", "seine"), year = 2001, value = c(12, 3000),
                       units = c("numbers", "kg"))))
  r <- r298_removals(r298_inputs(r298_config(data)))
  expect_equal(r$fleet, c("longline", "seine"))
  expect_equal(r$catch, c(12, 3))           # numbers as stored; kg to t
  expect_equal(r$in_weight, c(FALSE, TRUE))
})

test_that("R11: no row without catch, and survival covers a step without catch", {
  skip_on_cran()
  x <- r298_inputs(r298_config(r298_data(seine = c(5, 0, 7))))
  expect_equal(r298_removals(x, 2)$fleet, "longline")
  expect_true(all(x$removals$catch > 0))
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "longline", year = c(2001, 2003), value = c(10, 30), units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = 1,
                         sd_log = 0.2, units = "numbers")))
  x <- r298_inputs(r298_config(data))
  expect_equal(nrow(r298_events(x, 2, "removal")), 0L)
  expect_equal(r298_removals(x)$step, c(1, 3))
  expect_true(all(r298_events(x, 2, "survival")$fished))
  r298_expect_survival(x, 3)
})

test_that("R12: no removal before first_catch_step", {
  skip_on_cran()
  x <- r298_inputs(r298_quiet(setting(r298_config(), "first_catch_step", 2L)))
  expect_equal(r298_removals(x)$step, c(2, 2, 3, 3))
  expect_equal(nrow(r298_events(x, 1, "removal")), 0L)
  r298_expect_survival(x, 3)
  # R18, legacy: the longline's sample of step 1 still has a catch-weighted
  # accumulator, which no event adds to.
  rec <- x$composition_records
  a <- x$accumulators[rec$accumulator[rec$fleet == "longline" & rec$year == 2001], ]
  expect_equal(a$form, "catch_weighted")
  expect_true(is.na(a$open) && is.na(a$close))
})

test_that("R10-R12: two pulses in a step split its survival and share its catch", {
  skip_on_cran()
  x <- r298_build(r298_two_pulses(r298_config(preset = "default")))
  r <- r298_removals(x, 1)
  expect_equal(r$fraction, c(0, 0, 0.5))
  expect_equal(r$fleet, c("longline", "seine", "longline"))
  expect_equal(r$catch, c(3, 5, 7))          # 10 t x 0.3 and 0.7
  e <- x$events[x$events$step == 1, ]
  e <- e[e$kind %in% c("index", "removal", "survival"), ]
  expect_equal(e$kind, c("index", "removal", "survival", "removal", "survival"))
  expect_equal(e$fraction, c(0, 0, 0, 0.5, 0.5))
  expect_equal(e$fraction_end, c(NA, NA, 0.5, NA, 1))
  r298_expect_survival(x, 3)
  # R18: several pulses, so the fleet's sample is catch-weighted over both.
  rec <- x$composition_records
  a <- x$accumulators[rec$accumulator[rec$fleet == "longline" & rec$year == 2001], ]
  ll <- r[r$fleet == "longline", ]
  expect_equal(a$form, "catch_weighted")
  expect_equal(c(a$open, a$close), ll$event)
  expect_equal(ll$accumulator, rep(a$accumulator, 2))
})

test_that("R10, R11: a record inside a step splits its survival", {
  skip_on_cran()
  cfg <- r298_config()
  i <- which(cfg$timing$process == "index" & cfg$timing$year == 2002)
  cfg$timing$fraction[i] <- 0.5
  x <- r298_build(cfg)
  e <- x$events[x$events$step == 2 & x$events$kind %in% c("index", "removal", "survival"), ]
  expect_equal(e$kind, c("removal", "survival", "index", "survival"))
  expect_equal(e$fraction, c(0, 0, 0.5, 0.5))
  r298_expect_survival(x, 3)
})

test_that("R12: a removal that owns an interval applies its mortality itself", {
  skip_on_cran()
  cfg <- r298_method(r298_config(), "continuous")
  x <- r298_build(cfg)
  r <- r298_removals(x, 1)
  expect_equal(r$fraction, c(0, 0))
  expect_equal(r$fraction_end, c(1, 1))
  s <- r298_events(x, 1, "survival")
  expect_equal(c(s$fraction, s$fraction_end), c(0, 1))
  expect_false(s$fished)
  # Half the step owned: the rest is ordinary survival.
  i <- which(cfg$timing$process == "catch")
  cfg$timing$fraction_end[i] <- 0.5
  cfg$timing$origin[i] <- "user"
  x <- r298_build(cfg)
  expect_equal(r298_removals(x, 1)$fraction_end, c(0.5, 0.5))
  s <- r298_events(x, 1, "survival")
  s <- s[order(s$fraction), ]
  expect_equal(s$fraction, c(0, 0.5))
  expect_equal(s$fraction_end, c(0.5, 1))
  expect_equal(s$fished, c(FALSE, TRUE))
  r298_expect_survival(x, 3)
})

# Every catch row owns [0, end], with the ends given per fleet.
r298_owned <- function(longline_end, seine_end) {
  cfg <- r298_method(r298_config(), "continuous")
  for (f in list(list("longline", longline_end), list("seine", seine_end))) {
    i <- r298_catch_row(cfg, f[[1]])
    cfg$timing$fraction_end[i] <- f[[2]]
    cfg$timing$origin[i] <- "user"
  }
  cfg
}

test_that("R12: an event inside an owned interval is an error", {
  skip_on_cran()
  cfg <- r298_owned(1, 1)
  cfg$timing$fraction[cfg$timing$process == "index" & cfg$timing$year == 2002] <- 0.5
  r298_expect_error(.opal_engine_inputs(cfg), "setup_catch_interval", "`timing`", "index", "srv",
                    "0.5", "inside the interval")
})

test_that("R12: the removals of one event have the same fraction_end", {
  skip_on_cran()
  r298_expect_error(.opal_engine_inputs(r298_owned(0.5, 1)), "setup_catch_interval", "`timing`",
                    "longline", "seine", "different fraction_end")
})

test_that("R12: a fraction_end on a pulse is an error, at setup too", {
  skip_on_cran()
  cfg <- r298_config()
  i <- r298_catch_row(cfg, "seine")
  cfg$timing$fraction_end[i] <- 0.9
  r298_expect_error(opal_setup(cfg), "setup_catch_interval", "`timing`", "seine",
                    "fraction_end = 0.9", "harvest_rate")
  r298_expect_error(.opal_engine_inputs(cfg), "setup_catch_interval", "seine",
                    "Remove fraction_end")
})

test_that("R12: an edited continuous row without fraction_end is an error", {
  skip_on_cran()
  cfg <- r298_method(r298_config(), "continuous")
  cfg$timing$fraction[r298_catch_row(cfg, "seine")] <- 0.25
  r298_expect_error(.opal_engine_inputs(cfg), "setup_catch_interval", "`timing`", "seine",
                    "Give fraction_end")
})

# Default timing --------------------------------------------------------------------------

# Longline catch of 10 t in March and 30 t in September 2001.
r298_monthly <- function() {
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001, month = c(3L, 9L), value = c(10, 30),
                       units = "t")))
  r298_config(data, preset = "default")
}

r298_timing_of <- function(cfg) {
  r <- r298_removals(r298_build(cfg))
  unname(as.list(r[c("step", "fraction", "fraction_end", "catch")]))
}

test_that("R12: unedited catch rows follow the catch method", {
  skip_on_cran()
  cfg <- r298_monthly()
  expect_equal(r298_timing_of(cfg), list(1, 0, NA_real_, 40))
  # pope: the catch-weighted month midpoint, (10 x 2.5 + 30 x 8.5) / (40 x 12) = 7/12.
  expect_equal(r298_timing_of(r298_method(cfg, "pope")), list(1, 7 / 12, NA_real_, 40))
  # continuous: one interval over the step.
  expect_equal(r298_timing_of(r298_method(cfg, "continuous")), list(1, 0, 1, 40))
})

test_that("R12: an edited catch row stays, with or without a change of origin", {
  skip_on_cran()
  cfg <- r298_monthly()
  i <- r298_catch_row(cfg, "longline")
  moved <- cfg
  moved$timing$fraction[i] <- 0.25             # origin still "default"
  expect_equal(r298_timing_of(moved), list(1, 0.25, NA_real_, 40))
  expect_equal(r298_timing_of(r298_method(moved, "pope")), list(1, 0.25, NA_real_, 40))
  user <- cfg
  user$timing$origin[i] <- "user"              # fraction still 0
  expect_equal(r298_timing_of(r298_method(user, "pope")), list(1, 0, NA_real_, 40))
})

test_that("R12: a split row keeps its step and share; its fraction follows the method", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001, value = 40, units = "t")))
  cfg <- r298_config(data, dt = 0.5, preset = "default")
  split <- which(cfg$timing$process == "catch" & !is.na(cfg$timing$year))
  expect_equal(cfg$timing$origin[split], c("data", "data"))
  cfg$timing$share[split] <- c(0.25, 0.75)
  expect_equal(r298_timing_of(cfg), list(c(1, 2), c(0, 0), c(NA_real_, NA), c(10, 30)))
  # pope: the middle of each half year's months is half-way through the step.
  expect_equal(r298_timing_of(r298_method(cfg, "pope")),
               list(c(1, 2), c(0.5, 0.5), c(NA_real_, NA), c(10, 30)))
  expect_equal(r298_timing_of(r298_method(cfg, "continuous")),
               list(c(1, 2), c(0, 0), c(1, 1), c(10, 30)))
})

# Model years -------------------------------------------------------------------------------

test_that("R14: October model years with annual catch, index and composition rows", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "a", year = 2001:2002, value = c(40, 80), units = "t"),
    indices = data.frame(index = c("annual", "annual", "monthly", "monthly"), fleet = "b",
                         year = c(2001, 2002, 2001, 2001), month = c(NA, NA, 9L, 10L),
                         value = 1:4, sd_log = 0.2, units = "numbers"),
    compositions = rbind(r298_bins("a", 2002, c(1, 2, 3, 4)),
                         r298_bins("b", 2001, c(4, 3, 2, 1), month = 9L),
                         r298_bins("b", 2001, c(1, 1, 1, 1), month = 10L))))
  x <- r298_inputs(r298_config(data, year_start_month = 10L))
  # Model years 2001-2003; each starts in October of the calendar year before.
  expect_equal(x$steps$year, 2001:2003)
  expect_equal(x$steps$t_start, c(2000, 2001, 2002) + 9 / 12)
  # 2001's catch is 9 months in model year 2001 and 3 in 2002; 2002's likewise.
  expect_equal(r298_removals(x)$catch, c(30, 10 + 60, 20))
  rec <- x$index_records
  step <- x$events$step[match(rec$event, x$events$event)]
  stored <- data$indices[rec$row, ]
  # Annual rows: the model year of the calendar mid-year. Monthly rows: September
  # 2001 ends model year 2001, October 2001 starts 2002.
  expected <- ifelse(stored$index == "annual", stored$year - 2000,
                     ifelse(stored$month == 9, 1, 2))
  expect_equal(step, expected)
  comp <- x$composition_records
  at <- x$accumulators$open[comp$accumulator]
  step <- x$events$step[match(at, x$events$event)]
  expect_equal(step[comp$fleet == "a"], 2)
  expect_equal(step[comp$fleet == "b" & comp$month %in% 9], 1)
  expect_equal(step[comp$fleet == "b" & comp$month %in% 10], 2)
})

test_that("R14: a midpoint on a July start belongs to the model year that starts there", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b", "c"), type = c("fishery", "survey", "fishery"),
                        units = c("t", "numbers", "t")),
    catch = data.frame(fleet = c("a", "a", "c"), year = 2020, month = c(6L, 7L, NA),
                       value = c(10, 20, 40), units = "t"),
    indices = data.frame(index = "srv", fleet = "b", year = 2020, value = 1, sd_log = 0.2,
                         units = "numbers"),
    compositions = r298_bins("b", 2020, c(1, 2, 3, 4))))
  x <- r298_inputs(r298_config(data, year_start_month = 7L))
  expect_equal(x$steps$year, 2020:2021)
  expect_equal(x$steps$t_start, c(2019.5, 2020.5))
  r <- r298_removals(x)
  # June in model year 2020, July in 2021; the annual 40 t is half in each.
  expect_equal(r$catch[r$fleet == "a"], c(10, 20))
  expect_equal(r$catch[r$fleet == "c"], c(20, 20))
  expect_equal(x$events$step[x$events$kind == "index"], 2)
  expect_equal(x$events$step[x$events$kind == "snapshot"], 2)
})

# Three model years from October, or the same written with January years and every
# date moved on three months. Annual index rows keep their year.
r298_october <- function(shift) {
  year <- c(2000, 2001, 2001, 2002, 2002, 2003)
  month <- c(11L, 2L, 11L, 2L, 11L, 2L)
  if (shift) {
    year <- year + (month + 3L > 12L)
    month <- ((month + 2L) %% 12L) + 1L
  }
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "a", year = year, month = month, value = c(5, 6, 7, 8, 9, 10),
                       units = "t"),
    indices = data.frame(index = "srv", fleet = "b", year = 2001:2003, value = c(3, 2, 1),
                         sd_log = 0.2, units = "numbers"),
    compositions = do.call(rbind, lapply(1:3, function(k) {
      r298_bins("a", year[2 * k], c(k, 2, 3, 4), month = month[2 * k])
    }))))
  r298_config(data, year_start_month = if (shift) 1L else 10L)
}

test_that("design section 6 (O): an October model equals its January rewriting", {
  skip_on_cran()
  oct <- r298_quiet(opal_setup(r298_october(FALSE)))
  jan <- r298_quiet(opal_setup(r298_october(TRUE)))
  expect_false(is.null(oct$inputs))
  keep <- setdiff(names(jan$inputs$data), "cpue_data")
  expect_equal(oct$inputs$data[keep], jan$inputs$data[keep])
  columns <- c("ts", "fishery", "value", "se")
  expect_equal(oct$inputs$data$cpue_data[columns], jan$inputs$data$cpue_data[columns])
  a <- r298_quiet(opal_rtmb(opal_obj(oct)))
  b <- r298_quiet(opal_rtmb(opal_obj(jan)))
  expect_equal(a$par, b$par)
  expect_equal(a$fn(a$par), b$fn(a$par))
  expect_equal(a$gr(a$par), b$gr(a$par))
  x <- r298_quiet(.opal_engine_inputs(oct$config))
  y <- r298_quiet(.opal_engine_inputs(jan$config))
  expect_equal(x$events, y$events)
  expect_equal(x$removals, y$removals)
  expect_equal(x$index_obs, y$index_obs)
  expect_equal(x$comp_obs, y$comp_obs)
})

# Records ------------------------------------------------------------------------------------

r298_index_config <- function() {
  cfg <- r298_config(r298_data(two_indices = TRUE))
  set <- function(parameter, target, value) {
    i <- which(cfg$parameters$parameter == parameter & cfg$parameters$target == target)
    stopifnot(length(i) == 1L)
    cfg$parameters$init[i] <<- value
    cfg$parameters$lower[i] <<- 0
    cfg$parameters$upper[i] <<- Inf
    cfg$parameters$prior[i] <<- "none"
  }
  set("index_creep", "srv", 0.01)
  set("index_creep", "cpue", 0.02)
  set("index_extra_sd", "srv", 0.1)
  set("index_extra_sd", "cpue", 0.2)
  set("index_hyperstability", "srv", 1)
  set("index_hyperstability", "cpue", 0.8)
  cfg$likelihood$lambda[cfg$likelihood$component == "index" &
                          cfg$likelihood$target == "cpue"] <- 0.5
  cfg
}

test_that("R17, ENGINE-SPEC 3.4: an index record rebuilds its data row", {
  skip_on_cran()
  cfg <- r298_index_config()
  x <- r298_inputs(cfg)
  data <- cfg$data$indices
  r <- x$index_records
  expect_equal(sort(r$row), 1:5)
  expect_equal(sort(r$obs), 1:5)
  expect_length(x$index_obs, 5L)
  d <- data[r$row, ]
  cpue <- d$index == "cpue"
  expect_equal(r$index, d$index)
  expect_equal(x$index_obs[r$obs], log(d$value))
  expect_equal(r$sd_log, ifelse(cpue, 0.3, 0.2))
  expect_equal(r$lambda, ifelse(cpue, 0.5, 1))
  expect_equal(r$in_weight, cpue)
  # Creep counts each series from 0.
  expect_equal(r$creep_step, d$year - ifelse(cpue, 2002L, 2001L))
  expect_equal(unname(x$parameters$cpue_creep[r$creep]), ifelse(cpue, 0.02, 0.01))
  expect_equal(unname(x$parameters$log_cpue_tau[r$extra_sd]), log(ifelse(cpue, 0.2, 0.1)))
  expect_equal(unname(x$parameters$log_cpue_omega[r$hyperstability]),
               log(ifelse(cpue, 0.8, 1)))
  for (k in seq_len(nrow(r))) {
    fleet <- if (cpue[k]) "longline" else "survey"
    expect_equal(r$selectivity[k], r298_version(x, "selectivity_length", fleet))
    expect_equal(r$catchability[k], r298_version(x, "catchability", d$index[k]))
    e <- x$events[x$events$event == r$event[k], ]
    expect_equal(e$kind, "index")
    expect_equal(e$ref, k)
    expect_equal(e$step, d$year[k] - 2000L)
  }
  expect_equal(sum(x$events$kind == "index"), 5L)
})

test_that("3.4: creep_step follows time, not the order of the rows", {
  skip_on_cran()
  cfg <- r298_index_config()
  cfg$data$indices <- cfg$data$indices[c(4, 2, 5, 3, 1), ]
  x <- r298_build(cfg)
  r <- x$index_records
  d <- cfg$data$indices[r$row, ]
  expect_equal(x$index_obs[r$obs], log(d$value))
  expect_equal(r$creep_step, d$year - ifelse(d$index == "cpue", 2002L, 2001L))
})

# Each composition record rebuilds its sample: setup adds the constant a to the
# proportions p by the default formula, (p + a) / (1 + n_bin * a) (ENGINE-SPEC
# R54 and R32), and the result is scaled to n. Here n_bin = 4.
r298_expect_samples <- function(x, n, constant) {
  r <- x$composition_records
  expect_equal(nrow(r), 5L)
  expect_equal(r$record, 1:5)
  expect_length(x$comp_obs, 20L)
  seen <- integer()
  for (k in seq_len(nrow(r))) {
    fleet <- r$fleet[k]
    counts <- r298_counts[[fleet]][[r$year[k] - 2000L]]
    position <- r$obs_start[k]:r$obs_end[k]
    seen <- c(seen, position)
    seg <- x$comp_obs[position]
    expect_equal(seg, n[[fleet]] * (counts / 100 + constant) / (1 + 4 * constant), tolerance = 1e-12,
                 label = paste(fleet, r$year[k]))
    expect_equal(r$n[k], n[[fleet]])
    expect_equal(r$cells[[k]], which(seg > 0), label = paste("cells", fleet, r$year[k]))
    s <- x$schemes[[r$scheme[k]]]
    expect_equal(s$type, "length")
    expect_equal(s$tails, "accumulate")
    expect_equal(s$edges, c(10, 20, 30, 40, 50))
    expect_equal(unname(as.matrix(s$rebin)), diag(4))
    expect_equal(x$accumulators$fleet[r$accumulator[k]], fleet)
  }
  expect_equal(sort(seen), 1:20)
  expect_equal(r$component, rep("length_composition", 5))
  expect_equal(r$type, rep("length", 5))
  expect_equal(r$distribution, rep("multinomial", 5))
  expect_equal(r$constant, rep(constant, 5))
  expect_true(all(is.na(r$dispersion)))
  expect_equal(r$lambda, rep(1, 5))
  expect_equal(r$biology, rep(1, 5))
}

test_that("R17: composition records rebuild every sample from the flat vector", {
  skip_on_cran()
  x <- r298_inputs(r298_config())
  r298_expect_samples(x, n = list(longline = 100, survey = 100), constant = 1e-8)
})

test_that("R17, R31: effective n scales the counts, and cells skip zeros", {
  skip_on_cran()
  cfg <- r298_config()
  rows <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$add_to_comp[rows] <- 0
  cfg$likelihood$var_adjust[rows & cfg$likelihood$target %in% "survey"] <- 2
  x <- r298_inputs(cfg)
  r298_expect_samples(x, n = list(longline = 100, survey = 50), constant = 0)
  r <- x$composition_records
  expect_equal(r$cells[[which(r$fleet == "longline" & r$year == 2002)]], 2:4)
})

test_that("ENGINE-SPEC 3.5: a Dirichlet-multinomial record points at its theta", {
  skip_on_cran()
  cfg <- r298_config(preset = "default")
  i <- which(cfg$parameters$parameter == "length_comp_theta" & cfg$parameters$target == "survey")
  cfg$parameters$init[i] <- 2
  x <- r298_inputs(cfg)
  r <- x$composition_records
  expect_equal(r$distribution, rep("dirichlet_multinomial", 5))
  expect_equal(unname(x$parameters$log_lf_tau[r$dispersion]),
               ifelse(r$fleet == "survey", log(2), 0))
})

test_that("R17: length and weight samples of one fleet and time share an accumulator", {
  skip_on_cran()
  weights <- c(0, 0.5, 1)
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = rbind(
      r298_bins("longline", 2001, c(1, 2, 3, 4)), r298_bins("longline", 2002, c(4, 3, 2, 1)),
      r298_bins("longline", 2001, c(5, 5), type = "weight", edges = weights),
      r298_bins("longline", 2002, c(6, 4), type = "weight", edges = weights))))
  cfg <- r298_config(data)
  # The 0.2.0 engine maps weight compositions only with the weight grid settings
  # (two bins of 0.5 kg from 0); the three come together.
  rows <- cfg$settings[rep(1L, 3L), ]
  rows$setting <- c("weight_bin_start", "weight_bin_width", "weight_bin_count")
  rows$value <- list(0, 0.5, 2L)
  cfg$settings <- rbind(cfg$settings, rows)
  x <- r298_inputs(cfg)
  r <- x$composition_records
  expect_equal(nrow(r), 4L)
  expect_equal(nrow(x$accumulators), 2L)
  for (year in 2001:2002) {
    a <- r$accumulator[r$year == year]
    expect_equal(sort(r$type[r$year == year]), c("length", "weight"))
    expect_equal(a[1], a[2])
  }
  expect_false(r$accumulator[r$year == 2001][1] == r$accumulator[r$year == 2002][1])
})

# A longline with catch in 2001 and 2003 and samples in 2001 and 2002.
r298_no_catch <- function(preset) {
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = data.frame(fleet = "longline", year = c(2001, 2003), value = 10, units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = 1,
                         sd_log = 0.2, units = "numbers"),
    compositions = rbind(r298_bins("longline", 2001, c(1, 2, 3, 4)),
                         r298_bins("longline", 2002, c(4, 3, 2, 1)))))
  r298_config(data, preset = preset)
}

r298_accumulator_of <- function(x, year) {
  x$accumulators[x$composition_records$accumulator[x$composition_records$year == year], ]
}

test_that("R18: default preset, a sample in a step without catch is a snapshot", {
  skip_on_cran()
  x <- r298_inputs(r298_no_catch("default"))
  for (year in 2001:2002) {
    a <- r298_accumulator_of(x, year)
    e <- x$events[x$events$kind == "snapshot" & x$events$step == year - 2000, ]
    expect_equal(a$form, "snapshot")     # one pulse (2001) or none (2002)
    expect_equal(c(a$open, a$close), c(e$event, e$event))
    expect_equal(e$ref, a$accumulator)
  }
  expect_true(all(is.na(x$removals$accumulator)))
})

test_that("R18: asking for catch_weighted in a step without catch gives a message", {
  skip_on_cran()
  cfg <- r298_no_catch("default")
  cfg$likelihood$form[cfg$likelihood$component == "length_composition"] <- "catch_weighted"
  text <- NULL
  x <- suppressWarnings(withCallingHandlers(
    .opal_engine_inputs(cfg),
    message = function(m) {
      if (inherits(m, "opal_setup_composition_snapshot")) text <<- c(text, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  expect_length(text, 1L)
  expect_match(paste(text, collapse = ""), "1 length composition samples of 'longline'",
               fixed = TRUE)
  expect_match(paste(text, collapse = ""), "first: step 2", fixed = TRUE)
  expect_equal(r298_accumulator_of(x, 2001)$form, "catch_weighted")
  expect_equal(r298_accumulator_of(x, 2002)$form, "snapshot")
  # "auto" resolves to the snapshot without a message.
  expect_no_message(.opal_engine_inputs(r298_no_catch("default")),
                    class = "opal_setup_composition_snapshot")
})

test_that("R18: legacy preset, the accumulator of a step without catch stays empty", {
  skip_on_cran()
  cfg <- r298_no_catch("legacy")
  expect_no_message(r298_build(cfg), class = "opal_setup_composition_snapshot")
  x <- r298_inputs(cfg)
  a <- r298_accumulator_of(x, 2001)
  e <- r298_events(x, 1, "removal")
  expect_equal(a$form, "catch_weighted")
  expect_equal(c(a$open, a$close), c(e$event, e$event))
  a <- r298_accumulator_of(x, 2002)
  expect_equal(a$form, "catch_weighted")
  expect_true(is.na(a$open) && is.na(a$close))
  expect_equal(sum(x$events$kind == "snapshot"), 0L)
})

# Settlement and the deviation map ------------------------------------------------------------

test_that("R33, R34: settlement by spawning step and the identity deviation map", {
  skip_on_cran()
  cfg <- r298_config()
  dev <- which(cfg$parameters$parameter == "recruitment_deviation")
  adj <- which(cfg$parameters$parameter == "recruitment_bias_adjustment")
  cfg$parameters$init[dev[order(cfg$parameters$index[dev])]] <- c(0.1, 0.2, 0.3)
  cfg$parameters$init[adj[order(cfg$parameters$index[adj])]] <- c(0.4, 0.5, 0.6)
  x <- r298_inputs(cfg)
  s <- x$settlement
  s <- s[order(s$step), ]
  expect_equal(s$step, 1:3)
  expect_equal(x$events$kind[s$event], rep("settlement", 3))
  expect_equal(x$events$step[s$event], 1:3)          # delay 0
  expect_equal(x$events$ref[s$event], s$settlement)
  expect_equal(s$pool, c(1, 1, 1))
  expect_equal(s$partition_set, c(1, 1, 1))
  expect_equal(s$share, c(1, 1, 1))
  expect_equal(s$bias_adjustment, c(0.4, 0.5, 0.6))
  m <- x$deviation_map
  expect_equal(m$r0, c(0, 0, 0))
  expect_equal(m$entries$weight, c(1, 1, 1))
  expect_equal(sort(m$entries$row), 1:3)
  column <- m$entries$column[match(s$deviation, m$entries$row)]
  expect_equal(unname(x$parameters$rdev_y[column]), c(0.1, 0.2, 0.3))
})

# Row order (invariant 8) -----------------------------------------------------------------------

test_that("invariant 8: shuffled rows give the same events and records", {
  skip_on_cran()
  cfg <- r298_two_pulses(r298_index_config())
  y_cfg <- cfg
  reverse <- function(t) if (is.data.frame(t) && nrow(t) > 1L) t[rev(seq_len(nrow(t))), ] else t
  for (name in setdiff(names(y_cfg), c("data", "legacy", "calendar"))) {
    y_cfg[[name]] <- reverse(y_cfg[[name]])
  }
  for (name in c("catch", "indices", "compositions")) {
    y_cfg$data[[name]] <- reverse(y_cfg$data[[name]])
  }
  x <- r298_build(cfg)
  y <- r298_build(y_cfg)
  for (name in c("steps", "events", "removals", "versions", "accumulators",
                 "composition_records", "schemes", "index_obs", "comp_obs", "parameters",
                 "settlement", "deviation_map")) {
    expect_equal(y[[name]], x[[name]], ignore_attr = "row.names", label = name)
  }
  others <- setdiff(names(x$index_records), "row")
  expect_equal(y$index_records[others], x$index_records[others], ignore_attr = "row.names")
  key <- function(data, row) paste(data$index, data$year)[row]
  expect_equal(key(y_cfg$data$indices, y$index_records$row),
               key(cfg$data$indices, x$index_records$row))
})

# The two configurations of the handover review, small ------------------------------------------

test_that("#298 acceptance: a small swordfish-like model", {
  skip_on_cran()
  fleets <- c("early", "late", "f2", "f3", "survey")
  catch <- data.frame(fleet = c(rep("early", 2), rep("late", 3), rep("f2", 5), rep("f3", 5)),
                      year = c(2001:2002, 2003:2005, 2001:2005, 2001:2005),
                      value = 1:15, units = "t")
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = fleets, type = c(rep("fishery", 4), "survey"),
                        units = c(rep("t", 4), "numbers")),
    catch = catch,
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2005, value = 5:1,
                         sd_log = 0.2, units = "numbers")))
  cfg <- r298_config(data)
  cfg <- r298_quiet(form(cfg, "selectivity_length", "f2", "double_normal"))
  cfg <- r298_quiet(vary(cfg, "selectivity_length", "f3", by_mirror("f2")))
  cfg <- r298_quiet(form(cfg, "selectivity_age", "survey", "double_normal"))
  x <- r298_inputs(cfg)
  r <- r298_removals(x)
  expect_equal(nrow(r), 15L)
  expect_equal(r$fleet[r$step == 2], c("early", "f2", "f3"))
  expect_equal(r$fleet[r$step == 3], c("f2", "f3", "late"))
  expect_equal(sum(r$catch), sum(1:15))
  f2 <- r298_version(x, "selectivity_length", "f2")
  expect_equal(unique(r$selectivity[r$fleet %in% c("f2", "f3")]), f2)
  expect_equal(x$versions$form[f2], "double_normal")
  expect_equal(x$index_records$selectivity,
               rep(r298_version(x, "selectivity_age", "survey"), 5))
  expect_false(any(x$index_records$in_weight))
})

test_that("#298 acceptance: a small albacore-like model", {
  skip_on_cran()
  # Four model years from October, with catch in November and February of each.
  dates <- data.frame(year = c(rbind(2000:2003, 2001:2004)), month = rep(c(11L, 2L), 4))
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b", "c"), type = "fishery", units = "t"),
    catch = do.call(rbind, lapply(1:3, function(f) {
      data.frame(fleet = c("a", "b", "c")[f], dates, value = f * (1:8), units = "t")
    }))))
  cfg <- r298_config(data, year_start_month = 10L,
                     bio = r298_bio(n_age = 6, growth_variability = "sd", growth_cv = c(2, 3)))
  cfg <- r298_quiet(vary(cfg, "selectivity_length", "c", by_mirror("b")))
  row <- cfg$parameters[cfg$parameters$parameter == "growth_k", ]
  row <- row[rep(1L, 4), ]
  row$parameter <- "growth_k_multiplier"
  row$index <- 1:4
  row$init <- c(0.5, 0.6, 0.7, 0.8)
  row$prior <- "none"
  row$prior_par1 <- row$prior_par2 <- NA_real_
  cfg$parameters <- rbind(cfg$parameters, row)
  cfg <- r298_quiet(initial_state(cfg, "equilibrium", deviations = rep(0, 6)))
  shared <- cfg$parameters$parameter == "initial_deviation" & cfg$parameters$index >= 2L
  cfg$parameters$share[shared] <- "ages_2_plus"
  cfg$parameters$estimate[shared] <- TRUE
  x <- r298_inputs(cfg)
  r <- r298_removals(x)
  expect_equal(nrow(r), 12L)        # one pulse per fleet and model year
  # Model year y holds months 2y - 1 and 2y: 3, 7, 11, 15, times the fleet.
  expect_equal(r$catch[r$fleet == "b"], 2 * c(3, 7, 11, 15))
  expect_equal(x$steps$year, 2001:2004)
  expect_equal(r298_version(x, "selectivity_length", "b"), unique(r$selectivity[r$fleet == "c"]))
  values <- x$version_values
  k <- values[values$parameter == "log_k_mult", ]
  expect_equal(unname(x$parameters$log_k_mult[k$position[order(k$index)]]),
               log(c(0.5, 0.6, 0.7, 0.8)))
  a <- x$initial_ages[order(x$initial_ages$age_class), ]
  expect_equal(a$age_class, 1:6)
  levels <- as.character(x$map$init_rdev_a[a$deviation])
  expect_length(unique(levels[2:6]), 1L)
  expect_false(anyNA(levels[2:6]))
})

# As 0.2.0 --------------------------------------------------------------------------------------

test_that("#298 acceptance, as 0.2.0: the bundled models' catch, indices and samples", {
  skip_on_cran()
  for (model in c("opal_baseline", "opakapaka", "wcpo_bet", "io_yft")) {
    setup <- r298_quiet(opal_setup(setup_legacy_config(model)))
    x <- r298_quiet(.opal_engine_inputs(setup$config))
    data <- setup$inputs$data
    fleets <- as.character(setup$config$data$fleets$fleet)
    r <- r298_removals(x)
    # catch_obs_ysf is [step, season, fleet], with one season.
    got <- array(0, dim(data$catch_obs_ysf))
    got[cbind(r$step, 1L, match(r$fleet, fleets))] <- r$catch
    want <- data$catch_obs_ysf
    want[want < 0] <- 0
    want[seq_len(data$first_yr_catch - 1L), , ] <- 0
    expect_equal(as.vector(got), as.vector(want), tolerance = 1e-12, label = model)
    records <- x$index_records
    expect_equal(x$index_obs[records$obs],
                 log(setup$config$data$indices$value[records$row]), tolerance = 1e-12,
                 label = model)
    expect_equal(nrow(records), nrow(data$cpue_data), label = model)
    expect_equal(sort(x$composition_records$n),
                 sort(as.numeric(c(data$lf_n, data$wf_n))), tolerance = 1e-12, label = model)
    r298_expect_survival(x, nrow(x$steps))
  }
})

# Tails (#380) -------------------------------------------------------------------------------

# Length bins 10-20, ..., 40-50; min_size 20 and max_size 30 keep bins 2 and 3.
# add_to_comp is 0, so that observations are n times the proportions.
r298_tails <- function(tails, preset = "default", data = r298_data(), cap = NA_real_,
                       adjust = 1) {
  cfg <- r298_config(data, preset = preset)
  r <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$distribution[r] <- "multinomial"
  cfg$likelihood$min_size[r] <- 20
  cfg$likelihood$max_size[r] <- 30
  cfg$likelihood$tails[r] <- tails
  cfg$likelihood$add_to_comp[r] <- 0
  cfg$likelihood$n_cap[r] <- cap
  cfg$likelihood$var_adjust[r] <- adjust
  cfg$parameters <- cfg$parameters[cfg$parameters$quantity != "composition_dispersion", ]
  cfg
}

# Per sample, named "fleet year": n, observations, rebinning and the tails rule.
r298_samples <- function(x) {
  r <- x$composition_records
  one <- function(k) {
    s <- x$schemes[[r$scheme[k]]]
    list(n = r$n[k], obs = x$comp_obs[r$obs_start[k]:r$obs_end[k]],
         rebin = unname(as.matrix(s$rebin)), tails = s$tails)
  }
  out <- stats::setNames(lapply(seq_len(nrow(r)), one), paste(r$fleet, r$year))
  out[order(names(out))]
}

r298_expect_tails <- function(x, n, obs, rebin) {
  got <- r298_samples(x)
  expect_equal(names(got), names(n))
  for (name in names(got)) {
    expect_equal(got[[name]]$n, n[[name]], label = paste("n of", name))
    expect_equal(got[[name]]$obs, obs[[name]], label = paste("observations of", name))
    expect_equal(got[[name]]$rebin, rebin, label = paste("rebin of", name))
  }
  expect_length(x$comp_obs, sum(lengths(obs)))
  got[[1]]$tails
}

r298_pooled <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1))
r298_kept <- rbind(c(0, 1, 0, 0), c(0, 0, 1, 0))
r298_names <- c("longline 2001", "longline 2002", "longline 2003", "survey 2002", "survey 2003")
r298_named <- function(...) stats::setNames(list(...), r298_names)
# Fish outside pooled into the end bins: e.g. 10 + 20 and 30 + 40.
r298_pooled_obs <- r298_named(c(30, 70), c(50, 50), c(10, 90), c(50, 50), c(50, 50))

test_that("#380: accumulate puts fish outside the range in the end bins, n unchanged", {
  skip_on_cran()
  for (preset in c("default", "legacy")) {
    x <- r298_inputs(r298_tails("accumulate", preset))
    r298_expect_tails(x, r298_named(100, 100, 100, 100, 100), r298_pooled_obs, r298_pooled)
  }
})

test_that("#380: truncate drops fish outside the range and n is that of the fish inside", {
  skip_on_cran()
  x <- r298_inputs(r298_tails("truncate"))
  # Inside bins 2 and 3: 20 + 30, 50 + 25, 5 + 80, 25 + 25 and 40 + 40 of 100 fish.
  r298_expect_tails(
    x, r298_named(50, 75, 85, 50, 80),
    r298_named(c(20, 30), c(50, 25), c(5, 80), c(25, 25), c(40, 40)), r298_kept)
})

test_that("#380: the share inside is taken before n_cap and var_adjust", {
  skip_on_cran()
  x <- r298_inputs(r298_tails("truncate", cap = 60, adjust = 2))
  # min(n x share, 60) / 2: 50, 75, 85, 50 and 80 give 25, 30, 30, 25 and 30.
  r298_expect_tails(
    x, r298_named(25, 30, 30, 25, 30),
    r298_named(25 * c(20, 30) / 50, 30 * c(50, 25) / 75, 30 * c(5, 80) / 85,
               25 * c(25, 25) / 50, 30 * c(40, 40) / 80), r298_kept)
})

test_that("#380: the legacy preset keeps 0.2.0's truncate and says so", {
  skip_on_cran()
  cfg <- r298_tails("truncate", "legacy")
  x <- r298_inputs(cfg)
  # Observed fish pooled, predicted ones dropped.
  r298_expect_tails(x, r298_named(100, 100, 100, 100, 100), r298_pooled_obs, r298_kept)
  text <- r298_quiet(opal_setup(cfg))$messages$text
  expect_true(any(grepl("truncate", text, fixed = TRUE)))
  text <- r298_quiet(opal_setup(r298_tails("accumulate", "legacy")))$messages$text
  expect_false(any(grepl("truncate", text, fixed = TRUE)))
})

test_that("#380: schemes$tails has a value for each of the three rules", {
  skip_on_cran()
  rule <- function(tails, preset) {
    x <- r298_inputs(r298_tails(tails, preset))
    unique(vapply(r298_samples(x), function(s) s$tails, ""))
  }
  three <- c(rule("accumulate", "default"), rule("truncate", "default"),
             rule("truncate", "legacy"))
  expect_length(three, 3L)
  expect_length(unique(three), 3L)
  expect_equal(rule("accumulate", "legacy"), three[1])
})

test_that("#380: with no fish outside, the three rules give the same observations and n", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = rbind(r298_bins("longline", 2001, c(0, 40, 60, 0)),
                         r298_bins("longline", 2002, c(0, 70, 30, 0)))))
  for (case in list(c("accumulate", "default"), c("truncate", "default"),
                    c("truncate", "legacy"))) {
    got <- r298_samples(r298_inputs(r298_tails(case[1], case[2], data = data)))
    label <- paste(case, collapse = ", ")
    expect_equal(unname(lapply(got, `[[`, "n")), list(100, 100), label = label)
    expect_equal(unname(lapply(got, `[[`, "obs")), list(c(40, 60), c(70, 30)), label = label)
  }
})

test_that("#380: under truncate a sample with no fish inside has no record", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = rbind(r298_bins("longline", 2001, c(10, 20, 30, 40)),
                         r298_bins("longline", 2002, c(50, 0, 0, 50)))))
  x <- r298_inputs(r298_tails("truncate", data = data))
  expect_equal(x$composition_records$year, 2001)
  expect_length(x$comp_obs, 2L)
  x <- r298_inputs(r298_tails("accumulate", data = data))
  expect_equal(sort(x$composition_records$year), c(2001, 2002))
})

test_that("#380: setup's 0.2.0 inputs are unchanged by the new rule", {
  skip_on_cran()
  setup <- r298_quiet(opal_setup(r298_tails("truncate")))
  # In fleet order, longline then survey: fish outside still pooled, n still 100.
  expect_equal(as.numeric(setup$inputs$data$lf_obs_flat),
               as.numeric(unlist(r298_pooled_obs)))
  expect_equal(as.numeric(setup$inputs$data$lf_n), rep(100, 5))
})

# Part 2 brief, items 2 to 4 -----------------------------------------------------------------

test_that("brief item 2: missing catch timing stops setup also when inputs is NULL", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")))
  # Everything at age and no length grid, so that the 0.2.0 adapter does not run.
  bio <- r298_bio(length_weight = NULL, weight = 1:5, fecundity = 1:5)
  cfg <- r298_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio))
  cfg <- r298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  expect_null(r298_quiet(opal_setup(cfg))$inputs)
  cfg$timing <- cfg$timing[cfg$timing$process != "catch", ]
  r298_expect_error(opal_setup(cfg), "setup_timing_missing", "longline")
})

test_that("design section 12: weight compositions need no weight grid settings", {
  skip_on_cran()
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = r298_bins("longline", 2001, c(5, 5), type = "weight", edges = c(0, 0.5, 1))))
  cfg <- r298_config(data, preset = "default")
  expect_false(any(grepl("^weight_bin_", cfg$settings$setting)))
  expect_message(setup <- suppressWarnings(opal_setup(cfg)),
                 class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  x <- r298_quiet(.opal_engine_inputs(setup$config))
  expect_equal(x$composition_records$type, "weight")
  expect_equal(x$schemes[[x$composition_records$scheme]]$edges, c(0, 0.5, 1))
})

# October model years with annual catch, index and composition rows, or the same
# written from January: every date three months later. An annual index or
# composition row keeps its year; an annual catch row becomes its twelve months.
r298_october_annual <- function(shift) {
  catch <- data.frame(fleet = "a", year = 2001:2002, month = NA_integer_, value = c(48, 96),
                      units = "t")
  if (shift) {
    catch <- data.frame(fleet = "a", year = rep(c(2001, 2002, 2002, 2003), c(9, 3, 9, 3)),
                        month = rep(c(4:12, 1:3), 2), value = rep(c(4, 8), each = 12),
                        units = "t")
  }
  data <- r298_quiet(opal_data(
    fleets = data.frame(fleet = c("a", "b"), type = c("fishery", "survey"),
                        units = c("t", "numbers")),
    catch = catch,
    indices = data.frame(index = "srv", fleet = "b", year = 2001:2002, value = c(2, 1),
                         sd_log = 0.2, units = "numbers"),
    compositions = rbind(r298_bins("a", 2001, c(1, 2, 3, 4)),
                         r298_bins("a", 2002, c(4, 3, 2, 1)))))
  r298_config(data, year_start_month = if (shift) 1L else 10L)
}

test_that("brief item 4: October with annual rows equals January with shifted dates", {
  skip_on_cran()
  oct <- r298_quiet(opal_setup(r298_october_annual(FALSE)))
  jan <- r298_quiet(opal_setup(r298_october_annual(TRUE)))
  # 48 t: 36 in model year 2001 and 12 in 2002; 96 t: 72 in 2002 and 24 in 2003.
  x <- r298_quiet(.opal_engine_inputs(oct$config))
  y <- r298_quiet(.opal_engine_inputs(jan$config))
  expect_equal(x$removals$catch, c(36, 84, 24))
  expect_equal(x$events, y$events)
  expect_equal(x$removals, y$removals)
  expect_equal(x$index_obs, y$index_obs)
  expect_equal(x$comp_obs, y$comp_obs)
  keep <- setdiff(names(jan$inputs$data), "cpue_data")
  expect_equal(oct$inputs$data[keep], jan$inputs$data[keep])
  columns <- c("ts", "fishery", "value", "se")
  expect_equal(oct$inputs$data$cpue_data[columns], jan$inputs$data$cpue_data[columns])
  a <- r298_quiet(opal_rtmb(opal_obj(oct)))
  b <- r298_quiet(opal_rtmb(opal_obj(jan)))
  expect_equal(a$fn(a$par), b$fn(a$par))
  expect_equal(a$gr(a$par), b$gr(a$par))
})
