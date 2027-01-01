# Hand-worked tests of the tables of the new engine's state inputs (#298 part 1;
# Gemini review, findings 1-11). Every expected value is a literal, or arithmetic
# written here from dev/ENGINE-SPEC.md (section 3) and dev/CONFIG-SPEC.md
# (sections 5.12, 5.12a, 5.14). No opal helper makes an expected value.

t298_quiet <- function(x) suppressMessages(suppressWarnings(x))

t298_bins <- function(fleet, year, count, month = NA_integer_, type = "length") {
  data.frame(fleet = fleet, type = type, year = year, month = month,
             bin_lower = c(10, 20, 30, 40), bin_upper = c(20, 30, 40, 50), count = count)
}

# Three model years; fisheries longline and seine (t), survey (numbers).
t298_data <- function() {
  t298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine", "survey"),
                        type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", "numbers")),
    catch = data.frame(fleet = rep(c("longline", "seine"), each = 3), year = rep(2001:2003, 2),
                       value = c(10, 20, 30, 5, 6, 7), units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = c(1, 2, 4),
                         sd_log = 0.2, units = "numbers"),
    compositions = rbind(t298_bins("survey", 2001, c(20, 30, 50, 0)),
                         t298_bins("longline", 2001, c(10, 20, 30, 40)))))
}

t298_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(L1 = 12, L2 = 30, k = 0.3, A1 = 1, A2 = 5),
    growth_cv = c(0.1, 0.2), maturity = c(0.1, 0.3, 0.5, 0.7, 0.9)[seq_len(n_age)],
    fecundity = c(1, 2, 3, 4, 5)[seq_len(n_age)],
    length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = n_age),
    list(...), keep.null = TRUE)
  do.call(biology, args)
}

# Length grid 10-50 by 10: mids 15, 25, 35, 45, mean 30, SD sqrt(500 / 3).
t298_config <- function(data = t298_data(), bio = t298_bio(), dt = 1, preset = "legacy",
                        grid = c(start = 10, width = 10, count = 4), ...) {
  t298_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                         biology = bio, length_bins = grid, ...))
}

# Through setup, and below it (for what setup rejects today).
t298_inputs <- function(cfg) {
  setup <- t298_quiet(opal_setup(cfg))
  t298_quiet(.opal_engine_inputs(setup$config))
}
t298_build <- function(cfg) t298_quiet(.opal_engine_inputs(cfg))

t298_set <- function(cfg, parameter, column, value, rows = NULL) {
  i <- which(cfg$parameters$parameter == parameter)
  if (!is.null(rows)) i <- i[rows]
  stopifnot(length(i) > 0L)
  cfg$parameters[[column]][i] <- value
  cfg
}

# A selectivity row of a fleet, without its prior.
t298_sel <- function(cfg, fleet, index, column, value) {
  i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version %in% fleet &
               cfg$parameters$index == index)
  stopifnot(length(i) == 1L)
  cfg$parameters[[column]][i] <- value
  cfg
}

t298_setting <- function(cfg, name, value) {
  i <- which(cfg$settings$setting == name)
  stopifnot(length(i) == 1L)
  cfg$settings$value[[i]] <- value
  cfg
}

t298_version <- function(x, quantity, name) {
  v <- x$versions$version[x$versions$quantity == quantity & x$versions$name == name]
  stopifnot(length(v) == 1L)
  v
}

# The rows of version_values of one parameter of one version, in `index` order.
t298_where <- function(x, version, parameter) {
  r <- x$version_values[x$version_values$version == version &
                          x$version_values$parameter == parameter, ]
  r[order(r$index), ]
}
t298_values <- function(x, quantity, name, parameter) {
  r <- t298_where(x, t298_version(x, quantity, name), parameter)
  stopifnot(nrow(r) > 0L)
  from <- if (parameter %in% names(x$parameters)) x$parameters else x$constants
  unname(from[[parameter]][r$position])
}

# The map level of each element: NA when fixed; its own level without a map.
t298_levels <- function(x, parameter) {
  m <- x$map[[parameter]]
  if (is.null(m)) return(paste0("free", seq_along(x$parameters[[parameter]])))
  as.character(m)
}

t298_at <- function(x, quantity, target, step) {
  i <- x$version_index
  keep <- i$quantity == quantity & i$partition == 1L & i$from_step <= step &
    (if (is.na(target)) is.na(i$target) else i$target %in% target)
  i <- i[keep, ]
  i$version[which.max(i$from_step)]
}

t298_expect_table <- function(table, types) {
  expect_s3_class(table, "data.frame")
  expect_equal(unname(vapply(table[names(types)], length, 1L)),
               rep(nrow(table), length(types)))
  expect_equal(vapply(table[names(types)], typeof, ""), types)
}

t298_error <- function(expr, class, ...) {
  e <- tryCatch(t298_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
  text <- if (inherits(e, "condition")) conditionMessage(e) else ""
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
}

# steps, length_bins -------------------------------------------------------------

test_that("steps: annual model, every column", {
  skip_on_cran()
  s <- t298_inputs(t298_config())$steps
  expect_equal(s$step, 1:3)
  expect_equal(s$year, 2001:2003)
  expect_equal(s$step_in_year, c(1, 1, 1))
  expect_equal(s$t_start, c(2001, 2002, 2003))
  expect_equal(s$dt, c(1, 1, 1))
})

test_that("steps: quarters of model years that start in July, every column", {
  skip_on_cran()
  # Catch each month from July 2000 to June 2002: model years 2001 and 2002.
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = rep(c(2000, 2001, 2001, 2002), each = 6),
                       month = c(7:12, 1:6, 7:12, 1:6), value = 1, units = "t")))
  s <- t298_inputs(t298_config(data, dt = 0.25, year_start_month = 7L,
                               first_year = 2001, last_year = 2002))$steps
  expect_equal(s$step, 1:8)
  expect_equal(s$year, rep(c(2001, 2002), each = 4))
  expect_equal(s$step_in_year, rep(1:4, 2))
  # Model year 2001 starts in July 2000.
  expect_equal(s$t_start, 2000.5 + (0:7) / 4)
  expect_equal(s$dt, rep(0.25, 8))
})

test_that("length_bins: every column, on two grids, and NULL without one", {
  skip_on_cran()
  b <- t298_inputs(t298_config())$length_bins
  expect_equal(b$bin, 1:4)
  expect_equal(b$lower, c(10, 20, 30, 40))
  expect_equal(b$upper, c(20, 30, 40, 50))
  expect_equal(b$mid, c(15, 25, 35, 45))
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")))
  b <- t298_inputs(t298_config(data, grid = c(start = 5, width = 2.5, count = 3)))$length_bins
  expect_equal(b$lower, c(5, 7.5, 10))
  expect_equal(b$upper, c(7.5, 10, 12.5))
  expect_equal(b$mid, c(6.25, 8.75, 11.25))
  cfg <- t298_config(data, bio = t298_bio(length_weight = NULL, weight = 1:5))
  cfg <- t298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  expect_null(t298_inputs(cfg)$length_bins)
})

# versions, version_index, biology -------------------------------------------------

test_that("versions: every row, sorted by quantity and name, with form and basis", {
  skip_on_cran()
  v <- t298_inputs(t298_config())$versions
  expected <- rbind(
    c("catchability", "srv", "estimated", NA),
    c("fecundity", "base", "vector", "age"),
    c("growth", "base", "von_bertalanffy", NA),
    c("growth_variability", "base", "cv", NA),
    c("length_weight", "base", "power", NA),
    c("maturity", "base", "vector", "age"),
    c("natural_mortality", "base", "vector", "age"),
    c("selectivity_age", "longline", "none", NA),
    c("selectivity_age", "seine", "none", NA),
    c("selectivity_age", "survey", "none", NA),
    c("selectivity_length", "longline", "logistic", NA),
    c("selectivity_length", "seine", "logistic", NA),
    c("selectivity_length", "survey", "logistic", NA),
    c("sex_ratio", "base", "vector", "age"),
    c("stock_recruit", "stock", "beverton_holt", NA))
  expect_equal(v$version, 1:15)
  expect_equal(v$quantity, expected[, 1])
  expect_equal(v$name, expected[, 2])
  expect_equal(v$form, expected[, 3])
  # A vector given per age class is at age.
  expect_equal(v$basis, expected[, 4])
})

test_that("version_index: the version of each target and step, with blocks and a mirror", {
  skip_on_cran()
  cfg <- t298_config()
  cfg <- t298_quiet(vary(cfg, "selectivity_length", "seine", by_blocks(2002)))
  cfg <- t298_quiet(vary(cfg, "selectivity_length", "survey", by_mirror("longline")))
  # Setup stops several versions over time until stage 4; the tables hold them.
  x <- t298_build(cfg)
  i <- x$version_index
  t298_expect_table(i, c(quantity = "character", target = "character", partition = "integer",
                         from_step = "integer", version = "integer"))
  expect_equal(unique(i$partition), 1L)
  version <- function(name) t298_version(x, "selectivity_length", name)
  at <- function(target) {
    vapply(1:3, function(s) t298_at(x, "selectivity_length", target, s), 1L)
  }
  expect_equal(at("longline"), rep(version("longline"), 3))
  expect_equal(at("survey"), rep(version("longline"), 3))
  expect_equal(at("seine"), c(version("seine_2001"), version("seine_2002"),
                              version("seine_2002")))
  expect_false("survey" %in% x$versions$name[x$versions$quantity == "selectivity_length"])
  expect_equal(t298_at(x, "natural_mortality", NA, 3), t298_version(x, "natural_mortality", "base"))
  expect_equal(t298_at(x, "catchability", "srv", 3), t298_version(x, "catchability", "srv"))
})

test_that("biology: one row naming every version", {
  skip_on_cran()
  x <- t298_inputs(t298_config())
  b <- x$biology
  expect_equal(b$biology, 1L)
  expect_equal(b$fraction, 0)
  expect_equal(b$partition_set, 1L)
  for (q in c("growth", "growth_variability", "natural_mortality", "maturity", "fecundity",
              "sex_ratio", "length_weight")) {
    expect_equal(b[[q]], t298_version(x, q, "base"), label = q)
  }
  expect_equal(c(b$weight, b$spawning_potential), c(NA_integer_, NA_integer_))
})

# partitions ---------------------------------------------------------------------

t298_areas <- function() {
  cfg <- t298_quiet(partition(t298_config(), areas = c("a", "b", "c")))
  t298_quiet(vary(cfg, "natural_mortality", by = by_partitions("a")))
}

test_that("partitions and partition_sets: one partition, and three areas", {
  skip_on_cran()
  x <- t298_inputs(t298_config())
  p <- x$partitions
  expect_equal(p$partition, 1L)
  expect_equal(p$name, "all")
  expect_equal(c(p$sex, p$area, p$morph, p$natal_origin), rep(NA_character_, 4))
  expect_equal(x$partition_sets, list(all = 1L))
  x <- t298_build(t298_quiet(partition(t298_config(), areas = c("c", "a", "b"))))
  p <- x$partitions
  expect_equal(p$partition, 1:3)
  expect_equal(p$name, c("a", "b", "c"))
  expect_equal(p$area, c("a", "b", "c"))
  expect_equal(p$sex, rep(NA_character_, 3))
  expect_equal(x$partition_sets[c("all", "a", "b", "c")],
               list(all = 1:3, a = 1L, b = 2L, c = 3L))
})

test_that("finding 3: biology names a set of partitions that is no configured group", {
  skip_on_cran()
  x <- t298_build(t298_areas())
  b <- x$biology
  expect_equal(nrow(b), 2L)
  sets <- x$partition_sets[b$partition_set]
  expect_setequal(unname(lapply(sets, sort)), list(1L, 2:3))
  one <- b$natural_mortality[vapply(sets, function(s) identical(sort(s), 1L), TRUE)]
  rest <- b$natural_mortality[vapply(sets, function(s) identical(sort(s), 2:3), TRUE)]
  expect_equal(one, t298_version(x, "natural_mortality", "base_a"))
  expect_equal(rest, t298_version(x, "natural_mortality", "base"))
})

test_that("finding 6: shuffled partition rows give the same tables", {
  skip_on_cran()
  cfg <- t298_quiet(partition(t298_config(), areas = c("a", "b", "c")))
  shuffled <- cfg
  shuffled$partitions <- cfg$partitions[c(3, 1, 2), ]
  shuffled$partition_groups <- cfg$partition_groups[rev(seq_len(nrow(cfg$partition_groups))), ]
  x <- t298_build(cfg)
  y <- t298_build(shuffled)
  expect_equal(y$partitions$name, c("a", "b", "c"))
  expect_equal(y$partitions, x$partitions)
  expect_equal(y$partition_sets, x$partition_sets)
})

# parameters, constants, version_values -----------------------------------------------

t298_values_config <- function() {
  cfg <- t298_config()
  set <- function(cfg, parameter, value) t298_set(cfg, parameter, "init", value)
  cfg <- set(cfg, "B0", 500)
  cfg <- set(cfg, "steepness", 0.75)
  cfg <- set(cfg, "sigma_r", 0.4)
  cfg <- set(cfg, "catchability", 2)
  cfg <- set(cfg, "index_creep", 0.01)
  cfg <- set(cfg, "index_extra_sd", 0.1)
  cfg <- set(cfg, "index_hyperstability", 1.5)
  cfg <- t298_set(cfg, "recruitment_deviation", "init", c(0.02, 0.05, -0.1))
  t298_sel(cfg, "seine", 1, "init", 35) |> t298_sel("seine", 2, "init", 8)
}

test_that("parameters: every value on the estimation scale", {
  skip_on_cran()
  x <- t298_inputs(t298_values_config())
  value <- function(quantity, name, parameter) t298_values(x, quantity, name, parameter)
  expect_equal(value("stock_recruit", "stock", "log_B0"), log(500))
  expect_equal(value("stock_recruit", "stock", "log_h"), log(0.75))
  expect_equal(value("stock_recruit", "stock", "log_sigma_r"), log(0.4))
  expect_equal(value("catchability", "srv", "log_cpue_q"), log(2))
  expect_equal(unname(x$parameters$cpue_creep), 0.01)
  expect_equal(unname(x$parameters$log_cpue_tau), log(0.1))
  expect_equal(unname(x$parameters$log_cpue_omega), log(1.5))
  expect_equal(value("growth", "base", "log_L1"), log(12))
  expect_equal(value("growth", "base", "log_L2"), log(30))
  expect_equal(value("growth", "base", "log_k"), log(0.3))
  expect_equal(value("growth_variability", "base", "log_CV1"), log(0.1))
  expect_equal(value("growth_variability", "base", "log_CV2"), log(0.2))
  expect_equal(unname(x$parameters$rdev_est), c(0.02, 0.05, -0.1))
  # Logistic on mids of mean 30 and SD s: (l50 - 30) / s and log(width / s).
  s <- sqrt(500 / 3)
  expect_equal(value("selectivity_length", "seine", "par_sel")[1:2], c(5 / s, log(8 / s)))
  expect_length(x$parameters$par_sel, 18L)
})

test_that("constants and version_values: each value where version_values says", {
  skip_on_cran()
  x <- t298_inputs(t298_config())
  expect_equal(t298_values(x, "natural_mortality", "base", "M"), rep(0.2, 5))
  expect_equal(t298_values(x, "maturity", "base", "maturity"), c(0.1, 0.3, 0.5, 0.7, 0.9))
  expect_equal(t298_values(x, "fecundity", "base", "fecundity"), c(1, 2, 3, 4, 5))
  expect_equal(t298_values(x, "sex_ratio", "base", "sex_ratio"), rep(1, 5))
  expect_equal(t298_values(x, "length_weight", "base", "lw_a"), 1e-5)
  expect_equal(t298_values(x, "length_weight", "base", "lw_b"), 3)
  expect_equal(t298_values(x, "growth", "base", "A1"), 1)
  expect_equal(t298_values(x, "growth", "base", "A2"), 5)
  where <- function(quantity, parameter, name = "base") {
    t298_where(x, t298_version(x, quantity, name), parameter)$index
  }
  expect_equal(where("natural_mortality", "M"), 1:5)
  expect_equal(where("maturity", "maturity"), 1:5)
  expect_equal(where("selectivity_length", "par_sel", "seine"), 1:6)
  t298_expect_table(x$version_values, c(version = "integer", index = "integer",
                                        parameter = "character", position = "integer"))
  expect_true(all(c("M", "A1", "A2", "maturity", "lw_a") %in% names(x$constants)))
  expect_false(any(c("M", "A1", "A2", "maturity", "lw_a") %in% names(x$parameters)))
})

test_that("quarterly steps: rates per step and ages in steps", {
  skip_on_cran()
  cfg <- t298_config(dt = 0.25)
  cfg <- t298_set(cfg, "natural_mortality", "init", 0.4)
  cfg <- t298_set(cfg, "growth_k", "init", 0.3)
  cfg <- t298_set(cfg, "growth_ref_age_1", "init", 0.25)
  cfg <- t298_set(cfg, "growth_ref_age_2", "init", 1.25)
  x <- t298_inputs(cfg)
  value <- function(quantity, parameter) t298_values(x, quantity, "base", parameter)
  expect_equal(value("natural_mortality", "M"), rep(0.4 * 0.25, 5))
  expect_equal(value("growth", "log_k"), log(0.3 * 0.25))
  expect_equal(c(value("growth", "A1"), value("growth", "A2")), c(1, 5))
})

test_that("weight at age and spawning potential: their versions, biology and constants", {
  skip_on_cran()
  bio <- t298_bio(weight = c(2, 3, 5, 7, 11), spawning_potential = c(0, 1, 2, 3, 4),
                  maturity = NULL, fecundity = NULL)
  x <- t298_inputs(t298_config(bio = bio))
  expect_equal(x$biology$weight, t298_version(x, "weight", "base"))
  expect_equal(x$biology$spawning_potential, t298_version(x, "spawning_potential", "base"))
  # biology() writes maturity and fecundity of 1 at every age beside a spawning potential.
  expect_equal(x$biology$maturity, t298_version(x, "maturity", "base"))
  expect_equal(x$biology$fecundity, t298_version(x, "fecundity", "base"))
  expect_equal(t298_values(x, "maturity", "base", "maturity"), rep(1, 5))
  expect_equal(t298_values(x, "fecundity", "base", "fecundity"), rep(1, 5))
  expect_equal(t298_values(x, "weight", "base", "weight"), c(2, 3, 5, 7, 11))
  expect_equal(t298_values(x, "spawning_potential", "base", "spawning_potential"),
               c(0, 1, 2, 3, 4))
})

test_that("parameters and bounds: selectivity bounds and the composition dispersion", {
  skip_on_cran()
  cfg <- t298_config(preset = "default")
  cfg <- t298_set(cfg, "length_comp_theta", "init", c(2, 4))
  cfg <- t298_sel(cfg, "seine", 1, "init", 30)
  cfg <- t298_sel(cfg, "seine", 1, "lower", 20) |> t298_sel("seine", 1, "upper", 45)
  cfg <- t298_sel(cfg, "seine", 2, "init", 8)
  cfg <- t298_sel(cfg, "seine", 2, "lower", 2) |> t298_sel("seine", 2, "upper", 20)
  x <- t298_inputs(cfg)
  # One row per fleet with compositions: longline, survey.
  expect_equal(sort(unname(x$parameters$log_lf_tau)), log(c(2, 4)))
  s <- sqrt(500 / 3)
  at <- t298_where(x, t298_version(x, "selectivity_length", "seine"), "par_sel")$position[1:2]
  b <- x$bounds[x$bounds$parameter == "par_sel", ]
  b <- b[match(at, b$position), ]
  expect_equal(b$lower, c((20 - 30) / s, log(2 / s)))
  expect_equal(b$upper, c((45 - 30) / s, log(20 / s)))
})

# map, random, bounds, phases, priors ---------------------------------------------

test_that("map: fixed, shared within a version and shared across versions", {
  skip_on_cran()
  cfg <- t298_config()
  cfg <- t298_set(cfg, "recruitment_deviation", "share", "dev", rows = c(1L, 3L))
  cfg <- t298_sel(cfg, "longline", 1, "share", "l50") |> t298_sel("survey", 1, "share", "l50")
  x <- t298_inputs(cfg)
  expect_true(is.na(t298_levels(x, "log_h")))         # estimate = FALSE
  expect_false(is.na(t298_levels(x, "log_B0")))       # estimated
  r <- t298_levels(x, "rdev_est")
  expect_false(anyNA(r))
  expect_equal(r[1], r[3])
  expect_false(r[1] == r[2])
  sel <- t298_levels(x, "par_sel")
  position <- function(fleet, index) {
    t298_where(x, t298_version(x, "selectivity_length", fleet), "par_sel")$position[index]
  }
  expect_equal(sel[position("longline", 1)], sel[position("survey", 1)])
  expect_false(sel[position("longline", 1)] == sel[position("seine", 1)])
  expect_false(sel[position("longline", 2)] == sel[position("survey", 2)])
  expect_true(all(is.na(sel[c(position("longline", 3), position("seine", 6))])))
})

test_that("map and parameters: a mirrored fleet has no elements of its own", {
  skip_on_cran()
  cfg <- t298_quiet(vary(t298_config(), "selectivity_length", "seine", by_mirror("longline")))
  x <- t298_inputs(cfg)
  # Two versions of six slots, of which two are estimated in each.
  expect_length(x$parameters$par_sel, 12L)
  expect_equal(sum(!is.na(t298_levels(x, "par_sel"))), 4L)
  expect_equal(t298_at(x, "selectivity_length", "seine", 1),
               t298_version(x, "selectivity_length", "longline"))
})

test_that("random and bounds: random elements are listed and keep their bounds", {
  skip_on_cran()
  cfg <- t298_config()
  expect_length(t298_inputs(cfg)$random, 0L)
  cfg <- t298_set(cfg, "recruitment_deviation", "random", TRUE)
  cfg <- t298_set(cfg, "B0", "init", 500)
  cfg <- t298_set(cfg, "B0", "lower", 100)
  cfg <- t298_set(cfg, "B0", "upper", 1000)
  x <- t298_inputs(cfg)
  expect_equal(x$random, "rdev_est")
  b <- x$bounds
  t298_expect_table(b, c(parameter = "character", position = "integer", lower = "double",
                         upper = "double"))
  r <- b[b$parameter == "rdev_est", ]
  expect_equal(sort(r$position), 1:3)
  expect_equal(c(r$lower, r$upper), rep(c(-5, 5), each = 3))
  k <- b[b$parameter == "log_B0", ]
  expect_equal(c(k$position, k$lower, k$upper), c(1, log(100), log(1000)))
  expect_equal(nrow(b), sum(lengths(x$parameters)))
})

test_that("random: a share label ties random elements too", {
  skip_on_cran()
  cfg <- t298_set(t298_config(), "recruitment_deviation", "random", TRUE)
  cfg <- t298_set(cfg, "recruitment_deviation", "share", "dev", rows = c(1L, 3L))
  x <- t298_inputs(cfg)
  expect_equal(x$random, "rdev_est")
  level <- t298_levels(x, "rdev_est")
  expect_false(anyNA(level))
  expect_equal(level[1], level[3])
  expect_false(level[1] == level[2])
})

test_that("parameters: elements by fleet name, whatever the order of the rows", {
  skip_on_cran()
  cfg <- t298_config(preset = "default")
  theta <- cfg$parameters$parameter == "length_comp_theta"
  cfg$parameters$init[theta & cfg$parameters$target %in% "longline"] <- 2
  cfg$parameters$init[theta & cfg$parameters$target %in% "survey"] <- 4
  expect_equal(unname(t298_inputs(cfg)$parameters$log_lf_tau), log(c(2, 4)))
  cfg$parameters <- cfg$parameters[rev(seq_len(nrow(cfg$parameters))), ]
  expect_equal(unname(t298_inputs(cfg)$parameters$log_lf_tau), log(c(2, 4)))
})

test_that("phases: none, the parameter column, the table, and only fixed rows", {
  skip_on_cran()
  expect_null(t298_inputs(t298_config())$phases)
  cfg <- t298_set(t298_config(), "B0", "phase", 2L)
  x <- t298_inputs(cfg)
  expect_equal(as.integer(x$phases$log_B0), 2L)
  cfg <- t298_config()
  cfg$phases <- data.frame(phase = 1:2, quantity = "stock_recruit", parameter = "B0",
                           version = "stock", target = NA_character_, group = "all",
                           index = 1L, free = c(FALSE, TRUE))
  x <- t298_inputs(cfg)
  # As 0.2.0's explicit form: per phase, which elements are free.
  expect_equal(x$phases, list(list(log_B0 = FALSE), list(log_B0 = TRUE)))
})

test_that("finding 8: a phase on fixed rows only gives phases NULL", {
  skip_on_cran()
  cfg <- t298_set(t298_config(), "steepness", "phase", 2L)
  expect_null(t298_inputs(cfg)$phases)
})

test_that("priors: one row per element, on the estimation scale, also on selectivity", {
  skip_on_cran()
  cfg <- t298_values_config()
  prior <- function(cfg, i, family, par1, par2, lambda = 1) {
    cfg$parameters$prior[i] <- family
    cfg$parameters$prior_par1[i] <- par1
    cfg$parameters$prior_par2[i] <- par2
    cfg$parameters$prior_lambda[i] <- lambda
    cfg
  }
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  p <- cfg$parameters
  row <- function(parameter, version = NULL, index = 1) {
    which(p$parameter == parameter & (is.null(version) | p$version %in% version) &
            p$index == index)
  }
  cfg <- prior(cfg, row("B0"), "lognormal", 400, 0.5, 2)
  cfg <- prior(cfg, row("selectivity", "seine", 1), "normal", 25, 4)
  cfg <- prior(cfg, row("selectivity", "seine", 2), "lognormal", 10, 0.3)
  x <- t298_inputs(cfg)
  t298_expect_table(x$priors, c(parameter = "character", position = "integer",
                                distribution = "character", par1 = "double", par2 = "double",
                                lambda = "double", use = "logical"))
  expect_equal(nrow(x$priors), 3L)
  one <- function(parameter, position) {
    r <- x$priors[x$priors$parameter == parameter & x$priors$position == position, ]
    expect_equal(c(nrow(r), r$use), c(1, 1))
    expect_equal(r$distribution, "normal")
    c(r$par1, r$par2, r$lambda)
  }
  expect_equal(one("log_B0", 1L), c(log(400), 0.5, 2))
  s <- sqrt(500 / 3)
  at <- t298_where(x, t298_version(x, "selectivity_length", "seine"), "par_sel")$position
  # A location: centre and SD in cm. A width: median in cm, SD of the log.
  expect_equal(one("par_sel", at[1]), c((25 - 30) / s, 4 / s, 1))
  expect_equal(one("par_sel", at[2]), c(log(10 / s), 0.3, 1))
})

# initial state -------------------------------------------------------------------

t298_initial_config <- function() {
  cfg <- t298_config(dt = 0.25)
  cfg <- t298_quiet(initial_state(cfg, initial_f = c(longline = 0.2, seine = 0.1),
                                  deviations = c(0.1, -0.2, 0.3, 0, 0.05)))
  t298_set(cfg, "initial_bias_adjustment", "init", c(0.1, 0.2, 0.3, 0.4, 0.5))
}

test_that("initial_removals: fleet, position of its F and selectivity at step 1", {
  skip_on_cran()
  x <- t298_inputs(t298_initial_config())
  r <- x$initial_removals
  t298_expect_table(r, c(fleet = "character", initial_f = "integer", selectivity = "integer"))
  # The survey has no initial F. Under the legacy preset it gets the 1e-8 of 0.2.0 (#299).
  expect_equal(r$fleet, c("longline", "seine", "survey"))
  expect_equal(r$source, c("parameters", "parameters", "constants"))
  expect_equal(x$constants$log_init_F_f[r$initial_f[3]], log(1e-8))
  r <- r[match(c("longline", "seine"), r$fleet), ]
  # log of the annual F times dt.
  expect_equal(unname(x$parameters$log_init_F_f[r$initial_f]), log(c(0.2, 0.1) * 0.25))
  expect_equal(engine_selectivity_version(x, r$selectivity),
               c(t298_version(x, "selectivity_length", "longline"),
                 t298_version(x, "selectivity_length", "seine")))
})

test_that("initial_ages: age class, position of its deviation and bias adjustment", {
  skip_on_cran()
  x <- t298_inputs(t298_initial_config())
  a <- x$initial_ages
  t298_expect_table(a, c(age_class = "integer", deviation = "integer",
                         bias_adjustment = "double"))
  a <- a[order(a$age_class), ]
  expect_equal(a$age_class, 1:5)
  expect_equal(unname(x$parameters$init_rdev_a[a$deviation]), c(0.1, -0.2, 0.3, 0, 0.05))
  expect_equal(a$bias_adjustment, c(0.1, 0.2, 0.3, 0.4, 0.5))
})

test_that("findings 1 and 11: without initial rows both tables are empty, with their types", {
  skip_on_cran()
  x <- t298_inputs(t298_config())
  t298_expect_table(x$initial_removals,
                    c(fleet = "character", initial_f = "integer", selectivity = "integer"))
  # Under the legacy preset every fleet has the 1e-8 of 0.2.0, a constant (#299).
  expect_equal(x$initial_removals$source, rep("constants", 3L))
  expect_equal(nrow(t298_inputs(t298_config(preset = "default"))$initial_removals), 0L)
  t298_expect_table(x$initial_ages,
                    c(age_class = "integer", deviation = "integer", bias_adjustment = "double"))
  expect_equal(nrow(x$initial_ages), 0L)
})

# options ---------------------------------------------------------------------------

test_that("options: every field", {
  skip_on_cran()
  o <- t298_inputs(t298_config())$options
  expect_equal(o$n_age, 5)
  expect_identical(as.numeric(o$first_age), 1)
  expect_equal(o$first_growth_age, 1)
  expect_equal(o$growth_plus_group, "none")
  approximation <- t298_setting(t298_config(), "growth_plus_group", "ss3_approximation")
  expect_equal(t298_inputs(approximation)$options$growth_plus_group, "ss3_approximation")
  expect_equal(o$initial_state, "equilibrium")
  expect_equal(o$initial_f_pulses, 1)
  expect_equal(o$catchability_unit, "centred")
  expect_false(o$prior_mapped_only)
  for (name in c("lambda_recruitment", "lambda_initial_recruitment", "lambda_prior",
                 "lambda_penalty")) expect_equal(o[[name]], 1, label = name)
})

test_that("options: each lambda with its value, 0 with use = FALSE, and prior_mapped_only", {
  skip_on_cran()
  cfg <- t298_setting(t298_config(), "prior_mapped_only", TRUE)
  value <- c(recruitment = 0.5, initial_recruitment = 0.25, prior = 0.75, penalty = 2)
  for (component in names(value)) {
    cfg$likelihood$lambda[cfg$likelihood$component == component] <- value[[component]]
  }
  o <- t298_inputs(cfg)$options
  expect_true(o$prior_mapped_only)
  for (component in names(value)) {
    expect_equal(o[[paste0("lambda_", component)]], value[[component]], label = component)
  }
  for (component in names(value)) {
    off <- cfg
    off$likelihood$use[off$likelihood$component == component] <- FALSE
    o <- t298_inputs(off)$options
    expect_equal(o[[paste0("lambda_", component)]], 0, label = component)
  }
})

# A monthly model whose first age is `first` months.
t298_monthly <- function(first) {
  bio <- t298_bio(growth = c(L1 = 12, L2 = 13, k = 0.3, A1 = first / 12, A2 = (first + 5) / 12),
                  maturity = 1, fecundity = 1, natural_mortality = 0.2, n_age = 12)
  t298_setting(t298_config(bio = bio, dt = 1 / 12), "min_age", first / 12)
}

test_that("finding 2: first_age is the whole number of steps", {
  skip_on_cran()
  for (first in c(5, 10)) {
    o <- t298_inputs(t298_monthly(first))$options
    expect_identical(as.numeric(o$first_age), first)
  }
})

test_that("K multipliers: age in steps is index + first_age - 1", {
  skip_on_cran()
  cfg <- t298_monthly(5)
  rows <- cfg$parameters[cfg$parameters$parameter == "growth_k", ][c(1, 1), ]
  rows$parameter <- "growth_k_multiplier"
  rows$index <- 2:3
  rows$init <- c(0.9, 1.1)
  rows$lower <- 0
  rows$upper <- Inf
  cfg$parameters <- rbind(cfg$parameters, rows)
  x <- t298_inputs(cfg)
  r <- t298_where(x, t298_version(x, "growth", "base"), "log_k_mult")
  expect_equal(r$index, 2:3)
  expect_equal(t298_values(x, "growth", "base", "log_k_mult"), log(c(0.9, 1.1)))
  # Classes are 5, 6, ... months.
  expect_identical(as.numeric(r$index + x$options$first_age - 1), c(6, 7))
})

# Curves at the start values (replaced by #299) --------------------------------------------

test_that("mean length and SD at age at the start values", {
  skip_on_cran()
  g <- .opal_engine_growth_at_start(t298_inputs(t298_config()))
  # von Bertalanffy between (A1 = 1, L1 = 12) and (A2 = 5, L2 = 30), ages 1 to 5;
  # CV from 0.1 at L1 to 0.2 at L2, linear in mean length.
  mean <- 12 + 18 * (1 - exp(-0.3 * (0:4))) / (1 - exp(-0.3 * 4))
  cv <- 0.1 + 0.1 * (mean - 12) / 18
  expect_equal(as.numeric(g$mean), mean)
  expect_equal(as.numeric(g$sd), mean * cv)
})

# Behaviour asked by the review ----------------------------------------------------------------

test_that("finding 4: a biology vector of several rows must give its basis", {
  skip_on_cran()
  cfg <- t298_config()
  cfg$versions$basis[cfg$versions$quantity == "maturity"] <- NA_character_
  t298_error(opal_setup(cfg), "setup_errors", "basis", "maturity")
})

test_that("finding 5: compositions outside the calendar need no length grid", {
  skip_on_cran()
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t"),
    compositions = t298_bins("longline", 1999, c(1, 2, 3, 4))))
  cfg <- t298_config(data, bio = t298_bio(length_weight = NULL, weight = 1:5),
                     first_year = 2001, last_year = 2003)
  cfg <- t298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  expect_no_error(t298_quiet(opal_setup(cfg)))
})

test_that("finding 5: a selectivity version at length that no fleet uses needs no grid", {
  skip_on_cran()
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")))
  cfg <- t298_config(data, bio = t298_bio(length_weight = NULL, weight = 1:5))
  cfg <- t298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  unused <- cfg$versions[cfg$versions$quantity == "selectivity_length", ]
  unused$version <- "unused"
  unused$form <- "logistic"
  cfg$versions <- rbind(cfg$versions, unused)
  rows <- cfg$parameters[cfg$parameters$quantity == "selectivity_age", ]
  rows$quantity <- "selectivity_length"
  rows$version <- "unused"
  cfg$parameters <- rbind(cfg$parameters, rows)
  expect_no_error(t298_quiet(opal_setup(cfg)))
})

test_that("finding 7: cessation growth with equal reference ages stops in setup", {
  skip_on_cran()
  bio <- t298_bio(growth_form = "cessation")
  cfg <- t298_set(t298_config(bio = bio), "growth_ref_age_2", "init", 1)
  t298_error(opal_setup(cfg), "setup_parameter_value")
})

test_that("finding 9: the bias adjustment message comes also without 0.2.0 inputs", {
  skip_on_cran()
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t")))
  cfg <- t298_config(data, bio = t298_bio(length_weight = NULL, weight = 1:5))
  cfg <- t298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  with <- t298_quiet(opal_setup(cfg))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  without <- t298_quiet(opal_setup(cfg))
  expect_null(without$inputs)
  text <- function(s) s$messages$text[s$messages$id == "setup_bias_adjustment"]
  expect_length(text(with), 1L)
  expect_equal(text(without), text(with))
})

# Cessation and Richards growth; age offset; weight-composition dispersion ------------------------

t298_cessation <- function(dt = 1) {
  # Reference ages at the first and last of the five age classes.
  bio <- t298_bio(growth_form = "cessation",
                  growth = c(L1 = 12, L2 = 30, k = 0.3, A1 = dt, A2 = 5 * dt))
  cfg <- t298_config(bio = bio, dt = dt)
  set <- function(cfg, parameter, value) t298_set(cfg, parameter, "init", value)
  cfg <- set(cfg, "growth_L0", 10)
  cfg <- set(cfg, "growth_rmax", 8)
  cfg <- set(cfg, "growth_k_cessation", 0.5)
  cfg <- set(cfg, "growth_t50", 2)
  offset <- cfg$parameters[cfg$parameters$parameter == "growth_t50", ]
  offset$parameter <- "growth_age_offset"
  offset$init <- -0.5
  offset$estimate <- FALSE
  cfg$parameters <- rbind(cfg$parameters, offset)
  cfg
}

test_that("cessation growth: parameters and age offset, converted to steps", {
  skip_on_cran()
  for (dt in c(1, 0.25)) {
    x <- t298_inputs(t298_cessation(dt))
    value <- function(parameter) t298_values(x, "growth", "base", parameter)
    expect_equal(x$versions$form[t298_version(x, "growth", "base")], "cessation")
    expect_equal(value("log_L0"), log(10), label = paste("log_L0 at dt", dt))
    expect_equal(value("log_rmax"), log(8 * dt), label = paste("log_rmax at dt", dt))
    expect_equal(value("log_k_gc"), log(0.5 * dt), label = paste("log_k_gc at dt", dt))
    expect_equal(value("t50_gc"), 2 / dt, label = paste("t50 at dt", dt))
    expect_equal(value("growth_age_offset"), -0.5 / dt, label = paste("age offset at dt", dt))
    expect_true("growth_age_offset" %in% names(x$constants))
  }
})

test_that("Richards growth: the shape is unchanged, k is per step", {
  skip_on_cran()
  cfg <- t298_config(bio = t298_bio(growth_form = "richards"), dt = 0.25)
  cfg <- t298_set(cfg, "growth_richards_b", "init", 2)
  cfg <- t298_set(cfg, "growth_k", "init", 0.3)
  x <- t298_inputs(cfg)
  value <- function(parameter) t298_values(x, "growth", "base", parameter)
  expect_equal(x$versions$form[t298_version(x, "growth", "base")], "richards")
  expect_equal(value("richards_b"), 2)
  expect_equal(value("log_k"), log(0.3 * 0.25))
  expect_equal(c(value("log_L1"), value("log_L2")), log(c(12, 30)))
})

test_that("cessation growth: mean length and SD at age at the start values", {
  skip_on_cran()
  g <- .opal_engine_growth_at_start(t298_inputs(t298_cessation()))
  # Maunder et al. (2018) Eq. 2 at absolute age t = class (1 to 5) - 0.5.
  t <- (1:5) - 0.5
  mean <- 10 + 8 * ((log(exp(-0.5 * 2) + 1) - log(exp(0.5 * (t - 2)) + 1)) / 0.5 + t)
  # No L1 and L2: the CVs (0.1, 0.2) are those of the lengths at A1 = 1 and A2 = 5.
  cv <- 0.1 + 0.1 * (mean - mean[1]) / (mean[5] - mean[1])
  expect_equal(as.numeric(g$mean), mean)
  expect_equal(as.numeric(g$sd), mean * cv)
})

test_that("Richards growth: mean length and SD at age at the start values", {
  skip_on_cran()
  cfg <- t298_config(bio = t298_bio(growth_form = "richards"))
  cfg <- t298_set(cfg, "growth_richards_b", "init", 2)
  g <- .opal_engine_growth_at_start(t298_inputs(cfg))
  # Schnute's Richards curve with b = 2 between (1, 12) and (5, 30).
  mean <- sqrt(12^2 + (30^2 - 12^2) * (1 - exp(-0.3 * (0:4))) / (1 - exp(-0.3 * 4)))
  cv <- 0.1 + 0.1 * (mean - 12) / 18
  expect_equal(as.numeric(g$mean), mean)
  expect_equal(as.numeric(g$sd), mean * cv)
})

test_that("parameters: the dispersion of weight compositions", {
  skip_on_cran()
  data <- t298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2002, value = 10, units = "t"),
    compositions = t298_bins("longline", 2001, c(1, 2, 3, 4), type = "weight")))
  cfg <- t298_set(t298_config(data, preset = "default"), "weight_comp_theta", "init", 3)
  # Built below setup: the 0.2.0 engine needs weight grid settings as well.
  x <- t298_build(cfg)
  expect_equal(unname(x$parameters$log_wf_tau), log(3))
  expect_equal(unname(t298_levels(x, "log_wf_tau")) != "NA", TRUE)
  b <- x$bounds[x$bounds$parameter == "log_wf_tau", ]
  expect_equal(b$position, 1L)
})
