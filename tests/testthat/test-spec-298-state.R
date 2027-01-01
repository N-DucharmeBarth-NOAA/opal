# Spec tests of opal #298, part 1 (design.md section 9): versions, biology,
# parameters, options, the length grid rule and the growth errors.
# Written from dev/ENGINE-SPEC.md, dev/CONFIG-SPEC.md and the accepted design,
# not from the builder. Expected values are worked out by hand in the comments,
# except in the tests marked "as 0.2.0".

s298_quiet <- function(x) suppressMessages(suppressWarnings(x))

s298_bins <- function(fleet, year, count, type = "length") {
  data.frame(fleet = fleet, type = type, year = year, bin_lower = c(10, 20, 30, 40),
             bin_upper = c(20, 30, 40, 50), count = count)
}

# Three model years, two fisheries (catch in t) and a survey with one index
# (numbers); a length composition of the survey and of the longline each year.
s298_data <- function() {
  s298_quiet(opal_data(
    fleets = data.frame(fleet = c("longline", "seine", "survey"),
                        type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", "numbers")),
    catch = data.frame(fleet = rep(c("longline", "seine"), each = 3), year = rep(2001:2003, 2),
                       value = c(10, 20, 30, 5, 6, 7), units = "t"),
    indices = data.frame(index = "srv", fleet = "survey", year = 2001:2003, value = c(1, 2, 4),
                         sd_log = 0.2, units = "numbers"),
    compositions = rbind(
      s298_bins("survey", 2001, c(20, 30, 50, 0)), s298_bins("survey", 2002, c(25, 25, 25, 25)),
      s298_bins("survey", 2003, c(10, 40, 40, 10)), s298_bins("longline", 2001, c(10, 20, 30, 40)),
      s298_bins("longline", 2002, c(0, 50, 25, 25)), s298_bins("longline", 2003, c(5, 5, 80, 10)))))
}

s298_bio <- function(..., n_age = 5) {
  args <- utils::modifyList(list(
    natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0), growth_cv = c(0.1, 0.1),
    maturity = c(age_50 = 2, age_95 = 3), length_weight = c(a = 1e-5, b = 3), steepness = 0.8,
    n_age = n_age), list(...), keep.null = TRUE)
  do.call(biology, args)
}

# Length grid 10-50 by 10: mids 15, 25, 35, 45 (mean 30, SD sqrt(500 / 3)).
s298_config <- function(dt = 1, preset = "legacy", bio = s298_bio(), data = s298_data(),
                        grid = c(start = 10, width = 10, count = 4)) {
  s298_quiet(opal_config(data, dt = dt, preset = preset, catch_method = "harvest_rate",
                         biology = bio, length_bins = grid))
}

# The engine inputs of a configuration that opal_setup() accepts.
s298_inputs <- function(cfg) {
  setup <- s298_quiet(opal_setup(cfg))
  s298_quiet(.opal_engine_inputs(setup$config))
}
s298_version <- function(x, quantity, name) {
  v <- x$versions$version[x$versions$quantity == quantity & x$versions$name == name]
  stopifnot(length(v) == 1L)
  v
}

# The values of one parameter of one version, in `index` order, and where.
s298_where <- function(x, version, parameter) {
  r <- x$version_values[x$version_values$version == version &
                          x$version_values$parameter == parameter, ]
  r[order(r$index), ]
}
s298_values <- function(x, version, parameter) {
  r <- s298_where(x, version, parameter)
  stopifnot(nrow(r) > 0L)
  from <- if (parameter %in% names(x$parameters)) x$parameters else x$constants
  unname(from[[parameter]][r$position])
}

s298_row <- function(table, parameter, position = 1L) {
  table[table$parameter == parameter & table$position == position, ]
}

s298_set <- function(cfg, parameter, column, value, rows = NULL) {
  i <- which(cfg$parameters$parameter == parameter)
  if (!is.null(rows)) i <- i[rows]
  cfg$parameters[[column]][i] <- value
  cfg
}

# RTMB's AD functions stop while the calling test runs.
s298_mask_rtmb <- function(env = parent.frame()) {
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

# The error of an expression, with its class and message checked.
s298_expect_error <- function(expr, class, ...) {
  e <- tryCatch(s298_quiet(expr), error = function(e) e)
  expect_s3_class(e, paste0("opal_", class))
  text <- if (inherits(e, "condition")) conditionMessage(e) else ""
  for (part in c(...)) expect_match(text, part, fixed = TRUE)
  invisible(e)
}

# Partitions, length bins, options --------------------------------------------------

test_that("R3: the builder makes its tables with no RTMB call", {
  skip_on_cran()
  cfg <- s298_config()
  setup <- s298_quiet(opal_setup(cfg))
  s298_mask_rtmb()
  expect_error(RTMB::MakeADFun(), "RTMB function called")
  x <- s298_quiet(.opal_engine_inputs(setup$config))
  expect_type(x, "list")
  expect_true(all(c("partitions", "versions", "version_index", "biology", "parameters", "map",
                    "bounds", "priors", "options") %in% names(x)))
})

test_that("R4 / design section 2: resolved choices are written in options", {
  skip_on_cran()
  # dt = 1/4 and min_age = dt: one step, so first_age = 1 and growth ages count from 1.
  o <- s298_inputs(s298_config(dt = 0.25))$options
  expect_equal(o$n_age, 5)
  expect_equal(o$first_age, 1)
  expect_equal(o$first_growth_age, 1)
  expect_equal(o$growth_plus_group, "none")
  expect_equal(o$initial_state, "equilibrium")
  expect_equal(o$initial_f_pulses, 1)
  expect_equal(o$catchability_unit, "centred")
  expect_false(o$prior_mapped_only)
  for (name in c("lambda_recruitment", "lambda_initial_recruitment", "lambda_prior",
                 "lambda_penalty")) expect_equal(o[[name]], 1)
})

# Versions and biology ----------------------------------------------------------------

test_that("ENGINE-SPEC 3.3: one biology row per growth version, naming its versions", {
  skip_on_cran()
  x <- s298_inputs(s298_config())
  b <- x$biology
  expect_equal(nrow(b), 1L)
  expect_equal(b$biology, 1L)
  expect_equal(b$fraction, 0)
  expect_equal(b$partition_set, 1L)
  for (q in c("growth", "growth_variability", "natural_mortality", "maturity", "fecundity",
              "sex_ratio", "length_weight")) {
    expect_equal(b[[q]], s298_version(x, q, "base"), label = q)
  }
  expect_true(is.na(b$weight))
  expect_true(is.na(b$spawning_potential))
})

# Vectors at length, and models without a length grid ---------------------------------

# Four age classes on the grid of four bins; maturity and its basis are given.
s298_basis_config <- function(basis) {
  cfg <- s298_config(bio = s298_bio(n_age = 4, fecundity = c(1, 2, 3, 4)))
  cfg <- s298_set(cfg, "maturity", "init", c(0.1, 0.4, 0.8, 1))
  cfg$versions$basis[cfg$versions$quantity == "maturity"] <- basis
  cfg
}

test_that("3.3: a vector at length on a grid with n_age bins is told apart by its basis", {
  skip_on_cran()
  for (basis in c("length", "age")) {
    cfg <- s298_basis_config(basis)
    expect_equal(sum(cfg$parameters$parameter == "maturity"), 4L)
    x <- s298_inputs(cfg)
    v <- s298_version(x, "maturity", "base")
    expect_equal(x$versions$basis[v], basis, label = basis)
    expect_equal(s298_values(x, v, "maturity"), c(0.1, 0.4, 0.8, 1), label = basis)
    expect_equal(s298_where(x, v, "maturity")$index, 1:4)
  }
})

test_that("3.3: weight compositions without a grid are an error that names the fleet", {
  skip_on_cran()
  data <- s298_quiet(opal_data(
    fleets = data.frame(fleet = "longline", type = "fishery", units = "t"),
    catch = data.frame(fleet = "longline", year = 2001:2003, value = 10, units = "t"),
    compositions = s298_bins("longline", 2001, c(1, 2, 3, 4), type = "weight")))
  cfg <- s298_config(data = data)
  cfg <- s298_quiet(form(cfg, "selectivity_age", "longline", "logistic"))
  cfg$settings <- cfg$settings[!grepl("^length_(bin|edge)", cfg$settings$setting), ]
  s298_expect_error(opal_setup(cfg), "setup_length_grid_missing",
                    "the weight compositions of", "longline")
})

# Parameters (R19) ----------------------------------------------------------------------

# Quarterly steps, so that rates are multiplied by 1/4 and ages divided by it.
s298_par_config <- function() {
  cfg <- s298_config(dt = 0.25)
  set <- function(cfg, parameter, value) s298_set(cfg, parameter, "init", value)
  cfg <- set(cfg, "B0", 500)
  cfg <- set(cfg, "steepness", 0.75)
  cfg <- set(cfg, "sigma_r", 0.4)
  cfg <- set(cfg, "natural_mortality", 0.4)
  cfg <- set(cfg, "growth_k", 0.3)
  cfg <- set(cfg, "growth_ref_age_1", 0.25)
  cfg <- set(cfg, "growth_ref_age_2", 1.25)
  cfg <- set(cfg, "growth_L1", 12)
  cfg <- set(cfg, "catchability", 2)
  cfg <- set(cfg, "index_extra_sd", 0.1)
  cfg <- s298_set(cfg, "recruitment_deviation", "init", 0.05, rows = 2L)
  cfg
}

test_that("R19: table values are converted to the estimation scale", {
  skip_on_cran()
  x <- s298_inputs(s298_par_config())
  p <- x$parameters
  value <- function(quantity, name, parameter) {
    s298_values(x, s298_version(x, quantity, name), parameter)
  }
  # log
  expect_equal(value("stock_recruit", "stock", "log_B0"), log(500))
  expect_equal(value("stock_recruit", "stock", "log_h"), log(0.75))
  expect_equal(value("stock_recruit", "stock", "log_sigma_r"), log(0.4))
  expect_equal(value("growth", "base", "log_L1"), log(12))
  expect_equal(value("catchability", "srv", "log_cpue_q"), log(2))
  expect_equal(unname(p$log_cpue_tau), log(0.1))
  expect_equal(unname(p$log_cpue_omega), 0)   # log(1)
  # log of a rate per step
  expect_equal(value("growth", "base", "log_k"), log(0.3 * 0.25))
  # a rate per step
  expect_equal(value("natural_mortality", "base", "M"), rep(0.1, 5))
  # ages in steps
  expect_equal(value("growth", "base", "A1"), 1)
  expect_equal(value("growth", "base", "A2"), 5)
  # unchanged
  expect_equal(value("length_weight", "base", "lw_a"), 1e-5)
  expect_equal(value("length_weight", "base", "lw_b"), 3)
  expect_equal(unname(p$cpue_creep), 0)
  expect_true(any(abs(p$rdev_est - 0.05) < 1e-12))
  expect_equal(sum(p$rdev_est != 0), 1L)
  expect_true(all(vapply(p, function(v) is.double(v) && is.null(dim(v)), logical(1))))
  # Values 0.2.0 holds as data are constants.
  expect_false(any(c("M", "A1", "A2", "maturity", "lw_a") %in% names(p)))
  expect_true(all(c("M", "A1", "A2", "maturity", "lw_a") %in% names(x$constants)))
})

test_that("R19: selectivity slots are converted on the version's grid", {
  skip_on_cran()
  cfg <- s298_quiet(form(s298_config(), "selectivity_length", "seine", "double_normal"))
  init <- function(cfg, fleet, index, value) {
    i <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version %in% fleet &
                 cfg$parameters$index == index)
    cfg$parameters$init[i] <- value
    cfg$parameters$prior[i] <- "none"
    cfg$parameters$prior_par1[i] <- cfg$parameters$prior_par2[i] <- NA_real_
    cfg
  }
  cfg <- init(cfg, "longline", 1, 20)
  cfg <- init(cfg, "longline", 2, 6)
  cfg <- init(cfg, "seine", 1, 35)
  cfg <- init(cfg, "seine", 2, 0.25)
  cfg <- init(cfg, "seine", 3, 8)
  x <- s298_inputs(cfg)
  # Mids 15, 25, 35, 45: mean 30, SD sqrt(500 / 3).
  s <- sqrt(500 / 3)
  ll <- s298_values(x, s298_version(x, "selectivity_length", "longline"), "par_sel")
  expect_equal(ll[1:2], c((20 - 30) / s, log(6 / s)))            # loc, width
  ps <- s298_values(x, s298_version(x, "selectivity_length", "seine"), "par_sel")
  expect_equal(ps[1], (35 - 30) / s)                             # loc
  expect_equal(ps[2], log(0.25 / 0.75))                          # prob: logit
  expect_equal(ps[3], 2 * log(8 / s) - log(log(2)))              # half-width
})

test_that("R19: bounds and priors are on the estimation scale, element by element", {
  skip_on_cran()
  cfg <- s298_par_config()
  cfg <- s298_set(cfg, "B0", "lower", 100)
  cfg <- s298_set(cfg, "B0", "upper", 1000)
  cfg <- s298_set(cfg, "B0", "prior", "lognormal")
  cfg <- s298_set(cfg, "B0", "prior_par1", 400)
  cfg <- s298_set(cfg, "B0", "prior_par2", 0.5)
  cfg <- s298_set(cfg, "B0", "prior_lambda", 2)
  cfg <- s298_set(cfg, "growth_k", "prior", "lognormal")
  cfg <- s298_set(cfg, "growth_k", "prior_par1", 0.2)
  cfg <- s298_set(cfg, "growth_k", "prior_par2", 0.3)
  x <- s298_inputs(cfg)
  expect_setequal(names(x$bounds), c("parameter", "position", "lower", "upper"))
  # Every element has one row.
  expect_equal(nrow(x$bounds), sum(lengths(x$parameters)))
  for (name in names(x$parameters)) {
    expect_setequal(x$bounds$position[x$bounds$parameter == name],
                    seq_along(x$parameters[[name]]))
  }
  b <- s298_row(x$bounds, "log_B0")
  expect_equal(c(b$lower, b$upper), c(log(100), log(1000)))
  # A lognormal prior on a logged parameter is normal(log median, SD).
  p <- s298_row(x$priors, "log_B0")
  expect_equal(nrow(p), 1L)
  expect_equal(p$distribution, "normal")
  expect_equal(c(p$par1, p$par2, p$lambda), c(log(400), 0.5, 2))
  expect_true(p$use)
  k <- s298_row(x$priors, "log_k")
  expect_equal(c(k$par1, k$par2), c(log(0.2 * 0.25), 0.3))     # per step
  expect_equal(nrow(s298_row(x$priors, "log_h")), 0L)          # no prior, no row
})
