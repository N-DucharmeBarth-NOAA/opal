# Spec tests of opal #299 for findings of the Gemini review of 6985d453 (2026-12-24), written
# from the ruled behaviour, before the changes: B1, S1 to S4, N1 and N2.

s299f_equal <- function(x, y, tolerance = 1e-10) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}
s299f_config <- function(...) engine_config_at_age(...)
s299f_setup <- function(cfg) engine_quiet(opal_setup(cfg))

# B1: M at age has to be a finite number of 0 or more, above 0 at the last age ------------

# One value of M, held at every age (no basis).
s299f_one_m <- function(value) {
  cfg <- s299f_config()
  m <- cfg$parameters$quantity == "natural_mortality"
  cfg$parameters <- cfg$parameters[!(m & cfg$parameters$index > 1), ]
  cfg$parameters$init[cfg$parameters$quantity == "natural_mortality"] <- value
  cfg$versions$basis[cfg$versions$quantity == "natural_mortality"] <- NA
  cfg
}
# One value per age class.
s299f_at_age_m <- function(values) {
  cfg <- s299f_config()
  m <- cfg$parameters$quantity == "natural_mortality"
  cfg$parameters$init[m][order(cfg$parameters$index[m])] <- values
  cfg
}

test_that("B1: one value of M that is 0, below 0 or not finite stops setup", {
  skip_on_cran()
  expect_s3_class(s299f_setup(s299f_one_m(0.2)), "opal_setup")
  for (value in c(0, -0.1, Inf, NaN)) {
    expect_error(s299f_setup(s299f_one_m(value)), "[Mm]ortality|natural_mortality",
                 label = paste("M =", value))
  }
})

test_that("B1: M at age is checked at every age, and above 0 at the last one", {
  skip_on_cran()
  # M of 0 before the last age is a survival of 1 and allowed.
  expect_s3_class(s299f_setup(s299f_at_age_m(c(0, 0.2, 0.2, 0.2, 0.2, 0.2))), "opal_setup")
  bad <- list(last_zero = c(0.2, 0.2, 0.2, 0.2, 0.2, 0),
              last_below = c(0.2, 0.2, 0.2, 0.2, 0.2, -0.1),
              middle_below = c(0.2, 0.2, -0.1, 0.2, 0.2, 0.2),
              middle_infinite = c(0.2, 0.2, Inf, 0.2, 0.2, 0.2))
  for (name in names(bad)) {
    expect_error(s299f_setup(s299f_at_age_m(bad[[name]])), "[Mm]ortality|natural_mortality",
                 label = name)
  }
})

test_that("B1: the check reads the curve of any form of M", {
  skip_on_cran()
  forms <- .opal_forms
  # Forms whose curve is not their values: M at the last age, or before it, is replaced.
  make <- function(age, value) {
    force(age)
    force(value)
    .opal_form_entry("natural_mortality", engine = function(x, par, options) {
      m <- rep(0.2, length(x))
      m[age] <- value
      m
    })
  }
  forms$natural_mortality$forms$s299_last_zero <- make(6L, 0)
  forms$natural_mortality$forms$s299_mid_below <- make(3L, -0.1)
  forms$natural_mortality$forms$s299_fine <- make(3L, 0)
  local_mocked_bindings(.opal_forms = forms)
  with_form <- function(form) {
    cfg <- s299f_config()
    cfg$versions$form[cfg$versions$quantity == "natural_mortality"] <- form
    cfg
  }
  expect_s3_class(s299f_setup(with_form("s299_fine")), "opal_setup")
  for (form in c("s299_last_zero", "s299_mid_below")) {
    expect_error(s299f_setup(with_form(form)), "[Mm]ortality|natural_mortality", label = form)
  }
})

# S1: what a walk does not walk is NA -----------------------------------------------------

# Model H with an index in numbers in step 1 and one in weight in step 2; without catch the
# stock stays at (100, 80, 100), so that the two see 280 and 740, and 100 recruit each step.
s299f_parts <- function() {
  x <- s299_model(n_step = 2L, index = data.frame(step = 1:2, fraction = 0, fleet = "one",
                                                  in_weight = c(FALSE, TRUE)))
  curves <- .opal_engine_curves(x$parameters, x)
  initial <- .opal_initial_state(x$parameters, x, curves)
  walk <- function(state, steps, keep_history = FALSE) {
    .opal_walk(state, x$events[x$events$step %in% steps, ], x, curves, initial$stock_recruit,
               .opal_recruitment_multiplier(x$parameters, x), keep_history = keep_history)
  }
  list(state = initial$state, walk = walk)
}

test_that("S1: the index values of steps not walked are NA, in their places", {
  s299_register()
  m <- s299f_parts()
  start <- m$walk(m$state, 0)
  expect_identical(as.numeric(start$vulnerable), c(NA_real_, NA_real_))
  first <- m$walk(start$state, 1)
  expect_length(first$vulnerable, 2L)
  s299f_equal(first$vulnerable[1], 280 + 1e-6)
  expect_true(is.na(first$vulnerable[2]))
  second <- m$walk(first$state, 2)
  expect_length(second$vulnerable, 2L)
  expect_true(is.na(second$vulnerable[1]))
  s299f_equal(second$vulnerable[2], 740 + 1e-6)
})

test_that("S1: the recruits of steps not walked are NA, not 0", {
  s299_register()
  m <- s299f_parts()
  first <- m$walk(m$state, 0:1, keep_history = TRUE)
  s299f_equal(first$recruits[1], 100)
  s299f_equal(first$recruits_unfished[1], 100)
  expect_true(is.na(first$recruits[2]) && is.na(first$recruits_unfished[2]))
  second <- m$walk(first$state, 2, keep_history = TRUE)
  expect_true(is.na(second$recruits[1]) && is.na(second$recruits_unfished[1]))
  s299f_equal(second$recruits[2], 100)
  s299f_equal(second$recruits_unfished[2], 100)
})

# S2: catch not taken needs the numeric pass ----------------------------------------------

test_that("S2: a walk without history gives an error, not an empty table", {
  s299_register()
  # 840 of 280 fish: a rate of 3, cut to hlim / 3.
  x <- s299_model(catch = data.frame(step = 1, fraction = 0, fleet = "one", catch = 840))
  cap <- s299_cap_by_hand(840 / (280 + 1e-6))
  full <- .opal_engine(x$parameters, x, keep_history = TRUE)
  s299f_equal(.opal_catch_not_taken(full, x)$not_taken, 840 * (1 - cap * 280 / (280 + 1e-6)))
  expect_error(.opal_catch_not_taken(.opal_engine(x$parameters, x), x),
               "keep_history|history|numeric pass")
})

# S3: what a catch method returns is checked at every removal ------------------------------

# Step 1 has one fleet, step 2 two: the second removal of a walk gets a value that `spoil`
# has changed.
test_that("S3: every removal event, with the dimensions and lengths", {
  s299_register()
  x <- s299_model(n_step = 2L, catch = data.frame(
    step = c(1, 2, 2), fraction = 0, fleet = c("one", "a", "one"), catch = c(10, 10, 10),
    weighted = c(FALSE, TRUE, FALSE)))
  run <- function(spoil, keep_history) {
    calls <- 0L
    method <- function(N, catch, in_weight, selectivity, selected_weight, mortality_in_interval,
                       options) {
      calls <<- calls + 1L
      value <- .opal_harvest_rate_removal(N, catch, in_weight, selectivity, selected_weight,
                                          mortality_in_interval, options)
      if (calls == 2L) spoil(value) else value
    }
    .opal_engine(x$parameters, x, keep_history = keep_history, removal = method)
  }
  expect_type(run(identity, FALSE), "list")
  expect_type(run(identity, TRUE), "list")
  spoilt <- list(
    "one fleet's catch at age for two" = function(v) {
      v$catch_at_age <- v$catch_at_age[1]
      v
    },
    "one harvest rate for two" = function(v) {
      v$harvest_rate <- v$harvest_rate[1]
      v
    },
    "numbers without dimensions" = function(v) {
      v$numbers <- as.vector(v$numbers)
      v
    },
    "numbers of another shape" = function(v) {
      v$numbers <- t(v$numbers)
      v
    },
    "catch at age as one number" = function(v) {
      v$catch_at_age[[1]] <- 5
      v
    },
    "catch at age without dimensions" = function(v) {
      v$catch_at_age[[2]] <- as.vector(v$catch_at_age[[2]])
      v
    },
    "two caps" = function(v) {
      v$cap <- c(v$cap, v$cap)
      v
    },
    "two penalties" = function(v) {
      v$penalty <- c(v$penalty, v$penalty)
      v
    })
  for (name in names(spoilt)) {
    for (keep_history in c(FALSE, TRUE)) {
      expect_error(run(spoilt[[name]], keep_history), "catch method",
                   label = paste0(name, ", keep_history = ", keep_history))
    }
  }
})

# S4: forms without parameters; matrices and wrong types -----------------------------------

test_that("S4: a selectivity form without parameters, with and without an option", {
  # `par` of such a form is empty; both forms read it.
  forms <- .opal_forms
  forms$selectivity_age$forms$s299_all <- .opal_form_entry(
    "selectivity", engine = function(x, par) rep(1 + sum(par), length(x)))
  forms$selectivity_age$forms$s299_knife <- .opal_form_entry(
    options = list(cutoff = numeric()),
    engine = function(x, par, options) as.numeric(x >= options$cutoff) * (1 + sum(par)))
  local_mocked_bindings(.opal_forms = forms)
  x <- s299_model(index = data.frame(step = 1, fraction = 0, fleet = "one"))
  v <- x$index_records$selectivity
  x$version_values <- x$version_values[x$version_values$version != v, ]
  x$versions$form[v] <- "s299_all"
  # All of (100, 80, 100).
  s299f_equal(.opal_engine(x$parameters, x)$vulnerable, 280 + 1e-6)
  x$versions$form[v] <- "s299_knife"
  x$constants$cutoff <- 2
  x$version_values <- rbind(x$version_values, data.frame(
    version = v, index = 1L, parameter = "cutoff", position = 1L))
  # From age 2 on: 180.
  s299f_equal(.opal_engine(x$parameters, x)$vulnerable, 180 + 1e-6)
})

test_that("S4: a curve that is a matrix is refused", {
  forms <- .opal_forms
  forms$selectivity_age$forms$s299_column <- .opal_form_entry(
    "selectivity", engine = function(x, par) matrix(1, length(x), 1))
  forms$natural_mortality$forms$s299_column <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, options) matrix(0.2, length(x), 1))
  local_mocked_bindings(.opal_forms = forms)
  x <- s299_model(shares = c(0.5, 0.5),
                  index = data.frame(step = 1, fraction = 0, fleet = "one"))
  selectivity <- x
  selectivity$versions$form[x$index_records$selectivity] <- "s299_column"
  expect_error(.opal_engine(x$parameters, selectivity), "has to return")
  mortality <- x
  mortality$versions$form[x$biology$natural_mortality] <- "s299_column"
  expect_error(.opal_engine(x$parameters, mortality), "has to return")
})

test_that("S4: the parts of a stock-recruit and a growth value have their types", {
  skip_on_cran()
  stock_recruit <- function(change) {
    force(change)
    .opal_form_entry(c("log_B0", "log_h", "log_sigma_r"), engine = function(x, par, options) {
      change(.opal_beverton_holt(x, par, options))
    })
  }
  wrong <- list(
    two_R0 = function(v) { v$R0 <- c(v$R0, v$R0); v },
    no_recruits_function = function(v) { v$recruits <- 100; v },
    no_equilibrium_function = function(v) { v$equilibrium <- 100; v })
  forms <- .opal_forms
  for (name in names(wrong)) {
    forms$stock_recruit$forms[[name]] <- stock_recruit(wrong[[name]])
  }
  growth <- function(change) {
    force(change)
    .opal_form_entry("growth", engine = function(x, par, options) {
      change(list(length = 20 + 10 * x, reference_age = list(1, 3),
                  reference_length = list(30, 50)))
    })
  }
  wrong_growth <- list(
    length_in_a_list = function(v) { v$length <- as.list(v$length); v },
    two_lengths_in_one = function(v) { v$reference_length <- list(c(30, 40), 50); v },
    two_ages_in_one = function(v) { v$reference_age <- list(c(1, 2), 3); v })
  for (name in names(wrong_growth)) {
    forms$growth$forms[[name]] <- growth(wrong_growth[[name]])
  }
  local_mocked_bindings(.opal_forms = forms)
  e <- .opal_engine_inputs(engine_config())
  with_form <- function(quantity, form) {
    out <- e
    out$versions$form[out$versions$quantity == quantity] <- form
    out
  }
  for (name in names(wrong)) {
    expect_error(.opal_engine(e$parameters, with_form("stock_recruit", name)),
                 "has to return", label = name)
  }
  for (name in names(wrong_growth)) {
    expect_error(.opal_engine(e$parameters, with_form("growth", name)), "has to return",
                 label = name)
  }
})

# N1: no spawning output at any age -------------------------------------------------------

test_that("N1: spawning potential that is 0 at every age says so, under both presets", {
  skip_on_cran()
  # Maturity from age 4, fecundity to age 3: neither is 0 everywhere, their product is.
  bio <- engine_biology(maturity = data.frame(age = 1:6, value = c(0, 0, 0, 1, 1, 1)),
                        fecundity = data.frame(age = 1:6, value = c(1, 1, 1, 0, 0, 0)),
                        weight = data.frame(age = 1:6, value = 1:6))
  for (preset in c("default", "legacy")) {
    cfg <- engine_config(bio, engine_data(compositions = FALSE), preset = preset)
    cfg <- engine_no_grid(engine_quiet(form(cfg, "selectivity_age", form = "logistic")))
    expect_error({
      e <- .opal_engine_inputs(cfg)
      .opal_engine_youngest_spawning(e)
    }, "(every|any|all) age|zero", label = preset)
  }
})

# N2: a step without a recruitment deviation has a deviation of 0 ---------------------------

test_that("N2: a recruitment deviation without a row is 0, not NA", {
  skip_on_cran()
  cfg <- s299f_config()
  p <- cfg$parameters
  gone <- p$quantity == "recruitment" & p$parameter == "recruitment_deviation" & p$index == 2
  if (!any(gone)) gone <- p$parameter == "recruitment_deviation" & p$index == 2
  expect_equal(sum(gone), 1L)
  cfg$parameters <- p[!gone, ]
  e <- .opal_engine_inputs(cfg)
  expect_false(anyNA(e$deviation_map$entries$column))
  # Five steps, four deviations, in the order of their steps.
  parameters <- e$parameters
  expect_length(parameters$rdev_est, 4L)
  parameters$rdev_est <- c(0.1, 0.2, 0.3, 0.4)
  rdev <- c(0.1, 0, 0.2, 0.3, 0.4)
  sigma <- exp(parameters$log_sigma_r)
  b <- e$settlement$bias_adjustment
  s299f_equal(.opal_recruitment_multiplier(parameters, e), exp(rdev - b * sigma^2 / 2))
  expect_true(all(is.finite(.opal_engine(parameters, e)$numbers_end)))
})
