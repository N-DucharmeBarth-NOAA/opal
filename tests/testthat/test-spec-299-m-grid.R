# Spec tests of opal #299: setup with M by length (second review, finding S2, 2026-12-25).
# opal_setup() stops when an age class has a share below 1e-9 of its lengths on the length
# grid, naming the age and its mean length; the grid should start lower, or M be given by age.
#
# The model of the review: ages 1 to 6, mean length 50 at age 3 and 70 at age 5, k = 0.4, M =
# 0.2 in every length bin. The mean lengths are L(a) = 50 + 20 (1 - exp(-0.4 (a - 3))) /
# (1 - exp(-0.8)): 50 - 20 exp(0.8) = 5.489 at age 1 and 75.38 at age 6. With a CV of 0.1 at
# every length the SD is L / 10. A class's share is the normal probability between the ends of
# the grid.

# `bins`: start, width, count. `m_by`: M by "length" bin or by "age".
s299m_config <- function(cv = c(0.1, 0.1), bins = c(start = 60, width = 10, count = 9),
                         m_by = "length") {
  bio <- biology(
    natural_mortality = 0.2, n_age = 6,
    growth = c(L1 = 50, L2 = 70, k = 0.4, A1 = 3, A2 = 5),
    growth_variability = "cv", growth_cv = cv,
    maturity = c(age_50 = 2, age_95 = 4), fecundity = 1,
    length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  data <- opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001:2003, value = 10, units = "t"))
  cfg <- opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                     length_bins = bins)
  cfg <- form(cfg, "selectivity_length", "a", "logistic")
  if (m_by == "length") {
    cfg$versions$basis[cfg$versions$quantity == "natural_mortality"] <- "length"
    m <- which(cfg$parameters$quantity == "natural_mortality")
    rows <- cfg$parameters[rep(m[1L], bins[["count"]]), ]
    rows$index <- seq_len(bins[["count"]])
    cfg$parameters <- rbind(cfg$parameters[-m, ], rows)
  }
  cfg
}
s299m_setup <- function(...) {
  suppressMessages(suppressWarnings(opal_setup(s299m_config(...))))
}
s299m_m <- function(...) {
  e <- suppressMessages(.opal_engine_inputs(s299m_config(...)))
  .opal_engine_curves(e$parameters, e)$biology[[1]]$natural_mortality
}
# The error of setup names the age and its mean length.
s299m_stops <- function(age, length, ...) {
  error <- tryCatch({
    s299m_setup(...)
    NULL
  }, error = conditionMessage)
  expect_false(is.null(error), label = "setup passed")
  if (is.null(error)) return(invisible(NULL))
  expect_match(error, paste0("[Aa]ge( class)?(es)? ", age, "([^0-9.]|\\.[^0-9]|$)"))
  expect_match(error, length)
}

test_that("(a) CVs 0.1 and 0.3: the message names age 1 and its mean length", {
  # The SD at age 1 is below 0 and the class is all below 60.
  s299m_stops(1, "5\\.(5|48|49)", cv = c(0.1, 0.3))
})

test_that("(b) CVs 0.1 and 0.1: classes below the grid stop setup", {
  # Age 1: (60 - 5.489) / 0.5489 = 99 SDs below the grid, a share of 0 and an M of 0.
  s299m_stops(1, "5\\.(5|48|49)")
})

# A control: passes on 50122a44.
test_that("(c) a grid from 0 passes, with M of 0.2 at every age", {
  bins <- c(start = 0, width = 10, count = 15)
  expect_s3_class(s299m_setup(bins = bins), "opal_setup")
  # The age-length key divides by its column sums plus 1e-12, so a little under 0.2.
  expect_equal(as.numeric(s299m_m(bins = bins)), rep(0.2, 6), tolerance = 1e-11)
})

# Age 1 has mean L = 50 - 20 exp(0.8) and SD L / 10. A grid that starts z SDs above L holds
# pnorm(-z) of the class: z = 5.9 gives 1.8e-9, z = 6.1 gives 5.3e-10. The others are inside.
s299m_from <- function(z) {
  c(start = (50 - 20 * exp(0.8)) * (1 + z / 10), width = 10, count = 15)
}

# A control: passes on 50122a44.
test_that("(d) a share of 1.8e-9 is just inside the limit", {
  expect_s3_class(s299m_setup(bins = s299m_from(5.9)), "opal_setup")
})

test_that("(d) a share of 5.3e-10 is just outside", {
  s299m_stops(1, "5\\.(5|48|49)", bins = s299m_from(6.1))
})

# Above the grid: two bins from 0. To 30.5, age 6 (75.38, SD 7.538) is 5.95 SDs above, a share
# of 1.3e-9. To 29 it is 6.15 SDs, 3.8e-10, and age 5 (70, SD 7) is 5.86 SDs, 2.4e-9: only the
# oldest class is out.
# A control: passes on 50122a44.
test_that("(e) the oldest class above the grid, just inside the limit", {
  expect_s3_class(s299m_setup(bins = c(start = 0, width = 15.25, count = 2)), "opal_setup")
})

test_that("(e) the oldest class above the grid stops setup", {
  s299m_stops(6, "75\\.(4|38)", bins = c(start = 0, width = 14.5, count = 2))
})

# A control: passes on 50122a44.
test_that("(f) M by age passes on the grid of (a)", {
  expect_s3_class(s299m_setup(m_by = "age"), "opal_setup")
  # With the CVs of (a) the SD at ages 1 and 2 is below 0. That alone stops setup (#360).
  error <- tryCatch(s299m_setup(cv = c(0.1, 0.3), m_by = "age"), error = identity)
  expect_s3_class(error, "opal_setup_growth_sd")
  expect_match(conditionMessage(error), "found 1 problem|^The SD of length at age")
  expect_no_match(conditionMessage(error), "Natural mortality")
})
