# Spec test of opal #299 (review of 6985d453, S6): one model in which growth, weight,
# spawning potential and selectivity at age all change from step 1 to step 2, so that the
# biology of the first step anywhere else gives another number. Every value by hand. The
# input tables are those of s299_model() (helper-spec-299.R) with a second row of biology.
#
# Three ages, M = log 2 throughout, B0 150, steepness 0.6, four length bins of width 20.
#                        biology 1 (steps 0 and 1)     biology 2 (step 2)
#   mean length at age   10, 23.3, 30 (bins 1, 2, 2)   50, 63.3, 70 (bins 3, 4, 4)
#   weight               1, 2, 3                       10, 20, 30
#   spawning potential   0.3, 1, 2                     0.4, 10, 20
# Selectivity is at length, one value per bin, so that growth alone moves it:
#   fleet r, catch       0.2, 0.4, 0.6, 0.8     ->  (0.2, 0.4, 0.4) and (0.6, 0.8, 0.8)
#   fleet i, index       0.1, 0.3, 0.5, 0.7     ->  (0.1, 0.3, 0.3) and (0.5, 0.7, 0.7)
#   fleet s, snapshot    0.9, 0.8, 0.7, 0.6     ->  (0.9, 0.8, 0.8) and (0.7, 0.6, 0.6)
#   fleet f, initial F   0.4, 0.9, 0.5, 0.25    ->  (0.4, 0.9, 0.9), of step 1 only

s299s_model <- function() {
  at_length <- list(r = c(0.2, 0.4, 0.6, 0.8), i = c(0.1, 0.3, 0.5, 0.7),
                    s = c(0.9, 0.8, 0.7, 0.6), f = c(0.4, 0.9, 0.5, 0.25))
  x <- s299_model(
    S = c(0.5, 0.5, 0.5), w = c(1, 2, 3), B0 = 150, h = 0.6, n_step = 2L,
    sel = list(r = c(0, 0, 0), i = c(0, 0, 0), s = c(0, 0, 0), f = c(0, 0, 0)),
    catch = data.frame(step = 1:2, fraction = 0, fleet = "r", catch = c(10, 200),
                       in_weight = TRUE, weighted = TRUE),
    index = data.frame(step = 1:2, fraction = 0, fleet = "i", in_weight = TRUE),
    snapshot = data.frame(step = 1:2, fraction = 0, fleet = "s"),
    initial_f = c(f = log(2)))
  # Selectivity at length, by a form whose values are those of the bins.
  fleets <- x$versions$quantity == "selectivity_age"
  x$versions$quantity[fleets] <- "selectivity_length"
  x$versions$form[fleets] <- "s299_at_bin"
  x$versions$basis[fleets] <- "length"
  ids <- x$versions$version[fleets]
  x$selectivity <- engine_selectivity_table(at_length = ids)
  x$parameters$par_sel <- unlist(at_length, use.names = FALSE)
  x$version_values <- x$version_values[!x$version_values$version %in% ids, ]
  x$version_values <- rbind(x$version_values, data.frame(
    version = rep(ids, each = 4), index = rep(1:4, 4), parameter = "par_sel",
    position = 1:16))
  x$length_bins <- list(lower = c(0, 20, 40, 60), upper = c(20, 40, 60, 80),
                        mid = c(10, 30, 50, 70))

  # The second biology: growth (L1 50 and L2 70 at ages 1 and 3, K = log 2, SD 0.01),
  # weight and spawning potential; the first has L1 10 and L2 30.
  x$versions$form[x$versions$quantity == "growth_variability"] <- "sd"
  old <- function(q) x$versions$version[x$versions$quantity == q][1]
  add <- function(x, quantity, form, basis) {
    n <- max(x$versions$version) + 1L
    row <- x$versions[x$versions$version == 1L, ]
    row$version <- n
    row$quantity <- quantity
    row$name <- paste0("second", n)
    row$form <- form
    row$basis <- basis
    x$versions <- rbind(x$versions, row)
    x
  }
  growth1 <- old("growth")
  x <- add(x, "growth", "von_bertalanffy", NA)
  growth2 <- max(x$versions$version)
  x <- add(x, "weight", "vector", "age")
  weight2 <- max(x$versions$version)
  x <- add(x, "spawning_potential", "vector", "age")
  spawning1 <- max(x$versions$version)
  x <- add(x, "spawning_potential", "vector", "age")
  spawning2 <- max(x$versions$version)

  x$parameters$log_L1 <- log(c(10, 50))
  x$parameters$log_L2 <- log(c(30, 70))
  x$parameters$log_k <- rep(log(log(2)), 2)
  x$parameters$log_SD1 <- log(0.01)
  x$parameters$log_SD2 <- log(0.01)
  x$parameters$log_CV1 <- x$parameters$log_CV2 <- NULL
  x$constants$A2 <- 3
  x$constants$weight <- c(1, 2, 3, 10, 20, 30)
  x$constants$spawning_potential <- c(0.3, 1, 2, 0.4, 10, 20)
  values <- function(version, parameter, position, index = seq_along(position)) {
    data.frame(version = version, index = as.integer(index), parameter = parameter,
               position = as.integer(position))
  }
  sd_version <- old("growth_variability")
  x$version_values <- rbind(
    x$version_values[!x$version_values$version %in% c(growth1, sd_version), ],
    values(growth1, c("log_L1", "log_L2", "log_k", "A1", "A2"), rep(1, 5), rep(1, 5)),
    values(growth2, c("log_L1", "log_L2", "log_k", "A1", "A2"), c(2, 2, 2, 1, 1), rep(1, 5)),
    values(sd_version, c("log_SD1", "log_SD2"), c(1, 1), c(1, 1)),
    values(weight2, "weight", 4:6, 1:3),
    values(spawning1, "spawning_potential", 1:3),
    values(spawning2, "spawning_potential", 4:6, 1:3))
  second <- x$biology
  second$biology <- 2L
  second$growth <- growth2
  second$weight <- weight2
  second$spawning_potential <- spawning2
  x$biology$spawning_potential <- spawning1
  second$fraction <- x$biology$fraction
  x$biology <- rbind(x$biology, second)
  x$biology$maturity <- x$biology$fecundity <- x$biology$sex_ratio <- NA_integer_
  step2 <- x$events$step == 2L & !is.na(x$events$biology)
  x$events$biology[step2] <- 2L
  x
}

s299s_register <- function(env = parent.frame()) {
  forms <- .opal_forms
  forms$selectivity_length$forms$s299_at_bin <- .opal_form_entry(
    "selectivity", count = "length", engine = function(x, par) par[seq_along(x)])
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

s299s_equal <- function(x, y, tolerance = 1e-9) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}

test_that("growth, weight, spawning potential and selectivity of each step by hand", {
  s299s_register()
  x <- s299s_model()
  # "average": the compositions below are of selected fish. Under "selected" the likelihood
  # applies the curve (R58): the end of this test.
  x$options$length_within_age <- "average"
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)

  # Initial state, all of biology 1. Unfished (1, 1/2, 1/2) per recruit; the youngest does
  # not spawn, so that a recruit gives 0.5 + 1 = 1.5 and R0 = 100. F = log 2 takes half of
  # what fleet f finds: survival 0.5 x (0.8, 0.55, 0.55).
  L <- c(1, 0.4, 0.4 * 0.275 / (1 - 0.275))
  R <- 120 - 30 / (L[2] + 2 * L[3])
  N1 <- R * L
  s299s_equal(r$R0, 100)
  s299s_equal(r$numbers[, 1, 1], N1)
  s299s_equal(r$numbers_unfished[, 1, 1], c(100, 50, 50))
  s299s_equal(r$spawning_output[1], N1[2] + 2 * N1[3])

  # Step 1: index, snapshot and 10 in weight by fleet r.
  w1 <- c(1, 2, 3)
  s299s_equal(r$vulnerable[1], sum(N1 * c(0.1, 0.3, 0.3) * w1) + 1e-6)
  s299s_equal(r$compositions[[1]], N1 * c(0.9, 0.8, 0.8))
  sel1 <- c(0.2, 0.4, 0.4)
  u1 <- 10 / (sum(N1 * sel1 * w1) + 1e-6)
  taken1 <- u1 * sel1 * N1
  s299s_equal(r$harvest_rate[1], u1)
  s299s_equal(r$catch_at_age[[1]], taken1)
  s299s_equal(r$catch[1], sum(taken1 * w1))
  left <- (N1 - taken1) * 0.5
  aged <- c(0, left[1], left[2] + left[3])
  SB2 <- aged[2] + 2 * aged[3]
  R2 <- 120 * SB2 / (30 + SB2)
  N2 <- aged + c(R2, 0, 0)
  s299s_equal(r$spawning_output[2], SB2)
  s299s_equal(r$recruits[1], R2)
  s299s_equal(r$numbers[, 1, 2], N2)

  # Step 2, all of biology 2.
  w2 <- c(10, 20, 30)
  s299s_equal(r$vulnerable[2], sum(N2 * c(0.5, 0.7, 0.7) * w2) + 1e-6)
  s299s_equal(r$compositions[[2]], N2 * c(0.7, 0.6, 0.6))
  sel2 <- c(0.6, 0.8, 0.8)
  u2 <- 200 / (sum(N2 * sel2 * w2) + 1e-6)
  taken2 <- u2 * sel2 * N2
  s299s_equal(r$harvest_rate[2], u2)
  s299s_equal(r$catch_at_age[[2]], taken2)
  s299s_equal(r$catch[2], sum(taken2 * w2))
  left <- (N2 - taken2) * 0.5
  aged <- c(0, left[1], left[2] + left[3])
  SB3 <- 10 * aged[2] + 20 * aged[3]
  s299s_equal(r$spawning_output[3], SB3)
  s299s_equal(r$recruits[2], 120 * SB3 / (30 + SB3))
  s299s_equal(r$cap, c(1, 1))
  s299s_equal(r$penalty, 0)
  # The catch compositions, weighted by catch: fleet r's two steps.
  s299s_equal(r$compositions[[3]], taken1)
  s299s_equal(r$compositions[[4]], taken2)
  # The fish of each age are in one bin, so that only what an accumulator holds changes.
  x$options$length_within_age <- "selected"
  kept <- .opal_engine(x$parameters, x, keep_history = TRUE)
  s299s_equal(unlist(kept$compositions), c(N1, N2, u1 * N1, u2 * N2))
  for (name in c("numbers", "vulnerable", "catch", "harvest_rate", "spawning_output")) {
    s299s_equal(kept[[name]], r[[name]])
  }

  # The share of the youngest class is that of the first biology: 0.3 of 0.3 + 0.5 + 1.
  s299s_equal(.opal_engine_youngest_spawning(x), 0.3 / 1.8)
})
