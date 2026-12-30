# The setting `length_grid_tails` (#304): fish beyond the length grid. "renormalise" cuts the
# lengths of each age at the ends of the grid and rescales them, "accumulate" counts the fish in
# the first and the last bin, as Stock Synthesis. The key itself, the engine with grids that are too
# short at either end, the configuration, and the messages.

# The share of each age in each bin with fish beyond the grid in the end bins, by plain loops.
tails_key <- function(lower, mean, sd, P = pnorm) {
  n <- length(lower)
  key <- matrix(0, n, length(mean))
  for (a in seq_along(mean)) for (i in seq_len(n)) {
    below_top <- if (i == n) 1 else P((lower[i + 1] - mean[a]) / sd[a])
    below_bottom <- if (i == 1) 0 else P((lower[i] - mean[a]) / sd[a])
    key[i, a] <- below_top - below_bottom
  }
  key
}
tails_opal_key <- function(lower, width, mean, sd, tails = "accumulate") {
  .opal_length_key(lower, lower + width, mean, sd, tails)
}
# engine_config() on `count` bins of 10 cm from `start`, without compositions.
tails_config <- function(start, count, tails = "accumulate", bio = engine_biology(), ...) {
  engine_quiet(setting(engine_config(bio, engine_data(compositions = FALSE),
                                     length_bins = c(start = start, width = 10, count = count), ...),
                       "length_grid_tails", tails))
}
# The table edited by hand, without setting().
tails_edited <- function(cfg) {
  cfg$settings$value[cfg$settings$setting == "length_grid_tails"] <- list("accumulate")
  cfg
}
tails_inputs <- function(...) engine_quiet(.opal_engine_inputs(tails_config(...)))
# Mean length and SD at age of engine_biology(): L1 = 20 at age 1, L2 = 80 at age 5, k = 0.3; CV of
# 0.1 and 0.12 at these lengths, on a line between them and beyond.
tails_growth <- function(L1 = 20, L2 = 80) {
  mean <- L1 + (L2 - L1) * (1 - exp(-0.3 * (0:5))) / (1 - exp(-0.3 * 4))
  list(mean = mean, sd = mean * (0.1 + 0.02 * (mean - L1) / (L2 - L1)))
}
# Central differences of `f` at `p`.
tails_slope <- function(f, p, h = 1e-5) {
  vapply(seq_along(p), function(i) {
    up <- down <- p
    up[i] <- p[i] + h
    down[i] <- p[i] - h
    (f(up) - f(down)) / (2 * h)
  }, 1)
}
tails_said <- function(cfg, id, engine = "event_walk") {
  m <- engine_quiet(opal_setup(cfg, engine = engine))$messages
  m[m$id %in% id, ]
}

# The key ------------------------------------------------------------------------------------------

test_that("the end bins hold the fish that Stock Synthesis has in them", {
  # AGE_LENGTH_KEY of two reports of the sandbox's case studies (SS3 3.30, sub-season 1), the first
  # and last bins of 5 cm. ADMB's cumd_norm() is formula 26.2.17 of Abramowitz and Stegun (1964),
  # with an error up to 7.5e-8. With it the report's 6 digits come out; opal has the exact curve.
  cumd_norm <- function(x) {
    t <- 1 / (1 + 0.2316419 * abs(x))
    q <- dnorm(x) * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 +
           t * (-1.821255978 + t * 1.330274429))))
    if (x > 0) 1 - q else q
  }
  mean_length <- function(age, L1, L2, k, A1, A2) {
    L1 + (L2 - L1) * (1 - exp(-k * (age - A1))) / (1 - exp(-k * (A2 - A1)))
  }
  compare <- function(lower, mean, sd, rows, ss3) {
    expect_equal(signif(tails_key(lower, mean, sd, cumd_norm)[rows, ], 6), ss3, tolerance = 1e-12)
    expect_lt(max(abs(tails_opal_key(lower, 5, mean, sd)[rows, ] - ss3)), 1e-6)
    # The other rule is far from it.
    expect_gt(max(abs(tails_opal_key(lower, 5, mean, sd, "renormalise")[rows, ] - ss3)), 1e-3)
  }
  # North Pacific blue shark: age classes 1 (0.5 years, on the line from 5 cm at age 0 to 64.3 cm
  # at age 1) and 20; the CV falls from 0.25 to 0.1.
  mean <- c(5 + (64.3 - 5) / 2, mean_length(19.5, 64.3, 245.2, 0.146, 1, 20))
  sd <- mean * c(0.25, 0.25 - 0.15 * (mean[2] - 64.3) / (245.2 - 64.3))
  compare(seq(5, 300, by = 5), mean, sd, c(1:3, 58:60), cbind(
    c(2.21646e-03, 9.43597e-03, 3.37471e-02, 0, 0, 0),
    c(8.92185e-22, 5.27365e-21, 3.47423e-20, 1.19586e-02, 7.88015e-03, 1.18034e-02)))
  # North Pacific swordfish: ages 8 and 14, a CV of 0.1. 6.1% of age 14 is in the last bin.
  mean <- mean_length(c(8, 14), 80.1, 226.3, 0.246, 0.5, 15)
  compare(seq(10, 260, by = 5), mean, 0.1 * mean, 48:51, cbind(
    c(0.0139650, 0.00844434, 0.00481745, 0.0050249),
    c(0.0540444, 0.04232120, 0.03155210, 0.0606127)))
})

test_that("the key is that of plain loops, and each age sums to 1 without a division", {
  cases <- list(
    list(lower = seq(10, 90, by = 10), width = 10, mean = c(5, 40, 99, 130), sd = c(2, 6, 9, 3)),
    list(lower = c(0, 30, 45, 60), width = c(30, 15, 15, 60), mean = c(-8, 38, 64),
         sd = c(3, 6, 6)),
    # A CV on a line through two ages can make the SD negative; it counts without its sign.
    list(lower = c(10, 20, 30), width = 10, mean = c(5, 25), sd = c(-3, 4)),
    # A grid of two bins and one of one bin.
    list(lower = c(10, 20), width = 10, mean = c(5, 25), sd = c(3, 4)),
    list(lower = 10, width = 10, mean = c(5, 15, 900), sd = c(3, 4, 4)))
  for (x in cases) {
    key <- tails_opal_key(x$lower, x$width, x$mean, x$sd)
    expect_equal(key, tails_key(x$lower, x$mean, abs(x$sd)), tolerance = 1e-14)
    expect_true(all(key >= 0))
    expect_lt(max(abs(colSums(key) - 1)), 3e-16)
  }
})

test_that("nothing is missing or jumps when an age leaves the grid at either end", {
  lower <- seq(30, 80, by = 10)
  first_and_last <- function(mean) {
    vapply(mean, function(m) tails_opal_key(lower, 10, m, 4)[c(1, 6), 1], numeric(2))
  }
  # Far beyond an end every fish is in that bin, and not a number is lost.
  far <- first_and_last(c(-1e6, -200, 0, 500, 1e6))
  expect_identical(far, cbind(c(1, 0), c(1, 0), c(1, 0), c(0, 1), c(0, 1)))
  # From -100 to 250 cm in steps of 0.1 cm (1/40 SD) a share changes by at most 0.4 / 40.
  mean <- seq(-100, 250, by = 0.1)
  shares <- first_and_last(mean)
  expect_true(all(is.finite(shares)))
  expect_lt(max(abs(diff(t(shares)))), 0.4 / 40)
  expect_true(all(diff(shares[1, ]) <= 0))
  expect_true(all(diff(shares[2, ]) >= 0))
  # The derivative of a sum over the key, on the tape, is that of the formula at every length: the
  # sum over the inner edges of the density there times the step of the weight.
  weight <- (lower + 5)^2
  total <- RTMB::MakeTape(function(m) {
    sum(tails_opal_key(lower, 10, m, 4)[, 1] * weight)
  }, 50)
  slope <- total$jacfun()
  for (m in c(-1e4, -30, 5, 29, 45, 81, 100, 160, 1e4)) {
    expect_equal(as.numeric(slope(m)), sum(dnorm(lower[-1], m, 4) * diff(weight)),
                 tolerance = 1e-10)
  }
})

test_that("an SD of 0 gives numbers and slopes, and a larger one is not changed", {
  lower <- c(20, 40, 60)
  # With means below, in and above a bin, and on the edges.
  expect_identical(tails_opal_key(lower, 20, c(30, 50, 90), c(0, 0, 0)), diag(3))
  expect_identical(tails_opal_key(lower, 20, c(40, 60), c(0, 0)),
                   cbind(c(0.5, 0.5, 0), c(0, 0.5, 0.5)))
  for (mean in c(30, 40, 50)) {
    total <- RTMB::MakeTape(function(p) sum(tails_opal_key(lower, 20, p[1], p[2]) * c(1, 2, 4)),
                            c(mean, 1))
    expect_identical(total(c(mean, 0)), sum(tails_opal_key(lower, 20, mean, 0) * c(1, 2, 4)))
    expect_true(all(is.finite(total$jacobian(c(mean, 0)))))
    expect_identical(as.numeric(total$jacobian(c(mean, 0)))[2], 0)
  }
  for (sd in c(1e-6, 0.1, 1 / 3, 7, 1e5)) {
    expect_identical(tails_opal_key(lower, 20, 45, sd)[, 1],
                     diff(c(0, pnorm((c(40, 60) - 45) / sd), 1)))
  }
})

test_that("the engine stops without a rule for its keys", {
  e <- tails_inputs(10, 9)
  for (tails in list(NULL, "drop")) {
    e$options["length_grid_tails"] <- list(tails)
    expect_error(.opal_engine_check(e), "length_grid_tails is missing or unknown", fixed = TRUE)
  }
})

test_that("\"renormalise\" is get_pla() to the last bit, and there is no third rule", {
  lower <- seq(10, 90, by = 10)
  mean <- c(5, 40, 99, 130)
  sd <- c(2, 6, 9, 3)
  expect_identical(tails_opal_key(lower, 10, mean, sd, "renormalise"),
                   get_pla(lower, lower + 10, mean, sd))
  expect_error(tails_opal_key(lower, 10, mean, sd, "drop"), "unknown length_grid_tails \"drop\"",
               fixed = TRUE)
  # On a grid that holds all fish the two agree.
  expect_equal(tails_opal_key(seq(-100, 300, by = 10), 10, c(40, 90), c(5, 9)),
               tails_opal_key(seq(-100, 300, by = 10), 10, c(40, 90), c(5, 9), "renormalise"),
               tolerance = 1e-10)
})

# The engine -------------------------------------------------------------------------------------

test_that("the walk and the compositions agree with a count of every class of fish", {
  # The model and the count by loops of R58, on bins that miss much of the ages at both ends: mean
  # lengths of 38, 53 and 64 cm, an SD of 6. Lengths decide on the catch, the weight taken, the
  # index and both kinds of composition; growth changes in step 2.
  s58_register()
  biology <- list(list(L1 = 38, L2 = 64, k = 0.4, sd = 6, a = 2e-5, b = 3),
                  list(L1 = 34, L2 = 70, k = 0.4, sd = 7, a = 2e-5, b = 3))
  for (tails in c("accumulate", "renormalise")) for (selected in c(TRUE, FALSE)) {
    m <- s58_case(edges = c(40, 45, 52, 58, 62), biology = biology, tails = tails)
    x <- s58_model(m, if (selected) "selected" else "average")
    w <- s58_engine(x)
    r <- s58_reference(m, selected)
    of <- function(name) as.numeric(unlist(w[[name]]))
    expect_equal(of("numbers"), unlist(r$numbers), tolerance = 1e-10)
    expect_equal(of("vulnerable"), r$vulnerable, tolerance = 1e-10)
    expect_equal(of("harvest_rate"), r$rate, tolerance = 1e-10)
    expect_equal(unlist(s58_proportions(x, w)), unlist(s58_expected(r$samples)),
                 tolerance = 1e-10)
    expect_equal(s58_terms(x)[names(s58_nll(m, selected))], s58_nll(m, selected),
                 tolerance = 1e-10)
  }
})

test_that("weight, maturity, M and selectivity at length are those of the end bins' middle", {
  # Bins from 40 to 70 cm: ages 1 (20 cm) and 2 (42 cm) reach below, 5 and 6 (80, 87 cm) above.
  at_length <- function(value) data.frame(length = c(45, 55, 65), value = value)
  bio <- engine_biology(maturity = at_length(c(0.1, 0.5, 0.9)), weight = at_length(c(1, 2, 4)),
                        natural_mortality = at_length(c(0.5, 0.3, 0.2)))
  g <- tails_growth()
  results <- lapply(c(accumulate = "accumulate", renormalise = "renormalise"), function(tails) {
    e <- tails_inputs(40, 3, tails, bio)
    x <- .opal_engine_curves(e$parameters, e, with_maturity = TRUE)
    b <- x$biology[[1]]
    list(key = b$key[[1]]$value, weight = c(b$weight), M = .opal_engine_mortality_at_start(e)[[1]],
         maturity = c(b$maturity), spawning = c(b$spawning_potential),
         selectivity = c(x$selectivity[[1]][[1]]),
         curve = x$selectivity_at_length[[1]][[1]]$value)
  })
  key <- tails_key(c(40, 50, 60), g$mean, g$sd)
  renormalised <- key
  for (a in 1:6) {
    inside <- pnorm(70, g$mean[a], g$sd[a]) - pnorm(40, g$mean[a], g$sd[a])
    renormalised[1, a] <- pnorm(50, g$mean[a], g$sd[a]) - pnorm(40, g$mean[a], g$sd[a])
    renormalised[3, a] <- pnorm(70, g$mean[a], g$sd[a]) - pnorm(60, g$mean[a], g$sd[a])
    renormalised[, a] <- renormalised[, a] / (inside + 1e-12)
  }
  by_age <- function(key, value) vapply(1:6, function(a) sum(key[, a] * value), 1)
  expect_equal(results$accumulate$key, key, tolerance = 1e-12)
  expect_equal(results$renormalise$key, renormalised, tolerance = 1e-9)
  for (r in results) {
    expect_equal(r$weight, by_age(r$key, c(1, 2, 4)), tolerance = 1e-12)
    expect_equal(r$M, by_age(r$key, c(0.5, 0.3, 0.2)), tolerance = 1e-12)
    expect_equal(r$maturity, by_age(r$key, c(0.1, 0.5, 0.9)), tolerance = 1e-12)
    # Fecundity is 1 here, and age 1 does not spawn in the step in which it recruits.
    expect_equal(r$spawning, c(0, by_age(r$key, c(0.1, 0.5, 0.9))[-1]), tolerance = 1e-12)
    expect_equal(r$selectivity, by_age(r$key, r$curve), tolerance = 1e-12)
  }
  # Age 1 is 10 SD below the grid: it has the values of the first bin, or almost none.
  expect_equal(results$accumulate$weight[1], 1, tolerance = 1e-12)
  expect_equal(results$accumulate$M[1], 0.5, tolerance = 1e-12)
  expect_lt(results$renormalise$M[1], 1e-6)
  # Nearly all of age 6 is above it: the last bin's.
  expect_equal(results$accumulate$weight[6], 4, tolerance = 0.03)
})

test_that("each partition has the key of its own growth", {
  g <- list(tails_growth(20, 80), tails_growth(30, 95))
  cfg <- partition(tails_config(40, 3), sex = c("female", "male"))
  cfg <- engine_quiet(vary(cfg, "growth", by = by_partitions("male")))
  male <- cfg$parameters$version %in% "base_male"
  cfg$parameters$init[male & cfg$parameters$parameter == "growth_L1"] <- 30
  cfg$parameters$init[male & cfg$parameters$parameter == "growth_L2"] <- 95
  e <- engine_quiet(.opal_engine_inputs(cfg))
  keys <- .opal_engine_curves(e$parameters, e)$biology[[1]]$key
  expect_length(keys, 2L)
  for (k in keys) {
    own <- g[[k$partitions]]
    expect_equal(k$value, tails_key(c(40, 50, 60), own$mean, own$sd), tolerance = 1e-10)
  }
})

test_that("growth can be estimated on a grid that is too short at both ends", {
  data <- engine_data()
  l <- data$compositions
  # Counts of the lengths beyond 40 to 70 cm are in the end bins, as the setting has them.
  l$bin_lower <- pmin(pmax(l$bin_lower, 40), 60)
  l$bin_upper <- l$bin_lower + 10
  bin <- paste(l$fleet, l$year, l$bin_lower)
  l$count <- as.numeric(ave(l$count, bin, FUN = sum))
  data$compositions <- l[!duplicated(bin), ]
  data <- engine_quiet(opal_data(data))
  cfg <- engine_config(data = data, length_bins = c(start = 40, width = 10, count = 3))
  cfg <- engine_quiet(setting(cfg, "length_grid_tails", "accumulate"))
  cfg$parameters$estimate[cfg$parameters$parameter %in% c(
    "growth_L1", "growth_L2", "growth_k", "growth_cv_1", "growth_cv_2")] <- TRUE
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <- 5000
  s <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
  o <- opal_rtmb(engine_quiet(opal_build(opal_obj(s))))
  p <- o$par
  growth <- names(p) %in% c("log_L1", "log_L2", "log_k", "log_CV1", "log_CV2")
  expect_identical(sum(growth), 5L)
  expect_equal(as.numeric(o$gr(p)), tails_slope(o$fn, p), tolerance = 1e-5)
  expect_true(all(o$gr(p)[growth] != 0))
  # With all fish below the grid, then above it, there is still a value and a gradient.
  for (L in list(c(2, 10), c(200, 300))) {
    q <- p
    q[names(q) == "log_L1"] <- log(L[1])
    q[names(q) == "log_L2"] <- log(L[2])
    expect_true(is.finite(o$fn(q)))
    expect_true(all(is.finite(o$gr(q))))
  }
})

# The configuration ------------------------------------------------------------------------------

test_that("both presets renormalise, and so does a configuration without the setting", {
  value <- function(cfg) cfg$settings$value[cfg$settings$setting == "length_grid_tails"]
  for (preset in c("default", "legacy")) {
    cfg <- engine_config(preset = preset)
    expect_identical(value(cfg), list("renormalise"))
    e <- engine_quiet(.opal_engine_inputs(cfg))
    expect_identical(e$options$length_grid_tails, "renormalise")
    # Written before the setting existed.
    cfg$settings <- cfg$settings[cfg$settings$setting != "length_grid_tails", ]
    s <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
    expect_identical(s$engine_inputs$options$length_grid_tails, "renormalise")
    expect_false("setup_length_grid_tails" %in% s$messages$id)
    expect_false(is.null(setup_quiet(cfg)$inputs))
  }
  # The user's value comes first, under both.
  for (preset in c("default", "legacy")) {
    e <- tails_inputs(10, 9, preset = preset)
    expect_identical(e$options$length_grid_tails, "accumulate")
  }
  # One value, of the two that exist, for all fleets.
  cfg <- engine_config()
  cfg$settings$value[cfg$settings$setting == "length_grid_tails"] <- list("drop")
  e <- setup_error(cfg)
  expect_match(conditionMessage(e), "length_grid_tails", fixed = TRUE)
  expect_match(conditionMessage(e), "accumulate", fixed = TRUE)
  expect_error(setting(engine_config(), "length_grid_tails", "accumulate", target = "a"))
})

test_that("a saved model keeps the setting", {
  file <- withr::local_tempfile(fileext = ".rds")
  x <- engine_quiet(opal_build(opal_obj(opal_setup(tails_config(10, 9), engine = "event_walk"))))
  opal_save(x, file)
  y <- engine_quiet(opal_read(file))
  expect_identical(y$engine_inputs$options$length_grid_tails, "accumulate")
  expect_identical(opal_rtmb(y)$fn(), opal_rtmb(x)$fn())
  # One made before the setting existed, so without it in both places, is not run by guess; the
  # way out in the error works, and renormalises as then.
  x$config$settings <- x$config$settings[x$config$settings$setting != "length_grid_tails", ]
  x$engine_inputs$options$length_grid_tails <- NULL
  x$model$signature <- "another"
  e <- suppressWarnings(expect_error(opal_build(.opal_obj_seal(x)),
                                     class = "opal_engine_inputs_changed"))
  expect_match(conditionMessage(e), "opal_setup(x$config, engine = \"event_walk\")", fixed = TRUE)
  again <- engine_quiet(opal_build(opal_obj(opal_setup(x$config, engine = "event_walk"))))
  expect_identical(again$engine_inputs$options$length_grid_tails, "renormalise")
})

test_that("the summary shows the setting when it is not the preset's", {
  shown <- function(cfg) "length_grid_tails" %in% summary(cfg)$settings$setting
  expect_false(shown(engine_config()))
  expect_true(shown(tails_config(10, 9)))
  # A preset that does not exist is for opal_setup() to name; print() and summary() go on.
  cfg <- engine_config()
  cfg$settings$value[cfg$settings$setting == "preset"] <- list("other")
  expect_false(shown(cfg))
  expect_output(print(cfg), "opal_config")
})

test_that("what opal calculates with a key at setup goes by the setting", {
  # Bins from 40 to 70 cm. Weight is 1e-5 L^3 at the middles.
  g <- tails_growth()
  key <- tails_key(c(40, 50, 60), g$mean, g$sd)
  weight <- vapply(1:6, function(a) sum(key[, a] * 1e-5 * c(45, 55, 65)^3), 1)
  numbers <- exp(-0.2 * (0:5))
  numbers[6] <- numbers[6] / (1 - exp(-0.2))
  biomass <- function(tails) .opal_per_recruit(tails_config(40, 3, tails))$biomass
  expect_equal(biomass("accumulate"), sum(numbers * weight), tolerance = 1e-10)
  expect_gt(abs(biomass("renormalise") / biomass("accumulate") - 1), 0.01)
  # Fecundity comes from the weight at length, and goes to age when there are as many bins as ages:
  # by the rule of the preset, here "accumulate". It is spawning biomass by that rule only.
  local_mocked_bindings(.opal_preset_length_grid_tails = c(default = "accumulate",
                                                           legacy = "renormalise"))
  cfg <- engine_config(engine_biology(fecundity = NULL), engine_data(compositions = FALSE),
                       length_bins = c(start = 40, width = 5, count = 6))
  fecundity <- cfg$parameters$init[cfg$parameters$parameter == "fecundity"]
  expect_equal(fecundity, colSums(tails_key(seq(40, 65, by = 5), g$mean, g$sd) *
                                    1e-5 * seq(42.5, 67.5, by = 5)^3), tolerance = 1e-10)
  expect_true(.opal_spawning_is_biomass(cfg))
  other <- cfg
  other$settings$value[other$settings$setting == "length_grid_tails"] <- list("renormalise")
  expect_false(.opal_spawning_is_biomass(other))
})

test_that("a default fecundity at age follows the setting", {
  # As many bins as ages, so that opal_config() writes the weight at age as fecundity.
  config <- function(preset, fecundity = NULL) {
    engine_config(engine_biology(fecundity = fecundity), engine_data(compositions = FALSE),
                  length_bins = c(start = 40, width = 5, count = 6), preset = preset)
  }
  accumulate <- function(cfg) engine_quiet(setting(cfg, "length_grid_tails", "accumulate"))
  fecundity <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "fecundity"]
  id <- "setup_fecundity_length_grid_tails"
  for (preset in c("default", "legacy")) {
    old <- config(preset)
    cfg <- accumulate(old)
    e <- engine_quiet(.opal_engine_inputs(cfg))
    weight <- .opal_engine_curves(e$parameters, e)$biology[[1]]$weight
    expect_equal(fecundity(cfg), c(weight), tolerance = 1e-10)
    expect_gt(max(abs(fecundity(cfg) / fecundity(old) - 1)), 0.01)
    expect_identical(nrow(tails_said(cfg, id)), 0L)
    # And back.
    expect_equal(fecundity(setting(cfg, "length_grid_tails", "renormalise")), fecundity(old),
                 tolerance = 1e-12)
    # An edit of the table leaves it; setup says so, and what it says to do works.
    edited <- tails_edited(old)
    expect_message(suppressWarnings(opal_setup(edited, engine = "event_walk")),
                   "cfg <- setting(cfg, \"length_grid_tails\", \"accumulate\")", fixed = TRUE,
                   class = "opal_setup_fecundity_length_grid_tails")
    expect_identical(fecundity(accumulate(edited)), fecundity(cfg))
  }
  # Fecundity that the user gave or edited stays, and nothing is said.
  given <- config("default", data.frame(age = 1:6, value = 1:6))
  edited <- config("default")
  last <- which(edited$parameters$parameter == "fecundity")[6]
  edited$parameters$init[last] <- 2 * edited$parameters$init[last]
  for (cfg in list(given, edited)) {
    expect_identical(fecundity(accumulate(cfg)), fecundity(cfg))
    expect_identical(nrow(tails_said(accumulate(cfg), id)), 0L)
  }
  # So does one that the user gave with the values of the default.
  same <- config("default")
  same <- engine_quiet(parameter_values(same, "fecundity", init = fecundity(same)))
  expect_identical(fecundity(accumulate(same)), fecundity(same))
  # The rows of the table can be in any order.
  cfg <- config("default")
  rows <- which(cfg$parameters$parameter == "fecundity")
  mixed <- cfg
  mixed$parameters[rows, ] <- cfg$parameters[rows[c(4, 1, 6, 2, 5, 3)], ]
  p <- accumulate(mixed)$parameters[rows, ]
  expect_identical(p$init[order(p$index)], fecundity(accumulate(cfg)))
  # After a change of growth, here by another setting or multipliers of k, it is left alone.
  for (cfg in list(engine_quiet(setting(config("default"), "growth_plus_group",
                                        "ss3_approximation")),
                   engine_multipliers(config("default")))) {
    expect_identical(fecundity(accumulate(cfg)), fecundity(cfg))
  }
  # At length (other numbers of bins and ages) it does not depend on the key.
  cfg <- engine_config(engine_biology(fecundity = NULL))
  expect_identical(accumulate(cfg)$parameters, cfg$parameters)
})

test_that("a default fecundity that is not used is left alone, and one in use is found", {
  config <- function() {
    engine_config(engine_biology(fecundity = NULL), engine_data(compositions = FALSE),
                  length_bins = c(start = 40, width = 5, count = 6))
  }
  id <- "setup_fecundity_length_grid_tails"
  # With a spawning potential nothing reads fecundity.
  cfg <- engine_quiet(form(config(), "spawning_potential", form = "vector", basis = "age"))
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "spawning_potential", "spawning_potential", 1:6, 1, version = "base", index = 1:6))
  expect_identical(nrow(tails_said(tails_edited(cfg), id)), 0L)
  expect_identical(nrow(tails_said(tails_edited(config()), id)), 1L)
  # A second version that nothing uses does not hide the one in use, and stays.
  cfg <- config()
  unused <- function(table) {
    rows <- table[table$quantity == "fecundity", ]
    rows$version <- "unused"
    rbind(table, rows)
  }
  cfg$parameters <- unused(cfg$parameters)
  cfg$versions <- unused(cfg$versions)
  new <- engine_quiet(setting(cfg, "length_grid_tails", "accumulate"))$parameters
  of <- function(p, version) p$init[p$parameter == "fecundity" & p$version == version]
  expect_identical(of(new, "base"),
                   of(setting(config(), "length_grid_tails", "accumulate")$parameters, "base"))
  expect_identical(of(new, "unused"), of(cfg$parameters, "unused"))
})

test_that("an imported fecundity at age is never taken for the default", {
  inp <- opaka_quickstart_inputs()
  p <- inp$parameters
  import <- function(tails) {
    d <- inp$data
    d$growth_plus_group_adjust <- FALSE
    mean <- get_growth(d$n_age, d$A1, d$A2, exp(p$log_L1), exp(p$log_L2), p$log_k)
    sd <- get_sd_at_age(mean, exp(p$log_L1), exp(p$log_L2), p$log_CV1, p$log_CV2)
    lower <- d$len_bin_start + (seq_len(d$n_len) - 1) * d$len_bin_width
    weight <- d$lw_a * (lower + d$len_bin_width / 2)^d$lw_b
    d$fecundity <- c(t(tails_opal_key(lower, d$len_bin_width, mean, sd, tails)) %*% weight)
    engine_quiet(opal_from_legacy(d, list(first_year = 1949, dt = 1), p, inp$map))
  }
  fecundity <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "fecundity"]
  # Values by the other rule than the configuration has, and by the same.
  cfg <- import("accumulate")
  expect_identical(nrow(tails_said(cfg, "setup_fecundity_length_grid_tails")), 0L)
  cfg <- import("renormalise")
  new <- engine_quiet(setting(cfg, "length_grid_tails", "accumulate"))
  expect_identical(fecundity(new), fecundity(cfg))
  # Nor with as many bins as ages: what counts is that it was imported.
  cfg <- engine_config(engine_biology(fecundity = NULL), engine_data(compositions = FALSE),
                       length_bins = c(start = 40, width = 5, count = 6), preset = "legacy")
  cfg$legacy <- list()
  expect_null(.opal_fecundity_of_other_tails(tails_edited(cfg)))
  cfg$legacy <- NULL
  expect_length(.opal_fecundity_of_other_tails(tails_edited(cfg))$rows, 6)
})

# Messages ---------------------------------------------------------------------------------------

test_that("the engine of 0.2.0 refuses \"accumulate\", and the way out works", {
  cfg <- tails_config(10, 9)
  expect_message(suppressWarnings(setup <- opal_setup(cfg)),
                 "cannot build it: the setting length_grid_tails = \"accumulate\". It needs the new engine: opal_setup(cfg, engine = \"event_walk\").",
                 fixed = TRUE, class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_error(opal_obj(setup), "length_grid_tails = \"accumulate\"", fixed = TRUE,
               class = "opal_setup_inputs_unavailable")
  new <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
  expect_false("setup_new_engine_only" %in% new$messages$id)
  expect_true(is.finite(opal_rtmb(engine_quiet(opal_build(opal_obj(new))))$fn()))
  # Nor under the legacy preset, whose own value it runs.
  expect_null(setup_quiet(tails_config(10, 9, preset = "legacy"))$inputs)
  expect_false(is.null(setup_quiet(tails_config(10, 9, "renormalise", preset = "legacy"))$inputs))
})

test_that("setup says when the setting is not the preset's", {
  cfg <- tails_config(10, 9)
  expect_message(suppressWarnings(opal_setup(cfg, engine = "event_walk")), paste(
    "Fish shorter than 10 cm are counted in the first length bin and fish longer than 100 cm in the",
    "last (length_grid_tails = \"accumulate\"; the default preset has \"renormalise\")."),
    fixed = TRUE, class = "opal_setup_length_grid_tails")
  id <- "setup_length_grid_tails"
  expect_identical(nrow(tails_said(tails_config(10, 9, "renormalise"), id)), 0L)
  expect_match(tails_said(tails_config(10, 9, preset = "legacy"), id)$text, "the legacy preset has")
  # Without length bins there is nothing to say.
  at_age <- engine_quiet(setting(engine_config_at_age(), "length_grid_tails", "accumulate"))
  expect_identical(nrow(tails_said(at_age, id)), 0L)
  # The other way round, should a preset have "accumulate".
  local_mocked_bindings(.opal_preset_length_grid_tails = c(default = "accumulate",
                                                           legacy = "renormalise"))
  expect_match(tails_said(tails_config(10, 9, "renormalise"), id)$text, paste(
    "The lengths of each age are cut at 10 cm and 100 cm, the ends of the length grid, and",
    "rescaled (length_grid_tails = \"renormalise\"; the default preset has \"accumulate\")."),
    fixed = TRUE)
  expect_identical(nrow(tails_said(tails_config(10, 9), id)), 0L)
})

test_that("a grid that is too short: the message says what becomes of longer fish", {
  # The oldest age is 86.7 cm with an SD of 10.6.
  said <- function(...) tails_said(tails_config(...), "setup_bins_grid_short")$text
  start <- "The model length grid ends at 70 cm, below 107.9 cm \\(mean length \\+ 2 SD of the oldest age\\); "
  expect_match(said(10, 6, "renormalise"),
               paste0(start, "length-at-age is renormalised over the grid \\(no plus bin\\)\\."))
  expect_match(said(10, 6), paste0(
    start, "longer fish are counted in the last length bin, with the values at length of its",
    " middle\\. Extend the grid with opal_config\\(length_bins = \\)\\."))
  # The advice works.
  expect_length(said(10, 11), 0L)
})

test_that("M by length: an age off the grid has that of the end bin, which is said, not refused", {
  # M falls from 0.4 in the first bin to 0.2 in the last.
  config <- function(tails, start, count, m = seq(0.4, 0.2, length.out = count), ...) {
    engine_mortality_at_length(tails_config(start, count, tails, ...), m)
  }
  id <- "setup_mortality_length_bins"
  # Bins from 50 cm: age 1 (20 cm, SD 2) is 15 SD below.
  expect_s3_class(tryCatch(engine_quiet(opal_setup(config("renormalise", 50, 6), "event_walk")),
                           opal_setup_errors = identity), "opal_setup_mortality_length_bins")
  m <- tails_said(config("accumulate", 50, 6), id)
  expect_identical(m$kind, "message")
  expect_match(m$text, "Natural mortality is given by length, and an age class with almost no fish within the length bins (50 to 110) gets that of the bin at the end: the first for age class 1 (mean length 20). Start the length bins lower, or give M by age.", fixed = TRUE)
  # Bins from 0 to 20 cm: ages 4 to 6 (71 cm and more) are above, and all are named.
  m <- tails_said(config("accumulate", 0, 2), id)
  expect_match(m$text, "the last for age class 4 (mean length", fixed = TRUE)
  expect_match(m$text, "the last for age class 6 (mean length", fixed = TRUE)
  expect_match(m$text, "End the length bins higher, or give M by age.", fixed = TRUE)
  # Under the legacy preset it is the same message, not the warning about opal 0.2.0.
  legacy <- tails_said(config("accumulate", 50, 6, preset = "legacy"), id)
  expect_identical(legacy$kind, "message")
  expect_match(legacy$text, "gets that of the bin at the end: the first for age class 1",
               fixed = TRUE)
  # Nothing to say when M is the same in every bin.
  expect_identical(nrow(tails_said(config("accumulate", 50, 6, 0.2), id)), 0L)
  # The advice works, and the checks of M itself still run.
  expect_identical(nrow(tails_said(config("accumulate", 10, 10), id)), 0L)
  zero <- config("accumulate", 0, 2, c(0.4, -0.1))
  e <- tryCatch(engine_quiet(opal_setup(zero, "event_walk")), opal_setup_errors = identity)
  expect_match(conditionMessage(e), "Natural mortality at the terminal age is -0.1", fixed = TRUE)
})
