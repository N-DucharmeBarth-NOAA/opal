# Tests of opal #299 proposed by the Gemini review of 6985d453 (finding S6, 2026-12-24),
# each for mutations that no hand-worked test noticed. Every expected value was worked again
# by hand from the specification before it went in; the working is beside it. Split here by
# what each test says. Where a value or a set-up differs from the review's, the comment says
# so. walk_events() and walk_model() are helper-engine-walk.R's.

s299g_equal <- function(x, y, tolerance = 1e-10) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}
s299g_form <- function(q, f) .opal_form_function(q, f, "engine")
s299g_curves <- function(e) .opal_engine_curves(e$parameters, e)

# Growth -----------------------------------------------------------------------------------

test_that("von Bertalanffy with the SS3 plus group, from the first growth age", {
  skip_on_cran()
  e <- .opal_engine_inputs(engine_config(engine_biology(
    n_age = 2, growth = c(L1 = 20, L2 = 80, k = log(2), A1 = 1, A2 = 2),
    maturity = data.frame(age = 1:2, value = c(0, 1)))))
  e$options$first_growth_age <- 2
  e$options$growth_plus_group <- "ss3_approximation"
  e$constants$A1 <- 2
  e$constants$A2 <- 4
  # exp(-k) = 1/2: from A1 to A2 the curve goes 3/4 of the way to Linf = 20 + 60 / (3/4) = 100.
  # At ages 2 and 3 it is 20 and 20 + 80 / 2 = 60. The oldest class, age 3, is the mean of
  # 60 + j/3 (100 - 60), j = 0 to 3, with weights exp(-0.2 j).
  w <- exp(-0.2 * 0:3)
  s299g_equal(s299g_curves(e)$biology[[1]]$length, c(20, sum(w * (60 + 0:3 / 3 * 40)) / sum(w)))
})

s299g_richards <- function(variability, growth_cv) {
  e <- .opal_engine_inputs(engine_config(engine_biology(
    n_age = 5, growth_form = "richards",
    growth = c(L1 = 40, L2 = 50, k = log(2), b = 2, A1 = 2, A2 = 4),
    growth_variability = variability, growth_cv = growth_cv,
    maturity = data.frame(age = 1:5, value = c(0, 0, 1, 1, 1)))))
  e$options$first_growth_age <- 2
  e$constants$A1 <- 3
  e$constants$A2 <- 5
  e
}
# b = 2, exp(-k) = 1/2: L^2 = 1600 + (2500 - 1600) (1 - 2^-(a - 3)) / (3/4)
# = 1600 + 1200 (1 - 2^(3 - a)): 400, 1600, 2200, 2500 and 2650 at ages 2 to 6.
s299g_L <- c(20, 40, sqrt(2200), 50, sqrt(2650))

test_that("Richards at ages 2 to 6, with an SD that is held outside the reference ages", {
  skip_on_cran()
  e <- s299g_richards("sd", c(0.1, 0.1))
  e$parameters$log_SD1 <- log(2)
  e$parameters$log_SD2 <- log(8)
  b <- s299g_curves(e)$biology[[1]]
  s299g_equal(b$length, s299g_L)
  # 2 up to age 3, 8 from age 5, linear in length between: at 4, 2 + 6 (L - 40) / 10.
  s299g_equal(b$sd, c(2, 2, 2 + 6 * (sqrt(2200) - 40) / 10, 8, 8))
})

test_that("Richards with a CV that is linear in length, and outside the reference ages by the rule", {
  skip_on_cran()
  # The review has CVs of 0.1 and 0.2, which give a CV of -0.1 and an SD of -2 at age 2: the
  # CV form of 0.2.0 goes on below L1. 0.15 and 0.2 keep every SD positive.
  e <- s299g_richards("cv", c(0.15, 0.2))
  e$options$growth_cv_outside <- "line"
  s299g_equal(s299g_curves(e)$biology[[1]]$sd, s299g_L * (0.15 + 0.05 * (s299g_L - 40) / 10))
  # The default preset: 0.15 at age 2, below A1 = 3, and 0.2 at 6, beyond A2 = 5 (#360).
  e$options$growth_cv_outside <- "held"
  s299g_equal(s299g_curves(e)$biology[[1]]$sd,
              s299g_L * c(0.15, 0.15, 0.15 + 0.05 * (s299g_L[3] - 40) / 10, 0.2, 0.2))
})

test_that("growth cessation with an age offset, and its lengths at the reference ages", {
  par <- list(A1 = 3, A2 = 4, log_L0 = log(15), log_rmax = log(10 * log(2)),
              log_k_gc = log(log(2)), t50_gc = 2, growth_age_offset = -1)
  g <- s299g_form("growth", "cessation")(2:5, par, list(first_age = 1, plus_group = "none"))
  # t = age - 1 = 1 to 4; k = log 2 and rmax / k = 10. Eq. 2 of Maunder et al. (2018):
  # L = 15 + 10 (log(1 + 2^-2) - log(1 + 2^(t - 2)) + t log 2)
  #   = 15 + 10 log((5/4) 2^t / (1 + 2^(t - 2))) = 15 + 10 log(5/3, 5/2, 10/3, 4).
  L <- 15 + 10 * log(c(5 / 3, 5 / 2, 10 / 3, 4))
  s299g_equal(g$length, L)
  # Ages 3 and 4 are the 2nd and 3rd of ages 2 to 5.
  expect_equal(g$reference_age, list(3, 4))
  expect_equal(g$reference_length, list(L[2], L[3]), tolerance = 1e-12)
})

# Versions, options and ages of the curves --------------------------------------------------

test_that("the values of a version are taken in the order of their index", {
  skip_on_cran()
  e <- .opal_engine_inputs(engine_config_at_age())
  v <- which(e$versions$quantity == "natural_mortality")
  e$constants$M <- 0.1 * 1:6
  rows <- which(e$version_values$version == v)
  e$version_values[rows, ] <- e$version_values[rev(rows), ]
  s299g_equal(s299g_curves(e)$biology[[1]]$natural_mortality, 0.1 * 1:6)
})

test_that("a form gets its options, the ages of the model and the mean length at age", {
  skip_on_cran()
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "min_age")]] <- 2
  e <- .opal_engine_inputs(cfg)
  forms <- .opal_forms
  forms$natural_mortality$forms$s299_m <- .opal_form_entry(
    "s299_m", options = list(power = numeric()),
    engine = function(x, par, options) {
      stopifnot(!("power" %in% names(par)))
      par$s299_m * x + 0.01 * options$length * options$power
    })
  forms$selectivity_age$forms$s299_cut <- .opal_form_entry(
    "selectivity", options = list(cutoff = numeric()),
    engine = function(x, par, options) as.numeric(x >= options$cutoff) * par[1])
  local_mocked_bindings(.opal_forms = forms)

  # One version of M and one of selectivity become these forms, with a parameter and an
  # option each.
  replace_values <- function(e, v, parameter) {
    e$version_values <- rbind(e$version_values[e$version_values$version != v, ],
                              data.frame(version = v, index = 1L, parameter = parameter,
                                         position = 1L))
    e
  }
  vm <- which(e$versions$quantity == "natural_mortality")
  e$versions$form[vm] <- "s299_m"
  e$parameters$s299_m <- 0.1
  e$constants$power <- 2
  e <- replace_values(e, vm, c("s299_m", "power"))
  vs <- which(e$versions$quantity == "selectivity_length")[1]
  e$versions$quantity[vs] <- "selectivity_age"
  e$versions$form[vs] <- "s299_cut"
  e$versions$basis[vs] <- "age"
  of_vs <- which(e$selectivity$at_length == vs)
  e$selectivity[of_vs, c("at_length", "at_age")] <- c(NA_integer_, vs)
  e$parameters$s299_sel <- 0.8
  e$constants$cutoff <- 5
  e <- replace_values(e, vs, c("s299_sel", "cutoff"))

  curves <- s299g_curves(e)
  # Ages 2 to 7 in the model, and in its growth (#360), so that the mean lengths are those at
  # these ages: L1 = 20 at age 1, L2 = 80 at age 5, k = 0.3 (the review reads them
  # from the engine).
  r <- exp(-0.3)
  L <- 20 + 60 * (1 - r^(1:6)) / (1 - r^4)
  s299g_equal(curves$biology[[1]]$natural_mortality, 0.1 * (2:7) + 0.02 * L)
  s299g_equal(curves$selectivity[[1]][[e$selectivity$selectivity[of_vs]]],
              c(0, 0, 0, 0.8, 0.8, 0.8))
})

# The biology of each step ------------------------------------------------------------------

# Two length bins (midpoints 25 and 75), three ages, M = log 2, B0 150, h 0.6. Biology 1
# (steps 0 and 1): lengths 15 to 35, all in bin 1, where every curve of selectivity is 0;
# weight 1, 2, 3; spawning potential 0.3, 1, 2. Biology 2 (step 2): lengths 65 to 85, all in
# bin 2, selectivity 1; weight 10, 20, 30; spawning potential 0, 10, 20.
s299g_two_biologies <- function() {
  ev <- walk_events(2, list(NULL, list(list(kind = "index", fraction = 0, ref = 1L),
                                       list(kind = "snapshot", fraction = 0, ref = 1L),
                                       list(kind = "removal", fraction = 0))))
  ev$biology[ev$step == 2L] <- 2L
  e <- walk_model(ev,
    removals = data.frame(event = ev$event[ev$step == 2L & ev$kind == "removal"], catch = 700,
                          in_weight = TRUE, selectivity = 2L, accumulator = NA_integer_),
    index = data.frame(selectivity = 12L, in_weight = TRUE), n_accumulator = 1L)$inputs
  e$accumulators$selectivity <- 11L
  # The number of a selectivity is that of its version.
  e$selectivity <- engine_selectivity_table(at_length = c(2L, 11L, 12L))
  e$length_bins <- list(lower = c(0, 50), upper = c(50, 100), mid = c(25, 75))
  e$options <- utils::modifyList(e$options, list(
    first_age = 1, first_growth_age = 1, growth_plus_group = "none",
    spawning_classes = "from_second"))
  e$versions <- data.frame(
    version = 1:12,
    quantity = c("stock_recruit", "selectivity_length", "growth", "growth",
                 "growth_variability", "weight", "weight", "spawning_potential",
                 "spawning_potential", "natural_mortality", "selectivity_length",
                 "selectivity_length"),
    form = c("beverton_holt", "logistic", "von_bertalanffy", "von_bertalanffy", "sd",
             "vector", "vector", "vector", "vector", "vector", "logistic", "logistic"),
    basis = c(NA, "length", NA, NA, NA, "age", "age", "age", "age", "age", "length",
              "length"),
    name = paste0("v", 1:12))
  e$biology <- data.frame(
    biology = 1:2, partition_set = 1L, growth = 3:4, growth_variability = 5L,
    length_weight = NA_integer_, weight = 6:7, natural_mortality = 10L,
    maturity = NA_integer_, fecundity = NA_integer_, sex_ratio = NA_integer_,
    spawning_potential = 8:9)
  # Logistic with a50 at the mean of the bins, 50 (the first value is 0; a logistic curve
  # reads the first two), and a narrow width: 0 at 25, 1 at 75.
  e$parameters <- utils::modifyList(e$parameters, list(
    par_sel = c(0, log(0.01), 0, 0, 50, 25),
    log_L1 = log(c(15, 65)), log_L2 = log(c(35, 85)), log_k = rep(log(log(2)), 2),
    log_SD1 = log(0.01), log_SD2 = log(0.01)))
  e$constants <- list(A1 = c(1, 1), A2 = c(3, 3), w = c(1, 2, 3, 10, 20, 30),
                      sp = c(0.3, 1, 2, 0, 10, 20), M = rep(log(2), 3))
  values <- function(version, index, parameter, position) {
    data.frame(version = version, index = index, parameter = parameter, position = position)
  }
  growth <- c("log_L1", "log_L2", "log_k", "A1", "A2")
  e$version_values <- rbind(
    values(1L, 1L, c("log_B0", "log_h", "log_sigma_r"), 1L),
    values(2L, 1:6, "par_sel", 1:6), values(3L, 1L, growth, 1L), values(4L, 1L, growth, 2L),
    values(5L, 1L, c("log_SD1", "log_SD2"), 1L), values(6L, 1:3, "w", 1:3),
    values(7L, 1:3, "w", 4:6), values(8L, 1:3, "sp", 1:3), values(9L, 1:3, "sp", 4:6),
    values(10L, 1:3, "M", 1:3), values(11L, 1:6, "par_sel", 1:6),
    values(12L, 1:6, "par_sel", 1:6))
  e
}

test_that("the youngest class's share of spawning output is that of the first biology", {
  e <- s299g_two_biologies()
  e$partitions <- data.frame(partition = 1:2)
  e$partition_sets <- list(all = 1:2)
  # Per recruit (1, 1/2, 1/2), half in each partition: output 0.3, 0.5 and 1 of 1.8.
  expect_equal(.opal_engine_youngest_spawning(e), 0.3 / 1.8, tolerance = 1e-12)
})

test_that("index, snapshot, removal and spawning of a step take that step's biology", {
  e <- s299g_two_biologies()
  out <- .opal_engine(e$parameters, e, keep_history = TRUE)
  # Unfished (100, 50, 50) at the start of step 2. In biology 2 the fleet sees
  # 100 x 10 + 50 x 20 + 50 x 30 = 3500 and takes 700: a fifth.
  s299g_equal(out$numbers[, 1, 2], c(100, 50, 50))
  # The age-length key divides by its column sums plus 1e-12 (get_pla(), as in 0.2.0), so
  # that the curve at age is 1 - 1e-12.
  expect_equal(out$vulnerable, 3500 * (1 - 1e-12) + 1e-6, tolerance = 1e-13)
  s299g_equal(out$compositions[[1]], c(100, 50, 50))
  expect_equal(out$catch, 700 * 3500 / (3500 + 1e-6), tolerance = 1e-12)
  # (80, 40, 40) survive as (40, 20, 20) and age to (0, 40, 40): 10 x 40 + 20 x 40.
  expect_equal(out$spawning_output[3], 1200, tolerance = 1e-6)
})

# Initial state, partial walks and accumulators ---------------------------------------------

# Fleets a and b, 2001 to 2003; fleet a has no catch in 2003 (its compositions of that year
# are snapshots under the default preset) and another selectivity block from 2003.
s299g_blocks <- function(preset) {
  d <- engine_data(years = 2001:2003, fleets = c("a", "b"), month = 6L)
  d$catch <- d$catch[!(d$catch$fleet == "a" & d$catch$year == 2003), ]
  cfg <- engine_config(data = d, preset = preset)
  cfg <- engine_quiet(form(cfg, "selectivity_age", form = "logistic"))
  cfg <- engine_quiet(vary(cfg, "selectivity_age", "a", by_blocks(2003)))
  e <- .opal_engine_inputs(engine_quiet(initial_state(cfg, initial_f = c(a = log(2)))))
  r <- e$initial_removals
  v1 <- engine_selectivity_version(e, r$selectivity[r$fleet == "a"])
  vb <- engine_selectivity_version(e, r$selectivity[r$fleet == "b"])
  v2 <- e$versions$version[e$versions$name == "a_2003"]
  set <- function(e, v, par) {
    at <- e$version_values$position[e$version_values$version == v]
    e$parameters$par_sel[at[1:2]] <- par
    e
  }
  # a: 1 at every age in the first block, 0 in the second. b: 1.
  e <- set(e, v1, c(-50, -5))
  e <- set(e, v2, c(50, -5))
  if (length(vb)) e <- set(e, vb, c(-50, -5))
  e
}

test_that("legacy initial F: each fleet reads its own F, the one without has 1e-8", {
  skip_on_cran()
  e <- s299g_blocks("legacy")
  out <- .opal_engine(e$parameters, e, keep_history = TRUE)
  # F = log 2 takes half; b takes 1 - exp(-1e-8); M = 0.2. (The review gives b's selectivity
  # by the engine's own value.)
  expect_equal(out$numbers[2, 1, 1] / out$numbers[1, 1, 1],
               exp(-0.2) * (1 - 0.5 - (1 - exp(-1e-8))), tolerance = 1e-12)
})

test_that("a snapshot takes the selectivity of its own step", {
  skip_on_cran()
  e <- s299g_blocks("default")
  snap <- e$events[e$events$kind == "snapshot" & e$events$step == 3L, ]
  k <- snap$ref[e$accumulators$fleet[snap$ref] == "a"]
  # Fleet a is in its second block, which finds nothing.
  s299g_equal(.opal_engine(e$parameters, e)$compositions[[k]], rep(0, 6))
})

# Model T: two steps, each with one removal of 80 and 1000 fish, deviations of the initial
# ages 2 and 3 in the other order, sigma_r 1 and no bias adjustment; both steps recruit from
# the spawning output of the start.
s299g_lagged <- function() {
  ev <- walk_events(2, list(list(list(kind = "removal", fraction = 0)),
                            list(list(kind = "removal", fraction = 0))))
  m <- walk_model(ev, removals = data.frame(
    event = ev$event[ev$kind == "removal"], catch = c(80, 1000), in_weight = FALSE,
    selectivity = 1L, accumulator = NA_integer_), initial_deviation = c(log(2), log(3)))
  m$inputs$parameters$log_sigma_r <- 0
  m$inputs$initial_ages <- data.frame(age_class = 2:3, deviation = 2:1, bias_adjustment = 0)
  m$inputs$settlement$spawning_record <- c(1L, 1L)
  m
}

test_that("initial deviations by their column, and recruits by their spawning record", {
  m <- s299g_lagged()
  out <- walk_run(m)
  # (100, 50, 50) times (1, 3, 2).
  s299g_equal(out$numbers[, 1, 1], c(100, 150, 100))
  # Spawning output at the start: 150 + 2 x 100 = 350; alpha 120, beta 30.
  s299g_equal(out$recruits, rep(120 * 350 / (30 + 350), 2))
})

test_that("catch not taken names its step in a walk over one step", {
  m <- s299g_lagged()
  st <- .opal_initial_state(m$inputs$parameters, m$inputs, m$curves)
  mult <- .opal_recruitment_multiplier(m$inputs$parameters, m$inputs)
  ev <- m$inputs$events
  first <- .opal_walk(st$state, ev[ev$step <= 1L, ], m$inputs, m$curves, st$stock_recruit, mult)
  only <- m$inputs
  only$events <- ev[ev$step == 2L, ]
  second <- .opal_walk(first$state, only$events, only, m$curves, st$stock_recruit, mult,
                       keep_history = TRUE)
  # 80 of 250 are there to take; 1000 of the 135 of step 2 are not.
  expect_identical(.opal_catch_not_taken(second, only)$step, 2L)
})
