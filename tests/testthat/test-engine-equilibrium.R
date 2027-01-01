# The equilibrium of the new engine at fixed harvest rates (#312): R/engine-equilibrium.R.

eq_model <- function(cfg) {
  # Not through opal_setup(), which refuses partitions until stage 11a.
  inputs <- engine_quiet(.opal_engine_inputs(cfg))
  list(inputs = inputs, parameters = inputs$parameters)
}
# The same by a long run of the engine's own walk over the last model year, again and again, from
# the unfished state, with its catch taken at `rates` and no deviations.
eq_long_run <- function(m, setup, rates, years = 400L) {
  inputs <- m$inputs
  steps <- inputs$steps$step[inputs$steps$year == setup$year]
  events <- inputs$events[inputs$events$step %in% steps &
                            !inputs$events$kind %in% c("index", "snapshot", "terminal"), ]
  inputs$removals$in_weight[] <- TRUE
  inputs$removals$accumulator[] <- NA
  curves <- .opal_engine_curves(m$parameters, inputs)
  inputs$removals$catch[match(setup$removals$event, inputs$removals$event)] <- NA
  inputs$removals$catch[as.integer(rownames(setup$removals))] <- rates
  fixed <- function(N, catch, in_weight, selectivity, selected_weight, mortality, options) {
    H <- Reduce(`+`, Map(`*`, catch, selectivity))
    at_age <- Map(function(u, s) N * (u * s), catch, selectivity)
    list(numbers = N * (1 - H), catch_at_age = at_age, available = at_age,
         catch = unlist(Map(function(u, w) u * sum(N * w), catch, selected_weight)),
         harvest_rate = catch, cap = 1, penalty = 0)
  }
  initial <- .opal_initial_state(m$parameters, inputs, curves)
  state <- initial$state
  records <- inputs$events$ref[inputs$events$kind == "spawning"]
  state$spawning_output <- state$spawning_output_unfished <-
    rep(list(initial$stock_recruit$B0 %||% 1), max(records))
  for (y in seq_len(years)) {
    walk <- .opal_walk(state, events, inputs, curves, initial$stock_recruit,
                       rep(1, nrow(inputs$settlement)), fixed, keep_history = TRUE)
    state <- walk$state
    # Records of the year before, for settlement that comes after the turn of the year.
    of_year <- events$ref[events$kind == "spawning"]
    before <- inputs$events$ref[inputs$events$kind == "spawning" &
                                  inputs$events$step %in% (steps - length(steps))]
    if (length(before) == length(of_year)) state$spawning_output[before] <- state$spawning_output[of_year]
  }
  list(yield = walk$catch[as.integer(rownames(setup$removals))], spawning = walk$spawning_output[of_year],
       numbers = state$numbers)
}

test_that("without fishing the equilibrium is the unfished state, and B0 comes back (R24)", {
  m <- eq_model(s301_config(estimate = "B0"))
  setup <- .opal_equilibrium_setup(m$parameters, m$inputs)
  at <- .opal_equilibrium_at(setup, rep(0, nrow(setup$removals)))
  expect_equal(at$spawning, exp(m$parameters$log_B0), tolerance = 1e-12)
  curves <- .opal_engine_curves(m$parameters, m$inputs)
  initial <- .opal_initial_state(m$parameters, m$inputs, curves)
  expect_equal(at$numbers, initial$state$numbers_unfished, tolerance = 1e-12)
  expect_identical(sum(at$yield), 0)
})

test_that("yield, biomass and MSY of three ages are those worked out by hand", {
  # Survival 0.8, 0.5, 0.6; fecundity 0, 2, 5; weight 1, 3, 4; every age taken alike; h = 0.75.
  cfg <- s301_config(estimate = "B0", units = "t")
  m <- eq_model(cfg)
  setup <- .opal_equilibrium_setup(m$parameters, m$inputs)
  S <- c(0.8, 0.5, 0.6)
  by_hand <- function(u) {
    s <- S * (1 - u)
    n <- c(1, s[1], s[1] * s[2] / (1 - s[3]))
    phi <- sum(n * c(0, 2, 5))
    phi0 <- sum(c(1, 0.8, 0.4 / 0.4) * c(0, 2, 5))
    R0 <- 660 / phi0
    # Beverton-Holt by steepness: R = 4 h R0 B / (B0 (1 - h) + B (5 h - 1)).
    R <- max(0, (4 * 0.75 * R0 * phi - 660 * 0.25) / (phi * 2.75))
    c(yield = u * R * sum(n * c(1, 3, 4)), spawning = R * phi, recruits = R)
  }
  for (u in c(0.05, 0.2, 0.4)) {
    at <- .opal_equilibrium_at(setup, u)
    expect_equal(c(yield = at$yield, spawning = at$spawning, recruits = at$recruits), by_hand(u),
                 tolerance = 1e-10)
  }
  # A rate at which the stock does not maintain itself.
  expect_identical(by_hand(0.9)[["recruits"]], 0)
  expect_identical(.opal_equilibrium_at(setup, 0.9)$yield, 0)
  top <- .opal_equilibrium_maximum(setup, 0.1)
  u <- seq(0, 1, by = 1e-4)
  yields <- vapply(u, function(u) by_hand(u)[["yield"]], 1)
  expect_equal(top$factor * 0.1, u[which.max(yields)], tolerance = 1e-3)
  expect_equal(top$yield, max(yields), tolerance = 1e-6)
  expect_false(top$at_limit)
  # A limit below the best rate is reported.
  low <- .opal_equilibrium_maximum(setup, 0.1, highest = 0.05)
  expect_true(low$at_limit)
  expect_equal(low$factor * 0.1, 0.05, tolerance = 1e-5)
})

test_that("the yield of a fleet with its catch in numbers is in weight too", {
  yield <- function(units) {
    m <- eq_model(s301_config(estimate = "B0", units = units))
    .opal_equilibrium_at(.opal_equilibrium_setup(m$parameters, m$inputs), 0.2)
  }
  # 0.2 of the fish at the start of the year, with weights of 1, 3 and 4.
  expect_equal(yield("numbers")$yield, 0.2 * sum(yield("numbers")$numbers * c(1, 3, 4)), tolerance = 1e-12)
  expect_equal(yield("numbers")$yield, yield("t")$yield, tolerance = 1e-12)
})

test_that("a long run of the engine settles at the same stock and yield", {
  models <- list(annual = engine_config(), opakapaka = setup_legacy_config("opakapaka"),
                 half_years = engine_config(dt = 0.5), parts = names_parts(), late = names_late())
  for (name in names(models)) {
    m <- eq_model(models[[name]])
    setup <- .opal_equilibrium_setup(m$parameters, m$inputs)
    n <- nrow(setup$removals)
    expect_gt(n, 0L)
    # Other rates for each fleet and season, far from the collapse.
    pattern <- 0.03 * (1 + seq_len(n) / n)
    at <- .opal_equilibrium_at(setup, pattern)
    long <- eq_long_run(m, setup, pattern)
    expect_equal(at$yield, long$yield, tolerance = 1e-7, info = name)
    expect_equal(at$spawning, long$spawning, tolerance = 1e-7, info = name)
    expect_equal(at$numbers, long$numbers, tolerance = 1e-7, info = name)
    expect_gt(sum(at$yield), 0)
  }
})

test_that("where 0.2.0's rules hold its equilibrium is the same", {
  # One step a year, fishing before mortality, no spawning in the youngest class; two fleets.
  m <- eq_model(s301_config(estimate = "B0", units = "t", fleets = c("a", "b")))
  setup <- .opal_equilibrium_setup(m$parameters, m$inputs)
  biology <- .opal_engine_curves(m$parameters, m$inputs)$biology[[1]]
  removal <- Filter(function(o) o$kind == "removal", setup$operations)[[1]]
  rows <- function(x) t(vapply(x, as.vector, numeric(3)))
  curve <- setup$stock_recruit
  for (u in c(0.05, 0.3)) {
    old <- .opal_equilibrium(u, c(0.3, 0.7), rows(removal$selectivity),
                             rows(removal$weight) / rows(removal$selectivity),
                             as.vector(biology$natural_mortality), as.vector(biology$spawning_potential),
                             curve$alpha, curve$beta, 1)
    new <- .opal_equilibrium_at(setup, u * c(0.3, 0.7))
    expect_equal(sum(new$yield), old$yield, tolerance = 1e-10)
    expect_equal(new$spawning, old$spawning, tolerance = 1e-10)
    expect_equal(new$recruits, old$recruitment, tolerance = 1e-10)
    expect_equal(as.vector(new$numbers), old$numbers, tolerance = 1e-10)
  }
})
