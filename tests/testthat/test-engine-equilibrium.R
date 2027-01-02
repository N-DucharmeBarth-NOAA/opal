# The equilibrium of the new engine at fixed harvest rates (#312): R/engine-equilibrium.R.

test_that("without fishing the equilibrium is the unfished state, and B0 comes back (R24)", {
  m <- eq_model(s301_config(estimate = "B0"))
  setup <- eq_setup(m)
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
  setup <- eq_setup(m)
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
    .opal_equilibrium_at(eq_setup(m), 0.2)
  }
  # 0.2 of the fish at the start of the year, with weights of 1, 3 and 4.
  expect_equal(yield("numbers")$yield, 0.2 * sum(yield("numbers")$numbers * c(1, 3, 4)), tolerance = 1e-12)
  expect_equal(yield("numbers")$yield, yield("t")$yield, tolerance = 1e-12)
})

test_that("a long run of the engine settles at the same stock and yield", {
  models <- list(annual = engine_config(), opakapaka = setup_legacy_config("opakapaka"),
                 half_years = engine_config(dt = 0.5),
                 quarters = engine_config(engine_biology(
                   growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5), n_age = 24), dt = 0.25), parts = names_parts(), late = names_late())
  for (name in c(names(models), "biology")) {
    m <- if (name == "biology") eq_late() else eq_model(models[[name]])
    setup <- eq_setup(m)
    n <- nrow(setup$removals)
    expect_gt(n, 0L)
    # Other rates for each fleet and season, far from the collapse.
    pattern <- 0.03 * (1 + seq_len(n) / n)
    at <- .opal_equilibrium_at(setup, pattern)
    long <- eq_long_run(m, pattern)
    expect_equal(at$yield, long$yield, tolerance = 1e-7, info = name)
    expect_equal(at$spawning, long$spawning, tolerance = 1e-7, info = name)
    expect_equal(at$numbers, long$numbers, tolerance = 1e-7, info = name)
    expect_gt(sum(at$yield), 0)
  }
})

test_that("the times of events are those of the last step of each season", {
  # Spawning half way through the last year and at its usual time before.
  m <- eq_model(s301_config(estimate = "B0", units = "t"))
  moved <- m$inputs$events$kind == "spawning" & m$inputs$events$step == 5
  expect_identical(sum(moved), 1L)
  usual <- m$inputs$events$fraction[moved]
  m$inputs$events$fraction[moved] <- if (usual == 0.5) 0.25 else 0.5
  at <- function(fished) .opal_equilibrium_at(eq_setup(m, fished), 0.1)
  expect_equal(at(4:5), at(5L), tolerance = 1e-12)
  expect_gt(abs(at(4L)$spawning / at(5L)$spawning - 1), 1e-3)
  # Two seasons, each with its own last step: the part of its mortality that comes before spawning.
  m <- eq_model(engine_config(dt = 0.5))
  for (step in 7:10) {
    m$inputs$events$fraction[m$inputs$events$kind == "spawning" & m$inputs$events$step == step] <-
      c(0.1, 0.9, 0.25, 0.75)[step - 6L]
  }
  before <- now <- numeric()
  for (o in eq_setup(m, eq_steps(m, 2004:2005))$operations) {
    if (o$kind == "survival") now <- c(now, -log(o$factor[1]))
    if (o$kind == "spawning") before <- c(before, sum(now))
    if (o$kind == "ageing") now <- numeric()
  }
  expect_equal(before, 0.2 / 2 * c(0.25, 0.75), tolerance = 1e-12)
})

test_that("where 0.2.0's rules hold its equilibrium is the same", {
  # One step a year, fishing before mortality, no spawning in the youngest class; two fleets.
  m <- eq_model(s301_config(estimate = "B0", units = "t", fleets = c("a", "b")))
  setup <- eq_setup(m)
  biology <- .opal_engine_curves(m$parameters, m$inputs)$biology[[1]]
  rows <- function(x) t(vapply(x, as.vector, numeric(3)))
  curve <- setup$stock_recruit
  for (u in c(0.05, 0.3)) {
    old <- .opal_equilibrium(u, c(0.3, 0.7), rows(setup$selectivity),
                             rows(setup$weight) / rows(setup$selectivity),
                             as.vector(biology$natural_mortality), as.vector(biology$spawning_potential),
                             curve$alpha, curve$beta, 1)
    new <- .opal_equilibrium_at(setup, u * c(0.3, 0.7))
    expect_equal(sum(new$yield), old$yield, tolerance = 1e-10)
    expect_equal(new$spawning, old$spawning, tolerance = 1e-10)
    expect_equal(new$recruits, old$recruitment, tolerance = 1e-10)
    expect_equal(as.vector(new$numbers), old$numbers, tolerance = 1e-10)
  }
})

test_that("a period gives the mean harvest rate at age of each season, and of the biology", {
  # Three years with the rates 0.1, 0.3 and 0.5; one curve, so that the mean rate says all.
  m <- eq_model(s301_config(estimate = "B0", units = "t"))
  rate <- c(0.5, 0.5, 0.1, 0.3, 0.5)
  setup <- eq_setup(m, eq_steps(m, 2003:2005), rate = rate)
  expect_equal(setup$removals$rate, 0.3)
  one <- eq_setup(m, eq_steps(m, 2005), rate = rate)
  expect_equal(.opal_equilibrium_at(setup, 0.2), .opal_equilibrium_at(one, 0.2), tolerance = 1e-12)

  # Half-years: each has its own steps. A removal at another time of the step is one of its own.
  m <- eq_model(engine_config(dt = 0.5))
  e <- match(m$inputs$removals$event, m$inputs$events$event)
  year <- m$inputs$steps$year[match(m$inputs$events$step[e], m$inputs$steps$step)]
  slot <- m$inputs$steps$step_in_year[match(m$inputs$events$step[e], m$inputs$steps$step)]
  rate <- 0.01 * (year - 2000) * slot
  setup <- eq_setup(m, eq_steps(m, 2004:2005), rate = rate)
  by_hand <- tapply(rate[year >= 2004], list(m$inputs$removals$fleet[year >= 2004], slot[year >= 2004]), mean)
  expect_equal(setup$removals$rate, by_hand[cbind(setup$removals$fleet, as.character(setup$removals$slot))])
  # A fleet that fishes in one of the two years has half its rate.
  none <- year == 2005 & m$inputs$removals$fleet == "b"
  half <- m
  half$inputs$removals <- half$inputs$removals[!none, ]
  setup <- eq_setup(half, eq_steps(m, 2004:2005), rate = rep(0.1, sum(!none)))
  expect_equal(setup$removals$rate[setup$removals$fleet == "b"], rep(0.05, sum(setup$removals$fleet == "b")))
})

test_that("curves that change within the period are averaged with the harvest rates as weights", {
  m <- eq_late()
  years <- range(m$inputs$steps$year)
  rate <- 0.02 * seq_len(nrow(m$inputs$removals))
  all <- eq_setup(m, eq_steps(m, seq(years[1], years[2])), rate = rate)
  each <- lapply(seq(years[1], years[2]), function(y) eq_setup(m, eq_steps(m, y), rate = rate))
  of <- function(setup, what, fleet) {
    k <- which(setup$removals$fleet == fleet)
    if (length(k)) setup$removals$rate[k] * setup[[what]][[k]] else 0
  }
  # Here growth does not change, so the weights of the fish taken follow selectivity alone.
  for (fleet in unique(all$removals$fleet)) for (what in c("selectivity", "weight")) {
    expect_equal(of(all, what, fleet),
                 Reduce(`+`, lapply(each, of, what, fleet)) / length(each), tolerance = 1e-12)
  }
  survival <- function(setup) {
    Reduce(`*`, lapply(Filter(function(o) o$kind == "survival", setup$operations), `[[`, "factor"))
  }
  # Mean mortality is the mean of the logs of survival.
  expect_equal(log(survival(all)), Reduce(`+`, lapply(each, function(s) log(survival(s)))) / length(each),
               tolerance = 1e-12)
  # A period of its own for the biology: that of the first year, with the fleets of the last.
  apart <- eq_setup(m, eq_steps(m, years[2]), eq_steps(m, years[1]), rate = rate)
  expect_equal(survival(apart), survival(each[[1]]), tolerance = 1e-12)
  expect_equal(apart$removals, each[[length(each)]]$removals)
  # The curves of the fleets' last year on the fish of the first: here growth is the same.
  expect_equal(apart$selectivity, each[[length(each)]]$selectivity)
  expect_false(isTRUE(all.equal(survival(each[[1]]), survival(each[[length(each)]]))))
})

test_that("biology is the plain average over the steps of its period, the same for all fleets", {
  # Two fleets take every age alike, "a" in the first three years and "b" in the last two, when the fish
  # weigh ten times as much and have other spawning output.
  m <- eq_model(s301_config(estimate = "B0", units = "t", fleets = c("a", "b")))
  i <- m$inputs
  curves <- .opal_equilibrium_curves
  late <- i$events$step >= 4 & !is.na(i$events$biology)
  i$events$biology[late] <- 2L
  i$biology <- rbind(i$biology, transform(i$biology[1, ], biology = 2L))
  m$inputs <- i
  testthat::local_mocked_bindings(.opal_equilibrium_curves = function(parameters, inputs, pairs) {
    out <- curves(parameters, inputs, pairs)
    out$selected_weight[[2]] <- lapply(out$selected_weight[[2]], function(w) if (is.null(w)) w else 10 * w)
    out$biology[[2]]$spawning_potential <- 3 * out$biology[[2]]$spawning_potential
    out
  }, .package = "opal")
  year <- rep(1:5, each = 2)
  rate <- ifelse(i$removals$fleet == "a", year <= 3, year >= 4) * 0.1
  setup <- function(...) eq_setup(m, 1:5, ..., rate = rate)
  both <- setup()
  by_hand <- c(1, 3, 4) * (3 * 1 + 2 * 10) / 5
  for (k in 1:2) expect_equal(as.vector(both$weight[[k]]), by_hand, tolerance = 1e-12)
  expect_equal(both$removals$rate, c(0.06, 0.04))
  spawning <- Filter(function(o) o$kind == "spawning", both$operations)[[1]]$potential
  expect_equal(as.vector(spawning), c(0, 2, 5) * (3 + 2 * 3) / 5, tolerance = 1e-12)
  # The same with the period given, and no jump to a period that is a little shorter.
  expect_identical(setup(1:5), both)
  expect_equal(as.vector(setup(1:4)$weight[[2]]), c(1, 3, 4) * (3 + 10) / 4, tolerance = 1e-12)
})

test_that("the maximum is found near 0 and where the yield has several tops", {
  # The best of a dense grid up to the end of the yield.
  dense <- function(setup, pattern, to, n = 100L) {
    m <- to * seq_len(n) / n
    max(vapply(m, function(m) sum(.opal_equilibrium_at(setup, m * pattern)$yield), 1))
  }
  slow <- c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5)
  check <- function(m, to) {
    setup <- eq_setup(m)
    pattern <- rep(1, nrow(setup$removals))
    top <- .opal_equilibrium_maximum(setup, pattern)
    best <- dense(setup, pattern, to)
    expect_gt(best, 0)
    expect_gte(sum(top$yield), best * (1 - 1e-9))
    expect_lt(sum(top$yield), best * 1.002)
    expect_false(top$at_limit)
    top
  }
  # Steepness at or close to its lower end: the stock lasts only at very low harvest rates.
  check(eq_model(engine_config(engine_biology(growth = slow, steepness = 0.21, n_age = 120), dt = 1 / 12)), 6e-4)
  check(eq_model(engine_config(engine_biology(growth = slow, steepness = 0.2005, n_age = 24), dt = 0.25)), 1e-4)
  annual <- s301_config(estimate = "B0", units = "t")
  annual$parameters$init[annual$parameters$parameter == "steepness"] <- 0.2001
  annual$parameters$lower[annual$parameters$parameter == "steepness"] <- 0.2
  check(eq_model(annual), 2e-4)

  # Two tops, the higher one close to the limit: one fleet takes the old fish, the other those of age 2.
  ages <- 15L
  setup <- list(
    removals = data.frame(slot = 1L, fraction = 0, fleet = c("old", "young"), rate = 1),
    selectivity = list(matrix(as.numeric(1:ages >= 4)), matrix(as.numeric(1:ages == 2))),
    settlement = data.frame(share = 1), record = 1L, share = list(1), dimension = c(ages, 1L), n_spawning = 1L,
    n_step = 1L)
  weight <- c(0.1, 55.5, 15, 16, 17, 18, 20, 25, 35, 50, 80, 150, 300, 600, 1000)
  setup$weight <- lapply(setup$selectivity, `*`, weight)
  potential <- matrix(as.numeric(1:ages >= 3))
  setup$operations <- list(
    list(kind = "spawning", at = 1L, potential = potential), list(kind = "removal", at = 1:2),
    list(kind = "survival", factor = matrix(exp(-0.12), ages)), list(kind = "ageing"),
    list(kind = "settlement", at = 1L))
  unfished <- exp(-0.12 * (1:ages - 1)) / c(rep(1, ages - 1L), 1 - exp(-0.12))
  setup$stock_recruit <- .opal_beverton_holt(par = list(log_B0 = log(1000), log_h = log(0.9999)),
                                             options = list(spawning_per_recruit = sum(unfished * potential)))
  at <- function(m) sum(.opal_equilibrium_at(setup, c(m, m))$yield)
  top <- .opal_equilibrium_maximum(setup, c(1, 1))
  first <- stats::optimise(at, c(0.02, 0.3), maximum = TRUE)
  expect_gt(top$factor, 0.9)
  expect_gt(sum(top$yield), first$objective + 50)
  expect_gte(sum(top$yield), max(vapply(seq(0.9, 1, length.out = 200), at, 1)) * (1 - 1e-9))
})

test_that("recruits are those that enter the stock, and a slow iteration is not taken for the end", {
  m <- eq_model(names_parts())
  setup <- eq_setup(m)
  rates <- rep(0.03, nrow(setup$removals))
  whole <- .opal_equilibrium_at(setup, rates)
  # Each row of settlement in two halves.
  n <- nrow(setup$settlement)
  halves <- setup
  halves$settlement <- setup$settlement[rep(seq_len(n), 2), ]
  halves$record <- rep(setup$record, 2)
  halves$share <- rep(lapply(setup$share, `/`, 2), 2)
  halves$operations <- lapply(setup$operations, function(o) {
    if (o$kind == "settlement") o$at <- c(o$at, o$at + n)
    o
  })
  split <- .opal_equilibrium_at(halves, rates)
  expect_equal(split$numbers, whole$numbers, tolerance = 1e-9)
  expect_equal(sum(split$recruits), sum(whole$recruits), tolerance = 1e-9)

  # Just above the harvest rate at which a quarterly stock ends, recruitment stays 0.
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5), steepness = 0.25, n_age = 24)
  setup <- eq_setup(eq_model(engine_config(bio, dt = 0.25)))
  pattern <- as.numeric(setup$removals$slot == 1)
  recruits <- function(m) sum(.opal_equilibrium_at(setup, m * pattern)$recruits)
  from <- 0.001
  to <- 0.5
  expect_gt(recruits(from), 0)
  for (i in 1:40) if (recruits((from + to) / 2) > 0) from <- (from + to) / 2 else to <- (from + to) / 2
  above <- vapply(to * (1 + 10^-(2:8)), recruits, 1)
  expect_identical(above, rep(0, 7))
  # A draw can have a steepness at which there is no curve.
  for (h in c(0.2, 0.15)) {
    setup$stock_recruit <- .opal_beverton_holt(par = list(log_B0 = 6, log_h = log(h)),
                                               options = list(spawning_per_recruit = 1))
    expect_identical(recruits(0.01), 0)
  }
})
