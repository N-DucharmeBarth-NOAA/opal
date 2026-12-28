# Spec tests of ENGINE-SPEC R58: selectivity at length keeps its curve within an age.
# Written from the spec, before the code. The models and the reference in plain R are in
# helper-spec-length-within-age.R. `options$length_within_age` is "selected" (default
# preset) or "average" (legacy preset, 0.2.0's rule).

s58_equal <- function(x, y, tolerance = 1e-9, label = NULL) {
  expect_equal(as.numeric(unlist(x)), as.numeric(unlist(y)), tolerance = tolerance,
               label = label)
}
# Every result of the walk and every expected composition against the reference.
s58_compare <- function(m, value, label = value) {
  x <- s58_model(m, value)
  w <- s58_engine(x)
  r <- s58_reference(m, value == "selected")
  same <- function(x, y, what) s58_equal(x, y, label = paste(label, what))
  same(w$numbers, r$numbers, "numbers")
  same(w$spawning_output, r$spawning, "spawning output")
  same(w$vulnerable, r$vulnerable, "index quantity")
  same(w$harvest_rate, r$rate, "harvest rate")
  same(w$catch, r$catch, "catch")
  same(w$catch_at_age, r$catch_at_age, "catch at age")
  same(s58_proportions(x, w), s58_expected(r$samples), "compositions")
  # The reference has no cap: it must not act here.
  same(w$cap, rep(1, length(w$cap)), "cap")
  s58_equal(s58_terms(x)[names(s58_nll(m, TRUE))], s58_nll(m, value == "selected"),
            label = paste(label, "likelihood"))
  invisible(list(x = x, walk = w, reference = r))
}

# By hand ----------------------------------------------------------------------------------

# Bins 0-20-40-50-70, middles 10, 30, 45, 60. Mean lengths 20, 40 and 50 (L1 20, L2 50,
# k = log 2) with an SD of 0.5: each age is half in the bin below its mean, half in the one
# above. Weight is the middle of the bin (a = b = 1). Curve s = (0, 0.4, 1, 0.5).
#   sel   = (0.2, 0.7, 0.75)
#   sel_w = (0.2 x 30, 0.2 x 30 + 0.5 x 45, 0.5 x 45 + 0.25 x 60) = (6, 28.5, 37.5)
#   W     = (20, 37.5, 52.5), so sel x W = (4, 26.25, 39.375)
# Unfished numbers (100, 80, 100) at the start of step 1.
#   fish at length            50, 90, 90, 50
#   selected                  0, 36, 90, 25                       (151 fish)
#   "average"                 key x (20, 56, 75) = 10, 38, 65.5, 37.5   (151 fish)
#   weight there to take      600 + 2280 + 3750 = 6630, by length 36 x 30 + 90 x 45 + 25 x 60
#   "average"                 400 + 2100 + 3937.5 = 6437.5
s58_hand <- function(catch = 663, in_weight = TRUE) {
  one <- list(L1 = 20, L2 = 50, k = log(2), sd = 0.5, a = 1, b = 1)
  s58_case(biology = list(one), edges = c(0, 20, 40, 50, 70), initial_f = NULL,
           at_length = list(net = c(0, 0.4, 1, 0.5)), at_age = list(line = c(0.2, 0.7, 0.75)),
           catch = data.frame(step = 1, fraction = 0, fleet = "net", catch = catch,
                              in_weight = in_weight, weighted = TRUE),
           index = data.frame(step = 1, fraction = 0, fleet = c("net", "net", "line"),
                              in_weight = c(TRUE, FALSE, TRUE)),
           snapshot = data.frame(step = 1, fraction = 0, fleet = c("net", "line")))
}
s58_by_hand <- list(
  selected = list(there = 6630, at_length = c(0, 36, 90, 25)),
  average = list(there = 6437.5, at_length = c(10, 38, 65.5, 37.5)))

test_that("the reference gives the numbers worked out by hand, and the formulas of R58", {
  for (value in names(s58_by_hand)) {
    hand <- s58_by_hand[[value]]
    r <- s58_reference(s58_hand(), value == "selected")
    s58_equal(r$numbers[[1]], c(100, 80, 100))
    s58_equal(r$vulnerable, c(hand$there, 151, 6437.5) + 1e-6)
    s58_equal(r$samples[[1]], hand$at_length)
    s58_equal(r$samples[[2]], c(10, 38, 65.5, 37.5))      # the fleet at age: no change
    s58_equal(r$samples[[3]], 663 / (hand$there + 1e-6) * hand$at_length)
  }
  # A second way, for the model with everything in it: the table of R58 in matrices, at the
  # numbers of each time that the reference walked to.
  for (weight in c("relationship", "length", "both", "age")) {
    m <- s58_case(weight, shares = c(0.3, 0.7))
    key <- s58_key(m, 1)
    s <- m$at_length$eye
    w <- s58_fish_weight(m, 1, key)
    W <- colSums(key * w)
    if (weight %in% c("both", "age")) s58_equal(W, m$weight_at_age)
    for (selected in c(TRUE, FALSE)) {
      r <- s58_reference(m, selected)
      # Index and snapshot of `eye` at 0.25 of step 1, after the first pulse.
      taken <- r$catch_at_age[[1]] + r$catch_at_age[[2]]
      N <- rowSums(r$numbers[[1]] - taken) * m$S^0.25
      sel <- drop(t(key) %*% s)
      sel_w <- if (selected) drop(t(key * w) %*% s) else sel * W
      s58_equal(r$vulnerable[1:2], c(sum(N * sel_w), sum(N * sel)) + 1e-6)
      s58_equal(r$samples[[1]], if (selected) s * (key %*% N) else key %*% (sel * N))
      s58_equal(sum(r$samples[[1]]), sum(sel * N))
      # The catch in weight is the data's, and that of its fish.
      s58_equal(r$catch, m$catch$catch, 1e-6)
    }
  }
})

test_that("one step by hand: index, harvest rate, catch and compositions", {
  s58_register()
  for (value in names(s58_by_hand)) {
    hand <- s58_by_hand[[value]]
    x <- s58_model(s58_hand(), value)
    w <- s58_engine(x)
    at <- function(what) paste(value, what)
    # In weight, in numbers (the same under both), and by the fleet at age.
    s58_equal(w$vulnerable, c(hand$there, 151, 6437.5) + 1e-6, label = at("index"))
    u <- 663 / (hand$there + 1e-6)                                 # about 0.1 when selected
    s58_equal(w$harvest_rate, u, label = at("harvest rate"))
    s58_equal(w$catch, u * hand$there, label = at("catch"))
    s58_equal(w$catch_at_age[[1]], u * c(20, 56, 75), label = at("catch at age"))
    left <- (c(100, 80, 100) - u * c(20, 56, 75)) * c(0.8, 0.5, 0.6)
    s58_equal(w$numbers[2:3, 1, 2], c(left[1], left[2] + left[3]), label = at("numbers"))
    # Records: length and weight samples of the snapshots of `net` and `line`, then of the
    # catch of `net`. Weight bins: (n1 + n2 / 4, 3 n2 / 4 + n3, n4).
    p <- s58_proportions(x, w)
    n <- hand$at_length
    s58_equal(p[[1]], n / 151, label = at("length snapshot"))
    s58_equal(p[[2]], c(n[1] + n[2] / 4, 0.75 * n[2] + n[3], n[4]) / 151,
              label = at("weight snapshot"))
    s58_equal(p[[3]], c(10, 38, 65.5, 37.5) / 151, label = at("snapshot of the fleet at age"))
    s58_equal(p[[5]], n / 151, label = at("length sample of the catch"))
    s58_equal(p[[6]], p[[2]], label = at("weight sample of the catch"))
  }
})

test_that("catch in numbers does not depend on the choice, its lengths do", {
  s58_register()
  w <- lapply(c(selected = "selected", average = "average"), function(value) {
    x <- s58_model(s58_hand(15.1, in_weight = FALSE), value)
    walk <- s58_engine(x)
    c(walk, list(p = s58_proportions(x, walk)))
  })
  u <- 15.1 / (151 + 1e-6)
  for (value in names(w)) {
    s58_equal(w[[value]]$harvest_rate, u)
    s58_equal(w[[value]]$catch, 15.1, 1e-7)
    s58_equal(w[[value]]$catch_at_age[[1]], u * c(20, 56, 75))
    s58_equal(w[[value]]$p[[5]], s58_by_hand[[value]]$at_length / 151,
              label = paste(value, "length sample of the catch"))
  }
  s58_equal(w$selected$numbers, w$average$numbers, 1e-12)
})

test_that("an accumulator holds the numbers that R58 says", {
  s58_register()
  # `net` at length: before selectivity, times the harvest rate for the catch. `line` at age:
  # selected numbers, under both values.
  N <- c(100, 80, 100)
  chosen <- N * c(0.2, 0.7, 0.75)
  a <- s58_engine(s58_model(s58_hand(), "average"))$compositions
  s58_equal(a[[1]], chosen)
  s58_equal(a[[2]], chosen)
  s58_equal(a[[3]], 663 / (6437.5 + 1e-6) * chosen)
  s <- s58_engine(s58_model(s58_hand(), "selected"))$compositions
  s58_equal(s[[2]], chosen)
  s58_equal(s[[1]], N, label = "snapshot of the fleet at length")
  s58_equal(s[[3]], 663 / (6630 + 1e-6) * N, label = "catch of the fleet at length")
})

test_that("the cap and the penalty read the largest rate at age, not at one length", {
  s58_register()
  # 1.1 times the fish within reach: the rate at age is at most 0.825, that of bin 3 is 1.1.
  w <- s58_engine(s58_model(s58_hand(1.1 * 6630), "selected"))
  s58_equal(w$cap, 1)
  s58_equal(w$harvest_rate, 1.1, 1e-8)
  s58_equal(w$catch, 7293, 1e-8)
  expect_lt(abs(w$penalty), 1e-10)
  # 1.5 times: 1.125 at age 3, above 1, so the cap acts and catch is lost.
  w <- s58_engine(s58_model(s58_hand(1.5 * 6630), "selected"))
  cap <- s299_cap_by_hand(1.125)
  s58_equal(w$cap, cap, 1e-8)
  s58_equal(w$harvest_rate, 1.5 * cap, 1e-8)
  s58_equal(w$catch, 1.5 * 6630 * cap, 1e-8)
  s58_equal(w$catch_not_taken, 1.5 * 6630 * (1 - cap), 1e-6)
  expect_gt(w$penalty, 1)
})

test_that("an age class beyond the length bins is not taken, also with a weight at age", {
  s58_register()
  # Mean lengths 20, 85 and 150 with an SD of 5 and bins from 0 to 100: age 3 is 10 SDs beyond
  # the last bin. Both fleets take all lengths alike, so ages 1 and 2 are taken whole and age 3
  # not at all: 100 x 0.9 + 80 x 3.5 = 370 in weight within reach.
  growth <- list(L1 = 20, L2 = 150, k = 1e-6, sd = 5, a = 2e-5, b = 3)
  m <- s58_case("both", biology = list(growth, growth), edges = c(0, 30, 60, 80, 100),
                at_length = list(net = rep(1, 4), eye = rep(1, 4)), initial_f = NULL,
                catch = data.frame(step = 1, fraction = 0, fleet = "net", catch = 37,
                                   in_weight = TRUE, weighted = TRUE),
                index = data.frame(step = 1, fraction = 0, fleet = "eye", in_weight = TRUE),
                snapshot = data.frame(step = 1, fraction = 0, fleet = "eye"))
  for (value in c("average", "selected")) {
    x <- s58_model(m, value)
    w <- s58_engine(x)
    s58_equal(w$numbers[1:2, 1, 1], c(100, 80), 1e-8, label = paste(value, "numbers"))
    s58_equal(w$vulnerable, 370, 1e-8, label = paste(value, "index"))
    s58_equal(w$harvest_rate, 0.1, 1e-8, label = paste(value, "harvest rate"))
    # The catch is the weight of the fish that leave the water.
    s58_equal(sum(w$catch_at_age[[1]] * m$weight_at_age), w$catch, 1e-8,
              label = paste(value, "catch"))
  }
})

# The whole model ----------------------------------------------------------------------------

for (value in c("average", "selected")) {
  test_that(paste0("\"", value, "\": two steps against the reference, by way of giving weight"), {
    s58_register()
    # Pulses at 0 and 0.5, catch in weight and in numbers, an index in weight between them,
    # snapshots and catch-weighted samples of fleets at length and at age.
    for (weight in c("relationship", "length", "both", "age")) {
      s58_compare(s58_case(weight), value, paste(value, "weight:", weight))
    }
  })

  test_that(paste0("\"", value, "\": two partitions that share a key"), {
    s58_register()
    s58_compare(s58_case(shares = c(0.3, 0.7)), value)
    s58_compare(s58_case("both", shares = c(0.3, 0.7)), value, paste(value, "weight: both"))
  })

  test_that(paste0("\"", value, "\": another key and length-weight relationship in step 2"), {
    s58_register()
    two <- list(list(L1 = 38, L2 = 64, k = 0.4, sd = 6, a = 2e-5, b = 3),
                list(L1 = 42, L2 = 75, k = 0.2, sd = 7, a = 5e-5, b = 2.8))
    for (weight in c("relationship", "both")) {
      s58_compare(s58_case(weight, biology = two), value, paste(value, "weight:", weight))
    }
  })
}

test_that("weight at length is the weight itself, also beside a relationship", {
  s58_register()
  for (value in c("average", "selected")) {
    s58_compare(s58_case("length", keep_relationship = TRUE), value)
  }
})

test_that("two partitions with different keys: compositions", {
  s58_register()
  # The model has one growth for all partitions; the second key is put into the results of
  # the walk.
  m <- s58_case(shares = c(0.3, 0.7))
  first <- s58_key(m, 1)
  other <- first[, c(3, 1, 2)]
  for (value in c("average", "selected")) {
    x <- s58_model(m, value)
    w <- s58_engine(x)
    for (b in 1:2) w$biology[[b]]$key <- list(list(partitions = 1L, value = first),
                                              list(partitions = 2L, value = other))
    p <- s58_proportions(x, w)
    # Snapshot of `eye` at 0.25 of step 1: the numbers there, from the reference.
    r <- s58_reference(m, value == "selected")
    N <- (r$numbers[[1]] - r$catch_at_age[[1]] - r$catch_at_age[[2]]) * m$S^0.25
    want <- numeric(4)
    for (l in 1:4) for (a in 1:3) {
      s <- m$at_length$eye
      chance <- if (value == "selected") s[l] else sum(first[, a] * s)
      want[l] <- want[l] + chance * (first[l, a] * N[a, 1] + other[l, a] * N[a, 2])
    }
    s58_equal(p[[1]], want / sum(want), label = paste(value, "fleet at length"))
    # And of `trawl`, at age.
    N <- N * m$at_age$trawl
    want <- first %*% N[, 1] + other %*% N[, 2]
    s58_equal(p[[3]], want / sum(want), label = paste(value, "fleet at age"))
  }
})

test_that("two partitions with different keys: the removal and what it returns (section 5)", {
  # Partition 1 has the key of the model by hand; in partition 2 every fish is one bin
  # longer, the last age all in bin 4. Fleet 1 selects at length, catch in weight; fleet 2
  # at age, in numbers, so that it has no selected weight.
  s <- c(0, 0.4, 1, 0.5)
  w <- c(10, 30, 45, 60)
  key <- list(cbind(c(0.5, 0.5, 0, 0), c(0, 0.5, 0.5, 0), c(0, 0, 0.5, 0.5)),
              cbind(c(0, 0.5, 0.5, 0), c(0, 0, 0.5, 0.5), c(0, 0, 0, 1)))
  sel <- vapply(key, function(k) colSums(k * s), numeric(3))
  sel_w <- vapply(key, function(k) colSums(k * s * w), numeric(3))
  s58_equal(sel, c(0.2, 0.7, 0.75, 0.7, 0.75, 0.5))
  s58_equal(sel_w, c(6, 28.5, 37.5, 28.5, 37.5, 30))
  N <- cbind(c(100, 80, 100), c(20, 40, 10))
  at_age <- c(1, 0.5, 0)
  out <- s58_removal(N, c(921, 18), c(TRUE, FALSE), list(sel, at_age), list(sel_w, NULL))
  # 6630 + 570 + 1500 + 300 = 9000 in weight; 120 + 60 = 180 in numbers.
  u <- c(921, 18) / (c(9000, 180) + 1e-6)
  taken <- list(u[1] * sel * N, u[2] * at_age * N)
  s58_equal(out$harvest_rate, u)
  s58_equal(out$catch, u * c(9000, 180))
  s58_equal(out$catch_at_age, taken)
  s58_equal(out$numbers, N - taken[[1]] - taken[[2]])
  s58_equal(out$available, list(u[1] * N, u[2] * N))
  s58_equal(out$cap, 1)
  # Fish by fish: the catch in weight of fleet 1, over bins, ages and partitions.
  total <- 0
  for (g in 1:2) for (a in 1:3) for (l in 1:4) {
    total <- total + u[1] * N[a, g] * key[[g]][l, a] * s[l] * w[l]
  }
  s58_equal(out$catch[1], total)
})

# Estimated growth ---------------------------------------------------------------------------

# The case at the values `p` of the engine's parameters.
s58_at <- function(m, p) {
  p <- split(unname(p), factor(names(p), unique(names(p))))
  for (s in 1:2) {
    m$biology[[s]]$L1 <- exp(p$log_L1[s])
    m$biology[[s]]$L2 <- exp(p$log_L2[s])
    m$biology[[s]]$k <- exp(p$log_k[s])
  }
  m$at_length <- list(net = p$par_sel[1:4], eye = p$par_sel[5:8])
  m$at_age <- list(line = p$par_sel[9:11], trawl = p$par_sel[12:14])
  m$log_B0 <- p$log_B0
  m
}

test_that("estimated growth: value and gradient against differences of the reference", {
  s58_register()
  read <- c("log_B0", "par_sel", "log_L1", "log_L2", "log_k")
  for (case in c("average both", "selected both", "selected relationship")) {
    # The choice, and how weight is given (s58_case()).
    value <- sub(" .*", "", case)
    m <- s58_case(sub(".* ", "", case), shares = c(0.3, 0.7))
    x <- s58_model(m, value)
    everything <- x$parameters
    fixed <- lapply(everything[!names(everything) %in% read],
                    function(v) factor(rep(NA, length(v))))
    obj <- s58_object(x, fixed)
    # Built at the start values, read elsewhere.
    p <- obj$par
    p[] <- p + 0.02 * sin(seq_along(p))
    reference <- function(p) sum(s58_nll(s58_at(m, p), value == "selected"))
    # What is left of the objective (deviations at 0, the penalty) does not move.
    s58_equal(obj$fn(p) - obj$fn(obj$par), reference(p) - reference(obj$par), 1e-8,
              label = paste(case, "difference of the objective"))
    gradient <- as.numeric(obj$gr(p))
    for (i in seq_along(p)) {
      h <- replace(numeric(length(p)), i, 1e-4)
      # Central differences of the fourth order.
      numeric <- (8 * (reference(p + h) - reference(p - h)) -
                    (reference(p + 2 * h) - reference(p - 2 * h))) / 12e-4
      expect_lt(abs(gradient[i] - numeric), 1e-6 * max(1, abs(numeric)),
                label = paste(case, names(p)[i], i))
    }
    # Growth fixed (the key is a constant on the tape): the same value and gradient.
    growth <- c("log_L1", "log_L2", "log_k")
    at <- everything
    for (name in names(at)[names(at) %in% read]) at[[name]] <- unname(p[names(p) == name])
    x$parameters <- at
    constant <- s58_object(x, c(fixed, lapply(at[growth], function(v) factor(rep(NA, length(v))))))
    s58_equal(constant$fn(constant$par), obj$fn(p), 1e-10, label = paste(case, "growth fixed"))
    s58_equal(constant$gr(constant$par), gradient[!names(p) %in% growth], 1e-8,
              label = paste(case, "gradient, growth fixed"))
  }
})

# Residuals and simulation read the same expectation ------------------------------------------

test_that("residuals and simulated samples follow the expected compositions", {
  s58_register()
  m <- s58_case()
  for (value in c("average", "selected")) {
    x <- s58_model(m, value)
    want <- s58_expected(s58_reference(m, value == "selected")$samples)
    residuals <- function(f) {
      set.seed(1)
      suppressMessages(f())$residual
    }
    s58_equal(residuals(function() .opal_engine_composition_residuals(x, NULL, x$parameters)),
              residuals(function() .opal_composition_residuals(
                .opal_residual_data(x$composition_records, x$comp_obs), want,
                vector("list", length(want)))), 1e-7, label = paste(value, "residuals"))
    # Ten million fish per sample: a proportion is within 6 SD of its expectation.
    x$composition_records$n <- 1e7
    set.seed(2)
    drawn <- s58_object(x)$simulate()$comp_obs
    p <- unlist(want)
    z <- (drawn - 1e7 * p) / sqrt(1e7 * p * (1 - p))
    expect_lt(max(abs(z)), 6, label = paste(value, "largest z of the simulated counts"))
  }
})

# Properties ----------------------------------------------------------------------------------

# Both values on one model.
s58_both <- function(m) {
  lapply(c(selected = "selected", average = "average"), function(value) {
    x <- s58_model(m, value)
    w <- s58_engine(x)
    list(walk = w[c("numbers", "spawning_output", "vulnerable", "harvest_rate", "catch",
                    "catch_at_age", "cap", "penalty")],
         p = s58_proportions(x, w), terms = s58_terms(x))
  })
}

test_that("all fish of an age in one bin: the choice makes no difference", {
  s58_register()
  # Lengths 38, 53.6 and 70 with an SD of 0.1: bins 2, 3 and 4.
  one <- list(L1 = 38, L2 = 70, k = 0.1, sd = 0.1, a = 2e-5, b = 3)
  for (weight in c("relationship", "length", "both", "age")) {
    b <- s58_both(s58_case(weight, biology = list(one, one)))
    s58_equal(b$selected, b$average, 1e-10, label = weight)
  }
})

test_that("a flat curve: no difference, and the catch weighs what the age weighs", {
  s58_register()
  flat <- list(net = rep(0.6, 4), eye = rep(1, 4))
  for (weight in c("relationship", "length", "both", "age")) {
    m <- s58_case(weight, at_length = flat)
    b <- s58_both(m)
    s58_equal(b$selected, b$average, 1e-10, label = weight)
  }
  # Beside a relationship the weight given at age holds: sum of N W, one partition.
  m <- s58_case("both", at_length = flat, initial_f = NULL,
                index = data.frame(step = 1, fraction = 0, fleet = "eye", in_weight = TRUE))
  s58_equal(s58_engine(s58_model(m, "selected"))$vulnerable,
            100 * 0.9 + 80 * 3.5 + 100 * 7 + 1e-6)
})

test_that("selectivity at age does not change", {
  s58_register()
  m <- s58_case(at_length = list(), initial_f = c(line = 0.2),
                at_age = list(line = c(0.2, 0.6, 1), trawl = c(1, 0.7, 0.3)))
  m$catch <- m$catch[m$catch$fleet == "line", ]
  m$index <- m$index[m$index$fleet == "trawl", ]
  m$snapshot <- m$snapshot[m$snapshot$fleet == "trawl", ]
  b <- s58_both(m)
  expect_identical(b$selected, b$average)
  s58_compare(m, "selected")
})

test_that("weight at age without a relationship: only the lengths follow the curve", {
  s58_register()
  b <- s58_both(s58_case("age"))
  s58_equal(b$selected$walk, b$average$walk, 1e-10)
  s58_equal(b$selected$terms["index"], b$average$terms["index"], 1e-10)
  # The first record is a length sample of `eye`, a fleet at length.
  expect_gt(max(abs(b$selected$p[[1]] - b$average$p[[1]])), 0.01)
})

test_that("the totals agree: fish by length are fish by age, weight by length is the catch", {
  s58_register()
  m <- s58_case(shares = c(0.3, 0.7))
  for (value in c("average", "selected")) {
    x <- s58_model(m, value)
    w <- s58_engine(x)
    p <- s58_proportions(x, w)
    # `net` in step 1: records 9 and 10 (accumulator 5), pulses 1 and 3. The numbers taken
    # times the proportion at length times the weight at length are the catch in weight.
    expect_identical(x$accumulators$fleet[5], "net")
    fish <- sum(w$catch_at_age[[1]]) + sum(w$catch_at_age[[3]])
    at_length <- 2e-5 * c(15, 37.5, 52.5, 90)^3
    s58_equal(sum(fish * p[[9]] * at_length), 35, 1e-7, label = paste(value, "catch in weight"))
    s58_equal(w$catch, m$catch$catch, 1e-6, label = paste(value, "catch"))
  }
})

# The choice ----------------------------------------------------------------------------------

test_that("the default preset selects within an age, the legacy preset averages", {
  value <- function(...) {
    engine_quiet(.opal_engine_inputs(engine_config(...)))$options$length_within_age
  }
  expect_identical(value(), "selected")
  expect_identical(value(preset = "legacy"), "average")
})
