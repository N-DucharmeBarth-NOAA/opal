# Selectivity at length that keeps its curve within an age (dev/ENGINE-SPEC.md R58), piece by
# piece: the option, the curves, what the walk collects and the composition prediction. The
# removal function is in test-engine-removal.R; 0.2.0's mean over the age, "average", is
# compared with 0.2.0 in test-engine-equality.R and test-engine-objective.R.

# Two fleets with selectivity at length, a narrow curve for the first, so that it matters
# which fish of an age are taken.
within_age_inputs <- function(bio = engine_biology(), ...) {
  e <- engine_quiet(.opal_engine_inputs(engine_config(bio, ...)))
  e$parameters$log_B0 <- log(5000)
  e$parameters$par_sel[1:2] <- c(0.2, -0.8)
  e
}
within_age_run <- function(e, value = "selected", ...) {
  e$options$length_within_age <- value
  .opal_engine(e$parameters, e, ...)
}

test_that("the default preset keeps the curve, the legacy preset has the mean", {
  within_age <- function(...) {
    engine_quiet(.opal_engine_inputs(engine_config(...)))$options$length_within_age
  }
  expect_identical(within_age(), "selected")
  expect_identical(within_age(preset = "legacy"), "average")
})

test_that("selected weight at age: each way to give the weight", {
  mid <- seq(15, 95, by = 10)
  W <- c(0.5, 1, 2, 3, 4, 5)
  at_age <- data.frame(age = 1:6, value = W)
  at_length <- data.frame(length = mid, value = mid^2)
  # sum over the lengths of key x curve x weight, age by age.
  by_hand <- function(key, s, w) {
    out <- numeric(ncol(key))
    for (a in seq_len(ncol(key))) for (l in seq_len(nrow(key))) {
      out[a] <- out[a] + key[l, a] * s[l] * w[l]
    }
    out
  }
  curves <- function(..., relationship = TRUE, value = "selected") {
    e <- within_age_inputs(engine_biology(...))
    if (!relationship) e$biology$length_weight <- NA_integer_
    e$options$length_within_age <- value
    v <- e$removals$selectivity[e$removals$fleet == "a"][1]
    x <- .opal_engine_curves(e$parameters, e)
    list(key = x$biology[[1]]$key[[1]]$value, s = x$selectivity_at_length[[v]][[1]]$value,
         sel = c(x$selectivity[[1]][[v]]), w = c(x$selected_weight[[1]][[v]]),
         weight = c(x$biology[[1]]$weight))
  }
  x <- curves()
  s <- sel_logistic(mid, within_age_inputs()$parameters$par_sel[1:6])
  expect_equal(x$s, s, tolerance = 1e-14)
  expect_equal(x$sel, by_hand(x$key, s, rep(1, 9)), tolerance = 1e-14)
  expect_equal(x$w, by_hand(x$key, s, 1e-5 * mid^3), tolerance = 1e-14)
  expect_gt(max(x$w / (x$sel * x$weight)), 1.02)
  # Weight at length as it is, whatever the relationship says.
  for (relationship in c(TRUE, FALSE)) {
    x <- curves(weight = at_length, relationship = relationship)
    expect_equal(x$w, by_hand(x$key, s, mid^2), tolerance = 1e-14)
  }
  # Weight at age and the relationship: that of all fish of an age is W, times the sum of
  # its key.
  x <- curves(weight = at_age)
  mean <- by_hand(x$key, rep(1, 9), 1e-5 * mid^3)
  share <- by_hand(x$key, rep(1, 9), rep(1, 9))
  expect_equal(x$w, by_hand(x$key, s, 1e-5 * mid^3) * W * share / mean, tolerance = 1e-14)
  # Weight at age only: nothing says how it changes with length.
  x <- curves(weight = at_age, relationship = FALSE)
  expect_equal(x$s, s, tolerance = 1e-14)
  expect_equal(x$w, x$sel * W, tolerance = 1e-14)
  # The mean over the age.
  x <- curves(value = "average")
  expect_null(x$s)
  expect_equal(x$w, x$sel * x$weight, tolerance = 1e-14)
})

test_that("an age class without fish on the length bins stays at 0 with a weight at age", {
  e <- within_age_inputs(engine_biology(
    weight = data.frame(age = 1:6, value = c(0.5, 1, 2, 3, 4, 5))))
  # Every fish of age class 1 is shorter than the first bin.
  length_1 <- .opal_engine_curves(e$parameters, e)$biology[[1]]$length[1]
  off <- e$length_bins$lower < length_1 + 10
  e$length_bins <- e$length_bins[!off, ]
  for (i in seq_along(e$schemes)) {
    e$schemes[[i]]$rebin <- e$schemes[[i]]$rebin[, !off, drop = FALSE]
  }
  for (name in c("log_CV1", "log_CV2")) {
    if (!is.null(e$constants[[name]])) e$constants[[name]] <- log(0.01)
    if (!is.null(e$parameters[[name]])) e$parameters[[name]] <- log(0.01)
  }
  x <- within_age_run(e)
  v <- e$removals$selectivity[e$removals$fleet == "a"][1]
  expect_identical(sum(x$biology[[1]]$key[[1]]$value[, 1]), 0)
  expect_identical(x$selected_weight[[1]][[v]][1], 0)
  expect_true(all(is.finite(unlist(x$selected_weight))))
  expect_true(all(is.finite(x$spawning_output)))
  e$options$length_within_age <- "selected"
  o <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
  expect_true(is.finite(o$fn(o$par)))
  expect_true(all(is.finite(o$gr(o$par))))
})

test_that("a length-weight curve is made once for all growth curves", {
  e <- within_age_inputs()
  calls <- 0L
  curve <- .opal_engine_curve
  local_mocked_bindings(.opal_engine_curve = function(...) {
    calls <<- calls + 1L
    curve(...)
  })
  once <- .opal_once()
  row <- e$biology[1, ]
  y <- lapply(1:2, function(growth) {
    row$growth <- growth
    .opal_engine_quantity_curve(row$length_weight, row, list(length = 1:6), e$parameters, e, once)
  })
  expect_identical(calls, 1L)
  expect_identical(y[[1]], y[[2]])
})

# The inputs with a weight at age as well, without the length bins that `drop` names.
off_bins_inputs <- function(drop, log_cv = log(0.05)) {
  e <- within_age_inputs(engine_biology(
    weight = data.frame(age = 1:6, value = c(0.5, 1, 2, 3, 4, 5))))
  off <- drop(e$length_bins, .opal_engine_curves(e$parameters, e)$biology[[1]]$length)
  e$length_bins <- e$length_bins[!off, ]
  for (i in seq_along(e$schemes)) {
    e$schemes[[i]]$rebin <- e$schemes[[i]]$rebin[, !off, drop = FALSE]
  }
  for (part in c("constants", "parameters")) for (name in c("log_CV1", "log_CV2")) {
    if (!is.null(e[[part]][[name]])) e[[part]][[name]] <- log_cv
  }
  e
}

test_that("weight at age and the relationship: no fish from beyond the length bins (R58)", {
  # The oldest classes are longer than the last bin: some of them have a share on the bins that
  # is not 0 and far below 1, which selectivity at age keeps.
  beyond <- 0
  for (log_cv in log(c(0.02, 0.03, 0.04, 0.05))) {
    e <- off_bins_inputs(function(bins, length) bins$upper > length[5] - 15, log_cv)
    x <- .opal_engine_curves(e$parameters, e)$biology[[1]]
    key <- x$key[[1]]$value
    x <- list(key = key, length = c(x$length), sd = c(x$sd), weight = c(x$weight))
    share <- colSums(key)
    beyond <- beyond + sum(share > 0 & share < 0.5)
    mid <- e$length_bins$mid
    weight_of <- function(at_length, scale = 1) {
      inputs <- e
      for (part in c("constants", "parameters")) if (!is.null(e[[part]]$lw_a)) {
        inputs[[part]]$lw_a <- e[[part]]$lw_a * scale
      }
      .opal_engine_selected_weight(drop(at_length %*% key), at_length, x$weight * scale,
                                   e$biology[1, ], x, inputs$parameters, inputs, .opal_once())
    }
    # All lengths alike: selectivity times the weight at age, as with the mean over the age.
    flat <- weight_of(rep(1, length(mid)))
    expect_equal(flat, share * x$weight, tolerance = 1e-12)
    some <- share > 1e-15
    expect_equal(flat[some] / (share * x$weight)[some], rep(1, sum(some)), tolerance = 1e-9)
    # A curve cannot take more than all fish of the class on the bins, times their weight.
    s <- mid / max(mid)
    w <- weight_of(s)
    expect_true(all(w <= share * x$weight * (1 + 1e-9)))
    # The same in tonnes as in kilograms.
    expect_equal(weight_of(s, 1e-3)[share > 0] * 1e3 / w[share > 0], rep(1, sum(share > 0)),
                 tolerance = 1e-9)
  }
  expect_gt(beyond, 0)
})

test_that("gradients where an age class leaves the length bins (R58)", {
  # The first bin starts 8 to 12 SDs above the mean length of the first class. Its share comes
  # from 1 - pnorm(z), which rounds to 0 or to a few digits there, and its derivative does not.
  compare <- function(cv, tolerance) {
    e <- off_bins_inputs(function(bins, length) bins$lower < length[1] + 10, log(cv))
    move <- c("log_L1", "log_L2", "log_k", "log_CV1", "log_CV2", "lw_a", "lw_b")
    for (name in c("lw_a", "lw_b")) e$parameters[[name]] <- e$constants[[name]]
    e$constants[c("lw_a", "lw_b")] <- NULL
    e$map[move] <- NULL
    o <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
    gradient <- drop(o$gr(o$par))
    expect_true(all(move %in% names(o$par)))
    # The scale of `lw_a` cancels: its derivative is 0 but for rounding.
    for (i in which(names(o$par) %in% setdiff(move, "lw_a"))) {
      step <- replace(0 * o$par, i, 1e-5 * max(1, abs(o$par[i])))
      expect_equal(gradient[i], (o$fn(o$par + step) - o$fn(o$par - step)) / (2 * sum(step)),
                   tolerance = tolerance, info = paste(cv, names(o$par)[i]), ignore_attr = TRUE)
    }
    expect_lt(abs(gradient[names(o$par) == "lw_a"]) * e$parameters$lw_a, 1e-10)
    sum(.opal_engine_curves(e$parameters, e)$biology[[1]]$key[[1]]$value[, 1])
  }
  for (cv in c(0.04, 0.05)) expect_identical(compare(cv, 1e-4), 0)
  # Nearer to the bins the rounding of the share shows in the finite difference of the predicted
  # lengths. Here a key from the upper tail, which has all digits.
  local_mocked_bindings(get_pla = function(len_lower, len_upper, mu_a, sd_a) {
    "[<-" <- RTMB::ADoverload("[<-")
    edges <- c(len_lower, len_upper[length(len_upper)])
    key <- array(0, dim = c(length(len_lower), length(mu_a)))
    for (a in seq_along(mu_a)) {
      above <- RTMB::pnorm((mu_a[a] - edges) / sd_a[a])
      p <- above[-length(edges)] - above[-1]
      key[, a] <- p / (sum(p) + 1e-12)
    }
    key
  })
  for (cv in c(0.055, 0.06, 0.065, 0.07)) {
    share <- compare(cv, 1e-4)
    expect_gt(share, 0)
    expect_lt(share, 0.5)
  }
})

test_that("selectivity at age is the same under both values", {
  e <- .opal_engine_inputs(engine_config_at_age())
  x <- lapply(c("selected", "average"), function(value) {
    within_age_run(e, value, keep_history = TRUE)
  })
  expect_identical(x[[1]], x[[2]])
  v <- e$removals$selectivity[1]
  expect_null(x[[1]]$selectivity_at_length[[v]])
  expect_equal(x[[1]]$selected_weight[[1]][[v]], x[[1]]$selectivity[[1]][[v]] * 1:6)
})

test_that("selected weight is made where a weight is used, once per biology that it reads", {
  e <- within_age_inputs()
  e$removals$in_weight[] <- FALSE
  e$index_records$in_weight[] <- FALSE
  expect_true(all(vapply(.opal_engine_curves(e$parameters, e)$selected_weight[[1]], is.null, NA)))
  # M changes, weight does not: one product for each of the two fleets.
  calls <- 0L
  product <- .opal_engine_selected_weight
  local_mocked_bindings(.opal_engine_selected_weight = function(...) {
    calls <<- calls + 1L
    product(...)
  })
  e <- .opal_engine_inputs(engine_late_mortality())
  expect_identical(nrow(e$biology), 2L)
  expect_true(all(e$removals$in_weight))
  x <- .opal_engine_curves(e$parameters, e)
  expect_identical(calls, 2L)
  expect_identical(x$selected_weight[[1]], x$selected_weight[[2]])
  # Another length-weight relationship: a from 1e-5 to 2e-5.
  e <- .opal_engine_inputs(engine_late("length_weight", c(2e-5, 3)))
  x <- .opal_engine_curves(e$parameters, e)
  v <- e$removals$selectivity[1]
  expect_equal(x$selected_weight[[2]][[v]], 2 * x$selected_weight[[1]][[v]], tolerance = 1e-12)
})

test_that("selected weight is made again when only growth, its SD or the weight at age changes", {
  mid <- seq(15, 95, by = 10)
  cfg <- engine_config(engine_biology(
    weight = data.frame(age = 1:6, value = c(0.5, 1, 2, 3, 4, 5))))
  for (quantity in c("growth", "growth_variability", "weight")) {
    at <- cfg$parameters$quantity == quantity & cfg$parameters$version == "base"
    e <- engine_quiet(.opal_engine_inputs(engine_late(quantity, 1.2 * cfg$parameters$init[at],
                                                      cfg = cfg)))
    expect_identical(nrow(e$biology), 2L, info = quantity)
    x <- .opal_engine_curves(e$parameters, e)
    v <- e$removals$selectivity[1]
    for (b in 1:2) {
      key <- x$biology[[b]]$key[[1]]$value
      w <- 1e-5 * mid^3
      by_hand <- colSums(key * x$selectivity_at_length[[v]][[1]]$value * w) *
        c(x$biology[[b]]$weight) /
        colSums(key * w) * colSums(key)
      expect_equal(c(x$selected_weight[[b]][[v]]), by_hand, tolerance = 1e-12, info = quantity)
    }
    expect_gt(max(abs(x$selected_weight[[2]][[v]] / x$selected_weight[[1]][[v]] - 1)), 1e-3)
  }
})

test_that("the walk: catch and indices in weight, and numbers before selectivity", {
  e <- within_age_inputs()
  e$index_records$in_weight[] <- TRUE
  # Fleet a's samples catch-weighted, fleet b's snapshots.
  a <- e$accumulators$accumulator[e$accumulators$fleet == "a"]
  e$accumulators$selectivity[a] <- NA
  e$accumulators$form[a] <- "catch_weighted"
  e$events <- e$events[!(e$events$kind == "snapshot" & e$events$ref %in% a), ]
  of_a <- e$removals$fleet == "a"
  e$removals$accumulator[of_a] <- a
  w <- within_age_run(e, keep_history = TRUE)
  N <- w$numbers[, 1, ]
  sel_w <- w$selected_weight[[1]]
  v <- c(a = e$removals$selectivity[of_a][1], b = e$removals$selectivity[!of_a][1])
  for (y in 1:5) {
    u <- vapply(v, function(v) 100 / (sum(N[, y] * sel_w[[v]]) + 1e-6), 1)
    k <- e$events$step[match(e$removals$event, e$events$event)] == y
    expect_equal(w$harvest_rate[k], unname(u[e$removals$fleet[k]]), tolerance = 1e-12)
    expect_equal(c(w$compositions[[a[y]]]), unname(u["a"]) * N[, y], tolerance = 1e-12)
    b <- e$accumulators$accumulator[e$accumulators$fleet == "b"][y]
    expect_equal(c(w$compositions[[b]]), N[, y], tolerance = 1e-12)
  }
  expect_equal(w$catch, rep(100, 10), tolerance = 1e-6)
  # The index at the start of a step, before the catch.
  expect_true(all(e$events$fraction[match(e$index_records$event, e$events$event)] == 0))
  s <- e$index_records$selectivity[1]
  expect_equal(w$vulnerable, colSums(c(sel_w[[s]]) * N[, 1:5]) + 1e-6, tolerance = 1e-12)

  # The predicted lengths: the curve after the key, whose sum is that of the selected fish.
  p <- lapply(.opal_composition_expected(e$composition_records, w, e), `[[`, "p")
  key <- w$biology[[1]]$key[[1]]$value
  for (i in seq_along(p)) {
    r <- e$composition_records[i, ]
    s <- w$selectivity_at_length[[v[[r$fleet %||% e$accumulators$fleet[r$accumulator]]]]]
    s <- s[[1]]$value
    A <- w$compositions[[r$accumulator]]
    caught <- numeric(9)
    for (l in 1:9) for (g in 1:6) caught[l] <- caught[l] + s[l] * key[l, g] * A[g]
    at_age <- w$selectivity[[1]][[v[[e$accumulators$fleet[r$accumulator]]]]]
    expect_equal(sum(caught), sum(at_age * A), tolerance = 1e-10)
    y <- drop(e$schemes[[r$scheme]]$rebin %*% caught)
    expect_equal(p[[i]], .opal_composition_proportions(y, r$constant, r$constant_form),
                 tolerance = 1e-12)
  }
})

test_that("a flat curve, or all fish of an age in one bin, gives the same under both values", {
  same <- function(e) {
    x <- lapply(c("selected", "average"), function(value) {
      w <- within_age_run(e, value, keep_history = TRUE)
      e$options$length_within_age <- value
      c(w[c("numbers", "vulnerable", "catch", "harvest_rate", "spawning_output")],
        p = list(lapply(.opal_composition_expected(e$composition_records, w, e), `[[`, "p")))
    })
    expect_equal(x[[1]], x[[2]], tolerance = 1e-9)
  }
  e <- within_age_inputs()
  e$index_records$in_weight[] <- TRUE
  # A logistic curve that is 1 at every length.
  flat <- e
  flat$parameters$par_sel[] <- c(-40, 0)
  expect_equal(range(unlist(lapply(within_age_run(flat)$selectivity_at_length,
                                    function(s) s[[1]]$value))), c(1, 1))
  same(flat)
  # An SD of 1e-4 of the length, and no mean length (22 at age 1, 82 at age 5) at a bin edge.
  narrow <- e
  narrow$parameters$log_L1[] <- log(22)
  narrow$parameters$log_L2[] <- log(82)
  narrow$parameters$log_CV1[] <- narrow$parameters$log_CV2[] <- log(1e-4)
  same(narrow)
  # And not otherwise.
  expect_error(same(e), class = "expectation_failure")
})

test_that("curves in the batched prediction: several partitions, mixed kinds, on the tape", {
  set.seed(2)
  random <- function(n, m) matrix(stats::runif(n * m), n, m)
  A <- lapply(1:3, function(i) random(4, 2))
  key <- list(list(random(5, 4), random(5, 4)), random(5, 4))
  keys <- function(z = 1) {
    list(lapply(1:2, function(g) list(partitions = g, value = key[[1]][[g]] * z)),
         engine_key(key[[2]] * z, 2))
  }
  schemes <- list(list(rebin = diag(5)), list(rebin = rbind(c(1, 1, 0, 0, 0), c(0, 0, 1, 1, 0.5))))
  # Accumulators 1 and 3 have a curve, 2 holds selected fish.
  curve <- list(stats::runif(5), NULL, stats::runif(5))
  curves <- function(z = 1) lapply(curve, function(s) if (!is.null(s)) engine_key(s * z, 2))
  wanted <- data.frame(accumulator = c(3, 1, 1, 2, 3, 2), partition_set = 1, biology = c(1, 1, 2, 1, 1, 2),
                       scheme = c(1, 2, 2, 2, 2, 1))
  plain <- lapply(1:6, function(i) {
    j <- wanted$accumulator[i]
    total <- numeric(5)
    for (g in 1:2) {
      K <- if (wanted$biology[i] == 1) key[[1]][[g]] else key[[2]]
      total <- total + drop(K %*% A[[j]][, g]) * (curve[[j]] %||% 1)
    }
    drop(schemes[[wanted$scheme[i]]]$rebin %*% total)
  })
  expect_equal(.opal_composition_binned(wanted, A, keys(), schemes, curves(), list(1:2)), plain,
               tolerance = 1e-14)
  # Numbers and curves times z, and the keys too: z, z^2 or z^3.
  for (taped_key in c(FALSE, TRUE)) {
    f <- function(z) {
      "c" <- RTMB::ADoverload("c")
      k <- if (taped_key) keys(z) else keys()
      do.call(c, .opal_composition_binned(
        wanted, lapply(A, `*`, z), k, schemes, curves(z), list(1:2)))
    }
    power <- rep(1 + (wanted$accumulator != 2) + taped_key, lengths(plain))
    tape <- RTMB::MakeTape(f, 1)
    expect_equal(tape(2), 2^power * unlist(plain), tolerance = 1e-14)
    expect_equal(drop(tape$jacobian(2)), power * 2^(power - 1) * unlist(plain),
                 tolerance = 1e-13)
  }
})

test_that("an accumulator has the curve of its version, or of the one version of its removals", {
  walk <- list(selectivity_at_length = list(c(1, 2), NULL, c(3, 4)))
  inputs <- list(
    accumulators = data.frame(accumulator = 1:4, selectivity = c(1L, 2L, NA, NA)),
    removals = data.frame(selectivity = c(3L, 3L, 1L), accumulator = c(3L, 3L, NA)))
  # The last has no removal: nothing adds to it.
  expect_identical(.opal_accumulator_curves(walk, inputs), list(c(1, 2), NULL, c(3, 4), NULL))
  inputs$removals$selectivity[2] <- 1L
  # The engine looks before it starts, from the tables alone.
  inputs$options <- list(length_within_age = "selected")
  inputs$selectivity <- engine_selectivity_table(at_length = c(1L, 3L), at_age = 2L)
  expect_error(.opal_engine_check_accumulators(inputs),
               "the removals of accumulator 3 have different selectivity versions", fixed = TRUE)
  # Without a curve at length the accumulators hold selected numbers, whatever the versions.
  walk$selectivity_at_length <- vector("list", 3)
  expect_identical(.opal_accumulator_curves(walk, inputs), list())
})

test_that("the gradient with growth and selectivity estimated is that of differences", {
  # Weight at age as well as the relationship: the scaling is on the tape too.
  e <- within_age_inputs(engine_biology(
    weight = data.frame(age = 1:6, value = c(0.5, 1, 2, 3, 4, 5))))
  e$index_records$in_weight[] <- TRUE
  e$map <- list()
  obj <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
  expect_equal(obj$fn(obj$par), sum(unlist(.opal_engine_terms(e$parameters, e))),
               tolerance = 1e-13)
  k <- which(names(obj$par) %in% c("log_L1", "log_L2", "log_k", "log_CV1", "log_CV2", "log_B0") |
               (names(obj$par) == "par_sel" & cumsum(names(obj$par) == "par_sel") <= 2))
  central <- vapply(k, function(i) {
    d <- replace(numeric(length(obj$par)), i, 1e-5)
    (obj$fn(obj$par + d) - obj$fn(obj$par - d)) / 2e-5
  }, 1)
  expect_true(all(central != 0))
  expect_equal(c(obj$gr(obj$par))[k], central, tolerance = 1e-6)
})

test_that("simulated samples and residuals have the lengths of the selected fish", {
  cfg <- engine_config()
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- "multinomial"
  e <- engine_quiet(.opal_engine_inputs(cfg))
  e$parameters$log_B0 <- log(5000)
  e$parameters$par_sel[1:2] <- c(0.2, -0.8)
  e$composition_records$n[] <- 5000
  i <- which(e$composition_records$accumulator %in%
               e$accumulators$accumulator[e$accumulators$fleet == "a"])[1]
  cells <- e$composition_records$obs_start[i]:e$composition_records$obs_end[i]
  expected <- function(value) {
    e$options$length_within_age <- value
    .opal_composition_expected(e$composition_records, .opal_engine(e$parameters, e), e)[[i]]
  }
  obj <- .opal_engine_object(e, .opal_engine_objective, silent = TRUE)
  set.seed(3)
  x <- rowMeans(replicate(40, suppressWarnings(obj$simulate())$comp_obs[cells])) / 5000
  # 200,000 fish: an SE of a share below 0.0012.
  expect_lt(max(abs(x - expected("selected")$p_draw())), 0.005)
  expect_gt(max(abs(x - expected("average")$p_draw())), 0.02)
  # A residual lies between the binomial probabilities of fewer fish and of as many, given
  # the bins before it. 20 fish, so that no probability rounds to 1.
  e$composition_records$n[] <- 20
  table <- suppressMessages(.opal_engine_composition_residuals(
    e, .opal_engine_objective, e$parameters))
  table <- table[table$record == e$composition_records$record[i], ]
  within <- function(p) {
    vapply(which(table$include), function(k) {
      last <- length(p)
      share <- p[k] / sum(p[k:last])
      P <- stats::pbinom(table$observed[k] - 1:0, sum(table$observed[k:last]), share)
      z <- stats::pnorm(table$residual[k])
      z >= P[1] - 1e-12 && z <= P[2] + 1e-12
    }, NA)
  }
  expect_gt(sum(table$include), 5)
  expect_true(all(within(expected("selected")$p)))
  expect_false(all(within(expected("average")$p)))
})
