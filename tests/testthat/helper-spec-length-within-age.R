# Models for test-spec-length-within-age.R (ENGINE-SPEC R58): the engine's input tables,
# from those of s299_model() (helper-spec-299.R), and a reference in plain R that does not
# use the formulas of R58. It follows every class of fish (length bin, age, partition) by
# loops: a class has a number, a weight per fish and a chance to be taken. Written from the
# spec, not from the engine; only s58_model() and the calls at the end know opal.

# Selectivity whose values are those of the age classes or of the length bins themselves.
s58_register <- function(env = parent.frame()) {
  forms <- .opal_forms
  first <- function(x, par, ...) par[seq_along(x)]
  forms$selectivity_age$forms$s299_at_age <-
    .opal_form_entry("selectivity", count = "age", engine = first)
  forms$selectivity_length$forms$s58_at_bin <-
    .opal_form_entry("selectivity", count = "length", engine = first)
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

# What a model is made of ------------------------------------------------------------------

# Three ages (survival, spawning and recruitment of model H, helper-spec-299.R) and four
# length bins of unequal width. Fleets `net` (catch) and `eye` (survey) select at length,
# `line` (catch) and `trawl` (survey) at age. `weight` says how weight is given:
#   "relationship"  a length^b at the middle of the bin
#   "length"        one value per bin, without a relationship
#   "both"          at age, beside a relationship
#   "age"           at age only
# `tails`: the setting length_grid_tails; "renormalise" when it is NULL.
# `biology`: one growth per step, `L1` and `L2` at ages 1 and 3, `k`, `sd`, and a, b.
# `shares`: the part of the recruits of each partition.
s58_case <- function(weight = "relationship", shares = 1, ...) {
  one <- list(L1 = 38, L2 = 64, k = 0.4, sd = 6, a = 2e-5, b = 3)
  m <- list(
    weight = weight, shares = shares, S = c(0.8, 0.5, 0.6), f = c(0, 2, 5),
    edges = c(0, 30, 45, 60, 120), biology = list(one, one),
    at_length = list(net = c(0.1, 0.9, 0.5, 0.2), eye = c(0.05, 0.3, 0.9, 0.6)),
    at_age = list(line = c(0.2, 0.6, 1), trawl = c(1, 0.7, 0.3)),
    weight_at_age = c(0.9, 3.5, 7), weight_at_length = c(0.1, 1.2, 2.5, 9),
    initial_f = c(net = 0.2), log_B0 = log(660),
    # In order of time. `net` has two pulses in step 1; step 2 is in numbers.
    catch = data.frame(step = c(1, 1, 1, 2, 2), fraction = c(0, 0, 0.5, 0, 0),
                       fleet = c("net", "line", "net", "net", "line"),
                       catch = c(20, 30, 15, 12, 8),
                       in_weight = c(TRUE, TRUE, TRUE, FALSE, FALSE), weighted = TRUE),
    index = data.frame(step = c(1, 1, 1, 2, 2), fraction = c(0.25, 0.25, 0.25, 0, 0),
                       fleet = c("eye", "eye", "trawl", "eye", "trawl"),
                       in_weight = c(TRUE, FALSE, TRUE, TRUE, TRUE)),
    snapshot = data.frame(step = c(1, 1, 2, 2), fraction = c(0.25, 0.25, 0, 0),
                          fleet = c("eye", "trawl", "eye", "net")))
  # Replaced whole, not merged as modifyList() would.
  new <- list(...)
  for (name in names(new)) m[name] <- list(new[[name]])
  m
}

# Length samples keep the four bins; weight samples have three bins, of which the first and
# the second share the fish of length bin 2.
s58_rebin <- list(length = diag(4),
                  weight = rbind(c(1, 0.25, 0, 0), c(0, 0.75, 1, 0), c(0, 0, 0, 1)))
s58_observed <- list(length = c(5, 40, 35, 20), weight = c(20, 50, 30))

# The reference -----------------------------------------------------------------------------

# Share of each age in each length bin, and the weight of a fish [length, age].
s58_key <- function(m, step) {
  b <- m$biology[[step]]
  key <- matrix(0, 4, 3)
  for (a in 1:3) {
    mean <- b$L1 + (b$L2 - b$L1) * (1 - exp(-b$k * (a - 1))) / (1 - exp(-b$k * 2))
    for (l in 1:4) key[l, a] <- pnorm(m$edges[l + 1], mean, b$sd) - pnorm(m$edges[l], mean, b$sd)
    # Fish beyond the bins (#304): in the end bins, or the rest rescaled.
    if (identical(m$tails, "accumulate")) {
      key[1, a] <- key[1, a] + pnorm(m$edges[1], mean, b$sd)
      key[4, a] <- key[4, a] + pnorm(m$edges[5], mean, b$sd, lower.tail = FALSE)
    } else {
      key[, a] <- key[, a] / sum(key[, a])
    }
  }
  key
}
s58_fish_weight <- function(m, step, key = s58_key(m, step)) {
  b <- m$biology[[step]]
  out <- matrix(0, 4, 3)
  for (a in 1:3) {
    for (l in 1:4) {
      by_length <- b$a * ((m$edges[l] + m$edges[l + 1]) / 2)^b$b
      out[l, a] <- switch(m$weight, length = m$weight_at_length[l], age = m$weight_at_age[a],
                          by_length)
    }
    # Heavier or lighter by one factor, so that the mean over the age is the weight given.
    if (m$weight == "both") out[, a] <- out[, a] * m$weight_at_age[a] / sum(out[, a] * key[, a])
  }
  out
}
# Chance of a fish [length, age] at a harvest rate of 1. Under "average" every fish of an
# age has the mean chance of its age.
s58_chance <- function(m, fleet, key, selected) {
  out <- matrix(0, 4, 3)
  for (a in 1:3) {
    for (l in 1:4) {
      at_age <- fleet %in% names(m$at_age)
      out[l, a] <- if (at_age) m$at_age[[fleet]][a] else m$at_length[[fleet]][l]
    }
    if (!selected) out[, a] <- sum(out[, a] * key[, a])
  }
  out
}

# The population by class. No cap: the tests that need one work it out.
s58_reference <- function(m, selected) {
  n_part <- length(m$shares)
  n_step <- max(m$catch$step)
  # Stock-recruit curve: B0 = 6.6 R0 (model H), steepness 0.75.
  B0 <- exp(m$log_B0)
  alpha <- 3 * (B0 / 6.6) / 2.75
  beta <- B0 * 0.25 / 2.75
  # The initial state, with the initial F of step 1's curves.
  key <- s58_key(m, 1)
  left <- rep(1, 3)
  for (fleet in names(m$initial_f)) {
    chance <- s58_chance(m, fleet, key, selected)
    taken <- 1 - exp(-m$initial_f[[fleet]])
    for (a in 1:3) left[a] <- left[a] - taken * sum(chance[, a] * key[, a])
  }
  S <- m$S * left
  L <- c(1, S[1], S[1] * S[2] / (1 - S[3]))
  N <- (alpha - beta / sum(L * m$f)) * L %o% m$shares

  # Snapshots come first, then one catch-weighted sample per fleet and step.
  weighted <- unique(m$catch[c("step", "fleet")])
  samples <- lapply(seq_len(nrow(m$snapshot) + nrow(weighted)), function(i) numeric(4))
  numbers <- list(N)
  spawning <- sum(N * m$f)
  vulnerable <- numeric(nrow(m$index))
  rate <- took <- numeric(nrow(m$catch))
  catch_at_age <- vector("list", nrow(m$catch))
  for (s in seq_len(n_step)) {
    key <- s58_key(m, s)
    weight <- s58_fish_weight(m, s, key)
    now <- 0
    of_step <- function(x) x$fraction[x$step == s]
    for (time in sort(unique(c(0, of_step(m$catch), of_step(m$index), of_step(m$snapshot))))) {
      N <- N * m$S^(time - now)
      now <- time
      # Adds up `what(l, a, g)` over the classes of fish that `fleet` meets, by `by`.
      total <- function(fleet, in_weight, by = "all") {
        chance <- s58_chance(m, fleet, key, selected)
        out <- switch(by, all = 0, length = numeric(4), age = matrix(0, 3, n_part))
        for (g in seq_len(n_part)) for (a in 1:3) for (l in 1:4) {
          fish <- N[a, g] * key[l, a] * chance[l, a] * (if (in_weight) weight[l, a] else 1)
          if (by == "all") out <- out + fish
          if (by == "length") out[l] <- out[l] + fish
          if (by == "age") out[a, g] <- out[a, g] + fish
        }
        out
      }
      for (i in which(m$index$step == s & m$index$fraction == time)) {
        vulnerable[i] <- total(m$index$fleet[i], m$index$in_weight[i]) + 1e-6
      }
      for (i in which(m$snapshot$step == s & m$snapshot$fraction == time)) {
        samples[[i]] <- total(m$snapshot$fleet[i], FALSE, "length")
      }
      # Every fleet meets the numbers from before the removal.
      rows <- which(m$catch$step == s & m$catch$fraction == time)
      for (i in rows) {
        fleet <- m$catch$fleet[i]
        there <- total(fleet, m$catch$in_weight[i])
        rate[i] <- m$catch$catch[i] / (there + 1e-6)
        took[i] <- rate[i] * there
        catch_at_age[[i]] <- rate[i] * total(fleet, FALSE, "age")
        k <- nrow(m$snapshot) + which(weighted$step == s & weighted$fleet == fleet)
        samples[[k]] <- samples[[k]] + rate[i] * total(fleet, FALSE, "length")
      }
      for (i in rows) N <- N - catch_at_age[[i]]
    }
    N <- N * m$S^(1 - now)
    N <- rbind(0, N[1, ], N[2, ] + N[3, ])
    SB <- sum(N * m$f)
    spawning <- c(spawning, SB)
    N[1, ] <- alpha * SB / (beta + SB) * m$shares
    numbers <- c(numbers, list(N))
  }
  list(numbers = numbers, spawning = spawning, vulnerable = vulnerable, rate = rate,
       catch = took, catch_at_age = catch_at_age, samples = samples)
}

# The expected proportions of every sample: a length and a weight sample of each.
s58_expected <- function(samples) {
  unlist(lapply(samples, function(at_length) {
    lapply(s58_rebin, function(rebin) {
      binned <- numeric(nrow(rebin))
      for (b in seq_along(binned)) binned[b] <- sum(rebin[b, ] * at_length)
      binned / sum(binned)
    })
  }), recursive = FALSE, use.names = FALSE)
}
# Minus the log density of the index values 100 (SD 0.2, extra SD exp(-20), q = 1) and of the
# compositions s58_observed.
s58_nll <- function(m, selected) {
  r <- s58_reference(m, selected)
  index <- -sum(dnorm(log(100), log(r$vulnerable), 0.2, log = TRUE))
  p <- s58_expected(r$samples)
  comp <- vapply(seq_along(p), function(i) {
    x <- s58_observed[[2 - i %% 2]]
    -(lgamma(sum(x) + 1) - sum(lgamma(x + 1)) + sum(x * log(p[[i]])))
  }, 1)
  odd <- seq_along(p) %% 2 == 1
  c(index = index, length_composition = sum(comp[odd]), weight_composition = sum(comp[!odd]))
}

# The engine's tables -------------------------------------------------------------------------

# `value` is options$length_within_age.
s58_model <- function(m, value) {
  curves <- c(m$at_length, m$at_age)
  n_step <- length(m$biology)
  x <- s299_model(S = m$S, w = m$weight_at_age, f = m$f, B0 = exp(m$log_B0), n_step = n_step,
                  sel = lapply(curves, function(s) numeric(3)), catch = m$catch,
                  index = m$index, snapshot = m$snapshot, initial_f = m$initial_f,
                  shares = m$shares)
  x$options$length_within_age <- value
  if (!is.null(m$tails)) x$options$length_grid_tails <- m$tails
  x$options$catchability_unit <- "uncentred"
  x$index_obs[] <- log(100)
  n_bin <- length(m$edges) - 1L
  x$length_bins <- data.frame(bin = seq_len(n_bin), lower = m$edges[-(n_bin + 1L)],
                              upper = m$edges[-1L],
                              mid = (m$edges[-1L] + m$edges[-(n_bin + 1L)]) / 2)

  # Selectivity: the values of each fleet, one after the other.
  is_curve <- x$versions$quantity == "selectivity_age"
  length_fleet <- is_curve & x$versions$name %in% names(m$at_length)
  # s299_model() writes the unused component of each fleet as a version "none".
  unused <- x$versions$quantity == "selectivity_length"
  x$versions$quantity[unused & x$versions$name %in% names(m$at_length)] <- "selectivity_age"
  x$versions$quantity[length_fleet] <- "selectivity_length"
  x$versions$form[length_fleet] <- "s58_at_bin"
  x$versions$basis[length_fleet] <- "length"
  x$selectivity <- engine_selectivity_table(at_length = x$versions$version[length_fleet],
                                            at_age = x$versions$version[is_curve & !length_fleet])
  ids <- x$versions$version[is_curve]
  stopifnot(identical(x$versions$name[is_curve], names(curves)))
  value_rows <- function(version, parameter, position, index = rep(1L, length(position))) {
    data.frame(version = version, index = as.integer(index), parameter = parameter,
               position = as.integer(position))
  }
  set <- function(x, version, rows) {
    x$version_values <- rbind(x$version_values[!x$version_values$version %in% version, ], rows)
    x
  }
  x$parameters$par_sel <- unlist(curves, use.names = FALSE)
  x <- set(x, ids, value_rows(rep(ids, lengths(curves)), "par_sel", seq_len(sum(lengths(curves))),
                              sequence(lengths(curves))))

  # Growth, its SD and the length-weight relationship: a version and a biology per step.
  at <- function(name) vapply(m$biology, `[[`, 1, name)
  x$parameters[c("log_L1", "log_L2", "log_k", "log_SD1", "log_SD2")] <-
    lapply(list(at("L1"), at("L2"), at("k"), at("sd"), at("sd")), log)
  x$parameters$log_CV1 <- x$parameters$log_CV2 <- NULL
  x$constants[c("lw_a", "lw_b", "A1", "A2")] <- list(at("a"), at("b"), 1, 3)
  x$versions$form[x$versions$quantity == "growth_variability"] <- "sd"
  first <- x$biology
  names_of <- list(growth = c("log_L1", "log_L2", "log_k"),
                   growth_variability = c("log_SD1", "log_SD2"),
                   length_weight = c("lw_a", "lw_b"))
  for (s in seq_len(n_step)) {
    row <- first
    row$biology <- s
    for (q in names(names_of)) {
      if (s > 1L) {
        new <- x$versions[x$versions$version == first[[q]], ]
        new$version <- row[[q]] <- max(x$versions$version) + 1L
        new$name <- paste0("step", s)
        x$versions <- rbind(x$versions, new)
      }
      rows <- value_rows(row[[q]], names_of[[q]], rep(s, length(names_of[[q]])))
      if (q == "growth") rows <- rbind(rows, value_rows(row[[q]], c("A1", "A2"), c(1, 1)))
      x <- set(x, row[[q]], rows)
    }
    x$biology <- if (s == 1L) row else rbind(x$biology, row)
  }
  later <- !is.na(x$events$biology) & x$events$step > 1L
  x$events$biology[later] <- x$events$step[later]

  # Weight.
  if (m$weight == "relationship") x$biology$weight <- NA_integer_
  if (m$weight %in% c("length", "age") && !isTRUE(m$keep_relationship)) {
    x$biology$length_weight <- NA_integer_
  }
  if (m$weight == "length") {
    id <- first$weight
    x$versions$basis[x$versions$version == id] <- "length"
    x$constants$weight <- m$weight_at_length
    x <- set(x, id, value_rows(id, "weight", seq_len(n_bin), seq_len(n_bin)))
  }

  # A length and a weight sample of every accumulator.
  step <- c(m$snapshot$step, unique(m$catch[c("step", "fleet")])$step)
  records <- data.frame(accumulator = rep(seq_along(step), each = 2), partition_set = 1L,
                        scheme = 1:2)
  records$type <- c("length", "weight")
  obs <- rep(s58_observed, length(step))
  end <- cumsum(lengths(obs))
  constants <- .opal_composition_constants(obs, vapply(obs, sum, 1), FALSE)
  x$composition_records <- cbind(record = seq_len(nrow(records)), records, data.frame(
    component = paste0(records$type, "_composition"), n = vapply(obs, sum, 1),
    obs_start = end - lengths(obs) + 1L, obs_end = end, distribution = "multinomial",
    constant = 0, constant_form = "proportions", dispersion = NA_integer_,
    biology = step[records$accumulator], lambda = 1,
    fleet = x$accumulators$fleet[records$accumulator], year = step[records$accumulator]))
  x$composition_records$cells <- constants$cells
  x$composition_records$log_norm <- constants$log_norm
  x$comp_obs <- unlist(obs, use.names = FALSE)
  x$schemes <- lapply(names(s58_rebin), function(type) list(type = type, rebin = s58_rebin[[type]]))
  row.names(x$composition_records) <- NULL
  x
}

# Calls to opal ------------------------------------------------------------------------------

s58_engine <- function(x, parameters = x$parameters) {
  .opal_engine(parameters, x, keep_history = TRUE)
}
# Expected proportions of every record, from the results of a walk.
s58_proportions <- function(x, walk) {
  lapply(.opal_composition_expected(x$composition_records, walk, x), function(e) as.numeric(e$p))
}
s58_terms <- function(x, parameters = x$parameters) unlist(.opal_engine_terms(parameters, x))
s58_object <- function(x, map = list()) {
  .opal_engine_object(x, .opal_engine_objective, map = map, silent = TRUE)
}
s58_removal <- function(...) .opal_harvest_rate_removal(..., NULL, list(
  penalty_reads = "largest_rate", cap_eps = 0.001, catch_penalty_eps = 0.001))
