# Models for the spec tests of #299 (test-spec-299-engine.R, test-spec-299-cap.R): the
# engine's input tables (ENGINE-SPEC section 3) written by hand, so that every number
# is round, and an independent walk in plain R from the equations of sections 4 and 5.
# No engine function is called here.

# A selectivity form whose values are selectivity at age itself. Registered for the
# calling test only; the engine must take it from the registry entry (#297, #384).
s299_register <- function(env = parent.frame()) {
  forms <- .opal_forms
  forms$selectivity_age$forms$s299_at_age <- .opal_form_entry(
    "selectivity", count = "age", engine = function(x, par, ...) par[seq_along(x)])
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

s299_df <- function(...) data.frame(..., stringsAsFactors = FALSE)

# `youngest`: whether the youngest age class counts in spawning output, as the form in
# `options$spawning_classes` (decision of 2026-12-24): "out" under the default preset,
# neither in B0 nor in the walk; "in" under the legacy preset, 0.2.0's rule.
# A model. `S`: survival over one step at age, so M per step = -log(S). `sel`: named
# list of selectivity at age, one per fleet. `catch`, `index`, `snapshot`: one row per
# removal of a fleet, index value and snapshot, with `step`, `fraction` and `fleet`
# (catch also `catch`, `in_weight`, `fraction_end`, `weighted`). `initial_f`: named F
# per step. Spawning potential is maturity 1 x fecundity f x sex ratio 1.
s299_model <- function(S = c(0.8, 0.5, 0.6), w = c(1, 3, 4), f = c(0, 2, 5),
                       B0 = 660, h = 0.75, sigma = 0.6, n_step = 1L,
                       sel = list(a = c(0, 0.5, 1), b = c(1, 0.5, 0), one = c(1, 1, 1)),
                       catch = NULL, index = NULL, snapshot = NULL, initial_f = NULL,
                       initial_f_pulses = 1L, z = NULL, z_bias = 0, rdev = rep(0, n_step),
                       bias = 0, shares = 1, penalty_reads = "largest_rate",
                       cap_eps = 0.001, catch_penalty_eps = 0.001, youngest = "out",
                       length_within_age = "selected") {
  n_age <- length(S)
  n_part <- length(shares)
  fleets <- names(sel)
  rows <- function(x, ...) {
    if (is.null(x)) return(NULL)
    defaults <- list(...)
    for (name in names(defaults)) if (is.null(x[[name]])) x[[name]] <- defaults[[name]]
    x
  }
  catch <- rows(catch, in_weight = FALSE, fraction_end = NA_real_, weighted = FALSE)
  index <- rows(index, in_weight = FALSE)
  snapshot <- rows(snapshot)

  # Versions.
  v <- s299_df(quantity = c("stock_recruit", "natural_mortality", "maturity", "fecundity",
                            "sex_ratio", "weight", "growth", "growth_variability",
                            "length_weight", "catchability",
                            rep("selectivity_age", length(fleets)),
                            rep("selectivity_length", length(fleets))),
               name = c("stock", rep("base", 8), "srv", fleets, fleets),
               form = c("beverton_holt", rep("vector", 5), "von_bertalanffy", "cv", "power",
                        "estimated", rep("s299_at_age", length(fleets)),
                        rep("none", length(fleets))),
               basis = c(NA, rep("age", 5), rep(NA, 4), rep(NA, 2 * length(fleets))))
  v <- cbind(version = seq_len(nrow(v)), v)
  id <- function(q, name = "base") v$version[v$quantity == q & v$name == name]
  sel_id <- function(fleet) {
    unname(vapply(fleet, function(f) id("selectivity_age", f), integer(1)))
  }
  target <- ifelse(v$quantity == "stock_recruit", "stock",
                   ifelse(v$quantity %in% c("catchability", "selectivity_age",
                                            "selectivity_length"), v$name, NA_character_))
  version_index <- do.call(rbind, lapply(seq_len(n_part), function(p) {
    s299_df(quantity = v$quantity, target = target, partition = p, from_step = 1L,
            version = v$version)
  }))

  # Parameters and constants.
  parameters <- list(log_B0 = log(B0), log_h = log(h), log_sigma_r = log(sigma),
                     rdev_est = rdev, log_cpue_q = 0, cpue_creep = 0, log_cpue_tau = -20,
                     log_cpue_omega = 0, par_sel = unname(unlist(sel)),
                     log_L1 = log(20), log_L2 = log(80), log_k = log(0.3),
                     log_CV1 = log(0.1), log_CV2 = log(0.1))
  if (!is.null(initial_f)) parameters$log_init_F_f <- unname(log(initial_f))
  if (!is.null(z)) parameters$init_rdev_a <- z
  constants <- list(M = -log(S), maturity = rep(1, n_age), fecundity = f,
                    sex_ratio = rep(1, n_age), weight = w, A1 = 1, A2 = n_age,
                    lw_a = 1e-5, lw_b = 3)
  value <- function(version, parameter, index, position = index) {
    s299_df(version = version, index = as.integer(index), parameter = parameter,
            position = as.integer(position))
  }
  version_values <- do.call(rbind, c(
    list(value(id("stock_recruit", "stock"), c("log_B0", "log_h", "log_sigma_r"), 1),
         value(id("natural_mortality"), "M", seq_len(n_age)),
         value(id("maturity"), "maturity", seq_len(n_age)),
         value(id("fecundity"), "fecundity", seq_len(n_age)),
         value(id("sex_ratio"), "sex_ratio", seq_len(n_age)),
         value(id("weight"), "weight", seq_len(n_age)),
         value(id("growth"), c("log_L1", "log_L2", "log_k", "A1", "A2"), 1),
         value(id("growth_variability"), c("log_CV1", "log_CV2"), 1),
         value(id("length_weight"), c("lw_a", "lw_b"), 1),
         value(id("catchability", "srv"), "log_cpue_q", 1)),
    lapply(seq_along(fleets), function(k) {
      value(sel_id(fleets[k]), "par_sel", seq_len(n_age), (k - 1) * n_age + seq_len(n_age))
    })))

  # Partitions.
  sets <- list(all = seq_len(n_part))
  if (n_part > 1) sets <- c(sets, stats::setNames(as.list(seq_len(n_part)),
                                                  paste0("p", seq_len(n_part))))
  partitions <- s299_df(partition = seq_len(n_part),
                        name = if (n_part > 1) paste0("p", seq_len(n_part)) else "all",
                        sex = NA_character_, area = NA_character_, morph = NA_character_,
                        natal_origin = NA_character_)

  # Accumulators: one per snapshot row's (step, fraction, fleet), one per fleet and step
  # of catch-weighted catch.
  acc <- s299_df(accumulator = integer(), fleet = character(), form = character(),
                 step = integer(), fraction = numeric())
  add <- function(x, form, fraction) {
    s299_df(accumulator = nrow(acc) + seq_along(x$step), fleet = x$fleet, form = form,
            step = x$step, fraction = fraction)
  }
  if (!is.null(snapshot)) acc <- rbind(acc, add(snapshot, "snapshot", snapshot$fraction))
  if (!is.null(catch) && any(catch$weighted)) {
    one <- unique(catch[catch$weighted, c("step", "fleet")])
    acc <- rbind(acc, add(one, "catch_weighted", NA_real_))
  }

  # Events, in the order of R10.
  events <- list()
  event <- function(step, fraction, kind, ref = NA, end = NA_real_, fished = NA) {
    events[[length(events) + 1L]] <<- s299_df(
      step = as.integer(step), fraction = fraction, fraction_end = end, kind = kind,
      ref = as.integer(ref), biology = 1L, fished = fished)
  }
  removal_keys <- if (is.null(catch)) character() else unique(paste(catch$step, catch$fraction))
  removal_event <- integer(if (is.null(catch)) 0L else nrow(catch))
  index_event <- integer(if (is.null(index)) 0L else nrow(index))
  settlement <- NULL
  event(0, 1, "spawning", 1)
  for (s in seq_len(n_step)) {
    at <- function(x) if (is.null(x)) numeric() else x$fraction[x$step == s]
    ends <- if (is.null(catch)) numeric() else catch$fraction_end[catch$step == s]
    times <- sort(unique(c(0, at(index), at(snapshot), at(catch), ends[!is.na(ends)])))
    times <- times[times < 1]
    owned <- -1
    for (j in seq_along(times)) {
      t <- times[j]
      next_t <- if (j < length(times)) times[j + 1L] else 1
      for (i in which(index$step == s & index$fraction == t)) {
        event(s, t, "index", i)
        index_event[i] <- length(events)
      }
      for (i in which(acc$form == "snapshot" & acc$step == s & acc$fraction == t)) {
        event(s, t, "snapshot", i)
      }
      i <- which(catch$step == s & catch$fraction == t)
      if (length(i)) {
        end <- catch$fraction_end[i[1]]
        event(s, t, "removal", match(paste(s, catch$fraction[i[1]]), removal_keys), end)
        removal_event[i] <- length(events)
        if (!is.na(end)) owned <- t
      }
      event(s, t, "survival", end = next_t, fished = t != owned)
    }
    event(s, 1, "ageing")
    event(s, 1, "spawning", s + 1L)
    for (p in seq_len(n_part)) {
      k <- (s - 1L) * n_part + p
      event(s, 1, "settlement", k)
      settlement <- rbind(settlement, s299_df(
        settlement = k, event = length(events), step = s, deviation = k, pool = 1L,
        partition_set = if (n_part > 1) p + 1L else 1L, share = shares[p],
        bias_adjustment = bias, spawning_record = s + 1L))
    }
  }
  event(n_step, 1, "terminal")
  events <- do.call(rbind, events)
  events$biology[events$kind %in% c("ageing", "settlement", "terminal")] <- NA_integer_
  events <- cbind(event = seq_len(nrow(events)), events)

  removals <- s299_df(event = integer(), fleet = character(), catch = numeric(),
                      in_weight = logical(), selectivity = integer(), accumulator = integer())
  if (!is.null(catch)) {
    weighted <- acc[acc$form == "catch_weighted", ]
    removals <- s299_df(
      event = removal_event, fleet = catch$fleet, catch = catch$catch,
      in_weight = catch$in_weight, selectivity = sel_id(catch$fleet),
      accumulator = ifelse(catch$weighted, weighted$accumulator[match(
        paste(catch$step, catch$fleet), paste(weighted$step, weighted$fleet))], NA_integer_))
    removals <- removals[order(removals$event), , drop = FALSE]
    row.names(removals) <- NULL
  }
  accumulators <- acc[c("accumulator", "fleet", "form")]
  added <- function(k, fun) {
    x <- c(events$event[events$kind == "snapshot" & events$ref %in% k],
           removals$event[removals$accumulator %in% k])
    as.integer(fun(x))
  }
  accumulators$open <- vapply(acc$accumulator, added, integer(1), fun = min)
  accumulators$close <- vapply(acc$accumulator, added, integer(1), fun = max)
  accumulators$selectivity <- if (nrow(acc)) {
    ifelse(acc$form == "snapshot", sel_id(acc$fleet), NA_integer_)
  } else integer()

  n_index <- length(index_event)
  index_records <- s299_df(
    event = index_event, index = rep("srv", n_index), row = seq_len(n_index),
    obs = seq_len(n_index), sd_log = rep(0.2, n_index), lambda = rep(1, n_index),
    selectivity = if (n_index) sel_id(index$fleet) else integer(),
    catchability = rep(id("catchability", "srv"), n_index),
    in_weight = if (n_index) index$in_weight else logical(),
    creep_step = seq_len(n_index) - 1L, creep = rep(1L, n_index),
    hyperstability = rep(NA_integer_, n_index), extra_sd = rep(1L, n_index))

  biology <- s299_df(
    biology = 1L, fraction = 0, partition_set = 1L, growth = id("growth"),
    growth_variability = id("growth_variability"),
    natural_mortality = id("natural_mortality"), maturity = id("maturity"),
    fecundity = id("fecundity"), sex_ratio = id("sex_ratio"),
    spawning_potential = NA_integer_, weight = id("weight"),
    length_weight = id("length_weight"))
  initial_removals <- s299_df(
    fleet = names(initial_f) %||% character(), initial_f = seq_along(initial_f),
    selectivity = if (length(initial_f)) sel_id(names(initial_f)) else integer(),
    source = rep("parameters", length(initial_f)))
  initial_ages <- if (is.null(z)) {
    s299_df(age_class = integer(), deviation = integer(), bias_adjustment = numeric())
  } else {
    s299_df(age_class = seq_len(n_age), deviation = seq_len(n_age),
            bias_adjustment = rep_len(z_bias, n_age))
  }
  n_dev <- nrow(settlement)
  list(
    steps = s299_df(step = seq_len(n_step), year = 2000L + seq_len(n_step), step_in_year = 1L,
                    t_start = 2000 + seq_len(n_step), dt = 1),
    events = events, removals = removals, index_records = index_records,
    accumulators = accumulators,
    composition_records = s299_df(record = integer(), accumulator = integer()),
    schemes = list(), partitions = partitions, partition_sets = sets, length_bins = NULL,
    versions = v, version_index = version_index, version_values = version_values,
    # The number of a selectivity is that of its version, for every partition.
    selectivity = engine_selectivity_table(at_age = sel_id(fleets)),
    not_run = character(), biology = biology, initial_removals = initial_removals,
    initial_ages = initial_ages,
    settlement = settlement,
    # Every partition of a step takes that step's deviation.
    deviation_map = list(entries = s299_df(row = seq_len(n_dev), column = settlement$step,
                                           weight = rep(1, n_dev))),
    # The density counts every deviation once (#361).
    deviation_terms = do.call(rbind, lapply(c("rdev_est", "init_rdev_a"), function(name) {
      n <- length(parameters[[name]])
      s299_df(parameter = rep(name, n), position = seq_len(n), count = rep(1, n))
    })),
    parameters = parameters, map = list(),
    bounds = s299_df(parameter = character(), position = integer(), lower = numeric(),
                     upper = numeric()),
    priors = s299_df(parameter = character(), position = integer(), distribution = character(),
                     par1 = numeric(), par2 = numeric(), lambda = numeric(), use = logical()),
    random = character(), phases = NULL, constants = constants, index_obs = rep(0, n_index),
    comp_obs = numeric(),
    options = list(n_age = as.integer(n_age), first_age = 1, first_growth_age = 1,
                   growth_cv_outside = "held",
                   growth_plus_group = "none", initial_state = "equilibrium",
                   initial_f_pulses = as.integer(initial_f_pulses),
                   catchability_unit = "centred", prior_mapped_only = FALSE,
                   lambda_recruitment = 1, lambda_initial_recruitment = 1, lambda_prior = 1,
                   lambda_penalty = 1, catch_method = "harvest_rate",
                   penalty_reads = penalty_reads, length_within_age = length_within_age,
                   length_grid_tails = "renormalise", cap_eps = cap_eps,
                   catch_penalty_eps = catch_penalty_eps,
                   spawning_classes = c(out = "from_second", `in` = "all")[[youngest]]))
}

# The cap of ENGINE-SPEC section 5 in plain numbers, without overflow.
s299_cap_by_hand <- function(hmax, eps = 0.001) {
  z <- (hmax / (1 - eps * log(2)) - 1) / eps
  1 / (1 + eps * (pmax(z, 0) + log1p(exp(-abs(z)))))
}

# Survivorship of a recruit (4.3): `S` at age, plus group at the end.
s299_survivorship <- function(S) {
  n <- length(S)
  L <- c(1, cumprod(S[-n]))
  L[n] <- L[n] / (1 - S[n])
  L
}

# An independent walk of the tables above: ENGINE-SPEC sections 4 and 5 line by line,
# in plain R that also tapes. Only what the hand models use (vectors at age, the toy
# selectivity, partitions with their own settlement row).
s299_loop <- function(x, p = x$parameters, keep_history = TRUE) {
  "[<-" <- RTMB::ADoverload("[<-")
  "c" <- RTMB::ADoverload("c")
  b <- x$biology
  value <- function(version, parameter) {
    r <- x$version_values[x$version_values$version == version &
                            x$version_values$parameter == parameter, ]
    r <- r[order(r$index), ]
    from <- if (parameter %in% names(p)) p else x$constants
    from[[parameter]][r$position]
  }
  M <- value(b$natural_mortality, "M")
  w <- value(b$weight, "weight")
  f <- value(b$sex_ratio, "sex_ratio") * value(b$maturity, "maturity") *
    value(b$fecundity, "fecundity")
  if (identical(x$options$spawning_classes, "from_second")) f[1] <- 0
  n_age <- length(M)
  n_part <- nrow(x$partitions)
  n_step <- nrow(x$steps)
  sel <- function(version) value(version, "par_sel")
  B0 <- exp(p$log_B0)
  h <- exp(p$log_h)
  sigma <- exp(p$log_sigma_r)
  low <- function(y, eps = 0.001) {
    short <- (abs(y - eps) - (y - eps)) / 2
    over <- (abs(y - eps) + (y - eps)) / 2
    list(value = (eps + over) / (1 + short / eps), penalty = sum(short * short) / eps)
  }
  surv <- function(S) {
    L <- numeric(n_age) + B0 * 0
    L[1] <- 1
    for (a in seq_len(n_age - 1)) L[a + 1] <- L[a] * S[a]
    L[n_age] <- L[n_age] / (1 - S[n_age])
    L
  }
  first <- x$settlement[x$settlement$step == 1, ]
  e <- numeric(n_part)
  for (i in seq_len(nrow(first))) {
    set <- x$partition_sets[[first$partition_set[i]]]
    e[set] <- e[set] + first$share[i] / length(set)
  }
  S0 <- exp(-M)
  L0 <- surv(S0)
  R0 <- B0 / sum(L0 * f)
  alpha <- 4 * h * R0 / (5 * h - 1)
  beta <- B0 * (1 - h) / (5 * h - 1)
  k <- x$options$initial_f_pulses
  once <- numeric(n_age) + 1 + B0 * 0
  ir <- x$initial_removals
  for (i in seq_len(nrow(ir))) {
    F_i <- exp(p$log_init_F_f[ir$initial_f[i]])
    once <- once - (1 - exp(-F_i / k)) * sel(ir$selectivity[i])
  }
  floor_once <- low(once)
  power <- floor_once$value
  for (i in seq_len(k - 1)) power <- power * floor_once$value
  LF <- surv(S0 * power)
  floor_r <- low((alpha - beta / sum(LF * f)) / R0)
  R1 <- R0 * floor_r$value
  initial_penalty <- floor_once$penalty + floor_r$penalty
  d <- numeric(n_age) + 1 + B0 * 0
  ia <- x$initial_ages
  for (i in seq_len(nrow(ia))) {
    d[ia$age_class[i]] <- exp(p$init_rdev_a[ia$deviation[i]] -
                                ia$bias_adjustment[i] * sigma * sigma / 2)
  }
  N <- matrix(0, n_age, n_part) + B0 * 0
  N0 <- N
  for (j in seq_len(n_part)) {
    N[, j] <- R1 * e[j] * LF * d
    N0[, j] <- R0 * e[j] * L0 * d
  }
  rdev <- rep(0, max(x$settlement$deviation)) + B0 * 0
  entries <- x$deviation_map$entries
  for (i in seq_len(nrow(entries))) {
    rdev[entries$row[i]] <- rdev[entries$row[i]] + entries$weight[i] * p$rdev_est[entries$column[i]]
  }
  hsum <- function(y) { s <- 0 * B0; for (j in seq_len(n_part)) s <- s + y[, j]; s }

  zero <- matrix(0, n_age, n_part) + B0 * 0
  SB <- numeric(n_step + 1) + B0 * 0
  SB0 <- SB
  V <- numeric(nrow(x$index_records)) + B0 * 0
  A <- lapply(seq_len(nrow(x$accumulators)), function(i) zero)
  rm <- x$removals
  catch_at_age <- vector("list", nrow(rm))
  rate <- not_taken <- took <- numeric(nrow(rm)) + B0 * 0
  cap_all <- removal_penalty <- B0 * 0
  cap_all <- cap_all[0]
  removal_penalty <- removal_penalty[0]
  recruits <- recruits0 <- numeric(nrow(x$settlement)) + B0 * 0
  starts <- list(N)
  starts0 <- list(N0)
  penalty <- initial_penalty
  ev <- x$events
  eps <- x$options$cap_eps
  eps_pen <- x$options$catch_penalty_eps
  for (i in seq_len(nrow(ev))) {
    ref <- ev$ref[i]
    kind <- ev$kind[i]
    if (kind == "spawning") {
      SB[ref] <- sum(hsum(N) * f)
      SB0[ref] <- sum(hsum(N0) * f)
    } else if (kind == "index") {
      r <- x$index_records[ref, ]
      V[ref] <- sum(hsum(N) * sel(r$selectivity) * (if (r$in_weight) w else 1)) + 1e-6
    } else if (kind == "snapshot") {
      s_a <- sel(x$accumulators$selectivity[ref])
      for (j in seq_len(n_part)) A[[ref]][, j] <- N[, j] * s_a
    } else if (kind == "removal") {
      rows <- which(rm$event == ev$event[i])
      u <- numeric(length(rows)) + B0 * 0
      total <- numeric(n_age) + B0 * 0
      for (m in seq_along(rows)) {
        row <- rows[m]
        s_a <- sel(rm$selectivity[row])
        u[m] <- rm$catch[row] / (sum(hsum(N) * s_a * (if (rm$in_weight[row]) w else 1)) + 1e-6)
        total <- total + u[m] * s_a
      }
      hmax <- total[1]
      for (a in seq_len(n_age)[-1]) hmax <- (hmax + total[a] + abs(hmax - total[a])) / 2
      # Default preset: the penalty reads the largest rate, and on top of it for each fleet
      # what the 1e-6 keeps from the rate that takes its whole catch, at the fleet's own
      # largest selectivity (#351, a bound on that rate: exact for one fleet).
      demand <- if (x$options$penalty_reads == "sum_of_rates") sum(u) else {
        top <- hmax
        for (m in seq_along(rows)) {
          row <- rows[m]
          s_a <- sel(rm$selectivity[row])
          can_take <- sum(hsum(N) * s_a * (if (rm$in_weight[row]) w else 1))
          own <- s_a[1]
          for (a in seq_len(n_age)[-1]) own <- (own + s_a[a] + abs(own - s_a[a])) / 2
          top <- top + rm$catch[row] * own * 1e-6 / ((can_take + 1e-24) * (can_take + 1e-6))
        }
        top
      }
      v_pen <- eps_pen * RTMB::logspace_add((eps_pen - (1 - demand)) / eps_pen, 0)
      pen <- v_pen * v_pen / eps_pen
      # Catch that a fleet cannot find (#351, decision of 2026-12-24), default preset
      # only: per fleet with a catch, from what it can take before the removal.
      if (x$options$penalty_reads == "largest_rate") {
        for (m in which(rm$catch[rows] > 0)) {
          row <- rows[m]
          can_take <- sum(hsum(N) * sel(rm$selectivity[row]) *
                            (if (rm$in_weight[row]) w else 1))
          over <- log((can_take + 1e-6) / (can_take + 1e-24)) - 1e-6
          over <- (abs(over) + over) / 2
          pen <- pen + over * over / eps_pen
        }
      }
      hlim <- 1 - eps * log(2)
      cap <- 1 / (1 + eps * RTMB::logspace_add((hmax / hlim - 1) / eps, 0))
      penalty <- penalty + pen
      cap_all <- c(cap_all, cap)
      removal_penalty <- c(removal_penalty, pen)
      for (m in seq_along(rows)) {
        row <- rows[m]
        s_a <- sel(rm$selectivity[row])
        taken <- zero
        for (j in seq_len(n_part)) taken[, j] <- u[m] * cap * s_a * N[, j]
        catch_at_age[[row]] <- taken
        rate[row] <- u[m] * cap
        took[row] <- sum(hsum(taken) * (if (rm$in_weight[row]) w else 1))
        not_taken[row] <- rm$catch[row] - took[row]
        acc <- rm$accumulator[row]
        if (!is.na(acc)) A[[acc]] <- A[[acc]] + taken
      }
      for (j in seq_len(n_part)) N[, j] <- N[, j] * (1 - total * cap)
    } else if (kind == "survival") {
      s_a <- exp(-M * (ev$fraction_end[i] - ev$fraction[i]))
      for (j in seq_len(n_part)) {
        if (ev$fished[i]) N[, j] <- N[, j] * s_a
        N0[, j] <- N0[, j] * s_a
      }
    } else if (kind == "ageing") {
      age <- function(y) {
        new <- zero
        for (j in seq_len(n_part)) {
          for (a in seq_len(n_age - 1)) new[a + 1, j] <- y[a, j]
          new[n_age, j] <- y[n_age - 1, j] + y[n_age, j]
        }
        new
      }
      N <- age(N)
      N0 <- age(N0)
    } else if (kind == "settlement") {
      r <- x$settlement[ref, ]
      set <- x$partition_sets[[r$partition_set]]
      k_sb <- r$spawning_record
      factor <- exp(rdev[r$deviation] - r$bias_adjustment * sigma * sigma / 2)
      recruits[ref] <- alpha * SB[k_sb] / (beta + SB[k_sb]) * factor
      recruits0[ref] <- alpha * SB0[k_sb] / (beta + SB0[k_sb]) * factor
      for (j in set) {
        N[1, j] <- N[1, j] + r$share / length(set) * recruits[ref]
        N0[1, j] <- N0[1, j] + r$share / length(set) * recruits0[ref]
      }
      if (ref == max(x$settlement$settlement[x$settlement$step == r$step])) {
        starts <- base::c(starts, list(N))
        starts0 <- base::c(starts0, list(N0))
      }
    }
  }
  out <- list(spawning_output = SB, spawning_output_unfished = SB0, vulnerable = V,
              compositions = A, biology = list(list(natural_mortality = M, spawning_potential = f)),
              penalty = penalty, initial_penalty = initial_penalty, numbers_end = N,
              numbers_unfished_end = N0, B0 = B0, R0 = R0, alpha = alpha, beta = beta,
              sigma_r = sigma)
  if (keep_history) {
    stack <- function(y) {
      array(unlist(y), dim = base::c(n_age, n_part, n_step + 1))
    }
    out <- base::c(out, list(
      numbers = stack(starts), numbers_unfished = stack(starts0), recruits = recruits,
      recruits_unfished = recruits0, catch_at_age = catch_at_age, harvest_rate = rate,
      catch = took, catch_not_taken = not_taken, cap = cap_all,
      removal_penalty = removal_penalty))
  }
  out
}
