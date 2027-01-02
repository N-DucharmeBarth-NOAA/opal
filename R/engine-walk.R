# The new engine: initial state and walk (#299) ----------------------------------------
#
# dev/ENGINE-SPEC.md section 4. `.opal_engine()` runs the population model: the curves
# (R/engine-curves.R), the initial state, then the events of `inputs$events` in the order of
# their rows. It reads the parameters and the tables of .opal_engine_inputs(), nothing else
# (R4). opal_obj() uses it for a model set up with engine = "event_walk".
#
# N[age, partition] is the numbers at age in the fished population, N0 the same without
# fishing. Neither has a time dimension: an event replaces them (R20). A curve at age is
# [age, partition] too. An event names one number of `biology` and a fleet one of `selectivity`,
# which stand for the curves of every partition.
#
# Sources
# * Dynamics, initial equilibrium and its smooth floor: opal 0.2.0 (R/dynamics.R), which
#   Darcy Webber ported from their package sbt. The walk over a table of events, with a
#   state that has no time, is opal's own.
# * Bias adjustment of recruitment: Methot and Taylor (2011), as in Stock Synthesis.
# * Deviations by the step of spawning: Stock Synthesis, MULTIFAN-CL and opal 0.2.0.

# The model at `parameters`. On the tape (R25) it returns the records that likelihoods and
# default outputs need: `spawning_output` and `spawning_output_unfished` (element k: the
# start of step k; from step 2 on, before its recruits settle, which matters only where the
# youngest class spawns), `vulnerable` by index record, `compositions` by accumulator (numbers at
# age, before selectivity for a fleet with a curve in `selectivity_at_length`: R58),
# under `catchability_unit` "uncentred" `vulnerable_unfished`, also by index record,
# `penalty` (the total, with `initial_penalty`), the numbers after the last step
# (`numbers_end`, `numbers_unfished_end`), the curves, and the stock-recruit values.
# `keep_outputs = TRUE` adds `records`, what the rows of the table `outputs` need beside these
# (R/engine-outputs.R), which are in `inputs$outputs` but for the tape of the objective (R45).
# `keep_history = TRUE` is the numeric pass, which adds numbers at age by step, recruits, and
# per removal the catch at age, the harvest rate and the catch not taken, and maturity to
# `biology`.
.opal_engine <- function(parameters, inputs, keep_history = FALSE,
                         removal = .opal_removal_method(inputs$options$catch_method),
                         keep_outputs = keep_history || length(inputs$outputs) > 0L) {
  .opal_engine_check(inputs)
  curves <- .opal_engine_curves(parameters, inputs, with_maturity = keep_history)
  initial <- .opal_initial_state(parameters, inputs, curves)
  walk <- .opal_walk(initial$state, inputs$events, inputs, curves, initial$stock_recruit,
                     .opal_recruitment_multiplier(parameters, inputs), removal, keep_history,
                     keep_outputs)
  end <- walk$state
  walk$state <- NULL
  if (keep_outputs) walk$records$unfished_equilibrium <- .opal_unfished_equilibrium(
    initial, curves$biology[[.opal_engine_first_biology(inputs$events)]])
  walk$penalty <- walk$penalty + initial$penalty
  if (identical(inputs$options$catchability_unit, "uncentred")) {
    walk$vulnerable_unfished <- .opal_vulnerable_unfished(initial, inputs, curves)
  }
  c(walk, list(initial_penalty = initial$penalty, numbers_end = end$numbers,
               numbers_unfished_end = end$numbers_unfished), curves,
    # B0, alpha and beta only when the form returns them (R15).
    initial$stock_recruit[intersect(c("B0", "R0", "alpha", "beta"),
                                    names(initial$stock_recruit))],
    list(sigma_r = exp(parameters$log_sigma_r)))
}

# Initial state ------------------------------------------------------------------------

# Numbers at age per recruit, [age, partition]: `survival` over one step, `entry` the share
# of the recruits that enters each partition. The last class is a plus group (R24).
.opal_survivorship <- function(survival, entry) {
  "[<-" <- ADoverload("[<-")
  at <- function(a) if (is.null(dim(survival))) survival[a] else survival[a, ]
  n <- NROW(survival)
  L <- matrix(0, n, length(entry))
  L[1, ] <- entry
  for (a in seq_len(n - 1L)) L[a + 1L, ] <- L[a, ] * at(a)
  L[n, ] <- L[n, ] / (1 - at(n))
  L
}

# x where it is at least eps, and eps / (2 - x / eps), still positive, below; with a penalty
# on what is below. Without a branch, so that one tape holds at every x.
.opal_smooth_floor <- function(x, eps = 0.001) {
  distance <- x - eps
  shortfall <- (abs(distance) - distance) / 2
  excess <- (abs(distance) + distance) / 2
  list(value = (eps + excess) / (1 + shortfall / eps), penalty = sum(shortfall^2) / eps)
}

# The share of the recruits that enters each partition, summed over rows of `settlement`.
# The partitions of a row's set take equal parts.
.opal_settling_share <- function(settlement, partition_sets, n_partition) {
  share <- numeric(n_partition)
  for (i in seq_len(nrow(settlement))) {
    set <- partition_sets[[settlement$partition_set[i]]]
    share[set] <- share[set] + settlement$share[i] / length(set)
  }
  share
}

# The share of the first recruits that enters each partition.
.opal_first_entry <- function(inputs) {
  .opal_settling_share(inputs$settlement[inputs$settlement$step == 1L, ],
                       inputs$partition_sets, nrow(inputs$partitions))
}

# The equilibrium at the start of step 1 (R23): unfished numbers give R0 and the
# stock-recruit curve from B0 and steepness; numbers under the initial F, the recruitment of
# the fished state. Deviations by age class multiply both.
.opal_initial_state <- function(parameters, inputs, curves) {
  "[<-" <- ADoverload("[<-")
  b <- .opal_engine_first_biology(inputs$events)
  M <- curves$biology[[b]]$natural_mortality
  spawning_potential <- curves$biology[[b]]$spawning_potential
  entry <- .opal_first_entry(inputs)
  unfished <- .opal_survivorship(exp(-M), entry)
  version <- which(inputs$versions$quantity == "stock_recruit")
  stock_recruit <- .opal_engine_curve(version, NULL, parameters, inputs, list(
    spawning_per_recruit = sum(unfished * spawning_potential)))
  R0 <- stock_recruit$R0

  # Survival of the initial F, in `n_pulse` parts of a step.
  n_pulse <- inputs$options$initial_f_pulses
  x <- matrix(1, inputs$options$n_age, length(entry))
  r <- inputs$initial_removals
  held <- list(parameters = parameters, constants = inputs$constants)
  for (i in seq_len(nrow(r))) {
    log_F <- held[[r$source[i]]]$log_init_F_f
    u <- 1 - exp(-exp(log_F[r$initial_f[i]]) / n_pulse)
    x <- x - u * curves$selectivity[[b]][[r$selectivity[i]]]
  }
  pulse_survival <- .opal_smooth_floor(x)
  fished <- .opal_survivorship(exp(-M) * pulse_survival$value^n_pulse, entry)
  # Too high an initial F leaves no positive equilibrium.
  recruits <- .opal_smooth_floor(
    stock_recruit$equilibrium(sum(fished * spawning_potential)) / R0)

  N <- R0 * recruits$value * fished
  N0 <- R0 * unfished
  ages <- inputs$initial_ages
  if (nrow(ages)) {
    sigma_r <- exp(parameters$log_sigma_r)
    deviation <- rep(1, inputs$options$n_age)
    deviation[ages$age_class] <- exp(parameters$init_rdev_a[ages$deviation] -
                                       ages$bias_adjustment * 0.5 * sigma_r^2)
    N <- N * deviation
    N0 <- N0 * deviation
  }
  list(state = list(numbers = N, numbers_unfished = N0, spawning_output = list(),
                    spawning_output_unfished = list()),
       unfished_per_recruit = unfished, stock_recruit = stock_recruit,
       penalty = pulse_survival$penalty + recruits$penalty)
}

# The spawning output of each partition at the start without fishing and deviations. Their sum
# is B0.
.opal_unfished_equilibrium <- function(initial, biology) {
  initial$stock_recruit$R0 * colSums(initial$unfished_per_recruit * biology$spawning_potential)
}

# What each index would see of the unfished equilibrium at the start of step 1, by index record: one
# number for an index, with the selectivity and weight of its first record (R37). With one for each
# record, a change of selectivity would change what hyperstability is relative to.
.opal_vulnerable_unfished <- function(initial, inputs, curves) {
  "c" <- ADoverload("c")
  r <- inputs$index_records
  if (!nrow(r)) return(numeric())
  N <- initial$stock_recruit$R0 * initial$unfished_per_recruit
  first <- which(!duplicated(r$index))
  biology <- inputs$events$biology[match(r$event[first], inputs$events$event)]
  seen <- lapply(seq_along(first), function(i) {
    k <- first[i]
    at_age <- if (r$in_weight[k]) curves$selected_weight else curves$selectivity
    sum(N * at_age[[biology[i]]][[r$selectivity[k]]]) + 1e-6
  })
  do.call(c, seen)[match(r$index, r$index[first])]
}

# Walk ---------------------------------------------------------------------------------

# exp(rdev - b sigma_r^2 / 2) for each row of `settlement`, with rdev = M z (R33). Rows of
# settlement may share a deviation; one without an entry of M is 0.
.opal_recruitment_multiplier <- function(parameters, inputs) {
  "c" <- ADoverload("c")
  s <- inputs$settlement
  m <- inputs$deviation_map$entries
  z <- m$weight * parameters$rdev_est[m$column]
  rows <- factor(m$row, seq_len(max(s$deviation)))
  rdev <- do.call(c, unname(lapply(split(seq_len(nrow(m)), rows), function(k) sum(z[k]))))
  exp(rdev[s$deviation] - s$bias_adjustment * 0.5 * exp(parameters$log_sigma_r)^2)
}

# Every class moves up one; the last is a plus group and the first is empty until
# settlement.
.opal_walk_ageing <- function(N) {
  "[<-" <- ADoverload("[<-")
  n <- nrow(N)
  aged <- N
  aged[1, ] <- 0
  aged[-1L, ] <- N[-n, ]
  aged[n, ] <- aged[n, ] + N[n, ]
  aged
}

.opal_walk_survival <- function(N, survival) N * survival

# `recruits` has one value per partition. They are added to those already there.
.opal_walk_settlement <- function(N, recruits) {
  "[<-" <- ADoverload("[<-")
  N[1, ] <- N[1, ] + recruits
  N
}

# Survival over the interval of each `survival` event: `factor[[id]]`, made once per biology
# and distinct interval.
.opal_walk_survival_factors <- function(events, curves) {
  k <- which(events$kind == "survival")
  interval <- signif(events$fraction_end[k] - events$fraction[k], 12)
  key <- paste(events$biology[k], interval)
  first <- which(!duplicated(key))
  list(id = replace(rep(NA_integer_, nrow(events)), k, match(key, key[first])),
       factor = lapply(first, function(i) {
         exp(-curves$biology[[events$biology[k[i]]]]$natural_mortality * interval[i])
       }))
}

# Runs `events`, all or those of some steps, from `state`: a list with `numbers`,
# `numbers_unfished` and the spawning output of both so far, lists by spawning record. A
# random effect on the state (R22) would be one more element of it. The value has the state
# at the end and the records on the way; `penalty` is that of the removals. A record or a row
# that the model has and `events` do not reach is NA.
.opal_walk <- function(state, events, inputs, curves, stock_recruit, recruitment_multiplier,
                       removal = .opal_removal_method(inputs$options$catch_method),
                       keep_history = FALSE, keep_outputs = keep_history) {
  "c" <- ADoverload("c")
  "[<-" <- ADoverload("[<-")
  n_partition <- nrow(inputs$partitions)
  index <- inputs$index_records
  accumulators <- inputs$accumulators
  removals <- inputs$removals
  settlement <- inputs$settlement
  removals_of <- split(seq_len(nrow(removals)), factor(removals$event, events$event))
  settlement_of <- split(seq_len(nrow(settlement)), factor(settlement$event, events$event))
  survival <- .opal_walk_survival_factors(events, curves)
  share <- lapply(seq_len(nrow(settlement)), function(i) {
    .opal_settling_share(settlement[i, ], inputs$partition_sets, n_partition)
  })

  keeps_curve <- function(s) !is.null(curves$selectivity_at_length[[s]])

  N <- state$numbers
  N0 <- state$numbers_unfished
  SB <- state$spawning_output
  SB0 <- state$spawning_output_unfished
  vulnerable <- vector("list", nrow(index))
  compositions <- rep(list(matrix(0, nrow(N), n_partition)), nrow(accumulators))
  penalty <- 0
  # What the numeric pass keeps: the unfished numbers at the start of each step, by event the
  # removal's value, and by row of `settlement` the recruits.
  starts <- !duplicated(events$step) & events$step > 0L
  kept <- list(numbers_unfished = list(), taken = list(),
               recruits = rep(NA_real_, nrow(settlement)),
               recruits_unfished = rep(NA_real_, nrow(settlement)))
  # What the outputs need, and the numeric pass: the numbers at the start of each step, and by
  # record or row a value per partition.
  keep_outputs <- keep_outputs || keep_history
  records <- list(numbers = list(), spawning_output = list(), spawning_output_unfished = list(),
                  vulnerable = list(), recruits = list())

  for (e in seq_len(nrow(events))) {
    if (keep_history && starts[e]) kept$numbers_unfished <- c(kept$numbers_unfished, list(N0))
    if (keep_outputs && starts[e]) records$numbers <- c(records$numbers, list(N))
    ref <- events$ref[e]
    b <- events$biology[e]
    biology <- if (!is.na(b)) curves$biology[[b]]
    switch(events$kind[e],
      spawning = {
        SB[[ref]] <- sum(N * biology$spawning_potential)
        SB0[[ref]] <- sum(N0 * biology$spawning_potential)
        if (keep_outputs) {
          records$spawning_output[[ref]] <- colSums(N * biology$spawning_potential)
          records$spawning_output_unfished[[ref]] <- colSums(N0 * biology$spawning_potential)
        }
      },
      index = {
        at_age <- if (index$in_weight[ref]) curves$selected_weight else curves$selectivity
        # As in 0.2.0, 1e-6 keeps the logarithm finite.
        vulnerable[[ref]] <- sum(N * at_age[[b]][[index$selectivity[ref]]]) + 1e-6
        if (keep_outputs) {
          records$vulnerable[[ref]] <- colSums(N * at_age[[b]][[index$selectivity[ref]]])
        }
      },
      snapshot = {
        s <- accumulators$selectivity[ref]
        # The likelihood applies a curve at length after the numbers are at length (R58).
        compositions[[ref]] <- if (keeps_curve(s)) N else N * curves$selectivity[[b]][[s]]
      },
      removal = {
        k <- removals_of[[e]]
        s <- removals$selectivity[k]
        in_weight <- removals$in_weight[k]
        interval <- events$fraction_end[e] - events$fraction[e]
        taken <- removal(N, removals$catch[k], in_weight, curves$selectivity[[b]][s],
                         replace(curves$selected_weight[[b]][s], !in_weight, list(NULL)),
                         if (!is.na(interval)) biology$natural_mortality * interval,
                         inputs$options)
        .opal_check_removal(taken, length(k), dim(N))
        N <- taken$numbers
        penalty <- penalty + taken$penalty
        for (i in which(!is.na(removals$accumulator[k]))) {
          a <- removals$accumulator[k[i]]
          fish <- if (keeps_curve(s[i])) taken$available else taken$catch_at_age
          compositions[[a]] <- compositions[[a]] + fish[[i]]
        }
        if (keep_history) kept$taken[[as.character(events$event[e])]] <- taken
      },
      survival = {
        S <- survival$factor[[survival$id[e]]]
        # A removal that owns the interval has applied M to the fished numbers (R12).
        if (events$fished[e]) N <- .opal_walk_survival(N, S)
        N0 <- .opal_walk_survival(N0, S)
      },
      ageing = {
        N <- .opal_walk_ageing(N)
        N0 <- .opal_walk_ageing(N0)
      },
      settlement = for (i in settlement_of[[e]]) {
        k <- settlement$spawning_record[i]
        R <- stock_recruit$recruits(SB[[k]]) * recruitment_multiplier[i]
        R_unfished <- stock_recruit$recruits(SB0[[k]]) * recruitment_multiplier[i]
        N <- .opal_walk_settlement(N, share[[i]] * R)
        N0 <- .opal_walk_settlement(N0, share[[i]] * R_unfished)
        if (keep_outputs) records$recruits[[i]] <- share[[i]] * R
        if (keep_history) {
          kept$recruits[i] <- R
          kept$recruits_unfished[i] <- R_unfished
        }
      },
      # The last state is returned.
      terminal = NULL,
      stop("internal: unknown event \"", events$kind[e], "\".", call. = FALSE))
  }

  # A list by record as a vector of `n`.
  by_record <- function(x, n) {
    length(x) <- max(n, length(x))
    x[vapply(x, is.null, NA)] <- NA_real_
    if (length(x)) do.call(c, x) else numeric()
  }
  n_spawning <- sum(inputs$events$kind == "spawning")
  compositions[.opal_walk_not_reached(events, inputs)] <-
    list(matrix(NA_real_, nrow(N), n_partition))
  c(list(spawning_output = by_record(SB, n_spawning),
         spawning_output_unfished = by_record(SB0, n_spawning),
         vulnerable = by_record(vulnerable, nrow(index)),
         compositions = compositions, penalty = penalty,
         state = list(numbers = N, numbers_unfished = N0, spawning_output = SB,
                      spawning_output_unfished = SB0)),
    if (keep_outputs) {
      records$numbers <- c(records$numbers, list(N))
      list(records = records)
    },
    if (keep_history) {
      kept$numbers <- records$numbers
      kept$numbers_unfished <- c(kept$numbers_unfished, list(N0))
      .opal_walk_history(kept, inputs)
    })
}

# The accumulators that only events of the model outside `events` add to. One that no event
# adds to is 0 (R18).
.opal_walk_not_reached <- function(events, inputs) {
  adds <- function(e) {
    c(e$ref[e$kind == "snapshot"],
      inputs$removals$accumulator[inputs$removals$event %in% e$event])
  }
  setdiff(stats::na.omit(adds(inputs$events)), adds(events))
}

# The values of the numeric pass, from what the walk kept: `numbers` and `numbers_unfished`
# [age, partition, step], recruits included, with one step more than was walked; recruits by
# row of `settlement`, before `share`; by row of `removals` the catch at age in numbers, the
# harvest rate after the cap, the catch in the row's unit, the catch not taken (that of the
# data minus the catch, R53) and the penalty on catch that finds no fish (R29); and by removal
# event the cap, the largest harvest rate at age before the cap and the whole penalty. It works on
# the tape too: the check of posterior draws tapes it (.opal_taped_walk()).
.opal_walk_history <- function(kept, inputs) {
  "c" <- ADoverload("c")
  "[<-" <- ADoverload("[<-")
  by_step <- function(x) {
    out <- do.call(c, lapply(x, as.vector))
    dim(out) <- c(dim(x[[1L]]), length(x))
    out
  }
  r <- inputs$removals
  n <- nrow(r)
  walked <- match(r$event, names(kept$taken))
  position <- stats::ave(seq_len(n), r$event, FUN = seq_along)
  catch_at_age <- vector("list", n)
  harvest_rate <- catch <- not_taken <- lost_penalty <- rep(NA_real_, n)
  for (i in which(!is.na(walked))) {
    taken <- kept$taken[[walked[i]]]
    catch_at_age[[i]] <- taken$catch_at_age[[position[i]]]
    harvest_rate[i] <- taken$harvest_rate[position[i]]
    catch[i] <- taken$catch[position[i]]
    not_taken[i] <- r$catch[i] - catch[i]
    lost_penalty[i] <- (taken$lost_penalty %||% numeric(position[i]))[position[i]]
  }
  removal_events <- inputs$events$event[inputs$events$kind == "removal"]
  by_event <- function(name) {
    values <- lapply(as.character(removal_events), function(id) {
      kept$taken[[id]][[name]] %||% NA_real_
    })
    if (length(values)) do.call(c, values) else numeric()
  }
  list(numbers = by_step(kept$numbers), numbers_unfished = by_step(kept$numbers_unfished),
       recruits = kept$recruits, recruits_unfished = kept$recruits_unfished,
       catch_at_age = catch_at_age, harvest_rate = harvest_rate, catch = catch,
       catch_not_taken = not_taken, lost_catch_penalty = lost_penalty, cap = by_event("cap"),
       largest_harvest_rate = by_event("largest_rate"), removal_penalty = by_event("penalty"))
}

# A tape of `objective(parameters, inputs)`, a function that calls .opal_engine() itself: it
# can then evaluate the density of random deviations first (section 4.2). `...` goes to
# RTMB::MakeADFun(). .opal_make_tape_v7() calls it for an object.
.opal_engine_object <- function(inputs, objective, parameters = inputs$parameters,
                                map = inputs$map, random = inputs$random, ...) {
  # An error when the engine does not run the model, or when no class can replace the stock.
  .opal_engine_check(inputs)
  .opal_engine_youngest_spawning(inputs)
  # NULL without random effects: for names RTMB makes a second tape, also when all are fixed.
  random <- Filter(function(name) is.null(map[[name]]) || !all(is.na(map[[name]])), random)
  RTMB::MakeADFun(function(p) objective(p, inputs), parameters, map = map,
                  random = if (length(random)) random, ...)
}
