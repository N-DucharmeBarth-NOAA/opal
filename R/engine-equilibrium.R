# The equilibrium of the new engine under fixed harvest rates (#312) ---------------------
#
# For opal_msy(). One model year is repeated for ever: removals at a harvest rate in place of a known
# catch, recruitment from the stock-recruit curve without deviations, and everything else as the walk
# has it within a year (pulses, seasons, spawning and settlement at their times, partitions).
#
# The year is an average over steps of the model, for each season over its own steps (decided by the
# project lead, 2027-01-01). Selectivity is that of the steps `fished`, with the harvest rates as
# weights, so that the rate at age is the mean one. Biology (natural mortality, weight, growth under a
# curve at length, and spawning output) is the plain mean over the steps `living`, mostly the same ones.
#
# Given the rates every event but recruitment is linear in the numbers. So the numbers at one recruit
# a year from each row of `settlement` are found first, exactly, also in the plus group, and then the
# recruitments that maintain themselves. With one step in a year this is the calculation of the
# initial state (.opal_survivorship(), R24); tests compare the two, and the whole with a long run of
# .opal_walk().

# What does not depend on the size of the harvest rates:
# * `operations`, the events of the year as what they do to the numbers;
# * `removals`, a row for each season, time in it and fleet that fishes in `fished`, with its average
#   harvest `rate` where selectivity is 1;
# * `latest`, the last step of each season in `fished`;
# * the `settlement` rows, with the position of their spawning `record` among the year's, and the
#   `share` of each partition; the stock-recruit curve; `dimension`, [age, partition].
# `harvest_rate` is by row of `inputs$removals`, as .opal_engine(keep_history = TRUE) gives it.
.opal_equilibrium_setup <- function(parameters, inputs, harvest_rate, fished, living = fished) {
  steps <- inputs$steps
  slot_of <- function(step) steps$step_in_year[match(step, steps$step)]
  events <- inputs$events
  # The latest step of each season says when its fish spawn, settle and age.
  slots <- sort(unique(slot_of(fished)))
  latest <- vapply(slots, function(s) max(fished[slot_of(fished) == s]), fished[1L])
  number_of_steps <- table(factor(slot_of(fished), slots))

  r <- inputs$removals
  e <- match(r$event, events$event)
  r <- data.frame(slot = slot_of(events$step[e]), fraction = events$fraction[e], fleet = r$fleet,
                  selectivity = r$selectivity, rate = harvest_rate)[events$step[e] %in% fished, ]
  biology_in <- lapply(slots, function(s) {
    .opal_biology_of_steps(inputs, living[slot_of(living) == s])
  })
  pairs <- unique(do.call(rbind, lapply(seq_along(slots), function(k) {
    expand.grid(biology = biology_in[[k]]$biology,
                selectivity = unique(r$selectivity[r$slot == slots[k]]))
  })))
  curves <- .opal_equilibrium_curves(parameters, inputs, pairs)
  # A curve by row of `r`: [age, partition], in numbers or times weight, on the fish of the steps
  # `living`.
  curve <- function(what, k, i) {
    b <- biology_in[[k]]
    Reduce(`+`, Map(function(biology, weight) {
      weight * curves[[what]][[biology]][[r$selectivity[i]]]
    }, b$biology, b$weight))
  }
  mean_of <- function(what, k) {
    Reduce(`+`, Map(function(biology, weight) weight * curves$biology[[biology]][[what]],
                    biology_in[[k]]$biology, biology_in[[k]]$weight))
  }

  spawnings <- events[events$kind == "spawning" & events$step %in% latest, , drop = FALSE]
  settlement <- inputs$settlement[
    inputs$settlement$event %in% events$event[events$step %in% latest], , drop = FALSE]
  n_partition <- nrow(inputs$partitions)
  removals <- list()
  operations <- list()
  add <- function(...) operations[[length(operations) + 1L]] <<- list(...)
  for (k in seq_along(slots)) {
    here <- events[events$step == latest[k] & events$kind %in% c("spawning", "settlement", "ageing"), ]
    of_slot <- which(r$slot == slots[k])
    time <- signif(r$fraction[of_slot], 12)
    M <- mean_of("natural_mortality", k)
    potential <- mean_of("spawning_potential", k)
    now <- 0
    for (at in sort(unique(c(time, here$fraction, 1)))) {
      if (at > now) add(kind = "survival", factor = exp(-M * (at - now)))
      now <- at
      order <- .opal_engine_event_order[[if (at == 1) "end" else "within"]]
      for (kind in order) {
        if (kind == "removal") {
          taken <- of_slot[time == at]
          for (fleet in unique(r$fleet[taken])) {
            i <- taken[r$fleet[taken] == fleet]
            rate <- sum(r$rate[i]) / number_of_steps[[k]]
            # The mean harvest rate at age, as a curve times the mean rate. With no catch at all the
            # curves count alike.
            share <- if (rate > 0) r$rate[i] / sum(r$rate[i]) else rep(1 / length(i), length(i))
            average <- function(what) Reduce(`+`, Map(function(i, w) w * curve(what, k, i), i, share))
            removals[[length(removals) + 1L]] <- list(
              slot = slots[k], fraction = at, fleet = fleet, rate = rate,
              selectivity = average("selectivity"), weight = average("selected_weight"))
          }
          if (length(taken)) {
            add(kind = "removal", at = length(removals) + 1L - rev(seq_along(unique(r$fleet[taken]))))
          }
        }
        for (e in which(here$kind == kind & here$fraction == at)) {
          switch(kind,
            spawning = add(kind = kind, at = match(here$event[e], spawnings$event), potential = potential),
            settlement = add(kind = kind, at = which(settlement$event == here$event[e])),
            ageing = add(kind = kind))
        }
      }
    }
  }
  column <- function(name, type) vapply(removals, `[[`, type, name)
  list(operations = operations,
       removals = .opal_data_frame(list(
         slot = column("slot", 1L), fraction = column("fraction", 1), fleet = column("fleet", ""),
         rate = column("rate", 1)), length(removals)),
       selectivity = lapply(removals, `[[`, "selectivity"), weight = lapply(removals, `[[`, "weight"),
       settlement = settlement, record = .opal_record_in_year(settlement$spawning_record, inputs, latest),
       share = lapply(seq_len(nrow(settlement)), function(i) {
         .opal_settling_share(settlement[i, ], inputs$partition_sets, n_partition)
       }),
       dimension = c(inputs$options$n_age, n_partition), n_spawning = nrow(spawnings),
       n_step = length(slots), latest = latest,
       stock_recruit = .opal_initial_state(parameters, inputs, curves)$stock_recruit)
}

# The numbers of `biology` in `steps` and the part of the steps that has each.
.opal_biology_of_steps <- function(inputs, steps) {
  e <- inputs$events[inputs$events$kind == "survival" & inputs$events$step %in% steps, , drop = FALSE]
  number <- e$biology[!duplicated(e$step)]
  n <- table(number)
  list(biology = as.integer(names(n)), weight = as.numeric(n) / sum(n))
}

# The curves for the `pairs` of numbers of `biology` and `selectivity`, also times weight: yield is in
# weight for every fleet, also for one with its catch in numbers. With those of the initial state.
.opal_equilibrium_curves <- function(parameters, inputs, pairs) {
  first <- inputs$events[inputs$events$kind == "spawning", , drop = FALSE][1L, ]
  n <- nrow(pairs)
  id <- max(inputs$events$event) + seq_len(n)
  event <- first[rep(1L, n), , drop = FALSE]
  event$event <- id
  event$kind <- rep("removal", n)
  event$biology <- pairs$biology
  inputs$events <- rbind(first, event)
  inputs$removals <- data.frame(event = id, selectivity = pairs$selectivity, in_weight = rep(TRUE, n))
  inputs$index_records <- inputs$index_records[0L, , drop = FALSE]
  .opal_engine_curves(parameters, inputs)
}

# The place of each spawning record among those of the model year that has the steps `latest`, one for
# each season. One of another year is that of the same season and the same order within the step.
.opal_record_in_year <- function(record, inputs, latest) {
  e <- inputs$events[inputs$events$kind == "spawning", , drop = FALSE]
  slot <- inputs$steps$step_in_year[match(e$step, inputs$steps$step)]
  order <- stats::ave(seq_len(nrow(e)), e$step, FUN = seq_along)
  # The first record, that of the initial state, is the end of the step before.
  n <- max(inputs$steps$step_in_year)
  initial <- e$step == 0L | is.na(slot)
  slot[initial] <- (inputs$steps$step_in_year[1L] - 2L) %% n + 1L
  order[initial] <- 1L
  key <- .opal_key(slot, order)
  out <- match(key[match(record, e$ref)], key[e$step %in% latest])
  if (anyNA(out)) {
    stop("internal: a settlement of the year has a spawning that the year does not have.", call. = FALSE)
  }
  out
}

# One year from the numbers `N` with `recruits` by row of settlement. The harvest `rates` are by row
# of `setup$removals`, where selectivity is 1. Value: `numbers` at the end, the `spawning` output of
# each record, the `yield` of each removal in weight, and the largest harvest rate at age, all fleets
# of a removal event together.
.opal_equilibrium_year <- function(setup, rates, N, recruits) {
  spawning <- numeric(setup$n_spawning)
  yield <- numeric(length(rates))
  largest <- 0
  for (o in setup$operations) {
    switch(o$kind,
      spawning = spawning[o$at] <- sum(N * o$potential),
      removal = {
        H <- 0
        for (i in seq_along(o$at)) {
          u <- rates[o$at[i]]
          yield[o$at[i]] <- u * sum(N * setup$weight[[o$at[i]]])
          H <- H + u * setup$selectivity[[o$at[i]]]
        }
        largest <- max(largest, H)
        N <- N * (1 - H)
      },
      survival = N <- N * o$factor,
      ageing = N <- .opal_walk_ageing(N),
      settlement = for (i in o$at) N <- .opal_walk_settlement(N, setup$share[[i]] * recruits[i]))
  }
  list(numbers = N, spawning = spawning, yield = yield, largest = largest)
}

# The equilibrium at `rates`: `yield` by removal, `spawning` by record, `recruits` by row of
# settlement, those that enter the stock (a row can have a share of them), and the `numbers` at the start of the year, all 0 where no recruitment maintains itself.
.opal_equilibrium_at <- function(setup, rates) {
  n_source <- nrow(setup$settlement)
  none <- array(0, setup$dimension)
  last <- setup$dimension[1L]
  # What is left after a year of a fish that is in the plus group of each partition.
  plus <- none
  plus[last, ] <- 1
  kept <- .opal_equilibrium_year(setup, rates, plus, numeric(n_source))
  if (kept$largest > 1 + 1e-9) {
    stop("internal: harvest rates above 1 have no equilibrium.", call. = FALSE)
  }
  kept <- kept$numbers[last, ]
  # A year for each class and one more: then every class below the plus group is at its equilibrium.
  years <- ceiling(last / setup$n_step) + 1L
  one <- lapply(seq_len(n_source), function(i) {
    recruits <- replace(numeric(n_source), i, 1)
    N <- none
    for (y in seq_len(years)) N <- .opal_equilibrium_year(setup, rates, N, recruits)$numbers
    # p = p kept + what comes in during a year.
    N[last, ] <- 0
    N[last, ] <- .opal_equilibrium_year(setup, rates, N, recruits)$numbers[last, ] / (1 - kept)
    c(list(start = N), .opal_equilibrium_year(setup, rates, N, recruits))
  })
  spawning <- vapply(one, `[[`, numeric(setup$n_spawning), "spawning")
  dim(spawning) <- c(setup$n_spawning, n_source)
  recruits <- .opal_equilibrium_recruits(setup, spawning)
  together <- function(part) Reduce(`+`, Map(function(x, r) x[[part]] * r, one, recruits))
  list(yield = together("yield"), spawning = as.vector(spawning %*% recruits),
       recruits = recruits * vapply(setup$share, sum, 1),
       numbers = together("start"))
}

# The recruitments R that maintain themselves, where `spawning[k, i]` is the output of record k at one
# recruit a year from row i: R[i] = f(sum_i spawning[k(i), i] R[i]). The largest solution is the stock
# that a population fished from above settles at. For one row the curve gives it. Otherwise Newton's
# method from above, which for a curve that bends one way goes down to it without passing it.
.opal_equilibrium_recruits <- function(setup, spawning) {
  curve <- setup$stock_recruit
  n <- ncol(spawning)
  # A curve that is none, as with a steepness of 0.2 or less, which a draw can have.
  if (!isTRUE(as.numeric(curve$recruits(1e6 * curve$R0)) >= 0)) return(numeric(n))
  if (n == 1L) {
    phi <- spawning[setup$record, 1L]
    R <- if (phi > 0) curve$equilibrium(phi) else 0
    return(max(0, R))
  }
  G <- spawning[setup$record, , drop = FALSE]
  f <- function(R) vapply(as.vector(G %*% R), function(s) as.numeric(curve$recruits(s)), 1)
  # No curve gives more recruits than at a very large stock.
  R <- f(rep(1e6 * curve$R0, n))
  for (iteration in seq_len(200L)) {
    value <- f(R)
    step <- pmax(abs(R), 1e-12 * curve$R0) * 1e-6
    J <- vapply(seq_len(n), function(j) {
      (f(replace(R, j, R[j] + step[j])) - value) / step[j]
    }, numeric(n))
    new <- tryCatch(R - solve(diag(n) - J, R - value), error = function(e) value)
    # Towards 0 the plain iteration is safe where Newton's step is not. It can be slow: that it
    # hardly moves does not mean that it has arrived.
    plain <- any(!is.finite(new)) || any(new < 0)
    if (plain) new <- value
    done <- if (plain) max(new) <= 1e-9 * curve$R0 else max(abs(new - R)) <= 1e-12 * curve$R0
    R <- new
    if (done) break
  }
  if (max(R) <= 1e-9 * curve$R0) return(numeric(n))
  R
}

# The factor on `pattern`, harvest rates by row of `setup$removals`, with the largest yield a year, and
# the equilibrium there. The factor is at most the one at which the largest harvest rate at age is
# `highest`; `at_limit` says that the yield still grows there. It is 0 if no rate has a yield that lasts.
#
# A yield curve can have more than one top, and can end, where the stock no longer maintains itself,
# close to 0 or just after a top. So `n_grid` yields are looked at first, closer together near 0, with
# a few more in front of that end, and every top among them is refined between its neighbours, the end
# in place of one without yield.
.opal_equilibrium_maximum <- function(setup, pattern, highest = 1, n_grid = 41L) {
  largest <- .opal_equilibrium_largest(setup, pattern)
  if (!(largest > 0)) stop("internal: no fleet of the pattern takes fish.", call. = FALSE)
  limit <- highest / largest
  yield <- function(m) sum(.opal_equilibrium_at(setup, m * pattern)$yield)
  # The largest factor with a yield between `from`, which has one, and `to`, which has none.
  end <- function(from, to) {
    for (i in 1:20) {
      at <- (from + to) / 2
      if (yield(at) > 0) from <- at else to <- at
    }
    from
  }
  spread <- seq(0, 1, length.out = n_grid)^2
  grid <- limit * spread
  value <- vapply(grid, yield, numeric(1))
  positive <- which(value > 0)
  if (length(positive) < 5L) {
    # The whole curve is in the first steps, or before them.
    if (length(positive)) {
      from <- grid[max(positive)]
      to <- grid[min(n_grid, max(positive) + 1L)]
    } else {
      if (!(sum(.opal_equilibrium_at(setup, 0 * pattern)$recruits) > 0)) {
        return(c(list(factor = 0, limit = limit, at_limit = FALSE), .opal_equilibrium_at(setup, 0 * pattern)))
      }
      to <- grid[2L]
      from <- to / 2
      # 2^-40 of the limit has no meaning as a harvest rate.
      for (i in 1:40) if (yield(from) > 0) break else {
        to <- from
        from <- from / 2
      }
    }
    if (from < to) grid <- c(0, end(from, to) * spread[-1L], to)
    value <- vapply(grid, yield, numeric(1))
    positive <- which(value > 0)
    if (!length(positive)) {
      return(c(list(factor = 0, limit = limit, at_limit = FALSE), .opal_equilibrium_at(setup, 0 * pattern)))
    }
  }
  last <- max(positive)
  from <- grid[if (last < length(grid)) last else last - 1L]
  more <- from + (grid[min(length(grid), last + 1L)] - from) * (1:5) / 6
  o <- order(c(grid, more))
  value <- c(value, vapply(more, yield, numeric(1)))[o]
  grid <- c(grid, more)[o]

  n <- length(grid)
  tops <- which(value > 0 & value >= c(-Inf, value[-n]) & value >= c(value[-1L], -Inf))
  refined <- vapply(tops, function(k) {
    right <- if (k == n) grid[k] else if (value[k + 1L] > 0) grid[k + 1L] else end(grid[k], grid[k + 1L])
    top <- stats::optimise(yield, c(grid[k - 1L], right), maximum = TRUE, tol = 1e-8 * right)
    if (top$objective > value[k]) c(top$maximum, top$objective) else c(grid[k], value[k])
  }, numeric(2))
  m <- refined[1L, which.max(refined[2L, ])]
  c(list(factor = m, limit = limit, at_limit = value[n] > 0 && m > limit * (1 - 1e-6)),
    .opal_equilibrium_at(setup, m * pattern))
}

# The largest harvest rate at age with the `rates` by row of `setup$removals`, all fleets of one time
# together.
.opal_equilibrium_largest <- function(setup, rates) {
  of <- vapply(Filter(function(o) o$kind == "removal", setup$operations), function(o) {
    max(Reduce(`+`, lapply(o$at, function(i) rates[i] * setup$selectivity[[i]])))
  }, 1)
  max(of, 0)
}
