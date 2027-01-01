# The equilibrium of the new engine under fixed harvest rates (#312) ---------------------
#
# For opal_msy(). The model year `year` is repeated for ever: its events in the order of the walk, with
# its biology, selectivity and settlement, recruitment from the stock-recruit curve without
# deviations, and each removal at a harvest rate instead of a known catch. So whatever the walk does
# within a year (pulses, seasons, spawning and settlement at their times, partitions) is in the
# equilibrium too.
#
# Given the rates every event but recruitment is linear in the numbers. So the numbers at one recruit
# a year from each row of `settlement` are found first, exactly, also in the plus group, and then the
# recruitments that maintain themselves. With one step in a year this is the calculation of the
# initial state (.opal_survivorship(), R24); tests compare the two, and the whole with a long run of
# .opal_walk().

# What does not depend on the rates: `operations`, the events of the year as what they do to the
# numbers; `removals`, the rows of `inputs$removals` in it; the `settlement` rows with the position of
# their spawning `record` among the year's, and the `share` of each partition; and the stock-recruit
# curve. `dimension` is [age, partition].
.opal_equilibrium_setup <- function(parameters, inputs, year = max(inputs$steps$year)) {
  steps <- inputs$steps$step[inputs$steps$year == year]
  events <- inputs$events[inputs$events$step %in% steps, , drop = FALSE]
  removals <- inputs$removals[inputs$removals$event %in% events$event, , drop = FALSE]
  # Yield is in weight for every fleet, also for one with its catch in numbers.
  wanted <- inputs
  wanted$removals$in_weight[inputs$removals$event %in% events$event] <- TRUE
  curves <- .opal_engine_curves(parameters, wanted)
  n_partition <- nrow(inputs$partitions)
  dimension <- c(inputs$options$n_age, n_partition)

  spawnings <- events[events$kind == "spawning", , drop = FALSE]
  settlement <- inputs$settlement[inputs$settlement$event %in% events$event, , drop = FALSE]
  record <- .opal_record_in_year(settlement$spawning_record, inputs, steps)
  share <- lapply(seq_len(nrow(settlement)), function(i) {
    .opal_settling_share(settlement[i, ], inputs$partition_sets, n_partition)
  })

  operations <- lapply(seq_len(nrow(events)), function(e) {
    biology <- if (!is.na(events$biology[e])) curves$biology[[events$biology[e]]]
    switch(events$kind[e],
      spawning = list(kind = "spawning", at = match(events$event[e], spawnings$event),
                      potential = biology$spawning_potential),
      removal = {
        k <- which(removals$event == events$event[e])
        b <- events$biology[e]
        list(kind = "removal", at = k,
             selectivity = curves$selectivity[[b]][removals$selectivity[k]],
             weight = curves$selected_weight[[b]][removals$selectivity[k]])
      },
      survival = list(kind = "survival", factor = exp(
        -biology$natural_mortality * (events$fraction_end[e] - events$fraction[e]))),
      ageing = list(kind = "ageing"),
      settlement = list(kind = "settlement", at = which(settlement$event == events$event[e])),
      NULL)
  })
  list(operations = operations[!vapply(operations, is.null, NA)], removals = removals,
       settlement = settlement, record = record, share = share, dimension = dimension,
       n_spawning = nrow(spawnings), n_step = length(steps), year = year,
       stock_recruit = .opal_initial_state(parameters, inputs, curves)$stock_recruit)
}

# The place of each spawning record among those of the model year `steps`. One of an earlier year is
# that of the same step in the year and the same order within the step.
.opal_record_in_year <- function(record, inputs, steps) {
  e <- inputs$events[inputs$events$kind == "spawning", , drop = FALSE]
  slot <- inputs$steps$step_in_year[match(e$step, inputs$steps$step)]
  order <- stats::ave(seq_len(nrow(e)), e$step, FUN = seq_along)
  # The first record, that of the initial state, is the end of the step before.
  n <- max(inputs$steps$step_in_year)
  initial <- e$step == 0L | is.na(slot)
  slot[initial] <- (inputs$steps$step_in_year[1L] - 2L) %% n + 1L
  order[initial] <- 1L
  key <- .opal_key(slot, order)
  out <- match(key[match(record, e$ref)], key[e$step %in% steps])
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
          yield[o$at[i]] <- u * sum(N * o$weight[[i]])
          H <- H + u * o$selectivity[[i]]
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
# settlement and the `numbers` at the start of the year, all 0 where no recruitment maintains itself.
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
  list(yield = together("yield"), spawning = as.vector(spawning %*% recruits), recruits = recruits,
       numbers = together("start"))
}

# The recruitments R that maintain themselves, where `spawning[k, i]` is the output of record k at one
# recruit a year from row i: R[i] = f(sum_i spawning[k(i), i] R[i]). The largest solution is the stock
# that a population fished from above settles at. For one row the curve gives it. Otherwise Newton's
# method from above, which for a curve that bends one way goes down to it without passing it.
.opal_equilibrium_recruits <- function(setup, spawning) {
  curve <- setup$stock_recruit
  n <- ncol(spawning)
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
    # Towards 0 the plain iteration is safe where Newton's step is not.
    if (any(!is.finite(new)) || any(new < 0)) new <- value
    done <- max(abs(new - R)) <= 1e-12 * curve$R0
    R <- new
    if (done) break
  }
  if (max(R) <= 1e-9 * curve$R0) return(numeric(n))
  R
}

# The factor on `pattern`, harvest rates by row of `setup$removals`, with the largest yield a year, and
# the equilibrium there. The factor is at most the one at which the largest harvest rate at age is
# `highest`; `at_limit` says that the yield still grows there. `n_grid`: the yields that are looked at
# first, because a yield curve can have more than one top.
.opal_equilibrium_maximum <- function(setup, pattern, highest = 1, n_grid = 41L) {
  one <- .opal_equilibrium_year(setup, pattern, array(0, setup$dimension), numeric(nrow(setup$settlement)))
  if (!(one$largest > 0)) stop("internal: no fleet of the pattern takes fish.", call. = FALSE)
  limit <- highest / one$largest
  yield <- function(m) sum(.opal_equilibrium_at(setup, m * pattern)$yield)
  # Closer together near 0, where most maxima are.
  grid <- limit * seq(0, 1, length.out = n_grid)^2
  value <- vapply(grid, yield, numeric(1))
  best <- which.max(value)
  around <- grid[c(max(1L, best - 1L), min(n_grid, best + 1L))]
  top <- stats::optimise(yield, around, maximum = TRUE, tol = 1e-8 * limit)
  m <- if (top$objective >= value[best]) top$maximum else grid[best]
  at_limit <- best == n_grid && m > limit * (1 - 1e-6)
  c(list(factor = m, limit = limit, at_limit = at_limit), .opal_equilibrium_at(setup, m * pattern))
}
