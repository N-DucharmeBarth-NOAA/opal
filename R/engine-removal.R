# Catch and the cap (#299, #351) -------------------------------------------------------
#
# dev/ENGINE-SPEC.md section 5. The catch of one removal event, all its fleets from the
# same numbers at age. Stage 1b has one catch method, the harvest rate solved from the
# known catch.
#
# Sources
# * Harvest rate from the catch: opal 0.2.0 (do_dynamics()), which Darcy Webber ported from
#   their package sbt.
# * Cap: one factor on the largest harvest rate at age is opal's own. The idea of a smooth
#   hinge on the harvest rate is Kim's (2026); logspace_add() is TMB's.
# * Penalty: `posfun` of AD Model Builder, in the smooth form of kaskr/adcomp issue 7.

# The function of a catch method. All have the same arguments and value:
# * `N`, numbers [age, partition]; `catch` and `in_weight`, one element per fleet. A catch on
#   the tape is above 0: whether it is 0 cannot be asked there.
# * `selectivity`, a list with a curve per fleet; `selected_weight`, the same for selectivity
#   times weight at age (R58), NULL for a fleet with catch in numbers. A curve is
#   [age, partition], as `N`.
# * `mortality_in_interval`: M times the length of the interval that the removal owns, which
#   it then applies itself (R12), or NULL when it takes the catch at one instant.
# * `options`: the engine's (`inputs$options`).
# * The value is a list: `numbers` after the removal and its interval; `catch_at_age` (a list
#   by fleet, in numbers) and `available`, the same before selectivity: numbers at age times
#   the harvest rate; `catch`, what each fleet takes, in the unit of the data; `harvest_rate`
#   by fleet; `cap` (1: it cuts no catch); and `penalty`, the event's total. `lost_penalty`,
#   the part of it by fleet for catch that finds no fish, may be left out: it is then reported
#   as 0. So may `largest_rate`, the largest harvest rate at age, all fleets together, before
#   the cap: it is then reported as NA, and the check of the harvest rate fails. `numbers` and
#   each `catch_at_age` and `available` have the dimensions of `N`. On the tape a product keeps
#   them only with `N` on the left: `N * x`, not `x * N`.
.opal_removal_method <- function(name) {
  switch(name,
    harvest_rate = .opal_harvest_rate_removal,
    stop("internal: the engine has no catch method \"", name, "\".", call. = FALSE))
}

# An error when the value of a removal function is not that list, with numbers of the shape
# of `N` and one element per fleet: R would recycle a value of another size. Names, lengths
# and dimensions only: it may be on the tape.
.opal_check_removal <- function(taken, n_fleet, shape) {
  wanted <- c("numbers", "catch_at_age", "available", "catch", "harvest_rate", "cap", "penalty")
  missing <- setdiff(wanted, if (is.list(taken)) names(taken))
  if (length(missing)) {
    stop("The function of a catch method returns a list with ", .opal_enumerate(wanted, 7L),
         "; missing: ", .opal_enumerate(missing, 7L), ".", call. = FALSE)
  }
  at_age <- function(x) !is.list(x) && identical(dim(x), shape)
  vector_of <- function(x, n) !is.list(x) && !is.function(x) && length(x) == n
  one <- function(x) vector_of(x, 1L)
  # What is there instead of one element per fleet: another number of them, or another type.
  found <- function(x) {
    if (is.function(x)) "a function" else if (length(x) != n_fleet) length(x) else
      if (is.list(x)) "a list" else "a vector"
  }
  # The first of the values `names` that is not `as` ("a list", "a vector") by fleet.
  by_fleet <- function(names, as, right) {
    for (name in names) if (!right(taken[[name]])) {
      return(sprintf("`%s` as %s with one element per fleet (%d here), not %s", name, as, n_fleet,
                     found(taken[[name]])))
    }
  }
  lists <- c("catch_at_age", "available")
  vectors <- c("catch", "harvest_rate", if (!is.null(taken$lost_penalty)) "lost_penalty")
  wrong <- by_fleet(lists, "a list", function(x) is.list(x) && length(x) == n_fleet) %||%
    by_fleet(vectors, "a vector", function(x) vector_of(x, n_fleet))
  shaped <- function(name) all(vapply(taken[[name]], at_age, NA))
  wrong <- if (length(wrong)) {
    wrong
  } else if (!at_age(taken$numbers)) {
    "`numbers` with the ages and partitions of `N`"
  } else if (!all(vapply(lists, shaped, NA))) {
    sprintf("`%s` with the ages and partitions of `N` for each fleet",
            lists[!vapply(lists, shaped, NA)][1L])
  } else if (!one(taken$cap) || !one(taken$penalty)) {
    "`cap` and `penalty` as one value each"
  }
  if (length(wrong)) {
    stop("The function of a catch method returns ", wrong, ".", call. = FALSE)
  }
}

# Catch at one instant (R26 to R29):
#   u[r]   = catch[r] / sum(N sel_w[r])      harvest rate where selectivity is 1
#   H      = sum_r u[r] sel[r]               harvest rate at age, hmax its largest value
#   N      = N (1 - cap H)
# with sel_w[r] selectivity times weight, or sel[r] for catch in numbers. As in 0.2.0, 1e-6
# keeps the division finite: a fleet takes catch x V / (V + 1e-6) x cap, with V the sum. Each
# of the two factors has its penalty.
.opal_harvest_rate_removal <- function(N, catch, in_weight, selectivity, selected_weight,
                                       mortality_in_interval, options) {
  if (!is.null(mortality_in_interval)) {
    stop("internal: a harvest rate takes the catch at one instant, not over an interval.",
         call. = FALSE)
  }
  "c" <- ADoverload("c")
  V <- lapply(seq_along(catch), function(r) {
    sum(N * (if (in_weight[r]) selected_weight else selectivity)[[r]])
  })
  u <- Map(function(catch, V) catch / (V + 1e-6), catch, V)
  H <- Reduce(`+`, Map(function(u, sel) u * sel, u, selectivity))
  hmax <- max(H)
  penalty <- .opal_catch_penalty(u, .opal_whole_catch_rate(hmax, V, catch, selectivity), options)
  lost <- .opal_lost_catch_penalty(V, catch, options)
  cap <- .opal_harvest_cap(hmax, options$cap_eps)
  u <- lapply(u, function(u) u * cap)
  list(numbers = N * (1 - H * cap),
       catch_at_age = Map(function(u, sel) N * (u * sel), u, selectivity),
       available = lapply(u, function(u) N * u),
       catch = do.call(c, Map(`*`, u, V)),
       harvest_rate = do.call(c, u), cap = cap, penalty = penalty + sum(lost),
       lost_penalty = lost, largest_rate = hmax)
}

# The factor on the harvest rates of an event that keeps the largest rate at age, `hmax`,
# below `limit`, itself just below 1 (R26). It is 1 while `hmax` is well below the limit,
# and limit / hmax far above it. The reciprocal form is between 0 and 1 at every rate.
.opal_harvest_cap <- function(hmax, eps) {
  limit <- 1 - eps * log(2)
  1 / (1 + eps * logspace_add((hmax / limit - 1) / eps, 0))
}

# The penalty on catch that cannot be taken, from the rates before the cap (R29): about the
# square of the excess of `demand` over 1, over eps, and 0 to rounding well below 1. `demand`
# is `largest`, the largest harvest rate at age that takes the whole catch, or, as in 0.2.0,
# the sum of the fleets' rates; `largest` is then not evaluated.
.opal_catch_penalty <- function(harvest_rate, largest, options) {
  demand <- switch(options$penalty_reads,
    largest_rate = largest,
    sum_of_rates = Reduce(`+`, harvest_rate))
  posfun(1 - demand, options$catch_penalty_eps)$penalty
}

# The largest harvest rate at age that takes the whole catch, or a little more (R29). `hmax` has
# the 1e-6 in it and falls to 0 with V, so that a fleet with more catch than fish would lower
# the penalty by finding fewer. Each fleet's missing part, at its largest selectivity, is
#   catch max(sel) (1 / (V + 1e-24) - 1 / (V + 1e-6)),
# written so that no digits are lost. Adding it to `hmax` is exact for one fleet. For several
# it can be too much where a fleet finds almost no fish; the exact rate needs a second set of
# rates at age, over a fifth of the tape on some models.
# The rate of one fleet does not depend on the height of its curve while V is well above 1e-24.
# Near and below that it falls to 0. With a catch of more than about 14 times V on the fish, the
# total penalty then falls as the curve leaves the fish, and at a selectivity of exactly 0 it is
# below that on the fish from about 42 times V on the fish (1 + 18 log(10)). With several fleets
# the rates add, so it comes at a smaller catch of each. A smaller number here keeps the rate to
# a lower V, but fewer starts off the fish then find them (R29).
.opal_whole_catch_rate <- function(hmax, V, catch, selectivity) {
  missing <- Map(function(V, catch, sel) {
    catch * max(sel) * 1e-6 / ((V + 1e-24) * (V + 1e-6))
  }, V, catch, selectivity)
  hmax + Reduce(`+`, missing)
}

# The penalty by fleet on catch that finds almost no fish (R29), with V what the fleet can take:
#   L = -log(V / (V + 1e-6)),  penalty = max(0, L - 1e-6)^2 / eps.
# The logarithm of the share found, not the share lost, which goes flat at 1: L grows by the
# same amount with every factor of 10 by which a selectivity falls, down to a V of about 1e-24.
# That number keeps it finite at a V of 0: a curve can round to 0 with a derivative that does
# not (double Richards), and a smaller number gives gradients that stop nlminb() early.
# It is exactly 0, as is its gradient, for a V of 1 or more, and without catch. Not in 0.2.0,
# so not where the penalty reads the sum of the rates.
.opal_lost_catch_penalty <- function(V, catch, options) {
  "c" <- ADoverload("c")
  if (options$penalty_reads == "sum_of_rates") return(numeric(length(catch)))
  do.call(c, Map(function(V, catch) {
    # A catch on the tape is above 0 (see .opal_removal_method()).
    if (!inherits(catch, "advector") && catch <= 0) return(0)
    excess <- log((V + 1e-6) / (V + 1e-24)) - 1e-6
    # max(0, excess), without a branch.
    ((excess + abs(excess)) / 2)^2 / options$catch_penalty_eps
  }, V, catch))
}

# The catch that the model could not take at the parameters of a numeric pass (`walk`, from
# .opal_engine(keep_history = TRUE)): one row per fleet and removal event where more than
# `tolerance` of the catch is left (R53), cut by the cap or lost to the 1e-6 above.
# `not_taken` is in the unit of `catch`.
.opal_catch_not_taken <- function(walk, inputs, tolerance = 1e-6) {
  if (is.null(walk$catch_not_taken)) {
    stop("internal: `.opal_catch_not_taken()` needs the engine's value with `keep_history = TRUE`.",
         call. = FALSE)
  }
  r <- inputs$removals
  k <- which(walk$catch_not_taken > tolerance * r$catch)
  .opal_data_frame(list(step = inputs$events$step[match(r$event[k], inputs$events$event)],
                        fleet = r$fleet[k], catch = r$catch[k],
                        not_taken = walk$catch_not_taken[k]), length(k))
}
