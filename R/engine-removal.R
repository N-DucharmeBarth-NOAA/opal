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
# * `N`, numbers [age, partition]; `catch` and `in_weight`, one element per fleet;
#   `selectivity`, a list with a curve per fleet; `weight`, the weight at age.
#   A curve is a vector at age, for every partition, or a matrix [age, partition].
# * `mortality_in_interval`: M times the length of the interval that the removal owns, which
#   it then applies itself (R12), or NULL when it takes the catch at one instant.
# * `options`: the engine's (`inputs$options`).
# * The value is a list: `numbers` after the removal and its interval, `catch_at_age` (a list
#   by fleet, in numbers), `harvest_rate` by fleet, `cap` (1: all the catch is taken) and
#   `penalty`. `numbers` and each `catch_at_age` have the dimensions of `N`. On the tape a
#   product keeps them only with `N` on the left: `N * x`, not `x * N`.
.opal_removal_method <- function(name) {
  switch(name,
    harvest_rate = .opal_harvest_rate_removal,
    stop("internal: the engine has no catch method \"", name, "\".", call. = FALSE))
}

# An error when the value of a removal function is not that list, with numbers of the shape
# of `N` and one element per fleet: R would recycle a value of another size. Names, lengths
# and dimensions only: it may be on the tape.
.opal_check_removal <- function(taken, n_fleet, shape) {
  wanted <- c("numbers", "catch_at_age", "harvest_rate", "cap", "penalty")
  missing <- setdiff(wanted, if (is.list(taken)) names(taken))
  if (length(missing)) {
    stop("The function of a catch method returns a list with ", .opal_enumerate(wanted, 5L),
         "; missing: ", .opal_enumerate(missing), ".", call. = FALSE)
  }
  at_age <- function(x) !is.list(x) && identical(dim(x), shape)
  one <- function(x) !is.list(x) && length(x) == 1L
  wrong <- if (length(taken$catch_at_age) != n_fleet || !is.list(taken$catch_at_age)) {
    sprintf("`catch_at_age` with one element per fleet, in a list (%d here), not %d", n_fleet,
            length(taken$catch_at_age))
  } else if (length(taken$harvest_rate) != n_fleet || is.list(taken$harvest_rate)) {
    sprintf("`harvest_rate` with one element per fleet (%d here), not %d", n_fleet,
            length(taken$harvest_rate))
  } else if (!at_age(taken$numbers)) {
    "`numbers` with the ages and partitions of `N`"
  } else if (!all(vapply(taken$catch_at_age, at_age, NA))) {
    "`catch_at_age` with the ages and partitions of `N` for each fleet"
  } else if (!one(taken$cap) || !one(taken$penalty)) {
    "`cap` and `penalty` as one value each"
  }
  if (length(wrong)) {
    stop("The function of a catch method returns ", wrong, ".", call. = FALSE)
  }
}

# Catch at one instant (R26 to R29):
#   u[r]   = catch[r] / sum(N sel[r] w)      harvest rate where selectivity is 1
#   H      = sum_r u[r] sel[r]               harvest rate at age, hmax its largest value
#   N      = N (1 - cap H)
# with w left out for catch in numbers. As in 0.2.0, 1e-6 keeps the division finite.
.opal_harvest_rate_removal <- function(N, catch, in_weight, selectivity, weight,
                                       mortality_in_interval, options) {
  if (!is.null(mortality_in_interval)) {
    stop("internal: a harvest rate takes the catch at one instant, not over an interval.",
         call. = FALSE)
  }
  "c" <- ADoverload("c")
  u <- lapply(seq_along(catch), function(r) {
    vulnerable <- N * selectivity[[r]]
    if (in_weight[r]) vulnerable <- vulnerable * weight
    catch[r] / (sum(vulnerable) + 1e-6)
  })
  H <- Reduce(`+`, Map(function(u, sel) u * sel, u, selectivity))
  hmax <- max(H)
  penalty <- .opal_catch_penalty(u, hmax, options)
  cap <- .opal_harvest_cap(hmax, options$cap_eps)
  u <- lapply(u, function(u) u * cap)
  list(numbers = N * (1 - H * cap),
       catch_at_age = Map(function(u, sel) N * (u * sel), u, selectivity),
       harvest_rate = do.call(c, u), cap = cap, penalty = penalty)
}

# The factor on the harvest rates of an event that keeps the largest rate at age, `hmax`,
# below `limit`, itself just below 1 (R26). It is 1 while `hmax` is well below the limit,
# and limit / hmax far above it. The reciprocal form is between 0 and 1 at every rate.
.opal_harvest_cap <- function(hmax, eps) {
  limit <- 1 - eps * log(2)
  1 / (1 + eps * logspace_add((hmax / limit - 1) / eps, 0))
}

# The penalty on catch that cannot be taken, from the rates before the cap (R29): about the
# square of what `demand` lacks to stay below 1, over eps, and 0 to rounding well below 1.
# `demand` is the largest harvest rate at age or, as in 0.2.0, the sum of the fleets' rates.
.opal_catch_penalty <- function(harvest_rate, hmax, options) {
  demand <- switch(options$penalty_reads,
    largest_rate = hmax,
    sum_of_rates = Reduce(`+`, harvest_rate))
  posfun(1 - demand, options$catch_penalty_eps)$penalty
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
