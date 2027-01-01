# The reported quantities of the new engine (#303) --------------------------------------
#
# dev/ENGINE-SPEC.md R45. The table `outputs` of the configuration says which quantities get a
# standard error. .opal_engine_outputs() turns its rows into what the engine reads. That is
# not a part of the stored inputs: it is made when a tape is made, as the parameters and the map
# are given then (R5, R9), so that another table makes no other model.
#
# RTMB::sdreport() tapes the model again for the reported values. Only then are they
# calculated (.opal_objective_for_reports()): RTMB would not leave all of them out of the tape of
# the objective, and a fit would change in its last digits with the table.

# The rows of `cfg$outputs` that are reported, in order: `name`, that of the values in
# RTMB::sdreport(), which no two rows share, because ADREPORT() keeps one vector for a name;
# the quantity; whether by partition; for "numbers" the age classes; and for
# "vulnerable_biomass" the rows of `index_records`.
.opal_engine_outputs <- function(cfg, inputs) {
  out <- cfg$outputs[cfg$outputs$adreport, , drop = FALSE]
  age <- .opal_output_ages(cfg, inputs$options)
  name <- make.unique(vapply(seq_len(nrow(out)), function(i) .opal_output_name(out[i, ]), ""),
                      sep = " #")
  lapply(seq_len(nrow(out)), function(i) {
    list(name = name[i], quantity = out$quantity[i],
         by_partition = out$by_partition[i],
         age_classes = .opal_output_age_classes(out[i, ], age),
         index_rows = which(inputs$index_records$index == out$target[i]))
  })
}

# The objective for one runtime: `objective`, which leaves the reported quantities out until
# `report()` was called, once the runtime is made. The processes of MCMC chains tape the objective
# again, so for them opal_mcmc() leaves them out for good: `report(FALSE)`.
.opal_objective_for_reports <- function() {
  reports <- FALSE
  list(objective = function(parameters, inputs) {
         if (!reports) inputs$outputs <- NULL
         .opal_engine_objective(parameters, inputs)
       },
       report = function(on = TRUE) reports <<- on)
}

# The age of each class in years.
.opal_output_ages <- function(cfg, options) {
  (options$first_age + seq_len(options$n_age) - 1) * .opal_setting(cfg, "dt")
}

# The classes with an age from `age_lower` to `age_upper` (NA: no limit).
.opal_output_age_classes <- function(row, age) {
  lower <- if (is.na(row$age_lower)) -Inf else row$age_lower
  upper <- if (is.na(row$age_upper)) Inf else row$age_upper
  # Ages in years are multiples of a step that may not be exact.
  which(age >= lower - 1e-8 & age <= upper + 1e-8)
}

# "numbers, ages 2 to 5, by partition": a default row has the name of its quantity. Not with
# format(), which rounds by the user's options.
.opal_output_name <- function(row) {
  ages <- c(row$age_lower, row$age_upper)
  age <- function(i) sprintf("%.15g", ages[i])
  paste(c(row$quantity,
          if (!is.na(row$target)) row$target,
          if (!all(is.na(ages))) {
            if (is.na(ages[2L])) paste("ages", age(1L), "and older")
            else if (is.na(ages[1L])) paste("ages up to", age(2L))
            else paste("ages", age(1L), "to", age(2L))
          },
          if (row$by_partition) "by partition"), collapse = ", ")
}

# Gives RTMB the reported quantities, each under its name.
.opal_adreport_outputs <- function(walk, inputs) {
  for (row in inputs$outputs) {
    value <- stats::setNames(list(.opal_output_value(row, walk, inputs)), row$name)
    # ADREPORT() takes the name of the variable.
    eval(call("ADREPORT", as.name(row$name)), value)
  }
}

# The values of a row of .opal_engine_outputs(): by time, and with `by_partition` first those
# of partition 1, then of partition 2, and so on. The times are the start of every step and the
# end of the last one, for "vulnerable_biomass" those of the observations. `walk` is the value
# of .opal_engine() with `records`.
.opal_output_value <- function(row, walk, inputs) {
  spawning <- function(name) {
    if (row$by_partition) .opal_by_partition(walk$records[[name]]) else walk[[name]]
  }
  switch(row$quantity,
    spawning_biomass = spawning("spawning_output"),
    dynamic_unfished_spawning_biomass = spawning("spawning_output_unfished"),
    static_depletion = spawning("spawning_output") / .opal_output_unfished(row, walk),
    dynamic_depletion = spawning("spawning_output") / spawning("spawning_output_unfished"),
    recruitment = .opal_output_sum(.opal_output_recruits(walk, inputs), row),
    numbers = .opal_output_sum(lapply(walk$records$numbers, function(N) {
      colSums(N[row$age_classes, , drop = FALSE])
    }), row),
    # Without the 1e-6 that the likelihood adds.
    vulnerable_biomass = .opal_output_sum(walk$records$vulnerable[row$index_rows], row),
    stop("internal: no output '", row$quantity, "'.", call. = FALSE))
}

# `x`, a list by time of a value per partition, as one vector: partition by partition.
.opal_by_partition <- function(x) {
  "c" <- ADoverload("c")
  do.call(c, lapply(seq_along(x[[1L]]), function(p) do.call(c, lapply(x, `[`, p))))
}

.opal_output_sum <- function(x, row) {
  "c" <- ADoverload("c")
  if (row$by_partition) .opal_by_partition(x) else do.call(c, lapply(x, sum))
}

# What static depletion divides by: B0, or where a row is by partition the unfished equilibrium
# of the same partition, for each time. A stock-recruit form need not have a B0 (R15).
.opal_output_unfished <- function(row, walk) {
  equilibrium <- walk$records$unfished_equilibrium
  if (!row$by_partition) return(walk$B0 %||% sum(equilibrium))
  equilibrium[rep(seq_along(equilibrium), each = length(walk$spawning_output))]
}

# The recruits of each time by partition: first the youngest class of the initial state, then
# those that settle at the end of each step, 0 where none do.
.opal_output_recruits <- function(walk, inputs) {
  # `settlement$step` is that of the spawning.
  step <- inputs$events$step[match(inputs$settlement$event, inputs$events$event)]
  c(list(walk$records$numbers[[1L]][1L, ]),
    lapply(inputs$steps$step, function(s) {
      Reduce(`+`, walk$records$recruits[step == s], numeric(nrow(inputs$partitions)))
    }))
}
