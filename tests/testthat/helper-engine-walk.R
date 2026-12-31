# The new engine against hand calculations (#299): test-engine-walk.R.

# Model T: three age classes, half of the fish of a class survive a step without catch,
# weight 1, 2, 3 and spawning potential 0, 1, 2 at age; B0 150 and steepness 0.6. It has no
# configuration: the tables of the engine and its curves are written here. `selectivity` is
# a list of curves, `removals` has the columns event, catch, in_weight, selectivity and
# accumulator, and `settling` the rows of recruits of each step.
walk_model <- function(events, removals = NULL,
                       selectivity = list(a = c(0, 1, 1), b = c(1, 0.5, 0)),
                       spawning_potential = c(0, 1, 2), partitions = 1L, initial_f = NULL,
                       initial_selectivity = 1L, n_pulse = 1L, penalty_reads = "largest_rate",
                       settling = data.frame(partition_set = "all", share = 1), deviation = 0,
                       bias = 0, index = NULL, n_accumulator = 0L, initial_deviation = NULL) {
  steps <- seq_len(max(events$step))
  sets <- c(list(all = seq_len(partitions)),
            stats::setNames(as.list(seq_len(partitions)), paste0("p", seq_len(partitions))))
  settlement <- merge(data.frame(step = steps), settling)
  settlement <- settlement[order(settlement$step), ]
  settlement$event <- events$event[events$kind == "settlement"][settlement$step]
  settlement$partition_set <- match(settlement$partition_set, names(sets))
  settlement$spawning_record <- settlement$step + 1L
  settlement$deviation <- settlement$step
  settlement$bias_adjustment <- bias
  removals <- removals %||% data.frame(event = integer(), catch = numeric(), in_weight = logical(),
                                       selectivity = integer(), accumulator = integer())
  removals$fleet <- rep(letters, length.out = nrow(removals))
  inputs <- list(
    events = events, removals = removals, index_records = index %||%
      data.frame(selectivity = integer(), in_weight = logical()),
    accumulators = data.frame(accumulator = seq_len(n_accumulator),
                              selectivity = rep(1L, n_accumulator)),
    partitions = data.frame(partition = seq_len(partitions)), partition_sets = sets,
    biology = data.frame(biology = 1L, partition_set = 1L),
    selectivity = data.frame(selectivity = seq_along(selectivity), partition_set = 1L,
                             at_length = NA_integer_, at_age = seq_along(selectivity)),
    versions = data.frame(version = 1L, quantity = "stock_recruit", form = "beverton_holt",
                          basis = NA),
    version_values = data.frame(version = 1L, index = NA_integer_,
                                parameter = c("log_B0", "log_h", "log_sigma_r"), position = 1L),
    initial_removals = data.frame(initial_f = seq_along(initial_f),
                                  source = rep("parameters", length(initial_f)),
                                  selectivity = rep(initial_selectivity, length(initial_f))),
    initial_ages = data.frame(age_class = seq_along(initial_deviation),
                              deviation = seq_along(initial_deviation),
                              bias_adjustment = rep(bias, length(initial_deviation))),
    settlement = settlement,
    deviation_map = list(entries = data.frame(row = steps, column = steps, weight = 1),
                         r0 = 0 * steps),
    parameters = list(log_B0 = log(150), log_h = log(0.6), log_sigma_r = log(0.6),
                      log_init_F_f = log(initial_f %||% numeric()),
                      rdev_est = rep(deviation, length(steps)), init_rdev_a = initial_deviation),
    options = list(n_age = 3L, initial_f_pulses = n_pulse, catch_method = "harvest_rate",
                   penalty_reads = penalty_reads, cap_eps = 0.001, catch_penalty_eps = 0.001,
                   length_within_age = "selected", length_grid_tails = "renormalise"))
  # Every partition has the same curves.
  by_partition <- function(at_age) matrix(at_age, 3, partitions)
  curves <- list(
    biology = list(lapply(list(weight = c(1, 2, 3), natural_mortality = rep(log(2), 3),
                               spawning_potential = spawning_potential), by_partition)),
    selectivity = list(unname(lapply(selectivity, by_partition))),
    selected_weight = list(unname(lapply(selectivity, function(s) by_partition(s * 1:3)))))
  list(inputs = inputs, curves = curves)
}

# The events of model T: one step after the other, each with its `within`, a list with the
# events below fraction 1 of the steps that have some: list(kind =, fraction =, ref =, end =).
walk_events <- function(steps, within = list()) {
  row <- function(step, kind, fraction = 1, ref = NA, end = NA, fished = NA) {
    data.frame(step = step, fraction = fraction, fraction_end = end, kind = kind,
               ref = as.integer(ref), biology = 1L, fished = fished)
  }
  out <- list(row(0L, "spawning", ref = 1L))
  for (s in seq_len(steps)) {
    given <- if (length(within) >= s) within[[s]]
    times <- sort(unique(c(0, vapply(given, function(x) x$fraction %||% 0, 1))))
    owned <- unlist(lapply(given, `[[`, "end"))
    for (i in seq_along(times)) {
      for (x in given) if ((x$fraction %||% 0) == times[i]) {
        out <- c(out, list(row(s, x$kind, times[i], x$ref %||% NA, x$end %||% NA)))
      }
      out <- c(out, list(row(s, "survival", times[i], end = c(times, 1)[i + 1L],
                             fished = is.null(owned))))
    }
    out <- c(out, list(row(s, "ageing"), row(s, "spawning", ref = s + 1L),
                       row(s, "settlement", ref = s)))
  }
  out <- do.call(rbind, c(out, list(row(as.integer(steps), "terminal"))))
  cbind(event = seq_len(nrow(out)), out)
}

# .opal_engine() with the curves of the model T.
walk_run <- function(model, keep_history = TRUE, parameters = model$inputs$parameters,
                     removal = .opal_harvest_rate_removal) {
  testthat::local_mocked_bindings(.opal_engine_curves = function(...) model$curves,
                                  .package = "opal")
  .opal_engine(parameters, model$inputs, keep_history, removal)
}
