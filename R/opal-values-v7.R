# Values of an object of the new engine (#301) -------------------------------------------
#
# dev/ENGINE-SPEC.md sections 2 and 5. The tape reports only the terms of the objective. All
# else that a function says of a model comes from one numeric pass: the engine in plain
# numbers, with its history. This file has the pass, what opal_report() gives of it, what
# opal_check() and opal_diagnose() read of it, and the warnings of a fit.

# The model at `parameters`, a complete list with the random effects: the value of
# .opal_engine() with `keep_history`, and `objective_terms`, the weighted terms by name. The
# engine asks here too whether it can run `inputs`. It takes inputs, not an object, because
# the check of posterior draws calls it for each draw.
.opal_numeric_pass <- function(parameters, inputs) {
  walk <- .opal_engine(parameters, inputs, keep_history = TRUE)
  c(walk, list(objective_terms = unlist(.opal_engine_terms(parameters, inputs, walk))))
}

# The numeric pass of an object, at its fit or, without one, at its starting values.
.opal_object_pass <- function(x) {
  .opal_numeric_pass(.opal_fit_or(x$fit$parameters, x$parameters), .opal_object_inputs(x))
}

# opal_report() --------------------------------------------------------------------------

.opal_report_v7 <- function(x) {
  # Stops where the model has no finite start, or the stored fit is not that of the object.
  opal_rtmb(x)
  .opal_report_values(.opal_object_pass(x), x[["engine_inputs"]])
}

# The report of a numeric pass. Numbers at age are [step, age, partition], with the names of
# the partitions (R61). The rows of `removals` and `removal_events` say what the elements of the
# other vectors are.
.opal_report_values <- function(pass, inputs) {
  steps <- inputs$steps
  age <- inputs$options$first_age + seq_len(inputs$options$n_age) - 1
  by_step <- function(numbers) {
    numbers <- aperm(numbers, c(3L, 1L, 2L))
    dimnames(numbers) <- list(step = seq_len(dim(numbers)[1L]), age = age,
                              partition = inputs$partitions$name)
    numbers
  }
  # When the removal events with these numbers are.
  when <- function(event) {
    step <- inputs$events$step[match(event, inputs$events$event)]
    at <- match(step, steps$step)
    list(step = step, year = steps$year[at], step_in_year = steps$step_in_year[at])
  }
  removals <- inputs$removals
  events <- inputs$events$event[inputs$events$kind == "removal"]
  partitions <- inputs$partitions
  c(pass[c("objective_terms", "spawning_output", "spawning_output_unfished")],
    list(numbers = by_step(pass$numbers), numbers_unfished = by_step(pass$numbers_unfished),
         partitions = data.frame(partition = partitions$name,
                                 partitions[c("sex", "area", "morph")]),
         removals = .opal_data_frame(c(when(removals$event), list(
           fleet = removals$fleet, in_weight = removals$in_weight)), nrow(removals))),
    pass[c("harvest_rate", "catch", "catch_not_taken")],
    list(removal_events = .opal_data_frame(when(events), length(events))),
    pass[c("cap", "largest_harvest_rate")])
}

# When each element of `quantity` in `report`, a value of .opal_report_values(), is. The spawning
# output and the numbers are those at the start of a step, one more than `steps` has.
.opal_report_times <- function(quantity, report, steps) {
  value <- report[[quantity]]
  step <- switch(quantity,
    spawning_output = , spawning_output_unfished = seq_along(value),
    numbers = , numbers_unfished = rep_len(seq_len(dim(value)[1L]), length(value)),
    harvest_rate = , catch = , catch_not_taken = report$removals$step,
    cap = , largest_harvest_rate = report$removal_events$step,
    rep(NA_integer_, length(value)))
  last <- steps[nrow(steps), ]
  new_year <- last$step_in_year == max(steps$step_in_year)
  after <- data.frame(step = last$step + 1L, year = last$year + new_year,
                      step_in_year = if (new_year) 1L else last$step_in_year + 1L)
  times <- rbind(steps[names(after)], after)
  out <- times[match(step, times$step), ]
  out$step <- step
  row.names(out) <- NULL
  out
}

# Checks ---------------------------------------------------------------------------------

# The quantities that .opal_diagnosis() judges, over every version and partition in use.
# What a model does not have (weight, with catch and indices in numbers) cannot be wrong and
# is given as a value that passes.
.opal_check_values_v7 <- function(pass, parameters, inputs) {
  of_biology <- function(name) unlist(lapply(pass$biology, `[[`, name))
  stock_recruit <- which(inputs$versions$quantity == "stock_recruit")
  log_h <- unlist(lapply(stock_recruit, function(version) {
    .opal_engine_version_values(version, parameters, inputs)$par$log_h
  }))
  SB <- pass$spawning_output
  SB0 <- pass$spawning_output_unfished
  B0 <- pass$B0 %||% SB0[1L]
  # The curves at length that the fish taken are calculated with (R58).
  at_length <- lapply(pass$selectivity_at_length, function(curves) lapply(curves, `[[`, "value"))
  # A model without a removal has no rate and no error. An error that is no number is Inf.
  any_or_0 <- function(x) if (length(x)) x else 0
  catch_error <- any_or_0(abs(pass$catch_not_taken) / pmax(1, inputs$removals$catch))
  list(
    initial_penalty = pass$initial_penalty,
    harvest_penalty = sum(pass$removal_penalty),
    population = list(pass$numbers, pass$numbers_unfished),
    mortality = of_biology("natural_mortality"),
    maturity = of_biology("maturity") %||% 1,
    spawning_potential = of_biology("spawning_potential"),
    weight = of_biology("weight") %||% 1,
    selectivity = unlist(list(pass$selectivity, at_length)) %||% 1,
    steepness = if (is.null(log_h)) 1 else exp(log_h),
    recruitment = list(pass$R0, pass$sigma_r),
    spawning_output = SB, unfished_spawning_output = list(B0, SB0),
    harvest_rate = any_or_0(pass$largest_harvest_rate),
    depletion = list(SB / B0, SB / SB0),
    catch_error = if (.opal_valid_values(catch_error)) max(catch_error) else Inf)
}

# The value of .opal_diagnose_report() for the new engine. opal_setup() has refused catch that
# is missing, negative or not finite, so `catch_observations_valid` is TRUE: it is there
# because the names of the checks are the same on both engines.
.opal_diagnose_pass <- function(pass, parameters, inputs, penalty_tolerance = 1e-10,
                                catch_tolerance = 1e-6) {
  .opal_diagnose_tolerances(penalty_tolerance, catch_tolerance)
  values <- .opal_check_values_v7(pass, parameters, inputs)
  .opal_diagnosis(values, .opal_no_catch_issues(), penalty_tolerance, catch_tolerance)
}

# The line of a start that is not finite about the first removal that asks for more fish than
# there are, from a numeric pass, or NULL: what .opal_start_findings() says for 0.2.0's engine.
.opal_start_harvest_v7 <- function(pass, inputs) {
  first <- which(!is.finite(pass$largest_harvest_rate) | pass$largest_harvest_rate > 1)[1L]
  if (is.na(first)) return(NULL)
  event <- inputs$events[inputs$events$kind == "removal", ][first, ]
  when <- .opal_step_label(event$step, inputs$steps)
  largest <- pass$largest_harvest_rate[first]
  if (!is.finite(largest)) return(sprintf("The harvest rates are not finite in %s.", when))
  k <- which(inputs$removals$event == event$event)
  # Of each fleet before the cap, at the age that it selects most.
  curves <- pass$selectivity[[event$biology]][inputs$removals$selectivity[k]]
  rate <- pass$harvest_rate[k] / pass$cap[first] * vapply(curves, max, 1)
  shown <- order(rate, decreasing = TRUE)
  fleet <- sprintf("'%s'", inputs$removals$fleet[k])
  # With a cap that is numerically 0 the rates are not known by fleet: the names only.
  if (all(is.finite(rate))) {
    shown <- shown[rate[shown] > 0]
    fleet <- paste(fleet, vapply(signif(rate, 3), format, ""))
  }
  sprintf(paste("The catches first exceed the vulnerable biomass in %s: the largest harvest rate",
                "at age is %s (%s)."), when, format(signif(largest, 3)),
          .opal_enumerate(fleet[shown], max = 4L))
}

# Catch that is not taken ----------------------------------------------------------------

# After a fit: a warning when the model does not take all of the catch at the estimates (R53),
# with the fleet, the time and the share of the worst five.
.opal_warn_catch_not_taken <- function(x) {
  if (!.opal_is_v7(x)) return(invisible())
  inputs <- x[["engine_inputs"]]
  lost <- .opal_catch_not_taken(.opal_object_pass(x), inputs)
  if (!nrow(lost)) return(invisible())
  lost$share <- lost$not_taken / lost$catch
  lost <- lost[order(-lost$share, lost$step, lost$fleet), ]
  shown <- utils::head(lost, 5L)
  percent <- vapply(signif(100 * shown$share, 2), format, "", scientific = FALSE, digits = 2)
  when <- vapply(shown$step, .opal_step_label, "", calendar = inputs$steps)
  more <- nrow(lost) - nrow(shown)
  .opal_warn("fit_catch_not_taken", paste0(
    "At the estimates the model does not take all of the catch. Not taken: ",
    paste0(percent, "% of the catch of fleet '", shown$fleet, "' in ", when, collapse = "; "),
    if (more > 0L) sprintf("; and %d more", more),
    ". The rest is missing from the model's catch, so the stock is not fished as the data say. ",
    "Check these catches and their units, the selectivity of the fleet, and the lower bound of ",
    "B0. A fleet that finds less than about 1 unit of vulnerable stock always leaves a small part ",
    "of its catch, also in a sound fit. opal_report(x)$catch_not_taken has the catch not taken ",
    "by row of opal_report(x)$removals."))
}
