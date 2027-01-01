# Standard errors of reported quantities (#303) ------------------------------------------
#
# dev/ENGINE-SPEC.md R6 and R45, dev/CONFIG-SPEC.md section 5.11. For an object of the new engine:
# the checks of the table `outputs`, the Hessian of the fixed effects that a fit keeps, and
# the table of reported quantities with their standard errors, which opal_fit() and
# opal_update(x, outputs = ) store and opal_derived(x, "outputs") gives.

# Checks ---------------------------------------------------------------------------------

# Rows of `outputs` that wait for a later stage.
.opal_stage_check_new_outputs <- function(cfg, issue) {
  out <- cfg$outputs
  later <- unique(out$quantity[startsWith(out$quantity, "fishing_mortality")])
  if (length(later)) {
    .opal_stage_issue(issue, "stage_outputs", sprintf(
      "`outputs`: %s", .opal_enumerate(later, quote = TRUE)), "3", "fishing mortality")
  }
  fleet <- out$quantity == "vulnerable_biomass" & !is.na(out$target) &
    !(out$target %in% cfg$data$indices$index)
  if (any(fleet)) {
    .opal_stage_issue(issue, "stage_outputs", sprintf(paste(
      "`outputs`: \"vulnerable_biomass\" of %s: a fleet has no single time in a step",
      "(give an index as the target)"), .opal_enumerate(out$target[fleet], quote = TRUE)),
      "not scheduled", "vulnerable biomass of a fleet")
  }
}

# Rows that ask for what the quantity does not have. `inputs` are the engine's.
.opal_setup_check_outputs <- function(cfg, inputs, issue) {
  out <- cfg$outputs
  age <- .opal_output_ages(cfg, inputs$options)
  for (i in seq_len(nrow(out))) {
    row <- out[i, ]
    ages <- !is.na(row$age_lower) || !is.na(row$age_upper)
    vulnerable <- row$quantity == "vulnerable_biomass"
    same <- .opal_same_output(out, i)
    wrong <- c(
      if (nrow(inputs$partitions) == 1L && row$by_partition && any(!out$by_partition[same])) {
        paste("asks by partition for what another row gives in total, which is the same in a",
              "model with one partition; leave one of them out")
      },
      if (ages && row$quantity != "numbers") {
        "has ages, which only \"numbers\" takes; set `age_lower` and `age_upper` to NA"
      } else if (ages && !length(.opal_output_age_classes(row, age))) {
        sprintf("has an age range without an age class; the model has the ages %s to %s years",
                format(age[1L]), format(age[length(age)]))
      },
      if (!vulnerable && !is.na(row$target)) {
        "has a target, which only \"vulnerable_biomass\" takes; set `target` to NA"
      } else if (vulnerable && is.na(row$target)) {
        "needs an index as its `target`"
      } else if (vulnerable && row$target %in% cfg$data$indices$index &&
                 !(row$target %in% inputs$index_records$index)) {
        paste("names an index that the model does not use: it has no observation in the model",
              "years, or its likelihood row has use = FALSE")
      })
    for (text in wrong) {
      issue("setup_outputs", sprintf("`outputs` row %s %s.", .opal_row_key(out, i), text))
    }
  }
}

# The rows of `out` with the quantity, target and ages of row `i`.
.opal_same_output <- function(out, i) {
  key <- .opal_key(out$quantity, out$target, out$age_lower, out$age_upper)
  which(key == key[i])
}

# `cfg` with the table `outputs`, checked as opal_setup() does. The rest of `cfg` was checked when
# the object was made.
.opal_config_with_outputs <- function(cfg, inputs, outputs) {
  # A data frame, whatever table it was: a pointer in it could not be saved.
  cfg$outputs <- if (is.data.frame(outputs)) .opal_plain_tables(outputs) else outputs
  state <- new.env(parent = emptyenv())
  state$messages <- .opal_setup_messages_empty()
  cfg["outputs"] <- .opal_mark_utf8(cfg["outputs"])
  state$cfg <- cfg
  tryCatch({
    .opal_setup_phase(state, "format", list(function(cfg, issue) {
      .opal_config_check_table(cfg$outputs, "outputs", issue)
    }))
    .opal_setup_phase(state, "structure", list(function(cfg, issue) {
      .opal_check_outputs(cfg$outputs, cfg$data$fleets$fleet, unique(cfg$data$indices$index), issue)
    }))
    .opal_setup_phase(state, "engine", list(.opal_stage_check_new_outputs))
    .opal_setup_phase(state, "outputs", list(function(cfg, issue) {
      .opal_setup_check_outputs(cfg, inputs, issue)
    }))
  }, opal_setup_errors = function(e) {
    e$message <- sub("^opal_setup\\(\\)", "opal_update()", e$message)
    stop(e)
  })
  cfg
}

# The Hessian of a fit --------------------------------------------------------------------

# What `x$fit$hessian` holds: the Hessian of the fixed effects at the estimates (with random
# effects that of the marginal objective), the gradient, and whether standard errors can be
# taken from them, by the rule of opal_estimates() (#388): `valid`, with what it depends on.
# `made_for` is the fit that it belongs to, and `id` the hash of all this. With random effects
# the Hessian is made from differences of the gradient, else it is exact (.opal_fit_hessian()).
# It is made once, by opal_check() or when it is first needed, and read through
# .opal_fixed_covariance().
.opal_hessian_record <- function(x, hessian, gradient, positive = NULL) {
  par <- x$fit$opt$par
  gradient <- as.vector(gradient)
  report <- structure(list(gradient.fixed = gradient), opal_hessian = as.matrix(hessian))
  held <- .opal_kkt_held(par, gradient, x$bounds$lower, x$bounds$upper)
  outside <- par < x$bounds$lower | par > x$bounds$upper
  if (is.null(positive)) positive <- .opal_estimates_hessian_pd(x, report)
  distance <- if (positive) .opal_estimates_distance(x, report)
  record <- list(
    made_for = .opal_hessian_target(x), hessian = unname(as.matrix(hessian)), gradient = gradient,
    # With parameters held at a bound that of the others, as in opal_check().
    positive = positive, held = unname(which(held)), outside = unname(which(outside)),
    distance = distance$distance %||% NA_real_, farthest = distance$index %||% NA_integer_)
  record$valid <- .opal_hessian_valid(record)
  record$id <- .opal_obj_hash(.opal_one_form(record))
  record
}

.opal_hessian_valid <- function(record, max_distance = .opal_estimates_max_distance) {
  record$positive && !length(record$held) && !length(record$outside) &&
    isTRUE(record$distance <= max_distance)
}

# What a Hessian depends on: the engine's code, and the model and fit of the object (the data,
# weights, map and bounds, and every estimate). The identity is the stored one, which is checked
# whenever the object is used.
.opal_hessian_target <- function(x) {
  .opal_obj_hash(list(engine = .opal_engine_signature(), identity = x$identity))
}

# Whether `x` has a record, as it was made, and it is that of its fit.
.opal_hessian_current <- function(x) {
  record <- x$fit$hessian
  !is.null(record) && identical(record$made_for, .opal_hessian_target(x)) &&
    identical(record$id, .opal_obj_hash(.opal_one_form(record[setdiff(names(record), "id")])))
}

# `x` with the record of its fit; computed only where there is none.
.opal_keep_hessian <- function(x) {
  if (.opal_hessian_current(x)) return(x)
  par <- x$fit$opt$par
  x$fit$hessian <- .opal_at_fit(x, function(object) {
    gradient <- object$gr(par)
    .opal_hessian_record(x, .opal_fit_hessian(object, par), gradient)
  })
  x
}

# Whether standard errors can be taken from the kept Hessian: not after a check that ended in
# an error either (#388).
.opal_hessian_usable <- function(x, max_distance = .opal_estimates_max_distance) {
  is.null(.opal_estimates_check_error(x)) && .opal_hessian_valid(x$fit$hessian, max_distance)
}

# Why it is not usable, and what to do: texts for a message.
.opal_hessian_problems <- function(x) {
  error <- .opal_estimates_check_error(x)
  if (!is.null(error)) {
    return(list(why = sprintf("opal_check() of this fit ended in an error (%s)", trimws(error)),
                advice = "opal_check() cannot pass the fit until that error is solved."))
  }
  r <- x$fit$hessian
  names <- data.frame(parameter = .opal_expand_parameter_names(names(x$fit$opt$par)))
  # As the check names them, by the configuration.
  of <- function(i) .opal_enumerate(.opal_at_bounds_shown(
    .opal_label_at_bounds(x, names[i, , drop = FALSE])))
  why <- c(
    if (!r$positive) "the Hessian at the estimates is not positive definite",
    if (length(r$held)) paste("held at a bound:", of(r$held)),
    if (length(r$outside)) paste("outside the bounds:", of(r$outside)),
    if (r$positive && !length(r$held) && !length(r$outside)) {
      if (is.na(r$distance)) "the Hessian at the estimates is numerically singular" else {
        .opal_short_text(r$distance, of(r$farthest))
      }
    })
  bounds <- length(r$held) || length(r$outside)
  list(why = paste(why, collapse = "; "), advice = if (bounds) paste(
    "Fix such a parameter, or change its bounds, with parameter_values(), run opal_setup() and",
    "opal_obj() again and fit the new object.") else if (!r$positive || is.na(r$distance)) {
      "Check the fit with opal_check()."
    } else if (length(x$random)) "Continue the fit with opal_fit(x, n_passes = 5)." else
      "Continue the fit with opal_fit(x, newton_steps = 5).")
}

# The covariance of the fixed effects of a fit, in the order of `x$fit$opt$par`, or an error of
# class `opal_covariance_invalid` that says why there is none. `fn` is the function that needs
# it, and `max_distance` how many standard errors from the optimum it accepts, as in
# opal_estimates(). A caller that will ask again keeps the value of .opal_keep_hessian() first.
.opal_fixed_covariance <- function(x, fn, max_distance = .opal_estimates_max_distance) {
  x <- .opal_keep_hessian(x)
  if (!.opal_hessian_usable(x, max_distance)) {
    problems <- .opal_hessian_problems(x)
    .opal_abort("covariance_invalid", sprintf(
      "%s(): the fit has no valid covariance of its estimates: %s. %s", fn, problems$why,
      problems$advice))
  }
  names <- .opal_expand_parameter_names(names(x$fit$opt$par))
  matrix(solve(x$fit$hessian$hessian), length(names), dimnames = list(names, names))
}

# The table of outputs ---------------------------------------------------------------------

# How many values of rows that are not default ones are many.
.opal_outputs_many <- 1000L

# `x` with its reported quantities, for opal_derived(x, "outputs") of an object that has none.
.opal_outputs_now <- function(x) {
  if (is.null(x$fit$opt)) {
    .opal_abort("outputs_missing",
      "The reported quantities are calculated after a fit: run x <- opal_fit(x) first.")
  }
  # Once in a session: a loop over the fits of a grid would repeat it.
  if (!isTRUE(.opal_cache_state$outputs_said)) {
    .opal_cache_state$outputs_said <- TRUE
    .opal_inform("outputs_calculated", paste(
      "opal_derived(): the reported quantities and their standard errors are not stored in this fit,",
      "so they are calculated now, and at each such call. To keep them in the object, run",
      "x <- opal_update(x, outputs = x$config$outputs). (Said once in a session.)"))
  }
  .opal_update_outputs(x, x[["config"]]$outputs)
}

# `x`, a fit of the new engine, with the values that its table `outputs` asks for and their
# standard errors at the stored estimates, as the analysis "outputs". Nothing is optimised but
# the random effects at the estimates.
.opal_store_outputs <- function(x) {
  failure <- NULL
  if (length(x$fit$opt$par)) x <- tryCatch(.opal_keep_hessian(x), error = function(e) {
    failure <<- conditionMessage(e)
    x
  })
  parameters <- x$fit$parameters
  inputs <- .opal_engine_inputs_at(x, parameters, x$map, x$random)
  table <- .opal_output_table(x[["config"]], inputs, .opal_object_pass(x))
  if (nrow(table)) table$se <- .opal_output_se(x, table, failure)
  .opal_store_derived(x, "outputs", table, "fit",
                      list(outputs_id = .opal_outputs_id(x[["config"]])))
}

# The standard error of each row of `table`, by the delta method in RTMB::sdreport(). NA where
# opal gives none (#388), and for a value that is 0 or that no estimate moves: 0 would say that
# it is known. `failure`: why there is no Hessian.
.opal_output_se <- function(x, table, failure = NULL) {
  none <- rep(NA_real_, nrow(table))
  record <- x$fit$hessian
  say <- function(why, advice) {
    .opal_inform("outputs_no_se", sprintf(
      "The reported quantities have no standard errors: %s. %s", why, advice))
    none
  }
  # With random effects only, the covariance is that of these.
  no_fixed <- !length(x$fit$opt$par)
  if (no_fixed && !.opal_obj_has_random(x)) {
    return(say("nothing is estimated in this model", "Its values are those at the starting values."))
  }
  if (!is.null(failure)) {
    return(say(paste0("the Hessian could not be calculated (", trimws(failure), ")"),
               "Check the fit with opal_check()."))
  }
  if (!no_fixed && !.opal_hessian_usable(x)) {
    problems <- .opal_hessian_problems(x)
    return(say(problems$why, problems$advice))
  }
  hessian <- if (no_fixed) matrix(0, 0L, 0L) else record$hessian
  started <- proc.time()[["elapsed"]]
  se <- tryCatch(suppressWarnings(.opal_at_fit(x, function(object) {
    RTMB::sdreport(object, par.fixed = x$fit$opt$par, hessian.fixed = hessian)$sd
  })), error = function(e) conditionMessage(e))
  if (is.character(se)) {
    return(say(paste0("RTMB::sdreport() failed (", trimws(se), ")"),
               "Check the fit with opal_check()."))
  }
  # Fewer values would be given to the wrong rows.
  if (length(se) != nrow(table)) {
    return(say(sprintf("RTMB::sdreport() gave %d standard errors for %d values", length(se),
                       nrow(table)), "This is an error in opal; please report it."))
  }
  if (any(is.finite(table$value)) && !any(is.finite(se))) {
    return(say("RTMB::sdreport() gave no finite standard error",
               "Check the fit with opal_check()."))
  }
  .opal_inform_many_outputs(table, proc.time()[["elapsed"]] - started)
  .opal_output_valid_se(se, table$value)
}

.opal_output_valid_se <- function(se, estimate) {
  valid <- is.finite(se) & is.finite(estimate) & estimate != 0 & se > 1e-12 * abs(estimate)
  replace(se, !valid, NA_real_)
}

.opal_inform_many_outputs <- function(table, seconds) {
  extra <- !(table$quantity %in% .opal_structure_options$outputs[1:4]) | table$partition != "all"
  if (sum(extra) <= .opal_outputs_many) return(invisible())
  .opal_inform("outputs_many_values", sprintf(paste(
    "The standard errors of the reported quantities took %s: %d values, %d of them of rows",
    "that are not in the default table. Each value adds time. Rows with adreport = FALSE in",
    "the table `outputs` are left out."), .opal_format_seconds(seconds), nrow(table),
    sum(extra)))
}

# The reported values, one row each, in the order of RTMB::sdreport(), with the columns of every
# table of values: time, partition, what it is, value (R44). `pass` is the numeric
# pass at the estimates.
.opal_output_table <- function(cfg, inputs, pass) {
  asked <- cfg$outputs[cfg$outputs$adreport, , drop = FALSE]
  partitions <- inputs$partitions
  one <- function(i) {
    row <- inputs$outputs[[i]]
    when <- .opal_output_times(row, inputs)
    n <- nrow(when)
    p <- if (row$by_partition) rep(seq_len(nrow(partitions)), each = n) else rep(NA, n)
    of <- function(column) partitions[[column]][p]
    all <- function(x) rep(x, length(p))
    .opal_data_frame(c(
      lapply(when, rep_len, length(p)),
      list(partition = ifelse(is.na(p), "all", of("name")), sex = of("sex"), area = of("area"),
           morph = of("morph"), quantity = all(row$quantity), target = all(asked$target[i]),
           age_lower = all(asked$age_lower[i]), age_upper = all(asked$age_upper[i]),
           units = all(.opal_output_unit(row, cfg, inputs)),
           value = .opal_output_numbers(row, pass, inputs),
           se = all(NA_real_))), length(p))
  }
  if (nrow(asked)) return(do.call(rbind, lapply(seq_len(nrow(asked)), one)))
  # Nothing is asked for: the columns of any table.
  cfg$outputs <- data.frame(quantity = "spawning_biomass", target = NA_character_,
                            age_lower = NA_real_, age_upper = NA_real_, adreport = TRUE,
                            by_partition = FALSE)
  inputs$outputs <- .opal_engine_outputs(cfg, inputs)
  .opal_output_table(cfg, inputs, pass)[0L, ]
}

# The values of a row in plain numbers. The depletion of a partition that does not spawn is 0 / 0, so
# NA. Anything else that is no number stays what it is, for the caller to find.
.opal_output_numbers <- function(row, walk, inputs) {
  value <- .opal_output_value(row, walk, inputs)
  if (!row$quantity %in% c("static_depletion", "dynamic_depletion")) return(value)
  of <- function(quantity) .opal_output_value(replace(row, "quantity", quantity), walk, inputs)
  unfished <- if (row$quantity == "static_depletion") .opal_output_unfished(row, walk) else
    of("dynamic_unfished_spawning_biomass")
  none <- of("spawning_biomass") == 0 & unfished == 0
  replace(value, none %in% TRUE, NA_real_)
}

# When the values of a row are: `year` (model year), `step` and the calendar time `t`. The end
# of the last step is the start of the step after it, as opal 0.2.0 labels it (R44).
.opal_output_times <- function(row, inputs) {
  steps <- inputs$steps
  if (row$quantity == "vulnerable_biomass") {
    event <- match(inputs$index_records$event[row$index_rows], inputs$events$event)
    k <- match(inputs$events$step[event], steps$step)
    return(data.frame(year = steps$year[k], step = steps$step[k],
                      t = steps$t_start[k] + inputs$events$fraction[event] * steps$dt[k]))
  }
  last <- steps[nrow(steps), ]
  new_year <- last$step_in_year == round(1 / last$dt)
  data.frame(year = c(steps$year, last$year + as.integer(new_year)),
             step = c(steps$step, last$step + 1L), t = c(steps$t_start, last$t_start + last$dt))
}

# The unit of a row, or NA: depletion has none, and spawning output only where it is biomass.
.opal_output_unit <- function(row, cfg, inputs) {
  count <- .opal_setting(cfg, "count_units")
  biomass <- .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), count)
  switch(row$quantity,
    spawning_biomass = , dynamic_unfished_spawning_biomass =
      if (.opal_spawning_is_biomass(cfg)) biomass else NA_character_,
    recruitment = , numbers = count,
    vulnerable_biomass =
      if (inputs$index_records$in_weight[row$index_rows[1L]]) biomass else count,
    NA_character_)
}

# The hash of the table `outputs`: beside the identity of the model, not in it (R5).
.opal_outputs_id <- function(cfg) .opal_obj_hash(.opal_one_form(.opal_plain_tables(cfg$outputs)))

# Whether the rows of `out` that are reported are the four default ones, in any order.
.opal_asks_default_outputs <- function(out) {
  out <- out[out$adreport, , drop = FALSE]
  nrow(out) == 4L && setequal(out$quantity, .opal_structure_options$outputs[1:4]) &&
    !any(out$by_partition)
}

# For opal_multistart(), which gives them to the fit that it returns and not to those of every
# start: `code`, a fit, without its outputs.
.opal_outputs_state <- new.env(parent = emptyenv())
.opal_outputs_state$left_out <- FALSE

.opal_without_outputs <- function(code) {
  old <- .opal_outputs_state$left_out
  on.exit(.opal_outputs_state$left_out <- old)
  .opal_outputs_state$left_out <- TRUE
  code
}

# After a fit: the outputs, when the table asks for others than the default ones, which would
# make every fit take longer. The fit is kept whatever happens here.
.opal_outputs_after_fit <- function(x) {
  if (!.opal_is_v7(x) || .opal_outputs_state$left_out) return(x)
  if (.opal_asks_default_outputs(x[["config"]]$outputs)) return(x)
  tryCatch(.opal_store_outputs(x), error = function(e) {
    .opal_warn("outputs_failed", paste0(
      "The fit is kept, but its reported quantities could not be calculated: ",
      conditionMessage(e), " Try again with opal_update(x, outputs = x$config$outputs)."))
    x
  })
}

# opal_update(x, outputs = ) ----------------------------------------------------------------

# `x` whose table is about to be replaced, so that it does not matter that it was changed by
# hand. Every other change by hand is still found.
.opal_outputs_replaced <- function(x) {
  if (inherits(x, "opal_obj") && .opal_is_v7(x)) {
    x$configuration$outputs_id <- .opal_outputs_id(x[["config"]])
  }
  x
}

# `x` with another table of outputs. The model is the same, so the fit, its check and the draws
# stay. A fit gets the values and standard errors, if the model still gives its objective.
.opal_update_outputs <- function(x, outputs) {
  x$config <- .opal_config_with_outputs(x[["config"]], x[["engine_inputs"]], outputs)
  x$configuration$outputs_id <- .opal_outputs_id(x[["config"]])
  x$derived[["outputs"]] <- NULL
  if (is.null(x$fit$opt)) return(x)
  x <- .opal_obj_seal(x)
  # Builds the runtime with the new table, which compares the objective with the stored one.
  tryCatch(opal_rtmb(x), opal_fit_objective_differs = function(e) {
    .opal_abort("update_outputs_objective", paste(
      "opal_update(): at the stored estimates the model does not give the objective of the fit,",
      "so standard errors made now would not be those of this fit. Nothing was changed.",
      "Make a new object and fit it, with the outputs in its configuration:",
      "cfg <- x$config; cfg$outputs <- outputs;",
      "x <- opal_fit(opal_obj(opal_setup(cfg, engine = \"event_walk\")))"))
  })
  .opal_store_outputs(x)
}

.opal_update_refuse_outputs <- function() {
  .opal_abort("update_outputs_engine", paste(
    "opal_update(): `outputs` works only on objects of the new engine, made with",
    "opal_obj(opal_setup(cfg, engine = \"event_walk\")). The engine of opal 0.2.0 always reports",
    "its four series: RTMB::sdreport(opal_rtmb(x))."))
}
