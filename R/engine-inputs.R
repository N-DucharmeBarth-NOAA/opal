# The inputs of the new engine (#298) ------------------------------------------------
#
# dev/ENGINE-SPEC.md section 3. `.opal_engine_inputs()` turns a checked configuration
# into tables that refer to each other by row number: the engine reads them and the
# parameters, nothing else (R4). Names stay in the tables for messages and outputs.
# Ages are in steps, rates per step, numbers in count_units, weights in mass_units.
#
# This file has the state: versions, biology, parameters and the initial state;
# engine-records.R has catch, observations and events.
#
# Plain R, one function per table, no RTMB call (R3). The numbers come from the
# configuration's tables, never from the 0.2.0 adapter's data list or from
# `cfg$legacy`. opal_setup() makes the inputs of every configuration, so that what is
# wrong is reported there, and keeps them with engine = "event_walk".
#
# Tables sort by name in the C locale, so that the order of the rows of the
# configuration's tables changes nothing (invariant 8).

# One text per row from its key columns, to match the rows of two tables.
.opal_key <- function(...) paste(..., sep = "\r")

.opal_engine_inputs <- function(cfg) {
  cfg <- .opal_fill_default_fecundity(cfg)
  n_age <- .opal_setting(cfg, "n_age")
  if (n_age < 2) {
    .opal_abort("setup_setting", sprintf(paste(
      "Setting 'n_age' is %s. The model needs at least two age classes, the last of them a",
      "plus group."), format(n_age)))
  }
  names <- .opal_engine_version_names(cfg)
  versions <- .opal_engine_versions(cfg, names)
  version_index <- .opal_engine_version_index(cfg, versions, names)
  rows <- .opal_engine_parameter_rows(cfg, versions)
  partitions <- .opal_engine_partitions(cfg)
  inputs <- c(
    list(steps = .opal_engine_steps(cfg)),
    partitions,
    list(length_bins = .opal_engine_length_bins(cfg), versions = versions,
         version_index = version_index),
    .opal_engine_parameters(cfg, versions, rows),
    list(options = .opal_engine_options(cfg)))
  .opal_setup_message_random_bounds(inputs)
  biology <- .opal_engine_biology(cfg, versions, version_index, partitions$partition_sets)
  inputs[names(biology)] <- biology
  selectivity <- .opal_engine_selectivity(inputs)
  inputs[names(selectivity)] <- selectivity
  inputs$not_run <- .opal_engine_not_run(cfg)
  inputs <- .opal_engine_initial_removals(cfg, inputs, rows)

  # Time and data (engine-records.R).
  cfg$timing <- .opal_engine_times(cfg$timing)
  catch <- .opal_engine_catch(cfg)
  fished <- unique(catch$fleet)
  catch <- catch[catch$step >= .opal_setting(cfg, "first_catch_step"), , drop = FALSE]
  index <- .opal_engine_index_records(cfg, inputs, rows)
  compositions <- .opal_engine_composition_records(cfg, inputs, rows)
  inputs$partition_sets <- compositions$partition_sets
  inputs$not_run <- c(inputs$not_run, compositions$not_run,
                      .opal_engine_joint_samples(cfg, compositions$samples, catch, fished))
  collected <- .opal_engine_accumulators(cfg, inputs, compositions$records, catch, fished)
  inputs$events <- .opal_engine_events(inputs, index, collected$accumulators, catch)
  inputs$removals <- .opal_engine_removals(inputs, catch, collected$accumulators)
  inputs$accumulators <- .opal_engine_accumulator_events(inputs$events, inputs$removals,
                                                         collected$accumulators)
  # The time of a record is that of its event or accumulator.
  at_index <- which(inputs$events$kind == "index")
  inputs$index_records <- .opal_engine_drop_time(
    c(list(event = inputs$events$event[at_index[match(index$obs, inputs$events$ref[at_index])]]),
      index))
  inputs$index_obs <- log(index$value)
  records <- compositions$records
  inputs$composition_records <- .opal_engine_drop_time(
    c(records["record"], list(accumulator = collected$of_record), records[-1L]))
  inputs[c("comp_obs", "schemes")] <- compositions[c("comp_obs", "schemes")]

  constants <- .opal_engine_map_constants(inputs, cfg, rows = rows)
  inputs[names(constants)] <- constants
  .opal_engine_average_catchability(cfg, inputs)
}

.opal_engine_steps <- function(cfg) {
  cfg$calendar[c("step", "year", "step_in_year", "t_start", "dt")]
}

# `partitions`, by name, and `partition_sets`: the partitions of each group, "all" first.
.opal_engine_partitions <- function(cfg) {
  p <- cfg$partitions[order(cfg$partitions$partition, method = "radix"), , drop = FALSE]
  sets <- lapply(.opal_group_members(cfg), function(x) sort(match(x, p$partition)))
  groups <- c(.opal_default_group,
              sort(setdiff(names(sets), .opal_default_group), method = "radix"))
  list(partitions = .opal_data_frame(list(
         partition = seq_len(nrow(p)), name = p$partition, sex = p$sex, area = p$area,
         morph = p$morph, natal_origin = p$natal_origin), nrow(p)),
       partition_sets = sets[groups])
}

# The length bins, or NULL: a model with nothing at length needs none.
.opal_engine_length_bins <- function(cfg) {
  mid <- .opal_grid_mids(cfg)
  if (is.null(mid)) return(NULL)
  width <- .opal_setting(cfg, "length_bin_width")
  lower <- .opal_setting(cfg, "length_bin_start") + (seq_along(mid) - 1) * width
  .opal_data_frame(list(bin = seq_along(mid), lower = lower, upper = lower + width,
                        mid = lower + width / 2), length(mid))
}

# The age of the first age class, in steps (R43). Whole: (5 / 12) / (1 / 12) is not exactly 5,
# and integers made from it would be one too low.
.opal_first_age <- function(cfg) {
  .opal_whole_steps(.opal_setting(cfg, "min_age") / .opal_setting(cfg, "dt"))
}

# The age of the first age class for growth, in steps: that of the model, as for everything
# else at age (R43). Only a model imported from opal 0.2.0 can have its own, in the setting
# `growth_first_age`: that version counts the ages of growth from one step, whatever its
# `min_age` is, and an import keeps its growth (#360). An import made before there was this
# setting has none; its growth counts from one step too.
.opal_first_growth_age <- function(cfg) {
  dt <- .opal_setting(cfg, "dt")
  other <- if (is.null(cfg$legacy)) .opal_setting(cfg, "min_age") else dt
  .opal_whole_steps(.opal_setting(cfg, "growth_first_age", other) / dt)
}

# The CV of length outside the reference ages: held at that of the nearest one, as Stock
# Synthesis does, or, as in opal 0.2.0, on the straight line in mean length through both.
.opal_growth_cv_outside <- function(cfg) {
  if (identical(.opal_setting(cfg, "preset"), "legacy")) "line" else "held"
}

# Whether that makes a difference: a class outside the reference ages `A1` and `A2` (places
# among the `n_age` classes), or a length at `A2` that is not L2, because of the plus group's
# adjustment (`plus_group`) or of K multipliers (`n_multiplier` of them).
.opal_growth_has_outside <- function(A1, A2, n_age, plus_group, n_multiplier) {
  A1 > 1 || A2 < n_age || plus_group == "ss3_approximation" || n_multiplier > 0
}

# The choices that are not values: each is a named form, never the preset (R4).
.opal_engine_options <- function(cfg) {
  # Not called `setting`: that is a verb, and the signature of the engine would take in its code.
  set_to <- function(name, default = NULL) .opal_setting(cfg, name) %||% default
  weight <- function(component) .opal_scalar_lambda(cfg$likelihood, component)
  list(n_age = as.integer(set_to("n_age")),
       first_age = .opal_first_age(cfg),
       first_growth_age = .opal_first_growth_age(cfg),
       growth_plus_group = set_to("growth_plus_group", "none"),
       growth_cv_outside = .opal_growth_cv_outside(cfg),
       initial_state = set_to("initial_state", "equilibrium"),
       initial_f_pulses = 1L,
       catch_method = set_to("catch_method"),
       # The age classes with spawning output (R23): fish do not spawn in the step in which
       # they recruit, or, as in opal 0.2.0, the youngest class counts in B0 only.
       spawning_classes = if (identical(set_to("preset"), "legacy")) "all" else
         "from_second",
       # What the penalty on catch that cannot be taken reads (R29): the largest harvest
       # rate at age, or, as opal 0.2.0, the sum of the fleets' rates.
       penalty_reads = if (identical(set_to("preset"), "legacy")) "sum_of_rates" else
         "largest_rate",
       # The fish that a fleet with selectivity at length takes of an age (R58): with the
       # lengths and weight of the selected ones, or, as in opal 0.2.0, of all fish of the age.
       length_within_age = if (identical(set_to("preset"), "legacy")) "average" else
         "selected",
       # Fish beyond the length bins (#304): the lengths of each age are cut at the bins and
       # rescaled, or the fish count in the first and last bin.
       length_grid_tails = .opal_length_grid_tails(cfg),
       # The widths over which the cap and the penalty set in. Two values, because #351
       # varies them separately; not settings.
       cap_eps = 0.001,
       catch_penalty_eps = 0.001,
       # What `log_cpue_q` is relative to (R37).
       catchability_unit = .opal_catchability_unit(cfg),
       prior_mapped_only = isTRUE(set_to("prior_mapped_only")),
       lambda_recruitment = weight("recruitment"),
       lambda_initial_recruitment = weight("initial_recruitment"),
       lambda_prior = weight("prior"),
       lambda_penalty = weight("penalty"))
}

# Versions -----------------------------------------------------------------------------

# The version name of every quantity, target and partition, from step `from_step` on:
# `version_map` resolved as CONFIG-SPEC section 5.6 says. A quantity reserved for a
# later stage is left out, and so is catchability of an index without observations.
.opal_engine_version_names <- function(cfg) {
  vm <- cfg$version_map
  vm <- vm[vm$quantity %in% .opal_form_quantities(reserved = FALSE) &
             (vm$quantity != "catchability" | vm$target %in% cfg$data$indices$index), ,
           drop = FALSE]
  vm <- vm[order(vm$quantity, vm$target, method = "radix"), , drop = FALSE]
  id <- .opal_key(vm$quantity, vm$target)
  # One version for every step and partition: its row says it all.
  plain <- is.na(vm$step) & is.na(vm$month) & vm$group == .opal_default_group
  one <- plain & !(id %in% id[!plain | duplicated(id)])
  partitions <- sort(cfg$partitions$partition, method = "radix")
  n <- length(partitions)
  each <- function(x) rep(x, each = n)
  pieces <- list(.opal_data_frame(list(
    quantity = each(vm$quantity[one]), target = each(vm$target[one]),
    partition = rep(seq_len(n), sum(one)), from_step = rep(1L, n * sum(one)),
    version = each(vm$version[one])), n * sum(one)))
  for (k in which(!one & !duplicated(id))) {
    v <- .opal_version_lookup(cfg, vm$quantity[k], vm$target[k])
    p <- match(v$partition, partitions)
    new <- c(TRUE, v$version[-1L] != v$version[-nrow(v)] | p[-1L] != p[-nrow(v)])
    pieces[[length(pieces) + 1L]] <- .opal_data_frame(list(
      quantity = rep(vm$quantity[k], sum(new)), target = rep(vm$target[k], sum(new)),
      partition = p[new], from_step = v$step[new], version = v$version[new]), sum(new))
  }
  out <- do.call(rbind, pieces)
  out <- out[order(out$quantity, out$target, out$partition, out$from_step, method = "radix"), ,
             drop = FALSE]
  row.names(out) <- NULL
  out
}

# The versions in use. A version that no target uses at any step has no row, and its
# parameters are not in the model.
.opal_engine_versions <- function(cfg, names = .opal_engine_version_names(cfg)) {
  used <- unique(names[c("quantity", "version")])
  used <- used[order(used$quantity, used$version, method = "radix"), , drop = FALSE]
  v <- cfg$versions
  row <- match(.opal_key(used$quantity, used$version), .opal_key(v$quantity, v$version))
  .opal_data_frame(list(version = seq_len(nrow(used)), quantity = used$quantity,
                        name = used$version, form = v$form[row], basis = v$basis[row]),
                   nrow(used))
}

.opal_engine_version_index <- function(cfg, versions,
                                       names = .opal_engine_version_names(cfg)) {
  out <- names
  out$version <- match(.opal_key(out$quantity, out$version),
                       .opal_key(versions$quantity, versions$name))
  out
}

# The version of `quantity` for each target, step and partition (vectors, recycled to
# the longest); NA when the model has no version of the quantity.
.opal_engine_version_at <- function(version_index, quantity, target, step, partition) {
  if (!length(target) || !length(step)) return(integer())
  n <- max(length(target), length(step), length(partition))
  rows <- version_index[version_index$quantity == quantity, , drop = FALSE]
  wanted <- .opal_key(rep_len(target, n), rep_len(partition, n))
  step <- rep_len(step, n)
  given <- .opal_key(rows$target, rows$partition)
  out <- rep(NA_integer_, n)
  # `from_step` increases within a target and partition: the last one reached holds.
  for (k in seq_len(nrow(rows))) {
    out[wanted == given[k] & step >= rows$from_step[k]] <- rows$version[k]
  }
  out
}

# Biology ------------------------------------------------------------------------------

# The quantities whose versions a biology row names.
.opal_engine_biology_quantities <- c(
  "growth", "growth_variability", "natural_mortality", "maturity", "fecundity", "sex_ratio",
  "spawning_potential", "weight", "length_weight")

# `biology`: which versions each partition has, always those of the start of the step
# (fraction 0). A number of `biology` is the biology of all partitions at a time; it has one
# row for each set of partitions that share theirs, so one row when nothing differs. Returns
# `biology`, and `partition_sets` with the sets it needs that are no group of the
# configuration after its groups.
.opal_engine_biology <- function(cfg, versions, version_index,
                                 partition_sets = .opal_engine_partitions(cfg)$partition_sets) {
  quantities <- .opal_engine_biology_quantities
  steps <- sort(unique(version_index$from_step[version_index$quantity %in% quantities]))
  x <- .opal_engine_combinations(
    .opal_engine_biology_used(version_index, steps, nrow(cfg$partitions)), partition_sets)
  n <- length(x$number)
  list(partition_sets = x$partition_sets,
       biology = .opal_data_frame(c(list(biology = x$number, fraction = rep(0, n),
                                         partition_set = x$partition_set), x$versions), n))
}

# The versions of the biology quantities at each of `steps`, as .opal_engine_combinations()
# takes them.
.opal_engine_biology_used <- function(version_index, steps, n_partition) {
  quantities <- .opal_engine_biology_quantities
  lapply(stats::setNames(quantities, quantities), function(q) {
    .opal_engine_versions_by_partition(version_index, q, NA_character_, steps, n_partition)
  })
}

# The number of `biology` at each step.
.opal_engine_biology_at <- function(inputs, step) {
  if (!length(step)) return(integer())
  # One number: it holds at every step.
  if (length(unique(inputs$biology$biology)) == 1L) {
    return(rep(inputs$biology$biology[1L], length(step)))
  }
  used <- .opal_engine_biology_used(inputs$version_index, step, nrow(inputs$partitions))
  .opal_engine_number_of(used, inputs$biology, "biology", inputs$partition_sets)
}

# Selectivity --------------------------------------------------------------------------

# `selectivity`: which versions of selectivity at length (`at_length`) and at age (`at_age`)
# each partition has, built as `biology`: a number is the selectivity of a fleet for all
# partitions, with one row for each set of partitions that share theirs. By default that is
# one row: a fleet selects fish of a length alike, whatever their sex or morph. Fleets that
# share their versions share a number. Every number has every partition: one without a row
# would not be fished by the fleet.
.opal_engine_selectivity <- function(inputs) {
  v <- inputs$version_index
  at <- unique(v[grepl("^selectivity_", v$quantity), c("target", "from_step")])
  at <- at[order(at$target, at$from_step, method = "radix"), , drop = FALSE]
  x <- .opal_engine_combinations(
    .opal_engine_selectivity_used(inputs, at$target, at$from_step), inputs$partition_sets)
  selectivity <- .opal_data_frame(
    c(list(selectivity = x$number, partition_set = x$partition_set), x$versions),
    length(x$number))
  # Until fleets fish in areas (stage 11b).
  .opal_engine_check_cover(selectivity, "selectivity", x$partition_sets,
                           nrow(inputs$partitions))
  list(partition_sets = x$partition_sets, selectivity = selectivity)
}

# The versions of each fleet and step, as .opal_engine_combinations() takes them. A component
# of form "none" is NA; with both NA the selectivity is 1 at every age.
.opal_engine_selectivity_used <- function(inputs, fleet, step) {
  used <- lapply(c(at_length = "selectivity_length", at_age = "selectivity_age"), function(q) {
    .opal_engine_versions_by_partition(inputs$version_index, q, fleet, step,
                                       nrow(inputs$partitions))
  })
  lapply(used, function(v) replace(v, inputs$versions$form[v] %in% "none", NA))
}

# The number of `selectivity` of each fleet at each step.
.opal_engine_selectivity_at <- function(inputs, fleet, step) {
  if (!length(fleet) || !length(step)) return(integer())
  .opal_engine_number_of(.opal_engine_selectivity_used(inputs, fleet, step), inputs$selectivity,
                         "selectivity", inputs$partition_sets)
}

# Versions by partition ----------------------------------------------------------------

# The version of `quantity` for each target and step (vectors, recycled to the longest), as a
# matrix with a column per partition.
.opal_engine_versions_by_partition <- function(version_index, quantity, target, step,
                                               n_partition) {
  n <- if (length(step)) max(length(target), length(step)) else 0L
  matrix(vapply(seq_len(n_partition), function(p) {
    .opal_engine_version_at(version_index, quantity, target, step, p)
  }, integer(n)), n, n_partition)
}

# The versions of `used`, a list of matrices [time, partition] by quantity, as one text each.
.opal_engine_version_text <- function(used) {
  matrix(do.call(paste, lapply(used, as.vector)), nrow(used[[1L]]), ncol(used[[1L]]))
}

# The distinct rows of `used`, versions by time and partition (above), as the rows of a table:
# `number`, that of the combination in order of first use; `partition_set`, a set of
# partitions with the same versions; and `versions` by quantity. With `partition_sets`, to
# which the sets that are missing there are added.
.opal_engine_combinations <- function(used, partition_sets) {
  text <- .opal_engine_version_text(used)
  time <- which(!duplicated(text))
  members <- lapply(time, function(k) {
    unname(split(seq_len(ncol(text)), factor(text[k, ], unique(text[k, ]))))
  })
  number <- rep(seq_along(time), lengths(members))
  members <- unlist(members, recursive = FALSE)
  partition_sets <- .opal_engine_add_sets(partition_sets, members)
  first <- cbind(time[number], vapply(members, `[`, 1L, 1L))
  list(partition_sets = partition_sets, number = number,
       partition_set = match(members, partition_sets),
       versions = lapply(used, function(v) v[first]))
}

# `partition_sets` with those of `members`, sets of partitions, that it does not have.
.opal_engine_add_sets <- function(partition_sets, members) {
  new <- unique(members[!(members %in% partition_sets)])
  # A name that a group has already gets a number.
  names <- make.unique(c(names(partition_sets), vapply(new, function(x) {
    paste("partitions", paste(x, collapse = " "))
  }, "")))
  stats::setNames(c(partition_sets, new), names)
}

# The row of `table` (`biology` or `selectivity`, whose column `name` has the numbers) that
# each partition has under `number`; NA for a partition without one.
.opal_engine_row_of_partition <- function(table, name, number, partition_sets, n_partition) {
  row <- rep(NA_integer_, n_partition)
  for (k in which(table[[name]] == number)) row[partition_sets[[table$partition_set[k]]]] <- k
  row
}

# The number of `table` under which every partition has the versions of `used`, by time.
.opal_engine_number_of <- function(used, table, name, partition_sets) {
  in_table <- do.call(paste, table[names(used)])
  numbers <- unique(table[[name]])
  known <- vapply(numbers, function(number) {
    row <- .opal_engine_row_of_partition(table, name, number, partition_sets, ncol(used[[1L]]))
    # A partition without a row has no version of anything.
    text <- replace(in_table[row], is.na(row), paste(rep(NA, length(used)), collapse = " "))
    paste(text, collapse = "\r")
  }, "")
  text <- .opal_engine_version_text(used)
  numbers[match(apply(text, 1L, paste, collapse = "\r"), known)]
}

# Parameters ---------------------------------------------------------------------------

# Rows of `parameters` that a table of the engine holds, not the parameter list.
.opal_engine_in_tables <- c("recruitment_bias_adjustment", "initial_bias_adjustment")

# The `parameters` rows of the model, in the order of the engine's vectors: `name`, the
# vector; `position` in it; `row` in cfg$parameters; `version_row` in `versions`, or NA;
# `estimate` with the dispersions of unused data held fixed. Rows of versions and
# indices that the model does not use are left out, and those of parameters that no engine has
# yet (.opal_engine_not_run() names them). Values stay in table units.
.opal_engine_parameter_rows <- function(cfg, versions) {
  pt <- cfg$parameters
  pt$estimate <- .opal_setup_effective_estimate(cfg, pt)
  pt$row <- seq_len(nrow(pt))
  pt$version_row <- match(.opal_key(pt$quantity, pt$version),
                          .opal_key(versions$quantity, versions$name))
  # A dispersion of data that the configuration does not have stays, fixed or not:
  # 0.2.0 has it too.
  versioned <- pt$quantity %in% .opal_form_quantities()
  pt <- pt[(!versioned | !is.na(pt$version_row)) &
             !(pt$parameter %in% .opal_engine_later_parameters(pt$parameter)) &
             (pt$quantity != "index_observation" | pt$target %in% cfg$data$indices$index), ,
           drop = FALSE]
  # The engine's name, else (a parameter that only a form declares) opal's.
  spec <- match(pt$parameter, .opal_parameter_spec$parameter)
  name <- .opal_vector_name(.opal_parameter_spec$engine[spec])
  name[is.na(name)] <- pt$parameter[is.na(name)]
  pt$name <- name
  pt <- pt[order(spec, pt$parameter, pt$version_row, pt$target, pt$group, pt$index,
                 method = "radix"), , drop = FALSE]
  pt$position <- stats::ave(seq_len(nrow(pt)), pt$name, FUN = seq_along)
  row.names(pt) <- NULL
  pt
}

# init, lower and upper of the rows on the estimation scale (R19).
.opal_engine_values <- function(cfg, rows) {
  dt <- .opal_setting(cfg, "dt")
  out <- list(init = rows$init, lower = rows$lower, upper = rows$upper)
  k <- which(rows$parameter == "selectivity")
  if (length(k)) {
    at <- .opal_sel_rows_to_engine(rows[k, , drop = FALSE],
                                   .opal_sel_context(cfg, rows[k, , drop = FALSE]))
    for (column in names(out)) out[[column]][k] <- at[[column]]
  }
  for (parameter in setdiff(rows$parameter, "selectivity")) {
    k <- which(rows$parameter == parameter)
    for (column in names(out)) {
      out[[column]][k] <- .opal_parameter_to_engine(out[[column]][k], parameter, dt)
    }
  }
  k <- rows$parameter %in% c("growth_ref_age_1", "growth_ref_age_2")
  out$init[k] <- .opal_whole_steps(out$init[k])
  out
}

# The parameter vectors with their map, bounds, random effects and phases; the fixed
# inputs that 0.2.0 holds as data (`constants`); and where the values of each version
# are (`version_values`). `bounds` has every element, also random effects, which the
# optimiser's bounds leave out.
.opal_engine_parameters <- function(cfg, versions,
                                    rows = .opal_engine_parameter_rows(cfg, versions)) {
  rows <- rows[!(rows$parameter %in% .opal_engine_in_tables), , drop = FALSE]
  values <- .opal_engine_values(cfg, rows)
  source <- .opal_parameter_spec$source[match(rows$parameter, .opal_parameter_spec$parameter)]
  constant <- source %in% "data"
  names_of <- function(k) unique(rows$name[k])
  at <- split(seq_len(nrow(rows)), factor(rows$name, unique(rows$name)))
  parameters <- lapply(at[names_of(!constant)], function(k) values$init[k])
  constants <- lapply(at[names_of(constant)], function(k) values$init[k])

  map <- list()
  random <- character()
  for (name in names(parameters)) {
    r <- rows[at[[name]], c("parameter", "estimate", "share", "random", "row")]
    map[[name]] <- .opal_parameter_map(r$estimate, r$share, r$row)
    if (.opal_parameter_random(r$estimate, r$random, r$parameter[1])) random <- c(random, name)
  }

  k <- which(!constant)
  bounds <- .opal_data_frame(list(parameter = rows$name[k], position = rows$position[k],
                                  lower = values$lower[k], upper = values$upper[k]), length(k))
  k <- which(!is.na(rows$version_row))
  k <- k[order(rows$version_row[k])]
  version_values <- .opal_data_frame(list(
    version = rows$version_row[k], index = as.integer(rows$index[k]), parameter = rows$name[k],
    position = rows$position[k]), length(k))
  list(version_values = version_values, parameters = parameters, constants = constants,
       map = map, bounds = bounds, random = random,
       phases = .opal_engine_phases(cfg, rows[!constant, , drop = FALSE], map))
}

# The phases, in the two forms opal_fit() takes: the `phases` table as a list per phase
# of what is free (NA where the map fixes it); else the phase of each element, for the
# parameters with a phase after the first. NULL when no estimated element has one.
.opal_engine_phases <- function(cfg, rows, map) {
  at <- split(seq_len(nrow(rows)), factor(rows$name, unique(rows$name)))
  ph <- cfg$phases
  if (nrow(ph)) {
    key <- function(x) {
      .opal_key(x$quantity, x$parameter, x$version, x$target, x$group, x$index)
    }
    row_key <- key(rows)
    return(lapply(sort(unique(ph$phase)), function(phase) {
      p <- ph[ph$phase == phase, , drop = FALSE]
      free <- p$free[match(row_key, key(p))]
      out <- lapply(at[unique(rows$name[rows$parameter %in% p$parameter])], function(k) {
        is.na(free[k]) | free[k]
      })
      for (name in intersect(names(out), names(map))) out[[name]][is.na(map[[name]])] <- NA
      out
    }))
  }
  phase <- rows$phase
  phase[is.na(phase)] <- 1L
  phase[!rows$estimate] <- NA_integer_
  late <- unique(rows$name[phase %in% setdiff(phase, c(NA, 1L))])
  if (!length(late)) return(NULL)
  lapply(at[late], function(k) phase[k])
}

# What depends on the map, the random set or the way of estimating (R9): made again by
# this function when one of them changes. `sampled`: for MCMC (R35).
.opal_engine_map_constants <- function(inputs, cfg, map = inputs$map, random = inputs$random,
                                       sampled = FALSE,
                                       rows = .opal_engine_parameter_rows(cfg, inputs$versions)) {
  settlement <- .opal_engine_settlement(cfg, inputs)
  out <- list(priors = .opal_engine_priors(cfg, rows, map),
              initial_ages = .opal_engine_initial_ages(rows, map$init_rdev_a),
              settlement = settlement,
              deviation_map = .opal_engine_deviation_map(cfg, settlement, rows, map),
              deviation_terms = .opal_engine_deviation_terms(cfg, rows, map))
  b <- .opal_deviation_bias_values(cfg, c(out, inputs["options"]), rows, map, random, sampled)
  .opal_with_bias(cfg, out, rows, b)
}

# One row per element with a prior, on the estimation scale; under the default preset one
# per estimated value, so that the prior of a shared value counts once (R57). `use` is
# FALSE for an element that the map fixes when only the priors of estimated ones count.
.opal_engine_priors <- function(cfg, rows, map) {
  dt <- .opal_setting(cfg, "dt")
  source <- .opal_parameter_spec$source[match(rows$parameter, .opal_parameter_spec$parameter)]
  rows <- rows[!(source %in% "data"), , drop = FALSE]
  shared <- if (.opal_setting(cfg, "preset") != "legacy") rows[rows$estimate & !is.na(rows$share), ]
  rows <- rows[rows$prior != "none", , drop = FALSE]
  type <- rows$prior
  par1 <- par2 <- rep(NA_real_, nrow(rows))
  k <- which(rows$parameter == "selectivity")
  if (length(k)) {
    r <- rows[k, , drop = FALSE]
    at <- .opal_sel_priors_to_engine(r, .opal_sel_context(cfg, r))
    type[k] <- "normal"
    par1[k] <- at$par1
    par2[k] <- at$par2
  }
  id <- .opal_key(rows$parameter, rows$prior)
  for (i in setdiff(which(!duplicated(id)), k)) {
    j <- which(id == id[i])
    at <- .opal_prior_to_engine(rows$prior[i], rows$prior_par1[j], rows$prior_par2[j],
                                rows$parameter[i], dt)
    type[j] <- at$type
    par1[j] <- at$par1
    par2[j] <- at$par2
  }
  fixed <- vapply(seq_len(nrow(rows)), function(i) {
    m <- map[[rows$name[i]]]
    !is.null(m) && is.na(m[rows$position[i]])
  }, logical(1))
  mapped_only <- isTRUE(.opal_setting(cfg, "prior_mapped_only"))
  priors <- .opal_data_frame(list(parameter = rows$name, position = rows$position,
                                  distribution = type, par1 = par1, par2 = par2,
                                  lambda = rows$prior_lambda, use = !(mapped_only & fixed)),
                             nrow(rows))
  if (is.null(shared)) priors else .opal_priors_counted_once(priors, shared)
}

# The priors of the rows `k` of `shared` as text, in the units of the configuration where
# `shared` has them: the user may not have written them.
.opal_prior_text <- function(shared, priors, at, k) {
  own <- !is.null(shared$prior)
  p <- if (own) shared[k, ] else priors[at[k], ]
  form <- if (own) p$prior else p$distribution
  par <- if (own) p[c("prior_par1", "prior_par2")] else p[c("par1", "par2")]
  lambda <- if (own) p$prior_lambda else p$lambda
  number <- function(x) vapply(x, format, "", digits = 6)
  none <- is.na(form) | form == "none"
  weight <- if (length(unique(lambda[!none])) > 1L) paste(" with weight", number(lambda)) else ""
  text <- paste0(form, "(", number(par[[1L]]), ", ", number(par[[2L]]), ")", weight)
  ifelse(none, "no prior", text)
}

# `priors` without the rows of the further elements of a value that several share. `shared`
# has the parameter rows with a `share` label, also those without a prior: all of a label
# must have the same prior, on the scale it is evaluated on.
.opal_priors_counted_once <- function(priors, shared) {
  at <- match(.opal_key(shared$name, shared$position), .opal_key(priors$parameter, priors$position))
  label <- .opal_key(shared$name, shared$share)
  same <- function(x) all(is.na(x)) || (!anyNA(x) && diff(range(x)) <= 1e-9 * max(1, abs(x)))
  further <- integer()
  for (k in split(seq_along(at), factor(label, unique(label)))) {
    p <- priors[at[k], , drop = FALSE]
    equal <- length(unique(p$distribution)) == 1L && same(p$par1) && same(p$par2) && same(p$lambda)
    if (!equal) {
      value <- .opal_prior_text(shared, priors, at, k)
      # opal_setup() goes on with every prior, as the 0.2.0 engine counts them (until #309).
      counted <- withRestarts(.opal_abort("setup_share_conflict", sprintf(paste(
        "The rows sharing '%s' are one estimated parameter, but their priors differ: %s. Give",
        "them the same prior (prior, prior_par1, prior_par2 and prior_lambda)."),
        shared$share[k[1L]], .opal_enumerate(paste0(vapply(k, function(i) {
          .opal_setup_row_label(shared, i)
        }, ""), " has ", value)))), opal_every_prior = function() FALSE)
      if (!counted) next
    }
    further <- c(further, at[k][-1L])
  }
  out <- priors[!(seq_len(nrow(priors)) %in% further), , drop = FALSE]
  row.names(out) <- NULL
  out
}

# Initial state ------------------------------------------------------------------------

# `inputs` with `initial_removals`, the fleets with an initial F: its position in the
# `log_init_F_f` of `source` ("parameters" or "constants"), and the selectivity of step 1
# that it acts with (R23). A fleet without an `initial_f` row removes nothing under the
# default preset. Under the legacy preset it has the 1e-8 of 0.2.0, a constant.
.opal_engine_initial_removals <- function(cfg, inputs, rows) {
  rows <- rows[rows$parameter == "initial_f", , drop = FALSE]
  without <- character()
  if (identical(.opal_setting(cfg, "preset"), "legacy")) {
    without <- sort(setdiff(cfg$data$fleets$fleet, rows$target), method = "radix")
    if (length(without)) inputs$constants$log_init_F_f <- rep(log(1e-8), length(without))
  }
  fleet <- c(rows$target, without)
  inputs$initial_removals <- .opal_data_frame(list(
    fleet = fleet, initial_f = c(rows$position, seq_along(without)),
    source = rep(c("parameters", "constants"), c(nrow(rows), length(without))),
    selectivity = .opal_engine_selectivity_at(inputs, fleet, rep(1L, length(fleet)))),
    length(fleet))
  inputs
}

# The initial deviation of each age class (the first element of those that share a value, as in
# R/engine-deviations.R); .opal_with_bias() adds its bias adjustment. No rows without initial
# deviations.
.opal_engine_initial_ages <- function(rows, map) {
  deviation <- rows[rows$parameter == "initial_deviation", , drop = FALSE]
  .opal_data_frame(list(age_class = as.integer(deviation$index),
                        deviation = .opal_deviation_element(map, nrow(deviation)),
                        bias_adjustment = numeric(nrow(deviation))), nrow(deviation))
}

# Checks at the start values -----------------------------------------------------------

# The age of growth, in steps, of the K multiplier with this `index`, which is the number of the
# age class. `first` is the age of the first class for growth (.opal_first_growth_age()): the
# multipliers belong to the growth curve, in an import too. The adapter uses it as well.
.opal_k_multiplier_ages <- function(index, first) {
  .opal_whole_steps(index + first - 1)
}

# Mean length and SD at age of one row of `biology` at the start values, for
# opal_setup()'s checks.
.opal_engine_growth_at_start <- function(inputs, row = 1L) {
  g <- .opal_engine_growth_at_age(inputs$biology[row, ], inputs$parameters, inputs)
  list(mean = g$length, sd = g$sd)
}

# The part of the unfished spawning output that the youngest age class would have, which
# the form "from_second" leaves out (R23); 0 under the form "all". An error when no other
# class has any: B0 is then out of reach at any recruitment; and under both forms when no
# class has any at all.
.opal_engine_youngest_spawning <- function(inputs) {
  all_classes <- inputs$options$spawning_classes == "all"
  inputs$options$spawning_classes <- "all"
  curves <- .opal_engine_curves(inputs$parameters, inputs)
  first <- .opal_engine_first_biology(inputs$events)
  biology <- curves$biology[[first]]
  unfished <- .opal_survivorship(exp(-biology$natural_mortality), .opal_first_entry(inputs))
  output <- unfished * biology$spawning_potential
  # The spawning potential, where it is given, takes the place of its three factors.
  given <- !anyNA(inputs$biology$spawning_potential[inputs$biology$biology %in% first])
  if (!(sum(output) > 0)) {
    .opal_abort("setup_parameter_value", paste(
      "Spawning output is zero at every age at the starting values, so B0 cannot be reached.",
      if (given) "Give the spawning potential at age (`spawning_potential`) a value above 0." else
        paste("Maturity, fecundity and the sex ratio at age are multiplied: give them values above",
              "0 at an age in common.")))
  }
  if (all_classes) return(0)
  others <- sum(output[-1L, ])
  if (!(others > 1e-12 * sum(output))) {
    .opal_abort("setup_spawning_youngest_only", paste(
      "No age class but the youngest has spawning output, and fish do not spawn in the step",
      "in which they recruit, so the stock cannot replace itself. Check",
      if (given) "the spawning potential" else "maturity and fecundity",
      "at age, or use shorter time steps (`dt`)."))
  }
  sum(output[1L, ]) / sum(output)
}

# Said by opal_setup() for a model of this engine; in that of 0.2.0 the youngest class counts.
.opal_engine_spawning_message <- function(inputs) {
  share <- .opal_engine_youngest_spawning(inputs)
  if (share > 0.001) {
    .opal_inform("setup_spawning_youngest", sprintf(paste(
      "Fish do not spawn in the step in which they recruit: the youngest age class, %s%% of",
      "the unfished spawning output at the starting values, is left out of B0 and of spawning",
      "output. Shorter time steps (`dt`) leave out less."),
      if (share >= 0.995) "over 99" else format(signif(100 * share, 2))))
  }
  invisible(share)
}
