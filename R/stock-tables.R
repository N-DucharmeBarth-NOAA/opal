# Tables of the stock: get_ssb(), get_numbers(), get_catch(), get_f(), get_recruitment() and
# get_selectivity() (#311) ------------------------------------------------------------------
#
# dev/ENGINE-SPEC.md section 10.1, R44 and R61. Each function has a builder that makes its table
# from one numeric pass: `f(pass, parameters, inputs, cfg)`, with rows that do not depend on the
# values, so that for draws the rows are made once and the values for each draw. The columns
# are `year`, `step`, `t`, the partition columns, those of the table, `value` and, for draws,
# `draw`.

#' Tables of the stock: biomass, numbers, catch, fishing mortality, recruitment, selectivity
#'
#' The state of the stock and its fisheries as long tables in calendar time, for a model of the
#' new engine: at the fit or, for an object that is not fitted, at its starting values, or for
#' each draw of [opal_mcmc()].
#'
#' `by = "step"` gives the values of each model step. `by = "year"` gives one value a model
#' year, by a rule that fits the quantity:
#'
#' * spawning output and numbers: the value at the start of the year, not a mean;
#' * catch and recruitment: the sum. A year at the end of the model of which only a part of the
#'   recruits is known is left out of `get_recruitment()`;
#' * fishing mortality: the mean of its annual rate over the steps of the year. A harvest rate has
#'   no annual form and is left out.
#'
#' Ages are in years. In a model with several steps a year the annual tables group the age classes
#' of a year: numbers and catch are added, and fishing mortality is the mean of the classes,
#' each with the same weight.
#'
#' The state of the stock has one time more than there are steps: the end of the last step is the
#' start of the one after it. What moves during a step (catch, fishing mortality) has the time at which
#' the step begins. Only a `"harvest_rate"` has the time of its removal, of which a step can have several.
#'
#' **Fishing mortality.** Each removal takes a fraction of the fish of an age, its
#' `"harvest_rate"`, after the limit on catch that cannot be taken. With H the rate of all fleets
#' together the `"fishing_mortality"` is `-log(1 - H)`, divided among the fleets in proportion to
#' their rates, added over the removals of a step and divided by the length of the step in
#' years. Averages over ages are not calculated.
#'
#' `get_recruitment()` and `get_selectivity()` were other functions before opal 0.3.0: steps of the
#' calculation of the engine of 0.2.0, which users did not need to call.
#'
#' **Selectivity** is as the model uses it, without scaling it to a largest value of 1. A model
#' with selectivity at length has the curve at length and the one at age that follows from it. A
#' curve that holds for several steps is given once, at the first of them.
#'
#' @param x A fitted [opal_obj()] of the new engine, made with
#'   `opal_obj(opal_setup(cfg, engine = "event_walk"))`.
#' @param by `"step"` or `"year"`.
#' @param source `"fit"`, or `"mcmc"` for the draws of [opal_mcmc()].
#' @param draws For `source = "mcmc"`: the retained draws to use, in iteration-within-chain
#'   order; by default all. Tables by age have many rows for each draw.
#' @param by_age Whether to give the catch in numbers at each age too.
#' @return A data frame with the columns `year` (model year), `step`, `t` (calendar time of the
#'   value), `partition`, `sex`, `area` and `morph` (which part of the stock; `"all"` and `NA` in a
#'   model that is not split and for a sum), those of the table, `value`, and `draw` for draws:
#'
#'   * `get_ssb()`: `pool` and `quantity`, a name of the table `outputs`
#'     (`"spawning_biomass"`, `"dynamic_unfished_spawning_biomass"`, `"static_depletion"`,
#'     `"dynamic_depletion"`), and `units`. [opal_derived()] has the standard errors of these;
#'   * `get_numbers()`: `age`, and `units`, the count unit of the model;
#'   * `get_catch()`: `fleet`, `age` (`NA` for all ages together) and `units`. The catch that the
#'     model takes, in the model's unit of weight or of numbers, as the data give weight or numbers. A
#'     step without catch of a fleet has no row, so a mean over the rows is one of the steps with catch;
#'   * `get_f()`: `fleet` (`NA` for all together), `age` and `quantity`. Fleets are in the order of the data;
#'     one without any catch in the model has no row, as in `get_catch()`;
#'   * `get_recruitment()`: `pool`, `spawning_step` (the step in which their parents spawned; `NA` for the
#'     youngest fish of the initial state, where none enter, and for those of several spawnings together)
#'     and `units`. Recruits have the time at which they enter the population;
#'   * `get_selectivity()`: `fleet`, and `age` or `length` (the middle of the bin), the other
#'     being `NA`.
#' @seealso [get_composition_fit()] and [get_index_fit()] for the fit to the data, which comes first;
#'   [opal_report()]
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' \donttest{
#' x <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5)
#' tail(subset(get_ssb(x), quantity == "static_depletion"))
#' tail(get_recruitment(x))
#' subset(get_f(x, by = "year"), is.na(fleet) & year == 2023 & quantity == "fishing_mortality")
#' }
#' @name stock_tables
NULL

#' @rdname stock_tables
#' @export
get_ssb <- function(x, by = c("step", "year"), source = "fit", draws = NULL) {
  .opal_stock_table(x, "get_ssb", .opal_table_ssb, match.arg(by), source, draws)
}

#' @rdname stock_tables
#' @export
get_numbers <- function(x, by = c("step", "year"), source = "fit", draws = NULL) {
  .opal_stock_table(x, "get_numbers", .opal_table_numbers, match.arg(by), source, draws)
}

#' @rdname stock_tables
#' @export
get_catch <- function(x, by = c("step", "year"), source = "fit", draws = NULL, by_age = FALSE) {
  if (!isTRUE(by_age) && !isFALSE(by_age)) stop("`by_age` must be TRUE or FALSE.", call. = FALSE)
  .opal_stock_table(x, "get_catch", if (by_age) .opal_table_catch_at_age else .opal_table_catch,
                    match.arg(by), source, draws, history = by_age)
}

#' @rdname stock_tables
#' @export
get_f <- function(x, by = c("step", "year"), source = "fit", draws = NULL) {
  .opal_stock_table(x, "get_f", .opal_table_f, match.arg(by), source, draws)
}

#' @rdname stock_tables
#' @export
get_recruitment <- function(x, by = c("step", "year"), source = "fit", draws = NULL) {
  .opal_stock_table(x, "get_recruitment", .opal_table_recruitment, match.arg(by), source, draws)
}

#' @rdname stock_tables
#' @export
get_selectivity <- function(x, source = "fit", draws = NULL) {
  .opal_stock_table(x, "get_selectivity", .opal_table_selectivity, "step", source, draws)
}

# The table that `build` makes, at the fit or for draws. `history`: whether it reads the catch at
# age, which the taped walk of the draws leaves out.
.opal_stock_table <- function(x, fn, build, by, source, draws, history = FALSE) {
  .opal_check_new_object(x, fn)
  if (!is.character(source) || length(source) != 1L || !source %in% c("fit", "mcmc")) {
    .opal_abort("table_source", paste0(
      fn, "(): `source` must be \"fit\" or \"mcmc\". Projections are not there yet on the new engine."))
  }
  cfg <- x[["config"]]
  if (source == "fit") {
    if (!is.null(draws)) {
      .opal_abort("table_source", paste0(fn, "(): `draws` needs `source = \"mcmc\"`."))
    }
    opal_rtmb(x)
    parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
    return(build(.opal_object_pass(x), parameters, .opal_object_inputs(x), cfg, by))
  }
  context <- .opal_posterior_context(x, draws)
  parameters <- .opal_draw_parameters(x)
  inputs <- context$inputs
  one <- function(i) {
    p <- context$values[i, ]
    pass <- if (history) .opal_engine(parameters(p), inputs, keep_history = TRUE) else
      context$walk(p)
    build(pass, parameters(p), inputs, cfg, by)
  }
  first <- one(1L)
  values <- c(list(first$value), lapply(seq_len(nrow(context$values))[-1L], function(i) {
    one(i)$value
  }))
  out <- first[rep(seq_len(nrow(first)), length(values)), , drop = FALSE]
  out$value <- unlist(values)
  out$draw <- rep(context$ids$draw, each = nrow(first))
  row.names(out) <- NULL
  out
}

# Parts that the tables share ---------------------------------------------------------------

# Rows `p` of the table of partitions as columns, or a sum over all for NA.
.opal_partition_columns <- function(p, inputs) {
  of <- function(column) as.character(inputs$partitions[[column]])[p]
  list(partition = as.character(ifelse(is.na(p), "all", of("name"))), sex = of("sex"), area = of("area"),
       morph = of("morph"))
}

# The start of each step and the end of the last one: `year`, `step`, `t`.
.opal_state_times <- function(inputs) .opal_output_times(list(quantity = "numbers"), inputs)

# The first time of each year among `times`, where the value holds for the year.
.opal_year_starts <- function(times, inputs) {
  first <- inputs$steps$step_in_year[match(times$step, inputs$steps$step)]
  # The time after the last step is a start only when that step ended its year.
  after <- nrow(times)
  first[after] <- if (after > 1L && times$year[after] == times$year[after - 1L]) 2L else 1L
  which(first == 1L)
}

# The year of age of each age class (R44): the first classes of a year are one group, which
# is 1 in a model whose youngest fish are of an age above 0.
.opal_year_of_age <- function(inputs, cfg) {
  per_year <- round(1 / .opal_setting(cfg, "dt"))
  (seq_len(inputs$options$n_age) - 1) %/% per_year + as.numeric(inputs$options$first_age > 0)
}

# `x`, a data frame with `value`, with one row for each set of its other columns but `drop`:
# their sum, or their mean. Rows keep the order of their first.
.opal_collapse <- function(x, f = c("sum", "mean")) {
  f <- match.arg(f)
  key <- do.call(.opal_key, unname(as.list(x[setdiff(names(x), "value")])))
  group <- match(key, unique(key))
  total <- as.vector(rowsum(x$value, group, reorder = TRUE))
  if (f == "mean") total <- total / tabulate(group)
  x <- x[!duplicated(key), , drop = FALSE]
  x$value <- total
  row.names(x) <- NULL
  x
}

.opal_count_unit <- function(cfg) .opal_setting(cfg, "count_units")
.opal_weight_unit <- function(cfg) {
  .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), .opal_count_unit(cfg))
}
# Setup accepts one spawning pool until stage 7.
.opal_one_pool <- function(cfg) as.character(cfg$spawning$pool[1L])

# The tables ---------------------------------------------------------------------------------

.opal_table_ssb <- function(pass, parameters, inputs, cfg, by) {
  quantities <- .opal_structure_options$outputs[1:4]
  times <- .opal_state_times(inputs)
  keep <- if (by == "year") .opal_year_starts(times, inputs) else seq_len(nrow(times))
  one <- function(quantity) {
    row <- list(quantity = quantity, by_partition = FALSE)
    data.frame(times, .opal_partition_columns(rep(NA_integer_, nrow(times)), inputs),
               pool = .opal_one_pool(cfg), quantity = quantity,
               units = .opal_output_unit(row, cfg, inputs),
               value = .opal_output_numbers(row, pass, inputs))[keep, ]
  }
  out <- do.call(rbind, lapply(quantities, one))
  row.names(out) <- NULL
  out
}

.opal_table_numbers <- function(pass, parameters, inputs, cfg, by) {
  times <- .opal_state_times(inputs)
  d <- dim(pass$numbers)
  a <- rep(seq_len(d[1L]), d[2L] * d[3L])
  p <- rep(rep(seq_len(d[2L]), each = d[1L]), d[3L])
  s <- rep(seq_len(d[3L]), each = d[1L] * d[2L])
  out <- data.frame(times[s, ], .opal_partition_columns(p, inputs),
                    age = .opal_output_ages(cfg, inputs$options)[a], units = .opal_count_unit(cfg),
                    value = as.vector(pass$numbers))
  row.names(out) <- NULL
  if (by == "step") return(out)
  out$age <- .opal_year_of_age(inputs, cfg)[a]
  .opal_collapse(out[s %in% .opal_year_starts(times, inputs), ])
}

# When the removal of each row of `inputs$removals` is: `year`, `step`, `t`.
.opal_removal_times <- function(inputs) {
  e <- match(inputs$removals$event, inputs$events$event)
  k <- match(inputs$events$step[e], inputs$steps$step)
  data.frame(year = inputs$steps$year[k], step = inputs$steps$step[k],
             t = inputs$steps$t_start[k] + inputs$events$fraction[e] * inputs$steps$dt[k])
}

# A flow: what moves in a step, or in a year, added, at the time at which that begins.
.opal_collapse_flow <- function(x, inputs, by) {
  k <- if (by == "year") match(x$year, inputs$steps$year) else match(x$step, inputs$steps$step)
  x$step <- inputs$steps$step[k]
  x$t <- inputs$steps$t_start[k]
  .opal_collapse(x)
}

.opal_table_catch <- function(pass, parameters, inputs, cfg, by) {
  r <- inputs$removals
  n <- nrow(r)
  out <- .opal_data_frame(c(
    .opal_removal_times(inputs), .opal_partition_columns(rep(NA_integer_, n), inputs),
    list(fleet = r$fleet, age = rep(NA_real_, n),
         units = c(.opal_count_unit(cfg), .opal_weight_unit(cfg))[r$in_weight + 1L],
         value = pass$catch)), n)
  .opal_collapse_flow(out, inputs, by)
}

# The total, and the numbers at age by partition.
.opal_table_catch_at_age <- function(pass, parameters, inputs, cfg, by) {
  r <- inputs$removals
  A <- inputs$options$n_age
  P <- nrow(inputs$partitions)
  i <- rep(seq_len(nrow(r)), each = A * P)
  a <- rep(seq_len(A), P * nrow(r))
  age <- if (by == "year") .opal_year_of_age(inputs, cfg) else .opal_output_ages(cfg, inputs$options)
  at_age <- .opal_data_frame(c(
    lapply(.opal_removal_times(inputs), `[`, i),
    .opal_partition_columns(rep(rep(seq_len(P), each = A), nrow(r)), inputs),
    list(fleet = r$fleet[i], age = age[a], units = rep(.opal_count_unit(cfg), length(i)),
         value = as.numeric(unlist(pass$catch_at_age)))), length(i))
  rbind(.opal_table_catch(pass, parameters, inputs, cfg, by),
        .opal_collapse_flow(at_age, inputs, by))
}

# For each removal event the harvest rate at age [age, partition, fleet] of its rows.
.opal_rates_at_age <- function(pass, inputs, rows) {
  b <- inputs$events$biology[match(inputs$removals$event[rows[1L]], inputs$events$event)]
  curves <- pass$selectivity[[b]][inputs$removals$selectivity[rows]]
  vapply(seq_along(rows), function(j) pass$harvest_rate[rows[j]] * as.matrix(curves[[j]]),
         matrix(0, inputs$options$n_age, nrow(inputs$partitions)))
}

.opal_table_f <- function(pass, parameters, inputs, cfg, by) {
  r <- inputs$removals
  A <- inputs$options$n_age
  P <- nrow(inputs$partitions)
  # All fleets together first.
  fleets <- c(NA_character_, intersect(as.character(cfg$data$fleets$fleet), r$fleet))
  n_step <- nrow(inputs$steps)
  # Fishing mortality [age, partition, fleet, step], 0 where nothing is taken.
  F <- array(0, c(A, P, length(fleets), n_step))
  age <- .opal_output_ages(cfg, inputs$options)
  times <- .opal_removal_times(inputs)
  rate_table <- function(when, value, fleet, quantity) {
    n <- length(value)
    .opal_data_frame(c(
      lapply(when, rep, each = n / nrow(when)),
      .opal_partition_columns(rep_len(rep(seq_len(P), each = A), n), inputs),
      list(fleet = rep_len(rep(fleet, each = A * P), n), age = rep_len(age, n),
           quantity = rep(quantity, n), value = as.vector(value))), n)
  }
  rates <- list()
  for (rows in split(seq_len(nrow(r)), r$event)) {
    H <- .opal_rates_at_age(pass, inputs, rows)
    dim(H) <- c(A, P, length(rows))
    total <- rowSums(H, dims = 2L)
    s <- match(times$step[rows[1L]], inputs$steps$step)
    f <- match(r$fleet[rows], fleets)
    # The limit of -log(1 - H) / H at 0 is 1.
    share <- ifelse(total > 0, -log1p(-total) / total, 1)
    F[, , 1L, s] <- F[, , 1L, s] + share * total / inputs$steps$dt[s]
    for (j in seq_along(rows)) {
      F[, , f[j], s] <- F[, , f[j], s] + share * H[, , j] / inputs$steps$dt[s]
    }
    if (by == "step") rates[[length(rates) + 1L]] <- rate_table(
      times[rows[1L], ], c(total, H), fleets[c(1L, f)], "harvest_rate")
  }
  steps <- data.frame(year = inputs$steps$year, step = inputs$steps$step, t = inputs$steps$t_start)
  out <- rate_table(steps, F, fleets, "fishing_mortality")
  if (by == "step") return(do.call(rbind, c(rates, list(out))))
  k <- match(out$year, inputs$steps$year)
  out$step <- inputs$steps$step[k]
  out$t <- inputs$steps$t_start[k]
  out$age <- rep_len(.opal_year_of_age(inputs, cfg), nrow(out))
  .opal_collapse(out, "mean")
}

.opal_table_recruitment <- function(pass, parameters, inputs, cfg, by) {
  times <- .opal_state_times(inputs)
  n <- nrow(times)
  value <- vapply(.opal_output_recruits(pass, inputs), sum, 1)
  # Each settlement: its place among `times`, the one after its step, and the step of the spawning.
  settled <- inputs$events$step[match(inputs$settlement$event, inputs$events$event)]
  at <- match(settled, inputs$steps$step) + 1L
  spawned <- inputs$settlement$step
  if (by == "year") {
    # A year of which some recruits enter after the model is left out.
    of <- match(times$year, times$year)
    whole <- tabulate(of, n) == round(1 / .opal_setting(cfg, "dt"))
    first <- which(whole)
    value <- as.vector(rowsum(value, of))[match(first, sort(unique(of)))]
    at <- of[at]
    times <- times[first, , drop = FALSE]
    at <- match(at, first)
    n <- nrow(times)
  }
  # NA where recruits of no spawning, or of several ones, enter.
  spawning_step <- vapply(seq_len(n), function(k) {
    from <- unique(spawned[at %in% k])
    if (length(from) == 1L) as.integer(from) else NA_integer_
  }, 1L)
  out <- data.frame(
    times, .opal_partition_columns(rep(NA_integer_, n), inputs), pool = rep(.opal_one_pool(cfg), n),
    spawning_step = spawning_step, units = rep(.opal_count_unit(cfg), n), value = value)
  row.names(out) <- NULL
  out
}

.opal_table_selectivity <- function(pass, parameters, inputs, cfg, by) {
  steps <- inputs$steps
  ages <- .opal_output_ages(cfg, inputs$options)
  biology <- .opal_engine_biology_at(inputs, steps$step)
  v <- inputs$version_index
  fleets <- unique(v$target[grepl("^selectivity_", v$quantity)])
  fleets <- intersect(as.character(cfg$data$fleets$fleet), fleets)
  P <- nrow(inputs$partitions)
  numbers <- lapply(stats::setNames(nm = fleets), function(fleet) {
    .opal_engine_selectivity_at(inputs, fleet, steps$step)
  })
  # The walk makes the curves that a catch or an observation uses. Those of a fleet without any, or of
  # another biology, are made here.
  curves <- pass$selectivity
  has <- function(b, s) length(curves) >= b && length(curves[[b]]) >= s && !is.null(curves[[b]][[s]])
  uses <- unique(data.frame(biology = rep(biology, length(fleets)),
                            selectivity = as.integer(unlist(numbers)), in_weight = rep(FALSE, length(biology) *
                                                                                        length(fleets))))
  if (!all(mapply(has, uses$biology, uses$selectivity))) {
    curves <- .opal_engine_curves(parameters, inputs, uses = uses)$selectivity
  }
  of_fleet <- function(fleet) {
    number <- numbers[[fleet]]
    table <- function(s, x, name, value) {
      n <- length(x) * P
      .opal_data_frame(c(
        lapply(list(year = steps$year[s], step = steps$step[s], t = steps$t_start[s]), rep, n),
        .opal_partition_columns(rep(seq_len(P), each = length(x)), inputs),
        list(fleet = rep(fleet, n), age = if (name == "age") rep(x, P) else rep(NA_real_, n),
             length = if (name == "length") rep(x, P) else rep(NA_real_, n),
             value = as.vector(value))), n)
    }
    # Where the curve at age, or that at length, changes.
    changes <- function(x) which(c(TRUE, x[-1L] != x[-length(x)]))
    at_length <- lapply(changes(number), function(s) {
      rows <- inputs$selectivity[inputs$selectivity$selectivity == number[s], , drop = FALSE]
      if (all(is.na(rows$at_length))) return(NULL)
      # 0 in a partition without a row, which the fleet does not fish; 1 in one without a curve.
      value <- matrix(0, nrow(inputs$length_bins), P)
      for (i in seq_len(nrow(rows))) {
        value[, inputs$partition_sets[[rows$partition_set[i]]]] <- if (is.na(rows$at_length[i])) 1 else
          .opal_engine_selectivity_curve(rows$at_length[i], parameters, inputs)
      }
      table(s, inputs$length_bins$mid, "length", value)
    })
    at_age <- lapply(changes(paste(number, biology)), function(s) {
      table(s, ages, "age", curves[[biology[s]]][[number[s]]])
    })
    do.call(rbind, c(at_length, at_age))
  }
  do.call(rbind, lapply(fleets, of_fleet))
}
