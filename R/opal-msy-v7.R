# opal_msy() of the new engine (#312) ----------------------------------------------------
#
# The equilibrium is that of R/engine-equilibrium.R. This file reads the period and the mix of fleets,
# says what they leave out, and makes the result.

.opal_msy_v7 <- function(x, fleet_weights, uncertainty, draws, u_max, grid_size, name, period,
                         biology_period) {
  .opal_refuse_point(x)
  validate_opal_obj(x)
  number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!number(u_max) || u_max <= 0 || u_max > 1) {
    .opal_abort("msy_argument", "opal_msy(): `u_max` must be one number above 0 and at most 1.")
  }
  if (!number(grid_size) || grid_size < 11 || grid_size != floor(grid_size)) {
    .opal_abort("msy_argument", "opal_msy(): `grid_size` must be a whole number of at least 11.")
  }
  cfg <- x[["config"]]
  if (uncertainty == "fit") {
    if (is.null(x$fit$opt)) {
      .opal_abort("msy_argument", "opal_msy(): the model has no fit. Run x <- opal_fit(x) first.")
    }
    if (!is.null(draws)) {
      .opal_abort("msy_argument", "opal_msy(): `draws` needs uncertainty = \"mcmc\".")
    }
    # Stops where the stored fit is not that of the object.
    opal_rtmb(x)
    inputs <- .opal_object_inputs(x)
    ids <- data.frame(iteration = NA_integer_, chain = NA_integer_, draw = 1L)
    source <- function(i) {
      list(parameters = .opal_fit_or(x$fit$parameters, x$parameters), pass = .opal_object_pass(x))
    }
  } else {
    context <- .opal_posterior_context(x, draws)
    inputs <- context$inputs
    ids <- context$ids
    parameters <- .opal_draw_parameters(x)
    source <- function(i) {
      list(parameters = parameters(context$values[i, ]), pass = context$walk(context$values[i, ]))
    }
  }
  if (!identical(inputs$options$catch_method, "harvest_rate")) {
    .opal_abort("msy_argument", "opal_msy(): only models with the catch taken in pulses have an MSY yet.")
  }
  fished <- .opal_period_steps(period, inputs$steps, "period")
  living <- if (is.null(biology_period)) fished else
    .opal_period_steps(biology_period, inputs$steps, "biology_period")
  weights <- .opal_msy_weights(fleet_weights, cfg, inputs, fished)
  .opal_inform_msy_period(inputs, fished, living, is.null(fleet_weights))

  one <- lapply(seq_len(nrow(ids)), function(i) {
    at <- source(i)
    .opal_msy_one(at$parameters, at$pass, inputs, fished, living, weights, u_max, grid_size)
  })
  table <- cbind(ids, do.call(rbind, lapply(one, `[[`, "row")))
  row.names(table) <- NULL
  fleets <- one[[1L]]$fleets
  for (column in c("harvest_rate", "share", "yield")) {
    values <- vapply(one, function(o) o$fleets[[column]], numeric(nrow(fleets)))
    fleets[[column]] <- apply(matrix(values, nrow(fleets)), 1L, stats::median)
  }
  known <- all(table$resolved) && all(is.finite(table$terminal_b_bmsy))
  steps <- function(step) inputs$steps[inputs$steps$step %in% step, c("step", "year", "step_in_year", "t_start")]
  mass <- .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), .opal_setting(cfg, "count_units"))
  result <- list(
    draws = table,
    probability_below_bmsy = if (known) mean(table$terminal_b_bmsy < 1) else NA_real_,
    fleets = fleets, fleet_weights = stats::setNames(fleets$share, fleets$fleet),
    period = steps(fished), biology_period = steps(living), uncertainty = uncertainty,
    validation = summary(x)$checks[[uncertainty]],
    units = sprintf("Yield: %s a year; spawning output: that of the model", mass))
  .opal_store_derived(x, name, result, uncertainty, list(
    fleet_weights = fleet_weights, period = period, biology_period = biology_period, draws = draws,
    u_max = u_max, grid_size = grid_size))
}

# MSY at `parameters`, of which `pass` is the numeric pass.
.opal_msy_one <- function(parameters, pass, inputs, fished, living, weights, u_max, grid_size) {
  setup <- .opal_equilibrium_setup(parameters, inputs, pass$harvest_rate, fished, living)
  r <- setup$removals
  # The mean harvest rate of a step, by fleet.
  of_fleet <- vapply(weights$fleet, function(f) sum(r$rate[r$fleet == f]), 1) / setup$n_step
  pattern <- r$rate
  if (!is.null(weights$weight)) {
    if (any(weights$weight > 0 & !(of_fleet > 0))) {
      stop("internal: a fleet with a weight has no harvest rate.", call. = FALSE)
    }
    k <- match(r$fleet, weights$fleet)
    pattern <- ifelse(weights$weight[k] > 0, r$rate * weights$weight[k] / of_fleet[k], 0)
  }
  if (!(sum(pattern) > 0)) {
    .opal_abort("msy_argument", "opal_msy(): no fleet has a harvest rate above 0 in `period`.")
  }
  top <- .opal_equilibrium_maximum(setup, pattern, u_max, grid_size)
  total <- sum(pattern) / setup$n_step
  # The last spawning of the model, and the same one in the year of the equilibrium.
  last <- length(pass$spawning_output)
  latest <- vapply(split(fished, inputs$steps$step_in_year[match(fished, inputs$steps$step)]), max, fished[1L])
  b_msy <- top$spawning[.opal_record_in_year(last, inputs, latest)]
  msy <- sum(top$yield)
  by_fleet <- function(v) vapply(weights$fleet, function(f) sum(v[r$fleet == f]), 1)
  list(
    row = data.frame(
      msy = msy, b_msy = b_msy, r_msy = sum(top$recruits), u_msy = top$factor * total,
      depletion_msy = b_msy / pass$B0,
      terminal_b_bmsy = if (b_msy > 0) pass$spawning_output[last] / b_msy else NA_real_,
      at_upper_bound = top$at_limit, resolved = msy > 0 && b_msy > 0 && !top$at_limit,
      f_multiplier = top$factor * total / sum(of_fleet)),
    fleets = .opal_data_frame(list(
      fleet = weights$fleet, harvest_rate = unname(of_fleet),
      share = unname(by_fleet(pattern)) / sum(pattern), yield = unname(by_fleet(top$yield))),
      length(weights$fleet)))
}

# The steps of `period`: model years where it has whole numbers, else the steps that start from the
# first time on and before the second.
.opal_period_steps <- function(period, steps, argument) {
  wrong <- function(...) .opal_abort("msy_period", paste0("opal_msy(): ", sprintf(...)))
  if (is.null(period)) return(steps$step[steps$year == max(steps$year)])
  stretches <- if (is.list(period)) period else list(period)
  found <- lapply(stretches, function(s) {
    whole <- is.numeric(s) && length(s) %in% 1:2 && all(is.finite(s)) && all(s == floor(s))
    times <- is.numeric(s) && length(s) == 2L && all(is.finite(s)) && !whole
    if (!whole && !times || is.unsorted(s)) {
      wrong(paste("`%s` must be a model year (2020), the first and last of several (c(2015, 2022)),",
                  "two times with decimals, the earlier one first (c(2015.5, 2018.25)), or a list of",
                  "these."), argument)
    }
    k <- if (whole) steps$year >= s[1L] & steps$year <= s[length(s)] else
      steps$t_start >= s[1L] - 1e-6 & steps$t_start < s[2L] - 1e-6
    outside <- if (whole) s[1L] < min(steps$year) || s[length(s)] > max(steps$year) else
      s[1L] < min(steps$t_start) - 1e-6 || s[2L] > max(steps$t_start + steps$dt) + 1e-6
    if (!any(k) || outside) {
      wrong("`%s` has %s, and the model runs from %s to %s.", argument,
            paste(format(s, trim = TRUE), collapse = " to "), min(steps$year), max(steps$year))
    }
    steps$step[k]
  })
  out <- sort(unique(unlist(found)))
  missing <- setdiff(steps$step_in_year, steps$step_in_year[steps$step %in% out])
  if (length(missing)) {
    wrong(paste("`%s` has no step of season %s of the model year. The equilibrium repeats a whole year,",
                "so every season needs at least one."), argument, .opal_enumerate(missing, 10L))
  }
  out
}

# The fleets with catch in the model and, if the user gave them, their `weight`.
.opal_msy_weights <- function(fleet_weights, cfg, inputs, fished) {
  known <- as.character(cfg$data$fleets$fleet)
  fleet <- known[known %in% inputs$removals$fleet]
  if (is.null(fleet_weights)) return(list(fleet = fleet))
  w <- fleet_weights
  given <- names(w)
  named <- !is.null(given)
  if (!is.numeric(w) || any(!is.finite(w)) || any(w < 0) || !(sum(w) > 0) ||
      (named && (anyDuplicated(given) || !all(given %in% fleet))) ||
      (!named && length(w) != length(fleet))) {
    .opal_abort("msy_weights", sprintf(paste(
      "opal_msy(): `fleet_weights` must be numbers of at least 0, not all 0, named by fleet or one for",
      "each fleet with catch: %s."), .opal_enumerate(fleet, 30L, quote = TRUE)))
  }
  weight <- if (named) ifelse(fleet %in% given, w[match(fleet, given)], 0) else as.numeric(w)
  e <- inputs$events$event[inputs$events$step %in% fished]
  r <- inputs$removals
  fishes <- fleet %in% r$fleet[r$event %in% e & r$catch > 0]
  if (any(weight > 0 & !fishes)) {
    .opal_abort("msy_weights", sprintf(paste(
      "opal_msy(): %s %s no catch in `period`, which says when in the year a fleet fishes and with what",
      "selectivity. Give a period with its catch, or no weight."),
      .opal_enumerate(fleet[weight > 0 & !fishes], 10L, quote = TRUE),
      if (sum(weight > 0 & !fishes) == 1L) "has" else "have"))
  }
  list(fleet = fleet, weight = unname(weight) / sum(weight))
}

# What the user should know of the period: fleets that have no part in the mix, and what changes in it.
.opal_inform_msy_period <- function(inputs, fished, living, own_mix) {
  e <- inputs$events
  r <- inputs$removals
  r$step <- e$step[match(r$event, e$event)]
  inside <- r[r$step %in% fished, , drop = FALSE]
  without <- setdiff(r$fleet[r$catch > 0], inside$fleet[inside$catch > 0])
  if (own_mix && length(without)) {
    .opal_inform("msy_no_catch", sprintf(
      "opal_msy(): %s %s no catch in `period`, so MSY is calculated without %s.",
      .opal_enumerate(without, 10L, quote = TRUE), if (length(without) == 1L) "has" else "have",
      if (length(without) == 1L) "it" else "them"))
  }
  season <- inputs$steps$step_in_year[match(inside$step, inputs$steps$step)]
  curves <- unique(data.frame(fleet = inside$fleet, season = season, selectivity = inside$selectivity))
  changing <- unique(curves$fleet[duplicated(curves[c("fleet", "season")])])
  alive <- e[e$kind == "survival" & e$step %in% living, , drop = FALSE]
  biology <- unique(data.frame(season = inputs$steps$step_in_year[match(alive$step, inputs$steps$step)],
                               biology = alive$biology))
  changes <- c(
    if (length(changing)) paste("the selectivity of", .opal_enumerate(changing, 10L, quote = TRUE)),
    if (anyDuplicated(biology$season)) "the biology")
  if (length(changes)) {
    .opal_inform("msy_changes", sprintf(
      "opal_msy(): %s %s within the chosen period. MSY uses the average.",
      paste(changes, collapse = " and "),
      if (length(changes) > 1L) "change" else "changes"))
  }
}
