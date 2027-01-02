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
  e <- inputs$events$event[inputs$events$step %in% fished]
  if (!any(inputs$removals$catch[inputs$removals$event %in% e] > 0)) {
    .opal_abort("msy_argument", sprintf(
      "opal_msy(): no fleet has catch in `period` (%s). Give one in which the stock was fished.",
      .opal_period_text(inputs$steps[inputs$steps$step %in% fished, ])))
  }
  first <- source(1L)
  # A fleet with the weight 0 has no part, whatever its catch.
  part <- if (is.null(fleet_weights)) weights$fleet else weights$fleet[weights$weight > 0]
  named <- .opal_inform_msy_incomplete(inputs, first$pass$harvest_rate, fished, is.null(fleet_weights), part)
  .opal_inform_msy_period(inputs, fished, living, is.null(fleet_weights), named, part)

  one <- lapply(seq_len(nrow(ids)), function(i) {
    at <- if (i == 1L) first else source(i)
    .opal_msy_one(at$parameters, at$pass, inputs, fished, living, weights, u_max, grid_size,
                  draw = uncertainty == "mcmc")
  })
  table <- cbind(ids, do.call(rbind, lapply(one, `[[`, "row")))
  row.names(table) <- NULL
  fleets <- one[[1L]]$fleets
  for (column in setdiff(names(fleets), "fleet")) {
    values <- vapply(one, function(o) o$fleets[[column]], numeric(nrow(fleets)))
    fleets[[column]] <- apply(matrix(values, nrow(fleets)), 1L, stats::median, na.rm = TRUE)
  }
  known <- all(table$resolved) && all(is.finite(table$terminal_b_bmsy))
  steps <- function(step) inputs$steps[inputs$steps$step %in% step, c("step", "year", "step_in_year", "t_start")]
  mass <- .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), .opal_setting(cfg, "count_units"))
  result <- list(
    draws = table,
    probability_below_bmsy = if (known) mean(table$terminal_b_bmsy < 1) else NA_real_,
    fleets = fleets, fleet_weights = stats::setNames(fleets$share, fleets$fleet),
    weights_given = !is.null(fleet_weights), u_max = u_max,
    period = steps(fished), biology_period = steps(living), uncertainty = uncertainty,
    validation = summary(x)$checks[[uncertainty]],
    units = sprintf("Yield: %s per year; spawning output: that of the model", mass),
    yield_unit = paste(mass, "per year"))
  class(result) <- c("opal_msy_result", "list")
  .opal_store_derived(x, name, result, uncertainty, list(
    fleet_weights = fleet_weights, period = period, biology_period = biology_period, draws = draws,
    u_max = u_max, grid_size = grid_size))
}

# The steps of a period as text: "2019 to 2023" where they are whole years, else
# "2015 step 3 to 2018 step 2"; several stretches with commas.
.opal_period_text <- function(steps) {
  per_year <- length(unique(steps$step_in_year))
  steps <- steps[order(steps$step), , drop = FALSE]
  stretch <- cumsum(c(TRUE, diff(steps$step) != 1L))
  whole <- all(table(steps$year) == per_year)
  paste(vapply(split(seq_len(nrow(steps)), stretch), function(k) {
    ends <- unique(range(k))
    name <- if (whole) unique(steps$year[ends]) else
      sprintf("%d step %d", steps$year[ends], steps$step_in_year[ends])
    paste(name, collapse = " to ")
  }, ""), collapse = ", ")
}

#' @export
print.opal_msy_result <- function(x, ...) {
  d <- x$draws
  shown <- function(v) format(signif(v, 4), big.mark = ",")
  value <- function(name) {
    # Draws without an MSY have no harvest rate at it; how many there are is said below.
    v <- d[[name]][!is.na(d[[name]])]
    if (!length(v)) return("NA")
    if (length(v) == 1L) return(shown(v))
    q <- shown(stats::quantile(v, c(0.5, 0.025, 0.975), names = FALSE))
    sprintf("%s (%s to %s)", q[1L], q[2L], q[3L])
  }
  cat("MSY", if (nrow(d) > 1L) sprintf(" (median and 95%% interval of %d draws)", nrow(d)), "\n", sep = "")
  cat("Period:", .opal_period_text(x$period), "\n")
  if (!identical(x$period$step, x$biology_period$step)) {
    cat("Period of the biology:", .opal_period_text(x$biology_period), "\n")
  }
  cat("MSY:", value("msy"), x$yield_unit, "\n")
  cat("Spawning output at MSY:", value("b_msy"), "| of the unfished one:", value("depletion_msy"),
      "| terminal over it:", value("terminal_b_bmsy"), "\n")
  if (x$weights_given) {
    cat("Mix of fleets: by the weights given, not that of the period\n")
  } else if (any(!is.na(d$f_multiplier))) {
    cat("Harvest rates at MSY are", value("f_multiplier"), "times those of the period\n")
  }
  of_all <- function(k) if (nrow(d) > 1L) sprintf("In %d of %d draws", sum(k), nrow(d)) else "Here"
  if (any(d$at_upper_bound)) {
    cat(sprintf(paste("%s this is not MSY: the yield still grows at the largest harvest rate allowed",
                      "(u_max = %s)\n"), of_all(d$at_upper_bound), format(x$u_max)))
  }
  none <- !d$resolved & !d$at_upper_bound
  if (any(none)) cat(of_all(none), "no harvest rate has a yield that lasts\n")
  if (identical(x$validation, "failed")) {
    cat("The model failed its check (", if (x$uncertainty == "fit") "the fit" else "MCMC",
        "): see opal_check()\n", sep = "")
  }
  f <- x$fleets
  names(f) <- c("fleet", "rate", "rate_at_MSY", "factor", "share", "yield")
  f[-1L] <- lapply(f[-1L], signif, 3)
  cat("Fleets (harvest rate of a step in the period and at MSY, the factor between them, share of the mix,",
      "yield at MSY):\n")
  print(f, row.names = FALSE)
  invisible(x)
}

# MSY at `parameters`, of which `pass` is the numeric pass. A `draw` in which no fleet takes fish of any
# age has no MSY; for a fit that is an error.
.opal_msy_one <- function(parameters, pass, inputs, fished, living, weights, u_max, grid_size,
                          draw = FALSE) {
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
  takes <- isTRUE(.opal_equilibrium_largest(setup, pattern) > 0)
  if (!takes && !draw) {
    .opal_abort("msy_argument", paste(
      "opal_msy(): the selectivity of the fleets in `period` is 0 at every age, so that they take no",
      "fish at any harvest rate. Check the fit with opal_check()."))
  }
  top <- if (takes) .opal_equilibrium_maximum(setup, pattern, u_max, grid_size) else
    c(list(factor = 0, at_limit = FALSE), .opal_equilibrium_at(setup, 0 * pattern))
  msy <- sum(top$yield)
  total <- sum(pattern) / setup$n_step
  # The last spawning of the model, and the same one in the year of the equilibrium.
  last <- length(pass$spawning_output)
  b_msy <- if (msy > 0) top$spawning[.opal_record_in_year(last, inputs, setup$latest)] else 0
  # Without a yield that lasts there is no harvest rate at MSY.
  factor <- if (msy > 0) top$factor else NA_real_
  by_fleet <- function(v) vapply(weights$fleet, function(f) sum(v[r$fleet == f]), 1)
  at_msy <- unname(factor * by_fleet(pattern) / setup$n_step)
  list(
    row = data.frame(
      msy = msy, b_msy = b_msy, r_msy = if (msy > 0) sum(top$recruits) else 0, u_msy = factor * total,
      depletion_msy = b_msy / (pass$B0 %||% pass$spawning_output_unfished[1L]),
      terminal_b_bmsy = if (b_msy > 0) pass$spawning_output[last] / b_msy else NA_real_,
      # Any spawning of the year: the model can end in a season without.
      at_upper_bound = top$at_limit, resolved = msy > 0 && sum(top$spawning) > 0 && !top$at_limit,
      # With weights by hand the fleets have factors of their own, in `fleets`.
      f_multiplier = if (is.null(weights$weight)) factor else NA_real_),
    fleets = .opal_data_frame(list(
      fleet = weights$fleet, harvest_rate = unname(of_fleet), harvest_rate_msy = at_msy,
      f_multiplier = ifelse(of_fleet > 0, at_msy / of_fleet, NA_real_),
      share = unname(by_fleet(pattern)) / sum(pattern), yield = unname(by_fleet(top$yield))),
      length(weights$fleet)))
}

# The steps of `period`: whole model years, or from the step that holds the first time to the one that
# holds the last, both included; or the rows of a table with `year` and `step_in_year`.
.opal_period_steps <- function(period, steps, argument) {
  wrong <- function(...) .opal_abort("msy_period", paste0("opal_msy(): ", sprintf(...)))
  if (is.null(period)) return(steps$step[steps$year == max(steps$year)])
  stretches <- if (is.list(period) && !is.data.frame(period)) period else list(period)
  found <- lapply(stretches, function(s) {
    if (is.data.frame(s) && all(c("year", "step_in_year") %in% names(s)) && nrow(s)) {
      k <- match(.opal_key(s$year, s$step_in_year), .opal_key(steps$year, steps$step_in_year))
      if (anyNA(k)) {
        wrong("`%s` has year %s step %s, which the model does not have.", argument,
              format(s$year[is.na(k)][1L]), format(s$step_in_year[is.na(k)][1L]))
      }
      return(steps$step[k])
    }
    if (!is.numeric(s) || !length(s) %in% 1:2 || any(!is.finite(s)) || is.unsorted(s)) {
      wrong(paste("`%s` must be a model year (2020), the first and last of several (c(2015, 2022)),",
                  "two times with decimals, the earlier one first (c(2015.5, 2018.25)), a table with",
                  "`year` and `step_in_year`, or a list of these."), argument)
    }
    ends <- range(s)
    if (all(s == floor(s))) {
      k <- which(steps$year >= ends[1L] & steps$year <= ends[2L])
      outside <- ends[1L] < min(steps$year) || ends[2L] > max(steps$year)
    } else {
      # The step that holds a time starts at it or before; 1e-6 for thirds of a year and the like.
      at <- findInterval(ends + 1e-6, steps$t_start)
      outside <- at[1L] == 0L || ends[2L] > max(steps$t_start + steps$dt) - 1e-6
      k <- seq(max(1L, at[1L]), max(1L, at[2L]))
    }
    if (outside) {
      shown <- function(v) paste(unique(format(v, trim = TRUE)), collapse = " to ")
      if (all(s == floor(s))) {
        wrong("`%s` has %s, and the model years are %s.", argument, shown(s), shown(range(steps$year)))
      }
      wrong("`%s` has the time %s, and the model runs from %s to %s in calendar time.", argument, shown(s),
            format(min(steps$t_start)), format(max(steps$t_start + steps$dt)))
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
# `named`: fleets that .opal_inform_msy_incomplete() has spoken of; `part`: those that can have a part.
.opal_inform_msy_period <- function(inputs, fished, living, own_mix, named = character(),
                                    part = unique(inputs$removals$fleet)) {
  e <- inputs$events
  r <- inputs$removals[inputs$removals$fleet %in% part, , drop = FALSE]
  r$step <- e$step[match(r$event, e$event)]
  inside <- r[r$step %in% fished, , drop = FALSE]
  without <- setdiff(r$fleet[r$catch > 0], c(inside$fleet[inside$catch > 0], named))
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

# Where the catch of a period may not be complete, as at the end of an assessment whose last data are of
# a part of the year: with the gap a fleet has a lower harvest rate, and a part of the seasons. Value:
# the fleets that the message says to have no part in the mix, which is so with the mix of the period.
.opal_inform_msy_incomplete <- function(inputs, harvest_rate, fished, own_mix,
                                        part = unique(inputs$removals$fleet)) {
  steps <- inputs$steps
  gaps <- .opal_catch_gaps(inputs, harvest_rate)
  gaps <- gaps[gaps$fleet %in% c(part, ""), , drop = FALSE]
  inside <- gaps[gaps$step %in% fished, , drop = FALSE]
  if (!nrow(inside)) return(character())
  per_year <- max(steps$step_in_year)
  # By fleet and year, with the steps of the year if it has several.
  what <- vapply(split(inside, factor(inside$fleet, unique(inside$fleet))), function(g) {
    when <- vapply(split(g$step_in_year, g$year), function(k) {
      if (per_year == 1L) "" else
        sprintf(" step%s %s", if (length(k) > 1L) "s" else "", .opal_enumerate(k, 12L))
    }, "")
    sprintf("%s in %s", if (nzchar(g$fleet[1L])) sprintf("'%s'", g$fleet[1L]) else "all fleets",
            .opal_enumerate(paste0(names(when), when)))
  }, "")
  r <- inputs$removals[inputs$removals$catch > 0, , drop = FALSE]
  fishes <- r$fleet[r$event %in% inputs$events$event[inputs$events$step %in% fished]]
  with_catch <- steps$year[steps$step %in% inputs$events$step[inputs$events$event %in% r$event[r$fleet %in% part]]]
  without <- if (own_mix) setdiff(inside$fleet, c(fishes, "")) else character()
  .opal_inform("msy_incomplete", sprintf(paste(
    "opal_msy(): the catch of %s may be incomplete. Without catch, though there is catch at the same",
    "time of the years before: %s.%s%s"), .opal_enumerate(unique(inside$year)),
    paste(utils::head(what, 10L), collapse = "; "),
    if (length(without)) sprintf(" MSY is calculated without %s.", .opal_enumerate(without, 10L, quote = TRUE)) else "",
    .opal_msy_other_period(steps, gaps, fished, with_catch)))
  without
}

# The part of a year's harvest rate, all fleets together, that has to be missing in a year for its gaps
# to be named. In the bundled models gaps of fleets with less than 0.2% come every few years.
.opal_gap_share <- 0.02

# The fleets and steps without catch that look like a gap in the data, in two ways. A fleet can take its
# catch of a step at several times (from #308 on): then each of them, by its order in the step, is looked
# at by itself, and a step without the last ones is a gap too.
# * A fleet without catch in a season for one or two years in a row, after catch in it in both years
#   before (or the only one), and at the end of the model or with catch in both years after (or the only
#   one). Not a fishery that stopped or comes and goes. Only for years in which the fleets with such a
#   gap had at least .opal_gap_share of the `harvest_rate` (by row of the removals) in the two years before.
# * The steps after the last one with any catch, in seasons that had catch until then: `fleet` is "".
.opal_catch_gaps <- function(inputs, harvest_rate) {
  steps <- inputs$steps
  r <- inputs$removals
  r$step <- match(inputs$events$step[match(r$event, inputs$events$event)], steps$step)
  r$rate <- harvest_rate
  r <- r[r$catch > 0, , drop = FALSE]
  row <- function(fleet, k, share) data.frame(
    fleet = rep(fleet, length(k)), steps[k, c("step", "year", "step_in_year")],
    share = rep(share, length(k)))
  out <- list(row("", integer(), 1))
  of_season <- split(seq_len(nrow(steps)), steps$step_in_year)
  last_catch <- max(r$step, 0L)
  for (k in of_season) {
    end <- k[k > last_catch]
    before <- k[k <= last_catch]
    if (length(end) && length(before) && max(before) %in% r$step) out <- c(out, list(row("", end, 1)))
  }
  closed <- unlist(lapply(out, `[[`, "step"))
  r$time <- inputs$events$fraction[match(r$event, inputs$events$event)] %||% rep(0, nrow(r))
  r$order <- stats::ave(r$time, r$fleet, r$step, FUN = function(t) match(t, sort(unique(t))))
  for (fleet in unique(r$fleet)) for (k in of_season) for (order in unique(r$order[r$fleet == fleet])) {
    own <- r[r$fleet == fleet & r$step %in% k & r$order == order, , drop = FALSE]
    runs <- rle(k %in% own$step)
    last <- cumsum(runs$lengths)
    first <- last - runs$lengths + 1L
    whole <- function(j) runs$lengths[j] >= 2L || j %in% c(1L, length(last))
    for (i in which(!runs$values & runs$lengths <= 2L)) {
      if (i == 1L || !whole(i - 1L) || !(i == length(last) || whole(i + 1L))) next
      # The fleet's harvest rate in this season as a part of that of a year, in the years before.
      before <- utils::tail(k[seq_len(first[i] - 1L)], 2L)
      year <- r$step %in% which(steps$year %in% steps$year[before])
      share <- sum(own$rate[own$step %in% before]) / sum(r$rate[year])
      here <- k[first[i]:last[i]]
      out <- c(out, list(row(fleet, here[!steps$step[here] %in% closed], share)))
    }
  }
  out <- do.call(rbind, out)
  missing <- tapply(out$share, out$year, sum)
  out <- out[missing[as.character(out$year)] >= .opal_gap_share, , drop = FALSE]
  out <- out[order(out$step, match(out$fleet, unique(r$fleet))), setdiff(names(out), "share"), drop = FALSE]
  unique(out)
}

# The advice: the whole years of the period without a gap, or the last such year before it. Only years
# `with_catch`: one before the fishery has no mix.
.opal_msy_other_period <- function(steps, gaps, fished, with_catch = steps$year) {
  per_year <- max(steps$step_in_year)
  whole <- as.integer(names(which(table(steps$year) == per_year)))
  good <- setdiff(intersect(whole, with_catch), gaps$year)
  inside <- as.integer(names(which(table(steps$year[steps$step %in% fished]) == per_year)))
  years <- intersect(good, inside)
  if (!length(years)) years <- utils::tail(good[good < max(steps$year[steps$step %in% fished])], 1L)
  if (!length(years)) return("")
  runs <- split(years, cumsum(c(TRUE, diff(years) != 1L)))
  text <- vapply(runs, function(y) {
    if (length(y) == 1L) format(y) else sprintf("c(%d, %d)", y[1L], y[length(y)])
  }, "")
  sprintf(" A period without the gap is, for example, period = %s.",
          if (length(text) == 1L) text else sprintf("list(%s)", paste(text, collapse = ", ")))
}
