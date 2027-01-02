#' Calculate deterministic equilibrium reference points
#'
#' Calculates MSY under a fixed mix of fleets, selectivity, and biology.
#' This is an equilibrium calculation, independent of the projection engine.
#' @param x A fitted or sampled `opal_obj`.
#' @param fleet_weights Non-negative weights of the fleets, normalised to sum to one. For a model set
#'   up with `engine = "event_walk"` they can be left out: the mix is then that of the harvest rates in
#'   `period`. Given there, they are the shares of the fleets in the harvest rate of a year, named by
#'   fleet or in the order of the fleets that have catch. For the engine of opal 0.2.0 they are
#'   required, because the fleet mix is a scientific choice.
#' @param year Only for the engine of opal 0.2.0: model-year index supplying selectivity and weight at
#'   age.
#' @param uncertainty Use the fitted point or complete joint MCMC draws.
#' @param draws Optional retained draw indices when `uncertainty = "mcmc"`.
#' @param u_max Maximum harvest rate at age, all fleets together, in `(0, 1]`; for the engine of opal
#'   0.2.0 the maximum scalar seasonal harvest intensity.
#' @param grid_size Number of harvest intensities used to bracket maxima. By default 41 for
#'   `engine = "event_walk"`, closer together at low rates, and 201 for the engine of opal 0.2.0.
#' @param name Name of the stored result.
#' @param period,biology_period Only for `engine = "event_walk"`: the time over which the mix of
#'   fleets and selectivity, and over which natural mortality, weight and spawning output are averaged.
#'   One model year, `2020`; the first and the last of several, `c(2015, 2022)`; two times with decimals
#'   for parts of years, `c(2015.5, 2018.25)`; a table with the columns `year` and `step_in_year`, a row
#'   for each step; or a list of these. Both ends are always included. By default `period` is the last
#'   model year and `biology_period` the same as `period`. See "Which steps a period takes".
#' @return An updated object. [opal_derived()] returns in `draws`, for the fit or each draw, MSY
#'   (`msy`), spawning output (`b_msy`), recruitment (`r_msy`) and harvest rate (`u_msy`) at MSY, `b_msy`
#'   over the unfished spawning output (`depletion_msy`), terminal spawning output over `b_msy`
#'   (`terminal_b_bmsy`) and whether the maximum was found (`resolved`) or is at the largest rate
#'   allowed (`at_upper_bound`); and the probability that the stock is below `b_msy`.
#'
#'   With `engine = "event_walk"`, `draws` also has `f_multiplier`, the factor on the harvest rates of
#'   `period` that gives MSY: below 1 the fleets fished harder than that. With `fleet_weights` each fleet
#'   has a factor of its own, in `fleets`, and the one in `draws` is `NA`. Where no harvest rate has a
#'   yield that lasts, `msy` is 0 and the harvest rates are `NA`. Here `msy` and `r_msy` are of a
#'   year, and `u_msy` is the harvest rate of a step where selectivity is 1, added over the fleets and
#'   averaged over the steps of a year. `fleets` has each fleet's mean `harvest_rate` in the period and
#'   at MSY (`harvest_rate_msy`), the factor between them (`f_multiplier`), its `share` in the mix and its
#'   part of MSY, `yield`, each the median over the draws, so that shares and yields of several fleets need
#'   not add up exactly; `weights_given` says whether the mix is that of
#'   `fleet_weights`. `period` and
#'   `biology_period` have the steps that were used. Printed, it names them and the units.
#' @details For the engine of opal 0.2.0, fleet harvest fractions are
#'   `u * fleet_weights[f] * selectivity[f,a]`.
#'   Natural mortality follows seasonal fishing, matching historical dynamics.
#'   Yield is total catch in the units of `weight_fya_mod`, including fleets
#'   whose input catches use numbers. Beverton-Holt equilibrium recruitment is
#'   solved analytically without recruitment deviations or bias corrections.
#'   No positive continuation is accepted as a biological equilibrium.
#'
#'   These are deterministic, fixed-biology reference points, not stochastic
#'   MSY or management advice. For the engine of opal 0.2.0, spawning potential at recruitment age
#'   must be zero to match the dynamics' spawning-before-recruitment convention. An
#'   upper-bound optimum is flagged and should not be treated as a resolved
#'   MSY. Posterior calculations use each draw's own biology and do not discard
#'   invalid draws. Equal draw weights are used in status probabilities.
#' @section Models set up with engine = "event_walk":
#' The equilibrium repeats one model year of the engine for ever, with harvest rates in place of the
#' catch and recruitment from the stock-recruit curve without deviations. Seasons, the times of fishing,
#' spawning and settlement within the year, and partitions such as sexes are those of the model.
#'
#' * **Period.** Each season is averaged over its own steps in the period, so every season needs at
#'   least one. Harvest rates are averaged, not catches: a fleet that fished in one of two years has half
#'   its rate. Where a fleet's selectivity changes within the period, it is averaged with the harvest
#'   rates as weights. Biology (natural mortality, growth, weight and spawning output) is the plain average
#'   over the steps of its period, the same for all fleets. opal says what changes within the period. A fleet without catch in it has no
#'   part in the mix, and a message names it.
#' * **Incomplete catch.** The last year of an assessment often has catch for a part of the year only, and
#'   the mix and the seasons of MSY are then those of this part. opal says when a fleet has no catch in a
#'   season of the period for one or two years although it had before (and has after), and names a period
#'   without the gap. Fleets with less than 2% of a year's harvest rate do not count. It cannot tell a gap from a fishery that has just stopped.
#' * **The unfished stock** of `depletion_msy` is the model's `B0`, which has the biology of the
#'   model's first step. Where biology changes over time this is not the unfished stock of the period.
#' * **Weights given by hand** set each fleet's share of the harvest rate of a year, which the
#'   fleet takes in the seasons as it did in the period. The harvest rates at MSY are then not one factor
#'   times those of the period: each fleet has its own. A share is of the harvest rate where selectivity
#'   is 1: a fleet whose selectivity at age stays below 1, as a dome-shaped one at length can, takes less
#'   at every age than another with the same share.
#' * **The harvest limit of the model has no part in this.** The engine limits a harvest rate at age to
#'   just below 1 and has a penalty for catch that it cannot take. MSY is calculated from harvest
#'   rates, at most `u_max` at any age, so neither is needed. But if the fit could not take the catch of
#'   the period, its harvest rates, and with them the mix, are those after the limit.
#' * **Yield** is in weight for every fleet, also for one with its catch in numbers.
#' * **Per year.** MSY is the yield of a whole year. The engine of opal 0.2.0 gives that of a step: in a
#'   quarterly model its MSY is that of a quarter, about a fourth of this one.
#'
#' @section Which steps a period takes:
#' Whole numbers are model years with all their steps. If one of two numbers has decimals, both are
#' times: each stands for the step that holds it, and both are included. In a quarterly model whose
#' years start in January the steps of 2015 start at 2015.00, 2015.25, 2015.50 and 2015.75. So
#' `c(2015.5, 2018.25)` goes from the third quarter of 2015 to the second of 2018, 12 steps, three of
#' each season, and `c(2015, 2018)` takes the 16 quarters of four years.
#'
#' For R `2016.0` is the same as `2016`, all of that year. To go from one first quarter to another, or to
#' choose single quarters, give a table: `data.frame(year = 2016, step_in_year = 1:2)`, a row for each
#' step. Times are of the calendar, also in a model whose years start in another month; the steps of the
#' table are those of the model year. The printed result names the steps:
#' `2015 step 3 to 2018 step 2`.
#' @examples
#' \donttest{
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1), inputs$parameters,
#'                         inputs$map)
#' x <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")))
#' x <- opal_msy(x, period = c(2019, 2023))
#' opal_derived(x, "msy")
#' opal_derived(x, "msy")$draws
#' }
#' @family assessment reference points
#' @export
opal_msy <- function(x, fleet_weights, year = x$data$n_year,
                     uncertainty = c("fit", "mcmc"), draws = NULL,
                     u_max = 1, grid_size = NULL, name = "msy", period = NULL,
                     biology_period = NULL) {
  if (.opal_is_v7(x)) {
    if (!missing(year)) {
      .opal_abort("msy_argument", paste(
        "opal_msy(): `year` is for the engine of opal 0.2.0. For this model give `period`, in",
        "model years: period = 2020, or period = c(2015, 2020)."))
    }
    return(.opal_msy_v7(x, if (missing(fleet_weights)) NULL else fleet_weights,
                        match.arg(uncertainty), draws, u_max, grid_size %||% 41L, name, period,
                        biology_period))
  }
  if (!is.null(period) || !is.null(biology_period)) {
    .opal_abort("msy_argument", paste(
      "opal_msy(): `period` and `biology_period` are only for models set up with",
      "engine = \"event_walk\"."))
  }
  grid_size <- grid_size %||% 201L
  uncertainty <- match.arg(uncertainty)
  validate_opal_obj(x)
  d <- .opal_data_of(x)
  if (!is.numeric(fleet_weights) || length(fleet_weights) != d$n_fishery ||
      any(!is.finite(fleet_weights)) || any(fleet_weights < 0) || sum(fleet_weights) <= 0) stop("Supply non-negative fleet weights with a positive sum.")
  fleet_weights <- fleet_weights / sum(fleet_weights)
  if (length(year) != 1L || !is.finite(year) || year != floor(year) || year < 1L || year > d$n_year) stop("Invalid reference year index.")
  if (length(u_max) != 1L || !is.finite(u_max) || u_max <= 0 || u_max > 1) stop("`u_max` must be in (0, 1].")
  if (length(grid_size) != 1L || !is.finite(grid_size) || grid_size < 11 || grid_size != floor(grid_size)) stop("Use at least 11 grid points.")
  if (uncertainty == "mcmc") {
    context <- .opal_posterior_context(x, draws)
  } else {
    if (is.null(x$fit$opt)) stop("Point reference points require a fitted model.")
    if (!is.null(draws)) stop("`draws` applies only to MCMC reference points.")
    object <- opal_rtmb(x, fresh = TRUE)
    context <- list(object = object, values = matrix(object$env$last.par.best, nrow = 1L),
      ids = data.frame(iteration = NA_integer_, chain = NA_integer_, draw = 1L))
  }
  results <- vector("list", nrow(context$values))
  for (i in seq_len(nrow(context$values))) {
    report <- context$object$report(context$values[i, ])
    if (!.opal_diagnose_report(d, context$object$env$parList(par = context$values[i, ]), report)$passes) {
      stop("Biologically invalid source at draw ", context$ids$draw[i], "; reference points were not stored.")
    }
    if (report$spawning_potential_a[1L] != 0) stop("MSY requires zero spawning potential at recruitment age.")
    sel <- matrix(report$sel_fya[, year, ], d$n_fishery, d$n_age)
    weight <- matrix(report$weight_fya_mod[, year, ], d$n_fishery, d$n_age)
    equilibrium <- function(u) .opal_equilibrium(u, fleet_weights, sel, weight,
      report$M_a, report$spawning_potential_a, report$alpha, report$beta, d$n_season)
    grid <- seq(0, u_max, length.out = grid_size)
    yield <- vapply(grid, function(u) equilibrium(u)$yield, numeric(1))
    peaks <- which(yield > 0 & yield >= c(-Inf, utils::head(yield, -1L)) &
                     yield >= c(utils::tail(yield, -1L), -Inf))
    candidates <- c(0, u_max, vapply(peaks, function(j) {
      stats::optimise(function(u) -equilibrium(u)$yield,
        c(grid[max(1L, j - 1L)], grid[min(grid_size, j + 1L)]), tol = 1e-9)$minimum
    }, numeric(1)))
    u <- candidates[which.max(vapply(candidates, function(u) equilibrium(u)$yield, numeric(1)))]
    state <- equilibrium(u)
    terminal <- utils::tail(report$spawning_biomass_y, 1L)
    results[[i]] <- cbind(context$ids[i, ], data.frame(msy = state$yield, b_msy = state$spawning,
      r_msy = state$recruitment, u_msy = u, depletion_msy = state$spawning / report$B0,
      terminal_b_bmsy = if (state$spawning > 0) terminal / state$spawning else NA_real_,
      at_upper_bound = abs(u - u_max) <= 1e-7, resolved = state$yield > 0 && state$spawning > 0 && abs(u-u_max) > 1e-7))
  }
  table <- do.call(rbind, results)
  result <- list(draws = table, probability_below_bmsy = if (all(table$resolved) &&
    all(is.finite(table$terminal_b_bmsy))) mean(table$terminal_b_bmsy < 1) else NA_real_,
    fleet_weights = fleet_weights, year = year, uncertainty = uncertainty,
    validation = summary(x)$checks[[uncertainty]],
    units = "Yield: model weight units; spawning output: model spawning units")
  .opal_store_derived(x, name, result, uncertainty,
    list(fleet_weights = fleet_weights, year = year, draws = draws, u_max = u_max, grid_size = grid_size))
}

.opal_equilibrium <- function(u, fleet_weights, sel, weight, mortality, spawning, alpha, beta, seasons) {
  harvest <- sweep(sel, 1L, u * fleet_weights, "*")
  seasonal_survival <- (1 - colSums(harvest)) * exp(-mortality / seasons)
  if (any(seasonal_survival < 0 | seasonal_survival > 1)) stop("Invalid equilibrium survival.")
  survival <- seasonal_survival^seasons
  n <- length(mortality)
  per_recruit <- c(1, if (n > 1) cumprod(survival[-n]) else numeric())
  per_recruit[n] <- per_recruit[n] / (1 - survival[n])
  spr <- sum(per_recruit * spawning)
  recruitment <- if (spr > 0) max(0, alpha - beta / spr) else 0
  abundance <- per_recruit * recruitment
  output <- sum(abundance * spawning)
  yield <- 0
  for (s in seq_len(seasons)) {
    yield <- yield + sum(sweep(harvest * weight, 2L, abundance, "*"))
    abundance <- abundance * seasonal_survival
  }
  list(yield = yield, spawning = output, recruitment = recruitment,
       spr = spr, numbers = per_recruit * recruitment)
}
