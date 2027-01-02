# Estimates by name and in table units (#337, #348) --------------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a, "Fit outputs". The fit's parameters are
# the engine's (`par_sel[k]`, `log_B0`); `opal_estimates()` turns each estimate
# into its row of `parameters`, in table units, with a delta-method standard
# error. Names come from R/opal-names.R.

#' Estimates by name and in table units
#'
#' `opal_estimates()` returns one row for every estimate of a fitted
#' [opal_obj()]: the parameter's keys in `cfg$parameters`, its value and
#' standard error in the table's units, who wrote its row and whether it sits
#' at a bound. The fit itself keeps the engine's parameters: `engine_name` is
#' the name (`par_sel[4]`, `log_B0`) that [opal_par_index()] and the fit's
#' `opt$par` use. Fixed parameters have a row with `fixed = TRUE` only; an estimate shared by several
#' elements (a map, a `share` label, fleets on one selectivity version) has one,
#' the first element's, and `shared` names the others. Their table values can
#' differ from the row's (for example, selectivity shared by versions with
#' different forms).
#'
#' **Standard errors** are in table units. Where the table value is a
#' transform of the engine's parameter (a log, a rate per step, a selectivity
#' slot) `se_method` is `"delta"`: the engine standard error times the slope of
#' the transform (`exp(p) s` for a log, `s` for a selectivity location, and so
#' on; CONFIG-SPEC 5.12a). `"direct"` marks a value that needs none (a
#' deviation, for example). Rows of random effects (`effect = "random"`) are
#' predictions, not estimates: the value is the mode of the random effects and
#' the standard error is the standard error of prediction of
#' [RTMB::sdreport()]'s random block (`diag.cov.random`), which includes the
#' uncertainty of the fixed effects (an `sdreport` you give that was made with
#' `ignore.parm.uncertainty = TRUE` does not).
#'
#' The standard error belongs to `estimate`, the back-transformed value: for a
#' log-transformed parameter `estimate` is the exponential of the engine's
#' estimate, so it estimates a median rather than a mean, and no bias
#' correction is applied. A deviation is reported as
#' the deviation itself (log scale), before bias adjustment, not as
#' recruitment. `catchability` is in the unit of the setting `catchability_unit`:
#' the centred q (no `unit`), or the uncentred one, the index per unit of the
#' vulnerable stock (`unit` "per t" or "per 1000s"; see [opal_catchability()]).
#' An estimated width the grid cannot inform is reported once, by
#' [opal_setup()] (message `setup_selectivity_implausible_width`); this
#' function does not repeat it.
#'
#' @param fit A fitted `opal_obj`.
#' @param cfg The [opal_config()] (or [opal_setup()] result) the fit was made
#'   from, or `NULL` (the default). Without it the names come from the fit's own
#'   record (an `opal_obj` made from `opal_obj(opal_setup(cfg))` keeps each
#'   fleet's selectivity version, the fleets, the calendar and who wrote each
#'   parameter's row). A fit without that record (made before it existed, or
#'   from a data list) and no `cfg` returns the engine's names and values: then
#'   `label` is `engine_name` and the keys, `unit` and `origin` are `NA`. If
#'   `opal_update()` gave fleets that share a selectivity version different map
#'   rows or fixed values, the selectivity rows are the engine's. A `cfg` that
#'   is not the fit's is an error (`opal_estimates_config`): other fleets,
#'   selectivity forms or bases, length bins, age classes (`n_age` and
#'   `min_age`, which it must have), `growth_k_multiplier` ages, numbers of
#'   model steps or indices, or index observations at steps or catchability
#'   periods the `cfg` does not have (the fit may have had observations
#'   removed); and, when the fit has the record, other fleet or index names,
#'   catchability or selectivity versions, `dt`, `first_year`,
#'   `year_start_month` or units. So is one the engine cannot run. A fit
#'   without the record cannot tell two periods of the same length apart: check
#'   that the years are the fit's. A fit set up with `engine = "event_walk"`
#'   has its whole configuration, so there any other `cfg` is an error
#'   (`opal_config_mismatch`), which names the tables that differ. Nor can a
#'   fit without the record recognise a `cfg` with the same
#'   number of fleets or indices in another order (or with other names), so
#'   check those too.
#' @param sdreport The `RTMB::sdreport()` of the fit; `NULL` (the default) to
#'   compute it at the fit's estimates, with [opal_check()]'s Hessian (given as
#'   `hessian.fixed`; exact for fixed effects); or `FALSE` for no standard
#'   errors. One of other parameters, or made at other values of them or of
#'   those not estimated (or, with random effects, at other modes), is an error
#'   (`opal_estimates_argument`). One made with `ignore.parm.uncertainty = TRUE`
#'   gives no standard error for the fixed effects; those of the random effects
#'   are given, without the fixed effects' uncertainty, and a message says so
#'   (`opal_estimates_conditional_se`).
#'   Such an sdreport says nothing about the
#'   Hessian: a current check or opal's own computation decides that.
#'   Standard errors are `NA` when it cannot be computed; see **When there are
#'   no standard errors** for when they are withheld.
#' @param max_distance The largest distance from the optimum, in standard
#'   errors, at which standard errors are given: one non-negative number, `Inf`
#'   allowed. The default, 0.01, comes from fits of several models stopped
#'   short: within it nearly all standard errors were within 10% of those at the
#'   optimum, while beyond it some were wrong by a factor of several. A larger
#'   value shows them for a fit up to that far, with a warning
#'   (`opal_estimates_distance_override`); a smaller one is stricter. For a
#'   parameter the data say almost nothing about, its own standard error can
#'   still be wrong inside the limit.
#' @param fixed Whether to add a row for each parameter that is not estimated. Then every
#'   element of the model's parameters is in the table once, as a row or in the column
#'   `shared` of one.
#' @param deviations Whether to keep the deviations (of recruitment and of the initial numbers at age),
#'   be they estimates or random effects.
#' @param random Whether to keep the random effects. This and `deviations` differ: recruitment
#'   deviations are estimates with a penalty in one model and random effects in another.
#' @section When there are no standard errors:
#' opal gives no standard error that is not valid, unless you ask for those of a
#' fit short of its optimum with `max_distance`. When standard errors are
#' asked for (computed, or from the `sdreport` you give), **every** `se` and
#' `se_method` is `NA`, those of random effects included, if
#' * the Hessian is not positive definite (message class
#'   `opal_estimates_hessian`): the point is not a well-determined minimum,
#'   even where `RTMB::sdreport()` gives finite values for some parameters. A
#'   current [opal_check()] of the fit decides. Without one, the `sdreport`
#'   computed here is tested as [opal_check()] tests (the same Hessian, exact
#'   for fixed effects; parameters held at a bound with a gradient above
#'   [opal_check()]'s tolerance are left out). On
#'   an unchecked fit opal relies on the test of an `sdreport` you give
#'   (`pdHess`); run [opal_check()] to be sure;
#' * a parameter is held at a bound (`opal_estimates_at_bound`), by the rule of
#'   `at_bound`, whether or not the Hessian is positive definite: the fit is not
#'   at an interior optimum. The message names the parameters and their bounds.
#'   Fix each at its bound and refit: [parameter_values()] with
#'   `init = <the bound>` (in table units, as the message prints it) and
#'   `estimate = FALSE`, for every row that shares the estimate; for a model
#'   without a configuration (the message then gives engine values)
#'   [opal_update()] with the fitted parameters, a map made with [factor()]
#'   with `NA` there and `bounds` without it (unnamed, as the message prints
#'   them). The standard errors of the others are then valid, given the fixed
#'   value.
#'   Where `at_bound` cannot be known (`NA`), only the Hessian decides;
#' * the fit stopped short of its optimum, or a parameter is outside its bounds
#'   (`opal_estimates_not_optimum`): the largest Newton step over the parameters
#'   not held at a bound is more than `max_distance` (0.01) of that parameter's
#'   standard error.
#'   This is an estimate from the slope and curvature at the fitted point, and
#'   it does not detect another, better minimum: see [opal_multistart()];
#' * `RTMB::sdreport()` or the Hessian fails, no finite value comes out, or
#'   the fit's current [opal_check()] ended in an error
#'   (`opal_estimates_no_se`).
#'
#' A fit with several of the first three problems gets each message. The other
#' columns, the estimates and `at_bound` included, are filled as usual. A
#' single `NA` with a positive-definite Hessian and no parameter at a bound is
#' not reported.
#' @return A data frame (class `opal_estimates`), printed with the columns to read and with long
#'   series shortened; `print(x, all = TRUE)` shows every row, and the data frame has all. Printing
#'   also says how many rows `deviations` and `random` left out, and which of them are at a bound or
#'   have a large gradient. The columns are
#' * `label`: a name made from the table's keys: `<version>:<slot>` for
#'   selectivity (age selectivity has the slots `a50`, `a95_minus_a50`, ...),
#'   `<index or fleet>:<parameter>` (`llcpue:catchability`,
#'   `longline:length_comp_theta`), `<parameter>` (`B0`),
#'   `<parameter>[year]` or `[year, step k]` for deviations by step and
#'   `<parameter>[age a]` by age (years). Labels are unique; where two would
#'   collide the quantity is added.
#' * `quantity`, `parameter`, `version`, `target`, `group`, `index`: the keys
#'   of `cfg$parameters`; `slot` (selectivity), `year` and `step_in_year` (rows
#'   by step) and `age` (rows by age, years).
#' * `unit`, `estimate`, `se`, `se_method` (see above). `B0` has the biomass
#'   unit only while spawning output is mature biomass (default fecundity, no
#'   user spawning potential); else its unit is `NA`.
#' * `effect` (`"fixed"` or `"random"`) and `shared`: the labels of the other
#'   elements held by the same estimate, `"; "`-separated, or `NA`.
#' * `at_bound`: `TRUE` when a fixed effect is held at a bound by the rule of
#'   [opal_check()]'s `metrics$at_bounds` (within tolerance of the bound with
#'   the gradient pointing out of it). The gradient is the current fit check's,
#'   else the `sdreport`'s (computed or given), else the one that [opal_fit()] stored; with none of them (an
#'   unchecked fit that was attached, and `sdreport = FALSE`), and for random effects, `at_bound` is `NA`. With a
#'   parameter at a bound no standard error is given (see above).
#' * `origin`: `"default"`, `"data"`, `"preset"` or `"user"`, the row's
#'   `origin` in the table when the model was built.
#' * `engine_name`: an element of a vector has its place in it; a random effect
#'   (not in `opt$par`) its place among the parameter's elements.
#' * `status`: `"estimated"`, `"random"` or `"fixed"`.
#' * `start`, `lower` and `upper`: where the fit began and the bounds, in the units of `estimate`.
#'   `start` is the starting value of the model, or that of `opal_fit(start = )`, or for a fitted object that
#'   was fitted again the estimate before. Random effects have no bounds (infinite ones), fixed parameters `NA`.
#' * `gradient`: the slope of the objective at the estimate, for the parameter on the scale of
#'   the engine, on which [opal_check()] judges it; `gradient_ok`: whether it is within the tolerance
#'   of [opal_check()] or the estimate is held at a bound. `NA` for random effects, for fixed
#'   parameters and when the fit has no gradient.
#' * `internal` and `place`: the engine's vector with the element and its place there, as in
#'   [opal_parameter_names()].
#'
#' `year` is the model year, as in `cfg$calendar$year` and the `years =`
#' argument of [parameter_values()], and `step_in_year` the step within it (`1`
#' for annual steps), so a row can be given back to the verbs. With
#' `year_start_month` other than 1 the model year differs from the calendar
#' year (a model year is named by the calendar year it ends in).
#' @seealso [opal_parameter_names()] for the readable and internal names of all
#'   parameters, also those that are fixed.
#' @family assessment workflow
#' @export
opal_estimates <- function(fit, cfg = NULL, sdreport = NULL, max_distance = 0.01, fixed = FALSE,
                           deviations = TRUE, random = TRUE) {
  for (argument in c("fixed", "deviations", "random")) {
    value <- get(argument)
    if (!isTRUE(value) && !isFALSE(value)) {
      .opal_abort("estimates_argument", sprintf("opal_estimates(): `%s` must be TRUE or FALSE.",
                                                argument))
    }
  }
  validate_opal_obj(fit)
  if (inherits(cfg, "opal_setup")) cfg <- cfg$config
  if (!is.null(cfg) && !inherits(cfg, "opal_config")) {
    .opal_abort("estimates_argument",
                "opal_estimates(): `cfg` must be an opal_config (or opal_setup) object.")
  }
  if (!(is.null(sdreport) || isFALSE(sdreport) || inherits(sdreport, "sdreport"))) {
    .opal_abort("estimates_argument", paste0(
      "opal_estimates(): `sdreport` must be NULL (computed), FALSE (no standard errors) or an ",
      "RTMB::sdreport() object."))
  }
  if (!is.numeric(max_distance) || length(max_distance) != 1L || is.na(max_distance) ||
        max_distance < 0) {
    .opal_abort("estimates_argument", paste(
      "opal_estimates(): `max_distance` must be one non-negative number (standard errors",
      "from the optimum); Inf is allowed."))
  }
  opt <- fit$fit$opt
  if (is.null(opt$par)) {
    .opal_abort("estimates_argument", "opal_estimates(): `fit` has no fit; run opal_fit() first.")
  }
  # The configuration must be the fit's before anything expensive runs.
  .opal_check_fit_config("opal_estimates", cfg, fit, "estimates_argument")
  ctx <- .opal_estimates_context(cfg, fit)
  par <- opt$par
  if (!is.null(fit$parameters) && !is.null(fit$map) &&
      length(par) != sum(vapply(setdiff(names(fit$parameters), fit$random), function(name) {
        map <- fit$map[[name]]
        if (is.null(map)) length(fit$parameters[[name]]) else nlevels(factor(map))
      }, integer(1)))) {
    .opal_abort("estimates_argument", paste0(
      "opal_estimates(): the fit's estimated parameters do not match its parameter list and map ",
      "(was it changed after the fit?); refit it with opal_fit()."))
  }
  se <- stats::setNames(rep(NA_real_, length(par)), names(par))
  random_se <- NULL
  asked <- !isFALSE(sdreport) && (length(par) > 0L || length(fit$random) > 0L)
  # Why there can be no standard error at all, apart from the Hessian and the
  # bounds.
  failure <- NULL
  ignored <- FALSE
  own <- function() {
    tryCatch(suppressWarnings(.opal_estimates_sdreport(fit)), error = function(e) {
      what <- if (inherits(e, "opal_no_hessian")) "the Hessian could not be computed" else {
        "RTMB::sdreport() failed"
      }
      failure <<- sprintf("%s (%s)", what, trimws(conditionMessage(e)))
      NULL
    })
  }
  if (asked) {
    if (is.null(sdreport)) sdreport <- own()
    # A supplied sdreport of another point would give its standard errors to
    # these estimates.
    if (!is.null(sdreport) && !.opal_sdreport_matches(sdreport, fit, par)) {
      .opal_abort("estimates_argument", paste0(
        "opal_estimates(): `sdreport` was not made at this fit's estimates; leave it NULL, or ",
        "give RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par)."))
    }
    est <- if (!is.null(sdreport)) {
      tryCatch(suppressWarnings(summary(sdreport, "fixed")), error = function(e) NULL)
    }
    ignored <- .opal_sdreport_ignores_fixed(sdreport, par)
    # Of no fixed effects the summary has no columns.
    if (length(par) && !ignored && !is.null(est) && nrow(est) == length(par)) se[] <- est[, "Std. Error"]
    if (!is.null(sdreport) && length(fit$random)) {
      est <- tryCatch(suppressWarnings(summary(sdreport, "random")), error = function(e) NULL)
      if (!is.null(est)) random_se <- unname(est[, "Std. Error"])
    }
  }
  # A check that ended in an error has not passed. Without an sdreport only a
  # current check can say (NULL from the record).
  error <- .opal_estimates_check_error(fit)
  if (asked && !is.null(error)) {
    failure <- sprintf("opal_check() of this fit ended in an error (%s)", trimws(error))
  }
  # An sdreport that left the fixed effects out says nothing about the Hessian:
  # without a current check, opal's own decides.
  judge <- sdreport
  if (asked && ignored && length(par) && is.null(error)) judge <- own()
  not_pd <- asked && length(par) > 0L && is.null(error) && if (is.null(judge)) {
    isFALSE(.opal_estimates_checked_pd(fit))
  } else !.opal_estimates_hessian_pd(fit, judge)
  if (asked && length(par) && is.null(sdreport)) {
    gradient <- tryCatch(.opal_at_fit(fit, function(obj) as.vector(obj$gr(par))),
                         error = function(e) NULL)
    if (!is.null(gradient)) sdreport <- list(par.fixed = par, gradient.fixed = gradient)
  }
  held <- if (asked && length(par)) {
    .opal_estimates_at_bound(fit, par, sdreport) %in% TRUE
  } else logical(length(par))
  # Nor at a point short of the optimum or outside the bounds (#388, the user's
  # decision of 2026-12-24).
  outside <- logical(length(par))
  if (asked && length(par)) {
    outside <- (par < rep_len(as.numeric(fit$bounds$lower %||% -Inf), length(par)) |
                  par > rep_len(as.numeric(fit$bounds$upper %||% Inf), length(par))) %in% TRUE
  }
  short <- if (asked && length(par) && !not_pd && !is.null(judge)) {
    .opal_estimates_distance(fit, judge)
  }
  # The user may allow a longer distance, and is then warned; nothing else is
  # theirs to override.
  overridden <- NULL
  if (!is.null(short) && short$distance <= max_distance) {
    if (short$distance > .opal_estimates_max_distance) overridden <- short
    short <- NULL
  }
  none <- !any(is.finite(se)) && !any(is.finite(random_se))
  # opal gives no standard error that is not valid (#388).
  if (not_pd || any(held) || any(outside) || !is.null(short) || !is.null(failure)) {
    se[] <- NA_real_
    random_se <- NULL
  }
  # The random effects' standard errors of such an sdreport are given, as asked,
  # and said to be conditional.
  conditional <- ignored && is.null(failure) && any(is.finite(random_se))
  table <- suppressWarnings(.opal_estimates_table(cfg, par, se, fit, ctx, random_se,
                                                  if (!isFALSE(sdreport)) sdreport))
  if (asked && nrow(table)) {
    if (is.null(failure) && none && !any(held) && !any(outside) && is.null(short)) {
      failure <- if (ignored) {
        paste("the sdreport you gave leaves out the uncertainty of the fixed effects",
              "(ignore.parm.uncertainty = TRUE)")
      } else "RTMB::sdreport() gave no finite standard error"
    }
    .opal_estimates_inform_se(fit, cfg, ctx, table, par, held, not_pd, failure,
                              sdreport$gradient.fixed)
    # Named only where it would show them.
    option <- !not_pd && !any(held) && !any(outside) && is.null(failure)
    .opal_estimates_inform_optimum(fit, table, par, outside, short, option)
    if (!is.null(overridden) && option && (any(is.finite(se)) || any(is.finite(random_se)))) {
      .opal_estimates_warn_distance(table, par, overridden)
    }
    if (conditional && !not_pd && !any(held) && !any(outside) && is.null(short)) {
      .opal_inform("estimates_conditional_se", paste(
        "opal_estimates(): the sdreport you gave leaves out the uncertainty of the fixed",
        "effects (ignore.parm.uncertainty = TRUE): their standard errors are NA and those",
        "of the random effects do not include it."))
    }
  }
  table <- .opal_estimates_complete(table, cfg, fit, ctx, .opal_estimates_gradient(fit, sdreport),
                                    fixed)
  .opal_estimates_choose(table, deviations, random)
}

# The fit check's record, when it is current.
.opal_estimates_record <- function(fit) {
  record <- fit$validation$fit
  if (is.null(record) || !.opal_validation_current(fit, "fit")) return(NULL)
  record
}

# The current fit check's answer on the Hessian, or NULL without one.
.opal_estimates_checked_pd <- function(fit) {
  positive <- .opal_estimates_record(fit)$metrics$positive_hessian
  if (!is.logical(positive)) return(NULL)
  isTRUE(positive)
}

# The error the current fit check ended in, or NULL.
.opal_estimates_check_error <- function(fit) .opal_estimates_record(fit)$error

# Was `sdreport` made with ignore.parm.uncertainty = TRUE? It then holds zeros
# for the fixed effects' covariance, which no positive-definite Hessian gives.
.opal_sdreport_ignores_fixed <- function(sdreport, par) {
  length(par) > 0L && is.matrix(sdreport$cov.fixed) && isTRUE(all(sdreport$cov.fixed == 0))
}

# Is the Hessian positive definite by opal_check()'s rule (#288, #388)? The
# current fit check's answer. Without one, opal_check()'s test on the parameters
# not strictly held at a bound, on the Hessian opal gave its own sdreport(); a
# given sdreport (or one whose Hessian could not be computed) is judged by its
# own `pdHess`.
.opal_estimates_hessian_pd <- function(fit, sdreport) {
  checked <- .opal_estimates_checked_pd(fit)
  if (!is.null(checked)) return(checked)
  par <- fit$fit$opt$par
  hessian <- attr(sdreport, "opal_hessian")
  gradient <- as.vector(sdreport$gradient.fixed)
  if (is.null(hessian) || length(gradient) != length(par)) return(isTRUE(sdreport$pdHess))
  held <- .opal_kkt_held(par, gradient, fit$bounds$lower, fit$bounds$upper)
  active <- .opal_kkt_active(held, gradient, formals(opal_check)$gradient_tolerance)
  if (all(active)) return(TRUE)
  tryCatch(.opal_hessian_pd(hessian[!active, !active, drop = FALSE])$positive,
           error = function(e) FALSE)
}

# The largest distance from the optimum, in standard errors, at which they are
# given unless the user asks for more (`max_distance`).
.opal_estimates_max_distance <- formals(opal_estimates)$max_distance

# How far the fit stopped from its optimum, in standard errors: the largest
# Newton step, solve(H, gradient), over the parameters not held at a bound, each
# over its own standard error. `H` is the Hessian opal gave its own sdreport()
# (no second one is computed); for a given sdreport, its covariance, with any
# held parameters taken out of it (the inverse of the free block of `H`). NULL
# where it cannot be told.
.opal_estimates_distance <- function(fit, sdreport) {
  par <- fit$fit$opt$par
  gradient <- as.vector(sdreport$gradient.fixed)
  if (length(gradient) != length(par)) return(NULL)
  held <- .opal_kkt_held(par, gradient, fit$bounds$lower, fit$bounds$upper)
  free <- which(!held)
  if (!length(free)) return(NULL)
  hessian <- attr(sdreport, "opal_hessian")
  covariance <- tryCatch(if (!is.null(hessian)) {
    solve(as.matrix(hessian)[free, free, drop = FALSE])
  } else {
    v <- as.matrix(sdreport$cov.fixed)
    if (any(held)) {
      v[free, free, drop = FALSE] - v[free, held, drop = FALSE] %*%
        solve(v[held, held, drop = FALSE], v[held, free, drop = FALSE])
    } else v
  }, error = function(e) NULL)
  if (is.null(covariance)) return(NULL)
  se <- suppressWarnings(sqrt(diag(covariance)))
  # A parameter without a standard error of its own leaves the others to say.
  ok <- is.finite(covariance)
  diag(ok) <- is.finite(se) & se > 0
  covariance[!ok] <- 0
  distance <- abs(as.vector(covariance %*% gradient[free])) / se
  distance[!(is.finite(se) & se > 0)] <- NA_real_
  if (!any(is.finite(distance))) return(NULL)
  i <- which.max(distance)
  list(distance = distance[[i]], index = free[[i]])
}

# The distance found, for a message.
.opal_estimates_short_text <- function(table, par, short) {
  name <- .opal_expand_parameter_names(names(par))[short$index]
  .opal_short_text(short$distance, .opal_estimates_label(table, name))
}

.opal_short_text <- function(distance, label) {
  sprintf("the fit stopped about %s standard errors short of its optimum (largest: %s)",
          format(signif(distance, 2)), label)
}

.opal_estimates_label <- function(table, name) {
  l <- table$label[match(name, table$engine_name)]
  ifelse(is.na(l) | l == name, name, sprintf("%s (%s)", l, name))
}

# Says that the fit is not at its optimum (#388).
.opal_estimates_inform_optimum <- function(fit, table, par, outside, short, option) {
  if (!any(outside) && is.null(short)) return(invisible())
  names <- .opal_expand_parameter_names(names(par))
  count <- if (nrow(table) == 1L) "The standard error is NA." else {
    sprintf("All %d standard errors are NA.", nrow(table))
  }
  why <- c(
    if (any(outside)) {
      paste("outside the bounds:",
            paste(utils::head(.opal_estimates_label(table, names[outside]), 5L), collapse = ", "))
    },
    if (!is.null(short)) .opal_estimates_short_text(table, par, short))
  anyway <- if (option && !is.null(short)) {
    # Rounded up, so that the value works as printed.
    unit <- 10^(floor(log10(short$distance)) - 1)
    value <- ceiling(short$distance / unit * (1 + 1e-8)) * unit
    sprintf(" Or, to see them anyway, use opal_estimates(..., max_distance = %s).",
            format(value, digits = 15, decimal.mark = "."))
  }
  passed <- if (!is.null(short) && isTRUE(.opal_estimates_record(fit)$passes)) {
    paste(" opal_check() passed because the slope is small, but a poorly informed parameter",
          "can still be some way from its optimum.")
  }
  .opal_inform("estimates_not_optimum", paste0(sprintf(paste(
    "opal_estimates(): %s. %s Continue the fit, for example with",
    "opal_fit(fit, newton_steps = 5, control = list(iter.max = 1000, eval.max = 2000)),",
    "and check it with opal_check()."),
    paste(why, collapse = "; "), count), anyway, passed))
}

# Says that standard errors are shown beyond opal's own limit, at the user's
# `max_distance` (#388).
.opal_estimates_warn_distance <- function(table, par, short) {
  .opal_warn("estimates_distance_override", sprintf(paste(
    "opal_estimates(): standard errors are shown although %s; opal withholds them above %s,",
    "because they can be wrong by a factor of several."),
    .opal_estimates_short_text(table, par, short), format(.opal_estimates_max_distance)))
}

# Says why every standard error asked for is NA (#388): one message per problem.
.opal_estimates_inform_se <- function(fit, cfg, ctx, table, par, held, not_pd, failure,
                                      gradient) {
  count <- if (nrow(table) == 1L) "The standard error is NA." else {
    sprintf("All %d standard errors are NA.", nrow(table))
  }
  if (not_pd) {
    .opal_inform("estimates_hessian", paste(
      "opal_estimates(): the Hessian at the fitted point is not positive definite.", count,
      "Check the fit with opal_check()."))
  }
  if (any(held)) {
    .opal_inform("estimates_at_bound", .opal_estimates_bound_text(fit, cfg, ctx, table, par,
                                                                  held, count, not_pd,
                                                                  gradient))
  }
  if (!not_pd && !is.null(failure)) {
    # A check that ended in an error has been run.
    next_step <- if (is.null(.opal_estimates_check_error(fit))) {
      "Check the fit with opal_check()."
    } else "opal_check() cannot pass the fit until that error is solved."
    .opal_inform("estimates_no_se",
                 sprintf("opal_estimates(): %s. %s %s", failure, count, next_step))
  }
  invisible()
}

# Positions as the message's R code writes them: "3" or "c(3, 7)".
.opal_deparse_positions <- function(i) {
  if (length(i) == 1L) as.character(i) else sprintf("c(%s)", paste(i, collapse = ", "))
}

# A bound as the message prints it, to enough digits to be given back to the
# verb: 10, or 17 where 10 would round a value next to 0 or 1 onto it.
.opal_estimates_format_bound <- function(value) {
  out <- format(value, digits = 10)
  if (as.numeric(out) %in% c(0, 1) && as.numeric(out) != value) {
    out <- format(value, digits = 17)
  }
  out
}

# The parameters held at a bound, named as in the table and with the bound, and
# what to do about them: by the verb, with the bound in table units, where the
# fit has a configuration that names every one; else by the map, with the
# engine's values.
.opal_estimates_bound_text <- function(fit, cfg, ctx, table, par, held, count, not_pd,
                                       gradient) {
  names <- .opal_expand_parameter_names(names(par))[held]
  # The side opal_check() names: its own record's, else by the gradient.
  side <- if (is.data.frame(at <- .opal_estimates_record(fit)$metrics$at_bounds)) {
    at$bound[match(names, at$parameter)]
  } else ifelse(as.vector(gradient)[held] > 0, "lower", "upper")
  lower <- rep_len(as.numeric(fit$bounds$lower), length(par))[held]
  upper <- rep_len(as.numeric(fit$bounds$upper), length(par))[held]
  bound <- ifelse(side == "upper", upper, lower)
  row <- match(names, table$engine_name)
  label <- table$label[row]
  label <- ifelse(is.na(label) | label == names, names, sprintf("%s (%s)", label, names))
  # The table of the same model with these parameters at their bounds, for the
  # bounds in table units.
  configured <- !is.null(cfg) || !is.null(fit$configuration$setup)
  units <- if (configured) {
    moved <- par
    moved[held] <- bound
    tryCatch(suppressWarnings(.opal_estimates_table(
      cfg, moved, stats::setNames(rep(NA_real_, length(par)), names(par)), fit, ctx)),
      error = function(e) NULL)
  }
  j <- match(names, units$engine_name)
  verb <- configured && !anyNA(j) && all(units$label[j] != names)
  value <- if (verb) {
    paste0("init = ", vapply(units$estimate[j], .opal_estimates_format_bound, character(1)),
           ifelse(is.na(units$unit[j]), "", paste0(", in ", units$unit[j])))
  } else paste("engine value", vapply(bound, format, character(1), digits = 10))
  # What names one element of a vector to the verb.
  year <- table$year[row]
  key <- ifelse(!is.na(year),
                paste0("; years = ", year, ifelse(is.na(table$step_in_year[row]), "", paste0(
                  ", step_in_year = ", table$step_in_year[row]))),
                ifelse(!is.na(table$age[row]), paste0("; index = ", table$index[row]), ""))
  if (verb) value <- paste0(value, key)
  # An estimate shared by several rows is fixed by fixing every one of them.
  shared <- table$shared[row]
  # That of a whole year is one row, whatever steps have it: of the names only those of other years.
  whole <- !is.na(year) & is.na(table$step_in_year[row])
  shared[whole] <- vapply(strsplit(shared[whole], "; ", fixed = TRUE), function(x) {
    x <- x[!grepl(", step [0-9]+\\]", x)]
    if (!length(x) || anyNA(x)) NA_character_ else paste(x, collapse = "; ")
  }, "")
  value <- paste0(value, ifelse(is.na(shared), "",
                                paste0("; shared with ", shared, ", to be fixed with it")))
  n <- length(names)
  shown <- seq_len(min(n, 5L))
  where <- paste(sprintf("%s at its %s bound (%s)", label, side, value)[shown], collapse = ", ")
  if (n > 5L) where <- paste0(where, " and ", n - 5L, " more")
  one <- n == 1L
  advice <- if (all(held) && !length(fit$random)) {
    "No other parameter is estimated, so there is no other standard error to get."
  } else if (all(held)) {
    paste("No fixed effect would be left after fixing", if (one) "it," else "them,",
          "and opal_fit() cannot refit a model without a fixed effect.")
  } else {
    paste0(
      "Fix ", if (one) "it at its bound" else "each at its bound", " and refit: ",
      if (verb) {
        paste0("parameter_values(..., init = <the bound>, estimate = FALSE), with the keys shown",
               # The configuration of the new engine has every change in it.
               if (!.opal_is_v7(fit)) "; repeat the changes you made with opal_update()")
      } else {
        paste0("opal_update() with parameters = fit$fit$parameters, a map made with factor() ",
               "that has NA there (`name[k]` is the k-th free element, or map level, of ",
               "`name`) and bounds = lapply(fit$bounds, function(b) unname(b)[-",
               .opal_deparse_positions(which(held)), "])")
      },
      if (not_pd) "; then check the refit with opal_check()." else {
        paste0("; the standard errors of the others are then valid, given the fixed value",
               if (one) "." else "s.")
      })
  }
  paste0(
    "opal_estimates(): ", if (one) "a parameter is" else "parameters are",
    " held at a bound: ", where, ". The fit is not at an interior optimum. ", count, " ",
    advice, " The `at_bound` column marks ", if (one) "it." else "them.")
}

# Was `sdreport` made at the fit's estimates `par` of the same parameters, with
# the same values of those not estimated and, with random effects, at the fit's
# modes of them (kept in `last_par_best`)?
.opal_sdreport_matches <- function(sdreport, fit, par) {
  same <- function(x, y, tolerance) {
    length(x) == length(y) &&
      isTRUE(all(abs(unname(x) - unname(y)) <= tolerance * pmax(1, abs(unname(y)))))
  }
  named <- function(x, y) !length(y) || identical(names(x), names(y))
  if (!named(sdreport$par.fixed, par) || !same(sdreport$par.fixed, par, 1e-8)) return(FALSE)
  if (!.opal_sdreport_same_fixed(sdreport, fit)) return(FALSE)
  best <- fit$fit$last_par_best
  if (!length(fit$random) || is.null(names(best))) return(TRUE)
  modes <- best[names(best) %in% fit$random]
  named(sdreport$par.random, modes) && same(sdreport$par.random, modes, 1e-6)
}

# The values that are not estimated, where the sdreport holds them (in the
# parameter list of its environment, each mapped block's full values with the
# fixed elements marked -1).
.opal_sdreport_same_fixed <- function(sdreport, fit) {
  have <- if (is.environment(sdreport$env)) sdreport$env$parameters
  want <- fit$fit$parameters
  if (!is.list(have) || is.null(want)) return(TRUE)
  if (!setequal(names(have), names(want))) return(FALSE)
  for (name in names(have)) {
    map <- attr(have[[name]], "map")
    if (is.null(map)) next
    full <- attr(have[[name]], "shape")
    if (length(full) != length(want[[name]])) return(FALSE)
    fixed <- which(map < 0)
    if (!isTRUE(all.equal(as.numeric(full[fixed]), as.numeric(want[[name]][fixed]),
                          tolerance = 1e-8))) {
      return(FALSE)
    }
  }
  TRUE
}

# The sdreport at the fit's own estimates. The cached objective may hold another
# point that a user evaluated, which sdreport() would start from; it starts from
# the fit's instead, and the objective's record of points is left as it was.
# It gets opal_check()'s Hessian (exact for fixed effects; sdreport() would
# differentiate numerically), so that both judge one matrix (#388); the matrix
# is kept on the result for that test. A Hessian that cannot be computed is an
# error: sdreport() would put a numerical one in its place.
.opal_estimates_sdreport <- function(fit) {
  par <- fit$fit$opt$par
  .opal_at_fit(fit, function(obj) {
    # That of opal_check() where the fit has kept it.
    hessian <- if (.opal_hessian_current(fit)) fit$fit$hessian$hessian else if (length(par)) {
      tryCatch(as.matrix(.opal_fit_hessian(obj, par)), error = function(e) {
        class(e) <- c("opal_no_hessian", class(e))
        stop(e)
      })
    }
    # The reported quantities are not read here.
    report <- RTMB::sdreport(obj, par.fixed = par, hessian.fixed = hessian,
                             skip.delta.method = TRUE)
    attr(report, "opal_hessian") <- hessian
    report
  })
}

# Calls `f` with the fit's objective, started at the fit's modes of the random
# effects, and leaves the objective's record of points as it was.
.opal_at_fit <- function(fit, f) {
  obj <- opal_rtmb(fit)
  env <- obj$env
  slots <- c("last.par", "last.par1", "last.par2", "last.par.ok", "last.par.best", "value.best")
  slots <- slots[vapply(slots, exists, logical(1), envir = env, inherits = FALSE)]
  held <- mget(slots, envir = env)
  on.exit(list2env(held, envir = env))
  if (!is.null(fit$fit$last_par_best)) {
    # As .opal_runtime_reset_random(): an inner solve may start from any of them.
    for (slot in intersect(slots, c("last.par", "last.par1", "last.par2", "last.par.best"))) {
      assign(slot, fit$fit$last_par_best, envir = env)
    }
  }
  f(obj)
}

# The table behind opal_estimates(): `par` estimated engine parameters (named
# as opt$par; those not given keep the fit's values, with no standard error),
# `se` their standard errors, `random_se` those of the random effects (in
# block, then map level order).
.opal_estimates_table <- function(cfg, par, se, fit, ctx = NULL, random_se = NULL,
                                  sdreport = NULL) {
  if (is.null(ctx)) ctx <- .opal_estimates_context(cfg, fit)
  # A `cfg` whose shared selectivity versions the fit's map no longer shares
  # (opal_update(map =)) does not name the selectivity, as without `cfg`.
  sel <- if (!is.null(cfg) && is.null(.opal_sel_recorded_versions(fit, ctx$sel_version))) {
    NULL
  } else ctx
  names_ctx <- .opal_names_context(fit, sel, cfg)
  elements <- .opal_fit_elements(fit, names_ctx)
  rows <- if (is.null(elements)) NULL else .opal_estimate_rows(elements)
  if (is.null(rows) || !nrow(rows)) return(.opal_estimates_empty())
  fixed <- which(!rows$random)
  # The fixed-effect values and standard errors are opt$par's own, matched by
  # opt$par's names (`name[i]` where a name repeats).
  given <- match(rows$engine_name[fixed], .opal_expand_parameter_names(names(par)))
  rows$value[fixed[!is.na(given)]] <- unname(par)[given[!is.na(given)]]
  row_se <- rep(NA_real_, nrow(rows))
  row_se[fixed] <- unname(se)[given]
  if (length(random_se) == sum(rows$random)) row_se[rows$random] <- random_se
  table <- .opal_table_values(rows, names_ctx$dt)
  row_se <- row_se * abs(table$slope)
  row_se[!is.finite(row_se)] <- NA_real_
  at_bound <- rep(NA, nrow(rows))
  at_bound[fixed] <- .opal_estimates_at_bound(fit, fit$fit$opt$par, sdreport)[
    match(rows$engine_name[fixed], .opal_expand_parameter_names(names(fit$fit$opt$par)))]
  method <- table$method
  method[is.na(row_se)] <- NA_character_
  data.frame(label = rows$label, quantity = rows$quantity, parameter = rows$parameter,
             version = rows$version, target = rows$target, group = rows$group,
             index = rows$index, slot = rows$slot, year = rows$year,
             step_in_year = rows$step_in_year, age = rows$age, unit = rows$unit,
             estimate = table$estimate, se = row_se, se_method = method,
             effect = ifelse(rows$random, "random", "fixed"), shared = rows$shared,
             at_bound = at_bound, origin = rows$origin, engine_name = rows$engine_name,
             stringsAsFactors = FALSE)
}

# Which fixed effects are held at a bound, by opal's one rule (.opal_kkt_held(),
# that of metrics$at_bounds): the current fit check's list, else the gradient of
# the `sdreport` made at these parameters. NA where neither exists; the model is
# not evaluated for this.
.opal_estimates_at_bound <- function(fit, par, sdreport = NULL) {
  record <- fit$validation$fit
  if (!is.null(record) && is.data.frame(record$metrics$at_bounds) &&
      .opal_validation_current(fit, "fit")) {
    return(.opal_expand_parameter_names(names(par)) %in% record$metrics$at_bounds$parameter)
  }
  gradient <- as.vector(sdreport$gradient.fixed)
  if (length(gradient) != length(par) ||
      !isTRUE(all.equal(unname(sdreport$par.fixed), unname(par), tolerance = 1e-6))) {
    return(rep(NA, length(par)))
  }
  .opal_kkt_held(par, gradient, fit$bounds$lower, fit$bounds$upper)
}

.opal_estimates_empty <- function() {
  data.frame(label = character(), quantity = character(), parameter = character(),
             version = character(), target = character(), group = character(),
             index = integer(), slot = character(), year = integer(), step_in_year = integer(),
             age = numeric(), unit = character(), estimate = numeric(), se = numeric(),
             se_method = character(), effect = character(), shared = character(),
             at_bound = logical(), origin = character(), engine_name = character(),
             stringsAsFactors = FALSE)
}

# The configuration must be the fit's: the same fleets, selectivity forms,
# bases and grids, else the slots would be named and converted wrongly
# (`estimates_config`). Taking them from the fit waits for #342's metadata.
.opal_estimates_check <- function(cfg, ctx, fit) {
  data <- .opal_data_of(fit)
  fail <- function(what) {
    .opal_abort("estimates_config", sprintf(
      "opal_estimates(): `cfg` is not the configuration of this fit (%s).", what))
  }
  if (!identical(as.integer(length(ctx$fleets)), as.integer(data$n_fishery))) {
    fail(sprintf("%d fleets in `cfg`, %d in the fit", length(ctx$fleets),
                 as.integer(data$n_fishery)))
  }
  # The names need the fit's dimensions: its steps, indices and age classes.
  s <- fit$configuration$setup
  if (!is.null(cfg)) {
    if (!is.null(data$n_year) && nrow(cfg$calendar) != data$n_year) {
      fail(sprintf("%d model steps in `cfg`, %d in the fit", nrow(cfg$calendar),
                   as.integer(data$n_year)))
    }
    cpue <- data$cpue_data
    n_index <- if (NROW(cpue)) {
      max(c(data$n_index, cpue$index, length(fit$parameters$log_cpue_q), 1L))
    } else data$n_index %||% 0L
    if (NROW(ctx$index_split) != n_index) {
      fail(sprintf("%d indices in `cfg`, %d in the fit", NROW(ctx$index_split),
                   as.integer(n_index)))
    }
    if (length(ctx$n_age) != 1L || length(ctx$min_age) != 1L) {
      fail("`cfg` has no age classes (n_age and min_age)")
    }
    if (!is.null(data$n_age) && ctx$n_age != data$n_age) {
      fail(sprintf("%d age classes in `cfg`, %d in the fit", as.integer(ctx$n_age),
                   as.integer(data$n_age)))
    }
    # The engine's ages are seq(min_age %||% 1, length n_age).
    fit_ages <- seq(data$min_age %||% 1L, by = 1, length.out = data$n_age %||% ctx$n_age)
    cfg_ages <- seq(ctx$min_age, by = 1, length.out = ctx$n_age)
    if (!isTRUE(all.equal(as.numeric(fit_ages), as.numeric(cfg_ages)))) {
      fail(if (is.null(s$dt)) {
        "the age classes differ (the fit does not record dt, so check it yourself)"
      } else "the age classes differ")
    }
    if (!identical(as.integer(data$k_mult_ages), as.integer(round(as.numeric(ctx$k_mult_ages))))) {
      fail("the ages of the growth_k_multiplier values differ")
    }
    # Each index observation of the fit, at its step and catchability version,
    # must be one of `cfg`'s (a fit may have had observations removed).
    if (NROW(cpue) && !is.null(cpue$ts)) {
      own <- tryCatch(.opal_adapter_cpue(cfg, ctx),
                      opal_condition = function(e) fail(conditionMessage(e)))
      pairs <- function(d) paste(d$index %||% rep(1L, nrow(d)), d$ts)
      if (!all(pairs(cpue) %in% pairs(own))) {
        fail("the index observations or their catchability periods differ")
      }
    }
    if (!is.null(s$index_versions) &&
        !identical(as.character(s$index_versions), as.character(ctx$index_split$version))) {
      fail("the catchability versions differ from the fit's record")
    }
    for (name in c("first_year", "year_start_month", "length_units", "mass_units",
                   "count_units")) {
      if (is.null(s[[name]])) next
      value <- .opal_setting(cfg, name)
      if (!identical(as.character(s[[name]]), as.character(value))) {
        fail(sprintf("%s: '%s' in `cfg` and '%s' in the fit's record", gsub("_", " ", name),
                     format(value), format(s[[name]])))
      }
    }
  }
  # What the fit recorded of its configuration (opal_obj(opal_setup(cfg)); absent for older
  # fits): the fleets and dt, which the engine's data do not carry.
  if (!is.null(s$fleets) && !identical(as.character(s$fleets), as.character(ctx$fleets))) {
    fail("the fleets differ from the fit's record")
  }
  if (!is.null(cfg) && !is.null(s$index_names) && !identical(
    as.character(s$index_names),
    as.character(.opal_plot_tables(cfg, ctx$sel_version)$index_names))) {
    fail("the indices differ from the fit's record")
  }
  if (!is.null(s$dt) && !isTRUE(all.equal(as.numeric(s$dt), as.numeric(ctx$dt)))) {
    fail(sprintf("dt is %s in `cfg` and %s in the fit's record", format(ctx$dt), format(s$dt)))
  }
  forms <- tryCatch(.opal_option_names(data$sel_type_f, "sel_type_f", "opal_estimates",
                                       "sel_type_f", warn = FALSE), error = function(e) NULL)
  if (!is.null(forms) && !identical(unname(as.character(forms)), unname(ctx$sel_form))) {
    fail("the selectivity forms differ")
  }
  basis <- data$sel_basis_f %||% rep(1L, length(ctx$fleets))
  if (!identical(unname(ifelse(rep_len(basis, length(ctx$fleets)) == 2, "selectivity_age",
                               "selectivity_length")), unname(ctx$sel_quantity))) {
    fail("the length and age selectivity of the fleets differ")
  }
  if (any(ctx$sel_quantity == "selectivity_length") && !is.null(cfg)) {
    mids <- .opal_grid_mids(cfg)
    if (is.null(mids) || length(mids) != length(data$len_mid) ||
        !isTRUE(all.equal(unname(mids), unname(data$len_mid), tolerance = 1e-8))) {
      fail("the length bins differ")
    }
  }
  invisible(NULL)
}

# The context of a fit's selectivity: from `cfg` when given (checked against the fit and,
# when the fit has a record, against its versions), else from the fit's own record and
# data (#342's `configuration$setup`, plus the engine's forms and grids); NULL when there
# is no cfg and no record, so only engine labels exist; and for a fit of the new engine, which
# is named by its own configuration (.opal_names_context()).
.opal_estimates_context <- function(cfg, fit) {
  if (.opal_is_v7(fit)) return(NULL)
  if (!is.null(cfg)) {
    # A configuration the engine cannot run (time-varying selectivity, both components
    # active, ...) is not the fit's configuration either.
    ctx <- tryCatch(.opal_adapter_context(cfg), opal_condition = function(e) {
      .opal_abort("estimates_config", sprintf(
        "opal_estimates(): `cfg` is not the configuration of this fit (%s).", conditionMessage(e)))
    })
    .opal_estimates_check(cfg, ctx, fit)
    recorded <- .opal_sel_recorded_versions(fit)
    if (!is.null(recorded) && !identical(unname(recorded), unname(ctx$sel_version))) {
      .opal_abort("estimates_config", paste0(
        "opal_estimates(): `cfg` is not the configuration of this fit (the selectivity ",
        "versions differ from the fit's record)."))
    }
    return(ctx)
  }
  .opal_sel_fit_context(fit)
}

# The selectivity versions a fit recorded (one per fleet), or NULL when it has none or they
# cannot be trusted: opal_update(map =, parameters =) can change what the fleets share after
# the record was made, and fleets that name one version must still share their map row and
# fixed values (a profile fixes shared elements together, so it keeps them).
.opal_sel_recorded_versions <- function(fit, v = fit$configuration$setup$sel_versions) {
  if (is.null(v)) return(NULL)
  v <- as.character(v)
  shared <- which(duplicated(v) | duplicated(v, fromLast = TRUE))
  if (!length(shared)) return(v)
  n <- length(v)
  map <- fit$map$par_sel
  if (is.null(map)) return(NULL)
  map <- matrix(as.integer(map), nrow = n)
  start <- fit$parameters$par_sel
  start <- if (is.matrix(start) && nrow(start) == n) start else NULL
  for (name in unique(v[shared])) {
    f <- which(v == name)
    for (g in f[-1L]) {
      if (!identical(is.na(map[g, ]), is.na(map[f[1L], ])) ||
          !identical(map[g, ], map[f[1L], ])) return(NULL)
      fixed <- is.na(map[g, ])
      if (!is.null(start) && !isTRUE(all.equal(start[g, fixed], start[f[1L], fixed]))) return(NULL)
    }
  }
  v
}

# The same fields from a fit: forms from `sel_type_f`, the basis from `sel_basis_f`, the
# length grid from `len_mid`, the age grid from `min_age`, `n_age` and the recorded `dt`.
.opal_sel_fit_context <- function(fit) {
  s <- fit$configuration$setup
  versions <- .opal_sel_recorded_versions(fit)
  if (is.null(versions)) return(NULL)
  data <- .opal_data_of(fit)
  if (is.null(data$n_fishery)) return(NULL)
  n <- as.integer(data$n_fishery)
  forms <- tryCatch(as.character(.opal_option_names(data$sel_type_f, "sel_type_f", "opal_estimates",
                                                    "sel_type_f", warn = FALSE)),
                    error = function(e) NULL)
  if (is.null(forms) || length(versions) != n) return(NULL)
  basis <- rep_len(data$sel_basis_f %||% rep(1L, n), n)
  quantity <- ifelse(basis == 2, "selectivity_age", "selectivity_length")
  length_grid <- if (length(data$len_mid) > 1L) {
    .opal_sel_grid_of(as.numeric(data$len_mid), s$length_units %||% "cm", 1)
  }
  age_grid <- if (!is.null(data$n_age) && data$n_age > 1L && !is.null(s$dt)) {
    min_age <- data$min_age %||% 1L
    .opal_sel_grid_of((min_age + seq_len(data$n_age) - 1) * s$dt, "yr", s$dt)
  }
  list(fleets = s$fleets, sel_quantity = quantity, sel_version = versions,
       sel_form = forms, sel_grids = list(selectivity_length = length_grid,
                                          selectivity_age = age_grid),
       n_age = data$n_age, min_age = data$min_age %||% 1L)
}

# The names of the parameters at their bounds for summary(): an element reads
# "<label> <value> <unit> (<engine name>)", its value in table units; one that
# cannot be named is unchanged. Without a record it returns the names as they are.
.opal_sel_label_bounds <- function(x, at_bounds) {
  if (!length(at_bounds) || is.null(x$configuration$setup)) return(at_bounds)
  par <- x$fit$opt$par
  e <- tryCatch(suppressWarnings(suppressMessages(
    .opal_estimates_table(NULL, par, stats::setNames(rep(NA_real_, length(par)), names(par)), x))),
    error = function(err) NULL)
  if (is.null(e)) return(at_bounds)
  e <- e[e$effect == "fixed", , drop = FALSE]
  vapply(at_bounds, function(name) {
    i <- match(name, e$engine_name)
    if (is.na(i) || is.na(e$parameter[i])) return(name)
    sprintf("%s %s%s (%s)", e$label[i], format(signif(e$estimate[i], 4)),
            if (is.na(e$unit[i])) "" else paste0(" ", e$unit[i]), name)
  }, character(1), USE.NAMES = FALSE)
}
