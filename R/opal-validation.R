# Diagnostic contract is independent of the numerical model contract.
.opal_validation_version <- "opal_validation_v3"

.opal_validation_current <- function(x, scope) {
  record <- x$validation[[scope]]
  !is.null(record) && identical(record$version, .opal_validation_version) &&
    identical(record$identity, .opal_check_identity(x, scope)) &&
    .opal_obj_hash_matches(record$payload_id, record[setdiff(names(record), "payload_id")])
}

#' Diagnose biological feasibility of an Opal model
#'
#' Checks the initial-equilibrium and harvest penalties, population states,
#' biological inputs, catch reconstruction, and derived depletion. A numerical
#' optimum alone does not imply that these checks pass.
#' @param x A configured or fitted `opal_obj`.
#' @param penalty_tolerance Maximum allowed positive continuation penalty.
#' @param catch_tolerance Maximum catch error divided by `pmax(1, observed)`.
#' @return A list with `passes`, named logical `checks`, numerical `metrics`,
#'   `warnings` (character; messages about invalid observed catch, some of which
#'   fail the check as the text says) and `invalid_catch` (a data frame of the
#'   invalid observed catch cells, with `kind`).
#' @details Zero abundance is allowed, but unfished spawning output must be
#'   positive. Catch is conditioned on, so its difference is a reconstruction
#'   check, not an observation residual. Checks use the reported, draw-specific
#'   biology. They do not assess identifiability or scientific model adequacy.
#'
#'   Invalid observed catch is reported by cell (`invalid_catch`: fleet, year,
#'   season, step, value, kind). The model removes catch only where it is
#'   positive, so a negative value (such as MFCL's missing-catch code `-1`)
#'   is removed as zero; it also lowers its fleet's total catch, and a fleet
#'   whose total is zero or less is predicted without its catch. A negative
#'   value only warns when setting the fleet's negative cells to 0 would not
#'   change that (`kind = "negative"`). When it would (the fleet's positive
#'   catch is positive but its total is not), the model differs from the one
#'   with zeros, and `catch_observations_valid` fails
#'   (`kind = "negative-changes-fleet"`). NA, NaN and infinite values (also a logical or other non-numeric array, whose
#'   cells are all NA) cannot be evaluated and fail it too; [opal_obj()] and
#'   [opal_update()] reject them with an error of class
#'   `opal_data_catch_invalid`, so the check meets them only in a stored or
#'   hand-edited object. `year` and `season` in `invalid_catch` are 1-based
#'   indices into `catch_obs_ysf`. `max_relative_catch_error` compares the
#'   finite non-negative cells with the prediction, and the negative cells (of
#'   either kind) with 0, the catch the model removes there; it is `Inf`
#'   only when no cell can be compared.
#'
#'   When the objective or gradient at the start of a fixed-effects model is
#'   not finite (a random-effect start that fails still stops with its own
#'   explanation), the result has
#'   `passes = FALSE`, the check `start_finite` failing and `start`, a
#'   character vector that says why (the lines that the error of [opal_fit()]
#'   carries: the terms that are not finite, the first step whose fleets'
#'   catches together exceed the vulnerable biomass, and the `B0` start).
#'
#'   A model set up with `opal_setup(engine = "event_walk")` has the same checks
#'   and tolerances. Some read something else there. `initial_equilibrium` is
#'   the penalty on the initial state alone and `harvest_penalty` that on the
#'   catches alone, so that a problem of the initial state fails one of them.
#'   `harvest` and `max_harvest` are the largest harvest rate at age before the
#'   factor that keeps it below 1. `catch_reconstruction` is the catch that this
#'   factor and a fleet with almost no fish leave, so it can fail where opal
#'   0.2.0 took more fish than there were. Two sound fits can fail too. A fleet
#'   that finds less than about 1 unit of vulnerable stock always leaves a small
#'   part of its catch. And from a harvest rate at age of about 0.992 up, the
#'   penalty that keeps the rate below 1 is above `penalty_tolerance`.
#'   `catch_observations_valid` is always `TRUE`: [opal_setup()] refuses such a
#'   catch.
#' @family assessment diagnostics
#' @export
opal_diagnose <- function(x, penalty_tolerance = 1e-10, catch_tolerance = 1e-6) {
  # Invalid tolerances stop here, whatever the start.
  .opal_diagnose_tolerances(penalty_tolerance, catch_tolerance)
  object <- tryCatch(opal_rtmb(x, fresh = TRUE), opal_start_not_finite = function(e) e)
  if (inherits(object, "opal_start_not_finite")) {
    return(.opal_diagnose_start(x, penalty_tolerance, catch_tolerance))
  }
  .opal_model_diagnosis(x, object, object$env$last.par.best, penalty_tolerance,
                        catch_tolerance)$biology
}

# The biology checks of `x` at `p`, all values of its runtime `object`, by the engine of `x`,
# and whether the numbers at age are finite and not negative. `parameters` is `p` as a list.
.opal_model_diagnosis <- function(x, object, p, penalty_tolerance, catch_tolerance,
                                  parameters = object$env$parList(par = p)) {
  if (.opal_is_v7(x)) {
    inputs <- .opal_object_inputs(x)
    pass <- .opal_numeric_pass(parameters, inputs)
    numbers <- pass$numbers
    biology <- .opal_diagnose_pass(pass, parameters, inputs, penalty_tolerance, catch_tolerance)
  } else {
    report <- object$report(p)
    numbers <- report$number_ysa
    biology <- .opal_diagnose_report(.opal_data_of(x), parameters, report, penalty_tolerance,
                                     catch_tolerance)
  }
  list(valid_population = all(is.finite(numbers)) && all(numbers >= 0), biology = biology)
}

.opal_diagnose_tolerances <- function(penalty_tolerance, catch_tolerance) {
  tolerance <- c(penalty_tolerance, catch_tolerance)
  if (length(tolerance) != 2L || any(!is.finite(tolerance)) || any(tolerance < 0)) {
    stop("Biological tolerances must be non-negative finite scalars.", call. = FALSE)
  }
  invisible(NULL)
}

# The diagnosis of a start that is not finite (#347): the usual list with
# `passes = FALSE`, the check `start_finite` failing and `start`, the lines
# that say why (those the error of opal_fit() carries). The checks come from
# the report at the start, evaluated as the lines are (the composition
# likelihoods as multinomial when the report fails under the Dirichlet-
# multinomial: no check reads them). When no report can be evaluated, the
# checks of the observed catch, which need only the data, are still given.
.opal_diagnose_start <- function(x, penalty_tolerance, catch_tolerance) {
  runtime <- .opal_obj_make_runtime(x, check = FALSE)
  evaluated <- .opal_start_report(runtime, x)
  v7 <- .opal_is_v7(x)
  value <- tryCatch(suppressWarnings(runtime$fn(runtime$par)), error = function(e) NA_real_)
  gradient <- tryCatch(suppressWarnings(runtime$gr(runtime$par)), error = function(e) NULL)
  lines <- .opal_start_findings(runtime, x, value, gradient, evaluated)
  result <- if (v7 && is.list(evaluated$report)) {
    .opal_diagnose_pass(evaluated$report, x$parameters, x[["engine_inputs"]],
                        penalty_tolerance, catch_tolerance)
  } else if (is.list(evaluated$report)) {
    used <- evaluated$runtime
    suppressWarnings(.opal_diagnose_report(.opal_data_of(x), used$env$parList(par = used$env$last.par.best),
                                           evaluated$report, penalty_tolerance, catch_tolerance))
  } else {
    # The new engine's setup has refused catch that is not finite or negative.
    issues <- if (v7) .opal_no_catch_issues() else
      .opal_catch_observation_issues(.opal_data_of(x)$catch_obs_ysf)
    list(passes = FALSE, checks = c(catch_observations_valid = !any(issues$kind != "negative")),
         warnings = .opal_catch_observation_warning(issues), invalid_catch = issues,
         metrics = list())
  }
  result$checks <- c(start_finite = FALSE, result$checks)
  result$passes <- FALSE
  result$start <- lines
  result
}

# The checks of a model of opal 0.2.0's engine, from its report.
.opal_diagnose_report <- function(data, parameters, report,
                                  penalty_tolerance = 1e-10, catch_tolerance = 1e-6) {
  .opal_diagnose_tolerances(penalty_tolerance, catch_tolerance)
  issues <- .opal_catch_observation_issues(data$catch_obs_ysf)
  .opal_diagnosis(list(
    initial_penalty = report$lp_init_penalty, harvest_penalty = report$lp_penalty,
    population = list(report$number_ysa, report$number0_ysa), mortality = report$M_a,
    maturity = report$maturity_a, spawning_potential = report$spawning_potential_a,
    weight = report$weight_fya_mod, selectivity = report$sel_fya,
    steepness = exp(parameters$log_h), recruitment = list(report$R0, report$sigma_r),
    spawning_output = report$spawning_biomass_y,
    unfished_spawning_output = list(report$B0, report$spawning_biomass0_y),
    harvest_rate = report$hrate_ysa,
    depletion = list(report$static_depletion_y, report$dynamic_depletion_y),
    catch_error = .opal_report_catch_error(data$catch_obs_ysf, report$catch_pred_ysf, issues)),
    issues, penalty_tolerance, catch_tolerance)
}

# Whether `z` is a value to judge: numbers, all finite, and not negative (or above 0).
.opal_valid_values <- function(z, positive = FALSE) {
  is.numeric(z) && length(z) > 0L && all(is.finite(z)) &&
    all(if (positive) z > 0 else z >= 0)
}

# The checks and the metrics of a model of either engine, from the quantities `v` that the
# engine's caller makes, and `issues`, what is wrong with the observed catch.
.opal_diagnosis <- function(v, issues, penalty_tolerance, catch_tolerance) {
  valid <- .opal_valid_values
  each <- function(values, ...) all(vapply(values, valid, NA, ...))
  checks <- c(
    initial_equilibrium = valid(v$initial_penalty) && v$initial_penalty <= penalty_tolerance,
    harvest_penalty = valid(v$harvest_penalty) && v$harvest_penalty <= penalty_tolerance,
    population = each(v$population),
    mortality = valid(v$mortality),
    maturity = valid(v$maturity) && all(v$maturity <= 1),
    spawning_potential = valid(v$spawning_potential) && any(v$spawning_potential > 0),
    weight = valid(v$weight),
    selectivity = valid(v$selectivity) && all(v$selectivity <= 1 + 1e-10),
    steepness = valid(v$steepness) && all(v$steepness > 0.2 & v$steepness <= 1),
    recruitment = each(v$recruitment, positive = TRUE),
    spawning_output = valid(v$spawning_output) &&
      each(v$unfished_spawning_output, positive = TRUE),
    harvest = valid(v$harvest_rate) && all(v$harvest_rate <= 1),
    depletion = each(v$depletion),
    # A negative cell that leaves its fleet's catch status as it is only warns;
    # one that changes it, NA, NaN and Inf fail catch_observations_valid.
    catch_observations_valid = !any(issues$kind != "negative"),
    catch_reconstruction = is.finite(v$catch_error) && v$catch_error <= catch_tolerance)
  list(passes = all(checks), checks = checks,
    warnings = .opal_catch_observation_warning(issues),
    invalid_catch = issues, metrics = list(
    initial_penalty = v$initial_penalty, total_penalty = v$harvest_penalty,
    max_harvest = if (valid(v$harvest_rate)) max(v$harvest_rate) else NA_real_,
    max_relative_catch_error = v$catch_error))
}

# The largest relative error of the predicted catch. Catch reconstruction is
# judged on the valid observed cells only (finite and non-negative), so one
# invalid cell is reported by name in `issues` and does not turn the maximum
# error into Inf. Without a valid cell it stays Inf.
.opal_report_catch_error <- function(catch_obs_ysf, catch_pred_ysf, issues) {
  obs <- .opal_catch_numeric(catch_obs_ysf)
  if (!identical(dim(catch_pred_ysf), dim(obs))) return(Inf)
  # The model removes catch only where it is > 0: a negative cell (kind
  # "negative" or "negative-changes-fleet") is compared with 0 (a positive
  # or NaN prediction there fails). The second kind fails
  # `catch_observations_valid` through its fleet's treatment, not here.
  target <- obs
  neg <- issues[issues$kind %in% c("negative", "negative-changes-fleet"), , drop = FALSE]
  if (nrow(neg)) target[cbind(neg$year, neg$season, neg$fleet)] <- 0
  ok <- is.finite(target) & target >= 0
  if (!any(ok) || !.opal_valid_values(catch_pred_ysf[ok])) return(Inf)
  max(abs(catch_pred_ysf[ok] - target[ok]) / pmax(1, target[ok]))
}

# The table of .opal_catch_observation_issues() for catch with nothing wrong.
.opal_no_catch_issues <- function() .opal_catch_observation_issues(array(0, c(1L, 1L, 1L)))

# The catch array as numbers: a logical array (such as array(NA, dim)) is
# converted, any other non-numeric array has no usable cell (all NA).
.opal_catch_numeric <- function(x) {
  if (is.numeric(x) || is.null(dim(x))) return(x)
  if (is.logical(x)) {
    storage.mode(x) <- "double"
    return(x)
  }
  array(NA_real_, dim(x))
}

# "fleet f, year y, season s, step t: value" for up to `n` cells, then
# " and k more": one format in the warnings and in the error.
.opal_catch_cells <- function(d, n = 10L) {
  shown <- utils::head(d, n)
  paste0(paste(sprintf("fleet %d, year %d, season %d, step %d: %s", shown$fleet,
    shown$year, shown$season, shown$step, format(shown$value, trim = TRUE)), collapse = "; "),
    if (nrow(d) > nrow(shown)) sprintf(" and %d more", nrow(d) - nrow(shown)) else "")
}

# Invalid cells of the observed catch array (year x season x fleet): negative,
# NA, NaN or infinite. `step` counts seasons from the start, as the engine
# loops over them. The engine (R/dynamics.R) removes catch only where
# `catch_obs_ysf > 0`, so a negative cell is fished as zero. It still lowers
# the fleet's total, which decides (R/model.R) whether a fleet with
# `sum(catch) <= 0` has catch-based compositions. Kinds:
# * "negative": setting the fleet's negatives to 0 leaves that decision as it is
#   (warns only);
# * "negative-changes-fleet": the negatives flip it (`sum(pmax(x, 0)) > 0` but
#   `sum(x) <= 0`), so the model is not the one with zeros (fails);
# * "non-finite": NA and NaN stop the evaluation ("missing value where
#   TRUE/FALSE needed") and Inf makes the objective non-finite (fails).
.opal_catch_observation_issues <- function(catch_obs_ysf) {
  empty <- data.frame(fleet = integer(), year = integer(), season = integer(),
                      step = integer(), value = numeric(), kind = character(),
                      stringsAsFactors = FALSE)
  if (length(dim(catch_obs_ysf)) != 3L) return(empty)
  catch_obs_ysf <- .opal_catch_numeric(catch_obs_ysf)
  bad <- which(!is.finite(catch_obs_ysf) | catch_obs_ysf < 0, arr.ind = TRUE)
  if (!nrow(bad)) return(empty)
  value <- catch_obs_ysf[bad]
  kind <- ifelse(is.finite(value), "negative", "non-finite")
  for (f in unique(bad[kind == "negative", 3L])) {
    x <- catch_obs_ysf[, , f]
    x <- x[is.finite(x)]
    if (sum(pmax(x, 0)) > 0 && sum(x) <= 0) {
      kind[bad[, 3L] == f & kind == "negative"] <- "negative-changes-fleet"
    }
  }
  out <- data.frame(fleet = bad[, 3L], year = bad[, 1L], season = bad[, 2L],
    step = (bad[, 1L] - 1L) * dim(catch_obs_ysf)[2L] + bad[, 2L], value = value,
    kind = kind, stringsAsFactors = FALSE)
  out <- out[order(out$fleet, out$step), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Messages about invalid observed catch, one per kind present (character(0)
# when there is none). The first is a warning only; the others say that the
# check fails and why.
.opal_catch_observation_warning <- function(issues) {
  cells <- .opal_catch_cells
  n_cells <- function(d) sprintf("%d %s", nrow(d), if (nrow(d) == 1L) "cell" else "cells")
  out <- character()
  d <- issues[issues$kind == "negative", , drop = FALSE]
  if (nrow(d)) {
    out <- c(out, paste0("Observed catch is negative in ", n_cells(d), ": ", cells(d), ". ",
      if (any(d$value == -1)) "-1 is MFCL's missing-catch code. " else "",
      "The model removes catch only where it is > 0, and setting ", if (nrow(d) == 1L) "this cell" else "these cells", " to 0 would not ",
      "change the model's treatment of ", if (length(unique(d$fleet)) == 1L) "its fleet" else "their fleets", "; set ", if (nrow(d) == 1L) "it" else "them", " to 0."))
  }
  d <- issues[issues$kind == "negative-changes-fleet", , drop = FALSE]
  if (nrow(d)) {
    out <- c(out, paste0("Observed catch is negative in ", n_cells(d), ": ", cells(d), ". ",
      if (any(d$value == -1)) "-1 is MFCL's missing-catch code. " else "",
      if (nrow(d) == 1L) "The negative value makes" else "The negative values make",
      " the total catch of ", if (length(unique(d$fleet)) == 1L) "fleet " else "fleets ",
      paste(unique(d$fleet), collapse = ", "), " zero or less although ",
      if (length(unique(d$fleet)) == 1L) "its other cells are" else "their other cells are",
      " positive, so the model treats ", if (length(unique(d$fleet)) == 1L) "the fleet as having" else "the fleets as having",
      " no catch and predicts ", if (length(unique(d$fleet)) == 1L) "its" else "their",
      " compositions differently from the model with ", if (nrow(d) == 1L) "this cell" else "these cells",
      " at 0. This fails `catch_observations_valid`; set ", if (nrow(d) == 1L) "it" else "the cells", " to 0."))
  }
  d <- issues[issues$kind == "non-finite", , drop = FALSE]
  for (g in .opal_catch_nonfinite_groups(d)) {
    out <- c(out, paste0("Observed catch is ", g$what, " in ", n_cells(g$cells), ": ",
      cells(g$cells), ". ", g$reason, " This fails `catch_observations_valid`; give ",
      if (nrow(g$cells) == 1L) "the cell" else "the cells",
      " a finite catch, or 0 for no catch", .opal_catch_remedy_text("object"), "."))
  }
  out
}

# The non-finite cells split by value: NA, NaN and +Inf cannot be evaluated;
# -Inf is evaluated: its cell removes no catch and the other cells do, but the
# fleet's sum is -Inf, so the composition switch in R/model.R predicts the
# fleet's compositions as for a fleet without catch. A list of groups, each with
# `cells`, `what` and `reason`.
.opal_catch_nonfinite_groups <- function(d) {
  groups <- list()
  minus <- d$value %in% -Inf
  if (any(!minus)) {
    one <- sum(!minus) == 1L
    groups[[1L]] <- list(cells = d[!minus, , drop = FALSE],
      what = "NA, NaN or +Inf",
      reason = paste0("The model cannot be evaluated with ", if (one) "this value." else "these values."))
  }
  if (any(minus)) {
    groups[[length(groups) + 1L]] <- list(cells = d[minus, , drop = FALSE], what = "-Inf",
      reason = paste0("-Inf makes the total catch of the fleet -Inf, so the model predicts its ",
                      "compositions as if the fleet had no catch, although its other cells ",
                      "still remove their catch."))
  }
  groups
}

# How to correct a cell, by what holds it: "none" (data given to opal_obj() or
# opal_update(): give them again), "object" (an opal_obj, built or stored:
# opal_update(x, data = )) or "fit" (a legacy opal_fit, which opal_update()
# does not take, and whose estimates belong to the invalid catch: correct the
# cells, rebuild unfitted with opal_obj(), refit; "fit_file" when `x` is what
# opal_read(file) found).
.opal_catch_remedies <- c(
  none = "",
  object = "for a stored object, opal_update(x, data = ) with the corrected `catch_obs_ysf`",
  fit = paste0("for a legacy fit, ", "whose estimates belong to the invalid catch and cannot be kept, ",
               "set the cells in `x$data$catch_obs_ysf`, rebuild the model unfitted, e.g. `obj <- ",
               "opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = x$bounds, ",
               "control = x$control, makeadfun_args = x$makeadfun_args, ",
               "metadata = x$provenance$metadata)`, and fit it again with opal_fit(obj) (x$parameters are ",
               "the estimates under the invalid catch; use your own starting parameters if you prefer)"),
  # The same, when opal_read(file) found the fit: `x` is what readRDS() gives.
  fit_file = paste0("for a legacy fit, where `x` is `readRDS(file)`, ", "whose estimates belong to the invalid catch and cannot be kept, ",
               "set the cells in `x$data$catch_obs_ysf`, rebuild the model unfitted, e.g. `obj <- ",
               "opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = x$bounds, ",
               "control = x$control, makeadfun_args = x$makeadfun_args, ",
               "metadata = x$provenance$metadata)`, and fit it again with opal_fit(obj) (x$parameters are ",
               "the estimates under the invalid catch; use your own starting parameters if you prefer)"))
.opal_catch_remedy_text <- function(remedy) {
  text <- .opal_catch_remedies[[match.arg(remedy, names(.opal_catch_remedies))]]
  if (nzchar(text)) paste0(" (", text, ")") else ""
}

# The error for NA, NaN and infinite observed catch in data given to
# opal_obj() or opal_update(), or held by an object that is built, fitted,
# profiled or read back with `rebuild = TRUE` (a stored 0.2.x object can hold
# -Inf): the engine would fail later with a bare message or, for -Inf, fit a
# different model.
.opal_validate_catch_observations <- function(data, remedy = "none", minus_inf = TRUE) {
  issues <- .opal_catch_observation_issues(data$catch_obs_ysf)
  d <- issues[issues$kind == "non-finite", , drop = FALSE]
  # Inspection (the plots) accepts -Inf, which the model evaluates; NA, NaN and
  # +Inf can never be evaluated (#338).
  if (!minus_inf) d <- d[!(d$value %in% -Inf), , drop = FALSE]
  if (!nrow(d)) return(invisible(NULL))
  groups <- .opal_catch_nonfinite_groups(d)
  detail <- vapply(groups, function(g) paste0(nrow(g$cells), " ",
    g$what, ": ", .opal_catch_cells(g$cells, 5L), ". ", g$reason),
    character(1))
  .opal_abort("data_catch_invalid", sprintf(
    "`catch_obs_ysf` has %d cell(s) that are NA, NaN or infinite. %s Give each a finite catch, or 0 for no catch%s.",
    nrow(d), paste(detail, collapse = " "), .opal_catch_remedy_text(remedy)))
}

# All posterior consumers share one draw order and require sampled latent states.
.opal_posterior_context <- function(x, draws = NULL) {
  validate_opal_obj(x, results = TRUE)
  if (is.null(x$mcmc)) stop("No posterior draws are stored.", call. = FALSE)
  m <- x$mcmc
  if (.opal_obj_has_random(x) && m$parameter_scope != "complete") {
    stop("Biological posterior analysis requires complete joint draws, including random effects.", call. = FALSE)
  }
  keep <- seq.int(m$warmup + 1L, dim(m$samples)[1L])
  samples <- m$samples[keep, , m$par_names, drop = FALSE]
  values <- matrix(samples, ncol = length(m$par_names), dimnames = list(NULL, m$par_names))
  ids <- expand.grid(iteration = keep, chain = seq_len(m$chains))
  ids$draw <- seq_len(nrow(ids))
  if (is.null(draws)) draws <- ids$draw
  if (!is.numeric(draws) || !length(draws) || any(!is.finite(draws)) ||
      any(draws != floor(draws)) || any(draws < 1 | draws > nrow(ids)) || anyDuplicated(draws)) {
    stop("`draws` must select distinct retained draw indices.", call. = FALSE)
  }
  v7 <- .opal_is_v7(x)
  # The new engine needs no tape for a draw, only inputs that this version makes too.
  if (v7) .opal_check_engine_inputs(x)
  object <- if (v7) .opal_draw_layout(x) else opal_rtmb(x, fresh = TRUE)
  expected <- .opal_expand_parameter_names(names(object$env$last.par.best))
  if (!identical(expected, colnames(values))) stop("Posterior parameter layout is incompatible.", call. = FALSE)
  c(list(values = values[draws, , drop = FALSE], ids = ids[draws, , drop = FALSE]),
    if (v7) .opal_draw_functions_v7(x, values[draws[1L], ]) else list(
      object = object, report = object$report,
      diagnose = function(p, ...) .opal_diagnose_report(
        .opal_data_of(x), object$env$parList(par = p), object$report(p), ...)))
}

# On the new engine `walk` and `diagnose` of a draw, from the walk taped at the draw `first`, and the
# `inputs` of the draws. The checks read nothing of the likelihoods. A draw that fails on the tape is
# judged in plain numbers, as every other check is, since the two can differ where a value is not
# finite; so is one within 1% of a tolerance, since they differ in the last digits.
.opal_draw_functions_v7 <- function(x, first) {
  inputs <- .opal_draw_inputs(x)
  parameters <- .opal_draw_parameters(x)
  # Made when it is first needed: opal_grid_draws() only asks which draws there are.
  taped <- NULL
  walk <- function(p) {
    if (is.null(taped)) taped <<- .opal_taped_walk(x, inputs, first)
    taped(p)
  }
  plain <- function(p) .opal_engine(parameters(p), inputs, keep_history = TRUE)
  list(inputs = inputs, walk = walk, diagnose = function(p, penalty_tolerance, catch_tolerance) {
    judge <- function(walk, part) {
      .opal_diagnose_pass(walk(p), parameters(p), inputs, part * penalty_tolerance,
                          part * catch_tolerance)
    }
    result <- tryCatch(judge(walk, 0.99), error = function(e) list(passes = FALSE))
    if (isTRUE(result$passes)) result else judge(plain, 1)
  })
}

# The biological part of the check of draws without the random effects (`laplace = TRUE`).
.opal_draws_not_checked <- function() {
  list(passes = FALSE, checked = 0L,
       failures = data.frame(iteration = integer(), chain = integer(), draw = integer(),
                             reason = character()),
       scope = "not checked", warnings = character(), invalid_catch = .opal_no_catch_issues())
}

# Why the check `record` of the draws of `x` failed, for its message: the chains, then the draws.
.opal_mcmc_failed_text <- function(x, record) {
  m <- record$metrics
  if (is.null(m$parameters)) return("")
  limits <- record$settings
  name <- m$parameters$label %||% m$parameters$variable
  # The value of the parameter that is farthest off, NA before all others.
  worst <- function(value, sign, text) {
    k <- order(sign * value, decreasing = TRUE, na.last = FALSE)[1L]
    sprintf(text, format(signif(value[k], 3)), name[k])
  }
  ess <- pmin(m$parameters$ess_bulk, m$parameters$ess_tail)
  why <- c(
    if (x$mcmc$chains < 2L) "only one chain",
    if (!isTRUE(m$sampler_diagnostics_known)) "the diagnostics of the sampler are not known",
    if (isTRUE(m$divergences > 0)) sprintf("%d divergences", as.integer(m$divergences)),
    if (isTRUE(m$treedepth_hits > 0)) {
      sprintf("%d iterations at the largest tree depth", as.integer(m$treedepth_hits))
    },
    if (!all(m$parameters$rhat <= limits$max_rhat) %in% TRUE) {
      worst(m$parameters$rhat, 1, paste0("R-hat up to %s ('%s'), above ", limits$max_rhat))
    },
    if (!all(ess >= limits$min_ess) %in% TRUE) {
      worst(ess, -1, paste0("effective sample size down to %s ('%s'), below ", limits$min_ess))
    })
  paste0(if (length(why)) paste0(" The chains: ", paste(why, collapse = "; "), "."),
         .opal_draws_failed_text(m$biology))
}

# What it says of the draws, from that part of its metrics.
.opal_draws_failed_text <- function(biology) {
  if (identical(biology$scope, "not checked")) {
    return(paste(" The biology of the draws was not checked: they lack the random effects, such as",
                 "recruitment deviations, as with laplace = TRUE. Sample with laplace = FALSE to",
                 "check it. Their convergence is in `metrics` of the check."))
  }
  failures <- biology$failures
  if (!NROW(failures)) return("")
  sprintf(" %d of %d draws fail the checks of biology and bounds; the first is draw %d: %s.",
          nrow(failures), biology$checked, failures$draw[1L], failures$reason[1L])
}

.opal_check_draws <- function(x, penalty_tolerance, catch_tolerance) {
  context <- .opal_posterior_context(x)
  bounds <- .opal_joint_bounds(x)
  bounded <- match(.opal_expand_parameter_names(names(bounds$lower)), colnames(context$values))
  failures <- vector("list", nrow(context$values))
  for (i in seq_len(nrow(context$values))) {
    p <- context$values[i, ]
    reasons <- character()
    if (any(p[bounded] < bounds$lower | p[bounded] > bounds$upper)) reasons <- "bounds"
    biological <- tryCatch(context$diagnose(p, penalty_tolerance, catch_tolerance),
                           error = identity)
    if (inherits(biological, "error")) {
      reasons <- c(reasons, paste0("report: ", conditionMessage(biological)))
    } else reasons <- c(reasons, names(biological$checks)[!biological$checks])
    if (length(reasons)) failures[[i]] <- cbind(context$ids[i, ], reason = paste(reasons, collapse = "; "))
  }
  failed <- do.call(rbind, failures)
  if (is.null(failed)) failed <- cbind(context$ids[FALSE, ], reason = character())
  # The data do not change between draws: warnings come from the data once. opal_setup() has
  # refused such data of the new engine.
  issues <- if (.opal_is_v7(x)) .opal_no_catch_issues() else
    .opal_catch_observation_issues(.opal_data_of(x)$catch_obs_ysf)
  list(passes = nrow(failed) == 0L, checked = nrow(context$values), failures = failed,
       scope = "all retained joint draws",
       warnings = .opal_catch_observation_warning(issues),
       invalid_catch = issues)
}
