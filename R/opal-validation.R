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
#'   `warnings` (character; items that do not fail the check) and `invalid_catch`
#'   (a data frame of the invalid observed catch cells).
#' @details Zero abundance is allowed, but unfished spawning output must be
#'   positive. Catch is conditioned on, so its difference is a reconstruction
#'   check, not an observation residual. Checks use the reported, draw-specific
#'   biology. They do not assess identifiability or scientific model adequacy.
#'
#'   Invalid observed catch is reported by cell (`invalid_catch`: fleet, year,
#'   season, step, value). A negative value (such as MFCL's missing-catch code
#'   `-1`) is fished as zero by the model, so it only warns; NA, NaN and Inf
#'   cannot be evaluated and fail `catch_observations_valid`.
#'   `max_relative_catch_error` uses the valid cells only.
#' @family assessment diagnostics
#' @export
opal_diagnose <- function(x, penalty_tolerance = 1e-10, catch_tolerance = 1e-6) {
  object <- opal_rtmb(x, fresh = TRUE)
  p <- object$env$last.par.best
  .opal_diagnose_report(x$data, object$env$parList(par = p), object$report(p),
                        penalty_tolerance, catch_tolerance)
}

.opal_diagnose_report <- function(data, parameters, report,
                                  penalty_tolerance = 1e-10, catch_tolerance = 1e-6) {
  tolerance <- c(penalty_tolerance, catch_tolerance)
  if (length(tolerance) != 2L || any(!is.finite(tolerance)) || any(tolerance < 0)) {
    stop("Biological tolerances must be non-negative finite scalars.", call. = FALSE)
  }
  valid <- function(z, positive = FALSE) is.numeric(z) && length(z) > 0L &&
    all(is.finite(z)) && all(if (positive) z > 0 else z >= 0)
  checks <- c(
    initial_equilibrium = valid(report$lp_init_penalty) && report$lp_init_penalty <= penalty_tolerance,
    harvest_penalty = valid(report$lp_penalty) && report$lp_penalty <= penalty_tolerance,
    population = valid(report$number_ysa) && valid(report$number0_ysa),
    mortality = valid(report$M_a),
    maturity = valid(report$maturity_a) && all(report$maturity_a <= 1),
    spawning_potential = valid(report$spawning_potential_a) && any(report$spawning_potential_a > 0),
    weight = valid(report$weight_fya_mod),
    selectivity = valid(report$sel_fya) && all(report$sel_fya <= 1 + 1e-10),
    steepness = valid(exp(parameters$log_h)) && all(exp(parameters$log_h) > 0.2 & exp(parameters$log_h) <= 1),
    recruitment = valid(report$R0, TRUE) && valid(report$sigma_r, TRUE),
    spawning_output = valid(report$B0, TRUE) && valid(report$spawning_biomass_y) &&
      valid(report$spawning_biomass0_y, TRUE),
    harvest = valid(report$hrate_ysa) && all(report$hrate_ysa <= 1),
    depletion = valid(report$static_depletion_y) && valid(report$dynamic_depletion_y))
  issues <- .opal_catch_observation_issues(data$catch_obs_ysf)
  checks <- c(checks, catch_observations_valid = !any(issues$kind == "non-finite"))
  # Catch reconstruction is judged on the valid observed cells only (finite and
  # non-negative), so one invalid cell is reported by name above and does not
  # turn the maximum error into Inf. Without a valid cell it stays Inf.
  catch_error <- Inf
  obs <- data$catch_obs_ysf
  if (is.numeric(obs) && identical(dim(report$catch_pred_ysf), dim(obs))) {
    ok <- is.finite(obs) & obs >= 0
    if (any(ok) && valid(report$catch_pred_ysf[ok])) {
      catch_error <- max(abs(report$catch_pred_ysf[ok] - obs[ok]) / pmax(1, obs[ok]))
    }
  }
  checks <- c(checks, catch_reconstruction = is.finite(catch_error) && catch_error <= catch_tolerance)
  # Negative observed catch does not fail the check: the engine removes catch
  # only where it is > 0, so it is fished as zero. It is reported as a warning.
  list(passes = all(checks), checks = checks,
    warnings = .opal_catch_observation_warning(issues),
    invalid_catch = issues, metrics = list(
    initial_penalty = report$lp_init_penalty, total_penalty = report$lp_penalty,
    max_harvest = if (valid(report$hrate_ysa)) max(report$hrate_ysa) else NA_real_,
    max_relative_catch_error = catch_error))
}

# Invalid cells of the observed catch array (year x season x fleet): negative,
# NA, NaN or infinite. `step` counts seasons from the start, as the engine
# loops over them. The engine (R/dynamics.R) removes catch only where
# `catch_obs_ysf > 0`: a negative value is fished as zero, but NA and NaN stop
# the evaluation ("missing value where TRUE/FALSE needed") and Inf makes the
# objective non-finite, so only negative values are "negative"; the rest are
# "non-finite" and fail `catch_observations_valid`.
.opal_catch_observation_issues <- function(catch_obs_ysf) {
  empty <- data.frame(fleet = integer(), year = integer(), season = integer(),
                      step = integer(), value = numeric(), kind = character())
  if (!is.numeric(catch_obs_ysf) || length(dim(catch_obs_ysf)) != 3L) return(empty)
  bad <- which(!is.finite(catch_obs_ysf) | catch_obs_ysf < 0, arr.ind = TRUE)
  if (!nrow(bad)) return(empty)
  value <- catch_obs_ysf[bad]
  out <- data.frame(fleet = bad[, 3L], year = bad[, 1L], season = bad[, 2L],
    step = (bad[, 1L] - 1L) * dim(catch_obs_ysf)[2L] + bad[, 2L], value = value,
    kind = ifelse(is.finite(value), "negative", "non-finite"))
  out[order(out$fleet, out$step), , drop = FALSE]
}

# Warning text for negative observed catch (the cells the engine fishes as
# zero); character(0) when there is none.
.opal_catch_observation_warning <- function(issues) {
  negative <- issues[issues$kind == "negative", , drop = FALSE]
  if (!nrow(negative)) return(character())
  shown <- utils::head(negative, 10L)
  cells <- sprintf("fleet %d, step %d (year %d, season %d): %s", shown$fleet,
                   shown$step, shown$year, shown$season, format(shown$value))
  paste0("Observed catch is negative in ", nrow(negative), " cell(s): ",
    paste(cells, collapse = "; "), if (nrow(negative) > nrow(shown)) "; ..." else "", ". ",
    if (any(negative$value == -1)) "-1 is MFCL's missing-catch code. " else "",
    "The model fishes a negative catch as zero (catch is removed only where it is > 0); ",
    "set these cells to 0.")
}

# All posterior consumers share one draw order and require sampled latent states.
.opal_posterior_context <- function(x, draws = NULL) {
  validate_opal_obj(x, results = TRUE)
  if (is.null(x$mcmc)) stop("No posterior draws are stored.", call. = FALSE)
  m <- x$mcmc
  if (length(x$random) && m$parameter_scope != "complete") {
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
  object <- opal_rtmb(x, fresh = TRUE)
  expected <- .opal_expand_parameter_names(names(object$env$last.par.best))
  if (!identical(expected, colnames(values))) stop("Posterior parameter layout is incompatible.", call. = FALSE)
  list(object = object, values = values[draws, , drop = FALSE], ids = ids[draws, , drop = FALSE])
}

.opal_check_draws <- function(x, penalty_tolerance, catch_tolerance) {
  context <- .opal_posterior_context(x)
  fixed <- match(.opal_expand_parameter_names(names(x$bounds$lower)), colnames(context$values))
  failures <- vector("list", nrow(context$values))
  for (i in seq_len(nrow(context$values))) {
    p <- context$values[i, ]
    reasons <- character()
    if (any(p[fixed] < x$bounds$lower | p[fixed] > x$bounds$upper)) reasons <- "bounds"
    biological <- tryCatch(.opal_diagnose_report(x$data, context$object$env$parList(par = p),
      context$object$report(p), penalty_tolerance, catch_tolerance), error = identity)
    if (inherits(biological, "error")) {
      reasons <- c(reasons, paste0("report: ", conditionMessage(biological)))
    } else reasons <- c(reasons, names(biological$checks)[!biological$checks])
    if (length(reasons)) failures[[i]] <- cbind(context$ids[i, ], reason = paste(reasons, collapse = "; "))
  }
  failed <- do.call(rbind, failures)
  if (is.null(failed)) failed <- cbind(context$ids[FALSE, ], reason = character())
  # The data do not change between draws: warnings come from the data once.
  issues <- .opal_catch_observation_issues(x$data$catch_obs_ysf)
  list(passes = nrow(failed) == 0L, checked = nrow(context$values), failures = failed,
       scope = "all retained joint draws",
       warnings = .opal_catch_observation_warning(issues),
       invalid_catch = issues)
}
