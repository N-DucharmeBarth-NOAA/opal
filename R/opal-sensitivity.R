#' Profile an assessment parameter
#'
#' Fixes a scalar parameter or a mapped parameter group at each supplied value,
#' then re-optimises the remaining parameters using the usual two-pass fit.
#' @param x A fitted `opal_obj`.
#' @param parameter Name of a parameter block, on its stored scale. For a fit of
#'   the new engine (`opal_setup(engine = "event_walk")`) the name of one
#'   estimate, its `label` in [opal_estimates()], such as `"B0"`,
#'   `"recruitment_deviation[2003]"` or `"longline:l50"`.
#' @param values Distinct finite profile values on that scale. On the new engine
#'   in the unit that [opal_estimates()] gives, such as tonnes.
#' @param element One-based element within the block, in R column order. Not
#'   used on the new engine, where `parameter` names one estimate.
#' @param fit_args Named arguments passed to [opal_fit()].
#' @param name Name of the stored result.
#' @return An updated object containing a table, component contributions,
#'   conditional fits, and failed-point messages, accessible with [opal_derived()].
#' @details This profiles the complete penalised objective, including priors
#'   and process penalties; it is a likelihood profile only when those terms
#'   are absent. Fixed effects can be profiled in a Laplace model, but random
#'   effect blocks cannot. Shared map elements are fixed together. The
#'   original fit is the reference; a negative objective difference indicates
#'   that a conditional fit improved on it. Failed points are never interpolated.
#'   Observed catch that is NA, NaN or infinite in `x` is an error of class
#'   `opal_data_catch_invalid`, raised once before any point (see
#'   [opal_build()]).
#'
#'   The penalty for catch that cannot be taken adds the harvest rates of all
#'   fleets in a time step, also when they catch different ages, so in a profile of
#'   `log_B0` it, and not the data, can set the lower limit (#351).
#'
#'   The conditional fits are comparable with the original fit:
#'
#'   * With `lambdas$prior_mapped_only = TRUE`, prior weights are resolved once
#'     against the original map, so the profiled element keeps its prior and
#'     the objective difference is 0 at the fitted value. Fixing the profiled
#'     element does not remove its prior.
#'   * Profile fits use a single phase: the phase plan of `x` (see
#'     [opal_obj()]) is not used, since it would name an element that the
#'     conditional map fixes. Each conditional fit starts from the fitted
#'     values of `x`.
#'
#'   On the new engine (`opal_setup(engine = "event_walk")`) the components are
#'   the terms of `opal_report()$objective_terms`. The conditional fits are
#'   stored without the configuration, which is that of `x`; [opal_derived()]
#'   gives them whole. In such a fit `pinned$at` has what is held, by name, value
#'   and unit. It keeps its prior, its density and its bias adjustment, as in
#'   `x`. When several rows of the configuration share the estimate, any of their
#'   names holds them all, and a message says so. The
#'   configuration of such a fit, `config`, does not say that they are held. A
#'   message says when a point has a lower objective than `x`, whose fit is then
#'   not at its optimum, or when no value could be fitted.
#'
#'   A conditional fit passes when the optimiser converged, the maximum
#'   absolute gradient of the parameters not held at a bound
#'   (`max_gradient_kkt`, as in [opal_check()]) is at most `1e-3`, and
#'   [opal_diagnose()] passes. The table also reports `max_gradient`, the
#'   maximum over all parameters. The optimiser often stops with a larger
#'   gradient in a model with many parameters; `fit_args =
#'   list(newton_steps = 5)` then brings it down, except with random effects.
#' @examples
#' \dontrun{
#' # A fit of the new engine: names and units of opal_estimates().
#' opal_estimates(fit)[, c("label", "estimate", "unit")]
#' fit <- opal_profile(fit, "B0", c(500, 600, 700))
#' opal_derived(fit, "profile")$table
#' plot_opal_profile(fit)
#' }
#' @family assessment sensitivity
#' @export
opal_profile <- function(x, parameter, values, element = 1L, fit_args = list(), name = "profile") {
  validate_opal_obj(x)
  if (is.null(x$fit$opt)) stop("Profiling requires a fitted model.")
  v7 <- .opal_is_v7(x)
  # Once, before any point: every profile path fails alike (#338). opal_setup() has checked the
  # data of the new engine.
  if (!v7) {
    .opal_validate_catch_observations(.opal_data_of(x), "object")
    .opal_require_len_mid(.opal_fill_length_grid(.opal_data_of(x)), x$parameters)
  } else {
    .opal_check_engine_inputs(x)
  }
  held <- if (v7) .opal_profile_estimate(x, parameter, values, !missing(element)) else
    .opal_profile_element(x, parameter, values, element)
  .opal_validate_named_list(fit_args, "fit_args")
  if (length(intersect(names(fit_args), c("data", "x", "check")))) stop("Profile controls cannot override the model or checks.")
  members <- held$members
  removed <- held$removed
  # Resolve mapped-only priors against the original map, not the conditional
  # map, so the profiled element keeps its prior and objectives are comparable.
  update <- list(phases = NULL)
  if (!v7 && isTRUE(get_lambdas(.opal_data_of(x))$prior_mapped_only) && length(.opal_data_of(x)$priors)) {
    update$data <- .opal_runtime_data(.opal_data_of(x), x$map, x$fit$parameters)
  }
  said <- new.env()
  fits <- vector("list", length(values)); table <- components <- vector("list", length(values))
  for (i in seq_along(values)) {
    attempt <- tryCatch({
      candidate <- if (v7) .opal_pin(x, held, i) else {
        p <- x$fit$parameters; p[[parameter]][members] <- values[i]
        map <- x$map; mapping <- map[[parameter]] %||% factor(seq_along(p[[parameter]]))
        mapping[members] <- NA; map[[parameter]] <- droplevels(mapping)
        # A phase plan would name the now fixed element; profile fits use one phase.
        do.call(opal_update, c(list(x, parameters = p, map = map,
          bounds = list(lower = unname(x$bounds$lower[-removed]), upper = unname(x$bounds$upper[-removed]))),
          update))
      }
      candidate <- opal_build(candidate)
      object <- opal_rtmb(candidate)
      if (!length(object$par) && v7) {
        candidate <- .opal_attach_start(candidate, check = FALSE)
      } else if (!length(object$par)) {
        candidate <- opal_attach_fit(candidate, list(par = object$par,
          objective = object$fn(object$par), convergence = 0L), check = FALSE)
      } else {
        candidate <- .opal_say_once(
          do.call(opal_fit, c(list(candidate, check = FALSE), fit_args)), said)
      }
      object <- opal_rtmb(candidate)
      # As in opal_check(), a parameter held at a bound does not count (#288).
      kkt <- if (length(object$par)) {
        .opal_kkt_gradient(candidate$fit$opt$par, object$gr(candidate$fit$opt$par),
                           candidate$bounds$lower, candidate$bounds$upper)
      } else list(max_gradient = 0, max_gradient_kkt = 0)
      biology <- opal_diagnose(candidate)
      report <- opal_report(candidate)
      terms <- if (v7) report$objective_terms else {
        terms <- intersect(c("lp_prior_w", "lp_penalty_w", "lp_rec_w",
          "lp_init_rec_w", "lp_cpue_w", "lp_lf_w", "lp_wf_w"), names(report))
        vapply(report[terms], sum, numeric(1))
      }
      components[[i]] <- data.frame(value = values[i], component = names(terms),
        objective = terms)
      fits[[i]] <- if (v7) .opal_point_store(candidate) else candidate
      data.frame(value = values[i], objective = candidate$fit$opt$objective,
        delta = candidate$fit$opt$objective - x$fit$opt$objective,
        max_gradient = kkt$max_gradient, max_gradient_kkt = kkt$max_gradient_kkt,
        passes = candidate$fit$opt$convergence == 0 && is.finite(kkt$max_gradient) &&
          is.finite(kkt$max_gradient_kkt) && kkt$max_gradient_kkt <= 1e-3 &&
          biology$passes, error = NA_character_)
    }, error = function(e) data.frame(value = values[i], objective = NA_real_, delta = NA_real_,
      max_gradient = NA_real_, max_gradient_kkt = NA_real_, passes = FALSE,
      error = conditionMessage(e)))
    table[[i]] <- attempt
  }
  result <- list(table = do.call(rbind, table), components = do.call(rbind, components),
    fits = fits, parameter = parameter, element = element, mapped_elements = members,
    reference_objective = x$fit$opt$objective)
  if (v7) {
    # By name, so without numbers of elements.
    result[c("element", "mapped_elements")] <- NULL
    result <- c(result, list(labels = held$labels, unit = held$unit))
    .opal_inform_profile(result)
  }
  .opal_store_derived(x, name, result, "fit", list(values = values, fit_args = fit_args))
}

# What the table of a profile on the new engine says of the fit, or that there is no profile.
.opal_inform_profile <- function(result) {
  table <- result$table
  if (all(is.na(table$objective))) {
    .opal_inform("profile_failed", paste0(
      "opal_profile(): no value could be fitted. The first error: ", table$error[1L],
      " All are in the column `error` of opal_derived(x, name)$table."))
  }
  k <- which.min(table$delta)
  if (length(k) && table$delta[k] < -1e-3) {
    .opal_inform("profile_below_fit", sprintf(paste(
      "opal_profile(): at %s = %s%s the objective is %s below that of the fit, so the fit is not at its",
      "optimum. Fit the model again with more passes (`n_passes`) or with `newton_steps`."),
      result$parameter, format(signif(table$value[k], 5)),
      if (is.na(result$unit)) "" else paste0(" ", result$unit),
      format(signif(-table$delta[k], 2))))
  }
}

# What `parameter` and `element` of opal_profile() mean in a fit of 0.2.0's engine: the `members`
# of the vector that share the estimate, and its place `removed` in `x$fit$opt$par`.
.opal_profile_element <- function(x, parameter, values, element) {
  if (length(parameter) != 1L || !parameter %in% names(x$parameters) || parameter %in% x$random) {
    stop("Choose one fixed-effect parameter block.")
  }
  if (length(element) != 1L || !is.finite(element) || element != floor(element) ||
      element < 1 || element > length(x$parameters[[parameter]])) stop("Invalid parameter element.")
  if (!is.numeric(values) || !length(values) || any(!is.finite(values)) || anyDuplicated(values)) stop("Supply distinct finite profile values.")
  mapping <- x$map[[parameter]]
  if (is.null(mapping)) mapping <- factor(seq_along(x$parameters[[parameter]]))
  group <- as.character(mapping[element])
  if (is.na(group)) stop("The profiled element is already fixed.")
  members <- which(as.character(mapping) == group)
  active <- which(names(x$fit$opt$par) == parameter)
  removed <- active[match(group, levels(mapping))]
  if (any(values < x$bounds$lower[removed] | values > x$bounds$upper[removed])) stop("Profile values lie outside the configured bounds.")
  list(members = members, removed = removed)
}

# The same for a fit of the new engine, where `label` is a name in opal_estimates() and `values` are
# in its unit: also the vector `parameter`, the `labels` of the members, the `unit`, and the
# values on the engine's scale.
.opal_profile_estimate <- function(x, label, values, element_given = FALSE) {
  problem <- function(...) .opal_abort("profile_parameter", paste0("opal_profile(): ", ...))
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    problem("`parameter` must be one name of opal_estimates(x).")
  }
  if (element_given) {
    problem("`element` is for the engine of opal 0.2.0. On the new engine `parameter` names one ",
            "estimate, for example \"recruitment_deviation[2003]\".")
  }
  ctx <- .opal_names_context_v7(x)
  e <- .opal_fit_elements(x, ctx)
  k <- .opal_named_element(label, e)
  estimated <- !is.na(e$position) & !e$random
  if (is.na(k)) problem(.opal_profile_no_name(label, e, estimated))
  if (e$random[k]) problem("'", label, "' is a random effect; only fixed effects have a profile.")
  start <- match(e$block[k], e$block) - 1L
  if (!estimated[k]) {
    at <- x[["pinned"]]$at
    at <- at[at$parameter %in% e$block[k] & at$position %in% (k - start), , drop = FALSE]
    problem("'", label, if (NROW(at)) sprintf(
      "' is held at %s by this point of a profile. Profile another estimate, or this one in the fit.",
      format(signif(at$value[1L], 5))) else "' is not estimated in this fit, so it has no profile.")
  }
  # The one that was named first: it is the name in all texts. For a step of a year with one
  # deviation it is that of the year.
  if (!label %in% e$label) {
    .opal_inform("profile_shared", sprintf(paste(
      "opal_profile(): '%s' has the deviation of the whole year, '%s', so all steps of the year",
      "are held."), label, e$label[k]))
    label <- e$label[k]
  }
  same <- c(k, setdiff(which(e$block == e$block[k] & e$position %in% e$position[k]), k))
  if (length(same) > 1L) {
    .opal_inform("profile_shared", sprintf(
      "opal_profile(): '%s' shares one estimate with %s, so all of them are held.", label,
      .opal_enumerate(e$label[same[-1L]], 5L, quote = TRUE)))
  }
  removed <- match(e$engine_name[k], .opal_expand_parameter_names(names(x$fit$opt$par)))
  list(parameter = e$block[k], members = same - start,
       labels = e$label[same], unit = e$unit[k], removed = removed, values = values,
       engine_values = .opal_profile_values(x, e[k, , drop = FALSE], ctx$dt, removed, values))
}

# The row of the elements `e` with the name `label`, or with several names of which it is one; NA
# without one.
.opal_named_element <- function(label, e) {
  k <- match(label, e$label)
  if (!is.na(k)) return(k)
  which(vapply(strsplit(e$also, "; ", fixed = TRUE), function(x) label %in% x, NA))[1L]
}

# Why `label` is no name of an estimate, with the names that are. A name of an engine is what a
# script for 0.2.0's engine has, there with the number of an element.
.opal_profile_no_name <- function(label, e, estimated) {
  names <- function(k) .opal_enumerate(e$label[k], 5L, quote = TRUE)
  vector <- sub("\\[[0-9]+\\]$", "", label)
  k <- which(e$block %in% .opal_vector_name(vector))
  if (length(k)) {
    all <- k
    if (vector != label) k <- k[as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", label))]
    if (is.na(k[1L])) {
      return(sprintf("`%s` has %d elements: %s.", vector, length(all), names(all)))
    }
    not <- if (vector != label || !any(estimated[k])) k[!estimated[k]]
    k <- if (length(not)) not else k[estimated[k]]
    text <- sprintf("the new engine takes the names of opal_estimates(): `%s` is %s%s.", label,
                    names(k), if (!length(not)) "" else if (any(e$random[not])) {
                      ", random effects, which have no profile"
                    } else ", not estimated in this fit")
    # opal_estimates()$engine_name counts the estimates, not the elements.
    counted <- which(estimated & e$engine_name %in% paste0(e$block[all[1L]],
                                                           substring(label, nchar(vector) + 1L)))
    counted <- setdiff(counted[!duplicated(e$position[counted])], k)
    if (vector != label && length(counted)) {
      text <- paste0(text, sprintf(" As a number of the estimates, as in the column `engine_name`, it is %s.",
                                   names(counted)))
    }
    return(if (length(not)) text else paste(text, "The values are in the unit given there."))
  }
  known <- which(estimated & !duplicated(paste(e$block, e$position)))
  like <- which(estimated & startsWith(e$label, label) & nzchar(label))
  sprintf("no estimate has the name '%s'. %s %s. opal_estimates(x) has all.", label,
          if (length(like)) "These begin with it:" else "There are",
          .opal_enumerate(e$label[if (length(like)) like else known], 10L, quote = TRUE))
}

# `values` of the estimate `row`, in its unit, on the engine's scale.
.opal_profile_values <- function(x, row, dt, removed, values) {
  problem <- function(...) .opal_abort("profile_values", paste0("opal_profile(): ", ...))
  if (!is.numeric(values) || !length(values) || any(!is.finite(values)) || anyDuplicated(values)) {
    problem("`values` must be distinct finite numbers.")
  }
  unit <- if (is.na(row$unit)) "" else paste0(" ", row$unit)
  engine <- suppressWarnings(if (is.na(row$kind)) {
    .opal_parameter_to_engine(values, row$parameter, dt)
  } else .opal_sel_to_engine(values, row$kind, row$mu, row$s))
  off <- !is.finite(engine) | (!is.na(row$kind) & .opal_sel_beyond(engine, row$kind))
  if (any(off)) {
    problem(sprintf("'%s' cannot be %s%s: the value has no place on the scale of the estimate.",
                    row$label, .opal_enumerate(vapply(values[off], format, ""), 5L,
                                               conjunction = "or"), unit))
  }
  bounds <- c(x$bounds$lower[[removed]], x$bounds$upper[[removed]])
  row <- row[c(1L, 1L), ]
  row$value <- bounds
  limits <- .opal_table_values(row, dt)$estimate
  # A bound that was printed, here or in a table, is the bound: 5 digits have to agree.
  is_bound <- function(limit) abs(values - limit) <= 5e-5 * abs(limit)
  outside <- (engine < bounds[1L] & !is_bound(limits[1L])) |
    (engine > bounds[2L] & !is_bound(limits[2L]))
  if (any(outside)) {
    limits <- vapply(signif(limits, 5), format, "")
    problem(sprintf("the values of '%s' must be from %s to %s%s, its bounds; %s %s outside.",
                    row$label[1L], limits[1L], limits[2L], unit,
                    .opal_enumerate(vapply(values[outside], format, ""), 5L),
                    if (sum(outside) == 1L) "is" else "are"))
  }
  pmin(pmax(engine, bounds[1L]), bounds[2L])
}

#' Plot an objective profile
#' @param x An Opal object with a stored profile.
#' @param name Name of the stored profile.
#' @return A ggplot. Failed conditional fits are shown as crosses when their
#'   objectives are available; errors remain in the stored table.
#' @family assessment sensitivity
#' @export
plot_opal_profile <- function(x, name = "profile") {
  result <- opal_derived(x, name)
  ggplot2::ggplot(result$table, ggplot2::aes(x = .data$value, y = .data$delta)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$passes), size = 2.5) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 4, `TRUE` = 16)) +
    ggplot2::labs(x = if (is.null(result$labels)) {
        paste0(result$parameter, "[", result$element, "]")
      } else paste0(result$parameter, if (!is.na(result$unit)) sprintf(" (%s)", result$unit)),
      y = "Change in penalised objective", shape = "Checks pass",
      subtitle = if (!is.null(result$labels) && all(is.na(result$table$objective))) {
        "No value could be fitted."
      }) + .opal_theme()
}

#' Fit a reproducible grid of assessment scenarios
#' @param x A configured or fitted `opal_obj`. On the new engine
#'   (`opal_setup(engine = "event_walk")`) it gives the settings of the fits and
#'   is no scenario itself.
#' @param scenarios Named list of argument lists passed to [opal_update()]. For
#'   an `x` of the new engine a named list of configurations; see Details.
#' @param directory Optional directory for per-scenario portable checkpoints.
#' @param resume Reuse checkpoints only when target and fitting settings match.
#' @param fit_args Named arguments passed to [opal_fit()].
#' @return An `opal_grid` list with `models`, `summary`, and `settings`.
#'   Every scenario is retained, including failures. `passes` uses the full
#'   fit check, not just the optimiser code. Checkpoint identities include the
#'   scientific configuration and fitting controls, including the phase plan.
#' @details On the new engine a scenario is a whole [opal_config()] object:
#'   take the configuration of `x`, `x$config`, change copies of it with the
#'   verbs, such as [parameter_values()] or [weights()], and give them by name.
#'   Each is set up with [opal_setup()]. Of `x` only `control`,
#'   `makeadfun_args` and the metadata are used; the phases are those of each
#'   configuration, also when [opal_update()] gave `x` others. A message or
#'   warning of the set-up that several scenarios have is given once. A
#'   scenario in which nothing is estimated is evaluated, not fitted.
#'
#'   With `directory`, a scenario that was fitted before is read and not fitted
#'   again. On the new engine it is set up again to know that it is the same,
#'   which takes some seconds for each scenario of a large model.
#' @examples
#' \dontrun{
#' # The new engine: three values of steepness by two weights of the index.
#' cfg <- x$config
#' scenarios <- list()
#' for (h in c(0.65, 0.75, 0.85)) for (w in c(0.5, 1)) {
#'   one <- parameter_values(cfg, "steepness", init = h, estimate = FALSE)
#'   one <- weights(one, "index", lambda = w)
#'   scenarios[[sprintf("h%.2f_w%.1f", h, w)]] <- one
#' }
#' grid <- opal_grid(x, scenarios, directory = "grid")
#' grid
#' do.call(opal_compare, grid$models)
#' }
#' @family assessment sensitivity
#' @export
opal_grid <- function(x, scenarios, directory = NULL, resume = TRUE, fit_args = list()) {
  validate_opal_obj(x)
  v7 <- .opal_is_v7(x)
  .opal_grid_check_form(scenarios, v7)
  .opal_validate_named_list(scenarios, "scenarios")
  .opal_validate_named_list(fit_args, "fit_args")
  if (!length(scenarios) || anyDuplicated(names(scenarios))) stop("Supply distinct named scenarios.")
  if (v7) .opal_grid_check_scenarios(x, scenarios)
  if (length(intersect(names(fit_args), c("data", "x", "check")))) stop("Grid controls cannot override model inputs or checks.")
  # A scenario without estimates is not fitted, so opal_fit() would not find them there.
  unknown <- if (v7) setdiff(names(fit_args), names(formals(opal_fit)))
  if (length(unknown)) {
    stop("`fit_args` has no arguments of opal_fit(): ", .opal_enumerate(unknown, quote = TRUE), ".",
         call. = FALSE)
  }
  .opal_obj_flag(resume, "resume")
  .opal_grid_check_directory(directory)
  models <- stats::setNames(vector("list", length(scenarios)), names(scenarios))
  rows <- vector("list", length(scenarios))
  said <- new.env()
  for (i in seq_along(scenarios)) {
    label <- names(scenarios)[i]
    reused <- FALSE
    # What a scenario says follows its name.
    if (v7) {
      .opal_inform("grid_scenario", sprintf("opal_grid(): scenario '%s' (%d of %d)", label, i,
                                            length(scenarios)))
    }
    attempt <- tryCatch({
      candidate <- if (v7) .opal_grid_object(x, scenarios[[i]], said) else {
        args <- scenarios[[i]]
        .opal_validate_named_list(args, "scenario")
        if ("x" %in% names(args)) stop("A scenario cannot replace x.")
        do.call(opal_update, c(list(x), args))
      }
      # On the new engine the identity is the same before, so a checkpoint is found without it.
      if (!v7) candidate <- opal_build(candidate)
      # The phase plan is a fitting setting outside the identity. It enters the
      # key only when set, so checkpoints of unphased scenarios keep their keys.
      key <- list(identity = candidate$identity, control = candidate$control,
        fit_args = fit_args, validation = .opal_validation_version)
      if (!is.null(candidate$phases)) key$phases <- candidate$phases
      # Also outside the identity of an object of the new engine.
      if (v7) key$outputs <- candidate$configuration$outputs_id
      key <- .opal_obj_hash(key)
      path <- if (!is.null(directory)) file.path(directory, paste0(key, ".rds")) else NULL
      if (resume && !is.null(path) && file.exists(path)) {
        saved <- .opal_grid_read(path, key, candidate)
        # The rows' origin and the metadata are no part of the key: those of this grid.
        if (v7) {
          saved$config <- candidate[["config"]]
          saved$provenance$metadata <- candidate$provenance$metadata
        }
        candidate <- saved
        reused <- TRUE
      } else {
        candidate <- .opal_say_once(if (v7 && !length(candidate$bounds$lower)) {
          # Nothing to optimise: of `fit_args` only those of the check have a meaning.
          .opal_attach_start(candidate, check_args = fit_args$check_args %||% list())
        } else do.call(opal_fit, c(list(candidate, check = TRUE), fit_args)), said)
        if (!is.null(path)) {
          .opal_grid_write(list(key = key, model = candidate,
                                payload_id = .opal_obj_hash(candidate)), path, label)
        }
      }
      models[[i]] <- candidate
      data.frame(model = label, objective = candidate$fit$opt$objective,
        passes = identical(summary(candidate)$checks$fit, "passed"), reused = reused, error = NA_character_)
    }, error = function(e) data.frame(model = label, objective = NA_real_, passes = FALSE,
      reused = FALSE, error = conditionMessage(e)))
    rows[[i]] <- attempt
  }
  # On the new engine each model has its configuration, so the scenarios are not stored again.
  structure(list(models = models, summary = do.call(rbind, rows),
    settings = c(if (!v7) list(scenarios = scenarios),
                 list(fit_args = fit_args, directory = directory))), class = "opal_grid")
}

#' @export
print.opal_grid <- function(x, ...) {
  s <- x$summary
  cat("<opal_grid> ", nrow(s), if (nrow(s) == 1L) " scenario, " else " scenarios, ",
      sum(s$passes), " passed the fit check\n", sep = "")
  # An error can have several lines.
  s$error <- substr(gsub("[[:space:]]+", " ", s$error), 1L, 60L)
  print(if (all(is.na(s$error))) s[names(s) != "error"] else s, row.names = FALSE)
  invisible(x)
}

# Checkpoints ------------------------------------------------------------------------------

# Before the first fit: a directory that takes no file would be noticed after it.
.opal_grid_check_directory <- function(directory) {
  if (is.null(directory)) return(invisible())
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  file <- tempfile("check-", tmpdir = directory)
  on.exit(unlink(file))
  if (!dir.exists(directory) || !suppressWarnings(file.create(file))) {
    .opal_abort("grid_directory", sprintf(
      "opal_grid(): no file can be written in `directory`, '%s'. Give another one.", directory))
  }
}

# A fit whose checkpoint cannot be written is kept in the grid.
.opal_grid_write <- function(saved, path, label) {
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  written <- tryCatch({
    suppressWarnings(saveRDS(saved, temporary))
    file.rename(temporary, path)
  }, error = function(e) FALSE)
  if (!isTRUE(written)) {
    .opal_warn("grid_checkpoint", sprintf(paste(
      "opal_grid(): the checkpoint of scenario '%s' could not be written in '%s'. Its fit is in",
      "the result, but another run will fit it again."), label, dirname(path)))
  }
}

# The model of a checkpoint, which has to be that of `candidate`.
.opal_grid_read <- function(path, key, candidate) {
  model <- tryCatch({
    saved <- readRDS(path)
    stopifnot(is.list(saved), identical(saved$key, key),
              .opal_obj_hash_matches(saved$payload_id, saved$model),
              identical(saved$model$identity$target, candidate$identity$target))
    validate_opal_obj(saved$model, results = TRUE)
    saved$model
  }, error = function(e) NULL)
  if (is.null(model)) {
    stop("Invalid grid checkpoint '", path, "'. Delete the file, or use resume = FALSE, which ",
         "writes it again.", call. = FALSE)
  }
  model
}

# Scenarios -------------------------------------------------------------------------------

# What is given in place of the list, and configurations for 0.2.0's engine.
.opal_grid_check_form <- function(scenarios, v7) {
  if (inherits(scenarios, "opal_config")) {
    .opal_abort("grid_scenarios", paste(
      "opal_grid(): `scenarios` is one configuration. Give a named list of them, for example",
      "scenarios = list(base = cfg)."))
  }
  if (!v7 && is.list(scenarios) && any(vapply(scenarios, inherits, NA, "opal_config"))) {
    .opal_abort("grid_scenarios", paste(
      "opal_grid(): scenarios that are configurations need an `x` of the new engine, made with",
      "opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this `x`, of the engine of opal",
      "0.2.0, a scenario is a list of arguments of opal_update()."))
  }
}

# The scenarios of a grid on the new engine: a model is changed in its configuration only.
.opal_grid_check_scenarios <- function(x, scenarios) {
  if (!is.null(x[["pinned"]])) {
    .opal_abort("grid_point", paste(
      "opal_grid(): `x` is a point of a profile. The scenarios are configurations, which do not",
      "say what a point holds, so they would be fitted without it. Give the fit that was profiled",
      "as `x`. To hold a value in every scenario, fix it in the configurations with",
      "parameter_values(cfg, ..., init = , estimate = FALSE)."))
  }
  wrong <- names(scenarios)[!vapply(scenarios, inherits, NA, "opal_config")]
  if (!length(wrong)) return(invisible())
  .opal_abort("grid_scenarios", sprintf(paste(
    "opal_grid(): on the new engine every scenario is an opal_config object; %s %s not. Change",
    "a copy of the configuration of `x` with the verbs, for example",
    "low <- parameter_values(x$config, \"steepness\", init = 0.7), and give",
    "scenarios = list(base = x$config, low = low)."),
    .opal_enumerate(wrong, 10L, quote = TRUE), if (length(wrong) == 1L) "is" else "are"))
}

# The object of one of them, with the settings of a fit from `x`. A text of the set-up that an
# earlier scenario had is not repeated.
.opal_grid_object <- function(x, cfg, said) {
  setup <- .opal_say_once(opal_setup(cfg, engine = .opal_engine_of(x)), said, every = TRUE)
  opal_obj(setup, control = x$control, makeadfun_args = x$makeadfun_args,
           metadata = x$provenance$metadata)
}

#' Sample accepted members of an assessment grid
#' @param grid An `opal_grid` returned by [opal_grid()].
#' @param ... Arguments passed to [opal_mcmc()]. Use an explicit seed.
#' @return The grid with updated models and a `mcmc_passes` summary column.
#'   Failed fits are skipped, and failed sampling attempts remain in each model.
#'   A model in which nothing is estimated has no posterior: it is skipped with a
#'   message, and [opal_grid_draws()] then stops. An error in one member is a
#'   warning when an earlier member was sampled, whose draws are kept.
#' @details The draws are only in the returned grid, not in the checkpoints of
#'   [opal_grid()]: a run that is interrupted loses those of every member. For a
#'   long run sample the members one by one with [opal_mcmc()] and save each with
#'   [opal_save()].
#' @family assessment sensitivity
#' @export
opal_grid_mcmc <- function(grid, ...) {
  if (!inherits(grid, "opal_grid")) stop("Supply an opal_grid.")
  grid$summary$mcmc_passes <- FALSE
  said <- new.env()
  any_sampled <- FALSE
  for (i in seq_along(grid$models)) {
    model <- grid$models[[i]]
    if (is.null(model) || !identical(summary(model)$checks$fit, "passed")) next
    label <- names(grid$models)[i]
    if (.opal_is_v7(model)) {
      .opal_inform("grid_mcmc_scenario", sprintf("opal_grid_mcmc(): scenario '%s' (%d of %d)",
                                                 label, i, length(grid$models)))
    }
    # A member of a grid on the new engine can have been evaluated only.
    sampled <- tryCatch(.opal_say_once(opal_mcmc(model, ...), said), error = identity)
    if (inherits(sampled, "opal_mcmc_nothing_estimated")) {
      .opal_inform("grid_mcmc_fixed", sprintf(paste(
        "opal_grid_mcmc(): nothing is estimated in the scenario '%s', so it has no posterior",
        "and is not sampled."), label))
      next
    }
    if (inherits(sampled, "error")) {
      # Nothing is lost yet: a wrong argument, say, is the same for every member.
      if (!any_sampled) stop(sampled)
      .opal_warn("grid_mcmc_failed", sprintf(
        "opal_grid_mcmc(): scenario '%s' was not sampled: %s", label, conditionMessage(sampled)))
      next
    }
    any_sampled <- TRUE
    grid$models[[i]] <- sampled
    grid$summary$mcmc_passes[i] <- identical(summary(grid$models[[i]])$checks$mcmc, "passed")
  }
  grid
}

#' Select balanced posterior draws from a model grid
#' @param grid An `opal_grid` with accepted posteriors in every member.
#' @param n_per_model Number of draws selected without replacement per model.
#' @param seed Reproducible selection seed, restored on exit.
#' @return A table of model, chain, iteration, retained draw index, and equal
#'   model weights. Selection is balanced across chains within each model,
#'   with any remainder allocated to the first chains. Models are not silently
#'   dropped, and equal model weighting is an explicit assumption.
#' @family assessment sensitivity
#' @export
opal_grid_draws <- function(grid, n_per_model, seed = 123L) {
  if (!inherits(grid, "opal_grid") || !length(grid$models)) stop("Supply a non-empty opal_grid.")
  if (length(n_per_model) != 1 || !is.finite(n_per_model) || n_per_model < 1 || n_per_model != floor(n_per_model)) stop("Supply a positive integer draw count.")
  .opal_with_seed(seed, {
    out <- lapply(seq_along(grid$models), function(i) {
      x <- grid$models[[i]]
      if (is.null(x) || !identical(summary(x)$checks$mcmc, "passed")) {
        stop("Every grid member requires a current passing posterior check; '",
             names(grid$models)[i], "' has none.", call. = FALSE)
      }
      ids <- .opal_posterior_context(x)$ids
      count <- rep(n_per_model %/% x$mcmc$chains, x$mcmc$chains)
      if (n_per_model %% x$mcmc$chains) count[seq_len(n_per_model %% x$mcmc$chains)] <- count[seq_len(n_per_model %% x$mcmc$chains)] + 1L
      selected <- unlist(lapply(seq_along(count), function(chain) {
        available <- which(ids$chain == chain)
        if (count[chain] > length(available)) stop("Insufficient retained draws for balanced selection.")
        available[sample.int(length(available), count[chain])]
      }))
      cbind(model = names(grid$models)[i], ids[selected, ], weight = 1 / (length(grid$models) * n_per_model))
    })
    do.call(rbind, out)
  })
}
