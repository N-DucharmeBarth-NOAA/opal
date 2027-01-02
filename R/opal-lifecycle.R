#' Update an Opal model configuration
#'
#' Changes to the scientific configuration clear dependent fits, samples, and
#' reports. Metadata and optimiser controls do not alter the scientific target.
#' Defaults are resolved again when their upstream configuration changes.
#' @param x An `opal_obj`.
#' @param data,parameters,map,random,bounds,control,makeadfun_args As in [opal_obj()].
#' @param priors Optional replacement for `data$priors`.
#' @param lambdas Optional replacement for `data$lambdas`.
#' @param metadata Named metadata to merge.
#' @param phases Optional replacement for the phased-estimation setting, as
#'   in [opal_obj()]; `NULL` removes it.
#' @param outputs For an object of the new engine: another table of reported
#'   quantities in place of `x$config$outputs`. See the section on them.
#' @return An updated `opal_obj`; the input object is not modified.
#' @details
#' Changes to data, priors, lambdas, parameters, maps, random effects, bounds, or RTMB
#' construction settings clear dependent fits, posteriors, diagnostics, and
#' projections. Metadata is merged, and optimiser controls and `phases` can
#' change without invalidating results. A supplied map is retained unless explicitly replaced;
#' check its dimensions when changing parameter structure. A replacement
#' `data$catch_obs_ysf` with NA, NaN or infinite values is rejected with an
#' error of class `opal_data_catch_invalid`, as in [opal_obj()]. A replacement
#' `data` without `len_lower`, `len_upper` or `len_mid` gets them, or is an
#' error of class `opal_data_length_grid`, as in [opal_obj()]; so are `parameters`
#' without the `weight` that made `len_mid` unnecessary. Filling `len_mid`
#' changes the data, so it clears a stored fit made without it, even when
#' `data` is the object's own list. A
#' `parameters$log_cpue_q` whose length is neither 1 nor the index count (`data$n_index`, or
#' the largest CPUE index when that is higher) is an
#' error of class `opal_obj_index_q_length`, as in [opal_obj()].
#'
#' An object of the new engine (`opal_setup(cfg, engine = "event_walk")`) keeps its
#' configuration, which has to describe the model. `data`, `parameters`, `map`,
#' `random`, `bounds`, `priors` and `lambdas` are therefore an error of class
#' `opal_update_configured`, which names the function that changes the
#' configuration instead: change it there, run [opal_setup()] and make a new
#' object. To start a fit from other values, use `opal_fit(x, start = )`: the
#' model stays the same, while `parameter_values(init = )` under the default
#' preset also moves the default prior of the parameter. `control`, `phases`,
#' `makeadfun_args` and `metadata` work as above.
#'
#' @section Reported quantities:
#' The table `outputs` of a configuration says which quantities get a standard
#' error. With the new engine it can be changed before and after a fit:
#' `opal_update(fit, outputs = )` keeps the fit, its check and the posterior
#' draws, optimises nothing, and stores the values and standard errors at the
#' estimates. `opal_derived(fit, "outputs")` gives them as a table, one row
#' for each quantity, time and partition.
#'
#' A row is reported when `adreport` is `TRUE`. The quantities are
#' `"spawning_biomass"`, `"dynamic_unfished_spawning_biomass"`,
#' `"static_depletion"` and `"dynamic_depletion"` (reported by default),
#' `"recruitment"`, `"numbers"` (over the ages from `age_lower` to `age_upper`, in
#' years; `NA` is no limit) and `"vulnerable_biomass"`, what the index named in
#' `target` sees at the time of each of its observations, in the model's unit of
#' biomass or, for an index in numbers, of numbers (column `units`). `by_partition = TRUE` gives the values of each partition.
#'
#' [opal_fit()] and [opal_attach_fit()] calculate the values after their check
#' when the table is not the default one. For the default rows, which would make every fit take
#' longer, use `opal_update(fit, outputs = fit$config$outputs)`.
#'
#' The standard errors are those of the delta method ([RTMB::sdreport()]). They are
#' `NA`, with a message that says why, where [opal_estimates()] gives none: when
#' the Hessian is not positive definite, a parameter is at a bound, or the fit
#' stopped short of its optimum. They are also `NA` for a value that is 0 or that no
#' estimate changes. A fit whose stored objective the model no longer gives is
#' an error of class `opal_update_outputs_objective`.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' labelled <- opal_update(assessment, metadata = list(label = "Baseline"))
#' summary(labelled)
#' \donttest{
#' # Numbers at ages 2 to 5 with standard errors, after a fit on the new engine.
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' fit <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5)
#' outputs <- fit$config$outputs
#' row <- outputs$quantity == "numbers"
#' outputs$adreport[row] <- TRUE
#' outputs$age_lower[row] <- 2
#' outputs$age_upper[row] <- 5
#' fit <- opal_update(fit, outputs = outputs)
#' tail(opal_derived(fit, "outputs"))
#' }
#' @export
opal_update <- function(x, data, parameters, map, random, bounds, control,
                        makeadfun_args, priors, metadata, lambdas, phases, outputs) {
  if (!missing(outputs)) x <- .opal_outputs_replaced(x)
  validate_opal_obj(x)
  old <- x
  supplied <- as.list(match.call())[-1L]
  supplied$x <- NULL
  # After this no part of the model of a v7 object can change but `makeadfun_args`, and what
  # is said of `data` below compares NULL with NULL.
  if (.opal_is_v7(x)) .opal_update_check_v7(names(supplied), x)
  if (!missing(outputs) && !.opal_is_v7(x)) .opal_update_refuse_outputs()
  configuration <- c("data", "parameters", "map", "random", "bounds", "makeadfun_args")
  for (name in intersect(names(supplied), configuration)) {
    value <- get(name, inherits = FALSE)
    if (name == "data") {
      value <- .opal_sanitize_tables(value)
      .opal_validate_catch_observations(value)
      value <- .opal_fill_length_grid(value)
    }
    x[name] <- list(value)
    # The plot tables of a configured object describe its steps and series: a
    # changed data list may no longer fit them, so they are dropped (plots then
    # use the engine's numbers; run opal_setup() again to keep the names).
    if (name == "data" && !identical(old$data, value)) x$configuration$setup <- NULL
    if (name %in% c("parameters", "map", "bounds")) {
      x$configuration$origins[[name]] <- if (is.null(value)) "unresolved" else "supplied"
    }
  }
  if (!missing(priors)) x$data["priors"] <- list(priors)
  if (!missing(lambdas)) x$data["lambdas"] <- list(lambdas)
  if (!missing(control)) x["control"] <- list(control)
  if (!missing(phases)) x["phases"] <- list(.opal_phases_plain(phases))
  if (!missing(metadata)) {
    .opal_validate_named_list(metadata, "metadata")
    x$provenance$metadata <- utils::modifyList(x$provenance$metadata, metadata)
  }
  upstream <- !identical(old$data, x$data) || !identical(old$parameters, x$parameters)
  if (upstream && missing(map) && old$configuration$origins$map != "supplied") {
    x["map"] <- list(NULL)
    x$configuration$origins$map <- "unresolved"
  }
  if (!identical(old$data, x$data) && missing(parameters) &&
      old$configuration$origins$parameters == "default") {
    x["parameters"] <- list(NULL)
    x$configuration$origins$parameters <- "unresolved"
  }
  if ("makeadfun_args" %in% names(supplied) && is.list(makeadfun_args)) {
    .opal_check_makeadfun_duplicates(makeadfun_args)
  }
  # The same check as opal_obj() for the new data and the parameters that stay:
  # default parameters were just reset and are resolved again at build (#338).
  if (any(c("data", "parameters") %in% names(supplied))) {
    .opal_validate_index_q_length(x$data, x$parameters)
    # Only checked: the grid of a stored list is filled at build.
    .opal_require_len_mid(.opal_fill_length_grid(x$data), x$parameters)
  }
  if (!identical(old$data$lambdas, x$data$lambdas) || "data" %in% names(supplied)) {
    resolved_lambdas <- get_lambdas(x$data)
    if (resolved_lambdas$penalty < 1) {
      warning("A penalty lambda below 1 weakens crash and posfun penalties.", call. = FALSE)
    }
  }
  if ((upstream || !identical(old$map, x$map) || !identical(old$random, x$random)) &&
      missing(bounds) && old$configuration$origins$bounds != "supplied") {
    x["bounds"] <- list(NULL)
    x$configuration$origins$bounds <- "unresolved"
  }
  if (!identical(.opal_obj_identity(x)$target, old$identity$target) &&
      !identical(.opal_obj_identity(x, legacy = TRUE)$target, old$identity$target)) {
    x["build"] <- list(NULL)
    x$fit <- .opal_fit_empty()
    x["mcmc"] <- list(NULL)
    x$mcmc_history <- list()
    x$derived <- list()
    x$validation <- list()
  }
  if (!missing(outputs)) x <- .opal_update_outputs(x, outputs)
  .opal_obj_portable(unclass(x), "opal_obj")
  .opal_obj_seal(x)
}

#' Attach an externally optimised Opal fit
#' @param x A configured `opal_obj`.
#' @param opt Optimiser result with named `par`, `objective`, and `convergence`.
#' @param check Run fitting diagnostics after attachment.
#' @param check_args Named arguments passed to [opal_check()].
#' @param diagnostics Named list of portable optimisation diagnostics stored as
#'   `x$fit$diagnostics`, replacing any held by `x`. The default `list()`
#'   stores none. [opal_fit()] stores its record here under `optimisation`
#'   (`n_passes`, `passes` and, when they apply, `start`, `newton` and
#'   `attach`, the retry of the final attach);
#'   custom-optimiser workflows can record timings, gradients or multi-start
#'   results the same way instead of in provenance metadata. Diagnostics are
#'   not part of the fit identity. [opal_compare()] and [opal_phase_records()]
#'   read `optimisation$elapsed` as `list(build, passes, total)` (seconds);
#'   a single number counts as the total, and any other shape reads as `NA`.
#' @return A fitted `opal_obj`.
#' @description
#' Attach a result from an external optimiser to the configuration that produced
#' it. The objective, parameter layout, and bounds are verified before retaining
#' the point. For ordinary optimisation, use [opal_fit()].
#'
#' On an object that is already fitted and has random effects, the point is
#' evaluated with the inner (Laplace) optimisation starting from the
#' configured random effects, as for an unfitted object, not from the stored
#' fit's; reattaching a stored optimum can therefore change its
#' `last_par_best` in the last digits. A fit that [opal_fit()] attached
#' through its retry from the fitted random effects (see there) may not
#' re-attach from the configured random effects.
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' # Reattach the already verified optimum; no optimisation is performed.
#' assessment <- opal_attach_fit(assessment, assessment$fit$opt, check = FALSE)
#' @export
opal_attach_fit <- function(x, opt, check = TRUE, check_args = list(),
                            diagnostics = list()) {
  x <- .opal_attach_fit(x, opt, check = check, check_args = check_args,
                        diagnostics = diagnostics)
  if (check) .opal_outputs_after_fit(x) else x
}

# The object `x`, in which nothing is estimated, with its starting values as the fit and the
# check of it, for a table that has such a model beside fitted ones.
.opal_attach_start <- function(x, check = TRUE, check_args = list()) {
  x <- opal_build(x)
  # As at the start of a fit.
  warned <- .opal_warn_bias_below_one(x)
  x <- .opal_muffle_init_note(
    .opal_attach_fit(x, list(par = opal_rtmb(x)$par, objective = x$build$objective,
                             convergence = 0L), check = check, check_args = check_args,
                     estimates = FALSE), warned)
  if (check) .opal_outputs_after_fit(x) else x
}

# `random_start`: the random-effect values (length of the runtime's random
# vector) to retry from. The attach starts from the configured random effects,
# as for any first fit (#261); only if the attach evaluation errors (a
# non-finite objective, or one that differs from `opt$objective`, at `opt$par`)
# is it retried once from `random_start`. opal_fit() passes
# the conditional modes of the runtime it has just optimised: from rdev = 0 the
# final attach of an io-yft fit gave a non-finite objective after nlminb had
# converged. An attach that does not fail is unchanged. After a retry,
# `last_par_best` can differ from a first attach's in about the 9th digit, and
# the retry is recorded in `diagnostics$optimisation$attach`.
# `estimates`: whether the model has to have something to estimate (.opal_attach_start()).
.opal_attach_fit <- function(x, opt, check = TRUE, check_args = list(),
                             diagnostics = list(), random_start = NULL, estimates = TRUE) {
  .opal_validate_named_list(diagnostics, "diagnostics")
  .opal_obj_portable(diagnostics, "diagnostics")
  if (estimates) .opal_check_estimates_any(x, "opal_attach_fit")
  x <- opal_build(x)
  .opal_obj_flag(check, "check")
  # Building the runtime is outside the retry: a construction error (taping the
  # Hessian, memory) does not depend on the random-effect start and propagates
  # as on dev. Only the attach evaluation is retried.
  build_runtime <- function(start = NULL) {
    object <- .opal_refit_runtime(x)
    # The same slots as the start reset after a check-time evaluation (#232).
    if (!is.null(start)) .opal_runtime_reset_random(object, start)
    # Capture exactly the supplied point, even when it is worse than an earlier
    # evaluation. RTMB's best-so-far state must not silently substitute a point.
    object$env$value.best <- Inf
    object
  }
  attach_runtime <- function(object) {
    opt <- .opal_check_opt(object, opt)
    point <- .opal_check_fit_point(object, opt, x$bounds)
    .opal_obj_portable(opt, "opal_fit")
    list(object = object, opt = opt, parameters = point$parameters)
  }
  retried <- NULL
  first <- build_runtime()
  if (!is.null(random_start)) {
    # Checked before the first attempt, so a bad start is never silent.
    stopifnot(is.numeric(random_start), all(is.finite(random_start)),
              length(random_start) == length(first$env$random))
  }
  # Only a failure of the attach evaluation at `opt$par` is retried (classed
  # `opal_attach_eval_error` in .opal_check_fit_point()); an invalid `opt`, a layout or
  # bounds error and the like propagate as on dev.
  attached <- if (is.null(random_start)) attach_runtime(first) else {
    tryCatch(attach_runtime(first), opal_attach_eval_error = function(e) {
      retried <<- trimws(strsplit(conditionMessage(e), "\n", fixed = TRUE)[[1L]][1L])
      .opal_inform("fit_attach_retry", paste0(
        "The final attach from the configured random effects failed: ",
        retried, " Retrying from the fitted random effects."))
      # Free the failed attempt's tapes before taping a second runtime.
      first <<- NULL
      gc(verbose = FALSE)
      second <- build_runtime(random_start)
      tryCatch(attach_runtime(second), error = function(e2) {
        .opal_abort("fit_attach_failed", paste0(
          "The final attach failed from the configured random effects (",
          retried, ") and again from the fitted random effects (the second ",
          "attach evaluation): ", conditionMessage(e2)))
      })
    })
  }
  if (!is.null(retried)) {
    diagnostics$optimisation$attach <- list(retried = TRUE, error = retried)
  }
  object <- attached$object
  opt <- attached$opt
  # The mark of the new engine's lists, which RTMB drops; NULL, so no change, for 0.2.0's.
  attr(attached$parameters, "engine") <- attr(x$parameters, "engine")
  x$fit <- list(opt = opt, parameters = attached$parameters,
                last_par_best = object$env$last.par.best,
                diagnostics = diagnostics, estimability = NULL)
  object$par <- opt$par
  object$opt <- opt
  x$derived <- list()
  x$validation$fit <- NULL
  x <- .opal_obj_seal(x)
  .opal_cache_put(.opal_obj_cache, .opal_obj_runtime_id(x), object)
  # The point was just verified: opal_build() of this fit need not rebuild it.
  .opal_cache_record_checked(.opal_obj_runtime_id(x))
  .opal_warn_catch_not_taken(x)
  if (check) x <- .opal_run_check(x, "fit", check_args)
  x
}

# The runtime a fit is optimised and attached on (opal_fit()'s object path,
# opal_attach_fit()). Precondition: called after opal_build(x), which checked
# the start (or returned a runtime checked when it was cached); on an unbuilt
# object the start check would be skipped. For a random-effect object it is built
# without evaluating the configured start, from an unfitted copy if `x` is
# fitted:
# * a fitted object's runtime starts each Laplace inner optimisation from the
#   stored fit's random effects (#261), so a refit (opal_fit(x, start = ...),
#   opal_multistart() around a fit, opal_attach_fit() on a fitted object)
#   would solve the inner problems at its new points from the old fit's random
#   effects, which may be far from theirs, and the inner solve can fail. Here
#   the inner start is the configured random effects, as for a first fit. The
#   default start stays the fitted optimum;
# * for an unfitted object, opal_build() has checked the start (the
#   precondition), so a first fit runs the start check once, not once per
#   runtime (#279). The
#   runtime is a newly constructed one, as after the check's reset.
# Fixed-effect objects keep opal_rtmb(): without random effects an evaluation
# does not depend on earlier ones, and its start check is one evaluation.
.opal_refit_runtime <- function(x) {
  if (!length(x$random)) return(opal_rtmb(x, fresh = TRUE))
  object <- .opal_obj_make_runtime(.opal_obj_unfitted(x), check = FALSE)
  if (!is.null(x$fit$opt)) object$par <- x$fit$opt$par
  object
}

# `x` without its fit, for building a runtime at the configured start.
.opal_obj_unfitted <- function(x) {
  x$fit <- .opal_fit_empty()
  x
}

# The control of nlminb() for an object without its own.
.opal_default_control <- list(eval.max = 10000L, iter.max = 10000L)

# Fit an opal_obj: opal_fit()'s object path. Kept as named steps (arguments,
# start, passes, Newton polish, attach and check) so that changes to one step
# (start values, progress output, per-pass records, phases) touch one place.
.opal_optimise <- function(x, n_passes = 2L, control = NULL,
                           check = TRUE, check_args = list(), newton_steps = NULL,
                           verbose = 0L, start = NULL) {
  validate_opal_obj(x)
  verbose <- .opal_optimise_check_args(x, n_passes, check, newton_steps, verbose)
  # It decides about the last steps, also of a fit that is not checked.
  if (is.null(newton_steps) && .opal_is_v7(x)) .opal_last_steps_limit(check_args)
  started <- proc.time()[["elapsed"]]
  if (!is.null(control)) x <- opal_update(x, control = control)
  .opal_check_estimates_any(x, "opal_fit")
  x <- opal_build(x)
  object <- .opal_refit_runtime(x)
  if (verbose >= 2L) .opal_optimise_trace_inner(object)
  start <- .opal_optimise_start(x, object, start)
  if (verbose >= 1L && start$supplied) {
    .opal_progress("start ", if (is.null(start$label)) "supplied" else start$label)
  }
  effective_control <- .opal_fit_or(x$control, .opal_default_control)
  # Everything before the first pass: control update, opal_build(), the tape.
  build <- proc.time()[["elapsed"]] - started
  # Phases before the last (#186); with one phase, nothing changes.
  sets <- .opal_phase_sets(x$phases, x$parameters, x$map, .opal_phase_random(x))
  # Warnings about the model that is fitted (#359, #368): after the build, so
  # they see the resolved parameters and map, and after the argument checks.
  if (check) .opal_validate_check_args(check_args)
  warned <- .opal_warn_fit_start(x)
  phased <- NULL
  last_par <- start$par
  if (length(sets) > 1L) {
    # From a start that is given, what it does not name (the random effects) starts at the values of
    # the object, as without phases, not at those of an earlier fit. The 0.2.0 engine keeps those.
    from <- if (start$supplied && .opal_is_v7(x)) .opal_obj_unfitted(x) else x
    early <- .opal_phase_model(from, object, start$par)
    phased <- .opal_optimise_phases(early$x, early$object, sets, early$par, effective_control,
                                    n_passes, verbose)
    last_par <- .opal_phase_last_start(x, object, phased$par)
    if (verbose >= 1L) {
      .opal_progress("phase ", length(sets), "/", length(sets), ": all ",
                     length(last_par), " parameters free",
                     if (length(x$random)) paste0(" (random effects ",
                       paste(x$random, collapse = ", "), " integrated out)"))
    }
  }
  last_started <- proc.time()[["elapsed"]]
  run <- .opal_optimise_passes(object, last_par, x$bounds, effective_control, n_passes,
                               verbose)
  if (!is.null(phased)) {
    phased$records[[length(sets)]] <- .opal_phase_last_record(
      x, object, sets[[length(sets)]], length(sets), run,
      proc.time()[["elapsed"]] - last_started)
  }
  polished <- if (is.null(newton_steps)) {
    .opal_optimise_last_steps(x, object, run$opt, check_args, verbose)
  } else {
    .opal_optimise_asked_steps(x, object, run$opt, newton_steps, verbose)
  }
  # Up to here: building, the passes and the polish; not attaching or checking.
  elapsed <- list(build = build, passes = run$elapsed,
                  total = proc.time()[["elapsed"]] - started)
  x <- .opal_muffle_init_note(
    .opal_optimise_attach(x, object, polished$opt, effective_control, n_passes,
                          run$passes, polished$newton, check, check_args,
                          start = start, elapsed = elapsed,
                          phases = phased$records), warned)
  if (check) x <- .opal_outputs_after_fit(x)
  .opal_optimise_report_end(x, check, proc.time()[["elapsed"]] - started, verbose)
  x
}

# Stops `fn`, opal_fit() or opal_attach_fit(), when an object of the new engine has no fixed effect
# to estimate: nlminb() would stop with an error about its arguments, and an empty `opt` is no fit.
# An object of 0.2.0 stops before, in opal_obj(). An object that was changed by hand, or that is
# of a later contract, is told that first.
.opal_check_estimates_any <- function(x, fn) {
  if (!.opal_is_v7(x) || length(x$bounds$lower)) return(invisible())
  validate_opal_obj(x)
  .opal_obj_same_contract(x)
  .opal_abort("fit_nothing_estimated", paste0(
    fn, "(): there is nothing to estimate: every parameter of the model is fixed",
    if (.opal_obj_has_random(x)) " or a random effect",
    ". opal_report(x) and opal_diagnose(x) give the model at its starting values. ",
    "To estimate a parameter, set it in the configuration, for example with ",
    "cfg <- parameter_values(cfg, \"B0\", estimate = TRUE), and run opal_setup() and opal_obj() ",
    "again.", if (length(.opal_averaged(x))) paste0(
      " Or do not average over catchability, so that it is a fixed effect: ", .opal_average_off),
    .opal_point_advice(x)))
}

# Validates opal_fit()'s object-path arguments; returns the verbosity level.
.opal_optimise_check_args <- function(x, n_passes, check, newton_steps,
                                      verbose = 0L) {
  verbose <- .opal_verbose_level(verbose)
  .opal_obj_flag(check, "check")
  if (length(n_passes) != 1L || !is.numeric(n_passes) ||
      !is.finite(n_passes) || n_passes < 1 || n_passes != as.integer(n_passes)) {
    stop("`n_passes` must be a positive integer.", call. = FALSE)
  }
  # NULL: opal decides (.opal_optimise_last_steps()).
  newton_steps <- newton_steps %||% 0L
  if (length(newton_steps) != 1L || !is.numeric(newton_steps) ||
      !is.finite(newton_steps) || newton_steps < 0 ||
      newton_steps != as.integer(newton_steps)) {
    stop("`newton_steps` must be a non-negative integer.", call. = FALSE)
  }
  if (newton_steps > 0L && length(x$random)) {
    warning("`newton_steps` is ignored for models with random effects; ",
            "the last nlminb() pass is kept.", call. = FALSE)
  }
  verbose
}

# opal_fit(verbose = ) as an integer level 0, 1 or 2 (TRUE and FALSE are 1
# and 0). A display setting only: never stored on the object.
.opal_verbose_level <- function(verbose) {
  if (is.logical(verbose) && length(verbose) == 1L && !is.na(verbose)) {
    return(as.integer(verbose))
  }
  if (length(verbose) != 1L || !is.numeric(verbose) || !is.finite(verbose) ||
      !verbose %in% 0:2) {
    stop("`verbose` must be 0, 1 or 2 (or TRUE or FALSE).", call. = FALSE)
  }
  as.integer(verbose)
}

.opal_progress <- function(...) message("opal_fit: ", ...)

.opal_format_gradient <- function(x) {
  if (length(x) != 1L || !is.finite(x)) return("n/a")
  formatC(x, format = "e", digits = 2)
}

.opal_format_seconds <- function(x) sprintf("%.1f s", x)

# Level 2: RTMB's inner-optimisation output for random-effect models, on this
# transient object only (opal builds runtimes with silent = TRUE).
.opal_optimise_trace_inner <- function(object) {
  if (!length(object$env$random)) return(invisible(NULL))
  env <- object$env
  env$silent <- FALSE
  env$tracemgc <- TRUE
  env$inner.control$trace <- TRUE
  invisible(NULL)
}

# The point the first nlminb() pass starts from: opal_fit(start = ),
# validated, or the runtime's own start. Returns list(label, par), with
# `supplied` FALSE for the default start (which is not recorded).
.opal_optimise_start <- function(x, object, start = NULL) {
  supplied <- .opal_fit_start(start, object, x$bounds)
  # A fitted object goes on from its optimum, which the new fit replaces.
  if (is.null(supplied)) {
    return(list(label = NULL, par = object$par, supplied = FALSE, refit = !is.null(x$fit$opt)))
  }
  c(supplied, list(supplied = TRUE))
}

# Sequential nlminb() passes, each starting where the previous one stopped.
# Returns the last pass's result, the list of all passes and each pass's
# elapsed time in seconds. With verbose >= 1, reports one line per pass; its
# max gradient is the last one nlminb() asked for when that was at the
# returned point, so the line costs no evaluation of a random-effect model.
# With verbose = 2, nlminb()'s own trace is on for these calls only (a
# `trace` already in `control` is kept).
.opal_optimise_passes <- function(object, start, bounds, control, n_passes,
                                  verbose = 0L) {
  passes <- vector("list", n_passes)
  elapsed <- numeric(n_passes)
  fn <- object$fn
  gr <- object$gr
  last_gradient <- NULL
  if (verbose >= 1L) {
    gr <- function(par) {
      value <- object$gr(par)
      last_gradient <<- list(par = par, max = max(abs(value)))
      value
    }
  }
  if (verbose >= 2L && is.null(control$trace)) control$trace <- 1L
  for (pass in seq_len(n_passes)) {
    if (verbose >= 2L) .opal_progress("pass ", pass, "/", n_passes, " (nlminb trace)")
    pass_started <- proc.time()[["elapsed"]]
    opt <- stats::nlminb(start, fn, gr,
                         lower = bounds$lower, upper = bounds$upper,
                         control = control)
    elapsed[[pass]] <- proc.time()[["elapsed"]] - pass_started
    passes[[pass]] <- opt
    start <- opt$par
    if (verbose >= 1L) {
      max_gradient <- .opal_optimise_max_gradient(object, opt$par, last_gradient)
      .opal_progress("pass ", pass, "/", n_passes, ": objective ",
                     formatC(opt$objective, format = "f", digits = 6),
                     ", convergence ", opt$convergence,
                     ", max gradient ", .opal_format_gradient(max_gradient),
                     ", ", opt$iterations, " iterations, ",
                     .opal_format_seconds(elapsed[[pass]]))
    }
  }
  list(opt = opt, passes = passes, elapsed = elapsed)
}

# Max gradient at the end of a pass for the progress line. Uses the gradient
# nlminb() last evaluated if it was at `par`. Otherwise evaluates it, for
# fixed-effect models only: there the extra evaluation leaves the optimiser's
# path unchanged, whereas for a Laplace model it would move the starting
# point of the next inner optimisation.
.opal_optimise_max_gradient <- function(object, par, last_gradient) {
  if (!is.null(last_gradient) && identical(unname(last_gradient$par), unname(par))) {
    return(last_gradient$max)
  }
  if (length(object$env$random)) return(NA_real_)
  max(abs(object$gr(par)))
}

# Optional Newton polish of the last pass (issue #178). Returns the possibly
# updated optimum and the polish record (NULL when no steps were requested).
.opal_optimise_polish <- function(object, opt, bounds, newton_steps,
                                  verbose = 0L) {
  if (newton_steps <= 0L) return(list(opt = opt, newton = NULL))
  polish_started <- proc.time()[["elapsed"]]
  newton <- .opal_newton_polish(object, opt$par, bounds$lower,
                                bounds$upper, max_steps = newton_steps)
  newton$elapsed <- proc.time()[["elapsed"]] - polish_started
  if (newton$steps > 0L) {
    opt$par <- newton$par
    opt$objective <- newton$objective
    opt$message <- paste0(opt$message, " + Newton polish (",
                          newton$steps, if (newton$steps == 1L) " step)" else " steps)")
  }
  newton$par <- NULL
  if (verbose >= 1L) {
    .opal_progress("Newton polish: ", newton$steps,
                   if (newton$steps == 1L) " step" else " steps",
                   ", max gradient ", .opal_format_gradient(newton$max_gradient_before),
                   " -> ", .opal_format_gradient(newton$max_gradient_after),
                   ", stopped: ", .opal_newton_stop_reason(newton$stopped))
    if (identical(newton$stopped, "not_pd")) {
      note <- .opal_blas_note("the Hessian test fail")
      if (nzchar(note)) .opal_progress(sub("^\n", "", note))
    }
  }
  list(opt = opt, newton = newton)
}

# What a fit does without `newton_steps` (decided 2027-01-01): on the new engine and without random
# effects at most 5 Newton steps, when nlminb() stopped with a gradient above the limit of the check.
# They are taken whether the fit is checked or not, so that it does not depend on that. The record
# has `automatic` and the gradient that was judged, that of the parameters not held at a bound.
.opal_optimise_last_steps <- function(x, object, opt, check_args, verbose) {
  none <- list(opt = opt, newton = NULL)
  if (!.opal_is_v7(x) || length(object$env$random)) return(none)
  # That fit is not finished, and the check fails all the same.
  if (.opal_at_limit(opt)) return(none)
  limit <- .opal_last_steps_limit(check_args)
  before <- .opal_largest_gradient(x, object, opt$par)
  # One that is not finite has no step.
  if (!isTRUE(before > limit)) return(none)
  out <- .opal_optimise_polish(object, opt, x$bounds, 5L, verbose)
  after <- if (out$newton$steps) .opal_largest_gradient(x, object, out$opt$par) else before
  out$newton <- c(out$newton, list(automatic = TRUE, max_gradient_kkt_before = before,
                                   max_gradient_kkt_after = after))
  said <- .opal_condition("fit_newton_steps", sprintf(paste(
    "opal_fit(): the optimiser stopped with a largest gradient of %s, above %s, so opal %s.",
    "newton_steps = 0 switches this off."), .opal_format_apart(before, limit, 2L), format(limit),
    if (out$newton$steps) {
      sprintf("took %d Newton step%s%s: now %s", out$newton$steps,
              if (out$newton$steps == 1L) "" else "s",
              if (out$newton$elapsed > 5) paste(" in", .opal_format_seconds(out$newton$elapsed)) else "",
              format(signif(after, 2)))
    } else {
      sprintf("tried a Newton step, which was not possible (%s)",
              .opal_newton_stop_reason(out$newton$stopped))
    }), "message")
  said$steps <- out$newton$steps
  message(said)
  out
}

# The limit of the gradient that applies to a fit with these `check_args`.
.opal_last_steps_limit <- function(check_args) {
  limit <- (if (is.list(check_args)) check_args[["gradient_tolerance"]]) %||%
    formals(opal_check)$gradient_tolerance
  if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) || limit <= 0) {
    stop("Diagnostic thresholds must be positive finite scalars.", call. = FALSE)
  }
  limit
}

# Whether nlminb() stopped at its limit of iterations or evaluations.
.opal_at_limit <- function(opt) {
  !identical(as.integer(opt$convergence), 0L) && any(grepl("limit reached", opt$message, fixed = TRUE))
}

# The Newton steps that the user asks for. On the new engine the record has the gradient that the
# check judges, as above, for the line in print().
.opal_optimise_asked_steps <- function(x, object, opt, newton_steps, verbose) {
  own <- .opal_is_v7(x) && !length(object$env$random) && newton_steps > 0
  before <- if (own) .opal_largest_gradient(x, object, opt$par)
  out <- .opal_optimise_polish(object, opt, x$bounds, newton_steps, verbose)
  if (own) {
    out$newton <- c(out$newton, list(
      automatic = FALSE, max_gradient_kkt_before = before,
      max_gradient_kkt_after = .opal_largest_gradient(x, object, out$opt$par)))
  }
  out
}

# The largest gradient at `par` without the parameters held at a bound.
.opal_largest_gradient <- function(x, object, par) {
  .opal_kkt_gradient(par, object$gr(par), x$bounds$lower, x$bounds$upper)$max_gradient_kkt
}

# Evaluates `code`, one of the several fits of the function `fn`, without the message on the Newton
# steps, and counts it in `said`; .opal_inform_steps() gives one for all.
.opal_count_steps <- function(code, said) {
  withCallingHandlers(code, opal_fit_newton_steps = function(m) {
    said$newton <- c(said$newton, m$steps)
    invokeRestart("muffleMessage")
  })
}

# `n`: how many fits there were, where that is known.
.opal_inform_steps <- function(fn, said, n = NULL) {
  if (is.null(said$newton)) return(invisible())
  .opal_inform("fit_newton_steps", sprintf(paste(
    "%s(): in %d of %s fits the optimiser stopped with a gradient above the limit. %s",
    "Each fit has the record. newton_steps = 0 switches this off."),
    fn, length(said$newton), if (is.null(n)) "its" else format(n), if (all(said$newton > 0L)) {
      "opal took Newton steps there."
    } else if (any(said$newton > 0L)) {
      sprintf("opal took Newton steps in %d of them; in %d no step was possible.",
              sum(said$newton > 0L), sum(said$newton == 0L))
    } else {
      "opal tried Newton steps there, but none was possible."
    }))
}

.opal_newton_stop_reason <- function(stopped) {
  reasons <- c(target = "gradient below target",
               max_steps = "step limit reached",
               not_pd = "Hessian not positive definite",
               no_decrease = "no step decreased the objective",
               bounds = "all parameters held at bounds",
               non_finite = "non-finite objective or gradient",
               random_effects = "random effects (no steps taken)",
               no_hessian = "no Hessian available")
  if (stopped %in% names(reasons)) reasons[[stopped]] else stopped
}

# Attaches the optimum with its optimisation record (including the gradient
# at the final point, from `object`), then runs opal_check().
.opal_optimise_attach <- function(x, object, opt, control, n_passes, passes,
                                  newton, check, check_args, start = NULL,
                                  elapsed = NULL, phases = NULL) {
  x$control <- control
  optimisation <- list(n_passes = n_passes, passes = passes)
  if (isTRUE(start$supplied)) optimisation$start <- start[c("label", "par")]
  if (isTRUE(start$refit)) optimisation$continued_from <- unname(start$par)
  if (!is.null(newton)) optimisation$newton <- newton
  if (!is.null(phases)) optimisation$phases <- phases
  # The gradient at the final point (after any Newton steps), one gr() call.
  gradient <- as.vector(object$gr(opt$par))
  names(gradient) <- names(opt$par)
  optimisation$gradient <- gradient
  optimisation[c("max_gradient", "max_gradient_kkt", "kkt_masked")] <-
    .opal_kkt_gradient(opt$par, gradient, x$bounds$lower, x$bounds$upper)
  # A random-effect fit's last phase ends at the final point (#187).
  last <- length(optimisation$phases)
  if (last && is.null(optimisation$phases[[last]]$max_gradient)) {
    if (!identical(unname(optimisation$phases[[last]]$par), unname(opt$par))) {
      stop("The last phase did not end at the final point.", call. = FALSE)
    }
    optimisation$phases[[last]][c("max_gradient", "max_gradient_kkt", "kkt_masked")] <-
      optimisation[c("max_gradient", "max_gradient_kkt", "kkt_masked")]
  }
  if (!is.null(elapsed)) optimisation$elapsed <- elapsed
  # The attach starts from the configured random effects (#261); if that
  # errors it is retried once from the modes found here.
  x <- .opal_attach_fit(x, opt, check = FALSE,
                        diagnostics = list(optimisation = optimisation),
                        random_start = if (length(object$env$random)) {
                          modes <- object$env$last.par.best[object$env$random]
                          if (all(is.finite(modes))) modes
                        })
  if (check) x <- .opal_run_check(x, "fit", check_args)
  .opal_obj_seal(x)
}

# Final progress line: total elapsed time and the opal_check() result.
.opal_optimise_report_end <- function(x, check, elapsed, verbose) {
  if (verbose < 1L) return(invisible(NULL))
  record <- x$validation$fit
  result <- if (!check) {
    "check not run (check = FALSE)"
  } else if (isTRUE(record$passes)) {
    at_bounds <- record$metrics$at_bounds
    if (is.data.frame(at_bounds) && nrow(at_bounds)) {
      # The gradient that decided (#288); the held parameters are named.
      paste0("check passed, converged at bounds (max gradient of the free ",
             "parameters ", .opal_format_gradient(record$metrics$max_gradient_kkt),
             "; at bounds: ", .opal_at_bounds_names(at_bounds), ")")
    } else {
      paste0("check passed (max gradient ",
             .opal_format_gradient(record$metrics$max_gradient), ")")
    }
  } else {
    # The deciding gradient: that of the parameters not held at a bound, named
    # as on the passed line (#338).
    kkt <- record$metrics$max_gradient_kkt
    paste0("check failed (max gradient ",
           if (!is.null(kkt)) "of the free parameters ",
           .opal_format_gradient(.opal_fit_or(kkt, record$metrics$max_gradient)),
           "); see the warning")
  }
  .opal_progress("done in ", .opal_format_seconds(elapsed), "; ", result)
}

# How close to a bound a parameter counts as at it (#288): 1e-6 of the bound
# range when both bounds are finite, else 1e-8 of the bound's magnitude (at
# least 1e-8). nlminb() leaves an active parameter on its bound, so this only
# keeps wide ranges from needing an exact hit.
.opal_bound_tolerance <- function(lower, upper) {
  range <- upper - lower
  ifelse(is.finite(range), 1e-6 * range,
         1e-8 * pmax(1, ifelse(is.finite(lower), abs(lower),
                               ifelse(is.finite(upper), abs(upper), 1))))
}

# Parameters held at a bound by the Karush-Kuhn-Tucker conditions: within
# `tolerance` of a bound with the gradient of the minimised objective pointing
# out of the feasible region (at the lower bound g > 0, at the upper g < 0).
# Shared by the Newton polish and the masked gradient (issue #183).
# `tolerance` NULL uses .opal_bound_tolerance() (#288).
.opal_kkt_held <- function(par, gradient, lower = NULL, upper = NULL,
                           tolerance = NULL) {
  n <- length(par)
  lower <- if (is.null(lower)) rep(-Inf, n) else rep_len(as.numeric(lower), n)
  upper <- if (is.null(upper)) rep(Inf, n) else rep_len(as.numeric(upper), n)
  if (is.null(tolerance)) tolerance <- .opal_bound_tolerance(lower, upper)
  gradient <- as.vector(gradient)
  held <- (par - lower <= tolerance & gradient > 0) |
    (upper - par <= tolerance & gradient < 0)
  held & !is.na(held)
}

# Of the parameters held at a bound, those with a clearly non-zero gradient:
# opal_check() and methot_taylor_ramp() leave them out of the Hessian.
.opal_kkt_active <- function(held, gradient, tolerance) {
  held & abs(as.vector(gradient)) > tolerance
}

# The parameters held at a bound (#288): a data frame with the expanded name,
# the value, which bound ("lower" or "upper"), the bound's value and the
# gradient; no rows when none is held.
.opal_at_bounds <- function(par, gradient, lower, upper, held, labels) {
  n <- length(par)
  lower <- rep_len(as.numeric(lower), n)
  upper <- rep_len(as.numeric(upper), n)
  gradient <- as.vector(gradient)
  side <- ifelse(gradient > 0, "lower", "upper")
  data.frame(parameter = labels[held], value = unname(par[held]), bound = side[held],
             bound_value = ifelse(side == "lower", lower, upper)[held],
             gradient = gradient[held], stringsAsFactors = FALSE)
}

# The names of the parameters at bounds for one-line messages: the first five,
# then "and k more" (#288).
.opal_at_bounds_names <- function(at_bounds) {
  n <- nrow(at_bounds)
  names <- paste(.opal_at_bounds_shown(at_bounds)[seq_len(min(n, 5L))], collapse = ", ")
  if (n > 5L) paste0(names, " and ", n - 5L, " more") else names
}

# A parameter at a bound as messages name it: "<label> (<engine name>)" where the
# configuration names it, else the engine name.
.opal_at_bounds_shown <- function(at_bounds) {
  label <- at_bounds$label
  if (is.null(label)) return(at_bounds$parameter)
  ifelse(label == at_bounds$parameter, label, sprintf("%s (%s)", label, at_bounds$parameter))
}

# The `label` column of a fit's at-bounds table (CONFIG-SPEC 5.12a): the name
# from the configuration, else the engine name.
.opal_label_at_bounds <- function(x, at_bounds) {
  if (!is.data.frame(at_bounds)) return(at_bounds)
  # at_bounds names are opal_fit()'s expanded opt$par names.
  label <- at_bounds$parameter
  named <- .opal_sel_labels(x)
  if (!is.null(named)) {
    known <- !is.na(named[label])
    label[known] <- unname(named[label[known]])
  }
  at_bounds$label <- label
  at_bounds
}

# The bounds of named parameters at their bounds in table units, with the unit:
# the values parameter_values() takes. NA where a parameter has no name.
.opal_table_bounds <- function(x, at_bounds, digits = 6) {
  out <- rep(NA_character_, nrow(at_bounds))
  named <- .opal_named_rows(x)
  if (is.null(named)) return(out)
  rows <- named$rows[match(at_bounds$parameter, named$rows$engine_name), , drop = FALSE]
  known <- !is.na(rows$parameter)
  if (!any(known)) return(out)
  rows <- rows[known, , drop = FALSE]
  rows$value <- at_bounds$bound_value[known]
  value <- vapply(.opal_table_values(rows, named$dt)$estimate, format, character(1),
                  digits = digits)
  out[known] <- paste0(value, ifelse(is.na(rows$unit), "", paste0(" ", rows$unit)))
  out
}

# What to do about a theta of the Dirichlet-multinomial at its default upper bound or a higher one.
# The variance there is at most 1 + 1 / theta times that of the multinomial. The likelihoods can still
# differ, by fish in bins with an expected share near or below 1 / (n theta), and a value at the
# bound does not exclude an optimum further up. Below that a wider bound can help. A text for each
# component with one, and `n`, how many there are; NULL without.
.opal_theta_at_upper <- function(x, at_bounds) {
  rows <- .opal_named_rows(x)$rows
  high <- .opal_parameter_spec_get("length_comp_theta")$engine_upper - 1e-6
  at <- at_bounds$parameter[at_bounds$bound == "upper" & at_bounds$bound_value >= high]
  rows <- rows[rows$engine_name %in% at &
                 rows$parameter %in% c("length_comp_theta", "weight_comp_theta"), , drop = FALSE]
  if (!NROW(rows) || anyNA(rows$target)) return(NULL)
  bound <- .opal_table_values(transform(
    rows, value = at_bounds$bound_value[match(rows$engine_name, at_bounds$parameter)]), 1)$estimate
  # Rounded down, so that it is inside the bounds.
  value <- format(floor(min(bound) * 10^(3 - floor(log10(min(bound))))) /
                    10^(3 - floor(log10(min(bound)))), digits = 15)
  higher <- format(10 * signif(max(bound), 2), digits = 15, scientific = FALSE)
  text <- vapply(unique(rows$parameter), function(parameter) {
    fleets <- rows$target[rows$parameter == parameter]
    component <- sub("_comp_theta", "_composition", parameter, fixed = TRUE)
    multinomial <- .opal_multinomial_call(component, if (.opal_is_v7(x)) fleets)
    targets <- if (length(fleets) == 1L) sprintf("\"%s\"", fleets) else
      sprintf("c(%s)", paste(sprintf("\"%s\"", fleets), collapse = ", "))
    sprintf(paste(
      "At theta = %s, its upper bound, the Dirichlet-multinomial for the %s samples of %s has the",
      "variance of a multinomial, to within 0.1%%, and the data ask for no smaller theta. Fix it there, with",
      "parameter_values(cfg, \"%s\", target = %s, init = %s, estimate = FALSE), or use the",
      "multinomial%s: %s. There may still be an optimum further up: to look for it, raise",
      "the bound, with parameter_values(cfg, \"%s\", target = %s, upper = %s), fit again",
      "and look at its profile (opal_profile())."),
      value, sub("_comp_theta", "", parameter, fixed = TRUE), .opal_enumerate(fleets, quote = TRUE),
      parameter, targets, value,
      if (!.opal_is_v7(x)) ", for all fleets, since this engine takes one distribution" else
        if (length(fleets) == 1L) " for this fleet" else " for these fleets",
      sub("cfg <- ", "", multinomial, fixed = TRUE), parameter, targets, higher)
  }, "")
  list(n = nrow(rows), text = unname(text))
}

# The test a BLAS fault breaks, for the advice: the Hessian test when it
# failed, else the estimability check.
.opal_blas_test <- function(metrics) {
  if (isFALSE(metrics$positive_hessian)) "the Hessian test fail" else
    "the estimability check fail"
}

# The warning of a fit converged at bounds (#288), classed
# "opal_converged_at_bounds". As SS3 users do, the user fixes the parameters
# or changes their bounds: in the configuration only, for the new engine (`v7`).
.opal_at_bounds_warning <- function(at_bounds, context = "fit", passed = TRUE,
                                  listed = TRUE, table_bounds = NULL, v7 = FALSE,
                                  theta = NULL) {
  n <- nrow(at_bounds)
  shown <- seq_len(min(n, 5L))
  value <- vapply(at_bounds$bound_value[shown], format, character(1), digits = 6)
  # A named parameter's bound in table units first, as parameter_values() takes it.
  if (!is.null(table_bounds)) {
    named <- !is.na(table_bounds[shown])
    value[named] <- paste0(table_bounds[shown][named], ", engine value ", value[named])
  }
  where <- paste0(paste0(.opal_at_bounds_shown(at_bounds)[shown], " at its ",
                         at_bounds$bound[shown], " bound (", value, ")"), collapse = ", ")
  if (n > 5L) where <- paste0(where, " and ", n - 5L, " more",
                              if (listed) " (see metrics$at_bounds)")
  one <- n == 1L
  message <- if (identical(context, "fit")) {
    # A failed check claims no convergence (the check's own warning says why).
    paste0(if (isTRUE(passed)) "The fit converged at bounds: " else
             "The fit has parameters at bounds: ", where, ". ",
           if (one) "Its gradient points" else "Their gradients point",
           " out of the bounds", if (isTRUE(passed)) ", so this is a constrained optimum",
           ": Hessian-based uncertainty and estimability for ",
           if (one) "this parameter" else "these parameters", " are unreliable.")
  } else {
    # `listed`: a current fit check holds the list (metrics$at_bounds); else
    # the parameters were found from the fitted point (#328).
    paste0(if (listed) "The fit check lists parameters at bounds: " else
             "The fitted point has parameters at bounds: ", where, ". The ",
           "posterior of ", if (one) "this parameter" else "these parameters",
           " is truncated by the bounds and unreliable.")
  }
  # A theta at its upper bound has advice of its own (.opal_theta_at_upper()).
  others <- n - theta$n %||% 0L
  one <- others == 1L
  advice <- if (others > 0L) paste0("\nAs in SS3, fix ",
    if (!is.null(theta)) "the other " else "the ", if (one) "parameter" else "parameters",
    " or change ",
    if (one) "its" else "their", " bounds: widen the bounds (",
    if (!v7) "opal_update(x, bounds = ...), or ", "lower/upper in parameter_values()) or fix ",
    if (one) "it" else "them", " (", if (!v7) "map to NA, or ", "parameter_values(..., ",
    "estimate = FALSE)).")
  text <- paste0(message, if (length(theta$text)) paste0("\n", theta$text, collapse = ""), advice)
  if (identical(context, "fit")) {
    .opal_condition("converged_at_bounds", text, "warning")
  } else {
    .opal_condition("posterior_at_bounds", text, "warning")
  }
}

# Raw and KKT-masked maximum absolute gradient, and the expanded names
# (`name[i]` for vector parameters) of the masked components (issue #183).
# The masked maximum is 0 when every component is masked. `labels` overrides
# the names derived from `par` (a phase's free elements, named as in the full
# layout).
.opal_kkt_gradient <- function(par, gradient, lower = NULL, upper = NULL,
                               tolerance = NULL, labels = NULL) {
  gradient <- as.vector(gradient)
  held <- .opal_kkt_held(par, gradient, lower, upper, tolerance)
  free <- abs(gradient[!held])
  if (is.null(labels)) {
    labels <- if (is.null(names(par))) as.character(seq_along(par)) else
      .opal_expand_parameter_names(names(par))
  }
  list(max_gradient = max(abs(gradient)),
       max_gradient_kkt = if (length(free)) max(free) else 0,
       kkt_masked = labels[held])
}

# chol(), wrapped so tests can make it fail (base::chol cannot be mocked).
.opal_chol <- function(x) chol(x)

# Positive definiteness of a Hessian, with a factorisation to solve with.
#
# chol() decides first; when it succeeds the result is used as before. Some
# BLAS builds make chol() fail on positive-definite matrices (Ubuntu 22.04's
# OpenBLAS 0.3.20 with its Cooperlake kernels), so a failure is confirmed with
# eigen() on the symmetrised matrix ((H + t(H)) / 2: optimHess() need not be
# symmetric, and chol() reads only the upper triangle). The matrix is then
# positive definite when its smallest eigenvalue exceeds
# n * .Machine$double.eps * max|eigenvalue|: a symmetric eigensolver is
# backward stable, with eigenvalue errors of order n * eps * ||H||_2, so a
# smaller eigenvalue cannot be told apart from zero (the same threshold as
# LAPACK-style rank decisions). Non-finite and empty matrices are not
# positive definite. Returns `positive`, `method` ("chol", "eigen" or
# "none") and `factor` (the upper Cholesky factor) or `eigen` (values and
# vectors).
.opal_hessian_pd <- function(hessian) {
  hessian <- as.matrix(hessian)
  n <- nrow(hessian)
  if (!n || ncol(hessian) != n || !all(is.finite(hessian))) {
    return(list(positive = FALSE, method = "none"))
  }
  factor <- tryCatch(.opal_chol(hessian), error = function(e) NULL)
  if (!is.null(factor)) return(list(positive = TRUE, method = "chol", factor = factor))
  decomposition <- eigen((hessian + t(hessian)) / 2, symmetric = TRUE)
  values <- decomposition$values
  threshold <- n * .Machine$double.eps * max(abs(values))
  list(positive = min(values) > threshold, method = "eigen",
       eigen = decomposition[c("values", "vectors")])
}

# Solves H d = b with the factorisation from .opal_hessian_pd() (positive
# definite only).
.opal_hessian_solve <- function(pd, b) {
  if (identical(pd$method, "chol")) {
    return(backsolve(pd$factor, forwardsolve(t(pd$factor), b)))
  }
  vectors <- pd$eigen$vectors
  as.vector(vectors %*% (crossprod(vectors, b) / pd$eigen$values))
}

# The Hessian of a fit's objective at `par`. RTMB exposes he() for Laplace
# models, but calling it is unsupported: differentiate the marginal gradient
# instead of the joint objective.
.opal_fit_hessian <- function(obj, par) {
  if (!length(obj$env$random) && is.function(obj$he)) {
    obj$he(par)
  } else stats::optimHess(par, obj$fn, obj$gr)
}

# Bounded Newton steps from an optimiser's stopping point (issue #178).
#
# nlminb stops on relative objective change, which on a flat surface can leave
# a gradient of several times 1e-3, and where it stops depends on rounding (and
# so on the CPU). Newton steps with the exact Hessian of a fixed-effect RTMB
# objective take such a point to a gradient near machine precision in one or
# two steps. Each step solves on the parameters not held at a bound, is scaled
# to stay inside the bounds and halved until the objective does not rise
# (beyond rounding). Stops at `target`, after `max_steps`, or when the Hessian
# on the free parameters is not positive definite or no halving helps; the
# point returned is then the last accepted one. Random-effect objectives are
# returned unchanged: RTMB's he() is unsupported for Laplace models.
.opal_newton_polish <- function(obj, par, lower = NULL, upper = NULL,
                                max_steps = 5L, target = 1e-8,
                                max_halvings = 30L, bound_tolerance = 1e-8) {
  n <- length(par)
  lower <- if (is.null(lower)) rep(-Inf, n) else rep_len(as.numeric(lower), n)
  upper <- if (is.null(upper)) rep(Inf, n) else rep_len(as.numeric(upper), n)
  value <- obj$fn(par)
  gradient <- as.vector(obj$gr(par))
  start <- list(objective = value, max_gradient = max(abs(gradient)))
  result <- function(stopped, steps = 0L) {
    list(par = par, objective = value, steps = as.integer(steps),
         stopped = stopped, max_steps = as.integer(max_steps), target = target,
         objective_before = start$objective, objective_after = value,
         max_gradient_before = start$max_gradient,
         max_gradient_after = max(abs(gradient)))
  }
  if (length(obj$env$random)) return(result("random_effects"))
  if (!is.function(obj$he)) return(result("no_hessian"))
  steps <- 0L
  repeat {
    if (!is.finite(value) || any(!is.finite(gradient))) return(result("non_finite", steps))
    if (max(abs(gradient)) < target) return(result("target", steps))
    if (steps >= max_steps) return(result("max_steps", steps))
    held <- .opal_kkt_held(par, gradient, lower, upper, bound_tolerance)
    free <- !held
    if (!any(free)) return(result("bounds", steps))
    if (max(abs(gradient[free])) < target) return(result("target", steps))
    pd <- .opal_hessian_pd(obj$he(par)[free, free, drop = FALSE])
    if (!pd$positive) return(result("not_pd", steps))
    direction <- numeric(n)
    direction[free] <- -.opal_hessian_solve(pd, gradient[free])
    # Largest fraction of the step that stays inside the bounds.
    room <- ifelse(direction < 0, (lower - par) / direction,
                   ifelse(direction > 0, (upper - par) / direction, Inf))
    scale <- min(1, room[free])
    tolerance <- 64 * .Machine$double.eps * max(1, abs(value))
    accepted <- FALSE
    for (halving in seq_len(max_halvings + 1L)) {
      candidate <- pmin(pmax(par + scale * direction, lower), upper)
      candidate_value <- obj$fn(candidate)
      if (is.finite(candidate_value) && candidate_value <= value + tolerance) {
        accepted <- TRUE
        break
      }
      scale <- scale / 2
    }
    if (!accepted) return(result("no_decrease", steps))
    names(candidate) <- names(par)
    par <- candidate
    value <- candidate_value
    gradient <- as.vector(obj$gr(par))
    steps <- steps + 1L
  }
}

.opal_check_identity <- function(x, scope) {
  if (scope == "fit") return(x$identity)
  list(target = x$identity$target, posterior = x$mcmc$payload_id)
}

# The error of a failed check with `stop_on_failure`. It has the object `x`, whose fit or draws can have
# taken hours and would be lost. rlang keeps the last error of a session, which stop() does not. The
# message says so of draws: that of a fit is also shown in the tables of grids and starts.
.opal_abort_check_failed <- function(message, x, scope) {
  rlang::abort(paste0(message, if (scope == "mcmc") paste(
    " The object with the draws is in this error: x <- rlang::last_error()$object")),
               class = c("opal_check_failed", "opal_condition"), object = x, call = NULL)
}

# opal_check()'s rules for its thresholds, shared with opal_bias_adjust().
.opal_check_thresholds <- function(gradient_tolerance, max_rhat, min_ess,
                                   stop_on_failure) {
  .opal_obj_flag(stop_on_failure, "stop_on_failure")
  thresholds <- c(gradient_tolerance, max_rhat, min_ess)
  if (length(thresholds) != 3L || any(!is.finite(thresholds)) || any(thresholds <= 0)) {
    stop("Diagnostic thresholds must be positive finite scalars.", call. = FALSE)
  }
}

.opal_validate_check_args <- function(args) {
  .opal_validate_named_list(args, "check_args")
  if (length(intersect(names(args), c("x", "scope")))) {
    stop("`check_args` cannot override x or scope.", call. = FALSE)
  }
}

.opal_run_check <- function(x, scope, args) {
  .opal_validate_check_args(args)
  do.call(opal_check, c(list(x = x, scope = scope), args))
}

#' Check fitted or sampled Opal results
#'
#' Checks retain the object even when diagnostics fail. Validation records are
#' tied to the exact fitted or sampled state and are separate from lifecycle
#' stage. Short MCMC smoke tests are not evidence of convergence.
#' @param x An `opal_obj`.
#' @param scope Check the fitted optimum or MCMC.
#' @param gradient_tolerance Maximum absolute fitting gradient over the parameters
#'   not held at a bound (see Details).
#' @param max_rhat Maximum rank-normalised R-hat.
#' @param min_ess Minimum bulk and tail effective sample sizes, 400 by default as
#'   recommended for results that advice is based on (Vehtari et al. 2021;
#'   Monnahan 2024). A smaller one, such as 100, is fine while you explore a
#'   model, not for its final run.
#' @param stop_on_failure Stop rather than warn when a check fails. The error, of
#'   class `opal_check_failed`, has the object with its results, such as new
#'   draws: `rlang::last_error()$object`, or in a script
#'   `tryCatch(..., opal_check_failed = function(e) e$object)`.
#' @param penalty_tolerance,catch_tolerance Biological thresholds as in [opal_diagnose()].
#' @return The object with an attached validation record.
#' @details
#' Fit checks cover optimiser convergence, maximum absolute gradient, a
#' positive-definite Hessian, parameter bounds, and finite non-negative numbers
#' at age, plus the biological checks in [opal_diagnose()]. Random-effect fits
#' use a numerical Hessian of the marginal objective via `stats::optimHess()`;
#' RTMB's exact Hessian is used for fixed-effect fits when available. The
#' Hessian is positive definite when `chol()` succeeds or, if `chol()` fails,
#' when the smallest eigenvalue of its symmetric part exceeds
#' `n * .Machine$double.eps` times the largest absolute eigenvalue (some BLAS
#' builds make `chol()` fail on positive-definite matrices). Every retained
#' joint posterior draw is checked for bounds and biology. MCMC checks also
#' require at least two chains, finite R-hat and effective
#' sample sizes within the thresholds, known sampler diagnostics, no
#' divergences, and no maximum-tree-depth hits. Missing sampler diagnostics
#' prevent a passing MCMC check, even if imported parameter draws are usable.
#' For a model set up with `opal_setup(engine = "event_walk")` the table
#' `metrics$parameters` also has the `label` of each parameter in
#' [opal_estimates()].
#'
#' **Quantities of interest.** The limits on R-hat and effective sample size
#' apply also to spawning biomass and to static and dynamic depletion at every
#' time step, since these can mix worse than every parameter. (A data list with
#' seasons for the engine of opal 0.2.0, made without `opal_setup()`, has them
#' once a year, and so has its check.) The table `metrics$quantities` has the
#' numbers, and in `finite` whether a quantity is finite in every draw; one that
#' is not fails the check. It says how well a quantity was sampled,
#' not what its value is; for that see [opal_posterior()]. A quantity that is
#' the same in every draw, such as static depletion before any fishing, is left
#' out. With `opal_mcmc(laplace = TRUE)` there is no such table, because the
#' quantities need the random effects.
#'
#' **When the check of the draws fails**, the warning says what failed and what
#' to try. All are arguments of [opal_mcmc()].
#' * R-hat above, or effective sample size below its limit: run longer chains,
#'   with a larger `num_warmup` and `num_samples`. If one parameter or quantity
#'   stays far behind the others, look at its prior, its bounds and the data that
#'   inform it.
#' * A parameter that is the same in every draw, or chains that stand at
#'   different values (an infinite R-hat): the sampler could not move. Look at the
#'   starting values and the bounds.
#' * Divergences: `control = list(adapt_delta = 0.95)`, or closer to 1, which
#'   takes smaller steps. Longer chains do not remove them. If some remain, the
#'   posterior has a shape that the sampler cannot follow: a more informative
#'   prior or fewer parameters can help.
#' * Iterations at the largest tree depth: a larger `max_treedepth`, such as
#'   `control = list(max_treedepth = 12)`. Each step deeper can double the time.
#' * Draws that fail the checks of biology or bounds: they are in
#'   `metrics$biology$failures` with their reasons. Such values are possible under
#'   the priors and the data, so look at these.
#'
#' `summary()` of a sampled model shows the smallest effective sample size, the
#' largest R-hat, the divergences and the iterations at the largest tree depth,
#' also of a check that passed. Report the first three with the results
#' (Monnahan 2024).
#'
#' **Convergence at bounds.** A parameter is held at a bound when it lies
#' within a small tolerance of the bound (`1e-6` of the bound range, or
#' `1e-8` of the bound's magnitude when the other bound is infinite) and its
#' gradient points out of the feasible region (positive at a lower bound,
#' negative at an upper bound). Such an optimum satisfies the
#' Karush-Kuhn-Tucker conditions although the gradient is not zero, and, as
#' SS3 does, the check accepts it: the gradient criterion uses
#' `max_gradient_kkt`, the maximum absolute gradient over the parameters not
#' held, and the positive-definite Hessian criterion uses the Hessian of those
#' parameters, except those held with a gradient within `gradient_tolerance`
#' (weakly active: their curvature is still tested). A parameter at a bound
#' whose gradient points into the feasible region is not held, so its
#' gradient still counts. Every other criterion decides as before. The
#' metrics give `status` (`"converged"`, `"converged at bounds"` or `"check
#' failed"`, from the check's result: a failed check reads `"check failed"`
#' whichever criterion failed), `at_bounds` (a data frame of the
#' held parameters: `parameter`, `value`, `bound`, `bound_value`, `gradient`
#' and `label`, the name as in [opal_estimates()], equal to `parameter` for a
#' model with no record; `value` and `bound_value` are on the engine scale),
#' `kkt_masked` (their names), `max_gradient` (all parameters) and
#' `positive_hessian_full` (the full Hessian). When the Hessian test that
#' decides the check fails (or the estimability check cannot factorise the
#' Hessian), the check also tests the BLAS library, since a faulty one gives
#' wrong factorisations, and records the faults in `blas` (`character(0)`:
#' none found; `NA`: the BLAS check itself failed); `blas` is absent when no
#' test was needed, and a fault is named in a warning (the failure warning, or
#' its own when the check passes). A factorisation that errors fails the test
#' and is kept in `hessian_error` (only the error of the test that decides
#' the check; `status` is also `"check failed"` when the check itself
#' errors). When parameters are held, the check warns (class
#' `opal_converged_at_bounds`) that Hessian-based uncertainty and
#' estimability for them are unreliable, and [opal_mcmc()] warns that their
#' posteriors are truncated by the bounds (class
#' `opal_posterior_at_bounds`). As SS3 users do, fix such a
#' parameter or change its bounds: widen them (`opal_update(x, bounds = ...)`,
#' or `lower`/`upper` in [parameter_values()]) or fix it (map it to `NA`, or
#' `parameter_values(..., estimate = FALSE)`). For a model set up with
#' `opal_setup(engine = "event_walk")` only [parameter_values()] does either.
#'
#' Fit checks also warn when a zero likelihood lambda leaves an estimated
#' parameter unidentified (for example `log_cpue_q` for an index with
#' `lambdas$cpue = 0`), and list those cases in `metrics$lambda_identifiability`;
#' this does not fail the check. A fit check also says (a message of class
#' `opal_init_bias_adj_default`) when initial deviations are estimated and the
#' data have no `init_bias_adj_a`, which then is 0: about right for a penalised
#' fit, but random-effect and MCMC fits need 1, or 1/m for a deviation that `m`
#' ages share. The result is unchanged.
#'
#' The biology check also warns about negative observed catch (such as MFCL's
#' `-1` code) in `metrics$biology$warnings`, with the cells in
#' `metrics$biology$invalid_catch`. It fails the check only when the negative
#' cells change whether the model treats a fleet as having catch (see
#' [opal_diagnose()]). A record stored by an earlier version that failed only
#' for a negative catch stays failed until `opal_check()` is run again.
#' The record is stored in `x$validation[[scope]]`, including metrics, settings,
#' and the identity of the checked result. These checks do not establish
#' scientific adequacy of a model or projection scenario.
#'
#' R-hat and the bulk and tail effective sample sizes are those of Vehtari et
#' al. (2021), computed by the \pkg{posterior} package.
#' @references Monnahan, C.C. 2024. Toward good practices for Bayesian data-rich
#'   fisheries stock assessments using a modern statistical workflow. Fisheries
#'   Research 275: 107024. \doi{10.1016/j.fishres.2024.107024}
#'
#'   Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner,
#'   P.-C. 2021. Rank-normalization, folding, and localization: An improved
#'   R-hat for assessing convergence of MCMC (with discussion). Bayesian
#'   Analysis 16: 667-718. \doi{10.1214/20-BA1221}
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' assessment <- opal_check(assessment, scope = "fit")
#' assessment$validation$fit$metrics
#' @export
opal_check <- function(x, scope = c("fit", "mcmc"), gradient_tolerance = 1e-3,
                       max_rhat = 1.01, min_ess = 400, stop_on_failure = FALSE,
                       penalty_tolerance = 1e-10, catch_tolerance = 1e-6) {
  scope <- match.arg(scope)
  validate_opal_obj(x, results = scope == "mcmc")
  .opal_check_thresholds(gradient_tolerance, max_rhat, min_ess, stop_on_failure)
  if (scope == "fit" && is.null(x$fit$opt)) stop("No fitted optimum to check.", call. = FALSE)
  if (scope == "mcmc" && is.null(x$mcmc)) stop("No posterior to check.", call. = FALSE)
  # Before the check, in which an error only fails it.
  if (scope == "mcmc" && .opal_is_v7(x)) .opal_check_engine_inputs(x)
  if (scope == "fit" && .opal_is_v7(x) && .opal_obj_has_random(x)) .opal_save_memory()
  # Identifiability depends on the configuration, not the posterior, so it is
  # checked (and warned about) only by fit checks.
  lambda_issues <- if (scope == "fit") {
    .opal_warn_unidentified(x)
  } else character()
  if (scope == "fit") .opal_inform_init_bias_adj(x)
  # The posterior package can say of the parameters and again of the quantities that it capped an
  # effective sample size.
  result <- tryCatch(.opal_say_once({
    if (scope == "fit") {
      object <- opal_rtmb(x, fresh = TRUE)
      par <- x$fit$opt$par
      # A model in which nothing is estimated (opal_grid(), opal_profile()) has no gradient and
      # no Hessian; the other checks are those of a fit.
      nothing <- !length(par) && .opal_is_v7(x)
      gradient <- if (nothing) numeric() else object$gr(par)
      hessian <- if (nothing) matrix(0, 0L, 0L) else .opal_fit_hessian(object, par)
      # Parameters held at a bound (#288): a constrained optimum. The gradient
      # and the positive-definite Hessian are judged on the free parameters
      # (second-order KKT conditions), as SS3 accepts convergence at bounds.
      # Every held parameter is at a bound (reported, warned about). Only the
      # strictly active ones (gradient above the tolerance: a clearly non-zero
      # multiplier) leave the Hessian test; a weakly active one (gradient about
      # zero) stays in it, so a flat parameter parked at a bound still faces it.
      held <- .opal_kkt_held(par, gradient, x$bounds$lower, x$bounds$upper)
      active <- .opal_kkt_active(held, gradient, gradient_tolerance)
      # Any error of .opal_hessian_pd() (a failed factorisation, a LAPACK failure
      # in the eigen() fallback, a non-finite or non-square matrix) fails the
      # test and is recorded, so the probe below still runs (#284).
      hessian_error <- NULL
      hessian_positive <- function(h) tryCatch(.opal_hessian_pd(h)$positive, error = function(e) {
        hessian_error <<- conditionMessage(e)
        FALSE
      })
      positive_full <- nothing || hessian_positive(hessian)
      # The error recorded is that of the test that decides: a full-Hessian
      # error is dropped when the reduced Hessian decides (#328).
      if (any(active)) hessian_error <- NULL
      positive <- if (!any(active)) positive_full else if (all(active)) TRUE else
        hessian_positive(as.matrix(hessian)[!active, !active, drop = FALSE])
      # Kept once for every function that needs the covariance of the estimates.
      if (.opal_is_v7(x)) x$fit$hessian <- .opal_hessian_record(x, hessian, gradient, positive)
      object$env$last.par.best <- x$fit$last_par_best
      estimability <- if (!nothing) {
        # It says so when all is well, which the check does too, for every fit of a grid.
        withCallingHandlers(tryCatch(check_estimability(object, hessian), error = identity),
                            message = function(m) {
                              if (.opal_verbose_level(getOption("opal.verbose", 0L)) < 1L) {
                                invokeRestart("muffleMessage")
                              }
                            })
      }
      if (!nothing) x$fit$estimability <- .opal_compact_estimability(estimability,
        .opal_expand_parameter_names(names(par)), names(par))
      diagnosis <- .opal_model_diagnosis(x, object, x$fit$last_par_best, penalty_tolerance,
                                         catch_tolerance, x$fit$parameters)
      kkt <- if (nothing) {
        list(max_gradient = 0, max_gradient_kkt = 0, kkt_masked = character())
      } else .opal_kkt_gradient(par, gradient, x$bounds$lower, x$bounds$upper)
      metrics <- list(convergence = x$fit$opt$convergence,
        max_gradient = kkt$max_gradient, max_gradient_kkt = kkt$max_gradient_kkt,
        kkt_masked = kkt$kkt_masked,
        at_bounds = .opal_label_at_bounds(x, .opal_at_bounds(
          par, gradient, x$bounds$lower, x$bounds$upper, held,
          .opal_expand_parameter_names(names(par)))),
        positive_hessian = positive, positive_hessian_full = positive_full,
        inside_bounds = all(par >= x$bounds$lower & par <= x$bounds$upper),
        valid_population = diagnosis$valid_population)
      # A Hessian that fails the test that decides the check, or an
      # estimability check that cannot factorise it, may be a faulty BLAS
      # library (#284): probed only then, not when a held parameter's block is
      # left out of a passing check (#288).
      # An estimability error that is not about high gradients is probed even
      # when the Hessian test passes: the test factorised the matrix that
      # check_estimability() could not, which a faulty BLAS explains (#284).
      if (!positive || (inherits(estimability, "error") &&
          !grepl("gradients are high", conditionMessage(estimability), fixed = TRUE))) {
        metrics$blas <- .opal_blas_check()
      }
      if (!is.null(hessian_error)) metrics$hessian_error <- hessian_error
      metrics$lambda_identifiability <- lambda_issues
      metrics$biology <- diagnosis$biology
      # Every other criterion decides as before.
      passes <- identical(as.integer(metrics$convergence), 0L) &&
        is.finite(metrics$max_gradient) && is.finite(metrics$max_gradient_kkt) &&
        metrics$max_gradient_kkt <= gradient_tolerance &&
        positive && metrics$inside_bounds && metrics$valid_population && metrics$biology$passes
      # From the result: a failed check reads "check failed" whichever
      # criterion failed (optimiser, gradient, Hessian, estimability, bounds,
      # population or biology).
      metrics$status <- if (!isTRUE(passes)) "check failed" else
        if (any(held)) "converged at bounds" else "converged"
    } else {
      if (!requireNamespace("posterior", quietly = TRUE)) {
        stop("Install the suggested posterior package to check MCMC.")
      }
      m <- x$mcmc
      keep <- seq.int(m$warmup + 1L, dim(m$samples)[1L])
      draws <- m$samples[keep, , m$par_names, drop = FALSE]
      parameters <- .opal_draw_diagnostics(draws)
      divergent <- depth_hits <- 0L
      sampler_known <- is.list(m$sampler_params) && length(m$sampler_params) == m$chains &&
        length(m$max_treedepth) == 1L && is.finite(m$max_treedepth) && m$max_treedepth > 0
      for (params in m$sampler_params) {
        params <- as.matrix(params)
        if (nrow(params) == dim(m$samples)[1L]) params <- params[keep, , drop = FALSE]
        required <- c("divergent__", "treedepth__")
        if (nrow(params) != m$iter || !all(required %in% colnames(params))) sampler_known <- FALSE
        if (all(required %in% colnames(params)) &&
            any(!is.finite(params[, required, drop = FALSE]))) sampler_known <- FALSE
        if ("divergent__" %in% colnames(params)) divergent <- divergent + sum(params[, "divergent__"])
        if ("treedepth__" %in% colnames(params) && length(m$max_treedepth) == 1L && is.finite(m$max_treedepth)) {
          depth_hits <- depth_hits + sum(params[, "treedepth__"] >= m$max_treedepth)
        }
      }
      if (.opal_is_v7(x)) parameters$label <- .opal_draw_labels(x, parameters$variable)
      metrics <- list(parameters = parameters, divergences = divergent,
                      treedepth_hits = depth_hits, sampler_diagnostics_known = sampler_known)
      checked <- if (.opal_obj_has_random(x) && m$parameter_scope != "complete") {
        list(biology = .opal_draws_not_checked())
      } else .opal_check_draws(x, penalty_tolerance, catch_tolerance)
      metrics <- c(metrics, checked)
      within <- function(table) .opal_chains_within(table, max_rhat, min_ess)
      passes <- m$chains >= 2L && within(parameters) && sampler_known && divergent == 0 &&
        depth_hits == 0 && metrics$biology$passes && within(metrics$quantities)
    }
    list(passes = isTRUE(passes), metrics = metrics, error = NULL)
  }, new.env(), every = scope == "mcmc"), error = function(e) list(passes = FALSE,
    metrics = if (scope == "fit") list(status = "check failed") else list(),
    error = conditionMessage(e)))
  record <- c(result, list(identity = .opal_check_identity(x, scope),
    version = .opal_validation_version,
    settings = list(gradient_tolerance = gradient_tolerance, max_rhat = max_rhat, min_ess = min_ess,
                    penalty_tolerance = penalty_tolerance, catch_tolerance = catch_tolerance),
    checked_at = format(Sys.time(), tz = "UTC", usetz = TRUE)))
  record$payload_id <- .opal_obj_hash(record)
  x$validation[[scope]] <- record
  x <- .opal_obj_seal(x)
  at_bounds <- record$metrics$at_bounds
  if (scope == "fit" && is.data.frame(at_bounds) && nrow(at_bounds)) {
    warning(.opal_at_bounds_warning(at_bounds, passed = record$passes,
                                    table_bounds = .opal_table_bounds(x, at_bounds),
                                    theta = .opal_theta_at_upper(x, at_bounds),
                                    v7 = .opal_is_v7(x)))
  }
  # Invalid observed catch warns, whatever the check decides.
  catch_warning <- record$metrics$biology$warnings
  for (message in catch_warning) warning(message, call. = FALSE)
  # Faults found while the check passes (an estimability error): the check
  # failing says so in its own warning below.
  if (record$passes && .opal_blas_found(record$metrics$blas)) {
    warning(.opal_blas_advice(record$metrics$blas, .opal_blas_test(record$metrics)),
            call. = FALSE)
  }
  if (!record$passes) {
    message <- paste0("The ", scope, " check failed",
                      if (stop_on_failure) ", and `stop_on_failure` is TRUE." else
                        "; results are retained.",
                      if (scope == "mcmc") .opal_mcmc_failed_text(x, record),
                      if (!is.null(record$error)) paste0(" ", record$error),
                      if (!is.null(record$metrics$hessian_error)) {
                        paste0(" The Hessian test failed: ", record$metrics$hessian_error)
                      },
                      if (scope == "fit") .opal_gradient_failed_text(x),
                      if (.opal_blas_found(record$metrics$blas)) {
                        paste0("\n", .opal_blas_advice(record$metrics$blas,
                                                       .opal_blas_test(record$metrics)))
                      } else if (anyNA(record$metrics$blas)) {
                        paste0("\nThe BLAS check itself failed, so a faulty BLAS ",
                               "library could not be ruled out.")
                      })
    if (stop_on_failure) .opal_abort_check_failed(message, x, scope)
    warning(message, call. = FALSE)
  }
  x
}
