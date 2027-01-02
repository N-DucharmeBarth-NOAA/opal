#' Jittered starting values for an Opal fit
#'
#' Draws starting points around an assessment's starting values (or its
#' fitted optimum) for [opal_fit()]'s `start` argument, to check a fit for
#' other minima or to start from poor values.
#'
#' @details
#' Starts are vectors in the space of the fixed effects that the optimiser
#' sees, `opal_rtmb(x)$par`: elements tied by `map` are one element there and
#' move together, parameters fixed by `map` are not in it, and random effects
#' are not jittered (the inner optimisation finds them). `scale` is absolute,
#' on the model's (mostly log and logit) scale. `"uniform"` adds a draw from
#' `[-scale, scale]` to each element and `"normal"` one from a normal
#' distribution with standard deviation `scale`. The draws for each start are
#' made together, one start after another, and every start is then clipped to
#' `x$bounds`.
#'
#' With `seed`, the draws use that seed and the caller's random number state
#' is restored afterwards. With R's `"Box-Muller"` normal generator
#' (`RNGkind(normal.kind = "Box-Muller")`), restoring `.Random.seed` does not
#' restore the generator's cached second normal deviate, which `set.seed()`
#' clears. The caller's next `rnorm()` may then differ from what it would have
#' been without the call, so `opal_jitter()` warns. Use R's default
#' `normal.kind = "Inversion"`, or `seed = NULL`, to avoid this. `opal_jitter(x, n = 7L, scale = 0.1, method =
#' "uniform", seed = 174L)` gives the eight Opakapaka starts of opal's
#' timing benchmark.
#'
#' @param x An `opal_obj`. Unresolved defaults are resolved as in
#'   [opal_build()] (on a copy: `x` is not returned).
#' @param n Number of jittered starts.
#' @param scale Jitter scale: a positive number, or a vector named by
#'   parameter (e.g. `c(log_B0 = 0.5, par_sel = 0.2)`, or on the new engine
#'   `c(B0 = 0.5, selectivity = 0.2)`). With a named vector, parameters not named
#'   are not jittered. The numbers are on the scale of the engine whatever the
#'   form of the names: 0.1 for `B0` is about 10%, because its logarithm is
#'   estimated ([opal_parameter_names()] has the scales).
#' @param parameters Optional names of the parameters to jitter; the others
#'   keep their values. On the new engine a readable name: a parameter for all its
#'   estimates (`"recruitment_deviation"`), a quantity (`"selectivity_length"`)
#'   or the label of one estimate in [opal_estimates()]
#'   (`"recruitment_deviation[2003]"`). With internal names, those of
#'   `opal_rtmb(x)$par`.
#' @param method `"uniform"` or `"normal"`.
#' @param seed Optional integer seed for the draws. The two engines have the
#'   parameters in another order, so one seed gives them other starts.
#' @param include_start Include the unjittered centre as the first start.
#' @param around Centre on the object's starting values (`"start"`, from
#'   `x$parameters`) or on its fitted optimum (`"fit"`).
#' @param names For an object of the new engine
#'   (`opal_setup(engine = "event_walk")`): `"readable"`, the default, or
#'   `"internal"` names in `scale` and `parameters`. The starts have internal
#'   names in both cases, with their values on the engine's scale, as
#'   [opal_fit()] takes them. An object of the engine of opal 0.2.0 has internal
#'   names only.
#' @return A named list of named numeric vectors: `start` (the centre, if
#'   `include_start`), then `jitter_1` to `jitter_<n>`. Pass one with
#'   `opal_fit(x, start = starts["jitter_1"])` to record its label.
#' @family assessment workflow
#' @seealso [opal_fit()]
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' starts <- opal_jitter(assessment, n = 3L, seed = 1L)
#' names(starts)
#' starts <- opal_jitter(assessment, n = 2L, scale = c(log_B0 = 0.5), seed = 1L)
#' starts$jitter_1[["log_B0"]] - starts$start[["log_B0"]]
#' \donttest{
#' fit <- opal_fit(assessment, start = starts["jitter_1"])
#' fit$fit$diagnostics$optimisation$start$label
#' }
#' @export
opal_jitter <- function(x, n, scale = 0.1, parameters = NULL,
                        method = c("uniform", "normal"), seed = NULL,
                        include_start = TRUE, around = c("start", "fit"),
                        names = c("readable", "internal")) {
  validate_opal_obj(x)
  names <- .opal_names_choice("opal_jitter", x, names)
  method <- match.arg(method)
  around <- match.arg(around)
  .opal_obj_flag(include_start, "include_start")
  if (length(n) != 1L || !is.numeric(n) || !is.finite(n) || n < 0 ||
      n != as.integer(n)) {
    stop("`n` must be a non-negative integer.", call. = FALSE)
  }
  n <- as.integer(n)
  if (!is.null(seed) && (length(seed) != 1L || !is.numeric(seed) ||
                         !is.finite(seed) || seed != as.integer(seed))) {
    stop("`seed` must be NULL or one integer.", call. = FALSE)
  }
  if (!is.null(seed)) {
    # Restore the caller's random number state, whatever happens below.
    old_seed <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) {
      get(".Random.seed", globalenv(), inherits = FALSE)
    }
    on.exit({
      if (is.null(old_seed)) {
        if (exists(".Random.seed", globalenv(), inherits = FALSE)) {
          rm(".Random.seed", envir = globalenv())
        }
      } else {
        assign(".Random.seed", old_seed, envir = globalenv())
      }
    }, add = TRUE)
  }
  if (around == "fit" && is.null(x$fit$opt)) {
    stop("`around = \"fit\"` needs a fitted object.", call. = FALSE)
  }
  x <- opal_build(x)
  centre <- .opal_jitter_centre(x, around)
  par_names <- names(centre)
  # The starting values that a name means, on the new engine.
  find <- if (.opal_is_v7(x)) .opal_jitter_finder(x, par_names, names)
  sd <- .opal_jitter_scale(scale, par_names, find)
  if (!is.null(parameters)) {
    if (!is.character(parameters) || !length(parameters) || anyNA(parameters)) {
      stop("`parameters` must be a character vector of parameter names.", call. = FALSE)
    }
    unknown <- if (is.null(find)) setdiff(parameters, par_names)
    if (length(unknown)) {
      stop("Unknown or fixed parameters in `parameters`: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    moved <- if (is.null(find)) par_names %in% parameters else
      !is.na(find(stats::setNames(rep(1, length(parameters)), parameters)))
    sd[!moved] <- 0
  }
  lower <- x$bounds$lower
  upper <- x$bounds$upper
  draw <- function() {
    jitter <- if (method == "uniform") {
      stats::runif(length(centre), -sd, sd)
    } else {
      stats::rnorm(length(centre), 0, sd)
    }
    stats::setNames(pmin(pmax(centre + jitter, lower), upper), par_names)
  }
  if (!is.null(seed)) {
    if (identical(RNGkind()[[2L]], "Box-Muller")) {
      warning("`seed` is used and the caller's `.Random.seed` is restored, but ",
              "the Box-Muller generator's cached normal deviate is not part of ",
              "`.Random.seed`: your next rnorm() may differ. Use ",
              "RNGkind(normal.kind = \"Inversion\") (R's default) or `seed = NULL`.",
              call. = FALSE)
    }
    set.seed(as.integer(seed))
  }
  jitters <- lapply(seq_len(n), function(i) draw())
  names(jitters) <- if (n) paste0("jitter_", seq_len(n)) else character()
  if (include_start) c(list(start = centre), jitters) else jitters
}

# The centre of opal_jitter(): the fixed-effect start values implied by
# x$parameters, or the fitted optimum.
.opal_jitter_centre <- function(x, around) {
  if (around == "fit") return(x$fit$opt$par)
  if (is.null(x$fit$opt)) return(opal_rtmb(x)$par)
  # A fitted object's runtime is taped at the fit; rebuild the start from
  # x$parameters on an unfitted copy. Only `$par` is needed, so nothing is
  # evaluated (#279): a configured start that fails the start check must not
  # stop a jitter around it. The random-effect Hessian is still taped (as for
  # every check = FALSE runtime); building the layout without the tape would
  # need another runtime mode, not worth it for a jitter's centre.
  .opal_obj_make_runtime(.opal_obj_unfitted(x), check = FALSE)$par
}

# A function that gives for numbers by name, in the form `names`, the number of each starting value
# in `par_names`: NA for one that no name means.
.opal_jitter_finder <- function(x, par_names, names) {
  e <- .opal_fit_elements(x, .opal_names_context_v7(x))
  row <- match(.opal_expand_parameter_names(par_names), ifelse(e$random, NA, e$engine_name))
  function(values) {
    .opal_values_by_estimate("opal_jitter", values, e, names, x[["pinned"]]$at, random = FALSE)[row]
  }
}

.opal_jitter_scale <- function(scale, par_names, find = NULL) {
  if (!is.numeric(scale) || !length(scale) || any(!is.finite(scale)) ||
      any(scale < 0)) {
    stop("`scale` must be non-negative and finite.", call. = FALSE)
  }
  if (is.null(names(scale))) {
    if (length(scale) != 1L) {
      stop("An unnamed `scale` must be one number.", call. = FALSE)
    }
    return(rep(as.numeric(scale), length(par_names)))
  }
  if (any(!nzchar(names(scale))) || anyDuplicated(names(scale))) {
    stop("A named `scale` needs unique, non-empty names.", call. = FALSE)
  }
  if (!is.null(find)) {
    out <- find(scale)
    return(ifelse(is.na(out), 0, out))
  }
  unknown <- setdiff(names(scale), par_names)
  if (length(unknown)) {
    stop("Unknown or fixed parameters in `scale`: ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  out <- unname(scale[par_names])
  out[is.na(out)] <- 0
  as.numeric(out)
}

# Validates opal_fit(start = ) against the runtime objective and bounds;
# returns list(label, par) or NULL for the default start.
.opal_fit_start <- function(start, object, bounds) {
  if (is.null(start)) return(NULL)
  label <- NULL
  if (is.list(start)) {
    if (length(start) != 1L || is.null(names(start)) || !nzchar(names(start))) {
      stop("A list `start` must hold one named vector, e.g. starts[\"jitter_1\"].",
           call. = FALSE)
    }
    label <- names(start)
    start <- start[[1L]]
  }
  if (!is.numeric(start) || is.null(names(start))) {
    stop("`start` must be a named numeric vector matching opal_rtmb(x)$par.",
         call. = FALSE)
  }
  if (.opal_is_new_runtime(object)) names(start) <- .opal_vector_name(names(start))
  if (length(start) != length(object$par) ||
      !identical(names(start), names(object$par))) {
    stop("`start` must have the names and length of opal_rtmb(x)$par.", call. = FALSE)
  }
  if (any(!is.finite(start))) stop("`start` must be finite.", call. = FALSE)
  if (any(start < bounds$lower | start > bounds$upper)) {
    stop("`start` must be inside the bounds.", call. = FALSE)
  }
  start <- stats::setNames(as.numeric(start), names(object$par))
  list(label = label, par = start)
}

#' Fit an Opal assessment from several starting points
#'
#' Fits an assessment from each of several starts with
#' `opal_fit(x, start = )`, tabulates where each fit ended, groups the end
#' points into distinct minima, and returns the best fit.
#'
#' @details
#' Each start is fitted with `opal_fit(x, start = starts[i], ...)`, so
#' `n_passes`, `control`, `check`, `check_args` and `newton_steps` pass
#' through. A fit that errors is recorded in `table$error` and a warning from
#' it (such as a failed [opal_check()]) in `table$warning`; neither is thrown.
#'
#' Fits that converged (`nlminb()` code 0) are grouped into minima, in order
#' of objective: a fit joins the first minimum whose representative (its
#' lowest-objective fit) has an objective within `tolerance` (absolute) of
#' its own and, with `summarise_tolerance`, every `summarise` column within
#' that relative tolerance. Minima are numbered from the lowest objective.
#' Fits that did not converge or errored have no minimum.
#'
#' `fit` is the lowest-objective fit that passes [opal_check()]; if none
#' passes (or `check = FALSE`), the lowest-objective converged fit; if none
#' converged, `NULL` with a warning. It is a fit of `x` itself, as are all
#' fits here. On the new engine the quantities of a table `outputs` that is not
#' the default one are calculated for `fit` only, not for every start.
#'
#' With `verbose >= 1`, one line per start (label, objective, convergence,
#' check result, elapsed time); each fit is run with `verbose - 1`, so
#' `verbose = 2` adds `opal_fit()`'s own lines.
#'
#' @param x An `opal_obj`.
#' @param starts A list of starts as for `opal_fit(start = )`, such as from
#'   [opal_jitter()]. Unnamed elements are labelled `start_<i>`.
#' @param ... Arguments passed to [opal_fit()] (not `start` or `verbose`).
#' @param summarise Optional function of a fitted `opal_obj` returning a
#'   named numeric vector of quantities to tabulate (e.g. B0 and terminal
#'   depletion). It is not called for fits that error. Its names must be
#'   unique and must not be a column name of `table` or `minima` (`start`,
#'   `objective`, `convergence`, `max_gradient`, `at_bounds`, `positive_hessian`,
#'   `check_passed`, `elapsed`, `minimum`, `error`, `warning`, `attach_retried`, `n_starts`,
#'   `delta`); a clash is an error.
#' @param tolerance Absolute objective difference within which converged
#'   end points are the same minimum.
#' @param summarise_tolerance Optional relative tolerance on the `summarise`
#'   columns for the same minimum.
#' @param keep Fits to return in `fits`: `"best"` (none besides `fit`),
#'   `"minima"` (the representative fit of each minimum) or `"all"` (one per
#'   start; `NULL` where the fit errored).
#' @param verbose Progress output: `0`, `1` or `2`; see Details. Defaults to
#'   `getOption("opal.verbose", 0L)`.
#' @return An `opal_multistart` list:
#'   * `table`: one row per start: `start` (label), `objective`,
#'     `convergence`, `max_gradient` (of the parameters that no bound holds), `at_bounds` (how many
#'     a bound holds), `positive_hessian` and `check_passed`
#'     (from [opal_check()]; `NA` without a check), `elapsed` (seconds),
#'     `minimum`, `error`, `warning`, `attach_retried` and the `summarise` columns.
#'   * `minima`: one row per minimum: `minimum`, `objective`, `n_starts`,
#'     `start` (the representative), `delta` (objective above the lowest
#'     minimum), `check_passed` and the `summarise` columns.
#'   * `fit`: the selected fit (see Details).
#'   * `fits`: per `keep`, named by minimum (`minimum_1`, ...) or by start.
#'   * `settings`: `tolerance`, `summarise_tolerance`, `keep` and
#'     `selected` (the label of the start whose fit is `fit`).
#' @family assessment workflow
#' @seealso [opal_jitter()], [opal_fit()]
#' @examples
#' \donttest{
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' starts <- opal_jitter(assessment, n = 2L, seed = 1L)
#' result <- opal_multistart(assessment, starts, newton_steps = 5L,
#'   summarise = function(fit) c(log_B0 = fit$fit$opt$par[["log_B0"]]))
#' result
#' summary(result$fit)
#' }
#' @export
opal_multistart <- function(x, starts, ..., summarise = NULL, tolerance = 1e-4,
                            summarise_tolerance = NULL,
                            keep = c("best", "minima", "all"),
                            verbose = getOption("opal.verbose", 0L)) {
  validate_opal_obj(x)
  .opal_check_estimates_any(x, "opal_multistart")
  keep <- match.arg(keep)
  verbose <- .opal_verbose_level(verbose)
  if (!is.list(starts) || !length(starts)) {
    stop("`starts` must be a non-empty list of starts, e.g. from opal_jitter().",
         call. = FALSE)
  }
  dots <- list(...)
  if (length(intersect(names(dots), c("start", "verbose", "data")))) {
    stop("`...` cannot set start, verbose or data.", call. = FALSE)
  }
  if (!is.null(summarise) && !is.function(summarise)) {
    stop("`summarise` must be a function or NULL.", call. = FALSE)
  }
  if (length(tolerance) != 1L || !is.numeric(tolerance) || !is.finite(tolerance) ||
      tolerance < 0) {
    stop("`tolerance` must be one non-negative number.", call. = FALSE)
  }
  if (!is.null(summarise_tolerance) &&
      (length(summarise_tolerance) != 1L || !is.numeric(summarise_tolerance) ||
       !is.finite(summarise_tolerance) || summarise_tolerance < 0)) {
    stop("`summarise_tolerance` must be NULL or one non-negative number.", call. = FALSE)
  }
  labels <- names(starts)
  if (is.null(labels)) labels <- rep("", length(starts))
  labels[is.na(labels) | !nzchar(labels)] <-
    paste0("start_", seq_along(starts))[is.na(labels) | !nzchar(labels)]
  if (anyDuplicated(labels)) stop("Start labels must be unique.", call. = FALSE)
  names(starts) <- labels
  x <- opal_build(x)
  # Once for all starts; the copies each fit raises are muffled below.
  .opal_warn_fit_start(x)

  said <- new.env()
  runs <- lapply(seq_along(starts), function(i) {
    run <- .opal_count_steps(
      .opal_multistart_one(x, starts[i], dots, summarise, max(verbose - 1L, 0L)), said)
    if (verbose >= 1L) {
      message("opal_multistart: ", i, "/", length(starts), " ", labels[[i]], ": ",
              .opal_multistart_status(run))
    }
    run
  })
  notes <- Filter(Negate(is.null), lapply(runs, `[[`, "note"))
  if (length(notes)) message(notes[[1L]])
  .opal_inform_steps("opal_multistart", said, length(starts))
  table <- .opal_multistart_table(runs, labels)
  table$minimum <- .opal_multistart_group(table, tolerance, summarise_tolerance)
  minima <- .opal_multistart_minima(table)
  best <- .opal_multistart_best(table)
  fits <- switch(keep,
    best = NULL,
    minima = stats::setNames(lapply(minima$start, function(label) {
      runs[[match(label, labels)]]$fit
    }), if (nrow(minima)) paste0("minimum_", minima$minimum) else character()),
    all = stats::setNames(lapply(runs, `[[`, "fit"), labels))
  fit <- if (!is.na(best)) runs[[best]]$fit
  # As opal_fit() does after its check.
  if (!is.null(fit$validation$fit)) fit <- .opal_outputs_after_fit(fit)
  structure(list(table = table, minima = minima,
                 fit = fit,
                 fits = fits,
                 settings = list(tolerance = tolerance,
                                 summarise_tolerance = summarise_tolerance,
                                 keep = keep,
                                 selected = if (!is.na(best)) labels[[best]])),
            class = "opal_multistart")
}

# One start: the fit (or NULL), its warnings or error, opal_check()'s note on
# init_bias_adj_a, elapsed time and the summarise() values.
.opal_multistart_one <- function(x, start, dots, summarise, verbose) {
  warnings <- character()
  retried <- FALSE
  note <- NULL
  started <- proc.time()[["elapsed"]]
  result <- tryCatch(
    withCallingHandlers(
      .opal_without_outputs(
        do.call(opal_fit, c(list(x), dots, list(start = start, verbose = verbose)))),
      opal_fit_attach_retry = function(m) {
        # Recorded in the table (kept or not); not printed once per start.
        retried <<- TRUE
        invokeRestart("muffleMessage")
      },
      opal_init_bias_adj_default = function(m) {
        # The same for every start: opal_multistart() gives it once.
        note <<- m
        invokeRestart("muffleMessage")
      },
      # Given once, before the starts.
      opal_fit_sigma_r_estimated = function(m) invokeRestart("muffleMessage"),
      warning = function(w) {
        if (!inherits(w, .opal_fit_start_classes)) warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) e)
  elapsed <- proc.time()[["elapsed"]] - started
  if (inherits(result, "error")) {
    return(list(fit = NULL, error = conditionMessage(result), warnings = warnings,
                retried = retried, note = note, elapsed = elapsed, summary = NULL))
  }
  summary <- NULL
  if (!is.null(summarise)) {
    summary <- tryCatch(summarise(result), error = function(e) {
      warnings <<- c(warnings, paste("summarise():", conditionMessage(e)))
      NULL
    })
    if (!is.null(summary)) .opal_multistart_check_summary(summary)
  }
  list(fit = result, error = NA_character_, warnings = warnings,
       retried = retried, note = note, elapsed = elapsed, summary = summary)
}

.opal_multistart_status <- function(run) {
  if (is.null(run$fit)) return(paste0("error: ", run$error))
  record <- run$fit$validation$fit
  check <- if (is.null(record)) "check not run" else if (isTRUE(record$passes)) {
    "check passed"
  } else "check failed"
  paste0("objective ", formatC(run$fit$fit$opt$objective, format = "f", digits = 6),
         ", convergence ", run$fit$fit$opt$convergence, ", ", check, ", ",
         .opal_format_seconds(run$elapsed))
}

.opal_multistart_core_columns <- c("start", "objective", "convergence",
  "max_gradient", "at_bounds", "positive_hessian", "check_passed", "elapsed", "minimum",
  "error", "warning", "attach_retried")

# Every column name of `table` and `minima`; summarise() may not use them,
# or a summary value would replace (say) the objective used to group and
# select fits.
.opal_multistart_reserved_names <- c(.opal_multistart_core_columns,
                                     "n_starts", "delta")

# Validates one summarise() result. Called on each result as soon as it is
# returned, so a bad result stops the run before any grouping or selection.
.opal_multistart_check_summary <- function(summary) {
  if (!is.numeric(summary) || is.null(names(summary)) ||
      anyNA(names(summary)) || any(!nzchar(names(summary)))) {
    stop("`summarise` must return a named numeric vector.", call. = FALSE)
  }
  if (anyDuplicated(names(summary))) {
    stop("`summarise` must return unique names.", call. = FALSE)
  }
  clash <- intersect(names(summary), .opal_multistart_reserved_names)
  if (length(clash)) {
    stop("`summarise` names clash with opal_multistart() columns: ",
         paste(clash, collapse = ", "), ". Rename them.", call. = FALSE)
  }
  invisible(summary)
}

.opal_multistart_summary_names <- function(table) {
  setdiff(names(table), .opal_multistart_core_columns)
}

.opal_multistart_table <- function(runs, labels) {
  summary_names <- unique(unlist(lapply(runs, function(r) names(r$summary))))
  # The same columns as opal_compare(what = "fit") (#213).
  columns <- .opal_fit_columns(lapply(runs, `[[`, "fit"))
  table <- data.frame(
    start = labels,
    columns,
    elapsed = vapply(runs, `[[`, numeric(1), "elapsed"),
    minimum = NA_integer_,
    error = vapply(runs, `[[`, character(1), "error"),
    warning = vapply(runs, function(run) {
      if (length(run$warnings)) paste(unique(run$warnings), collapse = "; ")
      else NA_character_
    }, character(1)),
    attach_retried = vapply(runs, `[[`, logical(1), "retried"),
    stringsAsFactors = FALSE)
  for (name in summary_names) {
    table[[name]] <- vapply(runs, function(run) {
      value <- run$summary[name]
      if (length(value) == 1L && !is.na(names(value))) as.numeric(value) else NA_real_
    }, numeric(1))
  }
  table
}

# Greedy grouping of the converged end points, lowest objective first.
.opal_multistart_group <- function(table, tolerance, summarise_tolerance) {
  summary_names <- .opal_multistart_summary_names(table)
  minimum <- rep(NA_integer_, nrow(table))
  ok <- which(!is.na(table$convergence) & table$convergence == 0L &
                is.finite(table$objective))
  representatives <- integer()
  for (i in ok[order(table$objective[ok])]) {
    matched <- NA_integer_
    for (k in seq_along(representatives)) {
      r <- representatives[[k]]
      same <- abs(table$objective[[i]] - table$objective[[r]]) <= tolerance
      if (same && !is.null(summarise_tolerance) && length(summary_names)) {
        a <- unlist(table[i, summary_names])
        b <- unlist(table[r, summary_names])
        close <- abs(a - b) <= summarise_tolerance * pmax(abs(b), .Machine$double.eps)
        same <- all((is.na(a) & is.na(b)) | (!is.na(close) & close))
      }
      if (same) {
        matched <- k
        break
      }
    }
    if (is.na(matched)) {
      representatives <- c(representatives, i)
      matched <- length(representatives)
    }
    minimum[[i]] <- matched
  }
  minimum
}

.opal_multistart_minima <- function(table) {
  ids <- sort(unique(stats::na.omit(table$minimum)))
  summary_names <- .opal_multistart_summary_names(table)
  rows <- lapply(ids, function(id) {
    members <- which(table$minimum == id)
    r <- members[which.min(table$objective[members])]
    data.frame(minimum = id, objective = table$objective[[r]],
               n_starts = length(members), start = table$start[[r]],
               check_passed = table$check_passed[[r]],
               table[r, summary_names, drop = FALSE],
               check.names = FALSE, stringsAsFactors = FALSE)
  })
  if (!length(rows)) {
    empty <- data.frame(minimum = integer(), objective = numeric(),
                        n_starts = integer(), start = character(), delta = numeric(),
                        check_passed = logical(), stringsAsFactors = FALSE)
    for (name in summary_names) empty[[name]] <- numeric()
    return(empty)
  }
  minima <- do.call(rbind, rows)
  minima$delta <- minima$objective - min(minima$objective)
  minima <- minima[c("minimum", "objective", "n_starts", "start", "delta",
                     "check_passed", summary_names)]
  rownames(minima) <- NULL
  minima
}

# Row of the selected fit: lowest objective among fits passing the check,
# else among converged fits; NA if none converged.
.opal_multistart_best <- function(table) {
  passed <- which(table$check_passed %in% TRUE & !is.na(table$minimum))
  pool <- if (length(passed)) passed else which(!is.na(table$minimum))
  if (!length(pool)) {
    warning("No start converged; `fit` is NULL.", call. = FALSE)
    return(NA_integer_)
  }
  pool[which.min(table$objective[pool])]
}

#' @export
print.opal_multistart <- function(x, ...) {
  table <- x$table
  n <- nrow(table)
  cat("<opal_multistart>", n, if (n == 1L) "start," else "starts,",
      nrow(x$minima), if (nrow(x$minima) == 1L) "minimum" else "minima",
      paste0("(objective tolerance ", format(x$settings$tolerance), ")\n"))
  failed <- sum(!is.na(table$error))
  unconverged <- sum(is.na(table$error) & table$convergence != 0L, na.rm = TRUE)
  if (failed || unconverged) {
    cat(failed, "errored,", unconverged, "did not converge\n")
  }
  if (nrow(x$minima)) {
    cat("\nMinima:\n")
    print(x$minima, row.names = FALSE, digits = 8)
  }
  cat("\nStarts:\n")
  shown <- table[setdiff(names(table), c("error", "warning"))]
  print(shown, row.names = FALSE, digits = 6)
  if (is.null(x$fit)) {
    cat("\nNo fit selected (no start converged).\n")
  } else {
    cat("\nSelected fit: start", x$settings$selected,
        if (isTRUE(x$fit$validation$fit$passes)) "(passes opal_check())"
        else "(does not pass opal_check())", "\n")
  }
  invisible(x)
}
