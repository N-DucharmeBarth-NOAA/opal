# Portable fitted-model objects ------------------------------------------------

.opal_fit_schema_version <- 1L
.opal_model_schema_version <- 1L
.opal_model_scientific_version <- "opal_model_contract_v6"
.opal_fit_runtime_cache <- new.env(parent = emptyenv())

.opal_fit_or <- function(x, y) {
  if (is.null(x)) y else x
}

.opal_expand_parameter_names <- function(x) {
  if (!length(x)) return(character())
  index <- ave(seq_along(x), x, FUN = seq_along)
  count <- ave(seq_along(x), x, FUN = length)
  ifelse(count == 1L, x, paste0(x, "[", index, "]"))
}

.opal_contains_nonportable <- function(x) {
  if (typeof(x) %in% c("closure", "environment", "externalptr", "weakref")) {
    return(TRUE)
  }
  if (is.list(x) && any(vapply(x, .opal_contains_nonportable, logical(1L)))) {
    return(TRUE)
  }
  x_attributes <- attributes(x)
  if (!is.null(x_attributes)) {
    return(any(vapply(
      x_attributes,
      .opal_contains_nonportable,
      logical(1L)
    )))
  }
  FALSE
}

.opal_sanitize_tables <- function(x) {
  if (inherits(x, "spec_tbl_df")) {
    attr(x, "spec") <- NULL
    attr(x, "problems") <- NULL
    class(x) <- setdiff(class(x), "spec_tbl_df")
  }
  if (is.list(x)) {
    for (i in seq_along(x)) {
      x[i] <- list(.opal_sanitize_tables(x[[i]]))
    }
  }
  x
}

.opal_validate_named_list <- function(x, label) {
  if (!is.list(x)) {
    stop("`", label, "` must be a list.", call. = FALSE)
  }
  if (length(x) &&
      (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)))) {
    stop(
      "`", label, "` must have non-empty, unique names.",
      call. = FALSE
    )
  }
  invisible(x)
}

.opal_package_version <- function(package) {
  tryCatch(
    as.character(utils::packageVersion(package)),
    error = function(e) NA_character_
  )
}

.opal_function_text <- function(fun) {
  paste(
    c(
      deparse(formals(fun), width.cutoff = 500L),
      deparse(body(fun), width.cutoff = 500L)
    ),
    collapse = "\n"
  )
}

.opal_text_checksum <- function(text) {
  file <- tempfile(fileext = ".txt")
  on.exit(unlink(file), add = TRUE)
  writeLines(enc2utf8(paste(text, collapse = "\n")), file, useBytes = TRUE)
  unname(tools::md5sum(file))
}

.opal_object_checksum <- function(x) {
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(x, file, compress = FALSE, version = 3L)
  unname(tools::md5sum(file))
}

# What an object of `engine` says about the model it was made with.
.opal_model_name <- function(engine) if (engine == "event_walk") "opal_engine" else "opal_model"

.opal_model_metadata <- function(engine = "0.2.0") {
  new <- engine == "event_walk"
  dependencies <- c("RTMB", "RTMBdist", "SparseNUTS")
  list(
    name = .opal_model_name(engine),
    schema_version = .opal_model_schema_version,
    scientific_version = if (new) .opal_engine_scientific_version else
      .opal_model_scientific_version,
    signature = if (new) .opal_engine_signature() else
      .opal_text_checksum(.opal_function_text(opal_model)),
    package = "opal",
    package_version = .opal_package_version("opal"),
    dependency_versions = stats::setNames(
      vapply(dependencies, .opal_package_version, character(1L)),
      dependencies
    ),
    r_version = as.character(getRversion())
  )
}

# The checksums of opal_model() that have the objective and report of this
# version, and its gradient up to rounding. `earlier`: that of opal 0.1.5 to
# 0.2.3, whose recruitment priors came after the dynamics (that order matters
# only for simulate(), #356), and `_356`, that of opal 0.2.4 and later until the
# CV of length could be held outside the reference ages (`growth_cv_hold`, #360),
# which no data of theirs ask for. `_360`, that from then until the function that it calls for
# selectivity had another name (#311): nothing else differs. They count only while opal_model() is the one they
# were compared with (`current`), so a later change of it must be compared anew.
# Each has two values, because .opal_text_checksum() writes the text with the
# system's line ends: LF, and CRLF as on Windows. The CRLF values were calculated
# on Linux from the same text with CRLF line ends, not tried on Windows.
.opal_equivalent_signatures <- list(
  current = c(lf = "2d7a1479f65a3586c9696c40893810a7",
              crlf = "4d51bfa80c35ae3ac68444a3aa76c0c7"),
  earlier = c(lf = "2474a488ded56f0666bc51793ce127fb",
              crlf = "aa398708a97d185c3bed357074a7b8bc",
              lf_356 = "edd474ef83b700dd17ebdd15d6a3bcfc",
              crlf_356 = "4b96f17387d3a12be2fff771344c4d7f",
              lf_360 = "83632012ce4d7964b0454fa646c14c7b",
              crlf_360 = "79545b8248019824946eb1066d322234"))

.opal_signature_matches <- function(saved, current) {
  identical(saved, current) ||
    (isTRUE(current %in% .opal_equivalent_signatures$current) &&
       isTRUE(saved %in% unlist(.opal_equivalent_signatures)))
}

.opal_normalize_bounds <- function(bounds, opt_par) {
  if (is.null(bounds)) return(NULL)

  if (is.data.frame(bounds)) {
    if (!all(c("lower", "upper") %in% names(bounds))) {
      stop("A bounds data frame must contain `lower` and `upper`.", call. = FALSE)
    }
    supplied_names <- bounds$active_name
    if (is.null(supplied_names)) supplied_names <- bounds$parameter
    bounds <- list(
      lower = bounds$lower,
      upper = bounds$upper,
      parameter = supplied_names
    )
  }
  if (!is.list(bounds) || !all(c("lower", "upper") %in% names(bounds))) {
    stop(
      "`bounds` must be a data frame or list containing `lower` and `upper`.",
      call. = FALSE
    )
  }

  lower <- as.numeric(bounds$lower)
  upper <- as.numeric(bounds$upper)
  if (length(lower) != length(opt_par) ||
      length(upper) != length(opt_par)) {
    expected <- .opal_expand_parameter_names(names(opt_par))
    .opal_abort("bounds_layout", sprintf(
      "The `bounds` have %d lower and %d upper values but the model has %d estimated parameters%s. Give bounds for exactly these parameters, in this order (see get_bounds()); a random-effect block is not one of them.",
      length(lower), length(upper), length(opt_par),
      if (length(expected)) paste0(" (", .opal_enumerate(expected), ")") else ""))
  }
  if (anyNA(lower) || anyNA(upper) || any(lower > upper)) {
    stop("Stored bounds are invalid.", call. = FALSE)
  }

  raw_names <- names(opt_par)
  active_names <- .opal_expand_parameter_names(raw_names)
  supplied_names <- bounds$active_name
  if (is.null(supplied_names)) supplied_names <- bounds$parameter
  if (is.null(supplied_names) && !is.null(names(bounds$lower))) {
    supplied_names <- names(bounds$lower)
  }
  # The names of `upper` are checked as well as those of `lower`: reversed
  # upper bounds would otherwise be relabelled silently (#338).
  misordered <- function(nm) !is.null(nm) && !identical(as.character(nm), raw_names) &&
    !identical(as.character(nm), active_names)
  if (misordered(supplied_names) || misordered(names(bounds$upper))) {
    .opal_abort("bounds_layout", paste0(
      "The `bounds` are not ordered like the estimated parameters (",
      .opal_enumerate(active_names), "). Give them in this order (see get_bounds())."))
  }

  list(
    lower = stats::setNames(lower, active_names),
    upper = stats::setNames(upper, active_names)
  )
}

.opal_compact_estimability <- function(x, active_names, rtmb_names) {
  if (is.null(x)) return(NULL)

  make_summary <- function(status, message, n_bad = NA_integer_,
                           implicated = character()) {
    list(
      status = status,
      message = as.character(message),
      n_parameters = as.integer(length(active_names)),
      n_non_estimable_combinations = as.integer(n_bad),
      implicated_parameters = unique(as.character(implicated))
    )
  }

  if (inherits(x, "condition")) {
    return(make_summary("error", conditionMessage(x)))
  }
  if (!is.list(x)) {
    stop(
      "`estimability` must be a check result, compact summary, condition, or NULL.",
      call. = FALSE
    )
  }
  if (!is.null(x$status)) {
    if (!x$status %in% c("estimable", "non_estimable", "error")) {
      stop("Unknown compact estimability status.", call. = FALSE)
    }
    implicated <- .opal_fit_or(x$implicated_parameters, character())
    unknown <- setdiff(implicated, active_names)
    if (length(unknown)) {
      stop("Estimability output contains unknown parameters.", call. = FALSE)
    }
    return(make_summary(
      x$status,
      .opal_fit_or(x$message, x$status),
      .opal_fit_or(x$n_non_estimable_combinations, NA_integer_),
      implicated
    ))
  }
  if (!"WhichBad" %in% names(x)) {
    stop("Full estimability results must contain `WhichBad`.", call. = FALSE)
  }

  which_bad <- as.integer(x$WhichBad)
  implicated <- character()
  if (is.data.frame(x$BadParams) &&
      all(c("Param", "Param_check") %in% names(x$BadParams)) &&
      identical(as.character(x$BadParams$Param), rtmb_names)) {
    bad <- is.na(x$BadParams$Param_check) |
      as.character(x$BadParams$Param_check) != "OK"
    implicated <- active_names[which(bad)]
  }
  if (!length(which_bad)) {
    return(make_summary(
      "estimable",
      paste(
        "All", format(length(active_names), big.mark = ","),
        "active fixed-effect parameters are estimable."
      ),
      0L
    ))
  }
  make_summary(
    "non_estimable",
    paste(
      format(length(which_bad), big.mark = ","),
      "non-estimable parameter combination(s) detected."
    ),
    length(which_bad),
    implicated
  )
}

.opal_mcmc_sample_names <- function(samples) {
  sample_dimnames <- dimnames(samples)
  if (length(sample_dimnames) >= 3L) sample_dimnames[[3L]] else NULL
}

.opal_normalize_timing <- function(mcmc, chains) {
  timing <- list()
  known <- TRUE
  for (name in c("time.warmup", "time.sampling", "time.total")) {
    value <- mcmc[[name]]
    if (is.null(value) && is.list(mcmc$timing)) {
      value <- mcmc$timing[[name]]
    }
    if (is.null(value)) {
      value <- rep(0, chains)
      known <- FALSE
    }
    value <- as.numeric(value)
    if (length(value) == 1L && chains > 1L) value <- rep(value, chains)
    if (length(value) != chains || any(!is.finite(value)) || any(value < 0)) {
      value <- rep(0, chains)
      known <- FALSE
    }
    timing[[name]] <- value
  }
  list(values = timing, known = known)
}

.opal_portable_or_null <- function(x) {
  if (is.null(x) || .opal_contains_nonportable(x)) NULL else x
}

.opal_portable_mcmc <- function(mcmc, settings = list()) {
  if (is.null(mcmc)) return(NULL)
  .opal_validate_named_list(settings, "mcmc_settings")

  if (is.matrix(mcmc)) {
    sample_names <- colnames(mcmc)
    samples <- array(
      mcmc,
      dim = c(nrow(mcmc), 1L, ncol(mcmc)),
      dimnames = list(
        iteration = rownames(mcmc),
        chain = "1",
        variable = sample_names
      )
    )
    mcmc <- list(samples = samples, warmup = 0L, iter = nrow(samples))
  } else if (is.array(mcmc) && length(dim(mcmc)) == 3L) {
    mcmc <- list(samples = mcmc)
  }
  if (!is.list(mcmc) || is.null(mcmc$samples)) {
    stop(
      "`mcmc` must be a SparseNUTS-style fit, matrix, or three-dimensional array.",
      call. = FALSE
    )
  }

  samples <- as.array(mcmc$samples)
  if (length(dim(samples)) != 3L || any(dim(samples) < 1L) ||
      !is.numeric(samples) || any(!is.finite(samples))) {
    stop(
      "Stored MCMC samples must be a finite numeric iteration-chain-variable array.",
      call. = FALSE
    )
  }
  sample_names <- .opal_mcmc_sample_names(samples)
  if (is.null(sample_names) || any(!nzchar(sample_names)) ||
      anyDuplicated(sample_names)) {
    stop("Stored MCMC variables must have non-empty, unique names.", call. = FALSE)
  }
  par_names <- .opal_fit_or(mcmc$par_names, setdiff(sample_names, "lp__"))
  par_names <- as.character(par_names)
  if (!identical(par_names, setdiff(sample_names, "lp__"))) {
    stop("MCMC parameter names do not match the sample array.", call. = FALSE)
  }

  warmup <- as.integer(.opal_fit_or(mcmc$warmup, 0L))
  iter <- as.integer(.opal_fit_or(mcmc$iter, dim(samples)[1L] - warmup))
  thin <- as.integer(.opal_fit_or(mcmc$thin, 1L))
  chains <- as.integer(dim(samples)[2L])
  if (length(warmup) != 1L || is.na(warmup) || warmup < 0L ||
      length(iter) != 1L || is.na(iter) || iter < 1L ||
      warmup + iter != dim(samples)[1L] ||
      length(thin) != 1L || is.na(thin) || thin < 1L) {
    stop("MCMC warmup, iteration, or thinning metadata is invalid.", call. = FALSE)
  }

  timing <- .opal_normalize_timing(mcmc, chains)
  monitor <- if (is.null(mcmc$monitor)) {
    NULL
  } else {
    as.data.frame(mcmc$monitor)
  }
  mle <- mcmc$mle
  if (is.list(mle)) {
    mle <- mle[intersect(c("est", "se", "cor"), names(mle))]
  }

  out <- list(
    samples = samples,
    sampler_params = .opal_portable_or_null(mcmc$sampler_params),
    par_names = par_names,
    sample_names = sample_names,
    monitor = monitor,
    warmup = warmup,
    iter = iter,
    thin = thin,
    chains = chains,
    algorithm = as.character(.opal_fit_or(mcmc$algorithm, "stored")),
    metric = as.character(.opal_fit_or(mcmc$metric, NA_character_)),
    max_treedepth = suppressWarnings(as.integer(.opal_fit_or(
      mcmc$max_treedepth,
      NA_integer_
    ))),
    model = as.character(.opal_fit_or(mcmc$model, "RTMB")),
    mle = .opal_portable_or_null(mle),
    timing = timing$values,
    timing_known = timing$known,
    inits = .opal_portable_or_null(mcmc$inits),
    samples_unbounded = .opal_portable_or_null(mcmc$samples_unbounded),
    settings = utils::modifyList(
      list(timing_known = timing$known),
      settings
    ),
    source_class = class(mcmc),
    parameter_scope = NULL
  )
  class(out) <- c("opal_mcmc", "list")
  out
}

.opal_attach_mcmc <- function(mcmc, obj, settings = list()) {
  portable <- .opal_portable_mcmc(mcmc, settings = settings)
  if (is.null(portable)) return(NULL)

  active_names <- .opal_expand_parameter_names(names(obj$par))
  complete_names <- .opal_expand_parameter_names(names(obj$env$last.par.best))
  portable$parameter_scope <- if (identical(portable$par_names, active_names)) {
    "active"
  } else if (identical(portable$par_names, complete_names)) {
    "complete"
  } else {
    stop(
      "Stored MCMC parameter names do not match the active or complete model layout.",
      call. = FALSE
    )
  }
  portable
}

.opal_fit_runtime_payload <- function(x) {
  x[setdiff(names(x), "runtime_id")]
}

.opal_fit_runtime_id <- function(x) {
  paste0("opal-fit-", .opal_object_checksum(.opal_fit_runtime_payload(x)))
}

.opal_validate_runtime_identity <- function(
  x, integrity = c("exact", "portable"),
  error = "The saved fit runtime identity does not match its payload.") {
  integrity <- match.arg(integrity)
  if (identical(x$runtime_id, .opal_fit_runtime_id(x))) return(TRUE)
  if (identical(integrity, "portable") &&
      is.character(x$model$r_version) &&
      length(x$model$r_version) == 1L &&
      nzchar(x$model$r_version) &&
      !identical(x$model$r_version, as.character(getRversion()))) {
    warning(
      "The saved fit runtime identity differs because it was serialized under a different R version; verifying by rebuild.",
      call. = FALSE
    )
    return(FALSE)
  }
  stop(error, call. = FALSE)
}

.opal_cache_runtime_object <- function(x, obj) {
  .opal_cache_put(.opal_fit_runtime_cache, x$runtime_id, obj)
  invisible(x)
}

.opal_cached_runtime_object <- function(x) {
  .opal_cache_get(.opal_fit_runtime_cache, x$runtime_id)
}

#' Fit an Opal assessment
#'
#' Pass an [opal_obj()] to optimise its model with `nlminb()`, retain the
#' optimiser passes, and run [opal_check()]. The default is two sequential
#' passes. A completed optimisation does not guarantee convergence: inspect
#' `summary(assessment)` and `assessment$validation$fit` before using results.
#'
#' @details
#' For the object workflow, use `opal_fit(assessment, n_passes = 2L,
#' control = NULL, check = TRUE, check_args = list(), newton_steps = NULL,
#' verbose = getOption("opal.verbose", 0L), start = NULL)`.
#' Configuration comes from the object; change bounds, maps, or metadata with
#' [opal_update()]. Omitting `control` uses the stored controls, or the Opal defaults.
#' Refitting an unchanged target preserves its posterior with the provenance
#' of the fit that originally supplied it. Failed checks warn and retain results.
#' Observed catch that is NA, NaN or infinite is an error of class
#' `opal_data_catch_invalid` (see [opal_build()]).
#'
#' For a model set up with `opal_setup(engine = "event_walk")`, a fit whose model
#' does not take all of the catch warns (class `opal_fit_catch_not_taken`), with
#' the fleet, the step and the percentage of the catch, when more than a
#' millionth of a catch is missing.
#'
#' **Memory with random effects.** For a model set up with
#' `opal_setup(engine = "event_walk")` opal saves memory by TMB's compression
#' of the Hessian of the random effects. Leave that on for fits: a fit of the
#' Opakapaka example with 75 random deviations took about as long either way on
#' most machines tried, because the model is built several times, and needs
#' 4.4 GB instead of 0.8 without it. A long chain with `laplace = TRUE`, which
#' samples the fixed effects only (see [opal_mcmc()]), can gain: one chain of
#' 150 iterations on that model took 58 minutes instead of 72, with 2.7 GB
#' instead of 0.7. `options(opal.save_memory = FALSE)` switches it off for what
#' the session builds from then on; no object stores it. Results agree to
#' rounding.
#'
#' Without it a fit takes about 750 bytes times the number of operations of
#' the model times the number of random effects. The Opakapaka example has
#' about 75,000 operations and the Indian Ocean yellowfin model 870,000.
#' Several starts, profiles and grids take more, since the session keeps up to
#' four built models ([opal_clear_cache()]). A message of class
#' `opal_memory_estimate` gives the estimate for your model when it is above
#' 4 GB, once in a session, and again for a model that needs clearly more. Each
#' R process needs its own.
#'
#' The engine of opal 0.2.0 does not save memory by itself. There, run
#' `TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")` before the
#' model is built, in each session. TMB's option has no effect on the new
#' engine.
#'
#' The legacy call `opal_fit(data, obj, opt, ...)` remains available to capture
#' an already fitted RTMB model. Arguments marked legacy below apply only to
#' that interface. New custom-optimiser workflows should use [opal_attach_fit()].
#' Convert an existing legacy fit with [opal_from_fit()].
#'
#' `nlminb()` stops when the relative change in the objective is small, which
#' can leave a maximum gradient above the [opal_check()] tolerance, and where
#' it stops can depend on rounding and so on the computer. With
#' `newton_steps > 0`, Newton steps using RTMB's exact Hessian continue from the
#' last pass until the maximum absolute gradient is below `1e-8`, for at most
#' `newton_steps` steps. Parameters at a bound with the gradient pointing
#' outward are held there, steps stay inside the bounds, and a step is halved
#' until the objective does not rise, so the result is never worse than the
#' last pass. The steps stop early, keeping the last accepted point, if the
#' Hessian is not positive definite. They need a fixed-effect model: with
#' random effects the last pass is kept unchanged, with a warning. The record
#' is stored in `assessment$fit$diagnostics$optimisation$newton`.
#'
#' By default (`newton_steps = NULL`) opal takes at most 5 such steps by itself
#' for a model set up with `opal_setup(engine = "event_walk")` without random
#' effects, and only when the last pass stopped with a gradient above the limit of
#' the check (`check_args = list(gradient_tolerance = )`, else 0.001), without the
#' parameters held at a bound. A message (class `opal_fit_newton_steps`) says so,
#' and [summary.opal_obj()] shows it; the record then has `automatic = TRUE`. It
#' does not depend on `check`. `newton_steps = 0` switches it off. On the engine of
#' opal 0.2.0 the default takes none. There are none either when `nlminb()` stopped at
#' its limit of iterations or evaluations: that fit is not finished, so go on with
#' `opal_fit(fit)`. The record is that of the last call: a fit that is fitted again and
#' needs no more steps has none.
#'
#' **Time of the steps.** Each step needs the Hessian: well under a second for a small
#' model, 4 seconds for Indian Ocean yellowfin (310 parameters) and about 25 for the
#' bundled bigeye model (294). For a long profile, a grid or many starts of such a
#' model, `fit_args = list(newton_steps = 0)` (`newton_steps = 0` in
#' [opal_multistart()]) saves that time. The message gives the time of the steps when
#' it was above 5 seconds.
#'
#' `verbose` reports progress through [message()], so [suppressMessages()]
#' silences it. At `1`, one line per `nlminb()` pass (objective, convergence
#' code, maximum absolute gradient, iterations, elapsed time), one for the
#' Newton polish when there is one (steps, maximum gradient before and
#' after, why it stopped), and a final line with the total time and the
#' [opal_check()] result. At `2`, also `nlminb()`'s iteration trace
#' (`trace = 1`, unless `control` sets `trace`) and, for models with random
#' effects, RTMB's inner-optimisation output. The level is a display setting
#' only: it is not stored on the object and does not change the optimiser's
#' path, so the result is the same at every level. Set a session default with
#' `options(opal.verbose = 1)`.
#'
#' `start` starts the first pass from another point, such as one from
#' [opal_jitter()], without changing the assessment: the fit is attached to
#' `assessment` itself, so its `parameters`, target identity and RTMB tape
#' are those of the canonical object and fits from different starts can be
#' compared directly. Give a named vector matching `opal_rtmb(assessment)$par`
#' (names and length), finite and inside `assessment$bounds`, or a list of one
#' such vector, e.g. `starts["jitter_1"]`, whose name is kept as the start's
#' label. The start is recorded in
#' `assessment$fit$diagnostics$optimisation$start` (`label` and `par`).
#' Without `start`, the first pass starts from the object's starting values
#' (or, for a fitted object, its stored optimum), as before. With random
#' effects, a fit of an already-fitted object starts each inner (Laplace)
#' optimisation from the configured random effects, as a first fit does, not
#' from those of the stored fit. If the final attach from there errors (a
#' non-finite objective, or one that differs from the optimised objective), it is
#' retried once from the random effects found by the optimisation, with a
#' message (class `opal_fit_attach_retry`; if the retry fails too, the error
#' has class `opal_fit_attach_failed`); the retry is recorded in
#' `assessment$fit$diagnostics$optimisation$attach` (`retried`, `error`; `NULL`
#' when no retry happened, so test it with `isTRUE(...$attach$retried)`), and
#' `last_par_best` of such a fit can differ from a first attach's in about the
#' ninth digit. Refitting such a fit with [opal_fit()], or starting
#' [opal_multistart()] from its optimum, starts again from the configured random
#' effects, the point at which its attach failed, so it can fail at once;
#' start from its random effects instead, e.g.
#' `opal_update(fit, parameters = fit$fit$parameters)` (or [init_from()]); for
#' an object of the new engine set them in the configuration, with
#' `parameter_values(init = )`. With `phases`, the phases before the last still
#' hold the random effects at the stored fit's values (see below), but on the new
#' engine at the object's starting values when `start` is given.
#'
#' The optimisation record `assessment$fit$diagnostics$optimisation` holds
#' `n_passes`, the `nlminb()` result of each pass (`passes`), the supplied
#' start (`start`) and the Newton record (`newton`) when they apply, and, at
#' the final point, the gradient named like `assessment$fit$opt$par`
#' (`gradient`), its maximum absolute value (`max_gradient`), the maximum over
#' parameters not held at a bound (`max_gradient_kkt`) and the names of the
#' held parameters (`kkt_masked`), as in [opal_check()]'s metrics. Objects
#' fitted with older versions of opal lack the last four. `attach` (`retried`,
#' `error`) is present only when the final attach was retried (see above).
#'
#' With `phases` set on the object (see [opal_obj()]) and more than one
#' phase, the phases are fitted in turn. Each phase before the last runs
#' `n_passes` `nlminb()` passes, with the same `control`, on the elements free
#' in that phase, holding the others at their current values (the starting
#' values, or `start`, then the previous phase's estimates); its objective is
#' the full objective with the held elements fixed. The last phase estimates
#' every element the map estimates, starting where the previous phase ended,
#' and is followed by the Newton polish, attachment and [opal_check()] as in a
#' one-phase fit, so `passes`, `newton` and the gradient fields are those of
#' the last phase and the final point. The record then also holds `phases`,
#' one entry per phase: `phase`, the parameters with any element free
#' (`free`), the number of free active parameters (`n_free`), the full
#' parameter vector at the end of the phase's passes, named like
#' `assessment$fit$opt$par`, with the held elements at their held values
#' (`par`, before any Newton polish), a logical vector of the same length and
#' names that is `TRUE` where the element was free in the phase (`active`),
#' its `passes` (whose `par` holds the free elements only, in order),
#' its `objective`, `max_gradient`, `max_gradient_kkt` and `kkt_masked` at the
#' end of its passes (before any Newton polish), and its `elapsed` times
#' (`build`, building the phase's objective; `passes`; `total`). At
#' `verbose >= 1` a line names each phase's free parameters. With one phase
#' (`phases` `NULL`, `list()` or all ones) the fit and its record are as
#' without `phases`.
#'
#' Random-effect parameters are estimated only in the last phase, where the
#' fit uses the Laplace approximation as a one-phase fit does. In earlier
#' phases they are held at the object's values (the starting values, e.g.
#' zero deviations, or a fitted object's, unless `start` is given on the new
#' engine), so those phases are fixed-effect
#' fits and their `objective` is the joint objective at the held random
#' effects, not the Laplace marginal of the last phase. Put parameters that
#' the random effects' distribution depends on (such as `log_sigma_r` for
#' `rdev_y`, on the new engine `rdev_est`) in the last phase with the random
#' effects. In an earlier phase
#' they would be estimated from the held deviations and whatever else uses
#' them (in opal, the recruitment bias correction and fixed-effect
#' deviations such as `init_rdev_a`), not from the variability of the
#' random effects; with nothing else informing them they go to their lower
#' bound. With random effects, `par` and
#' `active` cover the fixed effects only, like `assessment$fit$opt$par`, and
#' the last phase's gradient fields are those of the final point.
#'
#' Elapsed times in seconds are stored in
#' `assessment$fit$diagnostics$optimisation$elapsed`: `build`, everything
#' before the first pass (applying `control`, [opal_build()] and building the
#' RTMB objective); `passes`, one per `nlminb()` pass; and `total`, from the
#' start of the call to the end of the Newton polish, so including `build`,
#' any earlier phases, the passes and the polish. The Newton record has its own `elapsed`.
#' Attaching the fit and [opal_check()] run after the record is written and
#' are not timed. Times depend on the computer and are not part of the fit's
#' identity; objects fitted with older versions of opal lack them.
#'
#' @param data An `opal_obj` to optimise, or the legacy named model data list
#'   used to construct `obj`. With an `opal_obj`, returns an updated object.
#' @param obj Legacy only: fitted RTMB objective. Omit for an `opal_obj`.
#' @param opt Legacy only: optimiser result. Omit for an `opal_obj`.
#' @param bounds Legacy only: bounds data frame from [get_bounds()] or a list with
#'   `lower` and `upper`.
#' @param control Optional control list passed to [stats::nlminb()].
#' @param estimability Legacy only: output from [check_estimability()]. A compact
#'   summary is retained.
#' @param diagnostics Legacy only: named list of fit diagnostics.
#' @param metadata Legacy only: named list of user metadata.
#' @param mcmc Legacy only: SparseNUTS-style fit, posterior matrix, or
#'   iteration-chain-variable array.
#' @param mcmc_settings Legacy only: named list of sampler settings not already
#'   present in `mcmc`.
#' @param derived Legacy only: named list of portable derived results, such as
#'   projections or retrospective summaries.
#' @param makeadfun_args Legacy only: named list of additional arguments needed to
#'   rebuild `RTMB::MakeADFun()`. Core arguments are reserved.
#' @param optimizer Legacy only: non-empty character name of the optimiser used.
#' @param n_passes Number of sequential optimisation passes for an `opal_obj`.
#' @param newton_steps Maximum number of Newton steps after the last pass, for
#'   an `opal_obj` with fixed effects only. With the default `NULL` opal takes them
#'   on the new engine when the gradient is above the limit of the check; `0`
#'   takes none. See Details.
#' @param check Run fitting diagnostics for an `opal_obj`.
#' @param verbose Progress output for an `opal_obj`: `0` (silent), `1` (one
#'   line per step) or `2` (also the optimiser traces); `TRUE` and `FALSE` are
#'   `1` and `0`. Defaults to `getOption("opal.verbose", 0L)`. See Details.
#' @param start Optional starting point for an `opal_obj`: a named numeric
#'   vector matching `opal_rtmb(data)$par`, or a named list of one such vector
#'   (e.g. from [opal_jitter()]). See Details.
#' @param check_args Named arguments passed to [opal_check()].
#'
#' @return With an `opal_obj`, an updated `opal_obj`. Legacy constructor calls
#'   return `opal_fit`; use [opal_from_fit()] to migrate them.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' \donttest{
#' assessment <- opal_fit(assessment)
#' summary(assessment)
#' assessment$validation$fit
#' }
#' @export
#'
opal_fit <- function(data, obj, opt, bounds = NULL, control = NULL,
                     estimability = NULL, diagnostics = list(),
                     metadata = list(), mcmc = NULL, mcmc_settings = list(),
                     derived = list(), makeadfun_args = list(),
                     optimizer = "nlminb", n_passes = 2L,
                     check = TRUE, check_args = list(), newton_steps = NULL,
                     verbose = getOption("opal.verbose", 0L), start = NULL) {
  if (inherits(data, "opal_obj")) {
    if (!missing(obj) || !missing(opt)) {
      stop("Do not supply legacy obj or opt with an opal_obj.", call. = FALSE)
    }
    legacy_args <- c("bounds", "estimability", "diagnostics", "metadata", "mcmc",
                     "mcmc_settings", "derived", "makeadfun_args", "optimizer")
    if (length(intersect(names(as.list(match.call())[-1L]), legacy_args))) {
      stop("Use opal_update() to configure an opal_obj, or an explicit attachment helper.", call. = FALSE)
    }
    return(.opal_optimise(data, n_passes, control, check, check_args,
                          newton_steps = newton_steps, verbose = verbose, start = start))
  }
  .opal_refuse_point(data)
  if (inherits(data, c("opal_config", "opal_setup"))) .opal_stop_before_object("opal_fit", data)
  .opal_refuse_saved_file(data)
  if (!missing(obj)) .opal_refuse_new_runtime(obj)
  if (!is.null(start)) {
    stop("`start` applies only to an opal_obj; use opal_attach_fit() ",
         "for an externally optimised fit.", call. = FALSE)
  }
  if (!is.list(data)) stop("`data` must be a list.", call. = FALSE)
  data <- .opal_sanitize_tables(data)
  .opal_validate_named_list(data, "data")
  .opal_validate_named_list(diagnostics, "diagnostics")
  .opal_validate_named_list(metadata, "metadata")
  .opal_validate_named_list(mcmc_settings, "mcmc_settings")
  .opal_validate_named_list(derived, "derived")
  .opal_validate_named_list(makeadfun_args, "makeadfun_args")

  opt <- .opal_check_opt(obj, opt)
  if (!is.null(control) && !is.list(control)) {
    stop("`control` must be a list or `NULL`.", call. = FALSE)
  }
  if (!is.character(optimizer) || length(optimizer) != 1L ||
      is.na(optimizer) || !nzchar(optimizer)) {
    stop("`optimizer` must be one non-empty character value.", call. = FALSE)
  }

  .opal_check_makeadfun_args(makeadfun_args)

  point <- .opal_check_fit_point(obj, opt, bounds)
  parameters <- point$parameters
  map <- point$map
  random <- point$random
  active_names <- point$active_names
  bounds <- point$bounds

  portable_inputs <- list(
    data = data,
    parameters = parameters,
    map = map,
    makeadfun_args = makeadfun_args,
    diagnostics = diagnostics,
    metadata = metadata,
    mcmc_settings = mcmc_settings,
    derived = derived
  )
  nonportable <- names(portable_inputs)[vapply(
    portable_inputs,
    .opal_contains_nonportable,
    logical(1L)
  )]
  if (length(nonportable)) {
    stop(
      "Portable fit state contains non-portable values: ",
      paste(nonportable, collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  portable_mcmc <- .opal_attach_mcmc(
    mcmc,
    obj = obj,
    settings = mcmc_settings
  )
  out <- structure(
    list(
      schema_version = .opal_fit_schema_version,
      model = .opal_model_metadata(),
      data = data,
      parameters = parameters,
      map = map,
      random = random,
      makeadfun_args = makeadfun_args,
      bounds = bounds,
      control = control,
      optimization = list(method = optimizer),
      fit = list(
        opt = opt,
        estimability = .opal_compact_estimability(
          estimability,
          active_names = active_names,
          rtmb_names = names(opt$par)
        ),
        diagnostics = diagnostics
      ),
      mcmc = portable_mcmc,
      derived = derived,
      provenance = list(
        created_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
        updated_at = NULL,
        metadata = metadata
      ),
      runtime_id = NULL
    ),
    class = c("opal_fit", "list")
  )
  out$runtime_id <- .opal_fit_runtime_id(out)
  validate_opal_fit(out)

  obj$par <- opt$par
  obj$opt <- opt
  # The caller's object does not know which random deviations the map fixes, so
  # its simulate() redraws them (#356): opal_fit_object() rebuilds such a model
  # at the first use, and keeps this object only where that fails.
  attr(obj, "opal_redraws_fixed") <-
    if (!is.null(.opal_fixed_deviations(map, parameters, random))) TRUE
  .opal_cache_runtime_object(out, obj)
  out
}

# The checks of a point that an optimiser gave for a runtime: those of the old
# opal_fit(data = , obj = , opt = ) and of opal_attach_fit(). This is the optimiser's
# result by itself; its value has `convergence` as an integer.
.opal_check_opt <- function(obj, opt) {
  if (!is.list(obj) || is.null(obj$env) || !is.function(obj$fn) ||
      !is.function(obj$report)) {
    stop(
      "`obj` must be a fitted RTMB objective with `env`, `fn`, and `report`.",
      call. = FALSE
    )
  }
  if (!is.list(opt) || !is.numeric(opt$par) || is.null(names(opt$par)) ||
      any(!is.finite(opt$par))) {
    stop("`opt$par` must be a named, finite numeric vector.", call. = FALSE)
  }
  if (!is.numeric(opt$objective) || length(opt$objective) != 1L ||
      !is.finite(opt$objective)) {
    stop("`opt$objective` must be one finite numeric value.", call. = FALSE)
  }
  if (!is.numeric(opt$convergence) || length(opt$convergence) != 1L ||
      !is.finite(opt$convergence) ||
      opt$convergence != as.integer(opt$convergence)) {
    stop("`opt$convergence` must be one integer-like value.", call. = FALSE)
  }
  opt$convergence <- as.integer(opt$convergence)
  # A stored optimum can have a former name of a vector.
  if (.opal_is_new_runtime(obj)) names(opt$par) <- .opal_vector_name(names(opt$par))
  opt
}

# The point in its runtime: the layout, the objective there, the map and the bounds. Returns
# what the runtime holds at the point.
.opal_check_fit_point <- function(obj, opt, bounds) {
  map <- .opal_fit_or(obj$env$map, list())
  random <- as.character(.opal_fit_or(obj$env$.random, character()))
  .opal_validate_named_list(map, "obj$env$map")
  if (any(!nzchar(random)) || anyDuplicated(random)) {
    stop("The random-effect specification in `obj` is invalid.", call. = FALSE)
  }

  active_names <- .opal_expand_parameter_names(names(obj$par))
  opt_names <- .opal_expand_parameter_names(names(opt$par))
  if (!identical(active_names, opt_names)) {
    stop("`opt$par` does not match the active parameter layout in `obj`.",
         call. = FALSE)
  }

  objective <- as.numeric(obj$fn(opt$par))
  if (length(obj$env$random) && (length(objective) != 1L || !is.finite(objective))) {
    active_random <- unique(names(obj$env$par[obj$env$random]))
    .opal_abort("attach_eval_error", paste0(
      "`obj` returned a non-finite objective at `opt$par`; with random ",
      "effects (", paste(active_random, collapse = ", "), ") this usually means ",
      "the inner optimisation failed there.",
      .opal_blas_note("the inner optimisation fail")))
  }
  if (length(objective) != 1L || !is.finite(objective) ||
      !isTRUE(all.equal(objective, as.numeric(opt$objective), tolerance = 1e-6))) {
    .opal_abort("attach_eval_error",
                "`obj` does not reproduce `opt$objective` at `opt$par`.")
  }
  last_par_best <- obj$env$last.par.best
  if (!is.numeric(last_par_best) || is.null(names(last_par_best)) ||
      any(!is.finite(last_par_best))) {
    stop("`obj` did not retain a complete finite best parameter vector.",
         call. = FALSE)
  }
  parameters <- obj$env$parList(opt$par)
  .opal_validate_named_list(parameters, "fitted parameters")

  unknown_map <- setdiff(names(map), names(parameters))
  if (length(unknown_map)) {
    stop("The parameter map contains unknown parameters.", call. = FALSE)
  }
  for (name in names(map)) {
    if (!is.factor(map[[name]]) ||
        length(map[[name]]) != length(parameters[[name]]) ||
        (!is.null(dim(map[[name]])) &&
         !identical(
           as.integer(dim(map[[name]])),
           as.integer(dim(parameters[[name]]))
         ))) {
      stop("The map entry for `", name, "` is invalid.", call. = FALSE)
    }
  }
  if (length(setdiff(random, names(parameters)))) {
    stop("The random-effect specification contains unknown parameters.",
         call. = FALSE)
  }

  bounds <- .opal_normalize_bounds(bounds, opt$par)
  if (!is.null(bounds) &&
      any(opt$par < bounds$lower - 1e-8 | opt$par > bounds$upper + 1e-8)) {
    stop("`opt$par` is outside the supplied bounds.", call. = FALSE)
  }
  list(parameters = parameters, map = map, random = random, active_names = active_names,
       bounds = bounds)
}

#' Validate a portable opal fit
#'
#' Performs structural validation without rebuilding the RTMB objective.
#'
#' @param x Object expected to inherit from `opal_fit`.
#' @return `x`, invisibly, when valid.
#' @export
#'
validate_opal_fit <- function(x) {
  .opal_gate("validate_opal_fit", list(x))
  if (!inherits(x, "opal_fit")) {
    stop("`x` must inherit from `opal_fit`.", call. = FALSE)
  }
  if (!identical(as.integer(x$schema_version), .opal_fit_schema_version)) {
    stop(
      "Unsupported `opal_fit` schema version: ", x$schema_version, ".",
      call. = FALSE
    )
  }
  required <- c(
    "schema_version", "model", "data", "parameters", "map", "random",
    "makeadfun_args", "bounds", "control", "optimization", "fit", "mcmc",
    "derived", "provenance", "runtime_id"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    stop("`opal_fit` is missing: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }
  .opal_validate_named_list(x$data, "data")
  .opal_validate_named_list(x$parameters, "parameters")
  .opal_validate_named_list(x$map, "map")
  .opal_validate_named_list(x$makeadfun_args, "makeadfun_args")
  .opal_validate_named_list(x$derived, "derived")

  if (.opal_contains_nonportable(.opal_fit_runtime_payload(x))) {
    stop("`opal_fit` contains non-portable state.", call. = FALSE)
  }
  if (!is.character(x$random) || any(!nzchar(x$random)) ||
      anyDuplicated(x$random) ||
      length(setdiff(x$random, names(x$parameters)))) {
    stop("Invalid random-effect specification in `opal_fit`.", call. = FALSE)
  }
  if (length(setdiff(names(x$map), names(x$parameters)))) {
    stop("The stored map contains unknown parameters.", call. = FALSE)
  }
  for (name in names(x$map)) {
    if (!is.factor(x$map[[name]]) ||
        length(x$map[[name]]) != length(x$parameters[[name]]) ||
        (!is.null(dim(x$map[[name]])) &&
         !identical(
           as.integer(dim(x$map[[name]])),
           as.integer(dim(x$parameters[[name]]))
         ))) {
      stop("The stored map entry for `", name, "` is invalid.", call. = FALSE)
    }
  }

  opt <- x$fit$opt
  if (!is.list(x$fit) || !is.list(opt) || !is.numeric(opt$par) ||
      is.null(names(opt$par)) || any(!is.finite(opt$par)) ||
      !is.numeric(opt$objective) || length(opt$objective) != 1L ||
      !is.finite(opt$objective) ||
      !is.numeric(opt$convergence) || length(opt$convergence) != 1L ||
      !is.finite(opt$convergence)) {
    stop("Invalid optimizer result in `opal_fit`.", call. = FALSE)
  }
  .opal_validate_named_list(x$fit$diagnostics, "fit diagnostics")

  active_names <- .opal_expand_parameter_names(names(opt$par))
  if (!is.null(x$bounds)) {
    if (!is.list(x$bounds) ||
        !identical(names(x$bounds), c("lower", "upper")) ||
        length(x$bounds$lower) != length(opt$par) ||
        length(x$bounds$upper) != length(opt$par) ||
        !identical(names(x$bounds$lower), active_names) ||
        !identical(names(x$bounds$upper), active_names) ||
        anyNA(x$bounds$lower) || anyNA(x$bounds$upper) ||
        any(x$bounds$lower > x$bounds$upper) ||
        any(opt$par < x$bounds$lower - 1e-8 |
            opt$par > x$bounds$upper + 1e-8)) {
      stop("Invalid bounds in `opal_fit`.", call. = FALSE)
    }
  }

  if (!is.null(x$mcmc)) {
    if (!inherits(x$mcmc, "opal_mcmc") ||
        !is.array(x$mcmc$samples) ||
        length(dim(x$mcmc$samples)) != 3L ||
        !identical(
          .opal_mcmc_sample_names(x$mcmc$samples),
          x$mcmc$sample_names
        ) ||
        !identical(
          x$mcmc$par_names,
          setdiff(x$mcmc$sample_names, "lp__")
        ) ||
        !x$mcmc$parameter_scope %in% c("active", "complete") ||
        x$mcmc$warmup + x$mcmc$iter != dim(x$mcmc$samples)[1L] ||
        x$mcmc$chains != dim(x$mcmc$samples)[2L]) {
      stop("Invalid MCMC payload in `opal_fit`.", call. = FALSE)
    }
    if (identical(x$mcmc$parameter_scope, "active") &&
        !identical(x$mcmc$par_names, active_names)) {
      stop("Stored MCMC parameters do not match the saved active layout.",
           call. = FALSE)
    }
  }

  if (!is.list(x$model) ||
      !identical(x$model$name, "opal_model") ||
      length(x$model$schema_version) != 1L ||
      length(x$model$scientific_version) != 1L ||
      length(x$model$signature) != 1L) {
    stop("Invalid model metadata in `opal_fit`.", call. = FALSE)
  }
  if (!is.list(x$optimization) ||
      !is.character(x$optimization$method) ||
      length(x$optimization$method) != 1L ||
      !nzchar(x$optimization$method) ||
      (!is.null(x$control) && !is.list(x$control)) ||
      !is.list(x$provenance) ||
      !is.list(x$provenance$metadata) ||
      !is.character(x$runtime_id) ||
      length(x$runtime_id) != 1L ||
      !grepl("^opal-fit-[0-9a-f]{32}$", x$runtime_id)) {
    stop("Invalid optimization or provenance metadata in `opal_fit`.",
         call. = FALSE)
  }
  invisible(x)
}

#' Check compatibility of a saved opal fit
#'
#' @param x An `opal_fit` object.
#' @return A list containing `compatible`, `errors`, and `warnings`.
#' @details A warning says that the model code of the saved fit is not that of
#'   this version, and which versions they are. A fit saved by another version
#'   with the same model gives no warning; `saved` and `current` in the result
#'   hold both versions.
#' @export
#'
opal_fit_compatibility <- function(x) {
  .opal_gate("opal_fit_compatibility", list(x))
  validate_opal_fit(x)
  current <- .opal_model_metadata()
  errors <- character()
  warnings <- character()

  if (!identical(x$model$name, current$name) ||
      !identical(
        as.integer(x$model$schema_version),
        as.integer(current$schema_version)
      ) ||
      !identical(x$model$scientific_version, current$scientific_version)) {
    errors <- c(
      errors,
      "The saved fit uses a different opal scientific model contract."
    )
  }
  same_model <- .opal_signature_matches(x$model$signature, current$signature)
  if (!same_model) {
    warnings <- c(
      warnings,
      "The opal_model implementation checksum differs from the saved fit."
    )
  }
  # Another version with the same model is no reason for a warning.
  if (!same_model &&
      !identical(x$model$package_version, current$package_version)) {
    warnings <- c(
      warnings,
      paste0(
        "The saved fit used opal ", x$model$package_version,
        "; the current version is ", current$package_version, "."
      )
    )
  }
  list(
    compatible = !length(errors),
    errors = errors,
    warnings = warnings,
    saved = x$model,
    current = current
  )
}

#' Rebuild the RTMB objective for a portable opal fit
#'
#' Recreates the objective from stored data, fitted parameters, map, and random
#' effects, then verifies the active parameter layout and saved objective.
#' Legacy fits do not apply `lambdas$prior_mapped_only`; the model warns when
#' it is set. Use [opal_obj()] for that option.
#' Missing `len_lower`, `len_upper` and `len_mid` are filled as in [opal_obj()], with the same
#' error (class `opal_data_length_grid`) when the model needs them and they cannot be.
#'
#' @param x An `opal_fit` object.
#' @param strict Stop on compatibility or parameter-order differences.
#' @param check_objective Compare the rebuilt and saved objective values.
#' @param tolerance Relative tolerance passed to [all.equal()].
#' @param silent Passed to `RTMB::MakeADFun()`.
#' @param cache Cache the rebuilt objective for this R session.
#' @param integrity Runtime-payload verification mode. `"exact"` requires the
#'   raw serialized payload identity to match. `"portable"` permits a mismatch
#'   across R versions, provided the rebuilt objective is verified.
#' @return A newly constructed RTMB objective.
#' @export
#'
rebuild_opal_object <- function(x, strict = TRUE, check_objective = TRUE,
                                tolerance = 1e-6, silent = FALSE,
                                cache = TRUE,
                                integrity = c("exact", "portable")) {
  .opal_gate("rebuild_opal_object", list(x))
  integrity <- match.arg(integrity)
  validate_opal_fit(x)
  runtime_identity_matches <- .opal_validate_runtime_identity(x, integrity)
  if (!runtime_identity_matches && !isTRUE(check_objective)) {
    stop("Portable runtime identity requires objective verification.",
         call. = FALSE)
  }
  compatibility <- opal_fit_compatibility(x)
  if (length(compatibility$errors)) {
    message <- paste(compatibility$errors, collapse = " ")
    if (isTRUE(strict)) stop(message, call. = FALSE)
    warning(message, call. = FALSE)
  }
  if (length(compatibility$warnings)) {
    warning(paste(compatibility$warnings, collapse = " "), call. = FALSE)
  }

  # simulate() keeps the random deviations that the map fixes (#356).
  data <- .opal_require_len_mid(.opal_fill_length_grid(x$data), x$parameters)
  data$fixed_deviations <- .opal_fixed_deviations(x$map, x$parameters, x$random)
  makeadfun_args <- c(
    list(
      func = cmb(opal_model, data),
      parameters = x$parameters,
      map = x$map,
      random = x$random
    ),
    x$makeadfun_args
  )
  makeadfun_args$silent <- silent
  obj <- do.call(RTMB::MakeADFun, makeadfun_args)

  current_names <- .opal_expand_parameter_names(names(obj$par))
  saved_names <- .opal_expand_parameter_names(names(x$fit$opt$par))
  par <- x$fit$opt$par
  if (!identical(current_names, saved_names)) {
    if (isTRUE(strict)) {
      stop("Active parameter names or ordering differ from the saved fit.",
           call. = FALSE)
    }
    if (length(current_names) == length(saved_names) &&
        setequal(current_names, saved_names)) {
      warning("Active parameter order differs; aligning by canonical names.",
              call. = FALSE)
      par <- par[match(current_names, saved_names)]
    } else {
      stop("The saved active parameter layout cannot be aligned.",
           call. = FALSE)
    }
  }
  names(par) <- names(obj$par)

  rebuilt_objective <- as.numeric(obj$fn(par))
  if (isTRUE(check_objective) &&
      !isTRUE(all.equal(
        rebuilt_objective,
        as.numeric(x$fit$opt$objective),
        tolerance = tolerance
      ))) {
    message <- paste0(
      "Rebuilt objective (", signif(rebuilt_objective, 10L),
      ") differs from saved objective (",
      signif(x$fit$opt$objective, 10L), ")."
    )
    if (isTRUE(strict)) stop(message, call. = FALSE)
    warning(message, call. = FALSE)
  }

  obj$par <- par
  obj$opt <- x$fit$opt
  obj$opt$par <- par
  if (!is.null(x$mcmc) &&
      identical(x$mcmc$parameter_scope, "complete") &&
      !identical(
        x$mcmc$par_names,
        .opal_expand_parameter_names(names(obj$env$last.par.best))
      )) {
    stop("Stored MCMC parameters do not match the rebuilt complete layout.",
         call. = FALSE)
  }
  attr(obj, "opal_fit_compatibility") <- compatibility
  if (isTRUE(cache)) .opal_cache_runtime_object(x, obj)
  obj
}

#' Access the runtime objective for an opal fit
#'
#' @param x An `opal_fit` object.
#' @param fresh Construct an isolated objective instead of using the session
#'   cache.
#' @param integrity Runtime-payload verification mode. `"exact"` requires the
#'   raw serialized payload identity to match. `"portable"` permits a mismatch
#'   across R versions, provided the rebuilt objective is verified.
#' @return A fitted RTMB objective.
#' @export
#'
opal_fit_object <- function(x, fresh = FALSE,
                            integrity = c("exact", "portable")) {
  .opal_gate("opal_fit_object", list(x))
  integrity <- match.arg(integrity)
  validate_opal_fit(x)
  if (!is.logical(fresh) || length(fresh) != 1L || is.na(fresh)) {
    stop("`fresh` must be `TRUE` or `FALSE`.", call. = FALSE)
  }
  runtime_identity_matches <- .opal_validate_runtime_identity(
    x, integrity,
    error = "The fit payload was modified without refreshing its runtime identity."
  )
  if (!runtime_identity_matches) fresh <- TRUE
  if (isTRUE(fresh)) {
    return(rebuild_opal_object(
      x, strict = TRUE, silent = TRUE, cache = !runtime_identity_matches,
      integrity = integrity
    ))
  }
  obj <- .opal_cached_runtime_object(x)
  if (is.null(obj)) {
    obj <- rebuild_opal_object(
      x, strict = TRUE, silent = TRUE, cache = TRUE, integrity = integrity
    )
  } else if (isTRUE(attr(obj, "opal_redraws_fixed"))) {
    obj <- .opal_fit_object_keeping_fixed(x, obj, integrity)
  }
  obj
}

# The runtime of a legacy fit whose map fixes random deviations, given the
# object the caller fitted: rebuilt, so that simulate() keeps them (#356). If
# that fails or is another model (the fit's `data` are not those of its object,
# for example), the caller's object is kept, as before 0.2.4, with a warning,
# given once. The report at the caller's parameters is the same to 1e-8 either way.
.opal_fit_object_keeping_fixed <- function(x, obj, integrity) {
  rebuilt <- tryCatch(
    rebuild_opal_object(x, strict = TRUE, silent = TRUE, cache = TRUE, integrity = integrity),
    error = identity)
  if (!inherits(rebuilt, "error")) {
    best <- obj$env$last.par.best
    same <- tryCatch(isTRUE(all.equal(
      list(unname(rebuilt$env$f(best)), rebuilt$report(best)),
      list(unname(obj$env$f(best)), obj$report(best)), tolerance = 1e-8)),
      error = function(e) FALSE)
    if (same) {
      rebuilt$env$last.par.best <- best
      return(rebuilt)
    }
    rebuilt <- simpleError("the stored data give another model")
  }
  attr(obj, "opal_redraws_fixed") <- NULL
  .opal_cache_runtime_object(x, obj)
  .opal_warn("fit_object_not_rebuilt", paste0(
    "The model of this fit could not be rebuilt from its stored data (",
    sub("\\.$", "", conditionMessage(rebuilt)), "), so the object given to opal_fit() is used. ",
    "Its simulate() also draws the random deviations that the map fixes, and the fit ",
    "cannot be used in another session."))
  obj
}

#' Recreate the fitted model report
#'
#' @param x An `opal_fit` object.
#' @return The named report list returned by `opal_model`.
#' @export
#'
opal_fit_report <- function(x) {
  .opal_gate("opal_fit_report", list(x))
  obj <- opal_fit_object(x)
  report <- obj$report(obj$env$last.par.best)
  if (!is.list(report) || is.null(names(report))) {
    stop("The rebuilt model did not return a named report list.",
         call. = FALSE)
  }
  report
}

#' Update portable results attached to an opal fit
#'
#' Adds or replaces normalized MCMC output and merges portable diagnostics,
#' derived results, or metadata. The fitted model state is unchanged.
#'
#' @param x An `opal_fit` object.
#' @param mcmc Optional replacement MCMC output. If omitted, existing output is
#'   retained; explicitly supply `NULL` to remove it.
#' @param mcmc_settings Optional settings merged into a replacement MCMC
#'   payload.
#' @param diagnostics Optional named list merged into fit diagnostics.
#' @param derived Optional named list merged into derived results.
#' @param metadata Optional named list merged into user metadata.
#' @return An updated `opal_fit`.
#' @export
#'
update_opal_fit <- function(x, mcmc, mcmc_settings = list(),
                            diagnostics = list(), derived = list(),
                            metadata = list()) {
  .opal_gate("update_opal_fit", list(x))
  validate_opal_fit(x)
  .opal_validate_named_list(mcmc_settings, "mcmc_settings")
  .opal_validate_named_list(diagnostics, "diagnostics")
  .opal_validate_named_list(derived, "derived")
  .opal_validate_named_list(metadata, "metadata")

  obj <- opal_fit_object(x)
  if (!missing(mcmc)) {
    x["mcmc"] <- list(
      .opal_attach_mcmc(
        mcmc,
        obj = obj,
        settings = mcmc_settings
      )
    )
  }
  x$fit$diagnostics <- utils::modifyList(x$fit$diagnostics, diagnostics)
  x$derived <- utils::modifyList(x$derived, derived)
  x$provenance$metadata <- utils::modifyList(
    x$provenance$metadata,
    metadata
  )
  x$provenance$updated_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)

  if (.opal_contains_nonportable(.opal_fit_runtime_payload(x))) {
    stop("Updated fit state contains non-portable values.", call. = FALSE)
  }
  x$runtime_id <- .opal_fit_runtime_id(x)
  validate_opal_fit(x)
  .opal_cache_runtime_object(x, obj)
  x
}

#' Convert normalized opal posterior draws to a tmbfit
#'
#' @param x An `opal_obj` or `opal_fit` with MCMC output, or an `opal_mcmc` object.
#' @return A list inheriting from `tmbfit`. Parameter-only imported draws have
#'   an unknown (`NA`) lp__ column so SparseNUTS retains every parameter. It no
#'   longer says of which model the draws are, nor the bias adjustment that they
#'   were sampled with, so keep the object that has them. Attached again, they get
#'   the adjustment of [opal_mcmc()] (see [opal_attach_mcmc()]).
#' @export
#'
opal_as_tmbfit <- function(x) {
  .opal_gate("opal_as_tmbfit", list(x))
  if (inherits(x, "opal_obj")) {
    validate_opal_obj(x, results = TRUE)
    if (is.null(x$mcmc)) stop("This opal_obj has no posterior.", call. = FALSE)
    x <- x$mcmc
  }
  if (inherits(x, "opal_fit")) {
    validate_opal_fit(x)
    if (is.null(x$mcmc)) {
      stop("This `opal_fit` has no stored MCMC output.", call. = FALSE)
    }
    x <- x$mcmc
  }
  if (!inherits(x, "opal_mcmc")) {
    stop("`x` must be an `opal_fit` or `opal_mcmc`.", call. = FALSE)
  }

  samples <- x$samples
  # SparseNUTS always removes the last column when extracting parameters.
  # Put lp__ last, or mark it as unknown for imported parameter-only draws.
  if (!"lp__" %in% dimnames(samples)[[3L]]) {
    original <- samples
    samples <- array(NA_real_, dim = c(dim(original)[1:2], dim(original)[3L] + 1L),
      dimnames = c(dimnames(original)[1:2], list(c(x$par_names, "lp__"))))
    samples[, , seq_along(x$par_names)] <- original
  } else {
    samples <- samples[, , c(x$par_names, "lp__"), drop = FALSE]
  }
  sampler_params <- x$sampler_params
  samples_unbounded <- x$samples_unbounded
  warmup <- x$warmup
  if (warmup == 0L) {
    synthetic_index <- c(1L, seq_len(dim(samples)[1L]))
    samples <- samples[synthetic_index, , , drop = FALSE]
    if (!is.null(sampler_params)) {
      sampler_params <- lapply(
        sampler_params,
        function(z) z[synthetic_index, , drop = FALSE]
      )
    }
    if (!is.null(samples_unbounded) &&
        is.array(samples_unbounded) &&
        length(dim(samples_unbounded)) == 3L) {
      samples_unbounded <- samples_unbounded[
        synthetic_index,
        ,
        ,
        drop = FALSE
      ]
    }
    warmup <- 1L
  }

  out <- list(
    samples = samples,
    sampler_params = sampler_params,
    mle = x$mle,
    monitor = x$monitor,
    model = x$model,
    metric = x$metric,
    par_names = x$par_names,
    max_treedepth = x$max_treedepth,
    warmup = warmup,
    iter = x$iter,
    thin = x$thin,
    timing = x$timing,
    algorithm = x$algorithm,
    samples_unbounded = samples_unbounded,
    inits = x$inits
  )
  class(out) <- c("tmbfit", "list")
  out
}

#' Save and read portable opal fits
#'
#' `save_opal_fit()` writes atomically and refuses to replace an existing file
#' unless requested. `read_opal_fit()` verifies the portable payload and can
#' rebuild its transient RTMB objective.
#'
#' @param x An `opal_fit` object.
#' @param file Path to an RDS file.
#' @param compress Compression passed to [saveRDS()].
#' @param overwrite Replace an existing file.
#' @param strict Treat scientific-contract incompatibility as an error.
#' @param rebuild Rebuild and cache the RTMB objective after reading. Defaults
#'   to `strict`.
#' @param integrity Runtime-payload verification mode. `"exact"` requires the
#'   raw serialized payload identity to match. `"portable"` permits a mismatch
#'   across R versions, provided the rebuilt objective is verified.
#' @return `save_opal_fit()` invisibly returns the normalized path;
#'   `read_opal_fit()` returns an `opal_fit`.
#' @name opal_fit_io
NULL

#' @rdname opal_fit_io
#' @export
#'
save_opal_fit <- function(x, file, compress = "gzip", overwrite = FALSE) {
  .opal_gate("save_opal_fit", list(x))
  validate_opal_fit(x)
  x$runtime_id <- .opal_fit_runtime_id(x)
  file <- path.expand(file)
  directory <- dirname(file)
  if (!dir.exists(directory)) {
    stop("Output directory does not exist: ", directory, call. = FALSE)
  }
  if (file.exists(file) && !isTRUE(overwrite)) {
    stop(
      "File already exists; set `overwrite = TRUE` to replace it: ",
      file,
      call. = FALSE
    )
  }

  temporary_file <- tempfile(
    pattern = ".opal-fit-",
    tmpdir = directory,
    fileext = ".rds"
  )
  on.exit(unlink(temporary_file), add = TRUE)
  saveRDS(x, file = temporary_file, compress = compress, version = 3L)

  backup_file <- NULL
  if (file.exists(file)) {
    backup_file <- tempfile(
      pattern = ".opal-fit-backup-",
      tmpdir = directory,
      fileext = ".rds"
    )
    if (!file.rename(file, backup_file)) {
      stop("Could not stage the existing fit for replacement.", call. = FALSE)
    }
  }
  if (!file.rename(temporary_file, file)) {
    restored <- is.null(backup_file) || file.rename(backup_file, file)
    if (restored) {
      stop("Could not move the completed fit into place.", call. = FALSE)
    }
    stop(
      "Could not install the new fit or restore the previous file; backup: ",
      backup_file,
      call. = FALSE
    )
  }
  if (!is.null(backup_file) && unlink(backup_file) != 0L) {
    warning("The previous fit backup could not be removed: ", backup_file,
            call. = FALSE)
  }
  invisible(normalizePath(file, mustWork = TRUE))
}

#' @rdname opal_fit_io
#' @export
#'
read_opal_fit <- function(file, strict = FALSE, rebuild = strict,
                          integrity = c("exact", "portable")) {
  integrity <- match.arg(integrity)
  if (!is.logical(strict) || length(strict) != 1L || is.na(strict) ||
      !is.logical(rebuild) || length(rebuild) != 1L || is.na(rebuild)) {
    stop("`strict` and `rebuild` must each be `TRUE` or `FALSE`.",
         call. = FALSE)
  }
  x <- readRDS(file)
  .opal_gate("read_opal_fit", list(x))
  validate_opal_fit(x)
  runtime_identity_matches <- .opal_validate_runtime_identity(x, integrity)
  if (!runtime_identity_matches && !isTRUE(rebuild)) {
    warning(
      "Portable runtime identity was not independently verified because `rebuild = FALSE`.",
      call. = FALSE
    )
  }

  compatibility <- opal_fit_compatibility(x)
  messages <- c(compatibility$errors, compatibility$warnings)
  if (length(compatibility$errors) && isTRUE(strict)) {
    stop(paste(messages, collapse = " "), call. = FALSE)
  }
  if (length(messages)) warning(paste(messages, collapse = " "), call. = FALSE)
  if (isTRUE(rebuild)) {
    if (length(compatibility$errors)) {
      stop("Cannot rebuild an incompatible opal fit.", call. = FALSE)
    }
    rebuild_opal_object(
      x, strict = TRUE, silent = TRUE, cache = TRUE, integrity = integrity
    )
  }
  x
}

.opal_estimability_status <- function(x) {
  if (is.null(x)) return("not run")
  .opal_fit_or(x$message, x$status)
}

#' @export
print.opal_fit <- function(x, ...) {
  validate_opal_fit(x)
  opt <- x$fit$opt
  cat("<opal_fit>\n")
  cat("  Model:        ", x$model$name, " (schema ",
      x$model$schema_version, ")\n", sep = "")
  cat("  opal version: ", x$model$package_version, "\n", sep = "")
  cat("  Parameters:   ", length(opt$par), " active\n", sep = "")
  cat("  Objective:    ", format(signif(opt$objective, 10L)), "\n", sep = "")
  cat("  Convergence:  ", opt$convergence, "\n", sep = "")
  cat("  Estimability: ",
      .opal_estimability_status(x$fit$estimability), "\n", sep = "")
  if (is.null(x$mcmc)) {
    cat("  MCMC:         not stored\n")
  } else {
    cat("  MCMC:         stored [",
        paste(dim(x$mcmc$samples), collapse = " x "), "]\n", sep = "")
  }
  cat("  Derived sets: ", length(x$derived), "\n", sep = "")
  cat("  Created:      ", x$provenance$created_at, "\n", sep = "")
  invisible(x)
}

#' @export
summary.opal_fit <- function(object, ...) {
  validate_opal_fit(object)
  opt <- object$fit$opt
  out <- list(
    model = data.frame(
      model = object$model$name,
      model_schema = object$model$schema_version,
      scientific_version = object$model$scientific_version,
      opal_version = object$model$package_version,
      stringsAsFactors = FALSE
    ),
    optimization = data.frame(
      method = object$optimization$method,
      n_parameters = length(opt$par),
      objective = opt$objective,
      convergence = opt$convergence,
      message = .opal_fit_or(opt$message, NA_character_),
      stringsAsFactors = FALSE
    ),
    estimability = .opal_estimability_status(object$fit$estimability),
    mcmc_dimensions = if (is.null(object$mcmc)) {
      NULL
    } else {
      dim(object$mcmc$samples)
    },
    derived = names(object$derived),
    metadata = object$provenance$metadata
  )
  class(out) <- c("summary.opal_fit", "list")
  out
}

#' @export
print.summary.opal_fit <- function(x, ...) {
  cat("opal fitted-model summary\n\n")
  print(x$model, row.names = FALSE)
  cat("\nOptimization\n")
  print(x$optimization, row.names = FALSE)
  cat("\nEstimability: ", x$estimability, "\n", sep = "")
  if (!is.null(x$mcmc_dimensions)) {
    cat("MCMC dimensions: ",
        paste(x$mcmc_dimensions, collapse = " x "), "\n", sep = "")
  }
  if (length(x$derived)) {
    cat("Derived results: ", paste(x$derived, collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}

#' @export
print.opal_mcmc <- function(x, ...) {
  cat("<opal_mcmc>\n")
  cat("  Samples:   ", paste(dim(x$samples), collapse = " x "), "\n",
      sep = "")
  cat("  Algorithm: ", x$algorithm, "\n", sep = "")
  cat("  Scope:     ", .opal_fit_or(x$parameter_scope, "unattached"), "\n",
      sep = "")
  invisible(x)
}

# `RTMB::MakeADFun()` arguments opal sets itself, and options it does not
# support (they change the parameter layout or move the Laplace approximation
# into C++, which the fit, check and report code do not expect). The
# unsupported ones are rejected only when set to a non-default value, so
# objects that carry the harmless defaults (intern = FALSE, profile = NULL,
# integrate = NULL, ADreport = FALSE) stay valid.
.opal_makeadfun_core_args <- c("func", "parameters", "map", "random", "silent")
.opal_makeadfun_unsupported_args <- c("intern", "integrate", "profile", "ADreport")

# The formals of `RTMB::MakeADFun()` before `...`: the names that match
# arguments; anything else goes to `...`.
.opal_makeadfun_formals <- function() {
  formal <- names(formals(RTMB::MakeADFun))
  formal[seq_len(match("...", formal) - 1L)]
}

# Each supplied name resolved as do.call() resolves it against
# `RTMB::MakeADFun()`'s formals before `...`: formals matched exactly (by the
# other supplied names and by the arguments opal injects itself) are taken
# first, then a name that is not a formal matches the
# remaining formals by unique abbreviation. Names matching nothing stay as
# they are (they go to `...`); an ambiguous abbreviation is an error.
.opal_makeadfun_resolve_names <- function(supplied) {
  formal <- .opal_makeadfun_formals()
  open <- setdiff(formal, c(.opal_makeadfun_core_args, supplied))
  vapply(supplied, function(name) {
    if (is.na(name) || !nzchar(name) || name %in% formal) return(name)
    hits <- open[startsWith(open, name)]
    if (length(hits) > 1L) {
      stop("`makeadfun_args` has an ambiguous name `", name,
           "` (it matches ", paste(hits, collapse = ", "),
           "); use the full argument name.", call. = FALSE)
    }
    if (length(hits)) hits else name
  }, character(1), USE.NAMES = FALSE)
}

# `remedy`, a function giving the error's last sentence from the names as
# supplied, the names as resolved (full argument names) and the positions of
# the unsupported entries: by default, rebuild the object; opal_read() names
# how to recover a file (#279).
.opal_check_makeadfun_args <- function(makeadfun_args, remedy = NULL, duplicates = FALSE) {
  if (!length(makeadfun_args)) return(invisible(makeadfun_args))
  supplied <- names(makeadfun_args)
  resolved <- .opal_makeadfun_resolve_names(supplied)
  show <- function(i) {
    if (identical(supplied[[i]], resolved[[i]])) resolved[[i]]
    else paste0(supplied[[i]], " (", resolved[[i]], ")")
  }
  core <- which(resolved %in% .opal_makeadfun_core_args)
  if (length(core)) {
    stop("`makeadfun_args` must not contain: ",
         paste(vapply(core, show, character(1)), collapse = ", "),
         ".", call. = FALSE)
  }
  set <- vapply(seq_along(resolved), function(i) {
    value <- makeadfun_args[[i]]
    switch(resolved[[i]],
           intern = , ADreport = !identical(value, FALSE),
           integrate = , profile = !is.null(value),
           FALSE)
  }, logical(1))
  unsupported <- which(set)
  if (length(unsupported)) {
    stop("`makeadfun_args` cannot set ",
         paste(vapply(unsupported, show, character(1)), collapse = ", "),
         ": opal does not support ",
         if (length(unsupported) > 1L) "them" else "it",
         " (it changes the parameter layout or where the Laplace ",
         "approximation runs). ",
         if (is.null(remedy)) {
           paste0("Rebuild the object without ",
                  if (length(unsupported) > 1L) "them" else "it", ".")
         } else {
           remedy(supplied, resolved, unsupported)
         },
         call. = FALSE)
  }
  # Two entries naming one supported argument (r and ri: ridge.correct) fail
  # inside MakeADFun() at build. A stored object with them still reads, so the
  # check here only warns with opal_read()'s recovery advice (`duplicates`);
  # opal_obj() and opal_update() refuse new ones (#338).
  if (duplicates && !is.null(remedy)) {
    formal <- .opal_makeadfun_formals()
    twice <- unique(resolved[duplicated(resolved) & resolved %in% formal])
    if (length(twice)) {
      text <- .opal_informing(paste0(
        "`makeadfun_args` names ", paste0("`", twice, "`", collapse = ", "),
        " more than once (", paste(unique(supplied[resolved %in% twice]), collapse = ", "),
        "), which MakeADFun() cannot match. ", remedy(supplied, resolved, integer(0))))
      if (!is.null(text)) .opal_warn("makeadfun_args_duplicate", text)
    }
  }
  invisible(makeadfun_args)
}

# New `makeadfun_args` (opal_obj(), opal_update()) may not name one supported
# argument twice (r and ri are both ridge.correct): MakeADFun() would fail at
# build (#338). Object validation does not check it, so a stored object holding
# them can still be read and inspected.
.opal_check_makeadfun_duplicates <- function(makeadfun_args) {
  if (!length(makeadfun_args) || !is.list(makeadfun_args) || is.null(names(makeadfun_args))) {
    return(invisible(makeadfun_args))
  }
  supplied <- names(makeadfun_args)
  resolved <- tryCatch(.opal_makeadfun_resolve_names(supplied), error = function(e) NULL)
  if (is.null(resolved)) return(invisible(makeadfun_args))
  twice <- unique(resolved[duplicated(resolved) & resolved %in% .opal_makeadfun_formals()])
  if (length(twice)) {
    stop("`makeadfun_args` names ", paste0("`", twice, "`", collapse = ", "),
         " more than once (", paste(unique(supplied[resolved %in% twice]), collapse = ", "),
         "); give each argument once, by its full name.", call. = FALSE)
  }
  invisible(makeadfun_args)
}
