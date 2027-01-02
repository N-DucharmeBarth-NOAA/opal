# Portable staged assessment objects -----------------------------------------

.opal_obj_schema <- 1L
.opal_obj_cache <- new.env(parent = emptyenv())

# A copy of x with every list and atomic vector freshly allocated. R <= 4.5
# serializes internal object flags (such as the growable bit that R sets on
# vectors extended by assignment, e.g. the names of a data frame built column
# by column) and R >= 4.6 does not, so the stored object alone does not hash
# equally across R versions. Compact row names keep their stored form.
.opal_obj_canonical <- function(x) {
  if (isS4(x)) return(x)
  if (typeof(x) == "list") {
    y <- vector("list", length(x))
    for (i in seq_along(x)) if (!is.null(x[[i]])) y[[i]] <- .opal_obj_canonical(x[[i]])
  } else if (is.atomic(x) && !is.null(x)) {
    y <- vector(typeof(x), length(x))
    y[] <- x
    attributes(y) <- NULL
  } else {
    return(x)
  }
  a <- attributes(x)
  if (!is.null(a)) attributes(y) <- lapply(a, .opal_obj_canonical)
  if ("row.names" %in% names(a)) {
    attr(y, "row.names") <- .opal_obj_canonical(.row_names_info(x, 0L))
  }
  y
}

# `legacy = TRUE` hashes the object as stored, as opal < 0.1.5 did; use it
# only to accept identifiers written by those versions.
.opal_obj_hash <- function(x, legacy = FALSE) {
  if (!legacy) x <- .opal_obj_canonical(x)
  # Version 2 avoids ALTREP encodings. The writer-version header is not part
  # of the payload identity: the same data must hash equally across R versions.
  bytes <- serialize(x, NULL, version = 2L)
  bytes[7:10] <- as.raw(0L)
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  writeBin(bytes, path)
  unname(tools::md5sum(path))
}

# TRUE when `id` is the hash of `x`, or its legacy hash (opal < 0.1.5).
.opal_obj_hash_matches <- function(id, x) {
  identical(id, .opal_obj_hash(x)) || identical(id, .opal_obj_hash(x, legacy = TRUE))
}

.opal_model_identity <- function(model) {
  model[c("name", "schema_version", "scientific_version", "signature")]
}

.opal_obj_identity <- function(x, legacy = FALSE) {
  target <- if (.opal_is_v7(x)) .opal_identity_target_v7(x) else list(
    model = .opal_model_identity(x$model),
    data = .opal_data_of(x), parameters = x$parameters, map = x$map,
    random = x$random, makeadfun_args = x$makeadfun_args, bounds = x$bounds
  )
  list(target = .opal_obj_hash(target, legacy), fit = .opal_obj_hash(x$fit[c(
    "opt", "parameters", "last_par_best"
  )], legacy))
}

.opal_obj_identity_matches <- function(x) {
  identical(x$identity, .opal_obj_identity(x)) ||
    identical(x$identity, .opal_obj_identity(x, legacy = TRUE))
}

# Replaces identifiers written by opal < 0.1.5 with portable hashes, so that an
# object re-saved under R <= 4.5 also verifies under R >= 4.6. Only identities
# and payloads that verify against their current content are migrated, together
# with every reference to them. Without `payloads`, objects whose identity is
# already portable are returned unchanged.
.opal_obj_migrate <- function(x, payloads = FALSE) {
  if (!is.list(x$identity)) return(x)
  source <- x
  ids <- character()
  # A fit of the new engine that was made before a vector got its present name.
  present <- function(value) value
  if (.opal_is_v7(x) && any(names(x$parameters) %in% .opal_former_names) &&
      .opal_obj_identity_matches(x)) {
    present <- .opal_with_present_names
    payloads <- TRUE
    old <- unlist(x$identity)
    # Only what holds names of the engine: a fleet or a label of the user keeps its own.
    k <- intersect(c("parameters", "map", "random", "bounds", "phases", "build", "fit"), names(x))
    x[k] <- present(unclass(x)[k])
    k <- intersect(c("priors", "version_values", "deviation_terms"), names(x$engine_inputs))
    x$engine_inputs[k] <- present(x$engine_inputs[k])
    # What a point of a profile holds; its labels are the user's.
    if (!is.null(x[["pinned"]])) {
      names(x$pinned$configured) <- .opal_vector_name(names(x$pinned$configured))
      x$pinned$at$parameter <- .opal_vector_name(x$pinned$at$parameter)
    }
    x$identity <- .opal_obj_identity(x)
    ids <- stats::setNames(unlist(x$identity), old)
  }
  current <- .opal_obj_identity(x)
  stale <- names(current)[!vapply(names(current), function(k) {
    identical(x$identity[[k]], current[[k]])
  }, logical(1L))]
  if (!payloads && !length(stale)) return(x)
  if (length(stale)) {
    legacy <- .opal_obj_identity(x, legacy = TRUE)
    for (k in stale) {
      old <- x$identity[[k]]
      if (is.character(old) && length(old) == 1L && identical(old, legacy[[k]])) {
        ids[[old]] <- current[[k]]
        x$identity[[k]] <- current[[k]]
      }
    }
  }
  remap <- function(id) {
    if (is.character(id) && length(id) == 1L && !is.na(id) && id %in% names(ids)) ids[[id]] else id
  }
  rehash <- function(record, update) {
    if (!is.list(record) || is.null(record$payload_id)) return(record)
    old <- record$payload_id
    body <- function(r) r[setdiff(names(r), "payload_id")]
    if (!.opal_obj_hash_matches(old, body(record))) return(record)
    record <- update(present(record))
    record$payload_id <- .opal_obj_hash(body(record))
    if (!identical(record$payload_id, old)) ids[[old]] <<- record$payload_id
    record
  }
  posterior <- function(m) {
    m$target_id <- remap(m$target_id)
    m$fit_id <- remap(m$fit_id)
    m
  }
  check <- function(r) {
    if (is.list(r$identity)) r$identity <- lapply(r$identity, remap)
    r
  }
  x["mcmc"] <- list(rehash(x$mcmc, posterior))
  x$mcmc_history <- lapply(x$mcmc_history, function(h) {
    if (!is.list(h)) return(h)
    h["mcmc"] <- list(rehash(h$mcmc, posterior))
    if (!is.null(h$target_id)) h$target_id <- remap(h$target_id)
    if (!is.null(h$fit_id)) h$fit_id <- remap(h$fit_id)
    if (!is.null(h$validation)) h$validation <- rehash(h$validation, check)
    h
  })
  if (is.list(x$validation)) x$validation[] <- lapply(x$validation, rehash, check)
  # Derived results can hold complete objects, such as the conditional fits of
  # opal_profile(); their identifiers are migrated too. The stored points of a profile on the
  # new engine are such objects only together with `source`, whose configuration they have.
  derived <- function(r) {
    r <- check(r)
    r["result"] <- list(.opal_points(r$result, function(point) {
      if (!inherits(point, "opal_point")) return(point)
      .opal_point_store(.opal_obj_migrate(.opal_point_whole(point, source), payloads = TRUE))
    }))
    r["result"] <- list(.opal_obj_migrate_nested(r$result))
    r
  }
  if (is.list(x$derived)) x$derived[] <- lapply(x$derived, rehash, derived)
  x
}

# Migrates every opal_obj nested in plain lists within `value`, as opal_save()
# migrates the object itself. Other values are returned unchanged.
.opal_obj_migrate_nested <- function(value) {
  if (inherits(value, "opal_obj")) return(.opal_obj_migrate(value, payloads = TRUE))
  if (!is.list(value) || is.data.frame(value) || isS4(value) || !length(value)) return(value)
  migrated <- lapply(value, .opal_obj_migrate_nested)
  changed <- !mapply(identical, migrated, as.list(value))
  if (any(changed)) value[changed] <- migrated[changed]
  value
}

# The key of a runtime in the cache of the session. That of the new engine also depends on the
# table of outputs, which its RTMB::sdreport() reports, and with random effects on the option
# opal.save_memory: a runtime made under the other value would hide a change of it.
.opal_obj_runtime_id <- function(x) {
  v7 <- .opal_is_v7(x)
  .opal_obj_hash(c(x$identity, if (v7) list(outputs = .opal_outputs_id(x[["config"]])),
                   if (v7 && .opal_obj_has_random(x)) list(save_memory = .opal_save_memory())))
}

.opal_obj_stage <- function(x) {
  if (!is.null(x$mcmc)) return("sampled")
  if (!is.null(x$fit$opt)) return("fitted")
  if (!is.null(x$build)) return("built")
  if (!is.null(x$parameters) && !is.null(x$map)) return("configured")
  "data"
}

.opal_obj_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
}

.opal_obj_portable <- function(x, name) {
  if (.opal_contains_nonportable(x)) {
    stop("`", name, "` contains non-portable state.", call. = FALSE)
  }
}

.opal_obj_parameters <- function(parameters, map, random) {
  if (!is.character(random) || anyNA(random) || any(!nzchar(random)) || anyDuplicated(random)) {
    stop("Invalid random-effect names.", call. = FALSE)
  }
  if (is.null(parameters)) {
    if (!is.null(map)) {
      .opal_validate_named_list(map, "map")
      if (any(!vapply(map, is.factor, logical(1L)))) stop("Map entries must be factors.", call. = FALSE)
    }
    # Parameter names and dimensions can only be checked after defaults resolve.
    return(invisible(NULL))
  }
  .opal_validate_named_list(parameters, "parameters")
  if (!length(parameters) || any(vapply(parameters, function(p) {
    !is.numeric(p) || anyNA(p)
  }, logical(1L)))) stop("Parameters must be numeric arrays without NA values.", call. = FALSE)
  if (!is.null(map)) {
    .opal_validate_named_list(map, "map")
    if (length(setdiff(names(map), names(parameters)))) {
      stop("The map contains unknown parameters.", call. = FALSE)
    }
    for (name in names(map)) {
      if (!is.factor(map[[name]]) ||
          length(map[[name]]) != length(parameters[[name]]) ||
          (!is.null(dim(map[[name]])) &&
           !identical(dim(map[[name]]), dim(parameters[[name]])))) {
        stop("Invalid map for `", name, "`.", call. = FALSE)
      }
    }
    for (name in names(parameters)) {
      nonfinite <- !is.finite(parameters[[name]])
      if (any(nonfinite) && (is.null(map[[name]]) || any(!is.na(map[[name]][nonfinite])))) {
        stop("Non-finite parameter values must be fixed in the map.", call. = FALSE)
      }
    }
  }
  if (!is.character(random) || anyNA(random) || anyDuplicated(random) ||
      length(setdiff(random, names(parameters)))) {
    stop("Invalid random-effect names.", call. = FALSE)
  }
}

#' Validate a staged Opal object
#'
#' Checks structural and model-state integrity without building an objective.
#' Full result verification additionally checks posterior payload identities.
#' @param x An `opal_obj`.
#' @param results Verify stored posterior draws and attempt history.
#' @return `x`, invisibly.
#' @export
validate_opal_obj <- function(x, results = FALSE) {
  .opal_refuse_point(x)
  .opal_obj_flag(results, "results")
  content <- if (.opal_is_v7(x)) c("config", "engine_inputs") else "data"
  required <- c("schema_version", "model", content, "parameters", "map",
                "random", "bounds", "control", "makeadfun_args", "configuration",
                "build", "fit", "mcmc", "mcmc_history", "derived", "validation",
                "provenance", "identity")
  if (!inherits(x, "opal_obj") || !is.list(x) ||
      length(setdiff(required, names(x))) ||
      !identical(x$schema_version, .opal_obj_schema)) {
    # An object of a later contract can have other elements: then that is the cause.
    if (.opal_is_v7(x)) .opal_obj_same_contract(x)
    .opal_refuse_saved_file(x)
    if (inherits(x, c("opal_config", "opal_setup"))) .opal_stop_before_object(NULL, x)
    stop("Invalid or unsupported opal_obj schema.", call. = FALSE)
  }
  for (name in c(content, "makeadfun_args", "configuration", "fit", "derived",
                 "validation", "provenance")) {
    .opal_validate_named_list(x[[name]], name)
  }
  .opal_obj_parameters(x$parameters, x$map, x$random)
  .opal_obj_phases(x$phases, x$parameters, x$map, .opal_phase_random(x))
  # opal_setup() has checked the growth of a v7 object.
  if (!.opal_is_v7(x)) .opal_obj_validate_growth(.opal_data_of(x), x$parameters)
  if (!is.null(x$control)) .opal_validate_named_list(x$control, "control")
  .opal_check_makeadfun_args(x$makeadfun_args)
  if (!identical(x$model$name, .opal_model_name(.opal_engine_of(x))) ||
      !is.character(x$model$scientific_version)) {
    stop("Invalid model metadata.", call. = FALSE)
  }
  if (!is.null(x$fit$opt)) {
    opt <- x$fit$opt
    if (!is.list(opt) || !is.numeric(opt$par) || is.null(names(opt$par)) ||
        any(!is.finite(opt$par)) || length(opt$objective) != 1L ||
        !is.finite(opt$objective) || is.null(x$fit$parameters) ||
        !is.numeric(x$fit$last_par_best) || any(!is.finite(x$fit$last_par_best))) {
      stop("Invalid fitted state.", call. = FALSE)
    }
    .opal_obj_parameters(x$fit$parameters, x$map, x$random)
    if (!identical(names(x$fit$parameters), names(x$parameters)) ||
        !identical(lapply(x$fit$parameters, dim), lapply(x$parameters, dim)) ||
        !identical(lengths(x$fit$parameters), lengths(x$parameters))) {
      stop("Fitted parameter structure differs from the configuration.", call. = FALSE)
    }
    if (!is.null(x$bounds)) .opal_normalize_bounds(x$bounds, opt$par)
  }
  if (!.opal_obj_identity_matches(x)) {
    stop("Model state was modified directly; ", if (.opal_is_v7(x)) paste(
      "change its configuration instead, run opal_setup() on that and make a new object",
      "with opal_obj().") else "use opal_update().",
      if (.opal_is_v7(x)) tryCatch(.opal_point_advice(x), error = function(e) ""), call. = FALSE)
  }
  .opal_check_present_names(x)
  # The identity leaves the table of outputs out.
  if (.opal_is_v7(x) && !is.null(x$configuration$outputs_id) &&
      !identical(x$configuration$outputs_id, .opal_outputs_id(x[["config"]]))) {
    stop("The table `outputs` was modified directly; use opal_update(x, outputs = ).",
         call. = FALSE)
  }
  if (!is.list(x$mcmc_history)) stop("Invalid MCMC history.", call. = FALSE)
  if (!is.null(x$mcmc) &&
      (!inherits(x$mcmc, "opal_mcmc") ||
       !identical(x$mcmc$target_id, x$identity$target))) {
    stop("Posterior does not belong to this model configuration.", call. = FALSE)
  }
  if (results) {
    .opal_obj_portable(unclass(x), "opal_obj")
    payloads <- c(list(x$mcmc), lapply(x$mcmc_history, `[[`, "mcmc"))
    for (m in payloads) {
      if (is.null(m)) next
      .opal_portable_mcmc(m, m$settings)
      if (!.opal_obj_hash_matches(m$payload_id, m[setdiff(names(m), "payload_id")])) {
        stop("Stored posterior payload was modified.", call. = FALSE)
      }
    }
  }
  invisible(x)
}

# The growth options of a data list.
.opal_obj_validate_growth <- function(data, parameters) {
  .validate_growth_options(
    data$n_age, data$A1,
    log_k_mult = parameters$log_k_mult,
    k_mult_ages = data$k_mult_ages,
    plus_group_adjust = if (is.null(data$growth_plus_group_adjust)) FALSE else data$growth_plus_group_adjust,
    check_length = !is.null(parameters),
    growth_model = if (is.null(data$growth_model)) "vonB" else data$growth_model,
    A2 = data$A2,
    age_offset = if (is.null(data$growth_age_offset)) 0 else data$growth_age_offset
  )
}

.opal_obj_seal <- function(x) {
  x <- .opal_obj_migrate(x)
  x$identity <- .opal_obj_identity(x)
  x$provenance$updated_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  validate_opal_obj(x)
  x
}

# An error when `x` has another contract than the models of this version of opal.
.opal_obj_same_contract <- function(x) {
  current <- .opal_model_metadata(.opal_engine_of(x))
  if (!identical(x$model$scientific_version, current$scientific_version) ||
      !identical(x$model$schema_version, current$schema_version)) {
    stop("This object uses a different scientific model contract",
         if (.opal_is_v7(x)) sprintf(" (%s; this version of opal has %s)",
                                     x$model$scientific_version, current$scientific_version),
         ".", call. = FALSE)
  }
  current
}

.opal_obj_compatible <- function(x) {
  current <- .opal_obj_same_contract(x)
  if (!.opal_signature_matches(x$model$signature, current$signature)) {
    warning("The model implementation checksum differs from the saved object.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Create a portable Opal assessment object
#'
#' Creates an S3 object before fitting. Configuration, fitted results, and
#' posterior samples remain ordinary R data. RTMB objectives are cached within
#' the current session, a bounded number of them (see [opal_clear_cache()]).
#' Explicit inputs are recommended for custom
#' stocks; `model` identifies a bundled parameter configuration when needed.
#' @param data Named model data list, or an [opal_setup()] object: then the
#'   data, parameters, map, random effects, bounds and phases come from the
#'   configuration (`opal_obj(opal_setup(cfg))`), and `parameters`, `map`,
#'   `random`, `bounds`, `model` and `phases` are not given. The setup also
#'   says which engine the object uses (see [opal_setup()]).
#' @param parameters Named initial parameter list, or NULL for bundled defaults.
#' @param map RTMB map. NULL resolves defaults; `list()` explicitly frees all parameters.
#' @param random Names of random-effect parameters.
#' @param bounds A data frame with `lower` and `upper` columns, or a list of
#'   numeric `lower` and `upper` vectors in active RTMB parameter order.
#'   Use `NULL` to derive bounds with [get_bounds()] (for the bundled
#'   `model = "baseline"` with its bundled map, [opal_baseline_bounds]).
#' @param control Optimiser controls.
#' @param model Optional bundled configuration name for [get_parameters()]; an
#'   unknown name is an error, and so is `model` with an [opal_setup()] object
#'   (`setup_argument`: everything comes from the configuration). With
#'   `model = "baseline"`, a `map` that is not supplied is [opal_baseline_map]
#'   and `bounds` that are not supplied are [opal_baseline_bounds] (when the map
#'   is that one), also after [opal_update()] changes the parameters or sets
#'   `bounds = NULL`, as long as the parameters have the bundled layout; with
#'   random effects the bounds of the random blocks are left out. Anything
#'   supplied is used as given. Parameters of another layout (e.g. growth K
#'   multipliers or another growth form) cannot take the bundled map and
#'   bounds: those not supplied then come from [get_map()] and [get_bounds()],
#'   and a message says so.
#' @param makeadfun_args Additional portable arguments for `RTMB::MakeADFun()`.
#'   `func`, `parameters`, `map`, `random` and `silent` are set by opal and
#'   cannot be supplied, abbreviated or not. `intern`, `integrate`, `profile` and
#'   `ADreport` are not supported (they change the parameter layout or move
#'   the Laplace approximation into C++, which fitting and checking do not
#'   expect): setting one to anything but its default (`intern = FALSE`,
#'   `ADreport = FALSE`, `integrate = NULL`, `profile = NULL`) is an error,
#'   while the defaults are accepted. Argument names are matched as
#'   `RTMB::MakeADFun()` matches them, so abbreviations are checked too.
#' @param metadata Named user metadata.
#' @param phases Optional phased-estimation setting, stored like `map`:
#'   `NULL` (the default) estimates everything in one phase. Used by
#'   [opal_fit()]. See Details.
#' @return An `opal_obj`. Construction never optimises or samples.
#' @details
#' Use one object throughout the workflow: construct, optionally build, fit,
#' sample, report, and save. `summary()` reports the lifecycle stage separately
#' from fit and MCMC checks. Results live in `$fit`, `$mcmc`, `$validation`, and
#' `$derived`; labels live in `$provenance$metadata`. Use [opal_update()] to
#' change configuration rather than assigning directly to scientific fields.
#'
#' An object of the new engine (`opal_setup(cfg, engine = "event_walk")`) holds
#' its configuration (`$config`) and the engine's inputs (`$engine_inputs`)
#' instead of `$data`, which is `NULL`.
#'
#' `parameters$log_cpue_q` must have one value per index (the count is
#' `data$n_index`, or the largest CPUE index when that is higher), or a single
#' value for all; any other length is an error of class `opal_obj_index_q_length`.
#' A data list without `len_lower`, `len_upper` or `len_mid` gets them from
#' `len_bin_start`, `len_bin_width` and `n_len`, or `len_mid` from the two edge
#' vectors. A list that lacks an edge vector and does not define the grid is an
#' error of class `opal_data_length_grid`, and so is one whose midpoints the model
#' needs and opal cannot work out.
#' Observed catch that is NA, NaN or infinite is an error of class
#' `opal_data_catch_invalid`. A `bounds` that does not match the estimated
#' parameters (its length, or the order of its names) is an error of class
#' `opal_bounds_layout`, raised when the object is built ([opal_build()]), not
#' by `opal_obj()` or `opal_update()`.
#'
#' `phases` says in which estimation phases each element the map estimates is
#' free, in one of two forms:
#' * Cumulative (ADMB-style): a named list shaped like `map`, holding for each
#'   estimated element a positive whole number `k` (held at its current value
#'   in phases `1, ..., k - 1`, estimated from phase `k` on) and `NA` where the
#'   map fixes the element. Parameters left out are in phase 1, so
#'   `list(rdev_y = 2)` estimates the recruitment deviations in phase 2 only
#'   (`rdev_est` on the new engine).
#' * Explicit phase sets: an unnamed list with one entry per phase, each a
#'   named list shaped like `map` holding `TRUE` where the element is free in
#'   that phase, `FALSE` where it is held and `NA` where the map fixes it.
#'   Parameters left out of a phase are free in it. This form can hold a
#'   parameter fixed in a middle phase.
#'
#' Phase numbers run from 1 without gaps and every phase frees at least one
#' element. Elements sharing a map level are in the same phases. The last
#' phase estimates every element the map estimates, so the reported optimum is
#' for the full model; fix elements meant to stay fixed in `map`. Random-effect
#' parameters are free only in the last phase, and then in all their estimated
#' elements. `phases` is an optimisation setting, like `control`: it is not part
#' of the model's identity, and changing it with [opal_update()] keeps a fit.
#' It is checked against the parameters and map once both are resolved.
#' [opal_fit()] fits the phases in turn, with random effects in the last
#' phase only; see its Details.
#'
#' Observed catch (`data$catch_obs_ysf`) that is NA, NaN or infinite (a logical
#' array such as `array(NA, dim)` too) is rejected with an error of class
#' `opal_data_catch_invalid` (id `data_catch_invalid`) naming the cells, with
#' `year` and `season` as 1-based indices into the array. A negative value is
#' accepted and treated as 0 by the model; see [opal_diagnose()].
#' @family assessment workflow
#' @export
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' summary(x)
opal_obj <- function(data, parameters = NULL, map = NULL, random = character(),
                     bounds = NULL, control = NULL, model = NULL,
                     makeadfun_args = list(), metadata = list(), phases = NULL) {
  if (inherits(data, "opal_config")) .opal_stop_before_object("opal_obj", data)
  # A configuration through opal_setup() (#243): the model inputs are the
  # setup's; the fit options stay arguments.
  if (inherits(data, "opal_setup")) {
    given <- c(parameters = !missing(parameters), map = !missing(map),
               random = !missing(random), bounds = !missing(bounds),
               model = !missing(model), phases = !missing(phases))
    if (any(given)) {
      .opal_abort("setup_argument", sprintf(
        "opal_obj(): %s come from the configuration when `data` is an opal_setup object; change them in the configuration (e.g. parameter_values()) and run opal_setup() again.",
        .opal_enumerate(paste0("`", names(given)[given], "`"))))
    }
    if (identical(data$engine, "event_walk")) {
      return(.opal_obj_from_setup_v7(data, control, makeadfun_args, metadata))
    }
    inputs <- data$inputs
    reasons <- if (is.null(inputs)) .opal_adapter_limits(data$config)
    if (length(reasons)) {
      .opal_abort("setup_inputs_unavailable", sprintf(
        "opal_obj(): the engine of opal 0.2.0 cannot build this configuration: %s. Set it up for the new engine: opal_setup(cfg, engine = \"event_walk\").",
        paste(reasons, collapse = "; ")))
    }
    x <- opal_obj(inputs$data, parameters = inputs$parameters, map = inputs$map,
                  random = inputs$random %||% character(), bounds = inputs$bounds,
                  control = control, makeadfun_args = makeadfun_args,
                  metadata = metadata, phases = inputs$phases)
    # The tables that name the engine's steps, fleets and indices, for the
    # plots (#342); not part of the model identity.
    x$configuration$setup <- c(.opal_plot_tables(data$config, data$sel_versions), data$names,
                               .opal_b0_start(data$config))
    return(x)
  }
  # A bundled `model` is validated once, here: a typo is an error, not a different
  # model.
  if (!is.null(model)) .resolve_bundled_model(model = model, fn = "opal_obj")
  data <- .opal_sanitize_tables(data)
  .opal_validate_catch_observations(data)
  if (get_lambdas(data)$penalty < 1) {
    warning("A penalty lambda below 1 weakens crash and posfun penalties.", call. = FALSE)
  }
  .opal_obj_check_arguments(metadata, makeadfun_args)
  .opal_validate_index_q_length(data, parameters)
  .validate_growth_values(data, parameters)
  data <- .opal_require_len_mid(.opal_fill_length_grid(data), parameters)
  .opal_obj_new(
    .opal_model_metadata(),
    list(data = data, parameters = parameters, map = map, random = random, bounds = bounds),
    control = control, phases = phases, makeadfun_args = makeadfun_args, metadata = metadata,
    configuration = list(model = model, origins = list(
      parameters = if (is.null(parameters)) "unresolved" else "supplied",
      map = if (is.null(map)) "unresolved" else "supplied",
      bounds = if (is.null(bounds)) "unresolved" else "supplied")))
}

# What opal_save() writes, and readRDS() reads, is a list with the object in it.
.opal_refuse_saved_file <- function(x) {
  if (is.list(x) && identical(x[["format"]], "opal_obj") && !is.null(x[["checksum"]])) {
    .opal_abort("obj_saved_file", paste(
      "This is the content of a file that opal_save() wrote, not the object. Read the file with",
      "opal_read(file) in place of readRDS(file)."))
  }
}

# Stops the function `fn`, which was given a configuration or the value of opal_setup(), with the
# calls that make of it what `fn` takes: NULL for one that takes an object. Nothing is built silently: the messages of these steps
# are for the user.
.opal_stop_before_object <- function(fn, x) {
  cfg <- inherits(x, "opal_config")
  given <- if (cfg) "a configuration" else "the value of opal_setup()"
  engine <- if (cfg && length(.opal_adapter_limits(x))) ", engine = \"event_walk\"" else ""
  call <- if (cfg) sprintf("opal_setup(cfg%s)", engine) else "setup"
  if (is.null(fn)) {
    .opal_abort("object_steps", sprintf(
      "This is %s, not an object of opal_obj(). Make one first: x <- opal_obj(%s), with `%s` what you gave.",
      given, call, if (cfg) "cfg" else "setup"))
  }
  if (fn != "opal_obj") call <- sprintf("opal_obj(%s)", call)
  .opal_abort("object_steps", sprintf(
    "%s(): this is %s, not %s. Run %s(%s), with `%s` what you gave.", fn, given,
    if (fn == "opal_obj") "a data list or the value of opal_setup()" else "an object of opal_obj()",
    fn, call, if (cfg) "cfg" else "setup"))
}

.opal_obj_check_arguments <- function(metadata, makeadfun_args) {
  .opal_validate_named_list(metadata, "metadata")
  if (is.list(makeadfun_args) && !isTRUE(.opal_dup_state$skip)) {
    .opal_check_makeadfun_duplicates(makeadfun_args)
  }
}

# An object of either engine before anything is built. `content` is the model: the parameters,
# map, random effects and bounds, and what the engine reads beside them (`data`, or `config`
# and `engine_inputs`).
.opal_obj_new <- function(model, content, control, phases, makeadfun_args, metadata,
                          configuration) {
  x <- structure(c(
    list(schema_version = .opal_obj_schema, model = model), content,
    list(control = control, phases = phases, makeadfun_args = makeadfun_args,
         configuration = configuration,
         build = NULL, fit = .opal_fit_empty(),
         mcmc = NULL, mcmc_history = list(), derived = list(), validation = list(),
         provenance = list(created_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
                           metadata = metadata), identity = NULL)
  ), class = c("opal_obj", "list"))
  .opal_obj_portable(unclass(x), "opal_obj")
  .opal_obj_seal(x)
}

# Where the configuration's B0 start came from and its value, for the message of a start that
# is not finite (#347). The origin describes this value, not one that opal_update() or a
# profile has put in its place.
.opal_b0_start <- function(cfg) {
  b0 <- cfg$parameters[cfg$parameters$parameter == "B0", , drop = FALSE]
  list(b0_origin = if (nrow(b0)) as.character(b0$origin[1]) else NA_character_,
       b0_init = if (nrow(b0)) as.numeric(b0$init[1]) else NA_real_)
}

# The fit of an unfitted object.
.opal_fit_empty <- function() {
  list(opt = NULL, parameters = NULL, last_par_best = NULL,
       diagnostics = list(), estimability = NULL)
}

# The one place where an opal_obj's tape is built: the object's runtime, a
# phase's and MCMC's joint density. `map` and `random` are the tape's.
# Prior weights (prior_mapped_only) always come from the object's map: a
# parameter held by the map of a phase still counts as estimated.
# `fixed_deviations = TRUE` (the object's own runtime only) records the random
# deviations that the object's map fixes, for obj$simulate() (#356). It is an
# argument because the other tapes leave `data$fixed_deviations` untouched,
# whereas assigning NULL here would drop an element of that name from the data.
.opal_make_tape <- function(x, parameters, map, random, silent,
                            fixed_deviations = FALSE) {
  # The new engine's inputs hold the map, so simulate() knows what is fixed.
  if (.opal_is_v7(x)) return(.opal_make_tape_v7(x, parameters, map, random, silent))
  data <- .opal_runtime_data(.opal_data_of(x), x$map, parameters)
  if (fixed_deviations) {
    data$fixed_deviations <- .opal_fixed_deviations(x$map, parameters, x$random)
  }
  do.call(RTMB::MakeADFun, c(list(
    func = cmb(opal_model, data), parameters = parameters, map = map,
    # Without random effects NULL: for character() RTMB makes a second tape that nothing uses.
    random = if (length(random)) random, silent = silent), x$makeadfun_args))
}

# Builds an object's RTMB runtime, in one of three modes:
# * fitted `x` (stored-fit branch; opal_rtmb(), opal_check(), opal_read()):
#   evaluates the stored optimum, checks that it reproduces the stored fit,
#   and leaves the stored state in place;
# * unfitted `x` (opal_build(), opal_rtmb()): checks that the start is
#   finite (#267) and that it matches the build, then resets the inner start
#   to the configured random effects (#232);
# * unfitted `x` with `check = FALSE` (.opal_refit_runtime(): a random-effect
#   fit's runtimes, #261, #279; .opal_jitter_centre()): tapes the
#   random-effect Hessian, so that a taping failure is reported as such, and
#   evaluates nothing; the runtime is a newly constructed one.
.opal_obj_make_runtime <- function(x, silent = TRUE, check = TRUE) {
  .opal_obj_compatible(x)
  if (.opal_is_v7(x)) .opal_check_engine_inputs(x)
  if (is.null(x$parameters) || is.null(x$map)) {
    stop("Build the configuration with opal_build() first.", call. = FALSE)
  }
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  if (!.opal_is_v7(x)) {
    data <- .opal_data_of(x)
    get_lambdas(data)
    if (length(data$priors)) .opal_validate_priors(parameters, data$priors)
  }
  object <- .opal_make_tape(x, parameters, x$map, x$random, silent,
                            fixed_deviations = TRUE)
  if (!is.null(x$fit$opt)) {
    if (!identical(names(object$par), names(x$fit$opt$par))) {
      stop("Rebuilt active parameter layout differs.", call. = FALSE)
    }
    object$env$value.best <- Inf
    # Else a Hessian that cannot be taped gives NaN, an objective that "differs" (#411).
    .opal_runtime_tape_hessian_checked(object)
    value <- .opal_stored_objective(object, x)
    if (!isTRUE(all.equal(as.numeric(value), as.numeric(x$fit$opt$objective),
                         tolerance = 1e-6))) {
      .opal_abort("fit_objective_differs",
                  "Rebuilt objective differs from the saved fitted objective.")
    }
    if (!identical(names(object$env$last.par.best), names(x$fit$last_par_best))) {
      stop("Rebuilt complete parameter layout differs.", call. = FALSE)
    }
    if (!isTRUE(all.equal(as.numeric(object$env$last.par.best),
                          as.numeric(x$fit$last_par_best), tolerance = 1e-6))) {
      stop("Rebuilt complete fitted state differs.", call. = FALSE)
    }
    object$par <- x$fit$opt$par
    object$opt <- x$fit$opt
    object$env$last.par.best <- x$fit$last_par_best
  } else {
    if (!is.null(x$build) && !identical(x$build$active_names,
          .opal_expand_parameter_names(names(object$par)))) {
      stop("Rebuilt active parameter layout differs.", call. = FALSE)
    }
    if (!check) {
      .opal_runtime_tape_hessian_checked(object)
      return(object)
    }
    value <- .opal_runtime_start_check(object, x)
    if (!is.null(x$build) &&
        !isTRUE(all.equal(as.numeric(value), x$build$objective, tolerance = 1e-6))) {
      stop("Rebuilt initial objective differs from the saved build.", call. = FALSE)
    }
    .opal_runtime_reset_random(object)
    # opal_build() records this value rather than evaluating the start again.
    attr(object, "opal_start_objective") <- as.numeric(value)
  }
  object
}

# The objective at the stored optimum. On the new engine an inner optimisation that fails there
# is an error that says so; with 0.2.0's engine the caller finds an objective that differs.
# TMB catches the error of the inner optimisation and returns NaN; its text is the last error
# message of R, unless that is still the marker (as in .opal_runtime_start_value()).
.opal_stored_objective <- function(object, x) {
  if (!.opal_is_v7(x) || !length(object$env$random)) return(object$fn(x$fit$opt$par))
  marker <- "opal stored optimum: no inner error"
  try(stop(marker, call. = FALSE), silent = TRUE)
  value <- object$fn(x$fit$opt$par)
  if (!is.finite(value)) {
    error <- .opal_caught_error(marker)
    .opal_abort("inner_failed", paste0(
      "The inner optimisation of the random effects failed at the stored optimum",
      if (nzchar(error)) paste0(": ", error), "."))
  }
  value
}

# Restores a random-effect runtime's inner start after a check-time evaluation
# (#232). RTMB starts each Laplace inner optimisation from the random part of
# `env$last.par.best`, which an evaluation moves to the inner optimum at the
# evaluated fixed effects. After the finiteness check at the start, that is the
# inner optimum for the starting values, and the next evaluation (often at a
# distant optimum) would start from it: whether it succeeds would depend on the
# runtime's evaluation history. Resetting to the configured start makes a fresh
# runtime's next evaluation the same as that of a newly constructed object.
# Fixed-effect runtimes are left alone.
#
# `start` (optional, the random-effect values) replaces the configured random
# effects as that start: opal_fit()'s retry of its final attach (#350) uses it,
# through the same slots, so that every `random.start` expression a caller gave
# to MakeADFun() (`last.par.best[random]`, `last.par1[random]`, `par[random]`,
# ...) starts from it.
.opal_runtime_reset_random <- function(object, start = NULL) {
  env <- object$env
  if (!length(env$random)) return(invisible(object))
  if (!is.null(start)) {
    stopifnot(is.numeric(start), length(start) == length(env$random),
              all(is.finite(start)))
    env$par[env$random] <- start
  }
  # The state TMB's MakeADFun() leaves at construction.
  env$last.par.best <- env$par
  env$last.par <- env$par
  if (exists("last.par1", envir = env, inherits = FALSE)) env$last.par1 <- env$par
  if (exists("last.par2", envir = env, inherits = FALSE)) env$last.par2 <- env$par
  if (exists("last.par.ok", envir = env, inherits = FALSE)) {
    assign("last.par.ok", NULL, envir = env)
  }
  env$value.best <- Inf
  invisible(object)
}

# The start check of an unfitted runtime (#267): the objective and gradient at
# the start must be finite. Returns the objective.
#
# With random effects each is a Laplace evaluation, and TMB's MakeADFun() code
# (which RTMB uses) catches every error of the inner optimisation (a Newton
# dropout, or an allocation failure while the random-effect Hessian is taped
# on first use) and returns NaN. The check therefore tapes that Hessian
# itself, so an error there is reported as such, and retries a failed attempt
# once from the configured random effects after a garbage collection (which
# frees the tapes of runtimes no longer referenced, memory R's own collector
# does not see; cached runtimes stay). A retry that succeeds says so in a
# message; a failure that remains is reported with each attempt's error.
# Fixed-effect runtimes are checked as before.
.opal_runtime_start_check <- function(object, x = NULL) {
  if (!length(object$env$random)) {
    value <- object$fn(object$par)
    gradient <- object$gr(object$par)
    if (!is.finite(value) || any(!is.finite(gradient))) {
      .opal_abort("start_not_finite", paste0(
        "Initial objective or gradient is not finite.",
        .opal_start_diagnosis(object, x, value, gradient)))
    }
    return(value)
  }
  first <- .opal_runtime_start_value(object)
  if (isTRUE(first$ok)) return(first$value)
  gc(verbose = FALSE)
  .opal_runtime_reset_random(object)
  retry <- .opal_runtime_start_value(object)
  effects <- paste(unique(names(object$env$par[object$env$random])), collapse = ", ")
  if (isTRUE(retry$ok)) {
    message("The start evaluation of the random effects (", effects, ") failed ",
            "once (", .opal_start_failure(first), ") and succeeded when retried.")
    return(retry$value)
  }
  same <- identical(first[c("stage", "error")], retry[c("stage", "error")])
  if (same && identical(retry$stage, "hessian")) {
    .opal_stop_hessian(object, effects, retry$error, " at the start")
  }
  reason <- if (same) {
    if (!identical(retry$stage, "inner") || nzchar(retry$error)) {
      paste0(" (", .opal_start_failure(retry, detail = TRUE), ")")
    }
  } else {
    paste0(" (first: ", .opal_start_failure(first), "; retry: ",
           .opal_start_failure(retry), ")")
  }
  # Other starting values help when the inner optimisation itself failed, not
  # when another error stopped the evaluation, nor when the BLAS library gives
  # wrong results (#274), which makes every inner optimisation fail.
  inner <- function(a) identical(a$stage, "inner") ||
    (identical(a$stage, "gradient") && !nzchar(a$error))
  inner_failed <- inner(first) && inner(retry)
  advice <- if (inner_failed) {
    # The check must not replace the start check's error with its own.
    faults <- .opal_blas_check()
    if (.opal_blas_found(faults)) {
      paste0("\n", .opal_blas_advice(faults, "the inner optimisation fail"))
    } else {
      paste0("\nStart from other values of the random effects or their ",
             "hyperparameters, e.g. the estimates of a fit with the random ",
             "effects fixed.")
    }
  }
  text <- paste0("Initial objective or gradient is not finite: the start evaluation of ",
                 "the random effects (", effects, ") failed, even when retried", reason, ".",
                 advice)
  # The class is for opal_read() of an object of the new engine, which names this cause.
  if (inner_failed && .opal_is_v7(x)) .opal_abort("inner_failed", text)
  stop(text, call. = FALSE)
}

# The report at a start that is not finite, for the diagnosis (#347). The report
# may itself fail there (the Dirichlet-multinomial stops on a NaN prediction):
# it is then evaluated on a runtime whose composition likelihoods that are
# Dirichlet or Dirichlet-multinomial (switch above 1) are multinomial; a
# disabled component (switch 0) stays disabled, and nothing is rebuilt when no
# switch changes. Returns the report (NULL when none can be evaluated), the
# runtime that gave it and a note for the first line.
.opal_start_report <- function(object, x = NULL) {
  evaluate <- function(runtime) {
    tryCatch(suppressWarnings(runtime$report(runtime$par)), error = function(e) NULL)
  }
  # The new engine's numeric pass has what its tape reports and more, and does not stop there.
  if (.opal_is_v7(x)) {
    return(list(report = .opal_informing(.opal_object_pass(.opal_obj_unfitted(x))),
                runtime = object, note = ""))
  }
  report <- evaluate(object)
  out <- list(report = report, runtime = object, note = "")
  if (is.list(report) || is.null(x)) return(out)
  alt <- x
  lf <- .opal_data_of(alt)$lf_switch
  wf <- .opal_data_of(alt)$wf_switch
  if (isTRUE(lf > 1L)) alt$data$lf_switch <- 1L
  if (isTRUE(wf > 1L)) alt$data$wf_switch <- 1L
  if (!isTRUE(lf > 1L) && !isTRUE(wf > 1L)) return(out)
  runtime <- tryCatch(.opal_obj_make_runtime(alt, check = FALSE), error = function(e) NULL)
  fallback <- if (is.null(runtime)) NULL else evaluate(runtime)
  if (is.list(fallback)) {
    out <- list(report = fallback, runtime = runtime,
                note = " (the composition likelihoods evaluated as multinomial)")
  }
  out
}

# The terms of the objective in a report, as the objective weighs them. The new engine has
# them by name. That of 0.2.0 has elements `lp_<term>`, whose weighted value is `lp_<term>_w`
# where there is one; the name given is the term's.
.opal_weighted_terms <- function(report) {
  if (!is.null(report$objective_terms)) return(as.list(report$objective_terms))
  terms <- grep("^lp_", names(report), value = TRUE)
  terms <- terms[!grepl("_w$", terms)]
  lapply(stats::setNames(nm = terms), function(n) {
    report[[if (paste0(n, "_w") %in% names(report)) paste0(n, "_w") else n]]
  })
}

# What a non-finite start of a fixed-effects runtime is made of (#347), as
# lines of text: the likelihood and penalty terms that are not finite (as the
# objective weighs them: a term with lambda 0 does not count), the first step
# whose fleets' catches together exceed the vulnerable biomass (their harvest
# rates sum above 1, close to what the engine's penalty tests), the elements of
# a gradient that is not finite when the objective is, and the B0 start with its
# origin. Evaluated only after the start check has failed; the B0 line needs no
# report. `value` and `gradient` are the start check's own.
.opal_start_findings <- function(object, x = NULL, value = NULL, gradient = NULL,
                                 evaluated = .opal_start_report(object, x)) {
  tables <- x$configuration$setup
  report <- evaluated$report
  # The calendar is derived from the stored settings (not kept, #342's memory gate).
  calendar <- if (inherits(x, "opal_obj")) .opal_plot_meta(x)$calendar else x$configuration$setup$calendar
  lines <- character()
  if (is.list(report)) {
    terms <- .opal_weighted_terms(report)
    bad <- names(terms)[vapply(terms, function(v) is.numeric(v) && any(!is.finite(v)), TRUE)]
    if (length(bad)) {
      count <- vapply(bad, function(n) {
        v <- terms[[n]]
        if (length(v) > 1L) sprintf("%s (%d of %d values)", n, sum(!is.finite(v)), length(v)) else n
      }, character(1))
      lines <- c(lines, sprintf("Not finite at the start: %s%s.", paste(count, collapse = ", "),
                                evaluated$note))
    }
    if (.opal_is_v7(x)) lines <- c(lines, .opal_start_harvest_v7(report, x[["engine_inputs"]]))
    hrate <- report$hrate_ysfa
    if (is.numeric(hrate) && length(dim(hrate)) == 4L) {
      # Per step, each fleet's largest harvest rate at age; their sum is close
      # to the engine's penalty quantity (the fleets' F), and exact where each
      # selectivity peaks at 1.
      per_fleet <- apply(hrate, 1:3, function(v) if (all(is.na(v))) NA_real_ else max(v))
      total <- apply(per_fleet, 1:2, sum)
      over <- which(!is.finite(total) | total > 1, arr.ind = TRUE)
      if (nrow(over)) {
        over <- over[order(over[, 1], over[, 2]), , drop = FALSE][1, ]
        rates <- per_fleet[over[1], over[2], ]
        fleet <- seq_along(rates)
        keep <- is.finite(rates) & rates > 0
        ord <- order(rates[keep], decreasing = TRUE)
        rates <- rates[keep][ord]
        fleet <- fleet[keep][ord]
        label <- if (!is.null(tables$fleets) && length(tables$fleets) >= max(fleet, 0L)) {
          sprintf("'%s'", tables$fleets[fleet])
        } else {
          sprintf("fleet %d", fleet)
        }
        n_season <- dim(hrate)[2]
        step <- (over[1] - 1L) * n_season + over[2]
        # Without a calendar (a 0.2.0 data list) the arrays' own year and season.
        when <- if (is.null(calendar) && n_season > 1L) {
          sprintf("year %d, season %d of %d", over[1], over[2], n_season)
        } else {
          .opal_step_label(step, calendar)
        }
        if (is.finite(total[over[1], over[2]])) {
          shown <- .opal_enumerate(sprintf("%s %s", label, vapply(signif(rates, 3), format, "")), max = 4L)
          lines <- c(lines, sprintf(
            "The catches first exceed the vulnerable biomass in %s: the fleets' harvest rates sum to %s (%s).",
            when, format(signif(total[over[1], over[2]], 3)), shown))
        } else {
          lines <- c(lines, sprintf("The harvest rates are not finite in %s.", when))
        }
      }
    }
  }
  if (!is.null(gradient) && isTRUE(is.finite(value)) && any(!is.finite(gradient))) {
    named <- table(names(object$par)[!is.finite(gradient)])
    lines <- c(lines, sprintf("The objective is finite but its gradient is not, for: %s.",
                              .opal_enumerate(sprintf("%s (%d)", names(named), as.integer(named)))))
  }
  b0 <- tryCatch(exp(unname(.opal_fit_or(x$fit$parameters, x$parameters)$log_B0[1])),
                 error = function(e) NA_real_)
  if (!is.finite(b0) && !is.nan(b0) && is.list(report) && is.numeric(report$B0) &&
      length(report$B0) == 1L) b0 <- report$B0
  # An infinite or NaN start is shown too: it is the cause.
  if (is.nan(b0) || !is.na(b0)) {
    origin <- tables$b0_origin
    # The origin belongs to the configuration's start: it is not printed when
    # the start has been changed since (opal_update(parameters = ), a profile).
    init <- tables$b0_init
    if (!is.finite(b0) || (!is.null(init) && !(is.finite(init) && abs(b0 - init) <= 1e-6 * abs(init)))) {
      origin <- NULL
    }
    # The origin is the parameters row's record, not a property of the value:
    # a direct edit of the table's `init` leaves it as it was.
    row <- function(text) sprintf(" (its parameters row has origin \"%s\": %s)", origin, text)
    what <- if (is.null(origin) || is.na(origin)) "" else switch(origin,
      data = row("the data-derived default unless the row was edited"),
      default = row("opal's default unless the row was edited"),
      preset = row("the preset's value, e.g. the 0.2.0 parameters of an import, unless the row was edited"),
      user = row("set with parameter_values(), priors() or init_from()"),
      sprintf(" (origin \"%s\")", origin))
    lines <- c(lines, sprintf("B0 starts at %s%s.", format(signif(b0, 6)), what))
  }
  lines
}

.opal_start_diagnosis <- function(object, x = NULL, value = NULL, gradient = NULL) {
  lines <- .opal_start_findings(object, x, value, gradient)
  if (!length(lines)) return("")
  paste0("\n", paste(lines, collapse = "\n"))
}

# The BLAS faults of this machine, for a failure path (#284): the result of
# .opal_blas_faulty(), or NA_character_ when the check itself failed (a failure
# path's own error must not be replaced by it, and a failed check is not a
# healthy BLAS library). Called only after a failure, never on success; each
# call takes ~0.3 s.
.opal_blas_check <- function() {
  tryCatch(.opal_blas_faulty(), error = function(e) NA_character_)
}

# TRUE when `faults` (from .opal_blas_check()) names at least one fault.
.opal_blas_found <- function(faults) length(faults) > 0L && !anyNA(faults)

# The sentence every failure path uses when the BLAS library is faulty (#274,
# #284): the faults, the BLAS library when R can name it, what they make
# fail, and the remedy. `what` completes "which makes ...".
.opal_blas_advice <- function(faults, what) {
  blas <- extSoftVersion()[["BLAS"]]
  paste0("The BLAS library gives wrong results on this machine (",
         paste(faults, collapse = ", "), if (nzchar(blas)) paste0("; ", blas),
         "), which makes ", what, ". With OpenBLAS, set the environment ",
         "variable OPENBLAS_CORETYPE (e.g. to Haswell) before starting R, or ",
         "use another BLAS library.")
}

# The advice to append to a failure path's message: "" when the BLAS library
# is healthy (or the check failed), else a line break and the advice.
.opal_blas_note <- function(what) {
  faults <- .opal_blas_check()
  if (.opal_blas_found(faults)) paste0("\n", .opal_blas_advice(faults, what)) else ""
}

# The BLAS and LAPACK operations that give wrong results, or character(0)
# (#274): a matrix product, a cross product and a Cholesky factorisation, each
# compared with a calculation that does not use BLAS. On some CPUs the
# kernels some OpenBLAS versions select fail these (on an Intel Xeon 6973P-C,
# those of Ubuntu 22.04's OpenBLAS 0.3.20 factorise positive definite matrices
# as indefinite), and TMB's inner Newton then fails at every start. The CI's
# .github/scripts/check-blas.R makes the same checks, with the same matrices
# and tolerances: change both together (a test compares them, #284). Takes well
# under a second, and runs only after a failure (the start check, a Hessian
# that is not positive definite or not invertible, a non-finite objective).
.opal_blas_faulty <- function() {
  # A non-finite result (NaN, NA) is a fault too, not an error of the check.
  bad <- function(error, tol) !isTRUE(error <= tol)
  faults <- character()
  for (n in c(40L, 120L)) {
    i <- seq_len(n * n)
    a <- matrix(sin(i * 0.7) + cos(i * 0.31), n)
    b <- matrix(cos(i * 0.53) - sin(i * 0.17), n)
    ab <- vapply(seq_len(n), function(j) colSums(t(a) * b[, j]), numeric(n))
    ss <- vapply(seq_len(n), function(j) colSums(a * a[, j]), numeric(n)) + diag(n)
    tol <- 1e-8 * max(abs(ss))
    out <- .opal_blas_results(a, b)
    if (bad(max(abs(out$ab - ab)), 1e-8 * max(abs(ab)))) {
      faults <- c(faults, paste0("matrix product (n = ", n, ")"))
    }
    if (bad(max(abs(out$s - ss)), tol)) {
      faults <- c(faults, paste0("cross product (n = ", n, ")"))
    }
    if (is.null(out$r) || bad(max(abs(crossprod(out$r) - ss)), tol)) {
      faults <- c(faults, paste0("Cholesky factorisation (n = ", n, ")"))
    }
  }
  faults
}

# The BLAS and LAPACK results .opal_blas_faulty() checks: a matrix product, a
# cross product plus the identity, and its Cholesky factor (NULL if chol()
# fails).
.opal_blas_results <- function(a, b) {
  s <- crossprod(a) + diag(ncol(a))
  list(ab = a %*% b, s = s, r = tryCatch(.opal_chol(s), error = function(e) NULL))
}

# Describes a failed start attempt; `detail = TRUE` gives only the inner
# optimiser's error.
.opal_start_failure <- function(attempt, detail = FALSE) {
  error <- attempt$error
  switch(attempt$stage,
    hessian = paste0("taping the Hessian failed: ", error),
    gradient = if (nzchar(error)) {
      paste0("the gradient evaluation failed: ", error)
    } else {
      "the inner optimisation of the gradient evaluation failed"
    },
    if (!nzchar(error)) {
      "the objective was not finite"
    } else if (detail) {
      error
    } else {
      paste0("the inner optimisation failed: ", error)
    })
}

# One attempt of the random-effect start check: list(ok, value, stage, error),
# with stage "hessian", "inner" (the objective) or "gradient".
.opal_runtime_start_value <- function(object) {
  failed <- function(stage, error) {
    list(ok = FALSE, value = NaN, stage = stage, error = error)
  }
  error <- tryCatch({
    .opal_runtime_tape_hessian(object)
    NULL
  }, error = function(e) trimws(conditionMessage(e)))
  if (!is.null(error)) return(failed("hessian", error))
  # TMB's try() records the error it catches with seterrmessage(); a marker
  # tells a new one from an older one.
  marker <- "opal start check: no inner error"
  try(stop(marker, call. = FALSE), silent = TRUE)
  value <- object$fn(object$par)
  if (!is.finite(value)) return(failed("inner", .opal_caught_error(marker)))
  try(stop(marker, call. = FALSE), silent = TRUE)
  if (!all(is.finite(object$gr(object$par)))) {
    # When the gradient's inner optimisation fails, TMB replaces its error
    # with a generic one, so the stage is all there is to report; any other
    # error (e.g. in the gradient's own tape or solve) is kept.
    error <- .opal_caught_error(marker)
    generic <- "inner newton optimization failed during gradient calculation"
    return(failed("gradient", if (grepl(generic, error, fixed = TRUE)) "" else error))
  }
  list(ok = TRUE, value = value, stage = NULL, error = NULL)
}

# The error for a random-effect Hessian that could not be taped (#267).
.opal_stop_hessian <- function(object, effects, error, where = "") {
  .opal_abort("hessian_taping", paste0(
    "Taping the Hessian of the random effects (", effects, ") failed", where,
    ", even when retried: ", error, "\nThis is usually a lack of ",
    "memory: free memory (e.g. start a new R session), use a machine with ",
    "more memory, or estimate fewer random effects.", .opal_save_memory_advice(object)))
}

# How to save most of the memory of the Hessian where that is off (#411), else "". The engine of
# 0.2.0 takes TMB's own setting, which opal does not change for it.
.opal_save_memory_advice <- function(object) {
  if (.opal_is_new_runtime(object)) {
    if (.opal_save_memory()) return("")
    return(paste("\nThe option opal.save_memory is FALSE. Set options(opal.save_memory = TRUE), which",
                 "saves most of the memory, and try again."))
  }
  if (TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress != 0) return("")
  paste0(
    "\nMost of the memory can be saved. Run this before the build, and again in each new R session:\n",
    "  TMB::config(tmbad.sparse_hessian_compress = 1, DLL = \"RTMB\")\n",
    "Or use the new engine, which saves it by default: opal_setup(cfg, engine = \"event_walk\"), with ",
    "`cfg` the configuration of the model (opal_from_legacy() makes it from a data list).",
    if (isFALSE(getOption("opal.save_memory"))) " Set options(opal.save_memory = TRUE) for it.")
}

# Tapes a random-effect runtime's Hessian without evaluating anything (a
# refit's runtime, #261), with the start check's handling of a failure: one
# retry after a garbage collection, a message if the retry succeeds, and the
# start check's error if it does not.
.opal_runtime_tape_hessian_checked <- function(object) {
  if (!length(object$env$random)) return(invisible(object))
  tape <- function() tryCatch({
    .opal_runtime_tape_hessian(object)
    NULL
  }, error = function(e) trimws(conditionMessage(e)))
  first <- tape()
  if (is.null(first)) return(invisible(object))
  gc(verbose = FALSE)
  retry <- tape()
  effects <- paste(unique(names(object$env$par[object$env$random])), collapse = ", ")
  if (is.null(retry)) {
    message("Taping the Hessian of the random effects (", effects, ") failed ",
            "once (", first, ") and succeeded when retried.")
    return(invisible(object))
  }
  .opal_stop_hessian(object, effects, retry)
}

# The error TMB's try() last caught, or "" if none since `marker` was set.
.opal_caught_error <- function(marker) {
  caught <- trimws(sub("(?s)^Error(?: in .*?)? : ", "", geterrmessage(), perl = TRUE))
  if (grepl(marker, caught, fixed = TRUE)) "" else sub("\\.$", "", caught)
}

# Tapes the sparse Hessian of the random effects, which RTMB otherwise builds
# lazily (a promise) inside the first inner optimisation. Once taped, a further
# call does nothing.
.opal_runtime_tape_hessian <- function(object) {
  # A retry after a failed taping warns "restarting interrupted promise
  # evaluation"; other warnings pass through.
  withCallingHandlers(invisible(object$env$spHess), warning = function(w) {
    if (grepl("restarting interrupted promise", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

#' Build or access an Opal runtime objective
#' @param x An `opal_obj`.
#' @param silent Silence RTMB construction messages.
#' @return `opal_build()` returns the updated object; `opal_rtmb()` returns a
#'   transient RTMB objective. Use `fresh = TRUE` for isolated mutable work.
#' @description
#' `opal_build()` resolves omitted parameters, maps, and bounds, then checks
#' that the initial objective and gradient are finite. It does not optimise.
#' `opal_fit()` and `opal_mcmc()` call it automatically.
#' @details
#' Call `opal_build()` before requesting the runtime of an unresolved object.
#' Use `opal_rtmb(assessment, fresh = TRUE)` for external optimisation,
#' simulation, profiling, or other work that mutates RTMB state. The runtime is
#' transient; save the assessment with [opal_save()], not the RTMB object.
#' `opal_build()` checks an object's start once per session.
#'
#' A stored, unbuilt object whose data have no length grid gets it when it is
#' built, or is an error of class `opal_data_length_grid`, as in [opal_obj()].
#'
#' `opal_build()` also rejects observed catch that is NA, NaN or infinite (a
#' stored object from an earlier version can hold `-Inf`) with an error of class
#' `opal_data_catch_invalid`. `-Inf` makes the fleet's total catch `-Inf`, so its
#' compositions would be predicted as if the fleet had no catch, although its
#' other cells still remove their catch. Correct the cells with
#' `opal_update(x, data = )`.
#' So do the functions that build: [opal_fit()], [opal_mcmc()], [opal_jitter()],
#' [opal_multistart()], [opal_grid()], [opal_profile()], [opal_project()] and
#' `opal_read(rebuild = TRUE)`. Reading, [opal_diagnose()], [opal_check()],
#' [opal_report()], [opal_rtmb()], `summary()`, the `plot_*()` functions,
#' [project_selectivity()] (it uses selectivity only) and
#' `opal_update(priors = , lambdas = )` do not check it, so the stored object
#' can still be inspected. A supplied `bounds` whose length is not the number of
#' estimated parameters, or whose names (`lower` or `upper`) are in another
#' order, is an error of class `opal_bounds_layout`, raised when the object is
#' built.
#' @seealso [opal_clear_cache()] for the cache of runtimes.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
#' runtime <- opal_rtmb(assessment, fresh = TRUE)
#' runtime$fn(runtime$par)
#' @export
opal_build <- function(x, silent = TRUE) .opal_build(x, silent)

# `catch = FALSE` lets a stored -Inf catch through (the plots show a stored
# object and are inspection, like opal_report()); NA, NaN and +Inf can never
# be evaluated and are still refused (#338). `check_bounds = FALSE`: the
# configured parameters may lie outside the bounds, for a refit that starts
# elsewhere.
.opal_build <- function(x, silent = TRUE, catch = TRUE, check_bounds = TRUE) {
  validate_opal_obj(x)
  .opal_obj_flag(silent, "silent")
  # An invalid cache option errors here, before any fit's optimisation.
  .opal_cache_limit()
  # A stored object can hold -Inf catch (an earlier version built it): every
  # path that evaluates the model with the stored data rejects it (#338).
  # opal_setup() has checked the catch of a v7 object.
  if (!.opal_is_v7(x)) {
    .opal_validate_catch_observations(.opal_data_of(x), "object", minus_inf = catch)
  }
  if (!is.null(x$build)) {
    # An object checked in this session (an unfitted start, or a fit attached
    # or verified) is not checked again, even if its runtime has left the
    # cache (#270); otherwise rebuild, check and cache.
    if (!.opal_cache_checked(.opal_obj_runtime_id(x))) opal_rtmb(x)
    return(x)
  }
  # opal_setup() leaves nothing open.
  if (.opal_is_v7(x)) {
    object <- .opal_obj_make_runtime(x, silent)
    # An error if the bounds are not those of the tape's elements, in its order.
    x$bounds <- .opal_normalize_bounds(x$bounds, object$par)
    return(.opal_build_finish(x, object, check_bounds))
  }
  # A stored, unbuilt object (#357).
  x$data <- .opal_require_len_mid(.opal_fill_length_grid(.opal_data_of(x)), x$parameters)
  resized <- FALSE
  if (is.null(x$parameters)) {
    if (is.null(x$configuration$model)) {
      stop("Supply parameters or an explicit bundled `model` configuration.", call. = FALSE)
    }
    defaults <- get_parameters(data = .opal_data_of(x), model = x$configuration$model)
    x$parameters <- .opal_size_default_index_q(.opal_data_of(x), defaults)
    resized <- length(x$parameters$log_cpue_q) != length(defaults$log_cpue_q)
    x$configuration$origins$parameters <- "default"
  }
  # A supplied map for the default `log_cpue_q` of the old length: say so
  # (the default map is sized with the parameters, #338).
  if (resized && !is.null(x$map) && !is.null(x$map$log_cpue_q) &&
      length(x$map$log_cpue_q) != length(x$parameters$log_cpue_q)) {
    .opal_abort("obj_index_q_length", sprintf(
      "`map$log_cpue_q` has length %d, but the default `parameters$log_cpue_q` was sized to the model's %d %s (`data$n_index`, or the largest CPUE index); give a `map` with one entry per index, leave `map` out, or supply your own `parameters`.",
      length(x$map$log_cpue_q), length(x$parameters$log_cpue_q),
      if (length(x$parameters$log_cpue_q) == 1L) "index" else "indices"))
  }
  # The bundled WCPO bigeye model (`model = "baseline"`) is its SC22
  # configuration: a map or bounds that are not supplied are the bundled ones
  # (21 selectivity slots estimated; SC22 bounds), whatever the origin of the
  # parameters, as long as they have the bundled layout. Each is decided
  # separately, and anything supplied wins.
  baseline_model <- .opal_baseline_model_p(x$configuration$model, x$parameters)
  supplied <- c(map = !is.null(x$map), bounds = !is.null(x$bounds))
  if (is.null(x$map)) {
    x$map <- if (baseline_model) .load_bundled_object("opal_baseline_map") else
      get_map(x$parameters)
    x$configuration$origins$map <- "default"
  }
  bundled_baseline <- baseline_model && .opal_is_baseline_map(x$map, x$parameters)
  .opal_obj_parameters(x$parameters, x$map, x$random)
  .opal_obj_phases(x$phases, x$parameters, x$map, .opal_phase_random(x))
  object <- .opal_obj_make_runtime(x, silent)
  if (is.null(x$bounds)) {
    x$bounds <- if (bundled_baseline) {
      # A random-effect parameter block is not in object$par: keep the bundled
      # bounds of the blocks that are.
      .opal_bundled_baseline_bounds(names(object$par))
    } else get_bounds(object, x$parameters)
    x$configuration$origins$bounds <- "default"
  }
  x$bounds <- .opal_normalize_bounds(x$bounds, object$par)
  if (!baseline_model && !all(supplied) && !is.null(x$configuration$model) &&
      identical(.opal_stored_model(x$configuration$model), "opal_baseline")) {
    given <- c("random", "phases", "control", "makeadfun_args", "metadata")[c(
      length(x$random) > 0L, !is.null(x$phases), !is.null(x$control),
      length(x$makeadfun_args) > 0L, length(x$provenance$metadata) > 0L)]
    .opal_message_bundled_unused(x$parameters, x$map, supplied,
                                 identical(x$configuration$origins$parameters, "default"), given)
  }
  .opal_build_finish(x, object, check_bounds)
}

# Records the build of `x`, whose runtime is `object` and whose bounds are resolved, and keeps
# the runtime for the session.
.opal_build_finish <- function(x, object, check_bounds) {
  if (check_bounds && any(object$par < x$bounds$lower | object$par > x$bounds$upper)) {
    stop("Initial parameters are outside the bounds.", call. = FALSE)
  }
  # The start was evaluated (and a random-effect runtime's inner start reset)
  # when the runtime was made; evaluating it again would cost an inner solve.
  x$build <- list(active_names = .opal_expand_parameter_names(names(object$par)),
                  objective = .opal_fit_or(attr(object, "opal_start_objective"),
                                           as.numeric(object$fn(object$par))))
  attr(object, "opal_start_objective") <- NULL
  x <- .opal_obj_seal(x)
  .opal_cache_record_checked(.opal_obj_runtime_id(x))
  .opal_cache_put(.opal_obj_cache, .opal_obj_runtime_id(x), object)
  x
}

# The engine's index count (get_cpue_like(), R/lambdas.R): `n_index` (1 when
# absent), or the largest CPUE index when that is higher. A `n_index` that is
# not a single finite number is left to get_lambdas(), which rejects it: NA.
.opal_index_count <- function(data) {
  n <- data$n_index
  if (!is.null(n) && !(is.numeric(n) && length(n) == 1L && is.finite(n))) return(NA_integer_)
  index <- if (is.data.frame(data$cpue_data) && "index" %in% names(data$cpue_data)) {
    data$cpue_data$index
  } else numeric()
  index <- index[is.finite(index) & index == floor(index) & index >= 1L]
  as.integer(max(c(n, index, 1L)))
}

# `parameters$log_cpue_q` has one value per index (a single value is recycled
# by the likelihood): any other length would end in "Initial objective or
# gradient is not finite", or in values the model never uses (#338). The
# count is the engine's, so a list whose `n_index` is advisory and lower still
# builds.
.opal_validate_index_q_length <- function(data, parameters) {
  q <- parameters$log_cpue_q
  if (is.null(q)) return(invisible(NULL))
  count <- .opal_index_count(data)
  if (is.na(count) || length(q) %in% c(1L, count)) return(invisible(NULL))
  n <- data$n_index
  index <- if (is.data.frame(data$cpue_data) && "index" %in% names(data$cpue_data)) {
    data$cpue_data$index
  } else numeric()
  index <- index[is.finite(index) & index == floor(index) & index >= 1L]
  highest <- if (length(index)) as.integer(max(index)) else NA_integer_
  detail <- if (!is.na(highest) && !is.null(n) && highest > n) {
    sprintf("the model has %d %s (`data$n_index` is %s, and the CPUE data go up to index %d)",
            count, if (count == 1L) "index" else "indices",
            if (is.null(n)) "not set" else n, highest)
  } else if (is.null(n)) {
    sprintf("the model has %d %s (`data$n_index` is not set)", count,
            if (count == 1L) "index" else "indices")
  } else sprintf("`data$n_index` is %d", count)
  .opal_abort("obj_index_q_length", sprintf(
    "`parameters$log_cpue_q` has length %d but %s; give one value per index (or a single value for all).",
    length(q), detail))
}

# Default parameters (resolved at build from a bundled model or the data) are
# sized to the data: `log_cpue_q` to the engine's index count, recycling its
# first value, so an index count that changed leaves no unused values (#338).
.opal_size_default_index_q <- function(data, parameters) {
  q <- parameters$log_cpue_q
  count <- .opal_index_count(data)
  if (is.null(q) || !length(q) || is.na(count) || length(q) == count) return(parameters)
  parameters$log_cpue_q <- rep(q[[1L]], count)
  parameters
}

#' @rdname opal_build
#' @param fresh Build an isolated objective instead of accessing the cache
#'   (which keeps a bounded number of runtimes; see [opal_clear_cache()]).
#' @section Simulation:
#' `opal_rtmb(x)$simulate()` simulates the observations. Recruitment and
#' initial deviations that are random effects are drawn first, from a normal
#' distribution with mean 0 and SD `sigma_r`, and the observations use the
#' drawn values; deviations fixed by the map keep their values. Fixed-effect
#' deviations are not drawn. The same holds for [rebuild_opal_object()].
#' Catchability that the model averages over because of the setting
#' `average_catchability` (see [opal_config()]) keeps its value, with or without a
#' prior.
#'
#' The bias adjustment is the model's: with `bias_adj_y` or `init_bias_adj_a`
#' at `b` below 1 (an absent `init_bias_adj_a` is 0), mean recruitment in the
#' simulations is above the stock-recruitment curve, and the mean initial
#' numbers are above their equilibrium, by a factor
#' `exp((1 - b) * sigma_r^2 / 2)`: 1.20 for `b` = 0 and `sigma_r` = 0.6.
#'
#' Limits:
#' * Multinomial composition samples are drawn with their size cut to a whole
#'   number: a sample of 34.9 gives 34 fish, and one below 1 is empty. The
#'   likelihood uses the size as it is, so simulated samples carry less
#'   information than the data: in total 0.4% fewer fish for the lengths of
#'   [opaka_quickstart_inputs()], 5.1% for those of `io_yft_data`, and 44% for
#'   the lengths and the weights of `opal_baseline_data`, most of whose samples
#'   are below 1. The Dirichlet and the Dirichlet-multinomial are not affected.
#' * Lambdas are not applied. With `lambdas$rec` other than 1 the objective
#'   implies an SD of `sigma_r / sqrt(lambda)` for `rdev_y`, but the draws use
#'   `sigma_r`: at a lambda of 0.25, half the implied SD. The same goes for
#'   `lambdas$init_rec` and `init_rdev_a`, and the observations are drawn from
#'   their likelihoods without the `cpue`, `lf` and `wf` lambdas. Penalties
#'   (`lp_penalty`) do not affect the draws either.
#' * A prior in `data$priors` on a random deviation block makes `simulate()`
#'   fail. The new engine draws from both densities together where the prior is
#'   normal, and other random effects from their normal or lognormal prior.
#' * Random deviations that share a map level are drawn separately, not as one
#'   value.
#' * A model built directly with `RTMB::MakeADFun()` does not know which
#'   deviations the map fixes, so its `simulate()` redraws those too.
#' @export
opal_rtmb <- function(x, fresh = FALSE) {
  validate_opal_obj(x)
  .opal_obj_flag(fresh, "fresh")
  .opal_obj_compatible(x)
  id <- .opal_obj_runtime_id(x)
  if (!fresh) {
    cached <- .opal_cache_get(.opal_obj_cache, id)
    if (!is.null(cached)) return(cached)
  }
  # An unfitted random-effect object whose start was checked in this session
  # is rebuilt without checking it again (#270): its runtime may have left the
  # cache. The runtime is a newly constructed one either way (#232).
  unfitted <- is.null(x$fit$opt)
  recheck <- !(unfitted && .opal_obj_has_random(x) && .opal_cache_checked(id))
  object <- .opal_obj_make_runtime(x, check = recheck)
  attr(object, "opal_start_objective") <- NULL
  # Checked: an unfitted start (#267), or a stored fit rebuilt and compared.
  if (recheck) .opal_cache_record_checked(id)
  if (!fresh) .opal_cache_put(.opal_obj_cache, id, object)
  object
}

# Whether `x` has random effects that are estimated: a random block whose map
# fixes every element gives a fixed-effect runtime (TMB drops it from
# `random`), which keeps the fixed-effect start check.
.opal_obj_has_random <- function(x) .opal_any_random(x$random, x$map)

# Whether `map` leaves an element of the blocks `random` to be estimated.
.opal_any_random <- function(random, map) {
  any(vapply(random, function(name) is.null(map[[name]]) || any(!is.na(map[[name]])), logical(1)))
}

#' Report a configured or fitted Opal model
#' @param x An `opal_obj`.
#' @return The named model report at the stored parameters.
#' @description
#' Rebuilds an isolated RTMB objective when needed and evaluates the report at
#' the stored fitted point, or the configured point if the object is unfitted.
#' This returns point predictions, not posterior summaries.
#' @details
#' For an object of the new engine (`opal_setup(engine = "event_walk")`) the
#' report has other names, which can still change while that engine is in
#' development:
#'
#' * `objective_terms`: the terms of the objective, times their weights, by name.
#' * `spawning_output` and `spawning_output_unfished`: at the start of each step
#'   and at the end of the last one.
#' * `numbers` and `numbers_unfished`: numbers at the start of each step and at
#'   the end of the last one, an array by `step`, `age` and `partition`.
#'   `partitions` is a table of the partitions, with their sex, area and morph;
#'   a model that is not split has one, `"all"`.
#' * `harvest_rate` (after the cap), `catch` and `catch_not_taken`: one value for
#'   each row of the table `removals`, a fleet's catch in a step, in the unit of
#'   the catch data. `in_weight` says whether that is weight.
#' * `cap` and `largest_harvest_rate`: one value for each row of the table
#'   `removal_events`. The first is the factor on the harvest rates that keeps
#'   the catch below the fish there are (1: nothing is cut), the second the
#'   largest harvest rate at age of all fleets together that the catch asks for,
#'   before that factor.
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' head(opal_report(assessment)$spawning_biomass_y)
#' @export
opal_report <- function(x) {
  if (.opal_is_v7(x)) return(.opal_report_v7(x))
  object <- opal_rtmb(x, fresh = TRUE)
  object$report(object$env$last.par.best)
}

# The gradient that failed the current fit check, its limit and, where only the gradient failed and
# Newton steps have not been tried, the call that lowers it; NULL when it did not fail.
.opal_gradient_failed_text <- function(x) {
  failed <- .opal_check_failed_on(x)
  record <- x$validation$fit
  limit <- format(record$settings$gradient_tolerance)
  if (!paste("gradient above", limit) %in% failed) return(NULL)
  largest <- record$metrics$max_gradient_kkt
  if (!is.finite(largest)) return(" The gradient is not finite.")
  newton <- x$fit$diagnostics$optimisation$newton
  tried <- !is.null(newton)
  paste0(" The largest gradient is ",
         .opal_format_apart(largest, record$settings$gradient_tolerance, 2L), ", above ", limit, ".",
         if (.opal_at_limit(x$fit$opt)) {
           paste(" The optimiser stopped at its limit of iterations or evaluations. Go on with",
                 "x <- opal_fit(x), with `x` this fit, or allow more with control = list(iter.max = ,",
                 "eval.max = ).")
         },
         if (tried && !.opal_obj_has_random(x)) {
           sprintf(" Newton steps were tried (%d taken; %s).", newton$steps,
                   .opal_newton_stop_reason(newton$stopped))
         },
         if (length(failed) == 1L && !tried && !.opal_obj_has_random(x)) {
           " Try x <- opal_fit(x, newton_steps = 5), with `x` this fit."
         })
}

# Why the current fit check did not pass, from what it stored (#388); nothing is
# computed here.
.opal_check_failed_on <- function(object) {
  record <- object$validation$fit
  if (is.null(record) || !.opal_validation_current(object, "fit") || isTRUE(record$passes)) {
    return(character())
  }
  m <- record$metrics
  tolerance <- record$settings$gradient_tolerance
  large <- !is.null(m$max_gradient_kkt) &&
    !(is.finite(m$max_gradient) && is.finite(m$max_gradient_kkt) &&
        m$max_gradient_kkt <= tolerance)
  as.character(c(
    if (!is.null(record$error)) "the check ended in an error",
    if (!is.null(m$convergence) && !identical(as.integer(m$convergence), 0L)) {
      "the optimiser did not report convergence"
    },
    if (large) paste("gradient above", format(tolerance)),
    if (isFALSE(m$positive_hessian)) "Hessian not positive definite",
    if (isFALSE(m$inside_bounds)) "parameters outside their bounds",
    if (isFALSE(m$valid_population)) "population not valid",
    if (isFALSE(m$biology$passes)) "biology or catch checks"))
}

# The number of estimated fixed effects. Before the build that of the map; NA when that is not there.
.opal_n_estimated <- function(x) {
  if (!is.null(x$build)) return(length(x$build$active_names))
  if (is.null(x$parameters) || is.null(x$map)) return(NA_integer_)
  length(.opal_draw_layout(x)$par)
}

# The largest gradient that the current fit check found, without that of parameters at a bound; NULL
# without such a check.
.opal_summary_gradient <- function(x) {
  if (is.null(x$validation$fit) || !.opal_validation_current(x, "fit")) return(NULL)
  x$validation$fit$metrics$max_gradient_kkt
}

# The Newton steps of a fit of the new engine, which opal took by itself or the user asked for, or NULL.
.opal_summary_newton <- function(x) {
  newton <- x$fit$diagnostics$optimisation$newton
  if (!is.list(newton) || is.null(newton$automatic)) return(NULL)
  list(steps = newton$steps, by = if (newton$automatic) "opal" else "user", before = newton$max_gradient_kkt_before,
       after = newton$max_gradient_kkt_after, stopped = .opal_newton_stop_reason(newton$stopped))
}

#' Summarise a staged Opal assessment
#' @param x,object An `opal_obj` or its summary.
#' @param ... Unused arguments.
#' @return `summary()` returns a compact list (stage, scientific version,
#'   number of parameters, objective, `checks`, `mcmc`, `at_bounds`,
#'   `at_bounds_labelled`, `off_grid`, `failed_on`, `max_gradient`, `newton`, `attempts`,
#'   `metadata` and `phases`; for the new engine also `forms`, a table of the form of
#'   each curve). `newton` has the Newton steps of a fit of the new
#'   engine, who asked for them (`by`, `"opal"` or `"user"`) and the largest gradient
#'   before and after; `NULL` without any. The number of parameters is that of the
#'   estimated fixed effects; it is `NA` only for an object whose parameters or map
#'   [opal_build()] has yet to make. `max_gradient` is the largest gradient that a
#'   current fit check found, without the parameters at a bound.
#'   `failed_on` names every reason a failed, current fit check has stored (an
#'   error, the optimiser, the gradient, the Hessian, bounds, the population,
#'   biology and catch; empty otherwise), which `print()` shows on a line of its
#'   own; it shows the parameters at bounds beside the check's result.
#'   `at_bounds` is
#'   a character vector with the names of the parameters the current fit check
#'   found at a bound (empty when none, or when the check is missing or stale).
#'   For an object made from a configuration (`opal_obj(opal_setup(cfg))`),
#'   `at_bounds_labelled` names each parameter at its bound by its label (as in
#'   [opal_estimates()]) with its value in table units (`fleet_3:peak 195.3 cm
#'   (par_sel[3])`, `B0 8444 t (log_B0)`); `at_bounds` keeps the engine names.
#'   `off_grid` has the estimated locations of selectivity curves (such as `l50` or `peak`) that lie
#'   outside the bins or ages of the model: there the curve is flat, rising or falling over all fish, and the
#'   data say little about the location.
#'   Of a sampled model with a current check of its draws, `mcmc$diagnostics` has
#'   the smallest effective sample size and the largest R-hat, each with its
#'   parameter or quantity, the divergences, the iterations at the largest tree
#'   depth and the limits of the check, and `print()` shows them (see
#'   [opal_check()]).
#'   Of a point of a profile (see [opal_profile()]) `held` says what it holds.
#'   Print methods return invisibly.
#' @export
summary.opal_obj <- function(object, ...) {
  validate_opal_obj(object)
  checks <- lapply(c("fit", "mcmc"), function(scope) {
    record <- object$validation[[scope]]
    if (is.null(record)) return("not run")
    if (!.opal_validation_current(object, scope)) return("stale")
    if (isTRUE(record$passes)) "passed" else "failed"
  })
  # Parameters the current fit check found at a bound (#288); printed with the
  # check's result, which stays "passed"/"failed" for programs (opal_grid()).
  fit_record <- object$validation$fit
  at_bounds <- if (!is.null(fit_record) && .opal_validation_current(object, "fit") &&
                   is.data.frame(fit_record$metrics$at_bounds)) {
    fit_record$metrics$at_bounds$parameter
  } else character()
  structure(c(list(stage = .opal_obj_stage(object), engine = .opal_engine_of(object),
    scientific_version = object$model$scientific_version,
    parameters = .opal_n_estimated(object),
    objective = object$fit$opt$objective, checks = stats::setNames(checks, c("fit", "mcmc")),
    mcmc = if (is.null(object$mcmc)) NULL else list(chains = object$mcmc$chains,
      retained = object$mcmc$iter,
      predates_fit = !identical(object$mcmc$fit_id, object$identity$fit),
      diagnostics = .opal_mcmc_summary(object)),
    at_bounds = at_bounds, at_bounds_labelled = .opal_sel_label_bounds(object, at_bounds),
    off_grid = .opal_sel_off_grid(object),
    # What the current fit check stored (#388); nothing is computed here.
    failed_on = .opal_check_failed_on(object), max_gradient = .opal_summary_gradient(object),
    newton = .opal_summary_newton(object),
    attempts = length(object$mcmc_history), metadata = object$provenance$metadata,
    phases = .opal_phases_summary(object)),
    if (.opal_is_v7(object)) list(forms = .opal_curve_forms(object)),
    # Of a point of a profile only.
    if (!is.null(object[["pinned"]])) list(held = .opal_held_text(object))),
    class = c("summary.opal_obj", "list"))
}

#' @rdname summary.opal_obj
#' @export
print.summary.opal_obj <- function(x, ...) {
  cat("<opal_obj> ", x$stage, "\n", sep = "")
  # A summary stored by an earlier version has no `engine`.
  if (!is.null(x$engine)) {
    cat("Engine: ", x$engine, " (", x$scientific_version, ")\n", sep = "")
  }
  if (NROW(x$forms)) cat("Forms:", .opal_forms_text(x$forms), "\n")
  cat("Active parameters:", if (is.na(x$parameters)) "not known before opal_build()" else
    x$parameters, "\n")
  if (!is.null(x$objective)) cat("Objective:", format(x$objective), "\n")
  if (length(x$max_gradient) && is.finite(x$max_gradient)) {
    cat("Largest gradient:", format(signif(x$max_gradient, 2)), "\n")
  }
  if (!is.null(x$newton)) {
    asked <- x$newton$by == "user"
    cat("Newton steps: ", x$newton$steps, if (x$newton$steps) {
      if (asked) ", as asked; " else ", taken by opal; "
    } else {
      paste0(if (asked) ", as asked (" else " (opal tried: ", x$newton$stopped, "); ")
    }, "largest gradient ",
      format(signif(x$newton$before, 2)), " before, ", format(signif(x$newton$after, 2)),
      " after\n", sep = "")
  }
  if (!is.null(x$held)) cat("Held by a profile:", x$held, "\n")
  fit <- x$checks$fit
  if (length(x$at_bounds)) {
    fit <- paste0(fit, " (at bounds: ", .opal_at_bounds_names(data.frame(
      parameter = x$at_bounds_labelled %||% x$at_bounds)), ")")
  }
  cat("Fit check:", fit, " | MCMC check:", x$checks$mcmc, "\n")
  if (length(x$off_grid)) {
    cat("Selectivity off the grid:", .opal_enumerate(x$off_grid), "\n")
  }
  if (length(x$failed_on)) cat("Failed on:", paste(x$failed_on, collapse = "; "), "\n")
  .opal_phases_print(x$phases)
  if (!is.null(x$mcmc)) {
    cat("MCMC: ", .opal_number_of(x$mcmc$chains, "chain"), "; ",
        .opal_number_of(x$mcmc$retained, "retained iteration"), "\n", sep = "")
    .opal_mcmc_summary_print(x$mcmc$diagnostics)
    if (x$mcmc$predates_fit) cat("MCMC predates the current optimisation.\n")
  }
  invisible(x)
}

#' @rdname summary.opal_obj
#' @export
print.opal_obj <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}
