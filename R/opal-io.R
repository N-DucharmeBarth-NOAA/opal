#' Convert a legacy Opal fit to the staged object workflow
#'
#' Verifies the saved fitted objective without optimising or sampling. Existing
#' diagnostics, posterior draws, derived outputs, and provenance are preserved.
#' @param x A legacy `opal_fit` or an `opal_obj`.
#' @param integrity Legacy runtime verification mode; portable permits verified cross-R reads.
#' @return An `opal_obj`.
#' @family assessment workflow
#' @examples
#' legacy <- read_opal_fit(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"), integrity = "portable")
#' assessment <- opal_from_fit(legacy)
#' summary(assessment)
#' @export
opal_from_fit <- function(x, integrity = c("portable", "exact")) {
  .opal_gate("opal_from_fit", list(x))
  if (inherits(x, "opal_obj")) {
    validate_opal_obj(x, results = TRUE)
    return(x)
  }
  .opal_from_fit(x, match.arg(integrity), read = FALSE)
}

# `read`: the fit was just read from a file by opal_read() (the recovery
# advice names the file), else it is in memory (#338).
.opal_dup_state <- new.env()

.opal_from_fit <- function(x, integrity, read) {
  # A legacy fit holding duplicate abbreviations converts as before (the
  # advice is a warning); opal_obj() refuses new ones (#338).
  previous <- .opal_dup_state$skip
  .opal_dup_state$skip <- TRUE
  on.exit(.opal_dup_state$skip <- previous, add = TRUE)
  # An unsupported makeadfun_args is explained before conversion fails
  # without the advice: for a fit given to opal_from_fit() and opal_save()
  # as for one read from a file (#328, #338).
  if (inherits(x, "opal_fit")) .opal_read_check_args(x, if (read) "readRDS(file)" else "x", read = read)
  validate_opal_fit(x)
  # opal_obj() below would refuse the data without a way out for a fit,
  # which opal_update() does not take (#338).
  .opal_validate_catch_observations(.opal_data_of(x), if (read) "fit_file" else "fit")
  # Legacy objectives are rebuilt without resolving prior_mapped_only, but the
  # staged workflow resolves it, so the saved objective could not be verified.
  if (.opal_prior_mapped_only_changes(.opal_data_of(x), x$map, x$parameters)) {
    # Editing x$data in memory changes the payload behind the fit's runtime
    # identity, so the advised edit is saved (refreshing it) and read back.
    stop("This legacy fit sets `lambdas$prior_mapped_only` with priors on mapped ",
         "elements, which legacy fits do not resolve. Refit it with opal_obj() ",
         "and opal_fit(), or keep the legacy objective: set ",
         "`x$data$lambdas$prior_mapped_only <- FALSE`, save the fit with ",
         "save_opal_fit() (to a new path, or with overwrite = TRUE) to refresh its runtime identity, and read it with ",
         "opal_read().", call. = FALSE)
  }
  runtime <- opal_fit_object(x, fresh = TRUE, integrity = integrity)
  out <- opal_obj(.opal_data_of(x), x$parameters, x$map, x$random, x$bounds,
                   x$control, makeadfun_args = x$makeadfun_args,
                   metadata = x$provenance$metadata)
  out$model <- x$model
  out$build <- list(active_names = .opal_expand_parameter_names(names(runtime$par)),
                    objective = as.numeric(runtime$fn(runtime$par)))
  out$bounds <- .opal_normalize_bounds(
    .opal_fit_or(x$bounds, get_bounds(runtime, x$parameters)), runtime$par)
  out$fit <- x$fit
  out$fit$parameters <- x$parameters
  out$fit$last_par_best <- runtime$env$last.par.best
  out$provenance <- x$provenance
  out$provenance$migrated_from <- list(class = "opal_fit", schema_version = x$schema_version)
  out <- .opal_obj_seal(out)
  if (!is.null(x$mcmc)) out <- opal_attach_mcmc(out, x$mcmc, x$mcmc$settings, check = FALSE)
  out$derived <- x$derived
  out <- .opal_obj_seal(out)
  .opal_cache_put(.opal_obj_cache, .opal_obj_runtime_id(out), runtime)
  # The runtime was rebuilt and verified against the fit: opal_build() of the
  # converted object need not rebuild it (#270).
  .opal_cache_record_checked(.opal_obj_runtime_id(out))
  out
}

#' Save and read staged Opal objects
#'
#' Every stage is portable. Saved objects contain a checksum of the complete
#' payload; their transient RTMB objective is never serialised. Reads verify
#' the checksum and scientific contract. Legacy fits are converted with
#' objective verification. No read operation optimises or samples.
#' @param x An `opal_obj` or legacy `opal_fit` to save.
#' @param file RDS path.
#' @param compress RDS compression.
#' @param overwrite Allow replacement of an existing file.
#' @param rebuild Rebuild a configured object's runtime after reading.
#' @param strict Reject incompatible scientific contracts. FALSE permits
#'   inspection only; runtime access still rejects an incompatible model.
#' @param integrity Verification mode for legacy files: `"portable"` checks
#'   the rebuilt objective across R versions; `"exact"` also requires the
#'   original runtime checksum. New-format files always verify their payload
#'   checksum, independently of this legacy option.
#' @return Save returns the path invisibly; read returns an `opal_obj`.
#' @name opal_io
#' @details
#' Assign the return value of `opal_read()` to resume work in another session.
#' Use `rebuild = TRUE` to verify runtime reconstruction immediately; it
#' rejects observed catch that is NA, NaN or infinite with an error of class
#' `opal_data_catch_invalid` (see [opal_build()]), which a plain read does not.
#' A legacy `opal_fit` with such catch cannot be read or converted, and its
#' estimates belong to the invalid catch, so they are not kept: set the cells
#' in `x$data$catch_obs_ysf`, rebuild the model unfitted with
#' `opal_obj(x$data, x$parameters, x$map, random = x$random, bounds = x$bounds,
#' control = x$control, makeadfun_args = x$makeadfun_args,
#' metadata = x$provenance$metadata)` and fit it again with [opal_fit()]
#' (`x` is the fit; for a file, `readRDS(file)`). Existing
#' files are protected by default; set `overwrite = TRUE` deliberately when
#' saving an updated assessment to the same path.
#'
#' For an object of the new engine with random effects, `rebuild = TRUE` can
#' fail because their inner optimisation fails: that is an error of class
#' `opal_read_inner_failed`, and a plain read still returns the stored object.
#' When the object was made by another version of opal, and this version would
#' make other inputs of its configuration, `rebuild = TRUE` is an error of class
#' `opal_engine_inputs_changed`, which says how to make a new object from the
#' stored configuration. When the inputs are the same, a warning says that the
#' code of the engine has changed.
#' @seealso [opal_clear_cache()] for the cache of rebuilt runtimes.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' path <- tempfile(fileext = ".rds")
#' opal_save(assessment, path)
#' restored <- opal_read(path, rebuild = TRUE)
#' summary(restored)
#' unlink(path)
#' @export
opal_save <- function(x, file, compress = "gzip", overwrite = FALSE) {
  .opal_obj_flag(overwrite, "overwrite")
  if (!.opal_is_v7(x)) x <- opal_from_fit(x)
  x <- .opal_obj_migrate(x, payloads = TRUE)
  validate_opal_obj(x, results = TRUE)
  envelope <- list(format = "opal_obj", version = 1L, object = x,
                    checksum = .opal_obj_hash(x))
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) stop("Supply one file path.")
  file <- path.expand(file)
  if (dir.exists(file)) stop("The output path is a directory.", call. = FALSE)
  if (!dir.exists(dirname(file))) stop("Output directory does not exist.", call. = FALSE)
  if (file.exists(file) && !overwrite) stop("File already exists; use overwrite = TRUE.", call. = FALSE)
  temporary <- tempfile(".opal-", tmpdir = dirname(file))
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(envelope, temporary, compress = compress, version = 3L)
  backup <- NULL
  if (file.exists(file)) {
    backup <- tempfile(".opal-backup-", tmpdir = dirname(file))
    if (!file.rename(file, backup)) stop("Could not back up the existing file.", call. = FALSE)
  }
  if (!file.rename(temporary, file)) {
    restored <- is.null(backup) || file.rename(backup, file)
    stop(if (restored) "Could not install the saved object; previous file restored." else
      paste("Could not restore the previous file; backup:", backup), call. = FALSE)
  }
  if (!is.null(backup)) unlink(backup)
  invisible(normalizePath(file))
}

# Rejects an unsupported `makeadfun_args` of a stored object with the way to
# recover its configuration (#279, #328). `source` is the code that reads the
# stored object back from `file` (`read = TRUE`), or that names the legacy fit
# in memory (`read = FALSE`; #338).
.opal_read_check_args <- function(x, source, read = TRUE) {
  # Only a list is checked, its names first (as the object's own validation
  # does), so a malformed value keeps the usual error (#328).
  if (!is.list(x$makeadfun_args)) return(invisible(NULL))
  .opal_validate_named_list(x$makeadfun_args, "makeadfun_args")
  .opal_check_makeadfun_args(x$makeadfun_args, duplicates = TRUE,
                             remedy = function(supplied, resolved, unsupported) {
    # Abbreviated names are renamed to their full argument names first:
    # an abbreviation that resolves only while another entry is present
    # (int = NULL beside intern = TRUE) would be ambiguous once that entry
    # is dropped (#279). An entry that matched no argument (it went to
    # `...`, inert) but is a prefix of a dropped argument (inter beside
    # intern = TRUE) would match it once it is dropped, so it is dropped
    # too.
    formal <- .opal_makeadfun_formals()
    inert <- which(!resolved %in% formal & nzchar(resolved) & vapply(
      resolved, function(name) any(startsWith(resolved[unsupported], name)), logical(1)))
    drop <- union(unsupported, inert)
    quoted <- function(x) encodeString(x, quote = "\"")
    # The dropped entries go by position, then the kept ones are renamed:
    # two entries can resolve to one argument (p and prof both to profile), and
    # a drop by name would take the wrong one (#338).
    # Entries that remain and resolve to the same argument (r and ri are both
    # ridge.correct) cannot be built either way: only the first is kept.
    again <- setdiff(seq_along(resolved), drop)
    again <- again[duplicated(resolved[again])]
    remove <- sort(c(drop, again))
    kept <- setdiff(seq_along(resolved), remove)
    rename <- if (length(kept) && !identical(supplied[kept], resolved[kept])) {
      paste0("names(args) <- c(", paste(quoted(resolved[kept]), collapse = ", "), "); ")
    }
    # An object of the new engine is made again from its configuration.
    new_engine <- .opal_is_v7(x)
    # Dropping profile or integrate changes the layout of the parameters, so
    # the stored bounds (of the altered layout) no longer match the rebuilt
    # object; the default bounds are rebuilt instead (#328).
    layout <- any(resolved[drop] %in% c("profile", "integrate")) &&
      !is.null(x$bounds) && !new_engine
    # A legacy fit built with intern or integrate and random effects stored
    # `parameters` from parList() of the altered layout: the blocks after the
    # random one are shifted and padded with NA, so they are not offered; the
    # user supplies their own starting `parameters` (#328).
    unreliable <- inherits(x, "opal_fit") &&
      (anyNA(unlist(x$parameters, use.names = FALSE)) ||
         (any(resolved[drop] %in% c("intern", "integrate")) && length(x$random) > 0L))
    # Only duplicates (no unsupported entry) in an opal_obj: it reads, but cannot be built.
    # A legacy fit is rebuilt on conversion, so duplicates stop it too.
    cannot <- length(unsupported) > 0L || inherits(x, "opal_fit")
    make <- if (new_engine) paste0(
      "x <- opal_obj(opal_setup(y$config, engine = \"event_walk\"), control = y$control, ",
      "makeadfun_args = args, metadata = y$provenance$metadata)",
      # Phases can have been changed after setup.
      if (!is.null(x$phases)) "; x <- opal_update(x, phases = y$phases)")
    else paste0(
      "x <- opal_obj(y$data, ", if (unreliable) "parameters" else "y$parameters",
      ", y$map, random = y$random, ",
      if (!layout) "bounds = y$bounds, ", "control = y$control, ",
      "model = if (is.character(m) && length(m) == 1L && !is.na(m) && ",
      "!is.na(opal:::.opal_stored_model(m))) m, ",
      "makeadfun_args = args, ",
      "metadata = y$provenance$metadata, phases = y$phases)")
    paste0(if (read) {
             paste0("The file ", if (cannot) "cannot be read with opal_read()" else
                      "reads, but its runtime cannot be built", "; recover its configuration with readRDS()")
           } else {
             paste0("The fit ", if (cannot) "cannot be converted with opal_from_fit() or saved with opal_save()" else
                      "converts, but its runtime cannot be built", "; recover its configuration from the fit `x`")
           },
           ", drop ",
           if (length(remove) > 1L) "the entries" else "the entry",
           " from `makeadfun_args`, and rebuild it with opal_obj()",
           if (length(inert)) paste0(vapply(inert, function(i) {
             target <- unique(resolved[unsupported][startsWith(resolved[unsupported], resolved[[i]])])
             sprintf(" (`%s` matched no argument of MakeADFun(), so it is inert now, but it would match %s once %s dropped; it is dropped too)",
                     supplied[[i]], paste0("`", target, "`", collapse = ", "),
                     if (length(target) > 1L) "those are" else "that is")
           }, character(1)), collapse = ""),
           if (length(again)) paste0(vapply(again, function(i) {
             first <- setdiff(which(resolved == resolved[[i]]), c(drop, again))[[1L]]
             sprintf(" (`%s` names `%s`, which `%s` already names, and MakeADFun() cannot match one argument twice; `%s` is dropped and `%s` stays)",
                     supplied[[i]], resolved[[i]], supplied[[first]], supplied[[i]], supplied[[first]])
           }, character(1)), collapse = ""),
           if (layout) paste0(" (its stored bounds belong to the altered layout, so the ",
                              "example leaves them out and the default bounds apply; ",
                              "reapply custom bounds with opal_update())"),
           if (unreliable) paste0(
             "; the parameters stored by such a fit are unreliable (the altered layout ",
             "shifted them), so the example takes your own starting `parameters` (a list, ",
             "such as get_parameters() or the one that made the fit) instead of ",
             "`y$parameters`"),
           ", e.g. ",
           "`y <- ", source, "; args <- y$makeadfun_args; ",
           if (!new_engine) "m <- y$configuration$model; ",
           "args <- args[-", if (length(remove) > 1L) paste0("c(", paste0(remove, "L", collapse = ", "), ")") else
             paste0(remove, "L"), "]; ", rename,
           make, "`.")
  })
}

#' @rdname opal_io
#' @export
opal_read <- function(file, rebuild = FALSE, strict = TRUE,
                      integrity = c("portable", "exact")) {
  .opal_obj_flag(rebuild, "rebuild")
  .opal_obj_flag(strict, "strict")
  integrity <- match.arg(integrity)
  saved <- readRDS(file)
  if (inherits(saved, "opal_fit")) {
    # Legacy fits are checked before conversion, which would fail without the
    # advice (#328).
    return(.opal_from_fit(saved, integrity, read = TRUE))
  }
  if (!is.list(saved) || !identical(saved$format, "opal_obj") ||
      !identical(saved$version, 1L) ||
      !.opal_obj_hash_matches(saved$checksum, saved$object)) {
    stop("Invalid or modified Opal file payload.", call. = FALSE)
  }
  x <- saved$object
  # An object saved with an unsupported makeadfun_args value (e.g. before
  # 0.2.1, #265) cannot be read; say how to recover its configuration (#279).
  if (is.list(x)) .opal_read_check_args(x, "readRDS(file)$object")
  validate_opal_obj(x, results = TRUE)
  migrated <- .opal_obj_migrate(x, payloads = TRUE)
  if (!identical(migrated, x)) x <- validate_opal_obj(migrated, results = TRUE)
  compatible <- tryCatch({ .opal_obj_compatible(x); TRUE }, error = identity)
  if (inherits(compatible, "error")) {
    if (strict || rebuild) stop(conditionMessage(compatible), call. = FALSE)
    warning(conditionMessage(compatible), call. = FALSE)
  }
  # A built stored object is not validated by opal_build() when its runtime is
  # taken from the cache below, so the catch is checked first (#338).
  if (rebuild && .opal_is_v7(x)) return(.opal_read_rebuild_v7(x))
  if (rebuild) .opal_validate_catch_observations(.opal_data_of(x), "object")
  if (rebuild) {
    # An unresolved object is built (and its runtime cached). A built one's
    # runtime is taken from the cache or rebuilt and checked by opal_rtmb():
    # opal_build() would skip an object checked earlier in this session, and
    # at a cache size of 0 the two would each build it (#270).
    if (is.null(x$build)) x <- opal_build(x) else opal_rtmb(x)
  }
  x
}

# Builds an object of the new engine that was just read, or its runtime. An inner optimisation
# that fails is named as the cause: it does not mean that the file was changed.
.opal_read_rebuild_v7 <- function(x) {
  tryCatch({
    if (is.null(x$build)) x <- opal_build(x) else opal_rtmb(x)
    x
  }, opal_inner_failed = function(e) {
    .opal_abort("read_inner_failed", paste0(
      "The file was read and is unchanged, but its model cannot be rebuilt because the inner ",
      "optimisation of the random effects failed. ", conditionMessage(e),
      "\nopal_read(file) without rebuild = TRUE gives the stored object."))
  })
}
