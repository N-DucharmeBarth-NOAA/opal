# Helpers of the spec tests for the milestone 1 cleanup PR (#338). Written from
# the brief and the accepted design only.

# A stored object whose data hold an invalid catch cell (what an object saved
# by an earlier version, or edited by hand, can hold): `edit` changes the
# unclassed object, which is then resealed. Opal_obj() would refuse the value.
spec338_stored <- function(x, value = -Inf, cell = c(2L, 1L, 1L)) {
  y <- unclass(x)
  y$data$catch_obs_ysf[matrix(cell, 1L)] <- value
  y$identity <- opal:::.opal_obj_identity(y)
  structure(y, class = class(x))
}

# Writes an object as opal_save() does.
spec338_write <- function(x, file) {
  saveRDS(list(format = "opal_obj", version = 1L, object = x,
               checksum = opal:::.opal_obj_hash(x)), file)
  invisible(file)
}

# The same with `makeadfun_args` replaced (a file written before such values
# were rejected).
spec338_write_args <- function(x, args, file) {
  y <- unclass(x)
  y$makeadfun_args <- args
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  spec338_write(y, file)
}

# The example code at the end of a recovery message: "e.g. `<code>`."
spec338_snippet <- function(message) {
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
  stopifnot(!identical(code, message))
  code
}

# The conditions a call raises: warnings (messages) and the error, if any.
spec338_conditions <- function(expr) {
  warnings <- character()
  error <- NULL
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) { error <<- e; NULL }),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = warnings, error = error)
}

# Unbuilt objects of the bundled models, cheap (no runtime is built).
spec338_bundled_objects <- function() {
  inputs <- opaka_quickstart_inputs()
  list(
    opakapaka = opal_obj(inputs$data, inputs$parameters, inputs$map),
    io_yft = opal_obj(io_yft_data, io_yft_parameters, io_yft_map),
    wcpo_bet = suppressMessages(suppressWarnings(
      opal_obj(wcpo_bet_data, wcpo_bet_parameters, get_map(wcpo_bet_parameters)))),
    opal_baseline = baseline_obj())
}

# The source tree root (man pages, README, dev/), or NULL in a built package.
spec338_root <- function() {
  root <- Sys.getenv("OPAL_SOURCE_ROOT")
  if (!nzchar(root)) root <- test_path("..", "..")
  if (file.exists(file.path(root, "dev", "CONFIG-SPEC.md"))) normalizePath(root) else NULL
}

spec338_read <- function(...) {
  root <- spec338_root()
  testthat::skip_if(is.null(root), "source tree not available")
  paste(readLines(file.path(root, ...), warn = FALSE), collapse = "\n")
}

# Objects built once per test run (a built runtime costs about a second):
# `spec338_memo("key", expr)` evaluates `expr` the first time only. The
# objects are values, so sharing them between tests is safe.
.spec338_cache <- new.env()
spec338_memo <- function(key, expr) {
  if (!exists(key, envir = .spec338_cache, inherits = FALSE)) {
    assign(key, expr, envir = .spec338_cache)
  }
  get(key, envir = .spec338_cache, inherits = FALSE)
}
