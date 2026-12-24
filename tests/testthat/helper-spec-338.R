# Helpers of the tests for #338.

# A stored object whose data hold an invalid catch cell (what an object saved
# by an earlier version, or edited by hand, can hold): `edit` changes the
# unclassed object, which is then resealed. opal_obj() would refuse the value.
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

# Objects of the bundled models without invalid catch; not built.
spec338_bundled_objects <- function() {
  inputs <- opaka_quickstart_inputs()
  list(
    opakapaka = opal_obj(inputs$data, inputs$parameters, inputs$map),
    io_yft = opal_obj(io_yft_data, io_yft_parameters, io_yft_map))
}

# The warnings and errors of class opal_data_catch_invalid that `code` raises.
spec338_catch_warnings <- function(code) {
  found <- character()
  suppressMessages(withCallingHandlers(code, warning = function(w) {
    if (inherits(w, "opal_data_catch_invalid")) found <<- c(found, conditionMessage(w))
    invokeRestart("muffleWarning")
  }))
  found
}
