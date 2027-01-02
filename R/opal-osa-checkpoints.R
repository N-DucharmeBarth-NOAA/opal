# Checkpoints of the exact residuals of opal_osa() (#312) -------------------------------
#
# The exact residuals of a model with random effects can take days. With a `directory` each finished
# piece of the calculation is written to a file: a call of RTMB, a block of bins of
# .opal_given_before(), and the times that were measured first, because these decide into which
# calls a long run is cut. The same call of opal_osa() then takes the same way and reads what is
# there. So nothing else has to know where it stopped, and the numbers are those of a run without a
# stop.
#
# A file is named by a hash of what the piece depends on: the fit, the code of the engine and of the
# residuals and the versions of RTMB and TMB (.opal_osa_fit_key()), and the arguments of the piece.
# The same hashes are in the file, with one of its content: a file that was damaged or got a wrong
# name is calculated again.

# What all pieces of one fit share. The code of the residuals also has what only says how far the
# calculation is: better to calculate once too often than to read a number of another calculation.
.opal_osa_fit_key <- function(x, versions = vapply(c("RTMB", "TMB"), .opal_package_version, "")) {
  .opal_obj_hash(list(x$identity, .opal_engine_signature(), .opal_osa_code(), versions))
}
.opal_osa_code <- function() {
  .opal_code_checksum(list(index = .opal_index_residuals,
                           composition = .opal_engine_composition_residuals))
}

# The store of a run in `directory`, NULL without one: `fit` and `choice` are hashes, and `warned`
# says that a file could not be written.
.opal_osa_store <- function(x, directory, chosen) {
  if (is.null(directory)) return(NULL)
  .opal_osa_check_directory(directory)
  store <- new.env(parent = emptyenv())
  store$directory <- normalizePath(directory)
  store$fit <- .opal_osa_fit_key(x)
  store$choice <- .opal_obj_hash(chosen[c("types", "fleets", "years")])
  store$warned <- FALSE
  store
}

# Before the first calculation: a directory that takes no file would be noticed after it.
.opal_osa_check_directory <- function(directory) {
  if (!is.character(directory) || length(directory) != 1L || is.na(directory) || !nzchar(directory)) {
    .opal_abort("osa_argument", "opal_osa(): `directory` must be NULL or the path of one directory.")
  }
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory) || !.opal_can_write(directory)) {
    .opal_abort("osa_argument", sprintf(
      "opal_osa(): no file can be written in `directory`, '%s'. Give another one.", directory))
  }
}

# The value of `make()`, from the file of `piece` if there is one. `seconds`: how long the piece was
# expected to take. `read()` is called instead of `make()` where there was a file.
.opal_checkpoint <- function(store, piece, make, seconds = 0, read = function() NULL) {
  if (is.null(store)) return(make())
  piece <- .opal_obj_hash(list(store$fit, piece))
  file <- file.path(store$directory, paste0("osa-", piece, ".rds"))
  saved <- .opal_read_checkpoint(file)
  if (!is.null(saved) && identical(saved$fit, store$fit) && identical(saved$piece, piece)) {
    read()
    return(saved$value)
  }
  if (file.exists(file)) {
    .opal_inform("osa_checkpoint_damaged", sprintf(paste(
      "opal_osa(): '%s' is damaged or holds something else. That part is calculated again and the",
      "file is replaced."), file))
  }
  value <- make()
  .opal_write_checkpoint(list(fit = store$fit, piece = piece, choice = store$choice,
                              seconds = seconds, value = value), file, store)
  value
}

# What was saved in `file`, NULL for no file and for one that is not as it was written. A changed bit
# does not stop readRDS(), and could be in a number, so the content is kept as bytes with their hash.
.opal_read_checkpoint <- function(file) {
  if (!file.exists(file)) return(NULL)
  tryCatch(suppressWarnings({
    saved <- readRDS(file)
    if (is.raw(saved$content) && identical(saved$hash, .opal_obj_hash(saved$content))) {
      unserialize(saved$content)
    }
  }), error = function(e) NULL)
}

# Under another name first, so that a stop while writing leaves no half file. A file that cannot be
# written stops nothing, but the user should know: once.
.opal_write_checkpoint <- function(saved, file, store) {
  new <- tempfile("writing-", tmpdir = store$directory)
  done <- tryCatch(suppressWarnings({
    content <- serialize(saved, NULL)
    saveRDS(list(hash = .opal_obj_hash(content), content = content), new)
    file.rename(new, file)
  }), error = function(e) FALSE)
  if (isTRUE(done)) return(invisible())
  unlink(new)
  if (!store$warned) {
    store$warned <- TRUE
    .opal_warn("osa_checkpoint", sprintf(paste(
      "opal_osa(): a checkpoint could not be written in '%s'. The calculation goes on, but after a",
      "stop it has to start again from the last one that was written."), store$directory))
  }
}

# The seconds that the pieces for the same choice of data, already in the directory, were expected
# to take.
.opal_checkpoint_done <- function(store) {
  if (is.null(store)) return(0)
  files <- list.files(store$directory, "^osa-.*[.]rds$", full.names = TRUE)
  sum(vapply(files, function(file) {
    saved <- .opal_read_checkpoint(file)
    if (identical(saved$fit, store$fit) && identical(saved$choice, store$choice)) saved$seconds else 0
  }, numeric(1)))
}
