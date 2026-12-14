# Runtime cache ---------------------------------------------------------------
#
# opal keeps the RTMB runtimes it builds (opal_build(), opal_rtmb(), a fit's
# attach runtime, opal_from_fit()) in `.opal_obj_cache`, keyed by the object's
# identity, and legacy `opal_fit` runtimes in `.opal_fit_runtime_cache`, so
# that a later opal_rtmb() or report does not rebuild them. A random-effect
# runtime holds its tapes, including the sparse Hessian tape: for the
# Opakapaka model with `rdev_y` random, about 0.5 GB each. Without a limit a
# long session (multistart, profiles, phased fits, several articles in one
# process) kept every runtime it built: 8.4 GB after about ten minutes of
# random-effect work, against 0.7 GB with the caches cleared (#270).
#
# Both caches therefore share one limit on the number of runtimes kept,
# getOption("opal.runtime_cache_size", 4L); the least recently stored or used
# runtime is dropped first. A dropped runtime is rebuilt when it is next needed
# (a stored fit's is rebuilt and checked against the fit). opal_clear_cache()
# drops them all.

.opal_cache_state <- new.env(parent = emptyenv())
.opal_cache_state$order <- character()

# The number of runtimes the caches keep.
.opal_cache_limit <- function() {
  limit <- getOption("opal.runtime_cache_size", 4L)
  if (!is.numeric(limit) || length(limit) != 1L || is.na(limit) || limit < 0 ||
      (is.finite(limit) && limit != round(limit))) {
    stop("The option `opal.runtime_cache_size` must be a non-negative whole ",
         "number (or Inf).", call. = FALSE)
  }
  limit
}

.opal_cache_key <- function(env, id) {
  paste0(if (identical(env, .opal_fit_runtime_cache)) "fit:" else "obj:", id)
}

.opal_cache_env <- function(key) {
  if (startsWith(key, "fit:")) .opal_fit_runtime_cache else .opal_obj_cache
}

# Marks `key` as the most recently used.
.opal_cache_touch <- function(key) {
  order <- .opal_cache_state$order
  .opal_cache_state$order <- c(order[order != key], key)
  invisible(key)
}

# Stores a runtime, then drops the least recently used beyond the limit.
.opal_cache_put <- function(env, id, object) {
  assign(id, object, envir = env)
  .opal_cache_touch(.opal_cache_key(env, id))
  .opal_cache_evict()
  invisible(object)
}

# A cached runtime, or NULL.
.opal_cache_get <- function(env, id) {
  if (!exists(id, envir = env, inherits = FALSE)) return(NULL)
  .opal_cache_touch(.opal_cache_key(env, id))
  get(id, envir = env, inherits = FALSE)
}

.opal_cache_evict <- function() {
  limit <- .opal_cache_limit()
  order <- .opal_cache_state$order
  while (length(order) > limit) {
    key <- order[[1L]]
    order <- order[-1L]
    env <- .opal_cache_env(key)
    id <- sub("^(obj|fit):", "", key)
    if (exists(id, envir = env, inherits = FALSE)) rm(list = id, envir = env)
  }
  .opal_cache_state$order <- order
  invisible(NULL)
}

#' Clear opal's runtime cache
#'
#' @description
#' opal keeps the RTMB runtimes it builds ([opal_build()], [opal_rtmb()], fits)
#' so that later calls on the same object do not rebuild them. A runtime holds
#' its automatic-differentiation tapes, which for a model with random effects
#' can take hundreds of megabytes. `opal_clear_cache()` drops every cached
#' runtime and runs the garbage collector; runtimes are rebuilt when next
#' needed.
#'
#' The cache keeps at most `getOption("opal.runtime_cache_size", 4)`
#' runtimes and drops the least recently used first. Set the option to a
#' larger number (or `Inf`) to keep more, or to `0` to keep none.
#' @return The number of runtimes dropped, invisibly.
#' @seealso [opal_build()], [opal_rtmb()]
#' @examples
#' opal_clear_cache()
#' @export
opal_clear_cache <- function() {
  n <- length(ls(.opal_obj_cache, all.names = TRUE)) +
    length(ls(.opal_fit_runtime_cache, all.names = TRUE))
  rm(list = ls(.opal_obj_cache, all.names = TRUE), envir = .opal_obj_cache)
  rm(list = ls(.opal_fit_runtime_cache, all.names = TRUE), envir = .opal_fit_runtime_cache)
  .opal_cache_state$order <- character()
  gc(verbose = FALSE)
  invisible(n)
}
