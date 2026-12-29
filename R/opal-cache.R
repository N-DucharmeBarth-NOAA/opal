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
# runtime is dropped first. opal_attach_fit() checks the point with the legacy
# opal_fit() constructor with caching suspended, so a fit takes one slot and
# reattaching a cached fit evicts nothing. One runtime can still take
# two slots on the legacy opal_fit paths (update_opal_fit() and opal_from_fit()
# store it under two ids); that only lowers the effective limit there. A
# dropped runtime is rebuilt when it is next needed (a stored fit's is rebuilt
# and checked against the fit). opal_clear_cache() drops them all.

.opal_cache_state <- new.env(parent = emptyenv())
.opal_cache_state$order <- character()
.opal_cache_state$suspended <- FALSE
# Identities checked in this session: unfitted objects whose start was checked
# (#267), and fitted objects whose fit was attached or rebuilt and verified.
# Never evicted (no tapes, a hash each), so that a runtime that left the cache
# is not rebuilt only to be checked again: a fit checks the start once per
# object and session whatever the limit (#279, #270), and opal_build() of a
# fitted object (a refit, a multistart around it) skips the warm-up rebuild.
.opal_cache_state$checked <- character()

.opal_cache_checked <- function(id) id %in% .opal_cache_state$checked

.opal_cache_record_checked <- function(id) {
  if (!.opal_cache_checked(id)) {
    .opal_cache_state$checked <- c(.opal_cache_state$checked, id)
  }
  invisible(id)
}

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

# Evaluates `expr` without storing runtimes in the cache (nor evicting any).
.opal_cache_suspended <- function(expr) {
  old <- .opal_cache_state$suspended
  .opal_cache_state$suspended <- TRUE
  on.exit(.opal_cache_state$suspended <- old, add = TRUE)
  expr
}

# Stores a runtime, then drops the least recently used beyond the limit.
.opal_cache_put <- function(env, id, object) {
  .opal_cache_limit()
  if (isTRUE(.opal_cache_state$suspended)) return(invisible(object))
  assign(id, object, envir = env)
  .opal_cache_touch(.opal_cache_key(env, id))
  .opal_cache_evict()
  invisible(object)
}

# A cached runtime, or NULL. Enforces the limit too, so that a lowered limit
# takes effect at the next cache access.
.opal_cache_get <- function(env, id) {
  .opal_cache_limit()
  if (!exists(id, envir = env, inherits = FALSE)) {
    .opal_cache_evict()
    return(NULL)
  }
  object <- get(id, envir = env, inherits = FALSE)
  .opal_cache_touch(.opal_cache_key(env, id))
  .opal_cache_evict()
  object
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
#' runtimes and drops the least recently used first, at the next cache access.
#' Set the option to a larger number (or `Inf`) to keep more, or to `0` to
#' keep none. Using an object whose runtime was dropped costs one rebuild
#' (about the time of [opal_build()]) when its runtime is needed, e.g. by
#' [opal_rtmb()]. [opal_build()] does not check an object again in the same
#' session, even after its runtime was dropped: neither an unfitted object's
#' start nor a fit attached or verified in the session. [opal_rtmb()] does not
#' check a random-effect object's start again either; for a fixed-effect object
#' it evaluates the start once more (one evaluation), and a stored fit's
#' runtime is rebuilt and checked against the fit. `opal_clear_cache()` also
#' forgets which objects were checked.
#' @return The number of cached runtimes dropped, invisibly.
#' @seealso [opal_build()], [opal_rtmb()]
#' @examples
#' old <- options(opal.runtime_cache_size = 8)
#' getOption("opal.runtime_cache_size")
#' options(old)
#' opal_clear_cache()
#' @export
opal_clear_cache <- function() {
  n <- length(ls(.opal_obj_cache, all.names = TRUE)) +
    length(ls(.opal_fit_runtime_cache, all.names = TRUE))
  rm(list = ls(.opal_obj_cache, all.names = TRUE), envir = .opal_obj_cache)
  rm(list = ls(.opal_fit_runtime_cache, all.names = TRUE), envir = .opal_fit_runtime_cache)
  .opal_cache_state$order <- character()
  .opal_cache_state$checked <- character()
  .opal_hash_state$kept <- list()
  gc(verbose = FALSE)
  invisible(n)
}
