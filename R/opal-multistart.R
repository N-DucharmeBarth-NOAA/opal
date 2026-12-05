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
#'   parameter (e.g. `c(log_B0 = 0.5, par_sel = 0.2)`). With a named vector,
#'   parameters not named are not jittered.
#' @param parameters Optional names of the parameters to jitter (names of
#'   `opal_rtmb(x)$par`); the others keep their values.
#' @param method `"uniform"` or `"normal"`.
#' @param seed Optional integer seed for the draws.
#' @param include_start Include the unjittered centre as the first start.
#' @param around Centre on the object's starting values (`"start"`, from
#'   `x$parameters`) or on its fitted optimum (`"fit"`).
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
                        include_start = TRUE, around = c("start", "fit")) {
  validate_opal_obj(x)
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
  sd <- .opal_jitter_scale(scale, par_names)
  if (!is.null(parameters)) {
    if (!is.character(parameters) || !length(parameters) || anyNA(parameters)) {
      stop("`parameters` must be a character vector of parameter names.", call. = FALSE)
    }
    unknown <- setdiff(parameters, par_names)
    if (length(unknown)) {
      stop("Unknown or fixed parameters in `parameters`: ",
           paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    sd[!par_names %in% parameters] <- 0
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
  # x$parameters on an unfitted copy.
  unfitted <- x
  unfitted$fit <- list(opt = NULL, parameters = NULL, last_par_best = NULL,
                       diagnostics = list(), estimability = NULL)
  .opal_obj_make_runtime(unfitted)$par
}

.opal_jitter_scale <- function(scale, par_names) {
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
