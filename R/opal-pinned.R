# Points of a profile on the new engine (#301) ------------------------------------------
#
# opal_profile() holds elements of a parameter vector at a value and fits the others. No
# configuration says so: with these rows fixed there, the constants that come from the
# `parameters` table would be others (the prior under `prior_mapped_only`, the density and the
# bias adjustment of a deviation; dev/ENGINE-SPEC.md R9, R35). So a point is the object of the
# fit with another map, and `pinned` says what that map holds; it is part of the identity.
# What goes back to the configuration of an object has to look at it: .opal_configured_model().
#
# x$pinned: `at`, a row for each element held, with the number of the estimate held (`estimate`:
# rows that share one have the same), the name, value and unit that
# opal_estimates() has for it (`label`, `value`, `unit`) and its place and value in the engine's
# vectors (`parameter`, `position`, `engine_value`); and `configured`, the parameter list
# before, which follows from the configuration. The parameters of the point are the fitted
# ones, from which it starts.

# The object `x`, a fit, with the estimate `held` (.opal_profile_estimate()) at its value `i`.
.opal_pin <- function(x, held, i) {
  pinned <- x$pinned %||% list(at = NULL, configured = x$parameters)
  value <- held$engine_values[i]
  pinned$at <- rbind(pinned$at, data.frame(
    estimate = max(0L, pinned$at$estimate) + 1L, label = held$labels, value = held$values[i], unit = held$unit, parameter = held$parameter,
    position = held$members, engine_value = value))
  names <- .opal_expand_parameter_names(names(x$fit$opt$par)[-held$removed])
  x$bounds <- lapply(x$bounds[c("lower", "upper")], function(b) {
    stats::setNames(unname(b)[-held$removed], names)
  })
  x$parameters <- x$fit$parameters
  x$parameters[[held$parameter]][held$members] <- value
  x$map <- .opal_pin_map(x$map, x$parameters, pinned$at)
  x$pinned <- pinned
  # The phases can name an element that is held now.
  x[c("phases", "build", "mcmc")] <- list(NULL)
  x$fit <- .opal_fit_empty()
  x$mcmc_history <- x$derived <- x$validation <- list()
  .opal_obj_seal(x)
}

# `map` with the elements in the rows of `at` held.
.opal_pin_map <- function(map, parameters, at) {
  for (name in unique(at$parameter)) {
    level <- map[[name]] %||% factor(seq_along(parameters[[name]]))
    level[at$position[at$parameter == name]] <- NA
    map[[name]] <- droplevels(level)
  }
  map
}

# What an object holds of the engine's inputs (.opal_model_from_inputs()), made again from its
# configuration, with what it holds as a point of a profile.
.opal_configured_model <- function(x) {
  inputs <- .opal_engine_inputs(x[["config"]])
  if (!is.null(x[["pinned"]])) {
    inputs$map <- .opal_pin_map(inputs$map, inputs$parameters, x[["pinned"]]$at)
  }
  .opal_model_from_inputs(inputs)
}

# What a point holds, for a text: "B0 = 700 t, recruitment_deviation[2003] = 0.3", each estimate
# once, by the name that was given to opal_profile(). NULL for another object.
.opal_held_text <- function(x) {
  at <- x[["pinned"]]$at
  if (is.null(at)) return(NULL)
  at <- at[!duplicated(at$estimate), , drop = FALSE]
  paste0(at$label, " = ", vapply(signif(at$value, 5), format, ""),
         ifelse(is.na(at$unit), "", paste0(" ", at$unit)), collapse = ", ")
}

# The end of a text that names the configuration of `x` as the way to another model.
.opal_point_advice <- function(x) {
  if (is.null(x[["pinned"]])) return("")
  sprintf(paste(" But this is a point of a profile: its configuration gives the model without what",
                "is held (%s). Fit that model and run opal_profile() again."), .opal_held_text(x))
}

# Stored points --------------------------------------------------------------------------

# A point has the configuration and the engine's inputs of its fit, which are most of an
# object: 20 points would be stored with 20 copies of them. A stored point is without, and of
# a class of its own, so that it is not taken for an object. opal_derived() gives whole ones.
# What a point has of the fit is all that describes the configuration, so that it stays with
# the fit when that changes without another identity.
.opal_point_shared <- c("config", "engine_inputs", "configuration")

.opal_point_store <- function(point) {
  structure(unclass(point)[setdiff(names(point), .opal_point_shared)], class = "opal_point")
}

.opal_point_whole <- function(stored, x) {
  if (!inherits(stored, "opal_point")) return(stored)
  whole <- c(unclass(stored), unclass(x)[.opal_point_shared])
  whole <- whole[intersect(union(names(x), "pinned"), names(whole))]
  structure(whole, class = class(x))
}

# The points in `result`, that of a profile, whole or as they are stored.
.opal_points <- function(result, f, ...) {
  if (is.list(result) && is.list(result[["fits"]])) result$fits[] <- lapply(result$fits, f, ...)
  result
}

.opal_refuse_point <- function(x) {
  if (!inherits(x, "opal_point")) return(invisible())
  .opal_abort("stored_point", paste(
    "This is a stored point of a profile, without the configuration of the model.",
    "opal_derived(x, name)$fits gives the points as whole objects, with `x` the object that has",
    "the profile and `name` its name, \"profile\" if you gave none."))
}

# summary() prints the same: there is nothing more to say of it.
#' @export
summary.opal_point <- function(object, ...) object

#' @export
print.opal_point <- function(x, ...) {
  cat("<opal_point> A stored point of a profile, which holds ", .opal_held_text(x),
      ".\nopal_derived(x, name)$fits gives the points as whole objects.\n", sep = "")
  invisible(x)
}
