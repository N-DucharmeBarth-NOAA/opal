# Points of a profile on the new engine (#301) ------------------------------------------
#
# opal_profile() holds elements of a parameter vector at a value and fits the others. No
# configuration says so: with these rows fixed there, the constants that come from the
# `parameters` table would be others (the prior under `prior_mapped_only`, the density and the
# bias adjustment of a deviation; dev/ENGINE-SPEC.md R9, R35). So a point is the object of the
# fit with another map, and `pinned` says what that map holds; it is part of the identity.
#
# x$pinned: `at`, a row (parameter, position, value) for each element held; and `configured`,
# the parameter list before, which follows from the configuration. The parameters of the
# point are the fitted ones, from which it starts.

# The object `x`, a fit, with the elements `members` of the vector `parameter` held at `value`.
.opal_pin <- function(x, parameter, members, value) {
  pinned <- x$pinned %||% list(at = NULL, configured = x$parameters)
  pinned$at <- rbind(pinned$at, data.frame(parameter = parameter, position = members,
                                           value = value))
  held <- .opal_active_position(x, parameter, members[1L])
  names <- .opal_expand_parameter_names(names(x$fit$opt$par)[-held])
  x$bounds <- lapply(x$bounds[c("lower", "upper")], function(b) {
    stats::setNames(unname(b)[-held], names)
  })
  x$parameters <- x$fit$parameters
  x$parameters[[parameter]][members] <- value
  x$map <- .opal_pin_map(x$map, x$parameters, pinned$at)
  x$pinned <- pinned
  # The phases can name an element that is held now.
  x[c("phases", "build", "mcmc")] <- list(NULL)
  x$fit <- .opal_fit_empty()
  x$mcmc_history <- x$derived <- x$validation <- list()
  .opal_obj_seal(x)
}

# The place of element `position` of a vector in the estimated ones, `x$fit$opt$par`: they are in
# the order of the levels of the map.
.opal_active_position <- function(x, parameter, position) {
  map <- x$map[[parameter]] %||% factor(seq_along(x$parameters[[parameter]]))
  which(names(x$fit$opt$par) == parameter)[as.integer(map)[position]]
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

# Stored points --------------------------------------------------------------------------

# A point has the configuration and the engine's inputs of its fit, which are most of an
# object: 20 points would be stored with 20 copies of them. A stored point is without, and of
# a class of its own, so that it is not taken for an object. opal_derived() gives whole ones.
.opal_point_shared <- c("config", "engine_inputs")

.opal_point_store <- function(point) {
  if (is.null(point)) return(NULL)
  structure(unclass(point)[setdiff(names(point), .opal_point_shared)], class = "opal_point",
            order = names(point))
}

.opal_point_whole <- function(stored, x) {
  if (!inherits(stored, "opal_point")) return(stored)
  whole <- c(unclass(stored), unclass(x)[.opal_point_shared])[attr(stored, "order")]
  structure(whole, class = class(x))
}
