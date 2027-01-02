# Averaging over catchability (#444) ------------------------------------------------------
#
# dev/ENGINE-SPEC.md section 8 (R38a), dev/CONFIG-SPEC.md section 5.12. With random effects the
# marginal likelihood of the two units of catchability (R/config-catchability.R) differs: the mean
# that "centred" divides by moves with the random effects. Where catchability is integrated out
# with them, the unit makes no difference but for the prior. The setting `average_catchability`
# does that: "auto" for the unit "uncentred" only, "yes" for both, "no" for none.
#
# The setting acts only in a model in which another estimated parameter is a random effect. It adds
# `log_cpue_q` to the random set of the inputs, and the walk knows nothing of it. `averaged` in the
# inputs names what the setting put there: in the phases before the last these are estimated as
# fixed effects, and simulate() does not draw them. Catchability that the user made random
# (`random` in the parameters table) is a random effect like any other, whatever the setting.

# The way out, for messages.
.opal_average_off <- "cfg <- setting(cfg, \"average_catchability\", \"no\")."

# One without the setting was written when opal did not do this.
.opal_average_catchability <- function(cfg) .opal_setting(cfg, "average_catchability", "no")

# Whether the configuration asks for it, should the model have random effects.
.opal_average_wanted <- function(cfg) {
  switch(.opal_average_catchability(cfg), yes = TRUE,
         auto = .opal_catchability_unit(cfg) == "uncentred", FALSE)
}

# Whether it does so on either engine: an estimated catchability that is not random, of an index in
# the data, in a model with another random effect.
.opal_average_acts <- function(cfg) {
  p <- cfg$parameters
  estimated <- .opal_setup_effective_estimate(cfg)
  vm <- cfg$version_map
  used <- vm$version[vm$quantity == "catchability" & vm$target %in% cfg$data$indices$index]
  q <- p$parameter == "catchability" & p$version %in% used & estimated
  .opal_average_wanted(cfg) && any(q) && !any(p$random[q]) &&
    any(p$random & estimated & p$parameter != "catchability")
}

# The level in the map of each element of a parameter of `inputs`, NA where it is fixed.
.opal_map_levels <- function(inputs, name) {
  map <- inputs$map[[name]]
  if (is.null(map)) as.character(seq_along(inputs$parameters[[name]])) else as.character(map)
}

# `inputs`, complete but for this, with catchability in the random set where the setting puts it.
# An estimated value that no observation and no prior says anything about has no finite integral:
# it is held at its start.
.opal_engine_average_catchability <- function(cfg, inputs) {
  name <- "log_cpue_q"
  others <- setdiff(inputs$random, name)
  estimated <- function(name) !all(is.na(.opal_map_levels(inputs, name)))
  if (!.opal_average_wanted(cfg) || name %in% inputs$random || !estimated(name) ||
        !any(vapply(others, estimated, NA))) return(inputs)
  level <- .opal_map_levels(inputs, name)
  held <- !is.na(level) & !level %in% level[.opal_informed_catchability(inputs)]
  if (any(held)) {
    .opal_inform_catchability_held(cfg, inputs, which(held))
    level[held] <- NA
    levels <- levels(inputs$map[[name]]) %||% unique(level)
    inputs$map[[name]] <- factor(level, levels = intersect(levels, level))
    inputs["phases"] <- list(.opal_phases_of_map(inputs$phases, inputs$parameters, inputs$map))
  }
  if (!estimated(name)) return(inputs)
  inputs$random <- intersect(names(inputs$parameters), c(others, name))
  inputs$averaged <- name
  # For joint sampling, which does not average.
  inputs$averaged_bounds <- .opal_optimiser_bounds(
    list(parameters = inputs$parameters[name], map = inputs$map, bounds = inputs$bounds))
  .opal_inform_averaged(cfg, inputs, which(!is.na(level)))
  inputs
}

# The positions in `log_cpue_q` that an observation with a weight uses, or that have a prior.
.opal_informed_catchability <- function(inputs) {
  values <- inputs$version_values
  values <- values[values$parameter == "log_cpue_q", , drop = FALSE]
  r <- inputs$index_records
  p <- inputs$priors
  prior <- p$parameter == "log_cpue_q" & p$use & p$lambda != 0 & inputs$options$lambda_prior != 0
  c(values$position[values$version %in% r$catchability[r$lambda != 0]], p$position[prior])
}

# The names of the versions of catchability at `positions`.
.opal_catchability_at <- function(inputs, positions) {
  values <- inputs$version_values
  k <- values$parameter == "log_cpue_q" & values$position %in% positions
  unique(inputs$versions$name[values$version[k]])
}

.opal_inform_catchability_held <- function(cfg, inputs, positions) {
  .opal_inform("setup_average_catchability_held", sprintf(paste(
    "Catchability of %s is held at its start: opal averages over catchability in this model, and",
    "no observation that counts and no prior says anything about this value. Nothing else in the",
    "model depends on it. To have no such message, fix it: %s."),
    .opal_enumerate(.opal_catchability_at(inputs, positions), 10L, quote = TRUE),
    .opal_fix_calls(list(config = cfg, engine_inputs = inputs),
                    data.frame(parameter = "log_cpue_q", position = positions))))
}

# That opal averages, with the way out, and that bounds of the user have no effect then.
.opal_inform_averaged <- function(cfg, inputs, positions) {
  versions <- .opal_catchability_at(inputs, positions)
  .opal_inform("setup_average_catchability", sprintf(paste(
    "opal averages over catchability of %s, as over the random effects (average_catchability =",
    "\"%s\"). To estimate it as a fixed effect: %s"),
    .opal_enumerate(versions, 10L, quote = TRUE), .opal_average_catchability(cfg),
    .opal_average_off))
  .opal_inform_averaged_bounds(cfg, inputs, versions)
}

# The bounds of `versions` that the user gave, if any, with what does hold a value in the fit: a
# prior, unless the user has one that counts. After init_from() the start and B0 are new, so without
# the default prior opal's own bounds cannot be told from others: the text is right for both.
.opal_inform_averaged_bounds <- function(cfg, inputs, versions) {
  rows <- cfg$parameters[.opal_catchability_rows(cfg), , drop = FALSE]
  q <- rows[rows$version %in% versions, , drop = FALSE]
  q <- q[!(q$lower %in% 0 & q$upper %in% Inf), , drop = FALSE]
  default <- .opal_default_averaged(cfg, inputs, q)
  free <- q$prior == "none" | q$prior_lambda %in% 0 | default$prior
  free <- q[free & !default$upper, , drop = FALSE]
  q <- q[!default$upper, , drop = FALSE]
  if (!nrow(q)) return(invisible())
  no_weight <- inputs$options$lambda_prior == 0
  calls <- c(.opal_catchability_prior_calls(free, rows),
             if (no_weight) "cfg <- weights(cfg, \"prior\", use = TRUE, lambda = 1)")
  .opal_inform("setup_average_catchability_bounds", paste(c(sprintf(paste(
    "The bounds of catchability of %s have no effect in the fit, because opal averages over it.",
    "They hold in opal_mcmc() without laplace = TRUE. Those that init_from() kept from opal's",
    "defaults need nothing."), .opal_enumerate(q$version, 10L, quote = TRUE)),
    if (length(calls)) sprintf(
      "To keep catchability in a range in the fit, give it an informative prior: %s.",
      paste(calls, collapse = "; ")),
    if (no_weight) paste(
      "The priors of this configuration have no weight, and the call of weights() gives it to all",
      "of them."),
    paste(if (length(calls)) "Or estimate" else "To estimate",
          "it as a fixed effect, with its bounds:", .opal_average_off)), collapse = " "))
}

# A call of priors() for each value among the rows `q`, with every one of all `rows` that shares it:
# they need one prior.
.opal_catchability_prior_calls <- function(q, rows) {
  value <- .opal_catchability_value(q$version, rows)
  first <- !duplicated(value)
  all <- .opal_catchability_value(rows$version, rows)
  vapply(which(first), function(i) {
    sprintf(paste("cfg <- priors(cfg, \"catchability\", version = %s, prior = \"lognormal\",",
                  "par1 = %s, par2 = 1)"),
            deparse1(rows$version[all == value[i]]), signif(q$init[i], 4))
  }, "")
}

# Which rows `q` of catchability have the default bounds (`upper`) and the default prior (`prior`),
# by the rule of .opal_default_catchability(). The level of the index, which takes two walks, is
# looked at only where the start and the prior do not explain the bounds.
.opal_default_averaged <- function(cfg, inputs, q) {
  centres <- data.frame(level = rep(NA_real_, nrow(q)), unfished = rep(NA_real_, nrow(q)))
  default <- .opal_default_catchability(cfg, q, centres)
  if (all(default$upper)) return(default)
  known <- .opal_informing(.opal_version_centres(.opal_start_and_unfished(inputs), q))
  if (is.null(known)) return(default)
  .opal_default_catchability(cfg, q, known[match(q$version, known$version), , drop = FALSE])
}

# simulate() marks every parameter of the random set for drawing. What the setting averages over
# is no process that varies: it keeps its value, with a prior or without.
.opal_keep_averaged <- function(parameters, inputs) {
  for (name in inputs$averaged) {
    x <- parameters[[name]]
    if (inherits(x, "simref")) parameters[[name]] <- as.numeric(x$getOrig(seq_along(x)))
  }
  parameters
}

# Joint sampling --------------------------------------------------------------------------

# It samples the averaged values like the fixed effects, so they have their bounds there: the
# posterior is that of a model that does not average. The bounds by element, as `x$bounds`.
.opal_joint_bounds <- function(x) {
  more <- if (.opal_is_v7(x)) x[["engine_inputs"]]$averaged_bounds
  list(lower = c(x$bounds$lower, more$lower), upper = c(x$bounds$upper, more$upper))
}

# The parameter list `parameters` from which joint sampling starts, with the averaged values inside
# their bounds, which the fit does not know: one on a bound or outside starts 1% of the range from
# the nearer bound, on the log scale, or 0.01 from it where the other one is infinite. Equal bounds
# leave no room, and the sampler stops at them, as without averaging.
.opal_start_in_bounds <- function(x, parameters) {
  moved <- character()
  bounds <- if (length(.opal_averaged(x))) x[["engine_inputs"]]$averaged_bounds
  for (name in .opal_averaged(x)) {
    value <- parameters[[name]]
    map <- x$map[[name]] %||% factor(seq_along(value))
    lower <- bounds$lower[as.integer(map)]
    upper <- bounds$upper[as.integer(map)]
    inside <- ifelse(is.finite(upper - lower), 0.01 * (upper - lower), 0.01)
    room <- !is.na(map) & lower < upper
    low <- room & value <= lower
    high <- room & value >= upper
    parameters[[name]][low] <- (lower + inside)[low]
    parameters[[name]][high] <- (upper - inside)[high]
    moved <- c(moved, .opal_catchability_at(x[["engine_inputs"]], which(low | high)))
  }
  if (length(moved)) {
    .opal_inform("mcmc_averaged_start", sprintf(paste(
      "opal_mcmc(): the %s catchability of %s is on or outside its bounds, which a fit does not",
      "use because it averages over catchability. Joint sampling uses them, so the chains start just",
      "inside, and the posterior is cut there. Widen the bounds with parameter_values() if that is",
      "not meant."), if (is.null(x$fit$opt)) "starting" else "fitted",
      .opal_enumerate(moved, 10L, quote = TRUE)))
  }
  parameters
}

# Phases -----------------------------------------------------------------------------------

# The parameters that an object averages over by the setting, and its other random effects: only
# these have to wait for the last phase.
.opal_averaged <- function(x) if (.opal_is_v7(x)) x[["engine_inputs"]]$averaged
.opal_phase_random <- function(x) setdiff(x$random, .opal_averaged(x))

# What the phases before the last are fitted with: `x`, its tape `object` and the point `par`, or,
# where `x` averages over something, the same with that as fixed effects without bounds. Of this
# tape only the layout is used.
.opal_phase_model <- function(x, object, par) {
  averaged <- .opal_averaged(x)
  if (!length(averaged)) return(list(x = x, object = object, par = par))
  bounds <- x$bounds
  x$random <- .opal_phase_random(x)
  held <- lapply(x$parameters, function(v) rep(TRUE, length(v)))
  held[x$random] <- lapply(held[x$random], `!`)
  layout <- .opal_phase_runtime(x, .opal_fit_or(x$fit$parameters, x$parameters),
                                .opal_phase_map(held, x$parameters, x$map))
  own <- !names(layout$par) %in% averaged
  full <- layout$par
  full[own] <- par
  x$bounds <- list(lower = rep(-Inf, length(full)), upper = rep(Inf, length(full)))
  x$bounds$lower[own] <- bounds$lower
  x$bounds$upper[own] <- bounds$upper
  list(x = x, object = layout, par = full)
}

# The start of the last phase from `par`, where the phases before ended: the fixed effects, and on
# the tape `object` what is averaged over, from which its inner optimisation starts.
.opal_phase_last_start <- function(x, object, par) {
  averaged <- names(par) %in% .opal_averaged(x)
  if (!any(averaged)) return(par)
  start <- object$env$par[object$env$random]
  start[names(start) %in% .opal_averaged(x)] <- par[averaged]
  .opal_runtime_reset_random(object, start)
  par[!averaged]
}
