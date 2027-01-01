# Bias adjustment on the new engine (#361, #373) -----------------------------------------
#
# dev/ENGINE-SPEC.md R35. opal_bias_adjust(), methot_taylor_ramp() and opal_tune_sigma_r() are in
# R/bias-adjustment.R and R/tune-sigma-r.R for both engines. This file has what differs for an
# object of the new engine: its adjustments are rows of its configuration, a deviation can be
# shared or have a weight, and one at a bound keeps its standard error.

# What the model takes -----------------------------------------------------------------------

# The bias adjustment of every element of both vectors of deviations, for the way in which `x`
# estimates them or, with `sampled`, for MCMC.
.opal_object_bias <- function(x, sampled = FALSE) {
  cfg <- x[["config"]]
  inputs <- x[["engine_inputs"]]
  rows <- .opal_engine_parameter_rows(cfg, inputs$versions)
  .opal_deviation_bias_values(cfg, inputs, rows, .opal_configured_map(x, rows), x$random, sampled)
}

# The map of the configuration: a point of a profile holds more elements in its own (R9).
.opal_configured_map <- function(x, rows) {
  if (is.null(x[["pinned"]])) return(x$map)
  .opal_engine_parameters(x[["config"]], x[["engine_inputs"]]$versions, rows)$map
}

# Which elements of `parameter` a point of a profile holds.
.opal_pinned_elements <- function(x, parameter) {
  at <- if (.opal_is_v7(x)) x[["pinned"]]$at
  seq_along(x$parameters[[parameter]]) %in% at$position[at$parameter %in% parameter]
}

# The variance that the density gives each of the `n` elements of a block, in units of sigma_r^2: the
# adjustment that it would have if it were sampled. With a weight of 0 there is no density, so
# nothing to correct for (decided 2026-12-31).
.opal_bias_prior_variance <- function(x, block, n) {
  if (!.opal_is_v7(x)) return(rep(1, n))
  .opal_object_bias(x, sampled = TRUE)[[block$parameter]]
}

# Refusals ----------------------------------------------------------------------------------

.opal_bias_has_prior_v7 <- function(x, parameter) {
  inputs <- x[["engine_inputs"]]
  p <- inputs$priors[inputs$priors$parameter == parameter & inputs$priors$lambda != 0, ]
  inputs$options$lambda_prior != 0 && any(.opal_bias_estimated(x, parameter)[p$position])
}

# As .opal_bias_refusals(). A shared deviation and a weight are in the formula. Under the legacy
# preset the adjustment does not follow a weight, so the formula would not fit the model.
.opal_bias_refusals_v7 <- function(x, block) {
  what <- .opal_deviation_noun[[.opal_deviation_vectors[[block$parameter]]]]
  found <- character()
  lambda <- .opal_bias_lambda(x, block)
  if (lambda != 1 && identical(.opal_setting(x[["config"]], "preset"), "legacy")) {
    found <- c(prior = sprintf("under the legacy preset the %s deviations have the weight %s",
                               what, format(lambda)))
  }
  if (.opal_bias_has_prior_v7(x, block$parameter)) {
    found <- c(found, prior = sprintf("the %s deviations have a prior of their own", what))
  }
  found
}

# Standard errors ----------------------------------------------------------------------------

# The standard errors for the adjustment of the deviations, NULL without a valid Hessian. On the
# engine of 0.2.0 a deviation at a bound has none, and so an adjustment of 0. That moves the
# deviation, and with it the adjustment, again: refits can go to and fro for ever. On the new
# engine it has the standard error that it would have without its bound, from the Hessian with all
# deviations; other parameters at a bound stay out. Where that is not positive definite, the
# deviations at a bound are left out as on the engine of 0.2.0, and `left_out` says so.
.opal_bias_se_of_deviations <- function(x, point) {
  if (.opal_is_v7(x)) {
    blocks <- vapply(.opal_bias_blocks_of(x), `[[`, "", "parameter")
    se <- .opal_bias_se(point, with = names(point$par) %in% blocks)
    if (!is.null(se)) return(se)
  }
  se <- .opal_bias_se(point)
  if (is.null(se)) return(NULL)
  se[point$held] <- NA_real_
  structure(se, left_out = any(point$held))
}

# Changing the configuration -------------------------------------------------------------------

# The object `x` of a model whose configuration has the bias adjustments `vectors` and, unless
# NULL, `sigma_r` fixed at that value. What the object holds of these follows from the tables, as
# if opal_setup() had made it of them.
.opal_set_bias <- function(x, vectors, sigma_r = NULL) {
  cfg <- x[["config"]]
  inputs <- x[["engine_inputs"]]
  rows <- .opal_engine_parameter_rows(cfg, inputs$versions)
  for (block in .opal_bias_blocks_of(x)) {
    value <- vectors[[block$vector]]
    dev <- rows[rows$parameter == .opal_deviation_vectors[[block$parameter]], , drop = FALSE]
    # What the model takes already needs no row.
    differs <- length(value) && any(abs(value - .opal_configured_bias(rows, dev, block$parameter)) > 0)
    if (differs) cfg <- .opal_write_bias(cfg, block$setting, dev$index, value)
  }
  if (!is.null(sigma_r)) {
    cfg$parameters$init[cfg$parameters$parameter == "sigma_r"] <- sigma_r
    x$parameters$log_sigma_r[] <- log(sigma_r)
  }
  x$config <- cfg
  x$engine_inputs <- .opal_inputs_for(x)
  x
}

# `cfg` with the values of the bias adjustment `setting` of the deviations `index`. Rows that are
# not there are added: the model takes 1 for recruitment and 0 for an initial age without one.
.opal_write_bias <- function(cfg, setting, index, value) {
  p <- cfg$parameters
  k <- which(p$parameter == setting)
  at <- k[match(index, p$index[k])]
  has <- !is.na(at)
  changed <- has & !(p$init[at] == value) %in% TRUE
  p$init[at[changed]] <- value[changed]
  p$origin[at[changed]] <- "user"
  if (any(!has)) {
    quantity <- .opal_parameter_spec$quantity[[match(setting, .opal_parameter_spec$parameter)]][1L]
    p <- .opal_replace_rows(p, rep(FALSE, nrow(p)), .opal_parameter_rows(
      quantity, setting, value[!has], .opal_setting(cfg, "dt"), index = index[!has],
      origin = "user"))
  }
  cfg$parameters <- p
  cfg
}

# Results and messages --------------------------------------------------------------------------

# The result `mt` of .opal_bias_compute() as one table per block, a row for each deviation of the
# configuration, by name. `used` and `previous`: the adjustments of a refit and of the fit before.
.opal_bias_tables <- function(x, mt, used = NULL, previous = NULL) {
  elements <- .opal_names_context_v7(x)$elements
  table <- function(key, b, se, at_bound, ramp = NULL) {
    block <- .opal_bias_blocks_of(x)[[key]]
    if (!length(b)) return(NULL)
    e <- elements[[block$parameter]]
    place <- if (key == "recruitment") e[c("year", "step_in_year")] else e["age"]
    out <- data.frame(label = e$label, place,
                      estimate = as.numeric(x$fit$parameters[[block$parameter]]),
                      estimated = .opal_bias_estimated(x, block$parameter), se = se,
                      at_bound = seq_along(b) %in% at_bound,
                      bias_adjustment = if (is.null(used)) b else used[[block$vector]])
    if (!is.null(ramp)) out$ramp <- ramp
    if (!is.null(previous)) out$previous <- previous[[block$vector]]
    row.names(out) <- NULL
    out
  }
  list(recruitment = table("recruitment", mt$b_y, mt$se_y, mt$at_bound$rdev_y, mt$ramp_y),
       initial = table("initial", mt$b_a, mt$se_a, mt$at_bound$init_rdev_a))
}

# The `ramp` of a fit of the new engine with its breakpoints in model years, a step by the time at
# which it starts, as its tables have years; that of 0.2.0's engine stays in steps.
.opal_ramp_in_years <- function(x, ramp) {
  if (is.null(ramp) || !.opal_is_v7(x)) return(ramp)
  cfg <- x[["config"]]
  per_year <- if (.opal_deviations_by_year(cfg)) 1 else max(cfg$calendar$step_in_year)
  ramp$bias_years <- min(cfg$calendar$year) + (ramp$bias_years - 1) / per_year
  ramp
}

# The calls that take away what .opal_bias_refusals_v7() found.
.opal_bias_prior_advice <- function(x, estimated) {
  calls <- unlist(lapply(names(.opal_bias_blocks_of(x)), function(key) {
    block <- .opal_bias_blocks_of(x)[[key]]
    if (!any(estimated[[key]])) return(NULL)
    c(if (any(grepl("have the weight", .opal_bias_refusals_v7(x, block)))) sprintf(
        "cfg <- weights(cfg, \"%s\", lambda = 1)",
        c(recruitment = "recruitment", initial = "initial_recruitment")[[key]]),
      if (.opal_bias_has_prior_v7(x, block$parameter)) sprintf(
        "cfg <- priors(cfg, \"%s\", prior = \"none\")",
        .opal_deviation_vectors[[block$parameter]]))
  }))
  paste0("Set the model up again after ", paste(calls, collapse = "; "), ".")
}

# Under the legacy preset the density counts a shared deviation once for each step or age, so its
# standard deviation is not sigma_r.
.opal_inform_shared_sd <- function(x, fn) {
  if (!identical(.opal_setting(x[["config"]], "preset"), "legacy")) return(invisible())
  most <- max(0, unlist(lapply(.opal_bias_blocks_of(x), function(block) {
    count <- tabulate(as.integer(x$map[[block$parameter]]))
    if (length(count)) max(count)
  })))
  if (most < 2) return(invisible())
  .opal_inform("bias_adjust_shared_sd", sprintf(paste(
    "%s(): under the legacy preset a deviation that m steps or ages share counts m times, so its",
    "standard deviation is sigma_r / sqrt(m), here down to %s, and its bias adjustment at most",
    "1/m. Under the default preset it counts once and has sigma_r."), fn,
    format(signif(.opal_sigma_value(x) / sqrt(most), 3))))
}

# opal_setup() ---------------------------------------------------------------------------------

# Values of the bias adjustment that the model does not use: those of random effects, which need
# the full one (a ramp is for penalised fits), and those of deviations fixed at 0. `inputs` are
# the engine's; a value that is what the model takes anyway is not named.
.opal_setup_message_bias_unused <- function(cfg, inputs) {
  if (is.null(inputs)) return(invisible())
  rows <- cfg$parameters
  rows$estimate <- .opal_setup_effective_estimate(cfg, rows)
  # What the tables of the engine have, by the index of a deviation.
  takes <- list(rdev_est = data.frame(index = .opal_deviation_index(cfg, inputs$settlement$step),
                                      b = inputs$settlement$bias_adjustment),
                init_rdev_a = data.frame(index = inputs$initial_ages$age_class,
                                         b = inputs$initial_ages$bias_adjustment))
  text <- unlist(lapply(names(takes), function(name) {
    dev <- rows[rows$parameter == .opal_deviation_vectors[[name]], , drop = FALSE]
    dev <- dev[dev$index %in% takes[[name]]$index, , drop = FALSE]
    used <- takes[[name]]$b[match(dev$index, takes[[name]]$index)]
    setting <- .opal_deviation_bias[[.opal_deviation_vectors[[name]]]]
    given <- .opal_configured_bias(rows, dev, name)
    written <- dev$index %in% rows$index[rows$parameter == setting]
    # Random deviations without a density are refused, which says enough.
    without <- .opal_deviations_without_density(inputs, name, inputs$map[[name]],
                                                length(inputs$parameters[[name]]))
    differs <- written & abs(given - used) > 1e-8 & !(without & dev$estimate)
    noun <- .opal_deviation_noun[[.opal_deviation_vectors[[name]]]]
    random <- differs & dev$estimate
    fixed <- differs & !dev$estimate
    number <- function(x) format(signif(mean(x), 2))
    c(if (any(random)) sprintf(paste(
        "the %s deviations are random effects and have a bias adjustment of %s; the `%s` in the",
        "configuration (mean %s), such as a ramp, is for a penalised fit%s"), noun,
        number(used[random]), setting, number(given[random]),
        if (mean(given[random]) < mean(used[random])) {
          ". Unfished biomass (B0) is then higher than with the ramp"
        } else ""),
      if (any(fixed)) sprintf(paste(
        "%d %s deviation(s) are fixed at 0 and have no bias adjustment; the `%s` of these in the",
        "configuration (mean %s) has no effect"), sum(fixed), noun, setting, number(given[fixed])))
  }))
  if (length(text)) {
    .opal_inform("setup_bias_adjustment_unused",
                 sprintf("%s.", .opal_capitalise(paste(text, collapse = "; "))))
  }
  invisible()
}

# A weight on the deviations is another standard deviation, and the bias adjustment follows it
# (decided 2026-12-31). A weight of 0 leaves no density to integrate over. Under the legacy preset
# nothing changes.
.opal_setup_check_deviation_weight <- function(cfg, inputs, issue) {
  if (is.null(inputs)) return(invisible())
  weight <- vapply(stats::setNames(nm = names(.opal_deviation_vectors)),
                   .opal_deviation_lambda, 1, inputs = inputs)
  key <- c(rdev_est = "recruitment", init_rdev_a = "initial")
  legacy <- identical(.opal_setting(cfg, "preset"), "legacy")
  of_random <- function(f) Filter(function(name) f(name), intersect(names(weight), inputs$random))
  with_prior <- of_random(function(name) {
    # Under the default preset a prior beside a weight is refused by itself (setup_prior_random).
    (legacy || weight[[name]] == 0) &&
      .opal_deviations_have_prior(inputs, name, inputs$map[[name]])
  })
  if (length(with_prior) && !anyNA(inputs$map$log_sigma_r %||% 1)) {
    issue("setup_deviation_prior", .opal_capitalise(.opal_two_scales_text(
      stats::setNames(weight[with_prior], key[with_prior]))))
  }
  if (legacy) return(invisible())
  none <- of_random(function(name) {
    .opal_deviations_without_density(inputs, name, inputs$map[[name]],
                                     length(inputs$parameters[[name]]))
  })
  if (length(none)) {
    issue("setup_deviation_weight_zero", .opal_capitalise(.opal_no_density_text(key[none])))
  }
  estimated <- names(weight) %in% inputs$deviation_terms$parameter
  sigma_r <- exp(inputs$parameters$log_sigma_r[1L])
  # sigma_r is that of both, so it can take the place of a weight that both have.
  alone <- length(unique(weight[estimated])) == 1L
  for (name in names(weight)[estimated & !weight %in% c(0, 1)]) {
    sd <- format(signif(sigma_r / sqrt(weight[[name]]), 3))
    .opal_inform("setup_deviation_weight", paste0(sprintf(paste(
      "The weight (lambda) of %s on the %s deviations is the same as `sigma_r` = %s for them",
      "(%s / sqrt(%s)). The bias adjustment %s."),
      format(weight[[name]]), .opal_deviation_noun[[.opal_deviation_vectors[[name]]]], sd,
      format(signif(sigma_r, 3)), format(weight[[name]]),
      if (name %in% inputs$random) "follows it" else
        "of opal_bias_adjust() follows it, and values in the configuration are used as they are"),
      if (alone) sprintf(paste(
        " To set the standard deviation itself, use parameter_values(cfg, \"sigma_r\", init = %s)",
        "with a weight of 1."), sd) else ""))
  }
  invisible()
}
