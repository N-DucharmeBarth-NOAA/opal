# Recruitment and initial-age deviations (#361) ------------------------------------------
#
# dev/ENGINE-SPEC.md section 7. The configuration says which deviation each settlement event
# and each initial age class takes, and which of them are estimated, fixed or shared. This file
# makes the tables that say so to the engine, and has the density of the deviations.
#
# `rdev_est` and `init_rdev_a` have one element per row of `parameters`, as every parameter.
# Elements that share a value are one estimate: the engine reads the first of them.

# The parameter in the configuration of each block of deviations.
.opal_deviation_vectors <- c(rdev_est = "recruitment_deviation",
                             init_rdev_a = "initial_deviation")

# For each of `n` elements the one that the engine reads: the first of those that share its
# estimate in `map` (NULL: none is fixed or shared).
.opal_deviation_element <- function(map, n) {
  element <- seq_len(n)
  shared <- which(!is.na(map))
  element[shared] <- shared[match(map[shared], map[shared])]
  element
}

# The `index` of the rows of recruitment deviations that each of the steps `step` takes: the
# step, or the number of its model year (R34).
.opal_deviation_index <- function(cfg, step) {
  if (!identical(cfg$recruitment$deviations[1L], "per_year")) return(step)
  year <- cfg$calendar$year
  match(year[match(step, cfg$calendar$step)], unique(year))
}

# M and r0 of `rdev = r0 + M z` (R33), with z the vector `rdev_est`. A fixed deviation keeps
# an entry, so that its value stands in one place, the parameter list, and `r0` is 0. A step
# without a row of `recruitment_deviation` has no entry: its deviation is 0.
.opal_engine_deviation_map <- function(cfg, settlement, rows, map) {
  deviation <- rows[rows$parameter == "recruitment_deviation", , drop = FALSE]
  element <- .opal_deviation_element(map$rdev_est, nrow(deviation))
  at <- match(.opal_deviation_index(cfg, settlement$step), deviation$index)
  k <- which(!is.na(at))
  list(entries = .opal_data_frame(list(
         row = settlement$deviation[k], column = element[deviation$position[at[k]]],
         weight = rep(1, length(k))), length(k)),
       r0 = rep(0, nrow(settlement)))
}

# The elements that the density of the deviations counts and how often each (`count`). An
# estimated one counts once, also when several events or ages share it, and a fixed one not at
# all. opal 0.2.0 counts every element, and so does the legacy preset (R36): the objective of an
# imported model must stay what it was. This table is all that the two presets differ in here;
# the engine and simulate() only read it.
.opal_engine_deviation_terms <- function(cfg, rows, map) {
  every <- identical(.opal_setting(cfg, "preset"), "legacy")
  terms <- lapply(names(.opal_deviation_vectors), function(name) {
    n <- sum(rows$parameter == .opal_deviation_vectors[[name]])
    element <- .opal_deviation_element(map[[name]], n)
    fixed <- if (is.null(map[[name]])) logical(n) else is.na(map[[name]])
    k <- which(element == seq_len(n) & (every | !fixed))
    count <- if (every) tabulate(element, n)[k] else rep(1L, length(k))
    .opal_data_frame(list(parameter = rep(name, length(k)), position = k, count = count),
                     length(k))
  })
  do.call(rbind, terms)
}

# Bias adjustment ------------------------------------------------------------------------

# The bias adjustment b of every element of the deviations, by vector, for one way of estimating
# (R35): `random`, the names of the vectors that are integrated out, and `sampled`, whether MCMC
# draws all that is estimated. The engine multiplies recruits by exp(rdev - b sigma_r^2 / 2), and
# the mean of that is 1 when b sigma_r^2 is the variance of rdev.
#
# An estimate that is integrated out or sampled has the variance of its density: with sigma_r^2 as
# the unit 1 / (lambda * count). With a weight of 0 a normal prior of its own can be its density,
# which then has the SD of that prior. A penalised one varies less; its adjustment is the value in the
# configuration, which opal_bias_adjust() works out. A deviation fixed at 0 has none, and one fixed
# at another value keeps that of the configuration, as value and adjustment belong together.
#
# The legacy preset has the rules of opal 0.2.0 where it can: a weight does not count, and in a
# penalised fit every element has the value of the configuration.
#
# `inputs` has the options and `deviation_terms`; `rows` are those of the parameters, and `map` is
# that of the configuration, not of a phase or of a point of a profile, which hold an element
# without changing its adjustment (R9).
.opal_deviation_bias_values <- function(cfg, inputs, rows, map, random = character(),
                                        sampled = FALSE) {
  legacy <- identical(.opal_setting(cfg, "preset"), "legacy")
  weight <- c(rdev_est = inputs$options$lambda_recruitment,
              init_rdev_a = inputs$options$lambda_initial_recruitment)
  out <- lapply(stats::setNames(nm = names(.opal_deviation_vectors)), function(name) {
    dev <- rows[rows$parameter == .opal_deviation_vectors[[name]], , drop = FALSE]
    b <- .opal_configured_bias(rows, dev, name)
    fixed <- if (is.null(map[[name]])) logical(nrow(dev)) else is.na(map[[name]])
    integrated <- sampled || name %in% random
    if (integrated || !legacy) b[fixed & dev$init %in% 0] <- 0
    if (!integrated) return(b)
    terms <- inputs$deviation_terms[inputs$deviation_terms$parameter == name, , drop = FALSE]
    element <- .opal_deviation_element(map[[name]], nrow(dev))
    count <- terms$count[match(element, terms$position)]
    lambda <- if (legacy) 1 else weight[[name]]
    b[!fixed] <- if (lambda != 0) {
      1 / (lambda * count[!fixed])
    } else {
      # Without any density there is no variance to correct for; setup refuses such a model.
      sigma_r <- rows$init[rows$parameter == "sigma_r"][1L]
      own <- .opal_deviation_prior_sd(inputs, name, map[[name]], nrow(dev))[!fixed]
      ifelse(is.na(own), 0, (own / sigma_r)^2)
    }
    b
  })
  out
}

# The SD of the normal prior that each of the `n` elements of the vector `name` has of its own, or
# the first of those that share its estimate; NA without one. With the weights of the prior.
.opal_deviation_prior_sd <- function(inputs, name, map, n) {
  p <- inputs$priors
  p <- p[p$parameter == name & p$use & p$distribution == "normal", , drop = FALSE]
  k <- match(.opal_deviation_element(map, n), p$position)
  weight <- p$lambda[k] * inputs$options$lambda_prior
  ifelse(weight > 0, p$par2[k] / sqrt(weight), NA_real_)
}

# Whether one of the `n` elements of the vector `name` that `map` estimates has no density: a weight
# of 0 and no normal prior of its own. (No other prior has a known mean of exp(deviation) to
# correct for.)
.opal_deviations_without_density <- function(inputs, name, map, n) {
  lambda <- c(rdev_est = inputs$options$lambda_recruitment,
              init_rdev_a = inputs$options$lambda_initial_recruitment)[[name]]
  if (lambda != 0) return(FALSE)
  estimated <- if (is.null(map)) rep(TRUE, n) else !is.na(map)
  anyNA(.opal_deviation_prior_sd(inputs, name, map, n)[estimated])
}

# The adjustments that the configuration gives the deviations `dev`, rows of `name`: without a row
# 1 for recruitment and 0 for the initial ages, as in opal 0.2.0 (#358).
.opal_configured_bias <- function(rows, dev, name) {
  parameter <- .opal_deviation_bias[[.opal_deviation_vectors[[name]]]]
  bias <- rows[rows$parameter == parameter, , drop = FALSE]
  b <- bias$init[match(dev$index, bias$index)]
  b[is.na(b)] <- if (name == "rdev_est") 1 else 0
  b
}

# `inputs` with the bias adjustments `b` (.opal_deviation_bias_values()) in the tables that the
# engine reads: of each settlement event and of each initial age class. Each has that of its own
# row, also where several share an estimate: a ramp can have several values there.
.opal_with_bias <- function(cfg, inputs, rows, b) {
  index <- rows$index[rows$parameter == "recruitment_deviation"]
  at <- match(.opal_deviation_index(cfg, inputs$settlement$step), index)
  # An event without a deviation has no variance.
  inputs$settlement$bias_adjustment <- ifelse(is.na(at), 0, b$rdev_est[at])
  inputs$initial_ages$bias_adjustment <- b$init_rdev_a
  inputs
}

# What the object `x` holds of the engine's inputs, with the bias adjustments of its configuration
# for a way of estimating: the one place that says which b applies.
.opal_inputs_for <- function(x, random = x$random, sampled = FALSE) {
  cfg <- x[["config"]]
  inputs <- x[["engine_inputs"]]
  rows <- .opal_engine_parameter_rows(cfg, inputs$versions)
  map <- .opal_configured_map(x, rows)
  .opal_with_bias(cfg, inputs, rows,
                  .opal_deviation_bias_values(cfg, inputs, rows, map, random, sampled))
}

# Scale under MCMC (#351) ----------------------------------------------------------------

# The scale on which opal_mcmc() samples the estimated deviations: "natural", as in a fit, or
# "standard", in units of sigma_r. This is the one switch; the draws are stored on the natural
# scale either way, so nothing else depends on it.
.opal_sampled_deviation_scale <- function() "natural"

# The `parameters` of a tape with the deviations on their natural scale, and the log of the
# Jacobian that the change of scale adds to the log density.
.opal_natural_deviations <- function(parameters, inputs) {
  same <- list(parameters = parameters, log_jacobian = 0)
  if (!identical(inputs$options$deviation_scale, "standard")) return(same)
  log_jacobian <- 0
  for (name in names(.opal_deviation_vectors)) {
    n <- length(parameters[[name]])
    if (!n) next
    map <- inputs$map[[name]] %||% factor(seq_len(n))
    # A fixed deviation keeps its value.
    sampled <- as.numeric(!is.na(map))
    parameters[[name]] <- parameters[[name]] *
      (1 - sampled + sampled * exp(parameters$log_sigma_r))
    log_jacobian <- log_jacobian + nlevels(droplevels(map)) * parameters$log_sigma_r
  }
  list(parameters = parameters, log_jacobian = log_jacobian)
}

# `par`, the named vector of a tape, with the deviations from the natural scale to that of the
# option (`to` "standard") or back; `log_sigma_r` is its value where it is fixed.
.opal_rescale_deviations <- function(par, log_sigma_r, to) {
  name <- sub("\\[[0-9]+\\]$", "", names(par))
  if (any(name == "log_sigma_r")) log_sigma_r <- par[[which(name == "log_sigma_r")]]
  k <- name %in% names(.opal_deviation_vectors)
  par[k] <- par[k] * exp(if (to == "standard") -log_sigma_r else log_sigma_r)
  par
}

# Density ------------------------------------------------------------------------------

# The weighted term of the deviations `x`, `name` in the parameter list: independent normal
# with SD `sigma_r`. Under simulate() random deviations are drawn here, before the walk reads
# them.
.opal_deviation_term <- function(x, name, sigma_r, inputs, lambda) {
  terms <- inputs$deviation_terms
  terms <- terms[terms$parameter == name, , drop = FALSE]
  if (inherits(x, "simref")) {
    if (length(x)) .opal_draw_deviations(x, name, sigma_r, terms, inputs$map[[name]], lambda)
    return(0)
  }
  if (!nrow(terms) || lambda == 0) return(0)
  lambda * -sum(terms$count * RTMB::dnorm(x[terms$position], 0, sigma_r, log = TRUE))
}

# Draws the random deviations `x`, a `simref` of RTMB: each estimate once, with the SD that its
# weight and count in the density give, and the same value for all elements that share it. An
# element that the map fixes keeps the value of the object, which may have been built at others
# than the configuration's.
.opal_draw_deviations <- function(x, name, sigma_r, terms, map, lambda) {
  if (lambda == 0) {
    warning("The deviations '", name, "' are simulated without their weight (lambda) of 0.",
            call. = FALSE)
  }
  # do.call(): RTMB's method looks the index up by name, outside this frame.
  set <- function(at, value) if (length(at)) do.call(`[<-`, list(x, at, value = value))
  n <- length(x)
  fixed <- which(is.na(map))
  set(fixed, as.numeric(x$getOrig(fixed)))
  element <- .opal_deviation_element(map, n)
  first <- setdiff(which(element == seq_len(n)), fixed)
  if (!length(first)) return(invisible())
  count <- terms$count[match(first, terms$position)]
  drawn <- x[first]
  RTMB::dnorm(drawn, 0, sigma_r / sqrt(.opal_drawn_lambda(lambda) * count), log = TRUE)
  others <- setdiff(which(element != seq_len(n)), fixed)
  set(others, drawn$value[match(element[others], first)])
  invisible()
}
