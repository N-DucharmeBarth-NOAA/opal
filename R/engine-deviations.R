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

# M of `rdev = M z` (R33), with z the vector `rdev_est`. A fixed deviation keeps an entry, so
# that its value stands in one place, the parameter list. A step
# without a row of `recruitment_deviation` has no entry: its deviation is 0.
.opal_engine_deviation_map <- function(cfg, settlement, rows, map) {
  deviation <- rows[rows$parameter == "recruitment_deviation", , drop = FALSE]
  element <- .opal_deviation_element(map$rdev_est, nrow(deviation))
  at <- match(.opal_deviation_index(cfg, settlement$step), deviation$index)
  k <- which(!is.na(at))
  list(entries = .opal_data_frame(list(
         row = settlement$deviation[k], column = element[deviation$position[at[k]]],
         weight = rep(1, length(k))), length(k)))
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
# An estimate that is integrated out or sampled has the variance of its density
# (.opal_deviation_variance()). A penalised one varies less; its adjustment is the value in the
# configuration, which opal_bias_adjust() works out. A deviation fixed at 0 has none, and one fixed
# at another value keeps that of the configuration, as value and adjustment belong together.
#
# Under the legacy preset every element has the value of the configuration in a penalised fit, as in
# opal 0.2.0.
#
# `inputs` has the options and `deviation_terms`; `rows` are those of the parameters, and `map` is
# that of the configuration, not of a phase or of a point of a profile, which hold an element
# without changing its adjustment (R9).
.opal_deviation_bias_values <- function(cfg, inputs, rows, map, random = character(),
                                        sampled = FALSE) {
  legacy <- identical(.opal_setting(cfg, "preset"), "legacy")
  lapply(stats::setNames(nm = names(.opal_deviation_vectors)), function(name) {
    dev <- rows[rows$parameter == .opal_deviation_vectors[[name]], , drop = FALSE]
    b <- .opal_configured_bias(rows, dev, name)
    fixed <- if (is.null(map[[name]])) logical(nrow(dev)) else is.na(map[[name]])
    integrated <- sampled || name %in% random
    if (integrated || !legacy) b[fixed & dev$init %in% 0] <- 0
    if (integrated) {
      b[!fixed] <- .opal_deviation_variance(cfg, inputs, rows, map[[name]], name, nrow(dev))[!fixed]
    }
    b
  })
}

# The variance that the density gives each of the `n` elements of the vector `name`, with sigma_r^2
# as the unit. The density is that of the deviations, with its weight and count, and a normal prior
# of their own if they have one, so the variance is
#   1 / (lambda * count + (sigma_r / SD of the prior)^2)
# at the sigma_r of the configuration. 0 without any density: setup refuses such a model where that
# matters. Under the legacy preset a weight is not followed, as in opal 0.2.0, but one of 0 leaves
# the prior alone.
.opal_deviation_variance <- function(cfg, inputs, rows, map, name, n) {
  terms <- inputs$deviation_terms[inputs$deviation_terms$parameter == name, , drop = FALSE]
  element <- .opal_deviation_element(map, n)
  prior <- .opal_deviation_prior_precision(inputs, name, element)
  lambda <- .opal_deviation_lambda(inputs, name)
  if (identical(.opal_setting(cfg, "preset"), "legacy")) lambda <- ifelse(lambda == 0 & prior > 0, 0, 1)
  sigma_r <- rows$init[rows$parameter == "sigma_r"][1L]
  precision <- lambda * terms$count[match(element, terms$position)] + sigma_r^2 * prior
  ifelse(precision > 0, 1 / precision, 0)
}

# The weight of the density of the vector `name`.
.opal_deviation_lambda <- function(inputs, name) {
  switch(name, rdev_est = inputs$options$lambda_recruitment,
         init_rdev_a = inputs$options$lambda_initial_recruitment)
}

# The precision, 1 / SD^2, of the normal priors on the estimate of each element of the vector `name`,
# with their weights; `element` is .opal_deviation_element(). 0 without one.
.opal_deviation_prior_precision <- function(inputs, name, element) {
  p <- inputs$priors
  p <- p[p$parameter == name & p$use & p$distribution == "normal", , drop = FALSE]
  of <- element[p$position]
  each <- p$lambda * inputs$options$lambda_prior / p$par2^2
  vapply(element, function(e) sum(each[of == e]), 1)
}

# Whether an element of the vector `name` that `map` estimates has a prior that counts.
.opal_deviations_have_prior <- function(inputs, name, map) {
  p <- inputs$priors
  at <- p$position[p$parameter == name & p$use & p$lambda * inputs$options$lambda_prior != 0]
  length(at) > 0L && (is.null(map) || !all(is.na(map[at])))
}

# Whether one of the `n` elements of the vector `name` that `map` estimates has no density: a weight
# of 0 and no normal prior of its own. (No other prior has a known mean of exp(deviation) to
# correct for.)
.opal_deviations_without_density <- function(inputs, name, map, n) {
  if (.opal_deviation_lambda(inputs, name) != 0) return(FALSE)
  estimated <- if (is.null(map)) rep(TRUE, n) else !is.na(map)
  any(.opal_deviation_prior_precision(inputs, name, .opal_deviation_element(map, n))[estimated] == 0)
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

# Density ------------------------------------------------------------------------------

# The weighted term of the deviations `x`, `name` in the parameter list: independent normal
# with SD `sigma_r`. Under simulate() random deviations are drawn here, before the walk reads
# them.
.opal_deviation_term <- function(x, name, sigma_r, inputs, lambda) {
  terms <- inputs$deviation_terms
  terms <- terms[terms$parameter == name, , drop = FALSE]
  if (inherits(x, "simref")) {
    if (length(x)) {
      .opal_draw_deviations(x, name, sigma_r, terms, inputs, lambda)
    }
    return(0)
  }
  if (!nrow(terms) || lambda == 0) return(0)
  lambda * -sum(terms$count * RTMB::dnorm(x[terms$position], 0, sigma_r, log = TRUE))
}

# The priors of the `n` elements of the vector `name` as one normal density of each: its `mean` and
# `precision`, 1 / SD^2, 0 without a prior. Several on one estimate multiply, as those of a shared one
# do under the legacy preset. Of the logarithm where the priors are lognormal (`log`): there x^a times
# a lognormal density is another one. A prior with weight w is its density to the power w. Those of
# elements that the map fixes are constants and do not count. NULL for priors of other forms.
.opal_priors_as_normal <- function(inputs, name, n) {
  map <- inputs$map[[name]]
  p <- inputs$priors
  p <- p[p$parameter == name & p$use & p$lambda != 0 & inputs$options$lambda_prior != 0, ,
         drop = FALSE]
  if (!is.null(map)) p <- p[!is.na(map[p$position]), , drop = FALSE]
  none <- list(mean = numeric(n), precision = numeric(n), log = FALSE)
  if (!NROW(p)) return(none)
  form <- unique(p$distribution)
  if (length(form) > 1L || !form %in% c("normal", "lognormal")) return(NULL)
  weight <- p$lambda * inputs$options$lambda_prior
  element <- .opal_deviation_element(map, n)
  total <- function(x) vapply(element, function(e) sum(x[element[p$position] == e]), 1)
  precision <- total(weight / p$par2^2)
  # exp(u) has the density of a lognormal times exp(u) as a function of u.
  slope <- total(weight * p$par1 / p$par2^2) + if (form == "lognormal") 1 - total(weight) else 0
  list(mean = ifelse(precision > 0, slope / precision, 0), precision = precision,
       log = form == "lognormal")
}

# Draws a vector of random effects `x`, a `simref` of RTMB: each estimate once, normal with `mean`
# and `sd` (of its logarithm with `log`), and the same value for all elements that share it. An
# element that the map fixes keeps the value of the object, which may have been built at others
# than the configuration's.
.opal_draw_estimates <- function(x, map, mean, sd, log = FALSE) {
  # do.call(): RTMB's method looks the index up by name, outside this frame.
  set <- function(at, value) if (length(at)) do.call(`[<-`, list(x, at, value = value))
  n <- length(x)
  fixed <- which(is.na(map))
  set(fixed, as.numeric(x$getOrig(fixed)))
  element <- .opal_deviation_element(map, n)
  first <- setdiff(which(element == seq_len(n)), fixed)
  if (!length(first)) return(invisible())
  value <- stats::rnorm(length(first), mean[first], sd[first])
  if (log) value <- exp(value)
  set(first, value)
  others <- setdiff(which(element != seq_len(n)), fixed)
  set(others, value[match(element[others], first)])
  invisible()
}

# Draws the random deviations `x` from their whole density: that with SD `sigma_r`, by its weight and
# count, times normal priors of their own.
.opal_draw_deviations <- function(x, name, sigma_r, terms, inputs, lambda) {
  n <- length(x)
  map <- inputs$map[[name]]
  prior <- .opal_priors_as_normal(inputs, name, n)
  if (is.null(prior) || prior$log) {
    stop("simulate() cannot draw '", name, "': a prior of these random effects is not normal, and ",
         "the product of it and the density of the deviations is no distribution to draw from.",
         call. = FALSE)
  }
  count <- terms$count[match(.opal_deviation_element(map, n), terms$position)]
  precision <- lambda * count / sigma_r^2 + prior$precision
  # Not those that the map fixes, which are not drawn.
  without <- precision %in% 0 & (if (is.null(map)) TRUE else !is.na(map))
  if (any(without)) {
    warning("The deviations '", name, "' are simulated without their weight (lambda) of 0.",
            call. = FALSE)
    precision[without] <- count[without] / sigma_r^2
  }
  .opal_draw_estimates(x, map, prior$mean * prior$precision / precision, 1 / sqrt(precision))
}

# `parameters` with the random effects that are no deviations drawn, where simulate() has any: their
# only density is their prior.
.opal_draw_from_priors <- function(parameters, inputs) {
  random <- vapply(parameters, inherits, NA, what = "simref")
  for (name in setdiff(names(parameters)[random], names(.opal_deviation_vectors))) {
    x <- parameters[[name]]
    n <- length(x)
    map <- inputs$map[[name]]
    prior <- .opal_priors_as_normal(inputs, name, n)
    estimated <- if (is.null(map)) rep(TRUE, n) else !is.na(map)
    if (is.null(prior)) {
      stop("simulate() cannot draw the random effects '", name, "': it draws from normal and ",
           "lognormal priors, and theirs are of another form.", call. = FALSE)
    }
    if (any(prior$precision[estimated] == 0)) {
      stop("simulate() cannot draw the random effects '", name, "': some have no prior, so they ",
           "have no density to draw from.", call. = FALSE)
    }
    # RTMB looks for a variable with the name of the vector: it puts the values there and returns them.
    frame <- environment()
    assign(name, x, envir = frame)
    .opal_draw_estimates(x, map, prior$mean, 1 / sqrt(prior$precision), prior$log)
    parameters[[name]] <- get(name, envir = frame)
  }
  parameters
}
