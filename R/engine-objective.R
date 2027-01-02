# The objective of the new engine (#300) ------------------------------------------------
#
# dev/ENGINE-SPEC.md section 6. .opal_engine_objective() is the sum of seven terms, each
# minus a log density or a penalty, times its weight (lambda): the deviations of recruitment
# and of the initial ages, priors, penalties, indices, and length and weight compositions
# (R/engine-likelihood.R). A weight of 0 gives 0, also for a term that is infinite.
#
# Sources
# * Index: opal 0.2.0 (get_cpue_like()), from Darcy Webber's package sbt.
# * Priors: opal 0.2.0 (evaluate_priors()), from sbt.
# * Deviations: normal with SD sigma_r; their bias adjustment (Methot and Taylor 2011) is in
#   the walk, not here.

# Minus the log densities of normal data times `lambda`. As a function of the data, lambda
# times the log density of a normal is that of one with SD / sqrt(lambda), so data are
# simulated, and residuals taken, with that SD (R7). A lambda of 0 is simulated as 1; the caller
# warns.
.opal_normal_terms <- function(x, mean, sd, lambda) {
  if (inherits(x, "simref")) {
    RTMB::dnorm(x, mean, sd / sqrt(.opal_drawn_lambda(lambda)), log = TRUE)
    return(rep(0, length(lambda)))
  }
  if (inherits(x, "osa")) {
    sd <- sd / sqrt(.opal_drawn_lambda(lambda))
    return(-(lambda != 0) * RTMB::dnorm(x, mean, sd, log = TRUE))
  }
  .opal_weight_likelihood(-RTMB::dnorm(x, mean, sd, log = TRUE), lambda)
}

.opal_drawn_lambda <- function(lambda) ifelse(lambda == 0, 1, lambda)

# Indices ------------------------------------------------------------------------------

# The log prediction and the SD of each row of `index_records`; `vulnerable` is the walk's.
# Under `catchability_unit` "centred" the log of the mean prediction of the rows of an index
# that use one version of catchability is taken off before q is added (R37); two indices that
# share a version are centred apart. Under "uncentred" hyperstability is relative to `unfished`,
# what the index would see of the unfished stock, one number for each index (R37):
#   log(unfished) + omega * log(vulnerable / unfished).
.opal_index_expected <- function(vulnerable, parameters, inputs, unfished = NULL) {
  "[<-" <- ADoverload("[<-")
  r <- inputs$index_records
  # The value of a parameter by row, `none` for the rows that have no such parameter.
  value <- function(name, at, none, f = exp) {
    out <- rep(none, nrow(r))
    k <- which(!is.na(at))
    if (length(k)) out[k] <- f(parameters[[name]][at[k]])
    out
  }
  creep <- value("cpue_creep", r$creep, 0, identity)
  omega <- value("log_cpue_omega", r$hyperstability, 1)
  tau <- value("log_cpue_tau", r$extra_sd, 0)
  log_pred <- log(1 + creep * r$creep_step) + omega * log(vulnerable)
  unit <- inputs$options$catchability_unit
  if (!isTRUE(unit %in% c("centred", "uncentred"))) {
    stop("internal: the option catchability_unit is missing or unknown.", call. = FALSE)
  }
  power <- which(!is.na(r$hyperstability))
  if (unit == "uncentred" && length(power)) {
    if (length(unfished) != nrow(r)) {
      stop("internal: hyperstability needs what the index sees of the unfished stock.",
           call. = FALSE)
    }
    # Written like this it is exactly 0 where omega is 1.
    log_pred[power] <- log_pred[power] + (1 - omega[power]) * log(unfished[power])
  }
  group <- .opal_key(r$index, r$catchability)
  for (g in unique(group)) {
    k <- which(group == g)
    log_q <- .opal_engine_version_values(r$catchability[k[1L]], parameters, inputs)$par$log_cpue_q
    if (unit == "centred") log_pred[k] <- log_pred[k] - log(mean(exp(log_pred[k])))
    log_pred[k] <- log_pred[k] + log_q
  }
  list(mean = log_pred, sd = sqrt(r$sd_log^2 + tau^2))
}

# The weighted term of each row of `index_records`; `index_obs` is marked by the objective.
.opal_index_terms <- function(index_obs, vulnerable, parameters, inputs, unfished = NULL) {
  r <- inputs$index_records
  if (!nrow(r)) return(0)
  if (inherits(index_obs, "simref") && any(r$lambda == 0)) {
    warning("Index values are simulated without the weight (lambda) of 0 of ",
            .opal_enumerate(r$index[r$lambda == 0], 10L), ".", call. = FALSE)
  }
  expected <- .opal_index_expected(vulnerable, parameters, inputs, unfished)
  # Residuals: .opal_predict_index() gives RTMB the shifted observations.
  shift <- if (inherits(index_obs, "osa")) .opal_index_shift else 0
  .opal_normal_terms(index_obs[r$obs], expected$mean + shift, expected$sd, r$lambda)
}

# The residuals of the indices of a model at `parameters`, fixed and random, with the SD that
# the weight implies: exact without random effects, else RTMB's predictions
# (.opal_predict_index()). `indices` is the configuration's table, whose rows
# `index_records$row` names; `objective` is that of .opal_engine_object(). `informs`: for
# each row why it has no residual but only informs a catchability, or "" (.opal_catchability_reason()).
.opal_index_residuals <- function(inputs, parameters, indices, fleets = NULL, years = NULL,
                                  objective = .opal_engine_objective,
                                  informs = .opal_catchability_reason(inputs),
                                  clock = NULL) {
  r <- inputs$index_records
  walk <- .opal_engine(parameters, inputs)
  expected <- .opal_index_expected(walk$vulnerable, parameters, inputs, walk$vulnerable_unfished)
  d <- indices[r$row, , drop = FALSE]
  chosen <- (is.null(fleets) | d$fleet %in% fleets) & (is.null(years) | d$year %in% years)
  observed <- inputs$index_obs[r$obs]
  reason <- ifelse(r$lambda == 0, "lambda = 0", ifelse(chosen, "", "not calculated"))
  first <- informs != ""
  reason[first] <- informs[first]
  k <- which(reason == "")
  z <- rep(NA_real_, nrow(r))
  if (length(inputs$random) && length(k)) {
    k <- k[order(r$obs[k])]
    q <- .opal_with_tape_settings({
      object <- .opal_engine_object(inputs, objective, parameters, silent = TRUE)
      object$env$opal_clock <- clock
      .opal_predict_index(object, r$obs[k], r$obs[reason == "not calculated" | first],
                          (expected$sd / sqrt(r$lambda))[k], r$obs[first])
    })
    z[k] <- q$residual
    reason[k] <- q$reason
  } else {
    z[k] <- ((observed - expected$mean) / expected$sd * sqrt(r$lambda))[k]
    reason[k[!is.finite(z[k])]] <- .opal_reason$nonfinite
  }
  z[reason != ""] <- NA
  data.frame(index = r$index, fleet = d$fleet, year = d$year, observed = exp(observed),
             predicted = exp(expected$mean), residual = z, include = reason == "",
             reason = reason)
}

# Which rows of `index_records` only inform a catchability that is a random effect without a prior
# (#444): the first value that counts of each. Before it the catchability can be anything, so the
# value has no predictive distribution, and until it is known the density of any other value has no
# finite integral either. Given it, the integral over the catchability is the same constant
# whatever the value is. So it has no residual and is given to all the others, also to those
# before it, which changes none of them. A prior at the positions `weak` counts as none.
.opal_informs_catchability <- function(inputs, weak = integer()) {
  .opal_catchability_reason(inputs, weak) != ""
}

# The same as the reason why these values have no residual, "" for the others.
.opal_catchability_reason <- function(inputs, weak = integer()) {
  name <- "log_cpue_q"
  r <- inputs$index_records
  out <- rep("", nrow(r))
  if (!name %in% inputs$random) return(out)
  position <- .opal_catchability_position(inputs)
  size <- length(inputs$parameters[[name]])
  map <- inputs$map[[name]]
  level <- if (is.null(map)) seq_len(size) else as.integer(map)
  p <- inputs$priors
  counts <- p$parameter == name & p$use & p$lambda != 0 & inputs$options$lambda_prior != 0
  known <- level[setdiff(p$position[counts], weak)]
  level <- level[position]
  k <- which(r$lambda != 0 & !is.na(level) & !level %in% known)
  k <- k[order(r$obs[k])]
  first <- k[!duplicated(level[k])]
  out[first] <- ifelse(tabulate(match(level[k], level[first]), length(first)) == 1L, .opal_reason$only,
                       .opal_reason$catchability)
  out
}

# The position in `log_cpue_q` of each row of `index_records`.
.opal_catchability_position <- function(inputs) {
  v <- inputs$version_values
  v <- v[v$parameter == "log_cpue_q", , drop = FALSE]
  v$position[match(inputs$index_records$catchability, v$version)]
}

# Deviations ---------------------------------------------------------------------------

# The weighted term of the deviations `x`, `name` in the parameter list: independent normal
# with SD `sigma_r`. It counts every element, also fixed and shared ones, as opal 0.2.0; #361
# changes that (R33). Under simulate() random deviations are drawn here, before the walk reads
# them, and those that the map fixes keep their values.
.opal_deviation_term <- function(x, name, sigma_r, inputs, lambda) {
  if (!length(x)) return(0)
  if (inherits(x, "simref")) {
    if (lambda == 0) {
      warning("The deviations '", name, "' are simulated without their weight (lambda) of 0.",
              call. = FALSE)
    }
    map <- inputs$map[[name]]
    if (anyDuplicated(map[!is.na(map)])) {
      stop("simulate() cannot draw the deviations '", name, "': some share one value.",
           call. = FALSE)
    }
    # The values of the object, which may have been built at others than the configuration's.
    fixed <- which(is.na(map))
    fixed <- list(index = fixed, value = as.numeric(x$getOrig(fixed)))
    get_recruitment_prior(x, sigma_r / sqrt(.opal_drawn_lambda(lambda)), fixed)
    return(0)
  }
  if (lambda == 0) 0 else lambda * get_recruitment_prior(x, sigma_r)
}

# Priors -------------------------------------------------------------------------------

# The log density of a prior at `x`, on the scale on which the parameter is estimated, without
# a Jacobian. `student` has 3 degrees of freedom, `beta` a mean and a precision.
.opal_prior_density <- function(distribution, x, par1, par2) {
  switch(distribution,
    normal = RTMB::dnorm(x, par1, par2, log = TRUE),
    student = RTMB::dt((x - par1) / par2, 3, log = TRUE) - log(par2),
    lognormal = RTMB::dlnorm(x, par1, par2, log = TRUE),
    beta = RTMB::dbeta(x, par1 * par2, (1 - par1) * par2, log = TRUE),
    stop("internal: no prior '", distribution, "'."))
}

# The weighted term of the table `priors`.
.opal_prior_term <- function(parameters, priors, lambda) {
  k <- which(priors$use & priors$lambda != 0)
  if (!length(k) || lambda == 0) return(0)
  term <- lapply(split(k, .opal_key(priors$parameter[k], priors$distribution[k])), function(k) {
    x <- parameters[[priors$parameter[k[1L]]]]
    if (inherits(x, "simref")) {
      stop("simulate() cannot draw '", priors$parameter[k[1L]], "', random effects that have a ",
           "prior: two densities do not say which one to draw from.", call. = FALSE)
    }
    sum(priors$lambda[k] * .opal_prior_density(priors$distribution[k[1L]], x[priors$position[k]],
                                               priors$par1[k], priors$par2[k]))
  })
  -lambda * Reduce(`+`, term)
}

# The sum ------------------------------------------------------------------------------

# The seven weighted terms. The deviations come first: simulate() draws them where their
# density is evaluated, and the walk needs them. The observations are marked here, once each.
# RTMB finds what it simulates by its name in a running function, so `rdev_est`, `init_rdev_a`,
# `index_obs` and `comp_obs` have to be variables here. `walk` is the value of .opal_engine()
# at `parameters` where the caller has it (the numeric pass). With `inputs$outputs` the
# quantities that the table `outputs` asks for are reported too (R45).
.opal_engine_terms <- function(parameters, inputs, walk = NULL) {
  o <- inputs$options
  sigma_r <- exp(parameters$log_sigma_r)
  rdev_est <- parameters$rdev_est
  init_rdev_a <- parameters$init_rdev_a
  recruitment <- .opal_deviation_term(rdev_est, "rdev_est", sigma_r, inputs,
                                      o$lambda_recruitment)
  initial <- .opal_deviation_term(init_rdev_a, "init_rdev_a", sigma_r, inputs,
                                  o$lambda_initial_recruitment)
  prior <- .opal_prior_term(parameters, inputs$priors, o$lambda_prior)
  index_obs <- inputs$index_obs
  index_obs <- OBS(index_obs)
  comp_obs <- inputs$comp_obs
  comp_obs <- OBS(comp_obs)
  if (is.null(walk)) {
    walk <- .opal_engine(parameters, inputs)
    .opal_adreport_outputs(walk, inputs)
  }
  .opal_sum_terms(walk, index_obs, comp_obs, parameters, inputs,
                  list(recruitment = recruitment, initial_recruitment = initial, prior = prior))
}

# The other four terms after `terms`. `walk$penalty` includes that of the initial state.
.opal_sum_terms <- function(walk, index_obs, comp_obs, parameters, inputs, terms) {
  lambda <- inputs$options$lambda_penalty
  terms$penalty <- if (lambda == 0) 0 else lambda * walk$penalty
  terms$index <- sum(.opal_index_terms(index_obs, walk$vulnerable, parameters, inputs,
                                       walk$vulnerable_unfished))
  compositions <- .opal_composition_terms(comp_obs, walk, parameters, inputs)
  type <- inputs$composition_records$type
  for (name in c("length", "weight")) {
    terms[[paste0(name, "_composition")]] <- if (any(type == name)) {
      sum(compositions[type == name])
    } else {
      0
    }
  }
  terms
}

.opal_engine_objective <- function(parameters, inputs) {
  objective_terms <- .opal_engine_terms(parameters, inputs)
  REPORT(objective_terms)
  Reduce(`+`, objective_terms)
}
