# Recruitment bias adjustment by estimation mode (#359) -------------------------------
#
# Methot and Taylor (2011): deviations that are integrated out or sampled need a
# bias adjustment b = 1 (1/m for one that m elements share); deviations
# estimated as penalised fixed effects need
# b_y = 1 - SE(rdev_y)^2 / sigma_R^2. The values are only changed by
# opal_bias_adjust(), which the user calls; everywhere else opal says which
# value the data hold.

# The deviation blocks of a model and the bias adjustment vector of each.
# An absent `bias_adj_y` is 1 and an absent `init_bias_adj_a` is 0, as in the
# engine (R/model.R, get_initial_numbers()). `setting` is their name in a configuration.
.opal_bias_blocks <- list(
  recruitment = list(parameter = "rdev_y", vector = "bias_adj_y", absent = 1, lambda = "rec",
                     unit = "steps", setting = "recruitment_bias_adjustment"),
  initial = list(parameter = "init_rdev_a", vector = "init_bias_adj_a", absent = 0,
                 lambda = "init_rec", unit = "initial ages",
                 setting = "initial_bias_adjustment"))

# The blocks with the names of the engine of `x`. On the new engine the vectors `bias_adj_y` and
# `init_bias_adj_a` below are values in the rows of the configuration: R/bias-adjustment-v7.R has
# what differs there.
.opal_bias_blocks_of <- function(x) {
  blocks <- .opal_bias_blocks
  if (.opal_is_v7(x)) {
    blocks$recruitment$parameter <- "rdev_est"
    blocks$recruitment$lambda <- "lambda_recruitment"
    blocks$initial$lambda <- "lambda_initial_recruitment"
  }
  blocks
}

# The weight of the density of a block.
.opal_bias_lambda <- function(x, block) {
  if (.opal_is_v7(x)) return(x[["engine_inputs"]]$options[[block$lambda]])
  get_lambdas(.opal_data_of(x))[[block$lambda]]
}

# Which elements of a parameter the map estimates.
.opal_bias_estimated <- function(x, parameter) {
  value <- x$parameters[[parameter]]
  if (is.null(value)) return(logical())
  map <- x$map[[parameter]]
  if (is.null(map)) rep(TRUE, length(value)) else !is.na(as.integer(map))
}

# The bias adjustment the model uses, one per element of the parameter.
.opal_bias_values <- function(x, block) {
  if (.opal_is_v7(x)) return(.opal_object_bias(x)[[block$parameter]])
  n <- length(x$parameters[[block$parameter]])
  value <- .opal_data_of(x)[[block$vector]]
  if (is.null(value)) rep(block$absent, n) else as.numeric(value)[seq_len(n)]
}

# Methot-Taylor values and ramp --------------------------------------------------------

# SS3's five-parameter ramp (Methot and Taylor 2011; Methot and Wetzel 2013)
# fitted by least squares to `b` at steps `step`. r4ss::SS_fitbiasramp() does
# this step for SS3 output; this is opal's own code.
# For given breakpoints the maximum has a closed form, so only the four
# breakpoints are searched: the first one and three non-negative widths.
# Deterministic: fixed starts, no random numbers.
.opal_bias_ramp_shape <- function(steps, bias_years) {
  get_bias_adj_vector(steps, TRUE, bias_years, 1)
}

# `top`: the largest value that b can have.
.opal_fit_bias_ramp <- function(b, step, n_step, top = 1) {
  breaks <- function(p) cumsum(c(p[1], abs(p[-1])))
  solve_max <- function(shape) {
    ss <- sum(shape^2)
    if (ss > 0) min(max(sum(b * shape) / ss, 0), top) else 0
  }
  loss <- function(p) {
    shape <- .opal_bias_ramp_shape(step, breaks(p))
    sum((b - solve_max(shape) * shape)^2)
  }
  lo <- min(step)
  span <- max(max(step) - lo, 1)
  starts <- list()
  for (first in c(-0.5, 0, 0.2, 0.5)) {
    for (up in c(0.05, 0.25, 0.6, 1)) {
      for (flat in c(0.05, 0.3, 0.7)) {
        starts[[length(starts) + 1L]] <- c(lo + first * span, up * span, flat * span, 0.02 * span)
      }
    }
  }
  value <- vapply(starts, loss, numeric(1))
  best <- list(par = starts[[which.min(value)]], value = min(value))
  for (i in utils::head(order(value), 6L)) {
    p <- starts[[i]]
    # Restarting Nelder-Mead frees it from a collapsed simplex.
    for (k in 1:3) {
      o <- stats::optim(p, loss, control = list(maxit = 2000L, reltol = 1e-12,
                                                parscale = rep(span / 10, 4L)))
      p <- o$par
    }
    if (o$value < best$value) best <- list(par = o$par, value = o$value)
  }
  bias_years <- breaks(best$par)
  max_bias_adj <- solve_max(.opal_bias_ramp_shape(step, bias_years))
  list(ramp = list(bias_years = bias_years, max_bias_adj = max_bias_adj),
       values = max_bias_adj * .opal_bias_ramp_shape(seq_len(n_step), bias_years))
}

# The random effects with estimated elements: a fit with any is refused, and
# opal_setup() then does not advise opal_bias_adjust().
.opal_bias_random <- function(x) {
  x$random[vapply(x$random, function(p) any(.opal_bias_estimated(x, p)), logical(1))]
}

# Refuses a fit the method does not apply to; returns the estimated elements
# of the two blocks.
.opal_bias_check_fit <- function(x, fn) {
  if (!inherits(x, "opal_obj") || is.null(x$fit$opt)) {
    .opal_abort("bias_adjust_argument", sprintf(
      "%s(): `fit` must be a fitted opal_obj (see opal_fit()).", fn))
  }
  validate_opal_obj(x)
  random <- .opal_bias_random(x)
  if (length(random)) {
    .opal_abort("bias_adjust_random", sprintf(
      "%s(): the fit has random effects (%s). Integrated deviations need a bias adjustment of 1 (1/m for one that m steps or initial ages share); the Methot-Taylor values apply to a fit with deviations as penalised fixed effects.",
      fn, .opal_enumerate(random, quote = TRUE)))
  }
  estimated <- lapply(.opal_bias_blocks_of(x), function(b) .opal_bias_estimated(x, b$parameter))
  if (!any(unlist(estimated))) {
    .opal_abort("bias_adjust_no_deviations", sprintf(
      "%s(): the fit estimates no recruitment or initial deviation, so there is nothing to adjust.", fn))
  }
  .opal_bias_check_formula(x, fn, estimated)
  estimated
}

# Whether an estimated element of `parameter` has a prior that counts: one whose
# own lambda and the lambda of all priors are not 0, as in evaluate_priors() and
# opal_model(). `prior_mapped_only` only takes the weight off elements that the
# map fixes, which do not count here anyway.
.opal_bias_has_prior <- function(x, parameter) {
  if (.opal_is_v7(x)) return(.opal_bias_has_prior_v7(x, parameter))
  if (get_lambdas(.opal_data_of(x))$prior == 0) return(FALSE)
  estimated <- .opal_bias_estimated(x, parameter)
  any(vapply(.opal_data_of(x)[["priors"]], function(p) {
    identical(names(x$parameters)[p$index], parameter) &&
      any(rep_len(p$lambda %||% 1, length(estimated))[estimated] != 0)
  }, logical(1)))
}

# Why the formula does not apply to an estimated block, named by kind: b = 1 -
# SE^2 / sigma_R^2 takes the prior of a deviation to be N(0, sigma_R^2). A
# recruitment lambda other than 1, or a prior on the block with a weight above
# 0, changes it ("prior"); so does a deviation shared by several elements, which
# the recruitment prior counts once per element ("shared"; elements the map fixes
# share nothing). Shared by the refusal and by the opal_setup() message.
.opal_bias_refusals <- function(x, block) {
  if (.opal_is_v7(x)) return(.opal_bias_refusals_v7(x, block))
  found <- character()
  lambda <- get_lambdas(.opal_data_of(x))[[block$lambda]]
  if (lambda != 1) {
    found <- c(prior = sprintf("`data$lambdas$%s` is %s", block$lambda, format(lambda)))
  }
  if (.opal_bias_has_prior(x, block$parameter)) {
    found <- c(found, prior = sprintf("`data$priors` has a prior on `%s`", block$parameter))
  }
  level <- as.integer(x$map[[block$parameter]])
  if (anyDuplicated(level[!is.na(level)])) {
    found <- c(found, shared = sprintf("several %s share one estimated deviation in `%s`",
                                       block$unit, block$parameter))
  }
  found
}

.opal_bias_check_formula <- function(x, fn, estimated) {
  reasons <- unlist(lapply(names(.opal_bias_blocks), function(key) {
    if (any(estimated[[key]])) .opal_bias_refusals(x, .opal_bias_blocks_of(x)[[key]])
  }))
  found <- reasons[names(reasons) == "prior"]
  if (length(found)) {
    .opal_abort("bias_adjust_prior", sprintf(
      "%s(): %s. The formula b = 1 - SE^2 / sigma_R^2 takes the prior of the deviations to be N(0, sigma_R^2), so it would give the wrong adjustment. %s",
      fn, paste(found, collapse = " and "),
      if (.opal_is_v7(x)) .opal_bias_prior_advice(x, estimated) else
        "The adjustment is only for fits with a lambda of 1 and no prior on the deviations."))
  }
  shared <- reasons[names(reasons) == "shared"]
  if (length(shared)) {
    .opal_abort("bias_adjust_shared", sprintf(
      "%s(): %s. The formula b = 1 - SE^2 / sigma_R^2 assumes one deviation per step or initial age, because the recruitment prior counts every copy of a shared one. Estimate one deviation per step or initial age, or set the adjustment yourself with opal_update(data = ).",
      fn, paste(shared, collapse = " and ")))
  }
  invisible(NULL)
}

# The blocks with estimated deviations of a fit of the new engine whose density has a weight of 0.
.opal_blocks_without_weight <- function(x) {
  if (!.opal_is_v7(x)) return(character())
  names(Filter(function(block) {
    .opal_bias_lambda(x, block) == 0 && any(.opal_bias_estimated(x, block$parameter))
  }, .opal_bias_blocks_of(x)))
}

# The gradient tolerance of the fit's current check, else opal_check()'s default.
.opal_bias_gradient_tolerance <- function(x) {
  record <- x$validation$fit
  tolerance <- if (!is.null(record) && .opal_validation_current(x, "fit")) {
    record$settings$gradient_tolerance
  }
  tolerance %||% formals(opal_check)$gradient_tolerance
}

# The point the standard errors come from: the gradient and which parameters
# are at a bound, by opal_check()'s rules and tolerance.
.opal_bias_point <- function(x, tolerance = .opal_bias_gradient_tolerance(x)) {
  object <- opal_rtmb(x, fresh = TRUE)
  par <- x$fit$opt$par
  gradient <- as.vector(object$gr(par))
  held <- .opal_kkt_held(par, gradient, x$bounds$lower, x$bounds$upper)
  list(object = object, par = par, held = held,
       active = .opal_kkt_active(held, gradient, tolerance), tolerance = tolerance,
       max_gradient_kkt = .opal_kkt_gradient(par, gradient, x$bounds$lower,
                                             x$bounds$upper)$max_gradient_kkt)
}

# SEs from the inverse Hessian at the optimum over the parameters that are not
# strictly active at a bound (NA for those), or NULL when that matrix is not
# positive definite. `with`: parameters to keep although they are active.
.opal_bias_se <- function(point, with = FALSE) {
  keep <- !point$active | with
  se <- rep(NA_real_, length(keep))
  if (!any(keep)) return(se)
  # A Hessian that cannot be evaluated or factorised counts as not positive
  # definite, as in opal_check() (#284).
  pd <- tryCatch(
    .opal_hessian_pd(as.matrix(point$object$he(point$par))[keep, keep, drop = FALSE]),
    error = function(e) list(positive = FALSE))
  if (!pd$positive) return(NULL)
  variance <- if (identical(pd$method, "chol")) {
    diag(chol2inv(pd$factor))
  } else {
    as.vector(pd$eigen$vectors^2 %*% (1 / pd$eigen$values))
  }
  se[keep] <- sqrt(variance)
  se
}

# The bias adjustment of a penalised estimate (Methot and Taylor 2011, here for any variance of
# the density, `variance` sigma_R^2): by the law of total variance the estimates vary by that less
# what the data leave open, SE^2, and exp(dev - b sigma_R^2 / 2) then has a mean of 1. Exact for
# data that are linear in the deviations with normal errors, when the true deviations follow the
# density; dev/ENGINE-SPEC.md R35 has the size of the error elsewhere.
.opal_bias_formula <- function(variance, se, sigma_r) {
  pmin(pmax(variance - (se / sigma_r)^2, 0), variance)
}

# The bias adjustment per element of the two blocks. An estimated element has the
# variance that its density gives it less the one that is left, 1 - SE^2 / sigma_R^2 on the
# engine of 0.2.0, or 0 at a bound, where the SE is not usable; see
# .opal_bias_se_of_deviations() for the new engine. One the map
# fixes at 0 is known, so has 0. One fixed at another value keeps the b the
# data give it (or the engine's default): value and b came together. NULL when
# the Hessian is not positive definite.
.opal_bias_methot_taylor <- function(x, estimated, point = .opal_bias_point(x)) {
  se <- .opal_bias_se_of_deviations(x, point)
  if (is.null(se)) return(NULL)
  names_par <- names(point$par)
  sigma_r <- exp(unname(as.numeric(x$fit$parameters$log_sigma_r)[1]))
  out <- list(sigma_r = sigma_r, bounds_left_out = attr(se, "left_out"))
  blocks <- .opal_bias_blocks_of(x)
  for (key in names(blocks)) {
    parameter <- blocks[[key]]$parameter
    free <- estimated[[key]]
    if (!length(free)) next
    # The k-th active value of a parameter is the k-th level of its map.
    map <- x$map[[parameter]]
    level <- if (is.null(map)) seq_along(free) else as.integer(map)
    element <- rep(NA_integer_, length(free))
    element[free] <- which(names_par == parameter)[level[free]]
    se_element <- se[element]
    usable <- !is.na(se_element)
    b <- numeric(length(free))
    keep <- !free & (as.numeric(x$parameters[[parameter]]) != 0 | .opal_pinned_elements(x, parameter))
    b[keep] <- .opal_bias_values(x, blocks[[key]])[keep]
    variance <- .opal_bias_prior_variance(x, blocks[[key]], length(free))
    b[usable] <- .opal_bias_formula(variance, se_element, sigma_r)[usable]
    out[[key]] <- list(b = b, se = se_element, usable = usable, variance = variance,
                       at_bound = unname(which(free & point$held[element])))
  }
  out
}

# The values and ramp of a fit whose elements `estimated` are free. A fit that
# has not converged, or whose Hessian is not positive definite, has no valid
# SEs: an error when `strict`, else NULL.
.opal_bias_compute <- function(x, fn, estimated = .opal_bias_check_fit(x, fn),
                               strict = TRUE,
                               gradient_tolerance = .opal_bias_gradient_tolerance(x)) {
  # The fit is checked before it is evaluated.
  force(estimated)
  point <- .opal_bias_point(x, gradient_tolerance)
  if (!isTRUE(point$max_gradient_kkt <= point$tolerance)) {
    if (!strict) return(NULL)
    .opal_abort("bias_adjust_not_converged", sprintf(
      "%s(): the fit has not converged (largest gradient of the parameters not held at a bound %s, above %s), so its standard errors are not valid. Fit it further first (opal_fit() again, or with newton_steps).",
      fn, format(signif(point$max_gradient_kkt, 3)), format(point$tolerance)))
  }
  mt <- .opal_bias_methot_taylor(x, estimated, point)
  if (is.null(mt)) {
    if (!strict) return(NULL)
    .opal_abort("bias_adjust_hessian", sprintf(
      "%s(): the Hessian at the fitted point is not positive definite, so the deviations have no standard errors. %s", fn,
      if (length(.opal_blocks_without_weight(x))) "Those with a weight (lambda) of 0 have none where no data inform them: give them a weight, with weights(cfg, \"recruitment\", lambda = 1), say." else
        "Check the fit (opal_check())."))
  }
  n_step <- length(estimated$recruitment)
  usable <- mt$recruitment$usable %||% logical()
  ramp <- NULL
  # The ramp is for the estimated steps; the others have the values of `b_y`.
  ramp_y <- ifelse(estimated$recruitment, 0, mt$recruitment$b %||% numeric())
  rmse <- NA_real_
  if (any(usable)) {
    fitted <- .opal_fit_bias_ramp(mt$recruitment$b[usable], which(usable), n_step,
                                  top = max(mt$recruitment$variance[usable]))
    ramp <- fitted$ramp
    ramp_y[usable] <- fitted$values[usable]
    rmse <- sqrt(mean((ramp_y[usable] - mt$recruitment$b[usable])^2))
  }
  at_bound <- list(rdev_y = mt$recruitment$at_bound %||% integer(),
                   init_rdev_a = mt$initial$at_bound %||% integer())
  note <- if (length(unlist(at_bound))) {
    sprintf(if (.opal_is_v7(x) && !isTRUE(mt$bounds_left_out)) {
      "%d deviations are at a bound: their SE and adjustment are those without the bound."
    } else "%d deviations are at a bound: their SE is NA and their adjustment 0.",
    length(unlist(at_bound)))
  }
  list(b_y = mt$recruitment$b, se_y = mt$recruitment$se, b_a = mt$initial$b,
       se_a = mt$initial$se, sigma_r = mt$sigma_r, ramp = ramp, ramp_y = ramp_y, rmse = rmse,
       at_bound = at_bound, note = note)
}

# The data vectors that `form` takes from `mt`, for the fit `x`. A block the
# model does not have keeps its vector, and so does an absent vector whose
# default the values equal, unless the block has deviations in `estimated`.
.opal_bias_vectors <- function(mt, x, form, estimated) {
  new <- list(bias_adj_y = if (form == "ramp") mt$ramp_y else mt$b_y,
              init_bias_adj_a = mt$b_a)
  out <- lapply(names(.opal_bias_blocks), function(key) {
    block <- .opal_bias_blocks[[key]]
    value <- new[[block$vector]]
    if (.opal_is_v7(x)) return(if (length(value)) value)
    current <- .opal_data_of(x)[[block$vector]]
    default <- !any(estimated[[key]]) && is.null(current) && all(value == block$absent)
    if (!length(value) || default) current else value
  })
  stats::setNames(out, vapply(.opal_bias_blocks, function(b) b$vector, character(1)))
}

# The b the model uses with `data`, over both blocks.
.opal_bias_in_use <- function(x, data) {
  if (.opal_is_v7(x)) return(as.numeric(unlist(data[c("bias_adj_y", "init_bias_adj_a")])))
  x$data <- data
  unlist(lapply(.opal_bias_blocks, function(block) .opal_bias_values(x, block)))
}

# The adjustments that a fit used, as the vectors of `opal_bias_adjust()`.
.opal_bias_of <- function(x) {
  if (!.opal_is_v7(x)) {
    data <- .opal_data_of(x)
    return(list(bias_adj_y = data[["bias_adj_y"]], init_bias_adj_a = data[["init_bias_adj_a"]]))
  }
  b <- .opal_object_bias(x)
  list(bias_adj_y = b$rdev_est, init_bias_adj_a = b$init_rdev_a)
}

# Unfished spawning output of a fit.
.opal_fit_B0 <- function(x) {
  if (.opal_is_v7(x)) exp(x$fit$parameters$log_B0[[1L]]) else opal_report(x)$B0
}

# `x` with other bias adjustment vectors, fitted from the optimum of `x`. Not
# opal_update(): that would resolve default parameters, map and bounds again
# and drop the plot tables. The refit is not phased; the phases are kept.
.opal_bias_refit <- function(x, vectors, ...) {
  # opal_attach_fit() accepts an optimum up to 1e-8 outside a bound; a start
  # has to be inside.
  start <- x$fit$opt$par
  if (length(x$bounds$lower) == length(start)) start <- pmax(start, x$bounds$lower)
  if (length(x$bounds$upper) == length(start)) start <- pmin(start, x$bounds$upper)
  phases <- x$phases
  if (.opal_is_v7(x)) {
    x <- .opal_set_bias(x, vectors)
  } else {
    x$data$bias_adj_y <- vectors$bias_adj_y
    x$data$init_bias_adj_a <- vectors$init_bias_adj_a
  }
  x["phases"] <- list(NULL)
  x["build"] <- list(NULL)
  x$fit <- .opal_fit_empty()
  x["mcmc"] <- list(NULL)
  x$mcmc_history <- list()
  x$derived <- list()
  x$validation <- list()
  # The parameters of a converted legacy fit are its optimum, which can be
  # outside a bound by as much; the fit starts from `start`, not from them.
  x <- .opal_build(.opal_obj_seal(x), check_bounds = FALSE)
  x <- opal_fit(x, start = start, ...)
  x["phases"] <- list(phases)
  .opal_obj_seal(x)
}

# The opal_fit() arguments of the refits: `...`, with Newton steps unless it
# gives them (without, nlminb() tends to stop just above the gradient
# tolerance; on the new engine opal_fit() takes them by itself, ENGINE-SPEC R63), and the first fit's gradient tolerance unless `check_args` gives
# one. A model with a `random` entry cannot take Newton steps.
.opal_bias_refit_args <- function(fit, fn, ...) {
  args <- list(...)
  if (!"newton_steps" %in% names(args) && !length(fit$random) && !.opal_is_v7(fit)) {
    args$newton_steps <- 5L
  }
  check_args <- .opal_bias_check_args(args, fn)
  check_args$gradient_tolerance <- check_args[["gradient_tolerance"]] %||%
    .opal_bias_gradient_tolerance(fit)
  args$check_args <- check_args
  args
}

# Errors for the refit arguments that opal_fit() and opal_check() would only
# raise, or not raise at all, once the refits have run: their own rules, applied
# before the first refit. Returns `check_args` with the names in full.
.opal_bias_check_args <- function(args, fn) {
  allowed <- c("control", "n_passes", "newton_steps", "check", "check_args", "verbose")
  given <- if (is.null(names(args))) rep("", length(args)) else names(args)
  if (!all(given %in% allowed) || anyDuplicated(given)) {
    wrong <- unique(c(setdiff(given, allowed), given[duplicated(given)]))
    .opal_abort("bias_adjust_argument", sprintf(
      "%s(): `...` takes the arguments %s of opal_fit(), each once and by name; not %s.",
      fn, .opal_enumerate(allowed, max = 6L, quote = TRUE),
      .opal_enumerate(ifelse(nzchar(wrong), wrong, "one without a name"), quote = TRUE)))
  }
  if (!is.null(args[["check"]])) .opal_obj_flag(args[["check"]], "check")
  # What is not given is valid, whatever opal_fit() takes for it.
  value <- function(name, valid) if (name %in% given) args[[name]] else valid
  tryCatch({
    # Without random effects: opal_fit() itself warns about their Newton steps.
    .opal_optimise_check_args(list(), value("n_passes", 1L), TRUE, value("newton_steps", 0L),
                              value("verbose", 0L))
    if (!is.null(args[["control"]])) .opal_validate_named_list(args[["control"]], "control")
  }, error = function(e) {
    .opal_abort("bias_adjust_argument", paste0(fn, "(): ", conditionMessage(e)))
  })
  check_args <- as.list(args[["check_args"]])
  if (!length(check_args)) return(check_args)
  tryCatch({
    .opal_validate_check_args(check_args)
    # R's own matching of the names: unknown ones error, short ones expand.
    matched <- as.list(match.call(opal_check, as.call(c(
      list(quote(opal_check), x = NULL, scope = "fit"), check_args))))[-1L]
    matched <- matched[setdiff(names(matched), c("x", "scope"))]
    values <- as.list(formals(opal_check))
    values[names(matched)] <- matched
    .opal_check_thresholds(values$gradient_tolerance, values$max_rhat, values$min_ess,
                           values$stop_on_failure)
    .opal_diagnose_tolerances(values$penalty_tolerance, values$catch_tolerance)
    matched
  }, error = function(e) {
    .opal_abort("bias_adjust_argument", paste0(
      fn, "(): `check_args`: ", conditionMessage(e)))
  })
}

# With the check deferred to the end, a refit's last progress line must not
# say that the check is not run.
.opal_bias_progress <- function(code, check) {
  note <- "; check not run (check = FALSE)"
  withCallingHandlers(code, message = function(m) {
    text <- conditionMessage(m)
    if (check && startsWith(text, "opal_fit: done in ") && grepl(note, text, fixed = TRUE)) {
      message(sub(note, "", sub("\n$", "", text), fixed = TRUE))
      invokeRestart("muffleMessage")
    }
  })
}

# The refits leave the compositions, the catch and what is estimated as they are, so the
# warning about the first two (#368) and the message on an estimated `sigma_r` (#377)
# are raised for the first refit only.
.opal_bias_warn_once <- function(code) {
  warned <- informed <- FALSE
  withCallingHandlers(code,
    opal_composition_no_catch = function(w) {
      if (warned) invokeRestart("muffleWarning")
      warned <<- TRUE
    },
    opal_fit_sigma_r_estimated = function(m) {
      if (informed) invokeRestart("muffleMessage")
      informed <<- TRUE
    })
}

# Refits once, or, with `max_refits` above 1, until the largest change the next
# refit would make is at most `tolerance`, at most `max_refits` times.
.opal_bias_iterate <- function(fit, form, fn, max_refits, tolerance, ...) {
  estimated <- .opal_bias_check_fit(fit, fn)
  mt <- .opal_bias_compute(fit, fn, estimated)
  vectors <- .opal_bias_vectors(mt, fit, form, estimated)
  args <- .opal_bias_refit_args(fit, fn, ...)
  # The fit check runs once, on the last refit: max_change does not use it.
  check <- args[["check"]] %||% TRUE
  args$check <- FALSE
  x <- fit
  n_refits <- 0L
  repeat {
    used <- vectors
    applied <- mt
    x <- .opal_bias_progress(do.call(.opal_bias_refit, c(list(x, used), args)), check)
    n_refits <- n_refits + 1L
    # How far from a fixed point: the values the same form takes from the refit.
    mt <- .opal_bias_compute(x, fn, estimated, strict = FALSE,
                             gradient_tolerance = args$check_args$gradient_tolerance)
    max_change <- NA_real_
    if (!is.null(mt)) {
      vectors <- .opal_bias_vectors(mt, x, form, estimated)
      max_change <- max(abs(.opal_bias_in_use(x, vectors) - .opal_bias_in_use(x, used)))
    }
    if (n_refits >= max_refits || is.na(max_change) || max_change <= tolerance) break
  }
  if (check) x <- .opal_run_check(x, "fit", args$check_args)
  list(x = x, used = used, mt = applied, max_change = max_change, n_refits = n_refits,
       tolerance_met = isTRUE(max_change <= tolerance))
}

#' Methot-Taylor bias adjustment of a penalised fit
#'
#' Computes the recruitment bias adjustment that suits recruitment deviations
#' estimated as penalised fixed effects (Methot and Taylor 2011):
#' `b_y = 1 - SE(rdev_y)^2 / sigma_R^2`, limited to 0-1, with SS3's
#' five-parameter ramp fitted to it. It changes nothing; [opal_bias_adjust()]
#' refits with the values.
#'
#' @details
#' The standard errors are the square roots of the diagonal of the inverse
#' Hessian of the objective at the fitted point. As in [opal_check()], a
#' parameter held at a bound with a gradient above the tolerance is left out,
#' so the standard errors are conditional on the parameters at bounds. A
#' deviation that is itself at a bound has no usable standard error: it gets
#' `NA` and an adjustment of 0, and `note` says so. The fit must have
#' converged: the largest gradient of the parameters not held at a bound must
#' be within [opal_check()]'s tolerance.
#'
#' The formula takes the prior of the deviations to be `N(0, sigma_R^2)`. A fit
#' with `data$lambdas$rec` (with estimated `rdev_y`) or `data$lambdas$init_rec`
#' (with estimated `init_rdev_a`) other than 1, or with a prior on such a block
#' in `data$priors`, is refused. A prior with a lambda of 0 does not count.
#'
#' It also takes each step, and each initial age, to have a deviation of its
#' own. A fit in which the map gives several of them one shared deviation is
#' refused, because the recruitment prior counts every copy. How far off the
#' formula would be depends on the true standard deviation of a shared
#' deviation; on opakapaka with the steps sharing deviations in pairs:
#' * under the model's own prior, a standard deviation of `sigma_R / sqrt(2)`,
#'   the adjustment is `1/2 - s` (`s = SE^2 / sigma_R^2`; `1/m - s` for `m`
#'   copies) and the formula put `B0` 6.2% too high (4,682.7 against 4,409.6);
#' * if the true standard deviation is `sigma_R`, so that the prior miscounts
#'   the deviations, the adjustment for pairs is `(1 - 2 s)(1 - s)` and the
#'   formula put `B0` 1.8% too high.
#'
#' Elements the map fixes share nothing, so a
#' map that fixes some and estimates the rest one by one is accepted. Estimate
#' one deviation per step or age, or set the adjustment yourself with
#' `opal_update(data = )`.
#'
#' `sigma_R` is the fit's value. A penalised fit underestimates `sigma_R` when
#' it is estimated, so fix it where you can: in 12 data sets simulated from
#' opakapaka with 0.52, the estimates were 0.10 (the lower bound, in 6 of them)
#' to 0.35. [opal_tune_sigma_r()] finds a value between refits.
#'
#' **The rule for b**, for recruitment deviations and initial ages alike:
#' * an estimated deviation gets `1 - SE^2 / sigma_R^2`, limited to 0-1, and 0
#'   at a bound;
#' * a deviation the map fixes at 0 gets 0, whether one or all are fixed: it is
#'   known, so mean recruitment equals the curve without a correction;
#' * a deviation the map fixes at another value keeps the adjustment the data
#'   give it (when the vector is absent, the engine's default: 1 for
#'   recruitment, 0 for initial ages), as value and adjustment belong together.
#'
#' The ramp rises linearly from 0 at the first breakpoint to `max_bias_adj` at
#' the second, stays there to the third and falls to 0 at the fourth
#' ([get_bias_adj_vector()]). It is fitted by least squares to `b_y` over the
#' deviations with a standard error; the breakpoints are model steps and may
#' lie outside the model period. The ramp is an approximation to `b_y`: see
#' `rmse`.
#'
#' **On the new engine** (`opal_setup(engine = "event_walk")`) more fits are
#' accepted. The adjustment is the variance that the density gives a deviation less
#' the variance that is left after the fit, `v - SE^2 / sigma_R^2`, limited to 0-`v`:
#' * a deviation of its own, or one that several steps or ages share, has `v = 1`,
#'   because the density counts a shared one once;
#' * with a weight (lambda) on the deviations `v = 1 / lambda`, as such a weight is
#'   the same as a standard deviation of `sigma_R / sqrt(lambda)`; with a weight of
#'   0 the adjustment is 0;
#' * under the legacy preset, which counts a deviation that `m` steps share `m`
#'   times, `v = 1/m`, and a message says so. Weights are refused there.
#'
#' A deviation at a bound has the standard error, and so the adjustment, that it
#' would have without the bound: with 0 the refits of [opal_bias_adjust()] can go to
#' and fro for ever. The formula takes the true deviations to be shared as in the
#' fit. In simulations with four quarters sharing one deviation that were independent
#' in truth, `B0` came out 9% too high; with the last three steps of a series shared
#' it made no difference. With a short series and an unknown `B0` estimated recruits can
#' be further off the curve (12% with an index of five years alone).
#'
#' The adjustment is for penalised fits only. Deviations that are integrated
#' out (random effects) or sampled (MCMC) need 1, or 1/m for one that `m` steps
#' or initial ages share, because the recruitment prior counts every copy (with
#' a recruitment lambda of 1). With 1 for a deviation that two steps share, mean
#' recruitment comes out 6.5% too low at `sigma_R` 0.52. [opal_fit()],
#' [opal_multistart()] and [opal_mcmc()] warn about an adjustment below these
#' values, and above 1/m for a shared deviation. On the new engine such deviations
#' always have the adjustment that they need, whatever the configuration has.
#'
#' @param fit A fitted `opal_obj` with deviations as fixed effects.
#' @return A list: `b_y` (one value per step, by the rule above) and `se_y`
#'   (`NA` for a deviation that is fixed or at a bound); `b_a` and `se_a`, the same for the initial
#'   deviations `init_rdev_a` (`NULL` without them); `sigma_r`; `ramp`, a list
#'   of `bias_years` (the four breakpoints) and `max_bias_adj`, or `NULL` with
#'   no recruitment deviation to fit it to; `ramp_y`, the ramp at each estimated
#'   step (0 at a bound) and `b_y` at each fixed one; `rmse`, the root mean square difference between
#'   `ramp_y` and `b_y` where `se_y` is not `NA`; `at_bound`, the positions of
#'   the deviations at a bound (`rdev_y`, `init_rdev_a`); and `note` (`NULL`
#'   when there is none).
#'
#'   For a fit of the new engine two data frames take the place of the vectors:
#'   `recruitment` (`NULL` without deviations) and `initial`, with a row for each
#'   deviation: `label` (its name in [opal_estimates()]), `year` and `step_in_year`,
#'   or `age`; its `estimate`; whether it is `estimated`; `se`; `at_bound`;
#'   `bias_adjustment`; and, for recruitment, `ramp`. The `bias_years` are then model
#'   years, with a step as a part of one (2001.25 is the second of four).
#' @references Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
#'   variability of estimated recruitments in fishery assessment models. Can.
#'   J. Fish. Aquat. Sci. 68: 1744-1760. \doi{10.1139/f2011-092}
#'
#'   Methot, R.D. Jr. and Wetzel, C.R. 2013. Stock synthesis: A biological and
#'   statistical framework for fish stock assessment and fishery management.
#'   Fish. Res. 142: 86-99. \doi{10.1016/j.fishres.2012.10.012} (SS3, whose
#'   ramp this is; `r4ss::SS_fitbiasramp()` fits it to SS3 output)
#' @family assessment diagnostics
#' @seealso [opal_bias_adjust()]
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' \donttest{
#' mt <- methot_taylor_ramp(assessment)
#' mt$ramp
#' plot(mt$b_y, ylim = c(0, 1), xlab = "Step", ylab = "Bias adjustment")
#' lines(mt$ramp_y)
#' }
#' @export
methot_taylor_ramp <- function(fit) {
  fn <- "methot_taylor_ramp"
  mt <- .opal_bias_compute(fit, fn)
  if (!.opal_is_v7(fit)) return(mt)
  .opal_inform_shared_sd(fit, fn)
  mt$ramp <- .opal_ramp_in_years(fit, mt$ramp)
  c(.opal_bias_tables(fit, mt), mt[c("sigma_r", "ramp", "rmse", "note")])
}

#' Refit a penalised model with the Methot-Taylor bias adjustment
#'
#' Computes the bias adjustment of [methot_taylor_ramp()] from a fit, puts it
#' in the model data and fits again, starting from the first optimum, once by
#' default. With `max_refits` above 1 it repeats this until the adjustment used
#' and the adjustment the refit implies agree within `tolerance`, at most
#' `max_refits` times. Use
#' it when recruitment deviations are penalised fixed effects: with a bias
#' adjustment of 1 such a fit tends to overstate unfished biomass.
#'
#' @details
#' `form = "values"` (the default) sets `data$bias_adj_y` to `b_y` itself;
#' `form = "ramp"` sets it to the fitted five-parameter ramp, as SS3 does, for
#' the estimated steps. Initial ages get their own values in
#' `data$init_bias_adj_a`, under both forms.
#'
#' **The rule for b**, as in [methot_taylor_ramp()], for recruitment deviations
#' and initial ages alike:
#' * an estimated deviation gets `1 - SE^2 / sigma_R^2`, limited to 0-1, and 0
#'   at a bound (under `form = "ramp"`, the ramp for the recruitment steps);
#' * a deviation the map fixes at 0 gets 0, whether one or all are fixed;
#' * a deviation the map fixes at another value keeps the adjustment the data
#'   give it (or the engine's default when the vector is absent).
#'
#' A fit that [methot_taylor_ramp()] refuses is refused here too: random
#' effects, a recruitment lambda other than 1 or a prior on the deviations,
#' several steps or initial ages sharing one deviation, or a fit that has not
#' converged. On the new engine weights and shared deviations are accepted (see
#' there).
#'
#' Fix `sigma_R` where you can: a penalised fit underestimates it when it is
#' estimated (see [methot_taylor_ramp()]). [opal_tune_sigma_r()] finds a value
#' and this adjustment together.
#'
#' A message gives the number of deviations that are not estimated whose
#' adjustment was changed.
#' Parameters, map, bounds and optimiser control are unchanged. The refit is
#' not phased. With the engine of opal 0.2.0 it takes up to 5 Newton steps after the
#' optimiser (`newton_steps = 5`), without which the gradient can stay just above the
#' tolerance; on the new engine [opal_fit()] takes them by itself where that is so. It
#' is judged by the gradient tolerance of the check of `fit`;
#' give `newton_steps` or `check_args` in `...` to change either.
#'
#' The standard errors behind an adjustment are those of the fit before, so one
#' refit leaves the adjustment approximate. After each refit, `max_change` is
#' the largest difference between the values the same `form` takes from that
#' refit and those it used, over steps and, where adjusted, initial ages: how
#' much another refit would still change them. After the single refit of the
#' default, a `max_change` above `tolerance` is reported in a message; it is not
#' a failure.
#'
#' **What one refit leaves over.** Measured from an adjustment of 1, unfished
#' biomass `B0` after one refit was within 0.06% of the settled value on three
#' models (opakapaka and two penalised Indian Ocean yellowfin models), while
#' `max_change` was 0.02 to 0.06. Ask for more refits, for example
#' `max_refits = 5`, when the adjustment itself is to be reported or compared,
#' when `max_change` is large, or to have it settled within `tolerance`; those
#' models took 3 or 4 refits to reach `tolerance = 1e-3`.
#'
#' With `max_refits` above 1 the refits stop when `max_change` is at most
#' `tolerance`, when `max_refits` is reached, or when the refit has no valid
#' standard errors (not converged, or a Hessian that is not positive definite;
#' `max_change` is then `NA`). Stopping short of the tolerance, or a
#' `max_change` of `NA` after any number of refits, gives a message, not an
#' error. A deviation that reaches its bound gets 0, and may leave the bound
#' with that value: the adjustment then alternates and does not settle.
#'
#' The adjustment of a deviation that the data say little about can also go back
#' and forth between two values from refit to refit; more refits do not settle it.
#' On the bundled WCPO bigeye model with `sigma_r` 0.787, one of 268 deviations
#' went between 0 and 0.113, which moved `B0` by 0.06% and spawning biomass by at
#' most 0.12%. [opal_tune_sigma_r()] goes half of the way in such a case, so it
#' settled on this model.
#'
#' `form = "ramp"` replaces `b_y` by a curve (`rmse` measures the lack of fit).
#' Settled `B0` under `"ramp"` differed from that under `"values"` by -0.09% on
#' opakapaka and -0.17% on one of the yellowfin models. These fits used
#' `newton_steps = 5`.
#'
#' The fit check ([opal_check()]) runs once, on the last refit, unless
#' `check = FALSE`. So a problem in an earlier refit that the next one resolves
#' is not reported.
#'
#' **Keeping the adjustment in a configuration.** On the new engine
#' (`opal_setup(engine = "event_walk")`) the result has a configuration of its own,
#' `adjusted$config`, with the adjusted values in the `recruitment_bias_adjustment`
#' and `initial_bias_adjustment` rows of its parameters, so
#' `opal_setup(adjusted$config, engine = "event_walk")` builds the adjusted model.
#' [init_from()] takes them into another configuration.
#'
#' With the engine of opal 0.2.0 the adjusted values are in the
#' model data of the result, not in a configuration. To build the adjusted model
#' from the configuration `cfg` of `fit`:
#'
#' ```
#' cfg <- init_from(cfg, adjusted)
#' cfg <- parameter_values(cfg, "recruitment_bias_adjustment",
#'                         init = adjusted$data$bias_adj_y)
#' cfg <- parameter_values(cfg, "initial_bias_adjustment",
#'                         init = adjusted$data$init_bias_adj_a)
#' rebuilt <- opal_obj(opal_setup(cfg))
#' ```
#'
#' For a model without initial deviations, leave out the
#' `"initial_bias_adjustment"` line.
#'
#' @param fit A fitted `opal_obj` with deviations as fixed effects.
#' @param form `"values"` or `"ramp"`; see Details.
#' @param max_refits Most refits, a positive whole number; 1 (the default) is a
#'   single refit.
#' @param tolerance Largest `max_change` at which the adjustment is settled.
#' @param ... Arguments of [opal_fit()] for the refits (`control`, `n_passes`,
#'   `newton_steps`, `check`, `check_args`, `verbose`); not `start`.
#' @return A new fitted `opal_obj`; `fit` is not modified. Posterior draws and
#'   derived results are dropped, as they belong to the old model.
#'   `x$fit$diagnostics$bias_adjustment` records `form`, `sigma_r`, the vectors
#'   used by the last refit (`bias_adj_y`, `init_bias_adj_a`) with the `se_y`,
#'   `se_a`, `ramp`, `rmse` and `at_bound` they came from, the vectors of `fit`
#'   (`previous`), the first fit (`first`: `par`, `objective`, `B0`),
#'   `n_refits`, `max_change` and `tolerance_met`. For a fit of the new engine it has
#'   the tables `recruitment` and `initial` of [methot_taylor_ramp()] in place of the
#'   vectors, with the adjustment of the last refit as `bias_adjustment` and that of
#'   `fit` as `previous`.
#' @references Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
#'   variability of estimated recruitments in fishery assessment models. Can.
#'   J. Fish. Aquat. Sci. 68: 1744-1760. \doi{10.1139/f2011-092}. The ramp of
#'   `form = "ramp"` is that of SS3: see [methot_taylor_ramp()].
#' @family assessment workflow
#' @seealso [methot_taylor_ramp()], [opal_tune_sigma_r()]
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' \donttest{
#' adjusted <- opal_bias_adjust(assessment)
#' adjusted$fit$diagnostics$bias_adjustment$max_change
#' # More refits, until the adjustment settles:
#' settled <- opal_bias_adjust(assessment, max_refits = 5)
#' }
#' @export
opal_bias_adjust <- function(fit, form = c("values", "ramp"), max_refits = 1L,
                             tolerance = 1e-3, ...) {
  fn <- "opal_bias_adjust"
  if (missing(form)) form <- "values"
  if (!is.character(form) || length(form) != 1L || !form %in% c("values", "ramp")) {
    .opal_abort("fn_option", sprintf("%s(): `form` must be \"values\" or \"ramp\".", fn))
  }
  if (!is.numeric(max_refits) || length(max_refits) != 1L || !is.finite(max_refits) ||
      max_refits < 1 || max_refits != round(max_refits)) {
    .opal_abort("bias_adjust_argument", sprintf(
      "%s(): `max_refits` must be a positive whole number.", fn))
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1L || is.na(tolerance) || tolerance < 0) {
    .opal_abort("bias_adjust_argument", sprintf(
      "%s(): `tolerance` must be one non-negative number.", fn))
  }
  if ("start" %in% ...names()) {
    .opal_abort("bias_adjust_argument", sprintf(
      "%s(): the refit starts at the first optimum; `start` cannot be given.", fn))
  }
  refit_args <- list(...)
  .opal_bias_check_args(refit_args, fn)
  said <- new.env()
  result <- .opal_count_steps(
    .opal_bias_warn_once(.opal_bias_iterate(fit, form, fn, max_refits, tolerance, ...)), said)
  .opal_inform_steps(fn, said, result$n_refits)
  x <- result$x
  mt <- result$mt
  used <- if (.opal_is_v7(fit)) .opal_bias_tables(x, mt, result$used, .opal_bias_of(fit)) else list(
    bias_adj_y = result$used$bias_adj_y, init_bias_adj_a = result$used$init_bias_adj_a,
    se_y = mt$se_y, se_a = mt$se_a, at_bound = mt$at_bound, previous = .opal_bias_of(fit))
  x$fit$diagnostics$bias_adjustment <- c(list(form = form, sigma_r = mt$sigma_r), used, list(
    ramp = .opal_ramp_in_years(fit, mt$ramp), rmse = mt$rmse,
    first = list(par = fit$fit$opt$par, objective = fit$fit$opt$objective,
                 B0 = .opal_fit_B0(fit)),
    n_refits = result$n_refits, max_change = result$max_change,
    tolerance_met = result$tolerance_met))
  if (.opal_is_v7(fit)) .opal_inform_shared_sd(fit, fn)
  .opal_inform_bias_fixed(fit, x, fn)
  if (!is.na(result$max_change) && max_refits == 1 && !result$tolerance_met) {
    # An id of its own: muffling this expected note leaves the failures of
    # `bias_adjust_tolerance` to be seen.
    .opal_inform("bias_adjust_approximate", sprintf(
      "%s(): refitted once. Another refit would change the bias adjustment of any deviation by at most %s, so the result is approximate. To refit until it settles: opal_bias_adjust(fit, %smax_refits = 5).",
      fn, format(signif(result$max_change, 2)),
      if (form == "ramp") "form = \"ramp\", " else ""))
  } else if (is.na(result$max_change) || !result$tolerance_met) {
    .opal_inform("bias_adjust_tolerance", sprintf(
      "%s(): the bias adjustment has not settled within `tolerance` = %s after %d refits (max_change %s).",
      fn, format(tolerance), result$n_refits,
      if (is.na(result$max_change)) "NA: the last refit has no valid standard errors" else
        format(signif(result$max_change, 3))))
  }
  .opal_obj_seal(x)
}

# Messages -----------------------------------------------------------------------------

# Deviations that were not estimated whose b the function `fn` changed. By
# the rule for b these are deviations fixed at 0.
.opal_inform_bias_fixed <- function(fit, x, fn) {
  counts <- vapply(.opal_bias_blocks_of(fit), function(block) {
    fixed <- !.opal_bias_estimated(fit, block$parameter)
    sum(.opal_bias_values(x, block)[fixed] != .opal_bias_values(fit, block)[fixed])
  }, integer(1))
  if (!any(counts > 0L)) return(invisible(NULL))
  what <- sprintf("%d %s %s", counts, names(counts),
                  ifelse(counts == 1L, "deviation", "deviations"))[counts > 0L]
  .opal_inform("bias_adjust_fixed", sprintf(
    "%s(): changed the bias adjustment of %s to 0: %s not estimated but fixed at 0, so %s no variance to correct for.",
    fn, paste(what, collapse = " and "), if (sum(counts) == 1L) "it is" else "they are",
    if (sum(counts) == 1L) "has" else "have"))
}

# What the functions above read of a model, from the new engine's inputs (R/engine-inputs.R):
# the deviations with their map, bias adjustments, lambdas and priors.
.opal_bias_engine_inputs <- function(engine) {
  # .opal_bias_blocks has the names of 0.2.0.
  names(engine$parameters) <- .opal_vector_name(names(engine$parameters), "0.2.0")
  names(engine$map) <- .opal_vector_name(names(engine$map), "0.2.0")
  engine$random <- .opal_vector_name(engine$random, "0.2.0")
  engine$priors$parameter <- .opal_vector_name(engine$priors$parameter, "0.2.0")
  priors <- unique(engine$priors$parameter[engine$priors$use])
  # The row of `settlement` that a deviation belongs to, by the map between them (R33).
  entries <- engine$deviation_map$entries
  settled <- match(entries$row[match(seq_along(engine$parameters$rdev_y), entries$column)],
                   engine$settlement$deviation)
  list(parameters = engine$parameters, map = engine$map, random = engine$random,
       data = list(bias_adj_y = engine$settlement$bias_adjustment[settled],
                   init_bias_adj_a = engine$initial_ages$bias_adjustment,
                   lambdas = list(rec = engine$options$lambda_recruitment,
                                  init_rec = engine$options$lambda_initial_recruitment,
                                  prior = engine$options$lambda_prior),
                   priors = lapply(match(priors, names(engine$parameters)), function(i) {
                     rows <- engine$priors[engine$priors$use &
                       engine$priors$parameter == names(engine$parameters)[i], , drop = FALSE]
                     lambda <- numeric(length(engine$parameters[[i]]))
                     lambda[rows$position] <- rows$lambda
                     list(index = i, lambda = lambda)
                   })))
}

# opal_setup(): penalised deviations with a bias adjustment of 1. From the new engine's
# inputs, so that a model that 0.2.0 cannot run has the message too.
.opal_setup_message_bias_adjustment <- function(engine, new = FALSE) {
  text <- .opal_informing(.opal_setup_text_bias_adjustment(engine, new))
  if (!is.null(text)) .opal_inform("setup_bias_adjustment", text)
  invisible(NULL)
}

# `new`: for an object of the new engine, where a weight and a shared deviation are no reason to
# refuse the fit.
.opal_setup_text_bias_adjustment <- function(engine, new) {
  inputs <- .opal_bias_engine_inputs(engine)
  # Silent where opal_bias_adjust() would refuse the fit.
  refused <- vapply(.opal_bias_blocks, function(block) {
    any(.opal_bias_estimated(inputs, block$parameter)) &&
      # Without a density there is nothing to adjust to.
      (if (new) .opal_bias_has_prior(inputs, block$parameter) || inputs$data$lambdas[[block$lambda]] == 0 else
        length(.opal_bias_refusals(inputs, block)) > 0L)
  }, logical(1))
  if (length(.opal_bias_random(inputs)) || any(refused)) return(NULL)
  affected <- vapply(.opal_bias_blocks, function(block) {
    free <- .opal_bias_estimated(inputs, block$parameter)
    b <- .opal_bias_values(inputs, block)[free]
    if (new && block$parameter == "rdev_y") {
      # Of each settlement: steps that share an estimate can have several values.
      entries <- engine$deviation_map$entries
      column <- entries$column[match(engine$settlement$deviation, entries$row)]
      b <- engine$settlement$bias_adjustment[column %in% which(free)]
    }
    # Every estimated one: a ramp with a maximum of 1 is a correct adjustment.
    any(free) && all(abs(b - 1) <= 1e-8, na.rm = TRUE)
  }, logical(1))
  if (!any(affected)) return(NULL)
  what <- paste(c("recruitment", "initial")[affected], collapse = " and ")
  sprintf(
    "The %s deviations are penalised fixed effects with a bias adjustment of 1: such a fit overstates unfished biomass (B0). After opal_fit(), opal_bias_adjust() refits with the Methot-Taylor adjustment.",
    what)
}

# The start of a fit or of sampling: integrated or sampled deviations need 1, or
# 1/m for one that m elements share. Values below that are warned about, and for
# shared deviations also values above it (the default for recruitment, 1, is).
# `sampled` is TRUE for MCMC, where every estimated deviation is sampled.
# Returns which blocks were warned about.
.opal_warn_bias_below_one <- function(x, sampled = FALSE) {
  # The new engine gives such deviations the adjustment that they need (R35).
  if (.opal_is_v7(x)) return(invisible(c(recruitment = FALSE, initial = FALSE)))
  found <- .opal_informing(.opal_bias_below_one(x, sampled))
  if (!is.null(found$text)) .opal_warn("bias_adjust_value", found$text)
  invisible(found$warned %||% c(recruitment = FALSE, initial = FALSE))
}

# `warned`, by block, and the warning's `text` (NULL when there is none).
.opal_bias_below_one <- function(x, sampled) {
  lambdas <- get_lambdas(.opal_data_of(x))
  low <- high <- character()
  shared <- FALSE
  warned <- c(recruitment = FALSE, initial = FALSE)
  for (key in names(.opal_bias_blocks)) {
    block <- .opal_bias_blocks[[key]]
    if (!sampled && !block$parameter %in% x$random) next
    # With another lambda on the deviations, 1/m is not what they need.
    if (lambdas[[block$lambda]] != 1) next
    free <- .opal_bias_estimated(x, block$parameter)
    if (!any(free)) next
    b <- .opal_bias_values(x, block)[free]
    map <- x$map[[block$parameter]]
    level <- if (is.null(map)) seq_along(b) else as.integer(map)[free]
    copies <- tabulate(level)[level]
    item <- function(which) {
      if (any(which)) sprintf(
        "%d of %d %s deviations (%s%s, mean %s)", sum(which), length(b), key,
        sprintf("`data$%s`", block$vector),
        if (is.null(.opal_data_of(x)[[block$vector]])) sprintf(" is absent, which means %d", block$absent) else "",
        format(signif(mean(b, na.rm = TRUE), 3)))
    }
    # The tolerance allows a rounded 1/m (0.333 for three steps).
    below <- item(!is.na(b) & b < 1 / copies - 1e-3)
    above <- item(!is.na(b) & copies > 1 & b > 1 / copies + 1e-3)
    warned[[key]] <- !is.null(below) || !is.null(above)
    shared <- shared || (warned[[key]] && any(copies > 1))
    low <- c(low, below)
    high <- c(high, above)
  }
  kind <- if (sampled) "sampled" else "integrated"
  text <- if (any(warned)) {
    paste0(
      if (length(low)) sprintf("Bias adjustment below 1 for %s deviations: %s. ", kind,
                               paste(low, collapse = "; ")),
      if (length(high)) sprintf(
        "Bias adjustment above 1/m for %s deviations that m steps or initial ages share: %s. Their mean recruitment or initial numbers are then too low. ",
        kind, paste(high, collapse = "; ")),
      "Integrated or sampled deviations need 1 (1/m for one that m steps or initial ages share). To set it, ",
      "give a data list with those values to opal_update(data = ), or in a configuration set parameter_values(cfg, \"recruitment_bias_adjustment\", init = 1) (one value per step where deviations are shared; initial deviations: \"initial_bias_adjustment\") and run opal_setup() again.")
  }
  list(warned = warned, text = text)
}

# Evaluates `code` without the opal_check() note that the initial deviations
# have no bias adjustment vector (#358), when the fit-start warning has said so.
.opal_muffle_init_note <- function(code, warned) {
  withCallingHandlers(code, opal_init_bias_adj_default = function(m) {
    if (isTRUE(warned[["initial"]])) invokeRestart("muffleMessage")
  })
}

# The warnings at the start of a fit: one call per opal_fit() or
# opal_multistart(). A configured object's composition samples were reported
# by opal_setup(). Returns which blocks had a bias warning.
.opal_warn_fit_start <- function(x) {
  if (!inherits(x, "opal_obj")) return(invisible(NULL))
  if (is.null(x$configuration$setup)) .opal_warn_compositions_without_catch(.opal_data_of(x))
  .opal_inform_sigma_r_estimated(x)
  .opal_warn_bias_below_one(x)
}

.opal_fit_start_classes <- c("opal_bias_adjust_value", "opal_composition_no_catch")

# For functions that fit or sample several models (opal_profile(), opal_grid(),
# opal_grid_mcmc()): evaluates `code`, one of the fits, without the warnings of
# the start of a fit, its message on an estimated `sigma_r` (#377), and
# opal_check()'s note on init_bias_adj_a, whose text is
# already in `said` (an environment shared by the fits). A text that differs
# between the models is given for each. With options(warn = 2) a warning stops
# its fit, so none is held back: every such fit then fails, not the first ones only.
# `every`: hold back any message or warning that was given, not only those named above.
.opal_say_once <- function(code, said, every = FALSE) {
  repeated <- function(condition) {
    text <- conditionMessage(condition)
    known <- text %in% said$text
    said$text <- c(said$text, text)
    known
  }
  messages <- c("opal_init_bias_adj_default", "opal_fit_sigma_r_estimated")
  withCallingHandlers(code,
    warning = function(w) {
      if ((every || inherits(w, .opal_fit_start_classes)) && repeated(w) &&
          getOption("warn") < 2) {
        invokeRestart("muffleWarning")
      }
    },
    message = function(m) {
      if ((every || inherits(m, messages)) && repeated(m)) invokeRestart("muffleMessage")
    })
}
