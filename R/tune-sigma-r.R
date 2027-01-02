# sigma_R of a penalised fit, found between refits (#377) ------------------------------
#
# The recruitment penalty is sum(dev^2) / (2 sigma_R^2) + n log(sigma_R). A
# penalised fit that estimates sigma_R minimises it over the *estimated*
# deviations, which vary less than recruitment does, so sigma_R comes out far too
# low. opal_tune_sigma_r() holds sigma_R fixed in every refit and moves it
# between them, by one of two rules:
#
# * "update": sigma_R^2 = var(dev) + mean(SE^2), the relation of Methot and Taylor
#   (2011), which r4ss also reports for SS3 fits;
# * "ss3": the value at which the slope of the objective of Stock Synthesis (Methot
#   and Wetzel 2013) is 0, with b computed again. Its penalty has sum(b) log(sigma_R)
#   instead of n log(sigma_R) (SS_popdyn.tpl line 62, SS_objfunc.tpl lines 759-763,
#   source b2b0b03). Usually, not always, this is a minimum with b held.
#
# The objective of opal is not changed. The functions of R/bias-adjustment.R give
# the bias adjustment b and run the refits.

.opal_sigma_methods <- c("update", "ss3")

# The rules ----------------------------------------------------------------------------

# The deviations that count: estimated and not at a bound, recruitment and
# initial ages together, with their standard error and bias adjustment `b`.
# Stock Synthesis also counts those that are fixed at a value other than 0, as it does
# recruitment deviations read from a file: "ss3" has them as rows with `estimated`
# FALSE. A deviation fixed at 0 stands for one that such a model does not have, and
# one of a block whose penalty has weight 0 has no part in the objective.
#
# One that several steps or ages share is one row, the first (#361). `weight`: how often the
# density of opal counts it, with the weight (lambda) of the block; 1 but for a weight on the new
# engine and a shared deviation under its legacy preset.
.opal_sigma_deviations <- function(x, mt, method) {
  blocks <- .opal_bias_blocks_of(x)
  se <- c(mt$se_y, mt$se_a)
  dev <- unlist(lapply(blocks, function(block) as.numeric(x$fit$parameters[[block$parameter]])))
  # On the new engine one at a bound has a standard error, but its value is not free.
  estimated <- !is.na(se)
  estimated[.opal_sigma_positions(x, mt$at_bound)] <- FALSE
  count <- if (method == "ss3") estimated | unlist(.opal_sigma_fixed(x)) else estimated
  first <- unlist(lapply(blocks, function(block) .opal_sigma_first_of_shared(x, block$parameter)))
  data.frame(dev = unname(dev), se = se, b = c(mt$b_y, mt$b_a), estimated = estimated,
             weight = unlist(lapply(blocks, function(block) .opal_sigma_weight(x, block)),
                             use.names = FALSE))[count & first, ]
}

# The deviations of `at`, positions by block, as positions among all.
.opal_sigma_positions <- function(x, at) {
  c(at$rdev_y, length(x$fit$parameters[[.opal_bias_blocks_of(x)$recruitment$parameter]]) +
      at$init_rdev_a)
}

# Whether an element is the first of those that share its estimate; TRUE for a fixed one.
.opal_sigma_first_of_shared <- function(x, parameter) {
  n <- length(x$parameters[[parameter]])
  .opal_deviation_element(x$map[[parameter]], n) == seq_len(n)
}

.opal_sigma_weight <- function(x, block) {
  n <- length(x$parameters[[block$parameter]])
  if (!.opal_is_v7(x)) return(rep(1, n))
  variance <- .opal_bias_prior_variance(x, block, n)
  # A fixed deviation that "ss3" counts is one that Stock Synthesis reads. One without a density
  # says nothing of sigma_r.
  ifelse(.opal_bias_estimated(x, block$parameter), ifelse(variance > 0, 1 / variance, 0), 1)
}

# The deviations that "ss3" counts though they are fixed, by block.
.opal_sigma_fixed <- function(x) {
  parameters <- if (is.null(x$fit$parameters)) x$parameters else x$fit$parameters
  lapply(.opal_bias_blocks_of(x), function(block) {
    .opal_bias_lambda(x, block) != 0 & !.opal_bias_estimated(x, block$parameter) &
      as.numeric(parameters[[block$parameter]]) != 0
  })
}

# The sigma_R that the deviations imply under "update". The variance of one with weight w is
# sigma_R^2 / w, so w times its square and its SE^2 is what counts.
.opal_sigma_update <- function(counted) {
  w <- counted$weight
  square <- sum(w * (counted$dev - mean(counted$dev))^2) / (nrow(counted) - 1)
  sqrt(square + mean(w * counted$se^2))
}

# Slope in log(sigma_R) of the penalty with weight w on log(sigma_R):
# w log(sigma_R) + sum(dev^2) / (2 sigma_R^2). SS3 has w = sum(b), opal the number
# of deviations.
.opal_sigma_penalty_slope <- function(dev, w, sigma_r) w - sum(dev^2) / sigma_r^2

# The slope in log(sigma_R) of SS3's objective at the fit `x`, from opal's:
# opal's penalty, over every element of the two blocks, is taken out and SS3's,
# over the deviations that count, put in. b is held, as in an SS3 run.
# With a weight w on the density of a deviation both have w times its square, and SS3's penalty
# has w b, as b is then at most 1 / w.
.opal_sigma_ss3_slope <- function(x, counted, sigma_r) {
  free <- .opal_sigma_free(x)
  own <- .opal_sigma_own_penalty(x)
  as.vector(free$object$gr(free$par))[free$position] -
    .opal_sigma_penalty_slope(own$dev, own$n, sigma_r) +
    .opal_sigma_penalty_slope(sqrt(counted$weight) * counted$dev, sum(counted$weight * counted$b),
                              sigma_r)
}

# What the penalty of opal has in the fit `x`: `n`, how often it counts log(sigma_R), and `dev`,
# the deviations times the root of their weight.
.opal_sigma_own_penalty <- function(x) {
  parts <- lapply(.opal_bias_blocks_of(x), function(block) {
    dev <- as.numeric(x$fit$parameters[[block$parameter]])
    count <- rep(1, length(dev))
    if (.opal_is_v7(x)) {
      terms <- x[["engine_inputs"]]$deviation_terms
      terms <- terms[terms$parameter == block$parameter, , drop = FALSE]
      count <- replace(0 * count, terms$position, terms$count)
    }
    count <- .opal_bias_lambda(x, block) * count
    list(n = sum(count), dev = sqrt(count) * dev)
  })
  list(n = sum(vapply(parts, `[[`, 1, "n")), dev = unlist(lapply(parts, `[[`, "dev")))
}

# The change in log(sigma_R) that "ss3" asks for. With slope g, sigma_R^2 (1 - g / n)
# equals mean(dev^2 + SE^2) plus what the rest of the objective asks for: a step of the
# form of the update, which stands still where g = 0. The step here is the same near
# the answer, but it is -g / (2 n) everywhere: g can be larger than n (a prior on
# sigma_R, or deviations with fixed values), and the slope of the change gives the
# standard error (.opal_sigma_probe()). It is not turned into a value of sigma_R, which
# can be too large for a number when a prior is very strong.
.opal_sigma_ss3 <- function(x, counted, sigma_r) {
  -.opal_sigma_ss3_slope(x, counted, sigma_r) / (2 * sum(counted$estimated))
}

# The tape of the fit `x` with log(sigma_R) as a free parameter.
.opal_sigma_free <- function(x) {
  x$map$log_sigma_r <- NULL
  if (.opal_is_v7(x)) {
    # Its prior counts, also where only those of estimated parameters do.
    x$engine_inputs$priors$use[x$engine_inputs$priors$parameter == "log_sigma_r"] <- TRUE
  }
  object <- .opal_make_tape(x, x$fit$parameters, x$map, x$random, silent = TRUE)
  list(object = object, par = object$par, position = which(names(object$par) == "log_sigma_r"))
}

# The standard error of log(sigma_R) under "ss3", with b held: from the Hessian of
# SS3's objective over the parameters that are not at a bound. The weight on
# log(sigma_R) is linear, so only the deviations that do not count change opal's
# Hessian. `se` is NA when the Hessian is not positive definite (SS3's objective, with
# b held, then has no minimum there) or cannot be computed; `problem` says which.
# `tolerance` is the gradient tolerance of the refits.
.opal_sigma_ss3_se <- function(x, counted, sigma_r, tolerance) {
  free <- .opal_sigma_free(x)
  k <- free$position
  hessian <- tryCatch(as.matrix(free$object$he(free$par)), error = function(e) NA_real_)
  if (!all(is.finite(hessian))) return(list(se = NA_real_, problem = "no_hessian"))
  own <- sum(.opal_sigma_own_penalty(x)$dev^2)
  hessian[k, k] <- hessian[k, k] + 2 * (sum(counted$weight * counted$dev^2) - own) / sigma_r^2
  # Left out: what is active at a bound, and any deviation held at one, as it does not
  # count (`counted` has no row for it).
  point <- .opal_bias_point(x, tolerance)
  deviation <- names(point$par) %in% vapply(.opal_bias_blocks_of(x), `[[`, "", "parameter")
  active <- append(point$active | (point$held & deviation), FALSE, after = k - 1L)
  se <- .opal_bias_se(list(object = list(he = function(par) hessian), par = free$par,
                           active = active))
  if (is.null(se)) list(se = NA_real_, problem = "no_minimum") else list(se = se[k])
}

# The search ---------------------------------------------------------------------------

# The largest standard error of log(sigma_R) of an answer. With 0.5, the 95% interval
# spans a factor of 7; with 1 it would be 50.
.opal_sigma_largest_se <- 0.5

# Finds the log(sigma_R) at which a refit implies the value it was given.
# `evaluate(value, state, share)` refits and returns `change`, log(implied / given);
# `b_change`, the largest difference between the bias adjustment that the refit used and
# the one it asks for; `n`, the number of estimated deviations that count; and `state`,
# a list which the next refit starts from. `failed` holds the reason when a refit gives
# no answer, and `advice` what can be done about it. `share` is how much of the way the
# refit goes from the last bias adjustment to the one asked for (.opal_sigma_share()).
#
# The next value is the zero of the line through the last two changes (a secant
# step). It is the change itself while there is no such line, or when the line
# leads away from an answer: at a minimum the change falls as sigma_R rises. Such a
# step is long enough for the next refit to give a new line. Without that, a line
# spoiled by a bias adjustment that still moved could stay, and the search creep.
#
# Settled: the bias adjustment and the distance to the zero of the line are
# within `tolerance`. A small change alone does not count. Towards sigma_R = 0 the
# change vanishes for any data, and slow steps are small far from the answer.
#
# Near the answer it is tested on either side (.opal_sigma_probe()). That also gives a
# better line than two refits on the way. The search goes to the zero of that line,
# lets the bias adjustment settle there, and moves again only if it has to. Whether it
# has settled is judged by the change at the value itself, divided by the slope of that
# line: on a curved relation the line's own zero can be far from the answer.
.opal_sigma_search <- function(evaluate, value, state, limits, tolerance, max_refits) {
  largest_step <- log(2)
  shortest_step <- 0.05
  # Two refits closer than this give no line: the error of the fits would count.
  closest <- max(tolerance, 1e-3)
  # So near to the answer it is tested on both sides.
  near <- max(tolerance, 0.01)
  path <- NULL
  last <- NULL
  slope <- NA_real_
  beyond <- 0L
  probe <- NULL
  probe_refits <- 0L
  share <- 1
  end <- function(outcome, failure = NULL) {
    list(outcome = outcome, reason = failure$failed, advice = failure$advice,
         value = value, state = state, path = path, probe = probe$path, probe_se = probe$se,
         n_refits = NROW(path) + probe_refits)
  }
  repeat {
    fit <- evaluate(value, state, share)
    if (!is.null(fit$failed)) {
      path <- rbind(path, .opal_sigma_path_row(value, NA_real_, NA_real_, NA_real_))
      return(end("failed", fit))
    }
    state <- fit$state
    if (!is.null(last) && abs(value - last$value) >= closest) {
      slope <- (fit$change - last$change) / (value - last$value)
    }
    tested <- !is.null(probe) && abs(value - probe$value) < shortest_step
    if (tested) slope <- probe$slope
    towards <- !is.na(slope) && slope < 0
    distance <- if (towards) -fit$change / slope else NA_real_
    path <- rbind(path, .opal_sigma_path_row(value, fit$change, distance, fit$b_change))
    # Refits at one value until its bias adjustment has settled, once tested.
    stay <- tested
    if (!tested && towards && max(abs(distance), fit$b_change) <= near) {
      probe <- .opal_sigma_probe(evaluate, value, state, fit$n, shortest_step, tolerance)
      probe_refits <- probe_refits + probe$n_refits
      if (!is.null(probe$failed)) return(end("failed", probe))
      state$was_at_bound <- probe$met
      if (probe$slope >= 0) return(end("uninformed"))
      tested <- TRUE
      slope <- probe$slope
      distance <- path$distance[nrow(path)] <- -fit$change / slope
    }
    # A bias adjustment that is off by e puts the change off by less than e, and so the
    # answer by less than e / |slope|.
    b_enough <- if (tested) tolerance * min(1, -slope) else tolerance
    b_settled <- tested && fit$b_change <= b_enough
    if (b_settled && abs(distance) <= tolerance) {
      return(end(if (.opal_sigma_held(probe, fit$change)) "settled" else "uninformed"))
    }
    # At a limit twice, the second time with the bias adjustment of the first.
    low <- value <= limits[1] && fit$change < 0
    high <- value >= limits[2] && fit$change > 0
    beyond <- if (low || high) beyond + 1L else 0L
    if (beyond == 2L) return(end(if (low) "collapsed" else "upper_limit"))
    if (nrow(path) >= max_refits) return(end("not_settled"))
    step <- if (tested && !stay) probe$distance else if (towards) distance else fit$change
    if (!towards && abs(step) < shortest_step) {
      step <- if (step < 0) -shortest_step else shortest_step
    }
    if (stay && !b_settled) step <- 0
    share <- .opal_sigma_share(share, fit$b_change, last$b_change, value - last$value, b_enough)
    last <- list(value = value, change = fit$change, b_change = fit$b_change)
    step <- min(max(step, -largest_step), largest_step)
    value <- min(max(value + step, limits[1]), limits[2])
  }
}

# How much of the way the next refit goes to the bias adjustment that the last one asked
# for. All of it, as a rule. But the adjustment of a poorly informed deviation can go
# round: used at 0 the refit asks for 0.1, and used at 0.1 for 0. When the difference
# does not shrink between two refits at almost the same sigma_R, the next one goes half
# as far, and so do all after it. What counts as settled stays the same: the difference
# between the adjustment a refit used and the one it asks for.
.opal_sigma_share <- function(share, b_change, last_b_change, move, enough) {
  if (is.null(last_b_change) || b_change <= enough) return(share)
  # A larger move of sigma_R changes the adjustment by itself.
  same_place <- abs(move) <= b_change / 10
  if (same_place && b_change > 0.9 * last_b_change) max(share / 2, 1 / 8) else share
}

# The refits `step` below and above `value`, near the answer, for .opal_sigma_held().
#
# The change is half the slope of the objective over the number of deviations n
# (.opal_sigma_ss3()), so its own slope s gives the curvature, -2 n s, and
# 1 / sqrt(-2 n s) is about the standard error of log(sigma_R). Where the change is
# almost 0 everywhere, it can be 0 anywhere.
.opal_sigma_probe <- function(evaluate, value, state, n, step, tolerance) {
  values <- value + c(-step, step)
  probe <- list(value = value, n_refits = 0L)
  for (v in values) {
    fit <- .opal_sigma_settle_b(evaluate, v, state, tolerance)
    probe$n_refits <- probe$n_refits + fit$n_refits
    if (!is.null(fit$failed)) {
      probe$failed <- sprintf("the refit at %s, to test the answer near it, failed: %s",
                              format(signif(exp(v), 3)), fit$failed)
      probe$advice <- fit$advice
      return(probe)
    }
    # The other side and the search after it know which deviations met a bound here.
    probe$met <- state$was_at_bound <- .opal_sigma_bounds_met(fit$state)
    probe$path <- rbind(probe$path, .opal_sigma_path_row(v, fit$change, NA_real_, fit$b_change))
    probe$change <- c(probe$change, fit$change)
  }
  change <- probe$change
  probe$slope <- diff(change) / diff(values)
  # From `value` to the zero of the line through the two.
  probe$distance <- -mean(change) / probe$slope
  probe$se <- if (probe$slope < 0) 1 / sqrt(-2 * n * probe$slope) else NA_real_
  probe
}

# Whether the answer is a minimum that the data hold in place. The refit below it has to
# ask for a higher value and the one above for a lower one (the slope of the objective
# goes from negative to positive), the `change` at the answer has to lie between
# theirs, and the standard error must not be too large. What the relation does
# between these three values is not seen.
.opal_sigma_held <- function(probe, change) {
  probe$change[1] > max(change, 0) && probe$change[2] < min(change, 0) &&
    probe$se <= .opal_sigma_largest_se
}

# Refits at one `value` until the bias adjustment moves less than the change that is
# measured there: with the adjustment of a neighbouring value, a nearly flat
# relation looks steep. A deviation at its bound can make the adjustment jump between 0
# and 1, and then the measured change jumps too: a large one is no reason to stop while
# the adjustment moves by more than .opal_sigma_b_loose, and what still does after 10
# refits is no measurement. The first ones go all of the way, also when
# the search no longer does: with an eighth of it, 10 refits would leave a third of
# the difference between the two values in every adjustment.
.opal_sigma_settle_b <- function(evaluate, value, state, tolerance) {
  share <- 1
  last_b_change <- NULL
  for (k in 1:10) {
    fit <- evaluate(value, state, share)
    if (!is.null(fit$failed)) break
    enough <- max(tolerance, min(abs(fit$change), .opal_sigma_b_loose))
    if (fit$b_change <= enough) break
    share <- .opal_sigma_share(share, fit$b_change, last_b_change, 0, enough)
    last_b_change <- fit$b_change
    state <- fit$state
  }
  fit$n_refits <- k
  if (is.null(fit$failed) && fit$b_change > max(tolerance, .opal_sigma_b_loose)) {
    fit$failed <- sprintf("its bias adjustment does not settle and still changes by %s",
                          format(signif(fit$b_change, 3)))
    if (length(.opal_sigma_at_bound_moves(fit$state, tolerance))) {
      fit$advice <- .opal_sigma_text_not_settled(fit$state, tolerance)
    }
  }
  fit
}

# The largest movement of the bias adjustment with which a refit beside the answer
# still measures the change there.
.opal_sigma_b_loose <- 0.1

# Refits on the way that point away from the answer: below it to a lower value, or
# above it to a higher one. Between them and the answer the slope changes its sign
# again, so there may be another answer. Values within `near` of the answer do
# not count, as the bias adjustment may not have settled there.
.opal_sigma_away <- function(path, value, near = 0.05) {
  side <- log(path$sigma_r) - value
  change <- log(path$implied / path$sigma_r)
  path$sigma_r[!is.na(change) & abs(side) > near & side * change > 0]
}

.opal_sigma_path_row <- function(value, change, distance, b_change) {
  data.frame(sigma_r = exp(value), implied = exp(value + change), distance = distance,
             b_change = b_change)
}

# The refits ---------------------------------------------------------------------------

# `x` with sigma_R fixed. Its bound and its phase go; what was estimated or a
# default becomes a value that opal_update() keeps. The bounds stay what they were:
# opal_update() makes default ones again when the map changes.
.opal_sigma_fix <- function(x) {
  new <- .opal_is_v7(x)
  if (new) x <- .opal_sigma_fix_v7(x)
  x$map$log_sigma_r <- factor(NA)
  if (!new) x$configuration$origins[c("parameters", "map")] <- "supplied"
  position <- which(names(x$fit$opt$par) == "log_sigma_r")
  if (!length(position)) return(x)
  x$fit$opt$par <- x$fit$opt$par[-position]
  x$bounds <- lapply(x$bounds, function(side) side[-position])
  # The new engine has them from the configuration.
  if (new) return(x)
  phases <- .opal_sigma_phases(x$phases, x$parameters, x$map)
  # A plan with a phase for sigma_R alone can be invalid without it.
  x["phases"] <- list(if (.opal_phases_valid(phases, x)) phases)
  x
}

# Whether the phases of `x` are those of its configuration, in either form.
.opal_phases_configured <- function(x) {
  sets <- function(phases) .opal_phase_sets(phases, x$parameters, x$map, .opal_phase_random(x))
  identical(sets(x$phases), sets(.opal_engine_inputs(x[["config"]])$phases))
}

# Whether the model `x` can have `phases`. `random`: what has to wait for the last phase.
.opal_phases_valid <- function(phases, x, random = .opal_phase_random(x)) {
  tryCatch({
    .opal_phase_sets(phases, x$parameters, x$map, random)
    TRUE
  }, error = function(e) FALSE)
}

# A phase plan without sigma_R, in either form of `phases` (see opal_obj()). `map` has
# sigma_R fixed.
.opal_sigma_phases <- function(phases, parameters, map) {
  if (is.null(phases)) return(NULL)
  drop <- function(p) {
    p <- p[setdiff(names(p), "log_sigma_r")]
    if (length(p)) p else list()
  }
  # Whether `p` leaves out an estimated parameter, which is then in phase 1, or free.
  others <- function(p) {
    any(vapply(setdiff(names(parameters), names(p)), function(name) {
      is.null(map[[name]]) || !all(is.na(map[[name]]))
    }, logical(1)))
  }
  if (.opal_phases_form(phases) == "explicit") {
    phases <- lapply(phases, drop)
    # A phase that only freed sigma_R repeats the one before it, or frees nothing.
    frees <- vapply(phases, function(p) {
      any(unlist(p, use.names = FALSE), na.rm = TRUE) || others(p)
    }, logical(1))
    return(phases[frees & !duplicated(phases)])
  }
  phases <- drop(phases)
  if (!length(phases)) return(NULL)
  # Phase numbers stay contiguous from 1.
  used <- sort(unique(c(if (others(phases)) 1, unlist(phases, use.names = FALSE))))
  lapply(phases, function(p) {
    p[] <- as.numeric(match(p, used))
    p
  })
}

# `x` as the next refit starts from it: the parameters are the last optimum, with
# the new sigma_R and each estimated deviation shifted so that recruitment,
# exp(dev - b sigma_R^2 / 2), stays what it was. With the deviations themselves, a
# higher sigma_R can start where the stock cannot support the catches.
.opal_sigma_start <- function(x, vectors, sigma_r) {
  old_sigma_r <- .opal_sigma_value(x)
  v7 <- .opal_is_v7(x)
  new <- x
  if (v7) {
    new <- .opal_set_bias(x, vectors, sigma_r)
  } else {
    data <- .opal_data_of(x)
    data[names(vectors)] <- vectors
    new["data"] <- list(data)
    new$parameters <- x$fit$parameters
    new$parameters$log_sigma_r[] <- log(sigma_r)
  }
  par <- x$fit$opt$par
  for (block in .opal_bias_blocks_of(x)) {
    free <- .opal_bias_estimated(x, block$parameter) &
      .opal_sigma_first_of_shared(x, block$parameter)
    if (!any(free)) next
    # One value per estimate, in the order of the map's levels.
    map <- x$map[[block$parameter]]
    level <- if (is.null(map)) seq_along(free) else as.integer(map)
    position <- which(names(par) == block$parameter)[level[free]]
    shift <- (.opal_bias_values(new, block) * sigma_r^2 -
                .opal_bias_values(x, block) * old_sigma_r^2) / 2
    shifted <- par[position] + shift[free]
    if (length(x$bounds$lower)) shifted <- pmax(shifted, x$bounds$lower[position])
    if (length(x$bounds$upper)) shifted <- pmin(shifted, x$bounds$upper[position])
    par[position] <- shifted
    # The new engine's parameters are those of the configuration.
    if (!v7) new$parameters[[block$parameter]][free] <- shifted
  }
  new$fit$opt$par <- par
  new
}

# The configuration, with `sigma_r` fixed, without it in its phases, in both their forms. A phase that
# only freed it frees nothing or repeats the one before, so it goes, and the numbers close up.
.opal_phases_without_sigma_r <- function(cfg) {
  free <- .opal_setup_free_phases(cfg)
  kept <- integer()
  for (k in which(colSums(free) > 0)) {
    if (!length(kept) || !identical(free[, k], free[, kept[length(kept)]])) kept <- c(kept, k)
  }
  p <- cfg$parameters
  p$phase[p$parameter == "sigma_r"] <- NA_integer_
  ph <- cfg$phases
  if (nrow(ph)) {
    other <- ph[!(ph$parameter %in% "sigma_r"), , drop = FALSE]
    # The table says how many phases there are, so each needs a row.
    for (k in setdiff(if (nrow(other)) kept, other$phase)) {
      row <- other[1L, , drop = FALSE]
      at <- which(p$parameter == row$parameter & .opal_key(p$quantity, p$version, p$target, p$group,
                                                           p$index) ==
                    .opal_key(row$quantity, row$version, row$target, row$group, row$index))[1L]
      row$phase <- k
      row$free <- free[at, k]
      other <- rbind(other, row)
    }
    other <- other[other$phase %in% kept, , drop = FALSE]
    other$phase <- match(other$phase, kept)
    # Without a second phase nothing is left to say, and the other form is not read in its place.
    cfg$phases <- if (length(kept) > 1L) other else ph[0L, , drop = FALSE]
    if (length(kept) < 2L) p$phase <- NA_integer_
  } else {
    p$phase <- match(p$phase, kept)
  }
  cfg$parameters <- p
  cfg
}

.opal_sigma_fix_v7 <- function(x) {
  # Phases given with opal_update() are the object's own.
  own <- !.opal_phases_configured(x)
  p <- x[["config"]]$parameters
  k <- p$parameter == "sigma_r"
  p$estimate[k] <- FALSE
  p$init[k] <- .opal_sigma_value(x)
  x$config$parameters <- p
  x$config <- .opal_phases_without_sigma_r(x[["config"]])
  model <- .opal_configured_model(x)
  # What opal only averages over can be in any phase.
  random <- setdiff(model$random, model$engine_inputs$averaged)
  if (own) {
    phases <- .opal_sigma_phases(x$phases, x$parameters, model$map)
    x["phases"] <- list(if (.opal_phases_valid(phases, model, random)) phases)
  } else if (!is.null(x$phases)) {
    phases <- .opal_engine_inputs(x[["config"]])$phases
    if (!.opal_phases_valid(phases, model, random)) {
      x$config$phases <- x[["config"]]$phases[0L, , drop = FALSE]
      x$config$parameters$phase <- NA_integer_
      phases <- NULL
    }
    x["phases"] <- list(phases)
  }
  x[c("engine_inputs", "map")] <- model[c("engine_inputs", "map")]
  x$parameters$log_sigma_r <- model$parameters$log_sigma_r
  x
}

.opal_sigma_value <- function(x) exp(unname(as.numeric(x$fit$parameters$log_sigma_r)[1]))

# One refit with sigma_R and b given, and what it implies: the `evaluate` of
# .opal_sigma_search(). `state` holds the last fit and the b that it asks for.
.opal_sigma_refit <- function(value, state, share, method, estimated, args, fn) {
  sigma_r <- exp(value)
  used <- .opal_sigma_between(state$x, state$vectors, share)
  x <- .opal_sigma_start(state$x, used, sigma_r)
  x <- tryCatch(do.call(.opal_bias_refit, c(list(x, used), args)),
                error = function(e) conditionMessage(e))
  if (is.character(x)) return(list(failed = paste("the refit stopped with an error:", x)))
  mt <- .opal_bias_compute(x, fn, estimated, strict = FALSE,
                           gradient_tolerance = args$check_args$gradient_tolerance)
  if (is.null(mt)) {
    return(list(failed = paste("the refit has no valid standard errors (it has not converged, or",
                               "its Hessian is not positive definite)")))
  }
  counted <- .opal_sigma_deviations(x, mt, method)
  if (sum(counted$estimated) < 2L) {
    return(list(failed = "fewer than two of the estimated deviations are not at a bound",
                advice = "Widen the bounds of the deviations."))
  }
  change <- switch(method, update = log(.opal_sigma_update(counted)) - value,
                   ss3 = .opal_sigma_ss3(x, counted, sigma_r))
  vectors <- .opal_bias_vectors(mt, x, "values", estimated)
  list(change = change, n = sum(counted$estimated),
       b_change = max(abs(.opal_sigma_b_change(x, vectors))),
       state = list(x = x, vectors = vectors, mt = mt, counted = counted,
                    was_at_bound = .opal_sigma_bounds_met(state)))
}

# The bias adjustment `share` of the way from the one of `x` to `asked`.
.opal_sigma_between <- function(x, asked, share) {
  if (share == 1) return(asked)
  for (block in .opal_bias_blocks_of(x)) {
    if (is.null(asked[[block$vector]])) next
    used <- .opal_bias_values(x, block)
    asked[[block$vector]] <- used + share * (asked[[block$vector]] - used)
  }
  asked
}

# How far `asked` is from the bias adjustment that the fit `x` used, per deviation.
.opal_sigma_b_change <- function(x, asked) {
  .opal_bias_in_use(x, asked) - .opal_bias_in_use(x, .opal_bias_of(x))
}

# The state before the first refit: `fit` with sigma_R fixed and, where the fit has
# valid standard errors, its Methot-Taylor b; else the b of its data. A fit that
# estimates sigma_R often has none, and no answer depends on them.
.opal_sigma_first_state <- function(fit, fn, estimated, tolerance) {
  mt <- .opal_bias_compute(fit, fn, estimated, strict = FALSE, gradient_tolerance = tolerance)
  vectors <- if (is.null(mt)) {
    .opal_bias_of(fit)
  } else {
    .opal_bias_vectors(mt, fit, "values", estimated)
  }
  list(x = .opal_sigma_fix(fit), vectors = vectors)
}

# Arguments and conditions -------------------------------------------------------------

.opal_sigma_check_arguments <- function(fn, method, start, max_refits, tolerance, limits, dots) {
  abort <- function(text) .opal_abort("tune_sigma_r_argument", sprintf("%s(): %s", fn, text))
  number <- function(x, n = 1L) is.numeric(x) && length(x) == n && all(is.finite(x)) && all(x > 0)
  if (!is.character(method) || length(method) != 1L || !method %in% .opal_sigma_methods) {
    .opal_abort("fn_option", sprintf("%s(): `method` must be \"update\" or \"ss3\".", fn))
  }
  if (!number(limits, 2L) || limits[1] >= limits[2]) {
    abort("`limits` must be two positive numbers, the lower one first.")
  }
  if (!is.null(start) && (!number(start) || start < limits[1] || start > limits[2])) {
    abort("`start` must be one value of sigma_R within `limits`.")
  }
  if (!number(max_refits) || max_refits != round(max_refits) || max_refits < 2) {
    abort("`max_refits` must be a whole number of at least 2.")
  }
  if (!number(tolerance)) abort("`tolerance` must be one positive number.")
  .opal_bias_check_args(dots, fn)
  invisible(NULL)
}

# One deviation has no variance. Known before the first refit, except for deviations
# that end at a bound (.opal_sigma_refit()).
.opal_sigma_check_number <- function(estimated, fn) {
  if (sum(unlist(estimated)) >= 2L) return(invisible(NULL))
  .opal_abort("tune_sigma_r_few_deviations", sprintf(
    "%s(): the fit estimates only one recruitment or initial deviation, and `sigma_r` is the standard deviation between them. Estimate more deviations, or fix `sigma_r` at a value from elsewhere.",
    fn))
}

# The first sigma_R: `start`, else the fit's when it was fixed. An estimated one is
# the value that is too low, so opal's default is used instead.
.opal_sigma_first_value <- function(fit, start, limits) {
  if (is.null(start)) {
    estimated <- any(.opal_bias_estimated(fit, "log_sigma_r"))
    start <- if (estimated) 0.6 else .opal_sigma_value(fit)
  }
  log(min(max(start, limits[1]), limits[2]))
}

# No estimate: an error that says why, with the refits as `path`.
.opal_sigma_abort <- function(found, fn, method, limits, max_refits, tolerance) {
  last <- utils::tail(found$path, 1L)
  advice <- "Estimate the deviations as random effects if the model can afford it, or fix `sigma_r` at a value from elsewhere and show how much it matters."
  number <- function(x) format(signif(x, 3))
  text <- switch(found$outcome,
    collapsed = sprintf(
      "`sigma_r` collapsed: at the lower limit of %s the refit still asks for a lower value. %s %s",
      number(limits[1]), .opal_sigma_text_collapsed(found$path, tolerance), advice),
    uninformed = sprintf(
      "The refits settle at `sigma_r` = %s, but values far from it fit about as well%s: the data hold little information on it. %s",
      number(last$sigma_r), .opal_sigma_text_se(found$probe_se), advice),
    upper_limit = sprintf(
      "`sigma_r` ran to the upper limit of %s, and the refit there still asks for a higher value. %s",
      number(limits[2]), advice),
    not_settled = sprintf(
      "`sigma_r` has not settled within `tolerance` = %s after %d refits (last value %s, which implies %s; the bias adjustment still changes by %s). %s %s",
      number(tolerance), max_refits, number(last$sigma_r), number(last$implied),
      number(last$b_change), .opal_sigma_text_not_settled(found$state, tolerance), advice),
    failed = sprintf("Refit %d, with `sigma_r` = %s: %s. %s",
                     nrow(found$path), number(last$sigma_r), sub("[.]$", "", found$reason),
                     found$advice %||% "Try another `start`."))
  id <- switch(found$outcome, collapsed = "tune_sigma_r_collapsed",
               upper_limit = "tune_sigma_r_upper_limit", uninformed = "tune_sigma_r_uninformed",
               not_settled = "tune_sigma_r_not_settled", failed = "tune_sigma_r_failed")
  condition <- .opal_condition(id, sprintf(
    "%s(): no estimate of `sigma_r` with method \"%s\". %s", fn, method, text), "error")
  class(condition) <- append(class(condition), "opal_tune_sigma_r_no_estimate", after = 1L)
  condition$method <- method
  condition$path <- found$path
  condition$last_fit <- .opal_sigma_last_fit(found, method)
  stop(condition)
}

# Why a search collapsed. A refit that asked for a higher value than it was given
# shows that there may be an answer above it.
.opal_sigma_text_collapsed <- function(path, tolerance) {
  up <- path$sigma_r[which(log(path$implied / path$sigma_r) > tolerance)]
  if (!length(up)) {
    return("The data do not show more variation between the deviations than their standard errors explain, or `sigma_r` is below the limit.")
  }
  sprintf(
    "But the refit at %s asked for a higher value, so there may be an answer above it: try that as `start`, or a higher one.",
    format(signif(max(up), 3)))
}

.opal_sigma_text_se <- function(se) {
  if (is.null(se) || is.na(se) || se <= .opal_sigma_largest_se) return("")
  sprintf(" (approximate standard error of `log(sigma_r)` %s, above %s)", format(signif(se, 3)),
          format(.opal_sigma_largest_se))
}

# What can help a search that has not settled. More refits do not when a deviation moves
# on and off its bound: at the bound its adjustment is 0, which moves it off again.
.opal_sigma_text_not_settled <- function(state, tolerance) {
  names <- .opal_sigma_at_bound_moves(state, tolerance)
  if (!length(names)) return("Allow more with `max_refits`, or try another `start`.")
  sprintf(paste("More refits will not help: the bias adjustment of %s is 0 at a bound and not",
                "off it, so it goes to and fro. Widen the bounds of the deviations."),
          .opal_enumerate(names, quote = TRUE))
}

# The deviations at a bound in the last refit or in any before it, by block. When the
# refits go only part of the way, one can need several to come back to its bound.
.opal_sigma_bounds_met <- function(state) {
  now <- state$mt$at_bound
  before <- state$was_at_bound
  list(rdev_y = union(before$rdev_y, now$rdev_y),
       init_rdev_a = union(before$init_rdev_a, now$init_rdev_a))
}

# Those of them whose adjustment still moves.
.opal_sigma_at_bound_moves <- function(state, tolerance) {
  if (is.null(state$mt)) return(character())
  bound <- .opal_sigma_positions(state$x, .opal_sigma_bounds_met(state))
  moves <- which(abs(.opal_sigma_b_change(state$x, state$vectors)) > tolerance)
  moves <- moves[moves %in% bound]
  if (.opal_is_v7(state$x)) {
    tables <- .opal_bias_tables(state$x, state$mt)
    return(c(tables$recruitment$label, tables$initial$label)[moves])
  }
  length_y <- length(state$x$fit$parameters$rdev_y)
  ifelse(moves <= length_y, sprintf("rdev_y[%d]", moves),
         sprintf("init_rdev_a[%d]", moves - length_y))
}

# The last refit, for the condition, so that the time spent is not lost. Its record
# says that it holds no estimate. NULL when no refit succeeded.
.opal_sigma_last_fit <- function(found, method) {
  if (is.null(found$state$counted)) return(NULL)
  x <- found$state$x
  x$fit$diagnostics$sigma_r_tuning <- list(
    method = method, outcome = found$outcome, sigma_r = NA_real_, path = found$path,
    note = "The search ended without an estimate: `sigma_r` is fixed at the last value whose refit succeeded.")
  .opal_obj_seal(x)
}

# A settled search with a refit that may show a second answer.
.opal_sigma_warn_several <- function(found, fn, method) {
  away <- .opal_sigma_away(found$path, found$value)
  if (!length(away)) return(FALSE)
  away <- unique(vapply(signif(away, 3), format, ""))
  .opal_warn("tune_sigma_r_several", sprintf(
    "%s(): method \"%s\" may have more than one answer. This is `sigma_r` = %s, but the %s at %s pointed away from it. Compare the results of several values of `start`.",
    fn, method, format(signif(exp(found$value), 3)),
    if (length(away) == 1L) "refit" else "refits", .opal_enumerate(away)))
  TRUE
}

# Why an answer of "ss3" has no standard error with b held, for the record; NA when it
# has one. `problem` is that of .opal_sigma_ss3_se().
.opal_sigma_se_note <- function(problem) {
  if (is.null(problem)) return(NA_character_)
  switch(problem,
    no_minimum = "With the bias adjustment held, as Stock Synthesis holds it, the objective has no minimum at this value.",
    no_hessian = "The Hessian of the objective could not be computed.")
}

# The answer and how well the data determine it, with the prior on sigma_R where
# there is one that the method uses.
.opal_inform_sigma_r_found <- function(sigma_r, se, fn, method, prior = FALSE) {
  number <- function(x) format(signif(x, 3))
  .opal_inform("tune_sigma_r_found", sprintf(
    "%s(): `sigma_r` = %s with method \"%s\". The approximate standard error of `log(sigma_r)` is %s, a 95%% interval of %s to %s. The interval describes the fit close to this value. Values well below it can still fit about as well: compare fits with `sigma_r` fixed there.%s",
    fn, number(sigma_r), method, format(signif(se, 2)), number(sigma_r * exp(-1.96 * se)),
    number(sigma_r * exp(1.96 * se)),
    if (prior) " Both include the prior on `sigma_r`: they do not show what the data alone say." else ""))
}

# opal_fit(): a penalised fit that estimates sigma_R. Deviations that are random
# effects are integrated out and do not pull it down.
.opal_inform_sigma_r_estimated <- function(x) {
  # Which blocks are penalised, and whether opal_tune_sigma_r() would accept the fit.
  found <- .opal_informing({
    blocks <- .opal_bias_blocks_of(x)
    n <- vapply(blocks, function(block) {
      sum(.opal_bias_estimated(x, block$parameter))
    }, integer(1))
    penalised <- vapply(blocks, function(block) {
      !block$parameter %in% x$random && .opal_bias_lambda(x, block) > 0
    }, logical(1))
    refused <- vapply(blocks[n > 0L], function(block) {
      length(.opal_bias_refusals(x, block)) > 0L
    }, logical(1))
    list(penalised = any(.opal_bias_estimated(x, "log_sigma_r")) && any(penalised & n > 0L),
         tune = sum(n) > 1L && !any(refused) && !length(.opal_bias_random(x)))
  })
  if (!isTRUE(found$penalised)) return(invisible(NULL))
  .opal_inform("fit_sigma_r_estimated", paste(
    "`sigma_r` is estimated together with recruitment deviations that are penalised fixed",
    "effects: the estimate is far too low, or ends at its lower bound. Estimate the deviations",
    if (found$tune) {
      "as random effects, or fix `sigma_r`, fit, and let opal_tune_sigma_r() find it."
    } else {
      "as random effects, or fix `sigma_r`."
    }))
}

# Whether sigma_R has a prior that would count if it were estimated.
.opal_sigma_has_prior <- function(x) {
  x$map$log_sigma_r <- NULL
  .opal_bias_has_prior(x, "log_sigma_r")
}

# A prior on sigma_R has no part in the update.
.opal_inform_sigma_r_prior <- function(x, fn) {
  if (.opal_sigma_has_prior(x)) {
    .opal_inform("tune_sigma_r_prior", sprintf(
      "%s(): the prior on `sigma_r` is not used by method \"update\"; method \"ss3\" uses it.", fn))
  }
}

# The function --------------------------------------------------------------------------

#' Find sigma_R for a penalised fit
#'
#' Finds the standard deviation of recruitment, `sigma_r`, of a model whose
#' recruitment deviations are penalised fixed effects. It refits with `sigma_r`
#' fixed, takes the value and the bias adjustment that the refit implies, and
#' repeats this until both settle. The result is an ordinary fit with `sigma_r`
#' **fixed** at the answer and the adjustment that belongs to it.
#'
#' @details
#' A penalised fit that estimates `sigma_r` as a parameter gives a value far too
#' low, or its lower bound: poorly informed deviations are pulled towards 0, so
#' the estimates vary less than recruitment does. What is missing is their
#' uncertainty.
#'
#' **Methods.** In both, the bias adjustment is `b = 1 - SE^2 / sigma_r^2`
#' (Methot and Taylor 2011; see [methot_taylor_ramp()]), computed again after
#' every refit.
#' * `"update"` sets `sigma_r` to `sqrt(var(dev) + mean(SE^2))`, from the
#'   deviations and their standard errors.
#' * `"ss3"` uses the objective of Stock Synthesis (Methot and Wetzel 2013), whose
#'   penalty counts `log(sigma_r)` `sum(b)` times instead of once per deviation. Use
#'   it to compare with a Stock Synthesis model that estimates `sigma_r`. The answer
#'   is the value at which the slope of that objective in `log(sigma_r)` is 0, going
#'   from negative to positive, when `b` is computed again at every value. The slope
#'   counts `sigma_r` everywhere it enters, so also in mean recruitment through `b`.
#'   opal's own objective is not changed: no refit estimates `sigma_r`.
#'
#' **`"ss3"` can differ from the estimate of a Stock Synthesis run.** opal calculates the
#' bias adjustment again at every `sigma_r` it tries, while Stock Synthesis keeps it fixed
#' during a run. So the estimate of Stock Synthesis can be another value, and where the
#' data say little there may be none: with `b` fixed, its objective can have no minimum.
#' The result then has no standard error with `b` fixed, and its record says why
#' (`se_note`).
#'
#' **How well the data determine it.** The function says, for both methods, the approximate
#' standard error of `log(sigma_r)` at the answer. When it is above 0.5 (a 95%
#' interval that spans a factor of 7) there is no estimate. The standard error is
#' local: a value near 0 can still fit about as well when it is smaller than that.
#' Fits with `sigma_r` fixed at some low values show whether results depend on it.
#' Under `"ss3"` it includes the prior on `sigma_r`, if there is one: a strong prior
#' alone can then bring it below 0.5, and the message says so.
#'
#' **How well they do.** From data simulated with a known `sigma_r` from the fitted
#' opakapaka model, 20 data sets per row, both methods gave an answer for all but one
#' (true value 0.3, a tenth of the composition data). The table has the mean error of
#' `sigma_r` in percent, with its standard error, and that of B0, whose standard error
#' is 1 to 2:
#'
#' | True `sigma_r` | Composition data | `"update"` | B0 | `"ss3"` | B0 |
#' | --- | --- | --- | --- | --- | --- |
#' | 0.3 | all | -3 (4) | -1 | -4 (4) | -1 |
#' | 0.3 | a tenth | -1 (6) | -2 | -1 (6) | -2 |
#' | 0.6 | all | -3 (2) | -4 | -6 (2) | -4 |
#' | 0.6 | a tenth | -6 (3) | -7 | -9 (3) | -7 |
#' | 0.9 | all | -3 (2) | 0 | -8 (2) | -3 |
#' | 0.9 | a tenth | -4 (2) | -6 | -11 (2) | -8 |
#'
#' A penalised fit that estimates `sigma_r` was 38 to 74% too low in 600 such data
#' sets, where it gave a value at all. On six data sets of Indian Ocean yellowfin
#' with 0.6 the errors were 0 (2) and -3 (2). The data came from the model
#' that was fitted, so real errors are larger. A model with several optima has a
#' `sigma_r` for each: see [opal_multistart()].
#'
#' **Random effects are better where the model can afford them**: opal then
#' estimates `sigma_r` by integrating the deviations out, with a standard error
#' that the other estimates share. This function refuses such a fit.
#'
#' **Which deviations count.** The estimated recruitment and initial-age
#' deviations (`rdev_y`, `init_rdev_a`), taken together. Those that the map
#' fixes at 0 do not count. One that it fixes at another value keeps its value and
#' bias adjustment (see [methot_taylor_ramp()]). `"ss3"` counts it with that adjustment,
#' as Stock Synthesis does with deviations it reads, unless the recruitment lambda of its
#' block is 0; `"update"` does not. A deviation at a bound does not count in either
#' method, while Stock Synthesis would count its square.
#' One that moves on and off its bound keeps the search from settling: widen its bounds.
#' At least two estimated deviations are needed.
#' Fits that [methot_taylor_ramp()] refuses are refused here: random effects, a
#' recruitment lambda other than 1, a prior on the deviations, or several steps
#' or ages sharing one deviation. A fit that has not converged is accepted,
#' because one that estimates `sigma_r` often has not; every refit has to
#' converge.
#'
#' **On the new engine** (`opal_setup(engine = "event_walk")`) a deviation that several
#' steps or ages share counts once, in the sums and in the number of deviations. With a
#' weight on the deviations the squares and `b` are multiplied by it. Only a prior on the
#' deviations, and a weight under the legacy preset, are refused.
#'
#' **When there is no estimate** the function stops with an error that says why,
#' and returns nothing. All these errors have the class
#' `opal_tune_sigma_r_no_estimate`, and the refits so far in the element `path`
#' of the condition. Its element `last_fit` is the last refit, so that the time
#' spent is not lost; **it is not an estimate**, and its record says so. The reasons:
#' * `opal_tune_sigma_r_collapsed`: at the lower one of `limits` the refit still
#'   asks for a lower value;
#' * `opal_tune_sigma_r_upper_limit`: the same at the upper one;
#' * `opal_tune_sigma_r_uninformed`: the search settles, but refits 5% below
#'   and above do not both point back to it, or only weakly (an approximate
#'   standard error of `log(sigma_r)` above 0.5);
#' * `opal_tune_sigma_r_not_settled`: `max_refits` was reached;
#' * `opal_tune_sigma_r_failed`: a refit did not converge, or has no valid
#'   standard errors, or the bias adjustment of a refit beside the answer does not
#'   settle.
#'
#' **When it has settled.** The next value of `sigma_r` is the zero of the line
#' through the last two changes, which takes far fewer refits than using each
#' implied value in turn. The function stops when the bias adjustment still moves by at
#' most `tolerance`, and the distance in `log(sigma_r)` to the zero of that line
#' is at most `tolerance`. A small change alone is not enough: the change also
#' vanishes as `sigma_r` goes to 0, whatever the data. Refits about 5%
#' below and above the answer test that it holds; they are not counted in `max_refits`
#' and are 2 to 20 more. What happens between those two refits is not seen: two answers
#' less than 5% apart count as one. When the bias adjustment of a deviation goes
#' to and fro between refits, each refit goes only half as far; what counts as settled
#' stays the same.
#'
#' **More than one answer.** The function returns the one that it reaches from `start`.
#' It warns (`opal_tune_sigma_r_several`) when a refit on the way pointed away from
#' it, which can also be the bias adjustment that had not settled yet. It does not search
#' for others: try several values of `start`.
#'
#' **Uncertainty.** `sigma_r` is fixed in the result, so intervals of `B0`,
#' depletion and other quantities treat it as known. In the study behind this
#' function (100 data sets per case, method `"update"`), nominal 95% intervals held
#' the true value of B0 in 90 to 96% of the opakapaka data sets and in 85% of the
#' yellowfin ones (88% with `sigma_r` fixed at the truth).
#'
#' **Priors.** A prior on `sigma_r` is part of the objective of `"ss3"`.
#' `"update"` does not use it, and says so. The bounds of `sigma_r` in the model
#' are not used; `limits` are.
#'
#' **Keeping the result in a configuration.** On the new engine the result has a
#' configuration of its own, `tuned$config`, with `sigma_r` fixed at the answer and the
#' adjustment in its rows. With the engine of opal 0.2.0, to build the tuned model from the
#' configuration `cfg` of `fit`:
#'
#' ```
#' cfg <- init_from(cfg, tuned, fixed = "replace")
#' cfg <- parameter_values(cfg, "sigma_r", estimate = FALSE)
#' cfg <- parameter_values(cfg, "recruitment_bias_adjustment",
#'                         init = tuned$data$bias_adj_y)
#' cfg <- parameter_values(cfg, "initial_bias_adjustment",
#'                         init = tuned$data$init_bias_adj_a)
#' rebuilt <- opal_obj(opal_setup(cfg))
#' ```
#'
#' For a model without initial deviations, leave out the
#' `"initial_bias_adjustment"` lines.
#'
#' @param fit A fitted `opal_obj` with deviations as fixed effects. `sigma_r` may
#'   be fixed or estimated in it.
#' @param method `"update"` or `"ss3"`; see Details.
#' @param start The first value of `sigma_r`. `NULL` (the default) takes the value of
#'   `fit` when it is fixed there, and 0.6 when it was estimated.
#' @param max_refits Most refits until the search settles, a whole number of at
#'   least 2. The refits that test the answer come on top.
#' @param tolerance Largest distance to the answer, in `log(sigma_r)`, and largest
#'   change of the bias adjustment, at which the search has settled.
#' @param limits The lowest and highest `sigma_r` that count as an answer.
#' @param ... Arguments of [opal_fit()] for the refits (`control`, `n_passes`,
#'   `newton_steps`, `check`, `check_args`, `verbose`), as in
#'   [opal_bias_adjust()]. The fit check runs once, on the last refit.
#' @return A new fitted `opal_obj` with `sigma_r` fixed; `fit` is not modified.
#'   Posterior draws and derived results are dropped, as they belong to the old
#'   model. As in every `opal_obj`, `x$parameters` holds the values from which the last
#'   refit started, and `x$fit$parameters` the estimates.
#'   A phase that only freed `sigma_r` is gone. On the new engine the configuration of
#'   the result has the phases too, but not those that [opal_update()] gave the object:
#'   the object keeps these.
#'   `x$fit$diagnostics$sigma_r_tuning` records `method`; `outcome`
#'   (`"settled"`); `sigma_r`; `approximate_se`, the standard error of `log(sigma_r)`
#'   from the refits beside the answer; `se_log_sigma_r`, for `"ss3"` the one with `b`
#'   fixed as in Stock Synthesis (`NA` when there is none, and for `"update"`), and
#'   `se_note`, why `"ss3"` has none;
#'   `n_deviations`, how many estimated ones count; `sum_b`, the sum of the
#'   adjustments that count; `bias_adj_y` and `init_bias_adj_a`,
#'   those of the last refit (on the new engine the tables `recruitment` and `initial`, as
#'   in [methot_taylor_ramp()]); `path`, a table with one row per refit of the search
#'   (`sigma_r`; the `implied` value; the `distance` to the answer in `log(sigma_r)`;
#'   and `b_change`, the largest change of the bias adjustment); `probe`, the same for
#'   the two values about 5% below and above the answer; `several`, whether there may
#'   be another answer; `n_refits`, with those of the probe; `tolerance`;
#'   `limits`; and `first`, the `par`, `objective`, `B0` and `sigma_r` of `fit`.
#' @references Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
#'   variability of estimated recruitments in fishery assessment models. Can.
#'   J. Fish. Aquat. Sci. 68: 1744-1760. \doi{10.1139/f2011-092} (the bias
#'   adjustment, and the relation behind `"update"`; the package r4ss reports the
#'   same quantity for Stock Synthesis fits)
#'
#'   Methot, R.D. Jr. and Wetzel, C.R. 2013. Stock synthesis: A biological and
#'   statistical framework for fish stock assessment and fishery management.
#'   Fish. Res. 142: 86-99. \doi{10.1016/j.fishres.2012.10.012} (the weighting
#'   of `"ss3"`)
#' @family assessment workflow
#' @seealso [opal_bias_adjust()], which keeps `sigma_r` as it is
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' \donttest{
#' tuned <- opal_tune_sigma_r(assessment)
#' tuned$fit$diagnostics$sigma_r_tuning$sigma_r
#' tuned$fit$diagnostics$sigma_r_tuning$path
#' }
#' @export
opal_tune_sigma_r <- function(fit, method = c("update", "ss3"), start = NULL,
                              max_refits = 40L, tolerance = 1e-3, limits = c(0.05, 3), ...) {
  fn <- "opal_tune_sigma_r"
  if (missing(method)) method <- "update"
  .opal_sigma_check_arguments(fn, method, start, max_refits, tolerance, limits, list(...))
  estimated <- .opal_bias_check_fit(fit, fn)
  .opal_sigma_check_number(estimated, fn)
  # Fixed deviations that "ss3" counts need the penalty that it takes out, too.
  if (method == "ss3") .opal_bias_check_formula(fit, fn, Map(`|`, estimated, .opal_sigma_fixed(fit)))
  if (method == "update") .opal_inform_sigma_r_prior(fit, fn)
  args <- .opal_bias_refit_args(fit, fn, ...)
  # The fit check runs once, on the last refit.
  check <- args[["check"]] %||% TRUE
  args$check <- FALSE
  said <- new.env()
  found <- .opal_count_steps(.opal_bias_warn_once(.opal_bias_progress(.opal_sigma_search(
    function(value, state, share) {
      .opal_sigma_refit(value, state, share, method, estimated, args, fn)
    },
    value = .opal_sigma_first_value(fit, start, limits),
    state = .opal_sigma_first_state(fit, fn, estimated, args$check_args$gradient_tolerance),
    limits = log(limits), tolerance = tolerance, max_refits = max_refits), check)), said)
  .opal_inform_steps(fn, said)
  if (found$outcome != "settled") {
    .opal_sigma_abort(found, fn, method, limits, max_refits, tolerance)
  }
  several <- .opal_sigma_warn_several(found, fn, method)
  x <- found$state$x
  held <- list(se = NA_real_)
  if (method == "ss3") {
    held <- .opal_sigma_ss3_se(x, found$state$counted, .opal_sigma_value(x),
                               args$check_args$gradient_tolerance)
  }
  if (check) x <- .opal_run_check(x, "fit", args$check_args)
  x$fit$diagnostics$sigma_r_tuning <- .opal_sigma_record(fit, x, found, method, tolerance, limits,
                                                              several, held)
  if (.opal_is_v7(fit)) .opal_inform_shared_sd(x, fn)
  .opal_inform_bias_fixed(fit, x, fn)
  .opal_inform_sigma_r_found(.opal_sigma_value(x), found$probe_se, fn, method,
                             prior = method == "ss3" && .opal_sigma_has_prior(x))
  .opal_obj_seal(x)
}

# What opal_tune_sigma_r() stores with its result.
.opal_sigma_record <- function(fit, x, found, method, tolerance, limits, several, held) {
  counted <- found$state$counted
  bias <- if (.opal_is_v7(x)) .opal_bias_tables(x, found$state$mt, .opal_bias_of(x)) else
    .opal_bias_of(x)
  c(list(method = method, outcome = found$outcome, sigma_r = .opal_sigma_value(x),
       approximate_se = found$probe_se, se_log_sigma_r = held$se,
       se_note = .opal_sigma_se_note(held$problem),
       n_deviations = sum(counted$estimated), sum_b = sum(counted$weight * counted$b)), bias, list(
       path = found$path, probe = found$probe,
       several = several, n_refits = found$n_refits, tolerance = tolerance, limits = limits,
       first = list(par = fit$fit$opt$par, objective = fit$fit$opt$objective,
                    B0 = .opal_fit_B0(fit), sigma_r = .opal_sigma_value(fit))))
}
