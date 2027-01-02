# One draw of the random effects for the fast residuals of opal_osa() (#312) --------------
#
# dev/ENGINE-SPEC.md R7. If the model is true, one draw of the random effects from their
# distribution given all data has, together with the data, the distribution of the model. Given the
# draw the data then have their own distribution, and the residuals of the fixed-effect model at the
# draw are independent and standard normal. That is not so at the most likely random effects, or at
# their mean: these are closer to the data than the truth is. Catchability that is averaged over is
# drawn with them, so its first value needs no exception.
#
# A draw from the Laplace approximation alone is not good enough: for Opakapaka with 75 deviations
# it gave an index SDNR of 0.47, where the right one is 0.32 (#312). So the random effects are
# sampled, with the fixed effects held at the fit, from that approximation as the start and scale.
#
# Sources
# * A conditional draw to check the distribution of random effects: Waagepetersen (2006).
# * The sampler: SparseNUTS (Monnahan et al.), as opal_mcmc().

# What the chains have to reach: split R-hat of every random effect and of the log density, and the
# effective number of draws. One draw is used, so a few dozen independent ones show enough.
.opal_draw_limits <- list(rhat = 1.1, ess = 40)
# 75 steps were not enough in 2 of 5 tries for Opakapaka.
.opal_draw_lengths <- c(150L, 600L)

# `parameters` with the free random effects of `inputs` at one draw given all data, and the seconds of
# one `evaluation` of the model with the random effects integrated out. An error when
# the chains do not settle: residuals at such a draw could be wrong without a sign.
.opal_draw_random_effects <- function(inputs, parameters, objective = .opal_engine_objective,
                                      lengths = .opal_draw_lengths) {
  target <- .opal_draw_target(inputs, parameters, objective)
  .opal_inform_draw_time(target, lengths[1L])
  for (n in lengths) {
    # Each try from starts of its own.
    chains <- .opal_draw_chains(target, n)
    if (chains$settled) break
  }
  if (!chains$settled) {
    .opal_abort("osa_draw_unsettled", sprintf(paste(
      "opal_osa(): the draw of the random effects did not settle: after 2 chains of %d steps the",
      "largest R-hat is %s (limit %s) and the smallest effective number of draws %s (limit %s).",
      "There are no fast residuals of this model. The exact ones do not need the draw:",
      "opal_osa(x, method = \"one_step\")."), 2L * max(lengths), format(signif(chains$rhat, 3)),
      .opal_draw_limits$rhat, format(round(chains$ess)), .opal_draw_limits$ess))
  }
  # The last step of the first chain, the furthest from the start.
  list(parameters = target$parameters(chains$last), evaluation = target$evaluation)
}

# The model as a function of the random effects alone, at the fixed effects `parameters`, with the
# `variance` of the Laplace approximation at the most likely random effects.
.opal_draw_target <- function(inputs, parameters, objective) {
  .opal_with_tape_settings({
    laplace <- .opal_engine_object(inputs, objective, parameters, silent = TRUE)
    env <- laplace$env
    if (!is.finite(laplace$fn(laplace$par))) {
      .opal_abort("osa_draw_unsettled", paste(
        "opal_osa(): the most likely random effects were not found at the fit, so there are no",
        "residuals. Check the fit with opal_check()."))
    }
    best <- env$last.par
    # Away from the fit, as in the walks of the exact residuals.
    evaluation <- .opal_seconds(laplace$fn(laplace$par + 0.01))
    # A copy: TMB changes its matrix in place, and Matrix keeps an old factor in it.
    variance <- tryCatch(chol2inv(chol(as.matrix(env$spHess(best, random = TRUE)))),
                         error = function(e) NULL)
    if (is.null(variance)) {
      .opal_abort("osa_draw_unsettled", paste(
        "opal_osa(): at the fit the data and the priors do not say where some of the random effects",
        "are (their Hessian is not positive definite), so there are no fast residuals. Check the fit",
        "with opal_check()."))
    }
    held <- setdiff(names(parameters), inputs$random)
    map <- inputs$map
    map[held] <- lapply(parameters[held], function(x) factor(rep(NA, length(x))))
    at <- env$parList(par = best)[names(parameters)]
    object <- .opal_engine_object(inputs, objective, at, map = map, random = NULL, silent = TRUE)
  })
  list(object = object, evaluation = evaluation, variance = variance,
       parameters = function(par) object$env$parList(par)[names(parameters)])
}

# How long the draw will take, if that is more than half a minute: two chains of `n` steps and as many
# to adapt, each with about 20 gradients (7 to 31 for three assessment models).
.opal_inform_draw_time <- function(target, n) {
  par <- target$object$par
  gradient <- .opal_seconds(for (by in 1:3 * 1e-4) target$object$gr(par + by)) / 3
  seconds <- 2 * 2 * n * 20 * gradient
  if (seconds > 30) {
    .opal_inform("osa_expected_time", sprintf(paste(
      "opal_osa(): the random effects are drawn first, which is expected to take about %s, or longer",
      "if the chains do not agree at once."), .opal_format_duration(seconds)))
  }
}

# Two chains of `n` steps after as many to adapt, each from a start of its own, and whether they
# agree.
#
# The sampler is scaled by the variance above, as a dense matrix. Left to choose, it would calculate
# the same matrix again from differences of gradients. Its sparse form saves nothing: recruitment in all
# years is tied together by the data, and 97 to 99% of the elements of the precision are not 0 in
# Opakapaka and IO yellowfin (#312).
#
# The seed of the chains comes from the caller's random numbers, which go on from there: the sampler
# itself would leave them in a state that only this seed decides.
.opal_draw_chains <- function(target, n) {
  settings <- TMB::config(DLL = "RTMB")
  on.exit(do.call(TMB::config, c(settings, list(DLL = "RTMB"))))
  seed <- sample.int(.Machine$integer.max, 1L)
  q <- NULL
  utils::capture.output(suppressWarnings(suppressMessages(.opal_with_seed(
    seed, q <- SparseNUTS::sample_snuts(
      target$object, num_samples = n, num_warmup = n, chains = 2L, cores = 1L, seed = seed,
      init = "random", metric = if (length(target$object$par) > 1L) "dense" else "diag",
      Qinv = target$variance, skip_optimization = TRUE, print = FALSE, refresh = 0)))))
  # One that is not known is a failure, but the message has the others.
  known <- function(v, worst) if (all(is.na(v))) NA_real_ else worst(v, na.rm = TRUE)
  rhat <- q$monitor$rhat
  ess <- q$monitor$ess_bulk
  last <- q$samples[dim(q$samples)[1L], 1L, seq_along(target$object$par)]
  list(last = unname(last), rhat = known(rhat, max), ess = known(ess, min), samples = q$samples,
       settled = !anyNA(c(rhat, ess)) && max(rhat) <= .opal_draw_limits$rhat &&
         min(ess) >= .opal_draw_limits$ess)
}
