# Models and calls for the tests of MCMC on the new engine (test-mcmc-*v7.R).

mcmc_quiet <- function(...) {
  utils::capture.output(x <- s301_quiet(opal_mcmc(...)))
  x
}
# Draws around the start, without sampling.
mcmc_draws <- function(x, n = 20L, sd = 0.01, seed = 1L) {
  layout <- .opal_draw_layout(x)$env$last.par.best
  at <- s301_quiet(opal_rtmb(x, fresh = TRUE))$env$last.par.best
  set.seed(seed)
  out <- t(at + matrix(stats::rnorm(n * length(at), sd = sd), length(at)))
  colnames(out) <- .opal_expand_parameter_names(names(layout))
  out
}
mcmc_attach <- function(x, draws = mcmc_draws(x), ...) {
  s301_quiet(opal_attach_mcmc(x, draws, ..., check = FALSE))
}
# Changed draws `m` with the checksum that they have when opal stores them.
mcmc_stored <- function(m) {
  m$payload_id <- .opal_obj_hash(unclass(m)[setdiff(names(m), "payload_id")])
  m
}
# `x` with the check of its draws as an earlier version stored it, without the quantities.
mcmc_checked_before <- function(x) {
  record <- x$validation$mcmc
  record$metrics$quantities <- NULL
  record$payload_id <- .opal_obj_hash(record[setdiff(names(record), "payload_id")])
  x$validation$mcmc <- record
  .opal_obj_seal(x)
}
# `f` in place of SparseNUTS::sample_snuts(), with its arguments, against which opal_mcmc() checks.
mcmc_as_snuts <- function(f, real = SparseNUTS::sample_snuts) {
  out <- function() {
    call <- match.call(expand.dots = TRUE)
    call[[1L]] <- f
    eval(call, parent.frame())
  }
  formals(out) <- formals(real)
  out
}
# The matrix `draws` as a list that says with which bias adjustment they were sampled.
mcmc_with_bias <- function(draws, bias) {
  list(samples = array(draws, c(nrow(draws), 1L, ncol(draws)), list(NULL, NULL, colnames(draws))),
       bias_adjustment = bias)
}
# What opal_mcmc() gives to a sampler.
mcmc_given <- function(x, ...) {
  given <- NULL
  s301_quiet(opal_mcmc(x, sampler = function(...) {
    given <<- list(...)
    stop("captured")
  }, seed = 1, ...))
  given
}
mcmc_config <- function(random = FALSE, preset = "default", ...) {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = preset, ...)
  cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 800, 0.5), "catchability", 1, 1)
  if (random) s301_random(cfg) else cfg
}
mcmc_names <- function(x) .opal_expand_parameter_names(names(.opal_draw_layout(x)$env$last.par.best))

# Several versions of curves, partitions, shared and fixed deviations, a bundled model.
mcmc_models <- function() {
  shared <- mcmc_config(preset = "legacy")
  k <- which(shared$parameters$parameter == "recruitment_deviation")
  shared$parameters$share[k[c(2, 4)]] <- "two"
  shared$parameters$estimate[k[1]] <- FALSE
  # Random deviations of which one is fixed at a value.
  held <- mcmc_config(random = TRUE)
  k <- which(held$parameters$parameter == "recruitment_deviation")[2]
  held$parameters$estimate[k] <- FALSE
  held$parameters$random[k] <- FALSE
  held$parameters$init[k] <- 0.3
  list(shared = shared, random = mcmc_config(random = TRUE), held = held, parts = names_parts(),
       late = names_late(), opakapaka = setup_legacy_config("opakapaka"))
}
