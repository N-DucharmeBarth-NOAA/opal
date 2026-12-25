# Shared by test-io-yft-random-effects.R and the script that made its stored values
# (data-raw/generate-io-yft-random-effects-reference.R): small versions of the reference
# fits of dev/vignettes/io-yft-random-effects.qmd (#340).

# The article's model: the refined model without its bias adjustment (every b is 1),
# sigma_R estimated with a lognormal prior.
io_yft_re_object <- function() {
  env <- new.env(parent = globalenv())
  suppressMessages(suppressWarnings(io_yft_eval_chunks(
    c("data", "r-biology", "r-weights", "r-q", "r-selectivity", "r-mirror", "r-growth"), env)))
  cfg <- env$cfg_r
  cfg$parameters$estimate[cfg$parameters$parameter == "sigma_r"] <- TRUE
  cfg <- opal::priors(cfg, "sigma_r", prior = "lognormal", par1 = 0.6, par2 = 1)
  suppressMessages(suppressWarnings(opal::opal_obj(opal::opal_setup(cfg))))
}

io_yft_re_start <- function(x, mode) {
  start <- x$parameters
  for (name in unique(names(mode))) {
    values <- mode[names(mode) == name]
    index <- if (is.null(x$map[[name]])) seq_along(values) else as.integer(x$map[[name]])
    start[[name]][!is.na(index)] <- values[index[!is.na(index)]]
  }
  start
}

# The Laplace objective and its gradient at the stored estimates, with the last `n`
# deviations random and the others fixed at their stored modes.
io_yft_re_laplace <- function(x, reference, n = 20L) {
  map <- x$map
  n_dev <- length(x$parameters$rdev_y)
  map$rdev_y <- factor(c(rep(NA, n_dev - n), seq_len(n)))
  start <- io_yft_re_start(x, reference$mode)
  obj <- suppressMessages(suppressWarnings(
    opal::opal_rtmb(opal::opal_update(x, parameters = start, map = map, random = "rdev_y"))))
  list(random = length(obj$env$random), objective = as.numeric(obj$fn(reference$par)),
       gradient = as.numeric(obj$gr(reference$par)))
}

# A short chain on the joint objective `obj`: the stored variances as its metric, 5 draws of
# at most 7 leapfrog steps, from the first stored draw. SparseNUTS is called directly, not
# through opal_mcmc(), which would build the model again (20 s).
io_yft_re_nuts <- function(obj, reference) {
  suppressMessages(suppressWarnings(utils::capture.output(run <- SparseNUTS::sample_snuts(
    obj, metric = "diag", Qinv = diag(reference$metric), chains = 1L, cores = 1L,
    num_warmup = 5L, num_samples = 5L, seed = 340L, skip_optimization = TRUE,
    skip_monitor = TRUE, init = list(as.numeric(reference$draws[1L, ])),
    control = list(max_treedepth = 3L, adapt_delta = 0.9), refresh = 0L, print = FALSE))))
  sampler <- as.data.frame(run$sampler_params[[1L]])
  list(draws = unname(run$samples[run$warmup + 1:5, 1L, ]), sampler = utils::tail(sampler, 5L))
}

# opal_msy() at the parameters `p`, as if they were a fit. It builds the model again, and so
# does attaching a fit (30 s together), so both get `obj`, the objective that the caller has.
io_yft_re_msy <- function(x, obj, p, fleet_weights) {
  obj$fn(p)
  obj$env$last.par.best <- p
  testthat::with_mocked_bindings(suppressMessages(suppressWarnings({
    fit <- opal::opal_attach_fit(x, list(par = p, objective = as.numeric(obj$fn(p)),
                                         convergence = 0L, message = ""), check = FALSE)
    fit <- opal::opal_msy(fit, fleet_weights)
  })), opal_rtmb = function(...) obj, .package = "opal")
  table <- opal::opal_derived(fit, "msy")$draws
  unlist(table[c("msy", "b_msy", "r_msy", "u_msy", "depletion_msy", "terminal_b_bmsy")])
}
