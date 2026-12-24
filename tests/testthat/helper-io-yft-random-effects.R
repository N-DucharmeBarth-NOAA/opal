# Shared by test-io-yft-random-effects.R and the script that made its stored values
# (data-raw/generate-io-yft-random-effects-reference.R): small versions of the reference
# fits of dev/vignettes/io-yft-random-effects.qmd (#340).

# The article's model: the refined model without its bias adjustment (every b is 1),
# sigma_R estimated with a lognormal prior.
io_yft_re_config <- function(random = FALSE) {
  env <- new.env(parent = globalenv())
  suppressMessages(suppressWarnings(io_yft_eval_chunks(
    c("data", "r-biology", "r-weights", "r-q", "r-selectivity", "r-mirror", "r-growth"), env)))
  cfg <- env$cfg_r
  cfg$parameters$estimate[cfg$parameters$parameter == "sigma_r"] <- TRUE
  cfg <- opal::priors(cfg, "sigma_r", prior = "lognormal", par1 = 0.6, par2 = 1)
  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- random
  cfg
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
io_yft_re_laplace <- function(cfg, reference, n = 20L) {
  suppressMessages(suppressWarnings({
    x <- opal::opal_obj(opal::opal_setup(cfg))
    n_dev <- length(x$parameters$rdev_y)
    map <- x$map
    start <- io_yft_re_start(x, reference$mode)
    map$rdev_y <- factor(c(rep(NA, n_dev - n), seq_len(n)))
    x <- opal::opal_update(x, parameters = start, map = map)
    obj <- opal::opal_rtmb(x)
  }))
  value <- as.numeric(obj$fn(reference$par))
  list(random = length(obj$env$random), objective = value, gradient = as.numeric(obj$gr(reference$par)))
}

# A short chain: no adaptation of the metric (the stored variances), 5 draws of at
# most 7 leapfrog steps, from the first stored draw.
io_yft_re_nuts <- function(cfg, reference) {
  suppressMessages(suppressWarnings({
    x <- opal::opal_obj(opal::opal_setup(cfg))
    p <- reference$draws[1L, ]
    free <- stats::setNames(rep(Inf, length(p)), names(p))
    x <- opal::opal_update(x, bounds = list(lower = -free, upper = free))
    utils::capture.output(run <- opal::opal_mcmc(
      x, check = FALSE, metric = "diag", Qinv = diag(reference$metric), chains = 1L, cores = 1L,
      num_warmup = 5L, num_samples = 5L, seed = 340L, init = list(as.numeric(p)),
      control = list(max_treedepth = 3L, adapt_delta = 0.9), refresh = 0L, print = FALSE))
  }))
  m <- run$mcmc
  draws <- m$samples[m$warmup + 1:5, 1L, ]
  colnames(draws) <- NULL
  sampler <- as.data.frame(m$sampler_params[[1L]])
  list(draws = unname(draws), sampler = utils::tail(sampler, 5L))
}
