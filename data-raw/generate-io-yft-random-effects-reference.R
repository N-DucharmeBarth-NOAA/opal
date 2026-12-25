# The reference of issue #340, part A: the refined Indian Ocean yellowfin model
# of the article "io-yft-new-interface" fitted with penalised recruitment
# deviations, with random deviations (Laplace approximation) and with MCMC, on
# the engine of opal 0.2.x.
#
# Run one stage at a time, from the repository root (R without the repository's
# .Rprofile, which activates renv), with opal installed from this checkout:
#   Rscript --no-init-file data-raw/generate-io-yft-random-effects-reference.R <stage> <work directory>
# Set the environment variable OPAL_SHA to the commit of the installed opal for the
# stage `cache`, which records it.
# A stage writes its result to the work directory (`penalised` two files, `consistency-*`
# also its batches), and the later stages read it from there, so an interrupted run
# continues with the stage that is missing. Seeds: 20261224 (nuts-fixed, metric-stan,
# metric-diag), 20261226 (nuts-fixed-long), 20261225 (nuts-estimated), 1000 * <seed> + batch
# (consistency-<seed>, seeds 1 to 4).
#
# stage               needs                       result
# penalised           -                           pen-b1, pen (sigma_R 0.6)
# laplace-fixed       penalised                   laplace-fixed (sigma_R 0.6)
# laplace-estimated   penalised                   laplace-estimated
# penalised-at-estimate  laplace-estimated        pen-at-estimate (sigma_R of that fit)
# laplace-start-0.9   laplace-estimated           the same name: that fit from sigma_R 0.9
# laplace-no-prior    laplace-estimated           the same name: that fit without a prior on sigma_R
# nuts-fixed          penalised                   nuts-fixed (sigma_R 0.6)
# nuts-fixed-long     penalised                   the same name: smaller steps, more draws
# nuts-estimated      laplace-estimated           nuts-estimated
# metric-stan, metric-diag  penalised             the same names (sigma_R 0.6)
# consistency-<seed>  laplace-estimated           the same name: 30 simulated data sets
# sdreport-<fit>      that Laplace fit            the same name: standard errors, bias correction
# delta-<fit>         that fit, quantities-pen    the same name: standard errors of the quantities
# cache               all of the above            dev/vignettes/io-yft-random-effects-cache.rds
# test-reference      laplace-estimated, nuts-estimated  tests/testthat/_reference/io-yft-random-effects.rds
# quantities-<fit>    that fit                    the same name, for each of pen-b1, pen, pen-at-estimate,
#                                                 laplace-fixed, laplace-estimated,
#                                                 nuts-fixed, nuts-fixed-long, nuts-estimated,
#                                                 metric-stan, metric-diag
#
# Times and the machine are in the article.

suppressPackageStartupMessages({
  library(opal)
  library(RTMB)
})
args <- commandArgs(trailingOnly = TRUE)
stage <- args[1]
work <- args[2]
dir.create(work, showWarnings = FALSE, recursive = TRUE)
out <- function(name) file.path(work, paste0(name, ".rds"))
save_out <- function(x, name) {
  tmp <- paste0(out(name), ".tmp")
  saveRDS(x, tmp, compress = "xz")
  file.rename(tmp, out(name))
}
say <- function(...) cat(format(Sys.time(), "%H:%M:%S "), sprintf(...), "\n", sep = "")
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
timed <- function(expr) {
  seconds <- system.time(value <- expr)[["elapsed"]]
  list(value = value, seconds = seconds)
}

# Without this TMB option the tape of the random-effect Hessian (256 x 256,
# dense) needs more than 14 GB for this model; with it 1.5 GB, and the values
# are the same (measured on 40 deviations in the prototype of #340).
invisible(utils::capture.output(
  TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")))

# The model ------------------------------------------------------------------------
# The article's own chunks, without its bias adjustment ramp (b stays 1).
article_config <- function() {
  qmd <- readLines("vignettes/io-yft-new-interface.qmd")
  env <- new.env(parent = globalenv())
  for (label in c("data", "r-biology", "r-weights", "r-q", "r-selectivity", "r-mirror",
                  "r-growth")) {
    start <- which(qmd == paste0("#| label: ", label))
    end <- start + which(qmd[-seq_len(start)] == "```")[1]
    code <- qmd[(start + 1L):(end - 1L)]
    quiet(utils::capture.output(eval(parse(text = code[!grepl("^#\\|", code)]), env)))
  }
  env$cfg_r
}
# sigma_R estimated: a prior is needed, or the posterior has no finite integral
# (the likelihood does not go to 0 as sigma_R does). SD 1 on the log scale is
# the width of opal's default prior on B0.
sigma_r_prior <- list(centre = 0.6, sd = 1)
make_config <- function(sigma_r = c("fixed", "estimated"), random = FALSE, value = 0.6,
                        prior = TRUE) {
  sigma_r <- match.arg(sigma_r)
  cfg <- article_config()
  row <- cfg$parameters$parameter == "sigma_r"
  cfg$parameters$init[row] <- value
  if (sigma_r == "estimated") {
    cfg$parameters$estimate[row] <- TRUE
    if (prior) {
      cfg <- priors(cfg, "sigma_r", prior = "lognormal", par1 = sigma_r_prior$centre,
                    par2 = sigma_r_prior$sd)
    }
  }
  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- random
  cfg
}
make_object <- function(...) quiet(opal_obj(opal_setup(make_config(...))))
# the object with another fit's estimates as its starting values
with_start <- function(x, parameters, sigma_r = NULL) {
  start <- x$parameters
  for (name in c("log_B0", "log_cpue_q", "par_sel", "rdev_y")) start[[name]][] <- parameters[[name]]
  if (!is.null(sigma_r)) start$log_sigma_r <- log(sigma_r)
  quiet(opal_update(x, parameters = start))
}

# Penalised fits -------------------------------------------------------------------
if (stage == "penalised") {
  x <- make_object("fixed")
  start <- readRDS("inst/extdata/io_yft_new_interface_cache.rds")$refined$opt$par
  first <- timed(quiet(opal_fit(x, start = start, newton_steps = 5L)))
  say("b = 1: %.6f in %.0f s", first$value$fit$opt$objective, first$seconds)
  save_out(first, "pen-b1")
  adjusted <- timed(opal_bias_adjust(first$value, max_refits = 10L, newton_steps = 5L))
  say("bias adjusted: %.6f in %.0f s", adjusted$value$fit$opt$objective, adjusted$seconds)
  print(adjusted$value$fit$diagnostics$bias_adjustment[c("n_refits", "max_change", "tolerance_met")])
  save_out(adjusted, "pen")
}
# The same at the sigma_R that the Laplace fit estimates
if (stage == "penalised-at-estimate") {
  sigma_r <- exp(readRDS(out("laplace-estimated"))$par[["log_sigma_r"]])
  first <- timed(quiet(opal_fit(make_object("fixed", value = sigma_r), newton_steps = 5L,
                                start = readRDS(out("pen"))$value$fit$opt$par)))
  adjusted <- timed(opal_bias_adjust(first$value, max_refits = 10L, newton_steps = 5L))
  say("sigma_R %.4f, bias adjusted: %.6f in %.0f s", sigma_r,
      adjusted$value$fit$opt$objective, adjusted$seconds)
  save_out(adjusted, "pen-at-estimate")
}

# Laplace fits ---------------------------------------------------------------------
# opal_fit()'s unscaled nlminb() needs over 100 gradients of this model (15 to
# 30 s each), so the fit is made here in coordinates scaled by the penalised
# fit's covariance, inside the object's bounds, and finished with Newton steps
# on a Hessian from central differences of the exact Laplace gradient. The
# objective, the inner optimisation and the checks are opal's and TMB's own.
# `hessian_from`: a finished fit whose Hessian serves the Newton steps, for a
# fit made only to compare its optimum (`hessian` in the result is then NULL).
laplace_fit <- function(sigma_r, cores = 2L, start_sigma_r = 0.6, prior = TRUE,
                        name = paste0("laplace-", sigma_r), hessian_from = NULL) {
  pen <- readRDS(out("pen-b1"))$value
  x <- with_start(make_object(sigma_r, random = TRUE, prior = prior), pen$fit$parameters,
                  start_sigma_r)
  stopifnot(identical(x$random, "rdev_y"), all(x$data$bias_adj_y == 1))
  built <- timed(quiet(opal_rtmb(x)))
  obj <- built$value
  par <- obj$par
  say("built in %.0f s, %d fixed effects, %d random", built$seconds, length(par),
      length(obj$env$random))
  lower <- x$bounds$lower
  upper <- x$bounds$upper
  joint <- quiet(opal_rtmb(pen, fresh = TRUE))
  V <- solve(joint$he(pen$fit$opt$par))
  keep <- names(pen$fit$opt$par) != "rdev_y"
  S <- diag(0.1^2, length(par))
  other <- names(par) != "log_sigma_r"
  stopifnot(identical(names(par)[other], names(pen$fit$opt$par)[keep]))
  S[other, other] <- V[keep, keep]
  L <- t(chol((S + t(S)) / 2))
  clamp <- function(p) pmin(pmax(p, lower), upper)
  at <- function(z) stats::setNames(clamp(par + as.numeric(L %*% z)), names(par))
  trace <- NULL
  t0 <- proc.time()[["elapsed"]]
  fn <- function(z) {
    value <- tryCatch(as.numeric(obj$fn(at(z))), error = function(e) NaN)
    if (is.finite(value)) value else NaN
  }
  gr <- function(z) {
    p <- at(z)
    g <- as.numeric(obj$gr(p))
    trace <<- rbind(trace, data.frame(seconds = proc.time()[["elapsed"]] - t0,
      objective = obj$env$value.best, max_gradient = max(abs(g)),
      sigma_r = if (all(other)) 0.6 else exp(p[!other])))
    say("gradient %d: best %.6f, max |g| %.3g, sigma_R %.4f", nrow(trace),
        utils::tail(trace$objective, 1), utils::tail(trace$max_gradient, 1), utils::tail(trace$sigma_r, 1))
    as.numeric(t(L) %*% g)
  }
  opt <- stats::nlminb(rep(0, length(par)), fn, gr, control = list(iter.max = 200, eval.max = 400))
  p <- at(opt$par)
  say("nlminb: %s, %.6f", opt$message, opt$objective)
  save_out(list(p = p, opt = opt, trace = trace, last = obj$env$last.par.best),
           paste0(name, "-nlminb"))
  # Hessian of the Laplace objective, by central differences of its gradient
  se <- sqrt(diag(S))
  hessian <- function(p) {
    value <- as.numeric(obj$fn(p))
    mode <- obj$env$last.par
    column <- function(j) {
      g <- lapply(c(1, -1), function(s) {
        q <- p
        q[j] <- q[j] + s * 0.05 * se[j]
        obj$env$last.par.best <- mode       # start every inner optimisation here
        obj$env$value.best <- Inf
        as.numeric(obj$gr(q))
      })
      (g[[1]] - g[[2]]) / (0.1 * se[j])
    }
    H <- do.call(cbind, parallel::mclapply(seq_along(p), column, mc.cores = cores,
                                           mc.preschedule = FALSE))
    obj$env$last.par.best <- mode
    obj$env$value.best <- value
    (H + t(H)) / 2
  }
  if (is.null(hessian_from)) {
    H <- hessian(p)
  } else {
    H <- readRDS(out(hessian_from))$hessian
    if (!prior) H[!other, !other] <- H[!other, !other] - 1 / sigma_r_prior$sd^2
  }
  say("Hessian: smallest eigenvalue %.3g", min(eigen(H, only.values = TRUE)$values))
  polish <- NULL
  for (step in 1:4) {
    g <- as.numeric(obj$gr(p))
    polish <- c(polish, max(abs(g)))
    say("Newton step %d: max |g| %.3g", step - 1L, max(abs(g)))
    if (max(abs(g)) < 1e-6) break
    p <- clamp(p - solve(H, g))
  }
  names(p) <- names(par)
  value <- as.numeric(obj$fn(p))
  gradient <- as.numeric(obj$gr(p))
  last <- obj$env$last.par
  result <- list(par = p, objective = value, gradient = gradient,
                 hessian = if (is.null(hessian_from)) H, last_par = last,
                 opt = opt, trace = trace, newton = polish, seconds = proc.time()[["elapsed"]] - t0,
                 build_seconds = built$seconds, at_bound = p <= lower | p >= upper,
                 inner_gradient = max(abs(obj$env$f(last, order = 1)[obj$env$random])),
                 random_hessian = range(eigen(as.matrix(Matrix::forceSymmetric(
                   obj$env$spHess(last, random = TRUE), "L")), only.values = TRUE)$values))
  save_out(result, name)
  say("done: %.6f, max |g| %.3g, inner max |g| %.3g, %.0f s", value, max(abs(gradient)),
      result$inner_gradient, result$seconds)
}
if (stage == "laplace-fixed") laplace_fit("fixed")
if (stage == "laplace-estimated") laplace_fit("estimated", start_sigma_r = 0.4)
if (stage == "laplace-start-0.9") {
  laplace_fit("estimated", start_sigma_r = 0.9, name = stage, hessian_from = "laplace-estimated")
}
if (stage == "laplace-no-prior") {
  laplace_fit("estimated", start_sigma_r = 0.6, prior = FALSE, name = stage,
              hessian_from = "laplace-estimated")
}

# Derived quantities of a Laplace fit ------------------------------------------------
# TMB's sdreport(): delta-method standard errors, and the bias correction of
# Thorson and Kristensen (2016). Without it a quantity is evaluated at the mode of
# the deviations, which is not its mean when it is not linear in them.
if (startsWith(stage, "sdreport-")) {
  name <- sub("sdreport-", "", stage)
  fit <- readRDS(out(name))
  sigma_r <- if (name == "laplace-fixed") "fixed" else "estimated"
  prior <- name != "laplace-no-prior"
  H <- fit$hessian
  if (is.null(H)) {
    H <- readRDS(out("laplace-estimated"))$hessian
    at <- names(fit$par) == "log_sigma_r"
    if (!prior) H[at, at] <- H[at, at] - 1 / sigma_r_prior$sd^2
  }
  x <- make_object(sigma_r, random = TRUE, prior = prior)
  start <- quiet(opal_rtmb(make_object(sigma_r, prior = prior)))$env$parList(par = fit$last_par)
  obj <- quiet(opal_rtmb(quiet(opal_update(x, parameters = start))))
  stopifnot(max(abs(obj$par - fit$par)) < 1e-10)
  invisible(obj$fn(fit$par))
  report <- timed(RTMB::sdreport(obj, par.fixed = fit$par, hessian.fixed = H,
                                 bias.correct = TRUE, bias.correct.control = list(sd = FALSE)))
  s <- summary(report$value, "report")
  say("%s: %d quantities in %.0f s", stage, nrow(s), report$seconds)
  save_out(list(name = name, report = s, seconds = report$seconds), stage)
}

# NUTS -----------------------------------------------------------------------------
# The covariance of all parameters (fixed effects and deviations) that a Laplace
# fit implies: the uncertainty of the deviations given the fixed effects, plus
# that of the fixed effects carried over to them.
laplace_covariance <- function(fit, joint) {
  H <- joint$he(fit$last_par)
  r <- names(fit$last_par) == "rdev_y"
  Vf <- solve(fit$hessian)
  Hrr <- solve(H[r, r])
  J <- -Hrr %*% H[r, !r]
  V <- matrix(0, length(r), length(r))
  V[!r, !r] <- Vf
  V[r, !r] <- J %*% Vf
  V[!r, r] <- t(V[r, !r])
  V[r, r] <- Hrr + J %*% Vf %*% t(J)
  (V + t(V)) / 2
}
# The object that is sampled, its starting point and its metric
nuts_target <- function(sigma_r) {
  if (sigma_r == "fixed") {
    pen <- readRDS(out("pen-b1"))$value
    x <- with_start(make_object("fixed"), pen$fit$parameters)
    centre <- pen$fit$opt$par
  } else {
    fit <- readRDS(out("laplace-estimated"))
    x <- make_object("estimated")
    centre <- fit$last_par
    start <- quiet(opal_rtmb(x))$env$parList(par = centre)
    x <- quiet(opal_update(x, parameters = start))
  }
  joint <- quiet(opal_rtmb(x, fresh = TRUE))
  stopifnot(identical(names(joint$par), names(centre)), all(x$data$bias_adj_y == 1))
  Qinv <- if (sigma_r == "fixed") solve(joint$he(centre)) else laplace_covariance(fit, joint)
  list(x = x, joint = joint, centre = centre, Qinv = (Qinv + t(Qinv)) / 2)
}
# Starting points: the centre plus twice the spread that the metric gives
nuts_starts <- function(target, chains, seed, spread = 2) {
  set.seed(seed)
  R <- chol(target$Qinv)
  lapply(seq_len(chains), function(i) {
    for (try in 1:50) {
      p <- as.numeric(target$centre + spread * crossprod(R, stats::rnorm(length(target$centre))))
      if (is.finite(target$joint$fn(p)) && all(is.finite(target$joint$gr(p)))) return(p)
    }
    stop("no finite starting point in 50 tries")
  })
}
run_nuts <- function(name, sigma_r, metric = "dense", chains = 4L, warmup = 500L, draws = 1000L,
                     adapt_delta = 0.9, seed = 20261224L) {
  target <- nuts_target(sigma_r)
  x <- target$x
  # No bounds: SparseNUTS refuses them with the metrics "dense" and "diag". With the
  # metric "stan" it takes them, but reads the starting values on its unbounded (logit)
  # scale: log_B0 = 15.3 with bounds 0 and 22 starts at 22 * plogis(15.3) = 21.999995.
  # Converted values do not help, because the model is first evaluated at them as they are.
  free <- stats::setNames(rep(Inf, length(target$centre)), names(target$centre))
  x <- quiet(opal_update(x, bounds = list(lower = -free, upper = free)))
  settings <- list(metric = metric, chains = chains, cores = chains, num_warmup = warmup,
                   num_samples = draws, seed = seed, control = list(adapt_delta = adapt_delta),
                   init = nuts_starts(target, chains, seed), refresh = 100L, print = FALSE)
  if (metric %in% c("dense", "diag")) settings$Qinv <- target$Qinv
  run <- timed(do.call(opal_mcmc, c(list(x, check = FALSE), settings)))
  save_out(list(x = run$value, seconds = run$seconds, name = name,
                settings = settings[c("metric", "chains", "num_warmup", "num_samples", "seed",
                                      "control")]), name)
  say("%s: %.0f s", name, run$seconds)
}
if (stage == "nuts-fixed") run_nuts("nuts-fixed", "fixed")
# nuts-fixed has 98 divergent transitions in 4000 (2.5%) and too few effective draws
# of U_MSY (389), so it is repeated with smaller steps, more draws and other starts;
# sigma_R is estimated with smaller steps from the outset.
if (stage == "nuts-fixed-long") {
  run_nuts("nuts-fixed-long", "fixed", adapt_delta = 0.98, draws = 1500L, seed = 20261226L)
}
if (stage == "nuts-estimated") {
  run_nuts("nuts-estimated", "estimated", adapt_delta = 0.95, seed = 20261225L)
}
# Metrics compared on the model with sigma_R 0.6: the diagonal metric that Stan
# adapts during the warm-up (opal's default) and the diagonal of the Hessian's
# inverse, with as many draws as nuts-fixed (dense). The measure is effective
# draws per gradient evaluation.
if (stage == "metric-stan") {
  run_nuts("metric-stan", "fixed", metric = "stan", warmup = 500L, draws = 1000L)
}
if (stage == "metric-diag") {
  run_nuts("metric-diag", "fixed", metric = "diag", warmup = 150L, draws = 1000L)
}

# Check of the Laplace approximation -------------------------------------------------
# Data sets are simulated at the Laplace estimates, deviations included. If the
# approximation is good, the gradient of the Laplace objective at those
# estimates is 0 on average (Kristensen et al. 2016). The prior's part of the gradient is not
# random, and is taken out. The joint gradient is the control: it does not use
# the approximation, and is 0 on average whenever the simulation matches the
# likelihood.
if (startsWith(stage, "consistency-")) {
  seed <- as.integer(sub("consistency-", "", stage))
  fit <- readRDS(out("laplace-estimated"))
  # The index fleet's size data are switched off, so nothing simulates them, and
  # RTMB leaves out a data vector that is simulated in part: all length data. They
  # are taken out of the data; the objective must not change.
  simulated_object <- function(random) {
    cfg <- make_config("estimated", random = random)
    cfg$data$compositions <- subset(cfg$data$compositions, fleet != "llcpue")
    cfg$likelihood <- subset(cfg$likelihood,
                             !(component == "length_composition" & target == "llcpue"))
    quiet(opal_obj(opal_setup(cfg)))
  }
  x <- simulated_object(TRUE)
  # checkConsistency() puts the observations in front of the parameters, and opal
  # finds the parameter of a prior by its position: show it the model's own only.
  model_parameters <- names(x$parameters)
  original <- opal::evaluate_priors
  utils::assignInNamespace("evaluate_priors", function(parameters, priors) {
    original(parameters[model_parameters], priors)
  }, "opal")
  joint <- quiet(opal_rtmb(simulated_object(FALSE)))
  full <- quiet(opal_rtmb(make_object("estimated")))
  difference <- joint$fn(fit$last_par) - full$fn(fit$last_par)
  say("objective without the unused size data: difference %.3g", difference)
  stopifnot(abs(difference) < 1e-8,
            !is.null(joint$simulate(fit$last_par, complete = TRUE)$lf_obs_flat))
  start <- joint$env$parList(par = fit$last_par)
  obj <- quiet(opal_rtmb(quiet(opal_update(x, parameters = start))))
  stopifnot(max(abs(obj$par - fit$par)) < 1e-10)
  # In batches with a seed each, saved as they finish: a stopped run carries on.
  n <- as.integer(Sys.getenv("OPAL_CONSISTENCY_N", "30"))
  size <- 5L
  batches <- lapply(seq_len(ceiling(n / size)), function(i) {
    part <- sprintf("%s-part-%02d", stage, i)
    if (!file.exists(out(part))) {
      set.seed(1000L * seed + i)
      save_out(timed(RTMB::checkConsistency(obj, par = fit$par, n = min(size, n - (i - 1L) * size))), part)
      say("%s: %.0f s", part, readRDS(out(part))$seconds)
    }
    readRDS(out(part))
  })
  check <- list(value = do.call(c, lapply(batches, function(b) unclass(b$value))),
                seconds = sum(vapply(batches, `[[`, numeric(1), "seconds")))
  priors <- x$data$priors
  prior_gradient <- unlist(lapply(unique(names(fit$par)), function(name) {
    values <- start[[name]]
    index <- if (is.null(x$map[[name]])) seq_along(values) else as.integer(x$map[[name]])
    part <- (values - priors[[name]]$par1) / priors[[name]]$par2^2
    as.numeric(tapply(as.numeric(part), index, sum))
  }))
  gradients <- function(what) t(vapply(check$value, function(s) as.numeric(s[[what]]), numeric(length(fit$par))))
  save_out(list(seed = seed, seconds = check$seconds, par = fit$par, prior_gradient = prior_gradient,
                marginal = gradients("gradient"), joint = gradients("gradientJoint")), stage)
  say("%s: %.0f s", stage, check$seconds)
}

# The quantities that are compared -----------------------------------------------------
# For a fit, `estimate` is the value at the optimum, and `draws` are evaluated at
# 1000 points from the normal approximation (the inverse Hessian; for a Laplace
# fit of all parameters together). For MCMC, `draws` are the draws.
# MSY as in opal_msy() (same equilibrium, coarser first grid; checked below). B/B_MSY is at
# the start of the last step (256), as the other terminal values; opal_msy() uses the end of
# that step (257).
quantities_at <- function(obj, par, fleet_weights, msy = TRUE) {
  r <- obj$report(par)
  n <- length(r$static_depletion_y) - 1L          # the start of the last step
  value <- c(B0 = r$B0, R0 = r$R0, sigma_r = r$sigma_r,
             spawning_biomass = r$spawning_biomass_y[n], depletion = r$static_depletion_y[n],
             dynamic_depletion = r$dynamic_depletion_y[n], penalty = sum(r$lp_penalty),
             max_harvest_rate = max(r$hrate_ysa))
  recruits <- r$number_ysa[-1L, 1L, 1L]
  value <- c(value, mean_recruitment = mean(recruits),
             recent_recruitment = mean(utils::tail(recruits, 40L)))
  if (msy) {
    sel <- r$sel_fya[, n, ]
    weight <- r$weight_fya_mod[, n, ]
    eq <- function(u) opal:::.opal_equilibrium(u, fleet_weights, sel, weight, r$M_a,
                                               r$spawning_potential_a, r$alpha, r$beta, 1L)
    grid <- seq(0, 1, length.out = 41L)
    best <- which.max(vapply(grid, function(u) eq(u)$yield, numeric(1)))
    u <- stats::optimise(function(u) -eq(u)$yield, tol = 1e-9,
                         c(grid[max(1L, best - 1L)], grid[min(41L, best + 1L)]))$minimum
    s <- eq(u)
    value <- c(value, msy = s$yield, b_msy = s$spawning, u_msy = u,
               b_over_bmsy = r$spawning_biomass_y[n] / s$spawning)
  }
  list(value = value, spawning_biomass = r$spawning_biomass_y, recruits = recruits)
}
evaluate <- function(obj, P, fleet_weights, cores = 4L) {
  each <- parallel::mclapply(seq_len(nrow(P)), function(i) quantities_at(obj, P[i, ], fleet_weights),
                             mc.cores = cores)
  stopifnot(all(vapply(each, is.list, logical(1))))
  list(value = do.call(rbind, lapply(each, `[[`, "value")),
       spawning_biomass = do.call(rbind, lapply(each, `[[`, "spawning_biomass")),
       recruits = do.call(rbind, lapply(each, `[[`, "recruits")))
}
if (startsWith(stage, "quantities-")) {
  name <- sub("quantities-", "", stage)
  fit <- readRDS(out(name))
  penalised <- startsWith(name, "pen")
  estimated <- !penalised && endsWith(name, "estimated")
  x <- if (penalised) fit$value else make_object(if (estimated) "estimated" else "fixed")
  obj <- quiet(opal_rtmb(x, fresh = TRUE))
  catch <- x$data$catch_obs_ysf
  fleet_weights <- apply(catch[utils::tail(seq_len(dim(catch)[1]), 40L), , , drop = FALSE], 3, sum)
  fleet_weights <- fleet_weights / sum(fleet_weights)
  result <- list(name = name, fleet_weights = fleet_weights)
  if (startsWith(name, "nuts") || startsWith(name, "metric")) {
    m <- fit$x$mcmc
    S <- m$samples[-seq_len(m$warmup), , m$par_names, drop = FALSE]
    result$dim <- dim(S)[1:2]
    P <- matrix(S, ncol = dim(S)[3])       # iterations within chains
  } else {
    if (penalised) {
      centre <- x$fit$opt$par
      H <- obj$he(centre)
      V <- solve(H)
      result$bias <- x$data$bias_adj_y
      result$smallest_eigenvalue <- min(eigen(H, only.values = TRUE)$values)
    } else {
      centre <- fit$last_par
      V <- laplace_covariance(fit, obj)
    }
    result$estimate <- quantities_at(obj, centre, fleet_weights)
    result$se <- stats::setNames(sqrt(diag(V)), names(centre))
    result$par <- centre
    set.seed(340L)
    P <- t(centre + crossprod(chol((V + t(V)) / 2),
                              matrix(stats::rnorm(1000L * length(centre)), length(centre))))
  }
  if (penalised) {
    check <- opal_derived(opal_msy(x, fleet_weights), "msy")$draws
    ours <- result$estimate$value[c("msy", "b_msy", "u_msy")]
    ours <- c(ours, utils::tail(result$estimate$spawning_biomass, 1L) / ours[["b_msy"]])
    theirs <- unlist(check[c("msy", "b_msy", "u_msy", "terminal_b_bmsy")])
    stopifnot(max(abs(ours / theirs - 1)) < 1e-6)
  }
  result$draws <- evaluate(obj, P, fleet_weights)
  save_out(result, stage)
  print(signif(cbind(estimate = result$estimate$value, mean = colMeans(result$draws$value),
                     sd = apply(result$draws$value, 2, stats::sd)), 5))
}

# Standard errors of the same quantities for the optimised fits: the delta method, with
# derivatives by central differences and the covariance of all parameters together.
if (startsWith(stage, "delta-")) {
  name <- sub("delta-", "", stage)
  fit <- readRDS(out(name))
  penalised <- startsWith(name, "pen")
  x <- if (penalised) fit$value else make_object(if (name == "laplace-fixed") "fixed" else "estimated")
  obj <- quiet(opal_rtmb(x, fresh = TRUE))
  centre <- if (penalised) x$fit$opt$par else fit$last_par
  V <- if (penalised) solve(obj$he(centre)) else laplace_covariance(fit, obj)
  fleet_weights <- readRDS(out("quantities-pen"))$fleet_weights
  se <- sqrt(diag(V))
  at <- function(p) quantities_at(obj, p, fleet_weights)$value
  J <- do.call(cbind, parallel::mclapply(seq_along(centre), function(j) {
    step <- replace(numeric(length(centre)), j, 0.01 * se[j])
    (at(centre + step) - at(centre - step)) / (0.02 * se[j])
  }, mc.cores = 4L))
  value <- at(centre)
  result <- list(name = name, estimate = value,
                 se = stats::setNames(sqrt(rowSums((J %*% V) * J)), names(value)))
  print(round(cbind(result$estimate, result$se), 4))
  save_out(result, stage)
}

# The article's cache ------------------------------------------------------------------
# Summaries of every fit, 1000 draws of the main quantities of each NUTS run (every
# 4th or 6th draw, chains in turn), and the diagnostics. `point` of a fit is all that is
# needed to evaluate its objective again: every free parameter in the order of the joint
# object (deviations included), the bias adjustment factors and sigma_R, with the standard
# errors. For the two reference runs the posterior correlation of all parameters is stored
# in thousandths (a lower triangle of integers), next to their means and SDs. Left out: the
# draws of the 311 parameters (14 MB a run), which only a rerun of this script gives.
main <- c("B0", "R0", "sigma_r", "spawning_biomass", "depletion", "dynamic_depletion",
          "mean_recruitment", "recent_recruitment", "msy", "b_msy", "u_msy", "b_over_bmsy")
nuts_draws <- function(name) {
  m <- readRDS(out(name))$x$mcmc
  q <- readRDS(out(paste0("quantities-", name)))
  keep <- setdiff(main, if (stats::sd(q$draws$value[, "sigma_r"]) == 0) "sigma_r")
  parameters <- m$samples[-seq_len(m$warmup), , m$par_names, drop = FALSE]
  labels <- make.unique(m$par_names)
  dimnames(parameters) <- list(NULL, NULL, labels)
  quantities <- array(q$draws$value[, keep], c(q$dim, length(keep)),
                      dimnames = list(NULL, NULL, keep))
  list(fit = readRDS(out(name)), quantities = quantities, parameters = parameters, q = q, m = m)
}
summarise <- function(draws) {
  s <- suppressWarnings(posterior::summarise_draws(posterior::as_draws_array(draws), "mean",
    "sd", ~stats::quantile(.x, c(0.025, 0.5, 0.975)), "rhat", "ess_bulk", "ess_tail", "mcse_mean",
    "mcse_sd", mcse_q2.5 = ~posterior::mcse_quantile(.x, 0.025),
    mcse_q97.5 = ~posterior::mcse_quantile(.x, 0.975)))
  s <- as.data.frame(s)
  names(s)[4:6] <- c("q2.5", "q50", "q97.5")
  s
}
sampler <- function(m) {
  do.call(rbind, lapply(seq_along(m$sampler_params), function(chain) {
    p <- as.data.frame(m$sampler_params[[chain]])
    d <- utils::tail(p, nrow(p) - m$warmup)
    data.frame(chain = chain, divergent = sum(d$divergent__), max_treedepth = max(d$treedepth__),
               leapfrogs = sum(d$n_leapfrog__), leapfrogs_warmup = sum(utils::head(p, m$warmup)$n_leapfrog__),
               step = d$stepsize__[1L], accept = mean(d$accept_stat__),
               e_bfmi = mean(diff(d$energy__)^2) / stats::var(d$energy__))
  }))
}
if (stage == "cache") {
  if (!nzchar(Sys.getenv("OPAL_SHA"))) stop("Set OPAL_SHA to the commit of the installed opal.")
  runs <- c("nuts-fixed", "nuts-fixed-long", "nuts-estimated", "metric-stan", "metric-diag")
  nuts <- lapply(stats::setNames(runs, runs), function(name) {
    d <- nuts_draws(name)
    n <- dim(d$quantities)[1L]
    thin <- round(seq(1, n, length.out = min(n, 250L)))
    series <- function(x) {
      p <- apply(x, 2L, stats::quantile, c(0.025, 0.5, 0.975))
      data.frame(step = seq_len(ncol(x)), mean = colMeans(x), sd = apply(x, 2L, stats::sd),
                 lower = p[1L, ], median = p[2L, ], upper = p[3L, ])
    }
    selected <- summarise(d$parameters)
    all_draws <- matrix(d$parameters, ncol = dim(d$parameters)[3L])
    # The optimiser's bounds of the selectivity parameters are -7 and 7: the main quantities
    # from the draws that respect them all, against all draws.
    inside <- rowSums(abs(all_draws[, startsWith(d$m$par_names, "par_sel")]) > 7) == 0
    q_all <- matrix(d$quantities, ncol = dim(d$quantities)[3L],
                    dimnames = list(NULL, dimnames(d$quantities)[[3L]]))
    list(settings = d$fit$settings, seconds = d$fit$seconds,
         quantities = summarise(d$quantities), sampler = sampler(d$m),
         parameters = selected,
         share_outside_bounds = mean(!inside),
         inside_bounds_shift_sd = (colMeans(q_all[inside, ]) - colMeans(q_all)) /
           apply(q_all, 2L, stats::sd),
         correlation = if (name %in% c("nuts-fixed-long", "nuts-estimated")) {
           r <- stats::cor(all_draws)
           as.integer(round(1000 * r[lower.tri(r)]))
         },
         cap_share = mean(d$q$draws$value[, "penalty"] > 0),
         max_harvest_rate = max(d$q$draws$value[, "max_harvest_rate"]),
         draws = if (!startsWith(name, "metric")) {
           matrix(aperm(d$quantities[thin, , ], c(1L, 2L, 3L)), ncol = dim(d$quantities)[3L],
                  dimnames = list(NULL, dimnames(d$quantities)[[3L]]))
         },
         spawning_biomass = series(d$q$draws$spawning_biomass),
         recruits = series(d$q$draws$recruits))
  })
  optimised <- c("pen-b1", "pen", "pen-at-estimate", "laplace-fixed", "laplace-estimated")
  fits <- lapply(stats::setNames(optimised, optimised), function(name) {
    d <- readRDS(out(paste0("delta-", name)))
    result <- readRDS(out(paste0("quantities-", name)))
    q <- result$estimate
    fit <- readRDS(out(name))
    point <- list(par = result$par, se = result$se, sigma_r = q$value[["sigma_r"]],
                  bias_adj = if (startsWith(name, "pen")) result$bias else rep(1, 256L))
    c(list(quantities = data.frame(variable = main, estimate = d$estimate[main], se = d$se[main],
                                   row.names = NULL),
           spawning_biomass = q$spawning_biomass, recruits = q$recruits, point = point),
      if (startsWith(name, "pen")) {
        list(objective = fit$value$fit$opt$objective, seconds = fit$seconds,
             max_gradient = max(abs(as.numeric(quiet(opal_rtmb(fit$value, fresh = TRUE))$gr(
               fit$value$fit$opt$par)))),
             smallest_eigenvalue = result$smallest_eigenvalue,
             mean_b = mean(fit$value$data$bias_adj_y))
      } else {
        r <- readRDS(out(paste0("sdreport-", name)))$report
        r <- data.frame(quantity = rownames(r), step = sequence(rle(rownames(r))$lengths),
                        estimate = r[, 1L], se = r[, 2L], corrected = r[, 3L], row.names = NULL)
        list(objective = fit$objective, seconds = fit$seconds, build_seconds = fit$build_seconds,
             max_gradient = max(abs(fit$gradient)), hessian = fit$hessian,
             inner_gradient = fit$inner_gradient, random_hessian = fit$random_hessian,
             smallest_eigenvalue = min(eigen(fit$hessian, only.values = TRUE)$values),
             at_bound = any(fit$at_bound), sdreport = r)
      })
  })
  other <- lapply(c(start = "laplace-start-0.9", prior = "laplace-no-prior"), function(name) {
    a <- readRDS(out("laplace-estimated"))
    b <- readRDS(out(name))
    at <- function(name, what) {
      r <- readRDS(out(paste0("sdreport-", name)))$report
      r[rownames(r) == "static_depletion_y", ][256L, what]
    }
    se <- sqrt(diag(solve(a$hessian)))
    list(objective = b$objective, max_difference = max(abs(b$par - a$par)),
         sigma_r = exp(b$par[["log_sigma_r"]]),
         shift_se = c(log_sigma_r = (b$par[["log_sigma_r"]] - a$par[["log_sigma_r"]]) / se[2L],
                      log_B0 = (b$par[["log_B0"]] - a$par[["log_B0"]]) / se[1L],
                      depletion = if (name == "laplace-no-prior")
                        (at(name, 1L) - at("laplace-estimated", 1L)) / at("laplace-estimated", 2L)))
  })
  estimated <- readRDS(out("laplace-estimated"))
  # The fixed effects are the parameters of the joint object without the deviations, in the
  # same order; the sampler's names have the index of each element, par_sel[46].
  own <- nuts[["nuts-estimated"]]$parameters
  own <- own[!startsWith(own$variable, "rdev_y"), ]
  stopifnot(identical(sub("\\[.*", "", own$variable), names(estimated$par)))
  parameters <- data.frame(
    variable = own$variable, laplace = estimated$par,
    laplace_se = sqrt(diag(solve(estimated$hessian))),
    own[c("mean", "sd", "rhat", "ess_bulk")], row.names = NULL)
  checks <- lapply(1:4, function(i) readRDS(out(paste0("consistency-", i))))
  # Hotelling's F test: the covariance of the gradient comes from the data sets themselves,
  # and with 120 of them and 55 parameters TMB's chi-squared test, which takes it as known,
  # rejects far too often. The gradient is that of the negative log likelihood, so the bias
  # has the opposite sign (as in TMB's summary of checkConsistency()).
  consistency <- local({
    V <- solve(estimated$hessian)
    test <- function(what) {
      G <- do.call(rbind, lapply(checks, `[[`, what))
      G <- sweep(G, 2L, checks[[1L]]$prior_gradient)
      m <- colMeans(G)
      n <- nrow(G)
      p <- ncol(G)
      T2 <- n * sum(m * solve(stats::cov(G), m))
      F <- (n - p) / (p * (n - 1)) * T2
      list(n = n, chisq_p_value = stats::pchisq(T2, p, lower.tail = FALSE), p_value = stats::pf(F, p, n - p, lower.tail = FALSE),
           t = m / (apply(G, 2L, stats::sd) / sqrt(n)),
           bias_se = -as.numeric(V %*% m) / sqrt(diag(V)),
           bias_mcse = sqrt(diag(V %*% stats::cov(G) %*% V) / n) / sqrt(diag(V)))
    }
    list(names = parameters$variable, laplace = test("marginal"), joint = test("joint"))
  })
  packages <- c("opal", "RTMB", "TMB", "SparseNUTS", "StanEstimators", "posterior", "Matrix")
  cache <- list(
    fits = fits, nuts = nuts, second_start = other$start, no_prior = other$prior,
    parameters = parameters, consistency = consistency,
    sigma_r_prior = sigma_r_prior, main = main,
    session = list(R = R.version.string,
                   packages = vapply(packages, function(p) as.character(utils::packageVersion(p)), ""),
                   opal_sha = Sys.getenv("OPAL_SHA"), cores = 4L, date = format(Sys.Date())))
  saveRDS(cache, "dev/vignettes/io-yft-random-effects-cache.rds", version = 3, compress = "xz")
  say("cache: %.0f kB", file.size("dev/vignettes/io-yft-random-effects-cache.rds") / 1000)
}

# The stored values of tests/testthat/test-io-yft-random-effects.R ---------------------
# One evaluation of the Laplace objective with the last 20 deviations random and
# the others fixed at the fit's (all 256 take minutes to build), the log posterior
# and two quantities at three draws, and a short NUTS chain from one of them.
if (stage == "test-reference") {
  fit <- readRDS(out("laplace-estimated"))
  m <- readRDS(out("nuts-estimated"))$x$mcmc
  joint <- quiet(opal_rtmb(make_object("estimated")))
  covariance <- laplace_covariance(fit, joint)
  draws <- unname(t(vapply(1:3, function(chain) {
    as.numeric(m$samples[m$warmup + 500L, chain, m$par_names])
  }, numeric(length(m$par_names)))))
  colnames(draws) <- names(fit$last_par)
  report <- apply(draws, 1L, function(p) {
    r <- joint$report(p)
    c(objective = joint$fn(p), B0 = r$B0,
      depletion = r$static_depletion_y[length(r$static_depletion_y) - 1L])
  })
  reference <- list(par = fit$par, mode = fit$last_par, draws = draws, draw_values = t(report),
                    metric = diag(covariance), opal = as.character(utils::packageVersion("opal")))
  source("tests/testthat/helper-io-yft-random-effects.R")
  laplace <- timed(io_yft_re_laplace(make_object("estimated"), reference))
  chain <- timed(io_yft_re_nuts(joint, reference))
  say("Laplace %.0f s, NUTS %.0f s", laplace$seconds, chain$seconds)
  reference$laplace <- laplace$value
  reference$nuts <- chain$value
  reference$fleet_weights <- readRDS(out("quantities-pen"))$fleet_weights
  reference$msy <- io_yft_re_msy(make_object("estimated"), joint, draws[1L, ], reference$fleet_weights)
  saveRDS(reference, "tests/testthat/_reference/io-yft-random-effects.rds", version = 3)
}
