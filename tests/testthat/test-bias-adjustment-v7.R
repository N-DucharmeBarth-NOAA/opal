# The bias adjustment on the new engine (#361, #373): dev/ENGINE-SPEC.md R35;
# R/engine-deviations.R, R/bias-adjustment-v7.R.

bias_inputs <- function(..., random = character(), sampled = FALSE) {
  cfg <- deviation_config(...)
  e <- engine_quiet(.opal_engine_inputs(cfg))
  .opal_engine_map_constants(e, cfg, random = random, sampled = sampled)
}
ramp <- function(cfg) {
  engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:20 / 40))
}
weight <- function(lambda, component = "recruitment") {
  function(cfg) weights(cfg, component, lambda = lambda)
}
both_edits <- function(...) function(cfg) Reduce(function(cfg, f) f(cfg), list(...), cfg)

# The formula ------------------------------------------------------------------------------

test_that("the formula puts the estimated recruits on the curve: a linear model, exactly", {
  # y = X beta + A M z + e with normal errors, z with the variance `prior` that the density
  # gives. The variance of the estimates over data sets is worked out from the estimator, not
  # from the formula.
  set.seed(361)
  sigma <- 0.6
  maps <- list(identity = 1:12, pairs = rep(1:6, each = 2), last_three = c(1:9, 10, 10, 10),
               per_year = rep(1:3, each = 4))
  for (col in maps) for (lambda in c(0.25, 1, 4)) for (every in c(FALSE, TRUE)) {
    M <- diag(max(col))[col, ]
    prior <- 1 / (lambda * if (every) colSums(M) else rep(1, ncol(M)))
    A <- matrix(stats::rnorm(12 * 15), 15)
    precision <- diag(exp(stats::rnorm(15)))
    J <- cbind(1, A %*% M)
    H <- t(J) %*% precision %*% J + diag(c(0, 1 / (prior * sigma^2)))
    cov <- solve(H)
    k <- 1L + seq_len(ncol(M))
    G <- (cov %*% t(J) %*% precision)[k, ]
    varies <- G %*% (A %*% M %*% diag(prior * sigma^2, ncol(M)) %*% t(A %*% M) +
                       solve(precision)) %*% t(G)
    b <- .opal_bias_formula(prior[col], sqrt(diag(cov)[k])[col], sigma)
    expect_equal(diag(M %*% varies %*% t(M)) - b * sigma^2, rep(0, 12), tolerance = 1e-10)
  }
  # Never below 0 or above the variance of the density.
  expect_identical(.opal_bias_formula(c(1, 0.5), c(0.7, 0), 0.6), c(0, 0.5))
})

# One function for the way of estimating -------------------------------------------------------

test_that("penalised deviations have the values of the configuration, random or sampled ones 1", {
  expect_equal(bias_inputs(ramp)$settlement$bias_adjustment, 1:20 / 40)
  expect_equal(bias_inputs(ramp, random = "rdev_est")$settlement$bias_adjustment, rep(1, 20))
  expect_equal(bias_inputs(ramp, sampled = TRUE)$settlement$bias_adjustment, rep(1, 20))
  # Only the block that is random: the initial ages stay penalised, with 0 without rows.
  ages <- function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "initial_bias_adjustment", ]
    cfg
  }
  expect_equal(bias_inputs(ages, random = "rdev_est")$initial_ages$bias_adjustment, rep(0, 8))
  expect_equal(bias_inputs(ages, random = "init_rdev_a")$initial_ages$bias_adjustment, rep(1, 8))
  expect_equal(bias_inputs(ages, sampled = TRUE)$initial_ages$bias_adjustment, rep(1, 8))
})

test_that("a shared deviation has 1, and 1/m where the density counts it m times", {
  tie <- function(cfg) deviation_share(ramp(cfg), 18:20)
  b <- function(...) bias_inputs(tie, ...)$settlement$bias_adjustment
  expect_equal(b(sampled = TRUE), rep(1, 20))
  expect_equal(b(sampled = TRUE, preset = "legacy"), rep(c(1, 1 / 3), c(17, 3)))
  # In a penalised fit each step has its own value of the ramp.
  expect_equal(b(), 1:20 / 40)
})

test_that("the bias adjustment follows a weight, but not under the legacy preset", {
  b <- function(edit, ...) bias_inputs(edit, ...)$settlement$bias_adjustment
  expect_equal(b(weight(0.25), sampled = TRUE), rep(4, 20))
  expect_equal(b(weight(4), random = "rdev_est"), rep(0.25, 20))
  expect_equal(b(weight(0), sampled = TRUE), rep(0, 20))
  expect_equal(b(both_edits(ramp, weight(0.25))), 1:20 / 40)
  expect_equal(b(weight(0.25), sampled = TRUE, preset = "legacy"), rep(1, 20))
})

test_that("a deviation fixed at 0 has none, one fixed elsewhere that of the configuration", {
  fix <- function(cfg) {
    cfg <- parameter_values(cfg, "recruitment_deviation", index = 1:2, init = c(0, 0.4),
                            estimate = FALSE)
    ramp(cfg)
  }
  b <- function(...) bias_inputs(fix, ...)$settlement$bias_adjustment
  expect_equal(b()[1:3], c(0, 2, 3) / 40)
  expect_equal(b(sampled = TRUE)[1:3], c(0, 0.05, 1))
  # 0.2.0's rule in a penalised fit of the legacy preset (R36).
  expect_equal(b(preset = "legacy")[1:3], 1:3 / 40)
  expect_equal(b(preset = "legacy", sampled = TRUE)[1:3], c(0, 0.05, 1))
})

test_that("simulated recruitment is on the curve on average, with a weight and shared values", {
  skip_on_cran()
  mean_multiplier <- function(edit, preset = "default") {
    e <- engine_quiet(.opal_engine_inputs(deviation_config(both_edits(edit, function(cfg) {
      cfg$parameters$random[deviation_rows(cfg)] <- TRUE
      cfg
    }), preset = preset)))
    obj <- .opal_engine_object(e, .opal_engine_objective, e$parameters, silent = TRUE)
    set.seed(361)
    m <- vapply(seq_len(300), function(i) {
      z <- suppressWarnings(obj$simulate())$rdev_est
      .opal_recruitment_multiplier(replace(e$parameters, "rdev_est", list(z)), e)
    }, numeric(20))
    # One mean for each data set, whose spread gives the error.
    c(mean = mean(m), se = stats::sd(colMeans(m)) / sqrt(300))
  }
  tie <- function(cfg) deviation_share(cfg, 11:20)
  for (x in list(mean_multiplier(weight(0.5)), mean_multiplier(weight(4)), mean_multiplier(tie),
                 mean_multiplier(tie, "legacy"))) {
    expect_lt(abs(x[["mean"]] - 1), 5 * x[["se"]])
    expect_lt(x[["se"]], 0.06)
  }
})

# Setup ----------------------------------------------------------------------------------------

random_recruitment <- function(cfg) {
  cfg$parameters$random[deviation_rows(cfg)] <- TRUE
  cfg
}
setup_said <- function(edit, id, ...) {
  s301_said(opal_setup(deviation_config(edit, ...), engine = "event_walk"), id)
}

test_that("a ramp that random effects do not use is named", {
  said <- setup_said(both_edits(random_recruitment, ramp), "setup_bias_adjustment_unused")
  expect_match(said, "random effects and have a bias adjustment of 1", fixed = TRUE)
  expect_match(said, "(mean 0.26), such as a ramp, is for a penalised fit", fixed = TRUE)
  expect_length(setup_said(ramp, "setup_bias_adjustment_unused"), 0L)
  expect_length(setup_said(random_recruitment, "setup_bias_adjustment_unused"), 0L)
  # Written on deviations that are fixed at 0.
  fixed <- function(cfg) {
    cfg <- parameter_values(cfg, "recruitment_deviation", index = 1:3, init = 0, estimate = FALSE)
    parameter_values(cfg, "recruitment_bias_adjustment", index = 1:3, init = 1)
  }
  expect_match(setup_said(fixed, "setup_bias_adjustment_unused"),
               "3 recruitment deviation(s) are fixed at 0", fixed = TRUE)
  expect_length(setup_said(fixed, "setup_bias_adjustment_fixed"), 0L)
  expect_length(setup_said(fixed, "setup_bias_adjustment_fixed", preset = "legacy"), 1L)
})

test_that("a weight on the deviations is said as the sigma_r that it means", {
  said <- setup_said(weight(0.25), "setup_deviation_weight")
  expect_match(said, "weight (lambda) of 0.25 on the recruitment deviations", fixed = TRUE)
  expect_match(said, "`sigma_r` = 1.2 for them (0.6 / sqrt(0.25))", fixed = TRUE)
  expect_match(said, "values in the configuration are used as they are", fixed = TRUE)
  expect_match(setup_said(both_edits(weight(0.25), random_recruitment), "setup_deviation_weight"),
               "adjustment follows it.", fixed = TRUE)
  expect_length(setup_said(identity, "setup_deviation_weight"), 0L)
  expect_length(setup_said(weight(0.25), "setup_deviation_weight", preset = "legacy"), 0L)
  expect_length(setup_said(weight(0), "setup_deviation_weight"), 0L)
})

test_that("random deviations with a weight of 0 are refused, with advice that works", {
  edit <- both_edits(weight(0), random_recruitment)
  said <- setup_said(edit, "setup_deviation_weight_zero")
  expect_match(said, "no density to integrate or sample", fixed = TRUE)
  expect_match(said, "cfg <- weights(cfg, \"recruitment\", lambda = 1)", fixed = TRUE)
  cfg <- deviation_config(edit)
  cfg <- engine_quiet(weights(cfg, "recruitment", lambda = 1))
  expect_s3_class(s301_setup(cfg), "opal_setup")
  # Penalised ones run, and 0.2.0's preset stays as it is.
  expect_length(setup_said(weight(0), "setup_deviation_weight_zero"), 0L)
  expect_length(setup_said(edit, "setup_deviation_weight_zero", preset = "legacy"), 0L)
})

# The three functions ---------------------------------------------------------------------------

# A model with an estimated B0 and deviations that the index and compositions inform.
bias_config <- function(edit = identity, ...) deviation_config(edit, ...)
bias_fit <- function(edit = identity, ...) s301_fit(bias_config(edit, ...))
# b by the formula from a Hessian of our own: finite differences of the gradient.
bias_by_hand <- function(fit, variance, first = seq_along(fit$fit$parameters$rdev_est)) {
  obj <- opal_rtmb(fit, fresh = TRUE)
  par <- fit$fit$opt$par
  H <- vapply(seq_along(par), function(i) {
    step <- replace(0 * par, i, 1e-4)
    as.vector(obj$gr(par + step) - obj$gr(par - step)) / 2e-4
  }, 0 * par)
  se2 <- diag(solve((H + t(H)) / 2))[names(par) == "rdev_est"]
  pmin(pmax(variance - se2[first] / exp(fit$fit$parameters$log_sigma_r)^2, 0), variance)
}

test_that("both engines give the same adjusted fit, and the configuration rebuilds it (#373)", {
  skip_on_cran()
  cfg <- bias_config(preset = "legacy")
  fit <- lapply(c(old = "0.2.0", new = "event_walk"), function(engine) {
    s301_fit(s301_object(cfg, engine = engine))
  })
  adjusted <- lapply(fit, function(x) s301_quiet(opal_bias_adjust(x, max_refits = 5)))
  expect_equal(adjusted$new$fit$opt$par[["log_B0"]], adjusted$old$fit$opt$par[["log_B0"]],
               tolerance = 1e-8)
  used <- adjusted$new$fit$diagnostics$bias_adjustment
  expect_equal(used$recruitment$bias_adjustment, adjusted$old$data$bias_adj_y, tolerance = 1e-6)
  expect_equal(used$recruitment$previous, rep(1, 20))
  expect_identical(used$n_refits, adjusted$old$fit$diagnostics$bias_adjustment$n_refits)
  # The object is the one that opal_setup() makes of its configuration.
  x <- adjusted$new
  again <- s301_object(x$config)
  expect_identical(again$engine_inputs, x$engine_inputs)
  expect_identical(again$identity$target, x$identity$target)
  expect_equal(x$config$parameters$init[deviation_rows(x$config, "recruitment_bias_adjustment")],
               used$recruitment$bias_adjustment)
  expect_equal(as.numeric(opal_rtmb(again)$fn(x$fit$opt$par)), x$fit$opt$objective,
               tolerance = 1e-10)
  # The fit given is not changed.
  expect_equal(fit$new$engine_inputs$settlement$bias_adjustment, rep(1, 20))
})

test_that("shared deviations: 1 - SE^2/sigma_r^2, and 1/m - SE^2/sigma_r^2 when all count", {
  skip_on_cran()
  first <- c(1:17, 18, 18, 18)
  for (preset in c("default", "legacy")) {
    fit <- bias_fit(function(cfg) deviation_share(cfg, 18:20), preset = preset)
    said <- s301_conditions(mt <- methot_taylor_ramp(fit))
    variance <- if (preset == "legacy") rep(c(1, 1 / 3), c(17, 3)) else rep(1, 20)
    expect_equal(mt$recruitment$bias_adjustment, bias_by_hand(fit, variance, first),
                 tolerance = 1e-5)
    expect_identical(said$class, if (preset == "legacy") "opal_bias_adjust_shared_sd" else
      character(), info = preset)
    if (preset == "legacy") expect_match(said$text, "here down to 0.346", fixed = TRUE)
  }
})

test_that("a weight and deviations per year are in the adjustment", {
  skip_on_cran()
  fit <- bias_fit(weight(0.5))
  expect_equal(methot_taylor_ramp(fit)$recruitment$bias_adjustment, bias_by_hand(fit, rep(2, 20)),
               tolerance = 1e-5)
  yearly <- bias_fit(years = TRUE)
  mt <- methot_taylor_ramp(yearly)
  expect_equal(mt$recruitment$bias_adjustment, bias_by_hand(yearly, rep(1, 5)), tolerance = 1e-5)
  expect_identical(mt$recruitment$label, sprintf("recruitment_deviation[%d]", 2001:2005))
  x <- s301_quiet(opal_bias_adjust(yearly))
  expect_equal(x$engine_inputs$settlement$bias_adjustment,
               rep(mt$recruitment$bias_adjustment, each = 4))
  # Without a density there is nothing to correct for; a prior of its own is refused.
  none <- bias_fit(both_edits(weight(0), function(cfg) {
    parameter_values(cfg, "recruitment_deviation", index = 4:20, init = 0, estimate = FALSE)
  }))
  expect_identical(methot_taylor_ramp(none)$recruitment$bias_adjustment, numeric(20))
  prior <- function(cfg) priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 1)
  expect_error(opal_bias_adjust(bias_fit(prior)), "deviations have a prior of their own",
               class = "opal_bias_adjust_prior")
  expect_error(opal_bias_adjust(bias_fit(weight(0.5), preset = "legacy")),
               "under the legacy preset the recruitment deviations have the weight 0.5",
               class = "opal_bias_adjust_prior")
})

test_that("a deviation at a bound has the SE that it has without the bound, and refits settle", {
  skip_on_cran()
  free <- bias_fit()
  z <- free$fit$parameters$rdev_est
  j <- which.max(z)
  held <- function(shared = FALSE) function(cfg) {
    if (shared) cfg <- deviation_share(cfg, 18:20)
    parameter_values(cfg, "recruitment_deviation", upper = z[j] - 0.01)
  }
  for (shared in c(FALSE, TRUE)) {
    fit <- bias_fit(held(shared))
    mt <- methot_taylor_ramp(fit)
    expect_true(mt$recruitment$at_bound[j])
    expect_gt(mt$recruitment$bias_adjustment[j], 0)
    expect_match(mt$note, "those without the bound")
    x <- s301_quiet(opal_bias_adjust(fit, max_refits = 10))
    expect_true(x$fit$diagnostics$bias_adjustment$tolerance_met)
  }
  expect_lt(abs(methot_taylor_ramp(bias_fit(held()))$recruitment$bias_adjustment[j] -
                  methot_taylor_ramp(free)$recruitment$bias_adjustment[j]), 0.05)
})

test_that("rows of the adjustment that are not there are added", {
  skip_on_cran()
  ages <- function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    cfg$parameters <- cfg$parameters[!grepl("_bias_adjustment$", cfg$parameters$parameter), ]
    cfg
  }
  x <- s301_quiet(opal_bias_adjust(bias_fit(ages)))
  used <- x$fit$diagnostics$bias_adjustment
  expect_identical(nrow(used$initial), 8L)
  k <- deviation_rows(x$config, "initial_bias_adjustment")
  expect_equal(x$config$parameters$init[k], used$initial$bias_adjustment)
  expect_identical(s301_object(x$config)$engine_inputs, x$engine_inputs)
})

test_that("opal_tune_sigma_r() gives the same on both engines and writes the configuration", {
  skip_on_cran()
  cfg <- s301_free(bias_config(preset = "legacy"), "sigma_r")
  for (method in c("update", "ss3")) {
    x <- lapply(c(old = "0.2.0", new = "event_walk"), function(engine) {
      fit <- s301_fit(s301_object(cfg, engine = engine))
      tryCatch(s301_quiet(opal_tune_sigma_r(fit, method = method)),
               opal_tune_sigma_r_no_estimate = function(e) e)
    })
    expect_identical(class(x$new), class(x$old))
    a <- if (inherits(x$new, "error")) x$new$path else x$new$fit$diagnostics$sigma_r_tuning$path
    b <- if (inherits(x$old, "error")) x$old$path else x$old$fit$diagnostics$sigma_r_tuning$path
    expect_equal(a, b, tolerance = 1e-5, info = method)
    if (inherits(x$new, "error")) next
    p <- x$new$config$parameters
    expect_false(p$estimate[p$parameter == "sigma_r"])
    expect_equal(p$init[p$parameter == "sigma_r"], x$new$fit$diagnostics$sigma_r_tuning$sigma_r)
    expect_identical(s301_object(x$new$config)$engine_inputs, x$new$engine_inputs)
  }
})

test_that("opal_tune_sigma_r() counts a shared deviation once, with its weight", {
  skip_on_cran()
  share <- function(cfg) deviation_share(cfg, 18:20)
  estimated <- function(fit) .opal_bias_check_fit(fit, "f")
  for (preset in c("default", "legacy")) {
    fit <- bias_fit(share, preset = preset)
    counted <- .opal_sigma_deviations(fit, .opal_bias_compute(fit, "f"), "update")
    expect_identical(nrow(counted), 18L)
    w <- c(rep(1, 17), if (preset == "legacy") 3 else 1)
    expect_equal(counted$weight, w)
    z <- fit$fit$parameters$rdev_est[1:18]
    expect_equal(.opal_sigma_update(counted),
                 sqrt(sum(w * (z - mean(z))^2) / 17 + mean(w * counted$se^2)))
    # The slope of "ss3" is that of opal's objective with sum(w b) log(sigma_r) for its own
    # count: from a tape with sigma_r free.
    sigma_r <- .opal_sigma_value(fit)
    free <- .opal_sigma_free(fit)
    own <- sum(fit$engine_inputs$deviation_terms$count)
    objective <- function(log_sigma) {
      as.numeric(free$object$fn(replace(free$par, free$position, log_sigma))) +
        (sum(w * counted$b) - own) * log_sigma
    }
    at <- log(sigma_r)
    expect_equal(.opal_sigma_ss3_slope(fit, counted, sigma_r),
                 (objective(at + 1e-4) - objective(at - 1e-4)) / 2e-4, tolerance = 1e-5)
  }
})

test_that("a penalised fit that estimates sigma_r is told so on the new engine too", {
  cfg <- s301_free(s301_config(estimate = c("catchability", "recruitment_deviation"),
                               rec_lambda = 1), "sigma_r")
  x <- s301_object(cfg)
  expect_match(s301_said(opal_fit(x), "fit_sigma_r_estimated"), "let opal_tune_sigma_r() find it",
               fixed = TRUE)
  x <- s301_object(s301_random(cfg))
  expect_length(s301_said(opal_fit(x), "fit_sigma_r_estimated"), 0L)
})

test_that("a point of a profile keeps its bias adjustment", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  cfg <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  fit <- s301_attach(cfg)
  for (value in c(0, 0.3)) {
    point <- .opal_pin(fit, .opal_profile_estimate(fit, "recruitment_deviation[2003]", value), 1L)
    expect_equal(.opal_object_bias(point)$rdev_est, 1:5 / 10)
    expect_equal(.opal_inputs_for(point)$settlement$bias_adjustment, 1:5 / 10)
    expect_equal(.opal_inputs_for(point, sampled = TRUE)$settlement$bias_adjustment, rep(1, 5))
  }
})

# MCMC -------------------------------------------------------------------------------------------

test_that("draws are sampled and evaluated with the full adjustment, and the user is told", {
  skip_on_cran()
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  cfg <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  fit <- s301_fit(cfg)
  seen <- NULL
  # A sampler that only looks at the density: at the fit and one step away.
  sampler <- function(obj, init, ...) {
    par <- obj$env$last.par.best
    seen <<- c(obj$fn(par), obj$fn(par + 0.1))
    out <- rbind(par, par + 0.01, par - 0.01)
    colnames(out) <- .opal_expand_parameter_names(names(par))
    out
  }
  said <- s301_conditions(x <- opal_mcmc(fit, sampler = sampler, seed = 1))
  expect_match(said$text[said$class == "opal_mcmc_bias_adjustment"], "(mean 0.3, now 1)",
               fixed = TRUE)
  expect_equal(x$mcmc$bias_adjustment$recruitment, rep(1, 5))
  full <- cfg
  full$parameters$init[deviation_rows(full, "recruitment_bias_adjustment")] <- 1
  obj <- opal_rtmb(s301_object(full))
  par <- fit$fit$last_par_best
  expect_equal(seen, c(obj$fn(par), obj$fn(par + 0.1)), tolerance = 1e-10)
  expect_equal(.opal_draw_inputs(x)$settlement$bias_adjustment, rep(1, 5))
  # The model of the object is still the fitted one.
  expect_identical(x$engine_inputs, fit$engine_inputs)
  # The full adjustment already: nothing to say.
  said <- s301_conditions(opal_mcmc(s301_fit(full), sampler = sampler, seed = 1))
  expect_false("opal_mcmc_bias_adjustment" %in% said$class)
})

test_that("deviations with a weight of 0 are not sampled", {
  x <- s301_object(s301_config(estimate = c("catchability", "recruitment_deviation"),
                               rec_lambda = 0))
  expect_error(s301_quiet(opal_mcmc(x, sampler = function(...) stop("sampled"))),
               "no density to integrate or sample", class = "opal_mcmc_deviation_weight")
})

# init_from() --------------------------------------------------------------------------------------

test_that("init_from() takes the adjustment that a fit used, and says so (#373)", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  adjusted <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  value <- function(cfg) cfg$parameters$init[deviation_rows(cfg, "recruitment_bias_adjustment")]
  fit <- s301_attach(adjusted)
  said <- s301_conditions(to <- init_from(cfg, fit))
  expect_identical(said$class, "opal_init_from_bias_taken")
  expect_match(said$text, "5 recruitment deviation(s) (`recruitment_bias_adjustment`, mean 0.3, was 1)",
               fixed = TRUE)
  expect_equal(value(to), 1:5 / 10)
  # The start of `to` is then the fit's objective.
  expect_equal(as.numeric(opal_rtmb(s301_object(to))$fn()), fit$fit$opt$objective,
               tolerance = 1e-10)
  expect_identical(nrow(s301_conditions(init_from(to, fit))), 0L)
  # After a fit with random deviations: 1, in place of a ramp.
  random <- s301_attach(s301_random(adjusted))
  expect_equal(value(s301_quiet(init_from(adjusted, random))), rep(1, 5))
  # Where the fit held a deviation at 0 and `cfg` estimates it, `cfg` keeps its own.
  fixed <- engine_quiet(parameter_values(adjusted, "recruitment_deviation", index = 2,
                                         estimate = FALSE, init = 0))
  expect_equal(value(s301_quiet(init_from(cfg, s301_attach(fixed)))), c(0.1, 1, 0.3, 0.4, 0.5))
})
