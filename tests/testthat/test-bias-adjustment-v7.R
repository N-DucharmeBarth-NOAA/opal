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

test_that("with a weight of 0 and a normal prior of its own, b follows the SD of the prior", {
  own <- function(sd, ...) function(cfg) {
    priors(weights(cfg, "recruitment", lambda = 0), "recruitment_deviation", prior = "normal",
           par1 = 0, par2 = sd, ...)
  }
  b <- function(edit, ...) bias_inputs(edit, ...)$settlement$bias_adjustment
  # sigma_r is 0.6. The same model as the usual one where the prior has that SD.
  expect_equal(b(own(0.6), random = "rdev_est"), rep(1, 20))
  expect_equal(b(own(0.3), random = "rdev_est"), rep(0.25, 20))
  expect_equal(b(own(0.3), sampled = TRUE), rep(0.25, 20))
  # A weight of the prior is another SD, and a shared deviation has the prior of the first.
  expect_equal(b(own(0.3, lambda = 0.25), sampled = TRUE), rep(1, 20))
  tie <- function(cfg) deviation_share(own(0.3)(cfg), 18:20)
  expect_equal(b(tie, sampled = TRUE), rep(0.25, 20))
  expect_equal(b(own(0.3)), rep(1, 20))
  # With a weight above 0 there are two densities, and their precisions add up: 1 / (1 + 4).
  both <- function(lambda, sd = 0.3) function(cfg) {
    priors(weights(cfg, "recruitment", lambda = lambda), "recruitment_deviation",
           prior = "normal", par1 = 0, par2 = sd)
  }
  expect_equal(b(both(1), sampled = TRUE), rep(0.2, 20))
  expect_equal(b(both(0.5), random = "rdev_est"), rep(1 / 4.5, 20))
  shared <- function(cfg) deviation_share(both(1)(cfg), 18:20)
  expect_equal(b(shared, sampled = TRUE), rep(0.2, 20))
  # The legacy preset counts three times what three steps share, the prior too: 1 / (3 + 12). It does
  # not follow the weight.
  expect_equal(b(shared, preset = "legacy", sampled = TRUE), rep(1 / c(5, 15), c(17, 3)))
  expect_equal(b(both(0.5), preset = "legacy", sampled = TRUE), rep(0.2, 20))
  expect_equal(b(own(0.3), preset = "legacy", sampled = TRUE), rep(0.25, 20))
  # The usual model to every digit.
  one <- function(edit) {
    e <- engine_quiet(.opal_engine_inputs(deviation_config(both_edits(edit, function(cfg) {
      cfg$parameters$random[deviation_rows(cfg)] <- TRUE
      cfg
    }))))
    sum(deviation_terms(e, rdev_est = 1:20 / 40))
  }
  expect_equal(one(own(0.6)), one(identity), tolerance = 1e-14)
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
  expect_match(said, "Unfished biomass (B0) is then higher than with the ramp", fixed = TRUE)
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

test_that("the messages of setup have their classes", {
  expect_message(suppressWarnings(opal_setup(deviation_config(both_edits(random_recruitment, ramp)),
                                             engine = "event_walk")),
                 class = "opal_setup_bias_adjustment_unused")
  expect_message(suppressWarnings(opal_setup(deviation_config(weight(0.25)), engine = "event_walk")),
                 class = "opal_setup_deviation_weight")
  expect_error(engine_quiet(opal_setup(deviation_config(both_edits(weight(0), random_recruitment)),
                                       engine = "event_walk")),
               class = "opal_setup_deviation_weight_zero")
  prior <- function(cfg) {
    cfg <- priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 0.3)
    weights(parameter_values(cfg, "sigma_r", estimate = TRUE), "recruitment", lambda = 0)
  }
  expect_error(engine_quiet(opal_setup(deviation_config(both_edits(random_recruitment, prior)),
                                       engine = "event_walk")),
               class = "opal_setup_deviation_prior")
})

test_that("a weight on the deviations is said as the sigma_r that it means", {
  said <- setup_said(weight(0.25), "setup_deviation_weight")
  expect_match(said, "weight (lambda) of 0.25 on the recruitment deviations", fixed = TRUE)
  expect_match(said, "`sigma_r` = 1.2 for them (0.6 / sqrt(0.25))", fixed = TRUE)
  expect_match(said, "values in the configuration are used as they are", fixed = TRUE)
  expect_match(said, "parameter_values(cfg, \"sigma_r\", init = 1.2) with a weight of 1", fixed = TRUE)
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
  # A normal prior of their own is a density; another prior has no known mean of exp(deviation).
  prior <- function(type) function(cfg) {
    priors(cfg, "recruitment_deviation", prior = type, par1 = 0, par2 = 0.3)
  }
  expect_length(setup_said(both_edits(edit, prior("normal")), "setup_deviation_weight_zero"), 0L)
  expect_length(setup_said(both_edits(edit, prior("student")), "setup_deviation_weight_zero"), 1L)
  # The refusal says enough: no message on the adjustment beside it.
  expect_length(setup_said(edit, "setup_bias_adjustment_unused"), 0L)
  # Penalised ones run, and 0.2.0's preset stays as it is.
  expect_length(setup_said(weight(0), "setup_deviation_weight_zero"), 0L)
  expect_length(setup_said(edit, "setup_deviation_weight_zero", preset = "legacy"), 0L)
})

test_that("sigma_r is not estimated beside a prior on random or sampled deviations", {
  prior <- function(parameter, ...) function(cfg) {
    priors(cfg, parameter, prior = "normal", par1 = 0, par2 = 0.3, ...)
  }
  free <- function(cfg) parameter_values(cfg, "sigma_r", estimate = TRUE)
  id <- "setup_deviation_prior"
  for (preset in c("default", "legacy")) {
    # Under the default preset a prior beside a weight above 0 has an error of its own.
    for (lambda in if (preset == "legacy") c(0, 1) else 0) {
      edit <- both_edits(random_recruitment, weight(lambda), free, prior("recruitment_deviation"))
      said <- setup_said(edit, id, preset = preset)
      expect_match(said, "^The recruitment deviations have a prior of their own and `sigma_r` is estimated")
      # Both ways out work as they are printed.
      calls <- regmatches(said, gregexpr("cfg <- [a-z_]+\\([^)]*\\)", said))[[1]]
      calls <- sub("^cfg <- ", "", calls)
      expect_length(calls, if (lambda == 0) 3L else 2L)
      run <- function(cfg, calls) {
        for (call in calls) cfg <- eval(parse(text = call), list(cfg = cfg))
        s301_setup(cfg)
      }
      cfg <- deviation_config(edit, preset = preset)
      expect_s3_class(engine_quiet(run(cfg, calls[1])), "opal_setup")
      expect_s3_class(engine_quiet(run(cfg, calls[-1])), "opal_setup")
    }
    # Penalised deviations, a prior of a fixed one only, or none: nothing to refuse.
    expect_length(setup_said(both_edits(free, prior("recruitment_deviation")), id, preset = preset), 0L)
    held <- function(cfg) parameter_values(cfg, "recruitment_deviation", index = 1, estimate = FALSE)
    expect_length(setup_said(both_edits(random_recruitment, free, held,
                                        prior("recruitment_deviation", index = 1)), id,
                             preset = preset), 0L)
    expect_length(setup_said(both_edits(random_recruitment, free), id, preset = preset), 0L)
    # MCMC samples the penalised ones too.
    x <- s301_object(deviation_config(both_edits(free, prior("recruitment_deviation")),
                                      preset = preset))
    expect_error(s301_quiet(opal_mcmc(x, sampler = mock_opal_sampler)),
                 "opal_mcmc\\(\\): the recruitment deviations have a prior of their own and `sigma_r`",
                 class = "opal_mcmc_deviation_prior")
  }
})

test_that("the weight of one of two blocks of deviations is not sigma_r's to say", {
  ages <- function(cfg) {
    parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation", estimate = TRUE)
  }
  one <- setup_said(both_edits(ages, weight(0.25, "initial_recruitment")), "setup_deviation_weight")
  expect_match(one, "`sigma_r` = 1.2 for them", fixed = TRUE)
  expect_no_match(one, "To set the standard deviation itself")
  both <- setup_said(both_edits(ages, weight(0.25, "initial_recruitment"), weight(0.25)),
                     "setup_deviation_weight")
  expect_length(grep("To set the standard deviation itself", both), 2L)
})

test_that("a ramp on steps that share a deviation is seen by the message on an adjustment of 1", {
  ramp <- function(cfg) {
    parameter_values(deviation_share(cfg, 1:2), "recruitment_bias_adjustment",
                     init = c(1, 0.3, rep(1, 18)))
  }
  expect_length(setup_said(ramp, "setup_bias_adjustment"), 0L)
  expect_length(setup_said(function(cfg) deviation_share(cfg, 1:2), "setup_bias_adjustment"), 1L)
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

test_that("laplace = TRUE samples with the full adjustment of a block that the fit penalised", {
  ages <- function(b) function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    cfg <- parameter_values(cfg, "initial_bias_adjustment", init = b)
    random_recruitment(cfg)
  }
  x <- s301_object(deviation_config(ages(0.3)))
  full <- opal_rtmb(s301_object(deviation_config(ages(1))), fresh = TRUE)
  for (save in c(TRUE, FALSE)) {
    old <- options(opal.save_memory = save)
    seen <- NULL
    sampler <- function(obj, init, chains, ...) {
      seen <<- c(obj$fn(obj$par), obj$fn(obj$par + 0.01))
      stop("seen")
    }
    said <- tryCatch(s301_conditions(opal_mcmc(x, sampler = sampler, seed = 1, laplace = TRUE,
                                               metric = "unit")), finally = options(old))
    expect_match(said$text[said$class == "opal_mcmc_bias_adjustment"],
                 "the initial-age deviations are sampled", fixed = TRUE)
    expect_equal(seen, c(full$fn(full$par), full$fn(full$par + 0.01)), tolerance = 1e-8)
  }
})

test_that("joint sampling of a model with random effects has the full adjustment of penalised ones", {
  ages <- function(b) function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    random_recruitment(parameter_values(cfg, "initial_bias_adjustment", init = b))
  }
  density <- function(b) {
    obj <- mcmc_given(s301_object(deviation_config(ages(b))))$obj
    expect_length(obj$env$random, 0L)
    c(obj$fn(obj$par), obj$fn(obj$par + 0.01))
  }
  expect_equal(density(0.3), density(1), tolerance = 1e-10)
})

test_that("draws keep their adjustment, and it is in their checksum", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  cfg <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  x <- s301_attach(cfg)
  y <- s301_quiet(opal_mcmc(x, sampler = mock_opal_sampler, seed = 1, check = FALSE))
  again <- s301_quiet(opal_attach_mcmc(x, y$mcmc, check = FALSE))
  expect_equal(again$mcmc$bias_adjustment$recruitment, rep(1, 5))
  changed <- y$mcmc
  changed$bias_adjustment$recruitment <- rep(0.5, 5)
  expect_error(opal_attach_mcmc(x, changed, check = FALSE), class = "opal_mcmc_changed")
})

test_that("deviations with a weight of 0 are not sampled", {
  x <- s301_object(s301_config(estimate = c("catchability", "recruitment_deviation"),
                               rec_lambda = 0))
  expect_error(s301_quiet(opal_mcmc(x, sampler = function(...) stop("sampled"))),
               "no density to integrate or sample", class = "opal_mcmc_deviation_weight")
  # With a normal prior of their own they are.
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 0)
  cfg <- s301_quiet(priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0, par2 = 0.3))
  y <- s301_quiet(opal_mcmc(s301_object(cfg), sampler = mock_opal_sampler, seed = 1, check = FALSE))
  expect_equal(y$mcmc$bias_adjustment$recruitment, rep(0.25, 5))
  cfg <- s301_quiet(parameter_values(cfg, "sigma_r", estimate = TRUE))
  expect_error(s301_quiet(opal_mcmc(s301_object(cfg), sampler = mock_opal_sampler)),
               "two scales for one density", class = "opal_mcmc_deviation_prior")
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
  # Where the fit held a deviation at 0 and `cfg` estimates it, `cfg` keeps its own.
  fixed <- engine_quiet(parameter_values(adjusted, "recruitment_deviation", index = 2,
                                         estimate = FALSE, init = 0))
  expect_equal(value(s301_quiet(init_from(cfg, s301_attach(fixed)))), c(0.1, 1, 0.3, 0.4, 0.5))
})

test_that("init_from() takes no adjustment of random effects, and spares one that a user set", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  adjusted <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10))
  value <- function(cfg) cfg$parameters$init[deviation_rows(cfg, "recruitment_bias_adjustment")]
  taken <- function(...) {
    said <- s301_conditions(to <- init_from(...))
    list(b = value(to), text = said$text[grepl("bias", said$class)],
         class = said$class[grepl("bias", said$class)])
  }
  # The b of random deviations, 1 or that of a weight, is not one for a penalised fit.
  for (lambda in c(1, 0.25)) {
    random <- s301_attach(s301_quiet(weights(s301_random(adjusted), "recruitment",
                                             lambda = lambda)))
    for (fixed in c("keep", "replace")) {
      x <- taken(adjusted, random, fixed = fixed)
      expect_equal(x$b, 1:5 / 10)
      expect_identical(x$class, "opal_init_from_bias_kept")
      expect_match(x$text, "keeps its bias adjustment of the recruitment deviations", fixed = TRUE)
    }
  }
  # Random deviations do not read the values: nothing is taken and nothing said.
  x <- taken(s301_random(cfg), s301_attach(adjusted))
  expect_equal(x$b, rep(1, 5))
  expect_length(x$class, 0L)
  # A ramp stays, all of it, whoever wrote it; "replace" takes that of the fit.
  ramp <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment",
                                        init = c(0, 0.4, 1, 1, 0.6)))
  rows <- deviation_rows(ramp, "recruitment_bias_adjustment")
  for (origin in c("user", "preset", "default")) {
    ramp$parameters$origin[rows] <- origin
    for (fit in list(s301_attach(cfg), s301_attach(adjusted))) {
      x <- taken(ramp, fit)
      expect_equal(x$b, c(0, 0.4, 1, 1, 0.6))
      expect_identical(x$class, "opal_init_from_bias_kept")
      expect_match(x$text, "keeps its own bias adjustment, which has other values than 0 and 1")
      expect_match(x$text, "init_from(cfg, fit, fixed = \"replace\")", fixed = TRUE)
      expect_equal(taken(ramp, fit, fixed = "replace")$b, .opal_object_bias(fit)$rdev_est)
    }
  }
  # Only 0 and 1: an unadjusted model, which takes that of the fit.
  plain <- engine_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = c(0, 1, 1, 1, 0)))
  expect_equal(taken(plain, s301_attach(adjusted))$b, 1:5 / 10)
  # Recruitment and the initial state are decided each for itself.
  ages <- function(r, a) {
    deviation_config(function(cfg) {
      cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                              estimate = TRUE)
      cfg <- parameter_values(cfg, "initial_bias_adjustment", init = a)
      parameter_values(cfg, "recruitment_bias_adjustment", init = r)
    })
  }
  b <- function(cfg, setting) unique(cfg$parameters$init[deviation_rows(cfg, setting)])
  to <- s301_quiet(init_from(ages(0.3, 1), s301_attach(ages(0.7, 0.8))))
  expect_equal(b(to, "recruitment_bias_adjustment"), 0.3)
  expect_equal(b(to, "initial_bias_adjustment"), 0.8)
})

# opal_tune_sigma_r() ------------------------------------------------------------------------------

test_that("a tuned model keeps phases that its configuration can be set up with", {
  tuned <- function(edit) {
    cfg <- edit(s301_quiet(parameter_values(
      deviation_config(), "sigma_r", estimate = TRUE)))
    x <- s301_object(cfg)
    par <- opal_rtmb(x)$par
    x$fit$parameters <- x$parameters
    x$fit$opt$par <- par
    .opal_sigma_fix(x)
  }
  rebuilt <- function(x) {
    y <- opal_obj(s301_setup(x$config))
    expect_identical(y$phases, x$phases)
    expect_identical(x$configuration$origins, y$configuration$origins)
    .opal_phase_sets(x$phases, x$parameters, x$map, x$random)
  }
  number <- function(...) function(cfg) {
    phase <- c(...)
    for (p in names(phase)) cfg <- s301_quiet(parameter_values(cfg, p, phase = phase[[p]]))
    cfg
  }
  # sigma_r alone in the middle, alone in the first, with another one, and the last.
  x <- tuned(number(sigma_r = 2, B0 = 3))
  expect_length(rebuilt(x), 2L)
  expect_identical(unique(x$phases$log_B0), 2L)
  every <- function(k) {
    all <- unique(deviation_config()$parameters$parameter[deviation_config()$parameters$estimate])
    stats::setNames(rep(k, length(all)), all)
  }
  expect_length(rebuilt(tuned(number(every(2), sigma_r = 1))), 1L)
  expect_length(rebuilt(tuned(number(sigma_r = 2, B0 = 2))), 2L)
  expect_length(rebuilt(tuned(number(sigma_r = 2))), 1L)
  # Phases that opal_update() gave are the object's, and stay beside those of the configuration.
  given <- function(phases, edit = identity) {
    x <- opal_update(s301_object(edit(s301_quiet(parameter_values(
      deviation_config(), "sigma_r", estimate = TRUE)))), phases = phases)
    par <- opal_rtmb(x)$par
    x$fit$parameters <- x$parameters
    x$fit$opt$par <- par
    .opal_sigma_fix(x)$phases
  }
  expect_equal(given(list(log_B0 = 2)), list(log_B0 = 2))
  expect_equal(given(list(log_sigma_r = 2, log_B0 = 3)), list(log_B0 = 2))
  expect_equal(given(list(log_B0 = 2), number(catchability = 2)), list(log_B0 = 2))
  expect_null(given(NULL, number(B0 = 2)))
  # The table of phases: what is held (`free` FALSE) in each.
  table <- function(...) function(cfg) {
    held <- list(...)
    rows <- lapply(seq_along(held), function(k) {
      lapply(names(held[[k]]), function(p) {
        r <- cfg$parameters[cfg$parameters$parameter == p, ][1, ]
        data.frame(phase = k, r[c("quantity", "parameter", "version", "target", "group", "index")],
                   free = held[[k]][[p]])
      })
    })
    rows <- do.call(rbind, unlist(rows, recursive = FALSE))
    cfg$phases <- rows[names(cfg$phases)]
    cfg
  }
  x <- tuned(table(c(sigma_r = FALSE, B0 = FALSE), c(sigma_r = TRUE, B0 = FALSE),
                   c(sigma_r = TRUE, B0 = TRUE)))
  sets <- rebuilt(x)
  expect_length(sets, 2L)
  expect_identical(vapply(sets, `[[`, NA, "log_B0"), c(FALSE, TRUE))
  # The last phase has a row of sigma_r alone.
  sets <- rebuilt(tuned(table(c(sigma_r = FALSE, B0 = FALSE), c(sigma_r = TRUE))))
  expect_identical(vapply(sets, `[[`, NA, "log_B0"), c(FALSE, TRUE))
  # Only sigma_r was held, and the other form of phases is not read instead.
  x <- tuned(function(cfg) table(c(sigma_r = FALSE), c(sigma_r = TRUE))(number(B0 = 2)(cfg)))
  expect_length(rebuilt(x), 1L)
})
