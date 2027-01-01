# Topic 10: opal_mcmc() on models whose posterior is known (design section 5).

value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)

# The draws after the warm-up, chains one under the other, by the name of the parameter.
s301_draws <- function(x, name) {
  s <- x$mcmc$samples
  s <- s[(dim(s)[1] - x$mcmc$iter + 1):dim(s)[1], , , drop = FALSE]
  matrix(s[, , name], ncol = dim(s)[2])
}

# Mean and SD of the draws within 4 standard errors of a normal posterior. The errors come from
# the effective sample size of the draws, and of their squares for the SD (delta method).
s301_expect_normal <- function(draws, mean, sd) {
  n_mean <- posterior::ess_mean(draws)
  n_sd <- posterior::ess_mean((draws - mean)^2)
  expect_gt(min(n_mean, n_sd), 300)
  expect_lt(abs(base::mean(draws) - mean), 4 * sd / sqrt(n_mean))
  expect_lt(abs(sqrt(base::mean((draws - mean)^2)) - sd), 4 * sd / sqrt(2 * n_sd))
}

s301_sample <- function(x, ...) {
  s301_quiet(utils::capture.output(
    x <- opal_mcmc(x, seed = 301, chains = 2, cores = 1, num_warmup = 500, num_samples = 1500,
                   ...)))
  x
}

test_that("the posterior of log q is the normal of the conjugate rule", {
  cfg <- s301_lognormal(s301_config(), "catchability", 2, 0.1)
  x <- s301_sample(s301_object(cfg))
  # Precision 256.25 from the data and 100 from the prior: SD 0.053. Without the prior the mean
  # is off by 13 SD, with a Jacobian of exp() it is 1 / 356 = 0.05 SD off, which is not seen.
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd, median = 2, prior_sd = 0.1)
  s301_expect_normal(s301_draws(x, "log_cpue_q"), by_hand$log_q, 1 / sqrt(356.25))
  # The prior is noticed.
  expect_gt(abs(by_hand$log_q - s301_q_by_hand(s301_walk()$V, value, sd)$log_q), 0.1)
  expect_true(x$validation$mcmc$metrics$biology$passes %||% TRUE)
})

test_that("two parameters that do not touch keep their own names, bounds and posterior", {
  skip_if_not(s301_centred())
  # As in the topic on phases: only its prior knows B0, only step 1 knows q.
  cfg <- s301_config(value = 1.3, sd = 0.1, estimate = c("B0", "catchability"))
  cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 5000, 0.1), "catchability", 2, 0.1)
  x <- s301_sample(s301_fit(cfg))
  s301_expect_normal(s301_draws(x, "log_B0"), log(5000), 0.1)
  s301_expect_normal(s301_draws(x, "log_cpue_q"), (log(1.3) + log(2)) / 2, 0.1 / sqrt(2))
  # Sampling does not move the optimum.
  expect_within(s301_par(x, "log_B0"), log(5000), tolerance = 1e-7)
})

s301_capture_objective <- function(x, ...) {
  seen <- NULL
  s301_quiet(opal_mcmc(x, sampler = function(obj, ...) {
    seen <<- obj
    stop("captured")
  }, seed = 1, ...))
  seen
}

test_that("with random effects the sampler gets the joint density (help of opal_mcmc())", {
  free <- c("B0", "catchability", "recruitment_deviation")
  cfg <- s301_lognormal(s301_config(estimate = free, rec_lambda = 1), "B0", 800, 0.5)
  obj <- s301_capture_objective(s301_object(s301_random(cfg)))
  full <- names(obj$env$last.par)
  expect_identical(sort(full), sort(c("log_B0", "log_cpue_q", rep("rdev_est", 5))))
  joint <- s301_joint(b = rep(1, 5), prior = list(log_B0 = c(log(800), 0.5)))
  points <- list(
    list(log_B0 = log(700), log_cpue_q = 0.1, rdev_est = c(0.1, -0.2, 0.3, 0.4, -0.5)),
    list(log_B0 = log(1200), log_cpue_q = -0.3, rdev_est = c(-0.6, 0.5, 0, 0.2, 0.1)))
  for (p in points) {
    par <- numeric(length(full))
    for (name in names(p)) par[full == name] <- p[[name]]
    # The mode at one point would only be right by chance: these points are not modes.
    names(p)[3] <- "rdev_y" # the name in the model by hand
    expect_within(as.numeric(obj$env$f(par)), joint(p), tolerance = 1e-9)
  }
})

test_that("deviations without data are drawn from their density (joint sampling)", {
  # Only step 1 has an index value: each deviation is normal with mean 0 and SD 0.6.
  cfg <- s301_config(value = 1.3, sd = 0.1, rec_lambda = 1,
                     estimate = c("catchability", "recruitment_deviation"))
  cfg <- s301_random(s301_lognormal(cfg, "catchability", 2, 0.1))
  # Bounds of a random effect do not hold in the joint density: 0.1 is far inside the SD.
  row <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$lower[row] <- -0.1
  cfg$parameters$upper[row] <- 0.1
  x <- s301_sample(s301_object(cfg))
  names <- grep("^rdev_est", x$mcmc$par_names, value = TRUE)
  expect_length(names, 5L)
  for (name in names[c(1, 5)]) s301_expect_normal(s301_draws(x, name), 0, 0.6)
})

test_that("laplace = TRUE samples the marginal, or is refused by its message (section 5)", {
  cfg <- s301_config(value = 1.3, sd = 0.1, rec_lambda = 1,
                     estimate = c("catchability", "recruitment_deviation"))
  cfg <- s301_random(s301_lognormal(cfg, "catchability", 2, 0.1))
  before <- TMB::config(DLL = "RTMB")
  x <- s301_object(cfg)
  result <- tryCatch(s301_sample(x, laplace = TRUE, metric = "unit"), error = identity)
  expect_identical(TMB::config(DLL = "RTMB"), before)
  if (inherits(result, "error")) {
    expect_match(conditionMessage(result), "laplace", ignore.case = TRUE)
  } else {
    expect_identical(result$mcmc$par_names, "log_cpue_q")
    s301_expect_normal(s301_draws(result, "log_cpue_q"),
                       s301_q_by_hand(280, 1.3, 0.1, 2, 0.1)$log_q, 0.1 / sqrt(2))
  }
})

test_that("draws from elsewhere are stored by name, and those of another model are not", {
  cfg <- s301_config(value = 1.3, sd = 0.1, estimate = c("B0", "catchability"))
  cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 5000, 0.1), "catchability", 2, 0.1)
  x <- s301_fit(cfg)
  names <- names(x$fit$opt$par)
  set.seed(1)
  draws <- cbind(log_B0 = rnorm(20, log(5000), 0.1), log_cpue_q = rnorm(20, 0.5, 0.1))[, names]
  y <- s301_quiet(opal_attach_mcmc(x, draws, check = FALSE))
  for (name in names) {
    expect_equal(as.numeric(s301_draws(y, name)), unname(draws[, name]), tolerance = 1e-12)
  }
  colnames(draws) <- c("log_h", "log_cpue_q")
  expect_error(s301_quiet(opal_attach_mcmc(x, draws, check = FALSE)))
})
