# plot_prior_posterior() on the new engine (#312).

pp_data <- function(x, ...) {
  p <- s301_quiet(plot_prior_posterior(x, ...))
  list(draws = p$data, prior = p$layers[[2]]$data, axis = p$labels$x, plot = p)
}
pp_of <- function(d, label) d[as.character(d$parameter) == label, , drop = FALSE]
pp_sampled <- function(cfg, ...) mcmc_attach(s301_object(cfg), ...)
pp_integral <- function(d) sum(diff(d$value) * (d$density[-1] + d$density[-nrow(d)]) / 2)

test_that("the prior is that of the configuration, in natural units and on the estimate's scale", {
  # Lognormal priors: a median of 800 with an SD of 0.5 for B0, 1 and 1 for catchability.
  x <- pp_sampled(mcmc_config())
  d <- pp_data(x)
  expect_identical(levels(d$prior$parameter), c("B0", "cpue:catchability"))
  b0 <- pp_of(d$prior, "B0")
  expect_equal(b0$density, stats::dlnorm(b0$value, log(800), 0.5), tolerance = 1e-10)
  q <- pp_of(d$prior, "cpue:catchability")
  expect_equal(q$density, stats::dlnorm(q$value, 0, 1), tolerance = 1e-10)
  draws <- x$mcmc$samples[, 1, "log_B0"]
  expect_equal(pp_of(d$draws, "B0")$value, exp(unname(draws)))
  log <- pp_data(x, scale = "estimated")
  b0 <- pp_of(log$prior, "B0")
  expect_equal(b0$density, stats::dnorm(b0$value, log(800), 0.5), tolerance = 1e-10)
  expect_equal(pp_of(log$draws, "B0")$value, unname(draws))
  expect_identical(c(d$axis, log$axis), c("Value", "Value on the scale of the estimate"))
  # The line goes a little beyond the draws on both sides.
  expect_true(all(range(b0$value) * c(1, -1) < range(draws) * c(1, -1)))
  expect_s3_class(ggplot2::ggplot_build(d$plot), "ggplot_built")
})

test_that("selectivity is shown in its natural units with the density that its prior implies", {
  cfg <- engine_config()
  x <- pp_sampled(cfg)
  d <- pp_data(x)
  rows <- cfg$parameters[cfg$parameters$parameter == "selectivity" & cfg$parameters$estimate, ]
  labels <- grep("l50|a50", levels(d$prior$parameter), value = TRUE)
  expect_gt(length(labels), 0L)
  one <- pp_of(d$prior, labels[1L])
  # A location has a normal prior with the median of the configuration, its largest density.
  wide <- pp_sampled(cfg, mcmc_draws(s301_object(cfg), n = 200L, sd = 3))
  for (label in levels(d$prior$parameter)) {
    curve <- pp_of(pp_data(wide, scale = "estimated")$prior, sub(" \\(.*\\)$", "", label))
    expect_lte(pp_integral(curve), 1.001)
  }
  natural <- pp_of(pp_data(wide)$prior, labels[1L])
  estimated <- pp_of(pp_data(wide, scale = "estimated")$prior, sub(" \\(.*\\)$", "", labels[1L]))
  # The probability between two values does not depend on the scale.
  expect_equal(pp_integral(natural), pp_integral(estimated), tolerance = 1e-3)
  expect_gt(pp_integral(natural), 0.9)
})

test_that("a shared value has one panel, whose prior counts as in the objective", {
  # Two priors on one value under the legacy preset: normal(1, 2) twice is normal with SD 2 / sqrt(2).
  priors <- data.frame(distribution = "normal", par1 = c(1, 1), par2 = c(2, 2), lambda = 1)
  e <- c(-3, 0, 1, 4)
  expect_equal(.opal_combined_prior(priors)(e), stats::dnorm(e, 1, 2 / sqrt(2)), tolerance = 1e-6)
  # Different ones: the product of two normals.
  priors <- data.frame(distribution = "normal", par1 = c(0, 3), par2 = c(1, 2), lambda = 1)
  w <- c(1, 1 / 4)
  expect_equal(.opal_combined_prior(priors)(e),
               stats::dnorm(e, sum(w * c(0, 3)) / sum(w), 1 / sqrt(sum(w))), tolerance = 1e-6)
  # A weight of 0.25 doubles the SD.
  one <- data.frame(distribution = "normal", par1 = 5, par2 = 0.1, lambda = 0.25)
  expect_equal(.opal_combined_prior(one)(5.1), stats::dnorm(5.1, 5, 0.2), tolerance = 1e-10)
  expect_identical(.opal_combined_prior(transform(one, lambda = 1))(5.1),
                   stats::dnorm(5.1, 5, 0.1))

  x <- list(map = list(a = factor(c(1, NA, 1, 2))), engine_inputs = list(
    options = list(lambda_prior = 0.5),
    priors = data.frame(parameter = c("a", "a", "a", "a", "b"), position = c(1L, 2L, 3L, 4L, 1L),
                        distribution = "normal", par1 = 1:5, par2 = 1, lambda = c(1, 1, 2, 0, 1),
                        use = c(TRUE, TRUE, TRUE, TRUE, FALSE))))
  found <- .opal_estimate_priors(x, data.frame(block = c("a", "a", "b"), position = c(1L, 2L, 1L)))
  expect_identical(lapply(found, `[[`, "par1"), list(c(1L, 3L), integer(), integer()))
  expect_identical(found[[1]]$lambda, c(0.5, 1))
})

test_that("a shared value is found by each of its names, and its panel has all of them", {
  cfg <- engine_config()
  p <- cfg$parameters
  l50 <- which(p$parameter == "selectivity" & p$index == 1)
  cfg$parameters$share[l50] <- "both"
  x <- pp_sampled(cfg)
  all <- pp_data(x)
  expect_true("a:l50 and b:l50 (cm)" %in% levels(all$prior$parameter))
  for (name in c("a:l50", "b:l50")) {
    d <- pp_data(x, parameters = name)
    expect_identical(levels(d$prior$parameter), "a:l50 and b:l50 (cm)")
    expect_identical(d$prior$density, pp_of(all$prior, "a:l50 and b:l50 (cm)")$density)
  }
  expect_length(levels(pp_data(x, parameters = c("b:l50", "a:l50"))$prior$parameter), 1L)
  expect_identical(.opal_estimate_names(data.frame(label = c("a", "d"), shared = c("b; c", NA))),
                   list(c("a", "b", "c"), "d"))
})

test_that("a rate is shown per year where steps are shorter, with its unit", {
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5), n_age = 24)
  cfg <- engine_config(bio, engine_data(month = 2L), dt = 0.25)
  k <- cfg$parameters$parameter == "growth_k"
  cfg$parameters$estimate[k] <- TRUE
  cfg <- s301_lognormal(cfg, "growth_k", 0.3, 0.2)
  curve <- pp_data(pp_sampled(cfg), parameters = "growth_k")$prior
  expect_identical(levels(curve$parameter), "growth_k (1/yr)")
  expect_equal(curve$density, stats::dlnorm(curve$value, log(0.3), 0.2), tolerance = 1e-10)
  expect_lt(abs(mean(curve$value) - 0.3), 0.05)
})

test_that("weighted and combined priors have the integral 1, whatever their tails", {
  one <- function(distribution, par1, par2, lambda) {
    .opal_combined_prior(data.frame(distribution = distribution, par1 = par1, par2 = par2, lambda = lambda))
  }
  # The power w of a Student density with 3 degrees of freedom, whose integral is known.
  student <- function(e, mu, s, w) {
    (1 + ((e - mu) / s)^2 / 3)^(-2 * w) / (s * sqrt(3) * beta(0.5, 2 * w - 0.5))
  }
  e <- c(-20, 2, 2.3, 9)
  for (w in c(0.27, 0.3, 0.5, 2)) {
    expect_equal(one("student", 2, 0.4, w)(e), student(e, 2, 0.4, w), tolerance = 1e-8)
  }
  expect_null(one("student", 2, 0.4, 0.25))
  expect_null(one("student", 2, 0.4, 0.1))
  # Another prior on the same value ends the tails.
  both <- one(c("student", "normal"), c(2, 0), c(0.4, 1), c(0.1, 1))
  expect_equal(stats::integrate(both, -12, 12, rel.tol = 1e-10)$value, 1, tolerance = 1e-8)
  # Several SDs apart: the product of two normals is a normal half way.
  expect_equal(one("normal", c(0, 40), c(0.5, 0.5), 1)(c(20, 20.3)),
               stats::dnorm(c(20, 20.3), 20, 0.5 / sqrt(2)), tolerance = 1e-8)
  expect_equal(stats::integrate(one("lognormal", 1, 0.5, 0.25), 0, Inf, rel.tol = 1e-10)$value, 1,
               tolerance = 1e-8)
  p <- c(0.01, 0.2, 0.9)
  # A beta density with the mean 0.3 and the precision 2, and its square root.
  expect_equal(one("beta", 0.3, 2, 0.5)(p), stats::dbeta(p, 0.8, 1.2), tolerance = 1e-8)
  # To the power 3 that of a shape of 0.6 has no integral.
  expect_null(one("beta", 0.3, 2, 3))
})

test_that("a prior without a density leaves the draws without a line, and the plot says so", {
  x <- pp_sampled(mcmc_config())
  # opal takes a Student prior only for parameters that are estimated as they are, not by their log.
  was <- .opal_estimate_priors
  testthat::local_mocked_bindings(.opal_estimate_priors = function(x, rows) {
    out <- was(x, rows)
    q <- which(rows$label == "cpue:catchability")
    out[[q]] <- transform(out[[q]], distribution = "student", lambda = 0.2)
    out
  }, .package = "opal")
  expect_message(p <- plot_prior_posterior(x), class = "opal_prior_posterior_no_density", "'cpue:catchability'")
  expect_match(p$labels$caption, "No line for cpue:catchability")
  expect_identical(unique(as.character(p$layers[[2]]$data$parameter)), "B0")
  expect_identical(levels(p$data$parameter), c("B0", "cpue:catchability"))
  for (only in list(NULL, "cpue:catchability")) {
    expect_s3_class(ggplot2::ggplot_build(s301_quiet(plot_prior_posterior(x, only))), "ggplot_built")
  }
  expect_false(grepl("No line", pp_data(x, parameters = "B0")$plot$labels$caption))
})

test_that("parameters are chosen by either name; what has no prior is named", {
  cfg <- mcmc_config()
  x <- pp_sampled(cfg)
  expect_identical(levels(pp_data(x, parameters = "cpue:catchability")$prior$parameter),
                   "cpue:catchability")
  expect_identical(levels(pp_data(x, parameters = "log_B0")$prior$parameter), "B0")
  expect_error(plot_prior_posterior(x, parameters = "nothing"),
               class = "opal_prior_posterior_parameters", "'B0'.*Not 'nothing'")
  # Deviations have no prior to show, and are not counted among what is missing.
  expect_no_message(plot_prior_posterior(x))
  q <- cfg$parameters$parameter == "catchability"
  cfg$parameters$prior[q] <- "none"
  cfg$parameters$prior_par1[q] <- cfg$parameters$prior_par2[q] <- NA
  expect_message(p <- plot_prior_posterior(pp_sampled(cfg)), class = "opal_prior_posterior_without",
                 "'cpue:catchability', which has no prior")
  expect_identical(levels(p$data$parameter), "B0")
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  expect_error(plot_prior_posterior(pp_sampled(cfg)), class = "opal_prior_posterior_parameters",
               "no estimated parameter")
  # Random deviations, one of them fixed, do not shift the names.
  held <- pp_sampled(mcmc_models()$held)
  expect_equal(pp_of(pp_data(held)$draws, "B0")$value, exp(unname(held$mcmc$samples[, 1, "log_B0"])))
})
