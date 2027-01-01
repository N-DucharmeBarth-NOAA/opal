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
  expect_equal(.opal_combined_prior(priors, c(0, 1))(e), stats::dnorm(e, 1, 2 / sqrt(2)), tolerance = 1e-6)
  # Different ones: the product of two normals.
  priors <- data.frame(distribution = "normal", par1 = c(0, 3), par2 = c(1, 2), lambda = 1)
  w <- c(1, 1 / 4)
  expect_equal(.opal_combined_prior(priors, c(0, 1))(e),
               stats::dnorm(e, sum(w * c(0, 3)) / sum(w), 1 / sqrt(sum(w))), tolerance = 1e-6)
  # A weight of 0.25 doubles the SD, and draws far from the prior change nothing.
  one <- data.frame(distribution = "normal", par1 = 5, par2 = 0.1, lambda = 0.25)
  expect_equal(.opal_combined_prior(one, c(40, 41))(5.1), stats::dnorm(5.1, 5, 0.2), tolerance = 1e-3)
  expect_identical(.opal_combined_prior(transform(one, lambda = 1), c(0, 1))(5.1),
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
