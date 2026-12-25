# opal_osa() of a fit with random effects that comes from a configuration: the
# residuals of the same data list (#393), under the configuration's names.

test_that("a configured fit with random effects has the residuals of its data list", {
  quiet <- function(x) suppressMessages(suppressWarnings(x))
  inputs <- opal_example_inputs()
  data <- inputs$data
  inputs$map$rdev_y <- NULL  # estimated
  data$sel_fa_external <- NULL
  data$n_season <- 1L
  data$catch_obs_ysf <- data$catch_obs_ysf[, 1L, , drop = FALSE] * 2
  data$cpue_data <- data$cpue_data[data$cpue_data$ts <= 12L, ]
  data[c("wt_bin_start", "wt_bin_width", "n_wt")] <- list(1, 1, 3L)
  steps <- data.frame(fishery = 1L, year = 2001:2012, month = 1L, ts = 1:12)[c(2, 5, 9), ]
  length <- cbind(steps, `20` = c(3, 0, 5), `40` = 9.2, `60` = c(4, 6, 0))
  weight <- cbind(steps, `1` = c(5, 2, 0), `2` = 7, `3` = c(3, 0, 1))
  data <- quiet(prep_lf_data(data, length, lf_switch = "multinomial"))
  data <- quiet(prep_wf_data(data, weight, wf_switch = "dirichlet_multinomial"))
  direct <- quiet(opal_fit(opal_obj(data, inputs$parameters, inputs$map, random = "rdev_y"),
                           check = FALSE))
  cfg <- quiet(opal_from_legacy(data, list(first_year = 2001, dt = 1), inputs$parameters,
                                inputs$map))
  free <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate
  cfg$parameters$random[free] <- TRUE
  configured <- quiet(opal_fit(opal_obj(opal_setup(cfg)), check = FALSE))
  expect_equal(unname(configured$fit$opt$par), unname(direct$fit$opt$par))

  expected <- opal_derived(quiet(opal_osa(direct)), "osa")
  got <- opal_derived(quiet(opal_osa(configured)), "osa")
  same <- setdiff(names(expected$residuals), c("dataset", "year"))
  expect_equal(got$residuals[same], expected$residuals[same])
  expect_equal(got$residuals$year, floor(got$residuals$time))
  expect_identical(unique(got$residuals$dataset),
                   c("CPUE index_1", "CPUE index_2", "LF fleet_1", "WF fleet_1"))
  expect_identical(unique(got$residuals$source), "RTMB marginal OSA")
  expect_equal(got$summary[-1L], expected$summary[-1L], ignore_attr = TRUE)
})
