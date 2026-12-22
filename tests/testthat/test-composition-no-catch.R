# Composition samples in steps where their fleet has no catch (#368).

# A two-step, two-fleet model with one length sample per fleet and step.
no_catch_data <- function(catch) {
  x <- small_opal_object(FALSE)
  data <- x$data
  data$catch_obs_ysf <- array(catch, dim = c(2, 1, 2))
  wide <- data.frame(fishery = c(1L, 1L, 2L, 2L), year = c(1L, 2L, 1L, 2L), month = 1L,
                     ts = c(1L, 2L, 1L, 2L))
  bins <- matrix(5, 4, data$n_len)
  colnames(bins) <- data$len_lower
  data <- prep_lf_data(data, cbind(wide, bins))
  data$lf_switch <- 1L
  list(data = data, parameters = x$parameters, map = x$map, bounds = x$bounds)
}

no_catch_object <- function(catch) {
  inputs <- no_catch_data(catch)
  opal_obj(inputs$data, inputs$parameters, inputs$map, bounds = inputs$bounds)
}

no_catch_warnings <- function(code) {
  found <- character()
  withCallingHandlers(code, warning = function(w) {
    if (inherits(w, "opal_composition_no_catch")) found[[length(found) + 1L]] <<- conditionMessage(w)
    invokeRestart("muffleWarning")
  })
  found
}

test_that("a fit from a data list warns once about a sample without catch", {
  x <- no_catch_object(c(100, 0, 150, 180))
  expect_warning(suppressMessages(opal_fit(x, check = FALSE)),
                 class = "opal_composition_no_catch")
  found <- no_catch_warnings(opal_fit(x, check = FALSE))
  expect_length(found, 1L)
  expect_match(found, "1 of 4 composition samples", fixed = TRUE)
  expect_match(found, "fleet 1: 1 length sample, in step 2", fixed = TRUE)
  starts <- list(a = opal_rtmb(x)$par, b = opal_rtmb(x)$par)
  result <- NULL
  expect_length(no_catch_warnings(result <- opal_multistart(x, starts, check = FALSE)), 1L)
  expect_false(any(grepl("composition samples", result$table$warning)))
})

test_that("a negative catch cell is no catch, and nothing changes in the model", {
  x <- no_catch_object(c(100, -5, 150, 180))
  expect_length(no_catch_warnings(opal_fit(x, check = FALSE)), 1L)
  report <- opal_report(no_catch_object(c(100, 0, 150, 180)))
  # The sample is compared with a flat composition: every bin equally likely.
  expect_equal(report$lf_pred_row[[2]], rep(1 / 15, 15), tolerance = 1e-12)
})

test_that("no warning with catch everywhere, or for a fleet used only as an index", {
  expect_length(no_catch_warnings(opal_fit(no_catch_object(c(100, 200, 150, 180)),
                                           check = FALSE)), 0L)
  # Fleet 2 has no catch at all: the engine predicts from numbers and selectivity.
  expect_length(no_catch_warnings(opal_fit(no_catch_object(c(100, 200, 0, 0)),
                                           check = FALSE)), 0L)
})

test_that("steps are read from the per-fleet list the likelihood uses", {
  inputs <- no_catch_data(c(100, 0, 150, 180))
  steps <- function(edit) {
    opal:::.opal_compositions_without_catch(edit(inputs$data))$samples$step
  }
  # The list moves fleet 1's second sample to step 1, where there is catch.
  expect_length(steps(function(d) { d$lf_year_fi[[1L]] <- c(1L, 1L); d }), 0L)
  # The flat field is not read while the list is there, and is without it.
  expect_identical(steps(function(d) { d$lf_year <- c(1L, 1L, 1L, 1L); d }), 2L)
  expect_identical(steps(function(d) { d$lf_year_fi <- d$lf_n_fi <- NULL; d }), 2L)
})

test_that("catch before first_yr_catch is not applied, so its sample is listed", {
  inputs <- no_catch_data(c(100, 200, 150, 180))
  inputs$data$first_yr_catch <- 2L
  found <- opal:::.opal_compositions_without_catch(inputs$data)
  expect_identical(found$samples$step, c(1L, 1L))
  expect_identical(found$samples$fleet, c(1L, 2L))
})

test_that("opal_setup() warns once, naming fleets and calendar steps; its fit does not repeat it", {
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  # Fleet 1 loses its catch in the step of its first sample.
  fleet <- data$lf_fishery[1]
  step <- data$lf_year[1]
  data$catch_obs_ysf[step, 1, fleet] <- 0
  cfg <- suppressMessages(suppressWarnings(opal_from_legacy(
    data, list(first_year = 1949, dt = 1), inputs$parameters, inputs$map)))
  expect_warning(suppressMessages(opal_setup(cfg)), class = "opal_composition_no_catch")
  found <- no_catch_warnings(setup <- suppressMessages(opal_setup(cfg)))
  expect_length(found, 1L)
  expect_match(found, sprintf("model year %d", 1948L + step), fixed = TRUE)
  expect_match(found, sprintf("'%s'", cfg$data$fleets$fleet[fleet]), fixed = TRUE)
  expect_identical(sum(setup$messages$id %in% "composition_no_catch"), 1L)
  expect_length(no_catch_warnings(suppressMessages(opal_fit(opal_obj(setup), check = FALSE))), 0L)
  # The data set as bundled has catch with every sample.
  expect_identical(sum(setup_quiet(setup_legacy_config())$messages$id %in% "composition_no_catch"), 0L)
})

test_that("a step outside the catch array has no catch, and the fit runs", {
  # An unfished first period: the engine never reads the catch of steps before
  # `first_yr_catch`, so the array may stop short of them.
  inputs <- no_catch_data(c(100, 200, 150, 180))
  inputs$data$first_yr_catch <- 3L
  inputs$data$catch_obs_ysf <- array(100, c(1, 1, 2))
  x <- opal_obj(inputs$data, inputs$parameters, inputs$map, bounds = inputs$bounds)
  found <- no_catch_warnings(y <- suppressMessages(opal_fit(x, check = FALSE)))
  expect_false(is.null(y$fit$opt))
  expect_match(found, "4 of 4 composition samples", fixed = TRUE)
})

test_that("catch in a season the model does not have is no catch", {
  inputs <- no_catch_data(c(100, 200, 150, 180))
  catch <- array(100, c(2, 2, 2))
  catch[2, 1, 1] <- 0
  inputs$data$catch_obs_ysf <- catch
  expect_identical(inputs$data$n_season, 1L)
  found <- opal:::.opal_compositions_without_catch(inputs$data)
  expect_identical(found$samples$step, 2L)
  expect_identical(found$samples$fleet, 1L)
})

test_that("the total counts the samples of every type", {
  inputs <- no_catch_data(c(100, 0, 150, 180))
  testthat::local_mocked_bindings(.opal_composition_samples = function(data, p) {
    if (p == "lf") data.frame(fleet = 1:2, step = 2L) else data.frame(fleet = 2L, step = 1:2)
  }, .package = "opal")
  expect_match(no_catch_warnings(opal:::.opal_warn_compositions_without_catch(inputs$data)),
               "1 of 4 composition samples", fixed = TRUE)
})
