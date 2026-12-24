# The warnings at the start of a fit come from the built model, after the
# argument checks (#359, #368).

start_warnings <- function(code) {
  found <- 0L
  withCallingHandlers(code, warning = function(w) {
    if (inherits(w, "opal_bias_adjust_value")) found <<- found + 1L
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  found
}

short <- function(x) {
  opal_fit(x, check = FALSE, n_passes = 1L, control = list(iter.max = 1L, eval.max = 2L))
}

test_that("an unbuilt object without parameters warns as the built one does", {
  data <- opaka_quickstart_inputs()$data
  data$priors <- NULL  # they index the quickstart parameters
  data$bias_adj_y <- rep(0.5, data$n_year)
  # The bundled parameters have a smaller stock than these catches need.
  data$catch_obs_ysf <- data$catch_obs_ysf / 1000
  parameters <- get_parameters(data = data, model = "opakapaka")
  map <- get_map(parameters)
  map$rdev_y <- factor(replace(rep(NA, length(parameters$rdev_y)), 1:2, 1:2))
  x <- suppressMessages(opal_obj(data, parameters = NULL, map = map, random = "rdev_y",
                                 model = "opakapaka"))
  expect_null(x$parameters)
  expect_identical(start_warnings(short(x)), 1L)
})

test_that("an unbuilt object without a map does not warn about what the build fixes", {
  x <- small_opal_object(FALSE)
  parameters <- x$parameters
  parameters$init_rdev_a <- rep(0, x$data$n_age)
  y <- opal_obj(x$data, parameters = parameters, map = NULL, random = "init_rdev_a")
  expect_identical(start_warnings(short(y)), 0L)
})

test_that("an invalid argument is an error before any warning", {
  x <- small_opal_object(TRUE)
  data <- x$data
  data$bias_adj_y <- rep(0.5, data$n_year)
  low <- opal_update(x, data = data)
  first <- function(...) tryCatch(opal_fit(low, ...), warning = identity, error = identity)
  for (args in list(list(n_passes = 0L), list(check = NA), list(verbose = "a"),
                    list(start = c(a = 1, b = 2)), list(check_args = list(x = 1)))) {
    expect_s3_class(do.call(first, args), "error")
  }
  expect_s3_class(first(), "opal_bias_adjust_value")
})

# The texts of the warnings of the start of a fit, and of the note on
# init_bias_adj_a, that `code` gives, by class.
start_texts <- function(code) {
  classes <- c(.opal_fit_start_classes, "opal_init_bias_adj_default")
  found <- stats::setNames(vector("list", 3L), classes)
  keep <- function(c, restart) {
    k <- intersect(classes, class(c))
    if (length(k)) found[[k]] <<- c(found[[k]], conditionMessage(c))
    invokeRestart(restart)
  }
  withCallingHandlers(code, warning = function(w) keep(w, "muffleWarning"),
                      message = function(m) keep(m, "muffleMessage"))
  found
}

# One fish sample of fleet 1 in a step without catch, integrated deviations with
# an adjustment of 0.5, and initial deviations without a vector.
several_model <- function() {
  x <- small_opal_object(FALSE)
  data <- x$data
  data$catch_obs_ysf[2L, 1L, 1L] <- 0
  data$bias_adj_y <- rep(0.5, 2L)
  bins <- matrix(5, 2L, data$n_len, dimnames = list(NULL, data$len_lower))
  data <- prep_lf_data(data, cbind(data.frame(fishery = 1L, year = 1:2, month = 1L, ts = 1:2), bins))
  data$lf_switch <- 1L
  # A free second parameter, so that each profile point is a fit.
  map <- x$map
  map$log_L1 <- NULL
  map$rdev_y <- factor(1:2)
  parameters <- x$parameters
  parameters$init_rdev_a <- rep(0, data$n_age)
  map$init_rdev_a <- factor(c(1, rep(NA, data$n_age - 1L)))
  data$priors <- list(log_L1 = list(type = "normal", par1 = parameters$log_L1, par2 = 0.1,
                                    index = which(names(parameters) == "log_L1")))
  opal_obj(data, parameters, map, random = "rdev_y")
}

test_that("a profile and a grid give each warning of the start of a fit once", {
  fit <- suppressMessages(suppressWarnings(opal_fit(several_model(), check = FALSE)))
  # One fit gives both warnings, and with a check the note.
  alone <- start_texts(opal_fit(fit, check = TRUE))
  expect_identical(unname(lengths(alone)), c(1L, 1L, 1L))
  B0 <- fit$parameters$log_B0
  profile <- start_texts(p <- opal_profile(fit, "log_B0", B0 + c(-0.1, 0, 0.1)))
  expect_identical(profile[1:2], alone[1:2])
  expect_true(all(is.na(opal_derived(p, "profile")$table$error)))
  expect_identical(start_texts(g <- opal_grid(fit, list(a = list(), b = list()))), alone)
  expect_true(all(is.na(g$summary$error)))

  # What differs between the scenarios comes for each of them.
  other <- fit$data
  other$bias_adj_y <- rep(0.25, 2L)
  other$catch_obs_ysf[, 1L, 1L] <- rev(other$catch_obs_ysf[, 1L, 1L])
  grid <- start_texts(opal_grid(fit, list(a = list(), b = list(data = other), c = list(),
                                          d = list(data = other))))
  expect_identical(unname(lengths(grid)), c(2L, 2L, 1L))
  expect_match(grid$opal_bias_adjust_value[[2L]], "mean 0.25", fixed = TRUE)
  expect_false(anyDuplicated(unlist(grid)) > 0L)

  # A warning that is an error stops each fit, not the first ones only.
  withr::local_options(warn = 2)
  strict <- suppressMessages(opal_grid(fit, list(a = list(), b = list(), c = list())))
  expect_match(strict$summary$error, "Bias adjustment below 1|have no catch|has no catch")
})

test_that("a grid of posteriors gives each warning of the start of sampling once", {
  skip_if_not_installed("posterior")
  x <- several_model()
  fit <- suppressMessages(suppressWarnings(opal_fit(x, check = TRUE)))
  other <- fit$data
  other$bias_adj_y <- rep(0.25, 2L)
  grid <- suppressMessages(suppressWarnings(
    opal_grid(fit, list(a = list(), b = list(), c = list(data = other)))))
  expect_true(all(grid$summary$passes))
  found <- start_texts(sampled <- opal_grid_mcmc(grid, sampler = mock_opal_sampler, seed = 1,
                                                 chains = 2))
  expect_false(any(vapply(sampled$models, function(m) is.null(m$mcmc), NA)))
  expect_length(found$opal_bias_adjust_value, 2L)
  expect_match(found$opal_bias_adjust_value, "mean 0.5|mean 0.25")
  expect_length(found$opal_composition_no_catch, 0L)
})

test_that("a grid and a profile of a configured fit give each message once too", {
  # The example model: no catch of fleet 1 in step 3, initial deviations free.
  inputs <- opal_example_inputs()
  data <- inputs$data
  data$sel_fa_external <- NULL
  data$n_season <- 1L
  data$catch_obs_ysf <- data$catch_obs_ysf[, 1L, , drop = FALSE] * 2
  data$cpue_data <- data$cpue_data[data$cpue_data$ts <= 12L, ]
  data[c("wt_bin_start", "wt_bin_width", "n_wt")] <- list(1, 1, 3L)
  samples <- data.frame(fishery = 1L, year = 2001:2012, month = 1L, ts = 1:12,
                        `20` = 1, `40` = 2, `60` = 2, check.names = FALSE)
  data <- suppressMessages(prep_lf_data(data, samples, lf_switch = "multinomial"))
  names(samples)[5:7] <- c("1", "2", "3")
  data <- suppressMessages(suppressWarnings(prep_wf_data(data, samples, wf_switch = "multinomial")))
  data$catch_obs_ysf[3L, 1L, 1L] <- 0
  data$bias_adj_y <- rep(0.5, 12L)
  inputs$parameters$init_rdev_a <- rep(0, data$n_age)
  inputs$map$rdev_y <- factor(replace(rep(NA, 12L), 2:3, 1:2))
  inputs$map$init_rdev_a <- factor(c(1, rep(NA, data$n_age - 1L)))
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(data, list(first_year = 2001, dt = 1), inputs$parameters, inputs$map)))
  free <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$estimate
  cfg$parameters$random[free] <- TRUE
  # opal_setup() has given the warning about the samples; the note names `cfg`.
  setup <- NULL
  said <- start_texts(setup <- opal_setup(cfg))
  expect_length(said$opal_composition_no_catch, 1L)
  fit <- suppressMessages(suppressWarnings(
    opal_fit(opal_obj(setup), check = FALSE)))
  grid <- start_texts(opal_grid(fit, list(a = list(), b = list())))
  expect_identical(unname(lengths(grid)), c(1L, 0L, 1L))
  expect_match(grid$opal_init_bias_adj_default, "run opal_setup() and opal_obj() again", fixed = TRUE)
  profile <- start_texts(opal_profile(fit, "log_B0", fit$parameters$log_B0 + c(-0.1, 0)))
  expect_identical(unname(lengths(profile)), c(1L, 0L, 0L))
})

# A model with the first two pairs of recruitment deviations shared (levels
# `level`) and the bias adjustment `b` (NULL: absent).
shared_model <- function(b, level = c(1, 1, 2, 2, rep(NA, 8)), random = "rdev_y", lambdas = NULL) {
  inputs <- opal_example_inputs()
  data <- inputs$data
  data$bias_adj_y <- b
  data$lambdas <- lambdas
  map <- inputs$map
  map$rdev_y <- factor(level)
  suppressMessages(opal_build(opal_obj(data, inputs$parameters, map, random = random)))
}

bias_warning <- function(x, sampled = FALSE) {
  text <- NULL
  withCallingHandlers(.opal_warn_bias_below_one(x, sampled),
    opal_bias_adjust_value = function(w) {
      text <<- c(text, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  text
}

test_that("a shared integrated or sampled deviation with an adjustment above 1/m warns", {
  high <- "Bias adjustment above 1/m for integrated deviations that m steps or initial ages share: 4 of 4 recruitment deviations"
  absent <- bias_warning(shared_model(NULL))
  expect_length(absent, 1L)
  expect_match(absent, paste0(high, " (`data$bias_adj_y` is absent, which means 1, mean 1)"), fixed = TRUE)
  expect_match(absent, "too low", fixed = TRUE)
  expect_match(bias_warning(shared_model(rep(1, 12))), paste0(high, " (`data$bias_adj_y`, mean 1)"),
               fixed = TRUE)
  expect_match(bias_warning(shared_model(NULL, random = character()), sampled = TRUE),
               "for sampled deviations that m steps", fixed = TRUE)
  # 1/m is right, whatever the other steps have.
  expect_null(bias_warning(shared_model(c(rep(0.5, 4), rep(1, 8)))))
  expect_null(bias_warning(shared_model(rep(1 / 3, 12), level = rep(1:4, each = 3))))
  expect_null(bias_warning(shared_model(rep(0.333, 12), level = rep(1:4, each = 3))))
  # Values on both sides: one warning that says both.
  both <- bias_warning(shared_model(c(0.2, 0.5, 1, 1, rep(1, 8))))
  expect_length(both, 1L)
  expect_match(both, "Bias adjustment below 1 for integrated deviations: 1 of 4", fixed = TRUE)
  expect_match(both, "Bias adjustment above 1/m for integrated deviations that m steps or initial ages share: 2 of 4", fixed = TRUE)
  # A deviation of its own is not shared, and a penalised one is not integrated.
  expect_null(bias_warning(shared_model(rep(1, 12), level = c(1:4, rep(NA, 8)))))
  expect_null(bias_warning(shared_model(NULL, random = character())))
  # With another recruitment lambda, 1/m is not the value that is needed.
  expect_null(bias_warning(shared_model(NULL, lambdas = list(rec = 0.5))))
  expect_null(bias_warning(shared_model(rep(0.25, 12), lambdas = list(rec = 2))))
  # It comes at the start of a fit, once.
  expect_identical(start_warnings(short(shared_model(NULL))), 1L)
})

test_that("none of the bundled models has a shared deviation with an adjustment above 1/m", {
  models <- list(
    opaka = opaka_quickstart_inputs(), example = opal_example_inputs(),
    io_yft = list(data = io_yft_data, parameters = io_yft_parameters, map = io_yft_map),
    baseline = list(data = opal_baseline_data, parameters = opal_baseline_parameters,
                    map = opal_baseline_map),
    wcpo_bet = list(data = wcpo_bet_data, parameters = wcpo_bet_parameters,
                    map = get_map(wcpo_bet_parameters)))
  for (name in c("assessment_example.rds", "io_yft_age_sf_fit.rds", "opaka_quickstart_fit.rds")) {
    file <- system.file("extdata", name, package = "opal")
    models[[name]] <- suppressWarnings(opal_read(file))
  }
  # The same models through a configuration.
  for (name in names(setup_legacy_sources())) {
    models[[paste("setup", name)]] <- setup_quiet(setup_legacy_config(name))$inputs
  }
  for (name in names(models)) {
    x <- unclass(models[[name]])[c("data", "parameters", "map")]
    for (map in list(x$map, x$map[setdiff(names(x$map), c("rdev_y", "init_rdev_a"))])) {
      x$map <- map
      # The unprotected check: an error would show.
      expect_no_match(.opal_bias_below_one(x, sampled = TRUE)$text %||% "", "above 1/m", info = name)
    }
  }
})
