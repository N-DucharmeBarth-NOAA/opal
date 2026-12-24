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

test_that("a profile and a grid give each warning of the start of a fit once", {
  x <- small_opal_object(FALSE)
  data <- x$data
  data$catch_obs_ysf[2L, 1L, 1L] <- 0
  bins <- matrix(5, 2L, data$n_len, dimnames = list(NULL, data$len_lower))
  data <- prep_lf_data(data, cbind(data.frame(fishery = 1L, year = 1:2, month = 1L, ts = 1:2), bins))
  data$lf_switch <- 1L
  # A free second parameter, so that each profile point is a fit.
  map <- x$map
  map$log_L1 <- NULL
  parameters <- x$parameters
  data$priors <- list(log_L1 = list(type = "normal", par1 = parameters$log_L1, par2 = 0.1,
                                    index = which(names(parameters) == "log_L1")))
  y <- opal_obj(data, parameters, map)
  count <- function(code) {
    found <- 0L
    suppressMessages(withCallingHandlers(code, warning = function(w) {
      if (inherits(w, "opal_composition_no_catch")) found <<- found + 1L
      invokeRestart("muffleWarning")
    }))
    found
  }
  fit <- suppressMessages(suppressWarnings(opal_fit(y, check = FALSE)))
  expect_identical(count(opal_fit(y, check = FALSE)), 1L)
  B0 <- fit$parameters$log_B0
  expect_identical(count(opal_profile(fit, "log_B0", B0 + c(-0.1, 0, 0.1))), 1L)
  expect_identical(count(opal_grid(fit, list(a = list(), b = list()))), 1L)
  # A warning that is an error stops each fit, not the first ones only.
  strict <- withr::with_options(list(warn = 2),
    suppressMessages(opal_grid(fit, list(a = list(), b = list(), c = list()))))
  expect_match(strict$summary$error, "their fleet has no catch", fixed = TRUE)
  expect_length(strict$summary$error, 3L)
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
  for (name in names(models)) {
    x <- unclass(models[[name]])[c("data", "parameters", "map")]
    for (map in list(x$map, x$map[setdiff(names(x$map), c("rdev_y", "init_rdev_a"))])) {
      x$map <- map
      # The unprotected check: an error would show.
      expect_no_match(.opal_bias_below_one(x, sampled = TRUE)$text %||% "", "above 1/m", info = name)
    }
  }
})
