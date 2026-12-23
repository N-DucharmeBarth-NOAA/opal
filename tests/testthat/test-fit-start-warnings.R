# The warnings at the start of a fit come from the built model, after the
# argument checks (#359, #368).

start_warnings <- function(code) {
  found <- 0L
  withCallingHandlers(code, warning = function(w) {
    if (inherits(w, "opal_bias_adjust_below_one")) found <<- found + 1L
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
  expect_s3_class(first(), "opal_bias_adjust_below_one")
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
})

test_that("composition data that cannot be read do not stop a fit", {
  data <- small_opal_object(FALSE)$data
  data$lf_switch <- 1L
  data$lf_year_fi <- "x"
  testthat::local_mocked_bindings(.opal_compositions_without_catch = function(data) stop("bad"),
                                  .package = "opal")
  expect_no_condition(.opal_warn_compositions_without_catch(data))
})
