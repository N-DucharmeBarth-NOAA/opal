# Deviations shared by several steps or initial ages: the formula does not
# apply, so both functions refuse the fit (#359).

# The small model of helper-bias-small.R with the maps of the two blocks given.
shared_fit <- function(rec, init) {
  x <- small_opal_object(FALSE)
  p <- x$parameters
  p$rdev_y <- c(0, 0)
  p$init_rdev_a <- rep(0, x$data$n_age)
  map <- x$map
  map$rdev_y <- factor(rec)
  map$init_rdev_a <- factor(init)
  small_bias_quiet(opal_fit(opal_obj(x$data, p, map), newton_steps = 5L))
}

test_that("a shared deviation is refused, in either block and by both functions", {
  cases <- list(rdev_y = shared_fit(c(1, 1), 1:5),
                init_rdev_a = shared_fit(c(1, 2), c(1, 2, 3, 4, 4)))
  for (parameter in names(cases)) {
    for (fn in list(methot_taylor_ramp, opal_bias_adjust)) {
      error <- expect_error(fn(cases[[parameter]]), class = "opal_bias_adjust_shared")
      expect_match(conditionMessage(error), paste0("in `", parameter, "`"), fixed = TRUE)
    }
  }
})

test_that("elements fixed by the map are not shared", {
  x <- shared_fit(c(1, NA), c(NA, NA, 1, 2, 3))
  expect_no_error(small_bias_quiet(methot_taylor_ramp(x)))
  expect_no_error(small_bias_quiet(opal_bias_adjust(x)))
})

test_that("opal_setup() does not advise opal_bias_adjust() for shared deviations", {
  cfg <- setup_legacy_config("opakapaka")
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <- 1
  cfg$parameters$init[cfg$parameters$parameter == "initial_bias_adjustment"] <- 1
  for (parameter in c("recruitment_deviation", "initial_deviation")) {
    shared <- cfg
    rows <- which(shared$parameters$parameter == parameter)[10:11]
    shared$parameters$share[rows] <- "pair"
    shared$parameters$init[rows] <- shared$parameters$init[rows[1L]]
    shared$parameters$phase[rows] <- shared$parameters$phase[rows[1L]]
    setup <- NULL
    expect_no_message(suppressWarnings(setup <- opal_setup(shared)),
                      class = "opal_setup_bias_adjustment")
    engine <- if (parameter == "recruitment_deviation") "rdev_y" else "init_rdev_a"
    expect_true(anyDuplicated(as.integer(setup$inputs$map[[engine]])) > 0L)
  }
  expect_message(suppressWarnings(opal_setup(cfg)), class = "opal_setup_bias_adjustment")
})

test_that("integrated deviations that two elements share need 1/2, not 1", {
  # The warnings of a fit with the two elements of `parameter` sharing one
  # random effect (the others one each) and the adjustment `b`.
  warned <- function(parameter, b, share = TRUE) {
    x <- small_opal_object(FALSE)
    n <- if (parameter == "rdev_y") 2L else x$data$n_age
    level <- seq_len(n)
    if (share) level[n] <- level[n - 1L]
    vector <- if (parameter == "rdev_y") "bias_adj_y" else "init_bias_adj_a"
    data <- x$data
    data[[vector]] <- replace(rep(1, n), c(n - 1L, n), b)
    p <- x$parameters
    p$rdev_y <- c(0, 0)
    p$init_rdev_a <- rep(0, x$data$n_age)
    map <- x$map
    map$rdev_y <- factor(rep(NA, 2L))
    map$init_rdev_a <- factor(rep(NA, x$data$n_age))
    map[[parameter]] <- factor(level)
    y <- opal_obj(data, p, map, random = parameter, bounds = x$bounds)
    found <- 0L
    withCallingHandlers(suppressMessages(opal_fit(y, check = FALSE)), warning = function(w) {
      if (inherits(w, "opal_bias_adjust_below_one")) found <<- found + 1L
      invokeRestart("muffleWarning")
    })
    found
  }
  for (parameter in c("rdev_y", "init_rdev_a")) {
    expect_identical(warned(parameter, 0.5), 0L, info = parameter)
    expect_identical(warned(parameter, 0.4), 1L, info = parameter)
    expect_identical(warned(parameter, 1), 0L, info = parameter)
    expect_identical(warned(parameter, 0.5, share = FALSE), 1L, info = parameter)
  }
})
