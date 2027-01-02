# Specification tests of #379, point 1: init_from() says which parameters of
# the fit have no row in `cfg` (id `init_from_no_rows`). Written from the
# issue and the accepted design only.

# The fit's parameter list: that of the configuration's own model.
spec379_start <- function(cfg) spec379_build(cfg)$parameters

spec379_full <- function() {
  spec379_quiet(initial_state(spec379_config(), initial_f = 0.1,
                              deviations = seq(-0.2, 0.26, by = 0.02)))
}

test_that("values equal to what the model takes without a row are silent", {
  cfg <- spec379_config()
  fit <- spec379_start(cfg)
  fit$log_init_F_f <- rep(log(1e-8), 3)
  fit$init_rdev_a <- rep(0, 24)
  expect_identical(spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")$n, 0L)
  # Compared with a tolerance, not `==`.
  fit$log_init_F_f <- rep(log(1e-8) * (1 + 4 * .Machine$double.eps), 3)
  fit$init_rdev_a <- rep(1e-15, 24)
  expect_identical(spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")$n, 0L)
})

test_that("only the elements without a row are named, and kept rows keep their values", {
  # opal_setup() refuses a row for one fishery of two, init_from() does not.
  cfg <- spec379_quiet(initial_state(spec379_config(), initial_f = c(ll = 0.05)))
  fit <- spec379_start(spec379_config())
  fit$log_init_F_f <- log(c(0.11, 0.22, 1e-8))
  out <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "'ps'", fixed = TRUE)
  expect_no_match(out$text, "'survey'", fixed = TRUE)
  expect_no_match(out$text, "init_rdev_a", fixed = TRUE)
  f <- spec379_rows(out$value, "initial_f")
  expect_equal(f$init[f$target == "ll"], 0.11, tolerance = 1e-10)
  # The printed call must not lose the row that was there.
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  f <- spec379_rows(cfg2, "initial_f")
  expect_equal(f$init[f$target == "ll"], 0.11, tolerance = 1e-10)
  again <- spec379_capture(init_from(cfg2, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(again$n, 0L)
  f <- spec379_rows(again$value, "initial_f")
  expect_equal(f$init[match(c("ll", "ps"), f$target)], c(0.11, 0.22), tolerance = 1e-10)
})

test_that("the printed call keeps the rows of the other initial-state argument", {
  cfg <- spec379_quiet(initial_state(spec379_config(), initial_f = c(ll = 0.07, ps = 0.08)))
  fit <- spec379_start(cfg)
  fit$init_rdev_a <- c(rep(0, 2), 0.3, rep(0, 21))
  out <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "init_rdev_a", fixed = TRUE)
  expect_no_match(out$text, "log_init_F_f", fixed = TRUE)
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  f <- spec379_rows(cfg2, "initial_f")
  expect_equal(f$init[match(c("ll", "ps"), f$target)], c(0.07, 0.08), tolerance = 1e-10)
  again <- spec379_capture(init_from(cfg2, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(again$n, 0L)
  f <- spec379_rows(again$value, "initial_f")
  expect_equal(f$init[match(c("ll", "ps"), f$target)], c(0.07, 0.08), tolerance = 1e-10)
})

test_that("the printed initial_f call leaves the deviation rows and their b alone", {
  cfg <- spec379_quiet(initial_state(spec379_config(), deviations = rep(c(0.1, 0), 12)))
  cfg <- spec379_quiet(parameter_values(cfg, "initial_bias_adjustment", init = 0.5,
                                        index = 2))
  fit <- spec379_start(cfg)
  fit$log_init_F_f <- log(c(0.1, 0.2, 1e-8))
  out <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  for (parameter in c("initial_deviation", "initial_bias_adjustment")) {
    expect_identical(spec379_rows(cfg2, parameter)$init,
                     spec379_rows(out$value, parameter)$init)
  }
  expect_identical(spec379_capture(init_from(cfg2, fit, fixed = "replace"), "init_from_no_rows")$n, 0L)
})

test_that("the printed call keeps the initial-state method", {
  cfg <- spec379_quiet(initial_state(spec379_config(), method = "equilibrium_catch"))
  fit <- spec379_start(spec379_config())
  fit$init_rdev_a <- rep(0.1, 24)
  out <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  expect_identical(setting(cfg2, "initial_state"), "equilibrium_catch")
  expect_identical(cfg2$settings, out$value$settings)
  other <- function(x) {
    p <- x$parameters[x$parameters$quantity != "initial_state", ]
    row.names(p) <- NULL
    p
  }
  expect_identical(other(cfg2), other(out$value))
})

test_that("theta without rows: a fitted object gets a call, a parameter list none", {
  cfg <- spec379_config()
  multinomial <- spec379_quiet(weights(cfg, "length_composition",
                                       distribution = "multinomial"))
  p <- multinomial$parameters
  multinomial$parameters <- p[p$parameter != "length_comp_theta", ]
  fit <- spec379_start(cfg)
  fit$log_lf_tau <- rep(log(3), 3)
  # A list does not say whether theta was used: named, without a call.
  out <- spec379_capture(init_from(multinomial, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_lf_tau", fixed = TRUE)
  expect_match(out$text, "'survey'", fixed = TRUE)
  expect_match(out$text, "only if the fitted model was Dirichlet", fixed = TRUE)
  expect_identical(length(spec379_calls(out$text)), 0L)
  # theta = 1 (log 0) is what the model takes without a row.
  fit$log_lf_tau <- rep(0, 3)
  expect_identical(spec379_capture(init_from(multinomial, fit, fixed = "replace"), "init_from_no_rows")$n, 0L)
  # A fitted Dirichlet-multinomial model used every theta, also a theta of 1.
  fitted <- spec379_build(cfg)
  for (theta in c(3, 1)) {
    fit$log_lf_tau <- rep(log(theta), 3)
    fitted$fit <- list(parameters = fit)
    out <- spec379_capture(init_from(multinomial, fitted, fixed = "replace"), "init_from_no_rows")
    expect_identical(out$n, 1L)
    expect_match(out$text, "'survey'", fixed = TRUE)
    calls <- spec379_calls(out$text)
    expect_identical(length(calls), 1L)
    cfg2 <- spec379_run(calls, out$value)
    again <- spec379_capture(init_from(cfg2, fitted, fixed = "replace"), "init_from_no_rows")
    expect_identical(again$n, 0L)
    expect_equal(spec379_rows(again$value, "length_comp_theta")$init, rep(theta, 3),
                 tolerance = 1e-10)
    expect_no_error(spec379_quiet(opal_setup(again$value)))
  }
})

test_that("theta of a composition type cfg does not have is silent", {
  cfg <- spec379_config()
  fit <- spec379_start(cfg)
  fit$log_wf_tau <- rep(log(3), 3)
  expect_identical(spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_no_rows")$n, 0L)
})

test_that("catchability and index terms: named with indices, silent without", {
  cfg <- spec379_config()
  fit <- spec379_start(cfg)
  none <- cfg
  none$parameters <- none$parameters[!none$parameters$parameter %in%
                                       c("catchability", "index_creep"), ]
  out <- spec379_capture(init_from(none, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_cpue_q", fixed = TRUE)
  expect_match(out$text, "cpue_creep", fixed = TRUE)
  expect_match(out$text, "'cpue'", fixed = TRUE)
  # A model without indices has no such elements to drop. (init_from() itself
  # refuses values for them: legacy_shape.)
  without <- spec379_config(indices = FALSE)
  other <- spec379_start(without)
  expect_identical(spec379_capture(init_from(without, other, fixed = "replace"), "init_from_no_rows")$n, 0L)
})

test_that("selectivity: only the slots the form uses are named", {
  cfg <- spec379_config()
  fit <- spec379_start(cfg)
  # Slots the logistic form does not use (3 to 6), without rows, any value.
  p <- cfg$parameters
  trimmed <- cfg
  trimmed$parameters <- p[!(p$parameter == "selectivity" & p$index > 2L), ]
  unused <- fit
  unused$par_sel[, 3:6] <- 1
  expect_identical(spec379_capture(init_from(trimmed, unused, fixed = "replace"), "init_from_no_rows")$n, 0L)
  # A used slot without a row.
  short <- cfg
  short$parameters <- p[!(p$parameter == "selectivity" & p$version == "ps" & p$index == 2L), ]
  out <- spec379_capture(init_from(short, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "par_sel", fixed = TRUE)
  expect_match(out$text, "'ps'", fixed = TRUE)
  expect_no_match(out$text, "'ll'", fixed = TRUE)
})

test_that("other elements are always reported, and values are placed as before", {
  cfg <- spec379_config()
  fit <- spec379_start(cfg)
  fit$log_B0 <- log(15000)
  fit$log_h <- log(0.7)
  fit$rdev_y <- seq(-0.3, 0.2, by = 0.1)
  short <- cfg
  short$parameters <- cfg$parameters[cfg$parameters$parameter != "steepness", ]
  out <- spec379_capture(init_from(short, fit, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_h", fixed = TRUE)
  expect_equal(spec379_rows(out$value, "B0")$init, 15000, tolerance = 1e-10)
  expect_equal(spec379_rows(out$value, "recruitment_deviation")$init,
               seq(-0.3, 0.2, by = 0.1))
  # The same placement as with the row present.
  full <- spec379_quiet(init_from(cfg, fit, fixed = "replace"))
  expected <- full$parameters[full$parameters$parameter != "steepness", ]
  row.names(expected) <- NULL
  got <- out$value$parameters
  row.names(got) <- NULL
  expect_equal(got, expected)
})

test_that("an opal_obj with a fit is reported too, and the rebuilt model matches it", {
  cfg <- spec379_config()
  original <- spec379_quiet(initial_state(cfg, initial_f = c(ll = 0.05, ps = 0.04),
                                          deviations = rep(0.1, 24)))
  original <- spec379_quiet(parameter_values(original, "initial_deviation", estimate = TRUE))
  x <- spec379_quiet(opal_fit(opal_obj(opal_setup(original)), check = FALSE,
                              control = list(iter.max = 3, eval.max = 5)))
  out <- spec379_capture(init_from(cfg, x, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  again <- spec379_capture(init_from(cfg2, x, fixed = "replace"), "init_from_no_rows")
  expect_identical(again$n, 0L)
  # ?init_from: free a deviation that the fit estimated.
  cfg3 <- spec379_quiet(parameter_values(again$value, "initial_deviation", estimate = TRUE))
  y <- spec379_build(cfg3)
  expect_equal(y$build$objective, x$fit$opt$objective, tolerance = 1e-8)
})

# A value and its b belong together: init_from() takes the b of a non-zero
# value that it puts into a fixed row whose b is 0, and says so.

# init_from() and the text of every message it raised.
spec379_said <- function(expr) {
  said <- character()
  value <- withCallingHandlers(suppressWarnings(expr), message = function(m) {
    said <<- c(said, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, text = paste(said, collapse = " "))
}

test_that("fixed non-zero initial deviations bring the fit's b with them", {
  cfg <- spec379_config()
  d <- rep(c(0.2, 0, -0.1, 0.15), 6)
  original <- spec379_quiet(initial_state(cfg, initial_f = c(ll = 0.05, ps = 0.04),
                                          deviations = d))
  b <- as.numeric(d != 0)
  b[4] <- 0.5  # a ramp value: taken from the fit's vector, not a default
  original <- spec379_quiet(parameter_values(original, "initial_bias_adjustment", init = b))
  x <- spec379_quiet(opal_fit(opal_obj(opal_setup(original)), check = FALSE,
                              control = list(iter.max = 3, eval.max = 5)))
  out <- spec379_capture(init_from(cfg, x, fixed = "replace"), "init_from_no_rows")
  expect_identical(out$n, 1L)
  cfg2 <- spec379_run(spec379_calls(out$text), out$value)
  again <- spec379_said(init_from(cfg2, x, fixed = "replace"))
  expect_match(again$text, "bias adjustment")
  expect_identical(spec379_capture(init_from(cfg2, x, fixed = "replace"), "init_from_no_rows")$n, 0L)
  r <- spec379_rows(again$value, "initial_deviation")
  expect_identical(nrow(r), 24L)
  expect_false(any(r$estimate))
  expect_equal(spec379_b(again$value, "initial"), b)
  expect_equal(spec379_build(again$value)$build$objective, x$fit$opt$objective,
               tolerance = 1e-8)
})
