# Cases of the second (Gemini) review of #379.

fit_of <- function(cfg) {
  spec379_quiet(opal_fit(opal_obj(opal_setup(cfg)), check = FALSE,
                         control = list(iter.max = 3, eval.max = 5)))
}

# The objective at the start of the rebuilt model, after init_from().
rebuilt <- function(cfg, fit) {
  spec379_build(spec379_quiet(init_from(cfg, fit, fixed = "replace")))$build$objective
}

fixed <- function(cfg, quantity) {
  spec379_quiet(parameter_values(cfg, quantity, estimate = FALSE))
}

# Deviations estimated, with the adjustment `b` (its start: 0 for initial ages).
with_b <- function(quantity, b) {
  cfg <- spec379_config()
  if (quantity == "initial_deviation") {
    cfg <- spec379_quiet(initial_state(cfg, deviations = rep(0.1, 24)))
    cfg <- spec379_quiet(parameter_values(cfg, quantity, estimate = TRUE))
  }
  adjustment <- sub("deviation", "bias_adjustment", quantity)
  spec379_quiet(parameter_values(cfg, adjustment, init = b))
}

test_that("fixed deviations take a fitted object's adjustment, whatever cfg had", {
  for (quantity in c("recruitment_deviation", "initial_deviation")) {
    n <- if (quantity == "initial_deviation") 24L else 6L
    ramp <- seq(0.1, 0.9, length.out = n)
    adjustment <- sub("deviation", "bias_adjustment", quantity)
    base <- with_b(quantity, 1)
    fits <- list(ramp = fit_of(with_b(quantity, ramp)), zero = fit_of(with_b(quantity, 0)),
                 one = fit_of(with_b(quantity, 1)))
    # cfg fixed at 0 (b 0) and fixed at another value (b 1).
    zero <- spec379_quiet(parameter_values(fixed(base, quantity), quantity, init = 0))
    one <- spec379_quiet(parameter_values(zero, quantity, init = 0.1))
    for (cfg in list(zero, one, spec379_quiet(init_from(one, fits$ramp, fixed = "replace")))) {
      for (fit in fits) {
        expect_equal(rebuilt(cfg, fit), fit$fit$opt$objective, tolerance = 1e-8)
      }
    }
    b <- spec379_rows(spec379_quiet(init_from(one, fits$ramp, fixed = "replace")), adjustment)$init
    # The last recruitment deviation is exactly 0 in the fit and was 0: it stays.
    informed <- if (quantity == "initial_deviation") seq_len(n) else 1:5
    expect_equal(b[informed], ramp[informed])
  }
})

test_that("a fit that puts 0 into a fixed deviation brings its adjustment", {
  cfg <- fixed(spec379_config(), "recruitment_deviation")
  fit <- fit_of(cfg)
  other <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", init = 0.1))
  r <- spec379_capture(init_from(other, fit, fixed = "replace"), "verb_bias_adjustment")
  expect_identical(r$n, 1L)
  expect_identical(spec379_b(r$value), rep(0, 6))
  expect_equal(spec379_build(r$value)$build$objective, fit$fit$opt$objective, tolerance = 1e-8)
})

test_that("a configuration given its own fit does not change", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "recruitment_deviation",
                                        init = c(0.3, -0.2, 0, 0, 0, 0), estimate = FALSE))
  cfg <- spec379_quiet(parameter_values(cfg, "recruitment_bias_adjustment",
                                        init = c(0.4, 0.5, 0.6, 0, 1, 1)))
  r <- spec379_capture(init_from(cfg, fit_of(cfg), fixed = "replace"), "verb_bias_adjustment")
  expect_identical(r$n, 0L)
  expect_identical(spec379_b(r$value), spec379_b(cfg))
})

test_that("a parameter list sets b to 1 from 0 to a value, and to 0 back to 0", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "recruitment_deviation",
                                        init = c(0.3, 0.3, 0, 0, 0.3, 0), estimate = FALSE))
  cfg <- spec379_quiet(parameter_values(cfg, "recruitment_bias_adjustment",
                                        init = c(0.5, 0.5, 0, 0.7, 0, 0)))
  r <- spec379_capture(init_from(cfg, list(rdev_y = c(0, 0.2, 0.1, 0.1, 0.1, 0)), fixed = "replace"),
                       "verb_bias_adjustment")
  expect_identical(r$n, 1L)
  expect_identical(spec379_b(r$value), c(0, 0.5, 1, 0.7, 0, 0))
})

test_that("names with quotes, backslashes, spaces and accents give calls that run", {
  names <- c("long line", "d'orbigny", "10\" gill\\net", "c\u00f4ti\u00e8re")
  index <- "idx \"1\" \u00e9t\u00e9"
  fleets <- data.frame(fleet = names, type = c("fishery", "fishery", "fishery", "survey"),
                       units = c("t", "t", "t", NA))
  catch <- do.call(rbind, lapply(names[1:3], function(f) {
    data.frame(fleet = f, year = 2001:2004, value = c(100, 110, 120, 105), units = "t")
  }))
  data <- spec379_quiet(opal_data(
    fleets = fleets, catch = catch,
    indices = data.frame(index = index, fleet = names[4], year = 2001:2004,
                         value = c(1.1, 1, 0.9, 0.95), sd_log = 0.2),
    compositions = data.frame(fleet = rep(names[c(1, 3, 4)], each = 5), type = "length",
                              year = 2002, bin_lower = rep(seq(20, 60, 10), 3),
                              bin_upper = rep(seq(30, 70, 10), 3),
                              count = rep(c(2, 8, 15, 7, 3), 3))))
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 80, k = 0.2, t0 = 0),
                 growth_cv = 0.1, maturity = c(length_50 = 40, length_95 = 55),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  cfg <- spec379_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate",
                                   biology = bio))
  moved <- spec379_capture(parameter_values(cfg, "catchability", init = 2), "verb_prior_moved")
  expect_identical(moved$n, 1L)
  back <- spec379_run(moved$restore, moved$value)
  expect_identical(spec379_rows(back, "catchability")$prior_par1,
                   spec379_rows(cfg, "catchability")$prior_par1)
  multinomial <- spec379_quiet(weights(cfg, "length_composition", distribution = "multinomial"))
  fitted <- spec379_build(cfg)
  values <- fitted$parameters
  values$log_init_F_f <- log(c(0.1, 0.1, 0.1, 1e-8))
  fitted$fit <- list(parameters = values)
  r <- spec379_capture(init_from(multinomial, fitted, fixed = "replace"), "init_from_no_rows")
  calls <- spec379_calls(r$text)
  expect_length(calls, 2L)
  added <- spec379_run(calls, r$value)
  expect_identical(spec379_capture(init_from(added, fitted, fixed = "replace"), "init_from_no_rows")$n, 0L)
})

theta_fit <- function(cfg) {
  fitted <- spec379_build(cfg)
  values <- fitted$parameters
  values$log_lf_tau <- rep(log(3), 3)
  fitted$fit <- list(parameters = values)
  fitted
}

test_that("a fleet whose compositions the fit did not use is not reported", {
  cfg <- spec379_quiet(weights(spec379_config(), "length_composition",
                               distribution = "multinomial"))
  cfg <- spec379_quiet(weights(cfg, "length_composition", target = "survey", use = FALSE))
  cfg <- spec379_quiet(weights(cfg, "length_composition", target = c("ll", "ps"),
                               distribution = "dirichlet_multinomial"))
  expect_identical(spec379_capture(init_from(cfg, theta_fit(cfg), fixed = "replace"), "init_from_no_rows")$n, 0L)
  # Used by the fit but not by cfg.
  fitted <- theta_fit(spec379_config())
  without <- spec379_config()
  without <- spec379_quiet(weights(without, "length_composition",
                                   distribution = "multinomial"))
  without <- spec379_quiet(weights(without, "length_composition", target = "survey",
                                   use = FALSE))
  text <- spec379_capture(init_from(without, fitted, fixed = "replace"), "init_from_no_rows")$text
  expect_no_match(text, "survey")
})

test_that("no weights() call that would leave two distributions", {
  fitted <- theta_fit(spec379_quiet(weights(spec379_config(), "length_composition",
                                            distribution = "dirichlet")))
  mixed <- spec379_quiet(weights(spec379_config(), "length_composition", target = "survey",
                                 distribution = "multinomial"))
  r <- spec379_capture(init_from(mixed, fitted, fixed = "replace"), "init_from_no_rows")
  expect_identical(r$n, 1L)
  expect_length(spec379_calls(r$text), 0L)
  expect_match(r$text, "'length_comp_theta' (target 'survey'", fixed = TRUE)
})

test_that("the printed priors() call leaves another group's prior alone", {
  cfg <- spec379_quiet(partition(spec379_config(), sex = c("female", "male")))
  cfg <- spec379_quiet(weights(cfg, "length_composition", target = "ll", group = "female",
                               distribution = "dirichlet_multinomial"))
  cfg <- spec379_quiet(parameter_values(cfg, "length_comp_theta", target = "ll", init = c(2, 5)))
  r <- spec379_capture(parameter_values(cfg, "length_comp_theta", target = "ll",
                                        group = "all", init = 3), "verb_prior_moved")
  expect_match(r$restore, 'group = "all"', fixed = TRUE)
  back <- spec379_run(r$restore, r$value)
  expect_identical(spec379_rows(back, "length_comp_theta")$prior_par1,
                   spec379_rows(cfg, "length_comp_theta")$prior_par1)
})

test_that("a move that is only rounding is not reported", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "length_comp_theta", target = "ll",
                                        init = 1 + 1e-15))
  r <- spec379_capture(parameter_values(cfg, "length_comp_theta", target = "ll", init = 1),
                       "verb_prior_moved")
  expect_identical(r$n, 0L)
  p <- spec379_rows(r$value, "length_comp_theta")
  expect_identical(p$prior_par1, p$init)
})

test_that("the setup message gives the largest change, up or down", {
  cfg <- spec379_config(sigma_r = 1)
  i <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$estimate[i] <- FALSE
  cfg$parameters$init[cfg$parameters$parameter == "recruitment_bias_adjustment"] <-
    c(-0.9, 1, 0, 0, 0, 0)
  text <- spec379_capture(opal_setup(cfg), "setup_bias_adjustment_fixed")$text
  expect_match(text, "up to 57% higher", fixed = TRUE)
})

test_that("added adjustment rows are 0 only for the deviations the call names", {
  cfg <- spec379_config()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "recruitment_bias_adjustment", ]
  i <- cfg$parameters$parameter == "recruitment_deviation" & cfg$parameters$index <= 2
  cfg$parameters$estimate[i] <- FALSE
  r <- spec379_capture(parameter_values(cfg, "recruitment_deviation", estimate = FALSE,
                                        index = 6), "verb_bias_adjustment")
  expect_identical(spec379_b(r$value), c(1, 1, 1, 1, 1, 0))
  expect_match(r$text, "of 1 recruitment deviation(s) to 0", fixed = TRUE)
})

test_that("a fleet the fit left out is not reported, although cfg uses it", {
  left_out <- spec379_quiet(weights(spec379_config(), "length_composition",
                                    distribution = "dirichlet_multinomial"))
  left_out <- spec379_quiet(weights(left_out, "length_composition", target = "survey",
                                    use = FALSE))
  fitted <- theta_fit(left_out)
  cfg <- spec379_config()
  p <- cfg$parameters
  cfg$parameters <- p[p$parameter != "length_comp_theta", ]
  r <- spec379_capture(init_from(cfg, fitted, fixed = "replace"), "init_from_no_rows")
  expect_identical(r$n, 1L)
  expect_match(r$text, "'ll'", fixed = TRUE)
  expect_no_match(r$text, "survey")
})

test_that("zeros that keep another adjustment than the fit's are named, not changed", {
  # An older script's fit: fixed initial deviations of 0 with b = 1.
  cfg <- spec379_quiet(initial_state(spec379_config(), initial_f = 0.05, deviations = TRUE))
  old <- spec379_quiet(parameter_values(cfg, "initial_bias_adjustment", init = 1))
  fit <- fit_of(old)
  r <- spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_bias_kept")
  expect_identical(r$n, 1L)
  expect_match(r$text, "24 initial-age deviation(s)", fixed = TRUE)
  expect_match(r$text, "index 1-24: 1 in the fit, 0 in `cfg`", fixed = TRUE)
  expect_identical(spec379_b(r$value, "initial"), rep(0, 24))
  expect_false(abs(spec379_build(r$value)$build$objective - fit$fit$opt$objective) < 1e-3)
  # The fit's values: no message.
  expect_identical(spec379_capture(init_from(old, fit, fixed = "replace"), "init_from_bias_kept")$n, 0L)
  # Estimated in cfg: their adjustment is not the fit's to give (#373).
  free <- spec379_quiet(parameter_values(cfg, "initial_deviation", estimate = TRUE))
  free <- spec379_quiet(parameter_values(free, "initial_bias_adjustment", init = 0))
  expect_identical(spec379_capture(init_from(free, fit, fixed = "replace"), "init_from_bias_kept")$n, 0L)
  # Rows to set: nothing about adding them.
  expect_no_match(r$text, "add them first", fixed = TRUE)
  # Without any initial-state rows the adjustment is 0 too.
  none <- spec379_quiet(initial_state(spec379_config(), initial_f = 0.05))
  r <- spec379_capture(init_from(none, fit, fixed = "replace"), "init_from_bias_kept")
  expect_identical(r$n, 1L)
  # There are no rows to set: the message says what adds them, and that works.
  expect_match(r$text, "add them first with initial_state(cfg, deviations = TRUE)", fixed = TRUE)
  added <- spec379_quiet(initial_state(none, deviations = TRUE))
  added <- spec379_quiet(parameter_values(added, "initial_bias_adjustment", init = 1))
  again <- spec379_capture(init_from(added, fit, fixed = "replace"), "init_from_bias_kept")
  expect_identical(again$n, 0L)
  expect_equal(spec379_build(again$value)$build$objective, fit$fit$opt$objective,
               tolerance = 1e-8)
})

test_that("an ordinary fit's zero in fixed deviations: held at 0, the objective can differ", {
  # The last recruitment deviation of a fit is estimated at exactly 0.
  cfg <- spec379_config()
  fit <- fit_of(cfg)
  zero <- fixed(cfg, "recruitment_deviation")
  r <- spec379_capture(init_from(zero, fit, fixed = "replace"), "init_from_bias_kept")
  expect_identical(r$n, 1L)
  expect_match(r$text, "deviations that are 0 in the fit and held at 0 in `cfg`", fixed = TRUE)
  expect_match(r$text, "1 recruitment deviation(s), 'recruitment_bias_adjustment' at index 6",
               fixed = TRUE)
  expect_match(r$text, "can differ from the fit's", fixed = TRUE)
  expect_equal(spec379_build(r$value)$build$objective, fit$fit$opt$objective, tolerance = 1e-8)
})

test_that("recruitment zeros that keep another adjustment are named", {
  cfg <- fixed(spec379_config(), "recruitment_deviation")
  fit <- fit_of(spec379_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1)))
  zero <- spec379_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 0))
  r <- spec379_capture(init_from(zero, fit, fixed = "replace"), "init_from_bias_kept")
  expect_identical(r$n, 1L)
  expect_match(r$text, "6 recruitment deviation(s)", fixed = TRUE)
  expect_identical(spec379_b(r$value), rep(0, 6))
  # Without adjustment rows: the call the message names adds them.
  bare <- cfg
  bare$parameters <- bare$parameters[bare$parameters$parameter != "recruitment_bias_adjustment", ]
  fit_low <- fit_of(zero)
  r <- spec379_capture(init_from(bare, fit_low, fixed = "replace"), "init_from_bias_kept")
  expect_identical(r$n, 1L)
  call <- "parameter_values(cfg, \"recruitment_deviation\", estimate = FALSE)"
  expect_match(r$text, paste("add them first with", call), fixed = TRUE)
  added <- spec379_quiet(eval(parse(text = call), list(cfg = bare)))
  expect_identical(spec379_capture(init_from(added, fit_low, fixed = "replace"), "init_from_bias_kept")$n, 0L)
  expect_identical(spec379_capture(init_from(cfg, fit, fixed = "replace"), "init_from_bias_kept")$n,
                   as.integer(any(spec379_b(cfg) != 1)))
})
