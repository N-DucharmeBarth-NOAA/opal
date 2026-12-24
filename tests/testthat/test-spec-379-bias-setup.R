# Specification tests of #379, point 2, opal_setup() and the model: deviations
# fixed at 0 with b above 0 give a message (id `setup_bias_adjustment_fixed`);
# the model is not changed by it. Written from the issue and the design only.

spec379_id <- "setup_bias_adjustment_fixed"

# Recruitment deviations fixed at 0 with b = 1, by a direct edit of the table
# (the verbs would set b to 0).
spec379_edit_fixed <- function(cfg) {
  i <- cfg$parameters$parameter == "recruitment_deviation"
  cfg$parameters$estimate[i] <- FALSE
  cfg
}

test_that("opal_setup() names fixed deviations, their size and the call", {
  cfg <- spec379_edit_fixed(spec379_config())
  out <- spec379_capture(opal_setup(cfg), spec379_id)
  expect_identical(out$n, 1L)
  expect_match(out$text, "6 recruitment deviation")
  expect_match(out$text, "16(\\.5)?% lower")
  expect_match(out$text, "0\\.6")
  # The model is not changed.
  expect_equal(unname(out$value$inputs$data$bias_adj_y), rep(1, 6))
  calls <- spec379_calls(out$text)
  expect_identical(length(calls), 1L)
  cfg2 <- spec379_run(calls, cfg)
  expect_identical(spec379_b(cfg2), rep(0, 6))
  expect_identical(spec379_capture(opal_setup(cfg2), spec379_id)$n, 0L)
})

test_that("the size follows sigma_R, and absent recruitment b rows count as 1", {
  cfg <- spec379_edit_fixed(spec379_config(sigma_r = 0.4))
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "recruitment_bias_adjustment", ]
  out <- spec379_capture(opal_setup(cfg), spec379_id)
  expect_identical(out$n, 1L)
  expect_match(out$text, "(7\\.7|8)% lower")
  expect_match(out$text, "0\\.4")
})

test_that("one message for initial and recruitment deviations, both calls", {
  cfg <- spec379_edit_fixed(spec379_config())
  cfg <- spec379_quiet(initial_state(cfg, deviations = TRUE))
  i <- cfg$parameters$parameter == "initial_bias_adjustment"
  cfg$parameters$init[i] <- 1
  out <- spec379_capture(opal_setup(cfg), spec379_id)
  expect_identical(out$n, 1L)
  expect_match(out$text, "24 initial")
  expect_match(out$text, "6 recruitment")
  calls <- spec379_calls(out$text)
  expect_identical(length(calls), 2L)
  cfg2 <- spec379_run(calls, cfg)
  expect_identical(spec379_b(cfg2, "initial"), rep(0, 24))
  expect_identical(spec379_b(cfg2, "recruitment"), rep(0, 6))
  expect_identical(spec379_capture(opal_setup(cfg2), spec379_id)$n, 0L)
})

test_that("valid cases are silent", {
  cfg <- spec379_config()
  silent <- function(x) expect_identical(spec379_capture(opal_setup(x), spec379_id)$n, 0L)
  silent(cfg)
  # Estimated initial deviations; fixed at 0 by the verb.
  silent(spec379_quiet(initial_state(cfg, deviations = TRUE)))
  silent(spec379_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE)))
  # Fixed at another value: not this message.
  silent(spec379_quiet(parameter_values(cfg, "recruitment_deviation", init = 0.2,
                                        estimate = FALSE)))
  # Absent initial b is 0.
  absent <- spec379_quiet(initial_state(cfg, deviations = TRUE))
  absent$parameters <- absent$parameters[
    absent$parameters$parameter != "initial_bias_adjustment", ]
  silent(absent)
  # Held by a phase only.
  silent(spec379_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2)))
})

test_that("the initial numbers are no longer multiplied by exp(-sigma_R^2 / 2)", {
  cfg <- spec379_quiet(parameter_values(spec379_config(), "recruitment_deviation",
                                        estimate = FALSE))
  numbers <- function(x) as.numeric(opal_report(spec379_build(x))$number_ysa[1, 1, ])
  none <- numbers(cfg)
  zero <- numbers(spec379_quiet(initial_state(cfg, deviations = TRUE)))
  expect_equal(zero, none, tolerance = 1e-10)
  # Element by element: N_a exp(d_a - b_a sigma_R^2 / 2), b_a = 1 where d_a != 0.
  d <- rep(0, 24)
  d[c(3, 7, 24)] <- c(0.3, -0.2, 0.1)
  mixed <- numbers(spec379_quiet(initial_state(cfg, deviations = d)))
  expect_equal(mixed, none * exp(d - (d != 0) * 0.6^2 / 2), tolerance = 1e-10)
})

test_that("fixed recruitment deviations give the stock-recruit recruitment", {
  cfg <- spec379_config()
  verb <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE))
  edit <- spec379_edit_fixed(cfg)
  a <- opal_report(spec379_build(verb))$number_ysa
  b <- opal_report(spec379_build(edit))$number_ysa
  # Step 2's recruits are of the same spawning output in both (nothing has
  # aged into the spawners' differences yet, to first order), so their ratio is
  # exp(-sigma_R^2 / 2) on the unchanged model and 1 after the verb.
  expect_equal(b[2, 1, 1] / a[2, 1, 1], exp(-0.6^2 / 2), tolerance = 1e-2)
})
