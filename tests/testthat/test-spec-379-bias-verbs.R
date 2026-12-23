# Specification tests of #379, point 2, the verbs: deviations fixed at 0 get a
# bias adjustment b of 0. Written from the issue and the accepted design only.

test_that("only the matched elements change, element by element", {
  cfg <- spec379_config()
  out <- spec379_capture(
    parameter_values(cfg, "recruitment_deviation", index = c(2, 4), estimate = FALSE),
    "verb_bias_adjustment")
  expect_identical(out$n, 1L)
  expect_match(out$text, "2 recruitment deviation")
  expect_identical(spec379_b(out$value), c(1, 0, 1, 0, 1, 1))
  # Zeros and other values mixed: b of a deviation fixed at another value stays.
  mixed <- spec379_capture(
    parameter_values(cfg, "recruitment_deviation", init = c(0, 0.2, 0, -0.1, 0, 0),
                     estimate = FALSE), "verb_bias_adjustment")
  expect_identical(mixed$n, 1L)
  expect_match(mixed$text, "4 recruitment deviation")
  expect_identical(spec379_b(mixed$value), c(0, 1, 0, 1, 0, 0))
})

test_that("estimate = FALSE through `years` changes that step only", {
  cfg <- spec379_config()
  value <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", years = 2003,
                                          estimate = FALSE))
  expect_identical(spec379_b(value), c(1, 1, 0, 1, 1, 1))
})

test_that("`init` alone applies the rule to rows that are fixed", {
  cfg <- spec379_config()
  fixed <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", init = 0.2,
                                          estimate = FALSE))
  expect_identical(spec379_b(fixed), rep(1, 6))
  zero <- spec379_capture(parameter_values(fixed, "recruitment_deviation", init = 0),
                          "verb_bias_adjustment")
  expect_identical(zero$n, 1L)
  expect_identical(spec379_b(zero$value), rep(0, 6))
  # `init` on estimated rows: they are not fixed.
  free <- spec379_capture(parameter_values(cfg, "recruitment_deviation", init = 0),
                          "verb_bias_adjustment")
  expect_identical(free$n, 0L)
  expect_identical(spec379_b(free$value), rep(1, 6))
})

test_that("initial deviations follow the same rule", {
  cfg <- spec379_quiet(initial_state(spec379_config(), deviations = TRUE))
  free <- spec379_capture(parameter_values(cfg, "initial_deviation", estimate = TRUE),
                          "verb_bias_adjustment")
  expect_identical(free$n, 1L)
  expect_match(free$text, "24 ")
  expect_match(free$text, "to 1")
  expect_identical(spec379_b(free$value, "initial"), rep(1, 24))
  fix <- spec379_capture(parameter_values(free$value, "initial_deviation", estimate = FALSE),
                         "verb_bias_adjustment")
  expect_identical(fix$n, 1L)
  expect_identical(spec379_b(fix$value, "initial"), rep(0, 24))
})

test_that("a phase hold and a random deviation are not fixed", {
  cfg <- spec379_config()
  phased <- spec379_capture(parameter_values(cfg, "recruitment_deviation", phase = 2),
                            "verb_bias_adjustment")
  expect_identical(phased$n, 0L)
  expect_identical(spec379_b(phased$value), rep(1, 6))
  random <- cfg
  i <- random$parameters$parameter == "recruitment_deviation"
  random$parameters$random[i] <- TRUE
  out <- spec379_capture(parameter_values(random, "recruitment_deviation", init = 0),
                         "verb_bias_adjustment")
  expect_identical(out$n, 0L)
  expect_identical(spec379_b(out$value), rep(1, 6))
})

test_that("only recruitment rows are added, and only when deviations are fixed at 0", {
  cfg <- spec379_config()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "recruitment_bias_adjustment", ]
  # Fixed at another value, or estimated: nothing is added.
  other <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", init = 0.1,
                                          estimate = FALSE))
  expect_identical(nrow(other$parameters), nrow(cfg$parameters))
  value <- spec379_quiet(parameter_values(cfg, "recruitment_deviation", estimate = FALSE,
                                          index = 1:2))
  expect_identical(spec379_b(value), c(0, 0, 1, 1, 1, 1))
  expect_identical(nrow(value$parameters), nrow(cfg$parameters) + 6L)
  # Initial ages: absent is 0 there.
  initial <- spec379_quiet(initial_state(spec379_config(), deviations = TRUE))
  p <- initial$parameters
  initial$parameters <- p[p$parameter != "initial_bias_adjustment", ]
  value <- spec379_quiet(parameter_values(initial, "initial_deviation", estimate = FALSE))
  expect_identical(nrow(value$parameters), nrow(initial$parameters))
})

test_that("an imported configuration changes b on a verb call, with the message", {
  cfg <- setup_legacy_config("opakapaka")
  n <- nrow(spec379_rows(cfg, "recruitment_deviation"))
  out <- spec379_capture(parameter_values(cfg, "recruitment_deviation", init = 0,
                                          estimate = FALSE), "verb_bias_adjustment")
  expect_identical(out$n, 1L)
  expect_identical(spec379_b(out$value), rep(0, n))
})
