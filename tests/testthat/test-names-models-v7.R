# The bundled models fitted on both engines (#301): the same estimates by name, with their
# standard errors, weights and comparison. All but Opakapaka are extended tests: they take minutes.

# wcpo_bet as it is bundled, without the length compositions that walk_config() adds and with
# which it converges on neither engine, from a larger stock.
names_wcpo_config <- function() {
  x <- opal::get_data("wcpo_bet", include_parameters = TRUE)
  x$parameters$log_B0 <- 15
  s301_quiet(opal_from_legacy(x$data, list(first_year = 1952, dt = 0.25),
                              parameters = x$parameters, map = get_map(x$parameters)))
}

expect_same_outputs <- function(model, steps = 5L) {
  cfg <- if (model == "wcpo_bet") names_wcpo_config() else walk_config(model)
  fits <- lapply(c(old = "0.2.0", new = "event_walk"), function(engine) {
    s301_fit(s301_object(cfg, engine = engine), newton_steps = steps)
  })
  e <- lapply(fits, function(x) as.data.frame(s301_quiet(opal_estimates(x))))
  # Nothing of the engine is needed to put the two side by side.
  old <- e$old[match(e$new$label, e$old$label), ]
  row.names(old) <- NULL
  old$engine_name <- sub("^rdev_y", "rdev_est", old$engine_name)
  expect_identical(nrow(e$new), nrow(e$old))
  expect_identical(anyDuplicated(e$new$label), 0L)
  # The engines keep a parameter in other places, and round their gradients differently.
  numbers <- c("estimate", "se", "start", "lower", "upper", "gradient", "internal", "place")
  expect_identical(e$new[setdiff(names(old), numbers)], old[setdiff(names(old), numbers)])
  expect_equal(e$new[c("start", "lower", "upper")], old[c("start", "lower", "upper")])
  # opal_baseline ends with two estimates at a bound: then neither engine gives an error.
  expect_identical(anyNA(e$new$se), model == "opal_baseline")
  expect_identical(anyNA(e$new$se), any(e$new$at_bound))
  if (!anyNA(old$se)) expect_lt(max(abs(e$new$estimate - old$estimate) / old$se), 1e-4)
  expect_equal(e$new$estimate, old$estimate, tolerance = 1e-6)
  expect_equal(e$new$se, old$se, tolerance = 1e-5)

  w <- list(old = opal_data_weights(fits$old, cfg), new = opal_data_weights(fits$new))
  expect_equal(as.data.frame(w$new), as.data.frame(w$old), tolerance = 1e-5)

  said <- s301_conditions(table <- opal_compare(fits, parameters = TRUE))
  expect_identical(nrow(said), 0L)
  expect_lt(max(table$delta), 1e-6)
  expect_identical(table$n_compared, rep(nrow(e$new), 2L))
  expect_lt(max(table$max_abs_par_diff), 1e-3)
  expect_identical(attr(table, "rules")$rule, "engine")

  init <- lapply(fits, function(x) s301_quiet(init_from(cfg, x))$parameters$init)
  expect_equal(init$new, init$old, tolerance = 1e-4)
}

test_that("Opakapaka: the outputs of a fit are the same on both engines", {
  expect_same_outputs("opakapaka")
})

for (model in c("io_yft", "opal_baseline", "wcpo_bet")) {
  test_that(paste0(model, ": the outputs of a fit are the same on both engines"), {
    skip_unless_extended()
    expect_same_outputs(model)
  })
}
