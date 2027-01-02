# Messages on selectivity: estimates off the grid, slots of a form, starts on the grid edge (#390).

test_that("summary() names estimated locations outside the bins of the model, on both engines", {
  fit <- function(engine, ...) {
    cfg <- s301_quiet(parameter_values(engine_config(), "selectivity", slot = "l50", ...))
    s301_attach(s301_object(cfg, engine = engine))
  }
  for (engine in c("event_walk", "0.2.0")) {
    # Midpoints of the bins: 15 to 95 cm.
    x <- fit(engine, version = "a", init = 150)
    expect_identical(summary(x)$off_grid, "a:l50 150 cm (bin midpoints 15 to 95 cm)")
    expect_output(print(x), "Selectivity off the grid: a:l50 150 cm", fixed = TRUE)
    # The first and the last midpoint are on the grid.
    for (edge in c(15, 95)) expect_length(summary(fit(engine, init = edge))$off_grid, 0L)
    expect_match(summary(fit(engine, version = "b", init = 14.9))$off_grid, "^b:l50 14.9 cm")
    expect_false(any(grepl("off the grid", utils::capture.output(print(fit(engine, init = 40))))))
  }
  # Before a fit there are no estimates; opal_setup() speaks of the starting values.
  cfg <- s301_quiet(parameter_values(engine_config(), "selectivity", slot = "l50", init = 150))
  expect_length(summary(s301_object(cfg))$off_grid, 0L)
  # An estimate of several fleets, with all of them.
  cfg <- engine_config()
  rows <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version %in% c("a", "b")
  l50 <- which(rows & !duplicated(cfg$parameters[c("parameter", "version")]))
  cfg$parameters$share[l50] <- "both"
  cfg$parameters$init[l50] <- 150
  expect_identical(summary(s301_attach(s301_object(cfg)))$off_grid,
                   "a:l50 150 cm (shared with b:l50; bin midpoints 15 to 95 cm)")
  # A fixed location is the user's own.
  expect_length(summary(fit("event_walk", init = 150, estimate = FALSE))$off_grid, 0L)
})

test_that("the ages of selectivity at age are compared with the ages of the model", {
  cfg <- s301_quiet(form(engine_config(), "selectivity_age", "a", "logistic"))
  cfg <- s301_quiet(parameter_values(cfg, "selectivity", quantity = "selectivity_age", slot = "a50",
                                     init = 9))
  expect_identical(summary(s301_attach(s301_object(cfg)))$off_grid,
                   "a:a50 9 yr (ages 1 to 6 yr)")
})

test_that("a wrong slot is answered with the slots that the form has", {
  cfg <- engine_config()
  text <- function(cfg, ...) {
    conditionMessage(tryCatch(parameter_values(cfg, "selectivity", init = 50, ...), error = identity))
  }
  said <- text(cfg, slot = "peak")
  expect_match(said, "slots: l50, l95_minus_l50.", fixed = TRUE)
  expect_false(grepl("unused|Choose", said))
  # A place that the form does not use is no slot; its row is reached by its number.
  expect_match(text(cfg, slot = "unused_3"), "'unused_3' is not a slot .*slots: l50, l95_minus_l50[.]$")
  expect_error(priors(cfg, "selectivity", slot = "unused_3", lambda = 0),
               class = "opal_verb_value", "unused_3")
  by_number <- s301_quiet(parameter_values(cfg, "selectivity", index = 3, init = 50))$parameters
  expect_true(all(by_number$init[by_number$parameter == "selectivity" & by_number$index == 3] == 50))
  mixed <- s301_quiet(form(cfg, "selectivity_length", "b", "double_normal"))
  expect_match(text(mixed, slot = "peak"), 'Choose the versions that have it: version = "b".', fixed = TRUE)
  expect_match(text(mixed, slot = "l50"), 'version = "a".', fixed = TRUE)
  # The advice works.
  expect_silent(s301_quiet(parameter_values(mixed, "selectivity", slot = "peak", version = "b", init = 50)))
  at_age <- s301_quiet(form(cfg, "selectivity_age", "a", "logistic"))
  expect_match(text(at_age, quantity = "selectivity_age", slot = "peak"),
               "slots: a50, a95_minus_a50.", fixed = TRUE)
  expect_match(text(at_age, quantity = "selectivity_age", slot = "unused_3"), "slots: a50, a95_minus_a50.",
               fixed = TRUE)
})

test_that("opal_setup() takes opal's own start of a double normal with the mode in an end bin", {
  start <- function(count) {
    d <- engine_data(fleets = "a")
    d$compositions$count <- rep(count, 5)
    cfg <- s301_quiet(form(engine_config(data = d), "selectivity_length", "a", "double_normal"))
    expect_no_error(s301_setup(cfg))
    expect_no_error(s301_setup(cfg, engine = "0.2.0"))
    cfg$parameters$init[cfg$parameters$parameter == "selectivity"][1]
  }
  first <- c(30, 16, 12, 9, 6, 4, 2, 1, 0)
  # Half a bin of 10 cm above the first midpoint; elsewhere the mode itself.
  expect_equal(start(first), 20)
  expect_equal(start(rev(first)), 95)
  expect_equal(start(c(1, 4, 9, 16, 20, 14, 8, 3, 1)), 55)
  # At age only a start on the first age moves, not one between the first two.
  at_age <- function(count) {
    d <- engine_data(fleets = "a")
    d$compositions$count <- rep(count, 5)
    cfg <- s301_quiet(form(engine_config(data = d), "selectivity_age", "a", "double_normal"))
    expect_no_error(s301_setup(cfg))
    p <- cfg$parameters
    p$init[p$parameter == "selectivity" & p$quantity == "selectivity_age"][1]
  }
  expect_equal(at_age(first), 1.5)
  expect_equal(at_age(c(16, 30, 12, 9, 6, 4, 2, 1, 0)), 1.225, tolerance = 1e-3)
})
