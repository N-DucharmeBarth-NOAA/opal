# Needs part B1 (`301-object`); the tests with a fit need B2 (`301-fits`).
# Topic 3: opal_update() (design section 4; ENGINE-SPEC R6).

# The refused arguments, with a value that would be valid on an old object, and the verb that
# the message has to name. No verb sets `random`: the message names the column of the table.
s301_refused_arguments <- function(x) {
  list(
    data = list(value = list(n_year = 5L), verb = "opal_config"),
    parameters = list(value = x[["parameters"]], verb = "parameter_values"),
    map = list(value = x[["map"]], verb = "parameter_values"),
    bounds = list(value = x[["bounds"]], verb = "parameter_values"),
    random = list(value = "rdev_y", verb = "random.*cfg\\$parameters|cfg\\$parameters.*random"),
    priors = list(value = list(), verb = "priors\\("),
    lambdas = list(value = list(cpue = 0.5), verb = "weights"))
}

test_that("a change of the model is refused, and the verb is named (R6)", {
  x <- s301_object(s301_config(estimate = c("B0", "catchability")))
  refused <- s301_refused_arguments(x)
  for (name in names(refused)) {
    call <- c(list(x), stats::setNames(list(refused[[name]]$value), name))
    error <- expect_error(do.call(opal_update, call), class = "opal_update_configured",
                          info = name)
    expect_identical(error$argument, name, info = name)
    expect_match(conditionMessage(error), refused[[name]]$verb, info = name)
    expect_match(conditionMessage(error), "opal_setup", fixed = TRUE, info = name)
  }
})

test_that("NULL, and a refused argument beside one that stays, are refused too (R6)", {
  x <- s301_object(s301_config())
  # On an old object `bounds = NULL` asks for the default bounds: missing() is the test.
  expect_error(opal_update(x, bounds = NULL), class = "opal_update_configured")
  expect_error(opal_update(x, map = NULL), class = "opal_update_configured")
  expect_error(opal_update(x, control = list(iter.max = 3), parameters = x[["parameters"]]),
               class = "opal_update_configured")
})

test_that("an object of 0.2.0 made from a setup is updated as today (section 4)", {
  x <- s301_object(s301_config(estimate = "B0"), engine = "0.2.0")
  p <- x$parameters
  p$log_B0 <- log(700)
  y <- opal_update(x, parameters = p)
  expect_equal(y$parameters$log_B0, log(700), tolerance = 1e-12)
})
