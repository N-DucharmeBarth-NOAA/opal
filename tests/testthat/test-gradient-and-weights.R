# The gradient that decides in the tables of several fits, and opal_data_weights() of fits with random
# effects (comments on #312).

# A B0 whose lower bound is far above its estimate.
at_bound_config <- function() {
  s301_quiet(parameter_values(s301_config(estimate = c("B0", "catchability")), "B0", lower = 5000,
                              init = 6000))
}

test_that("opal_compare() and opal_multistart() show the gradient that decides, and what is at a bound", {
  for (engine in c("event_walk", "0.2.0")) {
    object <- s301_object(at_bound_config(), engine = engine)
    held <- s301_quiet(opal_fit(object))
    metrics <- held$validation$fit$metrics
    # The gradient of B0 at its bound is not small, and does not matter.
    expect_gt(metrics$max_gradient, 0.1)
    free <- s301_quiet(opal_fit(s301_object(s301_config(estimate = c("B0", "catchability")),
                                            engine = engine)))
    table <- s301_quiet(opal_compare(held = held, free = free))
    expect_identical(table$max_gradient, c(metrics$max_gradient_kkt,
                                           free$validation$fit$metrics$max_gradient_kkt))
    expect_lt(max(table$max_gradient), 1e-3)
    expect_identical(table$at_bounds, c(1L, 0L))
    # Without a check, from the record of the optimisation.
    unchecked <- s301_quiet(opal_fit(object, check = FALSE))
    table <- s301_quiet(opal_compare(unchecked, unchecked))
    expect_identical(table$max_gradient[1], unchecked$fit$diagnostics$optimisation$max_gradient_kkt)
    expect_identical(table$at_bounds[1], 1L)
    # The raw one stays in the diagnostics.
    expect_gt(s301_quiet(opal_compare(held, held, what = "diagnostics"))$max_gradient_opt[1], 0.1)
  }
  runs <- s301_quiet(opal_multistart(object, opal_jitter(object, 1, seed = 1)))
  expect_lt(max(runs$table$max_gradient), 1e-3)
  expect_identical(runs$table$at_bounds, rep(1L, 2))
  # A check stored before opal had the other gradient has the largest of all.
  old <- list(validation = list(fit = list(metrics = list(max_gradient = 0.4), passes = TRUE)),
              fit = list(opt = list(objective = 1, convergence = 0L)))
  expect_identical(.opal_fit_columns(list(old))[c("max_gradient", "at_bounds")],
                   data.frame(max_gradient = 0.4, at_bounds = NA_integer_))
})

test_that("the weights of a fit with random effects are those of its joint objective", {
  cfg <- s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))
  for (engine in c("event_walk", "0.2.0")) {
    fit <- s301_quiet(opal_fit(s301_object(cfg, engine = engine), check = FALSE))
    w <- opal_data_weights(fit)
    parameters <- fit$fit$parameters
    rdev <- parameters[[if (engine == "0.2.0") "rdev_y" else "rdev_est"]]
    expect_gt(max(abs(rdev)), 0.01)
    # By hand: normal deviations with SD sigma_r.
    sigma_r <- exp(parameters$log_sigma_r)
    expect_equal(w$nll[w$component == "recruitment"],
                 -sum(stats::dnorm(rdev, 0, sigma_r, log = TRUE)), tolerance = 1e-8)
    expect_equal(sum(w$share), 1, tolerance = 1e-12)
    expect_equal(sum(w$nll), attr(w, "objective"), tolerance = 1e-12)
    expect_equal(attr(w, "marginal"), fit$fit$opt$objective, tolerance = 1e-8)
    expect_gt(abs(attr(w, "marginal") - attr(w, "objective")), 0.01)
    expect_output(print(w), "joint objective at the fitted random effects.*integrated out")
  }
  # Without them nothing is said of a joint objective.
  penalised <- opal_data_weights(s301_attach(s301_config(estimate = "B0")))
  expect_null(attr(penalised, "marginal"))
  expect_output(print(penalised), "^Data weights \\(objective ")
})
