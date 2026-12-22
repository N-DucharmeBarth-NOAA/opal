# Spec tests for #359: opal_bias_adjust().

test_that("the provenance has at_bound", {
  held <- spec359_deviation_bound_fit()
  out <- spec359_quiet(opal_bias_adjust(held$fit, max_refits = 1, newton_steps = 5L))
  record <- out$fit$diagnostics$bias_adjustment
  expect_equal(as.integer(record$at_bound$rdev_y), held$j)
  expect_equal(as.integer(record$at_bound$init_rdev_a), held$k)
  expect_equal(unname(out$data$bias_adj_y[held$j]), 0)
  expect_equal(unname(out$data$init_bias_adj_a[held$k]), 0)
})

test_that("opal_bias_adjust() stores b_y, or the ramp, and refits", {
  first <- spec359_b_one_fit()
  before <- first
  taylor <- methot_taylor_ramp(first)
  for (form in c("values", "ramp")) {
    out <- spec359_adjusted(form)
    expect_s3_class(out, "opal_obj")
    expect_identical(out$validation$fit$metrics$status, "converged", info = form)
    expect_equal(unname(out$data$bias_adj_y),
                 unname(if (form == "values") taylor$b_y else taylor$ramp_y), tolerance = 1e-8)
    expect_equal(unname(out$data$init_bias_adj_a), unname(taylor$b_a), tolerance = 1e-8)
    expect_identical(out$parameters, first$parameters)
    expect_identical(out$map, first$map)
    expect_identical(out$bounds, first$bounds)
    expect_identical(out$control, first$control)
    other <- setdiff(names(first$data), c("bias_adj_y", "init_bias_adj_a"))
    expect_identical(out$data[other], first$data[other])
  }
  expect_identical(first, before)
  # b = 1 overstates B0 in a penalised fit.
  expect_lt(spec359_B0_of(spec359_adjusted("values")), spec359_B0_of(first))
})

test_that("the result records how the bias adjustment was made", {
  first <- spec359_b_one_fit()
  for (form in c("values", "ramp")) {
    out <- spec359_adjusted(form)
    record <- out$fit$diagnostics$bias_adjustment
    expect_true(all(c("form", "sigma_r", "bias_adj_y", "init_bias_adj_a", "se_y", "se_a",
                      "ramp", "rmse", "previous", "first", "max_change", "at_bound") %in%
                      names(record)))
    expect_identical(record$form, form)
    expect_equal(record$n_refits, 1)
    expect_false(record$tolerance_met)
    expect_equal(record$sigma_r, exp(opaka_inputs()$parameters$log_sigma_r))
    expect_equal(record$bias_adj_y, out$data$bias_adj_y)
    expect_equal(record$init_bias_adj_a, out$data$init_bias_adj_a)
    # The stored values are those of the stored SEs and ramp.
    b_of <- function(se) unname(pmin(pmax(1 - se^2 / record$sigma_r^2, 0), 1))
    ramp_y <- get_bias_adj_vector(seq_along(record$se_y), TRUE, record$ramp$bias_years,
                                  record$ramp$max_bias_adj)
    used <- if (form == "values") b_of(record$se_y) else ramp_y
    expect_equal(unname(record$bias_adj_y), used, tolerance = 1e-8, info = form)
    expect_equal(unname(record$init_bias_adj_a), b_of(record$se_a), tolerance = 1e-8,
                 info = form)
    expect_equal(record$rmse, sqrt(mean((ramp_y - b_of(record$se_y))^2)), tolerance = 1e-8)
    expect_equal(record$previous$bias_adj_y, first$data$bias_adj_y)
    expect_equal(record$previous$init_bias_adj_a, first$data$init_bias_adj_a)
    expect_equal(record$first$par, first$fit$opt$par)
    expect_equal(record$first$objective, first$fit$opt$objective)
    expect_equal(unname(record$first$B0), spec359_B0_of(first), tolerance = 1e-8)
  }
})

test_that("max_change compares the same form at the refit with the values used", {
  for (form in c("values", "ramp")) {
    out <- spec359_adjusted(form)
    record <- out$fit$diagnostics$bias_adjustment
    ref <- spec359_independent(out)
    at_refit <- if (form == "values") ref$b_y else methot_taylor_ramp(out)$ramp_y
    change <- max(abs(c(unname(at_refit) - unname(record$bias_adj_y),
                        unname(ref$b_a) - unname(record$init_bias_adj_a))))
    expect_equal(unname(record$max_change), change, tolerance = 1e-6, info = form)
  }
})

test_that("fixed initial deviations get b = 0 at 0, and keep their b elsewhere", {
  n <- small_opal_object(FALSE)$data$n_age
  init <- replace(numeric(n), 1L, 0.02)
  first <- small_bias_fit(rec_free = c(TRUE, TRUE), init = init, init_free = FALSE,
                          data = list(init_bias_adj_a = seq(0.1, 0.5, length.out = n)))
  out <- spec359_quiet(opal_bias_adjust(first, max_refits = 1, newton_steps = 5L))
  expect_identical(out$data$init_bias_adj_a,
                   ifelse(init == 0, 0, first$data$init_bias_adj_a))
  expect_equal(unname(out$data$bias_adj_y), unname(methot_taylor_ramp(first)$b_y),
               tolerance = 1e-8)
})

test_that("opal_bias_adjust() drops old draws, keeps the setup record and passes `...` on", {
  cfg <- parameter_values(setup_legacy_config("opakapaka"), "recruitment_bias_adjustment",
                          init = 1)
  first <- spec359_polished(spec359_quiet(opal_obj(opal_setup(cfg))))
  expect_false(is.null(first$configuration$setup))
  first <- spec359_quiet(opal_mcmc(first, sampler = mock_opal_sampler, check = FALSE, chains = 2L))
  expect_false(is.null(first$mcmc))
  out <- spec359_quiet(opal_bias_adjust(first, max_refits = 1, check = FALSE))
  expect_null(out$mcmc)
  expect_null(out$validation$fit)
  expect_identical(out$configuration$setup, first$configuration$setup)
  expect_false(isTRUE(all.equal(out$data$bias_adj_y, first$data$bias_adj_y)))
})

test_that("a multistart fit can be adjusted", {
  first <- small_bias_fit(rec_free = c(TRUE, TRUE))
  starts <- list(here = first$fit$opt$par)
  multi <- spec359_quiet(opal_multistart(first, starts, newton_steps = 5L))
  out <- spec359_quiet(opal_bias_adjust(multi$fit, max_refits = 1, newton_steps = 5L))
  expect_equal(unname(out$data$bias_adj_y), unname(methot_taylor_ramp(multi$fit)$b_y),
               tolerance = 1e-8)
})

test_that("a fit without estimated deviations is refused", {
  map <- opaka_inputs()$map
  map$rdev_y <- factor(rep(NA, 75L))
  map$init_rdev_a <- factor(rep(NA, 44L))
  spec359_both_refuse(spec359_polished(spec359_opaka_x(map = map)), "opal_bias_adjust_no_deviations")
})

test_that("a Hessian that is not positive definite is refused", {
  # Without priors, the dispersion of a fleet without compositions is flat.
  d <- opaka_inputs()$data
  d$priors <- NULL
  map <- opaka_inputs()$map
  map$log_lf_tau <- factor(c(NA, 1, NA))
  x <- spec359_quiet(opal_build(spec359_opaka_x(d, map = map)))
  start <- opal_rtmb(x)$par
  start[names(start) != "log_lf_tau"] <- spec359_polished(spec359_opaka_x(d))$fit$opt$par
  invisible(capture.output(fit <- spec359_quiet(opal_fit(x, start = start))))
  obj <- opal_rtmb(fit, fresh = TRUE)
  expect_true(all(obj$he(fit$fit$opt$par)[names(fit$fit$opt$par) == "log_lf_tau", ] == 0))
  expect_lt(fit$fit$diagnostics$optimisation$max_gradient_kkt, 1e-3)
  spec359_both_refuse(fit, "opal_bias_adjust_hessian")
})
