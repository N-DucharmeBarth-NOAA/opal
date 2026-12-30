# opal_tune_sigma_r() (#377) where it has no answer: an error with its reason and the
# refits, never a value. See helper-tune-sigma-r.R.

test_that("a sigma_r that collapses is an error, and no value is returned", {
  # Almost no variation of recruitment and a poor index.
  fit <- tune_fit(tune_data(sd = 0.1, cv = 0.4))
  for (method in c("update", "ss3")) {
    e <- tune_error(fit, method)
    expect_s3_class(e, "opal_tune_sigma_r_collapsed")
    expect_match(conditionMessage(e), "lower limit of 0.05")
    expect_match(conditionMessage(e), "do not show more variation.*random effects")
    expect_equal(tail(e$path$sigma_r, 2), c(0.05, 0.05))
    expect_lt(tail(e$path$implied, 1), 0.05)
    expect_identical(e$method, method)
  }
})

test_that("a search that has not settled, or runs to a limit, is an error", {
  fit <- tune_base()
  e <- tune_error(fit, max_refits = 2)
  expect_s3_class(e, "opal_tune_sigma_r_not_settled")
  expect_match(conditionMessage(e), "after 2 refits")
  expect_identical(nrow(e$path), 2L)
  # The last refit comes with the error, marked as no estimate.
  last <- e$last_fit
  validate_opal_obj(last)
  expect_equal(exp(last$fit$parameters$log_sigma_r[1]), e$path$sigma_r[2])
  expect_identical(tuning(last)$sigma_r, NA_real_)
  expect_match(tuning(last)$note, "last value whose refit succeeded")
  expect_identical(tuning(last)$outcome, "not_settled")
  expect_match(tuning(last)$note, "without an estimate")
  e <- tune_error(fit, limits = c(0.05, 0.3))
  expect_s3_class(e, "opal_tune_sigma_r_upper_limit")
  expect_match(conditionMessage(e), "upper limit of 0.3")
  e <- tune_error(fit, limits = c(0.55, 3))
  expect_s3_class(e, "opal_tune_sigma_r_collapsed")
})

test_that("a refit without valid standard errors is an error that says so", {
  e <- tune_error(tune_base(), newton_steps = 0L, n_passes = 1L,
                  control = list(iter.max = 1L, eval.max = 2L))
  expect_s3_class(e, "opal_tune_sigma_r_failed")
  expect_match(conditionMessage(e), "Refit 1, with `sigma_r` = 0.6: .*not converged")
  expect_null(e$last_fit)
})

test_that("fits that the formula does not apply to are refused under this name", {
  random <- small_opal_object(TRUE)
  expect_error(tune_quiet(opal_tune_sigma_r(tune_quiet(opal_fit(random, check = FALSE)))),
               "^opal_tune_sigma_r", class = "opal_bias_adjust_random")
  inputs <- tune_data()
  inputs$map$rdev_y <- factor(rep(1:15, each = 2))
  expect_error(tune_quiet(opal_tune_sigma_r(tune_fit(inputs))), class = "opal_bias_adjust_shared")
  expect_error(opal_tune_sigma_r(1), class = "opal_bias_adjust_argument")
})

test_that("a collapse after a refit that pointed up says where to start", {
  path <- rbind(.opal_sigma_path_row(log(0.3), -0.2, NA, 0),
                .opal_sigma_path_row(log(0.6), 0.1, NA, 0),
                .opal_sigma_path_row(log(0.05), -0.2, NA, 0))
  text <- .opal_sigma_text_collapsed(path, 1e-3)
  expect_match(text, "the refit at 0.6 asked for a higher value")
  expect_no_match(text, "do not show")
  expect_match(.opal_sigma_text_collapsed(path[-2, ], 1e-3), "do not show")
})

test_that("a deviation that moves on and off its bound does not settle, and is named", {
  inputs <- tune_data(sd = 0.9, seed = 3)
  fit <- tune_fit(inputs)
  bounds <- fit$bounds
  bounds$upper[grep("rdev", names(bounds$upper))] <- 0.5
  e <- tune_error(tune_fit(inputs, bounds = bounds), max_refits = 12, check = FALSE)
  expect_s3_class(e, "opal_tune_sigma_r_not_settled")
  expect_match(conditionMessage(e), "'(init_)?rdev_[ya]\\[[0-9]+\\]'.* bound.*Widen the bounds")
  expect_no_match(conditionMessage(e), "Allow more")
  expect_gt(tail(e$path$b_change, 1), 0.1)

  # The right ones: those at a bound now or in the refit before whose adjustment moves.
  x <- tune_base()
  b <- .opal_sigma_bias_of(x)
  b$bias_adj_y[c(8, 20)] <- b$init_bias_adj_a[2] <- 0
  state <- list(x = x, vectors = b, mt = list(at_bound = list(rdev_y = c(8L, 11L))),
                was_at_bound = list(init_rdev_a = 2L))
  expect_match(.opal_sigma_text_not_settled(state, 1e-3),
               "adjustment of 'rdev_y[8]' and 'init_rdev_a[2]' is", fixed = TRUE)
})

test_that("fewer than two deviations are an error with advice that can help", {
  one <- tune_data()
  one$map$init_rdev_a <- factor(rep(NA, 5))
  one$map$rdev_y <- factor(replace(rep(NA, 30), 12, 1))
  fit <- tune_fit(one)
  refits <- 0
  local_mocked_bindings(.opal_sigma_refit = function(...) refits <<- refits + 1)
  expect_error(opal_tune_sigma_r(fit), "only one.*Estimate more deviations",
               class = "opal_tune_sigma_r_few_deviations")
  expect_identical(refits, 0)
})

test_that("fewer than two deviations off their bounds are an error too", {
  x <- tune_base()
  local_mocked_bindings(
    .opal_bias_compute = function(...) list(b_y = rep(0, 30), se_y = replace(rep(NA, 30), 3, 0.1),
                                            b_a = rep(0, 5), se_a = rep(NA_real_, 5)))
  e <- tune_error(x, check = FALSE)
  expect_s3_class(e, "opal_tune_sigma_r_failed")
  expect_match(conditionMessage(e), "fewer than two.*Widen the bounds")
  expect_no_match(conditionMessage(e), "Try another")
})

test_that("the gradient tolerance of the user is the one a refit has to meet", {
  e <- tune_error(tune_base(), check_args = list(gradient_tolerance = 1e-14))
  expect_s3_class(e, "opal_tune_sigma_r_failed")
  expect_match(conditionMessage(e), "not converged")
  # It also holds for the first standard errors and for that of "ss3".
  used <- NULL
  first <- .opal_sigma_first_state
  local_mocked_bindings(
    .opal_sigma_first_state = function(fit, fn, estimated, tolerance) {
      used <<- c(used, tolerance)
      first(fit, fn, estimated, tolerance)
    },
    .opal_sigma_ss3_se = function(x, counted, sigma_r, tolerance) {
      used <<- c(used, tolerance)
      list(se = 0.1)
    })
  x <- tune_quiet(opal_tune_sigma_r(tune_base(), "ss3", check = FALSE,
                                    check_args = list(gradient_tolerance = 0.02)))
  expect_identical(used, c(0.02, 0.02))
})
