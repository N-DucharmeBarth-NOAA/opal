# What the answer of opal_tune_sigma_r() (#377) depends on: a prior on sigma_r, and not the
# start.

test_that("the answer does not depend on the start", {
  for (method in c("update", "ss3")) {
    answer <- tuning(tune_result(method))$sigma_r
    start <- c(update = 0.15, ss3 = 1.5)[[method]]
    again <- tune_quiet(opal_tune_sigma_r(tune_base(), method, start = start, check = FALSE))
    expect_equal(tuning(again)$path$sigma_r[1], start)
    expect_equal(log(tuning(again)$sigma_r), log(answer), tolerance = 3e-3)
  }
})

test_that("a prior on sigma_r counts for \"ss3\" only, and \"update\" says so", {
  inputs <- tune_data()
  inputs$data$priors <- c(inputs$data$priors, list(list(
    type = "normal", par1 = log(0.9), par2 = 0.05,
    index = match("log_sigma_r", names(inputs$parameters)))))
  fit <- tune_fit(inputs)
  said <- tune_messages(x <- opal_tune_sigma_r(fit, check = FALSE))
  expect_match(said[["opal_tune_sigma_r_prior"]], "\"update\"")
  expect_equal(tuning(x)$sigma_r, tuning(tune_result("update"))$sigma_r, tolerance = 3e-3)
  said <- tune_messages(x <- opal_tune_sigma_r(fit, "ss3", check = FALSE))
  expect_false("opal_tune_sigma_r_prior" %in% names(said))
  # Close to the narrow prior, and the minimum of the hand-made objective with it.
  expect_gt(tuning(x)$sigma_r, 0.8)
  ss3 <- tune_ss3_objective(x)
  k <- which(names(ss3$par) == "log_sigma_r")
  away <- ss3$gr(replace(ss3$par, k, ss3$par[[k]] + 0.01))[k]
  expect_lt(abs(ss3$gr(ss3$par)[k] / away), 0.1)
  expect_message(.opal_inform_sigma_r_prior(fit, "f"), class = "opal_tune_sigma_r_prior")
  expect_silent(.opal_inform_sigma_r_prior(tune_base(), "f"))
})
