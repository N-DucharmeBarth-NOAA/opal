# opal_jitter() and opal_multistart() (design section 4).

value <- c(1.3, 1.1, 0.9, 0.8, 1)
sd <- c(0.1, 0.2, 0.2, 0.1, 0.4)

test_that("starts are in the order of the vector, inside their own bounds", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  set <- function(cfg, p, ...) s301_quiet(parameter_values(cfg, p, ...))
  cfg <- set(cfg, "B0", lower = 650, upper = 670)
  cfg <- set(cfg, "catchability", lower = 0.95, upper = 1.02)
  cfg <- set(cfg, "recruitment_deviation", index = 1:5, lower = -(1:5) / 100, upper = (1:5) / 200)
  x <- s301_object(cfg)
  starts <- opal_jitter(x, n = 30L, scale = 1, seed = 5)
  expect_length(starts, 31L)
  par <- starts$start
  expect_equal(par[["log_B0"]], log(660), tolerance = 1e-12)
  all <- do.call(rbind, starts[-1])
  deviations <- all[, names(par) == "rdev_est"]
  # With a jitter of 1 nearly every draw is beyond the bounds, so both ends are met exactly.
  expect_equal(unname(apply(deviations, 2, min)), -(1:5) / 100, tolerance = 1e-12)
  expect_equal(unname(apply(deviations, 2, max)), (1:5) / 200, tolerance = 1e-12)
  expect_equal(range(all[, names(par) == "log_B0"]), log(c(650, 670)), tolerance = 1e-12)
  expect_equal(range(all[, names(par) == "log_cpue_q"]), log(c(0.95, 1.02)), tolerance = 1e-12)
})

test_that("fits from several starts end in the one optimum", {
  x <- s301_object(s301_config())
  starts <- opal_jitter(x, n = 2L, scale = 1, seed = 3)
  result <- s301_quiet(opal_multistart(x, starts, newton_steps = 5L))
  by_hand <- s301_q_by_hand(s301_walk()$V, value, sd)
  expect_within(result$table$objective, rep(by_hand$index, 3), tolerance = 1e-8)
  expect_equal(nrow(result$minima), 1L)
  expect_within(s301_par(result$fit, "log_cpue_q"), by_hand$log_q, tolerance = 1e-7)
  # The start is an argument of the fit and not part of the model.
  expect_identical(s301_target(result$fit), s301_target(x))
})
