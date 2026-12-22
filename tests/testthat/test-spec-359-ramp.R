# Spec tests for #359: methot_taylor_ramp().

test_that("the ramp is a least-squares five-parameter ramp in model steps", {
  fit <- spec359_base_fit()
  set.seed(1)
  seed <- .Random.seed
  out <- methot_taylor_ramp(fit)
  expect_identical(.Random.seed, seed)
  years <- out$ramp$bias_years
  top <- out$ramp$max_bias_adj
  expect_length(years, 4L)
  expect_false(is.unsorted(years))
  expect_true(top >= 0 && top <= 1)
  steps <- seq_along(out$b_y)
  ramp <- function(years, top) get_bias_adj_vector(steps, TRUE, years, top)
  rmse <- function(r) sqrt(mean((r - out$b_y)^2))
  expect_equal(unname(out$ramp_y), ramp(years, top), tolerance = 1e-8)
  expect_equal(unname(out$rmse), rmse(out$ramp_y), tolerance = 1e-8)
  # No small change of one of the five numbers fits better.
  for (i in 1:4) {
    for (step in c(-0.5, 0.5)) {
      y <- years
      y[i] <- y[i] + step
      if (!is.unsorted(y)) expect_gte(rmse(ramp(y, top)), out$rmse - 1e-4)
    }
  }
  for (step in c(-0.01, 0.01)) {
    expect_gte(rmse(ramp(years, min(1, max(0, top + step)))), out$rmse - 1e-4)
  }
  # Nor do the model's own breakpoints (calendar years, step 1 = 1949).
  expect_lte(out$rmse, rmse(ramp(c(1931, 1974, 2021.88, 2022.43) - 1948, 0.869)) + 1e-6)
  again <- methot_taylor_ramp(fit)
  expect_identical(again$ramp, out$ramp)
})

test_that("an estimated sigma_R is used as fitted", {
  map <- opaka_inputs()$map
  map$log_sigma_r <- NULL
  fit <- spec359_polished(spec359_opaka_x(map = map))
  out <- methot_taylor_ramp(fit)
  ref <- spec359_independent(fit)
  expect_equal(unname(out$sigma_r), unname(exp(fit$fit$opt$par[["log_sigma_r"]])))
  expect_false(isTRUE(all.equal(unname(out$sigma_r), 0.52, tolerance = 0.01)))
  expect_equal(unname(out$b_y), unname(ref$b_y), tolerance = 1e-6)
})

test_that("fixed deviations get b = 0 at 0, keep their b elsewhere, and have no SE", {
  map <- opaka_inputs()$map
  y <- as.integer(map$rdev_y)
  y[c(3L, 20L)] <- NA
  map$rdev_y <- factor(y)
  a <- as.integer(map$init_rdev_a)
  a[5L] <- NA
  map$init_rdev_a <- factor(a)
  # Step 3 is fixed at 0, step 20 at its (nonzero) start.
  p <- opaka_inputs()$parameters
  p$rdev_y[3L] <- 0
  supplied <- opaka_inputs()$data$bias_adj_y[20L]
  expect_true(p$rdev_y[20L] != 0 && supplied > 0 && p$init_rdev_a[5L] == 0)
  out <- methot_taylor_ramp(spec359_polished(spec359_opaka_x(parameters = p, map = map)))
  expect_length(out$b_y, 75L)
  expect_equal(unname(out$b_y[c(3L, 20L)]), c(0, supplied))
  expect_true(all(is.na(out$se_y[c(3L, 20L)])))
  expect_equal(unname(out$ramp_y[c(3L, 20L)]), c(0, supplied))
  expect_false(anyNA(out$se_y[-c(3L, 20L)]))
  expect_equal(unname(out$b_a[5L]), 0)
  expect_true(is.na(out$se_a[5L]))
  keep <- -c(3L, 20L)
  expect_equal(unname(out$rmse), sqrt(mean((out$ramp_y[keep] - out$b_y[keep])^2)),
               tolerance = 1e-8)
})

test_that("steps sharing a map level get the SE of the shared parameter", {
  map <- opaka_inputs()$map
  y <- as.integer(map$rdev_y)
  y[11L] <- y[10L]
  map$rdev_y <- factor(y)
  out <- methot_taylor_ramp(spec359_polished(spec359_opaka_x(map = map)))
  expect_length(out$b_y, 75L)
  expect_equal(unname(out$se_y[11L]), unname(out$se_y[10L]))
  expect_equal(unname(out$b_y[11L]), unname(out$b_y[10L]))
})

test_that("b_a and se_a are NULL without initial deviations", {
  p <- opaka_inputs()$parameters
  map <- opaka_inputs()$map
  p$init_rdev_a <- NULL
  map$init_rdev_a <- NULL
  fit <- spec359_polished(spec359_opaka_x(parameters = p, map = map))
  out <- methot_taylor_ramp(fit)
  expect_null(out$b_a)
  expect_null(out$se_a)
  expect_length(out$b_y, 75L)
})

test_that("a parameter held at a bound is left out of the Hessian", {
  par <- spec359_base_fit()$fit$opt$par
  i <- which(names(par) == "log_B0")
  fit <- spec359_bounded_fit(i, par[[i]] - 0.05, function(p) {
    p$log_B0 <- par[[i]] - 0.051
    p
  })
  expect_identical(fit$validation$fit$metrics$status, "converged at bounds")
  out <- methot_taylor_ramp(fit)
  ref <- spec359_independent(fit, drop = i)
  full <- spec359_independent(fit)
  expect_gt(max(abs(ref$se_y - full$se_y)), 1e-4)
  expect_equal(unname(out$se_y), unname(ref$se_y), tolerance = 1e-6)
  expect_equal(unname(out$b_y), unname(ref$b_y), tolerance = 1e-6)
})

test_that("a deviation at a bound is listed in at_bound and treated as fixed", {
  base <- methot_taylor_ramp(spec359_base_fit())
  expect_null(base$note)
  none <- base$at_bound
  expect_identical(none$rdev_y, integer(0))
  expect_identical(none$init_rdev_a, integer(0))
  held <- spec359_deviation_bound_fit()
  j <- held$j
  k <- held$k
  expect_identical(held$fit$validation$fit$metrics$status, "converged at bounds")
  expect_setequal(held$fit$validation$fit$metrics$at_bounds$parameter,
                  c(sprintf("rdev_y[%d]", j), sprintf("init_rdev_a[%d]", k)))
  out <- methot_taylor_ramp(held$fit)
  ref <- spec359_independent(held$fit, drop = held$positions)
  expect_type(out$note, "character")
  expect_equal(as.integer(out$at_bound$rdev_y), j)
  expect_equal(as.integer(out$at_bound$init_rdev_a), k)
  expect_true(is.na(out$se_y[j]))
  expect_true(is.na(out$se_a[k]))
  expect_equal(unname(out$b_y[j]), 0)
  expect_equal(unname(out$b_a[k]), 0)
  expect_equal(unname(out$ramp_y[j]), 0)
  expect_equal(unname(out$se_y[-j]), unname(ref$se_y[-j]), tolerance = 1e-6)
  expect_equal(unname(out$se_a[-k]), unname(ref$se_a[-k]), tolerance = 1e-6)
  expect_equal(unname(out$rmse), sqrt(mean((out$ramp_y[-j] - out$b_y[-j])^2)), tolerance = 1e-8)
})
