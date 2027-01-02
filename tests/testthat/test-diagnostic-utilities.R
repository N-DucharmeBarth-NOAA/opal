test_that("correlation diagnostics recover known positive and negative pairs", {
  covariance <- matrix(c(1, 0.95, 0.95, 1), 2)
  precision <- solve(covariance)
  p <- list(theta = c(0, 0), rdev_y = 0)
  obj <- RTMB::MakeADFun(function(p) {
    sum(p$theta * (precision %*% p$theta)) / 2 + p$rdev_y^2 / 2
  }, p, silent = TRUE)
  obj$fn(obj$par)
  pairs <- get_cor_pairs(obj, digits = NULL)
  expect_equal(pairs$par1, "theta1")
  expect_equal(pairs$par2, "theta2")
  expect_equal(pairs$correlation, 0.95, tolerance = 1e-8)
  expect_equal(get_cor_pairs(obj, include = "all"), pairs)
  expect_match(get_cor_pairs(obj, threshold = 0.99), "No pairs")
  numerical <- obj
  numerical["he"] <- list(NULL)
  expect_equal(get_cor_pairs(numerical)$correlation, 0.95)
  negative <- diag(3)
  negative[1:2, 1:2] <- solve(matrix(c(1, -0.96, -0.96, 1), 2))
  expect_equal(get_cor_pairs(obj, h = negative)$correlation, -0.96)
  expect_error(get_cor_pairs(obj, h = matrix(0, 3, 3)), "Hessian is singular")
})

test_that("natural mortality plot uses the model's age-specific report", {
  x <- opal_build(small_opal_object())
  object <- opal_rtmb(x)
  plot <- plot_natural_mortality(x$data, object)
  layer <- ggplot2::ggplot_build(plot)$data[[1]]
  expect_equal(layer$x, x$data$min_age:x$data$max_age)
  expect_equal(layer$y, object$report()$M_a)
  expect_true(all(layer$linetype == "dashed"))
  expect_equal(plot$labels$y, "Natural mortality")
})
