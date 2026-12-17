# The refined model of vignettes/io-yft-new-interface.qmd (#248): the article's
# own r-* chunks build it, and the stored fit is its optimum (default tier:
# one tape). A fresh fit from the defaults is extended.

test_that("the refined model sets up, has C2's 310 free parameters, and the stored fit is its optimum", {
  skip_on_cran()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  start <- cache$refined
  setup <- opal_setup_quiet(io_yft_refined_config())
  obj <- suppressWarnings(opal_rtmb(opal_obj(setup)))
  expect_length(obj$par, 310L)
  expect_true(is.finite(obj$fn(obj$par)))
  expect_equal(obj$fn(start$opt$par), start$objective, tolerance = 1e-8)
  expect_lt(max(abs(obj$gr(start$opt$par))), 1e-3)
  expect_equal(io_yft_terminal_depletion(obj$report(start$opt$par)), start$terminal_depletion,
               tolerance = 1e-8)
  expect_true(isTRUE(cache$c2$refit$passes))
})

test_that("a fresh refined fit from the defaults reproduces the stored one (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  fit <- suppressWarnings(opal_fit(opal_obj(opal_setup_quiet(io_yft_refined_config())),
                                   newton_steps = 5L))
  expect_true(isTRUE(fit$validation$fit$passes))
  expect_equal(fit$fit$opt$objective, cache$refined$objective, tolerance = 1e-6)
  expect_equal(io_yft_terminal_depletion(opal_report(fit)), cache$refined$terminal_depletion,
               tolerance = 1e-6)
})
