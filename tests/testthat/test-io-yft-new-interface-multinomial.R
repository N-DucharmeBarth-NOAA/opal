# Part 1's multinomial fit of vignettes/io-yft-new-interface.qmd (#248): the
# article's `switch-multinomial` chunk gives the configuration whose stored fit
# the article prints. Needs the package sources (the article's chunks).

test_that("Part 1's stored multinomial fit is the optimum of the article's switched model", {
  skip_on_cran()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  start <- cache$part1$multinomial
  cfg <- io_yft_part1_multinomial_config()
  expect_identical(unique(cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"]),
                   "multinomial")
  expect_equal(sum(cfg$parameters$quantity == "composition_dispersion"), 0)
  obj <- suppressWarnings(opal_rtmb(opal_obj(opal_setup_quiet(cfg))))
  expect_true(is.finite(obj$fn(obj$par)))
  expect_equal(obj$fn(start$opt$par), start$objective, tolerance = 1e-8)
  expect_lt(max(abs(obj$gr(start$opt$par))), 1e-3)
  expect_equal(io_yft_terminal_depletion(obj$report(start$opt$par)), start$terminal_depletion,
               tolerance = 1e-8)
})

test_that("a fresh multinomial fit from the defaults reproduces the stored one (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  fit <- suppressWarnings(opal_fit(opal_obj(opal_setup_quiet(io_yft_part1_multinomial_config())),
                                   newton_steps = 5L))
  expect_true(isTRUE(fit$validation$fit$passes))
  expect_equal(fit$fit$opt$objective, cache$part1$multinomial$objective, tolerance = 1e-6)
  expect_equal(io_yft_terminal_depletion(opal_report(fit)),
               cache$part1$multinomial$terminal_depletion, tolerance = 1e-6)
})
