# Part 1 of vignettes/io-yft-new-interface.qmd (#248): the stored fits are still
# the optimum of the article's default configuration, and the numbers the
# article prints from the cache are reproduced. The default preset on
# io_yft_obs sets up with the rebinning message (the check moved here from
# test-opal-setup.R, which built the same model). Skips when the package
# sources (vignettes/) are not available, as in an installed-package run.

test_that("the default preset sets up and builds on io_yft_obs; Part 1's stored fit is its optimum", {
  skip_on_cran()
  cache <- io_yft_article_cache()
  cfg <- io_yft_part1_direct_config()
  start <- cache$part1$dirichlet_multinomial
  setup <- NULL
  expect_message(setup <- suppressWarnings(opal_setup(cfg)), class = "opal_setup_bins_rebinned")
  expect_true(all(c("setup_bins_rebinned", "setup_defaults") %in% setup$messages$id))
  obj <- suppressWarnings(opal_rtmb(opal_obj(setup)))
  # the default starting values give a finite objective
  expect_true(is.finite(obj$fn(obj$par)))
  # the stored optimiser result is the optimum of the same model (same tape)
  expect_equal(obj$fn(start$opt$par), start$objective, tolerance = 1e-8)
  expect_lt(max(abs(obj$gr(start$opt$par))), 1e-3)
  expect_equal(io_yft_terminal_depletion(obj$report(start$opt$par)), start$terminal_depletion,
               tolerance = 1e-8)
})

test_that("Part 1's configuration is the article's own chunks", {
  skip_on_cran()
  skip_if_not(file.exists(io_yft_article_path()), "package sources not available")
  expect_identical(io_yft_part1_config(), io_yft_part1_direct_config())
})

test_that("Part 1's multinomial fit, from the defaults, is the optimum (extended)", {
  skip_on_cran()
  skip_unless_extended()
  skip_if_not(file.exists(io_yft_article_path()), "package sources not available")
  cache <- io_yft_article_cache()
  cfg <- weights(io_yft_part1_config(), "length_composition", distribution = "multinomial")
  start <- cache$part1$multinomial
  obj <- suppressWarnings(opal_rtmb(opal_obj(opal_setup_quiet(init_from(cfg, start$parameters)))))
  expect_equal(obj$fn(obj$par), start$objective, tolerance = 1e-8)
  expect_lt(max(abs(obj$gr(obj$par))), 1e-3)
  expect_equal(io_yft_terminal_depletion(obj$report()), start$terminal_depletion,
               tolerance = 1e-8)
})

test_that("a fresh Part 1 fit from the defaults reproduces the stored one (extended)", {
  skip_on_cran()
  skip_unless_extended()
  skip_if_not(file.exists(io_yft_article_path()), "package sources not available")
  cache <- io_yft_article_cache()
  fit <- suppressWarnings(opal_fit(opal_obj(opal_setup_quiet(io_yft_part1_config())),
                                   newton_steps = 5L))
  expect_true(isTRUE(fit$validation$fit$passes))
  expect_equal(fit$fit$opt$objective, cache$part1$dirichlet_multinomial$objective,
               tolerance = 1e-6)
})
