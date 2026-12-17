# The first model of vignettes/io-yft-new-interface.qmd (#248): the default
# preset sets up on io_yft_obs with the rebinning message, and the article's
# stored fits (Dirichlet-multinomial, multinomial) are the optimum of the
# article's configurations. The default tier holds the setup checks (no
# tape); the optimum checks and fresh fits are extended
# (OPAL_EXTENDED_TESTS=true, set by the test-coverage workflow). Needs the
# package sources for the article's chunks, except the first test.

test_that("the default preset sets up on io_yft_obs with the rebinning message", {
  skip_on_cran()
  cfg <- io_yft_part1_direct_config()
  setup <- NULL
  # the other setup messages are muffled outside the expectation
  suppressMessages(expect_message(setup <- suppressWarnings(opal_setup(cfg)),
                                  class = "opal_setup_bins_rebinned"))
  expect_true(all(c("setup_bins_rebinned", "setup_defaults") %in% setup$messages$id))
  expect_equal(sum(setup$config$parameters$estimate), 308L)
})

test_that("the first model's configuration is the article's own chunks", {
  skip_on_cran()
  io_yft_require_article()
  expect_identical(io_yft_part1_config(), io_yft_part1_direct_config())
})

test_that("the stored Dirichlet-multinomial and multinomial fits are optima (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  for (nm in c("dirichlet_multinomial", "multinomial")) {
    cfg <- if (nm == "multinomial") io_yft_part1_multinomial_config() else io_yft_part1_config()
    start <- cache$part1[[nm]]
    obj <- suppressWarnings(opal_rtmb(opal_obj(opal_setup_quiet(cfg))))
    expect_true(is.finite(obj$fn(obj$par)), info = nm)
    expect_equal(obj$fn(start$opt$par), start$objective, tolerance = 1e-8, info = nm)
    expect_lt(max(abs(obj$gr(start$opt$par))), 1e-3, label = nm)
    expect_equal(io_yft_terminal_depletion(obj$report(start$opt$par)), start$terminal_depletion,
                 tolerance = 1e-8, info = nm)
  }
})

test_that("fresh fits from the defaults reproduce the stored ones (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  for (nm in c("dirichlet_multinomial", "multinomial")) {
    cfg <- if (nm == "multinomial") io_yft_part1_multinomial_config() else io_yft_part1_config()
    fit <- suppressWarnings(opal_fit(opal_obj(opal_setup_quiet(cfg)), newton_steps = 5L))
    expect_true(isTRUE(fit$validation$fit$passes), info = nm)
    expect_equal(fit$fit$opt$objective, cache$part1[[nm]]$objective, tolerance = 1e-6, info = nm)
    expect_equal(io_yft_terminal_depletion(opal_report(fit)),
                 cache$part1[[nm]]$terminal_depletion, tolerance = 1e-6, info = nm)
  }
})
