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

# About 2.5 minutes (three tapes for each of the nine plots), so extended; the
# panel sharing it checks is tested on small models in test-plots-configured.R.
test_that("the article's overlays of the first model, the refined model and C2 draw on one calendar (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  env <- new.env(parent = globalenv())
  env$cache <- cache
  env$fit1 <- opal_attach_fit(opal_obj(opal_setup_quiet(io_yft_part1_config())),
                              cache$part1$dirichlet_multinomial$opt, check = FALSE)
  env$fit_r <- opal_attach_fit(opal_obj(opal_setup_quiet(io_yft_refined_config())),
                               cache$refined$opt, check = FALSE)
  # The article's own chunks: C2 through opal_from_legacy() and the model list (chunk r-cpue, which also draws the CPUE overlay).
  suppressWarnings(suppressMessages(io_yft_eval_chunks("r-cpue", env)))
  expect_equal(opal_report(env$c2)$B0, 4095647, tolerance = 1e-6)
  p_bio <- suppressWarnings(plot_biomass_spawning(env$models, labels = env$labels, colours = env$colours))
  expect_equal(range(p_bio$data$year), c(1952, 2016))
  expect_equal(levels(p_bio$data$Model), env$labels)
  # C2's quarterly indices are drawn as the first model's series, and it says so.
  expect_message(p_cpue <- suppressWarnings(plot_cpue(env$models, labels = env$labels, colours = env$colours)),
                 class = "opal_plot_series_mapped")
  expect_false(anyNA(p_cpue$data$panel))
  expect_equal(nlevels(p_cpue$data$panel), 4L)
  expect_equal(as.numeric(table(p_cpue$data$Model)), rep(176, 3))
  # After scaling, C2's quarter-scaled index and the raw index coincide.
  obs <- ggplot2::ggplot_build(p_cpue)$data[[1]]
  expect_equal(nrow(obs), 176L)
})
