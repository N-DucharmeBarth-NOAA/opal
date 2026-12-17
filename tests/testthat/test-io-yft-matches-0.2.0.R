# dev/vignettes/io-yft-matches-0.2.0.qmd (#248), the developer article: the configuration built
# with verbs and edits gives fit C2's objective. The article's own chunks run.
# The 0.2.0 reference has the initial F of the three mirrored index fisheries
# (18-20) set to zero: the configuration has one index fleet. The terms that
# are constants or cannot be written are computed from the legacy priors and
# the stored objective. Skips when the package sources are not available.

test_that("the replication gives C2's objective up to the computed legacy terms (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  est <- cache$c2$parameters
  new <- suppressWarnings(opal_rtmb(opal_obj(suppressMessages(suppressWarnings(
    opal_setup(io_yft_part2_config(cache)))))))
  est_ref <- est
  est_ref$log_init_F_f[18:20] <- -Inf
  legacy <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, est_ref, io_yft_map)))
  expect_length(new$par, 310L)
  expect_length(legacy$par, 310L)
  # the likelihood terms are equal, in absolute terms
  rn <- new$report()
  rl <- legacy$report()
  for (term in c("lp_cpue", "lp_lf", "lp_rec", "lp_init_rec", "lp_penalty")) {
    expect_lt(abs(sum(rn[[term]]) - sum(rl[[term]])), 1e-8, label = term)
  }
  # the priors 0.2.0 carries on log_lf_tau, unused under multinomial compositions
  # (a constant), are the only other difference
  tau <- sum(-dnorm(est$log_lf_tau, 0, 2, log = TRUE))
  expect_lt(abs(new$fn(new$par) + tau - legacy$fn(legacy$par)), 1e-8)
  # the reference is the value the generator stored; the stored objective of C2
  # (checked against the stored fit by the generator) is the reference plus the
  # initial F of the mirrored series
  expect_lt(abs(legacy$fn(legacy$par) - cache$c2$objective_reference), 1e-8)
  expect_gt(cache$c2$objective - cache$c2$objective_reference, 0)
  expect_lt(cache$c2$objective - cache$c2$objective_reference, 1e-5)
  # the gradients agree, so a refit stays at the estimates (cached refit)
  expect_lt(max(abs(new$gr(new$par))), 1e-3)
  expect_equal(cache$c2$refit$B0, exp(est$log_B0), tolerance = 1e-6)
  expect_equal(cache$c2$refit$objective, new$fn(new$par), tolerance = 1e-6)
  expect_equal(io_yft_terminal_depletion(rn), cache$c2$refit$terminal_depletion,
               tolerance = 1e-6)
  # the refits pass the fit check (the generator asserts it when storing them)
  expect_true(cache$c2$refit$passes)
  expect_true(cache$c2$refit_unchanged$passes)
  # the number the article prints for the relabelled data
  expect_equal(sum(rn$lp_lf), cache$c2$refit$at_c2_estimates$lp_lf, tolerance = 1e-10)
  expect_equal(new$fn(new$par), cache$c2$refit$at_c2_estimates$objective, tolerance = 1e-10)
})

test_that("the replication on the unchanged data and a fresh refit reproduce the stored numbers (extended)", {
  skip_on_cran()
  skip_unless_extended()
  io_yft_require_article()
  cache <- io_yft_article_cache()
  for (relabel in c(TRUE, FALSE)) {
    stored <- if (relabel) cache$c2$refit else cache$c2$refit_unchanged
    obj <- suppressMessages(suppressWarnings(
      opal_obj(opal_setup(io_yft_part2_config(cache, relabel = relabel)))))
    rtmb <- suppressWarnings(opal_rtmb(obj))
    expect_equal(sum(rtmb$report()$lp_lf), stored$at_c2_estimates$lp_lf, tolerance = 1e-10,
                 info = paste("relabel", relabel))
    expect_equal(rtmb$fn(rtmb$par), stored$at_c2_estimates$objective, tolerance = 1e-10,
                 info = paste("relabel", relabel))
    fit <- suppressWarnings(opal_fit(obj, newton_steps = 5L))
    rep <- opal_report(fit)
    expect_true(isTRUE(fit$validation$fit$passes), info = paste("relabel", relabel))
    expect_equal(fit$fit$opt$objective, stored$objective, tolerance = 1e-6,
                 info = paste("relabel", relabel))
    expect_equal(rep$B0, stored$B0, tolerance = 1e-6, info = paste("relabel", relabel))
    expect_equal(io_yft_terminal_depletion(rep), stored$terminal_depletion, tolerance = 1e-6,
                 info = paste("relabel", relabel))
  }
})
