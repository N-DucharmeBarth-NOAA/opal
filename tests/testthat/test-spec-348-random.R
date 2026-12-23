# Specification tests of #348: random effects, shared and mirrored estimates
# and fixed rows in opal_estimates().

test_that("random effects are rows with their prediction and its standard error", {
  cfg <- spec348_config()
  p <- cfg$parameters
  cfg$parameters$random[p$parameter == "recruitment_deviation"] <- TRUE
  obj <- spec348_obj(cfg)
  fit <- spec348_quiet(opal_fit(obj, newton_steps = 0L))
  sdr <- spec348_quiet(RTMB::sdreport(opal_rtmb(fit)))
  e <- opal_estimates(fit, sdreport = sdr)
  dev <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(nrow(dev), 16L)
  expect_identical(nrow(e), length(fit$fit$opt$par) + 16L)
  expect_true(all(dev$effect == "random"))
  expect_true(all(e$effect[e$parameter != "recruitment_deviation"] == "fixed"))
  expect_equal(dev$estimate, unname(sdr$par.random), tolerance = 1e-6)
  expect_equal(dev$se, sqrt(sdr$diag.cov.random), tolerance = 1e-6)
  expect_true(all(is.na(dev$at_bound)))
  expect_true(all(dev$se_method == "direct"))
  expect_identical(dev$label[c(1, 16)], c("recruitment_deviation[2001, step 1]",
                                          "recruitment_deviation[2004, step 4]"))
  expect_identical(dev$engine_name, paste0("rdev_y[", 1:16, "]"))
  expect_equal(dev$year, rep(2001:2004, each = 4))
  expect_equal(dev$step_in_year, rep(1:4, 4))
  # Engine parameter block order: the block of deviations sits where rdev_y does.
  engine <- names(fit$parameters)
  expected <- c("B0", "catchability", "length_comp_theta", "recruitment_deviation",
                "selectivity")[order(match(c("log_B0", "log_cpue_q", "log_lf_tau", "rdev_y",
                                             "par_sel"), engine))]
  expect_identical(unique(e$parameter), expected)
  e0 <- opal_estimates(fit, sdreport = FALSE)
  expect_identical(e0$label, e$label)
  expect_equal(e0$estimate, e$estimate)
  expect_true(all(is.na(e0$se)))
})

test_that("a shared estimate is one row, its first element, naming the others", {
  cfg <- spec348_config()
  p <- cfg$parameters
  theta <- which(p$parameter == "length_comp_theta")
  l50 <- which(p$parameter == "selectivity" & p$index == 1L & p$estimate &
                 p$quantity == "selectivity_length")[c(1, 3)]
  cfg$parameters$share[theta] <- "theta"
  cfg$parameters$share[l50] <- "l50"
  # One estimate has one start.
  cfg$parameters$init[l50] <- 40
  obj <- spec348_obj(cfg)
  fit <- spec348_attach(obj)
  e <- opal_estimates(fit, sdreport = spec348_sdreport(fit))
  expect_identical(nrow(e), length(fit$fit$opt$par))
  one <- e[e$parameter == "length_comp_theta", ]
  expect_identical(one$label, "Long line A:length_comp_theta")
  expect_identical(one$target, "Long line A")
  expect_identical(one$shared,
                   "PS 'big' \"x\":length_comp_theta; 1:length_comp_theta")
  sel <- e[e$label == "Long line A:l50", ]
  expect_identical(sel$shared, "1:l50")
  expect_false("1:l50" %in% e$label)
  expect_true(all(is.na(e$shared[!e$label %in% c(one$label, sel$label)])))
  expect_identical(anyDuplicated(e$engine_name[e$parameter != "recruitment_deviation"]), 0L)
})

test_that("fleets that mirror one selectivity version are one row per slot, shared NA", {
  cfg <- spec348_quiet(vary(spec348_config(), "selectivity_length", "1",
                            by_mirror("Long line A")))
  obj <- spec348_obj(cfg)
  fit <- spec348_attach(obj)
  e <- opal_estimates(fit, sdreport = FALSE)
  sel <- e[e$parameter == "selectivity", ]
  expect_setequal(sel$label, c("Long line A:l50", "Long line A:l95_minus_l50",
                               "PS 'big' \"x\":l50", "PS 'big' \"x\":l95_minus_l50"))
  expect_true(all(is.na(sel$shared)))
  expect_identical(nrow(e), length(fit$fit$opt$par))
})

test_that("a fixed element has no row", {
  cfg <- spec348_quiet(parameter_values(spec348_config(), "selectivity",
    version = "PS 'big' \"x\"", slot = "l50", estimate = FALSE))
  cfg <- spec348_quiet(parameter_values(cfg, "catchability", version = "2", estimate = FALSE))
  obj <- spec348_obj(cfg)
  fit <- spec348_attach(obj)
  e <- opal_estimates(fit, sdreport = spec348_sdreport(fit))
  expect_false(any(e$label %in% c("PS 'big' \"x\":l50", "2:catchability")))
  expect_true(all(c("CPUE north:catchability", "PS 'big' \"x\":l95_minus_l50") %in% e$label))
  expect_identical(nrow(e), length(fit$fit$opt$par))
  # The remaining rows keep their own values and standard errors.
  l <- e[e$label == "1:l50", ]
  k <- match(l$engine_name, spec348_names(fit$fit$opt$par))
  grid <- fit$data$len_mid
  expect_equal(l$estimate, mean(grid) + unname(fit$fit$opt$par)[k] * stats::sd(grid))
  expect_equal(l$se, k / 100 * stats::sd(grid))
})
