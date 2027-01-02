# Specification tests of #348: labels with several fleets, seasons and
# versions, and after opal_update(), opal_save()/opal_read(), opal_from_fit()
# and init_from().

n348 <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      cfg <- spec348_quiet(vary(spec348_config(), "catchability", "CPUE north",
                                by_blocks(2003)))
      obj <- spec348_obj(cfg)
      fit <- spec348_attach(obj)
      cached <<- list(cfg = cfg, obj = obj, fit = fit,
                      est = opal_estimates(fit, sdreport = FALSE))
    }
    cached
  }
})

test_that("versions of one index have their own catchability labels", {
  e <- n348()$est
  q <- e[e$parameter == "catchability", ]
  expect_identical(q$version, c("CPUE north_2001", "CPUE north_2003", "2"))
  expect_identical(q$label, paste0(q$version, ":catchability"))
  expect_identical(anyDuplicated(e$label), 0L)
})

test_that("digit-only, spaced and quoted names give unique labels", {
  data <- spec348_data(fleets = c("1", "2", "1 2"), indices = c("1", "2"))
  obj <- spec348_obj(spec348_config(data))
  fit <- spec348_attach(obj)
  e <- opal_estimates(fit, sdreport = FALSE)
  expect_identical(anyDuplicated(e$label), 0L)
  expect_setequal(e$label[e$parameter == "catchability"], c("1:catchability", "2:catchability"))
  expect_setequal(e$label[e$parameter == "length_comp_theta"],
                  paste0(c("1", "2", "1 2"), ":length_comp_theta"))
  expect_identical(e$version[e$label == "2:l50"], "2")
})

test_that("an annual model labels deviations by year alone", {
  data <- opal_data(
    catch = data.frame(fleet = "ll", year = 2001:2010, value = 100, units = "t"),
    indices = data.frame(index = "cpue", fleet = "ll", year = 2001:2010,
                         value = 1, sd_log = 0.2))
  bio <- biology(natural_mortality = 0.4, growth = c(Linf = 100, k = 0.4, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 55, length_95 = 75),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  cfg <- spec348_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                                   length_bins = c(start = 20, width = 10, count = 8)))
  fit <- spec348_attach(spec348_obj(cfg))
  e <- opal_estimates(fit, sdreport = FALSE)
  dev <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(dev$label, sprintf("recruitment_deviation[%d]", 2001:2010))
  expect_equal(dev$year, 2001:2010)
  expect_equal(dev$step_in_year, rep(1, 10))
})

test_that("labels hold after opal_update() and a new fit", {
  z <- n348()
  lower <- z$obj$bounds$lower
  lower[["log_B0"]] <- 1
  obj <- spec348_quiet(opal_update(z$fit, bounds = list(lower = lower, upper = z$obj$bounds$upper)))
  fit <- spec348_attach(spec348_quiet(opal_build(obj)))
  expect_identical(opal_estimates(fit, sdreport = FALSE)$label, z$est$label)
})

test_that("opal_update(map =) that fixes an element drops its row only", {
  z <- n348()
  map <- z$obj$map
  map$log_B0 <- factor(NA)
  obj <- spec348_quiet(opal_build(spec348_quiet(opal_update(z$obj, map = map,
                                                            bounds = NULL))))
  e <- opal_estimates(spec348_attach(obj), sdreport = FALSE)
  expect_identical(e$label, z$est$label[z$est$label != "B0"])
})

test_that("a saved and read fit gives the same table", {
  z <- n348()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  spec348_quiet(opal_save(z$fit, file))
  back <- spec348_quiet(opal_read(file))
  expect_identical(opal_estimates(back, sdreport = FALSE), z$est)
  expect_identical(opal_estimates(spec348_quiet(opal_from_fit(back)), sdreport = FALSE), z$est)
})

test_that("an old opal_fit converted by opal_from_fit() keeps the engine names", {
  old <- make_opal_fit_fixture(mcmc = FALSE)
  x <- spec348_quiet(opal_from_fit(old))
  e <- opal_estimates(x, sdreport = FALSE)
  expect_identical(names(e)[1:20], spec348_columns)
  expect_identical(e$label, spec348_names(x$fit$opt$par))
  expect_identical(e$engine_name, e$label)
  expect_equal(e$estimate, unname(x$fit$opt$par))
  expect_true(all(is.na(e$unit)))
})

test_that("init_from() writes the estimates that opal_estimates() reports", {
  z <- n348()
  names <- spec348_names(z$fit$fit$opt$par)
  fit <- spec348_attach(z$obj, stats::setNames(rep_len(c(0.05, -0.04), length(names)), names))
  e <- opal_estimates(fit, sdreport = FALSE)
  cfg <- spec348_quiet(init_from(z$cfg, fit))
  init <- cfg$parameters$init[match(spec348_key(e), spec348_key(cfg$parameters))]
  expect_equal(init, e$estimate, tolerance = 1e-9)
  again <- opal_estimates(spec348_attach(spec348_obj(cfg)), sdreport = FALSE)
  expect_identical(again$label, e$label)
  expect_equal(again$estimate, e$estimate, tolerance = 1e-9)
})

test_that("seasonal versions of one index have their own catchability labels", {
  cfg <- spec348_quiet(vary(spec348_config(), "catchability", "CPUE north", by_seasons()))
  fit <- spec348_attach(spec348_obj(cfg))
  e <- opal_estimates(fit, sdreport = spec348_sdreport(fit))
  q <- e[e$parameter == "catchability", ]
  expect_identical(q$label, paste0(c(paste0("CPUE north_s", 1:4), "2"), ":catchability"))
  expect_equal(q$estimate, unname(exp(fit$fit$opt$par[names(fit$fit$opt$par) == "log_cpue_q"])))
  expect_identical(anyDuplicated(e$label), 0L)
})
