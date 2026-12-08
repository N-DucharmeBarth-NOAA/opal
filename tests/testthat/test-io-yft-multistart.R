# The IO yellowfin files written by data-raw/generate-io-yft-fits.R must
# agree with each other: the stored AGE-SF fit and the bridge table are the
# minima the multi-start selected (#191). Reads the files only; nothing is
# rebuilt or refitted.

test_that("stored IO yellowfin fits are the multi-start's selected minima", {
  extdata <- function(file) system.file("extdata", file, package = "opal")
  ms <- readRDS(extdata("io_yft_multistart.rds"))
  bridge <- readRDS(extdata("io_yft_bridge.rds"))
  stored <- readRDS(extdata("io_yft_age_sf_fit.rds"))$object

  models <- c("LEN", "AGE", "AGE-SF", "AGE-SF-NP")
  expect_identical(names(ms$models), models)
  expect_identical(bridge$model, models)
  for (nm in models) {
    m <- ms$models[[nm]]
    expect_true(all(c("start", "objective", "convergence", "max_gradient",
                      "positive_hessian", "check_passed", "minimum", "B0",
                      "terminal_depletion") %in% names(m$table)), info = nm)
    expect_identical(m$minima$minimum, seq_len(nrow(m$minima)), info = nm)
    # AGE-SF-NP keeps every start's fit; the others one fit per minimum
    expect_identical(names(m$optima),
                     if (nm == "AGE-SF-NP") m$table$start[is.na(m$table$error)] else
                       paste0("minimum_", m$minima$minimum), info = nm)
    expect_false(is.na(m$machine$cpu), info = nm)
    selected <- m$table[m$table$start == m$settings$selected, ]
    if (nm == "AGE-SF-NP") {
      # Refitted from its lowest-objective free fit, whatever its convergence
      expect_identical(ms$np_free, m$table$start[which.min(m$table$objective)])
      next
    }
    expect_equal(nrow(selected), 1L, info = nm)
    expect_equal(bridge$B0[bridge$model == nm], selected$B0, tolerance = 1e-8, info = nm)
    expect_equal(bridge$terminal_depletion[bridge$model == nm],
                 selected$terminal_depletion, tolerance = 1e-8, info = nm)
    expect_true(selected$check_passed, info = nm)
  }

  # The stored AGE-SF fit is the lowest minimum found
  age_sf <- ms$models$`AGE-SF`
  expect_lt(abs(stored$fit$opt$objective - min(age_sf$minima$objective)), 1e-6)
  best <- age_sf$optima[[1]]
  expect_identical(names(best$par), names(stored$fit$opt$par))
  expect_lt(max(abs(best$par - stored$fit$opt$par)), 1e-5)

  # The comparison arm (each model once, only AGE-SF multi-started)
  expect_identical(names(ms$arm_b$models), models)
  expect_identical(ms$arm_b$bridge$model, models)
  expect_named(ms$hours, c("multistart", "arm_b"))
})

test_that("the article cache reports the saved IO yellowfin optima", {
  extdata <- function(file) system.file("extdata", file, package = "opal")
  ms <- readRDS(extdata("io_yft_multistart.rds"))
  cache <- readRDS(extdata("io_yft_vignette_cache.rds"))$multistart

  for (nm in names(ms$models)) {
    expect_identical(cache$tables[[nm]]$table, ms$models[[nm]]$table, info = nm)
    expect_identical(cache$tables[[nm]]$minima, ms$models[[nm]]$minima, info = nm)
  }
  expect_identical(cache$np_free, ms$np_free)
  expect_identical(cache$arm_b$bridge, ms$arm_b$bridge)
  # Every minimum of LEN, AGE and AGE-SF, and AGE-SF-NP's refitted free fit
  for (nm in c("LEN", "AGE", "AGE-SF")) {
    for (k in ms$models[[nm]]$minima$minimum) {
      o <- cache$optima[[paste(nm, "minimum", k)]]
      expect_false(is.null(o), info = paste(nm, k))
      expect_equal(o$objective, ms$models[[nm]]$optima[[paste0("minimum_", k)]]$objective)
      # The report at the optimum: B0 as in the multi-start table
      expect_equal(o$B0, ms$models[[nm]]$minima$B0[k], tolerance = 1e-8)
      # Weighted components as in the table (initial recruitment included)
      # and adding up to the objective
      expect_equal(o$nll_w[["recruitment"]], ms$models[[nm]]$minima$nll_recruitment[k],
                   tolerance = 1e-8)
      expect_equal(sum(o$nll_w), o$objective, tolerance = 1e-10)
    }
  }
  np <- cache$optima[[paste("AGE-SF-NP", ms$np_free)]]
  expect_equal(np$objective, ms$models$`AGE-SF-NP`$optima[[ms$np_free]]$objective)
})
