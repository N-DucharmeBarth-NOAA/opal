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
