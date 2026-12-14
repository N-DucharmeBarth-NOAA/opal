# The runtime cache keeps a bounded number of runtimes (#270).

cache_ids <- function() sort(ls(opal:::.opal_obj_cache, all.names = TRUE))

small_object_at <- function(log_B0) {
  x <- small_opal_object(FALSE)
  p <- x$parameters
  p$log_B0 <- log_B0
  opal_obj(x$data, p, x$map, bounds = x$bounds)
}

test_that("the cache keeps the most recently used runtimes up to the limit (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 2L)
  a <- opal_build(small_object_at(15))
  b <- opal_build(small_object_at(15.1))
  id <- function(x) opal:::.opal_obj_runtime_id(x)
  expect_identical(cache_ids(), sort(c(id(a), id(b))))
  # Using a runtime makes it the most recent, so the next one drops b.
  runtime_a <- opal_rtmb(a)
  c <- opal_build(small_object_at(15.2))
  expect_identical(cache_ids(), sort(c(id(a), id(c))))
  expect_identical(opal_rtmb(a), runtime_a)
  # A dropped runtime is rebuilt when needed, with the same objective; a was
  # used last, so c is dropped.
  rebuilt <- opal_rtmb(b)
  expect_identical(as.numeric(rebuilt$fn(rebuilt$par)), b$build$objective)
  expect_identical(cache_ids(), sort(c(id(a), id(b))))
})

test_that("a fitted object works after its runtime was dropped (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  fit <- opal_fit(small_opal_object(TRUE), check = FALSE)
  report <- opal_report(fit)
  best <- opal_rtmb(fit)$env$last.par.best
  expect_gt(opal_clear_cache(), 0L)
  expect_length(cache_ids(), 0L)
  # The stored fit is rebuilt and checked against the fit.
  expect_equal(opal_rtmb(fit)$env$last.par.best, best, tolerance = 1e-8)
  expect_equal(opal_report(fit)$spawning_biomass_y, report$spawning_biomass_y,
               tolerance = 1e-8)
})

test_that("a cache size of 0 keeps nothing, and the size is validated (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 0L)
  x <- opal_build(small_object_at(15))
  expect_length(cache_ids(), 0L)
  expect_s3_class(opal_fit(x, check = FALSE), "opal_obj")
  expect_length(cache_ids(), 0L)
  withr::local_options(opal.runtime_cache_size = -1)
  expect_error(opal_build(small_object_at(15.3)), "opal.runtime_cache_size")
  withr::local_options(opal.runtime_cache_size = Inf)
  expect_s3_class(opal_build(small_object_at(15.3)), "opal_obj")
  expect_identical(opal_clear_cache(), 1L)
})
