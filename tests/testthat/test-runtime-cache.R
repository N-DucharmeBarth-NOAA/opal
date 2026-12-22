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

test_that("an invalid cache size errors before the optimisation (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  b <- opal_build(small_object_at(15))
  passes <- 0L
  real <- opal:::.opal_optimise_passes
  local_mocked_bindings(.opal_optimise_passes = function(...) {
    passes <<- passes + 1L
    real(...)
  }, .package = "opal")
  withr::local_options(opal.runtime_cache_size = "8")
  expect_error(opal_fit(b, check = FALSE), "opal.runtime_cache_size")
  expect_identical(passes, 0L)
})

test_that("evicted runtimes add no start checks (#270, #279)", {
  count <- function(expr) {
    real <- opal:::.opal_runtime_start_check
    n <- 0L
    local_mocked_bindings(.opal_runtime_start_check = function(object, ...) {
      n <<- n + 1L
      real(object, ...)
    }, .package = "opal")
    force(expr)
    n
  }
  for (limit in c(0, 1, 4)) {
    opal_clear_cache()
    withr::local_options(opal.runtime_cache_size = limit)
    x <- small_opal_object(TRUE)
    # A first fit checks the start once.
    expect_identical(count(fit <- opal_fit(x, check = FALSE)), 1L, label = limit)
    built <- opal_build(x)
    # Other objects push its runtime out of the cache (at limits 0 and 1).
    for (b0 in c(15.1, 15.2)) opal_build(small_object_at(b0))
    # A refit of the built object and its runtime check nothing again.
    expect_identical(count(refit <- opal_fit(built, check = FALSE)), 0L, label = limit)
    expect_identical(refit$fit$opt$objective, fit$fit$opt$objective)
    expect_identical(count(opal_rtmb(built)), 0L, label = limit)
  }
  # opal_clear_cache() forgets the checks: the next build checks again.
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  expect_identical(count(opal_build(built)), 1L)
})

test_that("a lowered limit applies at the next cache access (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 3L)
  a <- opal_build(small_object_at(15))
  b <- opal_build(small_object_at(15.1))
  c <- opal_build(small_object_at(15.2))
  expect_length(cache_ids(), 3L)
  withr::local_options(opal.runtime_cache_size = 1L)
  opal_rtmb(a)
  expect_identical(cache_ids(), opal:::.opal_obj_runtime_id(a))
})

test_that("both caches share one order (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 3L)
  obj <- opal:::.opal_obj_cache
  fit <- opal:::.opal_fit_runtime_cache
  opal:::.opal_cache_put(obj, "a", 1)
  opal:::.opal_cache_put(fit, "a", 2)
  opal:::.opal_cache_put(obj, "b", 3)
  expect_identical(opal:::.opal_cache_get(obj, "a"), 1)
  opal:::.opal_cache_put(fit, "c", 4)
  # fit:a was the least recently used.
  expect_identical(sort(ls(obj)), c("a", "b"))
  expect_identical(ls(fit), "c")
  expect_identical(opal:::.opal_cache_state$order, c("obj:b", "obj:a", "fit:c"))
  expect_identical(opal_clear_cache(), 3L)
})

test_that("a fit takes one cache slot (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  built <- opal_build(small_object_at(15))
  fit <- opal_fit(built, check = FALSE)
  # The built object's runtime and the fit's; none under a legacy fit id.
  expect_identical(cache_ids(), sort(c(opal:::.opal_obj_runtime_id(built),
                                       opal:::.opal_obj_runtime_id(fit))))
  expect_length(ls(opal:::.opal_fit_runtime_cache, all.names = TRUE), 0L)
  expect_identical(opal:::.opal_cache_state$order,
                   paste0("obj:", c(opal:::.opal_obj_runtime_id(built),
                                    opal:::.opal_obj_runtime_id(fit))))
  expect_identical(opal_clear_cache(), 2L)
})

test_that("opal_build() of a fit verified in this session does not rebuild it (#270)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 1L)
  fit <- opal_fit(small_opal_object(TRUE), check = FALSE)
  opal_build(small_object_at(15.1))  # pushes the fit's runtime out
  expect_false(opal:::.opal_obj_runtime_id(fit) %in% cache_ids())
  real <- opal:::.opal_obj_make_runtime
  n <- 0L
  local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    n <<- n + 1L
    real(...)
  }, .package = "opal")
  expect_identical(opal_build(fit), fit)
  expect_identical(n, 0L)
  # A runtime that is needed is still rebuilt and checked against the fit.
  best <- opal_rtmb(fit)$env$last.par.best
  expect_identical(n, 1L)
  expect_identical(best, fit$fit$last_par_best)
  # A read with rebuild = TRUE ensures the runtime even for such a fit.
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(fit, file)
  opal_build(small_object_at(15.2))  # pushes it out again
  n <- 0L
  opal_read(file, rebuild = TRUE)
  expect_identical(n, 1L)
})

# Counts runtime builds in `expr`.
count_runtime_builds <- function(expr) {
  real <- opal:::.opal_obj_make_runtime
  n <- 0L
  local_mocked_bindings(.opal_obj_make_runtime = function(...) {
    n <<- n + 1L
    real(...)
  }, .package = "opal")
  force(expr)
  n
}

test_that("a converted legacy fit is not rebuilt by opal_build() (#270, PR 290)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 1L)
  converted <- opal_from_fit(make_opal_fit_fixture(mcmc = FALSE))
  opal_build(small_object_at(15.1))  # pushes its runtime out
  expect_identical(count_runtime_builds(opal_build(converted)), 0L)
})

test_that("opal_read(rebuild = TRUE) builds a runtime once at a cache size of 0 (#270, PR 290)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(opal_build(small_object_at(15.2)), file)
  opal_clear_cache()
  withr::local_options(opal.runtime_cache_size = 0L)
  expect_identical(count_runtime_builds(opal_read(file, rebuild = TRUE)), 1L)
  # An unresolved object is built once too.
  opal_save(small_object_at(15.3), file, overwrite = TRUE)
  expect_identical(count_runtime_builds(read <- opal_read(file, rebuild = TRUE)), 1L)
  expect_false(is.null(read$build))
})

test_that("reattaching a cached fit at the limit evicts nothing (#270, PR 290)", {
  opal_clear_cache()
  on.exit(opal_clear_cache(), add = TRUE)
  withr::local_options(opal.runtime_cache_size = 4L)
  fit <- opal_fit(opal_build(small_object_at(15.3)), check = FALSE)
  opal_build(small_object_at(15.4))
  opal_build(small_object_at(15.5))
  before <- opal:::.opal_cache_state$order
  expect_length(before, 4L)
  reattached <- opal_attach_fit(fit, fit$fit$opt, check = FALSE)
  after <- opal:::.opal_cache_state$order
  expect_length(after, 4L)
  expect_setequal(after, before)
  expect_length(ls(opal:::.opal_fit_runtime_cache, all.names = TRUE), 0L)
})
