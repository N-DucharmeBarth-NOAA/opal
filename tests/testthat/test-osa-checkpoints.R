# Checkpoints of the exact residuals (#312): R/opal-osa-checkpoints.R.

# A model with random recruitment, an index and length samples, whose bins need their shapes
# beforehand (Dirichlet-multinomial). Parts of no length: every bin and value has a call of its own.
cp_fit <- function(distribution = "dirichlet_multinomial", b0 = NULL) {
  cfg <- s301_random(engine_config())
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- distribution
  if (!is.null(b0)) cfg$parameters$init[cfg$parameters$parameter == "B0"] <- b0
  s301_attach(cfg)
}
cp_time <- function(...) list(seconds = list(index_obs = 1, comp_obs = 1), tape = 0)
cp_osa <- function(x, ..., years = 2001:2002) {
  s301_quiet(opal_osa(x, method = "one_step", years = years, max_hours = Inf, ...))
}
cp_table <- function(x) opal_derived(x, "osa")$residuals

# The calls of RTMB and of the evaluations before them, `stop_at` the first of them that fails.
cp_count <- function(stop_at = Inf, env = parent.frame()) {
  seen <- new.env()
  seen$calls <- 0L
  # The trial of TMB's output, once per session, is no part of a calculation.
  .opal_walks_readable()
  real <- .opal_predict_now
  testthat::local_mocked_bindings(
    .opal_time_residuals = cp_time, .opal_time_evaluation = function(...) 1,
    .opal_predict_now = function(...) {
      seen$calls <- seen$calls + 1L
      if (seen$calls >= stop_at) stop("the computer was switched off")
      real(...)
    }, .package = "opal", .env = env)
  seen
}

test_that("a run that was stopped goes on where it was, with the numbers of one that was not", {
  x <- cp_fit()
  directory <- withr::local_tempdir()
  whole <- local({
    seen <- cp_count()
    list(table = cp_table(cp_osa(x)), calls = seen$calls)
  })
  expect_gt(whole$calls, 3L)
  local({
    cp_count(stop_at = 3L)
    expect_error(cp_osa(x, directory = directory), "switched off")
  })
  # Nothing half written.
  expect_length(list.files(directory, "writing|check"), 0L)
  seen <- cp_count()
  expect_message(y <- suppressWarnings(opal_osa(x, method = "one_step", years = 2001:2002,
                                                max_hours = Inf, directory = directory)),
                 class = "opal_osa_resumed")
  expect_identical(cp_table(y), whole$table)
  expect_identical(seen$calls, whole$calls - 2L)
  # Once more: everything is read, also the evaluations before the calls and the times.
  again <- cp_count()
  testthat::local_mocked_bindings(
    .opal_time_residuals = function(...) stop("timed again"),
    .opal_time_evaluation = function(...) stop("timed again"),
    .opal_clock_before = function(...) stop("evaluated again"), .package = "opal")
  expect_identical(cp_table(cp_osa(x, directory = directory)), whole$table)
  expect_identical(again$calls, 0L)
  # Another seed gives other random points in the ranges of the counts, from the same files.
  other <- cp_table(cp_osa(x, directory = directory, seed = 9))
  expect_identical(again$calls, 0L)
  expect_false(identical(other$residual, whole$table$residual))
  expect_identical(other$residual[other$type == "index"],
                   whole$table$residual[whole$table$type == "index"])
})

test_that("one directory can hold several choices of data", {
  x <- cp_fit("multinomial")
  directory <- withr::local_tempdir()
  cp_count()
  one <- cp_table(cp_osa(x, directory = directory, years = 2001))
  # The first calls start at the same bin and value, and are longer.
  both <- cp_table(cp_osa(x, directory = directory))
  expect_identical(both$residual, cp_table(cp_osa(x))$residual)
  expect_equal(both$residual[both$year == 2001], one$residual[one$year == 2001], tolerance = 1e-6)
})

test_that("another fit, or a file that is broken, is calculated and not read", {
  x <- cp_fit("multinomial")
  directory <- withr::local_tempdir()
  first <- local({
    seen <- cp_count()
    list(table = cp_table(cp_osa(x, directory = directory)), calls = seen$calls)
  })
  other <- cp_fit("multinomial", b0 = 2 * x$parameters$log_B0 * 1000)
  seen <- cp_count()
  got <- cp_table(cp_osa(other, directory = directory))
  expect_identical(seen$calls, first$calls)
  expect_false(isTRUE(all.equal(got$residual, first$table$residual)))
  for (file in list.files(directory, full.names = TRUE)) writeLines("no R file", file)
  seen$calls <- 0L
  expect_identical(cp_table(cp_osa(x, directory = directory)), first$table)
  expect_identical(seen$calls, first$calls)
  # Another version of the engine's code, or of how residuals are calculated.
  testthat::local_mocked_bindings(.opal_checkpoint_version = 2L, .package = "opal")
  seen$calls <- 0L
  cp_osa(x, directory = directory)
  expect_identical(seen$calls, first$calls)
})

test_that("a directory that cannot be used, and one that goes away", {
  x <- cp_fit("multinomial")
  file <- withr::local_tempfile(lines = "a file")
  expect_error(opal_osa(x, method = "one_step", directory = file), class = "opal_osa_argument",
               "opal_osa\\(\\): no file can be written")
  expect_error(opal_osa(x, method = "one_step", directory = NA), class = "opal_osa_argument")
  expect_error(opal_osa(x, directory = tempdir()), class = "opal_osa_argument", "one_step")
  expect_error(opal_grid(x, list(a = x$config), directory = file), class = "opal_grid_directory",
               "opal_grid\\(\\): no file")
  # Gone after the start: one warning, and the residuals all the same.
  cp_count()
  directory <- withr::local_tempdir()
  store <- .opal_osa_store(x, directory, list())
  unlink(directory, recursive = TRUE)
  expect_warning(value <- .opal_checkpoint(store, "a", function() 7), class = "opal_osa_checkpoint")
  expect_identical(value, 7)
  expect_silent(.opal_checkpoint(store, "b", function() 7))
})

test_that("the time left does not count what was read", {
  clock <- list2env(list(each = list(index_obs = c(30, 30, 30)), left = list(index_obs = c(60, 60, 60)),
                         total = 180, show = FALSE), parent = emptyenv())
  expect_identical(.opal_clock_expected(clock, "index_obs", 1:2), 60)
  .opal_clock_skip(clock, "index_obs", 1:2)
  expect_identical(clock$total, 120)
  expect_identical(.opal_clock_left(clock), 120)
  store <- .opal_osa_store(cp_fit("multinomial"), withr::local_tempdir(), list(years = 1))
  .opal_checkpoint(store, "a", function() 1, seconds = 40)
  .opal_checkpoint(store, "b", function() 1, seconds = 2)
  expect_identical(.opal_checkpoint_done(store), 42)
  store$choice <- "another choice of data"
  expect_identical(.opal_checkpoint_done(store), 0)
  expect_match(.opal_osa_call(123L, 0.95, "osa", NULL, NULL, NULL, "here"), 'directory = "here"', fixed = TRUE)
})
