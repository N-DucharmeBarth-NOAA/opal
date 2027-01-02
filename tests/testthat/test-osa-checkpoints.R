# Checkpoints of the exact residuals (#312): R/opal-osa-checkpoints.R.

# A model with random recruitment, an index and length samples, whose bins need their shapes
# beforehand (Dirichlet-multinomial). Parts of no length: every bin and value has a call of its own.
cp_fit <- function(distribution = "dirichlet_multinomial", b0 = NULL) {
  cfg <- s301_random(engine_config())
  cfg$likelihood$distribution[cfg$likelihood$component == "length_composition"] <- distribution
  if (!is.null(b0)) cfg$parameters$init[cfg$parameters$parameter == "B0"] <- b0
  s301_attach(cfg)
}
cp_osa <- function(x, ..., years = 2001:2002) {
  s301_quiet(opal_osa(x, method = "one_step", years = years, max_hours = Inf, ...))
}
cp_table <- function(x) opal_derived(x, "osa")$residuals

# The `calls` of RTMB, `stop_at` the first of them that fails, the evaluations `before` them and the
# times that are `timed`. All replacements have the same text in every test, as the files belong to
# the text of the functions.
cp_count <- function(stop_at = Inf, env = parent.frame()) {
  seen <- new.env()
  seen$calls <- seen$before <- seen$timed <- 0L
  # The trial of TMB's output, once per session, is no part of a calculation.
  .opal_walks_readable()
  real <- list(predict = .opal_predict_now, before = .opal_clock_before)
  testthat::local_mocked_bindings(
    .opal_time_residuals = function(...) {
      seen$timed <- seen$timed + 1L
      list(seconds = list(index_obs = 1, comp_obs = 1), tape = 0)
    },
    .opal_time_evaluation = function(...) {
      seen$timed <- seen$timed + 1L
      1
    },
    .opal_clock_before = function(...) {
      seen$before <- seen$before + 1L
      real$before(...)
    },
    .opal_predict_now = function(...) {
      seen$calls <- seen$calls + 1L
      if (seen$calls >= stop_at) stop("the computer was switched off")
      real$predict(...)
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
  expect_identical(cp_table(cp_osa(x, directory = directory)), whole$table)
  expect_identical(c(again$calls, again$before, again$timed), c(0L, 0L, 0L))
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
  # Another calculation of the residuals, in a function that the engine does not reach.
  was <- .opal_predict_runs
  testthat::local_mocked_bindings(.opal_predict_runs = function(...) {
    out <- was(...)
    out
  }, .package = "opal")
  seen$calls <- 0L
  cp_osa(x, directory = directory)
  expect_identical(seen$calls, first$calls)
})

test_that("the files belong to the versions of RTMB and TMB and to the code", {
  x <- cp_fit("multinomial")
  key <- .opal_osa_fit_key(x)
  expect_identical(.opal_osa_fit_key(x), key)
  expect_false(.opal_osa_fit_key(x, c(RTMB = "0.0.1", TMB = .opal_package_version("TMB"))) == key)
  expect_false(.opal_osa_fit_key(x, c(RTMB = .opal_package_version("RTMB"), TMB = "0.0.1")) == key)
  reached <- names(.opal_reached_code(list(a = .opal_index_residuals,
                                           b = .opal_engine_composition_residuals)))
  expect_in(c(".opal_predict_now", ".opal_given_before", ".opal_residual_data", ".opal_logits",
              ".opal_scale_logits", ".opal_index_points", ".opal_reach"), reached)
})

test_that("a file with a changed bit, another content or another name is noticed", {
  store <- .opal_osa_store(cp_fit("multinomial"), withr::local_tempdir(), list(years = 1))
  get <- function(piece, value) .opal_checkpoint(store, piece, function() value)
  value <- data.frame(below = c(0.1, 0.2), reason = "")
  get("a", value)
  file <- list.files(store$directory, full.names = TRUE)
  expect_silent(expect_identical(get("a", "new"), value))
  saved <- readRDS(file)
  # A bit in the last number, which readRDS() does not notice.
  bad <- saved
  at <- utils::tail(grepRaw(writeBin(0.2, raw(), endian = "big"), saved$content, fixed = TRUE, all = TRUE), 1)
  bad$content[at + 7L] <- xor(bad$content[at + 7L], as.raw(1))
  expect_false(identical(unserialize(bad$content)$value, value))
  saveRDS(bad, file)
  expect_identical(.opal_checkpoint_done(store), 0)
  expect_message(got <- get("a", "new"), class = "opal_osa_checkpoint_damaged", basename(file))
  expect_identical(got, "new")
  expect_silent(expect_identical(get("a", value), "new"))
  for (content in list(1, list(hash = "x", content = 1), NULL)) {
    saveRDS(content, file)
    expect_message(get("a", value), class = "opal_osa_checkpoint_damaged")
  }
  # The file of another piece under this name.
  get("b", "of b")
  other <- setdiff(list.files(store$directory, full.names = TRUE), file)
  file.copy(other, file, overwrite = TRUE)
  expect_message(got <- get("a", value), class = "opal_osa_checkpoint_damaged")
  expect_identical(got, value)
})

test_that("the second integral of a share, on another scale, is not read from the first", {
  scale <- list2env(list(by = c(1, 2), times = 1))
  env <- list2env(list(logit_scale = scale, opal_clock = list2env(list(
    store = .opal_osa_store(cp_fit("multinomial"), withr::local_tempdir(), list(years = 1)),
    each = list(comp_obs = c(1, 1)), left = list(comp_obs = c(2, 2)), total = 4, show = FALSE,
    said = 0, started = 0))))
  calls <- 0
  testthat::local_mocked_bindings(.opal_predict_now = function(...) calls <<- calls + 1, .package = "opal")
  ask <- function(cell, walk) .opal_predict(list(env = env), "comp_obs", cell, integer(), walk = walk)
  expect_identical(ask(1, FALSE), 1)
  scale$times <- 0.6
  expect_identical(ask(1, FALSE), 2)
  scale$times <- 1
  expect_identical(ask(1, FALSE), 1)
  # The scale of this bin counts, not that of another.
  scale$by[2] <- 3
  expect_identical(ask(1, FALSE), 1)
  scale$by[1] <- 3
  expect_identical(ask(1, FALSE), 3)
  # A count does not use it.
  expect_identical(ask(1, TRUE), 4)
  scale$times <- 0.6
  expect_identical(ask(1, TRUE), 4)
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
