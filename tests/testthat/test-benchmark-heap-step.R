# The amounts of memory that the rounds of the timing A/B hold (benchmark_held_amounts()).

test_that("the rounds of the timing A/B hold different amounts, the same for BASE and HEAD", {
  amounts <- benchmark_held_amounts()
  # The five rounds of a pull request hold five amounts, ten rounds each of them twice.
  expect_identical(anyDuplicated(amounts), 0L)
  expect_identical(vapply(1:5, benchmark_round_hold, 0), amounts)
  expect_identical(vapply(6:10, benchmark_round_hold, 0), amounts)
  expect_identical(benchmark_round_hold(0L), 0)
  expect_null(benchmark_hold(0))
  for (mb in amounts[-1L]) {
    expect_equal(as.numeric(object.size(benchmark_hold(mb))) / 1024^2, mb, tolerance = 0.02)
  }
})

test_that("run_benchmarks() gives the amount to the measured process only", {
  skip_if_not_installed("callr")
  holds <- list()
  testthat::local_mocked_bindings(r = function(func, args, ...) {
    idle <- args[[5L]]
    holds[[if (idle) "idle" else "case"]] <<- do.call(func, args)
    if (idle) return(list(hwm = 0, metadata = list(), load_mode = "installed"))
    data.frame(case = args[[2L]], metric = "peak_rss_bytes", value = 1, units = "bytes")
  }, .package = "callr")
  # The process would source the harness again and call benchmark_child(): both replaced.
  root <- tempfile()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  dir.create(file.path(root, "tests", "testthat"), recursive = TRUE)
  writeLines("NULL", file.path(root, "tests", "testthat", "helper-benchmark.R"))
  helper <- environment(run_benchmarks)
  kept <- mget(c("benchmark_root", "benchmark_child"), envir = helper)
  on.exit(list2env(kept, envir = helper), add = TRUE)
  assign("benchmark_root", function() root, envir = helper)
  assign("benchmark_child", function(case, library, iterations, idle, count_starts, hold) hold,
         envir = helper)
  run_benchmarks("io_yft_fn", hold = 0.5)
  expect_identical(holds$case, 0.5)
  run_benchmarks("io_yft_fn")
  expect_identical(holds$case, 0)
})

test_that("benchmark_child() holds the memory from before the case is built to its last run", {
  skip_if_not_installed("bench")
  events <- character()
  alive <- TRUE
  helper <- environment(benchmark_child)
  kept <- mget(c("benchmark_load", "benchmark_hold", "benchmark_operation"), envir = helper)
  on.exit(list2env(kept, envir = helper), add = TRUE)
  assign("benchmark_load", function(...) "installed", envir = helper)
  assign("benchmark_hold", function(mb) {
    events <<- c(events, paste("hold", mb))
    memory <- new.env()
    reg.finalizer(memory, function(e) alive <<- FALSE)
    memory
  }, envir = helper)
  assign("benchmark_operation", function(case, ...) {
    events <<- c(events, "build")
    run <- function() {
      gc()
      events <<- c(events, if (alive) "run, held" else "run, not held")
      1
    }
    attr(run, "benchmark_state") <- function() list(obj = NULL, fit = NULL, inputs = NULL)
    run
  }, envir = helper)
  testthat::local_mocked_bindings(mark = function(expr, ...) {
    force(expr)
    data.frame(median = 1, mem_alloc = 1)
  }, .package = "bench")
  benchmark_child("opaka_fn", hold = 0.25)
  expect_identical(events, c("hold 0.25", "build", "run, held", "run, held"))
})

# Peak RSS of io_yft_fn in MiB above the idle process, for 0, 0.25, 0.5, 1 and 2 MB held: measured
# on GitHub's ubuntu-22.04 machines on 2027-01-01 by this A/B. `step`: pull request 442 before
# this rule, where every round had held nothing.
benchmark_recorded_peaks <- function() {
  list(
    step = list(base = rep(207.5, 5), head = rep(228.4, 5)),
    # The same two revisions.
    equivalent = list(base = c(236.1, 208.4, 211.4, 207.1, 194.3),
                      head = c(210.3, 203.8, 237.0, 226.7, 196.2)),
    # One revision against itself with 25 MB more, held from before the build: in R's heap, and
    # in the native memory of a tape.
    r = list(base = c(223.6, 202.8, 198.1, 201.1, 205.7),
             head = c(278.4, 286.7, 259.6, 293.4, 263.5)),
    native = list(base = c(216.0, 208.3, 196.8, 202.3, 198.1),
                  head = c(257.4, 240.0, 246.0, 251.6, 241.1)))
}

# Runs dev/run-benchmark-ab.R on recorded peaks: the error, or NULL, and the rounds it wrote.
benchmark_ab_of_recorded <- function(peaks, runner, harness) {
  fake <- tempfile()
  on.exit(unlink(fake, recursive = TRUE))
  for (dir in c("tests/testthat", "base", "head", "out")) {
    dir.create(file.path(fake, dir), recursive = TRUE)
  }
  file.copy(file.path(harness, "helper-performance.R"), file.path(fake, "tests", "testthat"))
  saveRDS(peaks, file.path(fake, "peaks.rds"))
  writeLines(c(
    sprintf("source(%s)", deparse1(file.path(harness, "helper-benchmark.R"))),
    "benchmark_missing_datasets <- function(...) {",
    "  data.frame(case = character(), version = character(), missing = character())",
    "}",
    "run_benchmarks <- function(cases, library, hold, ...) {",
    "  peaks <- readRDS(file.path(dirname(library), 'peaks.rds'))[[basename(library)]]",
    "  x <- data.frame(case = cases, metric = c('median_seconds', 'peak_rss_bytes'),",
    "                  value = c(1, peaks[match(hold, benchmark_held_amounts())] * 1024^2),",
    "                  units = c('seconds', 'bytes'))",
    "  attr(x, 'benchmark_idle') <- list(hwm = 0, metadata = list(",
    "    timestamp_utc = 'unit test', git_sha = 'harness'))",
    "  x",
    "}"), file.path(fake, "tests", "testthat", "helper-benchmark.R"))
  error <- callr::r(function(runner) {
    source(runner, local = TRUE)
    tryCatch({
      benchmark_ab_main()
      NULL
    }, error = conditionMessage)
  }, args = list(runner), libpath = .libPaths(), env = c(
    callr::rcmd_safe_env(), OPAL_BENCHMARK_ROOT = fake, OPAL_BENCHMARK_CASES = "io_yft_fn",
    OPAL_BENCHMARK_BASE_LIBRARY = file.path(fake, "base"),
    OPAL_BENCHMARK_HEAD_LIBRARY = file.path(fake, "head"),
    OPAL_BENCHMARK_OUT = file.path(fake, "out"), OPAL_BENCHMARK_ROUNDS = "5",
    OPAL_BENCHMARK_TIMING_PROFILE = "smoke", OPAL_BENCHMARK_TOL = "0.10",
    OPAL_BENCHMARK_ACCEPTED = "false"))
  list(error = error, rounds = utils::read.csv(file.path(fake, "out", "rounds.csv")))
}

test_that("the A/B passes equivalent code and fails a real rise of 25 MB, in R or native memory", {
  skip_if_not_installed("callr")
  harness <- file.path(benchmark_root(), "tests", "testthat")
  runner <- file.path(benchmark_root(), "dev", "run-benchmark-ab.R")
  skip_if_not(file.exists(runner))
  ab <- lapply(benchmark_recorded_peaks(), benchmark_ab_of_recorded, runner, harness)
  expect_null(ab$equivalent$error)
  for (rise in c("r", "native")) {
    expect_match(ab[[rise]]$error, "io_yft_fn peak_rss_bytes: .*limit \\+10.0%")
  }
  # What the amounts are for: one level in every round fails the same two revisions.
  expect_match(ab$step$error, "io_yft_fn peak_rss_bytes: .*\\+10.1%; limit \\+10.0%")
  # BASE and HEAD of a round hold the same.
  held <- unique(ab$equivalent$rounds[c("round", "version", "held_mb")])
  expect_identical(nrow(held), 10L)
  for (version in c("base", "head")) {
    x <- held[held$version == version, ]
    expect_equal(x$held_mb[order(x$round)], benchmark_held_amounts())
  }
})
