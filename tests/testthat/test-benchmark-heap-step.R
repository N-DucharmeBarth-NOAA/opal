# The amounts of memory that the rounds of the timing A/B hold (benchmark_held_amounts()).

test_that("the rounds of the timing A/B hold different amounts, the same for BASE and HEAD", {
  amounts <- benchmark_held_amounts()
  # The five rounds of a pull request hold five amounts, ten rounds each of them twice.
  expect_identical(anyDuplicated(amounts), 0L)
  expect_identical(vapply(1:5, benchmark_round_hold, 0), amounts)
  expect_identical(vapply(6:10, benchmark_round_hold, 0), amounts)
  expect_identical(benchmark_round_hold(0L), 0)
  expect_null(benchmark_hold(0))
  # The second step has ten amounts of its own, none of them a third time.
  second <- benchmark_second_holds()
  expect_length(second, 10L)
  expect_identical(anyDuplicated(round(c(amounts, second), 6)), 0L)
  expect_lte(max(second), max(amounts))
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

test_that("the second step is for the cases that are gated on peak RSS alone", {
  expect_true(all(benchmark_has_second_step(c("opaka_fn", "io_yft_gr", "io_yft_walk_gr"))))
  expect_false(any(benchmark_has_second_step(c("opaka_setup", "io_yft_setup",
                                               "io_yft_walk_setup"))))
  # Over the limit as every other metric: more than 10%, and by 5 MiB or more.
  over <- function(base, head) benchmark_peak_over(c(base = base, head = head) * 1024^2, 0.10)
  expect_false(over(200, 219.9))
  expect_true(over(200, 220.1))
  expect_false(over(20, 24.9))
  expect_true(over(20, 25.1))
})

# Peak RSS of io_yft_gr in MiB above the idle process, for the amounts of the five rounds and the
# ten of the second step: measured on GitHub's ubuntu-22.04 machines on 2027-01-02.
benchmark_recorded_peaks <- function() {
  list(
    # Pull request 452 and its BASE, which use the same memory: over the limit after five rounds.
    equivalent = list(
      base = c(223.9, 203.7, 199.0, 201.5, 207.4,
               214.9, 191.1, 205.7, 210.4, 212.5, 227.4, 202.6, 229.3, 209.2, 209.2),
      head = c(224.1, 207.0, 237.2, 227.1, 205.4,
               207.6, 206.2, 203.8, 212.3, 212.6, 227.1, 204.0, 229.4, 214.1, 217.9)),
    # One revision against itself with 25 MB more, held from before the build: in R's heap, and
    # in the native memory of a tape.
    r = list(
      base = c(223.9, 209.8, 237.1, 208.2, 205.3,
               217.6, 192.2, 200.2, 208.8, 207.6, 230.0, 201.1, 236.2, 208.9, 215.9),
      head = c(285.6, 286.3, 279.6, 293.8, 263.4,
               275.1, 280.4, 256.3, 286.9, 273.4, 291.4, 254.7, 276.1, 286.6, 273.8)),
    native = list(
      base = c(215.6, 208.2, 236.5, 202.3, 204.8,
               214.6, 188.9, 211.6, 216.2, 207.2, 229.6, 198.4, 235.7, 208.4, 220.4),
      head = c(260.6, 247.9, 250.4, 252.2, 241.7,
               256.7, 245.0, 266.5, 245.9, 263.5, 259.0, 245.2, 231.2, 267.2, 242.4)))
}

# Runs dev/run-benchmark-ab.R on recorded peaks: the error, or NULL, its messages, the rounds and
# the summary it wrote. At the amounts of the second step the other metrics of HEAD are ten times
# those of BASE: they must not count.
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
    "  place <- match(hold, c(benchmark_held_amounts(), benchmark_second_holds()))",
    "  other <- if (place > 5L && basename(library) == 'head') 10 else 1",
    "  x <- data.frame(case = cases,",
    "                  metric = c('median_seconds', 'mem_alloc_bytes', 'peak_rss_bytes'),",
    "                  value = c(other, other * 1e6, peaks[place] * 1024^2),",
    "                  units = c('seconds', 'bytes', 'bytes'))",
    "  attr(x, 'benchmark_idle') <- list(hwm = 0, metadata = list(",
    "    timestamp_utc = 'unit test', git_sha = 'harness'))",
    "  x",
    "}"), file.path(fake, "tests", "testthat", "helper-benchmark.R"))
  out <- callr::r(function(runner) {
    messages <- character()
    source(runner, local = TRUE)
    error <- withCallingHandlers(tryCatch({
      benchmark_ab_main()
      NULL
    }, error = conditionMessage), message = function(m) {
      messages <<- c(messages, conditionMessage(m))
    })
    list(error = error, messages = messages)
  }, args = list(runner), libpath = .libPaths(), env = c(
    callr::rcmd_safe_env(), OPAL_BENCHMARK_ROOT = fake, OPAL_BENCHMARK_CASES = "io_yft_gr",
    OPAL_BENCHMARK_BASE_LIBRARY = file.path(fake, "base"),
    OPAL_BENCHMARK_HEAD_LIBRARY = file.path(fake, "head"),
    OPAL_BENCHMARK_OUT = file.path(fake, "out"), OPAL_BENCHMARK_ROUNDS = "5",
    OPAL_BENCHMARK_TIMING_PROFILE = "smoke", OPAL_BENCHMARK_TOL = "0.10",
    OPAL_BENCHMARK_ACCEPTED = "false"))
  c(out, list(rounds = utils::read.csv(file.path(fake, "out", "rounds.csv")),
              summary = readLines(file.path(fake, "out", "summary.md"))))
}

test_that("the A/B passes equivalent code and fails a real rise of 25 MB, in R or native memory", {
  skip_if_not_installed("callr")
  harness <- file.path(benchmark_root(), "tests", "testthat")
  runner <- file.path(benchmark_root(), "dev", "run-benchmark-ab.R")
  skip_if_not(file.exists(runner))
  recorded <- benchmark_recorded_peaks()
  # Within the limit after five rounds: no second step.
  recorded$first <- recorded$equivalent
  recorded$first$head[1:5] <- recorded$first$base[1:5]
  ab <- lapply(recorded, benchmark_ab_of_recorded, runner, harness)
  expect_null(ab$first$error)
  expect_true(all(ab$first$rounds$step == 1L))
  expect_false(any(grepl("second step|of all 15", c(ab$first$summary, ab$first$messages))))
  # Over it after five, within it after fifteen; the log and the summary say both.
  expect_null(ab$equivalent$error)
  text <- paste("io_yft_gr: peak RSS of HEAD against BASE, median of 5 rounds 224.1 against",
                "203.7 MiB (+10.0%), of all 15 rounds 212.6 against 209.2 MiB (+1.6%):",
                "within the limit")
  expect_match(ab$equivalent$messages, text, fixed = TRUE, all = FALSE)
  expect_match(ab$equivalent$summary, text, fixed = TRUE, all = FALSE)
  for (rise in c("r", "native")) {
    expect_match(ab[[rise]]$error, "^io_yft_gr peak_rss_bytes: .*limit \\+10.0%\\)$")
    expect_match(ab[[rise]]$summary, "of all 15 rounds .*: over the limit", all = FALSE)
  }
  # Each round once for BASE and HEAD, with the same amount; fifteen, and no third step.
  held <- unique(ab$r$rounds[c("round", "version", "held_mb", "step")])
  for (version in c("base", "head")) {
    x <- held[held$version == version, ]
    expect_identical(x$round, 1:15)
    expect_equal(x$held_mb, c(benchmark_held_amounts(), benchmark_second_holds()))
    expect_identical(x$step, rep(1:2, c(5L, 10L)))
  }
})
