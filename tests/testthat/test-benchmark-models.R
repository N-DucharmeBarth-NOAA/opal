# Baseline calibration: 2026-12-03, hosted Ubuntu 22.04, R 4.6.2, RTMB 2.0,
# TMB 1.9.25, one OMP/OpenBLAS/MKL thread, opal commit eee199a (#174,
# Opakapaka fit counts as medians over eight fixed starts): run 47075265259
# attempt 1 (update_baseline, smoke timing profile). Memory/timing/count rows:
# artifact 15704765874 (AMD EPYC 9V74). Instruction rows: artifact
# 15703763299 (AMD EPYC 9V74, Valgrind 3.18.1). Combined with
# dev/combine-benchmark-baseline.R. Against the #172 baseline (run
# 46862279595, EPYC 9V45): instructions, tape and structural sizes unchanged;
# allocations 0.99-1.07; peak RSS 0.90-1.08 (io_yft_gr 1.08); Opakapaka count
# medians unchanged, other fit counts 0.95-1.00; timing 1.2-2.5x slower on
# this runner (recorded, not gated against the baseline). The per-start
# Opakapaka counts are in the baseline metadata (opaka_count_measurement).
test_that("benchmark comparison gates memory and structure, not single-run time", {
  old <- Sys.getenv("OPAL_BENCHMARK_TOL", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("OPAL_BENCHMARK_TOL") else
    Sys.setenv(OPAL_BENCHMARK_TOL = old))
  Sys.setenv(OPAL_BENCHMARK_TOL = "0.10")
  x <- data.frame(case = "example", metric = c("median_seconds", "mem_alloc_bytes",
                                             "structural_bytes", "peak_rss_bytes"),
                  value = c(1, 100, 100, 0), units = c("seconds", rep("bytes", 3)))
  observed <- x
  observed$value <- c(100, 109, 111, 4 * 1024^2)
  comparison <- compare_to_baseline(observed, x)
  expect_true(comparison$pass[comparison$metric == "median_seconds"])
  expect_true(comparison$pass[comparison$metric == "mem_alloc_bytes"])
  expect_false(comparison$pass[comparison$metric == "structural_bytes"])
  expect_true(comparison$pass[comparison$metric == "peak_rss_bytes"])
  peak <- x[x$metric == "peak_rss_bytes", ]
  peak$value <- 20 * 1024^2
  raised <- peak
  raised$value <- 24 * 1024^2
  expect_true(compare_to_baseline(raised, peak)$pass)
  raised$value <- 26 * 1024^2
  expect_false(compare_to_baseline(raised, peak)$pass)
  peak$value <- 0
  raised$value <- 5.1 * 1024^2
  expect_false(compare_to_baseline(raised, peak)$pass)
  # Committed-baseline peak RSS allows +20% (#177); same-runner A/B keeps 10%.
  peak$value <- 100 * 1024^2
  raised$value <- 115 * 1024^2
  committed <- compare_to_baseline(raised, peak)
  expect_true(committed$pass)
  expect_equal(committed$limit, 0.20)
  same <- compare_to_baseline(raised, peak, same_runner = TRUE)
  expect_false(same$pass)
  expect_equal(same$limit, 0.10)
  raised$value <- 121 * 1024^2
  expect_false(compare_to_baseline(raised, peak)$pass)
  # A larger dispatched tolerance also widens the RSS limit.
  expect_true(compare_to_baseline(raised, peak, tolerance = 0.25)$pass)
  expect_equal(compare_to_baseline(raised, peak, tolerance = 0.25)$limit, 0.25)
  expect_false(compare_to_baseline(raised, peak, rss_tolerance = 0.10)$pass)
  # Low RSS readings within the committed limit do not ask for a refresh.
  raised$value <- 85 * 1024^2
  expect_no_message(compare_to_baseline(raised, peak))
  expect_message(compare_to_baseline(raised, peak, same_runner = TRUE), "refresh.*baseline")
  boundary <- x[x$metric == "mem_alloc_bytes", ]
  raised <- boundary
  raised$value <- 110
  expect_true(compare_to_baseline(raised, boundary)$pass)
  boundary$metric <- raised$metric <- "fn_evals"
  raised$value <- 111
  # Committed-baseline fit counts depend on the runner CPU, so they are recorded;
  # same-runner A/B comparisons gate them.
  expect_true(compare_to_baseline(raised, boundary)$pass)
  expect_false(compare_to_baseline(raised, boundary, same_runner = TRUE)$pass)
  fit_alloc <- data.frame(case = "bet_fit", metric = "mem_alloc_bytes", value = 100,
                          units = "bytes")
  raised_alloc <- fit_alloc
  raised_alloc$value <- 130
  expect_true(compare_to_baseline(raised_alloc, fit_alloc)$pass)
  expect_false(compare_to_baseline(raised_alloc, fit_alloc, same_runner = TRUE)$pass)
  fit_alloc$metric <- raised_alloc$metric <- "structural_bytes"
  expect_false(compare_to_baseline(raised_alloc, fit_alloc)$pass)
  improved <- x
  improved$value[2] <- 80
  expect_message(compare_to_baseline(improved, x), "refresh.*baseline")
  missing <- compare_to_baseline(observed, x[-2, ])
  expect_false(missing$pass[missing$metric == "mem_alloc_bytes"])
  expect_true(is.na(missing$baseline[missing$metric == "mem_alloc_bytes"]))
  expect_error(compare_to_baseline(rbind(x, x), x), "Duplicate")
  expect_error(compare_to_baseline(x, x, tolerance = -1), "Invalid tolerance")
  expect_error(compare_to_baseline(x, x, rss_tolerance = -1), "Invalid rss_tolerance")
  expect_error(compare_to_baseline(x, x, rss_tolerance = NA_real_), "Invalid rss_tolerance")
  invalid <- x
  invalid$value[2] <- NA_real_
  expect_false(compare_to_baseline(invalid, x)$pass[2])
  invalid <- x
  invalid$units[2] <- "seconds"
  expect_false(compare_to_baseline(invalid, x)$pass[2])
})

test_that("benchmark operations cover the required assessment workloads", {
  old <- Sys.getenv("OPAL_BENCHMARK_CASES", unset = NA_character_)
  full <- Sys.getenv("OPAL_BENCHMARK_FULL_FITS", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("OPAL_BENCHMARK_CASES") else
    Sys.setenv(OPAL_BENCHMARK_CASES = old))
  on.exit(if (is.na(full)) Sys.unsetenv("OPAL_BENCHMARK_FULL_FITS") else
    Sys.setenv(OPAL_BENCHMARK_FULL_FITS = full), add = TRUE)
  Sys.setenv(OPAL_BENCHMARK_FULL_FITS = "true")
  Sys.unsetenv("OPAL_BENCHMARK_CASES")
  expect_length(benchmark_cases(), 43L)
  expect_true(all(c("bet_trajectory", "io_yft_fit_evals", "opal_model_plain") %in%
                    benchmark_cases()))
  Sys.setenv(OPAL_BENCHMARK_FULL_FITS = "false")
  expect_false("io_yft_fit_evals" %in% benchmark_cases())
  expect_true(all(c("opaka_fit", "bet_fit") %in% benchmark_cases()))
  Sys.setenv(OPAL_BENCHMARK_CASES = "opaka_fn,io_yft_gr")
  expect_identical(benchmark_cases(), c("opaka_fn", "io_yft_gr"))
  Sys.setenv(OPAL_BENCHMARK_CASES = "invalid")
  expect_error(benchmark_cases(), "Unknown benchmark")
})

test_that("benchmark artifacts retain measured values and provenance", {
  out <- tempfile("benchmark-artifacts-")
  on.exit(unlink(out, recursive = TRUE))
  x <- data.frame(case = "example", metric = "mem_alloc_bytes",
                  value = 123, units = "bytes")
  plain <- x
  metadata <- list(timestamp_utc = "unit test", git_sha = "unit test",
                   R = R.version.string, platform = R.version$platform,
                   packages = character(), source_md5 = character(),
                   scientific_version = "unit test")
  attr(x, "benchmark_metadata") <- metadata
  write_benchmark_results(x, out)
  expect_equal(utils::read.csv(file.path(out, "results.csv")), plain)
  stored <- readRDS(file.path(out, "results.rds"))
  expect_identical(stored$results, x)
  expect_true(all(c("git_sha", "R", "platform", "packages", "source_md5",
                    "scientific_version") %in% names(stored$metadata)))
  expect_true(file.exists(file.path(out, "summary.md")))
  expect_false(file.exists(file.path(out, "baseline.rds")))
  comparison <- compare_to_baseline(x, x)
  attr(comparison, "benchmark_metadata") <- metadata
  write_benchmark_results(comparison, out)
  expect_match(paste(readLines(file.path(out, "summary.md")), collapse = "\n"),
               "baseline.*observed.*ratio.*pass")
  expect_error(run_benchmarks("opaka_fn", iterations = 0), "positive integer")
  expect_error(run_benchmarks(c("opaka_fn", "opaka_fn")), "unique")
})

test_that("two-pass benchmark fitting counts both optimizer passes", {
  calls <- c(fn = 0L, gr = 0L)
  obj <- list(par = c(log_B0 = 2))
  obj$fn <- function(x) {
    calls["fn"] <<- calls["fn"] + 1L
    sum((x - 1)^2)
  }
  obj$gr <- function(x) {
    calls["gr"] <<- calls["gr"] + 1L
    2 * (x - 1)
  }
  fit <- benchmark_fit(obj, list(log_B0 = 2), record = TRUE)
  expect_length(fit$passes, 2L)
  expect_equal(unname(fit$counts[c("fn_evals", "gr_evals")]), unname(calls))
  expect_equal(fit$counts[["iterations"]], sum(vapply(fit$passes, `[[`, 0L, "iterations")))
  expect_equal(length(fit$events), sum(calls))
  expect_equal(fit$opt$par, c(log_B0 = 1), tolerance = 1e-8)
  for (event in fit$events) {
    expected <- if (event$kind == "fn") sum((event$par - 1)^2) else 2 * (event$par - 1)
    expect_equal(event$value, expected)
  }
})

test_that("paired fit counts gate median ratios and outcomes", {
  base <- data.frame(start = 0:7, fn_evals = c(100, 200, rep(100, 6)),
                     gr_evals = 100, iterations = 100,
                     objective = 1831, convergence = 0L)
  head <- base[8:1, ]
  head$fn_evals <- head$fn_evals * c(rep(1.05, 7), 1.5)
  comparison <- benchmark_compare_fit_starts(base, head, 0.1)
  expect_equal(comparison$results$ratio[1], 1.05)
  expect_true(all(comparison$results$pass))
  expect_equal(comparison$details$ratio_fn_evals[1], 1.5)
  head$gr_evals <- head$gr_evals * 1.11
  expect_false(benchmark_compare_fit_starts(base, head, 0.1)$results$pass[2])
  head <- base
  head$fn_evals <- head$fn_evals + head$iterations
  expect_false(benchmark_compare_fit_starts(base, head)$results$pass[1])
  head <- base
  head$objective[1:3] <- base$objective[1:3] + c(0.01, 0.0001, 0.0001)
  head$objective[4] <- base$objective[4] - 0.01
  expect_true(benchmark_compare_fit_starts(base, head)$results$pass[4])
  head$objective[5] <- base$objective[5] + 0.01
  expect_false(benchmark_compare_fit_starts(base, head)$results$pass[4])
  head <- base
  head$convergence[1] <- 1L
  expect_false(benchmark_compare_fit_starts(base, head)$results$pass[5])
  base$convergence[1] <- 1L
  expect_true(benchmark_compare_fit_starts(base, head)$results$pass[5])
  expect_error(benchmark_compare_fit_starts(base, head[-1, ]), "Invalid paired")
  head$fn_evals[1] <- -1
  expect_error(benchmark_compare_fit_starts(base, head), "Invalid paired")
  head <- base
  base$iterations[1] <- head$iterations[1] <- 0
  expect_equal(benchmark_compare_fit_starts(base, head)$details$ratio_iterations[1], 1)
  head$iterations[1] <- 1
  expect_true(is.infinite(benchmark_compare_fit_starts(base, head)$details$ratio_iterations[1]))
  # Failed fits (NaN objective or non-zero convergence) count as ending at +Inf.
  head <- base
  head$objective[2] <- NaN
  head$convergence[2] <- 1L
  comparison <- benchmark_compare_fit_starts(base, head)
  expect_identical(comparison$results$observed[4:5], c(1, 1))
  expect_false(any(comparison$results$pass[4:5]))
  head$convergence[2] <- 0L
  expect_false(benchmark_compare_fit_starts(base, head)$results$pass[5])
  failed_base <- base
  failed_base$objective[2] <- Inf
  failed_base$convergence[2] <- 1L
  comparison <- benchmark_compare_fit_starts(failed_base, base)
  expect_identical(comparison$results$baseline[4], 1)
  expect_true(all(comparison$results$pass))
  # Different starting values: unpaired fallback, not an error.
  head <- base
  head$fn_evals <- c(100, 300, rep(105, 6))
  attr(base, "parameters") <- list(c(x = 1))
  attr(head, "parameters") <- list(c(x = 2))
  comparison <- benchmark_compare_fit_starts(base, head)
  expect_false(comparison$paired)
  expect_equal(comparison$results$ratio[1], 1.05)
  expect_false(comparison$results$enforced[4])
  head$convergence[1:2] <- 1L
  base$convergence[1] <- 1L
  comparison <- benchmark_compare_fit_starts(base, head)
  expect_identical(comparison$results$observed[5], 2)
  expect_identical(comparison$results$baseline[5], 1)
  expect_false(comparison$results$pass[5])
  expect_true(benchmark_waivable_failures(data.frame(metric = "median_seconds")))
  for (metric in c(benchmark_count_metrics(), "objective_outcome", "convergence", "instructions")) {
    expect_false(benchmark_waivable_failures(data.frame(metric = c("median_seconds", metric))))
  }
})

test_that("count failure messages name the statistic they gate", {
  failures <- data.frame(
    case = c("opaka_fit", "opaka_fit", "opaka_fit", "bet_fit"),
    metric = c("fn_evals", "objective_outcome", "convergence", "fn_evals"),
    baseline = c(215, 1, 0, 100), observed = c(230, 3, 2, 120),
    ratio = c(1.12, NA, NA, 1.2))
  details <- benchmark_failure_details(failures, 0.1, TRUE)
  expect_match(details[1], "median per-start HEAD/BASE ratio 1.120 (limit 1.100); median counts 230 vs base 215",
               fixed = TRUE)
  expect_match(details[2], "worse than BASE from 3 starts and better from 1", fixed = TRUE)
  expect_match(details[3], "2 HEAD fits failed", fixed = TRUE)
  expect_match(details[4], "120 vs base 100 (+20.0%", fixed = TRUE)
  expect_match(benchmark_failure_details(failures[1, ], 0.1, FALSE),
               "ratio of median counts (starts not paired", fixed = TRUE)
})

test_that("only the jittered starts may fail without stopping the fit", {
  obj <- list(par = c(log_B0 = 2))
  obj$fn <- function(x) sum((x - 1)^2)
  obj$gr <- function(x) 2 * (x - 1)
  # nlminb reports convergence 0 with objective Inf when every value is NaN.
  obj_nan <- obj
  obj_nan$fn <- function(x) NaN
  expect_error(suppressWarnings(benchmark_fit(obj_nan, list(log_B0 = 2))), "Non-finite")
  failed <- suppressWarnings(
    benchmark_fit(obj_nan, list(log_B0 = 2), allow_nonconvergence = TRUE))
  expect_identical(failed$opt$convergence, 1L)
  expect_true(is.nan(failed$opt$objective))
  expect_gt(failed$counts[["fn_evals"]], 0)
  obj$fn <- function(x) stop("tape failure")
  failed <- benchmark_fit(obj, list(log_B0 = 2), allow_nonconvergence = TRUE)
  expect_identical(failed$opt$convergence, 1L)
  expect_match(failed$opt$message, "tape failure")
  expect_error(benchmark_fit(obj, list(log_B0 = 2)), "tape failure")
})

test_that("fit starts are deterministic and preserve the caller's random state", {
  obj <- list(par = c(log_B0 = 2))
  obj$fn <- function(x) sum((x - 1)^2)
  obj$gr <- function(x) 2 * (x - 1)
  set.seed(42)
  seed <- .Random.seed
  first <- benchmark_fit_starts(obj, list(log_B0 = 2))
  expect_identical(.Random.seed, seed)
  expect_identical(first, benchmark_fit_starts(obj, list(log_B0 = 2)))
  expect_identical(first$start, 0:7)
  expect_true(all(first$convergence == 0L))
  expect_equal(first$objective, rep(0, 8), tolerance = 1e-8)
  single <- benchmark_fit(obj, list(log_B0 = 2))
  expect_equal(unname(unlist(first[1, benchmark_count_metrics()])),
               unname(single$counts))
})

test_that("benchmark fits and starts keep to the supplied bounds (#321)", {
  # An objective whose unconstrained optimum (2, 2) lies outside the bounds [0, 1].
  obj <- list(par = c(a = 0.5, b = 0.5))
  obj$fn <- function(x) sum((x - 2)^2)
  obj$gr <- function(x) 2 * (x - 2)
  bounds <- list(lower = c(0, 0), upper = c(1, 1))
  fit <- benchmark_fit(obj, list(a = 0.5, b = 0.5), bounds = bounds)
  expect_equal(unname(fit$opt$par), c(1, 1))
  expect_equal(unname(benchmark_fit(obj, list(a = 0.5, b = 0.5))$opt$par), c(2, 2))
  starts <- benchmark_fit_starts(obj, list(a = 0.5, b = 0.5), bounds = bounds)
  for (s in attr(starts, "parameters")) {
    expect_true(all(s >= bounds$lower & s <= bounds$upper))
  }
  expect_equal(starts$objective, rep(2, 8), tolerance = 1e-8)
  # The memory/timing child passes the model's bounds to the multi-start fits.
  expect_match(paste(deparse(benchmark_child), collapse = " "),
               "bounds = state\\$inputs\\$bounds", perl = TRUE)
  # A start outside the bounds is clipped to them: perturbations of a start on the
  # bound would otherwise leave it.
  edge <- list(par = c(a = 1, b = 1), fn = obj$fn, gr = obj$gr)
  for (s in attr(benchmark_fit_starts(edge, list(a = 1, b = 1), bounds = bounds), "parameters")) {
    expect_true(all(s <= 1))
  }
})

# A two-parameter Rosenbrock objective with its optimum at `par`, as the bundled
# bigeye parameters are.
bounded_toy <- function() {
  obj <- list(par = c(a = 1, b = 1))
  obj$fn <- function(x) 100 * (x[[2L]] - x[[1L]]^2)^2 + (1 - x[[1L]])^2
  obj$gr <- function(x) c(-400 * x[[1L]] * (x[[2L]] - x[[1L]]^2) - 2 * (1 - x[[1L]]),
                          200 * (x[[2L]] - x[[1L]]^2))
  obj
}
bounded_toy_bounds <- list(lower = c(-2, -2), upper = c(2, 1.05))

test_that("the bounded fit does a fixed number of iterations from a fixed start", {
  obj <- bounded_toy()
  calls <- c(fn = 0L, gr = 0L)
  counted <- obj
  counted$fn <- function(x) {
    calls["fn"] <<- calls["fn"] + 1L
    obj$fn(x)
  }
  counted$gr <- function(x) {
    calls["gr"] <<- calls["gr"] + 1L
    obj$gr(x)
  }
  set.seed(42)
  seed <- .Random.seed
  fit <- benchmark_fit_bounded(counted, list(a = 1, b = 1), bounds = bounded_toy_bounds,
                               iterations = 2L)
  expect_identical(.Random.seed, seed)
  # Away from the optimum, the same on every run, and inside the bounds (the
  # second element is clipped to its upper bound).
  expect_equal(unname(fit$start), c(1 + 0.1 * sin(1), 1.05))
  expect_identical(fit$opt$iterations, 2L)
  expect_identical(fit$counts[["iterations"]], 2L)
  # One more gr() call than counted: the check of the gradient at the end.
  expect_equal(unname(fit$counts[c("fn_evals", "gr_evals")]), unname(calls) - c(0L, 1L))
  expect_lt(fit$opt$objective, obj$fn(fit$start))
  expect_identical(benchmark_fit_bounded(obj, list(a = 1, b = 1), bounds = bounded_toy_bounds,
                                         iterations = 2L), fit)
})

test_that("a bounded fit that ends early or not finite is an error", {
  obj <- bounded_toy()
  expect_error(benchmark_fit_bounded(obj, list(a = 1, b = 1), bounds = bounded_toy_bounds,
                                     iterations = 500L),
               "stopped after [0-9]+ of 500 iterations")
  obj$gr <- function(x) c(NaN, NaN)
  expect_error(suppressWarnings(benchmark_fit_bounded(
    obj, list(a = 1, b = 1), bounds = bounded_toy_bounds, iterations = 2L)))
  # A gradient that is not finite only at the end, where the fit is checked.
  obj <- bounded_toy()
  gr <- obj$gr
  calls <- 0L
  obj$gr <- function(x) {
    calls <<- calls + 1L
    gr(x)
  }
  fit <- benchmark_fit_bounded(obj, list(a = 1, b = 1), bounds = bounded_toy_bounds,
                               iterations = 2L)
  last <- calls
  calls <- 0L
  obj$gr <- function(x) {
    calls <<- calls + 1L
    if (calls == last) c(NaN, NaN) else gr(x)
  }
  expect_error(benchmark_fit_bounded(obj, list(a = 1, b = 1), bounds = bounded_toy_bounds,
                                     iterations = 2L), "Non-finite objective or gradient")
})

test_that("bet_fit is the bounded fit and the other fit cases run to convergence", {
  # benchmark_operation() lives in the helper environment, which
  # local_mocked_bindings() does not reach: swap its inputs and objective by hand.
  helper_env <- environment(benchmark_operation)
  originals <- mget(c("benchmark_inputs", "benchmark_objective", "benchmark_fit_bounded"),
                    envir = helper_env)
  on.exit(list2env(originals, envir = helper_env), add = TRUE)
  assign("benchmark_inputs", function(model) {
    list(parameters = list(a = 1, b = 1), bounds = bounded_toy_bounds)
  }, envir = helper_env)
  assign("benchmark_objective", function(inputs) bounded_toy(), envir = helper_env)
  assign("benchmark_fit_bounded", function(...) {
    originals$benchmark_fit_bounded(..., iterations = 2L)
  }, envir = helper_env)
  state <- function(case) {
    run <- benchmark_operation(case, tempfile())
    run()
    attr(run, "benchmark_state")()$fit
  }
  bounded <- state("bet_fit")
  expect_identical(bounded$counts[["iterations"]], 2L)
  expect_false(is.null(bounded$start))
  full <- state("opaka_fit")
  expect_identical(full$opt$convergence, 0L)
  expect_length(full$passes, 2L)
})

test_that("trajectory sampling preserves exact ordered reference evaluations", {
  events <- lapply(seq_len(20L), function(i) {
    list(kind = if (i %% 2L) "fn" else "gr", par = i, value = i)
  })
  trajectory <- list(events = events)
  sampled <- benchmark_sample_trajectory(trajectory, per_kind = 3L)
  expect_length(sampled$events, 6L)
  expect_identical(sampled$reference_events, events)
  expect_identical(sampled$events, events[sampled$replay_indices])
  expect_identical(sampled$replay_indices, sort(sampled$replay_indices))
  expect_identical(benchmark_sample_trajectory(sampled, 3L), sampled)
  expect_error(benchmark_sample_trajectory(trajectory, 0), "positive integer")
})

test_that("trajectory inputs cannot silently change and references are never synthesized", {
  path <- tempfile("benchmark-trajectories-")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(path, recursive = TRUE))
  inputs <- list(data = list(), parameters = list(x = 0), map = list())
  expect_error(benchmark_read_trajectory("example", path, inputs), "Missing benchmark trajectory")
  trajectory <- list(inputs = inputs, events = list(list(kind = "fn", par = 0, value = 0)))
  saveRDS(trajectory, file.path(path, "example.rds"))
  expect_identical(benchmark_read_trajectory("example", path, inputs), trajectory)
  expect_error(benchmark_read_trajectory("example", path, list()), "inputs changed")
  trajectory$events[[1]]$par <- NA_real_
  saveRDS(trajectory, file.path(path, "example.rds"))
  expect_error(benchmark_read_trajectory("example", path, inputs), "Invalid benchmark trajectory")
})

test_that("the committed baseline covers every workload and regression metric", {
  # test_path() also resolves inside an R CMD check tarball tree.
  baseline <- readRDS(test_path("_benchmark", "baseline.rds"))
  results <- baseline$results
  recorded <- baseline$metadata$opaka_count_measurement$measured
  expect_identical(recorded$start, 0:7)
  expect_true(all(recorded$convergence == 0L))
  count_rows <- results[results$case == "opaka_fit" &
                          results$metric %in% benchmark_count_metrics(), ]
  expect_equal(count_rows$value,
               unname(vapply(recorded[count_rows$metric], median, numeric(1))))
  cases <- c(
    paste0("opaka_", c("makeadfun", "fn", "gr", "fit", "report", "sdreport")),
    paste0("bet_", c("makeadfun", "fn", "gr", "trajectory", "fit", "sdreport")),
    paste0("io_yft_", c("makeadfun", "fn", "gr", "trajectory", "fit_evals")),
    "opal_model_plain", benchmark_r_side_cases(),
    paste0("opaka_walk_", c("makeadfun", "fn", "gr", "fit", "report", "setup")),
    paste0("io_yft_walk_", c("makeadfun", "fn", "gr", "setup")),
    paste0("bet_walk_", c("makeadfun", "fn", "gr", "fit")),
    paste0("opaka_random_walk_", c("makeadfun", "fn", "gr"))
  )
  expect_setequal(unique(results$case), cases)
  expect_false(anyDuplicated(results[c("case", "metric")]) > 0L)
  expect_true(all(is.finite(results$value) & results$value >= 0))
  for (case in cases) {
    expect_true(all(c("median_seconds", "mem_alloc_bytes", "structural_bytes",
                      "peak_rss_bytes") %in% results$metric[results$case == case]),
                info = case)
  }
  for (case in c("opaka_fit", "bet_fit", "io_yft_fit_evals", "opaka_walk_fit", "bet_walk_fit")) {
    expect_true(all(c("fn_evals", "gr_evals", "iterations") %in%
                      results$metric[results$case == case]), info = case)
  }
  expect_setequal(results$case[results$metric == "instructions"],
                  c("opaka_fn", "opaka_gr", "io_yft_fn", "io_yft_gr", "opaka_walk_fn",
                    "opaka_walk_gr", "io_yft_walk_fn", "io_yft_walk_gr"))
  expect_true(all(c("git_sha", "R", "platform", "packages", "source_md5",
                    "instruction_measurement") %in% names(baseline$metadata)))
  expect_no_error(benchmark_check_baseline(results))
})

test_that("baseline merges require complete instruction artifacts and coverage", {
  baseline <- readRDS(test_path("_benchmark", "baseline.rds"))
  instructions <- list(
    results = baseline$results[baseline$results$metric == "instructions", ],
    metadata = list(git_sha = "instructions"))
  merged <- benchmark_merge_instructions(baseline$results, list(git_sha = "memory"),
                                         instructions, list(md5 = "abc"))
  expect_no_error(benchmark_check_baseline(merged$results))
  expect_identical(merged$metadata$instruction_measurement,
                   list(md5 = "abc", metadata = list(git_sha = "instructions")))
  partial <- instructions
  partial$results <- partial$results[partial$results$case != "io_yft_gr", ]
  expect_error(benchmark_merge_instructions(baseline$results, list(), partial),
               "exactly the cases")
  invalid <- instructions
  invalid$results$value[1] <- 0
  expect_error(benchmark_merge_instructions(baseline$results, list(), invalid),
               "Invalid measured instruction")
  incomplete <- baseline$results[!(baseline$results$case == "io_yft_fit_evals" &
                                     baseline$results$metric == "fn_evals"), ]
  expect_error(benchmark_check_baseline(incomplete), "io_yft_fit_evals fn_evals")
  expect_error(benchmark_check_baseline(
    baseline$results[baseline$results$case != "bet_fit", ]), "bet_fit")
  extra <- rbind(baseline$results, data.frame(case = "unknown", metric = "median_seconds",
                                              value = 1, units = "seconds"))
  expect_error(benchmark_check_baseline(extra), "Unknown baseline case")
})

test_that("A/B provenance records each library's revision, not the harness checkout", {
  record <- function(sha) list(metadata = list(git_sha = sha, git_dirty = character(),
                                               source_md5 = c(a = "1"),
                                               packages = c(opal = "0.1.3")))
  metadata <- benchmark_ab_library_metadata(
    list(base = record("harness"), head = record("harness")),
    c(base = "base-sha", head = "head-sha"))
  expect_identical(names(metadata), c("base", "head"))
  expect_identical(metadata$base$git_sha, "base-sha")
  expect_identical(metadata$head$git_sha, "head-sha")
  expect_identical(metadata$base$harness_checkout$git_sha, "harness")
  expect_null(metadata$base$source_md5)
  expect_identical(metadata$head$packages, c(opal = "0.1.3"))
})

test_that("memory-only baseline refreshes retain instruction provenance", {
  instruction_measurement <- list(artifact = "instructions.rds", md5 = "abc",
                                  metadata = list(git_sha = "instructions"))
  refreshed <- benchmark_retain_instruction_metadata(
    list(git_sha = "memory"), list(instruction_measurement = instruction_measurement), "")
  expect_identical(refreshed$instruction_measurement, instruction_measurement)
  replaced <- benchmark_retain_instruction_metadata(
    list(git_sha = "memory"), list(instruction_measurement = instruction_measurement),
    "new-instructions.rds")
  expect_null(replaced$instruction_measurement)
})

test_that("model performance stays within the explicit measured baseline", {
  skip_if_not_benchmark()
  skip_if(Sys.getenv("OPAL_BENCHMARK_LAYER") %in% c("instructions", "timing-ab"),
          "This layer is handled by its explicit development script.")
  root <- benchmark_root()
  library <- Sys.getenv("OPAL_BENCHMARK_LIBRARY", "")
  if (!nzchar(library)) library <- NULL
  iterations <- as.integer(Sys.getenv("OPAL_BENCHMARK_ITERATIONS", "20"))
  results <- run_benchmarks(library = library, iterations = iterations)
  out <- Sys.getenv("OPAL_BENCHMARK_OUT", file.path(root, "benchmark-out"))
  write_benchmark_results(results, out)
  # Update mode produces reviewable artifacts, never overwrites the baseline.
  if (identical(Sys.getenv("OPAL_BENCHMARK_UPDATE"), "true")) {
    saveRDS(list(results = results, metadata = attr(results, "benchmark_metadata")),
            file.path(out, "baseline.rds"), version = 3)
    expect_true(file.exists(file.path(out, "baseline.rds")))
    return(invisible(NULL))
  }
  path <- file.path(root, "tests/testthat/_benchmark/baseline.rds")
  expect_true(file.exists(path), info = "Explicitly run dev/update-benchmark-baseline.R first.")
  if (!file.exists(path)) return(invisible(NULL))
  comparison <- compare_to_baseline(results, readRDS(path))
  utils::write.csv(results, file.path(out, "measurements.csv"), row.names = FALSE)
  attr(comparison, "benchmark_metadata") <- attr(results, "benchmark_metadata")
  attr(comparison, "idle_hwm_bytes") <- attr(results, "idle_hwm_bytes")
  write_benchmark_results(comparison, out)
  utils::write.csv(comparison, file.path(out, "comparison.csv"), row.names = FALSE)
  failures <- comparison[!comparison$pass, ]
  details <- sprintf("%s %s: %.6g vs baseline %.6g (%+.1f%%; limit +%.1f%%)",
                     failures$case, failures$metric, failures$observed,
                     failures$baseline, 100 * (failures$ratio - 1),
                     100 * failures$limit)
  expect_true(all(comparison$pass), info = paste(details, collapse = "\n"))
})

test_that("A/B runs skip cases whose data sets a library lacks", {
  # On #218 BASE was opal 0.1.1, which has no io_yft_* data sets.
  fake_library <- function(items) {
    library <- tempfile()
    dir.create(file.path(library, "opal", "Meta"), recursive = TRUE)
    dir.create(file.path(library, "opal", "data"))
    writeLines(c("Package: opal", "Version: 0.1.1", "Built: R 4.6.2; ; 2026-12-08; unix"),
               file.path(library, "opal", "DESCRIPTION"))
    saveRDS(cbind(items, items), file.path(library, "opal", "Meta", "data.rds"))
    library
  }
  all_data <- c(benchmark_model_datasets("io_yft"), benchmark_model_datasets("bet"))
  libraries <- c(base = fake_library(benchmark_model_datasets("bet")),
                 head = fake_library(all_data))
  on.exit(unlink(libraries, recursive = TRUE), add = TRUE)
  cases <- c("opaka_fn", "opal_model_plain", "bet_gr", "io_yft_fn", "io_yft_fit_evals")
  skipped <- benchmark_missing_datasets(cases, libraries)
  expect_identical(skipped$case, c("io_yft_fn", "io_yft_fit_evals"))
  expect_identical(skipped$version, c("base", "base"))
  expect_identical(skipped$missing[[1L]], "io_yft_data, io_yft_parameters, io_yft_map")
  libraries[["base"]] <- libraries[["head"]]
  expect_identical(nrow(benchmark_missing_datasets(cases, libraries)), 0L)
  expect_identical(vapply(cases, benchmark_case_model, character(1), USE.NAMES = FALSE),
                   c("opaka", "opaka", "bet", "io_yft", "io_yft"))
})

test_that("the R-side cases are named per model and smoke gates the setup cases", {
  old_cases <- Sys.getenv("OPAL_BENCHMARK_CASES", unset = NA_character_)
  on.exit(if (is.na(old_cases)) Sys.unsetenv("OPAL_BENCHMARK_CASES") else
    Sys.setenv(OPAL_BENCHMARK_CASES = old_cases), add = TRUE)
  Sys.unsetenv("OPAL_BENCHMARK_CASES")
  cases <- benchmark_case_names()
  expect_true(all(c("io_yft_data", "io_yft_config", "io_yft_legacy", "io_yft_setup",
                    "io_yft_build", "opaka_legacy", "opaka_setup", "opaka_build") %in% cases))
  # Opakapaka has no long tables, so no data or config case.
  expect_false(any(c("opaka_data", "opaka_config") %in% cases))
  expect_false(anyDuplicated(cases) > 0L)
  expect_identical(vapply(benchmark_r_side_cases(), benchmark_case_model, character(1),
                          USE.NAMES = FALSE),
                   c(rep("io_yft", 5L), rep("opaka", 3L)))
  smoke <- benchmark_timing_cases("smoke")
  expect_true(all(c("io_yft_setup", "opaka_setup") %in% smoke))
  expect_false(any(c("io_yft_build", "io_yft_config", "opaka_legacy") %in% smoke))
  # What each case calls, listed (the table is also the harness's own
  # source: the inputs load exactly these data sets).
  expected <- list(
    io_yft_data = list(c("opal_data"), "io_yft_obs"),
    io_yft_config = list(c("opal_config", "biology"), "io_yft_obs"),
    io_yft_legacy = list("opal_from_legacy",
                         c("io_yft_data", "io_yft_parameters", "io_yft_map")),
    io_yft_setup = list(c("opal_config", "biology", "opal_setup"), "io_yft_obs"),
    io_yft_build = list(c("opal_config", "biology", "opal_setup", "opal_obj"), "io_yft_obs"),
    opaka_legacy = list(c("opaka_quickstart_inputs", "opal_from_legacy"), character()),
    opaka_setup = list(c("opaka_quickstart_inputs", "opal_from_legacy", "opal_setup"),
                       character()),
    opaka_build = list(c("opaka_quickstart_inputs", "opal_from_legacy", "opal_setup",
                         "opal_obj"), character()))
  for (case in names(expected)) {
    expect_identical(benchmark_case_exports(case), expected[[case]][[1L]], info = case)
    expect_identical(benchmark_case_datasets(case), expected[[case]][[2L]], info = case)
  }
  expect_identical(benchmark_case_exports("opaka_fn"), character())
  expect_identical(benchmark_case_datasets("io_yft_fn"), benchmark_model_datasets("io_yft"))
  expect_identical(benchmark_single_run_cases(), c("io_yft_setup", "io_yft_walk_setup"))
  # Setup split: NA without the internal adapter, never a failure.
  expect_identical(unname(benchmark_setup_split(NULL, 1)), c(NA_real_, NA_real_))
  # Validation is the median of each kept iteration's total minus its adapter
  # (not the difference of medians); the last n calls are the timed ones
  # (earlier: warm-up and probe).
  log <- new.env()
  log$adapter <- c(9, 8, 1, 5, 6)
  log$total <- c(20, 18, 10, 12, 30)
  split <- benchmark_setup_split(list(log = log), n = 3L)
  expect_equal(unname(split), c(5, 9))
  expect_false(median(c(10, 12, 30)) - median(c(1, 5, 6)) == 9)
  # An iteration with a collection is left out, as in bench's median.
  split <- benchmark_setup_split(list(log = log), n = 3L, keep = c(TRUE, FALSE, TRUE))
  expect_equal(unname(split), c(3.5, 16.5))
  # When every iteration had a collection, bench does not filter: all count.
  all_gc <- benchmark_setup_split(list(log = log), n = 3L, keep = rep(FALSE, 3L))
  expect_equal(unname(all_gc), unname(benchmark_setup_split(list(log = log), n = 3L)))
  # A noisy iteration whose adapter exceeds its total counts as 0, not negative.
  noisy <- new.env()
  noisy$adapter <- c(5, 1)
  noisy$total <- c(4, 3)
  expect_equal(unname(benchmark_setup_split(list(log = noisy), n = 2L))[2L], 1)
  # Short logs (the traced function never ran) are not comparable.
  expect_identical(unname(benchmark_setup_split(list(log = log), n = 9L)),
                   c(NA_real_, NA_real_))
})

test_that("the iterations bench kept are the ones without a collection", {
  gc <- function(...) data.frame(level0 = c(...), level1 = 0L, level2 = 0L)
  measured <- list(time = list(c(1, 2, 3)), gc = list(gc(0L, 1L, 0L)))
  kept <- benchmark_kept_iterations(measured)
  expect_identical(kept$n, 3L)
  expect_identical(kept$keep, c(TRUE, FALSE, TRUE))
  measured$gc <- list(data.frame(level0 = 0L, level1 = c(0L, 0L, 2L), level2 = c(0L, 1L, 0L)))
  expect_identical(benchmark_kept_iterations(measured)$keep, c(TRUE, FALSE, FALSE))
  # Every iteration collected: bench does not filter, so the split uses all.
  measured$gc <- list(gc(1L, 2L, 1L))
  expect_false(any(benchmark_kept_iterations(measured)$keep))
  expect_equal(unname(benchmark_setup_split(
    list(log = list2env(list(adapter = c(1, 2, 4), total = c(3, 6, 9)))), kept$n,
    benchmark_kept_iterations(measured)$keep)), c(2, 4))
  # bench ran unfiltered (the R-side cases): every iteration counts.
  expect_identical(benchmark_kept_iterations(
    list(time = list(1:3), gc = list(gc(1L, 0L, 1L))), filtered = FALSE)$keep, rep(TRUE, 3L))
  # No usable gc table: all iterations count.
  expect_identical(benchmark_kept_iterations(list(time = list(1:2), gc = list(NULL)))$keep,
                   c(TRUE, TRUE))
})

test_that("the A/B comparison drops only unmeasurable split and R-side allocation rows", {
  expect_true(benchmark_ab_skips_metric("opaka_setup", "adapter_seconds", NA_real_, 0.1))
  expect_true(benchmark_ab_skips_metric("io_yft_setup", "validation_seconds", 1, NA_real_))
  expect_true(benchmark_ab_skips_metric("io_yft_setup", "mem_alloc_bytes", NA_real_, NA_real_))
  # Measured on both sides: compared.
  expect_false(benchmark_ab_skips_metric("opaka_setup", "adapter_seconds", 0.1, 0.1))
  # Any other NA is an error, not a skip.
  expect_false(benchmark_ab_skips_metric("opaka_setup", "median_seconds", NA_real_, 1))
  expect_false(benchmark_ab_skips_metric("opaka_fn", "mem_alloc_bytes", NA_real_, 1))
})

# Mocks of the opal functions the R-side operations call, with a call log.
mock_r_side_opal <- function(env = parent.frame()) {
  calls <- new.env()
  calls$log <- character()
  note <- function(name, value) {
    force(name)
    function(...) {
      calls$log <- c(calls$log, name)
      value
    }
  }
  testthat::local_mocked_bindings(
    biology = note("biology", structure(list(), class = "opal_biology")),
    opal_data = note("opal_data", structure(list(), class = "opal_data")),
    opal_from_legacy = note("opal_from_legacy", structure(list(), class = "opal_config")),
    opal_config = function(data, ..., biology = NULL) {
      calls$log <- c(calls$log, "opal_config")
      force(biology)
      structure(list(), class = "opal_config")
    },
    opal_setup = note("opal_setup", structure(list(), class = "opal_setup")),
    opal_obj = note("opal_obj", structure(list(), class = "opal_obj")),
    opaka_quickstart_inputs = function() list(data = list(), parameters = list(), map = list()),
    .package = "opal", .env = env)
  calls
  # The long tables are not the contract under test: skip loading them.
  testthat::local_mocked_bindings(
    data = function(..., list = character(), envir = parent.frame()) {
      for (name in list) assign(name, list(), envir = envir)
      invisible(list)
    }, .package = "utils", .env = env)
  calls
}

test_that("only the operations that use biology() call it", {
  calls <- mock_r_side_opal()
  # operation -> the opal calls made while building it, and while running it.
  for (op in c("data", "legacy")) {
    run <- benchmark_r_side_operation("io_yft", op)
    expect_false("biology" %in% calls$log, info = op)
    run()
    expect_false("biology" %in% calls$log, info = op)
    calls$log <- character()
  }
  run <- benchmark_r_side_operation("io_yft", "config")
  expect_identical(calls$log, character())
  run()
  expect_identical(calls$log, c("opal_config", "biology"))
  calls$log <- character()
  run <- benchmark_r_side_operation("io_yft", "setup")
  expect_identical(calls$log, c("opal_config", "biology"))
  run()
  expect_identical(calls$log, c("opal_config", "biology", "opal_setup"))
  calls$log <- character()
  run <- benchmark_r_side_operation("io_yft", "build")
  expect_identical(calls$log, c("opal_config", "biology", "opal_setup"))
  run()
  expect_identical(calls$log, c("opal_config", "biology", "opal_setup", "opal_obj"))
  # Opakapaka goes through the legacy conversion and never needs biology().
  for (op in c("legacy", "setup", "build")) {
    calls$log <- character()
    benchmark_r_side_operation("opaka", op)()
    expect_false("biology" %in% calls$log, info = op)
    expect_true("opal_from_legacy" %in% calls$log, info = op)
  }
})

test_that("the adapter trace records both timings and restores both bindings", {
  ns <- asNamespace("opal")
  testthat::local_mocked_bindings(
    .opal_setup_inputs = function(cfg, ...) "inputs",
    opal_setup = function(cfg) get(".opal_setup_inputs", envir = ns)(cfg),
    .package = "opal")
  traced <- function(name) inherits(get(name, envir = ns), "functionWithTrace")
  expect_false(traced("opal_setup") || traced(".opal_setup_inputs"))
  trace <- benchmark_trace_adapter()
  expect_true(traced("opal_setup") && traced(".opal_setup_inputs"))
  expect_identical(get("opal_setup", envir = ns)(NULL), "inputs")
  get("opal_setup", envir = ns)(NULL)
  expect_length(trace$log$adapter, 2L)
  expect_length(trace$log$total, 2L)
  expect_true(all(trace$log$total >= trace$log$adapter))
  trace$stop()
  expect_false(traced("opal_setup") || traced(".opal_setup_inputs"))
  trace$stop()  # idempotent
  expect_false(traced("opal_setup") || traced(".opal_setup_inputs"))
})

test_that("a library without the internal adapter is not traced", {
  # A renamed or removed adapter: no trace, so no split rows.
  expect_null(benchmark_trace_adapter(new.env()))
})

# Runs benchmark_child() on a fake case with its heavy parts mocked, and
# returns what it did: runs of the case, and the arguments given to bench::mark().
benchmark_child_layers <- function(case, layer, trace = NULL, run = NULL, mock_gc = TRUE) {
  runs <- 0L
  marks <- list()
  old <- Sys.getenv("OPAL_BENCHMARK_LAYER", unset = NA_character_)
  if (is.na(layer)) Sys.unsetenv("OPAL_BENCHMARK_LAYER") else
    Sys.setenv(OPAL_BENCHMARK_LAYER = layer)
  on.exit(if (is.na(old)) Sys.unsetenv("OPAL_BENCHMARK_LAYER") else
    Sys.setenv(OPAL_BENCHMARK_LAYER = old))
  fake_run <- function() {
    runs <<- runs + 1L
    structure(list(), class = "fake")
  }
  if (!is.null(run)) fake_run <- run
  attr(fake_run, "benchmark_state") <- function() list(obj = NULL, fit = NULL, inputs = NULL)
  # benchmark_operation() lives in the helper environment, which
  # local_mocked_bindings() does not reach: swap it by hand.
  helper_env <- environment(benchmark_child)
  original <- get("benchmark_operation", envir = helper_env)
  assign("benchmark_operation", function(case, ...) fake_run, envir = helper_env)
  # The collections of benchmark_child() are slow in a large test session.
  # The mock returns an empty heap, which peak_heap_bytes is measured above.
  if (mock_gc) {
    assign("gc", function(...) {
      invisible(matrix(0, 2L, 2L, dimnames = list(c("Ncells", "Vcells"),
                                                  c("used", "max used"))))
    }, envir = helper_env)
  }
  on.exit({
    assign("benchmark_operation", original, envir = helper_env)
    if (mock_gc) rm("gc", envir = helper_env)
  }, add = TRUE)
  if (!is.null(trace)) {
    original_trace <- get("benchmark_trace_adapter", envir = helper_env)
    assign("benchmark_trace_adapter", trace, envir = helper_env)
    on.exit(assign("benchmark_trace_adapter", original_trace, envir = helper_env), add = TRUE)
  }
  testthat::local_mocked_bindings(
    mark = function(expr, ..., iterations = NULL, memory = TRUE, filter_gc = TRUE) {
      force(expr)
      marks[[length(marks) + 1L]] <<- list(iterations = iterations, memory = memory,
                                           filter_gc = filter_gc)
      data.frame(median = 1, mem_alloc = if (memory) 1 else NA_real_,
                 time = I(list(1)), gc = I(list(NULL)))
    }, .package = "bench")
  result <- benchmark_child(case, NULL, 20L)
  list(runs = runs, mark = marks[[1L]], result = result)
}

test_that("benchmark_child() skips the allocation probe and the io_yft_setup warm-up only in timing-ab", {
  skip_if_not_installed("bench")
  # Memory layer: the probe and the warm-up run, bench's gc filter off for R-side cases.
  out <- benchmark_child_layers("io_yft_setup", "memory")
  expect_true(out$mark$memory)
  expect_identical(out$runs, 2L)
  expect_false(out$mark$filter_gc)
  expect_false(is.na(out$result$value[out$result$metric == "mem_alloc_bytes"]))
  # Split rows exist when the adapter was traced.
  expect_true(all(benchmark_split_metrics() %in% out$result$metric))
  # timing-ab: no probe, and no warm-up for the one-run case.
  out <- benchmark_child_layers("io_yft_setup", "timing-ab")
  expect_false(out$mark$memory)
  expect_identical(out$runs, 1L)
  expect_true(is.na(out$result$value[out$result$metric == "mem_alloc_bytes"]))
  # Other R-side cases keep their warm-up but skip the probe.
  out <- benchmark_child_layers("opaka_setup", "timing-ab")
  expect_false(out$mark$memory)
  expect_identical(out$runs, 2L)
  expect_identical(out$mark$iterations, 3L)
  # Engine cases are untouched by the layer, and keep bench's gc filter.
  out <- benchmark_child_layers("opaka_fn", "timing-ab")
  expect_true(out$mark$memory)
  expect_true(out$mark$filter_gc)
  expect_identical(out$runs, 2L)
  # No adapter (renamed): no split rows.
  out <- benchmark_child_layers("opaka_setup", "memory", trace = function() NULL)
  expect_false(any(benchmark_split_metrics() %in% out$result$metric))
  # The adapter trace is removed after the case, also for setup cases.
  expect_false(inherits(get("opal_setup", envir = asNamespace("opal")), "functionWithTrace"))
})

test_that("only the R-only cases record the R heap, in timing-ab", {
  skip_if_not_installed("bench")
  has_heap <- function(case, layer) {
    "peak_heap_bytes" %in% benchmark_child_layers(case, layer)$result$metric
  }
  expect_true(has_heap("opaka_setup", "timing-ab"))
  expect_true(has_heap("io_yft_setup", "timing-ab"))
  expect_false(has_heap("opaka_setup", "memory"))
  expect_false(has_heap("opaka_fn", "timing-ab"))
})

test_that("the R heap excludes what was used before the measured runs", {
  skip_if_not_installed("bench")
  # 100 MiB in the warm-up run only; 20 MiB in the measured run.
  calls <- 0L
  run <- function() {
    calls <<- calls + 1L
    x <- numeric((if (calls == 1L) 100 else 20) * 1024^2 / 8)
    length(x)
  }
  result <- benchmark_child_layers("opaka_setup", "timing-ab", run = run,
                                   mock_gc = FALSE)$result
  heap <- result$value[result$metric == "peak_heap_bytes"]
  expect_gt(heap, 19 * 1024^2)
  expect_lt(heap, 60 * 1024^2)
})

test_that("the R heap is counted in cells above those in use", {
  usage <- function(used, max_used) {
    matrix(c(used, max_used), 2L, 2L,
           dimnames = list(c("Ncells", "Vcells"), c("used", "max used")))
  }
  ncell <- if (.Machine$sizeof.pointer == 8L) 56 else 28
  expect_identical(benchmark_peak_heap(usage(c(1, 2), c(1, 2)), usage(c(9, 9), c(4, 7))),
                   3 * ncell + 5 * 8)
  expect_identical(benchmark_peak_heap(usage(c(9, 9), c(9, 9)), usage(c(1, 1), c(1, 1))), 0)
  # A rise below 5 MiB passes, one above it gates at the tolerance.
  heap <- function(mib) {
    data.frame(case = "opaka_setup", metric = "peak_heap_bytes",
               value = mib * 1024^2, units = "bytes")
  }
  passes <- function(mib) compare_to_baseline(heap(mib), heap(20), same_runner = TRUE)$pass
  expect_true(passes(24.9))
  expect_false(passes(25.1))
})

test_that("the A/B script fails an R-only case on memory only when both measures rise", {
  skip_if_not_installed("callr")
  root <- benchmark_root()
  runner <- file.path(root, "dev", "run-benchmark-ab.R")
  skip_if_not(file.exists(runner))
  # A checkout whose harness takes its measurements from the library's name.
  fake <- tempfile()
  on.exit(unlink(fake, recursive = TRUE))
  for (dir in c("tests/testthat", "base", "head", "out")) {
    dir.create(file.path(fake, dir), recursive = TRUE)
  }
  real <- file.path(root, "tests", "testthat", c("helper-benchmark.R", "helper-performance.R"))
  file.copy(real[2L], file.path(fake, "tests", "testthat"))
  writeLines(c(
    sprintf("source(%s)", deparse1(real[1L])),
    "benchmark_missing_datasets <- function(...) {",
    "  data.frame(case = character(), version = character(), missing = character())",
    "}",
    "run_benchmarks <- function(cases, library, ...) {",
    "  head <- basename(library) == 'head'",
    "  x <- data.frame(case = cases,",
    "    metric = c('median_seconds', 'peak_rss_bytes', 'peak_heap_bytes'),",
    "    value = c(1, if (head) as.numeric(Sys.getenv('FAKE_HEAD_RSS')) else 100,",
    "              if (head) as.numeric(Sys.getenv('FAKE_HEAD_HEAP')) else 100) *",
    "      c(1, 1024^2, 1024^2),",
    "    units = c('seconds', 'bytes', 'bytes'))",
    "  attr(x, 'benchmark_idle') <- list(hwm = 0, metadata = list(",
    "    timestamp_utc = 'unit test', git_sha = 'harness'))",
    "  x",
    "}"), file.path(fake, "tests", "testthat", "helper-benchmark.R"))
  ab <- function(head_rss, head_heap, accepted = "false") {
    callr::r(function(runner) {
      warnings <- character()
      results <- withCallingHandlers({
        source(runner, local = TRUE)
        benchmark_ab_main()
      }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      list(results = results, warnings = warnings)
    }, args = list(runner), libpath = .libPaths(), env = c(
      callr::rcmd_safe_env(), OPAL_BENCHMARK_ROOT = fake, OPAL_BENCHMARK_CASES = "opaka_setup",
      OPAL_BENCHMARK_BASE_LIBRARY = file.path(fake, "base"),
      OPAL_BENCHMARK_HEAD_LIBRARY = file.path(fake, "head"),
      OPAL_BENCHMARK_OUT = file.path(fake, "out"), OPAL_BENCHMARK_ROUNDS = "5",
      OPAL_BENCHMARK_TIMING_PROFILE = "full", OPAL_BENCHMARK_TOL = "0.10",
      OPAL_BENCHMARK_ACCEPTED = accepted, FAKE_HEAD_RSS = head_rss, FAKE_HEAD_HEAP = head_heap))
  }
  memory <- function(out) {
    out$results[out$results$metric %in% c("peak_rss_bytes", "peak_heap_bytes"), ]
  }
  out <- ab("100", "100")
  expect_true(all(memory(out)$pass & memory(out)$enforced))
  expect_false(any(grepl("reported, not gated", out$warnings)))
  # One measure over: both rows are reported, not gated, and the warning names it.
  for (over in c("peak_rss_bytes", "peak_heap_bytes")) {
    out <- if (over == "peak_rss_bytes") ab("200", "100") else ab("100", "130")
    rows <- memory(out)
    expect_identical(rows$pass, rows$metric != over)
    expect_false(any(rows$enforced))
    expect_match(out$warnings, paste0("opaka_setup: ", over, " rose"), all = FALSE)
  }
  expect_error(ab("200", "130"), "peak_rss_bytes.*peak_heap_bytes")
  # The maintainer's label still waives it.
  expect_match(ab("200", "130", accepted = "true")$warnings,
               "Maintainer accepted performance regression", all = FALSE)
})

test_that("an R-only case fails on memory only when RSS and heap both rise", {
  mib <- function(rss, heap) c(peak_rss_bytes = rss, peak_heap_bytes = heap) * 1024^2
  rule <- function(head, base = mib(100, 100)) benchmark_memory_rule(base, head, 0.10)
  over <- function(x) unname(x$over)
  # The four combinations: only "both" leaves two failing rows that gate.
  neither <- rule(mib(109, 109))
  expect_identical(over(neither), c(FALSE, FALSE))
  expect_true(neither$enforced)
  expect_null(neither$warning)
  both <- rule(mib(120, 130))
  expect_identical(over(both), c(TRUE, TRUE))
  expect_true(both$enforced)
  expect_null(both$warning)
  rss <- rule(mib(120, 100))
  expect_identical(over(rss), c(TRUE, FALSE))
  expect_false(rss$enforced)
  expect_match(rss$warning,
               "peak_rss_bytes rose \\+20.0% \\(20.0 MiB.*peak_heap_bytes did not")
  heap <- rule(mib(100, 130))
  expect_identical(over(heap), c(FALSE, TRUE))
  expect_false(heap$enforced)
  expect_match(heap$warning, "peak_heap_bytes rose \\+30.0%.*peak_rss_bytes did not")
  # Each measure needs 5 MiB as well as the tolerance.
  expect_identical(over(rule(mib(24.9, 25.1), mib(20, 20))), c(FALSE, TRUE))
  expect_identical(over(rule(mib(25.1, 24.9), mib(20, 20))), c(TRUE, FALSE))
  # A missing value on either side stops instead of passing.
  for (bad in list(mib(NA, 100), mib(100, NA), mib(100, 100)[1L], mib(100, 100)[2L],
                   mib(100, 100)[0L])) {
    expect_error(rule(bad), "needs peak_rss_bytes and peak_heap_bytes")
    expect_error(rule(mib(100, 100), base = bad), "needs peak_rss_bytes and peak_heap_bytes")
  }
})

test_that("A/B rounds: io_yft_setup alone gets more", {
  expect_identical(benchmark_case_rounds("io_yft_setup", 5L), 7L)
  expect_identical(benchmark_case_rounds("io_yft_setup", 10L), 10L)
  expect_identical(benchmark_case_rounds("opaka_setup", 5L), 5L)
  expect_identical(benchmark_case_rounds("io_yft_fn", 5L), 5L)
})

test_that("a library whose adapter was renamed is visible through the baseline tools", {
  baseline <- readRDS(test_path("_benchmark", "baseline.rds"))$results
  # The HEAD run measured opaka_setup without the split rows.
  observed <- baseline[baseline$case == "opaka_setup" &
                         !baseline$metric %in% benchmark_split_metrics(), ]
  expect_message(comparison <- compare_to_baseline(observed, baseline), "Not measured")
  expect_true(all(comparison$pass))
  expect_setequal(attr(comparison, "not_comparable"),
                  paste("opaka_setup", benchmark_split_metrics()))
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  write_benchmark_results(comparison, out)
  expect_match(paste(readLines(file.path(out, "summary.md")), collapse = "\n"),
               "Not comparable.*opaka_setup adapter_seconds")
  # A baseline without the split rows, or with NA ones, is still complete.
  without <- baseline[!baseline$metric %in% benchmark_split_metrics(), ]
  expect_no_error(benchmark_check_baseline(without))
  na_split <- baseline
  na_split$value[na_split$metric %in% benchmark_split_metrics()] <- NA_real_
  expect_no_error(benchmark_check_baseline(na_split))
  # Other missing or non-finite rows are not.
  broken <- baseline
  broken$value[1L] <- NA_real_
  expect_error(benchmark_check_baseline(broken), "finite")
  expect_error(benchmark_check_baseline(baseline[baseline$metric != "peak_rss_bytes", ]),
               "missing")
  # The A/B runner drops a split row one side lacks, and warns elsewhere.
  expect_true(benchmark_ab_skips_metric("opaka_setup", "adapter_seconds", 0.1, numeric()))
  expect_true(benchmark_ab_skips_metric("opaka_setup", "validation_seconds", numeric(), 0.1))
  expect_false(benchmark_ab_skips_metric("opaka_setup", "median_seconds", 0.1, numeric()))
})

test_that("a split metric without an adapter timing is recorded, not failed", {
  base <- data.frame(case = "opaka_setup",
                     metric = c("median_seconds", "adapter_seconds", "validation_seconds"),
                     value = c(0.2, 0.087, 0.15), units = "seconds")
  observed <- base
  observed$value[2:3] <- NA_real_
  expect_message(comparison <- compare_to_baseline(observed, base), "Not comparable")
  expect_true(all(comparison$pass))
  expect_identical(attr(comparison, "not_comparable"),
                   c("opaka_setup adapter_seconds", "opaka_setup validation_seconds"))
  # Other NA values still fail, and a measured split is compared as recorded.
  observed$value[1L] <- NA_real_
  expect_false(suppressMessages(compare_to_baseline(observed, base))$pass[1L])
  out <- tempfile()
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  write_benchmark_results(comparison, out)
  expect_match(paste(readLines(file.path(out, "summary.md")), collapse = "\n"),
               "Not comparable.*opaka_setup adapter_seconds")
})

test_that("A/B runs skip R-side cases whose functions a library lacks", {
  # A BASE before opal_setup() existed (0.2.1) exports neither it nor opal_data().
  fake_library <- function(exports, items) {
    library <- tempfile()
    dir.create(file.path(library, "opal", "Meta"), recursive = TRUE)
    dir.create(file.path(library, "opal", "data"))
    writeLines(c("Package: opal", "Version: 0.2.1", "Built: R 4.6.2; ; 2026-12-08; unix"),
               file.path(library, "opal", "DESCRIPTION"))
    writeLines(c("S3method(print,opal_obj)", paste0("export(", exports, ")")),
               file.path(library, "opal", "NAMESPACE"))
    saveRDS(cbind(items, items), file.path(library, "opal", "Meta", "data.rds"))
    library
  }
  data_sets <- c(benchmark_case_datasets("io_yft_data"), benchmark_model_datasets("bet"))
  old <- c("opal_obj", "opal_from_legacy", "opaka_quickstart_inputs")
  new <- c(old, "opal_setup", "opal_config", "opal_data", "biology")
  libraries <- c(base = fake_library(old, data_sets), head = fake_library(new, data_sets))
  on.exit(unlink(libraries, recursive = TRUE), add = TRUE)
  expect_identical(benchmark_library_exports(libraries[["head"]]), new)
  cases <- c("opaka_fn", "opaka_legacy", "opaka_setup", "io_yft_data", "io_yft_build")
  skipped <- benchmark_missing_datasets(cases, libraries)
  expect_identical(skipped$case, c("opaka_setup", "io_yft_data", "io_yft_build"))
  expect_true(all(skipped$version == "base"))
  expect_identical(skipped$missing[[1L]], "opal_setup")
  expect_identical(skipped$missing[[2L]], "opal_data")
  expect_identical(skipped$missing[[3L]],
                   "opal_config, biology, opal_setup")
  # Only BASE may lack them: the same rows pass for BASE and stop for HEAD.
  expect_identical(benchmark_base_skips(skipped), skipped)
  swapped <- benchmark_missing_datasets(cases, libraries[c("head", "base")] |>
                                          stats::setNames(c("base", "head")))
  expect_true(all(swapped$version == "head"))
  expect_error(benchmark_base_skips(swapped), "HEAD library lacks.*opaka_setup \\(opal_setup\\)")
  # A HEAD that lost a data set stops too, not only a missing export.
  no_data <- fake_library(new, benchmark_model_datasets("bet"))
  on.exit(unlink(no_data, recursive = TRUE), add = TRUE)
  lost <- benchmark_missing_datasets("io_yft_data", c(base = libraries[["head"]], head = no_data))
  expect_error(benchmark_base_skips(lost), "io_yft_obs")
  libraries[["base"]] <- libraries[["head"]]
  expect_identical(nrow(benchmark_missing_datasets(cases, libraries)), 0L)
})

test_that("a BASE with opal_from_legacy but no biology skips only the biology cases", {
  fake <- function(exports) {
    library <- tempfile()
    dir.create(file.path(library, "opal", "Meta"), recursive = TRUE)
    dir.create(file.path(library, "opal", "data"))
    writeLines(c("Package: opal", "Version: 0.2.1", "Built: R 4.6.2; ; 2026-12-08; unix"),
               file.path(library, "opal", "DESCRIPTION"))
    writeLines(paste0("export(", exports, ")"), file.path(library, "opal", "NAMESPACE"))
    items <- unique(unlist(lapply(benchmark_r_side_cases(), benchmark_case_datasets)))
    saveRDS(cbind(items, items), file.path(library, "opal", "Meta", "data.rds"))
    library
  }
  libraries <- c(base = fake(c("opal_data", "opal_from_legacy", "opal_obj", "opal_config",
                               "opaka_quickstart_inputs")),
                 head = fake(c("opal_data", "opal_from_legacy", "opal_obj", "opal_config",
                               "opaka_quickstart_inputs", "biology", "opal_setup")))
  on.exit(unlink(libraries, recursive = TRUE), add = TRUE)
  skipped <- benchmark_missing_datasets(benchmark_r_side_cases(), libraries)
  # io_yft_data and io_yft_legacy do not call biology(): they stay compared.
  expect_false(any(c("io_yft_data", "io_yft_legacy", "opaka_legacy") %in% skipped$case))
  expect_true(all(c("io_yft_config", "io_yft_setup", "io_yft_build") %in% skipped$case))
})

test_that("a baseline update by a subset of cases keeps the top-level metadata", {
  previous <- list(git_sha = "full", iterations = 20L,
                   measurement_runs = list(list(git_sha = "older")))
  run <- list(git_sha = "subset", iterations = 5L, cases = "io_yft_setup")
  kept <- benchmark_updated_metadata(previous, run, subset = TRUE)
  expect_identical(kept$git_sha, "full")
  expect_identical(kept$iterations, 20L)
  expect_identical(vapply(kept$measurement_runs, `[[`, "", "git_sha"),
                   c("older", "subset"))
  replaced <- benchmark_updated_metadata(previous, run, subset = FALSE)
  expect_identical(replaced$git_sha, "subset")
  expect_identical(vapply(replaced$measurement_runs, `[[`, "", "git_sha"),
                   c("older", "subset"))
  # An NA or empty run URL is not provenance; an absent workflow is fine.
  for (bad in list(NA_character_, "", character(), NULL)) {
    guarded <- benchmark_updated_metadata(
      list(git_sha = "full", hosted_artifacts = "run-1"),
      list(git_sha = "subset", workflow = list(run_url = bad)), subset = TRUE)
    expect_identical(guarded$hosted_artifacts, "run-1")
  }
  # A subset run that includes opaka_fit replaces the recorded Opakapaka starts.
  starts <- benchmark_updated_metadata(
    list(git_sha = "full", opaka_count_measurement = list(measured = "old")),
    list(git_sha = "subset", cases = c("opaka_fit", "io_yft_setup"),
         workflow = list(run_url = "run-3"),
         opaka_count_measurement = list(measured = "new")), subset = TRUE)
  expect_identical(starts$opaka_count_measurement$measured, "new")
  expect_identical(starts$git_sha, "full")
  other <- benchmark_updated_metadata(
    list(git_sha = "full", opaka_count_measurement = list(measured = "old")),
    list(git_sha = "subset", cases = "io_yft_setup", workflow = list(run_url = "run-3")),
    subset = TRUE)
  expect_identical(other$opaka_count_measurement$measured, "old")
  # A subset run's hosted run joins the baseline's provenance.
  hosted <- benchmark_updated_metadata(
    list(git_sha = "full", hosted_artifacts = "run-1"),
    list(git_sha = "subset", workflow = list(run_url = "run-2")), subset = TRUE)
  expect_identical(hosted$hosted_artifacts, c("run-1", "run-2"))
  # A refresh without the full IO yellowfin fits is still a full refresh.
  old <- Sys.getenv("OPAL_BENCHMARK_FULL_FITS", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("OPAL_BENCHMARK_FULL_FITS") else
    Sys.setenv(OPAL_BENCHMARK_FULL_FITS = old), add = TRUE)
  Sys.setenv(OPAL_BENCHMARK_FULL_FITS = "false")
  expect_false("io_yft_fit_evals" %in% benchmark_full_case_set())
  Sys.setenv(OPAL_BENCHMARK_FULL_FITS = "true")
  expect_setequal(benchmark_full_case_set(), benchmark_case_names())
  # A first run has no history; a baseline without one starts it from itself.
  first <- benchmark_updated_metadata(NULL, run, TRUE)
  expect_identical(first[setdiff(names(first), "measurement_runs")], run)
  expect_identical(first$measurement_runs, list(run))
  fresh <- benchmark_updated_metadata(list(git_sha = "full"), run, TRUE)
  expect_identical(vapply(fresh$measurement_runs, `[[`, "", "git_sha"), c("full", "subset"))
})

test_that("the baseline script leaves out the R-side cases and refuses them by name", {
  old <- Sys.getenv("OPAL_BENCHMARK_CASES", unset = NA_character_)
  on.exit(if (is.na(old)) Sys.unsetenv("OPAL_BENCHMARK_CASES") else
    Sys.setenv(OPAL_BENCHMARK_CASES = old), add = TRUE)
  Sys.unsetenv("OPAL_BENCHMARK_CASES")
  full <- Sys.getenv("OPAL_BENCHMARK_FULL_FITS", unset = NA_character_)
  on.exit(if (is.na(full)) Sys.unsetenv("OPAL_BENCHMARK_FULL_FITS") else
    Sys.setenv(OPAL_BENCHMARK_FULL_FITS = full), add = TRUE)
  Sys.setenv(OPAL_BENCHMARK_FULL_FITS = "true")
  expect_message(cases <- benchmark_script_cases(), "leaves out the R-side cases")
  expect_false(any(benchmark_r_side_cases() %in% cases))
  expect_true(all(c("opaka_fn", "io_yft_fit_evals") %in% cases))
  Sys.setenv(OPAL_BENCHMARK_CASES = "opaka_fn,io_yft_setup")
  expect_error(benchmark_script_cases(), "memory job in update mode")
  Sys.setenv(OPAL_BENCHMARK_CASES = "opaka_fn,bet_fn")
  expect_identical(benchmark_script_cases(), c("opaka_fn", "bet_fn"))
})

test_that("a baseline update names the CPU models of the runs it combines", {
  previous <- list(git_sha = "full", cpu = "model name\t: AMD EPYC",
                   measurement_runs = list(list(git_sha = "older", cpu = "model name\t: AMD EPYC")))
  run <- list(git_sha = "subset", cpu = "model name\t: Intel Xeon", cases = "io_yft_setup")
  kept <- benchmark_updated_metadata(previous, run, subset = TRUE)
  expect_identical(kept$cpu, "model name\t: AMD EPYC")
  expect_identical(kept$cpu_models, c("model name\t: AMD EPYC", "model name\t: Intel Xeon"))
  # Runs that did not record a CPU leave no entry.
  none <- benchmark_updated_metadata(list(git_sha = "full"), list(git_sha = "subset"), subset = TRUE)
  expect_null(none$cpu_models)
})
