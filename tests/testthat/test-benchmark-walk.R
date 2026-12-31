# The benchmark cases of the engine "event_walk" (#301): they run that engine, on the models of
# the 0.2.0 cases, and a library without it skips them.

test_that("a case of the new engine reads the inputs of its 0.2.0 case", {
  cases <- benchmark_walk_cases()
  expect_length(cases, 17L)
  expect_true(all(benchmark_is_walk(cases)))
  expect_false(any(benchmark_is_walk(setdiff(benchmark_case_names(), cases))))
  models <- vapply(cases, benchmark_case_model, character(1))
  expect_identical(unname(models[c("opaka_walk_fn", "opaka_random_walk_gr", "io_yft_walk_setup",
                                   "bet_walk_fit")]), c("opaka", "opaka", "io_yft", "bet"))
  expect_identical(benchmark_case_datasets("bet_walk_gr"), benchmark_case_datasets("bet_gr"))
  expect_identical(benchmark_case_datasets("io_yft_walk_setup"), "io_yft_obs")
  expect_identical(benchmark_case_exports("io_yft_walk_setup"),
                   benchmark_case_exports("io_yft_setup"))
  expect_true(all(benchmark_is_r_side(c("opaka_walk_setup", "io_yft_walk_setup"))))
  expect_false(benchmark_is_r_side("opaka_walk_makeadfun"))
})

test_that("the cases run the new engine, with the values of the 0.2.0 engine", {
  gr <- benchmark_operation("opaka_walk_gr")
  obj <- attr(gr, "benchmark_state")()$obj
  old <- benchmark_objective(benchmark_inputs("opaka"))
  # Both engines on the same model, at the same start.
  expect_equal(as.numeric(obj$fn(obj$par)), as.numeric(old$fn(old$par)), tolerance = 1e-10)
  expect_equal(sort(as.numeric(gr())), sort(as.numeric(old$gr(old$par))), tolerance = 1e-6)
  expect_identical(length(obj$env$random), 0L)
  expect_true("rdev_est" %in% names(obj$par))
  # Not a value kept from the last call.
  before <- obj$env$last.par
  gr()
  expect_false(identical(obj$env$last.par, before))
  # A new tape at each call, not the one that opal keeps.
  build <- benchmark_operation("opaka_walk_makeadfun")
  first <- build()
  expect_false(identical(first$env, build()$env))
  expect_named(benchmark_operation("opaka_walk_report")(),
               names(opal_report(benchmark_walk_object("opaka_walk"))))
})

test_that("set-up cases of the new engine set up the new engine", {
  expect_identical(benchmark_operation("opaka_walk_setup")()$engine, "event_walk")
  expect_identical(benchmark_operation("opaka_setup")()$engine, "0.2.0")
})

test_that("the case with random effects has them, and optimises them at each call", {
  fn <- benchmark_operation("opaka_random_walk_fn")
  obj <- attr(fn, "benchmark_state")()$obj
  expect_gt(length(obj$env$random), 50L)
  expect_false("rdev_est" %in% names(obj$par))
  expect_true(is.finite(fn()))
  # The case has asked for a first value, so its calls start from the best random effects.
  expect_true(is.finite(attr(benchmark_operation("opaka_random_walk_gr"),
                             "benchmark_state")()$obj$env$value.best))
})

test_that("fits of the new engine keep to its bounds and count their calls", {
  run <- benchmark_operation("opaka_walk_fit")
  opt <- run()
  state <- attr(run, "benchmark_state")()
  expect_identical(opt$convergence, 0L)
  expect_true(all(state$fit$counts > 0L))
  bounds <- benchmark_walk_object("opaka_walk")$bounds
  expect_identical(sub("\\[.*", "", names(bounds$lower)), names(opt$par))
  expect_true(all(opt$par >= bounds$lower & opt$par <= bounds$upper))
  # What the optimiser was given, not only where it ended.
  given <- NULL
  testthat::local_mocked_bindings(nlminb = function(start, objective, gradient, lower, upper, ...) {
    given <<- list(lower = lower, upper = upper)
    stop("enough")
  }, .package = "stats")
  expect_error(run(), "enough")
  expect_identical(given, bounds[c("lower", "upper")])
  expect_error(benchmark_operation("opaka_walk_sdreport"), "Unknown operation")
})

test_that("a library without the new engine skips its cases, and only them", {
  # `setup`: the opal_setup() of a library, NULL for a library without code.
  fake_library <- function(setup) {
    library <- tempfile()
    path <- file.path(library, "opal")
    for (folder in c("Meta", "data", "R")) dir.create(file.path(path, folder), recursive = TRUE)
    writeLines(c("Package: opal", "Version: 0.2.4", "Built: R 4.6.2; ; 2026-12-24; unix"),
               file.path(path, "DESCRIPTION"))
    writeLines(paste0("export(", c("opal_setup", "opal_obj", "opal_from_legacy",
                                    "opaka_quickstart_inputs"), ")"), file.path(path, "NAMESPACE"))
    items <- benchmark_model_datasets("io_yft")
    saveRDS(cbind(items, items), file.path(path, "Meta", "data.rds"))
    if (!is.null(setup)) {
      code <- new.env()
      code$opal_setup <- setup
      code$other <- function() NULL
      tools:::makeLazyLoadDB(code, file.path(path, "R", "opal"))
    }
    library
  }
  old <- fake_library(function(cfg) NULL)
  new <- fake_library(function(cfg, engine = "0.2.0") NULL)
  none <- fake_library(NULL)
  on.exit(unlink(c(old, new, none), recursive = TRUE), add = TRUE)
  expect_false(benchmark_library_has_walk(old))
  expect_false(benchmark_library_has_walk(none))
  expect_true(benchmark_library_has_walk(new))
  cases <- c("opaka_fn", "opaka_setup", "opaka_walk_fn", "opaka_walk_setup", "io_yft_walk_gr")
  skipped <- benchmark_missing_datasets(cases, c(base = old, head = new))
  expect_identical(skipped$case, c("opaka_walk_fn", "opaka_walk_setup", "io_yft_walk_gr"))
  expect_true(all(skipped$version == "base"))
  expect_true(all(skipped$missing == "the engine \"event_walk\""))
  expect_error(benchmark_base_skips(benchmark_missing_datasets(cases, c(base = new, head = old))),
               "HEAD library lacks.*event_walk")
  expect_identical(nrow(benchmark_missing_datasets(cases, c(base = new, head = new))), 0L)
})

test_that("the measured child does not trace the adapter for the new engine", {
  skip_if_not_installed("bench")
  traced <- 0L
  withr::local_envvar(OPAL_BENCHMARK_LAYER = "timing-ab")
  child <- benchmark_child
  # helper-benchmark.R's functions, with a counter in place of the trace.
  env <- new.env(parent = environment(child))
  env$benchmark_trace_adapter <- function() { traced <<- traced + 1L; NULL }
  env$benchmark_load <- function(library = NULL) "installed"
  env$benchmark_operation <- function(case) structure(function() 1, benchmark_state = function() list())
  environment(child) <- env
  result <- child("opaka_walk_setup", iterations = 1L)
  expect_identical(traced, 0L)
  expect_false(any(benchmark_split_metrics() %in% result$metric))
  expect_true("peak_heap_bytes" %in% result$metric)
  child("opaka_setup", iterations = 1L)
  expect_identical(traced, 1L)
})

test_that("slow cases have a fixed number of iterations, and bigeye a fit of fixed length", {
  expect_identical(benchmark_fixed_iterations("opaka_random_walk_gr", 20L), 5L)
  expect_identical(benchmark_fixed_iterations("opaka_random_walk_fn", 2L), 2L)
  expect_identical(benchmark_fixed_iterations("opaka_random_walk_makeadfun", 20L), 3L)
  expect_identical(benchmark_fixed_iterations("io_yft_walk_setup", 20L), 3L)
  expect_null(benchmark_fixed_iterations("opaka_walk_gr", 20L))
  # The child measures that number, after bench's probe and one call before it.
  calls <- 0L
  env <- new.env(parent = environment(benchmark_child))
  env$benchmark_load <- function(library = NULL) "installed"
  env$benchmark_operation <- function(case) {
    structure(function() calls <<- calls + 1L, benchmark_state = function() list())
  }
  child <- benchmark_child
  environment(child) <- env
  child("opaka_random_walk_gr", iterations = 20L)
  expect_identical(calls, 7L)
  expect_identical(benchmark_walk_fit("bet_walk"), benchmark_fit_bounded)
  expect_identical(benchmark_walk_fit("opaka_walk"), benchmark_fit)
})
