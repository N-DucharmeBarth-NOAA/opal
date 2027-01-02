# Chains of the new engine in R processes of their own (#301, part C3).

test_that("parallel chains need the opal that is loaded (#301)", {
  x <- s301_object(mcmc_config())
  # testthat may still have to load packages of its own, so the libraries change for these only.
  local({
    elsewhere <- withr::local_tempdir()
    paths <- .libPaths()
    withr::defer(assign(".lib.loc", paths, envir = environment(.libPaths)))
    assign(".lib.loc", c(elsewhere, .Library), envir = environment(.libPaths))
    expect_error(opal_mcmc(x, seed = 1, cores = 2, chains = 2), "sample with cores = 1",
                 class = "opal_mcmc_installed_opal")
    dir.create(file.path(elsewhere, "opal", "Meta"), recursive = TRUE)
    writeLines(c("Package: opal", "Version: 0.2.0"), file.path(elsewhere, "opal", "DESCRIPTION"))
    saveRDS(list(DESCRIPTION = c(Package = "opal", Version = "0.2.0")),
            file.path(elsewhere, "opal", "Meta", "package.rds"))
    expect_error(.opal_check_installed(2), "that is not the one loaded here",
                 class = "opal_mcmc_installed_opal")
  })
  # One core, and a sampler of the user, start no such process.
  expect_silent(.opal_check_installed(1))
  given <- mcmc_given(x, cores = 2)
  expect_identical(given$cores, 2)
})

test_that("chains in processes of their own give the draws of one process (#301)", {
  installed <- tryCatch(.opal_check_installed(2), error = function(e) FALSE)
  skip_if(identical(installed, FALSE), "The loaded opal is not the installed one.")
  for (laplace in c(FALSE, TRUE)) {
    x <- s301_object(mcmc_config(random = TRUE))
    run <- function(cores) {
      mcmc_quiet(x, seed = 4, chains = 2, cores = cores, num_warmup = 20, num_samples = 5,
                 laplace = laplace, metric = if (laplace) "unit" else "stan", check = FALSE)$mcmc
    }
    two <- run(2)
    expect_identical(dim(two$samples)[2L], 2L)
    expect_gt(stats::sd(two$samples[, , "log_B0"]), 0.01)
    # The chains of one process have other seeds: compared is the first, which has the same.
    expect_equal(two$samples[1:10, 1, "log_B0"], run(1)$samples[1:10, 1, "log_B0"],
                 tolerance = 1e-5)
  }
})

test_that("a chain process that fails is named as the cause (#301)", {
  installed <- tryCatch(.opal_check_installed(2), error = function(e) FALSE)
  skip_if(identical(installed, FALSE), "The loaded opal is not the installed one.")
  x <- s301_object(mcmc_config())
  withr::local_dir(withr::local_tempdir())
  writeLines("stop('boom')", ".Rprofile")
  said <- s301_said(utils::capture.output(y <- opal_mcmc(
    x, seed = 1, chains = 2, cores = 2, num_warmup = 5, num_samples = 5)), "mcmc_chains_failed")
  expect_length(said, 1L)
  expect_match(said, "cores = 1", fixed = TRUE)
  expect_no_match(said, "globals", fixed = TRUE)
  expect_null(y$mcmc)
  expect_identical(y$mcmc_history[[1L]]$status, "error")
})

test_that("the chains tape the objective without the reported quantities (#303)", {
  local_mocked_bindings(.opal_adreport_outputs = function(walk, inputs) {
    if (length(inputs$outputs)) stop("outputs")
  }, .package = "opal")
  for (cfg in list(mcmc_config(), mcmc_config(random = TRUE))) {
    given <- mcmc_given(s301_object(cfg))
    # As a new process does.
    expect_no_error(given$obj$retape())
  }
  # opal's own runtime has them for its standard errors.
  expect_error(s301_quiet(opal_rtmb(s301_object(mcmc_config()), fresh = TRUE))$retape(), "outputs")
})

test_that("the packages that parallel chains need are asked for before sampling (#301)", {
  local_mocked_bindings(.opal_has_package = function(name) name != "future", .package = "opal")
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(mcmc_config(), engine = engine)
    # The default call: four chains on four cores.
    error <- expect_error(s301_quiet(opal_mcmc(x, seed = 1)), class = "opal_mcmc_parallel_packages")
    expect_match(conditionMessage(error), "need the package 'future', not installed here",
                 fixed = TRUE)
    expect_match(conditionMessage(error), "install.packages(\"future\")", fixed = TRUE)
    # The ways without them.
    y <- mcmc_quiet(x, seed = 1, chains = 1, num_warmup = 5, num_samples = 5, check = FALSE)
    expect_false(is.null(y$mcmc))
    expect_length(mcmc_given(x)$obj$par, 7L)
  }
  local_mocked_bindings(.opal_has_package = function(name) FALSE, .package = "opal")
  expect_error(.opal_check_parallel_packages(2L), "packages 'callr' and 'future'")
  expect_silent(.opal_check_parallel_packages(1L))
  # opal asks for them where it is installed or checked.
  suggested <- utils::packageDescription("opal")[c("Imports", "Suggests")]
  for (name in c("callr", "future")) expect_match(paste(suggested, collapse = ","), name)
})

test_that("a failed process says what went wrong in it (#301)", {
  installed <- tryCatch(.opal_check_installed(2), error = function(e) FALSE)
  skip_if(identical(installed, FALSE), "The loaded opal is not the installed one.")
  x <- s301_object(mcmc_config())
  session <- Sys.getpid()
  real <- SparseNUTS::sample_snuts
  # `listen` gets each message of the run. It is inside s301_said(), which lets none out.
  failed <- function(listen = function(m) NULL) {
    s301_said(utils::capture.output(y <- withCallingHandlers(opal_mcmc(
      x, seed = 1, chains = 2, cores = 2, num_warmup = 5, num_samples = 5), message = listen)),
      "mcmc_chains_failed")
  }
  failing <- function(change, what = "fn", ...) {
    local_mocked_bindings(sample_snuts = mcmc_as_snuts(function(obj, ...) {
      # `change` acts in the processes only, below what opal gives to the sampler.
      inner <- environment(obj[[what]])
      expect_false(is.null(inner$evaluated))
      before <- inner$f
      inner$f <- change(before)
      real(obj, ...)
    }), .package = "SparseNUTS")
    failed(...)
  }
  error <- failing(function(f) function(...) {
    if (Sys.getpid() != session) stop("no such \n function")
    f(...)
  })
  expect_match(error, "are lost. It said: no such function. Known causes", fixed = TRUE)
  infinite <- failing(function(f) function(...) if (Sys.getpid() != session) NaN else f(...))
  expect_match(infinite, "It said: the density or its gradient is not finite at the start.",
               fixed = TRUE)
  gradient <- failing(function(f) function(...) {
    if (Sys.getpid() != session) stop("no gradient")
    f(...)
  }, "gr")
  expect_match(gradient, "It said: no gradient. Known causes", fixed = TRUE)
  silent <- failing(function(f) function(...) {
    if (Sys.getpid() != session) quit("no")
    f(...)
  })
  expect_match(silent, "are lost. It gave no reason. Known causes", fixed = TRUE)
  # What a process wrote before it ended. StanEstimators reads that of a process that has ended only
  # while another is alive, so the second one here ends when the session has it, or after two minutes.
  folder <- withr::local_tempdir()
  heard <- file.path(folder, "heard")
  written <- failing(function(f) function(...) {
    if (Sys.getpid() != session) {
      if (dir.create(file.path(folder, "first"), showWarnings = FALSE)) {
        cat("lost its way\n", file = stderr())
      } else {
        for (i in 1:1200) if (file.exists(heard)) break else Sys.sleep(0.1)
      }
      quit("no")
    }
    f(...)
  }, listen = function(m) {
    if (grepl("lost its way", conditionMessage(m))) file.create(heard)
  })
  expect_true(file.exists(heard))
  expect_match(written, "are lost. It said: lost its way. Known causes", fixed = TRUE)
  expect_length(list.files(tempdir(), "^opal-mcmc-"), 0L)
})

test_that("the first failure of a process is noted, once and in short (#301)", {
  # Nothing is said of a run that works, in the session or in a process.
  file <- withr::local_tempfile()
  f <- .opal_write_first_failure(function(x) x, file)
  f(NaN)
  expect_false(file.exists(file))
  # As in a process, which has not evaluated it: later in a chain such a value is usual.
  in_process <- function() environment(f)$evaluated <- 0L
  in_process()
  f(1)
  f(NaN)
  expect_false(file.exists(file))
  in_process()
  f(NaN)
  f(NaN)
  expect_identical(.opal_process_reasons(file, "other"),
                   "the density or its gradient is not finite at the start")
  # A long reason is shortened, from the file or from what the process wrote.
  long <- strrep("x", 1800)
  writeLines(long, file)
  expect_identical(.opal_process_reasons(file, character()), strrep("x", 300))
  unlink(file)
  expect_identical(.opal_process_reasons(file, long), strrep("x", 300))
  expect_length(.opal_process_reasons(file, "Preparing parallel workspace"), 0L)
})

test_that("a setting that Stan refuses is an error before sampling, on both engines (#301)", {
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(mcmc_config(), engine = engine)
    refused <- function(control, text) {
      expect_error(opal_mcmc(x, control = control), text, fixed = TRUE,
                   class = "opal_mcmc_argument")
    }
    for (value in list(2, 0, 1, NA_real_, "0.9", c(0.8, 0.9))) {
      refused(list(adapt_delta = value), "`adapt_delta` must be one number between 0 and 1.")
    }
    for (value in list(0, 2.5, Inf)) {
      refused(list(max_treedepth = value), "`max_treedepth` must be one whole number from 1.")
    }
  }
  expect_silent(.opal_check_snuts_limits(list(adapt_delta = 0.99, max_treedepth = 1)))
  expect_silent(.opal_check_snuts_limits(NULL))
})
