# Chains of the new engine in R processes of their own (#301, part C3).

test_that("parallel chains need the opal that is loaded (#301)", {
  x <- s301_object(mcmc_config())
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
