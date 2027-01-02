# Stored results that no longer fit what they are used for (#301): draws that were changed, objects of
# another contract, names of the user, summaries of another table, checkpoints that cannot be written.

test_that("draws that were changed after opal stored them are refused, on both engines", {
  for (engine in c("event_walk", "0.2.0")) {
    x <- s301_object(mcmc_config(), engine = engine)
    m <- mcmc_quiet(x, sampler = mock_opal_sampler, seed = 3, num_samples = 20L, check = FALSE)$mcmc
    attach <- function(m) opal_attach_mcmc(x, m, check = FALSE)
    expect_identical(attach(m)$mcmc$samples, m$samples)
    edited <- m
    edited$samples[1] <- edited$samples[1] + 1
    expect_error(attach(edited), "were changed after opal stored them", class = "opal_mcmc_changed")
    # What the message says to do.
    own <- attach(list(samples = edited$samples, warmup = edited$warmup))
    expect_identical(own$mcmc$samples, edited$samples)
    if (engine == "event_walk") {
      edited <- m
      edited$bias_adjustment$recruitment <- 0.5
      expect_error(attach(edited), class = "opal_mcmc_changed")
      edited$payload_id <- NULL
      expect_error(attach(edited), class = "opal_mcmc_changed")
      expect_identical(own$mcmc$bias_adjustment, m$bias_adjustment)
    }
  }
})

test_that("draws of an object of another contract are not evaluated", {
  x <- mcmc_attach(s301_object(mcmc_config()))
  m <- x$mcmc
  x$model$scientific_version <- "opal_model_contract_v8"
  x$identity <- .opal_obj_identity(x)
  m$target_id <- x$identity$target
  x$mcmc <- mcmc_stored(m)
  # As opal_read(strict = FALSE) gives it, for inspection.
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(format = "opal_obj", version = 1L, object = x, checksum = .opal_obj_hash(x)), file)
  y <- s301_quiet(opal_read(file, strict = FALSE))
  expect_identical(y$mcmc$samples, m$samples)
  for (f in list(opal_posterior, function(x) opal_check(x, "mcmc"), opal_diagnose)) {
    expect_error(s301_quiet(f(y)), "different scientific model contract")
  }
})

test_that("reading a fit with the former name keeps what the user calls the same", {
  cfg <- mcmc_config()
  x <- s301_quiet(opal_posterior(mcmc_attach(s301_fit(cfg))))
  # An output whose target and partition have the name that a vector of the engine had.
  rename <- function(record) {
    record$result$reports$target <- "rdev_y"
    record$result$reports$partition <- "rdev_y[2]"
    record$payload_id <- .opal_obj_hash(record[setdiff(names(record), "payload_id")])
    record
  }
  former <- names_former(x)
  # names_former() gives the identities of the checks only.
  m <- former$mcmc
  m$target_id <- former$identity$target
  m$fit_id <- former$identity$fit
  former$mcmc <- mcmc_stored(m)
  former$derived <- former$derived["posterior"]
  former$derived$posterior$identity <- .opal_check_identity(former, "mcmc")
  # The versions with these names stored the values of the engine only.
  result <- former$derived$posterior$result
  result$parameters <- result$internal
  result$internal <- NULL
  former$derived$posterior$result <- result
  former$derived$posterior <- rename(former$derived$posterior)
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(format = "opal_obj", version = 1L, object = former,
               checksum = .opal_obj_hash(former)), file)
  y <- opal_derived(s301_quiet(opal_read(file)), "posterior")
  expect_identical(unique(y$reports$target), "rdev_y")
  expect_identical(unique(y$reports$partition), "rdev_y[2]")
  expect_true("rdev_est[2]" %in% y$parameters$parameter)
  expect_false(any(grepl("rdev_y", y$parameters$parameter)))
})

test_that("in a stored table only the names of parameters are those of the engine", {
  table <- data.frame(variable = "rdev_y[1]", parameter = "rdev_y", fleet = "rdev_y",
                      target = "rdev_y")
  expect_identical(.opal_with_present_names(table),
                   data.frame(variable = "rdev_est[1]", parameter = "rdev_est", fleet = "rdev_y",
                              target = "rdev_y"))
})

test_that("a summary of draws made with another table of outputs is not given", {
  x <- s301_quiet(opal_posterior(mcmc_attach(s301_object(mcmc_config()))))
  x <- s301_quiet(opal_posterior(x, quantities = "spawning_biomass", name = "biomass"))
  before <- opal_derived(x, "posterior")
  outputs <- x$config$outputs
  outputs$adreport <- outputs$quantity == "recruitment"
  y <- opal_update(x, outputs = outputs)
  expect_error(opal_derived(y, "posterior"), "x <- opal_posterior(x)", fixed = TRUE,
               class = "opal_posterior_outputs")
  expect_error(opal_derived(y, "biomass"), "name = \"biomass\"", fixed = TRUE,
               class = "opal_posterior_outputs")
  expect_identical(unique(opal_derived(opal_posterior(y), "posterior")$reports$quantity),
                   "recruitment")
  # One that does not say with which table it was made.
  old <- x
  old$derived$posterior$settings$outputs_id <- NULL
  record <- old$derived$posterior
  old$derived$posterior$payload_id <- .opal_obj_hash(record[setdiff(names(record), "payload_id")])
  expect_error(opal_derived(.opal_obj_seal(old), "posterior"), class = "opal_posterior_outputs")
  # With the former table again it is the summary of it.
  expect_identical(opal_derived(opal_update(y, outputs = x$config$outputs), "posterior"), before)
})

test_that("a grid is resumed from a complete folder in which nothing can be written", {
  cfg <- s301_config()
  more <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  cases <- list(list(x = s301_object(cfg), all = list(a = cfg, b = more), one = list(a = cfg)),
                list(x = s301_object(cfg, engine = "0.2.0"),
                     all = list(a = list(), b = list(control = list(iter.max = 900))),
                     one = list(a = list())))
  for (case in cases) {
    folder <- withr::local_tempdir()
    run <- function(scenarios, ...) s301_quiet(opal_grid(case$x, scenarios, folder, ...))
    first <- run(case$one)
    local({
      local_mocked_bindings(.opal_can_write = function(directory) FALSE, .package = "opal")
      again <- run(case$one)
      expect_true(again$summary$reused)
      expect_identical(again$models$a$fit$opt, first$models$a$fit$opt)
      # One that has to be fitted, or all with resume = FALSE: an error, not that of a row.
      expect_error(run(case$all), "no file can be written", class = "opal_grid_directory")
      expect_error(run(case$one, resume = FALSE), class = "opal_grid_directory")
      expect_error(s301_quiet(opal_grid(case$x, case$one, withr::local_tempdir())),
                   class = "opal_grid_directory")
    })
    expect_true(.opal_can_write(folder))
    expect_length(list.files(folder), 1L)
  }
})
