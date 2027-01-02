# Spec tests (#338 D, E): documentation statements and benchmark tooling. From
# the brief and the accepted design only.

test_that("D: ?opal_data states what year is and that timing is month or season", {
  rd <- gsub("\\s+", " ", spec338_read("man", "opal_data.Rd"))
  expect_match(rd, "integer calendar year", fixed = TRUE)
  expect_match(rd, "fractional year", fixed = TRUE)
  expect_match(rd, "year_start_month", fixed = TRUE)
  expect_match(rd, "month", fixed = TRUE)
  expect_match(rd, "season", fixed = TRUE)
  expect_match(rd, "Time in opal", fixed = TRUE)
  expect_match(rd, "model step", fixed = TRUE)
})

test_that("D: README quick start fits with newton_steps = 5L, and the example passes opal_check()", {
  for (file in c("README.Rmd", "README.md")) {
    text <- spec338_read(file)
    start <- regexpr("## Quick start", text, fixed = TRUE)
    expect_gt(start, 0)
    block <- substr(text, start, start + 1200L)
    expect_match(block, "opal_fit(assessment, newton_steps = 5L)", fixed = TRUE, info = file)
  }
  # By default opal decides, on the new engine only (ENGINE-SPEC R63).
  expect_null(formals(opal_fit)$newton_steps)
  inputs <- opaka_quickstart_inputs()
  assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map,
                         metadata = list(stock = "Opakapaka"))
  assessment <- suppressWarnings(suppressMessages(opal_fit(assessment, newton_steps = 5L)))
  expect_true(assessment$validation$fit$passes)
  expect_true(suppressWarnings(suppressMessages(opal_check(assessment)))$validation$fit$passes)
})

test_that("D: opal_data() keeps a calendar year with month or season (valid input next to the rule)", {
  data <- opal_data(
    catch = data.frame(fleet = "longline", year = 2001:2003, value = c(120, 135, 110), units = "t"))
  expect_s3_class(data, "opal_data")
  # A fractional year is not a calendar year.
  expect_error(opal_data(catch = data.frame(fleet = "longline", year = c(2001.25, 2002, 2003),
                                            value = c(120, 135, 110), units = "t")))
})

test_that("E: a case-subset baseline run keeps the baseline's top-level metadata", {
  previous <- list(iterations = 20L, library = NULL, host = "intel", cases = c("a", "b"),
                   machine = "amd", workflow = list(run_url = "https://example.test/previous"))
  run <- list(iterations = 5L, library = "lib", host = "other", cases = "a", machine = "intel",
              workflow = list(run_url = NA_character_))
  kept <- benchmark_updated_metadata(previous, run, subset = TRUE)
  for (name in c("iterations", "host", "machine")) {
    expect_identical(kept[[name]], previous[[name]], info = name)
  }
  expect_identical(kept$cases, previous$cases)
  expect_length(kept$measurement_runs, 2L)
  replaced <- benchmark_updated_metadata(previous, run, subset = FALSE)
  expect_identical(replaced$iterations, 5L)
  expect_identical(replaced$cases, "a")
})

test_that("E: the baseline script notes the AMD/Intel mix and the A/B runner sets the layer", {
  root <- spec338_root()
  skip_if(is.null(root))
  script <- paste(readLines(file.path(root, "tests", "testthat", "helper-benchmark.R"), warn = FALSE),
                  collapse = "\n")
  expect_match(script, "AMD", fixed = TRUE)
  expect_match(script, "Intel", fixed = TRUE)
  runner <- paste(readLines(file.path(root, "dev", "run-benchmark-ab.R"), warn = FALSE),
                  collapse = "\n")
  expect_match(runner, "Sys.setenv(OPAL_BENCHMARK_LAYER = \"timing-ab\")", fixed = TRUE)
})
