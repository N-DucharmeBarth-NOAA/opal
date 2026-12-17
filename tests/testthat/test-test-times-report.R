# The PR test-time report (#329): dev/test-times-report.R is not in the built
# package, so this runs only where the source tree is available.
source_report <- function() {
  root <- Sys.getenv("OPAL_SOURCE_ROOT", "")
  path <- file.path(root, "dev", "test-times-report.R")
  skip_if(!nzchar(root) || !file.exists(path), "source tree not available")
  env <- new.env()
  sys.source(path, env)
  env
}

test_that("a total growth over 25% warns and 15% does not", {
  e <- source_report()
  base <- data.frame(file = c("a.R", "b.R"), seconds = c(100, 100))
  expect_length(
    e$test_times_report(data.frame(file = c("a.R", "b.R"), seconds = c(100, 110)), base, character())$warnings, 0)
  w <- e$test_times_report(data.frame(file = c("a.R", "b.R"), seconds = c(100, 160)), base, character())$warnings
  expect_length(w, 1)
  expect_match(w, "^::warning")
})

test_that("only a new or changed file over 60 s warns", {
  e <- source_report()
  base <- data.frame(file = c("a.R", "b.R"), seconds = c(200, 50))
  cur <- data.frame(file = c("a.R", "b.R", "c.R"), seconds = c(200, 90, 90))
  # b.R is slow but unchanged; c.R is new
  per_file <- function(w) grep("took", w, value = TRUE)
  w <- per_file(e$test_times_report(cur, base, character())$warnings)
  expect_length(w, 1)
  expect_match(w, "c.R")
  w2 <- per_file(e$test_times_report(cur, base, "b.R")$warnings)
  expect_length(w2, 2)
})

test_that("missing baseline or changed list degrades to notes, never an error", {
  e <- source_report()
  r <- e$test_times_report(data.frame(file = "a.R", seconds = 5), NULL, NULL)
  expect_length(r$warnings, 0)
  expect_match(paste(r$summary, collapse = "\n"), "No baseline")
  expect_match(paste(e$test_times_report(NULL)$summary, collapse = "\n"), "No per-file")
})

test_that("the summary lists at most 15 files", {
  e <- source_report()
  cur <- data.frame(file = sprintf("f%02d.R", 1:20), seconds = 1:20)
  s <- e$test_times_report(cur, cur, character())$summary
  expect_equal(sum(grepl("^\\| f", s)), 15)
})
