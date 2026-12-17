# The PR test-time report (#329): dev/test-times-report.R is in the source
# tree, not in the installed package, so this runs only where the source tree
# is available (OPAL_SOURCE_ROOT).
source_report <- function() {
  root <- Sys.getenv("OPAL_SOURCE_ROOT", "")
  path <- file.path(root, "dev", "test-times-report.R")
  skip_if(!nzchar(root) || !file.exists(path), "source tree not available")
  env <- new.env()
  sys.source(path, env)
  env
}

# A baseline of 12 reference files and two heavy ones (about 1000 s).
base_times <- function() {
  data.frame(
    file = c(sprintf("test-r%02d.R", 1:12), "test-heavy.R", "test-heavy2.R"),
    seconds = c(rep(20, 12), 137, 100)
  )
}
scaled <- function(x, f) {
  x$seconds <- x$seconds * f
  x
}
n_warn <- function(r, what = "") length(grep(what, r$warnings))

test_that("runner speed differences do not warn, a uniform backstop does", {
  e <- source_report()
  b <- base_times()
  expect_equal(n_warn(e$test_times_report(scaled(b, 1.3), b, character())), 0)
  expect_equal(n_warn(e$test_times_report(scaled(b, 0.75), b, character())), 0)
  # +70% over every file: more than a runner explains
  w <- e$test_times_report(scaled(b, 1.7), b, character())$warnings
  expect_length(w, 1)
  expect_match(w, "more than a runner-speed difference")
})

test_that("real growth warns on the normalised total (a PR 324-like case)", {
  e <- source_report()
  b <- base_times()
  cur <- rbind(scaled(b, 1.2), data.frame(file = "test-new.R", seconds = 730))
  cur$seconds[cur$file == "test-heavy.R"] <- 137 * 1.2 * 2 # users of the fixture
  r <- e$test_times_report(cur, b, "test-new.R")
  expect_gte(n_warn(r, "Test suite total"), 1)
  expect_match(paste(r$summary, collapse = "\n"), "adjusted for runner speed")
})

test_that("a changed slow file warns only if it grew, a new one if over 60 s", {
  e <- source_report()
  b <- base_times()
  with_heavy <- function(s) {
    x <- b
    x$seconds[x$file == "test-heavy.R"] <- s
    x
  }
  expect_equal(n_warn(e$test_times_report(with_heavy(140), b, "test-heavy.R"), "took"), 0)
  w <- e$test_times_report(with_heavy(200), b, "test-heavy.R")$warnings
  expect_equal(length(grep("took", w)), 1)
  expect_match(grep("took", w, value = TRUE), "test-heavy.R")
  # a slow file that is not in the PR diff is never flagged
  expect_equal(n_warn(e$test_times_report(with_heavy(200), b, "test-r01.R"), "took"), 0)
  new <- rbind(b, data.frame(file = "test-new.R", seconds = 70))
  expect_equal(n_warn(e$test_times_report(new, b, "test-new.R"), "took"), 1)
  small <- rbind(b, data.frame(file = "test-new.R", seconds = 30))
  expect_equal(n_warn(e$test_times_report(small, b, "test-new.R"), "took"), 0)
})

test_that("without a PR diff, files absent from the baseline count as new", {
  e <- source_report()
  b <- base_times()
  new <- rbind(b, data.frame(file = "test-new.R", seconds = 70))
  r <- e$test_times_report(new, b, NULL)
  expect_equal(n_warn(r, "test-new.R"), 1)
  expect_match(paste(r$summary, collapse = "\n"), "No PR diff")
})

test_that("a partial run, bad rows and odd file names degrade to notes", {
  e <- source_report()
  b <- base_times()
  r <- e$test_times_report(b[1:6, ], b, character())
  expect_equal(length(r$warnings), 0)
  expect_match(paste(r$summary, collapse = "\n"), "have no time in this run")
  # compared over the files present in both: raw +0%, not -60%
  expect_match(paste(r$summary, collapse = "\n"), "raw +0%", fixed = TRUE)
  bad <- b
  bad$seconds <- as.character(bad$seconds)
  bad$seconds[2] <- "oops"
  bad <- rbind(bad, bad[1, ])
  r <- e$test_times_report(bad, b, character())
  expect_match(paste(r$summary, collapse = "\n"), "non-numeric")
  expect_match(paste(r$summary, collapse = "\n"), "repeated")
  odd <- rbind(b, data.frame(file = "test-a|b%.R", seconds = 90))
  r <- e$test_times_report(odd, b, "test-a|b%.R")
  expect_match(r$warnings[grep("took", r$warnings)], "test-a|b%25.R", fixed = TRUE)
  expect_match(paste(r$summary, collapse = "\n"), "test-a\\|b%.R", fixed = TRUE)
})

test_that("a stale baseline does not make unchanged files warn", {
  e <- source_report()
  b <- base_times()
  # a heavy file merged earlier without a baseline refresh: in the head, in
  # neither the baseline nor this PR's diff
  head <- rbind(b, data.frame(file = "test-merged-earlier.R", seconds = 90))
  r <- e$test_times_report(head, b, "test-r01.R")
  expect_equal(n_warn(r, "took"), 0)
})

test_that("a row without a file name is reported as such", {
  e <- source_report()
  b <- base_times()
  cur <- rbind(b, data.frame(file = NA_character_, seconds = 3))
  r <- e$test_times_report(cur, b, character())
  expect_match(paste(r$summary, collapse = "\n"), "missing file name")
  expect_no_match(paste(r$summary, collapse = "\n"), "non-numeric")
})

test_that("without a baseline or a current table it still reports", {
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
