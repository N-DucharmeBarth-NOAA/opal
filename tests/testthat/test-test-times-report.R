# The PR test-time report (#329): dev/test-times-report.R is in the source
# tree, not in the installed package, so this runs where the source tree is
# available (the checkout, or OPAL_SOURCE_ROOT as in CI). The reporter in
# tests/testthat.R is exercised in a subprocess.
# The source tree: OPAL_SOURCE_ROOT (CI), else the checkout the tests run from.
report_root <- function() {
  root <- Sys.getenv("OPAL_SOURCE_ROOT")
  if (!nzchar(root)) root <- test_path("..", "..")
  if (file.exists(file.path(root, "dev", "test-times-report.R"))) root else NULL
}
source_report <- function() {
  root <- report_root()
  skip_if(is.null(root), "source tree not available")
  env <- new.env()
  sys.source(file.path(root, "dev", "test-times-report.R"), env)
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
  bad <- rbind(bad, bad[1, ], data.frame(file = "test-inf.R", seconds = "Inf"))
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
  cur <- rbind(b, data.frame(file = "", seconds = NA_real_))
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

test_that("the changed-file thresholds hold at their boundaries", {
  e <- source_report()
  b <- rbind(base_times(), data.frame(file = "test-mid.R", seconds = 50))
  head_with <- function(file, seconds) {
    x <- b
    x$seconds[x$file == file] <- seconds
    e$test_times_report(x, b, file)
  }
  # 137 s: the relative branch (25% = 34 s) decides
  expect_equal(n_warn(head_with("test-heavy.R", 160), "took"), 0)
  expect_equal(n_warn(head_with("test-heavy.R", 175), "took"), 1)
  # 50 s: the absolute branch (15 s) decides; 63 s is over 60 s
  expect_equal(n_warn(head_with("test-mid.R", 63), "took"), 0)
  expect_equal(n_warn(head_with("test-mid.R", 66), "took"), 1)
  # growth that stays under 60 s never warns
  expect_equal(n_warn(head_with("test-mid.R", 58), "took"), 0)
})

test_that("a fast runner does not hide growth: normalised, not raw", {
  e <- source_report()
  b <- base_times()
  # references run at 0.75x; the new 150 s file makes the raw total only +7%
  cur <- rbind(scaled(b, 0.75), data.frame(file = "test-new.R", seconds = 150))
  raw_growth <- sum(cur$seconds) / sum(b$seconds) - 1
  expect_lt(raw_growth, 0.25)
  r <- e$test_times_report(cur, b, "test-new.R")
  expect_equal(n_warn(r, "Test suite total"), 1)
})

test_that("removed baseline files stay in the baseline total, run-less ones do not", {
  e <- source_report()
  b <- base_times()
  # test-heavy.R (137 s) was split into two new 70 s files
  cur <- rbind(b[b$file != "test-heavy.R", ],
               data.frame(file = c("test-heavy-a.R", "test-heavy-b.R"), seconds = c(70, 70)))
  existing <- setdiff(cur$file, c("test-heavy-a.R", "test-heavy-b.R"))
  existing <- c(existing, "test-heavy-a.R", "test-heavy-b.R")
  r <- e$test_times_report(cur, b, c("test-heavy-a.R", "test-heavy-b.R"), existing)
  expect_equal(n_warn(r, "Test suite total"), 0)
  expect_match(paste(r$summary, collapse = "\n"), "no longer in tests/testthat")
  # still present but without a time: a partial run, left out
  r2 <- e$test_times_report(b[1:6, ], b, character(), existing = b$file)
  expect_match(paste(r2$summary, collapse = "\n"), "failed or skipped")
  expect_match(paste(r2$summary, collapse = "\n"), "raw +0%", fixed = TRUE)
})

test_that("push runs name no PR and ask for no rationale", {
  e <- source_report()
  b <- base_times()
  r <- e$test_times_report(rbind(b, data.frame(file = "test-new.R", seconds = 70)), b, NULL)
  expect_no_match(r$warnings, "in this PR")
  expect_no_match(r$warnings, "Test-time rationale")
  expect_no_match(paste(r$summary, collapse = "\n"), "Test-time rationale")
})

test_that("an all-bad current table reports no times", {
  e <- source_report()
  r <- e$test_times_report(data.frame(file = "a.R", seconds = c(-1)), base_times(), NULL)
  expect_match(paste(r$summary, collapse = "\n"), "No per-file test times")
})

test_that("read_times() reads the committed baseline and rejects shifted columns", {
  e <- source_report()
  root <- report_root()
  x <- e$read_times(file.path(root, "tests", "testthat", "_test-times.csv"))
  expect_false(is.null(x))
  expect_named(x, c("file", "seconds"))
  expect_true(all(grepl("^test-.*\\.R$", x$file)))
  expect_false(anyNA(x$seconds))
  expect_gt(nrow(x), 70)
  # a 4-field row under a 3-column header is refused, not silently shifted
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c('"file","seconds","tests"', '"test-a.R",1.5,3,9'), f)
  expect_null(e$read_times(f))
  g <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("# comment", '"file","seconds","test_seconds","expectations"', '"test-a.R",1.5,1.4,3'), g)
  expect_equal(e$read_times(g)$file, "test-a.R")
})

test_that("an unreadable baseline says why in the summary", {
  e <- source_report()
  dir <- withr::local_tempdir()
  utils::write.csv(data.frame(file = "test-a.R", seconds = 5), file.path(dir, "cur.csv"), row.names = FALSE)
  writeLines(c('"file","seconds","tests"', '"test-a.R",1.5,3,9'), file.path(dir, "shifted.csv"))
  writeLines(c('"a","b"', '1,2'), file.path(dir, "wrongcols.csv"))
  note <- function(baseline) {
    withr::local_envvar(GITHUB_STEP_SUMMARY = file.path(dir, "s.md"), OPAL_TEST_TIMES_BASELINE = baseline)
    unlink(file.path(dir, "s.md"))
    utils::capture.output(e$main(file.path(dir, "cur.csv")))
    paste(readLines(file.path(dir, "s.md")), collapse = "\n")
  }
  expect_match(note(file.path(dir, "nope.csv")), "was readable (file not found)", fixed = TRUE)
  expect_match(note(file.path(dir, "shifted.csv")), "column-count mismatch", fixed = TRUE)
  expect_match(note(file.path(dir, "wrongcols.csv")), "missing `file` or `seconds` column", fixed = TRUE)
})

test_that("changed_test_files() keeps direct test files only", {
  e <- source_report()
  expect_equal(
    e$changed_test_files(c("tests/testthat/test-a.R", "tests/testthat/_snaps/test-a.md",
                           "tests/testthat\\test-b.R", "tests/testthat/_fixtures/test-a.R", "")),
    c("test-a.R", "test-b.R")
  )
})

test_that("main() writes the summary file, reads the baseline and the changed list", {
  e <- source_report()
  b <- base_times()
  dir <- withr::local_tempdir()
  utils::write.csv(b, file.path(dir, "base.csv"), row.names = FALSE)
  utils::write.csv(rbind(b, data.frame(file = "test-new.R", seconds = 70)),
                   file.path(dir, "cur.csv"), row.names = FALSE)
  writeLines("tests/testthat/test-new.R", file.path(dir, "changed.txt"))
  withr::local_envvar(
    GITHUB_STEP_SUMMARY = file.path(dir, "summary.md"),
    OPAL_TEST_TIMES_BASELINE = file.path(dir, "base.csv"),
    OPAL_TEST_DIR = file.path(dir, "none")
  )
  out <- utils::capture.output(e$main(c(file.path(dir, "cur.csv"), file.path(dir, "changed.txt"))))
  expect_match(out, "test-new.R took 70 s", fixed = TRUE)
  expect_match(paste(readLines(file.path(dir, "summary.md")), collapse = "\n"), "## Test times")
  # an unreadable current file is a note, never an error
  out <- utils::capture.output(e$main(file.path(dir, "missing.csv")))
  expect_length(out, 0)
  expect_match(paste(readLines(file.path(dir, "summary.md")), collapse = "\n"), "No per-file test times")
})

test_that("the timing reporter records file-level time, sums repeats, and is not parallel", {
  skip_on_cran()
  root <- report_root()
  skip_if(is.null(root) || !file.exists(file.path(root, "tests", "testthat.R")), "source tree not available")
  dir <- withr::local_tempdir()
  tdir <- file.path(dir, "t")
  dir.create(tdir)
  writeLines(c("Sys.sleep(1)", 'test_that("fast", expect_true(TRUE))'), file.path(tdir, "test-slow-setup.R"))
  out <- file.path(dir, "times.csv")
  script <- file.path(dir, "run.R")
  writeLines(c(
    "library(testthat)",
    sprintf("txt <- readLines(%s)", deparse(file.path(root, "tests", "testthat.R"))),
    # skip library(opal); capture the reporter instead of running test_check()
    'txt <- sub("^library[(]opal[)]", "", txt)',
    "test_check <- function(package, reporter, ...) reporter_used <<- reporter",
    "eval(parse(text = txt))",
    "stopifnot(isFALSE(reporter_used$capabilities$parallel_support))",
    sprintf("test_dir(%s, reporter = reporter_used, stop_on_failure = FALSE)", deparse(tdir)),
    # a file run twice: both wall times are summed into one row
    sprintf("times_file <- %s", deparse(file.path(dir, "twice.csv"))),
    "r <- TimesReporter$new()",
    'r$start_file("test-twice.R"); Sys.sleep(0.5); r$end_file()',
    'r$start_file("test-twice.R"); Sys.sleep(0.5); r$end_file()',
    "r$end_reporter()"
  ), script)
  res <- system2(file.path(R.home("bin"), "Rscript"), c("--no-init-file", shQuote(script)),
                 env = paste0("OPAL_TEST_TIMES_FILE=", out), stdout = TRUE, stderr = TRUE)
  expect_null(attr(res, "status"), info = paste(res, collapse = "\n"))
  x <- utils::read.csv(out)
  expect_equal(x$file, "test-slow-setup.R")
  expect_gte(x$seconds, 0.95) # the file-level sleep counts
  expect_lt(x$test_seconds, 0.5) # but is outside test_that()
  y <- utils::read.csv(file.path(dir, "twice.csv"))
  expect_equal(nrow(y), 1)
  expect_gte(y$seconds, 0.95)
})
