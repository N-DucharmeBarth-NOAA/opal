# Per-file test-time report for pull requests (#329).
#
# Reads the CSV that tests/testthat.R writes when OPAL_TEST_TIMES_FILE is set
# (file, seconds, tests), compares it with the committed baseline
# tests/testthat/_test-times.csv and writes a Markdown summary plus GitHub
# `::warning::` annotations. It never fails: problems become notes in the
# summary.
#
# Usage (CI): Rscript dev/test-times-report.R <current.csv> [<changed-files.txt>]
# Output goes to $GITHUB_STEP_SUMMARY (stdout if unset); the warnings go to
# stdout. <changed-files.txt> lists the test files changed in the PR, one
# file name per line; if it is missing or unreadable, only new files
# (absent from the baseline) are treated as changed.

TOTAL_GROWTH_WARN <- 0.25 # suite total, against the baseline
FILE_SECONDS_WARN <- 60   # one new or changed file
TOP_N <- 15

read_times <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  x <- tryCatch(
    utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.null(x) || !all(c("file", "seconds") %in% names(x))) return(NULL)
  x[, c("file", "seconds")]
}

# Returns list(summary = <markdown lines>, warnings = <annotation lines>).
test_times_report <- function(current, baseline = NULL, changed = NULL) {
  notes <- character()
  warnings <- character()
  if (is.null(current) || !nrow(current)) {
    return(list(
      summary = c("## Test times", "", "No per-file test times were recorded."),
      warnings = character()
    ))
  }
  if (is.null(baseline)) {
    notes <- c(notes, "No baseline (`tests/testthat/_test-times.csv`) was readable; changes are not shown.")
    baseline <- data.frame(file = character(), seconds = numeric())
  }
  if (is.null(changed)) {
    notes <- c(notes, "The list of changed test files was not available; only new files count as changed.")
    changed <- character()
  }
  cur_total <- sum(current$seconds)
  base_total <- sum(baseline$seconds)
  base_s <- baseline$seconds[match(current$file, baseline$file)]
  current$base <- base_s
  current$delta <- current$seconds - base_s
  is_new <- is.na(base_s) & nrow(baseline) > 0
  current$flagged <- is_new | current$file %in% changed

  if (base_total > 0 && cur_total > base_total * (1 + TOTAL_GROWTH_WARN)) {
    warnings <- c(warnings, sprintf(
      "::warning title=Test time::Test suite total %.0f s is %.0f%% above the dev baseline (%.0f s). Add a `Test-time rationale:` line to the PR text.",
      cur_total, 100 * (cur_total / base_total - 1), base_total
    ))
  }
  slow <- current[current$flagged & current$seconds > FILE_SECONDS_WARN, ]
  for (i in seq_len(nrow(slow))) {
    warnings <- c(warnings, sprintf(
      "::warning title=Test time::%s took %.0f s (over %d s) and is new or changed in this PR. Add a `Test-time rationale:` line to the PR text.",
      slow$file[i], slow$seconds[i], FILE_SECONDS_WARN
    ))
  }

  top <- utils::head(current[order(-current$seconds), ], TOP_N)
  fmt <- function(x, digits = 1) ifelse(is.na(x), "new", formatC(x, format = "f", digits = digits))
  rows <- sprintf(
    "| %s | %s | %s | %s |", top$file, fmt(top$seconds),
    ifelse(is.na(top$base), "-", fmt(top$base)),
    ifelse(is.na(top$delta), if (nrow(baseline)) "new" else "-", sprintf("%+.1f", top$delta))
  )
  pct <- if (base_total > 0) sprintf(" (%+.0f%% against the baseline's %.0f s)", 100 * (cur_total / base_total - 1), base_total) else ""
  summary <- c(
    "## Test times", "",
    sprintf("Suite total: %.0f s over %d files%s.", cur_total, nrow(current), pct), "",
    sprintf("The %d slowest files:", nrow(top)), "",
    "| File | Seconds | Baseline | Change (s) |", "|---|---:|---:|---:|", rows, ""
  )
  if (length(warnings)) {
    summary <- c(summary, "**A warning was raised (the check still passes).** Explain it with a `Test-time rationale:` line in the PR text.", "")
  }
  if (length(notes)) summary <- c(summary, paste0("_", notes, "_"), "")
  list(summary = summary, warnings = warnings)
}

main <- function(args = commandArgs(TRUE)) {
  out <- tryCatch({
    current <- read_times(args[1])
    baseline <- read_times(Sys.getenv("OPAL_TEST_TIMES_BASELINE", "tests/testthat/_test-times.csv"))
    changed <- if (length(args) >= 2 && file.exists(args[2])) {
      trimws(readLines(args[2], warn = FALSE))
    } else NULL
    test_times_report(current, baseline, if (!is.null(changed)) basename(changed))
  }, error = function(e) {
    list(summary = c("## Test times", "", paste("The report could not be produced:", conditionMessage(e))),
         warnings = character())
  })
  sink_path <- Sys.getenv("GITHUB_STEP_SUMMARY", "")
  if (nzchar(sink_path)) cat(out$summary, file = sink_path, sep = "\n", append = TRUE) else cat(out$summary, sep = "\n")
  if (length(out$warnings)) cat(out$warnings, sep = "\n")
  invisible(NULL)
}

if (sys.nframe() == 0L && !interactive()) main()
