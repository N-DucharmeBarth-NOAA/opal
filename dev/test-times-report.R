# Per-file test-time report for pull requests (#329).
#
# Reads the CSV that tests/testthat.R writes when OPAL_TEST_TIMES_FILE is set
# (file, seconds, test_seconds, expectations; `seconds` is the file's wall time), compares it with the committed baseline
# tests/testthat/_test-times.csv and writes a Markdown summary plus GitHub
# `::warning::` annotations. It never fails: problems become notes in the
# summary.
#
# Usage (CI): Rscript dev/test-times-report.R <current.csv> [<changed-files.txt>]
# Output goes to $GITHUB_STEP_SUMMARY (stdout if unset); the warnings go to
# stdout. <changed-files.txt> lists the test files changed in the PR, one
# path per line (only direct tests/testthat/<file> entries count); if it is
# missing, only files absent from the baseline are treated as new and changed
# files are not flagged. $OPAL_TEST_TIMES_BASELINE and $OPAL_TEST_DIR (the
# directory of the test files, for removed-file detection) default to
# tests/testthat/_test-times.csv and tests/testthat.

TOTAL_GROWTH_WARN <- 0.25 # normalised suite total, against the baseline
TOTAL_RAW_WARN <- 0.60    # raw suite total: backstop for a uniform slowdown
FILE_SECONDS_WARN <- 60   # one new or changed file (normalised seconds)
FILE_GROWTH_MIN_S <- 15   # a changed file must also grow by this many seconds
FILE_GROWTH_MIN_REL <- 0.25 # ... and by this fraction, whichever is larger
SPEED_MIN_REF_FILES <- 8  # reference files needed to estimate runner speed
SPEED_MIN_REF_SECONDS <- 5
TOP_N <- 15

read_times <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return(NULL)
  # Every line must have as many fields as the header: a row pasted from a
  # 4-column artifact into a 3-column file is refused, not shifted.
  n <- tryCatch(utils::count.fields(path, sep = ",", quote = "\"", comment.char = "#", blank.lines.skip = TRUE),
                error = function(e) NULL)
  if (is.null(n) || !length(n) || any(n != n[1])) return(NULL)
  x <- tryCatch(
    utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE, row.names = NULL),
    error = function(e) NULL
  )
  if (is.null(x) || !all(c("file", "seconds") %in% names(x))) return(NULL)
  x[, c("file", "seconds")]
}

# Why read_times(path) returned NULL, for the summary note.
times_problem <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) return("file not found")
  n <- tryCatch(utils::count.fields(path, sep = ",", quote = "\"", comment.char = "#", blank.lines.skip = TRUE),
                error = function(e) NULL)
  if (is.null(n)) return("file unreadable")
  if (!length(n)) return("file empty")
  if (any(n != n[1])) return("column-count mismatch: rows have a different number of fields than the header")
  x <- tryCatch(utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE, row.names = NULL),
                error = function(e) NULL)
  if (is.null(x)) return("file unreadable")
  "missing `file` or `seconds` column"
}

# Drops rows with a missing or non-numeric time and repeated files (the
# first row is kept); returns the cleaned table and notes about what went.
clean_times <- function(x, what) {
  notes <- character()
  x$seconds <- suppressWarnings(as.numeric(x$seconds))
  no_file <- is.na(x$file) | !nzchar(trimws(as.character(x$file)))
  x$seconds[!is.finite(x$seconds) | x$seconds < 0] <- NA
  no_time <- is.na(x$seconds) & !no_file
  if (any(no_file)) {
    notes <- c(notes, sprintf("%d %s row(s) with a missing file name were ignored.", sum(no_file), what))
  }
  if (any(no_time)) {
    notes <- c(notes, sprintf("%d %s row(s) with a missing, non-numeric or negative time were ignored.", sum(no_time), what))
  }
  x <- x[!(no_file | no_time), ]
  dup <- duplicated(x$file)
  if (any(dup)) {
    notes <- c(notes, sprintf("%d repeated %s row(s) were ignored.", sum(dup), what))
    x <- x[!dup, ]
  }
  list(data = x, notes = notes)
}

# GitHub workflow-command escaping for annotation text, and Markdown table cells.
esc_annotation <- function(x) {
  x <- gsub("%", "%25", x, fixed = TRUE)
  x <- gsub("\r", "%0D", x, fixed = TRUE)
  gsub("\n", "%0A", x, fixed = TRUE)
}
esc_cell <- function(x) gsub("|", "\\|", x, fixed = TRUE)

# Returns list(summary = <markdown lines>, warnings = <annotation lines>).
#
# `changed` is the list of test files changed in the PR (NULL when there is no
# PR diff: push runs, or the diff failed). With it, only those files count as
# new or changed; without it, files absent from the baseline count as new.
#
# Runner speed varies by about +-25% between hosted runs and affects every
# file alike, so times are normalised by `speed`, the median current/baseline
# ratio over reference files (in both, not new or changed, at least 5 s in the
# baseline; at least 8 of them, else speed is 1).
#
# `existing` lists the test files present in the checkout. A baseline file
# with no time in this run that is no longer there was removed, split or
# renamed by the PR and stays in the baseline total (so a split is not
# growth); one that is still there did not run (a failed or partial run) and
# is left out. NULL means unknown: all such files are treated as not run.
test_times_report <- function(current, baseline = NULL, changed = NULL, existing = NULL,
                              baseline_problem = NULL) {
  notes <- character()
  warnings <- character()
  if (is.null(current) || !nrow(current)) {
    return(list(
      summary = c("## Test times", "", "No per-file test times were recorded."),
      warnings = character()
    ))
  }
  cl <- clean_times(current, "current")
  current <- cl$data
  notes <- c(notes, cl$notes)
  if (!nrow(current)) {
    return(list(
      summary = c("## Test times", "", "No per-file test times were recorded.",
                  if (length(notes)) c("", paste0("_", notes, "_")), ""),
      warnings = character()
    ))
  }
  if (is.null(baseline)) {
    notes <- c(notes, paste0("No baseline (`tests/testthat/_test-times.csv`) was readable",
      if (!is.null(baseline_problem)) paste0(" (", baseline_problem, ")"), "; changes are not shown."))
    baseline <- data.frame(file = character(), seconds = numeric())
  } else {
    bl <- clean_times(baseline, "baseline")
    baseline <- bl$data
    notes <- c(notes, bl$notes)
  }
  have_diff <- !is.null(changed)
  if (!have_diff) {
    notes <- c(notes, "No PR diff is available (a push run, or the diff failed): files absent from the baseline count as new, changed files are not flagged.")
    changed <- character()
  }
  has_baseline <- nrow(baseline) > 0
  current$base <- baseline$seconds[match(current$file, baseline$file)]
  current$delta <- current$seconds - current$base
  is_new <- is.na(current$base) & has_baseline
  current$flagged <- if (have_diff) current$file %in% changed else is_new

  ref <- !is.na(current$base) & !current$flagged & current$base >= SPEED_MIN_REF_SECONDS
  speed <- 1
  if (sum(ref) >= SPEED_MIN_REF_FILES) {
    speed <- stats::median(current$seconds[ref] / current$base[ref])
  } else if (has_baseline) {
    notes <- c(notes, sprintf("Fewer than %d reference files, so runner speed is not estimated (factor 1).", SPEED_MIN_REF_FILES))
  }
  if (!is.finite(speed) || speed <= 0) speed <- 1
  current$norm <- current$seconds / speed

  cur_total <- sum(current$seconds)
  norm_total <- cur_total / speed
  # Baseline files with no time in this run (a failed or partial run, or
  # removed files) are left out of the baseline total.
  absent <- !baseline$file %in% current$file
  removed <- absent & !is.null(existing) & !baseline$file %in% existing
  base_total <- sum(baseline$seconds[!absent | removed])
  if (any(removed)) {
    notes <- c(notes, sprintf("%d baseline file(s) are no longer in tests/testthat (removed, split or renamed); they stay in the baseline total.", sum(removed)))
  }
  if (any(absent & !removed)) {
    notes <- c(notes, sprintf("%d baseline file(s) have no time in this run (failed or skipped) and are left out of the baseline total.", sum(absent & !removed)))
  }
  ask <- if (have_diff) " Add a `Test-time rationale:` line to the PR text." else ""
  where <- if (have_diff) "in this PR" else "in the baseline"
  if (base_total > 0 && norm_total > base_total * (1 + TOTAL_GROWTH_WARN)) {
    warnings <- c(warnings, sprintf(
      "::warning title=Test time::Test suite total %.0f s (%.0f s after adjusting for runner speed %.2f) is %.0f%% above the dev baseline (%.0f s).%s",
      cur_total, norm_total, speed, 100 * (norm_total / base_total - 1), base_total, ask
    ))
  } else if (base_total > 0 && cur_total > base_total * (1 + TOTAL_RAW_WARN)) {
    warnings <- c(warnings, sprintf(
      "::warning title=Test time::Test suite total %.0f s is %.0f%% above the dev baseline (%.0f s), more than a runner-speed difference explains.%s",
      cur_total, 100 * (cur_total / base_total - 1), base_total, ask
    ))
  }
  new_slow <- current$flagged & is.na(current$base) & current$norm > FILE_SECONDS_WARN
  chg_slow <- current$flagged & !is.na(current$base) & current$norm > FILE_SECONDS_WARN &
    (current$norm - current$base) > pmax(FILE_GROWTH_MIN_S, FILE_GROWTH_MIN_REL * current$base)
  slow <- current[new_slow | chg_slow, ]
  for (i in seq_len(nrow(slow))) {
    warnings <- c(warnings, sprintf(
      "::warning title=Test time::%s took %.0f s (%.0f s adjusted; over %d s) and is %s.%s",
      esc_annotation(slow$file[i]), slow$seconds[i], slow$norm[i], FILE_SECONDS_WARN,
      if (is.na(slow$base[i])) paste("new", if (have_diff) "in this PR" else "(not in the baseline)")
      else sprintf("%.0f s above its baseline", slow$norm[i] - slow$base[i]),
      ask
    ))
  }

  top <- utils::head(current[order(-current$seconds), ], TOP_N)
  fmt <- function(x, digits = 1) formatC(x, format = "f", digits = digits)
  rows <- sprintf(
    "| %s | %s | %s | %s |", esc_cell(top$file), fmt(top$seconds),
    ifelse(is.na(top$base), "-", fmt(top$base)),
    ifelse(is.na(top$base), if (has_baseline) "new" else "-", sprintf("%+.1f", top$norm - top$base))
  )
  pct <- if (base_total > 0) {
    sprintf(" The baseline's %.0f s: raw %+.0f%%, adjusted for runner speed (%.2f) %+.0f%%.",
            base_total, 100 * (cur_total / base_total - 1), speed, 100 * (norm_total / base_total - 1))
  } else ""
  summary <- c(
    "## Test times", "",
    sprintf("Suite total: %.0f s over %d files.%s", cur_total, nrow(current), pct), "",
    sprintf("The %d slowest files:", nrow(top)), "",
    "| File | Seconds | Baseline | Change (s, runner-adjusted) |", "|---|---:|---:|---:|", rows, ""
  )
  if (length(warnings)) {
    summary <- c(summary, sprintf("**%s (the check still passes).**%s",
      if (length(warnings) > 1) "Warnings were raised" else "A warning was raised",
      if (have_diff) " Explain with a `Test-time rationale:` line in the PR text." else ""), "")
  }
  if (length(notes)) summary <- c(summary, paste0("_", notes, "_"), "")
  list(summary = summary, warnings = warnings)
}

# Direct tests/testthat/<file> entries of a changed-files list, as file names
# (subdirectories such as _snaps/ and other paths are not test files).
changed_test_files <- function(paths) {
  paths <- gsub("\\", "/", trimws(paths), fixed = TRUE)
  paths <- paths[nzchar(paths)]
  keep <- !grepl("/", paths, fixed = TRUE) | grepl("^tests/testthat/[^/]+$", paths)
  basename(paths[keep])
}

main <- function(args = commandArgs(TRUE)) {
  out <- tryCatch({
    current <- read_times(args[1])
    baseline_path <- Sys.getenv("OPAL_TEST_TIMES_BASELINE", "tests/testthat/_test-times.csv")
    baseline <- read_times(baseline_path)
    problem <- if (is.null(baseline)) times_problem(baseline_path)
    changed <- if (length(args) >= 2 && file.exists(args[2])) {
      changed_test_files(readLines(args[2], warn = FALSE))
    } else NULL
    test_dir <- Sys.getenv("OPAL_TEST_DIR", "tests/testthat")
    existing <- if (dir.exists(test_dir)) list.files(test_dir) else NULL
    test_times_report(current, baseline, changed, existing, problem)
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
