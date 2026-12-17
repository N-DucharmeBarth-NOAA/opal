# This file is part of the standard setup for testthat.
# It is recommended that you do not modify it.
#
# Where should you do additional test configuration?
# Learn more about the roles of various files in:
# * https://r-pkgs.org/testing-design.html#sec-tests-files-overview
# * https://testthat.r-lib.org/articles/special-files.html

library(testthat)
library(opal)

# Per-file test times (#329). With OPAL_TEST_TIMES_FILE set (the release
# R CMD check job in CI), a second reporter writes
# file,seconds,test_seconds,expectations to that path while the default
# reporter runs unchanged, so the suite runs once. `seconds` is the file's
# wall time (including code outside test_that()), `test_seconds` the sum over
# its tests, `expectations` testthat's count of expectations.
# With the variable unset this is exactly test_check("opal"). (With it set the
# default reporter is CheckReporter, as test_check() uses unless the option
# testthat.default_check_reporter says otherwise.)
# Resolved now, while the working directory is tests/: testthat changes it
# to tests/testthat before the reporter writes.
times_file <- Sys.getenv("OPAL_TEST_TIMES_FILE", "")
if (nzchar(times_file) && !grepl("^([/~]|[A-Za-z]:)", times_file)) {
  times_file <- file.path(getwd(), times_file)
}
if (nzchar(times_file) && nzchar(system.file(package = "R6"))) {
  # getExportedValue(): R6 is only a dependency of testthat, so R CMD check
  # would otherwise note an undeclared package.
  TimesReporter <- getExportedValue("R6", "R6Class")(
    "TimesReporter",
    inherit = testthat::ListReporter,
    public = list(
      t0 = NULL, fname = NULL, wall = NULL,
      start_file = function(filename) {
        super$start_file(filename)
        self$fname <- filename
        self$t0 <- unname(proc.time()[["elapsed"]])
      },
      end_file = function() {
        wall <- unname(proc.time()[["elapsed"]]) - self$t0
        self$wall <- c(self$wall, stats::setNames(wall, self$fname))
        super$end_file()
      },
      end_reporter = function() {
        super$end_reporter()
        try({
          res <- as.data.frame(self$get_results())
          secs <- tapply(res$real, res$file, sum)
          n <- tapply(res$nb, res$file, sum)
          # a file run twice has two wall times: sum them, first-seen order
          files <- unique(names(self$wall))
          wall <- vapply(files, function(f) sum(self$wall[names(self$wall) == f]), numeric(1))
          out <- data.frame(
            file = files,
            seconds = round(unname(wall), 2),
            test_seconds = round(as.numeric(secs[files]), 2),
            expectations = as.integer(n[files])
          )
          utils::write.csv(out, times_file, row.names = FALSE)
        }, silent = TRUE)
      }
    )
  )
  reporter <- testthat::MultiReporter$new(
    list(testthat::CheckReporter$new(), TimesReporter$new())
  )
  # MultiReporter claims parallel support, but TimesReporter keeps scalar
  # per-file state: do not let testthat run it in parallel workers.
  reporter$capabilities$parallel_support <- FALSE
  test_check("opal", reporter = reporter)
} else {
  test_check("opal")
}
