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
# R CMD check job in CI), a second reporter writes file,seconds,tests to that
# path while the default reporter runs unchanged, so the suite runs once.
# With the variable unset this is exactly test_check("opal").
times_file <- Sys.getenv("OPAL_TEST_TIMES_FILE", "")
if (nzchar(times_file) && nzchar(system.file(package = "R6"))) {
  # getExportedValue(): R6 is only a dependency of testthat, so R CMD check
  # would otherwise note an undeclared package.
  TimesReporter <- getExportedValue("R6", "R6Class")(
    "TimesReporter",
    inherit = testthat::ListReporter,
    public = list(
      end_reporter = function() {
        super$end_reporter()
        try({
          res <- as.data.frame(self$get_results())
          secs <- tapply(res$real, res$file, sum)
          n <- tapply(res$nb, res$file, sum)
          out <- data.frame(
            file = names(secs), seconds = round(as.numeric(secs), 2),
            tests = as.integer(n[names(secs)])
          )
          utils::write.csv(out, times_file, row.names = FALSE)
        }, silent = TRUE)
      }
    )
  )
  test_check("opal", reporter = testthat::MultiReporter$new(
    list(testthat::CheckReporter$new(), TimesReporter$new())
  ))
} else {
  test_check("opal")
}
