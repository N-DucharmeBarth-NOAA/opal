skip_if_not_selftest <- function() {
  testthat::skip_if_not(
    identical(Sys.getenv("OPAL_SELFTEST"), "true"),
    "Set OPAL_SELFTEST=true to run simulation self-tests"
  )
}

reference_tolerance <- function() {
  as.numeric(Sys.getenv("OPAL_REFERENCE_TOL", "1e-6"))
}

skip_if_not_benchmark <- function() {
  testthat::skip_if_not(
    identical(Sys.getenv("OPAL_BENCHMARK"), "true"),
    "Set OPAL_BENCHMARK=true to run performance benchmarks"
  )
}

# Tests that are heavy end to end runs (a full refit of the bundled WCPO bigeye
# model, about 3 min) run only where OPAL_EXTENDED_TESTS=true: the test-coverage
# workflow sets it, so every pull request runs them once; R-CMD-check does not.
skip_unless_extended <- function() {
  testthat::skip_if_not(
    identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true"),
    "Set OPAL_EXTENDED_TESTS=true to run the extended (heavy end-to-end) tests"
  )
}
