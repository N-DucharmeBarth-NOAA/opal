# Shared, cached fixtures for the bundled WCPO bigeye model tests (#321). Building
# its runtime costs 15-25 s, so tests that only evaluate the model share one.

baseline_objective <- 4087.164083

# The bundled lists as an unbuilt object (the explicit-lists path).
baseline_obj <- function() {
  if (is.null(.opal_test_cache$baseline_obj)) {
    .opal_test_cache$baseline_obj <- suppressMessages(suppressWarnings(
      opal_obj(data = opal_baseline_data, parameters = opal_baseline_parameters,
               map = opal_baseline_map)))
  }
  .opal_test_cache$baseline_obj
}

# The default path, `opal_obj(data, model = "baseline")`, built once per session.
baseline_built <- function() {
  if (is.null(.opal_test_cache$baseline_built)) {
    .opal_test_cache$baseline_built <- opal_build(
      opal_obj(opal_baseline_data, model = "baseline"))
  }
  .opal_test_cache$baseline_built
}

# Its runtime, shared by the tests that only evaluate the model (read-only: do not
# mutate it; a test that changes the data builds its own).
baseline_runtime <- function() opal_rtmb(baseline_built())
