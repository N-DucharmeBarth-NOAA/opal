# With default parameters the user has no `parameters` object: a printed call
# must run all the same, or not be printed.

test_that("a printed call runs when the parameters were not supplied", {
  data <- opal_baseline_data
  data$growth_model <- "richards"
  out <- spec379_capture(opal_build(opal_obj(data, model = "baseline")),
                         "obj_bundled_map_unused")
  expect_identical(out$n, 1L)
  calls <- spec379_calls(out$text, start = "opal_obj(")
  calls <- calls[grepl("opal_baseline_map", calls)]
  env <- new.env(parent = baseenv())
  env$data <- data
  env$opal_obj <- opal_obj
  env$opal_baseline_map <- opal_baseline_map
  env$get_parameters <- get_parameters
  env$intersect <- intersect
  for (call in calls) {
    expect_no_error(spec379_quiet(eval(parse(text = call), envir = env)))
  }
  succeed()
})
