# The printed "keep the bundled map" call: the added parameters stay fixed, as
# get_map() fixes them, and only the bounds are then named.

test_that("the printed bundled-map call does not estimate the added parameters", {
  data <- opal_baseline_data
  data$k_mult_ages <- c(2L, 3L)
  parameters <- spec379_quiet(get_parameters(data = data, model = "opal_baseline"))
  out <- spec379_capture(opal_build(opal_obj(data, parameters, model = "baseline")),
                         "obj_bundled_map_unused")
  call <- spec379_calls(out$text, start = "opal_obj(")
  call <- call[grepl("opal_baseline_map", call)]
  expect_identical(length(call), 1L)
  env <- new.env(parent = globalenv())
  env$data <- data
  env$parameters <- parameters
  kept <- spec379_capture(opal_build(eval(parse(text = call), envir = env)),
                          "obj_bundled_map_unused")
  active <- kept$value$build$active_names
  expect_identical(sum(grepl("par_sel", active)), 21L)
  expect_identical(sum(grepl("log_k_mult", active)), 0L)
  expect_identical(kept$n, 1L)
  expect_match(kept$text, "bounds")
  expect_no_match(kept$text, "opal_baseline_map[", fixed = TRUE)
})
