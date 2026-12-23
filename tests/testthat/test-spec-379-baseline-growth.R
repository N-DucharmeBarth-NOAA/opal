# Specification tests of #379, point 4, the other growth options.

spec379_growth <- function(option) {
  data <- opal_baseline_data
  data[names(option)] <- option
  data
}

test_that("Richards growth with default parameters says the map was not used", {
  data <- spec379_growth(list(growth_model = "richards"))
  out <- spec379_capture(opal_build(opal_obj(data, model = "baseline")),
                         "obj_bundled_map_unused")
  expect_identical(out$n, 1L)
  expect_match(out$text, "richards_b", fixed = TRUE)
  expect_match(out$text, "map")
  expect_match(out$text, "bounds")
})

test_that("SD growth variability says the map was not used", {
  data <- spec379_growth(list(growth_sd_model = "sd"))
  out <- spec379_capture(opal_build(opal_obj(data, model = "baseline")),
                         "obj_bundled_map_unused")
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_SD1", fixed = TRUE)
})
