# Specification tests of #379, point 4: what was supplied, and the bundled
# layout.

spec379_map_id <- "obj_bundled_map_unused"

spec379_kmult <- function() {
  data <- opal_baseline_data
  data$k_mult_ages <- c(2L, 3L)
  list(data = data,
       parameters = spec379_quiet(get_parameters(data = data, model = "opal_baseline")))
}

spec379_sel_free <- function(x) sum(x$build$active_names |> grepl(pattern = "par_sel"))

test_that("map and bounds both supplied: silent; one supplied: the other is named", {
  case <- spec379_kmult()
  map <- spec379_quiet(get_map(case$parameters))
  built <- spec379_capture(
    opal_build(opal_obj(case$data, case$parameters, map = map, model = "baseline")),
    spec379_map_id)
  expect_identical(built$n, 1L)
  expect_match(built$text, "bounds")
  bounds <- built$value$bounds
  both <- spec379_capture(
    opal_build(opal_obj(case$data, case$parameters, map = map, bounds = bounds,
                        model = "baseline")), spec379_map_id)
  expect_identical(both$n, 0L)
})
