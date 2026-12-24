# The bundled WCPO bigeye model in its own layout says nothing (#379). The test
# builds it.

test_that("the bundled baseline layout is silent", {
  skip_on_cran()
  out <- spec379_capture(opal_build(opal_obj(opal_baseline_data, model = "baseline")),
                         "obj_bundled_map_unused")
  expect_identical(out$n, 0L)
})
