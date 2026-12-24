# What opal_build() passes on to the bundled-map message (#379). The test builds
# the WCPO bigeye model.

test_that("opal_build() says which arguments were given and whether parameters were", {
  skip_on_cran()
  data <- opal_baseline_data
  data$k_mult_ages <- c(2L, 3L)
  out <- spec379_capture(
    opal_build(opal_obj(data, model = "baseline", metadata = list(note = "x"))),
    "obj_bundled_map_unused")
  expect_identical(out$n, 1L)
  expect_match(out$text, "also give your `metadata`", fixed = TRUE)
  # `parameters` was not supplied: the call makes them, and needs no object.
  call <- spec379_calls(out$text, start = "opal_obj(")
  call <- call[grepl("opal_baseline_map", call)]
  expect_length(call, 1L)
  expect_match(call, "parameters = get_parameters(data, \"baseline\")", fixed = TRUE)
  env <- list2env(list(data = data), parent = globalenv())
  x <- spec379_quiet(eval(parse(text = call), env))
  expect_length(x$map$log_k_mult, 2)
})
