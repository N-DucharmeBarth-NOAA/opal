# The bundled Opakapaka example and the fixed copy of its earlier inputs (#433).

test_that("the fixed copy holds the inputs that the example had in opal 0.2.0 to 0.2.4", {
  expect_identical(opaka_fixed_inputs(), opaka_quickstart_inputs())
  # That of the comparison with opal 0.2.1 (helper-reference.R).
  expect_identical(reference_inputs("opaka")[c("data", "parameters", "map")], opaka_fixed_inputs())
})
