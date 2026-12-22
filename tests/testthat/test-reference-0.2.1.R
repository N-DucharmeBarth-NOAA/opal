# The current engine against opal 0.2.1 on every bundled model, bit for bit:
# objective, gradient, the whole report and the ADREPORT values, at the start
# values and at a perturbed vector (#307). Without the reference library
# (dev/install-reference-library.R) the main quantities are compared with
# stored values and the test shows as skipped. The three larger models need
# OPAL_EXTENDED_TESTS=true; the CI job (reference.yaml) runs all four.

for (model in reference_models()) {
  test_that(sprintf("the current engine reproduces opal 0.2.1 (%s)", model), {
    # covr sets R_COVR. Its job has no reference library and would build the
    # large models only to compare them with stored values.
    skip_if(identical(Sys.getenv("R_COVR"), "true") && model %in% reference_heavy_models(),
            sprintf(paste("Not compared with opal 0.2.1 (%s): left out of the coverage run;",
                          "the reference job runs it."), model))
    expect_matches_reference(
      function() reference_record(reference_objective(reference_inputs(model))),
      model = model, quantities = "all")
  })
}
