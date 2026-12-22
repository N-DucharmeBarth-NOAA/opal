# Write the stored 0.2.1 values that the equality tests fall back on without the
# reference library (#307): tests/testthat/_reference/opal-0.2.1.rds. Run from
# the repository root, after dev/install-reference-library.R:
#
#   Rscript dev/update-reference-values.R
#
# Explicit regeneration only; never run by a test. Needed when the inputs of a
# bundled model change. The current package only builds the inputs; every value
# comes from opal 0.2.1. Takes about four minutes.
source("tests/testthat/helper-benchmark.R")
source("tests/testthat/helper-reference.R")
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)

library_path <- reference_library()
if (is.na(library_path)) stop(attr(library_path, "reason"), call. = FALSE)

models <- lapply(stats::setNames(nm = reference_models()), function(model) {
  message("Evaluating opal 0.2.1: ", model)
  record <- reference_values(model)
  record$points <- lapply(record$points, function(point) {
    point$values <- lapply(point$values[reference_quantities()], as.vector)
    stopifnot(all(is.finite(unlist(point$values))))
    point
  })
  record$inputs_hash <- reference_inputs_hash(reference_inputs(model))
  record
})
stored <- list(
  meta = list(
    created = format(Sys.time(), tz = "UTC", usetz = TRUE),
    sha = reference_sha(),
    RTMB = as.character(utils::packageVersion("RTMB")),
    R = R.version.string,
    platform = R.version$platform,
    inputs_hash = vapply(models, `[[`, "", "inputs_hash")),
  models = models)
output <- "tests/testthat/_reference/opal-0.2.1.rds"
saveRDS(stored, output, version = 3L, compress = "xz")
message("Wrote ", output, " (", round(file.size(output) / 1000), " kB)")
