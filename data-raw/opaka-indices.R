# The two abundance indices of the Opakapaka example, with observation error (#433).
# Run from the package root with:
#   Rscript data-raw/opaka-indices.R
#
# The indices that Stock Synthesis gave are those that its estimation model expects, without any
# error, so a model fitted them far more closely than it assumed. Here each value is multiplied by
# a lognormal error with the standard deviations of the earlier simulated data of this example,
# 0.2 for the commercial index and 0.15 for the survey. opaka_quickstart_inputs() gives the model
# the same two (`log_cpue_tau`). The seed is the first year of the data; it was fixed before
# anything was fitted to its draw, and is not to be chosen by the fit.

index_sd <- c(0.2, 0.15)
index_seed <- 1949

# The values without error are kept in the fixed copy of the example's earlier inputs.
fixed <- readRDS("tests/testthat/_fixtures/opaka-inputs-fixed.rds")$data$cpue_data
load("data/opaka_data.rda")
rows <- opaka_data$cpue_data
stopifnot(identical(rows[names(rows) != "value"], fixed[names(rows) != "value"]))

set.seed(index_seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
opaka_data$cpue_data$value <- fixed$value * exp(rnorm(nrow(fixed), 0, index_sd[fixed$index]))
save(opaka_data, file = "data/opaka_data.rda", compress = "xz", version = 2)

# The comparison object without its empty third element: `em` itself is the run without platoons.
load("data/opaka_truth.rda")
opaka_truth <- opaka_truth[c("om", "em")]
save(opaka_truth, file = "data/opaka_truth.rda", compress = "xz", version = 2)
