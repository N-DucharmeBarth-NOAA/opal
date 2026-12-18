# Deliberate baseline maintenance, never run automatically by benchmark tests.
root <- Sys.getenv("OPAL_BENCHMARK_ROOT", getwd())
Sys.setenv(OPAL_BENCHMARK_ROOT = normalizePath(root, mustWork = TRUE))
source(file.path(root, "tests/testthat/helper-benchmark.R"))
args <- commandArgs(trailingOnly = TRUE)
iterations <- if (length(args)) as.integer(args[[1L]]) else 20L
library <- Sys.getenv("OPAL_BENCHMARK_LIBRARY", "")
if (!nzchar(library)) library <- NULL
results <- run_benchmarks(cases = benchmark_script_cases(), library = library,
                         iterations = iterations)
metadata <- attr(results, "benchmark_metadata")
metadata$iterations <- iterations
metadata$idle_hwm_bytes <- attr(results, "idle_hwm_bytes")
metadata$library <- library
path <- file.path(root, "tests/testthat/_benchmark/baseline.rds")
dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
previous <- NULL
subset <- !setequal(unique(results$case),
                    setdiff(benchmark_full_case_set(), benchmark_r_side_cases()))
if (file.exists(path)) {
  previous <- readRDS(path)
  key <- function(x) paste(x$case, x$metric, sep = "\r")
  retained <- previous$results[!key(previous$results) %in% key(results), ]
  results <- rbind(retained, results)
}
# `cpu_models` lists the CPUs of the runs behind the baseline; after repeated subset
# runs it is an upper bound (a CPU of a replaced case may stay listed).
metadata <- benchmark_updated_metadata(if (is.null(previous)) NULL else previous$metadata,
                                       metadata, subset)
instructions_path <- if (length(args) > 1L) args[[2L]] else
  Sys.getenv("OPAL_BENCHMARK_INSTRUCTIONS", "")
metadata <- benchmark_retain_instruction_metadata(
  metadata, if (is.null(previous)) NULL else previous$metadata, instructions_path)
if (nzchar(instructions_path)) {
  # Optional second argument (or environment variable): measured instructions.rds
  # from dev/run-benchmark-instructions.R, never fabricated calibration values.
  merged <- benchmark_merge_instructions(
    results, metadata, readRDS(instructions_path),
    list(artifact = normalizePath(instructions_path, mustWork = TRUE),
         md5 = unname(tools::md5sum(instructions_path))))
  results <- merged$results
  metadata <- merged$metadata
}
benchmark_check_baseline(results)
saveRDS(list(results = results, metadata = metadata), path, version = 3)
message("Measured baseline written to ", path, "; review provenance before committing.")
