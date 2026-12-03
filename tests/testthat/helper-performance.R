benchmark_ratio_ci <- function(base, head, replicates = 2000L, seed = 163L) {
  if (length(base) != length(head) || length(base) < 5L ||
      any(!is.finite(c(base, head))) || any(c(base, head) <= 0)) {
    stop("A/B comparison needs at least five paired, positive finite rounds")
  }
  old_seed <- if (exists(".Random.seed", .GlobalEnv)) .GlobalEnv$.Random.seed else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, .GlobalEnv)
    }
  })
  set.seed(seed)
  ratios <- replicate(replicates, {
    idx <- sample.int(length(base), replace = TRUE)
    median(head[idx]) / median(base[idx])
  })
  c(ratio = median(head) / median(base),
    lower = unname(quantile(ratios, 0.025)),
    upper = unname(quantile(ratios, 0.975)))
}

benchmark_waivable_failures <- function(failures) {
  !any(failures$metric %in% c(benchmark_count_metrics(), "instructions",
                               "objective_outcome", "convergence"))
}

# One line per enforced failure. Opakapaka count rows (paired_counts TRUE)
# gate the median of the per-start HEAD/BASE ratios, which need not equal the
# ratio of the median counts also shown; unpaired starts gate the latter.
benchmark_failure_details <- function(failures, tolerance, paired_counts = NA,
                                      objective_tolerance = 1e-6) {
  vapply(seq_len(nrow(failures)), function(i) {
    x <- failures[i, ]
    if (x$metric == "objective_outcome") {
      return(sprintf("%s: HEAD ended worse than BASE from %d starts and better from %d (relative tolerance %g)",
                     x$case, as.integer(x$observed), as.integer(x$baseline),
                     objective_tolerance))
    }
    if (x$metric == "convergence") {
      return(sprintf("%s: %d HEAD fits failed (did not converge or non-finite) vs %d allowed",
                     x$case, as.integer(x$observed), as.integer(x$baseline)))
    }
    if (x$case == "opaka_fit" && x$metric %in% benchmark_count_metrics() &&
        !is.na(paired_counts)) {
      statistic <- if (paired_counts) {
        "median per-start HEAD/BASE ratio"
      } else {
        "HEAD/BASE ratio of median counts (starts not paired: starting values differ)"
      }
      return(sprintf("%s %s: %s %.3f (limit %.3f); median counts %.6g vs base %.6g",
                     x$case, x$metric, statistic, x$ratio, 1 + tolerance,
                     x$observed, x$baseline))
    }
    sprintf("%s %s: %.6g vs base %.6g (%+.1f%%; limit +%.1f%%)",
            x$case, x$metric, x$observed, x$baseline, 100 * (x$ratio - 1),
            100 * tolerance)
  }, character(1))
}

benchmark_instruction_count <- function(path) {
  lines <- readLines(path, warn = FALSE)
  events <- grep("^events:", lines, value = TRUE)
  summary <- grep("^summary:", lines, value = TRUE)
  if (length(events) != 1L || length(summary) != 1L) {
    stop("Missing Cachegrind events/summary in ", path)
  }
  names <- strsplit(trimws(sub("^events:", "", events)), "\\s+")[[1]]
  values <- as.numeric(strsplit(trimws(sub("^summary:", "", summary)), "\\s+")[[1]])
  value <- values[match("Ir", names)]
  if (length(value) != 1L || !is.finite(value) || value <= 0) {
    stop("Invalid Cachegrind instruction count")
  }
  value
}
