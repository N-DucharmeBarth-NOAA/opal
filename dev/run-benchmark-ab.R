# The head checkout supplies the harness for both installed package versions.
benchmark_ab_main <- function() {
  root <- normalizePath(Sys.getenv("OPAL_BENCHMARK_ROOT", "."))
  # The measured children skip the R-side allocation probe and io_yft_setup's
  # warm-up in this layer; the child reads the layer from the environment.
  Sys.setenv(OPAL_BENCHMARK_LAYER = "timing-ab")
  source(file.path(root, "tests/testthat/helper-benchmark.R"))
  source(file.path(root, "tests/testthat/helper-performance.R"))
  libraries <- c(base = Sys.getenv("OPAL_BENCHMARK_BASE_LIBRARY"),
                 head = Sys.getenv("OPAL_BENCHMARK_HEAD_LIBRARY"))
  if (any(!dir.exists(libraries))) stop("Both installed A/B libraries are required")
  rounds <- as.integer(Sys.getenv("OPAL_BENCHMARK_ROUNDS", "10"))
  if (!is.finite(rounds) || rounds < 5L) stop("At least five A/B rounds are required")
  timing_cases <- benchmark_timing_cases()
  count_cases <- benchmark_count_cases()
  # A case is compared only when both libraries have its data sets; BASE can
  # predate them. Skipped cases are listed in the summary.
  # Only BASE may lack them: the harness is HEAD's, so a HEAD without a case's
  # data sets or functions stops the run instead of dropping the case.
  skipped <- benchmark_base_skips(
    benchmark_missing_datasets(union(timing_cases, count_cases), libraries))
  if (nrow(skipped)) {
    message("Skipping benchmark cases without their data sets or functions in both libraries: ",
            paste(unique(skipped$case), collapse = ", "))
  }
  timing_cases <- setdiff(timing_cases, skipped$case)
  count_cases <- setdiff(count_cases, skipped$case)
  if (!length(timing_cases)) stop("No timing case has its data sets or functions in both libraries")
  out <- Sys.getenv("OPAL_BENCHMARK_OUT", file.path(root, "benchmark-out"))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  measurements <- list()
  fit_starts <- list()
  count_elapsed <- 0
  extra_count_elapsed <- 0
  # Each library needs one fresh idle reference, as in the multi-case runner.
  idle <- setNames(vector("list", length(libraries)), names(libraries))
  measure <- function(case, version, iterations, round, position,
                      hold = benchmark_round_hold(round), step = 1L) {
    elapsed <- system.time(value <- run_benchmarks(
      cases = case, library = libraries[[version]], iterations = iterations,
      idle = idle[[version]], count_starts = round == 0L, hold = hold))
    if (round == 0L && case == "opaka_fit") {
      count_elapsed <<- count_elapsed + elapsed[["elapsed"]]
      extra_count_elapsed <<- extra_count_elapsed +
        attr(value, "fit_starts_extra_seconds")[[case]]
      fit_starts[[version]] <<- attr(value, "fit_starts")[[case]]
    }
    idle[[version]] <<- attr(value, "benchmark_idle")
    value$round <- round
    value$version <- version
    value$position <- position
    value$held_mb <- hold
    value$step <- step
    measurements[[length(measurements) + 1L]] <<- value
    # Preserve partial results even when a later benchmark fails.
    write.csv(do.call(rbind, measurements), file.path(out, "rounds.csv"),
              row.names = FALSE)
  }
  measure_round <- function(case, round, ...) {
    # Alternate which revision runs first so within-pair drift cancels.
    order <- if (round %% 2L) names(libraries) else rev(names(libraries))
    for (position in seq_along(order)) {
      single <- grepl("_fit$", case) || case %in% benchmark_single_run_cases()
      measure(case, order[[position]], if (single) 1L else 20L, round, position, ...)
    }
  }
  for (case in timing_cases) {
    for (round in seq_len(benchmark_case_rounds(case, rounds))) measure_round(case, round)
  }
  # Count measurements use paired starts on the same runner.
  for (case in count_cases) {
    for (position in seq_along(libraries)) {
      measure(case, names(libraries)[[position]], 1L, 0L, position)
    }
  }
  tolerance <- benchmark_tolerance()
  # Peak RSS over the limit: ten more amounts, and one decision on all rounds.
  second_step <- character()
  for (case in Filter(benchmark_has_second_step, timing_cases)) {
    first <- benchmark_peak_medians(do.call(rbind, measurements), case)
    if (!benchmark_peak_over(first, tolerance)) next
    done <- benchmark_case_rounds(case, rounds)
    holds <- benchmark_second_holds()
    for (i in seq_along(holds)) measure_round(case, done + i, hold = holds[[i]], step = 2L)
    all <- benchmark_peak_medians(do.call(rbind, measurements), case)
    text <- benchmark_second_step_text(case, done, first, all, tolerance)
    message(text)
    second_step <- c(second_step, text)
  }
  raw <- do.call(rbind, measurements)
  # The second step is for peak RSS only.
  raw <- raw[raw$step == 1L | raw$metric == "peak_rss_bytes", ]
  # Optimizer-path metrics come from the dedicated count comparison only.
  counts <- raw[raw$round == 0L & benchmark_path_metric(raw$case, raw$metric), ]
  raw <- raw[raw$round > 0L & !benchmark_path_metric(raw$case, raw$metric), ]
  results <- list()
  paired <- NULL
  if ("opaka_fit" %in% count_cases) {
    paired <- benchmark_compare_fit_starts(fit_starts$base, fit_starts$head, tolerance)
    results[[length(results) + 1L]] <- paired$results
    utils::write.csv(paired$details, file.path(out, "fit-starts.csv"), row.names = FALSE)
    saveRDS(fit_starts, file.path(out, "fit-starts.rds"))
    counts <- counts[!(counts$case == "opaka_fit" &
                         counts$metric %in% benchmark_count_metrics()), ]
  }
  for (case in unique(counts$case)) {
    x <- counts[counts$case == case, ]
    observed <- x[x$version == "head", c("case", "metric", "value", "units")]
    row <- compare_to_baseline(observed, x[x$version == "base", names(observed)],
                               tolerance, same_runner = TRUE)
    # Same-runner limits are all `tolerance`; keep the A/B columns uniform.
    row <- row[, c("case", "metric", "baseline", "observed", "ratio", "pass")]
    row$lower <- NA_real_
    row$upper <- NA_real_
    # A fit's allocation scales with its fn/gr calls, so it follows the
    # optimizer path like the counts: reported, not gated. Allocation per
    # evaluation is gated by the opaka_fn and opaka_gr timing cases.
    row$enforced <- case %in% benchmark_gated_count_cases() &
      row$metric != "mem_alloc_bytes"
    if (any(!row$pass & !row$enforced)) {
      warning(case, ": fit counts or allocation changed beyond tolerance (reported, not gated)")
    }
    results[[length(results) + 1L]] <- row
  }
  not_comparable <- character()
  for (case in unique(raw$case)) {
    values <- raw[raw$case == case, ]
    lost <- setdiff(values$metric[values$version == "base" &
                                    values$metric %in% benchmark_split_metrics()],
                    values$metric[values$version == "head"])
    if (length(lost)) {
      warning(case, ": HEAD has no adapter timing (", paste(lost, collapse = ", "),
              ") but BASE has; was the internal adapter renamed or removed?")
      not_comparable <- c(not_comparable, paste(case, lost))
    }
    for (metric in unique(values$metric)) {
      x <- values[values$metric == metric, ]
      base <- x$value[x$version == "base"]
      head <- x$value[x$version == "head"]
      # The setup split is reported, never gated, and is NA on a BASE without
      # the internal adapter. R-side cases skip the
      # allocation probe here (the memory job measures it), so their allocation
      # is NA.
      if (benchmark_ab_skips_metric(case, metric, base, head)) {
        if (metric %in% benchmark_split_metrics()) {
          not_comparable <- c(not_comparable, paste(case, metric))
        }
        next
      }
      if (metric == "median_seconds") {
        ci <- benchmark_ratio_ci(base, head)
        pass <- ci[["lower"]] <= 1 + tolerance
        if (ci[["ratio"]] > 1 + tolerance && pass) {
          warning(case, ": timing estimate exceeds tolerance but CI overlaps limit")
        }
        if (ci[["ratio"]] < 1 - tolerance) {
          message(case, ": timing improved by more than tolerance; refresh baseline")
        }
        row <- data.frame(case = case, metric = metric,
                          baseline = median(base), observed = median(head),
                          ratio = ci[["ratio"]], pass = pass,
                          lower = ci[["lower"]], upper = ci[["upper"]])
      } else {
        observed <- data.frame(case = case, metric = metric,
                               value = median(head), units = x$units[1])
        baseline <- observed
        baseline$value <- median(base)
        row <- compare_to_baseline(observed, baseline, tolerance, same_runner = TRUE)
        row <- row[, c("case", "metric", "baseline", "observed", "ratio", "pass")]
        row$lower <- NA_real_
        row$upper <- NA_real_
      }
      row$enforced <- !metric %in% benchmark_split_metrics()
      results[[length(results) + 1L]] <- row
    }
    # An R-only case's memory gates on peak RSS and peak heap together.
    if (benchmark_is_r_side(case)) {
      memory <- c("peak_rss_bytes", "peak_heap_bytes")
      medians <- function(version) {
        vapply(stats::setNames(memory, memory), function(metric) {
          stats::median(values$value[values$version == version & values$metric == metric])
        }, numeric(1))
      }
      rule <- benchmark_memory_rule(medians("base"), medians("head"), tolerance)
      results <- lapply(results, function(row) {
        if (row$case[1L] == case) row$enforced[row$metric %in% memory] <- rule$enforced
        row
      })
      if (length(rule$warning)) warning(case, ": ", rule$warning)
    }
  }
  results <- do.call(rbind, results)
  rownames(results) <- NULL
  metadata <- idle$head$metadata
  shas <- Sys.getenv(c(base = "OPAL_BENCHMARK_BASE_SHA", head = "OPAL_BENCHMARK_HEAD_SHA"),
                     unset = NA_character_)
  names(shas) <- names(libraries)
  metadata$ab_library_metadata <- benchmark_ab_library_metadata(idle, shas)
  metadata$comparison <- Sys.getenv("OPAL_BENCHMARK_COMPARISON", unset = NA_character_)
  metadata$pr_head_sha <- Sys.getenv("OPAL_BENCHMARK_PR_HEAD_SHA", unset = NA_character_)
  metadata$timing_cases <- timing_cases
  metadata$count_cases <- count_cases
  metadata$skipped_cases <- skipped
  metadata$gated_count_cases <- intersect(count_cases, benchmark_gated_count_cases())
  metadata$rounds <- rounds
  metadata$peak_rss_second_step <- second_step
  metadata$opaka_count_elapsed_seconds <- count_elapsed
  metadata$opaka_extra_starts_seconds <- extra_count_elapsed
  metadata$round_order <- "BASE first in odd rounds, HEAD first in even rounds"
  attr(results, "benchmark_metadata") <- metadata
  attr(results, "not_comparable") <- unique(not_comparable)
  write_benchmark_results(results, out)
  if (length(second_step)) {
    cat(paste(c("", "## Peak RSS: second step", "",
                "Over the limit after the rounds, so measured at ten more amounts held; the median",
                "of all rounds decides.", "", paste("-", second_step)), collapse = "\n"), "\n",
        file = file.path(out, "summary.md"), append = TRUE)
  }
  if (nrow(skipped)) {
    note <- c("", "## Skipped cases", "",
              paste("Not compared: a library lacks the data sets or functions these cases use",
                    "(e.g. a BASE release that predates them)."), "",
              "| case | library | missing data sets or functions |", "| --- | --- | --- |",
              paste0("| ", skipped$case, " | ", toupper(skipped$version), " | ",
                     skipped$missing, " |"))
    cat(paste(note, collapse = "\n"), "\n",
        file = file.path(out, "summary.md"), append = TRUE)
  }
  if (!is.null(paired)) {
    formatted <- format(paired$details, digits = 9, trim = TRUE)
    summary <- c("", "## Opakapaka paired starts", "",
                 if (paired$paired) {
                   paste("Count rows gate the median over starts of the per-start",
                         "HEAD/BASE ratios; baseline and observed are median counts.")
                 } else {
                   paste("BASE and HEAD starting values differ, so starts are not paired:",
                         "counts gate on the ratio of the median counts, failed fits on",
                         "their number, and the objective outcome is reported, not gated.")
                 }, "",
                 sprintf("Count measurements (both revisions, including process setup): %.2f seconds.",
                         count_elapsed),
                 sprintf("Additional seven starts per revision: %.2f seconds.", extra_count_elapsed), "",
                 paste0("| ", paste(names(formatted), collapse = " | "), " |"),
                 paste0("| ", paste(rep("---", ncol(formatted)), collapse = " | "), " |"),
                 paste0("| ", apply(formatted, 1L, paste, collapse = " | "), " |"))
    cat(paste(summary, collapse = "\n"), "\n",
        file = file.path(out, "summary.md"), append = TRUE)
  }
  saveRDS(list(metadata = metadata, libraries = libraries,
               commits = Sys.getenv(c("OPAL_BENCHMARK_BASE_SHA",
                                      "OPAL_BENCHMARK_HEAD_SHA"))),
          file.path(out, "provenance.rds"))
  failures <- results[!results$pass & results$enforced, ]
  if (nrow(failures)) {
    details <- benchmark_failure_details(
      failures, tolerance, if (is.null(paired)) NA else paired$paired)
    # Set only by the workflow's permission-checked maintainer-label step.
    if (identical(Sys.getenv("OPAL_BENCHMARK_ACCEPTED"), "true") &&
        benchmark_waivable_failures(failures)) {
      warning(paste(c("Maintainer accepted performance regression:", details),
                    collapse = "\n"))
    } else {
      stop(paste(details, collapse = "\n"))
    }
  }
  invisible(results)
}

if (sys.nframe() == 0L) benchmark_ab_main()
