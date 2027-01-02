# Opt-in performance measurements. Nothing in this helper runs at source time.
benchmark_root <- function() {
  root <- Sys.getenv("OPAL_BENCHMARK_ROOT", "")
  if (nzchar(root)) return(normalizePath(root, mustWork = TRUE))
  root <- normalizePath(getwd(), mustWork = TRUE)
  repeat {
    if (file.exists(file.path(root, "tests", "testthat", "helper-benchmark.R"))) {
      return(root)
    }
    parent <- dirname(root)
    if (identical(parent, root)) stop("Set OPAL_BENCHMARK_ROOT to the opal checkout.")
    root <- parent
  }
}

# The inputs of the Opakapaka example as opal 0.2.0 to 0.2.4 had them, made with
# opaka_quickstart_inputs() at a6ab1d57, before the example was corrected (#433). Comparisons that
# are about the model and not about the example use this copy, so they do not change with it: opal
# 0.2.1, the golden reference, the two engines and the benchmarks (BASE and HEAD alike).
opaka_fixed_inputs <- function() {
  readRDS(file.path(benchmark_root(), "tests", "testthat", "_fixtures", "opaka-inputs-fixed.rds"))
}

# The R-side pipeline before MakeADFun() (#319): data, configuration, legacy
# conversion, setup and the opal_obj() build. Opakapaka has no long tables, so
# it has only the legacy, setup and build cases; IO yellowfin has all five.
benchmark_r_side_operations <- function() c("data", "config", "legacy", "setup", "build")

benchmark_r_side_cases <- function() {
  c(paste0("io_yft_", benchmark_r_side_operations()),
    paste0("opaka_", c("legacy", "setup", "build")))
}

# The engine operations, and every operation a case name can end in.
benchmark_engine_operations <- function() {
  c("makeadfun", "fn", "gr", "trajectory", "fit", "report", "sdreport", "fit_evals")
}

benchmark_operation_pattern <- function() {
  paste0("_(", paste(c(benchmark_engine_operations(), benchmark_r_side_operations()),
                     collapse = "|"), ")$")
}

benchmark_is_r_side <- function(case) {
  case %in% c(benchmark_r_side_cases(), benchmark_walk_setup_cases())
}

# The engine "event_walk" (#301) runs beside the one of 0.2.0: the case
# `<model>_walk_<operation>` is `<model>_<operation>` on the new engine, with the same
# inputs. `opaka_random_walk` has random recruitment deviations. When the 0.2.0 engine goes
# (#309), its cases go with it.
benchmark_walk_setup_cases <- function() c("opaka_walk_setup", "io_yft_walk_setup")

benchmark_walk_cases <- function() {
  c(paste0("opaka_walk_", c("makeadfun", "fn", "gr", "fit", "report")),
    paste0("io_yft_walk_", c("makeadfun", "fn", "gr")),
    paste0("bet_walk_", c("makeadfun", "fn", "gr", "fit")),
    paste0("opaka_random_walk_", c("makeadfun", "fn", "gr")),
    benchmark_walk_setup_cases())
}

benchmark_is_walk <- function(case) grepl("_walk_", case, fixed = TRUE)

# The model whose inputs a case reads: "opaka" for "opaka_random_walk".
benchmark_source_model <- function(model) sub("(_random)?_walk$", "", model)

# The memory rule of the same-runner A/B for a case that runs R code only: it
# fails only when both its peak RSS and `peak_heap_bytes` (the R heap the
# measured runs reach above what was in use before them) rise beyond `tolerance`
# and by 5 MiB or more. Each measure alone moves with the timing of R's
# collections for unchanged code; an increase held by opal_setup() raised both in
# every build tried, while PR 383 raised only the RSS. A case that builds a tape
# or fits is gated on RSS alone: native memory shows only there.
# `base` and `head` are the two measures in bytes, named by metric. Returns which
# measures are over, whether the memory rows gate (`enforced`: not when only one
# is over) and, when only one is over, the warning to give.
benchmark_memory_rule <- function(base, head, tolerance = benchmark_tolerance()) {
  metrics <- c("peak_rss_bytes", "peak_heap_bytes")
  base <- unname(base[metrics])
  head <- unname(head[metrics])
  if (!all(is.finite(c(base, head)))) {
    stop("An R-only case needs peak_rss_bytes and peak_heap_bytes of both BASE and HEAD")
  }
  over <- stats::setNames(head - base >= 5 * 1024^2 & head > base * (1 + tolerance),
                          metrics)
  note <- if (sum(over) == 1L) {
    sprintf("%s rose %+.1f%% (%.1f MiB; limit +%.0f%%) and %s did not: reported, not gated",
            metrics[over], 100 * (head[over] / base[over] - 1),
            (head[over] - base[over]) / 1024^2, 100 * tolerance, metrics[!over])
  }
  list(over = over, enforced = sum(over) != 1L, warning = note)
}

# Reported with the total setup time, never gated: the adapter is the
# "inputs" phase of opal_setup(), validation is the rest.
benchmark_split_metrics <- function() c("adapter_seconds", "validation_seconds")

benchmark_case_names <- function() {
  c(
    paste0("opaka_", c("makeadfun", "fn", "gr", "fit", "report", "sdreport")),
    paste0("bet_", c("makeadfun", "fn", "gr", "trajectory", "fit", "sdreport")),
    paste0("io_yft_", c("makeadfun", "fn", "gr", "trajectory", "fit_evals")),
    "opal_model_plain",
    benchmark_r_side_cases(),
    benchmark_walk_cases()
  )
}

benchmark_instruction_cases <- function() {
  c("opaka_fn", "opaka_gr", "io_yft_fn", "io_yft_gr",
    "opaka_walk_fn", "opaka_walk_gr", "io_yft_walk_fn", "io_yft_walk_gr")
}

benchmark_fit_count_cases <- function() {
  c("opaka_fit", "bet_fit", "io_yft_fit_evals", "opaka_walk_fit", "bet_walk_fit")
}

benchmark_cases <- function() {
  cases <- benchmark_case_names()
  selection <- Sys.getenv("OPAL_BENCHMARK_CASES", "")
  if (!nzchar(selection)) {
    if (identical(Sys.getenv("OPAL_BENCHMARK_FULL_FITS"), "false")) {
      cases <- setdiff(cases, "io_yft_fit_evals")
    }
    return(cases)
  }
  selected <- trimws(strsplit(selection, ",", fixed = TRUE)[[1L]])
  if (any(!selected %in% cases)) {
    stop("Unknown benchmark case(s): ", paste(setdiff(selected, cases), collapse = ", "))
  }
  cases[cases %in% selected]
}

benchmark_timing_cases <- function(profile = Sys.getenv("OPAL_BENCHMARK_TIMING_PROFILE", "full")) {
  if (!is.character(profile) || length(profile) != 1L || is.na(profile) ||
      !profile %in% c("smoke", "full")) {
    stop("Timing profile must be smoke or full.")
  }
  cases <- setdiff(benchmark_cases(), "io_yft_fit_evals")
  if (profile == "smoke") {
    cases <- intersect(cases, c("opaka_fn", "opaka_gr",
                                "io_yft_fn", "io_yft_gr",
                                "io_yft_setup", "opaka_setup",
                                # The gradient contains the objective.
                                "opaka_walk_gr", "io_yft_walk_gr", "opaka_random_walk_gr"))
  }
  if (!length(cases)) stop("No timing cases selected for this profile.")
  cases
}

benchmark_count_metrics <- function() c("fn_evals", "gr_evals", "iterations")

# Fit counts depend on the optimizer path and hosted CPU model. Opakapaka
# gates paired multi-start counts; BET and IO YFT counts only warn.
benchmark_count_cases <- function(profile = Sys.getenv("OPAL_BENCHMARK_TIMING_PROFILE", "full")) {
  if (!is.character(profile) || length(profile) != 1L || is.na(profile) ||
      !profile %in% c("smoke", "full")) {
    stop("Timing profile must be smoke or full.")
  }
  cases <- if (profile == "smoke") "opaka_fit" else benchmark_fit_count_cases()
  intersect(cases, benchmark_cases())
}

benchmark_gated_count_cases <- function() "opaka_fit"

# Metrics that follow the optimizer path: fit counts, and fit allocations
# (which scale with evaluations; BET allocated 30% more on the Xeon 8370C).
benchmark_path_metric <- function(case, metric) {
  metric %in% benchmark_count_metrics() |
    (metric == "mem_alloc_bytes" & case %in% benchmark_fit_count_cases())
}

# The data sets a benchmark model loads with utils::data(); Opakapaka's inputs
# come from a function.
benchmark_model_datasets <- function(model) {
  switch(model,
         opaka = character(),
         io_yft = c("io_yft_data", "io_yft_parameters", "io_yft_map"),
         bet = c("opal_baseline_data", "opal_baseline_parameters", "opal_baseline_map",
                 "opal_baseline_bounds"),
         stop("Unknown benchmark model: ", model))
}

benchmark_case_model <- function(case) {
  if (identical(case, "opal_model_plain")) return("opaka")
  benchmark_source_model(sub(benchmark_operation_pattern(), "", case))
}

# What an R-side case calls: the exported functions and data sets of its
# operation, and nothing else (`benchmark_r_side_inputs()` loads exactly the
# data sets listed here). BASE can predate them (opal_setup() is newer than 0.2.1); the
# harness runs from HEAD, so a BASE that lacks one skips the case, while a HEAD
# that lacks one is an error.
benchmark_r_side_requirements <- function(case) {
  model <- benchmark_case_model(case)
  operation <- sub(".*_", "", case)
  io_yft <- model == "io_yft"
  config <- if (io_yft) c("opal_config", "biology") else "opal_from_legacy"
  exports <- switch(operation,
    data = "opal_data",
    config = config,
    legacy = "opal_from_legacy",
    setup = c(config, "opal_setup"),
    build = c(config, "opal_setup", "opal_obj"))
  datasets <- if (!io_yft) character() else if (operation == "legacy") {
    benchmark_model_datasets("io_yft")
  } else "io_yft_obs"
  list(exports = exports, datasets = datasets)
}

benchmark_case_exports <- function(case) {
  if (benchmark_is_r_side(case)) return(benchmark_r_side_requirements(case)$exports)
  if (benchmark_is_walk(case)) return(c("opal_from_legacy", "opal_setup", "opal_obj"))
  character()
}

# Data sets a case needs: its model's, or for an R-side case its operation's.
benchmark_case_datasets <- function(case) {
  if (benchmark_is_r_side(case)) return(benchmark_r_side_requirements(case)$datasets)
  benchmark_model_datasets(benchmark_case_model(case))
}

# Exports of an installed library, read from its NAMESPACE file.
benchmark_library_exports <- function(library) {
  path <- file.path(library, "opal", "NAMESPACE")
  if (!file.exists(path)) return(character())
  lines <- readLines(path, warn = FALSE)
  sub("\\)$", "", sub("^export\\(", "", grep("^export\\(", lines, value = TRUE)))
}

# Whether an installed library has the engine "event_walk": its opal_setup() has the argument
# `engine`. Read from the installed code without loading the package.
benchmark_library_has_walk <- function(library) {
  code <- file.path(library, "opal", "R", "opal")
  if (!file.exists(paste0(code, ".rdx"))) return(FALSE)
  functions <- new.env()
  lazyLoad(code, envir = functions, filter = function(name) name == "opal_setup")
  "engine" %in% names(formals(functions$opal_setup))
}

# Cases whose data sets an installed library lacks, one row per case and
# library. The A/B harness runs from the HEAD checkout for both libraries, and
# BASE can predate a model's data (opal 0.1.1 has no io_yft_* data sets).
benchmark_missing_datasets <- function(cases, libraries) {
  installed <- lapply(libraries, function(library) {
    items <- utils::data(package = "opal", lib.loc = library)$results[, "Item"]
    sub(" .*", "", items)
  })
  exports <- lapply(libraries, benchmark_library_exports)
  walk <- vapply(libraries, benchmark_library_has_walk, logical(1))
  rows <- list()
  for (case in cases) {
    needed <- benchmark_case_datasets(case)
    for (version in names(libraries)) {
      missing <- c(setdiff(needed, installed[[version]]),
                   setdiff(benchmark_case_exports(case), exports[[version]]),
                   if (benchmark_is_walk(case) && !walk[[version]]) "the engine \"event_walk\"")
      if (length(missing)) {
        rows[[length(rows) + 1L]] <- data.frame(
          case = case, version = version, missing = paste(missing, collapse = ", "),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (length(rows)) do.call(rbind, rows) else
    data.frame(case = character(), version = character(), missing = character(),
               stringsAsFactors = FALSE)
}

# The cases a BASE lacks the data sets or functions of. The harness comes from
# HEAD, so a HEAD that lacks them is a harness or package error, never a skip.
benchmark_base_skips <- function(skipped) {
  head <- skipped[skipped$version == "head", ]
  if (nrow(head)) {
    stop("The HEAD library lacks what these benchmark cases use: ",
         paste0(head$case, " (", head$missing, ")", collapse = "; "), call. = FALSE)
  }
  skipped
}

# The bundled inputs of 0.2.0 as a configuration, set up for the new engine: the model that
# the case without `_walk` runs.
benchmark_walk_object <- function(model) {
  source <- benchmark_source_model(model)
  inputs <- benchmark_inputs(source)
  calendar <- switch(source, opaka = list(first_year = 1949, dt = 1),
                     io_yft = list(first_year = 1, dt = 0.25),
                     bet = list(first_year = 1952, dt = 0.25))
  random <- if (startsWith(model, "opaka_random")) "rdev_y" else character()
  suppressMessages(suppressWarnings({
    cfg <- opal::opal_from_legacy(inputs$data, calendar, inputs$parameters, inputs$map,
                                  bounds = inputs$bounds, random = random)
    opal::opal_obj(opal::opal_setup(cfg, engine = "event_walk"))
  }))
}

# The operation of a case of the new engine, as users reach it: opal_rtmb() makes the tape (with
# random effects also that of their Hessian) and checks the start. Objective, gradient and
# fit then are those of the 0.2.0 cases.
benchmark_walk_operation <- function(model, operation) {
  object <- benchmark_walk_object(model)
  tape <- function() suppressMessages(suppressWarnings(opal::opal_rtmb(object, fresh = TRUE)))
  obj <- if (operation %in% c("fn", "gr", "fit")) tape()
  # The first value, as an optimiser asks for it: random effects then start from the best
  # ones so far, not at each call from the beginning, which takes three times as long.
  if (!is.null(obj)) obj$fn(obj$par)
  fit <- NULL
  next_par <- if (!is.null(obj)) benchmark_next_par(obj$par)
  run <- switch(operation,
    makeadfun = tape,
    fn = function() obj$fn(next_par()),
    gr = function() obj$gr(next_par()),
    fit = function() {
      fit <<- benchmark_walk_fit(model)(obj, bounds = object$bounds)
      fit$opt
    },
    report = function() opal::opal_report(object),
    stop("Unknown operation of the new engine: ", operation))
  attr(run, "benchmark_state") <- function() list(obj = obj, fit = fit, inputs = NULL)
  run
}

# The bundled bigeye starts from its estimates, so its fit is one of 40 iterations (as bet_fit).
benchmark_walk_fit <- function(model) {
  if (model == "bet_walk") benchmark_fit_bounded else benchmark_fit
}

# Parameters that differ at each call, so that nothing kept from the last one is returned.
benchmark_next_par <- function(par) {
  direction <- -1
  function() {
    direction <<- -direction
    par + direction * 1e-10
  }
}

# Rounds of a case in the timing A/B: io_yft_setup is one cold run per round
# and the slowest case, so it gets more rounds (a noisy pair cannot mask a
# regression with five).
benchmark_case_rounds <- function(case, rounds) {
  if (case %in% benchmark_single_run_cases()) max(rounds, 7L) else rounds
}

# What a round of the timing A/B holds in memory, in MB, from before its case is built to the
# end: another small amount in each round, the same for BASE and HEAD. When R lets its heap grow
# or collects depends on the last quarter of a megabyte in use before, so the peak RSS of the
# same code has levels (io_yft_fn: 186 to 238 MiB over 128 amounts), and with nothing held each
# library stays on its own level in every round. Over several amounts the median of the rounds
# is that of the levels, not one of them. Five amounts, for the five rounds of a pull request,
# none above 1% of the peak of that case. What this finds and misses: .github/CONTRIBUTING.md.
benchmark_held_amounts <- function() c(0, 0.25, 0.5, 1, 2)

# That of one round; 0 for round 0, the count comparison, which does not gate memory.
benchmark_round_hold <- function(round) {
  amounts <- benchmark_held_amounts()
  if (round < 1L) 0 else amounts[(round - 1L) %% length(amounts) + 1L]
}

# The second step: a case whose peak RSS is over the limit after its rounds is measured once more
# at each of these ten amounts, between those above, and the median of all its rounds decides.
# There is no third step. Five levels are few: dev ad188e19 had low ones at all five amounts, and
# equivalent code failed against it in 1 of 20 comparisons.
benchmark_second_holds <- function() seq(0.15, 1.95, by = 0.2)

# The cases that this is for: those gated on peak RSS alone (benchmark_memory_rule()).
benchmark_has_second_step <- function(case) !benchmark_is_r_side(case)

# The median peak RSS of a case over `rounds` (the rows of rounds.csv), and whether HEAD is over
# the limit by the rule of every other metric of the A/B.
benchmark_peak_medians <- function(rounds, case) {
  x <- rounds[rounds$case == case & rounds$metric == "peak_rss_bytes" & rounds$round > 0L, ]
  vapply(c(base = "base", head = "head"), function(version) {
    stats::median(x$value[x$version == version])
  }, numeric(1))
}

benchmark_peak_over <- function(medians, tolerance = benchmark_tolerance()) {
  row <- function(value) {
    data.frame(case = "case", metric = "peak_rss_bytes", value = value, units = "bytes")
  }
  !compare_to_baseline(row(medians[["head"]]), row(medians[["base"]]), tolerance,
                       same_runner = TRUE)$pass
}

# One line for the log and the summary: the medians after both steps.
benchmark_second_step_text <- function(case, n, first, all, tolerance) {
  text <- function(x) {
    sprintf("%.1f against %.1f MiB (%+.1f%%)", x[["head"]] / 1024^2, x[["base"]] / 1024^2,
            100 * (x[["head"]] / x[["base"]] - 1))
  }
  sprintf("%s: peak RSS of HEAD against BASE, median of %d rounds %s, of all %d rounds %s: %s",
          case, n, text(first), n + length(benchmark_second_holds()), text(all),
          if (benchmark_peak_over(all, tolerance)) "over the limit" else "within the limit")
}

# Held as a package holds its code and data: many small vectors, of 1 KB with their place in
# the list, so that the cells and the vectors of R's heap both move.
benchmark_hold <- function(mb) {
  if (mb > 0) lapply(seq_len(round(mb * 1024)), function(i) numeric(121))
}

# Cases measured as one run per round (a slow R-side step): no warm-up run in
# the timing A/B (every profile).
benchmark_single_run_cases <- function() c("io_yft_setup", "io_yft_walk_setup")

# Inputs of the R-side cases: only the data sets of the case's operation.
benchmark_r_side_inputs <- function(case) {
  model <- benchmark_case_model(case)
  env <- new.env()
  for (name in benchmark_case_datasets(case)) {
    utils::data(list = name, package = "opal", envir = env)
  }
  if (identical(model, "opaka")) {
    quick <- opaka_fixed_inputs()
    return(list(data = quick$data, parameters = quick$parameters, map = quick$map,
                calendar = list(first_year = 1949, dt = 1)))
  }
  list(obs = env$io_yft_obs, data = env$io_yft_data, parameters = env$io_yft_parameters,
       map = env$io_yft_map, calendar = list(first_year = 1, dt = 0.25))
}

# The default-preset biology of the IO yellowfin configuration.
benchmark_io_yft_biology <- function() {
  opal::biology(
    natural_mortality = 0.8, growth = c(Linf = 170, k = 0.3, t0 = -0.5),
    growth_cv = 0.1, maturity = c(length_50 = 100, length_95 = 130),
    length_weight = c(a = 2e-5, b = 3), steepness = 0.8)
}

# The operation of an R-side case. Everything before the timed step is built
# here, outside the measurement; messages and warnings are muffled.
benchmark_r_side_operation <- function(model, operation) {
  quiet <- function(x) suppressMessages(suppressWarnings(x))
  walk <- endsWith(model, "_walk")
  model <- benchmark_source_model(model)
  inputs <- benchmark_r_side_inputs(paste0(model, "_", operation))
  config <- function() {
    if (identical(model, "opaka")) {
      quiet(opal::opal_from_legacy(inputs$data, inputs$calendar, inputs$parameters,
                                   inputs$map))
    } else {
      quiet(opal::opal_config(inputs$obs, dt = 0.25, catch_method = "harvest_rate",
                              biology = benchmark_io_yft_biology()))
    }
  }
  cfg <- if (operation %in% c("setup", "build")) config() else NULL
  setup <- if (operation == "build") quiet(opal::opal_setup(cfg)) else NULL
  run <- switch(operation,
    data = function() quiet(opal::opal_data(inputs$obs)),
    config = function() config(),
    legacy = function() quiet(opal::opal_from_legacy(
      inputs$data, inputs$calendar, inputs$parameters, inputs$map)),
    setup = if (walk) function() quiet(opal::opal_setup(cfg, engine = "event_walk")) else
      function() quiet(opal::opal_setup(cfg)),
    build = function() quiet(opal::opal_obj(setup)))
  attr(run, "benchmark_state") <- function() list(obj = NULL, fit = NULL, inputs = inputs)
  run
}

# Times every call of opal_setup() and of its internal adapter (the "inputs"
# phase) while the measured runs execute, so the split costs no extra run.
# Returns NULL when the library has no such adapter (a BASE that predates it);
# the split is then NA.
benchmark_trace_adapter <- function(ns = asNamespace("opal")) {
  if (!exists(".opal_setup_inputs", envir = ns, inherits = FALSE)) return(NULL)
  log <- new.env()
  log$adapter <- numeric()
  log$total <- numeric()
  timer <- function(name) {
    list(tracer = bquote(assign(.(paste0("start_", name)), proc.time()[["elapsed"]],
                                envir = .(log))),
         exit = bquote(assign(.(name), c(get(.(name), envir = .(log)),
                                         proc.time()[["elapsed"]] -
                                           get(.(paste0("start_", name)), envir = .(log))),
                              envir = .(log))))
  }
  adapter <- timer("adapter")
  total <- timer("total")
  suppressMessages({
    trace(".opal_setup_inputs", where = ns, print = FALSE,
          tracer = adapter$tracer, exit = adapter$exit)
    trace("opal_setup", where = ns, print = FALSE, tracer = total$tracer, exit = total$exit)
  })
  list(log = log, stop = function() {
    suppressMessages({
      for (name in c(".opal_setup_inputs", "opal_setup")) {
        if (inherits(get(name, envir = ns), "functionWithTrace")) untrace(name, where = ns)
      }
    })
    invisible(NULL)
  })
}

# Adapter and validation seconds of the timed iterations bench kept (the same
# ones its median covers): validation is each iteration's opal_setup() total
# minus its adapter, then the median ("setup minus adapter", not only the
# validation rules). The last `n` traced calls are the timed iterations; the
# warm-up and the allocation probe, which profiles memory, come first. `keep`
# marks the iterations without a collection, or all when every one had one
# (bench then does not filter).
benchmark_setup_split <- function(trace, n = 1L, keep = rep(TRUE, n)) {
  missing <- c(adapter_seconds = NA_real_, validation_seconds = NA_real_)
  if (is.null(trace)) return(missing)
  adapter <- utils::tail(trace$log$adapter, n)
  total <- utils::tail(trace$log$total, n)
  if (length(adapter) != n || length(total) != n || length(keep) != n) return(missing)
  if (!any(keep)) keep <- rep(TRUE, n)
  c(adapter_seconds = stats::median(adapter[keep]),
    validation_seconds = stats::median(pmax(0, total - adapter)[keep]))
}

# Whether the A/B comparison drops a metric: the setup split (NA on a BASE
# without the adapter) and an R-side case's allocation (NA, the timing A/B skips
# its probe) when either side is NA. Any other NA stays an error.
benchmark_ab_skips_metric <- function(case, metric, base, head) {
  split <- metric %in% benchmark_split_metrics()
  unmeasured <- anyNA(c(base, head))
  # A split row is absent on a side whose library has no adapter.
  (split && (unmeasured || !length(base) || !length(head))) ||
    (unmeasured && benchmark_is_r_side(case) && metric == "mem_alloc_bytes")
}

# The timed iterations of a bench result that its median covers (`filtered`:
# bench ran with filter_gc, which the R-side cases do not use).
benchmark_kept_iterations <- function(measured, filtered = TRUE) {
  n <- length(measured$time[[1L]])
  if (!filtered) return(list(n = n, keep = rep(TRUE, n)))
  gc <- measured$gc[[1L]]
  keep <- if (is.data.frame(gc) && nrow(gc) == n) {
    rowSums(as.data.frame(gc)[intersect(c("level0", "level1", "level2"), names(gc))]) == 0
  } else rep(TRUE, n)
  list(n = n, keep = keep)
}

benchmark_inputs <- function(model) {
  if (identical(model, "opaka")) return(opaka_fixed_inputs())
  if (identical(model, "io_yft")) {
    env <- new.env()
    for (name in benchmark_model_datasets(model)) {
      utils::data(list = name, package = "opal", envir = env)
    }
    return(list(data = env$io_yft_data, parameters = env$io_yft_parameters,
                map = env$io_yft_map))
  }
  if (!identical(model, "bet")) stop("Unknown benchmark model: ", model)
  env <- new.env()
  for (name in benchmark_model_datasets(model)) {
    utils::data(list = name, package = "opal", envir = env)
  }
  list(data = env$opal_baseline_data, parameters = env$opal_baseline_parameters,
       map = env$opal_baseline_map, bounds = env$opal_baseline_bounds)
}

benchmark_objective <- function(inputs) {
  suppressWarnings(RTMB::MakeADFun(
    opal::cmb(opal::opal_model, inputs$data), inputs$parameters,
    map = inputs$map, silent = TRUE
  ))
}

# `bounds` is a list with `lower` and `upper` (the bundled bigeye model ships its
# SC22 bounds, #321); NULL uses get_bounds()'s defaults.
benchmark_fit <- function(obj, parameters = NULL, record = FALSE, start = obj$par,
                          allow_nonconvergence = FALSE, bounds = NULL) {
  if (is.null(bounds)) bounds <- opal::get_bounds(obj, parameters)
  counts <- c(fn_evals = 0L, gr_evals = 0L, iterations = 0L)
  events <- list()
  wrap <- function(kind) {
    force(kind)
    function(par) {
      key <- paste0(kind, "_evals")
      counts[key] <<- counts[key] + 1L
      value <- obj[[kind]](par)
      if (record) {
        events[[length(events) + 1L]] <<- list(kind = kind, par = par, value = value)
        if (length(events) %% 500L == 0L) message("Recorded ", length(events), " fn/gr calls")
      }
      value
    }
  }
  fn <- wrap("fn")
  gr <- wrap("gr")
  passes <- vector("list", 2L)
  # With allow_nonconvergence (the jittered Opakapaka starts only), a fit that
  # errors, does not converge or ends non-finite is returned as failed
  # (convergence 1) with the calls counted so far, so the comparison can gate
  # it. A pass that fails ends the fit: counts then cover the passes run.
  failed <- function(pass, message, opt = NULL) {
    if (!allow_nonconvergence) stop("Benchmark fit pass ", pass, " failed: ", message)
    if (is.null(opt)) opt <- list(par = start, objective = NaN, iterations = 0L)
    opt$convergence <- 1L
    opt$message <- message
    if (!is.finite(opt$objective)) opt$objective <- NaN
    counts["iterations"] <<- counts["iterations"] + opt$iterations
    passes[[pass]] <<- opt
    list(opt = opt, counts = counts, passes = passes, events = events)
  }
  for (pass in seq_len(2L)) {
    opt <- tryCatch(
      stats::nlminb(start, fn, gr, lower = bounds$lower, upper = bounds$upper,
                    control = list(eval.max = 10000L, iter.max = 10000L)),
      error = function(e) if (allow_nonconvergence) e else stop(e))
    if (inherits(opt, "error")) return(failed(pass, conditionMessage(opt)))
    if (opt$convergence != 0L) {
      return(failed(pass, paste("did not converge:", opt$message), opt))
    }
    counts["iterations"] <- counts["iterations"] + opt$iterations
    passes[[pass]] <- opt
    start <- opt$par
  }
  if (!is.finite(opt$objective) || any(!is.finite(gr(opt$par)))) {
    if (allow_nonconvergence) {
      counts["iterations"] <- counts["iterations"] - opt$iterations
      return(failed(2L, "non-finite objective or gradient at the solution", opt))
    }
    stop("Non-finite objective or gradient at the benchmark solution.")
  }
  list(opt = opt, counts = counts, passes = passes, events = events)
}

# The bet_fit case: a fit of fixed length from a fixed start away from the
# optimum. The bundled parameters are the SC22 estimates, from which nlminb()
# changes nothing. The start moves every element by up to `amplitude`, the same
# on every run (no random numbers), and nlminb() stops after `iterations`
# iterations, so the work does not depend on how a fit converges. A run that
# stops earlier is an error: it would measure something else.
benchmark_fit_bounded <- function(obj, parameters = NULL, bounds = NULL, iterations = 40L,
                                  amplitude = 0.1) {
  if (is.null(bounds)) bounds <- opal::get_bounds(obj, parameters)
  start <- pmin(pmax(obj$par + amplitude * sin(seq_along(obj$par)), bounds$lower),
                bounds$upper)
  counts <- c(fn_evals = 0L, gr_evals = 0L, iterations = 0L)
  fn <- function(par) {
    counts["fn_evals"] <<- counts["fn_evals"] + 1L
    obj$fn(par)
  }
  gr <- function(par) {
    counts["gr_evals"] <<- counts["gr_evals"] + 1L
    obj$gr(par)
  }
  # A trial step outside the model's domain gives NaN, which nlminb() shortens:
  # it warns each time.
  opt <- withCallingHandlers(
    stats::nlminb(start, fn, gr, lower = bounds$lower, upper = bounds$upper,
                  control = list(eval.max = 10L * iterations, iter.max = iterations)),
    warning = function(w) {
      if (identical(conditionMessage(w), "NA/NaN function evaluation")) {
        invokeRestart("muffleWarning")
      }
    })
  counts["iterations"] <- opt$iterations
  if (opt$iterations != iterations) {
    stop("The bounded benchmark fit stopped after ", opt$iterations, " of ",
         iterations, " iterations: ", opt$message)
  }
  if (!is.finite(opt$objective) || any(!is.finite(obj$gr(opt$par)))) {
    stop("Non-finite objective or gradient at the end of the bounded benchmark fit.")
  }
  list(opt = opt, counts = counts, start = start)
}

benchmark_fit_starts <- function(obj, parameters, first = NULL, bounds = NULL) {
  if (is.null(bounds)) bounds <- opal::get_bounds(obj, parameters)
  old_seed <- if (exists(".Random.seed", .GlobalEnv)) .GlobalEnv$.Random.seed else NULL
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, .GlobalEnv)
    }
  })
  set.seed(174L)
  starts <- c(list(obj$par), lapply(seq_len(7L), function(i) {
    pmin(pmax(obj$par + stats::runif(length(obj$par), -0.1, 0.1),
              bounds$lower), bounds$upper)
  }))
  fits <- lapply(seq_along(starts), function(i) {
    if (i == 1L && !is.null(first)) return(first)
    benchmark_fit(obj, parameters, start = starts[[i]], allow_nonconvergence = TRUE,
                  bounds = bounds)
  })
  result <- data.frame(start = seq_along(fits) - 1L,
                       do.call(rbind, lapply(fits, `[[`, "counts")),
                       objective = vapply(fits, function(x) x$opt$objective, numeric(1)),
                       convergence = vapply(fits, function(x) x$opt$convergence, integer(1)),
                       row.names = NULL)
  attr(result, "parameters") <- starts
  result
}

# Compares the Opakapaka multi-start fits of BASE and HEAD (issue #174).
# Counts gate on the median over starts of the per-start HEAD/BASE ratios; the
# outcome gate fails if HEAD ends worse than BASE (beyond objective_tolerance,
# relative) from more starts than it ends better; the convergence gate fails if
# a HEAD fit fails where BASE converged. A fit fails if nlminb does not
# converge or the objective is not finite; a failed fit's objective counts as
# +Inf. If the starting values differ (HEAD changed the Opakapaka parameters),
# starts cannot be paired: counts gate on the ratio of the medians, the
# convergence gate on the number of failed fits, and the outcome is reported
# but not gated.
benchmark_compare_fit_starts <- function(base, head, tolerance = benchmark_tolerance(),
                                         objective_tolerance = 1e-6) {
  metrics <- benchmark_count_metrics()
  required <- c("start", metrics, "objective", "convergence")
  # Objectives may be NaN or Inf (failed fits); everything else must be finite.
  valid <- function(x) {
    is.data.frame(x) && all(required %in% names(x)) && nrow(x) > 0L &&
      !anyDuplicated(x$start) && is.numeric(x$objective) &&
      all(is.finite(as.matrix(x[c("start", metrics, "convergence")]))) &&
      all(as.matrix(x[metrics]) >= 0)
  }
  if (!valid(base) || !valid(head) || !setequal(base$start, head$start) ||
      length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0 ||
      length(objective_tolerance) != 1L || !is.finite(objective_tolerance) ||
      objective_tolerance < 0) stop("Invalid paired fit results or tolerance.")
  paired <- identical(attr(base, "parameters"), attr(head, "parameters"))
  head <- head[match(base$start, head$start), ]
  ok <- function(x) x$convergence == 0L & is.finite(x$objective)
  final <- function(x) ifelse(ok(x), x$objective, Inf)
  base_counts <- as.matrix(base[metrics])
  head_counts <- as.matrix(head[metrics])
  ratios <- ifelse(base_counts == 0, ifelse(head_counts == 0, 1, Inf),
                   head_counts / base_counts)
  base_final <- final(base)
  head_final <- final(head)
  scale <- pmax(1, abs(ifelse(is.finite(base_final), base_final, head_final)))
  relative <- ifelse(is.infinite(base_final) & is.infinite(head_final), 0,
                     (head_final - base_final) / scale)
  worse <- sum(relative > objective_tolerance)
  better <- sum(relative < -objective_tolerance)
  base_median <- vapply(base[metrics], stats::median, numeric(1))
  head_median <- vapply(head[metrics], stats::median, numeric(1))
  if (paired) {
    count_ratio <- apply(ratios, 2L, stats::median)
    failed <- sum(ok(base) & !ok(head))
    failed_baseline <- 0
  } else {
    count_ratio <- ifelse(base_median == 0, ifelse(head_median == 0, 1, Inf),
                          head_median / base_median)
    failed <- sum(!ok(head))
    failed_baseline <- sum(!ok(base))
  }
  results <- data.frame(
    case = "opaka_fit", metric = c(metrics, "objective_outcome", "convergence"),
    baseline = c(base_median, better, failed_baseline),
    observed = c(head_median, worse, failed),
    ratio = c(count_ratio, NA_real_, NA_real_),
    pass = c(count_ratio <= 1 + tolerance, worse <= better, failed <= failed_baseline),
    lower = NA_real_, upper = NA_real_,
    enforced = c(rep(TRUE, length(metrics)), paired, TRUE),
    row.names = NULL
  )
  details <- data.frame(start = base$start, base[setdiff(required, "start")],
                        head[setdiff(required, "start")], ratios, relative,
                        check.names = FALSE)
  names(details) <- c("start", paste0("base_", required[-1L]),
                      paste0("head_", required[-1L]),
                      paste0("ratio_", metrics), "relative_objective")
  list(results = results, details = details, paired = paired)
}

benchmark_read_trajectory <- function(model, trajectory_dir, inputs) {
  path <- file.path(trajectory_dir, paste0(model, ".rds"))
  if (!file.exists(path)) {
    stop("Missing benchmark trajectory: ", path,
         ". Run Rscript dev/update-benchmark-trajectories.R explicitly.")
  }
  trajectory <- readRDS(path)
  if (!identical(trajectory$inputs, inputs)) {
    stop("Benchmark trajectory inputs changed; explicitly regenerate ", path)
  }
  if (!length(trajectory$events) ||
      any(!vapply(trajectory$events, function(x) {
        x$kind %in% c("fn", "gr") && is.numeric(x$par) && all(is.finite(x$par))
      }, logical(1)))) stop("Invalid benchmark trajectory: ", path)
  trajectory
}

benchmark_sample_trajectory <- function(trajectory, per_kind = 50L) {
  if (length(per_kind) != 1L || !is.finite(per_kind) || per_kind < 1L ||
      per_kind != as.integer(per_kind)) stop("per_kind must be a positive integer.")
  events <- trajectory$reference_events
  if (is.null(events)) events <- trajectory$events
  kinds <- vapply(events, `[[`, "", "kind")
  indices <- sort(unique(unlist(lapply(c("fn", "gr"), function(kind) {
    index <- which(kinds == kind)
    if (!length(index)) return(integer())
    index[unique(round(seq(1, length(index), length.out = min(per_kind, length(index)))))]
  }))))
  trajectory$reference_events <- events
  trajectory$events <- events[indices]
  trajectory$replay_indices <- indices
  trajectory
}

benchmark_validate_trajectory <- function(trajectory) {
  sequences <- list(trajectory$events)
  if (!is.null(trajectory$reference_events)) {
    sequences <- c(list(trajectory$reference_events), sequences)
  }
  for (events in sequences) {
    obj <- benchmark_objective(trajectory$inputs)
    for (i in seq_along(events)) {
      event <- events[[i]]
      value <- obj[[event$kind]](event$par)
      if (!identical(value, event$value)) {
        stop("Reference trajectory replay differs at event ", i, " (", event$kind, ").")
      }
    }
  }
  invisible(TRUE)
}

benchmark_operation <- function(case, trajectory_dir =
                                  file.path(benchmark_root(), "tests/testthat/_benchmark/trajectories")) {
  plain <- identical(case, "opal_model_plain")
  model <- if (plain) "opaka" else sub(benchmark_operation_pattern(), "", case)
  operation <- if (plain) "plain" else substring(case, nchar(model) + 2L)
  if (!operation %in% c(benchmark_engine_operations(), benchmark_r_side_operations(),
                        "plain")) {
    stop("Unknown benchmark case: ", case)
  }
  if (benchmark_is_r_side(case)) return(benchmark_r_side_operation(model, operation))
  if (benchmark_is_walk(case)) return(benchmark_walk_operation(model, operation))
  inputs <- benchmark_inputs(model)
  obj <- NULL
  fit <- NULL
  trajectory <- NULL
  if (!operation %in% c("makeadfun", "plain")) obj <- benchmark_objective(inputs)
  if (operation %in% c("trajectory", "sdreport", "report")) {
    trajectory <- benchmark_read_trajectory(model, trajectory_dir, inputs)
    if (operation != "trajectory") invisible(obj$fn(trajectory$opt$par))
  }
  next_par <- if (!is.null(obj)) benchmark_next_par(obj$par)
  run <- switch(operation,
    makeadfun = function() benchmark_objective(inputs),
    fn = function() obj$fn(next_par()),
    gr = function() obj$gr(next_par()),
    fit = function() {
      fit <<- if (identical(model, "bet")) {
        benchmark_fit_bounded(obj, inputs$parameters, bounds = inputs$bounds)
      } else {
        benchmark_fit(obj, inputs$parameters, bounds = inputs$bounds)
      }
      fit$opt
    },
    fit_evals = function() {
      fit <<- benchmark_fit(obj, inputs$parameters, bounds = inputs$bounds)
      fit$counts
    },
    report = function() obj$report(trajectory$opt$par),
    sdreport = function() RTMB::sdreport(obj, par.fixed = trajectory$opt$par),
    trajectory = function() {
      value <- NULL
      for (event in trajectory$events) value <- obj[[event$kind]](event$par)
      value
    },
    plain = function() opal::opal_model(inputs$parameters, inputs$data)
  )
  attr(run, "benchmark_state") <- function() list(obj = obj, fit = fit, inputs = inputs)
  run
}

benchmark_hwm <- function() {
  if (!file.exists("/proc/self/status")) return(NA_real_)
  line <- grep("^VmHWM:", readLines("/proc/self/status", warn = FALSE), value = TRUE)
  if (!length(line)) return(NA_real_)
  as.numeric(strsplit(trimws(sub("^VmHWM:", "", line)), "[[:space:]]+")[[1L]][1L]) * 1024
}

# The R heap reached above the cells in use before the measured runs: the "max
# used" cells of gc() less the "used" cells that gc(reset = TRUE) returned just
# before them, times their size (an Ncell is 56 bytes on a 64-bit build, 28 on a
# 32-bit one; a Vcell is 8), so it is not rounded to the 0.1 Mb that gc() prints.
# Ncells and Vcells have their own maxima, which may fall at different times;
# this is the sum of the two.
benchmark_peak_heap <- function(before, after = base::gc()) {
  bytes <- c(Ncells = if (.Machine$sizeof.pointer == 8L) 56 else 28, Vcells = 8)
  column <- function(usage, name) usage[names(bytes), which(colnames(usage) == name)]
  max(0, sum((column(after, "max used") - column(before, "used")) * bytes))
}

benchmark_load <- function(library = NULL) {
  if (!is.null(library)) {
    library <- normalizePath(library, mustWork = TRUE)
    if (!file.exists(file.path(library, "opal", "DESCRIPTION"))) {
      stop("No installed opal package in library: ", library)
    }
    .libPaths(c(library, .libPaths()))
  }
  if (requireNamespace("opal", quietly = TRUE)) return(invisible("installed"))
  if (!is.null(library)) stop("Cannot load opal from the supplied library.")
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("Install opal or pkgload first.")
  pkgload::load_all(benchmark_root(), quiet = TRUE)
  invisible("pkgload")
}

# The timed iterations of a case that is too slow for bench to choose their number, else NULL.
benchmark_fixed_iterations <- function(case, iterations) {
  if (grepl("_(makeadfun|fit|trajectory|sdreport)$", case) || benchmark_is_r_side(case)) {
    return(min(iterations, 3L))
  }
  # Every evaluation optimises the random effects: a third of a second for a gradient.
  if (startsWith(case, "opaka_random")) min(iterations, 5L)
}

benchmark_child <- function(case = NULL, library = NULL, iterations = 20L, idle = FALSE,
                            count_starts = TRUE, hold = 0) {
  mode <- benchmark_load(library)
  if (!requireNamespace("bench", quietly = TRUE)) stop("Install the suggested bench package.")
  gc()
  if (idle) {
    hwm <- benchmark_hwm()
    return(list(hwm = hwm, metadata = benchmark_metadata(), load_mode = mode))
  }
  held <- benchmark_hold(hold)
  run <- benchmark_operation(case)
  result <- NULL
  measured_run <- function() {
    result <<- run()
    invisible(result)
  }
  # The allocation probe of an R-side case costs several times its run (it
  # profiles gigabytes for io_yft_setup), so the timing A/B (every profile) skips it: the
  # memory job gates allocation against the baseline.
  memory <- !(benchmark_is_r_side(case) && identical(Sys.getenv("OPAL_BENCHMARK_LAYER"), "timing-ab"))
  # The new engine has no adapter, so no split.
  adapter_trace <- if (grepl("_setup$", case) && !benchmark_is_walk(case)) {
    benchmark_trace_adapter()
  }
  # An error in a measured run must not leave the library traced.
  if (!is.null(adapter_trace)) on.exit(adapter_trace$stop(), add = TRUE)
  # The allocation probe already warms long fits and tape construction.
  # No warm-up run for io_yft_setup in the timing A/B (every profile): it costs a full
  # 7 s run per measure, and the first call's one-time costs are the same on
  # BASE and HEAD.
  warm <- !grepl("_(makeadfun|fit|fit_evals)$", case) &&
    !(case %in% benchmark_single_run_cases() && !memory)
  if (warm) measured_run()
  # peak_heap_bytes, of an R-only case in the timing A/B only: in the memory job
  # bench's allocation profiler inflates the heap. The reset returns the cells in
  # use and restarts "max used", read right after the measured runs.
  heap <- benchmark_is_r_side(case) &&
    identical(Sys.getenv("OPAL_BENCHMARK_LAYER"), "timing-ab")
  before <- gc(reset = heap)
  if (grepl("_fit_evals$", case)) {
    # Count-only fits run once, not once for allocation plus N timing repeats.
    # Retain their one-shot timing and memory for the weekly trend artifacts.
    allocation <- profmem::profmem(timing <- bench::system_time(measured_run()))
    measured <- list(median = timing[["real"]],
                     mem_alloc = sum(allocation$bytes, na.rm = TRUE))
  } else {
    # bench runs a memory allocation probe and timed iterations separately.
    fixed_iterations <- benchmark_fixed_iterations(case, iterations)
    measured <- bench::mark(measured_run(), iterations = fixed_iterations,
                            min_iterations = max(20L, iterations), min_time = 1,
                            check = FALSE, filter_gc = !benchmark_is_r_side(case),
                            memory = memory)
  }
  peak_heap <- if (heap) benchmark_peak_heap(before)
  if (!is.null(adapter_trace)) adapter_trace$stop()
  peak <- benchmark_hwm()
  state <- attr(run, "benchmark_state")()
  obj <- state$obj
  if (grepl("_makeadfun$", case)) obj <- result
  values <- c(median_seconds = as.numeric(measured$median),
              mem_alloc_bytes = if (memory) as.numeric(measured$mem_alloc) else NA_real_,
              structural_bytes = as.numeric(utils::object.size(result)),
              peak_rss_bytes = peak,
              peak_heap_bytes = peak_heap)
  if (grepl("_setup$", case) && !is.null(adapter_trace)) {
    # Without the adapter (a library that lacks or renamed it) there are no
    # split rows, and benchmark_check_baseline() and the A/B comparison say so.
    kept <- benchmark_kept_iterations(measured, filtered = !benchmark_is_r_side(case))
    values <- c(values, benchmark_setup_split(adapter_trace, kept$n, kept$keep))
  }
  if (!is.null(obj)) {
    # RTMB exposes these native counters; object.size omits external tape memory.
    info <- .Call(get("InfoADFunObject", asNamespace("RTMB")), obj$env$ADFun$ptr)
    values <- c(values, tape_opstack_size = info$opstack_size,
                tape_values_size = info$values_size, tape_inputs_size = info$inputs_size)
  }
  starts <- NULL
  extra_elapsed <- 0
  if (!is.null(state$fit)) {
    counts <- state$fit$counts
    if (case == "opaka_fit" && count_starts) {
      elapsed <- system.time(starts <- benchmark_fit_starts(
        obj, state$inputs$parameters, first = state$fit,
        bounds = state$inputs$bounds))
      extra_elapsed <- elapsed[["elapsed"]]
      counts <- vapply(starts[benchmark_count_metrics()], median, numeric(1))
    }
    values <- c(values, counts)
  }
  units <- ifelse(grepl("_bytes$", names(values)), "bytes",
                  ifelse(names(values) %in% c("median_seconds", benchmark_split_metrics()),
                         "seconds", "count"))
  result <- data.frame(case = case, metric = names(values), value = unname(values),
                       units = units, stringsAsFactors = FALSE)
  attr(result, "fit_starts") <- starts
  attr(result, "fit_starts_extra_seconds") <- extra_elapsed
  result
}

# Stops with an error that names the argument unless `ok` is TRUE.
benchmark_check_arg <- function(ok, name, what) {
  if (!isTRUE(ok)) stop("`", name, "` must be ", what, ".", call. = FALSE)
  invisible(TRUE)
}

# Runs `fun` in a fresh R process with the harness's settings: this session's
# library paths, one BLAS/OpenMP thread, no profiles. `env` adds variables or
# overrides these (NA unsets one). Shared by the benchmarks and the 0.2.1 reference harness
# (helper-reference.R); the child loads its opal with benchmark_load(library).
benchmark_child_process <- function(fun, args = list(), env = character()) {
  benchmark_check_arg(is.function(fun), "fun", "a function")
  benchmark_check_arg(is.list(args), "args", "a list")
  benchmark_check_arg(is.character(env) && (!length(env) || (
    !is.null(names(env)) && all(nzchar(names(env))))), "env", "a named character vector")
  threads <- c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  callr::r(fun, args = args, libpath = .libPaths(),
           env = c(env, threads[setdiff(names(threads), names(env))]),
           system_profile = FALSE, user_profile = FALSE)
}

run_benchmarks <- function(cases = benchmark_cases(), library = NULL, iterations = 20L,
                           idle = NULL, count_starts = TRUE, hold = 0) {
  if (length(iterations) != 1L || !is.finite(iterations) || iterations < 1 ||
      iterations != as.integer(iterations)) stop("iterations must be a positive integer.")
  if (!length(cases) || anyDuplicated(cases)) stop("Supply unique benchmark cases.")
  if (!requireNamespace("callr", quietly = TRUE)) stop("Install the suggested callr package.")
  root <- benchmark_root()
  scratch <- tempdir()
  child <- function(case, idle) {
    benchmark_child_process(function(root, case, library, iterations, idle, count_starts, hold) {
      source(file.path(root, "tests/testthat/helper-benchmark.R"), local = globalenv())
      benchmark_child(case, library, iterations, idle, count_starts, hold)
    }, args = list(root, case, library, as.integer(iterations), idle, count_starts, hold),
    env = c(OPAL_BENCHMARK_ROOT = root, TMPDIR = scratch))
  }
  if (is.null(idle)) idle <- child(NULL, TRUE)
  rows <- lapply(cases, function(case) {
    message("Benchmark: ", case)
    result <- child(case, FALSE)
    peak <- result$metric == "peak_rss_bytes"
    result$value[peak] <- pmax(0, result$value[peak] - idle$hwm)
    result
  })
  starts <- lapply(rows, attr, which = "fit_starts")
  extra_elapsed <- vapply(rows, function(x) {
    value <- attr(x, "fit_starts_extra_seconds")
    if (is.null(value)) 0 else value
  }, numeric(1))
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  attr(result, "idle_hwm_bytes") <- idle$hwm
  attr(result, "benchmark_idle") <- idle
  attr(result, "fit_starts") <- stats::setNames(starts, cases)
  attr(result, "fit_starts_extra_seconds") <- stats::setNames(extra_elapsed, cases)
  attr(result, "benchmark_metadata") <- c(idle$metadata,
                                         list(load_mode = idle$load_mode,
                                              iterations = iterations, cases = cases))
  if ("opaka_fit" %in% cases && !is.null(starts[[which(cases == "opaka_fit")]])) {
    attr(result, "benchmark_metadata")$opaka_count_measurement <- list(
      method = "Eight starts: obj$par and seven uniform +/-0.1 jitters, seed 174, clipped to bounds",
      measured = starts[[which(cases == "opaka_fit")]],
      extra_starts_seconds = extra_elapsed[[which(cases == "opaka_fit")]])
  }
  result
}

benchmark_tolerance <- function() {
  value <- suppressWarnings(as.numeric(Sys.getenv("OPAL_BENCHMARK_TOL", "0.10")))
  if (length(value) != 1L || !is.finite(value) || value < 0) {
    stop("OPAL_BENCHMARK_TOL must be a finite non-negative number")
  }
  value
}

# Single-run wall time is recorded, never gated. Optimizer-path metrics are
# gated only when both sides ran on the same runner (`same_runner`), because
# they depend on the hosted CPU model when compared to a committed baseline.
# Peak RSS of the same tree varies by about +/-10% between hosted runners
# (#177), so against a committed baseline it is a creep check at
# `rss_tolerance` (or `tolerance` if larger); same-runner A/B uses `tolerance`
# (for the R-only cases, with benchmark_memory_rule()). Both peak measures pass a
# rise below 5 MiB.
compare_to_baseline <- function(observed, baseline, tolerance = benchmark_tolerance(),
                                same_runner = FALSE, rss_tolerance = 0.20) {
  if (is.list(baseline) && !is.data.frame(baseline)) baseline <- baseline$results
  required <- c("case", "metric", "value", "units")
  for (x in list(observed, baseline)) {
    if (!all(required %in% names(x))) stop("Benchmark results require case, metric, value, units.")
    if (anyDuplicated(x[c("case", "metric")])) stop("Duplicate benchmark case/metric.")
  }
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance < 0) stop("Invalid tolerance.")
  if (length(rss_tolerance) != 1L || !is.finite(rss_tolerance) || rss_tolerance < 0) {
    stop("Invalid rss_tolerance.")
  }
  names(observed)[names(observed) == "value"] <- "observed"
  names(baseline)[names(baseline) == "value"] <- "baseline"
  # Compare every observed row. Missing stored metrics cannot silently pass.
  result <- merge(observed, baseline, by = c("case", "metric"), all.x = TRUE,
                  suffixes = c(".observed", ".baseline"), sort = FALSE)
  result$ratio <- ifelse(result$baseline == 0,
                         ifelse(result$observed == 0, 1, Inf),
                         result$observed / result$baseline)
  valid <- is.finite(result$baseline) & is.finite(result$observed) &
    result$baseline >= 0 & result$observed >= 0 &
    result$units.observed == result$units.baseline
  peak <- result$metric == "peak_rss_bytes"
  result$limit <- if (same_runner) rep(tolerance, nrow(result)) else
    ifelse(peak, max(tolerance, rss_tolerance), tolerance)
  peak_noise <- (peak | result$metric == "peak_heap_bytes") &
    result$observed - result$baseline < 5 * 1024^2
  recorded <- result$metric %in% c("median_seconds", benchmark_split_metrics()) |
    (!same_runner & benchmark_path_metric(result$case, result$metric))
  result$pass <- valid & (recorded |
                           peak_noise |
                           result$observed <= result$baseline * (1 + result$limit))
  result$pass[is.na(result$pass)] <- FALSE
  # A split metric the library could not measure (no internal adapter) is
  # recorded, not compared.
  split_na <- result$metric %in% benchmark_split_metrics() & is.na(result$observed)
  result$pass[split_na] <- TRUE
  if (any(split_na)) {
    message("Not comparable (a library has no adapter timing): ",
            paste(result$case[split_na], result$metric[split_na], collapse = ", "))
  }
  improved <- valid & result$ratio < 1 - result$limit
  if (any(improved, na.rm = TRUE)) {
    message("Performance improved beyond tolerance; refresh the benchmark baseline: ",
            paste(paste(result$case[which(improved)], result$metric[which(improved)]),
                  collapse = ", "))
  }
  out <- result[c("case", "metric", "baseline", "observed", "ratio", "limit", "pass")]
  # Split rows the baseline has for a measured case but the run did not produce
  # (a library without the adapter) are listed too, never silent.
  stored <- baseline[baseline$metric %in% benchmark_split_metrics() &
                       baseline$case %in% observed$case, c("case", "metric")]
  lost <- stored[!paste(stored$case, stored$metric) %in% paste(observed$case, observed$metric), ]
  if (nrow(lost)) {
    message("Not measured (no adapter timing in this library): ",
            paste(lost$case, lost$metric, collapse = ", "))
  }
  attr(out, "not_comparable") <- c(paste(result$case[split_na], result$metric[split_na]),
                                   paste(lost$case, lost$metric))
  out
}

benchmark_metadata <- function() {
  root <- benchmark_root()
  benchmark_load()
  git <- function(...) {
    tryCatch(system2("git", c("-C", shQuote(root), ...), stdout = TRUE,
                     stderr = FALSE), error = function(e) NA_character_)
  }
  packages <- c("opal", "RTMB", "TMB", "bench", "callr", "pkgload")
  versions <- vapply(packages, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
  }, character(1))
  list(schema_version = 1L, timestamp_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
       git_sha = git("rev-parse", "HEAD"), git_dirty = git("status", "--porcelain"),
       R = R.version.string, platform = R.version$platform, system = Sys.info(),
       scientific_version = get(".opal_model_scientific_version", asNamespace("opal")),
       packages = versions, opal_path = if (requireNamespace("opal", quietly = TRUE)) find.package("opal") else NA_character_,
       runner = Sys.getenv(c("RUNNER_OS", "RUNNER_ARCH", "RUNNER_NAME", "GITHUB_RUN_ID")),
       workflow = list(
         run_url = if (nzchar(Sys.getenv("GITHUB_RUN_ID"))) paste0(
           Sys.getenv("GITHUB_SERVER_URL"), "/", Sys.getenv("GITHUB_REPOSITORY"),
           "/actions/runs/", Sys.getenv("GITHUB_RUN_ID")) else NA_character_,
         attempt = Sys.getenv("GITHUB_RUN_ATTEMPT"), job = Sys.getenv("GITHUB_JOB"),
         timing_profile = Sys.getenv("OPAL_BENCHMARK_TIMING_PROFILE"),
         rounds = Sys.getenv("OPAL_BENCHMARK_ROUNDS")),
       threads = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                              # Set by setup-opal-env on a runner with a faulty BLAS (#274).
                              "OPENBLAS_CORETYPE")),
       cpu = if (file.exists("/proc/cpuinfo")) unique(grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)) else NA_character_,
       peak_rss_method = "Linux VmHWM minus a fresh idle process loading opal and bench; 5 MiB comparison floor; limit +20% (or tolerance if larger) against the committed baseline, tolerance same-runner (R-only cases: gated only together with peak_heap_bytes)",
       peak_heap_method = paste("R-only cases in timing-ab: gc() 'max used' cells after the measured",
                                "runs less the cells in use at gc(reset = TRUE) just before them,",
                                "times their size; 5 MiB comparison floor"),
       fit_evals_method = "Two-pass nlminb fits; Opakapaka count rows are medians over eight fixed starts; other fits use one start. Wrappers count actual calls; iterations summed across passes",
       source_md5 = tools::md5sum(c(file.path(root, "tests/testthat/helper-benchmark.R"),
                                  list.files(file.path(root, "data"), pattern = "\\.rda$",
                                             full.names = TRUE))))
}

benchmark_retain_instruction_metadata <- function(metadata, previous_metadata,
                                                 instructions_path) {
  if (!nzchar(instructions_path) &&
      !is.null(previous_metadata$instruction_measurement)) {
    metadata$instruction_measurement <- previous_metadata$instruction_measurement
  }
  metadata
}

# Instruction provenance is layer-wide, so only a complete measured artifact
# may replace it; a partial one would leave stale rows under new provenance.
benchmark_merge_instructions <- function(results, metadata, instructions, source = list()) {
  required <- c("case", "metric", "value", "units")
  x <- instructions$results
  if (!is.data.frame(x) || !all(required %in% names(x)) ||
      any(x$metric != "instructions") || any(!is.finite(x$value)) ||
      any(x$value <= 0) || anyDuplicated(x[c("case", "metric")])) {
    stop("Invalid measured instruction artifact.")
  }
  expected <- benchmark_instruction_cases()
  if (!setequal(x$case, expected) || nrow(x) != length(expected)) {
    stop("Instruction artifact must contain exactly the cases ",
         paste(expected, collapse = ", "), "; got ", paste(x$case, collapse = ", "))
  }
  results <- rbind(results[results$metric != "instructions", required], x[required])
  metadata$instruction_measurement <- c(source, list(metadata = instructions$metadata))
  list(results = results, metadata = metadata)
}

# Metadata of a baseline updated by a run. A full run replaces the top-level
# metadata; a run of a subset of the cases (`subset`) leaves it as it was, since
# it describes the rows the run did not measure, and is recorded only under
# `measurement_runs`, with the cases it measured (as #321 did by hand, 0c32ea4).
benchmark_updated_metadata <- function(previous, run, subset) {
  if (is.null(previous)) {
    # A first run starts its own history and names its CPU, as a later update does.
    run$measurement_runs <- list(run)
    if (length(run$cpu) && !all(is.na(run$cpu))) run$cpu_models <- unique(run$cpu[!is.na(run$cpu)])
    return(run)
  }
  history <- previous$measurement_runs
  if (is.null(history)) history <- list(previous)
  top <- if (subset) previous else run
  # A subset run's hosted run joins the baseline's provenance (as in 0c32ea4).
  url <- run$workflow$run_url
  if (subset && is.character(url) && length(url) == 1L && !is.na(url) && nzchar(url)) {
    top$hosted_artifacts <- unique(c(top$hosted_artifacts, url))
  }
  # A subset run that measured opaka_fit also measured its eight starts.
  if (subset && "opaka_fit" %in% run$cases && !is.null(run$opaka_count_measurement)) {
    top$opaka_count_measurement <- run$opaka_count_measurement
  }
  top$measurement_runs <- c(history, list(run))
  # The CPU models of the runs behind the baseline's rows (hosted runners mix
  # AMD and Intel, whose fit counts and timings differ; #321): a full run
  # replaces every row, so only it counts; a subset run adds its own CPU to
  # those already named. Absent when no run recorded a CPU.
  cpus <- if (subset) c(if (is.null(previous$cpu_models)) previous$cpu else previous$cpu_models, run$cpu) else run$cpu
  cpus <- unique(cpus[!is.na(cpus)])
  top$cpu_models <- if (length(cpus)) cpus else NULL
  top
}

# The cases dev/update-benchmark-baseline.R measures. It runs the harness as a
# plain script, and the R-side cases' peak RSS then differs from the memory
# job's (the test run), so it never measures them: they are left out of its
# default selection and refused when named.
benchmark_script_cases <- function() {
  cases <- benchmark_cases()
  r_side <- intersect(cases, benchmark_r_side_cases())
  if (!length(r_side)) return(cases)
  if (nzchar(Sys.getenv("OPAL_BENCHMARK_CASES"))) {
    stop("dev/update-benchmark-baseline.R does not measure the R-side cases (",
         paste(r_side, collapse = ", "), "): run as a script, their peak RSS differs from ",
         "the memory job's. Measure them with the memory job in update mode ",
         "(OPAL_BENCHMARK_UPDATE=true testthat::test_local(filter = \"benchmark-models\"), ",
         "or dispatch benchmark.yaml with update_baseline) and merge those rows.",
         call. = FALSE)
  }
  message("dev/update-benchmark-baseline.R leaves out the R-side cases (",
          paste(r_side, collapse = ", "), "); measure them with the memory job in ",
          "update mode.")
  setdiff(cases, r_side)
}

# The cases a full baseline refresh measures: every case, except the full IO
# yellowfin fit count when OPAL_BENCHMARK_FULL_FITS is false.
benchmark_full_case_set <- function() {
  cases <- benchmark_case_names()
  if (identical(Sys.getenv("OPAL_BENCHMARK_FULL_FITS"), "false")) {
    cases <- setdiff(cases, "io_yft_fit_evals")
  }
  cases
}

benchmark_check_baseline <- function(results) {
  cases <- benchmark_case_names()
  # The setup split is optional: absent, or NA when the adapter could not be
  # timed. Every other row must be finite.
  optional <- results$metric %in% benchmark_split_metrics() & is.na(results$value)
  if (!is.data.frame(results) || anyDuplicated(results[c("case", "metric")]) ||
      any((!is.finite(results$value) & !optional) | results$value < 0, na.rm = TRUE)) {
    stop("Baseline rows must be unique, finite and non-negative.")
  }
  unknown <- setdiff(results$case, cases)
  if (length(unknown)) stop("Unknown baseline case(s): ", paste(unknown, collapse = ", "))
  missing <- unlist(lapply(cases, function(case) {
    metrics <- c("median_seconds", "mem_alloc_bytes", "structural_bytes", "peak_rss_bytes")
    if (case %in% benchmark_fit_count_cases()) {
      metrics <- c(metrics, "fn_evals", "gr_evals", "iterations")
    }
    if (case %in% benchmark_instruction_cases()) metrics <- c(metrics, "instructions")
    absent <- setdiff(metrics, results$metric[results$case == case])
    if (length(absent)) paste(case, absent) else character()
  }))
  if (length(missing)) stop("Baseline is missing: ", paste(missing, collapse = ", "))
  invisible(results)
}

# Idle metadata is collected from the HEAD checkout's harness, so its git
# fields describe the harness; the measured revision comes from each library.
benchmark_ab_library_metadata <- function(idle, shas) {
  fields <- c("git_sha", "git_dirty", "source_md5")
  stats::setNames(lapply(names(idle), function(version) {
    record <- idle[[version]]$metadata
    record$harness_checkout <- record[fields]
    record[fields] <- NULL
    record$git_sha <- unname(shas[[version]])
    record
  }), names(idle))
}

write_benchmark_results <- function(results, out) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(results, file.path(out, "results.csv"), row.names = FALSE)
  metadata <- attr(results, "benchmark_metadata")
  if (is.null(metadata)) metadata <- benchmark_metadata()
  metadata$idle_hwm_bytes <- attr(results, "idle_hwm_bytes")
  saveRDS(list(results = results, metadata = metadata), file.path(out, "results.rds"))
  formatted <- as.data.frame(lapply(results, function(x) {
    if (is.numeric(x)) format(x, digits = 9, trim = TRUE) else as.character(x)
  }), stringsAsFactors = FALSE)
  rows <- if (nrow(formatted)) apply(formatted, 1L, paste, collapse = " | ") else character()
  summary <- c("# Benchmark results", "", paste("Measured:", metadata$timestamp_utc),
               paste("Commit:", paste(metadata$git_sha, collapse = " ")), "",
               paste0("| ", paste(names(results), collapse = " | "), " |"),
               paste0("| ", paste(rep("---", ncol(results)), collapse = " | "), " |"),
               paste0("| ", rows, " |"))
  note <- attr(results, "not_comparable")
  if (length(note)) {
    summary <- c(summary, "", "## Not comparable", "",
                 paste("Recorded but not compared (a library has no adapter timing):",
                       paste(note, collapse = ", ")))
  }
  if ("peak_heap_bytes" %in% results$metric) {
    summary <- c(summary, "", "## Peak memory of the R-only cases", "",
                 paste("`peak_heap_bytes` is the R heap reached during the measured runs above",
                       "what was in use before them. In the same-runner A/B these cases fail on",
                       "memory only when both it and `peak_rss_bytes` rise beyond the tolerance,",
                       "since each alone moves with when R collects garbage. When only one does,",
                       "both rows are reported, not gated (column `enforced`), with a warning."))
  }
  writeLines(summary, file.path(out, "summary.md"))
  invisible(results)
}
