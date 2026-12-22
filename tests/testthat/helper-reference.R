# Reference harness against opal 0.2.1 (#307). Functions only: nothing here
# runs, installs or evaluates a model at source time.
#
# opal 0.2.1 (tag v0.2.1) lives in its own library, written by
# dev/install-reference-library.R, and is evaluated in a child R process with
# the benchmark harness's mechanism (benchmark_child_process() and
# benchmark_load(), helper-benchmark.R). Tests that compare with it call
# expect_matches_reference(), or skip_if_no_reference() and reference_run(),
# and live in files named test-reference-<topic>.R, which the CI job
# (.github/workflows/reference.yaml) selects.

reference_version <- function() "0.2.1"
reference_sha <- function() "e02006d04cbbada890f7998604c41b2588a0e879"

# Session cache of 0.2.1 records (a heavy model costs about a minute).
.reference_cache <- new.env(parent = emptyenv())

# ---- the library -----------------------------------------------------------

reference_default_library <- function() {
  file.path(tools::R_user_dir("opal", "cache"), "reference",
            sprintf("opal-%s-R%s.%s", reference_version(), R.version$major,
                    sub("[.].*$", "", R.version$minor)))
}

# What is wrong with a library, or NULL when it holds the tagged 0.2.1.
reference_library_problem <- function(path) {
  description <- file.path(path, "opal", "DESCRIPTION")
  if (!file.exists(description)) return("no opal package")
  fields <- read.dcf(description, fields = c("Version", "RemoteSha"))[1L, ]
  if (!identical(fields[["Version"]], reference_version())) {
    return(paste("opal", fields[["Version"]]))
  }
  if (!identical(fields[["RemoteSha"]], reference_sha())) {
    return("opal 0.2.1 without the v0.2.1 commit")
  }
  NULL
}

# For a library that is there but is not the right one.
reference_install_advice <- function() {
  paste("Run Rscript dev/install-reference-library.R <empty folder> and set",
        "OPAL_REFERENCE_LIBRARY to that folder.")
}

# Path of the 0.2.1 library, or NA with the attribute "reason". A library named
# in OPAL_REFERENCE_LIBRARY that cannot be used is an error, never a skip.
reference_library <- function() {
  path <- Sys.getenv("OPAL_REFERENCE_LIBRARY")
  if (nzchar(path)) {
    found <- reference_library_problem(path)
    if (!is.null(found)) {
      stop("OPAL_REFERENCE_LIBRARY (", path, ") is not an opal 0.2.1 library: ", found,
           ". ", reference_install_advice(), call. = FALSE)
    }
  } else {
    path <- reference_default_library()
    if (!is.null(reference_library_problem(path))) {
      return(structure(NA_character_, reason =
        "no reference library; run Rscript dev/install-reference-library.R."))
    }
  }
  if (!requireNamespace("callr", quietly = TRUE)) {
    return(structure(NA_character_, reason = "the callr package is not installed."))
  }
  path
}

# Installs the source folder `package` in `library`, for
# dev/install-reference-library.R. The child takes this session's library paths
# and reads no profile: that of a checkout would start renv, which can install
# itself and hide the installed dependencies. R_LIBS is set in this process
# because system2(env = ) does not set variables on Windows.
reference_install_package <- function(package, library, quiet = FALSE) {
  old <- Sys.getenv("R_LIBS", unset = NA)
  on.exit(if (is.na(old)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old))
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  output <- if (quiet) FALSE else ""
  status <- system2(file.path(R.home("bin"), "R"),
                    c("--no-init-file", "CMD", "INSTALL", "--no-docs",
                      paste0("--library=", shQuote(normalizePath(library))), shQuote(package)),
                    stdout = output, stderr = output)
  if (status != 0L) stop("R CMD INSTALL failed: ", package, call. = FALSE)
  invisible(library)
}

# The folder of the helper files, which the child sources.
reference_helper_dir <- function() {
  here <- normalizePath(getwd())
  if (file.exists(file.path(here, "helper-reference.R"))) return(here)
  file.path(benchmark_root(), "tests", "testthat")
}

# Runs `fun` with opal 0.2.1 loaded and returns its value. `fun` must be
# self-contained: its environment is dropped, because serialising a test's
# environment would load the current opal in the child. The child takes this
# session's thread settings, not the benchmarks' single thread: BLAS results
# differ in the last digits with the number of threads, which a model with
# random effects shows in its gradient.
reference_run <- function(fun, args = list(), library = reference_library()) {
  benchmark_check_arg(is.function(fun), "fun", "a function")
  benchmark_check_arg(is.list(args), "args", "a list")
  benchmark_check_arg(is.character(library) && length(library) == 1L, "library", "one path")
  if (is.na(library)) {
    reason <- attr(library, "reason")
    stop("The opal 0.2.1 reference library is not available: ",
         if (is.null(reason)) "`library` is NA." else reason, call. = FALSE)
  }
  benchmark_check_arg(dir.exists(library), "library",
                      paste0("an existing folder (", library, " is not)"))
  environment(fun) <- globalenv()
  benchmark_child_process(function(fun, args, helpers, library) {
    for (file in c("helper-benchmark.R", "helper-reference.R")) {
      source(file.path(helpers, file), local = globalenv())
    }
    benchmark_load(library)
    reference_check_child(library)
    # Arguments are passed by name of place, not by value, so that an error's
    # call does not carry whole data lists back.
    places <- lapply(seq_along(args), function(i) call("[[", quote(args), i))
    names(places) <- names(args)
    eval(as.call(c(list(quote(fun)), places)))
  }, args = list(fun, args, reference_helper_dir(), normalizePath(library)),
  env = Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"),
                   unset = NA, names = TRUE))
}

reference_check_child <- function(library) {
  path <- normalizePath(getNamespaceInfo("opal", "path"))
  version <- as.character(getNamespaceVersion("opal"))
  if (!identical(version, reference_version()) ||
      !identical(path, normalizePath(file.path(library, "opal"), mustWork = FALSE))) {
    stop("The reference child loaded opal ", version, " from ", path, ", not 0.2.1 from ",
         library, ".", call. = FALSE)
  }
  # Later commits have the same version.
  problem <- reference_library_problem(library)
  if (!is.null(problem)) {
    stop("The reference child loaded ", problem, " from ", library, ". ",
         reference_install_advice(), call. = FALSE)
  }
  invisible(TRUE)
}

# ---- models and points -----------------------------------------------------

reference_models <- function() c("opaka", "io_yft", "opal_baseline", "wcpo_bet")

# Models whose tapes take about a minute per version to build.
reference_heavy_models <- function() setdiff(reference_models(), "opaka")

reference_check_model <- function(model) {
  benchmark_check_arg(
    is.character(model) && length(model) == 1L && model %in% reference_models(),
    "model", paste("one of:", paste(reference_models(), collapse = ", ")))
}

reference_check_inputs <- function(inputs) {
  benchmark_check_arg(is.list(inputs) && is.list(inputs$data) && is.list(inputs$parameters),
                      "inputs", "a list with the lists data and parameters")
}

reference_check_points <- function(points) {
  benchmark_check_arg(
    is.list(points) && length(points) > 0L && !is.null(names(points)) &&
      all(nzchar(names(points))) && !anyDuplicated(names(points)) &&
      all(vapply(points, is.numeric, logical(1))),
    "points", "a named list of parameter vectors")
}

reference_check_quantities <- function(quantities) {
  benchmark_check_arg(is.character(quantities) && length(quantities) > 0L && !anyNA(quantities),
                      "quantities", "quantity names or \"all\"")
}

reference_check_tolerance <- function(tolerance) {
  benchmark_check_arg(
    is.numeric(tolerance) && length(tolerance) > 0L && all(is.finite(tolerance)) &&
      all(tolerance >= 0) && (length(tolerance) == 1L || !is.null(names(tolerance))),
    "tolerance", "a non-negative number, or a vector named by quantity")
}

# The relative tolerance of the stored values, which another platform wrote.
reference_stored_tolerance <- function() {
  text <- Sys.getenv("OPAL_REFERENCE_TOL")
  value <- if (nzchar(text)) suppressWarnings(as.numeric(text)) else 1e-6
  if (!is.finite(value) || value < 0) {
    stop("OPAL_REFERENCE_TOL must be a finite non-negative number, not \"", text, "\".",
         call. = FALSE)
  }
  value
}

reference_is_record <- function(x) {
  is.list(x) && is.list(x$points) && length(x$points) > 0L && !is.null(names(x$points)) &&
    all(vapply(x$points, function(point) is.list(point) && is.list(point$values), logical(1)))
}

# The 0.2.0 inputs of a bundled model, built by the current package. The same
# objects go to both versions: the harness compares engines, not data
# preparation.
reference_inputs <- function(model) {
  reference_check_model(model)
  inputs <- if (model == "wcpo_bet") reference_wcpo_bet_inputs() else
    benchmark_inputs(if (model == "opal_baseline") "bet" else model)
  list(data = inputs$data, parameters = inputs$parameters, map = inputs$map, random = NULL)
}

# wcpo_bet ships without compositions, so without the length grid the model
# needs: add the length compositions of fisheries 8 and 9, and start from a
# larger stock, as test-biological-validation.R does.
reference_wcpo_bet_inputs <- function() {
  env <- new.env()
  utils::data(list = "wcpo_bet_lf", package = "opal", envir = env)
  bundled <- opal::get_data("wcpo_bet", include_parameters = TRUE)
  lf <- as.data.frame(env$wcpo_bet_lf)
  samples <- unique(lf[c("fishery", "year", "month", "ts")])
  samples <- samples[order(samples$fishery, samples$ts), ]
  bins <- unique(lf$bin)
  key <- function(x) paste(x$fishery, x$year, x$month, x$ts)
  counts <- matrix(0, nrow(samples), length(bins), dimnames = list(NULL, bins))
  counts[cbind(match(key(lf), key(samples)), match(lf$bin, bins))] <- lf$value
  wide <- cbind(samples, as.data.frame(counts, check.names = FALSE))
  rownames(wide) <- NULL
  data <- suppressMessages(opal::prep_lf_data(bundled$data, wide, lf_keep_fisheries = c(8, 9)))
  parameters <- bundled$parameters
  parameters$log_B0 <- 15
  list(data = data, parameters = parameters, map = opal::get_map(parameters))
}

# The start values and a perturbed vector: at the start values many deviations
# are zero, which hides errors in how they enter.
reference_points <- function(par) {
  benchmark_check_arg(is.numeric(par), "par", "a numeric vector")
  list(start = par, perturbed = par + 0.05 * sin(seq_along(par)))
}

# ---- records ---------------------------------------------------------------

reference_quantities <- function() {
  c("objective", "gradient", "spawning_biomass", "spawning_biomass_unfished",
    "depletion_static", "depletion_dynamic", "recruitment", "recruitment_unfished",
    "catch_predicted", "B0", "adreport_spawning_biomass",
    "adreport_spawning_biomass_unfished", "adreport_depletion_static",
    "adreport_depletion_dynamic")
}

reference_objective <- function(inputs, model = opal::opal_model) {
  reference_check_inputs(inputs)
  benchmark_check_arg(is.function(model), "model", "a function")
  suppressWarnings(RTMB::MakeADFun(
    opal::cmb(model, inputs$data), inputs$parameters, map = inputs$map,
    random = inputs$random, silent = TRUE))
}

# Evaluates an RTMB object at each point. `read(obj)` is called straight after
# the objective and gradient at that point, so obj$env$last.par belongs to it.
# It returns a list with the names of reference_quantities() it can give, leaving
# out (not returning as NULL) what it cannot; only
# values and lengths are compared, so an array must keep 0.2.1's order of
# dimensions (catch_predicted: year, season, fishery).
#
# An engine that names or orders its parameters differently gives `par_names`,
# 0.2.1's names, and `index`, the position in obj$par of each parameter of
# 0.2.1. `points` are in 0.2.1's order, and so are the parameters and the
# gradient of the record. A wrong `index` shows only in the start values or the
# results, so compare at the default points, with the objective and gradient
# wherever the engine has them.
reference_record <- function(obj, points = reference_points(stats::setNames(obj$par[index],
                                                                            par_names)),
                             read = reference_read, par_names = names(obj$par),
                             index = seq_along(obj$par)) {
  benchmark_check_arg(is.list(obj) && is.function(obj$fn) && is.function(obj$gr) &&
                        is.numeric(obj$par), "obj", "an RTMB object")
  n <- length(obj$par)
  benchmark_check_arg(
    is.numeric(index) && length(index) == n && !anyNA(index) && all(sort(index) == seq_len(n)),
    "index", "a permutation of the positions in obj$par")
  benchmark_check_arg(
    identical(par_names, names(obj$par)) ||
      (is.character(par_names) && length(par_names) == n && !anyNA(par_names)),
    "par_names", "one name for each parameter in obj$par")
  reference_check_points(points)
  benchmark_check_arg(all(lengths(points) == n), "points",
                      sprintf("vectors of the object's %d parameters", n))
  benchmark_check_arg(is.function(read), "read", "a function")
  list(
    opal_version = as.character(utils::packageVersion("opal")),
    par_names = par_names,
    points = lapply(points, function(par) {
      own <- par
      own[index] <- par
      if (!is.null(names(own))) names(own) <- names(obj$par)
      values <- list(objective = as.numeric(obj$fn(own)),
                     gradient = as.vector(obj$gr(own))[index])
      more <- read(obj)
      if (any(names(values) %in% names(more))) {
        stop("read() must not return objective or gradient.", call. = FALSE)
      }
      list(par = par, values = c(values, more))
    }))
}

# The reported quantities of the 0.2.0 engine at the last evaluated parameters,
# then every element of the report as report$<name>. A quantity that the report
# does not have is left out, so it is missing, not equal to another NULL.
reference_read <- function(obj) {
  benchmark_check_arg(is.list(obj) && is.function(obj$report) && is.environment(obj$env),
                      "obj", "an RTMB object")
  last <- obj$env$last.par
  report <- obj$report(last)
  ad <- reference_adreport(obj, last)
  quantities <- list(
    spawning_biomass = report[["spawning_biomass_y"]],
    spawning_biomass_unfished = report[["spawning_biomass0_y"]],
    depletion_static = report[["static_depletion_y"]],
    depletion_dynamic = report[["dynamic_depletion_y"]],
    recruitment = report[["number_ysa"]][, 1, 1],
    recruitment_unfished = report[["number0_ysa"]][, 1, 1],
    catch_predicted = report[["catch_pred_ysf"]],
    B0 = report[["B0"]],
    adreport_spawning_biomass = ad[["spawning_biomass_y"]],
    adreport_spawning_biomass_unfished = ad[["spawning_biomass0_y"]],
    adreport_depletion_static = ad[["static_depletion_y"]],
    adreport_depletion_dynamic = ad[["dynamic_depletion_y"]])
  c(quantities[!vapply(quantities, is.null, logical(1))],
    stats::setNames(report, paste0("report$", names(report))))
}

# ADREPORT values by name, without a Hessian: the tape sdreport() builds
# internally, built once per object and kept with it.
reference_adreport <- function(obj, par = obj$env$last.par) {
  if (is.null(obj$env$.reference_adreport)) {
    obj$env$.reference_adreport <- RTMB::MakeADFun(
      obj$env$data, obj$env$parameters, type = "ADFun", ADreport = TRUE,
      DLL = obj$env$DLL, silent = TRUE)
  }
  tape <- obj$env$.reference_adreport
  values <- as.vector(tape$fn(par))
  lapply(tape$env$ADreportIndex(), function(index) values[as.vector(index)])
}

# The 0.2.1 record, live. Cached for the session when only `model` is given.
reference_values <- function(model = NULL, inputs = reference_inputs(model), points = NULL) {
  if (is.null(model) && missing(inputs)) stop("Give either model or inputs.", call. = FALSE)
  if (!is.null(model)) reference_check_model(model)
  if (!missing(inputs)) reference_check_inputs(inputs)
  if (!is.null(points)) reference_check_points(points)
  library <- reference_library()
  evaluate <- function() {
    reference_run(function(inputs, points) {
      obj <- reference_objective(inputs)
      reference_record(obj, if (is.null(points)) reference_points(obj$par) else points)
    }, list(inputs = inputs, points = points), library = library)
  }
  if (is.null(model) || !missing(inputs) || !is.null(points) || is.na(library)) {
    return(evaluate())
  }
  key <- paste(model, normalizePath(library))
  if (is.null(.reference_cache[[key]])) .reference_cache[[key]] <- evaluate()
  .reference_cache[[key]]
}

# ---- stored values ---------------------------------------------------------

reference_stored_file <- function() {
  file.path(reference_helper_dir(), "_reference", "opal-0.2.1.rds")
}

# The stored 0.2.1 record of a bundled model, or NULL when it has none.
reference_stored <- function(model) {
  reference_check_model(model)
  file <- reference_stored_file()
  if (!file.exists(file)) return(NULL)
  readRDS(file)$models[[model]]
}

# Hash of a model's inputs, the same in every R session and on every platform.
# Only names, dim, dimnames, levels and class count: the bigeye CPUE table
# carries readr's `problems` pointer, whose address changes with the session,
# and a data frame counts as plain whatever its class. Numbers are rounded to 10
# significant digits: some inputs are computed (log(), exp()), and their last
# digits depend on the platform the stored values were written on.
reference_inputs_hash <- function(inputs) {
  plain <- function(x) {
    if (is.function(x)) return(deparse(body(x)))
    if (is.data.frame(x)) class(x) <- "data.frame"
    kept <- attributes(x)
    kept <- kept[intersect(c("names", "dim", "dimnames", "levels", "class"), names(kept))]
    value <- if (is.list(x)) lapply(seq_along(x), function(i) plain(.subset2(x, i))) else
      if (is.numeric(x) || is.logical(x) || is.factor(x)) {
        signif(as.double(unclass(x)), 10) + 0
      } else as.character(x)
    if (length(kept)) list(value, names(kept), lapply(unname(kept), plain)) else value
  }
  rlang::hash(plain(inputs[c("data", "parameters", "map", "random")]))
}

# ---- comparison ------------------------------------------------------------

# Tolerance per quantity: a number for all, or a vector named by quantity
# (quantities it does not name stay at 0).
reference_tolerances <- function(tolerance, quantities) {
  reference_check_tolerance(tolerance)
  if (is.null(names(tolerance))) {
    return(stats::setNames(rep(tolerance, length(quantities)), quantities))
  }
  unknown <- setdiff(names(tolerance), quantities)
  if (length(unknown)) {
    stop("`tolerance` names quantities that are not compared: ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  out <- stats::setNames(rep(0, length(quantities)), quantities)
  out[names(tolerance)] <- tolerance
  out
}

# One quantity: `current` against `reference`, both present.
reference_compare_value <- function(current, reference, tolerance) {
  row <- function(n, n_different, max_abs, max_rel, pass, note = "") {
    data.frame(n = n, n_different = n_different, max_abs = max_abs, max_rel = max_rel,
               pass = pass, note = note, stringsAsFactors = FALSE)
  }
  plain <- function(x) is.numeric(x) || is.logical(x)
  if (!plain(current) || !plain(reference)) {
    same <- identical(current, reference)
    note <- if (same) "" else if (is.null(current)) "NULL in current" else
      if (is.null(reference)) "NULL in reference" else ""
    return(row(1L, as.integer(!same), NA_real_, NA_real_, same, note))
  }
  a <- as.double(current)
  b <- as.double(reference)
  if (length(a) != length(b)) {
    return(row(length(b), NA_integer_, NA_real_, NA_real_, FALSE,
               sprintf("length %d, reference %d", length(a), length(b))))
  }
  if (!length(b)) return(row(0L, 0L, 0, 0, TRUE))
  # Equal values, or the same kind of missing value (NA and NaN differ).
  same <- ifelse(is.na(a) | is.na(b),
                 is.na(a) & is.na(b) & is.nan(a) == is.nan(b), a == b)
  difference <- ifelse(same, 0, ifelse(is.finite(a) & is.finite(b), abs(a - b), Inf))
  largest <- max(difference)
  scale <- max(0, abs(b[is.finite(b)]))
  row(length(b), sum(!same), largest, if (largest == 0) 0 else largest / scale,
      all(same) || (tolerance > 0 && largest <= tolerance * scale))
}

# Parameters of a point must be the same in both records. Against values stored
# on another platform (tolerance > 0) the last digits may differ.
reference_same_par <- function(a, b, tolerance) {
  a <- as.double(a)
  b <- as.double(b)
  identical(a, b) || (tolerance > 0 && length(a) == length(b) &&
                        isTRUE(max(abs(a - b)) <= 1e-12 * max(1, abs(b))))
}

# One row per point and quantity. A point where 0.2.1's own objective is not
# finite tests nothing (every series can be NaN on both sides), so it fails, also
# when `quantities` leaves the objective out. A gradient that is not finite fails
# when it is compared.
reference_compare <- function(current, reference, quantities = reference_quantities(),
                              tolerance = 0) {
  benchmark_check_arg(reference_is_record(current), "current", "a record")
  benchmark_check_arg(reference_is_record(reference), "reference", "a record")
  reference_check_quantities(quantities)
  if (!identical(current$par_names, reference$par_names)) {
    stop("The records have different parameter names (par_names).", call. = FALSE)
  }
  points <- names(reference$points)
  if (!setequal(names(current$points), points)) {
    stop("The records have different points: ", paste(names(current$points), collapse = ", "),
         "; reference ", paste(points, collapse = ", "), ".", call. = FALSE)
  }
  all <- identical(quantities, "all")
  if (all) {
    quantities <- unique(unlist(lapply(reference$points, function(x) names(x$values))))
  }
  tolerance <- reference_tolerances(tolerance, quantities)
  not_finite <- function(x) !is.null(x) && !all(is.finite(as.double(x)))
  rows <- lapply(points, function(point) {
    a <- current$points[[point]]
    b <- reference$points[[point]]
    if (!reference_same_par(a$par, b$par, max(tolerance))) {
      stop("The records have different parameters at point ", point, ".", call. = FALSE)
    }
    if (!"objective" %in% quantities && not_finite(b$values[["objective"]])) {
      quantities <- c(quantities, "objective")
      tolerance[["objective"]] <- 0
    }
    do.call(rbind, lapply(quantities, function(quantity) {
      # By name: with "all", an element that is NULL in both records is equal.
      missing <- c("reference", "current")[c(!quantity %in% names(b$values),
                                             !quantity %in% names(a$values))]
      result <- if (length(missing)) {
        data.frame(n = NA_integer_, n_different = NA_integer_, max_abs = NA_real_,
                   max_rel = NA_real_, pass = FALSE, note = paste("missing in", missing[1L]),
                   stringsAsFactors = FALSE)
      } else {
        reference_compare_value(a$values[[quantity]], b$values[[quantity]],
                                tolerance[[quantity]])
      }
      if (quantity %in% c("objective", "gradient") && !length(missing) &&
          not_finite(b$values[[quantity]])) {
        result$pass <- FALSE
        result$note <- "reference not finite"
      }
      # A quantity asked for by name and empty on both sides, for example after a
      # misspelt element in a reader used for both, compared nothing.
      if (!all && result$pass && !length(b$values[[quantity]])) {
        result$pass <- FALSE
        result$note <- "empty in reference"
      }
      cbind(data.frame(point = point, quantity = quantity, stringsAsFactors = FALSE), result)
    }))
  })
  do.call(rbind, rows)
}

reference_failure_text <- function(comparison, what) {
  if (!NROW(comparison)) {
    return(sprintf("Differs from opal 0.2.1 (%s):\n  nothing was compared", what))
  }
  failed <- comparison[!comparison$pass, ]
  number <- function(x) format(x, digits = 3)
  lines <- vapply(seq_len(nrow(failed)), function(i) {
    x <- failed[i, ]
    detail <- if (nzchar(x$note)) x$note else
      sprintf("%d of %d values differ (max abs %s, max rel %s)", x$n_different, x$n,
              number(x$max_abs), number(x$max_rel))
    sprintf("  %s %s: %s", x$point, x$quantity, detail)
  }, character(1))
  paste(c(sprintf("Differs from opal 0.2.1 (%s):", what), lines), collapse = "\n")
}

# ---- in tests --------------------------------------------------------------

reference_env_true <- function(name) isTRUE(as.logical(Sys.getenv(name)))

reference_on_cran <- function() !interactive() && !reference_env_true("NOT_CRAN")

# reference_library(), after the CRAN skip; an error instead of a missing
# library where OPAL_REFERENCE_REQUIRED=true (the CI job).
reference_library_or_error <- function(what) {
  if (reference_on_cran()) {
    testthat::skip(sprintf("Not compared with opal 0.2.1 (%s): on CRAN.", what))
  }
  library <- reference_library()
  if (is.na(library) && reference_env_true("OPAL_REFERENCE_REQUIRED")) {
    stop("The opal 0.2.1 reference library is required (OPAL_REFERENCE_REQUIRED=true): ",
         attr(library, "reason"), call. = FALSE)
  }
  library
}

# For tests that call reference_run() themselves.
skip_if_no_reference <- function(what) {
  benchmark_check_arg(is.character(what) && length(what) == 1L, "what", "one string")
  library <- reference_library_or_error(what)
  if (is.na(library)) {
    testthat::skip(sprintf("Not compared with opal 0.2.1 (%s): %s", what,
                           attr(library, "reason")))
  }
  invisible(TRUE)
}

# Compares `current`, a record or a function returning one, with opal 0.2.1.
# Without the reference library it compares with the stored values where they
# exist and then skips, so that the test never looks like a full pass.
expect_matches_reference <- function(current, model = NULL, inputs = NULL, points = NULL,
                                     quantities = reference_quantities(), tolerance = 0) {
  if (is.null(model) == is.null(inputs)) stop("Give either model or inputs.", call. = FALSE)
  if (!is.null(model)) reference_check_model(model)
  if (!is.null(inputs)) reference_check_inputs(inputs)
  if (!is.null(points)) reference_check_points(points)
  benchmark_check_arg(is.function(current) || reference_is_record(current), "current",
                      "a record, or a function returning one")
  reference_check_quantities(quantities)
  reference_check_tolerance(tolerance)
  what <- if (is.null(model)) "a model without stored values" else model
  library <- reference_library_or_error(what)
  if (!is.null(model) && model %in% reference_heavy_models() &&
      !reference_env_true("OPAL_EXTENDED_TESTS")) {
    testthat::skip(sprintf(paste("Not compared with opal 0.2.1 (%s): set",
                                 "OPAL_EXTENDED_TESTS=true to run this model."), what))
  }
  expect_record <- function(reference, quantities, tolerance) {
    if (is.function(current)) current <- current()
    comparison <- reference_compare(current, reference, quantities, tolerance)
    testthat::expect(NROW(comparison) > 0L && all(comparison$pass),
                     reference_failure_text(comparison, what))
    invisible(comparison)
  }
  if (!is.na(library)) {
    reference <- if (is.null(model)) reference_values(inputs = inputs, points = points) else
      if (is.null(points)) reference_values(model) else reference_values(model, points = points)
    return(expect_record(reference, quantities, tolerance))
  }

  stored <- if (!is.null(model)) reference_stored(model)
  # Stored values are for reference_points() only.
  if (!is.null(stored) && !is.null(points) &&
      !(setequal(names(points), names(stored$points)) &&
        all(vapply(names(points), function(point) {
          reference_same_par(points[[point]], stored$points[[point]]$par, 1)
        }, logical(1))))) stored <- NULL
  available <- names(stored$points[[1L]]$values)
  all_quantities <- identical(quantities, "all")
  compared <- if (all_quantities) available else intersect(quantities, available)
  if (!length(compared)) skip_if_no_reference(what)
  if (!identical(stored$inputs_hash, reference_inputs_hash(reference_inputs(model)))) {
    testthat::fail(sprintf(paste("Stored 0.2.1 values are for other inputs (%s); run",
                                 "Rscript dev/update-reference-values.R."), what))
    return(invisible(NULL))
  }
  stored_tolerance <- reference_stored_tolerance()
  requested <- quantities
  if (all_quantities) {
    # Only `current` has the names of the rest of the report.
    if (is.function(current)) current <- current()
    benchmark_check_arg(reference_is_record(current), "current", "a record")
    requested <- union(available, names(current$points[[1L]]$values))
  }
  limits <- pmax(reference_tolerances(tolerance, requested), stored_tolerance)
  expect_record(stored, compared, limits[compared])
  left <- if (all_quantities) "the rest of the report" else
    paste(setdiff(quantities, compared), collapse = ", ")
  testthat::skip(paste0(
    "Not compared with opal 0.2.1 itself (", what, "): ", attr(library, "reason"),
    " Compared with stored 0.2.1 values only (relative tolerance ",
    format(max(limits[compared]), digits = 3), ").",
    if (nzchar(left)) paste0(" Not compared: ", left, ".")))
}
