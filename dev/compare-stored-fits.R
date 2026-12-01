# Compare stored fits before and after a toolchain update (R, RTMB, TMB, ...).
# Run from the repository root:
#
#   Rscript dev/compare-stored-fits.R <old_dir> <new_dir> [output.csv]
#
# <old_dir> and <new_dir> are trees laid out like the repository (for
# example a copy of the files before regeneration, and the repository root
# after it). Files are read with readRDS() only, so nothing is rebuilt or
# refitted. Writes stored-fit-comparison.csv (or [output.csv]) with one row
# per stored fit: the old and new objective, their difference, the largest
# absolute gradient stored with the new fit, and a status of
#   same    |new - old| <= 1e-6
#   better  new < old - 1e-6
#   worse   new > old + 1e-6
#   n/a     no objective stored (see `note`)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript dev/compare-stored-fits.R <old_dir> <new_dir> [output.csv]")
}
old_dir <- args[[1]]
new_dir <- args[[2]]
output <- if (length(args) >= 3L) args[[3]] else "stored-fit-comparison.csv"
tolerance <- 1e-6

num <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x[[1]])

# Objective and max |gradient| of a stored fit, whichever layout it uses:
# an opal_save() envelope ($object$fit), an opal_obj ($fit), a legacy
# save_opal_fit() object ($opt) or a benchmark trajectory ($opt).
fit_summary <- function(x) {
  for (fit in list(x$object$fit, x$fit, x)) {
    if (!is.null(fit$opt$objective)) break
  }
  validation <- if (!is.null(x$object)) x$object$validation else x$validation
  gradient <- num(validation$fit$metrics$max_gradient)
  if (is.na(gradient)) gradient <- num(fit$diagnostics$max_gradient)
  if (is.na(gradient)) gradient <- num(x$diagnostics$max_gradient)
  if (is.na(gradient) && !is.null(x$passes)) {
    last <- x$passes[[length(x$passes)]]
    gradient <- num(last$max_gradient)
  }
  list(objective = num(fit$opt$objective), max_gradient = gradient)
}

# Benchmark trajectories store no gradient; report the optimizer counts.
trajectory_summary <- function(x) {
  out <- fit_summary(x)
  out$note <- paste(names(x$counts), x$counts, sep = " ", collapse = "; ")
  out
}

# One entry per (file, entry): a function of the read object returning
# list(objective, max_gradient, note).
extractors <- list(
  "inst/extdata/opaka_quickstart_fit.rds" = list(fit = fit_summary),
  "inst/extdata/assessment_example.rds" = list(fit = fit_summary),
  "inst/extdata/io_yft_age_sf_fit.rds" = list(`AGE-SF` = fit_summary),
  "tests/testthat/_reference/opaka-quickstart.rds" = list(
    mle = function(x) list(objective = num(x$mle$nll), max_gradient = num(x$mle$max_gr)),
    start = function(x) list(objective = num(x$start$nll), max_gradient = num(x$start$max_gr))),
  "tests/testthat/_fixtures/opal-obj-v1.rds" = list(fit = fit_summary),
  "tests/testthat/_benchmark/trajectories/opaka.rds" = list(final = trajectory_summary),
  "tests/testthat/_benchmark/trajectories/bet.rds" = list(final = trajectory_summary),
  "tests/testthat/_benchmark/trajectories/io_yft.rds" = list(final = trajectory_summary)
)

# The IO YFT bridge stores one summary row per fit and no objective; compare
# the fitted quantities it does store, and its objective when a later
# version adds one.
bridge_file <- "inst/extdata/io_yft_bridge.rds"
bridge_entry <- function(model) function(x) {
  row <- x[x$model == model, , drop = FALSE]
  if (!nrow(row)) return(list(objective = NA_real_, max_gradient = NA_real_,
                              note = "model not in bridge"))
  list(objective = num(row$objective), max_gradient = num(row$max_gradient),
       note = sprintf("B0 %.6g; terminal depletion %.6f; n_par %d; passes %s",
                      num(row$B0), num(row$terminal_depletion),
                      as.integer(num(row$n_par)), row$passes[[1]]))
}
extractors[[bridge_file]] <- sapply(c("LEN", "AGE", "AGE-SF", "AGE-SF-NP"),
                                    bridge_entry, simplify = FALSE)

# The vignette cache stores the objective of the article's model and of its
# unfitted start.
cache_entry <- function(model) function(x) {
  m <- x$models[[model]]
  list(objective = num(m$objective), max_gradient = num(m$fit$max_gradient),
       note = sprintf("B0 %.6g", num(m$B0)))
}
extractors[["inst/extdata/io_yft_vignette_cache.rds"]] <-
  list(age_sf = cache_entry("age_sf"), age_sf_start = cache_entry("age_sf_start"))

read_entry <- function(dir, file, f) {
  path <- file.path(dir, file)
  if (!file.exists(path)) return(list(objective = NA_real_, max_gradient = NA_real_,
                                      note = paste("missing:", path)))
  out <- tryCatch(f(readRDS(path)), error = function(e)
    list(objective = NA_real_, max_gradient = NA_real_,
         note = paste("error:", conditionMessage(e))))
  if (is.null(out$note)) out$note <- ""
  out
}

rows <- list()
for (file in names(extractors)) {
  for (entry in names(extractors[[file]])) {
    f <- extractors[[file]][[entry]]
    old <- read_entry(old_dir, file, f)
    new <- read_entry(new_dir, file, f)
    diff <- new$objective - old$objective
    # Without objectives (the IO YFT bridge), fall back on B0.
    b0 <- function(note) num(as.numeric(sub(".*B0 ([-0-9.e+]+).*", "\\1",
                                           if (grepl("B0 ", note)) note else NA)))
    if (is.na(diff) && !is.na(b0(old$note)) && !is.na(b0(new$note))) {
      change <- b0(new$note) / b0(old$note) - 1
      note_b0 <- sprintf("B0 relative change %.3g", change)
      new$note <- paste(new$note, note_b0, sep = "; ")
    }
    status <- if (is.na(diff)) "n/a" else if (abs(diff) <= tolerance) "same" else
      if (diff < 0) "better" else "worse"
    note <- c(if (nzchar(old$note)) paste("old:", old$note),
              if (nzchar(new$note)) paste("new:", new$note))
    rows[[length(rows) + 1L]] <- data.frame(
      file = file, entry = entry,
      old_objective = old$objective, new_objective = new$objective,
      difference = diff, new_max_gradient = new$max_gradient,
      status = status, note = paste(note, collapse = " | "))
  }
}
result <- do.call(rbind, rows)
utils::write.csv(result, output, row.names = FALSE)
print(result[, c("file", "entry", "old_objective", "new_objective", "difference", "status")],
      row.names = FALSE, digits = 12)
message("Wrote ", output)
