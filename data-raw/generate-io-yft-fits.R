# Fit the Indian Ocean yellowfin models of the io-yft-ss3-comparison
# article (see io-yft-setup.R for what each one is). Run from the package
# root with one thread (OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1); it takes
# about an hour on a hosted runner (each fit about a minute). Afterwards, rerun
# generate-io-yft-vignette-cache.R.
#
#   inst/extdata/io_yft_age_sf_fit.rds    AGE-SF, the article's model
#   inst/extdata/io_yft_bridge.rds        one summary row per fit in the
#                                         article's bridge table
#   inst/extdata/io_yft_multistart.rds    every model's multi-start: one row
#                                         per start, one row per minimum,
#                                         and each minimum's optimum
#
# The likelihood of the age-based models has more than one minimum, and
# which one nlminb() reaches from a given start depends on the R version
# (#171). Every model is therefore fitted with opal_multistart(), from
# starts in the space of its canonical object's fixed effects:
#
#   ss3       SS3's solution;
#   age       AGE's estimates (AGE-SF and AGE-SF-NP, whose canonical start
#             they are);
#   age_minimum_<k>  AGE's other minima (AGE-SF and AGE-SF-NP);
#   stored    the AGE-SF optimum stored in io_yft_age_sf_fit.rds before this
#             run (AGE, AGE-SF and AGE-SF-NP share its parameters);
#   jitter_*  opal_jitter() around the canonical start, on log_B0 and the
#             free selectivity parameters, with a fixed seed.
#
# Each fit takes two nlminb() passes and up to five Newton steps and is
# checked with a gradient tolerance of 1e-4. Each model keeps its
# lowest-objective fit that passes the check (else its lowest converged
# fit), and the next model's canonical starting values come from that fit:
# LEN and AGE start from SS3's solution, AGE-SF and AGE-SF-NP from AGE's
# estimates. AGE-SF-NP's multi-start is of its first, free fit, and its
# lowest-objective free fit is refitted whatever its convergence code (see
# below).
#
# For comparison, the run also fits the chain as it was fitted before
# (arm-b, below): each model once from the one before, except AGE-SF,
# multi-started from that AGE fit. Its results are recorded, not stored as
# fits.
#
# OPAL_IO_YFT_JITTERS sets the number of jittered starts (default 8). With
# OPAL_IO_YFT_CHECKPOINTS (a directory), each model's multi-start is saved
# there as <model>.rds and read back on a later run instead of refitted;
# OPAL_IO_YFT_MODELS (e.g. "AGE-SF,AGE-SF-NP") limits a run to the
# multi-starts of those models, which then stops once a step needs one it
# has neither fitted nor read. Together they split the run into jobs that
# run in parallel: LEN, AGE and arm-b, then AGE-SF and AGE-SF-NP, then the
# rest.
pkgload::load_all()
source("data-raw/io-yft-setup.R")

inputs <- io_yft_inputs()
control <- list(eval.max = 10000, iter.max = 10000)
fit_args <- list(n_passes = 2L, newton_steps = 5L,
                 check_args = list(gradient_tolerance = 1e-4))
n_jitter <- as.integer(Sys.getenv("OPAL_IO_YFT_JITTERS", "8"))
jitter_scale <- c(log_B0 = 0.25, par_sel = 0.5)
jitter_seed <- 191L
metadata <- list(
  stock = "Indian Ocean yellowfin (simulated, replicate 4)",
  source = "SS3 model by M.N. Maunder, H. Xu and C. Minte-Vera (IATTC), converted to opal",
  converter = "https://github.com/N-DucharmeBarth/opal-sandbox (code/rtmb)")
description <- c(
  LEN = "LEN: SS3 age-specific K growth, opal length-based selectivity",
  AGE = "AGE: SS3's age-based selectivity curves, every parameter SS3 estimated",
  `AGE-SF` = "AGE-SF: AGE plus SS3's index size compositions (lambda 0.51)",
  `AGE-SF-NP` = "AGE-SF-NP: AGE-SF with SS3's lambda of 0 on parameter priors")
build <- function(nm, parameters = inputs[[nm]]$parameters, map = inputs[[nm]]$map) {
  bounds <- if (nm == "LEN") NULL else io_yft_age_bounds(parameters, map)
  opal_obj(inputs[[nm]]$data, parameters, map, bounds = bounds, control = control,
           metadata = c(metadata, list(model = description[[nm]])))
}
par_list <- function(x, par) opal_rtmb(x, fresh = TRUE)$env$parList(par)
report_fit <- function(nm, x) {
  v <- x$validation$fit
  cat(sprintf("%s: objective %.4f, %d parameters, max gradient %.2e, check %s\n", nm,
              x$fit$opt$objective, length(x$fit$opt$par), v$metrics$max_gradient,
              isTRUE(v$passes)))
}

# B0, terminal depletion and the weighted likelihood components (as they
# enter the objective) of a fit. `object` is the canonical object's RTMB
# objective: every start's optimum is in its parameter space.
summariser <- function(object) {
  n_ts <- inputs$LEN$data$n_year
  function(fit) {
    r <- object$report(fit$fit$opt$par)
    native <- vapply(r$lf_pred, ncol, integer(1)) == fit$data$n_len
    lf_native <- rep(native, fit$data$lf_n_f)
    c(B0 = r$B0, terminal_depletion = r$static_depletion_y[n_ts],
      nll_index = sum(r$lp_cpue_w), nll_length = sum(r$lp_lf_w[lf_native]),
      nll_sizefreq = sum(r$lp_lf_w[!lf_native]),
      nll_recruitment = sum(r$lp_rec_w) + sum(r$lp_init_rec_w),
      nll_prior = sum(r$lp_prior_w), nll_penalty = sum(r$lp_penalty_w))
  }
}

# The AGE-SF optimum stored before this run, if any
stored_file <- file.path("inst", "extdata", "io_yft_age_sf_fit.rds")
stored_par <- if (file.exists(stored_file)) readRDS(stored_file)$object$fit$opt$par

checkpoints <- Sys.getenv("OPAL_IO_YFT_CHECKPOINTS")
if (nzchar(checkpoints)) dir.create(checkpoints, showWarnings = FALSE, recursive = TRUE)
only <- Sys.getenv("OPAL_IO_YFT_MODELS")
only <- if (nzchar(only)) strsplit(only, ",", fixed = TRUE)[[1]]

# Multi-start fit of model `nm` from canonical parameters `parameters`, from
# every start or (`all = FALSE`) from SS3's solution alone, checkpointed as
# `<id>.rds`; NULL when OPAL_IO_YFT_MODELS leaves out `id` (unless `run`)
multistart <- function(nm, parameters = inputs[[nm]]$parameters, map = inputs[[nm]]$map,
                       all = TRUE, id = nm, run = FALSE, extra = list(),
                       keep = if (all) "minima" else "all") {
  file <- if (nzchar(checkpoints)) file.path(checkpoints, paste0(id, ".rds"))
  if (!is.null(file) && file.exists(file)) {
    cat(sprintf("\n%s: multi-start read from %s\n", id, file))
    return(readRDS(file))
  }
  if (!run && !is.null(only) && !id %in% only) return(NULL)
  x <- build(nm, parameters, map)
  object <- opal_rtmb(x, fresh = TRUE)
  starts <- list(ss3 = opal_rtmb(build(nm, map = map), fresh = TRUE)$par)
  if (all) {
    jitters <- opal_jitter(x, n = n_jitter, scale = jitter_scale, seed = jitter_seed)
    if (!identical(unname(jitters$start), unname(starts$ss3))) starts$age <- jitters$start
    if (identical(names(stored_par), names(object$par))) starts$stored <- stored_par
    starts <- c(starts, extra, jitters[names(jitters) != "start"])
  } else if (!identical(unname(object$par), unname(starts$ss3))) {
    starts <- list(age = object$par)
  }
  cat(sprintf("\n%s: %d starts\n", id, length(starts)))
  result <- do.call(opal_multistart, c(list(x, starts), fit_args,
    list(summarise = summariser(object), keep = keep, verbose = 1L)))
  # A single start that did not converge is still the fit, as before
  # multi-starts (arm-b's AGE-SF-NP free fit)
  if (is.null(result$fit) && !all) {
    result$fit <- result$fits[[1]]
    result$settings$selected <- names(starts)[1]
  }
  print(result$minima)
  # Where nlminb() stops can depend on the CPU, so record the machine
  result$machine <- list(
    cpu = tryCatch(sub(".*:\\s*", "", grep("^model name", readLines("/proc/cpuinfo"),
                                            value = TRUE)[1]), error = function(e) NA_character_),
    blas = extSoftVersion()[["BLAS"]], R = R.version.string)
  if (!is.null(file)) saveRDS(result, file, version = 3L)
  result
}

# What io_yft_multistart.rds keeps of a multi-start: its tables, and the
# optimum of each minimum (its representative fit's; with keep = "all", of
# each start) as `par`, the optimiser's vector, and as `parameters`, the
# full parameter list
multistart_record <- function(result) {
  list(table = result$table, minima = result$minima, settings = result$settings,
       machine = result$machine,
       optima = lapply(Filter(Negate(is.null), result$fits), function(f) list(
         start = f$fit$diagnostics$optimisation$start$label,
         objective = f$fit$opt$objective, par = f$fit$opt$par,
         parameters = par_list(f, f$fit$opt$par))))
}

# AGE-SF-NP's final fit from its free fit `x`. Without the prior, several
# selectivity parameters are not identified: the likelihood is flat in them.
# Parameters with a Hessian diagonal below 1e-3 at the free fit's optimum
# are held there, which leaves the objective unchanged, and any parameter
# still dominating a near-zero eigenvalue is added, before the final fit is
# checked. The check is reported, not required: without priors the Hessian
# need not be positive definite.
hold <- function(map, cells) {
  lv <- matrix(as.integer(map$par_sel), nrow = inputs$LEN$data$n_fishery)
  lv[lv %in% lv[cells]] <- NA_integer_
  map$par_sel <- factor(as.vector(lv))
  map
}
first_cells <- function(map) {
  lv <- matrix(as.integer(map$par_sel), nrow = inputs$LEN$data$n_fishery)
  vapply(seq_len(max(lv, na.rm = TRUE)), function(k) which(lv == k)[1], integer(1))
}
refit_np <- function(x) {
  hess <- opal_rtmb(x, fresh = TRUE)$he(x$fit$opt$par)
  sel <- grep("^par_sel", names(x$fit$opt$par))
  map <- hold(inputs$`AGE-SF-NP`$map,
              first_cells(inputs$`AGE-SF-NP`$map)[abs(diag(hess)[sel]) < 1e-3])
  p_free <- par_list(x, x$fit$opt$par)
  for (round in 1:3) {
    y <- opal_fit(build("AGE-SF-NP", p_free, map), n_passes = 2L, check = FALSE)
    e <- eigen(opal_rtmb(y, fresh = TRUE)$he(y$fit$opt$par), symmetric = TRUE)
    small <- which(abs(e$values) < 1e-6)
    if (!length(small)) break
    sel_y <- grep("^par_sel", names(y$fit$opt$par))
    add <- vapply(small, function(k) sel_y[which.max(abs(e$vectors[sel_y, k]))], integer(1))
    p_free <- par_list(y, y$fit$opt$par)
    map <- hold(map, first_cells(map)[match(add, sel_y)])
  }
  # No Newton steps: the Hessian is positive definite but nearly singular
  # (condition about 1e9), and the steps lower the objective by about 1e-4
  # while raising the largest gradient from about 5e-3 to 5 or more
  fit <- do.call(opal_fit, c(list(build("AGE-SF-NP", p_free, map)),
                             utils::modifyList(fit_args, list(newton_steps = 0L))))
  report_fit("AGE-SF-NP", fit)
  fit
}

change <- c(
  LEN = "Estimate opal's length-based selectivity",
  AGE = "SS3's age-based curves and mirrors; every parameter SS3 estimated",
  `AGE-SF` = "Add SS3's index size compositions (lambda 0.51)",
  `AGE-SF-NP` = "Switch off the priors (SS3's lambda of 0)")
bridge_of <- function(fits) do.call(rbind, lapply(names(change), function(nm)
  io_yft_bridge_row(fits[[nm]], nm, change[[nm]])))
fit_hours <- function(runs) sum(vapply(runs, function(r) sum(r$table$elapsed), numeric(1))) / 3600

# Comparison arm (#191, "arm-b"): the chain as fitted before multi-starts,
# each model once from the one before (LEN and AGE from SS3's solution,
# AGE-SF-NP from AGE's estimates), except AGE-SF, multi-started from AGE's
# estimates with the same starts as above. Not stored as fits: its tables
# and bridge rows go into io_yft_multistart.rds as `arm_b`.
arm_b <- function() {
  file <- if (nzchar(checkpoints)) file.path(checkpoints, "arm-b.rds")
  if (!is.null(file) && file.exists(file)) {
    cat(sprintf("\narm-b: read from %s\n", file))
    return(readRDS(file))
  }
  if (!is.null(only) && !"arm-b" %in% only) return(NULL)
  runs <- list(LEN = multistart("LEN", all = FALSE, id = "arm-b-LEN", run = TRUE),
               AGE = multistart("AGE", all = FALSE, id = "arm-b-AGE", run = TRUE))
  p <- par_list(runs$AGE$fit, runs$AGE$fit$fit$opt$par)
  runs$`AGE-SF` <- multistart("AGE-SF", p, id = "arm-b-AGE-SF", run = TRUE)
  runs$`AGE-SF-NP` <- multistart("AGE-SF-NP", p, all = FALSE, id = "arm-b-AGE-SF-NP", run = TRUE)
  t1 <- Sys.time()
  fits <- lapply(runs, `[[`, "fit")
  fits$`AGE-SF-NP` <- refit_np(fits$`AGE-SF-NP`)
  result <- list(models = lapply(runs, multistart_record), bridge = bridge_of(fits),
                 fit_hours = fit_hours(runs),
                 refit_hours = as.numeric(difftime(Sys.time(), t1, units = "hours")))
  print(result$bridge)
  if (!is.null(file)) saveRDS(result, file, version = 3L)
  result
}

# Stop, without saving, when a step needs a multi-start this run left out
need <- function(...) {
  if (!all(c(...) %in% names(runs)) || is.null(comparison)) {
    cat("Stopping: the next step needs a multi-start this run does not fit.\n")
    quit(save = "no")
  }
}

# For report-only contract changes, rebuild AGE-SF with its verified saved
# optimum. The bridge and the multi-start results have no likelihood
# components and need no regeneration.
previous <- Sys.getenv("OPAL_REBUILD_FROM")
if (!nzchar(previous)) {
started <- Sys.time()
comparison <- arm_b()
runs <- list()
fits <- list()
for (nm in c("LEN", "AGE")) {
  runs[[nm]] <- multistart(nm)
  if (is.null(runs[[nm]])) next
  fits[[nm]] <- runs[[nm]]$fit
  report_fit(nm, fits[[nm]])
  stopifnot(isTRUE(fits[[nm]]$validation$fit$passes))
}
if (is.null(runs$AGE)) need("AGE")
p_age <- par_list(fits$AGE, fits$AGE$fit$opt$par)

# AGE's other minima, as starts for AGE-SF and AGE-SF-NP
age_minima <- runs$AGE$fits[names(runs$AGE$fits) != paste0("minimum_",
  runs$AGE$table$minimum[runs$AGE$table$start == runs$AGE$settings$selected])]
age_minima <- stats::setNames(lapply(age_minima, function(f) f$fit$opt$par),
                              paste0("age_", names(age_minima)))
runs$`AGE-SF` <- multistart("AGE-SF", p_age, extra = age_minima)
if (!is.null(runs$`AGE-SF`)) {
  fits$`AGE-SF` <- runs$`AGE-SF`$fit
  report_fit("AGE-SF", fits$`AGE-SF`)
  stopifnot(isTRUE(fits$`AGE-SF`$validation$fit$passes))
}

# AGE-SF-NP: the multi-start is of the free fit (AGE's map)
# Most of its free fits stop with nlminb() code 1 (flat directions), which
# opal_multistart() leaves out of its minima, and which of them converge
# depends on the CPU. The fit refitted is therefore the lowest-objective
# free fit whatever its convergence code (as when it was fitted once), so
# every fit is kept.
runs$`AGE-SF-NP` <- multistart("AGE-SF-NP", p_age, extra = age_minima, keep = "all")
need("LEN", "AGE-SF", "AGE-SF-NP")
t1 <- Sys.time()
np_table <- runs$`AGE-SF-NP`$table
np_free <- np_table$start[which.min(np_table$objective)]
cat(sprintf("AGE-SF-NP: refitting the free fit from start %s\n", np_free))
fits$`AGE-SF-NP` <- refit_np(runs$`AGE-SF-NP`$fits[[np_free]])
refit_hours <- as.numeric(difftime(Sys.time(), t1, units = "hours"))

# Save -----------------------------------------------------------------------
bridge <- bridge_of(fits)
print(bridge)
saveRDS(bridge, file.path("inst", "extdata", "io_yft_bridge.rds"), compress = "xz", version = 3L)

saveRDS(list(
  created = format(Sys.time(), tz = "UTC", usetz = TRUE),
  R = R.version.string,
  opal = as.character(utils::packageVersion("opal")),
  commit = tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE),
                    error = function(e) NA_character_),
  settings = list(n_jitter = n_jitter, jitter_scale = jitter_scale,
                  jitter_seed = jitter_seed, fit = fit_args),
  # Fitting time (hours, sums of the fits' elapsed times) of each arm
  hours = c(multistart = fit_hours(runs) + refit_hours,
            arm_b = comparison$fit_hours + comparison$refit_hours),
  models = lapply(runs, multistart_record),
  # The AGE-SF-NP free fit the bridge's AGE-SF-NP row was refitted from
  np_free = np_free,
  arm_b = comparison),
  file.path("inst", "extdata", "io_yft_multistart.rds"), compress = "xz", version = 3L)
} else {
  old <- readRDS(previous)$object
  x <- opal_obj(old$data, old$parameters, old$map, random = old$random,
    bounds = old$bounds, control = old$control,
    makeadfun_args = old$makeadfun_args, metadata = old$provenance$metadata)
  object <- opal_rtmb(x, fresh = TRUE)
  stopifnot(identical(names(object$par), names(old$fit$opt$par)),
            abs(object$fn(old$fit$opt$par) - old$fit$opt$objective) < 1e-8,
            all(is.finite(object$gr(old$fit$opt$par))))
  fits <- list(`AGE-SF` = opal_attach_fit(x, old$fit$opt,
    check_args = list(gradient_tolerance = 1e-4)))
  stopifnot(isTRUE(fits$`AGE-SF`$validation$fit$passes))
  report_fit("AGE-SF", fits$`AGE-SF`)
}
opal_save(fits$`AGE-SF`, stored_file, compress = "xz", overwrite = TRUE)
