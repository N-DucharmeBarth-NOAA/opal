devtools::load_all()

inputs <- opaka_quickstart_inputs()
# Historical objects are configuration inputs only, never compatible runtimes.
previous <- Sys.getenv("OPAL_REBUILD_FROM")
if (nzchar(previous)) {
  old <- readRDS(previous)
  inputs <- old[c("data", "parameters", "map")]
}
control <- list(eval.max = 10000, iter.max = 10000)
newton <- NULL
obj <- RTMB::MakeADFun(
  func = cmb(opal_model, inputs$data),
  parameters = inputs$parameters,
  map = inputs$map,
  silent = TRUE
)
bounds <- get_bounds(obj, inputs$parameters)
# OPAL_REBUILD_FROM reattaches a verified optimum for report-only changes.
if (nzchar(previous)) {
  stopifnot(identical(names(obj$par), names(old$fit$opt$par)))
  opt <- old$fit$opt
  stopifnot(abs(obj$fn(opt$par) - opt$objective) < 1e-8,
            all(is.finite(obj$gr(opt$par))))
} else {
  opt <- nlminb(
    obj$par, obj$fn, obj$gr,
    lower = bounds$lower, upper = bounds$upper, control = control
  )
  opt <- nlminb(
    opt$par, obj$fn, obj$gr,
    lower = bounds$lower, upper = bounds$upper, control = control
  )
  # Two default passes stop where the relative objective change is small,
  # with a maximum gradient that depends on the CPU (above 1e-3 on some).
  # Polish so that the stored fit passes opal_check() with a wide margin on
  # every machine (issue #178): a tight pass, then bounded Newton steps that
  # never raise the objective.
  two_pass_objective <- opt$objective
  opt <- nlminb(
    opt$par, obj$fn, obj$gr,
    lower = bounds$lower, upper = bounds$upper,
    control = c(control, list(rel.tol = 1e-10))
  )
  newton <- .opal_newton_polish(obj, opt$par, bounds$lower, bounds$upper,
                                max_steps = 10L)
  message(sprintf(
    "Newton polish: %d steps (%s); max gradient %.3g -> %.3g; objective change %.3g",
    newton$steps, newton$stopped, newton$max_gradient_before,
    newton$max_gradient_after, newton$objective_after - two_pass_objective
  ))
  opt$par <- newton$par
  opt$objective <- newton$objective
  opt$message <- paste0(opt$message, " + Newton polish (", newton$steps, " steps)")
  newton$par <- NULL
  stopifnot(newton$stopped == "target",
            opt$objective <= two_pass_objective + 1e-8)
}
# The stored fit must pass opal_check() with margin, also when rebuilt.
stopifnot(max(abs(obj$gr(opt$par))) < 1e-5)
invisible(obj$fn(opt$par))
fit <- opal_fit(
  data = inputs$data,
  obj = obj,
  opt = opt,
  bounds = list(lower = bounds$lower, upper = bounds$upper),
  control = control,
  estimability = tryCatch(check_estimability(obj), error = identity),
  diagnostics = c(list(max_gradient = max(abs(obj$gr(opt$par)))),
                  if (!is.null(newton)) list(newton = newton)),
  metadata = list(stock = "Opakapaka", model = "Fixed-effects quickstart")
)
output <- "inst/extdata/opaka_quickstart_fit.rds"
# Validate a copy first: the bundled fit is replaced only if the new one passes.
candidate <- tempfile(fileext = ".rds")
save_opal_fit(fit, candidate)
read_opal_fit(candidate, strict = TRUE)
checked <- opal_check(opal_read(candidate), scope = "fit")
stopifnot(isTRUE(checked$validation$fit$passes),
          checked$validation$fit$metrics$max_gradient < 1e-5)
if (!isTRUE(file.copy(candidate, output, overwrite = TRUE))) {
  stop("Could not install the validated fit; it is kept at ", candidate, call. = FALSE)
}
unlink(candidate)
