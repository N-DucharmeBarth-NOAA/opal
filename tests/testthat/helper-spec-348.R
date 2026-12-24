# Models for the specification tests of #348 (fit outputs by name): a small
# configured model with awkward fleet names, and fits attached at a given
# point (no optimisation), so that each test file stays fast.

spec348_quiet <- function(x) suppressMessages(suppressWarnings(x))

spec348_fleets <- c("Long line A", "PS 'big' \"x\"", "1")
spec348_indices <- c("CPUE north", "2")

spec348_data <- function(fleets = spec348_fleets, indices = spec348_indices) {
  time <- expand.grid(month = c(2L, 5L, 8L, 11L), year = 2001:2004)
  catch <- do.call(rbind, lapply(seq_along(fleets), function(f) {
    data.frame(fleet = fleets[f], year = time$year, month = time$month,
               value = 20 * f + seq_len(nrow(time)) %% 3, units = "t")
  }))
  index <- do.call(rbind, lapply(seq_along(indices), function(i) {
    data.frame(index = indices[i], fleet = fleets[c(1L, 3L)[i]], year = time$year,
               month = time$month, value = 1 + 0.05 * sin(seq_len(nrow(time)) + i),
               sd_log = 0.2, units = "numbers")
  }))
  lower <- seq(20, by = 10, length.out = 8)
  comps <- do.call(rbind, lapply(seq_along(fleets), function(f) {
    do.call(rbind, lapply(2001:2004, function(y) {
      data.frame(fleet = fleets[f], type = "length", year = y, month = 5L,
                 bin_lower = lower, bin_upper = lower + 10,
                 count = c(2, 5, 9, 14, 12, 8, 4, 2) + f)
    }))
  }))
  opal_data(catch = catch, indices = index, compositions = comps)
}

# Names of parameters of a fit in opt$par order (`par_sel[3]`, `log_B0`).
spec348_names <- function(par) opal:::.opal_expand_parameter_names(names(par))

spec348_config <- function(data = spec348_data()) {
  bio <- biology(natural_mortality = 0.4, growth = c(Linf = 100, k = 0.4, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 55, length_95 = 75),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  spec348_quiet(opal_config(data, dt = 0.25, catch_method = "harvest_rate", biology = bio))
}

# opal_obj of a configuration, built (no fit).
spec348_obj <- function(cfg) spec348_quiet(opal_build(spec348_quiet(opal_obj(
  spec348_quiet(opal_setup(cfg))))))

# A fit attached at the built start plus `shift` (named by expanded opt$par
# name), with no optimisation.
spec348_attach <- function(obj, shift = numeric()) {
  runtime <- opal:::.opal_refit_runtime(obj)
  par <- runtime$par
  i <- match(names(shift), spec348_names(par))
  stopifnot(!anyNA(i))
  par[i] <- par[i] + shift
  value <- as.numeric(runtime$fn(par))
  opt <- list(par = par, objective = value, convergence = 0L, message = "spec")
  spec348_quiet(opal_attach_fit(obj, opt, check = FALSE))
}

# A stand-in for RTMB::sdreport() with known standard errors: se[k] = k / 100
# for the k-th fixed parameter and (100 + k) / 100 for the k-th random one,
# with the gradient at the fitted point, as sdreport() stores it.
spec348_sdreport <- function(fit) {
  par <- fit$fit$opt$par
  n <- length(par)
  out <- list(par.fixed = par, cov.fixed = diag((seq_len(n) / 100)^2, n), pdHess = TRUE,
              value = numeric(), sd = numeric(), env = new.env())
  dimnames(out$cov.fixed) <- list(names(par), names(par))
  runtime <- spec348_quiet(opal:::.opal_refit_runtime(fit))
  # A stand-in for the sdreport of a finished fit (#388): the gradient is 0
  # except at a bound, where it can point out of it. (With the gradient of the
  # configured start, opal_estimates() would say the fit had stopped short and
  # give no standard error; these tests are of names, units and order.)
  if (!length(fit$random)) {
    g <- as.vector(runtime$gr(par))
    g[!(par - fit$bounds$lower <= 1e-6 | fit$bounds$upper - par <= 1e-6)] <- 0
    out$gradient.fixed <- matrix(g, 1L)
  }
  if (length(fit$random)) {
    runtime <- opal::opal_rtmb(fit)
    r <- runtime$env$random
    random <- runtime$env$last.par.best[r]
    out$par.random <- random
    out$diag.cov.random <- ((100 + seq_along(random)) / 100)^2
  }
  structure(out, class = "sdreport")
}

# A fit written by hand onto an unbuilt object: opt$par is the configured
# start (plus `shift`) named as RTMB names it, and nothing is evaluated. For
# outputs that must not need the model (sdreport = FALSE), and for models
# too large to build in a fast test.
spec348_unevaluated <- function(obj, shift = numeric()) {
  elements <- opal:::.opal_par_elements(obj)
  elements <- elements[!is.na(elements$opt) & !elements$parameter %in% obj$random, ]
  elements <- elements[!duplicated(elements$opt), ]
  value <- unlist(lapply(unique(elements$parameter), function(name) {
    e <- elements[elements$parameter == name, ]
    map <- obj$map[[name]]
    x <- as.vector(obj$parameters[[name]])
    level <- if (is.null(map)) factor(seq_along(x)) else factor(map)
    stats::setNames(x[match(levels(level), level)], rep(name, nlevels(level)))
  }))
  i <- match(names(shift), spec348_names(value))
  stopifnot(!anyNA(i))
  value[i] <- value[i] + shift
  obj$fit <- list(opt = list(par = value, objective = 0, convergence = 0L),
                  parameters = obj$parameters, last_par_best = unname(value))
  obj$identity <- opal:::.opal_obj_identity(obj)
  obj
}

spec348_columns <- c("label", "quantity", "parameter", "version", "target", "group", "index",
                     "slot", "year", "step_in_year", "age", "unit", "estimate", "se",
                     "se_method", "effect", "shared", "at_bound", "origin", "engine_name")

# Most kinds of parameter estimated, with one age-selectivity fleet.
spec348_rich_config <- function() {
  f <- spec348_fleets
  cfg <- spec348_config()
  cfg <- spec348_quiet(form(cfg, "selectivity_age", f[2], "logistic"))
  cfg <- spec348_quiet(initial_state(cfg, method = "equilibrium",
    initial_f = stats::setNames(c(0.1, 0.12, 0.14), f), deviations = TRUE))
  estimate <- function(cfg, parameter, ...) {
    spec348_quiet(parameter_values(cfg, parameter, estimate = TRUE, ...))
  }
  for (p in c("steepness", "sigma_r", "index_creep", "growth_L1", "growth_L2", "growth_k",
              "growth_cv_1", "growth_cv_2", "initial_f", "initial_deviation")) {
    cfg <- estimate(cfg, p)
  }
  cfg <- estimate(cfg, "index_extra_sd", init = 0.1)
  estimate(cfg, "index_hyperstability", init = 0.9)
}

# The key of a row in cfg$parameters and in the output of opal_estimates().
spec348_key <- function(x) paste(x$quantity, x$parameter, x$version, x$target, x$group,
                                 x$index, sep = "|")

# Back-transform of an engine value to table units, with the slope of the
# transform (CONFIG-SPEC 5.12 and 5.12a), written out here from the spec.
spec348_natural <- function(parameter, p, dt, slot = NA, grid = NULL) {
  if (parameter == "selectivity") {
    s <- stats::sd(grid)
    if (slot %in% c("l50", "a50")) return(c(mean(grid) + p * s, s))
    if (slot %in% c("l95_minus_l50", "a95_minus_a50")) return(c(exp(p) * s, exp(p) * s))
    stop("unexpected slot ", slot)
  }
  if (parameter %in% c("recruitment_deviation", "initial_deviation", "index_creep",
                       "growth_richards_b")) return(c(p, 1))
  if (parameter == "growth_t50") return(c(p * dt, dt))
  if (parameter %in% c("initial_f", "growth_k", "growth_rmax", "growth_k_cessation")) {
    return(c(exp(p) / dt, exp(p) / dt))
  }
  c(exp(p), exp(p))
}
