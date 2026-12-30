# Models for the spec tests of #301 (test-spec-301-*.R): one small configuration whose numbers
# are round, and an independent model of it in plain R, written from ENGINE-SPEC sections 4 to
# 6. The model is also a bare RTMB objective. No engine function is called here.
#
# The stock, per 1000 fish: survival over a step 0.8, 0.5, 0.6 (plus group), fecundity 0, 2, 5,
# B0 = 660, steepness 0.75.
#   survivorship 1, 0.8, 0.8 * 0.5 / (1 - 0.6) = 1
#   spawning output per recruit 0.8 * 2 + 1 * 5 = 6.6, so R0 = 660 / 6.6 = 100
#   unfished numbers 100, 80, 100, together 280; weight 1, 3, 4: biomass 740.

# Every absolute difference is at most `tolerance`, and the names are the same. expect_equal() of
# testthat's third edition has only a relative tolerance.
expect_within <- function(actual, expected, tolerance, info = NULL) {
  testthat::expect_identical(length(actual), length(expected), info = info)
  testthat::expect_identical(names(actual), names(expected), info = info)
  largest <- max(abs(as.vector(actual) - as.vector(expected)))
  testthat::expect_true(largest <= tolerance, info = paste(c(info, "difference", largest),
                                                           collapse = " "))
}

s301_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# The unit of the stored catchability. Until #302 the engine divides the predictions of a series
# by their mean, under both presets; from #302 on this is FALSE for the default preset.
s301_centred <- function() TRUE

# ---- Configurations ---------------------------------------------------------------------------

# One fishery ("a", catch in numbers) and one survey ("srv") that gives the index "cpue" in
# numbers. Both select every age fully: an age logistic whose 50% point lies 20 ages below the
# first age (1 / (1 + 19^-42) is 1). Everything is fixed, there are no priors, the deviations are
# 0 with a bias adjustment of 0. `estimate` frees "B0", "catchability" or
# "recruitment_deviation" (which gets a bias adjustment of 1 with that). `rec_lambda = 0` takes
# the density of the deviations out of the objective, so that only terms of the test are left.
s301_config <- function(catch = c(40, 60, 80, 60, 20), value = c(1.3, 1.1, 0.9, 0.8, 1),
                        sd = c(0.1, 0.2, 0.2, 0.1, 0.4), index_years = seq_along(value),
                        estimate = "catchability", rec_lambda = 0, preset = "default",
                        units = "numbers", survival = c(0.8, 0.5, 0.6), index_units = units,
                        fleets = "a") {
  years <- 2000L + seq_along(catch)
  data <- opal_data(
    fleets = data.frame(fleet = c(fleets, "srv"),
                        type = c(rep("fishery", length(fleets)), "survey"),
                        units = c(rep(units, length(fleets)), NA)),
    catch = data.frame(fleet = rep(fleets, each = length(years)), year = years,
                       value = catch, units = units),
    indices = data.frame(index = "cpue", fleet = "srv", year = 2000L + index_years,
                         value = value, sd_log = sd, units = index_units))
  bio <- biology(
    natural_mortality = -log(survival), growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 3),
    growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.75, sigma_r = 0.6, n_age = 3)
  s301_quiet({
    cfg <- opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio,
                       preset = preset, first_year = min(years), last_year = max(years))
    cfg <- form(cfg, "selectivity_age", form = "logistic")
    cfg <- parameter_values(cfg, "selectivity", slot = "a50", init = -20, estimate = FALSE)
    cfg <- parameter_values(cfg, "selectivity", slot = "a95_minus_a50", init = 0.5,
                            estimate = FALSE)
    cfg <- parameter_values(cfg, "B0", init = 660, lower = 1, upper = 1e6, estimate = FALSE)
    cfg <- parameter_values(cfg, "catchability", init = 1, lower = 1e-4, upper = 1e4,
                            estimate = FALSE)
    cfg <- parameter_values(cfg, "recruitment_deviation", init = 0, estimate = FALSE)
  })
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  cfg <- weights(cfg, "recruitment", lambda = rec_lambda)
  s301_free(cfg, estimate)
}

s301_free <- function(cfg, parameters, ...) {
  for (p in parameters) cfg <- s301_quiet(parameter_values(cfg, p, estimate = TRUE, ...))
  cfg
}

# Recruitment deviations as random effects: a direct edit of the table.
s301_random <- function(cfg) {
  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- TRUE
  cfg
}

s301_lognormal <- function(cfg, parameter, median, sd, ...) {
  s301_quiet(priors(cfg, parameter, prior = "lognormal", par1 = median, par2 = sd, ...))
}

# A model without length bins: opal 0.2.0 needs them, this model has nothing at length.
s301_no_grid <- function(cfg) {
  cfg$settings <- cfg$settings[!grepl("^length_bin_|^length_edge", cfg$settings$setting), ]
  row.names(cfg$settings) <- NULL
  cfg
}

# ---- Calls to opal ----------------------------------------------------------------------------

s301_setup <- function(cfg, engine = "event_walk") s301_quiet(opal_setup(cfg, engine = engine))

s301_object <- function(cfg, ..., engine = "event_walk") {
  s301_quiet(opal_obj(s301_setup(cfg, engine), ...))
}

s301_fit <- function(x, ..., newton_steps = 5L) {
  if (inherits(x, "opal_config")) x <- s301_object(x)
  s301_quiet(opal_fit(x, newton_steps = newton_steps, ...))
}

# The start as a fit, without an optimisation.
s301_attach <- function(x, shift = 0) {
  if (inherits(x, "opal_config")) x <- s301_object(x)
  x <- s301_quiet(opal_build(x))
  r <- opal_rtmb(x, fresh = TRUE)
  par <- r$par + shift
  s301_quiet(opal_attach_fit(
    x, list(par = par, objective = as.numeric(r$fn(par)), convergence = 0L), check = FALSE))
}

s301_target <- function(x) {
  if (inherits(x, "opal_config")) x <- s301_object(x)
  x[["identity"]]$target
}

# The conditions of an expression by class: a data frame of `class` (the first one) and `text`.
s301_conditions <- function(expr) {
  seen <- list()
  keep <- function(c) {
    seen[[length(seen) + 1L]] <<- data.frame(class = class(c)[1], text = conditionMessage(c),
                                             all = paste(class(c), collapse = " "))
    if (inherits(c, "message")) invokeRestart("muffleMessage")
    if (inherits(c, "warning")) invokeRestart("muffleWarning")
  }
  tryCatch(withCallingHandlers(force(expr), message = keep, warning = keep),
           error = function(e) keep(e))
  if (!length(seen)) return(data.frame(class = character(), text = character(), all = character()))
  do.call(rbind, seen)
}

# The texts of the conditions that have the class opal_<id>. An error of setup carries the class
# of each problem (help of opal_setup()).
s301_said <- function(expr, id) {
  x <- s301_conditions(expr)
  x$text[vapply(strsplit(x$all, " "), function(k) paste0("opal_", id) %in% k, logical(1))]
}

# ---- The model by hand ------------------------------------------------------------------------

# Survivorship of a recruit, with the plus group.
s301_survivorship <- function(S) {
  n <- length(S)
  L <- cumprod(c(1, S[-n]))
  L[n] <- L[n] / (1 - S[n])
  L
}

# The factor on the harvest rates (ENGINE-SPEC section 5), without overflow.
s301_cap <- function(hmax, eps = 0.001) {
  z <- (hmax / (1 - eps * log(2)) - 1) / eps
  1 / (1 + eps * (max(z, 0) + log1p(exp(-abs(z)))))
}

# The walk for one fishery with full selection: numbers before the catch of each step (`N`), the
# vulnerable quantity of the index (`V`), spawning output at the end of each step (`SB`; the
# first is that of the start). `rdev` and `b` by spawning step. `cap = TRUE` uses the factor (in
# plain numbers only); without it the harvest rates must be far below 1.
s301_walk <- function(log_B0 = log(660), rdev = rep(0, length(catch)), b = rep(0, length(catch)),
                      catch = c(40, 60, 80, 60, 20), sigma = 0.6, h = 0.75,
                      S = c(0.8, 0.5, 0.6), f = c(0, 2, 5), w = c(1, 1, 1), cap = FALSE,
                      w_catch = w) {
  "c" <- RTMB::ADoverload("c")
  B0 <- exp(log_B0)
  L <- s301_survivorship(S)
  R0 <- B0 / sum(L * f)
  alpha <- 4 * h * R0 / (5 * h - 1)
  beta <- B0 * (1 - h) / (5 * h - 1)
  N <- R0 * L
  out <- list(N = list(), V = NULL, SB = B0, u = NULL, cap = NULL)
  for (s in seq_along(catch)) {
    out$N[[s]] <- N
    V <- sum(N * w)
    out$V <- if (s == 1) V else c(out$V, V)
    u <- catch[s] / (sum(N * w_catch) + 1e-6)
    k <- if (cap) s301_cap(u) else 1
    out$u <- if (s == 1) u else c(out$u, u)
    out$cap <- c(out$cap, k)
    Z <- N * (1 - u * k) * S
    SB <- Z[1] * f[2] + (Z[2] + Z[3]) * f[3]
    R <- alpha * SB / (beta + SB) * exp(rdev[s] - b[s] * 0.5 * sigma^2)
    N <- c(R, Z[1], Z[2] + Z[3])
    out$SB <- c(out$SB, SB)
  }
  out
}

# Log predictions of the index at q = 1.
s301_log_pred <- function(V) {
  eta <- log(V + 1e-6)
  if (s301_centred()) eta - log(mean(exp(eta))) else eta
}

s301_normal <- function(x, mean, sd) sum(0.5 * log(2 * pi) + log(sd) + 0.5 * ((x - mean) / sd)^2)

# The estimate of log q with everything else fixed: a weighted mean, with a lognormal prior as
# one more observation. `sd` and `se` are the SDs of the data and of the estimate.
s301_q_by_hand <- function(V, value, sd, median = NULL, prior_sd = NULL) {
  eta <- s301_log_pred(V)
  x <- log(value) - eta
  s <- sd
  if (!is.null(median)) {
    x <- c(x, log(median))
    s <- c(s, prior_sd)
  }
  estimate <- sum(x / s^2) / sum(1 / s^2)
  list(log_q = estimate, se = 1 / sqrt(sum(1 / s^2)), eta = eta,
       index = s301_normal(log(value), eta + estimate, sd), total = s301_normal(x, estimate, s))
}

# The whole objective as a function of a parameter list (log_B0, log_cpue_q, rdev_y), for a bare
# RTMB tape or for plain numbers. `prior`: a list by parameter of c(mean, SD) on the log scale.
s301_joint <- function(value = c(1.3, 1.1, 0.9, 0.8, 1), sd = c(0.1, 0.2, 0.2, 0.1, 0.4),
                       index_years = seq_along(value), rec_lambda = 1, prior = list(),
                       sigma = 0.6, ...) {
  function(p) {
    walk <- s301_walk(log_B0 = p$log_B0, rdev = p$rdev_y, sigma = sigma, ...)
    nll <- s301_normal(log(value), s301_log_pred(walk$V[index_years]) + p$log_cpue_q, sd)
    if (rec_lambda > 0) nll <- nll + rec_lambda * s301_normal(p$rdev_y, 0, sigma)
    for (name in names(prior)) {
      nll <- nll + s301_normal(p[[name]], prior[[name]][1], prior[[name]][2])
    }
    nll
  }
}

s301_tape <- function(joint, log_B0 = log(660), log_cpue_q = 0, rdev_y = rep(0, 5), map = list(),
                      random = NULL) {
  RTMB::MakeADFun(joint, list(log_B0 = log_B0, log_cpue_q = log_cpue_q, rdev_y = rdev_y),
                  map = map, random = random, silent = TRUE)
}

# An optimum of a bare tape to a gradient near 0: nlminb(), then Newton steps.
s301_optimum <- function(obj, steps = 5L) {
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr, control = list(rel.tol = 1e-14))
  par <- opt$par
  for (i in seq_len(steps)) {
    H <- stats::optimHess(par, obj$fn, obj$gr)
    par <- par - solve(H, as.numeric(obj$gr(par)))
  }
  list(par = par, objective = as.numeric(obj$fn(par)),
       hessian = stats::optimHess(par, obj$fn, obj$gr))
}

# Values of the fit by the engine's parameter name, in the order of the elements.
s301_par <- function(fit, name) unname(fit$fit$opt$par[names(fit$fit$opt$par) == name])

# The values of `par` in the order of another vector with the same (unique) names.
s301_named <- function(par, like) {
  stopifnot(anyDuplicated(names(par)) == 0L, setequal(names(par), names(like)))
  par[names(like)]
}
