# Helpers of the spec tests for #359 and #368. Written from the brief and the
# accepted design only.

# Runs `expr`, muffling and keeping every warning and message.
spec359_conditions <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(expr,
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      seen[[length(seen) + 1L]] <<- m
      invokeRestart("muffleMessage")
    })
  list(value = value, conditions = seen)
}

# The conditions of class opal_<id> that `expr` raises.
spec359_raised <- function(expr, id) {
  Filter(function(c) inherits(c, paste0("opal_", id)), spec359_conditions(expr)$conditions)
}

# A start of an object path fit that only has to begin.
spec359_start <- function(x) {
  opal_fit(x, n_passes = 1L, control = list(iter.max = 1L, eval.max = 2L), check = FALSE)
}

# Fixtures and checks of the penalised opakapaka fits -------------------------------

spec359_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

spec359_opaka_x <- function(data = opaka_inputs()$data, parameters = opaka_inputs()$parameters,
                    map = opaka_inputs()$map, ...) {
  spec359_quiet(opal_obj(data, parameters, map, ...))
}

spec359_polished <- function(x, ...) spec359_quiet(opal_fit(x, newton_steps = 5L, ...))

# The converged penalised opakapaka fit (its own ramp).
spec359_base_fit <- function() {
  if (is.null(.opal_test_cache$spec359_base)) {
    .opal_test_cache$spec359_base <- spec359_polished(spec359_opaka_x())
  }
  .opal_test_cache$spec359_base
}

# b = 1 everywhere: the penalised fit that #359 is about.
spec359_b_one_fit <- function() {
  if (is.null(.opal_test_cache$spec359_one)) {
    d <- opaka_inputs()$data
    d$bias_adj_y <- rep(1, d$n_year)
    d$init_bias_adj_a <- rep(1, d$n_age)
    .opal_test_cache$spec359_one <- spec359_polished(spec359_opaka_x(d))
  }
  .opal_test_cache$spec359_one
}

spec359_adjusted <- function(form) {
  key <- paste0("spec359_adjusted_", form)
  if (is.null(.opal_test_cache[[key]])) {
    .opal_test_cache[[key]] <- spec359_quiet(opal_bias_adjust(spec359_b_one_fit(), form = form, max_refits = 1, newton_steps = 5L))
  }
  .opal_test_cache[[key]]
}

spec359_B0_of <- function(x) opal_rtmb(x, fresh = TRUE)$report(x$fit$opt$par)$B0

# b = 1 - SE^2 / sigma_r^2 computed here from the inverse Hessian. `drop` are
# positions of the active parameters left out of the Hessian (at a bound).
spec359_independent <- function(fit, drop = integer()) {
  obj <- opal_rtmb(fit, fresh = TRUE)
  par <- fit$fit$opt$par
  H <- obj$he(par)
  keep <- setdiff(seq_along(par), drop)
  se <- rep(NA_real_, length(par))
  se[keep] <- sqrt(diag(solve(H[keep, keep])))
  sigma_r <- obj$report(par)$sigma_r
  b <- pmin(pmax(1 - se^2 / sigma_r^2, 0), 1)
  list(se_y = se[names(par) == "rdev_y"], b_y = b[names(par) == "rdev_y"],
       se_a = se[names(par) == "init_rdev_a"], b_a = b[names(par) == "init_rdev_a"],
       sigma_r = sigma_r, H = H)
}

# opakapaka with the upper bound of one active parameter set below the optimum
# of spec359_base_fit(); `start` edits the parameters so the start is inside it.
spec359_bounded_fit <- function(position, upper, start) {
  p <- start(opaka_inputs()$parameters)
  bounds <- get_bounds(opal_rtmb(spec359_quiet(opal_build(spec359_opaka_x()))), opaka_inputs()$parameters)
  bounds$upper[position] <- upper
  spec359_polished(spec359_opaka_x(parameters = p, bounds = bounds))
}

# spec359_base_fit()'s largest recruitment and initial deviation, each held below it.
spec359_deviation_bound_fit <- function() {
  if (is.null(.opal_test_cache$spec359_dev_bound)) {
    par <- spec359_base_fit()$fit$opt$par
    rec <- which(names(par) == "rdev_y")
    init <- which(names(par) == "init_rdev_a")
    j <- unname(which.max(par[rec]))
    k <- unname(which.max(par[init]))
    fit <- spec359_bounded_fit(c(rec[j], init[k]), c(par[rec][[j]], par[init][[k]]) / 2, function(p) {
      p$rdev_y[j] <- 0
      p$init_rdev_a[k] <- 0
      p
    })
    .opal_test_cache$spec359_dev_bound <- list(fit = fit, j = j, k = k,
                                               positions = c(rec[j], init[k]))
  }
  .opal_test_cache$spec359_dev_bound
}

spec359_both_refuse <- function(x, class) {
  expect_error(spec359_quiet(methot_taylor_ramp(x)), class = class)
  expect_error(spec359_quiet(opal_bias_adjust(x, max_refits = 1)), class = class)
}
