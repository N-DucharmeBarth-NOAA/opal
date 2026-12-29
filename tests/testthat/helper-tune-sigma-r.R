# A small penalised fit for opal_tune_sigma_r() (#377): 30 steps, 5 ages and one
# index per step of the youngest age, simulated with sigma_r 0.5 (seed fixed).
# `cv` is the error of the index: a large one leaves the deviations uninformed.

tune_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

tune_data <- function(sd = 0.5, cv = 0.05, n = 30L, seed = 1L) {
  x <- small_opal_object(FALSE)
  d <- x$data
  d$n_year <- d$last_yr <- n
  d$catch_obs_ysf <- array(rep(c(0, 150), each = n), c(n, 1L, 2L))
  d$sel_fa_external[1L, ] <- c(1, 0, 0, 0, 0)
  d$cpue_data <- data.frame(ts = seq_len(n), fishery = 1L, value = 1, se = cv, units = 1L)
  d$bias_adj_y <- rep(1, n)
  d$init_bias_adj_a <- rep(1, d$n_age)
  p <- x$parameters
  p$log_B0 <- 17
  p$log_cpue_tau <- log(1e-3)
  p$log_cpue_omega <- 0
  # The index says little about the size of the stock.
  d$priors <- list(list(type = "normal", par1 = 17, par2 = 0.2, index = match("log_B0", names(p))))
  set.seed(seed)
  p$rdev_y <- stats::rnorm(n, 0, sd)
  p$init_rdev_a <- stats::rnorm(d$n_age, 0, sd)
  map <- x$map
  map$rdev_y <- map$init_rdev_a <- NULL
  report <- opal_rtmb(tune_quiet(opal_build(opal_obj(d, p, map))))$report()
  truth <- p$rdev_y
  d$cpue_data$value <- report$cpue_pred * exp(stats::rnorm(n, 0, cv))
  p$rdev_y[] <- 0
  p$init_rdev_a[] <- 0
  list(data = d, parameters = p, map = map, truth = truth)
}

tune_fit <- function(inputs = tune_data(), ...) {
  tune_quiet(opal_fit(opal_obj(inputs$data, inputs$parameters, inputs$map, ...),
                      newton_steps = 5L, check = FALSE))
}

# The usual fit (sigma_r fixed at 0.6, the truth is 0.5) and its two results.
tune_base <- function() {
  if (is.null(.opal_test_cache$tune_base)) .opal_test_cache$tune_base <- tune_fit()
  .opal_test_cache$tune_base
}

tune_result <- function(method) {
  key <- paste0("tune_", method)
  if (is.null(.opal_test_cache[[key]])) {
    .opal_test_cache[[key]] <- tune_quiet(opal_tune_sigma_r(tune_base(), method, check = FALSE))
  }
  .opal_test_cache[[key]]
}

tuning <- function(x) x$fit$diagnostics$sigma_r_tuning

# The tape of the model of `x` with log(sigma_r) free, made here from its parts.
tune_free_tape <- function(x) {
  map <- x$map
  map$log_sigma_r <- NULL
  opal_rtmb(tune_quiet(opal_build(opal_obj(x$data, x$fit$parameters, map))))
}

# Stock Synthesis's objective by hand, on a tape of its own with log(sigma_r) free:
# everything but opal's penalty on the deviations, plus sum(b) log(sigma_r) +
# sum(dev^2) / (2 sigma_r^2) over the deviations `count` (SS_objfunc.tpl 759-763).
tune_ss3_objective <- function(x, count = NULL) {
  b <- c(x$data$bias_adj_y, x$data$init_bias_adj_a)
  if (is.null(count)) count <- seq_along(b)
  weight <- sum(b[count])
  counts <- as.numeric(seq_along(b) %in% count)
  model <- cmb(opal_model, x$data)
  objective <- function(p) {
    "c" <- RTMB::ADoverload("c")
    dev <- c(p$rdev_y, p$init_rdev_a)
    sigma_r <- exp(p$log_sigma_r)
    own <- sum(dev^2) / (2 * sigma_r^2) + length(b) * (p$log_sigma_r + log(2 * pi) / 2)
    model(p) - own + weight * p$log_sigma_r + sum(counts * dev^2) / (2 * sigma_r^2)
  }
  map <- x$map
  map$log_sigma_r <- NULL
  RTMB::MakeADFun(objective, x$fit$parameters, map = map, silent = TRUE)
}

# The error of a search without an estimate.
tune_error <- function(...) {
  tryCatch(tune_quiet(opal_tune_sigma_r(...)), opal_tune_sigma_r_no_estimate = identity)
}

# The messages and warnings of `expr` by their first class; `expr` is evaluated in
# the caller's frame, so an assignment in it stays.
tune_messages <- function(expr) {
  said <- character()
  keep <- function(restart) function(c) {
    said[[class(c)[1]]] <<- conditionMessage(c)
    invokeRestart(restart)
  }
  withCallingHandlers(expr, message = keep("muffleMessage"), warning = keep("muffleWarning"))
  said
}

# How often `expr` says that sigma_r is estimated.
tune_count <- function(expr) {
  n <- 0L
  withCallingHandlers(suppressWarnings(expr), message = function(m) {
    if (inherits(m, "opal_fit_sigma_r_estimated")) n <<- n + 1L
    invokeRestart("muffleMessage")
  })
  n
}
