# Fixtures and condition helpers of the #379 specification tests.

spec379_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# The value of `expr` and every message or warning of class opal_<id> it raised.
spec379_capture <- function(expr, id) {
  found <- list()
  restore <- character()
  class <- paste0("opal_", id)
  value <- withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      if (inherits(m, class)) {
        found[[length(found) + 1L]] <<- conditionMessage(m)
        restore <<- c(restore, m$restore)
      }
      invokeRestart("muffleMessage")
    })
  list(value = value, n = length(found), restore = restore,
       text = paste(gsub("[[:space:]]+", " ", unlist(found)), collapse = " || "))
}

# The calls printed in a message ("cfg <- f(...)", or "opal_obj(...)" with
# `start`), each cut at its closing parenthesis.
spec379_calls <- function(text, start = "cfg <- ") {
  at <- gregexpr(start, text, fixed = TRUE)[[1]]
  if (at[1] < 0L) return(character())
  vapply(at, function(from) {
    chars <- strsplit(substring(text, from), "")[[1]]
    depth <- 0L
    quoted <- FALSE
    for (k in seq_along(chars)) {
      ch <- chars[k]
      if (ch == "\"") quoted <- !quoted
      if (quoted) next
      if (ch == "(") depth <- depth + 1L
      if (ch == ")") {
        depth <- depth - 1L
        if (depth == 0L) return(paste(chars[seq_len(k)], collapse = ""))
      }
    }
    NA_character_
  }, character(1))
}

# Run the printed calls, as printed, on `cfg`.
spec379_run <- function(calls, cfg) {
  env <- new.env(parent = globalenv())
  env$cfg <- cfg
  for (call in calls) spec379_quiet(eval(parse(text = call), envir = env))
  env$cfg
}

spec379_data <- function(indices = TRUE, compositions = TRUE) {
  fleets <- data.frame(fleet = c("ll", "ps", "survey"),
                       type = c("fishery", "fishery", "survey"), units = c("t", "t", NA))
  catch <- rbind(
    data.frame(fleet = "ll", year = 2001:2006, month = NA,
               value = c(120, 135, 110, 100, 115, 125), units = "t"),
    data.frame(fleet = "ps", year = 2001:2006, month = 5,
               value = c(50, 60, 55, 45, 60, 52), units = "t"))
  args <- list(fleets = fleets, catch = catch)
  if (indices) {
    args$indices <- data.frame(index = "cpue", fleet = "survey", year = 2001:2006,
                               month = 5, value = c(1.2, 1, 0.9, 0.95, 0.85, 0.9),
                               sd_log = 0.2)
  }
  if (compositions) {
    args$compositions <- data.frame(
      fleet = rep(c("ll", "ps", "survey"), each = 9), type = "length", year = 2003,
      bin_lower = rep(seq(20, 100, 10), 3), bin_upper = rep(seq(30, 110, 10), 3),
      count = rep(c(2, 5, 9, 14, 12, 8, 5, 3, 1), 3))
  }
  spec379_quiet(do.call(opal_data, args))
}

# A small default-preset model (6 years, 24 ages, sigma_R 0.6) with B0 large
# enough that the catches never exceed the vulnerable biomass.
spec379_config <- function(..., preset = "default", sigma_r = NULL) {
  data <- spec379_data(...)
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  cfg <- spec379_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate",
                                   biology = bio, preset = preset))
  cfg <- spec379_quiet(parameter_values(cfg, "B0", init = 20000, upper = 1e6))
  if (!is.null(sigma_r)) cfg <- spec379_quiet(parameter_values(cfg, "sigma_r", init = sigma_r))
  cfg
}

spec379_rows <- function(cfg, parameter) {
  p <- cfg$parameters
  p[p$parameter == parameter, , drop = FALSE]
}

# The bias adjustment of the deviations of `quantity`, by index.
spec379_b <- function(cfg, quantity = c("recruitment", "initial")) {
  r <- spec379_rows(cfg, paste0(match.arg(quantity), "_bias_adjustment"))
  r$init[order(r$index)]
}

spec379_build <- function(cfg) {
  spec379_quiet(opal_build(opal_obj(opal_setup(cfg))))
}

# Objective and gradient of a built object at its start.
spec379_eval <- function(x) {
  object <- spec379_quiet(opal_rtmb(x))
  list(value = as.numeric(object$fn(object$par)), gradient = as.numeric(object$gr(object$par)))
}
