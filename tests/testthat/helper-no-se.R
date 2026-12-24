# Helpers of the tests of opal_estimates()' withheld standard errors (#388).

no_se_quiet <- function(x) suppressMessages(suppressWarnings(x))

# small_opal_object()'s data with the parameters named in `free` estimated as
# well as log_B0 (log_B0 alone has a well-determined optimum).
no_se_obj <- function(free = character()) {
  data <- make_opal_fit_data()
  data$sel_fa_external <- matrix(1, data$n_fishery, data$n_age)
  data$cpue_data$value <- c(1.005, 0.995)
  parameters <- make_opal_fit_parameters(data)
  parameters$log_h <- log(0.75)
  parameters$log_B0 <- 15
  map <- make_opal_fit_map(parameters)
  for (name in free) map[[name]] <- NULL
  no_se_quiet(opal_build(opal_obj(data, parameters, map)))
}

# A fit attached at `par` (no optimisation, no check).
no_se_at <- function(x, par, check = FALSE) {
  obj <- opal_rtmb(x)
  start <- obj$par
  start[] <- par
  opt <- list(par = start, objective = as.numeric(obj$fn(start)), convergence = 0L,
              message = "test")
  no_se_quiet(opal_attach_fit(x, opt, check = check))
}

# log_B0, log_h, log_cpue_q at a point that is no minimum: the Hessian has
# negative eigenvalues and can be inverted.
no_se_indefinite <- function(check = FALSE) {
  no_se_at(no_se_obj(c("log_h", "log_cpue_q")), c(16, log(0.75), 0), check = check)
}

# log_wf_tau without weight compositions: a flat parameter, a singular Hessian.
no_se_singular <- function() {
  no_se_at(no_se_obj("log_wf_tau"), c(14.52, 0, 0))
}

# The optimum of log_B0 and log_cpue_q.
no_se_good <- function(...) {
  no_se_quiet(opal_fit(no_se_obj("log_cpue_q"), check = FALSE, newton_steps = 5L, ...))
}

no_se_sdreport <- function(fit) {
  no_se_quiet(RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par))
}

# The message of the class, and its text.
no_se_message <- function(code, class) {
  text <- NULL
  value <- withCallingHandlers(code, message = function(m) {
    if (inherits(m, class)) {
      text <<- c(text, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  })
  list(value = value, text = text)
}

# The `bounds = ` code the message prints, run on `fit`.
no_se_bounds <- function(text, fit) {
  code <- regmatches(text, regexpr("lapply\\(fit\\$bounds, .*?\\]\\)", text, perl = TRUE))
  eval(parse(text = code), list(fit = fit))
}

# The `init = ` values the message prints, in the order it names the parameters.
no_se_inits <- function(text) {
  as.numeric(regmatches(text, gregexpr("(?<=init = )[-0-9.e+]+", text, perl = TRUE))[[1L]])
}

# The optimum with log_cpue_q's upper bound below it: held, with a clear gradient.
no_se_bounded <- function() {
  x <- no_se_good()
  bounds <- x$bounds
  bounds$upper[["log_cpue_q"]] <- -0.05
  parameters <- x$fit$parameters
  parameters$log_cpue_q <- -0.1
  bounded <- no_se_quiet(opal_build(opal_update(x, parameters = parameters, bounds = bounds)))
  no_se_quiet(opal_fit(bounded, check = FALSE, newton_steps = 5L))
}

# `fit` with the bound of its estimate `i` moved onto the estimate, on the side
# its gradient points out of.
no_se_park <- function(fit, i) {
  par <- fit$fit$opt$par
  gradient <- as.vector(opal_rtmb(fit)$gr(par))
  side <- if (gradient[i] < 0) "upper" else "lower"
  bounds <- fit$bounds
  bounds[[side]][i] <- par[[i]]
  parked <- no_se_quiet(opal_update(fit, parameters = fit$fit$parameters, bounds = bounds))
  list(fit = no_se_quiet(opal_attach_fit(parked, fit$fit$opt, check = FALSE)), side = side)
}

# A fit of the configured model with the rows written by `bound` held at a bound.
no_se_fit_cfg <- function(cfg) {
  obj <- no_se_quiet(opal_build(opal_obj(no_se_quiet(opal_setup(cfg)))))
  no_se_quiet(opal_fit(obj, check = FALSE, newton_steps = 10L))
}

# Follow the printed advice for a configured model, both ways, and expect
# standard errors: `key` are the arguments of parameter_values() for the row.
no_se_follow <- function(cfg, key, block, element) {
  fit <- no_se_fit_cfg(cfg)
  z <- no_se_message(opal_estimates(fit), "opal_estimates_at_bound")
  expect_length(z$text, 1L)
  expect_true(all(is.na(z$value$se)))
  expect_identical(sum(z$value$at_bound %in% TRUE), 1L)
  expect_match(z$text, "parameter_values(..., init = <the bound>, estimate = FALSE)",
               fixed = TRUE)
  init <- no_se_inits(z$text)
  expect_length(init, 1L)
  # With a configuration.
  fixed <- do.call(parameter_values, c(list(cfg), key, list(init = init, estimate = FALSE)))
  refit <- no_se_fit_cfg(fixed)
  expect_no_message(e <- opal_estimates(refit))
  expect_true(all(is.finite(e$se)))
  expect_identical(nrow(e), nrow(z$value) - 1L)
  # The model is the one at the bound: the others keep their estimates. (Not the
  # objective: parameter_values() centres a default prior on the new value.)
  rest <- z$value[!z$value$at_bound %in% TRUE, ]
  expect_equal(e$estimate[match(rest$label, e$label)], rest$estimate,
               tolerance = 1e-4)
  # Without a configuration, by the map: the same model, built from its parts.
  bare <- no_se_quiet(opal_update(opal_obj(fit$data, fit$fit$parameters, fit$map),
                                  bounds = fit$bounds))
  bare <- no_se_quiet(opal_fit(opal_build(bare), check = FALSE, newton_steps = 10L))
  z <- no_se_message(opal_estimates(bare), "opal_estimates_at_bound")
  map <- bare$map
  level <- if (is.null(map[[block]])) seq_along(bare$parameters[[block]]) else {
    as.integer(map[[block]])
  }
  level[element] <- NA
  map[[block]] <- factor(level)
  bounds <- no_se_bounds(z$text, bare)
  mapped <- no_se_quiet(opal_update(bare, parameters = bare$fit$parameters, map = map,
                                    bounds = bounds))
  mapped <- no_se_quiet(opal_fit(opal_build(mapped), check = FALSE, newton_steps = 10L))
  expect_no_message(e <- opal_estimates(mapped))
  expect_true(all(is.finite(e$se)))

}


no_se_classes <- function(code) {
  seen <- character()
  value <- withCallingHandlers(code, message = function(m) {
    seen <<- c(seen, class(m)[1L])
    invokeRestart("muffleMessage")
  })
  list(value = value, seen = seen)
}

no_se_random <- function() {
  x <- no_se_quiet(opal_build(small_opal_object(random = TRUE)))
  no_se_quiet(opal_fit(x, check = FALSE))
}

no_se_ignored <- function(fit) {
  no_se_quiet(RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par,
                             ignore.parm.uncertainty = TRUE))
}

# `fit` of a configured model with the estimate of `engine` parked on a bound.
no_se_parked_cfg <- function(cfg, engine) {
  fit <- spec348_attach(spec348_obj(cfg))
  i <- match(engine, spec348_names(fit$fit$opt$par))
  no_se_park(fit, i)$fit
}

# The text of the at-bound message, whatever else is said.
no_se_bound_message <- function(code) no_se_message(suppressMessages(code,
  classes = "opal_estimates_hessian"), "opal_estimates_at_bound")$text
