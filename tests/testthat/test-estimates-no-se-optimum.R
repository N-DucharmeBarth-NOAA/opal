# opal_estimates() gives no standard error for a fit short of its optimum or
# outside its bounds (#388), and the second review's findings.

# log_B0 and log_cpue_q, the optimum moved `z` standard errors along log_cpue_q.
no_se_short <- function(z) {
  fit <- no_se_good()
  se <- opal_estimates(fit)$se
  par <- unname(fit$fit$opt$par)
  no_se_at(no_se_obj("log_cpue_q"), c(par[1L], par[2L] + z * se[2L]))
}

# The distance as documented, from scratch.
no_se_true_distance <- function(fit) {
  obj <- opal_rtmb(fit)
  par <- fit$fit$opt$par
  H <- as.matrix(opal:::.opal_fit_hessian(obj, par))
  max(abs(solve(H, as.vector(obj$gr(par)))) / sqrt(diag(solve(H))))
}

test_that("a fit short of its optimum has no standard errors", {
  limit <- opal:::.opal_estimates_max_distance
  short <- no_se_short(5 * limit)
  d <- no_se_true_distance(short)
  expect_gt(d, limit)
  for (given in list(NULL, no_se_sdreport(short))) {
    z <- no_se_classes(opal_estimates(short, sdreport = given))
    expect_identical(z$seen, "opal_estimates_not_optimum")
    expect_true(all(is.na(z$value$se)) && all(is.na(z$value$se_method)))
  }
  text <- no_se_message(opal_estimates(short), "opal_estimates_not_optimum")$text
  expect_match(text, sprintf("about %s standard errors short", format(signif(d, 2))),
               fixed = TRUE)
  expect_match(text, "(largest: log_cpue_q)", fixed = TRUE)
  expect_match(text, "All 2 standard errors are NA.", fixed = TRUE)
  # The advice works as printed.
  again <- no_se_quiet(opal_fit(short, newton_steps = 5, check = FALSE))
  expect_no_message(e <- opal_estimates(again))
  expect_true(all(is.finite(e$se)))
})

test_that("a fit close to its optimum keeps them", {
  limit <- opal:::.opal_estimates_max_distance
  close <- no_se_short(0.5 * limit)
  expect_lt(no_se_true_distance(close), limit)
  expect_no_message(e <- opal_estimates(close))
  expect_true(all(is.finite(e$se)))
  expect_no_message(opal_estimates(close, sdreport = no_se_sdreport(close)))
  expect_no_message(opal_estimates(no_se_short(5 * limit), sdreport = FALSE))
})

test_that("the stand-in sdreport with the true gradient of a start loses them", {
  fit <- spec348_attach(spec348_obj(spec348_config()))
  report <- spec348_sdreport(fit)
  report$gradient.fixed <- matrix(as.vector(opal_rtmb(fit)$gr(fit$fit$opt$par)), 1L)
  z <- no_se_classes(opal_estimates(fit, sdreport = report))
  expect_identical(z$seen, "opal_estimates_not_optimum")
  expect_true(all(is.na(z$value$se)))
})

test_that("a held parameter is left out of the distance", {
  fit <- no_se_bounded()
  expect_identical(no_se_classes(opal_estimates(fit))$seen, "opal_estimates_at_bound")
  expect_identical(no_se_classes(opal_estimates(fit, sdreport = no_se_sdreport(fit)))$seen,
                   "opal_estimates_at_bound")
})

test_that("random effects: the marginal distance", {
  fit <- no_se_random()
  x <- no_se_quiet(opal_build(small_opal_object(random = TRUE)))
  bounds <- x$bounds
  bounds$lower[1L] <- 5
  x <- no_se_quiet(opal_build(opal_update(x, bounds = bounds)))
  away <- fit$fit$opt
  away$par[] <- away$par - 2
  away$objective <- as.numeric(opal_rtmb(x)$fn(away$par))
  moved <- no_se_quiet(opal_attach_fit(x, away, check = FALSE))
  for (given in list(NULL, no_se_sdreport(moved))) {
    z <- no_se_classes(opal_estimates(moved, sdreport = given))
    expect_identical(z$seen, "opal_estimates_not_optimum")
    expect_true(all(is.na(z$value$se)))
  }
})

# 5e-9 outside a bound its gradient points away from: not held.
no_se_outside <- function() {
  x <- no_se_good()
  bounds <- x$bounds
  par <- x$fit$opt$par
  g <- as.vector(opal_rtmb(x)$gr(par))
  side <- if (g[[2L]] < 0) "lower" else "upper"
  bounds[[side]][2L] <- par[[2L]] + if (side == "lower") 5e-9 else -5e-9
  inside <- x$fit$parameters
  inside$log_cpue_q <- par[[2L]] + if (side == "lower") 0.1 else -0.1
  out <- no_se_quiet(opal_update(x, parameters = inside, bounds = bounds))
  out <- no_se_quiet(opal_attach_fit(out, x$fit$opt, check = FALSE))
  out
}

test_that("a parameter outside its bounds", {
  out <- no_se_outside()
  z <- no_se_classes(opal_estimates(out))
  expect_identical(z$seen, "opal_estimates_not_optimum")
  expect_true(all(is.na(z$value$se)))
  expect_match(no_se_message(opal_estimates(out), "opal_estimates_not_optimum")$text,
               "outside the bounds: log_cpue_q", fixed = TRUE)
})

test_that("no fixed effect left after fixing: no refit is advised", {
  fit <- no_se_park(no_se_random(), 1L)$fit
  text <- no_se_message(opal_estimates(fit), "opal_estimates_at_bound")$text
  expect_match(text, "opal_fit() cannot refit a model without a fixed effect", fixed = TRUE)
  expect_no_match(text, "and refit:", fixed = TRUE)
})

test_that("the verb's advice says to repeat changes made with opal_update()", {
  fit <- no_se_parked_cfg(spec348_config(), "log_B0")
  text <- no_se_bound_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
  expect_match(text, "repeat the changes you made with opal_update()", fixed = TRUE)
})

test_that("a deviation is named by its year and step, an age's by its index", {
  cfg <- spec348_rich_config()
  obj <- spec348_obj(cfg)
  for (parameter in c("recruitment_deviation", "initial_deviation")) {
    fit <- spec348_attach(obj)
    rows <- opal_estimates(fit, sdreport = FALSE)
    name <- rows$engine_name[rows$parameter == parameter][2L]
    fit <- no_se_park(fit, match(name, spec348_names(fit$fit$opt$par)))$fit
    text <- no_se_bound_message(opal_estimates(fit, sdreport = spec348_sdreport(fit)))
    keys <- regmatches(text, regexpr("(years = [0-9]+, step_in_year = [0-9]+|index = [0-9]+)",
                                     text))
    expect_length(keys, 1L)
    args <- eval(parse(text = paste0("list(", keys, ")")))
    fixed <- do.call(parameter_values, c(list(cfg, parameter), args,
                                         list(init = no_se_inits(text), estimate = FALSE)))
    e <- opal_estimates(spec348_attach(spec348_obj(fixed)), sdreport = FALSE)
    expect_identical(sum(e$parameter == parameter), sum(rows$parameter == parameter) - 1L,
                     info = parameter)
    expect_false(rows$label[rows$engine_name == name] %in% e$label, info = parameter)
  }
})

test_that("ignore.parm.uncertainty = TRUE with random effects is said", {
  fit <- no_se_random()
  text <- no_se_message(opal_estimates(fit, sdreport = no_se_ignored(fit)),
                        "opal_estimates_conditional_se")$text
  expect_length(text, 1L)
  expect_match(text, "leaves out the uncertainty of the fixed effects", fixed = TRUE)
  expect_match(text, "those of the random effects do not include it", fixed = TRUE)
})

test_that("a Hessian that cannot be computed: named, and a bound still reported", {
  fit <- no_se_bounded()
  local_mocked_bindings(.opal_fit_hessian = function(obj, par) stop("no second derivatives"),
                        .package = "opal")
  z <- no_se_classes(opal_estimates(fit))
  expect_identical(z$seen, c("opal_estimates_at_bound", "opal_estimates_no_se"))
  expect_true(z$value$at_bound[z$value$engine_name == "log_cpue_q"])
  text <- no_se_message(suppressMessages(opal_estimates(fit),
    classes = "opal_estimates_at_bound"), "opal_estimates_no_se")$text
  expect_match(text, "the Hessian could not be computed (no second derivatives)", fixed = TRUE)
})

test_that("an errored check is not answered by 'run opal_check()'", {
  fit <- no_se_good()
  errored <- local({
    local_mocked_bindings(.opal_fit_hessian = function(obj, par) stop("boom"), .package = "opal")
    suppressWarnings(opal_check(fit))
  })
  text <- no_se_message(opal_estimates(errored), "opal_estimates_no_se")$text
  expect_no_match(text, "Check the fit with opal_check()", fixed = TRUE)
})

test_that("summary() names each stored reason", {
  fit <- suppressWarnings(opal_check(no_se_good()))
  reasons <- function(metrics) {
    x <- fit
    x$validation$fit$passes <- FALSE
    for (name in names(metrics)) x$validation$fit$metrics[[name]] <- metrics[[name]]
    local_mocked_bindings(.opal_validation_current = function(...) TRUE, .package = "opal")
    opal:::.opal_check_failed_on(x)
  }
  expect_identical(reasons(list(inside_bounds = FALSE)), "parameters outside their bounds")
  expect_identical(reasons(list(valid_population = FALSE)), "population not valid")
  expect_identical(reasons(list(biology = list(passes = FALSE))), "biology or catch checks")
})

test_that("the bound is printed, not the estimate within its tolerance", {
  fit <- no_se_bounded()
  bounds <- fit$bounds
  value <- fit$fit$opt$par[["log_cpue_q"]]
  bounds$upper[["log_cpue_q"]] <- value + 5e-9
  near <- no_se_quiet(opal_update(fit, parameters = fit$fit$parameters, bounds = bounds))
  near <- no_se_quiet(opal_attach_fit(near, fit$fit$opt, check = FALSE))
  local_mocked_bindings(.opal_bound_tolerance = function(...) 1e-6, .package = "opal")
  text <- no_se_message(opal_estimates(near), "opal_estimates_at_bound")$text
  expect_match(text, paste("engine value", format(value + 5e-9, digits = 10)), fixed = TRUE)
})

test_that("the advice works for a fit that ran out of iterations", {
  i <- opaka_quickstart_inputs()
  x <- no_se_quiet(opal_build(opal_obj(i$data, i$parameters, map = i$map)))
  fit <- no_se_quiet(opal_fit(x, check = FALSE, control = list(iter.max = 20, eval.max = 40)))
  text <- no_se_message(opal_estimates(fit), "opal_estimates_not_optimum")$text
  call <- regmatches(text, regexpr("opal_fit\\(fit, .*\\)\\)(?=, and)", text, perl = TRUE))
  expect_length(call, 1L)
  again <- no_se_quiet(eval(parse(text = call)))
  expect_no_message(e <- opal_estimates(again))
  expect_true(all(is.finite(e$se)))
  expect_true(again$validation$fit$passes)
})

test_that("the limit is .opal_estimates_max_distance", {
  limit <- opal:::.opal_estimates_max_distance
  expect_no_message(opal_estimates(no_se_short(0.9 * limit)))
  expect_identical(no_se_classes(opal_estimates(no_se_short(1.1 * limit)))$seen,
                   "opal_estimates_not_optimum")
})

# What opal_estimates() signals, messages and warnings, with their texts.
no_se_signals <- function(code) {
  seen <- character()
  text <- character()
  keep <- function(c, restart) {
    seen <<- c(seen, class(c)[1L])
    text <<- c(text, conditionMessage(c))
    invokeRestart(restart)
  }
  value <- withCallingHandlers(code, message = function(c) keep(c, "muffleMessage"),
                               warning = function(c) keep(c, "muffleWarning"))
  list(value = value, seen = seen, text = paste(text, collapse = " "))
}

test_that("max_distance must be one non-negative number", {
  fit <- no_se_good()
  for (bad in list(-1, NA, NA_real_, NaN, c(0.1, 0.2), numeric(), "1", NULL, TRUE)) {
    expect_error(opal_estimates(fit, max_distance = bad), class = "opal_estimates_argument",
                 info = deparse(bad))
  }
  for (good in list(0.01, 1L, Inf)) {
    expect_no_error(no_se_quiet(opal_estimates(fit, max_distance = good)))
  }
  # The user's number (#388), and the help shows it.
  expect_identical(formals(opal_estimates)$max_distance, 0.01)
  expect_identical(opal:::.opal_estimates_max_distance, 0.01)
  expect_identical(names(formals(opal_estimates)),
                   c("fit", "cfg", "sdreport", "max_distance", "fixed", "deviations",
                     "random"))
})

test_that("a larger max_distance shows them, with a warning every time", {
  limit <- opal:::.opal_estimates_max_distance
  short <- no_se_short(5 * limit)
  for (given in list(NULL, no_se_sdreport(short))) {
    for (max_distance in c(10 * limit, Inf)) {
      for (again in 1:2) {
        z <- no_se_signals(opal_estimates(short, sdreport = given, max_distance = max_distance))
        expect_identical(z$seen, "opal_estimates_distance_override")
        expect_true(all(is.finite(z$value$se)))
      }
    }
  }
  expect_warning(opal_estimates(short, max_distance = Inf),
                 class = "opal_estimates_distance_override")
  d <- format(signif(no_se_true_distance(short), 2))
  expect_match(z$text, paste0(
    "standard errors are shown although the fit stopped about ", d,
    " standard errors short of its optimum (largest: log_cpue_q); opal withholds them above ",
    format(limit), ", because they can be wrong by a factor of several."), fixed = TRUE)
  below <- no_se_signals(opal_estimates(short, max_distance = 2 * limit))
  expect_identical(below$seen, "opal_estimates_not_optimum")
  expect_true(all(is.na(below$value$se)))
})

test_that("the message's max_distance works as printed", {
  short <- no_se_short(5 * opal:::.opal_estimates_max_distance)
  text <- no_se_signals(opal_estimates(short))$text
  expect_match(text, "Or, to see them anyway, use opal_estimates(..., max_distance = ",
               fixed = TRUE)
  value <- as.numeric(sub(".*max_distance = ([0-9.e+-]+|Inf)\\).*", "\\1", text))
  z <- no_se_signals(opal_estimates(short, max_distance = value))
  expect_identical(z$seen, "opal_estimates_distance_override")
  expect_true(all(is.finite(z$value$se)))
  expect_lt(value, 1.2 * no_se_true_distance(short))
})

test_that("a smaller max_distance is stricter, and nothing is warned within the limit", {
  limit <- opal:::.opal_estimates_max_distance
  close <- no_se_short(0.5 * limit)
  z <- no_se_signals(opal_estimates(close, max_distance = 0.1 * limit))
  expect_identical(z$seen, "opal_estimates_not_optimum")
  expect_true(all(is.na(z$value$se)))
  for (max_distance in c(limit, Inf)) {
    expect_no_warning(expect_no_message(opal_estimates(close, max_distance = max_distance)))
  }
})

test_that("max_distance is for the distance only", {
  cases <- list(opal_estimates_at_bound = no_se_bounded(),
                opal_estimates_hessian = no_se_indefinite(),
                opal_estimates_hessian = no_se_singular(),
                opal_estimates_not_optimum = no_se_outside())
  for (i in seq_along(cases)) {
    z <- no_se_signals(opal_estimates(cases[[i]], max_distance = Inf))
    expect_identical(z$seen, names(cases)[i], info = i)
    expect_true(all(is.na(z$value$se)), info = i)
    expect_no_match(no_se_signals(opal_estimates(cases[[i]]))$text, "max_distance",
                    fixed = TRUE)
  }
})

test_that("a passed opal_check() is answered", {
  sentence <- paste("opal_check() passed because the slope is small, but a poorly informed",
                    "parameter can still be some way from its optimum.")
  short <- no_se_short(5 * opal:::.opal_estimates_max_distance)
  passed <- suppressWarnings(opal_check(short, "fit", gradient_tolerance = 100))
  failed <- suppressWarnings(opal_check(short, "fit", gradient_tolerance = 1e-12))
  expect_true(passed$validation$fit$passes)
  expect_false(failed$validation$fit$passes)
  expect_match(no_se_signals(opal_estimates(passed))$text, sentence, fixed = TRUE)
  for (fit in list(short, failed)) {
    expect_no_match(no_se_signals(opal_estimates(fit))$text, "passed because", fixed = TRUE)
  }
  expect_identical(no_se_signals(opal_estimates(passed, max_distance = Inf))$seen,
                   "opal_estimates_distance_override")
})

test_that("random effects: max_distance", {
  x <- no_se_quiet(opal_build(small_opal_object(random = TRUE)))
  bounds <- x$bounds
  bounds$lower[1L] <- 5
  x <- no_se_quiet(opal_build(opal_update(x, bounds = bounds)))
  away <- no_se_random()$fit$opt
  away$par[] <- away$par - 2
  away$objective <- as.numeric(opal_rtmb(x)$fn(away$par))
  moved <- no_se_quiet(opal_attach_fit(x, away, check = FALSE))
  z <- no_se_signals(opal_estimates(moved, max_distance = Inf))
  expect_identical(z$seen, "opal_estimates_distance_override")
  expect_true(all(is.finite(z$value$se[z$value$effect == "random"])))
})

test_that("held and short: max_distance is not offered and nothing is warned", {
  held <- no_se_bounded()
  par <- held$fit$opt$par
  par[1L] <- par[1L] - 2
  fit <- no_se_at(held, unname(par))
  z <- no_se_signals(opal_estimates(fit))
  expect_identical(z$seen, c("opal_estimates_at_bound", "opal_estimates_not_optimum"))
  expect_no_match(z$text, "max_distance", fixed = TRUE)
  z <- no_se_signals(opal_estimates(fit, max_distance = Inf))
  expect_identical(z$seen, "opal_estimates_at_bound")
  expect_true(all(is.na(z$value$se)))
})

test_that("the printed max_distance does not depend on R's print options", {
  short <- no_se_short(5.4321 * opal:::.opal_estimates_max_distance)
  for (new in list(list(OutDec = ","), list(digits = 1L))) {
    local({
      old <- options(new)
      on.exit(options(old))
      text <- no_se_signals(opal_estimates(short))$text
      code <- regmatches(text, regexpr("max_distance = [^)]*", text))
      value <- eval(parse(text = sub("max_distance = ", "", code)))
      z <- no_se_signals(opal_estimates(short, max_distance = value))
      expect_identical(z$seen, "opal_estimates_distance_override", info = names(new))
    })
  }
})
