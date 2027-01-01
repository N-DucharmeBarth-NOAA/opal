# The map of the recruitment and initial-age deviations on the new engine (#361):
# dev/ENGINE-SPEC.md R33, R34 and R36; R/engine-deviations.R.

deviation_inputs <- function(...) engine_quiet(.opal_engine_inputs(deviation_config(...)))

test_that("a deviation per year is one column for its four steps (R33, the example)", {
  e <- deviation_inputs(years = TRUE)
  expect_identical(length(e$parameters$rdev_est), 5L)
  m <- e$deviation_map$entries
  expect_identical(m$row, 1:20)
  expect_identical(m$column, rep(1:5, each = 4))
  expect_identical(m$weight, rep(1, 20))
  terms <- e$deviation_terms[e$deviation_terms$parameter == "rdev_est", ]
  expect_identical(terms$position, 1:5)
  expect_equal(terms$count, rep(1, 5))
  # By a hand-built indicator: the walk with one deviation per step and equal values in a year.
  z <- c(0.3, -0.2, 0.5, 0.1, -0.4)
  by_step <- deviation_inputs()
  a <- .opal_engine(replace(e$parameters, "rdev_est", list(z)), e)
  b <- .opal_engine(replace(by_step$parameters, "rdev_est", list(rep(z, each = 4))), by_step)
  expect_equal(a$recruits, b$recruits, tolerance = 1e-14)
  expect_equal(deviation_terms(e, rdev_est = z)[["recruitment"]], deviation_density(z, 0.6),
               tolerance = 1e-12)
})

test_that("the bias adjustment rows of a year go to its four steps", {
  e <- deviation_inputs(years = TRUE, edit = function(cfg) {
    parameter_values(cfg, "recruitment_bias_adjustment", init = 1:5 / 10)
  })
  expect_equal(e$settlement$bias_adjustment, rep(1:5 / 10, each = 4))
})

test_that("the index of a deviation is the number of the model year, or the step", {
  cfg <- deviation_config(years = TRUE)
  expect_identical(.opal_deviation_index(cfg, c(1L, 4L, 5L, 20L)), c(1L, 1L, 2L, 5L))
  expect_identical(.opal_deviation_index(deviation_config(), c(1L, 4L)), c(1L, 4L))
})

test_that("\"per_event\" with one settlement is one per step", {
  cfg <- deviation_config(function(cfg) recruitment(cfg, deviations = "per_event"))
  e <- engine_quiet(.opal_engine_inputs(cfg))
  expect_identical(e[c("deviation_map", "deviation_terms")],
                   deviation_inputs()[c("deviation_map", "deviation_terms")])
  expect_no_error(engine_quiet(opal_setup(cfg, engine = "event_walk")))
})

# Steps 18 to 20 share an estimate, step 2 is fixed at 0.7, step 3 at 0.
tied_end <- function(cfg) {
  cfg <- parameter_values(cfg, "recruitment_deviation", index = 2, init = 0.7, estimate = FALSE)
  cfg <- parameter_values(cfg, "recruitment_deviation", index = 3, init = 0, estimate = FALSE)
  deviation_share(cfg, 18:20)
}

test_that("fixed and shared deviations: the walk reads their values, the density counts once", {
  z <- c(0.1, 0.7, 0, seq(-0.4, 0.5, length.out = 14), rep(0.25, 3))
  e <- deviation_inputs(edit = tied_end)
  expect_identical(e$deviation_map$entries$column, c(1:17, 18L, 18L, 18L))
  expect_identical(e$deviation_terms$position[e$deviation_terms$parameter == "rdev_est"],
                   c(1L, 4:18))
  expect_equal(deviation_terms(e, rdev_est = z)[["recruitment"]],
               deviation_density(z[c(1, 4:18)], 0.6), tolerance = 1e-12)
  free <- deviation_inputs()
  walk <- function(e) {
    e$settlement$bias_adjustment <- 1
    .opal_engine(replace(e$parameters, "rdev_est", list(z)), e)$recruits
  }
  expect_identical(walk(e), walk(free))
  # The legacy preset counts every step (R36).
  e <- deviation_inputs(edit = tied_end, preset = "legacy")
  at <- e$deviation_terms[e$deviation_terms$parameter == "rdev_est", ]
  expect_equal(at$count[at$position == 18], 3)
  expect_equal(deviation_terms(e, rdev_est = z)[["recruitment"]], deviation_density(z, 0.6),
               tolerance = 1e-12)
})

test_that("initial-age deviations: fixed ones leave the density, shared ones count once", {
  ages <- function(cfg) {
    cfg <- initial_state(cfg, deviations = TRUE)
    cfg <- parameter_values(cfg, "initial_deviation", estimate = TRUE)
    cfg <- parameter_values(cfg, "initial_deviation", index = 1, init = -0.3, estimate = FALSE)
    deviation_share(cfg, 6:8, parameter = "initial_deviation")
  }
  z <- c(-0.3, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5, 0.5)
  e <- deviation_inputs(edit = ages)
  expect_identical(e$initial_ages$deviation, c(1:6, 6L, 6L))
  expect_equal(deviation_terms(e, init_rdev_a = z)[["initial_recruitment"]],
               deviation_density(z[2:6], 0.6), tolerance = 1e-12)
  e <- deviation_inputs(edit = ages, preset = "legacy")
  expect_equal(deviation_terms(e, init_rdev_a = z)[["initial_recruitment"]],
               deviation_density(z, 0.6), tolerance = 1e-12)
})

test_that("the legacy preset equals 0.2.0 with fixed and shared deviations", {
  both <- walk_both(deviation_config(tied_end, preset = "legacy"))
  p <- both$parameters
  p$rdev_y <- c(0.1, 0.7, 0, seq(-0.4, 0.5, length.out = 14), rep(0.25, 3))
  old <- old_engine(p, both$data)
  new <- unlist(.opal_engine_terms(walk_parameters(both, p), both$e))
  expect_equal(new[["recruitment"]], as.numeric(old$lp_rec), tolerance = 1e-12)
  expect_equal(sum(new), as.numeric(old$objective), tolerance = 1e-12)
})

test_that("a weight multiplies the density, and 0 takes it out", {
  z <- rep(0.3, 20)
  for (lambda in c(0.25, 0)) {
    e <- deviation_inputs(edit = function(cfg) weights(cfg, "recruitment", lambda = lambda))
    expect_equal(deviation_terms(e, rdev_est = z)[["recruitment"]],
                 lambda * deviation_density(z, 0.6), tolerance = 1e-12)
  }
})

# simulate() ---------------------------------------------------------------------------------

draws_of <- function(e, n = 200L, start = e$parameters) {
  e$random <- "rdev_est"
  obj <- .opal_engine_object(e, .opal_engine_objective, start, silent = TRUE)
  set.seed(361)
  t(vapply(seq_len(n), function(i) suppressWarnings(obj$simulate())$rdev_est,
           numeric(length(start$rdev_est))))
}

test_that("simulate() draws a shared deviation once, with the SD of the density", {
  skip_on_cran()
  z <- draws_of(deviation_inputs(edit = tied_end))
  expect_identical(z[, 18], z[, 19])
  expect_identical(z[, 18], z[, 20])
  expect_identical(unique(z[, 2]), 0.7)
  expect_identical(unique(z[, 3]), 0)
  # Five standard errors of a standard deviation.
  sd_is <- function(x, sd) expect_lt(abs(stats::sd(x) / sd - 1), 5 / sqrt(2 * length(x)))
  sd_is(z[, c(1, 4:18)], 0.6)
  sd_is(z[, 18], 0.6)
  # Neighbours are not shared.
  expect_lt(abs(stats::cor(z[, 17], z[, 18])), 0.4)
  # Each step counts under the legacy preset: SD sigma_r / sqrt(3).
  z <- draws_of(deviation_inputs(edit = tied_end, preset = "legacy"))
  sd_is(z[, 18], 0.6 / sqrt(3))
  sd_is(z[, c(1, 4:17)], 0.6)
  expect_identical(z[, 18], z[, 20])
  # A weight of 4 halves it.
  z <- draws_of(deviation_inputs(edit = function(cfg) {
    weights(tied_end(cfg), "recruitment", lambda = 4)
  }))
  sd_is(z[, 18], 0.3)
})

test_that("simulate() draws from the prior of the deviations where that is their density", {
  cfg <- deviation_config(function(cfg) {
    cfg <- weights(deviation_share(cfg, 18:20), "recruitment", lambda = 0)
    cfg <- priors(cfg, "recruitment_deviation", prior = "normal", par1 = 0.1, par2 = 0.3)
    cfg$parameters$random[deviation_rows(cfg)] <- TRUE
    cfg
  })
  obj <- opal_rtmb(s301_object(cfg))
  set.seed(5)
  z <- t(vapply(1:300, function(i) suppressWarnings(obj$simulate())$rdev_est, numeric(20)))
  expect_equal(z[, 18], z[, 20])
  # 5,400 draws: the standard error of the mean is 0.004.
  expect_lt(abs(mean(z[, 1:18]) - 0.1), 0.02)
  expect_lt(abs(stats::sd(z[, 1:18]) - 0.3), 0.02)
  # The legacy preset counts the prior of each of the three steps: one density, 0.3 / sqrt(3).
  cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
  obj <- opal_rtmb(s301_object(cfg))
  z <- t(vapply(1:300, function(i) suppressWarnings(obj$simulate())$rdev_est, numeric(20)))
  expect_lt(abs(mean(z[, 18]) - 0.1), 0.04)
  expect_lt(abs(stats::sd(z[, 18]) - 0.3 / sqrt(3)), 0.03)
  expect_lt(abs(stats::sd(z[, 1:17]) - 0.3), 0.02)
})

test_that("the simulated data come from the shared value", {
  e <- deviation_inputs(edit = tied_end)
  e$random <- "rdev_est"
  e$index_records$sd_log <- 1e-6
  obj <- .opal_engine_object(e, .opal_engine_objective, e$parameters, silent = TRUE)
  set.seed(1)
  x <- suppressWarnings(obj$simulate())
  p <- replace(e$parameters, "rdev_est", list(x$rdev_est))
  expected <- .opal_index_expected(.opal_engine(p, e)$vulnerable, p, e)$mean
  expect_lt(max(abs(x$index_obs - expected)), 1e-5)
})

# Names and verbs ------------------------------------------------------------------------------

yearly_object <- function(...) s301_attach(deviation_config(years = TRUE, ...))

test_that("the deviation of a year has the name of the year, and its steps are named too", {
  x <- yearly_object()
  e <- names_estimates(x)
  e <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(e$label, sprintf("recruitment_deviation[%d]", 2001:2005))
  expect_identical(e$year, 2001:2005)
  expect_true(all(is.na(e$step_in_year)))
  expect_identical(e$shared[3], paste(sprintf("recruitment_deviation[2003, step %d]", 1:4),
                                      collapse = "; "))
  expect_identical(.opal_draw_labels(x, "rdev_est[3]"), "recruitment_deviation[2003]")
})

test_that("a profile takes the name of the year or of one of its steps", {
  x <- yearly_object()
  held <- .opal_profile_estimate(x, "recruitment_deviation[2003]", 0.2)
  expect_identical(held$members, 3L)
  expect_identical(held$labels, "recruitment_deviation[2003]")
  expect_message(step <- .opal_profile_estimate(x, "recruitment_deviation[2003, step 2]", 0.2),
                 "'recruitment_deviation[2003]', so all steps", fixed = TRUE,
                 class = "opal_profile_shared")
  expect_identical(step, held)
  expect_error(.opal_profile_estimate(x, "recruitment_deviation[2003, step 5]", 0.2),
               "no estimate has the name", class = "opal_profile_parameter")
  # The point keeps the density, the map and the adjustment of the fit (R35).
  point <- .opal_pin(x, held, 1L)
  expect_identical(point$engine_inputs, x$engine_inputs)
  expect_identical(point$parameters$rdev_est[3], 0.2)
  expect_match(.opal_held_text(point), "recruitment_deviation[2003] = 0.2", fixed = TRUE)
})

test_that("`years` selects the deviations of whole years; `step_in_year` does not apply", {
  cfg <- deviation_config(years = TRUE)
  for (parameter in c("recruitment_deviation", "recruitment_bias_adjustment")) {
    after <- engine_quiet(parameter_values(cfg, parameter, years = c(2002, 2004), init = 0.5))
    k <- deviation_rows(cfg, parameter)
    expect_identical(which(after$parameters$init[k] == 0.5), c(2L, 4L))
  }
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2002, step_in_year = 1,
                                init = 0.5), "Use `years` alone", class = "opal_verb_value")
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2009, init = 0.5),
               "outside the model years", class = "opal_verb_value")
})

test_that("init_from() places the deviations of years on steps and back", {
  z <- c(0.3, -0.2, 0.5, 0.1, -0.4)
  given <- function(cfg) parameter_values(cfg, "recruitment_deviation", init = z)
  yearly <- yearly_object(given)
  value <- function(cfg) cfg$parameters$init[deviation_rows(cfg)]
  start <- function(cfg, fit) engine_quiet(init_from(cfg, fit))
  expect_equal(value(start(deviation_config(years = TRUE), yearly)), z)
  expect_equal(value(start(deviation_config(), yearly)), rep(z, each = 4))
  # Every value has a place, so none is named as lost.
  expect_length(s301_said(init_from(deviation_config(), yearly), "init_from_no_rows"), 0L)
  # An annual model, both ways.
  annual <- engine_quiet(parameter_values(engine_config(engine_biology(), engine_data()),
                                          "B0", init = 1e5))
  expect_equal(value(start(annual, yearly)), z)
  expect_equal(value(start(deviation_config(years = TRUE), s301_attach(given(annual)))), z)
  # From years to years nothing is lost, so nothing is said of their steps.
  expect_length(s301_said(init_from(deviation_config(years = TRUE), yearly), "init_from_no_rows"), 0L)
  # Steps with one value, here because they share an estimate, give it to their year; and the bias
  # adjustment goes with it.
  shared <- s301_attach(deviation_config(function(cfg) {
    cfg <- parameter_values(cfg, "recruitment_deviation", init = rep(z, each = 4))
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment", init = rep(1:5 / 10, each = 4))
    cfg$parameters$share[deviation_rows(cfg)] <- rep(letters[1:5], each = 4)
    cfg
  }))
  to <- start(deviation_config(years = TRUE), shared)
  expect_equal(value(to), z)
  expect_equal(to$parameters$init[deviation_rows(to, "recruitment_bias_adjustment")], 1:5 / 10)
  expect_length(s301_said(init_from(deviation_config(years = TRUE), shared), "init_from_no_rows"), 0L)
  # An adjustment that differs within the year is that of no year: `cfg` keeps its own.
  within <- shared
  within$config$parameters$init[deviation_rows(shared$config, "recruitment_bias_adjustment")] <-
    rep(1:4 / 10, 5)
  within <- s301_attach(within$config)
  to <- start(deviation_config(years = TRUE), within)
  expect_equal(value(to), z)
  expect_equal(to$parameters$init[deviation_rows(to, "recruitment_bias_adjustment")], rep(1, 5))
  # Values that differ between the steps of a year have no place in one per year: said.
  steps <- s301_attach(deviation_config(function(cfg) {
    parameter_values(cfg, "recruitment_deviation", init = 1:20 / 50)
  }))
  expect_match(s301_said(init_from(deviation_config(years = TRUE), steps), "init_from_no_rows"),
               "recruitment_deviation[2001, step 1]", fixed = TRUE)
})

test_that("opal_compare() compares the deviation of a year with those of its steps", {
  z <- c(0.3, -0.2, 0.5, 0.1, -0.4)
  a <- yearly_object(function(cfg) parameter_values(cfg, "recruitment_deviation", init = z))
  b <- s301_attach(deviation_config(function(cfg) {
    parameter_values(cfg, "recruitment_deviation", init = rep(z, each = 4) + 0.01)
  }))
  said <- s301_conditions(out <- .opal_compare_estimates(list(a = a, b = b), 2L))
  expect_false(any(grepl("compare_estimates", said$class)))
  expect_equal(out$max_abs_par_diff[1], 0.01, tolerance = 1e-10)
})

test_that("opal_compare() notes a density that counts other deviations, and only that", {
  z <- 1:20 / 50
  base <- deviation_config(function(cfg) parameter_values(cfg, "recruitment_deviation", init = z))
  free <- s301_attach(base)
  fixed <- s301_attach(engine_quiet(parameter_values(base, "recruitment_deviation", index = 2:4,
                                                     estimate = FALSE)))
  compared <- function(...) {
    said <- s301_conditions(table <- opal_compare(...))
    list(table = table, said = said$text[said$class == "opal_compare_objective"])
  }
  # One stock, and the density of the three fixed deviations is gone.
  x <- compared(free = free, fixed = fixed)
  expect_equal(abs(diff(x$table$objective)), abs(deviation_density(z[2:4], 0.6)), tolerance = 1e-6)
  expect_match(x$table$differs[2], "recruitment")
  expect_match(x$said, "is not only a difference in fit")
  # The legacy preset counts fixed ones: nothing to note.
  legacy <- lapply(list(free = base, fixed = fixed$config), function(cfg) {
    cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
    s301_attach(cfg)
  })
  expect_length(compared(free = legacy$free, fixed = legacy$fixed)$said, 0L)
  # One deviation per year and steps that share by year are one model.
  year <- yearly_object()
  shared <- s301_attach(deviation_config(function(cfg) {
    cfg$parameters$share[deviation_rows(cfg)] <- rep(letters[1:5], each = 4)
    cfg
  }))
  x <- compared(year = year, shared = shared)
  expect_length(x$said, 0L)
  expect_equal(diff(x$table$objective), 0, tolerance = 1e-8)
  # The same of the initial ages.
  ages <- function(fixed) s301_attach(deviation_config(function(cfg) {
    cfg <- parameter_values(initial_state(cfg, deviations = TRUE), "initial_deviation",
                            estimate = TRUE)
    if (fixed) parameter_values(cfg, "initial_deviation", index = 1, init = 0, estimate = FALSE) else
      cfg
  }))
  expect_match(compared(free = ages(FALSE), fixed = ages(TRUE))$table$differs[2],
               "initial_recruitment")
})

test_that("the advice on a bound names years, not their steps", {
  bounded <- function(edit = identity) {
    s301_fit(deviation_config(function(cfg) {
      edit(parameter_values(cfg, "recruitment_deviation", upper = 0.01))
    }, years = TRUE))
  }
  said <- function(fit) s301_said(opal_estimates(fit), "estimates_at_bound")
  text <- said(bounded())
  expect_match(text, "recruitment_deviation\\[200[1-5]\\] \\(rdev_est\\[[1-5]\\]\\) at its upper bound \\(init = 0.01; years = 200[1-5]\\)")
  expect_no_match(text, "step_in_year|, step |shared with")
  # Two years with one deviation: the other year has to be fixed too.
  two <- bounded(function(cfg) deviation_share(cfg, 4:5))
  expect_match(said(two), "years = 2004; shared with recruitment_deviation[2005], to be fixed with it",
               fixed = TRUE)
  e <- names_estimates(two)
  steps <- function(year) sprintf("recruitment_deviation[%d, step %d]", year, 1:4)
  expect_setequal(strsplit(e$shared[e$label == "recruitment_deviation[2004]"], "; ")[[1]],
                  c(steps(2004), "recruitment_deviation[2005]", steps(2005)))
})

# Setup ----------------------------------------------------------------------------------------

test_that("the engine of 0.2.0 has no deviations per year, and setup says so", {
  cfg <- deviation_config(years = TRUE)
  expect_match(s301_said(opal_setup(cfg, engine = "0.2.0"), "setup_new_engine_only"),
               "deviations = \"per_year\"", fixed = TRUE)
  expect_s3_class(s301_object(cfg), "opal_obj")
})

test_that("rows of one estimate with different `init` are refused", {
  tied <- function(value) function(cfg) {
    k <- deviation_rows(cfg)[18:20]
    cfg$parameters$init[k] <- value
    deviation_share(cfg, 18:20)
  }
  said <- s301_said(opal_setup(deviation_config(tied(c(0.1, 0.1, 0.3))), engine = "event_walk"),
                    "setup_share_conflict")
  expect_match(said, "sharing 'tie' are one estimate but have different `init`: 0.1 and 0.3")
  # The call of the message works.
  call <- regmatches(said, regexpr("cfg <- parameter_values\\(.*\\)", said))
  cfg <- deviation_config(tied(c(0.1, 0.1, 0.3)))
  engine_quiet(eval(parse(text = call)))
  expect_s3_class(s301_setup(cfg), "opal_setup")
  expect_length(s301_said(opal_setup(deviation_config(tied(0.1)), engine = "event_walk"),
                          "setup_share_conflict"), 0L)
  # Fixed rows are no estimate.
  fixed <- deviation_config(tied(c(0.1, 0.1, 0.3)))
  fixed$parameters$estimate[deviation_rows(fixed)] <- FALSE
  expect_length(s301_said(opal_setup(fixed, engine = "event_walk"), "setup_share_conflict"), 0L)
})

# Fits -----------------------------------------------------------------------------------------

test_that("a fit with a deviation per year equals one whose steps share by label", {
  skip_on_cran()
  shared <- deviation_config(function(cfg) {
    cfg$parameters$share[deviation_rows(cfg)] <- rep(letters[1:5], each = 4)
    cfg
  })
  a <- s301_fit(deviation_config(years = TRUE))
  b <- s301_fit(shared)
  expect_equal(unname(a$fit$opt$par), unname(b$fit$opt$par), tolerance = 1e-6)
  expect_equal(a$fit$opt$objective, b$fit$opt$objective, tolerance = 1e-9)
  expect_equal(opal_report(a)$spawning_output, opal_report(b)$spawning_output, tolerance = 1e-6)
  # The rows of a year are one entry of opt$par each.
  expect_identical(sum(names(a$fit$opt$par) == "rdev_est"), 5L)
})

test_that("a Laplace fit with a deviation per year runs, with residuals of the index", {
  skip_on_cran()
  cfg <- deviation_config(years = TRUE)
  cfg$parameters$random[deviation_rows(cfg)] <- TRUE
  x <- s301_object(cfg)
  expect_identical(x$random, "rdev_est")
  fit <- s301_fit(x, newton_steps = 0L)
  expect_true(is.finite(fit$fit$opt$objective))
  expect_false("rdev_est" %in% names(fit$fit$opt$par))
  expect_identical(length(fit$fit$parameters$rdev_est), 5L)
})

test_that("a shared deviation is one value for MCMC, for the Laplace fit and in the estimates", {
  skip_on_cran()
  cfg <- deviation_config(function(cfg) deviation_share(cfg, 18:20))
  # Penalised: one row, with the names of the others.
  e <- names_estimates(s301_attach(cfg))
  e <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(nrow(e), 18L)
  expect_identical(e$shared[18], "recruitment_deviation[2005, step 3]; recruitment_deviation[2005, step 4]")
  # Random: the Hessian of the random effects has a row for each estimate, and the sampler gets
  # each once.
  cfg$parameters$random[deviation_rows(cfg)] <- TRUE
  x <- s301_object(cfg)
  runtime <- s301_quiet(opal_rtmb(x))
  expect_identical(length(runtime$env$random), 18L)
  runtime$fn(runtime$par)
  expect_identical(dim(runtime$env$spHess(runtime$env$last.par, random = TRUE)), c(18L, 18L))
  sampled <- NULL
  s301_quiet(opal_mcmc(x, seed = 1, check = FALSE, sampler = function(obj, ...) {
    sampled <<- names(obj$par)
    par <- obj$env$last.par.best
    out <- rbind(par, par)
    colnames(out) <- .opal_expand_parameter_names(names(par))
    out
  }))
  expect_identical(sum(sampled == "rdev_est"), 18L)
})
