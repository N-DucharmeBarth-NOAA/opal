# The setting `average_catchability` (#444, R/average-catchability.R): with random effects opal
# averages over uncentred catchability too. The numbers by hand come from the model in plain R of
# helper-spec-301.R, as a bare RTMB tape.

ac_free <- c("B0", "catchability", "recruitment_deviation")
ac_value <- c(1.3, 1.1, 0.9, 0.8, 1)
ac_set <- function(cfg, unit = "uncentred", average = "auto") {
  s301_quiet(setting(setting(cfg, "catchability_unit", unit), "average_catchability", average))
}
# Random deviations, B0 and q estimated, no prior. `B0`: its start.
ac_config <- function(unit = "uncentred", average = "auto", ..., B0 = 900) {
  cfg <- s301_random(s301_config(estimate = ac_free, rec_lambda = 1, ...))
  cfg$parameters$init[cfg$parameters$parameter == "B0"] <- B0
  ac_set(cfg, unit, average)
}
ac_inputs <- function(cfg) s301_quiet(.opal_engine_inputs(cfg))
ac_inputs_aloud <- function(cfg) suppressWarnings(.opal_engine_inputs(cfg))
ac_q <- function(cfg) cfg$parameters[cfg$parameters$parameter == "catchability", , drop = FALSE]
ac_edit <- function(cfg, ..., rows = TRUE) {
  new <- list(...)
  k <- which(cfg$parameters$parameter == "catchability")[rows]
  for (name in names(new)) cfg$parameters[[name]][k] <- new[[name]]
  cfg
}
# The catchability of `rows` as one value, which needs one start and the same bounds.
ac_share <- function(cfg, rows, init = 0.003) {
  ac_edit(cfg, share = "one", init = init, lower = 1e-6, upper = 1, rows = rows)
}
ac_fit <- function(x, ..., n_passes = 3L) s301_fit(x, newton_steps = 0L, n_passes = n_passes, ...)
ac_ids <- function(cfg) {
  seen <- s301_conditions(opal_setup(cfg, engine = "event_walk"))
  seen[grepl("average_catchability", seen$class), , drop = FALSE]
}
# The code of a message that begins with `cfg <-`, run with `cfg`. `which`: of several calls.
ac_advice <- function(text, cfg, which = 1L) {
  code <- regmatches(text, gregexpr("cfg <- [a-z_]+\\((?:[^()]|\\([^()]*\\))*\\)", text,
                                    perl = TRUE))[[1L]]
  env <- list2env(list(cfg = cfg), parent = asNamespace("opal"))
  s301_quiet(eval(parse(text = code[which]), env))
  env$cfg
}
# Three surveys of the same stock with a catchability each: "a" in all years, "b" in 1 to 3 and
# "c" in 4 to 5.
ac_three <- function(unit = "uncentred", average = "auto") {
  cfg <- s301_config()
  d <- cfg$data
  one <- d$indices
  d$indices <- rbind(transform(one, index = "a"), transform(one[1:3, ], index = "b", value = value * 2),
                     transform(one[4:5, ], index = "c", value = value * 3))
  data <- s301_quiet(opal_data(catch = d$catch, indices = d$indices, fleets = d$fleets))
  bio <- biology(
    natural_mortality = -log(c(0.8, 0.5, 0.6)),
    growth = c(L1 = 20, L2 = 80, k = 0.3, A1 = 1, A2 = 3),
    growth_cv = 0.1, maturity = 1, fecundity = c(0, 2, 5), weight = c(1, 3, 4),
    length_weight = c(a = 1e-5, b = 3), steepness = 0.75, sigma_r = 0.6, n_age = 3)
  new <- s301_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", biology = bio))
  new <- s301_quiet(form(new, "selectivity_age", form = "logistic"))
  index <- c("catchability", "index_creep", "index_extra_sd", "index_hyperstability")
  new$parameters <- rbind(new$parameters[new$parameters$parameter %in% index, ],
                          cfg$parameters[!cfg$parameters$parameter %in% index, ])
  row.names(new$parameters) <- NULL
  new$parameters$prior <- "none"
  new$parameters$prior_par1 <- new$parameters$prior_par2 <- NA_real_
  new <- s301_free(new, c("B0", "recruitment_deviation"))
  new$parameters$init[new$parameters$parameter == "B0"] <- 900
  ac_set(s301_random(new), unit, average)
}
opal_mcmc_quiet_warnings <- function(x) {
  suppressWarnings(opal_mcmc(x, sampler = function(...) stop("enough"), seed = 1))
}
ac_row <- function(x, label) {
  e <- opal_estimates(x)
  e[match(label, e$label), ]
}

# When opal averages ----------------------------------------------------------------------------

test_that("\"auto\" averages over uncentred catchability, \"yes\" over both and \"no\" over none", {
  with <- c("rdev_est", "log_cpue_q")
  expected <- list(auto = list(centred = "rdev_est", uncentred = with),
                   yes = list(centred = with, uncentred = with),
                   no = list(centred = "rdev_est", uncentred = "rdev_est"))
  for (average in names(expected)) {
    for (unit in c("centred", "uncentred")) {
      info <- paste(average, unit)
      inputs <- ac_inputs(ac_config(unit, average))
      averages <- length(expected[[average]][[unit]]) == 2L
      expect_setequal(inputs$random, expected[[average]][[unit]])
      expect_identical(inputs$averaged, if (averages) "log_cpue_q", info = info)
      # Without random effects the setting does nothing at all.
      fixed <- s301_config(estimate = ac_free, rec_lambda = 1)
      expect_identical(ac_inputs(ac_set(fixed, unit, average)),
                       ac_inputs(ac_set(fixed, unit, "no")), info = info)
      # Nor where the only random effects are fixed.
      none <- s301_random(s301_config(estimate = c("B0", "catchability")))
      expect_identical(ac_inputs(ac_set(none, unit, average)),
                       ac_inputs(ac_set(none, unit, "no")), info = info)
    }
  }
})

test_that("opal_config() writes \"auto\"; a configuration without the setting does not average", {
  for (preset in c("default", "legacy")) {
    expect_identical(setting(s301_config(preset = preset), "average_catchability"), "auto")
  }
  cfg <- ac_config()
  cfg$settings <- cfg$settings[cfg$settings$setting != "average_catchability", ]
  inputs <- ac_inputs(cfg)
  expect_identical(inputs$random, "rdev_est")
  expect_null(inputs$averaged)
  # One of format 2 is in the unit "centred", where "auto" does nothing.
  old <- ac_config("centred")
  old$settings <- old$settings[!old$settings$setting %in% c("average_catchability",
                                                           "catchability_unit"), ]
  old$settings$value[old$settings$setting == "config_format"] <- list(2L)
  now <- s301_quiet(.opal_migrate_config(old))
  expect_identical(setting(now, "average_catchability"), "auto")
  expect_identical(ac_inputs(now)$random, "rdev_est")
  expect_error(setting(cfg, "average_catchability", "maybe"), class = "opal_setup_setting")
  # summary() names it when it is not the default.
  changed <- function(cfg) summary(cfg)$settings$setting
  expect_false("average_catchability" %in% changed(ac_config()))
  expect_true("average_catchability" %in% changed(ac_config(average = "no")))
})

test_that("the 0.2.0 engine runs \"auto\" and refuses \"yes\" in a model with random effects", {
  limit <- function(cfg) any(grepl("average_catchability", .opal_adapter_limits(cfg)))
  expect_false(limit(ac_config("centred")))
  expect_true(limit(ac_config("centred", "yes")))
  # Without random effects "yes" does nothing.
  expect_false(limit(ac_set(s301_config(estimate = ac_free), "centred", "yes")))
  # Nor where catchability, made random by the user, is the only random effect.
  only <- ac_edit(s301_config(estimate = ac_free), random = TRUE)
  expect_false(limit(ac_set(only, "centred", "yes")))
  seen <- s301_conditions(opal_setup(ac_config("centred", "yes"), engine = "0.2.0"))
  expect_true(any(grepl("average_catchability", seen$text[seen$class ==
                                                            "opal_setup_new_engine_only"])))
  expect_null(s301_setup(ac_config("centred", "yes"), "0.2.0")$inputs)
})

# The fit ---------------------------------------------------------------------------------------

test_that("the fit is that of the integral over q and the deviations, by hand", {
  # Uncentred q with a flat prior, B0 and five deviations with a bias adjustment of 1.
  joint <- function(p) {
    walk <- s301_walk(log_B0 = p$log_B0, rdev = p$rdev_y, b = rep(1, 5))
    s301_normal(log(ac_value), log(walk$V + 1e-6) + p$log_cpue_q, c(0.1, 0.2, 0.2, 0.1, 0.4)) +
      s301_normal(p$rdev_y, 0, 0.6)
  }
  tape <- s301_tape(joint, log_B0 = log(900), log_cpue_q = log(0.003),
                    random = c("log_cpue_q", "rdev_y"))
  hand <- s301_optimum(tape, steps = 2L)
  x <- ac_fit(ac_config())
  expect_within(x$fit$opt$objective, hand$objective, tolerance = 1e-7)
  expect_within(s301_par(x, "log_B0"), hand$par[["log_B0"]], tolerance = 1e-3)
  # The same as a function of B0, not only at its optimum.
  r <- opal_rtmb(x, fresh = TRUE)
  for (log_B0 in log(c(700, 1500, 4000))) {
    expect_within(as.numeric(r$fn(log_B0)), as.numeric(tape$fn(log_B0)), tolerance = 1e-7)
  }
})

test_that("B0 and its standard error are the same in both units, and differ with \"no\"", {
  both <- lapply(c("centred", "uncentred"), function(unit) ac_fit(ac_config(unit, "yes")))
  B0 <- lapply(both, ac_row, "B0")
  expect_equal(both[[1]]$fit$opt$objective, both[[2]]$fit$opt$objective, tolerance = 1e-8)
  expect_equal(B0[[1]]$estimate, B0[[2]]$estimate, tolerance = 1e-4)
  expect_equal(B0[[1]]$se, B0[[2]]$se, tolerance = 1e-3)
  # "auto" is "yes" in this unit, to the last bit.
  auto <- ac_fit(ac_config())
  expect_identical(auto$fit$opt$par, both[[2]]$fit$opt$par)
  outside <- ac_fit(ac_config(average = "no"))
  expect_gt(abs(ac_row(outside, "B0")$estimate / B0[[2]]$estimate - 1), 0.02)
  expect_named(outside$fit$opt$par, c("log_B0", "log_cpue_q"))
  # With a prior the units are different models, which keep it.
  prior <- function(unit) {
    cfg <- ac_config(unit, "yes")
    ac_fit(s301_lognormal(cfg, "catchability", ac_q(cfg)$init, 0.3))
  }
  with <- lapply(c("centred", "uncentred"), prior)
  expect_gt(abs(ac_row(with[[1]], "B0")$estimate / ac_row(with[[2]], "B0")$estimate - 1), 0.02)
})

test_that("the units agree with an estimated sigma_r and with two indices", {
  skip_on_cran()
  value <- c(1.6, 0.7, 1.3, 0.5, 1.4)
  sigma <- lapply(c("centred", "uncentred"), function(unit) {
    cfg <- ac_config(unit, "yes", value = value, sd = rep(0.1, 5))
    cfg <- s301_lognormal(s301_free(cfg, "sigma_r"), "sigma_r", 0.6, 0.3)
    ac_fit(s301_lognormal(cfg, "B0", 900, 0.5))
  })
  for (label in c("B0", "sigma_r")) {
    rows <- lapply(sigma, ac_row, label)
    expect_equal(rows[[1]]$estimate, rows[[2]]$estimate, tolerance = 1e-4, info = label)
    expect_equal(rows[[1]]$se, rows[[2]]$se, tolerance = 1e-3, info = label)
  }
  three <- lapply(c("centred", "uncentred"), function(unit) ac_fit(ac_three(unit, "yes")))
  expect_equal(three[[1]]$fit$opt$objective, three[[2]]$fit$opt$objective, tolerance = 1e-7)
  expect_equal(ac_row(three[[1]], "B0")$estimate, ac_row(three[[2]], "B0")$estimate,
               tolerance = 1e-3)
})

# Which values ----------------------------------------------------------------------------------

test_that("a fixed value stays fixed, a shared one counts once, and others are averaged over", {
  cfg <- ac_three()
  free <- function(cfg) {
    inputs <- ac_inputs(cfg)
    list(random = "log_cpue_q" %in% inputs$random, map = inputs$map$log_cpue_q)
  }
  expect_true(free(cfg)$random)
  one <- ac_edit(cfg, estimate = FALSE, rows = 2L)
  expect_true(free(one)$random)
  expect_identical(is.na(free(one)$map), c(FALSE, TRUE, FALSE))
  x <- ac_fit(one)
  expect_length(x$fit$last_par_best[names(x$fit$last_par_best) == "log_cpue_q"], 2L)
  expect_equal(x$fit$parameters$log_cpue_q[2], log(ac_q(one)$init[2]), tolerance = 1e-12)
  none <- ac_edit(cfg, estimate = FALSE)
  expect_false(free(none)$random)
  expect_null(ac_inputs(none)$averaged)
  shared <- ac_share(cfg, 1:2)
  expect_true(free(shared)$random)
  expect_identical(nlevels(free(shared)$map), 2L)
  r <- opal_rtmb(s301_quiet(opal_build(s301_object(shared))))
  expect_identical(sum(names(r$env$last.par.best) == "log_cpue_q"), 2L)
})

test_that("a value that nothing informs is held, with a message", {
  held <- function(cfg) is.na(ac_inputs(cfg)$map$log_cpue_q %||% factor(1:3))
  without <- list(use = weights(ac_three(), "index", "c", use = FALSE),
                  lambda = weights(ac_three(), "index", "c", lambda = 0))
  for (name in names(without)) {
    cfg <- without[[name]]
    expect_identical(held(cfg), c(FALSE, FALSE, TRUE), info = name)
    seen <- ac_ids(cfg)
    text <- seen$text[seen$class == "opal_setup_average_catchability_held"]
    expect_match(text, "Catchability of 'c' is held at its start", fixed = TRUE)
    # The advice makes the message go away.
    now <- ac_ids(ac_advice(text, cfg))$class
    expect_false("opal_setup_average_catchability_held" %in% now)
    # The fit does not depend on it.
    x <- ac_fit(cfg)
    expect_equal(x$fit$parameters$log_cpue_q[3], log(ac_q(cfg)$init[3]), tolerance = 1e-12)
    # With a prior it has an integral.
    prior <- s301_lognormal(cfg, "catchability", 0.01, 1, version = "c")
    expect_identical(held(prior), rep(FALSE, 3L), info = name)
    # But not with one that does not count.
    expect_identical(held(weights(prior, "prior", lambda = 0)), c(FALSE, FALSE, TRUE))
    # A value shared with an index that is used is informed by that.
    shared <- ac_share(cfg, 2:3)
    expect_identical(held(shared), rep(FALSE, 3L), info = name)
  }
  expect_message(ac_inputs_aloud(without$use), class = "opal_setup_average_catchability_held")
  expect_false(any(ac_ids(ac_three())$class == "opal_setup_average_catchability_held"))
  # All of them: nothing is averaged over.
  nothing <- weights(ac_config(), "index", lambda = 0)
  expect_identical(ac_inputs(nothing)$random, "rdev_est")
  # With "no" such a value stays in the model as it was.
  expect_false(anyNA(ac_inputs(ac_set(without$lambda, average = "no"))$map$log_cpue_q))
})

test_that("catchability by blocks of years: each value once, one without observations held", {
  cfg <- ac_config()
  blocks <- s301_quiet(vary(cfg, "catchability", "cpue", by_blocks(2004)))
  inputs <- ac_inputs(blocks)
  expect_identical(inputs$averaged, "log_cpue_q")
  expect_length(inputs$parameters$log_cpue_q, 2L)
  expect_false(anyNA(inputs$map$log_cpue_q))
  # No observation from 2004 on.
  late <- ac_config(value = ac_value[1:3], sd = rep(0.1, 3))
  late <- s301_quiet(vary(late, "catchability", "cpue", by_blocks(2004)))
  seen <- s301_conditions(inputs <- .opal_engine_inputs(late))
  expect_identical(sum(is.na(inputs$map$log_cpue_q)), 1L)
  expect_true("opal_setup_average_catchability_held" %in% seen$class)
  # The engine runs it: both blocks have their own value inside the integral.
  r <- .opal_engine_object(ac_inputs(blocks), .opal_engine_objective, silent = TRUE)
  expect_true(is.finite(r$fn(r$par)))
  expect_named(r$par, "log_B0")
})

# Messages --------------------------------------------------------------------------------------

test_that("opal_setup() says that it averages, and its advice switches it off", {
  expect_message(ac_inputs_aloud(ac_config()), class = "opal_setup_average_catchability")
  seen <- ac_ids(ac_config())
  text <- seen$text[seen$class == "opal_setup_average_catchability"]
  expect_match(text, "averages over catchability of 'cpue'", fixed = TRUE)
  expect_match(text, "(average_catchability = \"auto\")", fixed = TRUE)
  yes <- ac_ids(ac_config("centred", "yes"))$text
  expect_match(yes[1], "(average_catchability = \"yes\")", fixed = TRUE)
  off <- ac_advice(text, ac_config())
  expect_identical(ac_inputs(off)$random, "rdev_est")
  for (quiet in list(off, ac_config("centred"), ac_set(s301_config(estimate = ac_free)))) {
    expect_identical(nrow(ac_ids(quiet)), 0L)
  }
})

test_that("default bounds are silently unused; for bounds of the user a message has two ways out", {
  # Starts and bounds as form() writes them.
  default <- s301_quiet(form(ac_config(), "catchability", "cpue", "estimated"))
  default$parameters$prior[default$parameters$parameter == "catchability"] <- "none"
  id <- "opal_setup_average_catchability_bounds"
  expect_false(id %in% ac_ids(default)$class)
  expect_false(id %in% ac_ids(ac_edit(default, lower = 0, upper = Inf))$class)
  own <- ac_edit(default, upper = ac_q(default)$init * 2)
  seen <- ac_ids(own)
  text <- seen$text[seen$class == id]
  expect_match(text, "bounds of catchability of 'cpue' have no effect in the fit", fixed = TRUE)
  expect_message(ac_inputs_aloud(own), class = "opal_setup_average_catchability_bounds")
  # They are not in the object, and do not hold the value.
  expect_named(s301_object(own)$bounds$upper, "log_B0")
  prior <- ac_advice(text, own)
  expect_identical(ac_q(prior)$prior, "lognormal")
  expect_equal(ac_q(prior)$prior_par1, ac_q(own)$init, tolerance = 1e-3)
  expect_identical(ac_inputs(ac_advice(text, own, 2L))$random, "rdev_est")
  # The advice that was followed is not given again.
  again <- ac_ids(prior)
  again <- again$text[again$class == id]
  expect_false(grepl("priors(", again, fixed = TRUE))
  expect_identical(ac_inputs(ac_advice(again, prior))$random, "rdev_est")
  # One call for each version, none for the one with a prior that counts.
  three <- ac_edit(ac_three(), lower = 1e-4, upper = 1)
  three <- s301_lognormal(three, "catchability", 0.01, 1, version = "b")
  text <- ac_ids(three)
  text <- text$text[text$class == id]
  done <- ac_advice(text, ac_advice(text, three, 1L), 2L)
  expect_identical(ac_q(done)$prior, rep("lognormal", 3L))
  expect_equal(ac_q(done)$prior_par1, c(ac_q(three)$init[1], 0.01, ac_q(three)$init[3]),
               tolerance = 1e-3)
  # A prior without weight is none.
  three$parameters$prior_lambda[three$parameters$parameter == "catchability"] <- 0
  text <- ac_ids(three)
  expect_length(gregexpr("priors(", text$text[text$class == id], fixed = TRUE)[[1]], 3L)
  # The message about the bounds of other random effects does not say it a second time.
  expect_false("opal_setup_legacy_random_bounds" %in%
                 s301_conditions(opal_setup(own, engine = "event_walk"))$class)
})

test_that("a model whose every estimate is averaged over cannot be fitted, with advice", {
  cfg <- s301_random(s301_config(estimate = ac_free[2:3], rec_lambda = 1))
  cfg <- ac_set(cfg)
  error <- expect_error(ac_fit(cfg), class = "opal_fit_nothing_estimated")
  expect_match(conditionMessage(error), "do not average over catchability", fixed = TRUE)
  now <- ac_advice(conditionMessage(error), cfg, 2L)
  expect_named(ac_fit(now)$fit$opt$par, "log_cpue_q")
})

test_that("a catchability that the user made random is random whatever the setting", {
  for (average in c("auto", "no")) {
    cfg <- ac_edit(ac_config(average = average), random = TRUE)
    inputs <- ac_inputs(cfg)
    expect_setequal(inputs$random, c("rdev_est", "log_cpue_q"))
    expect_null(inputs$averaged)
    expect_identical(nrow(ac_ids(cfg)), 0L)
  }
  # It is the same fit.
  expect_equal(ac_fit(cfg)$fit$opt$objective, ac_fit(ac_config())$fit$opt$objective,
               tolerance = 1e-9)
})

# Phases ----------------------------------------------------------------------------------------

test_that("the phases before the last estimate q, and the last starts from there", {
  cfg <- ac_edit(ac_config(), init = 0.002)
  cfg <- s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2))
  x <- s301_object(cfg)
  starts <- list()
  passes <- .opal_optimise_passes
  local_mocked_bindings(.opal_optimise_passes = function(object, start, ...) {
    starts[[length(starts) + 1L]] <<- list(par = start, all = object$env$last.par.best)
    passes(object, start, ...)
  })
  fit <- ac_fit(x)
  records <- opal_phase_records(fit)
  expect_identical(records$n_free, c(2L, 1L))
  # Phase 1 by hand: deviations of 0 with a bias adjustment of 1.
  joint <- s301_joint(b = rep(1, 5))
  hand <- s301_optimum(s301_tape(joint, log_B0 = log(900), map = list(rdev_y = factor(rep(NA, 5)))))
  first <- records$par[[1]]
  expect_named(first, c("log_B0", "log_cpue_q"))
  expect_within(records$objective[1], hand$objective, tolerance = 1e-7)
  expect_within(first[["log_B0"]], hand$par[["log_B0"]], tolerance = 1e-3)
  # The last phase starts where phase 1 ended, in B0 and in q.
  last <- starts[[length(starts)]]
  expect_identical(last$par[["log_B0"]], first[["log_B0"]])
  expect_identical(last$all[["log_cpue_q"]], first[["log_cpue_q"]])
  expect_gt(abs(first[["log_cpue_q"]] - log(ac_q(cfg)$init)), 0.1)
  # And gives the fit in one phase.
  expect_equal(fit$fit$opt$objective, ac_fit(ac_config())$fit$opt$objective, tolerance = 1e-8)
  expect_named(fit$fit$opt$par, "log_B0")
})

test_that("phases with several values, one shared and one fixed, keep the places", {
  cfg <- ac_edit(ac_share(ac_three(), c(1L, 3L)), init = 0.007, rows = 2L)
  x <- s301_object(s301_quiet(parameter_values(cfg, "recruitment_deviation", phase = 2)))
  x <- s301_quiet(opal_build(x))
  object <- opal_rtmb(x)
  model <- .opal_phase_model(x, object, object$par)
  expect_identical(model$x$random, "rdev_est")
  expect_named(model$par, c("log_B0", "log_cpue_q", "log_cpue_q"))
  level <- as.integer(x$map$log_cpue_q)
  expect_equal(unname(model$par[-1]), log(c(0.003, 0.007))[order(level[1:2])], tolerance = 1e-9)
  # It starts where opal_fit() is told to, not at the start of the object.
  expect_equal(.opal_phase_model(x, object, object$par + 0.3)$par[["log_B0"]], log(900) + 0.3,
               tolerance = 1e-12)
  # B0 keeps its bounds, q has none.
  expect_identical(unname(model$x$bounds$lower), c(unname(x$bounds$lower), -Inf, -Inf))
  expect_identical(unname(model$x$bounds$upper), c(unname(x$bounds$upper), Inf, Inf))
  after <- .opal_phase_last_start(x, object, replace(model$par, 2:3, c(-6, -5)))
  expect_named(after, "log_B0")
  random <- object$env$last.par.best
  expect_identical(unname(random[names(random) == "log_cpue_q"]), c(-6, -5))
  expect_identical(unname(random[names(random) == "rdev_est"]), rep(0, 5))
  expect_lt(ac_fit(x)$fit$max_gradient %||% 0, 1e-3)
})

test_that("q can wait for the last phase too, and other random effects must", {
  x <- s301_quiet(opal_build(s301_object(ac_config(average = "yes"))))
  late <- opal_update(x, phases = opal_phases(x, log_cpue_q = 2, rdev_est = 2))
  expect_equal(ac_fit(late)$fit$opt$objective, ac_fit(x)$fit$opt$objective, tolerance = 1e-8)
  expect_error(opal_phases(x, log_cpue_q = 2), "can be free only in the last phase")
  # One that the user made random must wait as well.
  own <- s301_quiet(opal_build(s301_object(ac_edit(ac_config(average = "no"), random = TRUE))))
  expect_error(opal_phases(own, rdev_est = 2), "`log_cpue_q` can be free only in the last phase")
})

# After the fit -----------------------------------------------------------------------------------

test_that("tables and functions take q as a random effect with its value and standard error", {
  x <- ac_fit(ac_config())
  q <- ac_row(x, "cpue:catchability")
  expect_identical(as.character(q$effect), "random")
  expect_equal(q$estimate, exp(x$fit$last_par_best[["log_cpue_q"]]), tolerance = 1e-10)
  # The standard error also has the uncertainty of B0: it is that of the joint precision.
  r <- opal_rtmb(x)
  report <- RTMB::sdreport(r, getJointPrecision = TRUE)
  joint <- solve(as.matrix(report$jointPrecision))
  at <- rownames(joint) == "log_cpue_q"
  expect_equal(q$se / q$estimate, sqrt(joint[at, at]), tolerance = 1e-4)
  expect_equal(opal_catchability(x)$q, q$estimate, tolerance = 1e-10)
  # Jitter moves the fixed effects only, and every start comes to this fit.
  starts <- s301_quiet(opal_jitter(x, 2, seed = 1))
  for (start in starts) expect_named(start, "log_B0")
  many <- s301_quiet(opal_multistart(x, starts))
  expect_lt(diff(range(many$table$objective)), 1e-5)
  # A profile says how to get one.
  error <- expect_error(opal_profile(x, "cpue:catchability", 0.002),
                        class = "opal_profile_parameter")
  expect_match(conditionMessage(error), "only fixed effects have a profile", fixed = TRUE)
  off <- ac_advice(conditionMessage(error), x$config)
  expect_identical(ac_inputs(off)$random, "rdev_est")
  expect_false(grepl("average", conditionMessage(expect_error(
    opal_profile(x, "recruitment_deviation[2003]", 0)))))
  # The values go into another configuration, in its unit.
  there <- s301_quiet(init_from(ac_config("centred"), x))
  centre <- opal_catchability(x)$centre
  expect_equal(ac_q(there)$init, q$estimate * exp(centre), tolerance = 1e-6)
  # Saved and read, it is the same fit.
  file <- withr::local_tempfile(fileext = ".rds")
  s301_quiet(opal_save(x, file))
  y <- s301_quiet(opal_read(file, rebuild = TRUE))
  expect_identical(y$fit$opt, x$fit$opt)
  expect_identical(y[["engine_inputs"]]$averaged, "log_cpue_q")
  # The check passes.
  expect_true(opal_check(x)$validation$passes %||% TRUE)
})

test_that("opal_compare() says that objectives with and without averaging do not compare", {
  a <- ac_fit(ac_config())
  b <- ac_fit(ac_config(average = "no"))
  seen <- s301_conditions(out <- opal_compare(averaged = a, outside = b, what = "objective"))
  expect_true(any(grepl("random", c(seen$text, utils::capture.output(print(out))))))
})

test_that("simulate() keeps what the setting averages over, with a prior or without", {
  plain <- ac_config()
  prior <- s301_lognormal(plain, "catchability", ac_q(plain)$init, 0.3)
  for (cfg in list(plain, prior, ac_set(prior, "centred", "yes"))) {
    r <- opal_rtmb(s301_quiet(opal_build(s301_object(cfg))))
    set.seed(1)
    drawn <- r$simulate()
    expect_false("log_cpue_q" %in% names(drawn))
    expect_true(all(c("rdev_est", "index_obs") %in% names(drawn)))
    # The observations are around the predictions of the drawn stock with this q.
    off <- opal_rtmb(s301_quiet(opal_build(s301_object(ac_set(
      cfg, setting(cfg, "catchability_unit"), "no")))))
    set.seed(1)
    expect_equal(drawn$index_obs, off$simulate()$index_obs, tolerance = 1e-10)
  }
})

test_that("joint sampling has the density of a fit that does not average", {
  density <- function(average) {
    x <- s301_quiet(opal_build(s301_object(ac_config(average = average))))
    r <- .opal_make_tape(x, x$parameters, x$map, random = NULL, silent = TRUE)
    c(r$fn(r$par), r$fn(r$par + 0.05))
  }
  expect_identical(density("auto"), density("no"))
})

test_that("joint sampling has the bounds of q and the posterior of a model that does not average", {
  given <- function(cfg) mcmc_given(s301_object(cfg))
  q <- ac_edit(ac_three(), lower = c(1e-5, 2e-5, 3e-5), upper = c(0.1, 0.2, 0.3))
  # The order of the tape is that of the map: one value for the first and last index.
  shared <- ac_edit(ac_share(q, c(1L, 3L)), init = 0.007, rows = 2L)
  for (cfg in list(q, shared, ac_edit(q, estimate = FALSE, rows = 2L))) {
    auto <- given(cfg)
    no <- given(ac_set(cfg, average = "no"))
    expect_identical(names(auto$obj$par), names(no$obj$par))
    expect_identical(auto[c("lower", "upper")], no[c("lower", "upper")])
    expect_identical(auto$obj$fn(auto$obj$par), no$obj$fn(no$obj$par))
  }
  expect_true(any(abs(given(q)$upper - log(0.3)) < 1e-12))
  # With laplace = TRUE there are none of q.
  x <- s301_object(ac_edit(ac_config(), lower = 0.001, upper = 0.01))
  expect_length(mcmc_given(x, laplace = TRUE, metric = "unit")$lower, 1L)
  # A draw outside them fails the check of the draws, as without averaging.
  check <- function(average) {
    y <- s301_quiet(opal_build(s301_object(ac_edit(ac_config(average = average), lower = 0.001,
                                                   upper = 0.01))))
    draws <- mcmc_draws(y, n = 3L, sd = 0)
    draws[2L, "log_cpue_q"] <- log(0.011)
    .opal_check_draws(mcmc_attach(y, draws), 1e-6, 1e-3)$failures
  }
  expect_match(check("auto")$reason, "bounds")
  expect_identical(check("auto")$reason, check("no")$reason)
})

test_that("chains start inside bounds that leave out the fitted q, with a message", {
  bounded <- function(lower, upper) {
    ac_edit(ac_config(), lower = lower, upper = upper, init = min(2 * lower, upper))
  }
  start <- function(lower, upper) {
    x <- ac_fit(bounded(lower, upper))
    seen <- s301_conditions(opal_mcmc(x, sampler = function(obj, ...) {
      at <<- obj$env$last.par.best
      stop("enough")
    }, seed = 1))
    list(q = at[["log_cpue_q"]], fit = x$fit$last_par_best[["log_cpue_q"]],
         said = "opal_mcmc_averaged_start" %in% seen$class)
  }
  at <- NULL
  high <- start(1e-5, 1e-3)
  expect_equal(high$q, log(1e-3) - 0.01 * log(100), tolerance = 1e-12)
  expect_gt(high$fit, log(1e-3))
  expect_true(high$said)
  expect_equal(start(0.01, 0.1)$q, log(0.01) + 0.01 * log(10), tolerance = 1e-12)
  expect_equal(start(0.01, Inf)$q, log(0.01) + 0.01, tolerance = 1e-12)
  inside <- start(1e-5, 1)
  expect_identical(inside$q, inside$fit)
  expect_false(inside$said)
  x <- ac_fit(bounded(1e-5, 1e-3))
  expect_message(opal_mcmc_quiet_warnings(x), class = "opal_mcmc_averaged_start")
  # The chains themselves run there, and stay inside.
  skip_if_not_installed("SparseNUTS")
  cfg <- s301_lognormal(bounded(1e-5, 1e-3), "B0", 900, 0.5)
  y <- mcmc_quiet(ac_fit(cfg), seed = 1, chains = 1, cores = 1, num_warmup = 100,
                  num_samples = 50, check = FALSE)
  q <- y$mcmc$samples[, 1, "log_cpue_q"]
  expect_gt(stats::sd(q), 0)
  expect_true(all(q >= log(1e-5) & q <= log(1e-3)))
})

test_that("with laplace = TRUE the chain is on the fixed effects, with the density of the fit", {
  skip_if_not_installed("SparseNUTS")
  cfg <- s301_lognormal(ac_config(), "B0", 900, 0.5)
  cfg$parameters$lower[cfg$parameters$parameter == "B0"] <- 0
  cfg$parameters$upper[cfg$parameters$parameter == "B0"] <- Inf
  x <- ac_fit(cfg)
  y <- mcmc_quiet(x, laplace = TRUE, metric = "unit", seed = 2, chains = 1, cores = 1,
                  num_warmup = 30, num_samples = 10, check = FALSE)
  expect_identical(y$mcmc$par_names, "log_B0")
  i <- c(33, 38)
  f <- s301_quiet(opal_rtmb(x, fresh = TRUE))
  lp <- vapply(i, function(k) -f$fn(y$mcmc$samples[k, 1, "log_B0"]), 1)
  expect_equal(diff(lp), unname(diff(y$mcmc$samples[i, 1, "lp__"])), tolerance = 1e-3)
})
