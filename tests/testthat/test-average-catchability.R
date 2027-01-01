# The setting `average_catchability` (#444, R/average-catchability.R): with random effects opal
# averages over uncentred catchability too. The numbers by hand come from the model in plain R of
# helper-spec-301.R, as a bare RTMB tape.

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
  # A value that is there stays.
  old$settings <- .opal_place_setting(old$settings, "average_catchability", "yes")
  expect_identical(setting(s301_quiet(.opal_migrate_config(old)), "average_catchability"), "yes")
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
  # Nor where no catchability is left to average over: random by the user, fixed, or of no index.
  yes <- ac_config("centred", "yes")
  expect_false(limit(ac_edit(yes, random = TRUE)))
  expect_false(limit(ac_edit(yes, estimate = FALSE)))
  unused <- yes
  unused$data$indices <- unused$data$indices[0L, ]
  expect_false(limit(unused))
  for (cfg in list(ac_edit(yes, random = TRUE), ac_edit(yes, estimate = FALSE))) {
    expect_false(is.null(s301_setup(cfg, "0.2.0")$inputs))
  }
  # One that is fixed among others does not stop the averaging.
  expect_true(limit(ac_edit(ac_three("centred", "yes"), estimate = FALSE, rows = 2L)))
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

test_that("the phases go on without a value that is held", {
  phased <- function(cfg, ...) {
    phase <- c(...)
    for (name in names(phase)) {
      cfg <- s301_quiet(parameter_values(cfg, name, phase = phase[[name]]))
    }
    cfg
  }
  nothing <- weights(ac_config(), "index", lambda = 0)
  # What is left, by phase, is that of a catchability that the user fixed.
  plans <- list(
    with = c(catchability = 2, recruitment_deviation = 2),
    between = c(catchability = 2, recruitment_deviation = 3),
    first = c(catchability = 1, B0 = 2, recruitment_deviation = 3))
  sets <- function(cfg) {
    x <- s301_object(cfg)
    .opal_phase_sets(x$phases, x$parameters, x$map, .opal_phase_random(x))
  }
  for (name in names(plans)) {
    now <- sets(phased(nothing, plans[[name]]))
    expect_length(now, 2L)
    expect_identical(unname(vapply(now, function(s) any(s$log_cpue_q), NA)), c(FALSE, FALSE))
    expect_identical(unname(vapply(now, function(s) any(s$rdev_est), NA)), c(FALSE, TRUE))
    expect_true(now[[1]]$log_B0, info = name)
  }
  # No phase is left where only catchability had a later one.
  expect_null(ac_inputs(phased(nothing, c(catchability = 2)))$phases)
  # One of three values: the others keep their phase.
  three <- phased(weights(ac_three(), "index", "c", use = FALSE),
                  c(catchability = 2, recruitment_deviation = 3))
  now <- sets(three)
  expect_length(now, 3L)
  expect_identical(now[[2]]$log_cpue_q, c(TRUE, TRUE, FALSE))
  expect_identical(opal_phase_records(ac_fit(s301_object(three)))$n_free, c(1L, 3L, 1L))
  # The same with a table of phases.
  table <- function(cfg, free) {
    p <- cfg$parameters[cfg$parameters$parameter %in% names(free), ]
    rows <- lapply(seq_along(free[[1]]), function(k) {
      data.frame(phase = k, p[c("quantity", "parameter", "version", "target", "group", "index")],
                 free = vapply(p$parameter, function(name) free[[name]][k], NA))
    })
    cfg$phases <- do.call(rbind, rows)[names(cfg$phases)]
    row.names(cfg$phases) <- NULL
    cfg
  }
  free <- list(catchability = c(FALSE, TRUE, TRUE), recruitment_deviation = c(FALSE, FALSE, TRUE))
  now <- sets(table(nothing, free))
  expect_length(now, 2L)
  expect_identical(unname(vapply(now, function(s) any(s$rdev_est), NA)), c(FALSE, TRUE))
  expect_length(sets(table(weights(ac_three(), "index", "c", use = FALSE), free)), 3L)
  # A phase that freed the held value only.
  alone <- list(B0 = c(FALSE, TRUE, TRUE), recruitment_deviation = c(FALSE, FALSE, TRUE),
                catchability = c(TRUE, TRUE, TRUE))
  now <- sets(table(nothing, alone))
  expect_length(now, 2L)
  expect_true(now[[1]]$log_B0)
})

test_that("the advice for a held value fixes all that share it, also what no index uses", {
  cfg <- weights(ac_three(), "index", "c", use = FALSE)
  row <- ac_q(cfg)[3, ]
  row$version <- "unused"
  cfg$parameters <- rbind(cfg$parameters, row)
  version <- cfg$versions[cfg$versions$quantity == "catchability" & cfg$versions$version == "c", ]
  version$version <- "unused"
  cfg$versions <- rbind(cfg$versions, version)
  row.names(cfg$parameters) <- row.names(cfg$versions) <- NULL
  cfg <- ac_share(cfg, 3:4)
  seen <- ac_ids(cfg)
  text <- seen$text[seen$class == "opal_setup_average_catchability_held"]
  now <- ac_advice(text, cfg)
  expect_identical(ac_q(now)$estimate, c(TRUE, TRUE, FALSE, FALSE))
  expect_false("opal_setup_average_catchability_held" %in% ac_ids(now)$class)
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

test_that("bounds of the user with the span of the default ones are reported", {
  id <- "opal_setup_average_catchability_bounds"
  said <- function(cfg) id %in% ac_ids(cfg)$class
  for (unit in c("uncentred", "centred")) {
    cfg <- s301_quiet(form(ac_config(unit, "yes"), "catchability", "cpue", "estimated"))
    default <- ac_q(cfg)
    expect_false(said(cfg), info = unit)
    shifted <- ac_edit(cfg, lower = default$lower * 20, upper = default$upper * 20)
    expect_true(said(shifted), info = unit)
    # Another start, as from a fit, leaves the default bounds the default ones: with the prior, and
    # without one by the rule that gave the start.
    moved <- ac_edit(cfg, init = default$init * 1.7)
    expect_false(said(moved), info = unit)
    bare <- ac_edit(moved, prior = "none", prior_par1 = NA, prior_par2 = NA)
    expect_false(said(bare), info = unit)
  }
})

test_that("after init_from() the message on bounds is right for opal's own ones too", {
  cfg <- s301_quiet(form(ac_config(), "catchability", "cpue", "estimated"))
  said <- function(cfg) {
    seen <- ac_ids(cfg)
    seen$text[seen$class == "opal_setup_average_catchability_bounds"]
  }
  # With the default prior opal knows its bounds.
  fit <- ac_fit(ac_config(B0 = 2000))
  expect_length(said(s301_quiet(init_from(cfg, fit))), 0L)
  # Without it they look like those of the user: the text says that there is nothing to do.
  bare <- ac_edit(cfg, prior = "none", prior_par1 = NA, prior_par2 = NA)
  expect_length(said(bare), 0L)
  filled <- s301_quiet(init_from(bare, fit))
  expect_identical(ac_q(filled)[c("lower", "upper")], ac_q(bare)[c("lower", "upper")])
  expect_match(said(filled), "Those that init_from() kept from opal's defaults need nothing.",
               fixed = TRUE)
})

test_that("the advice about a prior works for a shared value and a prior that is wide or without weight", {
  id <- "opal_setup_average_catchability_bounds"
  text <- function(cfg) {
    seen <- ac_ids(cfg)
    seen$text[seen$class == id]
  }
  # Two starts of one value: one prior for both rows.
  shared <- ac_edit(ac_three(), lower = 1e-4, upper = 1)
  shared <- ac_edit(shared, share = "one", init = c(0.002, 0.005), rows = 1:2)
  done <- ac_advice(text(shared), ac_advice(text(shared), shared, 1L), 2L)
  expect_identical(ac_q(done)$prior_par1[1:2], c(0.002, 0.002))
  expect_identical(ac_q(done)$prior, rep("lognormal", 3L))
  expect_false(grepl("priors(", text(done), fixed = TRUE))
  # The default prior is too wide to hold anything.
  wide <- s301_quiet(form(ac_config(), "catchability", "cpue", "estimated"))
  sd <- .opal_default_prior_rule("catchability", wide)$sd
  wide <- s301_lognormal(wide, "catchability", ac_q(wide)$init, sd)
  expect_length(text(wide), 0L)
  wide <- ac_edit(wide, upper = ac_q(wide)$init * 2)
  done <- ac_advice(text(wide), wide)
  expect_identical(ac_q(done)$prior_par2, 1)
  expect_false(grepl("priors(", text(done), fixed = TRUE))
  # Priors without weight: the call for the weight too, and alone where there is a prior.
  none <- weights(ac_edit(ac_config(), lower = 1e-4, upper = 1), "prior", lambda = 0)
  given <- text(none)
  expect_match(given, "gives it to all of them", fixed = TRUE)
  done <- ac_advice(given, ac_advice(given, none, 1L), 2L)
  expect_identical(ac_inputs(done)$options$lambda_prior, 1)
  expect_false(grepl("weights(", text(done), fixed = TRUE))
  only <- text(s301_lognormal(none, "catchability", 0.003, 0.3))
  expect_false(grepl("priors(", only, fixed = TRUE))
  expect_match(only, "weights(cfg, \"prior\"", fixed = TRUE)
  expect_false(grepl("weights(", text(wide), fixed = TRUE))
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
