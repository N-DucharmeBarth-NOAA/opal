# Profiles, jitter and several starts on the new engine (#301, part C).

profile_quiet <- function(...) s301_quiet(opal_profile(...))
profile_of <- function(...) opal_derived(profile_quiet(...), "profile")

# B0, a q for each index, and the deviations, two of which share a value and one is fixed; the
# third index value has no prior on its q.
profile_config <- function(preset = "legacy", random = FALSE, ...) {
  cfg <- s301_lognormal(s301_config(estimate = c("B0", "catchability", "recruitment_deviation"),
                                    rec_lambda = 1, preset = preset, ...), "B0", 800, 0.5)
  cfg <- s301_quiet(parameter_values(cfg, "B0", lower = 350))
  k <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$share[k[c(2, 4)]] <- "two"
  cfg$parameters$estimate[k[1]] <- FALSE
  if (random) cfg <- s301_random(cfg)
  cfg
}
profile_fits <- function(cfg, ...) {
  lapply(c(new = "event_walk", old = "0.2.0"), function(engine) {
    s301_fit(s301_object(cfg, engine = engine), ...)
  })
}
profile_terms <- c(lp_prior_w = "prior", lp_penalty_w = "penalty", lp_rec_w = "recruitment",
                   lp_init_rec_w = "initial_recruitment", lp_cpue_w = "index",
                   lp_lf_w = "length_composition", lp_wf_w = "weight_composition")

test_that("a profile is that of 0.2.0's engine, also of an element that is shared", {
  for (mapped_only in c(FALSE, TRUE)) {
    cfg <- setting(profile_config(), "prior_mapped_only", mapped_only)
    fits <- profile_fits(cfg, newton_steps = 5L)
    for (one in list(list("log_B0", "log_B0", 1L), list("rdev_est", "rdev_y", 4L),
                     list("rdev_est", "rdev_y", 5L))) {
      at <- fits$old$fit$parameters[[one[[2]]]][one[[3]]] + c(-0.1, 0, 0.2)
      new <- profile_of(fits$new, one[[1]], at, element = one[[3]],
                        fit_args = list(newton_steps = 5L))
      old <- profile_of(fits$old, one[[2]], at, element = one[[3]],
                        fit_args = list(newton_steps = 5L))
      expect_equal(new$table[c("value", "objective", "passes")],
                   old$table[c("value", "objective", "passes")], tolerance = 1e-9)
      expect_true(all(new$table$passes))
      expect_lt(max(abs(new$table$delta - old$table$delta)), 1e-7)
      expect_equal(new$table$delta[2], 0, tolerance = 1e-8)
      expect_identical(new$mapped_elements, old$mapped_elements)
      # The terms by name: the two tables have another order.
      key <- function(x, name) paste(x$value, name)
      k <- match(key(old$components, profile_terms[old$components$component]),
                 key(new$components, new$components$component))
      expect_false(anyNA(k))
      expect_equal(new$components$objective[k], old$components$objective, tolerance = 1e-6)
    }
  }
})

test_that("a point holds its elements and is a whole object", {
  cfg <- profile_config()
  fit <- s301_fit(cfg, newton_steps = 5L)
  x <- profile_quiet(fit, "rdev_est", c(0.1, 0.3), element = 4L)
  point <- opal_derived(x, "profile")$fits[[2]]
  expect_s3_class(point, "opal_obj")
  expect_silent(validate_opal_obj(point, results = TRUE))
  expect_identical(point$config, fit$config)
  expect_identical(point$engine_inputs, fit$engine_inputs)
  expect_identical(point$pinned$at,
                   data.frame(parameter = "rdev_est", position = c(2L, 4L), value = 0.3))
  expect_identical(point$fit$parameters$rdev_est[c(2, 4)], c(0.3, 0.3))
  # It starts from the estimates of the fit, and has the elements of an object in their order.
  start <- fit$fit$parameters
  start$rdev_est[c(2, 4)] <- 0.3
  expect_identical(point$parameters, start)
  expect_identical(names(point), c(names(fit), "pinned"))
  expect_identical(as.integer(point$map$rdev_est), c(NA, NA, 1L, NA, 2L))
  expect_identical(names(point$bounds$lower), names(point$fit$opt$par) |>
                     .opal_expand_parameter_names())
  expect_output(print(point), "Held by a profile: rdev_est[2] = 0.3, rdev_est[4] = 0.3",
                fixed = TRUE)
  expect_false(any(grepl("Held", capture.output(print(fit)))))
  # Its report, check, estimates and comparison.
  expect_equal(sum(opal_report(point)$objective_terms), point$fit$opt$objective)
  expect_true(s301_quiet(opal_check(point))$validation$fit$passes)
  e <- names_estimates(point)
  expect_setequal(e$label, setdiff(names_estimates(fit)$label,
                                   c("recruitment_deviation[2002]")))
  table <- s301_quiet(opal_compare(fit = fit, point = point))
  expect_identical(table$comparable %||% c(TRUE, TRUE), c(TRUE, TRUE))
  expect_equal(table$delta, c(0, point$fit$opt$objective - fit$fit$opt$objective))
  start <- s301_quiet(init_from(cfg, point))$parameters
  expect_equal(start$init[start$parameter == "recruitment_deviation"],
               point$fit$parameters$rdev_est)
  # Another fit from it keeps what is held, and so does a change that is not of the model.
  again <- s301_quiet(opal_fit(opal_update(point, control = list(iter.max = 500))))
  expect_identical(again$fit$parameters$rdev_est[c(2, 4)], c(0.3, 0.3))
  expect_identical(again$pinned, point$pinned)
  # The phases of the fit are not those of a point.
  phased <- opal_update(fit, phases = opal_phases(fit, rdev_est = 2))
  phased <- s301_quiet(opal_fit(phased))
  y <- opal_derived(profile_quiet(phased, "rdev_est", 0.1, element = 3L), "profile")$fits[[1]]
  expect_null(y$phases)
  expect_true("phases" %in% names(y))
})

test_that("a profile stores no copy of the configuration, and is read whole", {
  fit <- s301_fit(profile_config())
  x <- profile_quiet(fit, "log_B0", fit$fit$parameters$log_B0 + c(0, 0.1))
  stored <- x$derived$profile$result$fits
  for (point in stored) {
    expect_s3_class(point, "opal_point")
    expect_false(inherits(point, "opal_obj"))
    expect_length(intersect(names(point), c("config", "engine_inputs")), 0L)
  }
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  y <- opal_read(file, rebuild = TRUE)
  expect_equal(opal_derived(y, "profile"), opal_derived(x, "profile"))
  point <- opal_derived(y, "profile")$fits[[1]]
  expect_equal(sum(opal_report(point)$objective_terms), fit$fit$opt$objective)
  opal_save(point, file, overwrite = TRUE)
  expect_equal(opal_read(file, rebuild = TRUE)$fit$opt, point$fit$opt)
  # What is held is part of the model: a point changed by hand is refused.
  for (change in list(function(p) { p$pinned$at$value <- 7; p },
                      function(p) { p$pinned$configured$log_B0 <- 7; p },
                      function(p) { p$pinned <- NULL; p })) {
    expect_error(validate_opal_obj(change(point)), "modified directly")
  }
  # On 0.2.0's engine the points are stored as they were.
  old <- s301_fit(s301_object(profile_config(), engine = "0.2.0"))
  old <- profile_quiet(old, "log_B0", old$fit$parameters$log_B0)
  expect_s3_class(old$derived$profile$result$fits[[1]], "opal_obj")
})

test_that("a point stays usable when the engine's code changes, not when its inputs do", {
  fit <- s301_fit(profile_config())
  x <- profile_quiet(fit, "rdev_est", 0.2, element = 2L)
  point <- opal_derived(x, "profile")$fits[[1]]
  objective <- opal_report(point)$objective_terms
  opal_clear_cache()
  local_mocked_bindings(.opal_engine_signature = function() "another")
  expect_silent(s301_quiet(.opal_check_engine_inputs(point)))
  expect_identical(s301_quiet(opal_report(point))$objective_terms, objective)
  # Each part that follows from the configuration is compared.
  real <- .opal_engine_inputs
  changes <- list(
    function(e) { e$constants$M <- e$constants$M * 1.1; e },
    function(e) { e$parameters$log_h <- e$parameters$log_h + 0.1; e },
    function(e) { e$map$rdev_est[3] <- NA; e },
    function(e) { e$bounds$upper <- e$bounds$upper + 1; e })
  for (change in changes) {
    local_mocked_bindings(.opal_engine_inputs = function(cfg) change(real(cfg)))
    error <- expect_error(.opal_check_engine_inputs(point), class = "opal_engine_inputs_changed")
    expect_match(conditionMessage(error), "run opal_profile() again", fixed = TRUE)
  }
})

test_that("a point with nothing left to estimate is evaluated", {
  cfg <- s301_lognormal(s301_config(estimate = "B0", preset = "legacy"), "B0", 800, 0.5)
  fits <- profile_fits(cfg)
  at <- as.numeric(fits$old$fit$parameters$log_B0) + c(0, 0.2)
  r <- lapply(fits, function(x) profile_of(x, "log_B0", at))
  expect_equal(r$new$table$objective, r$old$table$objective, tolerance = 1e-9)
  expect_identical(r$new$table$error, c(NA_character_, NA_character_))
  expect_true(all(r$new$table$passes))
  expect_length(r$new$fits[[2]]$fit$opt$par, 0L)
  expect_equal(sum(opal_report(r$new$fits[[2]])$objective_terms), r$new$table$objective[2])
  # Of such a point nothing can be fitted.
  expect_error(opal_fit(r$new$fits[[2]]), class = "opal_fit_nothing_estimated")
})

test_that("a profile of a fit with random deviations, and one of a point", {
  fits <- profile_fits(profile_config(random = TRUE), newton_steps = 0L, n_passes = 3L)
  at <- as.numeric(fits$old$fit$parameters$log_B0) + c(0, 0.2)
  r <- lapply(fits, function(x) profile_of(x, "log_B0", at))
  expect_equal(r$new$table$objective, r$old$table$objective, tolerance = 1e-6)
  expect_error(opal_profile(fits$new, "rdev_est", 0), "fixed-effect")
  # Both are held then.
  fit <- s301_fit(profile_config(), newton_steps = 5L)
  first <- profile_of(fit, "log_B0", fit$fit$parameters$log_B0 + 0.1)$fits[[1]]
  second <- profile_of(first, "rdev_est", 0.2, element = 3L)$fits[[1]]
  expect_identical(second$pinned$at$parameter, c("log_B0", "rdev_est"))
  expect_identical(second$pinned$configured, fit$parameters)
  expect_equal(second$fit$parameters$log_B0, first$fit$parameters$log_B0)
  opal_clear_cache()
  local_mocked_bindings(.opal_engine_signature = function() "another")
  expect_equal(sum(s301_quiet(opal_report(second))$objective_terms), second$fit$opt$objective)
})

test_that("a point that fails is in the table and has no fit", {
  fit <- s301_fit(profile_config())
  real <- opal_fit
  local_mocked_bindings(opal_fit = function(x, ...) {
    if (x$pinned$at$value > 6.8) stop("no fit there")
    real(x, ...)
  })
  x <- profile_quiet(fit, "log_B0", c(6.7, 6.9))
  result <- opal_derived(x, "profile")
  expect_identical(result$table$error, c(NA, "no fit there"))
  expect_null(result$fits[[2]])
  expect_length(result$fits, 2L)
  expect_s3_class(plot_opal_profile(x), "ggplot")
})

test_that("starts are drawn and compared as on 0.2.0's engine", {
  cfg <- profile_config()
  x <- lapply(c(new = "event_walk", old = "0.2.0"), function(e) {
    s301_quiet(opal_build(s301_object(cfg, engine = e)))
  })
  starts <- lapply(x, opal_jitter, n = 3, scale = 0.05, seed = 1)
  expect_identical(names(starts$new[[1]]), names(opal_rtmb(x$new)$par))
  # The engines have the vectors in another order, so the same seed gives other starts.
  own <- function(s) {
    names(s) <- .opal_expand_parameter_names(sub("rdev_y", "rdev_est", names(s)))
    s[sort(names(s))]
  }
  expect_equal(own(starts$new$start), own(starts$old$start))
  expect_identical(starts$new, opal_jitter(x$new, 3, scale = 0.05, seed = 1))
  moved <- vapply(starts$new[-1], function(s) max(abs(s - starts$new$start)), 1)
  expect_true(all(moved > 0 & moved <= 0.05))
  expect_equal(opal_jitter(x$new, 1, scale = c(rdev_est = 0.1), seed = 2)[[2]][["log_B0"]],
               opal_rtmb(x$new)$par[["log_B0"]])
  runs <- Map(function(x, s) s301_quiet(opal_multistart(x, s, newton_steps = 5L, keep = "all")),
              x, starts)
  expect_equal(runs$new$table$objective, runs$old$table$objective, tolerance = 1e-9)
  expect_identical(runs$new$table$check_passed, rep(TRUE, 4L))
  expect_identical(runs$new$table$minimum, rep(1L, 4L))
  expect_identical(nrow(runs$new$minima), 1L)
  # A start is not the model: every fit is of the same one.
  expect_identical(length(unique(vapply(runs$new$fits, s301_target, ""))), 1L)
  expect_identical(s301_target(runs$new$fit), s301_target(x$new))
  # Around the fit, and at the start of an object that is fitted.
  fit <- runs$new$fit
  expect_equal(opal_jitter(fit, 0, around = "fit")[[1]], fit$fit$opt$par)
  expect_equal(opal_jitter(fit, 0)[[1]], starts$new[[1]])
  expect_error(opal_jitter(x$new, 1, parameters = "rdev_y"), "Unknown or fixed")
})
