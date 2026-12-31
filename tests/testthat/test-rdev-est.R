# The recruitment deviations are `rdev_est` on the new engine and `rdev_y` on 0.2.0's (#301, #361).

rdev_config <- function(...) {
  s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1, ...)
}

test_that("each engine has its own name, in every place", {
  for (random in c(FALSE, TRUE)) {
    cfg <- rdev_config()
    if (random) cfg <- s301_random(cfg)
    # One is fixed, so that there is a map.
    cfg$parameters$estimate[which(cfg$parameters$parameter == "recruitment_deviation")[2]] <- FALSE
    x <- lapply(c("event_walk", "0.2.0"), function(e) s301_quiet(opal_build(
      s301_object(cfg, engine = e))))
    for (i in 1:2) {
      own <- c("rdev_est", "rdev_y")[i]
      other <- c("rdev_y", "rdev_est")[i]
      expect_length(x[[i]]$parameters[[own]], 5L)
      expect_length(x[[i]]$map[[own]], 5L)
      expect_identical(x[[i]]$random, if (random) own else character())
      expect_identical(sum(names(opal_rtmb(x[[i]])$env$par) == own), 4L)
      model <- unclass(x[[i]])[c("parameters", "map", "random", "bounds", "build", "phases")]
      expect_false(any(grepl(other, unlist(c(model, rapply(model, names, how = "unlist"),
                                             lapply(model, names))), fixed = TRUE)))
    }
  }
})

test_that("a model of 0.2.0 is imported with its name translated", {
  src <- setup_legacy_sources()$opakapaka
  cfg <- s301_quiet(opal_from_legacy(src$data, src$calendar %||% list(first_year = 1, dt = 1),
                                     src$parameters, src$map, random = "rdev_y"))
  k <- cfg$parameters$parameter == "recruitment_deviation"
  expect_true(all(cfg$parameters$random[k & cfg$parameters$estimate]))
  new <- s301_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
  expect_identical(new$random, "rdev_est")
  expect_equal(new$parameters$rdev_est, src$parameters$rdev_y, ignore_attr = TRUE)
  expect_null(new$parameters$rdev_y)
  old <- s301_quiet(opal_setup(cfg))$inputs
  expect_identical(old$random, "rdev_y")
  expect_length(old$parameters$rdev_y, length(src$parameters$rdev_y))
})

test_that("an unknown name in `random` of an import is an error, not left out", {
  src <- setup_legacy_sources()$opakapaka
  import <- function(random) tryCatch(
    s301_quiet(opal_from_legacy(src$data, list(first_year = 1, dt = 1), src$parameters, src$map,
                                random = random)),
    opal_legacy_argument = conditionMessage)
  expect_match(import(c("rdev_y", "nonsense")), "in `random`: nonsense[.]\\s*$")
  expect_match(import("rdev_est"), "On the engine of opal 0.2.0 `rdev_est` is `rdev_y`.",
               fixed = TRUE)
  # A vector of 0.2.0 that this model does not have is no mistake in the name.
  expect_s3_class(import(c("rdev_y", "log_k_mult")), "opal_config")
})

test_that("phases with the former name are an error that names the present one", {
  x <- s301_quiet(opal_build(s301_object(rdev_config())))
  hint <- "On the new engine `rdev_y` is `rdev_est`."
  expect_error(opal_phases(x, rdev_y = 2), hint, fixed = TRUE)
  expect_error(opal_update(x, phases = list(rdev_y = rep(2L, 5))), hint, fixed = TRUE)
  expect_error(opal_update(x, phases = list(list(rdev_y = rep(FALSE, 5)), list())), hint,
               fixed = TRUE)
  expect_identical(opal_phases(x, rdev_est = 2)$rdev_est, rep(2L, 5))
  # Nothing is said of other names, or on 0.2.0's engine.
  said <- function(code) conditionMessage(expect_error(code))
  expect_no_match(said(opal_phases(x, rdev = 2)), "new engine")
  old <- s301_quiet(opal_build(s301_object(rdev_config(), engine = "0.2.0")))
  expect_no_match(said(opal_phases(old, rdev_est = 2)), "new engine")
})

test_that("an object that did not come through opal_read() is told so", {
  cfg <- rdev_config()
  fit <- s301_attach(cfg)
  stored <- names_former(fit)
  calls <- list(opal_report, opal_estimates, opal_data_weights, opal_diagnose,
                function(x) opal_rtmb(x, fresh = TRUE), function(x) init_from(cfg, x),
                function(x) opal_compare(a = fit, b = x),
                function(x) opal_compare(a = x, b = fit, parameters = TRUE))
  for (f in calls) {
    error <- expect_error(s301_quiet(f(stored)), class = "opal_engine_inputs_changed")
    expect_match(conditionMessage(error), "opal_save(x, file)", fixed = TRUE)
    expect_no_match(conditionMessage(error), "opal_setup")
  }
  # What it says works.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(stored, file)
  expect_identical(opal_report(opal_read(file))$objective_terms,
                   opal_report(fit)$objective_terms)
})

test_that("a fit that was stored with the former name reads with the present one", {
  for (random in c(FALSE, TRUE)) {
    cfg <- rdev_config()
    # The third deviation is held at its bound, which the check names.
    k <- which(cfg$parameters$parameter == "recruitment_deviation")[3]
    if (!random) cfg$parameters[k, c("lower", "init", "upper")] <- list(0.5, 0.6, 0.7)
    if (random) cfg <- s301_random(cfg)
    fit <- s301_fit(cfg, newton_steps = 0L)
    fit <- s301_quiet(opal_check(fit))
    held <- fit$validation$fit$metrics$at_bounds$parameter
    expect_identical(as.character(held), if (random) character() else "rdev_est[3]")
    stored <- names_former(fit)
    expect_true("rdev_y" %in% names(stored$fit$parameters))
    expect_silent(validate_opal_obj(stored, results = TRUE))
    file <- withr::local_tempfile(fileext = ".rds")
    saveRDS(list(format = "opal_obj", version = 1L, object = stored,
                 checksum = .opal_obj_hash(stored)), file)
    back <- s301_quiet(opal_read(file, rebuild = TRUE))
    # In every place, with the check that belongs to the fit.
    # (The checksum of a record depends on how R stores the row names of its tables.)
    same <- function(x) {
      x$validation$fit$payload_id <- NULL
      x
    }
    expect_equal(same(back), same(fit))
    expect_identical(back$identity, fit$identity)
    expect_true(.opal_validation_current(back, "fit"))
    expect_identical(opal_report(back)$objective_terms, opal_report(fit)$objective_terms)
    expect_identical(names_estimates(back), names_estimates(fit))
    table <- s301_quiet(opal_compare(back = back, fit = fit, parameters = TRUE))
    expect_identical(table$max_abs_par_diff, c(0, 0))
    expect_identical(s301_quiet(init_from(cfg, back)), s301_quiet(init_from(cfg, fit)))
    # Saved again it has the present name.
    opal_save(stored, file, overwrite = TRUE)
    expect_identical(readRDS(file)$object$parameters, fit$parameters)
    # Its optimum is one of the present model, as a fit and as a start.
    y <- s301_quiet(opal_attach_fit(s301_object(cfg), stored$fit$opt))
    expect_identical(names(y$fit$opt$par), names(fit$fit$opt$par))
    y <- s301_quiet(opal_fit(s301_object(cfg), start = stored$fit$opt$par, newton_steps = 0L))
    expect_equal(y$fit$opt$objective, fit$fit$opt$objective, tolerance = 1e-8)
    # An object that was changed by hand stays refused.
    stored$parameters$rdev_y[1] <- 1
    saveRDS(list(format = "opal_obj", version = 1L, object = stored,
                 checksum = .opal_obj_hash(stored)), file)
    expect_error(opal_read(file), "modified directly")
    expect_error(opal_save(stored, file, overwrite = TRUE), "modified directly")
  }
})

test_that("records, elements and matrices get the present name, configurations and objects not", {
  m <- matrix(1:4, 2, dimnames = list(NULL, c("rdev_y[1]", "rdev_y[10]")))
  x <- list(draws = m, par_names = c("rdev_y", "rdev_y[2]", "init_rdev_a[1]", "a rdev_y"),
            nothing = NULL, table = data.frame(parameter = "rdev_y", x = 1),
            config = structure(list(name = "rdev_y"), class = "opal_config"))
  y <- .opal_with_present_names(x)
  expect_identical(colnames(y$draws), c("rdev_est[1]", "rdev_est[10]"))
  expect_identical(y$par_names, c("rdev_est", "rdev_est[2]", "init_rdev_a[1]", "a rdev_y"))
  expect_identical(names(y), names(x))
  expect_identical(y$table, data.frame(parameter = "rdev_est", x = 1))
  expect_identical(y$config, x$config)
})

test_that("messages that read the deviations are the same on both engines", {
  said <- function(cfg, engine) {
    s <- s301_conditions(opal_setup(cfg, engine = engine))
    s$text[s$class %in% c("opal_setup_bias_adjustment", "opal_setup_legacy_random_bounds")]
  }
  penalised <- rdev_config()
  random <- s301_random(penalised)
  k <- random$parameters$parameter == "recruitment_deviation"
  random$parameters$lower[k] <- -2
  for (cfg in list(penalised, random)) {
    expect_length(said(cfg, "event_walk"), 1L)
    expect_identical(said(cfg, "event_walk"), said(cfg, "0.2.0"))
  }
  # Silent for deviations that share a value or have a prior of their own.
  k <- which(penalised$parameters$parameter == "recruitment_deviation")
  shared <- prior <- penalised
  shared$parameters$share[k[1:2]] <- "both"
  prior$parameters$prior[k[1]] <- "normal"
  prior$parameters[k[1], c("prior_par1", "prior_par2")] <- list(0, 1)
  for (cfg in list(shared, prior)) {
    for (engine in c("event_walk", "0.2.0")) expect_length(said(cfg, engine), 0L)
  }
  # The warning at the start of a fit of integrated deviations with another adjustment.
  low <- s301_random(penalised)
  low$parameters$init[low$parameters$parameter == "recruitment_bias_adjustment"] <- 0.5
  low <- s301_object(low)
  found <- .opal_bias_below_one(low, FALSE)
  expect_true(found$warned[["recruitment"]])
  expect_match(found$text, "5 of 5 recruitment deviations", fixed = TRUE)
  # Default bounds of a runtime.
  x <- s301_quiet(opal_build(s301_object(penalised)))
  b <- get_bounds(opal_rtmb(x), x$parameters)
  expect_identical(b$lower[b$parameter == "rdev_est"], rep(-5, 5))
  expect_identical(b$upper[b$parameter == "rdev_est"], rep(5, 5))
})
