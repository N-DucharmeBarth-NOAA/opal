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
      expect_identical(.opal_random_parameters(x[[i]]),
                       if (random) "recruitment_deviation" else character())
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

test_that("an unknown name in an import is an error, not left out", {
  src <- setup_legacy_sources()$opakapaka
  import <- function(...) {
    given <- list(data = src$data, calendar = list(first_year = 1, dt = 1),
                  parameters = src$parameters, map = src$map)
    given[...names()] <- list(...)
    tryCatch(s301_quiet(do.call(opal_from_legacy, given)),
             opal_legacy_argument = conditionMessage)
  }
  hint <- "On the engine of opal 0.2.0 `rdev_est` is `rdev_y`."
  n <- length(src$parameters$rdev_y)
  fixed <- factor(rep(NA, n))
  # Each argument with the wrong name, and with the right one.
  given <- function(name) {
    named <- function(value) stats::setNames(list(value), name)
    others <- src$parameters[names(src$parameters) != "rdev_y"]
    list(random = name, parameters = c(others, named(src$parameters$rdev_y)), map = named(fixed),
         phases = named(rep(2L, n)), phases = list(named(rep(FALSE, n)), list()))
  }
  for (k in 1:5) {
    one <- function(name) do.call(import, given(name)[k])
    expect_match(one("rdev_est"), hint, fixed = TRUE)
    expect_match(one("nonsense"), sprintf("in `%s`: nonsense[.]\\s*$", names(given("a"))[k]))
    expect_s3_class(one("rdev_y"), "opal_config")
  }
  expect_match(import(random = c("rdev_est", NA)), paste0("rdev_est and NA. ", hint, "$"))
  expect_match(import(map = list(fixed)), "`map` must be a named list")
  # The map and the phases with the right name are those of the model.
  engine <- function(...) s301_quiet(opal_setup(import(...), engine = "event_walk"))$engine_inputs
  map <- src$map
  map$rdev_y <- fixed
  expect_true(all(is.na(engine(map = map)$map$rdev_est)))
  expect_true(all(engine(phases = list(rdev_y = rep(2L, n)))$phases$rdev_est %in% c(2L, NA)))
  # A vector of 0.2.0 that this model does not have is no mistake in the name.
  expect_s3_class(import(random = c("rdev_y", "log_k_mult")), "opal_config")
  # The start values of a list.
  cfg <- s301_quiet(import())
  expect_error(init_from(cfg, list(rdev_est = numeric(n))), hint, fixed = TRUE)
})

test_that("phases with the former name are an error that names the present one", {
  x <- s301_quiet(opal_build(s301_object(rdev_config())))
  hint <- "On the new engine `rdev_y` is `rdev_est`."
  expect_error(opal_phases(x, rdev_y = 2, names = "internal"), sub("On", "on", hint), fixed = TRUE)
  expect_error(opal_update(x, phases = list(rdev_y = rep(2L, 5))), hint, fixed = TRUE)
  expect_error(opal_update(x, phases = list(list(rdev_y = rep(FALSE, 5)), list())), hint,
               fixed = TRUE)
  expect_identical(opal_phases(x, rdev_est = 2, names = "internal")$rdev_est, rep(2L, 5))
  # Nothing is said of other names, or on 0.2.0's engine.
  said <- function(code) conditionMessage(expect_error(code))
  expect_no_match(said(opal_phases(x, rdev = 2, names = "internal")), "new engine")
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
                function(x) opal_compare(a = x, b = fit, parameters = TRUE),
                function(x) opal_compare(a = fit, b = x, what = "phases"),
                opal_check, summary, print, validate_opal_obj, opal_phase_records,
                function(x) opal_derived(x, "none"), function(x) opal_phases(x, rdev_est = 2),
                function(x) opal_phases(x, rdev_y = 2),
                function(x) opal_update(x, control = list(iter.max = 100)),
                function(x) opal_update(x, makeadfun_args = list(ridge.correct = FALSE)))
  for (f in calls) {
    error <- expect_error(s301_quiet(f(stored)), class = "opal_engine_inputs_changed")
    expect_match(conditionMessage(error), "opal_save(x, file)", fixed = TRUE)
    expect_no_match(conditionMessage(error), "opal_setup")
  }
  # Before what an object with random deviations is not used for.
  random <- names_former(s301_attach(s301_random(cfg)))
  expect_error(opal_data_weights(random), class = "opal_engine_inputs_changed")
  # One that was changed by hand is told that.
  changed <- stored
  changed$parameters$rdev_y[1] <- 1
  expect_error(opal_check(changed), "modified directly")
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
    # One has a prior, whose table names the vector, and they are free in phase 2.
    if (!random) {
      k <- which(cfg$parameters$parameter == "recruitment_deviation")[1]
      cfg$parameters$prior[k] <- "normal"
      cfg$parameters[k, c("prior_par1", "prior_par2")] <- list(0, 1)
    }
    x <- s301_quiet(opal_build(s301_object(cfg)))
    x <- opal_update(x, phases = opal_phases(x, recruitment_deviation = 2))
    fit <- s301_quiet(opal_check(opal_fit(x, newton_steps = 0L)))
    if (!random) expect_true("rdev_est" %in% fit$engine_inputs$priors$parameter)
    # It was made by another version, whose signature differs.
    fit <- names_signed(fit)
    held <- fit$validation$fit$metrics$at_bounds$parameter
    expect_identical(as.character(held), if (random) character() else "rdev_est[3]")
    stored <- names_former(fit)
    expect_true("rdev_y" %in% names(stored$fit$parameters))
    expect_true(.opal_obj_identity_matches(stored))
    expect_identical(stored$phases$rdev_y, rep(2L, 5))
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
    expect_identical(s301_quiet(opal_report(back))$objective_terms,
                     s301_quiet(opal_report(fit))$objective_terms)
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

test_that("what a user called `rdev_y` keeps its name", {
  cfg <- s301_random(rdev_config())
  renamed <- function(v) {
    if (is.list(v)) v[] <- lapply(v, renamed)
    if (is.character(v)) v[v %in% "srv"] <- "rdev_y"
    v
  }
  cfg <- renamed(cfg)
  tag <- list(tag = "rdev_y[1]")
  fit <- s301_attach(s301_quiet(opal_obj(opal_setup(cfg, engine = "event_walk"), metadata = tag)))
  # As it was stored: only the engine's names were others, the fleet's was this one.
  stored <- names_former(fit)
  expect_true("rdev_y" %in% unlist(stored$engine_inputs))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(stored, file)
  back <- s301_quiet(opal_read(file, rebuild = TRUE))
  expect_identical(back$engine_inputs, fit$engine_inputs)
  expect_identical(back$configuration, fit$configuration)
  expect_identical(back$provenance$metadata, tag)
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
  # Silent for deviations that have a prior of their own, and with 0.2.0's engine, whose
  # opal_bias_adjust() refuses them, for those that share a value (#361).
  k <- which(penalised$parameters$parameter == "recruitment_deviation")
  shared <- prior <- penalised
  shared$parameters$share[k[1:2]] <- "both"
  prior$parameters$prior[k[1]] <- "normal"
  prior$parameters[k[1], c("prior_par1", "prior_par2")] <- list(0, 1)
  for (engine in c("event_walk", "0.2.0")) expect_length(said(prior, engine), 0L)
  expect_length(said(shared, "0.2.0"), 0L)
  expect_length(said(shared, "event_walk"), 1L)
  # Integrated deviations with another adjustment: not used, and setup says so (#361). So the
  # start of a fit has nothing to warn about.
  low <- s301_random(penalised)
  low$parameters$init[low$parameters$parameter == "recruitment_bias_adjustment"] <- 0.5
  expect_length(s301_said(opal_setup(low, engine = "event_walk"),
                          "setup_bias_adjustment_unused"), 1L)
  low <- s301_object(low)
  expect_identical(low$engine_inputs$settlement$bias_adjustment, rep(1, 5))
  expect_no_warning(.opal_warn_bias_below_one(low))
  # Default bounds of a runtime.
  x <- s301_quiet(opal_build(s301_object(penalised)))
  b <- get_bounds(opal_rtmb(x), x$parameters)
  expect_identical(b$lower[b$parameter == "rdev_est"], rep(-5, 5))
  expect_identical(b$upper[b$parameter == "rdev_est"], rep(5, 5))
})
