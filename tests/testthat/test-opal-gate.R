# Two engines side by side (#301, R/opal-gate.R): which functions take an object of the new
# engine, and who may read `x$data`. The models are those of helper-spec-301.R.

gate_objects <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      build <- function(engine) s301_quiet(opal_build(s301_object(s301_config(), engine = engine)))
      kept <<- list(new = build("event_walk"), old = build("0.2.0"))
    }
    kept
  }
})

# What the condition of a call says, or NULL when it is not the gate's.
gate_error <- function(expr) {
  error <- tryCatch({ s301_quiet(expr); NULL }, error = identity)
  if (inherits(error, "opal_engine_unsupported")) error
}

# Every function that the table refuses. Read from the package, so that moving a row is enough.
gate_refused <- function() names(which(.opal_engine_functions != "works"))

test_that("each refused function stops first of all, and names itself (#301)", {
  x <- gate_objects()$new
  grid <- structure(list(models = list(a = x)), class = c("opal_grid", "list"))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  for (fn in gate_refused()) {
    args <- if (fn %in% c("opal_grid_mcmc", "opal_grid_draws")) list(grid) else
      if (fn == "init_from") list(s301_config(), x) else
        if (fn == "read_opal_fit") list(file) else list(x)
    # No other argument is given: the gate comes before anything asks for one.
    error <- gate_error(do.call(getExportedValue("opal", fn), args))
    expect_false(is.null(error), info = fn)
    expect_identical(error$fn, fn, info = fn)
    expect_identical(error$engine, "event_walk", info = fn)
    expect_match(conditionMessage(error), paste0(fn, "()"), fixed = TRUE)
    expect_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
  }
})

test_that("the table and the functions that ask it are the same (#301)", {
  # The name that each export gives to .opal_gate(), found in its code.
  asked <- function(fn) {
    found <- character()
    visit <- function(e) {
      if (is.call(e) && identical(e[[1L]], quote(.opal_gate))) found <<- c(found, e[[2L]])
      if (is.call(e)) for (i in seq_along(e)) visit(e[[i]])
    }
    visit(body(fn))
    found
  }
  exports <- Filter(function(n) is.function(getExportedValue("opal", n)),
                    getNamespaceExports("opal"))
  gated <- Filter(length, lapply(stats::setNames(exports, exports),
                                 function(n) asked(getExportedValue("opal", n))))
  expect_setequal(names(gated), gate_refused())
  expect_identical(unlist(gated), stats::setNames(names(gated), names(gated)))
})

test_that("the runtime of a new object, and a list with one, are refused too (#301)", {
  x <- gate_objects()$new
  # From the cache, built again, and what opal_build() kept.
  for (r in list(opal_rtmb(x), opal_rtmb(x, fresh = TRUE))) {
    expect_false(is.null(gate_error(get_cor_pairs(r))))
    for (fn in c("project_dynamics", "project_rec_devs", "project_selectivity")) {
      expect_false(is.null(gate_error(getExportedValue("opal", fn)(list(), r))), info = fn)
    }
    # The old form of opal_fit() stays refused: it makes a fit of 0.2.0's class.
    expect_match(conditionMessage(gate_error(opal_fit(list(), r, list()))),
                 "opal_attach_fit(x, opt)", fixed = TRUE)
  }
  both <- gate_objects()[c("old", "new")]
  for (fn in c("project_dynamics", "project_rec_devs", "project_selectivity")) {
    expect_false(is.null(gate_error(getExportedValue("opal", fn)(both))), info = fn)
  }
  expect_false(is.null(gate_error(project_dynamics(both$old, both$new))))
  # Labels that are the names of the gate's own arguments.
  expect_false(is.null(gate_error(project_dynamics(list(fn = both$old, objects = both$new)))))
  expect_false(is.null(gate_error(.opal_gate("project_dynamics", list(fn = both$old, objects = both$new)))))
})

test_that("a new object is found in any list, but not looked for where none can be (#301)", {
  x <- gate_objects()$new
  old <- gate_objects()$old
  held <- list(
    classed = structure(list(a = x), class = "list"),
    own_class = structure(list(a = old, b = x), class = c("my_models", "list")),
    nested = list(a = old, b = list(c = list(1, x))),
    runtime = structure(list(list(opal_rtmb(x))), class = "my_models"))
  for (name in names(held)) {
    for (fn in c("project_rec_devs", "project_dynamics")) {
      error <- gate_error(getExportedValue("opal", fn)(held[[name]]))
      expect_identical(error$fn, fn, info = name)
    }
  }
  # Nothing is asked of what an environment holds.
  asked <- FALSE
  env <- new.env()
  makeActiveBinding("model", function() asked <<- TRUE, env)
  delayedAssign("other", asked <<- TRUE, assign.env = env)
  # Classes made of lists whose `[[` stops at a name, and one that would count its calls.
  other <- list(env, package_version("1.2"), as.POSIXlt("2026-01-01"), quote(a + b), NULL,
                data.frame(a = 1), old)
  expect_length(.opal_find_new_engine(other), 0L)
  expect_false(asked)
  # A list of many values is searched in no time.
  expect_lt(system.time(.opal_find_new_engine(rep(list(as.list(1:10)), 2000)))[["elapsed"]], 2)
})

test_that("the mark of a runtime is not lost with its attributes (#301)", {
  x <- gate_objects()$new
  r <- opal_rtmb(x)
  # Copies of the list of functions: all share the environment of the tape.
  for (copy in list(r[names(r)], c(r), utils::modifyList(r, list(a = 1)), unclass(r))) {
    expect_false(is.null(gate_error(get_cor_pairs(copy))))
    # The old form of opal_fit(), which would label the result as a fit of 0.2.0.
    opt <- list(par = r$par, objective = 1, convergence = 0L)
    expect_false(is.null(gate_error(opal_fit(gate_objects()$old$data, copy, opt))))
  }
  old <- opal_rtmb(gate_objects()$old)
  expect_false(.opal_is_new_runtime(old))
})

test_that("no label of a model is taken for an argument of the gate (#301)", {
  fit <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal"))
  by_label <- function(...) suppressWarnings(opal_compare(...))
  plain <- by_label(a = fit, b = fit)
  for (labels in list(c("f", "g"), c("fn", "objects"), c("status", "x"), c("obj", "object"))) {
    got <- do.call(by_label, stats::setNames(list(fit, fit), labels))
    expect_identical(dim(got), dim(plain), info = labels[1])
    expect_identical(class(got), class(plain), info = labels[1])
  }
})

test_that("the advice of the gate leads somewhere (#301)", {
  # The engine of 0.2.0 cannot run a model without length bins: no advice to use it.
  cfg <- engine_config_at_age()
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  error <- gate_error(project_dynamics(x))
  expect_no_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
  expect_match(conditionMessage(error), "later version of opal", fixed = TRUE)
  # Also when an object of the 0.2.0 engine comes first.
  error <- gate_error(project_dynamics(gate_objects()$old, x))
  expect_no_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
  # Also in a list, as a later argument, and beside a new object that 0.2.0 can run.
  for (error in list(gate_error(project_dynamics(list(x))),
                     gate_error(project_dynamics(gate_objects()$new, x)),
                     gate_error(project_dynamics(list(gate_objects()$new, list(x)))))) {
    expect_no_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
    expect_match(conditionMessage(error), "cannot run this model", fixed = TRUE)
  }
  # A function of the old class: what does the same for this object.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  error <- gate_error(read_opal_fit(file))
  expect_match(conditionMessage(error), "opal_read()", fixed = TRUE)
})

test_that("0.2.0's engine is not advised for a model that its adapter refuses (#301)", {
  # Weight samples without the settings of the weight bins, which only that engine needs.
  bins <- setup_legacy_config("opal_baseline")
  bins$settings <- bins$settings[!grepl("^weight_bin_", bins$settings$setting), ]
  bins$data$compositions <- bins$data$compositions[bins$data$compositions$year == 1990, ]
  bins$data <- engine_quiet(opal_data(bins$data))
  # Priors of two families on the elements of one parameter.
  priors <- s301_config(estimate = "recruitment_deviation")
  k <- which(priors$parameters$parameter == "recruitment_deviation")[1:2]
  priors$parameters$prior[k] <- c("normal", "student")
  priors$parameters$prior_par1[k] <- 0
  priors$parameters$prior_par2[k] <- 1
  for (cfg in list(bins, priors)) {
    expect_length(.opal_adapter_limits(cfg), 0L)
    expect_error(engine_quiet(opal_setup(cfg)), class = "opal_setup_errors")
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
    # Trying says nothing itself.
    said <- s301_conditions(error <- tryCatch(project_dynamics(x), opal_engine_unsupported = identity))
    expect_identical(nrow(said), 0L)
    expect_s3_class(error, "opal_engine_unsupported")
    expect_match(conditionMessage(error), "cannot run this model", fixed = TRUE)
  }
})

test_that("the gate says nothing while it finds out what 0.2.0's engine can run (#301)", {
  # The adapter has a message on an import with changed rows.
  cfg <- engine_quiet(weights(setup_legacy_config("opakapaka"), "length_composition", n_cap = 50))
  expect_message(.opal_adapter(cfg), class = "opal_setup_legacy_recomputed")
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  said <- s301_conditions(tryCatch(project_dynamics(x), opal_engine_unsupported = identity))
  expect_identical(nrow(said), 0L)
})

test_that("the gate tries few models on 0.2.0's engine, and says what it does not know (#301)", {
  x <- gate_objects()$new
  # Objects with another configuration each.
  other <- lapply(1:6, function(i) { x$config$settings$note <- i; x })
  tried <- 0L
  refused <- integer()
  local_mocked_bindings(.opal_adapter = function(cfg) {
    tried <<- tried + 1L
    if (tried %in% refused) .opal_abort("setup_bins", "Not this one.")
    list()
  })
  says <- function(...) {
    tried <<- 0L
    conditionMessage(gate_error(project_dynamics(...)))
  }
  yes <- "To use project_dynamics(), set the model up with opal_setup(cfg, engine = \"0.2.0\")."
  unknown <- "If the engine of opal 0.2.0 can run the model, project_dynamics() works on it"
  no <- "cannot run this model"
  # One configuration in many objects is tried once.
  expect_match(says(rep(list(x), 20)), yes, fixed = TRUE)
  expect_identical(tried, 1L)
  expect_match(says(other[c(1, 2, 3, 1, 2, 3)]), yes, fixed = TRUE)
  expect_identical(tried, 3L)
  # More than three are not all tried, and nothing is promised.
  text <- says(other)
  expect_match(text, unknown, fixed = TRUE)
  expect_no_match(text, yes, fixed = TRUE)
  expect_identical(tried, 3L)
  # None after the first that is refused.
  refused <- 2L
  expect_match(says(other), no, fixed = TRUE)
  expect_identical(tried, 2L)
  # What is known without trying is asked first, also of the last one.
  at_age <- engine_quiet(opal_obj(opal_setup(engine_config_at_age(), engine = "event_walk")))
  expect_match(says(c(other, list(at_age))), no, fixed = TRUE)
  expect_identical(tried, 0L)
})

test_that("the advice for a runtime promises nothing: it has no configuration (#301)", {
  # The engine of 0.2.0 cannot run this model, but its runtime does not say so.
  x <- engine_quiet(opal_obj(opal_setup(engine_config_at_age(), engine = "event_walk")))
  r <- engine_quiet(opal_rtmb(opal_build(x)))
  for (error in list(gate_error(get_cor_pairs(r)),
                     gate_error(project_dynamics(list(gate_objects()$new, r))))) {
    expect_match(conditionMessage(error), "If the engine of opal 0.2.0 can run the model",
                 fixed = TRUE)
    expect_no_match(conditionMessage(error), "To use ", fixed = TRUE)
  }
  # With the object beside it, it is known.
  expect_match(conditionMessage(gate_error(project_dynamics(list(r, x)))), "cannot run this model",
               fixed = TRUE)
})

test_that("functions that never work on a new object name what does the same (#301)", {
  x <- gate_objects()$new
  says <- function(fn) conditionMessage(gate_error(getExportedValue("opal", fn)(x)))
  for (fn in setdiff(names(which(.opal_engine_functions == "never")), "read_opal_fit")) {
    reads <- grepl("opal_read()", says(fn), fixed = TRUE)
    expect_identical(reads, !fn %in% c("opal_set_prior_lambda", "opal_as_tmbfit"), info = fn)
  }
  expect_match(says("opal_as_tmbfit"), "opal_as_tmbfit(x$mcmc)", fixed = TRUE)
  # The two verbs that it names do what 0.2.0's function did.
  expect_match(says("opal_set_prior_lambda"), "weights(cfg, \"prior\", lambda = )", fixed = TRUE)
  objective <- function(cfg) s301_quiet(opal_build(s301_object(cfg)))$build$objective
  cfg <- s301_lognormal(s301_config(estimate = "B0"), "B0", 800, 0.5)
  part <- objective(cfg) - objective(weights(cfg, "prior", lambda = 0))
  expect_gt(abs(part), 0.1)
  expect_equal(objective(weights(cfg, "prior", lambda = 0.5)), objective(cfg) - part / 2)
  expect_equal(objective(s301_lognormal(cfg, "B0", 800, 0.5, lambda = 0.5)),
               objective(cfg) - part / 2)
})

test_that("without the gated argument a function says what it said before (#301)", {
  expect_error(init_from(1), class = "opal_legacy_argument")
  expect_error(get_bounds(), "\"obj\" is missing")
})

test_that("the gate lets objects and runtimes of 0.2.0 through (#301)", {
  x <- gate_objects()$old
  for (fn in gate_refused()) {
    expect_no_error(.opal_gate(fn, list(x, opal_rtmb(x), list(x, x), NULL)))
  }
  expect_false(is.null(opal_report(x)))
  expect_equal(nrow(get_bounds(opal_rtmb(x), x$parameters)), 1L)
})

test_that("the functions that work are not stopped, and every row names an export (#301)", {
  x <- gate_objects()$new
  expect_true(all(names(.opal_engine_functions) %in% getNamespaceExports("opal")))
  expect_identical(anyDuplicated(names(.opal_engine_functions)), 0L)
  file <- withr::local_tempfile(fileext = ".rds")
  fit <- s301_quiet(opal_fit(x))
  sampled <- function(x) s301_quiet(opal_mcmc(x, sampler = mock_opal_sampler, seed = 1))
  sampled_grid <- function() s301_quiet(opal_grid_mcmc(
    opal_grid(x, list(a = x$config)), sampler = mock_opal_sampler, seed = 1))
  adjustable <- s301_fit(s301_config(estimate = c("catchability", "recruitment_deviation"),
                                     rec_lambda = 1))
  calls <- list(
    opal_bias_adjust = function() s301_quiet(opal_bias_adjust(adjustable)),
    methot_taylor_ramp = function() methot_taylor_ramp(adjustable),
    # So few data give no answer, which is no gate.
    opal_tune_sigma_r = function() tryCatch(s301_quiet(opal_tune_sigma_r(adjustable)),
                                            opal_tune_sigma_r_no_estimate = function(e) e),
    opal_build = function() opal_build(x), opal_rtmb = function() opal_rtmb(x),
    opal_update = function() opal_update(x, metadata = list(label = "a")),
    opal_save = function() opal_save(x, file), opal_read = function() opal_read(file),
    opal_clear_cache = function() opal_clear_cache(),
    validate_opal_obj = function() validate_opal_obj(x, results = TRUE),
    opal_fit = function() s301_quiet(opal_fit(x)),
    opal_attach_fit = function() s301_quiet(opal_attach_fit(x, fit$fit$opt)),
    opal_phases = function() opal_phases(x, catchability = 1),
    opal_phase_records = function() opal_phase_records(fit),
    opal_check = function() s301_quiet(opal_check(fit)), opal_diagnose = function() opal_diagnose(x),
    opal_report = function() opal_report(fit),
    # Nothing is derived before #303; the name of a quantity is asked for as on 0.2.0.
    opal_derived = function() expect_error(opal_derived(fit, "B0"), "B0"),
    get_bounds = function() get_bounds(opal_rtmb(x), x$parameters),
    check_estimability = function() s301_quiet(check_estimability(opal_rtmb(fit))),
    opal_parameter_names = function() opal_parameter_names(x),
    opal_estimates = function() opal_estimates(fit, sdreport = FALSE),
    opal_fit_summary = function() s301_quiet(opal_fit_summary(fit)),
    opal_par_index = function() opal_par_index(fit, "log_cpue_q"),
    opal_catchability = function() opal_catchability(fit),
    opal_data_weights = function() opal_data_weights(fit),
    opal_compare = function() opal_compare(fit, fit),
    init_from = function() s301_quiet(init_from(fit$config, fit)),
    get_composition_fit = function() get_composition_fit(fit),
    get_index_fit = function() get_index_fit(fit), plot_cpue = function() plot_cpue(fit),
    get_mean_size_fit = function() get_mean_size_fit(fit),
    get_ssb = function() get_ssb(fit), get_numbers = function() get_numbers(fit),
    get_catch = function() get_catch(fit), get_f = function() get_f(fit),
    get_recruitment = function() get_recruitment(fit),
    get_selectivity = function() get_selectivity(fit),
    # This model has no compositions.
    plot_composition = function() {
      expect_error(plot_composition(fit), class = "opal_plot_no_composition")
    },
    plot_mean_size = function() {
      expect_error(plot_mean_size(fit), class = "opal_plot_no_composition")
    },
    plot_biomass_spawning = function() plot_biomass_spawning(fit),
    plot_catch = function() s301_quiet(plot_catch(fit)), plot_hrate = function() plot_hrate(fit),
    plot_initial_numbers = function() plot_initial_numbers(fit),
    plot_natural_mortality = function() plot_natural_mortality(fit),
    plot_recruitment = function() plot_recruitment(fit),
    get_recruitment_trend = function() get_recruitment_trend(fit),
    plot_recruitment_trend = function() plot_recruitment_trend(fit),
    opal_grid = function() s301_quiet(opal_grid(x, list(a = x$config))),
    opal_profile = function() s301_quiet(opal_profile(fit, "cpue:catchability", 1)),
    plot_opal_profile = function() {
      plot_opal_profile(s301_quiet(opal_profile(fit, "cpue:catchability", 1)))
    },
    opal_jitter = function() opal_jitter(x, 1),
    opal_multistart = function() s301_quiet(opal_multistart(x, opal_jitter(x, 1, seed = 1))),
    opal_mcmc = function() sampled(fit), opal_attach_mcmc = function() {
      s301_quiet(opal_attach_mcmc(x, sampled(fit)$mcmc$samples[, 1L, , drop = FALSE], check = FALSE))
    },
    opal_posterior = function() opal_posterior(sampled(fit)),
    opal_grid_mcmc = function() sampled_grid(),
    opal_grid_draws = function() opal_grid_draws(sampled_grid(), 4),
    opal_msy = function() s301_quiet(opal_msy(fit)),
    plot_prior_posterior = function() {
      plot_prior_posterior(mcmc_attach(s301_object(mcmc_config())))
    },
    opal_osa = function() s301_quiet(opal_osa(fit)),
    plot_osa_residuals = function() plot_osa_residuals(s301_quiet(opal_osa(fit))),
    plot_osa_sdnr = function() plot_osa_sdnr(s301_quiet(opal_osa(fit))))
  expect_setequal(names(calls), setdiff(names(.opal_engine_functions), gate_refused()))
  for (fn in names(calls)) expect_no_error(calls[[fn]]())
})

# Readers of `$data` ---------------------------------------------------------------------

test_that("the data list of a new object is an error, not NULL (#301)", {
  expect_error(.opal_data_of(gate_objects()$new), "no `data`")
  expect_identical(.opal_data_of(gate_objects()$old), gate_objects()$old$data)
  # A partial object, as some internal functions make.
  expect_identical(.opal_data_of(list(data = 1)), 1)
})

# The places in the code of `f` that read an element `data`, but those of a configuration and
# of inputs (a list with `data` and `parameters` that a function was given or has made).
data_reads <- function(f) element_reads(f, "data")

element_reads <- function(f, element) {
  found <- character()
  visit <- function(e) {
    if (is.pairlist(e) || is.call(e)) for (i in seq_along(e)) visit(e[[i]])
    if (!is.call(e) || !as.character(e[[1L]])[1L] %in% c("$", "[[") || length(e) < 3L) return()
    if (!(identical(e[[3L]], as.name(element)) || identical(e[[3L]], element))) return()
    of <- paste(deparse(e[[2L]]), collapse = "")
    if (!grepl("(^|\\$)(cfg|config|inputs?|inputs\\[\\[j\\]\\]|in_j)$", of)) found <<- c(found, of)
  }
  visit(formals(f))
  visit(body(f))
  unique(found)
}

test_that("no function reads the data of an object directly, but those that may (#301)", {
  opal <- asNamespace("opal")
  names <- Filter(function(n) is.function(opal[[n]]), ls(opal, all.names = TRUE))
  reads <- vapply(names, function(n) paste(data_reads(opal[[n]]), collapse = ", "), "")
  reads <- reads[nzchar(reads)]
  allowed <- c(
    # The one reader.
    .opal_data_of = "x",
    # Behind the gate, in an argument's default, which nothing asks for before the gate.
    opal_msy = "x",
    # NULL for a new object, for which these arguments are refused before.
    opal_update = "old, x",
    # Write the data of an object of 0.2.0, after reading it with .opal_data_of().
    .opal_start_report = "alt", .opal_build = "x", .opal_bias_in_use = "x",
    .opal_bias_refit = "x",
    # Not an object: the class `opal_fit` of 0.2.0, the arguments of an opal_update(), an
    # import's record, a configuration, a ggplot.
    validate_opal_fit = "x", rebuild_opal_object = "x", opal_profile = "update",
    .opal_adapter = "v, record$derived, record$layout, pars",
    .opal_setup_check_old_import = "cfg$legacy$values",
    .opal_setup_check_composition_bins = "local", print.opal_config = "x",
    plot_osa_residuals = "p")
  expect_identical(setdiff(names(reads), names(allowed)), character())
  expect_identical(reads[names(allowed)], allowed)
})

test_that("no function reads `x$engine` of an object, which is its engine_inputs (#301)", {
  opal <- asNamespace("opal")
  names <- Filter(function(n) is.function(opal[[n]]), ls(opal, all.names = TRUE))
  reads <- vapply(names, function(n) paste(element_reads(opal[[n]], "engine"), collapse = ", "), "")
  reads <- reads[reads != "" & reads != ".opal_parameter_spec"]
  # A setup, two summaries and the gate's condition.
  expect_identical(reads, c(.opal_gate_stop = "condition", opal_obj = "data",
                            print.opal_fit_summary = "m", print.opal_setup = "x", print.summary.opal_obj = "x"))
})
