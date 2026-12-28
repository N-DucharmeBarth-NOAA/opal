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
  for (fn in gate_refused()) {
    args <- if (fn %in% c("opal_grid_mcmc", "opal_grid_draws")) list(grid) else
      if (fn == "init_from") list(s301_config(), x) else list(x)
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
    expect_false(is.null(gate_error(get_bounds(r, x$parameters))))
    expect_false(is.null(gate_error(check_estimability(r))))
    expect_false(is.null(gate_error(get_cor_pairs(r))))
    expect_false(is.null(gate_error(get_par_table(r, x$parameters, x$map))))
    for (fn in c("plot_biomass_spawning", "plot_catch", "plot_cpue", "plot_hrate",
                 "plot_initial_numbers", "plot_natural_mortality", "plot_recruitment",
                 "project_dynamics", "project_rec_devs", "project_selectivity")) {
      expect_false(is.null(gate_error(getExportedValue("opal", fn)(list(), r))), info = fn)
    }
    expect_false(is.null(gate_error(opal_fit(list(), r, list()))))
  }
  both <- gate_objects()[c("old", "new")]
  for (fn in c("plot_biomass_spawning", "plot_cpue", "plot_recruitment", "opal_compare")) {
    expect_false(is.null(gate_error(getExportedValue("opal", fn)(both))), info = fn)
  }
  expect_false(is.null(gate_error(opal_compare(both$old, both$new))))
  expect_false(is.null(gate_error(opal_compare(fn = both$old, status = both$new))))
})

test_that("the mark of a runtime is not lost with its attributes (#301)", {
  x <- gate_objects()$new
  r <- opal_rtmb(x)
  # Copies of the list of functions: all share the environment of the tape.
  for (copy in list(r[names(r)], c(r), utils::modifyList(r, list(a = 1)), unclass(r))) {
    expect_false(is.null(gate_error(get_par_table(copy, x$parameters, x$map))))
    expect_false(is.null(gate_error(check_estimability(copy))))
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
  error <- gate_error(opal_fit(x))
  expect_no_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
  expect_match(conditionMessage(error), "later version of opal", fixed = TRUE)
  # Also when an object of the 0.2.0 engine comes first.
  error <- gate_error(opal_compare(gate_objects()$old, x))
  expect_no_match(conditionMessage(error), "engine = \"0.2.0\"", fixed = TRUE)
  # A function of the old class: what does the same for this object.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  error <- gate_error(read_opal_fit(file))
  expect_match(conditionMessage(error), "opal_read()", fixed = TRUE)
})

test_that("without the gated argument a function says what it said before (#301)", {
  expect_error(init_from(1), class = "opal_legacy_argument")
  expect_error(get_par_table(), "\"parameters\" is missing")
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
  calls <- list(
    opal_build = function() opal_build(x), opal_rtmb = function() opal_rtmb(x),
    opal_update = function() opal_update(x, metadata = list(label = "a")),
    opal_save = function() opal_save(x, file), opal_read = function() opal_read(file),
    opal_clear_cache = function() opal_clear_cache(),
    validate_opal_obj = function() validate_opal_obj(x, results = TRUE))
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
  # A setup, a summary and the gate's condition.
  expect_identical(reads, c(.opal_gate = "condition", opal_obj = "data",
                            print.opal_setup = "x", print.summary.opal_obj = "x"))
})
