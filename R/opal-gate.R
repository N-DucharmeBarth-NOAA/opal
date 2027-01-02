# Objects of both engines side by side (#301) -------------------------------------------
#
# dev/ENGINE-SPEC.md sections 2 and 11. opal has two engines until #309: "0.2.0"
# (opal_model(), contract v6) and "event_walk" (R/engine-*.R, contract v7). A function that
# still reads the data or the report of 0.2.0's engine cannot take an object of the new one.
# The table below says which functions can, and .opal_gate() stops the others.

.opal_engine_names <- c("0.2.0", "event_walk")
.opal_engine_scientific_version <- "opal_model_contract_v7"

# Whether `x` is an object of the new engine: of contract v7, or a later one that this version
# of opal cannot run. The contract says so and nothing else does, never an element that is
# there or missing.
.opal_is_v7 <- function(x) {
  model <- if (is.list(x)) x[["model"]]
  contract <- if (is.list(model)) model[["scientific_version"]]
  is.character(contract) && length(contract) == 1L &&
    grepl("^opal_model_contract_v([7-9]|[1-9][0-9]+)$", contract)
}

.opal_engine_of <- function(x) .opal_engine_names[1L + .opal_is_v7(x)]

# `x$data`, the data list of 0.2.0's engine. An object of the new engine has none: read as
# NULL it would give missing warnings and wrong names, so this stops instead. Every reader of
# an object's data goes through here (a test looks for others).
.opal_data_of <- function(x) {
  if (.opal_is_v7(x)) {
    stop("internal: an object of the new engine (contract v7) has no `data`.", call. = FALSE)
  }
  x$data
}

# The gate ------------------------------------------------------------------------------

# Every exported function that takes an object, or the runtime of one, and what it does with
# one of the new engine:
# * "works";
# * the part of #301, or the issue, that moves it; until then .opal_gate() stops it;
# * "never": it belongs to 0.2.0's objects and goes with them (#309).
# To move a function, change its row here and take .opal_gate() out of it.
.opal_engine_functions <- c(
  opal_build = "works", opal_rtmb = "works", opal_update = "works", opal_save = "works",
  opal_read = "works", opal_clear_cache = "works", validate_opal_obj = "works",

  opal_fit = "works", opal_attach_fit = "works", opal_phases = "works",
  opal_phase_records = "works", opal_check = "works", opal_diagnose = "works",
  opal_report = "works", opal_derived = "works", get_bounds = "works",
  check_estimability = "works",

  opal_parameter_names = "works", opal_estimates = "works", opal_fit_summary = "works", opal_data_weights = "works", opal_compare = "works",
  init_from = "works",

  get_composition_fit = "works", get_index_fit = "works",
  get_mean_size_fit = "works", plot_mean_size = "works",
  get_recruitment_trend = "works", plot_recruitment_trend = "works",
  get_ssb = "works", get_numbers = "works", get_catch = "works", get_f = "works",
  get_recruitment = "works", get_selectivity = "works",

  opal_profile = "works", plot_opal_profile = "works", opal_jitter = "works",
  opal_multistart = "works", opal_grid = "works", opal_grid_mcmc = "works",
  opal_grid_draws = "works", opal_mcmc = "works", opal_attach_mcmc = "works",

  opal_catchability = "works", opal_posterior = "works",
  opal_project = "#310", project_dynamics = "#310", project_rec_devs = "#310",
  project_selectivity = "#310",
  get_cor_pairs = "#310", opal_par_index = "works",
  plot_biomass_spawning = "works", plot_catch = "works", plot_cpue = "works",
  plot_hrate = "works", plot_initial_numbers = "works", plot_natural_mortality = "works",
  plot_recruitment = "works",
  opal_osa = "works", plot_osa_residuals = "works", plot_osa_sdnr = "works", opal_msy = "works",
  plot_composition = "works", plot_prior_posterior = "works",
  opal_bias_adjust = "works", methot_taylor_ramp = "works", opal_tune_sigma_r = "works",

  opal_set_prior_lambda = "never", opal_from_fit = "never", opal_as_tmbfit = "never",
  opal_fit_compatibility = "never", opal_fit_object = "never", opal_fit_report = "never",
  rebuild_opal_object = "never", save_opal_fit = "never", update_opal_fit = "never",
  validate_opal_fit = "never", read_opal_fit = "never")

# Stops the exported function `fn` when one of `objects` belongs to the new engine and `fn`
# does not work on it. `objects` is a list of the arguments of `fn` that can be an object, a
# runtime or a list of them; a list, because names that a user gave them (labels of models)
# could else be taken for arguments of this function. It is the first thing that `fn` does.
.opal_gate <- function(fn, objects) {
  if (.opal_engine_functions[[fn]] == "works") return(invisible())
  new <- .opal_find_new_engine(objects)
  if (!length(new)) return(invisible())
  for (x in new) .opal_refuse_point(x)
  .opal_gate_stop(fn, .opal_gate_text(fn, new))
}

.opal_gate_stop <- function(fn, text) {
  condition <- .opal_condition("engine_unsupported", text)
  condition$fn <- fn
  condition$engine <- "event_walk"
  stop(condition)
}

# The form opal_fit(data, obj, opt) makes a fit of the class of 0.2.0, with a data list. With a
# runtime of the new engine it would call that engine's numbers a fit of 0.2.0.
.opal_refuse_new_runtime <- function(runtime) {
  if (!.opal_is_new_runtime(runtime)) return(invisible())
  .opal_gate_stop("opal_fit", paste(
    "opal_fit(data, obj, opt) is only for models set up with engine = \"0.2.0\"; this runtime is",
    "of engine = \"event_walk\". Use opal_fit(x) with the object, or opal_attach_fit(x, opt) for",
    "an optimum that another program found."))
}

#' Generics of R that opal has no method for yet
#'
#' `plot()`, `fitted()` and `residuals()` of an `opal_obj` stop with an error that
#' names what there is. Without these methods `plot()` would give an error of
#' base R, and the other two `NULL`.
#' @param x,object An `opal_obj`.
#' @param ... Not used.
#' @return Nothing: an error of class `opal_engine_unsupported` for an object of the
#'   new engine (`opal_setup(engine = "event_walk")`), and of class
#'   `opal_no_method` for one of the engine of opal 0.2.0.
#' @name opal_generics
#' @importFrom stats fitted residuals
#' @keywords internal
NULL

#' @rdname opal_generics
#' @export
plot.opal_obj <- function(x, ...) {
  .opal_no_generic(x, "plot", "#311", "a plot of a whole model",
                   "plot_biomass_spawning(x), plot_cpue(x), plot_catch(x) or plot_composition(x)")
}

#' @rdname opal_generics
#' @export
fitted.opal_obj <- function(object, ...) {
  .opal_no_generic(object, "fitted", "#311", "the fitted values of all data in one",
                   "opal_report(x), or plot_cpue(x) and plot_composition(x)")
}

#' @rdname opal_generics
#' @export
residuals.opal_obj <- function(object, ...) {
  .opal_no_generic(object, "residuals", "#312", "the residuals of all data in one",
                   "opal_osa(x)")
}

.opal_no_generic <- function(x, fn, issue, what, old) {
  if (!.opal_is_v7(x)) {
    .opal_abort("no_method", sprintf("%s(): opal does not give %s. Use %s.", fn, what, old))
  }
  .opal_gate_stop(fn, sprintf(paste(
    "%s() does not work on objects of the new engine yet (%s). This one was set up with",
    "engine = \"event_walk\". For now opal_derived(x, \"outputs\") gives biomass and depletion as a",
    "table, and opal_report(x)$objective_terms the terms of the objective."), fn, issue))
}

# What the user is told, with advice that works for `objects`, those of the new engine.
.opal_gate_text <- function(fn, objects) {
  if (.opal_engine_functions[[fn]] == "never") {
    return(paste(sprintf(paste(
      "%s() is only for models set up with engine = \"0.2.0\"; this one was set up with",
      "engine = \"event_walk\"."), fn), .opal_gate_instead(fn, objects)))
  }
  text <- sprintf(paste("%s() does not work on objects of the new engine yet. This one was set",
                        "up with engine = \"event_walk\"."), fn)
  runs <- .opal_old_engine_runs(objects)
  paste(c(text, if (is.na(runs)) {
    sprintf(paste("If the engine of opal 0.2.0 can run the model, %s() works on it when it is",
                  "set up with opal_setup(cfg, engine = \"0.2.0\")."), fn)
  } else if (runs) {
    sprintf("To use %s(), set the model up with opal_setup(cfg, engine = \"0.2.0\").", fn)
  } else {
    paste("The engine of opal 0.2.0 cannot run this model, so", paste0(fn, "()"),
          "has to wait for a later version of opal.")
  }, if (!isFALSE(runs)) .opal_gate_differs(objects)), collapse = " ")
}

# What to know of the advice to use the engine of 0.2.0: under the default preset its rules are
# others than those of the new engine, and it takes the default rows of `outputs` only. NULL when
# there is nothing.
.opal_gate_differs <- function(objects) {
  configs <- lapply(objects[vapply(objects, .opal_is_v7, TRUE)], `[[`, "config")
  any_is <- function(f) any(vapply(configs, f, TRUE))
  c(if (!length(configs) ||
        any_is(function(cfg) !identical(.opal_setting(cfg, "preset"), "legacy"))) {
      "That is another model, with other rules (see ?opal_setup), so its results differ."
    },
    if (any_is(function(cfg) !.opal_outputs_are_default(cfg$outputs))) {
      "It takes only the default rows of cfg$outputs."
    })
}

# What does the same as `fn` for an object of the new engine, which `fn` never works on.
.opal_gate_instead <- function(fn, objects) {
  switch(fn,
    opal_set_prior_lambda = paste(
      "Give the weight in its configuration, for one prior with priors(cfg, ..., lambda = ) or",
      "for all with weights(cfg, \"prior\", lambda = ), and make a new object of it."),
    opal_as_tmbfit = paste0(
      if (is.null(objects[[1L]][["mcmc"]])) "Sample the model first, x <- opal_mcmc(x). ",
      "Give it the draws alone: opal_as_tmbfit(x$mcmc)."),
    "Read and save it with opal_read() and opal_save().")
}

# Whether the engine of 0.2.0 can run the models of all `objects`, those of the new engine: FALSE
# when it cannot run one of them, and NA when that is not known. What its adapter refuses is
# only known by trying, which can take seconds. So no more than `most` different configurations
# are tried, none after the first that is refused. A runtime has no configuration to try.
.opal_old_engine_runs <- function(objects, most = 3L) {
  known <- vapply(objects, .opal_is_v7, TRUE)
  configs <- lapply(objects[known], `[[`, "config")
  # Quick, so asked of all.
  for (cfg in configs) if (length(.opal_adapter_limits(cfg))) return(FALSE)
  tried <- list()
  for (cfg in configs) {
    if (any(vapply(tried, identical, TRUE, cfg))) next
    if (length(tried) == most) return(NA)
    if (is.null(.opal_informing(suppressMessages(.opal_adapter(cfg))))) return(FALSE)
    tried <- c(tried, list(cfg))
  }
  if (all(known)) TRUE else NA
}

# The objects of the new engine and their runtimes in `x`, a list of them: `x` itself, or what
# it holds at any depth. Of opal's own objects and tables only the outside is looked at, and
# never the inside of an environment.
.opal_find_new_engine <- function(x) {
  if (!is.list(x)) return(list())
  # Without its class: some classes made of lists have a `[[` that stops at a name.
  parts <- unclass(x)
  if (.opal_is_v7(parts) || .opal_is_new_runtime(parts)) return(list(x))
  closed <- c("opal_obj", "opal_fit", "opal_config", "opal_setup", "opal_data", "data.frame")
  if (inherits(x, closed)) return(list())
  found <- lapply(unname(parts[vapply(parts, is.list, TRUE)]), .opal_find_new_engine)
  do.call(c, c(list(list()), found))
}

# The mark of a runtime of the new engine. It is in the environment that RTMB's functions of
# one tape share, so every copy of the list of these functions has it.
.opal_mark_new_runtime <- function(runtime) {
  runtime$env$opal_engine <- "event_walk"
  runtime
}

.opal_is_new_runtime <- function(x) {
  env <- if (is.list(x)) x[["env"]]
  is.environment(env) && identical(env[["opal_engine"]], "event_walk")
}
