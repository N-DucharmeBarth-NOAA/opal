# Topic 12: the gate (design section 3).

# The two tables of the design. A row that moves (#302 to #312) moves here.
s301_works <- c(
  "opal_build", "opal_rtmb", "opal_update", "opal_save", "opal_read", "opal_clear_cache",
  "validate_opal_obj",
  "opal_fit", "opal_attach_fit", "opal_phases", "opal_phase_records", "opal_check",
  "opal_diagnose", "opal_report", "opal_derived", "get_bounds", "check_estimability",
  "opal_parameter_names", "opal_estimates", "opal_data_weights", "opal_compare", "init_from",
  "opal_profile", "plot_opal_profile", "opal_jitter", "opal_multistart", "opal_grid",
  "opal_grid_mcmc", "opal_grid_draws", "opal_mcmc", "opal_attach_mcmc", "opal_posterior",
  "get_composition_fit", "get_index_fit", "get_mean_size_fit", "plot_composition", "plot_cpue",
  "plot_mean_size", "opal_osa", "plot_osa_residuals", "plot_osa_sdnr",
  "get_ssb", "get_numbers", "get_catch", "get_f", "get_recruitment",
  "get_selectivity", "plot_biomass_spawning", "plot_catch", "plot_hrate", "plot_initial_numbers",
  "plot_natural_mortality", "plot_recruitment", "get_recruitment_trend",
  "plot_recruitment_trend", "opal_fit_summary", "opal_par_index",
  "plot_prior_posterior", "opal_msy")

s301_refused <- c(
  "opal_catchability",
  "opal_project", "project_dynamics", "project_rec_devs", "project_selectivity",
  "get_cor_pairs",
  "opal_bias_adjust", "opal_tune_sigma_r", "methot_taylor_ramp",
  "opal_set_prior_lambda", "opal_from_fit", "opal_as_tmbfit")

# Functions for the class `opal_fit` of 0.2.0. The table names the class only (README, point 9).
s301_old_class <- c(
  "opal_fit_compatibility", "opal_fit_object", "opal_fit_report", "rebuild_opal_object",
  "save_opal_fit", "read_opal_fit", "update_opal_fit", "validate_opal_fit")

# Exports that take neither an object nor its runtime.
s301_no_object <- c(
  # Data, configuration and verbs.
  "opal_data", "opal_units", "opal_config", "opal_setup", "opal_obj", "opal_from_legacy", "biology",
  "form", "initial_state", "move", "parameter_values", "partition", "priors", "process_error",
  "recruitment", "setting", "spawning", "timing", "vary", "by_blocks", "by_devs", "by_mirror",
  "by_partitions", "by_seasons",
  # Functions of 0.2.0's model on numbers and lists.
  "cmb", "convert_rtmb_selex_to_ss3", "convert_ss3_selex_to_rtmb", "do_dynamics",
  "double_richards_natural", "evaluate_priors", "get_bias_adj_vector", "get_cpue_like", "get_data",
  "get_growth", "get_harvest_rate", "get_initial_numbers", "get_lambdas", "get_length_like",
  "get_map", "get_maturity_at_age", "get_parameters", "get_pla", "get_priors",
  "get_recruitment_prior", "get_sd_at_age", "get_weight_at_length",
  "get_weight_like", "opal_model", "opal_globals", "posfun", "prep_lf_data", "prep_wf_data",
  "rebin_counts", "rebin_matrix", "resolve_bio_vector", "sel_double_normal",
  "sel_double_richards", "sel_length", "sel_logistic", "check_bounds",
  "opaka_quickstart_inputs", "opal_example_inputs")

test_that("every export has a place in the two tables, or takes no object (section 3)", {
  exports <- getNamespaceExports("opal")
  known <- c(s301_works, s301_refused, s301_old_class, s301_no_object)
  # A new function that takes an object has to be put into one of the tables.
  expect_identical(sort(setdiff(exports, known)), character())
  expect_identical(anyDuplicated(known), 0L)
})
