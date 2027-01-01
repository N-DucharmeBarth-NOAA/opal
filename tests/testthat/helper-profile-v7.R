# Models and calls for the tests of profiles on the new engine (test-profile-*v7.R).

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
