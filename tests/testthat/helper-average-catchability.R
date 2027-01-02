# Models and helpers of test-average-catchability.R, -phases.R, -uses.R and -fleets.R (#444).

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
  d$indices <- rbind(transform(one, index = "a"),
                     transform(one[1:3, ], index = "b", value = value * 2),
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
# Two fleets with length samples, the Dirichlet-multinomial for "a" and the multinomial for "b", and
# random recruitment.
ac_by_fleet <- function(average) {
  set <- function(cfg, ...) s301_quiet(weights(cfg, "length_composition", ...))
  cfg <- set(s301_random(engine_config()), distribution = "multinomial")
  cfg <- set(cfg, target = "a", distribution = "dirichlet_multinomial")
  cfg <- s301_quiet(parameter_values(cfg, "length_comp_theta", target = "a", init = 2,
                                     estimate = TRUE))
  ac_set(s301_quiet(parameter_values(cfg, "catchability", estimate = TRUE)), average = average)
}
