# opal says when it changes a model (#379).

quiet <- function(x) suppressWarnings(suppressMessages(x))

# The value of `expr` and the text of each opal message it raised, by id.
with_messages <- function(expr) {
  found <- list()
  value <- withCallingHandlers(expr, message = function(m) {
    if (inherits(m, "opal_condition")) found[[m$id]] <<- c(found[[m$id]], conditionMessage(m))
    invokeRestart("muffleMessage")
  }, warning = function(w) invokeRestart("muffleWarning"))
  list(value = value, messages = found)
}

opaka_cfg <- function() {
  i <- opaka_quickstart_inputs()
  quiet(opal_from_legacy(i$data, list(first_year = 1949, dt = 1), i$parameters, i$map))
}

opaka_fit <- function() {
  quiet(opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")))
}

# A default-preset configuration: one fishery and its index, age-structured.
small_cfg <- function() {
  dat <- opal_data(
    catch = data.frame(fleet = "longline", year = 2001:2006, value = 100 + 1:6, units = "t"),
    indices = data.frame(index = "cpue", fleet = "longline", year = 2001:2006,
                         value = c(1.2, 1.1, 1, 1, 0.9, 0.8), sd_log = 0.2))
  bio <- biology(natural_mortality = 0.3, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = 0.1, maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 8)
  quiet(opal_config(dat, dt = 1, catch_method = "harvest_rate", biology = bio,
                    length_bins = c(start = 10, width = 5, count = 24)))
}

load_baseline_for_silent <- function() {
  env <- new.env()
  utils::data(list = c("opal_baseline_data", "opal_baseline_parameters", "opal_baseline_map"),
              package = "opal", envir = env)
  list(data = env$opal_baseline_data, parameters = env$opal_baseline_parameters,
       map = env$opal_baseline_map)
}

bias <- function(cfg, parameter) cfg$parameters$init[cfg$parameters$parameter == parameter]

test_that("init_from() names the parameters of the fit that have no row", {
  cfg <- opaka_cfg()
  fit <- opaka_fit()
  expect_null(with_messages(init_from(cfg, fit))$messages$init_from_no_rows)
  short <- cfg
  short$parameters <- cfg$parameters[!cfg$parameters$parameter %in%
    c("initial_deviation", "initial_bias_adjustment", "initial_f"), ]
  r <- with_messages(init_from(short, fit))
  text <- r$messages$init_from_no_rows
  expect_length(text, 1)
  expect_match(text, "log_init_F_f) of 'fleet_1'", fixed = TRUE)
  expect_match(text, "init_rdev_a), age classes 1-44", fixed = TRUE)
  # Nothing is added.
  expect_false(any(r$value$parameters$parameter %in% c("initial_f", "initial_deviation")))
  # The printed call runs, and nothing is then left out.
  run <- sub("^.*To keep them, run ", "", sub(" and then init_from\\(\\) again.*$", "", text))
  added <- list2env(list(cfg = r$value))
  quiet(eval(parse(text = run), added))
  expect_null(with_messages(init_from(added$cfg, fit))$messages$init_from_no_rows)
  # Values the model takes anyway without a row are not reported.
  values <- fit$fit$parameters
  values$log_init_F_f[] <- log(1e-8)
  values$init_rdev_a[] <- 0
  expect_null(with_messages(init_from(short, values))$messages$init_from_no_rows)
})

test_that("initial_state() writes a bias adjustment of 0 with deviations fixed at 0", {
  cfg <- small_cfg()
  zero <- quiet(initial_state(cfg, deviations = TRUE))
  expect_identical(bias(zero, "initial_bias_adjustment"), rep(0, 8))
  dev <- c(0.2, 0, -0.1, 0, 0, 0, 0, 0)
  some <- quiet(initial_state(cfg, deviations = dev))
  expect_identical(bias(some, "initial_bias_adjustment"), as.numeric(dev != 0))
})

test_that("recruitment() writes a bias adjustment of 0 with fixed deviations", {
  cfg <- quiet(parameter_values(small_cfg(), "recruitment_deviation", estimate = FALSE))
  cfg <- quiet(recruitment(cfg, deviations = "per_event", delay = c(0L, 1L), share = c(0.5, 0.5),
                           group = "all"))
  b <- bias(cfg, "recruitment_bias_adjustment")
  expect_true(length(b) > 6 && all(b == 0))
})

test_that("parameter_values() keeps the bias adjustment with the deviations", {
  cfg <- small_cfg()
  r <- with_messages(parameter_values(cfg, "recruitment_deviation", estimate = FALSE,
                                      index = 1:3))
  expect_identical(bias(r$value, "recruitment_bias_adjustment"), c(0, 0, 0, 1, 1, 1))
  expect_match(r$messages$verb_bias_adjustment, "3 recruitment deviation(s) to 0", fixed = TRUE)
  # Once: a second call changes nothing and says nothing.
  again <- with_messages(parameter_values(r$value, "recruitment_deviation", estimate = FALSE,
                                          index = 1:3))
  expect_null(again$messages$verb_bias_adjustment)
  freed <- with_messages(parameter_values(r$value, "recruitment_deviation", estimate = TRUE,
                                          index = 2:4))
  expect_identical(bias(freed$value, "recruitment_bias_adjustment"), c(0, 1, 1, 1, 1, 1))
  expect_match(freed$messages$verb_bias_adjustment, "2 recruitment deviation(s) to 1", fixed = TRUE)
  # Fixed at another value: the adjustment stays.
  other <- with_messages(parameter_values(cfg, "recruitment_deviation", init = 0.1,
                                          estimate = FALSE, index = 1))
  expect_identical(bias(other$value, "recruitment_bias_adjustment"), rep(1, 6))
  expect_null(other$messages$verb_bias_adjustment)
  # A ramp is not replaced when a deviation is freed.
  ramp <- quiet(parameter_values(r$value, "recruitment_bias_adjustment", init = 0.4, index = 1))
  ramp <- quiet(parameter_values(ramp, "recruitment_deviation", estimate = TRUE))
  expect_identical(bias(ramp, "recruitment_bias_adjustment"), c(0.4, 1, 1, 1, 1, 1))
})

test_that("opal_setup() says when deviations fixed at 0 keep a bias adjustment", {
  cfg <- quiet(initial_state(small_cfg(), deviations = TRUE))
  expect_null(with_messages(opal_setup(cfg))$messages$setup_bias_adjustment_fixed)
  cfg$parameters$init[cfg$parameters$parameter == "initial_bias_adjustment"] <- 1
  suppressMessages(expect_message(opal_setup(cfg), "fixed at 0",
                                  class = "opal_setup_bias_adjustment_fixed"))
  r <- with_messages(opal_setup(cfg))
  text <- r$messages$setup_bias_adjustment_fixed
  expect_length(text, 1)
  expect_match(text, "8 initial-age deviation(s)", fixed = TRUE)
  # Said, not changed.
  expect_identical(r$value$inputs$data$init_bias_adj_a, rep(1, 8))
  # The printed call runs and removes the message.
  fixed <- quiet(eval(parse(text = "parameter_values(cfg, \"initial_bias_adjustment\", init = 0, index = 1:8)")))
  expect_null(with_messages(opal_setup(fixed))$messages$setup_bias_adjustment_fixed)
})

test_that("a default prior moves with a new starting value, and another stays", {
  cfg <- small_cfg()
  prior <- function(cfg) {
    p <- cfg$parameters
    unlist(p[p$parameter == "catchability", c("prior_par1", "prior_par2")], use.names = FALSE)
  }
  old <- prior(cfg)
  r <- with_messages(parameter_values(cfg, "catchability", init = 3))
  expect_identical(prior(r$value), c(3, old[2]))
  text <- r$messages$verb_prior_moved
  expect_length(text, 1)
  # A second call moves it again.
  second <- with_messages(parameter_values(r$value, "catchability", init = 4))
  expect_identical(prior(second$value)[1], 4)
  # The printed call restores the old centre.
  call <- sub("\\.$", "", sub("^.*elsewhere: cfg <- ", "", sub("\n$", "", text)))
  restored <- quiet(eval(parse(text = call), list(cfg = r$value)))
  expect_equal(prior(restored), old)
  # The user's prior stays.
  own <- quiet(priors(cfg, "catchability", prior = "lognormal", par1 = 1, par2 = 0.5))
  moved <- with_messages(parameter_values(own, "catchability", init = 3))
  expect_identical(prior(moved$value), c(1, 0.5))
  expect_null(moved$messages$verb_prior_moved)
  # Same start: nothing to say.
  same <- with_messages(parameter_values(cfg, "catchability", init = old[1]))
  expect_null(same$messages$verb_prior_moved)
  # init_from() leaves priors: the rebuilt model has the fit's objective.
  from <- quiet(init_from(cfg, list(log_cpue_q = log(3))))
  expect_identical(prior(from), old)
})

test_that("imported priors do not move", {
  cfg <- opaka_cfg()
  cfg <- quiet(priors(cfg, "B0", prior = "lognormal", par1 = "init", par2 = 1))
  p <- cfg$parameters$prior_par1[cfg$parameters$parameter == "B0"]
  r <- with_messages(parameter_values(cfg, "B0", init = 2 * p))
  expect_identical(r$value$parameters$prior_par1[r$value$parameters$parameter == "B0"], p)
  expect_null(r$messages$verb_prior_moved)
})

test_that("a selectivity prior moves by its slot's rule", {
  cfg <- small_cfg()
  i <- cfg$parameters$parameter == "selectivity" & cfg$parameters$index == 1
  old <- cfg$parameters[i, ]
  skip_if(!nrow(old) || old$prior == "none", "no selectivity prior to move")
  r <- with_messages(parameter_values(cfg, "selectivity", slot = "l50", init = old$init + 5))
  new <- r$value$parameters[i, ]
  expect_identical(new$prior_par1, old$init + 5)
  expect_identical(new$prior_par2, old$prior_par2)
  expect_length(r$messages$verb_prior_moved, 1)
})

test_that("a bundled baseline model with another layout says the map is not used", {
  data <- load_baseline_for_silent()
  d <- data$data
  d$k_mult_ages <- 5L
  parameters <- data$parameters
  parameters$log_k_mult <- 0
  r <- with_messages(opal_build(opal_obj(d, parameters, model = "baseline")))
  text <- r$messages$obj_bundled_map_unused
  expect_length(text, 1)
  expect_match(text, "log_k_mult added", fixed = TRUE)
  opal_baseline_map <- data$map
  kept <- with_messages(opal_build(opal_obj(
    d, parameters, map = opal_baseline_map[intersect(names(opal_baseline_map), names(parameters))],
    model = "baseline")))
  expect_identical(sum(names(opal_rtmb(kept$value)$par) == "par_sel"), 21L)
  # The bundled layout is silent.
  bundled <- with_messages(opal_build(opal_obj(data$data, model = "baseline")))
  expect_null(bundled$messages$obj_bundled_map_unused)
})

test_that("init_from() takes the fit's bias adjustment with a fixed deviation", {
  cfg <- quiet(parameter_values(small_cfg(), "recruitment_deviation", estimate = FALSE))
  values <- list(rdev_y = c(0.3, 0, -0.2, 0, 0, 0))
  r <- with_messages(init_from(cfg, values))
  # A parameter list has no vector: the engine's default, 1.
  expect_identical(bias(r$value, "recruitment_bias_adjustment"), c(1, 0, 1, 0, 0, 0))
  expect_match(r$messages$verb_bias_adjustment, "of 2 recruitment deviation(s)", fixed = TRUE)
})

test_that("the printed initial_state() call keeps the initial F already there", {
  cfg <- quiet(initial_state(small_cfg(), "equilibrium", initial_f = 0.25))
  values <- list(init_rdev_a = rep(0.1, 8))
  r <- with_messages(init_from(cfg, values))
  text <- r$messages$init_from_no_rows
  expect_match(text, 'initial_state(cfg, method = "equilibrium", deviations = TRUE)', fixed = TRUE)
})
