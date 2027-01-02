# The default fecundity is the weight of the configuration as opal_setup() finds it (#435).

# Six ages and, with `count` 6, as many length bins: the default is then at age. The bins of 15
# cm from 10 cm on.
fec_config <- function(count = 6, ..., preset = "default", dt = 1, min_age = NULL) {
  bio <- utils::modifyList(
    list(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5)), list(...))
  bio["fecundity"] <- list(NULL)
  engine_config(do.call(engine_biology, bio), engine_data(compositions = FALSE), dt = dt,
                length_bins = c(start = 10, width = 90 / count, count = count), preset = preset,
                min_age = min_age)
}
fec_rows <- function(cfg) cfg$parameters[cfg$parameters$parameter == "fecundity", ]
# Fecundity as the new engine and as that of 0.2.0 get it.
fec_new <- function(cfg) {
  engine_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs$constants$fecundity
}
fec_old <- function(cfg) setup_quiet(cfg)$inputs$data$fecundity
# Fecundity divided by weight at age in the new engine, at the starting values.
fec_ratio <- function(cfg) {
  e <- engine_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
  b <- .opal_engine_curves(e$parameters, e)$biology[[1]]
  fecundity <- c(e$constants$fecundity)
  if (e$versions$basis[e$versions$quantity == "fecundity"] == "length") {
    key <- .opal_length_key(e$length_bins$lower, e$length_bins$upper, c(b$length), c(b$sd),
                            e$options$length_grid_tails)
    fecundity <- c(t(key) %*% fecundity)
  }
  fecundity / c(b$weight)
}
# Weight at age by hand: `a` L^`b` at the middles, over a normal distribution of length at age cut
# at 10 and 100 cm and rescaled (0.2.0's rule). The CV is that at age 1 below it and that at
# age 5 from there on; under the legacy preset (`held` FALSE) it is on a line everywhere.
fec_weight <- function(L1 = 30, L2 = 80, k = 0.3, a = 1e-5, b = 3, count = 6, age = 1:6,
                       held = TRUE) {
  mean <- L1 + (L2 - L1) * (1 - exp(-k * (age - 1))) / (1 - exp(-k * 4))
  cv <- 0.1 + 0.02 * (mean - L1) / (L2 - L1)
  if (held) cv <- ifelse(age < 1, 0.1, ifelse(age >= 5, 0.12, cv))
  sd <- mean * cv
  edges <- seq(10, 100, length.out = count + 1)
  mid <- edges[-1] - 45 / count
  vapply(age - min(age) + 1, function(i) {
    p <- diff(pnorm(edges, mean[i], sd[i]))
    sum(p * a * mid^b) / (sum(p) + 1e-12)
  }, 1)
}

test_that("the rows have no value, and both engines get the weight", {
  for (preset in c("default", "legacy")) {
    cfg <- fec_config(preset = preset)
    rows <- fec_rows(cfg)
    expect_identical(rows$init, rep(NA_real_, 6))
    expect_identical(unique(rows$origin), c(default = "default", legacy = "preset")[[preset]])
    expect_identical(cfg$versions$basis[cfg$versions$quantity == "fecundity"], "age")
    expect_equal(fec_new(cfg), fec_weight(held = preset == "default"), tolerance = 1e-10)
    expect_identical(fec_old(cfg), fec_new(cfg))
  }
  # At length with another number of bins.
  cfg <- fec_config(9)
  expect_identical(cfg$versions$basis[cfg$versions$quantity == "fecundity"], "length")
  expect_equal(fec_new(cfg), 1e-5 * seq(15, 95, by = 10)^3, tolerance = 1e-12)
  expect_identical(fec_old(cfg), fec_new(cfg))
  # The configuration that setup returns, and its object, keep the rows without a value.
  setup <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
  expect_identical(fec_rows(setup$config), fec_rows(cfg))
  expect_true(is.finite(engine_quiet(opal_build(opal_obj(setup)))$build$objective))
})

test_that("it follows a change of growth and of length-weight, by verb or in the table", {
  # Issue #435: growth_L2 from 80 to 90 left the old weight.
  changes <- list(list("growth_L2", 90), list("growth_k", 0.5), list("growth_L1", 35),
                  list("length_weight_a", 2e-5), list("length_weight_b", 2.8))
  hand <- list(fec_weight(L2 = 90), fec_weight(k = 0.5), fec_weight(L1 = 35),
               fec_weight(a = 2e-5), fec_weight(b = 2.8))
  cfg <- fec_config()
  for (i in seq_along(changes)) {
    name <- changes[[i]][[1]]
    verb <- engine_quiet(parameter_values(cfg, name, init = changes[[i]][[2]]))
    table <- cfg
    table$parameters$init[table$parameters$parameter == name] <- changes[[i]][[2]]
    for (new in list(verb, table)) {
      expect_equal(fec_new(new), hand[[i]], tolerance = 1e-10, label = name)
      expect_identical(fec_old(new), fec_new(new), label = name)
      expect_equal(fec_ratio(new), rep(1, 6), tolerance = 1e-10, label = name)
      expect_true(.opal_spawning_is_biomass(new))
    }
    expect_gt(max(abs(fec_new(verb) / fec_new(cfg) - 1)), 0.01)
  }
  # At length, where a change of length-weight was left behind as well.
  heavy <- engine_quiet(parameter_values(fec_config(9), "length_weight_a", init = 2e-5))
  expect_equal(fec_new(heavy), 2e-5 * seq(15, 95, by = 10)^3, tolerance = 1e-12)
  expect_equal(fec_ratio(heavy), rep(1, 6), tolerance = 1e-10)
})

test_that("it follows what else changes the weight at age", {
  cfg <- fec_config()
  before <- fec_new(cfg)
  changed <- list(
    tails = engine_quiet(setting(cfg, "length_grid_tails", "accumulate")),
    plus_group = engine_quiet(setting(cfg, "growth_plus_group", "ss3_approximation")),
    multipliers = engine_multipliers(cfg),
    cv = engine_quiet(parameter_values(cfg, "growth_cv_2", init = 0.3)),
    cessation = engine_quiet(form(cfg, "growth", form = "cessation")),
    sd = engine_quiet(form(cfg, "growth_variability", form = "sd")),
    age0_multipliers = engine_multipliers(
      fec_config(min_age = 0, growth = c(L1 = 45, L2 = 80, k = 0.3, A1 = 1, A2 = 5))),
    min_age = fec_config(min_age = 0, growth = c(L1 = 45, L2 = 80, k = 0.3, A1 = 1, A2 = 5)),
    quarters = fec_config(24, n_age = 24, dt = 0.25))
  for (name in names(changed)) {
    ratio <- fec_ratio(changed[[name]])
    expect_equal(ratio, rep(1, length(ratio)), tolerance = 1e-10, label = name)
    if (!name %in% c("quarters", "sd", "cessation")) {
      expect_gt(max(abs(fec_new(changed[[name]]) / before - 1)), 0.001, label = name)
    }
  }
  expect_length(fec_ratio(changed$quarters), 24)
  expect_equal(fec_new(changed$min_age), fec_weight(L1 = 45, age = 0:5), tolerance = 1e-10)
})

test_that("it follows the weight vector where one is given", {
  # At age, and at length.
  cfg <- fec_config(weight = data.frame(age = c(1, 6), value = c(1, 11)))
  expect_equal(fec_new(cfg), c(1, 3, 5, 7, 9, 11), tolerance = 1e-12)
  new <- engine_quiet(parameter_values(cfg, "weight", index = 6L, init = 20))
  expect_equal(fec_new(new), c(1, 3, 5, 7, 9, 20), tolerance = 1e-12)
  expect_equal(fec_ratio(new), rep(1, 6), tolerance = 1e-12)
  cfg <- fec_config(9, weight = data.frame(length = c(15, 95), value = c(1, 9)))
  expect_equal(fec_new(cfg), 1:9, tolerance = 1e-12)
  # The order of the rows of the tables does not matter.
  mixed <- new
  mixed$parameters <- mixed$parameters[rev(seq_len(nrow(mixed$parameters))), ]
  expect_equal(fec_new(mixed), c(1, 3, 5, 7, 9, 20), tolerance = 1e-12)
  # A weight at length averaged to a fecundity at age.
  part <- engine_quiet(setting(fec_config(), "length_grid_tails", "accumulate"))
  weight <- .opal_parameter_rows("weight", "weight", 1:6, 1, version = "base", index = 1:6)
  part$parameters <- rbind(part$parameters, weight)
  add <- function(table, ...) {
    row <- table[table$quantity == "length_weight", ]
    row$quantity <- "weight"
    row[names(list(...))] <- list(...)
    rbind(table, row)
  }
  part$versions <- add(part$versions, form = "vector", basis = "length")
  part$version_map <- add(part$version_map)
  expect_equal(fec_ratio(part), rep(1, 6), tolerance = 1e-12)
})

test_that("a fecundity that is given, edited or imported never changes", {
  change <- function(cfg) {
    cfg <- engine_quiet(parameter_values(cfg, "growth_L2", init = 90))
    cfg <- engine_quiet(parameter_values(cfg, "length_weight_a", init = 2e-5))
    engine_quiet(setting(cfg, "length_grid_tails", "accumulate"))
  }
  given <- fec_config()
  bio <- engine_biology(fecundity = data.frame(age = 1:6, value = 1:6),
                        growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5))
  given <- engine_config(bio, engine_data(compositions = FALSE),
                         length_bins = c(start = 10, width = 15, count = 6))
  verb <- engine_quiet(parameter_values(fec_config(), "fecundity", init = 1:6))
  table <- fec_config()
  table$parameters$init[table$parameters$parameter == "fecundity"] <- 1:6
  # The values of the default, given by the user.
  same <- engine_quiet(parameter_values(fec_config(), "fecundity", init = fec_weight()))
  for (cfg in list(given, verb, table)) {
    expect_equal(fec_new(change(cfg)), 1:6, tolerance = 1e-15)
    expect_false(.opal_spawning_is_biomass(cfg))
  }
  expect_identical(fec_new(change(same)), fec_weight())
  expect_false(.opal_spawning_is_biomass(same))
  # An import, also of the weight itself.
  source <- setup_quiet(fec_config(9, preset = "legacy"))$inputs
  import <- engine_quiet(opal_from_legacy(source$data, list(first_year = 2001, dt = 1),
                                          source$parameters, source$map))
  heavy <- engine_quiet(parameter_values(import, "length_weight_a", init = 2e-5))
  expect_identical(fec_old(heavy), source$data$fecundity)
  # Its numbers are the weight, so it is a biomass, until either changes.
  expect_true(.opal_spawning_is_biomass(import))
  expect_false(.opal_spawning_is_biomass(heavy))
  import$parameters$init[which(import$parameters$parameter == "fecundity")[2]] <- NA
  expect_s3_class(setup_error(import), "opal_setup_parameter_value")
})

test_that("a configuration with the numbers of an earlier version keeps them, and setup says so", {
  said <- function(cfg) {
    m <- setup_quiet(cfg)$messages
    trimws(m$text[m$id == "setup_fecundity_not_weight"])
  }
  for (preset in c("default", "legacy")) for (count in c(6, 9)) {
    old <- .opal_fill_default_fecundity(fec_config(count, preset = preset))
    expect_identical(fec_new(old), fec_new(fec_config(count, preset = preset)))
    expect_length(said(old), 0)
    heavy <- engine_quiet(parameter_values(old, "length_weight_a", init = 2e-5))
    expect_identical(fec_new(heavy), fec_new(old))
    expect_match(said(heavy), sprintf("values of origin \"%s\" that are not the weight",
                                      c(default = "default", legacy = "preset")[[preset]]),
                 fixed = TRUE)
    # Both ways out of the message, as it gives them.
    calls <- regmatches(said(heavy), gregexpr(
      "cfg <- parameter_values\\([^)]*\\)|cfg\\$parameters\\$origin\\[[^]]*\\] <- \"user\"",
      said(heavy)))[[1]]
    expect_length(calls, 2)
    run <- function(call) {
      cfg <- heavy
      eval(parse(text = call))
      cfg
    }
    expect_length(said(run(calls[1])), 0)
    expect_equal(fec_ratio(run(calls[1])), rep(1, 6), tolerance = 1e-10)
    expect_length(said(run(calls[2])), 0)
    expect_identical(fec_new(run(calls[2])), fec_new(old))
  }
  expect_message(suppressWarnings(opal_setup(heavy)), "spawning output is not mature biomass",
                 class = "opal_setup_fecundity_not_weight")
  # At age a change of growth, and of a setting, does it too.
  old <- .opal_fill_default_fecundity(fec_config())
  expect_length(said(engine_quiet(parameter_values(old, "growth_L2", init = 90))), 1)
  # Not for values given, nor where a spawning potential replaces fecundity.
  given <- engine_quiet(parameter_values(fec_config(), "fecundity", init = 1:6))
  potential <- fec_config(spawning_potential = data.frame(age = 1:6, value = 1:6))
  for (cfg in list(given, potential)) expect_length(said(cfg), 0)
})

test_that("print() and summary() say what the default is made from", {
  shown <- function(cfg) {
    line <- function(x) grep("^Fecundity: ", capture.output(print(x)), value = TRUE)
    expect_identical(line(cfg), line(summary(cfg)))
    line(cfg)
  }
  start <- "Fecundity: the weight of the fish, calculated by opal_setup() from "
  expect_identical(shown(fec_config()), paste0(start, "length-weight at the starting growth"))
  expect_identical(shown(fec_config(9)), paste0(start, "length-weight"))
  expect_identical(shown(fec_config(weight = data.frame(age = 1:6, value = 1:6))),
                   paste0(start, "the weight vector"))
  expect_length(shown(engine_quiet(parameter_values(fec_config(), "fecundity", init = 1:6))), 0)
  expect_length(shown(engine_config(data = engine_data(compositions = FALSE))), 0)
})

test_that("NA over a value of the user is an error, and the verbs leave the default one", {
  cfg <- engine_quiet(parameter_values(fec_config(), "fecundity", init = 1:6))
  cfg$parameters$init[which(cfg$parameters$parameter == "fecundity")[3]] <- NA
  expect_match(conditionMessage(setup_error(cfg)), "missing (init NA)", fixed = TRUE)
  # The verb restores the default, in part too, under both presets, but not in an import.
  for (preset in c("default", "legacy")) {
    given <- engine_quiet(parameter_values(fec_config(preset = preset), "fecundity", init = 1:6))
    back <- engine_quiet(parameter_values(given, "fecundity", init = NA))
    expect_identical(fec_rows(back), fec_rows(fec_config(preset = preset)))
    expect_identical(parameter_values(given, "fecundity", init = rep(NA, 6)), back)
    expect_error(parameter_values(given, "fecundity", init = NaN), "finite number")
    one <- engine_quiet(parameter_values(given, "fecundity", index = 2L, init = NA))
    expect_equal(fec_new(one), c(1, fec_weight()[2], 3:6), tolerance = 1e-10)
  }
  given$legacy <- list()
  expect_error(parameter_values(given, "fecundity", init = NA), "finite number")
  expect_error(parameter_values(fec_config(), "maturity", init = NA), "finite number")
  # A verb that writes no value of fecundity.
  bounds <- engine_quiet(parameter_values(fec_config(), "fecundity", lower = 0))
  expect_equal(fec_new(bounds), fec_weight(), tolerance = 1e-10)
  expect_identical(unique(fec_rows(bounds)$origin), "default")
  part <- engine_quiet(parameter_values(fec_config(), "fecundity", index = 2L, init = 3))
  expect_identical(fec_rows(part)$origin, c("default", "user", rep("default", 4)))
})

test_that("a fit's values go to a configuration with the default, and stored objects keep it", {
  cfg <- fec_config()
  x <- engine_quiet(opal_build(opal_obj(opal_setup(cfg, engine = "event_walk"))))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  y <- engine_quiet(opal_read(file))
  expect_identical(fec_rows(y$config)$init, rep(NA_real_, 6))
  expect_identical(opal_rtmb(y)$fn(), opal_rtmb(x)$fn())
  changed <- engine_quiet(parameter_values(y$config, "growth_L2", init = 90))
  expect_equal(fec_new(changed), fec_weight(L2 = 90), tolerance = 1e-10)
  source <- setup_quiet(cfg)$inputs$parameters
  source$log_B0 <- source$log_B0 + 0.1
  from <- engine_quiet(init_from(cfg, source))
  expect_identical(fec_rows(from), fec_rows(cfg))
  b0 <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "B0"]
  expect_equal(b0(from) / b0(cfg), exp(0.1), tolerance = 1e-10)
})

test_that("values for some elements: the others stay the weight, and setup says which", {
  cfg <- engine_quiet(parameter_values(fec_config(), "fecundity", index = 1L, init = 0))
  cfg <- engine_quiet(parameter_values(cfg, "growth_L2", init = 90))
  expect_equal(fec_new(cfg), c(0, fec_weight(L2 = 90)[-1]), tolerance = 1e-10)
  expect_false(.opal_spawning_is_biomass(cfg))
  expect_message(suppressWarnings(opal_setup(cfg)), paste(
    "Fecundity version 'base' has no value (init NA) at age class 2, 3, 4, 5 and 6: the weight of",
    "the fish is used there."), fixed = TRUE, class = "opal_setup_fecundity_part_default")
  said <- function(cfg) setup_quiet(cfg)$messages$id
  expect_false("setup_fecundity_part_default" %in% said(fec_config()))
  # NaN is a mistake, not the default.
  bad <- fec_config()
  bad$parameters$init[bad$parameters$parameter == "fecundity"] <- NaN
  expect_s3_class(setup_error(bad), "opal_setup_parameter_value")
  # As a missing value of another quantity.
  bad <- fec_config()
  bad$parameters$init[bad$parameters$parameter == "maturity"][2] <- NA
  expect_match(conditionMessage(setup_error(bad)), "missing (init NA)", fixed = TRUE)
})

test_that("setup says when fecundity is the weight, also after an edit that did nothing", {
  text <- function(cfg) {
    m <- setup_quiet(cfg)$messages
    trimws(paste(m$text[m$id == "setup_defaults"], collapse = " "))
  }
  said <- paste("Fecundity is the weight of the fish, calculated by opal_setup() from length-weight at",
                "the starting growth; its rows in cfg$parameters have no value (init NA).")
  cfg <- fec_config()
  rows <- cfg$parameters$parameter == "fecundity"
  expect_match(text(cfg), said, fixed = TRUE)
  expect_match(text(cfg), "Estimated parameters starting from", fixed = TRUE)
  # Twice no value is no value.
  scaled <- cfg
  scaled$parameters$init[rows] <- 2 * scaled$parameters$init[rows]
  expect_match(text(scaled), said, fixed = TRUE)
  # Also in a model that estimates none of opal's defaults.
  fixed <- cfg
  fixed$parameters$origin[fixed$parameters$estimate] <- "user"
  expect_identical(text(fixed), said)
  # Not with values, some values (another message) or a spawning potential.
  given <- engine_quiet(parameter_values(cfg, "fecundity", init = 1:6))
  part <- engine_quiet(parameter_values(cfg, "fecundity", index = 1L, init = 0))
  potential <- fec_config(spawning_potential = data.frame(age = 1:6, value = 1:6))
  potential$parameters$init[potential$parameters$parameter == "fecundity"] <- NA
  for (other in list(given, part, potential)) {
    expect_no_match(text(other), "Fecundity is the weight", fixed = TRUE)
  }
})

test_that("setup stops where the weight cannot be calculated, and its advice works", {
  # A weight at age given afterwards says nothing on the weight at length.
  cfg <- fec_config(9)
  add <- function(table, ...) {
    row <- table[table$quantity == "length_weight", ][1, ]
    row$quantity <- "weight"
    row[names(list(...))] <- list(...)
    rbind(table, row)
  }
  cfg$versions <- add(cfg$versions, form = "vector", basis = "age")
  cfg$version_map <- add(cfg$version_map)
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "weight", "weight", 1:6, 1, version = "base", index = 1:6))
  for (engine in c("0.2.0", "event_walk")) {
    expect_error(engine_quiet(opal_setup(cfg, engine = engine)), paste(
      "Fecundity version 'base' has no values (init NA), which stands for the weight of the fish,",
      "but the weight cannot be calculated: that needs one length_weight (or a weight, not at age",
      "when fecundity is at length) for the whole population and every step, and for a fecundity",
      "at age also one growth and growth_variability. Give the fecundity, one value per length bin: parameter_values(cfg, \"fecundity\", version =",
      "\"base\", init = )."), fixed = TRUE, class = "opal_setup_default_fecundity")
  }
  cfg <- engine_quiet(parameter_values(cfg, "fecundity", version = "base", init = 1:9))
  expect_equal(fec_new(cfg), 1:9, tolerance = 1e-15)
})

test_that("several versions of growth or length-weight are not mixed up", {
  # opal_setup() refuses them until a later stage; the engine's inputs exist already.
  inputs <- function(cfg) engine_quiet(.opal_engine_inputs(cfg))$constants$fecundity
  cfg <- engine_late("length_weight", c(2e-5, 3), cfg = fec_config())
  expect_error(inputs(cfg), "parameter_values(cfg, \"fecundity\", version = \"base\", init = )",
               fixed = TRUE, class = "opal_setup_default_fecundity")
  # A second growth matters for a fecundity at age only.
  second <- function(cfg) engine_late("growth", c(30, 90, 0.3, 1, 5), cfg = cfg)
  expect_error(inputs(second(fec_config())), "also one growth and growth_variability",
               class = "opal_setup_default_fecundity")
  expect_error(inputs(engine_late("growth_variability", c(0.2, 0.2), cfg = fec_config())),
               "also one growth and growth_variability",
               class = "opal_setup_default_fecundity")
  expect_equal(inputs(second(fec_config(9))), 1e-5 * seq(15, 95, by = 10)^3, tolerance = 1e-12)
  # A version that nothing uses does not count, nor do fecundities that nothing uses.
  # Here the weight is at age, and an unused fecundity at length could not be calculated.
  unused <- engine_late("fecundity", rep(NA_real_, 6), cfg = fec_config(
    weight = data.frame(age = c(1, 6), value = c(1, 11))))
  unused$versions$basis[unused$versions$version == "late"] <- "length"
  unused$version_map <- unused$version_map[!unused$version_map$version %in% "late", ]
  expect_equal(fec_new(unused), c(1, 3, 5, 7, 9, 11), tolerance = 1e-12)
  for (cfg in list(cfg, second(fec_config()))) {
    cfg$version_map <- cfg$version_map[!cfg$version_map$version %in% "late", ]
    expect_equal(fec_new(cfg), fec_weight(), tolerance = 1e-10)
  }
})

test_that("a copy of the default is the default", {
  cfg <- fec_config()
  same <- engine_quiet(form(cfg, "fecundity", form = "vector"))
  expect_equal(fec_new(same), fec_weight(), tolerance = 1e-10)
  copy <- .opal_copy_version(cfg, "fecundity", "base", "other")
  copy$version_map$version[copy$version_map$quantity == "fecundity"] <- "other"
  expect_equal(fec_new(copy), fec_weight(), tolerance = 1e-10)
  expect_true(.opal_spawning_is_biomass(copy))
})

test_that("B0 has the biomass unit under both presets, and not without the default", {
  unit <- function(cfg) setup_quiet(cfg)$names$b0_unit
  for (preset in c("default", "legacy")) {
    expect_identical(unit(fec_config(preset = preset)), "t")
    expect_identical(unit(.opal_fill_default_fecundity(fec_config(preset = preset))), "t")
    expect_null(unit(engine_quiet(parameter_values(fec_config(preset = preset), "fecundity",
                                                   init = 1:6))))
  }
  # Under the legacy preset, so do the estimates of the new engine.
  cfg <- fec_config(preset = "legacy")
  b0 <- cfg$parameters[cfg$parameters$parameter == "B0", , drop = FALSE]
  expect_identical(.opal_row_elements(b0, cfg)$unit, "t")
})

test_that("the start of B0 reads the default", {
  # Unfished numbers at M = 0.2 with a plus group; mature from age 2 to 4.
  n <- exp(-0.2 * 0:5) / c(1, 1, 1, 1, 1, 1 - exp(-0.2))
  mature <- 1 / (1 + 19^(-(1:6 - 2) / 2))
  expect_equal(.opal_per_recruit(fec_config())$spawning, sum(n * mature * fec_weight()),
               tolerance = 1e-10)
  b0 <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "B0"]
  expect_gt(b0(fec_config()), 1)
})

test_that("in months the default is the weight of every class", {
  # The case of Gemini's review: seven classes and bins, L2 at 7 / 12 years, which is a little
  # more than 7 steps of 1 / 12. The oldest class had 8.0 in place of 14.5.
  bio <- engine_biology(fecundity = NULL, n_age = 7, growth_cv = c(0.05, 0.3),
                        growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1 / 12, A2 = 7 / 12),
                        maturity = c(age_50 = 3 / 12, age_95 = 5 / 12))
  for (min_age in c(0, 1 / 12)) for (plus in c("none", "ss3_approximation")) {
    cfg <- engine_config(bio, engine_data(compositions = FALSE), dt = 1 / 12, min_age = min_age,
                         length_bins = c(start = 0, width = 20, count = 7))
    expect_identical(cfg$versions$basis[cfg$versions$quantity == "fecundity"], "age")
    cfg <- engine_quiet(setting(cfg, "growth_plus_group", plus))
    ratio <- fec_ratio(cfg)
    expect_length(ratio, 7)
    expect_equal(ratio, rep(1, 7), tolerance = 1e-10)
  }
  expect_equal(fec_new(cfg)[7], 14.50020, tolerance = 1e-6)
})

test_that("values and NA in one call", {
  cfg <- engine_quiet(parameter_values(fec_config(), "fecundity", init = c(0, rep(NA, 5))))
  expect_equal(fec_new(cfg), c(0, fec_weight()[-1]), tolerance = 1e-10)
  expect_identical(fec_rows(cfg)$origin, c("user", rep("default", 5)))
  for (bad in list(c(0, NaN, rep(NA, 4)), c(Inf, rep(NA, 5)), c(0, NA), "a", TRUE)) {
    expect_error(parameter_values(fec_config(), "fecundity", init = bad), "finite number")
  }
})

test_that("rows of a quantity that no version_map row uses do not count", {
  cfg <- fec_config()
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "spawning_potential", "spawning_potential", 1:6, 1, version = "base", index = 1:6))
  expect_length(.opal_rows_in_use(cfg, "spawning_potential"), 0)
  expect_true(.opal_spawning_is_biomass(cfg))
  expect_output(print(cfg), "Fecundity: the weight of the fish", fixed = TRUE)
  # A parameter without versions is in use.
  expect_gt(length(.opal_rows_in_use(cfg, "recruitment_deviation")), 0)
})
