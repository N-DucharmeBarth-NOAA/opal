# The first age class can be age 0 (#360; dev/ENGINE-SPEC.md R43).

test_that("min_age is 0 or one step", {
  first <- function(..., bio = age0_biology()) {
    .opal_setting(engine_config(bio, age0_data(), ...), "min_age")
  }
  expect_identical(first(), 1)
  expect_identical(first(min_age = 0), 0)
  expect_identical(first(min_age = 0L), 0)
  expect_identical(first(min_age = 1), 1)
  monthly <- age0_biology(dt = 1 / 12)
  expect_identical(first(bio = monthly, dt = 1 / 12), 1 / 12)
  # As a user writes it: the setting is dt itself.
  expect_identical(first(bio = monthly, dt = 1 / 12, min_age = 0.0833333333), 1 / 12)
  for (bad in list(0.5, 2, -1, NA_real_, Inf, "0", c(0, 1), numeric(), TRUE)) {
    expect_error(first(min_age = bad), "must be 0 or one step (1).", fixed = TRUE,
                 class = "opal_config_min_age")
  }
  expect_error(first(bio = monthly, dt = 0.25, min_age = 1), "one step (0.25)", fixed = TRUE)
  expect_error(setting(engine_config(), "min_age", 0),
               "rebuild the configuration with opal_config(min_age = )", fixed = TRUE)
})

# The test that decides: the same model with every age one step higher.
for (dt in c(1, 0.25)) for (form in c("von_bertalanffy", "richards")) {
  test_that(sprintf("ages shifted by hand give the same inputs: %s, dt %g", form, dt), {
    for (variability in c("cv", "sd")) {
      zero <- age0_config(0, dt, form, variability = variability)
      step <- age0_config(dt, dt, form, variability = variability)
      expect_equal(age0_inputs(zero), age0_inputs(step), tolerance = 1e-12)
      expect_equal(age0_curves(zero), age0_curves(step), tolerance = 1e-12)
      e <- engine_quiet(.opal_engine_inputs(zero))
      expect_identical(c(e$options$first_age, e$options$first_growth_age), c(0, 0))
      expect_equal(c(e$constants$A1, e$constants$A2), c(1, 5) / dt)
      # The start of B0 and of selectivity: the second an age, and so one step higher.
      init <- function(cfg, name) cfg$parameters$init[cfg$parameters$parameter == name]
      expect_equal(init(zero, "B0"), init(step, "B0"), tolerance = 1e-12)
      age <- function(cfg) cfg$parameters$init[
        cfg$parameters$quantity == "selectivity_age" & cfg$parameters$index == 1][1]
      expect_equal(age(step) - age(zero), dt, tolerance = 1e-10)
    }
  })
}

for (dt in c(1, 0.25)) {
  test_that(sprintf("ages shifted by hand give the same inputs: cessation, dt %g", dt), {
    for (variability in c("cv", "sd")) {
      zero <- age0_config(0, dt, "cessation", variability = variability)
      step <- age0_config(dt, dt, "cessation", variability = variability)
      # The curve starts at age 0. With the parameters of the other model, its ages are one step
      # lower than those of the classes.
      of <- function(cfg) which(cfg$parameters$quantity %in% c("growth", "growth_variability") &
                                  !grepl("ref_age", cfg$parameters$parameter))
      expect_identical(zero$parameters$parameter[of(zero)], step$parameters$parameter[of(step)])
      step$parameters[of(step), ] <- zero$parameters[of(zero), ]
      step$parameters <- rbind(step$parameters, .opal_parameter_rows(
        "growth", "growth_age_offset", -dt, dt, version = "base"))
      a <- age0_inputs(zero)
      b <- age0_inputs(step)
      # The row of the offset is in `version_values` too.
      b$version_values <- b$version_values[b$version_values$parameter != "growth_age_offset", ]
      same <- setdiff(names(a), c("version_values", "parameters", "priors"))
      expect_equal(a[same], b[same], tolerance = 1e-12)
      growth <- c("log_L0", "log_rmax", "log_k_gc", "t50_gc")
      expect_identical(a$parameters[growth], b$parameters[growth])
      curves <- age0_curves(zero)$biology
      expect_equal(curves, age0_curves(step)$biology, tolerance = 1e-12)
      # Maunder et al. (2018), eq. 2, at the ages 0, dt, ...
      p <- lapply(zero$parameters[of(zero), "init"], identity)
      names(p) <- zero$parameters$parameter[of(zero)]
      age <- (seq_len(6 / dt) - 1) * dt
      k <- p$growth_k_cessation
      expect_equal(c(curves[[1]]$length), p$growth_L0 + p$growth_rmax * (
        (log(exp(-k * p$growth_t50) + 1) - log(exp(k * (age - p$growth_t50)) + 1)) / k + age),
        tolerance = 1e-10)
    }
  })
}

test_that("K multipliers and an offset move with the ages too", {
  zero <- engine_multipliers(age0_config(0), 2:4)
  step <- engine_multipliers(age0_config(1), 2:4)
  expect_equal(age0_inputs(zero), age0_inputs(step), tolerance = 1e-12)
  # Stock Synthesis' GrowthModel 3 by hand: L1 at age 1; K at age a is the product of the
  # multipliers up to it; Linf with that of the oldest age.
  k <- 0.3 * c(1, 0.9, 0.9 * 1.1, rep(0.9 * 1.1 * 1.2, 3))
  linf <- 30 + 50 / (1 - exp(-k[6] * 4))
  length <- c(linf + (30 - linf) * exp(0.3), linf + (30 - linf) * exp(-c(0, cumsum(k[2:5]))))
  for (cfg in list(zero, step)) {
    expect_equal(c(age0_curves(cfg)$biology[[1]]$length), length, tolerance = 1e-10)
  }
  expect_s3_class(age0_setup(zero), "opal_setup")
  # Index 1 is age 0, an age of this growth.
  expect_s3_class(age0_setup(engine_multipliers(age0_config(0), 1:3)), "opal_setup")
})

test_that("a model whose first class is age 0, by hand", {
  cfg <- age0_config(0)
  b <- age0_curves(cfg)$biology[[1]]
  age <- 0:5
  gone <- (1 - exp(-0.3 * (age - 1))) / (1 - exp(-0.3 * 4))
  expect_equal(c(b$length), 30 + 50 * gone, tolerance = 1e-12)
  expect_equal(c(b$natural_mortality), c(0.8, 0.55, 0.3, 0.3 - 0.1 / 3, 0.3 - 0.2 / 3, 0.2),
               tolerance = 1e-12)
  expect_equal(c(b$weight), c(1, 1 + 5 / 7, 1 + 15 / 7, 1 + 25 / 7, 6, 6), tolerance = 1e-12)
  mature <- 1 / (1 + 19^(-(age - 2) / 2))
  # The youngest class does not spawn.
  expect_equal(c(b$spawning_potential),
               c(0, (mature * c(1, 1 + 6 / 7, 1 + 12 / 7, 1 + 18 / 7, 4, 4))[-1]),
               tolerance = 1e-12)
  # Selectivity 0.5 and 0.95 at 1 and 3 years.
  rows <- which(cfg$parameters$quantity == "selectivity_age" & cfg$parameters$index %in% 1:2)
  cfg$parameters$init[rows] <- c(1, 2)
  s <- age0_curves(cfg)$selectivity[[1]][[1]]
  expect_equal(c(s) / s[6], c(1 / (1 + 19^(-(age - 1) / 2))) / (1 / (1 + 19^-2)),
               tolerance = 1e-10)
})

test_that("both models have one objective, gradient and report", {
  run <- function(min_age) {
    x <- engine_quiet(opal_build(opal_obj(age0_setup(age0_config(min_age)))))
    obj <- opal_rtmb(x)
    list(obj$fn(), c(obj$gr()), obj$report())
  }
  zero <- run(0)
  expect_true(is.finite(zero[[1]]))
  expect_equal(zero, run(1), tolerance = 1e-10)
})

test_that("n_age from M counts the class of age 0", {
  n <- function(min_age) .opal_setting(engine_config(
    engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5), n_age = NULL),
    age0_data(), min_age = min_age), "n_age")
  # log(100) / 0.2 is 23.03 years: classes 0 to 24, or 1 to 24.
  expect_identical(c(n(0), n(1)), c(25L, 24L))
})

test_that("the plus group's approximation reads the age of the oldest class", {
  length <- function(min_age) {
    cfg <- engine_quiet(setting(age0_config(min_age), "growth_plus_group", "ss3_approximation"))
    c(age0_curves(cfg)$biology[[1]]$length)
  }
  zero <- length(0)
  step <- length(1)
  expect_equal(zero[1:5], step[1:5], tolerance = 1e-12)
  # Stock Synthesis: weights exp(-0.2 j) for j from 0 to the oldest age A, at L + j / A (Linf - L).
  linf <- 30 + 50 / (1 - exp(-1.2))
  oldest <- function(A) {
    j <- 0:A
    sum(exp(-0.2 * j) * (80 + j / A * (linf - 80))) / sum(exp(-0.2 * j))
  }
  expect_equal(c(zero[6], step[6]), c(oldest(5), oldest(6)), tolerance = 1e-10)
  expect_gt(abs(zero[6] - step[6]), 0.01)
})

test_that("form() starts growth at the ages of the model", {
  start <- function(min_age, preset, dt = 1) {
    cfg <- engine_config(age0_biology(min_age, dt = dt), age0_data(), min_age = min_age,
                         preset = preset, dt = dt)
    cfg <- engine_quiet(form(cfg, "growth", form = "cessation"))
    cfg <- engine_quiet(form(cfg, "growth_variability", form = "sd"))
    p <- cfg$parameters
    list(cfg = cfg, value = function(name) p$init[p$parameter == name])
  }
  # The rule of opal 0.2.0, half way between the first and the last age: 2.5 years for the ages
  # 0 to 5, and 3.5 for 1 to 6. In quarters, 0 to 5.75.
  expect_equal(start(0, "legacy")$value("growth_t50"), 2.5)
  expect_equal(start(1, "legacy")$value("growth_t50"), 3.5)
  expect_equal(start(0, "legacy", 0.25)$value("growth_t50"), 23 / 8)
  # The default preset fits the curve to that of von Bertalanffy. The SDs are the CVs times the
  # lengths of the curve at 1 and 5 years.
  zero <- start(0, "default")
  curve <- c(age0_curves(zero$cfg)$biology[[1]]$length)
  expect_lt(max(abs(curve / c(age0_curves(age0_config(0))$biology[[1]]$length) - 1)), 0.1)
  expect_equal(curve[c(2, 6)], c(30, 80), tolerance = 0.01)
  expect_equal(c(zero$value("growth_sd_1"), zero$value("growth_sd_2")),
               c(0.1, 0.12) * curve[c(2, 6)], tolerance = 1e-10)
  # What setup calculates with is the curve and the SD of the engine.
  cfg <- zero$cfg
  b <- age0_curves(cfg)$biology[[1]]
  expect_equal(.opal_config_growth_curve(cfg), c(b$length), tolerance = 1e-12)
  expect_equal(.opal_config_sd_at_age(cfg, .opal_config_growth_curve(cfg)), c(b$sd),
               tolerance = 1e-12)
})

test_that("the start of growth cessation is that of the shifted model to the last bit", {
  target <- c(age0_curves(age0_config(0))$biology[[1]]$length)
  start <- function(first, dt) {
    # The same ages of the curve and the same reference classes: classes 2 and 6.
    .opal_cessation_start(target, list(
      growth_ref_age_1 = (1 + first) * dt, growth_ref_age_2 = (5 + first) * dt,
      growth_age_offset = -first * dt), 6, dt, first)
  }
  for (dt in c(1, 0.25)) expect_identical(start(0, dt), start(1, dt))
  # The reference classes count a hundred times: the start is close to the curve there.
  p <- start(0, 1)
  curve <- get_growth(6, 1, 5, min_age = 0, growth_model = "cessation", L0 = p$growth_L0,
                      log_rmax = log(p$growth_rmax), log_k_gc = log(p$growth_k_cessation),
                      t50 = p$growth_t50)
  off <- abs(curve / target - 1)
  expect_lt(max(off[c(2, 6)]), min(max(off[-c(2, 6)]) / 5, 0.01))
})

test_that("selectivity at age starts from the ages of the model", {
  # The start function of a form gets the ages and the ages of the composition's shape.
  seen <- NULL
  logistic <- .opal_start_logistic
  local_mocked_bindings(.opal_start_logistic = function(g) {
    seen <<- g
    logistic(g)
  })
  for (min_age in 0:1) {
    cfg <- engine_config(age0_biology(min_age), age0_data(), min_age = min_age)
    engine_quiet(form(cfg, "selectivity_age", "a", form = "logistic"))
    expect_equal(seen$x, min_age + 0:5)
    # The mode of the compositions is 55 cm: 30 + 50 (1 - exp(-0.3 (a - 1))) / (1 - exp(-1.2))
    # at age a, read on the line between the lengths at 2 and at 3 years.
    length <- function(a) 30 + 50 * (1 - exp(-0.3 * (a - 1))) / (1 - exp(-1.2))
    expect_equal(seen$peak - min_age, 2 + (55 - length(2)) / (length(3) - length(2)),
                 tolerance = 1e-10)
  }
})

test_that("setup names the ages of the model when a growth age is not one", {
  cfg <- age0_config(0, form = "cessation")
  at <- which(cfg$parameters$parameter == "growth_ref_age_2")
  cfg$parameters$init[at] <- 6
  expect_match(conditionMessage(setup_error(cfg)), paste(
    "has growth_ref_age_2 = 6 years, which is not the age of an age class",
    "(0, 1, ..., 5 years)"), fixed = TRUE)
  cfg$parameters$init[at] <- 5
  cfg$parameters$init[cfg$parameters$parameter == "growth_ref_age_1"] <- 0
  expect_s3_class(age0_setup(cfg), "opal_setup")
})

test_that("estimates are named by the ages of the model", {
  elements <- function(cfg, name) {
    p <- cfg$parameters
    .opal_row_elements(p[p$parameter == name, , drop = FALSE], cfg)
  }
  for (min_age in 0:1) {
    cfg <- engine_quiet(initial_state(age0_config(min_age), deviations = rep(0.1, 6)))
    e <- elements(engine_multipliers(cfg), "initial_deviation")
    expect_identical(e$age, as.numeric(min_age + 0:5))
    expect_match(e$label[1], sprintf("\\b%d\\b", min_age))
    expect_identical(elements(engine_multipliers(cfg), "growth_k_multiplier")$age,
                     as.numeric(min_age + 1:3))
  }
})

# The 0.2.0 engine and imports -------------------------------------------------------------

test_that("the engine of 0.2.0 refuses age 0, and the way out works", {
  cfg <- age0_config(0)
  expect_message(setup <- suppressWarnings(opal_setup(cfg)), paste(
    "cannot build it: the setting min_age = 0. It needs the new engine:",
    "opal_setup(cfg, engine = \"event_walk\")."), fixed = TRUE,
    class = "opal_setup_new_engine_only")
  expect_null(setup$inputs)
  expect_error(opal_obj(setup), "min_age = 0", fixed = TRUE,
               class = "opal_setup_inputs_unavailable")
  new <- engine_quiet(opal_setup(cfg, engine = "event_walk"))
  expect_true(is.finite(engine_quiet(opal_build(opal_obj(new)))$build$objective))
  expect_false(is.null(setup_quiet(age0_config(1))$inputs))
})

test_that("an import keeps its growth, counted from one step, and says so", {
  cfg <- engine_config()
  source <- engine_source(cfg, 0)
  import <- function(source) opal_from_legacy(source$data, list(first_year = 2001, dt = 1),
                                              source$parameters, source$map)
  expect_message(imported <- suppressWarnings(import(source)), paste(
    "The first age class has age 0 years (min_age = 0), but opal 0.2.0 counts the ages of",
    "growth, and with them `A1` and `A2`, from one step: for growth this class has age 1 year.",
    "The import keeps that."), fixed = TRUE, class = "opal_legacy_growth_ages")
  # Both engines run it, with the lengths at 1 to 6 years by the reference ages 1 and 5.
  setup <- setup_quiet(imported)
  expect_identical(setup$inputs$data, source$data)
  e <- age0_setup(imported)$engine_inputs
  expect_identical(c(e$options$first_age, e$options$first_growth_age), c(0, 1))
  length <- 20 + 60 * (1 - exp(-0.3 * 0:5)) / (1 - exp(-1.2))
  expect_equal(.opal_engine_growth_at_start(e)$mean, length, tolerance = 1e-12)
  expect_equal(.opal_config_growth_curve(imported), length, tolerance = 1e-12)
  # Also after a change, and what form() starts from it.
  edited <- engine_quiet(parameter_values(imported, "growth_L2", init = 90))
  expect_identical(.opal_first_growth_age(edited), 1)
  expect_identical(setup_quiet(edited)$inputs$data[c("A1", "A2", "min_age")],
                   source$data[c("A1", "A2", "min_age")])
  gc <- engine_quiet(form(imported, "growth", form = "cessation"))
  expect_equal(gc$parameters$init[gc$parameters$parameter == "growth_t50"], 3.5)
  # K multipliers at the ages 1 to 3 of the model, index 2 to 4: growth has them at 1 to 3 too.
  k <- 0.3 * cumprod(c(0.9, 1.1, 1.2, 1, 1))
  linf <- 20 + 60 / (1 - exp(-k[5] * 4))
  e <- age0_setup(engine_import(engine_multipliers(cfg), 0))$engine_inputs
  expect_equal(.opal_engine_growth_at_start(e)$mean, linf + (20 - linf) * exp(-c(0, cumsum(k))),
               tolerance = 1e-10)
  # The advice makes age 0 the age that growth has: one step higher in 0.2.0's terms.
  source$data$A1 <- source$data$A1 + 1
  source$data$A2 <- source$data$A2 + 1
  corrected <- engine_quiet(import(source))
  young <- 20 + 60 * (1 - exp(-0.3 * -1:4)) / (1 - exp(-1.2))
  expect_equal(.opal_config_growth_curve(corrected), young, tolerance = 1e-12)
})

test_that("the tables of an import hold the age of its growth", {
  imported <- engine_import(engine_config(), 0)
  expect_identical(.opal_setting(imported, "growth_first_age"), 1)
  expect_null(.opal_setting(engine_import(engine_config(), 1), "growth_first_age"))
  expect_null(.opal_setting(age0_config(0), "growth_first_age"))
  # Without the record of the import they give the same model.
  tables <- imported
  tables$legacy <- NULL
  options <- function(cfg) age0_setup(cfg)$engine_inputs$options
  expect_identical(options(tables), options(imported))
  data <- setup_quiet(tables)$inputs$data
  expect_identical(c(data$A1, data$A2, data$min_age), c(1, 5, 0))
  # An import saved before there was the setting has the record alone.
  before <- imported
  before$settings <- before$settings[before$settings$setting != "growth_first_age", ]
  expect_identical(options(before), options(imported))
  # It is not for other models: their growth has the ages of the model.
  for (cfg in list(imported, age0_config(0))) {
    expect_error(setting(cfg, "growth_first_age", 1), "otherwise growth follows min_age",
                 class = "opal_verb_setting_read_only")
  }
  # A stored object has the growth of its import.
  x <- engine_quiet(opal_build(opal_obj(age0_setup(imported))))
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  y <- engine_quiet(opal_read(file))
  expect_identical(.opal_first_growth_age(y$config), 1)
  expect_identical(opal_rtmb(y)$fn(), opal_rtmb(x)$fn())
})

test_that("summary() shows a first age other than one step", {
  shown <- function(cfg) {
    s <- summary(cfg)$settings
    s$value[s$setting == "min_age"]
  }
  expect_identical(shown(age0_config(0)), "0")
  expect_length(shown(age0_config(1)), 0)
  s <- summary(engine_import(engine_config(), 0))$settings
  expect_identical(s$value[s$setting == "growth_first_age"], "1")
  expect_length(shown(engine_config(age0_biology(dt = 1 / 12), dt = 1 / 12)), 0)
})

test_that("the import's message has the ages of its model, and none is said for one step", {
  said <- function(cfg, first) {
    source <- engine_source(cfg, first)
    m <- NULL
    withCallingHandlers(suppressWarnings(opal_from_legacy(
      source$data, list(first_year = 2001, dt = .opal_setting(cfg, "dt")), source$parameters,
      source$map)),
      opal_legacy_growth_ages = function(c) m <<- c(m, conditionMessage(c)),
      message = function(c) invokeRestart("muffleMessage"))
    m
  }
  expect_null(said(engine_config(), 1))
  three <- said(engine_config(), 3)
  expect_match(three, "has age 3 years (min_age = 3)", fixed = TRUE)
  expect_match(three, "the fish are 2 years too young for their age", fixed = TRUE)
  expect_match(three, "data$A1 <- data$A1 - 2; data$A2 <- data$A2 - 2.", fixed = TRUE)
  quarterly <- engine_config(age0_biology(dt = 0.25), dt = 0.25)
  expect_match(said(quarterly, 0),
               "has age 0.25 years. The import keeps that. If `A1` and `A2` of your data are ages as min_age counts them, the fish are 0.25 years too old for their age; correct the data before the import: data$A1 <- data$A1 + 1; data$A2 <- data$A2 + 1.",
               fixed = TRUE)
})
