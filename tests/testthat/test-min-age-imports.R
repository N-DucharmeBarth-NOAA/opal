# The first age class (#360): what setup says of the ages and lengths of growth, the engine of
# 0.2.0, imports and init_from().

# What setup says of the ages of growth, and the configuration after the calls it gives.
growth_ages_said <- function(cfg) {
  m <- age0_setup(cfg)$messages
  trimws(m$text[m$id == "setup_growth_ages"])
}
follow_growth_advice <- function(cfg, said = growth_ages_said(cfg)) {
  calls <- regmatches(said, gregexpr("cfg <- parameter_values\\([^)]*\\)", said))[[1]]
  stopifnot(length(calls) == 2)
  for (call in calls) eval(parse(text = call))
  cfg
}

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

test_that("an import keeps its growth, counted from one step, and setup says so", {
  cfg <- engine_config()
  source <- engine_source(cfg, 0)
  imported <- engine_import(cfg, 0)
  for (engine in c("0.2.0", "event_walk")) {
    expect_message(suppressWarnings(opal_setup(imported, engine = engine)), paste(
      "The first age class is shown as age 0 years (min_age) and has a mean length of 20 cm, which",
      "growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages",
      "of growth, and with them the reference ages A1 and A2, from one step."), fixed = TRUE, class = "opal_setup_growth_ages")
  }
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
  # K multipliers at the classes 2 to 4, which growth counts from 1 on.
  k <- 0.3 * cumprod(c(1, 0.9, 1.1, 1.2, 1))
  linf <- 20 + 60 / (1 - exp(-k[5] * 4))
  e <- age0_setup(engine_import(engine_multipliers(cfg), 0))$engine_inputs
  expect_equal(.opal_engine_growth_at_start(e)$mean, linf + (20 - linf) * exp(-c(0, cumsum(k))),
               tolerance = 1e-10)
  # The advice makes age 0 the age that growth has: one step higher in 0.2.0's terms.
  corrected <- follow_growth_advice(imported)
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

test_that("the message comes whenever labels and growth differ, with the ages of its model", {
  said <- growth_ages_said
  # Imports whose first class is one step old, then edited in the table; and later classes.
  one <- engine_import(engine_config(), 1)
  expect_length(said(one), 0)
  one$settings$value[[which(one$settings$setting == "min_age")]] <- 0
  expect_match(said(one), "is shown as age 0 years (min_age) and has a mean length of 20 cm, which growth gives to age 1 year",
               fixed = TRUE)
  three <- engine_import(engine_config(), 3)
  expect_match(said(three), "If the fish are too short for the age shown", fixed = TRUE)
  curve <- function(cfg) .opal_config_growth_curve(cfg)
  # L1 = 20 is then at age 1 as it is shown, so the first class, age 3, is two years beyond.
  expect_equal(curve(follow_growth_advice(three))[1],
               20 + 60 * (1 - exp(-0.3 * 2)) / (1 - exp(-1.2)), tolerance = 1e-12)
  quarterly <- engine_import(engine_config(age0_biology(dt = 0.25), dt = 0.25), 0)
  expect_match(said(quarterly), "which growth gives to age 0.25 years", fixed = TRUE)
  expect_match(said(quarterly), "growth_ref_age_1\", init = 1.25)", fixed = TRUE)
  for (min_age in 0:1) expect_length(said(age0_config(min_age)), 0)
})

test_that("the advice on growth ages can be followed twice, and ends the message", {
  # The Opakapaka example before #433: 19.2 cm in the youngest class, 6.0 cm with its ages right.
  inputs <- opaka_fixed_inputs()
  cfg <- engine_quiet(opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                                       inputs$parameters, inputs$map))
  said <- growth_ages_said(cfg)
  expect_match(said, "has a mean length of 19.2 cm", fixed = TRUE)
  expect_match(said, "If the fish are too long for the age shown", fixed = TRUE)
  once <- follow_growth_advice(cfg, said)
  expect_equal(.opal_config_growth_curve(once)[1], 6, tolerance = 0.001)
  expect_identical(follow_growth_advice(once, said)$parameters, once$parameters)
  expect_length(growth_ages_said(once), 0)
  # Verbs that give no age do not end it.
  for (verb in list(
    function(cfg) form(cfg, "growth", form = "richards"),
    function(cfg) parameter_values(parameter_values(cfg, "growth_ref_age_1", lower = 0),
                                   "growth_ref_age_2", lower = 0),
    function(cfg) .opal_copy_version(cfg, "growth", "base", "other"))) {
    x <- engine_quiet(verb(cfg))
    if ("other" %in% x$versions$version) {
      x$version_map$version[x$version_map$quantity == "growth"] <- "other"
    }
    expect_length(growth_ages_said(x), 1)
  }
  # The other calls keep the growth and end the message. One of the two does not.
  one <- engine_quiet(parameter_values(cfg, "growth_ref_age_1", init = 0))
  expect_length(growth_ages_said(one), 1)
  expect_match(said, "the same calls with init = 0 and init = 43 end this message", fixed = TRUE)
  kept <- engine_quiet(parameter_values(one, "growth_ref_age_2", init = 43))
  expect_length(growth_ages_said(kept), 0)
  expect_identical(.opal_config_growth_curve(kept), .opal_config_growth_curve(cfg))
})

test_that("setup refuses first ages that the settings do not have", {
  edit <- function(cfg, name, value) .opal_config_set(cfg, name, value)
  for (bad in c(0.5, 3, -1)) {
    expect_match(conditionMessage(setup_error(edit(engine_config(), "min_age", bad))),
                 "the first age class is 0 or one step (1) old", fixed = TRUE)
  }
  imported <- engine_import(engine_config(), 0)
  for (cfg in list(age0_config(0), imported)) for (bad in c(0.5, 3)) {
    expect_match(conditionMessage(setup_error(edit(cfg, "growth_first_age", bad))),
                 "Setting 'growth_first_age' is", fixed = TRUE)
  }
  # An import saved before there was `growth_first_age` has the record alone.
  before <- engine_import(engine_config(), 3)
  before$settings <- before$settings[before$settings$setting != "growth_first_age", ]
  expect_s3_class(setup_quiet(before), "opal_setup")
  # An import can start later, and names its own ages of growth.
  expect_s3_class(setup_quiet(engine_import(engine_config(), 3)), "opal_setup")
  first <- engine_import(engine_multipliers(engine_config()), 0)
  first$parameters$init[first$parameters$parameter == "growth_ref_age_1"] <- 0
  expect_match(conditionMessage(setup_error(first)),
               "growth_ref_age_1 = 0 years, which is not an age of growth (1, 2, ..., 6 years)",
               fixed = TRUE)
})

test_that("an SD of length at age that is not above 0 is named", {
  # The case of the review: CV 0.05 at 30 cm and 0.3 at 80 cm, 4.97 cm at age 0. On the line of
  # the legacy preset the CV there is below 0; under the default preset it is that at age 1.
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5),
                        growth_cv = c(0.05, 0.3))
  config <- function(...) engine_config(bio, engine_data(compositions = FALSE), ...)
  sd <- function(cfg) .opal_engine_growth_at_start(age0_setup(cfg)$engine_inputs)$sd
  expect_equal(sd(config(min_age = 0))[1], 0.05 * (30 - 50 * (exp(0.3) - 1) / (1 - exp(-1.2))),
               tolerance = 1e-10)
  legacy <- config(min_age = 0, preset = "legacy")
  expect_warning(suppressMessages(opal_setup(legacy, engine = "event_walk")),
                 "starting values for age 0 years (SD -0.373).", fixed = TRUE,
                 class = "opal_setup_growth_sd")
  # What it says to do works.
  held <- engine_quiet(form(legacy, "growth_variability", form = "sd"))
  expect_no_warning(suppressMessages(opal_setup(held, engine = "event_walk")))
  expect_equal(sd(held)[1:2], c(1.5, 1.5), tolerance = 1e-10)
  # Under the default preset K multipliers can still do it: between the reference ages the fish
  # get longer than L2, and the CV falls below 0 beyond it.
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.9, A1 = 1, A2 = 5),
                        growth_cv = c(0.3, 0.01))
  cfg <- engine_config(bio, engine_data(compositions = FALSE))
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "growth", "growth_k_multiplier", 0.2, 1, version = "base", index = 5))
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_growth_sd")
  expect_match(conditionMessage(e), "K multipliers make fish there longer than L2", fixed = TRUE)
  expect_no_match(conditionMessage(e), "form = \"sd\"", fixed = TRUE)
  # Two values closer together help.
  expect_s3_class(setup_quiet(engine_quiet(parameter_values(cfg, "growth_cv_2", init = 0.25))),
                  "opal_setup")
  # An SD that is no number is not passed over: cessation growth without growth.
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5),
                        growth_form = "cessation")
  flat <- engine_config(bio, engine_data(compositions = FALSE))
  flat$parameters$init[flat$parameters$parameter == "growth_rmax"] <- 1e-300
  e <- setup_error(flat)
  expect_s3_class(e, "opal_setup_growth_sd")
  expect_match(conditionMessage(e), "the lengths at the two reference ages have to differ",
               fixed = TRUE)
})

test_that("a mean length that is not above 0 is named before the SD", {
  # The case of the review: 20 cm at age 1, so -10.04 cm at age 0, with an SD of -0.903.
  config <- function(preset) {
    cfg <- engine_config(age0_biology(), engine_data(compositions = FALSE), min_age = 0,
                         preset = preset)
    engine_quiet(parameter_values(cfg, "growth_L1", init = 20))
  }
  cfg <- config("default")
  problem <- function(cfg) tryCatch(age0_setup(cfg), error = identity)
  for (x in list(cfg, engine_quiet(form(cfg, "growth_variability", form = "sd")))) {
    e <- problem(x)
    expect_s3_class(e, "opal_setup_growth_length")
    expect_match(conditionMessage(e), "values for age 0 years (mean length -10).", fixed = TRUE)
    expect_no_match(conditionMessage(e), "The SD of length")
  }
  # Its advice, a larger L1.
  expect_s3_class(problem(engine_quiet(parameter_values(cfg, "growth_L1", init = 30))),
                  "opal_setup")
  expect_warning(suppressMessages(opal_setup(config("legacy"), engine = "event_walk")),
                 "a larger growth_L1", class = "opal_setup_growth_length")
})

test_that("a class shorter than the length bins is named", {
  said <- function(cfg) {
    m <- age0_setup(cfg)$messages
    trimws(m$text[m$id == "setup_bins_grid_start"])
  }
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 5))
  config <- function(start, ...) engine_config(
    bio, engine_data(compositions = FALSE), length_bins = c(start = start, width = 5, count = 20),
    ...)
  # 4.97 cm at age 0, with an SD of 0.45.
  expect_match(said(config(10, min_age = 0)), paste(
    "The model length grid starts at 10 cm, above all fish of age 0 years (mean length 4.97 cm):",
    "what they get from values at length, such as weight and selectivity, is too low, down to 0."), fixed = TRUE)
  expect_message(suppressWarnings(opal_setup(config(10, min_age = 0), engine = "event_walk")),
                 "Start the grid lower", class = "opal_setup_bins_grid_start")
  expect_length(said(config(0, min_age = 0)), 0)
  expect_length(said(config(10)), 0)
  # Classes longer than the bins, which end at 10 cm here, are another message's.
  short <- engine_config(bio, engine_data(compositions = FALSE),
                         length_bins = c(start = 0, width = 2, count = 5))
  expect_length(said(short), 0)
  # Nor does the start matter where nothing is at length.
  at_age <- engine_config(utils::modifyList(age0_biology(), list()), engine_data(
    compositions = FALSE), length_bins = c(start = 10, width = 5, count = 20), min_age = 0)
  at_age <- engine_quiet(parameter_values(at_age, "growth_L1", init = 28))
  expect_length(said(at_age), 1)
  for (fleet in c("a", "b")) at_age <- engine_quiet(form(at_age, "selectivity_age", fleet,
                                                         form = "logistic"))
  expect_length(said(at_age), 0)
  tails <- engine_quiet(setting(config(10, min_age = 0), "length_grid_tails", "accumulate"))
  expect_length(said(tails), 0)
})

test_that("print() shows the ages", {
  ages <- function(cfg) grep("^Ages: ", capture.output(print(cfg)), value = TRUE)
  expect_identical(ages(age0_config(0)), "Ages: 0 to 5 years (6 classes)")
  expect_identical(ages(age0_config(0.25, 0.25)), "Ages: 0.25 to 6 years (24 classes)")
})

test_that("init_from() says when the lengths of growth are at other ages", {
  fitted <- function(cfg, engine) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
    par <- opal_rtmb(x)$par
    engine_quiet(opal_attach_fit(x, list(par = par, objective = as.numeric(opal_rtmb(x)$fn(par)),
                                         convergence = 0L), check = FALSE))
  }
  said <- function(cfg, fit) {
    m <- NULL
    withCallingHandlers(init_from(cfg, fit),
                        opal_init_from_reference_ages = function(c) m <<- conditionMessage(c),
                        message = function(c) invokeRestart("muffleMessage"))
    trimws(m)
  }
  own <- function(min_age, A1) {
    bio <- engine_biology(growth = c(L1 = 40, L2 = 80, k = 0.3, A1 = A1, A2 = A1 + 4))
    engine_config(bio, min_age = min_age)
  }
  import <- engine_import(own(1, 1), 0)
  for (engine in c("0.2.0", "event_walk")) {
    fit <- fitted(import, engine)
    # The import has its lengths at one year of growth, which it shows as age 0.
    expect_length(said(own(0, 0), fit), 0)
    expect_length(said(import, fit), 0)
    text <- said(own(0, 1), fit)
    expect_match(text, "of the fit are at the ages 0 and 4 years, those of `cfg` at 1 and 5 years",
                 fixed = TRUE)
    # The calls give the ages of the fit, in the counting of `cfg`.
    advice <- function(cfg) {
      calls <- regmatches(said(cfg, fit), gregexpr("cfg <- parameter_values\\([^)]*\\)",
                                                   said(cfg, fit)))[[1]]
      expect_length(calls, 2)
      for (call in calls) eval(parse(text = call))
      cfg
    }
    expect_length(said(advice(own(0, 1)), fit), 0)
    expect_length(said(advice(own(1, 2)), fit), 0)
    other <- import
    other$parameters$init[other$parameters$parameter == "growth_ref_age_2"] <- 6
    expect_length(said(advice(other), fit), 0)
  }
})

# A fit of `cfg` at its starting values, and what init_from() says of its reference ages.
ages_fit <- function(cfg, engine = "event_walk") {
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
  par <- opal_rtmb(x)$par
  engine_quiet(opal_attach_fit(x, list(par = par, objective = as.numeric(opal_rtmb(x)$fn(par)),
                                       convergence = 0L), check = FALSE))
}
ages_said <- function(cfg, fit, id = "init_from_reference_ages", ...) {
  m <- character()
  withCallingHandlers(init_from(cfg, fit, ...), message = function(c) {
    if (inherits(c, paste0("opal_", id))) m <<- c(m, conditionMessage(c))
    invokeRestart("muffleMessage")
  })
  trimws(m)
}

test_that("init_from() in months: the calls give the ages of the fit exactly", {
  config <- function(min_age, A) engine_config(
    engine_biology(growth = c(L1 = 40, L2 = 80, k = 0.3, A1 = A[1], A2 = A[2]), n_age = 24),
    engine_data(compositions = FALSE), dt = 1 / 12, min_age = min_age)
  fit <- ages_fit(config(0, c(1, 13) / 12))
  cfg <- config(1 / 12, c(2, 14) / 12)
  said <- ages_said(cfg, fit)
  expect_match(said, "at the ages 0.0833333 and 1.08333 years, those of `cfg` at 0.166667",
               fixed = TRUE)
  done <- follow_growth_advice(cfg, said)
  expect_length(ages_said(done, fit), 0)
  e <- engine_quiet(.opal_engine_inputs(done))
  expect_identical(c(e$constants$A1, e$constants$A2), c(1, 13))
})

test_that("init_from() says nothing of reference ages for cessation growth", {
  fit <- ages_fit(age0_config(0, form = "cessation"))
  expect_length(ages_said(age0_config(1, form = "cessation"), fit), 0)
  expect_length(ages_said(age0_config(1), fit), 0)
  expect_length(ages_said(age0_config(1), ages_fit(age0_config(0))), 1)
})

test_that("init_from() says nothing of reference ages where `cfg` keeps lengths of its own", {
  fit <- ages_fit(age0_config(0))
  cfg <- engine_quiet(parameter_values(parameter_values(
    age0_config(1), "growth_L1", init = 35, estimate = FALSE), "growth_L2", init = 85,
    estimate = FALSE))
  expect_length(ages_said(cfg, fit), 0)
  expect_length(ages_said(cfg, fit, fixed = "replace"), 1)
  expect_length(ages_said(engine_quiet(parameter_values(cfg, "growth_L1", estimate = TRUE)), fit),
                1)
})

test_that("init_from() gives no calls that setup refuses", {
  bio <- function(A1) engine_biology(growth = c(L1 = 40, L2 = 80, k = 0.3, A1 = A1, A2 = A1 + 4))
  fit <- ages_fit(engine_config(bio(0), min_age = 0))
  cfg <- engine_multipliers(engine_config(bio(1)))
  said <- ages_said(cfg, fit)
  expect_match(said, "`cfg` cannot have those of the fit: with K multipliers", fixed = TRUE)
  expect_no_match(said, "parameter_values(", fixed = TRUE)
  expect_match(said, "or build it with opal_config(min_age = 0).", fixed = TRUE)
  # An age between two classes is none of a class with another first age either.
  between <- ages_said(cfg, ages_fit(engine_config(bio(1.5))))
  expect_match(between, "at its own ages.", fixed = TRUE)
  expect_no_match(between, "opal_config(", fixed = TRUE)
  # Without multipliers, or from age 0 on, the calls work.
  for (cfg in list(engine_config(bio(1)), engine_multipliers(engine_config(bio(1), min_age = 0)))) {
    done <- follow_growth_advice(cfg, ages_said(cfg, fit))
    expect_s3_class(age0_setup(done), "opal_setup")
    expect_length(ages_said(done, fit), 0)
  }
})

test_that("setup refuses a first reference age after the second", {
  cfg <- engine_quiet(parameter_values(engine_config(), "growth_ref_age_1", init = 6))
  expect_match(conditionMessage(setup_error(cfg)),
               "growth_ref_age_1 = 6 years after growth_ref_age_2 = 5 years", fixed = TRUE)
  # An import runs with them in any order, as in 0.2.0: 80 cm at 5 years and 20 cm at 1 year are
  # the same curve.
  source <- engine_source(engine_config(), 1)
  other <- source
  other$data[c("A1", "A2")] <- source$data[c("A2", "A1")]
  other$parameters[c("log_L1", "log_L2", "log_CV1", "log_CV2")] <-
    source$parameters[c("log_L2", "log_L1", "log_CV2", "log_CV1")]
  import <- function(source) engine_import(engine_config(), 1, source)
  mean <- function(x) .opal_engine_growth_at_start(age0_setup(import(x))$engine_inputs)
  expect_equal(mean(other), mean(source), tolerance = 1e-12)
  direct <- engine_quiet(opal_rtmb(opal_obj(other$data, other$parameters, map = other$map)))
  obj <- engine_quiet(opal_rtmb(opal_obj(setup_quiet(import(other)))))
  expect_identical(obj$fn(direct$par), direct$fn(direct$par))
  # With the SD on a line, held outside these ages, the order matters.
  expect_match(conditionMessage(setup_error(engine_quiet(form(
    import(other), "growth_variability", form = "sd")))), "has to be the younger one", fixed = TRUE)
})

test_that("an import with K multipliers saved by an earlier version has to be made again", {
  cfg <- engine_import(engine_multipliers(engine_config()), 0)
  expect_s3_class(setup_quiet(cfg), "opal_setup")
  # As it was saved: no `growth_first_age`, and `index` one class too high.
  earlier <- cfg
  earlier$settings <- cfg$settings[cfg$settings$setting != "growth_first_age", ]
  k <- earlier$parameters$parameter == "growth_k_multiplier"
  earlier$parameters$index[k] <- earlier$parameters$index[k] + 1L
  for (engine in c("0.2.0", "event_walk")) {
    expect_error(engine_quiet(opal_setup(earlier, engine = engine)),
                 "min_age = 0 the numbers of other age classes. Import the model again",
                 fixed = TRUE, class = "opal_setup_legacy_import")
  }
  # Without multipliers it runs, and so does an import with one step whose first age was edited.
  earlier$parameters <- earlier$parameters[!k, ]
  expect_s3_class(setup_quiet(earlier), "opal_setup")
  edited <- engine_import(engine_multipliers(engine_config()), 1)
  edited$settings$value[[which(edited$settings$setting == "min_age")]] <- 0
  expect_s3_class(setup_quiet(edited), "opal_setup")
})

test_that("the message on the start of the grid reads every growth", {
  bio <- engine_biology(growth = c(L1 = 45, L2 = 80, k = 0.3, A1 = 1, A2 = 5))
  cfg <- engine_config(bio, engine_data(compositions = FALSE), min_age = 0,
                       length_bins = c(start = 10, width = 5, count = 20))
  late <- engine_late("growth", c(30, 80, 0.3, 1, 5), cfg = cfg)
  said <- function(cfg) {
    e <- engine_quiet(.opal_engine_inputs(cfg))
    m <- character()
    withCallingHandlers(.opal_setup_message_grid_start(cfg, e), message = function(c) {
      m <<- c(m, conditionMessage(c))
      invokeRestart("muffleMessage")
    })
    m
  }
  expect_length(said(cfg), 0)
  expect_match(said(late), "age 0 years (mean length 4.97 cm)", fixed = TRUE)
})
