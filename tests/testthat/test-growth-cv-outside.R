# The CV of length at age outside the reference ages (decided 2026-12-31; dev/ENGINE-SPEC.md
# section 9.5): that of the nearest one under the default preset, as in Stock Synthesis, and on the
# straight line through both under the legacy preset, as in opal 0.2.0.

# Ages 1 to 9 by steps of `dt`, 60 cm at 3 years and 90 cm at 6, CV 0.2 and 0.08 there.
cvo_config <- function(preset = "default", dt = 1, form = "von_bertalanffy", ..., A = c(3, 6),
                       count = 30, min_age = NULL) {
  growth <- c(L1 = 60, L2 = 90, k = 0.1, A1 = A[1], A2 = A[2])
  bio <- engine_biology(growth = if (form == "richards") c(growth, b = 0.7) else growth,
                        growth_form = form, growth_cv = c(0.2, 0.08), n_age = 9 / dt,
                        maturity = c(age_50 = 3, age_95 = 5), ...)
  engine_config(bio, engine_data(compositions = FALSE), dt = dt, preset = preset,
                length_bins = c(start = 0, width = 150 / count, count = count), min_age = min_age)
}
cvo_growth <- function(cfg) {
  e <- engine_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
  .opal_engine_growth_at_start(e)
}
# The CV at `age` by hand, `length` being the mean length there and `L` those at the ages `A`.
cvo_cv <- function(age, length, L, held, A = c(3, 6)) {
  line <- 0.2 + (length - L[1]) / (L[2] - L[1]) * (0.08 - 0.2)
  if (!held) return(line)
  ifelse(age < A[1], 0.2, ifelse(age >= A[2], 0.08, line))
}

test_that("the SDs are those that Stock Synthesis printed for North Pacific blue shark", {
  # Biology_at_age of case-studies/npo-bsh (00-s6-base, SS3 3.30, females) in the sandbox: Len_Beg
  # and SD_Beg at the ages 0, 0.5, 1.5, ..., 23.5. L_at_Amin 64.3 at age 1, L_at_Amax 245.2 at
  # age 20, CV 0.25 and 0.1, CV_Growth_Pattern 0.
  length <- c(5, 34.65, 77.8829, 102.247, 123.302, 141.497, 157.22, 170.807, 182.549, 192.695,
              201.463, 209.04, 215.588, 221.247, 226.136, 230.362, 234.013, 237.169, 239.895,
              242.252, 244.288, 246.048, 247.568, 248.882, 251.326)
  printed <- c(1.25, 8.6625, 18.5936, 22.3446, 24.7931, 26.3169, 27.1915, 27.6171, 27.7382,
               27.6588, 27.4526, 27.1717, 26.8523, 26.519, 26.1883, 25.8705, 25.572, 25.2963,
               25.0447, 24.8174, 24.6135, 24.6048, 24.7568, 24.8882, 25.1326)
  # Age 1 is between the second and the third class, age 20 between the 21st and the 22nd.
  sd <- function(...) get_sd_at_age(length, 64.3, 245.2, log(0.25), log(0.1), ...)
  expect_lt(max(abs(sd(A1 = 2.5, A2 = 21.5) / printed - 1)), 1e-5)
  # The straight line is 20% too high at age 0 and 5% too low at 23.5.
  line <- sd() / printed - 1
  expect_equal(line[c(1, 25)], c(0.197, -0.051), tolerance = 0.01)
})

for (form in c("von_bertalanffy", "richards", "cessation")) {
  test_that(paste("held under the default preset, a line under the legacy one:", form), {
    for (dt in c(1, 0.25)) for (preset in c("default", "legacy")) {
      cfg <- cvo_config(preset, dt, form)
      g <- cvo_growth(cfg)
      age <- seq_len(9 / dt) * dt
      # Cessation growth has no L1 and L2: they are its lengths at the reference ages.
      L <- if (form == "cessation") g$mean[match(c(3, 6), age)] else c(60, 90)
      cv <- cvo_cv(age, g$mean, L, held = preset == "default")
      expect_equal(g$sd, g$mean * cv, tolerance = 1e-10, label = paste(preset, dt))
      # Setup and the engine of 0.2.0 have the same.
      expect_equal(.opal_config_sd_at_age(cfg, .opal_config_growth_curve(cfg)), g$sd,
                   tolerance = 1e-10)
      old <- setup_quiet(cfg)$inputs
      expect_identical(isTRUE(old$data$growth_cv_hold), preset == "default")
      report <- RTMB::MakeADFun(cmb(opal_model, old$data), old$parameters, map = old$map,
                                silent = TRUE)$report()
      key <- get_pla(old$data$len_lower, old$data$len_upper, g$mean, g$sd)
      weight <- c(t(key) %*% (old$data$lw_a * old$data$len_mid^old$data$lw_b))
      expect_equal(c(report$weight_fya_mod[1, 1, ]), weight, tolerance = 1e-10,
                   label = paste(preset, dt, "0.2.0"))
    }
  })
}

test_that("ages, not lengths, decide, and the ages of the model count", {
  # From age 0 on: classes 0 to 8, held below 3 and from 6 on.
  g <- cvo_growth(cvo_config(A = c(3, 6), min_age = 0))
  expect_equal(g$sd / g$mean, cvo_cv(0:8, g$mean, c(60, 90), TRUE), tolerance = 1e-10)
  # With the plus group's approximation the oldest class, at A2, is longer than L2: CV 0.08.
  cfg <- cvo_config(A = c(1, 9))
  plus <- engine_quiet(setting(cfg, "growth_plus_group", "ss3_approximation"))
  g <- cvo_growth(plus)
  expect_gt(g$mean[9], 95)
  expect_equal(g$sd[9] / g$mean[9], 0.08, tolerance = 1e-10)
  expect_true(setup_quiet(plus)$inputs$data$growth_cv_hold)
  # K multipliers: the length at A2 is not L2.
  g <- cvo_growth(engine_multipliers(cvo_config()))
  expect_equal(g$sd / g$mean, cvo_cv(1:9, g$mean, c(60, 90), TRUE), tolerance = 1e-10)
})

test_that("K multipliers move the length at A2: both engines hold the CV there", {
  # The case of the review: A2 is the oldest class, so no class lies outside.
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 8),
                        growth_cv = c(0.05, 0.3), n_age = 8)
  config <- function(preset) engine_multipliers(engine_config(
    bio, engine_data(compositions = FALSE), preset = preset,
    length_bins = c(start = 0, width = 5, count = 40)), 3:5)
  sd <- c(default = 0.3 * 78.67, legacy = 23.08)
  for (preset in names(sd)) {
    cfg <- config(preset)
    g <- cvo_growth(cfg)
    expect_equal(c(g$mean[8], g$sd[8]), c(78.67, sd[[preset]]), tolerance = 1e-3)
    old <- setup_quiet(cfg)$inputs
    expect_identical(isTRUE(old$data$growth_cv_hold), preset == "default")
    report <- RTMB::MakeADFun(cmb(opal_model, old$data), old$parameters, map = old$map,
                              silent = TRUE)$report()
    key <- get_pla(old$data$len_lower, old$data$len_upper, g$mean, g$sd)
    expect_equal(c(report$weight_fya_mod[1, 1, ]),
                 c(t(key) %*% (old$data$lw_a * old$data$len_mid^old$data$lw_b)),
                 tolerance = 1e-10, label = preset)
  }
})

test_that("nothing changes without a class outside, nor with the SD on a line", {
  # One class outside at either end is enough for the field.
  for (A in list(c(2, 9), c(1, 8))) {
    expect_true(setup_quiet(cvo_config(A = A))$inputs$data$growth_cv_hold)
  }
  for (cfg in list(cvo_config(A = c(1, 9)), cvo_config(growth_variability = "sd"))) {
    expect_null(setup_quiet(cfg)$inputs$data$growth_cv_hold)
  }
  both <- lapply(c("default", "legacy"), function(preset) cvo_growth(cvo_config(preset, A = c(1, 9))))
  expect_equal(both[[1]], both[[2]], tolerance = 1e-14)
  both <- lapply(c("default", "legacy"), function(preset) {
    cvo_growth(cvo_config(preset, growth_variability = "sd"))
  })
  expect_identical(both[[1]], both[[2]])
})

test_that("estimated CVs: on both engines the tape has the held CV and its gradient", {
  cfg <- engine_quiet(parameter_values(cvo_config(), "growth_cv_1", estimate = TRUE))
  cfg <- engine_quiet(parameter_values(cfg, "growth_cv_2", estimate = TRUE))
  # The case of the review: `growth_cv_1` far below `growth_cv_2`, where the line goes below 0.
  cfg <- engine_quiet(parameter_values(cfg, "growth_cv_1", init = 0.05))
  cfg <- engine_quiet(parameter_values(cfg, "growth_cv_2", init = 0.35))
  for (engine in c("0.2.0", "event_walk")) {
    obj <- opal_rtmb(engine_quiet(opal_build(opal_obj(opal_setup(cfg, engine = engine)))))
    at <- grep("log_CV", names(obj$par))
    expect_length(at, 2)
    slope <- vapply(at, function(i) {
      h <- replace(numeric(length(obj$par)), i, 1e-4)
      (obj$fn(obj$par + h) - obj$fn(obj$par - h)) / 2e-4
    }, 1)
    expect_equal(c(obj$gr(obj$par))[at], slope, tolerance = 1e-5, label = engine)
    expect_true(all(abs(slope) > 1e-8))
  }
  expect_gt(min(cvo_growth(cfg)$sd), 0)
  # The SD at an age outside depends on the nearest CV only.
  e <- engine_quiet(.opal_engine_inputs(cfg))
  e$parameters$log_CV2 <- log(0.1)
  expect_equal(.opal_engine_growth_at_start(e)$sd[1:2], cvo_growth(cfg)$sd[1:2])
})

test_that("the default fecundity and the start of B0 use it", {
  # As many bins as ages: fecundity is the weight at age.
  cfg <- cvo_config(count = 9, fecundity = NULL)
  cfg$parameters <- cfg$parameters[!cfg$parameters$quantity == "fecundity", ]
  cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
    "fecundity", "fecundity", rep(NA_real_, 9), 1, version = "base", index = 1:9))
  cfg$versions$basis[cfg$versions$quantity == "fecundity"] <- "age"
  e <- engine_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
  weight <- c(.opal_engine_curves(e$parameters, e)$biology[[1]]$weight)
  expect_equal(e$constants$fecundity, weight, tolerance = 1e-10)
  legacy <- cfg
  legacy$settings$value[[which(legacy$settings$setting == "preset")]] <- "legacy"
  expect_gt(max(abs(engine_quiet(.opal_engine_inputs(legacy))$constants$fecundity / weight - 1)),
            0.001)
})

test_that("an import has the line, and data with the held CV are not imported", {
  source <- setup_quiet(cvo_config())$inputs
  import <- function(data) engine_quiet(opal_from_legacy(data, list(first_year = 2001, dt = 1),
                                                         source$parameters, source$map))
  expect_error(import(source$data), "`growth_cv_hold`", fixed = TRUE,
               class = "opal_legacy_not_imported")
  source$data$growth_cv_hold <- NULL
  g <- cvo_growth(import(source$data))
  expect_equal(g$sd / g$mean, cvo_cv(1:9, g$mean, c(60, 90), FALSE), tolerance = 1e-10)
})

cvo_fit <- function(cfg, engine = "0.2.0") {
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
  par <- opal_rtmb(x)$par
  engine_quiet(opal_attach_fit(x, list(par = par, objective = as.numeric(opal_rtmb(x)$fn(par)),
                                       convergence = 0L), check = FALSE))
}

test_that("a comparison of fits names the rule where the models have use for it", {
  rule <- function(cfg, engine) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
    .opal_fit_rules(x)["CV of length outside the reference ages"]
  }
  for (engine in c("0.2.0", "event_walk")) {
    expect_identical(unname(rule(cvo_config(), engine)), "held")
    expect_identical(unname(rule(cvo_config("legacy"), engine)), "line")
    expect_identical(unname(rule(engine_multipliers(cvo_config(A = c(1, 9))), engine)), "held")
    expect_true(is.na(rule(cvo_config(A = c(1, 9)), engine)))
    expect_true(is.na(rule(cvo_config(growth_variability = "sd"), engine)))
  }
})

test_that("opal_compare() shows it for two fits of the 0.2.0 engine, and nothing else", {
  held <- cvo_fit(cvo_config())
  line <- cvo_fit(cvo_config("legacy"))
  rules <- function(...) attr(engine_quiet(opal_compare(...)), "rules")
  expect_identical(rules(held = held, line = line), data.frame(
    rule = "CV of length outside the reference ages", held = "held", line = "line"))
  expect_output(print(engine_quiet(opal_compare(held = held, line = line))),
                "CV of length outside the reference ages: held (held); line (line)", fixed = TRUE)
  expect_null(rules(a = held, b = held))
  # A model without use for the rule does not differ in it.
  expect_null(rules(a = held, b = cvo_fit(cvo_config(A = c(1, 9)))))
})

test_that("init_from() says when the rules differ and matter", {
  said <- function(cfg, fit, ...) {
    m <- character()
    withCallingHandlers(init_from(cfg, fit, ...),
                        opal_init_from_cv_rule = function(c) m <<- c(m, conditionMessage(c)),
                        message = function(c) invokeRestart("muffleMessage"))
    trimws(m)
  }
  for (engine in c("0.2.0", "event_walk")) {
    line <- cvo_fit(cvo_config("legacy"), engine)
    expect_identical(said(cvo_config(), line), paste(
      "init_from(): outside the reference ages the CV of length is on the straight line through",
      "both in the fit, and that of the nearest reference age in `cfg` (the default preset). The",
      "values of the fit therefore give another SD of length at these ages, and another objective",
      "than the fit had."))
    expect_match(said(cvo_config("legacy"), cvo_fit(cvo_config(), engine)),
                 "both in `cfg` (the legacy preset)", fixed = TRUE)
    expect_length(said(cvo_config("legacy"), line), 0)
    # No class outside in `cfg`, the SD on a line there, or equal CVs in the fit.
    expect_length(said(cvo_config(A = c(1, 9)), line), 0)
    expect_length(said(cvo_config(growth_variability = "sd"), line), 0)
    equal <- engine_quiet(parameter_values(cvo_config("legacy"), "growth_cv_2", init = 0.2))
    expect_length(said(cvo_config(), cvo_fit(equal, engine)), 0)
    # Nor where `cfg` keeps CVs of its own, fixed: it has none of the fit then (#361).
    own <- engine_quiet(parameter_values(parameter_values(
      cvo_config(), "growth_cv_1", init = 0.3, estimate = FALSE),
      "growth_cv_2", init = 0.1, estimate = FALSE))
    expect_length(said(own, line), 0)
    expect_length(said(own, line, fixed = "replace"), 1)
    estimated <- engine_quiet(parameter_values(own, "growth_cv_2", estimate = TRUE))
    expect_length(said(estimated, line), 1)
  }
})

test_that("setup and the engines have one SD at every reference age in months", {
  # k * dt / dt is not always k: 7 / 12 by steps of 1 / 12 is above 7, and 7 * (1 / 12) below.
  for (per_year in c(12, 6, 3)) {
    dt <- 1 / per_year
    expect_false(all((1:24 / per_year) / dt == 1:24) && all((1:24 * dt) / dt == 1:24))
    cfg <- engine_config(engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = dt, A2 = 1),
                                        growth_cv = c(0.05, 0.3), n_age = 24),
                         engine_data(compositions = FALSE), dt = dt)
    at <- function(name) which(cfg$parameters$parameter == name)
    for (k in 2:23) for (age in c(k / per_year, k * dt)) {
      cfg$parameters$init[at("growth_ref_age_2")] <- age
      e <- engine_quiet(.opal_engine_inputs(cfg))
      expect_identical(e$constants$A2, as.numeric(k))
      expect_equal(.opal_config_sd_at_age(cfg, .opal_config_growth_curve(cfg)),
                   .opal_engine_growth_at_start(e)$sd, tolerance = 1e-12)
    }
  }
  # No class lies outside 1 and 24 steps, however these are written in years.
  for (age in c(24 / 12, 24 * (1 / 12))) {
    cfg <- engine_config(engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1 / 12,
                                                   A2 = age), n_age = 24),
                         engine_data(compositions = FALSE), dt = 1 / 12)
    expect_null(.opal_init_cv_rule(cfg))
  }
  cfg <- engine_config(engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1 / 12,
                                                 A2 = 7 * (1 / 12)), n_age = 7),
                       engine_data(compositions = FALSE), dt = 1 / 12)
  expect_null(.opal_init_cv_rule(cfg))
})

test_that("the rule is asked of each growth with its own variability", {
  # "base": the SD on a line, K multipliers. "late": the CV, no multipliers. No class outside.
  two <- function(cfg) engine_late("growth", c(30, 80, 0.3, 1, 6), cfg = engine_late(
    "growth_variability", c(0.1, 0.2), cfg = cfg))
  bio <- engine_biology(growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 6))
  cfg <- two(engine_config(bio))
  # The form of "base" becomes "sd", and it gets the multipliers.
  sd <- engine_quiet(form(engine_config(bio), "growth_variability", form = "sd"))
  base <- cfg$versions$quantity == "growth_variability" & cfg$versions$version == "base"
  cfg$versions$form[base] <- "sd"
  p <- sd$parameters[grepl("^growth_sd", sd$parameters$parameter), ]
  rule <- function(cfg) c(.opal_init_cv_rule(cfg),
                          .opal_cv_rule_v7(engine_quiet(.opal_engine_inputs(cfg))))
  mixed <- engine_multipliers(cfg)
  mixed$parameters <- rbind(mixed$parameters, p)
  expect_null(rule(mixed))
  # With a class outside in "late" both say so.
  mixed$parameters$init[mixed$parameters$parameter == "growth_ref_age_2" &
                          mixed$parameters$version == "late"] <- 5
  expect_identical(rule(mixed), c("held", "held"))
})

test_that("reference ages are given together, in order, and may have one length", {
  length <- seq(20, 90, length.out = 8)
  sd <- function(...) get_sd_at_age(length, 40, 70, log(0.1), log(0.2), ...)
  for (bad in list(list(A1 = 6, A2 = 3), list(A1 = 3, A2 = 3), list(A1 = 3), list(A2 = 3),
                   list(A1 = NA_real_, A2 = 3), list(A1 = 1:2, A2 = 3))) {
    expect_error(do.call(sd, bad), "given together, as two numbers", fixed = TRUE)
  }
  # Equal lengths at both: the value between them is not defined, those outside are.
  for (model in c("cv", "sd")) {
    x <- get_sd_at_age(rep(50, 5), 50, 50, log(0.1), log(0.2), sd_model = model,
                       log_SD1 = log(5), log_SD2 = log(10), A1 = 2, A2 = 4)
    expect_equal(x[c(1, 4, 5)], c(5, 10, 10))
    expect_true(all(is.nan(x[2:3])))
  }
})

test_that("setup reads the SD from the versions in use", {
  cfg <- cvo_config()
  sd <- function(cfg) .opal_config_sd_at_age(cfg, .opal_config_growth_curve(cfg))
  # Rows of versions that nothing uses, before those in use.
  unused <- cfg$parameters[cfg$parameters$quantity %in% c("growth", "growth_variability"), ]
  unused$version <- "unused"
  unused$init <- unused$init * 2
  more <- cfg
  more$parameters <- rbind(unused, cfg$parameters)
  expect_identical(sd(more), sd(cfg))
})

test_that("init_from() takes an unfinished configuration", {
  fit <- cvo_fit(cvo_config("legacy"))
  for (quantity in c("growth", "growth_variability")) for (table in c("version_map", "versions")) {
    cfg <- cvo_config()
    cfg$version_map <- cfg$version_map[cfg$version_map$quantity != quantity, ]
    if (table == "versions") cfg$versions <- cfg$versions[cfg$versions$quantity != quantity, ]
    expect_s3_class(engine_quiet(init_from(cfg, fit)), "opal_config")
  }
})

test_that("a fit of one rule is never taken for one of the other", {
  # The rule is in what says which model an object is, on both engines.
  setup <- engine_quiet(opal_setup(cvo_config()))
  line <- setup
  line$inputs$data$growth_cv_hold <- NULL
  new <- engine_quiet(opal_setup(cvo_config(), engine = "event_walk"))
  new_line <- new
  new_line$engine_inputs$options$growth_cv_outside <- "line"
  target <- function(setup) .opal_obj_identity(engine_quiet(opal_obj(setup)))$target
  expect_false(target(setup) == target(line))
  expect_false(target(new) == target(new_line))
  # And a fit without the field, as opal made it before, keeps its rule and its value.
  value <- function(setup) {
    obj <- engine_quiet(opal_rtmb(opal_obj(setup)))
    obj$fn(obj$par)
  }
  expect_gt(abs(value(setup) - value(line)), 1e-6)
})
