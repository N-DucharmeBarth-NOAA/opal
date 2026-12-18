# Setup and start messages that replication meets (#347): a non-finite start
# names its cause, several composition samples of a fleet in a step are a
# classed setup error, the composition-n and integerisation messages fit the
# model, the width message is setup's alone, and `years =` / `step_in_year =`
# select step-indexed rows.

capture_messages <- function(expr) {
  out <- character()
  withCallingHandlers(
    try(suppressWarnings(expr), silent = TRUE),
    message = function(m) {
      out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  out
}

opaka_cfg <- function() setup_legacy_config("opakapaka")

# 1. A start that is not finite names its cause ------------------------------------------

test_that("a non-finite start names the terms, the first catch over the biomass and B0", {
  skip_on_cran()
  cfg <- parameter_values(opaka_cfg(), "B0", init = 1)
  x <- opal_obj(setup_quiet(cfg))
  for (run in list(function() opal_fit(x), function() opal_report(x), function() opal_diagnose(x))) {
    e <- tryCatch(suppressWarnings(run()), error = function(e) e)
    expect_s3_class(e, "opal_start_not_finite")
    expect_match(conditionMessage(e), "Initial objective or gradient is not finite.", fixed = TRUE)
    expect_match(conditionMessage(e), "Not finite at the start: lp_cpue", fixed = TRUE)
    expect_match(conditionMessage(e), "catch above the vulnerable biomass is that of fleet 'fleet_1' in step 1 (year 1949)",
                 fixed = TRUE)
    expect_match(conditionMessage(e), "B0 starts at 1 (set by you)", fixed = TRUE)
  }
})

test_that("the B0 start says where it came from", {
  skip_on_cran()
  cfg <- parameter_values(opaka_cfg(), "B0", init = 1)
  cfg$parameters$origin[cfg$parameters$parameter == "B0"] <- "data"
  e <- tryCatch(opal_rtmb(opal_obj(setup_quiet(cfg)), fresh = TRUE), error = function(e) e)
  expect_match(conditionMessage(e), "B0 starts at 1 (opal's data-derived default", fixed = TRUE)
})

test_that("a finite start prints nothing new", {
  skip_on_cran()
  x <- opal_obj(setup_quiet(opaka_cfg()))
  expect_no_message(suppressWarnings(opal_diagnose(x)))
  expect_no_error(suppressWarnings(opal_rtmb(x, fresh = TRUE)))
})

# 2. Several composition samples of a fleet in one step ----------------------------------

test_that("two samples of a fleet in one step are setup_composition_samples", {
  cfg <- opaka_cfg()
  d <- cfg$data$compositions
  s1 <- d[d$fleet == "fleet_1" & d$year == 1949, , drop = FALSE]
  s2 <- s1
  s2$month <- 2L
  cfg$data$compositions <- rbind(d, s2)
  t1 <- cfg$timing[cfg$timing$process == "composition" & cfg$timing$target == "fleet_1" &
                     cfg$timing$year == 1949, , drop = FALSE]
  t1$month <- 2L
  cfg$timing <- rbind(cfg$timing, t1)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_composition_samples")
  expect_match(conditionMessage(e), "Fleet 'fleet_1' has 2 length composition samples in step 1 (year 1949: month 1, month 2)",
               fixed = TRUE)
  expect_match(conditionMessage(e), "this changes the weighting", fixed = TRUE)
})

# 3. Message fixes -------------------------------------------------------------------------

test_that("setup_composition_n tests the effective n after n_cap and var_adjust", {
  cfg <- setup_legacy_config("opal_baseline")
  rows <- cfg$likelihood$component %in% c("length_composition", "weight_composition")
  # The baseline's own var_adjust (10000-40000) already gives a small effective
  # n, so no message: the one it gave on dev recommended what was already set.
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(cfg)))))
  cfg$likelihood$var_adjust[rows] <- 1
  expect_true(any(grepl("large input sample sizes", capture_messages(opal_setup(cfg)))))
  adjusted <- cfg
  adjusted$likelihood$var_adjust[rows] <- 1e6
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(adjusted)))))
  capped <- cfg
  capped$likelihood$n_cap[rows] <- 50
  expect_false(any(grepl("large input sample sizes", capture_messages(opal_setup(capped)))))
})

test_that("the integerisation message is the Dirichlet-multinomial's", {
  skip_on_cran()
  cfg <- opaka_cfg()
  cfg$likelihood$var_adjust[cfg$likelihood$component == "length_composition"] <- 1e12
  multinomial <- capture_messages(opal_setup(cfg))
  expect_false(any(grepl("integerization", multinomial)))
  dm <- suppressMessages(weights(cfg, "length_composition", distribution = "dirichlet_multinomial",
                                 var_adjust = 1e12))
  expect_true(any(grepl("Dirichlet-multinomial integerization skipped",
                        capture_messages(opal_setup(dm)))))
})

# 4. years and step_in_year ------------------------------------------------------------------

test_that("years and step_in_year select step-indexed rows; index stays the model step", {
  cfg <- setup_legacy_config("io_yft")   # dt = 0.25: four steps a year
  dev <- function(cfg) cfg$parameters[cfg$parameters$parameter == "recruitment_deviation", ]
  # A calendar year matches all its steps.
  y2 <- parameter_values(cfg, "recruitment_deviation", years = 2, init = 0.5)
  expect_identical(dev(y2)$index[dev(y2)$init == 0.5], 5:8)
  # With step_in_year, one step of the year.
  s3 <- parameter_values(cfg, "recruitment_deviation", years = 2, step_in_year = 3, init = 0.5)
  expect_identical(dev(s3)$index[dev(s3)$init == 0.5], 7L)
  # priors() takes the same keys.
  p <- priors(cfg, "recruitment_deviation", years = c(1, 3), prior = "normal", par1 = 0, par2 = 1)
  expect_identical(dev(p)$index[dev(p)$prior %in% "normal"], c(1:4, 9:12))
  # `index` is the model step, as before.
  i <- parameter_values(cfg, "recruitment_deviation", index = 7, init = 0.5)
  expect_identical(dev(i)$index[dev(i)$init == 0.5], 7L)
})

test_that("years and step_in_year errors name the valid range", {
  cfg <- setup_legacy_config("io_yft")
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2021, init = 0),
               "outside the model years 1-64", class = "opal_verb_value")
  expect_error(parameter_values(cfg, "recruitment_deviation", step_in_year = 5, init = 0),
               "outside the steps of a year, 1-4", class = "opal_verb_value")
  expect_error(parameter_values(cfg, "recruitment_deviation", years = 2, index = 5, init = 0),
               "not both", class = "opal_verb_value")
  expect_error(priors(cfg, "catchability", years = 2, prior = "none"),
               "not indexed by step", class = "opal_verb_value")
})

# 5. Seasons within a step -------------------------------------------------------------------

test_that("seasons within a step are refused as out of scope for stage 1a", {
  src <- setup_legacy_sources()$opakapaka
  d <- src$data
  d$n_season <- 2
  expect_error(opal_from_legacy(d, src$calendar), "out of scope for stage 1a",
               class = "opal_legacy_not_imported")
})
