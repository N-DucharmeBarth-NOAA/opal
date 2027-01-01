# Configuration verbs (#244) --------------------------------------------------------------
#
# Key test of stage 1a (CONFIG-SPEC section 6.2): each verb and the
# equivalent direct table edit give identical() configurations.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

verb_data <- function() {
  quiet(opal_data(
    fleets = data.frame(fleet = c("ll", "ps", "survey"), type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", NA)),
    catch = rbind(
      data.frame(fleet = "ll", year = 2001:2003, month = NA, value = c(120, 135, 110),
                 units = "t"),
      data.frame(fleet = "ps", year = 2001:2003, month = 5, value = c(50, 60, 55), units = "t")),
    indices = data.frame(index = "cpue", fleet = "survey", year = 2001:2003, month = 5,
                         value = c(1.2, 1, 0.9), sd_log = 0.2),
    compositions = data.frame(fleet = "ll", type = "length", year = 2002,
                              bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
                              count = c(5, 12, 4))))
}

verb_config <- function(dt = 0.25) {
  quiet(opal_config(verb_data(), dt = dt, catch_method = "harvest_rate"))
}

reset <- function(x) {
  row.names(x) <- NULL
  x
}

# The rows form() writes for a selectivity version (#246: started from the
# compositions, with the default preset's priors), replacing the version's
# rows in place, as the direct edit.
with_selectivity <- function(cfg, quantity, version, form) {
  # The priors are per slot kind, read from the version's form.
  v <- cfg$versions
  v$form[v$quantity == quantity & v$version == version] <- form
  withform <- cfg
  withform$versions <- v
  rows <- .opal_form_priors(withform, .opal_selectivity_rows(withform, quantity, version, form,
                                                             origin = "user")$rows)
  p <- cfg$parameters
  mine <- p$quantity == quantity & p$version %in% version
  .opal_replace_rows(p, mine, rows, .opal_last_row(p$quantity == quantity))
}

test_that("verbs check the configuration and return it", {
  cfg <- verb_config()
  expect_error(timing(list(), "catch", fraction = 0), class = "opal_verb_value")
  expect_s3_class(timing(cfg, "catch", "ll", fraction = 0), "opal_config")
  expect_identical(opal_config(timing(cfg, "catch", "ll", fraction = 0)),
                   timing(cfg, "catch", "ll", fraction = 0))
})

test_that("timing() on catch equals the direct edit, split rows keep their shares", {
  cfg <- verb_config()
  # ll's annual catch is split over the four quarters (split rows); ps has one row.
  out <- timing(cfg, "catch", "ll", fraction = c(0, 0.5), share = c(0.6, 0.4))
  tm <- cfg$timing
  base <- which(tm$process == "catch" & tm$target == "ll" & is.na(tm$year))
  new <- tm[rep(base, 2), ]
  new$fraction <- c(0, 0.5)
  new$share <- c(0.6, 0.4)
  new$origin <- "user"
  tm <- rbind(tm[seq_len(base - 1L), ], new, tm[-seq_len(base), ])
  split <- which(tm$process == "catch" & tm$target == "ll" & !is.na(tm$year))
  rows <- tm[rep(split, each = 2), ]
  rows$fraction <- rep(c(0, 0.5), length(split))
  rows$share <- rows$share * rep(c(0.6, 0.4), length(split))
  rows$origin <- "user"
  tm <- rbind(tm[seq_len(split[1] - 1L), ], rows, tm[-seq_len(max(split)), ])
  expected <- cfg
  expected$timing <- reset(tm)
  expect_identical(out, expected)

  # steps: rows for those steps only, split rows unchanged.
  out <- timing(cfg, "catch", "ps", fraction = 0.25, steps = c(2, 6))
  tm <- cfg$timing
  last <- max(which(tm$process == "catch" & tm$target == "ps"))
  new <- tm[c(last, last), ]
  new$step <- c(2L, 6L)
  new$fraction <- 0.25
  new$origin <- "user"
  expected$timing <- reset(rbind(tm[seq_len(last), ], new, tm[-seq_len(last), ]))
  expect_identical(out, expected)
})

test_that("timing() on observations and spawning equals the direct edit", {
  cfg <- verb_config()
  out <- timing(cfg, "index", "cpue", fraction = 0.4)
  expected <- cfg
  i <- expected$timing$process == "index" & expected$timing$target == "cpue"
  expected$timing$fraction[i] <- 0.4
  expected$timing$origin[i] <- "user"
  expect_identical(out, expected)

  out <- timing(cfg, "spawning", fraction = 0.5)
  expected <- cfg
  i <- expected$timing$process == "spawning"
  expected$timing$fraction[i] <- 0.5
  expected$timing$origin[i] <- "user"
  expect_identical(out, expected)

  out <- timing(cfg, "spawning", "stock", fraction = 0.5, steps = 3)
  expected <- cfg
  i <- which(expected$timing$process == "spawning")
  new <- expected$timing[i, ]
  new$step <- 3L
  new$fraction <- 0.5
  new$origin <- "user"
  expected$timing <- reset(rbind(expected$timing, new))
  expect_identical(out, expected)
})

test_that("timing() messages", {
  cfg <- verb_config()
  expect_error(timing(cfg, "landing", fraction = 0), class = "opal_verb_option")
  expect_error(timing(cfg, "catch", "ll", fraction = 1), class = "opal_verb_fraction")
  expect_error(timing(cfg, "catch", "ll", fraction = 0, fraction_end = 0),
               class = "opal_verb_fraction")
  expect_error(timing(cfg, "catch", "ll", fraction = c(0, 0.5), share = c(0.5, 0.4)),
               class = "opal_verb_share")
  expect_error(timing(cfg, "catch", "ll", fraction = c(0, 0.5)), class = "opal_verb_value")
  expect_error(timing(cfg, "catch", "survey", fraction = 0), class = "opal_verb_unknown_target")
  expect_error(timing(cfg, "catch", "ll", fraction = 0, steps = 99), class = "opal_verb_value")
  expect_silent(timing(cfg, "spawning", fraction = 1))
  out <- timing(cfg, "catch", "ll", fraction = 0, fraction_end = 1)
  expect_true(all(out$timing$fraction_end[out$timing$process == "catch" & out$timing$target %in% "ll"] == 1))
})

test_that("recruitment() equals the direct edit and rewrites deviation rows", {
  cfg <- verb_config()
  out <- recruitment(cfg, deviations = "per_year")
  expected <- cfg
  expected$recruitment$deviations <- "per_year"
  expected$recruitment$origin <- "user"
  p <- expected$parameters
  dev <- p$parameter %in% c("recruitment_deviation", "recruitment_bias_adjustment")
  first <- which(dev)[1]
  rows <- p[p$parameter == "recruitment_deviation", ][1:3, ]
  rows$index <- 1:3
  rows$origin <- "user"
  bias <- p[p$parameter == "recruitment_bias_adjustment", ][1:3, ]
  bias$index <- 1:3
  bias$origin <- "user"
  expected$parameters <- reset(rbind(p[seq_len(first - 1L), ], rows, bias, p[-seq_len(max(which(dev))), ]))
  expect_identical(out, expected)

  # Same count: only the recruitment row changes.
  out <- recruitment(cfg, delay = 1L)
  expected <- cfg
  expected$recruitment$delay <- 1L
  expected$recruitment$origin <- "user"
  expect_identical(out, expected)

  expect_error(recruitment(cfg, pool = "north"), class = "opal_verb_unknown_target")
  expect_error(recruitment(cfg, share = 0.5), class = "opal_verb_share")
  expect_error(recruitment(cfg, fraction = 2), class = "opal_verb_fraction")
  expect_error(recruitment(cfg, deviations = "per_decade"), class = "opal_verb_option")
  expect_error(recruitment(cfg, group = "female"), class = "opal_verb_unknown_target")
})

test_that("spawning() equals the direct edit; a new pool gets its stock-recruit version", {
  cfg <- verb_config()
  out <- spawning(cfg, output = "mature_biomass", fraction = 0.5)
  expected <- cfg
  expected$spawning$output <- "mature_biomass"
  expected$spawning$origin <- "user"
  i <- expected$timing$process == "spawning"
  expected$timing$fraction[i] <- 0.5
  expected$timing$origin[i] <- "user"
  expect_identical(out, expected)

  out <- spawning(cfg, pool = "north", share = 0)
  expected <- cfg
  expected$spawning <- reset(rbind(expected$spawning, data.frame(
    group = "all", pool = "north", output = "spawning_potential", share = 0, origin = "user")))
  expected$versions <- reset(rbind(expected$versions, data.frame(
    quantity = "stock_recruit", version = "north", form = "beverton_holt", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user")))
  expected$version_map <- reset(rbind(expected$version_map, data.frame(
    quantity = "stock_recruit", target = "north", step = NA_integer_, month = NA_integer_, group = "all",
    version = "north", origin = "user")))
  # The new pool spawns at f = 1, after the last spawning row (review N6).
  last <- max(which(cfg$timing$process == "spawning"))
  expected$timing <- reset(rbind(
    cfg$timing[seq_len(last), ],
    .opal_timing_rows("spawning", "north", NA_integer_, NA_integer_, NA_integer_, NA_integer_,
                      1, NA_real_, "user"),
    cfg$timing[-seq_len(last), ]))
  expect_identical(out, expected)
  expect_error(spawning(cfg, output = "eggs"), class = "opal_verb_option")
  expect_error(spawning(cfg, group = "female"), class = "opal_verb_unknown_target")
})

test_that("weights() equals the direct edit, with dispersion rows for Dirichlet", {
  # From the multinomial (the default preset's compositions are
  # Dirichlet-multinomial, #246; weights() back to the multinomial removes
  # their dispersion rows).
  cfg <- weights(verb_config(), "length_composition", distribution = "multinomial")
  expect_false(any(cfg$parameters$quantity == "composition_dispersion"))
  out <- weights(cfg, "length_composition", "ll", lambda = 0.5, var_adjust = 2,
                 add_to_comp = 1e-10, tails = "truncate",
                 distribution = "dirichlet_multinomial")
  expected <- cfg
  i <- expected$likelihood$component == "length_composition"
  expected$likelihood$lambda[i] <- 0.5
  expected$likelihood$var_adjust[i] <- 2
  expected$likelihood$add_to_comp[i] <- 1e-10
  expected$likelihood$tails[i] <- "truncate"
  expected$likelihood$distribution[i] <- "dirichlet_multinomial"
  expected$likelihood$origin[i] <- "user"
  # The row added gets the default preset's prior (0.2.0's normal(0, 2) on log theta).
  theta <- .opal_parameter_rows("composition_dispersion", "length_comp_theta", 1, 0.25,
                                target = "ll", origin = "user")
  theta$prior <- "lognormal"
  theta$prior_par1 <- 1
  theta$prior_par2 <- 2
  # Estimated, as opal_config() writes it under the default preset (#246).
  theta$estimate <- TRUE
  expected$parameters <- reset(rbind(expected$parameters, theta))
  expect_identical(out, expected)
  # Back to multinomial removes the dispersion row.
  back <- weights(out, "length_composition", "ll", distribution = "multinomial")
  expect_identical(back$parameters, cfg$parameters)

  out <- weights(cfg, "index", lambda = 2, use = FALSE)
  expected <- cfg
  i <- expected$likelihood$component == "index"
  expected$likelihood$lambda[i] <- 2
  expected$likelihood$use[i] <- FALSE
  expected$likelihood$origin[i] <- "user"
  expect_identical(out, expected)

  # A target without a row gets one after the component's rows.
  out <- weights(cfg, "length_composition", "ps", lambda = 0)
  row <- .opal_likelihood_rows("length_composition", "ps", origin = "user")
  row$lambda <- 0
  expected <- cfg
  last <- max(which(cfg$likelihood$component == "length_composition"))
  expected$likelihood <- reset(rbind(cfg$likelihood[seq_len(last), ], row,
                                     cfg$likelihood[-seq_len(last), ]))
  expect_identical(out, expected)

  expect_error(weights(cfg, "catch_rate"), class = "opal_verb_option")
  expect_error(weights(cfg, "index", lambda = -1), class = "opal_verb_value")
  expect_error(weights(cfg, "index", var_adjust = 2), class = "opal_verb_value")
  expect_error(weights(cfg, "index", distribution = "normal"), class = "opal_verb_option")
  expect_error(weights(cfg, "index", "nope", lambda = 1), class = "opal_verb_unknown_target")
  expect_error(weights(cfg, "prior", "ll", lambda = 1), class = "opal_verb_value")
  expect_error(weights(cfg, "index", lambda = 1, wrong = 2), class = "opal_verb_value")
  expect_error(weights(cfg, "weight_composition", lambda = 1), class = "opal_verb_no_rows")
})

test_that("priors() and parameter_values() equal the direct edit", {
  cfg <- verb_config()
  out <- priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5)
  expected <- cfg
  i <- expected$parameters$parameter == "catchability"
  expected$parameters$prior[i] <- "lognormal"
  expected$parameters$prior_par1[i] <- expected$parameters$init[i]
  expected$parameters$prior_par2[i] <- 1.5
  expected$parameters$origin[i] <- "user"
  expect_identical(out, expected)
  back <- priors(out, "catchability", prior = "none")
  expect_identical(back$parameters$prior_par1[i], NA_real_)

  out <- parameter_values(cfg, "recruitment_deviation", index = 1:2, init = c(0.1, -0.1),
                          estimate = FALSE, phase = 2)
  expected <- cfg
  i <- which(expected$parameters$parameter == "recruitment_deviation")[1:2]
  expected$parameters$init[i] <- c(0.1, -0.1)
  expected$parameters$estimate[i] <- FALSE
  expected$parameters$phase[i] <- 2L
  expected$parameters$origin[i] <- "user"
  expect_identical(out, expected)

  expect_error(priors(cfg, "growth_k", prior = "normal", par1 = 1, par2 = 1),
               class = "opal_verb_unknown_parameter")
  expect_error(priors(cfg, "catchability", version = "other", prior = "normal", par1 = 1,
                      par2 = 1), class = "opal_verb_no_rows")
  expect_error(priors(cfg, "catchability", prior = "flat"), class = "opal_verb_option")
  expect_error(priors(cfg, "catchability", prior = "normal", par1 = 1),
               class = "opal_verb_value")
  expect_error(parameter_values(cfg, "catchability"), class = "opal_verb_value")
  expect_error(parameter_values(cfg, "catchability", lower = 2, upper = 1),
               class = "opal_verb_value")
  expect_error(parameter_values(cfg, "recruitment_deviation", init = c(1, 2)),
               class = "opal_verb_value")
})

test_that("setting() reads and writes settings as a direct edit", {
  cfg <- verb_config()
  expect_identical(setting(cfg, "growth_plus_group"), "none")
  expect_null(setting(cfg, "n_age"))
  out <- setting(cfg, "catch_newton_steps", 5)
  expected <- cfg
  expected$settings$value[[which(expected$settings$setting == "catch_newton_steps")]] <- 5L
  expect_identical(out, expected)
  expect_message(setting(cfg, "catch_method", "pope"), class = "opal_config_catch_method_stage")
  expect_error(setting(cfg, "dt", 1), class = "opal_verb_setting_read_only")
  expect_error(setting(cfg, "length_bin_width", 2), class = "opal_verb_setting_read_only")
  # The configuration format (R1): read, never written.
  expect_identical(setting(cfg, "config_format"), .opal_config_format)
  expect_error(setting(cfg, "config_format", 2L), class = "opal_verb_setting_read_only")
  no_format <- cfg
  no_format$settings <- no_format$settings[no_format$settings$setting != "config_format", ]
  expect_error(setting(no_format, "config_format", 1L), class = "opal_verb_setting_read_only")
  expect_error(setting(cfg, "newton_steps", 2), class = "opal_verb_unknown_setting")
  expect_error(setting(cfg, "catch_method", "baranov"), class = "opal_setup_setting")
  expect_error(setting(cfg, "catch_method", "pope", target = "ll"), class = "opal_setup_setting")
})

test_that("initial_state() equals the direct edit", {
  cfg <- verb_config()
  out <- initial_state(cfg, "equilibrium_catch", initial_f = c(ps = 0.2), depletion = 0.6)
  expected <- cfg
  expected$settings$value[[which(expected$settings$setting == "initial_state")]] <-
    "equilibrium_catch"
  expected$parameters <- reset(rbind(
    expected$parameters,
    .opal_parameter_rows("initial_state", "initial_f", 0.2, 0.25, target = "ps",
                         origin = "user"),
    .opal_parameter_rows("initial_state", "initial_depletion", 0.6, 0.25, origin = "user")))
  expect_identical(out, expected)
  expect_equal(.opal_parameter_to_engine(0.2, "initial_f", 0.25), log(0.05))
  expect_error(initial_state(cfg, deviations = TRUE), class = "opal_verb_value")
  dev <- initial_state(cfg, deviations = c(0.1, 0, -0.1))
  expect_identical(dev$parameters$init[dev$parameters$parameter == "initial_deviation"],
                   c(0.1, 0, -0.1))
  expect_identical(initial_state(dev, deviations = FALSE)$parameters, cfg$parameters)
  expect_error(initial_state(cfg, "spin"), class = "opal_verb_option")
  expect_error(initial_state(cfg, initial_f = c(survey = 0.1)),
               class = "opal_verb_unknown_target")
})

test_that("partition() and move() write the partition and movement rows", {
  cfg <- verb_config()
  out <- partition(cfg, sex = TRUE, areas = c("north", "south"))
  expect_identical(out$partitions$partition,
                   c("female_north", "male_north", "female_south", "male_south"))
  expected <- cfg
  expected$partitions <- data.frame(
    partition = c("female_north", "male_north", "female_south", "male_south"),
    sex = c("female", "male", "female", "male"), area = rep(c("north", "south"), each = 2),
    morph = NA_character_, natal_origin = NA_character_, origin = "user")
  expected$partition_groups <- data.frame(
    group = c(rep("all", 4), "female", "female", "male", "male", "north", "north", "south",
              "south"),
    partition = c("female_north", "male_north", "female_south", "male_south",
                  "female_north", "female_south", "male_north", "male_south",
                  "female_north", "male_north", "female_south", "male_south"),
    origin = "user")
  expect_identical(out, expected)
  expect_identical(partition(out)$partitions$partition, "all")
  expect_error(partition(cfg, areas = c("a", "a")), class = "opal_verb_value")
  expect_error(partition(cfg, sex = "both"), class = "opal_verb_option")

  moved <- move(out, from = "north", to = "south", fraction = 0.5)
  expected <- out
  expected$timing <- reset(rbind(expected$timing, .opal_timing_rows(
    "movement", NA_character_, NA_integer_, NA_integer_, NA_integer_, NA_integer_, 0.5,
    NA_real_, "user")))
  expected$versions <- reset(rbind(expected$versions, data.frame(
    quantity = "movement", version = "base", form = "matrix", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user")))
  expected$version_map <- reset(rbind(expected$version_map, data.frame(
    quantity = "movement", target = NA_character_, step = NA_integer_, month = NA_integer_,
    group = "all", version = "base", origin = "user")))
  expected$parameters <- reset(rbind(expected$parameters, .opal_parameter_rows(
    "movement", "movement", 0.1, 0.25, version = "base", target = "south", group = "north",
    index = 1L, estimate = TRUE, origin = "user")))
  expect_identical(moved, expected)
  # Keyed by name (R2): the areas in another order give the same rows.
  reordered <- move(partition(cfg, sex = TRUE, areas = c("south", "north")),
                    from = "north", to = "south", fraction = 0.5)
  expect_identical(reordered$parameters, moved$parameters)
  expect_identical(reordered$version_map, moved$version_map)
  # Moving a pair again replaces its row.
  again <- move(moved, from = "north", to = "south", fraction = 0.5)
  expect_identical(again$parameters, moved$parameters)
  expect_error(move(out, "north", "east"), class = "opal_verb_unknown_target")
  expect_error(move(out, "north", "north"), class = "opal_verb_value")
})

test_that("form() writes the form and its default rows", {
  cfg <- verb_config()
  out <- form(cfg, "selectivity_length", "ll", "double_normal")
  expected <- cfg
  i <- expected$versions$quantity == "selectivity_length" & expected$versions$version == "ll"
  expected$versions$form[i] <- "double_normal"
  expected$versions$origin[i] <- "user"
  expected$parameters <- with_selectivity(cfg, "selectivity_length", "ll", "double_normal")
  # The age component was already "none": it is left unchanged.
  expect_identical(out, expected)
  p <- out$parameters[out$parameters$version %in% "ll", ]
  expect_identical(p$estimate, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
  # Natural units: the engine's bounds (-7 to 7; -10 on start and end) and
  # starts (-9) as natural values of the slots.
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  kinds <- .opal_form_slots("selectivity_length", "double_normal")$kind
  expect_equal(p$lower, .opal_sel_to_natural(c(-7, -7, -7, -7, -10, -10), kinds, grid$mu, grid$s))
  expect_equal(p$upper, .opal_sel_to_natural(rep(7, 6), kinds, grid$mu, grid$s))
  expect_equal(sel_engine(out, p)[5:6], c(-9, -9))

  # Switching to age-based selectivity turns the length component off.
  age <- form(setting(out, "n_age", 12L), "selectivity_age", "ll", "logistic")
  v <- age$versions
  expect_identical(v$form[v$version == "ll"], c("none", "logistic"))
  p <- age$parameters[age$parameters$parameter == "selectivity" &
                        age$parameters$version == "ll", ]
  expect_identical(unique(p$quantity), "selectivity_age")
  expect_identical(p$estimate, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))

  # A mirrored target: the shared version changes, with a message.
  mirrored <- vary(cfg, "selectivity_length", "ps", by = by_mirror("ll"))
  expect_message(form(mirrored, "selectivity_length", "ps", "double_richards"),
                 class = "opal_verb_form_shared")

  cq <- form(cfg, "catchability", "cpue", "analytic")
  expect_false(any(cq$parameters$quantity == "catchability"))
  # Started from the index's scale (#246), as opal_config() does.
  expect_identical(form(cq, "catchability", "cpue", "estimated")$parameters$init[
    form(cq, "catchability", "cpue", "estimated")$parameters$quantity == "catchability"],
    cfg$parameters$init[cfg$parameters$quantity == "catchability"])

  expect_error(form(cfg, "selectivity_length", "ll", "spline"), class = "opal_verb_option")
  expect_error(form(cfg, "selectivity", "ll", "logistic"), class = "opal_verb_unknown_quantity")
  expect_error(form(cfg, "selectivity_length", "nope", "logistic"),
               class = "opal_verb_unknown_target")
  expect_message(form(cfg, "selectivity_age", "ll", "fixed"), class = "opal_verb_form_values")
})

test_that("form() on growth keeps shared rows and adds the new form's", {
  cfg <- verb_config(dt = 1)
  dt <- 1
  # Growth rows as biology() (#246) will write them.
  cfg$versions <- reset(rbind(cfg$versions, data.frame(
    quantity = "growth", version = "base", form = "von_bertalanffy", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user")))
  cfg$version_map <- reset(rbind(cfg$version_map, data.frame(
    quantity = "growth", target = NA_character_, step = NA_integer_, month = NA_integer_, group = "all",
    version = "base", origin = "user")))
  rows <- rbind(
    .opal_parameter_rows("growth", "growth_L1", 20, dt, version = "base", origin = "user"),
    .opal_parameter_rows("growth", "growth_L2", 100, dt, version = "base", origin = "user"),
    .opal_parameter_rows("growth", "growth_k", 0.3, dt, version = "base", origin = "user"),
    .opal_parameter_rows("growth", "growth_ref_age_1", 1, dt, version = "base", origin = "user"),
    .opal_parameter_rows("growth", "growth_ref_age_2", 9, dt, version = "base", origin = "user"))
  cfg$parameters <- reset(rbind(cfg$parameters, rows))
  rich <- form(cfg, "growth", form = "richards")
  expect_identical(rich$parameters$init[rich$parameters$parameter == "growth_richards_b"], 1)
  expect_message(form(rich, "growth", form = "cessation"), class = "opal_verb_form_values")
  ces <- suppressMessages(form(rich, "growth", form = "cessation"))
  p <- ces$parameters
  expect_false(any(p$parameter == "growth_richards_b"))
  expect_identical(p$init[p$parameter == "growth_L0"], 20)
  expect_identical(p$init[p$parameter == "growth_rmax"], 10)
  expect_true(all(p$estimate[p$parameter %in% c("growth_L0", "growth_rmax")]))
  back <- form(ces, "growth", form = "von_bertalanffy")
  expect_identical(back$parameters[back$parameters$quantity == "growth", "parameter"],
                   c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                     "growth_ref_age_2"))
  expect_error(form(cfg, "growth", "ll", "richards"), class = "opal_verb_value")
})

test_that("vary() blocks, seasons, partitions, mirrors and deviations", {
  cfg <- verb_config()
  # Seasons: four catchability versions, one version_map row per step.
  out <- vary(cfg, "catchability", "cpue", by = by_seasons())
  expected <- cfg
  v <- expected$versions
  i <- which(v$quantity == "catchability")
  new <- v[rep(i, 4), ]
  new$version <- paste0("cpue_s", 1:4)
  new$origin <- "user"
  expected$versions <- reset(rbind(v[seq_len(i - 1L), ], new, v[-seq_len(i), ]))
  p <- expected$parameters
  i <- which(p$quantity == "catchability")
  new <- p[rep(i, 4), ]
  new$version <- paste0("cpue_s", 1:4)
  new$origin <- "user"
  expected$parameters <- reset(rbind(p[seq_len(i - 1L), ], new, p[-seq_len(i), ]))
  vm <- expected$version_map
  i <- which(vm$quantity == "catchability")
  n_step <- nrow(cfg$calendar)
  new <- data.frame(quantity = "catchability", target = "cpue", step = seq_len(n_step), month = NA_integer_,
                    group = "all", version = paste0("cpue_s", cfg$calendar$step_in_year),
                    origin = "user")
  expected$version_map <- reset(rbind(vm[seq_len(i - 1L), ], new, vm[-seq_len(i), ]))
  expect_identical(out, expected)

  # Blocks: versions named by the first year of each block.
  out <- vary(cfg, "selectivity_length", "ll", by = by_blocks(2002))
  vm <- out$version_map[out$version_map$quantity == "selectivity_length" &
                          out$version_map$target == "ll", ]
  expect_identical(vm$version, ifelse(cfg$calendar$year < 2002, "ll_2001", "ll_2002"))
  expect_false("ll" %in% out$versions$version[out$versions$quantity == "selectivity_length"])
  expect_error(vary(cfg, "selectivity_length", "ll", by = by_blocks(2001)),
               class = "opal_verb_value")

  # Mirror: ps uses ll's version; ps's own version and rows are removed.
  sel <- suppressMessages(form(cfg, "selectivity_length", c("ll", "ps"), "logistic"))
  out <- vary(sel, "selectivity_length", "ps", by = by_mirror("ll"))
  expected <- sel
  vm <- expected$version_map
  i <- vm$quantity == "selectivity_length" & vm$target == "ps"
  expected$version_map$version[i] <- "ll"
  expected$version_map$origin[i] <- "user"
  v <- expected$versions
  expected$versions <- reset(v[!(v$quantity == "selectivity_length" & v$version == "ps"), ])
  p <- expected$parameters
  expected$parameters <- reset(p[!(p$quantity == "selectivity_length" & p$version %in% "ps"), ])
  expect_identical(out, expected)
  expect_error(vary(out, "selectivity_length", "ll", by = by_mirror("ps")),
               class = "opal_verb_mirror_self")
  expect_error(vary(cfg, "selectivity_length", "ll", by = by_mirror("ll")),
               class = "opal_verb_mirror_self")

  # Deviations.
  out <- vary(cfg, "catchability", "cpue", by = by_devs(years = 2002))
  d <- out$parameters[out$parameters$parameter == "catchability_deviation", ]
  expect_identical(d$index, which(cfg$calendar$year == 2002))
  expect_identical(out$versions$deviation[out$versions$quantity == "catchability"], "iid")
  expect_identical(vary(out, "catchability", "cpue", by = by_devs("none"))$parameters,
                   cfg$parameters)

  # Partitions.
  parted <- partition(cfg, sex = TRUE)
  out <- vary(parted, "selectivity_length", "ll", by = by_partitions(c("female", "male")))
  vm <- out$version_map[out$version_map$quantity == "selectivity_length" &
                          out$version_map$target == "ll", ]
  expect_identical(vm$group, c("all", "female", "male"))
  expect_identical(vm$version, c("ll", "ll_female", "ll_male"))

  expect_error(vary(cfg, "catchability", "cpue", by = "seasons"), class = "opal_verb_by")
  expect_error(vary(cfg, "growth", by = by_seasons()), class = "opal_verb_no_rows")
  expect_error(vary(cfg, "selectivity", "ll", by = by_seasons()),
               class = "opal_verb_unknown_quantity")
})

test_that("process_error() writes deviations on every version", {
  cfg <- verb_config()
  out <- process_error(cfg, "catchability", sigma = 0.1)
  expect_identical(out$versions$effect[out$versions$quantity == "catchability"], "random")
  sd <- out$parameters[out$parameters$parameter == "catchability_deviation_sd", ]
  expect_identical(sd$init, 0.1)
  expect_false(sd$estimate)
  surv <- process_error(cfg, "survival")
  expect_identical(surv$versions$form[surv$versions$quantity == "survival"], "none")
  expect_true(all(surv$parameters$random[surv$parameters$parameter == "survival_deviation"]))
  expect_error(process_error(cfg, "growth"), class = "opal_verb_no_rows")
  expect_error(process_error(cfg, "recruitment"), class = "opal_verb_unknown_quantity")
})

test_that("verbs keep the configuration valid and pipeable", {
  cfg <- verb_config()
  out <- form(cfg, "selectivity_length", "ll", "double_normal")
  out <- vary(out, "selectivity_length", "ps", by = by_mirror("ll"))
  out <- weights(out, "length_composition", "ll", var_adjust = 2, n_cap = NA)
  out <- priors(out, "selectivity", prior = "normal", par1 = 0, par2 = 2)
  out <- parameter_values(out, "selectivity", index = 5:6, init = -5)
  expect_identical(opal_config(out), out)
  expect_silent(.opal_check_structure(out))
})

test_that("summary.opal_config() shows forms, mirrors, weights and settings", {
  cfg <- verb_config()
  # Defaults of the summary equal opal_config()'s.
  s <- cfg$settings
  for (name in names(.opal_settings_defaults)) {
    expect_identical(s$value[[match(name, s$setting)]], .opal_settings_defaults[[name]],
                     info = name)
  }
  cfg <- form(cfg, "selectivity_length", "ll", "double_normal")
  cfg <- vary(cfg, "selectivity_length", "ps", by = by_mirror("ll"))
  cfg <- weights(cfg, "length_composition", "ll", var_adjust = 2)
  cfg <- setting(cfg, "growth_plus_group", "ss3_approximation")
  x <- summary(cfg)
  expect_s3_class(x, "summary.opal_config")
  expect_identical(x$fleets$selectivity[1:2], c("length: double_normal", "length: double_normal"))
  expect_identical(x$fleets$shared_with[1:2], c("ps", "ll"))
  expect_match(x$fleets$length_composition[1], "var_adjust 2")
  expect_identical(x$settings$setting, "growth_plus_group")
  expect_identical(x$n_estimated, sum(cfg$parameters$estimate))
  expect_output(print(x), "Estimated parameters")
  expect_match(x$length_grid, "50-80 cm by 10")
})

# Pre-PR review fixes (S1-S5, N1-N8) ---------------------------------------------------

test_that("timing() on catch twice keeps one split row per data row, step and pulse (S1)", {
  cfg <- verb_config()
  a <- timing(cfg, "catch", "ll", fraction = c(0, 0.5), share = c(0.5, 0.5))
  b <- timing(a, "catch", "ll", fraction = 0.25)
  expected <- cfg
  i <- expected$timing$process == "catch" & expected$timing$target == "ll"
  expected$timing$fraction[i] <- 0.25
  expected$timing$origin[i] <- "user"
  expect_identical(b, expected)
  tm <- b$timing[b$timing$process == "catch", ]
  expect_silent(.opal_check_keys(tm, "timing", c("process", "target", "step", "year", "month",
                                                 "season", "fraction")))
  # Two pulses, then two again: two split rows per data row and step.
  c2 <- timing(a, "catch", "ll", fraction = c(0, 0.5), share = c(0.5, 0.5))
  expect_identical(c2, a)
})

test_that("form() gives a fleet its own 'none' version when the other component is shared (S2)", {
  cfg <- setting(verb_config(), "n_age", 12L)
  m <- vary(cfg, "selectivity_length", "ps", by = by_mirror("ll"))
  expect_message(f <- form(m, "selectivity_age", "ps", "logistic"),
                 class = "opal_verb_form_shared")
  expected <- m
  v <- expected$versions
  j <- v$quantity == "selectivity_age" & v$version == "ps"
  v$form[j] <- "logistic"
  v$origin[j] <- "user"
  last <- max(which(v$quantity == "selectivity_length"))
  v <- rbind(v[seq_len(last), ], data.frame(
    quantity = "selectivity_length", version = "ps", form = "none", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"), v[-seq_len(last), ])
  expected$versions <- reset(v)
  vm <- expected$version_map
  k <- vm$quantity == "selectivity_length" & vm$target == "ps"
  vm$version[k] <- "ps"
  vm$origin[k] <- "user"
  expected$version_map <- vm
  expected$parameters <- with_selectivity(m, "selectivity_age", "ps", "logistic")
  expect_identical(f, expected)
  # ll keeps its active length selectivity.
  v <- f$versions
  expect_identical(v$form[v$quantity == "selectivity_length" & v$version == "ll"], "logistic")
})

test_that("the deviation SD is estimated only for random effects (S3)", {
  cfg <- verb_config()
  sd_estimate <- function(x) {
    x$parameters$estimate[x$parameters$parameter == "catchability_deviation_sd"]
  }
  expect_false(sd_estimate(vary(cfg, "catchability", "cpue", by = by_devs())))
  expect_true(sd_estimate(vary(cfg, "catchability", "cpue", by = by_devs(effect = "random"))))
  expect_false(sd_estimate(process_error(cfg, "catchability", effect = "fixed")))
  expect_true(sd_estimate(process_error(cfg, "catchability")))
})

test_that("vary() with by_devs() and process_error() equal the direct edit (S4)", {
  cfg <- verb_config()
  n_step <- nrow(cfg$calendar)
  q <- max(which(cfg$parameters$quantity == "catchability"))
  with_devs <- function(steps, random, sd_init, sd_estimate, effect) {
    expected <- cfg
    i <- expected$versions$quantity == "catchability"
    expected$versions$deviation[i] <- "iid"
    expected$versions$effect[i] <- effect
    expected$versions$origin[i] <- "user"
    rows <- cfg$parameters[rep(q, length(steps)), ]
    rows$parameter <- "catchability_deviation"
    rows$index <- steps
    rows$init <- 0
    rows$lower <- -Inf
    rows$upper <- Inf
    rows$transform <- "none"
    rows$random <- random
    rows$prior <- "none"
    rows$prior_par1 <- rows$prior_par2 <- NA_real_
    rows$origin <- "user"
    sd <- cfg$parameters[q, ]
    sd$parameter <- "catchability_deviation_sd"
    sd$init <- sd_init
    sd$lower <- 0
    sd$upper <- Inf
    sd$transform <- "log"
    sd$estimate <- sd_estimate
    sd$prior <- "none"
    sd$prior_par1 <- sd$prior_par2 <- NA_real_
    sd$origin <- "user"
    expected$parameters <- reset(rbind(cfg$parameters[seq_len(q), ], rows, sd,
                                       cfg$parameters[-seq_len(q), ]))
    expected
  }
  expect_identical(vary(cfg, "catchability", "cpue", by = by_devs(years = 2002)),
                   with_devs(5:8, FALSE, 0.2, FALSE, "fixed"))
  expect_identical(vary(cfg, "catchability", "cpue", by = by_devs(effect = "random")),
                   with_devs(seq_len(n_step), TRUE, 0.2, TRUE, "random"))
  expect_identical(process_error(cfg, "catchability", sigma = 0.1),
                   with_devs(seq_len(n_step), TRUE, 0.1, FALSE, "random"))
})

test_that("vary() with by_blocks() and by_partitions() equal the direct edit (S4)", {
  cfg <- suppressMessages(form(verb_config(), "selectivity_length", "ll", "logistic"))
  p <- cfg$parameters
  j <- which(p$quantity == "selectivity_length" & p$version %in% "ll")
  copy_rows <- function(names) {
    out <- do.call(rbind, lapply(names, function(n) {
      r <- p[j, ]
      r$version <- n
      r
    }))
    out$origin <- "user"
    reset(rbind(p[seq_len(max(j)), ], out, p[-seq_len(max(j)), ]))
  }
  copy_version <- function(x, names) {
    v <- x$versions
    i <- which(v$quantity == "selectivity_length" & v$version == "ll")
    new <- v[rep(i, length(names)), ]
    new$version <- names
    new$origin <- "user"
    v <- rbind(v[seq_len(i), ], new, v[-seq_len(i), ])
    v
  }

  out <- vary(cfg, "selectivity_length", "ll", by = by_blocks(2002))
  expected <- cfg
  v <- copy_version(cfg, c("ll_2001", "ll_2002"))
  expected$versions <- reset(v[!(v$quantity == "selectivity_length" & v$version == "ll"), ])
  pp <- copy_rows(c("ll_2001", "ll_2002"))
  expected$parameters <- reset(pp[!(pp$quantity == "selectivity_length" & pp$version %in% "ll"), ])
  vm <- cfg$version_map
  k <- which(vm$quantity == "selectivity_length" & vm$target == "ll")
  new <- data.frame(quantity = "selectivity_length", target = "ll",
                    step = seq_len(nrow(cfg$calendar)), month = NA_integer_, group = "all",
                    version = ifelse(cfg$calendar$year < 2002, "ll_2001", "ll_2002"),
                    origin = "user")
  expected$version_map <- reset(rbind(vm[seq_len(k - 1L), ], new, vm[-seq_len(k), ]))
  expect_identical(out, expected)

  parted <- partition(cfg, sex = TRUE)
  out <- vary(parted, "selectivity_length", "ll", by = by_partitions(c("female", "male")))
  expected <- parted
  expected$versions <- reset(copy_version(parted, c("ll_female", "ll_male")))
  expected$parameters <- copy_rows(c("ll_female", "ll_male"))
  vm <- parted$version_map
  k <- which(vm$quantity == "selectivity_length" & vm$target == "ll")
  new <- data.frame(quantity = "selectivity_length", target = "ll", step = NA_integer_, month = NA_integer_,
                    group = c("female", "male"), version = c("ll_female", "ll_male"),
                    origin = "user")
  expected$version_map <- reset(rbind(vm[seq_len(k), ], new, vm[-seq_len(k), ]))
  expect_identical(out, expected)
})

test_that("form() double Richards and growth forms equal the direct edit (S4)", {
  cfg <- verb_config()
  out <- form(cfg, "selectivity_length", "ll", "double_richards")
  expected <- cfg
  i <- expected$versions$version == "ll"
  expected$versions$form[i] <- c("double_richards", "none")
  expected$versions$origin[i] <- c("user", "default")
  expected$parameters <- with_selectivity(cfg, "selectivity_length", "ll", "double_richards")
  expect_identical(out, expected)
  sel <- out$parameters[out$parameters$version %in% "ll", ]
  expect_identical(sel$estimate, c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(sel_engine(out, sel)[c(3, 6)], c(0, 0))

  # Growth with n_age and CV rows: the cessation and SD starts by opal
  # 0.2.0's rules (legacy preset; the default preset's cessation start and
  # priors are #246's, test-config-biology.R).
  cfg <- setting(verb_config(dt = 1), "n_age", 10)
  cfg$settings$value[[which(cfg$settings$setting == "preset")]] <- "legacy"
  cfg$versions <- reset(rbind(cfg$versions, data.frame(
    quantity = c("growth", "growth_variability"), version = "base",
    form = c("von_bertalanffy", "cv"), basis = NA_character_, deviation = "none",
    effect = "fixed", origin = "user")))
  cfg$version_map <- reset(rbind(cfg$version_map, data.frame(
    quantity = c("growth", "growth_variability"), target = NA_character_, step = NA_integer_, month = NA_integer_,
    group = "all", version = "base", origin = "user")))
  rows <- function(quantity, parameter, init, estimate = FALSE) {
    .opal_parameter_rows(quantity, parameter, init, 1, version = "base", estimate = estimate,
                         origin = "user")
  }
  cfg$parameters <- reset(rbind(
    cfg$parameters,
    rows("growth", "growth_L1", 20), rows("growth", "growth_L2", 100),
    rows("growth", "growth_k", 0.3), rows("growth", "growth_ref_age_1", 1),
    rows("growth", "growth_ref_age_2", 9),
    rows("growth_variability", "growth_cv_1", 0.1),
    rows("growth_variability", "growth_cv_2", 0.08)))
  g <- which(cfg$parameters$quantity == "growth")
  out <- form(cfg, "growth", form = "cessation")
  expected <- cfg
  expected$versions$form[expected$versions$quantity == "growth"] <- "cessation"
  expected$parameters <- reset(rbind(
    cfg$parameters[seq_len(min(g) - 1L), ], cfg$parameters[g, ],
    rows("growth", "growth_L0", 20, TRUE), rows("growth", "growth_rmax", 10, TRUE),
    rows("growth", "growth_k_cessation", 1, TRUE), rows("growth", "growth_t50", 5.5, TRUE),
    cfg$parameters[-seq_len(max(g)), ]))
  expect_identical(out, expected)

  out <- suppressMessages(form(cfg, "growth_variability", form = "sd"))
  expected <- cfg
  expected$versions$form[expected$versions$quantity == "growth_variability"] <- "sd"
  expected$parameters <- reset(rbind(cfg$parameters,
                                     rows("growth_variability", "growth_sd_1", 0.1 * 20),
                                     rows("growth_variability", "growth_sd_2", 0.08 * 100)))
  expect_identical(out, expected)
})

test_that("initial_state(deviations = ) and timing(index, steps = ) equal the direct edit (S4)", {
  cfg <- setting(verb_config(), "n_age", 3)
  out <- initial_state(cfg, deviations = TRUE)
  expected <- cfg
  dev <- cfg$parameters[rep(1L, 6), ]
  dev$prior <- "none"
  dev$prior_par1 <- dev$prior_par2 <- NA_real_
  dev$quantity <- "initial_state"
  dev$parameter <- rep(c("initial_deviation", "initial_bias_adjustment"), each = 3)
  dev$version <- NA_character_
  dev$index <- rep(1:3, 2)
  # #379: deviations fixed at 0 get a bias adjustment of 0.
  dev$init <- rep(0, 6)
  dev$lower <- rep(c(-5, -Inf), each = 3)
  dev$upper <- rep(c(5, Inf), each = 3)
  dev$estimate <- FALSE
  dev$transform <- "none"
  dev$origin <- "user"
  expected$parameters <- reset(rbind(cfg$parameters, dev))
  expect_identical(out, expected)

  out <- timing(cfg, "index", "cpue", fraction = 0.4, steps = 2)
  expected <- cfg
  i <- which(cfg$timing$process == "index" & cfg$timing$step == 2L)
  expect_length(i, 1L)
  expected$timing$fraction[i] <- 0.4
  expected$timing$origin[i] <- "user"
  expect_identical(out, expected)
})

test_that("setting() sets a read-only setting that has no row yet (S5)", {
  cfg <- verb_config()
  out <- setting(cfg, "n_age", 10)
  expected <- cfg
  s <- cfg$settings
  expected$settings <- .opal_data_frame(list(
    setting = c(s$setting, "n_age"), target = c(s$target, NA_character_),
    value = c(s$value, list(10L))), nrow(s) + 1L)
  expect_identical(out, expected)
  expect_error(setting(out, "n_age", 12), class = "opal_verb_setting_read_only")
  expect_error(setting(cfg, "min_age", 1), "rebuild the configuration with opal_config(min_age = )", fixed = TRUE)
})

test_that("move() writes rates into every movement version in use (N1)", {
  cfg <- partition(verb_config(), areas = c("north", "south"))
  m <- move(cfg, "north", "south")
  m <- vary(m, "movement", by = by_seasons())
  m2 <- move(m, "south", "north")
  v <- m2$versions$version[m2$versions$quantity == "movement"]
  expect_identical(v, paste0("base_s", 1:4))
  r <- m2$parameters[m2$parameters$parameter == "movement" & m2$parameters$group == "south", ]
  expect_identical(r$version, paste0("base_s", 1:4))
  expect_identical(r$index, rep(1L, 4))
  expect_identical(r$target, rep("north", 4))
})

test_that("weights() puts dispersion rows after the last dispersion row (N2)", {
  # From the multinomial (no dispersion rows; #246's default is the
  # Dirichlet-multinomial).
  mn <- weights(verb_config(), "length_composition", distribution = "multinomial")
  d <- weights(mn, "length_composition", "ll", distribution = "dirichlet")
  d <- initial_state(d, depletion = 0.5)
  d <- weights(d, "length_composition", "ps", distribution = "dirichlet")
  p <- d$parameters
  expect_identical(p$target[p$quantity == "composition_dispersion"], c("ll", "ps"))
  expect_identical(which(p$quantity == "composition_dispersion"), nrow(p) - 2:1)
})

test_that("vary() refuses targets with several or shared versions and names after the target (N3)", {
  cfg <- verb_config()
  s <- vary(cfg, "catchability", "cpue", by = by_seasons())
  expect_error(vary(s, "catchability", "cpue", by = by_blocks(2002)), class = "opal_verb_value")
  m <- vary(cfg, "selectivity_length", "ps", by = by_mirror("ll"))
  expect_error(vary(m, "selectivity_length", "ll", by = by_blocks(2002)), class = "opal_verb_value")
  expect_error(vary(m, "selectivity_length", "ps", by = by_seasons()), class = "opal_verb_value")
  renamed <- cfg
  renamed$versions$version[renamed$versions$quantity == "catchability"] <- "q"
  renamed$version_map$version[renamed$version_map$quantity == "catchability"] <- "q"
  renamed$parameters$version[renamed$parameters$quantity == "catchability"] <- "q"
  out <- vary(renamed, "catchability", "cpue", by = by_seasons())
  expect_identical(out$versions$version[out$versions$quantity == "catchability"],
                   paste0("cpue_s", 1:4))
})

test_that("summary() counts random effects separately (N4)", {
  cfg <- process_error(verb_config(), "catchability")
  x <- summary(cfg)
  p <- cfg$parameters
  expect_identical(x$n_random, sum(p$estimate & p$random))
  expect_identical(x$n_random, nrow(cfg$calendar))
  expect_identical(x$n_estimated, sum(p$estimate & !p$random))
  expect_output(print(x), "random effects")
})

test_that("form() with an unchanged form says the rows are reset (N8)", {
  cfg <- verb_config()
  # The default version has its rows (#246), so they are reset; a version
  # with no rows has nothing to reset and says nothing (review 2, N2).
  expect_message(first <- form(cfg, "selectivity_length", "ll", "logistic"),
                 class = "opal_verb_form_reset")
  expect_identical(first$parameters, with_selectivity(cfg, "selectivity_length", "ll",
                                                      "logistic"))
  bare <- cfg
  bare$parameters <- bare$parameters[!(bare$parameters$version %in% "ll"), ]
  expect_no_message(form(bare, "selectivity_length", "ll", "logistic"))
  expect_no_message(form(cfg, "selectivity_length", "ll", "double_normal"))
})

test_that("form(\"fixed\") on length selectivity writes selectivity_at_length rows", {
  cfg <- verb_config()
  out <- form(cfg, "selectivity_length", "ll", "fixed")
  expected <- cfg
  i <- expected$versions$version == "ll"
  expected$versions$form[i] <- c("fixed", "none")
  expected$versions$origin[i] <- c("user", "default")
  n_bin <- setting(cfg, "length_bin_count")
  expect_identical(n_bin, 3L)
  rows <- cfg$parameters[rep(1L, n_bin), ]
  rows$prior <- "none"
  rows$prior_par1 <- rows$prior_par2 <- NA_real_
  rows$quantity <- "selectivity_length"
  rows$parameter <- "selectivity_at_length"
  rows$version <- "ll"
  rows$index <- seq_len(n_bin)
  rows$init <- 1
  rows$transform <- "none"
  rows$lower <- -Inf
  rows$upper <- Inf
  rows$estimate <- FALSE
  rows$origin <- "user"
  mine <- cfg$parameters$quantity == "selectivity_length" & cfg$parameters$version %in% "ll"
  expected$parameters <- .opal_replace_rows(cfg$parameters, mine, rows)
  expect_identical(out, expected)
  expect_identical(.opal_parameter_spec_get("selectivity_at_length")$quantity,
                   "selectivity_length")
})

# Copilot review of PR #282 -----------------------------------------------------------

growth_config <- function(dt) {
  cfg <- verb_config(dt = dt)
  cfg$versions <- reset(rbind(cfg$versions, data.frame(
    quantity = c("growth", "growth_variability"), version = "base",
    form = c("von_bertalanffy", "cv"), basis = NA_character_, deviation = "none",
    effect = "fixed", origin = "user")))
  cfg$version_map <- reset(rbind(cfg$version_map, data.frame(
    quantity = c("growth", "growth_variability"), target = NA_character_, step = NA_integer_, month = NA_integer_,
    group = "all", version = "base", origin = "user")))
  rows <- function(quantity, parameter, init) {
    .opal_parameter_rows(quantity, parameter, init, dt, version = "base", origin = "user")
  }
  cfg$parameters <- reset(rbind(
    cfg$parameters, rows("growth", "growth_L1", 20), rows("growth", "growth_L2", 100),
    rows("growth", "growth_k", 0.3), rows("growth_variability", "growth_cv_1", 0.1),
    rows("growth_variability", "growth_cv_2", 0.08)))
  cfg
}

test_that("form() switches off the other component for every fleet sharing the version", {
  cfg <- verb_config()
  m <- vary(cfg, "selectivity_age", "ps", by = by_mirror("ll"))
  f <- suppressMessages(form(m, "selectivity_age", "ps", "logistic"))
  v <- f$versions
  form_of <- function(q, fleet) {
    vm <- f$version_map
    version <- vm$version[vm$quantity == q & vm$target == fleet]
    v$form[v$quantity == q & v$version == version]
  }
  for (fleet in c("ll", "ps")) {
    expect_identical(form_of("selectivity_age", fleet), "logistic")
    expect_identical(form_of("selectivity_length", fleet), "none")
  }
})

test_that("form() double normal starts lie inside their bounds", {
  out <- form(verb_config(), "selectivity_length", "ll", "double_normal")
  p <- out$parameters[out$parameters$parameter == "selectivity" &
                        out$parameters$version == "ll", ]
  expect_true(all(p$init >= p$lower & p$init <= p$upper))
  grid <- .opal_sel_grid(out, "selectivity_length")
  kinds <- .opal_form_slots("selectivity_length", "double_normal")$kind
  expect_equal(p$lower, .opal_sel_to_natural(c(-7, -7, -7, -7, -10, -10), kinds, grid$mu, grid$s))
  expect_equal(p$upper, .opal_sel_to_natural(rep(7, 6), kinds, grid$mu, grid$s))
})

test_that("form() with the current growth form resets the form's own rows", {
  rich <- form(growth_config(1), "growth", form = "richards")
  edited <- parameter_values(rich, "growth_richards_b", init = 2)
  edited <- priors(edited, "growth_richards_b", prior = "normal", par1 = 2, par2 = 0.5)
  expect_message(back <- form(edited, "growth", form = "richards"),
                 class = "opal_verb_form_reset")
  expect_identical(back, rich)
})

test_that("form() reads growth-variability inputs from each version's own rows", {
  cfg <- growth_config(0.25)
  cfg <- vary(cfg, "growth_variability", by = by_seasons())
  cfg <- parameter_values(cfg, "growth_cv_1", version = "base_s2", init = 0.2)
  out <- suppressMessages(form(cfg, "growth_variability", form = "sd"))
  p <- out$parameters[out$parameters$parameter == "growth_sd_1", ]
  expect_identical(p$version, paste0("base_s", 1:4))
  expect_identical(p$init, c(0.1, 0.2, 0.1, 0.1) * 20)
})

test_that("partition() rejects level names that give the same partition name", {
  cfg <- verb_config()
  expect_error(partition(cfg, areas = c("north_east", "north"), morphs = c("small", "east_small")),
               class = "opal_verb_value")
})

# Review of the Copilot fixes (review 2) -------------------------------------------------

test_that("by_mirror() keeps one active selectivity component, in both orders (S1)", {
  cfg <- verb_config()
  active <- function(x, fleet) {
    vm <- x$version_map
    v <- x$versions
    vapply(c("selectivity_length", "selectivity_age"), function(q) {
      version <- vm$version[vm$quantity == q & vm$target == fleet]
      v$form[v$quantity == q & v$version == version] != "none"
    }, logical(1))
  }
  # ll age-based; ps (length logistic) mirrors ll's age selectivity.
  a <- suppressMessages(form(cfg, "selectivity_age", "ll", "logistic"))
  b <- vary(a, "selectivity_age", "ps", by = by_mirror("ll"))
  expect_identical(unname(active(b, "ps")), c(FALSE, TRUE))
  expect_identical(unname(active(b, "ll")), c(FALSE, TRUE))
  # Reverse: ps age-based; ps then mirrors ll's (active) length selectivity.
  c1 <- suppressMessages(form(cfg, "selectivity_age", "ps", "logistic"))
  d <- vary(c1, "selectivity_length", "ps", by = by_mirror("ll"))
  expect_identical(unname(active(d, "ps")), c(TRUE, FALSE))
  expect_identical(unname(active(d, "ll")), c(TRUE, FALSE))
  # Direct edit for the first order.
  expected <- a
  vm <- expected$version_map
  k <- vm$quantity == "selectivity_age" & vm$target == "ps"
  vm$version[k] <- "ll"
  vm$origin[k] <- "user"
  expected$version_map <- vm
  v <- expected$versions
  v <- v[!(v$quantity == "selectivity_age" & v$version == "ps"), ]
  j <- v$quantity == "selectivity_length" & v$version == "ps"
  v$form[j] <- "none"
  v$origin[j] <- "user"
  expected$versions <- reset(v)
  # ps's length component is switched off with its rows (#246 writes them).
  pp <- expected$parameters
  expected$parameters <- reset(pp[!(pp$quantity == "selectivity_length" &
                                      pp$version %in% "ps"), ])
  expect_identical(b, expected)
})

test_that("a same-form growth reset keeps form rows that have no default (S2)", {
  g <- growth_config(1)
  c1 <- suppressMessages(form(g, "growth", form = "cessation"))
  expect_false(any(c1$parameters$parameter == "growth_t50"))
  c1$parameters <- reset(rbind(c1$parameters, .opal_parameter_rows(
    "growth", "growth_t50", 4, 1, version = "base", estimate = TRUE, origin = "user")))
  expect_message(c2 <- withCallingHandlers(
    form(c1, "growth", form = "cessation"),
    opal_verb_form_values = function(m) invokeRestart("muffleMessage")),
    class = "opal_verb_form_reset")
  t50 <- c2$parameters[c2$parameters$parameter == "growth_t50", ]
  expect_identical(t50$init, 4)
})

test_that("form() over a mirror sets a shared version once, without a reset message (N1)", {
  cfg <- vary(verb_config(), "selectivity_length", "ps", by = by_mirror("ll"))
  cfg <- suppressMessages(form(cfg, "selectivity_length", "ll", "logistic"))
  expect_no_condition(out <- withCallingHandlers(
    form(cfg, "selectivity_length", form = "double_normal"),
    opal_verb_form_shared = function(m) invokeRestart("muffleMessage")))
  expect_identical(sum(out$parameters$version %in% "ll"), 6L)
})

test_that("verb_form_reset only when rows are reset (N2, N3)", {
  g <- growth_config(1)
  expect_no_message(form(g, "growth", form = "von_bertalanffy"))
  expect_no_message(form(g, "growth_variability", form = "cv"))
  m <- form(verb_config(), "natural_mortality", form = "vector", basis = "age")
  m$parameters <- reset(rbind(m$parameters, .opal_parameter_rows(
    "natural_mortality", "natural_mortality", c(0.4, 0.3), 0.25, version = "base",
    index = 1:2, origin = "user")))
  expect_no_message(kept <- form(m, "natural_mortality", form = "vector"))
  expect_identical(kept$parameters$init[kept$parameters$quantity == "natural_mortality"],
                   c(0.4, 0.3))
})

test_that("growth inputs pair seasonal versions by name; cessation is per version (N3)", {
  g <- growth_config(0.25)
  g <- vary(g, "growth", by = by_seasons())
  g <- vary(g, "growth_variability", by = by_seasons())
  g <- parameter_values(g, "growth_L1", version = "base_s3", init = 30)
  out <- suppressMessages(form(g, "growth_variability", form = "sd"))
  p <- out$parameters[out$parameters$parameter == "growth_sd_1", ]
  expect_identical(p$version, paste0("base_s", 1:4))
  expect_identical(p$init, c(20, 20, 30, 20) * 0.1)
  # One cessation growth version: only its variability version lacks SD starts.
  h <- g
  h$versions$form[h$versions$quantity == "growth" & h$versions$version == "base_s2"] <-
    "cessation"
  expect_message(out <- withCallingHandlers(
    form(h, "growth_variability", form = "sd"),
    opal_verb_form_shared = function(m) invokeRestart("muffleMessage")),
    class = "opal_verb_form_values")
  p <- out$parameters[out$parameters$parameter == "growth_sd_1", ]
  expect_identical(p$version, paste0("base_s", c(1, 3, 4)))
})

# slot = on selectivity (#337; CONFIG-SPEC 5.12a) -------------------------------------------

test_that("parameter_values() and priors() take slot names in natural units", {
  cfg <- form(verb_config(), "selectivity_length", "ll", "double_normal")
  rows <- function(x, slot) {
    p <- x$parameters
    p[p$parameter == "selectivity" & p$version == "ll" &
        p$index == match(slot, .opal_form_slots("selectivity_length", "double_normal")$slot), ]
  }
  out <- parameter_values(cfg, "selectivity", version = "ll", slot = "peak", init = 65,
                          lower = 40, upper = 90)
  expect_equal(rows(out, "peak")[c("init", "lower", "upper")], 
               data.frame(init = 65, lower = 40, upper = 90), ignore_attr = TRUE)
  # The same rows by index.
  by_index <- parameter_values(cfg, "selectivity", version = "ll", index = 1L, init = 65,
                               lower = 40, upper = 90)
  expect_identical(out$parameters, by_index$parameters)
  # A vector of names is matched to the values in the order given.
  two <- parameter_values(cfg, "selectivity", version = "ll",
                          slot = c("start", "peak"), init = c(0.01, 70))
  expect_equal(rows(two, "start")$init, 0.01)
  expect_equal(rows(two, "peak")$init, 70)
  # priors(): the logit-normal prior of a probability, a lognormal of a width.
  pr <- priors(cfg, "selectivity", version = "ll", slot = "plateau_fraction",
               prior = "logitnormal", par1 = 0.1, par2 = 1.5)
  expect_identical(rows(pr, "plateau_fraction")$prior, "logitnormal")
  pr <- priors(pr, "selectivity", version = "ll", slot = "peak", prior = "normal", par1 = 120,
               par2 = 30)
  expect_equal(rows(pr, "peak")[c("prior_par1", "prior_par2")], data.frame(prior_par1 = 120,
                                                                             prior_par2 = 30),
               ignore_attr = TRUE)
  # Errors: both slot and index; a name not in the form; duplicates; no slots.
  expect_error(parameter_values(cfg, "selectivity", version = "ll", slot = "peak", index = 1L,
                                init = 1), class = "opal_verb_value", regexp = "slot")
  expect_error(parameter_values(cfg, "selectivity", version = "ll", slot = "l50", init = 1),
               class = "opal_verb_value", regexp = "'l50' is not a slot of form \"double_normal\"")
  expect_error(parameter_values(cfg, "selectivity", version = "ll", slot = c("peak", "peak"),
                                init = 1:2), class = "opal_verb_value", regexp = "duplicates")
  expect_error(parameter_values(cfg, "B0", slot = "peak", init = 1), class = "opal_verb_value")
  expect_error(priors(cfg, "selectivity", version = "ll", slot = "peak", prior = "student",
                      par1 = 1, par2 = 1), class = "opal_verb_value")
  expect_error(parameter_values(cfg, "selectivity", version = "ll", slot = "Peak", init = 1),
               class = "opal_verb_value")
  # Several versions of different forms: every name must exist in each.
  both <- form(cfg, "selectivity_length", "ps", "logistic")
  expect_error(parameter_values(both, "selectivity", slot = "peak", init = 1),
               class = "opal_verb_value", regexp = "version 'ps'")
})
