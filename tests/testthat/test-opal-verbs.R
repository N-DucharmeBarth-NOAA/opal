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
    quantity = "stock_recruit", target = "north", step = NA_integer_, group = "all",
    version = "north", origin = "user")))
  expect_identical(out, expected)
  expect_error(spawning(cfg, output = "eggs"), class = "opal_verb_option")
  expect_error(spawning(cfg, group = "female"), class = "opal_verb_unknown_target")
})

test_that("weights() equals the direct edit, with dispersion rows for Dirichlet", {
  cfg <- verb_config()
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
  expected$parameters <- reset(rbind(expected$parameters, .opal_parameter_rows(
    "composition_dispersion", "length_comp_theta", 1, 0.25, target = "ll", origin = "user")))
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
    quantity = "movement", target = NA_character_, step = NA_integer_, group = "all",
    version = "base", origin = "user")))
  expected$parameters <- reset(rbind(expected$parameters, .opal_parameter_rows(
    "movement", "movement", 0.1, 0.25, version = "base", group = "north", index = 2L,
    estimate = TRUE, origin = "user")))
  expect_identical(moved, expected)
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
  expected$parameters <- reset(rbind(expected$parameters, .opal_parameter_rows(
    "selectivity_length", "selectivity", c(0, 0, 0, 0, -9, -9), 0.25, version = "ll",
    index = 1:6, estimate = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE), origin = "user")))
  # The age component was already "none": its row is rewritten as "none".
  j <- expected$versions$quantity == "selectivity_age" & expected$versions$version == "ll"
  expected$versions$origin[j] <- "user"
  expect_identical(out, expected)

  # Switching to age-based selectivity turns the length component off.
  age <- form(out, "selectivity_age", "ll", "logistic")
  v <- age$versions
  expect_identical(v$form[v$version == "ll"], c("none", "logistic"))
  p <- age$parameters[age$parameters$parameter == "selectivity", ]
  expect_identical(unique(p$quantity), "selectivity_age")
  expect_identical(p$estimate, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))

  # A mirrored target: the shared version changes, with a message.
  mirrored <- vary(cfg, "selectivity_length", "ps", by = mirror("ll"))
  expect_message(form(mirrored, "selectivity_length", "ps", "double_richards"),
                 class = "opal_verb_form_shared")

  cq <- form(cfg, "catchability", "cpue", "analytic")
  expect_false(any(cq$parameters$quantity == "catchability"))
  expect_identical(form(cq, "catchability", "cpue", "estimated")$parameters$init[
    form(cq, "catchability", "cpue", "estimated")$parameters$quantity == "catchability"], 1)

  expect_error(form(cfg, "selectivity_length", "ll", "spline"), class = "opal_verb_option")
  expect_error(form(cfg, "selectivity", "ll", "logistic"), class = "opal_verb_unknown_quantity")
  expect_error(form(cfg, "selectivity_length", "nope", "logistic"),
               class = "opal_verb_unknown_target")
  expect_message(form(cfg, "selectivity_length", "ll", "fixed"), class = "opal_verb_form_values")
})

test_that("form() on growth keeps shared rows and adds the new form's", {
  cfg <- verb_config(dt = 1)
  dt <- 1
  # Growth rows as biology() (#246) will write them.
  cfg$versions <- reset(rbind(cfg$versions, data.frame(
    quantity = "growth", version = "base", form = "von_bertalanffy", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user")))
  cfg$version_map <- reset(rbind(cfg$version_map, data.frame(
    quantity = "growth", target = NA_character_, step = NA_integer_, group = "all",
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
  out <- vary(cfg, "catchability", "cpue", by = seasons())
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
  new <- data.frame(quantity = "catchability", target = "cpue", step = seq_len(n_step),
                    group = "all", version = paste0("cpue_s", cfg$calendar$step_in_year),
                    origin = "user")
  expected$version_map <- reset(rbind(vm[seq_len(i - 1L), ], new, vm[-seq_len(i), ]))
  expect_identical(out, expected)

  # Blocks: versions named by the first year of each block.
  out <- vary(cfg, "selectivity_length", "ll", by = blocks(2002))
  vm <- out$version_map[out$version_map$quantity == "selectivity_length" &
                          out$version_map$target == "ll", ]
  expect_identical(vm$version, ifelse(cfg$calendar$year < 2002, "ll_2001", "ll_2002"))
  expect_false("ll" %in% out$versions$version[out$versions$quantity == "selectivity_length"])
  expect_error(vary(cfg, "selectivity_length", "ll", by = blocks(2001)),
               class = "opal_verb_value")

  # Mirror: ps uses ll's version; ps's own version and rows are removed.
  sel <- form(cfg, "selectivity_length", c("ll", "ps"), "logistic")
  out <- vary(sel, "selectivity_length", "ps", by = mirror("ll"))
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
  expect_error(vary(out, "selectivity_length", "ll", by = mirror("ps")),
               class = "opal_verb_mirror_self")
  expect_error(vary(cfg, "selectivity_length", "ll", by = mirror("ll")),
               class = "opal_verb_mirror_self")

  # Deviations.
  out <- vary(cfg, "catchability", "cpue", by = devs(years = 2002))
  d <- out$parameters[out$parameters$parameter == "catchability_deviation", ]
  expect_identical(d$index, which(cfg$calendar$year == 2002))
  expect_identical(out$versions$deviation[out$versions$quantity == "catchability"], "iid")
  expect_identical(vary(out, "catchability", "cpue", by = devs("none"))$parameters,
                   cfg$parameters)

  # Partitions.
  parted <- partition(cfg, sex = TRUE)
  out <- vary(parted, "selectivity_length", "ll", by = partitions(c("female", "male")))
  vm <- out$version_map[out$version_map$quantity == "selectivity_length" &
                          out$version_map$target == "ll", ]
  expect_identical(vm$group, c("all", "female", "male"))
  expect_identical(vm$version, c("ll", "ll_female", "ll_male"))

  expect_error(vary(cfg, "catchability", "cpue", by = "seasons"), class = "opal_verb_by")
  expect_error(vary(cfg, "growth", by = seasons()), class = "opal_verb_no_rows")
  expect_error(vary(cfg, "selectivity", "ll", by = seasons()),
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
  out <- vary(out, "selectivity_length", "ps", by = mirror("ll"))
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
  cfg <- vary(cfg, "selectivity_length", "ps", by = mirror("ll"))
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
