# What opal_setup() says of one configuration with either engine (#301). Whoever changes the
# engine should learn the same of the model, unless the engines treat it differently. The
# bundled models and small ones, under both presets.

# Why a message comes with one engine only: `engine`, the one that gives it; `preset`, where
# that is so, or "both". A row that no model here needs is an error, and so is a difference
# without a row.
message_differences <- function() {
  row <- function(id, engine, preset, why) data.frame(id = id, engine = engine, preset = preset,
                                                      why = why)
  rbind(
    row("setup_legacy_recomputed", "0.2.0", "both", paste(
      "An import keeps 0.2.0's inputs, and this says which of them are made again. The new",
      "engine never uses them.")),
    row("setup_new_engine_only", "0.2.0", "both", "It names the new engine as the way out."),
    row("composition_no_catch", "0.2.0", "default", paste(
      "0.2.0 has a flat composition in a step without catch whatever the preset; the new",
      "engine takes the numbers in the sea (R18).")),
    row("setup_truncate_tails", "0.2.0", "default", paste(
      "0.2.0 adds the observed fish outside the size range to its end bins whatever the",
      "preset; the new engine leaves them out, as it does the predicted ones.")),
    row("setup_dm_integerization", "0.2.0", "default",
        "0.2.0 rounds these samples whatever the preset; the new engine does not (R56)."),
    row("setup_composition_snapshot", "event_walk", "default", paste(
      "What the new engine does with a sample that asks for the catch in a step without; with",
      "0.2.0 composition_no_catch says what happens.")),
    row("setup_composition_outside", "event_walk", "both", paste(
      "The samples of a fleet have no fish in the size range. 0.2.0 pools them into an end",
      "bin; setup_truncate_tails says so where that differs from the prediction.")),
    row("setup_dirichlet_empty", "event_walk", "both", paste(
      "New advice on a Dirichlet with empty bins, which 0.2.0's engine never gave (its",
      "messages stay as they are).")),
    row("setup_spawning_youngest", "event_walk", "default", paste(
      "Fish do not spawn in the step in which they recruit (R23); in 0.2.0 the youngest class",
      "counts in B0.")),
    row("setup_weight_of_selected", "event_walk", "default", paste(
      "The new engine gives a fleet the lengths of the selected fish of an age (R58); 0.2.0",
      "gives it those of all fish of the age, whose mean weight is right.")))
}

messages_config <- function(..., compositions = identity, preset = "legacy") {
  cfg <- engine_config(...)
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood[k, ] <- compositions(cfg$likelihood[k, ])
  messages_preset(cfg, preset)
}

messages_preset <- function(cfg, preset) {
  cfg$settings$value[cfg$settings$setting == "preset"] <- list(preset)
  cfg
}

# Fleet "b" has no catch in two years with samples.
messages_no_catch <- function() {
  data <- engine_data()
  data$catch <- data$catch[!(data$catch$fleet == "b" & data$catch$year %in% 2002:2003), ]
  engine_quiet(opal_data(data))
}

# Weight at age only, and selectivity at length.
messages_weight_at_age <- function() {
  data <- engine_data()
  data$compositions <- NULL
  bio <- biology(natural_mortality = 0.4, growth = c(L1 = 30, L2 = 80, k = 0.3, A1 = 1, A2 = 4),
                 growth_cv = 0.1, maturity = 1, fecundity = c(0, 1, 2, 3), weight = c(1, 2, 3, 4),
                 length_weight = NULL, steepness = 0.75, n_age = 4)
  engine_quiet(opal_config(opal_data(fleets = data$fleets, catch = data$catch,
                                     indices = data$indices),
                           dt = 1, catch_method = "harvest_rate", biology = bio,
                           length_bins = c(start = 10, width = 5, count = 20)))
}

messages_models <- function() {
  set <- function(...) function(rows) {
    rows[names(list(...))] <- list(...)
    rows
  }
  bundled <- lapply(stats::setNames(nm = names(setup_legacy_sources())), setup_legacy_config)
  cut <- list(min_size = 30, max_size = 60, tails = "truncate")
  c(bundled, list(
    changed_import = do.call(weights, c(list(bundled$opakapaka, "length_composition"), cut)),
    rounded = engine_quiet(weights(bundled$opakapaka, "length_composition", n_cap = 6,
                                   distribution = "dirichlet_multinomial")),
    small = messages_config(),
    swordfish = engine_swordfish(),
    albacore = engine_albacore(),
    at_age = engine_config_at_age(),
    weight_at_age = messages_weight_at_age(),
    random = s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)),
    kinds = spec348_rich_config(),
    no_catch = messages_config(data = messages_no_catch()),
    no_catch_asked = messages_config(data = messages_no_catch(),
                                     compositions = set(form = "catch_weighted")),
    narrow = messages_config(length_bins = c(start = 0, width = 20, count = 6)),
    truncated = messages_config(compositions = do.call(set, cut)),
    outside = messages_config(compositions = set(min_size = 90, max_size = 90,
                                                 tails = "truncate"),
                              data = local({
                                data <- engine_data()
                                data$compositions$count[data$compositions$bin_lower == 90] <- 0
                                data
                              })),
    empty_bins = messages_config(compositions = set(distribution = "dirichlet",
                                                    add_to_comp = 0.01),
                                 data = local({
                                   data <- engine_data()
                                   data$compositions$count[data$compositions$bin_lower == 90] <- 0
                                   data
                                 }))))
}

# The messages and warnings of opal_setup(), one row each.
messages_said <- function(cfg, engine) {
  x <- engine_quiet(opal_setup(cfg, engine = engine))$messages[c("id", "kind", "text")]
  x[do.call(order, x), ]
}

test_that("both engines say the same of a model, but for the differences explained (#301)", {
  why <- message_differences()
  met <- logical(nrow(why))
  models <- messages_models()
  for (name in names(models)) for (preset in c("legacy", "default")) {
    cfg <- messages_preset(models[[name]], preset)
    said <- lapply(stats::setNames(nm = .opal_engine_names), messages_said, cfg = cfg)
    for (engine in names(said)) {
      # The same twice is a difference too.
      own <- why$engine == engine & why$preset %in% c("both", preset)
      met <- met | (own & why$id %in% said[[engine]]$id)
      said[[engine]] <- said[[engine]][!said[[engine]]$id %in% why$id[own], ]
      rownames(said[[engine]]) <- NULL
    }
    if (name == "albacore") {
      # Its initial deviations share an estimate: opal_bias_adjust() refuses such a fit on the
      # engine of 0.2.0 and takes it on the new one, which alone advises it (#361).
      advice <- said$event_walk$id == "setup_bias_adjustment"
      expect_identical(sum(advice), 1L)
      said$event_walk <- said$event_walk[!advice, ]
      rownames(said$event_walk) <- NULL
    }
    expect_identical(said$event_walk, said$`0.2.0`, info = paste(name, preset))
  }
  expect_identical(why$id[!met], character())
})
