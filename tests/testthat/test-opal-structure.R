# Structure tables, the length grid and the bin mapping (#241) ----------------------

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Muffles every message and warning except those of `class`.
quiet_except <- function(expr, class) {
  withCallingHandlers(expr,
                      message = function(m) if (!inherits(m, class)) invokeRestart("muffleMessage"),
                      warning = function(w) if (!inherits(w, class)) invokeRestart("muffleWarning"))
}

io_yft_config <- function(...) quiet(opal_config(io_yft_obs, dt = 0.25,
                                                 catch_method = "harvest_rate", ...))

small_data <- function(compositions = NULL, indices = TRUE) {
  quiet(opal_data(
    fleets = data.frame(fleet = c("ll", "ps", "survey"), type = c("fishery", "fishery", "survey"),
                        units = c("t", "t", NA)),
    catch = data.frame(fleet = rep(c("ll", "ps"), each = 3), year = rep(2001:2003, 2),
                       value = c(120, 135, 110, 50, 60, 55), units = "t"),
    indices = if (indices) data.frame(index = "cpue", fleet = "survey", year = 2001:2003,
                                      month = 5, value = c(1.2, 1, 0.9), sd_log = 0.2),
    compositions = compositions))
}

comp_rows <- function(fleet, year, edges, units = NULL) {
  n <- length(edges) - 1L
  d <- data.frame(fleet = fleet, type = "length", year = year, bin_lower = edges[-(n + 1L)],
                  bin_upper = edges[-1], count = seq_len(n))
  if (!is.null(units)) d$bin_units <- units
  d
}

test_that("default structure tables describe the 0.2.0 engine", {
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  expect_identical(cfg$partitions, data.frame(partition = "all", sex = NA_character_,
                                              area = NA_character_, morph = NA_character_,
                                              natal_origin = NA_character_, origin = "default"))
  expect_identical(cfg$partition_groups, data.frame(group = "all", partition = "all",
                                                    origin = "default"))
  sp <- cfg$timing[cfg$timing$process == "spawning", ]
  expect_identical(nrow(sp), 1L)
  expect_identical(sp$target, "stock")
  expect_identical(sp$fraction, 1)
  expect_true(is.na(sp$step) && is.na(sp$share) && is.na(sp$fraction_end))
  expect_identical(sp$origin, "default")
  expect_identical(cfg$recruitment, data.frame(pool = "stock", delay = 0L, fraction = 1,
                                               group = "all", share = 1,
                                               deviations = "per_step", origin = "default"))
  expect_identical(cfg$spawning, data.frame(group = "all", pool = "stock",
                                            output = "spawning_potential", share = 1, origin = "default"))
  v <- cfg$versions
  fleets <- c("ll", "ps", "survey")
  expect_identical(v$version[v$quantity == "selectivity_length"], fleets)
  expect_identical(unique(v$form[v$quantity == "selectivity_length"]), "logistic")
  expect_identical(v$version[v$quantity == "selectivity_age"], fleets)
  expect_identical(unique(v$form[v$quantity == "selectivity_age"]), "none")
  expect_identical(v$version[v$quantity == "catchability"], "cpue")
  expect_identical(v$form[v$quantity == "catchability"], "estimated")
  expect_identical(v$form[v$quantity == "stock_recruit"], "beverton_holt")
  expect_true(all(v$deviation == "none" & v$effect == "fixed" & is.na(v$basis)))
  vm <- cfg$version_map
  expect_identical(vm$quantity, v$quantity)
  expect_identical(vm$target, v$version)
  expect_identical(vm$version, v$version)
  expect_true(all(is.na(vm$step)) && all(vm$group == "all"))
  expect_true(is.integer(vm$month) && all(is.na(vm$month)))
  expect_true(all(is.na(cfg$outputs$target)) && all(is.na(cfg$outputs$age_lower)) &&
                all(is.na(cfg$outputs$age_upper)))
  expect_identical(.opal_setting(cfg, "config_format"), 1L)
  expect_identical(cfg$outputs$quantity, c("spawning_biomass",
                                           "dynamic_unfished_spawning_biomass",
                                           "static_depletion", "dynamic_depletion",
                                           "recruitment", "numbers"))
  expect_identical(cfg$outputs$adreport, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_false(any(cfg$outputs$by_partition))
  # No length compositions: no grid rows; the default is not to require
  # aligned bins.
  expect_null(.opal_setting(cfg, "length_bin_start"))
  expect_false(.opal_setting(cfg, "composition_require_aligned"))
  expect_true(.opal_check_structure(cfg))
  expect_identical(opal_config(cfg), cfg)

  legacy <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate",
                              preset = "legacy"))
  expect_identical(legacy$timing$origin[legacy$timing$process == "spawning"], "preset")
  for (table in c("partitions", "partition_groups", "versions", "version_map", "recruitment",
                  "spawning", "outputs")) {
    # The same rows; only their origin differs ("preset").
    keep <- setdiff(names(cfg[[table]]), "origin")
    expect_identical(legacy[[table]][keep], cfg[[table]][keep], info = table)
  }
})

test_that("the default tables fit every bundled data set", {
  sets <- list(
    io_yft = list(data = io_yft_obs, dt = 0.25),
    opakapaka = list(data = quiet(do.call(opal_data, legacy_observation_tables(
      opaka_data, 1949, 1))), dt = 1),
    opal_baseline = list(data = quiet(do.call(opal_data, legacy_observation_tables(
      opal_baseline_data, 1952, 4))), dt = 0.25),
    wcpo_bet = list(data = quiet(do.call(opal_data, legacy_observation_tables(
      wcpo_bet_data, 1952, 4, lf = wcpo_bet_lf))), dt = 0.25))
  for (name in names(sets)) {
    d <- sets[[name]]$data
    cfg <- quiet(opal_config(d, dt = sets[[name]]$dt, catch_method = "harvest_rate"))
    expect_true(.opal_check_structure(cfg), info = name)
    expect_identical(opal_config(cfg), cfg, info = name)
    n_fleet <- nrow(d$fleets)
    expect_identical(sum(cfg$versions$quantity == "selectivity_length"), n_fleet, info = name)
    expect_identical(sum(cfg$versions$quantity == "catchability"),
                     length(unique(d$indices$index)), info = name)
    # One version for every fleet at every step.
    for (f in d$fleets$fleet) {
      lookup <- .opal_version_lookup(cfg, "selectivity_length", f)
      expect_identical(unique(lookup$version), f, info = name)
      expect_identical(nrow(lookup), nrow(cfg$calendar), info = name)
    }
  }
})

test_that("the default length grid comes from the data; io_yft_obs gives 10-205 cm by 5", {
  expect_message(cfg <- quiet_except(opal_config(io_yft_obs, dt = 0.25,
                                                 catch_method = "harvest_rate"),
                                     "opal_config_default_derived"),
                 "length bins from 10 cm .*width 5 cm.*39 bins \\(to 205 cm.*1114 of 1241 length samples have edges off this grid",
                 class = "opal_config_default_derived")
  expect_identical(.opal_setting(cfg, "length_bin_start"), 10)
  expect_identical(.opal_setting(cfg, "length_bin_width"), 5)
  expect_identical(.opal_setting(cfg, "length_bin_count"), 39L)
  expect_identical(.opal_setting(cfg, "length_edge_tol"), 5e-8)
  # The settings rows follow the order of the settings table.
  expect_identical(cfg$settings$setting, intersect(names(.opal_settings_spec),
                                                   cfg$settings$setting))
  expect_true(.opal_check_structure(cfg))
  expect_identical(opal_config(cfg), cfg)

  # Edges on a 2 cm grid and 10 cm samples (epo-bet's two bin schemes): 2 cm.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2)),
                        comp_rows("survey", 2002, seq(20, 80, 10))))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_default_derived"),
                 "from 20 cm .*width 2 cm.*30 bins \\(to 80 cm, the largest upper edge\\)\\.\n",
                 class = "opal_config_default_derived")
  # A sample in mm is converted before the grid is derived.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(200, 600, 50), units = "mm"),
                        comp_rows("survey", 2002, seq(20, 80, 10), units = "cm")))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_identical(c(.opal_setting(cfg, "length_bin_start"),
                     .opal_setting(cfg, "length_bin_width")), c(20, 5))
  expect_identical(.opal_setting(cfg, "length_bin_count"), 12L)
})

test_that("samples sharing no bin width use the narrowest, with a message", {
  # 2 cm samples and 1-inch (2.54 cm) samples.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2), units = "cm"),
                        comp_rows("survey", 2002, seq(10, 30, 1), units = "in")))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_bins_no_common_width"),
                 "no common bin width \\(most common widths 2 and 2.54 cm\\); the default grid uses the narrowest, 2 cm",
                 class = "opal_config_bins_no_common_width")
  expect_identical(.opal_setting(cfg, "length_bin_width"), 2)
  expect_identical(.opal_setting(cfg, "length_bin_start"), 20)
  # The inch samples are rebinned in setup, not rejected.
  expect_message(map <- .opal_composition_mapping(cfg), class = "opal_setup_bins_rebinned")
  expect_identical(nrow(map$samples), 2L)
})

test_that("a user grid replaces the default and is checked against the data in setup", {
  cfg <- io_yft_config(length_bins = list(width = 2, start = 10, count = 98))
  expect_identical(.opal_setting(cfg, "length_bin_width"), 2)
  expect_identical(.opal_setting(cfg, "length_bin_count"), 98L)
  expect_identical(.opal_setting(cfg, "length_edge_tol"), 2e-8)
  # No default message for a given grid.
  derived <- FALSE
  withCallingHandlers(
    io_yft_config(length_bins = c(start = 10, width = 5, count = 39)),
    opal_config_default_derived = function(m) derived <<- TRUE)
  expect_false(derived)
  # A grid too short for the data: setup's error.
  cfg <- io_yft_config(length_bins = c(start = 10, width = 5, count = 30))
  expect_error(.opal_composition_mapping(cfg),
               "do not align with the model grid \\(edges? .* outside the grid, 10-160 cm\\)",
               class = "opal_setup_bins")
  for (bad in list(c(10, 5, 39), c(start = 10, width = 0, count = 3),
                   c(start = 10, width = 5, count = 2.5), "10", c(start = -1, width = 5, count = 3))) {
    expect_error(io_yft_config(length_bins = bad), "`length_bins` must be",
                 class = "opal_config_argument")
  }
})

test_that("off-grid samples are rebinned by default and rejected when alignment is required", {
  cfg <- io_yft_config()
  expect_message(map <- .opal_composition_mapping(cfg),
                 "1114 length samples of .* have bin edges off the model grid \\(width 5 cm from 10\\) and are rebinned .*largest share of a model bin split off: 0.4\\. 2 distinct bin mappings",
                 class = "opal_setup_bins_rebinned")
  expect_identical(length(map$matrices), 2L)
  expect_identical(nrow(map$samples), 1241L)
  expect_identical(sort(unique(map$samples$mapping)), 1:2)
  # Fishery bins: identity for 10-195 cm; 195-198 and 198-205 split the
  # 195-200 model bin (60:40).
  fishery <- map$bins[map$bins$mapping == map$samples$mapping[1], ]
  expect_identical(nrow(fishery), 39L)
  expect_identical(fishery$split, c(rep(FALSE, 37), TRUE, TRUE))
  m <- map$matrices[[map$samples$mapping[1]]]
  expect_identical(dim(m), c(39L, 39L))
  expect_equal(m[1:37, 1:37], diag(37))
  expect_equal(m[38:39, 38], c(0.6, 0.4))
  expect_equal(m[39, 39], 1)
  expect_equal(colSums(m), rep(1, 39))
  # The index's size compositions sum whole model bins (none split).
  index <- map$bins[map$bins$mapping != map$samples$mapping[1], ]
  expect_false(any(index$split))
  expect_equal(colSums(map$matrices[[index$mapping[1]]])[index$model_bin_first[1]:39], rep(1, 39 - index$model_bin_first[1] + 1))

  strict <- cfg
  strict$settings$value[[match("composition_require_aligned", strict$settings$setting)]] <- TRUE
  expect_identical(opal_config(strict), strict)
  expect_error(.opal_composition_mapping(strict),
               "Length bins of 'fishing_.*' in year .* do not align with the model grid \\(edge 198 is not on the grid of width 5 cm from 10; composition_require_aligned is TRUE\\)",
               class = "opal_setup_bins")

  # Relabelled last bins (195-200, 200-205), as the C2 fit read them: identity.
  obs <- opal_data(io_yft_obs)
  comps <- obs$compositions
  comps$bin_upper[comps$bin_upper == 198] <- 200
  comps$bin_lower[comps$bin_lower == 198] <- 200
  obs$compositions <- comps
  cfg <- quiet(opal_config(opal_data(obs), dt = 0.25, catch_method = "harvest_rate"))
  expect_silent(map <- .opal_composition_mapping(cfg))
  m <- map$matrices[[map$samples$mapping[1]]]
  expect_equal(m, diag(39))
  expect_false(any(map$bins$split[map$bins$mapping == map$samples$mapping[1]]))
})

test_that("mapping: snapping, distinct mappings, weight samples and no compositions", {
  # An edge within the tolerance of a grid edge is snapped.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2)),
                        comp_rows("ps", 2002, c(20, 30 + 1e-9, 60))))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_silent(map <- .opal_composition_mapping(cfg))
  expect_identical(map$bins$bin_lower[map$bins$mapping == 2], c(20, 30))
  m <- map$matrices[[2]]
  expect_equal(m, rbind(c(rep(1, 5), rep(0, 15)), c(rep(0, 5), rep(1, 15))))
  expect_identical(map$bins$model_bin_first[map$bins$mapping == 2], c(1L, 6L))
  expect_identical(map$bins$model_bin_last[map$bins$mapping == 2], c(5L, 20L))
  # Samples with the same edges share one mapping, whatever their fleet.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2)),
                        comp_rows("ps", 2002, seq(20, 60, 2)),
                        comp_rows("ll", 2002, seq(20, 60, 2))))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  map <- .opal_composition_mapping(cfg)
  expect_identical(map$samples$mapping, c(1L, 1L, 1L))
  expect_identical(length(map$matrices), 1L)

  # Weight samples map the converted length grid onto their edges.
  w <- data.frame(fleet = "ps", type = "weight", year = 2002, bin_lower = c(0, 5, 20),
                  bin_upper = c(5, 20, 40), count = 1:3)
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2)), w))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_error(.opal_composition_mapping(cfg), "need length_weight")
  lw <- c(a = 2e-5, b = 3)
  expect_silent(map <- .opal_composition_mapping(cfg, length_weight = lw))
  m <- map$matrices[[map$samples$mapping[map$samples$type == "weight"]]]
  len <- seq(20, 60, 2)
  expect_equal(m, rebin_matrix(lw[["a"]] * len^lw[["b"]], c(0, 5, 20, 40)))
  bad <- d
  bad$compositions$bin_upper[bad$compositions$type == "weight"] <- c(0.01, 0.05, 0.1)
  bad$compositions$bin_lower[bad$compositions$type == "weight"] <- c(0.001, 0.01, 0.05)
  cfg <- quiet(opal_config(opal_data(bad), dt = 1, catch_method = "harvest_rate"))
  expect_error(.opal_composition_mapping(cfg, length_weight = lw),
               "Weight bins of 'ps' in year 2002 do not align .*no overlap",
               class = "opal_setup_bins")

  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  map <- .opal_composition_mapping(cfg)
  expect_identical(nrow(map$bins), 0L)
  expect_identical(nrow(map$samples), 0L)
  # Weight compositions only: no grid, so setup needs one.
  cfg <- quiet(opal_config(small_data(w), dt = 1, catch_method = "harvest_rate"))
  expect_null(.opal_setting(cfg, "length_bin_start"))
  expect_error(.opal_composition_mapping(cfg, length_weight = lw),
               "Setting 'length_bin_start' is missing", class = "opal_setup_setting")
})

test_that("version_map expresses time-invariant, mirror, block, season and partition patterns", {
  cfg <- io_yft_config()
  steps <- cfg$calendar
  # Time-invariant: the default, one row per target.
  expect_identical(unique(.opal_version_lookup(cfg, "catchability", "llcpue")$version), "llcpue")

  # Seasons: io_yft's quarterly catchability of its one llcpue series.
  q <- cfg
  keep <- q$versions$quantity != "catchability"
  q$versions <- rbind(q$versions[keep, ], data.frame(
    quantity = "catchability", version = paste0("llcpue_q", 1:4), form = "estimated",
    basis = NA_character_, deviation = "none", effect = "fixed", origin = "user"))
  keep <- q$version_map$quantity != "catchability"
  q$version_map <- rbind(q$version_map[keep, ], data.frame(
    quantity = "catchability", target = "llcpue", step = steps$step, month = NA_integer_, group = "all",
    version = paste0("llcpue_q", steps$step_in_year), origin = "user"))
  expect_identical(opal_config(q), q)
  expect_true(.opal_check_structure(q))
  lookup <- .opal_version_lookup(q, "catchability", "llcpue")
  expect_identical(lookup$version, paste0("llcpue_q", steps$step_in_year))

  # Mirror: two fleets, one version (fishing_ps_2 uses fishing_ps_1's curve).
  m <- cfg
  fleets <- cfg$data$fleets$fleet
  a <- fleets[1]
  b <- fleets[2]
  m$versions <- m$versions[!(m$versions$quantity == "selectivity_length" &
                               m$versions$version == b), ]
  m$version_map$version[m$version_map$quantity == "selectivity_length" &
                          m$version_map$target == b] <- a
  expect_true(.opal_check_structure(m))
  expect_identical(unique(.opal_version_lookup(m, "selectivity_length", b)$version), a)

  # Blocks: a version from 1990 on, by rows per step; the base version
  # applies to the steps not listed.
  bl <- cfg
  bl$versions <- rbind(bl$versions, data.frame(
    quantity = "selectivity_length", version = paste0(a, "_1990"), form = "double_normal",
    basis = NA_character_, deviation = "none", effect = "fixed", origin = "user"))
  late <- steps$step[steps$year >= 1990]
  bl$version_map <- rbind(bl$version_map, data.frame(
    quantity = "selectivity_length", target = a, step = late, month = NA_integer_, group = "all",
    version = paste0(a, "_1990"), origin = "user"))
  expect_true(.opal_check_structure(bl))
  lookup <- .opal_version_lookup(bl, "selectivity_length", a)
  expect_identical(lookup$version, ifelse(steps$year >= 1990, paste0(a, "_1990"), a))

  # Partitions: by sex, with a version for females.
  p <- cfg
  p$partitions <- data.frame(partition = c("female", "male"), sex = c("female", "male"),
                             area = NA_character_, morph = NA_character_,
                             natal_origin = NA_character_, origin = "user")
  p$partition_groups <- data.frame(group = c("all", "all", "female", "male"),
                                   partition = c("female", "male", "female", "male"), origin = "user")
  p$versions <- rbind(p$versions, data.frame(
    quantity = "selectivity_length", version = paste0(a, "_female"), form = "logistic",
    basis = NA_character_, deviation = "none", effect = "fixed", origin = "user"))
  p$version_map <- rbind(p$version_map, data.frame(
    quantity = "selectivity_length", target = a, step = NA_integer_, month = NA_integer_, group = "female",
    version = paste0(a, "_female"), origin = "user"))
  expect_identical(opal_config(p), p)
  expect_true(.opal_check_structure(p))
  lookup <- .opal_version_lookup(p, "selectivity_length", a)
  expect_identical(unique(lookup$version[lookup$partition == "female"]), paste0(a, "_female"))
  expect_identical(unique(lookup$version[lookup$partition == "male"]), a)
  # Overlapping groups giving a partition two versions are an error.
  o <- p
  o$partition_groups <- rbind(o$partition_groups,
                              data.frame(group = "both", partition = c("female", "male"), origin = "user"))
  o$versions <- rbind(o$versions, data.frame(
    quantity = "selectivity_length", version = paste0(a, "_both"), form = "logistic",
    basis = NA_character_, deviation = "none", effect = "fixed", origin = "user"))
  o$version_map <- rbind(o$version_map, data.frame(
    quantity = "selectivity_length", target = a, step = NA_integer_, month = NA_integer_, group = "both",
    version = paste0(a, "_both"), origin = "user"))
  expect_error(.opal_check_structure(o), "has two versions in 1952 for partition 'female'",
               class = "opal_setup_version_overlap")
})

test_that("the structure check names the table, row and problem", {
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  x <- cfg
  x$version_map$version[1] <- "nope"
  expect_error(.opal_check_structure(x), "`version_map` row \\(selectivity_length, ll, NA, all\\) refers to selectivity_length version 'nope'",
               class = "opal_setup_reference")
  x <- cfg
  x$version_map$target[1] <- "nope"
  expect_error(.opal_check_structure(x), "refers to fleet 'nope'", class = "opal_setup_reference")
  x <- cfg
  x$version_map$step[1] <- 99L
  expect_error(.opal_check_structure(x), "refers to step '99'", class = "opal_setup_reference")
  x <- cfg
  x$version_map$group[1] <- "female"
  expect_error(.opal_check_structure(x), "refers to partition group 'female'",
               class = "opal_setup_reference")
  x <- cfg
  x$version_map <- x$version_map[-1, ]
  expect_error(.opal_check_structure(x),
               "No selectivity_length version applies to 'll' in 2001, 2002 and 2003",
               class = "opal_setup_no_version")
  x <- cfg
  x$version_map <- rbind(x$version_map, x$version_map[1, ])
  expect_error(.opal_check_structure(x), "`version_map` has 2 rows with the same",
               class = "opal_setup_duplicate")
  x <- cfg
  x$versions$form[1] <- "spline"
  expect_error(.opal_check_structure(x), "`versions`\\$form is 'spline'; use \"logistic\"",
               class = "opal_setup_option")
  x <- cfg
  x$versions$quantity[1] <- "selectivity"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$versions$deviation[1] <- "ar2"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$recruitment$share <- 0.5
  expect_error(.opal_check_structure(x), "Shares of pool 'stock' in `recruitment` sum to 0.5, not 1.",
               class = "opal_setup_pool_share")
  x <- cfg
  x$spawning$share <- 2
  expect_error(.opal_check_structure(x), "Shares of group 'all' in `spawning` sum to 2",
               class = "opal_setup_pool_share")
  x <- cfg
  x$recruitment$pool <- "east"
  expect_error(.opal_check_structure(x), "refers to pool 'east'", class = "opal_setup_reference")
  x <- cfg
  x$recruitment$fraction <- 1.5
  expect_error(.opal_check_structure(x), "Settlement of 'stock' has fraction 1.5",
               class = "opal_setup_fraction")
  x <- cfg
  x$recruitment$delay <- -1L
  expect_error(.opal_check_structure(x), class = "opal_setup_fraction")
  x <- cfg
  x$recruitment$deviations <- "per_decade"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$timing$fraction[x$timing$process == "spawning"] <- -0.1
  expect_error(.opal_check_structure(x), "Spawning of 'stock' has fraction -0.1",
               class = "opal_setup_fraction")
  x <- cfg
  x$timing <- x$timing[x$timing$process != "spawning", ]
  expect_error(.opal_check_structure(x), "No timing for spawning of 'stock'",
               class = "opal_setup_timing_missing")
  x <- cfg
  x$spawning$output <- "eggs"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$partitions$sex <- "both"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$partition_groups$partition <- "female"
  expect_error(.opal_check_structure(x), "names partition 'female'",
               class = "opal_setup_partition_group")
  x <- cfg
  x$partitions <- rbind(x$partitions, transform(x$partitions, partition = "extra"))
  expect_error(.opal_check_structure(x), "holds every partition and cannot be redefined",
               class = "opal_setup_partition_group")
  x <- cfg
  x$partitions$partition <- ""
  expect_error(.opal_check_structure(x), class = "opal_setup_partition_group")
  x <- cfg
  x$outputs$quantity[6] <- "biomass"
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  # Rows the 0.2.0 engine cannot run are valid content: two pools, a
  # settlement delay, per-year deviations, a spawning fraction below 1.
  x <- cfg
  x$spawning <- data.frame(group = "all", pool = c("stock", "east"),
                           output = "spawning_potential", share = c(0.6, 0.4), origin = "user")
  x$recruitment <- data.frame(pool = c("stock", "east"), delay = c(0L, 2L),
                              fraction = c(1, 0.5), group = "all", share = 1,
                              deviations = c("per_step", "per_year"), origin = "user")
  x$timing <- rbind(x$timing, .opal_timing_rows("spawning", "east", NA_integer_, NA_integer_,
                                                NA_integer_, NA_integer_, 0.25, NA_real_,
                                                "user"))
  x$versions <- rbind(x$versions, data.frame(
    quantity = "stock_recruit", version = "east", form = "beverton_holt", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  x$version_map <- rbind(x$version_map, data.frame(
    quantity = "stock_recruit", target = "east", step = NA_integer_, month = NA_integer_, group = "all",
    version = "east", origin = "user"))
  expect_identical(opal_config(x), x)
  expect_true(.opal_check_structure(x))
})

test_that("an odd first bin or offset samples do not shift the default grid (review S1)", {
  # `ll` has an 8-10 minus bin before 5 cm bins from 10; `ps` 5 cm bins from
  # 10: a 5 cm grid on the 10, 15, ... phase, from 5.
  d <- small_data(rbind(comp_rows("ll", 2001, c(8, seq(10, 100, 5))),
                        comp_rows("ps", 2002, seq(10, 100, 5))))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_default_derived"),
                 "from 5 cm \\(the grid point below the smallest lower edge, 8\\), width 5 cm .*19 bins \\(to 100 cm.* 1 of 2 length samples have edges off this grid",
                 class = "opal_config_default_derived")
  expect_identical(c(.opal_setting(cfg, "length_bin_start"),
                     .opal_setting(cfg, "length_bin_width")), c(5, 5))
  expect_message(map <- .opal_composition_mapping(cfg),
                 "1 length sample of 'll' has bin edges off .*\\(first: length bins of 'll' in year 2001\\); largest share of a model bin split off: 0.4",
                 class = "opal_setup_bins_rebinned")
  ps <- map$matrices[[map$samples$mapping[map$samples$fleet == "ps"]]]
  expect_equal(ps[, 2:19], diag(18))
  # 5 cm bins on two offsets (from 10 and from 12): same width, different
  # grids; the first sample's grid is used.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(10, 60, 5)),
                        comp_rows("ps", 2002, seq(12, 62, 5))))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_bins_no_common_width"),
                 "bins of width 5 cm lie on different grids \\(different offsets\\); the default grid follows the bins of 'll' in year 2001",
                 class = "opal_config_bins_no_common_width")
  expect_identical(.opal_setting(cfg, "length_bin_start"), 10)
  expect_identical(.opal_setting(cfg, "length_bin_count"), 11L)
  # A phase whose grid point below the data would be negative (-2): the grid
  # starts at 0 with the same width, and the message says so (review S1).
  d <- small_data(rbind(comp_rows("ll", 2001, c(1, seq(3, 23, 5)))))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_default_derived"),
                 "from 0 cm \\(the grid point below the smallest lower edge, 1, would be negative\\), width 5 cm .*5 bins \\(to 25 cm, the grid point above the largest upper edge, 23\\)\\. 1 of 1 length samples have edges off",
                 class = "opal_config_default_derived")
  expect_identical(.opal_setting(cfg, "length_bin_start"), 0)
  expect_identical(.opal_setting(cfg, "length_bin_count"), 5L)
})

test_that("review nits and design answers: shares, spawning keys, steps, pools, print", {
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  x <- cfg
  x$spawning <- data.frame(group = "all", pool = c("stock", "b"), output = "spawning_potential",
                           share = c(1.2, -0.2), origin = "user")
  expect_error(.opal_check_structure(x), "Shares of group 'all' in `spawning` include a negative share \\(-0.2\\)",
               class = "opal_setup_pool_share")
  x <- cfg
  x$timing <- rbind(x$timing, .opal_timing_rows("spawning", "stock", NA_integer_, NA_integer_,
                                                NA_integer_, NA_integer_, 0.5, NA_real_,
                                                "user"))
  expect_error(.opal_check_structure(x), "`timing` has 2 rows with the same process, target and step",
               class = "opal_setup_duplicate")
  x <- cfg
  x$version_map$step[1] <- 99L
  expect_error(.opal_version_lookup(x, "selectivity_length", "ll"), "refers to step '99'",
               class = "opal_setup_reference")
  # A pool with no recruitment row is an error in stage 1a.
  x <- cfg
  x$spawning <- data.frame(group = "all", pool = c("stock", "b"), output = "spawning_potential",
                           share = 0.5, origin = "user")
  x$timing <- rbind(x$timing, .opal_timing_rows("spawning", "b", NA_integer_, NA_integer_,
                                                NA_integer_, NA_integer_, 1, NA_real_, "user"))
  x$versions <- rbind(x$versions, data.frame(
    quantity = "stock_recruit", version = "b", form = "beverton_holt", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  x$version_map <- rbind(x$version_map, data.frame(
    quantity = "stock_recruit", target = "b", step = NA_integer_, month = NA_integer_, group = "all", version = "b", origin = "user"))
  expect_error(.opal_check_structure(x), "`spawning` pool 'b' has no `recruitment` row",
               class = "opal_setup_reference")
  # print() shows the length grid when it is set.
  expect_output(print(io_yft_config()), "Length bins: 10-205 cm by 5 \\(39\\)")
  expect_false(any(grepl("Length bins", capture.output(print(cfg)))))
})

test_that("structure rows carry their origin", {
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  legacy <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate",
                              preset = "legacy"))
  for (table in c("partitions", "partition_groups", "versions", "version_map", "recruitment",
                  "spawning", "outputs")) {
    expect_identical(unique(cfg[[table]]$origin), "default", info = table)
    expect_identical(unique(legacy[[table]]$origin), "preset", info = table)
  }
  x <- cfg
  x$versions$origin[1] <- "me"
  expect_error(.opal_check_structure(x), "`versions`\\$origin is 'me'; use \"data\", \"default\", \"preset\" or \"user\"",
               class = "opal_setup_option")
  x <- cfg
  x$version_map$origin[1] <- NA
  expect_error(.opal_check_structure(x), class = "opal_setup_option")
  x <- cfg
  x$versions$origin <- NULL
  expect_error(opal_config(x), class = "opal_config_structure")
})

test_that("Copilot review: mode within tolerance, fallback phase, spawning steps, required versions", {
  # (1) Rounding noise below the tolerance splits 5 cm widths into two
  # 12-digit values; counted within the tolerance they are the mode, not
  # the three 3 cm bins.
  noise <- c(4.9e-12, 5.1e-12, 4.9e-12, 5.1e-12)
  edges <- cumsum(c(10, 3, 3, 3, 5 + noise))
  d <- small_data(comp_rows("ll", 2001, edges))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_equal(.opal_setting(cfg, "length_bin_width"), 5, tolerance = 1e-10)

  # (2) No common grid: 10 cm bins from 12 and 5 cm bins from 10. The
  # fallback (5 cm) takes its phase from the 5 cm sample it names: from 10.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(12, 62, 10)),
                        comp_rows("ps", 2002, seq(10, 60, 5))))
  expect_message(cfg <- quiet_except(opal_config(d, dt = 1, catch_method = "harvest_rate"),
                                     "opal_config_bins_no_common_width"),
                 "uses the narrowest, 5 cm, on the bins of 'ps' in year 2002",
                 class = "opal_config_bins_no_common_width")
  expect_identical(.opal_setting(cfg, "length_bin_start"), 10)

  # (3) Spawning timing rows: steps inside the calendar, and every step
  # covered unless a row has step NA.
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  x <- cfg
  x$timing$step[x$timing$process == "spawning"] <- 9L
  expect_error(.opal_check_structure(x), "refers to step '9'", class = "opal_setup_reference")
  x <- cfg
  sp <- x$timing$process == "spawning"
  x$timing <- rbind(x$timing[!sp, ], .opal_timing_rows("spawning", c("stock", "stock"), 1:2, NA_integer_,
                                                        NA_integer_, NA_integer_, 1, NA_real_,
                                                        "user"))
  expect_error(.opal_check_structure(x), "No timing for spawning of 'stock' in 2003\\.",
               class = "opal_setup_timing_missing")
  x$timing <- rbind(x$timing, .opal_timing_rows("spawning", "stock", 3L, NA_integer_,
                                                NA_integer_, NA_integer_, 0.5, NA_real_, "user"))
  expect_true(.opal_check_structure(x))

  # (4) Structure quantities need versions even when none are left; biology
  # quantities only once they have versions.
  for (q in c("selectivity_length", "selectivity_age", "catchability", "stock_recruit")) {
    x <- cfg
    x$versions <- x$versions[x$versions$quantity != q, ]
    x$version_map <- x$version_map[x$version_map$quantity != q, ]
    expect_error(.opal_check_structure(x), sprintf("No %s version applies to", q),
                 class = "opal_setup_no_version", info = q)
  }
  expect_true(.opal_check_structure(cfg))
})

test_that("Gemini B1: a start within the tolerance of 0 is 0", {
  # B1: the phase arithmetic gives 0.6 - 3 * 0.2 = -1.1e-16 below an
  # edge of 0.1; that is the grid point 0, not a negative start.
  d <- small_data(comp_rows("ll", 2001, c(0.1, 0.6, 0.8, 1.0, 1.2, 1.4)))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_identical(.opal_setting(cfg, "length_bin_start"), 0)
  expect_equal(.opal_setting(cfg, "length_bin_width"), 0.2)

})

test_that("Gemini B2: the modal width is the median of the modal bins", {
  # B2: one modal bin off by 4e-9 cm (within the tolerance) must not set the
  # width: the sample's width is the median of its modal bins.
  d <- small_data(comp_rows("ll", 2001, c(10, 15 + 4e-9, seq(20, 110, 5))))
  derived <- character()
  withCallingHandlers(
    cfg <- opal_config(d, dt = 1, catch_method = "harvest_rate"),
    message = function(m) {
      derived <<- c(derived, class(m)[1])
      invokeRestart("muffleMessage")
    })
  expect_false("opal_config_bins_no_common_width" %in% derived)
  expect_identical(.opal_setting(cfg, "length_bin_width"), 5)
  # Ties of the most common width: the narrowest.
  d <- small_data(comp_rows("ll", 2001, c(10, 15, 20, 30, 40)))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_identical(.opal_setting(cfg, "length_bin_width"), 5)

})

test_that("Gemini B3: samples outside the calendar set no grid or mapping", {
  # B3: samples outside the model years set neither the grid nor a mapping.
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2)),
                        comp_rows("ps", 1990, c(7, 10, 300))))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate", first_year = 2001))
  expect_identical(c(.opal_setting(cfg, "length_bin_start"),
                     .opal_setting(cfg, "length_bin_width")), c(20, 2))
  expect_identical(.opal_setting(cfg, "length_bin_count"), 20L)
  expect_silent(map <- .opal_composition_mapping(cfg))
  expect_identical(map$samples$fleet, "ll")

})

test_that("Gemini B4: grid settings are global, complete and checked", {
  # B4 (1)-(2): the grid settings are global, come together and are checked.
  d <- small_data(comp_rows("ll", 2001, seq(20, 60, 2)))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  set <- function(x, name, value) {
    x$settings$value[[match(name, x$settings$setting)]] <- value
    x
  }
  x <- cfg
  x$settings$target[match("length_bin_start", x$settings$setting)] <- "ll"
  expect_error(opal_config(x), "Setting 'length_bin_start' is a global setting",
               class = "opal_setup_setting")
  x <- cfg
  x$settings <- x$settings[x$settings$setting != "length_bin_width", ]
  expect_error(opal_config(x), "Setting 'length_bin_width' is missing; length_bin_start, length_bin_width and length_bin_count come together",
               class = "opal_setup_setting")
  expect_error(.opal_composition_mapping(x), "Setting 'length_bin_width' is missing",
               class = "opal_setup_setting")
  expect_output(print(x), "<opal_config>")
  expect_false(any(grepl("Length bins", capture.output(print(x)))))
  expect_error(opal_config(set(cfg, "length_bin_start", -1)), "'length_bin_start' must be >= 0",
               class = "opal_setup_setting")
  expect_error(opal_config(set(cfg, "length_bin_width", 0)), "'length_bin_width' must be > 0",
               class = "opal_setup_setting")
  expect_error(opal_config(set(cfg, "length_bin_count", 0L)), "'length_bin_count' must be >= 1",
               class = "opal_setup_setting")
  expect_error(opal_config(set(cfg, "length_edge_tol", 1)),
               "'length_edge_tol' must be >= 0 and below half the bin width \\(1\\)",
               class = "opal_setup_setting")
  expect_error(opal_config(set(cfg, "length_edge_tol", -1e-9)), class = "opal_setup_setting")
  x <- cfg
  x$settings$target[match("composition_require_aligned", x$settings$setting)] <- "ll"
  expect_error(opal_config(x), "is a global setting", class = "opal_setup_setting")
  # B4 (3): a bin narrower than the tolerance has no width once snapped.
  d <- small_data(comp_rows("ll", 2001, c(20, 20 + 1e-9, seq(22, 40, 2))))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate",
                           length_bins = c(start = 20, width = 2, count = 10)))
  expect_error(.opal_composition_mapping(cfg),
               "the bin 20-20.000000001 is narrower than the edge tolerance", fixed = FALSE,
               class = "opal_setup_bins")

})

test_that("Gemini B5: names, pools and output flags", {
  # B5: names that tables refer to; at least one pool; outputs flags.
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  x <- cfg
  x$partition_groups <- rbind(x$partition_groups,
                              data.frame(group = NA_character_, partition = "all", origin = "user"))
  expect_error(.opal_check_structure(x), "`partition_groups` row \\(NA, all, user\\) has no group",
               class = "opal_setup_reference")
  for (case in list(c("spawning", "pool", ""), c("recruitment", "pool", NA),
                    c("versions", "version", ""))) {
    x <- cfg
    x[[case[1]]][[case[2]]][1] <- case[3]
    expect_error(.opal_check_structure(x), sprintf("`%s` row .* has no %s", case[1], case[2]),
                 class = "opal_setup_reference", info = case[1])
  }
  x <- cfg
  x$partitions$morph <- ""
  expect_error(.opal_check_structure(x), "`partitions`\\$morph is \"\" for partition 'all'",
               class = "opal_setup_option")
  x <- cfg
  x$spawning <- x$spawning[0, ]
  x$recruitment <- x$recruitment[0, ]
  x$timing <- x$timing[x$timing$process != "spawning", ]
  expect_error(.opal_check_structure(x), "`spawning` has no rows",
               class = "opal_setup_reference")
  x <- cfg
  x$outputs$by_partition[2] <- NA
  expect_error(.opal_check_structure(x), "`outputs`\\$by_partition is NA for 'dynamic_unfished_spawning_biomass'",
               class = "opal_setup_option")

})

test_that("format reservations: version_map month and outputs columns (#285)", {
  cfg <- quiet(opal_config(small_data(), dt = 0.25, catch_method = "harvest_rate"))
  # R4: a row with a month is valid content, and the lookup reads only the
  # rows with month NA (versions within a step are stage 5's).
  x <- cfg
  x$versions <- rbind(x$versions, transform(x$versions[x$versions$version == "ll" &
                                                         x$versions$quantity == "selectivity_length", ],
                                            version = "ll_march", origin = "user"))
  # A month row for step 2, which would win over the plain step-NA row if
  # the lookup read it.
  x$version_map <- rbind(x$version_map, data.frame(
    quantity = "selectivity_length", target = "ll", step = 2L, month = 3L,
    group = "all", version = "ll_march", origin = "user"))
  expect_true(.opal_check_structure(x))
  lookup <- .opal_version_lookup(x, "selectivity_length", "ll")
  expect_false(any(lookup$version == "ll_march"))
  expect_identical(lookup, .opal_version_lookup(cfg, "selectivity_length", "ll"))
  # Its key in messages shows the month after the step, then the group.
  x$version_map$month[nrow(x$version_map)] <- 13L
  expect_error(.opal_check_structure(x),
               "row \\(selectivity_length, ll, 2, 13, all\\) refers to month '13'",
               class = "opal_setup_reference")
  # Two rows that differ only in month are distinct keys; the same month twice is not.
  x$version_map$month[nrow(x$version_map)] <- 3L
  y <- x
  y$version_map <- rbind(y$version_map, y$version_map[nrow(y$version_map), ])
  expect_error(.opal_check_structure(y), class = "opal_setup_duplicate")
  # R8: per-fleet quantities and age ranges.
  x <- cfg
  x$outputs <- rbind(x$outputs, data.frame(
    quantity = "numbers", target = "ll", age_lower = 1, age_upper = 10, adreport = FALSE,
    by_partition = FALSE, origin = "user"))
  expect_true(.opal_check_structure(x))
  y <- x
  y$outputs$target[nrow(y$outputs)] <- "nowhere"
  expect_error(.opal_check_structure(y), "refers to fleet or index 'nowhere'",
               class = "opal_setup_reference")
  y <- x
  y$outputs$age_lower[nrow(y$outputs)] <- 12
  expect_error(.opal_check_structure(y), "age_lower <= age_upper", class = "opal_setup_option")
  y <- x
  y$outputs$age_upper[nrow(y$outputs)] <- Inf
  expect_error(.opal_check_structure(y), "finite ages", class = "opal_setup_option")
  y <- x
  y$outputs <- rbind(y$outputs, y$outputs[nrow(y$outputs), ])
  expect_error(.opal_check_structure(y), class = "opal_setup_duplicate")
  # The configuration's structure names the new columns.
  y <- cfg
  y$outputs$age_lower <- NULL
  expect_error(opal_config(y), "age_lower \\(double\\)", class = "opal_config_structure")
  y <- cfg
  y$version_map$month <- NULL
  expect_error(opal_config(y), "month \\(integer\\)", class = "opal_config_structure")
  y <- cfg
  y$settings <- y$settings[y$settings$setting != "config_format", ]
  expect_error(opal_config(y), "Setting 'config_format' is missing", class = "opal_setup_setting")
})

test_that("Gemini S2: fraction ranges in messages", {
  # S2: fractions of processes without f = 1 are in [0, 1).
  expect_error(.opal_check_fraction(1, "index", "cpue"),
               "Index of 'cpue' has fraction 1; use [0, 1).", fixed = TRUE)
  expect_error(.opal_check_fraction(1.2, "spawning", "stock", one = TRUE),
               "use [0, 1] (1: the step boundary after ageing)", fixed = TRUE)

})

test_that("Gemini S3 and N1: options, settlement delay, population targets", {
  cfg <- quiet(opal_config(small_data(), dt = 1, catch_method = "harvest_rate"))
  # S3 and N1: options of versions and version_map; population targets.
  x <- cfg
  x$versions$basis[1] <- "weight"
  expect_error(.opal_check_structure(x), "`versions`\\$basis is 'weight'; use \"length\" or \"age\"",
               class = "opal_setup_option")
  x <- cfg
  x$versions$effect[1] <- "mixed"
  expect_error(.opal_check_structure(x), "`versions`\\$effect is 'mixed'; use \"fixed\" or \"random\"",
               class = "opal_setup_option")
  x <- cfg
  x$version_map$quantity[1] <- "selectivity"
  expect_error(.opal_check_structure(x), "`version_map`\\$quantity is 'selectivity'",
               class = "opal_setup_option")
  x <- cfg
  x$recruitment$delay <- -1L
  expect_error(.opal_check_structure(x), "Settlement of 'stock' has delay -1",
               class = "opal_setup_fraction")
  x <- cfg
  x$versions <- rbind(x$versions, data.frame(
    quantity = "growth", version = "base", form = "von_bertalanffy", basis = NA_character_,
    deviation = "none", effect = "fixed", origin = "user"))
  x$version_map <- rbind(x$version_map, data.frame(
    quantity = "growth", target = NA_character_, step = NA_integer_, month = NA_integer_, group = "all",
    version = "base", origin = "user"))
  expect_true(.opal_check_structure(x))
  lookup <- .opal_version_lookup(x, "growth", NA_character_)
  expect_identical(unique(lookup$version), "base")
  expect_identical(nrow(lookup), nrow(x$calendar))
  y <- x
  y$version_map$target[y$version_map$quantity == "growth"] <- "ll"
  expect_error(.opal_check_structure(y),
               "gives target 'll' for growth, a population quantity; its target must be NA",
               class = "opal_setup_reference")
  # Biology quantities with no versions are not required.
  expect_true(.opal_check_structure(cfg))

})

test_that("Gemini S3: weight bin units are converted", {
  # S3: weight samples in tonnes map like the same edges in kg.
  w <- data.frame(fleet = "ps", type = "weight", year = 2002, bin_lower = c(0, 5, 20),
                  bin_upper = c(5, 20, 40), count = 1:3, bin_units = "kg")
  wt <- transform(w, year = 2003, bin_lower = bin_lower / 1000, bin_upper = bin_upper / 1000,
                  bin_units = "t")
  d <- small_data(rbind(comp_rows("ll", 2001, seq(20, 60, 2), units = "cm"), w, wt))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  map <- .opal_composition_mapping(cfg, length_weight = c(a = 2e-5, b = 3))
  weights <- map$samples$mapping[map$samples$type == "weight"]
  expect_length(weights, 2L)
  expect_identical(weights[1], weights[2])

})

test_that("Gemini N2.2: one list of versioned quantities", {
  # N2.2: the structure quantities and #240's versioned quantities agree.
  expect_setequal(names(.opal_quantities), .opal_versioned_quantities)
})

test_that("opakapaka's quickstart data give its 0.2.0 grid and identity mappings", {
  inputs <- opaka_quickstart_inputs()
  d <- quiet(do.call(opal_data, legacy_observation_tables(inputs$data, 1949, 1)))
  cfg <- quiet(opal_config(d, dt = 1, catch_method = "harvest_rate"))
  expect_identical(c(.opal_setting(cfg, "length_bin_start"),
                     .opal_setting(cfg, "length_bin_width")),
                   c(inputs$data$len_bin_start, inputs$data$len_bin_width))
  expect_identical(.opal_setting(cfg, "length_bin_count"), as.integer(inputs$data$n_len))
  expect_silent(map <- .opal_composition_mapping(cfg))
  expect_length(map$matrices, 1L)
  expect_equal(map$matrices[[1]], diag(inputs$data$n_len))
})
