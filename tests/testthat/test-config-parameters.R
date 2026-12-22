# The parameters, likelihood and phases tables (#240) ------------------------------

quiet_config <- function(...) suppressMessages(opal_config(...))

two_fleet_data <- function() {
  comp <- function(fleet, type, year, lower) {
    data.frame(fleet = fleet, type = type, year = year, bin_lower = lower,
               bin_upper = lower + 10, count = c(3, 5, 2),
               bin_units = if (type == "length") "cm" else "kg")
  }
  opal_data(
    catch = data.frame(fleet = rep(c("ll", "ps"), each = 3), year = rep(2001:2003, 2),
                       value = c(120, 135, 110, 50, 60, 55), units = "t"),
    indices = rbind(
      data.frame(index = "ll_cpue", fleet = "ll", year = 2001:2003, value = c(1.2, 1, 0.9),
                 sd_log = 0.2),
      data.frame(index = "survey", fleet = "ll", year = 2001:2003, value = c(3, 2, 2.5),
                 sd_log = 0.3)),
    compositions = rbind(comp("ps", "length", 2002, c(20, 30, 40)),
                         comp("ll", "length", 2002, c(40, 50, 60)),
                         comp("ll", "weight", 2003, c(1, 11, 21))))
}

test_that("opal_config() writes the default parameters rows", {
  cfg <- quiet_config(two_fleet_data(), dt = 0.25)
  p <- cfg$parameters
  expect_identical(names(p), names(.opal_config_schema$parameters))
  expect_identical(opal_config(cfg), cfg)
  expect_false(anyDuplicated(config_table_key(p, "parameters")) > 0)
  expect_true(all(p$group == "all"))
  # Catchability: one version per index series, estimated; the index
  # observation terms per series (target = index), fixed.
  q <- p[p$quantity %in% c("catchability", "index_observation"), ]
  expect_identical(q$quantity, rep(c("catchability", "index_observation"), c(2, 6)))
  expect_identical(q$parameter, rep(c("catchability", "index_creep", "index_extra_sd",
                                      "index_hyperstability"), each = 2))
  expect_identical(q$version, c("ll_cpue", "survey", rep(NA, 6)))
  expect_identical(q$target, c(NA, NA, rep(c("ll_cpue", "survey"), 3)))
  # Catchability starts at the index's scale, its geometric mean (#246).
  g <- c(exp(mean(log(c(1.2, 1, 0.9)))), exp(mean(log(c(3, 2, 2.5)))))
  expect_equal(q$init, c(g, rep(c(0, 0, 1), each = 2)))
  expect_identical(q$origin[1:2], c("data", "data"))
  expect_identical(q$estimate, rep(c(TRUE, FALSE, FALSE, FALSE), each = 2))
  expect_identical(q$transform, rep(c("log", "none", "log", "log"), each = 2))
  # 0.2.0's get_bounds() for log_cpue_q, in table units, scaled by the start.
  expect_equal(q$lower[1:2], 0.001 * g)
  expect_equal(q$upper[1:2], 10 * g)
  expect_equal(.opal_parameter_to_engine(q$lower[1], "catchability", 0.25), log(0.001 * g[1]))
  # The fixed values switch each term off, as 0.2.0's defaults do.
  engine <- mapply(.opal_parameter_to_engine, q$init[-(1:2)], q$parameter[-(1:2)],
                   MoreArgs = list(dt = 0.25))
  expect_identical(unname(engine), rep(c(0, -Inf, 0), each = 2))
  # Dispersion rows (#246): the default preset's Dirichlet-multinomial, one per
  # fleet and composition type, theta 1, estimated, origin "default".
  d <- p[p$quantity == "composition_dispersion", ]
  expect_identical(d$parameter, c("length_comp_theta", "length_comp_theta",
                                  "weight_comp_theta"))
  expect_identical(d$target, c("ll", "ps", "ll"))
  expect_true(all(d$init == 1 & d$estimate & d$origin == "default"))
  expect_true(all(d$prior == "lognormal" & d$prior_par1 == 1 & d$prior_par2 == 2))
  # One recruitment deviation per step, and its bias adjustment.
  rdev <- p[p$parameter == "recruitment_deviation", ]
  expect_identical(rdev$index, seq_len(nrow(cfg$calendar)))
  expect_true(all(rdev$init == 0 & rdev$estimate & rdev$lower == -5 & rdev$upper == 5))
  bias <- p[p$parameter == "recruitment_bias_adjustment", ]
  expect_identical(bias$index, seq_len(nrow(cfg$calendar)))
  expect_true(all(bias$init == 1 & !bias$estimate))
  # Defaults of the other columns; the structural rows are defaults.
  expect_true(all(is.na(p$share) & is.na(p$phase) & !p$random & p$prior_lambda == 1))
  s <- p$quantity %in% c("selectivity_length", "selectivity_age")
  expect_identical(unique(p$origin[!s & p$quantity != "catchability"]), "default")
  # Default priors (#246, default preset): catchability lognormal SD 1.5 and
  # selectivity normal SD 2, centred on the starts; none on the others.
  qq <- p$quantity == "catchability"
  expect_true(all(p$prior[qq] == "lognormal" & p$prior_par1[qq] == p$init[qq] &
                    p$prior_par2[qq] == 1.5))
  expect_true(all(p$prior[s] %in% c("normal", "lognormal", "logitnormal") &
                    p$prior_par1[s] == p$init[s]))
  dd <- p$quantity == "composition_dispersion"
  expect_true(all(p$prior[!s & !qq & !dd] == "none" & is.na(p$prior_par1[!s & !qq & !dd])))
  expect_identical(nrow(cfg$phases), 0L)
})

test_that("opal_config() writes the default likelihood rows", {
  cfg <- quiet_config(two_fleet_data(), dt = 0.25)
  l <- cfg$likelihood
  expect_identical(names(l), names(.opal_config_schema$likelihood))
  expect_identical(l$component, c("index", "index", "length_composition", "length_composition",
                                  "weight_composition", "recruitment", "initial_recruitment",
                                  "prior", "penalty"))
  expect_identical(l$target, c("ll_cpue", "survey", "ll", "ps", "ll", NA, NA, NA, NA))
  expect_true(all(l$use & l$lambda == 1))
  expect_identical(unique(l$origin), "default")
  # Compositions: the Dirichlet-multinomial under the default preset (#246),
  # the multinomial under the legacy preset.
  expect_identical(l$distribution, c("lognormal", "lognormal",
                                     rep("dirichlet_multinomial", 3), rep(NA, 4)))
  leg <- quiet_config(two_fleet_data(), dt = 0.25, preset = "legacy")$likelihood
  expect_identical(leg$distribution, c("lognormal", "lognormal", rep("multinomial", 3),
                                       rep(NA, 4)))
  comp <- l[3:5, ]
  expect_identical(comp$var_adjust, c(1, 1, 1))
  expect_identical(comp$add_to_comp, rep(1e-8, 3))
  expect_true(all(is.na(comp$n_cap) & is.na(comp$min_size) & is.na(comp$max_size)))
  expect_identical(comp$tails, rep("accumulate", 3))
  expect_identical(comp$form, rep("auto", 3))
  expect_identical(comp$length_time, rep("observation", 3))
  other <- l[-(3:5), ]
  expect_true(all(is.na(other$var_adjust) & is.na(other$add_to_comp) & is.na(other$tails) &
                    is.na(other$form) & is.na(other$length_time)))
  expect_false(anyDuplicated(config_table_key(l, "likelihood")) > 0)
})

test_that("default tables follow the data: no indices, no compositions, annual steps", {
  dat <- opal_data(catch = data.frame(fleet = "ll", year = 2001:2010, value = 100, units = "t"))
  cfg <- quiet_config(dat, dt = 1)
  # No length grid (no compositions): no selectivity rows, as natural units
  # need the grid (CONFIG-SPEC 5.12a, B1); the deviations remain.
  expect_identical(unique(cfg$parameters$quantity), "recruitment_deviation")
  expect_identical(nrow(cfg$parameters), 20L)
  expect_identical(cfg$likelihood$component,
                   c("recruitment", "initial_recruitment", "prior", "penalty"))
  expect_identical(opal_config(cfg), cfg)
  # io_yft_obs: one index series ('llcpue'), length compositions per fleet.
  cfg <- quiet_config(io_yft_obs, dt = 0.25)
  q <- cfg$parameters[cfg$parameters$parameter == "catchability", ]
  expect_identical(q$version, "llcpue")
  fleets <- io_yft_obs$fleets$fleet
  lc <- cfg$likelihood[cfg$likelihood$component == "length_composition", ]
  expect_identical(lc$target, fleets[fleets %in% io_yft_obs$compositions$fleet])
  expect_identical(sum(cfg$parameters$parameter == "recruitment_deviation"),
                   nrow(cfg$calendar))
})

test_that("each parameter converts to the engine scale and back (CONFIG-SPEC 5.12)", {
  spec <- .opal_parameter_spec
  for (dt in c(1, 0.5, 0.25)) {
    for (i in seq_len(nrow(spec))) {
      p <- spec$parameter[i]
      x <- c(0.2, 1, 3.5)
      y <- .opal_parameter_to_engine(x, p, dt)
      expect_equal(.opal_parameter_from_engine(y, p, dt), x, info = paste(p, dt))
    }
  }
  # Rates are annual, ages in years.
  expect_identical(.opal_parameter_to_engine(0.8, "natural_mortality", 0.25), 0.2)
  expect_identical(.opal_parameter_to_engine(0.4, "growth_k", 0.25), log(0.1))
  expect_identical(.opal_parameter_to_engine(0.4, "initial_f", 0.25), log(0.1))
  expect_identical(.opal_parameter_to_engine(1.5, "growth_ref_age_1", 0.25), 6)
  expect_identical(.opal_parameter_to_engine(2, "growth_t50", 0.5), 4)
  expect_identical(.opal_parameter_from_engine(6, "growth_ref_age_2", 0.25), 1.5)
  # Deviations of a versioned quantity are named after it.
  expect_identical(.opal_parameter_spec_row("selectivity_length_deviation")$transform, "none")
  expect_identical(.opal_parameter_spec_row("catchability_deviation_sd")$transform, "log")
  expect_null(.opal_parameter_spec_row("not_a_parameter"))
  expect_error(.opal_parameter_to_engine(1, "not_a_parameter", 1), "Unknown parameter")
  # Every registry row names a quantity of CONFIG-SPEC section 7.2.
  quantities <- c(.opal_form_quantities(reserved = FALSE), "recruitment_deviation", "initial_state",
                  "index_observation", "composition_dispersion")
  expect_true(all(unlist(spec$quantity) %in% quantities))
  expect_false(anyDuplicated(spec$parameter) > 0)
  expect_false(anyDuplicated(stats::na.omit(spec$engine)) > 0)
})

test_that("registry bounds are get_bounds()'s and time scales are CONFIG-SPEC 5.12's", {
  spec <- .opal_parameter_spec
  # Every engine parameter name in an obj: get_bounds() gives 0.2.0's bounds.
  engine <- spec$engine[spec$source == "parameter" & !is.na(spec$engine)]
  obj <- list(par = stats::setNames(rep(0, length(engine)), engine))
  b <- get_bounds(obj, NULL)
  i <- match(b$parameter, spec$engine)
  expect_identical(spec$engine_lower[i], b$lower)
  expect_identical(spec$engine_upper[i], b$upper)
  # Time-scaled parameters, from CONFIG-SPEC 5.12 (dt = 0.25): annual rates
  # are multiplied by dt, ages in years divided by it, then logged where the
  # engine value is a log.
  scaled <- list(initial_f = log(0.2), growth_k = log(0.2), growth_rmax = log(0.2),
                 growth_k_cessation = log(0.2), natural_mortality = 0.2, movement = 0.2,
                 growth_t50 = 6, growth_age_offset = 6, growth_ref_age_1 = 6,
                 growth_ref_age_2 = 6)
  expect_setequal(spec$parameter[spec$scale != "none"], names(scaled))
  for (p in names(scaled)) {
    x <- if (scaled[[p]] == 6) 1.5 else 0.8
    expect_identical(.opal_parameter_to_engine(x, p, 0.25), scaled[[p]], info = p)
    expect_identical(.opal_parameter_from_engine(scaled[[p]], p, 0.25), x, info = p)
  }
  # Unscaled parameters are unchanged or logged only.
  expect_identical(.opal_parameter_to_engine(0.7, "steepness", 0.25), log(0.7))
  expect_identical(.opal_parameter_to_engine(0.7, "selectivity", 0.25), 0.7)
})

test_that("priors convert between table and engine terms (CONFIG-SPEC 5.9, 8.2)", {
  # Lognormal on a log-transformed parameter: a normal prior on the log scale.
  e <- .opal_prior_to_engine("lognormal", 0.4, 0.3, "growth_k", 0.25)
  expect_identical(e, list(type = "normal", par1 = log(0.1), par2 = 0.3))
  expect_null(.opal_prior_to_engine("normal", 0.4, 0.3, "growth_k", 0.25))
  expect_null(.opal_prior_to_engine("beta", 0.4, 0.3, "steepness", 1))
  expect_null(.opal_prior_to_engine("none", NA, NA, "steepness", 1))
  # Untransformed parameters convert linearly.
  expect_identical(.opal_prior_to_engine("normal", 0.8, 0.4, "natural_mortality", 0.25),
                   list(type = "normal", par1 = 0.2, par2 = 0.1))
  expect_identical(.opal_prior_to_engine("normal", 0, 2, "selectivity", 0.25),
                   list(type = "normal", par1 = 0, par2 = 2))
  expect_identical(.opal_prior_to_engine("beta", 0.5, 2, "maturity", 0.25),
                   list(type = "beta", par1 = 0.5, par2 = 2))
  expect_null(.opal_prior_to_engine("beta", 0.5, 2, "natural_mortality", 0.25))
  # And back (imports).
  t <- .opal_prior_from_engine("normal", log(0.1), 0.3, "growth_k", 0.25)
  expect_equal(t, list(prior = "lognormal", par1 = 0.4, par2 = 0.3))
  expect_null(.opal_prior_from_engine("student", 0, 1, "growth_k", 0.25))
  expect_identical(.opal_prior_from_engine("normal", 0.2, 0.1, "natural_mortality", 0.25),
                   list(prior = "normal", par1 = 0.8, par2 = 0.4))
  expect_equal(.opal_prior_from_engine("lognormal", log(0.2), 0.1, "natural_mortality", 0.25),
               list(prior = "lognormal", par1 = 0.8, par2 = 0.1))
  # Every accepted type on each scale, table to engine and back (dt = 0.25).
  cases <- list(
    # untransformed, unscaled
    list("normal", 0.5, 2, "selectivity", list(type = "normal", par1 = 0.5, par2 = 2)),
    list("student", 0.5, 2, "selectivity", list(type = "student", par1 = 0.5, par2 = 2)),
    list("lognormal", 2, 0.3, "selectivity", list(type = "lognormal", par1 = log(2), par2 = 0.3)),
    list("beta", 0.5, 10, "maturity", list(type = "beta", par1 = 0.5, par2 = 10)),
    # untransformed, ages in years (engine = years / dt)
    list("normal", 2, 0.4, "growth_t50", list(type = "normal", par1 = 8, par2 = 1.6)),
    list("student", 2, 0.4, "growth_t50", list(type = "student", par1 = 8, par2 = 1.6)),
    list("lognormal", 2, 0.3, "growth_t50", list(type = "lognormal", par1 = log(8), par2 = 0.3)),
    # untransformed, annual rate (engine = rate x dt)
    list("normal", 0.8, 0.4, "natural_mortality", list(type = "normal", par1 = 0.2, par2 = 0.1)),
    list("lognormal", 0.8, 0.3, "natural_mortality",
         list(type = "lognormal", par1 = log(0.2), par2 = 0.3)),
    # log-transformed, annual rate
    list("lognormal", 0.8, 0.3, "growth_k", list(type = "normal", par1 = log(0.2), par2 = 0.3)))
  for (k in cases) {
    e <- .opal_prior_to_engine(k[[1]], k[[2]], k[[3]], k[[4]], 0.25)
    expect_identical(e, k[[5]], info = paste(k[[1]], k[[4]]))
    # Back (exp(log(x)) may differ in the last bit; the bundled models' priors
    # round-trip exactly, tested below).
    expect_equal(.opal_prior_from_engine(e$type, e$par1, e$par2, k[[4]], 0.25),
                 list(prior = k[[1]], par1 = k[[2]], par2 = k[[3]]),
                 tolerance = 1e-15, info = paste(k[[1]], k[[4]]))
  }
  expect_null(.opal_prior_to_engine("beta", 2, 10, "growth_t50", 0.25))
  # One type per call.
  expect_error(.opal_prior_to_engine(c("normal", "normal"), 0, 1, "selectivity", 1))
  # Bounds of the wrong length are an error, not recycled.
  expect_error(.opal_parameter_rows("growth", "growth_k", c(0.2, 0.3), 1, lower = c(0, 0, 0)),
               "length 1 or 2")
})

test_that("the tables hold every parameter, map, prior and lambda of the bundled models", {
  for (name in names(models <- legacy_models())) {
    model <- models[[name]]
    rows <- legacy_parameter_rows(model)
    expect_identical(unique(rows$origin), "preset")
    expect_silent(.opal_config_check_table(rows, "parameters"))
    expect_false(anyDuplicated(config_table_key(rows, "parameters")) > 0, info = name)
    # Values: every parameter and fixed data field rebuilds bit for bit.
    fields <- c(names(model$parameters), intersect(legacy_data_fields, names(model$data)))
    for (field in fields) {
      source <- if (field %in% names(model$parameters)) model$parameters[[field]] else
        model$data[[field]]
      rebuilt <- legacy_engine_value(rows, field, model)
      # Storage mode (A1, A2 integer) is shape, restored by the legacy record.
      if (name == "opal_baseline" && field == "log_cpue_q") {
        # The tables hold q = exp(log_cpue_q): the estimated value comes back as
        # log(exp(source)), exact but a few ulps from the source (#321).
        expect_identical(as.double(rebuilt), log(exp(as.double(source))),
                         info = paste(name, field))
      } else {
        expect_identical(as.double(rebuilt), as.double(source), info = paste(name, field))
      }
    }
    # Map: estimate and share give the source map's levels per element.
    for (field in names(model$map)) {
      p <- legacy_spec(field)$parameter
      r <- rows[rows$parameter == p, , drop = FALSE]
      share <- ifelse(r$estimate, r$share, NA_character_)
      lay <- legacy_layout(field, model$parameters[[field]], model$data, model$parameters)
      ord <- order(match(paste(r$version, r$target, r$index),
                         paste(lay$version, lay$target, lay$index)))
      source <- as.character(model$map[[field]])
      expect_identical(rep_len(source, length(ord)), share[ord], info = paste(name, field))
      # Levels in numeric order when every label is a whole number (0.2.0's
      # maps), else in order of first appearance.
      labels <- unique(stats::na.omit(share[ord]))
      if (all(grepl("^[0-9]+$", labels))) labels <- labels[order(as.numeric(labels))]
      rebuilt <- factor(share[ord], levels = labels)
      expect_identical(levels(rebuilt), levels(model$map[[field]]), info = paste(name, field))
    }
    # Priors: each entry converts back to the source's type and values.
    for (pr in model$data$priors) {
      field <- names(model$parameters)[pr$index]
      p <- legacy_spec(field)$parameter
      r <- rows[rows$parameter == p, , drop = FALSE]
      lay <- legacy_layout(field, model$parameters[[field]], model$data, model$parameters)
      r <- r[order(match(paste(r$version, r$target, r$index),
                         paste(lay$version, lay$target, lay$index))), , drop = FALSE]
      back <- .opal_prior_to_engine(r$prior[1], r$prior_par1, r$prior_par2, p, model$dt)
      expect_identical(back$type, pr$type, info = paste(name, field))
      expect_identical(back$par1, rep_len(pr$par1, nrow(r)), info = paste(name, field))
      expect_identical(back$par2, rep_len(pr$par2, nrow(r)), info = paste(name, field))
      expect_identical(r$prior_lambda, rep_len(as.numeric(pr$lambda %||% 1), nrow(r)))
    }
    # Likelihood: lambdas, switches, sample-size adjustments.
    lik <- legacy_likelihood_rows(model)
    expect_silent(.opal_config_check_table(lik, "likelihood"))
    expect_false(anyDuplicated(config_table_key(lik, "likelihood")) > 0, info = name)
    lambdas <- get_lambdas(model$data)
    idx <- lik[lik$component == "index", ]
    expect_identical(idx$lambda, lambdas$cpue[seq_len(nrow(idx))], info = name)
    expect_identical(any(idx$use), isTRUE(model$data$cpue_switch > 0), info = name)
    lc <- lik[lik$component == "length_composition", ]
    if (nrow(lc)) {
      f <- match(lc$target, legacy_fleet_names(model$data$n_fishery))
      expect_identical(match(unique(lc$distribution),
                             c("multinomial", "dirichlet", "dirichlet_multinomial")),
                       as.integer(model$data$lf_switch), info = name)
      expect_identical(lc$var_adjust, rep_len(as.numeric(model$data$lf_var_adjust %||% 1),
                                              model$data$n_fishery)[f], info = name)
      removal <- model$data$removal_switch_f %||% rep(0, model$data$n_fishery)
      expect_identical(as.numeric(!lc$use), as.numeric(removal[f]), info = name)
      # Values 0.2.0 models set: add_to_comp (opakapaka 1e-10), tails, and
      # min/max bins as the sizes of the bins' lower edges.
      if (!is.null(model$data$lf_addtocomp)) {
        expect_identical(unique(lc$add_to_comp), model$data$lf_addtocomp, info = name)
      }
      if (!is.null(model$data$lf_tails)) {
        expect_identical(unique(lc$tails), model$data$lf_tails, info = name)
      }
      for (end in c("min", "max")) {
        bins <- model$data[[paste0("lf_", end, "bin")]]
        if (is.null(bins)) next
        expect_identical(match(lc[[paste0(end, "_size")]], model$data$len_lower),
                         as.integer(rep_len(bins, model$data$n_fishery)[f]),
                         info = paste(name, end))
      }
    }
    wc <- lik[lik$component == "weight_composition", ]
    if (nrow(wc)) {
      f <- match(wc$target, legacy_fleet_names(model$data$n_fishery))
      expect_identical(match(unique(wc$distribution),
                             c("multinomial", "dirichlet", "dirichlet_multinomial")),
                       as.integer(model$data$wf_switch), info = name)
      expect_identical(wc$var_adjust, rep_len(as.numeric(model$data$wf_var_adjust %||% 1),
                                              model$data$n_fishery)[f], info = name)
    }
  }
  # The fields the checks above read are set by these models.
  models <- legacy_models()
  expect_false(is.null(models$opakapaka$data$lf_addtocomp))
  expect_false(is.null(models$opal_baseline$data$wf_var_adjust))
})

test_that("io_yft's quarterly catchability is one series with four versions", {
  # io_yft_data's four quarterly series are io_yft_obs's one series 'llcpue'
  # (#247); its quarterly q are catchability versions (versions and
  # version_map rows from #241), one parameters row each. The index
  # observation terms stay one row per series (io_yft_data's four series
  # have equal values).
  cfg <- quiet_config(io_yft_obs, dt = 0.25)
  p <- cfg$parameters
  keep <- !(p$quantity == "catchability")
  versions <- paste0("llcpue_q", 1:4)
  q <- .opal_parameter_rows("catchability", "catchability",
                            .opal_parameter_from_engine(io_yft_parameters$log_cpue_q,
                                                        "catchability", 0.25),
                            0.25, version = versions, estimate = TRUE)
  cfg$parameters <- rbind(p[keep, ], q)
  obs <- cfg$parameters[cfg$parameters$quantity == "index_observation", ]
  expect_identical(obs$target, rep("llcpue", 3))
  for (x in c("index_creep", "index_extra_sd", "index_hyperstability")) {
    engine <- io_yft_parameters[[.opal_parameter_spec$engine[.opal_parameter_spec$parameter == x]]]
    expect_identical(rep(.opal_parameter_to_engine(obs$init[obs$parameter == x], x, 0.25), 4),
                     engine)
  }
  row.names(cfg$parameters) <- NULL
  expect_identical(opal_config(cfg), cfg)
  expect_false(anyDuplicated(config_table_key(cfg$parameters, "parameters")) > 0)
  back <- .opal_parameter_to_engine(cfg$parameters$init[cfg$parameters$parameter ==
                                                          "catchability"], "catchability", 0.25)
  expect_identical(back, io_yft_parameters$log_cpue_q)
})

test_that("rows by partition group need no new columns (D1)", {
  cfg <- quiet_config(two_fleet_data(), dt = 1)
  sexed <- .opal_parameter_rows("growth", "growth_k", c(0.3, 0.35), 1, version = "base",
                                group = c("female", "male"), estimate = TRUE)
  m <- .opal_parameter_rows("natural_mortality", "natural_mortality", rep(0.4, 6), 1,
                            version = "base", group = rep(c("female", "male"), each = 3),
                            index = rep(1:3, 2))
  cfg$parameters <- rbind(cfg$parameters, sexed, m)
  expect_identical(opal_config(cfg), cfg)
  expect_false(anyDuplicated(config_table_key(cfg$parameters, "parameters")) > 0)
  # Likelihood weights per sex of one fleet's compositions: rows by group.
  expect_true(all(cfg$likelihood$group == "all"))
  by_sex <- .opal_likelihood_rows("length_composition", c("ll", "ll"),
                                  lambda = c(1, 0.5), group = c("female", "male"))
  cfg$likelihood <- rbind(cfg$likelihood[cfg$likelihood$component != "length_composition" |
                                           cfg$likelihood$target != "ll", ], by_sex)
  row.names(cfg$likelihood) <- NULL
  expect_identical(opal_config(cfg), cfg)
  expect_false(anyDuplicated(config_table_key(cfg$likelihood, "likelihood")) > 0)
})

test_that("phases: the cumulative form is the phase column, the explicit form the table", {
  cfg <- quiet_config(two_fleet_data(), dt = 1)
  p <- cfg$parameters
  # Cumulative: q free from phase 1, recruitment deviations from phase 2.
  p$phase[p$parameter == "recruitment_deviation"] <- 2L
  cfg$parameters <- p
  expect_identical(opal_config(cfg), cfg)
  # Explicit: the deviations free in phase 1, held in phase 2, free in 3 (a
  # middle-phase hold the phase column cannot express).
  rdev <- p[p$parameter == "recruitment_deviation", ]
  phases <- do.call(rbind, lapply(1:3, function(k) {
    .opal_data_frame(list(
      phase = rep(k, nrow(rdev)), quantity = rdev$quantity, parameter = rdev$parameter,
      version = rdev$version, target = rdev$target, group = rdev$group, index = rdev$index,
      free = rep(k != 2L, nrow(rdev))), nrow(rdev))
  }))
  cfg$phases <- phases
  expect_identical(opal_config(cfg), cfg)
  expect_false(anyDuplicated(config_table_key(cfg$phases, "phases")) > 0)
})
