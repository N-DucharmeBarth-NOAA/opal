# Estimates by name and data weights of a fit on the new engine (#301; R/opal-names-v7.R,
# R/objective-terms.R). Comparisons and start values are in test-compare-v7.R.

test_that("every estimated row has a name of its own, also with partitions and late versions", {
  names_all_stages()
  parts <- names_parts()
  late <- names_late()
  for (cfg in list(engine_config(), parts, late)) {
    e <- names_estimates(names_attach(cfg))
    expect_identical(anyDuplicated(e$label), 0L)
    # In the model with partitions each has a version of its own of these, so "base" is not used.
    unused <- c("base:growth_L1", "base:growth_k", "a:l50", "a:l95_minus_l50")
    expect_setequal(c(e$label, if (nrow(cfg$partitions) > 1L) unused), names_by_hand(cfg))
    # The keys and the value are those of one row of the table.
    p <- cfg$parameters
    for (i in seq_len(nrow(e))) {
      same <- function(column) (p[[column]] == e[[column]][i]) %in% TRUE |
        is.na(p[[column]]) & is.na(e[[column]][i])
      row <- which(same("quantity") & same("parameter") & same("version") & same("target") &
                     (same("index") | is.na(p$index)))
      expect_length(row, 1L)
      expect_equal(e$estimate[i], p$init[row], tolerance = 1e-10, info = e$label[i])
    }
  }
  e <- names_estimates(names_attach(parts))
  expect_true(all(c("base_female:growth_L1", "base_male:growth_L1", "base:growth_cv_1",
                    "base_small:growth_cv_1", "a_female:l50", "a_male:l50", "b:a50",
                    "a:initial_f") %in% e$label))
  e <- names_estimates(names_attach(late))
  expect_true(all(c("a_2001:l50", "a_2004:l50", "b:l50", "cpue_2001:catchability",
                    "cpue_2003:catchability") %in% e$label))
})

test_that("a parameter that the engine has under the same name is one with a name", {
  # No estimate is so today: the engine's log_B0 is called B0 here.
  fit <- names_attach(s301_free(s301_config(), "B0"))
  rename <- function(x) stats::setNames(x, sub("^log_B0$", "B0", names(x)))
  for (part in c("parameters", "map")) fit[[part]] <- rename(fit[[part]])
  fit$fit$parameters <- rename(fit$fit$parameters)
  fit$fit$opt$par <- rename(fit$fit$opt$par)
  spec <- .opal_parameter_spec
  spec$engine[spec$engine %in% "log_B0"] <- "B0"
  local_mocked_bindings(.opal_parameter_spec = spec)
  expect_true("B0" %in% .opal_named_estimates(fit)$elements$label)
  expect_true("B0" %in% .opal_sel_labels(fit))
  bound <- data.frame(parameter = "B0", bound_value = log(500))
  expect_match(.opal_table_bounds(fit, bound), "^500")
  expect_match(.opal_sel_label_bounds(fit, "B0"), "^B0 [0-9.]+ .*[(]B0[)]$")
})

test_that("a parameter that only one version of a quantity has is named with the version", {
  names_all_stages()
  cfg <- names_parts()
  k <- cfg$versions$quantity == "growth" & cfg$versions$version == "base_male"
  cfg$versions$form[k] <- "richards"
  shape <- cfg$parameters[cfg$parameters$parameter == "growth_k" &
                            cfg$parameters$version %in% "base_male", ]
  shape$parameter <- "growth_richards_b"
  shape$transform <- "none"
  shape$init <- 1.2
  cfg$parameters <- rbind(cfg$parameters, shape)
  row.names(cfg$parameters) <- NULL
  e <- names_estimates(names_attach(cfg))
  expect_equal(e$estimate[e$label == "base_male:growth_richards_b"], 1.2)
  expect_true(all(e$label %in% names_by_hand(cfg)))
})

test_that("a group and two quantities of one name are told apart in the label", {
  e <- data.frame(quantity = c("selectivity_length", "selectivity_age", "recruitment_split", "B0"),
                  parameter = c("selectivity", "selectivity", "split", "B0"),
                  version = c("a", "a", "base", "base"), target = NA_character_,
                  group = c("all", "all", "female", "all"),
                  slot = c("peak", "peak", NA, NA), index = NA_integer_, year = NA_integer_,
                  step_in_year = NA_integer_, age = NA_real_)
  expect_identical(.opal_row_labels(e, 1L),
                   c("a:peak (selectivity_length)", "a:peak (selectivity_age)", "split (female)",
                     "B0"))
  # Two groups: the group tells them apart, the quantity is not needed.
  two <- e[c(3L, 3L, 4L), ]
  two$group[2] <- "male"
  expect_identical(.opal_row_labels(two, 1L), c("split (female)", "split (male)", "B0"))
})

test_that("years, steps and ages in the names are those of the calendar", {
  cfg <- engine_albacore()
  cfg <- s301_free(cfg, "initial_deviation")
  cfg$parameters$share[cfg$parameters$parameter == "initial_deviation"] <- NA
  e <- names_estimates(names_attach(cfg))
  ages <- e[e$parameter == "initial_deviation", ]
  expect_identical(ages$label, sprintf("initial_deviation[age %d]", 1:6))
  expect_equal(ages$age, 1:6)
  # Two steps in each year.
  years <- 2001:2003
  two <- engine_quiet(opal_config(engine_data(years = years), dt = 0.5,
                                  catch_method = "harvest_rate", biology = engine_biology()))
  e <- names_estimates(names_attach(two))
  e <- e[e$parameter == "recruitment_deviation", ]
  expect_identical(e$label, sprintf("recruitment_deviation[%d, step %d]", rep(years, each = 2),
                                    rep(1:2, 3)))
  expect_identical(as.integer(e$year), rep(years, each = 2))
  expect_identical(as.integer(e$step_in_year), rep(1:2, 3))
})

test_that("standard errors are those of the table's scale, worked out by hand", {
  # One index, catchability and B0 estimated, a deviation too: all worked out from the Hessian.
  cfg <- s301_free(s301_config(rec_lambda = 1), c("B0", "recruitment_deviation"))
  cfg <- s301_lognormal(cfg, "B0", 660, 0.3)
  fit <- s301_fit(cfg)
  e <- as.data.frame(opal_estimates(fit))
  par <- fit$fit$opt$par
  se <- unname(names_engine_se(fit))
  at <- match(e$engine_name, names_expanded(par))
  expect_false(anyNA(at))
  log_scale <- e$parameter %in% c("B0", "catchability")
  expect_identical(sum(log_scale), 2L)
  value <- ifelse(log_scale, exp(par[at]), par[at])
  expect_equal(e$estimate, unname(value), tolerance = 1e-10)
  expect_equal(e$se, unname(ifelse(log_scale, value, 1) * se[at]), tolerance = 1e-5)
  expect_identical(e$se_method, ifelse(log_scale, "delta", "direct"))
})

test_that("selectivity slots are given in the units of the table, with their slope", {
  x <- s301_fit(engine_config())
  e <- as.data.frame(opal_estimates(x))
  k <- which(e$version == "a" & !is.na(e$slot))
  expect_identical(e$slot[k], c("l50", "l95_minus_l50"))
  expect_identical(e$unit[k], c("cm", "cm"))
  # A location is the mean of the grid's midpoints plus their SD times the engine's value, a
  # width the SD times the exponential of it.
  mid <- seq(10, 90, by = 10) + 5
  par <- x$fit$opt$par
  at <- unname(par[match(e$engine_name[k], names_expanded(par))])
  expect_equal(e$estimate[k], c(mean(mid) + sd(mid) * at[1], sd(mid) * exp(at[2])))
  expect_equal(e$se[k], c(sd(mid), sd(mid) * exp(at[2])) *
                 unname(names_engine_se(x)[e$engine_name[k]]), tolerance = 1e-4)
})

test_that("one estimate that several rows share is one row that names them all", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  rows <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$share[rows[2:4]] <- "middle"
  for (engine in c("event_walk", "0.2.0")) {
    e <- names_estimates(names_attach(cfg, engine))
    e <- e[e$parameter == "recruitment_deviation", ]
    expect_identical(e$label, sprintf("recruitment_deviation[%d]", c(2001, 2002, 2005)))
    expect_identical(e$shared, c(NA, "recruitment_deviation[2003]; recruitment_deviation[2004]", NA),
                     info = engine)
  }
})

test_that("random effects have the same names, values and errors on both engines", {
  cfg <- s301_random(s301_free(s301_config(rec_lambda = 1, preset = "legacy"),
                               "recruitment_deviation"))
  fits <- lapply(c("event_walk", "0.2.0"), function(e) s301_fit(s301_object(cfg, engine = e)))
  e <- lapply(fits, function(x) as.data.frame(opal_estimates(x)))
  new <- e[[1]]
  old <- e[[2]][match(new$label, e[[2]]$label), ]
  row.names(old) <- NULL
  expect_identical(sum(new$effect == "random"), 5L)
  expect_true(all(new$se > 0))
  expect_equal(new, old, tolerance = 1e-5)
  expect_error(opal_data_weights(fits[[1]]), class = "opal_weights_fit")
  # The terms at the modes, which opal_compare() shows.
  expect_equal(.opal_term_values(fits[[1]]), .opal_term_values(fits[[2]]), tolerance = 1e-6)
})

test_that("another name in the engine changes no name of an estimate, also of a stored fit (R5)", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  stored <- names_attach(cfg)
  before <- names_estimates(stored)
  k <- .opal_parameter_spec$engine %in% "rdev_y"
  expect_true(any(k))
  renamed <- .opal_parameter_spec
  renamed$engine[k] <- "rdev_est"
  local_mocked_bindings(.opal_parameter_spec = renamed,
                        .opal_former_names = c(rdev_est = "rdev_y"))
  after <- names_estimates(stored)
  expect_identical(after, before)
  i <- s301_conditions(cfg2 <- init_from(cfg, stored))
  expect_identical(nrow(i), 0L)
  expect_equal(cfg2$parameters$init, cfg$parameters$init, tolerance = 1e-12)
})

test_that("a configuration that is not the fit's is an error that names what differs", {
  cfg <- s301_config()
  fit <- names_attach(cfg)
  weights <- opal_data_weights(fit)
  # What does not say which model it is, may differ.
  same <- cfg
  same$parameters$origin <- "user"
  same$parameters$phase <- 2L
  class(same$parameters) <- c("tbl_df", "tbl", "data.frame")
  for (given in list(cfg, same, s301_setup(cfg))) {
    expect_identical(names_estimates(fit, cfg = given), names_estimates(fit))
    expect_identical(opal_data_weights(fit, given), weights)
  }
  other <- cfg
  other$parameters$init[other$parameters$parameter == "B0"] <- 700
  more <- s301_quiet(weights(cfg, "index", lambda = 2))
  for (f in list(function(x) opal_estimates(fit, x), function(x) opal_data_weights(fit, x))) {
    error <- expect_error(f(other), class = "opal_config_mismatch")
    expect_match(conditionMessage(error), "differ in `parameters` (", fixed = TRUE)
    expect_match(conditionMessage(expect_error(f(more), class = "opal_config_mismatch")),
                 "`likelihood`", fixed = TRUE)
  }
  expect_error(opal_estimates(fit, 1), class = "opal_estimates_argument")
  expect_error(opal_data_weights(fit, 1), class = "opal_weights_fit")
  # The same rows in another order.
  turned <- cfg
  turned$parameters <- turned$parameters[rev(seq_len(nrow(cfg$parameters))), ]
  turned$data$indices$year <- as.double(turned$data$indices$year)
  error <- expect_error(opal_estimates(fit, turned), class = "opal_config_mismatch")
  expect_match(conditionMessage(error), "(the order of rows and the type of columns count)",
               fixed = TRUE)
})

test_that("the weights of the data are the engine's terms, by series, version and fleet", {
  names_all_stages()
  cfg <- names_late()
  fit <- names_attach(cfg)
  w <- as.data.frame(opal_data_weights(fit))
  expect_identical(w$target[1:4], c("cpue (cpue_2001)", "cpue (cpue_2003)", "a", "b"))
  expect_identical(w$n_obs[1:4], c(2L, 3L, 5L, 5L))
  expect_equal(sum(w$nll), fit$fit$opt$objective, tolerance = 1e-10)
  expect_equal(sum(w$share), 1)
  report <- opal_report(fit)
  expect_equal(w$sd_log[1:2], c(0.2, 0.2))
  for (name in c("recruitment", "initial_recruitment", "prior", "penalty")) {
    expect_equal(w$nll[w$component == name], report$objective_terms[[name]], info = name)
  }
  expect_equal(sum(w$nll[1:2]), report$objective_terms[["index"]])
  expect_equal(sum(w$nll[3:4]), report$objective_terms[["length_composition"]])
  # Dirichlet-multinomial: n (1 + theta) / (n + theta), with the theta of the fleet.
  rows <- cfg$parameters$parameter == "length_comp_theta"
  cfg$parameters$init[rows] <- c(2, 5)[match(cfg$parameters$target[rows], c("a", "b"))]
  w <- as.data.frame(opal_data_weights(names_attach(cfg)))
  expect_equal(w$theta[3:4], c(2, 5))
  n <- w$input_n[3:4]
  expect_equal(w$effective_n[3:4], n * (1 + c(2, 5)) / (n + c(2, 5)))
})

test_that("the weights of the data are those of 0.2.0, whatever the likelihood weights", {
  base <- engine_config(preset = "legacy")
  changes <- list(
    index = list("index", lambda = 2), none = list("index", lambda = 0),
    prior = list("prior", lambda = 3),
    # Samples of other sizes, which the Dirichlet-multinomial rounds.
    size = list("length_composition", "a", lambda = 0.5, var_adjust = 0.313),
    unused = list("length_composition", "b", use = FALSE),
    distribution = list("length_composition", "a", distribution = "multinomial"))
  for (name in names(changes)) {
    cfg <- s301_quiet(do.call(weights, c(list(base), changes[[name]])))
    expect_equal(as.data.frame(opal_data_weights(names_attach(cfg))),
                 as.data.frame(opal_data_weights(names_attach(cfg, "0.2.0"), cfg)),
                 tolerance = 1e-8, info = name)
  }
})

test_that("a dispersion at its bound is flagged for its own fleet", {
  cfg <- engine_config()
  k <- cfg$parameters$parameter == "length_comp_theta"
  b <- k & cfg$parameters$target %in% "b"
  cfg$parameters$upper[b] <- cfg$parameters$init[b]
  for (engine in c("event_walk", "0.2.0")) {
    w <- as.data.frame(opal_data_weights(names_attach(cfg, engine), cfg))
    of <- w$component == "length_composition"
    expect_identical(w$theta_at_bound[of], c(FALSE, TRUE), info = engine)
  }
})

test_that("an estimate at a bound has one name in the check, the summary and the table", {
  cfg <- s301_config(value = 1.3, sd = 0.1)
  cfg <- s301_quiet(parameter_values(cfg, "catchability", init = 1, lower = 0.5, upper = 1.2))
  for (engine in c("event_walk", "0.2.0")) {
    fit <- s301_quiet(opal_fit(s301_object(cfg, engine = engine)))
    e <- names_estimates(fit)
    expect_identical(e$label[e$at_bound], "cpue:catchability", info = engine)
    bounds <- s301_quiet(opal_check(fit))$validation$fit$metrics$at_bounds
    expect_identical(bounds$label, "cpue:catchability", info = engine)
    expect_identical(bounds$parameter, "log_cpue_q", info = engine)
    expect_match(paste(utils::capture.output(print(summary(fit))), collapse = " "),
                 "cpue:catchability", fixed = TRUE)
    # A runtime has no configuration: the engine's names.
    expect_identical(get_bounds(opal_rtmb(fit), fit$parameters)$parameter, "log_cpue_q")
  }
})

test_that("sizes are medians, and lengths have the unit of the model", {
  cfg <- engine_config(preset = "legacy")
  # Samples of 76, 76, 76, 152 and 760 fish.
  k <- cfg$data$compositions$fleet == "a"
  year <- cfg$data$compositions$year[k]
  cfg$data$compositions$count[k] <- cfg$data$compositions$count[k] *
    c(1, 1, 1, 2, 10)[year - 2000]
  cfg <- s301_free(cfg, "growth_L1")
  fits <- lapply(c("event_walk", "0.2.0"), function(e) names_attach(cfg, e))
  for (fit in fits) {
    w <- as.data.frame(opal_data_weights(fit, cfg))
    expect_identical(w$input_n[w$target %in% "a"], 76)
    e <- names_estimates(fit)
    expect_identical(e$unit[e$parameter == "growth_L1"], "cm")
  }
  expect_identical(.opal_row_units(cbind(.opal_engine_elements(1L)[-3], parameter = "growth_L1"),
                                   s301_quiet(setting(cfg, "length_units", "mm"))), "mm")
})

test_that("weight samples are not length samples, on both engines", {
  data <- engine_data()
  heavy <- data$compositions[data$compositions$fleet == "b" & data$compositions$bin_lower < 60, ]
  heavy$type <- "weight"
  heavy[c("bin_lower", "bin_upper")] <- heavy[c("bin_lower", "bin_upper")] / 10 - 1
  tables <- lapply(unclass(data)[c("fleets", "catch", "indices")], as.data.frame)
  comps <- rbind(as.data.frame(data$compositions), as.data.frame(heavy))
  data <- s301_quiet(do.call(opal_data, c(tables, list(compositions = comps))))
  cfg <- engine_config(data = data, preset = "legacy")
  cfg$settings <- .opal_set_settings(cfg$settings, list(weight_bin_start = 0,
                                                        weight_bin_width = 1,
                                                        weight_bin_count = 9L))
  fits <- lapply(c("event_walk", "0.2.0"), function(e) names_attach(cfg, e))
  w <- lapply(fits, function(x) as.data.frame(opal_data_weights(x, cfg)))
  expect_identical(w[[1]]$component[2:4], c("length_composition", "length_composition",
                                            "weight_composition"))
  expect_identical(w[[1]]$target[2:4], c("a", "b", "b"))
  expect_equal(w[[1]], w[[2]], tolerance = 1e-8)
  terms <- lapply(fits, .opal_term_data)
  expect_identical(names_tables(terms[[1]], terms[[2]]), character())
  expect_identical(nrow(terms[[1]]$weight_composition), 25L)
})
