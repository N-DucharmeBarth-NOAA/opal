# Fit outputs by name and in table units (#348; CONFIG-SPEC 5.12a, "Fit outputs").

nm_quiet <- function(x) suppressMessages(suppressWarnings(x))

# io_yft from a configuration, fitted once (quarterly steps, 17 fleets).
io_yft_named <- function() {
  if (is.null(.opal_test_cache$io_yft_named)) {
    cfg <- io_yft_part1_direct_config()
    obj <- nm_quiet(opal_obj(opal_setup(cfg)))
    .opal_test_cache$io_yft_named <- list(cfg = cfg,
      fit = nm_quiet(opal_fit(obj, newton_steps = 0L)))
  }
  .opal_test_cache$io_yft_named
}

nm_legacy <- function() {
  nm_quiet(opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")))
}

columns <- c("label", "quantity", "parameter", "version", "target", "group", "index", "slot",
             "year", "step_in_year", "age", "unit", "estimate", "se", "se_method", "effect",
             "shared", "at_bound", "origin", "engine_name")

test_that("opal_estimates() has one row per estimate of every parameter, keyed like the table", {
  skip_on_cran()
  z <- io_yft_named()
  e <- opal_estimates(z$fit, sdreport = FALSE)
  expect_identical(names(e), columns)
  expect_identical(nrow(e), length(z$fit$fit$opt$par))
  expect_identical(anyDuplicated(e$label), 0L)
  expect_identical(anyDuplicated(e$engine_name), 0L)
  expect_true(all(e$effect == "fixed"))
  expect_true(all(is.na(e$se)) && all(is.na(e$se_method)))
  expect_setequal(unique(e$parameter), c("B0", "catchability", "length_comp_theta",
                                         "recruitment_deviation", "selectivity"))
  # Each row with keys names one row of cfg$parameters.
  p <- z$cfg$parameters
  key <- function(t) paste(t$quantity, t$parameter, t$version, t$target, t$index)
  expect_true(all(key(e) %in% key(p)))
  expect_identical(e$origin, p$origin[match(key(e), key(p))])
})

test_that("labels, units and table values of the estimates", {
  skip_on_cran()
  z <- io_yft_named()
  e <- opal_estimates(z$fit, sdreport = FALSE)
  par <- z$fit$fit$opt$par
  row <- function(label) e[e$label == label, ]
  expect_equal(row("B0")$estimate, exp(par[["log_B0"]]))
  expect_equal(row("llcpue:catchability")$estimate, exp(par[["log_cpue_q"]]))
  expect_identical(row("llcpue:catchability")$version, "llcpue")
  expect_identical(row("fishing_ll_1:length_comp_theta")$target, "fishing_ll_1")
  dev <- row("recruitment_deviation[1952, step 2]")
  expect_identical(c(dev$year, dev$step_in_year, dev$index), c(1952L, 2L, 2L))
  expect_equal(dev$estimate, unname(par[names(par) == "rdev_y"][2]))
  sel <- row("fishing_ll_1:l50")
  expect_identical(sel$unit, "cm")
  expect_identical(sel$slot, "l50")
})

test_that("standard errors are by the delta method, in table units", {
  skip_on_cran()
  z <- io_yft_named()
  report <- nm_quiet(RTMB::sdreport(opal_rtmb(z$fit)))
  raw <- summary(report, "fixed")[, "Std. Error"]
  e <- opal_estimates(z$fit, sdreport = report)
  b0 <- e[e$label == "B0", ]
  expect_equal(b0$se, unname(raw[["log_B0"]]) * b0$estimate)
  expect_identical(b0$se_method, "delta")
  dev <- e[e$parameter == "recruitment_deviation", ]
  expect_equal(dev$se, unname(raw[rownames(summary(report, "fixed")) == "rdev_y"]))
  expect_true(all(dev$se_method == "direct"))
})

test_that("a rate is annual, B0 has the biomass unit, and at_bound follows the check", {
  skip_on_cran()
  z <- io_yft_named()
  e <- opal_estimates(z$fit, sdreport = FALSE)
  expect_identical(e$unit[e$label == "B0"], "t")
  expect_identical(e$label[e$at_bound],
                   unname(.opal_sel_labels(z$fit)[z$fit$validation$fit$metrics$at_bounds$parameter]))
  expect_equal(.opal_parameter_from_engine(log(0.05), "initial_f", 0.25), 0.2)
  expect_identical(.opal_parameter_unit("initial_f", list()), "1/yr")
  # Without a check or an sdreport the flag is unknown; an sdreport's gradient gives it.
  bare <- z$fit
  bare$validation$fit <- NULL
  expect_true(all(is.na(opal_estimates(bare, sdreport = FALSE)$at_bound)))
  expect_identical(opal_estimates(bare)$at_bound, e$at_bound)
})

test_that("cfg names a fit that has no record", {
  skip_on_cran()
  z <- io_yft_named()
  bare <- z$fit
  bare$configuration$setup <- NULL
  e <- opal_estimates(bare, sdreport = FALSE)
  expect_identical(e$label, e$engine_name)
  expect_true(all(is.na(e$quantity)) && all(is.na(e$unit)) && all(is.na(e$origin)))
  expect_equal(e$estimate, unname(z$fit$fit$opt$par))
  with_cfg <- opal_estimates(bare, z$cfg, sdreport = FALSE)
  expect_identical(with_cfg, opal_estimates(z$fit, sdreport = FALSE))
})

test_that("a legacy fit keeps engine names, one row per estimate", {
  old <- nm_legacy()
  e <- opal_estimates(old, sdreport = FALSE)
  expect_identical(names(e), columns)
  expect_identical(nrow(e), length(old$fit$opt$par))
  expect_identical(e$label, e$engine_name)
  expect_true("log_B0" %in% e$label)
})

test_that("random effects are predictions with the random block's standard errors", {
  skip_on_cran()
  x <- nm_quiet(opal_fit(small_opal_object(random = TRUE), newton_steps = 0L))
  report <- nm_quiet(RTMB::sdreport(opal_rtmb(x)))
  e <- opal_estimates(x, sdreport = report)
  random <- e[e$effect == "random", ]
  expect_identical(nrow(random), length(summary(report, "random")[, 1]))
  expect_equal(random$se, unname(summary(report, "random")[, "Std. Error"]))
  expect_true(all(is.na(random$at_bound)))
  # A random element is named by its place in the parameter.
  expect_match(random$engine_name, "\\[[0-9]+\\]$")
  expect_identical(anyDuplicated(random$engine_name), 0L)
  expect_identical(sum(e$effect == "fixed"), length(x$fit$opt$par))
})

test_that("an estimate that several elements share is one row that says so", {
  skip_on_cran()
  z <- io_yft_named()
  cfg <- z$cfg
  p <- cfg$parameters
  cfg$parameters$share[p$parameter == "length_comp_theta" &
                         p$target %in% c("fishing_gi_1", "fishing_gi_4")] <- "gill"
  x <- nm_quiet(opal_fit(opal_obj(nm_quiet(opal_setup(cfg))), newton_steps = 0L))
  e <- opal_estimates(x, sdreport = FALSE)
  one <- e[e$label == "fishing_gi_1:length_comp_theta", ]
  expect_identical(one$shared, "fishing_gi_4:length_comp_theta")
  expect_false("fishing_gi_4:length_comp_theta" %in% e$label)
  expect_identical(nrow(e), length(x$fit$opt$par))
})

test_that("age selectivity slots are a50 and a95_minus_a50 in outputs, both names as input", {
  old <- nm_quiet(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds", package = "opal")))
  cfg <- nm_quiet(opal_from_legacy(old$data, list(first_year = 1, dt = 0.25), old$parameters,
                                   old$map))
  s <- nm_quiet(opal_setup(cfg))
  e <- opal_estimates(old, cfg, sdreport = FALSE)
  expect_true(any(e$slot %in% c("a50", "ascending_a50", "peak")))
  expect_false(any(grepl("l50", e$slot[e$quantity == "selectivity_age"])))
  shown <- paste(utils::capture.output(print(nm_quiet(summary(cfg)))), collapse = "\n")
  expect_no_match(shown, "A50|A95")

  version <- cfg$versions$version[cfg$versions$quantity == "selectivity_age" &
                                    cfg$versions$form == "logistic"][1]
  skip_if(is.na(version))
  pick <- function(slot) {
    nm_quiet(parameter_values(cfg, "selectivity", version = version,
                              quantity = "selectivity_age", slot = slot, init = 2))
  }
  expect_identical(pick("a50")$parameters, pick("l50")$parameters)
  expect_identical(pick("a95_minus_a50")$parameters, pick("l95_minus_l50")$parameters)
})

test_that("the age names are not slots of length selectivity", {
  skip_on_cran()
  z <- io_yft_named()
  expect_error(parameter_values(z$cfg, "selectivity", version = "fishing_ll_1", slot = "a50",
                                init = 100), "'a50' is not a slot")
})

test_that("bounds, summary() and opal_compare() name parameters", {
  skip_on_cran()
  z <- io_yft_named()
  labels <- .opal_sel_labels(z$fit)
  expect_identical(labels[["log_B0"]], "B0")
  expect_identical(labels[["log_cpue_q"]], "llcpue:catchability")
  table <- data.frame(parameter = c("log_cpue_q", "par_sel[1]"), bound = "upper",
                      bound_value = 1)
  named <- .opal_label_at_bounds(z$fit, table)
  expect_identical(named$label, c("llcpue:catchability", "fishing_gi_1:l50"))
  message <- conditionMessage(.opal_at_bounds_warning(named))
  expect_match(message, "llcpue:catchability (log_cpue_q) at its upper bound", fixed = TRUE)
  expect_match(.opal_sel_label_bounds(z$fit, "log_B0"), "^B0 [0-9.e+]+ t \\(log_B0\\)$")
  # A legacy object labels with the engine names.
  old <- nm_legacy()
  expect_identical(.opal_label_at_bounds(old, table)$label, table$parameter)
  expect_no_match(conditionMessage(.opal_at_bounds_warning(.opal_label_at_bounds(old, table))),
                  "log_cpue_q (", fixed = TRUE)
  expect_identical(.opal_sel_label_bounds(old, "log_B0"), "log_B0")
})

test_that("opal_check() lists a parameter at its bound by name", {
  skip_on_cran()
  z <- io_yft_named()
  # The fitted q is about 4e4: a bound of 3e4 holds it.
  cfg <- parameter_values(z$cfg, "catchability", version = "llcpue", init = 2e4, upper = 3e4)
  expect_warning(
    x <- suppressMessages(opal_fit(opal_obj(nm_quiet(opal_setup(cfg))), newton_steps = 0L)),
    "llcpue:catchability (log_cpue_q) at its upper bound", fixed = TRUE,
    class = "opal_converged_at_bounds")
  bounds <- x$validation$fit$metrics$at_bounds
  i <- match("log_cpue_q", bounds$parameter)
  expect_identical(bounds$label[i], "llcpue:catchability")
  s <- summary(x)
  expect_match(s$at_bounds_labelled[i], "^llcpue:catchability 30000 \\(log_cpue_q\\)$")
  expect_true(opal_estimates(x, sdreport = FALSE)$at_bound[
    opal_estimates(x, sdreport = FALSE)$label == "llcpue:catchability"])
})

test_that("OSA tables and plots use fleet and index names and calendar time", {
  skip_on_cran()
  z <- io_yft_named()
  x <- nm_quiet(opal_osa(z$fit))
  r <- opal_derived(x, "osa")$residuals
  expect_true(all(c("CPUE llcpue", "LF fishing_ll_1") %in% r$dataset))
  expect_true(all(r$year >= 1952 & r$year <= 2015))
  expect_match(r$season[1], "^Season ")
  expect_equal(r$year, as.integer(floor(r$time)))
  p <- plot_osa_residuals(x)
  expect_identical(p$labels$x, "Year")
})

test_that("plot_composition() names fleets and selects by name", {
  skip_on_cran()
  z <- io_yft_named()
  p <- nm_quiet(plot_composition(z$fit, fishery = "fishing_hd_1"))
  expect_identical(as.character(unique(p$data$fleet)), "fishing_hd_1")
  expect_true(all(p$data$year > 1900))
  expect_identical(nm_quiet(plot_composition(z$fit, fishery = 3))$data, p$data)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_error(plot_composition(z$fit, fishery = "nobody"), class = "opal_composition_argument")
  expect_error(plot_composition(nm_legacy(), fishery = "F1"),
               class = "opal_composition_argument")
})

test_that("opal_catchability() names the index and the fishery", {
  skip_on_cran()
  z <- io_yft_named()
  out <- opal_catchability(z$fit)
  expect_identical(out$index_name, "llcpue")
  expect_identical(out$fishery_name, "llcpue")
  expect_false("index_name" %in% names(nm_quiet(opal_catchability(nm_legacy()))))
})

test_that("sdreport = FALSE and summary() do not evaluate the model", {
  skip_on_cran()
  z <- io_yft_named()
  testthat::local_mocked_bindings(opal_rtmb = function(...) stop("evaluated"))
  expect_no_error(opal_estimates(z$fit, sdreport = FALSE))
  expect_no_error(summary(z$fit))
})

test_that("an OSA table stored before the calendar columns still plots", {
  skip_on_cran()
  z <- io_yft_named()
  x <- nm_quiet(opal_osa(z$fit))
  r <- opal_derived(x, "osa")$residuals
  testthat::local_mocked_bindings(opal_derived = function(...) {
    list(residuals = r[setdiff(names(r), c("season", "time"))])
  })
  expect_identical(plot_osa_residuals(x)$labels$x, "Model year")
})

test_that("labels that collide are told apart by quantity, else numbered", {
  elements <- data.frame(block = c("a", "a", "b", "c"), position = c(2L, 1L, 1L, 1L),
                         label = c("x", "x", "y", "y"), quantity = c("q", "q", "r", "s"))
  expect_identical(.opal_unique_labels(elements)$label, c("x (2)", "x (1)", "y (r)", "y (s)"))
})

test_that("a diagnostic year is the calendar year the step starts in", {
  cal <- as.data.frame(.opal_calendar(2001L, 2002L, 1, 10L)[c("year", "step_in_year", "t_start")])
  expect_identical(.opal_step_time(list(calendar = cal, per_year = 1L), 1:2)$year,
                   c(2000L, 2001L))
})

test_that("a cfg with other index names is not the fit's configuration", {
  skip_on_cran()
  z <- io_yft_named()
  other <- z$fit
  other$configuration$setup$index_names <- "another"
  expect_error(opal_estimates(other, z$cfg, sdreport = FALSE), class = "opal_estimates_config")
})

test_that("B0 has a mass unit only while spawning output is mature biomass", {
  skip_on_cran()
  z <- io_yft_named()
  bare <- z$fit
  bare$configuration$setup <- NULL
  unit <- function(cfg) {
    e <- opal_estimates(bare, cfg, sdreport = FALSE)
    e$unit[e$label == "B0"]
  }
  expect_identical(unit(z$cfg), "t")
  user <- z$cfg
  user$parameters$origin[user$parameters$parameter == "fecundity"] <- "user"
  expect_identical(unit(user), NA_character_)
  potential <- z$cfg
  row <- which(potential$parameters$parameter == "fecundity")[1]
  potential$parameters$parameter[row] <- "spawning_potential"
  names_record <- .opal_names_record(potential, .opal_adapter_context(z$cfg), list())
  expect_null(names_record$b0_unit)
})
