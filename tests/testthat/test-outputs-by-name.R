# Fit outputs by name and in table units (#348; CONFIG-SPEC 5.12a, "Fit outputs").

nm_quiet <- function(x) suppressMessages(suppressWarnings(x))

# io_yft from a configuration (quarterly steps, 17 fleets) with the article's
# cached optimum written onto it: the model is not built or evaluated, so this is
# for outputs that need no model (building it takes most of a minute).
# opal_attach_fit() is not used to write the optimum: it evaluates the model.
io_yft_named <- function() {
  if (is.null(.opal_test_cache$io_yft_named)) {
    cfg <- io_yft_part1_direct_config()
    fit <- nm_quiet(opal_obj(opal_setup(cfg)))
    opt <- io_yft_article_cache()$part1$dirichlet_multinomial$opt
    fit$fit <- list(opt = opt, parameters = fit$parameters, last_par_best = unname(opt$par))
    fit$identity <- .opal_obj_identity(fit)
    .opal_test_cache$io_yft_named <- list(cfg = cfg, fit = fit)
  }
  .opal_test_cache$io_yft_named
}

# The small model (quarterly steps and seasons, three fleets, two indices),
# fitted once: for outputs that evaluate the model and for refits.
small_named <- function() {
  if (is.null(.opal_test_cache$small_named)) {
    d <- spec348_data()
    d <- opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices,
                   compositions = d$compositions,
                   seasons = data.frame(season = rep(1:4, each = 3L), month = 1:12))
    cfg <- spec348_config(d)
    .opal_test_cache$small_named <- list(cfg = cfg,
      fit = nm_quiet(opal_fit(spec348_obj(cfg), newton_steps = 0L)))
  }
  .opal_test_cache$small_named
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
  expect_identical(names(e)[1:20], columns)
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
  z <- small_named()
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

test_that("a rate is annual and B0 has the biomass unit", {
  skip_on_cran()
  e <- opal_estimates(io_yft_named()$fit, sdreport = FALSE)
  expect_identical(e$unit[e$label == "B0"], "t")
  expect_equal(.opal_parameter_from_engine(log(0.05), "initial_f", 0.25), 0.2)
  expect_identical(.opal_parameter_unit("initial_f", list()), "1/yr")
})

# The small model with the first index's q held by an upper bound.
held_q <- function() {
  if (is.null(.opal_test_cache$held_q)) {
    cfg <- nm_quiet(parameter_values(small_named()$cfg, "catchability", version = "CPUE north",
                                     init = 0.8, upper = 0.9))
    obj <- nm_quiet(opal_obj(opal_setup(cfg)))
    seen <- list()
    x <- withCallingHandlers(suppressMessages(opal_fit(obj, newton_steps = 0L)),
                             warning = function(w) {
                               seen[[length(seen) + 1L]] <<- w
                               invokeRestart("muffleWarning")
                             })
    .opal_test_cache$held_q <- list(fit = x, warnings = seen)
  }
  .opal_test_cache$held_q
}

test_that("at_bound follows the check, else the sdreport's gradient", {
  skip_on_cran()
  x <- held_q()$fit
  e <- opal_estimates(x, sdreport = FALSE)
  expect_identical(e$label[e$at_bound],
                   unname(.opal_sel_labels(x)[x$validation$fit$metrics$at_bounds$parameter]))
  expect_true("CPUE north:catchability" %in% e$label[e$at_bound])
  # Without a check or an sdreport the flag is unknown; an sdreport's gradient gives it.
  bare <- x
  bare$validation$fit <- NULL
  # The gradient that opal_fit() stored says it without a check (#398); without that nothing does.
  expect_identical(opal_estimates(bare, sdreport = FALSE)$at_bound, e$at_bound)
  bare$fit$diagnostics <- list()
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
  expect_identical(names(e)[1:20], columns)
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
  z <- small_named()
  cfg <- z$cfg
  p <- cfg$parameters
  cfg$parameters$share[p$parameter == "length_comp_theta" &
                         p$target %in% c("Long line A", "1")] <- "gill"
  x <- nm_quiet(opal_fit(opal_obj(nm_quiet(opal_setup(cfg))), newton_steps = 0L))
  e <- opal_estimates(x, sdreport = FALSE)
  one <- e[e$label == "Long line A:length_comp_theta", ]
  expect_identical(one$shared, "1:length_comp_theta")
  expect_false("1:length_comp_theta" %in% e$label)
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
  held <- held_q()
  x <- held$fit
  at_bounds <- Filter(function(w) inherits(w, "opal_converged_at_bounds"), held$warnings)
  expect_length(at_bounds, 1L)
  expect_match(conditionMessage(at_bounds[[1L]]),
               "CPUE north:catchability (log_cpue_q[1]) at its upper bound", fixed = TRUE)
  bounds <- x$validation$fit$metrics$at_bounds
  i <- match("log_cpue_q[1]", bounds$parameter)
  expect_identical(bounds$label[i], "CPUE north:catchability")
  s <- summary(x)
  expect_match(s$at_bounds_labelled[i],
               "^CPUE north:catchability 0.9 \\(log_cpue_q\\[1\\]\\)$")
  expect_true(opal_estimates(x, sdreport = FALSE)$at_bound[
    opal_estimates(x, sdreport = FALSE)$label == "CPUE north:catchability"])
})

test_that("OSA tables and plots use fleet and index names and calendar time", {
  skip_on_cran()
  z <- small_named()
  x <- nm_quiet(opal_osa(z$fit))
  r <- opal_derived(x, "osa")$residuals
  expect_true(all(c("CPUE CPUE north", "LF Long line A") %in% r$dataset))
  expect_true(all(r$year >= 2001 & r$year <= 2004))
  expect_match(r$season[1], "^Season ")
  expect_equal(r$year, as.integer(floor(r$time)))
  p <- plot_osa_residuals(x)
  expect_identical(p$labels$x, "Year")
})

test_that("plot_composition() names fleets and selects by name", {
  skip_on_cran()
  z <- small_named()
  p <- nm_quiet(plot_composition(z$fit, fishery = "PS 'big' \"x\"", by = "sample"))
  expect_identical(as.character(unique(p$data$fleet)), "PS 'big' \"x\"")
  expect_true(all(p$data$year > 1900))
  expect_identical(nm_quiet(plot_composition(z$fit, fishery = 2, by = "sample"))$data, p$data)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_error(plot_composition(z$fit, fishery = "nobody"), class = "opal_composition_argument")
  expect_error(plot_composition(nm_legacy(), fishery = "F1"),
               class = "opal_composition_argument")
})

test_that("opal_catchability() names the index and the fishery", {
  skip_on_cran()
  z <- small_named()
  out <- opal_catchability(z$fit)
  expect_identical(out$index_name, c("CPUE north", "2"))
  expect_identical(out$fishery_name, c("Long line A", "1"))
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
  z <- small_named()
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

test_that("a diagnostic year is the calendar year the step ends in", {
  columns <- c("year", "step_in_year", "t_start", "dt")
  year <- function(dt, month, step) {
    cal <- as.data.frame(.opal_calendar(2001L, 2002L, dt, month)[columns])
    per_year <- as.integer(round(1 / dt))
    .opal_step_time(list(calendar = cal, per_year = per_year,
                         slots = as.character(seq_len(per_year))), step)$year
  }
  # October to September: the annual step crosses a year end.
  expect_identical(year(1, 10L, 1:2), c(2001L, 2002L))
  # Quarterly steps within one calendar year do not change.
  expect_identical(year(0.25, 10L, 1:4), c(2000L, 2001L, 2001L, 2001L))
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
  # The values of the default, given by the user.
  weight <- .opal_fill_default_fecundity(user)$parameters
  user$parameters$init <- weight$init
  user$parameters$origin[user$parameters$parameter == "fecundity"] <- "user"
  expect_identical(unit(user), NA_character_)
  potential <- z$cfg
  row <- which(potential$parameters$parameter == "fecundity")[1]
  potential$parameters$parameter[row] <- "spawning_potential"
  names_record <- .opal_names_record(potential, .opal_adapter_context(z$cfg), list())
  expect_null(names_record$b0_unit)
})

# Review of the branch before the PR ------------------------------------------------------------

test_that("a cfg with other steps, indices or ages is not the fit's (no record)", {
  skip_on_cran()
  z <- io_yft_named()
  bare <- z$fit
  bare$configuration$setup <- NULL
  ctx <- .opal_adapter_context(z$cfg)
  check <- function(data) {
    other <- bare
    other$data[names(data)] <- data
    expect_error(.opal_estimates_check(z$cfg, ctx, other), class = "opal_estimates_config")
  }
  expect_no_error(.opal_estimates_check(z$cfg, ctx, bare))
  check(list(n_year = bare$data$n_year + 4L))
  check(list(n_index = 2L))
  check(list(n_age = bare$data$n_age + 1L))
})

# opakapaka (two indices) with one q, creep, tau and omega for both.
recycled_q_fit <- function() {
  if (is.null(.opal_test_cache$recycled_q)) {
    q <- opaka_quickstart_inputs()
    d <- q$data; p <- q$parameters; m <- q$map
    d$priors <- NULL
    p$log_cpue_q <- 0
    m$log_cpue_q <- NULL
    for (n in c("cpue_creep", "log_cpue_tau", "log_cpue_omega")) {
      p[[n]] <- p[[n]][1]
      m[[n]] <- factor(NA)
    }
    cfg <- nm_quiet(opal_from_legacy(d, list(first_year = 1949, dt = 1), p, m))
    obj <- nm_quiet(opal_obj(opal_setup(cfg)))
    opt <- list(par = opal_rtmb(obj)$par, objective = 0, convergence = 0L)
    opt$objective <- as.numeric(opal_rtmb(obj)$fn(opt$par))
    .opal_test_cache$recycled_q <- nm_quiet(opal_attach_fit(obj, opt, check = FALSE))
  }
  .opal_test_cache$recycled_q
}

test_that("one q for several indices is one named row in table units", {
  skip_on_cran()
  fit <- recycled_q_fit()
  e <- opal_estimates(fit, sdreport = FALSE)
  row <- e[e$engine_name == "log_cpue_q", ]
  indices <- fit$configuration$setup$index_names
  expect_identical(row$parameter, "catchability")
  expect_identical(row$target, NA_character_)
  expect_identical(row$label, paste0(fit$configuration$setup$index_versions[1], ":catchability"))
  expect_identical(row$shared, paste0(fit$configuration$setup$index_versions[2], ":catchability"))
  expect_equal(row$estimate, exp(fit$fit$opt$par[["log_cpue_q"]]))
  expect_identical(.opal_sel_labels(fit)[["log_cpue_q"]], row$label)
})

test_that("growth_rmax is a length per year", {
  expect_identical(.opal_parameter_unit("growth_rmax", list(length_units = "cm")), "cm/yr")
  expect_identical(.opal_parameter_unit("growth_rmax", list()), NA_character_)
})

test_that("a record without catchability versions does not invent one", {
  skip_on_cran()
  z <- io_yft_named()
  old <- z$fit
  old$configuration$setup$index_versions <- NULL
  e <- opal_estimates(old, sdreport = FALSE)
  row <- e[e$parameter == "catchability", ]
  expect_identical(row$label, "llcpue:catchability")
  expect_identical(row$version, NA_character_)
})

test_that("B0 loses its unit when the fecundity values are edited in the table", {
  skip_on_cran()
  z <- io_yft_named()
  expect_true(.opal_spawning_is_biomass(z$cfg))
  # The default has no values in the table (#435): with them it is still the weight.
  edited <- .opal_fill_default_fecundity(z$cfg)
  expect_true(.opal_spawning_is_biomass(edited))
  w <- edited$parameters$parameter == "fecundity"
  edited$parameters$init[w] <- edited$parameters$init[w] * 1e6
  expect_false(.opal_spawning_is_biomass(edited))
  expect_null(.opal_names_record(edited, .opal_adapter_context(edited), list())$b0_unit)
})

test_that("an sdreport made at other values is an error", {
  skip_on_cran()
  z <- small_named()
  report <- nm_quiet(RTMB::sdreport(opal_rtmb(z$fit)))
  report$par.fixed[1] <- report$par.fixed[1] + 0.1
  expect_error(opal_estimates(z$fit, sdreport = report), class = "opal_estimates_argument")
})

test_that("a mirror split by opal_update(map =) keeps engine rows with and without cfg", {
  skip_on_cran()
  q <- opaka_quickstart_inputs()
  cfg <- nm_quiet(opal_from_legacy(q$data, list(first_year = 1949, dt = 1), q$parameters, q$map))
  cfg <- nm_quiet(vary(cfg, "selectivity_length", "fleet_2", by = by_mirror("fleet_1")))
  obj <- nm_quiet(opal_build(opal_obj(nm_quiet(opal_setup(cfg)))))
  map <- matrix(as.integer(obj$map$par_sel), 3)
  map[2, !is.na(map[2, ])] <- max(map, na.rm = TRUE) + seq_len(sum(!is.na(map[2, ])))
  obj <- nm_quiet(opal_build(opal_update(obj, map = utils::modifyList(
    obj$map, list(par_sel = factor(as.vector(map)))), bounds = NULL)))
  opt <- list(par = opal_rtmb(obj)$par, convergence = 0L)
  opt$objective <- as.numeric(opal_rtmb(obj)$fn(opt$par))
  fit <- nm_quiet(opal_attach_fit(obj, opt, check = FALSE))
  for (e in list(opal_estimates(fit, sdreport = FALSE),
                 opal_estimates(fit, cfg, sdreport = FALSE))) {
    sel <- e[grepl("^par_sel", e$engine_name), ]
    expect_identical(sel$label, sel$engine_name)
  }
})

test_that("a name that is one fleet's id and another's label is an error naming both", {
  named <- list(fleets = c("a", "b"), fleet_labels = c("b", "c"))
  expect_error(.opal_composition_fishery("b", named, 2L), "fleet 2 .*fleet 1",
               class = "opal_composition_argument")
  expect_identical(.opal_composition_fishery(c("a", "c"), named, 2L), c(1L, 2L))
})

test_that("OSA panels are in index, then fleet order", {
  skip_on_cran()
  z <- small_named()
  p <- plot_osa_residuals(nm_quiet(opal_osa(z$fit)))
  fleets <- z$fit$configuration$setup$fleet_labels
  expected <- c(paste("CPUE", z$fit$configuration$setup$index_names), paste("LF", fleets), paste("WF", fleets))
  expect_identical(levels(p$data$dataset), expected)
})

test_that("each element keeps its own row's origin", {
  z <- io_yft_named()
  cfg <- nm_quiet(parameter_values(z$cfg, "length_comp_theta", target = "fishing_gi_4",
                                   init = 1))
  obj <- nm_quiet(opal_obj(opal_setup(cfg)))
  origin <- .opal_record_origin(obj$configuration$setup, "log_lf_tau", obj$data$n_fishery)
  p <- cfg$parameters[cfg$parameters$parameter == "length_comp_theta", ]
  fleets <- as.character(cfg$data$fleets$fleet)
  expect_identical(origin, p$origin[match(fleets, p$target)])
  expect_gt(length(unique(origin)), 1L)
})

test_that("standard errors are at the fit's estimates after a better point was evaluated", {
  skip_on_cran()
  for (random in c(FALSE, TRUE)) {
    # Stopped close enough to the optimum to have standard errors (#388), and
    # still short of it, so that a better point can be evaluated.
    x <- nm_quiet(opal_fit(small_opal_object(random = random), newton_steps = 0L,
                           control = list(iter.max = 4, eval.max = 8)))
    expected <- nm_quiet(opal_estimates(x, sdreport = RTMB::sdreport(
      opal_rtmb(x, fresh = TRUE), par.fixed = x$fit$opt$par,
      hessian.fixed = .opal_fit_hessian(opal_rtmb(x, fresh = TRUE), x$fit$opt$par))))
    obj <- opal_rtmb(x)
    nm_quiet(stats::nlminb(x$fit$opt$par, obj$fn, obj$gr, control = list(iter.max = 20)))
    best <- obj$env$last.par.best
    value <- obj$env$value.best
    fixed <- if (random) best[-obj$env$random] else best
    expect_false(isTRUE(all.equal(unname(fixed), unname(x$fit$opt$par), tolerance = 1e-6)),
                 info = paste("random", random))
    e <- nm_quiet(opal_estimates(x))
    # Without this, NA would be compared with NA.
    expect_true(all(is.finite(e$se)), info = paste("random", random))
    expect_equal(e$se, expected$se, tolerance = 1e-6, info = paste("random", random))
    expect_identical(obj$env$last.par.best, best)
    expect_identical(obj$env$value.best, value)
  }
})

# Review of #348 (Gemini) ------------------------------------------------------------------------

# The small model with growth_k_multiplier at two ages, attached at a point.
k_mult_fit <- function() {
  if (is.null(.opal_test_cache$k_mult)) {
    cfg <- spec348_config()
    cfg$parameters <- rbind(cfg$parameters, .opal_parameter_rows(
      "growth", "growth_k_multiplier", c(1.1, 0.9), 0.25, version = "base",
      index = c(5L, 10L), estimate = TRUE, origin = "user"))
    fit <- spec348_attach(spec348_obj(cfg), c("log_k_mult[1]" = 0.05, "log_k_mult[2]" = -0.05))
    .opal_test_cache$k_mult <- list(cfg = cfg, fit = fit)
  }
  .opal_test_cache$k_mult
}

test_that("growth_k_multiplier is named by the engine's ages", {
  skip_on_cran()
  z <- k_mult_fit()
  ages <- function(e) e$age[e$parameter %in% "growth_k_multiplier"]
  expect_identical(ages(opal_estimates(z$fit, sdreport = FALSE)), c(1.25, 2.5))
  other <- z$cfg
  other$parameters$index[other$parameters$parameter == "growth_k_multiplier"] <- c(3L, 8L)
  bare <- z$fit
  bare$configuration$setup <- NULL
  for (cfg in list(other, spec348_config())) {
    expect_error(opal_estimates(bare, cfg, sdreport = FALSE), class = "opal_estimates_config")
    expect_error(opal_estimates(z$fit, cfg, sdreport = FALSE), class = "opal_estimates_config")
  }
  expect_identical(ages(opal_estimates(bare, z$cfg, sdreport = FALSE)), c(1.25, 2.5))
  # Another number of ages than multipliers: the engine's rows (a fit like that
  # does not pass validation, so the naming is asked directly).
  ctx <- .opal_names_context(z$fit)
  ctx$k_mult_ages <- 5L
  expect_identical(.opal_element_names("log_k_mult", 2L, ctx), .opal_engine_elements(2L))
})

test_that("a cfg with another catchability split, ages or settings is not the fit's", {
  skip_on_cran()
  blocks <- function(year) {
    nm_quiet(vary(spec348_config(), "catchability", "CPUE north", by = by_blocks(year)))
  }
  fit <- spec348_attach(spec348_obj(blocks(2003)))
  bare <- fit
  bare$configuration$setup <- NULL
  other <- function(x, cfg) {
    expect_error(opal_estimates(x, cfg, sdreport = FALSE), class = "opal_estimates_config")
  }
  other(fit, blocks(2002))
  other(bare, blocks(2002))
  expect_no_error(opal_estimates(bare, blocks(2003), sdreport = FALSE))
  # A fit with observations removed still takes its configuration.
  fewer <- bare
  fewer$data$cpue_data <- fewer$data$cpue_data[-(1:3), ]
  check <- function(x, cfg) .opal_estimates_check(cfg, .opal_adapter_context(cfg), x)
  expect_no_error(check(fewer, blocks(2003)))
  # The record's catchability versions, where the steps do not differ.
  renamed <- fit
  renamed$configuration$setup$index_versions[1L] <- "another"
  other(renamed, blocks(2003))

  cfg <- spec348_config()
  x <- spec348_attach(spec348_obj(cfg))
  plain <- x
  plain$configuration$setup <- NULL
  setting <- function(name, value) {
    out <- cfg
    out$settings$value[[which(out$settings$setting == name)]] <- value
    out
  }
  # Ages, with length selectivity only.
  other(plain, setting("min_age", 0.5))
  no_biology <- nm_quiet(opal_config(spec348_data(), dt = 0.25, catch_method = "harvest_rate"))
  other(x, no_biology)
  other(plain, no_biology)
  # What the record holds of the calendar and the units.
  other(x, setting("first_year", 1991))
  other(x, setting("year_start_month", 7))
  other(x, setting("mass_units", "g"))
  other(x, setting("count_units", "individuals"))
  other(x, setting("length_units", "mm"))
  # The number of indices: the engine's data can count fewer than the series
  # number, and a fit without index data has none.
  under <- plain
  under$data$n_index <- 1L
  expect_no_error(check(under, cfg))
  none <- plain
  none$data$n_index <- NULL
  none$data$cpue_data <- none$data$cpue_data[0, ]
  expect_error(check(none, cfg), "indices", class = "opal_estimates_config")
})

test_that("plot_composition() takes years stored as double", {
  skip_on_cran()
  q <- opaka_quickstart_inputs()
  q$data$lf_year <- as.numeric(q$data$lf_year)
  q$data$lf_year_fi <- lapply(q$data$lf_year_fi, as.numeric)
  cfg <- nm_quiet(opal_from_legacy(q$data, list(first_year = 1949, dt = 1), q$parameters, q$map))
  fit <- spec348_attach(spec348_obj(cfg))
  expect_s3_class(nm_quiet(plot_composition(fit, "lf")), "ggplot")
})

test_that("a fleet label that two fleets have gets the id added", {
  skip_on_cran()
  d <- spec348_data(fleets = c("ll_n", "ll_s", "ps"), indices = c("idx1", "idx2"))
  d$fleets$label <- c("Longline", "Longline", "Purse seine")
  d <- opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices,
                 compositions = d$compositions)
  fit <- spec348_attach(spec348_obj(spec348_config(d)))
  expect_identical(fit$configuration$setup$fleet_labels,
                   c("Longline (ll_n)", "Longline (ll_s)", "Purse seine"))
  p <- nm_quiet(plot_composition(fit, fishery = "Purse seine"))
  expect_identical(as.character(unique(p$data$fleet)), "Purse seine")
  expect_error(plot_composition(fit, fishery = "Longline"),
               "ll_n ('Longline (ll_n)'), ll_s ('Longline (ll_s)'), ps ('Purse seine')",
               fixed = TRUE, class = "opal_composition_argument")
  # Still not unique: the ids.
  expect_identical(.opal_plot_fleet_labels(
    data.frame(fleet = c("a", "b", "c"), label = c("x", "x", "x (a)")), c("a", "b", "c")),
    c("a", "b", "c"))
})

test_that("fishery numbers that no fleet has are a composition_argument", {
  skip_on_cran()
  fit <- spec348_attach(spec348_obj(spec348_config()))
  bad <- list(c(1, NA), c(1, 99), NA_real_, NaN, Inf, 0, -1, 1.5, 99, numeric(), character())
  for (fishery in bad) {
    expect_error(plot_composition(fit, fishery = fishery),
                 class = "opal_composition_argument", info = deparse(fishery))
  }
  legacy <- nm_legacy()
  expect_error(plot_composition(legacy, fishery = 99), class = "opal_composition_argument")
  # A fleet of the model without included samples keeps the plain message.
  rows <- .opal_composition_rows
  testthat::local_mocked_bindings(.opal_composition_rows = function(...) {
    lapply(rows(...), function(z) replace(z, "include", list(z$include && z$fishery != 2L)))
  })
  expect_error(nm_quiet(plot_composition(fit, fishery = 2)),
               "No included compositions match this selection.", fixed = TRUE)
})

test_that("panels name the sample's row only where a fleet has two at one time", {
  skip_on_cran()
  fit <- small_named()$fit
  expect_identical(names(nm_quiet(plot_composition(fit, by = "sample"))$facet$params$facets), c("fleet", "when"))
  twice <- fit
  rows <- .opal_composition_rows
  testthat::local_mocked_bindings(.opal_composition_rows = function(...) {
    out <- rows(...)
    extra <- out[[1L]]
    extra$row <- length(out) + 1L
    c(out, list(extra))
  })
  expect_identical(names(nm_quiet(plot_composition(twice, by = "sample"))$facet$params$facets),
                   c("fleet", "when", "row"))
})

test_that("an at_bounds name that no row has is left as it is", {
  skip_on_cran()
  x <- spec348_attach(spec348_obj(spec348_config()))
  x$fit$parameters <- x$parameters <- list(log_B0 = 5)
  expect_identical(.opal_sel_label_bounds(x, "par_sel[1]"), "par_sel[1]")
})

test_that("a standard error that cannot be computed is NA, not NaN", {
  skip_on_cran()
  fit <- spec348_attach(spec348_obj(spec348_config()))
  report <- spec348_sdreport(fit)
  diag(report$cov.fixed)[1:2] <- c(-0.5, NA_real_)
  e <- opal_estimates(fit, sdreport = report)
  expect_identical(sum(is.na(e$se) & !is.nan(e$se)), 2L)
  expect_identical(is.na(e$se_method), is.na(e$se))
})

test_that("B0's unit reads the versions in use", {
  cfg <- spec348_config()
  unused <- cfg$parameters[cfg$parameters$parameter %in% c("fecundity", "length_weight_a"), ]
  unused$version <- "unused"
  unused$origin <- "user"
  cfg$parameters <- rbind(cfg$parameters, unused)
  expect_true(.opal_spawning_is_biomass(cfg))
})

test_that("an sdreport is checked against the random effects' modes", {
  skip_on_cran()
  x <- nm_quiet(opal_fit(small_opal_object(random = TRUE), newton_steps = 0L))
  report <- spec348_sdreport(x)
  other <- function(report) {
    expect_error(opal_estimates(x, sdreport = report), class = "opal_estimates_argument")
  }
  expect_no_error(opal_estimates(x, sdreport = report))
  moved <- report
  moved$par.random <- moved$par.random + 1
  other(moved)
  short <- report
  short$par.random <- short$par.random[-1L]
  short$diag.cov.random <- short$diag.cov.random[-1L]
  other(short)
  # With no fixed effects, too many in the sdreport is also another fit.
  expect_false(.opal_sdreport_matches(list(par.fixed = c(a = 1)), list(), numeric()))
  expect_true(.opal_sdreport_matches(list(par.fixed = numeric()), list(), numeric()))
  # The sdreport computed here leaves the cached objective's points as they were.
  env <- opal_rtmb(x)$env
  slots <- intersect(c("last.par", "last.par1", "last.par2", "last.par.ok", "last.par.best",
                       "value.best"), ls(env))
  nm_quiet(opal_rtmb(x)$fn(x$fit$opt$par + 0.5))
  before <- mget(slots, envir = env)
  nm_quiet(opal_estimates(x))
  expect_identical(mget(slots, envir = env), before)
  # It starts from the fit's modes (last_par_best), not from the best point of a
  # later evaluation, from which the random effects cannot be solved.
  good <- nm_quiet(.opal_estimates_sdreport(x))
  env$last.par.best[env$random] <- 1e3
  after <- nm_quiet(.opal_estimates_sdreport(x))
  expect_identical(unname(env$last.par.best[env$random]), rep(1e3, length(env$random)))
  expect_equal(after$par.random, good$par.random)
  expect_equal(after$sd, good$sd)
  list2env(before, envir = env)
})

test_that("the bounds warning gives a named bound in table units, then the engine's", {
  skip_on_cran()
  held <- held_q()
  message <- conditionMessage(Filter(function(w) inherits(w, "opal_converged_at_bounds"),
                                     held$warnings)[[1L]])
  expect_match(message, "at its upper bound (0.9, engine value -0.105", fixed = TRUE)
  # The posterior's warning gives it the same way.
  if (requireNamespace("posterior", quietly = TRUE)) {
    expect_warning(suppressMessages(opal_mcmc(held$fit, sampler = mock_opal_sampler,
                                              check = FALSE)),
                   "at its upper bound (0.9, engine value -0.105", fixed = TRUE,
                   class = "opal_posterior_at_bounds")
  }
  # The columns of metrics$at_bounds stay on the engine scale.
  bounds <- held$fit$validation$fit$metrics$at_bounds
  expect_equal(bounds$bound_value[bounds$parameter == "log_cpue_q[1]"], log(0.9))
  # A rate and a biomass carry their units; an unnamed parameter keeps the engine value.
  table <- data.frame(parameter = c("log_B0", "other"), bound = "upper", bound_value = c(9, 1))
  expect_identical(.opal_table_bounds(held$fit, table),
                   c(paste(format(exp(9), digits = 6), "t"), NA_character_))
})

test_that("a form with fewer slots than par_sel has columns keeps every name", {
  skip_on_cran()
  held <- held_q()
  x <- held$fit
  six <- nm_quiet(opal_estimates(x))
  # The logistic form registered with only the two slots it uses.
  forms <- .opal_forms
  slots <- forms$selectivity_length$forms$logistic$slots
  forms$selectivity_length$forms$logistic$slots <- slots[1:2, ]
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal")
  two <- nm_quiet(opal_estimates(x))
  expect_identical(two, six)
  expect_true(all(c("l50", "l95_minus_l50") %in% two$slot))
  expect_true(all(c("B0", "CPUE north:catchability") %in% two$label))
  expect_identical(.opal_sel_labels(x)[["log_cpue_q[1]"]], "CPUE north:catchability")
  expect_no_error(utils::capture.output(nm_quiet(summary(x))))
  if (requireNamespace("posterior", quietly = TRUE)) {
    expect_warning(suppressMessages(opal_mcmc(x, sampler = mock_opal_sampler, check = FALSE)),
                   "CPUE north:catchability (log_cpue_q[1]) at its upper bound", fixed = TRUE,
                   class = "opal_posterior_at_bounds")
  }
})
