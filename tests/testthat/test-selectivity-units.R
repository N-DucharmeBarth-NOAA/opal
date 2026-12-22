# Selectivity slots in natural units (#337; CONFIG-SPEC 5.12a): the conversions
# of R/opal-selectivity-units.R against the engine's curves and by round trip.

sel_test_grids <- function() {
  list(io_yft_5cm = list(x = io_yft_data$len_mid, k = 1, forms = names(.opal_selectivity_slots)),
       uniform_2cm = list(x = seq(31, 149, by = 2), k = 1, forms = names(.opal_selectivity_slots)),
       nonuniform = list(x = c(10, 14, 19, 25, 32, 40, 50, 62, 77, 95, 118, 150, 190), k = 1,
                         forms = c("logistic", "double_richards")),
       age_dt_025 = list(x = 1:40, k = 0.25, forms = names(.opal_selectivity_slots)),
       age_dt_05 = list(x = 1:20, k = 0.5, forms = names(.opal_selectivity_slots)))
}

sel_test_values <- function(form, xn) {
  r <- range(xn); mu <- mean(xn); s <- stats::sd(xn)
  switch(form,
    logistic = list(c(mu, 0.2 * s, 0, 0, 0, 0),
                    c(r[1] + 0.2 * diff(r), 0.05 * diff(r), 0, 0, 0, 0),
                    c(r[2], 2 * s, 0, 0, 0, 0)),
    double_normal = list(c(mu, 0.1, 0.25 * diff(r), 0.1 * diff(r), 1e-4, 0.3),
                         c(r[1] + 0.3 * diff(r), 0.5, 0.1 * diff(r), 0.3 * diff(r), 0.05, 0.9),
                         c(r[1] + 0.6 * diff(r), 0.9, 0.2 * diff(r), 0.05 * diff(r), 0.5, 1e-3)),
    double_richards = list(c(mu, 0.1 * diff(r), 1, 0.25 * diff(r), 0.1 * diff(r), 1),
                           c(r[1] + 0.25 * diff(r), 0.05 * diff(r), 0.5, 0.2 * diff(r),
                             0.08 * diff(r), 3),
                           c(mu - 0.1 * diff(r), 0.2 * diff(r), 2.5, 0.05 * diff(r),
                             0.03 * diff(r), 0.2)))
}

test_that("every slot of every form round-trips natural -> engine -> natural on all grids", {
  worst <- 0
  for (g in sel_test_grids()) {
    xn <- g$x * g$k
    grid <- .opal_sel_grid_of(xn)
    for (form in g$forms) {
      kind <- .opal_sel_slot_kinds(form)
      for (nat in sel_test_values(form, xn)) {
        eng <- .opal_sel_to_engine(nat, kind, grid$mu, grid$s)
        back <- .opal_sel_to_natural(eng, kind, grid$mu, grid$s)
        eng2 <- .opal_sel_to_engine(back, kind, grid$mu, grid$s)
        worst <- max(worst, abs(back - nat) / pmax(abs(nat), 1), abs(eng2 - eng))
      }
    }
  }
  expect_lt(worst, 1e-14)
})

test_that("the natural slots reproduce the engine's curves", {
  x <- io_yft_data$len_mid
  grid <- .opal_sel_grid_of(x)
  # logistic: 50% at l50, 95% at l50 + l95_minus_l50
  nat <- c(x[12], 4 * 5, 0, 0, 0, 0)
  eng <- .opal_sel_to_engine(nat, .opal_sel_slot_kinds("logistic"), grid$mu, grid$s)
  sel <- sel_logistic(x, eng)
  expect_equal(sel[12], 0.5, tolerance = 1e-12)
  expect_equal(sel[16], 0.95, tolerance = 1e-12)
  # double normal: the peak is the maximum on the grid
  nat <- c(x[15], 0.3, 20, 25, 1e-6, 1e-6)
  eng <- .opal_sel_to_engine(nat, .opal_sel_slot_kinds("double_normal"), grid$mu, grid$s)
  expect_identical(which.max(sel_double_normal(x, eng)), 15L)
  # double Richards: double_richards_natural() recovers the natural values
  nat <- c(x[10], 15, 1.7, 30, 15, 0.4)
  eng <- .opal_sel_to_engine(nat, .opal_sel_slot_kinds("double_richards"), grid$mu, grid$s)
  h <- double_richards_natural(x, eng)
  expect_equal(unname(h[1:6]), c(nat[1], nat[2], nat[3], nat[1] + nat[4], nat[5], nat[6]),
               tolerance = 1e-12)
})

test_that("bounds convert with infinite ends and clamping follows the spec", {
  kind <- c("loc", "width", "prob", "dnwidth")
  expect_identical(.opal_sel_to_engine(c(-Inf, 0, 0, 0), kind, 10, 5, bound = TRUE),
                   c(-Inf, -Inf, -Inf, -Inf))
  expect_identical(.opal_sel_to_engine(c(Inf, Inf, 1, Inf), kind, 10, 5, bound = TRUE),
                   c(Inf, Inf, Inf, Inf))
  expect_equal(.opal_sel_to_natural(c(-Inf, -Inf, Inf, Inf), kind, 10, 5),
               c(-Inf, 0, 1, Inf))
  # sentinel -999: log and logit rows are clamped to -700, a location is not
  p <- c(-999, -999, -999, 20)
  expect_identical(.opal_sel_beyond(p, kind), c(FALSE, TRUE, TRUE, FALSE))
  nat <- .opal_sel_to_natural(p, kind, 10, 5, clamp = TRUE)
  expect_equal(nat[2], exp(-700) * 5)
  expect_equal(nat[3], plogis(-700))
})

test_that("the grid is in table units and needs two points", {
  expect_null(.opal_sel_grid_of(1))
  g <- .opal_sel_grid_of((1:40) * 0.25, "yr", 0.25)
  expect_equal(c(g$mu, g$s), c(5.125, 2.9226), tolerance = 1e-4)
  expect_true(g$equal)
  expect_false(.opal_sel_grid_of(c(10, 14, 19, 25))$equal)
})

test_that("opal_estimates() reports estimated selectivity slots in natural units", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  par <- fit$fit$opt$par
  par <- stats::setNames(unname(par[names(par) == "par_sel"]), paste0("par_sel[", 1:5, "]"))
  e <- .opal_estimates_table(cfg, par, stats::setNames(rep(1, 5), names(par)), fit)
  expect_identical(e$label, c("fleet_1:l50", "fleet_1:l95_minus_l50", "fleet_3:peak",
                              "fleet_3:descending_width", "fleet_3:end"))
  expect_identical(e$engine_name, names(par))
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  # Locations: mu + p s with the standard error s; widths: exp(p) s with exp(p) s.
  expect_equal(e$estimate[1], grid$mu + par[[1]] * grid$s)
  expect_equal(e$se[1], grid$s)
  expect_equal(e$estimate[2], exp(par[[2]]) * grid$s)
  expect_equal(e$se[2], e$estimate[2])
  # A double normal width: s sqrt(log 2 exp(p)), derivative half the estimate.
  expect_equal(e$estimate[4], grid$s * sqrt(log(2) * exp(par[[4]])))
  expect_equal(e$se[4], e$estimate[4] / 2)
  # A probability: expit(p) with expit(p) (1 - expit(p)).
  expect_equal(e$estimate[5], plogis(par[[5]]))
  expect_equal(e$se[5], plogis(par[[5]]) * (1 - plogis(par[[5]])))
  expect_identical(e$unit, c("cm", "cm", "cm", "cm", NA))
  # The delta method agrees with a finite difference of the conversion.
  h <- 1e-6
  d <- (.opal_sel_to_natural(par[[4]] + h, "dnwidth", grid$mu, grid$s) -
          .opal_sel_to_natural(par[[4]] - h, "dnwidth", grid$mu, grid$s)) / (2 * h)
  expect_equal(e$se[4], d, tolerance = 1e-6)
})

test_that("summary() of a configuration names the slots in natural units with derived values", {
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(opaka_quickstart_inputs()$data, list(first_year = 1949, dt = 1),
                     opaka_quickstart_inputs()$parameters, opaka_quickstart_inputs()$map)))
  s <- summary(cfg)
  expect_identical(s$selectivity$form[s$selectivity$version == "fleet_1"], "logistic")
  line <- s$selectivity[s$selectivity$version == "fleet_3", ]
  expect_match(line$slots, "peak [0-9.]+ cm", perl = TRUE)
  expect_match(line$slots, "plateau_fraction", fixed = TRUE)
  expect_false(grepl("unused", s$selectivity$slots[s$selectivity$version == "fleet_1"]))
  expect_match(line$derived, "^peak2 ")
  expect_match(s$selectivity$derived[s$selectivity$version == "fleet_1"], "^L95 ")
  expect_output(print(s), "Selectivity (natural units; * estimated)", fixed = TRUE)
})

test_that("explicit length bins give a grid and selectivity rows without compositions", {
  dat <- opal_data(catch = data.frame(fleet = "ll", year = 2001:2010, value = 100, units = "t"))
  cfg <- suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate",
                                      length_bins = c(start = 20, width = 5, count = 30)))
  s <- cfg$parameters[cfg$parameters$parameter == "selectivity", ]
  expect_identical(nrow(s), 6L)
  expect_identical(s$transform, c("none", "log", "none", "none", "none", "none"))
  # Without any grid, no rows.
  none <- suppressMessages(opal_config(dat, dt = 1, catch_method = "harvest_rate"))
  expect_false(any(none$parameters$parameter == "selectivity"))
  # Age selectivity gets rows once n_age exists.
  age <- suppressMessages(form(setting(cfg, "n_age", 12L), "selectivity_age", "ll", "logistic"))
  expect_identical(sum(age$parameters$parameter == "selectivity" &
                         age$parameters$quantity == "selectivity_age"), 6L)
})

test_that("the representable range of each kind is pinned (S7)", {
  expect_identical(.opal_sel_beyond(c(15, 16, -700, -701), "prob"), c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(.opal_sel_beyond(c(30, 31, -700, -701), "width"), c(FALSE, TRUE, FALSE, TRUE))
  expect_identical(.opal_sel_beyond(c(1e6, -1e6), "loc"), c(FALSE, FALSE))
  expect_equal(.opal_sel_to_natural(20, "prob", 0, 1, clamp = TRUE), plogis(15))
  expect_equal(.opal_sel_to_natural(40, "shape", 0, 1, clamp = TRUE), exp(30))
})

test_that("opal_estimates() gives one row per element and checks the configuration (S2, S3)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  par <- fit$fit$opt$par
  par <- stats::setNames(unname(par[names(par) == "par_sel"]), paste0("par_sel[", 1:5, "]"))
  se <- stats::setNames(rep(1, 5), names(par))
  # An element shared by two fleets is one row.
  testthat::with_mocked_bindings(
    {
      e <- .opal_estimates_table(cfg, par, se, fit)
      expect_identical(anyDuplicated(e$engine_name), 0L)
      expect_identical(e$label[1], "fleet_1:l50")
      expect_identical(nrow(e), 5L)
    },
    opal_par_index = function(x, names, to) {
      out <- stats::setNames(as.list(sub("par_sel\\[(\\d)\\]", "par_sel[1, \\1]", names)), names)
      out[["par_sel[1]"]] <- c("par_sel[1, 1]", "par_sel[2, 1]")
      out
    })
  # A configuration that is not the fit's: other fleets, or another form.
  other_forms <- suppressMessages(form(cfg, "selectivity_length", "fleet_1", "double_normal"))
  expect_error(.opal_estimates_table(other_forms, par, se, fit), class = "opal_estimates_config")
  io <- setup_legacy_config("io_yft")
  expect_error(.opal_estimates_table(io, par, se, fit), class = "opal_estimates_config")
})

test_that("opal_estimates() checks the length bins and ages of the configuration (S2, N5)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  par <- fit$fit$opt$par
  par <- stats::setNames(unname(par[names(par) == "par_sel"]), paste0("par_sel[", 1:5, "]"))
  se <- stats::setNames(rep(1, 5), names(par))
  # Only the length bins differ: the same fleets and forms.
  other <- cfg
  other$settings$value[[which(other$settings$setting == "length_bin_start")]] <-
    .opal_setting(cfg, "length_bin_start") + 1
  expect_error(.opal_estimates_table(other, par, se, fit), class = "opal_estimates_config",
               regexp = "length bins")
})

test_that("summary() of a format-1 configuration does not label engine slots as natural units (N2)", {
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(opaka_quickstart_inputs()$data, list(first_year = 1949, dt = 1),
                     opaka_quickstart_inputs()$parameters, opaka_quickstart_inputs()$map)))
  cfg$settings$value[[which(cfg$settings$setting == "config_format")]] <- 1L
  expect_identical(nrow(summary(cfg)$selectivity), 0L)
})

test_that("opal_estimates() errors when the age classes differ from the fit's (N5)", {
  ctx <- list(fleets = "a", sel_quantity = "selectivity_age", sel_form = "logistic", n_age = 10L,
              min_age = 1L)
  data <- list(n_fishery = 1L, sel_type_f = "logistic", sel_basis_f = 2L, n_age = 10L,
               min_age = 1L)
  fit <- list(data = data)
  expect_no_error(.opal_estimates_check(list(), ctx, fit))
  # The same number of classes, starting one class later.
  fit$data$min_age <- 2L
  expect_error(.opal_estimates_check(list(), ctx, fit), class = "opal_estimates_config",
               regexp = "age classes")
})

test_that("a fixed l50 with an estimated width past the grid gets the width message (N6)", {
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  # l50 is a configuration value (not estimated); only the width is in the fit.
  cfg <- parameter_values(cfg, "selectivity", version = "fleet_1", slot = "l50",
                          init = grid$xmax - 5, estimate = FALSE)
  estimates <- data.frame(label = "fleet_1:l95_minus_l50", version = "fleet_1",
                          slot = "l95_minus_l50", unit = "cm", estimate = 30, se = 1,
                          engine_name = "par_sel[1]", stringsAsFactors = FALSE)
  ctx <- .opal_adapter_context(cfg)
  expect_message(.opal_estimates_width_guard(cfg, estimates, ctx),
                 class = "opal_setup_selectivity_implausible_width")
})

# Gemini review fixes of #337 step (b) ---------------------------------------------------------

test_that("opal_estimates() works on a legacy age-selectivity fit of the same configuration (B1, S1)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds",
                                                package = "opal")))
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(fit$data, list(first_year = 1, dt = 0.25), fit$parameters, fit$map)))
  e <- opal_estimates(fit, cfg, sdreport = FALSE)
  expect_gt(nrow(e), 0L)
  expect_true(all(e$unit[!is.na(e$unit)] == "yr"))
  expect_true(all(is.na(e$se)))
  # The engine evaluates age selectivity at seq(min_age, length n_age): another min_age is an error.
  shifted <- cfg
  shifted$settings$value[[which(shifted$settings$setting == "min_age")]] <- 0.5
  expect_error(opal_estimates(fit, shifted, sdreport = FALSE), class = "opal_estimates_config")
  # A configuration without age classes is a classed error, not a crash.
  no_age <- cfg
  no_age$settings <- no_age$settings[no_age$settings$setting != "n_age", ]
  expect_error(opal_estimates(fit, no_age, sdreport = FALSE), class = "opal_estimates_config")
})

test_that("opal_estimates() on real fits: standard errors, sdreport = FALSE, invalid arguments (S1)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  e <- opal_estimates(fit, cfg)
  expect_identical(nrow(e), 5L)
  expect_true(all(is.finite(e$se)))
  expect_identical(names(e), c("label", "version", "slot", "unit", "estimate", "se", "engine_name"))
  none <- opal_estimates(fit, cfg, sdreport = FALSE)
  expect_true(all(is.na(none$se)))
  expect_equal(none$estimate, e$estimate)
  expect_error(opal_estimates(fit, cfg, sdreport = "yes"), class = "opal_estimates_argument")
  expect_error(opal_estimates(fit, list()), class = "opal_estimates_argument")
  # A configuration that is not the fit's is rejected before the sdreport runs.
  expect_error(opal_estimates(fit, setup_legacy_config("io_yft")), class = "opal_estimates_config")
})

test_that("opal_estimates() on a double Richards fit names the Richards slots (S1)", {
  skip_on_cran()
  q <- function(x) suppressMessages(suppressWarnings(x))
  quick <- opaka_quickstart_inputs()
  cfg <- q(opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters,
                            quick$map))
  cfg <- q(form(cfg, "selectivity_length", "fleet_1", "double_richards"))
  fit <- q(opal_fit(q(opal_build(q(opal_obj(q(opal_setup(cfg)))))), newton_steps = 0L))
  e <- q(opal_estimates(fit, cfg, sdreport = FALSE))
  expect_true(all(c("fleet_1:ascending_l50", "fleet_1:descending_offset") %in% e$label))
})

test_that("a single estimated par_sel element is named (S1)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  testthat::with_mocked_bindings(
    {
      e <- .opal_estimates_table(cfg, c(par_sel = 0.1), c(par_sel = 1), fit)
      expect_identical(e$engine_name, "par_sel")
      expect_identical(e$label, "fleet_1:l50")
    },
    opal_par_index = function(x, names, to) list(par_sel = "par_sel[1, 1]"))
})

test_that("the width guard looks at every version, shared elements included (B2)", {
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  ctx <- .opal_adapter_context(cfg)
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  cells <- data.frame(
    version = c("fleet_1", "fleet_2"), slot = "l95_minus_l50", unit = "cm",
    estimate = 3 * grid$span, se = NA_real_, engine_name = "par_sel[2]",
    stringsAsFactors = FALSE)
  msgs <- character()
  withCallingHandlers(
    .opal_estimates_width_guard(cfg, cells, ctx),
    opal_setup_selectivity_implausible_width = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_length(msgs, 2L)
  expect_match(msgs[1], "'fleet_1'", fixed = TRUE)
  expect_match(msgs[2], "'fleet_2'", fixed = TRUE)
  # A fixed slot comes from the fit's own engine values when they are given.
  par_sel <- matrix(0, 3, 6)
  par_sel[1, 1] <- 20   # l50 far above the grid: l50 + the width passes xmax
  one <- cells[1, ]
  one$estimate <- 5
  msgs <- character()
  withCallingHandlers(
    .opal_estimates_width_guard(cfg, one, ctx, par_sel = par_sel),
    opal_setup_selectivity_implausible_width = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_length(msgs, 1L)
  expect_match(msgs, "never reaches 95%", fixed = TRUE)
})

test_that("width findings use the right wording for each form and age (B2, N4)", {
  grid <- .opal_sel_grid_of(1:40 * 0.25, "yr", 0.25)
  est <- function(...) c(...)
  f <- .opal_sel_width_findings(
    "logistic", c(l50 = 9, l95_minus_l50 = 3, unused_3 = 0, unused_4 = 0, unused_5 = 0, unused_6 = 0),
    c(l50 = FALSE, l95_minus_l50 = TRUE, unused_3 = FALSE, unused_4 = FALSE, unused_5 = FALSE,
      unused_6 = FALSE), grid, "selectivity_age")
  expect_length(f, 1L)
  expect_match(.opal_sel_width_message("v", f[[1]], grid), "A95 of 12 yr", fixed = TRUE)
  rich <- c(ascending_l50 = 5, ascending_l95_minus_l50 = 20, ascending_shape = 1,
            descending_offset = 20, descending_l05_minus_l50 = 20, descending_shape = 1)
  f <- .opal_sel_width_findings("double_richards", rich, rep(TRUE, 6) |> stats::setNames(names(rich)),
                                grid, "selectivity_length")
  slots <- vapply(f, `[[`, "", "slot")
  expect_setequal(slots, c("ascending_l95_minus_l50", "descending_offset", "descending_l05_minus_l50"))
  text <- vapply(f, function(x) .opal_sel_width_message("v", x, grid), "")
  expect_true(any(grepl("the curve is still rising over the grid", text, fixed = TRUE)))
  expect_false(any(grepl("nearly still", text, fixed = TRUE)))
  expect_true(any(grepl("the curve is nearly flat over the grid", text, fixed = TRUE)))
  dn <- c(peak = 5, plateau_fraction = 0.1, ascending_width = 20, descending_width = 20,
          start = 0.1, end = 0.1)
  f <- .opal_sel_width_findings("double_normal", dn, rep(TRUE, 6) |> stats::setNames(names(dn)),
                                grid, "selectivity_length")
  expect_setequal(vapply(f, `[[`, "", "slot"), c("ascending_width", "descending_width"))
})



test_that("the age-selectivity data-derived starts use the engine ages (N3)", {
  skip_on_cran()
  bio <- biology(natural_mortality = 0.6, growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
                 growth_cv = 0.1, maturity = c(length_50 = 75, length_95 = 100),
                 length_weight = c(a = 2.459e-05, b = 2.9667), steepness = 0.8)
  cfg <- suppressMessages(opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio))
  base <- .opal_selectivity_start(cfg, "selectivity_age", "fishing_ll_1", "logistic")
  # Age classes starting two steps later: every age is two steps (0.5 yr) later.
  later <- cfg
  later$settings$value[[which(later$settings$setting == "min_age")]] <- 0.75
  moved <- .opal_selectivity_start(later, "selectivity_age", "fishing_ll_1", "logistic")
  g0 <- .opal_sel_grid(cfg, "selectivity_age")
  g1 <- .opal_sel_grid(later, "selectivity_age")
  kind <- .opal_sel_slot_kinds("logistic")
  l50_0 <- .opal_sel_to_natural(base$init, kind, g0$mu, g0$s)[1]
  l50_1 <- .opal_sel_to_natural(moved$init, kind, g1$mu, g1$s)[1]
  expect_equal(l50_1 - l50_0, 0.5, tolerance = 1e-8)
})

# Gemini fix check (FG1, FG3) ------------------------------------------------------------------

test_that("opal_estimates_table() passes every cell and the fit's par_sel to the width guard (FG1)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  grid <- .opal_sel_grid(cfg, "selectivity_length")
  par <- fit$fit$opt$par
  par <- stats::setNames(unname(par[names(par) == "par_sel"]), paste0("par_sel[", 1:5, "]"))
  par[["par_sel[2]"]] <- log(240 / grid$s)   # one estimated width of 240 cm, shared by two fleets
  se <- stats::setNames(rep(1, 5), names(par))
  # fleet_2's l50 is not estimated: its value comes from the fit's own par_sel, which
  # differs from the configuration's init here.
  fit$fit$parameters$par_sel[2, 1] <- fit$fit$parameters$par_sel[2, 1] + 0.5
  msgs <- character()
  testthat::with_mocked_bindings(
    withCallingHandlers(
      .opal_estimates_table(cfg, par, se, fit),
      opal_setup_selectivity_implausible_width = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }),
    opal_par_index = function(x, names, to) {
      out <- stats::setNames(as.list(sub("par_sel\\[(\\d)\\]", "par_sel[1, \\1]", names)), names)
      out[["par_sel[2]"]] <- c("par_sel[1, 2]", "par_sel[2, 2]")
      out
    })
  # One message per version that uses the shared element (not one for the de-duplicated row)...
  expect_length(msgs, 2L)
  expect_match(msgs[1], "'fleet_1'", fixed = TRUE)
  expect_match(msgs[2], "'fleet_2'", fixed = TRUE)
  # ...and the fixed l50 of fleet_2 is the fit's own, not the configuration's init.
  l50_fit <- .opal_sel_to_natural(fit$fit$parameters$par_sel[2, 1], "loc", grid$mu, grid$s)
  expect_match(msgs[2], sprintf("L95 of %s cm", format(signif(l50_fit + 240, 6))), fixed = TRUE)
})

test_that("opal_estimates() validates before the sdreport and leaks no warning (FG3: S1a, S1c)", {
  skip_on_cran()
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  other <- setup_legacy_config("io_yft")
  testthat::with_mocked_bindings(
    expect_error(opal_estimates(fit, other), class = "opal_estimates_config"),
    sdreport = function(...) stop("sdreport was called before the configuration was checked"),
    .package = "RTMB")
  quick <- opaka_quickstart_inputs()
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map)))
  expect_no_warning(opal_estimates(fit, cfg))
})

# Selectivity outputs from the fit's record (the #337 follow-up) -----------------------------------

followup_fit <- function() {
  if (is.null(.opal_test_cache$followup_fit)) {
    q <- function(x) suppressMessages(suppressWarnings(x))
    quick <- opaka_quickstart_inputs()
    cfg <- q(opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters,
                              quick$map))
    obj <- q(opal_build(q(opal_obj(q(opal_setup(cfg))))))
    .opal_test_cache$followup_fit <- list(cfg = cfg, obj = obj,
                                          fit = q(opal_fit(obj, newton_steps = 0L)))
  }
  .opal_test_cache$followup_fit
}

test_that("opal_obj(opal_setup()) records each fleet's selectivity version and the length units", {
  skip_on_cran()
  s <- followup_fit()$obj$configuration$setup
  expect_identical(s$sel_versions, c("fleet_1", "fleet_2", "fleet_3"))
  expect_identical(s$length_units, "cm")
})

test_that("opal_estimates(fit) without cfg reads versions, forms and grids from the fit", {
  skip_on_cran()
  z <- followup_fit()
  with_cfg <- opal_estimates(z$fit, z$cfg, sdreport = FALSE)
  without <- opal_estimates(z$fit, sdreport = FALSE)
  expect_identical(without, with_cfg)
  expect_true("fleet_3:peak" %in% without$label)
  expect_identical(without$unit[without$slot == "peak"], "cm")
  # A cfg that is not the fit's is still an error, and so is one with other versions.
  other <- z$cfg
  other$versions$version[other$versions$version == "fleet_3"] <- "renamed"
  other$version_map$version[other$version_map$version == "fleet_3"] <- "renamed"
  other$parameters$version[other$parameters$version == "fleet_3"] <- "renamed"
  expect_error(opal_estimates(z$fit, other, sdreport = FALSE), class = "opal_estimates_config")
})

test_that("a fit without the record gives engine names, not an error", {
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  expect_null(old$configuration$setup$sel_versions)
  e <- opal_estimates(old, sdreport = FALSE)
  expect_identical(e$label, paste0("par_sel[", 1:5, "]"))
  expect_true(all(is.na(e$unit)))
})

test_that("summary() names parameters at bounds by slot with natural values", {
  skip_on_cran()
  z <- followup_fit()
  named <- .opal_sel_label_bounds(z$fit, c("par_sel[3]", "log_B0"))
  expect_match(named[1], "^fleet_3:peak [0-9.]+ cm \\(par_sel\\[3\\]\\)$")
  expect_identical(named[2], "log_B0")
  expect_identical(.opal_sel_labels(z$fit)[["par_sel[3]"]], "fleet_3:peak")
})

test_that("a fit without the record keeps the engine names at bounds", {
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  expect_identical(.opal_sel_label_bounds(old, "par_sel[3]"), "par_sel[3]")
})

test_that("opal_compare(parameters = TRUE) always has largest_diff_label, naming a selectivity element by its slot", {
  skip_on_cran()
  z <- followup_fit()
  q <- function(x) suppressMessages(suppressWarnings(x))
  runtime <- .opal_refit_runtime(z$obj)
  # A fit that differs from `z$fit` in par_sel[3] (fleet_3's peak) by a known amount.
  shifted <- function(by, index) {
    opt <- z$fit$fit$opt
    at <- which(names(opt$par) == "par_sel")[index]
    opt$par[at] <- opt$par[at] + by
    opt$objective <- as.numeric(runtime$fn(opt$par))
    q(opal_attach_fit(z$obj, opt, check = FALSE))
  }
  sel_diff <- q(opal_compare(a = z$fit, b = shifted(5, 3L), parameters = TRUE))
  expect_identical(sel_diff$largest_diff, c(NA_character_, "par_sel[3]"))
  expect_identical(sel_diff$largest_diff_label, c(NA_character_, "fleet_3:peak"))
  # The largest difference is another parameter: the column is there, NA.
  opt <- z$fit$fit$opt
  opt$par[["log_B0"]] <- opt$par[["log_B0"]] + 0.05
  opt$objective <- as.numeric(runtime$fn(opt$par))
  other <- q(opal_compare(a = z$fit, b = q(opal_attach_fit(z$obj, opt, check = FALSE)),
                          parameters = TRUE))
  expect_identical(other$largest_diff, c(NA_character_, "log_B0"))
  expect_identical(other$largest_diff_label, c(NA_character_, NA_character_))
  # The schema does not depend on the fits: the two comparisons bind into one table.
  expect_identical(names(sel_diff), names(other))
  expect_identical(nrow(rbind(as.data.frame(sel_diff), as.data.frame(other))), 4L)
  # A reference without the record: the column is NA, not missing.
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  cmp_old <- q(opal_compare(a = old, b = old, parameters = TRUE))
  expect_true("largest_diff_label" %in% names(cmp_old))
  expect_true(all(is.na(cmp_old$largest_diff_label)))
  expect_false("largest_diff_label" %in% names(q(opal_compare(a = z$fit, b = z$fit))))
})

test_that("summary() and its print name a parameter at a bound by slot (the record path)", {
  skip_on_cran()
  z <- followup_fit()
  f <- z$fit
  f$validation$fit$metrics$at_bounds <- data.frame(parameter = c("par_sel[3]", "log_B0"))
  testthat::local_mocked_bindings(.opal_validation_current = function(...) TRUE)
  s <- summary(f)
  expect_identical(s$at_bounds, c("par_sel[3]", "log_B0"))
  expect_match(s$at_bounds_labelled[1], "^fleet_3:peak [0-9.]+ cm \\(par_sel\\[3\\]\\)$")
  expect_identical(s$at_bounds_labelled[2], "log_B0")
  out <- paste(utils::capture.output(print(s)), collapse = "\n")
  expect_match(out, "fleet_3:peak", fixed = TRUE)
  expect_match(out, "at bounds:", fixed = TRUE)
  # Without the labelled field (a summary from an older session) the engine names print.
  s$at_bounds_labelled <- NULL
  expect_no_match(paste(utils::capture.output(print(s)), collapse = "\n"), "fleet_3:peak")
})

test_that("the age-selectivity record path reads the engine ages (grid = ages * dt)", {
  skip_on_cran()
  q <- function(x) suppressMessages(suppressWarnings(x))
  old <- q(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds", package = "opal")))
  cfg <- q(opal_from_legacy(old$data, list(first_year = 1, dt = 0.25), old$parameters, old$map))
  obj <- q(opal_obj(q(opal_setup(cfg))))
  expect_identical(obj$configuration$setup$sel_versions, .opal_adapter_context(cfg)$sel_version)
  opt <- old$fit$opt
  opt$objective <- as.numeric(.opal_refit_runtime(obj)$fn(opt$par))
  fit <- q(opal_attach_fit(obj, opt, check = FALSE))
  with_cfg <- q(opal_estimates(fit, cfg, sdreport = FALSE))
  from_record <- q(opal_estimates(fit, sdreport = FALSE))
  expect_identical(from_record, with_cfg)
  expect_true(all(from_record$unit[!is.na(from_record$unit)] == "yr"))
  # fleet_01's peak is in years on the age grid (age classes of 0.25 yr), not in age steps.
  grid <- .opal_sel_fit_context(fit)$sel_grids$selectivity_age
  expect_equal(grid$mu, .opal_sel_grid(cfg, "selectivity_age")$mu)
  expect_equal(grid$s, .opal_sel_grid(cfg, "selectivity_age")$s)
  expect_equal(grid$mu, 3.625)
  expect_equal(from_record$estimate[from_record$label == "fleet_01:peak"],
               with_cfg$estimate[with_cfg$label == "fleet_01:peak"])
})

test_that("the recorded selectivity versions are the adapter's, whatever the version map holds (S3)", {
  q <- function(x) suppressMessages(suppressWarnings(x))
  quick <- opaka_quickstart_inputs()
  cfg <- q(opal_from_legacy(quick$data, list(first_year = 1949, dt = 1), quick$parameters, quick$map))
  recorded <- function(cfg) q(opal_obj(q(opal_setup(cfg))))$configuration$setup$sel_versions
  expect_identical(recorded(cfg), .opal_adapter_context(cfg)$sel_version)
  # An age fleet (its length component "none").
  aged <- q(form(cfg, "selectivity_age", "fleet_1", "logistic"))
  expect_identical(recorded(aged), .opal_adapter_context(aged)$sel_version)
  # by_partitions() keeps the group "all" row beside the group's: all fleets keep their labels.
  parted <- cfg
  parted$partition_groups <- rbind(parted$partition_groups,
    data.frame(group = "g1", partition = "all", origin = "user", stringsAsFactors = FALSE))
  parted <- q(vary(parted, "selectivity_length", "fleet_1", by = by_partitions("g1")))
  expect_identical(recorded(parted), c("fleet_1_g1", "fleet_2", "fleet_3"))
  # A mirror: the fleets that share a version record it once each.
  mirrored <- q(vary(cfg, "selectivity_length", "fleet_2", by = by_mirror("fleet_1")))
  expect_identical(recorded(mirrored), c("fleet_1", "fleet_1", "fleet_3"))
})

# Gemini review of PR 353 (B1, S1, S2, S4) ------------------------------------------------------

test_that("opal_estimates(fit, cfg) checks dt, the length units and the fleets against the record (B1)", {
  skip_on_cran()
  q <- function(x) suppressMessages(suppressWarnings(x))
  old <- q(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds", package = "opal")))
  cfg025 <- q(opal_from_legacy(old$data, list(first_year = 1, dt = 0.25), old$parameters, old$map))
  obj <- q(opal_obj(q(opal_setup(cfg025))))
  opt <- old$fit$opt
  opt$objective <- as.numeric(.opal_refit_runtime(obj)$fn(opt$par))
  fit <- q(opal_attach_fit(obj, opt, check = FALSE))
  expect_no_error(opal_estimates(fit, cfg025, sdreport = FALSE))
  # The same engine age steps with dt = 1 would report every age four times too large.
  cfg1 <- q(opal_from_legacy(old$data, list(first_year = 1, dt = 1), old$parameters, old$map))
  expect_error(opal_estimates(fit, cfg1, sdreport = FALSE), class = "opal_estimates_config")
  expect_error(opal_estimates(fit, cfg1, sdreport = FALSE), "dt is 1")
  # Other length units, with the same numbers on the same bins.
  z <- followup_fit()
  expect_error(opal_estimates(z$fit, setting(z$cfg, "length_units", "mm"), sdreport = FALSE),
               class = "opal_estimates_config")
  expect_error(opal_estimates(z$fit, setting(z$cfg, "length_units", "mm"), sdreport = FALSE),
               "length units")
  # Other fleet ids (the same number of fleets).
  renamed <- z$cfg
  renamed$data$fleets$fleet <- paste0(renamed$data$fleets$fleet, "x")
  expect_error(opal_estimates(z$fit, renamed, sdreport = FALSE), class = "opal_estimates_config")
  # The "does not record dt" remark only where it is true: an older record has no dt.
  stale <- unclass(fit)
  stale$configuration$setup["dt"] <- list(NULL)
  class(stale) <- class(fit)
  shifted <- cfg025
  shifted$settings$value[[which(shifted$settings$setting == "min_age")]] <- 0.5
  expect_error(opal_estimates(stale, shifted, sdreport = FALSE), "does not record dt")
  expect_error(opal_estimates(fit, shifted, sdreport = FALSE), "age classes differ")
  expect_no_match(tryCatch(opal_estimates(fit, shifted, sdreport = FALSE),
                           error = function(e) conditionMessage(e)), "does not record dt")
})

test_that("opal_estimates(fit, cfg) with a cfg the engine refuses is an estimates_config error (S4)", {
  skip_on_cran()
  z <- followup_fit()
  blocks <- suppressMessages(vary(z$cfg, "selectivity_length", "fleet_1", by = by_blocks(1980)))
  expect_error(opal_estimates(z$fit, blocks, sdreport = FALSE), class = "opal_estimates_config")
})

test_that("a record made stale by opal_update(map =) is not trusted, a profile's fixed elements are (S1)", {
  skip_on_cran()
  q <- function(x) suppressMessages(suppressWarnings(x))
  z <- followup_fit()
  mirrored <- q(vary(z$cfg, "selectivity_length", "fleet_2", by = by_mirror("fleet_1")))
  obj <- q(opal_build(q(opal_obj(q(opal_setup(mirrored))))))
  expect_identical(.opal_sel_recorded_versions(obj), c("fleet_1", "fleet_1", "fleet_3"))
  fit <- q(opal_fit(obj, newton_steps = 0L))
  expect_identical(opal_estimates(fit, sdreport = FALSE)$label[1:2],
                   c("fleet_1:l50", "fleet_1:l95_minus_l50"))
  # Fixing a shared element fixes it in both fleets: the record still holds.
  fixed <- obj
  m <- matrix(as.integer(fixed$map$par_sel), 3)
  m[1:2, 1] <- NA_integer_
  fixed$map$par_sel <- factor(as.vector(m))
  expect_identical(.opal_sel_recorded_versions(fixed), c("fleet_1", "fleet_1", "fleet_3"))
  # Un-mirroring gives fleet_2 its own parameters: the record would label them fleet_1's.
  m <- matrix(NA_integer_, 3, 6)
  m[1, 1:2] <- 1:2; m[2, 1:2] <- 3:4; m[3, c(1, 4, 6)] <- 5:7
  unmirrored <- obj
  unmirrored$map$par_sel <- factor(as.vector(m))
  expect_null(.opal_sel_recorded_versions(unmirrored))
  un <- q(opal_build(opal_update(obj, map = unmirrored$map, bounds = NULL)))
  e <- opal_estimates(q(opal_fit(un, newton_steps = 0L)), sdreport = FALSE)
  expect_identical(e$label, paste0("par_sel[", seq_len(nrow(e)), "]"))
  expect_false(anyDuplicated(e$label) > 0L)
  # The same stale record does not name the summary's at-bounds parameters either.
  expect_identical(.opal_sel_label_bounds(q(opal_fit(un, newton_steps = 0L)), "par_sel[3]"),
                   "par_sel[3]")
})

test_that("a fallback row has no version and an at-bounds name is not formatted from it (S2)", {
  skip_on_cran()
  q <- function(x) suppressMessages(suppressWarnings(x))
  old <- q(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds", package = "opal")))
  cfg <- q(opal_from_legacy(old$data, list(first_year = 1, dt = 0.25), old$parameters, old$map))
  obj <- q(opal_obj(q(opal_setup(cfg))))
  opt <- old$fit$opt
  opt$objective <- as.numeric(.opal_refit_runtime(obj)$fn(opt$par))
  fit <- q(opal_attach_fit(obj, opt, check = FALSE))
  nogrid <- unclass(fit)
  nogrid$configuration$setup["dt"] <- list(NULL)   # the age grid is unknown
  class(nogrid) <- class(fit)
  e <- opal_estimates(nogrid, sdreport = FALSE)
  expect_true(all(is.na(e$version)))
  expect_true(all(is.na(e$slot)))
  expect_identical(e$label, e$engine_name)
  expect_identical(.opal_sel_label_bounds(nogrid, c("par_sel[1]", "log_B0")),
                   c("par_sel[1]", "log_B0"))
})

test_that("opal_estimates(fit) gives the standard errors and the width message from the record (N3)", {
  skip_on_cran()
  z <- followup_fit()
  expect_equal(opal_estimates(z$fit), opal_estimates(z$fit, z$cfg))
  expect_false(anyNA(opal_estimates(z$fit)$se))
  # The width guard needs no configuration: a fixed l50 near the top of the grid and a width
  # that cannot reach 95% inside it, from the fit's own engine values.
  ctx <- .opal_sel_fit_context(z$fit)
  par_sel <- matrix(0, 3, 6)
  par_sel[1, 1] <- 20
  one <- data.frame(version = "fleet_1", slot = "l95_minus_l50", unit = "cm", estimate = 5,
                    se = NA_real_, engine_name = "par_sel[2]", stringsAsFactors = FALSE)
  expect_message(.opal_estimates_width_guard(NULL, one, ctx, par_sel = par_sel),
                 class = "opal_setup_selectivity_implausible_width")
})
