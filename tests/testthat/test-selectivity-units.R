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
               age_a = 1:10)
  fit <- list(data = data)
  expect_no_error(.opal_estimates_check(list(), ctx, fit))
  # The same number of classes, starting one class later.
  fit$data$age_a <- 2:11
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
