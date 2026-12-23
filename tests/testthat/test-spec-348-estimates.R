# Specification tests of #348: opal_estimates() on a configured model has one
# row per estimate, with keys, labels, units and table values.

z348 <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      cfg <- spec348_rich_config()
      obj <- spec348_obj(cfg)
      start <- opal:::.opal_refit_runtime(obj)$par
      names <- spec348_names(start)
      # Move every estimate off its start, so that start values cannot pass for
      # estimates.
      shift <- stats::setNames(rep_len(c(0.03, -0.02, 0.01), length(names)), names)
      fit <- spec348_attach(obj, shift)
      sdr <- spec348_sdreport(fit)
      cached <<- list(cfg = cfg, obj = obj, fit = fit, sdr = sdr,
                      est = opal_estimates(fit, sdreport = sdr))
    }
    cached
  }
})

test_that("there is one row per estimate, in opt$par order, and none for fixed values", {
  z <- z348()
  expect_identical(nrow(z$est), length(z$fit$fit$opt$par))
  expect_identical(z$est$engine_name, spec348_names(z$fit$fit$opt$par))
  free <- z$cfg$parameters[z$cfg$parameters$estimate, ]
  expect_setequal(spec348_key(z$est), spec348_key(free))
  fixed <- z$cfg$parameters[!z$cfg$parameters$estimate, ]
  expect_false(any(spec348_key(z$est) %in% spec348_key(fixed)))
  expect_false(any(c("natural_mortality", "maturity", "length_weight_a") %in% z$est$parameter))
})

test_that("labels follow the table keys", {
  e <- z348()$est
  label <- function(p) e$label[e$parameter == p]
  f <- spec348_fleets
  expect_identical(label("catchability"), paste0(spec348_indices, ":catchability"))
  for (p in c("index_creep", "index_extra_sd", "index_hyperstability")) {
    expect_identical(label(p), paste0(spec348_indices, ":", p), info = p)
  }
  expect_identical(label("length_comp_theta"), paste0(f, ":length_comp_theta"))
  expect_identical(label("initial_f"), paste0(f, ":initial_f"))
  for (p in c("B0", "steepness", "sigma_r", "growth_L1", "growth_L2", "growth_k",
              "growth_cv_1", "growth_cv_2")) expect_identical(label(p), p, info = p)
  i <- 1:16
  expect_identical(label("recruitment_deviation"), sprintf(
    "recruitment_deviation[%d, step %d]", 2001L + (i - 1L) %/% 4L, (i - 1L) %% 4L + 1L))
  age <- e$age[e$parameter == "initial_deviation"]
  expect_identical(label("initial_deviation"), sprintf("initial_deviation[age %s]",
    vapply(age, function(a) format(a), character(1))))
  sel <- e[e$parameter == "selectivity", ]
  expect_identical(sel$label, paste0(sel$version, ":", sel$slot))
  expect_setequal(sel$label, c(paste0(f[c(1, 3)], ":l50"), paste0(f[c(1, 3)], ":l95_minus_l50"),
                               paste0(f[2], c(":a50", ":a95_minus_a50"))))
})

test_that("slot, year, step_in_year and age are filled only where they index the row", {
  e <- z348()$est
  expect_identical(!is.na(e$slot), e$parameter == "selectivity")
  dev <- e$parameter == "recruitment_deviation"
  expect_identical(!is.na(e$year), dev)
  expect_identical(!is.na(e$step_in_year), dev)
  expect_equal(e$year[dev], rep(2001:2004, each = 4))
  expect_equal(e$step_in_year[dev], rep(1:4, 4))
  init <- e$parameter == "initial_deviation"
  expect_identical(!is.na(e$age), init | e$parameter == "growth_k_multiplier")
  expect_equal(e$age[init], e$index[init] * 0.25)
})

test_that("units are fishery units", {
  e <- z348()$est
  unit <- function(p) unique(e$unit[e$parameter == p])
  # count_units "1000s" times mass_units "kg": the table value of B0 is tonnes.
  expect_identical(unit("B0"), "t")
  expect_identical(unit("growth_L1"), "cm")
  expect_identical(unit("growth_L2"), "cm")
  expect_identical(unit("growth_k"), "1/yr")
  expect_identical(unit("initial_f"), "1/yr")
  for (p in c("steepness", "sigma_r", "catchability", "index_creep", "index_extra_sd",
              "index_hyperstability", "length_comp_theta", "growth_cv_1",
              "recruitment_deviation", "initial_deviation")) {
    expect_identical(unit(p), NA_character_, info = p)
  }
  sel <- e[e$parameter == "selectivity", ]
  expect_identical(sel$unit, ifelse(sel$quantity == "selectivity_age", "yr", "cm"))
})

test_that("estimates and standard errors are the back-transformed delta-method values", {
  z <- z348()
  e <- z$est
  par <- unname(z$fit$fit$opt$par)
  se_engine <- seq_along(par) / 100
  length_grid <- z$fit$data$len_mid
  age_grid <- seq_len(z$fit$data$n_age) * 0.25
  expected <- t(vapply(seq_len(nrow(e)), function(i) {
    out <- spec348_natural(e$parameter[i], par[i], 0.25, e$slot[i],
      if (identical(e$quantity[i], "selectivity_age")) age_grid else length_grid)
    c(out[1], out[2] * se_engine[i])
  }, numeric(2)))
  expect_equal(e$estimate, expected[, 1], tolerance = 1e-10)
  expect_equal(e$se, expected[, 2], tolerance = 1e-10)
  direct <- e$parameter %in% c("recruitment_deviation", "initial_deviation", "index_creep")
  expect_true(all(e$se_method[direct] == "direct"))
  expect_true(all(e$se_method[!direct] == "delta"))
  expect_true(all(e$effect == "fixed"))
  expect_true(all(is.na(e$shared)))
})

test_that("at the configured start the estimates are the table's own values", {
  z <- z348()
  fit <- spec348_attach(z$obj)
  e <- opal_estimates(fit, sdreport = FALSE)
  init <- z$cfg$parameters$init[match(spec348_key(e), spec348_key(z$cfg$parameters))]
  expect_equal(e$estimate, init, tolerance = 1e-9)
})

test_that("sdreport = FALSE gives the same rows without standard errors", {
  z <- z348()
  e <- opal_estimates(z$fit, sdreport = FALSE)
  expect_true(all(is.na(e$se)))
  expect_true(all(is.na(e$se_method)))
  same <- setdiff(spec348_columns, c("se", "se_method", "at_bound"))
  expect_identical(e[same], z$est[same])
})

test_that("cessation growth: rates per year, growth_t50 in years and direct", {
  cfg <- spec348_quiet(form(spec348_config(), "growth", form = "cessation"))
  fit <- spec348_attach(spec348_obj(cfg))
  e <- opal_estimates(fit, sdreport = spec348_sdreport(fit))
  par <- fit$fit$opt$par
  k <- match(c("t50_gc", "log_k_gc", "log_rmax", "log_L0"), names(par))
  rows <- e[match(c("growth_t50", "growth_k_cessation", "growth_rmax", "growth_L0"),
                  e$parameter), ]
  expect_identical(rows$unit, c("yr", "1/yr", "cm/yr", "cm"))
  expect_identical(rows$se_method, c("direct", "delta", "delta", "delta"))
  p <- unname(par)[k]
  natural <- c(p[1] * 0.25, exp(p[2]) / 0.25, exp(p[3]) / 0.25, exp(p[4]))
  expect_equal(rows$estimate, natural, tolerance = 1e-10)
  expect_equal(rows$se, c(0.25, natural[2:4]) * k / 100, tolerance = 1e-10)
})

test_that("a deviation row's year and step_in_year can be given back to the verbs", {
  # A model year that starts in July: year is the model year, as `years =` takes it.
  data <- spec348_data()
  bio <- biology(natural_mortality = 0.4, growth = c(Linf = 100, k = 0.4, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 55, length_95 = 75),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  for (month in c(1L, 7L)) {
    cfg <- spec348_quiet(opal_config(data, dt = 0.25, catch_method = "harvest_rate",
                                     biology = bio, year_start_month = month))
    e <- opal_estimates(spec348_attach(spec348_obj(cfg)), sdreport = FALSE)
    dev <- e[e$parameter == "recruitment_deviation", ]
    row <- dev[6L, ]
    new <- spec348_quiet(parameter_values(cfg, "recruitment_deviation", years = row$year,
                                          step_in_year = row$step_in_year, init = 0.5))
    p <- new$parameters[new$parameters$parameter == "recruitment_deviation", ]
    expect_identical(p$index[p$init == 0.5], row$index, info = paste("month", month))
    expect_identical(row$label, sprintf("recruitment_deviation[%d, step %d]",
                                        as.integer(row$year), as.integer(row$step_in_year)))
  }
})

test_that("B0 has no unit when spawning output is not mature biomass", {
  given <- list(fecundity = list(fecundity = 1000, maturity = c(length_50 = 55, length_95 = 75)),
                spawning_potential = list(spawning_potential = 1))
  for (name in names(given)) {
    bio <- do.call(biology, c(list(natural_mortality = 0.4,
                                   growth = c(Linf = 100, k = 0.4, t0 = 0),
                                   growth_cv = c(0.1, 0.1),
                                   length_weight = c(a = 1e-5, b = 3), steepness = 0.8),
                              given[[name]]))
    cfg <- spec348_quiet(opal_config(spec348_data(), dt = 0.25, catch_method = "harvest_rate",
                                     biology = bio))
    fit <- spec348_attach(spec348_obj(cfg))
    e <- opal_estimates(fit, sdreport = FALSE)
    b0 <- e[e$parameter == "B0", ]
    expect_identical(b0$unit, NA_character_, info = name)
    expect_equal(b0$estimate, exp(fit$fit$opt$par[["log_B0"]]), info = name)
  }
})
