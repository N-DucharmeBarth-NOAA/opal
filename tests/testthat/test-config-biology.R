# biology() and the data-driven defaults of opal_config() (#246) ------------------------

# A small stock: annual steps, one longline fleet with catch, an index and
# length compositions, and one survey fleet with an index only.
bio_data <- function(comps = TRUE) {
  years <- 2001:2010
  lengths <- seq(20, 180, by = 5)
  comp <- if (comps) {
    do.call(rbind, lapply(years, function(y) {
      count <- round(1000 * stats::dnorm(lengths + 2.5, 110, 20))
      data.frame(fleet = "longline", type = "length", year = y, bin_lower = lengths,
                 bin_upper = lengths + 5, count = count)
    }))
  }
  opal_data(
    fleets = data.frame(fleet = c("longline", "survey"), type = c("fishery", "survey"),
                        units = c("t", NA)),
    catch = data.frame(fleet = "longline", year = years,
                       value = seq(1000, 3000, length.out = 10), units = "t"),
    indices = data.frame(index = c(rep("ll_cpue", 10), rep("survey", 10)),
                         fleet = rep(c("longline", "survey"), each = 10),
                         year = rep(years, 2), value = rep(seq(1.5, 0.8, length.out = 10), 2),
                         sd_log = 0.2),
    compositions = comp)
}

bio_inputs <- function(...) {
  args <- list(natural_mortality = 0.4,
               growth = c(L1 = 30, L2 = 160, k = 0.3, A1 = 1, A2 = 10),
               growth_cv = c(0.15, 0.08),
               maturity = c(length_50 = 100, length_95 = 120),
               length_weight = c(a = 2e-5, b = 3),
               steepness = 0.8, n_age = 12)
  extra <- list(...)
  args[names(extra)] <- extra
  do.call(biology, args)
}

config_quiet <- function(data = bio_data(), ...) {
  suppressMessages(opal_config(data, dt = 1, catch_method = "harvest_rate", ...))
}

rows_of <- function(cfg, parameter) {
  p <- cfg$parameters
  p[p$parameter == parameter, , drop = FALSE]
}

test_that("biology() validates its inputs and names the missing ones", {
  expect_error(biology(natural_mortality = 0.2, growth = c(L1 = 1, L2 = 2, k = 1, A1 = 1, A2 = 2)),
               class = "opal_config_biology_missing")
  e <- tryCatch(biology(natural_mortality = 0.2), error = identity)
  expect_match(conditionMessage(e), "'growth', 'growth_cv', 'maturity', 'length_weight' and 'steepness'")
  expect_error(bio_inputs(growth = c(L1 = 30, L2 = 20, k = 0.3, A1 = 1, A2 = 10)),
               class = "opal_config_biology")
  expect_error(bio_inputs(growth = c(Linf = 100, k = -1, t0 = 0)), class = "opal_config_biology")
  expect_error(bio_inputs(steepness = 1.2), class = "opal_config_biology")
  expect_error(bio_inputs(maturity = 1.5), class = "opal_config_biology")
  expect_error(bio_inputs(natural_mortality = rep(0.2, 5)), class = "opal_config_biology")
  expect_error(bio_inputs(growth_form = "gompertz"), class = "opal_config_biology")
  expect_error(bio_inputs(growth = c(L1 = 30, L2 = 160, k = 0.3, A1 = 1, A2 = 10, b = 2)),
               class = "opal_config_biology")
  expect_error(bio_inputs(maturity = data.frame(size = 1, value = 1)),
               class = "opal_config_biology")
  bio <- bio_inputs()
  expect_s3_class(bio, "opal_biology")
  expect_output(print(bio), "logistic in length")
  expect_error(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate", biology = list()),
               class = "opal_config_argument")
})

test_that("opal_config(biology = ) writes the biology rows, versions and n_age", {
  cfg <- config_quiet(biology = bio_inputs())
  expect_identical(.opal_setting(cfg, "n_age"), 12L)
  v <- cfg$versions[cfg$versions$version == "base", ]
  expect_identical(v$quantity, c("growth", "growth_variability", "natural_mortality", "maturity",
                                 "fecundity", "sex_ratio", "length_weight"))
  expect_identical(v$form, c("von_bertalanffy", "cv", "vector", "vector", "vector", "vector",
                             "power"))
  expect_identical(v$basis, c(NA, NA, "age", "length", "length", "age", NA))
  vm <- cfg$version_map[cfg$version_map$version == "base", ]
  expect_true(all(is.na(vm$target) & is.na(vm$step) & vm$group == "all"))
  expect_identical(rows_of(cfg, "natural_mortality")$init, rep(0.4, 12))
  expect_identical(rows_of(cfg, "natural_mortality")$index, 1:12)
  expect_identical(rows_of(cfg, "growth_k")$init, 0.3)
  expect_identical(rows_of(cfg, "growth_cv_2")$init, 0.08)
  mids <- .opal_grid_mids(cfg)
  # The default fecundity has no value in the table: opal_setup() calculates it (#435).
  expect_identical(rows_of(cfg, "fecundity")$init, rep(NA_real_, length(mids)))
  expect_equal(rows_of(.opal_fill_default_fecundity(cfg), "fecundity")$init, 2e-5 * mids^3)
  expect_identical(rows_of(cfg, "fecundity")$origin, rep("default", length(mids)))
  mat <- rows_of(cfg, "maturity")$init
  expect_equal(mat[which.min(abs(mids - 100))], 0.5, tolerance = 0.2)
  expect_identical(rows_of(cfg, "sex_ratio")$init, rep(1, 12))
  sr <- cfg$parameters[cfg$parameters$quantity == "stock_recruit", ]
  expect_identical(sr$parameter, c("B0", "steepness", "sigma_r"))
  expect_identical(sr$version, rep("stock", 3))
  expect_identical(sr$estimate, c(TRUE, FALSE, FALSE))
  expect_identical(sr$init[2:3], c(0.8, 0.6))
  expect_identical(sr$origin, c("data", "user", "user"))
  # The tables pass the structure check and round-trip.
  expect_identical(opal_config(cfg), cfg)
  expect_silent(.opal_check_structure(cfg))
})

test_that("biology vectors take numbers, vectors at age and tables at age or length", {
  cfg <- config_quiet(biology = bio_inputs(
    natural_mortality = data.frame(age = c(1, 12), value = c(0.6, 0.3)),
    maturity = c(age_50 = 4, age_95 = 6),
    fecundity = seq(0, 11, length.out = 12),
    sex_ratio = 0.5))
  m <- rows_of(cfg, "natural_mortality")$init
  expect_equal(m, stats::approx(c(1, 12), c(0.6, 0.3), xout = 1:12)$y)
  expect_equal(rows_of(cfg, "maturity")$init[4], 0.5)
  expect_identical(rows_of(cfg, "fecundity")$origin, rep("user", 12))
  expect_identical(rows_of(cfg, "sex_ratio")$init, rep(0.5, 12))
  v <- cfg$versions
  expect_identical(v$basis[v$quantity == "maturity"], "age")
  # Values at lengths are interpolated to the model bins' midpoints.
  cfg <- config_quiet(biology = bio_inputs(
    maturity = data.frame(length = c(50, 150), value = c(0, 1))))
  mids <- .opal_grid_mids(cfg)
  expect_equal(rows_of(cfg, "maturity")$init, pmin(pmax((mids - 50) / 100, 0), 1))
  # A vector at age sets n_age.
  bio <- bio_inputs(natural_mortality = rep(0.3, 8), n_age = NULL)
  expect_identical(.opal_setting(config_quiet(biology = bio), "n_age"), 8L)
})

test_that("n_age, the grid and the fecundity default are said by config_biology_default", {
  bio <- bio_inputs(n_age = NULL)
  expect_message(cfg <- opal_config(bio_data(comps = FALSE), dt = 1,
                                    catch_method = "harvest_rate", biology = bio),
                 class = "opal_config_biology_default")
  # log(100) / 0.4 = 11.5 years: classes 1-12.
  expect_identical(.opal_setting(cfg, "n_age"), 12L)
  # Grid from growth: 0 to 3 SDs above the oldest class's length, at most 60 bins.
  curve <- .opal_config_growth_curve(cfg)
  top <- max(curve) * (1 + 3 * 0.08)
  width <- .opal_setting(cfg, "length_bin_width")
  expect_identical(.opal_setting(cfg, "length_bin_start"), 0)
  expect_true(width %in% c(1, 2, 5, 10))
  expect_lte(.opal_setting(cfg, "length_bin_count"), 60L)
  expect_gte(width * .opal_setting(cfg, "length_bin_count"), top)
  m <- tryCatch(opal_config(bio_data(comps = FALSE), dt = 1, catch_method = "harvest_rate",
                            biology = bio),
                opal_config_biology_default = function(m) conditionMessage(m))
  expect_match(m, "n_age 12")
  expect_match(m, "length bins 0-")
  expect_match(m, "fecundity as weight at length")
  expect_match(m, "sex ratio 1")
})

test_that("growth from Linf, k and t0 is read at the first and last age classes", {
  cfg <- config_quiet(biology = bio_inputs(growth = c(Linf = 180, k = 0.3, t0 = -0.5)))
  vb <- function(a) 180 * (1 - exp(-0.3 * (a + 0.5)))
  expect_equal(rows_of(cfg, "growth_L1")$init, vb(1))
  expect_equal(rows_of(cfg, "growth_L2")$init, vb(12))
  expect_identical(rows_of(cfg, "growth_ref_age_2")$init, 12)
  expect_equal(.opal_config_growth_curve(cfg), vb(1:12))
  bio <- bio_inputs(growth = c(Linf = 180, k = 0.3, t0 = 2))
  expect_error(config_quiet(biology = bio), class = "opal_config_biology")
})

test_that("growth SDs are the CVs times the curve's lengths at A1 and A2 (M1)", {
  expect_message(cfg <- opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                    biology = bio_inputs(growth_variability = "sd")),
                 "growth SDs", class = "opal_config_biology_default")
  expect_equal(rows_of(cfg, "growth_sd_1")$init, 0.15 * 30)
  expect_equal(rows_of(cfg, "growth_sd_2")$init, 0.08 * 160)
  # Under cessation, the cessation curve's lengths.
  cfg <- config_quiet(biology = bio_inputs(growth_variability = "sd", growth_form = "cessation"))
  curve <- .opal_config_growth_curve(cfg)
  expect_equal(rows_of(cfg, "growth_sd_1")$init, 0.15 * curve[1])
  expect_equal(rows_of(cfg, "growth_sd_2")$init, 0.08 * curve[10])
})

test_that("cessation growth starts near the von Bertalanffy curve of the inputs (M2)", {
  expect_message(cfg <- opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                    biology = bio_inputs(growth_form = "cessation")),
                 "cessation growth started", class = "opal_config_biology_default")
  g <- cfg$parameters[cfg$parameters$quantity == "growth", ]
  expect_identical(g$parameter, c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                                  "growth_ref_age_2", "growth_L0", "growth_rmax",
                                  "growth_k_cessation", "growth_t50"))
  expect_identical(g$estimate, rep(c(FALSE, TRUE), c(5, 4)))
  cess <- .opal_config_growth_curve(cfg)
  vb <- get_growth(12, 1, 10, 30, 160, log(0.3))
  # Within 0.5% of L1 and L2 at A1 and A2, and 15% at every age class.
  expect_lt(max(abs(cess[c(1, 10)] / vb[c(1, 10)] - 1)), 0.005)
  expect_lt(max(abs(cess / vb - 1)), 0.15)
  # 0.2.0's start (get_parameters()) is far below L2 at A2.
  old <- get_growth(12, 1, 10, growth_model = "cessation", L0 = 30,
                    log_rmax = log((160 - 30) / 9), log_k_gc = 0, t50 = 6.5)
  expect_gt(abs(old[10] / 160 - 1), 0.1)
  # A curve below 0 at a young age class is rejected.
  expect_error(config_quiet(biology = bio_inputs(growth = c(L1 = 5, L2 = 160, k = 0.3,
                                                            A1 = 3, A2 = 10))),
               class = "opal_config_biology")
  # Reference ages off the age classes are rejected for cessation.
  bio <- bio_inputs(growth = c(L1 = 30, L2 = 160, k = 0.3, A1 = 1.5, A2 = 10),
                    growth_form = "cessation")
  expect_error(config_quiet(biology = bio), class = "opal_config_biology")
  # form() under the default preset uses the same rule.
  cfg <- config_quiet(biology = bio_inputs())
  cfg <- suppressMessages(form(cfg, "growth", form = "cessation"))
  expect_lt(max(abs(.opal_config_growth_curve(cfg)[c(1, 10)] / vb[c(1, 10)] - 1)), 0.005)
})

test_that("selectivity starts from the fleets' compositions (config_default_derived)", {
  m <- tryCatch(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate"),
                opal_config_default_derived = function(m) conditionMessage(m))
  expect_match(m, "length bins")
  msgs <- character()
  cfg <- withCallingHandlers(
    opal_config(bio_data(), dt = 1, catch_method = "harvest_rate"),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  derived <- grep("selectivity of", msgs, value = TRUE)
  expect_length(derived, 1L)
  expect_match(derived, "selectivity of 'longline' from its compositions")
  expect_match(derived, "selectivity of 'survey', without compositions of its own")
  s <- rows_of(cfg, "selectivity")
  expect_identical(s$version, rep(c("longline", "survey"), each = 6))
  expect_identical(s$origin, rep("data", 12))
  # Logistic: 50% at the lower half-mode length, 95% at the mode.
  mids <- .opal_grid_mids(cfg)
  shape <- .opal_composition_shape(.opal_composition_density(cfg, "longline"), mids)
  # In natural units (5.12a): l50 at the lower half-mode length, l95_minus_l50 up to the mode.
  expect_equal(s$init[1], shape$left)
  expect_equal(s$init[2], shape$peak - shape$left)
  expect_identical(s$transform[1:2], c("none", "log"))
  expect_true(shape$peak %in% c(107.5, 112.5))
  # Without compositions: the form's fixed defaults, origin "default".
  cfg <- config_quiet(bio_data(comps = FALSE))
  s <- rows_of(cfg, "selectivity")
  # Without a length grid there are no natural units to write (5.12a, B1).
  expect_identical(nrow(s), 0L)
})

test_that("form() starts double normal and double Richards from the compositions", {
  cfg <- config_quiet(biology = bio_inputs())
  mids <- .opal_grid_mids(cfg)
  shape <- .opal_composition_shape(.opal_composition_density(cfg, "longline"), mids)
  dn <- suppressMessages(form(cfg, "selectivity_length", "longline", "double_normal"))
  s <- rows_of(dn, "selectivity")
  s <- s[s$version == "longline", ]
  expect_identical(s$origin, rep("user", 6))
  sel <- sel_double_normal(mids, sel_engine(dn, s))
  expect_equal(mids[which.max(sel)], shape$peak)
  expect_equal(s$init[1], shape$peak)
  expect_equal(stats::approx(mids, sel, xout = shape$left)$y, 0.5, tolerance = 0.02)
  expect_identical(s$prior, c("normal", "logitnormal", "lognormal", "lognormal", "logitnormal",
                              "logitnormal"))
  expect_identical(s$prior_par1, s$init)
  dr <- suppressMessages(form(cfg, "selectivity_length", "longline", "double_richards"))
  s <- rows_of(dr, "selectivity")
  s <- s[s$version == "longline", ]
  sel <- sel_double_richards(mids, sel_engine(dr, s))
  expect_equal(stats::approx(mids, sel, xout = shape$left)$y, 0.5, tolerance = 0.02)
  expect_equal(stats::approx(mids, sel, xout = shape$right)$y, 0.5, tolerance = 0.05)
  # Age selectivity: the lengths read as ages through the growth curve.
  ag <- suppressMessages(form(cfg, "selectivity_age", "longline", "logistic"))
  s <- rows_of(ag, "selectivity")
  s <- s[s$quantity == "selectivity_age", ]
  ages <- 1:12
  sel <- sel_logistic(ages, sel_engine(ag, s))
  a50 <- stats::approx(.opal_config_growth_curve(cfg), ages, xout = shape$left)$y
  expect_equal(stats::approx(ages, sel, xout = a50)$y, 0.5, tolerance = 0.1)
})

test_that("weight compositions are read as lengths through length-weight", {
  d <- bio_data()
  comps <- d$compositions
  w <- comps
  w$fleet <- "survey"
  w$type <- "weight"
  w$bin_lower <- 2e-5 * comps$bin_lower^3
  w$bin_upper <- 2e-5 * comps$bin_upper^3
  d2 <- opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices,
                  compositions = rbind(comps, w))
  cfg <- config_quiet(d2, biology = bio_inputs())
  s <- rows_of(cfg, "selectivity")
  expect_equal(s$init[s$version == "survey"], s$init[s$version == "longline"], tolerance = 0.05)
})

test_that("B0 is the spawning output of an unfished biomass of 20 times the largest catch", {
  expect_message(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                             biology = bio_inputs()),
                 "B0 .* times the largest annual catch, 3000 t in 2010",
                 class = "opal_config_default_derived")
  cfg <- config_quiet(biology = bio_inputs())
  pr <- .opal_per_recruit(cfg)
  b0 <- rows_of(cfg, "B0")$init
  # Unfished total biomass R0 x biomass per recruit = 20 x 3000 t.
  expect_equal(b0 / pr$spawning * pr$biomass, 60000)
  # Per recruit by hand: numbers from M with a plus group.
  n <- exp(-0.4 * (0:11))
  n[12] <- n[12] / (1 - exp(-0.4))
  expect_equal(pr$numbers, sum(n))
  # Catch in numbers is weighed at the unfished mean weight.
  d <- bio_data()
  d$catch$units <- "1000s"
  d$fleets$units[1] <- "1000s"
  cfg2 <- config_quiet(opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices,
                                 compositions = d$compositions), biology = bio_inputs())
  expect_equal(rows_of(cfg2, "B0")$init, b0 * pr$biomass / pr$numbers)
  # Quarterly steps: the model year's catch is summed over its steps.
  cfgq <- suppressMessages(opal_config(bio_data(), dt = 0.25, catch_method = "harvest_rate",
                                       biology = bio_inputs(n_age = 48, growth = c(
                                         L1 = 50, L2 = 160, k = 0.3, A1 = 1, A2 = 10))))
  prq <- .opal_per_recruit(cfgq)
  expect_equal(rows_of(cfgq, "B0")$init / prq$spawning * prq$biomass, 60000)
})

test_that("the default preset writes 0.2.0's priors centred on the starts (U5)", {
  expect_message(cfg <- opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                    biology = bio_inputs()),
                 class = "opal_config_default_priors")
  p <- cfg$parameters
  check <- function(parameter, type, sd) {
    r <- p[p$parameter == parameter, ]
    expect_identical(r$prior, rep(type, nrow(r)), info = parameter)
    expect_identical(r$prior_par1, r$init, info = parameter)
    expect_identical(r$prior_par2, rep(sd, nrow(r)), info = parameter)
  }
  check("B0", "lognormal", 1)
  check("catchability", "lognormal", 1.5)
  # Selectivity: a prior per slot kind in natural units, centred on the start
  # (CONFIG-SPEC 5.12a): SD 2 grid SDs on a location, 2 of the log on a width or
  # shape (1 on the double normal's), 2 on the logit of a probability.
  s <- p[p$parameter == "selectivity", ]
  expect_true(all(s$prior %in% c("normal", "lognormal", "logitnormal")))
  expect_identical(s$prior_par1, s$init)
  expect_true(all(s$prior_par2[s$prior == "lognormal"] %in% c(1, 2)))
  expect_equal(s$prior_par2[s$prior == "normal" & s$index == 1L],
               rep(2 * stats::sd(.opal_grid_mids(cfg)), sum(s$prior == "normal" & s$index == 1L)))
  check("growth_L1", "lognormal", 0.1)
  check("growth_L2", "lognormal", 0.2)
  check("growth_k", "lognormal", 0.3)
  check("growth_cv_1", "lognormal", 0.3)
  expect_true(all(p$prior[p$parameter %in% c("steepness", "sigma_r", "natural_mortality",
                                             "recruitment_deviation")] == "none"))
  # The engine priors are 0.2.0's on the estimation scale (normal on log B0, SD 1).
  b0 <- p[p$parameter == "B0", ]
  e <- .opal_prior_to_engine(b0$prior, b0$prior_par1, b0$prior_par2, "B0", 1)
  expect_identical(e, list(type = "normal", par1 = log(b0$init), par2 = 1))
  # growth_t50: normal SD 2 steps in years.
  cfg <- suppressMessages(opal_config(bio_data(), dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio_inputs(growth_form = "cessation", n_age = 48,
                                                           growth = c(L1 = 50, L2 = 160, k = 0.3,
                                                                      A1 = 1, A2 = 10))))
  t50 <- rows_of(cfg, "growth_t50")
  expect_identical(t50$prior_par2, 0.5)
  # The legacy preset writes none.
  leg <- suppressMessages(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                      preset = "legacy", biology = bio_inputs()))
  expect_true(all(leg$parameters$prior == "none"))
  # priors() changes them as any other row.
  cfg <- suppressMessages(priors(cfg, "B0", prior = "none"))
  expect_identical(rows_of(cfg, "B0")$prior, "none")
})

test_that("a configuration without biology writes selectivity and catchability rows only", {
  cfg <- config_quiet()
  p <- cfg$parameters
  expect_false(any(p$quantity %in% c("growth", "stock_recruit", "natural_mortality")))
  expect_null(.opal_setting(cfg, "n_age"))
  expect_identical(unique(p$quantity),
                   c("selectivity_length", "catchability", "index_observation",
                     "composition_dispersion", "recruitment_deviation"))
})

test_that("catchability starts at the index's scale, with bounds scaled by it", {
  d <- bio_data()
  idx <- d$indices
  idx$value[idx$index == "ll_cpue"] <- idx$value[idx$index == "ll_cpue"] * 5e4
  d <- opal_data(fleets = d$fleets, catch = d$catch, indices = idx,
                 compositions = d$compositions)
  expect_message(cfg <- opal_config(d, dt = 1, catch_method = "harvest_rate"),
                 "catchability ll_cpue", class = "opal_config_default_derived")
  q <- rows_of(cfg, "catchability")
  g <- c(exp(mean(log(idx$value[idx$index == "ll_cpue"]))),
         exp(mean(log(idx$value[idx$index == "survey"]))))
  expect_equal(q$init, g)
  expect_equal(q$lower, 0.001 * g)
  expect_equal(q$upper, 10 * g)
  expect_identical(q$origin, c("data", "data"))
  # The prior is centred on the start.
  expect_identical(q$prior_par1, q$init)
  # form() writes the same start.
  cq <- suppressMessages(form(cfg, "catchability", "ll_cpue", "analytic"))
  cq <- suppressMessages(form(cq, "catchability", "ll_cpue", "estimated"))
  expect_equal(rows_of(cq, "catchability")$init[rows_of(cq, "catchability")$version == "ll_cpue"],
               g[1])
})

# Review fixes (#246 pre-PR review, 2026-12-15) ------------------------------------------

test_that("the legacy preset gives the rows written as defaults origin 'preset' (S1)", {
  leg <- suppressMessages(opal_config(bio_data(comps = FALSE), dt = 1,
                                      catch_method = "harvest_rate", preset = "legacy",
                                      biology = bio_inputs()))
  expect_false(any(leg$parameters$origin == "default"))
  expect_false(any(leg$likelihood$origin == "default"))
  s <- rows_of(leg, "selectivity")
  expect_identical(unique(s$origin), "preset")
  expect_identical(rows_of(leg, "fecundity")$origin[1], "preset")
  expect_identical(rows_of(leg, "B0")$origin, "data")
  expect_identical(rows_of(leg, "growth_L1")$origin, "user")
  # The legacy preset keeps the multinomial, without dispersion rows.
  comp <- leg$likelihood$component %in% c("length_composition", "weight_composition")
  leg2 <- suppressMessages(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                       preset = "legacy"))
  comp <- leg2$likelihood$component == "length_composition"
  expect_identical(leg2$likelihood$distribution[comp], "multinomial")
  expect_false(any(leg2$parameters$quantity == "composition_dispersion"))
})

test_that("form() on growth keeps a prior the user removed (S2)", {
  cfg <- config_quiet(biology = bio_inputs())
  cfg <- suppressMessages(priors(cfg, "growth_L1", prior = "none"))
  out <- suppressMessages(form(cfg, "growth", form = "richards"))
  expect_identical(rows_of(out, "growth_L1")$prior, "none")
  # The new row gets the default prior.
  expect_identical(rows_of(out, "growth_richards_b")$prior, "normal")
  expect_identical(rows_of(out, "growth_richards_b")$prior_par2, 0.5)
})

test_that("B0 without positive catch is not derived, and a message says so (S3)", {
  d <- bio_data()
  d$catch$value <- 0
  d <- opal_data(fleets = d$fleets, catch = d$catch, indices = d$indices,
                 compositions = d$compositions)
  expect_message(cfg <- opal_config(d, dt = 1, catch_method = "harvest_rate",
                                    biology = bio_inputs()),
                 "no positive catch", class = "opal_config_b0_not_derived")
  b0 <- rows_of(cfg, "B0")
  expect_identical(b0$init, 1)
  expect_identical(b0$origin, "default")
  expect_identical(b0$prior, "none")
  # A spawning output of 0 per recruit (no maturity) is said too.
  bio <- bio_inputs(maturity = 0)
  expect_message(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate", biology = bio),
                 "per recruit", class = "opal_config_b0_not_derived")
  # The derived B0 names the multiple and its calibration (DQ4).
  expect_message(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                             biology = bio_inputs()),
                 "20 times the largest annual catch, 3000 t in 2010, a multiple calibrated",
                 class = "opal_config_default_derived")
})

test_that("the default preset uses the Dirichlet-multinomial for compositions", {
  expect_message(cfg <- opal_config(bio_data(), dt = 1, catch_method = "harvest_rate"),
                 "opal_data_weights", class = "opal_config_default_likelihood")
  lk <- cfg$likelihood
  expect_identical(lk$distribution[lk$component == "length_composition"],
                   "dirichlet_multinomial")
  th <- rows_of(cfg, "length_comp_theta")
  expect_identical(th$target, "longline")
  expect_identical(th$init, 1)
  expect_true(th$estimate)
  expect_identical(th$origin, "default")
  expect_identical(c(th$prior, th$prior_par1, th$prior_par2), c("lognormal", "1", "2"))
  # The engine prior is 0.2.0's normal(0, 2) on log theta.
  e <- .opal_prior_to_engine(th$prior, th$prior_par1, th$prior_par2, "length_comp_theta", 1)
  expect_identical(e, list(type = "normal", par1 = 0, par2 = 2))
  # weights() back to the multinomial removes the row; to DM adds it with the prior.
  mn <- suppressMessages(weights(cfg, "length_composition", distribution = "multinomial"))
  expect_false(any(mn$parameters$parameter == "length_comp_theta"))
  dm <- suppressMessages(weights(mn, "length_composition",
                                 distribution = "dirichlet_multinomial"))
  th <- rows_of(dm, "length_comp_theta")
  expect_identical(c(th$prior, th$prior_par2), c("lognormal", "2"))
  expect_true(th$estimate)
})

test_that("opal_data_weights() reports each data set's weight in a fit", {
  expect_error(opal_data_weights(list()), class = "opal_weights_fit")
  inputs <- opal_example_inputs("Dirichlet-multinomial")
  map <- inputs$map
  map$log_lf_tau <- NULL
  obj <- opal_obj(inputs$data, inputs$parameters, map)
  fit <- suppressWarnings(suppressMessages(opal_fit(obj, newton_steps = 2L, check = FALSE)))
  w <- opal_data_weights(fit)
  expect_s3_class(w, "opal_data_weights")
  expect_equal(sum(w$nll), fit$fit$opt$objective, tolerance = 1e-8)
  expect_equal(sum(w$share), 1, tolerance = 1e-10)
  lf <- w[w$component == "length_composition", ]
  expect_identical(lf$target, c("fleet_1", "fleet_2"))
  expect_identical(unique(lf$distribution), "dirichlet_multinomial")
  theta <- exp(opal_rtmb(fit)$env$parList(fit$fit$opt$par)$log_lf_tau)
  expect_equal(lf$theta, theta)
  expect_equal(lf$effective_n, 120 * (1 + theta) / (120 + theta))
  expect_identical(lf$input_n, c(120, 120))
  expect_true(all(w$sd_log[w$component == "index"] > 0))
  expect_output(print(w), "Data weights")
})

# Second review (#246, 2026-12-15) ------------------------------------------------------

fit_example <- function(family = "Dirichlet-multinomial", edit = function(x) x) {
  inputs <- edit(opal_example_inputs(family))
  map <- inputs$map
  map$log_lf_tau <- NULL
  obj <- opal_obj(inputs$data, inputs$parameters, map)
  suppressWarnings(suppressMessages(opal_fit(obj, newton_steps = 2L, check = FALSE)))
}

test_that("opal_data_weights() sums the weighted terms, initial recruitment included (S1)", {
  fit <- fit_example(edit = function(x) {
    x$parameters$init_rdev_a <- rep(0, x$data$n_age)
    x$data$lambdas <- list(rec = 2, prior = 0.5)
    x
  })
  w <- opal_data_weights(fit)
  expect_equal(sum(w$nll), fit$fit$opt$objective, tolerance = 1e-10)
  expect_equal(attr(w, "objective"), fit$fit$opt$objective, tolerance = 1e-10)
  expect_identical(w$component[is.na(w$target)],
                   c("recruitment", "initial_recruitment", "prior", "penalty"))
  rep <- opal_rtmb(fit)$report(fit$fit$opt$par)
  expect_equal(w$nll[w$component == "initial_recruitment"], rep$lp_init_rec_w)
  expect_equal(w$nll[w$component == "recruitment"], rep$lp_rec_w)
  expect_equal(w$nll[w$component == "prior"], rep$lp_prior_w)
})

test_that("opal_data_weights() counts only the samples the likelihood uses (N4) and reads the Dirichlet's effective n (N2)", {
  fit <- fit_example(edit = function(x) {
    x$data$removal_switch_f <- c(0L, 1L)
    x
  })
  w <- opal_data_weights(fit)
  expect_identical(w$target[w$component == "length_composition"], "fleet_1")
  fit <- fit_example("Dirichlet")
  w <- opal_data_weights(fit)
  lf <- w[w$component == "length_composition", ]
  expect_identical(unique(lf$distribution), "dirichlet")
  expect_equal(lf$effective_n, 120 * lf$theta + 1)
})

test_that("the dispersion at-bound flag reads the fit's bounds by position (N1; review 3 S1)", {
  # Real fits with log theta pushed onto an upper bound of -0.5: one active
  # element (named without [k]), one level shared by both fleets, and two
  # active elements.
  fit_bound <- function(map_tau) {
    inputs <- opal_example_inputs("Dirichlet-multinomial")
    map <- inputs$map
    map$log_lf_tau <- map_tau
    inputs$parameters$log_lf_tau <- rep(-1, length(inputs$parameters$log_lf_tau))
    b <- suppressMessages(opal_build(opal_obj(inputs$data, inputs$parameters, map)))$bounds
    i <- grep("^log_lf_tau", names(b$upper))
    b$upper[i] <- -0.5
    obj <- opal_obj(inputs$data, inputs$parameters, map, bounds = b)
    suppressWarnings(suppressMessages(opal_fit(obj, newton_steps = 0L, check = FALSE)))
  }
  flags <- function(fit) {
    w <- opal_data_weights(fit)
    w$theta_at_bound[w$component == "length_composition"]
  }
  one <- fit_bound(factor(c(1, NA)))
  expect_identical(sum(names(one$fit$opt$par) == "log_lf_tau"), 1L)
  expect_identical(flags(one), c(TRUE, FALSE))
  expect_identical(flags(fit_bound(factor(c(1, 1)))), c(TRUE, TRUE))
  expect_identical(flags(fit_bound(NULL)), c(TRUE, TRUE))
})

test_that("opal_data_weights() prints a column subset and checks its total (review 3 N1, N2)", {
  w <- opal_data_weights(fit_example())
  sub <- w[w$component == "length_composition", c("target", "theta")]
  expect_output(print(sub), "fleet_1")
  # The total is checked against the objective (a term unknown to the
  # diagnostic would make the shares wrong).
  expect_equal(attr(w, "objective"), sum(w$nll))
})

test_that("weights() writes the Dirichlet-multinomial dispersion as opal_config() does, per preset (S2)", {
  cfg <- config_quiet()
  default_row <- rows_of(cfg, "length_comp_theta")
  mn <- suppressMessages(weights(cfg, "length_composition", distribution = "multinomial"))
  back <- suppressMessages(weights(mn, "length_composition",
                                   distribution = "dirichlet_multinomial"))
  row <- rows_of(back, "length_comp_theta")
  columns <- setdiff(names(row), "origin")
  expect_identical(`row.names<-`(row[columns], NULL), `row.names<-`(default_row[columns], NULL))
  expect_true(row$estimate)
  expect_identical(row$origin, "user")
  # Dirichlet: estimated with the prior too (one rule, project lead 2026-12-15).
  dir <- rows_of(suppressMessages(weights(mn, "length_composition", distribution = "dirichlet")),
                 "length_comp_theta")
  expect_true(dir$estimate)
  expect_identical(dir$prior, "lognormal")
  # multinomial -> dirichlet -> dirichlet_multinomial: estimated again (review 3 S2).
  via <- suppressMessages(weights(weights(mn, "length_composition", distribution = "dirichlet"),
                                  "length_composition", distribution = "dirichlet_multinomial"))
  expect_true(rows_of(via, "length_comp_theta")$estimate)
  # opal_config() -> dirichlet: the existing row is kept (estimated).
  d2 <- rows_of(suppressMessages(weights(cfg, "length_composition", distribution = "dirichlet")),
                "length_comp_theta")
  expect_true(d2$estimate)
  expect_identical(d2$origin, "default")
  # A user's estimate edit survives weights() with the same distribution
  # (review 4, S1), for both Dirichlet distributions.
  fixed <- suppressMessages(parameter_values(cfg, "length_comp_theta", init = 5,
                                             estimate = FALSE))
  again <- suppressMessages(weights(fixed, "length_composition", n_cap = 500,
                                    distribution = "dirichlet_multinomial"))
  expect_false(rows_of(again, "length_comp_theta")$estimate)
  expect_identical(rows_of(again, "length_comp_theta")$init, 5)
  dir_fixed <- suppressMessages(parameter_values(
    weights(mn, "length_composition", distribution = "dirichlet"), "length_comp_theta",
    estimate = FALSE))
  dir_again <- suppressMessages(weights(dir_fixed, "length_composition", lambda = 2,
                                        distribution = "dirichlet"))
  expect_false(rows_of(dir_again, "length_comp_theta")$estimate)
  # A prior the user removed stays removed.
  np <- suppressMessages(priors(cfg, "length_comp_theta", prior = "none"))
  np <- suppressMessages(weights(np, "length_composition", distribution = "dirichlet_multinomial"))
  expect_identical(rows_of(np, "length_comp_theta")$prior, "none")
  # Legacy preset: fixed, no prior.
  leg <- suppressMessages(opal_config(bio_data(), dt = 1, catch_method = "harvest_rate",
                                      preset = "legacy"))
  lrow <- rows_of(suppressMessages(weights(leg, "length_composition",
                                           distribution = "dirichlet_multinomial")),
                  "length_comp_theta")
  expect_false(lrow$estimate)
  expect_identical(lrow$prior, "none")
})

test_that("opal_data_weights() of a random-effect fit sums to the joint objective, not the marginal", {
  fit <- suppressWarnings(suppressMessages(opal_fit(small_opal_object(random = TRUE),
                                                    newton_steps = 0L, check = FALSE)))
  w <- opal_data_weights(fit)
  joint <- opal_rtmb(fit)$report(fit$fit$last_par_best)
  expect_equal(sum(w$nll), sum(vapply(.opal_objective_terms, function(n) sum(joint[[n]]), 1)),
               tolerance = 1e-10)
  expect_gt(abs(sum(w$nll) - fit$fit$opt$objective), 1e-3)
})

test_that("opal_data_weights() stops when its terms miss part of the objective (review 4, N1)", {
  fit <- fit_example()
  real <- opal_rtmb
  # A report without the recruitment term: the total no longer matches.
  local_mocked_bindings(opal_rtmb = function(x, ...) {
    rt <- real(x, ...)
    list(report = function(par) {
      r <- rt$report(par)
      r$lp_rec_w <- 0
      r
    }, fn = rt$fn, env = rt$env)
  })
  expect_error(opal_data_weights(fit), "do not know every term|not the objective",
               class = "opal_weights_fit")
})

# Copilot review of PR 289 ----------------------------------------------------------------

fit_adapter <- function(cfg) {
  out <- suppressMessages(.opal_adapter(cfg))
  obj <- opal_obj(out$data, out$parameters, out$map, random = out$random %||% character(),
                  bounds = out$bounds, phases = out$phases)
  suppressWarnings(suppressMessages(opal_fit(obj, newton_steps = 0L, check = FALSE)))
}

test_that("a vector at length on as many bins as age classes is refused (C1)", {
  # bio_data()'s grid has 33 bins (20-185 cm by 5). A user vector at length
  # (maturity) is refused, and the message names only it.
  e <- expect_error(config_quiet(biology = bio_inputs(n_age = 33)), "as many as the age classes",
                    class = "opal_config_biology")
  expect_match(conditionMessage(e), "'maturity' at length")
  expect_no_match(conditionMessage(e), "fecundity")
  # At age, the same n_age is fine.
  cfg <- config_quiet(biology = bio_inputs(n_age = 33, maturity = c(age_50 = 4, age_95 = 6),
                                           fecundity = 1))
  expect_identical(.opal_setting(cfg, "n_age"), 33L)
})

test_that("spawning potential without maturity or fecundity builds (C2)", {
  bio <- biology(natural_mortality = 0.4,
                 growth = c(L1 = 30, L2 = 160, k = 0.3, A1 = 1, A2 = 10), growth_cv = 0.1,
                 length_weight = c(a = 2e-5, b = 3), steepness = 0.8, n_age = 12,
                 spawning_potential = seq(0, 11, length.out = 12))
  cfg <- config_quiet(biology = bio)
  expect_identical(rows_of(cfg, "maturity")$init, rep(1, 12))
  expect_identical(rows_of(cfg, "fecundity")$init, rep(1, 12))
  expect_identical(rows_of(cfg, "maturity")$origin, rep("default", 12))
  out <- suppressMessages(.opal_adapter(cfg))
  obj <- RTMB::MakeADFun(cmb(opal_model, out$data), out$parameters, map = out$map, silent = TRUE)
  expect_true(is.finite(obj$fn(obj$par)))
})

test_that("default fecundity comes from the weight vector when length-weight is absent (C3)", {
  w <- seq(1, 60, length.out = 12)
  bio <- bio_inputs(length_weight = NULL, weight = w)
  cfg <- config_quiet(biology = bio)
  expect_identical(rows_of(.opal_fill_default_fecundity(cfg), "fecundity")$init, w)
  expect_identical(cfg$versions$basis[cfg$versions$quantity == "fecundity"], "age")
  expect_identical(rows_of(cfg, "B0")$origin, "data")
  expect_gt(rows_of(cfg, "B0")$init, 1)
})

test_that("growth SDs use L1 and L2 for non-cessation growth (C4)", {
  # A1 = 0 lies below the first age class (1 year).
  bio <- bio_inputs(growth = c(L1 = 20, L2 = 160, k = 0.3, A1 = 0, A2 = 10),
                    growth_variability = "sd")
  cfg <- config_quiet(biology = bio)
  expect_identical(rows_of(cfg, "growth_sd_1")$init, 0.15 * 20)
  expect_identical(rows_of(cfg, "growth_sd_2")$init, 0.08 * 160)
})

test_that("per recruit follows the engine's growth variability (C5)", {
  cfg <- config_quiet(biology = bio_inputs(growth_variability = "sd"))
  curve <- .opal_config_growth_curve(cfg)
  expect_equal(.opal_config_sd_at_age(cfg, curve),
               get_sd_at_age(curve, 30, 160, sd_model = "sd", log_SD1 = log(0.15 * 30),
                             log_SD2 = log(0.08 * 160), A1 = 1, A2 = 10))
  # The SD rows change the per-recruit spawning output (maturity at length).
  wider <- cfg
  i <- wider$parameters$parameter == "growth_sd_2"
  wider$parameters$init[i] <- wider$parameters$init[i] * 3
  expect_false(isTRUE(all.equal(.opal_per_recruit(wider)$spawning,
                                .opal_per_recruit(cfg)$spawning)))
})

test_that("opal_data_weights() refuses fits from the legacy constructor (C6)", {
  inputs <- opal_example_inputs("Dirichlet-multinomial")
  obj <- RTMB::MakeADFun(cmb(opal_model, inputs$data), inputs$parameters, map = inputs$map,
                         silent = TRUE)
  opt <- stats::nlminb(obj$par, obj$fn, obj$gr)
  legacy <- suppressWarnings(suppressMessages(opal_fit(inputs$data, obj, opt)))
  expect_error(opal_data_weights(legacy), "legacy constructor", class = "opal_weights_fit")
})

test_that("opal_data_weights() names indices in the engine's order (C7)", {
  quick <- opaka_quickstart_inputs()
  src <- list(data = quick$data, calendar = list(first_year = 1949, dt = 1),
              parameters = quick$parameters, map = quick$map)
  d <- src$data
  cpue <- d$cpue_data
  d$cpue_data <- cpue[c(rev(which(cpue$index == 2)), rev(which(cpue$index == 1))), ]
  cfg <- opal_from_legacy(d, src$calendar, src$parameters, src$map)
  expect_identical(unique(cfg$data$indices$index), c("index_2", "index_1"))
  fit <- fit_adapter(cfg)
  w <- opal_data_weights(fit, cfg)
  idx <- w[w$component == "index", ]
  expect_identical(idx$target, c("index_1", "index_2"))
  rep <- opal_rtmb(fit)$report(fit$fit$opt$par)
  expect_equal(idx$nll[1], sum(rep$lp_cpue_w[fit$data$cpue_data$index == 1]))
})

test_that("opal_data_weights() handles models without the index likelihood (C8)", {
  fit <- fit_example(edit = function(x) {
    x$data$cpue_switch <- 0L
    x
  })
  w <- opal_data_weights(fit)
  expect_false(any(w$component == "index"))
  expect_equal(sum(w$nll), fit$fit$opt$objective, tolerance = 1e-10)
})

test_that("opal_data_weights() rebuilds per-fleet sample sizes as the engine does (C9)", {
  fit <- fit_example(edit = function(x) {
    d <- x$data
    d$lf_n <- unlist(d$lf_n_fi, use.names = FALSE)
    d$lf_fishery <- rep(d$lf_fishery_f, lengths(d$lf_n_fi))
    d$lf_n_fi <- NULL
    x$data <- d
    x
  })
  w <- opal_data_weights(fit)
  expect_identical(sum(w$component == "length_composition"), 2L)
  expect_equal(sum(w$share), 1, tolerance = 1e-12)
})

test_that("opal_data_weights() stops on non-finite terms (review 5 N3)", {
  fit <- fit_example()
  real <- opal_rtmb
  local_mocked_bindings(opal_rtmb = function(x, ...) {
    rt <- real(x, ...)
    list(report = function(par) {
      r <- rt$report(par)
      r$lp_cpue_w <- r$lp_cpue_w * NA
      r
    }, fn = rt$fn, env = rt$env)
  })
  expect_error(opal_data_weights(fit), "not finite", class = "opal_weights_fit")
})

test_that("defaults stay unambiguous when every vector is at age (fix check S1)", {
  # n_age = 33 on the 33-bin grid, every user vector at age, length-weight
  # given: the default fecundity is written at age, not refused.
  cfg <- config_quiet(biology = bio_inputs(n_age = 33, maturity = c(age_50 = 4, age_95 = 6)))
  v <- cfg$versions
  expect_identical(v$basis[v$quantity == "fecundity"], "age")
  fec <- rows_of(.opal_fill_default_fecundity(cfg), "fecundity")
  expect_identical(nrow(fec), 33L)
  expect_identical(unique(fec$origin), "default")
  # It is the weight at length over the length distribution at age.
  mids <- .opal_grid_mids(cfg)
  curve <- .opal_config_growth_curve(cfg)
  pla <- get_pla(mids - 2.5, mids + 2.5, curve, .opal_config_sd_at_age(cfg, curve))
  expect_equal(fec$init, as.numeric(t(pla) %*% (2e-5 * mids^3)))
  expect_identical(rows_of(cfg, "B0")$origin, "data")
})

test_that("per recruit reads each vector by its recorded basis (fix check N1)", {
  cfg <- config_quiet(biology = bio_inputs(n_age = 33, maturity = c(age_50 = 4, age_95 = 6)))
  # The same 33 maturity values, recorded at length instead of at age.
  as_length <- cfg
  i <- as_length$versions$quantity == "maturity"
  as_length$versions$basis[i] <- "length"
  expect_false(isTRUE(all.equal(.opal_per_recruit(as_length)$spawning,
                                .opal_per_recruit(cfg)$spawning)))
})
