# Tests for growth module functions
library(RTMB)

# Shared test fixtures
len_lower <- seq(10, by = 2, length.out = 95)
len_upper <- len_lower + 2
len_mid   <- (len_lower + len_upper) / 2
n_age <- 40L
A1 <- 1L
A2 <- 40L
L1 <- 30.0
L2 <- 180.0
k  <- log(0.2)
CV1 <- log(0.15)
CV2 <- log(0.08)

# Test get_growth ----

test_that("get_growth returns vector of length n_age", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_equal(length(mu_a), n_age)
})

test_that("get_growth returns L1 at age A1 and L2 at age A2", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_equal(mu_a[A1], L1, tolerance = 1e-10)
  expect_equal(mu_a[A2], L2, tolerance = 1e-10)
})

test_that("get_growth is monotonically increasing for k > 0 and L2 > L1", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_true(all(diff(mu_a) > 0))
})

test_that("get_growth output values are between L1 and L2", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_true(all(mu_a >= L1 - 1e-10))
  expect_true(all(mu_a <= L2 + 1e-10))
})

test_that("default and empty multipliers preserve the original growth exactly", {
  ages <- seq_len(n_age)
  original <- L1 + (L2 - L1) * (1 - exp(-exp(k) * (ages - A1))) /
    (1 - exp(-exp(k) * (A2 - A1)))
  expect_identical(get_growth(n_age, A1, A2, L1, L2, k), original)
  expect_identical(get_growth(n_age, A1, A2, L1, L2, k,
                              log_k_mult = NULL), original)
  expect_identical(get_growth(n_age, A1, A2, L1, L2, k,
                              log_k_mult = numeric(0)), original)
  for (mult_ages in list(1L, c(2L, 10L), c(1L, 20L, 40L))) {
    expect_equal(get_growth(n_age, A1, A2, L1, L2, k,
                            log_k_mult = rep(0, length(mult_ages)),
                            k_mult_ages = mult_ages),
                 original, tolerance = 1e-10)
  }
})

# Golden lengths: Spatial Stock Assessment Simulation Experiment, IO YFT,
# Table A1 (Barcelo, Berger, Goethel, Hoyle et al.), GPL-3:
# https://github.com/aaronmberger-nwfsc/Spatial-Assessment-Modeling-Workshop/blob/2174509/vignettes/OM_description_YFT.Rmd
# https://aaronmberger-nwfsc.github.io/Spatial-Assessment-Modeling-Workshop/articles/OM_description_YFT.html
# Identical to SS3 v3.24AB endgrowth Len_Beg, replicate 4:
# N-DucharmeBarth/opal-sandbox, commit e7d8c8e,
# model-files/ss3/xx-io-yft-sim-iattc-sample-tree-4/Report.sso.
# Growth: Fu et al. (2018), after Fonteneau and Gascuel (2008).
test_that("age-specific K reproduces SS3 GrowthModel 3 for IO yellowfin", {
  golden <- c(22, 35.2865, 41.384, 45.7348, 49.904, 53.8991, 57.7273,
              64.2198, 74.721, 85.5489, 96.3811, 105.259, 112.534,
              118.496, 123.383, 127.387, 130.669, 133.359, 135.563,
              137.369, 138.85, 140.063, 141.058, 141.872, 142.54,
              143.088, 143.536, 144.168)
  args <- list(n_age = 28L, A1 = 1L, A2 = 28L, L1 = 22, L2 = 145,
               log_k = log(0.455 / 4),
               log_k_mult = log(c(0.5, 0.75, 1, 1, 1, 1.8, 1.8, 1.2, 1.2)),
               k_mult_ages = 2:10)
  adjusted <- do.call(get_growth, c(args, list(plus_group_adjust = TRUE)))
  unadjusted <- do.call(get_growth, args)
  # The source values are printed to six significant figures.
  expect_equal(adjusted, golden, tolerance = 1e-3)
  expect_lt(max(abs(adjusted - golden)), 1e-3)
  expect_equal(unadjusted[1:27], golden[1:27], tolerance = 1e-3)
  expect_lt(max(abs(unadjusted[1:27] - golden[1:27])), 1e-3)
  expect_equal(unadjusted[28], 143.904, tolerance = 1e-3)
  expect_lt(abs(unadjusted[28] - 143.904), 1e-3)
  expect_identical(adjusted[1:27], unadjusted[1:27])
})

test_that("K multipliers are cumulative and the preceding age governs growth", {
  # K = (0.2, 0.1, 0.3, 0.3); cumulative elapsed K = (0, 0.2, 0.3, 0.6).
  Linf <- 10 + 40 / (1 - exp(-0.3 * 3))
  expected <- Linf + (10 - Linf) * exp(-c(0, 0.2, 0.3, 0.6))
  mu <- get_growth(4L, 1L, 4L, 10, 50, log(0.2),
                   log_k_mult = log(c(0.5, 3)), k_mult_ages = 2:3)
  expect_equal(mu, expected, tolerance = 1e-12)
  expect_gt(abs(mu[4] - 50), 1)
})

test_that("ages below A1 retain base-K exponential growth", {
  Linf <- 20 + 40 / (1 - exp(-0.1 * 3))
  mu <- get_growth(6L, 2L, 5L, 20, 60, log(0.2), min_age = 0L,
                   log_k_mult = log(0.5), k_mult_ages = 3L)
  expect_equal(mu[1:3], Linf + (20 - Linf) * exp(-0.2 * (0:2 - 2)),
               tolerance = 1e-12)
  expect_length(get_growth(1L, 1L, 2L, 20, 60, log(0.2),
                           log_k_mult = 0, k_mult_ages = 1L), 1L)
})

test_that("plus-group adjustment also works without multipliers", {
  plain <- get_growth(n_age, A1, A2, L1, L2, k)
  Linf <- L1 + (L2 - L1) / (1 - exp(-exp(k) * (A2 - A1)))
  j <- 0:n_age
  w <- exp(-0.2)^j
  adjusted <- get_growth(n_age, A1, A2, L1, L2, k, plus_group_adjust = TRUE)
  expect_identical(adjusted[-n_age], plain[-n_age])
  expect_equal(adjusted[n_age],
               sum(w * (plain[n_age] + j / n_age * (Linf - plain[n_age]))) / sum(w))
})

test_that("age-specific growth derivatives match central finite differences", {
  par <- c(22, 145, log(0.455 / 4), log(c(0.5, 0.75, 1.8)))
  for (adjust in c(FALSE, TRUE)) {
    f <- function(p) sum(get_growth(
      28L, 1L, 28L, p[1], p[2], p[3],
      log_k_mult = p[4:6], k_mult_ages = c(2L, 3L, 7L),
      plus_group_adjust = adjust
    )^2)
    tape <- MakeTape(f, par)
    expect_equal(as.numeric(tape(par)), f(par), tolerance = 1e-12)
    fd <- vapply(seq_along(par), function(i) {
      step <- rep(0, length(par))
      step[i] <- 1e-5
      (f(par + step) - f(par - step)) / (2e-5)
    }, numeric(1))
    expect_lt(max(abs(as.numeric(tape$jacobian(par)) - fd) / pmax(1, abs(fd))), 1e-6)
  }
})

test_that("invalid multiplier inputs fail clearly", {
  growth <- function(...) get_growth(5L, 1L, 5L, 10, 50, log(0.2), ...)
  expect_error(growth(log_k_mult = c(0, 0), k_mult_ages = 2L), "same length")
  expect_error(growth(k_mult_ages = 2L), "same length")
  for (ages in list(0L, 6L, 2.5, NA_real_, Inf, "two")) {
    expect_error(growth(log_k_mult = 0, k_mult_ages = ages), "integer ages.*range")
  }
  for (ages in list(c(3L, 2L), c(2L, 2L))) {
    expect_error(growth(log_k_mult = c(0, 0), k_mult_ages = ages), "strictly increasing")
  }
  expect_error(get_growth(5L, 0L, 5L, 10, 50, log(0.2),
                          log_k_mult = 0, k_mult_ages = 2L), "A1.*modeled age")
  expect_error(growth(plus_group_adjust = NA), "logical flag")
  expect_error(growth(plus_group_adjust = 2), "logical flag")
  expect_error(get_growth(1L, 0L, 1L, 10, 50, log(0.2), min_age = 0L,
                          plus_group_adjust = TRUE), "positive integer")
})

test_that("growth parameters have defaults, fixed maps, priors and unbounded log rates", {
  inputs <- opaka_inputs()
  data <- inputs$data
  data$k_mult_ages <- c(2L, 4L)
  parameters <- get_parameters(data, model = "opakapaka")
  expect_identical(parameters$log_k_mult, c(0, 0))
  expect_false("log_k_mult" %in% names(get_parameters(model = "opakapaka")))
  expect_true(all(is.na(get_map(parameters)$log_k_mult)))
  parameters$log_k_mult <- log(c(0.5, 1.8))
  prior <- get_priors(parameters, data)$log_k_mult
  expect_identical(prior$par1, parameters$log_k_mult)
  expect_identical(prior$par2, 0.3)
  data$prior_log_k_mult_mean <- c(-0.2, 0.2)
  expect_identical(get_priors(parameters, data)$log_k_mult$par1,
                   data$prior_log_k_mult_mean)
  obj <- list(par = c(log_k = -1, log_k_mult = -0.5))
  bounds <- get_bounds(obj, parameters)
  expect_identical(bounds$lower, c(-Inf, -Inf))
  expect_identical(bounds$upper, c(Inf, Inf))
})

test_that("opal_model forwards optional growth inputs and preserves the default", {
  inputs <- opaka_inputs()
  data <- inputs$data
  data$A1 <- 1L
  parameters <- inputs$parameters
  data$k_mult_ages <- c(2L, 4L)
  data$growth_plus_group_adjust <- 1L
  parameters$log_k_mult <- log(c(0.5, 1.8))
  map <- c(inputs$map, get_map(parameters)["log_k_mult"])
  obj <- opaka_obj(data = data, parameters = parameters, map = map)
  direct_model <- opal_model
  environment(direct_model) <- list2env(list(
    get_growth = function(n_age, A1, A2, L1, L2, log_k, ...) {
      get_growth(n_age, A1, A2, L1, L2, log_k,
                  log_k_mult = log(c(0.5, 1.8)), k_mult_ages = c(2L, 4L),
                  plus_group_adjust = TRUE)
    }
  ), parent = environment(opal_model))
  direct <- MakeADFun(function(p) direct_model(p, data), parameters,
                       map = map, silent = TRUE)
  expect_equal(obj$fn(obj$par), direct$fn(direct$par), tolerance = 1e-12)
  expect_true(all(is.finite(obj$gr(obj$par))))
  baseline <- opaka_obj()
  plain_data <- inputs$data
  plain_data$growth_plus_group_adjust <- 0L
  plain <- opaka_obj(data = plain_data)
  expect_identical(plain$fn(plain$par), baseline$fn(baseline$par))
  expect_identical(plain$gr(plain$par), baseline$gr(baseline$par))
  data$k_mult_ages <- 2L
  expect_error(opal_obj(data, parameters, map), "same length")
  expect_error(opaka_obj(data = data, parameters = parameters, map = map), "same length")
  data$k_mult_ages <- c(4L, 2L)
  expect_error(opal_obj(data, parameters, map), "strictly increasing")
  data$k_mult_ages <- c(2L, data$n_age + 1L)
  expect_error(opal_obj(data, parameters, map), "integer ages.*range")
})

# Test alternative growth models ----

test_that("growth_model = \"vonB\" is identical to the default call", {
  expect_identical(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "vonB"),
                   get_growth(n_age, A1, A2, L1, L2, k))
  expect_identical(
    get_growth(n_age, A1, A2, L1, L2, k, plus_group_adjust = TRUE, growth_model = "vonB"),
    get_growth(n_age, A1, A2, L1, L2, k, plus_group_adjust = TRUE))
  args <- list(n_age = 28L, A1 = 1L, A2 = 28L, L1 = 22, L2 = 145,
               log_k = log(0.455 / 4), log_k_mult = log(c(0.5, 0.75, 1.8)),
               k_mult_ages = c(2L, 3L, 7L), plus_group_adjust = TRUE)
  expect_identical(do.call(get_growth, c(args, list(growth_model = "vonB"))),
                   do.call(get_growth, args))
})

test_that("Richards with b = 1 matches VB and passes through L1 and L2", {
  vb <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_equal(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards", b = 1),
               vb, tolerance = 1e-12)
  vb0 <- get_growth(12L, 2L, 10L, L1, L2, k, min_age = 0L)
  expect_equal(get_growth(12L, 2L, 10L, L1, L2, k, min_age = 0L,
                          growth_model = "richards", b = 1), vb0, tolerance = 1e-12)
  for (b in c(-0.5, 0.5, 2)) {
    mu <- get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards", b = b)
    expect_equal(mu[A1], L1, tolerance = 1e-10)
    expect_equal(mu[A2], L2, tolerance = 1e-10)
  }
})

test_that("Richards with small b approximates Gompertz growth", {
  ages <- seq_len(n_age)
  frac <- (1 - exp(-exp(k) * (ages - A1))) / (1 - exp(-exp(k) * (A2 - A1)))
  gompertz <- L1 * exp(log(L2 / L1) * frac)
  expect_equal(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards", b = 1e-4),
               gompertz, tolerance = 1e-3)
})

test_that("Richards returns NaN below A1 for some b > 0 without erroring", {
  # Below A1 the fraction is negative; with b = 3 the bracket is negative.
  growth <- function() get_growth(10L, 5L, 10L, 10, 12, log(1), growth_model = "richards", b = 3)
  expect_no_error(growth())
  mu <- growth()
  expect_true(is.nan(mu[1]))
  expect_true(all(is.finite(mu[5:10])))
})

# Golden values: Maunder et al. (2018), Mar Biol 165:76, bigeye tuna.
# Parameters from Table 1 (L0, rmax, k, t50); length at age 10 from Table 2.
test_that("growth cessation reproduces Maunder et al. (2018)", {
  mu <- get_growth(41L, 1L, 10L, min_age = 0L, growth_model = "cessation",
                   L0 = 18.85, log_rmax = log(37.24), log_k_gc = log(0.89),
                   t50 = 4.57)
  expect_lt(abs(mu[11] - 189.4), 0.1)
  expect_equal(mu[1], 18.85, tolerance = 1e-12)
  Linf <- 18.85 + 37.24 * (log(exp(-0.89 * 4.57) + 1) / 0.89 + 4.57)
  expect_equal(Linf, 189.75, tolerance = 1e-4)
  expect_lt(abs(mu[41] - Linf), 1e-6)
})

test_that("growth cessation uses absolute age through age_offset", {
  cess <- function(min_age, age_offset = 0, n = 20L) {
    get_growth(n, 2L, 10L, min_age = min_age, growth_model = "cessation",
               L0 = 20, log_rmax = log(15), log_k_gc = log(0.5), t50 = 6,
               age_offset = age_offset)
  }
  expect_equal(cess(1L, -1), cess(0L, 0), tolerance = 1e-12)
  expect_equal(cess(0L)[1], 20, tolerance = 1e-12)
  expect_true(all(diff(cess(0L)) >= 0))
})

test_that("growth cessation is stable for extreme and small k", {
  mu <- get_growth(101L, 1L, 2L, min_age = 0L, growth_model = "cessation",
                   L0 = 10, log_rmax = log(20), log_k_gc = log(10), t50 = 5)
  expect_true(all(is.finite(mu)))
  expect_true(all(diff(mu) >= -1e-10))
  t <- 0:30
  mu_small <- get_growth(31L, 1L, 2L, min_age = 0L, growth_model = "cessation",
                         L0 = 10, log_rmax = log(20), log_k_gc = log(1e-6), t50 = 5)
  expect_equal(mu_small, 10 + 20 * t / 2, tolerance = 1e-4)
})

test_that("growth cessation is monotone for positive parameter values", {
  for (pars in list(c(5, 1, 0.1, 2), c(18.85, 37.24, 0.89, 4.57),
                    c(1, 100, 3, 20), c(50, 0.5, 0.01, 0.5))) {
    mu <- get_growth(60L, 1L, 2L, min_age = 0L, growth_model = "cessation",
                     L0 = pars[1], log_rmax = log(pars[2]),
                     log_k_gc = log(pars[3]), t50 = pars[4])
    expect_true(all(is.finite(mu)))
    expect_true(all(diff(mu) >= -1e-10))
  }
})

test_that("Richards and growth cessation derivatives match central finite differences", {
  check_tape <- function(f, par) {
    tape <- MakeTape(f, par)
    expect_equal(as.numeric(tape(par)), f(par), tolerance = 1e-12)
    fd <- vapply(seq_along(par), function(i) {
      step <- rep(0, length(par))
      step[i] <- 1e-5
      (f(par + step) - f(par - step)) / (2e-5)
    }, numeric(1))
    expect_lt(max(abs(as.numeric(tape$jacobian(par)) - fd) / pmax(1, abs(fd))), 1e-6)
  }
  check_tape(function(p) sum(get_growth(
    20L, 1L, 20L, p[1], p[2], p[3], growth_model = "richards", b = p[4]
  )^2), c(30, 180, log(0.2), 0.5))
  check_tape(function(p) sum(get_growth(
    15L, 1L, 10L, min_age = 0L, growth_model = "cessation",
    L0 = p[1], log_rmax = p[2], log_k_gc = p[3], t50 = p[4]
  )^2), c(18.85, log(37.24), log(0.89), 4.57))
})

test_that("invalid growth model inputs fail clearly", {
  for (bad in list("gompertz", "VonB", NA_character_, NA, 1L, 2L, c("vonB", "richards"))) {
    expect_error(get_growth(n_age, A1, A2, L1, L2, k, growth_model = bad),
                 "must be one of \"vonB\", \"richards\" or \"cessation\"")
  }
  expect_error(get_growth(n_age, A1, A2, L1, L2), "requires `log_k`")
  expect_error(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards"), "requires `b`")
  expect_error(get_growth(n_age, A1, A2, growth_model = "cessation", L0 = 10, t50 = 5),
               "requires `log_rmax`, `log_k_gc`")
  expect_error(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards", b = 1,
                          log_k_mult = 0, k_mult_ages = 2L),
               "only with `growth_model = \"vonB\"`")
  expect_error(get_growth(n_age, A1, A2, L1, L2, k, growth_model = "richards", b = 1,
                          plus_group_adjust = TRUE), "only with `growth_model = \"vonB\"`")
  cess <- function(A1, A2, ...) get_growth(10L, A1, A2, growth_model = "cessation",
                                           L0 = 10, log_rmax = 0, log_k_gc = 0,
                                           t50 = 5, ...)
  expect_error(cess(0L, 5L), "`A1` must be a modeled age")
  expect_error(cess(1L, 11L), "`A2` must be a modeled age")
  expect_error(cess(1L, 5L, age_offset = NA_real_), "age_offset")
})

test_that("alternative growth parameters have defaults, maps, priors and bounds", {
  data <- opaka_inputs()$data
  base <- get_parameters(model = "opakapaka")
  expect_false(any(c("richards_b", "log_L0", "log_rmax", "log_k_gc", "t50_gc") %in%
                     names(base)))
  data$growth_model <- "richards"
  rich <- get_parameters(data, model = "opakapaka")
  expect_identical(rich$richards_b, 1)
  expect_true(is.na(get_map(rich)$richards_b))
  expect_identical(get_priors(rich, data)$richards_b$par1, 1)
  data$growth_model <- "cessation"
  data$growth_age_offset <- -1
  cess <- get_parameters(data, model = "opakapaka")
  expect_false("richards_b" %in% names(cess))
  expect_identical(cess$log_L0, cess$log_L1)
  expect_equal(cess$log_rmax, log((exp(cess$log_L2) - exp(cess$log_L1)) /
                                    (data$A2 - data$A1)))
  expect_identical(cess$log_k_gc, 0)
  expect_equal(cess$t50_gc, (1 + data$n_age) / 2 - 1)
  map <- get_map(cess)
  expect_true(all(is.na(unlist(map[c("log_L1", "log_L2", "log_k")]))))
  expect_false(any(c("log_L0", "log_rmax", "log_k_gc", "t50_gc") %in% names(map)))
  priors <- get_priors(cess, data)
  expect_true(all(c("log_L0", "log_rmax", "log_k_gc", "t50_gc") %in% names(priors)))
  obj <- list(par = c(log_L0 = 3, log_rmax = 2, log_k_gc = 0, t50_gc = 5))
  bounds <- get_bounds(obj, cess)
  expect_identical(bounds$lower, c(-Inf, -Inf, -Inf, 0))
  expect_identical(bounds$upper, rep(Inf, 4))
})

test_that("opal_model supports Richards and growth cessation", {
  inputs <- opaka_inputs()
  baseline <- opaka_obj()
  data <- inputs$data
  data$growth_model <- "vonB"
  vb <- opaka_obj(data = data)
  expect_identical(vb$fn(vb$par), baseline$fn(baseline$par))
  expect_identical(vb$gr(vb$par), baseline$gr(baseline$par))

  data$growth_model <- "richards"
  parameters <- inputs$parameters
  parameters$richards_b <- 1
  map <- c(inputs$map, list(richards_b = factor(NA)))
  rich <- opaka_obj(data = data, parameters = parameters, map = map)
  expect_equal(rich$fn(rich$par), baseline$fn(baseline$par), tolerance = 1e-10)

  data$growth_model <- "cessation"
  data$A1 <- 1L
  data$growth_age_offset <- -1
  parameters <- inputs$parameters
  parameters$log_L0 <- parameters$log_L1
  parameters$log_rmax <- log((exp(parameters$log_L2) - exp(parameters$log_L1)) /
                               (data$A2 - data$A1))
  parameters$log_k_gc <- 0
  parameters$t50_gc <- (1 + data$n_age) / 2 - 1
  expect_true(all(is.na(unlist(get_map(parameters)[c("log_L1", "log_L2", "log_k")]))))
  cess <- opaka_obj(data = data, parameters = parameters, map = inputs$map)
  expect_true(all(c("log_L0", "log_rmax", "log_k_gc", "t50_gc") %in% names(cess$par)))
  expect_true(is.finite(cess$fn(cess$par)))
  expect_true(all(is.finite(cess$gr(cess$par))))
})

test_that("opal_obj checks alternative growth values", {
  inputs <- opaka_inputs()
  data <- inputs$data
  data$growth_model <- "richards"
  parameters <- inputs$parameters
  parameters$richards_b <- 0
  map <- c(inputs$map, list(richards_b = factor(NA)))
  expect_error(opal_obj(data, parameters, map), "non-zero")
  expect_error(opal_obj(data, inputs$parameters, inputs$map), "requires parameter.*richards_b")
  parameters$richards_b <- 0.5
  data$A1 <- 2L
  expect_warning(opal_obj(data, parameters, map), "NaN predicted lengths")
  data$growth_model <- "cessation"
  data$A1 <- 1L
  parameters <- inputs$parameters
  parameters[c("log_L0", "log_rmax", "log_k_gc", "t50_gc")] <-
    list(parameters$log_L1, 1, 0, 10)
  expect_message(opal_obj(data, parameters, inputs$map), "growth_age_offset")
  data$growth_age_offset <- -1
  expect_no_message(opal_obj(data, parameters, inputs$map))
  expect_error(opal_obj(data, inputs$parameters, inputs$map),
               "requires parameter.*log_L0")
  data$A1 <- 0L
  expect_error(opal_obj(data, parameters, inputs$map), "`A1` must be a modeled age")
  data$growth_model <- "gompertz"
  expect_error(opal_obj(data, inputs$parameters, inputs$map), "growth_model")
})

test_that("growth_sd_model = \"sd\" adds SD parameters, maps and priors", {
  data <- opaka_inputs()$data
  expect_false(any(c("log_SD1", "log_SD2") %in%
                     names(get_parameters(data, model = "opakapaka"))))
  data$growth_sd_model <- "sd"
  p <- get_parameters(data, model = "opakapaka")
  expect_equal(exp(p$log_SD1), exp(p$log_L1) * exp(p$log_CV1))
  expect_equal(exp(p$log_SD2), exp(p$log_L2) * exp(p$log_CV2))
  expect_true(all(is.na(unlist(get_map(p)[c("log_SD1", "log_SD2")]))))
  priors <- get_priors(p, data)
  expect_identical(priors$log_SD1$par1, p$log_SD1)
  expect_identical(priors$log_SD2$par2, 0.3)
})

test_that("opal_model supports growth_sd_model with each growth curve", {
  inputs <- opaka_inputs()
  baseline <- opaka_obj()
  data <- inputs$data
  data$growth_sd_model <- "cv"
  cv <- opaka_obj(data = data)
  expect_identical(cv$fn(cv$par), baseline$fn(baseline$par))

  data$growth_sd_model <- "sd"
  expect_error(opal_obj(data, inputs$parameters, inputs$map),
               "requires parameter.*log_SD1")
  base_par <- inputs$parameters
  base_par$log_SD1 <- base_par$log_CV1 + base_par$log_L1
  base_par$log_SD2 <- base_par$log_CV2 + base_par$log_L2
  configs <- list(
    vonB = list(),
    richards = list(richards_b = 1),
    cessation = list(log_L0 = base_par$log_L1, log_rmax = 1, log_k_gc = 0,
                     t50_gc = (1 + data$n_age) / 2 - 1)
  )
  for (gm in names(configs)) {
    d <- data
    d$growth_model <- gm
    if (gm == "cessation") {
      d$A1 <- 1L
      d$growth_age_offset <- -1
    }
    p <- c(base_par, configs[[gm]])
    map <- c(inputs$map, if (gm == "richards") list(richards_b = factor(NA)))
    map[c("log_SD1", "log_SD2")] <- NULL
    obj <- opaka_obj(data = d, parameters = p, map = map)
    expect_true(all(c("log_SD1", "log_SD2") %in% names(obj$par)), info = gm)
    expect_true(is.finite(obj$fn(obj$par)), info = gm)
    gr <- obj$gr(obj$par)
    expect_true(all(is.finite(gr)), info = gm)
    expect_true(all(gr[names(obj$par) %in% c("log_SD1", "log_SD2")] != 0), info = gm)
  }

  data$growth_sd_model <- "logsd"
  expect_error(opal_obj(data, inputs$parameters, inputs$map), "growth_sd_model")
})

test_that("cessation growth with growth_sd_model = \"sd\" defaults to CV-implied SDs at A1 and A2", {
  data <- opaka_inputs()$data
  data$growth_model <- "cessation"
  data$A1 <- 1L
  data$growth_sd_model <- "sd"
  # Offset 0: both reference lengths differ from L1 and L2. Offset -1: the
  # curve starts at L0 = L1, so only the A2 reference length differs.
  for (offset in c(0, -1)) {
    data$growth_age_offset <- offset
    p <- get_parameters(data, model = "opakapaka")
    # The curve and reference lengths opal_model() uses
    mu_a <- get_growth(data$n_age, data$A1, data$A2, growth_model = "cessation",
                       L0 = exp(p$log_L0), log_rmax = p$log_rmax,
                       log_k_gc = p$log_k_gc, t50 = p$t50_gc,
                       age_offset = offset)
    L_ref <- mu_a[c(data$A1, data$A2)]
    differs <- abs(L_ref - exp(c(p$log_L1, p$log_L2))) > 1e-6
    expect_identical(differs, c(offset == 0, TRUE), info = paste("offset", offset))
    sd_a <- get_sd_at_age(mu_a, L_ref[1], L_ref[2], sd_model = "sd",
                          log_SD1 = p$log_SD1, log_SD2 = p$log_SD2,
                          A1 = data$A1, A2 = data$A2)
    expect_equal(sd_a[data$A1], exp(p$log_CV1) * L_ref[1], info = paste("offset", offset))
    expect_equal(sd_a[data$A2], exp(p$log_CV2) * L_ref[2], info = paste("offset", offset))
    # The same SDs as growth_sd_model = "cv" at the reference ages
    sd_cv <- get_sd_at_age(mu_a, L_ref[1], L_ref[2], p$log_CV1, p$log_CV2)
    expect_equal(sd_a[c(data$A1, data$A2)], sd_cv[c(data$A1, data$A2)], info = paste("offset", offset))
  }
})

test_that("cessation log_rmax start stops when A2 equals A1", {
  data <- opaka_inputs()$data
  data$growth_model <- "cessation"
  data$A2 <- data$A1
  expect_error(get_parameters(data, model = "opakapaka"),
               "needs `A2` > `A1`.*Correct `A1` and `A2`.*supply the parameter list with `log_rmax`")
})

test_that("cessation log_rmax start stops when A2 is below A1", {
  data <- opaka_inputs()$data
  data$growth_model <- "cessation"
  data[c("A1", "A2")] <- list(data$A2, data$A1)
  expect_error(get_parameters(data, model = "opakapaka"),
               "needs `A2` > `A1`.*Correct `A1` and `A2`.*supply the parameter list with `log_rmax`")
})

test_that("cessation log_rmax start stops when L2 is not above L1", {
  data <- opaka_inputs()$data
  data$growth_model <- "cessation"
  bundled <- get_parameters(model = "opakapaka")
  for (log_L2 in c(bundled$log_L1, bundled$log_L1 - 0.1)) {
    swapped <- bundled
    swapped$log_L2 <- log_L2
    local_mocked_bindings(.load_bundled_parameters = function(model) swapped)
    expect_error(get_parameters(data, model = "opakapaka"),
                 "needs `L2` > `L1`.*Correct `log_L1` and `log_L2`.*supply the parameter list with `log_rmax`")
  }
})

test_that("opal_globals includes the growth model helpers", {
  globals <- opal_globals()
  expect_true(all(c(".growth_vb", ".growth_richards", ".growth_cessation") %in%
                    names(globals)))
})

# Test get_sd_at_age ----

test_that("get_sd_at_age returns correct SD at reference ages", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  # At age A1: mu = L1, so SD = L1 * CV1
  expect_equal(sd_a[A1], L1 * exp(CV1), tolerance = 1e-10)
  # At age A2: mu = L2, so SD = L2 * CV2
  expect_equal(sd_a[A2], L2 * exp(CV2), tolerance = 1e-10)
})

test_that("get_sd_at_age returns vector of length n_age", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  expect_equal(length(sd_a), n_age)
})

test_that("get_sd_at_age returns positive values", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  expect_true(all(sd_a > 0))
})

test_that("sd_model = \"cv\" is the original CV-linear form", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  original <- mu_a * (exp(CV1) + (mu_a - L1) / (L2 - L1) * (exp(CV2) - exp(CV1)))
  expect_identical(get_sd_at_age(mu_a, L1, L2, CV1, CV2), original)
  expect_identical(get_sd_at_age(mu_a, L1, L2, CV1, CV2, sd_model = "cv"), original)
})

test_that("sd_model = \"sd\" is linear in mean length through SD1 and SD2", {
  mu_a <- get_growth(n_age, 3L, 30L, L1, L2, k)
  SD1 <- 4
  SD2 <- 12
  sd_a <- get_sd_at_age(mu_a, L1, L2, sd_model = "sd",
                        log_SD1 = log(SD1), log_SD2 = log(SD2))
  expect_equal(sd_a[3], SD1, tolerance = 1e-12)
  expect_equal(sd_a[30], SD2, tolerance = 1e-12)
  fit <- lm(sd_a ~ mu_a)
  expect_lt(max(abs(residuals(fit))), 1e-10)
  expect_equal(unname(coef(fit)[2]), (SD2 - SD1) / (L2 - L1), tolerance = 1e-10)
})

test_that("A1 and A2 hold the SD, or the CV, at its end values, as SS3 does", {
  mu_a <- get_growth(n_age, 3L, 30L, L1, L2, k)
  args <- list(mu_a, L1, L2, sd_model = "sd", log_SD1 = log(4), log_SD2 = log(12))
  free <- do.call(get_sd_at_age, args)
  held <- do.call(get_sd_at_age, c(args, list(A1 = 3L, A2 = 30L)))
  expect_identical(held[1:2], c(4, 4))
  expect_equal(held[30:n_age], rep(12, n_age - 29), tolerance = 1e-12)
  expect_equal(held[3:29], free[3:29], tolerance = 1e-12)
  cv_held <- get_sd_at_age(mu_a, L1, L2, CV1, CV2, A1 = 3L, A2 = 30L)
  # SS_ALK.tpl: SD = CV_G * Ave_Size, CV_G being CVLmin below A1 and CVLmax from A2 on.
  expect_equal(cv_held[1:2], mu_a[1:2] * exp(CV1), tolerance = 1e-12)
  expect_equal(cv_held[30:n_age], mu_a[30:n_age] * exp(CV2), tolerance = 1e-12)
  expect_equal(cv_held[3:29], get_sd_at_age(mu_a, L1, L2, CV1, CV2)[3:29], tolerance = 1e-12)
})

test_that("get_sd_at_age checks sd_model and its parameters", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  expect_error(get_sd_at_age(mu_a, L1, L2, CV1, CV2, sd_model = "logsd"), "sd_model")
  expect_error(get_sd_at_age(mu_a, L1, L2, sd_model = "sd"), "log_SD1")
  expect_error(get_sd_at_age(mu_a, L1, L2), "log_CV1")
})

# SS3 3.30 EPO bigeye (IATTC SAC-14), GrowthModel 8 with CV_Growth_Pattern 2:
# SD_young = 3.5308 at L(age 0) = 22.79, SD_old = 9.47985 at Linf = 191.628
# (Growth_Age_for_L2 = 999). SS3's SD_Beg (Report.sso, Biology_at_age) is
# SD-linear with the slope over Linf - L1, and is held at SD_old at the
# oldest age (40 quarters).
test_that("sd_model = \"sd\" reproduces SS3 SD_Beg for EPO bigeye", {
  mu_a <- get_growth(41L, 1L, 41L, growth_model = "cessation", L0 = 22.79,
                     log_rmax = log(10.2127), log_k_gc = log(0.1811),
                     t50 = 16.248, age_offset = -1)
  sd_a <- get_sd_at_age(mu_a, mu_a[1], mu_a[41], sd_model = "sd",
                        log_SD1 = log(3.5308), log_SD2 = log(9.47985),
                        A1 = 1L, A2 = 41L)
  ages <- c(0, 4, 8, 12, 16, 20, 28, 40)
  ss3 <- c(3.53, 4.87, 6.11, 7.19, 8.06, 8.67, 9.26, 9.48)
  expect_equal(mu_a[ages + 1],
               c(22.8, 60.7, 96.0, 126.8, 151.3, 168.5, 185.3, 191.0),
               tolerance = 1e-3)
  # Within 0.3%: opal's slope uses mu_a[41] = 190.87 rather than Linf.
  expect_lt(max(abs(sd_a[ages + 1] / ss3 - 1)), 0.005)
})

# Test get_weight_at_length ----

test_that("get_weight_at_length returns positive values for positive lengths", {
  lw_a <- 1.15 * 2.942e-06
  lw_b <- 3.13088
  wt <- get_weight_at_length(len_mid, lw_a, lw_b)
  expect_true(all(wt > 0))
})

test_that("get_weight_at_length returns vector of same length as len_mid", {
  lw_a <- 1.15 * 2.942e-06
  lw_b <- 3.13088
  wt <- get_weight_at_length(len_mid, lw_a, lw_b)
  expect_equal(length(wt), length(len_mid))
})

test_that("get_weight_at_length increases with length (b > 0)", {
  lw_a <- 1.15 * 2.942e-06
  lw_b <- 3.13088
  wt <- get_weight_at_length(len_mid, lw_a, lw_b)
  expect_true(all(diff(wt) > 0))
})

# Test get_maturity_at_age ----

test_that("get_maturity_at_age returns values in [0, 1]", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  # Simple knife-edge maturity at 100 cm
  mat_l <- as.numeric(len_mid >= 100)
  mat_a <- get_maturity_at_age(pla, mat_l)
  expect_true(all(mat_a >= 0 - 1e-10))
  expect_true(all(mat_a <= 1 + 1e-10))
})

test_that("get_maturity_at_age returns vector of length n_age", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  mat_l <- as.numeric(len_mid >= 100)
  mat_a <- get_maturity_at_age(pla, mat_l)
  expect_equal(length(mat_a), n_age)
})

test_that("get_maturity_at_age is monotonically non-decreasing for knife-edge maturity", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  mat_l <- as.numeric(len_mid >= 100)
  mat_a <- get_maturity_at_age(pla, mat_l)
  expect_true(all(diff(mat_a) >= -1e-10))
})

# Test full pipeline ----

test_that("get_growth at A1 and A2 returns exactly L1 and L2 (boundary conditions)", {
  # Explicit boundary test with different parameter values
  mu_a2 <- get_growth(50L, 5L, 45L, 40.0, 200.0, log(0.15))
  expect_equal(mu_a2[5],  40.0,  tolerance = 1e-10)
  expect_equal(mu_a2[45], 200.0, tolerance = 1e-10)
})

test_that("full pipeline: weight-at-age is positive and increasing over young ages", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  lw_a_par <- 1.15 * 2.942e-06
  lw_b_par <- 3.13088
  wt_at_len <- get_weight_at_length(len_mid, lw_a_par, lw_b_par)
  weight_a  <- as.vector(t(pla) %*% wt_at_len)
  expect_equal(length(weight_a), n_age)
  expect_true(all(weight_a > 0))
  # Weight should be increasing over first half of ages (young fish growing fast)
  expect_true(all(diff(weight_a[1:20]) > 0))
})

test_that("full pipeline: maturity-at-age is consistent with direct pla conversion", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  mat_l <- pmin(pmax(len_mid / 150, 0), 1)  # simple ramp maturity
  # Direct conversion
  mat_a_direct <- as.vector(t(pla) %*% mat_l)
  # Via get_maturity_at_age
  mat_a_module <- get_maturity_at_age(pla, mat_l)
  expect_equal(mat_a_module, mat_a_direct, tolerance = 1e-12)
})

# Test MFCL parameter matching ----

test_that("maturity_a * fecundity_a equals maturity_a * weight_a when fecundity = weight", {
  mu_a <- get_growth(n_age, A1, A2, L1, L2, k)
  sd_a <- get_sd_at_age(mu_a, L1, L2, CV1, CV2)
  pla  <- get_pla(len_lower, len_upper, mu_a, sd_a)
  lw_a_coef <- 6.48e-05
  lw_b_coef <- 2.78
  wt_l  <- get_weight_at_length(len_mid, lw_a_coef, lw_b_coef)
  mat_a <- get_maturity_at_age(pla, as.numeric(len_mid >= 100))
  wt_a  <- as.vector(t(pla) %*% wt_l)
  fec_a <- as.vector(t(pla) %*% wt_l)  # fecundity = weight
  expect_equal(mat_a * fec_a, mat_a * wt_a)
})

test_that("growth model matches MFCL outputs with MFCL parameters", {
  # MFCL baseline parameters (from bet.qmd vignette)
  L1_mfcl <- 30.9192
  L2_mfcl <- 153.4431
  k_mfcl <- log(0.09825)
  CV1_mfcl <- log(0.16101)
  CV2_mfcl <- log(0.1075122)
  
  # Expected MFCL outputs from bet.qmd
  mean_length_at_age_expected <- c(
    30.9192, 40.2986, 49.3364, 57.9282, 66.0202, 73.5897, 80.6340, 87.1632,
    93.1955, 98.7541, 103.8652, 108.5561, 112.8550, 116.7893, 120.3860, 123.6709,
    126.6685, 129.4018, 131.8926, 134.1612, 136.2262, 138.1052, 139.8142, 141.3680,
    142.7804, 144.0638, 145.2297, 146.2887, 147.2503, 148.1233, 148.9159, 149.6352,
    150.2880, 150.8804, 151.4179, 151.9055, 152.3478, 152.7491, 153.1130, 153.4431
  )
  
  sd_length_at_age_expected <- c(
    4.9783, 5.4564, 5.9606, 6.4830, 7.0169, 7.5559, 8.0948, 8.6284, 9.1527,
    9.6640, 10.1592, 10.6361, 11.0927, 11.5278, 11.9405, 12.3302, 12.6970, 13.0409,
    13.3625, 13.6622, 13.9409, 14.1994, 14.4387, 14.6597, 14.8636, 15.0513, 15.2239,
    15.3823, 15.5277, 15.6608, 15.7826, 15.8940, 15.9958, 16.0888, 16.1735, 16.2508,
    16.3213, 16.3854, 16.4439, 16.4970
  )
  
  # Compute model outputs with MFCL parameters
  mu_a <- get_growth(n_age, A1, A2, L1_mfcl, L2_mfcl, k_mfcl)
  sd_a <- get_sd_at_age(mu_a, L1_mfcl, L2_mfcl, CV1_mfcl, CV2_mfcl)
  
  # Verify mean length-at-age matches MFCL (within 0.1 cm tolerance)
  expect_equal(as.numeric(mu_a), mean_length_at_age_expected, tolerance = 0.1)
  
  # # Verify SD of length-at-age matches MFCL (within 0.05 cm tolerance)
  # expect_equal(sd_a, sd_length_at_age_expected, tolerance = 0.05)
  
  # Verify boundary conditions
  expect_equal(mu_a[A1], L1_mfcl, tolerance = 1e-10)
  expect_equal(mu_a[A2], L2_mfcl, tolerance = 1e-10)
  # expect_equal(sd_a[A1], L1_mfcl * CV1_mfcl, tolerance = 1e-10)
  # expect_equal(sd_a[A2], L2_mfcl * CV2_mfcl, tolerance = 1e-10)
})
