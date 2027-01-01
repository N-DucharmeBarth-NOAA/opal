# The process functions and curves of the new engine (#299): R/engine-curves.R.

process <- function(quantity, form) .opal_form_function(quantity, form, "engine")

test_that("every form that runs has its function in the registry", {
  # Catchability belongs to the likelihood (#300, #302), and "none" is no process.
  for (q in setdiff(.opal_form_quantities(reserved = FALSE), c("catchability", "survival"))) {
    for (f in setdiff(.opal_form_names(q), "none")) {
      if (.opal_form(q, f)$stage == "1a") {
        expect_true(is.function(process(q, f)), info = paste(q, f))
      }
    }
  }
})

growth_values <- list(log_L1 = log(20), log_L2 = log(80), log_k = log(log(2)), A1 = 1, A2 = 3)

test_that("growth, its SD and K multipliers equal the hand calculation", {
  vb <- process("growth", "von_bertalanffy")
  options <- list(first_age = 1, plus_group = "none")
  g <- vb(1:3, growth_values, options)
  # With exp(-k) = 1/2 the curve has gone 0, (1/2) / (3/4) and all of the way at age 1 to 3.
  expect_equal(g$length, 20 + 60 * c(0, 0.5 / 0.75, 1), tolerance = 1e-12)
  expect_equal(g$reference_length, list(20, 80), tolerance = 1e-12)
  expect_identical(g$reference_age, list(1, 3))
  sd_options <- c(list(age = 1:3, cv_outside = "line"), g[c("reference_age", "reference_length")])
  # The CV goes from 0.1 to 0.2 with length, so it is 1/6 at 60.
  expect_equal(process("growth_variability", "cv")(
    g$length, list(log_CV1 = log(0.1), log_CV2 = log(0.2)), sd_options),
    c(20 * 0.1, 60 * (0.1 + 0.1 * 40 / 60), 80 * 0.2), tolerance = 1e-12)
  expect_equal(process("growth_variability", "sd")(
    g$length, list(log_SD1 = log(2), log_SD2 = log(8)), sd_options),
    c(2, 2 + 6 * 40 / 60, 8), tolerance = 1e-12)
  # Below and from the reference ages on, the SD is constant.
  wide <- vb(0:4, growth_values, options)
  # And the CV, by the rule "held"; by "line" it goes on: 0.1 + 0.1 (L - 20) / 60.
  for (rule in c("held", "line")) {
    cv <- 0.1 + 0.1 * (wide$length - 20) / 60
    if (rule == "held") cv[c(1, 4, 5)] <- c(0.1, 0.2, 0.2)
    expect_equal(process("growth_variability", "cv")(
      wide$length, list(log_CV1 = log(0.1), log_CV2 = log(0.2)),
      list(age = 0:4, reference_age = list(1, 3), reference_length = list(20, 80),
           cv_outside = rule)), wide$length * cv, tolerance = 1e-12)
  }
  expect_equal(process("growth_variability", "sd")(
    wide$length, list(log_SD1 = log(2), log_SD2 = log(8)),
    list(age = 0:4, reference_age = list(1, 3), reference_length = list(20, 80)))[c(1, 4, 5)],
    c(2, 8, 8), tolerance = 1e-12)

  # K doubles from the second class on, the one of the multiplier with index 2: age 2 when the
  # first age of growth is 1. Linf comes from the K of the oldest age.
  k <- c(growth_values, list(log_k_mult = log(2)))
  Linf <- 20 + 60 / (1 - 1 / 16)
  options$index <- list(log_k_mult = 2)
  expect_equal(vb(1:3, k, options)$length,
               c(20, Linf - (Linf - 20) / 2, Linf - (Linf - 20) / 2 / 4), tolerance = 1e-12)
  # And age 1 when it is 0: K is the old one from age 0 to 1, by the curve without multipliers.
  expect_equal(vb(0:2, k, options)$length,
               c(Linf + (20 - Linf) * 2, 20, Linf - (Linf - 20) / 4), tolerance = 1e-12)
})

test_that("Richards, cessation and the plus-group length are get_growth()'s", {
  options <- list(first_age = 1, plus_group = "none")
  g <- process("growth", "richards")(1:6, c(growth_values, list(richards_b = -0.7)), options)
  expect_identical(g$length, get_growth(6, 1, 3, exp(log(20)), exp(log(80)), log(log(2)),
                                        growth_model = "richards", b = -0.7))
  par <- list(A1 = 2, A2 = 5, log_L0 = log(15), log_rmax = log(9), log_k_gc = log(0.6),
              t50_gc = 4, growth_age_offset = -0.5)
  g <- process("growth", "cessation")(1:6, par, options)
  expect_equal(g$length, get_growth(6, 2, 5, growth_model = "cessation", L0 = 15,
                                    log_rmax = log(9), log_k_gc = log(0.6), t50 = 4,
                                    age_offset = -0.5), tolerance = 1e-14)
  expect_identical(g$reference_length, list(g$length[2], g$length[5]))
  par$growth_age_offset <- NULL
  expect_gt(process("growth", "cessation")(1:6, par, options)$length[1], g$length[1])
  options$plus_group <- "ss3_approximation"
  expect_equal(process("growth", "von_bertalanffy")(1:6, growth_values, options)$length,
               get_growth(6, 1, 3, 20, 80, log(log(2)), plus_group_adjust = TRUE),
               tolerance = 1e-14)
})

test_that("Beverton-Holt, weight and vectors", {
  sr <- process("stock_recruit", "beverton_holt")(
    NULL, list(log_B0 = log(150), log_h = log(0.6), log_sigma_r = 0),
    list(spawning_per_recruit = 1.5))
  expect_equal(unlist(sr[c("B0", "R0", "alpha", "beta")], use.names = FALSE),
               c(150, 100, 120, 30), tolerance = 1e-12)
  # R0 at B0 and h R0 at a fifth of it; the unfished stock maintains R0.
  expect_equal(sr$recruits(c(150, 30)), c(100, 60), tolerance = 1e-12)
  expect_equal(sr$equilibrium(1.5), 100, tolerance = 1e-12)
  expect_equal(process("length_weight", "power")(c(10, 20), list(lw_a = 1e-5, lw_b = 3), NULL),
               1e-5 * c(10, 20)^3)
  for (q in c("natural_mortality", "maturity", "fecundity", "weight", "sex_ratio",
              "spawning_potential")) {
    expect_identical(process(q, "vector")(1:2, list(v = c(0.3, 0.4)), list()), c(0.3, 0.4))
  }
})

test_that("a vector at length is converted by the key, by its basis and not its length", {
  # Bins 0-20-40-60, mean lengths 20 and 40, SD 10.
  P <- stats::pnorm
  key <- cbind(c(P(0) - P(-2), P(2) - P(0), P(4) - P(2)),
               c(P(-2) - P(-4), P(0) - P(-2), P(2) - P(0)))
  key <- key / rep(colSums(key) + 1e-12, each = 3)
  expect_equal(get_pla(c(0, 20, 40), c(20, 40, 60), c(20, 40), c(10, 10)), key,
               tolerance = 1e-14)
  expect_equal(.opal_engine_at_age(key, c(0.4, 0.2, 0.1)),
               c(sum(key[, 1] * c(0.4, 0.2, 0.1)), sum(key[, 2] * c(0.4, 0.2, 0.1))))

  # A length grid with as many bins as age classes: only `basis` says which one M is at.
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "length_bin_count")]] <- 6L
  cfg$settings$value[[which(cfg$settings$setting == "length_bin_width")]] <- 20
  at_age <- .opal_engine_inputs(cfg)
  at_age$constants$M <- seq(0.1, 0.35, by = 0.05)
  at_length <- at_age
  at_length$versions$basis[at_length$versions$quantity == "natural_mortality"] <- "length"
  a <- .opal_engine_curves(at_age$parameters, at_age)$biology[[1]]
  l <- .opal_engine_curves(at_length$parameters, at_length)$biology[[1]]
  expect_identical(dim(a$key[[1]]$value), c(6L, 6L))
  expect_identical(c(a$natural_mortality), at_age$constants$M)
  expect_equal(c(l$natural_mortality), colSums(l$key[[1]]$value * at_age$constants$M),
               tolerance = 1e-14)
})

test_that("a curve is made once per version, and a key once per growth", {
  e <- .opal_engine_inputs(engine_late_mortality())
  expect_identical(nrow(e$biology), 2L)
  calls <- new.env()
  calls$n <- c(key = 0, sel = 0)
  key <- get_pla
  logistic <- sel_logistic
  local_mocked_bindings(
    get_pla = function(...) { calls$n["key"] <- calls$n["key"] + 1; key(...) },
    sel_logistic = function(...) { calls$n["sel"] <- calls$n["sel"] + 1; logistic(...) })
  curves <- .opal_engine_curves(e$parameters, e)
  expect_identical(calls$n, c(key = 1, sel = 2))
  M <- lapply(curves$biology, function(b) c(b$natural_mortality))
  expect_equal(M, list(rep(0.2, 6), rep(0.4, 6)))
  expect_identical(curves$selectivity[[1]], curves$selectivity[[2]])
})

test_that("growth has the ages of the model, and in an import those from one step on", {
  length_at <- function(age) 20 + 60 * (1 - exp(-0.3 * (age - 1))) / (1 - exp(-0.3 * 4))
  cfg <- engine_config()
  cfg$settings$value[[which(cfg$settings$setting == "min_age")]] <- 5
  e <- .opal_engine_inputs(cfg)
  expect_identical(e$options$first_age, 5)
  # 20 at age 1 and 80 at age 5, k 0.3, for the ages 5 to 10.
  expect_equal(.opal_engine_curves(e$parameters, e)$biology[[1]]$length[, 1], length_at(5:10),
               tolerance = 1e-12)
  # An import has the ages 1 to 6 of growth for the classes 5 to 10 (#360).
  e <- engine_quiet(.opal_engine_inputs(engine_import(engine_config(), 5)))
  expect_identical(e$options$first_age, 5)
  expect_equal(.opal_engine_curves(e$parameters, e)$biology[[1]]$length[, 1], length_at(1:6),
               tolerance = 1e-12)
})

test_that("rows of biology with one growth and two variabilities have two keys", {
  e <- .opal_engine_inputs(engine_late("growth_variability", c(0.2, 0.2)))
  expect_identical(e$biology$growth[1], e$biology$growth[2])
  b <- .opal_engine_curves(e$parameters, e)$biology
  expect_equal(c(b[[2]]$sd / b[[2]]$length), rep(0.2, 6), tolerance = 1e-12)
  # The CV goes from 0.1 at 20 to 0.12 at 80 (age 5) and stays there.
  expect_equal(b[[1]]$sd / b[[1]]$length, pmin(0.1 + 0.02 * (b[[1]]$length - 20) / 60, 0.12),
               tolerance = 1e-12)
  expect_gt(max(abs(b[[1]]$key[[1]]$value - b[[2]]$key[[1]]$value)), 0.01)
})

test_that("spawning potential: given, or sex ratio x maturity x fecundity", {
  potential <- function(...) {
    e <- .opal_engine_inputs(engine_config(engine_biology(...)))
    c(.opal_engine_curves(e$parameters, e)$biology[[1]]$spawning_potential)
  }
  # The youngest class does not spawn (R23).
  expect_equal(potential(spawning_potential = data.frame(age = 1:6, value = 2:7)),
               c(0, 3:7))
  expect_equal(potential(maturity = data.frame(age = 1:6, value = 1:6 / 10),
                         fecundity = data.frame(age = 1:6, value = 7:2),
                         sex_ratio = data.frame(age = 1:6, value = rep(c(0.5, 0.25), 3))),
               c(0, 0.25 * 0.2 * 6, 0.5 * 0.3 * 5, 0.25 * 0.4 * 4, 0.5 * 0.5 * 3, 0.25 * 0.6 * 2))
})

test_that("curves at length are taken at the midpoints of the bins, then at age by the key", {
  e <- .opal_engine_inputs(engine_config())
  e$parameters$par_sel[1:2] <- c(0.3, -0.5)
  curves <- .opal_engine_curves(e$parameters, e)
  key <- curves$biology[[1]]$key[[1]]$value
  mid <- seq(15, 95, by = 10)
  expect_equal(c(curves$biology[[1]]$weight), colSums(key * 1e-5 * mid^3), tolerance = 1e-12)
  a <- e$removals$selectivity[e$removals$fleet == "a"][1]
  expect_equal(c(curves$selectivity[[1]][[a]]),
               colSums(key * sel_logistic(mid, e$parameters$par_sel[1:6])), tolerance = 1e-12)
  # Maturity at length: 1 from the bin 50-60 on.
  k <- e$versions$version[e$versions$quantity == "maturity"]
  e$versions$basis[k] <- "length"
  e$constants$maturity <- rep(0:1, c(4, 5))
  e$version_values <- rbind(e$version_values[e$version_values$version != k, ],
                            data.frame(version = k, index = 1:9, parameter = "maturity",
                                       position = 1:9))
  expect_equal(.opal_engine_curves(e$parameters, e)$biology[[1]]$spawning_potential[-1],
               colSums(key[5:9, ])[-1], tolerance = 1e-12)
})

test_that("a form's function that returns something else is an error that names it", {
  forms <- .opal_forms
  e <- .opal_engine_inputs(engine_config(engine_biology(
    weight = data.frame(age = 1:6, value = 1:6))))
  fails <- function(quantity, form, engine, message) {
    changed <- forms
    changed[[quantity]]$forms[[form]]$engine <- engine
    local_mocked_bindings(.opal_forms = changed)
    error <- expect_error({
      .opal_engine_curves(e$parameters, e)
      .opal_engine_curve(which(e$versions$quantity == "stock_recruit"), NULL, e$parameters, e,
                         list(spawning_per_recruit = 1))
    }, "has to return")
    text <- conditionMessage(error)
    expect_match(text, sprintf("form \"%s\" of %s (version '", form, quantity), fixed = TRUE)
    expect_match(text, message, fixed = TRUE)
  }
  values <- function(n) function(x, par, options) rep(0.5, n)
  # R would recycle 1, 2 and 3 values, and 12 would make twelve classes.
  for (n in c(1, 2, 3, 4, 12)) {
    for (quantity in c("natural_mortality", "maturity", "weight")) {
      fails(quantity, "vector", values(n), paste("each of its 6 points, not", n))
    }
  }
  # Selectivity here is at the midpoints of the nine length bins.
  fails("selectivity_length", "logistic", values(2), "each of its 9 points, not 2")
  fails("natural_mortality", "vector", function(x, par, options) list(x), "not a list")
  fails("growth_variability", "cv", values(5), "each of its 6 points, not 5")

  growth <- function(...) function(x, par, options) {
    utils::modifyList(list(length = 10 * x, reference_age = list(1, 5),
                           reference_length = list(10, 50)), list(...))
  }
  fails("growth", "von_bertalanffy", growth(reference_length = NULL),
        "missing: reference_length.")
  fails("growth", "von_bertalanffy", function(x, par, options) 10 * x,
        "missing: length, reference_age and reference_length.")
  fails("growth", "von_bertalanffy", growth(length = 1:5), "each of the 6 ages, not 5")
  fails("growth", "von_bertalanffy", growth(reference_age = 1), "two reference ages")
  fails("stock_recruit", "beverton_holt",
        function(x, par, options) list(B0 = 1, R0 = 1, alpha = 1, beta = 1),
        "missing: recruits and equilibrium.")

  # The check reads no value: a form with it is on the tape.
  changed <- forms
  changed$growth$forms$von_bertalanffy$engine <- function(x, par, options) {
    growth(length = x * exp(par$log_L1))(x, par, options)
  }
  local_mocked_bindings(.opal_forms = changed)
  F <- RTMB::MakeTape(function(p) {
    .opal_engine_curves(replace(e$parameters, "log_L1", list(p)), e)$biology[[1]]$length
  }, log(20))
  expect_equal(F$jacobian(log(20))[, 1], 20 * 1:6)
})

test_that("a vector with one value and no basis is that value at every age", {
  cfg <- engine_config(engine_biology(natural_mortality = 0.3))
  mortality <- function(table) table$quantity == "natural_mortality"
  cfg$parameters <- cfg$parameters[!(mortality(cfg$parameters) & cfg$parameters$index > 1), ]
  cfg$versions$basis[mortality(cfg$versions)] <- NA
  # Setup takes it; the model of 0.2.0 stops.
  setup <- engine_quiet(opal_setup(cfg))
  e <- engine_quiet(.opal_engine_inputs(setup$config))
  expect_equal(e$constants$M, 0.3)
  M <- .opal_engine_curves(e$parameters, e)$biology[[1]]$natural_mortality
  expect_equal(c(M), rep(0.3, 6))
  # The same as six values.
  six <- .opal_engine_inputs(engine_config(engine_biology(natural_mortality = 0.3)))
  expect_equal(.opal_engine_curves(e$parameters, e)$biology[[1]],
               .opal_engine_curves(six$parameters, six)$biology[[1]])
})

test_that("a curve that several rows of biology use is that of its own growth and key", {
  # Growth changes in step 3 and its variability in step 4: rows (growth 1, CV 0.1),
  # (growth 2, CV 0.1) and (growth 2, CV 0.3).
  cfg <- engine_late("growth_variability", c(0.3, 0.3), from = 4L, cfg = engine_late(
    "growth", c(40, 80, 0.3, 1, 5), cfg = engine_config(engine_biology(growth_cv = c(0.1, 0.1)))))
  e <- .opal_engine_inputs(cfg)
  expect_identical(nrow(e$biology), 3L)
  expect_identical(e$biology$growth[2], e$biology$growth[3])
  expect_identical(e$biology$growth_variability[1], e$biology$growth_variability[2])
  # M is 4 / (mean length at age). Maturity at length is 0 below 60 cm and 1 above.
  forms <- .opal_forms
  forms$natural_mortality$forms$by_length <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, options) 4 / options$length)
  local_mocked_bindings(.opal_forms = forms)
  e$versions$form[e$biology$natural_mortality[1]] <- "by_length"
  v <- e$biology$maturity[1]
  e$versions$form[v] <- "vector"
  e$versions$basis[v] <- "length"
  e$constants$by_hand <- rep(0:1, c(5, 4))
  e$version_values <- rbind(e$version_values[e$version_values$version != v, ], data.frame(
    version = v, index = 1:9, parameter = "by_hand", position = 1:9))
  e$options$spawning_classes <- "all"
  biology <- .opal_engine_curves(e$parameters, e)$biology
  # Classes of 10 cm from 10 to 100 cm; L1 at age 1 and L2 = 80 at age 5, k 0.3.
  gone <- (1 - exp(-0.3 * 0:5)) / (1 - exp(-0.3 * 4))
  L1 <- c(20, 40, 40)
  cv <- c(0.1, 0.1, 0.3)
  for (b in 1:3) {
    L <- L1[b] + (80 - L1[b]) * gone
    key <- vapply(1:6, function(a) {
      p <- diff(pnorm(seq(10, 100, by = 10), L[a], cv[b] * L[a]))
      p / sum(p)
    }, numeric(9))
    label <- paste("row", b)
    expect_equal(c(biology[[b]]$natural_mortality), 4 / L, tolerance = 1e-10, label = label)
    expect_equal(c(biology[[b]]$weight), colSums(key * 1e-5 * seq(15, 95, by = 10)^3),
                 tolerance = 1e-10, label = label)
    expect_equal(c(biology[[b]]$spawning_potential), colSums(key[6:9, ]), tolerance = 1e-10,
                 label = label)
  }
})

test_that("a selectivity form without parameters gets an empty vector", {
  forms <- .opal_forms
  forms$selectivity_length$forms$none <- .opal_form_entry(
    "selectivity", engine = function(x, par) {
      rep(if (identical(par, numeric())) 1 else 0, length(x))
    })
  local_mocked_bindings(.opal_forms = forms)
  e <- .opal_engine_inputs(engine_config())
  v <- which(e$versions$quantity == "selectivity_length")
  e$versions$form[v] <- "none"
  e$version_values <- e$version_values[!e$version_values$version %in% v, ]
  curves <- .opal_engine_curves(e$parameters, e)
  a <- e$selectivity$selectivity[match(v[1], e$selectivity$at_length)]
  expect_equal(c(curves$selectivity[[1]][[a]]), rep(1, 6), tolerance = 1e-10)
})

test_that("the store of curves makes a selectivity once and keeps weights at length apart", {
  # Two keys from two variabilities of growth, and two fleets: two curves at length, not four.
  e <- .opal_engine_inputs(engine_late("growth_variability", c(0.2, 0.2)))
  n <- 0L
  logistic <- sel_logistic
  local_mocked_bindings(sel_logistic = function(...) {
    n <<- n + 1L
    logistic(...)
  })
  .opal_engine_curves(e$parameters, e)
  expect_identical(n, 2L)
  # a is 1e-5, then 2e-5.
  e <- .opal_engine_inputs(engine_late("length_weight", c(2e-5, 3)))
  biology <- .opal_engine_curves(e$parameters, e)$biology
  expect_equal(biology[[2]]$weight, 2 * biology[[1]]$weight, tolerance = 1e-12)
})

test_that("setup's M reads mean length at age", {
  forms <- .opal_forms
  forms$natural_mortality$forms$by_length <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, options) 10 / options$length)
  local_mocked_bindings(.opal_forms = forms)
  e <- .opal_engine_inputs(engine_config())
  e$versions$form[e$biology$natural_mortality] <- "by_length"
  # L1 = 20 at age 1, L2 = 80 at age 5, k = 0.3.
  L <- 20 + 60 * (1 - exp(-0.3 * 0:5)) / (1 - exp(-0.3 * 4))
  expect_equal(.opal_engine_mortality_at_start(e)[[1]], 10 / L, tolerance = 1e-12)
})
