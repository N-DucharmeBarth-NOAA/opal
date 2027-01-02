# The plots of the stock on the new engine (#311).

stock_models <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      cfg <- setup_legacy_config("opakapaka")
      kept <<- list(new = engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk"))),
                    old = engine_quiet(opal_build(opal_obj(opal_setup(cfg)))))
    }
    kept
  }
})

test_that("both engines give the same plots", {
  skip_on_cran()
  m <- stock_models()
  columns <- list(
    plot_biomass_spawning = c("year", "value"), plot_recruitment = c("year", "value", "R0"),
    plot_catch = c("year", "fishery", "obs", "pred"), plot_initial_numbers = c("age", "value"),
    plot_natural_mortality = c("age", "value"), plot_hrate = c("year", "age", "value"))
  for (f in names(columns)) {
    frames <- lapply(m, function(x) {
      d <- as.data.frame(engine_quiet(getExportedValue("opal", f)(x))$data)[columns[[f]]]
      d <- d[do.call(order, unname(as.list(d[intersect(c("fishery", "year", "age"), names(d))]))), ]
      if (!is.null(d$fishery)) d$fishery <- as.character(d$fishery)
      d
    })
    expect_equal(frames$new, frames$old, tolerance = 1e-10, ignore_attr = "row.names", info = f)
  }
  # Labels too, and both in one plot.
  for (f in c("plot_biomass_spawning", "plot_recruitment", "plot_natural_mortality")) {
    plots <- lapply(m, function(x) engine_quiet(getExportedValue("opal", f)(x)))
    expect_identical(plots$new$labels$y, plots$old$labels$y, info = f)
  }
  p <- plot_biomass_spawning(m, labels = c("new", "old"), relative = FALSE)
  expect_equal(p$data$value[p$data$Model == "new"], p$data$value[p$data$Model == "old"],
               tolerance = 1e-10)
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("the band is the 95% interval of the stored standard errors", {
  skip_on_cran()
  cfg <- mcmc_config()
  fit <- s301_fit(cfg)
  # Recruitment is not in the default table of outputs, and an object without a fit has no errors.
  for (plain in list(plot_recruitment(fit), plot_biomass_spawning(s301_object(cfg)))) {
    expect_true(all(is.na(plain$data$low)) && !any(plain$data$no_se))
    expect_false(any(vapply(ggplot2::ggplot_build(plain)$data, function(d) "ymin" %in% names(d), NA)))
  }
  calculated <- s301_quiet(plot_biomass_spawning(fit))
  out <- fit$config$outputs
  out$adreport[out$quantity == "recruitment"] <- TRUE
  fit <- s301_quiet(opal_update(fit, outputs = out))
  d <- opal_derived(fit, "outputs")
  draw <- list(spawning_biomass = plot_biomass_spawning(fit, relative = FALSE),
               static_depletion = plot_biomass_spawning(fit), recruitment = plot_recruitment(fit))
  # A fit that does not store them gives the same band.
  expect_null(s301_fit(cfg)$derived$outputs)
  expect_equal(calculated$data, draw$static_depletion$data, tolerance = 1e-9)
  # And it says so once in a session.
  local({
    said <- .opal_cache_state$outputs_said
    withr::defer(.opal_cache_state$outputs_said <- said)
    .opal_cache_state$outputs_said <- FALSE
    bare <- fit
    bare$derived$outputs <- NULL
    expect_message(plot_biomass_spawning(bare), class = "opal_outputs_calculated")
  })
  for (quantity in names(draw)) {
    k <- d[d$quantity == quantity, ]
    million <- if (quantity == "recruitment") 1000 else 1
    p <- draw[[quantity]]$data
    expect_equal(p$value * million, k$value, tolerance = 1e-9, info = quantity)
    expect_equal(log(p$high / p$low), 2 * 1.959964 * k$se / k$value, tolerance = 1e-6, info = quantity)
    # A depletion that starts at 1 is known there: it has no interval.
    known <- is.na(k$se)
    expect_identical(which(known), if (quantity == "static_depletion") 1L else integer())
    expect_equal(sqrt(p$high * p$low)[!known], p$value[!known], info = quantity)
    expect_no_error(ggplot2::ggplot_build(draw[[quantity]]))
  }
  expect_equal(plot_biomass_spawning(fit, relative = FALSE, scale = 10)$data$high,
               draw$spawning_biomass$data$high / 10)
  # Each of two models has its own band, in its own colour.
  other <- fit
  other$derived$outputs$result$se <- 2 * other$derived$outputs$result$se
  stored <- list(A = fit, B = other)
  two <- local({
    local_mocked_bindings(.opal_plot_se = function(x, quantity) {
      d <- x$derived$outputs$result
      d <- d[d$quantity == quantity, ]
      stats::setNames(d$se, d$step)
    })
    plot_recruitment(stored, labels = c("A", "B"))
  })
  drawn <- ggplot2::ggplot_build(two)$data
  expect_length(drawn, 4L)
  width <- function(d) log(d$ymax / d$ymin)
  expect_equal(width(drawn[[3]]), 2 * width(drawn[[2]]), tolerance = 1e-9)
  expect_identical(c(unique(drawn[[2]]$fill), unique(drawn[[3]]$fill)),
                   unname(.opal_label_colours(c("A", "B"))))
  # Colours are checked before the band takes one.
  expect_error(plot_biomass_spawning(fit, colours = "red"), "unique name for every colour")
})

test_that("source = \"mcmc\" draws the median and the central 95% of the draws", {
  skip_on_cran()
  x <- mcmc_attach(s301_object(mcmc_config()))
  d <- get_ssb(x, source = "mcmc")
  d <- d[d$quantity == "static_depletion" & d$step == 4, ]
  p <- plot_biomass_spawning(x, source = "mcmc")$data
  expect_equal(unlist(p[4, c("low", "value", "high")], use.names = FALSE),
               unname(stats::quantile(d$value, c(0.025, 0.5, 0.975))))
  r <- plot_recruitment(x, source = "mcmc")
  expect_true(all(is.na(r$data$R0)))
  expect_no_warning(ggplot2::ggplot_build(r))
  expect_error(plot_recruitment(x, source = "draws"), "source")
  old <- s301_object(s301_config(), engine = "0.2.0")
  expect_error(plot_biomass_spawning(old, source = "mcmc"), class = "opal_new_engine_only")
})

test_that("natural mortality is that of the fit", {
  # A form that reads length, so that the estimated growth changes it: 10 over the length.
  forms <- .opal_forms
  forms$natural_mortality$forms$by_length <- .opal_form_entry(
    "natural_mortality", engine = function(x, par, options) 10 / options$length)
  local_mocked_bindings(.opal_forms = forms)
  x <- engine_quiet(opal_obj(opal_setup(engine_config(), engine = "event_walk")))
  e <- x$engine_inputs
  x$engine_inputs$versions$form[e$biology$natural_mortality] <- "by_length"
  start <- plot_natural_mortality(x)$data$value
  x$fit$parameters <- x$parameters
  x$fit$parameters$log_L1 <- x$parameters$log_L1 + log(1.2)
  fitted <- plot_natural_mortality(x)$data$value
  # The youngest class has the length L1.
  expect_equal(fitted[1], start[1] / 1.2, tolerance = 1e-6)
})

test_that("natural mortality is a rate for a year, and years choose harvest rates", {
  d <- engine_data()
  bio <- engine_biology(n_age = 12, growth = c(L1 = 45, L2 = 100, k = 0.3, A1 = 1, A2 = 5))
  cfg <- engine_config(bio, d, dt = 0.25)
  x <- engine_quiet(opal_obj(opal_setup(cfg, engine = "event_walk")))
  m <- plot_natural_mortality(x)
  expect_equal(m$data$value, rep(0.2, 12), tolerance = 1e-9)
  expect_equal(m$data$age, 1:12 / 4)
  old <- engine_quiet(opal_obj(opal_setup(cfg)))
  expect_equal(engine_quiet(plot_natural_mortality(old))$data$value, rep(0.2, 12), tolerance = 1e-9)
  h <- plot_hrate(x, years = 2003)
  expect_true(nrow(h$data) > 0 && all(floor(h$data$year) == 2003))
  # Partitions have panels.
  two <- data.frame(partition = c("female", "male"))
  expect_s3_class(.opal_plot_by_partition(two), "FacetWrap")
  expect_null(.opal_plot_by_partition(two[1, , drop = FALSE]))
  # The strip says how high the highest ridge is.
  strips <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$panel)
  expect_identical(strips(h), paste("Largest harvest rate", formatC(max(h$data$value), digits = 2L, format = "g")))
  expect_identical(strips(engine_quiet(plot_hrate(old, years = 2003))), strips(h))
  df <- .opal_plot_largest_rate(data.frame(value = c(0.1, 0.25, 0.9), by = c("s", "s", "r")), "by")
  expect_identical(levels(df$panel), c("s\nLargest harvest rate 0.25", "r\nLargest harvest rate 0.9"))
})

test_that("a time without an interval is a gap in the band, and a draw without a value one in both (#311)", {
  df <- data.frame(year = 1:5, value = 1, low = c(0.5, 0.5, NA, 0.5, 0.5), high = c(2, 2, NA, 2, 2),
                   Model = factor("A"))
  p <- ggplot2::ggplot(df) + .opal_plot_band(df, "A", NULL)
  drawn <- ggplot2::ggplot_build(p)$data[[1]]
  expect_identical(drawn$x, 1:5 + 0)
  expect_true(is.na(drawn$ymin[3]))
  withr::local_pdf(NULL)
  expect_no_warning(ggplot2::ggplotGrob(p))
  draws <- data.frame(t = rep(1:2, 3), step = rep(1:2, 3), quantity = "q", value = c(1, 2, NaN, 3, 5, 4))
  s <- .opal_plot_series(NULL, function(x, source) draws, "q", "mcmc")
  expect_true(all(is.na(s[1, c("low", "value", "high")])))
  expect_equal(s$value[2], 3)
})

test_that("a fit without valid standard errors says why it has no band (#311)", {
  cfg <- mcmc_config()
  bad <- s301_attach(cfg, shift = 0.2)
  bad <- s301_quiet(opal_update(bad, outputs = bad$config$outputs))
  expect_true(all(is.na(opal_derived(bad, "outputs")$se)))
  p <- plot_biomass_spawning(bad)
  expect_match(p$labels$caption, "no valid\nstandard errors")
  good <- s301_fit(cfg)
  expect_null(s301_quiet(plot_biomass_spawning(good))$labels$caption)
  two <- s301_quiet(plot_biomass_spawning(list(bad, good), labels = c("X", "Y")))
  expect_match(two$labels$caption, "No 95% interval for X:")
})

test_that("spawning output that is no biomass has no unit of it (#311)", {
  # A fecundity in the configuration, and that of the default.
  eggs <- s301_config(units = "t")
  unit <- get_ssb(engine_quiet(opal_obj(opal_setup(engine_config(), engine = "event_walk"))))$units[1]
  for (engine in c("event_walk", "0.2.0")) {
    p <- plot_biomass_spawning(s301_object(eggs, engine = engine), relative = FALSE)
    expect_identical(p$labels$y, "Spawning output (model units)")
    x <- engine_quiet(opal_obj(opal_setup(engine_config(), engine = engine)))
    expect_identical(plot_biomass_spawning(x, relative = FALSE)$labels$y,
                     sprintf("Spawning output (%s)", if (is.na(unit)) "model units" else unit))
    expect_identical(plot_biomass_spawning(x)$labels$y, "Spawning output / B0")
  }
})

test_that("a default fecundity is a biomass, and a record that says nothing is taken for one (#311)", {
  # Without `fecundity`: opal's default, the weight.
  bio <- biology(natural_mortality = 0.4, growth = c(Linf = 100, k = 0.4, t0 = 0), growth_cv = 0.1,
                 maturity = c(length_50 = 55, length_95 = 75), length_weight = c(a = 1e-5, b = 3),
                 steepness = 0.8)
  cfg <- engine_quiet(opal_config(engine_data(), dt = 1, catch_method = "harvest_rate", biology = bio))
  for (engine in c("event_walk", "0.2.0")) {
    x <- engine_quiet(opal_obj(opal_setup(cfg, engine = engine)))
    expect_identical(plot_biomass_spawning(x, relative = FALSE)$labels$y, "Spawning output (t)")
  }
  x$configuration$setup["b0_unit"] <- NULL
  expect_identical(.opal_plot_spawning_unit(x), "t")
})

test_that("an import whose fecundity is the weight has the unit of a biomass, in plot and table (#311)", {
  skip_on_cran()
  for (x in stock_models()) {
    expect_identical(plot_biomass_spawning(x, relative = FALSE)$labels$y, "Spawning output (t)")
  }
  expect_identical(unique(get_ssb(stock_models()$new)$units), c("t", NA))
  # With a spawning potential, as the yellowfin model has one, it is none.
  expect_false(.opal_spawning_is_biomass(setup_legacy_config("io_yft")))
})

test_that("a fit whose outputs cannot be calculated is drawn, with the reason (#311)", {
  x <- s301_fit(mcmc_config())
  x$derived$outputs <- NULL
  local_mocked_bindings(opal_derived = function(...) stop("no"))
  p <- plot_biomass_spawning(x)
  expect_match(p$labels$caption, "No 95% interval")
  expect_no_error(ggplot2::ggplot_build(p))
})
