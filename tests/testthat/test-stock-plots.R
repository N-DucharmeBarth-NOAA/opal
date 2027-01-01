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
  plain <- plot_biomass_spawning(fit)
  expect_true(all(is.na(plain$data$low)))
  expect_length(ggplot2::ggplot_build(plain)$data, 1L)
  out <- fit$config$outputs
  out$adreport[out$quantity == "recruitment"] <- TRUE
  fit <- s301_quiet(opal_update(fit, outputs = out))
  d <- opal_derived(fit, "outputs")
  draw <- list(spawning_biomass = plot_biomass_spawning(fit, relative = FALSE),
               static_depletion = plot_biomass_spawning(fit), recruitment = plot_recruitment(fit))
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
  two <- plot_recruitment(list(fit, fit), labels = c("A", "B"))
  expect_length(ggplot2::ggplot_build(two)$data, 4L)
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
})
