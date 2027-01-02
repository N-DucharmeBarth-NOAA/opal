# The one-page report of a fit, opal_fit_summary() (#398).

summary_fit <- local({
  kept <- NULL
  function() {
    if (is.null(kept)) {
      kept <<- s301_quiet(opal_fit(s301_object(
        s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)),
        newton_steps = 5L))
    }
    kept
  }
})

test_that("the parts are those of the functions that make them", {
  x <- summary_fit()
  s <- s301_quiet(opal_fit_summary(x))
  expect_named(s, c("model", "convergence", "attention", "data_fit", "objective", "parameters", "notes",
                    "stock"))
  e <- s301_quiet(opal_estimates(x, deviations = FALSE))
  expect_equal(as.data.frame(s$parameters), as.data.frame(e))
  expect_equal(s$objective, opal_data_weights(x))
  all <- opal_estimates(x, sdreport = FALSE, fixed = TRUE)
  expect_identical(s$model$estimated, length(x$fit$opt$par))
  expect_identical(s$model$random, 0L)
  expect_identical(s$model$estimated + s$model$fixed,
                   sum(!grepl("^unused_", all$slot)))
  expect_identical(s$model$fleets, c("a", "srv"))
  expect_match(s$model$years, "2001 to 2005, annual steps")
  expect_identical(s$convergence$max_gradient, x$validation$fit$metrics$max_gradient_kkt)
  # What is fixed is said, in the units of the configuration.
  expect_identical(s$model$assumed, c(steepness = "0.750", "natural mortality" = "0.223 to 0.693 per year",
                                      sigma_r = "0.600"))
})

test_that("the options choose the rows of the table, not what is looked at", {
  x <- summary_fit()
  deviations <- opal_fit_summary(x, se = FALSE, deviations = TRUE)
  expect_true(any(grepl("deviation", deviations$parameters$label)))
  expect_true(all(is.na(deviations$parameters$se)))
  expect_true("fixed" %in% opal_fit_summary(x, se = FALSE, fixed = TRUE)$parameters$status)
  # A deviation with a large gradient is named though deviations are not in the table.
  e <- as.data.frame(opal_estimates(x, sdreport = FALSE, fixed = TRUE))
  k <- which(e$year == 2003 & e$status == "estimated")
  e$gradient[k] <- 0.5
  e$gradient_ok[k] <- FALSE
  expect_identical(.opal_summary_attention(x, e)$label, "recruitment_deviation[2003]")
  e$gradient_ok[k] <- TRUE
  expect_identical(nrow(.opal_summary_attention(x, e)), 0L)
  # Without a standard error although others have one, and very uncertain.
  e$se[e$status == "estimated"] <- 0.1
  e$se_method[e$label == "B0"] <- "delta"
  e$se[k] <- NA
  e$se[e$label == "B0"] <- 1.1 * e$estimate[e$label == "B0"]
  a <- .opal_summary_attention(x, e)
  expect_setequal(a$label, c("recruitment_deviation[2003]", "B0"))
  expect_match(a$why[a$label == "B0"], "very uncertain")
  expect_match(a$why[a$label != "B0"], "no standard error")
  e$se[e$label == "B0"] <- 0.9 * e$estimate[e$label == "B0"]
  expect_identical(.opal_summary_attention(x, e)$label, "recruitment_deviation[2003]")
  # A share near 0 has a large relative error and says nothing by it.
  e$estimate[e$label == "B0"] <- 0.01
  e$se[e$label == "B0"] <- 0.05
  e$upper[e$label == "B0"] <- 1
  expect_identical(.opal_summary_attention(x, e)$label, "recruitment_deviation[2003]")
})

test_that("a deviation left out of the table is still looked at", {
  x <- s301_attach(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1),
                   shift = 0.3)
  s <- opal_fit_summary(s301_quiet(opal_check(x)), se = FALSE)
  expect_false(any(grepl("deviation", s$parameters$label)))
  expect_match(s$attention$label, "recruitment_deviation", all = FALSE)
})

test_that("an estimated curve that leaves the grid is named", {
  cfg <- spec348_config()
  fit <- spec348_attach(s301_object(cfg, engine = "event_walk"))
  e <- as.data.frame(opal_estimates(fit, sdreport = FALSE, fixed = TRUE))
  before <- .opal_summary_off_grid(fit)
  i <- e[e$label == "Long line A:l50", ]
  # From its start to 150 cm.
  slope <- (i$estimate - i$lower) /
    (fit$fit$opt$par[match(i$engine_name, spec348_names(fit$fit$opt$par))] -
       fit$bounds$lower[match(i$engine_name, spec348_names(fit$fit$opt$par))])
  shift <- stats::setNames((150 - i$estimate) / unname(slope), i$engine_name)
  far <- spec348_attach(s301_object(cfg, engine = "event_walk"), shift)
  after <- .opal_summary_off_grid(far)
  expect_false(any(grepl("outside the range", before$why)))
  k <- after$label == "Long line A:l50"
  expect_match(after$why[k], "^150 cm, outside the range")
  expect_match(.opal_summary_attention(far, e)$why, "outside the range", all = FALSE)
})

test_that("the page is printed with the stock last, for both engines and with random effects", {
  x <- summary_fit()
  text <- utils::capture.output(print(s301_quiet(opal_fit_summary(x))))
  heads <- match(c("Convergence", "Parameters that need attention", "Objective", "Parameters",
                   "Fit to the data"), text)[c(1, 2, 5, 3, 4)]
  expect_false(anyNA(heads))
  expect_false(is.unsorted(heads))
  # What the numbers below the heading mean.
  expect_match(text[heads[3] + 1L], "^Near 1: .* Above 1: fits worse")
  expect_lt(length(text), 50L)
  expect_lt(max(nchar(text)), 120L)
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  s <- s301_quiet(opal_fit_summary(old, se = FALSE))
  expect_output(print(s), "log_B0")
  # An unchecked fit without standard errors: no gradient, and the page does not say all is well.
  page <- paste(utils::capture.output(print(s)), collapse = "\n")
  expect_match(page, "attention\nGradients and estimates at a bound are not known")
  expect_match(page, "Uncertain estimates cannot be named without standard errors")
  expect_no_match(page, "None")
  expect_false(any(grepl("not known", text)))
  cfg <- s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))
  random <- s301_attach(cfg)
  s <- s301_quiet(opal_fit_summary(random, se = FALSE))
  expect_identical(s$model$random, 5L)
  expect_output(print(s), "marginal objective")
  expect_output(print(s), "Left out: 5 deviations")
})

test_that("fleets and indices have their names on the engine of 0.2.0 too", {
  x <- s301_attach(s301_object(s301_config(estimate = "B0"), engine = "0.2.0"))
  o <- opal_fit_summary(x, se = FALSE)$objective
  expect_identical(o$target[o$component == "index"], "cpue")
  cfg <- spec348_config()
  o <- opal_fit_summary(spec348_attach(spec348_obj(cfg)), se = FALSE)$objective
  expect_identical(o$target[o$component == "length_composition"], spec348_fleets)
  # In the order of the fleets, though the last one has the first sample.
  d <- spec348_data()
  first <- d$compositions$fleet == spec348_fleets[3] | d$compositions$year > 2001
  d$compositions <- d$compositions[first, ]
  d <- spec348_quiet(opal_data(catch = d$catch, indices = d$indices, compositions = d$compositions))
  x <- spec348_attach(s301_object(spec348_config(d)))
  expect_identical(opal_fit_summary(x, se = FALSE)$data_fit$compositions$fleet, spec348_fleets)
})

test_that("missing standard errors are explained on the page, and bad input is refused", {
  # Standard errors of the start, far from the optimum, are not given.
  x <- s301_attach(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1),
                   shift = 0.3)
  expect_silent(s <- opal_fit_summary(x))
  expect_true(all(is.na(s$parameters$se)))
  expect_match(s$notes, "^opal_estimates.*are NA", all = FALSE)
  # The first sentence of it on the page.
  text <- paste(utils::capture.output(print(s)), collapse = " ")
  expect_match(text, "No standard errors: the Hessian at the fitted point is not positive definite\\.")
  expect_no_match(text, "are NA")
  expect_error(opal_fit_summary(x, se = NA), class = "opal_fit_summary_argument")
  expect_error(opal_fit_summary(x, selectivity = "no"), class = "opal_fit_summary_argument")
  expect_error(opal_fit_summary(s301_object(s301_config())), "opal_fit",
               class = "opal_fit_summary_argument")
})

test_that("the fit to the data: one line for each data set, the same on both engines", {
  flat <- fit_samples(c(2001, 2002, 2004), cbind(c(2, 30, 20, 40, 7, 1), c(1, 7, 40, 20, 30, 2)))
  cfg <- fit_config(flat, distribution = "dirichlet_multinomial", theta = 9)
  cfg <- s301_quiet(parameter_values(cfg, "index_extra_sd", init = 0.2, estimate = TRUE))
  x <- lapply(c("event_walk", "0.2.0"), function(e) s301_attach(s301_object(cfg, engine = e)))
  d <- lapply(x, function(x) s301_quiet(opal_fit_summary(x, se = FALSE))$data_fit)
  f <- get_index_fit(x[[1]])
  expect_identical(d[[1]]$index$n, 5L)
  expect_equal(d[[1]]$index$residual_sd, stats::sd(log(f$observed / f$expected) / f$sd_log_total))
  expect_equal(d[[1]]$index$extra_sd, 0.2)
  m <- get_mean_size_fit(x[[1]], by = "fleet")
  expect_equal(d[[1]]$compositions$variance, m$variance)
  expect_equal(d[[1]]$compositions$theta, 9)
  expect_equal(d[[2]], d[[1]], tolerance = 1e-6)
  text <- .opal_summary_data_lines(d[[1]])
  expect_match(text[1], "index +observations +SD of residuals +extra SD$")
  expect_match(text[2], "^cpue +5 +[0-9.]+ +0.20$")
  expect_match(text[4], "length +a +3 +[0-9.]+ +9.00$")
  # Weight 0 is said, and a model without compositions has no such lines.
  off <- s301_attach(s301_quiet(weights(cfg, "length_composition", lambda = 0)))
  expect_match(.opal_summary_data_lines(opal_fit_summary(off, se = FALSE)$data_fit), "not fitted", all = FALSE)
  expect_null(opal_fit_summary(summary_fit(), se = FALSE)$data_fit$compositions)
})

test_that("places and shares have limits of their own, and good fits nothing to name", {
  skip_on_cran()
  cfg <- setup_legacy_config("opakapaka")
  x <- engine_quiet(opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5))
  s <- opal_fit_summary(x)
  expect_identical(nrow(s$attention), 0L)
  expect_output(print(s), "attention\nNone\n")
  e <- as.data.frame(opal_estimates(x, fixed = TRUE))
  limit <- .opal_summary_se_limit(x, e)
  span <- .opal_sel_grids(x$config)$selectivity_length$span
  expect_equal(limit[e$label %in% c("fleet_1:l50", "fleet_3:peak")], rep(span / 4, 2))
  expect_equal(limit[e$label == "fleet_3:end"], 0.3)
  expect_equal(limit[e$label == "B0"], e$estimate[e$label == "B0"])
  named <- function(label, se) {
    e$se[e$label == label] <- se
    .opal_summary_attention(x, e)$label
  }
  expect_identical(named("fleet_1:l50", span / 4 * 1.01), "fleet_1:l50")
  expect_length(named("fleet_1:l50", span / 4 * 0.99), 0L)
  expect_identical(named("fleet_3:end", 0.31), "fleet_3:end")
  expect_length(named("fleet_3:end", 0.29), 0L)
  # Selectivity is off the page, its number is said, and what needs attention is named.
  expect_false(any(s$parameters$parameter %in% "selectivity"))
  expect_output(print(s), "and 5 estimates of selectivity")
  expect_identical(sum(opal_fit_summary(x, se = FALSE, selectivity = TRUE)$parameters$parameter ==
                         "selectivity"), 5L)
  e$se[e$label == "fleet_1:l50"] <- 500
  s$attention <- .opal_summary_attention(x, e)
  expect_output(print(s), "1 of those left out needs attention, see above")
})

test_that("a Hessian that is not positive definite: said, with the parameters", {
  x <- summary_fit()
  s <- opal_fit_summary(x, se = FALSE)
  expect_output(print(s), "Hessian positive definite")
  s$convergence$positive_hessian <- FALSE
  expect_output(print(s), "Hessian not positive definite")
  s$convergence$positive_hessian <- NA
  expect_output(print(s), "Hessian not looked at")
  # Without a density nothing informs the last deviation, and opal_check() stores its name.
  bad <- s301_fit(s301_config(estimate = c("B0", "recruitment_deviation")))
  expect_identical(bad$validation$fit$metrics$positive_hessian, FALSE)
  s <- s301_quiet(opal_fit_summary(bad))
  expect_identical(s$attention$label, "recruitment_deviation[2005]")
  expect_match(s$attention$why, "cannot estimate")
  expect_output(print(s), "1 of those left out needs attention")
})

test_that("long lists are cut with their number, the total is the objective, random effects are judged", {
  x <- summary_fit()
  s <- opal_fit_summary(x, se = FALSE)
  s$attention <- data.frame(label = paste0("p", 1:13), why = "at a bound")
  text <- utils::capture.output(print(s))
  expect_match(text, "p10: at a bound", all = FALSE)
  expect_false(any(grepl("p11", text)))
  expect_match(text, "and 3 more", all = FALSE)
  expect_match(text, sprintf("^Total %.1f$", x$fit$opt$objective), all = FALSE)
  expect_false(any(grepl("%", text)))
  cfg <- s301_random(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1))
  random <- s301_attach(cfg)
  e <- as.data.frame(opal_estimates(random, sdreport = FALSE, fixed = TRUE))
  e$se[e$status != "fixed"] <- 0.1
  e$se[e$status == "random"][2] <- NA
  expect_identical(.opal_summary_attention(random, e)$label, "recruitment_deviation[2002]")
})

test_that("the size of the stock: that of get_ssb(), at the end, with the errors of the fit", {
  x <- summary_fit()
  s <- opal_fit_summary(x, se = FALSE)
  r <- get_ssb(x)
  of <- function(quantity, step = max(r$step)) r$value[r$quantity == quantity & r$step == step]
  expect_equal(s$stock$value, c(exp(x$fit$parameters$log_B0), of("spawning_biomass"), of("static_depletion"),
                                of("dynamic_depletion")))
  expect_identical(s$stock$year, c(NA, 2006L, 2006L, 2006L))
  expect_true(all(is.na(s$stock$se)))
  x <- s301_quiet(opal_update(x, outputs = x$config$outputs))
  s <- opal_fit_summary(x, se = FALSE)
  d <- opal_derived(x, "outputs")
  d <- d[d$quantity == "static_depletion", ]
  expect_equal(s$stock$se[3], d$se[nrow(d)])
  expect_false(isTRUE(all.equal(d$se[nrow(d)], d$se[1])))
  text <- utils::capture.output(print(s))
  expect_gt(match("Size of the stock", text), match("Parameters", text))
  # The engine of 0.2.0 has the same, with the year where the fit has a configuration.
  old <- s301_attach(s301_object(x$config, engine = "0.2.0"))
  new <- s301_attach(s301_object(x$config))
  both <- lapply(list(old, new), function(x) opal_fit_summary(x, se = FALSE)$stock)
  expect_equal(both[[1]][c("year", "value")], both[[2]][c("year", "value")], tolerance = 1e-6)
})

test_that("models without a fixed effect have a table and a page", {
  # As scenarios of a grid, where nothing but random effects, or nothing at all, is estimated.
  random <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  base <- s301_config(estimate = "B0")
  grid <- s301_quiet(opal_grid(s301_object(base), list(
    fixed = s301_config(estimate = character()), random = random)))
  n <- c(fixed = 0L, random = 5L)
  for (name in names(n)) {
    x <- grid$models[[name]]
    e <- s301_quiet(opal_estimates(x, fixed = TRUE))
    expect_identical(sum(e$status != "fixed"), n[[name]])
    expect_true(all(c("start", "gradient", "gradient_ok") %in% names(e)))
    s <- s301_quiet(opal_fit_summary(x))
    expect_identical(c(s$model$estimated, s$model$random), c(0L, n[[name]]))
    text <- utils::capture.output(print(s))
    expect_match(text, "^0 parameters estimated", all = FALSE)
    expect_false(any(grepl("not known", text)))
  }
})

test_that("an estimate on its bound is named without a check, and the page says what it takes away", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  cfg$parameters$lower[cfg$parameters$parameter == "B0"] <- 650
  x <- s301_quiet(opal_fit(s301_object(cfg), check = FALSE))
  e <- opal_estimates(x, sdreport = FALSE)
  expect_identical(e$at_bound[match(c("B0", "cpue:catchability"), e$label)], c(TRUE, FALSE))
  expect_output(print(e), "AT A BOUND")
  cure <- "takes away all standard errors. Fix it at the bound"
  for (se in c(TRUE, FALSE)) {
    s <- s301_quiet(opal_fit_summary(x, se = se))
    expect_identical(s$attention$label, "B0")
    expect_identical(s$attention$why, "at a bound")
    text <- paste(trimws(utils::capture.output(print(s))), collapse = " ")
    expect_match(text, cure, fixed = TRUE)
  }
  # As it says: fixed at the bound and fitted again, there are standard errors.
  p <- cfg$parameters$parameter == "B0"
  cfg$parameters$init[p] <- 650
  cfg$parameters$estimate[p] <- FALSE
  s <- opal_fit_summary(s301_fit(cfg))
  expect_true(s$convergence$se_known)
  text <- paste(trimws(utils::capture.output(print(s))), collapse = " ")
  expect_no_match(text, "takes away|cannot be named")
  # Nothing at a bound, looked at without a check.
  free <- s301_quiet(opal_fit(s301_object(s301_config(estimate = "B0")), check = FALSE))
  expect_output(print(opal_fit_summary(free, se = FALSE)), "None found; see Convergence")
})
