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
  expect_named(s, c("model", "convergence", "attention", "objective", "parameters", "notes", "stock"))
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
  r <- get_ssb(x)
  r <- r[r$step == max(r$step), ]
  expect_equal(s$stock$value[1], all$estimate[all$label == "B0"])
  expect_equal(s$stock$value[2], r$value[r$quantity == "spawning_biomass"])
  expect_equal(s$stock$value[3], s$stock$value[2] / s$stock$value[1])
  expect_equal(s$stock$value[4], r$value[r$quantity == "dynamic_depletion"])
  expect_identical(s$stock$year, c(NA, rep(r$year[1], 3)))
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
  e$se[e$label == "B0"] <- 1.1 * e$estimate[e$label == "B0"]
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
  expect_match(after$why, "l50 of 'Long line A' is 150", all = FALSE)
  expect_match(.opal_summary_attention(far, e)$why, "outside the range", all = FALSE)
})

test_that("the page is printed with the stock last, for both engines and with random effects", {
  x <- summary_fit()
  text <- utils::capture.output(print(s301_quiet(opal_fit_summary(x))))
  heads <- match(c("Convergence", "Parameters that need attention", "Objective", "Parameters",
                   "Size of the stock"), text)
  expect_false(anyNA(heads))
  expect_false(is.unsorted(heads))
  expect_lt(length(text), 50L)
  expect_lt(max(nchar(text)), 120L)
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  s <- s301_quiet(opal_fit_summary(old, se = FALSE))
  r <- opal_report(old)
  expect_equal(s$stock$value[1:2], c(as.vector(r$B0), utils::tail(r$spawning_biomass_y, 1)))
  expect_output(print(s), "log_B0")
  # An unchecked fit without standard errors: no gradient, and the page does not say all is well.
  expect_output(print(s), "None found\nGradients and estimates at a bound are not known")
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
})

test_that("missing standard errors are explained on the page, and bad input is refused", {
  # Standard errors of the start, far from the optimum, are not given.
  x <- s301_attach(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1),
                   shift = 0.3)
  expect_silent(s <- opal_fit_summary(x))
  expect_true(all(is.na(s$parameters$se)))
  expect_match(s$notes, "opal_estimates", all = FALSE)
  expect_output(print(s), "standard errors")
  expect_error(opal_fit_summary(x, se = NA), class = "opal_fit_summary_argument")
  expect_error(opal_fit_summary(s301_object(s301_config())), "opal_fit",
               class = "opal_fit_summary_argument")
})
