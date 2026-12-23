# Specification tests of #348: at_bound, metrics$at_bounds, and the names of
# parameters at bounds in warnings, summary() and opal_compare().

b348 <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      cfg <- spec348_config()
      obj <- spec348_obj(cfg)
      runtime <- opal:::.opal_refit_runtime(obj)
      start <- runtime$par
      g <- stats::setNames(as.vector(runtime$gr(start)), spec348_names(start))
      lower <- obj$bounds$lower
      upper <- obj$bounds$upper
      # Held: at a bound with the gradient pointing out of it.
      held <- c(log_B0 = "upper", "log_lf_tau[2]" = "upper", "par_sel[1]" = "lower",
                "rdev_y[1]" = "upper")
      # On a bound with the gradient pointing inwards: not held.
      loose <- c("log_lf_tau[1]" = "lower", "par_sel[2]" = "upper")
      for (set in list(held, loose)) {
        for (n in names(set)) {
          if (set[[n]] == "upper") upper[[n]] <- start[[match(n, names(g))]]
          if (set[[n]] == "lower") lower[[n]] <- start[[match(n, names(g))]]
        }
      }
      # The signs the choice above relies on.
      out <- ifelse(held == "upper", -g[names(held)], g[names(held)])
      stopifnot(out > 0, g[["log_lf_tau[1]"]] < 0, g[["par_sel[2]"]] > 0)
      obj <- spec348_quiet(opal_build(spec348_quiet(
        opal_update(obj, bounds = list(lower = lower, upper = upper)))))
      fit <- spec348_attach(obj)
      warnings <- character()
      checked <- withCallingHandlers(suppressMessages(opal_check(fit, "fit")),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        })
      cached <<- list(cfg = cfg, obj = obj, fit = fit, checked = checked, held = held,
                      loose = loose, warnings = warnings,
                      at = checked$validation$fit$metrics$at_bounds)
    }
    cached
  }
})

held_labels <- c(log_B0 = "B0", "log_lf_tau[2]" = "PS 'big' \"x\":length_comp_theta",
                 "par_sel[1]" = "Long line A:l50", "rdev_y[1]" = "recruitment_deviation[2001, step 1]")

test_that("metrics$at_bounds labels every parameter and keeps the engine names", {
  at <- b348()$at
  expect_setequal(at$parameter, names(b348()$held))
  expect_true("label" %in% names(at))
  expect_identical(at$label[match(names(held_labels), at$parameter)], unname(held_labels))
})

test_that("at_bound is TRUE exactly for the parameters in metrics$at_bounds", {
  z <- b348()
  expect_held <- function(e, info) {
    expect_type(e$at_bound, "logical")
    expect_false(anyNA(e$at_bound), info = info)
    expect_setequal(e$engine_name[which(e$at_bound)], names(z$held))
    expect_setequal(e$label[which(e$at_bound)], unname(held_labels))
    expect_false(any(e$at_bound[e$engine_name %in% names(z$loose)]), info = info)
  }
  # From the current fit check, with or without an sdreport.
  expect_held(opal_estimates(z$checked, sdreport = FALSE), "checked, sdreport = FALSE")
  expect_held(opal_estimates(z$checked, sdreport = spec348_sdreport(z$checked)), "checked")
  # Without a check, from the gradient of the sdreport, supplied or computed.
  expect_held(opal_estimates(z$fit, sdreport = spec348_sdreport(z$fit)), "supplied sdreport")
  expect_held(spec348_quiet(opal_estimates(z$fit)), "computed sdreport")
})

test_that("at_bound is NA for an unchecked fit with sdreport = FALSE, with no evaluation", {
  z <- b348()
  testthat::local_mocked_bindings(
    opal_rtmb = function(...) stop("the model was evaluated"),
    opal_report = function(...) stop("the model was evaluated"),
    .opal_refit_runtime = function(...) stop("the model was evaluated"))
  testthat::local_mocked_bindings(
    MakeADFun = function(...) stop("the model was evaluated"),
    sdreport = function(...) stop("an sdreport was computed"), .package = "RTMB")
  e <- opal_estimates(z$fit, sdreport = FALSE)
  expect_identical(e$at_bound, rep(NA, nrow(e)))
})

test_that("opal_compare() labels the largest difference of any parameter", {
  z <- b348()
  cases <- c(log_B0 = "B0", "log_cpue_q[2]" = "2:catchability",
             "rdev_y[6]" = "recruitment_deviation[2002, step 2]",
             "par_sel[3]" = "1:l50")
  a <- spec348_attach(z$obj)
  for (n in names(cases)) {
    b <- spec348_attach(z$obj, stats::setNames(if (n == "log_B0") -0.4 else 0.4, n))
    cmp <- spec348_quiet(opal_compare(a = a, b = b, parameters = TRUE))
    expect_identical(cmp$largest_diff, c(NA_character_, n), info = n)
    expect_identical(cmp$largest_diff_label, c(NA_character_, cases[[n]]), info = n)
  }
})
