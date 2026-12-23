# Specification tests of #348: age-based selectivity uses a50 and
# a95_minus_a50 in outputs and input; the length names are still accepted.

age_fleet <- "PS 'big' \"x\""

a348 <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      cfg <- spec348_quiet(form(spec348_config(), "selectivity_age", age_fleet, "logistic"))
      obj <- spec348_obj(cfg)
      fit <- spec348_attach(obj)
      cached <<- list(cfg = cfg, obj = obj, fit = fit)
    }
    cached
  }
})

age_rows <- function(cfg) {
  p <- cfg$parameters
  p[p$parameter == "selectivity" & p$quantity == "selectivity_age" & p$version == age_fleet, ]
}

test_that("summary() of a configuration shows a50, a95_minus_a50 and a95", {
  s <- summary(a348()$cfg)$selectivity
  line <- s[s$version == age_fleet & s$form == "logistic", ]
  expect_match(line$slots, "\\ba50 ")
  expect_match(line$slots, "a95_minus_a50 ", fixed = TRUE)
  expect_false(grepl("A50|A95|l50", line$slots))
  expect_match(line$derived, "^a95 ")
  length_line <- s[s$version == "1" & s$form == "logistic", ]
  expect_match(length_line$slots, "\\bl50 ")
  expect_match(length_line$derived, "^L95 ")
})

test_that("opal_estimates() and the fit's record use the age names", {
  z <- a348()
  e <- opal_estimates(z$fit, sdreport = FALSE)
  sel <- e[e$version %in% age_fleet & e$parameter == "selectivity", ]
  expect_identical(sel$slot, c("a50", "a95_minus_a50"))
  expect_identical(sel$label, paste0(age_fleet, c(":a50", ":a95_minus_a50")))
  expect_identical(sel$unit, c("yr", "yr"))
  expect_identical(opal_estimates(z$fit, z$cfg, sdreport = FALSE)$slot, e$slot)
  expect_identical(e$slot[e$version %in% "1" & e$parameter == "selectivity"],
                   c("l50", "l95_minus_l50"))
})

test_that("summary(fit), opal_compare() and the at-bounds names use the age names", {
  z <- a348()
  names <- spec348_names(z$fit$fit$opt$par)
  k <- opal_estimates(z$fit, sdreport = FALSE)
  engine <- k$engine_name[k$label == paste0(age_fleet, ":a50")]
  other <- spec348_attach(z$obj, stats::setNames(0.3, engine))
  cmp <- spec348_quiet(opal_compare(a = z$fit, b = other, parameters = TRUE))
  expect_identical(cmp$largest_diff_label[2], paste0(age_fleet, ":a50"))
  f <- z$fit
  f$validation$fit$metrics$at_bounds <- data.frame(parameter = engine)
  testthat::local_mocked_bindings(.opal_validation_current = function(...) TRUE)
  s <- summary(f)
  expect_match(s$at_bounds_labelled, paste0(age_fleet, ":a50 "), fixed = TRUE)
  expect_true(endsWith(s$at_bounds_labelled, paste0(" yr (", engine, ")")))
})

test_that("priors() takes the age names and still the length names", {
  cfg <- a348()$cfg
  new <- spec348_quiet(priors(cfg, "selectivity", version = age_fleet, slot = "a50",
                              prior = "normal", par1 = 1.5, par2 = 0.5))
  row <- age_rows(new)
  row <- row[row$index == 1L, ]
  expect_identical(c(row$prior_par1, row$prior_par2), c(1.5, 0.5))
  old <- spec348_quiet(priors(cfg, "selectivity", version = age_fleet, slot = "l50",
                              prior = "normal", par1 = 1.5, par2 = 0.5))
  expect_identical(old$parameters, new$parameters)
})

test_that("an age name for a length basis, or a misspelt age name, is refused", {
  cfg <- a348()$cfg
  refuse <- function(version, slot) {
    expect_error(parameter_values(cfg, "selectivity", version = version, slot = slot, init = 1),
                 class = "opal_verb_value", info = paste(version, slot))
    expect_error(priors(cfg, "selectivity", version = version, slot = slot, prior = "normal",
                        par1 = 1, par2 = 1), class = "opal_verb_value", info = paste(version, slot))
  }
  refuse("1", "a50")
  refuse("1", "a95_minus_a50")
  refuse(age_fleet, "A50")
  refuse(age_fleet, "ascending_a50")
  expect_no_error(spec348_quiet(parameter_values(cfg, "selectivity", version = "1",
                                                 slot = "l50", init = 50)))
})

test_that("the message for an unknown slot of an age version lists the age names", {
  message <- tryCatch(parameter_values(a348()$cfg, "selectivity", version = age_fleet,
                                       slot = "peak", init = 1), error = conditionMessage)
  expect_match(message, "a50, a95_minus_a50", fixed = TRUE)
})

test_that("double Richards age selectivity has the ascending_a50 names in and out", {
  cfg <- spec348_quiet(form(spec348_config(), "selectivity_age", age_fleet, "double_richards"))
  a <- c("ascending_a50", "ascending_a95_minus_a50", "descending_a05_minus_a50")
  l <- c("ascending_l50", "ascending_l95_minus_l50", "descending_l05_minus_l50")
  new <- spec348_quiet(parameter_values(cfg, "selectivity", version = age_fleet, slot = a,
                                        init = c(1.5, 0.5, 0.6)))
  old <- spec348_quiet(parameter_values(cfg, "selectivity", version = age_fleet, slot = l,
                                        init = c(1.5, 0.5, 0.6)))
  expect_identical(old$parameters, new$parameters)
  fit <- spec348_attach(spec348_obj(new))
  e <- opal_estimates(fit, sdreport = FALSE)
  slots <- e$slot[e$parameter == "selectivity" & e$version == age_fleet]
  expect_true("ascending_a50" %in% slots)
  expect_false(any(grepl("l50", slots)))
})

test_that("setup messages about an age slot use the age name", {
  wide <- spec348_quiet(parameter_values(a348()$cfg, "selectivity", version = age_fleet,
                                         slot = "a95_minus_a50", init = 100))
  m <- character()
  withCallingHandlers(suppressWarnings(opal_setup(wide)), message = function(x) {
    if (inherits(x, "opal_setup_selectivity_implausible_width")) m <<- c(m, conditionMessage(x))
    invokeRestart("muffleMessage")
  })
  expect_match(m, "a95_minus_a50", fixed = TRUE)
  bad <- a348()$cfg
  i <- bad$parameters$parameter == "selectivity" & bad$parameters$quantity == "selectivity_age" &
    bad$parameters$index == 2L
  bad$parameters$init[i] <- -1
  error <- tryCatch(suppressMessages(suppressWarnings(opal_setup(bad))), error = conditionMessage)
  expect_match(error, "a95_minus_a50", fixed = TRUE)
})
