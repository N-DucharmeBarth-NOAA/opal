# Specification tests of #348: legacy objects, fits stored before the change,
# the io_yft configuration, and speed without an sdreport.

legacy348 <- function() {
  suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                         package = "opal")))
}

test_that("a legacy fit has the same columns with engine names and engine values", {
  fit <- legacy348()
  par <- fit$fit$opt$par
  sdr <- spec348_sdreport(fit)
  e <- opal_estimates(fit, sdreport = sdr)
  expect_identical(names(e)[1:20], spec348_columns)
  expect_identical(nrow(e), length(par))
  expect_identical(e$label, spec348_names(par))
  expect_identical(e$engine_name, spec348_names(par))
  for (column in c("quantity", "parameter", "version", "target", "group", "index", "slot",
                   "year", "step_in_year", "age", "unit", "origin")) {
    expect_true(all(is.na(e[[column]])), info = column)
  }
  expect_equal(e$estimate, unname(par))
  expect_equal(e$se, seq_along(par) / 100)
  expect_true(all(e$se_method == "direct"))
  expect_true(all(e$effect == "fixed"))
  expect_type(e$at_bound, "logical")
  none <- opal_estimates(fit, sdreport = FALSE)
  expect_true(all(is.na(none$se)) && all(is.na(none$se_method)))
})

test_that("a legacy fit with its configuration is named by the table keys", {
  fit <- legacy348()
  quick <- opaka_quickstart_inputs()
  cfg <- spec348_quiet(opal_from_legacy(quick$data, list(first_year = 1949, dt = 1),
                                        quick$parameters, quick$map))
  e <- opal_estimates(fit, cfg, sdreport = FALSE)
  expect_identical(nrow(e), length(fit$fit$opt$par))
  expect_identical(e$engine_name, spec348_names(fit$fit$opt$par))
  expect_identical(anyDuplicated(e$label), 0L)
  expect_true(all(c("B0", "fleet_1:l50", "fleet_3:peak") %in% e$label))
  i <- match(spec348_key(e), spec348_key(cfg$parameters))
  expect_false(anyNA(i))
  expect_identical(e$origin, cfg$parameters$origin[i])
  expect_equal(e$estimate[e$label == "B0"], unname(exp(fit$fit$opt$par[["log_B0"]])))
  dev <- e[e$parameter == "recruitment_deviation", ]
  if (nrow(dev)) expect_identical(dev$label, sprintf("recruitment_deviation[%d]", as.integer(dev$year)))
})

test_that("a configured fit stored before the change is named from its record", {
  cfg <- spec348_config()
  fit <- spec348_attach(spec348_obj(cfg))
  # The record as opal wrote it before #348.
  before <- c("first_year", "dt", "year_start_month", "seasons", "fleets", "fleet_labels",
              "index_names", "count_units", "mass_units", "sel_versions", "length_units",
              "b0_origin", "b0_init")
  old <- fit
  old$configuration$setup <- old$configuration$setup[before]
  e <- opal_estimates(old, sdreport = FALSE)
  expect_identical(e$label[e$parameter == "catchability"], paste0(spec348_indices, ":catchability"))
  expect_true(all(c("B0", "Long line A:l50", "recruitment_deviation[2001, step 1]") %in% e$label))
  expect_true(all(is.na(e$origin)))
  with_cfg <- opal_estimates(old, cfg, sdreport = FALSE)
  expect_identical(with_cfg$label, e$label)
  expect_identical(with_cfg$origin,
                   cfg$parameters$origin[match(spec348_key(with_cfg), spec348_key(cfg$parameters))])
})

test_that("stored blocks without catchability version names are numbered in table order", {
  cfg <- spec348_quiet(vary(spec348_config(), "catchability", "CPUE north", by_blocks(2003)))
  fit <- spec348_attach(spec348_obj(cfg))
  fit$configuration$setup <- fit$configuration$setup[c(
    "first_year", "dt", "year_start_month", "seasons", "fleets", "fleet_labels", "index_names",
    "count_units", "mass_units", "sel_versions", "length_units", "b0_origin", "b0_init")]
  e <- opal_estimates(fit, sdreport = FALSE)
  expect_identical(anyDuplicated(e$label), 0L)
  expect_identical(e$label[e$parameter == "catchability"],
                   c("CPUE north:catchability (1)", "CPUE north:catchability (2)",
                     "2:catchability"))
})

test_that("what the record gains is small and not part of the identity", {
  obj <- spec348_obj(spec348_config())
  expect_lt(as.numeric(utils::object.size(obj$configuration$setup)), 20000)
  bare <- obj
  bare$configuration$setup <- NULL
  expect_identical(opal:::.opal_obj_identity(bare)$target, obj$identity$target)
})
