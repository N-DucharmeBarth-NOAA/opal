# Verb gaps and setup defects of the IO yellowfin review (#336). Small
# configurations; each defect test fails on dev 2aecdde.

gap_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Two fisheries with length compositions, and an index fleet ("survey").
gap_config <- function(dt = 1) {
  edges <- data.frame(bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80))
  comps <- rbind(
    data.frame(fleet = "ll", type = "length", year = 2002, edges, count = c(5, 12, 4)),
    data.frame(fleet = "ps", type = "length", year = 2002, edges, count = c(6, 9, 3)))
  data <- gap_quiet(opal_data(
    fleets = data.frame(fleet = c("ll", "ps", "survey"),
                        type = c("fishery", "fishery", "survey"), units = c("t", "t", NA)),
    catch = rbind(
      data.frame(fleet = "ll", year = 2001:2003, month = NA, value = c(120, 135, 110), units = "t"),
      data.frame(fleet = "ps", year = 2001:2003, month = 5, value = c(50, 60, 55), units = "t")),
    indices = data.frame(index = "cpue", fleet = "survey", year = 2001:2003, month = 5,
                         value = c(1.2, 1, 0.9), sd_log = 0.2),
    compositions = comps))
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  gap_quiet(opal_config(data, dt = dt, catch_method = "harvest_rate", biology = bio))
}

gap_setup_error <- function(cfg) {
  tryCatch(gap_quiet(opal_setup(cfg)), opal_setup_errors = function(e) e)
}

test_that("weights() takes one value per target, named or in order", {
  cfg <- gap_config()
  loop <- weights(weights(cfg, "length_composition", "ll", var_adjust = 1.1, n_cap = 100,
                          lambda = 2),
                  "length_composition", "ps", var_adjust = 0.4, n_cap = 200, lambda = 0.5)
  by_name <- weights(cfg, "length_composition", var_adjust = c(ps = 0.4, ll = 1.1),
                     n_cap = c(ll = 100, ps = 200), lambda = c(ps = 0.5, ll = 2))
  expect_identical(by_name, loop)
  in_order <- weights(cfg, "length_composition", c("ll", "ps"), var_adjust = c(1.1, 0.4),
                      n_cap = c(100, 200), lambda = c(2, 0.5))
  expect_identical(in_order, loop)
  # A subset by name leaves the other fleets as they are; NA is no cap.
  subset <- weights(cfg, "length_composition", var_adjust = c(ps = 0.4), n_cap = c(ps = NA))
  expect_identical(subset, weights(cfg, "length_composition", "ps", var_adjust = 0.4,
                                   n_cap = NA_real_))
  # Index series.
  expect_identical(weights(cfg, "index", lambda = c(cpue = 3)),
                   weights(cfg, "index", "cpue", lambda = 3))
  # A single value is still recycled.
  expect_identical(weights(cfg, "length_composition", var_adjust = 2),
                   weights(weights(cfg, "length_composition", "ll", var_adjust = 2),
                           "length_composition", "ps", var_adjust = 2))
})

test_that("weights() reports unknown names and wrong lengths", {
  cfg <- gap_config()
  expect_error(weights(cfg, "length_composition", var_adjust = c(zz = 1)),
               class = "opal_verb_unknown_target", regexp = "'zz' is not a fleet")
  expect_error(weights(cfg, "length_composition", "ll", var_adjust = c(ps = 1)),
               class = "opal_verb_unknown_target", regexp = "not in `target`")
  expect_error(weights(cfg, "length_composition", c("ll", "ps"), var_adjust = c(1, 2, 3)),
               class = "opal_verb_value", regexp = "3 values but there are 2 targets")
  # Without `target`, several values must be named: row order means nothing.
  expect_error(weights(cfg, "length_composition", var_adjust = c(1, 2)),
               class = "opal_verb_value", regexp = "named by fleet when `target` is NULL")
  expect_error(weights(cfg, "index", lambda = c(1, 2)), class = "opal_verb_value",
               regexp = "named by index series")
  expect_error(weights(cfg, "recruitment", lambda = c(1, 2)), class = "opal_verb_value",
               regexp = "one number for recruitment")
  expect_error(weights(cfg, "length_composition", var_adjust = c(1, -1)),
               class = "opal_verb_value", regexp = "var_adjust")
  expect_error(weights(cfg, "length_composition", var_adjust = c(a = 1, a = 2)),
               class = "opal_verb_value", regexp = "distinct")
})

test_that("vary(by_mirror()) takes several targets", {
  cfg <- gap_config()
  once <- vary(vary(cfg, "selectivity_length", "ps", by = by_mirror("ll")),
               "selectivity_length", "survey", by = by_mirror("ll"))
  expect_identical(vary(cfg, "selectivity_length", c("ps", "survey"), by = by_mirror("ll")), once)
  expect_error(vary(cfg, "selectivity_length", c("ps", "zz"), by = by_mirror("ll")),
               class = "opal_verb_unknown_target")
  expect_error(vary(cfg, "selectivity_length", c("ps", "ll"), by = by_mirror("ll")),
               class = "opal_verb_mirror_self")
  expect_error(vary(cfg, "selectivity_length", c("ps", "ps"), by = by_mirror("ll")),
               class = "opal_verb_value", regexp = "distinct")
  expect_error(vary(cfg, "selectivity_length", c("ps", "survey"), by = by_seasons()),
               class = "opal_verb_value", regexp = "by_mirror")
})

test_that("init_from() stops when an element's size does not match the configuration", {
  cfg <- gap_config()
  # A fit of a model with one more fishery (an index series split into
  # mirrored fisheries): 4 rows of par_sel against 3 fleets.
  expect_error(init_from(cfg, list(par_sel = matrix(0.5, 4, 6))), class = "opal_legacy_shape",
               regexp = "par_sel` has 4 rows.*needs 3 rows")
  expect_error(init_from(cfg, list(log_init_F_f = rep(-3, 4))), class = "opal_legacy_shape",
               regexp = "4 values but the configuration needs 3 \\(fleets\\)")
  expect_error(init_from(cfg, list(rdev_y = rep(0, 5))), class = "opal_legacy_shape",
               regexp = "rdev_y.*5 values.*needs 3 \\(years\\)")
  # Every mismatched element is listed at once.
  e <- expect_error(init_from(cfg, list(par_sel = matrix(0.5, 4, 6), log_init_F_f = rep(-3, 4),
                                        log_lf_tau = rep(0, 4), rdev_y = 0)),
                    class = "opal_legacy_shape")
  expect_match(conditionMessage(e), "par_sel.*log_init_F_f.*log_lf_tau")
  expect_no_match(conditionMessage(e), "rdev_y")
  # The matching sizes, and one value recycled, still work.
  expect_s3_class(init_from(cfg, list(par_sel = matrix(0.5, 3, 6), rdev_y = 0)), "opal_config")
})

test_that("a fleet with use = FALSE need not match the fitted fleets' composition options", {
  cfg <- gap_config()
  off <- weights(cfg, "length_composition", "ps", use = FALSE, add_to_comp = 1e-5, tails = "truncate")
  expect_s3_class(gap_quiet(opal_setup(off)), "opal_setup")
  # Fitted fleets that differ are still reported, naming them, not the disabled one.
  both <- weights(weights(cfg, "length_composition", "ll", add_to_comp = 1e-5),
                  "length_composition", "ps", use = FALSE)
  expect_s3_class(gap_quiet(opal_setup(both)), "opal_setup")
  # Every fleet disabled, with differing options: the component is not read,
  # so setup and the adapter agree (no error).
  all_off <- weights(weights(cfg, "length_composition", "ll", use = FALSE, tails = "truncate"),
                     "length_composition", "ps", use = FALSE)
  expect_s3_class(gap_quiet(opal_setup(all_off)), "opal_setup")
  three <- cfg
  three <- weights(three, "length_composition", "ll", n_cap = 50)
  e <- gap_setup_error(weights(three, "length_composition", "ps", n_cap = 60))
  expect_s3_class(e, "opal_setup_errors")
  expect_match(conditionMessage(e), "'ll' and 'ps'")
})

test_that("a disabled fleet's dispersion parameter is not estimated, and is again on use = TRUE", {
  cfg <- gap_config()
  off <- weights(cfg, "length_composition", "ps", use = FALSE)
  theta <- function(x) x$parameters[x$parameters$parameter == "length_comp_theta", ]
  expect_true(all(theta(off)$estimate))   # the table is unchanged
  expect_identical(off$parameters, cfg$parameters)
  seen <- character()
  s <- withCallingHandlers(suppressWarnings(opal_setup(off)), message = function(m) {
    if (inherits(m, "opal_setup_dispersion_unused")) seen <<- c(seen, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_message(suppressWarnings(opal_setup(off)), class = "opal_setup_dispersion_unused")
  expect_length(seen, 1L)
  expect_match(seen, "Dispersion parameter length_comp_theta of 'ps' is not estimated")
  expect_match(seen, "the fleet are left out.*depend on it")
  # Two fleets: plural wording, and setup_defaults counts the estimated rows only.
  both <- weights(off, "length_composition", "ll", use = FALSE)
  seen2 <- character()
  s3 <- withCallingHandlers(suppressWarnings(opal_setup(both)), message = function(m) {
    if (inherits(m, "opal_setup_dispersion_unused")) seen2 <<- c(seen2, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  expect_match(seen2, "parameters .* are not estimated.*the fleets are left out.*on them")
  expect_false(any(grepl("composition_dispersion", s3$messages$text[s3$messages$id == "setup_defaults"])))
  expect_match(s$messages$text[s$messages$id == "setup_defaults"], "composition_dispersion 1")
  expect_identical(s$inputs$map$log_lf_tau[2], factor(NA, levels = levels(s$inputs$map$log_lf_tau)))
  expect_false(is.na(s$inputs$map$log_lf_tau[1]))
  # Back on: estimated again, no message.
  on <- weights(off, "length_composition", "ps", use = TRUE)
  s2 <- gap_quiet(opal_setup(on))
  expect_false("setup_dispersion_unused" %in% s2$messages$id)
  expect_false(anyNA(s2$inputs$map$log_lf_tau[1:2]))
  # A hand-fixed row stays fixed either way.
  fixed <- parameter_values(cfg, "length_comp_theta", target = "ps", estimate = FALSE)
  expect_false("setup_dispersion_unused" %in% gap_quiet(opal_setup(
    weights(fixed, "length_composition", "ps", use = FALSE)))$messages$id)
})

test_that("initial_state(initial_f =) sets up with an index fleet and evaluates", {
  cfg <- initial_state(gap_config(), "equilibrium", initial_f = 0.05)
  expect_setequal(cfg$parameters$target[cfg$parameters$parameter == "initial_f"], c("ll", "ps"))
  s <- gap_quiet(opal_setup(cfg))
  # The index fleet's slot is filled and fixed.
  expect_length(s$inputs$parameters$log_init_F_f, 3L)
  expect_true(is.na(s$inputs$map$log_init_F_f[3]))
  expect_true(is.finite(s$inputs$parameters$log_init_F_f[3]))
  # A fishery with catch and no row is still reported.
  partial <- initial_state(gap_config(), "equilibrium", initial_f = c(ps = 0.05))
  expect_error(gap_quiet(opal_setup(partial)), class = "opal_setup_parameter_value",
               regexp = "initial_f.*'ll'")
  skip_on_cran()
  x <- gap_quiet(opal_build(opal_obj(s)))
  obj <- gap_quiet(opal_rtmb(x, fresh = TRUE))
  expect_true(is.finite(obj$fn(obj$par)))
  expect_true(all(is.finite(obj$gr(obj$par))))
})
