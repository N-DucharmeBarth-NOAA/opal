# Verb gaps and setup defects of the IO yellowfin review (#336). Small
# configurations; each defect test fails on dev 2aecdde.

gap_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Two fisheries with length compositions, and an index fleet ("survey").
gap_config <- function(dt = 1, gn = FALSE, ps_catch = c(50, 60, 55)) {
  edges <- data.frame(bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80))
  comps <- rbind(
    data.frame(fleet = "ll", type = "length", year = 2002, edges, count = c(5, 12, 4)),
    data.frame(fleet = "ps", type = "length", year = 2002, edges, count = c(6, 9, 3)))
  catch <- rbind(
    data.frame(fleet = "ll", year = 2001:2003, month = NA, value = c(120, 135, 110), units = "t"),
    data.frame(fleet = "ps", year = 2001:2003, month = 5, value = ps_catch, units = "t"))
  fleets <- data.frame(fleet = c("ll", "ps", "survey"), type = c("fishery", "fishery", "survey"),
                       units = c("t", "t", NA))
  if (gn) {   # a third fishery with compositions
    comps <- rbind(comps, data.frame(fleet = "gn", type = "length", year = 2002, edges,
                                     count = c(2, 8, 5)))
    catch <- rbind(catch, data.frame(fleet = "gn", year = 2001:2003, month = 5,
                                     value = c(20, 25, 30), units = "t"))
    fleets <- rbind(fleets[1:2, ], data.frame(fleet = "gn", type = "fishery", units = "t"),
                    fleets[3, ])
  }
  data <- gap_quiet(opal_data(
    fleets = fleets, catch = catch,
    indices = data.frame(index = "cpue", fleet = "survey", year = 2001:2003, month = 5,
                         value = c(1.2, 1, 0.9), sd_log = 0.2),
    compositions = comps))
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  gap_quiet(opal_config(data, dt = dt, catch_method = "harvest_rate", biology = bio))
}

# opal_setup() with every message and warning muffled; the classes of the
# messages are returned as the attribute "messages".
gap_setup_messages <- function(cfg) {
  seen <- list()
  value <- withCallingHandlers(suppressWarnings(opal_setup(cfg)), message = function(m) {
    seen[[length(seen) + 1L]] <<- m
    invokeRestart("muffleMessage")
  })
  attr(value, "messages") <- seen
  value
}
gap_has_message <- function(x, class) any(vapply(attr(x, "messages"), inherits, logical(1), class))
# The first message of a class, or NULL.
gap_message <- function(x, class) {
  m <- Filter(function(m) inherits(m, class), attr(x, "messages"))
  if (length(m)) m[[1]] else NULL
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
               regexp = "par_sel` has 4 x 6.*matrix of 3 rows")
  expect_error(init_from(cfg, list(log_init_F_f = rep(-3, 4))), class = "opal_legacy_shape",
               regexp = "4 values but the configuration needs 3 \\(fleets\\)")
  expect_error(init_from(cfg, list(rdev_y = rep(0, 5))), class = "opal_legacy_shape",
               regexp = "rdev_y.*5 values.*needs 3 \\(steps\\)")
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
  # A disabled fleet that differs from a fitted one is not reported.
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
  unused_message <- gap_message(gap_setup_messages(off), "opal_setup_dispersion_unused")
  expect_s3_class(unused_message, "opal_setup_dispersion_unused")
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

# Gemini review of PR 341 -------------------------------------------------------------------

test_that("a legacy-imported configuration follows use = FALSE for the dispersion map (B1)", {
  src <- setup_legacy_sources()$opakapaka
  map <- src$map
  map$log_lf_tau <- NULL   # estimate every fleet's dispersion
  cfg <- gap_quiet(opal_from_legacy(src$data, src$calendar, src$parameters, map))
  off <- weights(cfg, "length_composition", "fleet_3", use = FALSE)
  s <- gap_quiet(opal_setup(off))
  expect_true(is.na(s$inputs$map$log_lf_tau[3]))
  expect_false(anyNA(s$inputs$map$log_lf_tau[1:2]))
  expect_identical(nlevels(gap_quiet(opal_obj(s))$map$log_lf_tau), 2L)
})

test_that("init_from() rejects a reshaped par_sel and a single value is recycled (B2, B3)", {
  cfg <- gap_config()
  for (shape in list(c(6, 3), c(9, 2), c(1, 18), c(3, 3, 2))) {
    expect_error(init_from(cfg, list(par_sel = array(0.5, shape))), class = "opal_legacy_shape",
                 info = paste(shape, collapse = "x"))
  }
  e <- expect_error(init_from(cfg, list(par_sel = array(0.5, c(3, 3, 2)))), class = "opal_legacy_shape")
  expect_match(conditionMessage(e), "3 x 3 x 2")
  # One value goes to every element, not to the first only.
  out <- init_from(cfg, list(rdev_y = 5))
  expect_true(all(out$parameters$init[out$parameters$parameter == "recruitment_deviation"] ==
                    out$parameters$init[out$parameters$parameter == "recruitment_deviation"][1]))
  expect_length(unique(out$parameters$init[out$parameters$parameter == "recruitment_deviation"]), 1L)
  expect_false(identical(out$parameters$init[out$parameters$parameter == "recruitment_deviation"],
                         cfg$parameters$init[cfg$parameters$parameter == "recruitment_deviation"]))
  # No age classes set: a classed error, not an `if()` failure.
  data <- gap_quiet(opal_data(
    fleets = data.frame(fleet = "a", type = "fishery", units = "t"),
    catch = data.frame(fleet = "a", year = 2001:2003, value = 1, units = "t")))
  bare <- gap_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate"))
  expect_error(init_from(bare, list(init_rdev_a = c(0, 0))), class = "opal_legacy_shape")
  # An element the configuration has none of (no index series): even one value is refused.
  expect_error(init_from(bare, list(cpue_creep = 0)), class = "opal_legacy_shape",
               regexp = "no index series")
})

test_that("a dispersion row off through use = FALSE is not counted, scheduled or required (B4, S4)", {
  cfg <- gap_config()
  p <- cfg$parameters
  p$phase[p$parameter == "length_comp_theta" & p$target == "ps"] <- 2L
  cfg$parameters <- p
  off <- weights(cfg, "length_composition", "ps", use = FALSE)
  # Phase 2 would hold only the dispersion left out: setup accepts it and
  # the objective builds.
  s <- gap_quiet(opal_setup(off))
  expect_s3_class(gap_quiet(opal_obj(s)), "opal_obj")
  n_on <- function(x) as.integer(sub("^Parameters: \\d+ rows, (\\d+) estimated.*", "\\1",
                                      grep("^Parameters:", capture.output(print(x)), value = TRUE)))
  expect_identical(n_on(gap_quiet(opal_setup(weights(off, "length_composition", "ps", use = TRUE)))) -
                     n_on(s), 1L)
  # With the ll dispersion in phase 3 as well, phase 2 would hold nothing once
  # ps is off: setup reports it (before, setup passed and opal_obj() failed).
  late <- cfg
  late$parameters$phase[late$parameters$parameter == "length_comp_theta" &
                          late$parameters$target == "ll"] <- 3L
  expect_s3_class(gap_setup_error(weights(late, "length_composition", "ps", use = FALSE)),
                  "opal_setup_phases")
  expect_s3_class(gap_quiet(opal_setup(late)), "opal_setup")   # fitted, phases 1-3 hold
  # A shared dispersion stays estimated while a fleet sharing it is fitted.
  q <- cfg$parameters
  q$share[q$parameter == "length_comp_theta"] <- "th"
  q$phase <- NA_integer_
  shared <- cfg
  shared$parameters <- q
  s2 <- gap_quiet(opal_setup(weights(shared, "length_composition", "ps", use = FALSE)))
  expect_false(anyNA(s2$inputs$map$log_lf_tau[1:2]))
  expect_false("setup_dispersion_unused" %in% s2$messages$id)
})

test_that("weights() with names but no rows yet, and new rows follow the component (S1)", {
  cfg <- gap_config()
  # No length composition rows at all: names create them.
  none <- cfg
  none$likelihood <- none$likelihood[none$likelihood$component != "length_composition", ]
  out <- weights(none, "length_composition", var_adjust = c(ll = 0.5, ps = 2))
  expect_identical(out, weights(weights(none, "length_composition", "ll", var_adjust = 0.5),
                                "length_composition", "ps", var_adjust = 2))
  expect_error(weights(none, "length_composition", var_adjust = 2), class = "opal_verb_no_rows")
  # A new row joins the component's distribution and gets its dispersion row.
  part <- cfg
  part$likelihood <- part$likelihood[!(part$likelihood$component == "length_composition" &
                                         part$likelihood$target == "ps"), ]
  part$parameters <- part$parameters[!(part$parameters$parameter == "length_comp_theta" &
                                         part$parameters$target == "ps"), ]
  added <- weights(part, "length_composition", var_adjust = c(ps = 2))
  lk <- added$likelihood[added$likelihood$component == "length_composition", ]
  expect_identical(lk$distribution, rep("dirichlet_multinomial", 2L))
  expect_true("ps" %in% added$parameters$target[added$parameters$parameter == "length_comp_theta"])
  expect_s3_class(gap_quiet(opal_setup(added)), "opal_setup")
})

test_that("weights() rejects empty vectors and duplicated targets (S2, S3)", {
  cfg <- gap_config()
  for (arg in c("lambda", "var_adjust", "n_cap")) {
    args <- list(cfg, "length_composition", "ll")
    args[[arg]] <- numeric(0)
    expect_error(do.call(weights, args), class = "opal_verb_value", regexp = arg)
  }
  expect_error(weights(cfg, "length_composition", c("ll", "ll"), var_adjust = c(1, 2)),
               class = "opal_verb_value", regexp = "distinct")
  expect_error(weights(cfg, "length_composition", c("ll", "ll"), var_adjust = 1),
               class = "opal_verb_value", regexp = "distinct")
})

test_that("initial_f: catch means positive catch in the calendar; every missing fleet is listed (S5)", {
  # A fishery with all-zero catch is not fished: no initial_f row needed.
  idle <- initial_state(gap_config(ps_catch = c(0, 0, 0)), "equilibrium", initial_f = c(ll = 0.05))
  expect_s3_class(gap_quiet(opal_setup(idle)), "opal_setup")
  # Missing fleets are found in setup (counts phase), all at once.
  bare <- initial_state(gap_config(gn = TRUE), "equilibrium", initial_f = c(gn = 0.05))
  e <- gap_setup_error(bare)
  expect_s3_class(e, "opal_setup_errors")
  expect_identical(e$phase, "counts")
  expect_match(conditionMessage(e), "'ll' and 'ps'")
  # 0 is the unfished equilibrium: allowed, fixed.
  zero <- initial_state(gap_config(), "equilibrium", initial_f = 0)
  expect_true(all(zero$parameters$init[zero$parameters$parameter == "initial_f"] == 0))
  s <- gap_quiet(opal_setup(zero))
  expect_identical(s$inputs$parameters$log_init_F_f[1:2], rep(-Inf, 2L))
  expect_error(initial_state(gap_config(), "equilibrium", initial_f = -1), class = "opal_verb_value")
})

test_that("vary() with several targets of a population quantity says so (N1)", {
  cfg <- gap_config()
  expect_error(vary(cfg, "natural_mortality", c("a", "b"), by = by_mirror("ll")),
               class = "opal_verb_value", regexp = "population quantity")
})

test_that("a composition option mismatch names the fitted fleets, not a disabled one (N3, N4)", {
  cfg <- gap_config(gn = TRUE)
  bad <- weights(weights(weights(cfg, "length_composition", "ll", add_to_comp = 1e-5),
                         "length_composition", "ps", add_to_comp = 1e-6),
                 "length_composition", "gn", use = FALSE, add_to_comp = 1e-7)
  e <- gap_setup_error(bad)
  expect_s3_class(e, "opal_setup_errors")
  expect_match(conditionMessage(e), "'ll' and 'ps'")
  expect_no_match(conditionMessage(e), "'gn'")
  # The adapter's distribution check does the same.
  mixed <- weights(weights(cfg, "length_composition", "ll", distribution = "multinomial"),
                   "length_composition", "gn", use = FALSE, distribution = "dirichlet")
  e2 <- tryCatch(gap_quiet(opal_setup(mixed)), error = function(e) e)
  expect_match(conditionMessage(e2), "'ll' and 'ps'")
  expect_no_match(conditionMessage(e2), "'gn'")
})

test_that("a share label keeps a dispersion estimated only within its own parameter (F1)", {
  src <- setup_legacy_sources()$opakapaka
  map <- src$map
  map$log_lf_tau <- factor(1:3)   # one level per fleet; other parameters use 1, 2, ... too
  cfg <- gap_quiet(opal_from_legacy(src$data, src$calendar, src$parameters, map))
  off <- weights(cfg, "length_composition", "fleet_3", use = FALSE)
  s <- gap_setup_messages(off)
  expect_true(gap_has_message(s, "opal_setup_dispersion_unused"))
  expect_true(is.na(s$inputs$map$log_lf_tau[3]))
  expect_false(anyNA(s$inputs$map$log_lf_tau[1:2]))
})

test_that("the unused-dispersion rule is keyed by (target, group)", {
  cfg <- gap_config()
  cfg <- suppressMessages(partition(cfg, sex = c("female", "male")))
  lk <- cfg$likelihood
  ps <- lk[lk$component == "length_composition" & lk$target == "ps", ]
  ps$group <- "female"
  cfg$likelihood <- rbind(cfg$likelihood, ps)
  th <- cfg$parameters[cfg$parameters$parameter == "length_comp_theta" &
                         cfg$parameters$target == "ps", ]
  th$group <- "female"
  cfg$parameters <- rbind(cfg$parameters, th)
  cfg <- weights(cfg, "length_composition", "ps", use = FALSE)   # group "all" only
  unused <- .opal_setup_unused_dispersion(cfg)
  p <- cfg$parameters
  expect_identical(which(unused), which(p$parameter == "length_comp_theta" & p$target == "ps" &
                                          p$group == "all"))
})

# Round 2 -------------------------------------------------------------------------------------

test_that("a new composition row takes the component's fitted rows' options (round 2 S1, S2)", {
  cfg <- gap_config()
  # S1: from the fitted rows, not from a disabled first row.
  c1 <- weights(cfg, "length_composition", "ll", use = FALSE, distribution = "multinomial")
  c1 <- weights(c1, "length_composition", var_adjust = c(survey = 0.5))
  lk <- c1$likelihood[c1$likelihood$component == "length_composition", ]
  expect_identical(lk$distribution[lk$target == "survey"], "dirichlet_multinomial")
  expect_s3_class(gap_quiet(opal_setup(c1)), "opal_setup")
  # S2: add_to_comp, n_cap and tails follow too; a value in the call overrides.
  c2 <- weights(cfg, "length_composition", add_to_comp = 0.001, n_cap = 50, tails = "truncate")
  c2 <- weights(c2, "length_composition", var_adjust = c(survey = 0.5))
  lk <- c2$likelihood[c2$likelihood$component == "length_composition" & c2$likelihood$target == "survey", ]
  expect_identical(c(lk$add_to_comp, lk$n_cap), c(0.001, 50))
  expect_identical(lk$tails, "truncate")
  expect_s3_class(gap_quiet(opal_setup(c2)), "opal_setup")
})

test_that("with target = NULL a named vector limits every argument to the named targets (round 2 S3)", {
  cfg <- gap_config(gn = TRUE)
  out <- weights(cfg, "length_composition", var_adjust = c(ps = 0.5), use = FALSE)
  expect_identical(out, weights(cfg, "length_composition", "ps", var_adjust = 0.5, use = FALSE))
  lk <- out$likelihood[out$likelihood$component == "length_composition", ]
  expect_identical(lk$use[lk$target == "ll"], TRUE)
  expect_identical(lk$use[lk$target == "ps"], FALSE)
  # Without a named vector the call still covers the whole component.
  all <- weights(cfg, "length_composition", use = FALSE)
  expect_false(any(all$likelihood$use[all$likelihood$component == "length_composition"]))
})

test_that("round 2 nits: bounds of a left-out dispersion, summary count, init_from() elements", {
  cfg <- gap_config()
  off <- weights(cfg, "length_composition", "ps", use = FALSE)
  off$parameters$init[off$parameters$parameter == "length_comp_theta" &
                        off$parameters$target == "ps"] <- 1e5   # outside its bounds
  expect_s3_class(gap_quiet(opal_setup(off)), "opal_setup")   # N1: not estimated, not checked
  expect_error(gap_quiet(opal_setup(weights(off, "length_composition", "ps", use = TRUE))),
               class = "opal_setup_parameter_value")
  # N3: summary() counts what setup does.
  on <- gap_quiet(opal_setup(cfg))
  counted <- function(x) as.integer(sub("^Parameters: \\d+ rows, (\\d+) estimated.*", "\\1",
                                        grep("^Parameters:", capture.output(print(x)), value = TRUE)))
  expect_identical(summary(weights(cfg, "length_composition", "ps", use = FALSE))$n_estimated,
                   counted(on) - 1L)
  # N2: no constant-prior clause under prior_mapped_only.
  mapped <- setting(off, "prior_mapped_only", TRUE)
  mapped$parameters$init[mapped$parameters$parameter == "length_comp_theta"] <- 1
  sm <- gap_setup_messages(mapped)
  txt <- conditionMessage(gap_message(sm, "opal_setup_dispersion_unused"))
  expect_no_match(txt, "constant")
  # N5, N6: an empty element the configuration lacks is skipped; non-numbers and NA are refused.
  expect_s3_class(init_from(cfg, list(log_k_mult = numeric(0))), "opal_config")
  expect_error(init_from(cfg, list(log_lf_tau = c("a", "b", "c"))), class = "opal_legacy_argument")
  expect_error(init_from(cfg, list(log_lf_tau = c(NA, 0, 0))), class = "opal_legacy_argument")
})

# Round 3 -------------------------------------------------------------------------------------

test_that("a legacy import with a fleet already left out maps its dispersion off (round 3 B2)", {
  src <- setup_legacy_sources()$opakapaka
  data <- src$data
  data$removal_switch_f <- c(0L, 0L, 1L)   # fleet_3's compositions are left out
  map <- src$map
  map$log_lf_tau <- NULL
  cfg <- gap_quiet(opal_from_legacy(data, src$calendar, src$parameters, map))
  s <- gap_setup_messages(cfg)
  expect_true(gap_has_message(s, "opal_setup_dispersion_unused"))
  expect_true(is.na(s$inputs$map$log_lf_tau[3]))
  expect_false(anyNA(s$inputs$map$log_lf_tau[1:2]))
})

test_that("a fleet is fished when it has positive catch on a model step (round 3 B3)", {
  # Model years run October-September and are named by the year they end in:
  # 2001 is October 2000 - September 2001.
  data <- gap_quiet(opal_data(
    fleets = data.frame(fleet = c("x", "a", "b", "z"), type = "fishery", units = "t"),
    catch = rbind(
      data.frame(fleet = "x", year = 2001:2003, month = 5, value = 10, units = "t"),
      data.frame(fleet = "a", year = 2000, month = 11, value = 5, units = "t"),   # model year 2001
      data.frame(fleet = "b", year = 2003, month = 11, value = 5, units = "t"),   # model year 2004
      data.frame(fleet = "z", year = 2002, month = 5, value = 0, units = "t"))))
  cfg <- gap_quiet(opal_config(data, dt = 1, catch_method = "harvest_rate", year_start_month = 10L,
                               first_year = 2001L, last_year = 2003L))
  expect_setequal(.opal_setup_fished_fleets(cfg), c("x", "a"))
})

test_that("a first composition row takes the preset's distribution, whatever the order (round 3 S1)", {
  cfg <- gap_config()
  none <- cfg
  none$likelihood <- none$likelihood[none$likelihood$component != "length_composition", ]
  none$parameters <- none$parameters[none$parameters$parameter != "length_comp_theta", ]
  a <- weights(none, "length_composition", var_adjust = c(ll = 1, ps = 2))
  b <- weights(none, "length_composition", var_adjust = c(ps = 2, ll = 1))
  tab <- function(x) {
    lk <- x$likelihood[x$likelihood$component == "length_composition", ]
    th <- x$parameters[x$parameters$parameter == "length_comp_theta", ]
    list(lk = lk[order(lk$target), c("target", "distribution", "var_adjust")],
         th = th[order(th$target), c("target", "estimate")])
  }
  expect_identical(lapply(tab(a), `rownames<-`, NULL), lapply(tab(b), `rownames<-`, NULL))
  expect_identical(tab(a)$lk$distribution, rep("dirichlet_multinomial", 2L))
  expect_identical(tab(a)$th$target, c("ll", "ps"))
  expect_s3_class(gap_quiet(opal_setup(a)), "opal_setup")
})

test_that("the setup_dispersion_unused text claims a constant prior term only when there is one (round 3 S2)", {
  cfg <- gap_config()
  text <- function(x) conditionMessage(gap_message(gap_setup_messages(x), "opal_setup_dispersion_unused"))
  off <- weights(cfg, "length_composition", "ps", use = FALSE)
  expect_match(text(off), "prior still adds a constant")   # the default prior is active
  none <- off
  none$parameters$prior[none$parameters$parameter == "length_comp_theta"] <- "none"
  expect_no_match(text(none), "constant")
  zero <- off
  zero$parameters$prior_lambda[zero$parameters$parameter == "length_comp_theta"] <- 0
  expect_no_match(text(zero), "constant")
  noterm <- weights(off, "prior", use = FALSE)
  expect_no_match(text(noterm), "constant")
})

test_that("the message names the group of a row that is off (round 3 DQ1a)", {
  cfg <- gap_config()
  cfg <- suppressMessages(partition(cfg, sex = c("female", "male")))
  lk <- cfg$likelihood[cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "ps", ]
  lk$group <- "female"
  cfg$likelihood <- rbind(cfg$likelihood, lk)
  th <- cfg$parameters[cfg$parameters$parameter == "length_comp_theta" & cfg$parameters$target == "ps", ]
  th$group <- "female"
  cfg$parameters <- rbind(cfg$parameters, th)
  cfg$likelihood$use[cfg$likelihood$component == "length_composition" & cfg$likelihood$target == "ps" &
                       cfg$likelihood$group == "female"] <- FALSE
  msg <- NULL
  withCallingHandlers(.opal_setup_message_dispersion_unused(cfg, function(...) NULL),
                      opal_setup_dispersion_unused = function(m) {
                        msg <<- conditionMessage(m)
                        invokeRestart("muffleMessage")
                      })
  expect_match(msg, "length_comp_theta of 'ps' in group 'female' is not estimated")
  expect_match(msg, "the fleet in that group")
})

test_that("round 3 nits: vector checks, unnamed-vector hint, init_from() names and old fits", {
  cfg <- gap_config()
  e <- expect_error(weights(cfg, "length_composition", lambda = c(-1, 2)), class = "opal_verb_value")
  expect_no_match(conditionMessage(e), "matched row")
  expect_error(weights(cfg, "length_composition", lambda = "a"), class = "opal_verb_value")
  e <- expect_error(weights(cfg, "length_composition", var_adjust = c(1, 2)), class = "opal_verb_value")
  expect_no_match(conditionMessage(e), "NA")
  expect_match(conditionMessage(e), "c\\(ll = 1\\)")
  expect_error(init_from(cfg, structure(list(1, 2), names = c("rdev_y", "rdev_y"))),
               class = "opal_legacy_argument", regexp = "duplicated")
  expect_error(init_from(cfg, structure(list(1, 2), names = c("rdev_y", ""))),
               class = "opal_legacy_argument", regexp = "duplicated")
  old <- structure(list(parameters = list(rdev_y = 0)), class = c("opal_fit", "list"))
  expect_error(init_from(cfg, old), class = "opal_legacy_argument", regexp = "opal_read")
  expect_error(init_from(cfg, list(rdev_y = matrix(0, 3, 1))), class = "opal_legacy_shape",
               regexp = "dimensions 3 x 1")
  expect_s3_class(init_from(cfg, list(par_sel = rep(0.5, 18))), "opal_config")   # a vector is read in order
})
