# Comparisons of fits of both engines, and start values from them (#301;
# R/opal-compare-engines.R, R/objective-terms.R, R/init-from-names.R).

compare_quiet <- function(...) as.data.frame(s301_quiet(opal_compare(...)))
# The terms by which `x` cannot be compared with a fit of `cfg` as it is.
compare_differ <- function(x, base) {
  table <- compare_quiet(base = base, x = x, what = "objective")
  table$not_comparable[2]
}
compare_table <- function(...) utils::capture.output(print(s301_quiet(opal_compare(...))))

test_that("fits of 0.2.0 alone are compared as before: no new columns, attributes or messages", {
  fit <- names_attach(s301_config(), "0.2.0")
  said <- s301_conditions(table <- opal_compare(a = fit, b = fit, parameters = TRUE))
  expect_identical(nrow(said), 0L)
  expect_false("engine" %in% names(table))
  expect_false("n_compared" %in% names(table))
  expect_null(attr(table, "rules"))
  expect_identical(table$delta, c(0, 0))
  # The terms can be asked for.
  terms <- opal_compare(a = fit, b = fit, what = "objective")
  expect_equal(sum(unlist(terms[1, names(.opal_objective_terms)])), fit$fit$opt$objective)
  expect_identical(terms$not_comparable, rep(NA_character_, 2))
})

test_that("the same model on both engines differs in the engine only", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  both <- list(old = names_attach(cfg, "0.2.0"), new = names_attach(cfg))
  said <- s301_conditions(table <- opal_compare(both, parameters = TRUE))
  expect_identical(nrow(said), 0L)
  expect_identical(table$engine, c("0.2.0", "event_walk"))
  expect_equal(table$delta, c(0, 0), tolerance = 1e-8)
  expect_identical(table$n_compared, c(6L, 6L))
  expect_lt(max(table$max_abs_par_diff), 1e-12)
  expect_identical(attr(table, "rules")$rule, "engine")
  text <- compare_table(both)
  expect_match(text, "engine: 0.2.0 (old); event_walk (new)", fixed = TRUE, all = FALSE)
  # The default preset has other rules, which are named; the data are the same.
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  other <- names_attach(cfg)
  text <- compare_table(old = both$old, new = other)
  expect_match(text, "spawning classes: all (old); from_second (new)", fixed = TRUE, all = FALSE)
  expect_match(text, "length within age: average (old); selected (new)", fixed = TRUE, all = FALSE)
  expect_false(anyNA(compare_quiet(both$old, other)$delta))
})

test_that("objectives are compared only when each term is made of the same data", {
  cfg <- engine_config()
  cfg <- s301_lognormal(cfg, "B0", 800, 0.5)
  base <- names_attach(cfg)
  differ <- function(change, term) {
    changed <- s301_quiet(change(cfg))
    x <- names_attach(changed)
    expect_identical(compare_differ(x, base), term)
    said <- s301_conditions(table <- opal_compare(base = base, x = x))
    if (is.na(term)) {
      expect_identical(nrow(said), 0L)
      expect_false(anyNA(table$delta))
    } else {
      expect_identical(said$class, "opal_compare_objective")
      words <- gsub(", ", " and ", gsub("_", " ", term))
      expect_match(said$text, sprintf("'x' (%s)", words), fixed = TRUE)
      expect_identical(is.na(table$delta), c(FALSE, TRUE))
      expect_identical(table$delta[1], 0)
    }
  }
  edit <- function(part, table, column, f, rows = 1L) function(cfg) {
    cfg[[part]][[table]][[column]][rows] <- f(cfg[[part]][[table]][[column]][rows])
    cfg
  }
  differ(identity, NA_character_)
  # The model may differ: another start, another form.
  differ(function(cfg) parameter_values(cfg, "B0", init = 900), NA_character_)
  differ(edit("data", "indices", "value", function(x) x * 1.01), "index")
  differ(edit("data", "indices", "sd_log", function(x) x * 1.01), "index")
  differ(function(cfg) weights(cfg, "index", lambda = 2), "index")
  differ(function(cfg) weights(cfg, "length_composition", lambda = 2), "length_composition")
  differ(function(cfg) weights(cfg, "length_composition", var_adjust = 0.5), "length_composition")
  differ(function(cfg) weights(cfg, "length_composition", distribution = "multinomial"),
         # The dispersion and its prior go with the distribution.
         "prior, length_composition")
  differ(function(cfg) weights(cfg, "prior", lambda = 2), "prior")
  differ(function(cfg) weights(cfg, "recruitment", lambda = 2), "recruitment")
  differ(function(cfg) s301_lognormal(cfg, "B0", 800, 0.4), "prior")
  differ(function(cfg) s301_lognormal(cfg, "B0", 700, 0.5), "prior")
  # The same number of fish in other bins.
  differ(function(cfg) {
    k <- which(cfg$data$compositions$year == 2001 & cfg$data$compositions$fleet == "a")
    count <- intersect(c("count", "value", "n"), names(cfg$data$compositions))[1]
    cfg$data$compositions[[count]][k] <- rev(cfg$data$compositions[[count]][k])
    cfg
  }, "length_composition")
})

test_that("a fit that cannot be compared does not set the lowest objective", {
  cfg <- s301_config()
  a <- names_attach(cfg)
  double <- names_attach(s301_quiet(weights(cfg, "index", lambda = 100)))
  worse <- names_attach(s301_quiet(parameter_values(cfg, "B0", init = 500)))
  table <- compare_quiet(a = a, double = double, worse = worse)
  expect_identical(is.na(table$delta), c(FALSE, TRUE, FALSE))
  expect_equal(table$delta[c(1, 3)],
               table$objective[c(1, 3)] - min(table$objective[c(1, 3)]))
  # The reference decides.
  table <- compare_quiet(a = a, double = double, worse = worse, reference = "double")
  expect_identical(is.na(table$delta), c(TRUE, FALSE, TRUE))
})

test_that("two rules for a penalty of 0, and a small constant, are no difference", {
  terms <- .opal_term_data(names_attach(engine_config()))
  d <- terms$length_composition
  expect_identical(unique(d$constant_form), "either")
  # The Dirichlet takes the log of its constant.
  sample <- function(distribution, constant, form) {
    .opal_sample_data(10, list(c(4, 6)), distribution, 1, constant, form)
  }
  fit <- names_attach(s301_config())
  same <- function(...) {
    forms <- lapply(c("numbers", "proportions"), function(form) {
      local_mocked_bindings(.opal_term_data_v7 = function(fit) {
        terms$length_composition <- sample(..., form)
        terms
      })
      .opal_term_data(fit)
    })
    !length(.opal_terms_that_differ(forms[[1]], forms[[2]]))
  }
  expect_true(same("multinomial", 1e-8))
  expect_true(same("dirichlet_multinomial", 1e-8))
  expect_true(same("dirichlet", 0))
  expect_false(same("dirichlet", 1e-8))
  expect_false(same("multinomial", 1e-3))
  # The catches cannot be taken: the penalty is above 0 and its rule counts.
  much <- c(400, 60, 80, 60, 20)
  old <- names_attach(s301_config(catch = much), "0.2.0")
  new <- names_attach(s301_config(catch = much))
  expect_gt(.opal_term_values(new)[["penalty"]], 0)
  expect_identical(compare_differ(new, old), "penalty")
  expect_identical(compare_differ(names_attach(s301_config()),
                                  names_attach(s301_config(), "0.2.0")), NA_character_)
})

test_that("both engines describe the data of a model in the same way", {
  cfg <- engine_config(preset = "legacy")
  for (distribution in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    x <- s301_quiet(weights(cfg, "length_composition", distribution = distribution, n_cap = 50))
    data <- lapply(c("0.2.0", "event_walk"), function(e) .opal_term_data(names_attach(x, e)))
    expect_gt(nrow(data[[1]]$length_composition), 0L)
    expect_equal(data[[1]], data[[2]], tolerance = 1e-8, info = distribution)
  }
  # An index, a fleet and a prior without weight are not part of the objective.
  x <- s301_quiet(weights(cfg, "length_composition", target = "a", lambda = 0))
  data <- lapply(c("0.2.0", "event_walk"), function(e) .opal_term_data(names_attach(x, e)))
  expect_identical(nrow(data[[1]]$length_composition), 5L)
  expect_equal(data[[1]], data[[2]], tolerance = 1e-8)
})

test_that("estimates are matched by name; what one fit lacks is named, never 0", {
  names_all_stages()
  plain <- names_attach(engine_config())
  late <- names_attach(names_late())
  said <- s301_conditions(table <- opal_compare(plain = plain, late = late, parameters = TRUE,
                                                what = "fit"))
  text <- said$text[said$class == "opal_compare_estimates"]
  expect_length(text, 1L)
  # cpue, a:l50, a:l95_minus_l50 of one, two of each of the other.
  expect_match(text, "9 estimates are in only one of 'late' and 'plain'", fixed = TRUE)
  expect_match(text, "cpue_2001:catchability", fixed = TRUE)
  expect_identical(table$n_compared, c(13L, 10L))
  # Those that both have start at the same values, though at other places of the vector.
  expect_lt(table$max_abs_par_diff[2], 1e-12)
  # Nothing in common.
  b0 <- names_attach(s301_config(estimate = "B0"))
  q <- names_attach(s301_config(estimate = "catchability"))
  table <- compare_quiet(b0 = b0, q = q, parameters = TRUE)
  expect_identical(table$n_compared, c(1L, 0L))
  expect_identical(table$max_abs_par_diff, c(0, NA))
  # A fit from a data list has no names.
  old <- names_attach(engine_config(), "0.2.0")
  old$configuration$setup <- NULL
  if (is.null(.opal_named_estimates(old))) {
    local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
    said <- s301_conditions(table <- opal_compare(plain = plain, bare = old, parameters = TRUE))
    expect_identical(table$max_abs_par_diff, c(0, NA))
    expect_match(said$text[said$class == "opal_compare_estimates"], "'bare' have no names",
                 fixed = TRUE)
  } else fail("the fit still has names")
})

test_that("one catchability of 0.2.0 for several indices is matched with each of them", {
  fit <- names_attach(engine_config(), "0.2.0")
  named <- .opal_named_rows(fit)
  k <- named$elements$label == "cpue:catchability"
  named$elements$also[k] <- "survey:catchability; other:catchability"
  local_mocked_bindings(.opal_named_rows = function(x) named)
  e <- .opal_named_estimates(fit)$elements
  of <- c("cpue:catchability", "survey:catchability", "other:catchability")
  expect_true(all(of %in% e$label))
  expect_identical(unique(e$engine_name[e$label %in% of]), "log_cpue_q")
  # The 13 estimates of the model and two more labels.
  expect_identical(nrow(e), 13L + 2L)
})

test_that("fits are matched by the configuration's names when the engine renames a vector", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  stored <- names_attach(cfg)
  old <- names_attach(cfg, "0.2.0")
  # A fit of the renamed engine: the same with the new name in each place.
  renamed <- stored
  rename <- function(x) stats::setNames(x, sub("^rdev_y$", "rdev_est", names(x)))
  renamed$parameters <- rename(renamed$parameters)
  renamed$map <- rename(renamed$map)
  renamed$fit$parameters <- rename(renamed$fit$parameters)
  renamed$fit$opt$par <- rename(renamed$fit$opt$par)
  of_old <- list(estimates = .opal_named_estimates(old), data = .opal_term_data(old),
                 values = .opal_named_values(old))
  expect_identical(of_old$data$recruitment$deviations, 5L)
  spec <- .opal_parameter_spec
  spec$engine[spec$engine %in% "rdev_y"] <- "rdev_est"
  local_mocked_bindings(.opal_parameter_spec = spec)
  for (x in list(stored, renamed)) {
    e <- .opal_named_estimates(x)
    expect_setequal(e$elements$label, of_old$estimates$elements$label)
    expect_length(.opal_terms_that_differ(.opal_term_data(x), of_old$data), 0L)
    expect_setequal(.opal_element_key(.opal_named_values(x)), .opal_element_key(of_old$values))
    expect_equal(s301_quiet(init_from(cfg, x))$parameters$init, cfg$parameters$init,
                 tolerance = 1e-12)
  }
  expect_true("rdev_est[2]" %in% e$elements$engine_name)
})

test_that("differences are on the engine scale of the reference, also with another grid", {
  cfg <- engine_config()
  other <- cfg
  k <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "b" &
    cfg$parameters$index == 1
  other$parameters$init[k] <- cfg$parameters$init[k] + 10
  table <- compare_quiet(a = names_attach(cfg), b = names_attach(other), parameters = TRUE)
  mid <- seq(10, 90, by = 10) + 5
  expect_equal(table$max_abs_par_diff[2], 10 / sd(mid), tolerance = 1e-10)
  expect_identical(table$largest_diff_label[2], "b:l50")
  # The same selectivity on another grid: the engine's values differ, the curves do not.
  a <- .opal_named_estimates(names_attach(cfg))
  b <- a
  b$elements$mu <- b$elements$mu + 5
  b$elements$s <- b$elements$s * 2
  kind <- !is.na(b$elements$kind)
  natural <- .opal_table_values(a$elements, a$dt)$estimate
  b$elements$value[kind] <- .opal_sel_to_engine(natural[kind], b$elements$kind[kind],
                                                b$elements$mu[kind], b$elements$s[kind])
  expect_gt(max(abs(b$elements$value - a$elements$value)), 0.1)
  expect_equal(.opal_on_reference_scale(b$elements, b$dt, a$elements, a$dt), a$elements$value,
               tolerance = 1e-10)
})

# Start values ------------------------------------------------------------------------------

test_that("a fit goes back into its own configuration without a change, from either engine", {
  names_all_stages()
  albacore <- engine_albacore()
  # The second has a double normal, whose slots are of several kinds, and a mirror.
  for (cfg in list(engine_config(), engine_swordfish(), albacore, names_parts(), names_late())) {
    said <- s301_conditions(back <- init_from(cfg, names_attach(cfg)))
    expect_identical(said$class[said$class == "opal_init_from_no_values"], character())
    expect_equal(back$parameters$init, cfg$parameters$init, tolerance = 1e-12)
    expect_identical(back$parameters$origin, cfg$parameters$origin)
    back$parameters$init <- cfg$parameters$init
    expect_identical(back, cfg)
  }
})

test_that("each value goes to the row of its name, in another order and calendar", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  from <- s301_attach(s301_object(cfg), shift = seq(0.01, 0.07, by = 0.01))
  par <- from$fit$opt$par
  # Years 2002 to 2006: the deviations of four years are there, that of 2006 is not.
  later <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"),
                       rec_lambda = 1)
  later$calendar$year <- later$calendar$year + 1L
  said <- s301_conditions(to <- .opal_init_by_name(later, from))
  p <- to$parameters
  dev <- unname(par[names(par) == "rdev_y"])
  expect_equal(p$init[p$parameter == "recruitment_deviation"], c(dev[2:5], 0))
  expect_equal(p$init[p$parameter == "B0"], exp(par[["log_B0"]]))
  expect_equal(p$init[p$parameter == "catchability"], exp(par[["log_cpue_q"]]))
  expect_match(said$text[said$class == "opal_init_from_no_rows"], "recruitment_deviation[2001]",
               fixed = TRUE)
  expect_match(said$text[said$class == "opal_init_from_no_values"],
               "recruitment_deviation[2006]", fixed = TRUE)
  # Rows in another order get the same values.
  turned <- cfg
  turned$parameters <- turned$parameters[rev(seq_len(nrow(turned$parameters))), ]
  row.names(turned$parameters) <- NULL
  a <- init_from(cfg, from)$parameters
  b <- init_from(turned, from)$parameters
  expect_equal(rev(b$init), a$init)
  # Only what changed is the user's.
  changed <- a$init != cfg$parameters$init
  expect_identical(sum(changed), 7L)
  expect_identical(a$origin[!changed], cfg$parameters$origin[!changed])
  expect_identical(unique(a$origin[changed]), "user")
})

test_that("start values from both engines are the same, into a model of either", {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  fits <- lapply(c("0.2.0", "event_walk"), function(e) {
    x <- names_attach(cfg, e)
    known <- names_estimates(x)
    # The same shift of each estimate, whatever its place.
    shift <- 0.01 * rank(known$label)[match(names_expanded(x$fit$opt$par), known$engine_name)]
    s301_attach(s301_object(cfg, engine = e), shift = shift)
  })
  init <- lapply(fits, function(x) s301_quiet(init_from(cfg, x))$parameters$init)
  expect_gt(max(abs(init[[1]] - cfg$parameters$init)), 0.01)
  expect_equal(init[[1]], init[[2]], tolerance = 1e-12)
  expect_equal(s301_quiet(.opal_init_by_name(cfg, fits[[1]]))$parameters$init, init[[1]],
               tolerance = 1e-12)
  # From it the new model starts where the fit ended.
  start <- s301_quiet(init_from(cfg, fits[[2]]))
  expect_equal(names_attach(start)$fit$opt$objective, fits[[2]]$fit$opt$objective,
               tolerance = 1e-10)
})

test_that("a late version does not change the other values, and is named", {
  names_all_stages()
  late <- names_late()
  plain <- engine_config()
  k <- late$parameters$parameter == "catchability"
  late$parameters$init[k] <- c(1.5, 2.5)
  late$parameters$init[late$parameters$parameter == "B0"] <- 900
  said <- s301_conditions(to <- init_from(plain, names_attach(late)))
  p <- to$parameters
  expect_equal(p$init[p$parameter == "B0"], 900)
  expect_identical(p$init[p$parameter == "catchability"],
                   plain$parameters$init[plain$parameters$parameter == "catchability"])
  expect_match(said$text[said$class == "opal_init_from_no_rows"],
               "cpue_2001:catchability, cpue_2003:catchability", fixed = TRUE)
  expect_match(said$text[said$class == "opal_init_from_no_values"], "cpue:catchability",
               fixed = TRUE)
})

test_that("a fit of 0.2.0 gives start values to a model that only the new engine runs", {
  late <- names_late()
  expect_error(.opal_adapter_context(late), class = "opal_stage_versions")
  plain <- s301_quiet(parameter_values(engine_config(), "B0", init = 900))
  fit <- names_attach(plain, "0.2.0")
  said <- s301_conditions(to <- init_from(late, fit))
  p <- to$parameters
  expect_equal(p$init[p$parameter == "B0"], 900)
  p$init[p$parameter == "B0"] <- late$parameters$init[late$parameters$parameter == "B0"]
  expect_equal(p$init, late$parameters$init, tolerance = 1e-12)
  expect_match(said$text[said$class == "opal_init_from_no_rows"], "a:l50", fixed = TRUE)
  # A parameter list has no names to go by: the error says what cannot run, as before.
  expect_error(init_from(late, fit$fit$parameters), class = "opal_stage_versions")
})

test_that("a bias adjustment that differs is said and not changed (#373)", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  half <- cfg
  k <- half$parameters$parameter == "recruitment_bias_adjustment"
  expect_true(any(k))
  half$parameters$init[k] <- 0.5
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(half, engine)
    said <- s301_conditions(to <- .opal_init_by_name(cfg, fit))
    expect_identical(said$class, "opal_init_from_bias_kept", info = engine)
    expect_match(said$text, "5 of its values differ", fixed = TRUE)
    expect_equal(to$parameters$init, cfg$parameters$init)
    expect_identical(nrow(s301_conditions(.opal_init_by_name(half, fit))), 0L, info = engine)
  }
})

test_that("values without a row are named with the call that makes them", {
  with_f <- s301_quiet(initial_state(engine_config(), initial_f = c(a = 0.1, b = 0.2),
                                     deviations = c(0.1, 0, 0, 0, 0, 0)))
  plain <- engine_config()
  said <- s301_conditions(init_from(plain, names_attach(with_f)))
  text <- paste(said$text[said$class == "opal_init_from_no_rows"], collapse = " ")
  expect_match(text, "initial_state(", fixed = TRUE)
  # Dispersions of a fit whose distribution has them.
  multinomial <- s301_quiet(weights(plain, "length_composition", distribution = "multinomial"))
  multinomial$parameters <-
    multinomial$parameters[multinomial$parameters$parameter != "length_comp_theta", ]
  said <- s301_conditions(init_from(multinomial, names_attach(plain)))
  text <- paste(said$text, collapse = " ")
  expect_match(text, "distribution = \"dirichlet_multinomial\"", fixed = TRUE)
  # A multinomial fit has none that says anything.
  said <- s301_conditions(init_from(plain, names_attach(multinomial)))
  expect_false(any(said$class == "opal_init_from_no_rows"))
})
