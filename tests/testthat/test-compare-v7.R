# Comparisons of fits of both engines, and start values from them (#301;
# R/opal-compare-engines.R, R/objective-terms.R, R/init-from-names.R).

compare_quiet <- function(...) as.data.frame(s301_quiet(opal_compare(...)))
# In what the fit `x` differs from `base`; with "NA: " before it where they cannot be compared.
compare_differ <- function(x, base) {
  table <- compare_quiet(base = base, x = x, what = c("fit", "objective"))
  expect_identical(is.na(table$delta), !table$comparable)
  paste0(if (!table$comparable[2]) "NA: ", table$differs[2])
}
compare_same <- "NA"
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
  values <- unlist(terms[1, names(.opal_objective_terms)])
  expect_equal(sum(values, na.rm = TRUE), fit$fit$opt$objective)
  # A term that the model does not have is missing, not 0.
  expect_identical(names(values)[is.na(values)], c("prior", "recruitment", "initial_recruitment",
                                                   "length_composition", "weight_composition"))
  expect_identical(terms$comparable, c(TRUE, TRUE))
  expect_identical(terms$differs, rep(NA_character_, 2))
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

test_that("other observations give no `delta`, other weights or priors one with a note", {
  cfg <- engine_config()
  cfg <- s301_lognormal(cfg, "B0", 800, 0.5)
  base <- names_attach(cfg)
  differ <- function(change, term) {
    changed <- s301_quiet(change(cfg))
    x <- names_attach(changed)
    expect_identical(compare_differ(x, base), term)
    said <- s301_conditions(table <- opal_compare(base = base, x = x))
    if (term == compare_same) return(expect_identical(nrow(said), 0L))
    expect_identical(said$class, "opal_compare_objective")
    none <- startsWith(term, "NA: ")
    words <- gsub(", ", " and ", gsub("_", " ", sub("NA: ", "", term)))
    expect_match(said$text, sprintf(if (none) "`delta` is NA for 'x' (%s): the observations" else
      "`delta` is not only a difference in fit for 'x' (%s): the weights", words), fixed = TRUE)
    expect_match(said$text, "what = \"objective\"", fixed = TRUE)
    expect_false(grepl(if (none) "not only" else "is NA", said$text))
  }
  edit <- function(part, table, column, f, rows = 1L) function(cfg) {
    cfg[[part]][[table]][[column]][rows] <- f(cfg[[part]][[table]][[column]][rows])
    cfg
  }
  differ(identity, compare_same)
  # The model may differ: another start, another form.
  differ(function(cfg) parameter_values(cfg, "B0", init = 900), compare_same)
  differ(edit("data", "indices", "value", function(x) x * 1.01), "NA: index")
  differ(edit("data", "indices", "sd_log", function(x) x * 1.01), "index")
  differ(function(cfg) weights(cfg, "index", lambda = 2), "index")
  differ(function(cfg) weights(cfg, "length_composition", lambda = 2), "length_composition")
  differ(function(cfg) weights(cfg, "length_composition", var_adjust = 0.5), "length_composition")
  differ(function(cfg) weights(cfg, "length_composition", n_cap = 20), "length_composition")
  # Not fitted in one of them, with its observations.
  differ(function(cfg) weights(cfg, "index", lambda = 0), "index")
  differ(function(cfg) weights(cfg, "length_composition", target = "a", lambda = 0),
         "length_composition")
  # Only the reason is named, not the prior of the dispersion, which goes with the distribution.
  differ(function(cfg) weights(cfg, "length_composition", distribution = "multinomial"),
         "NA: length_composition")
  # The initial deviations are a term that the other fit does not have; they have adjustments.
  differ(function(cfg) initial_state(cfg, deviations = rep(0.1, 6)),
         "initial_recruitment, bias_adjustment")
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
  }, "NA: length_composition")
})

test_that("another sample size is another weight, whatever the distribution makes of it", {
  # The Dirichlet compares proportions, the multinomial numbers and the Dirichlet-multinomial of
  # the legacy preset whole fish.
  cfg <- engine_config(preset = "legacy")
  of <- function(cfg, distribution, var_adjust, engine) names_attach(s301_quiet(weights(
    cfg, "length_composition", distribution = distribution, var_adjust = var_adjust)), engine)
  # Whole fish are rounded, so a difference has to be more than one fish of a sample.
  other <- cfg
  k <- which(cfg$data$compositions$fleet == "a" & cfg$data$compositions$year == 2002)
  other$data$compositions$count[k] <- c(sum(cfg$data$compositions$count[k]), rep(0, length(k) - 1L))
  for (distribution in c("dirichlet", "multinomial", "dirichlet_multinomial")) {
    base <- of(cfg, distribution, 1, "event_walk")
    for (engine in c("event_walk", "0.2.0")) {
      x <- of(cfg, distribution, 1.7, engine)
      expect_identical(compare_differ(x, base), "length_composition", info = distribution)
      # Other fish are other observations, of any sample size.
      for (var_adjust in c(1, 1.7)) {
        x <- of(other, distribution, var_adjust, engine)
        expect_identical(compare_differ(x, base), "NA: length_composition", info = distribution)
      }
    }
  }
  # At the same sample size one fish is enough.
  other <- cfg
  other$data$compositions$count[k[1:2]] <- other$data$compositions$count[k[1:2]] + c(1, -1)
  x <- of(other, "dirichlet_multinomial", 1, "event_walk")
  expect_identical(compare_differ(x, base), "NA: length_composition")
  # At another size it can be hidden by the rounding, which the note says. It does not where the
  # proportions are equal: at twice the size, with another weight or in another distribution.
  text <- function(...) s301_conditions(opal_compare(base = base, x = of(...)))$text
  sentence <- paste("The observations may differ too for 'x' (length composition), by no more than",
                    "the rounding to whole fish.")
  for (engine in c("event_walk", "0.2.0")) {
    base <- of(cfg, "dirichlet_multinomial", 1, "event_walk")
    expect_match(text(other, "dirichlet_multinomial", 4, engine), sentence, fixed = TRUE)
    expect_match(text(cfg, "dirichlet_multinomial", 1.7, engine), sentence, fixed = TRUE)
    heavy <- s301_quiet(weights(cfg, "length_composition", lambda = 2))
    for (said in c(text(cfg, "dirichlet_multinomial", 0.5, engine),
                   text(heavy, "dirichlet_multinomial", 1, engine))) {
      expect_match(said, "not only a difference in fit", fixed = TRUE)
      expect_no_match(said, "whole fish", fixed = TRUE)
    }
    base <- of(cfg, "multinomial", 1, "event_walk")
    expect_no_match(text(cfg, "multinomial", 1.7, engine), "whole fish", fixed = TRUE)
  }
})

test_that("a fit that cannot be compared does not set the lowest objective", {
  cfg <- s301_config()
  a <- names_attach(cfg)
  other <- cfg
  other$data$indices$value <- 100 * other$data$indices$value
  double <- names_attach(other)
  worse <- names_attach(s301_quiet(parameter_values(cfg, "B0", init = 500)))
  table <- compare_quiet(a = a, double = double, worse = worse)
  expect_identical(is.na(table$delta), c(FALSE, TRUE, FALSE))
  expect_equal(table$delta[c(1, 3)],
               table$objective[c(1, 3)] - min(table$objective[c(1, 3)]))
  # The reference decides.
  table <- compare_quiet(a = a, double = double, worse = worse, reference = "double")
  expect_identical(is.na(table$delta), c(TRUE, FALSE, TRUE))
})

test_that("two rules for a penalty that is nothing are no difference, but the constant's form is", {
  # The catches cannot be taken: the penalty is above 0 and its rule counts.
  much <- c(400, 60, 80, 60, 20)
  old <- names_attach(s301_config(catch = much), "0.2.0")
  new <- names_attach(s301_config(catch = much))
  expect_gt(.opal_term_values(new)[["penalty"]], 0)
  expect_identical(compare_differ(new, old), "penalty")
  expect_match(s301_conditions(opal_compare(old = old, new = new))$text,
               "for 'new' (penalty): the weights, sample sizes, SDs, priors, rules, deviations or",
               fixed = TRUE)
  old <- names_attach(s301_config(), "0.2.0")
  new <- names_attach(s301_config())
  # Far from the limit it is hardly ever exactly 0.
  values <- .opal_term_values
  penalty <- 1e-12
  local_mocked_bindings(.opal_term_values = function(fit) replace(values(fit), "penalty", penalty))
  expect_identical(compare_differ(new, old), compare_same)
  penalty <- 1e-9
  expect_identical(compare_differ(new, old), "penalty")
  penalty <- 0
  # A constant added to the numbers or to the proportions: up to the log of the predicted catch
  # for every fish in a bin where next to nothing is predicted.
  forms <- lapply(c("legacy", "default"), function(p) names_attach(engine_config(preset = p)))
  expect_identical(compare_differ(forms[[2]], forms[[1]]), "NA: length_composition")
  # Also where the proportions are the same.
  forms <- lapply(c("legacy", "default"), function(p) names_attach(s301_quiet(weights(
    engine_config(preset = p), "length_composition", distribution = "multinomial"))))
  proportion <- lapply(forms, function(x) .opal_term_data(x)$length_composition$proportion)
  expect_equal(proportion[[1]], proportion[[2]], tolerance = 1e-12)
  expect_identical(compare_differ(forms[[2]], forms[[1]]), "NA: length_composition")
  # Without a constant there is only one form.
  one <- function(constant) {
    d <- data.frame(distribution = "multinomial", n = 3, constant = constant,
                    constant_form = c("numbers", "proportions"))
    .opal_sample_data(d, list(1:2, 1:2))$constant_form
  }
  expect_identical(unique(one(0)), "none")
  expect_length(unique(one(1e-8)), 2L)
})

test_that("both engines describe the data of a model in the same way", {
  cfg <- engine_config(preset = "legacy")
  same <- function(x, info, differ = character()) {
    fits <- lapply(c("0.2.0", "event_walk"), function(e) names_attach(x, e))
    data <- lapply(fits, function(f) c(.opal_term_data(f), .opal_other_data(f)))
    expect_identical(names_tables(data[[1]], data[[2]]), differ, info = info)
    # A column that one of them lacks would not be compared.
    for (name in names(data[[1]])[vapply(data[[1]], nrow, 1L) > 0L]) {
      expect_setequal(names(data[[1]][[name]]), names(data[[2]][[name]]))
    }
    for (name in c("index", "length_composition", "catch")) {
      place <- lapply(data, function(d) .opal_in_order(d[[name]][c("of", "year", "step_in_year")]))
      expect_false(anyNA(place[[1]]), info = info)
      expect_equal(place[[1]], place[[2]], ignore_attr = TRUE, info = info)
    }
    data[[1]]
  }
  for (distribution in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    data <- same(s301_quiet(weights(cfg, "length_composition", distribution = distribution,
                                    n_cap = 50)), distribution)
    expect_identical(nrow(data$length_composition), 2L * 5L * 9L)
    expect_identical(nrow(data$catch), 10L)
  }
  # Without weight a fleet is not part of the objective.
  data <- same(s301_quiet(weights(cfg, "length_composition", target = "a", lambda = 0)), "lambda")
  expect_identical(unique(.opal_counted(data$length_composition)$of), "b")
  # Model years from October, initial deviations with their bias adjustments, sigma_r; under the
  # default preset, whose rules for the penalty, the constant and the prior of a value that two
  # fleets share are not 0.2.0's.
  data <- same(engine_albacore(), "albacore", c("prior", "penalty", "length_composition"))
  expect_identical(data$initial_recruitment$deviations, 6L)
  expect_gt(nrow(data$bias_adjustment), 5L)
  expect_false(anyNA(data$sigma_r))
})

test_that("both engines describe data and bias adjustments that have no row of their own", {
  # Half-year steps from age 1; fleet a has no catch in 2002, but samples.
  data <- engine_data(years = 2001:2003, month = 3L)
  data$catch$value[data$catch$fleet == "a" & data$catch$year == 2002] <- 0
  cfg <- s301_quiet(opal_config(data, dt = 0.5, catch_method = "harvest_rate",
                                biology = engine_biology(), preset = "legacy"))
  cfg <- s301_quiet(initial_state(cfg, deviations = rep(0.1, 6)))
  p <- cfg$parameters
  initial <- p$parameter == "initial_bias_adjustment"
  p$init[initial] <- seq_len(sum(initial)) / 10
  tables <- function(cfg) lapply(c("0.2.0", "event_walk"), function(e) {
    fit <- names_attach(cfg, e)
    c(.opal_term_data(fit), .opal_other_data(fit))
  })
  # With its rows, and without: then the engines take 1 for the recruitment.
  cfg$parameters <- p
  with <- tables(cfg)
  cfg$parameters <- p[p$parameter != "recruitment_bias_adjustment", ]
  without <- tables(cfg)
  for (d in list(with, without)) {
    expect_identical(names_tables(d[[1]], d[[2]]), character())
    expect_false(anyNA(d[[2]]$length_composition$year))
    expect_setequal(d[[1]]$bias_adjustment$of, d[[2]]$bias_adjustment$of)
  }
  expect_true("initial age 1.5" %in% with[[1]]$bias_adjustment$of)
  expect_true("recruitment 2002 1" %in% without[[2]]$bias_adjustment$of)
})

test_that("the same numbers in another year, series or fleet are other data", {
  cfg <- engine_config()
  # Fleet b has samples of its own.
  k <- cfg$data$compositions$fleet == "b"
  cfg$data$compositions$count[k] <- rev(cfg$data$compositions$count[k]) + 1
  base <- names_attach(cfg)
  differ <- function(change) compare_differ(names_attach(s301_quiet(change(cfg))), base)
  exchange <- function(table, column, i, j) function(cfg) {
    x <- cfg$data[[table]][[column]]
    cfg$data[[table]][[column]][c(i, j)] <- x[c(j, i)]
    cfg
  }
  expect_identical(differ(exchange("indices", "value", 1, 4)), "NA: index")
  first <- which(cfg$data$compositions$fleet == "a" & cfg$data$compositions$year == 2001)
  cfg$data$compositions$count[first] <- rev(cfg$data$compositions$count[first])
  base <- names_attach(cfg)
  expect_identical(differ(exchange("compositions", "count", first, first + 9L)),
                   "NA: length_composition")
  expect_identical(differ(exchange("compositions", "count", which(k), which(!k))),
                   "NA: length_composition")
  # One number among many.
  expect_identical(differ(function(cfg) {
    cfg$data$indices$value[3] <- cfg$data$indices$value[3] * (1 + 1e-5)
    cfg
  }), "NA: index")
  # The order of the rows is none.
  expect_identical(differ(function(cfg) {
    cfg$data$indices <- cfg$data$indices[5:1, ]
    row.names(cfg$data$indices) <- NULL
    cfg
  }), compare_same)
  # The series.
  a <- .opal_term_data(base)
  b <- a
  b$index$of <- "other"
  expect_identical(names_tables(a, b), "index")
  # What a fit does not say is not compared; a column that it says in part is.
  b$index$of <- NA_character_
  expect_identical(names_tables(a, b), character())
  b$index$of <- a$index$of
  b$index$value[2] <- NA
  expect_identical(names_tables(a, b), "index")
  a$index$value[2] <- NA
  b$index <- b$index[rev(seq_len(nrow(b$index))), ]
  expect_identical(names_tables(a, b), character())
  b$index$value[1] <- 2 * b$index$value[1]
  expect_identical(names_tables(a, b), "index")
})

test_that("the same prior on another fleet's dispersion is another prior", {
  cfg <- s301_free(engine_config(), "length_comp_theta")
  of <- function(fleet, engine) {
    names_attach(s301_lognormal(cfg, "length_comp_theta", 2, 0.5, target = fleet), engine)
  }
  for (engine in c("event_walk", "0.2.0")) {
    base <- of("a", engine)
    expect_identical(compare_differ(of("b", engine), base), "prior", info = engine)
  }
  # Both engines name what a prior is of in the same way.
  tables <- lapply(c("event_walk", "0.2.0"), function(e) .opal_term_data(of("a", e))["prior"])
  expect_false(anyNA(tables[[1]]$prior$of))
  expect_identical(names_tables(tables[[1]], tables[[2]]), character())
})

test_that("other catches, fixed sigma_r and bias adjustments are named beside `delta`", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  set <- function(parameter, value) function(cfg) {
    cfg$parameters$init[cfg$parameters$parameter == parameter] <- value
    cfg
  }
  changes <- list(
    catch = function(cfg) {
      cfg$data$catch$value[2] <- cfg$data$catch$value[2] * 1.05
      cfg
    }, sigma_r = set("sigma_r", 0.3),
    bias_adjustment = set("recruitment_bias_adjustment", 0.5))
  for (engine in c("event_walk", "0.2.0")) {
    base <- names_attach(cfg, engine)
    for (name in names(changes)) {
      x <- names_attach(s301_quiet(changes[[name]](cfg)))
      said <- s301_conditions(table <- opal_compare(base = base, x = x))
      expect_identical(table$differs, c(NA, name), info = engine)
      expect_identical(table$comparable, c(TRUE, TRUE), info = engine)
      expect_false(anyNA(table$delta))
      expect_identical(said$class, "opal_compare_objective")
      expect_match(said$text, sprintf("'x' (%s)", gsub("_", " ", name)), fixed = TRUE)
    }
  }
  # One message for fits with a note and fits without `delta`.
  other <- cfg
  other$data$indices$value <- 2 * other$data$indices$value
  said <- s301_conditions(opal_compare(base = base, x = x, y = names_attach(other)))
  expect_identical(said$class, "opal_compare_objective")
  expect_match(said$text, "`delta` is NA for 'y' (index)", fixed = TRUE)
  expect_match(said$text, "difference in fit for 'x' (bias adjustment)", fixed = TRUE)
  # An estimated sigma_r is an estimate.
  free <- s301_lognormal(s301_free(cfg, "sigma_r"), "sigma_r", 0.6, 0.1)
  expect_true(is.na(.opal_other_data(names_attach(free))$sigma_r$value))
})

test_that("a fit with random effects has no `delta` beside one without", {
  cfg <- s301_free(s301_config(rec_lambda = 1, preset = "legacy"), "recruitment_deviation")
  penalised <- names_attach(cfg)
  random <- lapply(c("event_walk", "0.2.0"), function(e) names_attach(s301_random(cfg), e))
  for (x in random) {
    said <- s301_conditions(table <- opal_compare(base = penalised, x = x))
    expect_identical(table$differs, c(NA, "random_effects"))
    expect_identical(is.na(table$delta), c(FALSE, TRUE))
    expect_match(said$text, "'x' (random effects)", fixed = TRUE)
  }
  expect_identical(compare_differ(random[[1]], random[[2]]), compare_same)
})

test_that("a stored fit that this version of the engine reads otherwise is refused", {
  fit <- names_attach(s301_config())
  local_mocked_bindings(.opal_signature_matches = function(...) FALSE,
                        .opal_same_values = function(...) FALSE)
  expect_error(s301_quiet(opal_compare(a = fit, b = fit)), class = "opal_engine_inputs_changed")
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
  local_mocked_bindings(.opal_parameter_spec = spec,
                        .opal_former_names = c(rdev_est = "rdev_y"))
  expect_identical(.opal_random_parameters(list(random = "rdev_y")), "recruitment_deviation")
  expect_identical(.opal_random_parameters(list(random = "rdev_est")), "recruitment_deviation")
  for (x in list(stored, renamed)) {
    e <- .opal_named_estimates(x)
    expect_setequal(e$elements$label, of_old$estimates$elements$label)
    expect_length(names_tables(.opal_term_data(x), of_old$data), 0L)
    expect_setequal(.opal_element_key(.opal_named_values(x)), .opal_element_key(of_old$values))
    expect_equal(s301_quiet(init_from(cfg, x))$parameters$init, cfg$parameters$init,
                 tolerance = 1e-12)
  }
  expect_true("rdev_est[2]" %in% e$elements$engine_name)
})

test_that("an estimate that several rows share is counted once; a rate is per step", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1)
  rows <- which(cfg$parameters$parameter == "recruitment_deviation")
  cfg$parameters$share[rows[2:4]] <- "middle"
  fit <- names_attach(cfg)
  expect_identical(compare_quiet(a = fit, b = fit, parameters = TRUE)$n_compared, c(4L, 4L))
  # log(k x dt), with k the same: half a year against a year.
  k <- cbind(.opal_engine_elements(1L), value = log(0.3 * 0.5))
  k$parameter <- "growth_k"
  reference <- k
  reference$value <- log(0.3)
  expect_equal(.opal_on_reference_scale(k, 0.5, reference, 1), log(0.3))
})

test_that("a curve is named by its quantity, that of a fleet always with the fleet", {
  v <- data.frame(quantity = c("growth", "selectivity_length"), name = c("base", "a"))
  expect_identical(.opal_form_label(v), c("growth", "selectivity_length of 'a'"))
  v <- data.frame(quantity = "growth", name = c("female", "male"))
  expect_identical(.opal_form_label(v), c("growth of 'female'", "growth of 'male'"))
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
  expect_match(text, "initial fishing mortality of 'a' and 'b'", fixed = TRUE)
  expect_no_match(text, "log_init_F_f")
  # Dispersions of a fit whose distribution has them.
  multinomial <- s301_quiet(weights(plain, "length_composition", distribution = "multinomial"))
  multinomial$parameters <-
    multinomial$parameters[multinomial$parameters$parameter != "length_comp_theta", ]
  said <- s301_conditions(init_from(multinomial, names_attach(plain)))
  text <- paste(said$text, collapse = " ")
  expect_match(text, "distribution = \"dirichlet_multinomial\"", fixed = TRUE)
  # Without weight they say nothing.
  none <- names_attach(s301_quiet(weights(plain, "length_composition", lambda = 0)))
  expect_identical(nrow(s301_conditions(init_from(multinomial, none))), 0L)
  # A multinomial fit has none that says anything. 0.2.0's engine has them all the same; the
  # other order of the fleets makes its fit go by name.
  turned <- s301_quiet(weights(engine_config(data = engine_data(fleets = c("b", "a"))),
                               "length_composition", distribution = "multinomial"))
  fit <- names_attach(turned, "0.2.0")
  expect_true("length_comp_theta" %in% .opal_named_values(fit)$parameter)
  expect_identical(nrow(s301_conditions(init_from(multinomial, fit))), 0L)
})

test_that("two steps in a year have start values of their own, and ages theirs", {
  two <- s301_quiet(opal_config(engine_data(years = 2001:2003), dt = 0.5,
                                catch_method = "harvest_rate", biology = engine_biology()))
  k <- two$parameters$parameter == "recruitment_deviation"
  two$parameters$init[k] <- seq_len(sum(k)) / 10
  start <- two
  start$parameters$init[k] <- 0
  for (engine in c("event_walk", "0.2.0")) {
    to <- s301_quiet(init_from(start, names_attach(two, engine)))
    expect_equal(to$parameters$init[k], seq_len(sum(k)) / 10, info = engine)
  }
  # The bias adjustment of one initial age.
  cfg <- engine_albacore()
  other <- cfg
  k <- which(cfg$parameters$parameter == "initial_bias_adjustment")
  other$parameters$init[k[3]] <- 0.25
  for (engine in c("event_walk", "0.2.0")) {
    said <- s301_conditions(.opal_init_by_name(cfg, names_attach(other, engine)))
    expect_match(said$text[said$class == "opal_init_from_bias_kept"],
                 "1 of its values differ from those of `cfg` (first: initial age 3)", fixed = TRUE)
  }
})

test_that("fixed values of `cfg` that the fit replaces are named, on both engines", {
  cfg <- s301_config()
  fit_cfg <- s301_quiet(parameter_values(cfg, "steepness", init = 0.8))
  cfg <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(fit_cfg, engine)
    said <- s301_conditions(to <- init_from(cfg, fit))
    expect_equal(to$parameters$init[to$parameters$parameter == "steepness"], 0.8)
    expect_identical(said$class, "opal_init_from_fixed", info = engine)
    expect_match(said$text, "of `cfg`: steepness (0.8, was 0.6).", fixed = TRUE)
    # The call sets them back.
    call <- sub("^.*To keep those of `cfg`: ", "", said$text)
    here <- environment()
    s301_quiet(eval(parse(text = call), here))
    expect_equal(start$parameters$init, cfg$parameters$init)
    expect_identical(nrow(s301_conditions(init_from(fit_cfg, fit))), 0L, info = engine)
  }
})

test_that("the bare parameter list of a fit of the new engine is refused with the call", {
  cfg <- engine_config()
  fit <- names_attach(cfg)
  for (list_ in list(fit$fit$parameters, fit$parameters)) {
    e <- expect_error(init_from(cfg, list_), class = "opal_legacy_argument")
    expect_match(conditionMessage(e), "init_from(cfg, fit)", fixed = TRUE)
  }
  # Also after a value was changed by hand; one of 0.2.0's engine goes in as before.
  changed <- fit$fit$parameters
  changed$log_B0 <- 7
  expect_error(init_from(cfg, changed), class = "opal_legacy_argument")
  old <- names_attach(cfg, "0.2.0")
  expect_equal(s301_quiet(init_from(cfg, old$fit$parameters))$parameters$init,
               cfg$parameters$init, tolerance = 1e-12)
})

test_that("a fit of 0.2.0 goes by name where the rows of `cfg` are others", {
  value <- function(cfg, version, slot = 1) {
    p <- cfg$parameters
    p$init[p$parameter == "selectivity" & p$version == version & p$index == slot]
  }
  from <- engine_config()
  for (slot in 1:2) {
    k <- from$parameters$parameter == "selectivity" & from$parameters$index == slot
    from$parameters$init[k & from$parameters$version == "a"] <- c(30, 10)[slot]
    from$parameters$init[k & from$parameters$version == "b"] <- c(50, 20)[slot]
  }
  k <- from$parameters$parameter == "recruitment_deviation"
  from$parameters$init[k] <- 1:5 / 10
  fit <- names_attach(from, "0.2.0")
  # Fleets in another order, one fleet less, later years, another length grid.
  turned <- s301_quiet(init_from(engine_config(data = engine_data(fleets = c("b", "a"))), fit))
  one <- s301_quiet(init_from(engine_config(data = engine_data(fleets = "b")), fit))
  for (to in list(turned, one)) {
    expect_equal(c(value(to, "b"), value(to, "b", 2)), c(50, 20))
  }
  expect_equal(c(value(turned, "a"), value(turned, "a", 2)), c(30, 10))
  later <- engine_config(data = engine_data(years = 2003:2007))
  said <- s301_conditions(to <- init_from(later, fit))
  expect_equal(to$parameters$init[to$parameters$parameter == "recruitment_deviation"],
               c(0.3, 0.4, 0.5, 0, 0))
  expect_match(said$text[said$class == "opal_init_from_no_rows"], "recruitment_deviation[2001]",
               fixed = TRUE)
  wide <- engine_data()
  first <- wide$compositions$bin_lower == 10
  wide$compositions <- wide$compositions[!first, ]
  to <- s301_quiet(init_from(engine_config(data = wide), fit))
  expect_equal(c(value(to, "a"), value(to, "b")), c(30, 50))
})

test_that("an index that only `cfg` has does not get the catchability of the fit's index", {
  data <- engine_data()
  second <- data$indices
  second$index <- "survey"
  second$value <- 1000 * second$value
  both <- data
  both$indices <- rbind(data$indices, second)
  cfg <- engine_config(data = both)
  q <- function(cfg, version) {
    p <- cfg$parameters
    p$init[p$parameter == "catchability" & p$version == version]
  }
  from <- engine_config(data = data)
  from$parameters$init[from$parameters$parameter == "catchability"] <- 1.25
  own <- q(cfg, "survey")
  for (engine in c("event_walk", "0.2.0")) {
    said <- s301_conditions(to <- init_from(cfg, names_attach(from, engine)))
    expect_equal(q(to, "cpue"), 1.25, info = engine)
    expect_identical(q(to, "survey"), own, info = engine)
    expect_match(said$text[said$class == "opal_init_from_no_values"], "survey:catchability",
                 fixed = TRUE)
  }
  # A fit of 0.2.0 with one value for both indices gives it to both.
  fit <- names_attach(cfg, "0.2.0")
  fit$parameters$log_cpue_q <- fit$fit$parameters$log_cpue_q <- log(1.25)
  fit$map$log_cpue_q <- NULL
  to <- s301_quiet(init_from(cfg, fit))
  expect_equal(c(q(to, "cpue"), q(to, "survey")), c(1.25, 1.25))
})

test_that("a selectivity value beyond its natural range, and a deviation of 0, are treated so", {
  cfg <- engine_swordfish()
  fit <- names_attach(cfg)
  k <- which(.opal_named_values(fit)$kind == "prob")[1]
  expect_false(is.na(k))
  named <- .opal_named_values(fit)
  named$beyond[k] <- TRUE
  said <- with_mocked_bindings(s301_conditions(init_from(cfg, fit)),
                               .opal_named_values = function(fit) named)
  expect_match(said$text[said$class == "opal_config_selectivity_clamped"], named$label[k],
               fixed = TRUE)
  # The fit has deviations of 0 for years that `cfg` does not have: nothing is lost.
  short <- s301_config(catch = c(40, 60, 80), value = c(1.3, 1.1, 0.9), sd = c(0.1, 0.2, 0.2))
  long <- names_attach(s301_config())
  expect_false("opal_init_from_no_rows" %in% s301_conditions(init_from(short, long))$class)
})
