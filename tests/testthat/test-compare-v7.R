# Comparisons of fits of both engines, and start values from them (#301;
# R/opal-compare-engines.R, R/objective-terms.R, R/init-from-names.R).

compare_quiet <- function(...) as.data.frame(s301_quiet(opal_compare(...)))
init_by_name <- function(cfg, fit) {
  .opal_init_by_name(cfg, fit, .opal_init_elements(fit), .opal_init_rows(cfg))
}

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
  # Both leave out the fish beyond the length grid, unless the setting says otherwise (#304).
  expect_no_match(text, "length grid tails")
  tails <- setting(engine_config(), "length_grid_tails", "accumulate")
  text <- compare_table(old = names_attach(engine_config(), "0.2.0"), new = names_attach(tails))
  expect_match(text, "length grid tails: renormalise (old); accumulate (new)", fixed = TRUE,
               all = FALSE)
  expect_false(anyNA(compare_quiet(both$old, other)$delta))
})

test_that("other observations give no `delta`, other weights or priors one with a note", {
  cfg <- engine_config()
  cfg <- s301_lognormal(cfg, "B0", 800, 0.5)
  base <- names_attach(cfg)
  # `of`: the fleet, where only one differs.
  differ <- function(change, term, of = "") {
    changed <- s301_quiet(change(cfg))
    x <- names_attach(changed)
    expect_identical(compare_differ(x, base), term)
    said <- s301_conditions(table <- opal_compare(base = base, x = x))
    if (term == compare_same) return(expect_identical(nrow(said), 0L))
    expect_identical(said$class, "opal_compare_objective")
    none <- startsWith(term, "NA: ")
    words <- paste0(gsub(", ", " and ", gsub("_", " ", sub("NA: ", "", term))), of)
    expect_match(said$text, sprintf(if (none) {
      "The objective cannot be compared for 'x' (%s): the observations"
    } else {
      "A difference in the objective is not only a difference in fit for 'x' (%s): the weights"
    }, words), fixed = TRUE)
    expect_match(said$text, "what = \"objective\"", fixed = TRUE)
    expect_false(grepl(if (none) "not only" else "cannot be compared", said$text))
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
         "length_composition", " of 'a'")
  # Only the reason is named, not the prior of the dispersion, which goes with the distribution.
  differ(function(cfg) weights(cfg, "length_composition", distribution = "multinomial"),
         "NA: length_composition")
  # Estimated initial deviations are a term that the other fit does not have; they have adjustments.
  # Fixed ones are not in the density (#361).
  differ(function(cfg) initial_state(cfg, deviations = rep(0.1, 6)), "bias_adjustment")
  differ(function(cfg) {
    parameter_values(initial_state(cfg, deviations = rep(0.1, 6)), "initial_deviation",
                     estimate = TRUE)
  }, "initial_recruitment, bias_adjustment")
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
  }, "NA: length_composition", " of 'a'")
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

test_that("other bins are other observations, and leaving fish out another likelihood", {
  # The outer bins are empty, so that a size range changes no proportion.
  data <- engine_data()
  outer <- data$compositions$bin_lower %in% c(10, 90)
  data$compositions$count[outer] <- 0
  cfg <- s301_quiet(weights(engine_config(data = data), "length_composition",
                            distribution = "multinomial", add_to_comp = 0))
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  range <- function(cfg, low, high, tails, engine = "event_walk") names_attach(s301_quiet(weights(
    cfg, "length_composition", min_size = low, max_size = high, tails = tails)), engine)
  whole <- names_attach(cfg)
  # The model's own ends cut nothing off, whatever the rule.
  for (tails in c("accumulate", "truncate")) {
    expect_identical(compare_differ(range(cfg, 10, 90, tails), whole), compare_same)
  }
  pooled <- range(cfg, 20, 80, "accumulate")
  cut <- range(cfg, 20, 80, "truncate")
  expect_identical(compare_differ(pooled, whole), "NA: length_composition")
  expect_identical(compare_differ(cut, pooled), "NA: length_composition")
  same <- lapply(list(pooled, cut), function(x) .opal_term_data(x)$length_composition$proportion)
  expect_equal(same[[1]], same[[2]])
  # The same fish in bins that are 20 cm further on.
  other <- data
  bins <- c("bin_lower", "bin_upper")
  other$compositions[bins] <- other$compositions[bins] + 20
  further <- s301_quiet(weights(engine_config(data = other), "length_composition",
                                distribution = "multinomial", add_to_comp = 0))
  further$parameters$prior <- "none"
  further$parameters$prior_par1 <- further$parameters$prior_par2 <- NA_real_
  expect_identical(compare_differ(names_attach(further), whole), "NA: length_composition")
  # Both engines say the same of one model.
  legacy <- s301_quiet(weights(engine_config(data = data, preset = "legacy"),
                               "length_composition", distribution = "multinomial"))
  fits <- list()
  for (tails in c("accumulate", "truncate")) {
    both <- lapply(c("event_walk", "0.2.0"), range, cfg = legacy, low = 20, high = 80,
                   tails = tails)
    expect_identical(compare_differ(both[[1]], both[[2]]), compare_same, info = tails)
    fits <- c(fits, both)
  }
  for (pair in list(c(1, 3), c(1, 4), c(3, 2))) {
    expect_identical(compare_differ(fits[[pair[1]]], fits[[pair[2]]]), "NA: length_composition")
  }
})

test_that("fish that the same rule leaves out in only one model are no other likelihood", {
  # The samples end at 100 cm; the model at 100, 130 or 160 cm.
  grid <- function(top, tails) {
    cfg <- engine_config(length_bins = c(start = 10, width = 10, count = top / 10 - 1))
    names_attach(s301_quiet(weights(cfg, "length_composition", distribution = "multinomial",
                                    add_to_comp = 0, tails = tails)))
  }
  cuts <- function(x, type = "length") {
    any(.opal_term_data(x)[[paste0(type, "_composition")]]$truncated)
  }
  own <- grid(100, "truncate")
  wide <- grid(160, "truncate")
  expect_identical(c(cuts(own), cuts(wide)), c(FALSE, TRUE))
  expect_false(grepl("length_composition", compare_differ(wide, own)))
  expect_false(grepl("length_composition", compare_differ(own, wide)))
  expect_false(grepl("length_composition", compare_differ(wide, grid(130, "truncate"))))
  # Another rule, where one of the models has fish outside the bins, in both directions.
  for (pair in list(list(wide, grid(100, "accumulate")), list(wide, grid(160, "accumulate")))) {
    expect_identical(compare_differ(pair[[1]], pair[[2]]), "NA: length_composition")
    expect_identical(compare_differ(pair[[2]], pair[[1]]), "NA: length_composition")
  }
  expect_false(grepl("length_composition", compare_differ(own, grid(160, "accumulate"))))
})

test_that("weight samples have the rule of their bins, whatever the model's weights are", {
  data <- function(top) {
    x <- engine_data()
    x$compositions$type <- "weight"
    edges <- seq(0, top, length.out = 10)
    x$compositions$bin_lower <- rep(edges[-10], 10)
    x$compositions$bin_upper <- rep(edges[-1], 10)
    x
  }
  fit <- function(a, preset, tails, engine = "event_walk", bins = 9, limits = NA) {
    cfg <- engine_config(engine_biology(length_weight = c(a = a, b = 3)), data(9),
                         preset = preset, length_bins = c(start = 10, width = 10, count = 9))
    if (preset == "legacy") {
      cfg$settings <- .opal_set_settings(cfg$settings, list(
        weight_bin_start = 0, weight_bin_width = 1, weight_bin_count = as.integer(bins)))
    }
    names_attach(s301_quiet(weights(cfg, "weight_composition", distribution = "multinomial",
                                    add_to_comp = 0, tails = tails, max_size = limits)), engine)
  }
  weight <- function(x, y) grepl("weight_composition", compare_differ(x, y))
  tails <- function(x) unique(.opal_term_data(x)$weight_composition$tails)
  cuts <- function(x) any(.opal_term_data(x)$weight_composition$truncated)
  # The heaviest fish of the model weigh 10 or 8 kg, the samples end at 9 kg.
  for (preset in c("default", "legacy")) {
    heavy <- fit(1e-5, preset, "truncate")
    light <- fit(8e-6, preset, "truncate")
    expect_identical(c(cuts(heavy), cuts(light)), c(TRUE, FALSE), info = preset)
    expect_false(weight(heavy, light), info = preset)
    expect_false(weight(light, heavy), info = preset)
    pooled <- fit(1e-5, preset, "accumulate")
    expect_true(weight(pooled, light) == (preset == "legacy"), info = preset)
    expect_true(weight(pooled, heavy), info = preset)
  }
  # The legacy preset has fish above its own weight bins in none, on both engines.
  heavy <- list(fit(1e-5, "legacy", "accumulate"), fit(1e-5, "legacy", "accumulate", "0.2.0"))
  light <- fit(8e-6, "legacy", "accumulate")
  for (x in heavy) {
    expect_identical(tails(x), "weight_bins")
    expect_true(cuts(x))
    expect_false(weight(x, light))
    expect_true(weight(x, fit(1e-5, "default", "accumulate")))
  }
  expect_false(weight(heavy[[1]], heavy[[2]]))
  # Samples on other bins than the model's go to the end bins, also when all are the model's.
  for (engine in c("event_walk", "0.2.0")) {
    longer <- fit(1e-5, "legacy", "accumulate", engine, bins = 12)
    expect_identical(tails(longer), "accumulate")
    expect_true(weight(longer, heavy[[1]]))
    # A size range is for the model's own bins.
    expect_identical(tails(fit(1e-5, "legacy", "accumulate", engine, limits = 6)), "weight_bins")
  }
})

test_that("a data list without bin schemes pools the fish outside its range", {
  # As get_length_like() does for it, so a fit that cuts them off is another likelihood.
  d <- .opal_data_of(names_attach(engine_config(), "0.2.0"))
  d$lf_scheme <- d$lf_scheme_edges <- NULL
  d$lf_minbin[1] <- 2L
  own <- .opal_composition_native_edges(d, "lf")
  bins <- .opal_bins_v6(d, "lf", data.frame(fishery = 1L))[[1]]
  k <- 2:d$lf_maxbin[1]
  expect_identical(bins, data.frame(lower = own[k], upper = own[k + 1L], truncated = FALSE))
  # Weight bins that not all of the model's lengths reach leave fish out.
  w <- list(wf_minbin = 1L, wf_maxbin = 2L, wf_rebin_matrix = matrix(c(1, 0, 0, 1, 0, 0.5), 2))
  local_mocked_bindings(.opal_composition_native_edges = function(...) c(0, 1, 2))
  expect_true(all(.opal_bins_v6(w, "wf", data.frame(fishery = 1L))[[1]]$truncated))
  w$wf_rebin_matrix[2, 3] <- 1
  expect_false(any(.opal_bins_v6(w, "wf", data.frame(fishery = 1L))[[1]]$truncated))
})

test_that("samples rounded to whole fish in only one of the fits are the same observations", {
  data <- engine_data()
  k <- data$compositions$fleet == "a" & data$compositions$year == 2001
  data$compositions$count[k] <- c(1, 15, 10, 10, 10, 10, 10, 5, 5)
  fit <- function(preset, engine = "event_walk") names_attach(s301_quiet(weights(
    engine_config(data = data, preset = preset), "length_composition",
    distribution = "dirichlet_multinomial", add_to_comp = 0, var_adjust = 2)), engine)
  default <- fit("default")
  for (x in list(fit("legacy"), fit("legacy", "0.2.0"))) {
    d <- lapply(list(default, x), function(x) .opal_term_data(x)$length_composition)
    expect_equal(d[[1]]$n, d[[2]]$n)
    expect_gt(max(abs(d[[1]]$proportion - d[[2]]$proportion)), 0.01)
    said <- s301_conditions(table <- opal_compare(x = x, default = default, reference = 2))
    expect_identical(table$comparable, c(TRUE, TRUE))
    expect_match(said$text, "may differ too for 'x' (length composition)", fixed = TRUE)
  }
  # Nothing to round: no difference.
  even <- function(preset) names_attach(s301_quiet(weights(
    engine_config(preset = preset), "length_composition", distribution = "dirichlet_multinomial",
    add_to_comp = 0)))
  expect_false(grepl("length_composition", compare_differ(even("legacy"), even("default"))))
})

test_that("a fit without names and a weight of 0 has its observations all the same", {
  cfg <- s301_config()
  new <- names_attach(cfg)
  bare <- function(cfg) {
    x <- names_attach(cfg, "0.2.0")
    x$configuration$setup <- NULL
    x
  }
  local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
  none <- bare(s301_quiet(weights(cfg, "index", lambda = 0)))
  expect_match(compare_differ(none, new), "^index")
  other <- cfg
  other$data$indices$value <- 1.1 * other$data$indices$value
  none <- bare(s301_quiet(weights(other, "index", lambda = 0)))
  expect_identical(compare_differ(none, new), "NA: index")
})

test_that("the message speaks of the objective, and only where it is shown", {
  cfg <- s301_config()
  a <- names_attach(cfg)
  b <- names_attach(s301_quiet(weights(cfg, "index", lambda = 2)))
  other <- cfg
  other$data$indices$value[1] <- 2
  no <- names_attach(other)
  said <- s301_conditions(table <- opal_compare(a = a, b = b, no = no, what = "diagnostics"))
  expect_identical(nrow(said), 0L)
  expect_false(any(c("comparable", "differs", "delta") %in% names(table)))
  said <- s301_conditions(table <- opal_compare(a = a, b = b, no = no, what = "objective"))
  expect_identical(table$comparable, c(TRUE, TRUE, FALSE))
  expect_match(said$text, "The objective cannot be compared for 'no' (index)", fixed = TRUE)
  expect_match(said$text, "A difference in the objective is not only a difference in fit for 'b'",
               fixed = TRUE)
  expect_no_match(said$text, "delta|See opal_compare")
  said <- s301_conditions(opal_compare(a = a, b = b, what = c("fit", "objective")))
  expect_match(said$text, "is not only a difference in fit", fixed = TRUE)
  expect_no_match(said$text, "See opal_compare")
  # A stored fit that this version reads otherwise is refused in each case.
  local_mocked_bindings(.opal_check_engine_inputs = function(x) stop("read otherwise"))
  expect_error(opal_compare(a = a, b = b, what = "diagnostics"), "read otherwise")
})

test_that("a curve that a fit does not name is unknown, and a version keeps its name", {
  ev <- names_attach(s301_config())
  bare <- names_attach(s301_config(), "0.2.0")
  bare$configuration$setup <- NULL
  local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
  text <- compare_table(ev = ev, bare = bare)
  expect_match(text, "logistic (ev); (unknown) (bare)", fixed = TRUE, all = FALSE)
  expect_no_match(text, "(none)", fixed = TRUE)
  names_all_stages()
  text <- compare_table(late = names_attach(names_late()), plain = names_attach(engine_config()))
  expect_match(text, "selectivity length of 'a_2004': logistic (late); (none) (plain)",
               fixed = TRUE, all = FALSE)
})

test_that("estimates of length and age selectivity, or in other units, are not matched", {
  cfg <- engine_config()
  length <- s301_quiet(form(cfg, "selectivity_length", "a", "double_normal"))
  none <- s301_quiet(form(cfg, "selectivity_length", "a", "none"))
  age <- s301_quiet(form(none, "selectivity_age", "a", "double_normal"))
  said <- s301_conditions(table <- opal_compare(
    length = names_attach(length), age = names_attach(age), parameters = TRUE))
  said <- said$text[said$class == "opal_compare_estimates"]
  expect_match(said, "8 estimates are in only one", fixed = TRUE)
  expect_match(said, "a:peak (selectivity_length)", fixed = TRUE)
  expect_equal(table$max_abs_par_diff[2], 0, tolerance = 1e-12)
  # The same model in other units: its values are not compared, those without a unit are.
  a <- names_attach(engine_config())
  b <- a
  local_mocked_bindings(.opal_named_rows = local({
    real <- .opal_named_rows
    function(x) {
      out <- real(x)
      if (isTRUE(attr(x, "mm"))) {
        k <- out$elements$unit %in% "cm"
        out$elements$unit[k] <- "mm"
        out$elements$value[k] <- out$elements$value[k] + 9
      }
      out
    }
  }))
  attr(b, "mm") <- TRUE
  local_mocked_bindings(validate_opal_obj = function(x, ...) invisible(x))
  said <- s301_conditions(table <- opal_compare(a = a, b = b, parameters = TRUE))
  said <- said$text[said$class == "opal_compare_estimates"]
  expect_match(said, "another unit in 'b' than in 'a' are not compared: a:l50 (mm, cm)",
               fixed = TRUE)
  expect_equal(table$max_abs_par_diff, c(0, 0))
  expect_lt(table$n_compared[2], table$n_compared[1])
  # B0 as biomass and as spawning output.
  local_mocked_bindings(.opal_named_estimates = local({
    real <- .opal_named_estimates
    function(fit) {
      out <- real(fit)
      if (isTRUE(attr(fit, "mm"))) out$elements$unit[out$elements$label == "B0"] <- "t"
      out
    }
  }))
  said <- s301_conditions(opal_compare(a = a, b = b, parameters = TRUE))
  unit <- .opal_named_estimates(a)$elements
  unit <- unit$unit[unit$label == "B0"]
  expect_match(said$text, sprintf("B0 (t, %s)", if (is.na(unit)) "no unit" else unit),
               fixed = TRUE, all = FALSE)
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
    .opal_sample_data(d, list(1:2, 1:2), rep(list(data.frame(bin = 1:2)), 2))$constant_form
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
  # default preset, whose rules for the penalty, the constant, the prior of a value that two
  # fleets share and the density of initial deviations that share one (#361) are not 0.2.0's.
  data <- same(engine_albacore(), "albacore",
               c("prior", "penalty", "initial_recruitment", "length_composition"))
  expect_identical(data$initial_recruitment$deviations, 6L)
  legacy <- engine_albacore()
  legacy$settings$value[[which(legacy$settings$setting == "preset")]] <- "legacy"
  said <- vapply(c("0.2.0", "event_walk"), function(engine) {
    .opal_term_data(names_attach(legacy, engine))$initial_recruitment$deviations
  }, 1)
  expect_equal(unname(said), c(6, 6))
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
  expect_match(said$text, "The objective cannot be compared for 'y' (index)", fixed = TRUE)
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
  cfg <- names_two_indices()
  q <- cfg$parameters$parameter == "catchability"
  cfg$parameters$init[q] <- c(cpue = 2, survey = 5)[cfg$parameters$version[q]]
  one <- names_one_q(1.25)
  new <- names_attach(cfg)
  n <- sum(cfg$parameters$estimate)
  # The survey's is the farther one, by either fit's name; all other estimates are equal.
  table <- compare_quiet(new = new, one = one, parameters = TRUE)
  expect_identical(table$largest_diff_label[2], "survey:catchability")
  expect_equal(table$max_abs_par_diff[2], log(5 / 1.25), tolerance = 1e-10)
  expect_equal(table$n_compared[2], n)
  table <- compare_quiet(one = one, new = new, parameters = TRUE)
  expect_identical(table$largest_diff_label[2], "survey:catchability")
  expect_identical(table$largest_diff[2], "log_cpue_q")
  expect_equal(table$max_abs_par_diff[2], log(5 / 1.25), tolerance = 1e-10)
})

test_that("fits are matched by the configuration's names, not by those of the engines", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  new <- names_attach(cfg)
  old <- names_attach(cfg, "0.2.0")
  expect_identical(.opal_random_parameters(list(random = "rdev_y")), "recruitment_deviation")
  expect_identical(.opal_random_parameters(list(random = "rdev_est")), "recruitment_deviation")
  e <- lapply(list(new, old), function(x) .opal_named_estimates(x)$elements)
  expect_setequal(e[[1]]$label, e[[2]]$label)
  expect_true("rdev_est[2]" %in% e[[1]]$engine_name)
  expect_true("rdev_y[2]" %in% e[[2]]$engine_name)
  expect_identical(.opal_term_data(old)$recruitment$deviations, 5L)
  expect_length(names_tables(.opal_term_data(new), .opal_term_data(old)), 0L)
  values <- lapply(list(new, old), function(x) .opal_named_values(.opal_init_elements(x)))
  expect_setequal(.opal_element_key(values[[1]]), .opal_element_key(values[[2]]))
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
  expect_identical(.opal_form_label(v), c("growth", "selectivity length of 'a'"))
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
  said <- s301_conditions(to <- init_by_name(later, from))
  p <- to$parameters
  dev <- unname(par[names(par) == "rdev_est"])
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
  expect_equal(s301_quiet(init_by_name(cfg, fits[[1]]))$parameters$init, init[[1]],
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

test_that("a fit of 0.2.0: a bias adjustment that differs is said and not changed (#373)", {
  cfg <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                     preset = "legacy")
  half <- cfg
  k <- half$parameters$parameter == "recruitment_bias_adjustment"
  expect_true(any(k))
  half$parameters$init[k] <- 0.5
  # That of a fit of the new engine is taken: test-bias-adjustment-v7.R.
  for (engine in "0.2.0") {
    fit <- names_attach(half, engine)
    said <- s301_conditions(to <- init_by_name(cfg, fit))
    expect_identical(said$class, "opal_init_from_bias_kept", info = engine)
    expect_match(said$text, "5 of its values differ", fixed = TRUE)
    expect_equal(to$parameters$init, cfg$parameters$init)
    expect_identical(nrow(s301_conditions(init_by_name(half, fit))), 0L, info = engine)
    # Without rows the model takes 1. The calls of the message add them, then they can be set.
    none <- cfg
    none$parameters <- none$parameters[!k, ]
    said <- s301_conditions(start <- init_by_name(none, fit))
    expect_match(said$text, "5 of its values differ", fixed = TRUE)
    calls <- sub("\\.\\s*$", "", sub("^.*to add them first: ", "", said$text))
    cfg2 <- local({
      cfg <- start
      s301_quiet(eval(parse(text = calls)))
      s301_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 0.5))
    })
    expect_identical(nrow(s301_conditions(init_by_name(cfg2, fit))), 0L, info = engine)
    d <- cfg2$parameters$parameter == "recruitment_deviation"
    expect_identical(cfg2$parameters[d, ], start$parameters[d, ], ignore_attr = TRUE)
  }
  # An initial deviation takes 0 without a row.
  cfg <- s301_quiet(initial_state(engine_config(), deviations = rep(0.1, 6)))
  none <- cfg
  none$parameters <- none$parameters[none$parameters$parameter != "initial_bias_adjustment", ]
  said <- s301_conditions(init_by_name(none, names_attach(cfg, "0.2.0")))
  expect_match(said$text, "6 of its values differ", fixed = TRUE)
  expect_match(said$text, "\"initial_deviation\", estimate = FALSE)", fixed = TRUE)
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
  expect_true("length_comp_theta" %in% .opal_named_values(.opal_init_elements(fit))$parameter)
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
  said <- s301_conditions(init_by_name(cfg, names_attach(other, "0.2.0")))
  expect_match(said$text[said$class == "opal_init_from_bias_kept"],
               "1 of its values differ from those of `cfg` (first: initial age 3)", fixed = TRUE)
  # Taken from a fit of the new engine.
  said <- s301_conditions(to <- init_by_name(cfg, names_attach(other)))
  expect_match(said$text[said$class == "opal_init_from_bias_taken"],
               "1 initial-age deviation(s) (`initial_bias_adjustment`, mean 0.25", fixed = TRUE)
  expect_identical(which(to$parameters$init != cfg$parameters$init), k[3])
})

test_that("fixed values of `cfg` stay, or are replaced on request, on both engines (#373)", {
  cfg <- s301_config()
  fit_cfg <- s301_quiet(parameter_values(cfg, "steepness", init = 0.8))
  cfg <- s301_quiet(parameter_values(cfg, "steepness", init = 0.6))
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(fit_cfg, engine)
    steepness <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "steepness"]
    said <- s301_conditions(kept <- init_from(cfg, fit))
    expect_equal(steepness(kept), 0.6)
    # Nothing else differs, and no row says that the user changed it.
    expect_identical(kept$parameters, cfg$parameters)
    expect_identical(said$class, "opal_init_from_fixed", info = engine)
    expect_match(said$text, "keeps its fixed values where the fit has others: steepness (0.6 in `cfg`, 0.8 in the fit)",
                 fixed = TRUE)
    # The call of each message gives the other.
    other <- function(text) {
      call <- regmatches(text, regexpr("init_from\\(cfg, fit, fixed = \"[a-z]+\"\\)", text))
      s301_quiet(eval(parse(text = call), list(cfg = cfg, fit = fit)))
    }
    replaced <- other(said$text)
    expect_equal(steepness(replaced), 0.8)
    said <- s301_conditions(init_from(cfg, fit, fixed = "replace"))
    expect_identical(said$class, "opal_init_from_fixed", info = engine)
    expect_match(said$text, "replace fixed values of `cfg`: steepness (0.6 in `cfg`, 0.8 in the fit)",
                 fixed = TRUE)
    expect_identical(other(said$text)$parameters, kept$parameters)
    expect_identical(nrow(s301_conditions(init_from(fit_cfg, fit))), 0L, info = engine)
  }
  # A parameter list of 0.2.0.
  values <- names_attach(fit_cfg, "0.2.0")$fit$parameters
  expect_equal(steepness(s301_quiet(init_from(cfg, values))), 0.6)
  expect_equal(steepness(s301_quiet(init_from(cfg, values, fixed = "replace"))), 0.8)
  for (wrong in list("both", c("keep", "replace"), NA, TRUE)) {
    expect_error(init_from(cfg, values, fixed = wrong), "must be \"keep\" or \"replace\"",
                 class = "opal_fn_option")
  }
})

test_that("a fixed deviation keeps its value and its bias adjustment, or takes both (#373)", {
  free <- s301_config(estimate = c("catchability", "recruitment_deviation"), rec_lambda = 1,
                      preset = "legacy")
  free <- s301_quiet(parameter_values(free, "recruitment_bias_adjustment", init = 0.5))
  free <- s301_quiet(parameter_values(free, "recruitment_deviation", init = 1:5 / 10))
  cfg <- s301_quiet(parameter_values(free, "recruitment_deviation", index = 2, init = -0.3,
                                     estimate = FALSE))
  cfg <- s301_quiet(parameter_values(cfg, "recruitment_bias_adjustment", init = 1))
  at <- function(cfg, parameter) cfg$parameters$init[cfg$parameters$parameter == parameter]
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(free, engine)
    keep <- s301_quiet(init_from(cfg, fit))
    expect_equal(at(keep, "recruitment_deviation"), c(0.1, -0.3, 0.3, 0.4, 0.5), info = engine)
    replace <- s301_quiet(init_from(cfg, fit, fixed = "replace"))
    expect_equal(at(replace, "recruitment_deviation"), 1:5 / 10, info = engine)
    # Estimated ones take that of a fit of the new engine only, in place of the default.
    others <- if (engine == "event_walk") 0.5 else 1
    expect_equal(at(keep, "recruitment_bias_adjustment"), replace(rep(others, 5), 2, 1),
                 info = engine)
    expect_equal(at(replace, "recruitment_bias_adjustment"), replace(rep(others, 5), 2, 0.5),
                 info = engine)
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
  cfg <- names_two_indices()
  q <- function(cfg, version) {
    p <- cfg$parameters
    p$init[p$parameter == "catchability" & p$version == version]
  }
  from <- engine_config()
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
  # Also by name, where the years are others.
  later <- cfg
  later$calendar$year <- later$calendar$year + 1L
  for (to in list(cfg, later)) {
    said <- s301_conditions(to <- init_from(to, names_one_q(1.25)))
    expect_equal(c(q(to, "cpue"), q(to, "survey")), c(1.25, 1.25))
    expect_false(any(grepl("survey", said$text)))
  }
  # What an index has by its name is the same.
  e <- .opal_engine_elements(1L)
  e[c("label", "also", "parameter", "target")] <-
    list("cpue:index_extra_sd", "a:b:index_extra_sd", "index_extra_sd", "cpue")
  e <- .opal_of_every_index(e)
  expect_identical(e$target, c("cpue", "a:b"))
  expect_identical(e$version, c(NA_character_, NA))
})

test_that("values in other units are refused, on both engines", {
  cfg <- s301_config()
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(cfg, engine)
    for (unit in list(c("length_units", "mm"), c("mass_units", "t"), c("count_units", "n"))) {
      other <- setting(cfg, unit[1], unit[2])
      error <- expect_error(init_from(other, fit), class = "opal_init_from_units")
      expect_match(conditionMessage(error), sprintf("\"%s\" in `cfg`", unit[2]), fixed = TRUE)
      # The call that the message gives does it.
      call <- sub("[.]\\s*$", "", sub("^.*set these first: ", "", conditionMessage(error)))
      set <- local({
        cfg <- other
        s301_quiet(eval(parse(text = call)))
      })
      expect_identical(.opal_setting(set, unit[1]), .opal_setting(cfg, unit[1]))
      expect_s3_class(s301_quiet(init_from(set, fit)), "opal_config")
      # A parameter list says nothing of its units.
      if (engine == "0.2.0") {
        expect_s3_class(s301_quiet(init_from(other, fit$fit$parameters)), "opal_config")
      }
    }
  }
})

test_that("selectivities that a fit no longer names are said, not guessed", {
  # Two fleets share a version until opal_update() gives one of them another value.
  cfg <- engine_albacore()
  x <- s301_object(cfg, engine = "0.2.0")
  expect_false(is.null(.opal_sel_recorded_versions(x)))
  p <- x$parameters
  p$par_sel[2, 5] <- 1
  fit <- s301_attach(s301_quiet(opal_update(x, parameters = p)))
  expect_null(.opal_sel_recorded_versions(fit))
  later <- cfg
  later$calendar$year <- later$calendar$year + 1L
  said <- s301_conditions(to <- init_from(later, fit))
  text <- said$text[said$class == "opal_init_from_no_rows"]
  expect_match(text, "its values of selectivity (par_sel) are", fixed = TRUE, all = FALSE)
  expect_false(any(grepl("l50", said$text)))
  k <- later$parameters$parameter == "selectivity"
  expect_identical(to$parameters$init[k], later$parameters$init[k])
})

test_that("what the model takes without a row, or the fit does not use, is not lost", {
  by_name <- engine_config(data = engine_data(fleets = c("b", "a")))
  f <- function(value, preset) names_attach(s301_quiet(initial_state(
    engine_config(preset = preset), initial_f = c(a = value, b = value))))
  no_rows <- function(...) {
    said <- s301_conditions(init_from(...))
    said$text[said$class == "opal_init_from_no_rows"]
  }
  expect_length(no_rows(by_name, f(1e-8, "default")), 0L)
  expect_match(no_rows(by_name, f(0.1, "default")), "initial fishing mortality", fixed = TRUE)
  # The dispersion of a fleet whose samples have no weight.
  fit <- names_attach(s301_quiet(weights(engine_config(), "length_composition", target = "b",
                                         lambda = 0)))
  multinomial <- s301_quiet(weights(by_name, "length_composition", distribution = "multinomial"))
  multinomial$parameters <-
    multinomial$parameters[multinomial$parameters$parameter != "length_comp_theta", ]
  text <- no_rows(multinomial, fit)
  expect_match(text, "length composition dispersion of 'a'", fixed = TRUE)
  expect_no_match(text, "'b'", fixed = TRUE)
})

test_that("a dispersion of samples that are not used is not said to lack a value", {
  # Setup holds it, whatever its row says.
  cfg <- engine_config()
  from <- cfg
  from$data$compositions <- from$data$compositions[from$data$compositions$fleet == "a", ]
  from$parameters <- from$parameters[!(from$parameters$parameter == "length_comp_theta" &
                                         from$parameters$target %in% "b"), ]
  fit <- names_attach(from)
  kept <- function(cfg) {
    said <- s301_conditions(init_from(cfg, fit))
    said$text[said$class == "opal_init_from_no_values"]
  }
  expect_match(kept(cfg), "b:length_comp_theta", fixed = TRUE)
  expect_length(kept(s301_quiet(weights(cfg, "length_composition", target = "b", use = FALSE))),
                0L)
})

test_that("a configuration without length bins yet takes the values of the fit", {
  cfg <- engine_config()
  k <- cfg$parameters$parameter == "selectivity" & cfg$parameters$index == 1
  other <- cfg
  other$parameters$init[k] <- cfg$parameters$init[k] + 5
  for (engine in c("event_walk", "0.2.0")) {
    fit <- names_attach(other, engine)
    to <- s301_quiet(init_from(s301_no_grid(cfg), fit))
    expect_equal(to$parameters$init[k], other$parameters$init[k], info = engine)
  }
})

test_that("a selectivity value beyond its natural range, and a deviation of 0, are treated so", {
  cfg <- engine_swordfish()
  fit <- names_attach(cfg)
  rows <- .opal_names_context_v7(fit)$elements$par_sel
  k <- which(rows$kind == "prob")[1]
  expect_false(is.na(k))
  # The logit of a proportion too near to 1 or to 0 for a number between them.
  for (value in c(800, -800)) {
    fit$fit$parameters$par_sel[k] <- value
    said <- s301_conditions(to <- init_from(cfg, fit))
    expect_match(said$text[said$class == "opal_config_selectivity_clamped"], rows$label[k],
                 fixed = TRUE)
    p <- to$parameters
    init <- p$init[p$quantity == rows$quantity[k] & p$version %in% rows$version[k] &
                     p$index %in% rows$index[k]]
    expect_length(init, 1L)
    expect_true(init > 0 && init < 1)
    expect_lt(abs(init - (value > 0)), 1e-6)
  }
  # The fit has deviations of 0 for years that `cfg` does not have: nothing is lost.
  short <- s301_config(catch = c(40, 60, 80), value = c(1.3, 1.1, 0.9), sd = c(0.1, 0.2, 0.2))
  long <- names_attach(s301_config())
  expect_false("opal_init_from_no_rows" %in% s301_conditions(init_from(short, long))$class)
})
