# Data lists of 0.2.0 that hold their compositions only as prep_lf_data() and prep_wf_data()
# prepared them: the import works the observed proportions out, or stops (#301).

prepared_import <- function(source) {
  opal_from_legacy(source$data, source$calendar, source$parameters, source$map)
}
prepared_quiet <- function(x) suppressMessages(suppressWarnings(x))
# `source` without the observed proportions, and with `also` without what follows from the rest.
prepared_only <- function(source, also = TRUE, drop = character()) {
  for (prefix in c("lf_", "wf_")) {
    source$data[paste0(prefix, c("obs_in", drop, if (also) c(
      "obs_data", "row_fi", "n", "n_int", "year", "fishery", "season", "native_i")))] <- NULL
  }
  source
}
prepared_engine <- function(cfg) {
  prepared_quiet(opal_setup(cfg, engine = "event_walk"))$engine_inputs
}
# Opakapaka with fish outside the size range of fleet 1, and a fleet with bins of its own.
prepared_small <- function(switch = "multinomial", tails = "accumulate", cap = NULL) {
  source <- setup_legacy_sources()$opakapaka
  d <- source$data
  rows <- d$lf_obs_in
  lower <- d$len_bin_start + (seq_len(d$n_len) - 1) * d$len_bin_width
  long <- data.frame(
    fishery = rep(d$lf_fishery, each = d$n_len), ts = rep(d$lf_year, each = d$n_len),
    bin_lower = lower, bin_upper = lower + d$len_bin_width,
    count = as.vector(t(rows * d$lf_n)))
  long$year <- long$ts
  long$month <- 1
  # Bins of twice the width for the second fleet with samples.
  second <- long$fishery == max(long$fishery)
  wide <- long[second, ]
  wide$bin <- (rep(seq_len(d$n_len), sum(second) / d$n_len) + 1L) %/% 2L
  wide <- wide[wide$bin <= d$n_len %/% 2L, ]
  key <- paste(wide$ts, wide$bin)
  first <- !duplicated(key)
  merged <- wide[first, ]
  merged$count <- as.vector(tapply(wide$count, factor(key, key[first]), sum))
  merged$bin_upper <- merged$bin_lower + 2 * d$len_bin_width
  merged$bin <- NULL
  low <- rep(1L, d$n_fishery)
  low[1L] <- 5L
  source$data <- prepared_quiet(prep_lf_data(
    d, rbind(long[!second, ], merged), lf_switch = switch, lf_minbin = low, lf_var_adjust = rep(2, d$n_fishery),
    lf_cap = cap, lf_tails = tails))
  source
}

test_that("no bundled model is in this state, and each comes back whole without the proportions", {
  for (model in names(setup_legacy_sources())) {
    source <- setup_legacy_sources()[[model]]
    for (prefix in c("lf", "wf")) {
      if (isTRUE(source$data[[paste0(prefix, "_switch")]] > 0)) {
        expect_gt(length(source$data[[paste0(prefix, "_obs_in")]]), 0L)
      }
    }
  }
  expect_no_match(s301_conditions(prepared_import(setup_legacy_sources()$opakapaka))$class,
                  "legacy_compositions")
  for (model in c("opakapaka", "opal_baseline")) {
    source <- setup_legacy_sources()[[model]]
    full <- setup_legacy_config(model)
    for (also in if (model == "opakapaka") c(FALSE, TRUE) else TRUE) {
      said <- s301_conditions(cfg <- prepared_import(prepared_only(source, also)))
      types <- unique(full$data$compositions$type)
      expect_identical(sum(said$class == "opal_legacy_compositions_restored"), length(types))
      a <- cfg$data$compositions
      b <- full$data$compositions
      expect_identical(nrow(a), nrow(b))
      o <- function(d) d[do.call(order, d[c("type", "fleet", "year", "month", "bin_lower")]), ]
      a <- o(a)
      b <- o(b)
      expect_equal(a, b, tolerance = 1e-9, ignore_attr = TRUE)
      # Empty bins stay empty, and no others are.
      expect_true(all(a$count[b$count == 0] == 0))
      expect_true(all(b$count[a$count == 0] < 1e-15))
      expect_identical(cfg$likelihood, full$likelihood)
      ours <- prepared_engine(cfg)
      theirs <- prepared_engine(full)
      expect_equal(ours$comp_obs, theirs$comp_obs, tolerance = 1e-9)
      expect_equal(ours$composition_records, theirs$composition_records, tolerance = 1e-9)
    }
  }
})

test_that("a size range, own bins, a cap and each distribution come back; both engines agree", {
  for (switch in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    source <- prepared_small(switch, cap = 30)
    full <- prepared_quiet(prepared_import(source))
    only <- prepared_only(source)
    said <- s301_conditions(cfg <- prepared_import(only))
    text <- said$text[said$class == "opal_legacy_compositions_restored"]
    expect_match(text, "Fish outside the size range of 'fleet_1' stay in its end bins", fixed = TRUE)
    expect_match(text, "`lf_obs_flat`", fixed = TRUE)
    expect_gt(length(unique(cfg$data$compositions$bin_upper - cfg$data$compositions$bin_lower)), 1L)
    ours <- prepared_engine(cfg)
    theirs <- prepared_engine(full)
    expect_equal(ours$comp_obs, theirs$comp_obs, tolerance = 1e-9, info = switch)
    expect_equal(ours$composition_records$n, theirs$composition_records$n, tolerance = 1e-9)
    # The engine of 0.2.0 gets what was given, and both engines have its objective.
    value <- function(engine, config = cfg) {
      x <- s301_object(config, engine = engine)
      r <- s301_quiet(opal_rtmb(x, fresh = TRUE))
      as.numeric(r$fn(r$par))
    }
    given <- s301_quiet(opal_rtmb(opal_obj(only$data, only$parameters, only$map), fresh = TRUE))
    expect_equal(value("0.2.0"), as.numeric(given$fn(given$par)), tolerance = 1e-12)
    expect_equal(value("event_walk"), value("event_walk", full), tolerance = 1e-10, info = switch)
    expect_equal(value("event_walk"), value("0.2.0"), tolerance = 1e-8, info = switch)
    # From the proportions of the Dirichlet, which have the constant twice.
    prop <- prepared_quiet(prepared_import(prepared_only(source, drop = "obs_flat")))
    expect_equal(prepared_engine(prop)$comp_obs, theirs$comp_obs, tolerance = 1e-9)
  }
})

test_that("sizes on half a fish are rounded as in the list, from the full one and the restored one", {
  source <- setup_legacy_sources()$opakapaka
  d <- source$data
  lower <- d$len_bin_start + (seq_len(d$n_len) - 1) * d$len_bin_width
  set.seed(3)
  # Odd numbers of fish, halved by the adjustment.
  counts <- t(vapply(seq_along(d$lf_year), function(i) {
    as.numeric(stats::rmultinom(1L, 2L * sample(20:400, 1L) + 1L, d$lf_obs_in[i, ] + 0.01))
  }, numeric(d$n_len)))
  long <- data.frame(
    fishery = rep(d$lf_fishery, each = d$n_len), ts = rep(d$lf_year, each = d$n_len),
    year = rep(d$lf_year, each = d$n_len), month = 1, bin_lower = lower,
    bin_upper = lower + d$len_bin_width, count = as.vector(t(counts)))
  source$data <- prepared_quiet(prep_lf_data(
    d, long, lf_switch = "dirichlet_multinomial", lf_var_adjust = rep(2, d$n_fishery),
    lf_addtocomp = 1e-3))
  expect_true(all(source$data$lf_n %% 1 == 0.5))
  given <- s301_quiet(opal_rtmb(opal_obj(source$data, source$parameters, source$map), fresh = TRUE))
  for (list in list(full = source, restored = prepared_only(source))) {
    cfg <- prepared_quiet(prepared_import(list))
    e <- prepared_engine(cfg)
    by <- order(e$composition_records$fleet, e$composition_records$year)
    n <- unlist(source$data$lf_n_int_fi)
    expect_identical(e$composition_records$n[by], as.numeric(n))
    expect_equal(sort(e$comp_obs), sort(as.numeric(source$data$lf_obs_ints)))
    r <- s301_quiet(opal_rtmb(s301_object(cfg), fresh = TRUE))
    expect_equal(as.numeric(r$fn(r$par)), as.numeric(given$fn(given$par)), tolerance = 1e-9)
  }
})

test_that("where the proportions cannot be had back the import stops and says what is missing", {
  source <- setup_legacy_sources()$opakapaka
  refused <- function(source, text) {
    error <- expect_error(prepared_quiet(prepared_import(source)), text, fixed = TRUE,
                          class = "opal_legacy_compositions_lost")
    expect_match(conditionMessage(error), "Prepare the compositions again with prep_lf_data()", fixed = TRUE)
  }
  refused(prepared_only(source, drop = c("obs_flat", "obs_prop")), "whole numbers of fish (`lf_obs_ints`)")
  refused(prepared_only(source, drop = c("n_fi")), "`lf_n`")
  refused(prepared_only(source, drop = "minbin"), "`lf_minbin` missing too")
  other <- prepared_only(source)
  other$data$lf_addtocomp <- 0.01
  refused(other, "was not made with the constant `lf_addtocomp`")
  other <- prepared_only(source)
  other$data$lf_obs_flat <- other$data$lf_obs_flat[-1]
  refused(other, "do not fit together")
  other <- prepared_only(source)
  other$data$lf_n_fi[[1L]][1L] <- other$data$lf_n_fi[[1L]][1L] + 1
  refused(other, "the sums of `lf_obs_flat` are not the sample sizes")
  # Compositions that the model does not use are not needed, and it is said.
  unused <- prepared_only(source, drop = "minbin")
  unused$data$lf_switch <- 0L
  said <- s301_conditions(cfg <- prepared_import(unused))
  expect_match(said$text[said$class == "opal_legacy_compositions_lost"], "are left out", fixed = TRUE)
  expect_identical(nrow(cfg$data$compositions), 0L)
  # None at all is nothing to say.
  none <- source
  none$data[grep("^lf_", names(none$data))] <- NULL
  expect_no_match(s301_conditions(prepared_import(none))$class, "legacy_compositions")
})
