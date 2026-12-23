# Specification tests: opal warns when `tails = "truncate"` meets fish outside
# the size range (#380). Written from the specification, without the code.
#
# Samples are counts by bin index on 30 data bins. The kept range is the bins
# 6 to 16 (lengths 15 to 25, weights 6 to 16); 5 and 17 are the first outside.
# A fleet's share is the fish outside over all fish of its used samples.
# "[reading]" marks an expectation that rests on a reading of an unclear point.

# Samples -------------------------------------------------------------------------

spec_at <- function(index, count, n = 30L) {
  x <- numeric(n)
  x[index] <- count
  x
}
# 5 %: outside 5 + 0, all 20 + 80 = 100 (per sample: (25 % + 0 %) / 2 = 12.5 %).
spec_five <- function() list(spec_at(c(3, 11), c(5, 15)), spec_at(11, 80))
# 70 %: outside 30 + 5 = 35, all 40 + 10 = 50 (per sample: (75 + 50) / 2 = 62.5 %).
spec_seventy <- function() list(spec_at(c(11, 21), c(10, 30)), spec_at(c(11, 21), c(5, 5)))
# 8 %, both sides: below 4, above 12, outside 16, all 40 + 160 = 200
# (per sample: (10 % + 7.5 %) / 2 = 8.75 %; below only 2 %, above only 6 %).
spec_eight <- function() list(spec_at(c(5, 6), c(4, 36)), spec_at(c(16, 17), c(148, 12)))
# Nothing outside: all fish in the first and the last kept bin.
spec_inside <- function() list(spec_at(c(6, 16), c(40, 40)), spec_at(c(6, 16), c(3, 7)))

# Collecting and reading the warning ----------------------------------------------

spec_trunc <- function(expr) {
  found <- list()
  withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      if (inherits(w, "opal_setup_truncate_tails")) found[[length(found) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  found
}
spec_text <- function(found) paste(vapply(found, conditionMessage, character(1)), collapse = "\n")
spec_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# A fleet (name) or fishery (number) followed by its share.
spec_share <- function(who, share) {
  paste0("(?<![0-9.%])", who, "(?![0-9.%])[^%0-9]{0,15}(?<![0-9.])", share, "(\\.0+)?\\s*%")
}
expect_share <- function(text, who, share) {
  expect_match(text, spec_share(who, share), perl = TRUE)
}
expect_not_fishery <- function(text, number) {
  expect_no_match(text, paste0("(?i)(fleets?|fisher(y|ies))\\s*", number, "(?![0-9])"),
                  perl = TRUE)
  expect_no_match(text, paste0("(?<![0-9.%])", number, "(?![0-9.%])\\s*[:(]\\s*[0-9<]"),
                  perl = TRUE)
}

# Direct calls ----------------------------------------------------------------------

spec_data <- function() {
  list(len_bin_start = 10, len_bin_width = 1, n_len = 30L, n_fishery = 5L,
       lw_a = 1e-3, lw_b = 3, wt_bin_start = 1, wt_bin_width = 1, n_wt = 30L)
}
# `samples`: a list of samples per fishery, named by the fishery number.
# prefix "lf" or "wf"; the range is the bins 6 to 16 unless `range` is NULL.
spec_prep <- function(prefix, samples, tails = "truncate", range = c(6L, 16L), ...) {
  data <- spec_data()
  lower <- if (prefix == "lf") 9 + 1:30 else 1:30
  wide <- do.call(rbind, lapply(names(samples), function(f) {
    do.call(rbind, lapply(seq_along(samples[[f]]), function(i) {
      row <- data.frame(fishery = as.integer(f), year = i, month = 1, ts = i)
      row[as.character(lower)] <- as.list(samples[[f]][[i]])
      row
    }))
  }))
  args <- list(data, wide, ...)
  args[[paste0(prefix, "_tails")]] <- tails
  if (!is.null(range)) {
    args[[paste0(prefix, "_minbin")]] <- rep(range[1], 5L)
    args[[paste0(prefix, "_maxbin")]] <- rep(range[2], 5L)
  }
  do.call(if (prefix == "lf") prep_lf_data else prep_wf_data, args)
}

# Configurations ----------------------------------------------------------------------

spec_bio <- function() {
  biology(natural_mortality = 0.2, growth = c(L1 = 12, L2 = 28, k = 0.3, A1 = 1, A2 = 5),
          growth_cv = 0.1, maturity = c(length_50 = 18, length_95 = 22),
          length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
}
# `samples`: a named list (fleet) of lists of samples, one per year from 2001 or
# in `years[[fleet]]`. Data bins of width `by` from 10, model bins of width 1.
spec_cfg <- function(samples, years = NULL, by = 1) {
  fleets <- names(samples)
  comps <- do.call(rbind, lapply(fleets, function(f) {
    yr <- years[[f]] %||% (2000L + seq_along(samples[[f]]))
    do.call(rbind, lapply(seq_along(samples[[f]]), function(i) {
      x <- samples[[f]][[i]]
      data.frame(fleet = f, type = "length", year = yr[i],
                 bin_lower = 10 + (seq_along(x) - 1) * by,
                 bin_upper = 10 + seq_along(x) * by, count = x)
    }))
  }))
  catch <- data.frame(fleet = rep(fleets, each = 5), year = rep(2001:2005, length(fleets)),
                      value = 100, units = "t")
  spec_quiet({
    cfg <- opal_config(opal_data(catch = catch, compositions = comps), dt = 1,
                       catch_method = "harvest_rate", first_year = 2001, last_year = 2005,
                       length_bins = c(start = 10, width = 1, count = 30), biology = spec_bio())
    weights(cfg, "length_composition", distribution = "multinomial")
  })
}
spec_truncate <- function(cfg, ...) {
  spec_quiet(weights(cfg, "length_composition", tails = "truncate", min_size = 15,
                     max_size = 25, ...))
}

# Takes the printed weights() call(s) out of the text and runs them as printed.
spec_follow <- function(cfg, found) {
  lines <- unlist(strsplit(spec_text(found), "\n"))
  calls <- regmatches(lines, regexpr("(cfg\\s*<-\\s*)?weights\\(\\s*cfg.*$", lines))
  expect_gt(length(calls), 0L)
  env <- new.env()
  env$cfg <- cfg
  for (call in calls) spec_quiet(eval(parse(text = call), env))
  env$cfg
}
expect_accumulate_way <- function(text) {
  expect_match(text, "\"accumulate\"", fixed = TRUE)
  expect_match(text, "weights(", fixed = TRUE)
}

# An opakapaka data list whose compositions are prepared by direct calls, then
# imported. `range`: the bins kept at preparation (NULL: all, accumulate).
spec_import <- function(lf, wf = NULL, range = NULL) {
  inputs <- spec_quiet(opaka_quickstart_inputs())
  data <- inputs$data
  data$removal_switch_f <- NULL
  grid <- data[c("len_bin_start", "len_bin_width", "n_len")]
  prepare <- function(prefix, samples, lower) {
    wide <- do.call(rbind, lapply(names(samples), function(f) {
      do.call(rbind, lapply(seq_along(samples[[f]]), function(i) {
        x <- samples[[f]][[i]]
        row <- data.frame(fishery = as.integer(f), year = i, month = 1, ts = i)
        row[as.character(lower)] <- as.list(c(x, rep(0, length(lower) - length(x))))
        row
      }))
    }))
    args <- list(data, wide)
    args[[paste0(prefix, "_addtocomp")]] <- 0
    args[[paste0(prefix, "_var_adjust")]] <- rep(1, data$n_fishery)
    args[[paste0(prefix, "_tails")]] <- if (is.null(range)) "accumulate" else "truncate"
    if (!is.null(range)) {
      args[[paste0(prefix, "_minbin")]] <- rep(range[1], data$n_fishery)
      args[[paste0(prefix, "_maxbin")]] <- rep(range[2], data$n_fishery)
    }
    do.call(if (prefix == "lf") prep_lf_data else prep_wf_data, args)
  }
  spec_quiet({
    data <- prepare("lf", lf, grid$len_bin_start + (seq_len(grid$n_len) - 1) * grid$len_bin_width)
    if (!is.null(wf)) {
      data$wt_bin_start <- 1
      data$wt_bin_width <- 1
      data$n_wt <- 30L
      data <- prepare("wf", wf, 1:30)
    }
    opal_from_legacy(data, list(first_year = 1949, dt = 1), inputs$parameters, inputs$map)
  })
}

# 1. Direct calls -------------------------------------------------------------------

test_that("prep_lf_data() and prep_wf_data() warn once, naming fisheries and shares", {
  samples <- list("1" = spec_inside(), "2" = spec_five(), "4" = spec_seventy(),
                  "5" = spec_eight())
  for (prefix in c("lf", "wf")) {
    found <- spec_trunc(spec_prep(prefix, samples))
    expect_length(found, 1L)
    if (length(found)) expect_s3_class(found[[1]], "opal_setup_truncate_tails")
    text <- spec_text(found)
    expect_share(text, 2, 5)
    expect_share(text, 4, 70)
    expect_share(text, 5, 8)
    expect_not_fishery(text, 1)
    expect_not_fishery(text, 3)
  }
})

test_that("fish only below or only above the range each warn", {
  # Below: 5 of 100 in bin 5. Above: 3 of 10 in bin 17.
  below <- list("2" = list(spec_at(c(5, 6), c(5, 95))))
  above <- list("2" = list(spec_at(c(16, 17), c(7, 3))))
  for (prefix in c("lf", "wf")) {
    found <- spec_trunc(spec_prep(prefix, below))
    expect_length(found, 1L)
    expect_share(spec_text(found), 2, 5)
    found <- spec_trunc(spec_prep(prefix, above))
    expect_length(found, 1L)
    expect_share(spec_text(found), 2, 30)
  }
})

test_that("a share too small to print is <0.1%, not 0%", {
  # 1 of 100000 fish: 0.001 %.
  for (prefix in c("lf", "wf")) {
    found <- spec_trunc(spec_prep(prefix, list("2" = list(spec_at(c(3, 11), c(1, 99999))))))
    expect_length(found, 1L)
    text <- spec_text(found)
    expect_match(text, "<0.1%", fixed = TRUE)
    expect_no_match(text, "(?<![0-9.<])0(\\.0+)?\\s*%", perl = TRUE)
  }
})

test_that("the share is of the counts as given: cap, var_adjust and add_to_comp do not enter", {
  # 5 %. With sizes capped at 20 it would be (5 + 0) / 40 = 12.5 %; 0.1 added
  # to each of the 30 proportions would put much more outside.
  for (prefix in c("lf", "wf")) {
    args <- list(prefix, list("2" = spec_five()))
    args[[paste0(prefix, "_cap")]] <- 20
    args[[paste0(prefix, "_var_adjust")]] <- c(1, 4, 1, 1, 1)
    args[[paste0(prefix, "_addtocomp")]] <- 0.1
    found <- spec_trunc(do.call(spec_prep, args))
    expect_length(found, 1L)
    expect_share(spec_text(found), 2, 5)
  }
})

test_that("direct calls: both ways out are printed and each silences the warning", {
  # The same samples with the fish outside removed.
  left_out <- list("2" = list(spec_at(11, 15), spec_at(11, 80)))
  for (prefix in c("lf", "wf")) {
    text <- spec_text(spec_trunc(spec_prep(prefix, list("2" = spec_five()))))
    way <- paste0(prefix, "_tails = \"accumulate\"")
    expect_match(text, way, fixed = TRUE)
    lines <- unlist(strsplit(text, "\n"))
    a <- which(grepl(way, lines, fixed = TRUE))
    b <- grep("(leave|left|remov).*(fish|data|count)|(fish|count).*(left out|remov)", lines,
              ignore.case = TRUE)
    expect_true(length(a) > 0L && length(setdiff(b, a)) > 0L)
    # The fleets and shares come before the ways out.
    at <- regexpr(spec_share(2, 5), text, perl = TRUE)
    expect_true(at > 0L && at < regexpr(way, text, fixed = TRUE))
    expect_length(spec_trunc(spec_prep(prefix, list("2" = spec_five()), tails = "accumulate")), 0L)
    expect_length(spec_trunc(spec_prep(prefix, left_out)), 0L)
  }
})

test_that("direct calls are silent for accumulate and with no fish outside", {
  outside <- list("2" = spec_five(), "4" = spec_seventy())
  inside <- list("2" = spec_inside(), "4" = spec_inside())
  for (prefix in c("lf", "wf")) {
    expect_length(spec_trunc(spec_prep(prefix, outside, tails = "accumulate")), 0L)
    expect_length(spec_trunc(spec_prep(prefix, inside)), 0L)
    # The full range: no bin is outside.
    expect_length(spec_trunc(spec_prep(prefix, outside, range = NULL)), 0L)
  }
})

test_that("direct calls are silent for fisheries not kept and without samples", {
  for (prefix in c("lf", "wf")) {
    args <- list(prefix, list("2" = spec_inside(), "4" = spec_seventy()))
    args[[paste0(prefix, "_keep_fisheries")]] <- 2L
    expect_length(spec_trunc(do.call(spec_prep, args)), 0L)
    # Samples without fish are removed, so the component has none.
    expect_length(spec_trunc(spec_prep(prefix, list("2" = list(numeric(30))))), 0L)
  }
})

test_that("samples on bins of their own are not pooled and are silent", {
  # Long input on bins twice as wide as the data grid, range bins 6 to 16.
  long <- data.frame(fishery = 2L, year = 1, month = 1, ts = 1,
                     bin_lower = seq(10, 38, 2), bin_upper = seq(12, 40, 2), count = 10)
  data <- spec_data()
  expect_length(spec_trunc(prep_lf_data(data, long, lf_minbin = rep(6L, 5),
                                        lf_maxbin = rep(16L, 5), lf_tails = "truncate")), 0L)
  data$wt_bin_width <- 1
  long$bin_lower <- seq(1, 29, 2)
  long$bin_upper <- seq(3, 31, 2)
  expect_length(spec_trunc(prep_wf_data(data, long, wf_minbin = rep(6L, 5),
                                        wf_maxbin = rep(16L, 5), wf_tails = "truncate")), 0L)
})

test_that("the warning changes nothing in the prepared data", {
  for (prefix in c("lf", "wf")) {
    samples <- list("2" = list(spec_at(c(3, 11, 21), c(5, 15, 2))))
    muffled <- spec_quiet(spec_prep(prefix, samples))
    # Only R's ordinary warnings are muffled here, so opal's one is raised.
    expect_warning(
      loud <- suppressWarnings(spec_prep(prefix, samples), classes = "simpleWarning"),
      class = "opal_setup_truncate_tails")
    expect_identical(loud, muffled)
    # Still pooled into the end bins: 5 in the first kept bin, 15 in the sixth,
    # 2 in the last (add_to_comp 1e-8 aside).
    expect_equal(muffled[[paste0(prefix, "_obs_flat")]],
                 c(5, 0, 0, 0, 0, 15, 0, 0, 0, 0, 2), tolerance = 1e-5)
  }
})

# 2. opal_setup() ----------------------------------------------------------------------

test_that("opal_setup() warns once, naming the fitted fleets and their shares", {
  # alpha_net also has 1000 fish outside in 1995, before the model years.
  cfg <- spec_cfg(
    list(alpha_net = c(spec_five(), list(spec_at(3, 1000))), beta_line = spec_seventy(),
         gamma_pole = spec_inside(), delta_trap = spec_eight()),
    years = list(alpha_net = c(2001L, 2002L, 1995L)))
  cfg <- spec_truncate(cfg)
  setup <- NULL
  found <- spec_trunc(setup <- opal_setup(cfg))
  expect_length(found, 1L)
  if (length(found)) expect_s3_class(found[[1]], "opal_setup_truncate_tails")
  text <- spec_text(found)
  expect_share(text, "alpha_net", 5)
  expect_share(text, "beta_line", 70)
  expect_share(text, "delta_trap", 8)
  expect_no_match(text, "gamma_pole", fixed = TRUE)
  expect_equal(sum(setup$messages$id %in% "setup_truncate_tails"), 1L)
})

test_that("opal_setup(): each fleet is read against its own range", {
  # The same fish: 5 of 100 below 15. alpha_net keeps from 15, beta_line from 10.
  cfg <- spec_truncate(spec_cfg(list(alpha_net = spec_five(), beta_line = spec_five())))
  cfg <- spec_quiet(weights(cfg, "length_composition", "beta_line", min_size = 10))
  found <- spec_trunc(opal_setup(cfg))
  expect_length(found, 1L)
  text <- spec_text(found)
  expect_share(text, "alpha_net", 5)
  expect_no_match(text, "beta_line", fixed = TRUE)
})

test_that("opal_setup(): the printed weights() call runs and silences the warning", {
  cfg <- spec_truncate(spec_cfg(list(alpha_net = spec_five(), beta_line = spec_seventy())))
  found <- spec_trunc(opal_setup(cfg))
  expect_accumulate_way(spec_text(found))
  fixed <- spec_follow(cfg, found)
  lik <- fixed$likelihood
  expect_true(all(lik$tails[lik$component == "length_composition"] == "accumulate"))
  expect_length(spec_trunc(opal_setup(fixed)), 0L)
})

test_that("opal_setup(): removing the fish outside silences the warning", {
  cfg <- spec_truncate(spec_cfg(list(alpha_net = spec_five(), beta_line = spec_seventy())))
  d <- cfg$data$compositions
  d$count[d$bin_lower < 15 | d$bin_lower > 25] <- 0
  cfg$data$compositions <- d
  expect_length(spec_trunc(opal_setup(cfg)), 0L)
})

test_that("opal_setup() is silent for accumulate and with no fish outside", {
  outside <- spec_cfg(list(alpha_net = spec_five(), beta_line = spec_seventy()))
  outside <- spec_quiet(weights(outside, "length_composition", min_size = 15, max_size = 25))
  expect_length(spec_trunc(opal_setup(outside)), 0L)
  inside <- spec_truncate(spec_cfg(list(alpha_net = spec_inside(), beta_line = spec_inside())))
  expect_length(spec_trunc(opal_setup(inside)), 0L)
})

test_that("opal_setup() is silent for unfitted fleets and samples outside the model years", {
  cfg <- spec_cfg(list(alpha_net = spec_inside(), beta_line = spec_seventy()))
  cfg <- spec_truncate(cfg)
  cfg <- spec_quiet(weights(cfg, "length_composition", "beta_line", use = FALSE))
  expect_length(spec_trunc(opal_setup(cfg)), 0L)
  cfg <- spec_cfg(list(alpha_net = c(spec_inside(), spec_seventy())),
                  years = list(alpha_net = c(2001L, 2002L, 1994L, 1995L)))
  expect_length(spec_trunc(opal_setup(spec_truncate(cfg))), 0L)
})

test_that("opal_setup() is silent for samples on bins of their own", {
  # 15 data bins of width 2 on model bins of width 1, fish in every bin.
  cfg <- spec_cfg(list(alpha_net = list(rep(10, 15), rep(3, 15))), by = 2)
  expect_length(spec_trunc(opal_setup(spec_truncate(cfg))), 0L)
})

# 3. Imports, length and weight ---------------------------------------------------------

# The prepared list keeps the proportions by bin from before the pooling, so the
# fish outside are still known. fleet_1: 5 of 20 below bin 6, in both types.
test_that("an unchanged import of a prepared, truncated list warns once per type", {
  lf <- list("1" = list(spec_at(c(3, 8), c(5, 15), 17)), "3" = list(spec_at(8, 20, 17)))
  wf <- list("1" = list(spec_at(c(3, 11), c(5, 15))), "3" = list(spec_at(11, 20)))
  cfg <- spec_import(lf, wf, range = c(6L, 12L))
  found <- spec_trunc(opal_setup(cfg))
  expect_length(found, 2L)
  for (w in found) {
    expect_match(conditionMessage(w), "fleet_1 (25%)", fixed = TRUE)
    expect_no_match(conditionMessage(w), "fleet_3", fixed = TRUE)
  }
})

# [reading] An import prepared on the full range holds every fish where it was,
# so truncating it afterwards is a case of fish outside the range. It is also
# the way to weight compositions from opal_setup().
test_that("[reading] edited imports: one warning each for length and weight, both calls work", {
  # Length, fleet_1: 5 of 100 below bin 6. Weight, fleet_3: 30 of 50 above bin 12.
  lf <- list("1" = list(spec_at(c(3, 8), c(5, 15), 17), spec_at(8, 80, 17)),
             "3" = list(spec_at(c(6, 12), c(10, 10), 17)))
  wf <- list("1" = list(spec_at(c(6, 12), c(10, 10))),
             "3" = list(spec_at(c(8, 20), c(20, 30))))
  cfg <- spec_import(lf, wf)
  lower <- spec_quiet(opaka_quickstart_inputs())$data
  size <- function(bin) lower$len_bin_start + (bin - 1) * lower$len_bin_width
  cfg <- spec_quiet(weights(cfg, "length_composition", tails = "truncate",
                            min_size = size(6), max_size = size(12)))
  cfg <- spec_quiet(weights(cfg, "weight_composition", tails = "truncate",
                            min_size = 6, max_size = 12))
  found <- spec_trunc(opal_setup(cfg))
  expect_length(found, 2L)
  texts <- vapply(found, conditionMessage, character(1))
  length_text <- texts[grepl("fleet_1", texts, fixed = TRUE)]
  weight_text <- texts[grepl("fleet_3", texts, fixed = TRUE)]
  expect_length(length_text, 1L)
  expect_length(weight_text, 1L)
  expect_share(paste(length_text, collapse = ""), "fleet_1", 5)
  expect_share(paste(weight_text, collapse = ""), "fleet_3", 60)
  expect_no_match(paste(length_text, collapse = ""), "fleet_3", fixed = TRUE)
  expect_no_match(paste(weight_text, collapse = ""), "fleet_1", fixed = TRUE)
  fixed <- spec_follow(cfg, found)
  expect_length(spec_trunc(opal_setup(fixed)), 0L)
})
