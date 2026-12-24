# The warning for `tails = "truncate"` with fish outside the size range (#380).

# The warnings of class opal_setup_truncate_tails that `expr` raises.
truncate_warnings <- function(expr) {
  out <- character()
  withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      if (inherits(w, "opal_setup_truncate_tails")) out <<- c(out, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  out
}

# One sample a row, on the grid 10, 20, 30, 40 (width 10).
truncate_wide <- function(counts, fishery = seq_along(counts), ts = 1) {
  x <- do.call(rbind, counts)
  colnames(x) <- c(10, 20, 30, 40)
  cbind(data.frame(fishery = fishery, year = ts, month = 1, ts = ts), x)
}

# A direct call for lengths or weights with the arguments' prefix added.
truncate_prep <- function(prefix, wide, ..., n_fishery = 3L, tails = "truncate", data = list()) {
  data <- c(data, list(len_bin_start = 10, len_bin_width = 10, n_len = 4L,
                       n_fishery = n_fishery, wt_bin_start = 10, wt_bin_width = 10, n_wt = 4L,
                       lw_a = 1, lw_b = 1))
  args <- list(tails = tails, ...)
  names(args) <- paste0(prefix, "_", names(args))
  do.call(paste0("prep_", prefix, "_data"), c(list(data, wide), args))
}

# Fleets f1, f2, ..., one length sample a year on the model's grid.
truncate_cfg <- function(counts, ..., years = 2001, last_year = NULL) {
  fleet <- paste0("f", seq_along(counts))
  comp <- do.call(rbind, lapply(seq_along(counts), function(f) {
    data.frame(fleet = fleet[f], type = "length", year = rep(years, each = 4),
               bin_lower = seq(10, 40, 10), bin_upper = seq(20, 50, 10), count = counts[[f]])
  }))
  catch <- data.frame(fleet = rep(fleet, each = 3), year = rep(2001:2003, length(fleet)),
                      value = 100, units = "t")
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 40, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 20, length_95 = 30),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  cfg <- suppressWarnings(suppressMessages(opal_config(
    opal_data(catch = catch, compositions = comp), dt = 1, catch_method = "harvest_rate",
    length_bins = c(start = 10, width = 10, count = 4), biology = bio, last_year = last_year)))
  suppressMessages(weights(cfg, "length_composition", tails = "truncate", ...))
}

test_that("a direct call warns once, by fishery number, for lengths and weights", {
  wide <- truncate_wide(list(c(5, 45, 40, 10), c(0, 50, 50, 0), c(1, 4000, 4000, 0)))
  for (prefix in c("lf", "wf")) {
    said <- truncate_warnings(truncate_prep(prefix, wide, minbin = rep(2, 3), maxbin = rep(3, 3)))
    expect_identical(said, paste0(
      if (prefix == "lf") "Length" else "Weight", " compositions with ", prefix,
      "_tails = \"truncate\": the data hold fish outside the size range set by ", prefix,
      "_minbin and ", prefix, "_maxbin. They are added to the nearest end bin in the data but ",
      "left out of the prediction, which can bias the fit, biomass included.\n",
      "Share of fish outside the range: fishery 1 (15%), fishery 3 (<0.1%). Ways out:\n",
      "* add these fish to the end bins of the prediction too (the default): ", prefix,
      "_tails = \"accumulate\"\n",
      "* or leave these fish out of the data: set their counts to 0, so that the sample size is ",
      "that of the fish inside the range"), info = prefix)
    # Both ways out.
    expect_length(truncate_warnings(truncate_prep(
      prefix, wide, minbin = rep(2, 3), maxbin = rep(3, 3), tails = "accumulate")), 0L)
    inside <- wide
    inside[c("10", "40")] <- 0
    expect_length(truncate_warnings(d <- truncate_prep(
      prefix, inside, minbin = rep(2, 3), maxbin = rep(3, 3))), 0L)
    expect_equal(d[[paste0(prefix, "_n")]], c(85, 100, 8000))
  }
})

test_that("the share is of the counts as given, over the fishery's used samples", {
  wide <- truncate_wide(list(c(10, 45, 45, 0), c(0, 150, 150, 0)), fishery = 1, ts = 1:2)
  for (prefix in c("lf", "wf")) {
    said <- truncate_warnings(truncate_prep(
      prefix, wide, minbin = rep(2, 3), cap = 20, var_adjust = rep(4, 3), addtocomp = 0.1))
    # 10 of 400; only the lower end has fish outside.
    expect_match(said, "fishery 1 (2.5%).", fixed = TRUE)
    expect_match(said, paste0("set by ", prefix, "_minbin. They"), fixed = TRUE)
  }
})

test_that("samples on bins of their own count in the share, not as outside", {
  own <- data.frame(fishery = 1, year = 2, month = 1, ts = 2, `10` = 40, `30` = 60,
                    check.names = FALSE)
  wide <- truncate_wide(list(c(5, 45, 40, 10)))
  # Fishery order differs from input order: fishery 2 comes first.
  first <- truncate_wide(list(c(0, 50, 30, 20)), fishery = 2)
  for (prefix in c("lf", "wf")) {
    said <- truncate_warnings(truncate_prep(prefix, list(first, own, wide), minbin = rep(2, 3),
                                            upper_edge = 50))
    expect_match(said, "range: fishery 1 (2.5%). Ways", fixed = TRUE)
  }
})

test_that("a direct call is silent where nothing is fitted, outside or pooled", {
  wide <- truncate_wide(list(c(5, 45, 40, 10), c(0, 50, 50, 0)))
  for (prefix in c("lf", "wf")) {
    silent <- function(wide, ...) {
      expect_length(truncate_warnings(truncate_prep(prefix, wide, ...)), 0L)
    }
    expect_length(truncate_warnings(truncate_prep(prefix, wide, minbin = rep(2, 3))), 1L)
    silent(wide)
    silent(wide, minbin = c(1, 2, 2), maxbin = c(4, 3, 3))
    silent(wide, minbin = rep(2, 3), keep_fisheries = 2)
    silent(wide, minbin = rep(2, 3), switch = 0)
    silent(wide[0, ], minbin = rep(2, 3))
    # Bins of its own: nothing is pooled.
    own <- data.frame(fishery = 1, year = 1, month = 1, ts = 1, bin_lower = c(10, 30),
                      bin_upper = c(30, 50), count = c(40, 60))
    silent(own, minbin = rep(2, 3))
  }
  # A fishery removed from the likelihood.
  expect_length(truncate_warnings(truncate_prep(
    "wf", wide, minbin = rep(2, 3), data = list(removal_switch_f = c(1, 0, 0)))), 0L)
})

test_that("opal_setup() warns once, by fleet name, and both ways out silence it", {
  cfg <- truncate_cfg(list(c(5, 45, 45, 5), c(0, 50, 50, 0), c(0, 40, 45, 15)), min_size = 20,
                      max_size = 30)
  said <- truncate_warnings(object <- opal_setup(cfg))
  expect_length(said, 1L)
  expect_identical(said, paste0(
    "Length compositions with tails = \"truncate\": the data hold fish outside the size range ",
    "set by min_size and max_size. They are added to the nearest end bin in the data but left ",
    "out of the prediction, which can bias the fit, biomass included.\n",
    "Share of fish outside the range: f1 (10%), f3 (15%). Ways out:\n",
    "* add these fish to the end bins of the prediction too (the default):\n",
    "    cfg <- weights(cfg, \"length_composition\", tails = \"accumulate\")  # for all fleets\n",
    "* or leave these fish out of the data: set their counts to 0 in cfg$data$compositions, ",
    "so that the sample size is that of the fish inside the range, then run\n",
    "    cfg$data <- opal_data(cfg$data)  # drops samples with no fish left"))
  expect_warning(suppressMessages(opal_setup(cfg)), class = "opal_setup_truncate_tails")
  expect_identical(object$messages$kind[object$messages$id %in% "setup_truncate_tails"], "warning")
  expect_null(getOption("opal.setup_fleets"))
  # The printed call, run as printed.
  env <- list2env(list(cfg = cfg), parent = globalenv())
  eval(parse(text = grep("cfg <- ", strsplit(said, "\n")[[1]], value = TRUE)), env)
  expect_identical(unique(env$cfg$likelihood$tails[!is.na(env$cfg$likelihood$tails)]), "accumulate")
  expect_length(truncate_warnings(opal_setup(env$cfg)), 0L)
  # The option is restored when the setup is left at the warning.
  expect_s3_class(tryCatch(suppressMessages(opal_setup(cfg)), warning = identity),
                  "opal_setup_truncate_tails")
  expect_null(getOption("opal.setup_fleets"))
  expect_null(getOption("opal.dm_report_fisheries"))
  # The fish left out.
  inside <- cfg
  inside$data$compositions$count[inside$data$compositions$bin_lower %in% c(10, 40)] <- 0
  expect_length(truncate_warnings(object <- opal_setup(inside)), 0L)
  expect_equal(object$inputs$data$lf_n, c(90, 100, 85))
})

test_that("opal_setup() leaves out fleets and samples that are not fitted", {
  outside <- c(5, 45, 45, 5)
  cfg <- truncate_cfg(list(outside, outside), min_size = 20)
  off <- weights(cfg, "length_composition", "f1", use = FALSE)
  said <- truncate_warnings(opal_setup(off))
  expect_match(said, "range: f2 (5%). Ways", fixed = TRUE)
  expect_no_match(said, "for all fleets", fixed = TRUE)
  expect_length(truncate_warnings(opal_setup(
    weights(cfg, "length_composition", use = FALSE))), 0L)
  # A sample outside the model years does not count.
  two <- list(c(outside, 5, 50, 45, 0))
  both <- truncate_cfg(two, min_size = 20, years = c(2001, 2002))
  expect_match(truncate_warnings(opal_setup(both)), "f1 (5%)", fixed = TRUE)
  two <- list(c(0, 50, 50, 0, outside))
  late <- truncate_cfg(two, min_size = 20, years = c(2001, 2010), last_year = 2003)
  expect_length(truncate_warnings(object <- opal_setup(late)), 0L)
  expect_identical(object$inputs$data$n_lf, 1L)
})

test_that("an import is checked, unchanged and with its compositions prepared again", {
  src <- setup_legacy_sources()$opal_baseline   # length and weight compositions
  data <- src$data
  # Five samples of each fishery (the model has over 500 of lengths and 1100 of
  # weights): the checks compare what the warnings say before and after the
  # import, and setting up the whole tables takes most of a minute. The three
  # with the largest share below the range (the first four bins) and the two
  # with the smallest, so every fleet the whole tables name is still named.
  # Sums over many samples are compared on the whole tables below.
  prepare <- function(prefix, all_samples = FALSE) {
    counts <- as.data.frame(data[[paste0(prefix, "_obs_in")]] * data[[paste0(prefix, "_n")]])
    names(counts) <- data[[if (prefix == "lf") "len_lower" else "wt_lower"]]
    wide <- cbind(data.frame(fishery = data[[paste0(prefix, "_fishery")]], year = 1, month = 1,
                             ts = data[[paste0(prefix, "_year")]]), counts)
    below <- rowSums(counts[, 1:4]) / rowSums(counts)
    if (!all_samples) {
      wide <- wide[sort(unlist(lapply(split(order(-below), wide$fishery[order(-below)]), function(i) {
        unique(c(utils::head(i, 3L), utils::tail(i, 2L)))
      }), use.names = FALSE)), ]
    }
    args <- list(data, wide, "truncate", rep(5, data$n_fishery))
    names(args) <- c("data", paste0(prefix, c("_wide", "_tails", "_minbin")))
    do.call(paste0("prep_", prefix, "_data"), args)
  }
  shares <- function(x) regmatches(x, gregexpr("\\([<0-9.]+%\\)", x))
  # The whole tables, preparation and stored fields, without importing them
  # (before `data` is replaced below).
  for (prefix in c("lf", "wf")) {
    said <- truncate_warnings(whole <- prepare(prefix, all_samples = TRUE))
    stored <- truncate_warnings(opal:::.opal_truncate_warning_stored(
      whole, prefix, paste("fishery", seq_len(whole$n_fishery))))
    expect_length(stored, 1L)
    expect_identical(shares(stored), shares(said))
  }
  direct <- truncate_warnings({
    data <- prepare("lf")
    data <- prepare("wf")
  })
  expect_length(direct, 2L)
  cfg <- suppressMessages(suppressWarnings(
    opal_from_legacy(data, src$calendar, src$parameters, src$map)))
  expect_gt(length(unlist(shares(direct))), 2L)
  # The same fisheries as with all samples; fishery 8 is left out below.
  expect_identical(regmatches(direct, gregexpr("fishery [0-9]+", direct)),
                   list(paste("fishery", c(8, 9, 10, 14)),
                        paste("fishery", c(1, 2, 3, 4, 6, 7, 15))))
  expect_identical(data$lf_fishery_f[1], 8L)
  # Unchanged: the stored fields are used and nothing is prepared.
  prep_lf <- prep_lf_data
  prep_wf <- prep_wf_data
  local_mocked_bindings(prep_lf_data = function(...) stop("prepared again"),
                        prep_wf_data = function(...) stop("prepared again"), .package = "opal")
  stored <- truncate_warnings(opal_setup(cfg))
  expect_length(stored, 2L)
  expect_identical(shares(stored), shares(direct))
  # A fleet that is not fitted at the import (and is named while it is).
  expect_match(stored[1], paste0(cfg$data$fleets$fleet[data$lf_fishery_f[1]], " "), fixed = TRUE)
  off <- data
  off$removal_switch_f[off$lf_fishery_f[1]] <- 1L
  off <- suppressMessages(suppressWarnings(
    opal_from_legacy(off, src$calendar, src$parameters, src$map)))
  expect_no_match(truncate_warnings(opal_setup(off))[1],
                  paste0(off$data$fleets$fleet[data$lf_fishery_f[1]], " "), fixed = TRUE)
  local_mocked_bindings(prep_lf_data = prep_lf, prep_wf_data = prep_wf, .package = "opal")
  # Edited: the tables hold the counts by bin, with the import's range.
  edited <- cfg
  edited$likelihood$add_to_comp[edited$likelihood$component %in%
                                  c("length_composition", "weight_composition")] <- 1e-9
  said <- truncate_warnings(opal_setup(edited))
  expect_identical(said, stored)
  expect_match(said[1], "cfg <- weights(cfg, \"length_composition\", tails = \"accumulate\")", fixed = TRUE)
  expect_match(said[2], "cfg <- weights(cfg, \"weight_composition\", tails = \"accumulate\")", fixed = TRUE)
  for (call in grep("cfg <- ", unlist(strsplit(said, "\n")), value = TRUE)) {
    env <- list2env(list(cfg = edited), parent = globalenv())
    eval(parse(text = call), env)
    edited <- env$cfg
  }
  expect_length(truncate_warnings(opal_setup(edited)), 0L)
})

test_that("the second way out runs when a sample, or a fleet, loses all its fish", {
  outside <- c(5, 0, 0, 5)
  inside <- c(0, 50, 50, 0)
  # One sample of f1 lies wholly outside; f2 has no other sample.
  cfg <- truncate_cfg(list(c(outside, 5, 45, 45, 5), c(inside, inside)), min_size = 20,
                      max_size = 30, years = c(2001, 2002))
  gone <- truncate_cfg(list(c(inside, inside), c(outside, outside)), min_size = 20,
                       max_size = 30, years = c(2001, 2002))
  follow <- function(cfg) {
    said <- truncate_warnings(opal_setup(cfg))
    call <- grep("cfg$data <- ", strsplit(said, "\n")[[1]], fixed = TRUE, value = TRUE)
    expect_length(call, 1L)
    cfg$data$compositions$count[cfg$data$compositions$bin_lower %in% c(10, 40)] <- 0
    env <- list2env(list(cfg = cfg), parent = globalenv())
    suppressMessages(eval(parse(text = call), env))
    expect_length(truncate_warnings(object <- opal_setup(env$cfg)), 0L)
    object$inputs$data
  }
  data <- follow(cfg)
  expect_equal(data$lf_n, c(90, 100, 100))
  expect_equal(data$lf_fishery, c(1, 2, 2))
  expect_equal(follow(gone)$lf_fishery, c(1, 1))
})

test_that("an unchanged import pairs samples with their bins in any order, also without row_fi", {
  src <- setup_legacy_sources()$opakapaka
  data <- src$data
  lower <- data$len_bin_start + (seq_len(data$n_len) - 1) * data$len_bin_width
  native <- function(fishery, ts, count) {
    x <- as.data.frame(as.list(replace(numeric(data$n_len), c(1, 5), count)))
    names(x) <- lower
    cbind(data.frame(fishery = fishery, year = ts, month = 1, ts = ts), x)
  }
  half <- seq(1, data$n_len, by = 2)
  own <- as.data.frame(as.list(replace(numeric(length(half)), 1:3, c(50, 25, 25))))
  names(own) <- lower[half]
  own <- cbind(data.frame(fishery = 1, year = 1, month = 1, ts = 1), own)
  # Input order: fishery 3 on the model's bins, fishery 1 on its own, then both kinds.
  data$removal_switch_f <- NULL
  direct <- truncate_warnings(data <- prep_lf_data(
    data, list(native(3, 1, c(10, 90)), own, native(1, 2, c(4, 96))), lf_tails = "truncate",
    lf_minbin = rep(3, data$n_fishery), lf_var_adjust = seq_len(data$n_fishery) + 1,
    lf_upper_edge = data$len_bin_start + data$n_len * data$len_bin_width))
  expect_match(direct, "range: fishery 1 (2%), fishery 3 (10%).", fixed = TRUE)
  expect_false(all(data$lf_native_i))
  import <- function(data) {
    cfg <- suppressMessages(suppressWarnings(
      opal_from_legacy(data, src$calendar, src$parameters, src$map)))
    list(cfg = cfg, said = truncate_warnings(opal_setup(cfg)))
  }
  x <- import(data)
  fleet <- x$cfg$data$fleets$fleet
  expected <- sprintf("range: %s (2%%), %s (10%%).", fleet[1], fleet[3])
  expect_match(x$said, expected, fixed = TRUE)
  data$lf_row_fi <- data$lf_var_adjust <- NULL
  expect_match(import(data)$said, expected, fixed = TRUE)
})
