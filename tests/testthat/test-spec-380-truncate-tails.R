# Specification tests: opal warns when `tails = "truncate"` meets fish outside
# the size range (#380). Written from the specification, without the code.
#
# Samples are counts by bin index on 30 data bins. The kept range is the bins
# 6 to 16 (lengths 15 to 25, weights 6 to 16); 5 and 17 are the first outside.
# A fleet's share is the fish outside over all fish of its used samples.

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
