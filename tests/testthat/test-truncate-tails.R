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
