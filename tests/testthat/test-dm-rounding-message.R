# The message about Dirichlet-multinomial rounding of small samples (#369), for
# calls of prep_lf_data() and prep_wf_data(). The rule is tested from the
# specification in test-spec-369-dm-rounding.R.

# The messages of class opal_setup_dm_integerization that `expr` raises.
dm_messages <- function(expr) {
  out <- character()
  withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      if (inherits(m, "opal_setup_dm_integerization")) out <<- c(out, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  out
}

# Shares of a sample of 5 lost to the second bin: 0, 6% and 8%.
whole <- c(3, 2)
lose6 <- c(4.7, 0.3)
lose8 <- c(4.6, 0.4)

# A minimal direct call, fisheries 1, 2, ... with one sample each.
dm_direct <- function(counts, ...) {
  x <- do.call(rbind, counts)
  wide <- data.frame(fishery = seq_along(counts), year = 1, month = 1, ts = 1,
                     `10` = x[, 1], `20` = x[, 2], check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = length(counts))
  dm_messages(prep_lf_data(data, wide, lf_switch = 3L, ...))
}

test_that("the rounding message gives the ways out by the function's arguments", {
  said <- dm_direct(list(whole, lose6, c(0.2, 0.1)))
  expect_identical(said, paste0(
    "LF Dirichlet-multinomial rounding: counts are rounded to whole numbers. ",
    "Where bins that hold fish round to 0, the fitted distribution can be too narrow. ",
    "Samples whose size rounds to 0 are left out of the fit. ",
    "Affected (median sample size; samples that lose more than 5% of their fish, their median loss): ",
    "fishery 2 (5; 100%, 6%), fishery 3 (0.3; 1 of 1 samples left out). Ways out:\n",
    "* use the number of fish measured as the sample size (counts in lf_wide that are not scaled down), ",
    "and estimate log_lf_tau only for fitted fisheries with samples (NA in the map for the others)\n",
    "* combine length bins of the composition data (can help)\n",
    "* or use the multinomial: lf_switch = 1, with log_lf_tau fixed in the map (NA)\n"))
  # Exactly 5% is silent.
  expect_length(dm_direct(list(c(4.75, 0.25))), 0L)
})

test_that("the rounding message names lf_var_adjust and lf_cap only where they are used", {
  said <- dm_direct(list(c(47, 3), c(60, 40)), lf_var_adjust = c(10, 1))
  # The sample size is the one after lf_var_adjust.
  expect_match(said, "fishery 1 (5; 100%, 6%)", fixed = TRUE)
  expect_match(said, "(counts in lf_wide that are not scaled down, lf_var_adjust 1 for these fisheries), and",
               fixed = TRUE)
  expect_match(said, "(can help, but no cure where var_adjust or a cap has scaled the sizes down)", fixed = TRUE)
  expect_match(said, "* or use the multinomial, which lf_var_adjust is meant for: lf_switch = 1, with log_lf_tau fixed in the map (NA)\n", fixed = TRUE)
  said <- dm_direct(list(c(94, 6)), lf_cap = 5)
  expect_match(said, "(counts in lf_wide that are not scaled down, no lf_cap), and", fixed = TRUE)
  expect_match(said, "(can help, but no cure", fixed = TRUE)
  expect_match(said, "* or use the multinomial: lf_switch = 1, with log_lf_tau fixed in the map (NA)\n", fixed = TRUE)
  # lf_var_adjust of a fishery that is not named does not count.
  expect_no_match(dm_direct(list(lose6, c(60, 40)), lf_var_adjust = c(1, 2)), "var_adjust", fixed = TRUE)
})

test_that("a message about samples left out alone does not mention narrow distributions or bins", {
  said <- dm_direct(list(c(0.2, 0.1), whole))
  expect_match(said, paste0("Samples whose size rounds to 0 are left out of the fit. ",
                            "Affected (median sample size): fishery 1 (0.3; 1 of 1 samples left out)."), fixed = TRUE)
  expect_no_match(said, "narrow|combine")
})

test_that("bins that hold only addtocomp do not count as lost", {
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1)
  for (lower in seq(10, 400, by = 10)) wide[[as.character(lower)]] <- c(0, 0)
  wide[["10"]] <- c(3, 4.7)
  wide[["20"]] <- c(0, 0.3)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 40L, n_fishery = 2L)
  said <- dm_messages(prep_lf_data(data, wide, lf_switch = 3L,
                                   lf_addtocomp = 0.002))
  expect_length(said, 1L)
  expect_no_match(said, "fishery 1 ", fixed = TRUE)
  expect_match(said, "fishery 2 (5; 100%, 6%)",
               fixed = TRUE)
})

test_that("a direct prep_wf_data() call gives the weight component's rounding message", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 1L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  said <- dm_messages(prep_wf_data(data, wide, wf_switch = 3L))
  expect_length(said, 1L)
  expect_match(said, "WF Dirichlet-multinomial rounding", fixed = TRUE)
  expect_match(said, "fishery 1 (5; 100%, 6%)",
               fixed = TRUE)
  expect_match(said, paste0(
    "(counts in wf_wide that are not scaled down), and estimate log_wf_tau only for fitted fisheries with samples ",
    "(NA in the map for the others)\n",
    "* combine weight bins of the composition data, with wf_upper_edge the upper edge of the last bin (can help)\n",
    "* or use the multinomial: wf_switch = 1, with log_wf_tau fixed in the map (NA)\n"), fixed = TRUE)
})

test_that("short or NA removal flags hide no fleet and give no warning", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 2L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L)
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  for (flags in list(0L, c(0L, NA))) {
    data$removal_switch_f <- flags
    expect_no_warning(said <- suppressMessages(
      dm_messages(prep_wf_data(data, wide, wf_switch = 3L))))
    d <- suppressMessages(prep_wf_data(data, wide, wf_switch = 3L))
    expect_identical(opal:::.opal_dm_rounding(d, "wf")$fishery, 1:2)
  }
})

test_that("a removed fishery is not named by a direct weight call", {
  data <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 2L,
               lw_a = 0.001, lw_b = 2, wt_bin_start = 0, wt_bin_width = 5, n_wt = 2L,
               removal_switch_f = c(1L, 0L))
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `0` = 4.7, `5` = 0.3,
                     check.names = FALSE)
  said <- dm_messages(prep_wf_data(data, wide, wf_switch = 3L))
  expect_match(said, "): fishery 2 (", fixed = TRUE)
  expect_no_match(said, "fishery 1", fixed = TRUE)
})

# One fishery with `lost` samples that lose 6% of their fish, then `clean`
# samples of 100 whole fish, and `other` samples.
dm_samples <- function(lost, clean, other = list()) {
  x <- do.call(rbind, c(rep(list(lose6), lost), rep(list(c(60, 40)), clean), other))
  wide <- data.frame(fishery = 1, year = seq_len(nrow(x)), month = 1, ts = seq_len(nrow(x)),
                     `10` = x[, 1], `20` = x[, 2], check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 1L)
  dm_messages(prep_lf_data(data, wide, lf_switch = 3L))
}

test_that("a fishery is named when at least a quarter of its samples lose more than 5%", {
  # The median sample loses nothing here.
  expect_match(dm_samples(19, 21), "fishery 1 (100; 47.5%, 6%).", fixed = TRUE)
  expect_match(dm_samples(5, 15), "fishery 1 (100; 25%, 6%).", fixed = TRUE)
  expect_length(dm_samples(5, 16), 0L)
  # A sample that loses exactly 5% does not count.
  expect_length(dm_samples(4, 15, list(c(4.75, 0.25))), 0L)
  # Samples left out are not counted: 4 of 16, not 4 of 20.
  said <- dm_samples(4, 12, rep(list(c(0.2, 0.1)), 4))
  expect_match(said, "fishery 1 (100; 25%, 6%; 4 of 20 samples left out).", fixed = TRUE)
  # All left out: named for that alone, with no share.
  said <- dm_samples(0, 0, rep(list(c(0.2, 0.1)), 3))
  expect_match(said, "(median sample size): fishery 1 (0.3; 3 of 3 samples left out).", fixed = TRUE)
})

test_that("one constant sets the fraction of samples", {
  expect_length(dm_samples(5, 15), 1L)
  local_mocked_bindings(.opal_dm_rounding_samples = 0.5, .package = "opal")
  expect_length(dm_samples(5, 15), 0L)
})

# The wide length samples of the quickstart, and its inputs with
# Dirichlet-multinomial compositions of fisheries 1 and 3 (lengths, and weights
# with `weight`), scaled down by 50.
dm_wide <- function() {
  e <- new.env()
  utils::data("opaka_lf", package = "opal", envir = e)
  wide <- tidyr::pivot_wider(e$opaka_lf, id_cols = c("fishery", "year", "month", "ts"),
                             names_from = "bin", values_from = "value", values_fill = 0)
  as.data.frame(wide[order(wide$fishery, wide$ts), ])
}
dm_opaka <- function(weight = FALSE) {
  data <- opaka_quickstart_inputs()$data
  # The narrow weight bins give a warning of their own.
  suppressWarnings(suppressMessages({
    data <- prep_lf_data(data, dm_wide(), lf_keep_fisheries = c(1, 3), lf_switch = 3L,
                         lf_var_adjust = rep(50, data$n_fishery), lf_addtocomp = 1e-10)
    if (weight) {
      data$wt_bin_start <- 1
      data$wt_bin_width <- 1
      data$n_wt <- 30L
      wf <- data.frame(fishery = c(1, 1, 3), year = c(1, 2, 1), month = 1, ts = c(1, 2, 1))
      for (lower in 1:30) wf[[as.character(lower)]] <- 0
      # 100 fish a sample, 6% of them in the second bin, scaled down to 5.
      wf[["1"]] <- 94
      wf[["2"]] <- 6
      data <- prep_wf_data(data, wf, wf_switch = 3L, wf_var_adjust = rep(20, data$n_fishery))
    }
  }))
  data
}

test_that("each way out works as the message says", {
  skip_if_not_installed("tidyr")
  inputs <- opaka_quickstart_inputs()
  data <- inputs$data
  prep <- function(wide = dm_wide(), ...) {
    prep_lf_data(data, wide, lf_keep_fisheries = c(1, 3), lf_addtocomp = 1e-10, ...)
  }
  scale <- rep(50, data$n_fishery)
  expect_match(dm_messages(prep(lf_switch = 3, lf_var_adjust = scale, lf_cap = 1000)),
               "fishery 1 [(].*fishery 3 [(].*lf_var_adjust 1 for these fisheries, no lf_cap")
  # 1: the fish measured, with theta estimated for the fisheries with samples.
  scale[c(1, 3)] <- 1
  expect_length(dm_messages(full <- prep(lf_switch = 3, lf_var_adjust = scale)), 0L)
  expect_equal(full$lf_n[1], sum(dm_wide()[1, -(1:4)]))
  map <- inputs$map
  map$log_lf_tau <- factor(c(1, NA, 2))
  fit <- suppressWarnings(opal_fit(opal_obj(full, inputs$parameters, map), check = FALSE))
  expect_identical(as.integer(fit$fit$opt$convergence), 0L)
  theta <- exp(fit$fit$parameters$log_lf_tau)
  expect_true(all(theta[c(1, 3)] > 10))
  expect_equal(theta[2], 0.1)
  # 2: wider bins of the data, with sizes that are whole fish.
  x <- c(800, rep(10, 20), rep(0, 39))
  row <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  fine <- coarse <- row
  fine[as.character(10:69)] <- as.list(x / 100)
  coarse[c("10", "40")] <- as.list(colSums(matrix(x, 30)) / 100)
  grid <- list(len_bin_start = 10, len_bin_width = 1, n_len = 60L, n_fishery = 1L)
  expect_match(dm_messages(prep_lf_data(grid, fine, lf_switch = 3)), "combine length bins", fixed = TRUE)
  expect_length(dm_messages(prep_lf_data(grid, coarse, lf_switch = 3)), 0L)
  # Weights: the last of the wider bins ends where the message says.
  fine <- coarse <- row
  fine[as.character(1:20)] <- as.list(c(8, rep(0.1, 9), 0.2, rep(0.1, 9)))
  coarse[c("1", "11")] <- list(8.9, 1.1)
  grid <- list(len_bin_start = 1, len_bin_width = 1, n_len = 100L, n_fishery = 1L, lw_a = 0.001,
               lw_b = 2, wt_bin_start = 1, wt_bin_width = 1, n_wt = 20L)
  expect_match(dm_messages(prep_wf_data(grid, fine, wf_switch = 3)),
               "combine weight bins of the composition data, with wf_upper_edge the upper edge of the last bin",
               fixed = TRUE)
  expect_length(dm_messages(wide <- prep_wf_data(grid, coarse, wf_switch = 3, wf_upper_edge = 21)), 0L)
  expect_equal(wide$wf_scheme_edges, list(c(1, 11, 21)))
  # 3: the multinomial's code, with the sizes scaled down.
  expect_length(dm_messages(small <- prep(lf_switch = 1, lf_var_adjust = rep(50, data$n_fishery))), 0L)
  expect_identical(small$lf_switch, 1L)
  # From the map of 1, which estimated theta: fixed again, as the message says.
  map$log_lf_tau <- factor(rep(NA, data$n_fishery))
  x <- opal_obj(small, inputs$parameters, map)
  expect_false("log_lf_tau" %in% names(opal_rtmb(opal_build(x))$par))
  fit <- suppressWarnings(opal_fit(x, check = FALSE))
  expect_identical(as.integer(fit$fit$opt$convergence), 0L)
})

test_that("the multinomial has no information on theta, so the message says to fix it", {
  small <- small_opal_object(FALSE)
  data <- small$data
  bins <- matrix(5, 2L, data$n_len, dimnames = list(NULL, data$len_lower))
  data <- prep_lf_data(data, cbind(data.frame(fishery = 1L, year = 1:2, month = 1L, ts = 1:2), bins),
                       lf_switch = 1)
  data$priors <- NULL
  map <- small$map
  map$log_lf_tau <- NULL
  object <- opal_rtmb(opal_build(opal_obj(data, small$parameters, map)))
  expect_true("log_lf_tau" %in% names(object$par))
  expect_true(all(object$gr()[names(object$par) == "log_lf_tau"] == 0))
})

test_that("the multinomial and the Dirichlet no longer say that samples were skipped", {
  tiny <- list(c(0.2, 0.1), whole)
  x <- do.call(rbind, tiny)
  wide <- data.frame(fishery = 1:2, year = 1, month = 1, ts = 1, `10` = x[, 1], `20` = x[, 2],
                     check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 2L)
  for (switch in 1:2) expect_no_message(prep_lf_data(data, wide, lf_switch = switch))
})

test_that("a component with no samples gives no rounding message", {
  data <- dm_opaka(weight = TRUE)
  for (prefix in c("lf", "wf")) {
    for (n in list(0L, NULL)) {
      d <- data
      d[[paste0("n_", prefix)]] <- n
      expect_null(opal:::.opal_dm_rounding(d, prefix))
    }
  }
})

test_that("fields that are missing or do not fit give no rounding message, not an error", {
  data <- dm_opaka(weight = TRUE)
  for (prefix in c("lf", "wf")) {
    check <- function(d) opal:::.opal_dm_rounding(d, prefix)
    full <- check(data)
    expect_false(is.null(full))
    name <- function(x) paste0(prefix, "_", x)
    # opal_model()'s fallbacks.
    d <- data
    d[name(c("n_fi", "n_int_fi", "scheme", "rebin_s", "nbins_i", "addtocomp"))] <- NULL
    d$removal_switch_f <- NULL
    expect_identical(check(d)$fishery, full$fishery)
    expect_identical(check(d)$median_n, full$median_n)
    drop <- list("switch", "obs_flat", "obs_ints", "n_f", "fishery_f", c("n_fi", "n"),
                 c("nbins_i", "minbin"), c("n_fi", "fishery"))
    for (fields in drop) {
      d <- data
      d[name(fields)] <- NULL
      expect_null(check(d), info = paste(c(prefix, fields), collapse = " "))
    }
    for (field in c("obs_flat", "obs_ints", "nbins_i", "n_fi", "n_int_fi", "n_f")) {
      d <- data
      d[[name(field)]] <- utils::head(d[[name(field)]], -1L)
      expect_null(check(d), info = paste(prefix, "short", field))
    }
    d <- data
    d[[name("obs_flat")]] <- as.character(d[[name("obs_flat")]])
    expect_null(check(d))
  }
})

test_that("the share is printed with three digits", {
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 4L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1, `10` = 9496, `20` = 168,
                     `30` = 168, `40` = 168, check.names = FALSE)
  expect_match(dm_messages(prep_lf_data(data, wide, lf_switch = 3L,
                                        lf_var_adjust = 1000)),
               "fishery 1 (10; 100%, 5.04%)", fixed = TRUE)
})

test_that("exactly 5% stays silent when floating point puts it above", {
  # 3 fish, 5% of them in seven bins that round to 0: the computed share is
  # 0.05 + 7e-18.
  data <- list(len_bin_start = 10, len_bin_width = 1, n_len = 30L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  wide[as.character(10:39)] <- as.list(c(133, rep(1, 7), rep(0, 22)) * 3 / 140)
  expect_length(dm_messages(prep_lf_data(data, wide, lf_switch = 3L,
                                         lf_addtocomp = 0)), 0L)
})

test_that("large sample sizes are printed as plain numbers", {
  # One sample left out, two of 100,000 fish.
  wide <- data.frame(fishery = 1, year = 1:3, month = 1, ts = 1:3, `10` = c(1e5, 1e5, 0.1),
                     `20` = c(0, 0, 0.1), check.names = FALSE)
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 2L, n_fishery = 1L)
  said <- dm_messages(prep_lf_data(data, wide, lf_switch = 3L))
  expect_match(said, "fishery 1 (100000; 1 of 3", fixed = TRUE)
})

test_that("a stored addtocomp above what was added does not hide lost bins", {
  data <- list(len_bin_start = 10, len_bin_width = 10, n_len = 40L, n_fishery = 1L)
  wide <- data.frame(fishery = 1, year = 1, month = 1, ts = 1)
  for (lower in seq(10, 400, by = 10)) wide[[as.character(lower)]] <- 0
  wide[["10"]] <- 4.7
  wide[["20"]] <- 0.3
  d <- suppressMessages(prep_lf_data(data, wide, lf_switch = 3L))
  d$lf_addtocomp <- 0.002
  expect_identical(opal:::.opal_dm_rounding(d, "lf")$fishery, 1L)
})
