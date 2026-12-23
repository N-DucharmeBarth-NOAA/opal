# Specification tests (#369): opal says what Dirichlet-multinomial rounding does to
# small composition samples. Written from the specification, without the code.
#
# "Share lost" of a sample is computed by hand here: the observations in bins
# that hold fish and get a rounded count of 0, over the sample's total.
# "[reading]" marks an expectation that rests on a reading of an unclear point.

# Helpers -----------------------------------------------------------------------

# Largest-remainder rounding and share lost, by hand (independent of opal).
spec_counts <- function(x, n) {
  size <- floor(n + 0.5)
  scaled <- x / sum(x) * size
  out <- floor(scaled)
  extra <- size - sum(out)
  if (extra > 0) {
    top <- order(-(scaled - out), seq_along(x))[seq_len(extra)]
    out[top] <- out[top] + 1
  }
  out
}
spec_lost <- function(x, n) sum(x[spec_counts(x, n) == 0]) / sum(x)

# A sample of effective size n (after dividing by var_adjust = 100) that loses
# exactly the share s: j bins holding (a + 1 - e) fish, then j tail bins
# holding e = n * s / j < 0.5 fish each, which all round to 0.
spec_sample <- function(n, s, j, bins = 2L * j) {
  e <- n * s / j
  stopifnot(e < 0.5, n >= j, bins >= 2L * j)
  a <- rep((n - j) %/% j, j)
  extra <- (n - j) %% j
  a[seq_len(extra)] <- a[seq_len(extra)] + 1
  x <- 100 * c(a + 1 - e, rep(e, j), rep(0, bins - 2L * j))
  stopifnot(abs(spec_lost(x, sum(x) / 100) - s) < 1e-9, abs(sum(x) / 100 - n) < 1e-9)
  x
}
# A sample of effective size n whose fish all sit in one bin (nothing lost).
spec_clean <- function(n, bins) c(100 * n, rep(0, bins - 1L))
# A sample of effective size 0.4: rounds to 0 and is left out.
spec_left <- function(bins) c(40, rep(0, bins - 1L))

# The rounding messages `expr` raises: the message's class, or any message that
# speaks of the integerisation (so an old second message is counted too).
spec_dm <- function(expr) {
  found <- list()
  withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      if (inherits(m, "opal_setup_dm_integerization") ||
          grepl("integeri[sz]", conditionMessage(m), ignore.case = TRUE)) {
        found[[length(found) + 1L]] <<- m
      }
      invokeRestart("muffleMessage")
    })
  found
}
spec_text <- function(found) paste(vapply(found, conditionMessage, character(1)), collapse = "\n")

expect_one_dm <- function(found) {
  expect_length(found, 1L)
  if (length(found)) expect_s3_class(found[[1]], "opal_setup_dm_integerization")
}
# The distribution is too narrow, and the three ways out.
expect_ways_out <- function(text) {
  expect_match(text, "narrow", ignore.case = TRUE)
  expect_match(text, "var_adjust")
  expect_match(text, "combin|pool|coars|wider", ignore.case = TRUE)
  # "multinomial" on its own, not only as part of "Dirichlet-multinomial".
  expect_match(text, "(?<![-_a-zA-Z])multinomial", perl = TRUE)
}
pct <- function(x) paste0("(?<![0-9.])", x, "(\\.0+)?\\s*(%|percent)")
left_of <- function(k, total) {
  paste0("(?<![0-9.])", k, "(?![0-9.])[^0-9%]{0,25}(of|/)[^0-9%]{0,15}", total, "(?![0-9])")
}

# Direct calls -------------------------------------------------------------------

spec_data <- function(n_len = 60L, n_fishery = 5L) {
  list(len_bin_start = 10, len_bin_width = 1, n_len = n_len, n_fishery = n_fishery,
       lw_a = 1e-3, lw_b = 2, wt_bin_start = 1, wt_bin_width = 1, n_wt = n_len)
}
# `samples`: a list of count vectors per fishery, named by the fishery number.
spec_wide <- function(samples, lower) {
  do.call(rbind, lapply(names(samples), function(f) {
    do.call(rbind, lapply(seq_along(samples[[f]]), function(i) {
      x <- samples[[f]][[i]]
      row <- data.frame(fishery = as.integer(f), year = i, month = 1, ts = i)
      row[as.character(lower)] <- as.list(c(x, rep(0, length(lower) - length(x))))
      row
    }))
  }))
}
spec_lf <- function(samples, ..., switch = 3L, data = spec_data(),
                    adjust = 100) {
  wide <- spec_wide(samples, data$len_bin_start + (seq_len(data$n_len) - 1) * data$len_bin_width)
  prep_lf_data(data, wide, lf_switch = switch,
               lf_var_adjust = rep(adjust, data$n_fishery), ...)
}
spec_wf <- function(samples, ..., switch = 3L, data = spec_data(),
                    adjust = 100) {
  wide <- spec_wide(samples, data$wt_bin_start + (seq_len(data$n_wt) - 1) * data$wt_bin_width)
  prep_wf_data(data, wide, wf_switch = switch,
               wf_var_adjust = rep(adjust, data$n_fishery), ...)
}
# Fishery number named after "fleet"/"fishery" (also in a list of numbers).
names_fleet <- function(f) paste0("(?i)(fleets?|fisher(y|ies))[ :'#(]*([0-9]+(, | and ))*", f, "(?![0-9.])")

# 1. Each trigger alone, and either side of 5% ------------------------------------

test_that("shares lost above 5% alone give one message with size, share and ways out", {
  # Shares 10, 12 and 30% at sizes 23, 37 and 41: all above 5%, median size 37,
  # median loss 12%.
  x <- list(spec_sample(23, 0.10, 6, 60), spec_sample(37, 0.12, 10, 60),
            spec_sample(41, 0.30, 26, 60))
  found <- spec_dm(spec_lf(list("1" = x)))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, names_fleet(1), perl = TRUE)
  expect_match(text, "(?<![0-9.])37(\\.0+)?(?![0-9%]|\\.[0-9])", perl = TRUE)
  expect_match(text, pct(12), perl = TRUE)
  expect_ways_out(text)
})

test_that("a sample left out alone gives one message with the count of the total", {
  x <- list(spec_left(60), spec_clean(23, 60), spec_clean(37, 60), spec_clean(41, 60))
  expect_equal(vapply(x, function(v) spec_lost(v, sum(v) / 100), 0)[-1], c(0, 0, 0))
  found <- spec_dm(spec_lf(list("1" = x)))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, names_fleet(1), perl = TRUE)
  expect_match(text, left_of(1, 4), perl = TRUE)
  # No share is given where no sample loses more than 5%.
  expect_no_match(text, pct(0), perl = TRUE)
  # Only what applies: nothing about the width or about combining bins.
  expect_no_match(text, "narrow|combin", ignore.case = TRUE)
  expect_match(text, "left out of the fit", fixed = TRUE)
  expect_match(text, "var_adjust")
  expect_match(text, "(?<![-_a-zA-Z])multinomial", perl = TRUE)
})

test_that("samples that lose 4.9% are silent and 5.1% are not", {
  below <- c(95100, 1700, 1600, 1600) / 100
  above <- c(94900, 1700, 1700, 1700) / 100
  expect_equal(spec_lost(below, 10), 0.049)
  expect_equal(spec_lost(above, 10), 0.051)
  expect_length(spec_dm(spec_lf(list("3" = list(below, below, below)))), 0L)
  expect_one_dm(spec_dm(spec_lf(list("3" = list(above, above, above)))))
})

test_that("samples that lose exactly 5% are silent (strictly above)", {
  x <- c(19, 1)   # size 10: 9.5 and 0.5, the tie goes to the first bin
  expect_identical(spec_lost(x, 10), 0.05)
  expect_length(spec_dm(spec_lf(list("3" = list(x, x, x)), adjust = 2, lf_addtocomp = 0)), 0L)
})

test_that("the samples above 5% are counted, not their loss", {
  clean <- spec_clean(10, 60)
  lossy <- spec_sample(7, 0.12, 2, 60)
  one <- spec_sample(3, 0.30, 2, 60)
  # One of five above 5% (mean loss 6%): silent.
  expect_length(spec_dm(spec_lf(list("3" = list(clean, clean, clean, clean, one)))), 0L)
  # Two of five above 5%, the median sample loses nothing: said.
  found <- spec_dm(spec_lf(list("3" = list(clean, clean, clean, lossy, lossy))))
  expect_one_dm(found)
  expect_match(spec_text(found), pct(40), perl = TRUE)
  expect_match(spec_text(found), pct(12), perl = TRUE)
})

test_that("samples left out are not counted in the share", {
  # Kept: 0% and 12%, so half of them lose more than 5%. Counted as lost whole
  # it would be 3 of 4.
  x <- list(spec_clean(10, 60), spec_sample(7, 0.12, 2, 60), spec_left(60), spec_left(60))
  found <- spec_dm(spec_lf(list("3" = x)))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, pct(50), perl = TRUE)
  expect_match(text, pct(12), perl = TRUE)
  expect_match(text, left_of(2, 4), perl = TRUE)
})

test_that("a size of 0.5 rounds to 1 and is not left out", {
  x <- c(50, rep(0, 59))
  expect_identical(spec_counts(x, 0.5)[1], 1)
  expect_length(spec_dm(spec_lf(list("3" = list(x)))), 0L)
})

test_that("the share is on the observations before add_to_comp", {
  # All fish in one bin of 10: nothing is lost. With add_to_comp 0.05 the empty
  # bins hold 30% of the prepared composition and six of them round to 0.
  x <- spec_clean(10, 10)
  p <- x / sum(x) + 0.05
  expect_equal(spec_lost(p, 10), 0.2)
  data <- spec_data(n_len = 10L)
  expect_length(spec_dm(spec_lf(list("3" = list(x, x)), data = data, lf_addtocomp = 0.05)), 0L)
})

# 2. By fleet ---------------------------------------------------------------------

test_that("only the affected fleet of three is named", {
  lossy <- spec_sample(37, 0.12, 10, 60)
  clean <- spec_clean(23, 60)
  found <- spec_dm(spec_lf(list("1" = list(clean, clean, clean),
                               "2" = list(lossy, lossy, lossy),
                               "3" = list(clean, clean))))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, names_fleet(2), perl = TRUE)
  for (f in c(1, 3)) expect_no_match(text, names_fleet(f), perl = TRUE)
  expect_match(text, pct(12), perl = TRUE)
})

test_that("two fleets affected by different triggers share one message, the third is not named", {
  lossy <- spec_sample(37, 0.12, 10, 60)
  clean <- spec_clean(23, 60)
  found <- spec_dm(spec_lf(list("1" = list(lossy, lossy, lossy),
                               "2" = list(clean, clean),
                               "3" = list(clean, clean, spec_left(60)))))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, names_fleet(1), perl = TRUE)
  expect_match(text, names_fleet(3), perl = TRUE)
  expect_no_match(text, names_fleet(2), perl = TRUE)
  expect_match(text, left_of(1, 3), perl = TRUE)
})

test_that("a fleet that meets both triggers gets exactly one message with both", {
  lossy <- spec_sample(37, 0.12, 10, 60)
  found <- spec_dm(spec_lf(list("1" = list(lossy, lossy, lossy, spec_left(60)))))
  expect_one_dm(found)
  text <- spec_text(found)
  expect_match(text, pct(12), perl = TRUE)
  expect_match(text, left_of(1, 4), perl = TRUE)
})

# 3. Length and weight: one message each -----------------------------------------

test_that("direct calls: prep_lf_data() and prep_wf_data() each say it once, by fishery number", {
  lossy <- spec_sample(37, 0.12, 10, 60)
  clean <- spec_clean(23, 60)
  samples <- list("3" = list(lossy, lossy), "4" = list(clean, clean))
  for (prepare in list(spec_lf, spec_wf)) {
    found <- spec_dm(prepare(samples))
    expect_one_dm(found)
    text <- spec_text(found)
    expect_match(text, names_fleet(3), perl = TRUE)
    expect_no_match(text, names_fleet(4), perl = TRUE)
    expect_match(text, "(?<![0-9.])37(\\.0+)?(?![0-9%]|\\.[0-9])", perl = TRUE)
    expect_match(text, pct(12), perl = TRUE)
    expect_ways_out(text)
  }
})

test_that("direct calls with two affected fisheries still give one message", {
  lossy <- spec_sample(37, 0.12, 10, 60)
  for (prepare in list(spec_lf, spec_wf)) {
    found <- spec_dm(prepare(list("2" = list(lossy), "5" = list(spec_left(60), lossy))))
    expect_one_dm(found)
    expect_match(spec_text(found), left_of(1, 2), perl = TRUE)
  }
})

# 5. Silent cases ------------------------------------------------------------------

test_that("the multinomial and the Dirichlet are silent", {
  x <- list(spec_sample(37, 0.12, 10, 60), spec_left(60))
  for (switch in 1:2) {
    expect_length(spec_dm(spec_lf(list("3" = x), switch = switch)), 0L)
    expect_length(spec_dm(spec_wf(list("3" = x), switch = switch)), 0L)
  }
})

test_that("a fleet that is not fitted is silent", {
  lossy <- list(spec_sample(37, 0.12, 10, 60), spec_sample(37, 0.12, 10, 60), spec_left(60))
  # The fishery is not kept.
  expect_length(spec_dm(spec_lf(list("3" = list(spec_clean(23, 60)), "4" = lossy),
                                lf_keep_fisheries = 3)), 0L)
})

test_that("samples of whole fish are silent", {
  x <- c(30, 12, 5, 2, 1, 1, rep(0, 54))
  expect_equal(spec_lost(x, sum(x)), 0)
  expect_length(spec_dm(spec_lf(list("3" = list(x, x, c(1, rep(0, 59)))), adjust = 1)), 0L)
  expect_length(spec_dm(spec_wf(list("3" = list(x, x)), adjust = 1)), 0L)
})

# The model's bins -----------------------------------------------------------------

test_that("the share is computed after tail pooling", {
  # 800 fish in the first bin, 10 in each of the next 20; size 10. On the data's
  # bins the two units left over go to two of the 20, so 18% is lost; pooled
  # into bin 2 (8 and 2 of 10) nothing is.
  x <- c(800, rep(10, 20), rep(0, 39))
  expect_equal(spec_lost(x, 10), 0.18)
  expect_equal(spec_lost(c(800, 200), 10), 0)
  s <- list("3" = list(x, x, x))
  expect_one_dm(spec_dm(spec_lf(s)))
  expect_length(spec_dm(spec_lf(s, lf_maxbin = rep(2L, 5))), 0L)
  expect_length(spec_dm(spec_wf(s, wf_maxbin = rep(2L, 5))), 0L)
})

test_that("the same fish on wider data and model bins are silent", {
  x <- c(800, rep(10, 20), rep(0, 39))
  wide <- colSums(matrix(x, nrow = 30))           # 30 fish per bin of 30
  expect_equal(spec_lost(wide, 10), 0)
  expect_one_dm(spec_dm(spec_lf(list("3" = list(x, x, x)))))
  data <- spec_data(n_len = 2L)
  data$len_bin_width <- 30
  expect_length(spec_dm(spec_lf(list("3" = list(wide, wide, wide)), data = data)), 0L)
})

# 6. Nothing else changes ----------------------------------------------------------

test_that("the prepared data keep their fields and counts", {
  x <- list(spec_sample(37, 0.12, 10, 60), spec_left(60))
  dm <- suppressMessages(spec_lf(list("3" = x)))
  mn <- spec_lf(list("3" = x), switch = 1L)
  expect_identical(names(dm), names(mn))
  expect_equal(dm$lf_obs_ints, as.integer(c(spec_counts(x[[1]], 37), rep(0, 60))))
  expect_identical(dm$lf_n_int, c(37L, 0L))
})
