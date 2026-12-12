# io_yft_obs (#247): the long tables validate and reproduce the observation
# arrays of io_yft_data when mapped back to model steps. The adapter (#242)
# does not exist yet, so the mapping is done here, by the calendar of
# data-raw/generate-io-yft-obs.R.

# The calendar (1952, four quarters a year) repeats data-raw/generate-io-yft-obs.R:
# change both together.
step_of <- function(df) (df$year - 1952L) * 4L + df$season

test_that("io_yft_obs validates with no messages", {
  expect_silent(chk <- opal_data(io_yft_obs))
  expect_s3_class(chk, "opal_data")
  expect_identical(chk, io_yft_obs)
  expect_equal(nrow(io_yft_obs$fleets), 17L)
  expect_equal(range(io_yft_obs$catch$year), c(1952L, 2015L))
  expect_true(all(io_yft_obs$catch$units == "1000s"))
  expect_true(all(io_yft_obs$compositions$bin_units == "cm"))
  expect_equal(unique(io_yft_obs$indices$units), "numbers")
})

test_that("catch reproduces catch_obs_ysf", {
  d <- io_yft_data
  obs <- io_yft_obs$catch
  fi <- match(obs$fleet, io_yft_obs$fleets$fleet)
  arr <- array(0, dim = dim(d$catch_obs_ysf))
  arr[cbind(step_of(obs), 1L, fi)] <- obs$value
  expect_identical(arr[, , 1:16], d$catch_obs_ysf[, , 1:16])
  expect_true(all(d$catch_obs_ysf[, , 17:20] == 0))
})

test_that("the index reproduces cpue_data by quarter", {
  d <- io_yft_data$cpue_data
  ix <- io_yft_obs$indices
  expect_equal(nrow(ix), nrow(d))
  step <- step_of(ix)
  # io_yft_data's series s holds the steps of quarter s (fishery 16 + s)
  ord <- order(ix$season, step)
  expect_equal(step[ord], d$ts)
  expect_equal(16L + ix$season[ord], d$fishery)
  expect_equal(ix$sd_log[ord], d$se, tolerance = 1e-12)
  # io_yft_data divides each quarterly series by its own mean
  for (q in 1:4) {
    j <- ix$season[ord] == q
    expect_equal(d$value[j], ix$value[ord][j] / mean(ix$value[ord][j]),
                 tolerance = 1e-12)
  }
})

test_that("length compositions reproduce lf_obs_in and lf_n", {
  d <- io_yft_data
  lc <- io_yft_obs$compositions
  lc <- lc[lc$fleet != "llcpue", ]
  lc$step <- step_of(lc)
  lc$f <- match(lc$fleet, io_yft_obs$fleets$fleet)
  smp <- split(lc, interaction(lc$f, lc$step, drop = TRUE))
  expect_length(smp, d$n_lf)
  prop <- t(vapply(smp, function(s) s$count / sum(s$count), numeric(39)))
  n <- vapply(smp, function(s) sum(s$count), 0)
  key <- vapply(smp, function(s) paste(s$f[1], s$step[1]), "")
  want <- paste(d$lf_fishery, d$lf_year)
  i <- match(want, key)
  expect_false(anyNA(i))
  expect_equal(unname(prop[i, ]), unname(d$lf_obs_in), tolerance = 1e-12,
               ignore_attr = TRUE)
  # lf_n carries SS3's variance adjustment
  expect_equal(unname(n[i]), unname(d$lf_n * d$lf_var_adjust[d$lf_fishery]),
               tolerance = 1e-12)
  # SS3's last two bins (195-198 and 198+) are io_yft_data's last two
  b <- smp[[1]]
  expect_equal(b$bin_lower[37:39], c(190, 195, 198))
  expect_equal(b$bin_upper[39], 205)
})

test_that("the index size compositions reproduce io_yft_reference's sizefreq", {
  sf <- io_yft_reference$ss3$sizefreq
  lc <- io_yft_obs$compositions
  lc <- lc[lc$fleet == "llcpue", ]
  lc$step <- step_of(lc)
  lc <- lc[order(lc$step, lc$bin_lower), ]
  d <- sf$data[order(sf$data$ts, sf$data$bin), ]
  expect_equal(nrow(lc), nrow(d))
  expect_equal(lc$step, d$ts)
  expect_equal(lc$bin_lower, d$bin)
  # quarter s of the index fleet is io_yft_data's fishery 16 + s
  expect_equal(16L + lc$season, d$fishery)
  expect_equal(lc$count, d$obs * d$nsamp, tolerance = 1e-12)
  expect_equal(max(lc$bin_upper), 205)
})
