# Spec tests of #349: in the OSA residual table, `include` TRUE implies a
# finite `residual`; a bin without a residual has `include` FALSE and keeps its
# `reason`; the SDNR summary does not change. Written from the issue and the
# accepted design only.

spec349_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

spec349_attach <- function(x) {
  x <- opal_build(x)
  object <- opal_rtmb(x)
  opal_attach_fit(x, list(par = object$par, objective = object$fn(object$par),
                          convergence = 0L), check = FALSE)
}

# The small synthetic model with two LF and two WF datasets of 15 bins, two
# rows each. `counts` are the observed counts of one row.
spec349_fixture <- function(family, counts = 1:15, edit = identity) {
  x <- small_opal_object()
  d <- x$data
  for (type in c("lf", "wf")) {
    fields <- list(switch = family, n_f = c(2L, 2L), fishery_f = 1:2,
      year_fi = list(1:2, 1:2), n_fi = list(c(120, 120), c(120, 120)),
      minbin = c(1L, 1L), maxbin = c(15L, 15L),
      obs_flat = rep(as.numeric(counts), 4), obs_ints = rep(as.integer(counts), 4),
      obs_prop = rep(counts / sum(counts), 4))
    names(fields) <- paste0(type, "_", names(fields))
    d[names(fields)] <- fields
    d[[paste0("n_", type)]] <- 4L
  }
  d$n_wt <- 15L
  d$wf_rebin_matrix <- diag(15L)
  spec349_attach(opal_update(x, data = edit(d)))
}

spec349_osa <- function(x) opal_derived(spec349_quiet(opal_osa(x, seed = 3)), "osa")

spec349_expect_flag <- function(result, info = "") {
  info <- as.character(info)
  r <- result$residuals
  expect_type(r$include, "logical")
  expect_false(anyNA(r$include), info = info)
  expect_identical(r$include, is.finite(r$residual), info = info)
  # An excluded row says why, a row with a residual does not.
  expect_identical(r$include, r$reason == "", info = info)
  # The flag and the summary count the same rows.
  by_dataset <- factor(r$dataset, levels = result$summary$dataset)
  expect_equal(as.vector(table(by_dataset[r$include])), result$summary$n, info = info)
  expect_equal(as.vector(table(by_dataset[!r$include])), result$summary$excluded,
               info = info)
}

spec349_last_bin <- function(r) r$type != "cpue" & r$bin == 15L

test_that("the constrained final bin has include FALSE in every family (#349)", {
  for (family in 1:3) {
    result <- spec349_osa(spec349_fixture(family))
    r <- result$residuals
    spec349_expect_flag(result, info = family)
    last <- spec349_last_bin(r)
    expect_identical(sum(last), 8L)
    expect_false(any(r$include[last]))
    expect_true(all(r$reason[last] == "constrained final bin"))
    # Every other bin keeps its residual.
    expect_true(all(r$include[!last]))
  }
})

test_that("rows excluded as a whole keep include FALSE and their reason (#349)", {
  edits <- list(
    "lambda = 0" = function(d) {
      d$lambdas <- list(lf = c(0, 1), wf = c(0, 1))
      d
    },
    "excluded by likelihood" = function(d) {
      d$removal_switch_f <- c(1L, 0L)
      d
    })
  for (reason in names(edits)) {
    result <- spec349_osa(spec349_fixture(1L, edit = edits[[reason]]))
    r <- result$residuals
    spec349_expect_flag(result, info = reason)
    out <- r$type != "cpue" & r$fishery == 1L
    expect_false(any(r$include[out]))
    expect_true(all(r$reason[out] == reason), info = reason)
    expect_true(all(r$include[!out & !spec349_last_bin(r) & r$type != "cpue"]))
  }
})

test_that("a zero-sample row after opal_update() has include FALSE (#349)", {
  x <- spec349_fixture(1L)
  d <- x$data
  d$lf_n_fi[[1L]][1L] <- 0
  result <- spec349_osa(spec349_attach(opal_update(x, data = d)))
  spec349_expect_flag(result)
  r <- result$residuals
  out <- r$dataset == "LF 1" & r$row == min(r$row[r$dataset == "LF 1"])
  expect_false(any(r$include[out]))
  expect_true(all(r$reason[out] == "excluded by likelihood"))
  expect_identical(sum(r$include[r$dataset == "LF 1"]), 14L)
})

test_that("random-effect OSA residuals follow the same rule (#349)", {
  counts <- c(10, 20, 30, 40, 20, rep(0, 10))
  for (family in 1:3) {
    values <- if (family == 2L) 1:15 else counts
    x <- spec349_fixture(family, values)
    map <- x$map
    map$rdev_y <- NULL
    x <- spec349_quiet(opal_fit(opal_update(x, map = map, random = "rdev_y"),
                                check = FALSE))
    result <- spec349_osa(x)
    spec349_expect_flag(result, info = family)
    expect_true(all(result$residuals$source == "RTMB marginal OSA"))
  }
})

test_that("the bundled opakapaka fit: include implies a residual (#349)", {
  x <- spec349_quiet(opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")))
  result <- opal_derived(spec349_quiet(opal_osa(x)), "osa")
  spec349_expect_flag(result)
  expect_gt(sum(!result$residuals$include), 0L)
})

# Reference values of the stored fit to the corrected example (#433), R 4.6.2.
test_that("the SDNR summary of the opakapaka fit does not change (#349)", {
  x <- spec349_quiet(opal_read(system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")))
  s <- opal_derived(spec349_quiet(opal_osa(x)), "osa")$summary
  expect_identical(s$dataset, c("CPUE 1", "CPUE 2", "LF 1", "LF 3"))
  expect_equal(s$n, c(75, 7, 1103, 94))
  expect_equal(s$excluded, c(0, 0, 172, 25))
  expect_equal(s$failures, c(0, 0, 0, 0))
  expect_equal(s$sdnr, c(1.093738502656, 0.763053906603, 1.045453346801,
                         1.308875036791), tolerance = 1e-6)
})

test_that("the SDNR summary of every family does not change (#349)", {
  expected <- list(
    c(0.0105287769856, 1.4818891637078, 1.5374641116617, 1.4553657693675,
      1.4402106134048),
    c(0.0105287769856, 0.5797854921166, 0.5797854928371, 1.6553582285220,
      1.6553582286516),
    c(0.0105287769856, 0.5303028733233, 0.5296372203921, 0.4762908904419,
      0.4769107780431))
  for (family in 1:3) {
    s <- spec349_osa(spec349_fixture(family))$summary
    expect_equal(s$n, c(2, 28, 28, 28, 28))
    expect_equal(s$excluded, c(0, 2, 2, 2, 2))
    expect_equal(s$sdnr, expected[[family]], tolerance = 1e-6)
  }
})

test_that("the bundled io_yft fit: include implies a residual (#349)", {
  x <- spec349_quiet(opal_read(system.file("extdata", "io_yft_age_sf_fit.rds", package = "opal")))
  result <- opal_derived(spec349_quiet(opal_osa(x)), "osa")
  spec349_expect_flag(result)
  r <- result$residuals
  expect_equal(sum(r$include), 26435)
  expect_equal(sum(r$reason == "exhausted counts"), 17724)
  expect_equal(sum(r$reason == "constrained final bin"), 1241)
})
