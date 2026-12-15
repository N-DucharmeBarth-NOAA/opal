# opal_catchability(): centred and uncentred q after a fit (#285; CONFIG-SPEC 5.12).

test_that("opal_catchability() gives the uncentred q of the opakapaka fit", {
  x <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                              package = "opal")))
  out <- suppressWarnings(opal_catchability(x))
  expect_s3_class(out, "data.frame")
  expect_named(out, c("index", "fishery", "rows", "log_q_centred", "centre", "q"))
  expect_identical(out$index, 1:2)
  # By hand: the vulnerable quantity at each index row from the report, the
  # centre the log of its mean over the index's rows (creep 0, omega 1).
  r <- suppressWarnings(opal_report(x))
  d <- x$data$cpue_data
  p <- x$fit$parameters
  expect_identical(dim(r$number_ysa)[2L], 1L)
  expect_identical(p$log_cpue_omega, c(0, 0))
  expect_identical(p$cpue_creep, c(0, 0))
  for (k in 1:2) {
    i <- which(d$index == k)
    v <- vapply(i, function(j) {
      n <- r$number_ysa[d$ts[j], 1, ] * r$sel_fya[d$fishery[j], d$ts[j], ]
      if (d$units[j] == 1) n <- n * r$weight_fya_mod[d$fishery[j], d$ts[j], ]
      sum(n) + 1e-6
    }, numeric(1))
    expect_identical(out$rows[k], length(i))
    expect_identical(out$log_q_centred[k], p$log_cpue_q[k])
    expect_equal(out$centre[k], log(mean(v)), tolerance = 1e-14)
    expect_equal(out$q[k], exp(p$log_cpue_q[k]) / mean(v), tolerance = 1e-14)
    # The uncentred q times the vulnerable quantity is the reported prediction.
    expect_equal(out$q[k] * v, r$cpue_pred[i], tolerance = 1e-12)
  }
})

test_that("opal_catchability() rejects unfitted and unsupported input", {
  expect_error(opal_catchability(list()), class = "opal_catchability_argument")
  x <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                              package = "opal")))
  unfitted <- x
  unfitted$fit$parameters <- NULL
  expect_error(opal_catchability(unfitted), "has no fit",
               class = "opal_catchability_argument")
  no_index <- x
  no_index$data$cpue_data <- no_index$data$cpue_data[0, ]
  expect_error(opal_catchability(no_index), class = "opal_catchability_no_index")
})

test_that("the centre includes hyperstability and creep", {
  x <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                              package = "opal")))
  r <- suppressWarnings(opal_report(x))
  d <- x$data$cpue_data
  p <- x$fit$parameters
  p$log_cpue_omega <- rep(log(1.3), 2)
  p$cpue_creep <- rep(0.01, 2)
  out <- .opal_catchability_table(x$data, p, r)
  for (k in 1:2) {
    i <- which(d$index == k)
    v <- vapply(i, function(j) {
      n <- r$number_ysa[d$ts[j], 1, ] * r$sel_fya[d$fishery[j], d$ts[j], ]
      if (d$units[j] == 1) n <- n * r$weight_fya_mod[d$fishery[j], d$ts[j], ]
      sum(n) + 1e-6
    }, numeric(1))
    # Creep: the multiplier grows by 0.01 per row of the index, in row order.
    adjust <- 1 + 0.01 * (seq_along(i) - 1)
    centre <- log(mean(adjust * v^1.3))
    expect_equal(out$centre[k], centre, tolerance = 1e-12)
    expect_equal(out$q[k], exp(p$log_cpue_q[k] - centre), tolerance = 1e-12)
  }
})
