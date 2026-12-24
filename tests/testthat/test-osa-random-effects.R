# Composition residuals of fits with random effects: opal_osa() through
# RTMB::oneStepPredict(). Reference values are computed here, from the binomial,
# beta and beta-binomial distributions and by integration in base R.

dbetabinom <- function(y, n, a, b) {
  exp(lchoose(n, y) + lbeta(y + a, n - y + b) - lbeta(a, b))
}

# Probability below and up to each bin's count (equal for the Dirichlet), given
# the bins before it. `p` sums to 1, `theta` is the total concentration.
exact_range <- function(observed, p, family, theta = NULL) {
  k <- length(p)
  if (family == 1L) observed <- floor(observed + 0.5)
  t(vapply(seq_len(k - 1L), function(i) {
    left <- sum(observed[i:k])
    after <- sum(p[(i + 1):k])
    if (family == 2L) {
      return(rep(pbeta(observed[i] / left, theta * p[i], theta * after), 2))
    }
    if (left == 0) return(c(NA_real_, NA_real_))
    mass <- if (family == 1L) dbinom(0:left, left, p[i] / (p[i] + after)) else
      dbetabinom(0:left, left, theta * p[i], theta * after)
    c(sum(mass[0:left < observed[i]]), sum(mass[0:left <= observed[i]]))
  }, numeric(2)))
}

# A small model with length and weight samples of very different sizes, drawn
# from its own predictions. The last bin of fishery 1 is almost empty, as in most
# real samples; before the fix, the sum over larger counts ended after as many
# fish as the last bin held. Fishery 2 has fewer bins and a well-filled last one.
osa_sizes <- c(4, 60, 20, 35)
osa_random_object <- function(family, sizes = osa_sizes, sd = 1e-4,
                              fractional = FALSE, change = identity) {
  x <- small_opal_object(TRUE)
  data <- x$data
  data$n_wt <- 15L
  data$wf_rebin_matrix <- diag(15L)
  parameters <- x$parameters
  parameters$log_sigma_r <- log(sd)
  parameters$log_L1 <- log(26)
  parameters$log_L2 <- log(38)
  parameters$log_CV2 <- log(0.1)
  parameters$par_sel[, 1] <- c(28, 30)
  parameters$log_lf_tau[] <- parameters$log_wf_tau[] <- if (family == 2L) 0 else log(30)
  bins <- c(15L, 15L, 10L, 10L)
  build <- function(samples) {
    d <- data
    for (type in c("lf", "wf")) {
      y <- unlist(samples[[type]])
      fields <- list(switch = family, n_f = c(2L, 2L), fishery_f = 1:2,
        year_fi = list(1:2, 1:2), n_fi = list(sizes[1:2], sizes[3:4]),
        minbin = c(1L, 1L), maxbin = c(15L, 10L), obs_flat = y,
        obs_ints = as.integer(y), obs_prop = y)
      # 2.5 becomes 3 here and 2 with round().
      if (fractional) fields$obs_flat <- ifelse(y == 3, 2.5,
        y + ifelse(y > 0, c(-0.4, 0.3, 0.1, -0.2), 0.2))
      names(fields) <- paste0(type, "_", names(fields))
      d[names(fields)] <- fields
      d[[paste0("n_", type)]] <- 4L
    }
    opal_build(opal_update(x, data = change(d), parameters = parameters))
  }
  first <- lapply(seq_along(sizes), function(i) {
    if (family == 2L) rep(1 / bins[i], bins[i]) else c(sizes[i], numeric(bins[i] - 1L))
  })
  report <- opal_rtmb(build(list(lf = first, wf = first)))$report()
  samples <- lapply(list(lf = report$lf_pred_row, wf = report$wf_pred_row), function(predicted) {
    lapply(seq_along(sizes), function(i) {
      p <- predicted[[i]]
      if (family == 2L) {
        q <- rgamma(bins[i], sizes[i] * p) + 1e-9
        return(q / sum(q))
      }
      if (family == 3L) p <- rgamma(bins[i], 30 * p)
      as.numeric(rmultinom(1, sizes[i], p))
    })
  })
  x <- build(samples)
  o <- opal_rtmb(x)
  opal_attach_fit(x, list(par = o$par, objective = o$fn(o$par), convergence = 0L),
                  check = FALSE)
}

osa_table <- function(x, ...) {
  result <- suppressMessages(opal_derived(opal_osa(x, ...), "osa"))$residuals
  result[result$type != "cpue", ]
}

# Largest distance of the residuals' probabilities from the exact range.
outside_exact <- function(r, sizes = osa_sizes) {
  family <- match(r$family[1], c("multinomial", "Dirichlet", "Dirichlet-multinomial"))
  samples <- split(r, paste(r$type, r$row))
  max(vapply(samples, function(z) {
    if (!any(z$include)) return(0)
    theta <- if (family == 2L) sizes[z$row[1]] else 30
    range <- exact_range(z$observed, z$predicted, family, theta)
    use <- z$include[-nrow(z)]
    # Every bin with fish left has a residual.
    if (!identical(use, !is.na(range[, 1]))) return(Inf)
    u <- pnorm(z$residual[-nrow(z)][use])
    max(range[use, 1] - u, u - range[use, 2])
  }, numeric(1)))
}

# Log indices with errors `sd` and means log(exp(b u) + 1), or `curve(u)`, with
# u ~ N(0, su).
index_toy <- function(y, sd, su, b, curve = function(u) log(exp(b * u) + 1)) {
  cpue_log_obs <- y
  object <- RTMB::MakeADFun(function(parameters) {
    cpue_log_obs <- RTMB::OBS(cpue_log_obs)
    mean <- curve(parameters$u) + opal:::.opal_osa_scale$index_shift
    -sum(RTMB::dnorm(cpue_log_obs, mean, sd, log = TRUE)) -
      RTMB::dnorm(parameters$u, 0, su, log = TRUE)
  }, list(u = 0), random = "u", silent = TRUE)
  object$fn()
  suppressWarnings(opal:::.opal_osa_index(object, seq_along(y)))
}

# A model of a few samples (rows of `x`) without opal's dynamics. Bin j has
# probability proportional to exp(eta[j] + u * j / k), with one normal random
# effect u. `lambda` is the weight of the samples in the likelihood.
toy_osa <- function(x, family, theta, sd, eta, reason = FALSE, lambda = 1) {
  k <- ncol(x)
  observed <- as.vector(t(x))
  model <- function(parameters) {
    observed <- RTMB::OBS(observed)
    value <- -sum(RTMB::dnorm(parameters$u, 0, sd, log = TRUE))
    for (i in seq_len(nrow(x))) {
      p <- exp(eta + parameters$u * seq_len(k) / k)
      p <- p / sum(p)
      y <- observed[(i - 1L) * k + seq_len(k)]
      value <- value - lambda * switch(family,
        opal:::.opal_dmultinom(y, prob = p, log = TRUE, size = sum(x[i, ])),
        opal:::.opal_ddirichlet(y, alpha = theta * p, log = TRUE),
        opal:::.opal_ddirmult(y, size = sum(x[i, ]), alpha = theta * p, log = TRUE))
    }
    value + 0 * parameters$fixed
  }
  object <- RTMB::MakeADFun(model, list(fixed = 0, u = 0),
                            random = "u", silent = TRUE)
  object$fn()
  rows <- lapply(seq_len(nrow(x)), function(i) {
    list(family = family, include = TRUE, observed = x[i, ],
         predicted = exp(eta), concentration = theta, lambda = lambda,
         observation_index = (i - 1L) * k + seq_len(k))
  })
  # Bins with nothing left, and the last one, have no residual.
  left <- t(apply(x, 1, function(v) rev(cumsum(rev(v)))))
  subset <- which(as.vector(t(left > 0 & col(x) < k)))
  result <- opal:::.opal_osa_composition(object, "observed", rows, subset)
  if (reason) result else result$residual
}

# The same residuals' ranges by integration over a grid of the random effect of
# the group, in base R.
toy_exact <- function(x, family, theta, sd, eta, grid = 4001) {
  k <- ncol(x)
  u <- seq(-9, 9, length.out = grid) * sd
  weight <- dnorm(u, 0, sd)
  p <- outer(seq_len(k), u, function(j, u) exp(eta[j] + u * j / k))
  p <- t(p) / colSums(p)
  out <- NULL
  for (i in seq_len(nrow(x))) for (j in seq_len(k - 1L)) {
    left <- sum(x[i, j:k])
    after <- rowSums(p[, (j + 1):k, drop = FALSE])
    if (left <= 0) next
    if (family == 2L) {
      share <- x[i, j] / left
      upto <- below <- pbeta(share, theta * p[, j], theta * after)
      mass <- dbeta(share, theta * p[, j], theta * after)
    } else {
      cdf <- function(q) {
        if (q < 0) return(0 * u)
        if (family == 1L) return(pbinom(q, left, p[, j] / (p[, j] + after)))
        total <- 0
        for (y in 0:q) total <- total + dbetabinom(y, left, theta * p[, j], theta * after)
        total
      }
      upto <- cdf(x[i, j])
      below <- cdf(x[i, j] - 1)
      mass <- upto - below
    }
    out <- rbind(out, c(sum(weight * below), sum(weight * upto)) / sum(weight))
    # The next bins are given this one.
    weight <- weight * mass
    weight <- weight / sum(weight)
  }
  out
}

test_that("with random effects of almost no variance the residuals have the exact distribution", {
  for (family in 1:3) {
    set.seed(10 + family)
    r <- osa_table(osa_random_object(family))
    expect_lt(outside_exact(r), 1e-4, label = paste("family", family))
    expect_identical(any(r$reason == "exhausted counts"), family != 2L)
  }
})

test_that("samples left out do not disturb the other samples", {
  for (family in 1:3) {
    set.seed(20 + family)
    r <- osa_table(osa_random_object(family, change = function(d) {
      d$lambdas <- list(lf = c(0, 1))
      d$wf_n_fi[[1]][1] <- 0
      d
    }))
    expect_lt(outside_exact(r), 1e-4, label = paste("family", family))
    expect_setequal(r$row[r$type == "lf" & r$include], 3:4)
    expect_setequal(r$row[r$type == "wf" & r$include], 2:4)
  }
})

test_that("fractional multinomial counts are rounded, as for fixed-effect fits", {
  set.seed(31)
  x <- osa_random_object(1L, fractional = TRUE)
  expect_message(opal_osa(x), "Fractional multinomial counts are rounded")
  expect_true(2.5 %in% x$data$lf_obs_flat && 2.5 %in% x$data$wf_obs_flat)
  r <- osa_table(x)
  expect_lt(outside_exact(r), 1e-4)
  # The table shows the data, not the rounded counts.
  expect_identical(r$observed[r$type == "lf"], x$data$lf_obs_flat)
  set.seed(31)
  whole <- osa_table(osa_random_object(1L))
  expect_equal(r$residual, whole$residual, tolerance = 1e-4)
})

test_that("large samples and outliers keep exact residuals", {
  sizes <- c(3, 400, 150, 1)
  for (family in c(1L, 3L)) {
    set.seed(40 + family)
    r <- osa_table(osa_random_object(family, sizes = sizes))
    expect_lt(outside_exact(r, sizes), 1e-4, label = paste("family", family))
  }
  # Six fish where almost none is expected, and a share far above its mean.
  x <- function(family, sample) {
    toy_osa(matrix(sample, 1), family, theta = 50, sd = 1e-4,
            eta = log(c(0.005, 0.395, 0.6)))
  }
  p <- c(0.005, 0.395, 0.6)
  z <- x(1L, c(6, 10, 34))[1]
  range <- pbinom(c(6, 5), 50, 0.005, lower.tail = FALSE)
  expect_true(z > qnorm(range[2], lower.tail = FALSE) - 1e-3 &&
                z < qnorm(range[1], lower.tail = FALSE) + 1e-3)
  z <- x(2L, c(0.2, 0.3, 0.5))[1]
  expect_gt(z, 4.5)
  expect_equal(z, qnorm(pbeta(0.2, 0.25, 49.75, lower.tail = FALSE), lower.tail = FALSE),
               tolerance = 1e-3)
})

test_that("extreme outliers have exact residuals too, or say that they are out of reach", {
  p <- c(0.01, 0.4, 0.59)
  z <- function(sample, family, theta) {
    toy_osa(matrix(sample, 1), family, theta, sd = 1e-6, eta = log(p))[1]
  }
  tail <- function(logp) -qnorm(logp, log.p = TRUE)
  for (y in c(25, 120)) {
    exact <- tail(pbinom(c(y - 1, y), y + 300, 0.01, lower.tail = FALSE, log.p = TRUE))
    value <- z(c(y, 150, 150), 1L, 50)
    expect_true(value > exact[1] - 1e-4 && value < exact[2] + 1e-4, label = paste("count", y))
  }
  # None of 1000 fish where 400 are expected: less than -20.
  value <- toy_osa(matrix(c(0, 999, 1), 1), 1L, 50, sd = 1e-6, eta = log(c(0.4, 0.3, 0.3)))[1]
  expect_lt(value, qnorm(1000 * log(0.6), log.p = TRUE) + 1e-4)
  expect_gt(value, qnorm(1000 * log(0.6), log.p = TRUE) - 3)
  exact <- tail(pbeta(0.2, 10, 990, lower.tail = FALSE, log.p = TRUE))
  expect_equal(z(c(0.2, 0.4, 0.4), 2L, 1000), exact, tolerance = 1e-4)
  # Out of reach: blank, with the side. A failure of the calculation is no outlier.
  reach <- opal:::.opal_osa_reach
  pred <- data.frame(nll = c(reach + 5, reach + 5, 1, NaN),
                     nlcdf.lower = c(0, reach + 5, 1, NaN),
                     nlcdf.upper = c(reach + 5, 0, 1, NaN), residual = c(Inf, -Inf, 0, NaN))
  result <- opal:::.opal_osa_residual(pred, reach = reach)
  expect_identical(is.na(result$residual), c(TRUE, TRUE, FALSE, TRUE))
  expect_match(result$reason[1], "extreme outlier.*far above")
  expect_match(result$reason[2], "extreme outlier.*far below")
  expect_identical(result$reason[3:4], c("", "non-finite residual"))
})

test_that("a residual near 7 needs the walk to go on far below the observation", {
  # The walk may stop only where nothing is left to add.
  for (y in c(22, 24)) {
    value <- toy_osa(matrix(c(y, 150, 150), 1), 1L, 50, 1e-6, log(c(0.01, 0.4, 0.59)))[1]
    exact <- -qnorm(pbinom(c(y - 1, y), y + 300, 0.01, lower.tail = FALSE, log.p = TRUE),
                    log.p = TRUE)
    expect_true(value > exact[1] - 1e-4 && value < exact[2] + 1e-4, label = paste("count", y))
  }
})

test_that("a Dirichlet bin with almost no expected share has its own reason", {
  z <- function(share, observed) {
    suppressWarnings(toy_osa(matrix(observed, 1), 2L, 1, 1e-6, log(share), reason = TRUE))
  }
  for (first in c(1e-6, 0.5)) {
    r <- z(c(1e-7, 0.4, 0.6), c(first, 0.2, 0.8 - first))
    expect_identical(is.na(r$residual), c(TRUE, FALSE))
    expect_match(r$reason[1], "expected share almost zero")
    expect_identical(r$reason[2], "")
    expect_equal(r$residual[2], qnorm(pbeta(0.2 / (1 - first), 0.4, 0.6)), tolerance = 1e-3)
  }
  # The same for all bins after it together.
  r <- z(c(0.4, 0.6, 1e-7), c(0.3, 0.7 - 1e-6, 1e-6))
  expect_identical(is.na(r$residual), c(FALSE, TRUE))
  expect_match(r$reason[2], "expected share almost zero")
})

test_that("the reason of a failed Dirichlet bin depends on its concentration", {
  local_mocked_bindings(.opal_osa_predict = function(obj, subset, ...) {
    nan <- rep(NaN, length(subset))
    data.frame(nll = nan, nlcdf.lower = nan, nlcdf.upper = nan, residual = nan)
  }, .package = "opal")
  for (a in 10^seq(-9, 2, by = 0.5)) {
    r <- toy_osa(matrix(c(0.2, 0.3, 0.5), 1), 2L, 1000, 1e-6, log(c(a, 400, 600 - a) / 1000),
                 reason = TRUE)
    empty <- c(a < 1e-3 * (1 - 1e-6), FALSE)
    expect_identical(startsWith(r$reason, "expected share almost zero"), empty)
    expect_identical(startsWith(r$reason, "could not be calculated"), !empty)
  }
})

# RTMB's result when the calculation failed for every observation it was asked for.
rtmb_all_failed <- function() {
  pred <- NaN
  pred$nlcdf.lower
}

test_that("a longer walk that fails leaves one blank residual, and other errors stop", {
  predict <- RTMB::oneStepPredict
  failure <- rtmb_all_failed
  local_mocked_bindings(oneStepPredict = function(obj, subset, ...) {
    if (length(subset) == 1L) return(failure())
    predict(obj, subset = subset, ...)
  }, .package = "RTMB")
  z <- function() {
    toy_osa(matrix(c(60, 150, 150), 1), 1L, 50, 1e-6, log(c(0.01, 0.4, 0.59)), reason = TRUE)
  }
  r <- z()
  expect_identical(r$reason, c("non-finite residual", ""))
  expect_identical(is.na(r$residual), c(TRUE, FALSE))
  failure <- function() stop("something else")
  expect_error(z(), "something else")
  expect_error(index_toy(log(2) + c(0, 5), 1, 1e-6, numeric(2)), "something else")
  expect_true(getOption("show.error.messages", TRUE))
})

test_that("a stream whose residuals all fail is blank with its reason, quietly", {
  # Really failing: one Dirichlet sample of two bins, one with no expected share.
  output <- capture.output(type = "message", {
    r <- toy_osa(matrix(c(0.3, 0.7), 1), 2L, 1, 1e-6, log(c(1e-7, 1)), reason = TRUE)
  })
  expect_identical(output, character())
  expect_identical(r$residual, NA_real_)
  expect_match(r$reason, "expected share almost zero")
  # All streams of a fit, the index included.
  set.seed(72)
  for (family in 1:2) {
    x <- osa_random_object(family)
    local_mocked_bindings(oneStepPredict = function(...) rtmb_all_failed(), .package = "RTMB")
    warnings <- capture_warnings(r <- suppressMessages(opal_derived(opal_osa(x), "osa")))
    expect_match(warnings, "non-finite", all = FALSE)
    expect_false(any(r$residuals$include))
    expect_true("non-finite residual" %in% r$residuals$reason[r$residuals$type == "cpue"])
    expect_false(any(r$residuals$reason == ""))
  }
})

test_that("every count from 0 to the fish left has its exact residual", {
  # The ends of a residual's range: its random draw is 1 (lower) or 0 (upper).
  residual <- opal:::.opal_osa_residual
  draw <- 0
  local_mocked_bindings(.opal_osa_residual = function(pred, u = 0, ...) {
    residual(pred, u = draw, ...)
  }, .package = "opal")
  samples <- function(n) {
    x <- as.matrix(expand.grid(0:n, 0:n))
    x <- x[rowSums(x) <= n, , drop = FALSE]
    unname(cbind(x, n - rowSums(x)))
  }
  p <- c(0.15, 0.5, 0.35)
  # Equal sizes (one fish, or a bin with all), unequal sizes, large samples.
  cases <- c(lapply(c(1, 2, 5), samples), list(do.call(rbind, lapply(1:4, samples)),
    matrix(c(1, 0, 0), 1), rbind(c(40, 0, 0), c(0, 40, 0), c(0, 0, 40))))
  for (family in c(1L, 3L)) for (theta in if (family == 1L) 1 else c(0.5, 20)) for (x in cases) {
    exact <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
      do.call(rbind, lapply(1:2, function(k) {
        n <- sum(x[i, k:3])
        if (n == 0) return(NULL)
        a <- p[k]
        b <- sum(p[(k + 1):3])
        q <- if (family == 1L) dbinom(0:n, n, a / (a + b)) else
          exp(lchoose(n, 0:n) + lbeta(0:n + theta * a, n - 0:n + theta * b) -
                lbeta(theta * a, theta * b))
        c(sum(q[0:n < x[i, k]]), sum(q[0:n <= x[i, k]]))
      }))
    }))
    label <- paste("family", family, "theta", theta, "largest", max(x))
    for (end in 1:2) {
      draw <- 2 - end
      z <- suppressWarnings(toy_osa(x, family, theta, 1e-6, log(p), reason = TRUE))$residual
      open <- if (end == 1L) exact[, 1] == 0 else exact[, 2] > 1 - 1e-12
      expect_identical(is.na(z[!open]), rep(FALSE, sum(!open)), label = label)
      expect_lt(max(0, abs(pnorm(z) - exact[, end])[!open]), 1e-6, label = label)
    }
  }
})

# The ends of the residuals' ranges by opal_osa()'s method, as probabilities:
# the random draw is 1 (lower) or 0 (upper).
toy_ends <- function(...) {
  residual <- opal:::.opal_osa_residual
  draw <- 0
  local_mocked_bindings(.opal_osa_residual = function(pred, u = 0, ...) {
    residual(pred, u = draw, ...)
  }, .package = "opal")
  upper <- pnorm(toy_osa(...))
  draw <- 1
  # Nothing is below count 0. The draw of 1 leaves rounding errors there.
  lower <- suppressWarnings(toy_osa(...))
  cbind(ifelse(is.na(lower), 0, pnorm(lower)), upper)
}

expect_exact_ends <- function(x, theta, p) {
  p <- p / sum(p)
  exact <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) exact_range(x[i, ], p, 3L, theta)))
  exact <- exact[!is.na(exact[, 1]), , drop = FALSE]
  value <- toy_ends(x, 3L, theta, 1e-6, log(p))
  expect_lt(max(abs(value - exact)), 1e-6,
            label = paste("theta", theta, "shares", toString(signif(p, 2)), "fish", sum(x[1, ])))
}

test_that("fish in bins where the model expects none leave exact residuals", {
  # With almost no expected share in a bin and in all after it, the bin's count is
  # 0 or everything left. A walk that stopped between the two gave an
  # ordinary-looking residual from the whole normal distribution.
  for (share in c(1e-6, 1e-8, 1e-10, 1e-15)) for (theta in c(0.01, 0.5, 1, 30)) {
    expect_exact_ends(rbind(c(3, 0, 30), c(3, 30, 0), c(3, 14, 16)), theta, c(1, share, share))
  }
  # Unequal ones, empty bins further left, and many fish.
  expect_exact_ends(rbind(c(3, 0, 30), c(3, 30, 0)), 1, c(1, 1e-10, 1e-13))
  expect_exact_ends(rbind(c(0, 0, 9, 3), c(0, 20, 9, 3), c(9, 0, 0, 1)), 1,
                    c(1e-12, 1e-12, 0.4, 0.6))
  expect_exact_ends(rbind(c(3, 0, 397)), 1, c(1, 1e-10, 1e-10))
})

test_that("fish in empty bins leave exact residuals with a lambda other than 1", {
  # The probabilities are those of the density to the power lambda, scaled to sum
  # to 1. The gap between count 0 and everything left is lambda times as deep.
  x <- c(3, 0, 30)
  p <- c(1, 1e-8, 1e-8) / (1 + 2e-8)
  for (lambda in c(0.5, 4)) {
    exact <- t(vapply(1:2, function(k) {
      n <- sum(x[k:3])
      q <- lambda * (lchoose(n, 0:n) + lbeta(0:n + p[k], n - 0:n + sum(p[(k + 1):3])))
      q <- exp(q - max(q)) / sum(exp(q - max(q)))
      c(sum(q[0:n < x[k]]), sum(q[0:n <= x[k]]))
    }, numeric(2)))
    value <- toy_ends(matrix(x, 1), 3L, 1, 1e-6, log(p), lambda = lambda)
    expect_lt(max(abs(value - exact)), 1e-6, label = paste("lambda", lambda))
  }
})

test_that("the same for every place and number of empty bins", {
  skip_if_not(identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true"), "Extended tests only.")
  shares <- c(0.3, 0.1, 0.4, 0.05, 0.15)
  empty <- unlist(lapply(1:4, function(m) combn(5, m, simplify = FALSE)), recursive = FALSE)
  for (n in c(4, 30)) {
    pairs <- combn(5, 2)
    x <- rbind(diag(n, 5), t(apply(pairs, 2, function(k) replace(numeric(5), k, c(n - 1, 1)))))
    for (bins in empty) for (add in c(1e-8, 1e-12)) for (theta in c(0.01, 1, 100)) {
      expect_exact_ends(x[seq(1 + length(bins) %% 2, nrow(x), by = 2), ], theta,
                        replace(shares, bins, 0) + add)
    }
  }
})

test_that("opal_osa() is right where a fit's sample has fish the model does not expect", {
  set.seed(5)
  sample <- c(0, 0, 3, numeric(10), 0, 57)
  x <- osa_random_object(3L, change = function(d) {
    # Bins 14 and 15 lie far above the largest fish.
    d$len_upper[13:15] <- c(200, 300, 400)
    d$len_lower[14:15] <- c(200, 300)
    d$len_mid <- (d$len_lower + d$len_upper) / 2
    d$lf_addtocomp <- 1e-12
    if (length(d$lf_obs_ints)) {
      d$lf_obs_ints[16:30] <- as.integer(sample)
      d$lf_obs_flat[16:30] <- sample
    }
    d
  })
  for (seed in 1:4) {
    r <- osa_table(x, seed = seed)
    if (seed == 1) {
      own <- r[r$type == "lf" & r$row == 2, ]
      expect_identical(own$observed, sample)
      expect_lt(max(own$predicted[14:15]), 1e-11)
    }
    expect_lt(outside_exact(r[r$type == "lf", ]), 1e-3)
  }
})

test_that("Dirichlet shares near 0 and 1 have exact residuals", {
  for (theta in c(0.5, 20)) for (first in c(1e-8, 1e-3, 0.5, 0.999, 1 - 1e-8)) {
    x <- c(first, c(0.4, 0.6) * (1 - first))
    r <- toy_osa(matrix(x, 1), 2L, theta, 1e-6, log(c(0.15, 0.5, 0.35)), reason = TRUE)
    tail <- function(share, a, b) {
      up <- pbeta(1 - share, b * theta, a * theta, log.p = TRUE)
      low <- pbeta(share, a * theta, b * theta, log.p = TRUE)
      if (low < up) qnorm(low, log.p = TRUE) else -qnorm(up, log.p = TRUE)
    }
    exact <- c(tail(first, 0.15, 0.85), tail(0.4, 0.5, 0.35))
    ok <- !is.na(r$residual)
    expect_true(all(ok | abs(exact) > 7))
    expect_true(all(startsWith(r$reason[!ok], "could not be calculated")))
    expect_equal(r$residual[ok], exact[ok], tolerance = 1e-4, label = paste(theta, first))
  }
})

test_that("a blank Dirichlet residual is not called an extreme outlier", {
  p <- c(0.5, 0.25, 0.25)
  for (side in c(-1, 1)) {
    share <- plogis(side * 1.6)
    r <- toy_osa(matrix(c(share, c(0.5, 0.5) * (1 - share)), 1), 2L, 200, 1e-6, log(p),
                 reason = TRUE)
    expect_identical(is.na(r$residual), c(TRUE, FALSE))
    expect_match(r$reason[1], "^could not be calculated: an extreme outlier, or a failure")
  }
  # An ordinary residual (exact: -0.03) that RTMB cannot integrate.
  x <- rbind(c(330, 780, 890), c(230, 750, 1020)) / 2000
  r <- toy_osa(x, 2L, 2000, 6, log(c(0.3, 0.4, 0.3)), reason = TRUE)
  blank <- is.na(r$residual)
  expect_true(all(startsWith(r$reason[blank], "could not be calculated")))
  # The table, its summary and the warning of a fit.
  set.seed(73)
  x <- osa_random_object(2L)
  predict <- RTMB::oneStepPredict
  local_mocked_bindings(oneStepPredict = function(obj, observation.name, ...) {
    pred <- predict(obj, observation.name = observation.name, ...)
    if (observation.name == "lf_obs_prop") pred[2, ] <- NaN
    pred
  }, .package = "RTMB")
  warnings <- capture_warnings(result <- opal_derived(opal_osa(x), "osa"))
  expect_match(warnings, "1 Dirichlet OSA residual could not be calculated", all = FALSE)
  expect_no_match(warnings, "non-finite|is an extreme outlier")
  r <- result$residuals
  expect_identical(sum(startsWith(r$reason, "could not be calculated")), 1L)
  expect_identical(sum(result$summary$failures), 1L)
  expect_identical(sum(result$summary$n), sum(r$include))
})

test_that("an outlier out of reach is named in the table and the warning", {
  set.seed(71)
  x <- osa_random_object(1L)
  local_mocked_bindings(oneStepPredict = function(obj, observation.name, subset, ...) {
    n <- length(subset)
    pred <- data.frame(nll = rep(0, n), nlcdf.lower = 0, nlcdf.upper = 0, residual = 0)
    if (observation.name == "lf_obs_flat") pred$nll[1] <- 1000
    pred
  }, .package = "RTMB")
  expect_warning(result <- opal_derived(opal_osa(x), "osa"), "extreme outlier")
  r <- result$residuals
  row <- which(r$type == "lf")[1]
  expect_match(r$reason[row], "extreme outlier")
  expect_false(r$include[row])
  expect_identical(sum(result$summary$failures), 0L)
})

test_that("with a real random effect the residuals agree with integration", {
  eta <- log(c(0.1, 0.3, 0.35, 0.2, 0.05))
  counts <- rbind(c(1, 5, 16, 14, 4), c(0, 12, 20, 0, 0), c(9, 31, 60, 41, 9))
  shares <- (counts + 1) / rowSums(counts + 1)
  for (family in 1:3) {
    x <- if (family == 2L) shares else counts
    exact <- toy_exact(x, family, theta = 40, sd = 0.8, eta = eta)
    u <- pnorm(toy_osa(x, family, theta = 40, sd = 0.8, eta = eta))
    expect_length(u, nrow(exact))
    # RTMB integrates with the Laplace approximation, hence the tolerance.
    expect_lt(max(exact[, 1] - u, u - exact[, 2]), 0.001, label = paste("family", family))
    # The random effect matters: without it the residuals would be elsewhere.
    fixed <- toy_exact(x, family, theta = 40, sd = 1e-6, eta = eta)
    expect_gt(max(fixed[, 1] - u, u - fixed[, 2]), 0.05)
  }
})

test_that("large samples with a strong random effect have the right residuals", {
  # The random effect moves the logits of neighbouring bins by SD 1 or 2, and
  # 2000 fish, or a concentration of 2000, say what it was. The last sample
  # contradicts the first. The ends of a residual's range are compared.
  residual <- opal:::.opal_osa_residual
  draw <- 0
  local_mocked_bindings(.opal_osa_residual = function(pred, u = 0, ...) {
    residual(pred, u = u * 0 + draw, ...)
  }, .package = "opal")
  eta <- log(c(0.3, 0.4, 0.3))
  counts <- rbind(c(330, 780, 890), c(200, 700, 1100))
  for (family in 1:3) for (sd in c(3, 6)) {
    x <- if (family == 2L) counts / 2000 else counts
    label <- paste("family", family, "sd", sd)
    exact <- toy_exact(x, family, 2000, sd, eta, grid = 3001)
    # A finer grid changes nothing.
    if (sd == 6) {
      expect_equal(toy_exact(x, family, 2000, sd, eta, grid = 6001), exact, tolerance = 1e-9,
                   label = label)
    }
    exact <- qnorm(exact)
    for (end in if (family == 2L) 2 else 1:2) {
      draw <- if (family == 2L) 0 else 2 - end
      error <- toy_osa(x, family, 2000, sd, eta) - exact[, end]
      # RTMB's Laplace approximation: the first bin, where the random effect is
      # not known yet, is the least exact. The help states these sizes.
      expect_lt(max(abs(error)), if (sd == 3) 0.005 else 0.015, label = label)
      expect_lt(max(abs(error[-1])), 0.001, label = label)
    }
    expect_lt(min(exact[, 2]), -5)
  }
})

test_that("residuals of simulated data have mean 0 and SD 1", {
  eta <- log(c(0.05, 0.3, 0.4, 0.2, 0.05))
  k <- length(eta)
  for (family in 1:3) {
    set.seed(50 + family)
    # Each set has a random effect of its own, and three samples.
    z <- unlist(lapply(1:40, function(set) {
      p <- exp(eta + rnorm(1, 0, 0.8) * seq_len(k) / k)
      x <- t(vapply(c(8, 25, 60), function(size) {
        q <- if (family == 1L) p else rgamma(k, 40 * p / sum(p))
        if (family == 2L) q / sum(q) else as.numeric(rmultinom(1, size, q))
      }, numeric(k)))
      toy_osa(x, family, theta = 40, sd = 0.8, eta = eta)
    }))
    n <- length(z)
    expect_true(all(is.finite(z)))
    # Within 3.5 standard errors.
    expect_lt(abs(mean(z)) * sqrt(n), 3.5, label = paste("family", family))
    expect_lt(abs(sd(z) - 1) * sqrt(2 * n), 3.5, label = paste("family", family))
    expect_gt(ks.test(z, "pnorm")$p.value, 1e-3, label = paste("family", family))
  }
})

test_that("the probabilities of the possible counts sum to 1, and others are 0", {
  p <- c(0.2, 0.3, 0.5)
  observed <- c(4, 3, 5)
  osa <- methods::getClass("osa", where = asNamespace("RTMB"))
  density <- function(family, bin) {
    model <- function(parameters) {
      x <- methods::new(osa, x = parameters$x, keep = cbind(parameters$keep))
      attr(x@keep, "ord") <- 0:2
      if (family == 1L) opal:::.opal_dmultinom(x, p, log = TRUE, size = 12) else
        opal:::.opal_ddirmult(x, 12, 5 * p, log = TRUE)
    }
    start <- list(x = observed, keep = as.numeric(1:3 == bin))
    tape <- RTMB::MakeADFun(model, start, silent = TRUE)
    left <- sum(observed[bin:3])
    value <- vapply(0:20, function(y) {
      tape$fn(c(replace(observed, bin, y), start$keep))
    }, numeric(1))
    expect_true(all(is.finite(value)))
    expect_true(all(exp(value[0:20 > left]) == 0))
    expect_equal(sum(exp(value)), 1, tolerance = 1e-12)
  }
  for (family in c(1L, 3L)) for (bin in 1:2) density(family, bin)
})

test_that("the densities take the bins in RTMB's order, and only its generic method", {
  osa <- methods::getClass("osa", where = asNamespace("RTMB"))
  p <- c(0.2, 0.3, 0.5)
  value <- function(density, x, columns = 1L, ...) {
    x <- methods::new(osa, x = x, keep = matrix(1, 3, columns))
    # Bin 2 first, then bin 1, then bin 3.
    attr(x@keep, "ord") <- c(1, 0, 2)
    density(x, ...)
  }
  x <- c(4, 3, 5)
  expect_equal(value(opal:::.opal_dmultinom, x, prob = p, log = TRUE, size = 12),
    dbinom(3, 12, 0.3, log = TRUE) + dbinom(4, 9, 0.2 / 0.7, log = TRUE))
  # The product is the same in any order; the count above the fish left is not.
  expect_equal(value(opal:::.opal_dmultinom, c(4, 9, 0), prob = p, log = TRUE, size = 12),
    dbinom(9, 12, 0.3, log = TRUE) - 1e6)
  expect_equal(value(opal:::.opal_ddirmult, c(4, 9, 0), size = 12, alpha = 5 * p, log = TRUE),
    lchoose(12, 9) + lbeta(9 + 1.5, 3 + 3.5) - lbeta(1.5, 3.5) - 1e6)
  local({
    scale <- opal:::.opal_osa_scale
    scale$logit <- TRUE
    on.exit(scale$logit <- FALSE)
    logit <- c(0.3, -1.2, 0)
    beta <- function(l, a, b) dbeta(plogis(l), a, b, log = TRUE) + dlogis(l, log = TRUE)
    expect_equal(value(opal:::.opal_ddirichlet, logit, alpha = 5 * p, log = TRUE),
      beta(-1.2, 1.5, 3.5) + beta(0.3, 1, 2.5))
    expect_error(value(opal:::.opal_ddirichlet, logit, alpha = p), "log densities")
    expect_error(value(opal:::.opal_ddirichlet, logit, 3L, alpha = p, log = TRUE),
                 "oneStepGeneric")
  })
})

test_that("fits, reports and simulations keep the ordinary densities", {
  p <- c(0.2, 0.3, 0.5)
  counts <- c(2.25, 3.5, 4.25)
  expect_identical(opal:::.opal_dmultinom(counts, p, size = 10), opal:::.opal_dmultinom(counts, p))
  shares <- c(0.1, 0.3, 0.6)
  expect_identical(opal:::.opal_ddirichlet(shares, 9 * p, log = TRUE),
                   RTMBdist::ddirichlet(shares, 9 * p, log = TRUE))
  # Computing residuals leaves no trace for other users of the density.
  set.seed(61)
  invisible(osa_table(osa_random_object(2L)))
  expect_false(opal:::.opal_osa_scale$logit)
})

test_that("index residuals of outliers are exact, or blank with the reason", {
  z <- c(-10, -6, -4, -3, -2, 0, 1, 3, 5, 8)
  mean <- log(2)
  for (sd in c(0.05, 0.3, 1)) {
    result <- index_toy(mean + sd * z, sd, 1e-6, 0 * z)
    expect_equal(result$residual, z, tolerance = 1e-4, label = paste("sd", sd))
    expect_identical(unique(result$reason), "")
  }
  far <- index_toy(mean + c(0, 60), 1, 1e-6, numeric(2))
  expect_identical(is.na(far$residual), c(FALSE, TRUE))
  expect_match(far$reason[2], "extreme outlier.*far above")
  expect_identical(opal:::.opal_osa_scale$index_shift, 0)
})

test_that("walks of every length are compared until the index residual is right", {
  # A stand-in for RTMB, exact for a standard normal observation z: the
  # integrals end where the log density has changed by `ytol`.
  z <- 0
  difference <- function(a, b) a + log1p(-exp(pmin(b - a, 0)))
  local_mocked_bindings(.opal_osa_predict = function(obj, subset, ytol = 10, ...) {
    outer <- sqrt(z^2 + 2 * ytol)
    inner <- if (z^2 / 2 > ytol) sqrt(z^2 - 2 * ytol) else -outer
    bulk <- if (inner > 0) {
      difference(pnorm(-inner, log.p = TRUE), pnorm(-abs(z), log.p = TRUE))
    } else {
      log(pnorm(abs(z)) - pnorm(inner))
    }
    tail <- difference(pnorm(-abs(z), log.p = TRUE), pnorm(-outer, log.p = TRUE))
    pred <- data.frame(nll = z^2 / 2 + log(2 * pi) / 2, nlcdf.lower = -bulk, nlcdf.upper = -tail,
                       residual = NA)
    if (z < 0) pred[c("nlcdf.lower", "nlcdf.upper")] <- pred[c("nlcdf.upper", "nlcdf.lower")]
    pred$residual <- opal:::.opal_osa_residual(pred)$residual
    pred
  }, .package = "opal")
  object <- list(env = new.env())
  object$env$obs <- list(cpue_log_obs = 0)
  size <- c(seq(0, 45, by = 0.1), 60, 100, 1000)
  for (z in c(size, -size)) {
    r <- opal:::.opal_osa_index(object, 1L)
    if (abs(z) < 31) {
      expect_lt(abs(r$residual - z), 2e-3, label = paste("error at", z))
    } else if (abs(z) > 32) {
      expect_identical(r$residual, NA_real_, label = paste("residual at", z))
    }
    if (is.na(r$residual)) {
      expect_match(r$reason, paste("extreme outlier.*far", if (z > 0) "above" else "below"),
                   label = paste("reason at", z))
    }
  }
})

test_that("index residuals are right where the mean is curved in the random effect", {
  # The error is small next to the random effect, so the density bends sharply.
  # u ~ N(0, 1), and the curves increase: the residual of y is close to the u
  # that gives y.
  u <- seq(-30, 30, length.out = 200001)
  total <- function(v) max(v) + log(sum(exp(v - max(v))))
  check <- function(curve, at, sd, observed = curve(at)) for (k in seq_along(observed)) {
    y <- observed[k]
    tail <- vapply(c(TRUE, FALSE), function(lower) {
      total(dnorm(u, log = TRUE) + pnorm(y, curve(u), sd, lower.tail = lower, log.p = TRUE)) -
        total(dnorm(u, log = TRUE))
    }, numeric(1))
    exact <- if (tail[1] < tail[2]) qnorm(tail[1], log.p = TRUE) else -qnorm(tail[2], log.p = TRUE)
    r <- index_toy(y, sd, 1, curve = curve)
    expect_lt(abs(r$residual - exact), 0.02, label = paste("error at", y, "with sd", sd))
  }
  check(function(u) log(exp(u) + 1), c(-3, 2.2, 2.6, 3, 3.4, 4, 5, 6.6, 18), 0.02)
  # On the left, where the curve is flat: an exact residual of -12.
  check(function(u) log(exp(u) + 1), sd = 0.02, observed = -0.21034)
  check(function(u) log(exp(u) + 1), c(-3, 2.2, 4, 8), 0.1)
  # A walk far longer than needed misses the narrow part near the observation.
  check(function(u) exp(0.6 * u), c(3, 8), 0.05)
})

test_that("index residuals do not depend on where the log index lies", {
  # RTMB's integral of the mean fails near 0 without the shift.
  for (mean in c(-3, 0, 0.3)) for (z in c(-8, -4, 2.5, 8)) {
    r <- index_toy(mean + z * sqrt(1 + 0.05^2), 0.05, 1, curve = function(u) mean + u)
    expect_equal(r$residual, z, tolerance = 1e-4, label = paste("mean", mean, "exact", z))
  }
})

test_that("index residuals agree with integration over the random effect", {
  # Two indices with their own error and slope, one random effect. The first two
  # observations of each are ordinary, the third is an outlier on either side.
  b <- rep(c(1, 0.6), 3)
  sd <- rep(c(0.3, 0.1), 3)
  u <- seq(-9, 9, length.out = 40001) * 0.3
  total <- function(v) max(v) + log(sum(exp(v - max(v))))
  exact <- function(y) {
    weight <- dnorm(u, 0, 0.3, log = TRUE)
    vapply(seq_along(y), function(i) {
      mean <- log(exp(b[i] * u) + 1)
      tail <- function(lower) {
        total(weight + pnorm(y[i], mean, sd[i], lower.tail = lower, log.p = TRUE)) - total(weight)
      }
      z <- if (tail(TRUE) < tail(FALSE)) qnorm(tail(TRUE), log.p = TRUE) else
        -qnorm(tail(FALSE), log.p = TRUE)
      weight <<- weight + dnorm(y[i], mean, sd[i], log = TRUE)
      z
    }, numeric(1))
  }
  for (size in c(3, 4, 5, 6, 8)) for (side in c(-1, 1)) {
    y <- log(exp(b * 0.2) + 1) + sd * c(0.5, -1, 0.3, 0.8, side * size, -side * size)
    # The outliers' distance from their prediction is set to `size` exactly.
    for (k in 5:6) {
      target <- if (k == 5) side * size else -side * size
      y[k] <- uniroot(function(v) exact(replace(y, k, v))[k] - target,
                      y[k] + c(-1, 1), extendInt = "upX", tol = 1e-10)$root
    }
    expect_equal(exact(y)[5:6], c(side, -side) * size, tolerance = 1e-6)
    result <- index_toy(y, sd, 0.3, b)
    expect_identical(unique(result$reason), "")
    expect_lt(max(abs(result$residual - exact(y))), 5e-3, label = paste("size", side * size))
  }
})

test_that("an index residual whose calculation fails is blank, not an error or an outlier", {
  predict <- RTMB::oneStepPredict
  local_mocked_bindings(oneStepPredict = function(obj, subset, ...) {
    if (length(subset) == 1L) return(rtmb_all_failed())
    predict(obj, subset = subset, ...)
  }, .package = "RTMB")
  r <- index_toy(log(2) + c(0, 5), 1, 1e-6, numeric(2))
  expect_identical(r$reason, c("", "non-finite residual"))
  expect_identical(is.na(r$residual), c(FALSE, TRUE))
  r <- index_toy(log(2), 1, 1e-6, 0)
  expect_identical(r$reason, "non-finite residual")
})

test_that("index residuals are exact when the index error is small", {
  # One observation y ~ N(u, sd), u ~ N(0, 1): exact by hand. RTMB's method
  # "cdf" gives 0.7 for 0.5 with an error of 0.2, and 1.34 with 0.02. Residuals
  # above 2 are computed again; nothing may change there.
  z <- c(-6, -2.1, -2.01, -1.99, -1.9, -1, 0.5, 1, 1.9, 1.99, 2.01, 2.1, 6)
  for (sd in c(0.02, 0.2, 0.5)) {
    value <- vapply(z, function(z) {
      cpue_log_obs <- z * sqrt(1 + sd^2)
      object <- RTMB::MakeADFun(function(parameters) {
        cpue_log_obs <- RTMB::OBS(cpue_log_obs)
        -RTMB::dnorm(cpue_log_obs, parameters$u + opal:::.opal_osa_scale$index_shift, sd,
                     log = TRUE) - RTMB::dnorm(parameters$u, 0, 1, log = TRUE)
      }, list(u = 0), random = "u", silent = TRUE)
      object$fn()
      walk <- function(...) {
        opal:::.opal_osa_residual(opal:::.opal_osa_predict(object, 1L,
          observation.name = "cpue_log_obs", method = "oneStepGeneric", discrete = FALSE,
          seed = NULL, ...))$residual
      }
      c(walk(), walk(ytol = 30, ystep = 0.3, maxit = 2000),
        opal:::.opal_osa_index(object, 1L)$residual)
    }, numeric(3))
    expect_lt(max(abs(value[3, ] - z)), 2e-5, label = paste("sd", sd))
    # RTMB's default walk and the longer one, on both sides of the switch.
    near <- abs(z) < 3
    expect_lt(max(abs(value[1, near] - value[2, near])), 2e-5, label = paste("sd", sd))
  }
})

test_that("opal_osa() gives the index outlier of a random-effect fit its size", {
  x <- osa_random_object(1L)
  data <- x$data
  sigma <- opal_rtmb(x)$report()$cpue_sigma
  predicted <- opal_rtmb(x)$report()$cpue_pred
  z <- rep(c(0.5, -1), length.out = length(sigma))
  z[1] <- 6
  data$cpue_data$value <- predicted * exp(sigma * z)
  y <- opal_build(opal_update(x, data = data))
  o <- opal_rtmb(y)
  y <- opal_attach_fit(y, list(par = o$par, objective = o$fn(o$par), convergence = 0L),
                       check = FALSE)
  report <- opal_rtmb(y)$report()
  expected <- log(data$cpue_data$value / report$cpue_pred) / report$cpue_sigma
  r <- suppressMessages(opal_derived(opal_osa(y), "osa"))$residuals
  r <- r[r$type == "cpue", ]
  expect_true(all(r$include))
  expect_gt(max(abs(expected)), 4.5)
  # The random effects have next to no variance here.
  expect_equal(r$residual, expected, tolerance = 1e-3)
})
