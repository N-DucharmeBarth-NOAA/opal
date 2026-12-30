# Residuals of models with random effects in the new engine (#300; dev/ENGINE-SPEC.md R7):
# R/engine-predict.R. Small models with one random effect u, without the walk; the exact
# values are computed here, by integration over u in base R. Most cases are those of #393
# (test-osa-random-effects.R of opal 0.2.4).

# Samples (rows of `x`) whose bin j is expected in proportion to exp(eta[j] + u * j / K), with
# u ~ N(0, sd), or to numbers(u, i) in sample i. `failure(x, on)`, of the observations and their
# indicators, is 1 where the model is to fail and near 0 elsewhere. `start`: the random effect
# that the inner optimisations start from. `p` and `theta` are those before each bin.
predict_model <- function(x, distribution, theta, sd, eta, failure = NULL, start = 0,
                          numbers = function(u, i) exp(eta + u * seq_len(K) / K), years = NULL) {
  K <- ncol(x)
  n_sample <- nrow(x)
  distribution <- rep(distribution, length.out = n_sample)
  dirichlet <- distribution == "dirichlet"
  n <- ifelse(dirichlet, 1, rowSums(x))
  samples <- lapply(seq_len(n_sample), function(i) x[i, ])
  records <- data.frame(record = seq_len(n_sample), accumulator = seq_len(n_sample),
                        partition_set = 1L, n = n,
                        scheme = 1L, obs_start = K * (seq_len(n_sample) - 1L) + 1L,
                        obs_end = K * seq_len(n_sample), distribution = distribution,
                        constant = 0, constant_form = "proportions",
                        dispersion = ifelse(distribution == "multinomial", NA, 1L),
                        biology = 1L, lambda = 1, fleet = "f", type = "length",
                        year = seq_len(n_sample))
  records[c("cells", "log_norm")] <- .opal_composition_constants(samples, n, dirichlet)
  data <- .opal_residual_data(records, unlist(samples), years = years)
  inputs <- list(schemes = list(list(rebin = diag(K))), partition_sets = list(all = 1L), random = "u", map = list(),
                 composition_records = data$records, comp_obs = data$comp_obs)
  inputs$composition_records$logit <- .opal_logits(data$records, data$comp_obs)
  objective <- function(p, inputs) {
    comp_obs <- inputs$comp_obs
    comp_obs <- RTMB::OBS(comp_obs)
    y <- lapply(seq_len(n_sample), function(i) {
      y <- numbers(p$u, i)
      dim(y) <- c(K, 1L)
      y
    })
    walk <- list(compositions = y, biology = list(list(key = engine_key(diag(K)))))
    out <- sum(.opal_composition_terms(comp_obs, walk, list(log_lf_tau = log(theta)), inputs)) -
      RTMB::dnorm(p$u, 0, sd, log = TRUE) + p$fixed^2
    if (is.null(failure) || !inherits(comp_obs, "osa")) return(out)
    out + 1e-9 * sqrt(0.5 - failure(comp_obs@x, comp_obs@keep[, 1L]))
  }
  parameters <- list(u = start, fixed = 0)
  object <- RTMB::MakeADFun(function(p) objective(p, inputs), parameters, random = "u",
                            silent = TRUE)
  object <- .opal_observe_logits(object, inputs$composition_records)
  before <- .opal_given_before(
    inputs, objective, parameters, object$env$obs$comp_obs, data, function(parameters) {
      list(p = lapply(seq_len(n_sample), function(i) {
        y <- numbers(parameters$u, i)
        y / sum(y)
      }), theta = lapply(distribution, function(d) if (d != "multinomial") theta))
    })
  list(data = data, object = object, p = before$p, theta = before$theta)
}
predict_table <- function(m) {
  .opal_composition_residuals(m$data, m$p, m$theta,
                              .opal_predict_compositions(m$object, m$data, m$p, m$theta))
}
# The bins with a residual: the ends of their ranges, as probabilities, and the reasons.
predict_ends <- function(m) {
  k <- which(m$data$table$drawn)
  lost <- vapply(k, function(i) {
    s <- m$data$table$record[i]
    !is.null(m$theta[[s]]) && is.nan(m$theta[[s]][m$data$table$bin[i]])
  }, logical(1))
  q <- data.frame(below = rep(NaN, length(k)), at = NaN, above = NaN, reason = .opal_reason$mode)
  q[!lost, ] <- .opal_predict_compositions(m$object, m$data, m$p, m$theta)(k[!lost])
  logs <- as.matrix(q[1:3])
  probability <- exp(logs - apply(logs, 1, max))
  probability <- probability / rowSums(probability)
  data.frame(lower = probability[, 1], upper = probability[, 1] + probability[, 2],
             reason = q$reason, z = .opal_tail_residual(logs, 0.5))
}
# The exact ends, integrated over a grid of u.
predict_exact <- function(x, distribution, theta, sd, eta, grid = 4001,
                          numbers = function(u, i) exp(eta + u * seq_len(K) / K)) {
  K <- ncol(x)
  distributions <- rep(distribution, length.out = nrow(x))
  u <- seq(-9, 9, length.out = grid) * sd
  weight <- stats::dnorm(u, 0, sd)
  out <- NULL
  for (i in seq_len(nrow(x))) for (j in seq_len(K - 1L)) {
    p <- t(vapply(u, numbers, numeric(K), i = i))
    p <- p / rowSums(p)
    distribution <- distributions[i]
    left <- sum(x[i, j:K])
    if (left <= 0) next
    a <- p[, j]
    b <- rowSums(p[, (j + 1):K, drop = FALSE])
    if (distribution == "dirichlet") {
      upto <- below <- stats::pbeta(x[i, j] / left, theta * a, theta * b)
      mass <- stats::dbeta(x[i, j] / left, theta * a, theta * b)
    } else {
      prob <- function(y) {
        if (distribution == "multinomial") return(stats::dbinom(y, left, a / (a + b)))
        exp(lchoose(left, y) + lbeta(y + theta * a, left - y + theta * b) -
              lbeta(theta * a, theta * b))
      }
      below <- 0
      for (y in seq_len(x[i, j])) below <- below + prob(y - 1)
      mass <- prob(x[i, j])
      upto <- below + mass
    }
    out <- rbind(out, c(sum(weight * below), sum(weight * upto)) / sum(weight))
    weight <- weight * mass
    weight <- weight / sum(weight)
  }
  out
}
expect_predicted <- function(x, distribution, theta, sd, eta, tolerance, label = NULL) {
  q <- predict_ends(predict_model(x, distribution, theta, sd, eta))
  exact <- predict_exact(x, distribution, theta, sd, eta, if (sd < 0.01) 41 else 4001)
  label <- paste(distribution, "theta", theta, label)
  expect_identical(unique(q$reason), "", label = label)
  expect_lt(max(abs(as.matrix(q[1:2]) - exact)), tolerance, label = label)
}
families <- c("multinomial", "dirichlet", "dirichlet_multinomial")

# Log indices with errors `sd` and means `curve(u)` or log(exp(b u) + 1), u ~ N(0, su).
index_model <- function(y, sd, su, b, curve = function(u) log(exp(b * u) + 1), failure = NULL) {
  inputs <- list(index_records = data.frame(
    lambda = rep(1, length(y)), sd_log = sd, creep = NA, hyperstability = NA, extra_sd = NA,
    catchability = seq_along(y), creep_step = 0, index = "cpue", obs = seq_along(y)),
    versions = data.frame(quantity = "catchability", form = "estimated",
                          name = paste0("v", seq_along(y))),
    version_values = data.frame(version = seq_along(y), parameter = "log_cpue_q",
                                position = seq_along(y), index = 1L),
    options = list(catchability_unit = "uncentred"))
  RTMB::MakeADFun(function(p) {
    index_obs <- y
    index_obs <- RTMB::OBS(index_obs)
    # log(1) + log q is the mean, a version of q for each value.
    parameters <- list(log_cpue_q = rep(1, length(y)) * curve(p$u))
    out <- sum(.opal_index_terms(index_obs, rep(1, length(y)), parameters, inputs)) -
      RTMB::dnorm(p$u, 0, su, log = TRUE)
    if (is.null(failure) || !inherits(index_obs, "osa")) return(out)
    out + 1e-9 * sqrt(0.5 - failure(index_obs@x - .opal_index_shift, index_obs@keep[, 1L]))
  }, list(u = 0), random = "u", silent = TRUE)
}
index_residuals <- function(y, sd, ...) {
  .opal_predict_index(index_model(y, sd, ...), seq_along(y), integer(),
                      rep(sd, length.out = length(y)))
}

# Values -------------------------------------------------------------------------------

test_that("residuals with a random effect against integration, the four distributions", {
  eta <- log(c(0.1, 0.3, 0.35, 0.2, 0.05))
  # Sizes that differ, one fish, and all fish in the first or the last bin.
  counts <- rbind(c(1, 5, 16, 14, 4), c(0, 12, 20, 0, 0), c(0, 0, 0, 0, 4), c(30, 0, 0, 0, 0),
                  c(0, 1, 0, 0, 0), c(9, 31, 60, 41, 9))
  shares <- (counts + 1) / rowSums(counts + 1)
  for (d in families) {
    # RTMB's integration is the Laplace approximation, hence the tolerance.
    expect_predicted(if (d == "dirichlet") shares else counts, d, 40, 0.8, eta, 0.002)
  }
  # The random effect matters.
  expect_gt(max(abs(predict_exact(counts, "multinomial", 1, 0.8, eta) -
                      predict_exact(counts, "multinomial", 1, 1e-6, eta))), 0.05)
})

test_that("a choice of samples and an outlier are given all cells before them", {
  # The first sample moves u, and with it the others; the third is an outlier, whose sum is
  # made again. The upper end of residual 7 is 1.
  x <- rbind(c(10, 20, 70), c(12, 20, 68), c(0, 250, 1650), c(30, 40, 30))
  eta <- log(c(0.3, 0.4, 0.3))
  for (d in c("multinomial", "dirichlet_multinomial")) {
    m <- predict_model(x, d, 2000, 2, eta)
    predict <- .opal_predict_compositions(m$object, m$data, m$p, m$theta)
    k <- which(m$data$table$drawn)
    all <- predict(k)
    expect_gt(all$above[5], 25)
    exact <- stats::qnorm(pmin(predict_exact(x, d, 2000, 2, eta)[, 2], 1))
    upper <- .opal_tail_residual(as.matrix(all[1:3]), rep(0, 8))
    expect_equal(upper[-7], exact[-7], tolerance = 0.005, label = d)
    # The others asked for lie between those left out.
    some <- c(1, 4, 5, 8)
    expect_equal(predict(k[some]), all[some, ], tolerance = 1e-6, ignore_attr = TRUE)
  }
})

test_that("Dirichlet: a choice of samples is given all cells before them", {
  x <- rbind(c(10, 20, 70), c(12, 20, 68), c(30, 40, 30)) / 100
  eta <- log(c(0.3, 0.4, 0.3))
  m <- predict_model(x, "dirichlet", 40, 2, eta)
  k <- which(m$data$table$drawn)[c(1, 4, 6)]
  some <- .opal_predict_compositions(m$object, m$data, m$p, m$theta)(k)
  exact <- stats::qnorm(predict_exact(x, "dirichlet", 40, 2, eta)[c(1, 4, 6), 2])
  # Without the cells left out the last would be 3.00.
  expect_equal(exact[3], 2.17, tolerance = 0.005)
  expect_equal(.opal_tail_residual(as.matrix(some[1:3]), rep(0.5, 3)), exact, tolerance = 0.005)
  # The third is 0.78, the others are above 1 and calculated twice: also then given the third.
  all <- predict_ends(m)
  exact <- stats::qnorm(predict_exact(x, "dirichlet", 40, 2, eta)[, 2])
  expect_identical(abs(exact) > 1, c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE))
  expect_identical(unique(all$reason), "")
  expect_equal(all$z, exact, tolerance = 0.005)
  expect_identical(m$object$env$logit_scale$times, 1)
})

test_that("Dirichlet: narrow densities, outliers included, are not missed", {
  # Exact without a random effect; RTMB's integral of the logits as they are gave 5.5 for 5.
  eta <- log(c(0.3, 0.42, 0.28))
  for (theta in c(50, 1e4, 1e6, 1e8)) for (z in c(-12, -5, -1, 0, 3, 5, 12)) {
    share <- stats::plogis(stats::qlogis(0.3) + z / sqrt(theta * 0.21))
    x <- rbind(c(share, c(0.6, 0.4) * (1 - share)))
    lower <- z < 0
    tail <- stats::pbeta(share, theta * 0.3, theta * 0.7, lower.tail = lower, log.p = TRUE)
    exact <- stats::qnorm(tail, lower.tail = lower, log.p = TRUE)
    q <- predict_ends(predict_model(x, "dirichlet", theta, 1e-6, eta))
    if (q$reason[1] == "") expect_equal(q$z[1], exact, tolerance = 2e-3, label = paste(theta, z))
    if (abs(z) <= 5) expect_identical(q$reason[1], "", label = paste(theta, z))
  }
})

test_that("Dirichlet: a far outlier is blank unless two scales of the logit agree", {
  # One sample of two bins, u with SD 1.5 on the logit of the first: exact is -8.66. The
  # integral on one scale missed the bulk, and gave -2.38.
  theta <- 449600
  one <- function(share, theta, sd) {
    predict_ends(predict_model(rbind(c(share, 1 - share)), "dirichlet", theta, 2 * sd,
                               log(c(0.082, 0.918))))
  }
  exact <- function(share, theta, sd) {
    u <- seq(-40, 40, length.out = 200001) * sd
    p <- stats::plogis(stats::qlogis(0.082) - u)
    log_tail <- stats::pbeta(share, theta * p, theta * (1 - p), lower.tail = share < 0.082,
                             log.p = TRUE) + stats::dnorm(u, 0, sd, log = TRUE)
    tail <- max(log_tail) + log(sum(exp(log_tail - max(log_tail)))) + log(u[2] - u[1])
    stats::qnorm(tail, lower.tail = share < 0.082, log.p = TRUE)
  }
  share <- exp(-44.6)
  expect_equal(exact(share, theta, 1.5), -8.66, tolerance = 0.002)
  far <- one(share, theta, 1.5)
  expect_identical(far$reason, .opal_reason$integral)
  expect_identical(is.finite(far$z), FALSE)
  # A right outlier keeps its value.
  for (z in c(-7, 5)) {
    share <- stats::plogis(stats::qlogis(0.082) + z * sqrt(0.5^2 + 1 / (200 * 0.082 * 0.918)))
    q <- one(share, 200, 0.5)
    right <- exact(share, 200, 0.5)
    expect_gt(abs(right), 4)
    expect_lt(abs(right), 6)
    expect_identical(q$reason, "")
    expect_equal(q$z, right, tolerance = 0.003)
  }
})

test_that("Dirichlet: an integral of exactly 0 gives a blank with the reason, on either scale", {
  # Residuals 3 and 3; then the lower integral of the first cell is 0 on the first scale, or
  # that of the second cell on the second.
  tails <- log(stats::pnorm(c(-3, 3)))
  ask <- function(zero) {
    call <- 0
    local_mocked_bindings(.opal_predict = function(object, name, subset, ...) {
      call <<- call + 1
      out <- data.frame(below = rep(tails[2], length(subset)), at = -Inf, above = tails[1],
                        reason = "")
      out$below[subset == zero[call]] <- -Inf
      out
    }, .package = "opal")
    scale <- new.env()
    .opal_predict_shares(list(env = list(logit_scale = scale)), 1:2, integer())
  }
  expect_identical(ask(c(0, 0))$reason, c("", ""))
  first <- ask(c(1, 0))
  expect_identical(first$reason, c(.opal_reason$integral, ""))
  expect_identical(first$below[1], NaN)
  second <- ask(c(0, 2))
  expect_identical(second$reason, c("", .opal_reason$integral))
  expect_identical(second$below[2], NaN)
})

test_that("how far a sum over counts goes", {
  walk <- function(x, theta, p, bins, distribution = "dirichlet_multinomial") {
    records <- data.frame(distribution = distribution, obs_start = 1L, obs_end = length(x))
    .opal_count_walk(records, x, data.frame(bin = bins), rep(1L, length(bins)), list(p),
                     list(theta))
  }
  p <- c(0.5, 0.001, 0.499)
  # Bin 1: 40 fish left, shapes 0.005 each. Bin 2: 30 left, shapes 1e-5 and 0.00499.
  expect_equal(walk(c(10, 0, 30), 0.01, p, 1), 25 + log(40 / 0.02))
  expect_equal(walk(c(10, 0, 30), 0.01, p, 2), 25 + log(30 / (4 * 0.00499)))
  expect_equal(walk(c(10, 0, 30), 0.01, p, 1:2), 25 + log(40 / 0.02))
  expect_identical(walk(c(10, 0, 30), 1000, p, 1:2), 25)
  expect_identical(walk(c(10, 0, 30), 1e-300, p, 1:2), .opal_reach)
  expect_identical(walk(c(10, 0, 30), 0.01, p, 1:2, "multinomial"), 25)
})

test_that("large samples with a strong random effect", {
  # u moves the logits of neighbouring bins by SD 1 or 2, and the last sample contradicts the
  # first.
  eta <- log(c(0.3, 0.4, 0.3))
  counts <- rbind(c(330, 780, 890), c(200, 700, 1100))
  for (d in families) for (sd in c(3, 6)) {
    x <- if (d == "dirichlet") counts / 2000 else counts
    exact <- stats::qnorm(predict_exact(x, d, 2000, sd, eta, 3001))
    q <- predict_ends(predict_model(x, d, 2000, sd, eta))
    error <- abs(stats::qnorm(as.matrix(q[1:2])) - exact)
    # Of the Dirichlet, a residual of 1.58 is blank with sd 3: the second integral fails.
    expect_identical(which(q$reason != ""), if (d == "dirichlet" && sd == 3) 2L else integer())
    expect_lt(max(error, na.rm = TRUE), if (sd == 3) 0.005 else 0.015, label = paste(d, sd))
    expect_lt(max(error[-1, ], na.rm = TRUE), 0.001, label = paste(d, sd))
    expect_lt(min(exact), -5)
  }
})

test_that("every count from 0 to the fish left, samples of different size in one call", {
  samples <- function(n) {
    x <- as.matrix(expand.grid(0:n, 0:n))
    x <- x[rowSums(x) <= n, , drop = FALSE]
    unname(cbind(x, n - rowSums(x)))
  }
  cases <- c(lapply(c(1, 2, 5), samples),
             list(do.call(rbind, lapply(1:4, samples)), matrix(c(1, 0, 0), 1),
                  rbind(c(40, 0, 0), c(0, 40, 0), c(0, 0, 40))))
  eta <- log(c(0.15, 0.5, 0.35))
  for (x in cases) {
    expect_predicted(x, "multinomial", 1, 1e-6, eta, 1e-6)
    for (theta in c(0.5, 20)) expect_predicted(x, "dirichlet_multinomial", theta, 1e-6, eta, 1e-6)
  }
})

test_that("Dirichlet-multinomial: fish in bins where almost none are expected", {
  # The bin's count is then 0 or everything left. A walk that stopped between the two gave an
  # ordinary-looking residual.
  check <- function(x, theta, p) {
    expect_predicted(x, "dirichlet_multinomial", theta, 1e-6, log(p / sum(p)), 1e-6, toString(p))
  }
  for (share in c(1e-6, 1e-8, 1e-10, 1e-15)) for (theta in c(0.01, 0.5, 1, 30)) {
    check(rbind(c(3, 0, 30), c(3, 30, 0), c(3, 14, 16)), theta, c(1, share, share))
  }
  check(rbind(c(3, 0, 30), c(3, 30, 0)), 1, c(1, 1e-10, 1e-13))
  check(rbind(c(0, 0, 9, 3), c(0, 20, 9, 3), c(9, 0, 0, 1)), 1, c(1e-12, 1e-12, 0.4, 0.6))
  check(rbind(c(3, 0, 397)), 1, c(1, 1e-10, 1e-10))
})

test_that("outliers have exact residuals, or are blank with the side", {
  p <- c(0.01, 0.4, 0.59)
  z <- function(x, distribution, theta, p) {
    predict_ends(predict_model(matrix(x, 1), distribution, theta, 1e-6, log(p)))[1, ]
  }
  tail <- function(log_p) -stats::qnorm(log_p, log.p = TRUE)
  # About 7 to 36, by the smaller tail.
  for (y in c(22, 24, 25, 120, 300)) {
    m <- predict_model(matrix(c(y, 150, 150), 1), "multinomial", 1, 1e-6, log(p))
    q <- .opal_predict_compositions(m$object, m$data, m$p, m$theta)(1L)
    exact <- tail(stats::pbinom(c(y - 1, y), y + 300, 0.01, lower.tail = FALSE, log.p = TRUE))
    ends <- unname(.opal_tail_residual(as.matrix(q[c(1, 1), 1:3]), c(1, 0)))
    if (exact[2] < 30) expect_equal(ends, exact, tolerance = 1e-5, label = paste("count", y))
    if (exact[1] > 37) expect_match(q$reason, "extreme outlier.*far above")
  }
  none <- z(c(0, 999, 1), "multinomial", 1, c(0.4, 0.3, 0.3))$z
  expect_equal(none, stats::qnorm(1000 * log(0.6) + log(0.5), log.p = TRUE), tolerance = 1e-5)
  expect_match(z(c(0, 2999, 1), "multinomial", 1, c(0.4, 0.3, 0.3))$reason,
               "extreme outlier.*far below")
  exact <- tail(stats::pbeta(0.2, 10, 990, lower.tail = FALSE, log.p = TRUE))
  expect_equal(z(c(0.2, 0.4, 0.4), "dirichlet", 1000, p)$z, exact, tolerance = 1e-4)
  # In the table a blank one has no residual and is not included.
  m <- predict_model(matrix(c(0, 1510, 1490), 1), "multinomial", 1, 1e-6, log(c(0.4, 0.3, 0.3)))
  set.seed(1)
  table <- predict_table(m)
  expect_identical(table$include, c(FALSE, TRUE, FALSE))
  expect_identical(is.na(table$residual), !table$include)
})

test_that("Dirichlet: shares near 0 and 1, and what cannot be integrated", {
  tail <- function(share, a, b) {
    up <- stats::pbeta(1 - share, b, a, log.p = TRUE)
    low <- stats::pbeta(share, a, b, log.p = TRUE)
    if (low < up) stats::qnorm(low, log.p = TRUE) else -stats::qnorm(up, log.p = TRUE)
  }
  p <- c(0.15, 0.5, 0.35)
  for (theta in c(0.5, 20)) for (first in c(1e-8, 1e-3, 0.5, 0.999, 1 - 1e-8)) {
    x <- c(first, c(0.4, 0.6) * (1 - first))
    q <- predict_ends(predict_model(matrix(x, 1), "dirichlet", theta, 1e-6, log(p)))
    exact <- c(tail(first, 0.15 * theta, 0.85 * theta), tail(0.4, 0.5 * theta, 0.35 * theta))
    ok <- q$reason == ""
    expect_true(all(ok | abs(exact) > 7))
    expect_true(all(startsWith(q$reason[!ok], "could not be calculated: an extreme outlier")))
    expect_equal(q$z[ok], exact[ok], tolerance = 1e-4, label = paste(theta, first))
  }
  # A share in the bin of 1e-3 to 1e-4 that fails, or almost none in those after it, says so. In
  # the bin itself a concentration below 1e-4 has no residual.
  one <- function(x, p) {
    predict_table(predict_model(matrix(x, 1), "dirichlet", 1, 1e-6, log(p)))
  }
  expect_identical(one(c(0.3, 0.2, 0.5), c(1e-5, 0.4, 0.6))$reason[1:2],
                   c("concentration below 1e-4", ""))
  expect_identical(one(c(0.3, 0.7 - 1e-6, 1e-6), c(0.4, 0.6, 1e-7))$reason[1:2],
                   c("", "expected share almost zero: residual cannot be calculated"))
  # Every residual of the call fails: quietly.
  heard <- utils::capture.output(type = "message", r <- one(c(0.3, 0.7), c(1, 1e-7)))
  expect_identical(heard, character())
  expect_match(r$reason[1], "expected share almost zero")
})

test_that("residuals of simulated data have mean 0 and SD 1", {
  skip_if_not(identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true"), "Extended tests only.")
  eta <- log(c(0.05, 0.3, 0.4, 0.2, 0.05))
  for (d in families) {
    set.seed(50)
    z <- unlist(lapply(1:30, function(set) {
      p <- exp(eta + stats::rnorm(1, 0, 0.8) * 1:5 / 5)
      x <- t(vapply(c(8, 25, 60), function(size) {
        q <- if (d == "multinomial") p else stats::rgamma(5, 40 * p / sum(p))
        if (d == "dirichlet") q / sum(q) else as.numeric(stats::rmultinom(1, size, q))
      }, numeric(5)))
      r <- predict_table(predict_model(x, d, 40, 0.8, eta))
      r$residual[r$include]
    }))
    # Within 3.5 standard errors.
    expect_lt(abs(mean(z)) * sqrt(length(z)), 3.5, label = d)
    expect_lt(abs(stats::sd(z) - 1) * sqrt(2 * length(z)), 3.5, label = d)
    expect_gt(stats::ks.test(z, "pnorm")$p.value, 1e-3, label = d)
  }
})

# What the calculation needs before each bin -------------------------------------------

# The exact upper end of the residual of cell `k`, and the table of `predict_model()`.
before_table <- function(x, distribution, theta, sd, numbers, ...) {
  m <- predict_model(x, distribution, theta, sd, NULL, numbers = numbers, ...)
  set.seed(1)
  c(m, list(table = predict_table(m)))
}

test_that("the length of a sum over counts comes from the data before the bin (#300, SF-1)", {
  # The first sample and the 90 fish of the first bin put u at 3.85, where the shapes of the
  # second and third bin are below exp(-25): the second gets none or all of the 10 fish left, each
  # with probability 1/2. The third sample pulls u down to 0.67, where the shapes are ordinary: with
  # those the sum ended before the 10, and the residual was 0.96.
  x <- rbind(c(970, 15, 15), c(90, 0, 10), c(30, 485, 485))
  numbers <- function(u, i) switch(i, c(exp(u), 1, 1), c(exp(11 * u), 1, 1),
                                   c(1, exp(-u), exp(-u)))
  numbers_ad <- function(u, i) {
    "c" <- RTMB::ADoverload("c")
    switch(i, c(exp(u), 1, 1), c(exp(11 * u), 1, 1), c(1, exp(-u), exp(-u)))
  }
  distribution <- c("multinomial", "dirichlet_multinomial", "multinomial")
  exact <- predict_exact(x, distribution, 1, 3, NULL, 40001, numbers)
  expect_equal(exact[4, ], c(0, 0.5), tolerance = 0.002)
  m <- before_table(x, distribution, 1, 3, numbers_ad)
  q <- predict_ends(m)
  expect_equal(q$upper[4], 0.5, tolerance = 0.005)
  expect_lt(m$table$residual[5], 0.01)
  # Another start of the inner optimisations.
  other <- before_table(x, distribution, 1, 3, numbers_ad, start = 2)
  expect_equal(other$table, m$table, tolerance = 1e-5)
})

test_that("a later sample does not decide which Dirichlet bins have a residual (#300, SF-1)", {
  # The second bin of the second sample is expected in proportion to `scale` x exp(-u).
  run <- function(last, scale, share = 0.05, start = 0) {
    x <- rbind(c(300, 350, 350), c(0.35 - share, share, 0.65), last)
    numbers <- function(u, i) {
      "c" <- RTMB::ADoverload("c")
      c(1, if (i == 2) scale * exp(-u) else exp(-u), 1)
    }
    distribution <- c("multinomial", "dirichlet", "multinomial")
    # Only the second sample: the last one, of up to a million fish, takes nearly all the time.
    m <- before_table(x, distribution, 1, 3, numbers, start = start, years = 2)
    exact <- predict_exact(x[1:2, ], distribution[1:2], 1, 3, NULL, 20001, numbers)[4, 2]
    c(list(exact = stats::qnorm(exact)), m$table[5, c("residual", "reason")])
  }
  # u is near 0 before the sample, and 10 after a last sample with few fish in bin 2, where the
  # concentration is 2e-6: then the residual was blank.
  for (last in list(c(300, 350, 350), c(5e5, 20, 5e5))) {
    r <- run(last, 0.1)
    expect_identical(r$reason, "")
    expect_equal(r$residual, r$exact, tolerance = 0.005)
  }
  # The other way round: a concentration of 5e-6 before the sample, and 0.1 at the fitted u.
  r <- run(c(20, 1e6, 20), 1e-5, 0.3)
  expect_identical(r$reason, "concentration below 1e-4")
  expect_identical(run(c(300, 350, 350), 1e-5, 0.3)$reason, r$reason)
  # Another start of the inner optimisation.
  expect_equal(run(c(5e5, 20, 5e5), 0.1, start = 3), run(c(5e5, 20, 5e5), 0.1), tolerance = 1e-5)
})

test_that("bins of the same sample count too, and the shapes are those of integration", {
  # Without a random effect in the data the mode is that of the normal; each bin moves it.
  x <- rbind(c(0.2, 0.3, 0.1, 0.4), c(0.25, 0.25, 0.3, 0.2))
  eta <- log(c(0.2, 0.3, 0.3, 0.2))
  m <- predict_model(x, "dirichlet", 30, 0.7, eta)
  share <- function(u) exp(eta + u * 1:4 / 4) / sum(exp(eta + u * 1:4 / 4))
  for (i in 1:2) for (b in 1:3) {
    minus <- function(u) {
      out <- u^2 / (2 * 0.7^2)
      for (h in 1:2) for (j in 1:3) if (4 * h + j < 4 * i + b) {
        a <- 30 * share(u)
        left <- sum(x[h, j:4])
        l <- stats::qlogis(x[h, j] / left)
        out <- out - stats::dbeta(x[h, j] / left, a[j], sum(a[(j + 1):4]), log = TRUE) -
          stats::dlogis(l, log = TRUE)
      }
      out
    }
    u <- stats::optimize(minus, c(-5, 5), tol = 1e-9)$minimum
    expect_equal(m$p[[i]][, b], share(u), tolerance = 1e-6)
    shape <- .opal_bin_shapes(m$p, m$theta, i, b)
    expect_equal(shape$of, 30 * share(u)[b], tolerance = 1e-6)
    expect_equal(shape$after, 30 * sum(share(u)[(b + 1):4]), tolerance = 1e-6)
    # The scale of the logit of the bin.
    expect_equal(m$object$env$logit_scale$by[4 * (i - 1) + b], 1)
    .opal_scale_logits(m$object, m$data, m$p, m$theta)
    expect_equal(m$object$env$logit_scale$by[4 * (i - 1) + b],
                 sqrt(trigamma(shape$of) + trigamma(shape$after)))
    m$object$env$logit_scale$by[] <- 1
  }
  # theta may be a random effect too, and so differ by bin.
  p <- list(cbind(c(0.2, 0.8), c(0.4, 0.6)))
  expect_equal(.opal_bin_shapes(p, list(c(10, 20)), 1, 1), list(of = 2, after = 8))
})

test_that("a bin whose random effects are not found is blank with a reason", {
  # The model given only the first bin fails: also the residual of that bin does.
  x <- rbind(c(4, 5, 3), c(2, 6, 4))
  failure <- function(x, on) on[1] * (1 - on[2])
  for (d in c("dirichlet_multinomial", "dirichlet")) {
    y <- if (d == "dirichlet") x / 12 else x
    q <- predict_table(predict_model(y, d, 8, 0.5, log(c(0.3, 0.4, 0.3)), failure))
    expect_identical(q$reason[c(1:2, 4:5)], c(if (d == "dirichlet") .opal_reason$integral else
      .opal_reason$failed, .opal_reason$mode, "", ""), label = d)
    expect_identical(is.na(q$residual), !q$include)
  }
  # The multinomial needs no such values.
  q <- predict_table(predict_model(x, "multinomial", 1, 0.5, log(c(0.3, 0.4, 0.3)), failure))
  expect_identical(q$reason[1:2], c(.opal_reason$failed, ""))
})

# Failures -----------------------------------------------------------------------------

# Near 1 if observation `cell` is asked for (the one after it is not on yet) and x is `value`.
fails_at <- function(cell, value, following = cell + 1L) function(x, on) {
  sum(on[cell] * (1 - on[following]) * exp(-50 * (x[cell] - value)^2))
}

test_that("a failed evaluation is a blank with a reason, and its neighbours keep their values", {
  # Two samples of 12 fish and one of 20: cells 1, 2, 4, 5, 7 and 8 have residuals.
  x <- rbind(c(4, 5, 3), c(2, 6, 4), c(9, 6, 5))
  asked <- c(1, 2, 4, 5, 7, 8)
  count <- c(4, 5, 2, 6, 9, 6)
  left <- c(12, 8, 12, 10, 20, 11)
  following <- c(2, 4, 5, 7, 8, 9)
  eta <- log(c(0.3, 0.4, 0.3))
  for (d in c("multinomial", "dirichlet_multinomial")) {
    clean <- predict_ends(predict_model(x, d, 8, 0.5, eta))
    expect_identical(unique(clean$reason), "")
    # Which cells fail, and at what count: the observed one, beside it, and in the tails.
    cases <- list(list(1, 4), list(1, 3), list(1, 5), list(1, 0), list(1, 12), list(4, 6),
                  list(4, 7), list(6, 6), list(6, 5), list(6, 11), list(1:6, count),
                  list(1:6, count - 1), list(c(1, 3, 6), c(4, 1, 7)), list(c(2, 3, 4), c(5, 2, 7)))
    for (case in cases) {
      k <- case[[1]]
      m <- predict_model(x, d, 8, 0.5, eta, fails_at(asked[k], case[[2]], following[k]))
      label <- paste(d, "cells", toString(k), "at", toString(case[[2]]))
      heard <- utils::capture.output(type = "message", expect_silent(q <- predict_ends(m)))
      expect_identical(heard, character())
      # If the observed count fails, so do the random effects given it, which the next bin of a
      # Dirichlet-multinomial needs.
      lost <- if (d == "multinomial") integer() else setdiff(k[case[[2]] == count[k]] + 1L, 7L)
      expect_identical(q$reason[setdiff(k, lost)],
                       rep(.opal_reason$failed, length(setdiff(k, lost))), label = label)
      expect_identical(q$reason[lost], rep(.opal_reason$mode, length(lost)), label = label)
      k <- union(k, lost)
      expect_true(all(is.na(q$z[k])))
      expect_equal(q[-k, ], clean[-k, ], tolerance = 1e-10, label = label)
    }
  }
})

test_that("Dirichlet: the density for residuals refuses anything but logits", {
  x <- methods::new(methods::getClass("osa", where = asNamespace("RTMB")), x = c(0.4, 0.3, 0.3),
                    keep = matrix(1, 3, 1))
  attr(x@keep, "ord") <- 0:2
  sample <- list(n = 1)
  expect_error(.opal_dirichlet(x, c(0.3, 0.4, 0.3), 9, sample), "need the logits")
  # Bin 2 first, then 1 of the rest; the beta density of the share times that of its logit.
  x@x <- c(0.3, -1.2, 0)
  attr(x@keep, "ord") <- c(1, 0, 2)
  sample$logit <- list(at = c(0, 0, 0), cells = 1:3, scale = list(by = c(1, 1, 1), times = 1))
  beta <- function(l, a, b) stats::dbeta(stats::plogis(l), a, b, log = TRUE) +
    stats::dlogis(l, log = TRUE)
  expect_equal(.opal_dirichlet(x, c(0.2, 0.3, 0.5), 5, sample),
               beta(-1.2, 1.5, 3.5) + beta(0.3, 1, 2.5))
})

test_that("a failure that only the longer walk of an outlier meets is a blank too", {
  x <- matrix(c(60, 150, 150), 1)
  eta <- log(c(0.01, 0.4, 0.59))
  q <- predict_ends(predict_model(x, "multinomial", 1, 1e-6, eta, fails_at(1, 5)))
  expect_identical(q$reason, c(.opal_reason$failed, ""))
})

test_that("Dirichlet: a failure anywhere in the integral is a blank", {
  x <- rbind(c(0.3, 0.45, 0.25), c(0.2, 0.5, 0.3))
  eta <- log(c(0.3, 0.4, 0.3))
  clean <- predict_ends(predict_model(x, "dirichlet", 8, 0.5, eta))
  logit <- stats::qlogis(c(0.3, 0.45 / 0.7, 0.2, 0.5 / 0.8))
  cells <- c(1, 2, 4, 5)
  for (k in 1:4) for (at in list(c(-0.01, 0.01), c(0.5, Inf), c(-Inf, -0.5), c(4, 5))) {
    failure <- function(x, on) {
      y <- x[cells[k]] - logit[k]
      inside <- function(b, side) if (is.finite(b)) 0.5 + 0.5 * sign(side * (y - b)) else 1
      on[cells[k]] * (1 - on[cells[k] + 1L + (k == 2)]) * inside(at[1], 1) * inside(at[2], -1)
    }
    q <- predict_ends(predict_model(x, "dirichlet", 8, 0.5, eta, failure))
    label <- paste("cell", k, "from", at[1], "to", at[2])
    expect_match(q$reason[k], "^could not be calculated", label = label)
    blank <- k
    if (at[1] < 0 && at[2] > 0) {
      # At the observed value: then the random effects before the next bin are not found.
      expect_identical(q$reason[-k], ifelse((1:4)[-k] == k + 1, .opal_reason$mode, ""))
      blank <- c(k, min(k + 1, 4))
    }
    expect_equal(q[-blank, ], clean[-blank, ], tolerance = 1e-8, label = label)
  }
})

# Printed text of TMB ------------------------------------------------------------------

# The lines that RTMB prints for the composition cells of `m`.
printed_walks <- function(m) {
  old <- options(show.error.messages = FALSE)
  on.exit(options(old))
  k <- which(m$data$table$drawn)
  utils::capture.output(q <- RTMB::oneStepPredict(
    m$object, "comp_obs", method = "oneStepGeneric", discrete = TRUE,
    subset = m$data$table$cell[k], range = c(0, max(m$data$records$n) + 1), adaptive = FALSE,
    ytol = 25, maxit = max(m$data$records$n) + 1, trace = TRUE, tra = 2))
}

test_that("printed text: the normal end one past the largest count is no failure", {
  # An exhausted sample, all fish in one bin, and samples of different size.
  x <- rbind(c(0, 7, 0), c(7, 0, 0), c(0, 0, 1), c(20, 5, 5), c(1, 0, 0), c(0, 30, 0))
  for (d in c("multinomial", "dirichlet_multinomial")) for (theta in c(0.01, 1, 200)) {
    printed <- printed_walks(predict_model(x, d, theta, 0.5, log(c(0.3, 0.4, 0.3))))
    expect_false(any(grepl("NA", printed)))
    walks <- .opal_read_walks(printed, 11L)
    expect_false(any(walks$failed | walks$incomplete))
  }
})

test_that("printed text: TMB's lines are those that .opal_read_walks() knows", {
  expect_true(.opal_try_walks())
  m <- predict_model(rbind(c(4, 5, 3)), "multinomial", 1, 0.5, log(c(0.3, 0.4, 0.3)),
                     fails_at(1:2, c(6, 5)))
  printed <- printed_walks(m)
  expect_identical(printed[1:2], c("[1] 1", "profile up"))
  expect_identical(tail(printed, 2), c("[1] 2", "profile up"))
  expect_identical(sum(printed == "y is NA: break"), 1L)
})

test_that("printed text: anything unknown, or not one pair, blanks all residuals of the call", {
  good <- c("[1] 1", "profile up", "halve step size (to 0.000050)",
            "delta y=26.1 > 25.000000: break", "profile down", "double step size (to -0.000200)",
            "below minimum value: break",
            "[1] 2", "profile up", "above maximum value: break", "profile down", "y is NA: break",
            "[1] 3", "profile up")
  expect_identical(.opal_read_walks(good, 3L), data.frame(
    failed = c(FALSE, TRUE, FALSE), incomplete = c(FALSE, FALSE, TRUE), short = FALSE,
    past = c(26.1 - 25, 0, 0)))
  bad <- list(good[-1], good[-2], good[-5], good[-8], good[-13], good[c(1:7, 2:14)], good[-9],
              append(good, "y is NaN: break", 11), append(good, "", 3), good[c(1:7, 5:14)],
              good[c(8:12, 1:7, 13:14)], sub("below minimum", "beyond some", good),
              append(good, "y is NA: break", 9), character(), c(good, "delta y=26.1 > 25.000000: break"))
  for (lines in bad) expect_null(.opal_read_walks(lines, 3L))
  expect_null(.opal_read_walks(good, 4L))
  expect_null(.opal_read_walks(good, 2L))
  # An infinite value is a failure, and a walk without an end is short.
  infinite <- sub("26.1", "Inf", good)
  expect_true(.opal_read_walks(infinite, 3L)$failed[1])
  expect_identical(.opal_read_walks(good[-4], 3L)$short, c(TRUE, FALSE, FALSE))
  # In a call: nothing is returned.
  m <- predict_model(rbind(c(4, 5, 3)), "multinomial", 1, 0.5, log(c(0.3, 0.4, 0.3)))
  predict <- RTMB::oneStepPredict
  invisible(.opal_walks_readable())
  local_mocked_bindings(oneStepPredict = function(...) {
    cat("something new\n")
    predict(...)
  }, .package = "RTMB")
  q <- predict_ends(m)
  expect_identical(q$reason, rep(.opal_reason$unchecked, 2))
  expect_true(all(is.na(q$z)))
  # An incomplete walk has no number; if it does, nothing is known.
  local_mocked_bindings(oneStepPredict = function(...) {
    cat("[1] 1\nprofile up\n[1] 2\nprofile up\nprofile down\n")
    data.frame(nll = c(1, 1), nlcdf.lower = 0, nlcdf.upper = 0)
  }, .package = "RTMB")
  expect_identical(predict_ends(m)$reason, rep(.opal_reason$unchecked, 2))
})

test_that("printed text: without it no residuals of counts and indices, and a warning", {
  readable <- .opal_walks$readable
  on.exit(.opal_walks$readable <- readable)
  .opal_walks$readable <- NULL
  predict <- RTMB::oneStepPredict
  local_mocked_bindings(oneStepPredict = function(..., tra = NULL) predict(...), .package = "RTMB")
  expect_false(.opal_try_walks())
  counts <- predict_model(rbind(c(4, 5, 3)), "multinomial", 1, 0.5, log(c(0.3, 0.4, 0.3)))
  expect_warning(q <- predict_ends(counts), class = "opal_osa_steps_unreadable")
  expect_identical(q$reason, rep(.opal_reason$unchecked, 2))
  expect_warning(r <- index_residuals(c(1, 2), 0.2, 1, 1), class = "opal_osa_steps_unreadable")
  expect_identical(r$reason, rep(.opal_reason$unchecked, 2))
  shares <- predict_model(rbind(c(0.4, 0.3, 0.3)), "dirichlet", 9, 0.5, log(c(0.3, 0.4, 0.3)))
  expect_identical(predict_ends(shares)$reason, c("", ""))
})

test_that("errors of the model itself are passed on", {
  invisible(.opal_walks_readable())
  local_mocked_bindings(oneStepPredict = function(...) stop("something else"), .package = "RTMB")
  m <- predict_model(rbind(c(4, 5, 3)), "multinomial", 1, 0.5, log(c(0.3, 0.4, 0.3)))
  expect_error(predict_ends(m), "something else")
  expect_true(getOption("show.error.messages", TRUE))
})

# Indices ------------------------------------------------------------------------------

test_that("index residuals of outliers are exact, or blank with the side", {
  z <- c(-10, -4, -2, 0, 1, 3, 8)
  for (sd in c(0.05, 1)) {
    r <- index_residuals(log(2) + sd * z, sd, 1e-6, 0 * z)
    expect_equal(r$residual, z, tolerance = 1e-4, label = paste("sd", sd))
    expect_identical(unique(r$reason), "")
  }
  far <- index_residuals(log(2) + c(0, 60), 1, 1e-6, numeric(2))
  expect_identical(is.na(far$residual), c(FALSE, TRUE))
  expect_match(far$reason[2], "extreme outlier.*far above")
})

test_that("index residuals of far outliers are never finite and wrong", {
  # In steps of sd / 2, walks of different length end at one point for an outlier of 50 and
  # agreed on 9.6.
  for (z in c(-150, 24, 30, 50, 1000)) {
    r <- index_residuals(log(2) + z, 1, 1e-6, 0)
    if (abs(z) <= 30) expect_equal(r$residual, z, tolerance = 1e-4)
    if (abs(z) > 30) {
      expect_identical(r$residual, NA_real_, label = paste("residual at", z))
      expect_match(r$reason, paste("extreme outlier.*far", if (z > 0) "above" else "below"))
    }
  }
})

test_that("calls refuse cells that are not in ascending order", {
  expect_error(.opal_predict_runs(c(3, 1, 5), integer(), function(...) stop("called")), "unsorted")
})

test_that("index residuals are exact with a small index error, and with an SD of the weight", {
  # y ~ N(u, sd), u ~ N(0, 1): the residual is y / sqrt(1 + sd^2).
  z <- c(-6, -2.1, -2.01, -1.99, -1, 0.5, 1.99, 2.01, 6)
  for (sd in if (identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true")) c(0.02, 0.2) else 0.2) {
    r <- vapply(z, function(z) {
      index_residuals(z * sqrt(1 + sd^2), sd, 1, 1, curve = identity)$residual
    }, 1)
    expect_lt(max(abs(r - z)), 2e-5, label = paste("sd", sd))
  }
  # Wherever the log index lies.
  for (mean in c(-3, 0, 0.3)) for (z in c(-8, -4, 2.5, 8)) {
    r <- index_residuals(mean + z * sqrt(1 + 0.05^2), 0.05, 1, curve = function(u) mean + u)
    expect_equal(r$residual, z, tolerance = 1e-4, label = paste("mean", mean, "exact", z))
  }
})

test_that("walks of every length are compared until the index residual is right", {
  # A stand-in for RTMB, exact for a standard normal observation z: the integrals end where the
  # log density has changed by `ytol`. `stop_at`: the ytol of a walk that fails.
  z <- 0
  stop_at <- Inf
  short <- FALSE
  difference <- function(a, b) a + log1p(-exp(pmin(b - a, 0)))
  local_mocked_bindings(.opal_predict = function(..., ytol = 10) {
    outer <- sqrt(z^2 + 2 * ytol)
    inner <- if (z^2 / 2 > ytol) sqrt(z^2 - 2 * ytol) else -outer
    log_p <- function(q) stats::pnorm(q, log.p = TRUE)
    bulk <- if (inner > 0) difference(log_p(-inner), log_p(-abs(z))) else
      log(stats::pnorm(abs(z)) - stats::pnorm(inner))
    nll <- z^2 / 2 + log(2 * pi) / 2
    v <- c(bulk, difference(log_p(-abs(z)), log_p(-outer))) + nll
    if (z < 0) v <- rev(v)
    data.frame(below = v[1], at = -Inf, above = v[2],
               reason = if (ytol == stop_at) .opal_reason$failed else "",
               short = short && ytol == 10, past = 0)
  }, .package = "opal")
  one <- function() .opal_predict_index(list(env = list2env(list(obs = list(index_obs = 0)))),
                                        1L, integer(), 1)
  size <- c(seq(0, 45, by = 0.25), 60, 100, 1000)
  for (z in c(size, -size)) {
    r <- one()
    if (abs(z) < 31) expect_lt(abs(r$residual - z), 2e-3, label = paste("error at", z))
    if (abs(z) > 32) {
      expect_identical(r$residual, NA_real_, label = paste("residual at", z))
      expect_match(r$reason, paste("extreme outlier.*far", if (z > 0) "above" else "below"))
    }
  }
  # The walk of 45 agrees with that of 30, but failed at a point.
  z <- 5
  stop_at <- 45
  expect_identical(one(), data.frame(residual = NA_real_, reason = .opal_reason$failed))
  stop_at <- 70
  expect_identical(one()$reason, "")
  stop_at <- 10
  expect_identical(one()$reason, .opal_reason$failed)
  # A walk that made its largest number of steps is not enough, also if its value is ordinary.
  z <- 1
  stop_at <- 30
  expect_identical(one()$reason, "")
  short <- TRUE
  expect_identical(one(), data.frame(residual = NA_real_, reason = .opal_reason$integral))
})

test_that("index residuals: an outlier that only shorter steps show, and a jump in every walk", {
  expect_true(.opal_walks_readable())
  # A stand-in for RTMB whose residual is `value(h, ytol)`, its walk `past(ytol)` beyond its end.
  local_mocked_bindings(.opal_predict = function(..., h, ytol) {
    z <- value(h, ytol)
    data.frame(below = stats::pnorm(z, log.p = TRUE), at = -Inf,
               above = stats::pnorm(-z, log.p = TRUE), reason = "", short = FALSE,
               past = past(ytol))
  }, .package = "opal")
  one <- function() .opal_predict_index(list(env = list2env(list(obs = list(index_obs = 0)))),
                                        1L, integer(), 0.2)
  past <- function(ytol) 0
  # The first walk of an outlier of 8 ends too early and gives 3.5 with any shorter steps.
  value <- function(h, ytol) if (h == 0.1) 1 else c(3.5, 6, 8)[findInterval(ytol, c(10, 30, 45))]
  expect_equal(one(), data.frame(residual = 8, reason = ""))
  # The objective jumps by 50 at a point where walks of different length end, however short their
  # steps: that they agree means nothing.
  value <- function(h, ytol) 3.5
  past <- function(ytol) max(50 - ytol, 0)
  expect_identical(one(), data.frame(residual = NA_real_, reason = .opal_reason$steps))
})

test_that("the steps of index residuals are halved until two residuals agree", {
  # A stand-in for RTMB whose residual is `value(step)`.
  steps <- NULL
  fail_at <- 0
  local_mocked_bindings(.opal_predict = function(object, name, subset, ..., h) {
    steps <<- c(steps, h)
    z <- vapply(subset, function(k) value(h), 1)
    data.frame(below = stats::pnorm(z, log.p = TRUE), at = -Inf,
               above = stats::pnorm(-z, log.p = TRUE),
               reason = if (h == fail_at) .opal_reason$failed else "", short = FALSE, past = 0)
  }, .package = "opal")
  one <- function(sd = 0.2) {
    steps <<- NULL
    object <- list(env = list2env(list(obs = list(index_obs = 0 * sd))))
    .opal_predict_index(object, seq_along(sd), integer(), sd)
  }
  value <- function(h) 1 + h / 10
  expect_equal(one()$residual, 1.005)
  expect_equal(steps, c(0.1, 0.05))
  # Differences of 0.1, 0.05, 0.025, 0.0125 and 0.00625: the last two agree.
  value <- function(h) 1 + 2 * h
  expect_equal(one()$residual, 1.00625)
  expect_equal(steps, 0.1 / 2^(0:5))
  value <- function(h) 1 + 4 * h
  expect_identical(one(), data.frame(residual = NA_real_, reason = .opal_reason$steps))
  # A failure of the shorter steps is not covered up by the longer ones.
  value <- function(h) 1 + 2 * h
  fail_at <- 0.025
  expect_identical(one(), data.frame(residual = NA_real_, reason = .opal_reason$failed))
  # The steps follow the SD: neighbours of like SDs share a call, with the shortest.
  value <- function(h) 0.5
  fail_at <- 0
  expect_equal(one(c(0.2, 0.3, 0.6, 1, 0.1))$residual, rep(0.5, 5))
  expect_equal(steps, c(0.1, 0.5, 0.05) / rep(1:2, each = 3))
})

test_that("index residuals are right where the mean is curved in the random effect", {
  # The curves increase, so the residual of y is close to the u that gives y.
  u <- seq(-30, 30, length.out = 200001)
  total <- function(v) max(v) + log(sum(exp(v - max(v))))
  check <- function(curve, at, sd, observed = curve(at)) for (y in observed) {
    tail <- vapply(c(TRUE, FALSE), function(lower) {
      total(stats::dnorm(u, log = TRUE) +
              stats::pnorm(y, curve(u), sd, lower.tail = lower, log.p = TRUE)) -
        total(stats::dnorm(u, log = TRUE))
    }, numeric(1))
    exact <- if (tail[1] < tail[2]) stats::qnorm(tail[1], log.p = TRUE) else
      -stats::qnorm(tail[2], log.p = TRUE)
    r <- index_residuals(y, sd, 1, curve = curve)
    expect_lt(abs(r$residual - exact), 0.02, label = paste("error at", y, "with sd", sd))
  }
  extended <- identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true")
  at <- if (extended) c(-3, 2.2, 2.6, 3, 3.4, 4, 5, 6.6, 18) else c(3.4, 6.6)
  check(function(u) log(exp(u) + 1), at, 0.02)
  if (extended) check(function(u) log(exp(u) + 1), sd = 0.02, observed = -0.21034)
  check(function(u) log(exp(u) + 1), c(-3, 2.2, 4, 8), 0.1)
  if (extended) check(function(u) exp(0.6 * u), 3, 0.05)
  # The log index may be anywhere up to 300 SDs of the index above: too many steps.
  r <- index_residuals(exp(0.6 * 8), 0.05, 1, curve = function(u) exp(0.6 * u))
  expect_identical(r$reason, .opal_reason$integral)
})

test_that("index residuals are right where the density bends sharply", {
  # Old fish keep the index above a floor, whatever the recruitment. With RTMB's own steps:
  # 4.97, 2.57 and 1.57. The curve increases, so the residual at curve(u) is close to u.
  curve <- function(u) log(0.2 + 0.8 * exp(1.4 * u))
  u <- seq(-9, 9, length.out = 40001)
  weight <- stats::dnorm(u) / sum(stats::dnorm(u))
  for (case in list(c(0.02, 1), c(0.02, 0), c(0.05, 0), c(0.05, -1))) {
    y <- curve(case[2])
    exact <- stats::qnorm(sum(weight * stats::pnorm((y - curve(u)) / case[1])))
    r <- index_residuals(y, case[1], 1, curve = curve)
    expect_identical(r$reason, "")
    expect_lt(abs(r$residual - exact), 0.02, label = toString(case))
  }
})

test_that("index residuals of two series and one random effect against integration", {
  b <- rep(c(1, 0.6), 3)
  sd <- rep(c(0.3, 0.1), 3)
  u <- seq(-9, 9, length.out = 40001) * 0.3
  exact <- function(y) {
    weight <- stats::dnorm(u, 0, 0.3)
    vapply(seq_along(y), function(i) {
      mean <- log(exp(b[i] * u) + 1)
      tail <- function(lower) {
        log(sum(weight * stats::pnorm(y[i], mean, sd[i], lower.tail = lower)) / sum(weight))
      }
      z <- if (tail(TRUE) < tail(FALSE)) stats::qnorm(tail(TRUE), log.p = TRUE) else
        -stats::qnorm(tail(FALSE), log.p = TRUE)
      weight <<- weight * stats::dnorm(y[i], mean, sd[i])
      z
    }, numeric(1))
  }
  for (size in c(3, 5, 8)) for (side in c(-1, 1)) {
    y <- log(exp(b * 0.2) + 1) + sd * c(0.5, -1, 0.3, 0.8, side * size, -side * size)
    z <- exact(y)
    r <- index_residuals(y, sd, 0.3, b)
    expect_identical(unique(r$reason), "")
    expect_gt(max(abs(z)), 2)
    expect_lt(max(abs(r$residual - z)), 5e-3, label = paste("size", side * size))
    # A choice: the same numbers.
    k <- c(2L, 4L, 5L)
    object <- index_model(y, sd, 0.3, b)
    some <- .opal_predict_index(object, k, setdiff(1:6, k), sd[k])
    expect_equal(some$residual, r$residual[k], tolerance = 1e-5)
    # The object is as it was.
    expect_identical(object$env$obs$index_obs, y)
  }
})

test_that("an index residual whose walk fails is blank, and its neighbours keep theirs", {
  y <- c(0.9, 0.5, 0.7, 2.1, 0.6)
  clean <- index_residuals(y, 0.2, 0.3, rep(1, 5))
  expect_gt(clean$residual[4], 2)
  # Above, below, and around the observed value, for each observation and for several.
  for (cells in list(1, 2, 4, 5, c(1, 5), c(2, 3, 4))) {
    for (range in list(c(0.3, Inf), c(-Inf, -0.3), c(-0.001, 0.001))) {
      failure <- function(x, on) {
        total <- 0
        for (k in cells) {
          d <- x[k] - y[k]
          inside <- (if (is.finite(range[1])) 0.5 + 0.5 * sign(d - range[1]) else 1) *
            (if (is.finite(range[2])) 0.5 + 0.5 * sign(range[2] - d) else 1)
          total <- total + on[k] * (if (k < 5) 1 - on[k + 1L] else 1) * inside
        }
        total
      }
      label <- paste("cells", toString(cells), "from", range[1], "to", range[2])
      r <- .opal_predict_index(index_model(y, 0.2, 0.3, rep(1, 5), failure = failure), 1:5,
                               integer(), rep(0.2, 5))
      expect_identical(r$reason, ifelse(1:5 %in% cells, .opal_reason$failed, ""), label = label)
      expect_true(all(is.na(r$residual[cells])))
      expect_equal(r$residual[-cells], clean$residual[-cells], tolerance = 1e-10, label = label)
    }
  }
})
