# Spec tests of opal #300: the likelihoods. Written from dev/ENGINE-SPEC.md (sections
# 3.4, 3.5, 6, 7, 8, 11, 12 row #300, 13) and dev/CONFIG-SPEC.md (5.10, 5.9, 5.12),
# before the code existed. Every call to the code is in helper-spec-300.R, which now runs
# a stand-in. Expected values are arithmetic written here.

s300_equal <- function(x, y, tolerance = 1e-10, label = NULL) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance,
               label = label)
}

# Index residuals against the exact ones: absolute, on the normal scale. The data are
# normal, so the Laplace approximation is exact and what differs is numerical.
s300_near <- function(x, y, label = NULL) {
  expect_true(length(x) == length(y) && all(abs(x - y) < 1e-4), label = paste(c(label,
    "largest difference", format(max(abs(x - y)), digits = 3)), collapse = " "))
}

# Densities by hand.
h_mult <- function(x, p) {          # lgamma(n + 1) - sum lgamma(x + 1) + sum x log p
  k <- x > 0
  lgamma(sum(x) + 1) - sum(lgamma(x + 1)) + sum(x[k] * log(p[k]))
}
h_dm <- function(x, p, theta) {     # R30's form, every cell
  n <- sum(x)
  lgamma(n + 1) - sum(lgamma(x + 1)) + lgamma(theta) - lgamma(n + theta) +
    sum(lgamma(x + theta * p) - lgamma(theta * p))
}
h_dir <- function(q, conc) {
  lgamma(sum(conc)) - sum(lgamma(conc)) + sum((conc - 1) * log(q))
}
# Every split of n fish into K bins.
h_outcomes <- function(n, K) {
  g <- as.matrix(expand.grid(rep(list(0:n), K)))
  unname(g[rowSums(g) == n, , drop = FALSE])
}

# Index --------------------------------------------------------------------------------

test_that("section 6, index: prediction, sigma and term by hand", {
  V <- c(100, 200, 50)
  value <- c(1.2, 2.0, 0.4)
  sd_log <- c(0.1, 0.2, 0.3)
  r <- s300_index(V, value, sd_log, creep = 0.05, creep_step = c(0, 1, 2), omega = 0.8,
                  tau = 0.15, q = 0.01)
  # log(1 + c * step) + omega * log V + log q: the multiplier is linear, not compounded,
  # and omega acts on V only.
  pred <- c(log(1) + 0.8 * log(100), log(1.05) + 0.8 * log(200),
            log(1.10) + 0.8 * log(50)) + log(0.01)
  sigma <- sqrt(c(0.01, 0.04, 0.09) + 0.0225)
  z <- (log(value) - pred) / sigma
  term <- log(sigma) + 0.5 * log(2 * pi) + z^2 / 2     # no 1 / value: log scale
  s300_equal(r$pred, pred)
  s300_equal(r$terms, term)
  # Second route.
  s300_equal(r$terms, -dnorm(log(value), pred, sigma, log = TRUE))
})

test_that("R37: centred catchability (legacy) takes log mean exp off before q", {
  V <- c(10, 20, 60)
  r <- s300_index(V, c(1, 1, 1), c(0.2, 0.2, 0.2), q = 2, centred = TRUE)
  # centre = log(mean(V)) = log 30 (not the mean of the logs).
  pred <- log(V / 30) + log(2)
  s300_equal(r$pred, pred)
  s300_equal(r$terms, -dnorm(0, pred, 0.2, log = TRUE))
  # Uncentred: q times the vulnerable quantity.
  s300_equal(s300_index(V, c(1, 1, 1), c(0.2, 0.2, 0.2), q = 2)$pred, log(2 * V))
})

test_that("section 6: lambda multiplies an index term, 0 and 0.5 too", {
  one <- -dnorm(log(3), log(2), 0.25, log = TRUE)
  for (l in c(0, 1, 0.5)) {
    s300_equal(s300_index(2, 3, 0.25, lambda = l)$terms, l * one, label = paste("lambda", l))
  }
})

# The prediction -----------------------------------------------------------------------

# Two partitions, two ages, three length bins, two sample bins (bins 1-2 and 3).
s300_A <- cbind(c(10, 30), c(5, 15))
s300_key <- list(matrix(c(0.7, 0.3, 0, 0.1, 0.4, 0.5), 3),
                 matrix(c(0.2, 0.8, 0, 0, 0.2, 0.8), 3))
s300_rebin <- rbind(c(1, 1, 0), c(0, 0, 1))
# Partition 1: (7 + 3, 3 + 12, 0 + 15) = (10, 15, 15). Partition 2: (1 + 0, 4 + 3, 0 + 12)
# = (1, 7, 12). Sum (11, 22, 27). Sample bins: y = (33, 27), sum 60.

test_that("section 6: key per partition, summed, rebinned; R32 both presets", {
  a <- 0.01
  # Default: (y / 60 + a) / (1 + 2 a).
  s300_equal(s300_expected(s300_A, s300_key, s300_rebin, a),
             (c(33, 27) / 60 + 0.01) / 1.02)
  # Legacy: (y + a) / sum(y + a) = (33.01, 27.01) / 60.02.
  s300_equal(s300_expected(s300_A, s300_key, s300_rebin, a, legacy = TRUE),
             c(33.01, 27.01) / 60.02)
  for (legacy in c(FALSE, TRUE)) {
    s300_equal(sum(s300_expected(s300_A, s300_key, s300_rebin, a, legacy)), 1)
  }
})

test_that("#352: default preset independent of the number unit; legacy is not", {
  p <- s300_expected(s300_A, s300_key, s300_rebin, 0.1)
  s300_equal(s300_expected(1000 * s300_A, s300_key, s300_rebin, 0.1), p)
  s300_equal(s300_expected(1000 * s300_A, s300_key, s300_rebin, 0.1, legacy = TRUE),
             c(33000.1, 27000.1) / 60000.2)
})

test_that("R32: an all-zero prediction is uniform, also without a constant", {
  zero <- matrix(0, 2, 2)
  for (legacy in c(FALSE, TRUE)) {
    for (a in c(0, 1e-8, 0.1)) {
      s300_equal(s300_expected(zero, s300_key, s300_rebin, a, legacy), c(0.5, 0.5),
                 label = paste("legacy", legacy, "a", a))
    }
  }
  # The guard changes an ordinary prediction by less than rounding.
  s300_equal(s300_expected(s300_A, s300_key, s300_rebin, 0), c(33, 27) / 60, 1e-15)
})

test_that("#300: an all-zero prediction gives a finite objective and gradient", {
  for (legacy in c(FALSE, TRUE)) {
    for (d in c("multinomial", "dirichlet_multinomial", "dirichlet")) {
      x <- if (d == "dirichlet") c(0.2, 0.3, 0.5) else c(2, 0, 3)
      theta <- if (d == "multinomial") NA else 4
      r <- s300_comp_gradient(x, c(1, 2, 3), theta, 1e-8, d, legacy, scale = 0)
      expect_true(all(is.finite(r$value)) && all(is.finite(r$gradient)),
                  label = paste(d, "legacy", legacy))
    }
  }
})

# Densities ----------------------------------------------------------------------------

test_that("multinomial: unrounded counts, all constants", {
  p <- c(0.2, 0.5, 0.3)
  x <- c(1.5, 2.25, 0.75)                                        # n = 4.5
  want <- lgamma(5.5) - lgamma(2.5) - lgamma(3.25) - lgamma(1.75) +
    1.5 * log(0.2) + 2.25 * log(0.5) + 0.75 * log(0.3)
  s300_equal(s300_logdens(x, 4.5, p, distribution = "multinomial"), want)
  s300_equal(s300_logdens(c(2, 1, 1), 4, p, distribution = "multinomial"),
             dmultinom(c(2, 1, 1), prob = p, log = TRUE))
})

test_that("Dirichlet-multinomial: the saturating form, on unrounded data as SS3", {
  p <- c(0.2, 0.5, 0.3)
  x <- c(1.5, 2.25, 0.75)
  theta <- 6                                                     # theta p = 1.2, 3, 1.8
  want <- lgamma(5.5) - lgamma(2.5) - lgamma(3.25) - lgamma(1.75) +
    lgamma(6) - lgamma(10.5) +
    lgamma(2.7) - lgamma(1.2) + lgamma(5.25) - lgamma(3) + lgamma(2.55) - lgamma(1.8)
  s300_equal(s300_logdens(x, 4.5, p, theta, "dirichlet_multinomial"), want)
  # SS3 CompError 2 written per observed proportion o = x / n: the same number.
  n <- 4.5
  o <- x / n
  ss3 <- lgamma(n + 1) - sum(lgamma(n * o + 1)) + lgamma(theta) - lgamma(n + theta) +
    sum(lgamma(n * o + theta * p) - lgamma(theta * p))
  s300_equal(s300_logdens(x, n, p, theta, "dirichlet_multinomial"), ss3)
})

test_that("Dirichlet-multinomial on whole counts equals RTMBdist::ddirmult", {
  skip_if_not_installed("RTMBdist")
  p <- c(0.1, 0.6, 0.3)
  x <- c(3, 0, 2)
  s300_equal(s300_logdens(x, 5, p, 2.5, "dirichlet_multinomial"),
             RTMBdist::ddirmult(x, size = 5, alpha = 2.5 * p, log = TRUE), 1e-8)
})

test_that("Dirichlet: proportions, concentration n theta p", {
  p <- c(0.2, 0.5, 0.3)
  q <- c(0.25, 0.45, 0.3)
  # n = 8, theta = 1.5: concentrations (2.4, 6, 3.6), sum 12.
  want <- lgamma(12) - lgamma(2.4) - lgamma(6) - lgamma(3.6) +
    1.4 * log(0.25) + 5 * log(0.45) + 2.6 * log(0.3)
  s300_equal(s300_logdens(q, 8, p, 1.5, "dirichlet"), want)
  s300_equal(s300_logdens(q, 8, p, 1.5, "dirichlet"), h_dir(q, c(2.4, 6, 3.6)))
  # Two bins: a beta density.
  s300_equal(s300_logdens(c(0.3, 0.7), 4, c(0.6, 0.4), 2, "dirichlet"),
             dbeta(0.3, 4.8, 3.2, log = TRUE))
  total <- integrate(function(u) {
    vapply(u, function(v) exp(s300_logdens(c(v, 1 - v), 4, c(0.6, 0.4), 2, "dirichlet")), 1)
  }, 0, 1, rel.tol = 1e-10)$value
  s300_equal(total, 1, 1e-6)
})

test_that("R31: empty bins contribute exactly 0, also where p is 0", {
  # A count of 0 in a bin with p = 0 (add_to_comp 0) is not NaN.
  x <- c(3, 0, 2)
  p <- c(0.4, 0, 0.6)
  # 5! / (3! 2!) = 10.
  s300_equal(s300_logdens(x, 5, p, distribution = "multinomial"),
             log(10) + 3 * log(0.4) + 2 * log(0.6))
  s300_equal(s300_logdens(x, 5, c(0.4, 0.1, 0.5), distribution = "multinomial"),
             log(10) + 3 * log(0.4) + 2 * log(0.5))
  # Dirichlet-multinomial: the empty bin's two lgamma cancel; theta = 10.
  s300_equal(s300_logdens(x, 5, c(0.4, 0.1, 0.5), 10, "dirichlet_multinomial"),
             log(10) + lgamma(10) - lgamma(15) + lgamma(7) - lgamma(4) + lgamma(7) - lgamma(5))
})

test_that("a sample in one bin, and n below 0.5, are fitted as given", {
  p <- c(0.2, 0.5, 0.3)
  s300_equal(s300_logdens(c(0, 7, 0), 7, p, distribution = "multinomial"), 7 * log(0.5))
  # 7 fish in bin 2, theta = 4: theta p_2 = 2.
  s300_equal(s300_logdens(c(0, 7, 0), 7, p, 4, "dirichlet_multinomial"),
             lgamma(4) - lgamma(11) + lgamma(9) - lgamma(2))
  x <- 0.4 * c(0.25, 0.75, 0)                                    # n = 0.4
  s300_equal(s300_logdens(x, 0.4, p, distribution = "multinomial"),
             lgamma(1.4) - lgamma(1.1) - lgamma(1.3) + 0.1 * log(0.2) + 0.3 * log(0.5))
  s300_equal(s300_logdens(x, 0.4, p, 4, "dirichlet_multinomial"), h_dm(x, p, 4))
})

# Every count of small cases -----------------------------------------------------------

test_that("1, 2 and 3 fish in 3 bins: probabilities sum to 1, means and variances", {
  p <- c(0.6, 0.3, 0.1)
  for (n in 1:3) {
    o <- h_outcomes(n, 3)
    expect_equal(nrow(o), choose(n + 2, 2))
    for (d in list(list("multinomial", NA), list("dirichlet_multinomial", 0.4),
                   list("dirichlet_multinomial", 3), list("dirichlet_multinomial", 1e4))) {
      pr <- exp(apply(o, 1, function(x) s300_logdens(x, n, p, d[[2]], d[[1]])))
      label <- paste(d[[1]], d[[2]], "n", n)
      s300_equal(sum(pr), 1, label = label)
      mean <- colSums(o * pr)
      var <- colSums(o^2 * pr) - mean^2
      # Effective n = n (1 + theta) / (n + theta): the variance is n^2 / that one.
      v <- n * p * (1 - p)
      if (!is.na(d[[2]])) v <- v * (n + d[[2]]) / (1 + d[[2]])
      s300_equal(mean, n * p, 1e-8, label = paste("mean", label))
      s300_equal(var, v, 1e-8, label = paste("variance", label))
      # And each outcome.
      want <- apply(o, 1, function(x) {
        if (is.na(d[[2]])) dmultinom(x, prob = p) else exp(h_dm(x, p, d[[2]]))
      })
      s300_equal(pr, want, 1e-8, label = paste("outcomes", label))
    }
  }
})

# The data side ------------------------------------------------------------------------

s300_edges <- c(10, 20, 30, 40, 50, 60)          # five bins of 10
s300_count <- c(2, 8, 20, 6, 4)                  # 40 fish

test_that("n_cap is applied first, then var_adjust", {
  s <- s300_sample(s300_count, s300_edges, n_cap = 30, var_adjust = 2, add_to_comp = 0)
  s300_equal(s$n, 15)                            # min(40, 30) / 2, not min(40 / 2, 30)
  s300_equal(s$obs, 15 * s300_count / 40)
  s300_equal(s300_sample(s300_count, s300_edges, var_adjust = 4)$n, 10)
  s300_equal(s300_sample(s300_count, s300_edges, n_cap = 100, var_adjust = 0.5)$n, 80)
  s300_equal(s300_sample(s300_count, s300_edges)$n, 40)
})

test_that("R54: add_to_comp on the observed side, per likelihood and preset", {
  a <- 0.01
  o <- s300_count / 40                           # (.05, .2, .5, .15, .1)
  once <- (o + 0.01) / 1.05                      # (o + a) / (1 + 5 a)
  twice <- (once + 0.01) / 1.05
  obs <- function(d, legacy) {
    s300_sample(s300_count, s300_edges, distribution = d, add_to_comp = a, legacy = legacy)
  }
  for (legacy in c(FALSE, TRUE)) {
    s300_equal(obs("multinomial", legacy)$obs, 40 * once)
  }
  s300_equal(obs("dirichlet", FALSE)$obs, once)
  s300_equal(obs("dirichlet", TRUE)$obs, twice)
  # Dirichlet-multinomial: not added under the default preset.
  s300_equal(obs("dirichlet_multinomial", FALSE)$obs, s300_count)
  # Legacy: added, times n, then rounded by largest remainders. With a = 0.1:
  # (o + .1) / 1.5 * 40 = (4, 8, 16, 6.667, 5.333): 39 whole, the one left to .667.
  s <- s300_sample(s300_count, s300_edges, distribution = "dirichlet_multinomial",
                   add_to_comp = 0.1, legacy = TRUE)
  s300_equal(s$obs, c(4, 8, 16, 7, 5))
  s300_equal(s$n, 40)
})

test_that("R56: default keeps the counts unrounded, legacy rounds by largest remainders", {
  count <- c(3.6, 2.7, 3.7)                      # n = 10, then var_adjust 4: n = 2.5
  d <- s300_sample(count, c(0, 1, 2, 3), distribution = "dirichlet_multinomial",
                   var_adjust = 4, add_to_comp = 0)
  s300_equal(d$n, 2.5)
  s300_equal(d$obs, c(0.9, 0.675, 0.925))
  # floor(2.5 + 0.5) = 3 fish (not round(2.5) = 2). 3 o = (1.08, .81, 1.11): floors
  # (1, 0, 1), the one left to the largest remainder, .81.
  l <- s300_sample(count, c(0, 1, 2, 3), distribution = "dirichlet_multinomial",
                   var_adjust = 4, add_to_comp = 0, legacy = TRUE)
  s300_equal(l$n, 3)
  s300_equal(l$obs, c(1, 1, 1))
  # n below 0.5 rounds to no fish: skipped by the legacy preset only.
  expect_null(s300_sample(count, c(0, 1, 2, 3), distribution = "dirichlet_multinomial",
                          var_adjust = 25, legacy = TRUE))
  s300_equal(s300_sample(count, c(0, 1, 2, 3), distribution = "dirichlet_multinomial",
                         var_adjust = 25)$n, 0.4)
  s300_equal(s300_sample(count, c(0, 1, 2, 3), var_adjust = 25, legacy = TRUE)$n, 0.4)
})

test_that("R56: whole counts for residuals keep floor(n + 0.5) fish", {
  # n = 4.5 gives 5: 5 (.36, .27, .37) = (1.8, 1.35, 1.85); floors (1, 1, 1), the two
  # left to .85 and .8.
  s300_equal(s300_whole(4.5 * c(0.36, 0.27, 0.37), 4.5), c(2, 1, 2))
  # n = 10 and (.14, .14, .14, .58): 1.4, 1.4, 1.4, 5.8 gives floors 8, the two left to
  # .8 and to one of the .4 (which, is not specified): the total stays 10.
  x <- s300_whole(10 * c(0.14, 0.14, 0.14, 0.58), 10)
  s300_equal(sum(x), 10)
  s300_equal(x[4], 6)
  # (1.3, 1.3, 1.3, 6.1): cell by cell gives 9 fish.
  expect_equal(sum(s300_whole(10 * c(0.13, 0.13, 0.13, 0.61), 10)), 10)
  s300_equal(s300_whole(c(0.2, 0.2), 0.4), c(0, 0))
})

test_that("tails \"accumulate\": fish outside go to the end bins, both sides", {
  # min_size 20 and max_size 40 (lower edges): bins 20-30, 30-40, 40-50 are kept.
  s <- s300_sample(s300_count, s300_edges, min_size = 20, max_size = 40, add_to_comp = 0)
  s300_equal(s$edges, c(20, 30, 40, 50))
  s300_equal(s$n, 40)
  s300_equal(s$obs, c(2 + 8, 20, 6 + 4))
  y <- c(1, 2, 3, 4, 5)
  s300_equal(drop(s$rebin %*% y), c(1 + 2, 3, 4 + 5))
})

test_that("tails \"truncate\": dropped on both sides, n of the fish inside", {
  s <- s300_sample(s300_count, s300_edges, min_size = 20, max_size = 40, add_to_comp = 0,
                   tails = "truncate")
  s300_equal(s$n, 34)                            # 8 + 20 + 6
  s300_equal(s$obs, c(8, 20, 6))
  s300_equal(drop(s$rebin %*% c(1, 2, 3, 4, 5)), c(2, 3, 4))
  # n of those inside, before n_cap and var_adjust.
  s <- s300_sample(s300_count, s300_edges, min_size = 20, max_size = 40, tails = "truncate",
                   n_cap = 36, var_adjust = 2)
  s300_equal(s$n, 17)
  # None inside: the sample is not used.
  expect_null(s300_sample(c(5, 0, 0, 0, 3), s300_edges, min_size = 20, max_size = 40,
                          tails = "truncate"))
})

test_that("legacy \"truncate\": observed fish pooled, predicted ones dropped", {
  s <- s300_sample(s300_count, s300_edges, min_size = 20, max_size = 40, add_to_comp = 0,
                   tails = "truncate", legacy = TRUE)
  s300_equal(s$n, 40)
  s300_equal(s$obs, c(10, 20, 10))
  s300_equal(drop(s$rebin %*% c(1, 2, 3, 4, 5)), c(2, 3, 4))
})

test_that("weight compositions: the length grid in weight, overlap within a model bin", {
  # Length edges (1, 2, 3) with W = L^3 are weight edges (1, 8, 27). Sample bins (1, 4.5]
  # and (4.5, 27]: half of the first model bin (3.5 of 7), then its other half and the
  # second model bin.
  s <- s300_sample(c(3, 7), c(1, 4.5, 27), model_edges = c(1, 8, 27), add_to_comp = 0)
  s300_equal(s$rebin, rbind(c(0.5, 0), c(0.5, 1)))
  s300_equal(s$obs, c(3, 7))
  # Then as for lengths: key %*% A, rebinned. at_length = (4, 6): y = (2, 8).
  s300_equal(s300_expected(c(4, 6), list(diag(2)), s$rebin, 0), c(0.2, 0.8))
})

test_that("use = FALSE leaves data out; lambda is carried by each record and weight", {
  bio <- engine_biology()
  cfg <- engine_config(bio, engine_data(fleets = c("alpha_f", "beta_f")))
  all <- s300_records(cfg)
  off <- s300_quiet(weights(cfg, "length_composition", "alpha_f", use = FALSE))
  off <- s300_quiet(weights(off, "length_composition", "beta_f", lambda = 0.5))
  off <- s300_quiet(weights(off, "index", "cpue", lambda = 0))
  off <- s300_quiet(weights(off, "recruitment", use = FALSE))
  off <- s300_quiet(weights(off, "initial_recruitment", lambda = 0.5))
  off <- s300_quiet(weights(off, "penalty", use = FALSE))
  r <- s300_records(off)
  # Five years of each fleet.
  expect_equal(c(nrow(all$compositions), nrow(r$compositions)), c(10L, 5L))
  s300_equal(r$compositions$lambda, rep(0.5, 5))
  s300_equal(r$index$lambda, rep(0, 5))
  expect_equal(nrow(s300_records(s300_quiet(weights(cfg, "index", "cpue",
                                                    use = FALSE)))$index), 0L)
  expect_equal(unname(unlist(r$weights[c("recruitment", "initial_recruitment", "prior",
                                         "penalty")])), c(0, 0.5, 1, 0))
})

# Recruitment, priors, penalty ---------------------------------------------------------

test_that("R33: recruitment and initial deviations are N(0, sigma_r), with constants", {
  z <- c(0.3, -1.2, 0, 0.5)
  s <- 0.6
  want <- 4 * log(0.6) + 4 * 0.5 * log(2 * pi) + sum(z^2) / (2 * 0.36)
  s300_equal(s300_recruitment(z, s), want)
  s300_equal(s300_recruitment(z, s), -sum(dnorm(z, 0, s, log = TRUE)))
  s300_equal(s300_initial(z[1:2], s),
             2 * log(0.6) + log(2 * pi) + (0.09 + 1.44) / 0.72)
  s300_equal(s300_initial(numeric(0), s), 0)
  for (l in c(0, 0.5)) {
    s300_equal(s300_recruitment(z, s, lambda = l), l * want)
    s300_equal(s300_initial(z, s, lambda = l), l * want)
  }
})

test_that("R35: the bias adjustment does not enter the density", {
  z <- c(0.3, -1.2)
  for (b in list(c(0, 0), c(1, 1), c(0.4, 0.8))) {
    s300_equal(s300_recruitment(z, 0.6, b = b), -sum(dnorm(z, 0, 0.6, log = TRUE)))
    s300_equal(s300_initial(z, 0.6, b = b), -sum(dnorm(z, 0, 0.6, log = TRUE)))
  }
})

test_that("priors: each form on the estimation scale, without a Jacobian", {
  # Normal at 2.5 about 2, SD 0.5: z = 1.
  s300_equal(s300_prior(2.5, "normal", 2, 0.5), log(0.5) + 0.5 * log(2 * pi) + 0.5)
  # Student, 3 df, location 1, scale 2, at 4: z = 1.5.
  s300_equal(s300_prior(4, "student", 1, 2),
             -(lgamma(2) - lgamma(1.5) - 0.5 * log(3 * pi) - log(2) - 2 * log(1 + 2.25 / 3)))
  s300_equal(s300_prior(4, "student", 1, 2), -(dt(1.5, 3, log = TRUE) - log(2)))
  # Beta with mean 0.7 and precision 10: shapes 7 and 3, at 0.6.
  s300_equal(s300_prior(0.6, "beta", 0.7, 10),
             -(lgamma(10) - lgamma(7) - lgamma(3) + 6 * log(0.6) + 2 * log(0.4)))
  s300_equal(s300_prior(0.6, "beta", 0.7, 10), -dbeta(0.6, 7, 3, log = TRUE))
})

test_that("priors: prior_lambda, use and the component's lambda", {
  d <- -dnorm(c(1, 2, 3), 0, 1, log = TRUE)
  s300_equal(s300_prior(c(1, 2, 3), "normal", 0, 1, lambda = c(1, 0.5, 0)),
             d[1] + 0.5 * d[2])
  s300_equal(s300_prior(c(1, 2, 3), "normal", 0, 1, use = c(TRUE, FALSE, TRUE)), d[1] + d[3])
  for (l in c(0, 1, 0.5)) {
    s300_equal(s300_prior(c(1, 2, 3), "normal", 0, 1, lambda = c(1, 0.5, 1), lambda_prior = l),
               l * (d[1] + 0.5 * d[2] + d[3]))
  }
})

test_that("penalty: the walk's penalties times lambda", {
  for (l in c(0, 1, 0.5)) s300_equal(s300_penalty(c(2, 3.5), l), l * 5.5)
})

# Priors of a configuration: table values converted to the estimation scale ------------

# Two fleets with initial F, every prior removed but those the test sets.
s300_config <- function(preset = "default", fleets = c("alpha_f", "beta_f")) {
  cfg <- engine_config_at_age()
  if (!identical(fleets, c("a", "b"))) {
    bio <- engine_biology(weight = data.frame(age = 1:6, value = 1:6))
    cfg <- engine_config(bio, engine_data(fleets = fleets, compositions = FALSE))
    cfg <- s300_quiet(form(cfg, "selectivity_age", form = "logistic"))
    cfg <- engine_no_grid(cfg)
  }
  cfg <- s300_quiet(initial_state(cfg, initial_f = setNames(c(0.1, 0.1), fleets)))
  cfg$parameters$prior <- "none"
  cfg$parameters$prior_par1 <- cfg$parameters$prior_par2 <- NA_real_
  cfg$parameters$estimate[cfg$parameters$parameter == "initial_f"] <- TRUE
  cfg
}
s300_set_prior <- function(cfg, parameter, par1, par2, prior = "lognormal", target = NULL) {
  k <- cfg$parameters$parameter == parameter &
    (if (is.null(target)) TRUE else cfg$parameters$target %in% target)
  cfg$parameters$prior[k] <- prior
  cfg$parameters$prior_par1[k] <- par1
  cfg$parameters$prior_par2[k] <- par2
  cfg
}

test_that("CONFIG-SPEC 5.9: a lognormal prior is a normal one on the log", {
  cfg <- s300_set_prior(s300_config(), "B0", 1000, 0.5)
  b0 <- cfg$parameters$init[cfg$parameters$parameter == "B0"]
  # Median 1000, SD 0.5 of the log; the value is log B0 moved by 0.3.
  s300_equal(s300_prior_of(cfg, shift = 0.3),
             -dnorm(log(b0) + 0.3, log(1000), 0.5, log = TRUE), 1e-8)
  # prior_lambda, and the component's weight and use.
  half <- cfg
  half$parameters$prior_lambda[half$parameters$parameter == "B0"] <- 0.5
  s300_equal(s300_prior_of(half), -0.5 * dnorm(log(b0), log(1000), 0.5, log = TRUE), 1e-8)
  w <- s300_quiet(weights(cfg, "prior", lambda = 0.25))
  s300_equal(s300_prior_of(w), -0.25 * dnorm(log(b0), log(1000), 0.5, log = TRUE), 1e-8)
  s300_equal(s300_prior_of(s300_quiet(weights(cfg, "prior", use = FALSE))), 0)
})

test_that("R57: a shared value counts once under the default preset", {
  cfg <- s300_set_prior(s300_config(), "initial_f", 0.2, 0.5)
  one <- -dnorm(log(0.1), log(0.2), 0.5, log = TRUE)     # annual model: log(F * 1)
  s300_equal(s300_prior_of(cfg), 2 * one, 1e-8)
  cfg$parameters$share[cfg$parameters$parameter == "initial_f"] <- "f"
  s300_equal(s300_prior_of(cfg), one, 1e-8)
  expect_equal(s300_prior_count(cfg, "log_init_F_f"), 1)
})

test_that("R57: setup stops and names both rows when one label has two priors", {
  cfg <- s300_set_prior(s300_config(), "initial_f", 0.2, 0.5, target = "alpha_f")
  cfg <- s300_set_prior(cfg, "initial_f", 0.3, 0.5, target = "beta_f")
  cfg$parameters$share[cfg$parameters$parameter == "initial_f"] <- "f"
  e <- tryCatch(s300_setup(cfg), error = conditionMessage)
  expect_type(e, "character")
  expect_match(paste(e, collapse = " "), "alpha_f")
  expect_match(paste(e, collapse = " "), "beta_f")
})

test_that("R57: a mirror by by_mirror() has one version and one term, both presets", {
  for (preset in c("default", "legacy")) {
    cfg <- s300_config()
    if (preset == "legacy") cfg$settings$value[cfg$settings$setting == "preset"] <- list("legacy")
    k <- cfg$parameters$quantity == "selectivity_age"
    cfg$parameters$prior[k] <- "normal"
    cfg$parameters$prior_par1[k] <- cfg$parameters$init[k]
    cfg$parameters$prior_par2[k] <- 1
    n <- sum(k) / 2                                      # the slots of one version
    expect_equal(s300_prior_count(cfg, "par_sel"), 2 * n, label = preset)
    m <- s300_quiet(vary(cfg, "selectivity_age", "beta_f", by = by_mirror("alpha_f")))
    expect_equal(s300_prior_count(m, "par_sel"), n, label = preset)
  }
})

test_that("R57: the legacy preset keeps a term per element of an imported shared value", {
  i <- opaka_inputs()
  par <- i$parameters
  par$par_sel[2, ] <- par$par_sel[1, ]                   # fleets 1 and 2 share slots 1, 2
  map <- i$map
  level <- matrix(as.integer(map$par_sel), nrow(par$par_sel))
  shared <- !is.na(level[1, ])
  level[2, shared] <- level[1, shared]
  map$par_sel <- factor(level)
  cal <- list(first_year = i$data$first_yr, dt = 1)
  from <- function(m) s300_quiet(opal_from_legacy(i$data, cal, parameters = par, map = m))
  apart <- i$map
  # The same numbers with nothing shared: every prior as above, one per element.
  s300_equal(s300_prior_of(from(map)), s300_prior_of(from(apart)), 1e-8)
  expect_equal(s300_prior_count(from(map), "par_sel"), length(par$par_sel))
})

# The objective ------------------------------------------------------------------------

s300_model <- function() {
  p <- c(0.2, 0.5, 0.3)
  list(index = list(list(V = c(10, 20), value = c(1.1, 1.9), sd_log = c(0.2, 0.3), q = 0.1),
                    list(V = 5, value = 4, sd_log = 0.25, q = 1, lambda = 0.5)),
       compositions = list(
         # Two length samples of one fleet and step, one of another fleet with another
         # distribution, and a weight sample.
         list(component = "length_composition", x = c(2, 0, 3), n = 5, p = p,
              distribution = "multinomial", lambda = 1),
         list(component = "length_composition", x = c(1.5, 2.25, 0.75), n = 4.5, p = p,
              theta = 6, distribution = "dirichlet_multinomial", lambda = 0.5),
         list(component = "length_composition", x = c(0.25, 0.45, 0.3), n = 8, p = p,
              theta = 1.5, distribution = "dirichlet", lambda = 1),
         list(component = "weight_composition", x = c(0, 1, 0), n = 1, p = p,
              distribution = "multinomial", lambda = 2)),
       z = c(0.3, -0.2), sigma_r = 0.6, init_dev = 0.4,
       prior = list(x = c(1, 2), distribution = "normal", par1 = 0, par2 = 2),
       penalty = c(0.7, 0.05), lambda = list())
}
s300_terms_by_hand <- function() {
  p <- c(0.2, 0.5, 0.3)
  c(recruitment = -sum(dnorm(c(0.3, -0.2), 0, 0.6, log = TRUE)),
    initial_recruitment = -dnorm(0.4, 0, 0.6, log = TRUE),
    prior = -sum(dnorm(c(1, 2), 0, 2, log = TRUE)),
    penalty = 0.75,
    index = -sum(dnorm(log(c(1.1, 1.9)), log(c(1, 2)), c(0.2, 0.3), log = TRUE)) -
      0.5 * dnorm(log(4), log(5), 0.25, log = TRUE),
    length_composition = -(h_mult(c(2, 0, 3), p) +
                             0.5 * h_dm(c(1.5, 2.25, 0.75), p, 6) +
                             h_dir(c(0.25, 0.45, 0.3), 12 * p)),
    weight_composition = -2 * log(0.5))
}
s300_names <- c("recruitment", "initial_recruitment", "prior", "penalty", "index",
                "length_composition", "weight_composition")

test_that("the objective is the sum of its seven weighted terms", {
  r <- s300_objective(s300_model())
  expect_setequal(names(r$terms), s300_names)
  want <- s300_terms_by_hand()
  s300_equal(r$terms[s300_names], want[s300_names])
  s300_equal(r$objective, sum(want))
})

test_that("each term alone: the others' weights 0", {
  want <- s300_terms_by_hand()
  for (keep in s300_names) {
    m <- s300_model()
    m$lambda <- as.list(setNames(as.numeric(s300_names[1:4] == keep), s300_names[1:4]))
    if (keep != "index") for (i in seq_along(m$index)) m$index[[i]]$lambda <- 0
    for (i in seq_along(m$compositions)) {
      if (m$compositions[[i]]$component != keep) m$compositions[[i]]$lambda <- 0
    }
    s300_equal(s300_objective(m)$objective, want[[keep]], label = keep)
  }
})

test_that("R4: R options change neither the objective nor simulated data", {
  r <- s300_objective(s300_model())$objective
  set.seed(1)
  d <- s300_draw(5, c(2, 3, 5), 20, 4, 0.01, "dirichlet_multinomial")
  withr::local_options(digits = 3, OutDec = ",", scipen = -5, warn = 1)
  expect_identical(s300_objective(s300_model())$objective, r)
  set.seed(1)
  expect_identical(s300_draw(5, c(2, 3, 5), 20, 4, 0.01, "dirichlet_multinomial"), d)
})

test_that("gradient of the Dirichlet-multinomial and multinomial, unrounded data", {
  x <- c(1.5, 0, 0.75, 2)
  y <- c(3, 1, 4, 2)
  for (d in c("multinomial", "dirichlet_multinomial", "dirichlet")) {
    for (legacy in c(FALSE, TRUE)) {
      obs <- if (d == "dirichlet") c(0.1, 0.2, 0.3, 0.4) else x
      theta <- if (d == "multinomial") 1 else 3
      nll <- function(v) {
        z <- exp(v[1:4])
        p <- if (legacy) (z + 0.01) / sum(z + 0.01) else (z / sum(z) + 0.01) / 1.04
        -switch(d, multinomial = h_mult(obs, p),
                dirichlet_multinomial = h_dm(obs, p, exp(v[5])),
                dirichlet = h_dir(obs, 10 * exp(v[5]) * p))
      }
      at <- c(log(y), log(theta))
      num <- vapply(seq_along(at), function(i) {
        h <- replace(numeric(5), i, 1e-5)
        (nll(at + h) - nll(at - h)) / 2e-5
      }, 1)
      r <- s300_comp_gradient(obs, y, if (d == "multinomial") NA else theta, 0.01, d, legacy)
      s300_equal(r$value, nll(at), label = paste(d, legacy))
      s300_equal(r$gradient, num, 1e-6, label = paste("gradient", d, legacy))
    }
  }
})

# A sample whose whole prediction is in bin `hot`, without a constant.
s300_one_bin <- function(bins, hot, n, distribution = "multinomial", use = TRUE,
                         theta = if (distribution == "multinomial") NA else 5) {
  list(y = replace(numeric(bins), hot, 7), n = n, theta = theta,
       distribution = distribution, add_to_comp = 0, use = use)
}
# Simulation ---------------------------------------------------------------------------
# Frequencies of R = 20000 draws with a fixed seed against exact probabilities P: each
# within 5 sqrt(P (1 - P) / R). Under a correct code one outcome is further off with
# probability about 6e-7, so the bound holds for another random number stream; the
# errors looked for (another p) move several outcomes by more than 10 such SDs.
s300_freq <- function(draws, outcomes, P, label) {
  key <- apply(draws, 1, paste, collapse = " ")
  f <- vapply(apply(outcomes, 1, paste, collapse = " "), function(k) mean(key == k), 1)
  expect_equal(sum(f), 1, label = paste(label, "every draw is an outcome"))
  expect_true(all(abs(f - P) <= 5 * sqrt(P * (1 - P) / nrow(draws)) + 1e-12),
              label = paste(label, "frequencies; largest distance in SDs",
                            format(max(abs(f - P) / sqrt(P * (1 - P) / nrow(draws))), digits = 3)))
}

# By decision (2026-12-24) a fractional n is rounded up or down at random in simulation,
# with its fraction as the probability of rounding up: n = 2.4 gives 2 fish with
# probability 0.6 and 3 with 0.4. So each outcome of 2 or of 3 fish has that weight.
test_that("R56/R54: draws of each discrete likelihood, both presets, mixed over sizes", {
  y <- c(6, 3, 1)                                  # plain p = (.6, .3, .1)
  a <- 0.2                                         # large, to tell the two apart
  plain <- c(0.6, 0.3, 0.1)
  fitted <- (plain + 0.2) / 1.6                    # (.5, .3125, .1875)
  o <- rbind(h_outcomes(2, 3), h_outcomes(3, 3))
  w <- ifelse(rowSums(o) == 2, 0.6, 0.4)
  R <- 20000
  # Under the legacy preset y sums to 1 here, so that the constant in numbers, added by
  # mistake, would give `fitted` and not stay near `plain`.
  for (legacy in c(FALSE, TRUE)) {
    set.seed(300)
    d <- s300_draw(R, if (legacy) y / 10 else y, 2.4, NA, a, "multinomial", legacy)
    s300_freq(d, o, w * apply(o, 1, dmultinom, prob = plain), paste("multinomial", legacy))
  }
  # Dirichlet-multinomial, theta = 4: the fitted p under the default preset, the plain p
  # under the legacy one.
  set.seed(301)
  d <- s300_draw(R, y, 2.4, 4, a, "dirichlet_multinomial", FALSE)
  s300_freq(d, o, w * apply(o, 1, function(x) exp(h_dm(x, fitted, 4))), "DM default")
  set.seed(302)
  d <- s300_draw(R, y / 10, 2.4, 4, a, "dirichlet_multinomial", TRUE)
  s300_freq(d, o, w * apply(o, 1, function(x) exp(h_dm(x, plain, 4))), "DM legacy")
})

# The total of each of R = 20000 draws is one of the two whole numbers about n, the upper
# one in a share f = n - floor(n) of them, within 5 sqrt(f (1 - f) / R): 0.016 at f = 0.3
# and 0.017 at f = 0.4 (a correct code is further off with probability about 6e-7).
test_that("fractional n: 0.3 gives one fish in 3 of 10, 7.4 gives 7 or 8", {
  R <- 20000
  for (d in c("multinomial", "dirichlet_multinomial")) {
    for (legacy in c(FALSE, TRUE)) {
      for (case in list(c(n = 0.3, low = 0, f = 0.3), c(n = 7.4, low = 7, f = 0.4),
                        c(n = 34.99997, low = 34, f = 0.99997))) {
        set.seed(309)
        total <- rowSums(s300_draw(R, c(1, 2, 3), case[["n"]], 5, 1e-8, d, legacy))
        label <- paste(d, legacy, "n", case[["n"]])
        expect_true(all(total %in% (case[["low"]] + 0:1)), label = label)
        f <- case[["f"]]
        expect_lte(abs(mean(total == case[["low"]] + 1) - f), 5 * sqrt(f * (1 - f) / R),
                   label = paste("share rounded up,", label))
      }
    }
  }
})

test_that("a whole n is never changed", {
  set.seed(310)
  for (d in c("multinomial", "dirichlet_multinomial")) {
    for (n in c(1, 3, 35)) {
      x <- s300_draw(2000, c(1, 2, 3), n, 5, 1e-8, d)
      expect_true(all(x == round(x)) && all(rowSums(x) == n), label = paste(d, n))
    }
  }
})

# Sizes (0.3, 7.4, 2.5, 4, 11.9) sum to 26.1. The SD of the total is at most the sum of
# sqrt(f (1 - f)) = .458 + .490 + .5 + 0 + .3 = 1.75, whether or not the samples are
# rounded independently; the mean of M = 2000 sets is within 5 x 1.75 / sqrt(M) = 0.196.
# Nearest rounding gives 26, always up 28, the fraction the wrong way round 26.9.
test_that("the mean total over a set of samples is the sum of the sizes", {
  dm <- "dirichlet_multinomial"
  samples <- list(s300_one_bin(3, 1, 0.3), s300_one_bin(3, 2, 7.4, dm),
                  s300_one_bin(5, 3, 2.5), s300_one_bin(5, 4, 4, dm),
                  s300_one_bin(3, 3, 11.9))
  set.seed(311)
  # 400 models of 5 simulations each.
  sets <- replicate(400, s300_simulate_set(samples, times = 5)$comp_obs)
  total <- apply(matrix(sets, ncol = 2000), 2L, sum)
  expect_lte(abs(mean(total) - 26.1), 5 * 1.75 / sqrt(2000))
})

test_that("simulation: the same seed gives the same data, another seed other data", {
  sim <- function(seed) {
    set.seed(seed)
    list(s300_draw(20, c(1, 2, 3), 7.4, 5, 1e-8, "multinomial"),
         s300_draw(20, c(1, 2, 3), 0.3, 5, 1e-8, "dirichlet_multinomial"))
  }
  expect_identical(sim(1), sim(1))
  expect_false(identical(sim(1), sim(2)))
})

test_that("the fit's value and gradient draw no random number", {
  x <- c(1.5, 0, 0.75, 2.05)                       # n = 4.3
  fit <- function(seed) {
    set.seed(seed)
    before <- .Random.seed
    r <- list(s300_comp_gradient(x, c(3, 1, 4, 2), 3, 0.01, "multinomial"),
              s300_comp_gradient(x, c(3, 1, 4, 2), 3, 0.01, "dirichlet_multinomial"),
              s300_comp_gradient(x, c(3, 1, 4, 2), 3, 0.01, "dirichlet_multinomial", TRUE),
              s300_objective(s300_model()))
    expect_identical(.Random.seed, before, label = paste("seed", seed))
    r
  }
  expect_identical(fit(1), fit(2))
})

test_that("residuals keep the nearest whole number of fish, at every seed", {
  n <- c(0.3, 2.4, 2.5, 7.4, 7.6, 34.99997)
  want <- c(0, 2, 3, 7, 8, 35)
  for (seed in 1:20) {
    set.seed(seed)
    before <- .Random.seed
    got <- vapply(n, function(m) sum(s300_whole(m * c(0.2, 0.3, 0.5), m)), 1)
    s300_equal(got, want, label = paste("seed", seed))
    expect_identical(.Random.seed, before)
  }
})

test_that("R54: the Dirichlet is drawn from the density as fitted, values above 0", {
  y <- c(6, 3, 1)
  R <- 20000
  # Default: (y / 10 + a) / (1 + 3 a); legacy: (y + a) / sum(y + a). a = 0.5.
  for (legacy in c(FALSE, TRUE)) {
    p <- if (legacy) c(6.5, 3.5, 1.5) / 11.5 else c(1.1, 0.8, 0.6) / 2.5
    set.seed(304)
    d <- s300_draw(R, y, 10, 2, 0.5, "dirichlet", legacy)     # concentration 20 p
    # Mean p, variance p (1 - p) / 21; 5 SDs of the mean of R draws.
    expect_true(all(abs(colMeans(d) - p) < 5 * sqrt(p * (1 - p) / 21 / R)),
                label = paste("mean", legacy))
    # Relative, variance by variance: they are about 0.01, and testthat would compare
    # numbers below `tolerance` by their absolute difference. A Dirichlet drawn without n
    # (concentration 2 p) has 7 times the variance.
    expect_true(all(abs(apply(d, 2, var) / (p * (1 - p) / 21) - 1) < 0.08),
                label = paste("variance", legacy))
    expect_true(all(abs(rowSums(d) - 1) < 1e-10))
  }
  set.seed(305)
  d <- s300_draw(200, c(1, 1e-12, 1), 1, 1, 0, "dirichlet")
  expect_true(all(d > 0))
})

test_that("R32/R18: a prediction of 0 everywhere is drawn from the uniform one", {
  set.seed(306)
  d <- s300_draw(20000, c(0, 0, 0), 2, NA, 1e-8, "multinomial", TRUE)
  o <- h_outcomes(2, 3)
  s300_freq(d, o, apply(o, 1, dmultinom, prob = rep(1 / 3, 3)), "uniform")
})

test_that("simulation of deviations and index values", {
  # N = 20000 draws: the mean within 5 sd / sqrt(N), the SD within 3% (its SD is 0.5%).
  set.seed(307)
  d <- s300_draw_deviations(20000, 3, 0.8, b = c(1, 1, 0.5))
  expect_true(all(abs(colMeans(d)) < 5 * 0.8 / sqrt(20000)))
  expect_true(all(abs(apply(d, 2, sd) / 0.8 - 1) < 0.03))
  pred <- c(0.5, -1)
  set.seed(308)
  d <- s300_draw_index(20000, pred, c(0.1, 0.3), tau = 0.4)
  sigma <- sqrt(c(0.01, 0.09) + 0.16)
  expect_true(all(abs(colMeans(d) - pred) < 5 * sigma / sqrt(20000)))
  expect_true(all(abs(apply(d, 2, sd) / sigma - 1) < 0.03))
})

# A whole set of samples at once (#403). With the constant 0 and all of the prediction in
# one bin, the draw is known whatever the random numbers: floor(n + 0.5) fish in that
# bin, a fractional n rounded up or down at random. Each sample has its own bin and size,
# so a sample in another's cells shows.
# `fish`: the total of each sample that has a record, named by its position; two values
# where the size is rounded at random and either may come.
s300_check_set <- function(samples, fish) {
  for (legacy in c(FALSE, TRUE)) {
    set.seed(403)
    r <- s300_simulate_set(samples, legacy)
    used <- as.integer(names(fish))
    expect_setequal(r$records$sample, used)
    expect_length(r$comp_obs, sum(vapply(samples[used], function(s) length(s$y), 1L)))
    for (i in used) {
      k <- r$records[r$records$sample == i, ]
      got <- as.numeric(r$comp_obs[k$obs_start:k$obs_end])
      hot <- which.max(samples[[i]]$y)
      label <- paste("sample", i, "legacy", legacy)
      expect_true(got[hot] %in% fish[[as.character(i)]], label = label)
      expect_equal(sum(got[-hot]), 0, label = label)
    }
  }
}

test_that("#403: a fleet with use = FALSE leaves the other fleets their samples", {
  # Fleets a, b (left out) and c, two samples each, interleaved in time.
  samples <- list(s300_one_bin(4, 1, 10), s300_one_bin(4, 2, 11, use = FALSE),
                  s300_one_bin(4, 3, 12), s300_one_bin(4, 4, 13.5),
                  s300_one_bin(4, 1, 14, use = FALSE), s300_one_bin(4, 2, 15.4))
  s300_check_set(samples, list("1" = 10, "3" = 12, "4" = 13:14, "6" = 15:16))
})

test_that("#403: a sample of 0 fish has counts of 0, its neighbours their own cells", {
  # A size that gives no fish whatever the seed: n = 1e-9 has one with probability 1e-9.
  samples <- list(s300_one_bin(3, 1, 6), s300_one_bin(3, 2, 1e-9), s300_one_bin(3, 3, 8),
                  s300_one_bin(3, 2, 9))
  s300_check_set(samples, list("1" = 6, "2" = 0, "3" = 8, "4" = 9))
})

test_that("#403: both, length and weight samples and two distributions in one vector", {
  dm <- "dirichlet_multinomial"
  # Length samples have 3 bins, weight samples 5.
  samples <- list(s300_one_bin(3, 2, 20),                  # length, fleet a
                  s300_one_bin(5, 4, 21, dm),              # weight, fleet a
                  s300_one_bin(3, 1, 22, use = FALSE),     # length, fleet b
                  s300_one_bin(5, 2, 23, dm, use = FALSE), # weight, fleet b
                  s300_one_bin(3, 3, 1e-9),                # length, fleet c: no fish
                  s300_one_bin(5, 5, 24),                  # weight, fleet c
                  s300_one_bin(3, 1, 25, dm))              # length, fleet a
  s300_check_set(samples, list("1" = 20, "2" = 21, "5" = 0, "6" = 24, "7" = 25))
})

# Residuals ----------------------------------------------------------------------------

# The exact range, on the probability scale, of the residual of cell k of `x`: the
# probabilities of all outcomes that agree with x before k, summed.
s300_range <- function(x, k, outcomes, P) {
  same <- if (k == 1) rep(TRUE, nrow(outcomes)) else
    apply(outcomes[, seq_len(k - 1), drop = FALSE], 1, function(o) all(o == x[seq_len(k - 1)]))
  total <- sum(P[same])
  c(sum(P[same & outcomes[, k] < x[k]]), sum(P[same & outcomes[, k] <= x[k]])) / total
}
# Every outcome of n fish, several seeds. The last cell is determined by the others, and
# so is every cell after all fish: no value is asked of those (see the report).
s300_check_residuals <- function(n, p, theta, distribution) {
  o <- h_outcomes(n, length(p))
  P <- apply(o, 1, function(x) {
    if (distribution == "multinomial") dmultinom(x, prob = p) else exp(h_dm(x, p, theta))
  })
  bad <- character()
  for (i in seq_len(nrow(o))) {
    for (seed in 1:5) {
      set.seed(seed)
      r <- s300_residual(o[i, ], n, p, theta, distribution)
      stopifnot(length(r) == length(p))
      for (k in seq_len(length(p) - 1L)) {
        if (sum(o[i, seq_len(k - 1L)]) == n) next
        range <- s300_range(o[i, ], k, o, P)
        u <- pnorm(r[k])
        if (!is.finite(r[k]) || u < range[1] - 1e-6 || u > range[2] + 1e-6) {
          bad <- c(bad, sprintf("x = %s cell %d seed %d: %g not in [%g, %g]",
                                paste(o[i, ], collapse = " "), k, seed, u, range[1], range[2]))
        }
      }
    }
  }
  expect_identical(head(bad, 3), character(),
                   label = paste(distribution, "n", n, "theta", theta))
}

test_that("residuals: every count of small samples, multinomial", {
  for (n in c(1, 2, 4)) {
    s300_check_residuals(n, c(0.2, 0.5, 0.3), NA, "multinomial")
    s300_check_residuals(n, c(0.97, 0.02, 0.01), NA, "multinomial")
  }
  s300_check_residuals(3, c(0.1, 0.2, 0.3, 0.4), NA, "multinomial")
})

test_that("residuals: every count of small samples, Dirichlet-multinomial", {
  for (theta in c(0.3, 4, 1e4)) {
    for (n in c(1, 4)) s300_check_residuals(n, c(0.2, 0.5, 0.3), theta, "dirichlet_multinomial")
    s300_check_residuals(2, c(0.97, 0.02, 0.01), theta, "dirichlet_multinomial")
  }
  s300_check_residuals(3, c(0.1, 0.2, 0.3, 0.4), 2, "dirichlet_multinomial")
})

test_that("residuals: a large sample with every fish in one bin is finite", {
  p <- c(0.2, 0.5, 0.3)
  for (d in c("multinomial", "dirichlet_multinomial")) {
    for (k in 1:3) {
      set.seed(1)
      r <- s300_residual(replace(c(0, 0, 0), k, 200), 200, p, 5, d)
      # The cells that are not determined: up to cell k, and not the last.
      expect_true(all(is.finite(r[seq_len(min(k, 2))])), label = paste(d, k))
      # Cell k holds everything: its count is the largest, so its residual is high.
      if (k < 3) expect_gt(r[k], 1.5)
    }
  }
})

test_that("residuals: the Dirichlet, exact beta conditionals", {
  p <- c(0.2, 0.5, 0.3)                       # n theta = 12: concentration (2.4, 6, 3.6)
  for (q in list(c(0.25, 0.45, 0.3), c(0.9, 0.05, 0.05), c(0.01, 0.01, 0.98))) {
    r <- s300_residual(q, 8, p, 1.5, "dirichlet")
    s300_equal(r[1:2], qnorm(c(pbeta(q[1], 2.4, 9.6), pbeta(q[2] / (1 - q[1]), 6, 3.6))),
               1e-4)
  }
})

# y_i = mu + u + e_i with u ~ N(0, 1) and e_i ~ N(0, s^2). Given y before i, u is
# N(m, v) with v = 1 / (1 + (i - 1) / s^2) and m = v * sum(y - mu) / s^2.
s300_index_exact <- function(y, s, mu) {
  vapply(seq_along(y), function(i) {
    v <- 1 / (1 + (i - 1) / s^2)
    m <- v * sum(y[seq_len(i - 1)] - mu) / s^2
    (y[i] - mu - m) / sqrt(s^2 + v)
  }, 1)
}

test_that("index residuals against the exact normal answer, small and large errors", {
  e <- c(0.5, -1, 2.5, 0, -0.3)
  for (s in c(0.02, 0.2, 0.5, 2)) {
    # A year effect of 0.7 and errors of the observation's size, one of them large.
    y <- 1 + 0.7 + s * e
    r <- s300_index_residuals(y, s, mu = 1)
    s300_near(r, s300_index_exact(y, s, 1), paste("sd", s))
  }
})

# No residual below one fish --------------------------------------------------------
# Decisions of 2026-12-24: a multinomial or Dirichlet-multinomial sample with n below 1,
# after n_cap and var_adjust, has no residual and the user is told; from 1 up the size is
# the nearest whole number. A Dirichlet sample keeps its residuals at every n.

# `total` fish observed, in the proportions `q`.
s300_sample_of <- function(total, type = "length", var_adjust = 1, n_cap = NA,
                           distribution = "multinomial", q = c(0.4, 0.4, 0.2),
                           theta = if (distribution == "multinomial") NA else 5) {
  list(type = type, x = total * q, p = c(0.2, 0.5, 0.3), theta = theta,
       distribution = distribution, n_cap = n_cap, var_adjust = var_adjust)
}
# The table of one call and the messages it gave.
s300_told <- function(samples, seed = 1) {
  told <- character()
  set.seed(seed)
  table <- withCallingHandlers(s300_residual_table(samples), message = function(m) {
    told <<- c(told, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(table = table, told = told)
}
# Samples `none` have no residual; the others have one in the first two of three bins (the
# last is determined), or in the first one where one fish may already be placed.
s300_check_included <- function(table, i, none) {
  r <- table[table$sample == i, ]
  if (none) {
    expect_false(any(r$include), label = paste("include of sample", i))
    expect_identical(unique(r$reason), "sample size below 1", label = paste("reason", i))
    expect_true(all(is.na(r$residual)), label = paste("residual", i))
  } else {
    expect_true(r$include[r$bin == 1], label = paste("include of sample", i))
    expect_true(is.finite(r$residual[r$bin == 1]), label = paste("residual", i))
    expect_false(any(r$reason == "sample size below 1"), label = paste("reason", i))
  }
}

test_that("residuals need one fish: 0.3 and 0.99 none, 1 and 1.4 one fish", {
  for (d in c("multinomial", "dirichlet_multinomial")) {
    n <- c(0.3, 0.99, 1, 1.4, 1 - 1e-12, 1.5, 7.4)
    r <- s300_told(lapply(n, s300_sample_of, distribution = d))$table
    for (i in seq_along(n)) s300_check_included(r, i, i <= 2)
    # 1 - 1e-12 counts as 1; from 1 up the nearest whole number.
    fish <- vapply(3:7, function(i) r$fish[r$sample == i][1], 1)
    s300_equal(fish, c(1, 1, 1, 2, 7), label = d)
  }
})

test_that("the one fish is counted after n_cap and var_adjust", {
  r <- s300_told(list(
    s300_sample_of(30, var_adjust = 100),                # 0.3
    s300_sample_of(30, n_cap = 0.6),                     # 0.6
    s300_sample_of(0.8, var_adjust = 0.5),               # 1.6: two fish
    s300_sample_of(30, n_cap = 2, var_adjust = 4),       # 0.5
    s300_sample_of(30)))$table
  for (i in 1:5) s300_check_included(r, i, i %in% c(1, 2, 4))
  expect_equal(r$fish[r$sample == 3][1], 2)
})

test_that("one message per call: counts by type and the share of the sample size", {
  dm <- "dirichlet_multinomial"
  samples <- list(
    s300_sample_of(5, var_adjust = 10),                          # length 0.5
    s300_sample_of(30, n_cap = 0.75, distribution = dm),         # length 0.75
    s300_sample_of(10),                                          # length 10
    s300_sample_of(2.5, "weight", var_adjust = 10),              # weight 0.25
    s300_sample_of(8.5, "weight", distribution = dm),            # weight 8.5
    s300_sample_of(12, distribution = "dirichlet", var_adjust = 100))  # not counted
  told <- s300_told(samples)$told
  expect_length(told, 1)
  told <- gsub("[[:space:]]+", " ", paste(told, collapse = " "))
  expect_match(told, "2 of 3 length samples")
  expect_match(told, "1 of 2 weight samples")
  expect_match(told, "less than one fish")
  # (0.5 + 0.75 + 0.25) of (0.5 + 0.75 + 10 + 0.25 + 8.5) = 1.5 of 20: 7.5%, not the
  # 60% of the samples. Any rounding to a whole per cent passes.
  percent <- as.numeric(regmatches(told, regexpr("[0-9.]+(?=%)", told, perl = TRUE)))
  expect_length(percent, 1)
  expect_lte(abs(percent - 7.5), 0.5)
})

test_that("no sample left: no residual, the message, no error", {
  r <- s300_told(list(s300_sample_of(0.3), s300_sample_of(0.5, "weight")))
  expect_identical(sum(r$table$include), 0L)
  expect_length(r$told, 1)
  told <- gsub("[[:space:]]+", " ", paste(r$told, collapse = " "))
  expect_match(told, "1 of 1 length samples")
  expect_match(told, "1 of 1 weight samples")
  expect_match(told, "100%")
})

test_that("no message when every n is 1 or more", {
  r <- s300_told(lapply(c(1, 1.4, 1 - 1e-12, 10), s300_sample_of))
  expect_identical(r$told, character())
})

test_that("a small sample between two others leaves their residuals as they are", {
  for (d in c("multinomial", "dirichlet_multinomial")) {
    a <- s300_sample_of(5, distribution = d)
    b <- s300_sample_of(4, distribution = d, q = c(0.25, 0.25, 0.5))
    with <- s300_told(list(a, s300_sample_of(0.3, distribution = d), b), seed = 7)$table
    without <- s300_told(list(a, b), seed = 7)$table
    expect_equal(with$residual[with$sample == 1], without$residual[without$sample == 1])
    expect_equal(with$residual[with$sample == 3], without$residual[without$sample == 2])
  }
})

test_that("a Dirichlet sample keeps its residuals below one fish, and is not told of", {
  # n = 0.3, theta = 10, p = (.2, .5, .3): concentration n theta p = (0.6, 1.5, 0.9).
  q <- c(0.25, 0.45, 0.3)
  r <- s300_told(list(s300_sample_of(0.3, distribution = "dirichlet", q = q, theta = 10)))
  expect_identical(r$told, character())
  x <- r$table[r$table$bin < 3, ]
  expect_true(all(x$include))
  s300_equal(x$residual, qnorm(c(pbeta(0.25, 0.6, 2.4), pbeta(0.45 / 0.75, 1.5, 0.9))), 1e-4)
})

# Dirichlet with empty bins ------------------------------------------------------------
# Decision of 2026-12-24: likelihood and constant stay; setup says so; the residual of a
# bin whose concentration n theta p (p with the constant) is below 1e-4 is blank.

# What a call gave: its value, messages and warnings.
s300_heard <- function(expr) {
  told <- warned <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    told <<- c(told, conditionMessage(m))
    invokeRestart("muffleMessage")
  }, warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, told = gsub("[[:space:]]+", " ", paste(told, collapse = " ")),
       warned = paste(warned, collapse = " "))
}

s300_empty_of <- function(fleet, count, distribution = "dirichlet", min_size = NA,
                          max_size = NA, tails = "accumulate") {
  list(fleet = fleet, count = count, edges = seq(10, 80, by = 10), min_size = min_size,
       max_size = max_size, tails = tails, distribution = distribution, add_to_comp = 1e-8)
}

test_that("setup names a Dirichlet fleet with empty bins and counts them", {
  r <- s300_heard(s300_dirichlet_setup(list(
    s300_empty_of("alpha_f", c(0, 0, 5, 8, 0, 3, 0)),          # 4 empty
    s300_empty_of("alpha_f", c(2, 0, 6, 4, 1, 0, 0)),          # 3 empty
    s300_empty_of("beta_f", c(1, 2, 3, 4, 3, 2, 1)))))
  expect_match(r$told, "alpha_f")
  expect_match(r$told, "\\b7\\b")
  for (word in c("min_size", "max_size", "accumulate", "add_to_comp")) {
    expect_match(r$told, word)
  }
  expect_false(grepl("beta_f", r$told))
})

test_that("empty bins are counted after tails and pooling", {
  count <- c(0, 0, 5, 8, 3, 0, 0)
  # Lower edges of the first and last bins kept. From 20 on the tails take the outer
  # zeros: (0, 5, 8, 3, 0, 0) has 3, of 4 before pooling.
  r <- s300_heard(s300_dirichlet_setup(list(s300_empty_of("alpha_f", count, min_size = 20))))
  expect_match(r$told, "\\b3\\b")
  # 30 to 50 pools every empty bin away: no message.
  r <- s300_heard(s300_dirichlet_setup(list(
    s300_empty_of("alpha_f", count, min_size = 30, max_size = 50))))
  expect_identical(r$told, "")
  # "truncate": the bins outside are not the sample's; (5, 0, 3) has 1.
  r <- s300_heard(s300_dirichlet_setup(list(s300_empty_of(
    "alpha_f", c(0, 0, 5, 0, 3, 0, 0), min_size = 30, max_size = 50, tails = "truncate"))))
  expect_match(r$told, "\\b1\\b")
})

test_that("no empty-bin message for the multinomial and Dirichlet-multinomial", {
  for (d in c("multinomial", "dirichlet_multinomial")) {
    r <- s300_heard(s300_dirichlet_setup(list(
      s300_empty_of("alpha_f", c(0, 0, 5, 8, 0, 3, 0), d))))
    expect_identical(r$told, "", label = d)
  }
})

test_that("Dirichlet residuals are blank below a concentration of 1e-4, exact above", {
  # n = 10 observed / var_adjust 2 = 5, theta = 2: concentration 10 p.
  low <- 0.999e-5                                  # concentration 0.999e-4: blank
  high <- 1.001e-5                                 # concentration 1.001e-4: kept
  p <- c(0.3, low, high, 0.4, 0.3 - low - high)
  q <- c(0.25, 0.001, 0.002, 0.4, 0.347)
  s <- list(type = "length", x = 10 * q, p = p, theta = 2, distribution = "dirichlet",
            n_cap = NA, var_adjust = 2)
  r <- s300_residual_table(list(s))
  expect_false(r$include[2])
  expect_true(is.na(r$residual[2]))
  expect_true(nzchar(r$reason[2]))
  expect_true(all(r$include[c(1, 3, 4)]))
  # Each bin's share of what the bins before it leave, the blank one included, is beta
  # with its concentration and the sum of those after it.
  conc <- 10 * p
  want <- c(pbeta(q[1], conc[1], sum(conc[2:5])),
            pbeta(q[3] / (1 - q[1] - q[2]), conc[3], sum(conc[4:5])),
            pbeta(q[4] / (1 - sum(q[1:3])), conc[4], conc[5]))
  s300_equal(pnorm(r$residual[c(1, 3, 4)]), want, 1e-4)
})

test_that("Dirichlet density with an empty bin: unchanged, at a = 1e-3 and 1e-8", {
  # Counts (3, 0, 2), predicted (0.4, 0.1, 0.5), n = 5, theta = 10.
  for (a in c(1e-3, 1e-8)) {
    obs <- (c(0.6, 0, 0.4) + a) / (1 + 3 * a)
    p <- (c(0.4, 0.1, 0.5) + a) / (1 + 3 * a)
    s <- s300_sample(c(3, 0, 2), 0:3, distribution = "dirichlet", add_to_comp = a)
    s300_equal(s$obs, obs)
    s300_equal(s300_expected(c(4, 1, 5), list(diag(3)), diag(3), a), p)
    conc <- 50 * p
    want <- lgamma(sum(conc)) - sum(lgamma(conc)) + sum((conc - 1) * log(obs))
    s300_equal(s300_logdens(s$obs, s$n, p, 10, "dirichlet"), want, label = paste("a", a))
  }
})

# Weights in simulation and residuals --------------------------------------------------
# Decision of 2026-12-24: normal terms as SD / sqrt(lambda), the multinomial as
# n x lambda fish; Dirichlet and Dirichlet-multinomial unweighted, with a warning; lambda 0
# gives no residual and an unweighted draw, with a warning. The fit is lambda x term.

s300_seeded <- function(seed, expr) {
  set.seed(seed)
  expr
}

test_that("weights, normal terms: the simulation of SD / sqrt(lambda)", {
  pred <- c(0.5, -1)
  draw <- function(sd, ...) s300_seeded(1, s300_draw_index(50, pred, c(sd, sd), ...))
  s300_equal(draw(0.2, lambda = 0.25), draw(0.4))
  s300_equal(draw(0.2, lambda = 4), draw(0.1))
  # The extra SD is in it: sqrt(.12^2 + .16^2) = .2, / sqrt(.25) = .4.
  s300_equal(draw(0.12, tau = 0.16, lambda = 0.25), draw(0.4))
  dev <- function(sd, ...) s300_seeded(2, s300_draw_deviations(50, 3, sd, ...))
  s300_equal(dev(0.6, lambda = 0.25), dev(1.2))
  s300_equal(dev(0.6, lambda = 4), dev(0.3))
  expect_identical(s300_heard(draw(0.2, lambda = 0.25))$warned, "")
})

test_that("weights, index residuals: those of SD / sqrt(lambda)", {
  y <- 1 + 0.7 + 0.2 * c(0.5, -1, 2.5, 0, -0.3)
  for (case in list(c(0.25, 0.4), c(4, 0.1))) {
    r <- s300_index_residuals(y, 0.2, mu = 1, lambda = case[1])
    s300_near(r, s300_index_exact(y, case[2], 1), paste("lambda", case[1]))
  }
})

test_that("weights, multinomial: n x lambda fish", {
  # 100 fish at lambda 0.25 are 25: residuals as of 25 fish, (10, 10, 5).
  a <- s300_sample_of(100)
  a$lambda <- 0.25
  for (seed in 1:5) {
    r <- s300_heard(s300_seeded(seed, s300_residual_table(list(a))))
    b <- s300_seeded(seed, s300_residual_table(list(s300_sample_of(25))))
    expect_equal(r$value$residual, b$residual)
    expect_equal(r$value$fish[1], 25)
    expect_identical(r$warned, "")
    u <- pnorm(r$value$residual)
    # p = (.2, .5, .3): bin 1 binomial(25, .2), bin 2 binomial(15, .5 / .8).
    expect_true(u[1] >= pbinom(9, 25, 0.2) - 1e-6 && u[1] <= pbinom(10, 25, 0.2) + 1e-6)
    expect_true(u[2] >= pbinom(9, 15, 0.625) - 1e-6 && u[2] <= pbinom(10, 15, 0.625) + 1e-6)
  }
  for (case in list(c(n = 100, lambda = 0.25, fish = 25), c(n = 25, lambda = 4, fish = 100))) {
    d <- s300_heard(s300_seeded(3, s300_draw(200, c(4, 4, 2), case[["n"]], NA, 1e-8,
                                             "multinomial", lambda = case[["lambda"]])))
    expect_true(all(rowSums(d$value) == case[["fish"]]), label = paste(case, collapse = " "))
    expect_identical(d$warned, "")
  }
})

test_that("weights come before rounding and before the limit of one fish", {
  # 1.4 x 3 = 4.2: 4 or 5 fish (5 in 2 of 10), 4 for the residual; not 3 times 1 or 2.
  total <- rowSums(s300_seeded(4, s300_draw(20000, c(1, 2, 3), 1.4, NA, 1e-8,
                                            "multinomial", lambda = 3)))
  expect_true(all(total %in% 4:5))
  expect_lte(abs(mean(total == 5) - 0.2), 5 * sqrt(0.2 * 0.8 / 20000))
  s <- s300_sample_of(1.4)
  s$lambda <- 3
  expect_equal(s300_residual_table(list(s))$fish[1], 4)
  # 3 x 0.3 = 0.9 fish: no residual, counted in the message; simulated 0 or 1.
  s <- s300_sample_of(3)
  s$lambda <- 0.3
  r <- s300_heard(s300_residual_table(list(s)))
  expect_false(any(r$value$include))
  expect_match(r$told, "1 of 1 length samples")
  total <- rowSums(s300_seeded(5, s300_draw(20000, c(1, 2, 3), 3, NA, 1e-8,
                                            "multinomial", lambda = 0.3)))
  expect_true(all(total %in% 0:1))
  expect_lte(abs(mean(total) - 0.9), 5 * sqrt(0.9 * 0.1 / 20000))
  # 0.5 x 4 = 2 fish: residuals.
  s <- s300_sample_of(0.5)
  s$lambda <- 4
  r <- s300_heard(s300_seeded(1, s300_residual_table(list(s))))
  expect_identical(r$told, "")
  expect_equal(r$value$fish[1], 2)
  expect_true(r$value$include[1] && is.finite(r$value$residual[1]))
  total <- rowSums(s300_draw(100, c(1, 2, 3), 0.5, NA, 1e-8, "multinomial", lambda = 4))
  expect_true(all(total == 2))
})

test_that("weights: Dirichlet and Dirichlet-multinomial stay unweighted, with a warning", {
  for (d in c("dirichlet", "dirichlet_multinomial")) {
    one <- s300_sample_of(3, distribution = d, theta = 5)
    one$fleet <- "alpha_f"
    quarter <- one
    quarter$lambda <- 0.25
    a <- s300_heard(s300_seeded(1, s300_residual_table(list(one))))
    b <- s300_heard(s300_seeded(1, s300_residual_table(list(quarter))))
    expect_equal(b$value$residual, a$value$residual, label = d)
    expect_true(b$value$include[1], label = d)        # not 0.75 fish
    expect_identical(a$warned, "")
    expect_match(b$warned, "alpha_f")
    draw <- function(lambda) {
      s300_heard(s300_seeded(2, s300_draw(20, c(1, 2, 3), 3, 5, 1e-8, d, lambda = lambda,
                                          name = "beta_f")))
    }
    expect_equal(draw(0.25)$value, draw(1)$value, label = d)
    expect_identical(draw(1)$warned, "")
    expect_match(draw(0.25)$warned, "beta_f")
  }
})

test_that("weight 0: no residual, an unweighted draw with a warning", {
  check <- function(f, label) {
    zero <- s300_heard(s300_seeded(1, f(0)))
    one <- s300_heard(s300_seeded(1, f(1)))
    expect_equal(zero$value, one$value, label = label)
    expect_true(nzchar(zero$warned), label = paste("warning,", label))
    expect_identical(one$warned, "", label = label)
  }
  check(function(l) s300_draw_index(20, c(0, 1), c(0.2, 0.3), lambda = l), "index")
  check(function(l) s300_draw_deviations(20, 3, 0.6, lambda = l), "deviations")
  for (d in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    check(function(l) s300_draw(20, c(1, 2, 3), 7, 5, 1e-8, d, lambda = l), d)
    s <- s300_sample_of(30, distribution = d, theta = 5)
    s$lambda <- 0
    r <- s300_heard(s300_residual_table(list(s)))$value
    expect_false(any(r$include), label = d)
    expect_true(all(is.na(r$residual)) && all(nzchar(r$reason)), label = d)
  }
  expect_true(all(is.na(s300_index_residuals(c(1, 2), 0.2, lambda = 0))))
})

# A choice of fleets and years ---------------------------------------------------------
# opal_osa() (decision of 2026-12-24): all residuals by default, exactly; with fleets or
# years chosen, those chosen are the same numbers (each still given all observations
# before it), and the others are not calculated and say so.

test_that("index residuals of a chosen fleet or year are those of the full calculation", {
  # Two series, three years, in the order of the observations, and one random effect.
  fleet <- rep(c("a", "b"), 3)
  year <- rep(2001:2003, each = 2)
  y <- c(2.1, 1.2, 1.9, 0.4, 2.6, 1.0)
  full <- s300_index_exact(y, 0.3, 1)
  r <- s300_index_osa(y, 0.3, 1, fleet, year)
  expect_true(all(r$include))
  s300_near(r$residual, full)
  for (case in list(list(fleets = "b"), list(years = 2002))) {
    r <- do.call(s300_index_osa, c(list(y, 0.3, 1, fleet, year), case))
    chosen <- if (is.null(case$years)) fleet == "b" else year == 2002
    expect_identical(r$include, chosen)
    s300_near(r$residual[chosen], full[chosen], names(case))
    expect_true(all(is.na(r$residual[!chosen])))
    expect_true(all(nzchar(r$reason[!chosen])))
  }
})

test_that("composition residuals of a chosen fleet or year are those of the full one", {
  of <- function(fleet, year, total) {
    c(s300_sample_of(total), list(fleet = fleet, year = year))
  }
  samples <- list(of("a", 2001, 6), of("b", 2001, 7), of("a", 2002, 8), of("b", 2002, 9))
  full <- s300_seeded(9, s300_residual_table(samples))
  for (case in list(list(fleets = "b"), list(years = 2002))) {
    r <- s300_seeded(9, do.call(s300_residual_table, c(list(samples), case)))
    i <- if (is.null(case$years)) c(2, 4) else c(3, 4)
    chosen <- r$sample %in% i
    expect_equal(r$residual[chosen], full$residual[chosen])
    expect_identical(r$include[chosen], full$include[chosen])
    expect_false(any(r$include[!chosen]))
    expect_true(all(is.na(r$residual[!chosen])) && all(nzchar(r$reason[!chosen])))
  }
})

# Settings away from their defaults ----------------------------------------------------

test_that("scalar weights above 1", {
  z <- c(0.3, -1.2)
  d <- -sum(dnorm(z, 0, 0.6, log = TRUE))
  s300_equal(s300_recruitment(z, 0.6, lambda = 3), 3 * d)
  s300_equal(s300_initial(z, 0.6, lambda = 3), 3 * d)
  s300_equal(s300_penalty(c(2, 3.5), 3), 16.5)
  s300_equal(s300_prior(c(1, 2), "normal", 0, 1, lambda_prior = 3),
             -3 * sum(dnorm(c(1, 2), 0, 1, log = TRUE)))
})

test_that("sample bins in mm, inches and lb on a model in cm and kg", {
  for (u in list(list("mm", 10), list("in", 1 / 2.54))) {
    s <- s300_sample(c(3, 7), c(10, 20, 30) * u[[2]], model_edges = c(10, 20, 30),
                     units = u[[1]], add_to_comp = 0)
    s300_equal(s$rebin, diag(2), 1e-8, label = u[[1]])
    s300_equal(s$obs, c(3, 7))
  }
  # The weight sample of above with its edges in pounds.
  s <- s300_sample(c(3, 7), c(1, 4.5, 27) / 0.45359237, model_edges = c(1, 8, 27),
                   units = "lb", model_units = "kg", add_to_comp = 0)
  s300_equal(s$rebin, rbind(c(0.5, 0), c(0.5, 1)), 1e-8)
})

test_that("an edge tolerance away from its default", {
  # Bins (10, 20.2] and (20.2, 29.9] on model bins of 10: within 0.5 they are the model's.
  s <- s300_sample(c(3, 7), c(10, 20.2, 29.9), model_edges = c(10, 20, 30), tol = 0.5,
                   add_to_comp = 0)
  s300_equal(s$rebin, diag(2))
  # With the default tolerance the second model bin is split: 0.02 and 0.97 of it.
  s <- s300_sample(c(3, 7), c(10, 20.2, 29.9), model_edges = c(10, 20, 30),
                   tails = "truncate", add_to_comp = 0)
  s300_equal(s$rebin, rbind(c(1, 0.02), c(0, 0.97)), 1e-8)
  # min_size is then found within the tolerance too.
  s <- s300_sample(c(1, 3, 7), c(0, 10, 20.2, 30), model_edges = c(0, 10, 20, 30), tol = 0.5,
                   min_size = 20, add_to_comp = 0)
  s300_equal(s$obs, 11)
})

test_that("lambda comes after n_cap and var_adjust", {
  # min(100, 50) / 2 x 0.2 = 5 fish, not min(20, 50) / 2 = 10.
  s <- s300_sample_of(100, n_cap = 50, var_adjust = 2)
  s$lambda <- 0.2
  expect_equal(s300_residual_table(list(s))$fish[1], 5)
})

test_that("residual counts carry a large add_to_comp where the data do", {
  # 10 fish, all in bin 1, a = 0.2: (1.2, 0.2, 0.2) / 1.6 x 10 = (7.5, 1.25, 1.25), whole
  # (8, 1, 1). Under the default preset the Dirichlet-multinomial keeps (10, 0, 0).
  p <- c(0.7, 0.2, 0.1)
  for (case in list(list("multinomial", FALSE, 8), list("multinomial", TRUE, 8),
                    list("dirichlet_multinomial", TRUE, 8),
                    list("dirichlet_multinomial", FALSE, 10))) {
    s <- s300_sample_of(10, distribution = case[[1]], q = c(1, 0, 0), theta = 1e8)
    s$p <- p
    s$add_to_comp <- 0.2
    s$legacy <- case[[2]]
    x <- case[[3]]
    for (seed in 1:5) {
      set.seed(seed)
      u <- pnorm(s300_residual_table(list(s))$residual[1])
      expect_true(u >= pbinom(x - 1, 10, 0.7) - 1e-4 && u <= pbinom(x, 10, 0.7) + 1e-4,
                  label = paste(case[[1]], case[[2]], "seed", seed))
    }
  }
})

test_that("priors on rates at a quarter and a month: per step on the estimation scale", {
  for (dt in c(0.25, 1 / 12)) {
    bio <- engine_biology(growth = c(L1 = 10, L2 = 80, k = 0.3, A1 = dt, A2 = 5))
    cfg <- engine_config(bio, engine_data(fleets = c("alpha_f", "beta_f")), dt = dt)
    cfg <- s300_quiet(initial_state(cfg, initial_f = c(alpha_f = 0.1, beta_f = 0.1)))
    cfg$parameters$prior <- "none"
    cfg <- s300_set_prior(cfg, "initial_f", 0.2, 0.5)
    cfg <- s300_set_prior(cfg, "growth_k", 0.4, 0.3)
    k <- cfg$parameters$init[cfg$parameters$parameter == "growth_k"]
    want <- -2 * dnorm(log(0.1 * dt), log(0.2 * dt), 0.5, log = TRUE) -
      dnorm(log(k * dt), log(0.4 * dt), 0.3, log = TRUE)
    s300_equal(s300_prior_of(cfg), want, 1e-8, label = paste("dt", dt))
  }
})

test_that("a prior on a length, with the model in mm", {
  # Table values are in the model's units: L1 is 200 mm.
  cfg <- engine_config(data = engine_data(compositions = FALSE))
  cfg <- s300_quiet(setting(cfg, "length_units", "mm"))
  cfg$parameters$init[cfg$parameters$parameter == "growth_L1"] <- 200
  cfg <- engine_no_grid(cfg)
  cfg$parameters$prior <- "none"
  cfg <- s300_set_prior(cfg, "growth_L1", 250, 0.1)
  s300_equal(s300_prior_of(cfg), -dnorm(log(200), log(250), 0.1, log = TRUE), 1e-8)
})

test_that("prior_mapped_only leaves out the prior of a fixed value", {
  cfg <- s300_set_prior(s300_config(), "initial_f", 0.2, 0.5)
  cfg$parameters$estimate[cfg$parameters$parameter == "initial_f" &
                            cfg$parameters$target == "beta_f"] <- FALSE
  one <- -dnorm(log(0.1), log(0.2), 0.5, log = TRUE)
  s300_equal(s300_prior_of(cfg), 2 * one, 1e-8)
  cfg$settings$value[cfg$settings$setting == "prior_mapped_only"] <- list(TRUE)
  if (!any(cfg$settings$setting == "prior_mapped_only")) {
    cfg <- s300_quiet(setting(cfg, "prior_mapped_only", TRUE))
  }
  s300_equal(s300_prior_of(cfg), one, 1e-8)
})

# Two fleets whose names sort against their order in the data, each with its own theta.
s300_two_fleets <- function(...) {
  cfg <- engine_config(data = engine_data(fleets = c("zed", "alpha"), month = 3L), ...)
  p <- cfg$parameters
  p$prior <- "none"
  for (f in list(list("zed", 2, 5, 0.5, 20), list("alpha", 4, 3, 0.1, 50))) {
    k <- p$parameter == "length_comp_theta" & p$target %in% f[[1]]
    p$init[k] <- f[[2]]
    p$prior[k] <- "lognormal"
    p$prior_par1[k] <- f[[3]]
    p$prior_par2[k] <- 0.5
    p$lower[k] <- f[[4]]
    p$upper[k] <- f[[5]]
  }
  cfg$parameters <- p
  cfg
}

test_that("theta's prior and bounds away from the defaults", {
  cfg <- s300_two_fleets()
  s300_equal(s300_prior_of(cfg), -dnorm(log(2), log(5), 0.5, log = TRUE) -
               dnorm(log(4), log(3), 0.5, log = TRUE), 1e-8)
  e <- s300_inputs(cfg)
  b <- e$bounds[e$bounds$parameter == "log_lf_tau", ]
  at <- e$parameters$log_lf_tau[b$position]
  # zed starts at 2, alpha at 4, whatever their positions.
  zed <- which.min(abs(at - log(2)))
  s300_equal(c(b$lower[zed], b$upper[zed]), log(c(0.5, 20)), 1e-8)
  s300_equal(c(b$lower[-zed], b$upper[-zed]), log(c(0.1, 50)), 1e-8)
})

test_that("unsorted rows, an October start: each record has its own sample and fields", {
  cfg <- s300_two_fleets(year_start_month = 10L)
  d <- cfg$data$compositions
  # Counts that name their sample: 100 (zed) or 200 (alpha) + 10 x year + bin.
  bin <- d$bin_lower / 10
  d$count <- ifelse(d$fleet == "zed", 100, 200) + 10 * (d$year - 2000) + bin
  # Rows backwards: zed before alpha, later years and larger bins first.
  cfg$data$compositions <- d[order(d$fleet, d$year, d$bin_lower, decreasing = TRUE), ]
  i <- cfg$data$indices
  i$value <- i$year - 2000
  i$sd_log <- i$value / 10
  cfg$data$indices <- i[c(3, 1, 5, 2, 4), ]
  cfg <- s300_quiet(weights(cfg, "length_composition", "zed", var_adjust = 2, lambda = 0.5))
  r <- s300_records(cfg)
  x <- r$compositions
  expect_equal(nrow(x), 10L)
  for (j in seq_len(nrow(x))) {
    zed <- x$fleet[j] == "zed"
    counts <- ifelse(zed, 100, 200) + 10 * (x$year[j] - 2000) + 1:9
    s300_equal(r$comp_obs[x$obs_start[j]:x$obs_end[j]], if (zed) counts / 2 else counts,
               1e-8, label = paste("record", j))
    s300_equal(x$n[j], sum(counts) / (if (zed) 2 else 1))
    s300_equal(x$lambda[j], if (zed) 0.5 else 1)
    s300_equal(r$parameters$log_lf_tau[x$dispersion[j]], log(if (zed) 2 else 4))
  }
  # Each index row keeps its value with its sd_log.
  s300_equal(exp(r$index_obs[r$index$obs]), 10 * r$index$sd_log, 1e-8)
})

# Parts that the tests above did not reach ---------------------------------------------

test_that("section 6: a Dirichlet-multinomial bin given those before it is beta-binomial", {
  # p of this bin 0.3, of the later ones 0.45, theta 4: a = 1.2, b = 1.8; 5 fish left.
  # (Neither a nor b is 1 or 2, where lgamma() is 0 and a missing term would not show.)
  for (c in 0:5) {
    s300_equal(s300_dm_bin(c, 5, 0.3, 0.45, 4),
               log(choose(5, c)) + lbeta(c + 1.2, 5 - c + 1.8) - lbeta(1.2, 1.8),
               label = paste("count", c))
  }
  s300_equal(sum(exp(s300_dm_bin(0:5, 5, 0.3, 0.45, 4))), 1)
})

test_that("a Dirichlet concentration below 0.01 is said on simulation, 0.01 is not", {
  # n = 10, theta = 2, no constant: the smallest concentration is 20 p, p = low / 1.
  for (conc in c(0.0099, 0.0101, 0.05)) {
    y <- c(conc / 20, 0.5, 0.5 - conc / 20)
    r <- s300_heard(s300_seeded(1, s300_draw(1, y, 10, 2, 0, "dirichlet", name = "gamma_f")))
    if (conc < 0.01) {
      expect_match(r$told, "gamma_f")
      expect_match(r$told, "0.01")
    } else {
      expect_identical(r$told, "", label = paste("concentration", conc))
    }
  }
})

test_that("section 6: data written for a refit carry the weight once", {
  of <- function(n, lambda, distribution = "multinomial") {
    list(y = c(1, 1, 1), obs = c(1, 1, 1), n = n, lambda = lambda,
         distribution = distribution, theta = if (distribution == "multinomial") NA else 5)
  }
  samples <- list(of(8, 0.5), of(3, 4), of(4, 0), of(4, 0.5, "dirichlet_multinomial"),
                  of(10, 0.5, "dirichlet"))
  # What was drawn: 8 x 0.5 = 4 fish, 3 x 4 = 12, 4 (weight 0), 4 (DM, unweighted), and
  # proportions.
  drawn <- c(1, 2, 1,  2, 6, 4,  1, 2, 1,  0, 3, 1,  0.2, 0.3, 0.5)
  w <- s300_written(samples, drawn)
  got <- function(i) w$count[w$record == i][order(w$bin[w$record == i])]
  s300_equal(got(1), c(2, 4, 2))          # n = 8 again: the refit takes 0.5 x 8
  s300_equal(got(2), c(0.5, 1.5, 1))      # n = 3 again
  s300_equal(got(3), c(1, 2, 1))          # nothing to divide by
  s300_equal(got(4), c(0, 3, 1))          # the fit multiplies the term, not the fish
  s300_equal(got(5), c(2, 3, 5))          # proportions times the n of the fit, 10
})

test_that("section 6: a random deviation that the map fixes keeps the object's value", {
  set.seed(312)
  # The object is built at 0.7 for the fixed one; the configuration says 0.2.
  d <- s300_draw_fixed(4000, start = c(0, 0.7, 0), conf = c(0, 0.2, 0), fixed = 2,
                       sigma_r = 0.8)
  s300_equal(d[, 2], rep(0.7, 4000))
  # The others are drawn: SD 0.8 (its SD over 4000 draws is 1.1%).
  expect_true(all(abs(apply(d[, c(1, 3)], 2, sd) / 0.8 - 1) < 0.06))
})

test_that("R37, section 6: two indices, each centred by its own rows, with its own SD", {
  index <- list(list(V = c(10, 30), sd_log = c(0.4, 0.8), q = 2, tau = 0.3),
                list(V = c(100, 300, 500), sd_log = rep(0.12, 3), q = 0.5, tau = 0.16))
  r <- s300_indices(index, centred = TRUE)
  # Means of the two: 20 and 300.
  s300_equal(r$mean, log(c(c(10, 30) / 20 * 2, c(100, 300, 500) / 300 * 0.5)))
  s300_equal(r$sd, c(0.5, sqrt(0.64 + 0.09), rep(0.2, 3)))
})

test_that("index residuals without random effects: the SD with tau, the weight", {
  V <- c(10, 30)
  value <- c(25, 50)
  # Predictions 2 V = (20, 60); SD sqrt(.12^2 + .16^2) = .2 and sqrt(.3^2 + .16^2) = .34.
  z <- log(c(25 / 20, 50 / 60)) / c(0.2, 0.34)
  for (l in c(1, 0.25, 4)) {
    s300_equal(s300_index_exact_residuals(value, V, c(0.12, 0.3), q = 2, tau = 0.16,
                                          lambda = l), z * sqrt(l), label = paste("lambda", l))
  }
})

test_that("section 6: the penalty of the initial state is in the walk's, counted once", {
  s300_equal(s300_walk_penalty(5.5, initial = 2), 5.5)
  s300_equal(s300_walk_penalty(5.5, initial = 2, lambda = 3), 16.5)
})

test_that("section 6: simulate() draws deviations with a normal prior from both, or says why not", {
  # Decided 2027-01-01 (#361). SDs 0.6 and 1 together: 1 / sqrt(1 / 0.36 + 1) = 0.514.
  set.seed(3)
  z <- s300_draw_with_prior(n = 4000L)
  expect_lt(abs(stats::sd(z) - 0.6 / sqrt(1.36)), 0.02)
  expect_error(s300_draw_with_prior("student"), "rdev_y.*prior")
})

test_that("priors: lognormal is the density of the value on its own scale", {
  # log x ~ N(0.5, 0.4): the density of x has the 1 / x, and nothing more is added.
  s300_equal(s300_prior(2.5, "lognormal", 0.5, 0.4),
             log(2.5) + log(0.4) + 0.5 * log(2 * pi) + (log(2.5) - 0.5)^2 / (2 * 0.16))
})

test_that("theta of a record is that of its fleet, whatever order the records come in", {
  cfg <- s300_two_fleets()
  d <- cfg$data$compositions
  # Each fleet in turn has no sample in the first year, so the other one's record comes
  # first: one of the two orders is not that of theta's values.
  for (late in c("zed", "alpha")) {
    cfg$data$compositions <- d[!(d$fleet == late & d$year == min(d$year)), ]
    r <- s300_records(cfg)
    x <- r$compositions
    expect_false(x$fleet[1] == late)
    s300_equal(exp(r$parameters$log_lf_tau[x$dispersion]), ifelse(x$fleet == "zed", 2, 4),
               label = paste("theta,", late, "late"))
  }
})

test_that("residuals take the fitted proportions, with the constant", {
  # y = (6, 3, 1), a = 0.2: p = ((.6, .3, .1) + .2) / 1.6 = (.5, .3125, .1875), not the
  # proportions that simulation draws from. 10 fish, (6, 2, 2).
  s <- list(y = c(6, 3, 1), obs = c(6, 2, 2), n = 10, add_to_comp = 0.2)
  for (seed in 1:5) {
    set.seed(seed)
    u <- pnorm(s300_engine_residuals(list(s))$residual)
    expect_true(u[1] >= pbinom(5, 10, 0.5) - 1e-6 && u[1] <= pbinom(6, 10, 0.5) + 1e-6,
                label = paste("bin 1, seed", seed))
    # Of the 4 left, 2 in bin 2: .3125 / .5 = .625.
    expect_true(u[2] >= pbinom(1, 4, 0.625) - 1e-6 && u[2] <= pbinom(2, 4, 0.625) + 1e-6,
                label = paste("bin 2, seed", seed))
  }
})

test_that("theta of length samples and of weight samples, each from its own parameter", {
  q <- c(0.25, 0.45, 0.3)
  p <- c(0.2, 0.5, 0.3)
  sample <- function(type, theta) {
    list(y = p, obs = q, n = 8, theta = theta, distribution = "dirichlet",
         add_to_comp = 0, type = type)
  }
  samples <- list(sample("length", 1.5), sample("weight", 3))
  s300_equal(s300_engine_terms(samples, other = 50),
             -c(h_dir(q, 8 * 1.5 * p), h_dir(q, 8 * 3 * p)))
  r <- s300_engine_residuals(samples, other = 50)
  for (i in 1:2) {
    conc <- 8 * c(1.5, 3)[i] * p
    s300_equal(pnorm(r$residual[r$record == i][1:2]),
               c(pbeta(q[1], conc[1], sum(conc[2:3])),
                 pbeta(q[2] / (1 - q[1]), conc[2], conc[3])), 1e-6, label = paste("record", i))
  }
})

test_that("section 6: a weight of 0 gives 0, also for a composition term that is infinite", {
  # A Dirichlet proportion of 0 with a concentration below 1: the density is infinite.
  s <- list(y = c(1, 1, 1), obs = c(0, 0.4, 0.6), n = 1, theta = 0.5,
            distribution = "dirichlet", add_to_comp = 0)
  expect_identical(s300_engine_terms(list(s)), -Inf)
  s$lambda <- 0
  expect_identical(as.numeric(s300_engine_terms(list(s))), 0)
})

test_that("Dirichlet bins take no random number from the counts that follow them", {
  # A Dirichlet residual is exact, so a Dirichlet sample before a multinomial one leaves
  # its residuals as they are for the same seed.
  count <- s300_sample_of(10)
  other <- s300_sample_of(8, distribution = "dirichlet", theta = 5)
  for (seed in 1:3) {
    alone <- s300_seeded(seed, s300_residual_table(list(count)))
    after <- s300_seeded(seed, s300_residual_table(list(other, count)))
    expect_equal(after$residual[after$sample == 2], alone$residual)
  }
})

# After the independent review ---------------------------------------------------------

test_that("R37: two indices on one catchability version are each centred by their rows", {
  # Index a: V = (1, 3), mean 2. Index b: V = (10, 30), mean 20. q = 1, rows interleaved.
  rows <- data.frame(index = c("a", "b", "a", "b"), version = "v", V = c(1, 10, 3, 30),
                     creep = 0, creep_step = c(0, 0, 1, 1), omega = 1)
  s300_equal(exp(s300_shared_q(rows, c(v = 1))), c(0.5, 0.5, 1.5, 1.5))
  # Index a, 2 rows, creep 0.1: (1 + 0.1 step) V = (2, 4.4) from V = (2, 4), mean 3.2.
  # Index b, 3 rows, omega 2: V^2 = (100, 400, 900), mean 1400 / 3. q = 4.
  rows <- data.frame(index = c("a", "b", "a", "b", "b"), version = "v",
                     V = c(2, 10, 4, 20, 30), creep = c(0.1, 0, 0.1, 0, 0),
                     creep_step = c(0, 0, 1, 1, 2), omega = c(1, 2, 1, 2, 2))
  want <- numeric(5)
  want[c(1, 3)] <- 4 * c(2, 4.4) / 3.2
  want[c(2, 4, 5)] <- 4 * c(100, 400, 900) / (1400 / 3)
  s300_equal(exp(s300_shared_q(rows, c(v = 4))), want)
  # Uncentred, nothing is taken off: q (1 + c step) V^omega.
  s300_equal(exp(s300_shared_q(rows, c(v = 4), centred = FALSE)),
             4 * c(2, 100, 4.4, 400, 900))
})

test_that("R37: one index with two versions is centred by the rows of each", {
  rows <- data.frame(index = "a", version = c("early", "early", "late", "late"),
                     V = c(1, 3, 10, 30), creep = 0, creep_step = 0:3, omega = 1)
  s300_equal(exp(s300_shared_q(rows, c(early = 2, late = 5))), c(1, 3, 2.5, 7.5))
  # And two indices that share the late one only: b has V = (100, 300).
  rows <- rbind(rows, data.frame(index = "b", version = "late", V = c(100, 300), creep = 0,
                                 creep_step = 0:1, omega = 1))
  s300_equal(exp(s300_shared_q(rows, c(early = 2, late = 5))),
             c(1, 3, 2.5, 7.5, 2.5, 7.5))
})

# Residuals of data simulated from the model are standard normal: each residual is exactly
# N(0, 1), independent of the others, when its point is uniform in its range. 20000 samples
# of 2 fish, drawn here, not by opal's code. Ten checks, each two-sided at 5.5 normal SDs
# (3.8e-8), together below 4e-7 for a right code: the mean of N residuals is N(0, 1 / N);
# (N - 1) var is chi-square with N - 1 degrees of freedom; the correlation of the two bins'
# residuals times sqrt(N) is about N(0, 1). A point always in the middle gives an SD of
# 0.74 in bin 1, one near an end of the range a mean near 1.
test_that("residuals of simulated data are standard normal in mean, SD and independence", {
  R <- 20000
  p <- c(0.2, 0.5, 0.3)
  tail <- pnorm(-5.5)
  for (d in c("multinomial", "dirichlet_multinomial")) {
    set.seed(313)
    x <- if (d == "multinomial") t(rmultinom(R, 2, p)) else {
      g <- matrix(rgamma(3 * R, rep(4 * p, R)), 3)
      t(apply(g, 2, function(v) rmultinom(1, 2, v)))
    }
    theta <- if (d == "multinomial") NA else 4
    samples <- lapply(seq_len(R), function(i) {
      list(type = "length", x = x[i, ], p = p, theta = theta, distribution = d,
           n_cap = NA, var_adjust = 1)
    })
    set.seed(314)
    # In calls of 2,000 samples, without a new seed between them: a call copies its table once
    # for each sample, so its time grows with their square.
    r <- do.call(rbind, lapply(split(samples, ceiling(seq_len(R) / 2000)), s300_residual_table))
    z <- lapply(1:2, function(k) r$residual[r$bin == k])
    for (k in 1:2) {
      v <- z[[k]][!is.na(z[[k]])]
      N <- length(v)
      # Bin 2 is blank when both fish were in bin 1.
      expect_identical(N, if (k == 1) as.integer(R) else sum(x[, 1] < 2))
      label <- paste(d, "bin", k)
      # A point used twice shows; by chance fewer than one pair in the 20,000.
      expect_lt(sum(duplicated(v)), 5, label = paste("equal residuals,", label))
      expect_lt(abs(mean(v)) * sqrt(N), 5.5, label = paste("mean,", label))
      expect_gt(var(v), qchisq(tail, N - 1) / (N - 1), label = paste("variance,", label))
      expect_lt(var(v), qchisq(tail, N - 1, lower.tail = FALSE) / (N - 1),
                label = paste("variance,", label))
    }
    both <- !is.na(z[[2]])
    expect_lt(abs(cor(z[[1]][both], z[[2]][both])) * sqrt(sum(both)), 5.5,
              label = paste("correlation,", d))
  }
})

test_that("section 6: a square rebinning matrix is not taken for the identity", {
  # key %*% (10, 20) = (10, 13, 7); rebinned: 10 + 13 = 23, 0.4 x 7 = 2.8, 0.6 x 7 = 4.2.
  key <- cbind(c(0.6, 0.3, 0.1), c(0.2, 0.5, 0.3))
  rebin <- rbind(c(1, 1, 0), c(0, 0, 0.4), c(0, 0, 0.6))
  r <- s300_binned(c(10, 20), key, rebin)
  s300_equal(r$fixed, c(23, 2.8, 4.2))
  s300_equal(r$taped, c(23, 2.8, 4.2))
  s300_equal(s300_binned(c(10, 20), key, diag(3))$taped, c(10, 13, 7))
})

test_that("priors: each element of a parameter has its own form", {
  want <- -dnorm(2, 0, 1, log = TRUE) - dlnorm(3, 0, 1, log = TRUE)     # 5.539964
  s300_equal(want, 5.539964, 1e-6)
  s300_equal(s300_prior(c(2, 3), c("normal", "lognormal"), 0, 1), want)
  s300_equal(s300_prior(c(3, 2), c("lognormal", "normal"), 0, 1), want)
  s300_equal(s300_prior(c(2, 3, 4), c("normal", "lognormal", "student"), 0, 1),
             want - dt(4, 3, log = TRUE))
})

test_that("R57: one share label on two different parameters ties each to itself only", {
  cfg <- engine_config(data = engine_data(fleets = c("alpha_f", "beta_f")))
  k <- cfg$parameters$parameter == "selectivity" & cfg$parameters$index == 1
  theta <- cfg$parameters$parameter == "length_comp_theta"
  before <- c(s300_prior_count(cfg, "log_lf_tau"), s300_prior_count(cfg, "par_sel"))
  expect_equal(before[1], 2)
  apart <- s300_prior_of(cfg)
  # The two priors have other forms and values; the label is the same.
  cfg$parameters$share[k | theta] <- "x"
  expect_equal(c(s300_prior_count(cfg, "log_lf_tau"), s300_prior_count(cfg, "par_sel")),
               before - 1)
  # One term less of each. Theta's two are lognormal(1, 2) at 1: -log dnorm(0, 0, 2) on the
  # log. The two selectivity terms are equal, so either one is what the other fleet's is.
  s300_equal(cfg$parameters$prior_par1[theta], c(1, 1))
  without <- cfg
  without$parameters$share[k | theta] <- NA
  without$parameters$prior[which(k)[1]] <- "none"
  sel <- apart - s300_prior_of(without)
  expect_gt(sel, 0)
  s300_equal(apart - s300_prior_of(cfg), sel - dnorm(0, 0, 2, log = TRUE), 1e-8)
})

test_that("R57: one label with priors that differ in form, location, SD or weight stops", {
  # Setup's forms are fixed by the kind of a parameter, so this is on its table of priors.
  same <- s300_priors(c(0, 0), "normal", 3, 1)
  expect_identical(nrow(s300_counted_once(same)), 1L)
  other <- list(distribution = "student", par1 = 4, par2 = 2, lambda = 0.5)
  for (column in names(other)) {
    priors <- same
    priors[[column]][2] <- other[[column]]
    e <- tryCatch({
      s300_counted_once(priors)
      ""
    }, error = conditionMessage)
    expect_match(e, "first", label = paste(column, "differs: message"))
    expect_match(e, "second", label = paste(column, "differs: message"))
  }
})

test_that("R56: a Dirichlet-multinomial with a tiny theta puts all fish in one bin", {
  # theta = 1e-6: the shares are all but a point in one bin, bin i with probability p_i.
  # The gammas behind them are far below the smallest number, so they are drawn as logs.
  p <- c(0.6, 0.3, 0.1)
  o <- h_outcomes(3, 3)
  set.seed(315)
  d <- s300_draw(20000, p, 3, 1e-6, 0, "dirichlet_multinomial")
  s300_freq(d, o, apply(o, 1, function(x) exp(h_dm(x, p, 1e-6))), "tiny theta")
})

# A Dirichlet with an empty bin and no constant ----------------------------------------

s300_dirichlet_config <- function(a, empty = TRUE, lambda = 1, distribution = "dirichlet") {
  cfg <- engine_config()
  k <- cfg$likelihood$component == "length_composition"
  cfg$likelihood$distribution[k] <- distribution
  cfg$likelihood$add_to_comp[k] <- a
  cfg$likelihood$lambda[k] <- lambda
  if (empty) cfg$data$compositions$count[1] <- 0
  cfg
}
s300_error_of <- function(cfg) {
  tryCatch({
    s300_setup(cfg)
    ""
  }, error = conditionMessage)
}

test_that("an empty Dirichlet bin with add_to_comp 0 stops setup, which names the way out", {
  e <- s300_error_of(s300_dirichlet_config(0))
  expect_match(e, "add_to_comp")
  expect_match(e, "min_size|max_size|accumulate|[Pp]ool")
  # The density is infinite only there: with a constant, without an empty bin, with a
  # weight of 0, and for the counts' distributions setup goes on.
  expect_identical(s300_error_of(s300_dirichlet_config(1e-8)), "")
  expect_identical(s300_error_of(s300_dirichlet_config(0, empty = FALSE)), "")
  expect_identical(s300_error_of(s300_dirichlet_config(0, lambda = 0)), "")
  for (d in c("multinomial", "dirichlet_multinomial")) {
    expect_identical(s300_error_of(s300_dirichlet_config(0, distribution = d)), "", label = d)
  }
})

test_that("residuals of a model without compositions are an empty table", {
  cfg <- engine_config(data = engine_data(compositions = FALSE))
  r <- s300_config_residuals(cfg)
  expect_s3_class(r, "data.frame")
  expect_identical(nrow(r), 0L)
  expect_true(all(c("record", "bin", "residual", "include", "reason") %in% names(r)))
})

# Residuals of models with random effects ----------------------------------------------
# One random effect u ~ N(0, 0.4^2) behind all samples of a call: p(u) is proportional to
# exp(base + load u). The expected values integrate over u on a fine grid: given all cells
# before it, a count has the probabilities sum(w pmf(count; u)) / sum(w), where w is the
# density of u times that of those cells. The code integrates by the Laplace approximation,
# so the ends of a range are compared on the normal scale within 0.01.

s300_u <- seq(-3.2, 3.2, length.out = 2001)                  # 8 SDs of 0.4

s300_of_u <- function(x, distribution = "multinomial", theta = NA, n = sum(x),
                      base = log(c(2, 5, 3)), load = c(1, 0, -0.5)) {
  list(x = x, distribution = distribution, theta = theta, n = n, base = base, load = load)
}
# p(u): one row per grid point.
s300_p_u <- function(s) {
  y <- exp(outer(s300_u, s$load) + rep(s$base, each = length(s300_u)))
  y / rowSums(y)
}
# For every sample and every bin but the last: the range of the residual on the normal scale
# (a point for the Dirichlet), NA where no fish are left.
s300_exact_re <- function(samples) {
  w <- dnorm(s300_u, 0, 0.4)
  out <- list()
  for (j in seq_along(samples)) {
    s <- samples[[j]]
    p <- s300_p_u(s)
    K <- ncol(p)
    for (k in seq_len(K - 1L)) {
      rest <- rowSums(p[, (k + 1L):K, drop = FALSE])
      if (s$distribution == "dirichlet") {
        share <- s$x[k] / sum(s$x[k:K])
        a <- s$n * s$theta * p[, k]
        b <- s$n * s$theta * rest
        u <- sum(w * pbeta(share, a, b)) / sum(w)
        z <- c(qnorm(u), qnorm(u))
        w <- w * dbeta(share, a, b)
      } else {
        left <- sum(s$x[k:K])
        if (left == 0) {
          z <- c(NA, NA)
        } else {
          pmf <- vapply(0:left, function(c) {
            if (s$distribution == "multinomial") {
              dbinom(c, left, p[, k] / (p[, k] + rest))
            } else {
              a <- s$theta * p[, k]
              b <- s$theta * rest
              exp(lchoose(left, c) + lbeta(c + a, left - c + b) - lbeta(a, b))
            }
          }, numeric(length(s300_u)))
          prob <- colSums(w * pmf) / sum(w)
          x <- s$x[k]
          below <- sum(prob[seq_len(x)])
          above <- sum(prob[-seq_len(x + 1L)])
          # Each end from its smaller tail.
          at <- function(low, up) if (low < up) qnorm(low) else -qnorm(up)
          z <- c(at(below, prob[x + 1L] + above), at(below + prob[x + 1L], above))
          w <- w * pmf[, x + 1L]
        }
      }
      out[[length(out) + 1L]] <- data.frame(sample = j, bin = k, low = z[1], high = z[2])
    }
  }
  do.call(rbind, out)
}
# Where in its range a count's residual lies is random: uniform in probability (the
# randomised quantile residual), and, for a seed, not dependent on the model. So the same
# counts without a random effect (load 0), where the ranges are binomial or beta-binomial,
# give each cell's point u, and with it the value expected of the model with one. Ranges
# alone would pass most wrong values: they are wide. Tails are taken from the side that
# holds the smaller probability.
s300_point <- function(z, low, high) {
  side <- ifelse(low > 0, -1, 1)
  (pnorm(side * z) - pnorm(side * low)) / (pnorm(side * high) - pnorm(side * low))
}
s300_at_point <- function(u, low, high) {
  side <- ifelse(low > 0, -1, 1)
  side * qnorm(pnorm(side * low) + u * (pnorm(side * high) - pnorm(side * low)))
}
# The table of the code against the values from integration, within 0.01.
s300_check_re <- function(samples, seeds = 1:3, label = "") {
  want <- s300_exact_re(samples)
  still <- lapply(samples, function(s) {
    s$load <- 0 * s$load
    s
  })
  flat <- s300_exact_re(still)
  for (seed in seeds) {
    set.seed(seed)
    r <- s300_re_residuals(samples)
    at <- match(paste(want$sample, want$bin), paste(r$sample, r$bin))
    got <- r[at, ]
    gone <- is.na(want$low)
    expect_false(any(got$include[gone]), label = paste(label, "exhausted included"))
    expect_true(all(is.na(got$residual[gone])) && all(nzchar(got$reason[gone])),
                label = paste(label, "exhausted blank with a reason"))
    value <- want$low                              # a proportion: a point, no range
    count <- !gone & want$high > want$low
    if (any(count)) {
      set.seed(seed)
      u <- s300_point(s300_re_residuals(still)$residual[at], flat$low, flat$high)
      expect_true(all(u[count] > -1e-3 & u[count] < 1 + 1e-3),
                  label = paste(label, "seed", seed, "points of the ranges without u"))
      value[count] <- s300_at_point(u[count], want$low[count], want$high[count])
    }
    z <- got$residual[!gone]
    ok <- is.finite(z) & abs(z - value[!gone]) <= 0.01
    expect_true(all(ok) && all(got$include[!gone]), label = paste(
      label, "seed", seed, ":", paste(sprintf("%d/%d %.3f for %.3f", want$sample[!gone],
        want$bin[!gone], z, value[!gone])[!ok], collapse = "; ")))
    # The last bin of each sample is determined by the others.
    expect_false(any(r$include[r$bin == 3]))
  }
}

# Three samples of 10 fish, or of proportions, for a distribution.
s300_three <- function(distribution, theta = NA, x = list(c(3, 5, 2), c(3, 4, 3), c(4, 4, 2))) {
  # The size of a Dirichlet sample is 10; that of counts is their sum.
  lapply(x, function(v) {
    s300_of_u(v, distribution, theta, n = if (distribution == "dirichlet") 10 else sum(v))
  })
}
s300_dir_x <- list(c(0.25, 0.5, 0.25), c(0.3, 0.45, 0.25), c(0.35, 0.4, 0.25))

test_that("the exact ranges used below: a second route, and no random effect", {
  # With u all but fixed at 0 (load 0), they are the ranges of binomials.
  s <- s300_of_u(c(3, 5, 2), load = c(0, 0, 0))
  r <- s300_exact_re(list(s))
  s300_equal(r$low, qnorm(c(pbinom(2, 10, 0.2), pbinom(4, 7, 0.625))), 1e-8)
  s300_equal(r$high, qnorm(c(pbinom(3, 10, 0.2), pbinom(5, 7, 0.625))), 1e-8)
  # And of beta-binomials and betas: theta 4, so a = 4 p and b = 4 (1 - p) for bin 1.
  r <- s300_exact_re(list(s300_of_u(c(3, 5, 2), "dirichlet_multinomial", 4,
                                    load = c(0, 0, 0))))
  bb <- choose(10, 0:3) * beta(0:3 + 0.8, 10 - 0:3 + 3.2) / beta(0.8, 3.2)
  s300_equal(pnorm(c(r$low[1], r$high[1])), c(sum(bb[1:3]), sum(bb)), 1e-8)
  r <- s300_exact_re(list(s300_of_u(c(0.25, 0.5, 0.25), "dirichlet", 3, n = 10,
                                    load = c(0, 0, 0))))
  s300_equal(r$low, qnorm(c(pbeta(0.25, 6, 24), pbeta(0.5 / 0.75, 15, 9))), 1e-8)
  # The grid against integrate(), for the first cell.
  s <- s300_of_u(c(3, 5, 2))
  f <- function(u, c) {
    vapply(u, function(v) {
      y <- exp(s$base + s$load * v)
      dnorm(v, 0, 0.4) * pbinom(c, 10, y[1] / sum(y))
    }, 1)
  }
  r <- s300_exact_re(list(s))
  s300_equal(pnorm(c(r$low[1], r$high[1])),
             c(integrate(f, -4, 4, c = 2, rel.tol = 1e-10)$value,
               integrate(f, -4, 4, c = 3, rel.tol = 1e-10)$value), 1e-6)
})

test_that("random effects, multinomial: ordinary values, an outlier, exhausted samples", {
  s300_check_re(s300_three("multinomial"), label = "ordinary")
  # 20 of 30 fish in bin 3, expected there 0.3 of them.
  s300_check_re(list(s300_of_u(c(3, 5, 2)), s300_of_u(c(2, 8, 20)), s300_of_u(c(4, 4, 2))),
                label = "outlier")
  s300_check_re(list(s300_of_u(c(10, 0, 0)), s300_of_u(c(0, 0, 10)), s300_of_u(c(4, 4, 2))),
                label = "exhausted")
})

test_that("random effects, multinomial: a count far beyond what u can explain", {
  # u hardly moves p, so 100 of 100 fish in a bin expected to hold 20 stay an outlier: the
  # other counts are more than exp(25) times as probable as the observed one.
  load <- c(0.1, 0, -0.05)
  s300_check_re(list(s300_of_u(c(3, 5, 2), load = load), s300_of_u(c(100, 0, 0), load = load),
                     s300_of_u(c(4, 4, 2), load = load)), seeds = 1:2, label = "far")
})

test_that("random effects: the residuals of a chosen fleet are those of the full call", {
  # The other fleets' samples are still given: they say what u is.
  for (d in c("multinomial", "dirichlet_multinomial", "dirichlet")) {
    theta <- switch(d, multinomial = NA, dirichlet_multinomial = 20, dirichlet = 3)
    samples <- if (d == "dirichlet") s300_three(d, theta, s300_dir_x) else s300_three(d, theta)
    for (i in 1:3) samples[[i]]$fleet <- c("a", "b", "a")[i]
    set.seed(2)
    all <- s300_re_residuals(samples)
    set.seed(2)
    one <- s300_re_residuals(samples, fleets = "a")
    of_a <- one$sample %in% c(1, 3)
    expect_identical(one$include[of_a], all$include[of_a], label = d)
    expect_equal(one$residual[of_a], all$residual[of_a], tolerance = 1e-4, label = d)
    expect_false(any(one$include[!of_a]), label = d)
    expect_true(all(is.na(one$residual[!of_a])), label = d)
  }
})

test_that("random effects, Dirichlet-multinomial: ordinary, outlier, mass at 0 and at n", {
  dm <- "dirichlet_multinomial"
  s300_check_re(s300_three(dm, 20), label = "ordinary")
  s300_check_re(s300_three(dm, 20, list(c(3, 5, 2), c(2, 8, 20), c(4, 4, 2))),
                label = "outlier")
  # theta 0.5: theta p below 1 in every bin, so 0 and all fish are the likeliest counts.
  s300_check_re(s300_three(dm, 0.5, list(c(0, 7, 3), c(10, 0, 0), c(2, 5, 3))),
                label = "mass at 0 and n")
})

test_that("random effects, Dirichlet: ordinary values and an outlier", {
  s300_check_re(s300_three("dirichlet", 3, s300_dir_x), label = "ordinary")
  s300_check_re(s300_three("dirichlet", 3,
                           list(s300_dir_x[[1]], c(0.02, 0.08, 0.9), s300_dir_x[[3]])),
                label = "outlier")
})

test_that("random effects, index: exact for normal data, an outlier too", {
  y <- 1 + 0.7 + 0.2 * c(0.5, -1, 6, 0, -0.3)
  s300_near(s300_index_residuals(y, 0.2, mu = 1), s300_index_exact(y, 0.2, 1))
})

# A failed evaluation is a blank with a reason, never a number. The objective is NaN when
# one cell has one value: the observed count, one beside it, or one far out in a tail.
s300_check_failed <- function(samples, sample, bin, values, label) {
  set.seed(1)
  clean <- s300_re_residuals(samples)
  for (value in values) {
    set.seed(1)
    r <- s300_re_residuals(samples, nan = list(sample = sample, bin = bin, value = value))
    failed <- r$sample == sample & r$bin == bin
    what <- paste(label, "value", value)
    expect_true(is.na(r$residual[failed]), label = paste(what, "residual is blank"))
    expect_false(r$include[failed], label = paste(what, "included"))
    expect_true(nzchar(r$reason[failed]), label = paste(what, "has a reason"))
    expect_identical(r$include[!failed], clean$include[!failed], label = what)
    expect_equal(r$residual[!failed], clean$residual[!failed], tolerance = 1e-6,
                 label = what)
  }
}

test_that("random effects: an evaluation that fails blanks its cell and no other", {
  for (d in c("multinomial", "dirichlet_multinomial")) {
    samples <- s300_three(d, if (d == "multinomial") NA else 20)
    # Sample 2 (3, 4, 3), bin 1: beside the observed 3 on either side, and in each tail.
    s300_check_failed(samples, 2, 1, c(2, 4, 0, 10), paste(d, "middle sample"))
    # The observed count: of the last cell with a residual, since every later cell is given
    # it, so that it has no probability either.
    s300_check_failed(samples, 3, 2, 4, paste(d, "observed count"))
  }
  # Continuous data have the observed value only.
  s300_check_failed(s300_three("dirichlet", 3, s300_dir_x), 3, 2, 0.4, "dirichlet")
})

# Index residuals where the mean bends ---------------------------------------------------
# u ~ N(0, 1), log index y ~ N(m(u), sd^2) with a mean m that cannot go below a floor, sd
# small against the bend. Two references, both on grids written here. Exact: P(Y <= y) is
# the integral over u. Laplace: what an exact summation of RTMB's Laplace densities gives,
# f(y) = exp(-g(u*)) / sqrt(g''(u*)), g = -log of the joint density and u* its minimum. The
# code may differ from the exact value by what Laplace differs from it and 0.05 more, and
# from the Laplace value by 0.01.

s300_grid_u <- seq(-9, 9, by = 2e-4)

# `past`: list(y, m) of the value before, or NULL; `m`: a function of u.
s300_bent_exact <- function(y, sd, m, past = NULL) {
  log_w <- -s300_grid_u^2 / 2
  if (!is.null(past)) log_w <- log_w + dnorm(past$y, past$m(s300_grid_u), sd, log = TRUE)
  mean <- m(s300_grid_u)
  # On the log scale: far from all of the mean a tail underflows to 0.
  log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
  tail <- function(lower) {
    log_sum(log_w + pnorm((y - mean) / sd, lower.tail = lower, log.p = TRUE)) - log_sum(log_w)
  }
  low <- tail(TRUE)
  up <- tail(FALSE)
  if (low < up) qnorm(low, log.p = TRUE) else -qnorm(up, log.p = TRUE)
}
# The value with a given exact residual.
s300_bent_value <- function(z, sd, m, past = NULL) {
  uniroot(function(y) s300_bent_exact(y, sd, m, past) - z, c(-4, 9), tol = 1e-7)$root
}
s300_bent_laplace <- function(y, sd, m, past = NULL) {
  u <- seq(-9, 9, by = 1e-3)
  m1 <- splinefun(u, m(u), method = "natural")
  m2 <- if (is.null(past)) NULL else splinefun(u, past$m(u), method = "natural")
  prior <- u^2 / 2
  if (!is.null(past)) prior <- prior + (past$y - past$m(u))^2 / (2 * sd^2)
  # From where the density is nothing to where it is nothing, finer than the bend.
  bottom <- min(m(-8.5), y) - 9 * sd
  top <- max(y + 9 * sd, m(6.5))
  at <- sort(unique(c(seq(bottom, top, by = sd / 8), y)))
  # u* for all `at` at once: from the best of a coarse grid, then Newton.
  coarse <- seq(-9, 9, by = 0.01)
  g <- outer(at, m1(coarse), "-")^2 / (2 * sd^2)
  g <- sweep(g, 2L, prior[seq(1L, length(u), by = 10L)], "+")
  v <- coarse[max.col(-g, ties.method = "first")]
  for (step in 1:5) {
    d1 <- m1(v, 1)
    off <- m1(v) - at
    slope <- v + off * d1 / sd^2
    curve <- 1 + (d1^2 + off * m1(v, 2)) / sd^2
    if (!is.null(past)) {
      e1 <- m2(v, 1)
      behind <- m2(v) - past$y
      slope <- slope + behind * e1 / sd^2
      curve <- curve + (e1^2 + behind * m2(v, 2)) / sd^2
    }
    v <- v - slope / curve
  }
  stopifnot(curve > 0, abs(slope / curve) < 1e-4)
  nll <- v^2 / 2 + (at - m1(v))^2 / (2 * sd^2) + log(curve) / 2
  if (!is.null(past)) nll <- nll + (past$y - m2(v))^2 / (2 * sd^2)
  f <- exp(min(nll) - nll)
  area <- diff(at) * (head(f, -1) + tail(f, -1)) / 2
  k <- which(at == y)
  low <- sum(area[seq_len(k - 1L)])
  up <- sum(area) - low
  if (k <= length(area)) up <- sum(area[k:length(area)])
  stopifnot(f[1L] < 1e-12, f[length(f)] < 1e-6)
  if (low < up) qnorm(low / (low + up)) else -qnorm(up / (low + up))
}
s300_check_bent <- function(got, exact, laplace, label) {
  text <- sprintf("%s: %.3f, exact %.3f, Laplace %.3f", label, got, exact, laplace)
  expect_true(is.finite(got) && abs(got - exact) <= 0.05 + abs(laplace - exact),
              label = paste("near exact;", text))
  expect_true(is.finite(got) && abs(got - laplace) <= 0.01, label = paste("Laplace;", text))
}

s300_floor <- function(u) log(0.2 + 0.8 * exp(1.4 * u))

test_that("bent mean: the references agree where the mean is straight", {
  # y ~ N(u, sd^2 ), u ~ N(0, 1): exact and Laplace are both qnorm of N(0, 1 + sd^2).
  for (y in c(-4, 0.3, 4)) {
    want <- y / sqrt(1 + 0.05^2)
    s300_equal(s300_bent_exact(y, 0.05, identity), want, 1e-4)
    expect_lt(abs(s300_bent_laplace(y, 0.05, identity) - want), 1e-3)
  }
})

# The ordinary suite has one value at SD 0.02 with exact residuals 0 and 1, and the stock at
# SD 0.02 with 0. OPAL_EXTENDED_TESTS=true adds: -4, -1 and 4 and SD 0.05 for one value,
# pairs (the second value given the first) and the other residuals of the stock: about 10 s
# without them, 40 s with them.
s300_extended <- function() identical(Sys.getenv("OPAL_EXTENDED_TESTS"), "true")

# One value of one observation under s300_floor().
s300_check_one <- function(sd, z) {
  y <- s300_bent_value(z, sd, s300_floor)
  got <- s300_index_bent(y, sd, function(u) exp(log(0.2 + 0.8 * exp(1.4 * u))))
  s300_check_bent(got, z, s300_bent_laplace(y, sd, s300_floor),
                  paste("sd", sd, "residual", z))
}

# The stock of s300_index_stock(): the deviation is 1.4 u, the walk tabulated once.
s300_check_stock <- function(sd, residuals) {
  stock <- s300_index_stock(sd)
  u <- seq(-9, 9, by = 0.05)
  table <- splinefun(u, stock$log_mean(1.4 * u), method = "natural")
  s300_equal(table(c(-2.02, 0.02, 2.02)), stock$log_mean(1.4 * c(-2.02, 0.02, 2.02)), 1e-6)
  # A floor far below the middle, as above.
  expect_lt(table(-9) - table(0), log(0.3))
  m <- function(v) table(v) - table(0)                       # near 0, for the grids
  for (z in residuals) {
    y <- s300_bent_value(z, sd, m)
    s300_check_bent(stock$residual(y + table(0)), z, s300_bent_laplace(y, sd, m),
                    paste("stock, sd", sd, "residual", z))
  }
}

test_that("index residuals where one value's mean bends at a floor", {
  for (z in c(0, 1)) s300_check_one(0.02, z)
})

test_that("index residuals where the mean bends, through the whole engine", {
  s300_check_stock(0.02, 0)
})

test_that("index residuals where the mean bends: more values of one observation", {
  skip_if_not(s300_extended(), "Extended tests only.")
  for (z in c(-4, -1, 4)) s300_check_one(0.02, z)
  for (z in c(-4, -1, 0, 1, 4)) s300_check_one(0.05, z)
})

test_that("index residuals where the mean bends: the second value given the first", {
  skip_if_not(s300_extended(), "Extended tests only.")
  V <- function(u) rep(1, 2) * (0.2 + 0.8 * exp(1.4 * u))
  for (sd in c(0.02, 0.05)) {
    for (z in list(c(-1, 1), c(1, -1), c(-1, -4), c(0, 4))) {
      first <- s300_bent_value(z[1], sd, s300_floor)
      past <- list(y = first, m = s300_floor)
      second <- s300_bent_value(z[2], sd, s300_floor, past)
      got <- s300_index_bent(c(first, second), sd, V)
      label <- paste("sd", sd, "residuals", z[1], z[2])
      s300_check_bent(got[1], z[1], s300_bent_laplace(first, sd, s300_floor),
                      paste(label, "first"))
      s300_check_bent(got[2], z[2], s300_bent_laplace(second, sd, s300_floor, past),
                      paste(label, "second"))
    }
  }
})

test_that("index residuals where the mean bends: more of the whole engine", {
  skip_if_not(s300_extended(), "Extended tests only.")
  s300_check_stock(0.02, c(-4, -1, 1, 4))
  s300_check_stock(0.05, c(-4, -1, 0, 1, 4))
})

# What decides about a bin --------------------------------------------------------------
# With random effects, the bin's concentration (the 1e-4 rule), the reach of a count's sum
# and the reasons are decided by p at the mode of the random effects given the observations
# before that bin, earlier bins of its sample included, the other series held: not at the
# values in `parameters`, which a fit takes from all data. The toy model has one u ~
# N(0, sd^2), shares proportional to exp(base + load * u).

s300_loads <- function(x, load, distribution = "dirichlet", theta = 1, n = 1,
                       base = c(0, 0, 0)) {
  list(x = x, distribution = distribution, theta = theta, n = n, base = base, load = load)
}
s300_shares <- function(s, u) {
  y <- exp(s$base + s$load * u)
  y / sum(y)
}
# The log density of the first `bins` bins of a sample at u.
s300_loglik <- function(s, u, bins = 2L) {
  p <- s300_shares(s, u)
  sum(vapply(seq_len(bins), function(k) {
    rest <- sum(p[-seq_len(k)])
    left <- sum(s$x[k:length(s$x)])
    if (s$distribution == "dirichlet") {
      stats::dbeta(s$x[k] / left, s$n * s$theta * p[k], s$n * s$theta * rest, log = TRUE)
    } else if (s$distribution == "multinomial") {
      stats::dbinom(s$x[k], left, p[k] / (p[k] + rest), log = TRUE)
    } else {
      a <- s$theta * p[k]
      b <- s$theta * rest
      lchoose(left, s$x[k]) + lbeta(s$x[k] + a, left - s$x[k] + b) - lbeta(a, b)
    }
  }, 1))
}
# log posterior of u given whole samples and the first bins of one more.
s300_log_post <- function(u, whole, sd_u, part = NULL, bins = 0L) {
  stats::dnorm(u, 0, sd_u, log = TRUE) +
    sum(vapply(whole, s300_loglik, 1, u = u)) +
    if (bins > 0L) s300_loglik(part, u, bins) else 0
}
s300_mode <- function(..., range = c(-25, 30)) {
  u <- seq(range[1L], range[2L], by = 0.05)
  near <- u[which.max(vapply(u, s300_log_post, 1, ...))]
  stats::optimize(s300_log_post, near + c(-0.05, 0.05), ..., maximum = TRUE)$maximum
}

# A target sample whose bin 2 is thin: shares (1, 0.1 exp(-u), 1), size 1, theta 1. Before it
# one sample of the same series keeps u near 0; after it one puts u near 10, where bin 2 of
# the target would have a concentration of 2e-6.
s300_thin <- s300_loads(c(0.3, 0.05, 0.65), c(0, -1, 0), base = log(c(1, 0.1, 1)))
s300_at_u <- function(u, n) {
  y <- c(1, exp(-u), 1)
  s300_loads(y / sum(y), c(0, -1, 0), n = n)
}
s300_thin_exact <- function(whole, sd_u) {
  u <- seq(-4, 4, by = 0.002)
  lw <- vapply(u, s300_log_post, 1, whole = whole, sd_u = sd_u, part = s300_thin, bins = 1L)
  w <- exp(lw - max(lw))
  w <- w / sum(w)
  cdf <- vapply(u, function(v) {
    p <- s300_shares(s300_thin, v)
    stats::pbeta(0.05 / 0.7, p[2L], p[3L])
  }, 1)
  stats::qnorm(sum(w * cdf))
}

test_that("decided by the past: a later sample neither blanks a Dirichlet bin nor changes it", {
  before <- s300_at_u(0, 1000)
  later <- s300_at_u(10, 1e6)
  samples <- list(before, s300_thin, later)
  smoothed <- s300_mode(whole = samples, sd_u = 3)
  past <- s300_mode(whole = list(before), sd_u = 3, part = s300_thin, bins = 1L)
  expect_gt(s300_shares(s300_thin, past)[2L], 0.01)          # concentration above 1e-4
  expect_lt(s300_shares(s300_thin, smoothed)[2L], 1e-4)      # below it at all data
  want <- s300_thin_exact(list(before), 3)
  bin <- function(r) r[r$sample == 2 & r$bin == 2, ]
  with <- bin(s300_re_residuals(samples, sd_u = 3, at = smoothed))
  without <- bin(s300_re_residuals(samples[1:2], sd_u = 3))
  expect_identical(with$reason, "")
  expect_true(with$include)
  expect_lt(abs(with$residual - want), 0.01)
  expect_lt(abs(without$residual - want), 0.01)
})

test_that("decided by the past: a bin that is all but empty stays blank, whatever comes later", {
  # Anchors of shares (1, exp(-u), exp(-u)): the first puts u at 14, the later one near 2.
  # Given the first, bin 2 of the target has a concentration of 8.3e-5.
  anchor <- function(y, n) s300_loads(y / sum(y), c(0, -1, -1), n = 1, theta = n)
  before <- anchor(c(1, exp(-14), exp(-14)), 1e13)
  target <- s300_loads(c(0.999998, 1e-6, 1e-6), c(0, -1, -1), theta = 1000,
                       base = log(c(1, 0.1, 0.1)))
  later <- anchor(c(0.8, 0.1, 0.1), 1e14)
  smoothed <- log(8)                       # the later anchor's u: it dominates
  expect_lt(1000 * s300_shares(target, 14)[2L], 1e-4)
  expect_gt(1000 * s300_shares(target, smoothed)[2L], 1)
  cases <- list(list(before, target, later))
  # Without the later sample: blank already when the past is all there is.
  if (s300_extended()) cases <- c(cases, list(list(before, target)))
  for (samples in cases) {
    at <- if (length(samples) == 2L) 14 else smoothed
    r <- s300_re_residuals(samples, sd_u = 8, at = at)
    r <- r[r$sample == 2 & r$bin == 2, ]
    expect_identical(r$reason, "concentration below 1e-4")
    expect_false(r$include)
    expect_true(is.na(r$residual))
  }
})

# Gemini's counts. After the first sample (multinomial, bin 1 970 of 1000) u is near 4, and
# the second (Dirichlet-multinomial, theta 1, shares (exp(11 u), 1, 1)) has bin 1 90 of 100.
# Its bin 2 then has 0 or 10 of the 10 fish left, each with probability 0.5: the shapes are
# exp(-42). So the residual of the 0 there is at or below 0. The third sample draws u to 0.7.
s300_far <- list(
  s300_loads(c(970, 15, 15), c(1, 0, 0), "multinomial", NA, 1000),
  s300_loads(c(90, 0, 10), c(11, 0, 0), "dirichlet_multinomial", 1, 100),
  s300_loads(c(30, 485, 485), c(0, -1, -1), "multinomial", NA, 1000))

test_that("decided by the past: a count's sum reaches the mass that the past predicts", {
  smoothed <- s300_mode(whole = s300_far, sd_u = 3, range = c(-10, 12))
  expect_lt(abs(smoothed - 0.671), 0.01)
  u <- seq(-4, 10, by = 0.002)
  lw <- vapply(u, s300_log_post, 1, whole = s300_far[1], sd_u = 3, part = s300_far[[2]],
               bins = 1L)
  w <- exp(lw - max(lw))
  zero <- vapply(u, function(v) {
    p <- s300_shares(s300_far[[2]], v)
    exp(lbeta(p[2L], 10 + p[3L]) - lbeta(p[2L], p[3L]))
  }, 1)
  zero <- sum(w * zero) / sum(w)
  expect_lt(abs(zero - 0.5), 1e-6)
  # The point of the cell's range that the seed gives: from the same counts without u, where
  # bin 2 of the second sample is beta-binomial of 10 with shapes 1/3 and 1/3.
  flat <- lapply(s300_far, function(s) {
    s$load <- 0 * s$load
    s
  })
  cell <- function(r) r[r$sample == 2 & r$bin == 2, ]
  for (seed in 1:2) {
    set.seed(seed)
    z0 <- cell(s300_re_residuals(flat, sd_u = 3))$residual
    point <- stats::pnorm(z0) / exp(lbeta(1 / 3, 10 + 1 / 3) - lbeta(1 / 3, 1 / 3))
    expect_true(point > 0 && point < 1)
    set.seed(seed)
    r <- cell(s300_re_residuals(s300_far, sd_u = 3, at = smoothed))
    expect_identical(r$reason, "")
    expect_lt(r$residual, 1e-8)
    expect_lt(abs(r$residual - stats::qnorm(point * zero)), 0.01)
  }
})

test_that("decided by the past: another start of the random effects, the same residuals", {
  samples <- list(s300_at_u(0, 1000), s300_thin, s300_at_u(10, 1e6))
  run <- function(samples, at) {
    set.seed(5)
    s300_re_residuals(samples, sd_u = 3, at = at)
  }
  first <- run(samples, 0)
  expect_true(any(first$include))
  for (at in c(10, if (s300_extended()) -3)) {
    r <- run(samples, at)
    expect_identical(r[c("include", "reason")], first[c("include", "reason")])
    expect_equal(r$residual, first$residual, tolerance = 1e-4)
  }
  # Counts.
  first <- run(s300_far, 0)
  for (at in c(0.671, if (s300_extended()) 3.85)) {
    r <- run(s300_far, at)
    expect_identical(r[c("include", "reason")], first[c("include", "reason")])
    expect_equal(r$residual, first$residual, tolerance = 1e-4)
  }
})

test_that("decided by the past: without random effects the values in `parameters` decide", {
  s <- function(p, x) {
    list(x = x, p = p, theta = 1, distribution = "dirichlet", add_to_comp = 0, var_adjust = 1)
  }
  thin <- s(c(0.5, 5e-5, 0.49995), c(0.3, 0.05, 0.65))
  full <- s(c(0.2, 0.5, 0.3), c(0.3, 0.05, 0.65))
  for (samples in list(list(thin, full), list(thin), list(full, thin))) {
    r <- s300_residual_table(samples)
    i <- which(vapply(samples, function(x) x$p[1L] == 0.5, TRUE))
    two <- r[r$sample == i & r$bin == 2, ]
    expect_identical(two$reason, "concentration below 1e-4")
    expect_true(is.na(two$residual))
    one <- r[r$sample == i & r$bin == 1, ]
    expect_lt(abs(one$residual - stats::qnorm(stats::pbeta(0.3, 0.5, 0.5))), 1e-8)
  }
})

test_that("decided by the past: through the whole engine", {
  # The share of bin 1 of fleet a in 2002 is 0.015 at z = 0 and 5e-6 at z = -8. The later
  # sample, of fleet b in 2003, puts z near -8.
  s <- s300_stock_comps(c("a 2002", "b 2003"), theta = c(a = 3.3 / 76, b = 1e8 / 76),
                        z_obs = c(0, -8), n = c(76, 76), sigma = 0.5,
                        grid = seq(-11, 4, by = 0.05))
  smoothed <- s$smoothed()
  expect_gt(s$past_concentration(1, 1), 0.01)
  expect_lt(smoothed, -7)                    # concentration below 1e-4 there
  want <- s$exact(1, 1)
  for (at in c(0, smoothed)) {
    r <- s$residuals(at, fleets = "a")
    r <- r[r$record == 1 & r$bin == 1, ]
    expect_identical(r$reason, "")
    expect_lt(abs(r$residual - want), 0.01)
  }
})

test_that("random effects: composition residuals through the whole engine, against integration", {
  # Two Dirichlet samples, the second given the first.
  s <- s300_stock_comps(c("a 2002", "b 2003"), theta = c(a = 1, b = 1), z_obs = c(1, -1),
                        n = c(76, 76), sigma = 0.5, grid = seq(-4, 4, by = 0.02))
  r <- s$residuals(0)
  last <- r$bin == 9
  expect_identical(r$reason[last], rep("constrained final bin", 2L))
  expect_identical(r$include, !last)
  want <- mapply(s$exact, r$record[!last], r$bin[!last])
  expect_true(all(abs(r$residual[!last] - want) < 0.01))
})

# Fish only outside min_size, under "truncate" ------------------------------------------
# Every sample: 5 fish in the bin from 10, none in the bin from 20, the first kept with
# min_size 20. The 0.2.0 engine, which opal_setup() takes by default, puts the fish below
# min_size into that bin whatever `tails` says, so its data have no empty bin: the model must
# run, as it did before #300.
s300_below_min <- function(tails, empty_middle = FALSE, moved = FALSE) {
  data <- engine_data()
  comps <- as.data.frame(data$compositions)
  comps$count[comps$bin_lower == 10] <- if (moved) 0 else 5
  comps$count[comps$bin_lower == 20] <- if (moved) 5 else 0
  if (empty_middle) comps$count[comps$bin_lower == 50] <- 0
  tables <- lapply(unclass(data)[c("fleets", "catch", "indices")], as.data.frame)
  data <- s300_quiet(do.call(opal_data, c(tables, list(compositions = comps))))
  s300_quiet(weights(engine_config(data = data), "length_composition",
                     distribution = "dirichlet", add_to_comp = 0, min_size = 20, tails = tails))
}
s300_objective_of <- function(cfg) {
  model <- s300_quiet(opal_rtmb(opal_build(opal_obj(s300_quiet(opal_setup(cfg))))))
  list(value = model$fn(), gradient = model$gr())
}

test_that("an empty Dirichlet bin that the 0.2.0 engine fills does not stop a truncate model", {
  # The value is from before the CV of length was held outside the reference ages (#360).
  local_mocked_bindings(.opal_growth_cv_outside = function(cfg) "line")
  truncate <- s300_objective_of(s300_below_min("truncate"))
  expect_true(is.finite(truncate$value) && all(is.finite(truncate$gradient)))
  # The value on upstream dev before #300 (ca85ff29).
  expect_lt(abs(truncate$value - 372.4114870019), 1e-7)
  # By hand: 0.2.0's "truncate" puts the fish observed below min_size into the first bin it
  # keeps and drops those predicted there. 76 fish a sample, theta 1 at the start.
  report <- function(tails) {
    s300_quiet(opal_rtmb(opal_build(opal_obj(s300_quiet(opal_setup(s300_below_min(tails)))))))$report()
  }
  dropped <- report("truncate")
  p <- do.call(rbind, dropped$lf_pred)          # 2 fleets x 5 years, the bins from 20
  q <- c(5 + 0, 9, 16, 20, 14, 8, 3, 1) / 76
  term <- apply(p, 1, function(p) {
    a <- 76 * p
    -(lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) * log(q)))
  })
  s300_equal(dropped$lp_lf, term, 1e-8)
  # Dropped, not pooled: "accumulate" has the predicted fish below 20 in its first bin.
  # Without them every other bin has a larger share, all by the same factor.
  pooled <- do.call(rbind, report("accumulate")$lf_pred)
  ratio <- p[, -1L] / pooled[, -1L]
  expect_true(all(ratio > 1 + 1e-4))
  expect_true(all(abs(ratio / ratio[, 1L] - 1) < 1e-10))
  s300_equal(rowSums(p), rep(1, 10), 1e-12)
})

test_that("an empty Dirichlet bin that the 0.2.0 engine has too stops the model", {
  for (tails in c("accumulate", "truncate")) {
    expect_error(s300_quiet(opal_setup(s300_below_min(tails, empty_middle = TRUE))),
                 class = "opal_setup_dirichlet_zero")
  }
})

# Errors that no other test noticed (Gemini's N-1) ---------------------------------------
test_that("simulation: records that share a prediction keep their own constant", {
  # A Dirichlet-multinomial record draws from p with the constant 0.25, a multinomial one of
  # the same accumulator, biology and bins from p without it (R54).
  sample <- function(distribution, theta = NA) {
    list(y = c(5, 3, 2), obs = c(50, 30, 20), n = 100, theta = theta, add_to_comp = 0.25,
         distribution = distribution)
  }
  e <- s300_engine(list(sample("dirichlet_multinomial", 1e6), sample("multinomial")))
  e$inputs$composition_records$accumulator <- c(1L, 1L)
  set.seed(1)
  x <- matrix(s300_engine_draw(e, 500L), 6L)
  plain <- c(0.5, 0.3, 0.2)
  s300_near_means <- function(got, p) expect_true(all(abs(got - 100 * p) < 1))
  s300_near_means(rowMeans(x[1:3, ]), (plain + 0.25) / 1.75)
  s300_near_means(rowMeans(x[4:6, ]), plain)
})

test_that("samples below one fish: the message names the weight, and no type without fish", {
  heard <- function(samples) {
    e <- s300_engine(samples)$inputs
    msg <- character()
    withCallingHandlers(.opal_residual_data(e$composition_records, e$comp_obs),
                        message = function(m) {
                          msg <<- c(msg, conditionMessage(m))
                          invokeRestart("muffleMessage")
                        })
    paste(msg, collapse = " ")
  }
  s <- function(obs, lambda = 1, distribution = "multinomial", type = "length") {
    list(y = obs, obs = obs, n = sum(obs), lambda = lambda, distribution = distribution,
         type = type, theta = if (distribution == "multinomial") NA else 1)
  }
  # 4 fish of weight 0.2 are 0.8, beside 2.5: 0.8 of 3.3 is 24%.
  msg <- heard(list(s(c(2, 1, 1), 0.2), s(c(1, 1, 0.5))))
  expect_match(msg, paste("after n_cap, var_adjust and the weight) have no residual:",
                          "1 of 2 length samples, 24% of the sample size"), fixed = TRUE)
  # A Dirichlet weight sample has no fish to count.
  msg <- heard(list(s(c(0.2, 0.2, 0.1)), s(c(4, 3, 3), distribution = "dirichlet",
                                           type = "weight")))
  expect_match(msg, "have no residual: 1 of 1 length samples, 100% of the sample size",
               fixed = TRUE)
  expect_false(grepl("weight", msg))
})

test_that("random effects, Dirichlet: a sparse bin further on says nothing of this one", {
  # Bin 1 has the shapes 2 and 4.0005; bin 2 the concentration 5e-4. Bin 1 is observed at
  # all but 1 (1e-100 is left), where the integral fails: that is its reason, not an expected
  # share of 0.
  x <- c(1, 1e-100, 1e-100, 1e-100)
  s <- s300_loads(x, c(0, 0, 0, 0), theta = 1, n = 6.0005,
                  base = log(c(2, 5e-4, 2, 2)))
  r <- s300_re_residuals(list(s))
  expect_identical(r$reason[r$bin == 1],
                   "could not be calculated: an extreme outlier, or a failure of the integration")
  expect_true(is.na(r$residual[r$bin == 1]))
})

test_that("index residuals: an infinite one is blank", {
  # Creep of -0.25 a step: the fifth step has a prediction of 0, so an infinite residual.
  V <- c(2, 3, 2.5, 4, 3)
  t <- s300_index_tables(list(list(V = V, sd_log = 0.2, creep = -0.25, creep_step = 0:4)),
                         centred = FALSE)
  observed <- log(c(2, 2, 1, 1, 1))
  inputs <- c(s300_index_inputs(t), list(index_obs = observed))
  inputs$index_records$row <- 1:5
  testthat::local_mocked_bindings(.opal_engine = function(parameters, inputs) {
    list(vulnerable = V, vulnerable_unfished = rep(1, 5))
  }, .package = "opal")
  r <- .opal_index_residuals(inputs, t$parameters,
                             data.frame(fleet = rep("index", 5), year = 1:5))
  want <- (observed[1:4] - log(c(1, 0.75, 0.5, 0.25) * V[1:4])) / 0.2
  s300_equal(r$residual[1:4], want, 1e-10)
  expect_identical(r$include, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_true(is.na(r$residual[5]))
  expect_identical(r$reason[5], "non-finite residual")
})

test_that("R57: two large medians are one prior within a relative 1e-9 on the log scale", {
  # log(2e8) is 19.1, so 19.1e-9 of difference is allowed: more than 1e-9.
  set <- function(apart) {
    cfg <- s300_set_prior(s300_config(), "initial_f", 2e8, 0.5, target = "alpha_f")
    cfg <- s300_set_prior(cfg, "initial_f", 2e8 * exp(apart), 0.5, target = "beta_f")
    cfg$parameters$share[cfg$parameters$parameter == "initial_f"] <- "f"
    cfg
  }
  expect_equal(s300_prior_count(set(8e-9), "log_init_F_f"), 1)
  expect_error(s300_inputs(set(5e-8)), class = "opal_setup_share_conflict")
})
