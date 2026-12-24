# Densities of the compositions. The ordinary ones, for fitting and simulation,
# are RTMBdist's and RTMB's. While opal_osa() computes the residuals of a fit
# with random effects (RTMB passes an "osa" object), a composition is the
# product of the distributions of each bin given the bins before it: binomial
# (multinomial) or beta-binomial (Dirichlet-multinomial), as in
# .opal_composition_pit(). The last bin is what is left and has no term.
# These densities have the indicators of method = "oneStepGeneric" only.

# Counts. `size` is the number of fish in the sample, as data: oneStepPredict()
# varies a count, which must not change the sample size. `density(count, total,
# w, rest)` is the log density of a bin's count, of the `total` fish left, for
# the weight `w` of the bin and `rest` of the bins after it. A count above
# `total` is impossible. Its log density cannot be -Inf, because the random
# effects are then not found, so it is `impossible`: exp() of it is 0, also with
# a small lambda, and the objective keeps enough digits to find them. The
# density itself is evaluated at a count of 0 there, so that it stays finite, as
# it must in the bins that oneStepPredict() has switched off (keep = 0).
.opal_dcounts_osa <- function(x, size, weight, density, impossible = -1e6) {
  order <- order(attr(x@keep, "ord"))
  x <- x[order]
  weight <- weight[order]
  n <- length(x)
  ans <- 0
  total <- size
  if (n > 1L) for (i in seq_len(n - 1L)) {
    possible <- 0.5 * (1 + sign(total - x@x[i] + 0.5))
    count <- x@x[i] * possible
    rest <- sum(weight[seq.int(i + 1L, n)])
    ans <- ans + x@keep[i, 1L] *
      (density(count, total, weight[i], rest) * possible + impossible * (1 - possible))
    total <- total - count
  }
  ans
}

.opal_ddirmult <- function(x, size, alpha, log = FALSE) {
  if (!inherits(x, "osa")) return(RTMBdist::ddirmult(x, size, alpha, log = log))
  if (!isTRUE(log)) stop("OSA requires log densities.")
  if (ncol(x@keep) != 1L) stop("Dirichlet-multinomial OSA requires method = 'oneStepGeneric'.")
  .opal_dcounts_osa(x, size, alpha, function(count, total, a, b) {
    lgamma(total + 1) - lgamma(count + 1) - lgamma(total - count + 1) +
      lgamma(count + a) + lgamma(total - count + b) - lgamma(total + a + b) +
      lgamma(a + b) - lgamma(a) - lgamma(b)
  })
}

# stats::dmultinom rounds counts, unlike RTMB's AD method. Reports must
# follow the tape while retaining RTMB's simulation dispatch. `size` is used for
# one-step-ahead residuals only.
.opal_dmultinom <- function(x, prob, log = TRUE, size = NULL) {
  if (inherits(x, "osa") && isTRUE(log) && ncol(x@keep) == 1L && !is.null(size)) {
    return(.opal_dcounts_osa(x, size, prob, function(count, total, p, rest) {
      RTMB::dbinom(count, total, p / (p + rest), log = TRUE)
    }))
  }
  if (inherits(x, c("osa", "simref")) ||
      inherits(x, "advector") || inherits(prob, "advector")) {
    return(RTMB::dmultinom(x, prob = prob, log = log))
  }
  prob <- prob / sum(prob)
  r <- lgamma(sum(x) + 1) - sum(lgamma(x + 1)) +
    sum(x[x != 0] * log(prob[x != 0]))
  if (log) r else exp(r)
}
