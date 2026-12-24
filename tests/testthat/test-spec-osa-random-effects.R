# Spec tests of the one-step-ahead (OSA) composition residuals of opal_osa() in
# fits with random effects. Written from the specification, before the fix.
#
# The residual of bin j of a sample is the (randomised) quantile of its count
# given the counts of the bins before it. With a random effect of nearly no
# variance the random-effect route must give the same conditional distributions
# as a fixed-effect fit, which are known exactly and computed here with base R:
#   multinomial            x_j | earlier ~ Binomial(n_j, p_j / sum_{k>=j} p_k)
#   Dirichlet-multinomial  x_j | earlier ~ Beta-binomial(n_j, a_j, sum_{k>j} a_k)
#   Dirichlet              x_j / (mass left) | earlier ~ Beta(a_j, sum_{k>j} a_k)
# where n_j is the number of fish left in bins j, j+1, ...
#
# Tolerances (probability scale, pnorm(residual)):
# - sigma_r = 1e-5 moves the predicted proportions by about 1e-5 relative, so a
#   CDF moves by about that times sqrt(n) (< 1e-4);
# - a discrete residual sums a finite support (no quadrature), so 5e-4 is ample;
# - the Dirichlet residual is a numerical integral: RTMB's continuous
#   "oneStepGeneric" integrates a spline through a slice of the density, which
#   was seen to miss by 6e-3 for a correct beta density, so it gets 1e-2. The
#   defect's errors are far larger (up to the whole of 0 to 1), or blank.

osare_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
osare_tiny <- 1e-5

osare_attach <- function(data, parameters, map, random) {
  x <- osare_quiet(opal_build(opal_obj(data, parameters, map, random = random)))
  object <- opal_rtmb(x)
  # No optimisation: the residuals are wanted at these parameter values.
  osare_quiet(opal_attach_fit(x, list(par = object$par,
    objective = object$fn(object$par), convergence = 0L), check = FALSE))
}

# opal_example_inputs() with 8 length and weight bins, fishery 2 using fewer of
# them (bins 2 to 7), three samples of different sizes per fishery and stream.
osare_inputs <- function(family, sizes = osare_sizes, index = FALSE) {
  name <- c("multinomial", "Dirichlet", "Dirichlet-multinomial")[family]
  inputs <- opal_example_inputs(name)
  d <- inputs$data
  p <- inputs$parameters
  d$n_len <- d$n_wt <- 8L
  d$len_lower <- seq(20, by = 7.5, length.out = 8)
  d$len_upper <- d$len_lower + 7.5
  d$len_mid <- d$len_lower + 3.75
  d$len_bin_width <- 7.5
  d$wf_rebin_matrix <- diag(8)
  # The index is dropped unless wanted (its residuals take much of the time),
  # and then has 3 values per index.
  d$cpue_data <- d$cpue_data[seq(1, 48, by = 8), ]
  d$cpue_switch <- as.integer(index)
  # Dirichlet-multinomial: a concentration of 10. Dirichlet: alpha = 10 n p,
  # above 1 in every bin, so its densities have no singularity at the ends of
  # the support and a numerical integral can reach the tolerance.
  tau <- if (family > 1L) log(10) else 0
  p$log_lf_tau <- p$log_wf_tau <- rep(tau, 2)
  for (type in c("lf", "wf")) {
    n <- list(sizes[1:3], sizes[4:6])
    fields <- list(switch = family, n_f = c(3L, 3L), fishery_f = 1:2,
      year_fi = list(c(2L, 6L, 10L), c(3L, 7L, 11L)), n_fi = n,
      n_int_fi = lapply(n, as.integer), minbin = c(1L, 2L), maxbin = c(8L, 7L),
      obs_flat = rep(0, 42), obs_ints = rep(0L, 42), obs_prop = rep(1 / 8, 42))
    names(fields) <- paste0(type, "_", names(fields))
    d[names(fields)] <- fields
    d[[paste0("n_", type)]] <- 6L
  }
  list(data = d, parameters = p, map = inputs$map)
}

# Sizes of the six samples of a stream: fishery 1, then fishery 2. The small
# set is for tests of what must not change, to keep them fast.
osare_sizes <- c(12, 30, 20, 36, 0, 18)
osare_small <- c(8, 12, 10, 9, 0, 11)
osare_bins <- c(8L, 8L, 8L, 6L, 6L, 6L)

osare_set <- function(d, type, family, obs) {
  flat <- unlist(obs, use.names = FALSE)
  if (family == 1L) d[[paste0(type, "_obs_flat")]] <- flat
  if (family == 2L) d[[paste0(type, "_obs_prop")]] <- flat
  if (family == 3L) d[[paste0(type, "_obs_ints")]] <- as.integer(flat)
  d
}

# Observations simulated from the model's predictions (no random deviations),
# with the model's own distribution, except that multinomial data are
# overdispersed when `empty` (counts far in the tails of the binomials, the
# usual state of real data). With `empty`, samples 1 and 4 have no fish
# in their upper bins.
osare_observe <- function(inputs, family, empty = TRUE, seed = 11L) {
  d <- inputs$data
  p <- inputs$parameters
  sizes <- unlist(d$lf_n_fi)
  # A first pass with flat observations gives the predictions.
  for (type in c("lf", "wf")) {
    flat <- unlist(Map(function(n, k) {
      if (family == 2L) rep(1 / k, k) else
        c(n - (k - 1) * (n %/% k), rep(n %/% k, k - 1))
    }, sizes, osare_bins))
    d <- osare_set(d, type, family, list(flat))
  }
  x <- osare_attach(d, p, inputs$map, character())
  report <- opal_report(x)
  had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, .GlobalEnv))
  set.seed(seed)
  for (type in c("lf", "wf")) {
    obs <- lapply(seq_along(sizes), function(s) {
      prob <- report[[paste0(type, "_pred_row")]][[s]]
      n <- sizes[s]
      if (n == 0) return(if (family == 2L) prob else numeric(length(prob)))
      if (family > 1L || empty) {
        alpha <- prob * if (family == 2L) 10 * n else 10
        g <- stats::rgamma(length(prob), shape = pmax(alpha, 0.3))
        prob <- g / sum(g)
      }
      if (family == 2L) return(prob)
      obs <- as.numeric(stats::rmultinom(1, n, prob))
      # Empty upper bins. The last fish of each sample is alone in its bin
      # (1 of 1 left, not the final bin), the case where the count takes all
      # that is left with a high probability.
      if (empty && s == 1L) obs <- c(0, 1, 2, 3, 5, 1, 0, 0)
      if (empty && s == 2L) obs <- c(1, 2, 3, 5, 18, 1, 0, 0)
      if (empty && s == 4L) obs <- c(2, 4, 7, 22, 1, 0)
      if (empty && s == 6L) obs <- c(1, 2, 4, 10, 1, 0)
      obs
    })
    d <- osare_set(d, type, family, obs)
  }
  inputs$data <- d
  inputs
}

# The same data, as a fit with fixed effects only (`sigma = NULL`) or with
# `rdev_y` random with standard deviation `sigma`.
osare_fit <- function(inputs, sigma = NULL) {
  p <- inputs$parameters
  map <- inputs$map
  if (!is.null(sigma)) {
    p$log_sigma_r <- log(sigma)
    map$rdev_y <- NULL
  }
  osare_attach(inputs$data, p, map,
               if (is.null(sigma)) character() else "rdev_y")
}

# For speed, where one stream is enough: weight samples get lambda 0.
osare_lf_only <- function(inputs) {
  inputs$data$lambdas <- list(wf = c(0, 0))
  inputs
}

osare_result <- function(x, seed = 3L) {
  opal_derived(osare_quiet(opal_osa(x, seed = seed)), "osa")
}

# The exact conditional distribution of every bin of one stream, in the order
# of the residual table: `lower` and `upper` bound pnorm(residual), and
# `exists` says whether the bin has a residual.
osare_exact <- function(x, type, family) {
  d <- x$data
  predicted <- opal_report(x)[[paste0(type, "_pred_row")]]
  sizes <- unlist(d[[paste0(type, "_n_fi")]])
  fishery <- rep(d[[paste0(type, "_fishery_f")]], d[[paste0(type, "_n_f")]])
  lambda <- d$lambdas[[type]]
  if (is.null(lambda)) lambda <- c(1, 1)
  observed <- d[[paste0(type, "_", c("obs_flat", "obs_prop", "obs_ints")[family])]]
  offset <- 0L
  do.call(rbind, lapply(seq_along(sizes), function(s) {
    prob <- as.numeric(predicted[[s]])
    k <- length(prob)
    obs <- observed[offset + seq_len(k)]
    offset <<- offset + k
    # Multinomial counts are rounded, as in the fixed-effect route.
    if (family == 1L) obs <- floor(obs + 0.5)
    f <- fishery[s]
    tau <- exp(x$parameters[[paste0("log_", type, "_tau")]][f])
    alpha <- prob * tau * if (family == 2L) sizes[s] else 1
    out <- data.frame(row = s, pos = seq_len(k), lower = NA_real_,
                      upper = NA_real_, exists = FALSE)
    if (sizes[s] == 0 || lambda[f] == 0) return(out)
    for (j in seq_len(k - 1L)) {
      left <- sum(obs[j:k])
      if (left <= 0) next
      a <- alpha[j]
      b <- sum(alpha[(j + 1L):k])
      if (family == 2L) {
        out$lower[j] <- out$upper[j] <- stats::pbeta(obs[j] / left, a, b)
      } else {
        mass <- if (family == 1L) {
          stats::dbinom(0:left, left, prob[j] / sum(prob[j:k]))
        } else {
          exp(lchoose(left, 0:left) + lbeta(0:left + a, left - 0:left + b) - lbeta(a, b))
        }
        cdf <- c(0, cumsum(mass))
        out$lower[j] <- cdf[obs[j] + 1L]
        out$upper[j] <- min(1, cdf[obs[j] + 2L])
      }
      out$exists[j] <- TRUE
    }
    out
  }))
}

osare_expect_exact <- function(x, family, tol) {
  result <- osare_result(x)
  for (type in c("lf", "wf")) {
    r <- result$residuals[result$residuals$type == type, ]
    e <- osare_exact(x, type, family)
    info <- paste("family", family, type)
    expect_identical(nrow(r), nrow(e), info = info)
    # A residual exactly where the exact value exists, and finite there.
    expect_identical(r$include, e$exists, info = info)
    expect_identical(is.finite(r$residual), e$exists, info = info)
    u <- stats::pnorm(r$residual)
    outside <- e$exists & !(is.finite(u) & u >= e$lower - tol & u <= e$upper + tol)
    expect_identical(sum(e$exists & !is.finite(u)), 0L,
                     label = paste(info, "blank residuals"))
    expect_identical(sum(outside & is.finite(u)), 0L,
                     label = paste(info, "residuals outside the exact range"))
    if (family != 2L) {
      # Randomised within the range, not placed at one end of it.
      wide <- e$exists & is.finite(u) & e$upper - e$lower > 0.02
      v <- ((u - e$lower) / (e$upper - e$lower))[wide]
      if (length(v) > 10L) {
        expect_gt(mean(v), 0.2)
        expect_lt(mean(v), 0.8)
        expect_gt(stats::sd(v), 0.15)
      }
    }
  }
}

# One data set and fit per family, shared between the tests.
osare_cache <- new.env(parent = emptyenv())
osare_data <- function(family, small = FALSE, index = FALSE) {
  key <- paste("data", family, small, index)
  if (is.null(osare_cache[[key]])) {
    sizes <- if (small) osare_small else osare_sizes
    osare_cache[[key]] <- osare_observe(osare_inputs(family, sizes, index),
                                        family, empty = !small)
  }
  osare_cache[[key]]
}

test_that("multinomial residuals are exact when the random effect has no variance", {
  osare_expect_exact(osare_fit(osare_data(1L), osare_tiny), 1L, 5e-4)
})

test_that("Dirichlet-multinomial residuals are exact when the random effect has no variance", {
  osare_expect_exact(osare_fit(osare_data(3L), osare_tiny), 3L, 5e-4)
})

test_that("Dirichlet residuals are exact when the random effect has no variance", {
  osare_expect_exact(osare_fit(osare_data(2L), osare_tiny), 2L, 1e-2)
})

test_that("a fishery with lambda 0 does not disturb the other residuals", {
  inputs <- osare_data(3L)
  inputs$data$lambdas <- list(lf = c(0, 1), wf = c(1, 0))
  osare_expect_exact(osare_fit(inputs, osare_tiny), 3L, 5e-4)
})

test_that("fractional multinomial counts give residuals where fish are left", {
  inputs <- osare_data(1L)
  for (type in c("lf", "wf")) {
    name <- paste0(type, "_obs_flat")
    counts <- inputs$data[[name]]
    # Offsets of at most 0.3 round back to the whole counts above.
    offset <- rep_len(c(0.3, -0.3, 0.2, -0.2), length(counts))
    inputs$data[[name]] <- ifelse(counts > 0, counts + offset, 0)
    ends <- cumsum(osare_bins)
    inputs$data[[paste0(type, "_n_fi")]] <- unname(split(vapply(seq_along(ends),
      function(s) sum(inputs$data[[name]][(ends[s] - osare_bins[s] + 1L):ends[s]]),
      numeric(1)), rep(1:2, each = 3)))
  }
  # The exact values here are those of the fixed-effect route (rounded counts).
  osare_expect_exact(osare_fit(inputs, osare_tiny), 1L, 5e-4)
})

test_that("with rdev_y random, every bin with fish left has a plausible residual", {
  for (family in 1:3) {
    x <- osare_fit(osare_lf_only(osare_data(family, small = TRUE)), 0.3)
    result <- osare_result(x)
    type <- "lf"
    r <- result$residuals[result$residuals$type == type, ]
    exists <- osare_exact(x, type, family)$exists
    info <- paste("family", family, type)
    expect_identical(is.finite(r$residual), exists, info = info)
    z <- r$residual[is.finite(r$residual)]
    # About 25 roughly standard normal values: wide limits.
    expect_lt(max(abs(z)), 5, label = paste(info, "largest residual"))
    expect_lt(abs(mean(z)), 0.6, label = paste(info, "mean"))
    expect_gt(stats::sd(z), 0.5, label = paste(info, "SD"))
    expect_lt(stats::sd(z), 1.6, label = paste(info, "SD"))
  }
})

# What must not change ---------------------------------------------------

test_that("fixed-effect residuals are the exact randomised quantiles of the seed", {
  for (family in 1:3) {
    x <- osare_fit(osare_data(family))
    result <- osare_result(x, seed = 5L)
    had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    old <- if (had) get(".Random.seed", .GlobalEnv)
    set.seed(5L)
    for (type in c("lf", "wf")) {
      e <- osare_exact(x, type, family)
      u <- rep(NA_real_, nrow(e))
      # Stored input order, then ascending bin.
      draw <- if (family == 2L) 0 else stats::runif(sum(e$exists))
      u[e$exists] <- e$lower[e$exists] + draw * (e$upper - e$lower)[e$exists]
      r <- result$residuals[result$residuals$type == type, ]
      expect_identical(r$include, e$exists)
      expect_equal(stats::pnorm(r$residual), u, tolerance = 1e-8)
    }
    if (had) assign(".Random.seed", old, .GlobalEnv)
  }
})

test_that("index residuals are unchanged, fixed or with no random variance", {
  for (sigma in list(NULL, osare_tiny)) {
    x <- osare_fit(osare_lf_only(osare_data(3L, small = TRUE, index = TRUE)), sigma)
    r <- osare_result(x)$residuals
    r <- r[r$type == "cpue", ]
    report <- opal_report(x)
    expected <- (log(x$data$cpue_data$value) - log(report$cpue_pred)) / report$cpue_sigma
    expect_equal(r$residual, as.numeric(expected),
                 tolerance = if (is.null(sigma)) 1e-10 else 1e-3)
  }
})

test_that("the composition likelihood of the report is the ordinary density", {
  for (family in c(1L, 3L)) {
    x <- osare_fit(osare_data(family))
    report <- opal_report(x)
    for (type in c("lf", "wf")) {
      observed <- x$data[[paste0(type, "_", if (family == 1L) "obs_flat" else "obs_ints")]]
      obs <- split(observed, rep(1:6, osare_bins))
      expected <- vapply(1:6, function(s) {
        if (osare_sizes[s] == 0) return(0)
        p <- as.numeric(report[[paste0(type, "_pred_row")]][[s]])
        if (family == 1L) return(-stats::dmultinom(obs[[s]], prob = p, log = TRUE))
        a <- 10 * p
        n <- osare_sizes[s]
        -(lgamma(n + 1) - sum(lgamma(obs[[s]] + 1)) + lgamma(sum(a)) -
            lgamma(n + sum(a)) + sum(lgamma(obs[[s]] + a) - lgamma(a)))
      }, numeric(1))
      expect_equal(as.numeric(report[[paste0("lp_", type)]]), expected, tolerance = 1e-10)
    }
  }
})

# The reference numbers are those of the code before the fix (opal 0.2.4,
# a582724a); the fix concerns residuals only. 1e-6 allows for another BLAS or
# platform in the Laplace approximation and RTMB's index residuals.
osare_reference <- list(objective = 32.2482390908,
  gradient = c(-0.169172207264, 0.818348943811, -8.28834907556),
  cpue = c(0.29877961637, 0.0771100451551, -0.63285533057, 1.38585070455))

test_that("objective, gradient, report and index residuals of a random fit are unchanged", {
  x <- osare_fit(osare_lf_only(osare_data(3L, small = TRUE, index = TRUE)), 0.3)
  object <- opal_rtmb(x)
  objective <- as.numeric(object$fn(object$par))
  gradient <- as.numeric(object$gr(object$par))
  report <- opal_report(x)
  y <- osare_quiet(opal_osa(x, seed = 3))
  result <- opal_derived(y, "osa")
  cpue <- result$residuals$residual[result$residuals$type == "cpue"]
  expect_equal(objective, osare_reference$objective, tolerance = 1e-6)
  expect_equal(gradient, osare_reference$gradient, tolerance = 1e-6)
  expect_equal(cpue[c(1, 2, 4, 6)], osare_reference$cpue, tolerance = 1e-6)
  # opal_osa() leaves the model as it was.
  expect_identical(opal_report(y), report)
  again <- opal_rtmb(y)
  expect_equal(as.numeric(again$fn(again$par)), objective, tolerance = 1e-8)
})

test_that("a seed fixes the residuals and the caller's random state is restored", {
  x <- osare_fit(osare_lf_only(osare_data(3L, small = TRUE)), 0.3)
  had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, .GlobalEnv))
  set.seed(100)
  before <- .Random.seed
  first <- osare_result(x, seed = 8L)
  expect_identical(.Random.seed, before)
  stats::runif(5)
  second <- osare_result(x, seed = 8L)
  expect_identical(second$residuals, first$residuals)
  other <- osare_result(x, seed = 9L)
  expect_false(identical(other$residuals$residual, first$residuals$residual))
})
