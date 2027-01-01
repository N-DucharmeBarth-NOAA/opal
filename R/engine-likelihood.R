# The likelihoods of the new engine (#300) ---------------------------------------------
#
# dev/ENGINE-SPEC.md section 6. A likelihood is one function (R7). The observations are
# marked with RTMB's OBS() by the objective, and their class says what the function does:
#
#   ordinary numbers   fitting: the log density, from the cells with fish only (R31);
#   "simref"           simulate(): whole fish are drawn into `x`;
#   "osa"              one-step-ahead residuals: the product of the distributions of each
#                      bin given the bins before it.
#
# A composition likelihood is `f(x, p, theta, sample, p_draw)` and returns one number.
#   x       the sample's part of `comp_obs`
#   p       the expected proportions, with the constant `add_to_comp`; they sum to 1
#   theta   the dispersion on its natural scale; NULL for a distribution without one
#   sample  a list of data: `n`, the effective sample size; `cells`, the bins with fish;
#           `log_norm`, what depends on the data only (R30); `lambda`, its weight
#   p_draw  the proportions to simulate from (R54): without the constant if setup adds it to
#           the data. An argument is evaluated where it is used, so a fit does not make them.
# `.opal_composition_likelihoods` names the functions; the engine calls what it names.
#
# Sources
# * Compositions predicted from numbers at age, with a constant added to observed and
#   predicted proportions: opal 0.2.0 (R/likelihoods.R), from Darcy Webber's package sbt,
#   and Stock Synthesis (`addtocomp`; Methot and Wetzel 2013).
# * Residuals: Thygesen et al. (2017); for compositions Trijoulet et al. (2023). The split
#   of a multinomial into binomials is that of RTMB (dmultinom() for "osa").
# * Dirichlet-multinomial: the saturating form of Thorson et al. (2017), as in Stock
#   Synthesis (CompError 2). Its split into beta-binomials, and that of the Dirichlet into
#   betas: Trijoulet et al. (2023). opal 0.2.x took both densities from RTMBdist.

# Expected proportions -----------------------------------------------------------------

# A matrix product as one operation on the tape. Without the option of .opal_matmul(): the
# engine reads no R options (R4).
.opal_engine_product <- function(a, b) {
  if (!inherits(a, "advector") && !inherits(b, "advector")) return(a %*% b)
  before <- RTMB::TapeConfig()$matmul
  on.exit(RTMB::TapeConfig(matmul = before))
  RTMB::TapeConfig(matmul = "atomic")
  a %*% b
}

# Expected numbers in the bins of a sample, before they are divided by their sum: one
# column per row of `wanted`, which names an accumulator, a biology, a scheme and, in
# `partition_set`, the partitions that the sample covers, one of `partition_sets`.
# `compositions` has the numbers at age [age, partition] of each accumulator. What partitions
# share is a list with one element for each group of them, its `partitions` and the `value`:
# `keys[[b]]` has the length distributions at age [length, age] of biology b, `rebin` of a scheme
# may be such a list of matrices [bin, length] or one matrix for all, and `curves` has the
# selectivity at length of each accumulator whose numbers are before selectivity (R58), NULL
# for the others.
#
# The plain form is `rebin %*% sum over partitions of ((key %*% numbers) * curve)` for each
# sample. Partitions with one curve are a part of the sum: their curve follows the sum over
# them, so it is applied once when all partitions share it. All sums of a biology that have a
# curve are one product per key, and so are those that have none (R30, "batched"). For these,
# a key without parameters is multiplied by the rebinning matrix beforehand ("constant key").
# A scheme whose `rebin` differs between partitions is a sample for each matrix, over the
# partitions that have it; they are added at the end.
.opal_composition_binned <- function(wanted, compositions, keys, schemes, curves,
                                     partition_sets) {
  if (any(vapply(schemes[wanted$scheme], function(s) is.list(s$rebin), NA))) {
    pieces <- .opal_samples_by_rebin(wanted, schemes, partition_sets[wanted$partition_set])
    y <- .opal_composition_binned(pieces$wanted, compositions, keys, pieces$schemes, curves,
                                  pieces$partition_sets)
    return(lapply(seq_len(nrow(wanted)), function(i) Reduce(`+`, y[pieces$sample == i])))
  }
  out <- vector("list", nrow(wanted))
  curved <- !vapply(curves[wanted$accumulator], is.null, NA)
  batch <- .opal_key(wanted$biology, curved)
  for (of_b in split(seq_along(batch), factor(batch, unique(batch)))) {
    key <- keys[[wanted$biology[of_b[1L]]]]
    # A sum for each accumulator and set of partitions; `column` is that of each sample.
    of_sum <- .opal_key(wanted$accumulator, wanted$partition_set)
    first <- of_b[!duplicated(of_sum[of_b])]
    column <- match(of_sum, of_sum[first])
    with_curve <- curved[of_b[1L]]
    parts <- .opal_composition_parts(wanted$accumulator[first], compositions,
                                     if (with_curve) curves,
                                     partition_sets[wanted$partition_set[first]])
    constant <- !with_curve &&
      !any(vapply(key, function(k) inherits(k$value, "advector"), logical(1)))
    if (!constant) {
      at_length <- .opal_parts_together(.opal_numbers_at_length(parts, key), parts,
                                        length(first))
    }
    for (s in unique(wanted$scheme[of_b])) {
      k <- of_b[wanted$scheme[of_b] == s]
      rebin <- schemes[[s]]$rebin
      if (constant) {
        in_bins <- lapply(key, function(k) replace(k, "value", list(rebin %*% k$value)))
        # Without curves a sum is one part.
        y <- .opal_numbers_at_length(parts[column[k]], in_bins)
      } else {
        y <- at_length[, column[k], drop = FALSE]
        same <- nrow(rebin) == ncol(rebin) && all(rebin == diag(nrow(rebin)))
        if (!same) y <- .opal_engine_product(rebin, y)
      }
      for (j in seq_along(k)) out[[k[j]]] <- y[, j]
    }
  }
  out
}

# The samples `wanted` with one for each rebinning matrix of a scheme that has several, over
# the partitions of the sample that have it. `sample` is the row of `wanted` of each. Pieces
# without a partition are left out.
.opal_samples_by_rebin <- function(wanted, schemes, covered) {
  of_scheme <- lapply(schemes, function(s) {
    if (is.list(s$rebin)) s$rebin else list(list(partitions = NULL, value = s$rebin))
  })
  number <- split(seq_len(sum(lengths(of_scheme))), rep(seq_along(schemes), lengths(of_scheme)))
  pieces <- unlist(of_scheme, recursive = FALSE)
  sample <- rep(seq_len(nrow(wanted)), lengths(number)[wanted$scheme])
  scheme <- unlist(number[wanted$scheme], use.names = FALSE)
  members <- lapply(seq_along(sample), function(k) {
    of_piece <- pieces[[scheme[k]]]$partitions
    if (is.null(of_piece)) covered[[sample[k]]] else intersect(covered[[sample[k]]], of_piece)
  })
  some <- lengths(members) > 0L
  sets <- unique(members[some])
  wanted <- wanted[sample[some], , drop = FALSE]
  wanted$scheme <- scheme[some]
  wanted$partition_set <- match(members[some], sets)
  list(wanted = wanted, sample = sample[some], partition_sets = sets,
       schemes = lapply(pieces, function(piece) list(rebin = piece$value)))
}

# The parts of each sum over the partitions `covered[[j]]` of `accumulator[j]`: those that
# share a curve at length, with their `numbers` at age, the `curve` and the `column` of the
# sum. Without curves a sum is one part.
.opal_composition_parts <- function(accumulator, compositions, curves, covered) {
  if (!all(lengths(covered))) {
    stop("internal: a composition sample covers no partition.", call. = FALSE)
  }
  parts <- lapply(seq_along(accumulator), function(j) {
    shared <- if (is.null(curves)) list(list(partitions = covered[[j]])) else
      curves[[accumulator[j]]]
    of_sum <- lapply(shared, function(x) {
      list(column = j, numbers = compositions[[accumulator[j]]],
           partitions = intersect(x$partitions, covered[[j]]), curve = x$value)
    })
    # A sum over partitions that the fleet does not fish keeps an empty part: it is 0.
    some <- vapply(of_sum, function(part) length(part$partitions) > 0L, NA)
    if (any(some)) of_sum[some] else of_sum[1L]
  })
  unlist(parts, recursive = FALSE)
}

# Numbers at length, or in the bins of a sample, of each part, [length, part]: the sum over
# keys of key %*% numbers at age, with the partitions that share a key added first.
.opal_numbers_at_length <- function(parts, keys) {
  "[<-" <- ADoverload("[<-")
  out <- matrix(0, nrow(keys[[1L]]$value), length(parts))
  for (key in keys) {
    members <- lapply(parts, function(part) intersect(part$partitions, key$partitions))
    has <- which(lengths(members) > 0L)
    if (!length(has)) next
    N <- matrix(0, ncol(key$value), length(has))
    for (j in seq_along(has)) {
      N[, j] <- RTMB::rowSums(parts[[has[j]]]$numbers[, members[[has[j]]], drop = FALSE])
    }
    y <- .opal_engine_product(key$value, N)
    # One key for all partitions: no zeros to add to, which would cost time on the tape.
    if (length(keys) == 1L && length(has) == length(parts)) return(y)
    out[, has] <- out[, has] + y
  }
  out
}

# Each part times its curve, and the parts of a sum added: [length, sum].
.opal_parts_together <- function(at_length, parts, n_sum) {
  "[<-" <- ADoverload("[<-")
  if (is.null(parts[[1L]]$curve)) return(at_length)
  column <- vapply(parts, `[[`, 1L, "column")
  out <- matrix(0, nrow(at_length), n_sum)
  for (i in seq_along(parts)) {
    j <- column[i]
    y <- at_length[, i] * parts[[i]]$curve
    out[, j] <- if (j %in% column[seq_len(i - 1L)]) out[, j] + y else y
  }
  out
}

# Expected proportions from the numbers `y`, with the constant added to the proportions or,
# as in opal 0.2.0, to the numbers (R32). The guard makes them uniform when every number is
# 0 and is less than rounding otherwise, so no branch is taped.
.opal_composition_proportions <- function(y, constant, constant_form, guard = 1e-30) {
  n_bin <- length(y)
  if (constant_form == "numbers") {
    return((y + constant + guard / n_bin) / (sum(y) + n_bin * constant + guard))
  }
  p <- (y + guard / n_bin) / (sum(y) + guard)
  (p + constant) / (1 + n_bin * constant)
}

# Densities ----------------------------------------------------------------------------

# What a composition likelihood needs of the data `obs`, a list of samples of size `n`:
# the bins with fish, and the terms of the density without parameters. The Dirichlet reads
# every bin and has no such terms.
.opal_composition_constants <- function(obs, n, dirichlet) {
  log_norm <- lgamma(n + 1) - vapply(obs, function(x) sum(lgamma(x + 1)), numeric(1))
  log_norm[dirichlet] <- NA
  list(cells = Map(function(x, all) if (all) seq_along(x) else which(x > 0), obs, dirichlet),
       log_norm = log_norm)
}

# Counts, unrounded when fitting (R56). As a function of the data, lambda times this log
# density is that of n x lambda fish, so simulation draws that many.
.opal_multinomial <- function(x, p, theta, sample, p_draw) {
  if (inherits(x, "simref")) {
    if (sample$lambda != 0) sample$n <- sample$n * sample$lambda
    x[] <- stats::rmultinom(1L, .opal_drawn_size(sample), p_draw)
    return(0)
  }
  if (inherits(x, "osa")) {
    return(.opal_bins_in_turn(x, p, theta, sample$n, .opal_multinomial_bin))
  }
  k <- sample$cells
  sample$log_norm + sum(x[k] * log(p[k]))
}

# Log probability of `count` of the `left` fish that the bins before left over: binomial,
# for a bin with the expected proportion `p` and `rest` in the bins after it.
.opal_multinomial_bin <- function(count, left, p, rest, theta) {
  lgamma(left + 1) - lgamma(count + 1) - lgamma(left - count + 1) +
    count * log(p) + (left - count) * log(rest) - left * log(p + rest)
}

# Dirichlet-multinomial, the saturating form: concentration theta x p, whatever n is. Counts
# as they are, whole or not (R56); a bin without fish adds exactly 0 (R31).
.opal_dirichlet_multinomial <- function(x, p, theta, sample, p_draw) {
  if (inherits(x, "simref")) {
    share <- exp(.opal_log_dirichlet_draw(theta * p_draw))
    x[] <- stats::rmultinom(1L, .opal_drawn_size(sample), share)
    return(0)
  }
  if (inherits(x, "osa")) {
    return(.opal_bins_in_turn(x, p, theta, sample$n, .opal_dirichlet_multinomial_bin))
  }
  k <- sample$cells
  a <- theta * p[k]
  sample$log_norm + lgamma(theta) - lgamma(sample$n + theta) + sum(lgamma(x[k] + a) - lgamma(a))
}

# As .opal_multinomial_bin(), but beta-binomial.
.opal_dirichlet_multinomial_bin <- function(count, left, p, rest, theta) {
  a <- theta * p
  b <- theta * rest
  lgamma(left + 1) - lgamma(count + 1) - lgamma(left - count + 1) +
    lgamma(count + a) + lgamma(left - count + b) - lgamma(left + a + b) +
    lgamma(a + b) - lgamma(a) - lgamma(b)
}

# Dirichlet: observed proportions with concentration n x theta x p, every bin included.
.opal_dirichlet <- function(x, p, theta, sample, p_draw) {
  if (inherits(x, "simref")) {
    share <- exp(.opal_log_dirichlet_draw(sample$n * theta * p_draw))
    # The density needs values above 0.
    x[] <- pmax(share, .Machine$double.xmin)
    return(0)
  }
  if (inherits(x, "osa")) return(.opal_shares_in_turn(x, sample$n * theta * p, sample$logit))
  a <- sample$n * theta * p
  lgamma(sample$n * theta) - sum(lgamma(a)) + sum((a - 1) * log(x))
}

# The log density of proportions as the sum over the bins, each given the bins before it, as
# .opal_bins_in_turn(). RTMB must be given the logit of each bin's share of what the bins before
# it leave, which is beta, on the scale `logit` (.opal_logits()).
.opal_shares_in_turn <- function(x, a, logit) {
  if (is.null(logit)) stop("Dirichlet residuals need the logits of the shares.")
  if (ncol(x@keep) != 1L) stop("Composition residuals need method = \"oneStepGeneric\".")
  order <- order(attr(x@keep, "ord"))
  y <- (logit$at + (x@x - logit$at) * logit$scale$by[logit$cells] * logit$scale$times)[order]
  x <- x[order]
  a <- a[order]
  K <- length(a)
  total <- 0
  for (i in seq_len(K - 1L)) {
    b <- sum(a[(i + 1L):K])
    total <- total + x@keep[i, 1L] *
      (-a[i] * RTMB::logspace_add(0, -y[i]) - b * RTMB::logspace_add(0, y[i]) -
         lgamma(a[i]) - lgamma(b) + lgamma(a[i] + b))
  }
  total
}

# Logs of one draw of Dirichlet proportions. A gamma variable with a shape far below 1 is
# mostly too small for the computer; its log is not: a gamma of shape a is one of shape
# a + 1 times U^(1 / a). With such concentrations nearly all of the draw is in one bin, each
# with probability p, which draws set to 0 would lose. The relation: Marsaglia and Tsang (2000).
.opal_log_dirichlet_draw <- function(a) {
  log_g <- log(stats::rgamma(length(a), a + 1)) + log(stats::runif(length(a))) / a
  log_g <- log_g - max(log_g)
  log_g - log(sum(exp(log_g)))
}

# Whole fish: a size that is not whole is rounded up with its fraction as the probability.
.opal_drawn_size <- function(sample) {
  n <- sample$n
  floor(n) + (stats::runif(1L) < n - floor(n))
}

# The log density of whole counts as the sum over the bins of `bin`, each given the bins
# before it, for oneStepPredict(method = "oneStepGeneric"). The last bin is what is left. A
# bin counts when its indicator `keep` is 1, and the order is RTMB's. `n` is data: RTMB
# varies the counts, which must not change the size of the sample. A count above the fish
# left is impossible; `impossible` stands for -Inf, with which the random effects are not
# found, and `bin` is then read at 0, where it is finite.
.opal_bins_in_turn <- function(x, p, theta, n, bin, impossible = -1e6) {
  if (ncol(x@keep) != 1L) stop("Composition residuals need method = \"oneStepGeneric\".")
  order <- order(attr(x@keep, "ord"))
  x <- x[order]
  p <- p[order]
  K <- length(p)
  total <- 0
  left <- n
  for (i in seq_len(K - 1L)) {
    possible <- 0.5 * (1 + sign(left - x@x[i] + 0.5))
    count <- x@x[i] * possible
    value <- bin(count, left, p[i], sum(p[(i + 1L):K]), theta)
    total <- total + x@keep[i, 1L] * (value * possible + impossible * (1 - possible))
    left <- left - count
  }
  total
}

# Log probabilities of fewer fish in bin i than observed, of as many, and of more, given
# the bins before it, by the function `bin`.
.opal_count_tails <- function(bin) function(x, i, p, theta, n) {
  left <- sum(x[i:length(x)])
  value <- bin(0:left, left, p[i], sum(p[(i + 1L):length(p)]), theta)
  log_sum <- function(v) if (length(v)) max(v) + log(sum(exp(v - max(v)))) else -Inf
  j <- x[i] + 1
  c(below = log_sum(value[seq_len(j - 1)]), at = value[j], above = log_sum(value[-seq_len(j)]))
}

# The same of a proportion: the share of bin i in what the bins before it leave is beta. One
# value has probability 0.
.opal_dirichlet_tails <- function(x, i, p, theta, n) {
  after <- (i + 1L):length(p)
  share <- x[i] / sum(x[i:length(x)])
  a <- n * theta * p[i]
  b <- n * theta * sum(p[after])
  c(below = stats::pbeta(share, a, b, log.p = TRUE), at = -Inf,
    # From the other side: 1 - share loses digits near 1.
    above = stats::pbeta(sum(x[after]) / sum(x[i:length(x)]), b, a, log.p = TRUE))
}

# The composition likelihoods by the name of their `distribution`: `density`; `tails`, the
# log probabilities for the residual of a bin; `counts`, whether the data are fish or
# proportions; and `weighted`, whether lambda times the log density is the log density of
# lambda times as many fish, so that simulated data and residuals can follow the weight.
.opal_composition_likelihoods <- list(
  multinomial = list(density = .opal_multinomial,
                     tails = .opal_count_tails(.opal_multinomial_bin),
                     counts = TRUE, weighted = TRUE),
  dirichlet_multinomial = list(density = .opal_dirichlet_multinomial,
                               tails = .opal_count_tails(.opal_dirichlet_multinomial_bin),
                               counts = TRUE, weighted = FALSE),
  dirichlet = list(density = .opal_dirichlet, tails = .opal_dirichlet_tails,
                   counts = FALSE, weighted = FALSE))

# A property of each `distribution`.
.opal_composition_is <- function(distribution, property) {
  vapply(.opal_composition_likelihoods, `[[`, TRUE, property)[distribution]
}

# The terms of the objective -----------------------------------------------------------

# Minus the weighted log density of each row of `composition_records`. `comp_obs` is
# `inputs$comp_obs`, marked with OBS() by the objective; `walk` what .opal_engine()
# returned. Samples of one accumulator with the same bins and constant share `p`.
.opal_composition_terms <- function(comp_obs, walk, parameters, inputs) {
  "c" <- ADoverload("c")
  r <- inputs$composition_records
  if (!nrow(r)) return(numeric())
  expected <- .opal_composition_expected(r, walk, inputs)
  theta <- .opal_composition_theta(r, parameters)
  if (inherits(comp_obs, "simref")) {
    .opal_warn_unweighted(r, r$lambda == 0, "Compositions are simulated")
    .opal_message_small_concentration(r, expected, theta)
  }
  terms <- lapply(seq_len(nrow(r)), function(i) {
    x <- comp_obs[r$obs_start[i]:r$obs_end[i]]
    fitting <- !inherits(x, c("simref", "osa"))
    if (fitting && r$lambda[i] == 0) return(0)
    e <- expected[[i]]
    sample <- list(n = r$n[i], cells = r$cells[[i]], log_norm = r$log_norm[i],
                   lambda = r$lambda[i], logit = r$logit[[i]])
    density <- .opal_composition_likelihoods[[r$distribution[i]]]$density
    -r$lambda[i] * density(x, e$p, theta[[i]], sample, e$p_draw())
  })
  do.call(c, terms)
}

# The dispersion of each record, NULL for a distribution without one. The parameters
# `log_lf_tau` and `log_wf_tau` hold log theta, not the log of an SD (names of 0.2.0, R19).
.opal_composition_theta <- function(records, parameters) {
  at <- list(length = parameters$log_lf_tau, weight = parameters$log_wf_tau)
  lapply(seq_len(nrow(records)), function(i) {
    k <- records$dispersion[i]
    if (!is.na(k)) exp(at[[records$type[i]]][k])
  })
}

# The selectivity at length of each accumulator whose numbers are before selectivity (R58), by
# groups of partitions that share it, else NULL. A catch-weighted one has the selectivity of its
# removals; with a curve at length they have one (.opal_engine_check_accumulators()). An empty
# list when the walk kept no curve.
.opal_accumulator_curves <- function(walk, inputs) {
  if (all(vapply(walk$selectivity_at_length, is.null, NA))) return(list())
  a <- inputs$accumulators
  removals <- inputs$removals
  lapply(seq_len(nrow(a)), function(i) {
    s <- if (!is.na(a$selectivity[i])) a$selectivity[i] else
      removals$selectivity[removals$accumulator %in% a$accumulator[i]]
    # None: nothing adds to it (R18).
    if (length(s)) walk$selectivity_at_length[[s[1L]]]
  })
}

# For each record the expected proportions `p`, and a function for those to simulate from,
# `p_draw`: without the constant where setup adds it to the data (R54).
.opal_composition_expected <- function(records, walk, inputs) {
  id <- .opal_key(records$accumulator, records$partition_set, records$biology, records$scheme)
  wanted <- records[!duplicated(id), c("accumulator", "partition_set", "biology", "scheme")]
  y <- .opal_composition_binned(wanted, walk$compositions, lapply(walk$biology, `[[`, "key"),
                                inputs$schemes, .opal_accumulator_curves(walk, inputs),
                                inputs$partition_sets)
  y <- y[match(id, unique(id))]
  added <- .opal_constant_added(records$distribution, records$constant_form)
  same <- .opal_key(id, sprintf("%.17g", records$constant), records$constant_form, added)
  first <- which(!duplicated(same))
  lapply(first, function(i) {
    form <- records$constant_form[i]
    p <- .opal_composition_proportions(y[[i]], records$constant[i], form)
    list(p = p, p_draw = function() {
      if (added[i]) .opal_composition_proportions(y[[i]], 0, form) else p
    })
  })[match(same, same[first])]
}

# Whether setup adds the constant to data simulated for a refit: not to a Dirichlet, whose
# simulated samples have it, nor to a Dirichlet-multinomial, except under the legacy preset,
# which `constant_form` tells.
.opal_constant_added <- function(distribution, constant_form) {
  distribution == "multinomial" |
    (distribution == "dirichlet_multinomial" & constant_form == "numbers")
}

# Data from which theta cannot be estimated again (R54).
.opal_message_small_concentration <- function(records, expected, theta, limit = 0.01) {
  k <- which(records$distribution == "dirichlet")
  k <- k[vapply(k, function(i) {
    min(records$n[i] * theta[[i]] * expected[[i]]$p) < limit
  }, logical(1))]
  if (length(k)) {
    .opal_inform("simulate_dirichlet_concentration", paste0(
      "Simulated Dirichlet compositions of ", .opal_enumerate(records$fleet[k], 10L, quote = TRUE),
      " have bins with a concentration (n x theta x expected proportion) below ", limit,
      ": a fit to them overestimates theta. Pool the tails with min_size and max_size ",
      "(tails = \"accumulate\"), or raise add_to_comp."))
  }
}

# A warning that names the fleets whose weight the simulated data or residuals do not
# follow: weights of a distribution that has none, and the records in `also`.
.opal_warn_unweighted <- function(records, also, what) {
  k <- also | (!.opal_composition_is(records$distribution, "weighted") & !records$lambda %in% 0:1)
  if (any(k)) {
    warning(what, " without the weight (lambda) of the ",
            .opal_enumerate(paste(records$type[k], "samples of", records$fleet[k]), 10L),
            ".", call. = FALSE)
  }
}

# For opal_simulate() (#363); until then only tests use it. The simulated `comp_obs` as data
# for a refit with the same weights, n_cap NA and var_adjust
# 1: for each record and bin the `count`. A multinomial sample was drawn with n x lambda
# fish, and its lambda counts again in the refit, so it is written with n = fish / lambda. A
# Dirichlet sample keeps the n of the fit.
.opal_simulated_counts <- function(records, comp_obs) {
  divide <- .opal_composition_is(records$distribution, "weighted") & records$lambda != 0
  factor <- ifelse(divide, 1 / records$lambda, 1)
  factor[!.opal_composition_is(records$distribution, "counts")] <-
    records$n[!.opal_composition_is(records$distribution, "counts")]
  bins <- records$obs_end - records$obs_start + 1L
  data.frame(record = rep(records$record, bins), bin = sequence(bins),
             count = comp_obs[sequence(bins, records$obs_start)] * rep(factor, bins))
}

# Residuals ----------------------------------------------------------------------------

# The data that composition residuals are taken with, from the records and `comp_obs` of a
# fit: `records` and `comp_obs` of whole fish, for the samples that have residuals, and
# `table`, one row per record and bin of the fit, with the `reason` why a bin has none.
# Both presets (R56): a multinomial sample has n x lambda fish, rounded to the nearest
# whole number and divided over the bins by largest remainders. Dirichlet samples stay as
# they are.
# A sample below one fish has none: its proportions would need a larger variance than
# proportions can have. An n within 1e-9 of 1 is one fish.
.opal_residual_data <- function(records, comp_obs, fleets = NULL, years = NULL, types = NULL) {
  r <- records
  fish <- .opal_composition_is(r$distribution, "counts")
  weighted <- .opal_composition_is(r$distribution, "weighted") & r$lambda != 0
  n <- ifelse(weighted, r$n * r$lambda, r$n)
  counted <- fish & r$lambda != 0
  small <- counted & n < 1 - 1e-9
  .opal_message_small_samples(r, n, counted, small, any(counted & weighted & r$lambda != 1))
  .opal_warn_unweighted(r, FALSE, "Composition residuals are calculated")
  bins <- r$obs_end - r$obs_start + 1L
  table <- data.frame(record = rep(r$record, bins), bin = sequence(bins),
                      cell = sequence(bins, r$obs_start), fish = rep(NA_real_, sum(bins)),
                      observed = rep(NA_real_, sum(bins)), reason = rep("", sum(bins)))
  row <- rep(seq_len(nrow(r)), bins)
  table$reason[small[row]] <- "sample size below 1"
  table$reason[r$lambda[row] == 0] <- "lambda = 0"

  used <- which(!small & r$lambda != 0)
  obs <- lapply(used, function(i) {
    x <- comp_obs[r$obs_start[i]:r$obs_end[i]]
    if (fish[i]) .opal_integerize_composition(x, n[i])$counts else x
  })
  for (j in seq_along(used)) {
    k <- which(row == used[j])
    x <- obs[[j]]
    if (fish[used[j]]) table$fish[k] <- sum(x)
    table$observed[k] <- x
    # The last bin is what is left, and so is a bin after the last fish.
    table$reason[k][rev(cumsum(rev(x))) == 0] <- "exhausted counts"
    table$reason[k[length(k)]] <- "constrained final bin"
  }
  chosen <- (is.null(fleets) | r$fleet %in% fleets) & (is.null(years) | r$year %in% years) &
    (is.null(types) | r$type %in% types)
  # Bins with a residual, calculated or not: each count takes its random number (R56).
  table$drawn <- table$reason == ""
  table$reason[table$drawn & !chosen[row]] <- "not calculated"

  copy <- r[used, , drop = FALSE]
  end <- cumsum(lengths(obs))
  copy$obs_start <- as.integer(end - lengths(obs) + 1L)
  copy$obs_end <- as.integer(end)
  copy$n <- ifelse(fish[used], vapply(obs, function(x) as.numeric(sum(x)), 1), n[used])
  copy$lambda <- rep(1, nrow(copy))
  constants <- .opal_composition_constants(obs, copy$n, !fish[used])
  copy$cells <- constants$cells
  copy$log_norm <- constants$log_norm
  row.names(copy) <- NULL
  # The position of a bin in the copy's `comp_obs`.
  table$cell <- match(table$cell, unlist(Map(seq, r$obs_start[used], r$obs_end[used])))
  list(records = copy, comp_obs = as.numeric(unlist(obs)), table = table)
}

.opal_message_small_samples <- function(records, n, counted, small, weight) {
  if (!any(small)) return(invisible(NULL))
  of <- function(type) {
    k <- records$type == type
    if (any(counted & k)) {
      sprintf("%d of %d %s samples", sum(small & k), sum(counted & k), type)
    }
  }
  .opal_inform("osa_sample_below_one", sprintf(paste(
    "Samples that count as less than one fish (after n_cap%s) have no residual: %s, %s%% of the",
    "sample size. The fit still uses them."),
    if (weight) ", var_adjust and the weight" else " and var_adjust",
    paste(c(of("length"), of("weight")), collapse = " and "),
    format(signif(100 * sum(n[small]) / sum(n[counted]), 2))))
}

# The residuals of `data`, made by .opal_residual_data(): its `table` with the columns
# `residual` and `include`. A count has a range of residuals, from the probability of fewer
# fish to that of as many or fewer; the residual is a random point in it (Dunn and Smyth 1996).
#
# `p` and `theta` are given by record of `data$records`. Without `predict` they are the
# parameters, and the probabilities are exact. With random effects `predict` gives the integrals
# (.opal_predict_compositions()), and `p` and `theta` are those before each bin
# (.opal_given_before()); a bin without them is blank.
.opal_composition_residuals <- function(data, p, theta, predict = NULL) {
  table <- data$table
  r <- data$records
  j <- match(table$record, r$record)
  counts <- .opal_composition_is(r$distribution, "counts")[j] %in% TRUE
  u <- rep(0.5, nrow(table))
  draws <- table$drawn & counts
  u[draws] <- stats::runif(sum(draws))
  k <- which(table$drawn & table$reason == "")
  if (!is.null(predict)) {
    lost <- vapply(k, function(i) {
      !is.null(theta[[j[i]]]) && anyNA(.opal_bin_shapes(p, theta, j[i], table$bin[i]))
    }, logical(1))
    table$reason[k[lost]] <- .opal_reason$mode
    k <- k[!lost]
  }
  # A bin that is expected to be all but empty: the constant added to it would decide.
  empty <- vapply(k, function(i) {
    !counts[i] && r$n[j[i]] * .opal_bin_shapes(p, theta, j[i], table$bin[i])$of < 1e-4
  }, logical(1))
  table$reason[k[empty]] <- "concentration below 1e-4"
  k <- k[!empty]
  table$residual <- rep(NA_real_, nrow(table))
  if (length(k)) {
    if (is.null(predict)) {
      logs <- do.call(rbind, lapply(k, function(i) {
        s <- j[i]
        tails <- .opal_composition_likelihoods[[r$distribution[s]]]$tails
        tails(data$comp_obs[r$obs_start[s]:r$obs_end[s]], table$bin[i], p[[s]], theta[[s]],
              r$n[s])
      }))
      reason <- ""
    } else {
      logs <- predict(k)
      reason <- logs$reason
      logs <- as.matrix(logs[c("below", "at", "above")])
    }
    z <- .opal_tail_residual(logs, u[k])
    reason <- ifelse(reason == "" & !is.finite(z), .opal_reason$nonfinite, reason)
    table$reason[k] <- reason
    table$residual[k] <- ifelse(reason == "", z, NA)
  }
  table$include <- table$reason == ""
  table[setdiff(names(table), c("cell", "drawn"))]
}

# From the smaller tail: one minus a probability near 1 is lost in rounding.
.opal_tail_residual <- function(logs, u) {
  total <- function(...) {
    v <- cbind(...)
    top <- do.call(pmax, as.data.frame(v))
    top + log(rowSums(exp(v - top)))
  }
  all <- total(logs[, "below"], logs[, "at"], logs[, "above"])
  lower <- total(logs[, "below"], log1p(-u) + logs[, "at"]) - all
  upper <- total(logs[, "above"], log(u) + logs[, "at"]) - all
  as.numeric(ifelse(lower < upper, stats::qnorm(lower, log.p = TRUE),
                    -stats::qnorm(upper, log.p = TRUE)))
}

# The model with the data of .opal_residual_data() in `inputs`, whose records have their `logit`.
.opal_composition_object <- function(inputs, objective, parameters) {
  .opal_observe_logits(.opal_engine_object(inputs, objective, parameters, silent = TRUE),
                       inputs$composition_records)
}

# The composition residuals of a model at `parameters`. `objective` is a function of parameters
# and inputs, as for .opal_engine_object(), that marks `comp_obs`. The random effects in
# `parameters`, if the model has any, are only where the inner optimisations start.
.opal_engine_composition_residuals <- function(inputs, objective, parameters,
                                               fleets = NULL, years = NULL, clock = NULL,
                                               types = NULL) {
  data <- .opal_residual_data(inputs$composition_records, inputs$comp_obs, fleets, years, types)
  inputs$composition_records <- data$records
  inputs$comp_obs <- data$comp_obs
  expected <- function(parameters) {
    walk <- .opal_engine(parameters, inputs)
    list(p = lapply(.opal_composition_expected(data$records, walk, inputs), `[[`, "p"),
         theta = .opal_composition_theta(data$records, parameters))
  }
  if (!length(inputs$random) || !nrow(data$records)) {
    e <- expected(parameters)
    return(.opal_composition_residuals(data, e$p, e$theta))
  }
  .opal_with_tape_settings({
    inputs$composition_records$logit <- .opal_logits(data$records, data$comp_obs)
    object <- .opal_composition_object(inputs, objective, parameters)
    object$env$opal_clock <- clock
    e <- .opal_given_before(inputs, objective, parameters, object$env$obs$comp_obs, data,
                            expected, clock)
    .opal_composition_residuals(data, e$p, e$theta,
                                .opal_predict_compositions(object, data, e$p, e$theta))
  })
}
