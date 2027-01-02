.opal_with_seed <- function(seed, code) {
  if (!is.null(seed)) {
    had <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    old <- if (had) get(".Random.seed", .GlobalEnv) else NULL
    on.exit(if (had) assign(".Random.seed", old, .GlobalEnv) else
      if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv))
    set.seed(seed)
  }
  force(code)
}

# The sequential conditional distributions are binomial, beta, and
# beta-binomial. Their product is the corresponding composition likelihood.
.opal_composition_pit <- function(observed, predicted, family, concentration = NULL) {
  k <- length(predicted)
  out <- rep(NA_real_, k)
  if (k < 2L) return(out)
  if (family == 1L) observed <- floor(observed + 0.5)
  if (family == 2L && (any(observed <= 0) || abs(sum(observed) - 1) > 1e-6)) {
    stop("Dirichlet observations must be positive proportions summing to one.")
  }
  alpha <- predicted * concentration
  logsum <- function(z) {
    if (!length(z) || all(z == -Inf)) return(-Inf)
    m <- max(z)
    m + log(sum(exp(z - m)))
  }
  for (i in seq_len(k - 1L)) {
    rest <- seq.int(i, k)
    total <- sum(observed[rest])
    if (total <= 0) next
    if (family == 2L) {
      fraction <- observed[i] / total
      a <- alpha[i]; b <- sum(alpha[rest[-1L]])
      left <- stats::pbeta(fraction, a, b, log.p = TRUE)
      right <- stats::pbeta(fraction, a, b, lower.tail = FALSE, log.p = TRUE)
      out[i] <- if (left < log(0.5)) stats::qnorm(left, log.p = TRUE) else
        stats::qnorm(right, lower.tail = FALSE, log.p = TRUE)
    } else {
      q <- observed[i]
      if (family == 1L) {
        prob <- predicted[i] / sum(predicted[rest])
        lo <- stats::pbinom(q - 1, total, prob, log.p = TRUE)
        hi <- stats::pbinom(q, total, prob, lower.tail = FALSE, log.p = TRUE)
        mass <- stats::dbinom(q, total, prob, log = TRUE)
      } else {
        a <- alpha[i]; b <- sum(alpha[rest[-1L]])
        logmass <- function(z) lchoose(total, z) + lbeta(z + a, total - z + b) - lbeta(a, b)
        mass <- logmass(q)
        lo <- if (q == 0) -Inf else logsum(logmass(seq.int(0, q - 1)))
        hi <- if (q == total) -Inf else logsum(logmass(seq.int(q + 1, total)))
      }
      u <- stats::runif(1)
      left <- logsum(c(lo, log(u) + mass))
      right <- logsum(c(hi, log1p(-u) + mass))
      out[i] <- if (left < log(0.5)) stats::qnorm(left, log.p = TRUE) else
        stats::qnorm(right, lower.tail = FALSE, log.p = TRUE)
    }
  }
  out
}

# Full native bin edges of a composition type: the model length grid for LF,
# the native weight grid for WF. NULL when the grid size is unknown. `n`
# builds the first `n` bins from the start and width alone.
.opal_composition_native_edges <- function(data, type, n = NULL) {
  native <- if (type == "lf") "len" else "wt"
  lower <- data[[paste0(native, "_lower")]]
  upper <- data[[paste0(native, "_upper")]]
  if (is.null(n) && length(lower) && length(upper))
    return(c(lower, upper[length(upper)]))
  start <- data[[paste0(native, "_bin_start")]]
  width <- data[[paste0(native, "_bin_width")]]
  if (is.null(n)) n <- data[[paste0("n_", native)]]
  if (!length(n)) return(NULL)
  if (!length(start)) start <- 1
  if (!length(width)) width <- 1
  start + seq.int(0L, n) * width
}

.opal_composition_rows <- function(data, parameters, report, type) {
  field <- function(s) data[[paste0(type, "_", s)]]
  family <- field("switch")
  n_comp <- data[[paste0("n_", type)]]
  if (is.null(family) || family == 0L || is.null(n_comp) || n_comp == 0L) return(list())
  predictions <- report[[paste0(type, "_pred")]]
  row_predictions <- report[[paste0(type, "_pred_row")]]
  if (!length(predictions) && !length(row_predictions)) return(list())
  years <- field("year_fi")
  if (is.null(years)) years <- split(field("year"), field("fishery"))
  sizes <- field("n_fi")
  if (is.null(sizes)) sizes <- split(field("n"), field("fishery"))
  ints <- field("n_int_fi")
  observed <- field(c("obs_flat", "obs_prop", "obs_ints")[family])
  lambdas <- get_lambdas(data)
  schemes <- field("scheme")
  nbins <- field("nbins_i")
  input_rows <- field("row_fi")
  full <- .opal_composition_native_edges(data, type)
  offset <- row_id <- 0L
  out <- list()
  for (j in seq_along(years)) {
    f <- field("fishery_f")[j]
    for (i in seq_along(years[[j]])) {
      row_id <- row_id + 1L
      pooled <- FALSE
      if (length(schemes)) {
        edges <- field("scheme_edges")[[schemes[row_id]]]
        bins <- seq_len(nbins[row_id])
        # Native-grid preparations retain their historical bin indices.
        if (length(field("minbin")) && length(field("maxbin")) &&
            isTRUE(length(bins) == field("maxbin")[f] - field("minbin")[f] + 1L)) {
          native <- if (type == "lf") "len" else "wt"
          start <- data[[paste0(native, "_bin_start")]]
          width <- data[[paste0(native, "_bin_width")]]
          native_row <- field("native_i")
          legacy_native <- length(start) && length(width) &&
              isTRUE(all.equal(edges, start + (seq.int(field("minbin")[f],
                field("maxbin")[f] + 1L) - 1L) * width))
          if (if (is.null(native_row)) legacy_native else isTRUE(native_row[row_id])) {
            bins <- seq.int(field("minbin")[f], field("maxbin")[f])
            pooled <- TRUE
          }
        }
      } else {
        bins <- seq.int(field("minbin")[f], field("maxbin")[f])
        last <- bins[length(bins)]
        edges <- (if (length(full)) full else
          .opal_composition_native_edges(data, type, last))[c(bins, last + 1L)]
        pooled <- TRUE
      }
      # The middle and width of each bin before the end bins are widened.
      middle <- (head(edges, -1L) + tail(edges, -1L)) / 2
      width <- diff(edges)
      # Observed native counts below minbin and above maxbin are pooled into
      # the end bins, so those bins extend to the ends of the native grid.
      if (pooled && length(full)) {
        edges[1L] <- full[1L]
        edges[length(edges)] <- full[length(full)]
      }
      n <- sizes[[j]][i]
      n_int <- if (is.null(ints)) floor(n + 0.5) else ints[[j]][i]
      lambda_zero <- lambdas[[type]][f] == 0
      include <- !lambda_zero && data$removal_switch_f[f] == 0 &&
        if (family == 3L) n_int > 0 else n > 0
      obs <- observed[offset + seq_along(bins)]
      offset <- offset + length(bins)
      concentration <- exp(parameters[[paste0("log_", type, "_tau")]][f])
      if (family == 2L) concentration <- concentration * n
      year_index <- years[[j]][i]
      year <- if (length(data$years) >= year_index) data$years[year_index] else data$first_yr + year_index - 1L
      input_row <- if (is.null(input_rows)) row_id else input_rows[[j]][i]
      prediction <- if (length(row_predictions)) row_predictions[[row_id]] else predictions[[j]][i, ]
      out[[row_id]] <- list(type = type, family = family, row = input_row, fishery = f,
        year = year, step = as.integer(year_index), bin = bins, bin_lower = head(edges, -1L), bin_upper = tail(edges, -1L),
        observed = obs, predicted = prediction, n = if (family == 3L) n_int else n,
        bin_middle = middle, bin_width = width,
        concentration = concentration, lambda = lambdas[[type]][f], include = include,
        reason = if (lambda_zero) "lambda = 0" else
          if (include) "" else "excluded by likelihood",
        observation_index = offset - length(bins) + seq_along(bins))
    }
  }
  out[order(vapply(out, function(z) z$row, numeric(1)))]
}

.opal_sdnr <- function(z, conf) {
  z <- z[is.finite(z)]
  n <- length(z)
  s <- if (n >= 2L) stats::sd(z) else NA_real_
  interval <- if (n >= 2L) sqrt((n - 1) * s^2 /
    stats::qchisq(c((1 + conf) / 2, (1 - conf) / 2), n - 1)) else c(NA_real_, NA_real_)
  data.frame(n = n, sdnr = s, lower = interval[1], upper = interval[2],
             mean = if (n) mean(z) else NA_real_, mar = if (n) stats::median(abs(z)) else NA_real_)
}

#' Calculate one-step-ahead observation residuals
#'
#' Adds CPUE, length-composition, and weight-composition OSA diagnostics to an
#' Opal object. Use [plot_osa_sdnr()] for the dataset-level SDNR comparison.
#' @param x A fitted `opal_obj`.
#' @param seed Random seed for discrete residuals; restored on exit. `NULL`
#'   uses and advances the current random-number stream.
#' @param conf Confidence level for approximate chi-squared SDNR intervals.
#' @param name Name under `x$derived` for the diagnostics.
#' @param method Only for models with random effects set up with `engine = "event_walk"`. `"draw"`, the
#'   default, gives fast residuals at one draw of the random effects, `"one_step"` the exact
#'   one-step-ahead residuals, which can take hours or weeks. See "Fast and exact residuals". A
#'   model without random effects has exact residuals at once, whatever `method` is, and the engine of
#'   opal 0.2.0 has only these two kinds of exact ones.
#' @param types,fleets,years Only for models set up with `engine = "event_walk"`: the types of data
#'   (`"index"`, `"length"`, `"weight"`), the fleets and the years of the data whose residuals are
#'   calculated, by default all. The others stay in the table with
#'   the reason `"not calculated"`. Years between those of the data that have none are ignored, so
#'   `years = 2004:2023` also does for a survey every third year. Each residual is still given all observations before it, so a
#'   choice changes no number.
#' @param max_hours Only for `method = "one_step"` on models set up with `engine = "event_walk"`: when
#'   the calculation is expected to take longer, `opal_osa()` stops before it starts and says how
#'   long it would take. `Inf` calculates whatever it takes.
#' @param progress Whether such a calculation shows once a minute how far it is.
#' @param directory Optional folder for a calculation with `method = "one_step"` that takes long, made
#'   if it is not there. Each finished part is kept in it. After a stop, or in another session, the same
#'   call with the same fit goes on where it ended and gives the same numbers; what is lost is the part
#'   that was being calculated, as a rule a minute, and for a large model up to about an hour. The files
#'   belong to the fit and to the versions of opal's calculation, RTMB and TMB, and are not used for
#'   others; a damaged one is calculated again, with a message. Two sessions can use one folder at the same time, but
#'   give them different `types` or `years`: otherwise both do the same work.
#'   Delete the folder when you have saved the result with [opal_save()].
#' @return An updated object. [opal_derived()] returns its residual table,
#'   dataset summaries, and calculation settings. In the residual table,
#'   `include` is `TRUE` where the row (an index observation or one
#'   composition bin) has a residual, which is then finite, and `reason` is
#'   empty there; elsewhere `include` is `FALSE`, `residual` is `NA` and
#'   `reason` says why. Filter on `include` to count or plot residuals; use
#'   `reason` to tell the exclusions apart. OSA results stored before opal
#'   0.2.4 keep the old `include`, which was also `TRUE` for some rows without a
#'   residual, until `opal_osa()` is run again.
#' @details For a model built from a configuration (`opal_obj(opal_setup(cfg))`)
#'   the datasets are named by the index and the fleet labels (`CPUE llcpue`,
#'   `LF Longline 1`; an index split into catchability versions adds the
#'   version), `year` is the calendar year of the step, `season` its step of the
#'   year (`NA` for annual steps) and `time` the start of the step in decimal
#'   years. A step that crosses a year end is named by the calendar year in
#'   which it ends, so an observation from its first months has the year before
#'   in the data. `fishery` and `row` stay the engine's numbers.
#'
#'   For fixed-effect fits, CPUE uses its lognormal CDF, and composition
#'   residuals use exact sequential binomial, beta, or beta-binomial CDFs for
#'   multinomial, Dirichlet, or Dirichlet-multinomial observations. Parameters
#'   are held at their fitted values. For random-effect models, RTMB's
#'   `oneStepPredict()` integrates latent states using its Laplace-based OSA
#'   approximation. Other observation streams remain conditioned on. There is
#'   no silent substitution of conditional residuals for marginal residuals.
#'
#'   Observation order is the stored input order, then ascending composition
#'   bin. Composition tables include each observed bin's lower and upper
#'   boundaries, including row-specific schemes; end bins that pool native
#'   tails (`minbin`/`maxbin`) extend to the ends of the native grid. The
#'   final composition bin is constrained and omitted from residual
#'   calculations. Removed
#'   fisheries, zero lambdas, zero sample sizes, exhausted counts, and numerical failures
#'   remain in the table with `include = FALSE` and the `reason`: `"lambda = 0"`,
#'   `"excluded by likelihood"` (a removed fishery or a zero sample size),
#'   `"exhausted counts"` (no counts left in this and the higher bins),
#'   `"constrained final bin"`, `"extreme outlier: ..."` (the observation is
#'   further from its prediction than can be calculated),
#'   `"expected share almost zero: ..."` or `"could not be calculated: ..."` (both
#'   for the Dirichlet, see below) or `"non-finite residual"` (a numerical
#'   failure). The summary counts them all in `excluded`, and those of the last
#'   two reasons also in `failures`.
#'
#'   Multinomial counts are rounded to the nearest integer with
#'   `floor(count + 0.5)`, because the binomial distribution is one of whole
#'   numbers. A message is emitted once per call if fractional counts in an included LF or WF row are rounded.
#'   This diagnostic approximation does not change the fitted likelihood. In
#'   random-effect models the counts of the stream (LF or WF) whose residuals are
#'   computed are rounded, also where they inform the random effects; the other
#'   stream stays as it was fitted. No new pseudocounts are added.
#'
#'   For the counts (multinomial and Dirichlet-multinomial) of random-effect
#'   models, each count is compared with the whole numbers from 0 to the fish left
#'   in its sample. If the random effects had no variance, the residuals would have
#'   the same distributions as for fixed-effect fits. RTMB evaluates the model for
#'   each of these numbers, unless its probability is negligible, so the time grows
#'   with the sample sizes. A residual beyond about 36 on either side cannot be
#'   calculated and is blank, with the reason `"extreme outlier: ..."`, which names
#'   the side.
#'
#'   For the Dirichlet of random-effect models, the density of the logit of each
#'   bin's share of what is left is integrated numerically, without a shortcut.
#'   This is slow whatever the sample size, and it can fail. The residual is then
#'   blank with one of two reasons:
#'   - `"expected share almost zero: ..."`: the model expects almost nothing in the
#'     bin. This usually happens where the bin's concentration (its expected share
#'     times the sample's concentration), or that of all bins after it together,
#'     is below about 1e-4, as in length bins far from the fish. It says
#'     nothing about whether the observation is unusual.
#'   - `"could not be calculated: ..."`: either an extreme outlier (a residual
#'     beyond about 7 on either side), or a failure of the integration, which can
#'     leave an ordinary residual blank too. In tests this happened from a
#'     concentration of about 1000 on, with strong random effects from a few hundred
#'     on, and at 100,000 to about one residual in five. RTMB does not tell which of
#'     the two it is. Compare the observed with the predicted share.
#'
#'   Index residuals of random-effect models are blank, as extreme outliers, beyond
#'   about 31 on either side. One above 2 takes several times as long as the others,
#'   and one above 10 up to a minute in a small model and possibly hours in a
#'   large one.
#'
#'   A count or index residual blank as an extreme outlier is not a missing
#'   result: the observation lies so far from its prediction that the value cannot
#'   be calculated. It is the strongest kind of misfit, and is not in the SDNR.
#'
#'   RTMB integrates the random effects with the Laplace approximation, as the
#'   likelihood of the fit does. The residuals have the error of this
#'   approximation, in this and in earlier versions of opal. In small test models
#'   with random recruitment and data without outliers, index residuals were off by
#'   up to about 0.02 with a `sigma_R` of 0.4, 0.1 with 0.6, and 1 with 1. After an
#'   outlier they can be off by more: 0.4 in one model with a `sigma_R` of 0.6.
#'   With a `sigma_R` near 1, or after an outlier, do not read a large index
#'   residual as misfit without another check. Composition
#'   residuals were off by up to 0.02 where the random effects moved the logits of
#'   neighbouring bins by a standard deviation of 1, and 0.04 with 2.
#'
#'   The time grows with the number of residuals and random effects. On one
#'   computer, the 96 composition residuals of a model with 12 random deviations
#'   and 120 fish in each sample took 16 seconds for the multinomial (15 before
#'   opal 0.2.4), 25 for the Dirichlet-multinomial (12) and 122 for the Dirichlet
#'   (20). A model with 43 random deviations, 1197 composition residuals and
#'   samples of up to 755 fish needs hours.
#'
#'   Before opal 0.2.4 the composition residuals of random-effect models were
#'   wrong, and index residuals beyond about 3.5 on either side came out near 3 to
#'   4 (#393); run `opal_osa()` again for results stored before.
#'
#'   Rows assigned a zero likelihood lambda are excluded with reason
#'   `"lambda = 0"`. For fixed-effect fits, fractional CPUE, LF, or WF lambdas
#'   temper the fitted estimates, but the residuals use the untempered
#'   observation model at those estimates; prior, recruitment, and penalty
#'   lambdas only affect the estimates. For random-effect models,
#'   `oneStepPredict()` integrates the tape, which already includes every
#'   lambda, so any non-unit lambda (other than a zero observation lambda,
#'   whose rows are excluded) makes the residuals come from a tempered joint
#'   density that is not a proper predictive distribution. A warning is given
#'   in both cases.
#'   The SDNR leaves out blank residuals, whatever their reason, so also extreme
#'   outliers: look at `excluded` and `reason` with it. It should be near one, but
#'   its interval is approximate because fitted parameters and finite samples
#'   affect calibration. Catch is conditioned on and has no observation likelihood; process priors are not observations.
#' @section Models set up with engine = "event_walk":
#' What is said above on conditioning, the order of the bins and the SDNR holds here too. What differs:
#'
#' * **The table** has a row for every index value and every composition bin of the data, also those
#'   that the fit does not use. `dataset`, `type` (`"index"`, `"length"` or `"weight"`),
#'   `distribution`, `index`, `fleet` and `sex` say what it is; `row` is the row of
#'   `x$config$data$indices` and `sample` the number of the composition sample; `year` is the year of
#'   the data, `step` the model's time step and `t` the time in years. `observed` and `predicted`
#'   are index values, or proportions as the likelihood has them; `n` is the sample size in the
#'   likelihood and `fish` the whole fish in the bin that the residual is calculated with. In a model
#'   with random effects `predicted` depends on the kind of residual. For the fast ones it is the value
#'   at the draw, with which they compare `observed`; it is another for each `seed`. For the exact ones
#'   it is the value at the fit, with the random effects that all data together make most likely. An
#'   exact residual compares `observed` with yet another value, the prediction from the observations
#'   before it, so it cannot be worked out from these columns. `bin_lower` and `bin_upper` are the edges
#'   of the bins that the fit has: where `min_size` and `max_size` leave bins out and add their fish to the
#'   ends, the edges of the end bins are not moved outwards.
#' * **Order.** Observations are in order of time, the values of all indices together. With random
#'   effects and several indices the residuals of an index therefore differ from those of the engine of
#'   opal 0.2.0, which takes the rows as they stand in the data: each is given other values before it.
#' * **The summary** also has the `mean` of the residuals with its `mean_limit`: if the model is true the
#'   mean is between minus and plus this with the probability `conf`. For an index `mean_late` and
#'   `mean_late_limit` are the same for the last 20 years that it has in the fit, as far as they
#'   were calculated. Blank residuals, so also
#'   extreme outliers, are in neither mean: look at `excluded` too. A mean beyond its limit says that the model
#'   is off in one direction, as with a slow drift in catchability, which the SDNR hardly shows.
#' * **Whole fish.** A multinomial or Dirichlet-multinomial sample is rounded to the nearest whole
#'   number of fish, which are divided over the bins so that they keep this total. A sample that
#'   counts as less than one fish (after `n_cap`, `var_adjust` and the weight) has no residual: such
#'   a size is a weight and not a number of fish. Residuals of samples of a few fish are coarse.
#' * **Weights.** Residuals follow the weight (lambda) of an index and of multinomial samples, as the
#'   variance that it implies. Those of the two Dirichlet distributions do not, with a warning. With
#'   random effects such a weight still counts in what the data say about these, so a weight other
#'   than 1 makes these residuals as a whole too large or too small.
#' * **Time.** Without random effects the residuals are exact and take seconds. With them each exact one
#'   takes several evaluations of the model, every one with an optimisation of the random effects.
#'   `opal_osa()` says how long it expects to take before it starts: about an hour and a half for a model
#'   of 75 years with 1,300 residuals, but weeks for quarterly models with tens of thousands. It
#'   stops above `max_hours`; choose `types`, `fleets` or `years` then. Chosen parts can be calculated in
#'   several R sessions at the same time, with the same numbers.
#' * **Parts calculated apart** are results of their own, under the `name` that you give each. The rows
#'   that a part has are those whose `reason` is not `"not calculated"`; put together from several parts
#'   they are the table of one calculation. Sessions that share a `directory` do not use each other's
#'   files for different parts: where one call of RTMB ends and the next begins depends on what is
#'   asked for.
#' * **Averaged catchability.** With `method = "one_step"`, where catchability is a random effect without a prior, or with the wide
#'   one that opal gives by default, the first value of each catchability has no residual, with the
#'   reason `"informs catchability: ..."`: the model does not say where to expect it. All other values
#'   are compared with their prediction given this one. So an outlier in the first value shows in the
#'   next ones: when these are all far off on one side, look at the first value, not at them. Fast
#'   residuals have one for the first value too, but not for a value that is the only one of its
#'   catchability: that follows it, whatever the value is.
#' * **Other reasons** for a missing residual: `"not used in the fit (use = FALSE)"`, `"outside the
#'   model years"`, `"no fish in the size range, or a sample size of 0"`, `"sample size below 1"`,
#'   `"concentration below 1e-4"` (a Dirichlet bin that is expected to be empty) and
#'   `"could not be calculated: ..."`, which says what failed. A residual that may be wrong because a
#'   step of the calculation failed is left out and not shown.
#' * **What cannot be seen.** With random effects an exact residual can be wrong if quite different values of
#'   them explain the data before it about equally well. In tests against exact integration, with two
#'   or three recruitment deviations, samples of 30 to 100 fish, strong outliers and a `sigma_R` of 0.6
#'   to 1.5, none of about 5,800 composition residuals was off by more than 0.14. In artificial models
#'   whose bins do not follow cohorts, 1 to 3 in 100 were. Starting the calculation from other values does not
#'   show which.
#' @section Fast and exact residuals:
#' A model with random effects, such as recruitment deviations, has two kinds of residuals on the new
#' engine.
#'
#' * **Fast** (`method = "draw"`, the default). opal draws the random effects once from what all data
#'   together say about them, by a short MCMC with the fixed effects held at the fit, and takes the
#'   residuals of the model at this draw. If the model is true they are independent and standard
#'   normal. The random effects at their most likely values would not do: they lie too close to the
#'   data, and the residuals would be too small. This takes seconds
#'   for an annual model and up to half an hour for a quarterly one with hundreds of deviations. If
#'   the chains do not settle there is an error and no residual. Another `seed` gives another draw and other residuals: look at two or three before you
#'   trust a detail.
#' * **Exact** (`method = "one_step"`). Each observation is compared with its prediction from the ones
#'   before it. This takes many optimisations of the random effects for each residual.
#'
#' **What the fast ones can hide.** The draw has seen all data, so a slow change that the random effects
#' can take up does not show as it should, above all in an index. In simulations of a small model with
#' random recruitment an index error twice as large as assumed was found in 83% of the data sets
#' (exact: 91%) and compositions that vary more than assumed in 82% (84%), but catchability that grows
#' by 6% a year in only 14% (65%).
#'
#' **Advice.** Use the fast residuals while you build the model. Before an assessment is final,
#' calculate the exact ones, at least of the indices in the last 20 years:
#' `opal_osa(x, name = "osa_exact", method = "one_step", types = "index", years = 2005:2024)`. Then
#' look at their mean in the summary, not only at the SDNR. In simulations with catchability that grows by 2% a
#' year for 40 years, the mean of the exact residuals of the last 20 years showed it in every data set
#' and the SDNR in about half of them; the mean of the fast ones in about a quarter.
#'
#' `opal_derived(x, "osa")$random_effects` has the draw: `value`, and for deviations `standard`, the
#' value over its SD, which should look like a draw from a standard normal distribution too. A value that
#' several steps or ages share has one row, with the first `element` that has it.
#' @references Thygesen, U.H., Albertsen, C.M., Berg, C.W., Kristensen, K. and
#'   Nielsen, A. 2017. Validation of ecological state space models using the
#'   Laplace approximation. Environ. Ecol. Stat. 24: 317-339.
#'   \doi{10.1007/s10651-017-0372-4}
#'
#'   Trijoulet, V., Albertsen, C.M., Kristensen, K., Legault, C.M., Miller, T.J.
#'   and Nielsen, A. 2023. Model validation for compositional data in stock
#'   assessment models: Calculating residuals with correct properties. Fish.
#'   Res. 257: 106487. \doi{10.1016/j.fishres.2022.106487}
#'
#'   Waagepetersen, R. 2006. A simulation-based goodness-of-fit test for random effects in
#'   generalized linear mixed models. Scand. J. Stat. 33: 721-731.
#'   \doi{10.1111/j.1467-9469.2006.00504.x}
#' @family assessment diagnostics
#' @examples
#' \donttest{
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1), inputs$parameters,
#'                         inputs$map)
#' x <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")))
#' x <- opal_osa(x)
#' opal_derived(x, "osa")$summary
#' plot_osa_residuals(x)
#' plot_osa_sdnr(x)
#' # Which residuals are missing, and why.
#' table(opal_derived(x, "osa")$residuals$reason)
#' }
#' @export
opal_osa <- function(x, seed = 123L, conf = 0.95, name = "osa", method = c("draw", "one_step"),
                     types = NULL, fleets = NULL, years = NULL, max_hours = 24, progress = TRUE,
                     directory = NULL) {
  given <- !missing(method)
  if (identical(method, "exact")) {
    .opal_abort("osa_argument", "opal_osa(): the exact residuals are method = \"one_step\".")
  }
  method <- match.arg(method)
  validate_opal_obj(x)
  if (length(conf) != 1 || !is.finite(conf) || conf <= 0 || conf >= 1) stop("`conf` must be between zero and one.")
  if (!is.numeric(max_hours) || length(max_hours) != 1L || is.na(max_hours) || max_hours <= 0) {
    .opal_abort("osa_argument", "opal_osa(): `max_hours` must be one number above 0, or Inf.")
  }
  if (.opal_is_v7(x)) {
    .opal_refuse_point(x)
    return(.opal_osa_v7(x, seed, conf, name, method, types, fleets, years, max_hours, progress,
                        directory))
  }
  if (!is.null(types) || !is.null(fleets) || !is.null(years) || !is.null(directory) ||
      (given && method == "draw")) {
    .opal_abort("osa_argument", paste(
      "opal_osa(): `types`, `fleets`, `years`, `directory` and method = \"draw\" are only for models set up with",
      "engine = \"event_walk\"."))
  }
  if (is.null(x$fit$opt)) stop("OSA diagnostics require a fitted model.", call. = FALSE)
  .opal_osa_warn_lambdas(x)
  result <- .opal_with_seed(seed, .opal_residual_result(x, conf))
  .opal_store_derived(x, name, result, "fit", list(seed = seed, conf = conf))
}

.opal_osa_warn_lambdas <- function(x) {
  lambdas <- get_lambdas(.opal_data_of(x))
  # Zero observation lambdas exclude their rows, so only fractions matter.
  fractional <- any(vapply(lambdas[c("cpue", "lf", "wf")],
    function(z) any(z != 0 & z != 1), logical(1)))
  if (!length(x$random)) {
    if (fractional) {
      warning("Fractional observation lambdas tempered the fitted estimates; ",
              "OSA residuals use the untempered observation model at those estimates.",
              call. = FALSE)
    }
    return(invisible(NULL))
  }
  scalars <- unlist(lambdas[c("rec", "init_rec", "prior", "penalty")])
  priors <- any(vapply(.opal_data_of(x)$priors %||% list(), function(p) {
    !is.null(p$lambda) && any(p$lambda != 1)
  }, logical(1)))
  if (fractional || any(scalars != 1) || priors) {
    warning("Non-unit lambdas temper the joint density that oneStepPredict() ",
            "integrates, so these OSA residuals are not from a proper predictive ",
            "distribution.", call. = FALSE)
  }
  invisible(NULL)
}

# RTMB::oneStepPredict() for `subset`, one row per observation; NaN where the
# calculation failed. RTMB prints the errors of single observations and goes on,
# but stops when all of them failed, because its table then has no columns. That
# error, recognised by its call, means NaN for all; any other error is passed on.
.opal_osa_predict <- function(obj, subset, ...) {
  old <- options(show.error.messages = FALSE)
  on.exit(options(old))
  result <- tryCatch(RTMB::oneStepPredict(obj, subset = subset, trace = FALSE, ...),
                     error = identity)
  options(old)
  if (!inherits(result, "error")) return(result)
  if (!identical(conditionCall(result), quote(pred$nlcdf.lower))) stop(result)
  nan <- rep(NaN, length(subset))
  data.frame(nll = nan, nlcdf.lower = nan, nlcdf.upper = nan, residual = nan)
}

# One-step-ahead residuals of the index observations `subset`. RTMB evaluates the
# objective at points up and down from the observation until it has changed by
# `ytol`, 10 by default, and integrates a spline through them. An outlier's walk
# then ends before the bulk of the distribution, and its residual came out near 3
# to 4 whatever its size. A residual above 2 is therefore computed again with
# longer and longer walks until two of them agree: a walk that ends too early
# gives another value than the next. The log indices are moved away from 0 for
# this, because RTMB also integrates their mean, which fails when it is near 0.
#
# The points must stay close (`ystep`, the largest change between two of them) in
# the longer walks too. Where the mean is curved in the random effects, the
# density bends sharply within a few index errors, and a spline through points
# further apart misses that: with ytol / 300, right residuals of 18 and 22 became
# blank. A smaller step is not better either: with a sigma_R of 0.6 or more the
# Laplace density itself can jump, and in the opal models checked against exact
# values, 0.3 was closer than 0.06 (-13.38 and -7.83 where -12.96 is exact, with
# a sigma_R of 1).
# `maxit` is never reached: a walk goes up and down over at most 3 * ytol,
# by at least ystep / 8 at a time. The walks get longer in small steps, because
# integrate() can miss the part near the observation in a walk that is much
# longer than needed.
#
# method = "cdf" would be much faster, but its Laplace approximation is of a
# normal distribution function, which is a step where the index error is small
# next to the random effects. With an error of 0.2 times their effect on the
# index, an exact residual of 0.5 comes out as 0.7.
.opal_osa_index <- function(obj, subset) {
  predict <- function(...) {
    .opal_osa_predict(obj, observation.name = "cpue_log_obs", method = "oneStepGeneric",
      discrete = FALSE, seed = NULL, ...)
  }
  first <- predict(subset = subset)$residual
  if (length(first) > length(subset)) first <- first[subset]
  out <- data.frame(residual = first, reason = rep("", length(first)))
  again <- which(!is.finite(first) | abs(first) > 2)
  if (length(again)) {
    .opal_osa_scale$index_shift <- 100
    on.exit(.opal_osa_scale$index_shift <- 0)
    obj$env$obs$cpue_log_obs <- obj$env$obs$cpue_log_obs + .opal_osa_scale$index_shift
  }
  for (k in again) {
    last <- out$residual[k]
    for (ytol in c(30, 45, 70, 100, 150, 225, 340, 500, .opal_osa_reach)) {
      z <- .opal_osa_residual(predict(subset = subset[k],
        conditional = subset[seq_len(k - 1L)], ytol = ytol, ystep = 0.3,
        maxit = 80 * ytol))$residual
      agree <- isTRUE(abs(z - last) < 1e-3)
      last <- z
      if (agree) break
    }
    if (agree) {
      out$residual[k] <- z
    } else {
      # The walk of 500 ends too early beyond about 31, and the longest, beyond
      # about 35, still gives more than 30. Anything else is a failure of the
      # calculation.
      out$residual[k] <- NA_real_
      far <- is.finite(z) && abs(z) > 30
      out$reason[k] <- if (far) .opal_osa_extreme(z > 0) else "non-finite residual"
    }
  }
  out
}

# One-step-ahead residuals of the composition observations `subset` of a model
# with random effects, on a runtime `obj` of its own.
#
# Counts: RTMB sums the probabilities of whole numbers up and down from the
# observed count. With adaptive = FALSE it evaluates each of them, so nothing is
# interpolated, and it stops at 0, at the first count above the fish left (see
# .opal_dcounts_osa()), or where the probability has changed by a factor of
# exp(ytol). What lies below exp(-25) of the observed count's probability does
# not matter. If another count is more than exp(25) times as probable, the
# observation is an outlier, and the walk may have stopped before it reached the
# bulk of the distribution: that residual is computed again with a longer walk.
#
# The beta-binomial (Dirichlet-multinomial) needs more. With shapes a and b far
# below 1, for the bin and for those after it, nearly all probability is on 0 and
# on all n fish left. From count 0, the probabilities between fall to about
# 4a / n of that of 0, from n to 4b / n, before the other end follows, whose
# probability is a / b (or b / a) as large. If the walk is longer than
# 25 + log(n / (4 max(a, b))) and still stops between the ends, then the end
# missed is less than exp(-25) of the observed one. A lambda multiplies all logs.
# The shapes are those at the fitted random effects. If the prediction from the
# data before it has shapes d times as small, 25 becomes 25 - log(d), which is
# still ample.
# The binomial (multinomial) has one peak, and so no such gap.
# RTMB's `discreteSupport` would give the same, but is one range for all
# samples: every bin would then cost as much as one of the largest sample.
#
# Proportions: RTMB integrates the density of the logit shares numerically
# (splineApprox = FALSE). Its spline misses the sharp bend that the density has
# when a bin's concentration is far below 1.
.opal_osa_composition <- function(obj, observation, rows, subset) {
  family <- rows[[1L]]$family
  predict <- function(...) {
    # RTMB's own randomisation (`seed`) is not used; the caller's state is kept.
    .opal_osa_predict(obj, observation.name = observation, method = "oneStepGeneric",
      discrete = family != 2L, seed = 1L, ...)
  }
  if (family == 2L) {
    for (row in rows) if (row$include) {
      obj$env$obs[[observation]][row$observation_index] <- .opal_logit_shares(row$observed)
    }
    .opal_osa_scale$logit <- TRUE
    on.exit(.opal_osa_scale$logit <- FALSE)
    out <- .opal_osa_residual(predict(subset = subset, range = c(-Inf, Inf),
                                      splineApprox = FALSE))
    # Why the integration failed. With almost no concentration the density of the
    # logit is too wide and flat, which says nothing about the observation. It can
    # also fail for an observation far in the tail (from about 7 on), and at a high
    # concentration for an ordinary one. RTMB does not tell these two apart.
    smallest <- numeric(length(obj$env$obs[[observation]]))
    for (row in rows) if (row$include) {
      k <- length(row$predicted)
      alpha <- row$concentration * row$predicted / sum(row$predicted)
      smallest[row$observation_index[-k]] <- pmin(alpha[-k], rev(cumsum(rev(alpha)))[-1L])
    }
    failed <- out$reason == "non-finite residual"
    out$reason[failed] <- ifelse(smallest[subset][failed] < 1e-3, .opal_osa_empty,
                                 .opal_osa_unknown)
    return(out)
  }
  counts <- obj$env$obs[[observation]]
  if (family == 1L) counts <- floor(counts + 0.5)
  obj$env$obs[[observation]] <- counts
  largest <- max(vapply(rows, function(row) {
    if (row$include) sum(counts[row$observation_index]) else 0
  }, numeric(1)))
  u <- stats::runif(length(subset))
  walk <- function(ytol, ...) {
    # One count more than the largest sample: the walk must meet an impossible
    # count, or RTMB takes the observed one for a part of the upper tail.
    predict(range = c(0, largest + 1), adaptive = FALSE, ytol = ytol, maxit = largest + 1, ...)
  }
  ytol <- 25
  if (family == 3L) for (row in rows) if (row$include) {
    after <- function(v) rev(cumsum(rev(v)))[-1L]
    alpha <- row$concentration * row$predicted / sum(row$predicted)
    left <- rev(cumsum(rev(row$observed)))
    gap <- log(left[-length(left)] / (4 * pmax(alpha[-length(alpha)], after(alpha))))
    gap <- gap[row$observation_index[-length(left)] %in% subset]
    ytol <- max(ytol, 25 + row$lambda * gap, na.rm = TRUE)
  }
  ytol <- min(ytol, .opal_osa_reach)
  pred <- walk(ytol, subset = subset)
  for (k in .opal_osa_beyond(pred, ytol)) {
    longer <- walk(.opal_osa_reach, subset = subset[k], conditional = subset[seq_len(k - 1L)])
    pred[k, names(longer)] <- longer
  }
  .opal_osa_residual(pred, u, .opal_osa_reach)
}

# RTMB gives -log of the density at the observation (nll) and of its integral up
# to it and above it (nlcdf), up to one constant. The largest log ratio of the
# integrals to the density: exp(709) is the largest number R can hold.
.opal_osa_reach <- 650

.opal_osa_empty <- "expected share almost zero: residual cannot be calculated"
.opal_osa_unknown <-
  "could not be calculated: an extreme outlier, or a failure of the integration"

.opal_osa_extreme <- function(above) {
  paste0("extreme outlier: beyond the range of the calculation (far ",
         ifelse(above, "above", "below"), " its prediction)")
}

# Observations for which RTMB may have stopped before the bulk of the
# distribution: an integral of more than exp(ytol) times the density.
.opal_osa_beyond <- function(pred, ytol) {
  which(pred$nll - pmin(pred$nlcdf.lower, pred$nlcdf.upper) > ytol)
}

# Residuals from RTMB's integrals. RTMB's own are Inf above about 8, where one
# minus the probability is lost in rounding; here each is computed from the
# smaller tail. `u` randomises counts within the probability of the observed one.
# A residual out of `reach` is NA, with the reason and the side.
.opal_osa_residual <- function(pred, u = 0, reach = Inf) {
  z <- pred$residual
  reason <- rep("", length(z))
  if (!is.null(pred$nll)) {
    below <- exp(pred$nll - pred$nlcdf.lower)
    above <- exp(pred$nll - pred$nlcdf.upper)
    lower <- log(below - u) - log(below + above)
    upper <- log(above + u) - log(below + above)
    z <- ifelse(lower < upper, stats::qnorm(lower, log.p = TRUE),
                -stats::qnorm(upper, log.p = TRUE))
    beyond <- .opal_osa_beyond(pred, reach)
    z[beyond] <- NA_real_
    reason[beyond] <- .opal_osa_extreme(below > above)[beyond]
  }
  reason[reason == "" & !is.finite(z)] <- "non-finite residual"
  data.frame(residual = z, reason = reason)
}

.opal_residual_result <- function(x, conf) {
  obj <- opal_rtmb(x, fresh = TRUE)
  r <- obj$report(obj$env$last.par.best)
  p <- obj$env$parList(par = obj$env$last.par.best)
  d <- .opal_data_of(x)
  latent <- length(x$random) > 0L
  source <- if (latent) "RTMB marginal OSA" else "exact conditional CDF"
  pieces <- list()
  rounding_noticed <- FALSE
  # Fleet, index and calendar names of a configured model (NULL: engine numbers).
  named <- .opal_diagnostic_names(x)
  if (isTRUE(d$cpue_switch > 0L) && nrow(d$cpue_data)) {
    cpue <- d$cpue_data
    idx <- if (is.null(cpue$index)) rep(1L, nrow(cpue)) else cpue$index
    include <- get_lambdas(d)$cpue[idx] != 0
    residual <- (log(cpue$value) - log(r$cpue_pred)) / r$cpue_sigma
    reason <- ifelse(include, "", "lambda = 0")
    if (latent && any(include)) {
      conditional <- .opal_osa_index(obj, which(include))
      residual <- rep(NA_real_, nrow(cpue))
      residual[include] <- conditional$residual
      reason[include] <- conditional$reason
    } else {
      reason[include & !is.finite(residual)] <- "non-finite residual"
    }
    residual[reason != ""] <- NA_real_
    pieces[[1L]] <- data.frame(dataset = paste("CPUE", if (is.null(named)) idx else
        named$index[idx]), type = "cpue", family = "lognormal",
      fishery = cpue$fishery, row = seq_len(nrow(cpue)), bin = NA_integer_,
      bin_lower = NA_real_, bin_upper = NA_real_,
      year = if (is.null(named)) d$first_yr + (cpue$ts - 1L) %/% d$n_season else
        .opal_step_time(named, (cpue$ts - 1L) %/% d$n_season + 1L)$year,
      observation_index = seq_len(nrow(cpue)), observed = cpue$value, predicted = r$cpue_pred,
      residual = residual, include = reason == "", reason = reason, source = source)
    if (!is.null(named)) {
      when <- .opal_step_time(named, (cpue$ts - 1L) %/% d$n_season + 1L)
      pieces[[1L]]$season <- when$season
      pieces[[1L]]$time <- when$time
    }
  }
  for (type in c("lf", "wf")) {
    rows <- .opal_composition_rows(d, p, r, type)
    if (!length(rows)) next
    if (!rounding_noticed && any(vapply(rows, function(row) {
      row$include && row$family == 1L && length(row$predicted) > 1L &&
        any(row$observed != floor(row$observed + 0.5))
    }, logical(1)))) {
      message("Fractional multinomial counts are rounded to the nearest integer ",
              if (latent) "for one-step-ahead composition residuals." else
                "for fixed-effect composition PIT residuals.")
      rounding_noticed <- TRUE
    }
    flat <- lapply(rows, function(row) {
      k <- length(row$bin)
      z <- rep(NA_real_, k)
      reason <- rep(row$reason, k)
      if (row$include) {
        reason[k] <- "constrained final bin"
        if (!latent) z <- .opal_composition_pit(row$observed, row$predicted, row$family, row$concentration)
        if (row$family != 2L && k > 1L) {
          counts <- if (row$family == 1L) floor(row$observed + 0.5) else row$observed
          exhausted <- rev(cumsum(rev(counts))) == 0
          reason[exhausted & seq_len(k) < k] <- "exhausted counts"
        }
      }
      out <- data.frame(dataset = paste(toupper(type), if (is.null(named)) row$fishery else
          named$fleet_labels[row$fishery]), type = type,
        family = c("multinomial", "Dirichlet", "Dirichlet-multinomial")[row$family],
        fishery = row$fishery, row = row$row, bin = row$bin,
        bin_lower = row$bin_lower, bin_upper = row$bin_upper, year = row$year,
        observation_index = row$observation_index, observed = row$observed,
        predicted = row$predicted, residual = z, include = row$include,
        reason = reason, source = source)
      if (!is.null(named)) {
        when <- .opal_step_time(named, row$step)
        out$year <- when$year
        out$season <- when$season
        out$time <- when$time
      }
      out
    })
    df <- do.call(rbind, flat)
    if (latent && any(df$reason == "")) {
      family <- rows[[1L]]$family
      observation <- paste0(type, "_", c("obs_flat", "obs_prop", "obs_ints")[family])
      select <- which(df$reason == "")
      result <- .opal_osa_composition(opal_rtmb(x, fresh = TRUE), observation,
        rows, df$observation_index[select])
      if (nrow(result) == nrow(df)) result <- result[select, ]
      if (nrow(result) != length(select)) stop("RTMB returned an incompatible OSA layout.")
      df$residual[select] <- result$residual
      df$reason[select] <- result$reason
    }
    df$reason[df$reason == "" & !is.finite(df$residual)] <- "non-finite residual"
    df$residual[df$reason != ""] <- NA_real_
    # Per bin: a fitted row's final or exhausted bins have no residual (#349).
    df$include <- df$reason == ""
    pieces[[length(pieces) + 1L]] <- df
  }
  if (!length(pieces)) stop("No active observation likelihoods were found.", call. = FALSE)
  residuals <- do.call(rbind, pieces)
  groups <- split(residuals, factor(residuals$dataset, levels = unique(residuals$dataset)))
  summary <- do.call(rbind, lapply(groups, function(z) cbind(
    data.frame(dataset = z$dataset[1], family = z$family[1], source = z$source[1],
      excluded = sum(z$reason != ""), failures = sum(z$reason %in% c("non-finite residual", .opal_osa_unknown))),
    .opal_sdnr(z$residual, conf))))
  rownames(summary) <- NULL
  extreme <- sum(startsWith(residuals$reason, "extreme outlier"))
  if (extreme > 0) {
    warning(extreme, " OSA residual", if (extreme > 1) "s are" else " is",
            " blank because the observation is an extreme outlier, beyond the range of ",
            "the calculation; see `reason`.", call. = FALSE)
  }
  empty <- sum(residuals$reason == .opal_osa_empty)
  if (empty > 0) {
    warning(empty, " OSA residual", if (empty > 1) "s are" else " is",
            " blank because the model expects almost nothing in the bin, or in all ",
            "bins after it; see `reason`.", call. = FALSE)
  }
  unknown <- sum(residuals$reason == .opal_osa_unknown)
  if (unknown > 0) {
    warning(unknown, " Dirichlet OSA residual", if (unknown > 1) "s" else "",
            " could not be calculated: an extreme outlier, or a failure of the ",
            "integration; see `reason`.", call. = FALSE)
  }
  if (any(residuals$reason == "non-finite residual")) warning("Some OSA residuals are non-finite; inspect the exclusion reasons.", call. = FALSE)
  list(residuals = residuals, summary = summary, conf = conf,
       conditioning = "Fitted parameters; other observation streams held observed")
}

# What the plots call the residuals: those at a draw are not one-step-ahead.
.opal_osa_label <- function(source) {
  if (any(source %in% "one draw of the random effects")) {
    "Residual at one draw of the random effects"
  } else "OSA residual"
}

.opal_osa_sdnr_label <- function(label) {
  if (label == "OSA residual") "SDNR of OSA residuals" else
    "SDNR of residuals at one draw of the random effects"
}

#' Compare OSA residual dispersion across datasets
#' @param x An Opal object containing stored OSA diagnostics.
#' @param name Name of the stored diagnostic result.
#' @return A ggplot with one dataset per row, SDNR on the horizontal axis,
#'   approximate intervals, and a reference line at one. Plot data contain all
#'   dataset summaries, including counts of excluded and failed residuals.
#' @family assessment diagnostics
#' @export
plot_osa_sdnr <- function(x, name = "osa") {
  result <- opal_derived(x, name)
  df <- result$summary
  df$dataset <- factor(df$dataset, levels = rev(unique(df$dataset)))
  label <- .opal_osa_label(df$source)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$sdnr, y = .data$dataset)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$dataset),
                          na.rm = TRUE) +
    ggplot2::geom_point(size = 2.5, na.rm = TRUE) +
    ggplot2::labs(x = .opal_osa_sdnr_label(label),
                  y = "Dataset",
      caption = paste0(round(100 * result$conf), "% approximate intervals; reference SDNR = 1")) +
    .opal_theme()
}

#' Plot stored OSA residuals
#' @param x An Opal object containing stored OSA diagnostics.
#' @param name Name of the stored diagnostic result.
#' @param type Plot residuals against time (calendar years for a model built from
#'   a configuration, else the model year) or as normal quantiles.
#' @return A ggplot, faceted by dataset.
#' @family assessment diagnostics
#' @export
plot_osa_residuals <- function(x, name = "osa", type = c("time", "qq")) {
  type <- match.arg(type)
  df <- opal_derived(x, name)$residuals
  label <- .opal_osa_label(df$source)
  if (!any(is.finite(df$residual))) {
    why <- sort(table(sub(":.*", "", df$reason)), decreasing = TRUE)
    .opal_abort("osa_nothing_to_plot", sprintf(paste(
      "plot_osa_residuals(): none of the %d observations has a residual (%s). See the column `reason` of",
      "opal_derived(x, \"%s\")$residuals."), nrow(df),
      paste(sprintf("%d: %s", why, names(why)), collapse = "; "), name))
  }
  df <- df[is.finite(df$residual), ]
  if (type == "qq") {
    p <- ggplot2::ggplot(df, ggplot2::aes(sample = .data$residual)) +
      ggplot2::stat_qq() + ggplot2::stat_qq_line() +
      ggplot2::labs(x = "Standard normal quantile", y = label)
  } else {
    # A configured model's residuals carry calendar time (`t` on the new engine); others the
    # model year.
    time <- intersect(c("t", "time"), names(df))
    calendar <- length(time) > 0L
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[if (calendar) time[1L] else "year"]],
                                          y = .data$residual)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
      # Thousands of composition bins would be one black band.
      (if (nrow(df) > 2000L) ggplot2::geom_point(size = 0.5, alpha = 0.3) else
        ggplot2::geom_point()) +
      ggplot2::labs(x = if (calendar) "Year" else "Model year", y = label)
  }
  # Panels in index, then fleet order rather than alphabetical.
  named <- .opal_diagnostic_names(x)
  if (.opal_is_v7(x)) {
    p$data$dataset <- factor(df$dataset, levels = unique(df$dataset))
  } else if (!is.null(named)) {
    order <- c(paste("CPUE", unique(named$index)), paste("LF", named$fleet_labels),
               paste("WF", named$fleet_labels))
    if (all(df$dataset %in% order)) p$data$dataset <- factor(df$dataset, levels = order)
  }
  p + ggplot2::facet_wrap(~dataset) + .opal_theme()
}
