# The mean size of each composition sample, observed and expected (#311) ------------------
#
# dev/ENGINE-SPEC.md R63. One row per sample from the rows per bin that both engines give
# (.opal_plot_samples_of()). The comparison of observed with expected means, with the variance
# of the expected composition over the sample size, is that of Francis (2011, method TA1.8).

#' Mean size of the composition samples over time, observed and expected
#'
#' The mean length or weight of each composition sample beside what the model expects. A sum
#' of the samples ([plot_composition()]) can hide a misfit that changes over time; here it shows.
#'
#' The size of a fish is the middle of its bin. Fish that the likelihood counts into an end bin
#' have the size of that bin, in the observed and in the expected composition alike. So both
#' means are of what the likelihood compares, and are not those of all fish of the sample when
#' tails are pooled or left out.
#'
#' `sd` is the standard deviation of an observed mean around the expected one by the likelihood of the
#' sample. With v the variance of size within the expected composition it is the root of
#' `v / (n * lambda)` for the multinomial, `v / n * (n + theta) / (1 + theta)` for the
#' Dirichlet-multinomial and `v / (n * theta + 1)` for the Dirichlet. `n` is the sample size in the
#' likelihood, after `n_cap` and `var_adjust`, and `lambda` its weight, 1 for data of weight 0.
#' The two Dirichlet likelihoods have no distribution with another weight, and then no bar.
#'
#' If the sample sizes are right, about 95% of the points have an expected value inside their bar;
#' far fewer say that the samples have too much weight (Francis 2011). The reverse is not so for an
#' estimated `theta`: the bars become wider with the misfit, so that many points inside are no
#' evidence of a good fit. With a `theta` below about 1 the interval is far from normal and holds more
#' than 95%. The uncertainty of the estimates is not in the bar.
#'
#' In a model imported from opal 0.2.0 (the legacy preset) a sample in a step without catch of its
#' fleet is compared with equal proportions in all bins, which is no prediction of the model. It is
#' drawn as a cross, without an interval of its mean, and its `expected`, `sd`, `residual` and the quantiles of
#' the expected composition are `NA`.
#' [opal_setup()] names these samples in a warning.
#'
#' **Weights for the sample sizes.** `get_mean_size_fit(x, by = "fleet")` has for each fleet the variance
#' of the `residual` of its samples. It is near 1 when the sample sizes are right, and its inverse is the
#' `multiplier` of the sample size of Francis (2011), method TA1.8: 0.5 says that the samples should
#' count half as much as now. In opal divide the `var_adjust` of the fleet ([weights()]) by it, fit
#' again, and repeat until it stays near 1. With few samples it is imprecise: the
#' 95% interval of the variance of 10 samples that follow the model goes from 0.3 to 2.1. The two Dirichlet likelihoods have no
#' multiplier, because their variance depends on `theta` too, which the fit can estimate itself.
#' Samples of weight 0 and those without a `residual` do not count.
#'
#' The quantiles are read from the composition with the fish spread evenly within each bin.
#'
#' @param x An [opal_obj()]: for `get_mean_size_fit()` of the new engine, made with
#'   `opal_obj(opal_setup(cfg, engine = "event_walk"))`, for `plot_mean_size()` of either.
#' @param type,fishery,years As in [plot_composition()].
#' @param by `"sample"` for a row for each sample, or `"fleet"` for the variance of the residuals and the
#'   multiplier of the sample sizes of each fleet.
#' @param show `"mean"` for the mean of each sample with an interval of 95%, or `"quantiles"`
#'   for the spread of the sizes: the 10, 50 and 90% quantiles of the observed and the expected
#'   composition. A misfit in the width of a composition shows in these and not in the mean.
#' @return `get_mean_size_fit()` gives a data frame with one row for each sample: the columns
#'   `year` to `morph`, `type`, `fleet`, `sample` and `units` of [get_composition_fit()]; the
#'   `observed` and `expected` mean; `sd`; `residual`, which is `(observed - expected) / sd`;
#'   `n`, `theta`, `distribution`, `lambda` and `flat`; and the quantiles `observed_q10`, `observed_q50`,
#'   `observed_q90`, `expected_q10`, `expected_q50` and `expected_q90`. With `by = "fleet"` it has one row
#'   for each `type` and `fleet`: `distribution`, the number of `samples` that count, the `variance` of
#'   their residuals and the `multiplier`. Both are `NA` with fewer than two samples.
#'
#'   `plot_mean_size()` gives a ggplot with a panel for each fleet and sex or, in a model with
#'   several steps a year, a row of panels for each fleet with a column for each season. Samples
#'   with a likelihood weight of 0 are open points. The line of the expected values breaks
#'   where samples are missing for more than a year.
#' @references Francis, R.I.C.C. 2011. Data weighting in statistical fisheries stock assessment
#'   models. Can. J. Fish. Aquat. Sci. 68: 1124-1138. \doi{10.1139/f2011-025}
#' @family assessment diagnostics
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' plot_mean_size(assessment)
#' plot_mean_size(assessment, show = "quantiles")
#' @export
plot_mean_size <- function(x, type = c("length", "weight", "lf", "wf"), fishery = NULL,
                           years = NULL, show = c("mean", "quantiles")) {
  .opal_refuse_new_objective(x, NULL)
  type <- c(length = "lf", weight = "wf", lf = "lf", wf = "wf")[[match.arg(type)]]
  show <- match.arg(show)
  named <- .opal_diagnostic_names(x)
  bins <- .opal_plot_samples_of(x, type, named, fishery, years, "plot_mean_size")
  first <- bins[!duplicated(bins$row), , drop = FALSE]
  keep <- c("fishery", "fleet", "sex", "year", "season", "step", "t", "row", "n", "lambda", "flat")
  df <- cbind(first[intersect(keep, names(first))], .opal_mean_sizes(bins)[as.character(first$row), ])
  # When the sample was taken, where the engine has times within a step.
  df$time <- if (!is.null(df$t)) df$t else if (is.null(named)) df$year else .opal_step_time(named, df$step)$time
  df <- df[order(df$fishery, df$time), , drop = FALSE]
  # In the order of the year.
  if (!is.null(df$season) && !all(is.na(df$season))) df$season <- factor(df$season, named$slots)
  .opal_draw_mean_size(df, show, if (type == "lf") "length" else "weight",
                       if (!is.null(named)) x$configuration$setup[[if (type == "lf")
                         "length_units" else "mass_units"]])
}

#' @rdname plot_mean_size
#' @export
get_mean_size_fit <- function(x, by = c("sample", "fleet")) {
  by <- match.arg(by)
  .opal_check_new_object(x, "get_mean_size_fit")
  opal_rtmb(x)
  fit <- .opal_composition_fit(x)
  names(fit)[names(fit) == "expected"] <- "predicted"
  fit$row <- fit$sample
  fit$middle <- .opal_own_bins(x)$middle
  first <- !duplicated(fit$sample)
  of <- function(columns) fit[first, columns, drop = FALSE]
  size <- .opal_mean_sizes(fit)
  quantiles <- grep("_q[0-9]+$", names(size), value = TRUE)
  out <- cbind(
    of(c("year", "step", "t", "partition", "sex", "area", "morph", "type", "fleet", "sample",
         "units")), size[c("observed", "expected", "sd")],
    residual = (size$observed - size$expected) / ifelse(size$sd > 0, size$sd, NA),
    of(c("n", "theta", "distribution", "lambda", "flat")), size[quantiles])
  row.names(out) <- NULL
  if (by == "fleet") .opal_mean_size_by_fleet(out) else out
}

# The variance of the standardised differences of the means, and its inverse: the weight of
# Francis (2011, method TA1.8), a multiplier of the sample size in use.
.opal_mean_size_by_fleet <- function(size) {
  key <- .opal_key(size$type, size$fleet)
  out <- size[!duplicated(key), c("type", "fleet", "distribution")]
  used <- split(size[c("residual", "lambda")], factor(key, unique(key)))
  used <- lapply(used, function(z) z$residual[z$lambda > 0 & !is.na(z$residual)])
  out$samples <- unname(lengths(used))
  out$variance <- unname(vapply(used, function(z) stats::var(z), 1))
  out$multiplier <- ifelse(out$distribution == "multinomial", 1 / out$variance, NA_real_)
  row.names(out) <- NULL
  out
}

# The `middle` and `width` of the bins of all samples, in the order of .opal_composition_fit(): those
# of the bins themselves, also where the end bins are drawn wider.
.opal_own_bins <- function(x) {
  inputs <- x[["engine_inputs"]]
  edges <- lapply(inputs$schemes, `[[`, "edges")[inputs$composition_records$scheme]
  data.frame(middle = as.numeric(unlist(lapply(edges, function(e) (e[-1L] + e[-length(e)]) / 2))),
             width = as.numeric(unlist(lapply(edges, diff))))
}

# For each sample `row` of `bins` the mean size and its SD, and the quantiles.
.opal_mean_sizes <- function(bins) {
  probability <- c(0.1, 0.5, 0.9)
  one <- function(z) {
    mean_of <- function(p) sum(p * z$middle)
    expected <- mean_of(z$predicted)
    # The covariance of the proportions is that of a multinomial times a factor, for all three
    # likelihoods: so is the variance of a mean.
    variance <- sum(z$predicted * (z$middle - expected)^2)
    quantiles <- function(p) .opal_binned_quantiles(p, z$middle, z$bin_lower, z$bin_upper, probability)
    out <- c(mean_of(z$observed), expected, sqrt(variance * .opal_sampling_factor(
      z$n[1L], z$theta[1L], z$distribution[1L], z$lambda[1L])),
      quantiles(z$observed), quantiles(z$predicted))
    # Equal proportions are no prediction.
    if (z$flat[1L]) out[c(2:3, 7:9)] <- NA
    out
  }
  samples <- split(bins, factor(bins$row, unique(bins$row)))
  out <- as.data.frame(matrix(vapply(samples, one, numeric(9L)), length(samples), 9L, byrow = TRUE,
                              dimnames = list(names(samples), NULL)))
  q <- paste0("_q", 100 * probability)
  stats::setNames(out, c("observed", "expected", "sd", paste0("observed", q), paste0("expected", q)))
}

# Quantiles of proportions `p` in bins, the fish spread evenly in each. An end bin that was widened
# for the fish outside the size range has its own width, as in the mean: twice the way from its
# `middle` to its inner edge. All fish in one bin have its middle.
.opal_binned_quantiles <- function(p, middle, lower, upper, probability) {
  n <- length(p)
  if (n == 1L) return(rep(middle, length(probability)))
  lower[1L] <- 2 * middle[1L] - upper[1L]
  upper[n] <- 2 * middle[n] - lower[n]
  below <- cumsum(p) - p
  vapply(probability * sum(p), function(q) {
    i <- which(below + p >= q & p > 0)[1L]
    if (is.na(i)) i <- max(which(p > 0))
    lower[i] + min((q - below[i]) / p[i], 1) * (upper[i] - lower[i])
  }, 1)
}

# `df` has a row for each sample. The observed samples are grey, the expected ones a line.
.opal_draw_mean_size <- function(df, show, what, units) {
  quantiles <- show == "quantiles"
  df$shown <- if (quantiles) df$observed_q50 else df$observed
  df$line <- if (quantiles) df$expected_q50 else df$expected
  df$low <- if (quantiles) df$observed_q10 else df$observed - stats::qnorm(0.975) * df$sd
  df$high <- if (quantiles) df$observed_q90 else df$observed + stats::qnorm(0.975) * df$sd
  df$kind <- ifelse(df$flat, "flat", ifelse(df$lambda == 0, "left out", "fitted"))
  sex <- if (!is.null(df$sex) && !all(is.na(df$sex))) "sex"
  rows <- c(if (is.null(df$fleet)) "fishery" else "fleet", sex)
  columns <- if (!is.null(df$season) && length(unique(df$season)) > 1L) "season"
  df$panel <- do.call(paste, c(unname(as.list(df[c(rows, columns)])), sep = "\r"))
  # The line breaks where expected values are missing for more than a year, and needs two.
  df <- df[order(df$panel, df$time), , drop = FALSE]
  df$run <- NA_integer_
  has <- which(!df$flat)
  if (length(has)) df$run[has] <- cumsum(c(
    TRUE, diff(match(df$panel[has], df$panel)) != 0 | diff(df$time[has]) > 2 + 1e-6))
  size <- stats::ave(seq_len(nrow(df)), df$run, FUN = length)
  lone <- df[!df$flat & size == 1L, , drop = FALSE]
  lines <- df[!df$flat & size > 1L, , drop = FALSE]
  bars <- df[!is.na(df$low), , drop = FALSE]
  blue <- .opal_discrete_colours[1L]
  p <- ggplot(df, aes(x = .data$time))
  if (quantiles && nrow(lines)) {
    p <- p + geom_ribbon(data = lines, aes(ymin = .data$expected_q10, ymax = .data$expected_q90,
                                 group = .data$run), fill = blue,
                         alpha = 0.25)
  }
  p <- p + geom_linerange(aes(ymin = .data$low, ymax = .data$high), data = bars,
                          colour = .opal_colours[["truth"]], alpha = 0.5) +
    geom_point(aes(y = .data$shown, shape = .data$kind), colour = .opal_colours[["truth"]],
               fill = "white")
  if (nrow(lines)) {
    p <- p + geom_line(aes(y = .data$line, group = .data$run), data = lines, colour = blue,
                       linewidth = 0.8)
  }
  if (nrow(lone)) {
    if (quantiles) {
      p <- p + geom_linerange(aes(ymin = .data$expected_q10, ymax = .data$expected_q90), data = lone,
                              colour = blue, alpha = 0.25, linewidth = 3)
    }
    p <- p + geom_point(aes(y = .data$line), data = lone, colour = blue, shape = 95, size = 6)
  }
  p <- p + scale_shape_manual(values = c(fitted = 16, "left out" = 21, flat = 4), guide = "none") +
    scale_x_continuous(breaks = pretty_breaks(), guide = guide_axis(check.overlap = TRUE))
  # The seasons of a fleet share a scale, each fleet has its own.
  p <- p + if (length(columns)) {
    facet_grid(stats::reformulate(columns, paste(rows, collapse = " + ")), scales = "free_y")
  } else facet_wrap(stats::reformulate(rows), scales = "free_y")
  label <- paste0(if (quantiles) "" else "mean ", what)
  p + labs(x = "Year", y = paste0(.opal_plot_capital(label),
                                  if (length(units)) sprintf(" (%s)", units)),
           caption = paste0(if (quantiles) paste0(
             "Median and 10 to 90% of the sizes:\npoints and bars observed, line and band expected") else
               "Points: samples, with the 95% interval of their\nlikelihood; line: expected",
             if (any(df$kind == "left out")) ".\nOpen points: not fitted (weight 0)",
             if (any(df$flat)) paste0(".\nCrosses: no catch in the step, compared with\n",
                                      "equal proportions; they do not inform the fit"),
             if (!quantiles && any(is.na(df$low) & !df$flat)) paste0(
               ".\nNo bar: a Dirichlet likelihood with a weight\nother than 1 has no interval"))) +
    .opal_theme()
}
