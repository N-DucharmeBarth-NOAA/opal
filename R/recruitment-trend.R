# The trend in the recruitment deviations (#311) ---------------------------------------------
#
# dev/ENGINE-SPEC.md R64. The idea, the test and its limit of 0.1 are those of Merino et al. (2022).
# The marking of deviations that the data do not inform, the lower panel and the code are opal's own.

#' Trend in the recruitment deviations
#'
#' Recruitment deviations that go up or down over the years are a sign that the model uses
#' recruitment to explain something else, such as a catchability that changes (Merino et al. 2022). The
#' residuals of the fit do not show this, because the fit is good: the deviations made it so.
#'
#' **The upper panel** has the estimated deviations with 95% intervals and a straight line fitted to them by
#' least squares. Points are pale where the data say little about a deviation: its standard error is
#' above 0.8 times the one that it would have without data, from the density of the deviations and a prior of
#' its own. These are left out of
#' the line and its test. Without valid standard errors (see [opal_estimates()]) no deviation is left
#' out, also not those at the end that no data reach, and the caption says so.
#'
#' **The lower panel** has the spawning output that the same fit gives without any fishing, relative to
#' B0 (dashed, at 1). The dark line is the same model with all deviations 0, and nothing fitted again.
#' The area between the two lines is what the deviations do to the stock, for instance that it
#' would have grown by half without the catches. The deviations of the initial numbers at age are part
#' of it.
#'
#' The dark line falls below B0 in most fits, because of the bias adjustment: recruitment is that of the
#' stock-recruitment curve times `exp(deviation - b * sigma_r^2 / 2)`, so that with a deviation of 0
#' and b above 0 it is below the curve. Where the data inform the deviations well, recruitment varies around the
#' curve and the stock with deviations around B0. For draws b is 1, and their deviations
#' vary with the full `sigma_r`, so that their stock varies around B0 also where the data say little.
#' Draws have a 95% interval (dotted); a fit stores no standard error of this ratio.
#'
#' **The test** is the t-test of the slope. In simulations of 30 years in which recruitment had no
#' trend it gave p below 0.1 in 12.5% of the data sets. It found a catchability that grows by 3% a year in
#' 48% and one that grows by 6% in 91% of them. The test takes the deviations as independent: where
#' recruitment is correlated from step to step (from year to year in an annual model) it finds a trend too often.
#' Judge p beside the `autocorrelation`, which is given for this reason. It is that of what is left after the
#' line, because a trend alone makes neighbours alike. In 30 values without a trend (20,000 simulated series):
#'
#' | Autocorrelation of recruitment | `autocorrelation` shown, on average | p below 0.1 |
#' |---|---|---|
#' | 0 | -0.06 | 10% |
#' | 0.2 | 0.10 | 18% |
#' | 0.4 | 0.26 | 27% |
#' | 0.6 | 0.42 | 41% |
#'
#' Neighbours are the deviations of two consecutive spawnings. A deviation that is fixed, left out or shared has
#' none, and without any neighbours there is no autocorrelation.
#'
#' **This is no verdict on a model.** The limit of 0.1 is that of the paper, which calls it arbitrary, and
#' [opal_check()] does not use it. A real change in the productivity of the stock looks the same.
#' With a trend, look at what else could have changed: let catchability vary over time
#' ([vary()]) or add a creep to the index, look at natural mortality, and fit the model without
#' deviations to see what they explain.
#'
#' A model without estimated deviations has its panels too, the upper one with these words.
#'
#' Deviations of the initial numbers at age are not in the trend, nor are deviations that are
#' fixed. Deviations that share an estimate are one point, at the mean of their times. A model with
#' several recruitments a year has a point for each.
#'
#' @param x A fitted [opal_obj()] of the new engine. Also a list of them or the value of
#'   [opal_grid()], for which
#'   `plot_recruitment_trend()` draws the upper panel of each. Scenarios of a grid that failed are left
#'   out, with a message.
#' @param source `"fit"` for the estimates, or `"mcmc"` for the draws of [opal_mcmc()]: their means, with the
#'   2.5 and 97.5% quantiles. The test is that of the means.
#' @param labels Optional labels for the models of a list; its names by default.
#' @return `plot_recruitment_trend()` gives a ggplot. `get_recruitment_trend()` gives a list of
#'   three data frames:
#'
#'   * `trend`, with one row: `slope` (of the deviations, for 10 years), its `se`, `p`, the
#'     `autocorrelation` of the residuals from the line (`NA` without neighbours), the `sd` of the deviations,
#'     `sigma_r`, and the numbers of deviations estimated (`n`) and informed by the data
#'     (`n_informed`). `slope`, `se` and `p` are `NA` with fewer than three informed deviations;
#'   * `deviations`, with one row for each: `label` as in [opal_estimates()], `t` (the time of
#'     spawning, in calendar years), `estimate`, `se`, `low`, `high` and `informed`;
#'   * `unfished`, with one row for each time: `year`, `step`, `t`, `value` (the spawning output without
#'     fishing over B0; the median for draws), `low` and `high` (`NA` for a fit), and `no_deviations`, the
#'     same with all deviations 0.
#' @references Merino, G., Urtizberea, A., Fu, D., Winker, H., Cardinale, M., Lauretta, M.V.,
#'   Murua, H., Kitakado, T., Arrizabalaga, H., Scott, R., Pilling, G., Minte-Vera, C., Xu, H.,
#'   Laborda, A., Erauskin-Extramiana, M. and Santiago, J. 2022. Investigating trends in process error
#'   as a diagnostic for integrated fisheries stock assessments. Fish. Res. 256: 106478.
#'   \doi{10.1016/j.fishres.2022.106478}
#' @family assessment diagnostics
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
#'                         inputs$parameters, inputs$map)
#' \donttest{
#' x <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5)
#' plot_recruitment_trend(x)
#' get_recruitment_trend(x)$trend
#' }
#' @export
plot_recruitment_trend <- function(x, source = "fit", labels = NULL) {
  source <- .opal_plot_source(source)
  if (inherits(x, "opal_grid")) x <- .opal_trend_grid_models(x)
  models <- if (inherits(x, "opal_obj")) list(x) else x
  if (!.opal_plot_is_model_list(models)) {
    .opal_check_new_object(x, "plot_recruitment_trend")
  }
  if (is.null(labels) && length(models) > 1L) labels <- names(models)
  labels <- .opal_plot_labels(labels, length(models))
  parts <- lapply(models, get_recruitment_trend, source = source)
  one <- length(parts) == 1L
  text <- vapply(parts, function(p) .opal_trend_text(p$trend), "")
  above <- "Recruitment deviations"
  below <- "Unfished / B0"
  # A model of a list has its numbers in its strip, a single one below the title of the plot.
  strip <- paste0(labels, "\n", text)
  bind <- function(name, panel) do.call(rbind, lapply(seq_along(parts), function(j) {
    d <- parts[[j]][[name]]
    if (nrow(d)) cbind(d, model = factor(strip[j], strip), panel = factor(panel, c(above, below)))
  }))
  n_dev <- vapply(parts, function(p) nrow(p$deviations), 1L)
  points <- bind("deviations", above)
  # A model without deviations has its panel, with a word in the middle of its years.
  none <- do.call(rbind, lapply(which(n_dev == 0L), function(j) data.frame(
    t = mean(range(parts[[j]]$unfished$t)), from = min(parts[[j]]$unfished$t),
    to = max(parts[[j]]$unfished$t), model = factor(strip[j], strip), panel = factor(above, c(above, below)))))
  lines <- do.call(rbind, lapply(seq_along(parts), function(j) {
    line <- .opal_trend_line(parts[[j]])
    if (!is.null(line)) cbind(line, model = factor(strip[j], strip), panel = factor(above, c(above, below)))
  }))
  grey <- .opal_colours[["truth"]]
  p <- ggplot(points %||% none, aes(x = .data$t)) +
    geom_hline(data = data.frame(panel = factor(if (one) c(above, below) else above, c(above, below)),
                                 at = if (one) 0:1 else 0),
               aes(yintercept = .data$at), linetype = "dashed", colour = .opal_colours[["struct"]])
  if (!is.null(points)) {
    p <- p + geom_linerange(aes(ymin = .data$low, ymax = .data$high, alpha = .data$informed),
                            data = points, colour = grey, na.rm = TRUE) +
      geom_point(aes(y = .data$estimate, alpha = .data$informed), data = points, colour = grey) +
      scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none")
  }
  if (!is.null(none)) {
    p <- p + geom_text(aes(y = 0), data = none, label = "no deviations estimated", vjust = -1,
                       size = 3.2) +
      geom_blank(aes(x = .data$from), data = none) + geom_blank(aes(x = .data$to), data = none)
  }
  if (!is.null(lines)) {
    # Black and thick, to stand out from the points and from the line at 0.
    p <- p + geom_line(data = lines, aes(y = .data$y, colour = .data$found), linewidth = 1.4) +
      scale_colour_manual(values = c(`TRUE` = .opal_colours[["coral"]], `FALSE` = "black"), guide = "none")
  }
  # A model without valid standard errors: no intervals, and every deviation counts.
  some <- n_dev > 0L
  no_se <- vapply(parts[some], function(p) all(is.na(p$deviations$se)), TRUE)
  caption <- if (any(some)) paste0(
    "Points: ", if (source == "fit") "estimates" else "means of the draws",
    if (!all(no_se)) " with 95% intervals;\npale: the data say little, not in the line",
    if (any(no_se)) paste0(".\n", if (!all(no_se)) "Without intervals: ",
                           "no valid standard errors, so\nall deviations are in the line"),
    if (!is.null(lines)) paste0(
      ".\nLine: linear trend, in red where p is below 0.1",
      if (source == "mcmc") "\n(the test of the means, without their intervals)"))
  if (one) {
    d <- bind("unfished", below)
    blue <- .opal_colours[["blue"]]
    p <- p + geom_ribbon(data = d, aes(ymin = .data$no_deviations, ymax = .data$value), fill = blue,
                         alpha = 0.2) +
      geom_line(data = d, aes(y = .data$no_deviations), colour = grey, linewidth = 0.6)
    if (!all(is.na(d$low))) {
      p <- p + geom_line(data = d, aes(y = .data$low), colour = blue, linetype = "dotted") +
        geom_line(data = d, aes(y = .data$high), colour = blue, linetype = "dotted")
    }
    p <- p + geom_line(data = d, aes(y = .data$value), colour = blue, linewidth = 0.8) +
      # From 0, as a biomass.
      geom_blank(data = data.frame(panel = factor(below, c(above, below)), y = 0),
                 aes(y = .data$y), inherit.aes = FALSE) +
      facet_wrap(~panel, ncol = 1L, scales = "free_y", strip.position = "left") +
      labs(subtitle = text)
    caption <- paste0(if (!is.null(caption)) paste0(caption, ".\n"),
                      "Below: the stock without any fishing. Blue: with the\n",
                      "deviations", if (source == "mcmc") " (median)",
                      "; dark: all deviations 0. The area between\nis what the deviations do. ",
                      if (source == "mcmc") "Dotted: 95% interval. ", "Dashed: B0")
  } else {
    # Each its own years where the models differ in them.
    years <- unique(lapply(parts, function(p) range(p$unfished$t)))
    p <- p + facet_wrap(~model, scales = if (length(years) > 1L) "free_x" else "fixed")
  }
  p + scale_x_continuous(breaks = pretty_breaks(), guide = guide_axis(check.overlap = TRUE)) +
    labs(x = "Year", y = if (one) NULL else above, caption = caption) + .opal_theme() +
    (if (one) theme(strip.placement = "outside"))
}

#' @rdname plot_recruitment_trend
#' @export
get_recruitment_trend <- function(x, source = "fit") {
  .opal_check_new_object(x, "get_recruitment_trend")
  source <- .opal_plot_source(source)
  if (source == "fit" && is.null(x$fit$opt)) {
    .opal_abort("trend_no_fit", "get_recruitment_trend(): `x` has no fit; run opal_fit() first.")
  }
  d <- .opal_trend_deviations(x, source)
  sigma_r <- d$sigma_r
  d <- d$table
  # Without any valid standard error every deviation counts; one without beside others does not.
  d$informed <- if (all(is.na(d$se))) rep(TRUE, nrow(d)) else !is.na(d$se) & d$se <= 0.8 * d$prior_sd
  shown <- setdiff(names(d), c("prior_sd", "first", "last"))
  list(trend = .opal_trend_test(d, sigma_r), deviations = d[shown],
       unfished = .opal_trend_unfished(x, source))
}

# The models of a grid, without the scenarios that failed.
.opal_trend_grid_models <- function(grid) {
  failed <- vapply(grid$models, is.null, TRUE)
  name <- names(grid$models) %||% as.character(seq_along(grid$models))
  if (all(failed)) {
    .opal_abort("plot_grid_failed", "plot_recruitment_trend(): every scenario of this grid failed.")
  }
  if (any(failed)) {
    .opal_inform("plot_scenarios_left_out", sprintf(
      "plot_recruitment_trend(): left out, as %s failed: %s.",
      if (sum(failed) == 1L) "it" else "they", .opal_enumerate(name[failed], quote = TRUE)))
  }
  grid$models[!failed]
}

# The SD that an estimate shared by the elements `of` (a list) of `rdev_est` has without data, from the
# density of the deviations and a prior of their own in the objective: asked of its own functions, which
# alone know how often a shared one counts and with which weight. Inf without a density.
.opal_trend_prior_sd <- function(x, of, sigma_r) {
  inputs <- x[["engine_inputs"]]
  o <- inputs$options
  priors <- inputs$priors[inputs$priors$parameter == "rdev_est", , drop = FALSE]
  term <- function(z) as.numeric(
    .opal_deviation_term(z, "rdev_est", sigma_r, inputs, o$lambda_recruitment) +
      .opal_prior_term(list(rdev_est = z), priors, o$lambda_prior))
  zero <- numeric(length(x$parameters$rdev_est))
  # The second derivative at 0 is 1 / SD^2; the steps are exact for normal densities.
  vapply(of, function(k) {
    second <- term(replace(zero, k, 0.1)) + term(replace(zero, k, -0.1)) - 2 * term(zero)
    if (second > 1e-12) 0.1 / sqrt(second) else Inf
  }, 1)
}

# The estimated deviations, one row for each estimate, and sigma_r.
.opal_trend_deviations <- function(x, source) {
  e <- .opal_fit_elements(x, .opal_names_context_v7(x))
  e <- e[e$block == "rdev_est", , drop = FALSE]
  e$element <- seq_len(nrow(e))
  e <- e[!is.na(e$position), , drop = FALSE]
  # When each element acts: the steps in which the parents of its recruits spawn.
  inputs <- x[["engine_inputs"]]
  m <- inputs$deviation_map$entries
  step <- inputs$settlement$step[match(m$row, inputs$settlement$deviation)]
  t <- inputs$steps$t_start[match(step, inputs$steps$step)]
  first <- e[!duplicated(e$position), , drop = FALSE]
  elements <- lapply(first$position, function(p) e$element[e$position == p])
  time <- vapply(elements, function(k) mean(t[m$column %in% k]), 1)
  # The place of its spawnings among all of the model: one alone for a step, the first and last of a year.
  # A shared one has none.
  event <- match(step, sort(unique(inputs$settlement$step)))
  place <- function(f) vapply(elements, function(k) {
    if (length(k) > 1L || !any(m$column %in% k)) NA_integer_ else f(event[m$column %in% k])
  }, 1L)
  if (source == "fit") {
    sigma_r <- exp(x$fit$parameters$log_sigma_r)
    estimates <- if (nrow(first)) opal_estimates(x)
    value <- x$fit$parameters$rdev_est[first$element]
    se <- estimates$se[match(first$label, estimates$label)] %||% rep(NA_real_, nrow(first))
    low <- value - stats::qnorm(0.975) * se
    high <- value + stats::qnorm(0.975) * se
  } else {
    context <- .opal_posterior_context(x)
    parameters <- .opal_draw_parameters(x)
    draws <- lapply(seq_len(nrow(context$values)), function(i) parameters(context$values[i, ]))
    sigma_r <- mean(vapply(draws, function(p) exp(p$log_sigma_r), 1))
    z <- do.call(rbind, lapply(draws, function(p) p$rdev_est[first$element]))
    value <- colMeans(z)
    se <- apply(z, 2L, stats::sd)
    low <- apply(z, 2L, stats::quantile, 0.025, names = FALSE)
    high <- apply(z, 2L, stats::quantile, 0.975, names = FALSE)
  }
  n <- nrow(first)
  table <- .opal_data_frame(list(label = as.character(first$label), t = time,
                                 estimate = as.numeric(value), se = as.numeric(se),
                                 low = as.numeric(low), high = as.numeric(high),
                                 prior_sd = .opal_trend_prior_sd(x, elements, as.numeric(sigma_r)),
                                 first = place(min), last = place(max)), n)
  list(table = table[order(table$t), , drop = FALSE], sigma_r = as.numeric(sigma_r))
}

# The slope of the informed deviations over time by least squares, for 10 years, its t-test, and the
# autocorrelation of the residuals. `first` and `last` are the places of a deviation's spawnings: two are
# neighbours where one begins right after the other ends.
.opal_trend_test <- function(d, sigma_r) {
  k <- d[d$informed, , drop = FALSE]
  n <- nrow(k)
  slope <- se <- p <- correlation <- NA_real_
  if (n >= 3L && length(unique(k$t)) > 1L) {
    t <- k$t - mean(k$t)
    slope <- sum(t * k$estimate) / sum(t^2)
    residual <- k$estimate - mean(k$estimate) - slope * t
    se <- sqrt(sum(residual^2) / (n - 2) / sum(t^2))
    # Deviations that are all equal have no trend.
    p <- if (diff(range(k$estimate)) < 1e-12) 1 else 2 * stats::pt(-abs(slope / se), n - 2)
    after <- match(k$last + 1L, k$first, incomparables = NA)
    # Nothing is left of points on a line.
    if (!all(is.na(after)) && max(abs(residual)) > 1e-12) {
      correlation <- sum(residual * residual[after], na.rm = TRUE) / sum(residual^2)
    }
  }
  data.frame(slope = 10 * slope, se = 10 * se, p = p, autocorrelation = correlation,
             sd = if (n > 1L) stats::sd(k$estimate) else NA_real_, sigma_r = sigma_r,
             n = nrow(d), n_informed = n)
}

# Spawning output without fishing over B0, with the deviations and with all of them 0.
.opal_trend_unfished <- function(x, source) {
  inputs <- .opal_object_inputs(x)
  out <- .opal_state_times(inputs)
  # A column for the fit or for each draw.
  value <- if (source == "fit") .opal_trend_ratio(.opal_object_pass(x), inputs) else {
    context <- .opal_posterior_context(x)
    vapply(seq_len(nrow(context$values)), function(i) {
      .opal_trend_ratio(context$walk(context$values[i, ]), context$inputs)
    }, numeric(nrow(out)))
  }
  none <- .opal_trend_no_deviations(x, source)
  if (source == "fit") {
    out$value <- value
    out$low <- NA_real_
    out$high <- NA_real_
  } else {
    q <- apply(value, 1L, stats::quantile, probs = c(0.5, 0.025, 0.975), names = FALSE)
    out$value <- q[1L, ]
    out$low <- q[2L, ]
    out$high <- q[3L, ]
    none <- apply(none, 1L, stats::median)
  }
  out$no_deviations <- as.numeric(none)
  row.names(out) <- NULL
  out
}

# For a pass of the engine the spawning output without fishing at each time over B0, both as the tables
# have them. B0 is above 0 also where no spawning fish is left.
.opal_trend_ratio <- function(pass, inputs) {
  total <- list(quantity = "dynamic_unfished_spawning_biomass", by_partition = FALSE)
  as.numeric(.opal_output_numbers(total, pass, inputs)) / as.numeric(.opal_output_unfished(total, pass))
}

# .opal_trend_ratio() of the model with all deviations 0, also those that are fixed at another value: a
# column for the fit or for each draw.
.opal_trend_no_deviations <- function(x, source) {
  blocks <- intersect(c("rdev_est", "init_rdev_a"), names(x$parameters))
  zero <- function(parameters) {
    parameters[blocks] <- lapply(parameters[blocks], function(v) 0 * v)
    parameters
  }
  # The part of the deviations that is no parameter.
  without <- function(inputs) {
    if (!is.null(inputs$deviation_map$r0)) inputs$deviation_map$r0 <- 0 * inputs$deviation_map$r0
    inputs
  }
  if (source == "fit") {
    inputs <- without(.opal_object_inputs(x))
    return(.opal_trend_ratio(.opal_numeric_pass(zero(x$fit$parameters), inputs), inputs))
  }
  # As draws of a model without them, whose walk is taped once. The draws are read, and checked
  # against their model, before it changes.
  context <- .opal_posterior_context(x)
  inputs <- without(context$inputs)
  x$parameters <- zero(x$parameters)
  drawn <- rep(names(x$parameters), vapply(names(x$parameters), function(name) {
    nlevels(x$map[[name]] %||% factor(seq_along(x$parameters[[name]])))
  }, 1L))
  values <- context$values[, !drawn %in% blocks, drop = FALSE]
  x$map[blocks] <- lapply(x$parameters[blocks], function(v) factor(rep(NA, length(v))))
  # Nothing else is drawn: one model for all draws.
  if (!ncol(values)) {
    pass <- .opal_engine(x$parameters, inputs, keep_history = TRUE)
    return(matrix(.opal_trend_ratio(pass, inputs), ncol = 1L))
  }
  walk <- .opal_taped_walk(x, inputs, values[1L, ])
  vapply(seq_len(nrow(values)), function(i) .opal_trend_ratio(walk(values[i, ]), inputs),
         numeric(nrow(.opal_state_times(inputs))))
}

# The ends of the line through the informed deviations; `found` where p is below 0.1.
.opal_trend_line <- function(part) {
  if (is.na(part$trend$slope)) return(NULL)
  k <- part$deviations[part$deviations$informed, , drop = FALSE]
  t <- range(k$t)
  data.frame(t = t, y = mean(k$estimate) + part$trend$slope / 10 * (t - mean(k$t)),
             found = part$trend$p < 0.1)
}

.opal_trend_text <- function(trend) {
  if (!trend$n) return("No deviations estimated")
  if (is.na(trend$slope)) return("Too few deviations that the\ndata inform for a trend")
  sprintf("Trend %+.2f per 10 years, p %s\n%s\nSD %.2f (sigma_r %.2f)", trend$slope,
          if (trend$p < 0.001) "< 0.001" else sprintf("= %.3f", trend$p),
          if (is.na(trend$autocorrelation)) "no neighbours for an autocorrelation" else
            sprintf("autocorrelation %.2f", trend$autocorrelation), trend$sd, trend$sigma_r)
}
