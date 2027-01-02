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
#' above 0.8 times the standard deviation that the model gives to deviations. These are left out of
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
#' recruitment is correlated from year to year it finds a trend too often. In 30 correlated values
#' without a trend it gives p below 0.1 in 10, 17, 28 and 40% of cases at a first-order autocorrelation
#' of 0, 0.2, 0.4 and 0.6. Judge p beside the autocorrelation, which is given for this reason.
#'
#' **This is no verdict on a model.** The limit of 0.1 is that of the paper, which calls it arbitrary, and
#' [opal_check()] does not use it. A real change in the productivity of the stock looks the same.
#' With a trend, look at what else could have changed: let catchability vary over time
#' ([vary()]) or add a creep to the index, look at natural mortality, and fit the model without
#' deviations to see what they explain.
#'
#' Deviations of the initial numbers at age are not in the trend, nor are deviations that are
#' fixed. Deviations that share an estimate are one point, at the mean of their times. A model with
#' several recruitments a year has a point for each.
#'
#' @param x A fitted [opal_obj()] of the new engine. Also a list of them or the value of
#'   [opal_grid()], for which
#'   `plot_recruitment_trend()` draws the upper panel of each.
#' @param source `"fit"` for the estimates, or `"mcmc"` for the draws of [opal_mcmc()]: their means, with the
#'   2.5 and 97.5% quantiles. The test is that of the means.
#' @param labels Optional labels for the models of a list; its names by default.
#' @return `plot_recruitment_trend()` gives a ggplot. `get_recruitment_trend()` gives a list of
#'   three data frames:
#'
#'   * `trend`, with one row: `slope` (of the deviations, for 10 years), its `se`, `p`, the
#'     `autocorrelation` of neighbouring deviations, the `sd` of the deviations,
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
  if (inherits(x, "opal_grid")) x <- x$models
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
  points <- bind("deviations", above)
  if (is.null(points)) {
    .opal_abort("no_deviations", "No recruitment deviation is estimated in these models.")
  }
  lines <- do.call(rbind, lapply(seq_along(parts), function(j) {
    line <- .opal_trend_line(parts[[j]])
    if (!is.null(line)) cbind(line, model = factor(strip[j], strip), panel = factor(above, c(above, below)))
  }))
  grey <- .opal_colours[["truth"]]
  p <- ggplot(points, aes(x = .data$t)) +
    geom_hline(data = data.frame(panel = factor(if (one) c(above, below) else above, c(above, below)),
                                 at = if (one) 0:1 else 0),
               aes(yintercept = .data$at), linetype = "dashed", colour = .opal_colours[["struct"]]) +
    geom_linerange(aes(ymin = .data$low, ymax = .data$high, alpha = .data$informed), colour = grey,
                   na.rm = TRUE) +
    geom_point(aes(y = .data$estimate, alpha = .data$informed), colour = grey) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none")
  if (!is.null(lines)) {
    p <- p + geom_line(data = lines, aes(y = .data$y, colour = .data$found), linewidth = 1) +
      scale_colour_manual(values = c(`TRUE` = .opal_colours[["coral"]], `FALSE` = grey), guide = "none")
  }
  # A model without valid standard errors: no intervals, and every deviation counts.
  no_se <- vapply(parts, function(p) all(is.na(p$deviations$se)), TRUE)
  caption <- paste0(
    "Points: ", if (source == "fit") "estimates" else "means of the draws",
    if (!all(no_se)) " with 95% intervals;\npale: the data say little, not in the line",
    if (any(no_se)) paste0(".\n", if (!all(no_se)) "Without intervals: ",
                           "no valid standard errors, so\nall deviations are in the line"),
    ".\nLine: linear trend, in red where p is below 0.1",
    if (source == "mcmc") "\n(the test of the means, without their intervals)")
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
    caption <- paste0(caption, ".\nBelow: the stock without any fishing. Blue: with the\n",
                      "deviations; dark: all deviations 0. The area between\nis what the deviations do. ",
                      if (source == "mcmc") "Dotted: 95% interval. ", "Dashed: B0")
  } else {
    p <- p + facet_wrap(~model)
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
  # The SD that the density gives to a deviation, its weight included: without one (a weight of
  # 0) only the data hold it.
  prior_sd <- sigma_r / sqrt(x[["engine_inputs"]]$options$lambda_recruitment)
  d$informed <- is.na(d$se) | d$se <= 0.8 * prior_sd
  list(trend = .opal_trend_test(d, sigma_r), deviations = d, unfished = .opal_trend_unfished(x, source))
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
  time <- vapply(first$position, function(p) {
    mean(t[m$column %in% e$element[e$position == p]])
  }, 1)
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
                                 low = as.numeric(low), high = as.numeric(high)), n)
  list(table = table[order(table$t), , drop = FALSE], sigma_r = as.numeric(sigma_r))
}

# The slope of the informed deviations over time by least squares, for 10 years, and its t-test.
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
    # Of neighbours only: a deviation that is left out has none.
    z <- k$estimate - mean(k$estimate)
    neighbour <- which(diff(match(k$label, d$label)) == 1L)
    if (p < 1) correlation <- sum(z[neighbour] * z[neighbour + 1L]) / sum(z^2)
  }
  data.frame(slope = 10 * slope, se = 10 * se, p = p, autocorrelation = correlation,
             sd = if (n > 1L) stats::sd(k$estimate) else NA_real_, sigma_r = sigma_r,
             n = nrow(d), n_informed = n)
}

# Spawning output without fishing over B0, with the deviations and with all of them 0.
.opal_trend_unfished <- function(x, source) {
  ratio <- function(d) {
    of <- function(q) d$value[d$quantity == q]
    # B0 as static depletion has it.
    B0 <- of("spawning_biomass") / of("static_depletion")
    of("dynamic_unfished_spawning_biomass") / B0
  }
  d <- get_ssb(x, source = source)
  out <- d[d$quantity == "dynamic_unfished_spawning_biomass", c("year", "step", "t"), drop = FALSE]
  value <- ratio(d)
  none <- .opal_trend_no_deviations(x, source, ratio)
  if (source == "fit") {
    out$value <- value
    out$low <- NA_real_
    out$high <- NA_real_
  } else {
    q <- vapply(split(value, factor(out$step, unique(out$step))), stats::quantile, numeric(3L),
                probs = c(0.5, 0.025, 0.975), names = FALSE)
    out <- out[!duplicated(out$step), , drop = FALSE]
    out$value <- q[1L, ]
    out$low <- q[2L, ]
    out$high <- q[3L, ]
    none <- apply(none, 1L, stats::median)
  }
  out$no_deviations <- as.numeric(none)
  row.names(out) <- NULL
  out
}

# `ratio()` of the table of get_ssb() for the model with all deviations 0, also those that are
# fixed at another value: a column for the fit or for each draw.
.opal_trend_no_deviations <- function(x, source, ratio) {
  blocks <- intersect(c("rdev_est", "init_rdev_a"), names(x$parameters))
  inputs <- .opal_object_inputs(x)
  of <- function(pass, parameters, inputs) {
    ratio(.opal_table_ssb(pass, parameters, inputs, x[["config"]], "step"))
  }
  zero <- function(parameters) {
    parameters[blocks] <- lapply(parameters[blocks], function(v) 0 * v)
    parameters
  }
  if (source == "fit") {
    parameters <- zero(x$fit$parameters)
    return(of(.opal_numeric_pass(parameters, inputs), parameters, inputs))
  }
  # As draws of a model without them, whose walk is taped once. The draws are read, and checked
  # against their model, before it changes.
  context <- .opal_posterior_context(x)
  x$parameters <- zero(x$parameters)
  drawn <- rep(names(x$parameters), vapply(names(x$parameters), function(name) {
    nlevels(x$map[[name]] %||% factor(seq_along(x$parameters[[name]])))
  }, 1L))
  values <- context$values[, !drawn %in% blocks, drop = FALSE]
  x$map[blocks] <- lapply(x$parameters[blocks], function(v) factor(rep(NA, length(v))))
  parameters <- .opal_draw_parameters(x)
  walk <- if (ncol(values)) .opal_taped_walk(x, context$inputs, values[1L, ]) else
    function(p) .opal_engine(parameters(p), context$inputs, keep_history = TRUE)
  vapply(seq_len(nrow(values)), function(i) {
    of(walk(values[i, ]), parameters(values[i, ]), context$inputs)
  }, numeric(nrow(.opal_state_times(inputs))))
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
  if (is.na(trend$slope)) return("Too few deviations that the\ndata inform for a trend")
  sprintf("Trend %+.2f per 10 years, p %s\nautocorrelation %.2f\nSD %.2f (sigma_r %.2f)", trend$slope,
          if (trend$p < 0.001) "< 0.001" else sprintf("= %.3f", trend$p), trend$autocorrelation,
          trend$sd, trend$sigma_r)
}
