# What the plots of the stock draw (#311) ---------------------------------------------------
#
# The functions of R/plots.R draw one frame for each model, made here from the tables of a model
# of the new engine (R/stock-tables.R) or from the report of 0.2.0's engine.

# A model of either engine: list(new = TRUE, x, meta), or what .opal_model_input() gives.
.opal_plot_model <- function(data, object = NULL) {
  if (inherits(data, "opal_obj") && .opal_is_v7(data)) {
    if (!is.null(object)) {
      stop("Do not supply a separate objective with an opal_obj.", call. = FALSE)
    }
    return(list(new = TRUE, x = data, meta = .opal_plot_meta(data)))
  }
  c(list(new = FALSE), .opal_model_input(data, object))
}

.opal_plot_source <- function(source) {
  if (!is.character(source) || length(source) != 1L || !source %in% c("fit", "mcmc")) {
    stop("`source` must be \"fit\" or \"mcmc\".", call. = FALSE)
  }
  source
}

.opal_plot_only_new <- function(model, source) {
  if (source == "mcmc" && !model$new) {
    .opal_abort("new_engine_only", paste(
      "`source = \"mcmc\"` needs models of the new engine, made with",
      "opal_obj(opal_setup(cfg, engine = \"event_walk\")). For one of opal 0.2.0 see opal_posterior()."))
  }
}

# A series of a model of the new engine as `year` (time), `value`, `low` and `high`: at the fit,
# with the 95% interval of its standard error, or the median and the 2.5 and 97.5% quantiles of the
# draws. `table` is a function such as get_ssb(). `no_se`: the fit was asked for standard errors and
# has none that is valid.
.opal_plot_series <- function(x, table, quantity, source) {
  d <- table(x, source = source)
  if (!is.null(d$quantity)) d <- d[d$quantity == quantity, , drop = FALSE]
  if (source == "mcmc") {
    # As opal_posterior(): a draw without a value leaves a gap.
    q <- vapply(split(d$value, factor(d$step, unique(d$step))), function(v) {
      if (anyNA(v)) rep(NA_real_, 3L) else
        stats::quantile(v, c(0.5, 0.025, 0.975), names = FALSE)
    }, numeric(3L))
    first <- !duplicated(d$step)
    return(data.frame(year = d$t[first], value = q[1L, ], low = q[2L, ], high = q[3L, ],
                      no_se = FALSE, row.names = NULL))
  }
  out <- data.frame(year = d$t, value = d$value, low = NA_real_, high = NA_real_, no_se = FALSE)
  se <- .opal_plot_se(x, quantity)
  if (is.null(se)) return(out)
  out$no_se <- all(is.na(se))
  # Lognormal: these series are above 0.
  spread <- exp(stats::qnorm(0.975) * se[match(as.character(d$step), names(se))] / out$value)
  out$low <- out$value / spread
  out$high <- out$value * spread
  out
}

# The standard errors of the total of `quantity` by step, by the name of the step: those that the fit
# has, or calculated now, which opal_derived() says. NULL for an object without a fit and for a quantity
# that the table `outputs` does not ask for; one NA where they cannot be calculated.
.opal_plot_se <- function(x, quantity) {
  asked <- x[["config"]]$outputs
  if (is.null(x$fit$opt) || !any(asked$adreport[asked$quantity == quantity])) return(NULL)
  # A plot without a band is better than none.
  d <- tryCatch(opal_derived(x, "outputs"), error = function(e) NULL)
  if (is.null(d)) return(c(none = NA_real_))
  d <- d[d$quantity == quantity & d$partition == "all" & is.na(d$age_lower) & is.na(d$age_upper), ,
         drop = FALSE]
  if (nrow(d)) stats::setNames(d$se, d$step)
}

# The band of `df$low` to `df$high` of each model, where there is one.
.opal_plot_band <- function(df, labels, colours) {
  # Before anything is drawn with them.
  values <- .opal_chosen_colours(labels, colours)
  if (all(is.na(df$low))) return(NULL)
  # A scale for the fill would give a second legend: a layer for each model.
  lapply(labels[labels %in% df$Model[!is.na(df$low)]], function(label) {
    # A time without an interval is a gap.
    geom_ribbon(aes(x = .data$year, ymin = .data$low, ymax = .data$high),
                data = df[df$Model == label, , drop = FALSE], fill = values[[label]], alpha = 0.2,
                inherit.aes = FALSE, na.rm = TRUE)
  })
}

# A caption where a fit has no valid standard error, and so no band, for a reason that the plot would
# not show.
.opal_plot_band_caption <- function(df, labels) {
  bad <- labels %in% df$Model[df$no_se]
  if (!any(bad)) return(NULL)
  labs(caption = paste0("No 95% interval", if (length(labels) > 1L) paste0(" for ", .opal_enumerate(labels[bad], 3L)),
                        ": the fit has no valid\nstandard errors, see opal_check()"))
}

.opal_plot_spawning_frame <- function(input, relative, source) {
  .opal_plot_only_new(input, source)
  if (input$new) {
    return(.opal_plot_series(input$x, get_ssb, if (relative) "static_depletion" else
      "spawning_biomass", source))
  }
  data <- input$data
  years <- data$first_yr:(data$last_yr + 1)
  if (!is.null(input$meta)) years <- .opal_plot_time(input$meta, length(years))
  report <- .opal_plot_report(input$object)
  data.frame(year = years, value = report$spawning_biomass_y / if (relative) report$B0 else 1,
             low = NA_real_, high = NA_real_, no_se = FALSE)
}

# Recruitment in millions of fish, with that of the unfished stock, `R0`.
.opal_plot_recruitment_frame <- function(input, source) {
  .opal_plot_only_new(input, source)
  # A configured model counts in its count units.
  factor <- if (is.null(input$meta)) 1 else input$meta$count_factor
  out <- if (input$new) {
    # One line for a model: the R0 of the draws is a distribution, whose place the band shows.
    R0 <- if (source == "fit") .opal_object_pass(input$x)$R0 else NA_real_
    cbind(.opal_plot_series(input$x, get_recruitment, "recruitment", source), R0 = R0)
  } else {
    data <- input$data
    years <- data$first_yr:(data$last_yr + 1)
    if (!is.null(input$meta)) years <- .opal_plot_time(input$meta, length(years))
    report <- .opal_plot_report(input$object)
    data.frame(year = years, value = report$number_ysa[, 1, 1], low = NA_real_, high = NA_real_,
               no_se = FALSE, R0 = report$R0)
  }
  scaled <- c("value", "low", "high", "R0")
  out[scaled] <- out[scaled] * factor / 1e6
  out
}

# The observed catch above 0 and that of the model, a row for each step and fleet, with the
# `fishery` as its panel is named.
.opal_plot_catch_frame <- function(x, weight_units) {
  meta <- .opal_plot_meta(x)
  r <- x[["engine_inputs"]]$removals
  if (!any(r$catch > 0)) .opal_plot_no_catch()
  pred <- get_catch(x)
  obs <- .opal_table_catch(list(catch = r$catch), NULL, x[["engine_inputs"]], x[["config"]], "step")
  units <- ifelse(r$in_weight[match(pred$fleet, r$fleet)],
                  weight_units %||% .opal_biomass_unit_name(meta$mass_units, meta$count_units),
                  .opal_plot_count_label(meta$count_units))
  label <- paste0(meta$fleet_labels[match(pred$fleet, meta$fleets)], " (", units, ")")
  levels <- unique(label[order(match(pred$fleet, meta$fleets))])
  out <- data.frame(year = pred$t, fishery = factor(label, levels), pred = pred$value,
                    obs = obs$value, Type = "Observed")
  out$resid <- out$obs - out$pred
  out[out$obs > 0, , drop = FALSE]
}

.opal_plot_no_catch <- function() {
  .opal_abort("plot_no_catch", "No fleet takes a catch in this model, so there is none to plot.")
}

# The harvest rate of all fleets together at age: `year` (time), `age`, `value`, `partition`.
.opal_plot_hrate_frame <- function(x) {
  if (!nrow(x[["engine_inputs"]]$removals)) .opal_plot_no_catch()
  f <- get_f(x)
  f <- f[is.na(f$fleet) & f$quantity == "harvest_rate", , drop = FALSE]
  data.frame(year = f$t, age = f$age, value = f$value, partition = f$partition)
}

# Panels with the largest harvest rate in their strips, as the ridges of each have their own scale. `by`
# is a column whose values have a panel each, if there are several.
.opal_plot_largest_rate <- function(df, by = NULL) {
  group <- if (is.null(by) || length(unique(df[[by]])) < 2L) rep("", nrow(df)) else paste0(df[[by]], "\n")
  largest <- stats::ave(df$value, group, FUN = function(v) max(v, na.rm = TRUE))
  text <- paste0(group, "Largest harvest rate ", formatC(largest, digits = 2L, format = "g"))
  df$panel <- factor(text, unique(text[order(match(group, unique(group)))]))
  df
}

# Panels by partition, in a model that has several.
.opal_plot_by_partition <- function(df) {
  if (length(unique(df$partition)) > 1L) facet_wrap(~partition)
}
