.opal_model_input <- function(data, object = NULL) {
  if (inherits(data, "opal_fit")) data <- opal_from_fit(data)
  if (inherits(data, "opal_obj")) {
    if (!is.null(object)) stop("Do not supply a separate objective with an opal_obj.", call. = FALSE)
    meta <- .opal_plot_meta(data)
    data <- opal_build(data)
    return(list(data = data$data, object = opal_rtmb(data, fresh = TRUE), meta = meta))
  }
  if (is.null(object)) stop("Supply an Opal object or both model data and an RTMB objective.", call. = FALSE)
  list(data = data, object = object, meta = NULL)
}

# TRUE for a list of Opal objects or legacy fits (several models to draw).
.opal_plot_is_model_list <- function(x) {
  is.list(x) && !inherits(x, c("opal_obj", "opal_fit")) && length(x) > 0L &&
    all(vapply(x, inherits, logical(1), what = c("opal_obj", "opal_fit")))
}

# Labels of n models: given, else 1..n.
.opal_plot_labels <- function(labels, n) {
  if (is.null(labels)) return(as.character(seq_len(n)))
  if (length(labels) != n) stop("`labels` must have one entry for each model.", call. = FALSE)
  if (anyNA(labels) || any(!nzchar(as.character(labels)))) {
    stop("`labels` must not contain missing or empty values.", call. = FALSE)
  }
  if (anyDuplicated(labels)) {
    dup <- unique(labels[duplicated(labels)])
    stop("`labels` must be unique: ", .opal_enumerate(dup, quote = TRUE),
         if (length(dup) == 1L) " is" else " are", " given more than once.", call. = FALSE)
  }
  as.character(labels)
}

# Models of one list share a time axis and names only when all are configured
# or none is.
.opal_plot_check_kinds <- function(metas) {
  null <- vapply(metas, is.null, logical(1))
  if (length(unique(null)) > 1L) {
    .opal_abort("plot_model_mix", paste0(
      "The models are a mix of configured models (from opal_setup()) and opal 0.2.0 models, ",
      "which plot on different time axes. Convert the 0.2.0 models with opal_from_legacy() ",
      "and opal_setup() (see the IO yellowfin article), or plot them in separate calls."))
  }
  invisible(TRUE)
}

# The report at the best point found, for every plot (an unfitted object
# reports its start values; a plain list of functions, as the tests pass, has
# no environment and reports as it is).
.opal_plot_report <- function(object) {
  par <- object$env$last.par.best
  if (is.null(par)) object$report() else object$report(par)
}

# The model's age classes: from min_age (1 when the data omit it) for n_age
# classes; data lists that carry max_age agree.
.opal_plot_age_classes <- function(data) {
  first <- if (is.null(data$min_age)) 1L else data$min_age
  last <- if (is.null(data$max_age)) first + data$n_age - 1L else data$max_age
  first:last
}

#' Plot catch
#'
#' Plot catch by year and fishery.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param obj Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @param plot_resid Logical; plot catch residuals instead of observed and
#'   predicted catch.
#' @param weight_units Label for weight catches, in the input data's units.
#'   Defaults to `data$catch_weight_units`; for a configured model the biomass
#'   unit of its mass and count units (e.g. `"t"`); else `"weight units"`.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @import dplyr
#' @importFrom reshape2 melt
#' @importFrom rlang .data
#' @export
#'
plot_catch <- function(data, obj = NULL, plot_resid = FALSE, weight_units = NULL) {
  input <- .opal_model_input(data, obj)
  data <- input$data
  obj <- input$object
  meta <- input$meta

  yrs <- data$years
  if (is.null(yrs)) {
    yrs <- seq.int(data$first_yr, length.out = data$n_year)
  }
  # A configured model: calendar time of each step, no season panels.
  if (!is.null(meta)) yrs <- .opal_plot_time(meta, data$n_year)
  if (is.null(weight_units)) weight_units <- data$catch_weight_units
  # A configured model's catch is in its biomass unit (mass_units x count_units).
  if (is.null(weight_units) && !is.null(meta)) {
    weight_units <- .opal_biomass_unit_name(meta$mass_units, meta$count_units)
  }
  if (is.null(weight_units)) weight_units <- "weight units"
  units <- data$catch_units_f
  if (is.null(units)) units <- rep(1L, data$n_fishery)
  unit_labels <- ifelse(units == 2L, "numbers", weight_units)
  fisheries <- if (is.null(meta)) {
    paste0("Fishery: ", seq_len(data$n_fishery), " (", unit_labels, ")")
  } else {
    paste0(meta$fleet_labels, " (", unit_labels, ")")
  }

  catch_obs <- data$catch_obs_ysf
  dimnames(catch_obs) <- NULL
  df_obs <- melt(
    catch_obs,
    varnames = c("year_index", "season_index", "fishery_index"),
    value.name = "obs"
  ) %>%
    filter(.data$obs > 0) %>%
    mutate(
      year = yrs[.data$year_index],
      season = paste("Season:", .data$season_index),
      fishery = fisheries[.data$fishery_index],
      Type = "Observed",
      fishery = factor(.data$fishery, levels = fisheries)
    )

  catch_pred <- .opal_plot_report(obj)$catch_pred_ysf
  dimnames(catch_pred) <- NULL
  df_pred <- melt(
    catch_pred,
    varnames = c("year_index", "season_index", "fishery_index"),
    value.name = "pred"
  ) %>%
    mutate(
      year = yrs[.data$year_index],
      season = paste("Season:", .data$season_index),
      fishery = fisheries[.data$fishery_index]
    ) %>%
    right_join(df_obs, by = join_by("year", "season", "fishery")) %>%
    mutate(
      resid = .data$obs - .data$pred,
      fishery = factor(.data$fishery, levels = fisheries)
    )

  message(
    "The maximum absolute catch difference was: ",
    max(abs(df_pred$resid))
  )

  if (plot_resid) {
    p <- ggplot(df_pred, aes(x = .data$year, y = .data$resid)) +
      geom_point(colour = .opal_colours[["coral"]]) +
      labs(x = "Year", y = "Catch difference (panel units)")
  } else {
    p <- ggplot(df_pred, aes(x = .data$year, y = .data$obs)) +
      geom_point(aes(color = .data$Type)) +
      geom_line(aes(y = .data$pred), group = 1, colour = .opal_discrete_colours[1]) +
      scale_colour_manual(values = c(Observed = .opal_colours[["truth"]])) +
      labs(x = "Year", y = "Catch (panel units)", color = NULL) +
      scale_y_continuous(
        limits = c(0, NA),
        expand = expansion(mult = c(0, 0.05))
      )
  }

  p <- p + .opal_theme()
  if (!is.null(meta)) return(p + facet_wrap(~fishery, scales = "free_y"))
  p + facet_wrap(season ~ fishery, scales = "free_y")
}

# The row of the first model's observations that each row of a later model
# belongs to (so it is drawn in the same panel). Configured models match on the
# index name and the calendar month the step starts in (not the step number:
# models may start in other years or months). A model whose index names differ
# (a 0.2.0 model's quarterly fisheries, as in opal_from_legacy()) matches on
# the month alone, only when both models have one series per month. Anything
# that cannot be matched stops with a classed error, so no row is dropped.
.opal_plot_match_series <- function(obs, f, label) {
  unmatched <- function(rows) {
    what <- if (!is.null(f$series)) f$series else f$panel
    .opal_abort("plot_series_unmatched", sprintf(
      "Model '%s' has %d observation%s in series or steps that the first model does not have (%s), so they cannot share its panels. Put the model with the most series first, or plot the models in separate calls.",
      label, length(rows), if (length(rows) == 1L) "" else "s",
      .opal_enumerate(unique(what[rows]), quote = TRUE)))
  }
  if (is.null(f$series)) {
    k <- match(f$panel, obs$panel)
    if (anyNA(k)) unmatched(which(is.na(k)))
    return(k)
  }
  k <- match(paste(f$series, f$month), paste(obs$series, obs$month))
  if (!anyNA(k)) return(k)
  shared <- intersect(unique(f$series), unique(obs$series))
  if (!length(shared) && !anyDuplicated(f$month) && !anyDuplicated(obs$month)) {
    k <- match(f$month, obs$month)
    if (!anyNA(k)) return(k)
  }
  unmatched(which(is.na(k)))
}

#' Plot CPUE
#'
#' Plot observed and predicted CPUE by season and fishery.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list; or a list
#'   of `opal_obj`s or fits to compare (with `labels`).
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @param labels Optional labels for several models, when `data` is a list of
#'   Opal objects: the observations are drawn once, from the first model, and
#'   each model's predicted line has its own colour (mapped by label). The
#'   default is `"Predicted"` for one model.
#' @param relative Show each series (index and season) relative to its own mean,
#'   dividing the observations and each model's predictions by that model's mean
#'   observed value, so 1 is the average. Models fitted to the same index in
#'   other units (0.2.0 scales the index of each quarter) then coincide. The
#'   default is `TRUE` for several models and `FALSE` for one, in the data's
#'   units.
#' @param colours Optional named vector of colours, labels to colours. The
#'   default maps the brand palette to the labels by position; give `colours`
#'   to keep each model's colour when plotting a subset of the models. Pass the
#'   same vector to [plot_biomass_spawning()], [plot_recruitment()] and
#'   [plot_cpue()].
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @import dplyr
#' @importFrom scales pretty_breaks
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' plot_cpue(assessment)
#' @export
#'
plot_cpue <- function(data, object = NULL, labels = NULL, relative = NULL, colours = NULL) {
  multi <- .opal_plot_is_model_list(data)
  data_list <- if (multi) data else list(data)
  inputs <- lapply(data_list, function(d) .opal_model_input(d, if (multi) NULL else object))
  labels <- if (is.null(labels) && !multi) "Predicted" else .opal_plot_labels(labels, length(inputs))
  if (is.null(relative)) relative <- length(inputs) > 1L
  if (!is.logical(relative) || length(relative) != 1L || is.na(relative)) {
    stop("`relative` must be TRUE, FALSE or NULL.", call. = FALSE)
  }
  if ("Observed" %in% labels) {
    stop("`labels` must not contain \"Observed\": it names the observations.", call. = FALSE)
  }
  metas <- lapply(inputs, `[[`, "meta")
  .opal_plot_check_kinds(metas)
  # No CPUE to draw: no index rows, or none used in the likelihood.
  for (j in seq_along(inputs)) {
    d <- inputs[[j]]$data
    if (!is.data.frame(d$cpue_data) || !nrow(d$cpue_data) || isTRUE(d$cpue_switch == 0)) {
      .opal_abort("plot_no_cpue", sprintf(
        "Model %s has no CPUE to plot: it has no index observations, or none of its indices is used in the likelihood (use = FALSE).",
        if (multi) paste0("'", labels[j], "'") else "(the only model)"))
    }
  }
  # Models on a calendar must share its step length.
  if (length(inputs) > 1L && !is.null(metas[[1]])) {
    dts <- vapply(metas, function(m) m$dt, numeric(1))
    off <- which(abs(dts - dts[1]) > 1e-9)
    if (length(off)) {
      .opal_abort("plot_dt_mismatch", sprintf(
        "Model%s %s ha%s a step of %s year%s, not the first model's %s: models with different step lengths cannot share CPUE panels. Plot them in separate calls.",
        if (length(off) > 1L) "s" else "", .opal_enumerate(labels[off], quote = TRUE),
        if (length(off) > 1L) "ve" else "s", .opal_enumerate(format(dts[off])),
        if (length(off) > 1L) "s" else "", format(dts[1])))
    }
  }
  frames <- lapply(seq_along(inputs), function(j) {
    in_j <- inputs[[j]]
    report <- .opal_plot_report(in_j$object)
    cpue <- in_j$data$cpue_data
    if (is.null(metas[[j]])) {
      if (is.null(cpue$index)) cpue$index <- 1L
      if (is.null(cpue$year)) cpue$year <- in_j$data$first_yr + (cpue$ts - 1L) %/% in_j$data$n_season
      if (is.null(cpue$season)) cpue$season <- (cpue$ts - 1L) %% in_j$data$n_season + 1L
      cpue$time <- cpue$year
      cpue$panel <- paste(cpue$season, cpue$fishery, cpue$index, sep = " / ")
      cpue$panel_order <- order(order(cpue$season, cpue$fishery, cpue$index))
    } else {
      meta <- metas[[j]]
      cpue$time <- meta$calendar$t_start[cpue$ts]
      # One panel for each index and season, whatever its catchability versions
      # (several engine indices of one index share it).
      series <- meta$index_names[cpue$index]
      step_in_year <- meta$calendar$step_in_year[cpue$ts]
      cpue$series <- series
      cpue$panel <- if (meta$per_year > 1L) paste(series, meta$slots[step_in_year], sep = " | ") else series
      cpue$month <- as.integer(round(cpue$time * 12))
      cpue$panel_order <- order(order(match(series, unique(meta$index_names)), step_in_year))
    }
    cpue$pred <- report$cpue_pred
    cpue$sigma <- report$cpue_sigma
    cpue$Model <- labels[j]
    as.data.frame(cpue)
  })
  obs <- frames[[1]]
  for (j in seq_along(frames)[-1L]) {
    k <- .opal_plot_match_series(obs, frames[[j]], labels[j])
    frames[[j]]$panel <- obs$panel[k]
    frames[[j]]$panel_order <- obs$panel_order[k]
  }
  # Relative to each model's own mean of the series (index and season): the
  # index is multiplicative, so 1 is the average, and series fitted in other
  # units (0.2.0 scales the index of each quarter) coincide.
  if (relative) {
    frames <- lapply(frames, function(f) {
      m <- stats::ave(f$value, f$panel, FUN = function(v) mean(v, na.rm = TRUE))
      f$value <- f$value / m
      f$pred <- f$pred / m
      f
    })
    obs <- frames[[1]]
  }
  df <- do.call(rbind, lapply(frames, function(f) f[names(frames[[1]])]))
  levels <- unique(obs$panel[order(obs$panel_order)])
  df$panel <- factor(df$panel, levels = levels)
  obs$panel <- factor(obs$panel, levels = levels)
  df <- df[order(df$Model, df$panel, df$time), , drop = FALSE]
  df$Model <- factor(df$Model, levels = labels)
  obs <- obs[order(obs$panel, obs$time), , drop = FALSE]
  observed <- "Observed"

  p <- ggplot(df, aes(x = .data$time, y = .data$value)) +
    geom_point(data = obs, aes(colour = observed)) +
    geom_linerange(data = obs, aes(
      ymin = exp(log(.data$value) - .data$sigma),
      ymax = exp(log(.data$value) + .data$sigma),
      colour = observed
    )) +
    geom_line(aes(y = .data$pred, colour = .data$Model, group = interaction(.data$Model, .data$panel))) +
    .opal_scale_colour_labels(labels, extra = c(Observed = .opal_colours[["truth"]]), colours = colours) +
    labs(x = "Year", y = if (relative) "CPUE (relative to series mean)" else "CPUE", colour = NULL) +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_theme()
  p + facet_wrap(~panel)
}

#' Plot spawning biomass
#'
#' Plot spawning biomass or relative spawning biomass by year for one or more
#' model runs.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data_list An Opal object, list of Opal objects, or list of model data lists.
#' @param object_list Omit for Opal objects. For legacy calls, a list of RTMB objectives.
#' @param relative Logical; plot spawning biomass relative to unfished biomass.
#' @param labels Optional labels for the model runs. Colours are mapped by label, so the same `labels` give a model the same colour in [plot_recruitment()] and [plot_cpue()].
#' @param colours Optional named vector of colours, labels to colours (see
#'   [plot_cpue()]), to keep each model's colour when plotting a subset.
#' @param units Label for absolute spawning output. Fecundity-based spawning
#'   output is not necessarily biomass; defaults to `"model units"`.
#' @param scale Positive divisor for absolute spawning output, default one.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @import dplyr
#' @importFrom scales pretty_breaks
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' plot_biomass_spawning(assessment, relative = FALSE, labels = "Baseline")
#' @export
#'
plot_biomass_spawning <- function(data_list, object_list = NULL, relative = TRUE,
                                  labels = NULL, units = "model units", scale = 1,
                                  colours = NULL) {
  if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("`scale` must be a positive finite scalar.", call. = FALSE)
  }
  if (inherits(data_list, c("opal_obj", "opal_fit"))) data_list <- list(data_list)
  if (!length(data_list)) stop("Supply at least one model.", call. = FALSE)
  metas <- NULL
  if (is.null(object_list)) {
    inputs <- lapply(data_list, .opal_model_input)
    data_list <- lapply(inputs, `[[`, "data")
    object_list <- lapply(inputs, `[[`, "object")
    metas <- lapply(inputs, `[[`, "meta")
    .opal_plot_check_kinds(metas)
  }
  if (is.null(metas)) metas <- vector("list", length(data_list))
  if (length(data_list) != length(object_list)) stop("Data and objective lists must have equal lengths.")

  n_model <- length(data_list)
  labels <- .opal_plot_labels(labels, n_model)

  model_data <- vector("list", n_model)
  for (j in seq_len(n_model)) {
    years <- data_list[[j]]$first_yr:(data_list[[j]]$last_yr + 1)
    if (!is.null(metas[[j]])) years <- .opal_plot_time(metas[[j]], length(years))
    report <- .opal_plot_report(object_list[[j]])
    model_data[[j]] <- data.frame(
      Model = labels[j],
      year = years,
      B0 = report$B0,
      value = report$spawning_biomass_y
    )
  }
  df <- bind_rows(model_data) %>%
    mutate(Model = factor(.data$Model, levels = labels))

  if (relative) {
    df <- df %>% mutate(value = .data$value / .data$B0)
    ylab <- "Relative spawning output"
  } else {
    df <- df %>% mutate(value = .data$value / scale)
    ylab <- paste0("Spawning output (", units,
                   if (scale != 1) paste0(" / ", format(scale, scientific = FALSE)), ")")
  }

  p <- ggplot(df, aes(
    x = .data$year,
    y = .data$value,
    color = .data$Model
  )) +
    geom_line() +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_scale_colour_labels(labels, colours = colours) +
    labs(x = "Year", y = ylab) +
    .opal_theme()

  if (n_model == 1) p <- p + theme(legend.position = "none")
  p
}

#' Plot initial numbers
#'
#' Plot initial population numbers by age.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @details Numbers are shown in millions of fish; a configured model's count
#'   units (`count_units`, `"1000s"` by default) are converted. Age is in years.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_initial_numbers <- function(data, object = NULL) {
  input <- .opal_model_input(data, object)
  data <- input$data
  object <- input$object

  ages <- .opal_plot_age_classes(data)
  # A configured model counts age classes in steps: show age in years.
  if (!is.null(input$meta)) ages <- ages * input$meta$dt
  number_ysa <- .opal_plot_report(object)$number_ysa
  # Millions of fish: a configured model counts in its count units (1000s by
  # default), the others in the data's own units, as before.
  factor <- if (is.null(input$meta)) 1 else input$meta$count_factor
  initial_numbers <- data.frame(age = ages, value = number_ysa[1, 1, ] * factor / 1e6)

  ggplot(initial_numbers, aes(x = .data$age, y = .data$value)) +
    geom_line(linetype = "dashed") +
    labs(x = if (is.null(input$meta)) "Age" else "Age (years)", y = "Initial numbers (millions)") +
    .opal_theme() +
    scale_x_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    )
}

#' Plot harvest rate
#'
#' Plot harvest rate by year, season, and age.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @param years Optional years to show. The default plots every model year from
#'   the first catch year onwards. For a configured model the years are calendar
#'   years, and every step that starts in one of them is shown.
#' @param ... Options passed to \code{geom_density_ridges}.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @import dplyr
#' @importFrom reshape2 melt
#' @importFrom ggridges geom_density_ridges
#' @importFrom scales pretty_breaks
#' @export
#'
plot_hrate <- function(data, object = NULL, years = NULL, ...) {
  input <- .opal_model_input(data, object)
  data <- input$data
  object <- input$object

  model_years <- data$first_yr:data$last_yr
  ages <- .opal_plot_age_classes(data)
  meta <- input$meta
  if (!is.null(meta)) {
    model_years <- .opal_plot_time(meta, length(model_years))
    ages <- ages * meta$dt
  }
  # Only a `years` argument is read as calendar years (every step that starts in
  # one); the default keeps every step, whatever month the model year starts in.
  years_given <- !is.null(years)
  if (!years_given) years <- model_years

  # The first catch year: first_yr_catch counts from first_yr (an imported
  # 0.2.0 model's first_yr is not 1).
  first_catch_time <- if (is.null(meta)) data$first_yr_catch else {
    t <- model_years[data$first_yr_catch - data$first_yr + 1L]
    if (is.na(t)) -Inf else t
  }
  df <- .opal_plot_report(object)$hrate_ysa %>%
    melt() %>%
    mutate(
      year = model_years[.data$Var1],
      season = .data$Var2,
      age = ages[.data$Var3]
    ) %>%
    filter(if (is.null(meta) || !years_given) .data$year %in% years else floor(.data$year + 1e-9) %in% years,
           .data$year >= first_catch_time)

  ggplot(df, aes(
    x = .data$age,
    y = .data$year,
    height = .data$value,
    group = .data$year
  )) +
    geom_density_ridges(
      stat = "identity",
      alpha = 0.75,
      rel_min_height = 0,
      color = NA,
      fill = .opal_discrete_colours[1],
      ...
    ) +
    .opal_theme() +
    {if (is.null(meta)) facet_wrap(season ~ .)} +
    labs(x = if (is.null(meta)) "Age" else "Age (years)", y = "Year") +
    scale_x_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_y_reverse(breaks = pretty_breaks())
}

#' Plot recruitment
#'
#' Plot recruitment by year, for one or several models.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list; or a list
#'   of `opal_obj`s or fits to compare (with `labels`).
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @param labels Optional labels for several models, when `data` is a list of
#'   Opal objects. Colours are mapped by label, so the same `labels` give a
#'   model the same colour as in [plot_biomass_spawning()].
#' @param colours Optional named vector of colours, labels to colours (see
#'   [plot_cpue()]).
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_recruitment <- function(data, object = NULL, labels = NULL, colours = NULL) {
  if (is.list(data) && !inherits(data, c("opal_obj", "opal_fit")) && !length(data)) {
    stop("Supply at least one model.", call. = FALSE)
  }
  multi <- .opal_plot_is_model_list(data)
  data_list <- if (multi) data else list(data)
  inputs <- lapply(data_list, function(d) .opal_model_input(d, if (multi) NULL else object))
  labels <- .opal_plot_labels(labels, length(inputs))
  .opal_plot_check_kinds(lapply(inputs, `[[`, "meta"))

  frames <- lapply(seq_along(inputs), function(j) {
    object <- inputs[[j]]$object
    data <- inputs[[j]]$data
    report <- .opal_plot_report(object)
    years <- data$first_yr:(data$last_yr + 1)
    if (!is.null(inputs[[j]]$meta)) years <- .opal_plot_time(inputs[[j]]$meta, length(years))
    # Millions of fish: a configured model counts in its count units.
    factor <- if (is.null(inputs[[j]]$meta)) 1 else inputs[[j]]$meta$count_factor
    data.frame(Model = labels[j], year = years, value = report$number_ysa[, 1, 1] * factor / 1e6,
               R0 = report$R0 * factor / 1e6)
  })
  df <- do.call(rbind, frames)
  df$Model <- factor(df$Model, levels = labels)

  p <- ggplot(df, aes(x = .data$year, y = .data$value, colour = .data$Model)) +
    geom_hline(aes(yintercept = .data$R0, colour = .data$Model), linetype = "dotted") +
    geom_line() +
    .opal_scale_colour_labels(labels, colours = colours) +
    labs(x = "Year", y = "Recruitment (millions)") +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_theme()
  if (length(inputs) == 1L) p <- p + theme(legend.position = "none")
  p
}
