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

# The model's age classes: from min_age (1 when the data omit it) for n_age
# classes; data lists that carry max_age agree.
.opal_plot_age_classes <- function(data) {
  first <- if (is.null(data$min_age)) 1L else data$min_age
  last <- if (is.null(data$max_age)) first + data$n_age - 1L else data$max_age
  first:last
}

# Fleet names for the strips: a configured model names them, the others
# number them as before.
.opal_plot_fleets <- function(meta, n_fishery) {
  if (is.null(meta)) paste0("Fishery: ", seq_len(n_fishery)) else meta$fleets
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
#'   Defaults to `data$catch_weight_units`, or `"weight units"` when unspecified.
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
  if (is.null(weight_units)) weight_units <- "weight units"
  units <- data$catch_units_f
  if (is.null(units)) units <- rep(1L, data$n_fishery)
  unit_labels <- ifelse(units == 2L, "numbers", weight_units)
  fisheries <- if (is.null(meta)) {
    paste0("Fishery: ", seq_len(data$n_fishery), " (", unit_labels, ")")
  } else {
    paste0(meta$fleets, " (", unit_labels, ")")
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

  catch_pred <- obj$report()$catch_pred_ysf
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
      geom_point(color = "red") +
      labs(x = "Year", y = "Catch difference (panel units)")
  } else {
    p <- ggplot(df_pred, aes(x = .data$year, y = .data$obs)) +
      geom_point(aes(color = .data$Type)) +
      geom_line(aes(y = .data$pred), group = 1) +
      labs(x = "Year", y = "Catch (panel units)", color = NULL) +
      scale_y_continuous(
        limits = c(0, NA),
        expand = expansion(mult = c(0, 0.05))
      )
  }

  if (!is.null(meta)) return(p + facet_wrap(~fishery, scales = "free_y"))
  p + facet_wrap(season ~ fishery, scales = "free_y")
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
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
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
plot_cpue <- function(data, object = NULL) {
  input <- .opal_model_input(data, object)
  data <- input$data
  object <- input$object
  meta <- input$meta

  report <- object$report(object$env$last.par.best)
  if (!is.null(meta)) return(.opal_plot_cpue_configured(data$cpue_data, report, meta))

  cpue <- data$cpue_data
  if (is.null(cpue$index)) cpue$index <- 1L
  if (is.null(cpue$year)) cpue$year <- data$first_yr + (cpue$ts - 1L) %/% data$n_season
  if (is.null(cpue$season)) cpue$season <- (cpue$ts - 1L) %% data$n_season + 1L
  df <- cpue %>%
    mutate(pred = report$cpue_pred, sigma = report$cpue_sigma)

  ggplot(df, aes(x = .data$year, y = .data$value)) +
    geom_point(aes(color = "Observed")) +
    geom_linerange(aes(
      ymin = exp(log(.data$value) - .data$sigma),
      ymax = exp(log(.data$value) + .data$sigma),
      color = "Observed"
    )) +
    geom_line(aes(y = .data$pred, color = "Predicted")) +
    labs(x = "Year", y = "CPUE", color = NULL) +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    facet_wrap(season ~ fishery + index)
}

# CPUE of a configured model: calendar time, one panel per index and season
# (per index when the model has one step a year), named strips, and the
# predicted line drawn within each panel.
.opal_plot_cpue_configured <- function(cpue, report, meta) {
  cpue$pred <- report$cpue_pred
  cpue$sigma <- report$cpue_sigma
  cpue$time <- meta$calendar$t_start[cpue$ts]
  index <- meta$indices$label[cpue$index]
  if (meta$per_year > 1L) {
    slot <- meta$slots[meta$calendar$step_in_year[cpue$ts]]
    cpue$panel <- paste(index, slot, sep = " | ")
  } else {
    cpue$panel <- index
  }
  levels <- unique(cpue$panel[order(cpue$index, meta$calendar$step_in_year[cpue$ts])])
  cpue$panel <- factor(cpue$panel, levels = levels)
  cpue <- cpue[order(cpue$panel, cpue$time), , drop = FALSE]

  ggplot(cpue, aes(x = .data$time, y = .data$value)) +
    geom_point(aes(color = "Observed")) +
    geom_linerange(aes(
      ymin = exp(log(.data$value) - .data$sigma),
      ymax = exp(log(.data$value) + .data$sigma),
      color = "Observed"
    )) +
    geom_line(aes(y = .data$pred, color = "Predicted", group = .data$panel)) +
    labs(x = "Year", y = "CPUE", color = NULL) +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    facet_wrap(~panel)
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
#' @param labels Optional labels for the model runs.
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
                                  labels = NULL, units = "model units", scale = 1) {
  if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("`scale` must be a positive finite scalar.", call. = FALSE)
  }
  if (inherits(data_list, c("opal_obj", "opal_fit"))) data_list <- list(data_list)
  metas <- NULL
  if (is.null(object_list)) {
    inputs <- lapply(data_list, .opal_model_input)
    data_list <- lapply(inputs, `[[`, "data")
    object_list <- lapply(inputs, `[[`, "object")
    metas <- lapply(inputs, `[[`, "meta")
  }
  if (is.null(metas)) metas <- vector("list", length(data_list))
  if (length(data_list) != length(object_list)) stop("Data and objective lists must have equal lengths.")

  n_model <- length(data_list)
  if (is.null(labels)) labels <- seq_len(n_model)

  model_data <- vector("list", n_model)
  for (j in seq_len(n_model)) {
    years <- data_list[[j]]$first_yr:(data_list[[j]]$last_yr + 1)
    if (!is.null(metas[[j]])) years <- .opal_plot_time(metas[[j]], length(years))
    report <- object_list[[j]]$report()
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
    labs(x = "Year", y = ylab)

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
  number_ysa <- object$report()$number_ysa
  initial_numbers <- data.frame(age = ages, value = number_ysa[1, 1, ])

  ggplot(initial_numbers, aes(x = .data$age, y = .data$value / 1e6)) +
    geom_line(linetype = "dashed") +
    labs(x = if (is.null(input$meta)) "Age" else "Age (years)", y = "Initial numbers (millions)") +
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
#'   the first catch year onwards.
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
  if (is.null(years)) years <- model_years

  df <- object$report()$hrate_ysa %>%
    melt() %>%
    mutate(
      year = model_years[.data$Var1],
      season = .data$Var2,
      age = ages[.data$Var3]
    ) %>%
    filter(.data$year %in% years,
           .data$year >= if (is.null(meta)) data$first_yr_catch else model_years[data$first_yr_catch])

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
      ...
    ) +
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
#' Plot recruitment by year.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`), and fleets and indices are
#'   named from the configuration. Objects of opal 0.2.0 (and legacy fits) plot
#'   as before, with the engine's steps as years and numbered fleets.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_recruitment <- function(data, object = NULL) {
  input <- .opal_model_input(data, object)
  data <- input$data
  object <- input$object

  report <- object$report(object$env$last.par.best)
  years <- data$first_yr:(data$last_yr + 1)
  if (!is.null(input$meta)) years <- .opal_plot_time(input$meta, length(years))
  recruitment <- data.frame(year = years, value = report$number_ysa[, 1, 1])

  ggplot(recruitment, aes(x = .data$year, y = .data$value / 1e6)) +
    geom_hline(yintercept = report$R0 / 1e6, linetype = "dashed") +
    geom_line(linetype = "dashed") +
    labs(x = "Year", y = "Recruitment (millions)") +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    )
}
