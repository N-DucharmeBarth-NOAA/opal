.opal_model_input <- function(data, object = NULL) {
  .opal_refuse_new_objective(data, object)
  if (inherits(data, "opal_fit")) data <- opal_from_fit(data)
  if (inherits(data, "opal_obj")) {
    if (!is.null(object)) stop("Do not supply a separate objective with an opal_obj.", call. = FALSE)
    meta <- .opal_plot_meta(data)
    # Plots show the stored object, as opal_report() does: no catch check (#338).
    data <- .opal_build(data, catch = FALSE)
    return(list(data = .opal_data_of(data), object = opal_rtmb(data, fresh = TRUE), meta = meta))
  }
  if (is.null(object)) stop("Supply an Opal object or both model data and an RTMB objective.", call. = FALSE)
  list(data = data, object = object, meta = NULL)
}

# The plots that work on both engines: a model of the new one is given as the whole object, never
# as its runtime, and not as a stored point of a profile.
.opal_refuse_new_objective <- function(data, object) {
  found <- .opal_find_new_engine(list(data, object))
  for (x in found) .opal_refuse_point(x)
  if (length(.opal_find_new_engine(list(object))) ||
      any(vapply(found, .opal_is_new_runtime, NA))) {
    .opal_abort("plot_runtime", paste(
      "A model of the new engine is drawn from its object alone: give the opal_obj, not its",
      "RTMB objective."))
  }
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

# The count unit as a label: "1000s of fish", or "numbers" for single fish.
.opal_plot_count_label <- function(count_units) {
  if (identical(count_units, "n")) "numbers" else paste(count_units, "of fish")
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
#'   time (the configuration's start year and `dt`) and fleets are named from
#'   the configuration; catch in numbers is labelled with the count unit and
#'   catch in weight with the biomass unit. Objects of opal 0.2.0 (and legacy
#'   fits) plot as before, with the engine's steps as years and numbered fleets.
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
  .opal_refuse_new_objective(data, obj)
  if (.opal_is_v7(data)) {
    .opal_plot_model(data, obj)
    return(.opal_draw_catch(.opal_plot_catch_frame(data, weight_units), plot_resid) +
             facet_wrap(~fishery, scales = "free_y"))
  }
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
  # Catch in numbers is in the model's count unit (1000s of fish by default).
  count_label <- if (is.null(meta)) "numbers" else .opal_plot_count_label(meta$count_units)
  unit_labels <- ifelse(units == 2L, count_label, weight_units)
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

  p <- .opal_draw_catch(df_pred, plot_resid)
  if (!is.null(meta)) return(p + facet_wrap(~fishery, scales = "free_y"))
  p + facet_wrap(season ~ fishery, scales = "free_y")
}

# `df_pred` has a row for each observed catch: `year`, `obs`, `pred`, `resid`, `Type`.
.opal_draw_catch <- function(df_pred, plot_resid) {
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

  p + .opal_theme()
}

# Each panel (index and season) gets one divisor, the mean of its observed
# values over the union of the models' times, applied to the observations and to
# every model's predictions in it, so 1 is the average and the fits stay
# comparable with the observations (the index is multiplicative). Models that
# share the index name are taken to be in the same units. A model whose series
# were mapped onto the index (a 0.2.0 model's quarterly indices) is first put in
# the units of the models before it by the ratio in `unit` (see
# .opal_plot_cpue_panels()).
.opal_plot_relative_cpue <- function(df) {
  unit <- ifelse(is.na(df$unit), 1, df$unit)
  df$value <- df$value / unit
  df$pred <- df$pred / unit
  for (panel in unique(df$panel)) {
    i <- which(df$panel == panel)
    divisor <- mean(df$value[i][df$is_obs[i]], na.rm = TRUE)
    df$value[i] <- df$value[i] / divisor
    df$pred[i] <- df$pred[i] / divisor
  }
  df
}

# The models' `frames` with `is_obs`: whether an observation is to be drawn, which no earlier model has in
# its `cell` (series and step). The one observation of a cell is the same in all models. Several are told
# apart by `when`, the month or the season of the data. Where the models do not say the same of them, each
# is paired with one of equal value, and those left over with each other by their order: a revised value is
# the same observation, and only what one model has more than the other is drawn.
.opal_plot_first_seen <- function(frames) {
  kind <- function(when) unique(sub(" .*", "", when))
  # Which of the observations `new` of a cell are among those that earlier models have, `old`.
  known <- function(new, old) {
    if (nrow(new) == 1L && nrow(old) == 1L) return(TRUE)
    kinds <- kind(c(new$when, old$when))
    if (length(kinds) == 1L && !is.na(kinds)) return(new$when %in% old$when)
    same <- logical(nrow(new))
    left <- old$value
    for (i in seq_along(same)) {
      at <- which(abs(new$value[i] - left) <= 1e-9 * abs(new$value[i]))[1L]
      if (!is.na(at)) {
        same[i] <- TRUE
        left <- left[-at]
      }
    }
    same[utils::head(which(!same), length(left))] <- TRUE
    same
  }
  drawn <- NULL
  for (j in seq_along(frames)) {
    f <- frames[[j]]
    of <- data.frame(cell = f$cell, when = f[["when"]] %||% NA_character_, value = f$value)
    f$is_obs <- !(of$cell %in% drawn$cell)
    for (i in split(which(!f$is_obs), of$cell[!f$is_obs])) {
      f$is_obs[i] <- !known(of[i, ], drawn[drawn$cell == of$cell[i[1L]], ])
    }
    drawn <- rbind(drawn, of[f$is_obs, ])
    frames[[j]] <- f
  }
  frames
}

# Panels of the models of a configured list: one for each index and month of
# the year, over the union of the models' indices and calendar times, so each
# model is drawn where it has values (partly overlapping years are fine, and a
# model without an index has no line in that index's panels), in any order.
# One exception, which says so in a message: a model whose index names all
# differ from the earlier models' and that split the year between them (one
# index for each quarter, as opal_from_legacy() writes a 0.2.0 model) is drawn
# as the first model's series at the same month, or as its only series. The
# observations drawn are the first model's, then those of later models at
# times and series no earlier model has. Models differ in their step lengths
# only by stopping earlier (plot_cpue()).
.opal_plot_cpue_panels <- function(frames, labels, year_start_month) {
  first <- frames[[1]]
  known <- unique(first$series)
  mapped <- list()
  for (j in seq_along(frames)) {
    f <- frames[[j]]
    if (j > 1L && !any(f$series %in% known)) {
      pairs <- unique(data.frame(series = f$series, moy = f$month %% 12L))
      split_year <- length(unique(f$series)) > 1L && !anyDuplicated(pairs$moy) && !anyDuplicated(f$month)
      from <- f$series
      if (split_year && length(known) == 1L) {
        f$series <- known
      } else if (split_year) {
        # The first model's series of each month of the year, when it has one
        # series for each.
        by_month <- unique(data.frame(series = first$series, moy = first$month %% 12L))
        if (!anyDuplicated(by_month$moy) && all(f$month %% 12L %in% by_month$moy)) {
          f$series <- by_month$series[match(f$month %% 12L, by_month$moy)]
        }
      }
      if (!identical(from, f$series)) {
        mapped[[as.character(j)]] <- list(from = unique(from), to = unique(f$series))
      }
    }
    known <- union(known, f$series)
    f$key <- paste(f$series, f$month %% 12L)
    f$cell <- paste(f$series, f$month)
    frames[[j]] <- f
  }
  frames <- .opal_plot_first_seen(frames)
  # Panel labels and order from the first model that has each one.
  all <- do.call(rbind, lapply(frames, function(f) f[c("key", "series", "slot", "month")]))
  all <- all[!duplicated(all$key), , drop = FALSE]
  # A model with one step a year has no season in its strip; when models'
  # years start in different months, the months of the year name the panels.
  annual <- is.na(all$slot)
  multi_start <- annual & stats::ave(all$month, all$series, FUN = function(m) length(unique(m %% 12L))) > 1L
  all$slot[multi_start] <- paste0(month.abb[all$month[multi_start] %% 12L + 1L], "-",
                                   month.abb[(all$month[multi_start] %% 12L + 11L) %% 12L + 1L])
  all$panel <- ifelse(is.na(all$slot), all$series, paste(all$series, all$slot, sep = " | "))
  offset <- (all$month %% 12L - (year_start_month - 1L)) %% 12L
  all$order <- order(order(match(all$series, known), offset))
  frames <- lapply(frames, function(f) {
    k <- match(f$key, all$key)
    f$panel <- all$panel[k]
    f$panel_order <- all$order[k]
    f$unit <- NA_real_
    f[setdiff(names(f), c("key", "cell", "slot"))]
  })
  # A model whose series were mapped may be in other units (0.2.0 scales the
  # index of each quarter): its ratio to the observations already placed in each
  # panel, from all the earlier models, at the times they share. Models that
  # share the index name are assumed to be in the same units and are never
  # rescaled.
  placed <- frames[[1]][c("panel", "month", "value")]
  for (j in seq_along(frames)[-1L]) {
    f <- frames[[j]]
    info <- mapped[[as.character(j)]]
    if (!is.null(info)) {
      ratios <- numeric()
      for (panel in unique(f$panel)) {
        i <- which(f$panel == panel)
        at <- placed[placed$panel == panel, , drop = FALSE]
        # By step: the engines give an observation another time within it.
        shared <- match(f$month[i], at$month)
        ok <- !is.na(shared)
        if (any(ok)) {
          mean_at <- tapply(at$value, at$month, mean)
          ratio <- mean(f$value[i][ok], na.rm = TRUE) / mean(mean_at[as.character(f$month[i][ok])], na.rm = TRUE)
          f$unit[i] <- ratio
          ratios[panel] <- ratio
        }
      }
      n_none <- length(unique(f$panel)) - length(ratios)
      .opal_inform("plot_series_mapped", paste0(sprintf(
        "Model '%s': series %s are drawn as %s, by month of the year, because they split the year between them. If they are different indices, plot the model in a separate call.",
        labels[j], .opal_enumerate(info$from, quote = TRUE), .opal_enumerate(info$to, quote = TRUE)),
        if (length(ratios)) sprintf(" Its observations are on a scale of about %s times those of the earlier models (median over panels); with relative = TRUE they are divided by it.",
                                    format(signif(stats::median(ratios), 3))),
        if (n_none > 0L) sprintf(" In %s it shares no times with the earlier models, so its units are assumed to be equal there.",
                                 if (!length(ratios)) "all panels" else paste(n_none, "of its panels"))))
      frames[[j]] <- f
    }
    value <- f$value / ifelse(is.na(f$unit), 1, f$unit)
    placed <- rbind(placed, data.frame(panel = f$panel, month = f$month, value = value))
  }
  frames
}

#' Plot CPUE
#'
#' Plot observed and predicted CPUE by season and fishery.
#'
#' @details The points are the observations, with their 95% interval: 1.96 standard
#'   deviations of the log on either side, with the likelihood weight of the index (see
#'   [get_index_fit()]). An index with an extra standard deviation has two bars: the thick
#'   one is from the standard deviation given with the data alone, the thin one has the extra
#'   one too. Open points have a weight of 0 and are not fitted. The line is what the model expects; [get_index_fit()]
#'   gives these numbers for a model of the new engine.
#'
#'   For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`) and the panels are named
#'   from the configuration's indices and seasons. Objects of opal 0.2.0 (and
#'   legacy fits) plot as before, with the engine's steps as years and numbered
#'   panels.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list; or a list
#'   of `opal_obj`s or fits to compare (with `labels`), also of both engines.
#' @param object Optional for Opal objects, and refused with one of the new engine. The AD object created using \code{MakeADFun}.
#' @param labels Optional labels for several models, when `data` is a list of
#'   Opal objects. Panels are one for each index and month of the year over the
#'   union of the models' indices and calendar times, so a model is drawn where
#'   it has values (partly overlapping years, or an index that only some models
#'   have, are fine, in any order); models of different step lengths stop with
#'   an error. A model whose index names all differ and that split the year
#'   (one index for each quarter, as a 0.2.0 model is imported) is drawn as the
#'   first model's series by month of the year, with a message; the first
#'   model's names are kept, so put the model whose names you want first. The
#'   observations are drawn once, from the first model that has them, and
#'   each model's predicted line has its own colour (mapped by label). The
#'   default is `"Predicted"` for one model.
#' @param relative Show each series (index and season) relative to its mean:
#'   one divisor for each panel, the mean of its observed values over the union
#'   of the models' times, divides the observations and every model's
#'   predictions in it, so 1 is the average. Models that share the index name
#'   are taken to be in the same units and are never rescaled (a sensitivity run
#'   with a revised index keeps its level). A model whose series were mapped onto
#'   the index (a 0.2.0 model's quarterly indices) is put in the units of the
#'   models before it by the ratio of the observations at the times they share,
#'   and the message says so. The default is `TRUE` for several models and
#'   `FALSE` for one, in the data's units.
#' @param colours Optional named vector of colours, labels to colours. The
#'   default maps the brand palette to the labels by position; give `colours`
#'   to keep each model's colour when plotting a subset of the models. Pass the
#'   same vector to [plot_biomass_spawning()], [plot_recruitment()] and
#'   [plot_cpue()].
#' @param scales The scales of the panels, as in [ggplot2::facet_wrap()]:
#'   `"fixed"`, `"free_y"`, `"free_x"` or `"free"`. By default each index has a
#'   scale of its own, which its seasons share, so that a small one is not a
#'   flat line beside a large one; with `relative = TRUE` all panels share one.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @import dplyr
#' @importFrom scales pretty_breaks
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' plot_cpue(assessment)
#' plot_cpue(assessment, scales = "fixed")
#' @export
#'
plot_cpue <- function(data, object = NULL, labels = NULL, relative = NULL, colours = NULL,
                      scales = NULL) {
  .opal_refuse_new_objective(data, object)
  multi <- .opal_plot_is_model_list(data)
  data_list <- if (multi) data else list(data)
  inputs <- lapply(data_list, function(d) {
    .opal_plot_cpue_input(d, if (multi) NULL else object)
  })
  labels <- if (is.null(labels) && !multi) "Predicted" else .opal_plot_labels(labels, length(inputs))
  if (is.null(relative)) relative <- length(inputs) > 1L
  if (!is.logical(relative) || length(relative) != 1L || is.na(relative)) {
    stop("`relative` must be TRUE, FALSE or NULL.", call. = FALSE)
  }
  if (!is.null(scales) && !(is.character(scales) && length(scales) == 1L &&
                            scales %in% c("fixed", "free", "free_x", "free_y"))) {
    stop("`scales` must be \"fixed\", \"free\", \"free_x\", \"free_y\" or NULL.", call. = FALSE)
  }
  if ("Observed" %in% labels) {
    stop("`labels` must not contain \"Observed\": it names the observations.", call. = FALSE)
  }
  metas <- lapply(inputs, `[[`, "meta")
  .opal_plot_check_kinds(metas)
  # No CPUE to draw: no index rows, or none used in the likelihood.
  for (j in seq_along(inputs)) {
    if (is.null(inputs[[j]]$frame)) {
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
  frames <- lapply(seq_along(inputs), function(j) cbind(inputs[[j]]$frame, Model = labels[j]))
  if (is.null(metas[[1]])) {
    # 0.2.0 models: the engine's numbers name the panels, which the first model's
    # observations define.
    # The panels are the union of the models' panels, in the first model's
    # order and then each later model's own: a model without a panel has no
    # line in it.
    ordered <- unlist(lapply(frames, function(f) unique(f$panel[order(f$panel_order)])))
    levels_all <- unique(ordered)
    # Observations: the first model's, then a later model's at panels and times
    # no earlier model has, as for configured models.
    frames <- .opal_plot_first_seen(lapply(frames, function(f) {
      f$unit <- NA_real_
      f$series <- f$index
      f$panel_order <- match(f$panel, levels_all)
      f$cell <- paste(f$panel, f$time)
      f
    }))
  } else {
    frames <- .opal_plot_cpue_panels(frames, labels, metas[[1]]$year_start_month)
  }
  # Models of two engines have some columns of their own.
  shared <- Reduce(intersect, lapply(frames, names))
  df <- do.call(rbind, lapply(frames, function(f) f[shared]))
  # On the scale of a larger one a small index would be a flat line.
  by_index <- is.null(scales) && !relative && length(unique(df$series)) > 1L
  if (is.null(scales)) scales <- if (by_index) "free_y" else "fixed"
  if (relative) df <- .opal_plot_relative_cpue(df)
  df$unit <- NULL
  obs <- df[df$is_obs, , drop = FALSE]
  levels <- unique(df$panel[order(df$panel_order)])
  df$panel <- factor(df$panel, levels = levels)
  obs$panel <- factor(obs$panel, levels = levels)
  df <- df[order(df$Model, df$panel, df$time), , drop = FALSE]
  df$Model <- factor(df$Model, levels = labels)
  obs <- obs[order(obs$panel, obs$time), , drop = FALSE]
  observed <- "Observed"

  # A line needs two times.
  alone <- stats::ave(df$time, df$Model, df$panel, FUN = function(t) length(unique(t))) == 1
  # The bar of the data alone, where an extra SD makes another one.
  extra <- obs[obs$sigma > obs$given * (1 + 1e-9), , drop = FALSE]
  reach <- stats::qnorm(0.975)

  p <- ggplot(df, aes(x = .data$time, y = .data$value)) +
    geom_linerange(data = obs, aes(
      ymin = exp(log(.data$value) - reach * .data$sigma),
      ymax = exp(log(.data$value) + reach * .data$sigma),
      colour = observed
    )) +
    (if (nrow(extra)) geom_linerange(data = extra, aes(
      ymin = exp(log(.data$value) - reach * .data$given),
      ymax = exp(log(.data$value) + reach * .data$given),
      colour = observed
    ), linewidth = 1.3, show.legend = FALSE)) +
    # On the bars, where an open point could not be seen under them.
    geom_point(data = obs, aes(colour = observed, shape = .data$lambda != 0), fill = "white") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
    geom_line(aes(y = .data$pred, colour = .data$Model, linewidth = .data$Model,
                  group = interaction(.data$Model, .data$panel)), data = df[!alone, , drop = FALSE]) +
    .opal_scale_linewidth_labels(labels) +
    .opal_scale_colour_labels(labels, extra = c(Observed = .opal_colours[["truth"]]), colours = colours) +
    labs(x = "Year", y = if (relative) "CPUE (relative to series mean)" else "CPUE", colour = "Model",
         caption = paste0("Points: observed, with the\n95% interval of their likelihood",
                          if (nrow(extra)) paste0(
                            ".\nThick bar: the standard deviation given with the data;\n",
                            "thin bar: with the extra one of the index too"),
                          if (any(obs$lambda == 0)) ".\nOpen points: not fitted (weight 0)")) +
    scale_x_continuous(breaks = pretty_breaks(), guide = guide_axis(check.overlap = TRUE)) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_theme() +
    # Below the panels, which need the width when there are many.
    theme(legend.position = "bottom")
  if (any(alone)) {
    p <- p + geom_point(aes(y = .data$pred, colour = .data$Model), data = df[alone, , drop = FALSE],
                        shape = 95, size = 6, show.legend = all(alone))
  }
  # The key of the observations is open where all of them are.
  if (all(obs$lambda == 0)) {
    p <- p + guides(colour = guide_legend(override.aes = list(shape = 21)))
  }
  if (by_index) p <- p + .opal_plot_index_limits(df)
  p + facet_wrap(~panel, scales = scales)
}

# An invisible point in each panel at the top of its index, so that the seasons of an index
# keep one scale when each panel has its own.
# Only the bars that are drawn count, `is_obs`, and every line.
.opal_plot_index_limits <- function(df) {
  bar <- ifelse(df$is_obs, exp(log(df$value) + stats::qnorm(0.975) * df$sigma), NA)
  top <- pmax(bar, df$pred, na.rm = TRUE)
  df$top <- stats::ave(top, df$series, FUN = function(v) max(v, na.rm = TRUE))
  geom_blank(aes(x = .data$time, y = .data$top),
             data = df[!duplicated(df$panel), , drop = FALSE], inherit.aes = FALSE)
}

# A model of either engine for plot_cpue(): its `meta`, and the `frame` of its index
# observations, with the `time` and `value` of each, the prediction `pred`, the SD `sigma` of
# the log, and what its panel is named by; `frame` is NULL for a model without any.
.opal_plot_cpue_input <- function(data, object) {
  if (inherits(data, "opal_obj") && .opal_is_v7(data)) {
    if (!is.null(object)) {
      stop("Do not supply a separate objective with an opal_obj.", call. = FALSE)
    }
    fit <- get_index_fit(data)
    meta <- .opal_plot_meta(data)
    cfg <- data[["config"]]
    frame <- if (nrow(fit)) data.frame(
      index = match(fit$index, unique(fit$index)), ts = fit$step, year = fit$year,
      value = fit$observed, se = fit$sd_log, time = fit$t, pred = fit$expected,
      month = cfg$data$indices[["month"]][fit$row],
      season = cfg$data$indices[["season"]][fit$row], sigma = fit$sd_log_total, given = .opal_index_sd(fit$sd_log, fit$lambda),
      lambda = fit$lambda)
    return(list(meta = meta, frame = .opal_plot_cpue_slots(frame, fit$index, meta)))
  }
  input <- .opal_model_input(data, object)
  data <- input$data
  meta <- input$meta
  cpue <- data$cpue_data
  if (!is.data.frame(cpue) || !nrow(cpue) || isTRUE(data$cpue_switch == 0)) {
    return(list(meta = meta))
  }
  report <- .opal_plot_report(input$object)
  if (is.null(meta)) {
    if (!("index" %in% names(cpue))) cpue$index <- 1L
    if (!("year" %in% names(cpue))) cpue$year <- data$first_yr + (cpue$ts - 1L) %/% data$n_season
    if (!("season" %in% names(cpue))) cpue$season <- (cpue$ts - 1L) %% data$n_season + 1L
    cpue$time <- cpue$year
    cpue$panel <- paste(cpue$season, cpue$fishery, cpue$index, sep = " / ")
    cpue$panel_order <- order(order(cpue$season, cpue$fishery, cpue$index))
  } else {
    cpue$time <- meta$calendar$t_start[cpue$ts]
    # One panel for each index and season, whatever its catchability versions
    # (several engine indices of one index share it).
    cpue <- .opal_plot_cpue_slots(cpue, meta$index_names[cpue$index], meta)
  }
  cpue$pred <- report$cpue_pred
  cpue$lambda <- get_lambdas(data)$cpue[if ("index" %in% names(cpue)) cpue$index else 1L]
  cpue$sigma <- .opal_index_sd(report$cpue_sigma, cpue$lambda)
  # By the whole name: `$` would take `season` of a data list without `se`.
  cpue$given <- if (is.null(cpue[["se"]])) cpue$sigma else .opal_index_sd(cpue[["se"]], cpue$lambda)
  list(meta = meta, frame = as.data.frame(cpue))
}

# `frame`, with the steps `ts`, and what .opal_plot_cpue_panels() makes its panels from: the
# `series`, the season of the step, and the month in which the step begins.
.opal_plot_cpue_slots <- function(frame, series, meta) {
  if (is.null(frame)) return(NULL)
  frame$series <- series
  frame$slot <- if (meta$per_year > 1L) meta$slots[meta$calendar$step_in_year[frame$ts]] else
    NA_character_
  # When in the step the data say that it was, before the month of the step takes its place.
  month <- frame[["month"]] %||% NA
  season <- frame[["season"]] %||% NA
  frame$when <- ifelse(!is.na(month), paste("month", month),
                       ifelse(!is.na(season), paste("season", season), NA_character_))
  frame$season <- NULL
  frame$month <- as.integer(round(meta$calendar$t_start[frame$ts] * 12))
  frame
}

#' Plot spawning biomass
#'
#' Plot spawning biomass or relative spawning biomass by year for one or more
#' model runs.
#'
#' @details For a model built with [opal_setup()] the time axis is calendar
#'   time (the configuration's start year and `dt`). Objects of opal 0.2.0 (and
#'   legacy fits) plot as before, with the engine's steps as years.
#'
#'   A fit of the new engine has a band, the 95% interval, that of a lognormal distribution. A fit that
#'   does not have the standard errors stored gets them for the plot, which can take some seconds at each call
#'   in a large model; `x <- opal_update(x, outputs = x$config$outputs)` stores them.
#'
#' @param data_list An Opal object, list of Opal objects, or list of model data lists.
#' @param object_list Omit for Opal objects. For legacy calls, a list of RTMB objectives.
#' @param relative Logical; plot spawning biomass relative to unfished biomass.
#' @param labels Optional labels for the model runs. Colours are mapped by label, so the same `labels` give a model the same colour in [plot_recruitment()] and [plot_cpue()].
#' @param colours Optional named vector of colours, labels to colours (see
#'   [plot_cpue()]), to keep each model's colour when plotting a subset.
#' @param units Label for absolute spawning output. Fecundity-based spawning
#'   output is not necessarily biomass; defaults to `"model units"`, or, for
#'   configured models that share one, the biomass unit of their mass and count
#'   units (e.g. `"t"`).
#' @param scale Positive divisor for absolute spawning output, default one.
#' @param source For models of the new engine: `"fit"`, or `"mcmc"` for the median of the draws
#'   of [opal_mcmc()] with their central 95%.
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
                                  colours = NULL, source = "fit") {
  .opal_refuse_new_objective(data_list, object_list)
  source <- .opal_plot_source(source)
  if (length(scale) != 1L || !is.finite(scale) || scale <= 0) {
    stop("`scale` must be a positive finite scalar.", call. = FALSE)
  }
  if (inherits(data_list, c("opal_obj", "opal_fit"))) data_list <- list(data_list)
  if (!length(data_list)) stop("Supply at least one model.", call. = FALSE)
  if (is.null(object_list)) {
    models <- lapply(data_list, .opal_plot_model)
    .opal_plot_check_kinds(lapply(models, `[[`, "meta"))
  } else {
    if (length(data_list) != length(object_list)) stop("Data and objective lists must have equal lengths.")
    models <- Map(function(data, object) list(new = FALSE, data = data, object = object),
                  data_list, object_list)
  }
  metas <- lapply(models, `[[`, "meta")

  n_model <- length(models)
  labels <- .opal_plot_labels(labels, n_model)

  df <- do.call(rbind, lapply(seq_len(n_model), function(j) {
    cbind(Model = labels[j], .opal_plot_spawning_frame(models[[j]], relative, source))
  }))
  df$Model <- factor(df$Model, levels = labels)

  if (relative) {
    ylab <- "Spawning output / B0"
  } else {
    df[c("value", "low", "high")] <- df[c("value", "low", "high")] / scale
    # Configured models share a biomass unit (mass x count units), when it is
    # the same for all of them; otherwise, and for 0.2.0 models, "model units".
    if (missing(units) && !any(vapply(metas, is.null, logical(1)))) {
      # NA where spawning output is a number of eggs, say.
      names <- unique(vapply(metas, function(m) as.character(m$spawning_unit), ""))
      if (length(names) == 1L && !is.na(names)) units <- names
    }
    ylab <- paste0("Spawning output (", units,
                   if (scale != 1) paste0(" / ", format(scale, scientific = FALSE)), ")")
  }

  p <- ggplot(df, aes(
    x = .data$year,
    y = .data$value,
    color = .data$Model,
    linewidth = .data$Model
  )) +
    .opal_plot_band(df, labels, colours) +
    geom_line() +
    .opal_scale_linewidth_labels(labels) +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_scale_colour_labels(labels, colours = colours) +
    labs(x = "Year", y = ylab) +
    .opal_plot_band_caption(df, labels) +
    .opal_theme()

  if (n_model == 1) p <- p + theme(legend.position = "none")
  p
}

#' Plot initial numbers
#'
#' Plot initial population numbers by age.
#'
#' @details Numbers are shown in millions of fish; a configured model's count
#'   units (`count_units`, `"1000s"` by default) are converted. Age is in years
#'   for a model built with [opal_setup()], in the engine's age classes for the
#'   others.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list.
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_initial_numbers <- function(data, object = NULL) {
  .opal_refuse_new_objective(data, object)
  input <- .opal_plot_model(data, object)
  if (input$new) {
    d <- get_numbers(data)
    d <- d[d$step == d$step[1L], , drop = FALSE]
    initial_numbers <- data.frame(age = d$age, value = d$value * input$meta$count_factor / 1e6,
                                  partition = d$partition)
    return(.opal_draw_initial_numbers(initial_numbers, "Age (years)") +
             .opal_plot_by_partition(initial_numbers))
  }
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
  .opal_draw_initial_numbers(initial_numbers, if (is.null(input$meta)) "Age" else "Age (years)")
}

.opal_draw_initial_numbers <- function(initial_numbers, xlab) {
  ggplot(initial_numbers, aes(x = .data$age, y = .data$value)) +
    geom_line(linetype = "dashed") +
    labs(x = xlab, y = "Initial numbers (millions)") +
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
#'   time (the configuration's start year and `dt`) and age is in years. Objects
#'   of opal 0.2.0 (and legacy fits) plot as before, with the engine's steps as
#'   years and age classes.
#'
#'   The ridges of each panel have a scale of their own; its strip has the largest harvest rate in it.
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
  .opal_refuse_new_objective(data, object)
  input <- .opal_plot_model(data, object)
  if (input$new) {
    df <- .opal_plot_hrate_frame(data)
    if (!is.null(years)) df <- df[floor(df$year + 1e-9) %in% years, , drop = FALSE]
    return(.opal_draw_hrate(.opal_plot_largest_rate(df, "partition"), "Age (years)", ...))
  }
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

  if (!nrow(df)) .opal_plot_no_catch()
  df <- .opal_plot_largest_rate(df, if (is.null(meta)) "season")
  .opal_draw_hrate(df, if (is.null(meta)) "Age" else "Age (years)", ...)
}

.opal_draw_hrate <- function(df, xlab, ...) {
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
    labs(x = xlab, y = "Year") +
    facet_wrap(~panel) +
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
#'   time (the configuration's start year and `dt`). Objects of opal 0.2.0 (and
#'   legacy fits) plot as before, with the engine's steps as years.
#'
#'   The dotted line is the recruitment of the unfished stock, for `source = "fit"`. A model of
#'   the new engine has the 95% interval as a band, as in [plot_biomass_spawning()], when
#'   the quantity `"recruitment"` is reported (`adreport`) in its table `outputs`, which it is not by default.
#'
#' @param data An `opal_obj`, legacy `opal_fit`, or model data list; or a list
#'   of `opal_obj`s or fits to compare (with `labels`).
#' @param object Optional for Opal objects. The AD object created using \code{MakeADFun}.
#' @param labels Optional labels for several models, when `data` is a list of
#'   Opal objects. Colours are mapped by label, so the same `labels` give a
#'   model the same colour as in [plot_biomass_spawning()].
#' @param colours Optional named vector of colours, labels to colours (see
#'   [plot_cpue()]).
#' @param source For models of the new engine: `"fit"`, or `"mcmc"` for the median of the draws
#'   of [opal_mcmc()] with their central 95%.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_recruitment <- function(data, object = NULL, labels = NULL, colours = NULL, source = "fit") {
  .opal_refuse_new_objective(data, object)
  source <- .opal_plot_source(source)
  if (is.list(data) && !inherits(data, c("opal_obj", "opal_fit")) && !length(data)) {
    stop("Supply at least one model.", call. = FALSE)
  }
  multi <- .opal_plot_is_model_list(data)
  data_list <- if (multi) data else list(data)
  models <- lapply(data_list, function(d) .opal_plot_model(d, if (multi) NULL else object))
  labels <- .opal_plot_labels(labels, length(models))
  .opal_plot_check_kinds(lapply(models, `[[`, "meta"))
  df <- do.call(rbind, lapply(seq_along(models), function(j) {
    cbind(Model = labels[j], .opal_plot_recruitment_frame(models[[j]], source))
  }))
  df$Model <- factor(df$Model, levels = labels)

  p <- ggplot(df, aes(x = .data$year, y = .data$value, colour = .data$Model)) +
    geom_hline(aes(yintercept = .data$R0, colour = .data$Model), linetype = "dotted",
               na.rm = TRUE) +
    .opal_plot_band(df, labels, colours) +
    geom_line(aes(linewidth = .data$Model)) +
    .opal_scale_linewidth_labels(labels) +
    .opal_scale_colour_labels(labels, colours = colours) +
    labs(x = "Year", y = "Recruitment (millions)") +
    .opal_plot_band_caption(df, labels) +
    scale_x_continuous(breaks = pretty_breaks()) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_theme()
  if (length(models) == 1L) p <- p + theme(legend.position = "none")
  p
}
