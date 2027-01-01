# Profiles by component of the objective, and by fleet (#301) ----------------------------
#
# opal_profile() keeps for each point the terms of the objective by component, and on the new engine
# what each index, fleet and prior adds to them. plot_opal_profile() shows which of them determine
# the parameter. The idea of both plots is that of r4ss, SSplotProfile() and PinerPlot() (Taylor et
# al. 2021); the code is opal's own.

# The terms ------------------------------------------------------------------------------

# The terms of a fitted point of the new engine at its estimates, weighted as in the objective, from
# one numeric pass: `terms` by component, and `fleets`, a row for each index, fleet or parameter with a
# prior, which add up to their component.
.opal_profile_terms <- function(point) {
  weighed <- .opal_weigh_v7(point)
  priors <- .opal_prior_terms(point$fit$parameters, .opal_object_inputs(point))
  of <- function(d, component = d$component) {
    if (!NROW(d)) return(NULL)
    id <- .opal_key(component, d$target)
    sums <- rowsum(d$nll, id, reorder = FALSE)
    first <- match(rownames(sums), id)
    data.frame(component = rep_len(component, nrow(d))[first], target = as.character(d$target[first]),
               objective = sums[, 1L], row.names = NULL)
  }
  list(terms = unlist(weighed$terms),
       fleets = rbind(of(weighed$index, rep("index", NROW(weighed$index))),
                      of(weighed$compositions), of(priors, rep("prior", NROW(priors)))))
}

# The weighted term of each prior that counts, with its parameter as `target`.
.opal_prior_terms <- function(parameters, inputs) {
  p <- inputs$priors[inputs$priors$use, , drop = FALSE]
  p <- p[p$lambda != 0 & rep(inputs$options$lambda_prior != 0, nrow(p)), , drop = FALSE]
  if (!nrow(p)) return(NULL)
  nll <- vapply(seq_len(nrow(p)), function(i) {
    x <- parameters[[p$parameter[i]]][p$position[i]]
    -inputs$options$lambda_prior * p$lambda[i] *
      .opal_prior_density(p$distribution[i], x, p$par1[i], p$par2[i])
  }, 1)
  data.frame(target = .opal_parameter_of_vector(p$parameter), nll = nll)
}

# The parameter of the configuration that each of the engine's `vectors` has.
.opal_parameter_of_vector <- function(vectors) {
  name <- .opal_parameter_spec$parameter[match(.opal_vector_name(vectors, "0.2.0"),
                                               .opal_parameter_spec$engine)]
  # A vector without a name of its own has the parameter's.
  ifelse(is.na(name), vectors, name)
}

# The lines ------------------------------------------------------------------------------

# The words for the components in the plots.
.opal_component_words <- c(
  recruitment = "Recruitment deviations", initial_recruitment = "Initial deviations",
  prior = "Priors", penalty = "Penalty on catch not taken", index = "Indices",
  length_composition = "Length compositions", weight_composition = "Weight compositions")

# The components that have terms by fleet, index or parameter.
.opal_fleet_components <- c("index", "length_composition", "weight_composition", "prior")

# The terms by fleet of a profile; of one that was stored without them, from its points.
.opal_profile_fleets <- function(x, result) {
  if (!.opal_is_v7(x)) {
    .opal_abort("profile_plot", paste(
      "plot_opal_profile(): type = \"fleets\" is for fits of the new engine, made with",
      "opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this one, of the engine of opal",
      "0.2.0, use type = \"components\"."))
  }
  if ("fleets" %in% names(result)) return(result$fleets)
  do.call(rbind, lapply(which(is.na(result$table$error)), function(i) {
    data.frame(value = result$table$value[i], .opal_profile_terms(result$fits[[i]])$fleets)
  }))
}

# The place in the table of a profile of the point that each row of `d` is of, where `d` has the terms
# of the points that were fitted, one point after the other and as many rows for each.
.opal_profile_point <- function(table, d) {
  fitted <- which(is.na(table$error))
  if (length(fitted)) rep(fitted, each = NROW(d) / length(fitted)) else integer()
}

# The lines by component: `panel`, `line`, `point`, `objective`, and `sum` for the thick line. The
# components of a model with random effects add up to another number than its objective, in which
# the random effects are integrated out: the difference is a line too.
.opal_component_lines <- function(result) {
  d <- result$components
  point <- .opal_profile_point(result$table, d)
  k <- match(d$component, .opal_objective_terms)
  name <- ifelse(is.na(k), d$component, names(.opal_objective_terms)[k])
  fitted <- unique(point)
  line <- function(line, point, objective, sum = FALSE) {
    data.frame(panel = rep("", length(point)), line = line, point = point, objective = objective,
               sum = rep(sum, length(point)))
  }
  total <- result$table$objective[fitted]
  rest <- total - vapply(split(d$objective, factor(point, fitted)), sum, 1)
  rbind(line("Total", fitted, total, sum = TRUE),
        line(unname(.opal_component_words[name]), point, d$objective),
        if (any(abs(rest) > 1e-6 * pmax(1, abs(total)))) {
          line("Integration of random effects", fitted, unname(rest))
        })
}

# The lines by fleet, a panel for each of the components `component`, with the sum of those that have
# several lines. `labels`: the labels of the fleets, by fleet.
.opal_fleet_lines <- function(result, fleets, component, labels, internal) {
  d <- data.frame(fleets, point = .opal_profile_point(result$table, fleets))
  d <- d[d$component %in% component, , drop = FALSE]
  d$line <- ifelse(grepl("composition", d$component) & d$target %in% names(labels),
                   labels[d$target], d$target)
  if (internal) {
    k <- d$component == "prior"
    vector <- .opal_vector_name(.opal_engine_name(d$target[k]))
    d$line[k] <- ifelse(is.na(vector), d$target[k], vector)
  }
  do.call(rbind, lapply(intersect(component, d$component), function(one) {
    p <- d[d$component == one, ]
    out <- data.frame(panel = .opal_component_words[[one]], line = p$line, point = p$point,
                      objective = p$objective, sum = FALSE)
    if (length(unique(p$line)) == 1L) return(out)
    point <- unique(p$point)
    sums <- vapply(split(p$objective, factor(p$point, point)), sum, 1)
    rbind(data.frame(panel = out$panel[1L], line = "Sum", point = point, objective = unname(sums),
                     sum = TRUE), out)
  }))
}

# The fleets' labels by fleet; a label of several fleets with the fleet.
.opal_profile_fleet_labels <- function(x) {
  meta <- .opal_plot_meta(x)
  label <- as.character(meta$fleet_labels %||% meta$fleets)
  label[is.na(label)] <- meta$fleets[is.na(label)]
  several <- label %in% label[duplicated(label)]
  label[several] <- sprintf("%s (%s)", label[several], meta$fleets[several])
  stats::setNames(label, meta$fleets)
}

# Each line as the change from its lowest value, and `left_out`: panel and name of the lines other
# than sums whose largest change is below `min_fraction` of the largest one in their panel.
.opal_profile_changes <- function(lines, min_fraction) {
  id <- .opal_key(lines$panel, lines$line)
  lines$change <- lines$objective - stats::ave(lines$objective, id, FUN = min)
  largest <- stats::ave(lines$change, id, FUN = max)
  of_panel <- stats::ave(lines$change, lines$panel, FUN = max)
  out <- !lines$sum & (largest < min_fraction * of_panel | largest <= 1e-8)
  left_out <- lines[out & !duplicated(id), c("panel", "line")]
  lines <- lines[!out, , drop = FALSE]
  # Nor a sum without a line.
  alone <- lines$sum & nzchar(lines$panel) & !(lines$panel %in% lines$panel[!lines$sum])
  list(lines = lines[!alone, , drop = FALSE], left_out = left_out)
}

# The estimate of the fit `x` for what its profile `result` holds, on the scale of its values.
.opal_profile_at_fit <- function(x, result) {
  parameters <- x$fit$parameters
  if (!.opal_is_v7(x) || !is.null(result$element)) {
    return(as.vector(parameters[[result$parameter]])[result$element])
  }
  ctx <- .opal_names_context_v7(x)
  e <- .opal_fit_elements(x, ctx)
  .opal_table_values(e[match(result$parameter, e$label), ], ctx$dt)$estimate
}

# The plot -------------------------------------------------------------------------------

.opal_plot_profile_lines <- function(x, result, lines, min_fraction, line) {
  changes <- .opal_profile_changes(lines, min_fraction)
  d <- changes$lines
  # A value that was not fitted is a gap in each line.
  gaps <- which(!is.na(result$table$error))
  each <- d[!duplicated(.opal_key(d$panel, d$line)), , drop = FALSE]
  each[c("objective", "change")] <- NA_real_
  for (i in gaps) {
    each$point <- rep(i, nrow(each))
    d <- rbind(d, each)
  }
  d$value <- result$table$value[d$point]
  d$passes <- result$table$passes[d$point]
  d$panel <- factor(d$panel, unique(d$panel))
  thin <- .opal_ordered_lines(unique(d$line[!d$sum]), .opal_profile_fleet_labels(x))
  thick <- unique(d$line[d$sum])
  shown <- c(thick, thin)
  # Two of the first colours are blue, so more than three lines differ in their type too.
  type <- if (length(thin) > 3L) c("solid", "42", "12") else "solid"
  layer <- function(rows, width) {
    ggplot2::geom_line(data = d[rows, ], linewidth = width, na.rm = TRUE)
  }
  panels <- any(nzchar(lines$panel))
  caption <- c("Vertical line: the estimate of the fit.",
               if (panels) "Each panel has its own axis.",
               .opal_left_out_text(changes$left_out, min_fraction))
  plot <- ggplot2::ggplot(d, ggplot2::aes(x = .data$value, y = .data$change, colour = .data$line,
                                          linetype = .data$line)) +
    ggplot2::geom_vline(xintercept = .opal_profile_at_fit(x, result), linetype = "dashed",
                        colour = "grey50") +
    (if (line) list(layer(d$sum, 1.3), layer(!d$sum, 0.6))) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$passes), size = 2, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = c(stats::setNames(rep("black", length(thick)), thick),
                                            .opal_line_colours(thin)), breaks = shown) +
    ggplot2::scale_linetype_manual(
      values = c(stats::setNames(rep("solid", length(thick)), thick),
                 stats::setNames(rep_len(type, length(thin)), thin)), breaks = shown) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 4, `TRUE` = 16)) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_extended(4), labels = scales::label_comma(),
                                guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::labs(x = .opal_profile_axis(result), y = "Change in negative log-likelihood",
                  colour = NULL, linetype = NULL, shape = "Checks pass",
                  caption = paste(strwrap(caption, 100), collapse = "\n")) +
    (if (all(d$passes[is.finite(d$change)])) ggplot2::guides(shape = "none")) +
    .opal_theme()
  if (panels) {
    # Room for the long numbers at the ends of two axes side by side.
    plot <- plot + ggplot2::facet_wrap(~panel, scales = "free_y") +
      ggplot2::theme(panel.spacing.x = ggplot2::unit(2, "lines"))
  }
  plot
}

# `lines` with the fleets among them in the order of the configuration, where the first of them is.
.opal_ordered_lines <- function(lines, labels) {
  k <- which(lines %in% labels)
  lines[k] <- intersect(labels, lines)
  lines
}

# The colours of .opal_label_colours(). Those of many lines are a sequence, from which neighbours take
# distant ones.
.opal_line_colours <- function(lines) {
  colours <- .opal_label_colours(lines)
  n <- length(lines)
  if (n > length(.opal_discrete_colours)) {
    colours[] <- colours[order((seq_len(n) - 1L) %% 4L, seq_len(n))]
  }
  colours
}

# The lines that a plot leaves out, for its caption.
.opal_left_out_text <- function(left_out, min_fraction) {
  if (!nrow(left_out)) return(NULL)
  panels <- split(left_out$line, factor(left_out$panel, unique(left_out$panel)))
  text <- vapply(panels, .opal_enumerate, "", max = 20L)
  by_panel <- any(nzchar(left_out$panel))
  sprintf("Left out, with less than %s%% of the largest change%s: %s.", format(100 * min_fraction),
          if (by_panel) " in their panel" else "",
          paste0(if (by_panel) paste0(tolower(names(text)), " of "), text, collapse = "; "))
}

# The name and unit of what a profile holds.
.opal_profile_axis <- function(result) {
  if (is.null(result$labels)) return(paste0(result$parameter, "[", result$element, "]"))
  paste0(result$labels[1L], if (!is.na(result$unit)) sprintf(" (%s)", result$unit))
}

# The components that `component` asks for of those in `fleets`, by name.
.opal_profile_panels <- function(component, fleets) {
  has <- intersect(.opal_fleet_components, fleets$component)
  if (!length(has)) {
    .opal_abort("profile_plot", paste(
      "plot_opal_profile(): this model has no index, composition or prior that counts, so there is",
      "nothing to show by fleet. Use type = \"components\"."))
  }
  if (is.null(component)) return(has)
  if (!is.character(component) || !length(component) || !all(component %in% .opal_fleet_components)) {
    .opal_abort("profile_plot", sprintf(
      "plot_opal_profile(): `component` must be one or more of %s.",
      .opal_enumerate(sprintf("\"%s\"", .opal_fleet_components))))
  }
  missing <- setdiff(component, has)
  if (length(missing)) {
    .opal_abort("profile_plot", sprintf(
      "plot_opal_profile(): this model has no term of %s. It has %s.",
      .opal_enumerate(sprintf("\"%s\"", missing)), .opal_enumerate(sprintf("\"%s\"", has))))
  }
  component
}

#' Plot an objective profile
#'
#' Shows how the objective changes over a profile: as a whole, by component, or by
#' fleet within each component. The plots by component and by fleet show which data,
#' penalties or priors determine the parameter, and which of them disagree.
#'
#' @details
#' With `type = "total"` the plot has the change of the objective from that of the fit. With the
#' other types each line has the change from its own lowest value, so a line is 0
#' at the value that this component or fleet prefers. All terms include their weights
#' (lambdas), as in the objective. Since each line starts from its own lowest value, the lines do
#' not add up to the thick one by eye; the tables of [opal_profile()] add up.
#'
#' * `"components"`: one line for each component and a thick one for the total. In a
#'   model with random effects the components are those at the estimated random
#'   effects; they do not add up to the objective, in which the random effects are integrated
#'   out. The difference is the line "Integration of random effects".
#' * `"fleets"`: a panel for each component that has parts, with one line for each index, fleet
#'   or, for the priors, parameter, and a thick one for their sum. Each panel has its own
#'   axis: compare the size of the components with `"components"`. The deviations of recruitment and
#'   of the initial ages and the penalty have no parts, so they have no panel.
#'
#' The points are joined by straight lines, which say nothing of the objective between them;
#' `line = FALSE` leaves them out. A value that could not be fitted is a gap in the lines, and a
#' point that did not pass the checks of [opal_profile()] a cross.
#'
#' Plots of this kind are known from Stock Synthesis assessments: the idea is that of
#' `SSplotProfile()` and `PinerPlot()` in the package r4ss (Taylor et al. 2021), and the
#' plot by fleet is often called a Piner plot, after Kevin Piner. Wang et al. (2014) use
#' the profile over recruitment as a diagnostic.
#'
#' @param x An Opal object with a stored profile.
#' @param name Name of the stored profile.
#' @param names `"readable"` or `"internal"` names and values of a profile on the
#'   new engine; by default those that [opal_profile()] was called with.
#' @param type `"total"`, `"components"` or `"fleets"`; see Details. `"fleets"`
#'   needs a fit of the new engine (`opal_setup(engine = "event_walk")`).
#' @param component For `type = "fleets"`, the panels: one or more of `"index"`,
#'   `"length_composition"`, `"weight_composition"` and `"prior"`. By default all that
#'   the model has.
#' @param min_fraction Lines that change by less than this fraction of the largest change in their
#'   panel are left out, and the caption names them. 0 keeps all that change.
#' @param line Whether lines join the points.
#' @return A ggplot. Failed conditional fits are shown as crosses when their
#'   objectives are available; errors remain in the stored table.
#' @references
#' Taylor, I.G., Doering, K.L., Johnson, K.F., Wetzel, C.R. and Stewart, I.J. 2021. Beyond
#' visualizing catch-at-age models: Lessons learned from the r4ss package about software to support
#' stock assessments. Fish. Res. 239: 105924. \doi{10.1016/j.fishres.2021.105924}
#'
#' Wang, S.-P., Maunder, M.N., Piner, K.R., Aires-da-Silva, A. and Lee, H.-H. 2014. Evaluation of
#' virgin recruitment profiling as a diagnostic for selectivity curve structure in integrated stock
#' assessment models. Fish. Res. 158: 158-164. \doi{10.1016/j.fishres.2013.12.009}
#' @examples
#' \dontrun{
#' fit <- opal_profile(fit, "B0", c(3000, 4000, 5000, 6000, 7000))
#' plot_opal_profile(fit)
#' plot_opal_profile(fit, type = "components")
#' plot_opal_profile(fit, type = "fleets", component = "length_composition")
#' }
#' @family assessment sensitivity
#' @export
plot_opal_profile <- function(x, name = "profile", names = NULL,
                              type = c("total", "components", "fleets"), component = NULL,
                              min_fraction = 0.01, line = TRUE) {
  result <- opal_derived(x, name, names)
  type <- match.arg(type)
  if (!is.null(component) && type != "fleets") {
    .opal_abort("profile_plot", "plot_opal_profile(): `component` is for type = \"fleets\".")
  }
  if (!is.numeric(min_fraction) || length(min_fraction) != 1L || is.na(min_fraction) ||
        min_fraction < 0 || min_fraction >= 1) {
    .opal_abort("profile_plot",
                "plot_opal_profile(): `min_fraction` must be one number from 0 to below 1.")
  }
  if (!isTRUE(line) && !isFALSE(line)) {
    .opal_abort("profile_plot", "plot_opal_profile(): `line` must be TRUE or FALSE.")
  }
  nothing <- all(is.na(result$table$objective))
  if (type == "fleets") fleets <- .opal_profile_fleets(x, result)
  if (type != "total" && !nothing) {
    lines <- if (type == "components") .opal_component_lines(result) else {
      .opal_fleet_lines(result, fleets, .opal_profile_panels(component, fleets),
                        .opal_profile_fleet_labels(x), internal = !is.null(result$element))
    }
    return(.opal_plot_profile_lines(x, result, lines, min_fraction, line))
  }
  ggplot2::ggplot(result$table, ggplot2::aes(x = .data$value, y = .data$delta)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    (if (line && !nothing) ggplot2::geom_line(linewidth = 0.6, na.rm = TRUE)) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$passes), size = 2.5) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 4, `TRUE` = 16)) +
    ggplot2::labs(x = .opal_profile_axis(result),
      y = "Change in penalised objective", shape = "Checks pass",
      subtitle = if (!is.null(result$labels) && nothing) "No value could be fitted.") +
    .opal_theme()
}
