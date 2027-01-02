# Style of the observation plots (#256) ----------------------------------------

# The opal brand colours, sampled from the opal logo (opal-documentation,
# assets/opal-sc22-wp.qmd), and the greys used for truth, observations and
# structure.
.opal_colours <- c(
  navy = "#013282", ocean = "#064E8F", midblue = "#066AA7", blue = "#0181C3",
  teal = "#27A7BE", aqua = "#7DD2DB", gold = "#FCCF43", coral = "#D92208",
  truth = "#4D4D4D", obs = "#B3B3B3", struct = "#8C8C8C")

# Brand colours for up to six categories, in an order that keeps neighbours
# apart; more categories use turbo.
.opal_discrete_colours <- unname(.opal_colours[c("teal", "navy", "coral", "midblue", "gold", "aqua")])

# The brand colours for n categories (n up to six); more categories use
# turbo, ggplot2's viridis option "H", in the scales below.
.opal_palette <- function(n) .opal_discrete_colours[seq_len(min(n, length(.opal_discrete_colours)))]

.opal_scale_fill <- function(n, ...) {
  if (n <= length(.opal_discrete_colours)) {
    scale_fill_manual(values = .opal_palette(n), ...)
  } else {
    scale_fill_viridis_d(option = "H", begin = 0.1, end = 0.8, na.value = "gray70", ...)
  }
}

.opal_scale_colour <- function(n, ...) {
  if (n <= length(.opal_discrete_colours)) {
    scale_colour_manual(values = .opal_palette(n), ...)
  } else {
    scale_colour_viridis_d(option = "H", begin = 0.1, end = 0.8, na.value = "gray70", ...)
  }
}

# White panels with a thin black border, dotted grey grid lines, white strips
# and legend keys.
.opal_theme <- function() {
  theme_bw() +
    theme(
      panel.background = element_rect(fill = "white", colour = "black"),
      panel.border = element_blank(),
      panel.grid.major = element_line(colour = "gray70", linetype = "dotted"),
      panel.grid.minor = element_line(colour = "gray70", linetype = "dotted"),
      strip.background = element_rect(fill = "white"),
      legend.key = element_rect(fill = "white", colour = "black"))
}

# Colours mapped by label (#342): a model keeps its colour in every plot that
# is given the same `labels`, whatever the order the models are drawn in. Brand
# colours up to six labels, turbo beyond.
.opal_label_colours <- function(labels) {
  labels <- unique(as.character(labels))
  values <- if (length(labels) <= length(.opal_discrete_colours)) {
    .opal_palette(length(labels))
  } else {
    scales::viridis_pal(option = "H", begin = 0.1, end = 0.8)(length(labels))
  }
  stats::setNames(values, labels)
}

# The scale of the lines drawn for each label. `colours` (optional) is a named
# character vector, label to colour, for plots of a subset of the models;
# `extra` are fixed colours of non-model entries, e.g. c(Observed = "grey20").
.opal_scale_colour_labels <- function(labels, extra = NULL, colours = NULL, ...) {
  all <- c(extra, .opal_chosen_colours(labels, colours))
  scale_colour_manual(values = all, breaks = names(all), ...)
}

# The colour of each label: the user's `colours`, which are checked, or the default.
.opal_chosen_colours <- function(labels, colours = NULL) {
  values <- .opal_label_colours(labels)
  if (!is.null(colours)) {
    if (!is.character(colours) || is.null(names(colours)) || anyNA(names(colours)) ||
        any(!nzchar(names(colours))) || anyDuplicated(names(colours))) {
      stop("`colours` must be a character vector with a unique name for every colour: labels to colours.",
           call. = FALSE)
    }
    if (anyNA(colours) || any(!nzchar(colours))) {
      stop("`colours` must not contain missing or empty colours.", call. = FALSE)
    }
    missing <- setdiff(names(values), names(colours))
    if (length(missing)) {
      stop("`colours` has no colour for: ", paste(missing, collapse = ", "), ".", call. = FALSE)
    }
    values <- colours[names(values)]
  }
  values
}

# Line widths by label, so that lines that overlap stay distinguishable: the
# first model is the widest and drawn first, the last the thinnest and on top.
# One model keeps the default width.
.opal_scale_linewidth_labels <- function(labels) {
  labels <- unique(as.character(labels))
  width <- if (length(labels) == 1L) 0.5 else seq(1.1, 0.4, length.out = length(labels))
  scale_linewidth_manual(values = stats::setNames(width, labels), guide = "none")
}
