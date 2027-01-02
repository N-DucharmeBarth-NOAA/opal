.opal_store_derived <- function(x, name, result, scope, settings) {
  if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name)) stop("Supply one result name.")
  record <- list(result = result, scope = scope, identity = .opal_check_identity(x, scope),
                 settings = settings, version = 1L)
  record$payload_id <- .opal_obj_hash(record)
  x$derived[[name]] <- record
  .opal_obj_seal(x)
}

#' Retrieve a stored assessment analysis
#' @param x An `opal_obj`.
#' @param name Name of the analysis under `x$derived`.
#' @param names For a profile or a posterior on the new engine: `"readable"` names
#'   with values in the unit of [opal_estimates()], or `"internal"` ones with values
#'   on the scale of the engine. By default those that [opal_profile()] was called
#'   with, and readable ones for a posterior; both are stored.
#' @return The stored result after checking source identity and integrity. When
#'   `name` is `"outputs"` and a fit of the new engine has none, they are
#'   calculated, with a message that says how to keep them in the object (see
#'   [opal_update()]). The
#'   fits of a profile are whole objects; those under `x$derived` are stored
#'   without the configuration on the new engine. [opal_profile()] says what the tables of a
#'   profile are.
#' @examples
#' \donttest{
#' # A short profile of the new engine, its terms side by side, and which of them matter.
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1, dt = 1), inputs$parameters,
#'                         inputs$map)
#' fit <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")))
#' fit <- opal_profile(fit, "B0", c(4000, 4500, 5000))
#' result <- opal_derived(fit, "profile")
#' result$table[c("value", "objective", "delta", "passes")]
#' round(xtabs(objective ~ value + component, result$components), 1)
#' round(xtabs(objective ~ value + target, result$fleets,
#'             subset = component == "length_composition"), 1)
#' plot_opal_profile(fit, type = "components")
#' }
#' @family assessment workflow
#' @export
opal_derived <- function(x, name, names = NULL) {
  validate_opal_obj(x, results = TRUE)
  if (!is.null(names)) names <- .opal_names_choice("opal_derived", x, names)
  if (identical(name, "outputs") && .opal_is_v7(x) && is.null(x$derived[[name]])) {
    x <- .opal_outputs_now(x)
  }
  record <- x$derived[[name]]
  if (is.null(record)) stop("No stored analysis named '", name, "'.", call. = FALSE)
  other_table <- identical(name, "outputs") && .opal_is_v7(x) &&
    !identical(record$settings$outputs_id, .opal_outputs_id(x[["config"]]))
  if (other_table || is.null(record$scope) || !identical(record$identity, .opal_check_identity(x, record$scope)) ||
      !.opal_obj_hash_matches(record$payload_id, record[setdiff(names(record), "payload_id")])) {
    stop("Stored analysis is stale or has been modified; recompute it.", call. = FALSE)
  }
  .opal_check_posterior_outputs(x, name, record)
  result <- record$result
  if (.opal_is_v7(x) && "quantities" %in% names(record$settings)) {
    return(.opal_posterior_shown(result, names))
  }
  if (!is.null(names) && !(is.list(result) && "reference_objective" %in% names(result))) {
    .opal_abort("names_argument", sprintf(paste(
      "opal_derived(): `names` is for a profile or a posterior of the new engine, which '%s' is",
      "not. Leave it out."), name))
  }
  .opal_points(.opal_profile_shown(result, names), .opal_point_whole, x = x)
}

# Stops when `record`, a summary of draws on the new engine, was made with another table of outputs
# than `x` has now, or does not say with which: a version of opal did not store that.
.opal_check_posterior_outputs <- function(x, name, record) {
  # Only opal_posterior() stores `quantities`.
  if (!.opal_is_v7(x) || !"quantities" %in% names(record$settings)) return(invisible())
  if (identical(record$settings$outputs_id, .opal_outputs_id(x[["config"]]))) return(invisible())
  .opal_abort("posterior_outputs", sprintf(paste(
    "opal_derived(): '%s' summarises the draws for another table of outputs than the model has now,",
    "or does not say for which. Make it again: x <- opal_posterior(x%s), with the other arguments",
    "that you gave."), name,
    if (name == "posterior") "" else sprintf(", name = \"%s\"", name)))
}

#' Summarise posterior parameters and derived model quantities
#'
#' Evaluates each selected joint draw using its own biological inputs and
#' reports. Summaries are stored in the portable assessment object.
#' @param x An `opal_obj` with posterior draws.
#' @param quantities Numeric report names to summarise. By default the spawning
#'   biomass and both depletions: `"spawning_biomass_y"`, `"static_depletion_y"`
#'   and `"dynamic_depletion_y"`. For an object set up with
#'   `opal_setup(engine = "event_walk")` they are names in the column `quantity`
#'   of its table of outputs, `x$config$outputs`, by default those of the rows
#'   that a fit reports: spawning biomass, the unfished one, and both depletions.
#' @param probs Distinct, increasing quantile probabilities between zero and one.
#' @param draws Optional retained draw indices, in iteration-within-chain order.
#' @param name Name of the stored result.
#' @return An updated object. [opal_derived()] returns long-form `parameters`
#'   and `reports` summaries, report dimensions, draw identifiers, and the
#'   source MCMC validation status. Element indices follow R's column order.
#'   With `engine = "event_walk"`, `parameters` has the `label` and the `unit` of
#'   each parameter in [opal_estimates()], and its mean, SD and quantiles are those
#'   of the draws in this unit. `opal_derived(x, "posterior", names = "internal")`
#'   gives the same for the engine's names and scale, such as `log_B0`.
#'   `reports` has the columns of `opal_derived(x, "outputs")` (year, step, time,
#'   partition, quantity, units and so on) with the summary of the draws in place
#'   of the value and its standard error, and no dimensions.
#' @details Summaries never establish posterior acceptance. Non-finite report
#'   values cause an error, rather than silently discarding draws. Marginal
#'   posterior samples lacking random effects cannot be used. Use
#'   [opal_check()] to assess mixing, sampler diagnostics, bounds, and biology.
#' @family assessment workflow
#' @export
opal_posterior <- function(x,
    quantities = NULL, probs = c(0.025, 0.5, 0.975), draws = NULL, name = "posterior") {
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1) || is.unsorted(probs, strictly = TRUE)) stop("Invalid quantile probabilities.")
  if (.opal_is_v7(x)) return(.opal_posterior_v7(x, quantities, probs, draws, name))
  if (is.null(quantities)) {
    quantities <- c("spawning_biomass_y", "static_depletion_y", "dynamic_depletion_y")
  }
  if (!is.character(quantities) || !length(quantities) || anyDuplicated(quantities)) stop("Supply distinct report names.")
  context <- .opal_posterior_context(x, draws)
  first <- context$report(context$values[1L, ])
  if (!all(quantities %in% names(first)) || any(!vapply(first[quantities], is.numeric, logical(1)))) {
    stop("All requested quantities must be numeric model reports.", call. = FALSE)
  }
  dimensions <- lapply(first[quantities], function(z) if (is.null(dim(z))) length(z) else dim(z))
  reports <- lapply(first[quantities], function(z) matrix(NA_real_, nrow(context$values), length(z)))
  for (i in seq_len(nrow(context$values))) {
    r <- if (i == 1L) first else context$report(context$values[i, ])
    for (quantity in quantities) {
      z <- r[[quantity]]
      if (length(z) != ncol(reports[[quantity]]) || any(!is.finite(z))) {
        stop("Invalid report at retained draw ", context$ids$draw[i], ": ", quantity, call. = FALSE)
      }
      reports[[quantity]][i, ] <- as.numeric(z)
    }
  }
  result <- list(parameters = .opal_posterior_parameters(context$values, probs),
    reports = do.call(rbind, Map(.opal_posterior_elements, reports, names(reports), list(probs))),
    dimensions = dimensions, draws = context$ids, probs = probs,
    validation = summary(x)$checks$mcmc)
  .opal_store_derived(x, name, result, "mcmc", list(quantities = quantities, probs = probs, draws = draws))
}

# The mean, SD and quantiles of each column of `values`, which has a row for each draw.
.opal_posterior_summary <- function(values, probs) {
  out <- data.frame(mean = colMeans(values), sd = apply(values, 2L, stats::sd))
  # A value that a model does not have is NA in every draw.
  q <- vapply(seq_len(ncol(values)), function(i) {
    if (anyNA(values[, i])) rep(NA_real_, length(probs)) else
      stats::quantile(values[, i], probs, names = FALSE)
  }, numeric(length(probs)))
  q <- t(matrix(q, nrow = length(probs)))
  colnames(q) <- paste0("q", format(probs, trim = TRUE, scientific = FALSE))
  out <- cbind(out, q)
  rownames(out) <- NULL
  out
}

.opal_posterior_elements <- function(values, quantity, probs) {
  cbind(data.frame(quantity = quantity, element = seq_len(ncol(values))),
        .opal_posterior_summary(values, probs))
}

.opal_posterior_parameters <- function(values, probs) {
  out <- .opal_posterior_elements(values, "parameter", probs)
  out$parameter <- colnames(values)
  out
}

# The same on the new engine. What it reports are rows of the table `outputs`, in the form that they
# have for a fit (.opal_output_table(), R44) with the summary of the draws in place of the value and
# its standard error.
.opal_posterior_v7 <- function(x, quantities, probs, draws, name) {
  rows <- .opal_posterior_rows(x[["config"]]$outputs, quantities)
  context <- .opal_posterior_context(x, draws)
  outputs <- .opal_draw_outputs(x, context, rows)
  internal <- .opal_posterior_parameters(context$values, probs)
  internal$label <- .opal_draw_labels(x, internal$parameter)
  result <- list(parameters = .opal_posterior_readable(x, context$values, probs),
                 internal = internal,
                 reports = cbind(outputs$keys, .opal_posterior_summary(outputs$values, probs)),
                 draws = context$ids, probs = probs, validation = summary(x)$checks$mcmc)
  .opal_store_derived(x, name, result, "mcmc",
                      list(quantities = quantities, probs = probs, draws = draws,
                           outputs_id = .opal_outputs_id(x[["config"]])))
}

# The summary of the draws `values` in the unit of opal_estimates(). Each draw is converted, so that
# mean and SD are right too.
.opal_posterior_readable <- function(x, values, probs) {
  ctx <- .opal_names_context_v7(x)
  e <- .opal_draw_elements(x, colnames(values), ctx)
  # As in .opal_table_values(), for all draws of a parameter at once.
  for (i in which(!is.na(e$parameter))) {
    values[, i] <- if (e$parameter[i] == "selectivity") {
      .opal_sel_to_natural(values[, i], e$kind[i], e$mu[i], e$s[i])
    } else .opal_parameter_from_engine(values[, i], e$parameter[i], ctx$dt)
  }
  cbind(data.frame(label = e$label, unit = e$unit, internal = colnames(values)),
        .opal_posterior_summary(values, probs))
}

# A posterior as opal_posterior() stored it, with readable or internal names and values. One that an
# earlier version stored has internal values only.
.opal_posterior_shown <- function(result, names = NULL) {
  if (is.null(result$internal)) {
    if (!identical(names, "readable")) return(result)
    .opal_abort("names_argument", paste(
      "opal_derived(): this posterior was stored by an earlier version of opal, with the engine's",
      "values only. Make it again with opal_posterior(x)."))
  }
  if (identical(names, "internal")) result$parameters <- result$internal
  result$internal <- NULL
  result
}

# The values of `rows`, of a table `outputs`, for the draws of `context`: `keys` says what each value
# is, with the columns of the outputs of a fit, and `values` has a row for each draw and a column for
# each row of `keys`.
.opal_draw_outputs <- function(x, context, rows) {
  cfg <- x[["config"]]
  cfg$outputs <- rows
  inputs <- context$inputs
  inputs$outputs <- .opal_engine_outputs(cfg, inputs)
  first <- context$walk(context$values[1L, ])
  table <- .opal_output_table(cfg, inputs, first)
  values <- matrix(NA_real_, nrow(context$values), nrow(table))
  for (i in seq_len(nrow(values))) {
    walk <- if (i == 1L) first else context$walk(context$values[i, ])
    value <- unlist(lapply(inputs$outputs, .opal_output_numbers, walk, inputs))
    # NA is what the model does not have.
    wrong <- which(is.nan(value) | is.infinite(value))
    if (length(wrong)) {
      stop("Invalid report at retained draw ", context$ids$draw[i], ": ",
           table$quantity[wrong[1L]], call. = FALSE)
    }
    values[i, ] <- value
  }
  list(keys = table[setdiff(names(table), c("value", "se"))], values = values)
}

# The rows of the table `outputs` with one of `quantities`, or by default those that a fit reports.
# A summary of draws needs no standard error, so named rows can have `adreport` FALSE.
.opal_posterior_rows <- function(outputs, quantities) {
  if (is.null(quantities)) return(outputs[outputs$adreport, , drop = FALSE])
  unknown <- setdiff(quantities, outputs$quantity)
  if (!is.character(quantities) || !length(quantities) || anyDuplicated(quantities) ||
      length(unknown)) {
    .opal_abort("posterior_quantities", sprintf(paste(
      "opal_posterior(): `quantities` must be distinct names in the column `quantity` of",
      "x$config$outputs: %s.%s Add rows with opal_update(x, outputs = ), which keeps the draws."),
      .opal_enumerate(outputs$quantity, 10L, quote = TRUE), if (is.character(unknown) &&
        length(unknown)) paste0(" Not ", .opal_enumerate(unknown, quote = TRUE), ".") else ""))
  }
  out <- outputs[outputs$quantity %in% quantities, , drop = FALSE]
  out$adreport <- TRUE
  out
}

#' Plot observed and fitted compositions
#' @param x A fitted `opal_obj`.
#' @param type Length (`"lf"`) or weight (`"wf"`) compositions.
#' @param fishery Optional fisheries to include: their numbers or, for a model
#'   built from a configuration, their fleet ids or labels (an unknown name is an
#'   error of class `opal_composition_argument`, as is a number the model has no
#'   fleet for). Such a model's panels are named by fleet and calendar year (and
#'   season for sub-annual steps), with the sample's row only where a fleet has
#'   several samples at one time. A label that several fleets have is shown as
#'   "label (id)".
#' @param scale Display proportions or probability densities. `"auto"` uses
#'   density when bin widths differ or a fishery-year has different bin schemes.
#' @return A ggplot with observed points and a fitted line at actual bin
#'   midpoints. Horizontal observed and fitted segments show the bin extents.
#'   Removed and zero-size rows are excluded. Density divides both observed
#'   proportions and fitted probabilities by bin width.
#'   End bins that pool native tails (`minbin`/`maxbin`) extend to the ends
#'   of the native grid; `"auto"` uses density when this makes a row's bin
#'   widths differ. With `lf_tails` or `wf_tails` `"truncate"`, fitted
#'   probabilities exclude the tail mass and are renormalised over the kept
#'   bins, while the observed end bins include the tail counts, so fitted and
#'   observed end bins cover different extents.
#' @family assessment diagnostics
#' @export
plot_composition <- function(x, type = c("lf", "wf"), fishery = NULL,
                             scale = c("auto", "proportion", "density")) {
  .opal_gate("plot_composition", list(x))
  type <- match.arg(type)
  scale <- match.arg(scale)
  named <- .opal_diagnostic_names(x)
  if (!is.null(fishery)) fishery <- .opal_composition_fishery(fishery, named, .opal_data_of(x)$n_fishery)
  object <- opal_rtmb(x, fresh = TRUE)
  p <- object$env$last.par.best
  rows <- .opal_composition_rows(.opal_data_of(x), object$env$parList(par = p), object$report(p), type)
  rows <- Filter(function(z) z$include && (is.null(fishery) || z$fishery %in% fishery), rows)
  if (!length(rows)) stop("No included compositions match this selection.")
  df <- do.call(rbind, lapply(rows, function(z) data.frame(fishery = z$fishery,
    year = z$year, row = z$row, bin = z$bin, bin_lower = z$bin_lower,
    bin_upper = z$bin_upper, observed = z$observed / sum(z$observed), predicted = z$predicted)))
  if (!is.null(named)) {
    when <- .opal_step_time(named, rep(vapply(rows, `[[`, 1L, "step"),
                                       vapply(rows, function(z) length(z$bin), 1L)))
    df$year <- when$year
    df$season <- when$season
    # One strip line for the time, in time order.
    shown <- if (named$per_year > 1L) paste(when$year, when$season) else as.character(when$year)
    df$when <- factor(shown, levels = unique(shown[order(when$time)]))
    df$fleet <- factor(named$fleet_labels[df$fishery], levels = named$fleet_labels)
  }
  # A named panel needs the sample's row only when one fleet and time has several.
  samples <- if (!is.null(named)) unique(df[c("fleet", "when", "row")])
  facets <- if (is.null(named)) ~fishery + year + row else
    if (anyDuplicated(samples[c("fleet", "when")])) ~fleet + when + row else ~fleet + when
  df$bin_mid <- (df$bin_lower + df$bin_upper) / 2
  width <- df$bin_upper - df$bin_lower
  if (scale == "auto") {
    schemes <- vapply(rows, function(z) paste(c(z$bin_lower, tail(z$bin_upper, 1L)),
      collapse = ","), character(1))
    panels <- vapply(rows, function(z) paste(z$fishery, z$year), character(1))
    mixed <- any(vapply(split(schemes, panels), function(z) length(unique(z)) > 1L, logical(1)))
    unequal <- any(vapply(rows, function(z) {
      widths <- z$bin_upper - z$bin_lower
      !isTRUE(all.equal(widths, rep(widths[1L], length(widths))))
    }, logical(1)))
    scale <- if (unequal || mixed) "density" else "proportion"
  }
  if (scale == "density") {
    df$observed <- df$observed / width
    df$predicted <- df$predicted / width
  }
  caption <- paste0("Observed points; fitted line; horizontal segments show bin extents",
    if (scale == "density") ". Density = proportion / bin width" else "")
  ggplot2::ggplot(df, ggplot2::aes(x = .data$bin_mid, y = .data$observed)) +
    ggplot2::geom_point() + ggplot2::geom_line(ggplot2::aes(y = .data$predicted, group = .data$row)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$bin_lower, xend = .data$bin_upper,
      y = .data$predicted, yend = .data$predicted), alpha = 0.5) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$bin_lower, xend = .data$bin_upper,
      yend = .data$observed), alpha = 0.5) +
    ggplot2::facet_wrap(facets) +
    ggplot2::labs(x = if (type == "lf") "Length" else "Weight",
      y = if (scale == "density") "Density" else "Proportion", caption = caption) + .opal_theme()
}

#' Compare parameter priors and posterior distributions
#' @param x An `opal_obj` with joint posterior samples and `data$priors`.
#' @param parameters Optional expanded active parameter names to plot.
#' @return A ggplot with marginal posterior histograms and prior densities on
#'   each parameter's stored scale. Fixed and shared mapped elements are
#'   omitted when there is no unambiguous scalar prior correspondence.
#' @details The displayed priors are the specified, untruncated densities.
#'   Optimiser/sampler bounds may truncate the realised target. For shared
#'   parameter maps, multiple prior contributions need not equal one density;
#'   such parameters and blocks with multiple priors are excluded with a warning.
#' @family assessment diagnostics
#' @export
plot_prior_posterior <- function(x, parameters = NULL) {
  .opal_gate("plot_prior_posterior", list(x))
  context <- .opal_posterior_context(x)
  priors <- .opal_data_of(x)$priors
  if (!length(priors)) stop("No parameter priors are specified.")
  .opal_validate_priors(x$parameters, priors)
  frames <- curves <- list()
  skipped <- character()
  for (prior in priors) {
    block <- names(x$parameters)[prior$index]
    if (sum(vapply(priors, function(z) z$index == prior$index, logical(1))) > 1L) {
      skipped <- c(skipped, block)
      next
    }
    base <- x$parameters[[block]]
    map <- x$map[[block]]
    if (is.null(map)) map <- factor(seq_along(base))
    active <- which(!is.na(map))
    if (anyDuplicated(map[active])) { skipped <- c(skipped, block); next }
    # RTMB orders active factor levels, then expands repeated block names.
    active <- active[order(as.integer(map[active]))]
    names <- .opal_expand_parameter_names(rep(block, length(active)))
    for (j in seq_along(active)) {
      label <- names[j]
      if (!label %in% colnames(context$values) || (!is.null(parameters) && !label %in% parameters)) next
      i <- active[j]
      par1 <- rep(prior$par1, length.out = length(base))[i]
      par2 <- rep(prior$par2, length.out = length(base))[i]
      values <- context$values[, label]
      lim <- range(values)
      pad <- max(diff(lim) * 0.1, .Machine$double.eps^0.5)
      grid <- seq(lim[1] - pad, lim[2] + pad, length.out = 300)
      density <- switch(prior$type,
        normal = stats::dnorm(grid, par1, par2),
        student = stats::dt((grid - par1) / par2, 3) / par2,
        lognormal = stats::dlnorm(grid, par1, par2),
        beta = stats::dbeta(grid, par1 * par2, (1 - par1) * par2))
      frames[[label]] <- data.frame(parameter = label, value = values)
      curves[[label]] <- data.frame(parameter = label, value = grid, density = density)
    }
  }
  if (length(skipped)) warning("Ambiguous prior blocks omitted: ", paste(unique(skipped), collapse = ", "), call. = FALSE)
  if (!length(frames)) stop("No unambiguous sampled parameters match the priors and selection.")
  ggplot2::ggplot(do.call(rbind, frames), ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 30,
      fill = "grey80", colour = "white") +
    ggplot2::geom_line(data = do.call(rbind, curves), ggplot2::aes(y = .data$density), colour = .opal_discrete_colours[2]) +
    ggplot2::facet_wrap(~parameter, scales = "free") +
    ggplot2::labs(x = "Stored parameter scale", y = "Density", caption = "Posterior histogram; prior line") +
    .opal_theme()
}

# `fishery` of plot_composition() as engine numbers: numbers as they are, or
# fleet ids or labels of a configured model. An unknown name is an error.
.opal_composition_fishery <- function(fishery, named, n_fishery) {
  if (is.numeric(fishery)) {
    if (!length(fishery) || anyNA(fishery) || any(!is.finite(fishery)) ||
        any(fishery != round(fishery) | fishery < 1) ||
        (length(n_fishery) && any(fishery > n_fishery))) {
      .opal_abort("composition_argument", sprintf(
        "plot_composition(): `fishery` must be fleet numbers (1 to %d) or fleet names.",
        as.integer(n_fishery)))
    }
    return(fishery)
  }
  if (!is.character(fishery) || !length(fishery) || anyNA(fishery)) {
    .opal_abort("composition_argument",
                "plot_composition(): `fishery` must be fleet numbers or fleet names.")
  }
  if (is.null(named)) {
    .opal_abort("composition_argument", paste0(
      "plot_composition(): this model has no fleet names (it was not built from a ",
      "configuration); give `fishery` as numbers."))
  }
  i <- match(fishery, named$fleets)
  label <- match(fishery, named$fleet_labels)
  both <- which(!is.na(i) & !is.na(label) & i != label)
  if (length(both)) {
    k <- both[1L]
    .opal_abort("composition_argument", sprintf(
      "plot_composition(): '%s' is the id of fleet %d ('%s') and the label of fleet %d ('%s'); give its number.",
      fishery[k], i[k], named$fleets[i[k]], label[k], named$fleets[label[k]]))
  }
  i[is.na(i)] <- label[is.na(i)]
  if (anyNA(i)) {
    .opal_abort("composition_argument", sprintf(
      "plot_composition(): unknown fleet(s) %s; fleets: %s.",
      paste(sprintf("'%s'", fishery[is.na(i)]), collapse = ", "),
      paste(ifelse(named$fleet_labels == named$fleets, named$fleets,
                   sprintf("%s ('%s')", named$fleets, named$fleet_labels)), collapse = ", ")))
  }
  i
}
