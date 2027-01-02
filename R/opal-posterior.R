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
#'
#' The observed proportions of each sample (points) and what the model expects (line), for the
#' length or the weight compositions. [get_composition_fit()] gives the numbers for a model of
#' the new engine.
#'
#' The samples of a fleet are added, which is the usual first look: observed and expected
#' proportions are averaged with the effective sample size as the weight, which is what a sample
#' counts for in the fit ([opal_data_weights()]): `n` for the multinomial, and nearly the same
#' for large and small samples of a Dirichlet-multinomial with a small `theta`. Samples that do not
#' inform the fit are left out: those of a likelihood weight of 0, and in a model
#' imported from opal 0.2.0 those in steps without catch, which are compared with equal
#' proportions in all bins. The plot says so. A misfit that
#' changes from year to year can cancel in this sum. [plot_mean_size()] shows it, and
#' `by = "sample"` draws each sample, best a few years at a time with `years`. Samples with other
#' bins cannot be added and have a panel of their own, and so has each sex.
#'
#' @param x A fitted `opal_obj`.
#' @param type Length (`"length"` or `"lf"`) or weight (`"weight"` or `"wf"`) compositions.
#' @param fishery Optional fisheries to include: their numbers or, for a model
#'   built from a configuration, their fleet ids or labels (an unknown name is an
#'   error of class `opal_composition_argument`, as is a number the model has no
#'   fleet for). Such a model's panels are named by fleet and calendar year (and
#'   season for sub-annual steps), with the sample's row only where a fleet has
#'   several samples at one time. A label that several fleets have is shown as
#'   "label (id)".
#' @param scale Display proportions or probability densities. `"auto"` uses
#'   density when bin widths differ or a fishery-year has different bin schemes.
#' @param by `"fleet"` for the sum of the samples of each fleet, or `"sample"`
#'   for a panel for each sample.
#' @param years Optional years to include, those of the panels' names: the calendar year in which
#'   the step ends, not the model year.
#' @return A ggplot with observed points and a fitted line at actual bin
#'   midpoints. Horizontal observed and fitted segments show the bin extents.
#'   Rows that are removed, have a sample size of zero or a likelihood weight
#'   (`lambda`) of zero are excluded. Density divides both observed
#'   proportions and fitted probabilities by bin width.
#'   End bins that hold the fish outside the size range (`min_size`, `max_size`) extend to the ends of
#'   the sample's own bins, or for a data list of opal 0.2.0 (`minbin`, `maxbin`) to those of the native grid;
#'   `"auto"` uses density when this makes a row's bin
#'   widths differ. With `lf_tails` or `wf_tails` `"truncate"`, fitted
#'   probabilities exclude the tail mass and are renormalised over the kept
#'   bins, while the observed end bins include the tail counts, so fitted and
#'   observed end bins cover different extents. A model of the new engine with
#'   the default preset leaves these fish out on both sides.
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' plot_composition(assessment)
#' plot_composition(assessment, by = "sample", fishery = 1, years = 1:12)
#' @family assessment diagnostics
#' @export
plot_composition <- function(x, type = c("length", "weight", "lf", "wf"), fishery = NULL,
                             scale = c("auto", "proportion", "density"),
                             by = c("fleet", "sample"), years = NULL) {
  .opal_refuse_new_objective(x, NULL)
  type <- c(length = "lf", weight = "wf", lf = "lf", wf = "wf")[[match.arg(type)]]
  scale <- match.arg(scale)
  by <- match.arg(by)
  named <- .opal_diagnostic_names(x)
  df <- .opal_plot_samples_of(x, type, named, fishery, years, "plot_composition")
  left <- .opal_plot_left_out(df, by)
  df <- df[df$lambda != 0 & !(by == "fleet" & df$flat), , drop = FALSE]
  if (!nrow(df)) .opal_plot_no_samples(left)
  if (by == "fleet") df <- .opal_plot_sum_samples(df)
  df$bin_mid <- (df$bin_lower + df$bin_upper) / 2
  width <- df$bin_upper - df$bin_lower
  if (scale == "auto") scale <- .opal_plot_composition_scale(df, by)
  if (scale == "density") {
    df$observed <- df$observed / width
    df$predicted <- df$predicted / width
  }
  # In lines that fit a narrow figure.
  caption <- paste0("Observed points; fitted line;\nhorizontal segments show bin extents",
    if (scale == "density") ".\nDensity = proportion / bin width",
    if (by == "fleet") paste0(".\nA misfit that changes over time does not show in a sum:\n",
                              "see plot_mean_size(), or by = \"sample\""),
    if (length(left)) paste0(".\n", paste(left, collapse = ".\n")))
  units <- if (!is.null(named)) x$configuration$setup[[if (type == "lf") "length_units" else
    "mass_units"]]
  ggplot2::ggplot(df, ggplot2::aes(x = .data$bin_mid, y = .data$observed)) +
    ggplot2::geom_point() + ggplot2::geom_line(ggplot2::aes(y = .data$predicted, group = .data$row)) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$bin_lower, xend = .data$bin_upper,
      y = .data$predicted, yend = .data$predicted), alpha = 0.5) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$bin_lower, xend = .data$bin_upper,
      yend = .data$observed), alpha = 0.5) +
    ggplot2::facet_wrap(.opal_plot_composition_facets(df, by)) +
    ggplot2::scale_x_continuous(guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(x = paste0(if (type == "lf") "Length" else "Weight",
                             if (length(units)) sprintf(" (%s)", units)),
      y = if (scale == "density") "Density" else "Proportion", caption = caption) + .opal_theme()
}

.opal_plot_no_samples <- function(why = NULL) {
  .opal_abort("plot_no_composition", paste(c(
    "No included compositions match this selection.", if (length(why)) paste0(gsub("\n", " ", why), ".")),
    collapse = " "))
}

# Which of the samples `df` a plot of compositions leaves out, as lines of its caption.
.opal_plot_left_out <- function(df, by) {
  first <- df[!duplicated(df$row), , drop = FALSE]
  name <- as.character(if (is.null(first$fleet)) first$fishery else first$fleet)
  off <- first$lambda == 0
  flat <- first$flat & !off
  count <- function(k) {
    n <- tabulate(match(name[k], unique(name[k])))
    .opal_enumerate(sprintf("%s (%d)", unique(name[k]), n), 3L)
  }
  c(if (any(off)) paste0("Left out, not fitted (weight 0): ", count(off)),
    if (any(flat)) paste0(if (by == "fleet") "Left out, no catch in the step, so compared with\n" else
      "No prediction, no catch in the step, so compared with\n", "equal proportions: ", count(flat)))
}

# The composition samples of a model of either engine, a row for each bin: `fishery` (number),
# `row` of the sample, `step`, `year`, the bins with their `middle` and `width`, which are those of the
# bin itself where an end bin was widened, `observed` and `predicted` proportions, and of the likelihood `n`,
# `theta`, `distribution` and `lambda`. Only those of `fishery` and `years`; an error without any.
.opal_plot_samples_of <- function(x, type, named, fishery, years, fn) {
  if (!is.null(years) && !(is.numeric(years) && length(years) && all(is.finite(years)))) {
    .opal_abort("composition_argument", paste0(fn, "(): `years` must be numbers."))
  }
  new <- .opal_is_v7(x)
  if (!is.null(fishery)) {
    n_fishery <- if (new) length(named$fleets) else .opal_data_of(x)$n_fishery
    fishery <- .opal_composition_fishery(fishery, named, n_fishery, fn)
  }
  df <- if (new) .opal_plot_samples_new(x, type, named, fn) else .opal_plot_samples_old(x, type)
  if (is.null(df)) .opal_plot_no_samples()
  if (!is.null(named)) df <- .opal_plot_composition_names(df, named)
  df <- df[(is.null(fishery) | df$fishery %in% fishery) & (is.null(years) | df$year %in% years), ,
           drop = FALSE]
  if (!nrow(df)) .opal_plot_no_samples()
  # Beside samples of one sex, those of both need a name too.
  if (!is.null(df$sex) && !all(is.na(df$sex))) df$sex[is.na(df$sex)] <- "sexes combined"
  df
}

.opal_plot_samples_old <- function(x, type) {
  object <- opal_rtmb(x, fresh = TRUE)
  p <- object$env$last.par.best
  data <- .opal_data_of(x)
  rows <- .opal_composition_rows(data, object$env$parList(par = p), object$report(p), type)
  # Those of a weight of 0 too; not those of a fishery that is removed or without fish.
  removed <- data[["removal_switch_f"]]
  rows <- Filter(function(z) {
    z$include || (z$lambda == 0 && removed[z$fishery] == 0 && z$n > 0)
  }, rows)
  # Those compared with equal proportions, as the warning of opal_setup() finds them, but also
  # where they have a weight of 0.
  data$lambdas[c("lf", "wf")] <- NULL
  none <- .opal_informing(.opal_compositions_without_catch(data)$samples)
  none <- none[none$type == c(lf = "length", wf = "weight")[[type]], , drop = FALSE]
  do.call(rbind, lapply(rows, function(z) data.frame(
    fishery = z$fishery, year = z$year, row = z$row, bin = z$bin, bin_lower = z$bin_lower,
    bin_upper = z$bin_upper, middle = z$bin_middle, width = z$bin_width, observed = z$observed / sum(z$observed),
    predicted = z$predicted, step = z$step, n = z$n,
    theta = c(NA, z$concentration / z$n, z$concentration)[z$family],
    distribution = c("multinomial", "dirichlet", "dirichlet_multinomial")[z$family],
    lambda = z$lambda,
    flat = any(none$fleet == z$fishery & none$step == z$step))))
}

.opal_plot_samples_new <- function(x, type, named, fn = "plot_composition") {
  .opal_check_new_object(x, fn)
  opal_rtmb(x)
  fit <- .opal_composition_fit(x)
  fit[c("middle", "width")] <- .opal_own_bins(x)
  fit <- fit[fit$type == c(lf = "length", wf = "weight")[[type]], , drop = FALSE]
  if (!nrow(fit)) return(NULL)
  data.frame(fishery = match(fit$fleet, named$fleets), year = fit$year, row = fit$sample,
             bin = stats::ave(fit$sample, fit$sample, FUN = seq_along), bin_lower = fit$bin_lower,
             bin_upper = fit$bin_upper, middle = fit$middle, width = fit$width, observed = fit$observed,
             predicted = fit$expected, step = fit$step, t = fit$t, n = fit$n, theta = fit$theta,
             distribution = fit$distribution, lambda = fit$lambda, flat = fit$flat, sex = fit$sex)
}

# The calendar year, season and names of a configured model's samples.
.opal_plot_composition_names <- function(df, named) {
  when <- .opal_step_time(named, df$step)
  df$year <- when$year
  df$season <- when$season
  # One strip line for the time, in time order.
  shown <- if (named$per_year > 1L) paste(when$year, when$season) else as.character(when$year)
  df$when <- factor(shown, levels = unique(shown[order(when$time)]))
  df$fleet <- factor(named$fleet_labels[df$fishery], levels = named$fleet_labels)
  df
}

# The edges of the bins of each sample `row`, as one text.
.opal_plot_bin_sets <- function(df) {
  vapply(split(df, df$row), function(z) paste(c(z$bin_lower, z$bin_upper[nrow(z)]), collapse = ","),
         "")
}

# The samples of each fleet, sex and set of bins as one, `row`: the mean of their proportions,
# weighted by the effective sample size. `samples` says how many they are. Samples whose end bins
# differ only in how far they were widened have the same bins in the likelihood: the widest are drawn.
.opal_plot_sum_samples <- function(df) {
  bins <- vapply(split(df, df$row), function(z) {
    paste(c(z$middle, z$width), collapse = ",")
  }, "")[as.character(df$row)]
  # Without `lambda`: every configuration has one for a fleet and type, which cancels.
  df$weight <- 1 / .opal_sampling_factor(df$n, df$theta, df$distribution)
  sex <- if (is.null(df$sex)) rep(NA, nrow(df)) else df$sex
  group <- .opal_key(df$fishery, sex, bins)
  groups <- unique(group[order(df$fishery, sex)])
  out <- do.call(rbind, lapply(seq_along(groups), function(g) {
    z <- df[group == groups[g], , drop = FALSE]
    bin <- factor(z$middle, unique(z$middle))
    total <- function(v) as.vector(tapply(z$weight * v, bin, sum) / tapply(z$weight, bin, sum))
    z$bin_lower <- stats::ave(z$bin_lower, bin, FUN = min)
    z$bin_upper <- stats::ave(z$bin_upper, bin, FUN = max)
    one <- z[!duplicated(bin), intersect(c("fishery", "fleet", "sex", "bin", "bin_lower", "bin_upper"),
                                         names(z)), drop = FALSE]
    n_sample <- length(unique(z$row))
    cbind(one, row = g, observed = total(z$observed), predicted = total(z$predicted),
          n = sum(z$weight[!duplicated(z$row)]),
          samples = sprintf("%d %s", n_sample, if (n_sample == 1L) "sample" else "samples"))
  }))
  # Two sets of bins with as many samples would share a panel.
  label <- unique(out[c("row", "fishery", "samples", if (!is.null(out$sex)) "sex")])
  twice <- label$row[duplicated(label[-1L]) | duplicated(label[-1L], fromLast = TRUE)]
  k <- out$row %in% twice
  n_bin <- stats::ave(out$bin, out$row, FUN = length)
  out$samples[k] <- sprintf("%s, %d %s (set %d)", out$samples[k], n_bin[k],
                            ifelse(n_bin[k] == 1L, "bin", "bins"), out$row[k])
  row.names(out) <- NULL
  out
}

# "density" when the bins differ in width, or a panel or the samples of a fleet and year differ
# in their bins.
.opal_plot_composition_scale <- function(df, by) {
  bins <- .opal_plot_bin_sets(df)
  first <- df[!duplicated(df$row), , drop = FALSE]
  bins <- bins[as.character(first$row)]
  of <- if (by == "fleet") first$fishery else paste(first$fishery, first$year)
  mixed <- any(tapply(bins, of, function(z) length(unique(z))) > 1L)
  unequal <- any(vapply(split(df$bin_upper - df$bin_lower, df$row), function(w) {
    !isTRUE(all.equal(w, rep(w[1L], length(w))))
  }, NA))
  if (unequal || mixed) "density" else "proportion"
}

# What a panel is: by name for a configured model, else by number, with the sex where samples
# have one. A named panel needs the sample's row only when one fleet and time has several.
.opal_plot_composition_facets <- function(df, by) {
  sex <- if (!is.null(df$sex) && !all(is.na(df$sex))) "sex"
  named <- !is.null(df$fleet)
  of <- if (by == "fleet") c(if (named) "fleet" else "fishery", sex, "samples") else
    if (named) c("fleet", "when", sex) else c("fishery", "year", "row")
  if (by == "sample" && named && anyDuplicated(unique(df[c(of, "row")])[of])) of <- c(of, "row")
  stats::reformulate(of)
}

#' Compare parameter priors and posterior distributions
#'
#' For each estimated parameter with a prior, the histogram of its posterior draws and the density of
#' its prior. Where the two look alike the data said little about the parameter.
#'
#' @param x An `opal_obj` with posterior draws ([opal_mcmc()]) and priors.
#' @param parameters Optional names of the parameters to plot. For a model set up with
#'   `engine = "event_walk"` they are labels of [opal_estimates()], such as `"B0"`, or the names of the
#'   draws; otherwise expanded names of the active parameters, such as `"par_sel[3]"`.
#' @param scale Only for `engine = "event_walk"`: `"natural"` for the units of [opal_estimates()], or
#'   `"estimated"` for the scale on which the parameter is estimated and its prior is evaluated,
#'   often the log. For the engine of opal 0.2.0 the scale is always that of the estimate.
#' @return A ggplot with a panel for each parameter: a histogram of the draws and the prior density
#'   as a line, over the range of the draws.
#' @details The displayed priors are the specified densities, not cut at the bounds of the parameter,
#'   which cut the posterior.
#'
#'   With `engine = "event_walk"`, a prior on the scale of the estimate is shown in natural units as
#'   the density that it implies there. A value that several parameters share has one panel with all
#'   their names, and is found by each of them; its prior counts once, or under the legacy preset
#'   once for each of them, and the line is what results. A prior with a weight (`lambda`) other
#'   than 1 is shown with this weight. A Student prior with a weight of 0.25 or less has no finite
#'   integral and so no density: its panel has no line, and the plot says so. Parameters without a
#'   prior are left out with a message. Recruitment and initial deviations have a distribution with
#'   the SD `sigma_r` instead of a prior and are not shown.
#'
#'   For the engine of opal 0.2.0, parameters that share a value and blocks with several priors are left
#'   out with a warning.
#' @family assessment diagnostics
#' @export
plot_prior_posterior <- function(x, parameters = NULL, scale = c("natural", "estimated")) {
  scale <- match.arg(scale)
  data <- if (.opal_is_v7(x)) .opal_prior_posterior_v7(x, parameters, scale) else
    .opal_prior_posterior_v6(x, parameters)
  ggplot2::ggplot(data$draws, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 30,
      fill = "grey80", colour = "white") +
    ggplot2::geom_line(data = data$prior, ggplot2::aes(y = .data$density), colour = .opal_discrete_colours[2]) +
    ggplot2::facet_wrap(~parameter, scales = "free", labeller = ggplot2::label_wrap_gen(40)) +
    ggplot2::labs(x = data$axis, y = "Density",
                  caption = paste(c("Posterior histogram; prior line", data$caption), collapse = "\n")) +
    .opal_theme()
}

# What the plot draws: `draws` and `prior`, with the panel in the column `parameter`, and the title of
# the `axis`. For an object of the 0.2.0 engine.
.opal_prior_posterior_v6 <- function(x, parameters) {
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
  list(draws = do.call(rbind, frames), prior = do.call(rbind, curves), axis = "Stored parameter scale")
}

# The same of the new engine. The densities are those of the objective (.opal_prior_density()), at
# the scale of the estimate; in natural units v of an estimate e the density is f(e) / |dv/de|.
.opal_prior_posterior_v7 <- function(x, parameters, scale) {
  context <- .opal_posterior_context(x)
  named <- .opal_names_context_v7(x)
  rows <- .opal_estimate_rows(.opal_fit_elements(x, named))
  # The draws are named by the place among the estimated values, also those of random effects.
  several <- rows$block %in% rows$block[duplicated(rows$block)]
  rows$draw <- ifelse(several, sprintf("%s[%d]", rows$block, rows$position), rows$block)
  rows <- rows[match(colnames(context$values), rows$draw), , drop = FALSE]
  priors <- .opal_estimate_priors(x, rows)
  deviation <- rows$block %in% c("rdev_est", "init_rdev_a")
  k <- .opal_prior_posterior_rows(rows, parameters, vapply(priors, nrow, 1L) > 0L, deviation)
  panels <- lapply(k, function(i) {
    values <- context$values[, i]
    range <- range(values)
    pad <- max(diff(range) * 0.1, .Machine$double.eps^0.5)
    grid <- seq(range[1L] - pad, range[2L] + pad, length.out = 300L)
    prior <- .opal_combined_prior(priors[[i]])
    density <- if (!is.null(prior)) prior(grid)
    row <- rows[i, , drop = FALSE]
    # A shared value with the names of all that have it, as many as a title holds.
    label <- .opal_enumerate(.opal_estimate_names(row)[[1L]], 10L)
    if (scale == "natural") {
      natural <- function(e) .opal_table_values(
        transform(row[rep(1L, length(e)), , drop = FALSE], value = e), named$dt)
      at <- natural(grid)
      if (!is.null(density)) density <- density / abs(at$slope)
      grid <- at$estimate
      values <- natural(values)$estimate
      if (!is.na(row$unit)) label <- sprintf("%s (%s)", label, row$unit)
    }
    if (is.null(density)) grid <- density <- numeric()
    list(draws = data.frame(parameter = label, value = unname(values)),
         prior = data.frame(parameter = rep(label, length(grid)), value = grid, density = density))
  })
  no_line <- rows$label[k[vapply(panels, function(p) !nrow(p$prior), NA)]]
  if (length(no_line)) {
    .opal_inform("prior_posterior_no_density", sprintf(paste(
      "plot_prior_posterior(): no prior line for %s: with its weight the prior has no finite integral,",
      "so it has no density. A Student prior needs a weight above 0.25."),
      .opal_enumerate(no_line, 10L, quote = TRUE)))
  }
  # In the order of the estimates, not of the alphabet.
  titles <- unique(vapply(panels, function(p) p$draws$parameter[1L], ""))
  together <- function(part) {
    out <- do.call(rbind, lapply(panels, `[[`, part))
    out$parameter <- factor(out$parameter, levels = titles)
    out
  }
  list(draws = together("draws"), prior = together("prior"),
       caption = if (length(no_line)) sprintf(
         "No line for %s: its prior has no finite integral with its weight", .opal_enumerate(no_line)),
       axis = if (scale == "natural") "Value" else "Value on the scale of the estimate")
}

# The rows of the engine's table `priors` that count for each of `rows`, estimates of `x`: those of
# every element that has the estimate's level in the map.
.opal_estimate_priors <- function(x, rows) {
  p <- x[["engine_inputs"]]$priors
  p$lambda <- p$lambda * x[["engine_inputs"]]$options$lambda_prior
  p <- p[p$use & p$lambda != 0, , drop = FALSE]
  level <- vapply(seq_len(nrow(p)), function(i) {
    map <- x$map[[p$parameter[i]]]
    if (is.null(map)) p$position[i] else as.integer(map)[p$position[i]]
  }, 1L)
  lapply(seq_len(nrow(rows)), function(i) {
    p[p$parameter == rows$block[i] & level %in% rows$position[i], , drop = FALSE]
  })
}

# The label of each of `rows` and those of the parameters that share its value.
.opal_estimate_names <- function(rows) {
  Map(function(label, shared) c(label, if (!is.na(shared)) strsplit(shared, "; ", fixed = TRUE)[[1L]]),
      rows$label, rows$shared, USE.NAMES = FALSE)
}

# The density, at the scale of the estimate, of what the `priors` of one value say together. One prior
# with the weight 1 is its own density. The product of several, or a power of one, has to be
# divided by its integral; NULL if that is not finite.
.opal_combined_prior <- function(priors) {
  log_density <- function(e) {
    Reduce(`+`, lapply(seq_len(nrow(priors)), function(i) {
      priors$lambda[i] * as.numeric(suppressWarnings(.opal_prior_density(
        priors$distribution[i], e, priors$par1[i], priors$par2[i])))
    }))
  }
  finite <- function(d) ifelse(is.finite(d), d, 0)
  if (nrow(priors) == 1L && priors$lambda == 1) return(function(e) finite(exp(log_density(e))))
  total <- .opal_log_integral(priors, log_density)
  if (!is.null(total)) function(e) finite(exp(log_density(e) - total))
}

# The log of the integral of exp(log_density(x)), `log_density` that of the weighted `priors`, or NULL.
#
# The tails of a Student density with 3 degrees of freedom fall as x^-4, so those of its power w as
# x^(-4 w): the integral is finite above w = 1/4. Close to that nearly all of it lies further out than
# a number can be, and no density could be read from a plot either. A normal or lognormal factor
# ends every tail, and a beta density has none, but can rise without end to 0 or 1.
#
# The sum is over x = g(centre + width sinh(t)), where g is the identity, for a lognormal exp() and for
# a beta plogis(): evenly in t, which for such smooth functions is exact with few points and
# reaches the tails. It is centred on the highest point, as several priors can be far apart.
.opal_log_integral <- function(priors, log_density) {
  kind <- priors$distribution
  w <- priors$lambda
  if (all(kind == "student") && 4 * sum(w) < 1.04) return(NULL)
  beta <- kind == "beta"
  ends <- function(shape) sum(w[beta] * (shape[beta] - 1)) > -1
  if (any(beta) && !(ends(priors$par1 * priors$par2) && ends((1 - priors$par1) * priors$par2))) {
    return(NULL)
  }
  g <- if (any(beta)) {
    list(x = stats::plogis, slope = function(u) stats::plogis(u, log.p = TRUE) + stats::plogis(-u, log.p = TRUE),
         centre = stats::qlogis(priors$par1), width = 1 / sqrt(priors$par1 * (1 - priors$par1) * priors$par2),
         own = beta)
  } else if (any(kind == "lognormal")) {
    list(x = exp, slope = identity, centre = priors$par1, width = priors$par2, own = kind == "lognormal")
  } else {
    list(x = identity, slope = function(u) 0, centre = priors$par1, width = priors$par2, own = TRUE)
  }
  width <- ifelse(g$own, g$width / sqrt(w), Inf)
  centre <- g$centre[which.min(width)]
  width <- min(width)
  step <- 0.02
  t <- seq(-700, 700, by = step)
  for (again in 1:4) {
    u <- centre + width * sinh(t)
    value <- log_density(g$x(u)) + g$slope(u)
    at <- value + log(width) + abs(t) + log1p(exp(-2 * abs(t))) - log(2)
    value[!is.finite(at)] <- -Inf
    at[!is.finite(at)] <- -Inf
    centre <- u[which.max(value)]
  }
  max(at) + log(sum(exp(at - max(at))) * step)
}

# Which of `rows` to draw: those with a prior, or those of them that `parameters` names.
.opal_prior_posterior_rows <- function(rows, parameters, has_prior, deviation) {
  if (!is.null(parameters)) {
    names <- .opal_estimate_names(rows)
    k <- rep(seq_along(names), lengths(names))[match(parameters, unlist(names))]
    k[is.na(k)] <- match(parameters[is.na(k)], rows$draw)
    wrong <- is.na(k) | !has_prior[k]
    if (!is.character(parameters) || !length(parameters) || any(wrong)) {
      .opal_abort("prior_posterior_parameters", sprintf(paste(
        "plot_prior_posterior(): `parameters` must be names of estimated parameters with a prior:",
        "%s.%s"), .opal_enumerate(rows$label[has_prior], 20L, quote = TRUE),
        if (any(wrong)) paste0(" Not ", .opal_enumerate(parameters[wrong], quote = TRUE), ".") else ""))
    }
    return(unique(k))
  }
  k <- which(has_prior)
  if (!length(k)) {
    .opal_abort("prior_posterior_parameters",
                "plot_prior_posterior(): no estimated parameter of this model has a prior.")
  }
  without <- rows$label[!has_prior & !deviation]
  if (length(without)) {
    .opal_inform("prior_posterior_without", sprintf(
      "plot_prior_posterior(): no panel for %s, which %s no prior.",
      .opal_enumerate(without, 10L, quote = TRUE), if (length(without) == 1L) "has" else "have"))
  }
  k
}

# `fishery` of plot_composition() and plot_mean_size() (`fn`) as engine numbers: numbers as they are, or
# fleet ids or labels of a configured model. An unknown name is an error.
.opal_composition_fishery <- function(fishery, named, n_fishery, fn = "plot_composition") {
  if (is.numeric(fishery)) {
    if (!length(fishery) || anyNA(fishery) || any(!is.finite(fishery)) ||
        any(fishery != round(fishery) | fishery < 1) ||
        (length(n_fishery) && any(fishery > n_fishery))) {
      .opal_abort("composition_argument", sprintf(
        "%s(): `fishery` must be fleet numbers (1 to %d) or fleet names.", fn,
        as.integer(n_fishery)))
    }
    return(fishery)
  }
  if (!is.character(fishery) || !length(fishery) || anyNA(fishery)) {
    .opal_abort("composition_argument",
                paste0(fn, "(): `fishery` must be fleet numbers or fleet names."))
  }
  if (is.null(named)) {
    .opal_abort("composition_argument", paste0(
      fn, "(): this model has no fleet names (it was not built from a ",
      "configuration); give `fishery` as numbers."))
  }
  i <- match(fishery, named$fleets)
  label <- match(fishery, named$fleet_labels)
  both <- which(!is.na(i) & !is.na(label) & i != label)
  if (length(both)) {
    k <- both[1L]
    .opal_abort("composition_argument", sprintf(
      "%s(): '%s' is the id of fleet %d ('%s') and the label of fleet %d ('%s'); give its number.",
      fn, fishery[k], i[k], named$fleets[i[k]], label[k], named$fleets[label[k]]))
  }
  i[is.na(i)] <- label[is.na(i)]
  if (anyNA(i)) {
    .opal_abort("composition_argument", sprintf(
      "%s(): unknown fleet(s) %s; fleets: %s.", fn,
      paste(sprintf("'%s'", fishery[is.na(i)]), collapse = ", "),
      paste(ifelse(named$fleet_labels == named$fleets, named$fleets,
                   sprintf("%s ('%s')", named$fleets, named$fleet_labels)), collapse = ", ")))
  }
  i
}
