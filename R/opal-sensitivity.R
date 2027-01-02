#' Profile an assessment parameter
#'
#' Fixes a scalar parameter or a mapped parameter group at each supplied value,
#' then re-optimises the remaining parameters using the usual two-pass fit.
#' @param x A fitted `opal_obj`.
#' @param parameter Name of a parameter block, on its stored scale. For a fit of
#'   the new engine (`opal_setup(engine = "event_walk")`) the name of one
#'   estimate, its `label` in [opal_estimates()], such as `"B0"`,
#'   `"recruitment_deviation[2003]"` or `"longline:l50"`; with `names =
#'   "internal"` the name of the engine's vector, such as `"log_B0"`.
#' @param values Distinct finite profile values on that scale. On the new engine
#'   in the unit that [opal_estimates()] gives, such as tonnes; with `names =
#'   "internal"` on the scale of the engine, such as the logarithm.
#' @param element One-based element within the block, in R column order. On the
#'   new engine only with `names = "internal"`: a readable name is that of one
#'   estimate.
#' @param fit_args Named arguments passed to [opal_fit()].
#' @param name Name of the stored result.
#' @param names For a fit of the new engine: `"readable"`, the default, or
#'   `"internal"` names of parameters. The values belong to the name: tonnes for
#'   `"B0"`, a logarithm for `"log_B0"`. It holds for what you give, for the
#'   messages and for the results, but these can be shown either way: see
#'   `names` of [opal_derived()] and [plot_opal_profile()]. All names are in
#'   [opal_parameter_names()]. A fit of the engine of opal 0.2.0 has internal names
#'   only.
#' @return An updated object containing a table, component contributions,
#'   conditional fits, and failed-point messages, accessible with [opal_derived()].
#'   Of that result
#'   * `table` has a row for each value: the objective, its change from that of `x`
#'     (`delta`), the gradients, whether the point `passes`, and its `error`;
#'   * `components` has the objective of each value by component (`value`, `component`,
#'     `objective`);
#'   * `fleets`, on the new engine, has the parts of the components (`target`): indices,
#'     the fleets of the compositions, and the parameters of the priors. They add up to
#'     their component;
#'   * `fits` has the conditional fits.
#'
#'   Terms include their weights (lambdas). `xtabs()` puts them side by side (see the
#'   examples of [opal_derived()]), and [plot_opal_profile()] draws them.
#' @details This profiles the complete penalised objective, including priors
#'   and process penalties; it is a likelihood profile only when those terms
#'   are absent. A parameter that the fit does not estimate has no profile: compare
#'   fits at values that you give with [opal_grid()]. Fixed effects can be profiled in a
#'   Laplace model, but random
#'   effect blocks cannot. Shared map elements are fixed together. The
#'   original fit is the reference; a negative objective difference indicates
#'   that a conditional fit improved on it. Failed points are never interpolated.
#'   Observed catch that is NA, NaN or infinite in `x` is an error of class
#'   `opal_data_catch_invalid`, raised once before any point (see
#'   [opal_build()]).
#'
#'   The penalty for catch that cannot be taken adds the harvest rates of all
#'   fleets in a time step, also when they catch different ages, so in a profile of
#'   `log_B0` it, and not the data, can set the lower limit (#351).
#'
#'   The conditional fits are comparable with the original fit:
#'
#'   * With `lambdas$prior_mapped_only = TRUE`, prior weights are resolved once
#'     against the original map, so the profiled element keeps its prior and
#'     the objective difference is 0 at the fitted value. Fixing the profiled
#'     element does not remove its prior.
#'   * Profile fits use a single phase: the phase plan of `x` (see
#'     [opal_obj()]) is not used, since it would name an element that the
#'     conditional map fixes. Each conditional fit starts from the fitted
#'     values of `x`.
#'
#'   On the new engine (`opal_setup(engine = "event_walk")`) the components are
#'   the terms of `opal_report()$objective_terms`. The conditional fits are
#'   stored without the configuration, which is that of `x`; [opal_derived()]
#'   gives them whole. In such a fit `pinned$at` has what is held, by name, value
#'   and unit. It keeps its prior, its density and its bias adjustment, as in
#'   `x`. When several rows of the configuration share the estimate, any of their
#'   names holds them all, and a message says so. The
#'   configuration of such a fit, `config`, does not say that they are held. A
#'   message says when a point has a lower objective than `x`, whose fit is then
#'   not at its optimum, or when no value could be fitted.
#'
#'   A conditional fit passes when the optimiser converged, the maximum
#'   absolute gradient of the parameters not held at a bound
#'   (`max_gradient_kkt`, as in [opal_check()]) is at most `1e-3`, and
#'   [opal_diagnose()] passes. The table also reports `max_gradient`, the
#'   maximum over all parameters. The optimiser often stops with a larger
#'   gradient in a model with many parameters. On the new engine [opal_fit()] then
#'   takes Newton steps by itself; for the engine of opal 0.2.0 `fit_args =
#'   list(newton_steps = 5)` brings it down. With random effects there are none.
#' @examples
#' \dontrun{
#' # A fit of the new engine: names and units of opal_estimates().
#' opal_estimates(fit)[, c("label", "estimate", "unit")]
#' fit <- opal_profile(fit, "B0", c(500, 600, 700))
#' opal_derived(fit, "profile")$table
#' plot_opal_profile(fit)
#' # The same profile by internal name, and one that was asked for in this form.
#' opal_derived(fit, "profile", names = "internal")$table
#' fit <- opal_profile(fit, "rdev_est", c(-0.2, 0, 0.2), element = 3, names = "internal")
#' }
#' @family assessment sensitivity
#' @export
opal_profile <- function(x, parameter, values, element = 1L, fit_args = list(), name = "profile",
                         names = c("readable", "internal")) {
  validate_opal_obj(x)
  if (is.null(x$fit$opt)) stop("Profiling requires a fitted model.")
  v7 <- .opal_is_v7(x)
  names <- .opal_names_choice("opal_profile", x, names)
  # Once, before any point: every profile path fails alike (#338). opal_setup() has checked the
  # data of the new engine.
  if (!v7) {
    .opal_validate_catch_observations(.opal_data_of(x), "object")
    .opal_require_len_mid(.opal_fill_length_grid(.opal_data_of(x)), x$parameters)
  } else {
    .opal_check_engine_inputs(x)
  }
  .opal_validate_named_list(fit_args, "fit_args")
  if (length(intersect(names(fit_args), c("data", "x", "check")))) stop("Profile controls cannot override the model or checks.")
  held <- if (v7) .opal_profile_estimate(x, parameter, values, if (!missing(element)) element, names) else
    .opal_profile_element(x, parameter, values, element)
  # A value that was a printed bound is the bound.
  if (v7) values <- held$values
  members <- held$members
  removed <- held$removed
  # Resolve mapped-only priors against the original map, not the conditional
  # map, so the profiled element keeps its prior and objectives are comparable.
  update <- list(phases = NULL)
  if (!v7 && isTRUE(get_lambdas(.opal_data_of(x))$prior_mapped_only) && length(.opal_data_of(x)$priors)) {
    update$data <- .opal_runtime_data(.opal_data_of(x), x$map, x$fit$parameters)
  }
  said <- new.env()
  fits <- vector("list", length(values)); table <- components <- fleets <- vector("list", length(values))
  for (i in seq_along(values)) {
    attempt <- tryCatch({
      candidate <- if (v7) .opal_pin(x, held, i) else {
        p <- x$fit$parameters; p[[parameter]][members] <- values[i]
        map <- x$map; mapping <- map[[parameter]] %||% factor(seq_along(p[[parameter]]))
        mapping[members] <- NA; map[[parameter]] <- droplevels(mapping)
        # A phase plan would name the now fixed element; profile fits use one phase.
        do.call(opal_update, c(list(x, parameters = p, map = map,
          bounds = list(lower = unname(x$bounds$lower[-removed]), upper = unname(x$bounds$upper[-removed]))),
          update))
      }
      candidate <- opal_build(candidate)
      object <- opal_rtmb(candidate)
      if (!length(object$par)) {
        candidate <- .opal_say_once(.opal_attach_start(candidate, check = FALSE), said)
      } else {
        candidate <- .opal_count_steps(.opal_say_once(
          do.call(opal_fit, c(list(candidate, check = FALSE), fit_args)), said), said)
      }
      object <- opal_rtmb(candidate)
      # As in opal_check(), a parameter held at a bound does not count (#288).
      kkt <- if (length(object$par)) {
        .opal_kkt_gradient(candidate$fit$opt$par, object$gr(candidate$fit$opt$par),
                           candidate$bounds$lower, candidate$bounds$upper)
      } else list(max_gradient = 0, max_gradient_kkt = 0)
      biology <- opal_diagnose(candidate)
      if (v7) {
        by <- .opal_profile_terms(candidate)
        terms <- by$terms
        fleets[[i]] <- if (!is.null(by$fleets)) data.frame(value = values[i], by$fleets)
      } else {
        report <- opal_report(candidate)
        terms <- intersect(c("lp_prior_w", "lp_penalty_w", "lp_rec_w",
          "lp_init_rec_w", "lp_cpue_w", "lp_lf_w", "lp_wf_w"), names(report))
        terms <- vapply(report[terms], sum, numeric(1))
      }
      components[[i]] <- data.frame(value = values[i], component = names(terms),
        objective = terms)
      fits[[i]] <- if (v7) .opal_point_store(candidate) else candidate
      data.frame(value = values[i], objective = candidate$fit$opt$objective,
        delta = candidate$fit$opt$objective - x$fit$opt$objective,
        max_gradient = kkt$max_gradient, max_gradient_kkt = kkt$max_gradient_kkt,
        passes = candidate$fit$opt$convergence == 0 && is.finite(kkt$max_gradient) &&
          is.finite(kkt$max_gradient_kkt) && kkt$max_gradient_kkt <= 1e-3 &&
          biology$passes, error = NA_character_)
    }, error = function(e) data.frame(value = values[i], objective = NA_real_, delta = NA_real_,
      max_gradient = NA_real_, max_gradient_kkt = NA_real_, passes = FALSE,
      error = conditionMessage(e)))
    table[[i]] <- attempt
  }
  result <- list(table = do.call(rbind, table), components = do.call(rbind, components),
    fits = fits, parameter = parameter, element = element, mapped_elements = members,
    reference_objective = x$fit$opt$objective)
  if (v7) {
    # Stored by readable name, and with what .opal_profile_shown() needs for the internal one.
    result[c("element", "mapped_elements")] <- NULL
    result$parameter <- held$labels[1L]
    result <- c(result, list(fleets = do.call(rbind, fleets), labels = held$labels,
                             unit = held$unit, names = names,
                             internal = held$internal))
    .opal_inform_steps("opal_profile", said, length(values))
    .opal_inform_profile(.opal_profile_shown(result), name, random = length(x$random) > 0L,
                         newton = fit_args$newton_steps)
  }
  .opal_store_derived(x, name, result, "fit", list(values = values, fit_args = fit_args))
}

# What the table of a profile on the new engine says of the fit, or that there is no profile.
# `newton`: the argument `newton_steps` of the fits. Only with 0 were no steps tried.
.opal_inform_profile <- function(result, name, random, newton = NULL) {
  table <- result$table
  steep <- which(!table$passes & table$max_gradient_kkt > 1e-3)
  at_limit <- vapply(result$fits[steep], function(fit) .opal_at_limit(fit$fit$opt), NA)
  if (length(steep)) {
    .opal_inform("profile_gradient", sprintf(paste(
      "opal_profile(): %d of %d values did not pass: their largest gradient, up to %s, is above",
      "0.001.%s"), length(steep), nrow(table),
      .opal_format_apart(max(table$max_gradient_kkt[steep]), 1e-3, 2L),
      if (any(at_limit)) {
        paste(" The optimiser stopped at its limit of iterations or evaluations: allow more with",
              "fit_args = list(control = list(iter.max = , eval.max = )).")
      } else if (random) "" else if (identical(as.numeric(newton), 0)) {
        " Run it again without newton_steps = 0."
      } else " Newton steps did not bring it down."))
  }
  if (all(is.na(table$objective))) {
    .opal_inform("profile_failed", paste0(
      "opal_profile(): no value could be fitted. The first error: ", table$error[1L],
      sprintf(" All are in the column `error` of opal_derived(x, \"%s\")$table.", name)))
  }
  k <- which.min(table$delta)
  if (length(k) && table$delta[k] < -1e-3) {
    .opal_inform("profile_below_fit", sprintf(paste(
      "opal_profile(): at %s = %s%s the objective is %s below that of the fit, so the fit is not at its",
      "optimum. Fit the model again with more passes (`n_passes`)%s."),
      result$labels[1L], format(signif(table$value[k], 5)),
      if (is.na(result$unit)) "" else paste0(" ", result$unit),
      format(signif(-table$delta[k], 2)), if (random) "" else " or with `newton_steps`"))
  }
}

# What `parameter` and `element` of opal_profile() mean in a fit of 0.2.0's engine: the `members`
# of the vector that share the estimate, and its place `removed` in `x$fit$opt$par`.
.opal_profile_element <- function(x, parameter, values, element) {
  if (length(parameter) != 1L || !parameter %in% names(x$parameters) || parameter %in% x$random) {
    stop("Choose one fixed-effect parameter block.")
  }
  if (length(element) != 1L || !is.finite(element) || element != floor(element) ||
      element < 1 || element > length(x$parameters[[parameter]])) stop("Invalid parameter element.")
  if (!is.numeric(values) || !length(values) || any(!is.finite(values)) || anyDuplicated(values)) stop("Supply distinct finite profile values.")
  mapping <- x$map[[parameter]]
  if (is.null(mapping)) mapping <- factor(seq_along(x$parameters[[parameter]]))
  group <- as.character(mapping[element])
  if (is.na(group)) stop("The profiled element is already fixed.")
  members <- which(as.character(mapping) == group)
  active <- which(names(x$fit$opt$par) == parameter)
  removed <- active[match(group, levels(mapping))]
  if (any(values < x$bounds$lower[removed] | values > x$bounds$upper[removed])) stop("Profile values lie outside the configured bounds.")
  list(members = members, removed = removed)
}

# The same for a fit of the new engine, where `label` is a name in opal_estimates() and `values` are
# in its unit, or with `names` "internal" a vector of the engine with an `element`, and values on
# its scale: also the vector `parameter`, the `labels` of the members, the `unit`, `values`
# in the unit and `engine_values` on the engine's scale, and `internal`, the names and values of
# the internal form.
.opal_profile_estimate <- function(x, label, values, element = NULL, names = "readable") {
  problem <- function(...) .opal_abort("profile_parameter", paste0("opal_profile(): ", ...))
  readable <- names == "readable"
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    problem("`parameter` must be one name of ",
            if (readable) "opal_estimates(x)." else "the column `internal` of opal_parameter_names(x).")
  }
  ctx <- .opal_names_context_v7(x)
  e <- .opal_fit_elements(x, ctx)
  estimated <- !is.na(e$position) & !e$random
  held <- x[["pinned"]]$at
  k <- if (readable) .opal_rows_labelled(label, e)[1L] else .opal_profile_element_row(label, element, e, problem)
  if (is.na(k)) {
    problem(.opal_no_readable_text(label, e, held, element = element, profile = TRUE))
  }
  if (readable && !is.null(element)) {
    problem("`element` is for internal names and the engine of opal 0.2.0. A readable name is that ",
            "of one estimate, for example \"recruitment_deviation[2003]\".")
  }
  start <- match(e$block[k], e$block) - 1L
  # The names in all texts.
  own <- if (readable) e$label else .opal_place_names(e)
  if (e$random[k] && !is.na(e$position[k])) {
    problem("'", own[k], "' is a random effect; only fixed effects have a profile.",
            if (e$block[k] %in% .opal_averaged(x)) paste0(
              " For one, fit the model without averaging over it: ", .opal_average_off))
  }
  if (!estimated[k]) {
    at <- held[held$parameter %in% e$block[k] & held$position %in% (k - start), , drop = FALSE]
    problem("'", own[k], if (NROW(at)) sprintf(
      "' is held at %s by this point of a profile. Profile another estimate, or this one in the fit.",
      format(signif(if (readable) at$value[1L] else at$engine_value[1L], 5))) else
        "' is not estimated in this fit, so it has no profile.",
      # A grid of a point would not know what the point holds.
      if (!NROW(at) && is.null(held)) .opal_grid_instead(x, e[k, ], ctx$dt))
  }
  # The one that was named first: it is the name in all texts. For a step of a year with one
  # deviation it is that of the year.
  if (readable && !label %in% e$label) {
    .opal_inform("profile_shared", sprintf(paste(
      "opal_profile(): '%s' has the deviation of the whole year, '%s', so all steps of the year",
      "are held."), label, e$label[k]))
    label <- e$label[k]
  }
  same <- c(k, setdiff(which(e$block == e$block[k] & e$position %in% e$position[k]), k))
  if (length(same) > 1L) {
    .opal_inform("profile_shared", sprintf(
      "opal_profile(): '%s' shares one estimate with %s, so all of them are held.", own[k],
      .opal_enumerate(own[same[-1L]], 5L, quote = TRUE)))
  }
  removed <- match(e$engine_name[k], .opal_expand_parameter_names(names(x$fit$opt$par)))
  at <- .opal_profile_values(x, e[k, , drop = FALSE], ctx$dt, removed, values,
                             if (!readable) own[k])
  list(parameter = e$block[k], members = same - start,
       labels = e$label[same], unit = e$unit[k], removed = removed, values = at$values,
       engine_values = at$scaled,
       internal = list(parameter = e$block[k], element = k - start, mapped_elements = same - start,
                       labels = .opal_place_names(e)[same], values = at$scaled))
}

# The result of a profile as opal_profile() stored it, with readable or internal names and
# values: by default those that were asked for there. A profile of 0.2.0's engine has one form.
.opal_profile_shown <- function(result, names = NULL) {
  if (is.null(result$internal)) {
    if (is.null(result$labels) || !identical(names, "internal")) return(result)
    result$internal <- .opal_internal_of_points(result)
  }
  names <- names %||% result$names
  internal <- result$internal
  result[c("names", "internal")] <- NULL
  if (names == "readable") return(result)
  result$table$value <- internal$values
  # By place, because two internal values can have the same natural one.
  for (terms in c("components", "fleets")) if (!is.null(result[[terms]])) {
    result[[terms]]$value <- internal$values[.opal_profile_point(result$table, result[[terms]])]
  }
  if (!is.null(result$fleets)) result$fleets <- .opal_internal_targets(result$fleets)
  result$unit <- NA_character_
  shown <- c("parameter", "element", "mapped_elements", "labels")
  result[shown] <- internal[shown]
  result
}

# The internal form of a profile that was stored without it, from its points. `at` has a row for each
# element that a point holds, those of this profile last.
.opal_internal_of_points <- function(result) {
  if (any(vapply(result$fits, is.null, NA))) {
    .opal_abort("profile_no_internal", paste(
      "This profile was stored by an earlier version of opal without internal names, and not every",
      "value of it was fitted, so they cannot be found. Run opal_profile() again."))
  }
  held <- lapply(result$fits, function(point) {
    at <- point$pinned$at
    at[at$estimate == max(at$estimate), ]
  })
  at <- held[[1L]]
  vector <- at$parameter[1L]
  several <- length(result$fits[[1L]]$parameters[[vector]]) > 1L
  list(parameter = vector, element = at$position[1L], mapped_elements = at$position,
       labels = if (several) sprintf("%s[%d]", vector, at$position) else vector,
       values = vapply(held, function(at) at$engine_value[1L], 1))
}

# How to compare fits at values of a parameter that is fixed, the row `row` of the elements of `x`:
# the call, where the parameter has one value and 10% less than it is inside the bounds.
.opal_grid_instead <- function(x, row, dt) {
  text <- " To compare fits at values that you give, use opal_grid()"
  p <- x[["config"]]$parameters
  p <- p[p$parameter == row$parameter, , drop = FALSE]
  value <- signif(0.9 * .opal_table_values(row, dt)$estimate, 3)
  if (nrow(p) != 1L || row$value == 0 || !is.finite(value) || value <= p$lower || value >= p$upper) {
    return(paste0(text, " with a configuration for each: see ?opal_grid."))
  }
  sprintf(paste0(text, ", for example opal_grid(x, list(as_fitted = x$config, lower = ",
                 "parameter_values(x$config, \"%s\", init = %s)))."), row$parameter,
          format(value, scientific = FALSE))
}

# The internal name of each element with its place in the vector, as 0.2.0's engine has it in the
# results of a profile. The numbers in opt$par and opal_estimates()$engine_name count estimates.
.opal_place_names <- function(e) {
  place <- stats::ave(seq_len(nrow(e)), e$block, FUN = seq_along)
  ifelse(e$block %in% e$block[duplicated(e$block)], sprintf("%s[%d]", e$block, place), e$block)
}

# The row of `e` that is the `element` of the vector `vector`. `problem` stops with its text.
.opal_profile_element_row <- function(vector, element, e, problem) {
  k <- which(e$block == vector)
  if (!length(k)) {
    base <- sub("\\[[0-9]+\\]$", "", vector)
    n <- sub("^.*\\[([0-9]+)\\]$", "\\1", vector)
    all <- which(e$block == base)
    if (!length(all)) problem(.opal_no_internal_text(vector, e))
    # Two ways to count, so the user says which.
    place <- match(as.integer(n), seq_along(all))
    estimate <- match(which(e$engine_name == vector & !e$random)[1L], all)
    if (is.na(place)) problem(sprintf("`%s` has %d elements.", base, length(all)))
    problem(sprintf(paste("give the vector and the place in it apart: parameter = \"%s\", element = %d",
                          "is '%s'."), base, place, e$label[all[place]]),
            if (!is.na(estimate)) sprintf(paste(
              " The estimate that the column `engine_name` of opal_estimates() calls `%s` is",
              "element = %d, '%s'."), vector, estimate, e$label[all[estimate]]))
  }
  element <- element %||% 1L
  if (!is.numeric(element) || length(element) != 1L || !element %in% seq_along(k)) {
    problem(sprintf("`element` must be one whole number from 1 to %d, the length of `%s`.",
                    length(k), vector))
  }
  k[element]
}

# `values` of the estimate `row`, in its unit, and `scaled`, the same on the engine's scale. A bound
# as it is printed, here or in a table, is the bound itself, with its value. With `internal`, the
# internal name of the estimate, `values` are on the engine's scale, and so is what is said of them.
.opal_profile_values <- function(x, row, dt, removed, values, internal = NULL) {
  problem <- function(...) .opal_abort("profile_values", paste0("opal_profile(): ", ...))
  if (!is.numeric(values) || !length(values) || any(!is.finite(values)) || anyDuplicated(values)) {
    problem("`values` must be distinct finite numbers.")
  }
  name <- internal %||% row$label
  unit <- if (is.na(row$unit) || !is.null(internal)) "" else paste0(" ", row$unit)
  in_unit <- function(engine) {
    rows <- row[rep(1L, length(engine)), ]
    rows$value <- engine
    .opal_table_values(rows, dt)$estimate
  }
  engine <- if (!is.null(internal)) values else suppressWarnings(if (is.na(row$kind)) {
    .opal_parameter_to_engine(values, row$parameter, dt)
  } else .opal_sel_to_engine(values, row$kind, row$mu, row$s))
  off <- !is.finite(engine) | (!is.na(row$kind) & .opal_sel_beyond(engine, row$kind))
  if (any(off)) {
    problem(sprintf("'%s' cannot be %s%s: the value has no place on the scale of the estimate.",
                    name, .opal_enumerate(vapply(values[off], format, ""), 5L,
                                               conjunction = "or"), unit))
  }
  bounds <- c(x$bounds$lower[[removed]], x$bounds$upper[[removed]])
  limits <- if (is.null(internal)) in_unit(bounds) else bounds
  close <- function(a, b) is.finite(b) & abs(a - b) <= 1e-10 * pmax(1, abs(b))
  # Without the printed form only the rounding of the way to the engine's scale is allowed for.
  at_bound <- function(i) {
    printed <- close(values, signif(limits[i], 5)) & !close(values, limits[i])
    list(printed = printed, any = printed | close(engine, bounds[i]))
  }
  lower <- at_bound(1L)
  upper <- at_bound(2L)
  below <- engine < bounds[1L]
  above <- engine > bounds[2L]
  outside <- below & !lower$any | above & !upper$any
  if (any(outside)) {
    limits <- vapply(signif(limits, 5), format, "")
    problem(sprintf("the values of '%s' must be from %s to %s%s, its bounds; %s %s outside.",
                    name, limits[1L], limits[2L], unit,
                    .opal_enumerate(vapply(values[outside], format, ""), 5L),
                    if (sum(outside) == 1L) "is" else "are"))
  }
  values[below & lower$printed] <- limits[1L]
  values[above & upper$printed] <- limits[2L]
  engine <- pmin(pmax(engine, bounds[1L]), bounds[2L])
  if (anyDuplicated(engine)) {
    problem(sprintf("two of the values of '%s' are the same bound, %s%s.", name,
                    format(signif(limits[match(engine[duplicated(engine)][1L], bounds)], 5)), unit))
  }
  list(values = if (is.null(internal)) values else in_unit(engine), scaled = engine)
}

#' Fit a reproducible grid of assessment scenarios
#' @param x A configured or fitted `opal_obj`. On the new engine
#'   (`opal_setup(engine = "event_walk")`) it gives the settings of the fits and
#'   is no scenario itself.
#' @param scenarios Named list of argument lists passed to [opal_update()]. For
#'   an `x` of the new engine a named list of configurations; see Details.
#' @param directory Optional directory for per-scenario portable checkpoints. With
#'   `resume`, one in which nothing can be written is enough if it has the
#'   checkpoints of all scenarios.
#' @param resume Reuse checkpoints only when target and fitting settings match.
#' @param fit_args Named arguments passed to [opal_fit()].
#' @return An `opal_grid` list with `models`, `summary`, and `settings`.
#'   Every scenario is retained, including failures. `passes` uses the full
#'   fit check, not just the optimiser code. Checkpoint identities include the
#'   scientific configuration and fitting controls, including the phase plan.
#' @details On the new engine a scenario is a whole [opal_config()] object:
#'   take the configuration of `x`, `x$config`, change copies of it with the
#'   verbs, such as [parameter_values()] or [weights()], and give them by name.
#'   Each is set up with [opal_setup()]. Of `x` only `control`,
#'   `makeadfun_args` and the metadata are used; the phases are those of each
#'   configuration, and so is the table of outputs, also when [opal_update()]
#'   gave `x` others. A message or
#'   warning of the set-up that several scenarios have is given once. A
#'   scenario in which nothing is estimated is evaluated, not fitted.
#'
#'   With `directory`, a scenario that was fitted before is read and not fitted
#'   again. On the new engine it is set up again to know that it is the same,
#'   which takes some seconds for each scenario of a large model.
#' @examples
#' \dontrun{
#' # The new engine: three values of steepness by two weights of the index.
#' cfg <- x$config
#' scenarios <- list()
#' for (h in c(0.65, 0.75, 0.85)) for (w in c(0.5, 1)) {
#'   one <- parameter_values(cfg, "steepness", init = h, estimate = FALSE)
#'   one <- weights(one, "index", lambda = w)
#'   scenarios[[sprintf("h%.2f_w%.1f", h, w)]] <- one
#' }
#' grid <- opal_grid(x, scenarios, directory = "grid")
#' grid
#' do.call(opal_compare, grid$models)
#' }
#' @family assessment sensitivity
#' @export
opal_grid <- function(x, scenarios, directory = NULL, resume = TRUE, fit_args = list()) {
  validate_opal_obj(x)
  .opal_obj_same_contract(x)
  v7 <- .opal_is_v7(x)
  .opal_grid_check_form(scenarios, v7)
  .opal_validate_named_list(scenarios, "scenarios")
  .opal_validate_named_list(fit_args, "fit_args")
  if (!length(scenarios) || anyDuplicated(names(scenarios))) stop("Supply distinct named scenarios.")
  if (v7) .opal_grid_check_scenarios(x, scenarios)
  if (length(intersect(names(fit_args), c("data", "x", "check")))) stop("Grid controls cannot override model inputs or checks.")
  if (v7) {
    .opal_grid_check_fit_args(fit_args)
    .opal_grid_check_start(scenarios, fit_args[["start"]])
  }
  .opal_obj_flag(resume, "resume")
  writable <- .opal_grid_check_directory(directory)
  models <- stats::setNames(vector("list", length(scenarios)), names(scenarios))
  rows <- vector("list", length(scenarios))
  said <- new.env()
  for (i in seq_along(scenarios)) {
    label <- names(scenarios)[i]
    reused <- FALSE
    # What a scenario says follows its name.
    if (v7) {
      .opal_inform("grid_scenario", sprintf("opal_grid(): scenario '%s' (%d of %d)", label, i,
                                            length(scenarios)))
    }
    attempt <- tryCatch({
      candidate <- if (v7) .opal_grid_object(x, scenarios[[i]], said) else {
        args <- scenarios[[i]]
        .opal_validate_named_list(args, "scenario")
        if ("x" %in% names(args)) stop("A scenario cannot replace x.")
        do.call(opal_update, c(list(x), args))
      }
      # On the new engine the identity is the same before, so a checkpoint is found without it.
      if (!v7) candidate <- opal_build(candidate)
      # The phase plan is a fitting setting outside the identity. It enters the
      # key only when set, so checkpoints of unphased scenarios keep their keys.
      key <- list(identity = candidate$identity,
        control = if (v7) candidate$control %||% .opal_default_control else candidate$control,
        fit_args = .opal_grid_key_args(fit_args, v7), validation = .opal_validation_version)
      if (!is.null(candidate$phases)) key$phases <- candidate$phases
      # Also outside the identity of an object of the new engine.
      if (v7) key$outputs <- candidate$configuration$outputs_id
      key <- .opal_obj_hash(key)
      path <- if (!is.null(directory)) file.path(directory, paste0(key, ".rds")) else NULL
      if (resume && !is.null(path) && file.exists(path)) {
        saved <- .opal_grid_read(path, key, candidate)
        # The rows' origin and the metadata are no part of the key: those of this grid.
        if (v7) {
          saved$config <- candidate[["config"]]
          saved$configuration <- candidate$configuration
          saved$provenance$metadata <- candidate$provenance$metadata
        }
        candidate <- saved
        reused <- TRUE
      } else {
        if (!is.null(path) && !writable) .opal_grid_not_writable(directory)
        said$fits <- (said$fits %||% 0L) + 1L
        candidate <- .opal_count_steps(.opal_say_once(if (v7 && !length(candidate$bounds$lower)) {
          # Nothing to optimise: of `fit_args` only those of the check have a meaning.
          .opal_attach_start(candidate, check_args = fit_args$check_args %||% list())
        } else do.call(opal_fit, c(list(candidate, check = TRUE), fit_args)), said), said)
        if (!is.null(path)) {
          .opal_grid_write(list(key = key, model = candidate,
                                payload_id = .opal_obj_hash(candidate)), path, label)
        }
      }
      models[[i]] <- candidate
      data.frame(model = label, objective = candidate$fit$opt$objective,
        passes = identical(summary(candidate)$checks$fit, "passed"), reused = reused, error = NA_character_)
    }, error = function(e) {
      # No other scenario that has to be fitted could be stored either.
      if (inherits(e, "opal_grid_directory")) stop(e)
      data.frame(model = label, objective = NA_real_, passes = FALSE, reused = FALSE,
                 error = conditionMessage(e))
    })
    rows[[i]] <- attempt
  }
  .opal_inform_steps("opal_grid", said, said$fits)
  # On the new engine each model has its configuration, so the scenarios are not stored again.
  structure(list(models = models, summary = do.call(rbind, rows),
    settings = c(if (!v7) list(scenarios = scenarios),
                 list(fit_args = fit_args, directory = directory))), class = "opal_grid")
}

#' @export
print.opal_grid <- function(x, ...) {
  s <- x$summary
  cat("<opal_grid> ", nrow(s), if (nrow(s) == 1L) " scenario, " else " scenarios, ",
      sum(s$passes), " passed the fit check\n", sep = "")
  # An error can have several lines.
  s$error <- trimws(gsub("[[:space:]]+", " ", s$error))
  long <- !is.na(s$error) & nchar(s$error) > 60L
  s$error[long] <- paste0(substr(s$error[long], 1L, 57L), "...")
  print(if (all(is.na(s$error))) s[names(s) != "error"] else s, row.names = FALSE, ...)
  invisible(x)
}

# Checkpoints ------------------------------------------------------------------------------

# Whether `directory` takes a file, which would be noticed only after a fit. Checkpoints can be read
# from one that does not, so opal_grid() stops before the first scenario that it has to fit.
.opal_grid_check_directory <- function(directory) {
  if (is.null(directory)) return(FALSE)
  if (!is.character(directory) || length(directory) != 1L || is.na(directory) ||
      !nzchar(directory)) {
    .opal_abort("grid_directory", "opal_grid(): `directory` must be NULL or the path of one directory.")
  }
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory)) .opal_grid_not_writable(directory)
  .opal_can_write(directory)
}

.opal_can_write <- function(directory) {
  file <- tempfile("check-", tmpdir = directory)
  on.exit(unlink(file))
  suppressWarnings(file.create(file))
}

.opal_grid_not_writable <- function(directory) {
  .opal_abort("grid_directory", sprintf(
    "opal_grid(): no file can be written in `directory`, '%s'. Give another one.", directory))
}

# A fit whose checkpoint cannot be written is kept in the grid.
.opal_grid_write <- function(saved, path, label) {
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary), add = TRUE)
  written <- tryCatch({
    suppressWarnings({
      saveRDS(saved, temporary)
      file.rename(temporary, path)
    })
  }, error = function(e) FALSE)
  if (!isTRUE(written)) {
    .opal_warn("grid_checkpoint", sprintf(paste(
      "opal_grid(): the checkpoint of scenario '%s' could not be written in '%s'. Its fit is in",
      "the result, but another run will fit it again."), label, dirname(path)))
  }
}

# The model of a checkpoint, which has to be that of `candidate`.
.opal_grid_read <- function(path, key, candidate) {
  why <- NULL
  model <- tryCatch({
    saved <- suppressWarnings(readRDS(path))
    stopifnot(is.list(saved), identical(saved$key, key),
              .opal_obj_hash_matches(saved$payload_id, saved$model),
              identical(saved$model$identity$target, candidate$identity$target))
    validate_opal_obj(saved$model, results = TRUE)
    saved$model
  }, error = function(e) {
    why <<- trimws(conditionMessage(e))
    NULL
  })
  if (is.null(model)) {
    stop("Invalid grid checkpoint '", path, "' (", why, "). Delete the file, or use resume = FALSE, which ",
         "writes it again.", call. = FALSE)
  }
  model
}

# Scenarios -------------------------------------------------------------------------------

# The arguments of opal_fit() for every scenario, before the first one: a scenario without
# estimates is not fitted, so opal_fit() would not see them there.
.opal_grid_check_fit_args <- function(fit_args) {
  unknown <- setdiff(names(fit_args), c("n_passes", "control", "check_args", "newton_steps",
                                        "verbose", "start"))
  if (length(unknown)) {
    stop("Unknown arguments in `fit_args` for opal_fit(): ", .opal_enumerate(unknown, quote = TRUE),
         ".", call. = FALSE)
  }
  .opal_optimise_check_args(list(random = character()), fit_args$n_passes %||% 2L, TRUE,
                            fit_args$newton_steps %||% 0L, fit_args$verbose %||% 0L)
  if (!is.null(fit_args$control)) .opal_validate_named_list(fit_args$control, "control")
  .opal_validate_check_args(fit_args$check_args %||% list())
}

# A `start` for the fits is for models with the same estimates. Before the first fit: an error when it
# is for none of the scenarios, a message when it is not for all.
.opal_grid_check_start <- function(scenarios, start) {
  if (is.null(start)) return(invisible())
  values <- if (is.list(start)) unlist(unname(start)) else start
  names <- .opal_vector_name(names(values) %||% character())
  fits <- vapply(scenarios, function(cfg) {
    bounds <- .opal_informing(suppressMessages(.opal_optimiser_bounds(.opal_engine_inputs(cfg))))
    # A configuration with a fault of its own is the error of its row.
    is.null(bounds) || identical(names(bounds$lower), .opal_expand_parameter_names(names))
  }, NA)
  if (all(fits)) return(invisible())
  text <- paste0("opal_grid(): `start` in `fit_args` does not have the names and length of the ",
                 "estimates, opal_rtmb(x)$par, of ")
  if (!any(fits)) .opal_abort("grid_start", paste0(text, "any scenario."))
  .opal_inform("grid_start", paste0(
    text, .opal_enumerate(names(scenarios)[!fits], 5L, quote = TRUE), ", which cannot be fitted."))
}

# What of `fit_args` can change a fit: not how much is printed. On the new engine opal takes the last
# steps of a fit by itself, and a checkpoint from before it did is another fit.
.opal_grid_key_args <- function(fit_args, v7 = FALSE) {
  if (v7 && is.null(fit_args[["newton_steps"]])) fit_args$newton_steps <- "automatic"
  if (is.null(fit_args[["verbose"]])) return(fit_args)
  fit_args$verbose <- NULL
  if (length(fit_args)) fit_args else list()
}

# What is given in place of the list, and configurations for 0.2.0's engine.
.opal_grid_check_form <- function(scenarios, v7) {
  if (inherits(scenarios, "opal_setup")) {
    .opal_abort("grid_scenarios", paste(
      "opal_grid(): `scenarios` is the value of opal_setup(). Give a named list of configurations,",
      "for example scenarios = list(base = cfg)."))
  }
  if (inherits(scenarios, "opal_config")) {
    .opal_abort("grid_scenarios", paste(
      "opal_grid(): `scenarios` is one configuration. Give a named list of them, for example",
      "scenarios = list(base = cfg)."))
  }
  if (!v7 && is.list(scenarios) && any(vapply(scenarios, inherits, NA, "opal_config"))) {
    .opal_abort("grid_scenarios", paste(
      "opal_grid(): scenarios that are configurations need an `x` of the new engine, made with",
      "opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this `x`, of the engine of opal",
      "0.2.0, a scenario is a list of arguments of opal_update()."))
  }
}

# The scenarios of a grid on the new engine: a model is changed in its configuration only.
.opal_grid_check_scenarios <- function(x, scenarios) {
  if (!is.null(x[["pinned"]])) {
    .opal_abort("grid_point", paste(
      "opal_grid(): `x` is a point of a profile. The scenarios are configurations, which do not",
      "say what a point holds, so they would be fitted without it. Give the fit that was profiled",
      "as `x`. To hold a value in every scenario, fix it in the configurations with",
      "parameter_values(cfg, ..., init = , estimate = FALSE)."))
  }
  wrong <- names(scenarios)[!vapply(scenarios, inherits, NA, "opal_config")]
  if (!length(wrong)) return(invisible())
  .opal_abort("grid_scenarios", sprintf(paste(
    "opal_grid(): on the new engine every scenario is an opal_config object; %s %s not. Change",
    "a copy of the configuration of `x` with the verbs, for example",
    "low <- parameter_values(x$config, \"steepness\", init = 0.7), and give",
    "scenarios = list(base = x$config, low = low)."),
    .opal_enumerate(wrong, 10L, quote = TRUE), if (length(wrong) == 1L) "is" else "are"))
}

# The object of one of them, with the settings of a fit from `x`. A text of the set-up that an
# earlier scenario had is not repeated.
.opal_grid_object <- function(x, cfg, said) {
  setup <- .opal_say_once(opal_setup(cfg, engine = .opal_engine_of(x)), said, every = TRUE)
  opal_obj(setup, control = x$control, makeadfun_args = x$makeadfun_args,
           metadata = x$provenance$metadata)
}

#' Sample accepted members of an assessment grid
#' @param grid An `opal_grid` returned by [opal_grid()].
#' @param ... Arguments passed to [opal_mcmc()]. Use an explicit seed.
#' @return The grid with updated models and a `mcmc_passes` summary column.
#'   Failed fits are skipped, and failed sampling attempts remain in each model.
#'   A model in which nothing is estimated has no posterior: it is skipped with a
#'   message, and [opal_grid_draws()] then stops. An error in one member is a
#'   warning when an earlier member was sampled, whose draws are kept.
#' @details The draws are only in the returned grid, not in the checkpoints of
#'   [opal_grid()]: a run that is interrupted loses those of every member. For a
#'   long run sample the members one by one with [opal_mcmc()] and save each with
#'   [opal_save()].
#' @family assessment sensitivity
#' @export
opal_grid_mcmc <- function(grid, ...) {
  if (!inherits(grid, "opal_grid")) stop("Supply an opal_grid.")
  grid$summary$mcmc_passes <- FALSE
  said <- new.env()
  any_sampled <- FALSE
  for (i in seq_along(grid$models)) {
    model <- grid$models[[i]]
    label <- names(grid$models)[i]
    if (is.null(model)) next
    # NULL for a member that did not pass its check. One that cannot be read is an error here too.
    sampled <- tryCatch({
      checks <- .opal_name_member(summary(model)$checks, sprintf("scenario '%s'", label))
      if (identical(checks$fit, "passed")) {
        if (.opal_is_v7(model)) {
          .opal_inform("grid_mcmc_scenario", sprintf("opal_grid_mcmc(): scenario '%s' (%d of %d)",
                                                     label, i, length(grid$models)))
        }
        .opal_say_once(opal_mcmc(model, ...), said)
      }
    }, error = identity)
    if (is.null(sampled)) next
    # A member of a grid on the new engine can have been evaluated only.
    if (inherits(sampled, "opal_mcmc_nothing_estimated")) {
      .opal_inform("grid_mcmc_fixed", sprintf(paste(
        "opal_grid_mcmc(): nothing is estimated in the scenario '%s', so it has no posterior",
        "and is not sampled."), label))
      next
    }
    if (inherits(sampled, "opal_check_failed") && any_sampled) {
      # With stop_on_failure: its draws are kept as those of the others, with the check that failed.
      .opal_warn("grid_mcmc_failed", sprintf(paste(
        "opal_grid_mcmc(): the draws of scenario '%s' failed their check. They are kept:",
        "see summary(grid$models[[\"%s\"]])."), label, label))
      sampled <- sampled$object
    }
    if (inherits(sampled, "error")) {
      # Nothing is lost yet: a wrong argument, say, is the same for every member.
      if (!any_sampled) stop(sampled)
      .opal_warn("grid_mcmc_failed", sprintf(
        "opal_grid_mcmc(): scenario '%s' was not sampled: %s", label, conditionMessage(sampled)))
      next
    }
    # Without draws when the sampler failed.
    any_sampled <- any_sampled || !is.null(sampled$mcmc)
    grid$models[[i]] <- sampled
    grid$summary$mcmc_passes[i] <- identical(summary(grid$models[[i]])$checks$mcmc, "passed")
  }
  grid
}

#' Select balanced posterior draws from a model grid
#' @param grid An `opal_grid` with accepted posteriors in every member.
#' @param n_per_model Number of draws selected without replacement per model.
#' @param seed Reproducible selection seed, restored on exit.
#' @return A table of model, chain, iteration, retained draw index, and equal
#'   model weights. Selection is balanced across chains within each model,
#'   with any remainder allocated to the first chains. Models are not silently
#'   dropped, and equal model weighting is an explicit assumption.
#' @family assessment sensitivity
#' @export
opal_grid_draws <- function(grid, n_per_model, seed = 123L) {
  if (!inherits(grid, "opal_grid") || !length(grid$models)) stop("Supply a non-empty opal_grid.")
  if (length(n_per_model) != 1 || !is.finite(n_per_model) || n_per_model < 1 || n_per_model != floor(n_per_model)) stop("Supply a positive integer draw count.")
  .opal_grid_check_draws(grid$models)
  .opal_with_seed(seed, {
    out <- lapply(seq_along(grid$models), function(i) {
      x <- grid$models[[i]]
      ids <- .opal_posterior_context(x)$ids
      count <- rep(n_per_model %/% x$mcmc$chains, x$mcmc$chains)
      if (n_per_model %% x$mcmc$chains) count[seq_len(n_per_model %% x$mcmc$chains)] <- count[seq_len(n_per_model %% x$mcmc$chains)] + 1L
      selected <- unlist(lapply(seq_along(count), function(chain) {
        available <- which(ids$chain == chain)
        if (count[chain] > length(available)) stop("Insufficient retained draws for balanced selection.")
        available[sample.int(length(available), count[chain])]
      }))
      cbind(model = names(grid$models)[i], ids[selected, ], weight = 1 / (length(grid$models) * n_per_model))
    })
    do.call(rbind, out)
  })
}

# Before any draw is taken: every member has to have draws that passed their check. Only then whether a
# check is of an earlier version, so that the call to check them again runs.
.opal_grid_check_draws <- function(models) {
  for (name in names(models)) {
    x <- models[[name]]
    check <- if (!is.null(x)) {
      .opal_name_member(summary(x)$checks$mcmc, sprintf("scenario '%s'", name))
    }
    if (identical(check, "passed")) next
    stop("Every grid member requires a current passing posterior check; ",
         if (identical(check, "failed")) {
           sprintf("that of '%s' failed: see summary(grid$models[[\"%s\"]]).", name, name)
         } else sprintf("'%s' has none.", name), call. = FALSE)
  }
  old <- vapply(models, function(x) is.null(x$validation$mcmc$metrics$quantities), NA)
  # Checked here, which can take minutes for each member, that would be lost: the grid is not
  # returned.
  if (any(old)) {
    .opal_abort("grid_draws_check", sprintf(paste(
      "opal_grid_draws(): the draws of scenario %s were checked by an earlier version of opal, with",
      "other limits and without spawning biomass and depletion. Check them again:",
      "grid$models <- lapply(grid$models, opal_check, scope = \"mcmc\")"),
      .opal_enumerate(names(models)[old], quote = TRUE)))
  }
}
