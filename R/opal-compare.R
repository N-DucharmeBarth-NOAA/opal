# Comparing fitted objects (#213) ----------------------------------------------

# Per-fit columns from the fit and its stored opal_check() result, shared by
# opal_compare() and opal_multistart(). `fits` may contain NULL (a failed
# multi-start run), which gives NA. With `gradient_fallback`, a fit without a
# stored check takes max_gradient from its optimisation record (opal_compare);
# opal_multistart() keeps NA there. The gradient is the one that decides whether a fit converged:
# the largest of the parameters that no bound holds (`max_gradient_kkt`, #288); `at_bounds` is the
# number of those that one holds. A check stored before there was one has only the largest of all.
.opal_fit_columns <- function(fits, gradient_fallback = FALSE) {
  records <- lapply(fits, function(fit) fit$validation$fit)
  opt_value <- function(name, type) {
    vapply(fits, function(fit) if (is.null(fit)) type[NA_integer_] else
      as.vector(fit$fit$opt[[name]], typeof(type)), type)
  }
  metric <- function(name, type) {
    vapply(records, function(record) {
      value <- record$metrics[[name]]
      if (length(value) == 1L) as.vector(value, typeof(type)) else type[NA_integer_]
    }, type)
  }
  deciding <- function(o) .opal_scalar(o$max_gradient_kkt, .opal_scalar(o$max_gradient, NA_real_))
  max_gradient <- vapply(records, function(record) deciding(record$metrics), numeric(1))
  at_bounds <- vapply(records, function(record) {
    held <- record$metrics$at_bounds
    if (is.data.frame(held)) nrow(held) else NA_integer_
  }, integer(1))
  if (gradient_fallback) {
    unchecked <- vapply(records, is.null, logical(1))
    max_gradient[unchecked] <- vapply(fits[unchecked], function(fit) {
      o <- fit$fit$diagnostics$optimisation
      if (is.list(o)) deciding(o) else NA_real_
    }, numeric(1))
    at_bounds[unchecked] <- vapply(fits[unchecked], function(fit) {
      o <- fit$fit$diagnostics$optimisation
      if (is.list(o) && !is.null(o$max_gradient_kkt)) length(o$kkt_masked) else NA_integer_
    }, integer(1))
  }
  data.frame(
    objective = opt_value("objective", numeric(1)),
    convergence = opt_value("convergence", integer(1)),
    max_gradient = max_gradient, at_bounds = at_bounds,
    positive_hessian = metric("positive_hessian", logical(1)),
    check_passed = vapply(records, function(record) {
      if (is.null(record)) NA else isTRUE(record$passes)
    }, logical(1)),
    stringsAsFactors = FALSE)
}

# One value from a list, or `na` when it is absent or not a single value.
.opal_scalar <- function(value, na) {
  if (length(value) == 1L && !is.null(value)) as.vector(value, typeof(na)) else na
}

# One timing from a stored `elapsed`: `list(build, passes, total)` as opal_fit()
# stores it, or (hand-built fits attached with opal_attach_fit()) a plain
# number, which counts as the total. Any other shape gives NA_real_.
.opal_elapsed <- function(o, what = c("total", "build")) {
  what <- match.arg(what)
  e <- o$elapsed
  if (is.list(e)) e <- e[[what]] else if (what != "total") e <- NULL
  if (is.numeric(e) && !inherits(e, c("POSIXct", "difftime"))) {
    .opal_scalar(e, NA_real_)
  } else {
    NA_real_
  }
}

# The nlminb() passes of every phase (an unphased fit's own passes).
.opal_all_passes <- function(optimisation) {
  if (length(optimisation$phases)) {
    unlist(lapply(optimisation$phases, `[[`, "passes"), recursive = FALSE)
  } else optimisation$passes
}

# Columns from fit$diagnostics$optimisation; NA where a fit lacks them.
.opal_diagnostic_columns <- function(fits) {
  records <- lapply(fits, function(fit) {
    o <- fit$fit$diagnostics$optimisation
    if (is.list(o)) o else NULL
  })
  column <- function(f, na) vapply(records, function(o) {
    if (is.null(o)) na else .opal_scalar(f(o), na)
  }, na)
  evaluations <- function(i) column(function(o) {
    passes <- .opal_all_passes(o)
    if (!length(passes)) return(NULL)
    counts <- vapply(passes, function(p) .opal_scalar(p$evaluations[i], NA_real_), numeric(1))
    sum(counts)
  }, NA_real_)
  data.frame(
    n_passes = column(function(o) o$n_passes, NA_integer_),
    n_phases = column(function(o) if (length(o$phases)) length(o$phases) else 1L, NA_integer_),
    newton_steps = column(function(o) o$newton$steps, NA_integer_),
    newton_stopped = column(function(o) o$newton$stopped, NA_character_),
    max_gradient_opt = column(function(o) o$max_gradient, NA_real_),
    max_gradient_kkt = column(function(o) o$max_gradient_kkt, NA_real_),
    n_kkt_masked = column(function(o) {
      if (is.null(o$max_gradient_kkt)) NULL else length(o$kkt_masked)
    }, NA_integer_),
    elapsed_build = column(function(o) .opal_elapsed(o, "build"), NA_real_),
    elapsed_total = column(function(o) .opal_elapsed(o, "total"), NA_real_),
    fn_evals = evaluations(1L),
    gr_evals = evaluations(2L),
    # NA for a fit without opal_fit()'s record (a legacy fit, or custom
    # diagnostics from opal_attach_fit()); FALSE for one that did not retry.
    attach_retried = vapply(records, function(o) {
      if (is.list(o$attach) && is.logical(o$attach$retried)) {
        .opal_scalar(o$attach$retried, NA)
      } else if (!is.null(o$n_passes)) FALSE else NA
    }, logical(1)),
    stringsAsFactors = FALSE)
}

# Fitted opal_objs from `...` (or one list of them), named.
.opal_compare_inputs <- function(...) {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) &&
      !inherits(fits[[1L]], c("opal_obj", "opal_point"))) {
    fits <- fits[[1L]]
  }
  if (!length(fits)) stop("Supply at least one fitted opal_obj.", call. = FALSE)
  labels <- names(fits)
  if (is.null(labels)) labels <- rep("", length(fits))
  missing <- is.na(labels) | !nzchar(labels)
  labels[missing] <- paste0("fit_", seq_along(fits))[missing]
  if (anyDuplicated(labels)) stop("Fit names must be unique.", call. = FALSE)
  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    if (is.null(fit)) {
      stop("`", labels[[i]], "` is NULL (a failed start of opal_multistart() or scenario of opal_grid()?).", call. = FALSE)
    }
    if (!inherits(fit, "opal_obj")) {
      .opal_refuse_point(fits[[i]])
      stop("`", labels[[i]], "` is not an opal_obj.", call. = FALSE)
    }
    .opal_name_member(validate_opal_obj(fit), sprintf("`%s`", labels[[i]]))
    if (is.null(fit$fit$opt)) {
      stop("`", labels[[i]], "` is not fitted; run opal_fit() first.", call. = FALSE)
    }
  }
  stats::setNames(fits, labels)
}

#' Compare fitted assessments side by side
#'
#' Tabulates fits of the same model, e.g. from different starts, phase plans
#' or settings, with one row per fit (or per fit and phase).
#' @param ... Fitted `opal_obj`s, named (`opal_compare(one = a, two = b)`),
#'   or one named list of them, such as
#'   `opal_multistart(keep = "all")$fits`. Unnamed fits are called `fit_1`,
#'   `fit_2`, ...
#' @param what Column groups: `"fit"` and/or `"diagnostics"`, or `"phases"`
#'   on its own for one row per fit and phase; `"objective"` for the terms of
#'   the objective. See Details.
#' @param parameters Add the largest absolute difference of each fit's
#'   estimated parameters from the `reference` fit's, and which parameter it
#'   is. The fits must share a parameter layout, unless one of them was set up
#'   with `engine = "event_walk"` (see **Fits of both engines**). Not used with
#'   `what = "phases"`.
#' @param reference Index or name of the fit the parameter differences are
#'   measured against.
#' @return A data frame of class `opal_comparison` with a `fit` column.
#'   It is otherwise an ordinary data frame. With the default `what` the printed
#'   table has the columns `fit`, `objective`, `delta`, `n_par`, `check_passed`
#'   and `max_gradient`, those of `parameters = TRUE`, and `differs` where it
#'   names something; the data frame has all.
#' @details
#' `"fit"` gives `objective`; `delta`, the objective above the lowest among
#' the fits; `n_par`, the number of estimated fixed effects; `convergence`,
#' the `nlminb()` code; `max_gradient`, the maximum absolute gradient of the
#' parameters that no bound holds, by which [opal_check()] judges the fit, from
#' the stored check or, for a fit not checked, from its
#' optimisation record (`NA` without either); `at_bounds`, the number of parameters
#' that a bound holds, whose gradient is left out because it cannot become 0
#' (`summary()` of the fit names them); and `positive_hessian` and
#' `check_passed` from the stored check (`NA` if the fit was not checked).
#' These are the columns of [opal_multistart()]'s table, except that its
#' `max_gradient` is `NA` for unchecked fits.
#'
#' `"diagnostics"` reads `fit$diagnostics$optimisation` (see [opal_fit()]):
#' `n_passes`; `n_phases`; `newton_steps` (steps taken, also those that opal took
#' by itself) and
#' `newton_stopped`; `max_gradient_opt`, `max_gradient_kkt` and
#' `n_kkt_masked`, the maximum gradient, the KKT-masked maximum and the
#' number of masked parameters at the final point; `elapsed_build` and
#' `elapsed_total`; and `fn_evals` and `gr_evals`, the `nlminb()` objective
#' and gradient evaluations summed over every pass of every phase (the
#' Newton polish and checks not included); and `attach_retried`, whether
#' [opal_fit()]'s final attach was retried from the fitted random effects
#' (`NA` without an optimisation record). Values a fit does not have, e.g.
#' without Newton steps or attached with [opal_attach_fit()], are `NA`.
#'
#' `parameters = TRUE` adds `max_abs_par_diff` and `largest_diff`, the
#' expanded name of the parameter that differs most, in the order of
#' `fit$fit$opt$par` (e.g. `par_sel[2]` is its second estimated selectivity
#' parameter; `NA` when nothing differs). [opal_par_index()] converts it to
#' array notation (e.g. `par_sel[1, 2]`). `largest_diff_label` is always
#' there with `parameters = TRUE`: when the reference fit was made from a
#' configuration (`opal_obj(opal_setup(cfg))`) it names the parameter by its
#' label as in [opal_estimates()] (`B0`, `fishing_ll_1:peak`, from the
#' reference's record, which is also used for the other fits), and it is `NA`
#' otherwise. The differences stay on the engine scale.
#'
#' `"objective"` gives the seven weighted terms whose sum is the objective:
#' `prior`, `penalty` (on catch that is not there), `recruitment`,
#' `initial_recruitment`, `index`, `length_composition` and
#' `weight_composition`, at the fit. With random effects they are the terms at
#' the fitted effects, and their sum is not the objective. A term that the fit
#' does not have, or that has no weight, is `NA`. `comparable` says whether the
#' objective can be compared with that of the reference, and `differs` names
#' the terms and inputs that are others (see **Fits of both engines**), or, for
#' a fit that cannot be compared, those that are the reason; `NA` where none
#' is. Between fits of 0.2.0's engine alone they only inform: `delta` is given
#' as always.
#'
#' `"phases"` stacks [opal_phase_records()] of each fit, with a `fit` column.
#'
#' @section Fits of both engines:
#' When a fit was set up with `engine = "event_walk"` (see [opal_setup()]), the
#' table has the `engine` of each fit, and the printed table names the engine,
#' the rules and the forms of the curves in which the fits differ (attribute
#' `rules`; for two fits of the 0.2.0 engine only the rule for the CV of length
#' outside the reference ages, in which they can differ; `"(unknown)"` for the selectivities of a fit that does not name
#' them).
#'
#' `delta` is then:
#' * `NA` where the fits have other observations (values, years and steps,
#'   series and fleets, the edges of bins, the proportions of a composition),
#'   another distribution or constant for them, or other random effects.
#'   Compositions with another rule for the fish outside their bins (`tails`)
#'   have another distribution, if one of the two models has such fish and
#'   leaves them out;
#' * given with a note where the observations are the same, but the weights
#'   (`lambda`, input sample sizes and their caps and variance adjustments, SDs
#'   of an index), the priors, the number of deviations that their density
#'   counts (under the default preset not the fixed ones), the rule of the penalty
#'   on catch that is not there, the catches, a fixed `sigma_r` or the bias
#'   adjustments are others. It is then not only a difference in fit;
#' * given without a note where none of these differ. A difference in the model
#'   itself (its forms, its rules for spawning or length, its selectivity) is
#'   what a comparison is for and is not noted, nor are two rules for the
#'   penalty where it is at most 1e-10 in both fits.
#'
#' The note and the reason are in one message (`opal_compare_objective`) and in
#' the column `differs`. The default and the legacy preset have no `delta` when
#' there are compositions: they add the constant to the proportions and to the
#' numbers. The Dirichlet-multinomial of 0.2.0 and of the legacy preset takes
#' whole fish: with another sample size, or beside a fit without that rounding,
#' proportions that are equal within it count as the same observations, and the note says that the
#' observations may differ too. Of a fit that was not made from a
#' configuration, the years, series and fleets are not known and are not
#' compared.
#'
#' `parameters = TRUE` then finds each estimate in the reference by its label in
#' [opal_estimates()] and adds `n_compared`, how many there were. An estimate
#' that only one of two fits has, or that has another unit in each, is not
#' compared, and a message (`opal_compare_estimates`) names it. The
#' differences are on the engine scale of the reference.
#' @family assessment workflow
#' @examples
#' \donttest{
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
#' one <- opal_fit(assessment, newton_steps = 5L)
#' phased <- opal_update(opal_build(assessment),
#'   phases = opal_phases(opal_build(assessment), par_sel = 2, rdev_y = 2))
#' two <- opal_fit(phased, newton_steps = 5L)
#' opal_compare(`one phase` = one, `two phases` = two, parameters = TRUE)
#' opal_compare(`two phases` = two, what = "phases")
#' }
#' @export
opal_compare <- function(..., what = c("fit", "diagnostics"), parameters = FALSE,
                         reference = 1L) {
  fits <- .opal_compare_inputs(...)
  if (!is.character(what) || !length(what) || anyNA(what) ||
      length(setdiff(what, c("fit", "diagnostics", "objective", "phases")))) {
    stop("`what` must be \"fit\", \"diagnostics\" and/or \"objective\", or \"phases\".",
         call. = FALSE)
  }
  what <- unique(what)
  if ("phases" %in% what && length(what) > 1L) {
    stop("Use what = \"phases\" on its own: it has one row per fit and phase.",
         call. = FALSE)
  }
  .opal_obj_flag(parameters, "parameters")
  labels <- names(fits)
  if (is.character(reference) && length(reference) == 1L && reference %in% labels) {
    reference <- match(reference, labels)
  }
  if (!is.numeric(reference) || length(reference) != 1L || !is.finite(reference) ||
      reference != round(reference) || reference < 1 || reference > length(fits)) {
    stop("`reference` must be the index or name of one of the fits.", call. = FALSE)
  }
  reference <- as.integer(reference)

  if (identical(what, "phases")) {
    if (parameters) stop("`parameters` is not used with what = \"phases\".", call. = FALSE)
    records <- lapply(fits, opal_phase_records)
    out <- data.frame(fit = rep(labels, vapply(records, nrow, integer(1))),
                      stringsAsFactors = FALSE)
    for (name in names(records[[1L]])) {
      values <- lapply(records, `[[`, name)
      values <- unname(values)
      out[[name]] <- if (is.list(values[[1L]])) do.call(c, values) else unlist(values)
    }
    return(structure(out, class = c("opal_comparison", "data.frame"),
                     what = what, reference = labels[[reference]]))
  }

  out <- data.frame(fit = labels, stringsAsFactors = FALSE)
  # Only the new engine's fits come with other rules, data tables and orders of parameters.
  new <- any(vapply(fits, .opal_is_v7, NA))
  if (new) out <- cbind(out, engine = vapply(fits, .opal_engine_of, ""))
  compared <- if (new && "fit" %in% what || "objective" %in% what) {
    .opal_compare_objectives(fits, reference)
  } else {
    # The objective is not read, but a fit that the engine reads otherwise now stops here too.
    for (fit in fits) if (.opal_is_v7(fit)) .opal_check_engine_inputs(fit)
  }
  if ("fit" %in% what) {
    columns <- .opal_fit_columns(fits, gradient_fallback = TRUE)
    out$objective <- columns$objective
    comparable <- if (new) compared$comparable else rep(TRUE, length(fits))
    out$delta <- columns$objective - min(columns$objective[comparable])
    out$delta[!comparable] <- NA
    out$n_par <- vapply(fits, function(f) length(f$fit$opt$par), integer(1))
    out <- cbind(out, columns[c("convergence", "max_gradient", "at_bounds",
                                "positive_hessian", "check_passed")])
  }
  if ("diagnostics" %in% what) out <- cbind(out, .opal_diagnostic_columns(fits))
  if ("objective" %in% what) out <- cbind(out, compared$values)
  if (!is.null(compared)) out <- cbind(out, compared[c("comparable", "differs")])
  if (new && !is.null(compared)) .opal_inform_objectives(compared, labels, reference,
                                                         !("objective" %in% what))
  if (parameters && new) {
    out <- cbind(out, .opal_compare_estimates(fits, reference))
  } else if (parameters) {
    ref <- fits[[reference]]$fit$opt$par
    # Equal opt$par names are not enough: two maps can estimate as many
    # levels of a parameter on different array elements. Compare which array
    # elements each estimated parameter stands for (#214 review).
    layout <- function(fit) .opal_par_elements(fit)[c("array", "opt")]
    ref_layout <- layout(fits[[reference]])
    differences <- lapply(seq_along(fits), function(i) {
      par <- fits[[i]]$fit$opt$par
      if (!identical(names(par), names(ref)) || !identical(layout(fits[[i]]), ref_layout)) {
        stop("`", labels[[i]], "` and the reference `", labels[[reference]],
             "` have different parameter layouts.", call. = FALSE)
      }
      d <- abs(as.numeric(par) - as.numeric(ref))
      worst <- if (any(d > 0)) .opal_expand_parameter_names(names(par))[which.max(d)] else
        NA_character_
      # A fit with no estimated fixed effects (e.g. from opal_profile()).
      list(max = if (length(d)) max(d) else 0, name = worst)
    })
    out$max_abs_par_diff <- vapply(differences, `[[`, numeric(1), "max")
    out$largest_diff <- vapply(differences, `[[`, character(1), "name")
    # The element is also named from the configuration (CONFIG-SPEC 5.12a) by the reference
    # fit's record ("<version>:<slot>", "B0", ...). The column is always there with `parameters =
    # TRUE` (NA where it does not apply), so the schema depends on the arguments only. The
    # differences stay on the engine scale.
    named <- .opal_sel_labels(fits[[reference]])
    out$largest_diff_label <- if (is.null(named)) NA_character_ else
      unname(named[out$largest_diff])
  }
  rownames(out) <- NULL
  structure(out, class = c("opal_comparison", "data.frame"), what = what,
            reference = labels[[reference]],
            rules = if (new) .opal_compare_rules(fits) else .opal_compare_cv_rule(fits))
}

# The list columns (par, active) left out of printed tables. `digits = 6` and
# `row.names = FALSE` are defaults the caller's print options override.
.opal_print_table <- function(x, ...) {
  dropped <- names(x)[vapply(x, is.list, logical(1))]
  table <- data.frame(lapply(unclass(x)[setdiff(names(x), dropped)], identity),
                      stringsAsFactors = FALSE, check.names = FALSE)
  dots <- list(...)
  defaults <- list(digits = 6, row.names = FALSE)
  do.call(print, c(list(table), defaults[setdiff(names(defaults), names(dots))], dots))
  if (length(dropped)) {
    cat("(list columns not shown: ", paste(dropped, collapse = ", "), ")\n", sep = "")
  }
}

#' @rdname opal_compare
#' @param x An `opal_comparison`.
#' @export
print.opal_comparison <- function(x, ...) {
  n <- length(unique(x$fit))
  # Subsetting with `[` drops the attributes; the header then omits them.
  reference <- attr(x, "reference")
  cat("<opal_comparison> ", n, if (n == 1L) " fit" else " fits",
      if (length(reference) == 1L && !identical(attr(x, "what"), "phases")) {
        paste0("; reference: ", reference)
      }, "\n", sep = "")
  .opal_print_rules(attr(x, "rules"))
  # The default table says most of the optimiser. Columns that were asked for are all shown.
  shown <- names(x)
  if (identical(attr(x, "what"), c("fit", "diagnostics"))) {
    shown <- intersect(c("fit", "objective", "delta", "n_par", "check_passed", "max_gradient",
                         "max_abs_par_diff", "largest_diff", "largest_diff_label", "n_compared",
                         "differs"), shown)
    for (name in c("largest_diff_label", "differs")) {
      if (all(is.na(x[[name]]))) shown <- setdiff(shown, name)
    }
  }
  .opal_print_table(unclass(x)[shown], ...)
  if (all(c("delta", "differs") %in% shown) && !all(is.na(x$differs))) {
    cat("Where `differs` names something, `delta` is not only a difference in fit, or is NA: see",
        "?opal_compare.\n")
  }
  hidden <- length(x) - length(shown)
  if (hidden) cat("(", hidden, " more columns in the data frame: see names())\n", sep = "")
  invisible(x)
}

#' Phase records of a fit
#'
#' One row per estimation phase of a fitted `opal_obj` (see [opal_fit()]).
#' @param x A fitted `opal_obj`.
#' @return A data frame of class `opal_phase_records`: `phase`; `free`, the
#'   parameters with any element free (comma-separated); `n_free`, the
#'   number of free estimated fixed effects; `objective`, `max_gradient` and
#'   `max_gradient_kkt`; `n_passes`; `elapsed` (seconds); and the list
#'   columns `par`, the full parameter vector named like `x$fit$opt$par`, and
#'   `active`, `TRUE` where an element was free in the phase. So
#'   `records$par[[1]][!records$active[[1]]]` gives the values phase 1 held.
#' @details
#' For a phased fit the rows are the stored records: values at the end of
#' each phase's `nlminb()` passes, before any Newton polish (for a
#' random-effect fit, the last phase's gradient is the final point's). A fit
#' in one phase gives one row describing the whole fit at its final point;
#' values its record lacks (e.g. a fit attached with [opal_attach_fit()])
#' are `NA`.
#' @family assessment workflow
#' @seealso [opal_compare()] with `what = "phases"` to stack several fits.
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' opal_phase_records(assessment)
#' @export
opal_phase_records <- function(x) {
  validate_opal_obj(x)
  if (is.null(x$fit$opt)) stop("`x` is not fitted; run opal_fit() first.", call. = FALSE)
  o <- x$fit$diagnostics$optimisation
  if (!is.list(o)) o <- NULL   # custom diagnostics from opal_attach_fit()
  opt <- x$fit$opt
  if (length(o$phases)) {
    records <- o$phases
    one <- function(name, na) vapply(records, function(r) .opal_scalar(r[[name]], na), na)
    out <- data.frame(
      phase = one("phase", NA_integer_),
      free = vapply(records, function(r) paste(r$free, collapse = ", "), character(1)),
      n_free = one("n_free", NA_integer_),
      objective = one("objective", NA_real_),
      max_gradient = one("max_gradient", NA_real_),
      max_gradient_kkt = one("max_gradient_kkt", NA_real_),
      n_passes = vapply(records, function(r) length(r$passes), integer(1)),
      elapsed = vapply(records, .opal_elapsed, numeric(1), what = "total"),
      stringsAsFactors = FALSE)
    out$par <- lapply(records, `[[`, "par")
    out$active <- lapply(records, `[[`, "active")
  } else {
    set <- .opal_phase_sets(NULL, x$parameters, x$map, x$random)[[1L]]
    out <- data.frame(
      phase = 1L,
      free = paste(.opal_phases_free_names(set), collapse = ", "),
      n_free = length(opt$par),
      objective = as.numeric(opt$objective),
      max_gradient = .opal_scalar(o$max_gradient, NA_real_),
      max_gradient_kkt = .opal_scalar(o$max_gradient_kkt, NA_real_),
      n_passes = .opal_scalar(o$n_passes, NA_integer_),
      elapsed = .opal_elapsed(o, "total"),
      stringsAsFactors = FALSE)
    out$par <- list(opt$par)
    out$active <- list(stats::setNames(rep(TRUE, length(opt$par)), names(opt$par)))
  }
  structure(out, class = c("opal_phase_records", "data.frame"))
}

#' @rdname opal_phase_records
#' @param ... Passed to [print.data.frame()].
#' @export
print.opal_phase_records <- function(x, ...) {
  cat("<opal_phase_records> ", nrow(x), if (nrow(x) == 1L) " phase" else " phases",
      "\n", sep = "")
  .opal_print_table(x, ...)
  invisible(x)
}
