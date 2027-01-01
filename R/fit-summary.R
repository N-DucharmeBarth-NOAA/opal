# The one-page report of a fit (#398) --------------------------------------------------------

#' One page on a fit
#'
#' What to read first after a fit, in the order in which to judge it: the model, whether the fit
#' converged, which parameters need attention, what each data set adds to the objective, the parameters,
#' and last the size of the stock.
#'
#' The report only collects what other functions calculate and evaluates the model for that. It
#' does not optimise anything. Standard errors are the part that can take time: `se = FALSE`
#' leaves them out. The fit to the data itself is best seen in plots: [plot_composition()],
#' [plot_mean_size()] and [plot_cpue()].
#'
#' **Parameters that need attention** are those at a bound, with a gradient above the tolerance of
#' [opal_check()], without a standard error although others have one, and those that are very
#' uncertain: a standard error above the estimate itself, for a parameter that can only be positive and is no
#' share between 0 and 1.
#' For a fit with a configuration, so are estimated selectivity curves that leave the grid of
#' lengths or ages, with the text of [opal_setup()].
#' Deviations are looked at too, also when they are not in the table.
#'
#' **The size of the stock** comes last and is no part of the judgement of a fit. For a fit of the new
#' engine the standard errors are those that it has (`opal_update(x, outputs = x$config$outputs)`
#' calculates them).
#'
#' @param x A fitted [opal_obj()].
#' @param se Whether to calculate standard errors of the parameters.
#' @param fixed,deviations,random Rows of the parameter table, as in [opal_estimates()]. Deviations are
#'   left out unless asked for, so that the report stays one page.
#' @param object The value of `opal_fit_summary()`; `x` in `print()`.
#' @param ... Not used.
#' @return A list (class `opal_fit_summary`) that prints as a page, with the parts
#'   `model`, `convergence`, `attention` (a data frame of `label` and `why`), `objective`
#'   ([opal_data_weights()], or for a fit with random effects the named terms), `parameters`
#'   ([opal_estimates()]), `notes` (why standard errors are missing) and `stock` (a data frame).
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' opal_fit_summary(assessment, se = FALSE)
#' @export
opal_fit_summary <- function(x, se = TRUE, fixed = FALSE, deviations = FALSE, random = TRUE) {
  validate_opal_obj(x)
  if (!isTRUE(se) && !isFALSE(se)) {
    .opal_abort("fit_summary_argument", "opal_fit_summary(): `se` must be TRUE or FALSE.")
  }
  if (is.null(x$fit$opt)) {
    .opal_abort("fit_summary_argument", "opal_fit_summary(): `x` has no fit; run opal_fit() first.")
  }
  said <- character()
  # Why there are no standard errors belongs on the page.
  all <- withCallingHandlers(
    opal_estimates(x, sdreport = if (se) NULL else FALSE, fixed = TRUE),
    opal_condition = function(c) {
      if (!inherits(c, "message")) return()
      said <<- c(said, trimws(conditionMessage(c)))
      invokeRestart("muffleMessage")
    })
  full <- as.data.frame(all)
  class(full) <- "data.frame"
  parameters <- .opal_estimates_choose(if (fixed) full else full[full$status != "fixed", ],
                                       deviations, random)
  structure(list(
    model = .opal_summary_model(x, full), convergence = .opal_summary_convergence(x, full),
    attention = .opal_summary_attention(x, full), objective = .opal_summary_objective(x),
    parameters = parameters, notes = said, stock = .opal_summary_stock(x)),
    class = c("opal_fit_summary", "list"))
}

.opal_summary_model <- function(x, parameters) {
  meta <- .opal_plot_meta(x)
  new <- .opal_is_v7(x)
  steps <- if (!is.null(meta)) {
    sprintf("%d to %d, %s", min(meta$calendar$year), max(meta$calendar$year),
            if (meta$per_year == 1L) "annual steps" else paste(meta$per_year, "steps a year"))
  } else {
    d <- .opal_data_of(x)
    sprintf("%d to %d", as.integer(d$first_yr), as.integer(d$last_yr))
  }
  name <- x$provenance$metadata$label %||% x$provenance$metadata$name
  list(name = if (is.character(name)) name[1L] else NA_character_, years = steps,
       fleets = if (!is.null(meta)) meta$fleet_labels else seq_len(.opal_data_of(x)$n_fishery),
       engine = .opal_engine_of(x), version = as.character(utils::packageVersion("opal")),
       estimated = sum(parameters$status == "estimated"), random = sum(parameters$status == "random"),
       fixed = sum(parameters$status == "fixed" & !grepl("^unused_", parameters$slot)),
       curves = if (new) .opal_forms_text(.opal_curve_forms(x)) else NA_character_)
}

# From the stored check; nothing is checked here.
.opal_summary_convergence <- function(x, table) {
  s <- summary(x)
  m <- .opal_estimates_record(x)$metrics
  list(check = s$checks$fit, failed_on = s$failed_on,
       max_gradient = m$max_gradient_kkt %||% NA_real_,
       positive_hessian = m$positive_hessian %||% NA, n_at_bound = length(s$at_bounds),
       # Without a check or standard errors nothing may be known of the gradient.
       gradient_known = any(!is.na(table$gradient)), mcmc = s$checks$mcmc)
}

.opal_summary_attention <- function(x, table) {
  out <- .opal_estimates_attention(table)
  est <- table$status != "fixed"
  known <- est & !is.na(table$se)
  # Some have a standard error and this one not.
  none <- est & is.na(table$se) & any(known)
  # Only values that cannot be 0 or less have a relative error; that of a share near 0 says nothing.
  positive <- (table$lower >= 0 & table$upper > 1) %in% TRUE
  wide <- known & positive & table$se > abs(table$estimate)
  more <- data.frame(label = c(table$label[none], table$label[wide]),
                     why = c(rep("no standard error", sum(none)), sprintf(
                       "very uncertain: %s, standard error %s", formatC(table$estimate[wide], digits = 3L),
                       formatC(table$se[wide], digits = 3L))))
  out <- rbind(out, more[!more$label %in% out$label, , drop = FALSE], .opal_summary_off_grid(x))
  row.names(out) <- NULL
  out
}

# What opal_setup() says of a selectivity curve that leaves the grid of lengths or ages (#390),
# at the estimates.
.opal_summary_off_grid <- function(x) {
  none <- data.frame(label = character(), why = character())
  if (!inherits(x$config, "opal_config")) return(none)
  cfg <- tryCatch(suppressWarnings(suppressMessages(init_from(x$config, x))),
                  error = function(e) NULL)
  if (is.null(cfg)) return(none)
  p <- cfg$parameters
  sel <- p$parameter == "selectivity"
  key <- .opal_key(p$quantity, p$version)
  # A curve that is fixed was the user's choice, and opal_setup() spoke of it.
  cfg$parameters <- p[sel & key %in% key[sel & p$estimate], , drop = FALSE]
  text <- character()
  tryCatch(withCallingHandlers(
    .opal_setup_check_selectivity(cfg, function(...) NULL),
    message = function(c) {
      text <<- c(text, trimws(conditionMessage(c)))
      invokeRestart("muffleMessage")
    }), error = function(e) NULL)
  if (!length(text)) return(none)
  data.frame(label = "selectivity", why = text)
}

.opal_summary_objective <- function(x) {
  if (!.opal_obj_has_random(x)) {
    out <- opal_data_weights(x)
    # On the engine of 0.2.0 the fleets and indices have numbers; the fit may know their names.
    names <- if (!.opal_is_v7(x)) .opal_diagnostic_names(x)
    for (what in c("fleet", "index")) {
      k <- grep(sprintf("^%s_[0-9]+$", what), out$target)
      if (is.null(names) || !length(k)) next
      number <- as.integer(sub("^.*_", "", out$target[k]))
      out$target[k] <- names[[c(fleet = "fleet_labels", index = "index")[[what]]]][number]
    }
    return(out)
  }
  # The marginal objective is not a sum of terms; these are at the modes.
  if (.opal_is_v7(x)) opal_report(x)$objective_terms
}

.opal_summary_stock <- function(x) {
  if (!.opal_is_v7(x)) return(.opal_summary_stock_old(x))
  d <- get_ssb(x)
  last <- max(d$step)
  se <- function(quantity) {
    s <- .opal_plot_stored_se(x, quantity)
    if (is.null(s)) NA_real_ else unname(s[as.character(last)])
  }
  of <- function(quantity) d$value[d$quantity == quantity & d$step == last]
  B0 <- .opal_object_pass(x)$B0
  unit <- d$units[1L]
  year <- d$year[d$step == last][1L]
  rows <- list(
    if (!is.null(B0)) data.frame(quantity = "Unfished spawning output (B0)", year = NA_integer_,
                                 units = unit, value = B0, se = NA_real_),
    data.frame(quantity = "Spawning output", year = year, units = unit,
               value = of("spawning_biomass"), se = se("spawning_biomass")),
    data.frame(quantity = "Spawning output / B0", year = year, units = NA_character_,
               value = of("static_depletion"), se = se("static_depletion")),
    data.frame(quantity = "Spawning output / that without fishing", year = year, units = NA_character_,
               value = of("dynamic_depletion"), se = se("dynamic_depletion")))
  do.call(rbind, rows)
}

# The engine of opal 0.2.0 numbers its steps, so the last one has no year.
.opal_summary_stock_old <- function(x) {
  r <- opal_report(x)
  last <- utils::tail(as.vector(r$spawning_biomass_y), 1L)
  B0 <- as.vector(r$B0)[1L]
  data.frame(quantity = c("Unfished spawning output (B0)", "Spawning output, last step",
                          "Spawning output / B0, last step"),
             year = NA_integer_, units = NA_character_, value = c(B0, last, last / B0), se = NA_real_)
}

#' @rdname opal_fit_summary
#' @export
print.opal_fit_summary <- function(x, ...) {
  line <- function(...) cat(strwrap(paste0(...), width = 78, exdent = 4), sep = "\n")
  head <- function(text) cat("\n", text, "\n", sep = "")
  m <- x$model
  cat("Fit of ", if (is.na(m$name)) "an opal model" else m$name, "\n", sep = "")
  line(m$years, "; ", length(m$fleets), if (length(m$fleets) == 1L) " fleet" else " fleets", " (",
       .opal_enumerate(m$fleets, 6L), ")")
  line(m$estimated, " parameters estimated, ", if (m$random) paste0(m$random, " random effects, "),
       m$fixed, " fixed; engine ", m$engine, ", opal ", m$version)

  head("Convergence")
  cv <- x$convergence
  line("Check: ", cv$check, if (length(cv$failed_on)) paste0(", on ", paste(cv$failed_on, collapse = "; ")))
  if (!is.na(cv$max_gradient)) {
    line("Largest gradient ", format(signif(cv$max_gradient, 2)), "; Hessian ",
         if (isTRUE(cv$positive_hessian)) "positive definite" else "not positive definite",
         "; ", if (cv$n_at_bound) cv$n_at_bound else "none", " at a bound")
  }

  head("Parameters that need attention")
  a <- x$attention
  if (nrow(a)) {
    shown <- utils::head(a, 10L)
    for (i in seq_len(nrow(shown))) line("  ", shown$label[i], ": ", shown$why[i])
    if (nrow(a) > 10L) line("  and ", nrow(a) - 10L, " more")
  } else cat(if (cv$gradient_known) "None\n" else "None found\n")
  if (!cv$gradient_known) {
    line("Gradients and estimates at a bound are not known here: run opal_check() on the fit.")
  }

  head("Objective")
  if (is.data.frame(x$objective)) cat(.opal_summary_objective_lines(x$objective), sep = "\n") else if (is.null(x$objective)) {
    line("Not split into terms for a fit with random effects.")
  } else {
    line("Terms at the modes of the random effects; the marginal objective is not their sum.")
    cat(sprintf("  %-22s %s", names(x$objective), format(round(x$objective, 2), nsmall = 2)), sep = "\n")
  }

  head("Parameters")
  cat(.opal_estimates_lines(x$parameters), sep = "\n")
  for (note in x$notes) line(note)

  head("Size of the stock")
  s <- x$stock
  value <- ifelse(abs(s$value) >= 100, format(round(s$value), big.mark = ",", trim = TRUE),
                  format(round(s$value, 3), nsmall = 3, trim = TRUE))
  cat(sprintf("  %-46s %s%s%s",
              paste0(s$quantity, ifelse(is.na(s$year), "", paste0(", ", s$year))), value,
              ifelse(is.na(s$units), "", paste0(" ", s$units)),
              ifelse(is.na(s$se), "", paste0(" (standard error ", format(signif(s$se, 2),
                big.mark = ",", trim = TRUE, drop0trailing = TRUE), ")"))), sep = "\n")
  invisible(x)
}

# The columns of opal_data_weights() that fit a line of the page.
.opal_summary_objective_lines <- function(x) {
  number <- function(v) ifelse(is.na(v), "", format(round(v, 1), nsmall = 1, trim = TRUE))
  d <- data.frame(component = x$component, target = ifelse(is.na(x$target), "", x$target),
                  value = number(x$nll), share = sprintf("%.1f%%", 100 * x$share),
                  input_n = number(x$input_n), effective_n = number(x$effective_n))
  names(d)[5:6] <- c("input n", "effective n")
  if (all(is.na(x$input_n))) d <- d[1:4]
  cells <- vapply(seq_along(d), function(j) {
    v <- c(names(d)[j], d[[j]])
    formatC(v, width = max(nchar(v)), flag = if (j < 3L) "-" else "")
  }, character(nrow(d) + 1L))
  c(sub(" +$", "", apply(cells, 1L, paste, collapse = "  ")),
    sprintf("Total %s", number(attr(x, "objective"))))
}
