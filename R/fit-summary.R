# The one-page report of a fit (#398) --------------------------------------------------------

#' One page on a fit
#'
#' What to read first after a fit, in the order in which to judge it: the model and what it assumes, whether
#' the fit converged, which parameters need attention, how well each data set is fitted, the
#' objective and the parameters, and last the size of the stock.
#'
#' The report only collects what other functions calculate and evaluates the model for that. It
#' does not optimise anything. Standard errors are the part that can take time: `se = FALSE`
#' leaves them out.
#'
#' **Parameters that need attention** are estimates
#'
#' * at a bound, or with a gradient above the tolerance of [opal_check()];
#' * in a combination that the data cannot estimate, when the Hessian is not positive definite, as
#'   [opal_check()] found them;
#' * without a standard error although others have one;
#' * that are very uncertain. The standard error is then above the estimate itself for a value that can
#'   only be positive, above 0.3 for a share between 0 and 1 (any value between them has 0.29), or above a
#'   quarter of the range of lengths or ages for a place on it, such as `l50`;
#' * of a selectivity curve that leaves the range of lengths or ages, with the text of [opal_setup()].
#'
#' Deviations and selectivity are looked at too when they are not in the table. Without standard errors, as
#' with `se = FALSE` or with an estimate at its bound, uncertain estimates cannot be named, and the page
#' says so.
#'
#' **Fit to the data.** One line for each data set:
#'
#' * for an index the standard deviation of its standardised residuals, `log(observed / expected)` over the
#'   standard deviation in the likelihood, and its extra standard deviation where that is estimated;
#' * for compositions the variance of the standardised differences between observed and expected mean
#'   size, as [get_mean_size_fit()] has it with `by = "fleet"`, and `theta`.
#'
#' Both are near 1 when the data scatter as much as the likelihood says. Above 1 they fit worse than
#' that. Below 1 they are closer to the model than that, as when the recruitment deviations follow the data
#' or the standard deviation given with the data is too large. With an estimated extra standard deviation or
#' `theta` they are near 1 by the estimate.
#'
#' These are plain residuals at the fit, no test: the estimates were chosen to make them small, so that they
#' can be below 1 in a model that is right. The test is that of one-step-ahead residuals, [opal_osa()]. One number
#' cannot show a misfit over time or at some sizes either: see [plot_cpue()], [plot_mean_size()] and
#' [plot_composition()].
#'
#' **The size of the stock** comes last, because it is no part of the judgement of a fit. For a fit of the new
#' engine the standard errors are those that it has (`opal_update(x, outputs = x$config$outputs)`
#' calculates them). [get_ssb()] and [plot_biomass_spawning()] have all years.
#'
#' @param x A fitted [opal_obj()]; for `print()` the value of `opal_fit_summary()`.
#' @param se Whether to calculate standard errors of the parameters.
#' @param fixed,deviations,random Rows of the parameter table, as in [opal_estimates()]. Deviations are
#'   left out unless asked for, so that the report stays short.
#' @param selectivity Whether to keep the parameters of selectivity in the table. Curves are
#'   best seen in a plot, and a model with many fleets has many of them.
#' @param ... Not used.
#' @return A list (class `opal_fit_summary`) that prints as a page, with the parts
#'   `model`, `convergence`, `attention` (a data frame of `label` and `why`), `data_fit` (the data frames
#'   `index` and `compositions`), `objective` ([opal_data_weights()], or for a fit with random effects
#'   the named terms), `parameters` ([opal_estimates()]), `notes` (why standard errors are
#'   missing) and `stock` (a data frame).
#' @family assessment workflow
#' @examples
#' assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
#'                                    package = "opal"))
#' opal_fit_summary(assessment, se = FALSE)
#' @export
opal_fit_summary <- function(x, se = TRUE, fixed = FALSE, deviations = FALSE, random = TRUE,
                             selectivity = FALSE) {
  validate_opal_obj(x)
  for (argument in c("se", "selectivity")) {
    value <- get(argument)
    if (!isTRUE(value) && !isFALSE(value)) {
      .opal_abort("fit_summary_argument", sprintf("opal_fit_summary(): `%s` must be TRUE or FALSE.",
                                                  argument))
    }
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
                                       deviations, random, selectivity)
  structure(list(
    model = .opal_summary_model(x, full), convergence = .opal_summary_convergence(x, full),
    attention = .opal_summary_attention(x, full), data_fit = .opal_summary_data(x, full),
    objective = .opal_summary_objective(x), parameters = parameters, notes = said,
    stock = .opal_summary_stock(x)),
    class = c("opal_fit_summary", "list"))
}

.opal_summary_model <- function(x, parameters) {
  meta <- .opal_plot_meta(x)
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
       fixed = sum(parameters$status == "fixed" & !grepl("^unused_", parameters$slot) &
                     !.opal_summary_unused(x, parameters)),
       assumed = .opal_summary_assumed(x, parameters, meta))
}

# Without a configuration, the places of `par_sel` that a logistic curve has no use for: all but
# the first two of its row.
.opal_summary_unused <- function(x, table) {
  n <- if (!.opal_is_v7(x)) NROW(x$parameters$par_sel) else 0L
  here <- is.na(table$parameter) & table$internal == "par_sel"
  if (!n || !any(here)) return(rep(FALSE, nrow(table)))
  fleet <- (table$place - 1L) %% n + 1L
  here & (table$place - 1L) %/% n >= 2L &
    .opal_data_of(x)$sel_type_f[fleet] %in% .opal_form_codes("selectivity_length")[["logistic"]]
}

# What the model assumes of the productivity of the stock: steepness, natural mortality and
# sigma_r where they are not estimated, as text by name.
.opal_summary_assumed <- function(x, table, meta) {
  p <- x$fit$parameters
  out <- c(steepness = "log_h", sigma_r = "log_sigma_r")
  out <- vapply(out, function(name) {
    fixed <- table$internal == name & table$status == "fixed"
    if (length(p[[name]]) == 1L && any(fixed)) .opal_estimates_number(exp(p[[name]])) else ""
  }, "")
  M <- if (.opal_is_v7(x)) {
    inputs <- .opal_object_inputs(x)
    unlist(lapply(.opal_engine_curves(p, inputs)$biology, function(b) b$natural_mortality))
  } else opal_report(x)$M_a
  # Of a year, where the length of a step is known.
  M <- .opal_estimates_number(range(as.vector(M)) / (meta$dt %||% 1))
  M <- paste0(paste(unique(M), collapse = " to "), if (is.null(meta)) " per step" else " per year")
  out <- c(out["steepness"], "natural mortality" = M, out["sigma_r"])
  out[nzchar(out)]
}

# From the stored check; nothing is checked here.
.opal_summary_convergence <- function(x, table) {
  s <- summary(x)
  m <- .opal_estimates_record(x)$metrics
  estimated <- table$status == "estimated"
  list(check = s$checks$fit, failed_on = s$failed_on,
       max_gradient = m$max_gradient_kkt %||% NA_real_,
       positive_hessian = m$positive_hessian %||% NA, n_at_bound = length(s$at_bounds),
       # Without a check or standard errors nothing may be known of the gradient.
       gradient_known = any(!is.na(table$gradient)) || !any(estimated),
       se_known = !any(table$status != "fixed") || any(!is.na(table$se)),
       held = any(table$at_bound %in% TRUE),
       mcmc = s$checks$mcmc)
}

.opal_summary_attention <- function(x, table) {
  est <- table$status != "fixed"
  known <- est & !is.na(table$se)
  # Some have a standard error and this one not.
  none <- est & is.na(table$se) & any(known)
  limit <- .opal_summary_se_limit(x, table)
  wide <- (known & table$se > limit) %in% TRUE
  more <- data.frame(label = c(table$label[none], table$label[wide]),
                     why = c(rep("no standard error", sum(none)), sprintf(
                       "very uncertain: %s, standard error %s", .opal_estimates_number(table$estimate[wide]),
                       .opal_estimates_number(table$se[wide]))))
  out <- rbind(.opal_estimates_attention(table), .opal_summary_not_estimable(x, table))
  out <- rbind(out, more[!more$label %in% out$label, , drop = FALSE], .opal_summary_off_grid(x))
  row.names(out) <- NULL
  out
}

# The standard error above which an estimate says nearly nothing; NA without a rule.
.opal_summary_se_limit <- function(x, table) {
  limit <- rep(NA_real_, nrow(table))
  positive <- (table$lower >= 0 & table$upper > 1) %in% TRUE
  limit[positive] <- abs(table$estimate[positive])
  # A value that is as likely everywhere between 0 and 1 has 0.29.
  limit[(table$lower >= 0 & table$upper <= 1) %in% TRUE] <- 0.3
  # Places on the grid of lengths or ages.
  ctx <- .opal_estimates_context(NULL, x)
  grids <- if (.opal_is_v7(x)) .opal_sel_grids(x[["config"]]) else ctx$sel_grids
  e <- .opal_fit_elements(x, .opal_names_context(x, ctx, NULL))
  kind <- e$kind[match(.opal_key(table$internal, table$place), .opal_key(
    e$block, stats::ave(seq_len(nrow(e)), e$block, FUN = seq_along)))]
  for (quantity in names(grids)) {
    limit[kind %in% "loc" & table$quantity %in% quantity] <- grids[[quantity]]$span / 4
  }
  limit
}

# The parameters in combinations that the data cannot estimate, as opal_check() stored them, by the
# names of opt$par.
.opal_summary_not_estimable <- function(x, table) {
  bad <- x$fit$estimability$implicated_parameters
  label <- table$label[match(bad, table$engine_name)]
  data.frame(label = ifelse(is.na(label), bad, label),
             why = rep("in a combination that the data cannot estimate", length(bad)))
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
  # "<slot> of '<version>' is ..." as the label of the table.
  named <- "^(\\S+) of '(.*)' is (.*)$"
  data.frame(label = ifelse(grepl(named, text), sub(named, "\\2:\\1", text), "selectivity"),
             why = sub(named, "\\3", text))
}

# How well each data set is fitted: one row for each index, and for each type and fleet of
# compositions. Data of weight 0 have their row, without a number for compositions.
.opal_summary_data <- function(x, table) {
  new <- .opal_is_v7(x)
  index <- if (new) get_index_fit(x) else {
    d <- .opal_plot_cpue_input(x, NULL)$frame
    if (is.null(d)) data.frame() else data.frame(
      index = as.character(d$series %||% paste0("index_", d$index)), observed = d$value,
      expected = d$pred, sd_log_total = d$sigma, lambda = d$lambda)
  }
  name <- unique(index$index)
  extra <- table[table$parameter %in% "index_extra_sd" & table$status != "fixed", , drop = FALSE]
  index <- data.frame(
    index = as.character(name),
    n = vapply(name, function(i) sum(index$index == i), 1L, USE.NAMES = FALSE),
    residual_sd = vapply(name, function(i) {
      d <- index[index$index == i, ]
      stats::sd(log(d$observed / d$expected) / d$sd_log_total)
    }, 1, USE.NAMES = FALSE),
    extra_sd = vapply(name, function(i) extra$estimate[match(i, extra$target)], 1, USE.NAMES = FALSE),
    fitted = vapply(name, function(i) any(index$lambda[index$index == i] > 0), TRUE,
                    USE.NAMES = FALSE))
  size <- if (new) get_mean_size_fit(x) else .opal_summary_sizes_old(x)
  if (is.null(size) || !nrow(size)) return(list(index = index, compositions = NULL))
  out <- .opal_mean_size_by_fleet(size)
  first <- match(.opal_key(out$type, out$fleet), .opal_key(size$type, size$fleet))
  out$theta <- size$theta[first]
  out$fitted <- size$lambda[first] > 0
  # The samples are in the order of time, the lines in that of the fleets.
  cfg <- x[["config"]]
  if (new) out <- out[order(out$type, match(out$fleet, cfg$data$fleets$fleet)), , drop = FALSE]
  row.names(out) <- NULL
  list(index = index, compositions = out[c("type", "fleet", "distribution", "samples", "variance", "theta",
                                           "fitted")])
}

# The columns of get_mean_size_fit() that the variance reads, on the engine of 0.2.0.
.opal_summary_sizes_old <- function(x) {
  named <- .opal_diagnostic_names(x)
  do.call(rbind, lapply(c(length = "lf", weight = "wf"), function(type) {
    bins <- tryCatch(.opal_plot_samples_of(x, type, named, NULL, NULL, "opal_fit_summary"),
                     opal_plot_no_composition = function(e) NULL)
    if (is.null(bins)) return(NULL)
    first <- bins[!duplicated(bins$row), , drop = FALSE]
    size <- .opal_mean_sizes(bins)[as.character(first$row), ]
    data.frame(type = c(lf = "length", wf = "weight")[[type]],
               fleet = as.character(first$fleet %||% paste0("fleet_", first$fishery)),
               distribution = first$distribution, theta = first$theta, lambda = first$lambda,
               residual = (size$observed - size$expected) / ifelse(size$sd > 0, size$sd, NA))
  }))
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

# On the engine of 0.2.0; without a configuration its steps have numbers only.
.opal_summary_stock_old <- function(x) {
  r <- opal_report(x)
  of <- function(name) utils::tail(as.vector(r[[name]]), 1L)
  meta <- .opal_plot_meta(x)
  last <- if (!is.null(meta)) utils::tail(meta$calendar, 1L)
  # The start of the step after the last one.
  year <- if (is.null(last)) NA_integer_ else as.integer(last$year + (last$step_in_year == meta$per_year))
  unit <- x$configuration$setup$b0_unit %||% NA_character_
  B0 <- as.vector(r$B0)[1L]
  when <- if (is.null(last)) ", last step" else ""
  data.frame(quantity = c("Unfished spawning output (B0)", paste0(c(
    "Spawning output", "Spawning output / B0", "Spawning output / that without fishing"), when)),
    year = c(NA_integer_, rep(year, 3L)), units = c(unit, unit, NA_character_, NA_character_),
    value = c(B0, of("spawning_biomass_y"), of("static_depletion_y"), of("dynamic_depletion_y")), se = NA_real_)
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
  line(m$estimated, if (m$estimated == 1L) " parameter estimated, " else " parameters estimated, ",
       if (m$random) paste0(m$random, " random effects, "), m$fixed, " fixed; engine ", m$engine,
       ", opal ", m$version)
  if (length(m$assumed)) line("Fixed: ", paste(names(m$assumed), m$assumed, collapse = ", "))

  head("Convergence")
  cv <- x$convergence
  line("Check: ", cv$check, if (length(cv$failed_on)) paste0(", on ", paste(cv$failed_on, collapse = "; ")))
  if (!is.na(cv$max_gradient)) {
    line("Largest gradient ", format(signif(cv$max_gradient, 2)), "; Hessian ",
         if (is.na(cv$positive_hessian)) "not looked at" else if (cv$positive_hessian)
           "positive definite" else "not positive definite",
         "; ", if (cv$n_at_bound) cv$n_at_bound else "none", " at a bound")
  }

  head("Parameters that need attention")
  a <- x$attention
  if (nrow(a)) {
    shown <- utils::head(a, 10L)
    for (i in seq_len(nrow(shown))) line("  ", shown$label[i], ": ", shown$why[i])
    if (nrow(a) > 10L) line("  and ", nrow(a) - 10L, " more, in the part `attention`")
  } else if (cv$gradient_known) {
    # Nothing found is no good news where the fit has not passed its check.
    cat(if (identical(cv$check, "passed")) "None\n" else "None found; see Convergence\n")
  }
  if (!cv$gradient_known) {
    line("Gradients and estimates at a bound are not known here: run opal_check() on the fit.")
  }
  if (!cv$se_known) {
    line(if (cv$held) paste(
      "An estimate at its bound takes away all standard errors. Fix it at the bound and fit again:",
      "then uncertain estimates can be named too.") else
        "Uncertain estimates cannot be named without standard errors.")
  }

  head("Fit to the data")
  line("Near 1: as the likelihood expects. Above 1: fits worse. Below 1: closer, as when deviations ",
       "follow the data or the SD given is too large.")
  cat(.opal_summary_data_lines(x$data_fit), sep = "\n")
  line("See plot_cpue(), plot_mean_size() and plot_composition().")

  head("Objective")
  if (is.data.frame(x$objective)) {
    cat(.opal_summary_objective_lines(x$objective), sep = "\n")
  } else if (is.null(x$objective)) {
    line("Not split into terms for a fit with random effects.")
  } else {
    line("Terms at the modes of the random effects; the marginal objective is not their sum.")
    cat(sprintf("  %-22s %s", names(x$objective), format(round(x$objective, 2), nsmall = 2)), sep = "\n")
  }

  head("Parameters")
  left <- attr(x$parameters, "left_out")
  # What needs attention stands above, by more rules than those of the table.
  attr(x$parameters, "left_out")$attention <- NULL
  cat(.opal_estimates_lines(x$parameters), sep = "\n")
  n <- sum(left$labels %in% a$label)
  if (n) line(n, " of those left out ", if (n == 1L) "needs" else "need", " attention, see above.")
  # The first sentence; the whole text is in the part `notes`.
  for (note in x$notes) {
    line("No standard errors: ", sub("(?<=[a-z)])\\. .*$", ".", sub("^opal_estimates\\(\\): ", "", note),
                                     perl = TRUE))
  }

  head("Size of the stock")
  s <- x$stock
  value <- ifelse(abs(s$value) >= 100, format(round(s$value), big.mark = ",", trim = TRUE),
                  format(round(s$value, 3), nsmall = 3, trim = TRUE))
  cat(sprintf("  %-46s %s%s%s",
              paste0(s$quantity, ifelse(is.na(s$year), "", paste0(", ", s$year))), value,
              ifelse(is.na(s$units), "", paste0(" ", s$units)),
              ifelse(is.na(s$se), "", paste0(" (standard error ", .opal_estimates_number(s$se, 2), ")"))),
      sep = "\n")
  invisible(x)
}

# A data frame of text as lines; the first `left` columns to the left, the others to the right.
.opal_summary_table <- function(d, left) {
  cells <- vapply(seq_along(d), function(j) {
    v <- c(names(d)[j], d[[j]])
    formatC(v, width = max(nchar(v)), flag = if (j <= left) "-" else "")
  }, character(nrow(d) + 1L))
  sub(" +$", "", apply(matrix(cells, ncol = length(d)), 1L, paste, collapse = "  "))
}

.opal_summary_data_lines <- function(x) {
  number <- function(v) ifelse(is.na(v), "", formatC(v, digits = 2L, format = "f"))
  note <- function(d) if (all(d$fitted)) NULL else
    list(note = ifelse(d$fitted, "", "not fitted (weight 0)"))
  i <- x$index
  s <- x$compositions
  c(if (NROW(i)) .opal_summary_table(data.frame(c(
      list(index = i$index, observations = as.character(i$n), `SD of residuals` = number(i$residual_sd)),
      if (!all(is.na(i$extra_sd))) list(`extra SD` = number(i$extra_sd)), note(i)),
      check.names = FALSE), 1L),
    if (NROW(s)) .opal_summary_table(data.frame(c(
      list(compositions = s$type, fleet = s$fleet, samples = as.character(s$samples),
           `variance of mean size` = number(s$variance)),
      if (!all(is.na(s$theta))) list(theta = .opal_estimates_number(s$theta)), note(s)),
      check.names = FALSE), 2L),
    if (!NROW(i) && !NROW(s)) "No index and no composition.")
}

# The columns of opal_data_weights() that fit a line of the page. Shares of a sum with negative
# terms say nothing.
.opal_summary_objective_lines <- function(x) {
  number <- function(v) ifelse(is.na(v), "", format(round(v, 1), nsmall = 1, trim = TRUE))
  d <- data.frame(component = x$component, target = ifelse(is.na(x$target), "", x$target),
                  value = number(x$nll))
  if (!all(is.na(x$input_n))) {
    d[["input n"]] <- number(x$input_n)
    d[["effective n"]] <- number(x$effective_n)
  }
  c(.opal_summary_table(d, 2L), sprintf("Total %s", number(attr(x, "objective"))))
}
