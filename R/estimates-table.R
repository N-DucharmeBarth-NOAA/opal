# The complete parameter table (#398) -------------------------------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a, "Fit outputs". opal_estimates() makes a row for each estimate
# (R/opal-estimates.R). This file adds what get_par_table() of earlier versions had: start values,
# bounds, gradients and the parameters that are not estimated; chooses rows, and prints the table.

# `table` (.opal_estimates_table()) with the columns `status`, `start`, `lower`, `upper`, `gradient`,
# `gradient_ok`, `internal` and `place`, and with `fixed` a row for each element that is not estimated.
.opal_estimates_complete <- function(table, cfg, fit, ctx, gradient, fixed) {
  sel <- if (!is.null(cfg) && is.null(.opal_sel_recorded_versions(fit, ctx$sel_version))) NULL else ctx
  names_ctx <- .opal_names_context(fit, sel, cfg)
  e <- .opal_fit_elements(fit, names_ctx)
  # The place of each element in the vector of its parameter.
  e$place <- if (is.null(e)) integer() else stats::ave(seq_len(nrow(e)), e$block, FUN = seq_along)
  rows <- if (is.null(e)) e else .opal_estimate_rows(e)
  n <- nrow(table)
  # In the units of the table, from a value on the scale of the engine.
  convert <- function(rows, value) {
    rows$value <- value
    .opal_table_values(rows, names_ctx$dt)$estimate
  }
  start_of <- function(rows) {
    vapply(seq_len(nrow(rows)), function(i) {
      as.numeric(fit$parameters[[rows$block[i]]])[rows$place[i]] %||% NA_real_
    }, 1)
  }
  table$status <- rep("estimated", n)
  table$start <- table$lower <- table$upper <- table$gradient <- rep(NA_real_, n)
  table$gradient_ok <- rep(NA, n)
  table$internal <- rep(NA_character_, n)
  table$place <- rep(NA_integer_, n)
  if (n) {
    table$status[rows$random] <- "random"
    table$internal <- rows$block
    table$place <- rows$place
    par <- fit$fit$opt$par
    k <- match(rows$engine_name, .opal_expand_parameter_names(names(par)))
    k[rows$random] <- NA
    # Where the optimiser began, when that is not the starting values of the model.
    start <- start_of(rows)
    began <- fit$fit$diagnostics$optimisation
    began <- began$start$par %||% began$continued_from
    if (length(par) && length(began) == length(par)) start[!is.na(k)] <- unname(began)[k[!is.na(k)]]
    table$start <- convert(rows, start)
    bound <- function(x, none) {
      value <- rep_len(as.numeric(x %||% none), length(par))[k]
      # A random effect has no bound.
      value[is.na(k)] <- none
      convert(rows, value)
    }
    table$lower <- bound(fit$bounds$lower, -Inf)
    table$upper <- bound(fit$bounds$upper, Inf)
    # A model may have random effects only.
    if (length(par) && length(gradient) == length(par)) {
      table$gradient <- gradient[k]
      tolerance <- .opal_estimates_record(fit)$settings$gradient_tolerance %||%
        formals(opal_check)$gradient_tolerance
      held <- .opal_kkt_held(par, gradient, fit$bounds$lower, fit$bounds$upper)[k]
      table$gradient_ok <- abs(table$gradient) <= tolerance | held
      # Without a check or an sdreport this gradient says it too, by the same rule.
      unknown <- is.na(table$at_bound) & !is.na(k)
      table$at_bound[unknown] <- held[unknown]
    }
  }
  table <- table[c(setdiff(names(table), .opal_estimates_added), .opal_estimates_added)]
  if (!fixed || is.null(e)) return(table)
  f <- e[is.na(e$position), , drop = FALSE]
  if (!nrow(f)) return(table)
  # A fixed value is its own start; an estimate's row first where both are in one vector.
  value <- convert(f, f$value)
  n <- nrow(f)
  # Without a configuration an estimate has the name of its place among the estimates, so the
  # place among all elements is written in words.
  several <- f$block %in% e$block[duplicated(e$block)]
  place_name <- paste0(f$block, ifelse(several, sprintf(" (place %d)", f$place), ""))
  more <- data.frame(
    label = ifelse(is.na(f$parameter), place_name, f$label), quantity = f$quantity,
    parameter = f$parameter, version = f$version, target = f$target, group = f$group,
    index = f$index, slot = f$slot, year = f$year, step_in_year = f$step_in_year, age = f$age,
    unit = f$unit, estimate = value, se = rep(NA_real_, n), se_method = rep(NA_character_, n),
    effect = rep(NA_character_, n), shared = rep(NA_character_, n), at_bound = rep(NA, n),
    origin = f$origin, engine_name = rep(NA_character_, n), status = rep("fixed", n),
    start = convert(f, start_of(f)), lower = rep(NA_real_, n), upper = rep(NA_real_, n),
    gradient = rep(NA_real_, n), gradient_ok = rep(NA, n), internal = f$block,
    place = f$place)
  out <- rbind(table, more[names(table)])
  out <- out[order(match(out$internal, unique(e$block)), out$place), , drop = FALSE]
  # An estimate keeps its label; fixed elements with the same one get their number in the table.
  number <- stats::ave(seq_len(nrow(out)), out$label, FUN = seq_along)
  again <- out$status == "fixed" & out$label %in% out$label[duplicated(out$label)]
  out$label[again] <- sprintf("%s (%d)", out$label[again], number[again])
  row.names(out) <- NULL
  out
}

.opal_estimates_added <- c("status", "start", "lower", "upper", "gradient", "gradient_ok",
                          "internal", "place")

# The gradient at the estimates, in the order of opt$par, or NULL: that of the `sdreport`, or what
# the fit keeps. Nothing is evaluated.
.opal_estimates_gradient <- function(fit, sdreport) {
  par <- fit$fit$opt$par
  of_hessian <- if (.opal_is_v7(fit) && .opal_hessian_current(fit)) fit$fit$hessian$gradient
  for (g in list(if (is.list(sdreport)) sdreport$gradient.fixed, of_hessian,
                 fit$fit$diagnostics$optimisation$gradient)) {
    if (length(g) == length(par) && length(par)) return(as.vector(g))
  }
  NULL
}

# The rows that the user wants, with a record of those left out.
.opal_estimates_choose <- function(table, deviations, random, selectivity = TRUE) {
  # Recruitment, initial numbers, and later others.
  deviation <- grepl("_deviation$", table$parameter) |
    table$internal %in% c("rdev_y", "rdev_est", "init_rdev_a")
  curve <- table$parameter %in% "selectivity" | table$internal %in% "par_sel"
  off <- (!deviations & deviation) | (!random & table$status == "random") | (!selectivity & curve)
  left <- table[off, , drop = FALSE]
  out <- table[!off, , drop = FALSE]
  row.names(out) <- NULL
  structure(out, class = c("opal_estimates", "data.frame"), left_out = list(
    deviations = sum(deviation[off]), selectivity = sum(curve[off] & table$status[off] != "fixed"),
    others = sum(!deviation[off] & !curve[off]), labels = left$label,
    attention = .opal_estimates_attention(left)$label))
}

# The estimates that need a look: held at a bound, or with a large gradient. `why` says which.
.opal_estimates_attention <- function(table) {
  bound <- table$at_bound %in% TRUE
  steep <- table$gradient_ok %in% FALSE
  k <- bound | steep
  data.frame(label = table$label[k],
             why = ifelse(bound, "at a bound", sprintf("gradient %s", format(signif(
               table$gradient, 2), trim = TRUE)))[k])
}

#' @export
`[.opal_estimates` <- function(x, ...) {
  # Other rows or columns are a plain data frame: what was left out is not known of them.
  attr(x, "left_out") <- NULL
  class(x) <- "data.frame"
  x[...]
}

#' @rdname opal_estimates
#' @param x The value of `opal_estimates()`.
#' @param all Whether to print every row of a long series.
#' @param digits Significant digits to print.
#' @param ... Not used.
#' @export
print.opal_estimates <- function(x, all = FALSE, digits = 3, ...) {
  cat(.opal_estimates_lines(x, all, digits), sep = "\n")
  invisible(x)
}

# The table as lines of text: the columns to read, long series shortened, and what was left out.
.opal_estimates_lines <- function(x, all = FALSE, digits = 3, ends = c(3L, 2L)) {
  number <- function(v) .opal_estimates_number(v, digits)
  left <- attr(x, "left_out")
  d <- x
  class(d) <- "data.frame"
  attr(d, "left_out") <- NULL
  if (!nrow(d)) return(c("No parameter in the table.", .opal_estimates_left_text(left)))
  attention <- .opal_estimates_attention(d)
  note <- rep("", nrow(d))
  note[d$status == "random"] <- "random effect"
  note[d$status == "fixed"] <- "fixed"
  # Places of the engine's matrix that the form of the curve has no use for.
  note[d$status == "fixed" & grepl("^unused_", d$slot)] <- "not used"
  shared <- !is.na(d$shared)
  note[shared] <- paste0(ifelse(nzchar(note[shared]), paste0(note[shared], ", "), ""), "shared")
  k <- match(attention$label, d$label)
  note[k] <- paste0(toupper(attention$why), ifelse(nzchar(note[k]), ", ", ""), note[k])
  shown <- data.frame(parameter = d$label, unit = ifelse(is.na(d$unit), "", d$unit),
                      start = number(d$start), estimate = number(d$estimate), se = number(d$se),
                      lower = number(d$lower), upper = number(d$upper), note = note)
  # A series: several values of one parameter of one version or target, next to each other.
  # Without a configuration the engine's vector says it.
  series <- .opal_key(d$internal, d$parameter, d$quantity, d$version, d$target, d$status, is.na(d$slot))
  run <- cumsum(c(TRUE, series[-1L] != series[-length(series)]))
  keep <- rep(TRUE, nrow(d))
  if (!all) for (r in unique(run)) {
    i <- which(run == r)
    if (length(i) <= sum(ends) + 1L || !all(is.na(d$slot[i]))) next
    middle <- i[seq(ends[1L] + 1L, length(i) - ends[2L])]
    # What needs a look is always shown.
    hidden <- setdiff(middle, k)
    if (length(hidden) < 2L) next
    keep[hidden[-1L]] <- FALSE
    shown[hidden[1L], ] <- ""
    shown$parameter[hidden[1L]] <- sprintf("  ... %d more", length(hidden))
  }
  shown <- shown[keep, , drop = FALSE]
  width <- function(column) max(nchar(c(names(shown)[column], shown[[column]])))
  text <- vapply(seq_along(shown), function(j) {
    left_side <- names(shown)[j] %in% c("parameter", "unit", "note")
    formatC(c(names(shown)[j], shown[[j]]), width = width(j), flag = if (left_side) "-" else "")
  }, character(nrow(shown) + 1L))
  c(sub(" +$", "", apply(matrix(text, ncol = ncol(shown)), 1L, paste, collapse = "  ")),
    .opal_estimates_left_text(left))
}

# Numbers as text: three digits, thousands with a comma, tiny ones in powers of 10.
.opal_estimates_number <- function(v, digits = 3) {
  out <- vapply(v, function(z) {
    if (is.finite(z) && z != 0 && abs(z) < 1e-4) return(formatC(z, digits = 1L, format = "e"))
    formatC(z, digits = digits, format = "fg", flag = "#", big.mark = ",")
  }, "")
  out <- sub("\\.$", "", trimws(out))
  ifelse(is.na(v), "", ifelse(is.infinite(v), ifelse(v > 0, "Inf", "-Inf"), out))
}

.opal_estimates_left_text <- function(left) {
  n <- c(deviations = left$deviations %||% 0L,
         "estimates of selectivity" = left$selectivity %||% 0L,
         "other random effects" = left$others %||% 0L)
  n <- n[n > 0L]
  if (!length(n)) return(character())
  paste0("Left out: ", paste(n, names(n), collapse = " and "), if (length(left$attention)) {
    paste0(", of which at a bound or with a large gradient: ", .opal_enumerate(left$attention, 5L))
  }, ".")
}
