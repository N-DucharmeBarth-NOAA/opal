# Selectivity estimates by name and in natural units (#337) ------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a, "Fit outputs". The fit's selectivity
# parameters are the engine's slots (`par_sel[k]`); `opal_estimates()` turns
# each estimated one into its slot of a version, in natural units, with a
# delta-method standard error.

#' Selectivity estimates in natural units
#'
#' `opal_estimates()` returns, for every estimated selectivity slot of a
#' fitted [opal_obj()], the version and slot it belongs to, its estimate in
#' the slot's natural unit (a length in the model's `length_units`, an age in
#' years, a width, a shape or a probability) and a standard error by the
#' delta method. The fit itself keeps the engine's slots: `engine_name` is
#' the name `par_sel[k]` that [opal_par_index()] and the fit's `opt$par` use.
#'
#' The standard error of a slot is the engine slot's standard error times the
#' slope of its conversion: `s` for a location, `exp(p) s` for a width or
#' offset, `exp(p)` for a shape, `expit(p) (1 - expit(p))` for a probability,
#' and half the estimate for a double normal width (`s sqrt(log 2 exp(p))`);
#' `s` is the standard deviation of the grid (CONFIG-SPEC 5.12a).
#' An estimated width the grid cannot inform is reported with the message
#' `setup_selectivity_implausible_width`.
#'
#' @param fit A fitted `opal_obj`.
#' @param cfg The [opal_config()] (or [opal_setup()] result) the fit was made
#'   from: it gives the versions, forms and grids.
#' @param sdreport The `RTMB::sdreport()` of the fit, or `NULL` to compute it.
#'   Standard errors are `NA` when it cannot be computed.
#' @return A data frame with `label` (`"<version>:<slot>"`), `version`,
#'   `slot`, `unit`, `estimate`, `se` and `engine_name`, one row per estimated
#'   element of `par_sel`.
#' @family assessment workflow
#' @export
opal_estimates <- function(fit, cfg, sdreport = NULL) {
  validate_opal_obj(fit)
  if (inherits(cfg, "opal_setup")) cfg <- cfg$config
  if (!inherits(cfg, "opal_config")) {
    .opal_abort("legacy_argument", "opal_estimates(): `cfg` must be an opal_config (or opal_setup) object.")
  }
  opt <- fit$fit$opt
  if (is.null(opt$par)) {
    .opal_abort("legacy_argument", "opal_estimates(): `fit` has no fit; run opal_fit() first.")
  }
  par <- opt$par
  se <- stats::setNames(rep(NA_real_, length(par)), names(par))
  if (is.null(sdreport)) {
    sdreport <- tryCatch(suppressWarnings(RTMB::sdreport(opal_rtmb(fit))),
                         error = function(e) NULL)
  }
  if (!is.null(sdreport)) {
    est <- tryCatch(summary(sdreport, "fixed"), error = function(e) NULL)
    if (!is.null(est) && nrow(est) == length(par)) se[] <- est[, "Std. Error"]
  }
  .opal_estimates_table(cfg, par, se, fit)
}

# The table behind opal_estimates(): `par` the fit's estimated engine
# parameters (named as opt$par), `se` their standard errors.
.opal_estimates_table <- function(cfg, par, se, fit) {
  # opt$par repeats the parameter's name; its elements are `par_sel[k]` in order.
  is_sel <- names(par) == "par_sel" | grepl("^par_sel\\[", names(par))
  names_sel <- if (!any(is_sel)) character() else if (sum(is_sel) == 1L) "par_sel" else
    paste0("par_sel[", seq_len(sum(is_sel)), "]")
  par_sel <- stats::setNames(unname(par[is_sel]), names_sel)
  se_sel <- stats::setNames(unname(se[is_sel]), names_sel)
  par <- par_sel
  se <- se_sel
  empty <- data.frame(label = character(), version = character(), slot = character(),
                      unit = character(), estimate = numeric(), se = numeric(),
                      engine_name = character(), stringsAsFactors = FALSE)
  if (!length(names_sel)) return(empty)
  ctx <- .opal_adapter_context(cfg)
  .opal_estimates_check(cfg, ctx, fit)
  arrays <- opal_par_index(fit, names_sel, to = "array")
  grids <- ctx$sel_grids
  rows <- lapply(names_sel, function(name) {
    cells <- arrays[[name]]
    nums <- regmatches(cells, regexec("\\[(\\d+), (\\d+)\\]", cells))
    f <- as.integer(vapply(nums, `[`, "", 2L))
    j <- as.integer(vapply(nums, `[`, "", 3L))
    quantity <- ctx$sel_quantity[f]
    version <- ctx$sel_version[f]
    form <- ctx$sel_form[f]
    out <- lapply(seq_along(f), function(k) {
      tab <- .opal_selectivity_slots[[form[k]]]
      grid <- grids[[quantity[k]]]
      if (is.null(tab) || is.null(grid)) return(NULL)
      kind <- tab$kind[j[k]]
      p <- par[[name]]
      nat <- .opal_sel_to_natural(p, kind, grid$mu, grid$s)
      slope <- switch(kind, loc = grid$s, width = , shape = nat, dnwidth = nat / 2,
                      prob = nat * (1 - nat), 1)
      data.frame(label = sprintf("%s:%s", version[k], tab$slot[j[k]]), version = version[k],
                 slot = tab$slot[j[k]],
                 unit = if (.opal_sel_kinds[[kind]]$unit) grid$unit else NA_character_,
                 estimate = nat, se = se[[name]] * slope, engine_name = name,
                 stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(empty)
  # One row per estimated element: a mirrored or shared element is one row,
  # labelled by the first version that uses it.
  out <- out[!duplicated(out$engine_name), , drop = FALSE]
  row.names(out) <- NULL
  .opal_estimates_width_guard(cfg, out, ctx)
  out
}

# The configuration must be the fit's: the same fleets, selectivity forms,
# bases and grids, else the slots would be named and converted wrongly
# (`estimates_config`). Taking them from the fit waits for #342's metadata.
.opal_estimates_check <- function(cfg, ctx, fit) {
  data <- fit$data
  fail <- function(what) {
    .opal_abort("estimates_config", sprintf(
      "opal_estimates(): `cfg` is not the configuration of this fit (%s).", what))
  }
  if (!identical(as.integer(length(ctx$fleets)), as.integer(data$n_fishery))) {
    fail(sprintf("%d fleets in `cfg`, %d in the fit", length(ctx$fleets),
                 as.integer(data$n_fishery)))
  }
  forms <- tryCatch(.opal_option_names(data$sel_type_f, "sel_type_f", "opal_estimates",
                                       "sel_type_f", warn = FALSE), error = function(e) NULL)
  if (!is.null(forms) && !identical(unname(as.character(forms)), unname(ctx$sel_form))) {
    fail("the selectivity forms differ")
  }
  basis <- data$sel_basis_f %||% rep(1L, length(ctx$fleets))
  if (!identical(unname(ifelse(rep_len(basis, length(ctx$fleets)) == 2, "selectivity_age",
                               "selectivity_length")), unname(ctx$sel_quantity))) {
    fail("the length and age selectivity of the fleets differ")
  }
  if (any(ctx$sel_quantity == "selectivity_length")) {
    mids <- .opal_grid_mids(cfg)
    if (is.null(mids) || length(mids) != length(data$len_mid) ||
        !isTRUE(all.equal(unname(mids), unname(data$len_mid), tolerance = 1e-8))) {
      fail("the length bins differ")
    }
  }
  if (any(ctx$sel_quantity == "selectivity_age")) {
    ages <- ctx$min_age + seq_len(ctx$n_age) - 1
    if (!identical(as.integer(ctx$n_age), as.integer(data$n_age)) ||
        (!is.null(data$age_a) && !isTRUE(all.equal(as.numeric(data$age_a), as.numeric(ages))))) {
      fail("the age classes differ (the fit does not record dt, so check it yourself)")
    }
  }
  invisible(NULL)
}

# The width guard on the estimated rows (setup_selectivity_implausible_width,
# a message): the rows are checked as setup checks the estimated `init`s.
.opal_estimates_width_guard <- function(cfg, estimates, ctx) {
  for (version in unique(estimates$version)) {
    e <- estimates[estimates$version == version, , drop = FALSE]
    f <- match(version, ctx$sel_version)
    grid <- ctx$sel_grids[[ctx$sel_quantity[f]]]
    if (is.null(grid)) next
    v <- stats::setNames(e$estimate, e$slot)
    # A slot that is not estimated keeps the configuration's value.
    q <- ctx$sel_quantity[f]
    tab <- .opal_selectivity_slots[[ctx$sel_form[f]]]
    cp <- cfg$parameters
    cp <- cp[cp$parameter == "selectivity" & cp$quantity == q & cp$version == version, ,
             drop = FALSE]
    fixed <- setdiff(tab$slot, e$slot)
    v[fixed] <- cp$init[match(match(fixed, tab$slot), cp$index)]
    flag <- function(slot, text, never95 = FALSE) {
      if (!(slot %in% e$slot)) return()
      .opal_inform("setup_selectivity_implausible_width", sprintf(
        "%s of '%s' is %s %s: %s; %s. Check the value, or set bounds on it.",
        slot, version, format(signif(v[[slot]], 6)), grid$unit, text,
        if (never95) "the curve never reaches 95% within the grid" else
          "the curve is nearly flat over the grid"))
    }
    form <- ctx$sel_form[f]
    if (form == "logistic" && "l95_minus_l50" %in% e$slot &&
        v[["l50"]] + v[["l95_minus_l50"]] > grid$xmax) {
      flag("l95_minus_l50", sprintf("L95 of %s %s lies above the largest grid value, %s %s",
                                    format(signif(v[["l50"]] + v[["l95_minus_l50"]], 6)),
                                    grid$unit, format(signif(grid$xmax, 6)), grid$unit),
           never95 = TRUE)
    }
    if (form == "double_normal") {
      for (slot in c("ascending_width", "descending_width")) {
        if (slot %in% e$slot && v[[slot]] > grid$span) {
          flag(slot, sprintf("the width exceeds the grid span, %s %s",
                             format(signif(grid$span, 6)), grid$unit))
        }
      }
    }
    if (form == "double_richards") {
      if ("ascending_l95_minus_l50" %in% e$slot &&
          v[["ascending_l50"]] + v[["ascending_l95_minus_l50"]] > grid$xmax) {
        flag("ascending_l95_minus_l50", sprintf(
          "L95 of %s %s lies above the largest grid value, %s %s",
          format(signif(v[["ascending_l50"]] + v[["ascending_l95_minus_l50"]], 6)), grid$unit,
          format(signif(grid$xmax, 6)), grid$unit), never95 = TRUE)
      }
      for (slot in c("descending_l05_minus_l50", "descending_offset")) {
        if (slot %in% e$slot && v[[slot]] > grid$span) {
          flag(slot, sprintf("the width exceeds the grid span, %s %s",
                             format(signif(grid$span, 6)), grid$unit))
        }
      }
    }
  }
  invisible(NULL)
}
