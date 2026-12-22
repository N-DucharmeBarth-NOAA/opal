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
#' An estimated width the grid cannot inform is reported once, by
#' [opal_setup()] (message `setup_selectivity_implausible_width`); this
#' function does not repeat it.
#'
#' @param fit A fitted `opal_obj`.
#' @param cfg The [opal_config()] (or [opal_setup()] result) the fit was made
#'   from, or `NULL` (the default). Without it the versions, forms and grids
#'   come from the fit's own record (an `opal_obj` made from
#'   `opal_obj(opal_setup(cfg))` keeps each fleet's selectivity version, the
#'   length units and `dt`; the engine's data give the forms and grids). A
#'   fit without that record (made before this record existed, or from a
#'   data list) and no `cfg` return the engine's names (`par_sel[k]`) and
#'   values, with no unit (so does a fit whose record `opal_update()` made
#'   stale by giving fleets that share a version different map rows or fixed
#'   values). A `cfg` that is not the fit's (other fleets, forms, bases, grids,
#'   `dt`, length units or versions, or one the engine cannot run) is an error
#'   (`opal_estimates_config`).
#' @param sdreport The `RTMB::sdreport()` of the fit, or `NULL` to compute it.
#'   Standard errors are `NA` when it cannot be computed.
#' @return A data frame with `label` (`"<version>:<slot>"`), `version`,
#'   `slot`, `unit`, `estimate`, `se` and `engine_name`, one row per estimated
#'   element of `par_sel`. Where the version, form or grid is not known (a fit
#'   without the record and no `cfg`, or an element whose grid is missing) the
#'   row is the engine's: `label` and `engine_name` are `par_sel[k]`, `version`,
#'   `slot` and `unit` are `NA` and `estimate` is the engine value.
#' @family assessment workflow
#' @export
opal_estimates <- function(fit, cfg = NULL, sdreport = NULL) {
  validate_opal_obj(fit)
  if (inherits(cfg, "opal_setup")) cfg <- cfg$config
  if (!is.null(cfg) && !inherits(cfg, "opal_config")) {
    .opal_abort("estimates_argument",
                "opal_estimates(): `cfg` must be an opal_config (or opal_setup) object.")
  }
  if (!(is.null(sdreport) || isFALSE(sdreport) || inherits(sdreport, "sdreport"))) {
    .opal_abort("estimates_argument", paste0(
      "opal_estimates(): `sdreport` must be NULL (computed), FALSE (no standard errors) or an ",
      "RTMB::sdreport() object."))
  }
  opt <- fit$fit$opt
  if (is.null(opt$par)) {
    .opal_abort("estimates_argument", "opal_estimates(): `fit` has no fit; run opal_fit() first.")
  }
  # The configuration must be the fit's before anything expensive runs.
  ctx <- .opal_estimates_context(cfg, fit)
  par <- opt$par
  se <- stats::setNames(rep(NA_real_, length(par)), names(par))
  if (!isFALSE(sdreport) && any(names(par) == "par_sel")) {
    if (is.null(sdreport)) {
      sdreport <- tryCatch(suppressWarnings(RTMB::sdreport(opal_rtmb(fit))),
                           error = function(e) NULL)
    }
    est <- tryCatch(suppressWarnings(summary(sdreport, "fixed")), error = function(e) NULL)
    if (!is.null(est) && nrow(est) == length(par)) se[] <- est[, "Std. Error"]
  }
  suppressWarnings(.opal_estimates_table(cfg, par, se, fit, ctx))
}

# The table behind opal_estimates(): `par` the fit's estimated engine
# parameters (named as opt$par), `se` their standard errors.
.opal_estimates_table <- function(cfg, par, se, fit, ctx = NULL) {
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
  if (is.null(ctx)) ctx <- .opal_estimates_context(cfg, fit)
  # Without the record or a configuration the grid is not known: engine labels.
  if (is.null(ctx)) return(.opal_estimates_engine_table(par, se, names_sel))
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
      tab <- .opal_form_slots(quantity[k], form[k])
      grid <- grids[[quantity[k]]]
      if (is.null(tab) || is.null(grid)) {
        # No grid or no named slots: the engine's name and value, so that every
        # estimated element has a row.
        return(data.frame(fleet = f[k], label = name, version = NA_character_, slot = NA_character_,
                          unit = NA_character_, estimate = par[[name]], se = se[[name]],
                          engine_name = name, stringsAsFactors = FALSE))
      }
      kind <- tab$kind[j[k]]
      p <- par[[name]]
      nat <- .opal_sel_to_natural(p, kind, grid$mu, grid$s)
      slope <- switch(kind, loc = grid$s, width = , shape = nat, dnwidth = nat / 2,
                      prob = nat * (1 - nat), 1)
      data.frame(fleet = f[k], label = sprintf("%s:%s", version[k], tab$slot[j[k]]),
                 version = version[k],
                 slot = tab$slot[j[k]],
                 unit = if (.opal_sel_kinds[[kind]]$unit) grid$unit else NA_character_,
                 estimate = nat, se = se[[name]] * slope, engine_name = name,
                 stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
  })
  cells <- do.call(rbind, rows)
  if (is.null(cells)) return(empty)
  # The width message is opal_setup()'s alone (#347): estimates and plots
  # do not repeat it. .opal_estimates_width_guard() has no caller in R/ now; it
  # is kept, with its tests, for the fit outputs of stage 1b.
  # One row per estimated element: a mirrored or shared element is one row,
  # labelled by the first version that uses it.
  out <- cells[!duplicated(cells$engine_name), , drop = FALSE]
  out$fleet <- NULL
  row.names(out) <- NULL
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
  # What the fit recorded of its configuration (opal_obj(opal_setup(cfg)); absent for older
  # fits): the fleets, dt and the length units, which the engine's data do not carry.
  s <- fit$configuration$setup
  if (!is.null(s$fleets) && !identical(as.character(s$fleets), as.character(ctx$fleets))) {
    fail("the fleets differ from the fit's record")
  }
  if (!is.null(s$dt) && !isTRUE(all.equal(as.numeric(s$dt), as.numeric(ctx$dt)))) {
    fail(sprintf("dt is %s in `cfg` and %s in the fit's record", format(ctx$dt), format(s$dt)))
  }
  if (any(ctx$sel_quantity == "selectivity_length") && !is.null(s$length_units) &&
      !identical(as.character(s$length_units), as.character(.opal_setting(cfg, "length_units")))) {
    fail(sprintf("length units are '%s' in `cfg` and '%s' in the fit's record",
                 .opal_setting(cfg, "length_units"), s$length_units))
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
  if (any(ctx$sel_quantity == "selectivity_length") && !is.null(cfg)) {
    mids <- .opal_grid_mids(cfg)
    if (is.null(mids) || length(mids) != length(data$len_mid) ||
        !isTRUE(all.equal(unname(mids), unname(data$len_mid), tolerance = 1e-8))) {
      fail("the length bins differ")
    }
  }
  if (any(ctx$sel_quantity == "selectivity_age") && !is.null(cfg)) {
    if (is.null(ctx$n_age) || is.null(ctx$min_age)) {
      fail("`cfg` has no age classes (n_age and min_age) for its age selectivity")
    }
    # The engine evaluates age selectivity at seq(min_age %||% 1, length n_age).
    fit_ages <- seq(data$min_age %||% 1L, by = 1, length.out = data$n_age)
    cfg_ages <- seq(ctx$min_age, by = 1, length.out = ctx$n_age)
    if (!isTRUE(all.equal(as.numeric(fit_ages), as.numeric(cfg_ages)))) {
      fail(if (is.null(s$dt)) {
        "the age classes differ (the fit does not record dt, so check it yourself)"
      } else "the age classes differ")
    }
  }
  invisible(NULL)
}

# The width guard on the estimated slots (setup_selectivity_implausible_width, a
# message), with the same findings as opal_setup()'s: one pass per version over
# every cell that uses an estimated element (before de-duplication), the slots
# the fit does not estimate taken from the fit's own engine values (`par_sel`,
# a matrix of fleets by slots) or, without them, the configuration's `init`.
.opal_estimates_width_guard <- function(cfg, estimates, ctx, par_sel = NULL) {
  for (version in unique(estimates$version[!is.na(estimates$version)])) {
    f <- match(version, ctx$sel_version)
    q <- ctx$sel_quantity[f]
    form <- ctx$sel_form[f]
    grid <- ctx$sel_grids[[q]]
    tab <- .opal_form_slots(q, form)
    if (is.null(grid) || is.null(tab)) next
    e <- estimates[estimates$version == version, , drop = FALSE]
    value <- stats::setNames(rep(NA_real_, nrow(tab)), tab$slot)
    if (!is.null(cfg)) {
      cp <- cfg$parameters
      cp <- cp[cp$parameter == "selectivity" & cp$quantity == q & cp$version == version &
                 cp$group == .opal_default_group, , drop = FALSE]
      value[] <- cp$init[match(seq_len(nrow(tab)), cp$index)]
    }
    if (is.matrix(par_sel) && f <= nrow(par_sel) && ncol(par_sel) >= nrow(tab)) {
      value[] <- .opal_sel_to_natural(unname(par_sel[f, seq_len(nrow(tab))]), tab$kind, grid$mu,
                                      grid$s)
    }
    u <- e[!duplicated(e$slot), , drop = FALSE]
    value[u$slot] <- u$estimate
    estimated <- stats::setNames(tab$slot %in% e$slot, tab$slot)
    if (anyNA(value)) next
    for (finding in .opal_sel_width_findings(form, value, estimated, grid, q)) {
      .opal_inform("setup_selectivity_implausible_width",
                   .opal_sel_width_message(version, finding, grid))
    }
  }
  invisible(NULL)
}

# The context of a fit's selectivity: from `cfg` when given (checked against the fit and,
# when the fit has a record, against its versions), else from the fit's own record and
# data (#342's `configuration$setup`, plus the engine's forms and grids); NULL when there
# is no cfg and no record, so only engine labels exist.
.opal_estimates_context <- function(cfg, fit) {
  if (!is.null(cfg)) {
    # A configuration the engine cannot run (time-varying selectivity, both components
    # active, ...) is not the fit's configuration either.
    ctx <- tryCatch(.opal_adapter_context(cfg), opal_condition = function(e) {
      .opal_abort("estimates_config", sprintf(
        "opal_estimates(): `cfg` is not the configuration of this fit (%s).", conditionMessage(e)))
    })
    .opal_estimates_check(cfg, ctx, fit)
    recorded <- .opal_sel_recorded_versions(fit)
    if (!is.null(recorded) && !identical(unname(recorded), unname(ctx$sel_version))) {
      .opal_abort("estimates_config", paste0(
        "opal_estimates(): `cfg` is not the configuration of this fit (the selectivity ",
        "versions differ from the fit's record)."))
    }
    return(ctx)
  }
  .opal_sel_fit_context(fit)
}

# The selectivity versions a fit recorded (one per fleet), or NULL when it has none or they
# cannot be trusted: opal_update(map =, parameters =) can change what the fleets share after
# the record was made, and fleets that name one version must still share their map row and
# fixed values (a profile fixes shared elements together, so it keeps them).
.opal_sel_recorded_versions <- function(fit) {
  v <- fit$configuration$setup$sel_versions
  if (is.null(v)) return(NULL)
  v <- as.character(v)
  shared <- which(duplicated(v) | duplicated(v, fromLast = TRUE))
  if (!length(shared)) return(v)
  n <- length(v)
  map <- fit$map$par_sel
  if (is.null(map)) return(NULL)
  map <- matrix(as.integer(map), nrow = n)
  start <- fit$parameters$par_sel
  start <- if (is.matrix(start) && nrow(start) == n) start else NULL
  for (name in unique(v[shared])) {
    f <- which(v == name)
    for (g in f[-1L]) {
      if (!identical(is.na(map[g, ]), is.na(map[f[1L], ])) ||
          !identical(map[g, ], map[f[1L], ])) return(NULL)
      fixed <- is.na(map[g, ])
      if (!is.null(start) && !isTRUE(all.equal(start[g, fixed], start[f[1L], fixed]))) return(NULL)
    }
  }
  v
}

# The same fields from a fit: forms from `sel_type_f`, the basis from `sel_basis_f`, the
# length grid from `len_mid`, the age grid from `min_age`, `n_age` and the recorded `dt`.
.opal_sel_fit_context <- function(fit) {
  s <- fit$configuration$setup
  data <- fit$data
  versions <- .opal_sel_recorded_versions(fit)
  if (is.null(versions) || is.null(data$n_fishery)) return(NULL)
  n <- as.integer(data$n_fishery)
  forms <- tryCatch(as.character(.opal_option_names(data$sel_type_f, "sel_type_f", "opal_estimates",
                                                    "sel_type_f", warn = FALSE)),
                    error = function(e) NULL)
  if (is.null(forms) || length(versions) != n) return(NULL)
  basis <- rep_len(data$sel_basis_f %||% rep(1L, n), n)
  quantity <- ifelse(basis == 2, "selectivity_age", "selectivity_length")
  length_grid <- if (length(data$len_mid) > 1L) {
    .opal_sel_grid_of(as.numeric(data$len_mid), s$length_units %||% "cm", 1)
  }
  age_grid <- if (!is.null(data$n_age) && data$n_age > 1L && !is.null(s$dt)) {
    min_age <- data$min_age %||% 1L
    .opal_sel_grid_of((min_age + seq_len(data$n_age) - 1) * s$dt, "yr", s$dt)
  }
  list(fleets = s$fleets, sel_quantity = quantity, sel_version = versions,
       sel_form = forms, sel_grids = list(selectivity_length = length_grid,
                                          selectivity_age = age_grid),
       n_age = data$n_age, min_age = data$min_age %||% 1L)
}

# Engine labels only (an older fit, no configuration): the estimated par_sel elements by
# name, with the engine value and no unit.
.opal_estimates_engine_table <- function(par, se, names_sel) {
  data.frame(label = names_sel, version = NA_character_, slot = NA_character_,
             unit = NA_character_, estimate = unname(par), se = unname(se),
             engine_name = names_sel, stringsAsFactors = FALSE)
}

# Labels of a fit's selectivity elements, `par_sel[k]` -> "<version>:<slot>", for
# summary() and opal_compare(): a named character vector (names are the expanded
# `par_sel[k]`), or NULL when the object has no record or its layout cannot be read.
.opal_sel_labels <- function(x) {
  ctx <- tryCatch(.opal_sel_fit_context(x), error = function(e) NULL)
  if (is.null(ctx)) return(NULL)
  par <- x$fit$opt$par
  is_sel <- !is.null(par) & (names(par) == "par_sel" | grepl("^par_sel\\[", names(par)))
  if (is.null(par) || !any(is_sel)) return(NULL)
  names_sel <- if (sum(is_sel) == 1L) "par_sel" else paste0("par_sel[", seq_len(sum(is_sel)), "]")
  arrays <- tryCatch(opal_par_index(x, names_sel, to = "array"), error = function(e) NULL)
  if (is.null(arrays)) return(NULL)
  out <- vapply(names_sel, function(name) {
    cell <- arrays[[name]][1L]
    nums <- regmatches(cell, regexec("\\[(\\d+), (\\d+)\\]", cell))[[1L]]
    if (length(nums) != 3L) return(NA_character_)
    f <- as.integer(nums[2L])
    j <- as.integer(nums[3L])
    tab <- .opal_form_slots(ctx$sel_quantity[f], ctx$sel_form[f])
    if (is.null(tab)) return(NA_character_)
    sprintf("%s:%s", ctx$sel_version[f], tab$slot[j])
  }, character(1))
  out[!is.na(out)]
}

# The names of the parameters at their bounds for summary(): a selectivity element reads
# "<version>:<slot> <value> <unit> (par_sel[k])", its value in natural units; any other name
# is unchanged. Without a record it returns the names as they are.
.opal_sel_label_bounds <- function(x, at_bounds) {
  if (!length(at_bounds) || !any(grepl("^par_sel(\\[|$)", at_bounds))) return(at_bounds)
  par <- x$fit$opt$par
  e <- tryCatch(suppressWarnings(suppressMessages(
    .opal_estimates_table(NULL, par, stats::setNames(rep(NA_real_, length(par)), names(par)), x))),
    error = function(err) NULL)
  if (is.null(e) || all(is.na(e$version))) return(at_bounds)
  vapply(at_bounds, function(name) {
    i <- match(name, e$engine_name)
    if (is.na(i) || is.na(e$slot[i])) return(name)
    sprintf("%s %s%s (%s)", e$label[i], format(signif(e$estimate[i], 4)),
            if (is.na(e$unit[i])) "" else paste0(" ", e$unit[i]), name)
  }, character(1), USE.NAMES = FALSE)
}
