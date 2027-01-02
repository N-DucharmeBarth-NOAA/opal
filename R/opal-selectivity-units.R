# Selectivity slots by name and in natural units (#337) --------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a. The selectivity rows of the parameters
# table hold the natural value of each slot (a length in `length_units`, an
# age in years, a width, a shape, a probability); the engine keeps its
# real-line slots (`par_sel`). This file is the only place with the
# conversion between them. Slot names and kinds live in the form registry
# (`.opal_form_slots()`, R/opal-forms.R); a *kind* fixes the row
# transform, the prior family, the conversion and the slope of the
# conversion (which turns a prior's spread into the engine slot's).

# Per kind: the row transform, the prior family of the default prior, the
# default SD on the estimation scale (a location: in grid SDs), whether the
# slot has a length or age unit, and the slope of the engine slot in the
# estimation scale (a location: 1 / s).
.opal_sel_kinds <- list(
  loc = list(transform = "none", prior = "normal", sd = 2, unit = TRUE),
  width = list(transform = "log", prior = "lognormal", sd = 2, unit = TRUE),
  dnwidth = list(transform = "log", prior = "lognormal", sd = 1, unit = TRUE),
  shape = list(transform = "log", prior = "lognormal", sd = 2, unit = FALSE),
  prob = list(transform = "logit", prior = "logitnormal", sd = 2, unit = FALSE),
  unused = list(transform = "none", prior = "normal", sd = 2, unit = FALSE))

# The range of engine slots a natural unit can express (log rows exp() stays
# finite, logit rows expit() stays below 1).
.opal_sel_range <- c(log = 30, logit = 15, floor = -700)

# Natural values to engine slots, elementwise: `kind`, `mu` and `s` are
# recycled. With `bound`, a value outside the natural range of a log or
# logit slot is the unbounded end (CONFIG-SPEC 5.12a, "Infinite bounds").
.opal_sel_to_engine <- function(v, kind, mu, s, bound = FALSE) {
  n <- length(v)
  kind <- rep_len(kind, n)
  mu <- rep_len(mu, n)
  s <- rep_len(s, n)
  out <- v
  is <- function(k) kind == k
  logrow <- is("width") | is("dnwidth") | is("shape")
  logit <- is("prob")
  if (bound) {
    v[logrow & v < 0] <- 0
    v[logit] <- pmin(pmax(v[logit], 0), 1)
  }
  i <- is("loc")
  out[i] <- (v[i] - mu[i]) / s[i]
  i <- is("width")
  out[i] <- log(v[i] / s[i])
  i <- is("dnwidth")
  out[i] <- 2 * log(v[i] / s[i]) - log(log(2))
  i <- is("shape")
  out[i] <- log(v[i])
  i <- is("prob")
  out[i] <- log(v[i]) - log1p(-v[i])
  out
}

# Engine slots to natural values, elementwise. `clamp` limits the slots to
# the range a natural unit can express first (finite values only).
.opal_sel_to_natural <- function(p, kind, mu, s, clamp = FALSE) {
  n <- length(p)
  kind <- rep_len(kind, n)
  mu <- rep_len(mu, n)
  s <- rep_len(s, n)
  if (clamp) p <- .opal_sel_clamp(p, kind)
  out <- p
  is <- function(k) kind == k
  i <- is("loc")
  out[i] <- mu[i] + p[i] * s[i]
  i <- is("width")
  out[i] <- exp(p[i]) * s[i]
  i <- is("dnwidth")
  out[i] <- s[i] * sqrt(log(2) * exp(p[i]))
  i <- is("shape")
  out[i] <- exp(p[i])
  i <- is("prob")
  out[i] <- stats::plogis(p[i])
  out
}

# Engine slots limited to the representable range of their kind.
.opal_sel_clamp <- function(p, kind) {
  kind <- rep_len(kind, length(p))
  top <- ifelse(kind == "prob", .opal_sel_range[["logit"]],
                ifelse(kind %in% c("width", "dnwidth", "shape"), .opal_sel_range[["log"]], Inf))
  low <- ifelse(kind %in% c("prob", "width", "dnwidth", "shape"), .opal_sel_range[["floor"]], -Inf)
  finite <- is.finite(p)
  p[finite] <- pmin(pmax(p[finite], low[finite]), top[finite])
  p
}

# Slots that lie beyond the range of their natural unit.
.opal_sel_beyond <- function(p, kind) {
  is.finite(p) & p != .opal_sel_clamp(p, kind)
}

# Slope of an engine slot in the estimation scale of its row (a prior's
# spread on the estimation scale times it is the spread on the slot): a
# location's slot is (v - mu) / s, a double normal width's 2 log(v) + c.
.opal_sel_slope <- function(kind, s) {
  ifelse(kind == "loc", 1 / s, ifelse(kind == "dnwidth", 2, 1))
}

# The grid a selectivity quantity is converted on, from the configuration:
# list(mu, s, bw, xmin, xmax, span, n, equal, unit, k), in table units
# (CONFIG-SPEC 5.12a: model length bin midpoints, or the engine ages
# times dt). NULL without a grid (fewer than two length bins; age
# selectivity without n_age and min_age).
.opal_sel_grid <- function(cfg, quantity) {
  if (identical(quantity, "selectivity_age")) {
    n_age <- .opal_setting(cfg, "n_age")
    min_age <- .opal_setting(cfg, "min_age")
    dt <- .opal_setting(cfg, "dt")
    if (is.null(n_age) || is.null(min_age) || is.null(dt) || n_age < 2L) return(NULL)
    k <- dt
    x <- (.opal_first_age(cfg) + seq_len(n_age) - 1) * dt
    unit <- "yr"
  } else {
    x <- .opal_grid_mids(cfg)
    if (is.null(x) || length(x) < 2L) return(NULL)
    k <- 1
    unit <- .opal_setting(cfg, "length_units") %||% "cm"
  }
  .opal_sel_grid_of(x, unit, k)
}

# The grid statistics of values `x` in table units.
.opal_sel_grid_of <- function(x, unit = "cm", k = 1) {
  s <- stats::sd(x)
  if (!is.finite(s) || s <= 0) return(NULL)
  w <- diff(x)
  list(mu = mean(x), s = s, bw = x[2L] - x[1L], xmin = min(x), xmax = max(x),
       span = max(x) - min(x), n = length(x),
       equal = max(w) - min(w) <= 1e-8 * max(abs(w)), wmin = min(w), wmax = max(w),
       unit = unit, k = k)
}

# The grids of a configuration's selectivity quantities, by quantity.
.opal_sel_grids <- function(cfg) {
  list(selectivity_length = .opal_sel_grid(cfg, "selectivity_length"),
       selectivity_age = .opal_sel_grid(cfg, "selectivity_age"))
}

# A slot as messages and outputs name it: `selectivity_age` shows the age names
# (a50, a95_minus_a50, ascending_a50, ...). `slot` is the registry's (length)
# name, which stays the key inside the package and is still accepted as input.
.opal_slot_display <- function(slot, form, quantity) {
  tab <- .opal_form_slots(quantity, form)
  if (is.null(tab) || !identical(as.character(quantity), "selectivity_age")) return(slot)
  i <- match(slot, tab$slot)
  if (is.na(i)) slot else tab$age[i]
}

# Per row of selectivity rows: the form, slot name (as shown) and kind and the grid
# statistics of its version. `rows` need `quantity`, `version` and `index`;
# `grids` is .opal_sel_grids(). Rows of a version without a parametric form
# or without a grid get NA kind and mu, s.
.opal_sel_context <- function(cfg, rows, grids = .opal_sel_grids(cfg)) {
  n <- nrow(rows)
  v <- cfg$versions
  key <- paste(rows$quantity, rows$version, sep = "\r")
  vkey <- paste(v$quantity, v$version, sep = "\r")
  form <- v$form[match(key, vkey)]
  kind <- slot <- rep(NA_character_, n)
  mu <- s <- rep(NA_real_, n)
  idx <- as.integer(rows$index)
  for (q in unique(rows$quantity)) {
    for (f in unique(form[rows$quantity == q & !is.na(form)])) {
      tab <- .opal_form_slots(q, f)
      if (is.null(tab)) next
      i <- which(rows$quantity == q & form == f)
      j <- ifelse(idx[i] >= 1L & idx[i] <= nrow(tab), idx[i], NA_integer_)
      kind[i] <- tab$kind[j]
      slot[i] <- if (q == "selectivity_age") tab$age[j] else tab$slot[j]
    }
    g <- grids[[q]]
    if (is.null(g)) next
    i <- rows$quantity == q
    mu[i] <- g$mu
    s[i] <- g$s
  }
  list(form = form, kind = kind, slot = slot, mu = mu, s = s)
}

# Default prior columns of rows of known kind and natural init: today's
# prior in natural units (CONFIG-SPEC 5.12a, "Default priors"), centred on
# the row's start.
.opal_sel_default_priors <- function(init, kind, s) {
  family <- vapply(kind, function(k) .opal_sel_kinds[[k]]$prior, character(1), USE.NAMES = FALSE)
  sd <- vapply(kind, function(k) .opal_sel_kinds[[k]]$sd, numeric(1), USE.NAMES = FALSE)
  list(prior = family, par1 = init, par2 = ifelse(kind == "loc", sd * s, sd))
}

# Natural rows to engine columns: init, lower, upper (engine slots) of rows
# with context `ctx`. Rows without a kind are returned as they are. The
# default bounds are recognised with a tolerance of 1e-12 on the engine
# scale and an init inside its natural bounds is clamped into the engine
# bounds (B4).
.opal_sel_rows_to_engine <- function(rows, ctx, engine_lower = -7, engine_upper = 7) {
  ok <- !is.na(ctx$kind) & !is.na(ctx$s)
  conv <- function(x, bound) {
    out <- x
    if (any(ok)) {
      out[ok] <- .opal_sel_to_engine(x[ok], ctx$kind[ok], ctx$mu[ok], ctx$s[ok], bound = bound)
    }
    out
  }
  init <- conv(rows$init, FALSE)
  lower <- conv(rows$lower, TRUE)
  upper <- conv(rows$upper, TRUE)
  snap <- function(x, default) {
    near <- ok & is.finite(x) & abs(x - default) <= 1e-12
    x[near] <- default
    x
  }
  lower <- snap(lower, engine_lower)
  upper <- snap(upper, engine_upper)
  inside <- ok & is.finite(rows$init) & rows$init >= rows$lower & rows$init <= rows$upper
  init[inside] <- pmin(pmax(init[inside], lower[inside]), upper[inside])
  list(init = init, lower = lower, upper = upper)
}

# A prior of selectivity rows on the engine slots: type "normal" with the
# centre converted exactly and the spread by the slope. Rows with prior
# "none", or without context, are NA. `bad` marks rows whose prior family
# is not the one of their kind (the type check of setup_prior).
.opal_sel_priors_to_engine <- function(rows, ctx) {
  n <- nrow(rows)
  par1 <- par2 <- rep(NA_real_, n)
  has <- !is.na(rows$prior) & rows$prior != "none" & !is.na(ctx$kind) & !is.na(ctx$s)
  want <- vapply(ctx$kind, function(k) if (is.na(k)) NA_character_ else .opal_sel_kinds[[k]]$prior,
                 character(1), USE.NAMES = FALSE)
  bad <- has & rows$prior != want
  # Only priors whose parameters the prior check accepts are converted.
  centre_ok <- is.finite(rows$prior_par1) &
    ifelse(!is.na(want) & want %in% c("lognormal"), rows$prior_par1 > 0,
           ifelse(!is.na(want) & want == "logitnormal",
                  rows$prior_par1 > 0 & rows$prior_par1 < 1, TRUE))
  use <- has & !bad & centre_ok & is.finite(rows$prior_par2) & rows$prior_par2 > 0
  if (any(use)) {
    par1[use] <- .opal_sel_to_engine(rows$prior_par1[use], ctx$kind[use], ctx$mu[use], ctx$s[use])
    par2[use] <- rows$prior_par2[use] * .opal_sel_slope(ctx$kind[use], ctx$s[use])
  }
  list(par1 = par1, par2 = par2, bad = bad, want = want, used = use)
}

# Setup checks (CONFIG-SPEC 5.12a, 9.4) -------------------------------------------------

# A natural value that has no slot: a width, offset or shape <= 0, a
# probability outside (0, 1) (`setup_selectivity_value`). Returns TRUE when
# the value was reported.
.opal_setup_selectivity_value <- function(issue, kind, slot, version, x, cfg, quantity) {
  logrow <- kind %in% c("width", "dnwidth", "shape")
  bad <- (logrow && x <= 0) || (kind == "prob" && (x <= 0 || x >= 1))
  if (!bad) return(FALSE)
  unit <- if (.opal_sel_kinds[[kind]]$unit) {
    paste0(" ", .opal_sel_unit(cfg, quantity))
  } else ""
  issue("setup_selectivity_value", sprintf(
    "Selectivity '%s' of '%s' is %s%s; it must be %s%s.", slot, version, format(x), unit,
    if (kind == "prob") "in (0, 1)" else "> 0",
    if (kind == "prob" && (x == 0 || x == 1)) {
      " (use 1e-4 or 0.999, or the logistic form)"
    } else ""))
  TRUE
}

.opal_sel_unit <- function(cfg, quantity) {
  if (identical(quantity, "selectivity_age")) "yr" else .opal_setting(cfg, "length_units") %||% "cm"
}

# The message of setup_selectivity_no_grid (one per quantity).
.opal_sel_no_grid_text <- function(quantity, versions) {
  versions <- unique(versions)
  sprintf(
    "Selectivity %s %s %s %s to convert natural units; give them with opal_config(length_bins = ) or biology(n_age = ).",
    if (length(versions) == 1L) "version" else "versions",
    .opal_enumerate(versions, quote = TRUE, max = 6L),
    if (length(versions) == 1L) "needs" else "need",
    if (quantity == "selectivity_age") "the age classes" else "at least two model length bins")
}

# The width findings of a version (CONFIG-SPEC 9.4 setup_selectivity_implausible_width),
# used by opal_setup() (the form registry keeps `width_checks` apart from `check`
# for it): `named` the natural values by slot name, `estimated` a named logical,
# `grid` the version's grid. Returns a list of list(slot, value, text, shape);
# only estimated slots are reported.
.opal_sel_width_findings <- function(form, named, estimated, grid, quantity) {
  out <- list()
  shown <- function(x) format(signif(x, 6))
  unit <- grid$unit
  a95 <- if (identical(quantity, "selectivity_age")) "a95" else "L95"
  add <- function(slot, text, shape) {
    if (isTRUE(estimated[[slot]])) {
      out[[length(out) + 1L]] <<- list(slot = .opal_slot_display(slot, form, quantity),
                                       value = named[[slot]], text = text, shape = shape)
    }
  }
  # The 95% point: the version's location (its one "loc" slot) plus this width.
  upper95 <- function(width) {
    slots <- .opal_form_slots(quantity, form)
    x <- named[[slots$slot[slots$kind == "loc"]]] + named[[width]]
    if (x > grid$xmax) {
      add(width, sprintf("%s of %s %s lies above the largest grid value, %s %s", a95, shown(x),
                         unit, shown(grid$xmax), unit), "never95")
    }
  }
  too_wide <- function(slot, shape) {
    if (named[[slot]] > grid$span) {
      add(slot, sprintf("the width exceeds the grid span, %s %s", shown(grid$span), unit), shape)
    }
  }
  checks <- .opal_form(quantity, form)$width_checks
  for (slot in names(checks)) {
    if (checks[[slot]] == "never95") upper95(slot) else too_wide(slot, checks[[slot]])
  }
  out
}

# The message of one width finding.
.opal_sel_width_message <- function(version, finding, grid) {
  sprintf("%s of '%s' is %s %s: %s; %s. Check the value, or set bounds on it.",
          finding$slot, version, format(signif(finding$value, 6)), grid$unit, finding$text,
          switch(finding$shape,
                 never95 = "the curve never reaches 95% within the grid",
                 flat = "the curve is nearly flat over the grid",
                 rising = "the curve is still rising over the grid"))
}

# The `check` functions of the forms (form registry): `value` the natural values
# by slot name.
.opal_check_logistic <- function(version, value, grid, issue) {
  .opal_sel_outside(version, value, "l50", grid, "the curve is monotone over the grid",
                    .opal_slot_display("l50", "logistic", grid$quantity))
}

.opal_check_double_richards <- function(version, value, grid, issue) {
  .opal_sel_outside(version, value, "ascending_l50", grid,
                    "the curve has one limb over the grid",
                    .opal_slot_display("ascending_l50", "double_richards", grid$quantity))
}

# Also a peak that leaves no room for a plateau, and a peak or plateau end so
# near the grid edge that its limb is undefined there.
.opal_check_double_normal <- function(version, value, grid, issue) {
  .opal_sel_outside(version, value, "peak", grid, "the curve has one limb over the grid")
  shown <- function(x) format(signif(x, 6))
  unit <- grid$unit
  peak <- value[["peak"]]
  peak2 <- .opal_sel_peak2(value, grid)
  limit <- 0.99 * grid$xmax - grid$bw
  if (peak >= limit) {
    .opal_inform("setup_selectivity_plateau", sprintf(
      "peak of '%s' is %s %s, at or above %s %s: plateau_fraction has no plateau meaning there; peak2 is %s %s.",
      version, shown(peak), unit, shown(limit), unit, shown(peak2), unit))
  }
  edge <- function(slot, near) {
    issue("setup_selectivity_value", sprintf(
      "Selectivity '%s' of '%s' is %s %s, within 1e-6 of its limb's width of the grid edge; move the peak off the grid edge or narrow the limb.",
      slot, version, shown(near), unit))
  }
  if (abs(peak - grid$xmin) < 1e-6 * value[["ascending_width"]]) edge("peak", peak)
  if (abs(peak2 - grid$xmax) < 1e-6 * value[["descending_width"]]) edge("peak2", peak2)
}

# The length (age) at which the double normal's plateau ends (CONFIG-SPEC 5.12a).
.opal_sel_peak2 <- function(value, grid) {
  room <- 0.99 * grid$xmax - value[["peak"]] - grid$bw
  value[["peak"]] + grid$bw + value[["plateau_fraction"]] * room
}

# A location outside the grid.
.opal_sel_outside <- function(version, value, slot, grid, what, name = slot) {
  x <- value[[slot]]
  if (x >= grid$xmin && x <= grid$xmax) return(invisible(NULL))
  shown <- function(x) format(signif(x, 6))
  .opal_inform("setup_selectivity_outside_grid", sprintf(
    "%s of '%s' is %s %s, outside the range of the model grid's bin midpoints (%s-%s %s); %s.",
    name, version, shown(x), grid$unit, shown(grid$xmin), shown(grid$xmax), grid$unit, what))
}

# The estimated locations of a fit's selectivity curves (a 50% point, a peak) that lie outside the
# midpoints of the model's bins or its ages, with their value and the grid: for summary(). opal_setup() says it
# of the starting values (.opal_sel_outside()). There the curve has one limb over the grid, so it
# tells little of the location itself (#390). Empty without a fit, and where the fit has no names.
.opal_sel_off_grid <- function(x) {
  if (is.null(x$fit$opt$par)) return(character())
  tryCatch({
    rows <- .opal_named_rows(x)$rows
    rows <- rows[rows$parameter %in% "selectivity" & rows$kind %in% "loc", , drop = FALSE]
    grids <- if (.opal_is_v7(x)) .opal_sel_grids(x[["config"]]) else .opal_sel_fit_context(x)$sel_grids
    value <- .opal_sel_to_natural(rows$value, rows$kind, rows$mu, rows$s)
    shown <- function(v) format(signif(v, 4))
    out <- vapply(seq_len(nrow(rows)), function(i) {
      grid <- grids[[rows$quantity[i]]]
      if (is.null(grid) || (value[i] >= grid$xmin && value[i] <= grid$xmax)) return(NA_character_)
      # The other fleets or versions that have the same estimate.
      shared <- if (!is.na(rows$shared[i])) strsplit(rows$shared[i], "; ", fixed = TRUE)[[1L]]
      sprintf("%s %s %s (%s%s %s to %s %s)", rows$label[i], shown(value[i]), grid$unit,
              if (length(shared)) sprintf("shared with %s; ", .opal_enumerate(shared)) else "",
              if (rows$quantity[i] == "selectivity_age") "ages" else "bin midpoints",
              shown(grid$xmin), shown(grid$xmax), grid$unit)
    }, "")
    out[!is.na(out)]
  }, error = function(e) character())
}

# The version-level checks of the selectivity rows: no grid, a grid that is not
# equally spaced under a form that needs it, the form's own `check`, a width the
# grid cannot inform.
.opal_setup_check_selectivity <- function(cfg, issue) {
  cfg <- .opal_setup_in_use(cfg)
  p <- cfg$parameters
  v <- cfg$versions
  # Rows of partition groups other than "all" are offsets (stage 11a), not natural values.
  rows <- p[p$parameter == "selectivity" & p$group == .opal_default_group, , drop = FALSE]
  if (!nrow(rows)) return(invisible(NULL))
  grids <- .opal_sel_grids(cfg)
  keys <- unique(rows[c("quantity", "version")])
  no_grid <- list()
  # Finite natural values that are not finite on the engine's slot scale (a
  # subnormal width, a location of 1e308 on a small grid): the engine would
  # get -Inf or Inf.
  ctx <- .opal_sel_context(cfg, rows, grids)
  # Rows with missing bounds are the parameter-value check's (NA bounds): they are left out
  # here so that it reports them alone and the later checks still run.
  has_grid <- !is.na(ctx$kind) & !is.na(ctx$s) & is.finite(rows$init) &
    !is.na(rows$lower) & !is.na(rows$upper)
  conv <- list(init = rep(NA_real_, nrow(rows)))
  if (any(has_grid)) {
    sub <- lapply(ctx, function(x) x[has_grid])
    conv$init[has_grid] <- .opal_sel_rows_to_engine(rows[has_grid, , drop = FALSE], sub)$init
  }
  bad_init <- which(has_grid & !is.finite(suppressWarnings(conv$init)))
  for (i in utils::head(bad_init, 5L)) {
    issue("setup_parameter_value", sprintf(
      "Parameter 'selectivity' (slot '%s' of version '%s') is %s, which is not finite on the engine's slot scale; use a value the grid and the engine can represent.",
      ctx$slot[i], rows$version[i], format(rows$init[i])))
  }
  pri <- suppressWarnings(.opal_sel_priors_to_engine(rows, ctx))
  bad_prior <- which(pri$used & (!is.finite(pri$par1) | !is.finite(pri$par2)))
  for (i in utils::head(bad_prior, 5L)) {
    issue("setup_prior", sprintf(
      "Prior on 'selectivity' (slot '%s' of version '%s') has centre %s and spread %s, which are not finite on the engine's slot scale; use values the grid and the engine can represent.",
      ctx$slot[i], rows$version[i], format(rows$prior_par1[i]), format(rows$prior_par2[i])))
  }
  for (k in seq_len(nrow(keys))) {
    q <- keys$quantity[k]
    version <- keys$version[k]
    form <- v$form[v$quantity == q & v$version == version][1]
    tab <- .opal_form_slots(q, form)
    if (is.null(tab)) next
    r <- rows[rows$quantity == q & rows$version == version, , drop = FALSE]
    grid <- grids[[q]]
    if (is.null(grid)) {
      no_grid[[q]] <- c(no_grid[[q]], version)
      next
    }
    ord <- match(seq_len(nrow(tab)), r$index)
    if (anyNA(ord)) next
    init <- r$init[ord]
    estimated <- r$estimate[ord]
    if (anyNA(init) || !all(is.finite(init))) next
    named <- stats::setNames(init, tab$slot)
    # Values without a slot are the parameter-value check's.
    kinds <- tab$kind
    invalid <- (kinds %in% c("width", "dnwidth", "shape") & init <= 0) |
      (kinds == "prob" & (init <= 0 | init >= 1))
    if (any(invalid)) next
    if (.opal_form(q, form)$equal_grid && !grid$equal) {
      shown <- function(x) format(signif(x, 6))
      issue("setup_selectivity_grid", sprintf(
        "Selectivity version '%s' (%s) needs equally spaced %s; the grid has widths %s-%s %s. Use a logistic or double Richards form, or an equally spaced grid.",
        version, gsub("_", " ", form), if (q == "selectivity_age") "ages" else "length bins",
        shown(grid$wmin), shown(grid$wmax), grid$unit))
      next
    }
    check <- .opal_form_function(q, form, "check")
    if (!is.null(check)) check(version, named, c(grid, quantity = q), issue)
    for (finding in .opal_sel_width_findings(form, named, stats::setNames(estimated, tab$slot),
                                             grid, q)) {
      .opal_inform("setup_selectivity_implausible_width",
                   .opal_sel_width_message(version, finding, grid))
    }
  }
  # No grid: one problem per quantity, naming its versions.
  for (q in names(no_grid)) issue("setup_selectivity_no_grid", .opal_sel_no_grid_text(q, no_grid[[q]]))
  invisible(NULL)
}

# Summary and print (CONFIG-SPEC 5.12a, "The verbs") -----------------------------------

# One line per selectivity version of a configuration with a parametric
# form and rows: the slots by name (the unused ones hidden), the estimated
# ones starred, with value, unit and prior, then the derived quantities
# (`peak2`, `L95` or the descending limb's L50), never rows. A
# `selectivity_age` version shows the age names (a50, ...).
.opal_sel_describe <- function(cfg) {
  p <- cfg$parameters
  v <- cfg$versions
  vm <- cfg$version_map
  rows <- p[p$parameter == "selectivity" & p$group == .opal_default_group, , drop = FALSE]
  # A configuration of format 1 holds engine slots, not natural values.
  if (isTRUE(.opal_setting(cfg, "config_format") < 2L)) rows <- rows[0, , drop = FALSE]
  if (!nrow(rows)) return(.opal_data_frame(list(version = character(), quantity = character(),
                                                form = character(), fleets = character(),
                                                slots = character(), derived = character()), 0L))
  grids <- .opal_sel_grids(cfg)
  keys <- unique(rows[c("quantity", "version")])
  out <- lapply(seq_len(nrow(keys)), function(k) {
    q <- keys$quantity[k]
    version <- keys$version[k]
    form <- v$form[v$quantity == q & v$version == version][1]
    tab <- .opal_form_slots(q, form)
    if (is.null(tab)) return(NULL)
    r <- rows[rows$quantity == q & rows$version == version, , drop = FALSE]
    r <- r[match(seq_len(nrow(tab)), r$index), , drop = FALSE]
    grid <- grids[[q]]
    unit <- if (is.null(grid)) "" else grid$unit
    names <- if (q == "selectivity_age") tab$age else tab$slot
    fmt <- function(x) format(signif(x, 4))
    parts <- vapply(seq_len(nrow(tab)), function(j) {
      if (tab$kind[j] == "unused" || is.na(r$init[j])) return(NA_character_)
      u <- if (.opal_sel_kinds[[tab$kind[j]]]$unit) paste0(" ", unit) else ""
      prior <- switch(
        r$prior[j],
        none = "", normal = sprintf(" [normal %s +- %s%s]", fmt(r$prior_par1[j]),
                                    fmt(r$prior_par2[j]), u),
        lognormal = sprintf(" [lognormal %s x/ %s]", fmt(r$prior_par1[j]),
                            fmt(exp(r$prior_par2[j]))),
        logitnormal = sprintf(" [logitnormal %s +- %s (logit)]", fmt(r$prior_par1[j]),
                              fmt(r$prior_par2[j])),
        sprintf(" [%s %s, %s]", r$prior[j], fmt(r$prior_par1[j]), fmt(r$prior_par2[j])))
      sprintf("%s %s%s%s%s", names[j], fmt(r$init[j]), u, if (isTRUE(r$estimate[j])) "*" else "",
              prior)
    }, character(1))
    value <- stats::setNames(r$init, tab$slot)
    derive <- .opal_form_function(q, form, "derived")
    derived <- if (is.null(derive) || is.null(grid) || anyNA(value[tab$kind != "unused"])) "" else
      derive(value, grid, q)
    fleets <- unique(vm$target[vm$quantity == q & vm$version == version])
    data.frame(version = version, quantity = q, form = form,
               fleets = paste(fleets[!is.na(fleets)], collapse = ", "),
               slots = paste(parts[!is.na(parts)], collapse = ", "), derived = derived,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  if (is.null(out)) out <- .opal_data_frame(list(version = character(), quantity = character(),
                                                  form = character(), fleets = character(),
                                                  slots = character(), derived = character()), 0L)
  row.names(out) <- NULL
  out
}

# The `derived` functions of the forms (form registry): what summary() shows after
# the slots.
.opal_derived_logistic <- function(value, grid, quantity) {
  sprintf("%s %s %s", if (quantity == "selectivity_age") "a95" else "L95",
          format(signif(value[["l50"]] + value[["l95_minus_l50"]], 4)), grid$unit)
}

.opal_derived_double_normal <- function(value, grid, quantity) {
  sprintf("peak2 %s %s", format(signif(.opal_sel_peak2(value, grid), 4)), grid$unit)
}

.opal_derived_double_richards <- function(value, grid, quantity) {
  sprintf("%s of the descending limb %s %s", if (quantity == "selectivity_age") "a50" else "L50",
          format(signif(value[["ascending_l50"]] + value[["descending_offset"]], 4)), grid$unit)
}
