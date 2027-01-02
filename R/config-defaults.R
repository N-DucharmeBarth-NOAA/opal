# Data-driven defaults of opal_config() (#246) ----------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.9 and 9.2. After the structure (#239-#241)
# and the biological inputs (R/config-biology.R), opal_config() writes the
# values it derives from the data, each by a documented rule, and lists them
# in one message (config_default_derived):
#
# * selectivity: every active selectivity version's slots, started from the
#   pooled compositions of the fleets that use it (.opal_selectivity_start());
# * B0 of each pool: unfished total biomass `.opal_b0_catch_multiple` times
#   the largest annual catch (.opal_b0_start());
# * under the default preset, the Dirichlet-multinomial for every
#   composition (dispersion estimated per fleet; .opal_config_compositions(),
#   project lead, 2026-12-15; config_default_likelihood), and opal 0.2.0's
#   prior types and SDs centred on the starting values
#   (.opal_default_priors(); gap U5), listed by config_default_priors;
# * under the legacy preset, the rows these rules write as defaults have
#   origin "preset" (CONFIG-SPEC 5.3, #242).

# Unfished total biomass as a multiple of the largest annual catch (A15).
# Calibrated on the bundled models whose reference fits pass (fitted ratios
# 18.6, Opakapaka, and 9.7, IO yellowfin), rounded up: a B0 too low crashes
# the start, one too high only moves it. A package constant, reported in the
# message; change B0 with parameter_values().
.opal_b0_catch_multiple <- 20

# 0.2.0's prior types and SDs (get_priors()) by table parameter, centred on
# the row's `init`. Log-transformed parameters take a lognormal prior (a
# normal prior on the estimation scale, CONFIG-SPEC 5.9 and R11); the
# untransformed ones a normal prior, with SDs in table units (`age` scaled:
# growth_t50's SD of 2 steps is 2 * dt years).
.opal_default_prior_rules <- list(
  B0 = list(type = "lognormal", sd = 1),
  # 5 for the q of the vulnerable stock (#302): its prior is one on the size of the stock too,
  # and every index adds one.
  catchability = list(type = "lognormal", sd = 1.5, sd_uncentred = 5),
  selectivity = list(type = "normal", sd = 2),
  growth_L1 = list(type = "lognormal", sd = 0.1),
  growth_L2 = list(type = "lognormal", sd = 0.2),
  growth_k = list(type = "lognormal", sd = 0.3),
  growth_k_multiplier = list(type = "lognormal", sd = 0.3),
  growth_richards_b = list(type = "normal", sd = 0.5),
  growth_L0 = list(type = "lognormal", sd = 0.1),
  growth_rmax = list(type = "lognormal", sd = 0.3),
  growth_k_cessation = list(type = "lognormal", sd = 0.5),
  growth_t50 = list(type = "normal", sd = 2, age = TRUE),
  growth_cv_1 = list(type = "lognormal", sd = 0.3),
  growth_cv_2 = list(type = "lognormal", sd = 0.3),
  growth_sd_1 = list(type = "lognormal", sd = 0.3),
  growth_sd_2 = list(type = "lognormal", sd = 0.3),
  # 0.2.0's normal(0, 2) on log_lf_tau; lognormal with median 1 here (the
  # start), the same density.
  length_comp_theta = list(type = "lognormal", sd = 2),
  weight_comp_theta = list(type = "lognormal", sd = 2))

# The rule of a parameter, in the unit that catchability has in `cfg`.
.opal_default_prior_rule <- function(parameter, cfg = NULL) {
  rule <- .opal_default_prior_rules[[parameter]]
  if (!is.null(rule$sd_uncentred) && !is.null(cfg) &&
        .opal_catchability_unit(cfg) == "uncentred") rule$sd <- rule$sd_uncentred
  rule
}

# The defaults opal_config() writes after the structure tables: biology
# (when given), selectivity starts, B0 and the default priors, with their
# messages.
.opal_config_defaults <- function(cfg, biology) {
  defaults <- character()
  if (!is.null(biology)) {
    if (!inherits(biology, "opal_biology")) {
      .opal_abort("config_argument", sprintf(
        "opal_config(): `biology` must be made by biology(), not %s.", class(biology)[1]))
    }
    out <- .opal_config_biology(cfg, biology)
    cfg <- out$cfg
    defaults <- out$defaults
  }
  derived <- character()
  # Catchability: started from the index's scale.
  q <- .opal_config_catchability(cfg)
  cfg <- q$cfg
  # Selectivity: rows of every version with a form, started from the data.
  sel <- .opal_config_selectivity(cfg)
  cfg <- sel$cfg
  derived <- c(derived, sel$derived)
  if (!is.null(biology)) {
    b0 <- .opal_config_b0(cfg)
    cfg <- b0$cfg
    derived <- c(derived, b0$derived)
  }
  preset <- .opal_setting(cfg, "preset")
  if (preset == "default") cfg <- .opal_config_compositions(cfg)
  if (.opal_preset_catchability_unit[[preset]] == "uncentred") {
    q <- .opal_config_uncentred(cfg, q$versions)
    cfg <- q$cfg
  }
  derived <- c(q$derived, derived)
  if (length(defaults)) {
    .opal_inform("config_biology_default", sprintf(
      "Defaults from the biological inputs: %s.", paste(defaults, collapse = "; ")))
  }
  if (length(derived)) {
    .opal_inform("config_default_derived", sprintf(
      "Defaults derived from the data: %s.", paste(derived, collapse = "; ")))
  }
  if (preset == "default") {
    p <- .opal_default_priors(cfg$parameters, .opal_setting(cfg, "dt"), cfg)
    if (length(p$set)) {
      cfg$parameters <- p$rows
      .opal_inform("config_default_priors", sprintf(
        "Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): %s. Change them with priors().",
        .opal_prior_summary(p$set, .opal_setting(cfg, "dt"), cfg)))
    }
  } else {
    # Legacy preset: rows written as defaults are the preset's (CONFIG-SPEC
    # 5.3; the same rule as #242's for #240's rows). Rows set from the data
    # keep "data", from the user's inputs "user".
    for (table in c("parameters", "likelihood")) {
      o <- cfg[[table]]$origin
      cfg[[table]]$origin[o == "default"] <- "preset"
    }
  }
  cfg
}

# Compositions (default preset) ----------------------------------------------------------

# The Dirichlet-multinomial for every composition row (opal 0.2.0's saturating
# form, SS3 CompError 2: concentration theta x the predicted proportions), with one
# dispersion row per fleet and composition type, theta 1, estimated (its
# default prior, 0.2.0's normal(0, 2) on log theta, comes with the others).
# The data then weigh themselves: a sample of n has effective size
# n (1 + theta) / (n + theta). Said by config_default_likelihood, which
# names opal_data_weights() for the weights after a fit.
.opal_config_compositions <- function(cfg) {
  lk <- cfg$likelihood
  comp <- lk$component %in% c("length_composition", "weight_composition")
  if (!any(comp)) return(cfg)
  lk$distribution[comp] <- "dirichlet_multinomial"
  cfg$likelihood <- lk
  dt <- .opal_setting(cfg, "dt")
  rows <- lapply(which(comp), function(k) {
    parameter <- if (lk$component[k] == "length_composition") "length_comp_theta" else
      "weight_comp_theta"
    .opal_parameter_rows("composition_dispersion", parameter, 1, dt, target = lk$target[k],
                         group = lk$group[k], estimate = TRUE)
  })
  p <- cfg$parameters
  cfg$parameters <- .opal_replace_rows(p, rep(FALSE, nrow(p)), do.call(rbind, rows),
                                       .opal_last_row(p$quantity == "index_observation"))
  .opal_inform("config_default_likelihood", sprintf(
    "Compositions: Dirichlet-multinomial for %s, with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = \"multinomial\") restores the multinomial.",
    .opal_enumerate(unique(lk$target[comp]), quote = TRUE, max = 10L)))
  cfg
}

# Default priors --------------------------------------------------------------------------

# Rows of `p` whose parameter has a 0.2.0 prior rule and no prior get it,
# centred on `init`. Returns list(rows, set): the table and the parameters
# that got priors.
.opal_default_priors <- function(p, dt, cfg = NULL) {
  set <- character()
  for (parameter in names(.opal_default_prior_rules)) {
    i <- p$parameter == parameter & p$prior == "none"
    # A B0 the catch rule could not derive keeps no prior (it is a placeholder).
    if (parameter == "B0") i <- i & p$origin %in% c("data", "user")
    if (!any(i)) next
    if (parameter == "selectivity") {
      # Per slot kind, in natural units (CONFIG-SPEC 5.12a); rows without a
      # grid to convert on keep none.
      ctx <- .opal_sel_context(cfg, p[i, , drop = FALSE])
      ok <- !is.na(ctx$kind) & !is.na(ctx$s)
      if (!any(ok)) next
      j <- which(i)[ok]
      d <- .opal_sel_default_priors(p$init[j], ctx$kind[ok], ctx$s[ok])
      p$prior[j] <- d$prior
      p$prior_par1[j] <- d$par1
      p$prior_par2[j] <- d$par2
      set <- c(set, parameter)
      next
    }
    rule <- .opal_default_prior_rule(parameter, cfg)
    p$prior[i] <- rule$type
    p$prior_par1[i] <- p$init[i]
    p$prior_par2[i] <- if (isTRUE(rule$age)) rule$sd * dt else rule$sd
    set <- c(set, parameter)
  }
  list(rows = p, set = set)
}

.opal_prior_summary <- function(set, dt, cfg) {
  parts <- vapply(set, function(parameter) {
    if (parameter == "selectivity") {
      return("selectivity normal SD 2 grid SDs (locations), lognormal SD 2 of the log (widths, shapes; 1 for the double normal's widths), logitnormal SD 2 on the logit (probabilities)")
    }
    rule <- .opal_default_prior_rule(parameter, cfg)
    sprintf("%s %s SD %s%s", parameter, rule$type,
            format(if (isTRUE(rule$age)) rule$sd * dt else rule$sd),
            if (rule$type == "lognormal") " (of the log)" else "")
  }, character(1))
  paste(parts, collapse = ", ")
}

# Catchability starts ------------------------------------------------------------------

# Catchability of every estimated version with a default row: the geometric
# mean of the values of the indices that use it (inside the calendar). In
# the engine's unit (q relative to the index's centred prediction, whose
# geometric mean is 1; CONFIG-SPEC 5.12) that is the q at which the
# predictions match the data's level, whatever the index's units. 0.2.0's
# bounds (0.001 to 10) assume indices scaled to a mean near 1; they are
# scaled by the same factor. Origin "data".
.opal_config_catchability <- function(cfg) {
  p <- cfg$parameters
  i <- which(p$parameter == "catchability" & p$origin %in% c("default", "preset"))
  set <- character()
  for (k in i) {
    g <- .opal_index_scale(cfg, p$version[k])
    if (is.null(g)) next
    p$init[k] <- g
    p$lower[k] <- 0.001 * g
    p$upper[k] <- 10 * g
    p$origin[k] <- "data"
    set <- c(set, sprintf("%s %s", p$version[k], format(signif(g, 4))))
  }
  cfg$parameters <- p
  derived <- if (length(set)) sprintf(
    "catchability %s (the geometric mean of the index; bounds 0.001 to 10 times it)",
    .opal_enumerate(set, max = 10L)) else character()
  list(cfg = cfg, derived = derived, versions = p$version[i])
}

# The same in the unit "uncentred", when the rest of the model has its starting values.
.opal_config_uncentred <- function(cfg, versions) {
  cfg$settings <- .opal_place_setting(cfg$settings, "catchability_unit", "uncentred")
  cfg <- .opal_uncentred_start(cfg, versions)
  p <- cfg$parameters
  k <- which(p$parameter == "catchability" & p$version %in% versions & p$origin == "data")
  list(cfg = cfg, derived = if (length(k)) sprintf(
    "catchability %s (the level of the index over the unfished vulnerable stock at the starting values; bounds 0.001 to 1000 times it)",
    .opal_enumerate(sprintf("%s %s", p$version[k], format(signif(p$init[k], 4))), max = 10L)) else
      character())
}

# The geometric mean of the values of the indices at the steps at which they use catchability
# version `version`, or NULL.
.opal_index_scale <- function(cfg, version) {
  vm <- cfg$version_map
  targets <- unique(vm$target[vm$quantity == "catchability" & vm$version == version])
  ind <- cfg$data$indices
  ind <- ind[ind$index %in% targets, , drop = FALSE]
  if (!nrow(ind)) return(NULL)
  steps_of <- lapply(stats::setNames(nm = unique(ind$index)), function(target) {
    .opal_version_lookup(cfg, "catchability", target)
  })
  tm <- cfg$timing[cfg$timing$process == "index", , drop = FALSE]
  key <- function(target, x) paste(target, x$year, x$month, x$season, sep = "\r")
  step <- tm$step[match(key(ind$index, ind), key(tm$target, tm))]
  # The steps of a version: all, or those of a block or season.
  uses <- vapply(seq_along(step), function(i) {
    if (is.na(step[i])) return(FALSE)
    v <- steps_of[[ind$index[i]]]
    version %in% v$version[v$step == step[i]]
  }, NA)
  value <- ind$value[uses]
  if (!length(value)) return(NULL)
  exp(mean(log(value)))
}

# Selectivity starts -------------------------------------------------------------------

# Rows of every selectivity version whose form has named slots that has
# no rows yet, through .opal_selectivity_rows(): origin "data" when started
# from compositions, else "default".
.opal_config_selectivity <- function(cfg) {
  v <- cfg$versions
  sel <- v$quantity %in% c("selectivity_length", "selectivity_age") &
    lengths(Map(.opal_form_slots, v$quantity, v$form)) > 0L
  rows <- list()
  from_data <- character()
  pooled <- character()
  none <- character()
  no_grid <- character()
  for (k in which(sel)) {
    have <- cfg$parameters$quantity == v$quantity[k] & cfg$parameters$version %in% v$version[k]
    if (any(have)) next
    r <- .opal_selectivity_rows(cfg, v$quantity[k], v$version[k], v$form[k], origin = "default")
    if (isTRUE(r$no_grid)) {
      no_grid <- c(no_grid, v$version[k])
      next
    }
    rows[[length(rows) + 1L]] <- r$rows
    if (identical(r$source, "own")) from_data <- c(from_data, v$version[k])
    if (identical(r$source, "pooled")) pooled <- c(pooled, v$version[k])
    if (is.null(r$source)) none <- c(none, v$version[k])
  }
  if (length(rows)) {
    p <- cfg$parameters
    first <- which(!(p$quantity %in% c("stock_recruit", "growth", "growth_variability",
                                       names(.opal_biology_vectors), "length_weight")))[1]
    new <- do.call(rbind, rows)
    cfg$parameters <- .opal_replace_rows(p, rep(FALSE, nrow(p)), new,
                                         if (is.na(first)) NULL else first - 1L)
  }
  derived <- character()
  if (length(from_data)) {
    derived <- c(derived, sprintf(
      "selectivity of %s from %s compositions (50%% at the lengths where the pooled composition is half its mode, full at the mode)",
      .opal_enumerate(from_data, quote = TRUE), if (length(from_data) == 1L) "its" else "their"))
  }
  if (length(pooled)) {
    derived <- c(derived, sprintf(
      "selectivity of %s, without compositions of %s own, from the compositions of all fleets",
      .opal_enumerate(pooled, quote = TRUE), if (length(pooled) == 1L) "its" else "their"))
  }
  if (length(no_grid)) {
    derived <- c(derived, sprintf(
      "no selectivity rows for %s yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist",
      .opal_enumerate(no_grid, quote = TRUE)))
  }
  list(cfg = cfg, derived = derived)
}

# The parameter rows of a selectivity version under `form` (CONFIG-SPEC
# 5.12; the form's slots in the form registry), started from the
# compositions of the fleets that use it when the data and the model allow
# (.opal_selectivity_start()). Returns list(rows, source): source "own",
# "pooled", or NULL for the form's fixed defaults.
.opal_selectivity_rows <- function(cfg, quantity, version, form, origin) {
  dt <- .opal_setting(cfg, "dt")
  slots <- .opal_form_slots(quantity, form)
  grid <- .opal_sel_grid(cfg, quantity)
  # Without a grid there is nothing to convert natural units on (5.12a, B1).
  if (is.null(grid)) return(list(rows = NULL, source = NULL, no_grid = TRUE))
  start <- .opal_selectivity_start(cfg, quantity, version, form)
  engine <- if (is.null(start)) slots$init else start$init
  kind <- slots$kind
  natural <- function(p) .opal_sel_to_natural(p, kind, grid$mu, grid$s)
  rows <- .opal_parameter_rows(quantity, "selectivity", natural(engine), dt, version = version,
                               index = seq_len(nrow(slots)), estimate = slots$estimate,
                               lower = natural(slots$lower), upper = natural(slots$upper),
                               origin = if (is.null(start) || origin == "user") origin else "data")
  rows$transform <- vapply(kind, function(k) .opal_sel_kinds[[k]]$transform, character(1),
                           USE.NAMES = FALSE)
  list(rows = rows, source = start$source, no_grid = FALSE)
}

# Starting slots of a selectivity version from compositions: the pooled
# composition of the fleets that use the version (all fleets when they have
# none), on the model length grid, gives its mode and the lengths where it
# is half the mode below and above (`.opal_composition_shape()`). The form's
# `start` function turns them into slots (below). Age selectivity reads the
# lengths as ages through the mean length at age (the growth rows). NULL
# when there is no grid, no composition, or (age selectivity) no growth, and
# for a form without a `start` function.
.opal_selectivity_start <- function(cfg, quantity, version, form) {
  start <- .opal_form_function(quantity, form, "start")
  if (is.null(start)) return(NULL)
  mids <- .opal_grid_mids(cfg)
  if (is.null(mids) || length(mids) < 2L) return(NULL)
  vm <- cfg$version_map
  fleets <- unique(vm$target[vm$quantity == quantity & vm$version == version])
  density <- .opal_composition_density(cfg, fleets)
  source <- "own"
  if (is.null(density)) {
    density <- .opal_composition_density(cfg, cfg$data$fleets$fleet)
    source <- "pooled"
  }
  if (is.null(density)) return(NULL)
  shape <- .opal_composition_shape(density, mids)
  x <- mids
  if (quantity == "selectivity_age") {
    curve <- .opal_config_growth_curve(cfg)
    if (is.null(curve)) return(NULL)
    ages <- seq_along(curve)
    to_age <- function(l) {
      # The mean length at age is increasing; lengths outside it take the
      # first or last age.
      stats::approx(curve, ages, xout = l, rule = 2, ties = mean)$y
    }
    # to_age() gives positions among the age classes (1, 2, ...); the engine
    # ages start at min_age / dt steps.
    first <- .opal_first_age(cfg)
    shape <- lapply(shape, function(l) to_age(l) + first - 1)
    x <- first + ages - 1
  }
  step <- x[2] - x[1]
  slots <- .opal_form_slots(quantity, form)
  init <- start(list(x = x, mu = mean(x), sd = stats::sd(x), step = step,
                     left = min(shape$left, shape$peak - step), peak = shape$peak,
                     right = max(shape$right, shape$peak + step), slots = slots))
  # Estimated slots start inside their bounds: 0.1 from them, less for a narrow
  # range (0.2.0's bounds of -7 and 7 give -6.9 to 6.9).
  margin <- pmin(0.1, (slots$upper - slots$lower) / 20)
  inside <- pmin(pmax(init, slots$lower + margin), slots$upper - margin)
  init[slots$estimate] <- inside[slots$estimate]
  list(init = init, source = source)
}

# The `start` functions of the forms (form registry): engine slots from `g`,
# list(x, mu, sd, step, left, peak, right, slots): the grid, its mean, SD and
# step, the composition's mode and half-mode lengths (at least a step from the
# mode), and the form's slots.
# Logistic: 50% at the lower half-mode length, 95% at the mode.
.opal_start_logistic <- function(g) {
  c((g$left - g$mu) / g$sd, log((g$peak - g$left) / g$sd), 0, 0, 0, 0)
}

# Double normal: peak at the mode, a short plateau, ascending and descending
# widths with selectivity 0.5 at the half-mode lengths, start and end at the
# form's fixed defaults. A mode on the edge of the grid (the midpoint of the first bin, the first age)
# gives a peak half a step above it: on the edge the ascending limb is undefined and opal_setup()
# stops.
.opal_start_double_normal <- function(g) {
  plateau <- -4
  if (abs(g$peak - g$x[1L]) < 1e-3 * g$step) g$peak <- g$x[1L] + g$step / 2
  peak2 <- g$peak + g$step +
    (0.99 * g$x[length(g$x)] - g$peak - g$step) / (1 + exp(-plateau))
  down <- max(g$right - peak2, g$step)
  c((g$peak - g$mu) / g$sd, plateau, log((g$peak - g$left)^2 / log(2) / g$sd^2),
    log(down^2 / log(2) / g$sd^2), g$slots$init[g$slots$slot %in% c("start", "end")])
}

# Double Richards: ascending limb as the logistic, descending limb 50% at the
# upper half-mode length and 5% one half-width beyond it, shapes 1.
.opal_start_double_richards <- function(g) {
  c((g$left - g$mu) / g$sd, log((g$peak - g$left) / g$sd), 0,
    log((g$right - g$left) / g$sd), log(max(g$right - g$peak, g$step) / g$sd), 0)
}

# Mean length at the age classes from the growth rows of the version in
# use, or NULL without growth rows. `adjusted`: with the K multipliers and the plus
# group's adjustment, which the starting values derived from the curve leave out.
.opal_config_growth_curve <- function(cfg, adjusted = FALSE) {
  p <- cfg$parameters
  v <- cfg$versions
  growth <- unique(cfg$version_map$version[cfg$version_map$quantity == "growth"])
  n_age <- .opal_setting(cfg, "n_age")
  if (length(growth) != 1L || is.null(n_age)) return(NULL)
  rows <- p[p$quantity == "growth" & p$version %in% growth, , drop = FALSE]
  values <- stats::setNames(as.list(rows$init), rows$parameter)
  form <- v$form[v$quantity == "growth" & v$version == growth][1]
  if (!all(.opal_form_required("growth", form) %in% names(values))) return(NULL)
  curve <- tryCatch(.opal_growth_curve(values, form, n_age, .opal_setting(cfg, "dt"),
                                       .opal_first_growth_age(cfg),
                                       if (adjusted) .opal_growth_adjustments(cfg, rows, form)),
                    error = function(e) NULL)
  if (is.null(curve) || any(!is.finite(curve))) NULL else curve
}

# The K multipliers and the plus group's adjustment of a growth version, as arguments of
# get_growth(). `rows` are its parameter rows.
.opal_growth_adjustments <- function(cfg, rows, form) {
  if (form != "von_bertalanffy") return(list())
  k <- rows[rows$parameter == "growth_k_multiplier", , drop = FALSE]
  k <- k[order(k$index), , drop = FALSE]
  c(if (nrow(k)) list(log_k_mult = log(k$init),
                      k_mult_ages = .opal_k_multiplier_ages(k$index, .opal_first_growth_age(cfg))),
    list(plus_group_adjust =
           identical(.opal_setting(cfg, "growth_plus_group"), "ss3_approximation")))
}

# The pooled composition of `fleets` on the model length grid: each
# sample's proportions, spread uniformly over its bins and summed into the
# model bins they overlap, averaged over samples (every sample counts
# equally). Weight samples are read as lengths through the length-weight
# rows (skipped without them). NULL without samples.
.opal_composition_density <- function(cfg, fleets) {
  comps <- cfg$data$compositions
  if (!nrow(comps)) return(NULL)
  comps <- comps[comps$fleet %in% fleets & comps$count > 0, , drop = FALSE]
  n_step <- nrow(cfg$calendar)
  comps <- .opal_comps_in_calendar(comps, cfg$data$seasons, .opal_setting(cfg, "first_year"),
                                   n_step, .opal_setting(cfg, "dt"),
                                   .opal_setting(cfg, "year_start_month"))
  if (!nrow(comps)) return(NULL)
  lower <- comps$bin_lower
  upper <- comps$bin_upper
  units <- if ("bin_units" %in% names(comps)) comps$bin_units else rep(NA_character_, nrow(comps))
  length_units <- .opal_setting(cfg, "length_units")
  mass_units <- .opal_setting(cfg, "mass_units")
  is_weight <- comps$type == "weight"
  for (k in which(!is.na(units))) {
    to <- if (is_weight[k]) mass_units else length_units
    lower[k] <- .opal_unit_convert(lower[k], units[k], to)
    upper[k] <- .opal_unit_convert(upper[k], units[k], to)
  }
  if (any(is_weight)) {
    p <- cfg$parameters
    a <- p$init[p$parameter == "length_weight_a"]
    b <- p$init[p$parameter == "length_weight_b"]
    if (length(a) == 1L && length(b) == 1L) {
      lower[is_weight] <- (lower[is_weight] / a)^(1 / b)
      upper[is_weight] <- (upper[is_weight] / a)^(1 / b)
    } else {
      keep <- !is_weight
      comps <- comps[keep, , drop = FALSE]
      lower <- lower[keep]
      upper <- upper[keep]
      if (!nrow(comps)) return(NULL)
    }
  }
  start <- .opal_setting(cfg, "length_bin_start")
  width <- .opal_setting(cfg, "length_bin_width")
  count <- .opal_setting(cfg, "length_bin_count")
  edges <- start + (0:count) * width
  sample <- paste(comps$fleet, comps$type, comps$year, comps$month, comps$season,
                  if ("sex" %in% names(comps)) comps$sex else "", sep = "\r")
  total <- stats::ave(comps$count, sample, FUN = sum)
  share <- comps$count / total / length(unique(sample))
  density <- numeric(count)
  for (j in seq_len(count)) {
    overlap <- pmax(0, pmin(upper, edges[j + 1L]) - pmax(lower, edges[j]))
    density[j] <- sum(share * overlap / (upper - lower))
  }
  if (sum(density) <= 0) return(NULL)
  density
}

# The mode of a density on the grid (after a 1-2-1 smoothing) and the
# lengths where it falls to half the mode below and above (interpolated
# between midpoints; the grid's first or last midpoint when it does not).
.opal_composition_shape <- function(density, mids) {
  n <- length(density)
  d <- density
  if (n >= 3L) d <- (c(d[1], d[-n]) + 2 * d + c(d[-1], d[n])) / 4
  j <- which.max(d)
  half <- d[j] / 2
  left <- mids[1]
  if (j > 1L) {
    below <- which(d[seq_len(j - 1L)] <= half)
    if (length(below)) {
      i <- max(below)
      left <- mids[i] + (half - d[i]) / (d[i + 1L] - d[i]) * (mids[i + 1L] - mids[i])
    }
  }
  right <- mids[n]
  if (j < n) {
    above <- which(d[(j + 1L):n] <= half)
    if (length(above)) {
      i <- j + min(above)
      right <- mids[i - 1L] + (d[i - 1L] - half) / (d[i - 1L] - d[i]) * (mids[i] - mids[i - 1L])
    }
  }
  list(left = left, peak = mids[j], right = right)
}

# B0 from the catch ------------------------------------------------------------------------

# B0 of each stock-recruit version written by biology(): the spawning
# output of an unfished population whose total biomass is
# `.opal_b0_catch_multiple` times the largest annual catch (model years;
# every fleet; catch in numbers weighed at the unfished mean weight). Per
# recruit (.opal_per_recruit()): unfished numbers at age from M (plus
# group), weight and spawning output at age. R0 = biomass / biomass per
# recruit; B0 = R0 x spawning output per recruit.
.opal_config_b0 <- function(cfg) {
  p <- cfg$parameters
  i <- which(p$parameter == "B0" & p$origin == "data")
  if (!length(i)) return(list(cfg = cfg, derived = character()))
  not_derived <- function(reason) {
    # The row keeps its placeholder start, as a default (no prior is centred
    # on it, .opal_default_priors()).
    p$origin[i] <- "default"
    cfg$parameters <- p
    .opal_inform("config_b0_not_derived", sprintf(
      "B0 is not derived from the data: %s. It starts at 1; set it with parameter_values(cfg, \"B0\", init = ).",
      reason))
    list(cfg = cfg, derived = character())
  }
  pr <- .opal_per_recruit(cfg)
  if (is.null(pr) || !is.finite(pr$spawning) || pr$spawning <= 0 || !is.finite(pr$biomass) ||
      pr$biomass <= 0) {
    return(not_derived(
      "the spawning output or biomass per recruit is not positive (check maturity, fecundity and weight)"))
  }
  catch <- .opal_annual_catch(cfg, pr$biomass / pr$numbers)
  if (is.null(catch)) return(not_derived("there is no positive catch in the model years"))
  biomass <- .opal_b0_catch_multiple * catch$largest
  b0 <- biomass / pr$biomass * pr$spawning
  p$init[i] <- b0
  cfg$parameters <- p
  unit <- .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"),
                                  .opal_setting(cfg, "count_units"))
  list(cfg = cfg, derived = sprintf(
    "B0 %s (the spawning output of an unfished population of %s times the largest annual catch, %s %s in %d, a multiple calibrated on the bundled models%s)",
    format(signif(b0, 4)), format(.opal_b0_catch_multiple), format(signif(catch$largest, 4)),
    unit, catch$year,
    if (catch$numbers) "; catch in numbers weighed at the unfished mean weight" else ""))
}

# SD of length at the age classes as opal_model() computes it (Copilot C5
# on PR 289): the variability form's dispatch ("cv": CV linear in length;
# "sd": SD linear in length, held outside A1 and A2) and the engine's
# reference lengths (L1 and L2; under cessation the curve at A1 and A2).
# NULL when a needed row is missing.
.opal_config_sd_at_age <- function(cfg, curve) {
  dt <- .opal_setting(cfg, "dt")
  p <- cfg$parameters
  value <- function(parameter) {
    rows <- .opal_rows_in_use(cfg, parameter)
    if (length(rows)) p$init[rows[1]] else NULL
  }
  v <- cfg$versions
  form_of <- function(quantity) {
    used <- unique(cfg$version_map$version[cfg$version_map$quantity == quantity])
    v$form[v$quantity == quantity & v$version %in% used][1]
  }
  # The reference ages as places among the age classes, which get_sd_at_age() counts from 1.
  A <- .opal_whole_steps(c(value("growth_ref_age_1"), value("growth_ref_age_2")) / dt) -
    .opal_first_growth_age(cfg) + 1
  if (length(A) != 2L) return(NULL)
  if (identical(form_of("growth"), "cessation")) {
    L <- curve[pmin(pmax(round(A), 1L), length(curve))]
  } else {
    L <- c(value("growth_L1"), value("growth_L2"))
  }
  if (length(L) != 2L) return(NULL)
  if (identical(form_of("growth_variability"), "sd")) {
    sd <- c(value("growth_sd_1"), value("growth_sd_2"))
    if (length(sd) != 2L) return(NULL)
    return(get_sd_at_age(curve, L[1], L[2], sd_model = "sd", log_SD1 = log(sd[1]),
                         log_SD2 = log(sd[2]), A1 = A[1], A2 = A[2]))
  }
  cv <- c(value("growth_cv_1"), value("growth_cv_2"))
  if (length(cv) != 2L) return(NULL)
  held <- .opal_growth_cv_outside(cfg) == "held"
  get_sd_at_age(curve, L[1], L[2], log(cv[1]), log(cv[2]), A1 = if (held) A[1],
                A2 = if (held) A[2])
}

# Per-recruit quantities of the unfished population from the biology rows
# (version "base"): sums over age classes of unfished numbers (`numbers`),
# biomass (`biomass`, model biomass units per recruit) and spawning output
# (`spawning`). Length-based vectors (by their recorded basis) go to age
# through the length distribution at age (.opal_length_key(), with the engine's SD at
# age, .opal_config_sd_at_age()). NULL when a needed row is missing.
.opal_per_recruit <- function(cfg) {
  cfg <- .opal_fill_default_fecundity(cfg)
  dt <- .opal_setting(cfg, "dt")
  n_age <- .opal_setting(cfg, "n_age")
  curve <- .opal_config_growth_curve(cfg)
  mids <- .opal_grid_mids(cfg)
  if (is.null(n_age) || is.null(curve) || is.null(mids)) return(NULL)
  p <- cfg$parameters
  value <- function(parameter) {
    r <- p[p$parameter == parameter, , drop = FALSE]
    if (!nrow(r)) return(NULL)
    r$init[order(r$index)]
  }
  sd_a <- .opal_config_sd_at_age(cfg, curve)
  if (is.null(sd_a)) return(NULL)
  width <- .opal_setting(cfg, "length_bin_width")
  lower <- mids - width / 2
  pla <- .opal_length_key(lower, lower + width, curve, sd_a, .opal_length_grid_tails(cfg))
  # Each vector at age, by its version's recorded basis (not its length;
  # Copilot C1 on PR 289).
  v <- cfg$versions
  vm <- cfg$version_map
  at_age <- function(parameter) {
    x <- value(parameter)
    if (is.null(x)) return(NULL)
    used <- unique(vm$version[vm$quantity == parameter])
    basis <- v$basis[v$quantity == parameter & v$version %in% used][1]
    if (is.na(basis)) basis <- if (length(x) == n_age) "age" else "length"
    if (basis == "age" && length(x) == n_age) return(x)
    if (basis == "length" && length(x) == length(mids)) return(c(t(pla) %*% x))
    NULL
  }
  M <- at_age("natural_mortality")
  if (is.null(M)) return(NULL)
  weight <- at_age("weight")
  if (is.null(weight)) {
    a <- value("length_weight_a")
    b <- value("length_weight_b")
    if (is.null(a) || is.null(b)) return(NULL)
    weight <- c(t(pla) %*% (a * mids^b))
  }
  spawning <- at_age("spawning_potential")
  if (is.null(spawning)) {
    sex <- at_age("sex_ratio") %||% rep(1, n_age)
    maturity <- at_age("maturity")
    fecundity <- at_age("fecundity")
    if (is.null(maturity) || is.null(fecundity)) return(NULL)
    spawning <- sex * maturity * fecundity
  }
  m <- M * dt
  n <- numeric(n_age)
  n[1] <- 1
  if (n_age > 1L) for (a in 2:n_age) n[a] <- n[a - 1L] * exp(-m[a - 1L])
  n[n_age] <- n[n_age] / (1 - exp(-m[n_age]))
  list(numbers = sum(n), biomass = sum(n * weight), spawning = sum(n * spawning))
}

# The largest catch of a model year over all fleets, in the model's biomass
# units (mass_units x count_units): catch in a mass unit converted, "weight"
# as stored, catch in numbers (or a count unit, in count_units) times
# `mean_weight` (the unfished mean weight: fished ages are usually older and
# heavier, so this overstates the catch in biomass and errs high, as the
# multiple does). list(largest, year, numbers), or NULL without positive
# catch.
.opal_annual_catch <- function(cfg, mean_weight) {
  catch <- .opal_catch_steps(cfg)
  if (!nrow(catch)) return(NULL)
  fleets <- cfg$data$fleets
  units <- fleets$units[match(catch$fleet, fleets$fleet)]
  mass <- .opal_setting(cfg, "mass_units")
  count <- .opal_setting(cfg, "count_units")
  value <- catch$value
  numbers <- FALSE
  for (k in seq_along(value)) {
    u <- units[k]
    if (is.na(u) || u == "weight") next
    if (u == "numbers") {
      value[k] <- value[k] * mean_weight
      numbers <- TRUE
    } else if (.opal_unit_dimension(u) == "mass") {
      value[k] <- .opal_unit_to_biomass(value[k], u, mass, count)
    } else {
      value[k] <- .opal_unit_convert(value[k], u, count) * mean_weight
      numbers <- TRUE
    }
  }
  year <- cfg$calendar$year[catch$step]
  annual <- tapply(value, year, sum)
  if (!length(annual) || max(annual) <= 0) return(NULL)
  k <- which.max(annual)
  list(largest = as.numeric(annual[k]), year = as.integer(names(annual)[k]), numbers = numbers)
}
