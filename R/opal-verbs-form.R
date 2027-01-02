# form(): the functional form of a quantity's versions (#244) -----------------------------
#
# dev/CONFIG-SPEC.md sections 5.5, 5.9 and 7.2. form() rewrites the `form`
# (and `basis`) of the versions a target uses and replaces those versions'
# `parameters` rows with the new form's defaults (.opal_form_defaults()), from
# the form registry (R/opal-forms.R).
# Selectivity has two components, of which stage 1a runs one: a form other
# than "none" for one component switches the target's other component off.

#' Set the functional form of a quantity
#'
#' `form()` sets the form of the versions of a quantity that a target uses,
#' for example logistic instead of double-normal selectivity for one fleet,
#' age-based selectivity, or Richards growth, and writes the new form's
#' default parameter rows (CONFIG-SPEC sections 5.5, 5.9 and 7.2).
#'
#' **Rows written** (origin `"user"`):
#' * `versions`: `form` (and `basis`, when given) of every version of
#'   `quantity` that the target uses in `cfg$version_map`. A target that uses
#'   several versions (blocks, seasons) or shares one with other targets
#'   (mirrors) changes them all, with a message. A population quantity
#'   without versions gets version `"base"` and its `version_map` row.
#' * `parameters`: the rows of those versions are replaced by the form's
#'   defaults:
#'   * selectivity (`selectivity_length`, `selectivity_age`): `selectivity`,
#'     `index` 1-6 (the slots of the form, by name: `slot =` of
#'     [parameter_values()] and [priors()]), with `init`, `lower`, `upper` and
#'     the prior in the natural unit of each slot (a length in `length_units`,
#'     an age in years, a width, a shape or a probability; CONFIG-SPEC section
#'     5.12a), which [opal_setup()] converts to the engine's slots. The
#'     starts are opal 0.2.0's, expressed in natural units (the double
#'     normal's `start` and `end` at 0.000123). Estimated: logistic `l50` and
#'     `l95_minus_l50`; double normal `peak`, `plateau_fraction`,
#'     `ascending_width` and `descending_width` (`start` and `end` fixed);
#'     double Richards `ascending_l50`, `ascending_l95_minus_l50`,
#'     `descending_offset` and `descending_l05_minus_l50` (`ascending_shape`
#'     and `descending_shape` fixed at 1). For `selectivity_age` the slots are
#'     `a50`, `a95_minus_a50`, `ascending_a50`, `ascending_a95_minus_a50` and
#'     `descending_a05_minus_a50`. Without a length grid
#'     (`opal_config(length_bins = )`) or, for age selectivity, without `n_age`
#'     (`biology(n_age = )`), no rows are written, with a message.
#'     `"fixed"` (values given): one
#'     `selectivity_at_age` row per age class (setting `n_age`), or one
#'     `selectivity_at_length` row per model length bin (the length grid),
#'     `init` 1, fixed, when that setting exists; `"none"`: no rows. A form other than `"none"`
#'     also sets the other selectivity component to `"none"` (when it is
#'     active), and removes its rows, for the target and every fleet sharing
#'     the changed version (stage 1a runs one component per fleet; the same
#'     rule applies after [vary()] with [by_mirror()]). When that
#'     component's version is active and shared with other fleets (a
#'     mirror), the shared version is not changed: the target gets its own
#'     version (named after it, form `"none"`) in its `version_map` rows,
#'     with a message;
#'   * catchability: `"estimated"`: `catchability` at the index's scale
#'     (the geometric mean of its values, in the years or seasons of the
#'     version when [vary()] gave the index several; with the setting `catchability_unit =
#'     "uncentred"` over the unfished vulnerable stock at the starting values;
#'     bounds 0.001 to 10 times it, with that setting 0.001 to 1000 times it),
#'     estimated;
#'     `"analytic"`: no rows;
#'   * growth and growth variability: the rows every form shares are kept;
#'     the parameters only the old form uses are removed, and the new form's
#'     are added with opal 0.2.0's starting rules where the rows they derive
#'     from exist, read from the version's own rows (a growth-variability
#'     version reads growth from the growth version of the same name, else
#'     the only one in use) (Richards `growth_richards_b` 1; cessation `growth_L0` =
#'     `growth_L1`, `growth_rmax` = (L2 - L1) / (A2 - A1), `growth_k_cessation`
#'     1 per step, `growth_t50` the midpoint of the ages; SD at the reference
#'     lengths from the CVs). Parameters it cannot derive are named in a
#'     message;
#'   * vector forms (natural mortality, maturity, ...): rows kept when the
#'     basis is unchanged, removed (with a message) when it changes;
#'   * other forms: rows kept.
#'
#' `form()` with the form a version already has resets its form's rows to
#' the defaults (with a message when there are rows to reset): all rows for
#' selectivity and catchability, the form's own parameters for growth and
#' growth variability (e.g. `growth_richards_b`; the rows every form shares
#' are kept, and so are form rows that have no default, such as
#' `growth_t50` without `n_age`). It is the way back to the defaults, and it
#' discards values set with [parameter_values()] or [priors()] on the reset
#' rows. Other quantities keep their rows.
#'
#' A fleet that mirrors another ([by_mirror()]) shares its versions, so
#' `form()` on it changes the mirrored fleet too (with a message). To change
#' one fleet only, end the mirror first by giving it its own version in
#' `cfg$version_map` (and `cfg$versions`).
#'
#' Selectivity starts from the compositions of the fleets that use the
#' version (as [opal_config()] does); under the default preset the new rows
#' get opal 0.2.0's default priors, centred on their starts. Forms the engine
#' does not run yet (fixed selectivity, two active selectivity components,
#' analytic catchability) are kept; `opal_setup()` (#243) reports the stage that
#' adds them.
#'
#' @param cfg An [opal_config()] object.
#' @param quantity A versioned quantity: `"selectivity_length"`,
#'   `"selectivity_age"`, `"catchability"`, `"growth"`,
#'   `"growth_variability"`, `"natural_mortality"`, ... (CONFIG-SPEC section
#'   7.2).
#' @param target Fleets (selectivity), index series (catchability) or pools
#'   (stock-recruit); `NULL` for every target of the quantity, and for
#'   population quantities.
#' @param form The form. Selectivity: `"logistic"`, `"double_normal"`,
#'   `"double_richards"`, `"fixed"` or `"none"`; catchability: `"estimated"` or
#'   `"analytic"`; growth: `"von_bertalanffy"`, `"richards"` or `"cessation"`;
#'   growth variability: `"cv"` or `"sd"`. The other quantities have one form.
#' @param basis `"age"` or `"length"` for the vector forms; `NULL` leaves it.
#' @return The configuration.
#' @family configuration verbs
#' @examples
#' # `year` is the calendar year; timing within it is `month` or `season`.
#' dat <- opal_data(
#'   fleets = data.frame(fleet = c("longline", "purse_seine"),
#'                       type = "fishery", units = "t"),
#'   catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
#'                      year = rep(2001:2003, 2),
#'                      value = c(120, 135, 110, 50, 60, 55), units = "t"))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- form(cfg, "selectivity_length", "longline", "double_normal")
#' cfg <- form(cfg, "selectivity_age", "purse_seine", "logistic")
#' cfg$versions[1:4, ]
#' cfg$parameters[cfg$parameters$parameter == "selectivity",
#'                c("quantity", "version", "index", "init", "estimate")]
#' @export
form <- function(cfg, quantity, target = NULL, form, basis = NULL) {
  verb <- "form"
  .opal_verb_cfg(cfg, verb)
  quantity <- .opal_verb_quantity(verb, quantity)
  forms <- .opal_form_names(quantity, reserved = FALSE)
  kind <- .opal_form_target(quantity)
  if (missing(form)) .opal_verb_value(verb, "form", "given")
  new_form <- .opal_verb_option(verb, form, sprintf("form of %s", quantity), forms)
  vector <- identical(new_form, "vector")
  if (!is.null(basis)) {
    if (!vector) .opal_verb_value(verb, "basis", "NULL except for vector forms")
    basis <- .opal_verb_option(verb, basis, "basis", .opal_structure_options$basis)
  }
  vm <- cfg$version_map
  if (is.na(kind)) {
    if (!is.null(target)) .opal_verb_value(verb, "target", sprintf("NULL for %s, a population quantity", quantity))
    targets <- NA_character_
  } else {
    label <- c(fleet = "fleet", index = "index series", pool = "spawning pool")[[kind]]
    known <- switch(kind, fleet = .opal_config_fleets(cfg),
                    index = .opal_config_indices(cfg), pool = .opal_config_pools(cfg))
    targets <- if (is.null(target)) {
      unique(vm$target[vm$quantity == quantity & !is.na(vm$target)])
    } else unique(.opal_verb_targets(verb, target, label, known))
  }

  done <- character()
  for (t in targets) {
    versions <- .opal_target_versions(cfg, quantity, t)
    if (length(versions) && all(versions %in% done)) next
    if (!length(versions)) {
      # A target without a version of this quantity gets one, named after it
      # ("base" for population quantities), applying at every step.
      versions <- if (is.na(t)) "base" else t
      cfg <- .opal_add_version(cfg, quantity, versions, t, new_form, basis)
    }
    # Versions already set in this call (shared through a mirror) are not
    # set again.
    versions <- setdiff(versions, done)
    .opal_form_shared_message(cfg, verb, quantity, t, versions)
    for (version in versions) {
      cfg <- .opal_set_form(cfg, quantity, version, new_form, basis, verb, announce = TRUE)
    }
    done <- c(done, versions)
    # The target and every fleet using a changed version.
    m <- cfg$version_map
    users <- unique(m$target[m$quantity == quantity & m$version %in% versions])
    cfg <- .opal_stage1a_one_component(cfg, quantity, c(t, setdiff(users[!is.na(users)], t)),
                                       verb)
  }
  cfg
}

# Stage 1a runs one selectivity component per fleet (CONFIG-SPEC section 9.5,
# `stage_versions`): when a fleet's `quantity` component is active, its other
# component is switched off (.opal_switch_off()). The one place this rule
# lives in the verbs (form() and vary(by_mirror())); it goes, with the setup
# check, at stage 5, when both components may be active and multiply.
.opal_stage1a_one_component <- function(cfg, quantity, targets, verb) {
  components <- c("selectivity_length", "selectivity_age")
  if (!(quantity %in% components)) return(cfg)
  other <- setdiff(components, quantity)
  for (u in targets) {
    v <- cfg$versions
    mine <- .opal_target_versions(cfg, quantity, u)
    forms <- v$form[v$quantity == quantity & v$version %in% mine]
    if (any(forms != "none")) cfg <- .opal_switch_off(cfg, other, u, verb)
  }
  cfg
}

# Sets the versions of `quantity` that `target` uses to form "none". A
# version that is active and also used by other targets is not changed: the
# target gets its own version, form "none", in its version_map rows, with a
# message.
.opal_switch_off <- function(cfg, quantity, target, verb) {
  vm <- cfg$version_map
  v <- cfg$versions
  for (version in .opal_target_versions(cfg, quantity, target)) {
    users <- unique(vm$target[vm$quantity == quantity & vm$version == version])
    others <- setdiff(users[!is.na(users)], target)
    active <- v$form[v$quantity == quantity & v$version == version][1] != "none"
    # A version already "none" is left as it is.
    if (!active) next
    if (!length(others)) {
      cfg <- .opal_set_form(cfg, quantity, version, "none", NULL, verb)
      next
    }
    taken <- cfg$versions$version[cfg$versions$quantity == quantity]
    own <- target
    k <- 1L
    while (own %in% taken) {
      own <- if (k == 1L) paste0(target, "_none") else paste0(target, "_none", k)
      k <- k + 1L
    }
    .opal_inform("verb_form_shared", sprintf(
      "%s(): %s version '%s' of '%s' is also used by %s; '%s' gets its own version '%s' with form \"none\" and %s keep%s '%s'.",
      verb, quantity, version, target, .opal_enumerate(others, quote = TRUE, max = 10L),
      target, own, if (length(others) == 1L) "it" else "they",
      if (length(others) == 1L) "s" else "", version))
    vv <- cfg$versions
    cfg$versions <- .opal_replace_rows(vv, rep(FALSE, nrow(vv)), .opal_data_frame(list(
      quantity = quantity, version = own, form = "none", basis = NA_character_,
      deviation = "none", effect = "fixed", origin = "user"), 1L),
      .opal_last_row(vv$quantity == quantity))
    m <- cfg$version_map
    i <- m$quantity == quantity & !is.na(m$target) & m$target == target & m$version == version
    m$version[i] <- own
    m$origin[i] <- "user"
    cfg$version_map <- m
  }
  cfg
}

# The versions of `quantity` that `target` (NA: a population quantity) uses.
.opal_target_versions <- function(cfg, quantity, target) {
  vm <- cfg$version_map
  i <- vm$quantity == quantity &
    (if (is.na(target)) is.na(vm$target) else (!is.na(vm$target) & vm$target == target))
  unique(vm$version[i])
}

# Adds a version and its version_map row (every step, group "all").
.opal_add_version <- function(cfg, quantity, version, target, form, basis = NULL) {
  v <- cfg$versions
  if (!any(v$quantity == quantity & v$version == version)) {
    cfg$versions <- .opal_replace_rows(v, rep(FALSE, nrow(v)), .opal_data_frame(list(
      quantity = quantity, version = version, form = form,
      basis = if (is.null(basis)) NA_character_ else basis, deviation = "none",
      effect = "fixed", origin = "user"), 1L), .opal_last_row(v$quantity == quantity))
  }
  vm <- cfg$version_map
  cfg$version_map <- .opal_replace_rows(vm, rep(FALSE, nrow(vm)), .opal_data_frame(list(
    quantity = quantity, target = target, step = NA_integer_, month = NA_integer_,
    group = .opal_default_group, version = version, origin = "user"), 1L),
    .opal_last_row(vm$quantity == quantity))
  cfg
}

.opal_form_shared_message <- function(cfg, verb, quantity, target, versions) {
  vm <- cfg$version_map
  users <- unique(vm$target[vm$quantity == quantity & vm$version %in% versions])
  others <- setdiff(users[!is.na(users)], target)
  if (length(versions) > 1L || length(others)) {
    .opal_inform("verb_form_shared", sprintf(
      "%s(): %s of %s uses %s %s%s; the change applies to each.", verb, quantity,
      if (is.na(target)) "the population" else sprintf("'%s'", target),
      if (length(versions) == 1L) "version" else "versions",
      .opal_enumerate(versions, quote = TRUE, max = 10L),
      if (length(others)) sprintf(", also used by %s", .opal_enumerate(others, quote = TRUE,
                                                                        max = 10L)) else ""))
  }
}

# Sets one version's form (and basis) and replaces its parameter rows with
# the form's defaults.
.opal_set_form <- function(cfg, quantity, version, form, basis, verb, announce = FALSE) {
  v <- cfg$versions
  i <- v$quantity == quantity & v$version == version
  old_form <- v$form[i][1]
  old_basis <- v$basis[i][1]
  v$form[i] <- form
  if (!is.null(basis)) v$basis[i] <- basis
  v$origin[i] <- "user"
  cfg$versions <- v
  p <- cfg$parameters
  mine <- p$quantity == quantity & p$version %in% version
  # Deviation rows belong to the version, not the form: they are kept.
  deviation <- mine & p$parameter %in% paste0(quantity, c("_deviation", "_deviation_sd"))
  rows <- .opal_form_defaults(cfg, quantity, version, form, old_form,
                              if (is.null(basis)) old_basis else basis, old_basis,
                              p[mine & !deviation, , drop = FALSE], verb, announce)
  cfg$parameters <- .opal_replace_rows(p, mine & !deviation, rows,
                                       .opal_last_row(p$quantity == quantity))
  if (quantity == "catchability" && nrow(rows) && .opal_catchability_unit(cfg) == "uncentred") {
    cfg <- .opal_uncentred_start(cfg, version)
  }
  cfg
}

# The parameter rows of a version under a form (CONFIG-SPEC 5.9, 5.12),
# given its current rows `old`. The hook for data-derived start values
# (#246): selectivity and catchability starts come from here.
.opal_form_defaults <- function(cfg, quantity, version, form, old_form, basis, old_basis, old,
                                verb, announce = FALSE) {
  dt <- .opal_setting(cfg, "dt")
  none <- cfg$parameters[0, , drop = FALSE]
  entry <- .opal_form(quantity, form)
  needs <- function(parameters) {
    .opal_inform("verb_form_values", sprintf(
      "%s(): %s version '%s' (form \"%s\") needs %s; add %s as rows of `parameters` (or give the biological inputs with opal_config(biology = biology(...))).",
      verb, quantity, version, form, .opal_enumerate(parameters, quote = TRUE),
      if (length(parameters) == 1L) "it" else "them"))
  }
  # A form the version already has resets its form's rows (verb_form_reset),
  # said only when there are rows to reset.
  reset <- announce && identical(form, old_form)
  # The message of a reset that keeps rows without a default.
  reset_some <- function(derived, kept) .opal_inform("verb_form_reset", sprintf(
    "%s(): %s version '%s' already has form \"%s\"; %s%s.", verb, quantity, version, form,
    if (length(derived)) sprintf("its rows of %s are reset to their defaults",
                                 .opal_enumerate(derived, quote = TRUE)) else
      "no row has a default to reset",
    if (length(kept)) sprintf("; %s, without a default, %s kept",
                              .opal_enumerate(kept, quote = TRUE),
                              if (length(kept) == 1L) "is" else "are") else ""))
  # A reset keeps option rows without a default, which are the user's; when the
  # option that sets the number of values (spline knots) is one, it keeps all.
  no_default <- names(entry$options)[lengths(entry$options) == 0L]
  if (reset && nrow(old) && entry$count %in% no_default) {
    old$origin <- rep("user", nrow(old))
    if (!(entry$count %in% old$parameter)) needs(entry$count) else
      .opal_inform("verb_form_reset", sprintf(
        "%s(): %s version '%s' already has form \"%s\"; its rows are kept, because '%s' has no default.",
        verb, quantity, version, form, entry$count))
    return(old)
  }
  user <- old[reset & old$parameter %in% no_default, , drop = FALSE]
  user$origin <- rep("user", nrow(user))
  if (reset && nrow(old) && !nrow(user) &&
      quantity %in% c("selectivity_length", "selectivity_age", "catchability")) {
    .opal_inform("verb_form_reset", sprintf(
      "%s(): %s version '%s' already has form \"%s\"; its parameter rows are reset to the form's defaults.",
      verb, quantity, version, form))
  }
  if (quantity %in% c("selectivity_length", "selectivity_age")) {
    if (!length(entry$parameters)) return(none)
    if (is.null(entry$slots)) {
      rows <- .opal_form_element_rows(cfg, quantity, version, entry, dt)
      if (nrow(user)) {
        reset_some(intersect(old$parameter, rows$parameter), unique(user$parameter))
        out <- rbind(rows, user)
        row.names(out) <- NULL
        return(out)
      }
      if (!is.null(rows)) return(rows)
      needs(if (entry$count %in% names(entry$options)) entry$count else
        sprintf("%s (one per %s; the setting %s is not set)", entry$parameters,
                if (entry$count == "age") "age class" else "model length bin",
                if (entry$count == "age") "n_age" else "length_bin_count"))
      return(none)
    }
    # Started from the compositions of the fleets using the version (#246).
    made <- .opal_selectivity_rows(cfg, quantity, version, form, origin = "user")
    if (isTRUE(made$no_grid)) {
      .opal_inform("verb_form_values", sprintf(
        "%s(): selectivity version '%s' needs the %s to convert natural units; give them with %s.",
        verb, version, if (quantity == "selectivity_age") "age classes" else "length bins",
        if (quantity == "selectivity_age") "biology(n_age = )" else "opal_config(length_bins = )"))
      return(none)
    }
    return(.opal_form_priors(cfg, made$rows))
  }
  if (quantity == "catchability") {
    if (!length(entry$parameters)) return(none)
    # Started from the index's scale (#246), with 0.2.0's bounds scaled by it.
    g <- .opal_index_scale(cfg, version)
    rows <- if (is.null(g)) .opal_parameter_rows(
      quantity, "catchability", 1, dt, version = version, estimate = TRUE, origin = "user") else
        .opal_parameter_rows(quantity, "catchability", g, dt, version = version, estimate = TRUE,
                             lower = 0.001 * g, upper = 10 * g, origin = "user")
    return(.opal_form_priors(cfg, rows))
  }
  specific <- unlist(lapply(.opal_form_names(quantity), function(f) .opal_form(quantity, f)$own))
  if (length(specific)) {
    # Every form-specific row is rewritten (a reset when the form is
    # unchanged); the rows all forms share are kept, and so are the form's own
    # optional ones, which have no default (the K multipliers).
    keep <- old[!(old$parameter %in% setdiff(specific, entry$optional)), , drop = FALSE]
    keep$origin <- .opal_origin_by_user(keep)
    add <- setdiff(entry$own, entry$optional)
    # Dropped rows that going back to a form that uses them would not restore.
    lost <- intersect(setdiff(old$parameter, entry$parameters),
                      .opal_form_own_optional(quantity))
    if (length(lost)) {
      .opal_inform("verb_form_reset", sprintf(
        "%s(): %s version '%s' now has form \"%s\", which does not use %s; %s rows are removed.",
        verb, quantity, version, form, .opal_enumerate(lost, quote = TRUE),
        if (length(lost) == 1L) "its" else "their"))
    }
    if (!length(add)) return(keep)
    # Inputs: this version's own rows; growth inputs of a growth-variability
    # version from the growth version that applies with it (the one of the
    # same name, else the only one in use).
    growth_version <- if (quantity == "growth") version else
      .opal_matching_version(cfg, "growth", version)
    growth_rows <- if (quantity == "growth") old else
      cfg$parameters[cfg$parameters$quantity == "growth" &
                       cfg$parameters$version %in% growth_version, , drop = FALSE]
    pick <- function(rows, parameter) {
      i <- which(rows$parameter == parameter)
      if (length(i)) rows$init[i[1]] else NA_real_
    }
    value <- function(parameter) pick(growth_rows, parameter)
    own <- function(parameter) pick(old, parameter)
    L1 <- value("growth_L1")
    L2 <- value("growth_L2")
    A1 <- value("growth_ref_age_1")
    A2 <- value("growth_ref_age_2")
    n_age <- .opal_setting(cfg, "n_age")
    first <- .opal_first_growth_age(cfg)
    offset <- value("growth_age_offset")
    if (is.na(offset)) offset <- 0
    # Under cessation the SD's reference lengths are the curve's at A1 and A2
    # (get_parameters(); per growth version, #246 M1), computed from the
    # growth rows when n_age is set.
    v <- cfg$versions
    cessation <- any(v$quantity == "growth" & v$version %in% growth_version &
                       v$form == "cessation")
    ref <- if (!length(growth_version)) c(NA_real_, NA_real_) else if (cessation)
      .opal_form_reference_lengths(growth_rows, n_age, dt, first) else c(L1, L2)
    starts <- list(
      growth_richards_b = 1,
      growth_L0 = L1,
      growth_rmax = if (!is.na(A2 - A1) && A2 > A1) (L2 - L1) / (A2 - A1) else NA_real_,
      growth_k_cessation = 1 / dt,
      growth_t50 = if (is.null(n_age)) NA_real_ else
        (2 * first + n_age - 1) / 2 * dt + offset,
      growth_sd_1 = own("growth_cv_1") * ref[1],
      growth_sd_2 = own("growth_cv_2") * ref[2])
    # Default preset (#246 M2): cessation starts at the curve closest to the
    # version's von Bertalanffy curve, which 0.2.0's rule above does not
    # (that start fits none of the bundled data sets).
    k <- pick(growth_rows, "growth_k")
    if (quantity == "growth" && form == "cessation" && !is.null(n_age) &&
        .opal_setting(cfg, "preset") == "default" && all(is.finite(c(L1, L2, A1, A2, k))) &&
        A2 > A1 && L2 > L1) {
      values <- list(growth_L1 = L1, growth_L2 = L2, growth_k = k, growth_ref_age_1 = A1,
                     growth_ref_age_2 = A2,
                     growth_age_offset = if (offset == 0) NULL else offset)
      target <- .opal_growth_curve(values, "von_bertalanffy", n_age, dt, first)
      if (all(is.finite(target) & target > 0)) {
        cessation_start <- .opal_cessation_start(target, values, n_age, dt, first)
        starts[names(cessation_start)] <- cessation_start
      }
    }
    rows <- list(keep)
    missing <- character()
    derived <- character()
    kept <- character()
    for (parameter in add) {
      x <- starts[[parameter]]
      if (is.null(x) || is.na(x) || !is.finite(x) || (parameter != "growth_t50" && x <= 0)) {
        # No default: an existing row is kept (a reset cannot recreate it).
        j <- which(old$parameter == parameter)
        if (length(j)) {
          r <- old[j, , drop = FALSE]
          r$origin <- rep("user", nrow(r))
          rows[[length(rows) + 1L]] <- r
          kept <- c(kept, parameter)
        } else {
          missing <- c(missing, parameter)
        }
        next
      }
      if (parameter %in% old$parameter) derived <- c(derived, parameter)
      # New rows get the default preset's priors; kept rows keep theirs,
      # including a prior the user removed (#246 review S2).
      rows[[length(rows) + 1L]] <- .opal_form_priors(cfg, .opal_parameter_rows(
        quantity, parameter, x, dt, version = version, estimate = parameter %in% entry$estimate,
        origin = "user"))
    }
    if (reset && length(c(derived, kept))) reset_some(derived, kept)
    if (length(missing)) needs(missing)
    out <- do.call(rbind, rows)
    row.names(out) <- NULL
    return(out)
  }
  if (identical(form, "vector") && !identical(basis, old_basis) && nrow(old)) {
    needs(sprintf("%s at %s", quantity, basis))
    return(none)
  }
  old$origin <- .opal_origin_by_user(old)
  old
}

# The rows of a form without named slots: its options' default rows (fixed), then
# one row per element of each parameter. NULL when the number of elements is not
# known: a setting is missing, or the option that sets it has no default.
.opal_form_element_rows <- function(cfg, quantity, version, entry, dt) {
  rows <- function(parameter, init, estimate = FALSE) .opal_parameter_rows(
    quantity, parameter, init, dt, version = version, index = seq_along(init),
    estimate = estimate, origin = "user")
  by_option <- entry$count %in% names(entry$options)
  n <- if (by_option) length(entry$options[[entry$count]]) else
    .opal_form_count(cfg, quantity, version)
  if (is.null(n) || n == 0L) return(NULL)
  options <- Filter(length, entry$options)
  do.call(rbind, c(
    unname(Map(rows, names(options), options)),
    lapply(entry$parameters, function(p) rows(p, rep(entry$init, n), p %in% entry$estimate))))
}

# Under the default preset, the rows a form writes get the default priors
# (#246, gap U5; .opal_default_priors()); rows that have a prior keep it.
.opal_form_priors <- function(cfg, rows) {
  if (!nrow(rows) || .opal_setting(cfg, "preset") != "default") return(rows)
  .opal_default_priors(rows, .opal_setting(cfg, "dt"), cfg)$rows
}

# The cessation curve's lengths at A1 and A2 from a growth version's rows
# (NA when a row or n_age is missing).
.opal_form_reference_lengths <- function(rows, n_age, dt, first) {
  values <- stats::setNames(as.list(rows$init), rows$parameter)
  need <- .opal_form_required("growth", "cessation")
  if (is.null(n_age) || !all(need %in% names(values))) return(c(NA_real_, NA_real_))
  curve <- tryCatch(.opal_growth_curve(values, "cessation", n_age, dt, first),
                    error = function(e) NULL)
  if (is.null(curve)) return(c(NA_real_, NA_real_))
  .opal_curve_at(curve, first + seq_len(n_age) - 1,
                 c(values$growth_ref_age_1, values$growth_ref_age_2) / dt)
}

# The version of `quantity` that applies with version `version` of another
# quantity: the one of the same name, else the only one in use; character()
# when neither exists.
.opal_matching_version <- function(cfg, quantity, version) {
  vm <- cfg$version_map
  used <- unique(vm$version[vm$quantity == quantity])
  if (version %in% used) return(version)
  if (length(used) == 1L) return(used)
  character()
}
