# The names of a fit of the new engine (#301) -------------------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a, "Fit outputs", and dev/ENGINE-SPEC.md R5. An object of the
# new engine holds its configuration, so every element of a parameter vector is a row of
# `config$parameters`. This file finds that row and makes of it what .opal_element_names()
# makes for 0.2.0's engine: the keys, unit and label of each element. All that follows, from
# one row per estimate to the values in table units, is in R/opal-names.R for both engines.
#
# The names of the engine's vectors come from .opal_engine_parameter_rows() (column `name`)
# and are only used to find the rows. No label is made of them.

# What names the parameters of `x`, as .opal_names_context() returns it: `elements` has the
# table of each vector of the parameter list, by its name there.
.opal_names_context_v7 <- function(x) {
  cfg <- x[["config"]]
  rows <- .opal_parameter_list_rows(cfg, x[["engine_inputs"]]$versions)
  list(dt = .opal_setting(cfg, "dt"),
       elements = split(.opal_row_elements(rows, cfg), factor(rows$name, unique(rows$name))))
}

# The rows of the parameter list, in its order: those of .opal_engine_parameter_rows() without
# the values that the engine holds as data.
.opal_parameter_list_rows <- function(cfg, versions) {
  rows <- .opal_engine_parameter_rows(cfg, versions)
  source <- .opal_parameter_spec$source[match(rows$parameter, .opal_parameter_spec$parameter)]
  rows[!(source %in% "data"), , drop = FALSE]
}

# The names that `engine` has for the vectors `name` of either engine.
.opal_vector_name <- function(name, engine = "event_walk") {
  other <- if (engine == "0.2.0") .opal_former_names else
    stats::setNames(names(.opal_former_names), .opal_former_names)
  k <- name %in% names(other)
  replace(name, k, other[name[k]])
}

# An object of the new engine that has not come through opal_read(), from readRDS() say, can
# have a former name, which the engine does not know.
.opal_check_present_names <- function(x) {
  if (!.opal_is_v7(x) || !any(names(x$parameters) %in% .opal_former_names)) return(invisible())
  .opal_abort("engine_inputs_changed", paste(
    "This object was made with an earlier version of opal's new engine, which had other names",
    "of parameters. opal_read() gives it the present ones: save it with opal_save(x, file) and",
    "read it with x <- opal_read(file)."))
}

# Evaluates `code`, which reads one of several objects, so that this error says which: `member`.
.opal_name_member <- function(code, member) {
  withCallingHandlers(code, opal_engine_inputs_changed = function(e) {
    e$message <- paste0(member, ": ", conditionMessage(e))
    stop(e)
  })
}

# `x`, what a stored object of the new engine holds, with the present names of the engine's
# vectors, also of their elements ("rdev_est[2]"). Not in the objects and configurations in it, and
# in a table only in the columns that have names of parameters: a target or a partition is the
# user's.
.opal_with_present_names <- function(x) {
  if (inherits(x, c("opal_obj", "opal_point", "opal_config"))) return(x)
  present <- function(name) {
    vector <- sub("\\[[0-9]+\\]$", "", name)
    k <- which(vector %in% .opal_former_names)
    name[k] <- paste0(.opal_vector_name(vector[k]), substring(name[k], nchar(vector[k]) + 1L))
    name
  }
  if (!is.null(names(x))) names(x) <- present(names(x))
  if (!is.null(dimnames(x)) && !is.data.frame(x)) {
    dimnames(x) <- lapply(dimnames(x), function(d) if (is.null(d)) d else present(d))
  }
  if (is.character(x)) x[] <- present(as.vector(x))
  k <- if (is.data.frame(x)) names(x) %in% c("parameter", "variable") else rep(TRUE, length(x))
  if (is.list(x)) x[k] <- lapply(unclass(x)[k], .opal_with_present_names)
  x
}

# For a message on `unknown`, names that are not in `known`: those that are the names of the other
# engine, with the names that `engine`, the one of the model, has for them.
.opal_former_name_text <- function(unknown, known, engine = "event_walk") {
  own <- .opal_vector_name(unknown, engine)
  k <- own != unknown & own %in% known
  paste(sprintf(" On the %s `%s` is `%s`.",
                if (engine == "0.2.0") "engine of opal 0.2.0" else "new engine", unknown[k],
                own[k]), collapse = "")
}

# The table of elements (.opal_engine_elements()) of `rows` of the configuration's
# `parameters`.
.opal_row_elements <- function(rows, cfg) {
  out <- .opal_engine_elements(nrow(rows))
  keys <- c("quantity", "parameter", "version", "target", "group", "index", "origin")
  out[keys] <- rows[keys]
  k <- which(rows$parameter == "selectivity")
  if (length(k)) {
    sel <- .opal_sel_context(cfg, rows[k, , drop = FALSE])
    out[k, c("slot", "kind", "mu", "s")] <- sel[c("slot", "kind", "mu", "s")]
  }
  k <- which(rows$quantity == "recruitment_deviation")
  steps <- cfg$calendar
  step <- steps[match(rows$index[k], .opal_deviation_index(cfg, steps$step)), , drop = FALSE]
  out$year[k] <- as.integer(step$year)
  # A deviation of a whole year is of no step.
  whole <- .opal_deviations_by_year(cfg)
  if (!whole) out$step_in_year[k] <- as.integer(step$step_in_year)
  k <- which(rows$parameter %in% c("initial_deviation", "growth_k_multiplier"))
  dt <- .opal_setting(cfg, "dt")
  out$age[k] <- (.opal_whole_steps(.opal_setting(cfg, "min_age") / dt) + rows$index[k] - 1) * dt
  out$unit <- .opal_row_units(out, cfg)
  per_year <- max(cfg$calendar$step_in_year)
  out$label <- .opal_row_labels(out, per_year)
  k <- which(rows$quantity == "recruitment_deviation")
  if (whole) out$also[k] <- .opal_year_step_labels(out[k, , drop = FALSE], per_year)
  out
}

# Whether one deviation is that of several steps, those of a model year.
.opal_deviations_by_year <- function(cfg) {
  identical(cfg$recruitment$deviations[1L], "per_year") && max(cfg$calendar$step_in_year) > 1L
}

# The names that the steps of each year have in a model with a deviation per step, "; " between
# them, as in the column `also` of .opal_engine_elements().
.opal_year_step_labels <- function(elements, per_year) {
  vapply(seq_len(nrow(elements)), function(i) {
    paste0(elements$parameter[i],
           .opal_step_suffix(elements$year[i], seq_len(per_year), per_year), collapse = "; ")
  }, "")
}

# The unit of each element.
.opal_row_units <- function(elements, cfg) {
  record <- list(length_units = .opal_setting(cfg, "length_units"),
                 b0_unit = if (.opal_spawning_is_biomass(cfg)) {
                   .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"),
                                           .opal_setting(cfg, "count_units"))
                 })
  uncentred <- .opal_catchability_unit(cfg) == "uncentred"
  vapply(seq_len(nrow(elements)), function(i) {
    if (uncentred && elements$quantity[i] %in% "catchability") {
      return(.opal_uncentred_unit(cfg, elements$version[i]))
    }
    kind <- elements$kind[i]
    if (is.na(kind)) return(.opal_parameter_unit(elements$parameter[i], record))
    if (.opal_sel_kinds[[kind]]$unit) .opal_sel_unit(cfg, elements$quantity[i]) else NA_character_
  }, "")
}

# The label of each element, from its keys alone: what it is of (a version or a target), the
# parameter, and its place where the parameter has several values. A version is named where the
# quantity always has one of its own (selectivity, catchability) or the model has several.
.opal_row_labels <- function(elements, per_year) {
  e <- elements
  place <- rep("", nrow(e))
  k <- !is.na(e$year)
  place[k] <- .opal_step_suffix(e$year[k], e$step_in_year[k], per_year)
  k <- !is.na(e$age)
  place[k] <- .opal_age_suffix(e$age[k])
  values <- .opal_key(e$parameter, e$quantity, e$version, e$target, e$group)
  k <- is.na(e$year) & is.na(e$age) & is.na(e$slot) & values %in% values[duplicated(values)]
  place[k] <- sprintf("[%d]", e$index[k])
  several <- vapply(split(e$version, e$quantity), function(v) length(unique(v)) > 1L, NA)
  of_version <- e$quantity %in% c("selectivity_length", "selectivity_age", "catchability") |
    several[e$quantity]
  of <- ifelse(is.na(e$target) & of_version, e$version, e$target)
  label <- paste0(ifelse(is.na(e$slot), e$parameter, e$slot), place)
  label <- unname(ifelse(is.na(of), label, sprintf("%s:%s", of, label)))
  k <- e$group != .opal_default_group
  label[k] <- sprintf("%s (%s)", label[k], e$group[k])
  # Two quantities can have versions of one name: a fleet with selectivity at length and at age.
  k <- label %in% label[duplicated(label)]
  label[k] <- sprintf("%s (%s)", label[k], e$quantity[k])
  label
}

# Stops when `cfg`, given to the function `fn` beside a fit of the new engine, is not the
# configuration of that fit: by the hash that says which model an object is, so phases,
# outputs and the column `origin` can differ. Does nothing for a fit of 0.2.0's engine, which
# has no configuration to compare. `argument`: the class of the function's errors about arguments.
.opal_check_fit_config <- function(fn, cfg, fit, argument) {
  if (is.null(cfg) || !.opal_is_v7(fit)) return(invisible())
  if (inherits(cfg, "opal_setup")) cfg <- cfg$config
  if (!inherits(cfg, "opal_config")) {
    .opal_abort(argument, sprintf("%s(): `cfg` must be an opal_config object.", fn))
  }
  # One of format 2 is the same configuration as what opal_setup() makes of it.
  given <- .opal_identity_config(.opal_migrate_config(cfg, inform = FALSE))
  own <- .opal_identity_config(.opal_migrate_config(fit[["config"]], inform = FALSE))
  if (identical(.opal_obj_hash_kept(given), .opal_obj_hash_kept(own))) return(invisible())
  tables <- union(names(own), names(given))
  differ <- tables[!vapply(tables, function(name) {
    identical(.opal_obj_hash(.opal_one_form(given[[name]])),
              .opal_obj_hash(.opal_one_form(own[[name]])))
  }, NA)]
  differ <- .opal_enumerate(sprintf("`%s`", differ), 10L)
  .opal_abort("config_mismatch", sprintf(paste(
    "%s(): `cfg` is not the configuration of this fit: %s. The fit has its own",
    "configuration (`x$config`), so leave `cfg` out, or fit the model of `cfg`."), fn,
    if (!nzchar(differ)) "their tables are in another order" else
      paste("they differ in", differ, "(the order of rows and the type of columns count)")))
}
