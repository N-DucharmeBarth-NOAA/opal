# Fit outputs by name and in table units (#348) ----------------------------------------
#
# dev/CONFIG-SPEC.md section 5.12a, "Fit outputs". The engine names a fit's
# parameters by block and position (`log_cpue_q[2]`, `par_sel[14]`); these
# functions turn them into the keys of the `parameters` table (quantity,
# parameter, version, target, index) and a label made from those keys alone,
# never from engine positions. Nothing here is stored in the fit: labels and
# table values are derived on demand from the fit's small record
# (`x$configuration$setup`, #342), its engine data and its map.

# What the record keeps for naming, besides .opal_plot_tables(): the catchability
# version of each engine index, the versions that are not the default "base" /
# "stock", and who wrote each engine element's parameters row (`origin`, one
# string for a block with one origin, else run-length encoded). Raw scalars and
# short vectors only (#342's memory gate).
.opal_names_record <- function(cfg, ctx, parameters) {
  pt <- cfg$parameters
  key <- function(quantity, parameter, version, target, index) {
    paste(quantity, parameter, version, target, index, sep = "\r")
  }
  row_key <- key(pt$quantity, pt$parameter, pt$version, pt$target, pt$index)
  origin <- list()
  for (name in intersect(names(parameters), .opal_legacy_parameter_order)) {
    n <- length(parameters[[name]])
    if (!n) next
    lay <- .opal_legacy_slots(name, n, ctx)
    spec <- .opal_legacy_spec(name)
    o <- as.character(pt$origin[match(key(lay$quantity, spec$parameter, lay$version, lay$target,
                                          lay$index), row_key)])
    origin[[name]] <- if (length(unique(o)) == 1L) o[1L] else rle(o)
  }
  base <- unlist(ctx$base_version)
  base <- base[base != "base"]
  b0_unit <- if (.opal_spawning_is_biomass(cfg)) {
    .opal_biomass_unit_name(.opal_setting(cfg, "mass_units"), .opal_setting(cfg, "count_units"))
  }
  list(b0_unit = b0_unit, index_versions = as.character(ctx$index_split$version),
       stock_version = if (!identical(ctx$stock_version, .opal_default_pool)) ctx$stock_version,
       base_version = if (length(base)) base,
       origin = origin)
}

.opal_versions_in_use <- function(cfg, quantity) {
  unique(cfg$version_map$version[cfg$version_map$quantity == quantity])
}

# The rows of cfg$parameters of a parameter, by index, those of the versions in use only.
.opal_rows_in_use <- function(cfg, name) {
  p <- cfg$parameters
  rows <- which(p$parameter == name)
  keep <- vapply(rows, function(i) {
    used <- .opal_versions_in_use(cfg, p$quantity[i])
    !length(used) || p$version[i] %in% used
  }, logical(1))
  rows <- rows[keep]
  rows[order(p$index[rows])]
}

# Spawning output is mature biomass, and so has the biomass unit, only with
# opal's default fecundity, no spawning potential, and fecundity values that are
# still the weight (a table edit does not change `origin`): the weight vector
# where one is given, else the weight at length from length_weight, averaged
# over the length distribution at age for a fecundity at age.
.opal_spawning_is_biomass <- function(cfg) {
  pt <- cfg$parameters
  rows <- function(name) pt[.opal_rows_in_use(cfg, name), , drop = FALSE]
  fecundity <- rows("fecundity")
  if (!nrow(fecundity) || !all(fecundity$origin %in% "default") ||
      nrow(rows("spawning_potential"))) return(FALSE)
  used <- .opal_versions_in_use(cfg, "fecundity")
  if (length(used) != 1L) return(FALSE)
  value <- fecundity$init[fecundity$version == used]
  same <- function(x) isTRUE(all.equal(as.numeric(x), as.numeric(value), tolerance = 1e-8))
  weight <- rows("weight")
  if (nrow(weight)) return(same(weight$init))
  a <- rows("length_weight_a")$init
  b <- rows("length_weight_b")$init
  mids <- .opal_grid_mids(cfg)
  if (length(a) != 1L || length(b) != 1L || is.null(mids)) return(FALSE)
  at_length <- a * mids^b
  basis <- cfg$versions$basis[cfg$versions$quantity == "fecundity" &
                                cfg$versions$version == used]
  if (!identical(as.character(basis), "age")) return(same(at_length))
  at_age <- .opal_mean_over_lengths(cfg, at_length, .opal_length_grid_tails(cfg))
  !is.null(at_age) && same(at_age)
}

# Values at the bins' middles, `at_length`, averaged over the lengths of each age at the starting
# growth, by the rule `tails`. NULL without growth or length bins.
.opal_mean_over_lengths <- function(cfg, at_length, tails) {
  mids <- .opal_grid_mids(cfg)
  curve <- .opal_config_growth_curve(cfg)
  sd_a <- if (!is.null(curve)) .opal_config_sd_at_age(cfg, curve)
  if (is.null(mids) || is.null(sd_a)) return(NULL)
  width <- .opal_setting(cfg, "length_bin_width")
  lower <- mids - width / 2
  c(t(.opal_length_key(lower, lower + width, curve, sd_a, tails)) %*% at_length)
}

# opal_config() writes a default fecundity at age, from the weight at length, when a model has as
# many length bins as ages. It depends on `length_grid_tails` (#304). The rows and the values of
# such a fecundity by the setting of `cfg`, when it has those of the other rule; else NULL: also
# for one that was imported, given or edited, that is not used, or after a change of growth.
.opal_fecundity_of_other_tails <- function(cfg) {
  p <- cfg$parameters
  in_use <- function(name) .opal_rows_in_use(cfg, name)
  mids <- .opal_grid_mids(cfg)
  rows <- in_use("fecundity")
  a <- p$init[in_use("length_weight_a")]
  b <- p$init[in_use("length_weight_b")]
  if (!is.null(cfg$legacy) || !all(p$origin[rows] %in% c("default", "preset")) ||
        !all(c(length(rows), .opal_setting(cfg, "n_age")) == length(mids)) ||
        length(a) != 1L || length(b) != 1L ||
        length(unlist(lapply(c("weight", "spawning_potential", "growth_k_multiplier"), in_use))) ||
        .opal_setting(cfg, "growth_plus_group", "none") != "none") return(NULL)
  tails <- .opal_length_grid_tails(cfg)
  now <- .opal_mean_over_lengths(cfg, a * mids^b, tails)
  other <- .opal_mean_over_lengths(cfg, a * mids^b, setdiff(
    .opal_settings_spec$length_grid_tails$options, tails))
  same <- function(x) isTRUE(all.equal(x, p$init[rows], tolerance = 1e-8))
  if (is.null(now) || same(now) || !same(other)) return(NULL)
  list(rows = rows, values = now)
}

# The origin of every element of a block from the record (NA when unknown).
.opal_record_origin <- function(record, name, n) {
  o <- record$origin[[name]]
  if (inherits(o, "rle")) o <- inverse.rle(o)
  if (is.null(o) || !length(o) || !(length(o) %in% c(1L, n))) return(rep(NA_character_, n))
  rep_len(as.character(o), n)
}

# Everything that names a fit's parameters: from the fit's own record, or from
# `cfg` (checked against the fit by the caller) when the fit has none. NULL when
# neither exists (a 0.2.0 object, a data list): such a fit keeps engine names.
# `sel` is the selectivity context (.opal_estimates_context()), NULL when the
# selectivity slots cannot be named. A fit of the new engine is named by its own
# configuration (R/opal-names-v7.R), which `cfg` can only be the same as.
.opal_names_context <- function(x, sel = NULL, cfg = NULL) {
  if (.opal_is_v7(x)) return(.opal_names_context_v7(x))
  s <- x$configuration$setup
  if (!is.null(cfg)) {
    adapter <- tryCatch(.opal_adapter_context(cfg), error = function(e) NULL)
    if (!is.null(adapter)) {
      from_cfg <- c(.opal_plot_tables(cfg, adapter$sel_version),
                    .opal_names_record(cfg, adapter, x$fit$parameters %||% x$parameters))
      if (is.null(s)) s <- from_cfg else s[setdiff(names(from_cfg), names(s))] <-
          from_cfg[setdiff(names(from_cfg), names(s))]
    }
  }
  if (is.null(s) || is.null(s$dt) || is.null(s$fleets)) return(NULL)
  meta <- .opal_plot_meta(structure(list(configuration = list(setup = s), data = .opal_data_of(x)),
                                    class = "opal_obj"))
  if (is.null(meta)) return(NULL)
  list(record = s, calendar = meta$calendar, per_year = meta$per_year, dt = s$dt,
       fleets = as.character(s$fleets), index_names = as.character(s$index_names),
       min_age = .opal_data_of(x)$min_age %||% 1L, k_mult_ages = .opal_data_of(x)$k_mult_ages, sel = sel)
}

# The unit of a parameter's table value (NA: unitless, or a unit opal does not
# know, such as B0's spawning output with a user's fecundity).
.opal_parameter_unit <- function(parameter, record) {
  if (parameter == "B0") return(record$b0_unit %||% NA_character_)
  if (parameter %in% c("growth_L0", "growth_L1", "growth_L2", "growth_sd_1", "growth_sd_2")) {
    return(record$length_units %||% NA_character_)
  }
  if (parameter == "growth_rmax") {
    units <- record$length_units
    return(if (is.null(units)) NA_character_ else paste0(units, "/yr"))
  }
  if (parameter %in% c("growth_k", "growth_k_cessation", "initial_f", "natural_mortality")) return("1/yr")
  if (parameter == "weight") return(record$mass_units %||% NA_character_)
  if (parameter %in% c("growth_t50", "growth_age_offset", "growth_ref_age_1", "growth_ref_age_2")) {
    return("yr")
  }
  NA_character_
}

.opal_step_suffix <- function(year, step_in_year, per_year) {
  whole <- sprintf("[%d]", as.integer(year))
  if (per_year == 1L) return(whole)
  ifelse(is.na(step_in_year), whole,
         sprintf("[%d, step %d]", as.integer(year), as.integer(step_in_year)))
}

.opal_age_suffix <- function(age) {
  sprintf("[age %s]", format(signif(age, 6), trim = TRUE, drop0trailing = TRUE))
}

# A table of `n` elements with no names: the engine's.
.opal_engine_elements <- function(n) {
  data.frame(label = rep(NA_character_, n), quantity = NA_character_, parameter = NA_character_,
             version = NA_character_, target = NA_character_, group = NA_character_,
             index = NA_integer_, slot = NA_character_, year = NA_integer_,
             step_in_year = NA_integer_, age = NA_real_, unit = NA_character_,
             kind = NA_character_, mu = NA_real_, s = NA_real_, also = NA_character_,
             stringsAsFactors = FALSE)
}

# The labels other than the first, "; "-separated (NA when there is none).
.opal_other_labels <- function(labels) {
  other <- setdiff(labels, labels[1L])
  if (length(other)) paste(other, collapse = "; ") else NA_character_
}

# The keys and label of every element of the engine block `name` (n elements, in
# column-major order). Elements that cannot be named keep `label` NA (the
# caller gives them the engine's name).
.opal_element_names <- function(name, n, ctx) {
  out <- .opal_engine_elements(n)
  if (is.null(ctx) || !n || !(name %in% .opal_legacy_parameter_order)) return(out)
  spec <- .opal_legacy_spec(name)
  parameter <- spec$parameter
  record <- ctx$record
  out$parameter <- parameter
  out$group <- .opal_default_group
  out$index <- 1L
  out$quantity <- spec$quantity[[1L]][1L]
  quantity <- out$quantity[1L]
  if (parameter == "selectivity") {
    sel <- ctx$sel
    n_fishery <- length(ctx$fleets)
    if (is.null(sel) || n %% n_fishery != 0L) return(.opal_engine_elements(n))
    f <- rep(seq_len(n_fishery), length.out = n)
    j <- as.integer((seq_len(n) - 1L) %/% n_fishery + 1L)
    out$quantity <- sel$sel_quantity[f]
    out$index <- j
    for (i in seq_len(n)) {
      tab <- .opal_form_slots(out$quantity[i], sel$sel_form[f[i]])
      grid <- sel$sel_grids[[out$quantity[i]]]
      # A form may have fewer slots than the engine's `par_sel` has columns.
      if (is.null(tab) || is.null(grid) || j[i] > nrow(tab)) {
        out[i, ] <- .opal_engine_elements(1L)
        next
      }
      age <- out$quantity[i] == "selectivity_age"
      out$version[i] <- sel$sel_version[f[i]]
      out$slot[i] <- if (age) tab$age[j[i]] else tab$slot[j[i]]
      out$kind[i] <- tab$kind[j[i]]
      out$mu[i] <- grid$mu
      out$s[i] <- grid$s
      if (.opal_sel_kinds[[tab$kind[j[i]]]]$unit) out$unit[i] <- grid$unit
      out$label[i] <- sprintf("%s:%s", out$version[i], out$slot[i])
    }
    return(out)
  }
  # A block of another size than the record describes is not named.
  known <- switch(name,
                  log_cpue_q = , cpue_creep = , log_cpue_tau = , log_cpue_omega =
                    length(ctx$index_names),
                  log_lf_tau = , log_wf_tau = , log_init_F_f = length(ctx$fleets),
                  rdev_y = nrow(ctx$calendar), NA_integer_)
  # One value for several indices (a recycled 0.2.0 parameter) is one estimate:
  # it is named by the first index, and `also` holds the other indices' labels.
  recycled <- n == 1L && !is.na(known) && known > 1L &&
    name %in% c("log_cpue_q", "cpue_creep", "log_cpue_tau", "log_cpue_omega")
  if (!is.na(known) && n != known && !recycled) return(.opal_engine_elements(n))
  out$unit <- .opal_parameter_unit(parameter, record)
  if (quantity == "catchability") {
    # Without the record's versions the index names label the rows, and
    # `version` is unknown.
    versions <- record$index_versions
    known_versions <- length(versions) == length(ctx$index_names)
    labels <- sprintf("%s:%s", if (known_versions) versions else ctx$index_names, parameter)
    out$version <- if (known_versions) versions[seq_len(n)] else rep(NA_character_, n)
    out$label <- labels[seq_len(n)]
    if (recycled) out$also <- .opal_other_labels(labels)
  } else if (quantity == "index_observation") {
    labels <- sprintf("%s:%s", ctx$index_names, parameter)
    out$target <- ctx$index_names[seq_len(n)]
    out$label <- labels[seq_len(n)]
    if (recycled) out$also <- .opal_other_labels(labels)
  } else if (parameter %in% c("length_comp_theta", "weight_comp_theta", "initial_f")) {
    out$target <- ctx$fleets
    out$label <- sprintf("%s:%s", ctx$fleets, parameter)
  } else if (quantity == "recruitment_deviation") {
    out$index <- seq_len(n)
    out$year <- as.integer(ctx$calendar$year[seq_len(n)])
    out$step_in_year <- as.integer(ctx$calendar$step_in_year[seq_len(n)])
    out$label <- paste0(parameter, .opal_step_suffix(out$year, out$step_in_year, ctx$per_year))
  } else if (quantity == "initial_state") {
    out$index <- seq_len(n)
    out$age <- (ctx$min_age + out$index - 1L) * ctx$dt
    out$label <- paste0(parameter, .opal_age_suffix(out$age))
  } else if (parameter == "growth_k_multiplier") {
    # The ages the engine used, one per multiplier; else the elements are not named.
    ages <- ctx$k_mult_ages
    if (length(ages) != n) return(.opal_engine_elements(n))
    out$version <- record$base_version[["growth"]] %||% "base"
    out$index <- as.integer(round(ages - ctx$min_age + 1))
    out$age <- (ctx$min_age + out$index - 1L) * ctx$dt
    out$label <- paste0(parameter, .opal_age_suffix(out$age))
  } else {
    version <- if (parameter %in% c("B0", "steepness", "sigma_r")) {
      record$stock_version %||% .opal_default_pool
    } else if (quantity %in% names(record$base_version)) record$base_version[[quantity]] else "base"
    out$version <- version
    out$index <- seq_len(n)
    out$label <- if (n == 1L) parameter else sprintf("%s[%d]", parameter, out$index)
  }
  out
}

# Every element of every parameter block of a fit, with the estimate it belongs
# to: `engine_name` (the name in opt$par; NA for elements the map fixes), the
# names of .opal_element_names(), `value` (engine scale), `origin` and `random`.
# Elements in block order, column-major within a block.
.opal_fit_elements <- function(x, ctx) {
  parameters <- x$fit$parameters %||% x$parameters
  random <- as.character(x$random)
  blocks <- lapply(names(parameters), function(name) {
    value <- parameters[[name]]
    n <- length(value)
    if (!n) return(NULL)
    map <- x$map[[name]]
    level <- if (is.null(map)) factor(seq_len(n)) else factor(map)
    position <- as.integer(level)
    n_active <- nlevels(level)
    out <- if (is.null(ctx$elements)) .opal_element_names(name, n, ctx) else ctx$elements[[name]]
    if (NROW(out) != n) out <- .opal_engine_elements(n)
    # A fixed effect has its name in opt$par; a random one has no such name, so
    # it takes its place among the parameter's elements.
    opt <- if (name %in% random) {
      if (n == 1L) name else paste0(name, "[", seq_len(n), "]")
    } else if (n_active == 1L) rep(name, n) else paste0(name, "[", position, "]")
    opt[is.na(position)] <- NA_character_
    out$block <- name
    out$position <- position
    out$engine_name <- opt
    out$value <- as.vector(value)
    if (is.null(out$origin)) out$origin <- if (is.null(ctx)) rep(NA_character_, n) else
      .opal_record_origin(ctx$record, name, n)
    out$random <- name %in% random
    out
  })
  out <- do.call(rbind, blocks)
  if (is.null(out)) return(out)
  # Unnamed elements take the engine's name.
  unnamed <- is.na(out$label)
  out$label[unnamed] <- out$engine_name[unnamed]
  .opal_unique_labels(out)
}

# Labels are unique between estimates: estimates of different quantities with the
# same label get the quantity added, any other collision a number in table order.
.opal_unique_labels <- function(out) {
  id <- paste(out$block, out$position)
  first <- which(!is.na(out$position) & !duplicated(id))
  first <- first[order(match(out$block, unique(out$block))[first], out$position[first])]
  label <- out$label[first]
  for (l in unique(label[duplicated(label)])) {
    g <- first[label == l]
    quantity <- out$quantity[g]
    add <- if (!anyNA(quantity) && !anyDuplicated(quantity)) quantity else seq_along(g)
    for (i in seq_along(g)) {
      out$label[id == id[g[i]] & out$label == l] <- sprintf("%s (%s)", l, add[i])
    }
  }
  out
}

# One row per estimate, labelled by its first element; `shared` lists the other
# labels held by the same estimate. Blocks in the order of the parameter list
# (fixed effects so in opt$par order), elements by map level.
.opal_estimate_rows <- function(elements) {
  e <- elements[!is.na(elements$position), , drop = FALSE]
  if (!nrow(e)) return(cbind(e, shared = character()))
  block <- match(e$block, unique(elements$block))
  e <- e[order(block, e$position), , drop = FALSE]
  id <- paste(e$block, e$position)
  first <- !duplicated(id)
  # With the other names of every element: two years with one deviation have those of all steps.
  labels <- split(paste(e$label, ifelse(is.na(e$also), "", e$also), sep = "; "),
                  factor(id, levels = id[first]))
  out <- e[first, , drop = FALSE]
  out$shared <- unname(vapply(seq_len(nrow(out)), function(i) {
    other <- unique(unlist(strsplit(labels[[i]], "; ", fixed = TRUE)))
    other <- setdiff(other[nzchar(other)], out$label[i])
    if (length(other)) paste(other, collapse = "; ") else NA_character_
  }, character(1)))
  row.names(out) <- NULL
  out
}

# Labels of a fit's estimated fixed effects (selectivity and every other
# parameter; the name is #337's), keyed by their opt$par name
# (`par_sel[14]`, `log_B0`): NULL when the object has no record; an element
# that cannot be named is left out.
.opal_sel_labels <- function(x) {
  rows <- .opal_named_rows(x)$rows
  rows <- rows[!is.na(rows$parameter), , drop = FALSE]
  if (!NROW(rows)) return(NULL)
  stats::setNames(rows$label, rows$engine_name)
}

# The rows of a fit's estimated fixed effects, the elements they are made of and the fit's dt,
# from its record or configuration; NULL without one.
.opal_named_rows <- function(x) {
  if (is.null(x$configuration$setup) || is.null(x$parameters) && is.null(x$fit$parameters)) {
    return(NULL)
  }
  sel <- tryCatch(.opal_sel_fit_context(x), error = function(e) NULL)
  ctx <- tryCatch(.opal_names_context(x, sel), error = function(e) NULL)
  if (is.null(ctx)) return(NULL)
  elements <- tryCatch(.opal_fit_elements(x, ctx), error = function(e) NULL)
  if (is.null(elements)) return(NULL)
  elements <- elements[!elements$random, , drop = FALSE]
  list(rows = .opal_estimate_rows(elements), dt = ctx$dt, elements = elements)
}

# The table value, standard-error factor and method of estimate rows.
.opal_table_values <- function(rows, dt) {
  estimate <- rows$value
  slope <- rep(1, nrow(rows))
  method <- rep("direct", nrow(rows))
  for (i in seq_len(nrow(rows))) {
    if (is.na(rows$parameter[i])) next
    p <- rows$value[i]
    if (rows$parameter[i] == "selectivity") {
      kind <- rows$kind[i]
      nat <- .opal_sel_to_natural(p, kind, rows$mu[i], rows$s[i])
      estimate[i] <- nat
      slope[i] <- switch(kind, loc = rows$s[i], width = , shape = nat, dnwidth = nat / 2,
                         prob = nat * (1 - nat), 1)
      method[i] <- "delta"
    } else {
      spec <- .opal_parameter_spec_get(rows$parameter[i])
      estimate[i] <- .opal_parameter_from_engine(p, rows$parameter[i], dt)
      factor <- switch(spec$scale, rate = 1 / dt, age = dt, 1)
      if (spec$transform == "log") {
        slope[i] <- estimate[i]
        method[i] <- "delta"
      } else {
        slope[i] <- factor
      }
    }
  }
  list(estimate = estimate, slope = slope, method = method)
}

# Display names for diagnostics (OSA tables and plots, plot_composition(),
# opal_catchability()), or NULL for an object with no record: each fleet's
# label (the id where unset), each engine index's name (with its catchability
# version where an index is split into several), and the calendar.
.opal_diagnostic_names <- function(x) {
  meta <- .opal_plot_meta(x)
  if (is.null(meta)) return(NULL)
  s <- x$configuration$setup
  index <- meta$index_names
  split <- index %in% index[duplicated(index)]
  version <- if (length(s$index_versions) == length(index)) s$index_versions else
    as.character(stats::ave(seq_along(index), index, FUN = seq_along))
  index[split] <- sprintf("%s (%s)", index[split], version[split])
  list(fleets = meta$fleets, fleet_labels = meta$fleet_labels, index = index,
       calendar = meta$calendar, per_year = meta$per_year, slots = meta$slots)
}

# Calendar year, season label (NA for annual steps) and decimal time of engine
# steps.
.opal_step_time <- function(names, step) {
  cal <- names$calendar
  step <- as.integer(step)
  # The calendar year the step ends in (that of its last month), as seasons and
  # model years are named: only a step that crosses a year end differs from the
  # year it starts in.
  list(year = as.integer(floor(cal$t_start[step] + cal$dt[step] - 1 / 24)),
       season = if (names$per_year > 1L) names$slots[cal$step_in_year[step]] else
         rep(NA_character_, length(step)),
       time = cal$t_start[step])
}
