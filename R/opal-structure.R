# Structure tables of opal_config() (#241) -------------------------------------------
#
# dev/CONFIG-SPEC.md sections 5.2 (the model length grid), 5.3-5.8 and 5.11:
# partitions and partition groups, the spawning row of `timing`, versions and
# their map, the spawning-to-settlement link (`recruitment`, L), the spawning
# contribution (`spawning`, W) and the reported quantities (`outputs`). The
# defaults describe the 0.2.0 engine (section 5.13): one partition, one
# spawning pool, spawning and settlement at the step boundary (f = 1), one
# time-invariant version of each fleet's selectivity and each index's
# catchability. opal_config() calls .opal_structure_tables() once.
#
# Also here, for opal_setup() (#243): the mapping of composition bins onto
# the model grid (.opal_composition_mapping()), a content check of the
# structure tables (.opal_check_structure()) and the version map resolver
# (.opal_version_lookup()).

# Default names (CONFIG-SPEC sections 5.3, 5.7, 5.8, 8.2).
.opal_default_group <- "all"
.opal_default_pool <- "stock"

# Options of the structure tables (CONFIG-SPEC sections 5.3-5.8, 5.11, 7.2).
# Quantities and forms are the form registry's (R/opal-forms.R).
.opal_structure_options <- list(
  sex = c("female", "male"),
  basis = c("length", "age"),
  deviation = c("none", "iid", "random_walk", "ar1"),
  effect = c("fixed", "random"),
  recruitment_deviations = c("per_step", "per_year", "per_event"),
  spawning_output = c("spawning_potential", "mature_biomass"),
  process = c("catch", "index", "composition", "spawning", "movement"),
  origin = c("data", "default", "preset", "user"),
  outputs = c("spawning_biomass", "dynamic_unfished_spawning_biomass", "static_depletion",
              "dynamic_depletion", "recruitment", "numbers"))

# The default tables ------------------------------------------------------------------

# The structure tables, the spawning row of `timing` and the length-grid
# settings, from the data. `length_bins` is the user's grid (start, width,
# count in `length_units`) or NULL for the grid derived from the length
# compositions inside the calendar (`years`, `dt`, `year_start_month`).
# Returns list(tables, timing, settings): whole tables, rows to add to
# `timing`, and setting values (a named list) to add to `settings`.
.opal_structure_tables <- function(data, preset, length_bins, length_units, years, dt,
                                   year_start_month) {
  origin <- if (preset == "legacy") "preset" else "default"
  group <- .opal_default_group
  pool <- .opal_default_pool
  frame <- function(...) {
    columns <- list(...)
    .opal_data_frame(columns, length(columns[[1]]))
  }
  fleets <- data$fleets$fleet
  indices <- unique(data$indices$index)
  nf <- length(fleets)
  ni <- length(indices)

  partitions <- frame(partition = group, sex = NA_character_, area = NA_character_,
                      morph = NA_character_, natal_origin = NA_character_)
  partition_groups <- frame(group = group, partition = group)
  # Spawning at the step boundary after ageing (f = 1), as 0.2.0 (section 4.4).
  timing <- .opal_timing_rows("spawning", pool, NA_integer_, NA_integer_, NA_integer_,
                              NA_integer_, 1, NA_real_, origin)

  # One time-invariant version per fleet (selectivity, length and age
  # components), per index (catchability) and per pool (stock-recruit).
  # An index uses the selectivity of its fleet.
  quantity <- c(rep("selectivity_length", nf), rep("selectivity_age", nf),
                rep("catchability", ni), "stock_recruit")
  version <- c(fleets, fleets, indices, pool)
  versions <- frame(quantity = quantity, version = version,
                    form = c(rep("logistic", nf), rep("none", nf), rep("estimated", ni),
                             "beverton_holt"),
                    basis = rep(NA_character_, length(quantity)),
                    deviation = rep("none", length(quantity)),
                    effect = rep("fixed", length(quantity)))
  version_map <- frame(quantity = quantity, target = version,
                       step = rep(NA_integer_, length(quantity)),
                       month = rep(NA_integer_, length(quantity)),
                       group = rep(group, length(quantity)), version = version)

  recruitment <- frame(pool = pool, delay = 0L, fraction = 1, group = group, share = 1,
                       deviations = "per_step")
  spawning <- frame(group = group, pool = pool, output = "spawning_potential", share = 1)
  quantities <- .opal_structure_options$outputs
  # target, age_lower, age_upper: NA (the population, all ages); reserved
  # for per-fleet quantities and age ranges (R8; stages 1b and 3).
  outputs <- frame(quantity = quantities, target = rep(NA_character_, length(quantities)),
                   age_lower = rep(NA_real_, length(quantities)),
                   age_upper = rep(NA_real_, length(quantities)),
                   adreport = seq_along(quantities) <= 4L,
                   by_partition = rep(FALSE, length(quantities)))

  tables <- list(partitions = partitions, partition_groups = partition_groups,
                 versions = versions, version_map = version_map, recruitment = recruitment,
                 spawning = spawning, outputs = outputs)
  # Who wrote each row (informational, as in `timing`).
  tables <- lapply(tables, function(t) {
    t$origin <- rep(origin, nrow(t))
    t
  })
  list(tables = tables,
       timing = timing,
       settings = .opal_length_grid(
         .opal_comps_in_calendar(data$compositions, data$seasons, years[1],
                                 as.integer(round((years[2] - years[1] + 1) / dt)), dt,
                                 year_start_month),
         length_bins, length_units))
}

# The model length grid ---------------------------------------------------------------

# Length samples' edges in the model's length units, with each row's sample.
.opal_length_edges <- function(comps, length_units) {
  comps <- comps[comps$type == "length", , drop = FALSE]
  units <- if (is.null(comps$bin_units)) rep(NA_character_, nrow(comps)) else comps$bin_units
  lower <- comps$bin_lower
  upper <- comps$bin_upper
  for (u in unique(units[!is.na(units)])) {
    i <- !is.na(units) & units == u
    lower[i] <- .opal_unit_convert(lower[i], u, length_units)
    upper[i] <- .opal_unit_convert(upper[i], u, length_units)
  }
  list(comps = comps, sample = .opal_comp_sample(comps), lower = lower, upper = upper)
}

# TRUE where x lies on the grid start + k * width, within tol.
.opal_on_grid <- function(x, start, width, tol) {
  k <- round((x - start) / width)
  abs(x - (start + k * width)) <= tol
}

# The length-grid settings: the user's grid, or the grid derived from the
# length compositions (CONFIG-SPEC section 5.2), with the edge tolerance.
# NULL when there is neither (no length compositions: biology(), #246,
# derives the grid from growth).
.opal_length_grid <- function(comps, length_bins, length_units) {
  if (!is.null(length_bins)) {
    grid <- .opal_length_bins_argument(length_bins)
  } else {
    grid <- .opal_length_grid_default(comps, length_units)
    if (is.null(grid)) return(NULL)
  }
  list(length_bin_start = grid$start, length_bin_width = grid$width,
       length_bin_count = grid$count, length_edge_tol = 1e-8 * grid$width)
}

.opal_length_bins_argument <- function(x) {
  if (is.list(x)) x <- unlist(x)
  ok <- is.numeric(x) && length(x) == 3L && setequal(names(x), c("start", "width", "count")) &&
    all(is.finite(x))
  if (ok) {
    ok <- x[["start"]] >= 0 && x[["width"]] > 0 && x[["count"]] >= 1 &&
      x[["count"]] == round(x[["count"]])
  }
  if (!ok) {
    .opal_abort("config_argument", paste0(
      "opal_config(): `length_bins` must be c(start = , width = , count = ) in the model's ",
      "length units: a start >= 0, a width > 0 and a whole count >= 1."))
  }
  list(start = as.numeric(x[["start"]]), width = as.numeric(x[["width"]]),
       count = as.integer(x[["count"]]))
}

# The default grid (bins design decisions 1 and 6, #241). Each sample's most
# common bin width is a candidate. A candidate fits when the bins of every
# sample's most common width fall on one grid of that width; the grid's
# phase comes from those bins, so an odd first or last bin (a minus or plus
# group of another width) decides neither width nor phase and is rebinned
# in setup. The width is the largest fitting candidate. The start is the
# grid point at or below the smallest lower edge (the smallest lower edge
# itself if that point would be negative); the count reaches the largest
# upper edge. When no candidate fits (cm and inch samples, or bins of one
# width on different offsets), the narrowest is used on the phase of the
# first sample with that width, with a message. Edges are compared within
# 1e-8 x the candidate width, the tolerance written as `length_edge_tol`.
.opal_length_grid_default <- function(comps, length_units) {
  e <- .opal_length_edges(comps, length_units)
  if (!nrow(e$comps)) return(NULL)
  widths <- e$upper - e$lower
  low <- min(e$lower)
  top <- max(e$upper)
  # Each sample's most common width (the narrowest of ties) and its bins of
  # that width. Widths are counted as equal within 1e-8 x the width, the
  # tolerance used throughout, so rounding noise in the edges cannot split
  # a width's count; the sample's width is the median of those bins.
  samples <- split(seq_along(widths), e$sample)
  common <- lapply(samples, function(i) {
    w <- widths[i]
    counts <- vapply(w, function(x) sum(abs(w - x) <= 1e-8 * x), numeric(1))
    modal <- min(w[counts == max(counts)])
    i[abs(w - modal) <= 1e-8 * modal]
  })
  modal <- vapply(common, function(i) stats::median(widths[i]), numeric(1))
  candidates <- numeric()
  for (w in sort(modal, decreasing = TRUE)) {
    if (!any(abs(candidates - w) <= 1e-8 * w)) candidates <- c(candidates, w)
  }
  # The phase of width w: the lower edge of the first modal bin of the first
  # sample whose most common width is a multiple of w.
  phase <- function(w) {
    k <- which(abs(modal / w - round(modal / w)) * w <= 1e-8 * w)[1]
    e$lower[common[[k]][1]]
  }
  fits <- function(w) {
    p <- phase(w)
    all(vapply(common, function(i)
      all(.opal_on_grid(c(e$lower[i], e$upper[i]), p, w, 1e-8 * w)), logical(1)))
  }
  width <- NA_real_
  for (w in candidates) if (fits(w)) { width <- w; break }
  fitted <- !is.na(width)
  if (fitted) {
    p <- phase(width)
  } else {
    width <- min(candidates)
    k <- which(abs(modal - width) <= 1e-8 * width)[1]
    first <- e$comps[common[[k]][1], , drop = FALSE]
    where <- sprintf("'%s' in %s", first$fleet, .opal_comp_time(first, 1L))
    .opal_inform("config_bins_no_common_width", if (length(candidates) > 1L) sprintf(
      "The length compositions have no common bin width (most common widths %s %s); the default grid uses the narrowest, %s %s, on the bins of %s. Samples off this grid are rebinned in setup; give opal_config(length_bins = ) to choose the grid.",
      .opal_enumerate(vapply(rev(candidates), format, character(1)), max = 10L), length_units,
      format(width), length_units, where) else sprintf(
      "The length compositions' bins of width %s %s lie on different grids (different offsets); the default grid follows the bins of %s. Samples off this grid are rebinned in setup; give opal_config(length_bins = ) to choose the grid.",
      format(width), length_units, where))
    # The fallback's phase is that of the sample the message names.
    p <- e$lower[common[[k]][1]]
  }
  tol <- 1e-8 * width
  # The grid point at or below the smallest lower edge; a point within the
  # tolerance of 0 is 0 (IEEE rounding of the phase arithmetic). If it would
  # be negative, the grid starts at 0 with the same width (off the samples'
  # phase, so their edges are rebinned).
  start <- p + floor((low - p) / width + 1e-8) * width
  if (abs(start) <= tol) start <- 0
  negative <- start < 0
  if (negative) start <- 0
  count <- as.integer(ceiling((top - start) / width - 1e-8))
  end <- start + count * width
  on <- .opal_on_grid(c(e$lower, e$upper), start, width, tol)
  off <- unique(c(e$sample, e$sample)[!on])
  from <- if (negative) {
    sprintf("the grid point below the smallest lower edge, %s, would be negative", format(low))
  } else if (abs(start - low) <= tol) {
    "the smallest lower edge"
  } else {
    sprintf("the grid point below the smallest lower edge, %s", format(low))
  }
  to <- if (abs(end - top) <= tol) "the largest upper edge" else
    sprintf("the grid point above the largest upper edge, %s", format(top))
  .opal_inform("config_default_derived", sprintf(
    "Defaults derived from the data: length bins from %s %s (%s), width %s %s (%s), %d %s (to %s %s, %s).%s",
    format(start), length_units, from, format(width), length_units,
    if (fitted) "the bins of every length sample's most common width fall on it" else
      "see the message on bin widths",
    count, if (count == 1L) "bin" else "bins", format(end), length_units, to,
    if (length(off)) sprintf(
      " %d of %d length samples have edges off this grid; opal_setup() rebins them (composition_require_aligned = FALSE).",
      length(off), length(samples)) else ""))
  list(start = start, width = width, count = count)
}

# Composition rows whose observation time falls inside the calendar, as
# .opal_config_timing() keeps observations: the others are not used
# (config_outside_calendar) and set neither the grid nor a mapping.
.opal_comps_in_calendar <- function(comps, seasons, first_year, n_step, dt, year_start_month) {
  if (!nrow(comps)) return(comps)
  time <- paste(comps$year, comps$month, comps$season, sep = "\r")
  first <- !duplicated(time)
  p <- .opal_row_timing(comps[first, c("year", "month", "season"), drop = FALSE], seasons,
                        first_year, dt, year_start_month)
  inside <- time[first][p$step >= 1L & p$step <= n_step]
  out <- comps[time %in% inside, , drop = FALSE]
  row.names(out) <- NULL
  out
}

# The mapping of composition bins onto the model grid (#241; opal_setup(), #243)

# The model length grid's edges from the settings.
.opal_grid_edges <- function(cfg) {
  start <- .opal_setting(cfg, "length_bin_start")
  width <- .opal_setting(cfg, "length_bin_width")
  count <- .opal_setting(cfg, "length_bin_count")
  missing <- c("length_bin_start", "length_bin_width", "length_bin_count")[
    c(is.null(start), is.null(width), is.null(count))]
  if (length(missing)) {
    .opal_abort("setup_setting", sprintf(
      "Setting '%s' is missing; the model length grid needs length_bin_start, length_bin_width and length_bin_count (opal_config(length_bins = )); see the settings table in dev/CONFIG-SPEC.md.",
      missing[1]))
  }
  start + (0:count) * width
}

# One mapping per distinct (type, edges in model units): a sample on the
# grid maps by sums over whole model bins (identity when its bins are the
# model's), any other by fractional overlap (uniform within a model bin), as
# rebin_matrix() and 0.2.0's generalised size compositions. Edges within the
# tolerance of a grid edge are snapped to it. Length edges outside the grid
# are an error (`setup_bins`), as are edges off the grid under
# `composition_require_aligned = TRUE`; otherwise off-grid samples are
# listed in `setup_bins_rebinned`. Weight samples map the model's length
# bins, converted by `length_weight` (c(a = , b = ): W = a L^b from
# `length_units` to `mass_units`), onto their own weight edges; they are
# always fractional and raise no message. Tail pooling at `min_size` /
# `max_size` and `tails` (likelihood table) are applied by setup on top.
#
# Returns list(bins, samples, matrices): `bins` one row per mapping and
# observed bin (`mapping`, `type`, `bin`, `bin_lower`, `bin_upper` in model
# units, `model_bin_first`, `model_bin_last`, `split`), `samples` one row per
# sample (fleet, type, year, month, season, sex, mapping), `matrices` the
# observed-by-model-bin matrices, one per mapping.
#
# A sample whose bins fail has no mapping. All samples are looked at, then
# `problem(id, text)` is called once for each fleet, type and kind of fault
# (by default it stops at the first), and the value is NULL.
.opal_composition_mapping <- function(cfg, length_weight = NULL, problem = .opal_abort) {
  comps <- .opal_comps_in_calendar(cfg$data$compositions, cfg$data$seasons,
                                   .opal_setting(cfg, "first_year"), nrow(cfg$calendar),
                                   .opal_setting(cfg, "dt"),
                                   .opal_setting(cfg, "year_start_month"))
  empty <- list(
    bins = .opal_data_frame(list(mapping = integer(), type = character(), bin = integer(),
                                 bin_lower = numeric(), bin_upper = numeric(),
                                 model_bin_first = integer(), model_bin_last = integer(),
                                 split = logical()), 0L),
    samples = .opal_data_frame(list(fleet = character(), type = character(),
                                    year = integer(), month = integer(), season = integer(),
                                    sex = character(), mapping = integer()), 0L),
    matrices = list())
  if (!nrow(comps)) return(empty)
  length_units <- .opal_setting(cfg, "length_units", "cm")
  mass_units <- .opal_setting(cfg, "mass_units", "kg")
  edges <- .opal_grid_edges(cfg)
  width <- .opal_setting(cfg, "length_bin_width")
  tol <- .opal_setting(cfg, "length_edge_tol", 1e-8 * width)
  aligned <- isTRUE(.opal_setting(cfg, "composition_require_aligned", FALSE))
  if (any(comps$type == "weight")) {
    if (is.null(length_weight)) {
      stop("internal: weight compositions need length_weight = c(a = , b = ).", call. = FALSE)
    }
    weight_edges <- length_weight[["a"]] * edges^length_weight[["b"]]
  }
  units <- if (is.null(comps$bin_units)) rep(NA_character_, nrow(comps)) else comps$bin_units
  sample <- .opal_comp_sample(comps)
  first <- which(!duplicated(sample))
  n_model <- length(edges) - 1L
  keys <- character()
  matrices <- list()
  bins <- list()
  mapping <- integer(length(first))
  rebinned <- list()
  faults <- list()
  fault <- function(kind, i, text) {
    key <- paste(comps$fleet[i], comps$type[i], kind, sep = "\r")
    if (is.null(faults[[key]])) {
      faults[[key]] <<- list(text = text, fleet = comps$fleet[i], type = comps$type[i], n = 1L)
    } else {
      faults[[key]]$n <<- faults[[key]]$n + 1L
    }
  }
  for (k in seq_along(first)) {
    i <- which(sample == sample[first[k]])
    i <- i[order(comps$bin_lower[i])]
    r <- first[k]
    type <- comps$type[r]
    obs <- c(comps$bin_lower[i], comps$bin_upper[i[length(i)]])
    if (!is.na(units[r])) {
      obs <- .opal_unit_convert(obs, units[r], if (type == "length") length_units else mass_units)
    }
    what <- sprintf("%s bins of '%s' in %s", .opal_capitalise(type), comps$fleet[r],
                    .opal_comp_time(comps, r))
    if (type == "length") {
      outside <- obs < edges[1] - tol | obs > edges[n_model + 1L] + tol
      if (any(outside)) {
        fault("outside", r, sprintf(
          "%s do not align with the model grid (%s %s %s outside the grid, %s-%s %s).",
          what, if (sum(outside) == 1L) "edge" else "edges",
          .opal_enumerate(vapply(obs[outside], format, character(1))), if (sum(outside) == 1L) "lies" else "lie",
          format(edges[1]),
          format(edges[n_model + 1L]), length_units))
        next
      }
      j <- round((obs - edges[1]) / width)
      on <- abs(obs - edges[1 + j]) <= tol
      raw <- obs
      obs[on] <- edges[1 + j[on]]
      flat <- diff(obs) <= 0
      if (any(flat)) {
        fault("flat", r, sprintf(
          "%s do not align with the model grid (the bin %s-%s is narrower than the edge tolerance, %s %s, and has no width once its edges are snapped to the grid).",
          what, format(raw[which(flat)[1]], digits = 15), format(raw[which(flat)[1] + 1L], digits = 15), format(tol),
          length_units))
        next
      }
      if (any(!on)) {
        if (aligned) {
          fault("aligned", r, sprintf(
            "%s do not align with the model grid (%s %s %s not on the grid of width %s %s from %s; composition_require_aligned is TRUE).",
            what, if (sum(!on) == 1L) "edge" else "edges", .opal_enumerate(vapply(obs[!on], format, character(1))),
            if (sum(!on) == 1L) "is" else "are", format(width), length_units, format(edges[1])))
          next
        }
        p <- ((obs[!on] - edges[1]) %% width) / width
        rebinned[[length(rebinned) + 1L]] <- list(what = what, fleet = comps$fleet[r],
                                                  share = max(pmin(p, 1 - p)))
      }
      model <- edges
    } else {
      model <- weight_edges
      if (obs[length(obs)] <= model[1] || obs[1] >= model[n_model + 1L]) {
        fault("overlap", r, sprintf(
          "%s do not align with the model grid (no overlap with the grid converted to weight, %s-%s %s).",
          what, format(signif(model[1], 6)), format(signif(model[n_model + 1L], 6)),
          mass_units))
        next
      }
    }
    key <- paste(type, paste(format(obs, digits = 15), collapse = " "))
    m <- match(key, keys)
    if (is.na(m)) {
      keys <- c(keys, key)
      m <- length(keys)
      w <- rebin_matrix(model, obs)
      matrices[[m]] <- w
      nz <- w > 0
      bins[[m]] <- .opal_data_frame(list(
        mapping = rep(m, nrow(w)), type = rep(type, nrow(w)), bin = seq_len(nrow(w)),
        bin_lower = obs[-length(obs)], bin_upper = obs[-1],
        model_bin_first = apply(nz, 1, function(z) if (any(z)) min(which(z)) else NA_integer_),
        model_bin_last = apply(nz, 1, function(z) if (any(z)) max(which(z)) else NA_integer_),
        split = apply(w > 0 & w < 1 - 1e-12, 1, any)), nrow(w))
    }
    mapping[k] <- m
  }
  if (length(faults)) {
    for (f in faults) {
      more <- if (f$n == 1L) "" else sprintf(
        " %d more %s %s of '%s' %s the same kind of problem.", f$n - 1L, f$type,
        if (f$n == 2L) "sample" else "samples", f$fleet, if (f$n == 2L) "has" else "have")
      problem("setup_bins", paste0(f$text, more))
    }
    return(invisible(NULL))
  }
  if (length(rebinned)) {
    fleets <- vapply(rebinned, `[[`, character(1), "fleet")
    share <- max(vapply(rebinned, `[[`, numeric(1), "share"))
    .opal_inform("setup_bins_rebinned", sprintf(
      "%d length %s of %s %s bin edges off the model grid (width %s %s from %s) and %s rebinned by fractional overlap, uniform within a model bin (first: %s); largest share of a model bin split off: %s. %d distinct bin %s in all. Set composition_require_aligned = TRUE to make this an error.",
      length(rebinned), if (length(rebinned) == 1L) "sample" else "samples",
      .opal_enumerate(fleets, quote = TRUE), if (length(rebinned) == 1L) "has" else "have",
      format(width), length_units, format(edges[1]), if (length(rebinned) == 1L) "is" else "are",
      .opal_uncapitalise(rebinned[[1]]$what), format(signif(share, 4)), length(keys),
      if (length(keys) == 1L) "mapping" else "mappings"))
  }
  s <- comps[first, c("fleet", "type", "year", "month", "season", "sex"), drop = FALSE]
  row.names(s) <- NULL
  s$mapping <- mapping
  b <- do.call(rbind, bins)
  row.names(b) <- NULL
  list(bins = b, samples = s, matrices = matrices)
}

.opal_capitalise <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
.opal_uncapitalise <- function(x) paste0(tolower(substring(x, 1, 1)), substring(x, 2))

# Content of the structure tables (for opal_setup(), #243) ----------------------------

# Checks references, options, fractions and shares of the structure tables
# (CONFIG-SPEC sections 5.3-5.8, 5.11; messages of section 9.4). Rows the
# 0.2.0 engine cannot run are valid content here; rejecting them with the
# stage that adds them (section 9.5) is opal_setup()'s. `problem(id, text)`
# is called for each problem (by default it stops at the first). A check that
# needs what an earlier one found broken is not made, so that one mistake is
# not reported twice: nothing is called missing next to a name that does not
# exist, shares are not summed over duplicated or misnamed rows, and versions
# are resolved only where the rows they are resolved from are sound.
.opal_check_structure <- function(cfg, problem = .opal_abort) {
  fleets <- cfg$data$fleets$fleet
  indices <- unique(cfg$data$indices$index)
  n_step <- nrow(cfg$calendar)
  unnamed <- function(x) is.na(x) | !nzchar(x)
  partitions_ok <- .opal_check_partitions(cfg$partitions, cfg$partition_groups, problem)
  groups <- unique(c(.opal_default_group, cfg$partition_groups$group))
  groups_named <- !any(unnamed(cfg$partition_groups$group))
  groups_known <- TRUE
  report <- .opal_structure_reports(problem)
  reference <- report$reference
  check_options <- report$options
  # The rows of `x` whose partition group does not exist.
  check_group <- function(table, x) {
    if (!groups_named) return(logical(nrow(x)))
    bad <- !(x$group %in% groups)
    for (i in which(bad)) reference(table, .opal_row_key(x, i), "partition group", x$group[i])
    if (any(bad)) groups_known <<- FALSE
    bad
  }
  if (any(.opal_check_keys(cfg$partitions, "partitions", "partition", problem))) {
    partitions_ok <- FALSE
  }
  # Names that tables refer to are given (not NA or "").
  for (column in list(c("partition_groups", "group"), c("spawning", "pool"),
                      c("recruitment", "pool"), c("versions", "version"))) {
    x <- cfg[[column[1]]]
    for (i in which(unnamed(x[[column[2]]]))) {
      problem("setup_reference", sprintf("`%s` row %s has no %s (NA or \"\").", column[1],
                                         .opal_row_key(x, i), column[2]))
    }
  }
  .opal_check_names_text(list(list(fleets, "data$fleets", "fleet"),
                              list(indices, "data$indices", "index"),
                              list(cfg$spawning$pool, "spawning", "pool"),
                              list(cfg$versions$version, "versions", "version")),
                         "setup_name_text", problem)
  if (!nrow(cfg$spawning)) {
    problem("setup_reference",
            "`spawning` has no rows; the model needs at least one spawning pool.")
  }

  # Spawning.
  sp <- cfg$spawning
  pools_named <- nrow(sp) > 0L && !any(unnamed(sp$pool))
  duplicate <- .opal_check_keys(sp, "spawning", c("group", "pool"), problem)
  unknown <- check_group("spawning", sp)
  check_options("spawning", "output", sp$output, .opal_structure_options$spawning_output)
  if (!any(unknown)) {
    .opal_check_shares(sp$share, sp$group, "spawning", "group", problem,
                       skip = c(sp$group[duplicate], sp$group[unnamed(sp$group)]))
  }

  # Recruitment (L).
  rec <- cfg$recruitment
  duplicate <- .opal_check_keys(rec, "recruitment", c("pool", "delay", "fraction", "group"),
                                problem)
  unknown <- check_group("recruitment", rec)
  no_pool <- unnamed(rec$pool)
  bad <- if (pools_named) !no_pool & !(rec$pool %in% sp$pool) else logical(nrow(rec))
  for (i in which(bad)) reference("recruitment", .opal_row_key(rec, i), "pool", rec$pool[i])
  pools_sound <- !any(bad) && !any(no_pool)
  # Every pool's output settles somewhere (stage 1a; a pool that only
  # reports spawning output may be allowed later).
  if (pools_named && pools_sound) {
    for (p in setdiff(sp$pool, rec$pool)) {
      problem("setup_reference", sprintf(
        "`spawning` pool '%s' has no `recruitment` row; its recruits would not settle. Add a recruitment row for it.",
        p))
    }
  }
  check_options("recruitment", "deviations", rec$deviations,
                .opal_structure_options$recruitment_deviations)
  bad <- which(is.na(rec$delay) | rec$delay < 0L)
  for (i in bad[!duplicated(rec$pool[bad])]) {
    problem("setup_fraction", sprintf(
      "Settlement of '%s' has delay %s; use a whole number of steps >= 0.",
      rec$pool[i], format(rec$delay[i])))
  }
  .opal_check_fraction(rec$fraction, "settlement", rec$pool, one = TRUE, problem = problem)
  # A pool whose split is a recruitment_distribution version (R5, stage 11b)
  # has its shares in that version's rows, and NA here.
  by_version <- unique(cfg$version_map$target[cfg$version_map$quantity ==
                                                 "recruitment_distribution"])
  fixed <- !(rec$pool %in% by_version)
  if (pools_sound) {
    .opal_check_shares(rec$share[fixed], rec$pool[fixed], "recruitment", "pool", problem,
                       skip = rec$pool[duplicate])
  }

  # Spawning timing: one fraction per pool (and step), f = 1 allowed. (Rows
  # are picked by %in%, here and in .opal_check_event_times(): `==` makes a row
  # of NA from a row without a process.)
  check_options("timing", "process", cfg$timing$process, .opal_structure_options$process)
  no_process <- !all(cfg$timing$process %in% .opal_structure_options$process)
  tm <- cfg$timing[cfg$timing$process %in% "spawning", , drop = FALSE]
  .opal_check_keys(tm, "timing", c("process", "target", "step"), problem)
  bad <- if (pools_named) !(tm$target %in% sp$pool) else logical(nrow(tm))
  for (i in which(bad)) reference("timing", .opal_row_key(tm, i), "pool", tm$target[i])
  # A row whose process is no name may be the one a pool lacks.
  timing_sound <- !any(bad) && !no_process
  .opal_check_fraction(tm$fraction, "spawning", tm$target, one = TRUE, problem = problem)
  bad <- !is.na(tm$step) & (tm$step < 1L | tm$step > n_step)
  for (i in which(bad)) reference("timing", .opal_row_key(tm, i), "step", tm$step[i])
  timing_sound <- timing_sound && !any(bad)
  .opal_check_event_times(cfg$timing, problem)
  # One row for each time of an observed index or composition and for each step of a
  # movement; the catch may have several pulses, at different fractions.
  timing_rows <- function(process, key, rows = cfg$timing) {
    .opal_check_keys(rows[rows$process %in% process, , drop = FALSE], "timing", key, problem)
  }
  # A row of an observation or a catch without a target is no fleet's: it is reported once,
  # here, and this phase stops before the time it leaves out would be reported as missing.
  # A movement is one row for each step, whatever its target.
  for (process in c("index", "composition", "catch")) {
    lost <- which(cfg$timing$process %in% process & is.na(cfg$timing$target))
    if (length(lost)) {
      problem("setup_reference", sprintf(
        "`timing` has %d %s of %s without a target (first: %s); name the %s in `target`, or remove the %s.",
        length(lost), if (length(lost) == 1L) "row" else "rows", process,
        .opal_row_key(cfg$timing, lost[1L]), if (process == "index") "index" else "fleet",
        if (length(lost) == 1L) "row" else "rows"))
    }
  }
  targeted <- cfg$timing[!is.na(cfg$timing$target), , drop = FALSE]
  timing_rows(c("index", "composition"), c("process", "target", "year", "month", "season"),
              targeted)
  timing_rows("movement", c("process", "step"))
  timing_rows("catch", c("process", "target", "step", "year", "month", "season", "fraction"),
              targeted)
  # Each pool needs a row with step NA (every step not listed) or rows for
  # every step.
  if (pools_named && timing_sound) {
    for (p in unique(sp$pool)) {
      steps <- tm$step[tm$target == p]
      if (anyNA(steps)) next
      missing <- setdiff(seq_len(n_step), steps)
      if (length(missing)) {
        problem("setup_timing_missing", sprintf(
          "No timing for spawning of '%s' in %s.", p,
          .opal_enumerate(unique(cfg$calendar$year[missing]))))
      }
    }
  }

  # Versions and the version map.
  v <- cfg$versions
  .opal_check_keys(v, "versions", c("quantity", "version"), problem)
  # Quantities and forms from the form registry (R/opal-forms.R): forms a
  # later stage adds are valid content; opal_setup() reports their stage.
  quantities <- .opal_form_quantities()
  check_options("versions", "quantity", v$quantity, quantities)
  for (q in intersect(unique(v$quantity), quantities)) {
    i <- v$quantity %in% q
    check_options("versions", "form", v$form[i], .opal_form_names(q))
  }
  check_options("versions", "basis", v$basis, .opal_structure_options$basis, na_ok = TRUE)
  check_options("versions", "deviation", v$deviation, .opal_structure_options$deviation)
  check_options("versions", "effect", v$effect, .opal_structure_options$effect)
  vm <- cfg$version_map
  # Quantities whose version map rows are not sound.
  broken <- vm$quantity[.opal_check_keys(vm, "version_map",
                                         c("quantity", "target", "step", "month", "group"),
                                         problem)]
  check_options("version_map", "quantity", vm$quantity, quantities)
  broken <- c(broken, vm$quantity[check_group("version_map", vm)],
              v$quantity[unnamed(v$version)])
  unsure <- v$version[!(v$quantity %in% quantities)]
  known <- paste(v$quantity, v$version, sep = "\r")
  bad <- vm$quantity %in% quantities & !(paste(vm$quantity, vm$version, sep = "\r") %in% known) &
    !(vm$quantity %in% v$quantity[unnamed(v$version)]) & !(vm$version %in% unsure)
  for (i in which(bad)) {
    reference("version_map", .opal_row_key(vm, i), paste(vm$quantity[i], "version"),
              vm$version[i])
  }
  broken <- c(broken, vm$quantity[bad])
  # Step 0 is the initial equilibrium cycle (reservation R12, stage 9).
  bad <- !is.na(vm$step) & (vm$step < 0L | vm$step > n_step)
  for (i in which(bad)) reference("version_map", .opal_row_key(vm, i), "step", vm$step[i])
  broken <- c(broken, vm$quantity[bad])
  # A month (reservation R4: versions within a step, stage 5) is a calendar
  # month; opal_setup() (#243) rejects non-NA months on this engine.
  bad <- !is.na(vm$month) & (vm$month < 1L | vm$month > 12L)
  for (i in which(bad)) reference("version_map", .opal_row_key(vm, i), "month", vm$month[i])
  broken <- c(broken, vm$quantity[bad])
  targets <- list(fleet = fleets, index = indices, pool = sp$pool)
  for (q in intersect(unique(vm$quantity), quantities)) {
    i <- which(vm$quantity == q)
    kind <- .opal_form_target(q)
    if (identical(kind, "pool") && !pools_named) next
    allowed <- if (is.na(kind)) NA_character_ else targets[[kind]]
    bad <- i[!(vm$target[i] %in% allowed)]
    for (j in bad) {
      if (is.na(kind)) {
        problem("setup_reference", sprintf(
          "`version_map` row %s gives target '%s' for %s, a population quantity; its target must be NA.",
          .opal_row_key(vm, j), vm$target[j], q))
      } else {
        reference("version_map", .opal_row_key(vm, j), kind, vm$target[j])
      }
    }
    if (length(bad)) broken <- c(broken, q)
  }
  # Every target of a versioned quantity has a version at every step, for
  # every partition: always for the structure quantities (selectivity per
  # fleet, catchability per index, stock-recruit per pool), and for the
  # biology quantities once they have versions.
  required <- c("selectivity_length", "selectivity_age", "catchability", "stock_recruit")
  # Quantities reserved for later stages (per-fleet retention, ageing error
  # of some fleets) need not cover every target; setup reports their stage.
  # A row whose quantity is unknown may be the one a target lacks.
  resolvable <- partitions_ok && groups_named && groups_known &&
    all(c(v$quantity, vm$quantity) %in% quantities)
  if (resolvable) {
    for (q in union(required, intersect(v$quantity, .opal_form_quantities(reserved = FALSE)))) {
      kind <- .opal_form_target(q)
      if (q %in% broken || (identical(kind, "pool") && !pools_named)) next
      for (target in if (is.na(kind)) NA_character_ else unique(targets[[kind]])) {
        tryCatch(.opal_version_lookup(cfg, q, target),
                 opal_condition = function(e) problem(e$id, conditionMessage(e)))
      }
    }
  }

  # Origin (informational): who wrote each row.
  for (table in c("partitions", "partition_groups", "timing", "versions", "version_map",
                  "recruitment", "spawning")) {
    check_options(table, "origin", cfg[[table]]$origin, .opal_structure_options$origin)
  }

  .opal_check_outputs(cfg$outputs, fleets, indices, problem)
  invisible(TRUE)
}

# The texts of a name that does not exist and of an option that is none, for `problem`.
.opal_structure_reports <- function(problem) {
  list(
    reference = function(table, key, kind, name) {
      problem("setup_reference", sprintf(
        "`%s` row %s refers to %s '%s', which does not exist.", table, key, kind, name))
    },
    options = function(table, column, values, names, na_ok = FALSE) {
      bad <- if (na_ok) !is.na(values) & !(values %in% names) else !(values %in% names)
      for (value in unique(values[bad])) {
        problem("setup_option", sprintf("`%s`$%s is '%s'; use %s.", table, column, value,
                                        .opal_enumerate(dQuote(names, FALSE), max = 20L,
                                                        conjunction = "or")))
      }
    })
}

# The table `out` of outputs, whose targets are among `fleets` and `indices`.
.opal_check_outputs <- function(out, fleets, indices, problem = .opal_abort) {
  report <- .opal_structure_reports(problem)
  reference <- report$reference
  check_options <- report$options
  check_options("outputs", "origin", out$origin, .opal_structure_options$origin)
  .opal_check_keys(out, "outputs",
                   c("quantity", "target", "age_lower", "age_upper", "by_partition"), problem)
  check_options("outputs", "quantity", out$quantity,
                c(.opal_structure_options$outputs, .opal_reserved_outputs))
  # target: NA (the population) or a fleet or index (R8); an age range in
  # years, NA = all ages. opal_setup() (#243) says which run on this engine.
  bad <- !is.na(out$target) & !(out$target %in% c(fleets, indices))
  for (i in which(bad)) {
    reference("outputs", .opal_row_key(out, i), "fleet or index", out$target[i])
  }
  bad <- (!is.na(out$age_lower) & (!is.finite(out$age_lower) | out$age_lower < 0)) |
    (!is.na(out$age_upper) & (!is.finite(out$age_upper) | out$age_upper < 0)) |
    (!is.na(out$age_lower) & !is.na(out$age_upper) & out$age_lower > out$age_upper)
  for (i in which(bad)) {
    problem("setup_option", sprintf(
      "`outputs` row %s has ages %s to %s; use finite ages in years >= 0 with age_lower <= age_upper (NA: no limit).",
      .opal_row_key(out, i), format(out$age_lower[i]), format(out$age_upper[i])))
  }
  for (column in c("adreport", "by_partition")) {
    for (quantity in unique(out$quantity[is.na(out[[column]])])) {
      problem("setup_option", sprintf("`outputs`$%s is NA for '%s'; use TRUE or FALSE.",
                                      column, quantity))
    }
  }
  invisible(TRUE)
}

# Whether the names and groups in `partitions` and `partition_groups` are sound: what the
# lookup of versions reads (not sex, area and the like).
.opal_check_partitions <- function(partitions, groups, problem = .opal_abort) {
  sound <- TRUE
  report <- function(id, text) {
    sound <<- FALSE
    problem(id, text)
  }
  unnamed <- is.na(partitions$partition) | !nzchar(partitions$partition)
  if (any(unnamed) || !nrow(partitions)) {
    report("setup_partition_group", sprintf(
      "Partition group '%s' is empty; `partitions` needs named rows.", .opal_default_group))
  }
  named <- sound
  bad <- !is.na(partitions$sex) & !(partitions$sex %in% .opal_structure_options$sex)
  for (sex in unique(partitions$sex[bad])) {
    problem("setup_option", sprintf("`partitions`$sex is '%s'; use \"female\" or \"male\".", sex))
  }
  for (column in c("area", "morph", "natal_origin")) {
    bad <- !is.na(partitions[[column]]) & !nzchar(partitions[[column]])
    for (partition in unique(partitions$partition[bad])) {
      problem("setup_option", sprintf(
        "`partitions`$%s is \"\" for partition '%s'; use a name, or NA when the partition is not split by %s.",
        column, partition, sub("_", " ", column)))
    }
  }
  .opal_check_keys(groups, "partition_groups", c("group", "partition"), report)
  # Next to unnamed partitions, a group does not name one by their fault.
  if (!named) return(sound)
  bad <- which(!(groups$partition %in% partitions$partition))
  for (i in bad) {
    report("setup_partition_group", sprintf(
      "Partition group '%s' names partition '%s', which is not in `partitions`.",
      groups$group[i], groups$partition[i]))
  }
  all <- groups$partition[groups$group %in% .opal_default_group]
  if (!length(bad) && length(all) && !setequal(all, partitions$partition)) {
    report("setup_partition_group", sprintf(
      "Partition group '%s' holds every partition and cannot be redefined.",
      .opal_default_group))
  }
  # In tables of values "all" is the sum over the partitions (dev/ENGINE-SPEC.md R61).
  if (length(unique(partitions$partition)) > 1L &&
      .opal_default_group %in% partitions$partition) {
    report("setup_partition_group", sprintf(
      "Partition '%s' has the name of the group of all partitions; give it another name.",
      .opal_default_group))
  }
  .opal_check_names_text(list(list(partitions$partition, "partitions", "partition"),
                              list(groups$group, "partition_groups", "group"),
                              list(groups$partition, "partition_groups", "partition")),
                         "setup_partition_group", report)
  sound
}

# Whether the session reads ASCII only (the "C" locale), judged by l10n_info(): what iconv()
# returns there differs by platform (on Windows it drops the eighth bit and succeeds).
.opal_session_ascii_only <- function(info = l10n_info()) {
  if (info[["UTF-8"]] || info[["Latin-1"]] || info[["MBCS"]]) return(FALSE)
  if (!is.null(info[["codepage"]])) return(info[["codepage"]] == 0L)
  (info[["codeset"]] %||% "US-ASCII") %in% c("", "ANSI_X3.4-1968", "US-ASCII", "646")
}

# The engine sorts names by method "radix", which takes only text that is valid in the
# session's encoding. `columns`: each a list(values, table, column); a name is reported
# once, at the first column that holds it.
.opal_check_names_text <- function(columns, id, problem) {
  seen <- character()
  ascii_only <- .opal_session_ascii_only()
  for (column in columns) {
    x <- column[[1]]
    enc <- Encoding(x)
    # Unmarked text is in the session's encoding: of a session that reads ASCII only, any
    # other byte is one it cannot read, whatever validEnc() says.
    wide <- grepl("[^\\x01-\\x7f]", x, perl = TRUE, useBytes = TRUE)
    bad <- x[!is.na(x) & (enc == "bytes" | !validEnc(x) | (enc == "unknown" & wide & ascii_only))]
    for (value in bad[!(bad %in% seen)]) {
      problem(id, sprintf(
        "`%s`$%s '%s' is not valid text in this session's encoding; read the file it comes from with its encoding (for example read.csv(fileEncoding = \"Windows-1252\")), or use a UTF-8 session.",
        column[[2]], column[[3]], .opal_show_bytes(value)))
      seen <- c(seen, value)
    }
  }
}

# `value` with every byte beyond ASCII as <xx>, whatever the platform's iconv() would do.
.opal_show_bytes <- function(value) {
  bytes <- charToRaw(value)
  paste(ifelse(bytes < as.raw(0x80), rawToChar(bytes, multiple = TRUE),
               sprintf("<%02x>", as.integer(bytes))), collapse = "")
}

# The names and other text of a configuration, marked as UTF-8 where they hold
# letters beyond ASCII. read.csv() leaves such text unmarked, and the engine's
# sorts (method "radix") refuse it. Text that cannot be read stays as it is, for
# the check of the names; in a session that reads ASCII only, that is all unmarked
# text (text marked Latin-1 is converted all the same).
.opal_mark_utf8 <- function(x) {
  if (is.character(x)) {
    marked <- enc2utf8(x)
    change <- which(Encoding(marked) != Encoding(x))
    if (.opal_session_ascii_only()) change <- change[Encoding(x[change]) != "unknown"]
    change <- change[validUTF8(marked[change])]
    if (length(change)) x[change] <- marked[change]
  } else if (is.list(x)) {
    kept <- attributes(x)
    x <- lapply(unclass(x), .opal_mark_utf8)
    attributes(x) <- kept
  }
  x
}

# The members of each partition group; "all" holds every partition.
.opal_group_members <- function(cfg) {
  g <- cfg$partition_groups
  members <- split(g$partition, factor(g$group, levels = unique(g$group)))
  members[[.opal_default_group]] <- cfg$partitions$partition
  members
}

# Rows with the same key, one problem for each way they are named (a row's
# name shows its first columns only), the first five of them. Returns which
# rows have a duplicated key.
.opal_check_keys <- function(x, table, key, problem = .opal_abort) {
  id <- do.call(paste, c(unname(as.list(x[key])), sep = "\r"))
  # Nothing more is made for the usual table (opal_setup()'s allocations).
  if (!anyDuplicated(id)) return(logical(length(id)))
  duplicate <- id %in% id[duplicated(id)]
  # The second row of each duplicated key names it, and its rows are counted
  # by position: a key may be "" or "NaN", which are not names of a table().
  second <- which(duplicated(id))
  second <- second[!duplicated(id[second])]
  name <- vapply(second, function(i) .opal_row_key(x, i), character(1))
  size <- tabulate(match(id, id), length(id))[match(id[second], id)]
  names <- unique(name)
  by <- .opal_enumerate(key, max = 10L)
  for (n in utils::head(names, 5L)) {
    problem("setup_duplicate", sprintf("`%s` has %d rows with the same %s (first: %s).", table,
                                       sum(size[name == n]), by, n))
  }
  if (length(names) > 5L) {
    problem("setup_duplicate", sprintf("`%s` has %d more rows with the same %s.", table,
                                       sum(size[!(name %in% names[1:5])]), by))
  }
  duplicate
}

# Shares of each name of `by`: numbers >= 0 that sum to 1. No sum is taken for
# the names in `skip`.
.opal_check_shares <- function(share, by, table, kind, problem = .opal_abort,
                               skip = character()) {
  bad <- which(is.na(share) | share < 0)
  for (i in bad[!duplicated(by[bad])]) {
    problem("setup_pool_share", sprintf(
      "Shares of %s '%s' in `%s` include %s; shares are numbers >= 0 that sum to 1.",
      kind, by[i], table, if (is.na(share[i])) "a missing share" else
        sprintf("a negative share (%s)", format(share[i]))))
  }
  sums <- tapply(share, factor(by, levels = unique(by)), sum)
  for (name in setdiff(names(sums)[which(abs(sums - 1) > 1e-8)], c(skip, by[bad]))) {
    problem("setup_pool_share", sprintf(
      "Shares of %s '%s' in `%s` sum to %s, not 1.", kind, name, table,
      format(signif(sums[[name]], 6))))
  }
}

# Catch, index and composition timing (R1): a fraction in [0, 1) and an
# interval end finite, after its start and at most 1; whether the engine
# runs the timing is the stage checks' question, asked of valid rows only.
.opal_check_event_times <- function(timing, problem = .opal_abort) {
  for (process in c("catch", "index", "composition")) {
    tp <- timing[timing$process %in% process, , drop = FALSE]
    if (!nrow(tp)) next
    wrong <- .opal_check_fraction(tp$fraction, process, tp$target, problem = problem)
    end <- tp$fraction_end
    bad <- which(!wrong & !is.na(end) & (!is.finite(end) | end <= tp$fraction | end > 1))
    for (i in bad[!duplicated(tp$target[bad])]) {
      problem("setup_fraction", sprintf(
        "%s of '%s' has an interval from %s to %s; the end must be a number above the start and at most 1.",
        .opal_capitalise(process), tp$target[i], format(tp$fraction[i]), format(end[i])))
    }
  }
}

# The first wrong fraction of each target; returns which rows are wrong.
.opal_check_fraction <- function(fraction, process, target, one = FALSE, problem = .opal_abort) {
  wrong <- is.na(fraction) | fraction < 0 | fraction > 1 | (!one & fraction == 1)
  bad <- which(wrong)
  for (i in bad[!duplicated(target[bad])]) {
    problem("setup_fraction", sprintf("%s of '%s' has fraction %s; use %s.",
                                      .opal_capitalise(process), target[i], format(fraction[i]),
                                      if (one) "[0, 1] (1: the step boundary after ageing)" else
                                        "[0, 1)"))
  }
  wrong
}

# A row's key for a message: "(a, b, c)" from the table's first four
# columns. `version_map`'s `month` (R4) is left out when NA, so its keys
# still show the group: (quantity, target, step, group), with the month
# after the step when it has one.
.opal_row_key <- function(x, i) {
  values <- vapply(x[i, , drop = FALSE], function(v) {
    if (is.list(v)) v <- v[[1]]
    if (is.na(v)) "NA" else format(v)
  }, character(1))
  month <- match("month", names(x))
  if (!is.na(month) && identical(names(x)[seq_len(month)],
                                 c("quantity", "target", "step", "month"))) {
    shown <- values[c(1:3, 5L)]
    if (values[[month]] != "NA") shown <- c(shown[1:3], values[[month]], shown[4])
    return(sprintf("(%s)", paste(shown, collapse = ", ")))
  }
  shown <- values[seq_len(min(4L, length(values)))]
  if (names(x)[1L] == "process") {
    # Timing rows of one year differ in the month or season.
    extra <- values[intersect(c("month", "season"), names(x))]
    extra <- extra[extra != "NA"]
    shown <- c(shown, sprintf("%s %s", names(extra), extra))
  }
  sprintf("(%s)", paste(shown, collapse = ", "))
}

# The version map resolved --------------------------------------------------------------

# The version of `quantity` for `target` (NA for a population quantity) at
# every step and partition: data frame `step`, `year`, `partition`,
# `version`. Within a group a row for the step wins over the group's row
# with step NA; a group other than "all" wins over "all"; two such groups
# giving one partition different versions at a step is an error
# (`setup_version_overlap`), and a step and partition with no version is
# `setup_no_version`. Rows with a `month` (versions within a step,
# reservation R4, stage 5) are not read: a step's version is that of its
# rows with `month` NA.
.opal_version_lookup <- function(cfg, quantity, target) {
  vm <- cfg$version_map
  bad <- vm$quantity %in% quantity & !is.na(vm$step) &
    (vm$step < 0L | vm$step > nrow(cfg$calendar))
  if (any(bad)) {
    .opal_abort("setup_reference", sprintf(
      "`version_map` row %s refers to step '%d', which does not exist.",
      .opal_row_key(vm, which(bad)[1]), vm$step[bad][1]))
  }
  # Step-0 rows (the initial cycle, R12) are not steps of the calendar.
  rows <- vm[vm$quantity == quantity & is.na(vm$month) & !(vm$step %in% 0L) &
               (if (is.na(target)) is.na(vm$target) else (!is.na(vm$target) & vm$target == target)),
             , drop = FALSE]
  members <- .opal_group_members(cfg)
  n_step <- nrow(cfg$calendar)
  partitions <- cfg$partitions$partition
  version <- matrix(NA_character_, n_step, length(partitions))
  for (level in c("all", "group")) {
    at_level <- if (level == "all") rows$group == .opal_default_group else
      rows$group != .opal_default_group
    set <- matrix(FALSE, n_step, length(partitions))
    for (g in unique(rows$group[at_level])) {
      r <- rows[at_level & rows$group == g, , drop = FALSE]
      v <- rep(NA_character_, n_step)
      fill <- r$version[is.na(r$step)]
      if (length(fill)) v[] <- fill[1]
      given <- !is.na(r$step)
      v[r$step[given]] <- r$version[given]
      cols <- match(members[[g]], partitions)
      for (p in cols) {
        here <- !is.na(v)
        clash <- here & set[, p] & version[, p] != v
        if (level == "group" && any(clash)) {
          s <- which(clash)[1]
          .opal_abort("setup_version_overlap", sprintf(
            "%s of '%s' has two versions in %d for partition '%s' (groups overlap); give one version per partition and step.",
            quantity, if (is.na(target)) "the population" else target, cfg$calendar$year[s],
            partitions[p]))
        }
        version[here, p] <- v[here]
        set[here, p] <- TRUE
      }
    }
  }
  if (anyNA(version)) {
    missing <- which(is.na(version), arr.ind = TRUE)
    years <- unique(cfg$calendar$year[missing[, 1]])
    .opal_abort("setup_no_version", sprintf(
      "No %s version applies to '%s' in %s; add a version_map row.", quantity,
      if (is.na(target)) "the population" else target, .opal_enumerate(years)))
  }
  .opal_data_frame(list(step = rep(seq_len(n_step), length(partitions)),
                        year = rep(cfg$calendar$year, length(partitions)),
                        partition = rep(partitions, each = n_step),
                        version = as.vector(version)), n_step * length(partitions))
}
