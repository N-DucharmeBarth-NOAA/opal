# The inputs of the new engine: time and data (#298) ----------------------------------
#
# dev/ENGINE-SPEC.md sections 3.1, 3.2 and 3.4. `.opal_engine_inputs()` (engine-inputs.R)
# calls the functions here: catch, index and composition records with their time (`step`,
# `fraction`), the accumulators, then the events in the order of the walk. The final
# tables name the event instead of the time.

# The key of an observation or a catch row in `timing`.
.opal_engine_time_key <- function(target, x) {
  .opal_key(target, x$year, x$month, x$season)
}

# The edges of bins from their lower and upper edges.
.opal_engine_edges <- function(lower, upper) c(lower, upper[length(upper)])

# TRUE for a weight: "weight" (already in the model's units) or a named mass unit.
.opal_engine_in_weight <- function(units) {
  units %in% c("weight", .opal_unit_names("mass"))
}

# Times that are equal but for rounding ----------------------------------------------

# `timing` with one value for the times of catch, indices and compositions that agree to
# 1e-9, so that sorting and keys see them as the same time (0.3 and 0.1 + 0.2): the start
# or end of the step (0 or 1), else the smallest of them. All other times stay exactly as
# they are. All steps together, because a catch row without a step holds for every step.
.opal_engine_times <- function(timing) {
  used <- timing$process %in% c("catch", "index", "composition")
  known <- sort(unique(c(timing$fraction[used], timing$fraction_end[used])))
  time <- known
  kept <- c(0, 1)
  for (i in seq_along(known)) {
    same <- kept[abs(kept - known[i]) <= 1e-9]
    if (length(same)) time[i] <- same[1] else kept <- c(kept, known[i])
  }
  if (identical(time, known)) return(timing)
  timing$fraction[used] <- time[match(timing$fraction[used], known)]
  timing$fraction_end[used] <- time[match(timing$fraction_end[used], known)]
  # A time can now be the end of the step, or an interval empty.
  .opal_check_event_times(timing)
  timing
}

# Catch ------------------------------------------------------------------------------

# The catch of each fleet, step and time in the model's units, by time and fleet. Steps
# before `first_catch_step` are included: the walk takes no catch there, but they say which
# fleets have catch (.opal_engine_accumulators()).
# A `timing` row that still is as opal_config() wrote it follows the catch method (R12):
# "continuous" takes the catch over the whole step. The other methods take it at fraction
# 0, as written; the times of "pope" come with that method (stage 6).
.opal_engine_catch <- function(cfg) {
  .opal_setup_check_catch_interval(cfg, .opal_abort)
  if (identical(.opal_setting(cfg, "catch_method"), "continuous")) {
    tm <- cfg$timing
    open <- tm$process == "catch" & is.na(tm$fraction_end)
    written <- ifelse(is.na(tm$year), tm$origin %in% c("default", "preset"),
                      tm$origin == "data") & tm$fraction == 0
    if (any(open & !written)) {
      .opal_abort("setup_catch_interval", sprintf(
        paste("`timing`: catch of '%s' has no fraction_end, but catch_method \"continuous\"",
              "takes the catch over an interval. Give fraction_end."),
        tm$target[open & !written][1]))
    }
    cfg$timing$fraction_end[open] <- 1
  }
  x <- .opal_catch_steps(cfg)
  units <- cfg$data$fleets$units[match(x$fleet, cfg$data$fleets$fleet)]
  in_weight <- .opal_engine_in_weight(units)
  for (u in setdiff(units, c("weight", "numbers"))) {
    k <- units == u
    x$value[k] <- if (in_weight[k][1]) {
      .opal_unit_to_biomass(x$value[k], u, .opal_setting(cfg, "mass_units"),
                            .opal_setting(cfg, "count_units"))
    } else .opal_unit_convert(x$value[k], u, .opal_setting(cfg, "count_units"))
  }
  o <- order(x$step, x$fraction, x$fleet, method = "radix")
  .opal_data_frame(list(step = x$step[o], fraction = x$fraction[o],
                        fraction_end = x$fraction_end[o], fleet = x$fleet[o],
                        catch = x$value[o], in_weight = in_weight[o]), length(o))
}

# The midpoint of the months of each row of `d`, in years.
.opal_engine_midpoint <- function(cfg, d) {
  .opal_row_timing(d[c("year", "month", "season")], cfg$data$seasons,
                   .opal_setting(cfg, "first_year"), .opal_setting(cfg, "dt"),
                   .opal_setting(cfg, "year_start_month"))$t
}

# Indices ----------------------------------------------------------------------------

# One row per index row used, in order of time and name, with its `step`, `fraction` and
# `value`. `creep_step` counts the rows of a series from 0.
.opal_engine_index_records <- function(cfg, inputs, rows) {
  d <- cfg$data$indices
  tm <- cfg$timing[cfg$timing$process == "index", , drop = FALSE]
  time <- match(.opal_engine_time_key(d$index, d), .opal_engine_time_key(tm$target, tm))
  lik <- cfg$likelihood[cfg$likelihood$component == "index", , drop = FALSE]
  fit <- match(d$index, lik$target)
  step <- tm$step[time]
  fraction <- tm$fraction[time]
  # Rows of one series at the same step and fraction are in order of their own time.
  # opal_data() accepts no two rows with the same midpoint; should there be some, month and
  # season keep their order from depending on that of the data.
  t <- .opal_engine_midpoint(cfg, d)
  k <- order(step, fraction, d$index, t, d$month, d$season, method = "radix")
  k <- k[!is.na(step[k]) & lik$use[fit[k]]]
  index <- d$index[k]
  position <- function(parameter) {
    r <- rows[rows$parameter == parameter, , drop = FALSE]
    r$position[match(index, r$target)]
  }
  .opal_data_frame(list(
    index = index, row = k, obs = seq_along(k), sd_log = d$sd_log[k], lambda = lik$lambda[fit[k]],
    selectivity = .opal_engine_selectivity_at(inputs, d$fleet[k], step[k]),
    # That of every partition: .opal_engine_check() stops on others.
    catchability = .opal_engine_version_at(inputs$version_index, "catchability", index, step[k],
                                           partition = 1L),
    in_weight = .opal_engine_in_weight(d$units[k]),
    creep_step = as.integer(stats::ave(seq_along(k), index, FUN = seq_along)) - 1L,
    creep = position("index_creep"), hyperstability = position("index_hyperstability"),
    extra_sd = position("index_extra_sd"),
    step = step[k], fraction = fraction[k], value = d$value[k]), length(k))
}

# Compositions -----------------------------------------------------------------------

# What the bins of a type's samples are compared with, in the samples' unit: `source`, the
# edges of the model's length bins (converted by the length-weight relationship for weight
# samples: a list of the `partitions` that share one and its edges, `value`, when they
# differ); `grid`, the model's own bins of the type (the length bins, or the weight bins
# of the `weight_bin_*` settings, or NULL), their `width`, and `tol`, below which two
# edges are the same.
.opal_engine_bin_grid <- function(cfg, inputs, type) {
  edges <- .opal_engine_edges(inputs$length_bins$lower, inputs$length_bins$upper)
  if (type == "length") {
    width <- .opal_setting(cfg, "length_bin_width")
    return(list(source = edges, grid = edges, width = width,
                tol = .opal_setting(cfg, "length_edge_tol", 1e-8 * width),
                units = .opal_setting(cfg, "length_units")))
  }
  # The relationship of each partition in step 1: .opal_engine_weight_bins_not_run() has those
  # that change.
  version <- .opal_engine_version_at(inputs$version_index, "length_weight", NA_character_, 1L,
                                     inputs$partitions$partition)
  source <- lapply(unique(version), function(v) {
    ab <- lapply(c("lw_a", "lw_b"), function(name) {
      r <- inputs$version_values
      inputs$constants[[name]][r$position[r$version == v & r$parameter == name]]
    })
    list(partitions = which(version == v), value = ab[[1]] * edges^ab[[2]])
  })
  narrowest <- min(vapply(source, function(x) min(diff(x$value)), 1))
  if (length(source) == 1L) source <- source[[1L]]$value
  width <- .opal_setting(cfg, "weight_bin_width")
  start <- .opal_setting(cfg, "weight_bin_start")
  list(source = source,
       grid = if (!is.null(width)) start + (0:.opal_setting(cfg, "weight_bin_count")) * width,
       width = width,
       tol = .opal_setting(cfg, "weight_edge_tol", 1e-8 * (width %||% narrowest)),
       units = .opal_setting(cfg, "mass_units"))
}

# As inputs$not_run: the bins of every weight sample are made with the relationships of step 1.
.opal_engine_weight_bins_not_run <- function(inputs) {
  v <- inputs$version_index
  if (any(v$quantity == "length_weight" & v$from_step > 1L)) {
    "weight compositions with a length-weight relationship that changes over the steps"
  }
}

# `x`, with every value within `tol` of a value of `to` replaced by the nearest one.
.opal_engine_snap <- function(x, to, tol) {
  for (i in which(!is.na(x))) {
    nearest <- to[which.min(abs(to - x[i]))]
    if (length(nearest) && abs(nearest - x[i]) <= tol) x[i] <- nearest
  }
  x
}

# The first and last of a sample's bins that `min_size` and `max_size` keep, and whether
# they keep none (`first` and `last` then give one bin, which "accumulate" pools all into).
# Also whether the sample's bins are the model's own (`native`), and the edges, those of a
# length sample snapped to the grid. `legacy`: the limits are for the model's own bins only,
# as in opal 0.2.0.
.opal_engine_kept_bins <- function(type, edges, own, tol, min_size, max_size, legacy) {
  n <- length(edges) - 1L
  native <- length(edges) == length(own) && all(abs(edges - own) <= tol)
  # Edges and limits that are a grid edge but for the tolerance are that edge, so that the
  # comparisons below are exact. Weight samples keep their own edges in the scheme, except
  # on the legacy preset's weight bins.
  on_grid <- .opal_engine_snap(edges, own, tol)
  if (type == "length" || (legacy && native)) edges <- on_grid
  first <- 1L
  last <- n
  if (native || !legacy) {
    # `min_size` and `max_size` are the lower edges of the first and last bin kept: of the
    # model's bins, or of the sample's own when the model has none of this type.
    limit <- .opal_engine_snap(c(min_size, max_size), own %||% edges, tol)
    if (!is.na(limit[1])) first <- sum(on_grid[-1L] <= limit[1]) + 1L
    if (!is.na(limit[2])) {
      last <- if (is.null(own)) sum(edges[-(n + 1L)] <= limit[2]) else {
        # The next edge of the grid: `max_size` plus the width can differ from it by rounding.
        sum(on_grid[-(n + 1L)] < own[which.min(abs(own - limit[2])) + 1L])
      }
    }
  }
  none <- first > last
  first <- min(first, n)
  list(first = first, last = max(last, first), none = none, native = native, edges = edges)
}

# How a sample with the bins `edges` is compared with the model (CONFIG-SPEC section
# 5.10): `first` and `last`, its bins from `min_size` to `max_size` (a bin that lies
# partly inside is kept whole); `none`, TRUE when there are none, which leaves the nearest
# bin, or no scheme under "truncate"; and the scheme that maps the model's length bins to
# them.
# The rule for fish outside them, `tails`, is
#   "accumulate"          observed and predicted fish go to the end bins;
#   "truncate"            observed and predicted fish are dropped;
#   "truncate_predicted"  opal 0.2.0's "truncate", legacy preset only: observed fish go to
#                         the end bins, predicted ones are dropped (#380).
# Under the legacy preset only samples on the model's own bins have a size range, and those
# by weight go through the model's weight bins, so that heavier fish are in none.
.opal_engine_scheme <- function(type, edges, grid, min_size, max_size, tails, legacy) {
  own <- grid$grid
  k <- .opal_engine_kept_bins(type, edges, own, grid$tol, min_size, max_size, legacy)
  none <- k$none
  if (tails == "truncate" && none) return(list(none = TRUE))
  first <- k$first
  last <- k$last
  native <- k$native
  edges <- k$edges
  kept <- edges[first:(last + 1L)]
  rebin <- function(source) {
    from <- kept
    if (tails == "accumulate") {
      ends <- range(if (legacy && native) own else source)
      from[1L] <- min(from[1L], ends[1L])
      from[length(from)] <- max(from[length(from)], ends[2L])
    }
    rebin_matrix(source, from)
  }
  # The bins of the sample are the same for all partitions; the share of a length bin that
  # falls into each is not.
  source <- grid$source
  list(first = first, last = last, none = none,
       scheme = list(type = type, edges = kept, tails = tails, rebin = if (is.list(source))
         lapply(source, function(x) replace(x, "value", list(rebin(x$value)))) else
           rebin(source)))
}

# The observed counts of one sample: `n`, the effective sample size, and `obs`, the counts
# scaled to it (proportions for the Dirichlet), with the constant `add_to_comp` where the
# data take it (R54). The legacy preset rounds the counts of the Dirichlet-multinomial; `before`
# has `n` and `obs` before that. NULL for a sample without fish, or whose n rounds to 0,
# unless `keep_zero`: the message on rounding needs these too.
.opal_engine_observed <- function(count, first, last, lik, tails, legacy, keep_zero = FALSE) {
  count <- if (tails == "truncate") count[first:last] else
    .opal_pool_composition(count, first, last)
  total <- sum(count)
  if (total == 0) return(NULL)
  n <- min(total, lik$n_cap, na.rm = TRUE) / lik$var_adjust
  empty <- sum(count == 0)
  add_constant <- function(p) (p + lik$add_to_comp) / sum(p + lik$add_to_comp)
  p <- count / total
  if (lik$distribution == "dirichlet_multinomial") {
    if (!legacy) return(list(n = n, obs = p * n))
    before <- list(n = n, obs = add_constant(p) * n)
    x <- .opal_integerize_composition(before$obs, n)
    if (x$size == 0L && !keep_zero) return(NULL)
    return(list(n = x$size, obs = x$counts, before = before))
  }
  p <- add_constant(p)
  if (lik$distribution == "multinomial") return(list(n = n, obs = p * n))
  list(n = n, obs = if (legacy) add_constant(p) else p, empty = empty)
}

# A message for each fleet and type whose samples have fish, but none inside the size range.
.opal_engine_message_outside <- function(samples, lik, fish, inside) {
  id <- .opal_key(samples$type, samples$fleet)
  for (g in unique(id[fish > 0])) {
    k <- which(id == g)
    if (sum(inside[k]) > 0) next
    r <- lik[k[1], ]
    range <- c(if (!is.na(r$min_size)) sprintf("min_size %s", format(r$min_size)),
               if (!is.na(r$max_size)) sprintf("max_size %s", format(r$max_size)))
    .opal_inform("setup_composition_outside", sprintf(
      "The %s compositions of '%s' have no fish inside the size range (%s): %s.",
      samples$type[k[1]], samples$fleet[k[1]], paste(range, collapse = ", "),
      if (r$tails == "truncate") "they are not used" else "all fish go to the end bins"))
  }
}

# Empty bins of the Dirichlet samples that count, by fleet and type; `lik` has the likelihood
# row of each sample. The density of a proportion of 0 is infinite or 0, so without a constant
# the objective has no value: an error. With one, a message: a Dirichlet reads the constant put
# there as a measurement (ENGINE-SPEC 13.1, 2026-12-24).
.opal_engine_message_empty <- function(records, samples, lik) {
  empty <- vapply(records, function(x) x$empty %||% 0L, 1L)
  sample <- vapply(records, `[[`, 1L, "sample")
  none <- lik$add_to_comp[sample] == 0
  counted <- empty > 0 & lik$lambda[sample] != 0
  count <- function(k) {
    text <- paste0(samples$type[sample[k]], " samples of '", samples$fleet[sample[k]], "'")
    # In the order of the samples, not of the alphabet, which differs between languages.
    n <- tapply(empty[k], factor(text, unique(text)), sum)
    .opal_enumerate(paste(n, "in the", names(n)), 10L)
  }
  if (any(counted & none)) {
    # opal_setup() goes on if the 0.2.0 engine has no empty bins (until #309).
    withRestarts(.opal_abort("setup_dirichlet_zero", paste0(
      "Dirichlet compositions have empty bins and add_to_comp is 0: ", count(counted & none),
      ". The likelihood of a proportion of 0 is not finite. Set add_to_comp above 0, or pool ",
      "the bins with min_size and max_size (tails = \"accumulate\") or wider bins.")),
      opal_empty_dirichlet = function() NULL)
    return(invisible(NULL))
  }
  if (!any(counted)) return(invisible(NULL))
  .opal_inform("setup_dirichlet_empty", paste0(
    "Dirichlet compositions have empty bins, which get the constant add_to_comp: ",
    count(counted), ". The Dirichlet reads it as a ",
    "measured proportion, so the weight of these samples depends on it. Pool the tails with ",
    "min_size and max_size (tails = \"accumulate\") or use wider bins, or choose add_to_comp ",
    "knowing this."))
}

# The set of partitions that each sample covers: those of its sex, over all areas and morphs,
# or all of them for a sample without a sex. NA for a sex that no partition has.
.opal_engine_sample_sets <- function(sex, inputs) {
  p <- inputs$partitions
  members <- lapply(sex, function(x) if (is.na(x)) p$partition else which(p$sex %in% x))
  has <- lengths(members) > 0L
  partition_sets <- .opal_engine_add_sets(inputs$partition_sets, members[has])
  list(partition_sets = partition_sets,
       partition_set = replace(match(members, partition_sets), !has, NA_integer_))
}

# As inputs$not_run: a female and a male sample of one fleet and type that the engine compares
# with the same numbers are one joint composition (CONFIG-SPEC 5.10, reservation R9; R60). Two
# separate ones would lose what they say about the sex ratio. The numbers are those of one
# snapshot, or the catch of the whole step. `samples` are those that are used, also without fish.
.opal_engine_joint_samples <- function(cfg, samples, catch, fished) {
  form <- .opal_engine_record_forms(cfg, samples, catch, fished)
  time <- .opal_key(samples$type, .opal_engine_accumulator_key(samples, form))
  if (length(intersect(time[samples$sex %in% "female"], time[samples$sex %in% "male"]))) {
    paste("joint compositions by sex: female and male samples of one fleet and type that are",
          "compared with the same numbers")
  }
}

# The message on rounding the Dirichlet-multinomial samples under the legacy preset, which is
# written for the data list of 0.2.0 (.opal_dm_rounding_message()): here from the `rounded`
# samples, with their row in `samples` and `lik`. Goes with that preset's rounding.
.opal_engine_message_rounding <- function(rounded, samples, lik, rows, cfg) {
  fleets <- cfg$data$fleets$fleet
  sample <- vapply(rounded, `[[`, 1L, "sample")
  # Samples with a weight of 0 are not fitted.
  counted <- lik$lambda[sample] != 0
  for (type in intersect(c("length", "weight"), samples$type[sample[counted]])) {
    prefix <- c(length = "lf", weight = "wf")[[type]]
    k <- which(counted & samples$type[sample] == type)
    k <- k[order(match(samples$fleet[sample[k]], fleets))]
    fleet <- match(samples$fleet[sample[k]], fleets)
    before <- lapply(rounded[k], `[[`, "before")
    obs <- lapply(before, `[[`, "obs")
    rule <- lik[match(.opal_key(type, fleets), .opal_key(samples$type, samples$fleet)), ]
    fields <- list(
      switch = 3L, fishery_f = unique(fleet), n_f = tabulate(match(fleet, unique(fleet))),
      fishery = fleet, n = vapply(before, `[[`, 1, "n"),
      n_int_fi = vapply(rounded[k], function(x) as.numeric(x$n), 1),
      # Every sample has bins of its own.
      rebin_s = list(), scheme = seq_along(k), nbins_i = lengths(obs),
      obs_flat = unlist(obs), obs_ints = unlist(lapply(rounded[k], `[[`, "obs")),
      addtocomp = rep(lik$add_to_comp[sample[k]], lengths(obs)), var_adjust = rule$var_adjust)
    data <- stats::setNames(fields, paste0(prefix, "_", names(fields)))
    data[[paste0("n_", prefix)]] <- length(k)
    theta <- rows[rows$parameter == paste0(type, "_comp_theta"), , drop = FALSE]
    estimated <- theta$estimate[match(fleets, theta$target)] %in% TRUE
    tau <- paste0("log_", prefix, "_tau")
    pars <- list(parameters = stats::setNames(list(estimated), tau),
                 map = stats::setNames(list(factor(ifelse(estimated, 1L, NA))), tau))
    .opal_dm_rounding_message(data, prefix, .opal_adapter_dm_fleets(
      prefix, pars, cfg, list(fleets = fleets), .opal_compositions_as_imported(cfg)))
  }
}

# The warning of opal 0.2.0 for `tails = "truncate"` (.opal_truncate_warning()), whose rule the
# legacy preset keeps. `fish` has a row per sample of `samples` and `lik` with its fish below
# the size range, above it, and all.
.opal_engine_message_truncate <- function(fish, samples, lik, cfg) {
  fleets <- as.character(cfg$data$fleets$fleet)
  for (type in intersect(c("length", "weight"), samples$type)) {
    k <- which(samples$type == type & lik$tails == "truncate")
    text <- .opal_informing(.opal_truncate_text(
      c(length = "lf", weight = "wf")[[type]], t(fish[k, , drop = FALSE]),
      match(samples$fleet[k], fleets), fleets, fitted = lik$lambda[k] != 0, direct = FALSE))
    if (!is.null(text)) .opal_warn("setup_truncate_tails", text)
  }
}

# One row per composition sample used, in order of time, fleet and type, with its `step`
# and `fraction`; the observations `comp_obs`; the `schemes`; `partition_sets` and `not_run`
# as above; and `samples`, those that are used, with or without fish.
.opal_engine_composition_records <- function(cfg, inputs, rows) {
  legacy <- identical(.opal_setting(cfg, "preset"), "legacy")
  d <- cfg$data$compositions
  id <- .opal_comp_sample(d)
  first <- which(!duplicated(id))
  s <- d[first, c("fleet", "type", "year", "month", "season", "sex"), drop = FALSE]
  tm <- cfg$timing[cfg$timing$process == "composition", , drop = FALSE]
  time <- match(.opal_engine_time_key(s$fleet, s), .opal_engine_time_key(tm$target, tm))
  s$step <- tm$step[time]
  s$fraction <- tm$fraction[time]
  s$component <- paste0(s$type, rep("_composition", nrow(s)))
  lik <- cfg$likelihood
  lik <- lik[match(paste(s$component, s$fleet), paste(lik$component, lik$target)), , drop = FALSE]
  s$form <- lik$form

  o <- order(id, d$bin_lower)
  bins <- split(o, id[o])
  schemes <- list()
  known <- list()
  records <- rounded <- list()
  # The fish of each sample, those inside its size range, and those below and above it.
  fish <- inside <- below <- above <- numeric(nrow(s))
  k <- order(s$step, s$fleet, s$type, s$fraction, .opal_engine_midpoint(cfg, s), s$month, s$season,
             s$sex, method = "radix")
  k <- k[!is.na(s$step[k]) & lik$use[k]]
  samples <- s[k, , drop = FALSE]
  unknown <- setdiff(samples$sex, c(inputs$partitions$sex, NA))
  not_run <- c(sprintf("samples of the sex '%s', which no partition has", unknown),
               if (any(s$type[k] == "weight")) .opal_engine_weight_bins_not_run(inputs))
  # Samples that are not used need no bins of the model.
  grids <- lapply(stats::setNames(nm = unique(s$type[k])), function(type) {
    .opal_engine_bin_grid(cfg, inputs, type)
  })
  for (i in k) {
    b <- bins[[i]]
    r <- lik[i, ]
    grid <- grids[[s$type[i]]]
    edges <- .opal_engine_edges(d$bin_lower[b], d$bin_upper[b])
    units <- d$bin_units[b[1]] %||% NA
    if (!is.na(units)) edges <- .opal_unit_convert(edges, units, grid$units)
    tails <- if (legacy && r$tails == "truncate") "truncate_predicted" else r$tails
    # In full precision: edges further apart than the tolerance are different bins.
    key <- paste(c(s$type[i], tails, sprintf("%.17g", c(r$min_size, r$max_size, edges))),
                 collapse = " ")
    if (!(key %in% names(known))) {
      x <- .opal_engine_scheme(s$type[i], edges, grid, r$min_size, r$max_size, tails, legacy)
      if (!is.null(x$scheme)) {
        # Samples with the same bins kept share a scheme, whatever their size range.
        same <- vapply(schemes, identical, logical(1), x$scheme)
        x$number <- if (any(same)) which(same) else length(schemes) + 1L
        schemes[[x$number]] <- x$scheme
      }
      known[key] <- list(x)
    }
    x <- known[[key]]
    count <- d$count[b]
    fish[i] <- sum(count)
    whole <- x$first == 1L && x$last == length(count)
    if (!x$none) inside[i] <- if (whole) fish[i] else sum(count[x$first:x$last])
    if (is.null(x$scheme)) next
    below[i] <- sum(count[seq_along(count) < x$first])
    above[i] <- sum(count[seq_along(count) > x$last])
    y <- .opal_engine_observed(count, x$first, x$last, r, tails, legacy, keep_zero = TRUE)
    if (is.null(y)) next
    y <- c(y, list(sample = i, scheme = x$number))
    if (!is.null(y$before)) rounded[[length(rounded) + 1L]] <- y
    # A sample whose n was rounded to 0 is left out.
    if (y$n > 0) records[[length(records) + 1L]] <- y
  }

  if (any(fish > 0 & inside == 0)) {
    .opal_engine_message_outside(s[k, , drop = FALSE], lik[k, , drop = FALSE], fish[k], inside[k])
  }

  if (legacy) {
    .opal_engine_message_truncate(cbind(below, above, fish)[k, , drop = FALSE],
                                  s[k, , drop = FALSE], lik[k, , drop = FALSE], cfg)
  }
  .opal_engine_message_empty(records, s, lik)
  .opal_engine_message_rounding(rounded, s, lik, rows, cfg)
  i <- vapply(records, `[[`, 1L, "sample")
  n <- vapply(records, function(x) as.numeric(x$n), 1)
  obs <- lapply(records, `[[`, "obs")
  end <- cumsum(lengths(obs))
  s <- s[i, , drop = FALSE]
  lik <- lik[i, , drop = FALSE]
  dirichlet <- lik$distribution == "dirichlet"
  # The cells with fish are enough (R31), but not for the Dirichlet.
  constants <- .opal_composition_constants(obs, n, dirichlet)
  parameter <- c(length = "length_comp_theta", weight = "weight_comp_theta")
  theta <- rows[rows$parameter %in% parameter, , drop = FALSE]
  dispersion <- theta$position[match(.opal_key(parameter[s$type], s$fleet),
                                     .opal_key(theta$parameter, theta$target))]
  dispersion[lik$distribution == "multinomial"] <- NA
  covers <- .opal_engine_sample_sets(s$sex, inputs)
  list(records = .opal_data_frame(list(
         record = seq_along(i), component = s$component, n = n,
         partition_set = covers$partition_set,
         scheme = vapply(records, `[[`, 1L, "scheme"),
         obs_start = end - lengths(obs) + 1L, obs_end = end,
         cells = constants$cells, log_norm = constants$log_norm, distribution = lik$distribution,
         constant = lik$add_to_comp,
         constant_form = rep(if (legacy) "numbers" else "proportions", length(i)),
         dispersion = dispersion,
         biology = .opal_engine_biology_at(inputs, s$step), lambda = lik$lambda,
         fleet = s$fleet, type = s$type, year = s$year, month = s$month, season = s$season,
         sex = s$sex, form = s$form, step = s$step, fraction = s$fraction), length(i)),
       comp_obs = as.numeric(unlist(obs)), schemes = schemes,
       partition_sets = covers$partition_sets, not_run = not_run, samples = samples)
}

# The expected compositions that the walk collects, one per fleet and time of a snapshot
# and one per fleet and step of a catch-weighted one (R17, R18). `accumulators` keep the
# `step` and `fraction` of the snapshots; `of_record` is the accumulator of each record.
# `catch` is the catch the walk takes, `fished` the fleets with any catch in the data.
.opal_engine_accumulators <- function(cfg, inputs, records, catch, fished) {
  form <- .opal_engine_record_forms(cfg, records, catch, fished, message = TRUE)
  time <- replace(records$fraction, form != "snapshot", NA)
  key <- .opal_engine_accumulator_key(records, form)
  k <- which(!duplicated(key))
  k <- k[order(records$step[k], records$fleet[k], time[k], method = "radix")]
  # A snapshot takes the fleet's selectivity of its step; a catch-weighted accumulator has
  # that of the removals.
  selectivity <- .opal_engine_selectivity_at(inputs, records$fleet[k], records$step[k])
  selectivity[form[k] != "snapshot"] <- NA
  list(accumulators = .opal_data_frame(list(
         accumulator = seq_along(k), fleet = records$fleet[k], form = form[k],
         selectivity = selectivity,
         step = records$step[k], fraction = time[k]), length(k)),
       of_record = match(key, key[k]))
}

# The accumulator that a sample of each `form` needs: that of its fleet, step and time, or, if
# catch-weighted, of its fleet and step.
.opal_engine_accumulator_key <- function(records, form) {
  .opal_key(records$step, records$fleet, replace(records$fraction, form != "snapshot", NA))
}

# The form of each of `records`, "snapshot" or "catch_weighted".
.opal_engine_record_forms <- function(cfg, records, catch, fished, message = FALSE) {
  if (identical(.opal_setting(cfg, "preset"), "legacy")) {
    # As 0.2.0: from the catch for every fleet that has some in any step.
    if (message) {
      .opal_engine_message_no_catch(records[records$fleet %in% fished, , drop = FALSE], catch,
                                    sum(records$lambda != 0), cfg)
    }
    c("snapshot", "catch_weighted")[1L + (records$fleet %in% fished)]
  } else {
    .opal_engine_composition_form(records, catch, message)
  }
}

# The warning of opal 0.2.0 for samples in steps without catch, which the legacy preset compares
# with a flat composition: those of `records`, of the `total` samples that count.
.opal_engine_message_no_catch <- function(records, catch, total, cfg) {
  fleets <- as.character(cfg$data$fleets$fleet)
  without <- records$lambda != 0 & !(.opal_key(records$fleet, records$step) %in%
                                       .opal_key(catch$fleet, catch$step))
  found <- data.frame(type = records$type, fleet = match(records$fleet, fleets),
                      step = records$step)[without, , drop = FALSE]
  text <- .opal_informing(.opal_compositions_without_catch_text(
    list(samples = found, total = total), fleets, cfg$calendar))
  if (!is.null(text)) .opal_warn("composition_no_catch", text)
}

# The form of each record under the default preset (R18): "auto" is catch-weighted when the
# fleet takes its catch of the step in several pulses or over an interval. Without catch in
# the step it is a snapshot, whatever the row asks for; with `message` the user hears it.
.opal_engine_composition_form <- function(records, catch, message = TRUE) {
  at <- .opal_key(catch$fleet, catch$step)
  key <- .opal_key(records$fleet, records$step)
  spread <- key %in% at[duplicated(at) | !is.na(catch$fraction_end)]
  asked <- records$form %in% "catch_weighted"
  refused <- asked & !(key %in% at)
  group <- .opal_key(records$type, records$fleet)
  for (g in if (message) unique(group[refused])) {
    k <- which(refused & group == g)
    one <- length(k) == 1L
    .opal_inform("setup_composition_snapshot", sprintf(
      paste("%d %s composition %s of '%s' %s for form \"catch_weighted\" in steps where the",
            "fleet has no catch (first: step %d); %s compared with the numbers at age times the",
            "fleet's selectivity."),
      length(k), records$type[k[1]], if (one) "sample" else "samples", records$fleet[k[1]],
      if (one) "asks" else "ask", min(records$step[k]), if (one) "it is" else "they are"))
  }
  auto <- !asked & !(records$form %in% "snapshot")
  c("snapshot", "catch_weighted")[1L + ((asked & !refused) | (auto & spread))]
}

# The columns of a table of records without the ones that are only used on the way.
.opal_engine_drop_time <- function(columns) {
  columns <- columns[!(names(columns) %in% c("step", "fraction", "value", "form"))]
  .opal_data_frame(columns, length(columns[[1L]]))
}

# Events -----------------------------------------------------------------------------

# The kinds of events in the order they run at one time (R10): before the end of the step,
# and at its end (fraction 1).
.opal_engine_event_order <- list(
  within = c("settlement", "spawning", "index", "snapshot", "removal", "survival"),
  end = c("ageing", "spawning", "settlement", "terminal"))

# The events in the order the walk runs them. `index`, `accumulators` and `catch` have the
# times of their rows. Spawning and settlement are at the end of the step, the only time
# setup accepts until stage 7.
.opal_engine_events <- function(inputs, index, accumulators, catch) {
  .opal_engine_check_intervals(index, accumulators, catch)
  n <- nrow(inputs$steps)
  steps <- seq_len(n)
  snapshot <- which(accumulators$form == "snapshot")
  removal <- which(!duplicated(paste(catch$step, catch$fraction)))
  event <- function(kind, step, fraction = rep(1, length(step)), ref = rep(NA, length(step)),
                    end = rep(NA_real_, length(step))) {
    .opal_data_frame(list(step = step, fraction = fraction, fraction_end = end,
                          kind = rep(kind, length(step)), ref = as.integer(ref)), length(step))
  }
  e <- rbind(
    event("index", index$step, index$fraction, index$obs),
    event("snapshot", accumulators$step[snapshot], accumulators$fraction[snapshot], snapshot),
    event("removal", catch$step[removal], catch$fraction[removal], removal,
          catch$fraction_end[removal]),
    event("ageing", steps),
    # The first record is the initial state, at the end of step 0.
    event("spawning", c(0L, steps), ref = c(0L, steps) + 1L),
    event("settlement", steps, ref = steps),
    event("terminal", n))
  survival <- .opal_engine_survival(n, e$step, e$fraction, e$fraction_end)
  e <- rbind(e, event("survival", survival$step, survival$start, end = survival$end))
  rank <- ifelse(e$fraction < 1, match(e$kind, .opal_engine_event_order$within),
                 match(e$kind, .opal_engine_event_order$end))
  e <- e[order(e$step, e$fraction, rank, e$ref), , drop = FALSE]
  biology <- rep(NA_integer_, nrow(e))
  uses <- !(e$kind %in% c("ageing", "settlement", "terminal"))
  biology[uses] <- .opal_engine_biology_at(inputs, pmax(e$step[uses], 1L))
  # A removal over an interval applies its natural mortality to the fished numbers.
  owned <- paste(e$step, e$fraction)[e$kind == "removal" & !is.na(e$fraction_end)]
  fished <- ifelse(e$kind == "survival", !(paste(e$step, e$fraction) %in% owned), NA)
  .opal_data_frame(c(list(event = seq_len(nrow(e))), as.list(e),
                     list(biology = biology, fished = fished)), nrow(e))
}

# The intervals from each time of a step at which something happens to the next, which
# cover every step from 0 to 1 (R11).
.opal_engine_survival <- function(n_step, step, fraction, fraction_end) {
  step <- c(seq_len(n_step), step, step)
  time <- c(rep(0, n_step), fraction, fraction_end)
  k <- which(step >= 1L & time < 1 & !duplicated(paste(step, time)))
  k <- k[order(step[k], time[k])]
  step <- step[k]
  time <- time[k]
  last <- c(step[-1L] != step[-length(step)], TRUE)
  list(step = step, start = time, end = ifelse(last, 1, c(time[-1L], NA)))
}

# Nothing happens inside the interval of a removal, and the removals of one time have the
# same one (R12).
.opal_engine_check_intervals <- function(index, accumulators, catch) {
  owner <- which(!is.na(catch$fraction_end))
  if (!length(owner)) return(invisible(NULL))
  snapshot <- accumulators[accumulators$form == "snapshot", , drop = FALSE]
  process <- rep(c("index", "composition", "catch"), c(nrow(index), nrow(snapshot), nrow(catch)))
  target <- c(index$index, snapshot$fleet, catch$fleet)
  step <- c(index$step, snapshot$step, catch$step)
  fraction <- c(index$fraction, snapshot$fraction, catch$fraction)
  for (k in owner) {
    a <- catch$fraction[k]
    b <- catch$fraction_end[k]
    inside <- which(step == catch$step[k] & fraction > a & fraction < b)
    if (length(inside)) {
      i <- inside[1]
      .opal_abort("setup_catch_interval", sprintf(
        paste("`timing`: %s of '%s' at fraction %s of step %d lies inside the interval %s to %s",
              "of the catch of '%s'. Move it to %s or %s."),
        process[i], target[i], format(fraction[i]), step[i], format(a), format(b),
        catch$fleet[k], format(a), format(b)))
    }
    same <- catch$step == catch$step[k] & catch$fraction == a
    if (!all(catch$fraction_end[same] %in% b)) {
      .opal_abort("setup_catch_interval", sprintf(
        paste("`timing`: the catch of %s at fraction %s of step %d has different fraction_end",
              "(%s). Give them the same."),
        .opal_enumerate(catch$fleet[same], quote = TRUE), format(a), catch$step[k],
        .opal_enumerate(catch$fraction_end[same])))
    }
  }
}

# The number of the event of `kind` at each step and time.
.opal_engine_event_at <- function(events, kind, step, fraction) {
  k <- which(events$kind == kind)
  events$event[k[match(paste(step, fraction), paste(events$step[k], events$fraction[k]))]]
}

# The catch that each removal event takes. `accumulator`: the catch-weighted composition of
# the fleet and step.
.opal_engine_removals <- function(inputs, catch, accumulators) {
  weighted <- accumulators[accumulators$form == "catch_weighted", , drop = FALSE]
  .opal_data_frame(list(
    event = .opal_engine_event_at(inputs$events, "removal", catch$step, catch$fraction),
    fleet = catch$fleet, catch = catch$catch, in_weight = catch$in_weight,
    selectivity = .opal_engine_selectivity_at(inputs, catch$fleet, catch$step),
    accumulator = weighted$accumulator[match(.opal_key(catch$fleet, catch$step),
                                             .opal_key(weighted$fleet, weighted$step))]),
    nrow(catch))
}

# The accumulators with the first and last event that add to them: NA when none does.
.opal_engine_accumulator_events <- function(events, removals, accumulators) {
  snapshot <- which(events$kind == "snapshot")
  event <- c(events$event[snapshot], removals$event)
  accumulator <- factor(c(events$ref[snapshot], removals$accumulator), accumulators$accumulator)
  added <- split(event, accumulator)
  at <- function(f) {
    vapply(added, function(x) if (length(x)) f(x) else NA_integer_, 1L, USE.NAMES = FALSE)
  }
  .opal_data_frame(c(accumulators[c("accumulator", "fleet", "form", "selectivity")],
                     list(open = at(min), close = at(max))), nrow(accumulators))
}

# Recruitment ------------------------------------------------------------------------

# The recruits of each step (R34: the step of their spawning), with the row of the
# deviation map and the bias adjustment: 1 without a row, as in 0.2.0. `spawning_record`
# is the record of the spawning output that they come from, here the latest one before
# them; the engine reads the column and does not look for it, so a delay or a pool
# (stage 7) changes this function only.
# With several rows, which .opal_engine_not_run() names, the table is that of the first.
.opal_engine_settlement <- function(cfg, inputs, rows) {
  events <- inputs$events[inputs$events$kind == "settlement", , drop = FALSE]
  n <- nrow(events)
  spawning <- inputs$events[inputs$events$kind == "spawning", , drop = FALSE]
  r <- cfg$recruitment[1L, , drop = FALSE]
  bias <- rows[rows$parameter == "recruitment_bias_adjustment", , drop = FALSE]
  b <- bias$init[match(events$step, bias$index)]
  .opal_data_frame(list(
    settlement = seq_len(n), event = events$event, step = events$step,
    spawning_record = spawning$ref[findInterval(events$event, spawning$event)],
    deviation = seq_len(n),
    pool = rep(match(r$pool, sort(unique(cfg$spawning$pool), method = "radix")), n),
    partition_set = rep(match(r$group, names(inputs$partition_sets)), n),
    share = rep(r$share, n), bias_adjustment = ifelse(is.na(b), 1, b)), n)
}

# M and r0 of `rdev = r0 + M z` (R33): the identity until #361. A step without a row of
# `recruitment_deviation` has no entry, so its deviation is 0.
.opal_engine_deviation_map <- function(settlement, rows) {
  deviation <- rows[rows$parameter == "recruitment_deviation", , drop = FALSE]
  column <- deviation$position[match(settlement$step, deviation$index)]
  k <- which(!is.na(column))
  list(entries = .opal_data_frame(list(
         row = settlement$deviation[k], column = column[k],
         weight = rep(1, length(k))), length(k)),
       r0 = rep(0, nrow(settlement)))
}
