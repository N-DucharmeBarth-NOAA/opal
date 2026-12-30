# init_from() by name (#301) ------------------------------------------------------------
#
# A fit of the new engine has its values in the order of the names of versions and fleets, and
# its configuration can be of another calendar, or have other versions, than the one that is
# to start from it. So each value goes to the row of the same name: the same version, fleet or
# index, slot, year and step, or age (CONFIG-SPEC 5.12a). A fit of 0.2.0's engine goes this
# way too where the rows of `cfg` are not those of the fit; otherwise its values are placed by
# position (init_from(), R/opal-legacy.R), which gives the same rows.

# `cfg` with the values of `fit`, an opal_obj with names, as `init`.
.opal_init_by_name <- function(cfg, fit) {
  before <- cfg
  from <- .opal_named_values(fit)
  to <- .opal_init_rows(cfg)
  at <- match(.opal_element_key(to), .opal_element_key(from))
  k <- which(!is.na(at))
  row <- to$row[k]
  old <- cfg$parameters$init[row]
  new <- from$natural[at[k]]
  # The way to the engine's scale and back changes last digits. A location is the grid's mean
  # plus a part of its SD, so its rounding is relative to these.
  size <- pmax(abs(old), ifelse(is.na(to$mu[k]), 0, abs(to$mu[k]) + to$s[k]), na.rm = TRUE)
  changed <- is.na(old) | abs(new - old) > 1e-12 * size
  cfg$parameters$init[row[changed]] <- new[changed]
  cfg$parameters$origin[row[changed]] <- "user"

  .opal_init_inform_clamped(from[at[k], , drop = FALSE])
  .opal_init_inform_fixed(before, cfg)
  .opal_init_inform_lost(cfg, fit, from[-stats::na.omit(c(at, nrow(from) + 1L)), , drop = FALSE])
  .opal_init_inform_kept(to$label[is.na(at) & cfg$parameters$estimate[to$row]])
  .opal_init_inform_bias(cfg, fit)
  cfg
}

# The rows of `cfg` that take a value of a fit, by name, with their number in the table (`row`).
.opal_init_rows <- function(cfg) {
  rows <- .opal_estimated_rows(cfg, .opal_engine_versions(cfg))
  cbind(.opal_row_elements(rows, cfg), row = rows$row)
}

# Whether the values of `fit`, one of 0.2.0's engine, go to the same rows of `cfg` by position
# as by name, and in the same units: the grid of a selectivity is part of these. `row_at` is a
# function(name, n) with the rows of a vector of the engine by position. A fit without names
# has only positions.
.opal_init_same_rows <- function(cfg, fit, row_at) {
  ctx <- .opal_names_context(fit, .opal_sel_fit_context(fit))
  e <- .opal_fit_elements(fit, ctx)
  to <- .opal_init_rows(cfg)
  # One value for several indices has no row of its own by name.
  for (name in unique(e$block[!is.na(e$parameter) & is.na(e$also)])) {
    b <- e[e$block == name, , drop = FALSE]
    row <- row_at(name, nrow(b))
    used <- !(b$kind %in% "unused")
    at <- match(.opal_element_key(b), .opal_element_key(to))
    if (length(row) != nrow(b) || !identical(row[used], to$row[at][used])) return(FALSE)
    if (!isTRUE(all.equal(b[used, c("mu", "s")], to[at[used], c("mu", "s")],
                          check.attributes = FALSE))) return(FALSE)
  }
  TRUE
}

# Every element of a fit by name, fixed and random ones too, with its value in table units
# (`natural`). Fleets of 0.2.0's engine that share a version have the same values: one row.
.opal_named_values <- function(fit) {
  .opal_init_parameter_list(fit)
  ctx <- .opal_names_context(fit, .opal_sel_fit_context(fit))
  e <- .opal_fit_elements(fit, ctx)
  e <- e[!is.na(e$parameter) & !(e$kind %in% "unused"), , drop = FALSE]
  e <- e[!duplicated(.opal_element_key(e)), , drop = FALSE]
  e$beyond <- !is.na(e$kind)
  e$beyond[e$beyond] <- .opal_sel_beyond(e$value[e$beyond], e$kind[e$beyond])
  k <- !is.na(e$kind)
  e$value[k] <- .opal_sel_clamp(e$value[k], e$kind[k])
  e$natural <- .opal_table_values(e, ctx$dt)$estimate
  e
}

# What says that two elements, perhaps of different models, are the same quantity. A place in
# time or age is a year or an age, not the number of a step: those differ between calendars.
.opal_element_key <- function(e) {
  place <- ifelse(is.na(e$year) & is.na(e$age) & is.na(e$slot), e$index, NA)
  .opal_key(e$quantity, e$parameter, e$version, e$target, e$group, e$slot, e$kind, place, e$year,
            e$step_in_year, signif(e$age, 8))
}

# Messages --------------------------------------------------------------------------------

.opal_init_inform_clamped <- function(placed) {
  beyond <- placed[placed$beyond, , drop = FALSE]
  if (!nrow(beyond)) return(invisible())
  .opal_inform("config_selectivity_clamped", sprintf(paste(
    "init_from(): selectivity values beyond the range that their natural unit can express were",
    "set to its limit: %s."), .opal_enumerate(beyond$label, 10L)))
}

# The values of the fit for which `cfg` has no row. Those that a verb can make rows for are
# named with the call, as for a fit of 0.2.0's engine.
.opal_init_inform_lost <- function(cfg, fit, lost) {
  # A deviation of 0 is what the model takes without a row.
  lost <- lost[!(lost$parameter %in% c("recruitment_deviation", "initial_deviation") &
                   lost$value == 0), , drop = FALSE]
  theta <- c(length_comp_theta = "length", weight_comp_theta = "weight")
  distribution <- lapply(theta, .opal_fit_distribution, fit = fit)
  unused <- vapply(lost$parameter, function(p) p %in% names(theta) &&
                     distribution[[p]] == "multinomial", NA)
  lost <- lost[!unused, , drop = FALSE]
  if (!nrow(lost)) return(invisible())
  p <- cfg$parameters
  addable <- vapply(seq_len(nrow(lost)), function(i) {
    parameter <- lost$parameter[i]
    switch(parameter,
           initial_f = lost$target[i] %in% .opal_config_fisheries(cfg),
           initial_deviation = !any(p$parameter == parameter),
           length_comp_theta = , weight_comp_theta =
             lost$target[i] %in% .opal_used_compositions(cfg, theta[[parameter]]),
           FALSE)
  }, NA)
  if (any(addable)) {
    items <- lapply(split(lost[addable, ], lost$parameter[addable]), function(x) {
      c(list(name = .opal_engine_name(x$parameter[1L])),
        as.list(x[c("version", "target", "index")]),
        list(parameter = x$parameter[1L], by_name = TRUE))
    })
    # The number that .opal_init_calls() reads for the distribution of the fit.
    code <- function(d) match(d, c("multinomial", "dirichlet", "dirichlet_multinomial"))
    .opal_init_message(cfg, unname(items),
                       list(lf_switch = code(distribution$length_comp_theta),
                            wf_switch = code(distribution$weight_comp_theta)))
  }
  if (any(!addable)) {
    .opal_inform("init_from_no_rows", sprintf(paste(
      "init_from(): `cfg` has no row of the same version, fleet or index, slot, year or age for",
      "some values of the fit, so these are not carried over: %s. See ?init_from."),
      .opal_enumerate(lost$label[!addable], 10L)))
  }
}

# The distribution of the `type` ("length" or "weight") compositions of a fit; "multinomial",
# which has no dispersion, when there are none.
.opal_fit_distribution <- function(type, fit) {
  data <- .opal_counted(.opal_term_data(fit)[[paste0(type, "_composition")]])
  c(data$distribution, "multinomial")[1L]
}

# The fixed values of `before` that a fit has replaced in `after`. The bias adjustments, which
# go with their deviations, have a message of their own.
.opal_init_inform_fixed <- function(before, after) {
  old <- before$parameters$init
  new <- after$parameters$init
  fixed <- !before$parameters$estimate & !(before$parameters$parameter %in% .opal_engine_in_tables)
  row <- which(fixed & abs(new - old) > 1e-8 * pmax(abs(old), abs(new)))
  if (!length(row)) return(invisible())
  to <- .opal_init_rows(before)
  label <- to$label[match(row, to$row)]
  .opal_inform("init_from_fixed", sprintf(paste(
    "init_from(): the values of the fit replace fixed values of `cfg`: %s. To keep those of `cfg`:",
    "start <- init_from(cfg, fit); k <- !cfg$parameters$estimate;",
    "start$parameters$init[k] <- cfg$parameters$init[k]"),
    .opal_enumerate(sprintf("%s (%s, was %s)", label, signif(new[row], 6), signif(old[row], 6)),
                    10L)))
}

.opal_init_inform_kept <- function(labels) {
  if (!length(labels)) return(invisible())
  .opal_inform("init_from_no_values", sprintf(paste(
    "init_from(): the fit has no value for some parameters that `cfg` estimates, which keep",
    "their `init`: %s."), .opal_enumerate(labels, 10L)))
}

# The bias adjustments stay as they are in `cfg` (#373): said where those of the fit are
# others, because a fixed deviation then stands for another recruitment.
.opal_init_inform_bias <- function(cfg, fit) {
  own <- .opal_bias_by_time(cfg)
  theirs <- .opal_fit_bias(fit)
  both <- intersect(names(own), names(theirs))
  differ <- both[abs(own[both] - theirs[both]) > 1e-8]
  if (!length(differ)) return(invisible())
  .opal_inform("init_from_bias_kept", sprintf(paste(
    "init_from(): the bias adjustment is not taken from the fit, and %d of its values differ from",
    "those of `cfg` (first: %s). The objective of `cfg` at its start is then not that of the fit.",
    "Set them with parameter_values(cfg, \"recruitment_bias_adjustment\", init = ) or",
    "\"initial_bias_adjustment\"."), length(differ), differ[1L]))
}

# The bias adjustments of the rows of a configuration, named by year or age.
.opal_bias_by_time <- function(cfg) {
  p <- cfg$parameters
  of <- function(parameter) p[p$parameter == parameter, c("index", "init"), drop = FALSE]
  recruitment <- of("recruitment_bias_adjustment")
  initial <- of("initial_bias_adjustment")
  .opal_named_bias(recruitment$index, recruitment$init, initial$index, initial$init,
                   cfg$calendar, .opal_setting(cfg, "min_age"), .opal_setting(cfg, "dt"))
}

# Those that a fit used, with the same names: also where its configuration has no rows. A fit of
# 0.2.0's engine that was not made from a configuration gives no names.
.opal_fit_bias <- function(fit) {
  if (.opal_is_v7(fit)) {
    cfg <- fit[["config"]]
    recruitment <- fit[["engine_inputs"]]$settlement
    initial <- fit[["engine_inputs"]]$initial_ages
    return(.opal_named_bias(recruitment$step, recruitment$bias_adjustment, initial$age_class,
                            initial$bias_adjustment, cfg$calendar,
                            .opal_setting(cfg, "min_age"), .opal_setting(cfg, "dt")))
  }
  # Without them in its data, 0.2.0's engine takes 1 for recruitment and 0 for the initial ages
  # (get_recruitment_prior()).
  d <- .opal_data_of(fit)
  recruitment <- as.vector(d$bias_adj_y %||% rep(1, d$n_year))
  initial <- as.vector(d$init_bias_adj_a %||% rep(0, d$n_age))
  ctx <- .opal_names_context(fit)
  if (is.null(ctx)) return(c(recruitment, initial))
  .opal_named_bias(seq_along(recruitment), recruitment, seq_along(initial), initial,
                   ctx$calendar, ctx$min_age * ctx$dt, ctx$dt)
}

.opal_named_bias <- function(step, recruitment, age_class, initial, calendar, min_age, dt) {
  at <- match(step, calendar$step)
  stats::setNames(c(recruitment, initial), c(
    paste("recruitment", calendar$year, calendar$step_in_year)[at],
    sprintf("initial age %s", signif(min_age + (age_class - 1) * dt, 8))))
}
