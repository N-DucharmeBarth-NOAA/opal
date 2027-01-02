# summary.opal_config() (#244; gap review A13) ---------------------------------------------
#
# What the configuration will run, per fleet and index, in the user's terms:
# selectivity forms and versions, mirrors, catchability, likelihood use and
# weights, the number of estimated parameters, settings changed from
# opal_config()'s defaults, and the length grid.

# opal_config()'s default values of the settings that do not depend on the
# data (CONFIG-SPEC section 5.2); the calendar, grid and unit settings are
# shown separately, length_grid_tails and catchability_unit go by the preset
# (.opal_setting_of_preset()), min_age is one step, and growth_first_age is in an
# import only. A test checks these against opal_config().
.opal_settings_defaults <- list(
  first_catch_step = 1L, catch_method = "harvest_rate", catch_newton_steps = 3L, f_cap = 2,
  catch_penalty_cv = 0.05, catch_spread_warning = 1 / 6, biology_timing = "auto",
  biology_grid_months = 1L, composition_require_aligned = FALSE, growth_plus_group = "none",
  initial_state = "equilibrium", prior_mapped_only = FALSE,
  average_catchability = "auto")

#' Summarise a configuration
#'
#' `summary()` of an [opal_config()] shows what the configuration will run:
#' per fleet, its selectivity (component, form and versions, and the fleets
#' it shares them with), and the use and weight of its compositions; per
#' index series, its fleet, catchability form and versions, and its
#' likelihood use and weight; the number of estimated parameters, fixed
#' effects and random effects separately (elements sharing a `share` label
#' count once); the settings changed from
#' [opal_config()]'s defaults; and the calendar and length grid.
#'
#' @param object An `opal_config` object.
#' @param x A `summary.opal_config` object.
#' @param ... Unused.
#' @return `summary()`: a `summary.opal_config` list with `fleets`,
#'   `indices`, `selectivity` (one row per version with parametric
#'   selectivity: its slots by name in natural units, estimated ones starred,
#'   with priors, and the derived quantity such as `L95` or `peak2`) (data frames), `n_estimated` (fixed effects), `n_random`
#'   (random effects), `settings` (a data frame of the
#'   non-default settings), `calendar` and `length_grid` (text), and
#'   `fecundity` (text, only when it is opal's default, the weight).
#' @seealso [opal_config()]
#' @examples
#' dat <- opal_data(
#'   fleets = data.frame(fleet = c("longline", "purse_seine"),
#'                       type = "fishery", units = "t"),
#'   catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
#'                      year = rep(2001:2003, 2),
#'                      value = c(120, 135, 110, 50, 60, 55), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2003, value = c(1.2, 1, 0.9), sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#' cfg <- vary(cfg, "selectivity_length", "purse_seine", by = by_mirror("longline"))
#' summary(cfg)
#' @export
summary.opal_config <- function(object, ...) {
  cfg <- object
  vm <- cfg$version_map
  v <- cfg$versions
  lk <- cfg$likelihood
  describe <- function(quantity, target) {
    versions <- .opal_target_versions(cfg, quantity, target)
    forms <- v$form[v$quantity == quantity][match(versions, v$version[v$quantity == quantity])]
    list(versions = versions, forms = forms)
  }
  text <- function(x) if (length(x)) paste(unique(x), collapse = ", ") else NA_character_
  shared_with <- function(quantity, target, versions) {
    users <- unique(vm$target[vm$quantity == quantity & vm$version %in% versions])
    text(setdiff(users[!is.na(users)], target))
  }
  weight <- function(component, target) {
    r <- lk[lk$component == component & !is.na(lk$target) & lk$target == target, , drop = FALSE]
    if (!nrow(r)) return(NA_character_)
    paste(ifelse(r$use, sprintf("lambda %s", format(r$lambda)), "not used"),
          ifelse(is.na(r$distribution), "", paste0(", ", r$distribution)),
          ifelse(!is.na(r$var_adjust) & r$var_adjust != 1,
                 sprintf(", var_adjust %s", format(r$var_adjust)), ""),
          ifelse(r$group != .opal_default_group, sprintf(" (%s)", r$group), ""),
          sep = "", collapse = "; ")
  }
  fleets <- .opal_config_fleets(cfg)
  per_fleet <- lapply(fleets, function(f) {
    active <- character()
    versions <- character()
    shared <- character()
    for (q in c("selectivity_length", "selectivity_age")) {
      d <- describe(q, f)
      on <- d$forms != "none"
      if (any(on)) {
        active <- c(active, sprintf("%s: %s", sub("selectivity_", "", q),
                                    text(d$forms[on])))
        versions <- c(versions, d$versions[on])
        s <- shared_with(q, f, d$versions[on])
        if (!is.na(s)) shared <- c(shared, s)
      }
    }
    data.frame(fleet = f, type = cfg$data$fleets$type[match(f, fleets)],
               selectivity = if (length(active)) paste(active, collapse = "; ") else "none",
               versions = text(versions), shared_with = text(shared),
               length_composition = weight("length_composition", f),
               weight_composition = weight("weight_composition", f))
  })
  fleet_table <- do.call(rbind, per_fleet)
  if (is.null(fleet_table)) fleet_table <- data.frame()
  indices <- .opal_config_indices(cfg)
  index_table <- do.call(rbind, lapply(indices, function(i) {
    d <- describe("catchability", i)
    data.frame(index = i,
               fleet = text(cfg$data$indices$fleet[cfg$data$indices$index == i]),
               catchability = text(d$forms), versions = text(d$versions),
               likelihood = weight("index", i))
  }))
  if (is.null(index_table)) index_table <- data.frame()
  p <- cfg$parameters
  count <- function(est) {
    sum(is.na(est$share)) +
      nrow(unique(est[!is.na(est$share), c("quantity", "parameter", "share"), drop = FALSE]))
  }
  est <- .opal_setup_effective_estimate(cfg)   # as opal_setup() counts them
  n_estimated <- count(p[est & !p$random, , drop = FALSE])
  n_random <- count(p[est & p$random, , drop = FALSE])
  s <- cfg$settings
  changed <- vapply(seq_len(nrow(s)), function(i) {
    d <- switch(s$setting[i],
                length_grid_tails = ,
                catchability_unit = .opal_setting_of_preset(cfg, s$setting[i]),
                min_age = .opal_setting(cfg, "dt"),
                growth_first_age = NA,
                .opal_settings_defaults[[s$setting[i]]])
    !is.na(s$target[i]) || (!is.null(d) && !identical(s$value[[i]], d))
  }, logical(1))
  settings <- s[changed, c("setting", "target"), drop = FALSE]
  settings$value <- vapply(s$value[changed], function(x) format(x), character(1))
  row.names(settings) <- NULL
  setting <- function(name) .opal_setting(cfg, name)
  dt <- setting("dt")
  calendar <- sprintf("model years %d-%d, dt = %s (%d steps)%s", setting("first_year"),
                      setting("last_year"), format(dt, digits = 4), nrow(cfg$calendar),
                      if (setting("year_start_month") != 1L)
                        sprintf(", years start in %s", month.name[setting("year_start_month")])
                      else "")
  start <- setting("length_bin_start")
  grid <- if (is.null(start)) "none (no length compositions; set with opal_config(length_bins = ), or from growth with opal_config(biology = ))" else
    sprintf("%s-%s %s by %s (%d bins)", format(start),
            format(start + setting("length_bin_count") * setting("length_bin_width")),
            setting("length_units"), format(setting("length_bin_width")),
            setting("length_bin_count"))
  structure(list(fleets = fleet_table, indices = index_table, n_estimated = n_estimated,
                 n_random = n_random, selectivity = .opal_sel_describe(cfg),
                 settings = settings, calendar = calendar, length_grid = grid,
                 fecundity = .opal_fecundity_text(cfg)),
            class = "summary.opal_config")
}

#' @rdname summary.opal_config
#' @export
print.summary.opal_config <- function(x, ...) {
  cat("<opal_config> summary\n")
  cat(sprintf("Calendar: %s\n", x$calendar))
  cat(sprintf("Length grid: %s\n", x$length_grid))
  if (!is.null(x$fecundity)) cat(sprintf("Fecundity: %s\n", x$fecundity))
  cat("\nFleets\n")
  if (nrow(x$fleets)) print(x$fleets, row.names = FALSE) else cat("  none\n")
  if (!is.null(x$selectivity) && nrow(x$selectivity)) {
    cat("\nSelectivity (natural units; * estimated)\n")
    for (i in seq_len(nrow(x$selectivity))) {
      s <- x$selectivity[i, ]
      cat(sprintf("  %s (%s; %s): %s%s\n", s$version, s$form, s$fleets, s$slots,
                  if (nzchar(s$derived)) paste0("; ", s$derived) else ""))
    }
  }
  cat("\nIndices\n")
  if (nrow(x$indices)) print(x$indices, row.names = FALSE) else cat("  none\n")
  cat(sprintf("\nEstimated parameters: %d fixed effects, %d random effects\n", x$n_estimated,
              x$n_random))
  cat("Settings changed from the defaults:")
  if (nrow(x$settings)) {
    cat("\n")
    print(x$settings, row.names = FALSE)
  } else cat(" none\n")
  invisible(x)
}
