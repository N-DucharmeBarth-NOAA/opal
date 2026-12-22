# Composition samples without catch (#368) ----------------------------------------------

# The composition samples the likelihood uses in a step where their fleet has
# no catch, so that the prediction is flat. "No catch" is the engine's rule: a
# fleet whose total catch is not above 0 is predicted from numbers and
# selectivity (R/model.R), and so is not listed; otherwise the prediction comes
# from the catch at age, which is 0 in a step with no catch cell above 0 and
# before `first_yr_catch` (R/dynamics.R). Returns `samples`, a data frame of
# `type`, `fleet` and `step` with one row per such sample, and `total`, the
# samples used of each type.
.opal_compositions_without_catch <- function(data) {
  none <- data.frame(type = character(), fleet = integer(), step = integer())
  total <- c(length = 0L, weight = 0L)
  catch <- data$catch_obs_ysf
  if (length(dim(catch)) != 3L) return(list(samples = none, total = total))
  lambdas <- get_lambdas(data)
  first <- if (is.null(data$first_yr_catch) || is.null(data$first_yr)) 1L else
    data$first_yr_catch - data$first_yr + 1L
  fished <- apply(catch > 0, c(1L, 3L), any)
  fished[seq_len(nrow(fished)) < first, ] <- FALSE
  has_fleet_catch <- apply(catch, 3L, sum) > 0
  found <- list(none)
  for (type in c("length", "weight")) {
    p <- if (type == "length") "lf" else "wf"
    switch_value <- data[[paste0(p, "_switch")]]
    fleet <- data[[paste0(p, "_fishery")]]
    step <- data[[paste0(p, "_year")]]
    if (is.null(switch_value) || !isTRUE(switch_value > 0) || !length(fleet)) next
    n <- data[[paste0(p, "_n")]]
    if (identical(as.integer(switch_value), 3L)) {
      n <- data[[paste0(p, "_n_int")]] %||% floor(n + 0.5)
    }
    used <- n > 0
    if (!is.null(data$removal_switch_f)) used <- used & data$removal_switch_f[fleet] == 0
    weight <- lambdas[[p]]
    if (length(weight)) used <- used & rep_len(weight, dim(catch)[3L])[fleet] > 0
    fleet <- fleet[used]
    step <- step[used]
    total[[type]] <- length(fleet)
    without <- has_fleet_catch[fleet] & !fished[cbind(step, fleet)]
    if (any(without)) {
      found <- c(found, list(data.frame(type = type, fleet = fleet[without], step = step[without])))
    }
  }
  list(samples = do.call(rbind, found), total = total)
}

# The warning: fleets, numbers of samples and the first steps by the calendar.
# `fleets` (ids) and `calendar` are a configuration's; without them a fleet and
# a step are named by number.
.opal_warn_compositions_without_catch <- function(data, fleets = NULL, calendar = NULL) {
  found <- .opal_compositions_without_catch(data)
  s <- found$samples
  if (!nrow(s)) return(invisible(NULL))
  step_label <- function(step) {
    i <- if (is.null(calendar)) NA_integer_ else match(step, calendar$step)
    if (is.na(i)) return(sprintf("step %d", step))
    per_year <- max(calendar$step_in_year)
    if (per_year > 1L) {
      sprintf("step %d (model year %d, step %d of %d)", step, calendar$year[i],
              calendar$step_in_year[i], per_year)
    } else sprintf("step %d (model year %d)", step, calendar$year[i])
  }
  s <- s[order(s$fleet, s$type, s$step), , drop = FALSE]
  group <- paste(s$fleet, s$type, sep = "\r")
  items <- vapply(unique(group), function(g) {
    r <- s[group == g, , drop = FALSE]
    f <- r$fleet[1]
    label <- if (length(fleets) >= f) sprintf("'%s'", fleets[f]) else sprintf("fleet %d", f)
    steps <- unique(r$step)
    shown <- vapply(utils::head(steps, 3L), step_label, character(1))
    more <- length(steps) - length(shown)
    sprintf("%s: %d %s %s, in %s%s", label, nrow(r), r$type[1],
            if (nrow(r) == 1L) "sample" else "samples", paste(shown, collapse = ", "),
            if (more > 0L) sprintf(" and %d more steps", more) else "")
  }, character(1))
  .opal_warn("composition_no_catch", sprintf(
    "%d of %d composition samples are in steps where their fleet has no catch, so they are compared with a flat composition: %s. Check for missing catch or a sample in the wrong step.",
    nrow(s), sum(found$total[unique(s$type)]), paste(items, collapse = "; ")))
}
