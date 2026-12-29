# Composition samples without catch (#368) ----------------------------------------------

# Whether the likelihood of a component (`prefix` "lf" or "wf") fits each of the
# fisheries `fishery`: one rule for the checks that only inform. A fishery is
# left out where its removal switch says so or its lambda is 0. A list without
# the switches, or with fewer than fisheries, removes none of the others, and
# lambdas that cannot be read (an error when the model is built) leave out none.
.opal_fishery_fitted <- function(data, prefix, fishery) {
  fishery <- as.integer(fishery)
  at <- function(x) if (is.null(x)) rep(NA, length(fishery)) else x[fishery]
  removed <- at(data[["removal_switch_f"]])
  lambda <- at(tryCatch(get_lambdas(data)[[prefix]], error = function(e) NULL))
  (is.na(removed) | removed == 0) & !(lambda %in% 0)
}

# The `p` ("lf" or "wf") samples the engine puts in the likelihood with a lambda
# above 0, as `fleet` and `step`, or NULL without any. They are read as
# R/model.R and R/likelihoods.R read them: fleet j is `_fishery_f[j]`, with
# `_n_f[j]` samples in element j of `_year_fi`, `_n_fi` and `_n_int_fi`; the flat
# `_year` and `_n` are split only where a list is absent. Names are matched
# exactly (`[[`). Fleets and steps are used as subscripts there, so they are read
# as subscripts: R cuts 12.5 to 12. A sample whose step is no row of the
# prediction (NA) is left out.
.opal_composition_samples <- function(data, p) {
  field <- function(name) data[[paste0(p, "_", name)]]
  switch_value <- field("switch")
  n_obs <- data[[paste0("n_", p)]]
  if (!isTRUE(switch_value > 0) || !isTRUE(n_obs > 0)) return(NULL)
  year_fi <- field("year_fi") %||% split(field("year"), field("fishery"))
  n_fi <- field("n_fi") %||% split(field("n"), field("fishery"))
  n_int_fi <- field("n_int_fi")
  n_f <- field("n_f")
  fleets <- as.integer(field("fishery_f"))
  fitted <- .opal_fishery_fitted(data, p, fleets)
  n_step <- dim(data[["catch_obs_ysf"]])[1L]
  # The rows that the subscripts `index` select, in order.
  rows <- function(index) {
    if (!is.logical(index)) index <- as.integer(index)
    seq_len(max(n_step, index, na.rm = TRUE))[index]
  }
  do.call(rbind, lapply(seq_along(n_f), function(j) {
    i <- seq_len(n_f[j])
    n <- n_fi[[j]][i]
    if (switch_value == 3) {
      n <- if (is.null(n_int_fi)) floor(n + 0.5) else n_int_fi[[j]][i]
    }
    step <- rows(year_fi[[j]])[i]
    keep <- which(fitted[j] & n > 0 & !is.na(step))
    data.frame(fleet = rep(fleets[j], length(keep)), step = step[keep])
  }))
}

# The composition samples the likelihood uses in a step where their fleet has
# no catch, so that the prediction is flat. "No catch" is the engine's rule: a
# fleet whose total catch is not above 0 is predicted from numbers and
# selectivity (R/model.R), and so is not listed; otherwise the prediction comes
# from the catch at age, which is 0 in a step with no catch cell above 0 in the
# `n_season` seasons, before `first_yr_catch` (R/dynamics.R) and, as the engine
# then does not read it, in a step outside the catch array. Returns `samples`, a data frame of
# `type`, `fleet` and `step` with one row per such sample, and `total`, the
# samples used of each type.
.opal_compositions_without_catch <- function(data) {
  none <- data.frame(type = character(), fleet = integer(), step = integer())
  total <- c(length = 0L, weight = 0L)
  catch <- data[["catch_obs_ysf"]]
  if (length(dim(catch)) != 3L) return(list(samples = none, total = total))
  first <- if (is.null(data[["first_yr_catch"]]) || is.null(data[["first_yr"]])) 1L else
    data[["first_yr_catch"]] - data[["first_yr"]] + 1L
  seasons <- seq_len(min(dim(catch)[2L], data[["n_season"]]))
  fished <- apply(catch[, seasons, , drop = FALSE] > 0, c(1L, 3L), any)
  fished[seq_len(nrow(fished)) < first, ] <- FALSE
  has_fleet_catch <- apply(catch, 3L, sum) > 0
  found <- list(none)
  for (type in c("length", "weight")) {
    p <- if (type == "length") "lf" else "wf"
    used <- .opal_composition_samples(data, p)
    if (is.null(used)) next
    total[[type]] <- nrow(used)
    inside <- which(used$step >= 1L & used$step <= nrow(fished) & used$fleet <= ncol(fished))
    step_fished <- logical(nrow(used))
    step_fished[inside] <- fished[cbind(used$step[inside], used$fleet[inside])]
    without <- which(has_fleet_catch[used$fleet] & !step_fished)
    if (length(without)) {
      found <- c(found, list(data.frame(type = type, fleet = used$fleet[without],
                                        step = used$step[without])))
    }
  }
  list(samples = do.call(rbind, found), total = total)
}

# The warning: fleets, numbers of samples and the first steps by the calendar.
# `fleets` (ids) and `calendar` are a configuration's; without them a fleet and
# a step are named by number.
.opal_warn_compositions_without_catch <- function(data, fleets = NULL, calendar = NULL) {
  text <- .opal_informing(.opal_compositions_without_catch_text(
    .opal_compositions_without_catch(data), fleets, calendar))
  if (!is.null(text)) .opal_warn("composition_no_catch", text)
  invisible(NULL)
}

# `found` is what .opal_compositions_without_catch() returns.
.opal_compositions_without_catch_text <- function(found, fleets, calendar) {
  s <- found$samples
  if (!nrow(s)) return(NULL)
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
  sprintf(
    "%d of %d composition samples are in steps where their fleet has no catch, so they are compared with a flat composition: %s. Check for missing catch or a sample in the wrong step.",
    nrow(s), sum(found$total), paste(items, collapse = "; "))
}
