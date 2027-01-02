# Phased estimation settings (#184) ------------------------------------------
#
# `phases` is stored on an opal_obj like `map` and says in which phases each
# estimated element is free. Two forms are accepted:
#
# * cumulative: a named list shaped like `map`, holding for each estimated
#   element a positive whole number k (fixed in phases 1, ..., k - 1, free
#   from phase k on) and NA where the map fixes the element. Parameters left
#   out are in phase 1.
# * explicit: an unnamed list with one entry per phase, each a named list
#   shaped like `map` holding TRUE where the element is free in that phase,
#   FALSE where it is held, and NA where the map fixes it. Parameters left out
#   of a phase are free in it (as parameters left out of `map` are estimated).
#
# `.opal_phase_sets()` converts either form, and NULL, to explicit phase sets
# over every parameter (plain logical vectors, FALSE where the map fixes an
# element), checking them against the parameters, map and random effects.
# It is the only interpretation of `phases`.

# "none", "cumulative" or "explicit"; checks the form without the parameters.
.opal_phases_form <- function(phases) {
  if (is.null(phases)) return("none")
  if (!is.list(phases) || is.data.frame(phases)) {
    stop("`phases` must be NULL or a list.", call. = FALSE)
  }
  is_set <- vapply(phases, is.list, logical(1L))
  if (length(phases) && all(is_set)) {
    if (!is.null(names(phases))) {
      stop("Explicit phase sets must be an unnamed list with one entry per phase.",
           call. = FALSE)
    }
    for (k in seq_along(phases)) {
      label <- paste0("phases[[", k, "]]")
      .opal_validate_named_list(phases[[k]], label)
      bad <- !vapply(phases[[k]], function(v) is.logical(v) && !is.factor(v), logical(1L))
      if (any(bad)) {
        stop("`", label, "` entries must be logical (TRUE free, FALSE held, ",
             "NA fixed by the map): ", paste(names(phases[[k]])[bad], collapse = ", "),
             ".", call. = FALSE)
      }
    }
    return("explicit")
  }
  if (any(is_set)) {
    stop("`phases` must be either a named list of phase numbers (cumulative) ",
         "or an unnamed list of phase sets (explicit), not a mixture.", call. = FALSE)
  }
  .opal_validate_named_list(phases, "phases")
  bad <- !vapply(phases, function(v) {
    is.numeric(v) && !is.factor(v) &&
      all(is.na(v) | (is.finite(v) & v >= 1 & v == round(v)))
  }, logical(1L))
  if (any(bad)) {
    stop("Cumulative `phases` must hold positive whole phase numbers, or NA ",
         "where the map fixes an element: ", paste(names(phases)[bad], collapse = ", "),
         ".", call. = FALSE)
  }
  "cumulative"
}

# Number of phases, from the form alone.
.opal_phases_count <- function(phases) {
  switch(.opal_phases_form(phases),
    none = 1L,
    explicit = length(phases),
    cumulative = as.integer(max(c(1, unlist(phases, use.names = FALSE)), na.rm = TRUE)))
}

# Shape and map pattern of one supplied entry.
.opal_phases_entry <- function(value, parameter, estimated, name, label) {
  if (length(value) != length(parameter) ||
      (!is.null(dim(value)) && !identical(as.integer(dim(value)),
                                          as.integer(dim(parameter))))) {
    stop("Invalid ", label, " for `", name, "`: its shape differs from the parameter.",
         call. = FALSE)
  }
  if (!identical(as.vector(is.na(value)), !estimated)) {
    stop("Invalid ", label, " for `", name, "`: it must be NA exactly where ",
         "the map fixes an element.", call. = FALSE)
  }
}

# What to write instead when the random effects `random` are free too early: a list that can be
# copied. `number` has the phase of every element (NA: fixed). The random effects move to the last
# phase, and the phases are numbered again, because the move can leave one empty. Equal values
# in a row are written with rep(): R cuts a message at 1000 characters.
.opal_phases_random_advice <- function(given, random, number) {
  last <- max(unlist(number), na.rm = TRUE)
  number[random] <- lapply(number[random], function(v) ifelse(is.na(v), NA, last))
  used <- sort(unique(unlist(number)))
  shown <- union(given, random)
  shown <- shown[!vapply(number[shown], function(v) all(is.na(v)), NA)]
  value <- vapply(number[shown], function(v) {
    run <- rle(match(v, used, nomatch = 0L))
    long <- run$lengths > 3L | (run$lengths > 1L & length(run$lengths) == 1L)
    phase <- ifelse(run$values == 0L, "NA", run$values)
    text <- ifelse(long, sprintf("rep(%s, %d)", phase, run$lengths),
                   strrep(paste0(phase, ", "), run$lengths - 1L))
    text[!long] <- paste0(text[!long], phase[!long])
    text <- paste(text, collapse = ", ")
    if (length(v) > 1L && length(long) > 1L) sprintf("c(%s)", text) else text
  }, "")
  sprintf(" A parameter that is given no phase is free from phase 1. Use phases = list(%s).",
          paste(shown, "=", value, collapse = ", "))
}

# Explicit phase sets: an unnamed list with one named list of logical vectors
# per phase, covering every parameter (FALSE where the map fixes an element).
.opal_phase_sets <- function(phases, parameters, map, random = character()) {
  form <- .opal_phases_form(phases)
  map <- if (is.null(map)) list() else map
  estimated <- lapply(stats::setNames(nm = names(parameters)), function(name) {
    if (is.null(map[[name]])) rep(TRUE, length(parameters[[name]]))
    else as.vector(!is.na(map[[name]]))
  })
  if (form == "none") return(list(estimated))
  supplied <- if (form == "explicit") unique(unlist(lapply(phases, names))) else names(phases)
  unknown <- setdiff(supplied, names(parameters))
  if (length(unknown)) {
    stop("`phases` contains unknown parameters: ", paste(unknown, collapse = ", "), ".",
         .opal_former_name_text(unknown, names(parameters)), call. = FALSE)
  }
  if (form == "cumulative") {
    for (name in names(phases)) {
      .opal_phases_entry(phases[[name]], parameters[[name]], estimated[[name]], name, "phases")
    }
    number <- lapply(stats::setNames(nm = names(parameters)), function(name) {
      out <- rep(NA_integer_, length(parameters[[name]]))
      value <- if (is.null(phases[[name]])) rep(1L, length(out)) else as.integer(phases[[name]])
      out[estimated[[name]]] <- value[estimated[[name]]]
      out
    })
    used <- sort(unique(stats::na.omit(unlist(number, use.names = FALSE))))
    n_phases <- if (length(used)) max(used) else 1L
    if (!identical(as.integer(used), seq_len(n_phases))) {
      stop("Phase numbers must be contiguous from 1; `phases` uses ",
           paste(used, collapse = ", "), ".", call. = FALSE)
    }
    sets <- lapply(seq_len(n_phases), function(k) {
      lapply(number, function(v) !is.na(v) & v <= k)
    })
  } else {
    sets <- lapply(seq_along(phases), function(k) {
      label <- paste0("phases[[", k, "]]")
      lapply(stats::setNames(nm = names(parameters)), function(name) {
        value <- phases[[k]][[name]]
        if (is.null(value)) return(estimated[[name]])
        .opal_phases_entry(value, parameters[[name]], estimated[[name]], name, label)
        as.vector(!is.na(value) & value)
      })
    })
  }
  n_phases <- length(sets)
  for (k in seq_len(n_phases)) {
    if (!any(unlist(sets[[k]], use.names = FALSE))) {
      stop("Phase ", k, " frees no parameter; every phase must free at least one element.",
           call. = FALSE)
    }
  }
  for (name in names(map)) {
    level <- map[[name]]
    keep <- !is.na(level)
    if (!any(keep)) next
    for (k in seq_len(n_phases)) {
      free <- sets[[k]][[name]][keep]
      if (any(tapply(free, droplevels(level[keep]), function(z) length(unique(z)) > 1L))) {
        stop("Elements of `", name, "` that share a map level must be in the same phases.",
             call. = FALSE)
      }
    }
  }
  for (name in intersect(random, names(parameters))) {
    early <- vapply(sets[-n_phases], function(s) any(s[[name]]), logical(1L))
    if (any(early)) {
      stop("Random-effect parameter `", name, "` can be free only in the last phase (",
           n_phases, "), and then in all its estimated elements; it is free in phase ",
           which(early)[1L], ".",
           if (form == "cumulative") {
             .opal_phases_random_advice(names(phases), intersect(random, names(parameters)),
                                        number)
           }, call. = FALSE)
    }
  }
  incomplete <- names(parameters)[!vapply(names(parameters), function(name) {
    identical(sets[[n_phases]][[name]], estimated[[name]])
  }, logical(1L))]
  if (length(incomplete)) {
    stop("The last phase must estimate every element the map estimates; ",
         "it holds elements of ", paste0("`", incomplete, "`", collapse = ", "),
         ". Fix elements meant to stay fixed in `map`.", call. = FALSE)
  }
  sets
}

# `phases`, in either form, for a `map` that now fixes more elements: NA there, and without a phase
# that they leave with nothing new. Parameters that a phase does not name are free in it.
.opal_phases_of_map <- function(phases, parameters, map) {
  if (is.null(phases)) return(NULL)
  free <- names(parameters)[!vapply(names(parameters), function(name) {
    !is.null(map[[name]]) && all(is.na(map[[name]]))
  }, NA)]
  fix <- function(p) {
    for (name in intersect(names(p), names(map))) p[[name]][is.na(map[[name]])] <- NA
    p
  }
  if (.opal_phases_form(phases) == "explicit") {
    phases <- lapply(phases, fix)
    frees <- vapply(phases, function(p) {
      any(unlist(p), na.rm = TRUE) || length(setdiff(free, names(p))) > 0L
    }, NA)
    phases <- phases[frees]
    k <- seq_along(phases)[-1L]
    return(phases[c(TRUE, !mapply(identical, phases[k], phases[k - 1L]))])
  }
  phases <- fix(phases)
  used <- sort(unique(c(if (length(setdiff(free, names(phases)))) 1L, unlist(phases))))
  phases <- lapply(phases, match, used)
  late <- vapply(phases, function(p) any(p > 1L, na.rm = TRUE), NA)
  if (any(late)) phases[late]
}

# Validation for validate_opal_obj(): the form always, the rest once the
# parameters and the map are resolved.
.opal_obj_phases <- function(phases, parameters, map, random) {
  form <- .opal_phases_form(phases)
  if (form == "none" || is.null(parameters) || is.null(map)) return(invisible(NULL))
  .opal_phase_sets(phases, parameters, map, random)
  invisible(NULL)
}

# For summary(): the number of phases and, once resolved, the parameters freed
# (+) and held again (-) at the start of each phase.
.opal_phases_summary <- function(x) {
  if (is.null(x$phases)) return(NULL)
  if (is.null(x$parameters) || is.null(x$map)) {
    return(list(n = .opal_phases_count(x$phases), changes = NULL))
  }
  sets <- .opal_phase_sets(x$phases, x$parameters, x$map, .opal_phase_random(x))
  vector <- rep(names(sets[[1L]]), lengths(sets[[1L]]))
  sets <- lapply(sets, unlist, use.names = FALSE)
  shown <- function(here) unique(vector[here])
  if (.opal_is_v7(x)) {
    # By readable name. The last phase has every estimate.
    e <- .opal_fit_elements(x, .opal_names_context_v7(x))
    words <- .opal_parameter_words(e)
    shown <- function(here) .opal_words_text(here, sets[[length(sets)]], words, e$label)
  }
  changes <- lapply(seq_along(sets), function(k) {
    now <- sets[[k]]
    before <- if (k > 1L) sets[[k - 1L]] else logical(length(now))
    list(freed = shown(now & !before), held = shown(!now & before))
  })
  list(n = length(sets), changes = changes)
}

.opal_phases_print <- function(phases) {
  if (is.null(phases)) return(invisible(NULL))
  if (is.null(phases$changes)) {
    cat("Phases:", phases$n, "(resolved when the parameters and map are)\n")
    return(invisible(NULL))
  }
  cat("Phases:", phases$n, "\n")
  for (k in seq_along(phases$changes)) {
    ch <- phases$changes[[k]]
    parts <- c(if (length(ch$freed)) paste0("+ ", paste(ch$freed, collapse = ", ")),
               if (length(ch$held)) paste0("- ", paste(ch$held, collapse = ", ")))
    cat("  ", k, ": ", if (length(parts)) paste(parts, collapse = "; ") else "(no change)",
        "\n", sep = "")
  }
  invisible(NULL)
}

# Fitting in phases (#186) ----------------------------------------------------
#
# Phases before the last are fitted on their own tapes: the object's map with
# the elements held in the phase set to NA, the parameters at their current
# values, the same data (priors resolved with the object's map, so a phase's
# objective is the full objective with the held elements fixed) and no random
# effects: random-effect parameters, free only in the last phase, are held at
# the object's values (the starting values, or a fitted object's), so an earlier
# phase's objective is the joint objective at those values, not the Laplace
# marginal (#187). The last phase estimates the object's full layout, so it
# is run by .opal_optimise() on the object's own tape (with its random
# effects), starting where the earlier phases ended; its passes, Newton
# polish, attachment and check are those of a one-phase fit.

# The map of one phase: held elements NA, the remaining map levels kept in
# the map's own level order (RTMB orders a parameter's active elements by
# level, not by position), so the phase's active elements are a subset, in
# order, of the object's.
.opal_phase_map <- function(set, parameters, map) {
  out <- if (is.null(map)) list() else map
  for (name in names(parameters)) {
    free <- set[[name]]
    level <- if (is.null(map[[name]])) factor(seq_along(parameters[[name]])) else map[[name]]
    estimated <- !is.na(level)
    if (all(free[estimated])) next
    order <- levels(level)
    level <- as.character(level)
    level[!free] <- NA
    out[[name]] <- factor(level, levels = intersect(order, level))
  }
  out
}

# Which of the object's active elements (in `object$par` order) are free in
# a phase. Each active element is one map level of one parameter; a level is
# free when its elements are (validation keeps a level's elements together).
# Random-effect parameters are not in `object$par` (RTMB integrates them out),
# so they are left out; validation keeps them held before the last phase.
.opal_phase_active <- function(set, parameters, map, random = character()) {
  unlist(lapply(setdiff(names(parameters), random), function(name) {
    level <- if (is.null(map[[name]])) factor(seq_along(parameters[[name]])) else
      factor(map[[name]])
    keep <- !is.na(level)
    if (!any(keep)) return(logical())
    free <- tapply(set[[name]][keep], level[keep], all)
    as.vector(free[!is.na(free)])
  }), use.names = FALSE)
}

# TRUE when every element free in the phase maps to the same active element
# on both tapes: element by element, the phase tape's active index i must be
# the object's active index which(active)[i]. parList() of the index vectors
# gives each element's index (held and map-fixed elements are not compared).
.opal_phase_layout_matches <- function(object, phase_object, set, active) {
  full <- object$env$parList(as.numeric(seq_along(object$par)))
  phase <- phase_object$env$parList(as.numeric(seq_along(phase_object$par)))
  positions <- which(active)
  for (name in names(set)) {
    free <- set[[name]]
    if (!any(free)) next
    i <- as.vector(phase[[name]])[free]
    if (any(i != round(i)) || any(i < 1 | i > length(positions))) return(FALSE)
    if (!identical(as.numeric(as.vector(full[[name]])[free]), as.numeric(positions[i]))) {
      return(FALSE)
    }
  }
  TRUE
}

# The parameter list a phase starts from: the fixed effects at `par` (in
# `object$par`'s layout) and the random effects at the object's own values,
# the starting values or, for a fitted object, the stored fit's. These are
# read from `x`, not from the runtime's last.par, so that tied map levels are
# handled (below) whatever the runtime has evaluated.
# Entries tied by a shared map level are held at the level's mean, the value
# RTMB starts that level from (as parList() does for the fixed effects);
# entries the map fixes keep their own values.
.opal_phase_parameters <- function(x, object, par) {
  parameters <- object$env$parList(par)
  held <- .opal_fit_or(x$fit$parameters, x$parameters)
  for (name in x$random) {
    value <- held[[name]]
    level <- x$map[[name]]
    if (!is.null(level)) {
      tied <- !is.na(level)
      value[tied] <- stats::ave(as.vector(value)[tied], as.vector(level)[tied])
    }
    parameters[[name]] <- value
  }
  parameters
}

# A fixed-effect tape for one phase: the object's, with the phase's map and
# without random effects.
.opal_phase_runtime <- function(x, parameters, map) {
  .opal_make_tape(x, parameters, map, random = character(), silent = TRUE)
}

# Phases 1, ..., K - 1, from `par` (a vector in `object$par`'s layout).
# Returns the point in that layout where phase K - 1 ended and one record per
# phase, with `par` (that layout, held elements at their held values) and
# `active` (TRUE where free) at the end of the phase's passes.
.opal_optimise_phases <- function(x, object, sets, par, control, n_passes,
                                  verbose = 0L) {
  n_phases <- length(sets)
  records <- vector("list", n_phases - 1L)
  for (k in seq_len(n_phases - 1L)) {
    phase_started <- proc.time()[["elapsed"]]
    active <- .opal_phase_active(sets[[k]], x$parameters, x$map, x$random)
    if (length(active) != length(par)) {
      stop("Phase ", k, ": the active layout could not be matched to the model's.",
           call. = FALSE)
    }
    free <- .opal_phases_free_names(sets[[k]])
    if (verbose >= 1L) {
      .opal_progress("phase ", k, "/", n_phases, ": ", sum(active), " of ",
                     length(active), " parameters free (", paste(free, collapse = ", "), ")")
    }
    phase_object <- .opal_phase_runtime(x, .opal_phase_parameters(x, object, par),
                                        .opal_phase_map(sets[[k]], x$parameters, x$map))
    if (!identical(names(phase_object$par), names(par)[active]) ||
        !isTRUE(all.equal(as.numeric(phase_object$par), as.numeric(par[active]),
                          tolerance = 0)) ||
        !.opal_phase_layout_matches(object, phase_object, sets[[k]], active)) {
      stop("Phase ", k, ": the phase's parameters do not match the model's layout.",
           call. = FALSE)
    }
    bounds <- list(lower = x$bounds$lower[active], upper = x$bounds$upper[active])
    tape <- proc.time()[["elapsed"]] - phase_started
    run <- .opal_optimise_passes(phase_object, par[active], bounds, control, n_passes,
                                 verbose)
    par[active] <- run$opt$par
    gradient <- as.vector(phase_object$gr(run$opt$par))
    # Named as in the full layout (rdev_y[2], not the phase's own rdev_y[1]).
    gradient_record <- .opal_kkt_gradient(
      run$opt$par, gradient, bounds$lower, bounds$upper,
      labels = .opal_expand_parameter_names(names(par))[active])
    records[[k]] <- c(list(phase = k, free = free, n_free = sum(active),
                           par = par, active = stats::setNames(active, names(par)),
                           passes = run$passes,
                           objective = run$opt$objective), gradient_record,
                      list(elapsed = list(build = tape, passes = run$elapsed,
                                          total = proc.time()[["elapsed"]] - phase_started)))
  }
  list(par = par, records = records)
}

# Parameters with any element free in a phase set.
.opal_phases_free_names <- function(set) {
  names(set)[vapply(set, any, logical(1L))]
}

# The record of the last phase, which is the object's own passes. With random
# effects its gradient fields are left NULL here and filled in by
# .opal_optimise_attach() from the final-point gradient: the Newton polish
# does not move a random-effect fit, so that is the same point, and a second
# Laplace gradient would cost an inner optimisation and move the next one's
# starting point.
.opal_phase_last_record <- function(x, object, set, k, run, elapsed) {
  par <- stats::setNames(run$opt$par, names(object$par))
  gradient_record <- if (length(object$env$random)) {
    list(max_gradient = NULL, max_gradient_kkt = NULL, kkt_masked = NULL)
  } else {
    .opal_kkt_gradient(run$opt$par, as.vector(object$gr(run$opt$par)),
                       x$bounds$lower, x$bounds$upper)
  }
  c(list(phase = k, free = .opal_phases_free_names(set), n_free = length(par),
         par = par, active = stats::setNames(rep(TRUE, length(par)), names(par)),
         passes = run$passes, objective = run$opt$objective),
    gradient_record,
    list(elapsed = list(build = 0, passes = run$elapsed, total = elapsed)))
}

# opal_phases() (#188) ---------------------------------------------------------

#' Build a phased-estimation setting from parameter names
#'
#' Puts whole parameters into estimation phases, for [opal_update()]'s
#' `phases`. Each named parameter's estimated elements are all in the given
#' phase; elements the map fixes are `NA`; parameters not named are in
#' phase 1.
#' @param x An `opal_obj` whose parameters and map are resolved (run
#'   [opal_build()] first if they are not).
#' @param ... Named phase numbers, one whole number of at least 1 per
#'   parameter, e.g. `par_sel = 2, rdev_y = 3`. On an object of the new engine
#'   (`opal_setup(engine = "event_walk")`) by readable name, e.g.
#'   `recruitment_deviation = 2`; see Details.
#' @param names For an object of the new engine: `"readable"`, the default, or
#'   `"internal"` names in `...`. [opal_parameter_names()] has both. An object of
#'   the engine of opal 0.2.0 has internal names only.
#' @return The cumulative `phases` list (see [opal_obj()]), checked against
#'   `x`. Pass it to `opal_update(x, phases = )`; `x` is not changed.
#' @details
#' Phases must run from 1 without gaps, counting phase 1 for the parameters
#' not named, and random-effect parameters must be in the last phase. Put a
#' random effect's hyperparameters (such as `log_sigma_r` for `rdev_y`) in
#' the last phase with it: in an earlier phase they would be estimated from
#' the deviations held at their starting values and whatever else uses them,
#' not from the variability of the random effects (see [opal_fit()]).
#' Catchability that the model averages over (the setting
#' `average_catchability`, see [opal_config()]) can be in any phase: before the
#' last one it is estimated as a fixed effect, without its bounds.
#'
#' **Readable names** (new engine) are the words of [parameter_values()], whose
#' argument `phase` sets phases in the configuration: a parameter for all its
#' estimates (`selectivity = 2`), a quantity where a parameter belongs to several
#' (`selectivity_length = 2`), or the label of one estimate in [opal_estimates()]
#' (`"longline:l50" = 2`). A label of a shared estimate means all that share it.
#' With `names = "internal"` a name is that of a whole vector of the engine
#' (`par_sel = 2, rdev_est = 3`). The list that is returned and stored has the
#' internal names in both cases, because it has a value for each element of a vector;
#' it prints with readable names when these were given, and so do the phases in
#' `summary()` of an object. The progress of [opal_fit()] (`verbose = 1`) and
#' [opal_phase_records()] have the internal names.
#'
#' A name cannot be given to one estimate beside that of its parameter with another
#' phase. For all of a parameter in one phase and a part of it in another, give the
#' phases in the configuration, where a later call of [parameter_values()] counts; see
#' the last example.
#'
#' For phases that hold part of a parameter, or hold a parameter again in a
#' later phase, give `phases` in its explicit form (see [opal_obj()]).
#' @seealso [opal_fit()] for how phases are fitted and recorded.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
#' phases <- opal_phases(assessment, par_sel = 2, rdev_y = 2)
#' assessment <- opal_update(assessment, phases = phases)
#' summary(assessment)
#' \donttest{
#' # The new engine takes readable names.
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1, dt = 1), inputs$parameters,
#'                         inputs$map)
#' assessment <- opal_obj(opal_setup(cfg, engine = "event_walk"))
#' phases <- opal_phases(assessment, selectivity = 2, recruitment_deviation = 2)
#' summary(opal_update(assessment, phases = phases))
#' # All recruitment deviations in phase 2, but that of model year 3 in phase 3.
#' cfg <- parameter_values(cfg, "recruitment_deviation", phase = 2)
#' cfg <- parameter_values(cfg, "recruitment_deviation", years = 3, phase = 3)
#' assessment <- opal_obj(opal_setup(cfg, engine = "event_walk"))
#' summary(assessment)
#' }
#' @export
opal_phases <- function(x, ..., names = c("readable", "internal")) {
  validate_opal_obj(x)
  names <- .opal_names_choice("opal_phases", x, names)
  if (is.null(x$parameters) || is.null(x$map)) {
    stop("Resolve the parameters and map with opal_build() first.", call. = FALSE)
  }
  phases <- list(...)
  if (!length(phases)) return(list())
  .opal_validate_named_list(phases, "...")
  bad <- !vapply(phases, function(k) {
    is.numeric(k) && !is.factor(k) && length(k) == 1L && is.finite(k) && k >= 1 &&
      k == round(k)
  }, logical(1L))
  if (any(bad)) {
    stop("Phases must be single whole numbers of at least 1: ",
         paste(names(phases)[bad], collapse = ", "), ".", call. = FALSE)
  }
  if (.opal_is_v7(x)) return(.opal_phases_named(x, phases, names))
  unknown <- setdiff(names(phases), names(x$parameters))
  if (length(unknown)) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "), ".",
         .opal_former_name_text(unknown, names(x$parameters)), call. = FALSE)
  }
  out <- lapply(stats::setNames(nm = names(phases)), function(name) {
    level <- x$map[[name]]
    value <- rep(as.integer(phases[[name]]), length(x$parameters[[name]]))
    if (!is.null(level)) value[is.na(level)] <- NA_integer_
    if (all(is.na(value))) {
      stop("`", name, "` is fixed by the map; it has no phase.", call. = FALSE)
    }
    if (!is.null(dim(x$parameters[[name]]))) dim(value) <- dim(x$parameters[[name]])
    value
  })
  .opal_phase_sets(out, x$parameters, x$map, .opal_phase_random(x))
  out
}

# opal_phases() on the new engine: `phases` has a number for each name, of the form `names`.
.opal_phases_named <- function(x, phases, names) {
  e <- .opal_fit_elements(x, .opal_names_context_v7(x))
  given <- .opal_values_by_estimate("opal_phases", phases, e, names, x[["pinned"]]$at)
  number <- ifelse(is.na(e$position), NA_real_, ifelse(is.na(given), 1, given))
  waits <- e$block %in% .opal_phase_random(x)
  if (names == "readable") .opal_phases_check_random(phases, e, number, waits)
  out <- lapply(split(as.integer(number), factor(e$block, unique(e$block))), unname)
  out <- out[unique(e$block[!is.na(given)])]
  .opal_phase_sets(out, x$parameters, x$map, .opal_phase_random(x))
  if (names == "internal") return(out[names(phases)])
  k <- e$block %in% names(out)
  by <- function(text) split(text[k], factor(e$block[k], names(out)))
  structure(out, class = "opal_phases", words = by(.opal_parameter_words(e)), labels = by(e$label))
}

# The elements `here`, some of the `estimated` ones, in words: that of a parameter where it has no
# other estimate, else their labels.
.opal_words_text <- function(here, estimated, words, labels) {
  unname(vapply(unique(words[here]), function(word) {
    own <- words == word & estimated
    if (all(here[own])) word else .opal_enumerate(labels[own & here])
  }, ""))
}

# What opal_phases() gives for readable names is a list as any other, with the readable names of
# its elements for the print. An object stores the list alone.
.opal_phases_plain <- function(phases) {
  if (!inherits(phases, "opal_phases")) return(phases)
  attributes(phases) <- attributes(phases)["names"]
  phases
}

#' @export
print.opal_phases <- function(x, ...) {
  plain <- .opal_phases_plain(x)
  # After a change by hand the readable names can be those of other elements.
  same <- identical(lengths(plain), lengths(attr(x, "words"))) && all(vapply(plain, is.numeric, NA))
  if (!same) {
    print(plain)
    return(invisible(x))
  }
  words <- unlist(attr(x, "words"), use.names = FALSE)
  labels <- unlist(attr(x, "labels"), use.names = FALSE)
  number <- unlist(plain, use.names = FALSE)
  cat("Phases of the parameters named (the others are in phase 1):\n")
  for (phase in sort(unique(number))) {
    text <- .opal_words_text(number %in% phase, !is.na(number), words, labels)
    cat("  ", phase, ": ", paste(text, collapse = ", "), "\n", sep = "")
  }
  cat("As a list for opal_update(x, phases = ), with the names of the engine: ",
      paste(names(x), collapse = ", "), "\n", sep = "")
  invisible(x)
}

# Stops when a random effect is free before the last phase, unless opal only averages over it: `waits`
# says which elements of `e` have to wait. With a call that is right: the random
# effects go to the last phase, and the phases are numbered again, because the move can
# leave one empty.
.opal_phases_check_random <- function(phases, e, number, waits) {
  last <- max(number, na.rm = TRUE)
  early <- which(waits & number < last)
  if (!length(early)) return(invisible())
  random <- waits & !is.na(number)
  used <- sort(unique(ifelse(random, last, number)))
  keep <- !vapply(names(phases), function(name) any(random[.opal_rows_named(name, e, "readable")]), NA)
  fixed <- unlist(phases[keep])
  words <- unique(.opal_parameter_words(e)[random])
  name <- c(names(fixed), words)
  name <- ifelse(name == make.names(name), name, sprintf("\"%s\"", name))
  call <- paste(name, "=", match(c(fixed, rep(last, length(words))), used), collapse = ", ")
  .opal_abort("phases_random", sprintf(paste(
    "opal_phases(): '%s' is a random effect, which can be free only in the last phase, and it is",
    "free in phase %d. A parameter that is given no phase is free from phase 1. Use",
    "opal_phases(x, %s)."), e$label[early[1L]], as.integer(number[early[1L]]), call))
}
