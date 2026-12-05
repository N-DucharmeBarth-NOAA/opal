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
         call. = FALSE)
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
           which(early)[1L], ".", call. = FALSE)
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
  sets <- .opal_phase_sets(x$phases, x$parameters, x$map, x$random)
  changes <- lapply(seq_along(sets), function(k) {
    now <- sets[[k]]
    before <- if (k > 1L) sets[[k - 1L]] else lapply(now, function(v) logical(length(v)))
    which_names <- function(test) {
      names(now)[vapply(names(now), function(p) any(test(now[[p]], before[[p]])), logical(1L))]
    }
    list(freed = which_names(function(a, b) a & !b), held = which_names(function(a, b) !a & b))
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
