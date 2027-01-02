# Readable and internal names of parameters (#301) --------------------------------------
#
# A parameter has a readable name, that of the configuration and of opal_estimates() ("B0",
# "recruitment_deviation[2003]"), and an internal one, that of the engine's vector ("log_B0",
# "rdev_est"). opal_profile(), opal_phases() and opal_jitter() take either, by their argument
# `names`. This file has the reading of that argument, the search for a name, the text for a wrong
# one, and opal_parameter_names(), the table of both. The names themselves are made in
# R/opal-names-v7.R and R/opal-names.R, those of the vectors in .opal_parameter_spec.

# What each parameter of .opal_parameter_spec is, in plain words. Not a column there, because the
# identity of the engine covers that table.
.opal_parameter_meanings <- c(
  B0 = "Unfished spawning output",
  steepness = "Recruitment at 20% of the unfished spawning output, relative to unfished recruitment",
  sigma_r = "Standard deviation of log recruitment",
  recruitment_deviation = "Deviation of recruitment from the stock-recruitment curve (log scale)",
  recruitment_bias_adjustment = "Bias adjustment of a recruitment deviation, from 0 (none) to 1 (full)",
  initial_f = "Fishing mortality of a fleet before the first year",
  initial_deviation = "Deviation of the numbers at age in the first year (log scale)",
  initial_bias_adjustment = "Bias adjustment of an initial deviation, from 0 (none) to 1 (full)",
  initial_depletion = "Spawning output in the first year, as a share of the unfished one",
  catchability = "Catchability of an index",
  index_creep = "Creep: increase of catchability with each value of an index, as a share of the first",
  index_extra_sd = "Additional observation error of an index (SD of the log)",
  index_hyperstability = "Exponent on the biomass or numbers that an index follows (1: proportional)",
  length_comp_theta = "Theta of the length compositions of a fleet: the larger, the less overdispersion",
  weight_comp_theta = "Theta of the weight compositions of a fleet: the larger, the less overdispersion",
  selectivity = "Selectivity of a fleet: one value for each slot of its form",
  selectivity_at_age = "Fixed selectivity of a fleet at an age",
  selectivity_at_length = "Fixed selectivity of a fleet at a length",
  growth_L1 = "Mean length at the first reference age",
  growth_L2 = "Mean length at the second reference age",
  growth_L0 = "Mean length at age 0, for growth with cessation",
  growth_k = "Growth coefficient K",
  growth_k_multiplier = "Factor on K at an age",
  growth_rmax = "Largest growth rate, for growth with cessation",
  growth_k_cessation = "Steepness of the cessation of growth",
  growth_t50 = "Age at the middle of the cessation of growth",
  growth_age_offset = "Offset of age in the growth curve",
  growth_ref_age_1 = "First reference age of growth",
  growth_ref_age_2 = "Second reference age of growth",
  growth_richards_b = "Shape of Richards growth",
  growth_cv_1 = "CV of length at the first reference age",
  growth_cv_2 = "CV of length at the second reference age",
  growth_sd_1 = "Standard deviation of length at the first reference age",
  growth_sd_2 = "Standard deviation of length at the second reference age",
  natural_mortality = "Natural mortality at an age or length",
  maturity = "Share of mature fish at an age or length",
  fecundity = "Spawning output of a mature fish at an age or length",
  weight = "Weight at an age or length",
  spawning_potential = "Spawning output of a fish at an age or length",
  sex_ratio = "Share of the spawning output that counts, such as 0.5 for females only",
  length_weight_a = "Factor a of weight = a * length^b",
  length_weight_b = "Exponent b of weight = a * length^b",
  survival_deviation = "Deviation of log survival",
  survival_deviation_sd = "Standard deviation of the deviations of survival",
  movement = "Movement rate between areas")

# The same for the slots of the selectivity forms, by the name for selectivity at length. For
# selectivity at age, read age for length.
.opal_slot_meanings <- c(
  l50 = "Logistic: length at which half are selected",
  l95_minus_l50 = "Logistic: from 50% to 95% selected",
  peak = "Double normal: length or age at the peak, where the plateau begins",
  plateau_fraction = "Double normal: width of the plateau, as a share of the room above the peak",
  ascending_width = "Double normal: half-width of the ascending normal curve, at half its height",
  descending_width = "Double normal: half-width of the descending normal curve, at half its height",
  start = "Double normal: selectivity at the first length or age",
  end = "Double normal: selectivity at the last length or age",
  ascending_l50 = "Double Richards: length at which half are selected, ascending side",
  ascending_l95_minus_l50 = "Double Richards: from 50% to 95% of the ascending side, when its shape is 1",
  ascending_shape = "Double Richards: shape of the ascending side",
  descending_offset = "Double Richards: from the 50% point of the ascending side to that of the descending one",
  descending_l05_minus_l50 = "Double Richards: from 50% to 5% of the descending side, when its shape is 1",
  descending_shape = "Double Richards: shape of the descending side")

# The internal scale of a slot by its kind (.opal_sel_to_engine()).
.opal_slot_scales <- c(
  loc = "(value - m) / s", width = "log(value / s)", dnwidth = "log(value^2 / (s^2 * log(2)))",
  shape = "log", prob = "logit")

# The argument `names` -------------------------------------------------------------------

# "readable" or "internal", as `names` of the function `fn` says for the object `x`. The engine of
# opal 0.2.0 has its internal names only.
.opal_names_choice <- function(fn, x, names) {
  choices <- c("readable", "internal")
  v7 <- .opal_is_v7(x)
  if (identical(names, choices)) return(if (v7) "readable" else "internal")
  if (!is.character(names) || length(names) != 1L || !names %in% choices) {
    .opal_abort("names_argument", sprintf(
      "%s(): `names` must be \"readable\" or \"internal\".", fn))
  }
  if (!v7 && names == "readable") {
    .opal_abort("names_argument", sprintf(paste(
      "%s(): names = \"readable\" is for models of the new engine, made with",
      "opal_obj(opal_setup(cfg, engine = \"event_walk\")). For this one, of the engine of opal",
      "0.2.0, use names = \"internal\"."), fn))
  }
  names
}

# The rows of `e` (.opal_fit_elements()) with the label `name`. Where one estimate has several names
# (`also`), as the deviation of a year has those of its steps, each of them means it.
.opal_rows_labelled <- function(name, e) {
  k <- which(e$label %in% name)
  if (length(k)) return(k)
  which(vapply(strsplit(as.character(e$also), "; ", fixed = TRUE), function(x) any(x %in% name), NA))
}

# The rows of `e` (.opal_fit_elements()) that `name` means: one label, else a parameter or a
# quantity, or for "internal" a vector. A shared estimate comes with all its rows.
.opal_rows_named <- function(name, e, names) {
  k <- if (names == "internal") which(e$block %in% name) else .opal_rows_labelled(name, e)
  if (!length(k) && names == "readable") k <- which(e$parameter %in% name | e$quantity %in% name)
  same <- !is.na(e$position) & paste(e$block, e$position) %in% paste(e$block, e$position)[k]
  sort(union(k, which(same)))
}

# The estimated rows of `e` that `name` means, or an error of the function `fn`: `random` says
# whether those of random effects count.
.opal_estimates_named <- function(fn, name, e, names, held = NULL, random = TRUE) {
  k <- .opal_rows_named(name, e, names)
  if (!length(k)) {
    .opal_abort("parameter_name", paste0(fn, "(): ", if (names == "internal") {
      .opal_no_internal_text(name, e)
    } else .opal_no_readable_text(name, e, held, random = random)))
  }
  free <- k[!is.na(e$position[k]) & (random | !e$random[k])]
  if (length(free)) return(free)
  .opal_abort("parameter_name", sprintf("%s(): '%s' is %s.", fn, name, if (any(!is.na(e$position[k]))) {
    "a random effect, which is not one of the starting values"
  } else if (any(e$label[k] %in% held$label)) {
    "held by this point of a profile"
  } else "not estimated in this model"))
}

# The number that `values`, by name, have for each row of `e`; NA for a row that none names or
# that is not estimated.
.opal_values_by_estimate <- function(fn, values, e, names, held = NULL, random = TRUE) {
  out <- rep(NA_real_, nrow(e))
  by <- rep(NA_character_, nrow(e))
  for (name in names(values)) {
    k <- .opal_estimates_named(fn, name, e, names, held, random)
    twice <- k[!is.na(out[k]) & out[k] != values[[name]]]
    if (length(twice)) {
      .opal_abort("parameter_twice", sprintf(
        "%s(): '%s' and '%s' both mean '%s' and give it different numbers. Name each estimate once%s.",
        fn, by[twice[1L]], name, e$label[twice[1L]], if (fn == "opal_phases") paste(
          ", or give the phases in the configuration with parameter_values(phase = ), where a later",
          "call counts: see ?opal_phases") else ""))
    }
    out[k] <- values[[name]]
    by[k] <- name
  }
  out
}

# A wrong name --------------------------------------------------------------------------

# The readable word for the rows of one vector: the parameter, or the quantity where the vector has
# the parameter of several, as `par_sel` has selectivity at length and at age.
.opal_parameter_words <- function(e) {
  several <- vapply(split(e$quantity, paste(e$block, e$parameter)),
                    function(q) length(unique(q)) > 1L, NA)
  word <- ifelse(several[paste(e$block, e$parameter)], e$quantity, e$parameter)
  unname(ifelse(is.na(word), e$block, word))
}

# The one of `known` that is nearest to `name`.
.opal_nearest_name <- function(name, known) {
  known <- unique(known[!is.na(known)])
  distance <- utils::adist(name, known, ignore.case = TRUE)[1L, ]
  known[order(distance)[1L]]
}

# How to ask for the names of the other form.
.opal_other_names_text <- function(names) {
  if (names == "readable") "For internal names use names = \"internal\"." else
    "For readable names use names = \"readable\", the default."
}

# Why `name` is no readable name of an estimate, with the right one. `held`: what a point of a
# profile holds. `profile`: for opal_profile(), which takes the label of one estimate only, and
# where a script for 0.2.0's engine gives the number of an `element`. `random`: whether the function
# takes random effects.
.opal_no_readable_text <- function(name, e, held = NULL, element = NULL, profile = FALSE,
                                   random = !profile) {
  quoted <- function(x, n = 5L) .opal_enumerate(x, n, quote = TRUE)
  estimated <- !is.na(e$position) & (random | !e$random)
  what <- if (profile) "fit" else "model"
  other <- .opal_other_names_text("readable")
  if (is.numeric(element) && length(element) == 1L && sum(e$block == .opal_vector_name(name)) > 1L) {
    name <- sprintf("%s[%d]", name, as.integer(element))
  }
  vector <- sub("\\[[0-9]+\\]$", "", name)
  all <- which(e$block %in% .opal_vector_name(vector))
  if (length(all)) {
    k <- if (vector == name) all else all[as.integer(sub("^.*\\[([0-9]+)\\]$", "\\1", name))]
    if (is.na(k[1L])) {
      return(sprintf("`%s` has %d elements: %s.", vector, length(all), quoted(e$label[all])))
    }
    not <- if (vector != name || !any(estimated[k])) k[!estimated[k]]
    k <- if (length(not)) not else k[estimated[k]]
    right <- if (profile || vector != name) e$label else .opal_parameter_words(e)
    why <- if (!length(not)) "" else if (any(!is.na(e$position[not]))) {
      paste(", random effects, which", if (profile) "have no profile" else "are not starting values")
    } else if (any(e$label[not] %in% held$label)) {
      ", held by this point of a profile"
    } else paste(", not estimated in this", what)
    # opal_estimates()$engine_name counts the estimates, not the elements.
    counted <- which(estimated & e$engine_name %in% paste0(e$block[all[1L]],
                                                           substring(name, nchar(vector) + 1L)))
    counted <- setdiff(counted[!duplicated(e$position[counted])], k)
    return(paste(c(
      sprintf("readable names are asked for: `%s` is %s%s.", name, quoted(right[k]), why),
      if (vector != name && length(counted)) {
        sprintf("As a number of the estimates, as in the column `engine_name`, it is %s.",
                quoted(e$label[counted]))
      },
      if (profile && !length(not)) "The values are in the unit of opal_estimates().",
      # Of no use where the other name is refused too.
      if (!length(not)) other),
      collapse = " "))
  }
  if (profile && !any(estimated)) {
    return(paste0("no fixed effect is estimated in this ", if (is.null(held)) "fit" else
      "point of a profile", ", so nothing in it has a profile."))
  }
  if (!any(estimated)) return("nothing that this function takes is estimated in this model.")
  rows <- e$parameter %in% name | e$quantity %in% name
  if (any(rows & !is.na(e$position)) && !any(rows & estimated)) {
    return(sprintf("the estimates of '%s' are random effects, which have no profile.", name))
  }
  # The parameter is right and its year, age or number is not.
  own <- e$label[estimated & sub("\\[.*$", "", e$label) %in% sub("\\[.*$", "", name)]
  if (grepl("[", name, fixed = TRUE) && length(own) > 1L) {
    return(sprintf("there is no '%s' in this %s. The estimates go from '%s' to '%s'. %s", name, what,
                   own[1L], own[length(own)], other))
  }
  known <- estimated & !duplicated(paste(e$block, e$position))
  known <- if (profile) e$label[known] else unique(.opal_parameter_words(e)[known])
  like <- e$label[estimated & startsWith(e$label, name) & nzchar(name)]
  every <- c(if (!profile) c(.opal_parameter_words(e), e$parameter)[rep(estimated, 2L)],
             e$label[estimated])
  paste(c(
    sprintf("no estimate has the name '%s'. %s %s.", name,
            if (length(like)) "These begin with it:" else "There are",
            quoted(if (length(like)) like else known, 10L)),
    if (!length(like) && nzchar(name)) {
      sprintf("The nearest name is '%s'.", .opal_nearest_name(name, every))
    }, paste(if (profile) "opal_estimates(x)" else "opal_parameter_names(x)", "has all."), other),
    collapse = " ")
}

# The same for a name that is no vector of the engine.
.opal_no_internal_text <- function(name, e) {
  vector <- sub("\\[[0-9]+\\]$", "", name)
  own <- .opal_vector_name(vector)
  k <- .opal_rows_named(name, e, "readable")
  text <- if (own != vector && own %in% e$block) {
    sprintf("on the new engine `%s` is `%s`.", vector, own)
  } else if (vector %in% e$block) {
    sprintf("give the whole vector `%s`, without a number.", vector)
  } else if (length(k)) {
    sprintf("internal names are asked for: '%s' is %s.", name,
            .opal_enumerate(sprintf("`%s`", unique(e$block[k])), conjunction = "or"))
  } else {
    sprintf("there is no vector `%s` in this model. The nearest name is `%s`.", name,
            .opal_nearest_name(name, e$block))
  }
  paste(text, .opal_other_names_text("internal"), "opal_parameter_names(x) has both.")
}

# The table ------------------------------------------------------------------------------

#' Readable and internal names of parameters
#'
#' A parameter has two names. The **readable** name is that of the configuration
#' and of [opal_estimates()], with values in a unit such as tonnes or years:
#' `"B0"`, `"recruitment_deviation[2003]"`, `"longline:l50"`. The **internal**
#' name is that of the vector that the engine estimates, with values on the
#' scale of the estimation: `"log_B0"`, `"rdev_est"`, `"par_sel"`.
#' `opal_parameter_names()` gives the table that maps one to the other, for all
#' parameters or for those of one model.
#'
#' [opal_profile()], [opal_phases()] and [opal_jitter()] take readable names, and
#' internal ones with `names = "internal"`. Models of the engine of opal 0.2.0
#' have internal names only in these functions.
#'
#' @section All parameters:
#' `r .opal_parameter_names_rd()`
#'
#' The internal names are those of the new engine
#' (`opal_setup(engine = "event_walk")`) and of the engine of opal 0.2.0. Scale is
#' what the engine does with a value: "log" takes its logarithm, "per step"
#' turns a rate per year into one per model step, and "in steps" counts an age in
#' model steps. Some rows are not estimated by any engine, such as natural mortality
#' and the reference ages: their internal names are those of its data, and the three
#' functions do not take them. In the scales of selectivity, m and s are the mean and the standard
#' deviation of the middles of the length bins, or of the ages. An empty internal
#' name means that this engine has no vector of that name.
#'
#' @param x Nothing, for the table of all parameters; or a model: an [opal_obj()],
#'   fitted or not, the value of [opal_setup()], or an [opal_config()], which is set
#'   up for the new engine.
#' @return A data frame. Without `x` one row for each parameter that opal can run,
#'   and for each slot of a selectivity form, with
#'   * `parameter` and `slot`: the readable names. The label of a slot in a
#'     model begins with the version, as in `"longline:l50"`;
#'   * `meaning`, and `unit` of the readable value with the default units of
#'     [opal_config()] (no unit for ratios, exponents and values on the log scale);
#'   * `scale`: that of the internal value (see below);
#'   * `internal` and `internal_0.2.0`: the names of the vector on the new engine
#'     and on that of opal 0.2.0.
#'
#'   With `x` one row for each element of the vectors of that model, with
#'   * `label`: the readable name, as in [opal_estimates()]. An element that cannot
#'     be named, in a model made from a data list, has its internal name, with
#'     `place` as its number ([opal_estimates()] numbers the estimates);
#'   * `quantity`, `parameter`, `version`, `target`, `group`, `index`, `slot`,
#'     `year`, `step_in_year`, `age` and `unit`, as there;
#'   * `status`: `"estimated"`, `"random"` (a random effect), `"fixed"`, or
#'     `"held"` by a point of a profile;
#'   * `shared`: the labels of the other elements with the same estimate;
#'   * `internal` and `place`: the vector, and the place of the element in it, which
#'     is `element` of [opal_profile()];
#'   * `engine_name`: the name of the estimate in `opt$par` and in
#'     [opal_estimates()]. Its number counts the estimates, not the elements.
#'
#'   Values that the engine holds as data, such as natural mortality, are only in the
#'   first table.
#' @seealso [opal_estimates()] for the values, [parameter_values()] and
#'   [opal_config_parameters] for the configuration.
#' @family assessment workflow
#' @examples
#' names <- opal_parameter_names()
#' names[1:4, c("parameter", "unit", "scale", "internal", "internal_0.2.0")]
#' \donttest{
#' # The elements of a model, here of its configuration, and the readable name of one.
#' inputs <- opaka_quickstart_inputs()
#' cfg <- opal_from_legacy(inputs$data, list(first_year = 1, dt = 1), inputs$parameters,
#'                         inputs$map)
#' names <- opal_parameter_names(cfg)
#' names$label[names$internal == "rdev_est" & names$place == 3]
#' }
#' @export
opal_parameter_names <- function(x = NULL) {
  if (is.null(x)) return(.opal_all_parameter_names())
  x <- .opal_named_model(x)
  e <- .opal_fit_elements(x, .opal_names_context(x, .opal_sel_names_context(x)))
  held <- x[["pinned"]]$at
  place <- stats::ave(seq_len(nrow(e)), e$block, FUN = seq_along)
  status <- ifelse(is.na(e$position), "fixed", ifelse(e$random, "random", "estimated"))
  status[paste(e$block, place) %in% paste(held$parameter, held$position)] <- "held"
  label <- ifelse(is.na(e$parameter), .opal_place_names(e), e$label)
  out <- data.frame(label = label, e[c("quantity", "parameter", "version", "target", "group",
                                       "index", "slot", "year", "step_in_year", "age", "unit")],
                    status = status, shared = .opal_shared_labels(label, e), internal = e$block,
                    place = place, engine_name = e$engine_name)
  row.names(out) <- NULL
  out
}

# For each of the elements `e`, the labels of the others with the same estimate.
.opal_shared_labels <- function(label, e) {
  out <- e$also
  id <- ifelse(is.na(e$position), NA, paste(e$block, e$position))
  for (k in split(seq_along(id), id)) {
    if (length(k) > 1L) out[k] <- vapply(k, function(i) paste(label[setdiff(k, i)], collapse = "; "), "")
  }
  out
}

# What .opal_fit_elements() reads of a model, for each form in which a model can be given.
.opal_named_model <- function(x) {
  if (inherits(x, "opal_config")) {
    # What is said of the model is said by the user's own opal_setup().
    x <- suppressWarnings(suppressMessages(opal_setup(x, engine = "event_walk")))
  }
  if (inherits(x, "opal_setup")) x <- suppressWarnings(suppressMessages(opal_obj(x)))
  .opal_refuse_point(x)
  if (!inherits(x, "opal_obj")) {
    .opal_abort("parameter_names_model", paste(
      "opal_parameter_names(): `x` must be a configuration, the value of opal_setup() or an",
      "opal_obj. Without `x` it gives the table of all parameters."))
  }
  validate_opal_obj(x)
  if (is.null(x$parameters) || is.null(x$map)) {
    .opal_abort("parameter_names_model", paste(
      "opal_parameter_names(): the parameters and the map of this model are not made yet. Run",
      "x <- opal_build(x) first."))
  }
  x
}

# The selectivity of a model of 0.2.0's engine, for its names; NULL without a record of it.
.opal_sel_names_context <- function(x) {
  if (!.opal_is_v7(x)) tryCatch(.opal_sel_fit_context(x), error = function(e) NULL)
}

# The table of opal_parameter_names() without a model, in the default units.
.opal_all_parameter_names <- function() {
  old <- .opal_parameter_spec$engine
  spec <- .opal_parameter_spec[!is.na(old), ]
  old <- old[!is.na(old)]
  units <- list(b0_unit = "t", length_units = "cm", mass_units = "kg")
  new <- .opal_vector_name(old)
  new[spec$parameter %in% c(.opal_engine_in_tables, .opal_later_form_parameters())] <- NA
  time <- c(rate = "per step", age = "in steps", none = "")[spec$scale]
  scale <- ifelse(spec$transform == "none", time,
                  paste0(spec$transform, ifelse(nzchar(time), ", ", ""), time))
  all <- data.frame(
    parameter = spec$parameter, slot = NA_character_,
    meaning = unname(.opal_parameter_meanings[spec$parameter]),
    unit = vapply(spec$parameter, .opal_parameter_unit, "", record = units, USE.NAMES = FALSE),
    scale = unname(ifelse(nzchar(scale), scale, "none")), internal = new,
    internal_0.2.0 = old)
  k <- match("selectivity", all$parameter)
  all$scale[k] <- "by slot"
  slots <- .opal_slot_names(units)
  slots <- cbind(all[rep(k, nrow(slots)), c("parameter", "internal", "internal_0.2.0")], slots)
  out <- rbind(all[seq_len(k), ], slots[names(all)], all[-seq_len(k), ])
  row.names(out) <- NULL
  out
}

# The parameters that only forms of a later stage have.
.opal_later_form_parameters <- function() {
  entries <- unlist(lapply(unname(.opal_forms), `[[`, "forms"), recursive = FALSE)
  now <- vapply(entries, function(entry) identical(entry$stage, "1a"), NA)
  of <- function(entries) unlist(lapply(entries, `[[`, "parameters"), use.names = FALSE)
  setdiff(of(entries[!now]), of(entries[now]))
}

# The named slots of all selectivity forms, first those at length, then those at age that have
# another name there.
.opal_slot_names <- function(units) {
  forms <- .opal_form_names("selectivity_length")
  slots <- do.call(rbind, lapply(forms, .opal_form_slots, quantity = "selectivity_length"))
  slots <- slots[slots$kind != "unused", ]
  one <- function(slot, unit, meaning) {
    data.frame(slot = slot, meaning = meaning, scale = unname(.opal_slot_scales[slots$kind]),
               unit = ifelse(vapply(.opal_sel_kinds[slots$kind], `[[`, NA, "unit"), unit, NA))
  }
  meaning <- unname(.opal_slot_meanings[slots$slot])
  own <- slots$age != slots$slot
  # A slot with a name of its own at age is a length by this one.
  unit <- ifelse(own, units$length_units, paste(units$length_units, "or yr"))
  rbind(one(slots$slot, unit, meaning),
        one(slots$age, "yr", gsub("length", "age", meaning))[own, ])
}

# The same table for the help page.
.opal_parameter_names_rd <- function() {
  all <- .opal_all_parameter_names()
  code <- function(x) ifelse(is.na(x), "", sprintf("\\code{%s}", x))
  # roxygen2 escapes the percent signs.
  text <- function(x) ifelse(is.na(x), "", x)
  name <- ifelse(is.na(all$slot), code(all$parameter), paste0("slot ", code(all$slot)))
  rows <- paste(name, text(all$meaning), text(all$unit), text(all$scale), code(all$internal),
                code(all[["internal_0.2.0"]]), sep = " \\tab ")
  head <- "Readable name \\tab Meaning \\tab Unit \\tab Scale \\tab Internal, new engine \\tab Internal, 0.2.0"
  paste0("\\tabular{llllll}{\n", paste(c(head, rows), collapse = " \\cr\n"), "\n}")
}
