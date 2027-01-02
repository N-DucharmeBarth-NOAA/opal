# opal_setup(): validation and the engine inputs (#243) -------------------------------
#
# dev/CONFIG-SPEC.md sections 6.1 and 9.4-9.5. opal_setup() checks a
# configuration in plain R, in phases, and reports problems in the user's
# terms (tables, rows, fleets and indices, never array positions). Within a
# phase every problem is collected; a phase with errors stops setup with one
# condition listing them all, so later phases (which assume the earlier
# ones passed) cannot report problems that follow from them. Messages and
# warnings are signalled as they arise and recorded in the returned
# object's `messages` table (gap A13). In stage 1a setup then writes the
# 0.2.0 engine's inputs through the adapter (section 8, .opal_adapter()).

#' Check a configuration and build the model's inputs
#'
#' `opal_setup()` validates an [opal_config()] object and turns it into the
#' inputs of the model, which [opal_obj()] takes: `opal_obj(opal_setup(cfg))`.
#'
#' **Two engines.** An engine is the code that calculates the model. `"0.2.0"`
#' is that of opal 0.2. `"event_walk"` is the new one, which will replace it. It
#' is still being connected: a model set up for it can be built, updated, saved,
#' read, fitted ([opal_fit()], [opal_attach_fit()]) and checked, and
#' [opal_report()], [opal_diagnose()] and [opal_derived()] give its values,
#' [opal_estimates()] and [opal_data_weights()] its estimates and data weights;
#' [opal_compare()] compares it with other fits and [init_from()] takes start
#' values from it. [opal_profile()], [opal_jitter()], [opal_multistart()] and
#' [opal_grid()] work on it, and MCMC with [opal_mcmc()] and [opal_posterior()].
#' The tables and plots of the fit to the data and of the stock do too ([get_composition_fit()],
#' [get_ssb()]). Projections, reference points, residuals and the bias adjustment after a fit do not yet: such a
#' function stops with an error of class
#' `opal_engine_unsupported`. Under the default preset the
#' two are not the same model in every detail, for example in how often the prior
#' of a shared value counts. `print()` and `summary()` say which one is used, and
#' opal never changes it by itself.
#'
#' **What is checked.** The configuration's tables and settings
#' (`config_format`, columns and types, the calendar against its settings),
#' the structure tables (partitions, versions and the version map,
#' recruitment, spawning, timing, outputs), references between tables (every
#' fleet, index, pool, partition group, version and step a row names), the
#' number of per-step, per-age, per-bin and per-slot rows against the
#' calendar, the age classes and the length grid, parameter values, bounds,
#' transforms and priors, the likelihood rows and the mapping of composition
#' bins onto the model's length grid, phases, and finally what this version
#' of the engine runs: rows that a later stage adds (a catch method, timing,
#' partitions, reserved forms and quantities) are kept in the configuration
#' and reported with the stage that adds them.
#'
#' **Problems are collected.** The checks run in phases (format, structure,
#' references, row counts, parameter values, likelihood and bins, phases,
#' engine, inputs). Every problem of a phase is reported together (an
#' ordinary R error in a check after problems were found in its phase is
#' reported with them, as `setup_errors`),
#' in one error of class `opal_setup_errors` that also carries the class of
#' each problem (`opal_setup_reference`, `opal_stage_sex`, ...), the
#' problems (`problems`, a data frame of `id` and `text`) and the messages
#' issued so far (`messages`). A check that needs what an earlier one found
#' broken is not made, and later phases do not run, so a problem is not
#' reported twice through its consequences. Composition bins that fail are
#' reported once for each fleet, type (length or weight) and kind of fault,
#' with the number of samples.
#'
#' **Messages** (unit conversions, rebinned compositions, defaults in use,
#' a length grid shorter than the largest fish, ...) are issued as they
#' arise and kept in the result's `messages` table, which `print()` shows.
#'
#' @param cfg An [opal_config()] object.
#' @param engine The engine that runs the model: `"0.2.0"` (the default) or
#'   `"event_walk"`, written in full. See "Two engines".
#' @return An `opal_setup` object: a list with `config` (the configuration),
#'   `messages` (a data frame of `phase`, `id`, `kind` and `text` for every
#'   message and warning setup issued; `id` is NA for warnings of the data
#'   preparation of 0.2.0's engine), `engine`, and the inputs of the engine,
#'   which are internal and may change between versions. With `engine = "0.2.0"`
#'   they are `inputs` (`data`, `parameters`, `map`, `bounds`, `random` and
#'   `phases`; `NULL` for a model that this engine cannot build, such as one
#'   without length bins: a message says why, and [opal_obj()] stops); with
#'   `"event_walk"` they are `engine_inputs`. Pass it to [opal_obj()].
#' @details Errors, warnings and messages are conditions of class
#'   `opal_<id>`, with the ids of dev/CONFIG-SPEC.md section 9.4 and 9.5;
#'   collected errors are also of class `opal_setup_errors`. A first
#'   argument that is not an `opal_config`, or another `engine`, is
#'   `opal_setup_argument`.
#' @seealso [opal_config()], [opal_obj()]
#' @examples
#' cfg <- opal_from_legacy(opaka_quickstart_inputs()$data,
#'                         list(first_year = 1949, dt = 1),
#'                         opaka_quickstart_inputs()$parameters,
#'                         opaka_quickstart_inputs()$map)
#' setup <- opal_setup(cfg)
#' setup
#' obj <- opal_obj(setup)
#' @export
opal_setup <- function(cfg, engine = c("0.2.0", "event_walk")) {
  if (!inherits(cfg, "opal_config")) {
    .opal_abort("setup_argument", sprintf(
      "opal_setup(): `cfg` must be an opal_config object (see opal_config()), not %s.",
      .opal_class_name(cfg)))
  }
  engine <- if (missing(engine)) .opal_engine_names[1L] else .opal_setup_engine(engine)
  new <- engine == "event_walk"
  state <- new.env(parent = emptyenv())
  state$messages <- .opal_setup_messages_empty()
  cfg <- .opal_mark_utf8(cfg)
  # As the object stores it; with 0.2.0's engine opal_obj() does the like.
  if (new) cfg <- .opal_drop_readr(cfg)
  state$cfg <- cfg
  phase <- function(name, checks) .opal_setup_phase(state, name, checks)
  # The composition samples in the calendar's steps, made once for the checks that use them.
  samples <- function(cfg) state$samples <- state$samples %||% .opal_setup_composition_steps(cfg)

  phase("format", list(function(cfg, issue) state$cfg <- .opal_migrate_config(cfg),
                       .opal_setup_check_format, .opal_setup_check_setting_targets,
                       .opal_setup_check_integer_codes))
  cfg <- state$cfg
  phase("structure", list(.opal_setup_check_structure))
  phase("references", list(.opal_setup_check_parameter_references,
                           .opal_setup_check_likelihood_references,
                           .opal_setup_check_phase_references))
  # Row counts after references: a row whose version or target is unknown
  # would otherwise also count as missing from its version.
  phase("counts", list(.opal_setup_check_row_counts,
                       .opal_setup_check_likelihood_rows,
                       function(cfg, issue) .opal_setup_check_required_parameters(cfg, issue, new),
                       .opal_setup_check_observation_timing,
                       function(cfg, issue) {
                         .opal_setup_check_composition_samples(cfg, issue, samples(cfg))
                       },
                       .opal_setup_check_split_steps,
                       .opal_setup_check_catch_shares,
                       .opal_setup_check_catch_interval,
                       function(cfg, issue) .opal_setup_check_biology(cfg, issue, new)))
  phase("values", c(if (new) list(.opal_setup_check_shared_init), list(
                       .opal_setup_check_parameter_values,
                       .opal_setup_check_selectivity,
                       .opal_setup_check_growth_values,
                       .opal_setup_check_shares,
                       .opal_setup_check_priors,
                       .opal_setup_check_random_density)))
  # Narrow bins are looked at only with sound likelihood options.
  sound_likelihood <- TRUE
  phase("likelihood", list(function(cfg, issue) {
                             .opal_setup_check_likelihood_values(cfg, function(id, text) {
                               sound_likelihood <<- FALSE
                               issue(id, text)
                             }, new)
                           },
                           function(cfg, issue) {
                             .opal_setup_check_composition_bins(cfg, issue, new, sound_likelihood)
                           },
                           .opal_setup_message_units,
                           function(cfg, issue) .opal_setup_message_composition_n(cfg, samples(cfg)),
                           .opal_setup_message_dispersion_unused))
  phase("phases", list(.opal_setup_check_phases))
  phase("engine", c(.opal_setup_stage_checks,
                    if (new) list(.opal_stage_check_new_outputs) else
                      list(.opal_stage_check_outputs, .opal_setup_message_new_engine_only),
                    list(.opal_setup_check_mixed_catchability,
                         .opal_setup_message_catchability,
                         .opal_setup_message_catchability_unit,
                         .opal_setup_message_versions_without_data)))
  # `inputs` are those of the 0.2.0 engine: NULL for a model that only the new engine can
  # run. The new engine's inputs are made for every model, so that what is wrong with
  # them is said here; with engine = "0.2.0" only the diagnostics use them.
  inputs <- NULL
  sel_versions <- context <- NULL
  engine_inputs <- NULL
  phase("inputs", list(.opal_setup_check_fleet_selectivity))
  phase("inputs", if (new) list(function(cfg, issue) {
    engine_inputs <<- .opal_engine_inputs(cfg)
  }, function(cfg, issue) {
    if (!is.null(engine_inputs)) .opal_setup_check_outputs(cfg, engine_inputs, issue)
  }) else list(function(cfg, issue) {
    if (length(.opal_adapter_limits(cfg))) return(invisible(NULL))
    inputs <<- .opal_setup_inputs(cfg, rebinned = any(state$messages$id == "setup_bins_rebinned"),
                                  on_context = function(ctx) {
                                    sel_versions <<- ctx$sel_version
                                    context <<- ctx
                                  })
  }, function(cfg, issue) {
    # Not after an error of the adapter, which has said what is wrong.
    if (!is.null(inputs) || length(.opal_adapter_limits(cfg))) {
      engine_inputs <<- .opal_engine_inputs_beside(cfg, inputs)
    }
  }))
  # Without a sound mortality there are no unfished numbers to say anything of.
  sound_mortality <- TRUE
  phase("diagnostics", c(
    list(function(cfg, issue) .opal_setup_check_terminal_mortality(
           engine_inputs, function(id, text) {
             sound_mortality <<- FALSE
             issue(id, text)
           }, identical(.opal_setting(cfg, "preset"), "legacy")),
         function(cfg, issue) .opal_setup_check_length_at_age(cfg, engine_inputs, issue),
         function(cfg, issue) .opal_setup_message_growth_ages(cfg, engine_inputs),
         function(cfg, issue) .opal_setup_message_grid_short(cfg, engine_inputs),
         function(cfg, issue) .opal_setup_message_grid_start(cfg, engine_inputs),
         function(cfg, issue) .opal_setup_message_grid_tails(cfg, engine_inputs),
         function(cfg, issue) .opal_setup_message_catchability_start(cfg, engine_inputs),
         function(cfg, issue) .opal_setup_message_bias_adjustment(engine_inputs, new)),
    if (!new || identical(.opal_setting(cfg, "preset"), "legacy")) {
      list(.opal_setup_message_bias_fixed)
    },
    if (new) list(
      function(cfg, issue) .opal_setup_message_bias_unused(cfg, engine_inputs),
      function(cfg, issue) .opal_setup_check_deviation_weight(cfg, engine_inputs, issue)),
    list(function(cfg, issue) {
      if (!sound_mortality || is.null(engine_inputs)) return(invisible(NULL))
      if (new) return(.opal_engine_spawning_message(engine_inputs))
      # On the engine of 0.2.0 the youngest class counts: only a stock without any is an error.
      engine_inputs$options$spawning_classes <- "all"
      .opal_engine_youngest_spawning(engine_inputs)
    }),
    if (new) list(function(cfg, issue) .opal_setup_message_weight_of_selected(cfg, engine_inputs),
                  function(cfg, issue) .opal_setup_check_prior_random(cfg, issue)),
    # Creep can be given after the import, which then had nothing to say.
    list(function(cfg, issue) if (.opal_indices_as_imported(cfg)) .opal_legacy_message_creep(cfg)),
    # The new engine's inputs say it, or setup_composition_snapshot under the default preset.
    if (!new) list(function(cfg, issue) .opal_warn_compositions_without_catch(
      inputs$data, as.character(cfg$data$fleets$fleet), cfg$calendar)),
    list(.opal_setup_message_parameter_unused, .opal_setup_message_part_default_fecundity,
         .opal_setup_message_old_default_fecundity,
         .opal_setup_message_defaults)))

  if (new) {
    return(structure(list(config = cfg, engine_inputs = engine_inputs,
                          messages = state$messages, engine = engine), class = "opal_setup"))
  }
  # `sel_versions`: the active selectivity version of each fleet, as the adapter derived it
  # (kept for the fit outputs, CONFIG-SPEC 5.12a). `names`: what else names a fit's
  # parameters and who wrote their rows.
  structure(list(config = cfg, inputs = inputs, messages = state$messages, engine = engine,
                 sel_versions = sel_versions,
                 names = .opal_names_record(cfg, context, inputs$parameters)),
            class = "opal_setup")
}

# The argument `engine`, matched exactly: an engine is never chosen by a guess.
.opal_setup_engine <- function(engine) {
  if (is.character(engine) && length(engine) == 1L && engine %in% .opal_engine_names) {
    return(engine)
  }
  .opal_abort("setup_argument", sprintf(
    "opal_setup(): `engine` must be %s.",
    .opal_enumerate(paste0("\"", .opal_engine_names, "\""), conjunction = "or")))
}

# Bounds of random effects, which the model does not use, when they are not the defaults. As the
# adapter's message for the 0.2.0 engine.
.opal_setup_message_random_bounds <- function(inputs) {
  for (name in inputs$random) {
    spec <- .opal_legacy_spec(.opal_vector_name(name, "0.2.0"))
    r <- inputs$bounds[inputs$bounds$parameter == name, , drop = FALSE]
    if (any(r$lower != spec$engine_lower | r$upper != spec$engine_upper)) {
      .opal_inform("setup_legacy_random_bounds", sprintf(
        "Bounds of '%s' are not used: it is a random effect, and the engine bounds fixed effects only.",
        spec$parameter))
    }
  }
}

# A fleet with selectivity at length and values in weight takes the selected fish of each age,
# but with a weight at age only nothing says how much more a longer one weighs (R58).
.opal_setup_message_weight_of_selected <- function(cfg, inputs) {
  if (inputs$options$length_within_age != "selected") return(invisible(NULL))
  pairs <- .opal_selects_by_length(inputs)
  if (!length(pairs)) return(invisible(NULL))
  # The fleets of the catches and indices in weight that use one of them.
  named <- function(table, fleet) {
    biology <- inputs$events$biology[match(table$event, inputs$events$event)]
    fleet[table$in_weight & .opal_key(biology, table$selectivity) %in% pairs]
  }
  index <- inputs$index_records
  fleets <- unique(c(named(inputs$removals, inputs$removals$fleet),
                     named(index, cfg$data$indices$fleet[index$row])))
  .opal_inform("setup_weight_of_selected", sprintf(paste(
    "Weight is given at age only. %s %s by length within an age class, but the catch or index",
    "is weighed with the mean weight of the class, so too many or too few fish are removed for a",
    "catch in weight. Give biology() `length_weight` as well as `weight`."),
    .opal_enumerate(fleets, quote = TRUE), if (length(fleets) == 1L) "selects" else "select"))
}

# The uses of a number of `biology` with one of `selectivity` (.opal_key()) in a value in weight,
# with a weight at age only and a curve at length, under which the selected fish of an age class
# differ from all fish of it, in partitions that both have. Left out where their mean lengths
# differ by less than 1% in every class, as for a curve that takes them all. Classes of which the
# fleet takes under 1% of what it takes of the fullest do not count.
.opal_selects_by_length <- function(inputs) {
  biology <- inputs$biology
  curves <- inputs$selectivity
  sets <- inputs$partition_sets
  at_age <- !is.na(biology$weight) & is.na(biology$length_weight) &
    !(inputs$versions$basis[biology$weight] %in% "length")
  mid <- inputs$length_bins$mid
  once <- .opal_once()
  selects <- function(b, s) {
    if (!length(intersect(sets[[biology$partition_set[b]]], sets[[curves$partition_set[s]]]))) {
      return(FALSE)
    }
    key <- once(paste("key", b), .opal_engine_key(
      .opal_engine_growth_at_age(biology[b, ], inputs$parameters, inputs), inputs))
    curve <- .opal_engine_selectivity_curve(curves$at_length[s], inputs$parameters, inputs)
    taken <- colSums(key * curve)
    # A curve that takes nothing, all of it off the bins, selects nothing either.
    k <- which(taken > 0 & taken >= 0.01 * max(taken))
    all <- colSums(key * mid) / colSums(key)
    any(abs(colSums(key * curve * mid) / taken / all - 1)[k] >= 0.01)
  }
  uses <- unique(.opal_engine_selectivity_uses(inputs))
  uses <- uses[uses$in_weight, , drop = FALSE]
  found <- vapply(seq_len(nrow(uses)), function(i) {
    rows <- expand.grid(b = which(biology$biology == uses$biology[i] & at_age),
                        s = which(curves$selectivity == uses$selectivity[i] & !is.na(curves$at_length)))
    any(as.logical(mapply(selects, rows$b, rows$s)))
  }, NA)
  .opal_key(uses$biology, uses$selectivity)[found]
}

# A prior on a recruitment or initial deviation that is a random effect is a second density
# for it: the fit would read their product, with a smaller SD than `sigma_r` says, and
# simulate() could draw from neither. With a weight of 0 for the density of the deviations the
# prior is the only one, as it is for any other random effect. Under the legacy preset the fit
# is that of 0.2.0, and only simulate() stops.
.opal_setup_check_prior_random <- function(cfg, issue) {
  if (.opal_setting(cfg, "preset") == "legacy") return(invisible(NULL))
  weight <- function(component) .opal_scalar_lambda(cfg$likelihood, component)
  if (weight("prior") == 0) return(invisible(NULL))
  p <- cfg$parameters
  own <- c(recruitment_deviation = weight("recruitment"),
           initial_deviation = weight("initial_recruitment"))
  counts <- p$parameter %in% names(own)[own != 0] & p$random %in% TRUE & p$estimate %in% TRUE &
    !(p$prior %in% "none") & p$prior_lambda != 0
  for (parameter in unique(p$parameter[counts])) {
    n <- sum(counts & p$parameter == parameter)
    issue("setup_prior_random", sprintf(paste(
      "'%s' has %d %s with a prior: as random effects they have their density already, with",
      "`sigma_r`. Remove the prior: cfg <- priors(cfg, \"%s\", prior = \"none\")."),
      parameter, n, if (n == 1L) "element" else "elements", parameter))
  }
}

# The new engine's inputs of a model that runs on the 0.2.0 engine. `inputs` are the
# adapter's, NULL when that engine cannot run the model. Messages about what only the new
# engine does are held back: the 0.2.0 engine says itself what it does (composition_no_catch,
# setup_truncate_tails). Goes with #309.
.opal_engine_inputs_beside <- function(cfg, inputs) {
  new_engine <- function(m) if (!is.null(inputs)) invokeRestart("muffleMessage")
  withCallingHandlers(.opal_engine_inputs(cfg),
                      opal_setup_composition_snapshot = new_engine,
                      opal_setup_composition_outside = new_engine,
                      opal_setup_dirichlet_empty = new_engine,
                      # The adapter and the diagnostics give these where the 0.2.0 engine runs
                      # the model.
                      opal_composition_no_catch = function(w) invokeRestart("muffleWarning"),
                      opal_setup_truncate_tails = function(w) invokeRestart("muffleWarning"),
                      opal_setup_legacy_random_bounds = function(m) invokeRestart("muffleMessage"),
                      opal_setup_dm_integerization = function(m) invokeRestart("muffleMessage"),
                      # The 0.2.0 engine pools the tails also with tails = "truncate", so its
                      # samples can be without the empty bins of the new engine's, and
                      # the model runs.
                      opal_setup_dirichlet_zero = function(e) {
                        if (!is.null(inputs) && !.opal_adapter_dirichlet_zero(inputs$data)) {
                          invokeRestart("opal_empty_dirichlet")
                        }
                      },
                      # The 0.2.0 engine counts the prior of every element that
                      # shares a value.
                      opal_setup_share_conflict = function(e) {
                        if (!is.null(findRestart("opal_every_prior"))) {
                          invokeRestart("opal_every_prior")
                        }
                      })
}

# Whether a Dirichlet sample that counts has an empty bin in the data of the 0.2.0 engine, whose
# objective then has no value. Goes with #309.
.opal_adapter_dirichlet_zero <- function(data) {
  any(vapply(c("lf", "wf"), function(type) {
    of <- function(name) data[[paste0(type, "_", name)]]
    if (!identical(as.integer(of("switch")), 2L)) return(FALSE)
    fleet <- of("fishery_f")
    counts <- data$removal_switch_f[fleet] == 0 & get_lambdas(data)[[type]][fleet] != 0
    any(vapply(which(counts), function(j) {
      obs <- of("obs_data")$obs[[j]]
      if (is.list(obs)) return(any(vapply(obs, function(x) sum(x) > 0 && any(x == 0), TRUE)))
      any(obs[rowSums(obs) > 0, ] == 0)
    }, logical(1)))
  }, logical(1)))
}

#' @rdname opal_setup
#' @param x An `opal_setup` object.
#' @param ... Unused.
#' @export
print.opal_setup <- function(x, ...) {
  cfg <- x$config
  setting <- function(name) .opal_setting(cfg, name)
  cat("<opal_setup> for the opal", x$engine, "engine\n")
  cat(sprintf("Calendar: model years %d-%d, dt = %s (%d steps); catch method %s\n",
              setting("first_year"), setting("last_year"), format(setting("dt")),
              nrow(cfg$calendar), setting("catch_method")))
  cat(sprintf("Fleets: %s\n", .opal_enumerate(cfg$data$fleets$fleet, max = 10L)))
  indices <- unique(cfg$data$indices$index)
  if (length(indices)) cat(sprintf("Indices: %s\n", .opal_enumerate(indices, max = 10L)))
  pt <- cfg$parameters
  est <- pt[.opal_setup_effective_estimate(cfg), , drop = FALSE]
  count <- function(rows) {
    sum(is.na(rows$share)) +
      nrow(unique(rows[!is.na(rows$share), c("quantity", "parameter", "share"), drop = FALSE]))
  }
  n_random <- count(est[est$random %in% TRUE, , drop = FALSE])
  cat(sprintf("Parameters: %d rows, %d estimated (%sa shared element counts once)\n", nrow(pt),
              count(est), if (n_random) {
                sprintf("%d fixed effects, %d random effects; ", count(est) - n_random, n_random)
              } else ""))
  origins <- table(factor(pt$origin, levels = .opal_structure_options$origin))
  cat("Parameter rows by origin:",
      paste(sprintf("%s %d", names(origins), as.integer(origins)), collapse = ", "), "\n")
  if (x$engine == "0.2.0" && is.null(x$inputs)) {
    cat(sprintf("Needs engine = \"event_walk\"; the engine of opal 0.2.0 cannot build it: %s.\n",
                paste(.opal_adapter_limits(cfg), collapse = "; ")))
  }
  m <- x$messages
  if (!nrow(m)) {
    cat("Messages: none\n")
  } else {
    cat(sprintf("Messages (%d):\n", nrow(m)))
    for (i in seq_len(nrow(m))) {
      text <- sub("\n$", "", m$text[i])
      cat(sprintf("  [%s] %s: %s\n", m$kind[i], if (is.na(m$id[i])) "engine" else m$id[i],
                  text))
    }
  }
  invisible(x)
}

# The phase runner ------------------------------------------------------------------

.opal_setup_messages_empty <- function() {
  .opal_data_frame(list(phase = character(), id = character(), kind = character(),
                        text = character()), 0L)
}

# Runs the checks of one phase. Each check is function(cfg, issue): it calls
# issue(id, text) for every problem it finds and carries on, or stops with a
# classed opal condition, which
# is recorded as one problem of the phase. Messages and warnings of class
# opal_condition are recorded and passed on. At the end of a phase with
# problems, setup stops with one opal_setup_errors condition.
.opal_setup_phase <- function(state, phase, checks) {
  problems <- list()
  issue <- function(id, text) {
    problems[[length(problems) + 1L]] <<- list(id = id, text = text)
    invisible(NULL)
  }
  record <- function(cond, kind, id = cond$id) {
    state$messages <- rbind(state$messages, .opal_data_frame(list(
      phase = phase, id = id, kind = kind, text = conditionMessage(cond)), 1L))
  }
  for (check in checks) {
    withCallingHandlers(
      tryCatch(check(state$cfg, issue),
               error = function(e) {
                 if (inherits(e, "opal_condition")) {
                   issue(e$id, conditionMessage(e))
                 } else if (length(problems)) {
                   # An ordinary R error after problems were found: most
                   # likely a consequence of them. Report them, not the
                   # error alone.
                   issue("setup_errors", sprintf(
                     "A later check of this phase could not run (%s); fix the problems above first.",
                     conditionMessage(e)))
                 } else {
                   stop(e)
                 }
               }),
      message = function(m) if (inherits(m, "opal_condition")) record(m, "message"),
      warning = function(w) {
        # Warnings of the engine's data preparation (prep_lf_data(), ...)
        # are kept too, with id NA.
        if (inherits(w, "opal_condition")) record(w, "warning") else
          record(w, "warning", id = NA_character_)
      })
  }
  if (length(problems)) .opal_setup_fail(state, phase, problems)
  invisible(NULL)
}

# One error for the problems of a phase: its text lists them, its classes
# include each problem's id, and it carries the problems and the messages.
.opal_setup_fail <- function(state, phase, problems) {
  ids <- vapply(problems, `[[`, character(1), "id")
  texts <- vapply(problems, `[[`, character(1), "text")
  keep <- !duplicated(paste(ids, texts))
  ids <- ids[keep]
  texts <- texts[keep]
  text <- if (length(texts) == 1L) texts else
    paste0(sprintf("opal_setup() found %d problems (%s checks):\n", length(texts), phase),
           paste0("* ", texts, collapse = "\n"))
  cond <- structure(
    list(message = text, call = NULL, id = if (length(ids) == 1L) ids else "setup_errors",
         phase = phase,
         problems = .opal_data_frame(list(id = ids, text = texts), length(ids)),
         messages = state$messages),
    class = c(unique(paste0("opal_", ids)), "opal_setup_errors", "opal_condition", "error",
              "condition"))
  stop(cond)
}

.opal_class_name <- function(x) paste(class(x), collapse = "/")

# Phase "format": the tables and settings -------------------------------------------

# The configuration format (reservation R1), the tables, columns, types,
# settings and the calendar (.opal_config_check()).
.opal_setup_check_format <- function(cfg, issue) {
  v <- .opal_stored_config_format(cfg)
  newer <- .opal_newer_config_format(cfg)
  if (!is.null(newer)) return(issue("setup_config_format", newer))
  if (!is.na(v) && v < 2) {
    return(issue("setup_config_format", sprintf(
      "This configuration's tables are in format %d, written by an older version of opal (selectivity was stored in engine slots); rebuild it with opal_config(), then init_from() a fit if needed.",
      as.integer(v))))
  }
  .opal_config_check(cfg, issue)
}

# The format that the configuration's tables are written in, or NA when they do not say.
.opal_stored_config_format <- function(cfg) {
  s <- cfg$settings
  if (!is.data.frame(s) || !"setting" %in% names(s)) return(NA)
  v <- s$value[match("config_format", s$setting)][[1L]]
  if (is.numeric(v) && length(v) == 1L) v else NA
}

# What is wrong with tables in a format that this version of opal does not know, or NULL.
.opal_newer_config_format <- function(cfg) {
  v <- .opal_stored_config_format(cfg)
  if (is.na(v) || v <= .opal_config_format) return(NULL)
  sprintf(
    "This configuration's tables are in format %d, written by a newer version of opal; this version reads format %d. Update opal to use it.",
    as.integer(v), as.integer(.opal_config_format))
}

# Whether a table is a data frame with these columns (checks of the format
# phase run even when the structure check found a malformed table).
.opal_setup_table_ok <- function(x, columns) is.data.frame(x) && all(columns %in% names(x))

# A target on a setting that defines none (gap A8). In stage 1a no setting
# defines a target, so every setting row's target is NA.
.opal_setup_check_setting_targets <- function(cfg, issue) {
  s <- cfg$settings
  # A malformed table is the structure check's problem (C11).
  if (!.opal_setup_table_ok(s, c("setting", "target")) || !is.character(s$setting) ||
      !is.character(s$target)) return(invisible(NULL))
  for (i in which(!is.na(s$target))) {
    # A global setting with a target, and a name that is no setting, are the
    # settings check's to report.
    spec <- .opal_settings_spec[[s$setting[i]]]
    if (!is.null(spec) && !isTRUE(spec$global) && is.null(spec$targets)) {
      issue("setup_setting", sprintf(
        "Setting '%s' takes no target in this version, but a row gives target '%s'; use NA (one value for the whole model); see the settings table in dev/CONFIG-SPEC.md.",
        s$setting[i], s$target[i]))
    }
  }
}

# Integer codes of 0.2.0 in option columns (invariant 9; section 7.1): a
# column of names given a number, e.g. a selectivity form of 2.
.opal_setup_check_integer_codes <- function(cfg, issue) {
  columns <- list(
    versions = list(form = NULL, basis = .opal_structure_options$basis,
                    deviation = .opal_structure_options$deviation,
                    effect = .opal_structure_options$effect),
    likelihood = list(distribution = NULL, tails = .opal_likelihood_options$tails,
                      form = .opal_likelihood_options$form,
                      length_time = .opal_likelihood_options$length_time),
    parameters = list(transform = .opal_transforms,
                      prior = c("none", "normal", "lognormal", "logitnormal", "student",
                                "beta")),
    spawning = list(output = .opal_structure_options$spawning_output),
    recruitment = list(deviations = .opal_structure_options$recruitment_deviations),
    timing = list(process = .opal_structure_options$process))
  for (table in names(columns)) {
    x <- cfg[[table]]
    if (!.opal_setup_table_ok(x, names(columns[[table]]))) next
    for (column in names(columns[[table]])) {
      v <- x[[column]]
      if (!is.character(v)) next
      code <- !is.na(v) & grepl("^[0-9]+$", v)
      # The forms of an unknown quantity are not known; it is reported itself.
      if (column == "form" && is.null(columns[[table]]$form)) {
        code <- code & x$quantity %in% .opal_form_quantities()
      }
      if (!any(code)) next
      names <- columns[[table]][[column]]
      if (is.null(names)) {
        names <- if (column == "form") {
          unique(unlist(lapply(unique(x$quantity[code]), .opal_form_names)))
        } else {
          unique(unlist(lapply(.opal_likelihood_components, `[[`, "distributions")))
        }
      }
      issue("setup_integer_code", sprintf(
        "`%s`$%s takes a name (%s), not the integer code %s.", table, column,
        .opal_enumerate(dQuote(names, FALSE), max = 10L, conjunction = "or"), v[code][1]))
    }
  }
}

# Phase "structure" ------------------------------------------------------------------

.opal_setup_check_structure <- function(cfg, issue) .opal_check_structure(cfg, issue)

# Phase "references and row counts" -------------------------------------------------

# Names a configuration's rows can refer to.
.opal_setup_names <- function(cfg) {
  areas <- unique(cfg$partitions$area[!is.na(cfg$partitions$area)])
  list(fleet = cfg$data$fleets$fleet, index = unique(cfg$data$indices$index),
       pool = unique(cfg$spawning$pool), area = areas,
       group = unique(c(.opal_default_group, cfg$partition_groups$group)))
}

# The specification of a parameter name: the parameter registry's, the form
# registry's, or a reserved parameter's; NULL for an unknown one.
.opal_setup_parameter_spec <- function(parameter) {
  .opal_parameter_spec_row(parameter) %||% .opal_form_parameter(parameter) %||%
    .opal_reserved_parameters[[parameter]]
}

.opal_setup_row_label <- function(pt, i, slot = NA_character_) {
  parts <- c(if (!is.na(pt$version[i])) sprintf("version '%s'", pt$version[i]),
             if (!is.na(pt$target[i])) sprintf("target '%s'", pt$target[i]),
             if (pt$group[i] != .opal_default_group) sprintf("group '%s'", pt$group[i]),
             if (is.na(slot)) sprintf("element %d", pt$index[i]) else sprintf("slot '%s'", slot))
  sprintf("'%s' (%s)", pt$parameter[i], paste(parts, collapse = ", "))
}

# Each parameters row names a known parameter of its quantity, an existing
# version of a versioned quantity, a target of the right kind and a known
# partition group; the table's key is unique. Returns whether each row is sound.
.opal_setup_check_parameter_references <- function(cfg, issue) {
  pt <- cfg$parameters
  nm <- .opal_setup_names(cfg)
  key <- c("quantity", "parameter", "version", "target", "group", "index")
  # Rows without the fleet or index they need are reported below; two of them would also
  # count as duplicates of each other.
  # Only rows of a known parameter and its quantity: of any other, that alone is reported.
  known <- vapply(seq_len(nrow(pt)), function(i) {
    pt$quantity[i] %in% unlist(.opal_setup_parameter_spec(pt$parameter[i])$quantity)
  }, logical(1))
  untargeted <- is.na(pt$target) & known &
    (pt$parameter %in% .opal_setup_fleet_parameters | pt$quantity %in% "index_observation")
  duplicate <- if (any(untargeted)) {
    out <- logical(nrow(pt))
    out[!untargeted] <- .opal_check_keys(pt[!untargeted, , drop = FALSE], "parameters", key,
                                         issue)
    out
  } else {
    .opal_check_keys(pt, "parameters", key, issue)
  }
  seen <- character()
  sound <- !duplicate & !is.na(pt$index)  # (NA: reported with the row counts)
  once <- function(id, text) {
    sound[i] <<- FALSE
    if (!(text %in% seen)) {
      seen <<- c(seen, text)
      issue(id, text)
    }
  }
  versions <- paste(cfg$versions$quantity, cfg$versions$version, sep = "\r")
  versioned_quantities <- .opal_form_quantities()
  # Rows with a version their parameter does not have, and rows without the fleet or index
  # they need: one problem for each parameter, so that a second set of rows is one.
  with_version <- integer()
  no_target <- which(untargeted)
  for (i in seq_len(nrow(pt))) {
    spec <- .opal_setup_parameter_spec(pt$parameter[i])
    if (is.null(spec)) {
      once("setup_reference", sprintf(
        "`parameters` row %s refers to parameter '%s', which does not exist.",
        .opal_row_key(pt, i), pt$parameter[i]))
      next
    }
    allowed <- unlist(spec$quantity)
    if (!(pt$quantity[i] %in% allowed)) {
      once("setup_reference", sprintf(
        "`parameters` row %s gives parameter '%s' quantity '%s'; it belongs to %s.",
        .opal_row_key(pt, i), pt$parameter[i], pt$quantity[i],
        .opal_enumerate(allowed, quote = TRUE, conjunction = "or")))
      next
    }
    q <- pt$quantity[i]
    versioned <- q %in% versioned_quantities
    if (versioned) {
      if (is.na(pt$version[i]) || !(paste(q, pt$version[i], sep = "\r") %in% versions)) {
        once("setup_reference", sprintf(
          "`parameters` row %s refers to %s version '%s', which does not exist.",
          .opal_row_key(pt, i), q, pt$version[i]))
      }
    } else if (!is.na(pt$version[i])) {
      with_version <- c(with_version, i)
    }
    target <- pt$target[i]
    if (!is.na(target)) {
      kind <- .opal_setup_target_kind(pt$parameter[i], q)
      known <- if (is.na(kind)) character() else nm[[kind]]
      if (is.na(kind) || !(target %in% known)) {
        once("setup_reference", sprintf(
          "`parameters` row %s refers to %s '%s', which does not exist.",
          .opal_row_key(pt, i), if (is.na(kind)) "a target" else kind, target))
      }
    }
    if (!(pt$group[i] %in% nm$group)) {
      once("setup_reference", sprintf(
        "`parameters` row %s refers to partition group '%s', which does not exist.",
        .opal_row_key(pt, i), pt$group[i]))
    }
  }
  sound[c(with_version, no_target)] <- FALSE
  for (i in with_version[!duplicated(pt$parameter[with_version])]) {
    of_parameter <- with_version[pt$parameter[with_version] == pt$parameter[i]]
    n <- length(of_parameter)
    issue("setup_reference", sprintf(
      "`parameters` gives %d %s of '%s' a version (first: %s), but it has no versions; `version` must be NA%s. Remove %s if %s a second copy.",
      n, if (n == 1L) "row" else "rows", pt$parameter[i], .opal_row_key(pt, i),
      if (any(pt$version[of_parameter] %in% "")) ", not \"\"" else "",
      if (n == 1L) "the row" else "these rows", if (n == 1L) "it is" else "they are"))
  }
  for (i in no_target[!duplicated(pt$parameter[no_target])]) {
    n <- sum(pt$parameter[no_target] == pt$parameter[i])
    kind <- .opal_setup_target_kind(pt$parameter[i], pt$quantity[i])
    issue("setup_reference", sprintf(
      "`parameters` has %d %s of '%s' without a target (first: %s); it takes one row for each %s, named in `target`.%s",
      n, if (n == 1L) "row" else "rows", pt$parameter[i], .opal_row_key(pt, i), kind,
      .opal_setup_remove_theta(pt$parameter[i])))
  }
  invisible(sound)
}

# For a theta row without a target: the call that removes it, after which opal_setup() names
# the fleets that are left without their row.
.opal_setup_remove_theta <- function(parameter) {
  if (!parameter %in% c("length_comp_theta", "weight_comp_theta")) return("")
  sprintf(
    " Name the fleet, or remove every such row with cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter %%in%% \"%s\" & is.na(cfg$parameters$target)), ] and run opal_setup() again.",
    parameter)
}

# The parameters with one row for each fleet, whatever their quantity.
.opal_setup_fleet_parameters <- c("initial_f", "length_comp_theta", "weight_comp_theta",
                                  "catch_sd", "initial_catch")

# What a parameter row's `target` names (CONFIG-SPEC section 5.9 keying
# rule): a fleet (initial F, composition dispersion, catch SD, initial
# catch), an index (index observation terms), an area (movement: the area
# moved to, R2) or a pool (recruitment deviations, R3); NA when the
# parameter takes no target.
.opal_setup_target_kind <- function(parameter, quantity) {
  if (parameter %in% .opal_setup_fleet_parameters) return("fleet")
  if (quantity == "index_observation") return("index")
  if (quantity == "movement") return("area")
  if (quantity == "recruitment_deviation") return("pool")
  NA_character_
}

# Likelihood rows name a known component, a target of its kind and a known
# group; the key is unique.
.opal_setup_check_likelihood_references <- function(cfg, issue) {
  lik <- cfg$likelihood
  nm <- .opal_setup_names(cfg)
  .opal_check_keys(lik, "likelihood", c("component", "target", "group"), issue)
  known <- c(names(.opal_likelihood_components), names(.opal_reserved_components))
  for (i in seq_len(nrow(lik))) {
    comp <- lik$component[i]
    if (!(comp %in% known)) {
      issue("setup_option", sprintf("`likelihood`$component is '%s'; use %s.", comp,
                                    .opal_enumerate(dQuote(known, FALSE), max = 20L,
                                                    conjunction = "or")))
      next
    }
    kind <- .opal_likelihood_components[[comp]]$target %||% "fleet"
    if (comp %in% names(.opal_reserved_components) && !(comp %in% "catch")) kind <- "fleet"
    if (comp %in% c("initial_catch", "age_composition", "conditional_age_at_length",
                    "discard", "retained_composition")) kind <- "fleet"
    target <- lik$target[i]
    if (is.na(kind) && !is.na(target)) {
      issue("setup_reference", sprintf(
        "`likelihood` row %s gives a target for '%s', a component without targets; its target must be NA.",
        .opal_row_key(lik, i), comp))
    } else if (!is.na(kind) && (is.na(target) || !(target %in% nm[[kind]]))) {
      issue("setup_reference", sprintf(
        "`likelihood` row %s refers to %s '%s', which does not exist.",
        .opal_row_key(lik, i), kind, target))
    }
    if (!(lik$group[i] %in% nm$group)) {
      issue("setup_reference", sprintf(
        "`likelihood` row %s refers to partition group '%s', which does not exist.",
        .opal_row_key(lik, i), lik$group[i]))
    }
  }
}

# Every observed index and composition fleet has a likelihood row (R2),
# after the references phase so that a row with a wrong target is not also
# reported as missing.
.opal_setup_check_likelihood_rows <- function(cfg, issue) {
  lik <- cfg$likelihood
  nm <- .opal_setup_names(cfg)
  # without one the adapter leaves the observations out silently. A row with
  # use = FALSE leaves them out on purpose.
  rows_of <- function(component) lik$target[lik$component == component]
  for (index in setdiff(nm$index, rows_of("index"))) {
    issue("setup_likelihood", sprintf(
      "Likelihood for index of '%s': there is no row, but the data has observations of it; add the row (use = FALSE leaves the observations out on purpose).",
      index))
  }
  comps <- cfg$data$compositions
  for (type in c("length", "weight")) {
    fleets <- unique(comps$fleet[comps$type == type])
    for (fleet in setdiff(fleets, rows_of(paste0(type, "_composition")))) {
      issue("setup_likelihood", sprintf(
        "Likelihood for %s_composition of '%s': there is no row, but the data has %s compositions of it; add the row (use = FALSE leaves the observations out on purpose).",
        type, fleet, type))
    }
  }
}

# Each `phases` row names a parameters row. One that does not is left out when
# the mistake is in `parameters`: it names things that exist, and differs in
# one column from a parameters row that is not sound.
.opal_setup_check_phase_references <- function(cfg, issue) {
  ph <- cfg$phases
  if (!nrow(ph)) return(invisible(NULL))
  pt <- cfg$parameters
  key <- function(x) paste(x$quantity, x$parameter, x$version, x$target, x$group, x$index,
                           sep = "\r")
  .opal_check_keys(ph, "phases", c("phase", "quantity", "parameter", "version", "target",
                                   "group", "index"), issue)
  bad <- which(!(key(ph) %in% key(pt)))
  if (length(bad)) {
    columns <- c("quantity", "parameter", "version", "target", "group", "index")
    quiet <- function(id, text) NULL
    # Without the versions not in use, whose rows are not counted.
    used <- .opal_setup_in_use(cfg)
    broken <- used$parameters[!.opal_setup_check_parameter_references(used, quiet), columns]
    rows <- unique(ph[bad, columns])  # an element may be in several phases
    named <- cfg
    named$parameters <- rows
    named <- .opal_setup_check_parameter_references(named, quiet)
    blocks <- key(transform(pt, index = 0L))
    explained <- vapply(seq_len(nrow(rows)), function(k) {
      if (!named[k]) return(FALSE)
      row <- rows[k, ]
      same <- vapply(columns, function(x) broken[[x]] %in% row[[x]], logical(nrow(broken)))
      same <- matrix(same, nrow(broken), length(columns), dimnames = list(NULL, columns))
      near <- rowSums(same) == length(columns) - 1L
      # An index that is none of 1 to the parameter's rows is a mistake of `phases`.
      size <- sum(blocks == key(transform(row, index = 0L)))
      if (!(row$index %in% seq_len(size))) near <- near & same[, "index"]
      any(near)
    }, logical(1))
    explained <- key(ph[bad, ]) %in% key(rows[explained, ])
    bad <- bad[!explained]
  }
  for (i in utils::head(bad, 5L)) {
    issue("setup_phases", sprintf(
      "Phase %d: the row for '%s' (%s%selement %d) names no row of `parameters`.",
      ph$phase[i], ph$parameter[i],
      if (is.na(ph$version[i])) "" else sprintf("version '%s', ", ph$version[i]),
      if (is.na(ph$target[i])) "" else sprintf("target '%s', ", ph$target[i]), ph$index[i]))
  }
}

# The configuration without the versions that no target uses, and without their
# parameters: what the checks of counts and of selectivity look at.
.opal_setup_in_use <- function(cfg) {
  v <- cfg$versions
  key <- .opal_key(v$quantity, v$version)
  unused <- !(key %in% .opal_key(cfg$version_map$quantity, cfg$version_map$version))
  if (!any(unused)) return(cfg)
  cfg$versions <- v[!unused, , drop = FALSE]
  cfg$parameters <- cfg$parameters[!(.opal_key(cfg$parameters$quantity, cfg$parameters$version)
                                     %in% key[unused]), , drop = FALSE]
  cfg
}

# The number of per-step, per-age, per-bin and per-slot rows against the
# calendar, the age classes, the length grid and the form registry (gap U6:
# these settings are read-only, so stale rows come from direct edits).
.opal_setup_check_row_counts <- function(cfg, issue) {
  cfg <- .opal_setup_in_use(cfg)
  pt <- cfg$parameters
  n_step <- nrow(cfg$calendar)
  n_age <- .opal_setting(cfg, "n_age")
  n_len <- .opal_setting(cfg, "length_bin_count")
  v <- cfg$versions
  # `what`: the elements, plural ("steps", "age classes", "length bins",
  # "slots of form ..."); `one`: one element ("step", "age class", ...).
  # Rows without an element number (C13).
  no_index <- which(is.na(pt$index))
  for (i in utils::head(no_index, 5L)) {
    issue("setup_parameter_value", sprintf(
      "Parameter '%s'%s has no index (NA); every row needs its element number.",
      pt$parameter[i], if (is.na(pt$version[i])) "" else sprintf(" (version '%s')", pt$version[i])))
  }
  check <- function(rows, expected, what, complete = TRUE, one = sub("s$", "", what)) {
    # A row without an element number is reported above; which element is
    # then missing is not said.
    if (anyNA(pt$index[rows])) complete <- FALSE
    rows <- rows[!is.na(pt$index[rows])]
    if (!length(rows) || is.null(expected)) return(invisible(NULL))
    r <- pt[rows, , drop = FALSE]
    outside <- r$index < 1L | r$index > expected
    if (any(outside)) {
      i <- which(outside)[1]
      issue("setup_parameter_value", sprintf(
        "Parameter %s is outside 1-%d (%s); rebuild the rows for the current settings (opal_config(), or the verb that wrote them).",
        .opal_setup_row_label(r, i), as.integer(expected), what))
    } else if (complete) {
      missing <- setdiff(seq_len(expected), r$index)
      if (length(missing)) {
        issue("setup_parameter_value", sprintf(
          "Parameter '%s'%s has %d %s but needs one per %s (%d); %s %s %s missing.",
          r$parameter[1], if (is.na(r$version[1])) "" else sprintf(" (version '%s')", r$version[1]),
          nrow(r), if (nrow(r) == 1L) "row" else "rows", one, as.integer(expected),
          if (length(missing) == 1L) "element" else "elements", .opal_enumerate(missing),
          if (length(missing) == 1L) "is" else "are"))
      }
    }
  }
  groups <- function(sel) split(which(sel), paste(pt$quantity, pt$parameter, pt$version,
                                                  pt$target, pt$group, sep = "\r")[sel])
  base <- pt$group == .opal_default_group
  # Recruitment deviations: one per step under the "per_step" map, one per
  # model year under "per_year"; "per_event" and mixed maps are counted with
  # their stage (stage_recruitment), not here.
  maps <- unique(cfg$recruitment$deviations)
  n_year <- length(unique(cfg$calendar$year))
  per <- if (identical(maps, "per_step")) list(n_step, "steps") else
    if (identical(maps, "per_year")) list(n_year, "model years") else NULL
  if (!is.null(per)) {
    dev_rows <- pt$quantity == "recruitment_deviation" & pt$parameter == "recruitment_deviation"
    # The whole series is needed, fixed at 0 when deviations are off (R3);
    # rows keyed by pool or group are another stage's (stage_recruitment).
    if (!any(dev_rows)) {
      issue("setup_parameter_value", sprintf(
        "Parameter 'recruitment_deviation' has no rows; the model needs one per %s (%d), fixed at 0 when recruitment has no deviations (recruitment() writes them).",
        sub("s$", "", per[[2]]), as.integer(per[[1]])))
    }
    for (rows in groups(pt$quantity == "recruitment_deviation" & is.na(pt$target) & base)) {
      check(rows, per[[1]], per[[2]])
    }
  }
  # Single values: one row, element 1 (R4); the adapter reads element 1 only.
  single <- .opal_parameter_spec$parameter[.opal_parameter_spec$single]
  for (rows in groups(pt$parameter %in% single)) {
    check(rows, 1L, "a single value", complete = FALSE, one = "value")
  }
  # Deviations of a versioned quantity, per step (`<quantity>_deviation`
  # only: initial_deviation is per age class).
  dev_names <- paste0(.opal_form_quantities(reserved = FALSE), "_deviation")
  for (rows in groups(pt$parameter %in% dev_names)) {
    check(rows, n_step, "steps", complete = FALSE)
  }
  # Per age class.
  for (rows in groups(pt$parameter %in% c("initial_deviation", "initial_bias_adjustment",
                                          "selectivity_at_age"))) {
    check(rows, n_age, "age classes", one = "age class")
  }
  for (rows in groups(pt$parameter == "growth_k_multiplier")) {
    check(rows, n_age, "age classes", complete = FALSE, one = "age class")
  }
  # Per length bin.
  for (rows in groups(pt$parameter == "selectivity_at_length")) check(rows, n_len, "length bins")
  # Biology vectors, by basis: never told from their length. One value needs none.
  vector_q <- Filter(function(q) "vector" %in% .opal_form_names(q, reserved = FALSE),
                     .opal_form_quantities())
  for (rows in groups(pt$quantity %in% vector_q & pt$parameter == pt$quantity)) {
    r <- pt[rows[1], , drop = FALSE]
    basis <- v$basis[v$quantity == r$quantity & v$version == r$version][1]
    if (identical(basis, "length")) {
      check(rows, n_len, "length bins")
    } else if (identical(basis, "age")) {
      check(rows, n_age, "age classes", one = "age class")
    } else if (length(rows) > 1L) {
      issue("setup_parameter_value", sprintf(
        "Parameter '%s' (version '%s') has %d rows, but `versions`$basis does not say whether they are at age or at length; set it to \"age\" (one row per age class) or \"length\" (one row per length bin).",
        r$parameter, r$version, length(rows)))
    }
  }
  # Elements whose number the form sets (form registry): selectivity's slots,
  # catchability, and with option rows (spline knots) one per row, the option's
  # own rows included. No option rows at all: the required-parameters check's.
  # Forms a later stage adds (movement between areas, ...) are counted with
  # that stage: their rows may be keyed by group (C16).
  # First, of each version: optional rows only another form of its quantity uses
  # (the K multipliers, with which the 0.2.0 engine stops; it ignores a leftover
  # growth_richards_b, which 0.2.0 inputs may hold), its option rows (fixed
  # inputs, R6), and the single values that only the form registry holds.
  grids <- .opal_sel_grids(cfg)
  no_grid <- character()
  for (k in seq_len(nrow(v))) {
    entry <- .opal_form(v$quantity[k], v$form[k])
    if (is.null(entry) || !identical(entry$stage, "1a")) next
    mine <- pt$quantity == v$quantity[k] & pt$version %in% v$version[k]
    others <- setdiff(.opal_form_own_optional(v$quantity[k]), entry$parameters)
    for (p in intersect(pt$parameter[mine], others)) {
      issue("setup_parameter_value", sprintf(
        "Parameter '%s' (version '%s') is not used by %s form \"%s\"; remove its rows, or set a form that uses it with form().",
        p, v$version[k], v$quantity[k], v$form[k]))
    }
    for (p in names(entry$options)) {
      rows <- which(mine & pt$parameter == p)
      if (any(pt$estimate[rows] %in% TRUE | pt$random[rows] %in% TRUE)) {
        issue("setup_parameter_value", sprintf(
          "Parameter '%s' (version '%s') is a fixed input of form \"%s\" and cannot be estimated; set estimate = FALSE and random = FALSE.",
          p, v$version[k], v$form[k]))
      }
      rows <- rows[base[rows] & !is.na(pt$index[rows])]
      if (!identical(p, entry$count)) check(rows, length(rows), "option rows")
    }
    if (is.null(entry$slots) && is.na(entry$count)) {
      for (p in setdiff(entry$parameters, .opal_parameter_spec$parameter)) {
        check(which(mine & pt$parameter == p & base), 1L, "a single value", complete = FALSE)
      }
    }
    n <- .opal_form_count(cfg, v$quantity[k], v$version[k])
    if (is.null(n) || n == 0L) next
    for (parameter in c(entry$parameters, intersect(names(entry$options), entry$count))) {
      rows <- which(mine & pt$parameter == parameter & base)
      if (!length(rows) && parameter %in% entry$optional) next
      if (!length(rows) && identical(parameter, "selectivity") &&
          v$quantity[k] %in% names(grids) && is.null(grids[[v$quantity[k]]])) {
        # No grid, so form() cannot write the rows either: one message.
        no_grid <- c(no_grid, v$quantity[k])
        next
      }
      if (!length(rows)) {
        issue("setup_parameter_value", sprintf(
          "Parameter '%s' (version '%s', form \"%s\") has no rows; form \"%s\" needs %d (form() writes them).",
          parameter, v$version[k], v$form[k], v$form[k], as.integer(n)))
      } else {
        check(rows, n, sprintf("slots of form \"%s\"", v$form[k]),
              one = sprintf("slot of form \"%s\"", v$form[k]))
      }
    }
  }
  for (q in unique(no_grid)) {
    slotted <- vapply(v$form, function(f) !is.null(.opal_form_slots(q, f)), logical(1))
    versions <- v$version[v$quantity == q & slotted]
    issue("setup_selectivity_no_grid", .opal_sel_no_grid_text(q, versions))
  }
}

# Every version in use of a form this engine runs has the rows of its
# required parameters (C3; form registry). Forms that set a number of
# elements are counted by the row-count check.
# `new`: whether the new engine is set up.
.opal_setup_check_required_parameters <- function(cfg, issue, new = FALSE) {
  pt <- cfg$parameters
  v <- cfg$versions
  used <- unique(paste(cfg$version_map$quantity, cfg$version_map$version, sep = "\r"))
  for (k in seq_len(nrow(v))) {
    if (!(paste(v$quantity[k], v$version[k], sep = "\r") %in% used)) next
    entry <- .opal_form(v$quantity[k], v$form[k])
    if (is.null(entry) || !identical(entry$stage, "1a")) next
    n <- .opal_form_count(cfg, v$quantity[k], v$version[k])
    if (!is.null(n) && n > 0L) next
    need <- .opal_form_required(v$quantity[k], v$form[k])
    have <- unique(pt$parameter[pt$quantity == v$quantity[k] & pt$version %in% v$version[k]])
    missing <- setdiff(need, have)
    for (p in missing) {
      issue("setup_parameter_value", sprintf(
        "Parameter '%s' (version '%s') has no rows; %s form \"%s\" needs it (biology() and form() write it).",
        p, v$version[k], v$quantity[k], v$form[k]))
    }
  }
  # Initial F: when any fleet has an `initial_f` row, every fleet with catch
  # needs one (a fleet with no catch rows, an index fleet, is filled with the
  # engine's fixed default). All missing fleets are listed.
  have <- pt$target[pt$parameter == "initial_f"]
  if (length(have)) {
    missing <- .opal_setup_fished_fleets(cfg, setdiff(cfg$data$fleets$fleet, have))
    if (length(missing)) {
      issue("setup_parameter_value", sprintf(
        "Parameter 'initial_f' has rows for %s but not for %s, which %s catch; write a row for every fleet with catch (initial_state(initial_f = ) takes one value per fishery).",
        .opal_enumerate(have, quote = TRUE), .opal_enumerate(missing, quote = TRUE),
        if (length(missing) == 1L) "has" else "have"))
    }
  }
  .opal_setup_check_index_terms(cfg, issue)
  .opal_setup_check_dispersion_rows(cfg, issue, new)
}

# A fleet whose compositions the model uses with a Dirichlet or Dirichlet-multinomial needs
# its theta row: without one the engines hold theta at 1 and estimate nothing (#427). At
# every weight: data of weight 0 are still simulated, which needs theta (ENGINE-SPEC R52).
.opal_setup_check_dispersion_rows <- function(cfg, issue, new = FALSE) {
  lik <- cfg$likelihood
  pt <- cfg$parameters
  for (type in c("length", "weight")) {
    component <- paste0(type, "_composition")
    parameter <- .opal_likelihood_components[[component]]$parameters
    r <- lik[lik$component == component & lik$use %in% TRUE &
               lik$distribution %in% .opal_dirichlet_distributions, , drop = FALSE]
    fleets <- setdiff(r$target, pt$target[pt$parameter == parameter])
    if (!length(fleets)) next
    # Only fleets whose compositions the model uses (`use`, samples in the calendar).
    fleets <- intersect(.opal_setup_composition_fleets(cfg, type), fleets)
    if (!length(fleets)) next
    unweighted <- fleets[r$lambda[match(fleets, r$target)] %in% 0]
    one <- length(fleets) == 1L
    lines <- function(calls) paste0("\n    ", calls, collapse = "")
    free <- .opal_setup_theta_free(cfg, fleets, unweighted)
    issue("setup_dispersion_missing", sprintf(
      "Likelihood for %s of %s is %s, but `parameters` has no '%s' row for %s, so theta would be held at 1.%s%s Add the %s%s with:%s\nor use the multinomial for %s, which removes the theta rows of these compositions:%s",
      component, .opal_enumerate(fleets, quote = TRUE),
      paste(.opal_quote(unique(r$distribution[r$target %in% fleets])), collapse = " or "),
      parameter, if (one) "it" else "them", .opal_setup_source_lacks(cfg, parameter),
      .opal_setup_unweighted(unweighted), if (one) "row" else "rows", free,
      lines(.opal_setup_theta_calls(cfg, component, fleets, unweighted)),
      if (!new) "every fleet" else if (one) "it" else "them",
      lines(.opal_multinomial_call(component, if (new) fleets))))
  }
}

# The call that gives the multinomial to the `fleets`, or without them to all of a `component`.
.opal_multinomial_call <- function(component, fleets = NULL) {
  target <- paste(.opal_quote(fleets), collapse = ", ")
  if (length(fleets) > 1L) target <- sprintf("c(%s)", target)
  sprintf("cfg <- weights(cfg, \"%s\"%s, distribution = \"multinomial\")", component,
          if (length(fleets)) paste0(", target = ", target) else "")
}

# Under the legacy preset the printed calls estimate theta without a prior.
.opal_setup_theta_free <- function(cfg, fleets, unweighted) {
  weighted <- setdiff(fleets, unweighted)
  if (!.opal_setting(cfg, "preset") %in% "legacy" || !length(weighted)) return("")
  whose <- if (length(unweighted)) {
    paste0(if (length(weighted) == 1L) " that" else " those", " of ",
           .opal_enumerate(weighted, quote = TRUE))
  } else {
    ""
  }
  sprintf(",%s estimated from 1 without a prior (estimate = FALSE holds it),", whose)
}

# For fleets of weight 0: why they need theta all the same, and how the row is added.
.opal_setup_unweighted <- function(fleets) {
  if (!length(fleets)) return("")
  words <- if (length(fleets) == 1L) {
    c("is", "the row is", "It", "the fleet has")
  } else {
    c("are", "their rows are", "They", "the fleets have")
  }
  sprintf(
    " %s %s of weight 0: not used in the fit, but simulated data need theta, so %s added fixed. %s can be estimated once %s a weight; use = FALSE leaves the data out altogether.",
    .opal_enumerate(fleets, quote = TRUE), words[1L], words[2L], words[3L], words[4L])
}

# For an import: the sentence that names what the 0.2.0 parameter list lacks, or "".
.opal_setup_source_lacks <- function(cfg, parameter) {
  source <- c(length_comp_theta = "log_lf_tau", weight_comp_theta = "log_wf_tau")[[parameter]]
  if (is.null(cfg$legacy) || !is.null(.opal_legacy_recorded_length(cfg$legacy, source))) {
    return("")
  }
  sprintf(" The opal 0.2.0 parameter list it was imported from has no %s.", source)
}

# The calls that write the missing theta rows of `fleets`: estimated, and fixed for those of
# weight 0 (`unweighted`). weights() writes the distribution it is given, so there is one
# call for each distribution; without `target` it is for every row of the component. The
# default preset adds the row estimated and the legacy preset fixed, so a second call sets
# the rows that are to be otherwise.
.opal_setup_theta_calls <- function(cfg, component, fleets, unweighted) {
  lik <- cfg$likelihood[cfg$likelihood$component == component, , drop = FALSE]
  target <- function(x) {
    names <- paste(.opal_quote(x), collapse = ", ")
    sprintf(", target = %s", if (length(x) > 1L) sprintf("c(%s)", names) else names)
  }
  used <- lik[lik$use %in% TRUE, , drop = FALSE]
  distribution <- used$distribution[match(fleets, used$target)]
  calls <- vapply(unique(distribution), function(d) {
    x <- fleets[distribution == d]
    sprintf("cfg <- weights(cfg, \"%s\"%s, distribution = \"%s\")", component,
            if (setequal(x, lik$target)) "" else target(x), d)
  }, character(1))
  legacy <- .opal_setting(cfg, "preset") %in% "legacy"
  other <- if (legacy) setdiff(fleets, unweighted) else unweighted
  if (length(other)) {
    calls <- c(calls, sprintf("cfg <- parameter_values(cfg, \"%s\"%s, estimate = %s)",
                              .opal_likelihood_components[[component]]$parameters,
                              target(other), legacy))
  }
  unname(calls)
}

# The index observation terms: the engine takes `index_extra_sd` and
# `index_hyperstability` of every index of the data, and `index_creep` of
# every index once one has a row (without any, there is no creep). A model
# only the new engine runs needs none for an index whose likelihood is not used.
.opal_setup_check_index_terms <- function(cfg, issue) {
  indices <- unique(cfg$data$indices$index)
  if (length(.opal_adapter_limits(cfg))) {
    lik <- cfg$likelihood[cfg$likelihood$component %in% "index", , drop = FALSE]
    indices <- setdiff(indices, setdiff(lik$target[lik$use %in% FALSE],
                                        lik$target[!(lik$use %in% FALSE)]))
  }
  if (!length(indices)) return(invisible(NULL))
  pt <- cfg$parameters
  for (p in c("index_creep", "index_extra_sd", "index_hyperstability")) {
    have <- pt$target[pt$parameter == p]
    missing <- setdiff(indices, have)
    if (!length(missing) || (p == "index_creep" && !length(have))) next
    if (!length(have)) {
      issue("setup_parameter_value", sprintf(
        "Parameter '%s' has no rows; the model needs one per index (opal_config() writes them).", p))
    } else {
      issue("setup_parameter_value", sprintf(
        "Parameter '%s' has no row for %s %s; the model needs one per index (opal_config() writes them).",
        p, if (length(missing) == 1L) "index" else "indices",
        .opal_enumerate(missing, quote = TRUE)))
    }
  }
}

# The composition samples that fall in a step of the calendar (#347), one row
# per sample (as .opal_comp_sample() tells them apart) with its `step` and its
# total `count`: the samples the engine uses. Samples outside the model years
# are dropped with the others' message. opal_setup() makes them once, for the
# samples check and the sample-size message. Only these columns are carried, which keeps the
# allocations of opal_setup() small (the memory gate).
.opal_setup_composition_steps <- function(cfg) {
  d <- cfg$data$compositions
  id <- .opal_comp_sample(d)
  first <- !duplicated(id)
  key <- c("fleet", "type", "year", "month", "season", "sex")
  samples <- .opal_data_frame(lapply(stats::setNames(key, key), function(k) d[[k]][first]),
                              sum(first))
  p <- .opal_row_timing(samples[c("year", "month", "season")], cfg$data$seasons,
                        .opal_setting(cfg, "first_year"), .opal_setting(cfg, "dt"),
                        .opal_setting(cfg, "year_start_month"))
  samples$step <- p$step[match(seq_len(nrow(samples)), p$row)]
  # `id` numbers the samples by first appearance, so rowsum's order is theirs.
  samples$count <- as.vector(rowsum(d$count, id, reorder = FALSE))
  samples[which(samples$step >= 1L & samples$step <= nrow(cfg$calendar)), , drop = FALSE]
}

# The fleets with compositions of `type` that the model uses: in a step of the calendar and
# with a likelihood row that is in use.
.opal_setup_composition_fleets <- function(cfg, type) {
  if (!any(cfg$data$compositions$type == type)) return(character())
  samples <- .opal_setup_composition_steps(cfg)
  lik <- cfg$likelihood
  used <- lik$target[lik$component == paste0(type, "_composition") & lik$use %in% TRUE]
  sort(unique(samples$fleet[samples$type == type & samples$fleet %in% used]), method = "radix")
}

# One composition sample per fleet, type (and sex) and step (CONFIG-SPEC 5.4,
# #347): the engine takes one observation of a fleet per step and stops with a
# message that names neither fleet nor step. Samples are told apart as
# .opal_comp_sample() does; the step is the one their time falls in. Samples
# of different sexes are not several samples of one step: compositions by sex
# are the stage message's (stage 11a). One problem per fleet and type, naming
# its steps and giving the first as an example.
.opal_setup_check_composition_samples <- function(cfg, issue,
                                                  samples = .opal_setup_composition_steps(cfg)) {
  if (!nrow(cfg$data$compositions) || !nrow(samples)) return(invisible(NULL))
  d <- samples
  key <- paste(d$fleet, d$type, d$sex, d$step, sep = "\r")
  several <- d[key %in% key[duplicated(key)], , drop = FALSE]
  if (!nrow(several)) return(invisible(NULL))
  group <- paste(several$fleet, several$type, sep = "\r")
  for (g in unique(group)) {
    r <- several[group == g, , drop = FALSE]
    steps <- sort(unique(r$step))
    # The example: the first step's samples of the first sex that has several.
    first <- r[r$step == steps[1], , drop = FALSE]
    first <- first[paste(first$sex) %in% paste(first$sex[duplicated(paste(first$sex))][1]), , drop = FALSE]
    times <- vapply(seq_len(nrow(first)), function(i) .opal_comp_time(first, i), character(1))
    issue("setup_composition_samples", sprintf(
      "Fleet '%s' has several %s composition samples in %s %s. For example %s has %d: %s. The model takes one sample per fleet and step: combine them into one sample (for example, sum the counts by bin; this changes the weighting), or keep one.",
      r$fleet[1], r$type[1], if (length(steps) == 1L) "step" else sprintf("%d steps:", length(steps)),
      .opal_enumerate(steps, max = 6L),
      .opal_step_label(steps[1], cfg$calendar), nrow(first), paste(times, collapse = "; ")))
  }
  invisible(NULL)
}

# Index and composition observations inside the calendar have their timing
# row (C2; section 5.4: one per observation time of a target), at the step
# their time falls in under the calendar settings.
.opal_setup_check_observation_timing <- function(cfg, issue) {
  tm <- cfg$timing
  n_step <- nrow(cfg$calendar)
  key <- function(target, x) paste(target, x$year, x$month, x$season, sep = "\r")
  for (process in c("index", "composition")) {
    d <- if (process == "index") cfg$data$indices else cfg$data$compositions
    if (!nrow(d)) next
    target <- if (process == "index") d$index else d$fleet
    first <- !duplicated(key(target, d))
    d <- d[first, , drop = FALSE]
    target <- target[first]
    p <- .opal_row_timing(d[, c("year", "month", "season"), drop = FALSE], cfg$data$seasons,
                          .opal_setting(cfg, "first_year"), .opal_setting(cfg, "dt"),
                          .opal_setting(cfg, "year_start_month"))
    step <- p$step[match(seq_len(nrow(d)), p$row)]
    inside <- !is.na(step) & step >= 1L & step <= n_step
    rows <- tm[tm$process == process, , drop = FALSE]
    j <- match(key(target, d), key(rows$target, rows))
    missing <- which(inside & is.na(j))
    if (length(missing)) {
      i <- missing[1]
      issue("setup_timing_missing", sprintf(
        "No timing for %s of '%s' in %s%s; add its `timing` row (or rebuild with opal_config()).",
        process, target[i], .opal_setup_data_time(d, i),
        if (length(missing) > 1L) sprintf(" (and %d more observation times)", length(missing) - 1L) else ""))
    }
    # A matched row without a step drops an observation inside the calendar
    # (R5); a step on an observation outside it pulls the observation in.
    unstepped <- which(inside & !is.na(j) & is.na(rows$step[j]))
    if (length(unstepped)) {
      i <- unstepped[1]
      issue("setup_timing_missing", sprintf(
        "The timing row of %s '%s' for %s has no step (NA), but under the current calendar the observation falls in step %d%s; give its step (or rebuild with opal_config()).",
        process, target[i], .opal_setup_data_time(d, i), step[i],
        if (length(unstepped) > 1L) sprintf(" (and %d more)", length(unstepped) - 1L) else ""))
    }
    pulled <- which(!inside & !is.na(j) & !is.na(rows$step[j]))
    if (length(pulled)) {
      i <- pulled[1]
      issue("setup_calendar", sprintf(
        "The timing row of %s '%s' for %s names step %d, but the observation lies outside the calendar (model years %d-%d)%s; remove the row (or rebuild with opal_config()).",
        process, target[i], .opal_setup_data_time(d, i), rows$step[j[i]],
        .opal_setting(cfg, "first_year"), .opal_setting(cfg, "last_year"),
        if (length(pulled) > 1L) sprintf(" (and %d more)", length(pulled) - 1L) else ""))
    }
    stale <- which(inside & !is.na(j) & !is.na(rows$step[j]) & rows$step[j] != step)
    if (length(stale)) {
      i <- stale[1]
      issue("setup_calendar", sprintf(
        "The timing row of %s '%s' for %s names step %d, but under the current calendar the observation falls in step %d%s; rebuild the configuration with opal_config().",
        process, target[i], .opal_setup_data_time(d, i), rows$step[j[i]], step[i],
        if (length(stale) > 1L) sprintf(" (and %d more)", length(stale) - 1L) else ""))
    }
  }
}

# Split catch rows (rows of `timing` that carry a catch data row's year)
# whose steps no longer match the data row's months under the current
# calendar settings (#239 DQ3, spec section 10 question 4): rejected.
.opal_setup_check_split_steps <- function(cfg, issue) {
  tm <- cfg$timing
  s <- tm[tm$process == "catch" & !is.na(tm$year), , drop = FALSE]
  if (!nrow(s)) return(invisible(NULL))
  catch <- cfg$data$catch
  key <- function(fleet, x) paste(fleet, x$year, x$month, x$season, sep = "\r")
  j <- match(key(s$target, s), key(catch$fleet, catch))
  rows <- unique(j[!is.na(j)])
  if (!length(rows)) return(invisible(NULL))
  d <- catch[rows, , drop = FALSE]
  parts <- .opal_row_timing(d, cfg$data$seasons, .opal_setting(cfg, "first_year"),
                            .opal_setting(cfg, "dt"), .opal_setting(cfg, "year_start_month"),
                            split = TRUE)
  for (k in seq_along(rows)) {
    expected <- sort(unique(parts$step[parts$row == k]))
    expected <- expected[expected >= 1L & expected <= nrow(cfg$calendar)]
    given <- sort(unique(s$step[!is.na(j) & j == rows[k]]))
    if (!identical(as.integer(expected), as.integer(given))) {
      issue("setup_calendar", sprintf(
        "The split catch rows of '%s' for its catch in %s name steps %s, but under the current calendar its months fall in steps %s; rebuild the configuration with opal_config() (split rows are written for the calendar).",
        d$fleet[k], .opal_setup_data_time(d, k), .opal_enumerate(given),
        .opal_enumerate(expected)))
    }
  }
}

# A method that takes the catch at one instant has no interval (dev/ENGINE-SPEC.md R12).
.opal_setup_check_catch_interval <- function(cfg, issue) {
  method <- .opal_setting(cfg, "catch_method")
  if (identical(method, "continuous")) return(invisible(NULL))
  tm <- cfg$timing
  k <- which(tm$process == "catch" & !is.na(tm$fraction_end))
  for (i in k[!duplicated(tm$target[k])]) {
    issue("setup_catch_interval", sprintf(
      "`timing`: catch of '%s' has fraction_end = %s, but catch_method \"%s\" takes the catch at one instant. Remove fraction_end.",
      tm$target[i], format(tm$fraction_end[i]), method))
  }
}

# Biology the engine needs (section 5.5; #246 writes it with
# opal_config(biology = biology())): versions of growth, its variability,
# M, maturity and length-weight, the setting n_age and the length grid.
.opal_setup_biology_quantities <- c("growth", "growth_variability", "natural_mortality",
                                    "maturity", "fecundity", "length_weight")

.opal_setup_check_biology <- function(cfg, issue, new = FALSE) {
  have <- unique(cfg$version_map$quantity[is.na(cfg$version_map$target)])
  missing <- setdiff(.opal_setup_biology_quantities, have)
  # A weight version replaces the length-weight relationship (R12), unless
  # weight compositions need it to map their bins to the length grid. The engine of 0.2.0
  # prepares also those that are not used.
  fleets <- if (new) .opal_setup_composition_fleets(cfg, "weight") else
    cfg$data$compositions$fleet[cfg$data$compositions$type == "weight"]
  if ("weight" %in% have && !length(fleets)) {
    missing <- setdiff(missing, "length_weight")
  }
  if (length(missing)) {
    issue("setup_no_version", sprintf(
      "No %s version applies to the population in %d-%d; give the stock's biology with opal_config(biology = biology(...)), or add versions and their parameter rows.",
      .opal_enumerate(missing), .opal_setting(cfg, "first_year"),
      .opal_setting(cfg, "last_year")))
  }
  if (is.null(.opal_setting(cfg, "n_age"))) {
    issue("setup_setting", paste0(
      "Setting 'n_age' is missing; biology() writes it (opal_config(biology = )), or add a ",
      "settings row; see the settings table in dev/CONFIG-SPEC.md."))
  }
  .opal_setup_check_length_grid(cfg, issue)
}

# The biology quantities whose version in use is a vector at length.
.opal_vectors_at_length <- function(cfg) {
  v <- .opal_setup_in_use(cfg)$versions
  sort(unique(v$quantity[v$form == "vector" & v$basis %in% "length"]), method = "radix")
}

# Every fleet has selectivity, at length or at age. Only fleets that a "none" version
# serves in both are looked up; the first without selectivity is named. init_from() makes
# this check too.
.opal_setup_check_fleet_selectivity <- function(cfg, issue = NULL) {
  quantities <- c("selectivity_length", "selectivity_age")
  v <- cfg$versions
  vm <- cfg$version_map
  none <- lapply(quantities, function(q) v$version[v$quantity == q & v$form == "none"])
  served <- Map(function(q, x) vm$target[vm$quantity == q & vm$version %in% x], quantities, none)
  for (fleet in intersect(cfg$data$fleets$fleet, intersect(served[[1]], served[[2]]))) {
    absent <- Map(function(q, x) .opal_version_lookup(cfg, q, fleet)$version %in% x,
                  quantities, none)
    if (any(absent[[1]] & absent[[2]])) {
      .opal_abort("setup_reference", sprintf(
        "Fleet '%s' has neither length nor age selectivity (both forms \"none\").", fleet))
    }
  }
}

# A model needs length bins when something in it is at length (dev/ENGINE-SPEC.md
# section 3.3). Parametric selectivity at length reports missing bins itself
# (setup_selectivity_no_grid).
.opal_setup_check_length_grid <- function(cfg, issue) {
  if (!is.null(.opal_setting(cfg, "length_bin_count"))) return(invisible(NULL))
  v <- .opal_setup_in_use(cfg)$versions
  at_length <- v[v$quantity == "selectivity_length" & v$form != "none", , drop = FALSE]
  slotted <- vapply(at_length$form, function(f) !is.null(.opal_form_slots("selectivity_length", f)),
                    logical(1))
  if (any(slotted)) return(invisible(NULL))
  items <- character()
  for (type in c("length", "weight")) {
    fleets <- .opal_setup_composition_fleets(cfg, type)
    if (length(fleets)) {
      items <- c(items, sprintf("the %s compositions of %s", type,
                                .opal_enumerate(fleets, quote = TRUE)))
    }
  }
  verb <- if (length(items)) "need" else "needs"
  if (!("weight" %in% cfg$version_map$quantity)) {
    items <- c(items, "weight from the length-weight relationship")
  }
  if (nrow(at_length)) {
    vm <- cfg$version_map
    fleets <- vm$target[vm$quantity == "selectivity_length" & vm$version %in% at_length$version]
    items <- c(items, sprintf("the selectivity at length of %s", .opal_enumerate(
      sort(unique(fleets), method = "radix"), quote = TRUE)))
  }
  vectors <- .opal_vectors_at_length(cfg)
  if (length(vectors)) items <- c(items, sprintf("the %s vector at length", vectors))
  if (length(items)) {
    if (length(items) > 1L) verb <- "need"
    issue("setup_length_grid_missing", sprintf(
      "The model has no length bins, but %s %s them. Give them with opal_config(length_bins = c(start = , width = , count = )), or give these inputs at age.",
      .opal_enumerate(items, max = Inf), verb))
  }
}

# Catch shares (section 5.4): the pulses of a fleet and step (rows without
# a year) sum to 1; the split rows of one data row sum to at most 1 (below 1
# when part of the row lies outside the calendar).
.opal_setup_check_catch_shares <- function(cfg, issue) {
  tm <- cfg$timing[cfg$timing$process == "catch", , drop = FALSE]
  if (!nrow(tm)) return(invisible(NULL))
  year_of <- function(step) {
    if (is.na(step)) "every step" else as.character(cfg$calendar$year[step])
  }
  pulses <- tm[is.na(tm$year), , drop = FALSE]
  key <- paste(pulses$target, pulses$step, sep = "\r")
  for (k in unique(key)) {
    r <- pulses[key == k, , drop = FALSE]
    total <- sum(r$share)
    if (anyNA(r$share) || abs(total - 1) > 1e-8) {
      issue("setup_catch_shares", sprintf("Catch shares of '%s' sum to %s in %s, not 1.",
                                           r$target[1], format(total), year_of(r$step[1])))
    }
  }
  split <- tm[!is.na(tm$year), , drop = FALSE]
  key <- paste(split$target, split$year, split$month, split$season, sep = "\r")
  # Whether each split data row lies wholly inside the calendar: then its
  # shares sum to 1 (C4); a row partly outside keeps only its part inside.
  catch <- cfg$data$catch
  ckey <- paste(catch$fleet, catch$year, catch$month, catch$season, sep = "\r")
  inside_all <- function(k) {
    i <- match(k, ckey)
    if (is.na(i)) return(FALSE)
    p <- .opal_row_timing(catch[i, c("year", "month", "season"), drop = FALSE],
                          cfg$data$seasons, .opal_setting(cfg, "first_year"),
                          .opal_setting(cfg, "dt"), .opal_setting(cfg, "year_start_month"),
                          split = TRUE)
    all(p$step >= 1L & p$step <= nrow(cfg$calendar))
  }
  for (k in unique(key)) {
    r <- split[key == k, , drop = FALSE]
    total <- sum(r$share)
    if (anyNA(r$share) || any(r$share < 0) || total > 1 + 1e-8 ||
        (abs(total - 1) > 1e-8 && inside_all(k))) {
      issue("setup_catch_shares", sprintf(
        "Catch shares of '%s' sum to %s in %s (the split rows of its catch in %s), not 1.",
        r$target[1], format(total), r$year[1], .opal_setup_data_time(r, 1L)))
    }
  }
}

.opal_setup_data_time <- function(x, i) {
  time <- sprintf("year %d", x$year[i])
  if (!is.na(x$month[i])) time <- sprintf("%s, month %d", time, x$month[i])
  if (!is.na(x$season[i])) time <- sprintf("%s, season %s", time, format(x$season[i]))
  time
}

# Phase "values" ---------------------------------------------------------------------

# Log-scale parameters whose value may be 0: the engine takes log 0 = -Inf
# as a value (0.2.0's log_cpue_tau = -Inf: no added SD; initial F of -Inf:
# unfished equilibrium, R13). An estimated row still needs a finite start.
.opal_setup_log_zero_ok <- c("index_extra_sd", "initial_f")

# Parameters on the natural scale that must be above 0: weight is a * length^b.
.opal_setup_positive <- c("length_weight_a", "length_weight_b")

# init, bounds, transform, estimate and random of every row.
.opal_setup_check_parameter_values <- function(cfg, issue) {
  pt <- cfg$parameters
  dt <- .opal_setting(cfg, "dt")
  # At most five problems per parameter and version, then a count.
  limit <- 5L
  shown <- list()
  hidden <- list()
  report <- issue
  issue <- function(id, text) {
    key <- paste(pt$parameter[i], pt$version[i], sep = "\r")
    n <- shown[[key]] %||% 0L
    if (n < limit) {
      shown[[key]] <<- n + 1L
      report(id, text)
    } else {
      hidden[[key]] <<- c(hidden[[key]], i)
    }
  }
  on.exit(for (key in names(hidden)) {
    j <- hidden[[key]][1]
    report("setup_parameter_value", sprintf(
      "Parameter '%s'%s: %d more %s with problems.", pt$parameter[j],
      if (is.na(pt$version[j])) "" else sprintf(" (version '%s')", pt$version[j]),
      length(hidden[[key]]), if (length(hidden[[key]]) == 1L) "row" else "rows"))
  }, add = TRUE)
  # Selectivity rows are in natural units: the row's transform is its slot's
  # (CONFIG-SPEC 5.12a).
  is_sel <- pt$parameter == "selectivity"
  sel_ctx <- if (any(is_sel)) .opal_sel_context(cfg, pt[is_sel, , drop = FALSE]) else NULL
  sel_row <- cumsum(is_sel)
  i <- 0L
  # Dispersion rows setup maps off are bounds-checked as fixed rows.
  est <- .opal_setup_effective_estimate(cfg)
  calculated <- .opal_is_default_fecundity(cfg)
  for (i in seq_len(nrow(pt))) {
    spec <- .opal_setup_parameter_spec(pt$parameter[i])
    kind <- if (is_sel[i]) sel_ctx$kind[sel_row[i]] else NA_character_
    if (!is.na(kind)) spec$transform <- .opal_sel_kinds[[kind]]$transform else
      if (is_sel[i]) spec$transform <- pt$transform[i]
    label <- .opal_setup_row_label(pt, i, if (is_sel[i]) sel_ctx$slot[sel_row[i]] else NA_character_)
    problem <- function(text) issue("setup_parameter_value", sprintf("Parameter %s is %s.",
                                                                     label, text))
    tr <- pt$transform[i]
    if (is.na(tr) || !(tr %in% c(.opal_transforms, .opal_reserved_transforms))) {
      issue("setup_option", sprintf("`parameters`$transform is '%s'; use %s.", tr,
                                    .opal_enumerate(dQuote(.opal_transforms, FALSE),
                                                    conjunction = "or")))
    } else if (tr != spec$transform) {
      issue("setup_transform", sprintf(
        "Parameter '%s'%s is estimated on the %s scale in this version; transform '%s' is not available%s.",
        pt$parameter[i],
        if (is_sel[i] && !is.na(sel_ctx$slot[sel_row[i]])) sprintf(
          " (slot '%s' of version '%s')", sel_ctx$slot[sel_row[i]], pt$version[i]) else "",
        if (spec$transform == "none") "natural" else spec$transform, tr,
        if (tr %in% .opal_reserved_transforms) " (reserved for a later stage)" else ""))
    }
    for (column in c("estimate", "random")) {
      if (is.na(pt[[column]][i])) problem(sprintf("missing `%s` (NA); use TRUE or FALSE", column))
    }
    # Fixed inputs of the 0.2.0 engine (data fields, C5) cannot be estimated.
    if (identical(spec$source, "data") && !isTRUE(spec$reserved) &&
        (isTRUE(pt$estimate[i]) || isTRUE(pt$random[i]))) {
      problem(sprintf("estimated, but '%s' is a fixed input on this engine (a data field of opal 0.2.0); set estimate = FALSE and random = FALSE",
                      pt$parameter[i]))
    }
    x <- pt$init[i]
    lo <- pt$lower[i]
    hi <- pt$upper[i]
    if (calculated[i]) next
    if (is.na(x) || !is.finite(x)) {
      problem(sprintf("%s; give a finite init", if (is.na(x)) "missing (init NA)" else "not finite"))
      next
    }
    if (pt$parameter[i] %in% .opal_setup_positive && x <= 0) {
      problem(sprintf("%s; weight is length_weight_a * length^length_weight_b, so both must be above 0",
                      format(x)))
      next
    }
    if (!is.na(kind) && pt$group[i] == .opal_default_group && .opal_setup_selectivity_value(
        issue, kind, sel_ctx$slot[sel_row[i]], pt$version[i], x, cfg, pt$quantity[i])) next
    # A log scale (C17): bounds >= 0 (a lower bound of 0 is the log scale's
    # -Inf, no limit). The value itself is > 0, except where the engine
    # takes -Inf as a value (`index_extra_sd` 0: no added SD; G1).
    log_scale <- identical(spec$transform, "log")
    if (log_scale && (x < 0 || isTRUE(lo < 0) || isTRUE(hi < 0))) {
      problem(sprintf("negative on its log scale (init %s, bounds %s to %s); use values >= 0 (a lower bound of 0 means no limit)",
                      format(x), format(lo), format(hi)))
      next
    }
    if (log_scale && x == 0 && !(pt$parameter[i] %in% .opal_setup_log_zero_ok)) {
      problem(sprintf("0 on its log scale, which the engine cannot use as a value (log 0 = -Inf); give a positive init%s",
                      if (isTRUE(pt$estimate[i])) "" else " (it is fixed)"))
      next
    }
    if (identical(kind, "prob") && ((is.finite(lo) && (lo < 0 || lo > 1)) ||
                                     (is.finite(hi) && (hi < 0 || hi > 1)))) {
      problem(sprintf("outside [0, 1] on its logit scale (bounds %s to %s); use values in [0, 1] (0 and 1, or -Inf and Inf, mean no limit)",
                      format(lo), format(hi)))
      next
    }
    if (is.na(lo) || is.na(hi) || lo > hi) {
      problem(sprintf("given bounds %s to %s; use lower <= upper (%s for none)",
                      format(lo), format(hi),
                      if (log_scale) "0 and Inf on this log scale" else "-Inf and Inf"))
      next
    }
    # The engine bounds estimated elements only (a fixed element may lie
    # outside, e.g. double-normal slots 5-6 at -9 in the bundled models).
    if (est[i] && (x < lo || x > hi)) {
      problem(sprintf("outside its bounds: init %s, bounds %s to %s", format(x), format(lo),
                      format(hi)))
      next
    }
    if (est[i] && !isTRUE(spec$reserved) && isTRUE(tr == spec$transform) &&
        !is_sel[i] && !is.finite(.opal_parameter_to_engine(x, pt$parameter[i], dt))) {
      problem(sprintf("estimated from init %s, which is not finite on its %s estimation scale; start it inside its bounds",
                      format(x), spec$transform))
    }
  }
}

# Growth values that are divided by (R8): the two reference ages differ, and Richards'
# exponent is not 0.
.opal_setup_check_growth_values <- function(cfg, issue) {
  pt <- cfg$parameters
  v <- cfg$versions
  value <- function(version, parameter) {
    x <- pt$init[pt$quantity == "growth" & pt$version %in% version & pt$parameter == parameter &
                   pt$index %in% 1L]
    if (length(x) == 1L) x else NA_real_
  }
  # Compared in steps, as the engine reads them. The von Bertalanffy and Richards curves
  # divide by the difference of the reference ages; under cessation growth the spread of
  # length at age divides by the difference of the lengths there.
  steps <- function(age) .opal_whole_steps(age / .opal_setting(cfg, "dt"))
  with_ages <- Filter(function(form) {
    all(c("growth_ref_age_1", "growth_ref_age_2") %in% .opal_form_required("growth", form))
  }, .opal_form_names("growth"))
  for (k in which(v$quantity == "growth" & v$form %in% with_ages)) {
    version <- v$version[k]
    a1 <- value(version, "growth_ref_age_1")
    a2 <- value(version, "growth_ref_age_2")
    if (!is.na(a1) && !is.na(a2) && steps(a1) == steps(a2)) {
      issue("setup_parameter_value", sprintf(
        "Growth version '%s' has the same reference age twice (growth_ref_age_1 = growth_ref_age_2 = %s); %s divides by their difference, so give two different ages.",
        version, format(a1),
        if (v$form[k] == "cessation") "the spread of length at age" else "the curve"))
    } else if (!is.na(a1) && !is.na(a2) && steps(a1) > steps(a2) &&
                 !.opal_ages_in_any_order(cfg)) {
      issue("setup_parameter_value", sprintf(
        "Growth version '%s' has growth_ref_age_1 = %s years after growth_ref_age_2 = %s years; the first reference age has to be the younger one.",
        version, format(a1), format(a2)))
    }
    if (identical(v$form[k], "richards")) {
      b <- value(version, "growth_richards_b")
      if (!is.na(b) && b == 0) {
        issue("setup_parameter_value", sprintf(
          "Growth version '%s' (form \"richards\") has growth_richards_b = 0; the exponent must be nonzero (use form \"von_bertalanffy\" for the limiting case).",
          version))
      }
    }
  }
  .opal_setup_check_first_ages(cfg, issue)
  .opal_setup_check_old_import(cfg, issue)
  .opal_setup_check_growth_ages(cfg, issue, value)
}

# What the growth curves need of the age classes. The engine would stop on these;
# setup names them. `value(version, parameter)` is a row's value.
.opal_setup_check_growth_ages <- function(cfg, issue, value) {
  v <- cfg$versions[cfg$versions$quantity == "growth", , drop = FALSE]
  dt <- .opal_setting(cfg, "dt")
  options <- .opal_engine_options(cfg)
  classes <- options$first_growth_age + seq_len(options$n_age) - 1
  # Each age by itself: format() of several gives them all the same number of decimals.
  years <- function(steps) vapply(steps * dt, function(x) format(signif(x, 6)), "")
  ages <- if (options$n_age > 3L) {
    sprintf("%s, ..., %s years", paste(years(classes[1:2]), collapse = ", "),
            years(classes[options$n_age]))
  } else {
    paste(.opal_enumerate(years(classes)), if (options$n_age == 1L && dt == 1) "year" else "years")
  }
  # In an import they can be others than those of the classes.
  own <- options$first_growth_age == options$first_age
  class_age <- if (own) "the age of an age class" else "an age of growth"
  advice <- if (own) "Give the age of a class." else "Give one of these ages."
  between <- function(age) !is.na(age) && !(.opal_whole_steps(age / dt) %in% classes)
  for (k in seq_len(nrow(v))) {
    version <- v$version[k]
    if (options$growth_plus_group == "ss3_approximation" && v$form[k] != "von_bertalanffy") {
      issue("setup_setting", sprintf(
        "Growth version '%s' (form \"%s\") cannot use growth_plus_group = \"ss3_approximation\": the approximation is defined for von Bertalanffy growth only. Set growth_plus_group to \"none\".",
        version, v$form[k]))
    }
    first <- value(version, "growth_ref_age_1")
    pt <- cfg$parameters
    multipliers <- pt$parameter == "growth_k_multiplier" & pt$version %in% version
    if (v$form[k] == "von_bertalanffy" && any(multipliers) && between(first)) {
      issue("setup_parameter_value", sprintf(
        "Growth version '%s' has K multipliers and growth_ref_age_1 = %s years, which is not %s (%s); the curve is built class by class from that age. %s",
        version, format(first), class_age, ages, advice))
    }
    if (v$form[k] == "cessation") {
      for (parameter in c("growth_ref_age_1", "growth_ref_age_2")) {
        age <- value(version, parameter)
        if (between(age)) {
          issue("setup_parameter_value", sprintf(
            "Growth version '%s' (form \"cessation\") has %s = %s years, which is not %s (%s). %s",
            version, parameter, format(age), class_age, ages, advice))
        }
      }
    }
  }
}

# An import runs with its first reference age after the second, as in opal 0.2.0: the curve through
# the two lengths is the same. Not with the SD on a line, which is held outside these ages and so
# needs their order.
.opal_ages_in_any_order <- function(cfg) {
  v <- cfg$versions
  used <- .opal_versions_in_use(cfg, "growth_variability")
  form <- v$form[v$quantity == "growth_variability" & v$version %in% used]
  !is.null(cfg$legacy) && all(form == "cv")
}

# An import saved before #360, when the `index` of a K multiplier counted from the source's
# `min_age`. It has no `growth_first_age`, which an import with another `min_age` than 1 has now.
.opal_setup_check_old_import <- function(cfg, issue) {
  source <- cfg$legacy$values$data$min_age %||% 1
  if (source == 1 || !is.null(.opal_setting(cfg, "growth_first_age")) ||
        !length(.opal_rows_in_use(cfg, "growth_k_multiplier"))) return(invisible(NULL))
  issue("setup_legacy_import", sprintf(
    "This configuration was imported by an earlier version of opal, which gave the K multipliers of a model with min_age = %s the numbers of other age classes. Import the model again with opal_from_legacy().",
    format(source)))
}

# The first age class is 0 or one step old (R43), and growth has another first age only in an
# import: one step. A direct edit of `cfg$settings` can say anything.
.opal_setup_check_first_ages <- function(cfg, issue) {
  dt <- .opal_setting(cfg, "dt")
  growth <- .opal_setting(cfg, "growth_first_age")
  if (!is.null(growth) && .opal_whole_steps(growth / dt) != 1) {
    issue("setup_setting", sprintf(
      "Setting 'growth_first_age' is %s; opal_from_legacy() writes one step (%s), and other models have no such row: delete it.",
      format(growth), format(dt)))
  }
  own <- is.null(growth) && is.null(cfg$legacy)
  if (own && !(.opal_first_age(cfg) %in% 0:1)) {
    issue("setup_setting", sprintf(
      "Setting 'min_age' is %s; the first age class is 0 or one step (%s) old. Rebuild the configuration with opal_config(min_age = ).",
      format(.opal_setting(cfg, "min_age")), format(dt)))
  }
}

# Mean length at age and its SD are above 0 at the starting values. The mean comes first, because
# one below 0 can be the cause of an SD below 0. NaN counts too. Models of the legacy preset run
# with both, as in opal 0.2.0.
.opal_setup_check_length_at_age <- function(cfg, engine, issue) {
  tell <- if (identical(.opal_setting(cfg, "preset"), "legacy")) .opal_warn else issue
  ages <- (engine$options$first_age + seq_len(engine$options$n_age) - 1) * .opal_setting(cfg, "dt")
  classes <- function(k, name, x) {
    .opal_enumerate(sprintf("age %s years (%s %s)", vapply(ages[k], format, "", digits = 6), name,
                            vapply(x[k], format, "", digits = 3)))
  }
  above_0 <- function(x) (x > 0) %in% TRUE
  said <- character()
  for (row in seq_len(nrow(engine$biology))) {
    g <- .opal_engine_growth_at_start(engine, row)
    short <- which(!above_0(g$mean))
    wrong <- which(!above_0(g$sd))
    if (length(short)) {
      id <- "setup_growth_length"
      text <- sprintf("Mean length at age is not above 0 at the starting values for %s. Give growth values whose curve is above 0 at every age class, for example a larger growth_L1.",
                      classes(short, "mean length", g$mean))
    } else if (length(wrong)) {
      id <- "setup_growth_sd"
      text <- sprintf("The SD of length at age is not above 0 at the starting values for %s. %s",
                      classes(wrong, "SD", g$sd),
                      .opal_growth_sd_advice(engine, row, g$sd, wrong))
    } else {
      next
    }
    if (!(text %in% said)) tell(id, text)
    said <- c(said, text)
  }
}

# What helps against the SDs `sd` of a row of `biology` that are not above 0, those of the
# classes `wrong`.
.opal_growth_sd_advice <- function(engine, row, sd, wrong) {
  if (anyNA(sd[wrong])) {
    return("Check the growth values: the lengths at the two reference ages have to differ.")
  }
  o <- engine$options
  curve <- .opal_engine_growth_curve(engine$biology[row, ], engine$parameters, engine, .opal_once())
  A <- unlist(curve$reference_age) - o$first_growth_age + 1
  if (o$growth_cv_outside == "line" && any(wrong < A[1] | wrong >= A[2])) {
    return("Under the legacy preset the CV of length follows a straight line in mean length also outside the reference ages: form(cfg, \"growth_variability\", form = \"sd\") holds the SD there.")
  }
  "Between the reference ages the CV or SD follows a straight line in mean length, and K multipliers make fish there longer than L2 or shorter than L1: change growth_k_multiplier, or bring the two values of the CV or SD closer together."
}

# The labels and growth of a model start at different ages: an import from opal 0.2.0, which
# counts the ages of growth from one step whatever `min_age` is. Not once the user has set both
# reference ages, as the message says to (origin "user").
.opal_setup_message_growth_ages <- function(cfg, engine) {
  options <- engine$options
  steps <- options$first_growth_age - options$first_age
  at <- c(.opal_rows_in_use(cfg, "growth_ref_age_1"), .opal_rows_in_use(cfg, "growth_ref_age_2"))
  if (steps == 0 || all(cfg$parameters$origin[at] %in% "user")) return(invisible(NULL))
  dt <- .opal_setting(cfg, "dt")
  years <- function(x) sprintf("%s %s", format(signif(x, 6)), if (x == 1) "year" else "years")
  now <- cfg$parameters$init[at]
  value <- function(x) format(x, digits = 15)
  .opal_inform("setup_growth_ages", sprintf(
    "The first age class is shown as age %s (min_age) and has a mean length of %s %s, which growth gives to age %s: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too %s for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, \"growth_ref_age_1\", init = %s); cfg <- parameter_values(cfg, \"growth_ref_age_2\", init = %s). If the length is right, the same calls with init = %s and init = %s end this message.",
    years(options$first_age * dt), format(.opal_engine_growth_at_start(engine)$mean[1], digits = 3),
    .opal_setting(cfg, "length_units"), years(options$first_growth_age * dt),
    if (steps > 0) "long" else "short", value(now[1] + steps * dt), value(now[2] + steps * dt),
    value(now[1]), value(now[2])))
}

# The plus group divides by 1 - exp(-M) at the terminal age (R7), so natural mortality there
# is positive. At every age it is finite and not below 0. M is that of the engine's curves at
# the starting values, whatever its form and basis.
.opal_setup_check_terminal_mortality <- function(engine, issue, legacy = FALSE) {
  n_age <- engine$options$n_age
  accumulate <- engine$options$length_grid_tails == "accumulate"
  text <- off_bins <- character()
  M <- .opal_engine_mortality_at_start(engine)
  for (b in seq_along(M)) {
    m <- M[[b]]
    problem <- .opal_setup_mortality_off_bins(engine, b, m, legacy)
    off_bins <- c(off_bins, problem)
    # The M of a class without fish on the length bins says nothing about the M that was given.
    # The legacy preset runs with it.
    if (length(problem) && !legacy && !accumulate) next
    if (!(is.finite(m[n_age]) && m[n_age] > 0)) {
      text <- c(text, sprintf(
        "Natural mortality at the terminal age is %s; the plus group needs M > 0 there (it divides by 1 - exp(-M)). Give the oldest age class a positive mortality.",
        format(m[n_age])))
    } else if (length(wrong <- which(!is.finite(m) | m < 0))) {
      text <- c(text, sprintf(
        "Natural mortality at age class %d is %s; it has to be finite and not below 0.",
        wrong[1L], format(m[wrong[1L]])))
    }
  }
  tell <- if (accumulate) .opal_inform else if (legacy) .opal_warn else issue
  for (problem in unique(off_bins)) tell("setup_mortality_length_bins", problem)
  for (problem in unique(text)) issue("setup_parameter_value", problem)
}

# Each `x` as text with 3 digits (or `least`), or as many as show that it is not the `other` value.
.opal_format_apart <- function(x, other, least = 3L) {
  mapply(function(x, other) {
    digits <- least
    while (digits < 15L && x != other && format(x, digits = digits) == format(other, digits = digits)) {
      digits <- digits + 1L
    }
    format(x, digits = digits)
  }, x, other)
}

# The text for a biology row whose M is by length and that has an age class with almost no fish
# on the length bins, else NULL. M at age is a mean over the bins, and get_pla() adds 1e-12 to
# the share on them before it divides by it, so such a class gets an M near 0 instead of the M
# given. At the limit, a share of 1e-9, an M that is the same at every length is 0.1% too low.
# One that changes with length can be further off, also just above the limit: the class gets the M
# of the nearest bin. Weight and selectivity at length have the same problem; those are left as
# they are. 0.2.0 runs such a model, so under the legacy preset the text is that of a
# warning, with the M of each class, `m`. With length_grid_tails = "accumulate" (#304) the class
# has the M of the first or last bin, which is the rule, so the text is that of a message.
.opal_setup_mortality_off_bins <- function(engine, b, m, legacy) {
  row <- engine$biology[b, ]
  if (!identical(engine$versions$basis[row$natural_mortality], "length")) return(NULL)
  on_bins <- .opal_engine_share_on_bins(row, engine)
  k <- which(on_bins$share < 1e-9)
  if (!length(k)) return(NULL)
  accumulate <- engine$options$length_grid_tails == "accumulate"
  at_length <- .opal_engine_quantity_curve(row$natural_mortality, row, on_bins,
                                           engine$parameters, engine, .opal_once())
  # With the same M in every bin it does not matter in which one a fish is counted.
  if (accumulate && length(unique(at_length)) == 1L) return(NULL)
  if (!legacy && !accumulate) k <- k[1L]
  bins <- range(engine$length_bins$lower, engine$length_bins$upper)
  classes <- sprintf("age class %d (mean length %s)", k,
                     vapply(on_bins$length[k], format, "", digits = 3))
  below <- on_bins$length[k] < mean(bins)
  text <- if (accumulate) {
    sprintf("Natural mortality is given by length, and an age class with almost no fish within the length bins (%s to %s) gets that of the bin at the end: %s.",
            format(bins[1]), format(bins[2]), .opal_enumerate(paste(
              ifelse(below, "the first", "the last"), "for", classes)))
  } else if (legacy) {
    sprintf("Natural mortality is given by length, but an age class with almost no fish on the length bins (%s to %s) does not get it: %s. opal 0.2.0 does the same.",
            format(bins[1]), format(bins[2]), .opal_enumerate(paste(
              classes, "gets", .opal_format_apart(m[k], at_length[ifelse(
                below, 1L, length(at_length))]))))
  } else {
    sprintf("Natural mortality is given by length, but %s has almost no fish on the length bins (%s to %s), so its mortality would come out too low.",
            classes, format(bins[1]), format(bins[2]))
  }
  sprintf("%s %s, or give M by age.", text, .opal_capitalise(paste(c(
    if (any(below)) "start the length bins lower",
    if (any(!below)) "end the length bins higher"), collapse = " and ")))
}

# Rows with one label are one estimate, which has one starting value: RTMB would start at the mean
# of theirs. For the new engine; that of 0.2.0 has always taken the mean.
.opal_setup_check_shared_init <- function(cfg, issue) {
  pt <- cfg$parameters
  k <- which(!is.na(pt$share) & pt$estimate %in% TRUE & is.finite(pt$init))
  label <- .opal_key(pt$quantity, pt$parameter, pt$share)[k]
  for (rows in split(k, factor(label, unique(label)))) {
    value <- pt$init[rows]
    if (diff(range(value)) <= 1e-9 * max(1, abs(value))) next
    parameter <- pt$parameter[rows[1L]]
    # Other parameters need more keys than the index.
    call <- if (parameter %in% .opal_deviation_vectors) {
      sprintf(", for example cfg <- parameter_values(cfg, \"%s\", init = %s, index = %s)",
              parameter, signif(value[1L], 6), .opal_index_text(pt$index[rows]))
    } else ""
    issue("setup_share_conflict", sprintf(paste(
      "Parameter '%s' elements sharing '%s' are one estimate but have different `init`: %s.",
      "Give them the same value%s."), parameter, pt$share[rows[1L]],
      .opal_enumerate(signif(unique(value), 6)), call))
  }
}

# Elements sharing a level (0.2.0 map levels) agree in what makes them one
# parameter.
.opal_setup_check_shares <- function(cfg, issue) {
  pt <- cfg$parameters
  rows <- which(!is.na(pt$share))
  if (!length(rows)) return(invisible(NULL))
  s <- pt[rows, , drop = FALSE]
  # The phases each element is free in (both phase forms; C6). Invalid phase
  # rows are the phases check's to report.
  free <- tryCatch(.opal_setup_free_phases(cfg), error = function(e) NULL)
  # An element that shares its level with no other has nothing to agree with.
  key <- paste(s$quantity, s$parameter, s$share, sep = "\r")
  for (k in intersect(key, key[duplicated(key)])) {
    in_k <- key == k
    r <- s[in_k, , drop = FALSE]
    differ <- c(estimate = "estimate", bounds = "lower", bounds = "upper",
                transform = "transform", random = "random")
    what <- unique(names(differ)[vapply(differ, function(col) length(unique(r[[col]])) > 1L,
                                        logical(1))])
    if (!is.null(free) && all(r$estimate %in% TRUE)) {
      pattern <- apply(free[rows[in_k], , drop = FALSE], 1, paste, collapse = "")
      if (length(unique(pattern)) > 1L) what <- c(what, "phases")
    }
    if (length(what)) {
      issue("setup_share_conflict", sprintf(
        "Parameter '%s' elements sharing '%s' differ in %s.", r$parameter[1], r$share[1],
        .opal_enumerate(what)))
    }
    .opal_setup_check_shared_theta(cfg, r, issue)
    # Selectivity rows hold natural values: rows of different slot kinds (a
    # location and a width, a width and a probability) map to different
    # engine values, so one shared estimate would not be the value written
    # in each (CONFIG-SPEC 5.9, 5.12a).
    if (identical(r$parameter[1], "selectivity")) {
      sc <- .opal_sel_context(cfg, r)
      kinds <- unique(sc$kind[!is.na(sc$kind)])
      if (length(kinds) > 1L) {
        issue("setup_share_conflict", sprintf(
          "Selectivity rows sharing '%s' are of different slot kinds (%s); their natural values map to different engine values, so the shared estimate would not be the value written in each. Share slots of the same kind only (for example two widths).",
          r$share[1], .opal_enumerate(paste0(r$version, ":", sc$slot), quote = TRUE)))
      }
    }
  }
  # One label on estimated rows of different quantities that the engine keeps
  # in one parameter (age and length selectivity are both `par_sel`): the
  # adapter would tie them silently (R9).
  est <- s[s$estimate %in% TRUE, , drop = FALSE]
  engine <- .opal_parameter_spec$engine[match(est$parameter, .opal_parameter_spec$parameter)]
  unit <- ifelse(is.na(engine), paste(est$quantity, est$parameter), engine)
  key <- paste(unit, est$share, sep = "\r")
  for (k in intersect(key, key[duplicated(key)])) {
    r <- est[key == k, , drop = FALSE]
    kinds <- unique(paste(r$quantity, r$parameter))
    if (length(kinds) > 1L) {
      issue("setup_share_conflict", sprintf(
        "The share label '%s' is used by %s; on this engine these are one parameter, so the label would tie them together. Give each quantity its own label.",
        r$share[1], .opal_enumerate(unique(r$quantity), quote = TRUE)))
    }
  }
}

# The estimated rows `r` of `parameters` share a value. A theta of the Dirichlet-multinomial is the
# concentration itself, that of the Dirichlet the concentration for each fish of the sample, so
# fleets with the one and with the other have no theta in common.
.opal_setup_check_shared_theta <- function(cfg, r, issue) {
  parameter <- r$parameter[1L]
  component <- c(length_comp_theta = "length_composition",
                 weight_comp_theta = "weight_composition")[parameter]
  if (is.na(component)) return(invisible(NULL))
  lik <- cfg$likelihood[cfg$likelihood$component == component & cfg$likelihood$use %in% TRUE &
                          cfg$likelihood$distribution %in% .opal_dirichlet_distributions, ]
  lik <- lik[lik$target %in% r$target[r$estimate %in% TRUE], , drop = FALSE]
  of <- split(lik$target, factor(lik$distribution, unique(lik$distribution)))
  if (length(of) < 2L) return(invisible(NULL))
  issue("setup_share_conflict", sprintf(paste(
    "Parameter '%s' elements sharing '%s' belong to fleets with different distributions: %s. Theta",
    "is the concentration of a sample in the Dirichlet-multinomial and the concentration for each",
    "fish of it in the Dirichlet, so one value cannot be both. Give these fleets one distribution,",
    "or each distribution its own label in cfg$parameters$share."),
    parameter, r$share[1L], paste(sprintf("%s (%s)", names(of), vapply(
      of, .opal_enumerate, "", quote = TRUE)), collapse = " and ")))
}

# Whether the rows `pt` are deviations, which have a density of their own as random effects.
.opal_is_deviation <- function(parameter) grepl("_deviation$", parameter)

# Any other random effect has its prior as its density. Without one the integral over it is not
# that of a model. But catchability is integrated with a flat prior on its logarithm where it has
# none (ENGINE-SPEC R41). Under the legacy preset the model is that of the import.
.opal_setup_check_random_density <- function(cfg, issue) {
  if (.opal_setting(cfg, "preset") %in% "legacy") return(invisible(NULL))
  pt <- cfg$parameters
  lik <- cfg$likelihood[cfg$likelihood$component == "prior", , drop = FALSE]
  weight <- any(lik$use %in% TRUE & !(lik$lambda %in% 0))
  none <- pt$random %in% TRUE & pt$estimate %in% TRUE & !.opal_is_deviation(pt$parameter) &
    pt$parameter != "catchability" &
    (!weight | pt$prior %in% "none" | pt$prior_lambda %in% 0)
  for (parameter in unique(pt$parameter[none])) {
    issue("setup_random_density", sprintf(paste(
      "'%s' is a random effect without a density: what is not a deviation needs a prior with a",
      "weight for that. To estimate it as usual: cfg <- parameter_values(cfg, \"%s\", random = FALSE).",
      "To keep it random, %s."),
      parameter, parameter, if (weight || pt$prior[none & pt$parameter == parameter][1L] == "none") {
        paste0(sprintf("give it a prior with priors(cfg, \"%s\", ...)", parameter), if (!weight) {
          " and the priors a weight: weights(cfg, \"prior\", use = TRUE, lambda = 1)"
        })
      } else {
        "give the priors a weight: weights(cfg, \"prior\", use = TRUE, lambda = 1)"
      }))
  }
}

# Prior types and parameters (section 5.9): known type, parameters valid for
# it, a type that converts to the row's estimation scale, prior_lambda >= 0.
.opal_setup_check_priors <- function(cfg, issue) {
  pt <- cfg$parameters
  dt <- .opal_setting(cfg, "dt")
  types <- c("none", "normal", "lognormal", "logitnormal", "student", "beta")
  is_sel <- pt$parameter == "selectivity"
  sel_ctx <- if (any(is_sel)) .opal_sel_context(cfg, pt[is_sel, , drop = FALSE]) else NULL
  sel_row <- cumsum(is_sel)
  for (i in seq_len(nrow(pt))) {
    type <- pt$prior[i]
    lambda <- pt$prior_lambda[i]
    if (is.na(lambda) || !is.finite(lambda) || lambda < 0) {
      issue("setup_prior", sprintf("Prior on '%s' is %s with weight %s; prior_lambda must be a number >= 0.",
                                   pt$parameter[i], type, format(lambda)))
    }
    if (is.na(type) || !(type %in% types)) {
      issue("setup_option", sprintf("`parameters`$prior is '%s'; use %s.", type,
                                    .opal_enumerate(dQuote(types, FALSE), conjunction = "or")))
      next
    }
    if (type == "none") next
    p1 <- pt$prior_par1[i]
    p2 <- pt$prior_par2[i]
    where <- if (is_sel[i] && !is.na(sel_ctx$slot[sel_row[i]])) {
      sprintf(" (slot '%s' of version '%s')", sel_ctx$slot[sel_row[i]], pt$version[i])
    } else ""
    problem <- function(text) issue("setup_prior", sprintf("Prior on '%s'%s is %s with %s.",
                                                           pt$parameter[i], where, type, text))
    if (is.na(p1) || is.na(p2) || !is.finite(p1) || !is.finite(p2)) {
      problem("missing or non-finite parameters (prior_par1, prior_par2)")
      next
    }
    if (p2 <= 0) {
      problem(sprintf("prior_par2 %s; the %s must be > 0", format(p2),
                      if (type == "beta") "precision" else "SD or scale"))
      next
    }
    if (type == "lognormal" && p1 <= 0) {
      problem(sprintf("median %s; a lognormal median must be > 0", format(p1)))
      next
    }
    if (type == "beta" && (p1 <= 0 || p1 >= 1)) {
      problem(sprintf("mean %s; a beta mean must be in (0, 1)", format(p1)))
      next
    }
    spec <- .opal_setup_parameter_spec(pt$parameter[i])
    if (isTRUE(spec$reserved)) next
    if (is_sel[i]) {
      kind <- sel_ctx$kind[sel_row[i]]
      if (!is.na(kind)) {
        family <- .opal_sel_kinds[[kind]]$prior
        if (type != family) {
          problem(sprintf("no form for a slot of this kind in stage 1a (use \"%s\"; \"student\" and \"beta\" are reserved for selectivity until stage 1b)",
                          family))
        } else if (type == "logitnormal" && (p1 <= 0 || p1 >= 1)) {
          problem(sprintf("centre %s; a logit-normal centre must be in (0, 1)", format(p1)))
        }
        next
      }
    }
    conv <- .opal_prior_to_engine(type, p1, p2, pt$parameter[i], dt)
    if (is.null(conv)) {
      problem(sprintf("no form on its estimation scale (transform \"%s\"; use %s)",
                      spec$transform,
                      if (spec$transform == "log") "\"lognormal\"" else
                        "\"normal\", \"student\" or \"beta\""))
    }
  }
}

# Phase "likelihood and bins" ---------------------------------------------------------

.opal_setup_check_likelihood_values <- function(cfg, issue, new = FALSE) {
  lik <- cfg$likelihood
  grid <- tryCatch(.opal_grid_edges(cfg), opal_condition = function(e) NULL)
  width <- .opal_setting(cfg, "length_bin_width")
  tol <- .opal_setting(cfg, "length_edge_tol", if (is.null(width)) 0 else 1e-8 * width)
  problem <- function(i, text) issue("setup_likelihood", sprintf(
    "Likelihood for %s%s: %s.", lik$component[i],
    if (is.na(lik$target[i])) "" else sprintf(" of '%s'", lik$target[i]), text))
  option <- function(column, value, names) issue("setup_option", sprintf(
    "`likelihood`$%s is '%s'; use %s.", column, value,
    .opal_enumerate(dQuote(names, FALSE), conjunction = "or")))
  for (i in seq_len(nrow(lik))) {
    comp <- lik$component[i]
    spec <- .opal_likelihood_components[[comp]]
    if (is.na(lik$use[i])) problem(i, "`use` is NA; use TRUE or FALSE")
    if (is.na(lik$lambda[i]) || !is.finite(lik$lambda[i]) || lik$lambda[i] < 0) {
      problem(i, sprintf("lambda %s; use a number >= 0", format(lik$lambda[i])))
    }
    if (is.null(spec) || is.null(spec$distributions)) next
    d <- lik$distribution[i]
    if (is.na(d) || !(d %in% c(spec$distributions, names(.opal_reserved_distributions)))) {
      option("distribution", d, spec$distributions)
    }
    if (!grepl("composition$", comp)) next
    # This engine needs both on every composition row (C19), also on rows
    # not used: data preparation validates every row before it drops the
    # unused ones (R14).
    if (is.na(lik$var_adjust[i])) problem(i, "var_adjust is missing; use a number > 0 (1 for no adjustment)")
    if (is.na(lik$add_to_comp[i])) problem(i, "add_to_comp is missing; use a number >= 0 (1e-8 by default)")
    # tails must be given too (R15): a missing value would reach match.arg().
    if (is.na(lik$tails[i])) {
      option("tails", NA_character_, .opal_likelihood_options$tails)
    }
    va <- lik$var_adjust[i]
    if (!is.na(va) && (!is.finite(va) || va <= 0)) problem(i, sprintf("var_adjust %s; use a number > 0", format(va)))
    cap <- lik$n_cap[i]
    if (!is.na(cap) && (!is.finite(cap) || cap <= 0)) problem(i, sprintf("n_cap %s; use a number > 0, or NA for no cap", format(cap)))
    add <- lik$add_to_comp[i]
    if (!is.na(add) && (!is.finite(add) || add < 0)) problem(i, sprintf("add_to_comp %s; use a number >= 0", format(add)))
    for (column in c("tails", "form", "length_time")) {
      value <- lik[[column]][i]
      if (!is.na(value) && !(value %in% .opal_likelihood_options[[column]])) {
        option(column, value, .opal_likelihood_options[[column]])
      }
    }
    # The size limits that no message has named yet.
    limits <- c("min_size", "max_size")
    # Weight compositions on the weight grid (the legacy preset's two-stage
    # mapping; C7).
    if (comp == "weight_composition" && !is.null(.opal_setting(cfg, "weight_bin_width"))) {
      w_start <- .opal_setting(cfg, "weight_bin_start")
      w_width <- .opal_setting(cfg, "weight_bin_width")
      w_count <- .opal_setting(cfg, "weight_bin_count")
      w_lower <- w_start + (seq_len(w_count) - 1) * w_width
      w_tol <- .opal_setting(cfg, "weight_edge_tol", 1e-8 * w_width)
      for (column in limits) {
        x <- lik[[column]][i]
        if (!is.na(x) && !any(abs(w_lower - x) <= w_tol)) {
          limits <- setdiff(limits, column)
          problem(i, sprintf("%s %s is not the lower edge of a model weight bin (the weight grid runs %s-%s by %s)",
                             column, format(x), format(w_start),
                             format(w_start + w_count * w_width), format(w_width)))
        }
      }
    }
    if (comp == "length_composition" && !is.null(grid)) {
      lower <- grid[-length(grid)]
      for (column in limits) {
        x <- lik[[column]][i]
        if (!is.na(x) && !any(abs(lower - x) <= tol)) {
          limits <- setdiff(limits, column)
          problem(i, sprintf("%s %s is not the lower edge of a model length bin (the grid runs %s-%s by %s)",
                             column, format(x), format(grid[1]), format(grid[length(grid)]),
                             format(width)))
        }
      }
    }
    # Also where the model has no bins of the type. NaN is not NA (no limit).
    for (column in limits) {
      x <- lik[[column]][i]
      if (is.nan(x) || (!is.na(x) && (!is.finite(x) || x < 0))) {
        problem(i, sprintf("%s %s; use a number >= 0, or NA for no limit", column, format(x)))
      }
    }
    if (!is.na(lik$min_size[i]) && !is.na(lik$max_size[i]) && lik$min_size[i] > lik$max_size[i]) {
      problem(i, sprintf("min_size %s is above max_size %s", format(lik$min_size[i]),
                         format(lik$max_size[i])))
    }
  }
  # The new engine takes these of each fleet, that of 0.2.0 one value for a component.
  if (new) return(invisible(NULL))
  for (comp in c("length_composition", "weight_composition")) {
    r <- lik[lik$component == comp & lik$use %in% TRUE, , drop = FALSE]
    if (nrow(r) < 2L) next
    # Among the values that are accepted: a wrong one has its own problem.
    accepted <- list(
      distribution = r$distribution %in% c(.opal_likelihood_components[[comp]]$distributions,
                                           names(.opal_reserved_distributions)),
      n_cap = is.na(r$n_cap) | (is.finite(r$n_cap) & r$n_cap > 0),
      add_to_comp = is.finite(r$add_to_comp) & r$add_to_comp >= 0,
      tails = r$tails %in% .opal_likelihood_options$tails)
    differ <- names(accepted)
    what <- differ[vapply(differ, function(col) {
      length(unique(r[[col]][accepted[[col]]])) > 1L
    }, logical(1))]
    if (length(what)) {
      issue("setup_likelihood", sprintf(
        "Likelihood for %s of %s: %s", comp, .opal_enumerate(r$target, quote = TRUE),
        .opal_one_value_text(what)))
    }
  }
}

# What the engine of 0.2.0 says of the columns `what` of `likelihood` that differ between fleets.
.opal_one_value_text <- function(what) {
  sprintf(paste(
    "the engine of opal 0.2.0 takes one value of %s for all fitted fleets of a component, and they",
    "differ. Give them one value, or use the new engine, which takes one for each fleet:",
    "opal_setup(cfg, engine = \"event_walk\")."), .opal_enumerate(what))
}

# The rows of `pt` (default `cfg$parameters`) that are estimated parameters of
# a data component (the dispersions; `parameters` in
# .opal_likelihood_components) of a fleet and partition
# group whose likelihood rows for that component are all use = FALSE: the
# data are left out, so the parameter has a zero likelihood gradient and only
# its prior holds it (the prior's constant term stays in the objective, as for
# any fixed slot; point estimates are unaffected). Rows are keyed by (target,
# group), as partitions will be. A parameter shared by a label (`share`; labels
# are scoped per parameter) stays estimated while any row of the label is.
.opal_setup_unused_dispersion <- function(cfg, pt = cfg$parameters) {
  out <- rep(FALSE, nrow(pt))
  # Nothing to do without an estimated dispersion row (the legacy preset
  # fixes them), which keeps the common case cheap.
  owned <- unlist(lapply(.opal_likelihood_components, `[[`, "parameters"))
  if (!any(pt$parameter %in% owned & pt$estimate %in% TRUE)) {
    return(out)
  }
  lik <- cfg$likelihood
  key <- function(x) paste(x$target, x$group, sep = "\r")
  for (component in names(.opal_likelihood_components)) {
    parameters <- .opal_likelihood_components[[component]]$parameters
    if (is.null(parameters)) next
    r <- lik[lik$component == component, , drop = FALSE]
    off <- setdiff(key(r)[!r$use %in% TRUE], key(r)[r$use %in% TRUE])
    out <- out | (pt$parameter %in% parameters & pt$estimate %in% TRUE & !is.na(pt$target) &
                    key(pt) %in% off)
  }
  if (any(out)) {
    # Labels are scoped per (quantity, parameter): a legacy import numbers the
    # levels of every parameter 1, 2, 3.
    label <- paste(pt$quantity, pt$parameter, pt$share, sep = "\r")
    kept <- unique(label[!out & pt$estimate %in% TRUE & !is.na(pt$share)])
    out <- out & !(!is.na(pt$share) & label %in% kept)
  }
  out
}

# The estimate flag setup, the phase checks, the summary and the adapter act
# on: `estimate`, except for the dispersion rows left out (above). Required
# rows and phases are checked against this flag, not the table's.
.opal_setup_effective_estimate <- function(cfg, pt = cfg$parameters) {
  pt$estimate %in% TRUE & !.opal_setup_unused_dispersion(cfg, pt)
}

# Fleets of `fleets` with catch: positive catch on a calendar step (the catch
# rows placed on model steps by their month and the year start, as the model
# reads them). Only the rows of `fleets` are placed, so asking about the few
# fleets that lack an initial_f row costs little.
.opal_setup_fished_fleets <- function(cfg, fleets = cfg$data$fleets$fleet) {
  catch <- cfg$data$catch
  catch <- catch[catch$fleet %in% fleets & !is.na(catch$value) & catch$value > 0, , drop = FALSE]
  if (!nrow(catch)) return(character())
  cfg$data$catch <- catch
  tryCatch(unique(.opal_catch_steps(cfg)$fleet), error = function(e) {
    # A timing problem the checks report on their own: fall back to the rows.
    unique(catch$fleet)
  })
}

# setup_dispersion_unused: estimated dispersion rows of fleets left out.
.opal_setup_message_dispersion_unused <- function(cfg, issue) {
  rows <- which(.opal_setup_unused_dispersion(cfg))
  if (!length(rows)) return(invisible(NULL))
  pt <- cfg$parameters
  grouped <- pt$group[rows] != .opal_default_group
  items <- sprintf("%s of '%s'%s", pt$parameter[rows], pt$target[rows],
                   ifelse(grouped, sprintf(" in group '%s'", pt$group[rows]), ""))
  one <- length(rows) == 1L
  # The prior's constant stays in the objective while a prior on a row is
  # active: not "none", weight above 0, the prior term used, and not
  # prior_mapped_only (which drops the priors of mapped-off rows).
  prior_row <- cfg$likelihood[cfg$likelihood$component == "prior", , drop = FALSE]
  prior_on <- !isTRUE(.opal_setting(cfg, "prior_mapped_only")) &&
    (!nrow(prior_row) || any(prior_row$use %in% TRUE & prior_row$lambda > 0)) &&
    any(pt$prior[rows] != "none" & pt$prior_lambda[rows] > 0)
  constant <- if (!prior_on) "" else if (one)
    " (its prior still adds a constant to the objective, which does not move the estimates)" else
    " (their priors still add a constant to the objective, which does not move the estimates)"
  what <- sprintf("the compositions of %s%s", if (one) "the fleet" else "the fleets",
                  if (!any(grouped)) "" else if (one) " in that group" else " in those groups")
  .opal_inform("setup_dispersion_unused", if (one) sprintf(
    "Dispersion parameter %s is not estimated: %s are left out (use = FALSE), so the likelihood does not depend on it. It is held at its start value%s; set use = TRUE to estimate it again.",
    items, what, constant) else sprintf(
    "Dispersion parameters %s are not estimated: %s are left out (use = FALSE), so the likelihood does not depend on them. They are held at their start values%s; set use = TRUE to estimate them again.",
    .opal_enumerate(items), what, constant))
}

# setup_parameter_unused: estimated rows of a version in use that its form does not read,
# such as growth_k under cessation growth. They reach the optimizer, which cannot move them.
.opal_setup_message_parameter_unused <- function(cfg, issue) {
  used <- .opal_setup_in_use(cfg)
  pt <- used$parameters
  pt <- pt[pt$estimate %in% TRUE & !is.na(pt$version), , drop = FALSE]
  v <- used$versions
  for (k in seq_len(nrow(v))) {
    entry <- .opal_form(v$quantity[k], v$form[k])
    if (is.null(entry) || !identical(entry$stage, "1a")) next
    reads <- c(setdiff(entry$parameters, entry$optional), entry$own, names(entry$options),
               paste0(v$quantity[k], c("_deviation", "_deviation_sd")))
    unused <- setdiff(pt$parameter[pt$quantity == v$quantity[k] & pt$version == v$version[k]],
                      reads)
    if (!length(unused)) next
    one <- length(unused) == 1L
    .opal_inform("setup_parameter_unused", sprintf(
      "%s of version '%s' %s estimated, but %s form \"%s\" does not use %s: the data say nothing about %s. To fix %s, run %s",
      .opal_enumerate(unused, quote = TRUE), v$version[k], if (one) "is" else "are",
      v$quantity[k], v$form[k], if (one) "it" else "them", if (one) "it" else "them",
      if (one) "it" else "them",
      paste(sprintf("cfg <- parameter_values(cfg, %s, version = %s, estimate = FALSE)",
                    .opal_quote(unused), .opal_quote(v$version[k])), collapse = "; ")))
  }
}

# Composition bins onto the model grid (#241's rule): setup_bins errors and
# the setup_bins_rebinned message. Weight samples map through the
# length-weight rows (version in use) when the configuration has them.
.opal_setup_check_composition_bins <- function(cfg, issue, new, sound_likelihood) {
  comps <- cfg$data$compositions
  if (!nrow(comps) || is.null(.opal_setting(cfg, "length_bin_width"))) return(invisible(NULL))
  lw <- .opal_setup_length_weight(cfg)
  local <- cfg
  if (any(comps$type == "weight") && is.null(lw)) {
    # Without length-weight rows the weight samples cannot be mapped here
    # (a weight version, or the legacy preset's two-stage weight grid, maps
    # them in the adapter); with them, every sample keeps its overlap check
    # against the converted length grid (R10).
    local$data$compositions <- comps[comps$type != "weight", , drop = FALSE]
  }
  if (!nrow(local$data$compositions)) return(invisible(NULL))
  mapping <- .opal_composition_mapping(local, length_weight = lw, problem = issue)
  # NULL after a problem with the bins.
  if (!is.null(mapping) && sound_likelihood) {
    # Which engine pools at `min_size` and `max_size` as opal 0.2.0 did.
    legacy <- !new || identical(.opal_setting(cfg, "preset"), "legacy")
    .opal_setup_message_bins_narrow(cfg, mapping, lw, legacy)
  }
  invisible(NULL)
}

# setup_bins_narrow: observed bins narrower than the model's bins they overlap (the length
# grid; for weight compositions, its bins converted to weight). Both engines share the fish
# predicted in one model bin among them by width. Named: the fleets whose compositions the
# model fits.
.opal_setup_message_bins_narrow <- function(cfg, mapping, lw, legacy) {
  if (!nrow(mapping$bins)) return(invisible(NULL))
  lik <- cfg$likelihood
  items <- character()
  for (type in c("length", "weight")) {
    used <- lik[lik$component == paste0(type, "_composition") & lik$use %in% TRUE &
                  !(lik$lambda %in% 0), , drop = FALSE]
    s <- unique(mapping$samples[mapping$samples$type == type, c("fleet", "mapping")])
    narrow <- vapply(seq_len(nrow(s)), function(k) {
      r <- used[used$target == s$fleet[k], , drop = FALSE]
      nrow(r) > 0L && .opal_setup_bins_are_narrow(
        cfg, type, mapping$bins[mapping$bins$mapping == s$mapping[k], , drop = FALSE], r[1L, ], lw,
        legacy)
    }, logical(1))
    fleets <- sort(unique(s$fleet[narrow]), method = "radix")
    if (length(fleets)) {
      items <- c(items, sprintf("%s compositions of %s", type,
                                .opal_enumerate(fleets, max = 10L, quote = TRUE)))
    }
  }
  if (!length(items)) return(invisible(NULL))
  .opal_inform("setup_bins_narrow", sprintf(
    "Some observed bins of the %s are narrower than the model's bins there (the length grid; for weight, its bins converted to weight). The fish predicted in one model bin are shared among the observed bins by width, so the data cannot resolve the fit within a model bin.",
    paste(items, collapse = " and the ")))
}

# Whether one of a fleet's observed `bins`, as the engine fits them (pooled or cut at
# `min_size` and `max_size`, likelihood row `r`), is narrower than a model bin it covers.
# A model bin covered by no more than the edge tolerance does not count.
.opal_setup_bins_are_narrow <- function(cfg, type, bins, r, lw, legacy) {
  edges <- .opal_grid_edges(cfg)
  model <- if (type == "length") edges else lw[["a"]] * edges^lw[["b"]]
  tol <- .opal_setting(cfg, paste0(type, "_edge_tol"), 1e-8 * min(diff(model)))
  width <- .opal_setting(cfg, "weight_bin_width")
  own <- if (type == "length") model else if (!is.null(width)) {
    .opal_setting(cfg, "weight_bin_start") + (0:.opal_setting(cfg, "weight_bin_count")) * width
  }
  n <- nrow(bins)
  kept <- .opal_engine_kept_bins(type, c(bins$bin_lower, bins$bin_upper[n]), own, tol,
                                 r$min_size, r$max_size, legacy)
  if (kept$none && r$tails == "truncate") return(FALSE)
  lower <- bins$bin_lower[kept$first:kept$last]
  upper <- bins$bin_upper[kept$first:kept$last]
  if (r$tails == "accumulate") {
    # The end bins take the fish beyond them, out to the ends of the grid.
    ends <- range(if (legacy && kept$native) own else model)
    lower[1L] <- min(bins$bin_lower[1L], ends[1L])
    upper[length(upper)] <- max(bins$bin_upper[n], ends[2L])
  }
  widest <- vapply(seq_along(lower), function(i) {
    max(0, diff(model)[model[-1L] > lower[i] + tol & model[-length(model)] < upper[i] - tol])
  }, numeric(1))
  any(upper - lower < widest * (1 - 1e-8))
}

# The length-weight relationship of the population's version, c(a = , b = ),
# or NULL.
.opal_setup_length_weight <- function(cfg) {
  pt <- cfg$parameters
  v <- tryCatch(unique(.opal_version_lookup(cfg, "length_weight", NA_character_)$version),
                error = function(e) character())
  if (length(v) != 1L) return(NULL)
  a <- pt$init[pt$parameter == "length_weight_a" & pt$version %in% v]
  b <- pt$init[pt$parameter == "length_weight_b" & pt$version %in% v]
  if (length(a) != 1L || length(b) != 1L) return(NULL)
  c(a = a, b = b)
}

# Observations in named units differ from the model's units (section 5.12):
# one message listing every conversion.
.opal_setup_message_units <- function(cfg, issue) {
  s <- function(name) .opal_setting(cfg, name)
  mass <- s("mass_units")
  count <- s("count_units")
  length_units <- s("length_units")
  biomass <- .opal_biomass_unit_name(mass, count)
  items <- character()
  fleets <- cfg$data$fleets
  for (f in seq_len(nrow(fleets))) {
    u <- fleets$units[f]
    if (is.na(u) || u %in% c("weight", "numbers")) next
    if (!any(cfg$data$catch$fleet == fleets$fleet[f])) next
    dim <- .opal_unit_dimension(u)
    to <- if (dim == "mass") biomass else count
    factor <- if (dim == "mass") .opal_unit_to_biomass(1, u, mass, count) else
      .opal_unit_convert(1, u, count)
    if (factor != 1) {
      items <- c(items, sprintf("catch of '%s': %s to %s (x %s)", fleets$fleet[f], u, to,
                                format(signif(factor, 6))))
    }
  }
  comps <- cfg$data$compositions
  if (nrow(comps) && !is.null(comps$bin_units)) {
    for (type in c("length", "weight")) {
      to <- if (type == "length") length_units else mass
      d <- comps[comps$type == type & !is.na(comps$bin_units) & comps$bin_units != to, ,
                 drop = FALSE]
      for (u in unique(d$bin_units)) {
        fl <- unique(d$fleet[d$bin_units == u])
        items <- c(items, sprintf("%s bins of %s: %s to %s (x %s)", type,
                                  .opal_enumerate(fl, quote = TRUE), u, to,
                                  format(signif(.opal_unit_convert(1, u, to), 6))))
      }
    }
  }
  if (length(items)) {
    .opal_inform("setup_units_converted", sprintf(
      "Observations converted to the model's units (lengths %s, masses %s, numbers %s, biomass %s): %s.",
      length_units, mass, count, biomass, paste(items, collapse = "; ")))
  }
}

# Composition fleets fitted with the multinomial whose input sample sizes are
# large (median above 1000 fish per sample): the multinomial then weighs them
# heavily (#246's experiment: WCPO bigeye). One message per setup.
.opal_setup_composition_n_limit <- 1000

.opal_setup_message_composition_n <- function(cfg,
                                              samples = .opal_setup_composition_steps(cfg)) {
  if (!nrow(cfg$data$compositions)) return(invisible(NULL))
  lik <- cfg$likelihood
  items <- character()
  for (type in c("length", "weight")) {
    r <- lik[lik$component == paste0(type, "_composition") & lik$use %in% TRUE &
               lik$distribution %in% "multinomial", , drop = FALSE]
    for (f in r$target) {
      d <- samples[samples$type == type & samples$fleet == f, , drop = FALSE]
      if (!nrow(d)) next
      n <- d$count
      # The effective n after n_cap and var_adjust (CONFIG-SPEC 5.9): the
      # weight the multinomial gives the samples.
      cap <- r$n_cap[r$target == f][1]
      adjust <- r$var_adjust[r$target == f][1]
      if (!is.na(cap)) n <- pmin(n, cap)
      if (!is.na(adjust) && adjust > 0) n <- n / adjust
      if (stats::median(n) > .opal_setup_composition_n_limit) {
        items <- c(items, sprintf("'%s' %s (median %s)", f, type,
                                  format(round(stats::median(n)))))
      }
    }
  }
  if (length(items)) {
    .opal_inform("setup_composition_n", sprintf(
      "Compositions fitted with the multinomial have large input sample sizes: %s. The multinomial counts every fish as independent, so these data can dominate the fit; consider weights(distribution = \"dirichlet_multinomial\") (the data then weigh themselves) or n_cap / var_adjust, and check the weights after a fit with opal_data_weights().",
      paste(items, collapse = ", ")))
  }
}

# Phase "phases" ----------------------------------------------------------------------

# Phase numbers whole and contiguous from 1, every estimated element free in
# some phase, both phase forms (A14), and hyperparameters of phased random
# effects (R1, section 5.9).
.opal_setup_check_phases <- function(cfg, issue) {
  pt <- cfg$parameters
  ph <- cfg$phases
  est <- .opal_setup_effective_estimate(cfg)
  given <- !is.na(pt$phase)
  low <- given & pt$phase < 1L
  if (any(low)) {
    i <- which(low)[1]
    issue("setup_phases", sprintf("Phase %d: phases are numbered from 1 (parameter %s).",
                                  pt$phase[i], .opal_setup_row_label(pt, i)))
  }
  if (nrow(ph)) {
    if (any(given)) {
      .opal_inform("setup_phase_table", sprintf(
        "`phases` has rows, so it replaces the phase column of `parameters`: the phase given on %d %s of `parameters` is not used. Empty cfg$phases to use the phase column.",
        sum(given), if (sum(given) == 1L) "row" else "rows"))
    }
    # Rows without a phase number, with one below 1, or without a free flag
    # (C21); the checks below need them valid.
    bad <- FALSE
    for (i in utils::head(which(is.na(ph$phase)), 3L)) {
      issue("setup_phases", sprintf("`phases` row %d has no phase (NA); give its phase number, from 1.", i))
      bad <- TRUE
    }
    for (i in utils::head(which(!is.na(ph$phase) & ph$phase < 1L), 3L)) {
      issue("setup_phases", sprintf("Phase %d: phases are numbered from 1 (`phases` row %d).",
                                    ph$phase[i], i))
      bad <- TRUE
    }
    for (i in utils::head(which(is.na(ph$free)), 3L)) {
      issue("setup_phases", sprintf("`phases` row %d has no `free` flag (NA); use TRUE or FALSE.", i))
      bad <- TRUE
    }
    if (bad) return(invisible(NULL))
    numbers <- sort(unique(ph$phase))
    if (!identical(as.integer(numbers), seq_len(max(numbers)))) {
      issue("setup_phases", sprintf("Phase %d: phases are numbered 1, 2, ... without gaps (`phases` has %s).",
                                    setdiff(seq_len(max(numbers)), numbers)[1],
                                    .opal_enumerate(numbers)))
    }
    free <- .opal_setup_free_phases(cfg)
    last <- ncol(free)
    for (i in which(est)) {
      if (!any(free[i, ])) {
        issue("setup_phases", sprintf(
          "Phase %d: parameter %s is estimated but free in no phase; free it in one, or fix it (estimate = FALSE).",
          last, .opal_setup_row_label(pt, i)))
      } else if (!free[i, last]) {
        # The last phase estimates every estimated element (C8).
        issue("setup_phases", sprintf(
          "Phase %d: parameter %s is estimated but held in the last phase; the last phase frees every estimated element (fix it with estimate = FALSE instead).",
          last, .opal_setup_row_label(pt, i)))
      }
    }
    # Every phase frees at least one element (R11), as opal_obj() requires.
    for (k in which(colSums(free) == 0L)) {
      issue("setup_phases", sprintf(
        "Phase %d: no parameter is free in it; every phase frees at least one element (renumber the phases, or free one here).", k))
    }
    .opal_setup_check_random_hyperparameters(cfg, issue)
    return(invisible(NULL))
  }
  # Phases from the estimated rows (NA = 1), invalid numbers left to the
  # message above (C9).
  starts <- ifelse(is.na(pt$phase), 1L, pt$phase)[est & !low]
  numbers <- sort(unique(starts))
  if (!length(numbers)) numbers <- 1L
  if (!identical(as.integer(numbers), seq_len(max(numbers)))) {
    gap <- setdiff(seq_len(max(numbers)), numbers)[1]
    issue("setup_phases", sprintf(
      "Phase %d: no parameter starts in it, so phases %s skip it; number phases 1, 2, ... without gaps.",
      gap, .opal_enumerate(numbers)))
  }
  if (!any(low)) .opal_setup_check_random_hyperparameters(cfg, issue)
}

# Which phases each parameters row is free in (rows x phases, logical):
# from the `phases` table when it has rows (an element without a row in a
# phase is free in it), else from the cumulative `phase` column. Fixed rows
# are free in none.
.opal_setup_free_phases <- function(cfg) {
  pt <- cfg$parameters
  ph <- cfg$phases
  est <- .opal_setup_effective_estimate(cfg)
  if (nrow(ph)) {
    k <- max(c(1L, ph$phase[!is.na(ph$phase)]))
    free <- matrix(TRUE, nrow(pt), k)
    key <- function(x) paste(x$quantity, x$parameter, x$version, x$target, x$group, x$index,
                             sep = "\r")
    i <- match(key(ph), key(pt))
    ok <- !is.na(i) & !is.na(ph$phase) & ph$phase >= 1L
    free[cbind(i[ok], ph$phase[ok])] <- ph$free[ok] %in% TRUE
  } else {
    first <- ifelse(is.na(pt$phase), 1L, pt$phase)
    k <- max(c(1L, first[est]))
    free <- outer(first, seq_len(k), "<=")
  }
  free[!est, ] <- FALSE
  free
}

# Random effects free before the last phase are penalised fixed effects
# there (section 5.9, R1); their hyperparameters must not be free while
# they are (setup_phases). Both phase forms.
.opal_setup_check_random_hyperparameters <- function(cfg, issue) {
  pt <- cfg$parameters
  free <- .opal_setup_free_phases(cfg)
  last <- ncol(free)
  est <- .opal_setup_effective_estimate(cfg)
  for (q in unique(pt$quantity[pt$random %in% TRUE & est])) {
    re <- which(pt$random %in% TRUE & est & pt$quantity == q)
    starts <- apply(free[re, , drop = FALSE], 1, function(z) if (any(z)) which(z)[1] else last)
    start <- min(starts)
    if (start >= last) next
    hyper <- if (q == "recruitment_deviation") "sigma_r" else paste0(q, "_deviation_sd")
    early <- seq.int(start, last - 1L)
    h <- which(pt$parameter == hyper &
                 apply(free[, early, drop = FALSE], 1, any))
    if (length(h)) {
      k <- early[which(free[h[1], early])[1]]
      issue("setup_phases", sprintf(
        "Phase %d: '%s' is free while the random effects of %s are still fixed effects (from phase %d, integrated out in phase %d); free '%s' in the last phase only.",
        k, hyper, q, start, last, hyper))
    }
  }
}

# Phase "inputs" ----------------------------------------------------------------------

# The 0.2.0 engine inputs. Two warnings of prep_lf_data() and prep_wf_data() are not passed
# on. About misaligned edges when setup has reported those samples (setup_bins_rebinned: the
# adapter rebins them by the same rule). About narrow observed bins always: setup has looked
# at every sample, and says it for the fleets the model fits (setup_bins_narrow).
.opal_setup_inputs <- function(cfg, rebinned = FALSE, on_context = NULL) {
  said <- c("^(LF|WF) scheme [0-9]+ has observed bins narrower than",
            if (rebinned) "^LF scheme .*misaligned edges")
  withCallingHandlers(
    .opal_adapter(cfg, on_context = on_context),
    warning = function(w) {
      if (any(vapply(said, grepl, logical(1), conditionMessage(w)))) {
        invokeRestart("muffleWarning")
      }
    })
}

# Phase "diagnostics": messages after the inputs are built ------------------------------

# The model length grid ends below the largest fish: mean length + 2 SD of
# the oldest age class, from the new engine's inputs by the growth functions
# the model uses, at the start values. The message names the grid's top and
# what becomes of the fish above it (`length_grid_tails`, #304).
.opal_setup_message_grid_short <- function(cfg, engine) {
  bins <- engine$length_bins
  if (is.null(bins)) return(invisible(NULL))
  # The longest of the partitions.
  first <- which(engine$biology$biology == engine$biology$biology[1L])
  top_length <- max(vapply(first, function(row) {
    g <- .opal_engine_growth_at_start(engine, row)
    n <- length(g$mean)
    as.numeric(g$mean[n] + 2 * g$sd[n])
  }, 1))
  top_grid <- bins$lower[1] + nrow(bins) * .opal_setting(cfg, "length_bin_width")
  if (is.finite(top_length) && top_grid < top_length) {
    units <- .opal_setting(cfg, "length_units", "cm")
    longer <- if (engine$options$length_grid_tails == "accumulate") {
      "longer fish are counted in the last length bin, with the values at length of its middle"
    } else {
      "length-at-age is renormalised over the grid (no plus bin)"
    }
    .opal_inform("setup_bins_grid_short", sprintf(
      "The model length grid ends at %s %s, below %s %s (mean length + 2 SD of the oldest age); %s. Extend the grid with opal_config(length_bins = ).",
      format(top_grid), units, format(signif(top_length, 4)), units, longer))
  }
  invisible(NULL)
}

# Age classes with almost no fish on the length bins because they are shorter: under "renormalise"
# the key divides by their share plus 1e-12, so what they get from values at length is too low, and
# 0 from about 8 SDs below the bins on. A class of age 0 often is one.
.opal_setup_message_grid_start <- function(cfg, engine) {
  if (is.null(engine$length_bins) || engine$options$length_grid_tails == "accumulate") {
    return(invisible(NULL))
  }
  # Nothing at length: the start of the bins does not matter.
  v <- engine$versions
  b <- engine$biology
  if (!any(v$basis %in% "length" | (v$quantity == "selectivity_length" & v$form != "none")) &&
        !anyNA(b$weight)) return(invisible(NULL))
  start <- min(engine$length_bins$lower)
  units <- .opal_setting(cfg, "length_units", "cm")
  for (row in which(!duplicated(b[c("growth", "growth_variability")]))) {
    on_bins <- .opal_engine_share_on_bins(b[row, ], engine)
    k <- which(on_bins$share < 1e-9 & on_bins$length < start)
    if (!length(k)) next
    ages <- (engine$options$first_age + k - 1) * .opal_setting(cfg, "dt")
    .opal_inform("setup_bins_grid_start", sprintf(
      "The model length grid starts at %s %s, above all fish of age %s years (mean length %s %s): what they get from values at length, such as weight and selectivity, is too low, down to 0. Start the grid lower with opal_config(length_bins = ).",
      format(start), units, .opal_enumerate(vapply(ages, format, "", digits = 6)),
      .opal_enumerate(vapply(on_bins$length[k], format, "", digits = 3)), units))
  }
}

# A `length_grid_tails` that is not the preset's (ENGINE-SPEC 9.1, #304).
.opal_setup_message_grid_tails <- function(cfg, engine) {
  bins <- engine$length_bins
  tails <- engine$options$length_grid_tails
  preset <- .opal_setting(cfg, "preset")
  of_preset <- .opal_setting_of_preset(cfg, "length_grid_tails")
  if (is.null(bins) || is.null(of_preset) || tails == of_preset) return(invisible(NULL))
  units <- .opal_setting(cfg, "length_units", "cm")
  bottom <- paste(format(min(bins$lower)), units)
  top <- paste(format(max(bins$upper)), units)
  what <- if (tails == "accumulate") {
    sprintf("Fish shorter than %s are counted in the first length bin and fish longer than %s in the last",
            bottom, top)
  } else {
    sprintf("The lengths of each age are cut at %s and %s, the ends of the length grid, and rescaled",
            bottom, top)
  }
  .opal_inform("setup_length_grid_tails", sprintf(
    "%s (length_grid_tails = \"%s\"; the %s preset has \"%s\").", what, tails, preset, of_preset))
}

# Where only some elements of fecundity have a value, the others are the default, the weight
# (.opal_fill_default_fecundity()).
.opal_setup_message_part_default_fecundity <- function(cfg, issue) {
  cfg <- .opal_setup_in_use(cfg)
  default <- .opal_is_default_fecundity(cfg)
  for (version in unique(cfg$parameters$version[default])) {
    rows <- cfg$parameters$parameter == "fecundity" & cfg$parameters$version %in% version
    if (all(default[rows])) next
    .opal_inform("setup_fecundity_part_default", sprintf(
      "Fecundity version '%s' has no value (init NA) at %s %s: the weight of the fish is used there.",
      version, .opal_fecundity_element(cfg, version),
      .opal_enumerate(sort(cfg$parameters$index[rows & default]))))
  }
}

# Fecundity of origin "default" with values, as opal_config() wrote it before #435, that are not
# the weight of the configuration: growth, say, was changed since. Or they were edited in the
# table, which leaves the origin.
.opal_setup_message_old_default_fecundity <- function(cfg, issue) {
  if (.opal_fecundity_state(cfg) != "no longer the weight") return(invisible(NULL))
  origin <- cfg$parameters$origin[.opal_rows_in_use(cfg, "fecundity")[1]]
  at <- "[cfg$parameters$parameter == \"fecundity\"]"
  .opal_inform("setup_fecundity_not_weight", sprintf(
    "Fecundity has values of origin \"%s\" that are not the weight of the fish, so spawning output is not mature biomass: growth or length-weight was changed after opal_config() wrote them, or they were edited in the table. For the weight: cfg <- parameter_values(cfg, \"fecundity\", init = NA). To keep the values without this message: cfg$parameters$origin%s <- \"user\".",
    origin, at))
}

# A model that the 0.2.0 engine cannot run, set up for it.
.opal_setup_message_new_engine_only <- function(cfg, issue) {
  reasons <- .opal_adapter_limits(cfg)
  if (length(reasons)) {
    .opal_inform("setup_new_engine_only", sprintf(
      "opal_setup() accepts this configuration, but the engine of opal 0.2.0 cannot build it: %s. It needs the new engine: opal_setup(cfg, engine = \"event_walk\").",
      paste(reasons, collapse = "; ")))
  }
}

# A catchability version fixed, or shared by several indices, in the unit "centred" (#285,
# #302): what that means, and how to get the other unit.
.opal_setup_message_catchability <- function(cfg, issue) {
  if (.opal_catchability_unit(cfg) != "centred") return(invisible(NULL))
  q <- cfg$parameters[.opal_catchability_rows(cfg), , drop = FALSE]
  if (!nrow(q)) return(invisible(NULL))
  vm <- cfg$version_map[cfg$version_map$quantity == "catchability", , drop = FALSE]
  fixed <- unique(q$version[!(q$estimate %in% TRUE)])
  value <- .opal_catchability_value(vm$version, q)
  users <- tapply(vm$target, value, function(x) length(unique(x)))
  shared <- unique(vm$version[value %in% names(users)[users > 1L]])
  items <- c(if (length(fixed)) sprintf("fixed: %s", .opal_enumerate(fixed, quote = TRUE)),
             if (length(shared)) sprintf("shared by several indices: %s",
                                         .opal_enumerate(shared, quote = TRUE)))
  if (length(items)) {
    .opal_inform("setup_catchability_centred", sprintf(
      "Catchability versions %s: catchability is in the centred unit (catchability_unit = \"centred\"), relative to the mean prediction of each index, so a fixed or shared value says nothing about the size of the stock. For the index over the vulnerable stock: %scfg <- setting(cfg, \"catchability_unit\", \"uncentred\"), with opal_setup(cfg, engine = \"event_walk\").",
      paste(items, collapse = "; "),
      if (length(fixed)) sprintf(
        "estimate the fixed ones first, cfg <- parameter_values(cfg, \"catchability\", version = %s, estimate = TRUE); then ",
        deparse1(fixed)) else ""))
  }
}

# Versions with no observations: a catchability version whose steps have no
# index rows of the indices that use it; a selectivity version whose fleets
# have no catch, index or composition rows in its steps.
.opal_setup_message_versions_without_data <- function(cfg, issue) {
  steps_of <- function(table, target_column, targets) {
    d <- cfg$data[[table]]
    d <- d[d[[target_column]] %in% targets, , drop = FALSE]
    if (!nrow(d)) return(integer())
    p <- .opal_row_timing(d[, c("year", "month", "season"), drop = FALSE], cfg$data$seasons,
                          .opal_setting(cfg, "first_year"), .opal_setting(cfg, "dt"),
                          .opal_setting(cfg, "year_start_month"))
    unique(p$step)
  }
  vm <- cfg$version_map
  out <- character()
  n_step <- nrow(cfg$calendar)
  for (q in c("catchability", "selectivity_length", "selectivity_age")) {
    v <- cfg$versions[cfg$versions$quantity == q & cfg$versions$form != "none", , drop = FALSE]
    for (version in v$version) {
      rows <- vm[vm$quantity == q & vm$version == version, , drop = FALSE]
      if (!nrow(rows)) next
      targets <- unique(rows$target)
      steps <- integer()
      for (t in targets) {
        lk <- tryCatch(.opal_version_lookup(cfg, q, t), error = function(e) NULL)
        if (is.null(lk)) next
        steps <- c(steps, lk$step[lk$version == version])
      }
      data_steps <- if (q == "catchability") steps_of("indices", "index", targets) else
        c(steps_of("catch", "fleet", targets), steps_of("compositions", "fleet", targets),
          steps_of("indices", "fleet", targets))
      if (!length(intersect(steps, data_steps))) {
        out <- c(out, sprintf("%s version '%s'", q, version))
      }
    }
  }
  if (length(out)) {
    .opal_warn("setup_version_no_data", sprintf(
      "%s %s no observations in the steps where %s: only priors and penalties inform %s parameters. Remove the version, or map those steps to another.",
      .opal_capitalise(.opal_enumerate(out, max = 10L)), if (length(out) == 1L) "has" else "have",
      if (length(out) == 1L) "it applies" else "they apply",
      if (length(out) == 1L) "its" else "their"))
  }
}

# Rows at their defaults (origin "default" or "data", #246's rules): one
# message counting them by quantity; print() lists the origins.
.opal_setup_message_defaults <- function(cfg, issue) {
  pt <- cfg$parameters
  # Dispersion rows setup maps off (setup_dispersion_unused) are not estimated.
  est <- .opal_setup_effective_estimate(cfg)
  d <- pt[pt$origin %in% c("default", "data") & est, , drop = FALSE]
  counts <- table(factor(d$quantity, levels = unique(d$quantity)))
  text <- c(
    if (nrow(d)) sprintf(
      "Estimated parameters starting from opal's defaults (origin \"default\" or \"data\"): %s. Change them with parameter_values() and priors(), or by editing cfg$parameters.",
      paste(sprintf("%s %d", names(counts), as.integer(counts)), collapse = ", ")),
    if (.opal_fecundity_state(cfg) == "default") sprintf(
      "Fecundity is %s; its rows in cfg$parameters have no value (init NA).",
      .opal_fecundity_text(cfg)))
  if (length(text)) .opal_inform("setup_defaults", paste(text, collapse = " "))
}
