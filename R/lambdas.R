#' Resolve likelihood-component lambdas
#'
#' Expands the optional `data$lambdas` list to one multiplier per CPUE index or
#' composition fleet. Scalar values are recycled; unspecified components use 1.
#' @details The supported entries are `cpue` (one or `n_index` values), `lf`
#'   and `wf` (one or `n_fishery` values each), and scalar `rec`, `init_rec`,
#'   `prior`, and `penalty` multipliers. `prior_mapped_only` is a logical flag
#'   that removes prior contributions for elements fixed by the parameter map.
#'
#'   `opal_model()` cannot see the parameter map, so `prior_mapped_only` is
#'   applied only when the objective is built from an `opal_obj` (through
#'   [opal_build()], [opal_rtmb()], [opal_fit()] or [opal_mcmc()]). An
#'   objective built directly with `RTMB::MakeADFun(cmb(opal_model, data), ...)`,
#'   or rebuilt from a legacy `opal_fit`, still includes priors on mapped
#'   elements, and `opal_model()` warns that the flag was not applied.
#' @param data A model data list.
#' @return A fully expanded named list of lambda values.
#' @export
get_lambdas <- function(data) {
  cpue_data <- data$cpue_data
  index <- if (is.data.frame(cpue_data) && "index" %in% names(cpue_data)) {
    cpue_data$index
  } else numeric()
  if (isTRUE(data$cpue_switch > 0) && length(index) &&
      (any(!is.finite(index)) || any(index != floor(index)) || any(index < 1L))) {
    # get_cpue_like() would silently drop these rows from the likelihood.
    stop("CPUE indices must be positive integers.", call. = FALSE)
  }
  # As in get_cpue_like(), an index above `n_index` extends the index count.
  valid <- is.finite(index) & index == floor(index) & index >= 1L
  n_index <- max(c(data$n_index, index[valid], 1L))
  n_fishery <- data$n_fishery
  if (is.null(n_fishery)) {
    fisheries <- unlist(data[c("removal_switch_f", "lf_fishery_f", "wf_fishery_f",
                               "lf_fishery", "wf_fishery")], use.names = FALSE)
    n_fishery <- if (length(fisheries)) max(c(length(data$removal_switch_f), fisheries),
      na.rm = TRUE) else 1L
  }
  for (name in c("n_index", "n_fishery")) {
    size <- if (name == "n_index") n_index else n_fishery
    if (!is.numeric(size) || length(size) != 1L || !is.finite(size) ||
        size < 1L || size != floor(size)) {
      stop("`", name, "` must be a positive integer.", call. = FALSE)
    }
  }
  lambdas <- data$lambdas
  if (is.null(lambdas)) lambdas <- list()
  .opal_validate_lambdas(lambdas, n_index, n_fishery)
  defaults <- list(cpue = 1, lf = 1, wf = 1, rec = 1, init_rec = 1,
                   prior = 1, penalty = 1, prior_mapped_only = FALSE)
  result <- defaults
  for (name in names(lambdas)) {
    if (!is.null(lambdas[[name]])) result[[name]] <- lambdas[[name]]
  }
  result$cpue <- rep(result$cpue, length.out = n_index)
  result$lf <- rep(result$lf, length.out = n_fishery)
  result$wf <- rep(result$wf, length.out = n_fishery)
  result
}

.opal_validate_lambdas <- function(lambdas, n_index, n_fishery) {
  if (!is.list(lambdas) || (length(lambdas) &&
      (is.null(names(lambdas)) || anyNA(names(lambdas)) ||
       any(!nzchar(names(lambdas))) || anyDuplicated(names(lambdas))))) {
    stop("`lambdas` must be a named list.", call. = FALSE)
  }
  allowed <- c("cpue", "lf", "wf", "rec", "init_rec", "prior", "penalty",
               "prior_mapped_only")
  unknown <- setdiff(names(lambdas), allowed)
  if (length(unknown)) {
    stop("Unknown lambda name: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  sizes <- c(cpue = n_index, lf = n_fishery, wf = n_fishery,
             rec = 1L, init_rec = 1L, prior = 1L, penalty = 1L)
  for (name in intersect(names(lambdas), names(sizes))) {
    value <- lambdas[[name]]
    if (is.null(value)) next
    if (!is.numeric(value) || !length(value) || any(!is.finite(value)) ||
        any(value < 0) || !length(value) %in% c(1L, sizes[[name]])) {
      stop("Lambda `", name, "` must be finite, non-negative, and have length one or ",
           sizes[[name]], ".", call. = FALSE)
    }
  }
  if ("prior_mapped_only" %in% names(lambdas)) {
    value <- lambdas$prior_mapped_only
    if (!is.null(value) &&
        (!is.logical(value) || length(value) != 1L || is.na(value))) {
      stop("Lambda `prior_mapped_only` must be TRUE or FALSE.", call. = FALSE)
    }
  }
  invisible(lambdas)
}

.opal_weight_likelihood <- function(lp, lambda) {
  if (!length(lp)) return(lp)
  if (length(lambda) == 1L) {
    weights <- rep(lambda, length(lp))
  } else if (length(lambda) == length(lp)) {
    weights <- lambda
  } else {
    # A mismatch means the observation order changed; never drop a lambda silently.
    stop("Lambda length (", length(lambda), ") does not match the number of ",
         "likelihood terms (", length(lp), ").", call. = FALSE)
  }
  if (all(weights == 1)) return(lp)
  if (all(weights == 0)) return(rep(0, length(lp)))
  "[<-" <- RTMB::ADoverload("[<-")
  out <- lp
  zero <- which(weights == 0)
  if (length(zero)) out[zero] <- 0
  scaled <- which(weights != 0 & weights != 1)
  if (length(scaled)) out[scaled] <- weights[scaled] * lp[scaled]
  out
}

.opal_resolve_prior_lambdas <- function(priors, map, parameters) {
  for (i in seq_along(priors)) {
    idx <- priors[[i]]$index
    name <- names(parameters)[idx]
    mapped <- map[[name]]
    if (is.null(mapped)) next
    active <- !is.na(as.vector(mapped))
    lambda <- priors[[i]]$lambda
    if (is.null(lambda)) lambda <- rep(1, length(active))
    priors[[i]]$lambda <- rep(lambda, length.out = length(active)) * active
  }
  # opal_model() warns when prior_mapped_only is set without this marker.
  attr(priors, "opal_mapped_only_resolved") <- TRUE
  priors
}

# The lines that add the rows of a bias adjustment, at 1, to a configuration without them.
# recruitment() makes its rows only together with new deviations, so they are copied from those.
.opal_bias_rows_recipe <- function(parameter) {
  c(if (parameter == "initial_bias_adjustment") c(
      "  rows <- initial_state(cfg, deviations = TRUE)$parameters",
      "  rows <- transform(rows[rows$parameter == \"initial_bias_adjustment\", ], init = 1)")
    else c(
      "  rows <- cfg$parameters[cfg$parameters$parameter == \"recruitment_deviation\", ]",
      "  rows <- transform(rows, parameter = \"recruitment_bias_adjustment\", init = 1,",
      "    estimate = FALSE, random = FALSE, share = NA, phase = NA, prior = \"none\")"),
    "  cfg$parameters <- rbind(cfg$parameters, rows)")
}

# opal_check()'s note on an absent init_bias_adj_a (#358): the model then
# uses 0, whereas an absent bias_adj_y means 1. Says nothing when the map
# fixes every initial deviation. For a model built from a configuration it
# gives the commands: the note fires when `parameters` has no
# initial_bias_adjustment rows, which parameter_values() cannot add, and
# initial_state() alone would fix the deviations at 0.
.opal_inform_init_bias_adj <- function(x) {
  v7 <- .opal_is_v7(x)
  absent <- .opal_informing(if (v7) {
    # Random ones have the adjustment that they need without a row (R35).
    !"init_rdev_a" %in% x$random && any(.opal_bias_estimated(x, "init_rdev_a")) &&
      !any(x[["config"]]$parameters$parameter == "initial_bias_adjustment")
  } else {
    level <- x$map[["init_rdev_a"]]
    !is.null(x$parameters[["init_rdev_a"]]) && (is.null(level) || !all(is.na(level))) &&
      is.null(.opal_data_of(x)[["init_bias_adj_a"]])
  })
  if (isTRUE(absent)) {
    text <- paste(c(
      if (v7) {
        paste("Initial deviations (init_rdev_a) are estimated but the configuration has no",
              "initial_bias_adjustment, so 0 applies.")
      } else {
        paste("Initial deviations (init_rdev_a) are estimated but the data have no",
              "init_bias_adj_a, so 0 applies (an absent bias_adj_y means 1).")
      },
      "Zero is",
      "about right for a penalised fit, whose initial ages are poorly",
      "informed; random-effect and MCMC fits need 1, or 1/m for a deviation",
      "that m ages share.",
      if (!v7) "Supply init_bias_adj_a, one value per age class, to set it."), collapse = " ")
    if (!is.null(x$configuration$setup)) {
      text <- paste(c(text,
        paste("In a configuration `cfg`, add its rows (initial_bias_adjustment, at 1);",
              "the deviations keep theirs:"),
        .opal_bias_rows_recipe("initial_bias_adjustment"),
        "For values other than 1, with `values` one per age class:",
        "  cfg <- parameter_values(cfg, \"initial_bias_adjustment\", init = values)",
        "Then run opal_setup() and opal_obj() again."), collapse = "\n")
    }
    .opal_inform("init_bias_adj_default", text)
  }
  invisible(x)
}

# Data passed to MakeADFun by the staged workflow, with prior_mapped_only
# applied. The model function cannot see the map, so this is resolved here.
# Priors already resolved (opal_profile() resolves them against the fitted
# model's map) are kept, so a later map cannot drop further contributions.
.opal_runtime_data <- function(data, map, parameters) {
  data <- .opal_require_len_mid(.opal_fill_length_grid(data), parameters)
  if (isTRUE(get_lambdas(data)$prior_mapped_only) && length(data$priors) &&
      !isTRUE(attr(data$priors, "opal_mapped_only_resolved"))) {
    data$priors <- .opal_resolve_prior_lambdas(data$priors, map, parameters)
  }
  data
}

# TRUE when prior_mapped_only would remove a prior contribution, that is when
# a prior covers at least one element fixed by the map.
.opal_prior_mapped_only_changes <- function(data, map, parameters) {
  if (!isTRUE(get_lambdas(data)$prior_mapped_only) || !length(data$priors)) {
    return(FALSE)
  }
  resolved <- .opal_resolve_prior_lambdas(data$priors, map, parameters)
  any(vapply(seq_along(resolved), function(i) {
    after <- resolved[[i]]$lambda
    if (is.null(after)) return(FALSE)
    before <- data$priors[[i]]$lambda
    if (is.null(before)) before <- 1
    any(rep(before, length.out = length(after)) != after)
  }, logical(1)))
}

# Whether a weight (lambda) other than 1 changes the posterior of `x`, an object of 0.2.0's engine.
# The prior of an element that is not estimated is a constant, whatever its weight: a fleet
# without compositions has such a prior on its dispersion, with weight 0 (#410).
.opal_lambda_tempered <- function(x) {
  data <- .opal_data_of(x)
  lambdas <- get_lambdas(data)
  numeric_lambdas <- lambdas[setdiff(names(lambdas), "prior_mapped_only")]
  if (any(unlist(numeric_lambdas) != 1)) return(TRUE)
  any(vapply(data$priors %||% list(), function(p) {
    name <- names(x$parameters)[p$index]
    map <- x$map[[name]]
    free <- if (is.null(map)) rep(TRUE, length(x$parameters[[name]])) else !is.na(map)
    any(rep_len(p$lambda %||% 1, length(free))[free] != 1)
  }, logical(1)))
}

# What of an object of the new engine has such a weight, for a text. Only what acts counts:
# observations in the model, and priors and densities of what is estimated.
.opal_tempered_terms <- function(x) {
  inputs <- x[["engine_inputs"]]
  o <- inputs$options
  free <- function(name, position = seq_along(x$parameters[[name]])) {
    map <- x$map[[name]]
    if (is.null(map)) rep(TRUE, length(position)) else !is.na(map[position])
  }
  deviations <- function(name) {
    length(x$parameters[[name]]) && any(free(name), free("log_sigma_r"))
  }
  index <- inputs$index_records
  comp <- inputs$composition_records
  priors <- inputs$priors
  acts <- priors$use & unlist(Map(free, priors$parameter, priors$position))
  tempered <- acts & o$lambda_prior * priors$lambda != 1
  labels <- .opal_fit_elements(x, .opal_names_context_v7(x))
  element <- .opal_key(labels$block, stats::ave(seq_along(labels$block), labels$block,
                                               FUN = seq_along))
  prior <- labels$label[match(.opal_key(priors$parameter, priors$position), element)]
  c(sprintf("index '%s'", index$index[index$lambda != 1]),
    sprintf("%s compositions of fleet '%s'", comp$type, comp$fleet)[comp$lambda != 1],
    if (o$lambda_recruitment != 1 && deviations("rdev_est")) "the recruitment deviations",
    if (o$lambda_initial_recruitment != 1 && deviations("init_rdev_a")) "the initial deviations",
    if (o$lambda_penalty != 1) "the penalty on catch that cannot be taken",
    sprintf("the prior of %s", prior[tempered]))
}

.opal_warn_tempered <- function(x) {
  v7 <- .opal_is_v7(x)
  terms <- if (v7) .opal_tempered_terms(x)
  if (if (v7) length(terms) else .opal_lambda_tempered(x)) {
    .opal_warn("mcmc_tempered", paste0(
      "Likelihood/prior lambdas other than 1 temper the posterior",
      if (v7) paste0(": those of ", .opal_enumerate(terms)), "."))
  }
  invisible(NULL)
}

# Warns of estimates that only data with a lambda of 0 use. An element of a parameter that several
# indices or fleets share, by its map or as the only one, is informed by any of them that is fitted.
.opal_warn_lambda_identifiability <- function(data, parameters, map) {
  lambdas <- get_lambdas(data)
  fitted_index <- if (isTRUE(data$cpue_switch > 0) && isTRUE(nrow(data$cpue_data) > 0)) {
    data$cpue_data[["index"]] %||% 1L
  }
  # The multinomial (a switch of 1) has no dispersion.
  fitted_fleet <- function(p) {
    if (!isTRUE(data[[paste0(p, "_switch")]] %in% 2:3)) return(NULL)
    tryCatch(.opal_composition_samples(data, p)$fleet, error = function(e) NULL)
  }
  # Which indices or fleets have a lambda of 0 and an estimate of `name` that nothing fitted uses.
  open <- function(name, lambda, fitted) {
    i <- seq_along(lambda)
    n <- length(parameters[[name]])
    if (!n || all(lambda != 0)) return(integer())
    level <- map[[name]] %||% seq_len(n)
    level <- as.character(as.vector(level))[if (n == 1L) rep(1L, length(i)) else i]
    i[lambda == 0 & !is.na(level) & !(level %in% level[lambda != 0 & i %in% fitted])]
  }
  found <- list(log_cpue_q = open("log_cpue_q", lambdas$cpue, fitted_index),
                log_cpue_tau = open("log_cpue_tau", lambdas$cpue, fitted_index),
                log_lf_tau = open("log_lf_tau", lambdas$lf, fitted_fleet("lf")),
                log_wf_tau = open("log_wf_tau", lambdas$wf, fitted_fleet("wf")))
  label <- function(text, i) if (length(i)) paste(text, i)
  issues <- as.character(c(
    label("CPUE index", sort(unique(c(found$log_cpue_q, found$log_cpue_tau)))),
    label("LF fleet", found$log_lf_tau), label("WF fleet", found$log_wf_tau)))
  if (length(issues)) {
    first <- names(found)[lengths(found) > 0L][1L]
    warning("Zero likelihood lambdas may leave estimated parameters unidentified (",
            paste(issues, collapse = ", "),
            "); map the corresponding parameters off. In a configuration: ",
            "cfg <- parameter_values(cfg, \"",
            .opal_parameter_spec$parameter[match(first, .opal_parameter_spec$engine)],
            "\", estimate = FALSE), with `version` or `target` for one index or fleet only.",
            call. = FALSE)
  }
  invisible(issues)
}

# The same for an object of either engine. The new engine's tables name the parameter that each
# observation uses, so one that another index or fleet with a weight shares is not listed.
.opal_warn_unidentified <- function(x) {
  if (!.opal_is_v7(x)) {
    return(.opal_warn_lambda_identifiability(.opal_data_of(x), x$parameters, x$map))
  }
  uses <- rbind(.opal_weighted_uses(x[["engine_inputs"]]), .opal_uses_without_records(x))
  # The estimate that each use reads: elements that share a level of the map are one. NA: fixed.
  level <- vapply(seq_len(nrow(uses)), function(i) {
    level <- x$map[[uses$parameter[i]]]
    position <- uses$position[i]
    as.character(if (is.null(level)) position else as.vector(level)[position])
  }, "")
  estimate <- .opal_key(uses$parameter, level)
  free <- !is.na(level) & !(estimate %in% estimate[uses$lambda != 0])
  issues <- unique(uses$label[free])
  if (length(issues)) {
    warning("Zero likelihood lambdas may leave estimated parameters unidentified (",
            paste(issues, collapse = ", "), "); fix the corresponding parameters in the ",
            "configuration: ", .opal_fix_calls(x, uses[free, ]), ".", call. = FALSE)
  }
  invisible(issues)
}

# The calls that fix the elements of `uses` in the configuration of `x`, five at most. One call
# fixes every row that shares a value, also those of an index or a fleet that is not used:
# opal_setup() refuses a value that is fixed in some of its rows only.
.opal_fix_calls <- function(x, uses) {
  rows <- .opal_engine_parameter_rows(x[["config"]], x[["engine_inputs"]]$versions)
  row <- rows$row[match(.opal_key(uses$parameter, uses$position),
                        .opal_key(rows$name, rows$position))]
  p <- x[["config"]]$parameters
  given <- function(name, value) {
    value <- unique(value[!is.na(value)])
    if (!length(value)) return("")
    value <- paste0("\"", value, "\"", collapse = ", ")
    sprintf(if (grepl(",", value, fixed = TRUE)) ", %s = c(%s)" else ", %s = %s", name, value)
  }
  calls <- unique(vapply(row, function(i) {
    same <- p$quantity == p$quantity[i] & p$parameter == p$parameter[i] & p$share %in% p$share[i]
    if (is.na(p$share[i])) same <- i
    sprintf("cfg <- parameter_values(cfg, \"%s\"%s%s, estimate = FALSE)", p$parameter[i],
            given("version", p$version[same]), given("target", p$target[same]))
  }, ""))
  more <- length(calls) - 5L
  paste0(paste(utils::head(calls, 5L), collapse = "; "),
         if (more > 0L) sprintf("; and %d more", more))
}

# One row for each catchability, additional SD and dispersion that an observation uses: the
# element of the parameter, the weight (lambda) of the observation, and what it belongs to.
.opal_weighted_uses <- function(inputs) {
  index <- inputs$index_records
  comp <- inputs$composition_records
  values <- inputs$version_values
  q <- match(index$catchability, values$version)
  name <- c(length = "log_lf_tau", weight = "log_wf_tau")
  uses <- data.frame(
    parameter = c(values$parameter[q], rep("log_cpue_tau", nrow(index)), name[comp$type]),
    position = c(values$position[q], index$extra_sd, comp$dispersion),
    lambda = c(index$lambda, index$lambda, comp$lambda),
    label = c(rep(sprintf("index '%s'", index$index), 2L),
              sprintf("%s compositions of fleet '%s'", comp$type, comp$fleet)))
  uses[!is.na(uses$position), , drop = FALSE]
}

# The same for the indices, with each of their versions of catchability, and the fleets with a
# weight of 0 that have no observation in the model's years, so no record. The multinomial has no
# dispersion.
.opal_uses_without_records <- function(x) {
  inputs <- x[["engine_inputs"]]
  lik <- x[["config"]]$likelihood
  lik <- lik[lik$use & lik$lambda == 0, , drop = FALSE]
  rows <- .opal_engine_parameter_rows(x[["config"]], inputs$versions)
  use <- function(row, label) {
    n <- length(row)
    data.frame(parameter = rows$name[row], position = rows$position[row], lambda = rep(0, n),
               label = rep(label, n))
  }
  of_index <- function(index) {
    records <- inputs$index_records[inputs$index_records$index == index, ]
    v <- inputs$version_index
    v <- setdiff(v$version[v$quantity == "catchability" & v$target %in% index],
                 records$catchability)
    use(which(rows$parameter == "catchability" & rows$version_row %in% v |
                rows$parameter == "index_extra_sd" & rows$target %in% index & !nrow(records)),
        sprintf("index '%s'", index))
  }
  of_fleet <- function(fleet, type) {
    use(which(rows$parameter == paste0(type, "_comp_theta") & rows$target %in% fleet),
        sprintf("%s compositions of fleet '%s'", type, fleet))
  }
  without <- function(type) {
    k <- lik$component == paste0(type, "_composition") & lik$distribution != "multinomial"
    records <- inputs$composition_records
    lapply(setdiff(lik$target[k], records$fleet[records$type == type]), of_fleet, type)
  }
  do.call(rbind, c(lapply(lik$target[lik$component == "index"], of_index),
                   without("length"), without("weight")))
}

#' Set a prior lambda
#'
#' Sets the contribution weight for all elements of a prior block or for one
#' selected element. For an `opal_obj`, the updated object is returned through
#' [opal_update()] so dependent results are invalidated.
#' @param x An `opal_obj` or a named priors list.
#' @param parameter Name of the parameter block.
#' @param value Non-negative finite lambda value(s).
#' @param element Optional one-based element index within the block, in
#'   column-major order for matrices. The block length must be known: from
#'   resolved parameters on an `opal_obj`, or from a vector `par1`, `par2`,
#'   or `lambda`.
#' @return The updated `opal_obj` or priors list.
#' @export
opal_set_prior_lambda <- function(x, parameter, value, element = NULL) {
  .opal_gate("opal_set_prior_lambda", list(x))
  object <- inherits(x, "opal_obj")
  priors <- if (object) .opal_data_of(x)$priors else x
  if (!is.list(priors) || is.null(names(priors)) || !parameter %in% names(priors)) {
    stop("No prior is defined for `", parameter, "`.", call. = FALSE)
  }
  if (!is.numeric(value) || !length(value) || any(!is.finite(value)) || any(value < 0)) {
    stop("`value` must be finite and non-negative.", call. = FALSE)
  }
  prior <- priors[[parameter]]
  known_length <- max(length(prior$par1), length(prior$par2),
                      length(prior$lambda), 1L)
  parameter_value <- if (object) x$parameters[[parameter]] else NULL
  parameter_length_known <- length(parameter_value) > 0L
  block_length <- if (length(parameter_value)) length(parameter_value) else known_length
  if (is.null(element)) {
    if (!length(value) %in% c(1L, block_length) &&
        (parameter_length_known || known_length > 1L)) {
      stop("`value` must have length one or the prior block length.", call. = FALSE)
    }
    prior$lambda <- value
  } else {
    if (!is.numeric(element) || length(element) != 1L || !is.finite(element) ||
        element != floor(element) || element < 1L || length(value) != 1L) {
      stop("`element` must select one prior element and `value` must be scalar.", call. = FALSE)
    }
    if (!parameter_length_known && known_length == 1L) {
      # A scalar prior says nothing about the block length, so a guessed
      # length would only fail later, in .opal_validate_priors().
      stop("The length of `", parameter, "` is unknown, so `element` cannot be ",
           "checked. Resolve the parameters first (for example with opal_build()), ",
           "or set the whole block with `element = NULL`.", call. = FALSE)
    }
    if (element > block_length) {
      stop("`element` is ", element, ", but `", parameter, "` has ", block_length,
           " element", if (block_length == 1L) "" else "s", ".", call. = FALSE)
    }
    lambda <- if (is.null(prior$lambda)) rep(1, block_length) else
      rep(prior$lambda, length.out = block_length)
    lambda[element] <- value
    prior$lambda <- lambda
  }
  priors[[parameter]] <- prior
  if (object) opal_update(x, priors = priors) else priors
}
