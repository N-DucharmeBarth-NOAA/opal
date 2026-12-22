#' Get bundled model data
#'
#' Loads one of the packaged opal model data objects. This replaces the legacy
#' data-construction helper, which depended on historical raw inputs that are no
#' longer bundled with the package.
#'
#' @param model Character model identifier. Supported values are
#'   \code{"opal_baseline"}, \code{"opakapaka"}, and \code{"wcpo_bet"}.
#'   Aliases \code{"baseline"}, \code{"opaka"}, and \code{"bet"} are also
#'   accepted.
#' @details
#' \code{"opal_baseline"} is the WCPFC SC22 retained bigeye model. Its parameters
#' are the stored estimates, and its refit needs the SC22 bounds, which are not
#' returned here (see \code{\link{opal_baseline_bounds}}). Building it
#' with \code{opal_obj(data, model = "baseline")}, a map or bounds that are not
#' supplied are \code{opal_baseline_map} and \code{opal_baseline_bounds}, also
#' after \code{opal_update()} changes the parameters. For an object built from the
#' lists, set the bounds with \code{opal_update(x, bounds = opal_baseline_bounds)};
#' with random effects, drop the random blocks' entries from the bounds first
#' (for example \code{!names(opal_baseline_bounds$lower) \%in\% random}), or let
#' \code{model = "baseline"} set them.
#'
#' \code{"wcpo_bet"} is the raw MFCL inputs from which the baseline model was
#' made, not a fitted or tuned model. Its data list has catch and CPUE but no
#' compositions: add them from \code{\link{wcpo_bet_lf}} and
#' \code{\link{wcpo_bet_wf}} with \code{\link{prep_lf_data}} and
#' \code{\link{prep_wf_data}}, which also needs the weight bins
#' (\code{wt_bin_start = 1}, \code{wt_bin_width = 1}, \code{n_wt = 200}). The
#' objective is not finite at the bundled \code{log_B0} of 12, because the
#' catches exceed the biomass: set a larger start, for example 15, before
#' \code{\link{opal_build}} or \code{\link{opal_fit}} (see Examples). For a
#' fitted example use \code{"opal_baseline"}.
#'
#' \code{"opakapaka"} is raw inputs too: its lists cannot be built as they are.
#' \code{\link{opaka_quickstart_inputs}} makes the data, parameters and map of
#' the quickstart assessment from them.
#'
#' @param include_parameters Logical; if \code{TRUE}, return a list with both
#'   \code{data} and matching initial \code{parameters}.
#'
#' @return A data list, or a list with elements \code{data} and
#'   \code{parameters} when \code{include_parameters = TRUE}. The
#'   data list of \code{"opal_baseline"} is ready for \code{\link{opal_obj}};
#'   those of \code{"opakapaka"} and \code{"wcpo_bet"} are raw inputs (see
#'   Details).
#' @examplesIf requireNamespace("tidyr", quietly = TRUE)
#' # The raw WCPO bigeye inputs: add the compositions and raise the B0 start.
#' bet <- get_data("wcpo_bet", include_parameters = TRUE)
#' wide <- function(x) {
#'   x <- tidyr::pivot_wider(x, id_cols = c("fishery", "year", "month", "ts"),
#'                           names_from = "bin", values_from = "value",
#'                           values_fill = 0)
#'   x[order(x$fishery, x$ts), ]
#' }
#' data <- prep_lf_data(bet$data, wide(wcpo_bet_lf), lf_keep_fisheries = 8:14)
#' data$wt_bin_start <- 1  # 1 kg weight bins, not part of the raw inputs
#' data$wt_bin_width <- 1
#' data$n_wt <- 200L
#' data <- prep_wf_data(data, wide(wcpo_bet_wf),
#'                      wf_keep_fisheries = c(1:4, 6, 7, 15))
#' bet$parameters$log_B0 <- 15
#' x <- opal_obj(data, bet$parameters)
#' \donttest{
#' x <- opal_build(x)
#' }
#' @export
get_data <- function(model = c("opal_baseline", "opakapaka", "wcpo_bet"),
                     include_parameters = FALSE) {
  if (is.list(model)) {
    stop(
      "`get_data()` now loads bundled model data by name; pass ",
      "`model = \"opal_baseline\"`, `\"opakapaka\"`, or `\"wcpo_bet\"`.",
      call. = FALSE
    )
  }
  if (!is.logical(include_parameters) || length(include_parameters) != 1L) {
    stop("`include_parameters` must be a single logical value.", call. = FALSE)
  }

  model <- .resolve_bundled_model(model = model, fn = "get_data")
  data <- .load_bundled_data(model)

  if (isTRUE(include_parameters)) {
    return(list(data = data, parameters = .load_bundled_parameters(model)))
  }

  data
}

# The names `model` accepts for the bundled parameter sets (case-insensitive,
# "-" read as "_"), each with the model it names. The one source of the
# aliases: opal_read()'s recovery example lists them too (#328).
.opal_bundled_model_aliases <- function() {
  c(opal_baseline = "opal_baseline",
    baseline = "opal_baseline",
    opal = "opal_baseline",
    opakapaka = "opakapaka",
    opaka = "opakapaka",
    wcpo_bet = "wcpo_bet",
    bet = "wcpo_bet")
}

.resolve_bundled_model <- function(model = NULL, data = NULL, fn = NULL) {
  bad_model <- function() .opal_abort("fn_option", paste0(
    if (!is.null(fn)) paste0(fn, "(): "),
    "`model` must be one of: opal_baseline, opakapaka, wcpo_bet."))
  aliases <- .opal_bundled_model_aliases()

  if (!is.null(model)) {
    if (length(model) > 1L) {
      model <- match.arg(model, choices = c("opal_baseline", "opakapaka", "wcpo_bet"))
    }
    if (!is.character(model) || !length(model) || is.na(model[[1L]])) {
      bad_model()
    }
    model <- tolower(gsub("-", "_", as.character(model[[1L]]), fixed = TRUE))
    if (!model %in% names(aliases)) {
      bad_model()
    }
    return(unname(aliases[[model]]))
  }

  if (is.null(data)) {
    return("opal_baseline")
  }
  if (!is.list(data)) {
    stop("`data` must be a model data list when `model` is not supplied.", call. = FALSE)
  }

  if (identical(data, .load_bundled_data("opal_baseline"))) {
    return("opal_baseline")
  }
  if (identical(data, .load_bundled_data("opakapaka"))) {
    return("opakapaka")
  }
  if (identical(data, .load_bundled_data("wcpo_bet"))) {
    return("wcpo_bet")
  }

  n_fishery <- as.integer(data$n_fishery %||% NA_integer_)
  n_year <- as.integer(data$n_year %||% NA_integer_)
  n_len <- as.integer(data$n_len %||% NA_integer_)
  n_age <- as.integer(data$n_age %||% NA_integer_)

  if (identical(c(n_fishery, n_year, n_len, n_age), c(3L, 75L, 17L, 44L))) {
    return("opakapaka")
  }
  if (identical(c(n_fishery, n_year, n_len, n_age), c(15L, 268L, 95L, 40L))) {
    # The two bigeye lists share these dimensions; the number of CPUE indices
    # tells them apart (wcpo_bet has one, opal_baseline four seasonal ones).
    n_index <- as.integer(data$n_index %||% 1L)
    if (identical(n_index, 4L)) return("opal_baseline")
    if (identical(n_index, 1L)) return("wcpo_bet")
  }

  stop(
    "Could not infer the bundled parameter set from `data`; pass `model` ",
    "explicitly.",
    call. = FALSE
  )
}

.load_bundled_data <- function(model) {
  object <- switch(model,
    opal_baseline = "opal_baseline_data",
    opakapaka = "opaka_data",
    wcpo_bet = "wcpo_bet_data"
  )
  env <- new.env(parent = emptyenv())
  utils::data(list = object, package = "opal", envir = env)
  env[[object]]
}

# The bundled model a stored `model` label names, or NA: an object saved by an
# earlier version may carry any label (opal_obj() now validates new ones), and an
# unknown label means "not the bundled baseline" (generic map and bounds).
.opal_stored_model <- function(model) {
  tryCatch(.resolve_bundled_model(model = model), error = function(e) NA_character_)
}

# Whether a parameter list has the layout of opal_baseline_parameters.
.opal_has_baseline_shape <- function(parameters) {
  bundled <- .load_bundled_object("opal_baseline_parameters")
  is.list(parameters) && identical(names(parameters), names(bundled)) &&
    identical(lengths(parameters), lengths(bundled)) &&
    identical(lapply(parameters, dim), lapply(bundled, dim))
}

# Whether a (stored) `model` label and the parameters make the bundled baseline
# model: the label names it and the parameters have its layout.
.opal_baseline_model_p <- function(model, parameters) {
  !is.null(model) && identical(.opal_stored_model(model), "opal_baseline") &&
    .opal_has_baseline_shape(parameters)
}

# A map block as integer codes and levels, whatever its dims; a missing entry
# estimates every element (factor(seq_along(...))).
.opal_canonical_map <- function(map, parameters) {
  blocks <- sort(names(parameters))
  stats::setNames(lapply(blocks, function(name) {
    f <- map[[name]]
    if (is.null(f)) f <- factor(seq_along(parameters[[name]]))
    list(codes = as.integer(f), levels = levels(f))
  }), blocks)
}

# Whether `map` is the bundled map for `parameters` (bundled layout), as a
# configuration: the same estimated parameters and sharing, whatever the order
# of its entries, its dims or the blocks it leaves out as all estimated.
.opal_is_baseline_map <- function(map, parameters) {
  bundled <- .load_bundled_object("opal_baseline_map")
  is.list(map) && all(names(map) %in% names(parameters)) &&
    identical(.opal_canonical_map(map, parameters),
              .opal_canonical_map(bundled, parameters))
}

# The SC22 bounds of the parameter blocks in `par_names` (the names of the
# runtime's object$par: a block made random is absent), in the bounds' order.
.opal_bundled_baseline_bounds <- function(par_names) {
  bounds <- .load_bundled_object("opal_baseline_bounds")
  keep <- names(bounds$lower) %in% par_names
  list(lower = bounds$lower[keep], upper = bounds$upper[keep])
}

# A bundled dataset by object name (opal_baseline_map, opal_baseline_bounds, ...).
.load_bundled_object <- function(object) {
  env <- new.env(parent = emptyenv())
  utils::data(list = object, package = "opal", envir = env)
  env[[object]]
}

.load_bundled_parameters <- function(model) {
  object <- switch(model,
    opal_baseline = "opal_baseline_parameters",
    opakapaka = "opaka_parameters",
    wcpo_bet = "wcpo_bet_parameters"
  )
  env <- new.env(parent = emptyenv())
  utils::data(list = object, package = "opal", envir = env)
  env[[object]]
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}
