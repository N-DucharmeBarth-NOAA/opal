# Converting between opt$par names and array notation (#213) ------------------

# Every array element of the fixed-effect parameters: its parameter, its
# array-notation name and its opt$par-order name (NA where the map fixes it).
# Active elements are ordered by parameter, then by map level, as RTMB orders
# them; a parameter with one active element has no index, as in
# .opal_expand_parameter_names().
.opal_par_elements <- function(x) {
  rows <- lapply(setdiff(names(x$parameters), x$random), function(name) {
    value <- x$parameters[[name]]
    n <- length(value)
    # A zero-length block (e.g. numeric(0)) has no elements.
    if (!n) {
      return(list(elements = data.frame(parameter = character(), array = character(),
                                        opt = character(), stringsAsFactors = FALSE),
                  active = character()))
    }
    level <- if (is.null(x$map[[name]])) factor(seq_len(n)) else factor(x$map[[name]])
    position <- as.integer(level)
    n_active <- nlevels(level)
    opt <- if (n_active == 1L) rep(name, n) else paste0(name, "[", position, "]")
    opt[is.na(position)] <- NA_character_
    dims <- dim(value)
    array <- if (length(dims) > 1L) {
      index <- arrayInd(seq_len(n), dims)
      paste0(name, "[", apply(index, 1L, paste, collapse = ", "), "]")
    } else if (n > 1L) paste0(name, "[", seq_len(n), "]") else name
    list(elements = data.frame(parameter = rep(name, n), array = array, opt = opt,
                               stringsAsFactors = FALSE),
         active = if (n_active == 1L) name else if (n_active > 1L) {
           paste0(name, "[", seq_len(n_active), "]")
         } else character())
  })
  out <- do.call(rbind, lapply(rows, `[[`, "elements"))
  if (!is.null(x$build)) {
    # The active elements in opt$par order: by parameter, then map level.
    active <- unlist(lapply(rows, `[[`, "active"))
    if (!identical(active, x$build$active_names)) {
      stop("The parameter layout could not be matched to the model's.", call. = FALSE)
    }
  }
  out
}

#' Convert between estimated-parameter names and array elements
#'
#' Names in `fit$fit$opt$par` order, as opal prints them (e.g. `par_sel[2]`,
#' the second *estimated* selectivity parameter), and array notation (e.g.
#' `par_sel[1, 2]`, row 1 and column 2 of the `par_sel` matrix) refer to
#' parameters differently. This converts one into the other, using the
#' object's parameters and map.
#' @param x An `opal_obj` whose parameters and map are resolved (run
#'   [opal_build()] first if they are not). It need not be fitted.
#' @param names Character vector of names to convert.
#' @param to `"array"` to convert names in `opt$par` order, such as those in
#'   `fit$fit$opt$par`, the gradient, `kkt_masked` or
#'   [opal_compare()]'s `largest_diff`, into array notation; `"par"` for the
#'   reverse.
#' @return For `to = "array"`, a named list with one character vector per
#'   name: every array element that estimated parameter stands for (several
#'   when the map shares one estimate between elements). For `to = "par"`, a
#'   named character vector of names in `opt$par` order, `NA` for elements
#'   the map fixes.
#' @details
#' In `opt$par` order a parameter's estimated elements are numbered by map
#' level, and a parameter with one estimated element has no index (`log_B0`).
#' Array notation gives `name[row, column]` for a matrix, `name[i]` for a
#' vector and `name` for a scalar; spaces after the commas are optional.
#' Random-effect parameters are not in `opt$par` and are not converted.
#' @family assessment workflow
#' @examples
#' inputs <- opaka_quickstart_inputs()
#' assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
#' opal_par_index(assessment, c("par_sel[2]", "log_B0"))
#' opal_par_index(assessment, c("par_sel[1, 2]", "par_sel[2, 1]"), to = "par")
#' @export
opal_par_index <- function(x, names, to = c("array", "par")) {
  .opal_gate("opal_par_index", list(x))
  validate_opal_obj(x)
  to <- match.arg(to)
  if (is.null(x$parameters) || is.null(x$map)) {
    stop("Resolve the parameters and map with opal_build() first.", call. = FALSE)
  }
  if (!is.character(names) || anyNA(names)) {
    stop("`names` must be a character vector without NA.", call. = FALSE)
  }
  elements <- .opal_par_elements(x)
  base <- sub("\\[.*$", "", names)
  random <- base %in% x$random
  if (any(random)) {
    stop("Random-effect parameters are not in opt$par: ",
         paste(unique(names[random]), collapse = ", "), ".", call. = FALSE)
  }
  if (to == "array") {
    found <- names %in% elements$opt
    if (!all(found)) {
      stop("Not names in opt$par order: ", paste(names[!found], collapse = ", "), ".",
           call. = FALSE)
    }
    return(stats::setNames(lapply(names, function(n) {
      elements$array[!is.na(elements$opt) & elements$opt == n]
    }), names))
  }
  key <- function(v) gsub("[[:space:]]", "", v)
  position <- match(key(names), key(elements$array))
  if (anyNA(position)) {
    stop("Not array elements of the parameters: ",
         paste(names[is.na(position)], collapse = ", "), ".", call. = FALSE)
  }
  stats::setNames(elements$opt[position], names)
}
