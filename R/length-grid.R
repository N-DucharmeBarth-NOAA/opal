# The engine's length grid (#357) ----------------------------------------------

# Every model needs `len_lower`, `len_upper` and `len_mid` (the probability of
# length at age is computed on them), with or without length compositions.
# prep_lf_data() writes them; a list without them gets them here.

.opal_length_grid_names <- c("len_lower", "len_upper", "len_mid")

# The uniform grid of `len_bin_start`, `len_bin_width` and `n_len`: the three
# vectors, named as in the data list.
.opal_uniform_length_grid <- function(data) {
  lower <- data$len_bin_start + (seq_len(data$n_len) - 1) * data$len_bin_width
  list(len_lower = lower, len_upper = lower + data$len_bin_width,
       len_mid = lower + data$len_bin_width / 2)
}

# Whether each of the grid's three fields can define it (named logical).
.opal_length_grid_fields <- function(data) {
  number <- function(name) {
    value <- data[[name]]
    is.numeric(value) && length(value) == 1L && is.finite(value)
  }
  c(len_bin_start = number("len_bin_start"),
    len_bin_width = number("len_bin_width") && data[["len_bin_width"]] > 0,
    n_len = number("n_len") && data[["n_len"]] >= 1 &&
      data[["n_len"]] == floor(data[["n_len"]]))
}

# The names of the given vectors that are not the uniform grid of the three
# fields, which must be valid.
.opal_length_grid_off <- function(data) {
  grid <- .opal_uniform_length_grid(data)
  .opal_length_grid_names[vapply(.opal_length_grid_names, function(name) {
    value <- data[[name]]
    !is.null(value) &&
      !(is.numeric(value) && length(value) == length(grid[[name]]) &&
          isTRUE(all.equal(as.numeric(value), grid[[name]], tolerance = 1e-8)))
  }, logical(1))]
}

# Whether the engine finds the `absent` vectors it cannot do without in the
# user's workspace: the edges, or `len_mid` when only that is absent. The engine
# reads a vector missing from the data list from a variable of that name, if
# there is one, so models of 0.2.3 and earlier may have been built that way.
.opal_length_grid_workspace <- function(absent) {
  edges <- setdiff(absent, "len_mid")
  all(vapply(if (length(edges)) edges else absent, function(name) {
    exists(name, envir = globalenv()) && is.numeric(get(name, envir = globalenv()))
  }, logical(1)))
}

# Fills the vectors of the length grid that `data` lacks. A complete grid is
# returned as it is, whatever it holds. With both edges given, the midpoints
# are theirs (the grid need not be uniform), and nothing is an error. Otherwise
# the uniform grid is used, and a vector that is given must lie on it.
#
# Nothing that 0.2.3 accepted is refused or gets other lengths:
# * a list that defines no grid is left as it is, and is an error only when the
#   model is built (`build = TRUE`), which failed before too;
# * a list whose missing vectors are in the workspace is left as it is, with a
#   warning when the model is built.
.opal_fill_length_grid <- function(data, build = FALSE) {
  if (!is.list(data)) return(data)  # refused by the object's own validation
  given <- .opal_length_grid_names[!vapply(.opal_length_grid_names, function(name) {
    is.null(data[[name]])
  }, logical(1))]
  absent <- setdiff(.opal_length_grid_names, given)
  if (!length(absent)) return(data)
  ticked <- function(x) .opal_enumerate(paste0("`", x, "`"))
  if (.opal_length_grid_workspace(absent)) {
    if (build && !identical(absent, "len_mid")) {
      it <- if (length(absent) == 1L) "it" else "them"
      .opal_warn("data_length_grid_workspace", sprintf(
        "The data list has no %s, so the model reads %s from your workspace, and its results depend on what is there. Put %s in the data list, or remove %s from the workspace so that opal fills the length grid.",
        ticked(absent), it, it, it))
    }
    return(data)
  }
  ok <- .opal_length_grid_fields(data)
  if (identical(absent, "len_mid")) {
    # Edges that do not agree with each other or with `n_len`, or an `n_len`
    # that is not a number of bins, give no midpoints.
    # The engine can still run on such a list (weight and selectivity at age),
    # so it is left as it is, not refused.
    lower <- data[["len_lower"]]
    upper <- data[["len_upper"]]
    n <- length(lower)
    if (is.numeric(lower) && is.numeric(upper) && length(upper) == n &&
        (is.null(data[["n_len"]]) || (ok[["n_len"]] && data[["n_len"]] == n))) {
      data$len_mid <- (lower + upper) / 2
    }
    return(data)
  }
  if (!all(ok)) {
    if (!build) return(data)
    bad <- names(ok)[!ok]
    .opal_abort("data_length_grid", sprintf(
      "The data list has no %s, and %s, from which opal fills the length grid, %s missing or not valid. Give the lower edge of the first length bin (`len_bin_start`), the bin width (`len_bin_width`, positive) and the number of bins (`n_len`); prep_lf_data() writes the same grid from them when it adds length compositions.",
      ticked(absent), ticked(bad), if (length(bad) == 1L) "is" else "are"))
  }
  off <- .opal_length_grid_off(data)
  if (length(off)) {
    if (!build) return(data)
    .opal_abort("data_length_grid", sprintf(
      "The data list has no %s, and its %s %s not on the uniform grid of `len_bin_start`, `len_bin_width` and `n_len`, so opal cannot fill the length grid. Give all of `len_lower`, `len_upper` and `len_mid`, or none of them (opal or prep_lf_data() then writes them).",
      ticked(absent), ticked(off), if (length(off) == 1L) "is" else "are"))
  }
  data[absent] <- .opal_uniform_length_grid(data)[absent]
  data
}
