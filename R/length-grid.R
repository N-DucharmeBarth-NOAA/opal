# The engine's length grid (#357) ----------------------------------------------

# Every model needs `len_lower` and `len_upper` (the probability of length at age is
# computed on them), with or without length compositions; most need `len_mid` too, see
# .opal_uses_len_mid().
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

# Fills the vectors of the length grid that `data` lacks. A complete grid is
# returned as it is, whatever it holds. With both edges given, the midpoints
# are theirs (the grid need not be uniform), and nothing is an error. Otherwise
# the uniform grid is used, and a vector that is given must lie on it.
.opal_fill_length_grid <- function(data) {
  if (!is.list(data)) return(data)  # refused by the object's own validation
  given <- .opal_length_grid_names[!vapply(.opal_length_grid_names, function(name) {
    is.null(data[[name]])
  }, logical(1))]
  absent <- setdiff(.opal_length_grid_names, given)
  if (!length(absent)) return(data)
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
  ticked <- function(x) .opal_enumerate(paste0("`", x, "`"))
  if (!all(ok)) {
    bad <- names(ok)[!ok]
    .opal_abort("data_length_grid", sprintf(
      "The data list has no %s, and %s, from which opal fills the length grid, %s missing or not valid. Give the lower edge of the first length bin (`len_bin_start`), the bin width (`len_bin_width`, positive) and the number of bins (`n_len`); prep_lf_data() writes the same grid from them when it adds length compositions.",
      ticked(absent), ticked(bad), if (length(bad) == 1L) "is" else "are"))
  }
  off <- .opal_length_grid_off(data)
  if (length(off)) {
    .opal_abort("data_length_grid", sprintf(
      "The data list has no %s, and its %s %s not on the uniform grid of `len_bin_start`, `len_bin_width` and `n_len`, so opal cannot fill the length grid. Give all of `len_lower`, `len_upper` and `len_mid`, or none of them (opal or prep_lf_data() then writes them).",
      ticked(absent), ticked(off), if (length(off) == 1L) "is" else "are"))
  }
  data[absent] <- .opal_uniform_length_grid(data)[absent]
  data
}

# Whether opal_model() reads `len_mid`: for the weight at age when no `weight` is given, and
# for a selectivity curve on length when selectivity is not given at age. The model finds
# `weight` and `sel_fa_external` in the data list or in the parameters. `$sel_basis_f` as in
# get_selectivity(), so that both read the same element.
.opal_uses_len_mid <- function(data, parameters = NULL) {
  !"weight" %in% c(names(data), names(parameters)) ||
    (is.null(data[["sel_fa_external"]]) && is.null(parameters[["sel_fa_external"]]) &&
       (is.null(data$sel_basis_f) || any(data$sel_basis_f %in% 1)))
}

# An error when the model reads `len_mid` and .opal_fill_length_grid() could not work it out:
# R would then take a variable of that name from the user's workspace, and the result would be
# wrong without a message (#409).
.opal_require_len_mid <- function(data, parameters = NULL) {
  if (is.list(data) && is.null(data[["len_mid"]]) && .opal_uses_len_mid(data, parameters)) {
    .opal_abort("data_length_grid", paste(
      "The data list has no `len_mid`, and opal cannot work it out, because `len_lower`,",
      "`len_upper` and the number of bins `n_len` do not agree or are not valid. The model",
      "needs it for weight or selectivity at length. Correct them, or give the bin midpoints",
      "`len_mid`. A fit already made with this list has to be made again."))
  }
  invisible(data)
}
