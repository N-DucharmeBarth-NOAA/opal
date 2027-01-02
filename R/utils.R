# Tape this product atomically without changing how other products are taped.
# Set opal.atomic_matmul = FALSE to use the caller's existing configuration.
.opal_matmul <- function(a, b) {
  if (!isTRUE(getOption("opal.atomic_matmul", TRUE))) return(a %*% b)
  prev <- RTMB::TapeConfig(list(matmul = "NA"))$matmul
  RTMB::TapeConfig(list(matmul = "atomic"))
  on.exit(RTMB::TapeConfig(list(matmul = prev)), add = TRUE)
  a %*% b
}

#' Resolve a biology vector to age-basis
#'
#' If the vector length matches \code{n_age}, it is returned unchanged
#' (assumed to already be on an age basis).  If the vector length matches
#' \code{n_len} (and \code{n_len != n_age}), it is converted to age using the
#' probability-of-length-at-age matrix: \code{vec_a = t(pla) \%*\% vec_l}.
#' Otherwise an informative error is thrown.
#'
#' **Note:** When \code{n_age == n_len} the vector is always treated as
#' age-basis.  If you need to pass a length-basis vector in that situation you
#' must convert it to age externally before calling the model.
#'
#' @param vec Numeric vector (length \code{n_age} or \code{n_len}).
#'   May be an AD type inside \code{opal_model()}.
#' @param n_age Integer.  Number of age classes.
#' @param n_len Integer.  Number of length bins.
#' @param pla Matrix (\code{n_len} x \code{n_age}).  Probability of length at
#'   age (columns sum to 1), as returned by \code{\link{get_pla}}.
#' @param name Character.  Name of the vector used in warning/error messages.
#' @return Numeric vector of length \code{n_age} on an age basis.
#' @importFrom RTMB ADoverload
#' @export
#'
resolve_bio_vector <- function(vec, n_age, n_len, pla, name = "vector") {
  "c" <- ADoverload("c")
  if (length(vec) == n_age) {
    if (n_age == n_len) {
      warning(sprintf(
        paste0("%s has length %d which matches both n_age and n_len. ",
               "Assuming age-basis. If this is a length-basis vector, ",
               "convert it to age externally before passing to the model."),
        name, length(vec)
      ))
    }
    return(vec)
  } else if (length(vec) == n_len) {
    return(c(t(pla) %*% vec))
  } else {
    stop(sprintf(
      "%s has length %d, which matches neither n_age (%d) nor n_len (%d)",
      name, length(vec), n_age, n_len
    ))
  }
}

#' Return strongly-correlated parameter pairs
#'
#' Computes the parameter correlation matrix from the (inverse) Hessian and
#' returns a data.frame of pairs whose absolute correlation exceeds
#' \code{threshold}.  Pairs are sorted by descending absolute correlation.
#' If no pairs meet the criterion the function returns an informative string
#' instead of a data.frame.
#'
#' @param obj An RTMB AD object from \code{MakeADFun} after optimisation.
#' @param h Optional pre-computed Hessian matrix (square, same dimension as
#'   \code{length(obj$par)}).  When \code{NULL} (default) the Hessian is
#'   obtained via \code{obj$he()} if available, otherwise
#'   \code{\link[stats]{optimHess}}.
#' @param threshold Absolute correlation threshold.  Only pairs with
#'   \code{|cor| > threshold} are returned.  Default \code{0.9}.
#' @param include Which parameters to consider: \code{"core"} (default)
#'   excludes \code{rdev_y} parameters; \code{"all"} includes everything in
#'   \code{obj$par}.
#' @param digits Number of significant digits applied to the correlation
#'   column.  Default \code{3}.  Use \code{NULL} to suppress rounding.
#' @return A data.frame with columns \code{par1}, \code{par2},
#'   \code{correlation} (sorted by descending \code{|correlation|}), or a
#'   character string when no pairs exceed \code{threshold}.
#' @importFrom stats ave cov2cor optimHess
#' @export
#'
get_cor_pairs <- function(obj,
                          h         = NULL,
                          threshold = 0.9,
                          include   = c("core", "all"),
                          digits    = 3) {
  .opal_gate("get_cor_pairs", list(obj))

  include <- match.arg(include)

  # --- Build indexed parameter names ----------------------------------------
  # obj$par gives repeated bare names for vector params (e.g. "rdev_y" x 40).
  # Append a sequential index to any name that appears more than once so that
  # pairs are identifiable (e.g. "rdev_y23"), mirroring names(unlist(parameters))
  # used in opal_estimates().

  raw_names  <- names(obj$par)
  within_grp <- stats::ave(seq_along(raw_names), raw_names, FUN = seq_along)
  dup_names  <- names(which(table(raw_names) > 1L))
  par_names  <- ifelse(raw_names %in% dup_names,
                       paste0(raw_names, as.integer(within_grp)),
                       raw_names)

  # --- Parameter subset selection -------------------------------------------

  keep_idx <- seq_along(par_names)
  if (include == "core") {
    keep_idx <- which(!grepl("^rdev_y", par_names))
  }

  # --- Compute or use supplied Hessian --------------------------------------

  if (!is.null(h)) {
    H <- h
  } else if (!is.null(obj$he)) {
    H <- obj$he()
  } else {
    ParHat <- extract_fixed(obj)
    H      <- stats::optimHess(par = ParHat, fn = obj$fn, gr = obj$gr)
  }

  H_sub    <- H[keep_idx, keep_idx, drop = FALSE]
  par_sub  <- par_names[keep_idx]

  # --- Covariance -> correlation ---------------------------------------------

  cov_mat <- tryCatch(
    solve(H_sub),
    error = function(e) {
      stop(paste0(
        "Hessian is singular and cannot be inverted. ",
        "Run check_estimability() to diagnose non-estimable parameters.",
        .opal_blas_note("the inversion fail")
      ))
    }
  )

  cor_mat <- stats::cov2cor(cov_mat)

  # --- Extract upper-triangle pairs -----------------------------------------

  idx  <- which(upper.tri(cor_mat), arr.ind = TRUE)
  cors <- cor_mat[idx]

  pairs <- data.frame(
    par1        = par_sub[idx[, 1L]],
    par2        = par_sub[idx[, 2L]],
    correlation = cors,
    stringsAsFactors = FALSE
  )

  # --- Filter and sort ------------------------------------------------------

  pairs <- pairs[abs(pairs$correlation) > threshold, , drop = FALSE]

  if (nrow(pairs) == 0L) {
    return(sprintf(
      "No pairs show strong positive or negative correlation relative to %.2f threshold.",
      threshold
    ))
  }

  pairs <- pairs[order(abs(pairs$correlation), decreasing = TRUE), , drop = FALSE]

  if (!is.null(digits)) {
    pairs$correlation <- signif(pairs$correlation, digits = digits)
  }

  rownames(pairs) <- NULL
  pairs
}
