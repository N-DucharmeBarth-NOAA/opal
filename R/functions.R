#' Helper to make closure
#' 
#' @param f a function of the parameters and the data.
#' @param d the data passed to \code{f}.
#' @return a function of the parameters alone.
#' @details Copied from the RTMB introduction vignette
#'   (\url{https://github.com/kaskr/RTMB}, file
#'   \code{RTMB/vignettes/RTMB-introduction.rmd}, RTMB 3.0, commit
#'   \code{6acaffe}; GPL (>= 2)).
#' @export
#' 
cmb <- function(f, d) function(p) f(p, d)

#' Check for identifiability of fixed effects
#'
#' Calculates the matrix of second-derivatives of the marginal likelihood
#' with respect to fixed effects, to see if any linear combinations are not estimable (i.e. cannot be
#' uniquely estimated conditional upon model structure and available data, e.g., resulting
#' in a likelihood ridge and singular, non-invertable Hessian matrix)
#'
#' @param obj The compiled object
#' @param h optional argument containing pre-computed Hessian matrix
#' @return A tagged list of the hessian and the message
#' @details Adapted from \code{check_estimability()} of the TMBhelper package
#'   by James Thorson (\url{https://github.com/kaskr/TMB_contrib_R}, file
#'   \code{TMBhelper/R/check_estimability.R}, version 1.4.0, commit
#'   \code{d275e52}; GPL-3). opal checks the absolute gradient and reports its
#'   maximum, and switches \code{tracemgc} off while it runs.
#' @importFrom stats optimHess
#' @export
#' 
check_estimability <- function(obj, h) {
  .opal_refuse_point(obj)
  old_tracemgc <- obj$env$tracemgc
  obj$env$tracemgc <- FALSE
  on.exit({
    obj$env$tracemgc <- old_tracemgc
  }, add = TRUE)
  ParHat <- extract_fixed(obj) # Extract fixed effects
  if (!length(ParHat)) {
    .opal_abort("estimability_nothing_estimated", paste(
      "check_estimability(): the model has no fixed effect to estimate (every parameter is fixed",
      "or a random effect), so there is nothing to check."))
  }
  # Check for problems
  Gr <- obj$gr(ParHat)
  max_grad <- max(abs(Gr))
  if (max_grad > 0.01) {
    stop("Some gradients are high (max |gradient| = ", signif(max_grad, 4),
         "); improve optimization before checking estimability.")
  }
  # Finite-different hessian
  List <- NULL
  if (missing(h)) {
    List[["Hess"]] <- optimHess(par = ParHat, fn = obj$fn, gr = obj$gr)
  } else {
    List[["Hess"]] <- h
  }
  # Check eigen decomposition
  List[["Eigen"]] <- eigen(List[["Hess"]])
  List[["WhichBad"]] <- which(List[["Eigen"]]$values < sqrt(.Machine$double.eps))
  # Check result
  if (length(List[["WhichBad"]]) == 0) {
    message("All parameters are estimable")
  } else {
    # Check for parameters
    RowMax <- apply(List[["Eigen"]]$vectors[,List[["WhichBad"]], drop = FALSE], MARGIN = 1, FUN = function(vec){max(abs(vec))})
    List[["BadParams"]] <- data.frame("Param" = names(obj$par), "MLE" = ParHat, "Param_check" = ifelse(RowMax > 0.1, "Bad", "OK"))
    print(List[["BadParams"]])
  }
  return(invisible(List))
}

#' Extract fixed effects
#'
#' \code{extract_fixed} extracts the best previous value of fixed effects, in a way that works for both mixed and fixed effect models
#' 
#' @param obj The compiled object
#' @return A vector of fixed-effect estimates
#' @details Copied, with its title and arguments, from \code{extract_fixed()} of
#'   the TMBhelper package by James Thorson
#'   (\url{https://github.com/kaskr/TMB_contrib_R}, file
#'   \code{TMBhelper/R/extract_fixed.R}, version 1.4.0, commit \code{d275e52};
#'   GPL-3). Only the layout differs.
#' 
extract_fixed <- function(obj) {
  if (length(obj$env$random) == 0) {
    Return <- obj$env$last.par.best
  } else {
    Return <- obj$env$last.par.best[-c(obj$env$random)]
  }
  return( Return )
}

#' Positive Constraint Penalty Function
#' 
#' Ensures a value remains above a small threshold using a smooth approximation and penalty.
#' See https://github.com/kaskr/adcomp/issues/7 for discussion.
#'
#' @param x Numeric value to constrain.
#' @param eps Minimum allowable value (default 0.001).
#' @return A list with:
#' \describe{
#'   \item{new}{Transformed value.}
#'   \item{penalty}{Penalty applied if \code{x < eps}.}
#' }
#' @importFrom RTMB ADoverload logspace_add
#' @export
#'
posfun <- function(x, eps = 0.001) {
  "[<-" <- ADoverload("[<-")
  violation <- eps * logspace_add((eps - x) / eps, 0)
  pen <- violation * violation / eps
  out <- list()
  out$new <- eps * logspace_add(x / eps, 0)
  out$penalty <- pen
  return(out)
}
