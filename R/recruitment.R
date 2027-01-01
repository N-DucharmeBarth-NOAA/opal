#' Recruitment prior
#'
#' Calculates the prior for the recruitment deviations.
#'
#' @param rdev a \code{vector} of recruitment deviations.
#' @param sigma_r recruitment standard deviation: one value, or one per
#'   deviation.
#' @param fixed an optional \code{list} with the \code{index} and
#'   \code{value} of deviations that the parameter map fixes. It is used only
#'   when RTMB simulates \code{rdev} as a random effect: the fixed deviations
#'   keep these values and the others are drawn. It never changes the prior.
#' @return negative log-prior (scalar).
#' @importFrom RTMB ADoverload dnorm
#' @export
#'
get_recruitment_prior <- function(rdev, sigma_r, fixed = NULL) {
  "[<-" <- ADoverload("[<-")
  if (inherits(rdev, "simref") && length(fixed$index)) {
    # obj$simulate() only: dnorm() draws every element it is given, so the
    # fixed ones are filled first and left out. RTMB's density of a drawn
    # vector is 0, so the simulated prior is 0 as without fixed deviations.
    free <- setdiff(seq_len(length(rdev)), fixed$index)
    drawn <- if (length(free)) rdev[free]
    # do.call(): RTMB's method looks the index up by name, outside this frame.
    do.call(`[<-`, list(rdev, fixed$index, value = fixed$value))
    if (!length(free)) return(0)
    if (length(sigma_r) > 1L) sigma_r <- sigma_r[free]
    return(-sum(dnorm(x = drawn, mean = 0, sd = sigma_r, log = TRUE)))
  }
  -sum(dnorm(x = rdev, mean = 0, sd = sigma_r, log = TRUE))
}

# The random recruitment deviations that the map fixes, by block: index and
# value, or NULL when there are none. The model function cannot see the map
# (#356).
.opal_fixed_deviations <- function(map, parameters, random) {
  blocks <- intersect(c("rdev_y", "init_rdev_a"), random)
  fixed <- lapply(stats::setNames(blocks, blocks), function(name) {
    index <- which(is.na(map[[name]]))
    list(index = index, value = as.numeric(parameters[[name]])[index])
  })
  fixed <- fixed[vapply(fixed, function(x) length(x$index) > 0L, logical(1))]
  if (length(fixed)) fixed
}

#' Calculate recruitment in the engine of opal 0.2.0
#'
#' Internal since [get_recruitment()] is the table of a model (#311). It goes with that engine
#' (#309).
#'
#' Computes recruitment from the Beverton-Holt curve (Beverton and Holt 1957),
#' with log-normal deviations and the bias correction
#' \code{-bias_adj * sigma_r^2 / 2}.
#'
#' @param sbio Spawning biomass.
#' @param rdev Recruitment deviations.
#' @param B0 Unfished biomass.
#' @param alpha,beta Beverton-Holt stock recruitment parameters.
#' @param sigma_r Lognormal SD of recruitment deviations.
#' @param bias_adj Bias adjustment scalar (typically year-specific) applied to
#'   the lognormal correction term.
#' @return Recruitment value (numeric).
#' @references
#'   Beverton, R.J.H. and Holt, S.J. 1957. On the dynamics of exploited fish
#'   populations. Fishery Investigations Series II, 19. Reprinted 1993,
#'   \doi{10.1007/978-94-011-2106-4}
#'
#'   Mace, P.M. and Doonan, I.J. 1988. A generalised bioeconomic simulation model
#'   for fish population dynamics (the steepness form of the curve). New Zealand
#'   Fisheries Assessment Research Document 88/4.
#' @noRd
.opal_v6_recruitment <- function(sbio, rdev, B0, alpha, beta, sigma_r = 0.6, bias_adj = 1.0) {
  "[<-" <- ADoverload("[<-")
  rec <- (alpha * sbio) / (beta + sbio) * exp(rdev - bias_adj * 0.5 * sigma_r^2)
  return(rec)
}

#' Calculate Recruitment Bias Adjustment Ramp
#'
#' @param years Numeric vector of model years.
#' @param do_rec_bias_ramp Logical: `TRUE` applies the ramp, `FALSE` or
#'   `NULL` returns all 1. The integer flag 0 / 1 of earlier versions still
#'   works and warns (`opal_fn_integer_code_deprecated`).
#' @param bias_years Numeric vector of length 4 defining the ramp (ascend
#'   start, plateau start, plateau end, descend end).
#' @param max_bias_adj Numeric scalar for the maximum bias adjustment fraction.
#' @return A numeric vector of length \code{length(years)} containing the bias
#'   adjustment scalars.
#' @details The four-point ramp is that of Stock Synthesis, after Methot and
#'   Taylor (2011).
#' @references Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
#'   variability of estimated recruitments in fishery assessment models. Can.
#'   J. Fish. Aquat. Sci. 68: 1744-1760. \doi{10.1139/f2011-092}
#' @export
get_bias_adj_vector <- function(years, do_rec_bias_ramp, bias_years, max_bias_adj) {
  if (is.numeric(do_rec_bias_ramp) && length(do_rec_bias_ramp) == 1L &&
      do_rec_bias_ramp %in% c(0, 1)) {
    .opal_warn("fn_integer_code_deprecated", sprintf(
      "get_bias_adj_vector(): integer do_rec_bias_ramp codes are deprecated; use %s.",
      if (do_rec_bias_ramp == 0) "FALSE" else "TRUE"))
    do_rec_bias_ramp <- do_rec_bias_ramp == 1
  }
  if (!is.null(do_rec_bias_ramp) &&
      !(is.logical(do_rec_bias_ramp) && length(do_rec_bias_ramp) == 1L &&
        !is.na(do_rec_bias_ramp))) {
    .opal_abort("fn_option", "get_bias_adj_vector(): `do_rec_bias_ramp` must be TRUE or FALSE.")
  }
  if (is.null(do_rec_bias_ramp) || !do_rec_bias_ramp) {
    return(rep(1.0, length(years)))
  }

  bias_adj_y <- rep(0.0, length(years))

  idx_asc <- which(years >= bias_years[1] & years < bias_years[2])
  if (length(idx_asc) > 0) {
    bias_adj_y[idx_asc] <- (years[idx_asc] - bias_years[1]) / (bias_years[2] - bias_years[1])
  }

  idx_full <- which(years >= bias_years[2] & years <= bias_years[3])
  if (length(idx_full) > 0) {
    bias_adj_y[idx_full] <- 1.0
  }

  idx_desc <- which(years > bias_years[3] & years <= bias_years[4])
  if (length(idx_desc) > 0) {
    bias_adj_y[idx_desc] <- 1.0 - ((years[idx_desc] - bias_years[3]) / (bias_years[4] - bias_years[3]))
  }

  bias_adj_y <- bias_adj_y * max_bias_adj

  return(bias_adj_y)
}
