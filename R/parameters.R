#' Get bundled initial parameter values
#'
#' Loads the packaged initial parameter list that matches one of the bundled
#' opal model data sets.
#'
#' @param data Optional model data list used to infer the bundled parameter set.
#' @param model Optional character model identifier. Supported values are
#'   \code{"opal_baseline"}, \code{"opakapaka"}, and \code{"wcpo_bet"}.
#'   Aliases \code{"baseline"}, \code{"opaka"}, and \code{"bet"} are also
#'   accepted. Supplying \code{model} is preferred when \code{data} has been
#'   modified after loading.
#' @details If \code{data$k_mult_ages} is supplied, adds \code{log_k_mult}
#'   initialized to zero (unit K multipliers).
#'
#'   Parameters for the alternative growth curves (see \code{\link{get_growth}})
#'   are added only when \code{data$growth_model} selects them:
#'   \itemize{
#'     \item \code{growth_model = "richards"} adds \code{richards_b = 1},
#'       which gives the VB curve.
#'     \item \code{growth_model = "cessation"} adds \code{log_L0}
#'       (initialized at \code{log_L1}), \code{log_rmax} (initialized at
#'       \code{log((L2 - L1) / (A2 - A1))}, length per model age step),
#'       \code{log_k_gc = 0} and \code{t50_gc} (initialized at the midpoint
#'       of the modeled ages, \code{(1 + n_age) / 2 + growth_age_offset}).
#'   }
#'
#'   Under \code{growth_model = "cessation"}, \code{A2 > A1} and
#'   \code{L2 > L1} are required for the \code{log_rmax} start; otherwise
#'   \code{get_parameters()} stops, and the parameter list must be supplied
#'   with \code{log_rmax} set explicitly.
#'
#'   If \code{data$growth_sd_model = "sd"} (see \code{\link{get_sd_at_age}}),
#'   adds \code{log_SD1} and \code{log_SD2}, the log SDs of length-at-age at
#'   the reference lengths, initialized at the SDs implied by the CVs:
#'   \code{log_CV1 + log(L_ref1)} and \code{log_CV2 + log(L_ref2)}. The
#'   reference lengths are those \code{\link{opal_model}} uses: \code{L1}
#'   and \code{L2}, or under \code{growth_model = "cessation"} the starting
#'   cessation curve at ages \code{A1} and \code{A2}. \code{log_CV1} and
#'   \code{log_CV2} are then unused.
#'
#'   Under \code{growth_model = "cessation"} with \code{"sd"},
#'   \code{log_SD1} and \code{log_SD2} are absolute SDs (length units) at
#'   the curve's lengths at \code{A1} and \code{A2}. \code{\link{get_map}}
#'   fixes them while the cessation curve is estimated, so their CV-implied
#'   defaults come from the starting curve, and the implied CV at \code{A1}
#'   and \code{A2} drifts as the fitted curve moves (as with SS3's
#'   \code{CV_Growth_Pattern = 2}). To keep the CV relative to the fitted
#'   curve, use \code{growth_sd_model = "cv"} or estimate \code{log_SD1} and
#'   \code{log_SD2} (remove them from the map).
#'
#' @return A \code{list} of initial parameter values.
#' @export
#'
get_parameters <- function(data = NULL, model = NULL) {
  if (is.null(model) && is.character(data) && length(data) == 1L) {
    model <- data
    data <- NULL
  }

  model <- .resolve_bundled_model(model = model, data = data, fn = "get_parameters")
  parameters <- .load_bundled_parameters(model)
  if (length(data$k_mult_ages)) {
    parameters$log_k_mult <- rep(0, length(data$k_mult_ages))
  }
  growth_model <- if (is.null(data$growth_model)) "vonB" else data$growth_model
  if (identical(growth_model, "richards")) {
    parameters$richards_b <- 1
  }
  if (identical(growth_model, "cessation")) {
    L1 <- exp(parameters$log_L1)
    L2 <- exp(parameters$log_L2)
    age_offset <- if (is.null(data$growth_age_offset)) 0 else data$growth_age_offset
    rmax <- (L2 - L1) / (data$A2 - data$A1)
    if (length(rmax) != 1L || !is.finite(rmax) || rmax <= 0) {
      ages_ok <- length(data$A1) == 1L && length(data$A2) == 1L &&
        is.finite(data$A2 - data$A1) && data$A2 > data$A1
      stop("Cessation growth needs ",
           if (ages_ok) "`L2` > `L1`" else "`A2` > `A1`",
           " to initialize `log_rmax` = log((L2 - L1) / (A2 - A1)); got A1 = ",
           .format_growth_input(data$A1), ", A2 = ", .format_growth_input(data$A2),
           ", L1 = ", format(L1), ", L2 = ", format(L2), ". ",
           if (ages_ok) "Correct `log_L1` and `log_L2`" else "Correct `A1` and `A2`",
           ", or supply the parameter list with `log_rmax` set explicitly ",
           "(e.g. `opal_obj(data, parameters)`).", call. = FALSE)
    }
    parameters$log_L0 <- parameters$log_L1
    parameters$log_rmax <- log(rmax)
    parameters$log_k_gc <- 0
    parameters$t50_gc <- (1 + data$n_age) / 2 + age_offset
  }
  if (identical(data$growth_sd_model, "sd")) {
    # SDs implied by the CVs at the reference lengths opal_model() uses: L1
    # and L2, or under cessation the starting curve at A1 and A2 (which must
    # then be modeled ages).
    log_L_ref <- c(parameters$log_L1, parameters$log_L2)
    if (identical(growth_model, "cessation")) {
      mu_a <- get_growth(
        data$n_age, data$A1, data$A2, growth_model = "cessation",
        L0 = exp(parameters$log_L0), log_rmax = parameters$log_rmax,
        log_k_gc = parameters$log_k_gc, t50 = parameters$t50_gc,
        age_offset = age_offset
      )
      log_L_ref <- log(mu_a[c(data$A1, data$A2)])
    }
    parameters$log_SD1 <- parameters$log_CV1 + log_L_ref[1]
    parameters$log_SD2 <- parameters$log_CV2 + log_L_ref[2]
  }
  parameters
}

.format_growth_input <- function(x) {
  if (length(x) == 1L) format(x) else paste0("<length ", length(x), ">")
}

.match_selectivity_age_indices <- function(target_ages, source_ages) {
  if (length(source_ages) == 0L) {
    stop("`source_ages` must contain at least one age.", call. = FALSE)
  }
  source_ages <- sort(unique(as.integer(source_ages)))
  target_ages <- as.integer(target_ages)
  pmin(pmax(target_ages, min(source_ages)), max(source_ages))
}

.match_selectivity_year_indices <- function(target_years, first_yr, n_year) {
  if (length(target_years) == 0L) {
    return(integer())
  }
  if (n_year < 1L) {
    stop("`n_year` must be positive.", call. = FALSE)
  }
  last_yr <- first_yr + n_year - 1L
  matched_years <- pmin(pmax(as.integer(target_years), first_yr), last_yr)
  matched_years - first_yr + 1L
}

#' Get default parameter mapping
#' 
#' Get a default parameter mapping. Parameter mapping is used by \code{MakeADFun} 
#' to turn parameters on/off.
#' 
#' @param parameters a \code{list} containing the initial parameter values to be passed to \code{MakeADFun}.
#' @return a named \code{list} of parameter mapping.
#' @details Growth parameters \code{log_L1}, \code{log_L2}, \code{log_k},
#'   \code{log_k_mult} and \code{richards_b} are fixed, as are the
#'   growth-variability parameters \code{log_CV1}, \code{log_CV2},
#'   \code{log_SD1} and \code{log_SD2}. The growth cessation
#'   parameters (\code{log_L0}, \code{log_rmax}, \code{log_k_gc},
#'   \code{t50_gc}) are estimated when present. Under
#'   \code{growth_model = "cessation"}, \code{log_L1}, \code{log_L2} and \code{log_k}
#'   are unused, and fixing them keeps the Hessian non-singular.
#' @export
#'
get_map <- function(parameters) {
  fixed <- intersect(
    c(
      "log_h", "log_sigma_r", "cpue_creep", "log_cpue_tau",
      "log_cpue_omega", "log_lf_tau", "log_wf_tau", "log_L1", "log_L2",
      "log_k", "log_k_mult", "richards_b", "log_CV1", "log_CV2",
      "log_SD1", "log_SD2", "par_sel",
      "log_init_F_f", "init_rdev_a"
    ),
    names(parameters)
  )

  lapply(parameters[fixed], function(x) factor(rep(NA, length(x))))
}

#' Get default parameter bounds
#' 
#' Get \code{data.frame} of default parameter bounds.
#' 
#' @param obj a \code{list} specifying the AD object created using the \code{MakeADFun} function.
#' @param parameters The parameter list used to construct \code{obj}. Retained
#'   for API compatibility.
#' @return a \code{data.frame} of parameter bounds.
#' @importFrom RTMB qlogis
#' @export
#' 
get_bounds <- function(obj, parameters) {
  .opal_refuse_point(obj)
  lower <- rep(-Inf, length(obj$par))
  upper <- rep(Inf, length(obj$par))
  # A model can have random effects only: then the table is empty.
  parameter_names <- names(obj$par) %||% character()
  # The names below are those of 0.2.0.
  former <- .opal_vector_name(parameter_names, "0.2.0")

  set_bounds <- function(pattern, lower_value, upper_value) {
    index <- grep(pattern, former, fixed = TRUE)
    lower[index] <<- lower_value
    upper[index] <<- upper_value
  }

  set_bounds("log_B0", log(1), 22)
  set_bounds("log_h", log(0.21), log(1))
  set_bounds("log_sigma_r", log(0.1), log(2))
  set_bounds("log_cpue_q", log(0.001), log(10))
  set_bounds("log_lf_tau", -9, 9)
  set_bounds("log_wf_tau", -9, 9)
  set_bounds("log_init_F_f", log(1e-12), log(3))
  set_bounds("rdev_y", -5, 5)
  set_bounds("init_rdev_a", -5, 5)
  set_bounds("par_sel", -7, 7)
  set_bounds("t50_gc", 0, Inf)

  check_bounds(opt = obj, lower = lower, upper = upper)

  data.frame(
    parameter = parameter_names,
    init = obj$par %||% numeric(),
    lower = lower,
    upper = upper
  )
}

#' Check if parameters are up against the bounds
#' 
#' A \code{data.frame} containing the parameters that are against their lower or 
#' upper bound.
#' 
#' @param opt an optimized TMB object.
#' @param lower a vector of lower bounds.
#' @param upper a vector of upper bounds.
#' @return a \code{data.frame}.
#' @export
#' 
check_bounds <- function(opt, lower, upper) {
  df <- data.frame(par = names(opt$par) %||% character(), lb = lower,
                   value = opt$par %||% numeric(), ub = upper) %>%
    mutate(index = seq_len(n()))
  rownames(df) <- NULL
  return(df[which(df$value <= df$lb | df$value >= df$ub), , drop = FALSE])
}
