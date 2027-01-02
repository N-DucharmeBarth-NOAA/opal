# Round composition counts while preserving the integer sample size.
.opal_integerize_composition <- function(composition, sample_size) {
  stopifnot(
    is.numeric(composition),
    all(is.finite(composition)),
    all(composition >= 0),
    length(sample_size) == 1L,
    is.finite(sample_size),
    sample_size >= 0
  )
  # A size on a half can be some last digits short of it when it is the sum of counts.
  size <- as.integer(floor(sample_size + sample_size * 8 * .Machine$double.eps + 0.5))
  if (size == 0L) {
    return(list(counts = integer(length(composition)), size = size))
  }
  composition_sum <- sum(composition)
  if (composition_sum == 0) {
    stop("`composition` must contain positive mass when `sample_size` rounds above zero.",
         call. = FALSE)
  }
  scaled <- composition / composition_sum * size
  counts <- as.integer(floor(scaled))
  remainder <- size - sum(counts)
  if (remainder > 0L) {
    order_index <- order(-(scaled - counts), seq_along(counts))
    counts[order_index[seq_len(remainder)]] <- counts[order_index[seq_len(remainder)]] + 1L
  }
  list(counts = counts, size = size)
}

#' Prepare length composition data for model input
#'
#' Transforms wide or long length-frequency observations (one composition per
#' fishery x timestep and optional source) into model-ready arrays and vectors
#' that \code{opal_model} and \code{get_length_like} expect.  The function
#' validates bin alignment against the length structure in \code{data}, optionally
#' filters to a subset of fisheries, and appends every derived object directly to
#' \code{data}.
#'
#' @param data a \code{list} containing at minimum the length structure scalars
#'   \code{len_bin_start}, \code{len_bin_width}, \code{n_len}, and
#'   \code{n_fishery}.
#' @param lf_wide A wide data frame, list of wide data frames, or long data
#'   frame. Wide frames contain \code{fishery}, \code{year}, \code{month},
#'   \code{ts}, and numeric count columns named by bin lower edges. Long input
#'   contains the same metadata plus \code{bin_lower}, \code{bin_upper}, and
#'   \code{count}. Long observations are grouped by \code{fishery}, \code{ts},
#'   and optionally \code{source}; calendar metadata is taken from the first row.
#' @param lf_keep_fisheries integer vector of fishery indices to retain.  Pass
#'   \code{NULL} (the default) to keep all fisheries present in \code{lf_wide}.
#' @param lf_switch likelihood distribution of the length compositions:
#'   \code{"multinomial"} (default), \code{"dirichlet"} or
#'   \code{"dirichlet_multinomial"}. The engine's integer code (1, 2, 3) is
#'   stored in \code{data$lf_switch}. The integers 1, 2 and 3 are still
#'   accepted and warn (\code{opal_fn_integer_code_deprecated}); they will be
#'   removed in a later release.
#'   The data list stores the integer code; to prepare again with the same
#'   setting, map it to its name, e.g.
#'   \code{c("multinomial", "dirichlet", "dirichlet_multinomial")[data$lf_switch]} for a
#'   non-zero code; pass 0 (off) as it is.
#' @param lf_minbin integer vector length \code{n_fishery} giving the minimum
#'   bin index (1-based) used for each fishery.  Defaults to
#'   \code{rep(1L, n_fishery)}.
#' @param lf_maxbin integer vector length \code{n_fishery} giving the maximum
#'   bin index (1-based) used for each fishery.  Defaults to
#'   \code{rep(n_len, n_fishery)}.
#' @param lf_var_adjust numeric vector of length \code{n_fishery} used to
#'   scale the effective sample size for each fishery.  For observation row
#'   \eqn{i} belonging to fishery \eqn{f}, the sample size is adjusted as
#'   \eqn{n_i / \text{lf\_var\_adjust}_f}.  Values greater than 1 downweight
#'   (reduce effective \eqn{N}) and values less than 1 upweight the fishery.
#'   Defaults to \code{rep(1, n_fishery)} (no adjustment).
#' @param lf_cap positive integer (or \code{NULL}).  When supplied, each
#'   effective sample size is capped: \eqn{n_i = \min(n_i, \text{lf\_cap})}.
#'   Applied after proportions are computed so that observed compositions are
#'   unaffected.  Default \code{NULL} (no cap).  This is a Multifan-CL legacy
#'   feature: MULTIFAN-CL limits the effective sample size of a composition
#'   (Fournier et al. 1998).
#' @param lf_addtocomp small non-negative numeric constant added to observed
#'   composition proportions after tail compression and before renormalisation.
#'   This robustifies zero bins. The likelihood adds its own constant to the
#'   predicted catch in number units (see `get_length_like()`, #352).
#'   Default \code{1e-08}.
#' @param lf_upper_edge Final upper edge, or one per element of a list of wide
#'   data frames. Defaults to the model length-grid upper edge,
#'   \code{data$len_bin_start + data$n_len * data$len_bin_width}. Ignored for
#'   long input, which supplies both boundaries explicitly.
#' @param lf_tails Prediction tail handling: \code{"accumulate"} (default)
#'   extends the outer matrix edges, or \code{"truncate"} excludes outside mass.
#'   Use \code{"truncate"} only when the data hold no fish outside
#'   \code{lf_minbin} to \code{lf_maxbin}: their counts are added to the end
#'   bins, and a warning (\code{opal_setup_truncate_tails}) names the fisheries.
#'   See \code{tails} in \code{\link{weights.opal_config}}.
#' @param lf_edge_tol Absolute edge tolerance; defaults to
#'   \code{1e-8 * data$len_bin_width}. Nearby model edges snap silently.
#' @param lf_allow_misaligned Allow observed edges to split model bins, with a
#'   diagnostic warning. The default rejects all edges not matching a model
#'   boundary, including edges beyond the model range.
#'
#' @details Inputs may also be lists of wide data frames or long data frames.
#'   Observed counts remain on their original grid. \code{lf_scheme_edges} is
#'   a deduplicated list of observed edges, including native min/max pooling.
#'   \code{lf_rebin_s} contains prediction matrices (observed bins by model
#'   length bins). \code{lf_scheme} and \code{lf_nbins_i} follow fishery-grouped
#'   flat observation order, while \code{lf_row_fi} indexes retained input order.
#'   The logical \code{lf_native_i}, in flat observation order, identifies
#'   observations originally on the full native grid before min/max pooling.
#'   Heterogeneous observations use lists instead of rectangular matrices.
#'
#'   Splitting a model length bin at an observed boundary assumes uniform
#'   prediction mass within that model bin. This approximation is not needed
#'   when observed boundaries match model boundaries, so nonmatching boundaries
#'   are rejected by default. Setting \code{lf_allow_misaligned = TRUE} opts into
#'   the approximation with a diagnostic warning. Check bin labeling and units
#'   before changing the grid. Diagnostics suggest a finer width dividing the
#'   observed offsets; edges beyond the model range also require extending that
#'   range. Changing the grid changes the mean and SD of \code{len_mid}, which
#'   scale length-based selectivity parameters: existing \code{par_sel} values
#'   (engine slots) are not directly transferable. Selectivity written in
#'   natural units in an \code{opal_config()} is independent of the grid.
#'
#' @return The input \code{data} list with the following elements appended or
#'   updated:
#'   \describe{
#'     \item{\code{len_lower}, \code{len_upper}, \code{len_mid}}{Length bin
#'       boundary and midpoint vectors derived from the scalar inputs.}
#'     \item{\code{lf_switch}}{Passed through from the argument.}
#'     \item{\code{lf_obs_in}}{Observed proportions in retained input order:
#'       a matrix with one row per observation when bin counts agree, otherwise
#'       a list of row vectors. Native input has \code{n_len} columns.}
#'     \item{\code{lf_n}}{Numeric vector of sample sizes per observation row.}
#'     \item{\code{lf_n_int}}{Integer Dirichlet-multinomial sample sizes
#'       obtained by half-up rounding of \code{lf_n}.}
#'     \item{\code{lf_fishery}}{Integer vector of fishery index per observation
#'       row.}
#'     \item{\code{lf_fishery_f}}{Integer vector of unique fishery indices with
#'       LF data.}
#'     \item{\code{lf_n_f}}{Integer vector of observation counts per fishery.}
#'     \item{\code{lf_year}}{Integer vector of model timestep index (1-based)
#'       per observation row.}
#'     \item{\code{lf_year_fi}, \code{lf_n_fi}, \code{lf_n_int_fi}, \code{lf_row_fi}}{Lists split
#'       by fishery containing model timesteps, effective sample sizes, and
#'       row indices. Precomputed so \code{opal_model()} does not rebuild them
#'       on every objective evaluation.}
#'     \item{\code{lf_season}}{Integer vector of season index (all 1).}
#'     \item{\code{lf_minbin}, \code{lf_maxbin}}{Passed through from arguments.}
#'     \item{\code{lf_var_adjust}}{Passed through from argument; numeric vector
#'       \code{[n_fishery]} of variance-adjustment divisors applied to
#'       \code{lf_n}.}
#'     \item{\code{removal_switch_f}}{Integer vector \code{[n_fishery]} of
#'       removal flags (all 0).}
#'     \item{\code{n_lf}}{Total number of observation rows.}
#'     \item{\code{lf_obs_data}}{Named list \code{list(obs = lf_obs_list)} for
#'       plain-R access in \code{get_length_like}.}
#'     \item{\code{lf_obs_flat}}{Flattened numeric vector of unrounded counts (for
#'       multinomial, \code{data$lf_switch} 1).}
#'     \item{\code{lf_obs_ints}}{Flattened integer counts that sum to
#'       \code{lf_n_int} per observation (for Dirichlet-multinomial,
#'       \code{data$lf_switch} 3).}
#'     \item{\code{lf_obs_prop}}{Flattened numeric vector of normalised
#'       proportions (for Dirichlet, \code{data$lf_switch} 2).}
#'     \item{\code{lf_addtocomp}}{Stored value of the add-to-composition
#'       constant used to robustify observed composition bins.}
#'     \item{\code{lf_nbins}}{Legacy scalar bin count for the first observation
#'       in fishery-grouped flat order, or zero for empty input. Use
#'       \code{lf_nbins_i} for heterogeneous observations.}
#'   }
#'
#' @details
#' Observations with a total sample size of zero are silently removed after
#' validating counts and edges. Bin alignment against the model's length
#' structure is checked with the edge tolerance.
#' Dirichlet-multinomial counts use half-up rounding of
#' effective sample sizes and largest-remainder allocation. Observations that
#' round to zero are skipped by the Dirichlet-multinomial likelihood.
#' Rounding can narrow small samples: with the Dirichlet-multinomial, a message
#' (`opal_setup_dm_integerization`) names the fleets where at least a quarter of
#' the samples (not counting those left out) lose more than 5% of their fish to
#' bins that rounding empties, or that have a sample left out.
#' Give `lf_switch` in this call: there is no message when it is changed in the
#' data list afterwards.
#'
#' @seealso \code{\link{get_length_like}}, \code{\link{opal_model}}
#' @references Fournier, D.A., Hampton, J. and Sibert, J.R. 1998. MULTIFAN-CL: a
#'   length-based, age-structured model for fisheries stock assessment, with
#'   application to South Pacific albacore, \emph{Thunnus alalunga}. Can. J.
#'   Fish. Aquat. Sci. 55: 2105-2116. \doi{10.1139/f98-100}
#' @export
prep_lf_data <- function(data,
                         lf_wide,
                         lf_keep_fisheries = NULL,
                         lf_switch         = "multinomial",
                         lf_minbin         = NULL,
                         lf_maxbin         = NULL,
                         lf_var_adjust     = NULL,
                         lf_cap            = NULL,
                         lf_addtocomp      = 1e-08,
                         lf_upper_edge     = NULL,
                         lf_tails          = c("accumulate", "truncate"),
                         lf_edge_tol       = 1e-8 * data$len_bin_width,
                         lf_allow_misaligned = FALSE) {

  lf_switch <- .opal_composition_switch(lf_switch, "prep_lf_data", "lf_switch")
  lf_tails <- match.arg(lf_tails)
  if (length(lf_edge_tol) != 1L || !is.finite(lf_edge_tol) || lf_edge_tol < 0)
    stop("lf_edge_tol must be finite and nonnegative.", call. = FALSE)
  if (!is.logical(lf_allow_misaligned) || length(lf_allow_misaligned) != 1L ||
      is.na(lf_allow_misaligned))
    stop("lf_allow_misaligned must be TRUE or FALSE.", call. = FALSE)
  edges <- data$len_bin_start + (0:data$n_len) * data$len_bin_width
  input <- .opal_composition_input(lf_wide, lf_upper_edge, edges, lf_edge_tol)
  .opal_prepare_compositions(data, input, "lf", lf_keep_fisheries,
    lf_switch, lf_minbin, lf_maxbin, lf_var_adjust, lf_cap, lf_addtocomp,
    lf_tails, lf_edge_tol, lf_allow_misaligned)
}
