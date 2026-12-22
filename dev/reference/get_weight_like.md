# Weight Composition Likelihood

Computes likelihood for observed weight compositions using the PLA
matrix and a precomputed rebinning matrix. The prediction pipeline is:
catch_at_age -\> PLA -\> pred_at_length -\> rebin_matrix -\>
pred_at_weight. Gradients propagate through PLA to growth parameters
when estimated.

## Usage

``` r
get_weight_like(
  wf_obs_flat,
  wf_obs_ints,
  wf_obs_prop,
  catch_pred_fya,
  pla,
  wf_rebin_matrix,
  wf_n_f,
  wf_fishery_f,
  wf_year_fi,
  wf_n_fi,
  wf_minbin,
  wf_maxbin,
  removal_switch_f,
  wf_switch,
  n_wt,
  n_wf,
  log_wf_tau,
  wf_addtocomp = 1e-08,
  wf_n_int_fi = NULL,
  wf_rebin_s = NULL,
  wf_scheme = NULL,
  wf_nbins_i = NULL
)
```

## Arguments

- wf_obs_flat:

  numeric vector of unrounded weight comp counts (wf_switch=1).

- wf_obs_ints:

  integer vector of integer weight comp counts (wf_switch=3).

- wf_obs_prop:

  numeric vector of weight comp proportions (wf_switch=2).

- catch_pred_fya:

  3D array `[n_fishery, n_year, n_age]` of predicted catch-at-age from
  do_dynamics().

- pla:

  matrix `[n_len, n_age]` probability-of-length-at-age from get_pla().
  On the AD tape when growth parameters are estimated.

- wf_rebin_matrix:

  matrix `[n_wt, n_len]` precomputed rebinning weights from
  prep_wf_data().

- wf_n_f:

  integer vector `[n_fishery]` of observation counts per fishery.

- wf_fishery_f:

  integer vector of fishery indices with WF data.

- wf_year_fi:

  list of integer vectors of year indices per fishery.

- wf_n_fi:

  list of integer vectors of sample sizes per fishery.

- wf_minbin:

  integer vector `[n_fishery]` minimum weight bin index.

- wf_maxbin:

  integer vector `[n_fishery]` maximum weight bin index.

- removal_switch_f:

  integer vector `[n_fishery]` removal flags.

- wf_switch:

  integer likelihood type (1=multinomial, 2=Dirichlet, 3=DM).

- n_wt:

  integer number of weight bins.

- n_wf:

  integer total number of WF observations.

- log_wf_tau:

  numeric vector `[n_fishery]` log-scale variance adjustment.

- wf_addtocomp:

  small non-negative numeric constant added to the predicted catch in
  number units (not to proportions) before the prediction is normalised,
  to robustify zero bins. Its effect therefore depends on the model's
  number unit (`count_units`: individuals in 0.2.0 models, thousands
  from
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md));
  the correction is planned for stage 1b (#352). Default `1e-08`.

- wf_n_int_fi:

  optional list of integer Dirichlet-multinomial sample sizes.

- wf_rebin_s:

  optional list of prediction-only rebinning matrices, each
  `[n_bins, n_len]`, mapping population lengths directly to weight
  schemes.

- wf_scheme:

  optional integer scheme indices in fishery-grouped flat order.

- wf_nbins_i:

  optional integer bin counts in fishery-grouped flat order.

## Value

numeric vector of negative log-likelihood contributions, one per
observation. Reports `wf_pred_row`, a list of predictions in
fishery-grouped row order, and `wf_pred`, per-fishery matrices for
single schemes or row lists for mixed schemes. Without scheme inputs,
legacy bin pooling is used.

## Details

For Dirichlet, concentration is `pred * n_i * exp(log_wf_tau[f])`; for
Dirichlet-multinomial, it is `pred * exp(log_wf_tau[f])`. The
multinomial branch uses fractional counts unrounded (the multinomial
kernel with a gamma-function normalising constant). The
Dirichlet-multinomial is intended for real counts with variance
adjustment equal to one; use Dirichlet for fractional effective sample
sizes.
