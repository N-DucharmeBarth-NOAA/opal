# Length Composition Likelihood

Computes likelihood for observed length compositions using a
probability-of-length-at-age (PLA) matrix. Gradients propagate through
to growth parameters when they are estimated.

## Usage

``` r
get_length_like(
  lf_obs_flat,
  lf_obs_ints,
  lf_obs_prop,
  catch_pred_fya,
  pla,
  lf_n_f,
  lf_fishery_f,
  lf_year_fi,
  lf_n_fi,
  lf_minbin,
  lf_maxbin,
  removal_switch_f,
  lf_switch,
  n_len,
  n_lf,
  log_lf_tau,
  lf_addtocomp = 1e-08,
  lf_n_int_fi = NULL,
  lf_rebin_s = NULL,
  lf_scheme = NULL,
  lf_nbins_i = NULL
)
```

## Arguments

- lf_obs_flat:

  numeric vector of unrounded length composition counts (used when
  lf_switch=1).

- lf_obs_ints:

  integer vector of integer length composition counts (used when
  lf_switch=3).

- lf_obs_prop:

  numeric vector of length composition proportions (used when
  lf_switch=2).

- catch_pred_fya:

  3D `array` `[n_fishery, n_year, n_age]` of predicted catch-at-age from
  [`do_dynamics()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/do_dynamics.md).

- pla:

  matrix `[n_len, n_age]` probability-of-length-at-age from
  [`get_pla()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_pla.md).
  On the AD tape when growth parameters are estimated.

- lf_n_f:

  integer vector `[n_fishery]` of number of observations per fishery.

- lf_fishery_f:

  integer vector of fishery indices for each observation group.

- lf_year_fi:

  list of integer vectors of year indices for each observation.

- lf_n_fi:

  list of integer vectors of sample sizes for each observation.

- lf_minbin:

  integer vector `[n_fishery]` of minimum bin index per fishery.

- lf_maxbin:

  integer vector `[n_fishery]` of maximum bin index per fishery.

- removal_switch_f:

  integer vector `[n_fishery]` indicating if fishery is removed
  (0=included, 1=removed).

- lf_switch:

  integer likelihood type selector (1=multinomial, 2=dirichlet,
  3=dirichlet-multinomial).

- n_len:

  integer number of length bins.

- n_lf:

  integer total number of length composition observations.

- log_lf_tau:

  numeric vector `[n_fishery]` of log-scale variance adjustment
  parameters.

- lf_addtocomp:

  small non-negative numeric constant added to the predicted catch in
  number units (not to proportions) before the prediction is normalised,
  to robustify zero bins. Its effect therefore depends on the model's
  number unit (`count_units`: individuals in 0.2.0 models, thousands
  from
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md));
  the correction is planned for stage 1b (#352). Default `1e-08`.

- lf_n_int_fi:

  optional list of integer Dirichlet-multinomial sample sizes.

- lf_rebin_s:

  optional list of prediction-only rebinning matrices, each
  `[n_bins, n_len]`, mapping population lengths to an observation
  scheme.

- lf_scheme:

  optional integer scheme indices in fishery-grouped flat order.

- lf_nbins_i:

  optional integer bin counts in fishery-grouped flat order.

## Value

a `numeric` vector of negative log-likelihood contributions, one per
observation. Reports `lf_pred_row`, a list of predictions in
fishery-grouped row order, and `lf_pred`, per-fishery matrices for
single schemes or row lists for mixed schemes. Without scheme inputs,
legacy bin pooling is used.

## Details

For Dirichlet, concentration is `pred * n_i * exp(log_lf_tau[f])`; for
Dirichlet-multinomial, it is `pred * exp(log_lf_tau[f])`. The
multinomial branch uses fractional counts unrounded (the multinomial
kernel with a gamma-function normalising constant). The
Dirichlet-multinomial is intended for real counts with variance
adjustment equal to one; use Dirichlet for fractional effective sample
sizes.
