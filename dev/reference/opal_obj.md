# Create a portable Opal assessment object

Creates an S3 object before fitting. Configuration, fitted results, and
posterior samples remain ordinary R data. RTMB objectives are cached
within the current session, a bounded number of them (see
[`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)).
Explicit inputs are recommended for custom stocks; `model` identifies a
bundled parameter configuration when needed.

## Usage

``` r
opal_obj(
  data,
  parameters = NULL,
  map = NULL,
  random = character(),
  bounds = NULL,
  control = NULL,
  model = NULL,
  makeadfun_args = list(),
  metadata = list(),
  phases = NULL
)
```

## Arguments

- data:

  Named model data list, or an
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  object: then the data, parameters, map, random effects, bounds and
  phases come from the configuration (`opal_obj(opal_setup(cfg))`), and
  `parameters`, `map`, `random`, `bounds`, `model` and `phases` are not
  given. The setup also says which engine the object uses (see
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)).

- parameters:

  Named initial parameter list, or NULL for bundled defaults.

- map:

  RTMB map. NULL resolves defaults;
  [`list()`](https://rdrr.io/r/base/list.html) explicitly frees all
  parameters.

- random:

  Names of random-effect parameters.

- bounds:

  A data frame with `lower` and `upper` columns, or a list of numeric
  `lower` and `upper` vectors in active RTMB parameter order. Use `NULL`
  to derive bounds with
  [`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md)
  (for the bundled `model = "baseline"` with its bundled map,
  [opal_baseline_bounds](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_bounds.md)).

- control:

  Optimiser controls.

- model:

  Optional bundled configuration name for
  [`get_parameters()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_parameters.md);
  an unknown name is an error, and so is `model` with an
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  object (`setup_argument`: everything comes from the configuration).
  With `model = "baseline"`, a `map` that is not supplied is
  [opal_baseline_map](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_map.md)
  and `bounds` that are not supplied are
  [opal_baseline_bounds](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_bounds.md)
  (when the map is that one), also after
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  changes the parameters or sets `bounds = NULL`, as long as the
  parameters have the bundled layout; with random effects the bounds of
  the random blocks are left out. Anything supplied is used as given.
  Parameters of another layout (e.g. growth K multipliers or another
  growth form) cannot take the bundled map and bounds: those not
  supplied then come from
  [`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)
  and
  [`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md),
  and a message says so.

- makeadfun_args:

  Additional portable arguments for `RTMB::MakeADFun()`. `func`,
  `parameters`, `map`, `random` and `silent` are set by opal and cannot
  be supplied, abbreviated or not. `intern`, `integrate`, `profile` and
  `ADreport` are not supported (they change the parameter layout or move
  the Laplace approximation into C++, which fitting and checking do not
  expect): setting one to anything but its default (`intern = FALSE`,
  `ADreport = FALSE`, `integrate = NULL`, `profile = NULL`) is an error,
  while the defaults are accepted. Argument names are matched as
  `RTMB::MakeADFun()` matches them, so abbreviations are checked too.

- metadata:

  Named user metadata.

- phases:

  Optional phased-estimation setting, stored like `map`: `NULL` (the
  default) estimates everything in one phase. Used by
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).
  See Details.

## Value

An `opal_obj`. Construction never optimises or samples.

## Details

Use one object throughout the workflow: construct, optionally build,
fit, sample, report, and save.
[`summary()`](https://rdrr.io/r/base/summary.html) reports the lifecycle
stage separately from fit and MCMC checks. Results live in `$fit`,
`$mcmc`, `$validation`, and `$derived`; labels live in
`$provenance$metadata`. Use
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
to change configuration rather than assigning directly to scientific
fields.

An object of the new engine (`opal_setup(cfg, engine = "event_walk")`)
holds its configuration (`$config`) and the engine's inputs
(`$engine_inputs`) instead of `$data`, which is `NULL`.

`parameters$log_cpue_q` must have one value per index (the count is
`data$n_index`, or the largest CPUE index when that is higher), or a
single value for all; any other length is an error of class
`opal_obj_index_q_length`. A data list without `len_lower`, `len_upper`
or `len_mid` gets them from `len_bin_start`, `len_bin_width` and
`n_len`, or `len_mid` from the two edge vectors. A list that lacks an
edge vector and does not define the grid is an error of class
`opal_data_length_grid`, and so is one whose midpoints the model needs
and opal cannot work out. Observed catch that is NA, NaN or infinite is
an error of class `opal_data_catch_invalid`. A `bounds` that does not
match the estimated parameters (its length, or the order of its names)
is an error of class `opal_bounds_layout`, raised when the object is
built
([`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)),
not by `opal_obj()` or
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md).

`phases` says in which estimation phases each element the map estimates
is free, in one of two forms:

- Cumulative (ADMB-style): a named list shaped like `map`, holding for
  each estimated element a positive whole number `k` (held at its
  current value in phases `1, ..., k - 1`, estimated from phase `k` on)
  and `NA` where the map fixes the element. Parameters left out are in
  phase 1, so `list(rdev_y = 2)` estimates the recruitment deviations in
  phase 2 only (`rdev_est` on the new engine).

- Explicit phase sets: an unnamed list with one entry per phase, each a
  named list shaped like `map` holding `TRUE` where the element is free
  in that phase, `FALSE` where it is held and `NA` where the map fixes
  it. Parameters left out of a phase are free in it. This form can hold
  a parameter fixed in a middle phase.

Phase numbers run from 1 without gaps and every phase frees at least one
element. Elements sharing a map level are in the same phases. The last
phase estimates every element the map estimates, so the reported optimum
is for the full model; fix elements meant to stay fixed in `map`.
Random-effect parameters are free only in the last phase, and then in
all their estimated elements. `phases` is an optimisation setting, like
`control`: it is not part of the model's identity, and changing it with
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
keeps a fit. It is checked against the parameters and map once both are
resolved.
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
fits the phases in turn, with random effects in the last phase only; see
its Details.

Observed catch (`data$catch_obs_ysf`) that is NA, NaN or infinite (a
logical array such as `array(NA, dim)` too) is rejected with an error of
class `opal_data_catch_invalid` (id `data_catch_invalid`) naming the
cells, with `year` and `season` as 1-based indices into the array. A
negative value is accepted and treated as 0 by the model; see
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md).

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md),
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
[`opal_example_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_example_inputs.md),
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md),
[`opal_io`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md),
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md),
[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
x <- opal_obj(inputs$data, inputs$parameters, inputs$map)
summary(x)
#> <opal_obj> configured
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
```
