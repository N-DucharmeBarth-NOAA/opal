# Update an Opal model configuration

Changes to the scientific configuration clear dependent fits, samples,
and reports. Metadata and optimiser controls do not alter the scientific
target. Defaults are resolved again when their upstream configuration
changes.

## Usage

``` r
opal_update(
  x,
  data,
  parameters,
  map,
  random,
  bounds,
  control,
  makeadfun_args,
  priors,
  metadata,
  lambdas,
  phases
)
```

## Arguments

- x:

  An `opal_obj`.

- data, parameters, map, random, bounds, control, makeadfun_args:

  As in
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

- priors:

  Optional replacement for `data$priors`.

- metadata:

  Named metadata to merge.

- lambdas:

  Optional replacement for `data$lambdas`.

- phases:

  Optional replacement for the phased-estimation setting, as in
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md);
  `NULL` removes it.

## Value

An updated `opal_obj`; the input object is not modified.

## Details

Changes to data, priors, lambdas, parameters, maps, random effects,
bounds, or RTMB construction settings clear dependent fits, posteriors,
diagnostics, and projections. Metadata is merged, and optimiser controls
and `phases` can change without invalidating results. A supplied map is
retained unless explicitly replaced; check its dimensions when changing
parameter structure. A replacement `data$catch_obs_ysf` with NA, NaN or
infinite values is rejected with an error of class
`opal_data_catch_invalid`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).
A replacement `data` without `len_lower`, `len_upper` or `len_mid` gets
them, or is an error of class `opal_data_length_grid`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md);
so are `parameters` without the `weight` that made `len_mid`
unnecessary. Filling `len_mid` changes the data, so it clears a stored
fit made without it, even when `data` is the object's own list. A
`parameters$log_cpue_q` whose length is neither 1 nor the index count
(`data$n_index`, or the largest CPUE index when that is higher) is an
error of class `opal_obj_index_q_length`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

An object of the new engine (`opal_setup(cfg, engine = "event_walk")`)
keeps its configuration, which has to describe the model. `data`,
`parameters`, `map`, `random`, `bounds`, `priors` and `lambdas` are
therefore an error of class `opal_update_configured`, which names the
function that changes the configuration instead: change it there, run
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
and make a new object. To start a fit from other values, use
`opal_fit(x, start = )`: the model stays the same, while
`parameter_values(init = )` under the default preset also moves the
default prior of the parameter. `control`, `phases`, `makeadfun_args`
and `metadata` work as above.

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
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
labelled <- opal_update(assessment, metadata = list(label = "Baseline"))
summary(labelled)
#> <opal_obj> configured
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: NA 
#> Fit check: not run  | MCMC check: not run 
```
