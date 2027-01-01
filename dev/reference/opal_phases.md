# Build a phased-estimation setting from parameter names

Puts whole parameters into estimation phases, for
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)'s
`phases`. Each named parameter's estimated elements are all in the given
phase; elements the map fixes are `NA`; parameters not named are in
phase 1.

## Usage

``` r
opal_phases(x, ...)
```

## Arguments

- x:

  An `opal_obj` whose parameters and map are resolved (run
  [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  first if they are not).

- ...:

  Named phase numbers, one whole number of at least 1 per parameter,
  e.g. `par_sel = 2, rdev_y = 3`.

## Value

The cumulative `phases` list (see
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)),
checked against `x`. Pass it to `opal_update(x, phases = )`; `x` is not
changed.

## Details

Phases must run from 1 without gaps, counting phase 1 for the parameters
not named, and random-effect parameters must be in the last phase. Put a
random effect's hyperparameters (such as `log_sigma_r` for `rdev_y`) in
the last phase with it: in an earlier phase they would be estimated from
the deviations held at their starting values and whatever else uses
them, not from the variability of the random effects (see
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)).

On an object of the new engine (`opal_setup(engine = "event_walk")`) the
recruitment deviations are `rdev_est`, not `rdev_y`. For phases that
hold part of a parameter, or hold a parameter again in a later phase,
give `phases` in its explicit form (see
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)).

## See also

[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
for how phases are fitted and recorded.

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
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
phases <- opal_phases(assessment, par_sel = 2, rdev_y = 2)
assessment <- opal_update(assessment, phases = phases)
summary(assessment)
#> <opal_obj> built
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 2 
#>   1: + log_B0, log_cpue_q, init_rdev_a
#>   2: + par_sel, rdev_y
```
