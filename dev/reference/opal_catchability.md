# Catchability of a fitted model

`opal_catchability()` returns each index's catchability at the fit, both
as the engine estimates it and as the uncentred q.

## Usage

``` r
opal_catchability(x)
```

## Arguments

- x:

  A fitted
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  (see
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)).

## Value

A data frame with one row per index: `index` (the index number of
`cpue_data$index`), `fishery` (the fleet of its first row), `rows` (its
number of rows), `log_q_centred` (the centred `log q`), `centre` and `q`
(the uncentred q, `exp(log_q_centred - centre)`, in index units per unit
of vulnerable biomass or numbers). A model built from a configuration
(`opal_obj(opal_setup(cfg))`) also has `index_name` (with the
catchability version where an index is split) and `fishery_name` (the
fleet's label).

## Details

The engine of opal 0.2.0, and the new one with the setting
`catchability_unit = "centred"`, centre the log predictions of each
index: the predicted index is `exp(log_cpue_q)` times the vulnerable
quantity relative to its mean over the index's rows, so the estimated
`log_cpue_q` is the centred q. The uncentred q is the factor between the
vulnerable quantity (biomass for an index in weight, numbers otherwise,
raised to the hyperstability exponent and multiplied by the creep
multiplier) and the predicted index: `log q = log_cpue_q - centre`,
where `centre` is the log of the mean of those vulnerable quantities
over the index's rows. The centre is computed at the estimates of the
fit, so the model is evaluated once and not changed. With
`catchability_unit = "uncentred"` (see
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md))
the engine estimates `log q` itself, and `log_q_centred` is
`log q + centre`. Its standard error in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
is then larger, because it holds that of the size of the stock. For the
same reason a q at one of its bounds
([`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
can mean a wrong B0, and a profile over it
([`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md))
lets B0 follow.

With hyperstability other than 1, `q` of the new engine is the index
over the vulnerable stock when that is unfished, `"centred"` or not (see
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md));
that of a fit of the engine of opal 0.2.0 is the index over the
vulnerable stock raised to the exponent.

Errors are conditions of class `opal_catchability_argument` (not a
fitted `opal_obj`) and `opal_catchability_no_index` (the model has no
index rows).

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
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
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
opal_catchability(assessment)
#>   index fishery rows log_q_centred   centre            q
#> 1     1       1   75   0.001766851 7.943353 0.0003556419
#> 2     2       3    7  -0.004257279 6.905264 0.0009982361
```
