# Report a configured or fitted Opal model

Rebuilds an isolated RTMB objective when needed and evaluates the report
at the stored fitted point, or the configured point if the object is
unfitted. This returns point predictions, not posterior summaries.

## Usage

``` r
opal_report(x)
```

## Arguments

- x:

  An `opal_obj`.

## Value

The named model report at the stored parameters.

## Details

For an object of the new engine (`opal_setup(engine = "event_walk")`)
the report has other names, which can still change while that engine is
in development:

- `objective_terms`: the terms of the objective, times their weights, by
  name.

- `spawning_output` and `spawning_output_unfished`: at the start of each
  step and at the end of the last one.

- `numbers` and `numbers_unfished`: numbers at the start of each step
  and at the end of the last one, an array by `step`, `age` and
  `partition`. `partitions` is a table of the partitions, with their
  sex, area and morph; a model that is not split has one, `"all"`.

- `harvest_rate` (after the cap), `catch` and `catch_not_taken`: one
  value for each row of the table `removals`, a fleet's catch in a step,
  in the unit of the catch data. `in_weight` says whether that is
  weight.

- `cap` and `largest_harvest_rate`: one value for each row of the table
  `removal_events`. The first is the factor on the harvest rates that
  keeps the catch below the fish there are (1: nothing is cut), the
  second the largest harvest rate at age of all fleets together that the
  catch asks for, before that factor.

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
[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
head(opal_report(assessment)$spawning_biomass_y)
#> [1] 4029.266 3939.677 3803.894 3690.690 3623.467 3581.015
```
