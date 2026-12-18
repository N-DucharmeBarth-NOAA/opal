# Selectivity estimates in natural units

`opal_estimates()` returns, for every estimated selectivity slot of a
fitted
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
the version and slot it belongs to, its estimate in the slot's natural
unit (a length in the model's `length_units`, an age in years, a width,
a shape or a probability) and a standard error by the delta method. The
fit itself keeps the engine's slots: `engine_name` is the name
`par_sel[k]` that
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
and the fit's `opt$par` use.

## Usage

``` r
opal_estimates(fit, cfg, sdreport = NULL)
```

## Arguments

- fit:

  A fitted `opal_obj`.

- cfg:

  The
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  (or
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  result) the fit was made from: it gives the versions, forms and grids.

- sdreport:

  The `RTMB::sdreport()` of the fit, or `NULL` to compute it. Standard
  errors are `NA` when it cannot be computed.

## Value

A data frame with `label` (`"<version>:<slot>"`), `version`, `slot`,
`unit`, `estimate`, `se` and `engine_name`, one row per estimated
element of `par_sel`.

## Details

The standard error of a slot is the engine slot's standard error times
the slope of its conversion: `s` for a location, `exp(p) s` for a width
or offset, `exp(p)` for a shape, `expit(p) (1 - expit(p))` for a
probability, and half the estimate for a double normal width
(`s sqrt(log 2 exp(p))`); `s` is the standard deviation of the grid
(CONFIG-SPEC 5.12a). An estimated width the grid cannot inform is
reported with the message `setup_selectivity_implausible_width`.

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md),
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
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
