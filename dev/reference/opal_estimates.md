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
opal_estimates(fit, cfg = NULL, sdreport = NULL)
```

## Arguments

- fit:

  A fitted `opal_obj`.

- cfg:

  The
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  (or
  [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
  result) the fit was made from, or `NULL` (the default). Without it the
  versions, forms and grids come from the fit's own record (an
  `opal_obj` made from `opal_obj(opal_setup(cfg))` keeps each fleet's
  selectivity version, the length units and `dt`; the engine's data give
  the forms and grids). A fit without that record (made before this
  record existed, or from a data list) and no `cfg` return the engine's
  names (`par_sel[k]`) and values, with no unit (so does a fit whose
  record
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  made stale by giving fleets that share a version different map rows or
  fixed values). A `cfg` that is not the fit's (other fleets, forms,
  bases, grids, `dt`, length units or versions, or one the engine cannot
  run) is an error (`opal_estimates_config`).

- sdreport:

  The `RTMB::sdreport()` of the fit, or `NULL` to compute it. Standard
  errors are `NA` when it cannot be computed.

## Value

A data frame with `label` (`"<version>:<slot>"`), `version`, `slot`,
`unit`, `estimate`, `se` and `engine_name`, one row per estimated
element of `par_sel`. Where the version, form or grid is not known (a
fit without the record and no `cfg`, or an element whose grid is
missing) the row is the engine's: `label` and `engine_name` are
`par_sel[k]`, `version`, `slot` and `unit` are `NA` and `estimate` is
the engine value.

## Details

The standard error of a slot is the engine slot's standard error times
the slope of its conversion: `s` for a location, `exp(p) s` for a width
or offset, `exp(p)` for a shape, `expit(p) (1 - expit(p))` for a
probability, and half the estimate for a double normal width
(`s sqrt(log 2 exp(p))`); `s` is the standard deviation of the grid
(CONFIG-SPEC 5.12a). An estimated width the grid cannot inform is
reported once, by
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(message `setup_selectivity_implausible_width`); this function does not
repeat it.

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
