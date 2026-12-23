# Estimates by name and in table units

`opal_estimates()` returns one row for every estimate of a fitted
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md):
the parameter's keys in `cfg$parameters`, its value and standard error
in the table's units, who wrote its row and whether it sits at a bound.
The fit itself keeps the engine's parameters: `engine_name` is the name
(`par_sel[4]`, `log_B0`) that
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
and the fit's `opt$par` use. Fixed parameters have no row; an estimate
shared by several elements (a map, a `share` label, fleets on one
selectivity version) has one, the first element's, and `shared` names
the others. Their table values can differ from the row's (for example,
selectivity shared by versions with different forms).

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
  names come from the fit's own record (an `opal_obj` made from
  `opal_obj(opal_setup(cfg))` keeps each fleet's selectivity version,
  the fleets, the calendar and who wrote each parameter's row). A fit
  without that record (made before it existed, or from a data list) and
  no `cfg` returns the engine's names and values: then `label` is
  `engine_name` and the keys, `unit` and `origin` are `NA`. If
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  gave fleets that share a selectivity version different map rows or
  fixed values, the selectivity rows are the engine's. A `cfg` that is
  not the fit's is an error (`opal_estimates_config`): other fleets,
  selectivity forms or bases, length bins, age classes (`n_age` and
  `min_age`, which it must have), `growth_k_multiplier` ages, numbers of
  model steps or indices, or index observations at steps or catchability
  periods the `cfg` does not have (the fit may have had observations
  removed); and, when the fit has the record, other fleet or index
  names, catchability or selectivity versions, `dt`, `first_year`,
  `year_start_month` or units. So is one the engine cannot run. A fit
  without the record cannot tell two periods of the same length apart:
  check that the years are the fit's. Nor can it recognise a `cfg` with
  the same number of fleets or indices in another order (or with other
  names), so check those too.

- sdreport:

  The `RTMB::sdreport()` of the fit, or `NULL` to compute it at the
  fit's estimates
  (`RTMB::sdreport(opal_rtmb(fit), par.fixed = fit$fit$opt$par)`). One
  made at other parameter values (or, with random effects, at other
  modes of them) is an error (`opal_estimates_argument`). Standard
  errors are `NA` when it cannot be computed.

## Value

A data frame with

- `label`: a name made from the table's keys: `<version>:<slot>` for
  selectivity (age selectivity has the slots `a50`, `a95_minus_a50`,
  ...), `<index or fleet>:<parameter>` (`llcpue:catchability`,
  `longline:length_comp_theta`), `<parameter>` (`B0`),
  `<parameter>[year]` or `[year, step k]` for deviations by step and
  `<parameter>[age a]` by age (years). Labels are unique; where two
  would collide the quantity is added.

- `quantity`, `parameter`, `version`, `target`, `group`, `index`: the
  keys of `cfg$parameters`; `slot` (selectivity), `year` and
  `step_in_year` (rows by step) and `age` (rows by age, years).

- `unit`, `estimate`, `se`, `se_method` (see above). `B0` has the
  biomass unit only while spawning output is mature biomass (default
  fecundity, no user spawning potential); else its unit is `NA`.

- `effect` (`"fixed"` or `"random"`) and `shared`: the labels of the
  other elements held by the same estimate, `"; "`-separated, or `NA`.

- `at_bound`: `TRUE` when a fixed effect is held at a bound by the rule
  of
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)'s
  `metrics$at_bounds` (within tolerance of the bound with the gradient
  pointing out of it). The gradient is the current fit check's, else the
  `sdreport`'s (computed or given); with neither (an unchecked fit and
  `sdreport = FALSE`), and for random effects, `at_bound` is `NA`. The
  standard error of a parameter held at a bound is not meaningful.

- `origin`: `"default"`, `"data"`, `"preset"` or `"user"`, the row's
  `origin` in the table when the model was built.

- `engine_name`: an element of a vector has its place in it; a random
  effect (not in `opt$par`) its place among the parameter's elements.

`year` is the model year, as in `cfg$calendar$year` and the `years =`
argument of
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
and `step_in_year` the step within it (`1` for annual steps), so a row
can be given back to the verbs. With `year_start_month` other than 1 the
model year differs from the calendar year (a model year is named by the
calendar year it ends in).

## Details

**Standard errors** are in table units. Where the table value is a
transform of the engine's parameter (a log, a rate per step, a
selectivity slot) `se_method` is `"delta"`: the engine standard error
times the slope of the transform (`exp(p) s` for a log, `s` for a
selectivity location, and so on; CONFIG-SPEC 5.12a). `"direct"` marks a
value that needs none (a deviation, for example). Rows of random effects
(`effect = "random"`) are predictions, not estimates: the value is the
mode of the random effects and the standard error is the standard error
of prediction of `RTMB::sdreport()`'s random block (`diag.cov.random`),
which includes the uncertainty of the fixed effects (an `sdreport` you
give that was made with `ignore.parm.uncertainty = TRUE` does not).

The standard error belongs to `estimate`, the back-transformed value:
for a log-transformed parameter `estimate` is the exponential of the
engine's estimate, so it estimates a median rather than a mean, and no
bias correction is applied. A deviation is reported as the deviation
itself (log scale), before bias adjustment, not as recruitment.
`catchability` is the centred q (see
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md)).
An estimated width the grid cannot inform is reported once, by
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
