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
opal_estimates(fit, cfg = NULL, sdreport = NULL, max_distance = 0.01)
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
  check that the years are the fit's. A fit set up with
  `engine = "event_walk"` has its whole configuration, so there any
  other `cfg` is an error (`opal_config_mismatch`), which names the
  tables that differ. Nor can a fit without the record recognise a `cfg`
  with the same number of fleets or indices in another order (or with
  other names), so check those too.

- sdreport:

  The `RTMB::sdreport()` of the fit; `NULL` (the default) to compute it
  at the fit's estimates, with
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)'s
  Hessian (given as `hessian.fixed`; exact for fixed effects); or
  `FALSE` for no standard errors. One of other parameters, or made at
  other values of them or of those not estimated (or, with random
  effects, at other modes), is an error (`opal_estimates_argument`). One
  made with `ignore.parm.uncertainty = TRUE` gives no standard error for
  the fixed effects; those of the random effects are given, without the
  fixed effects' uncertainty, and a message says so
  (`opal_estimates_conditional_se`). Such an sdreport says nothing about
  the Hessian: a current check or opal's own computation decides that.
  Standard errors are `NA` when it cannot be computed; see **When there
  are no standard errors** for when they are withheld.

- max_distance:

  The largest distance from the optimum, in standard errors, at which
  standard errors are given: one non-negative number, `Inf` allowed. The
  default, 0.01, comes from fits of several models stopped short: within
  it nearly all standard errors were within 10% of those at the optimum,
  while beyond it some were wrong by a factor of several. A larger value
  shows them for a fit up to that far, with a warning
  (`opal_estimates_distance_override`); a smaller one is stricter. For a
  parameter the data say almost nothing about, its own standard error
  can still be wrong inside the limit.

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
  `sdreport = FALSE`), and for random effects, `at_bound` is `NA`. With
  a parameter at a bound no standard error is given (see above).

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
`catchability` is in the unit of the setting `catchability_unit`: the
centred q (no `unit`), or the uncentred one, the index per unit of the
vulnerable stock (`unit` "per t" or "per 1000s"; see
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md)).
An estimated width the grid cannot inform is reported once, by
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(message `setup_selectivity_implausible_width`); this function does not
repeat it.

## When there are no standard errors

opal gives no standard error that is not valid, unless you ask for those
of a fit short of its optimum with `max_distance`. When standard errors
are asked for (computed, or from the `sdreport` you give), **every**
`se` and `se_method` is `NA`, those of random effects included, if

- the Hessian is not positive definite (message class
  `opal_estimates_hessian`): the point is not a well-determined minimum,
  even where `RTMB::sdreport()` gives finite values for some parameters.
  A current
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  of the fit decides. Without one, the `sdreport` computed here is
  tested as
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  tests (the same Hessian, exact for fixed effects; parameters held at a
  bound with a gradient above
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)'s
  tolerance are left out). On an unchecked fit opal relies on the test
  of an `sdreport` you give (`pdHess`); run
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  to be sure;

- a parameter is held at a bound (`opal_estimates_at_bound`), by the
  rule of `at_bound`, whether or not the Hessian is positive definite:
  the fit is not at an interior optimum. The message names the
  parameters and their bounds. Fix each at its bound and refit:
  [`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
  with `init = <the bound>` (in table units, as the message prints it)
  and `estimate = FALSE`, for every row that shares the estimate; for a
  model without a configuration (the message then gives engine values)
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
  with the fitted parameters, a map made with
  [`factor()`](https://rdrr.io/r/base/factor.html) with `NA` there and
  `bounds` without it (unnamed, as the message prints them). The
  standard errors of the others are then valid, given the fixed value.
  Where `at_bound` cannot be known (`NA`), only the Hessian decides;

- the fit stopped short of its optimum, or a parameter is outside its
  bounds (`opal_estimates_not_optimum`): the largest Newton step over
  the parameters not held at a bound is more than `max_distance` (0.01)
  of that parameter's standard error. This is an estimate from the slope
  and curvature at the fitted point, and it does not detect another,
  better minimum: see
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md);

- `RTMB::sdreport()` or the Hessian fails, no finite value comes out, or
  the fit's current
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
  ended in an error (`opal_estimates_no_se`).

A fit with several of the first three problems gets each message. The
other columns, the estimates and `at_bound` included, are filled as
usual. A single `NA` with a positive-definite Hessian and no parameter
at a bound is not reported.

## See also

[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md)
for the readable and internal names of all parameters, also those that
are fixed.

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
[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
