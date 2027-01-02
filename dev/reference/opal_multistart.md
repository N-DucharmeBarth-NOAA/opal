# Fit an Opal assessment from several starting points

Fits an assessment from each of several starts with
`opal_fit(x, start = )`, tabulates where each fit ended, groups the end
points into distinct minima, and returns the best fit.

## Usage

``` r
opal_multistart(
  x,
  starts,
  ...,
  summarise = NULL,
  tolerance = 1e-04,
  summarise_tolerance = NULL,
  keep = c("best", "minima", "all"),
  verbose = getOption("opal.verbose", 0L)
)
```

## Arguments

- x:

  An `opal_obj`.

- starts:

  A list of starts as for `opal_fit(start = )`, such as from
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md).
  Unnamed elements are labelled `start_<i>`.

- ...:

  Arguments passed to
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  (not `start` or `verbose`).

- summarise:

  Optional function of a fitted `opal_obj` returning a named numeric
  vector of quantities to tabulate (e.g. B0 and terminal depletion). It
  is not called for fits that error. Its names must be unique and must
  not be a column name of `table` or `minima` (`start`, `objective`,
  `convergence`, `max_gradient`, `positive_hessian`, `check_passed`,
  `elapsed`, `minimum`, `error`, `warning`, `attach_retried`,
  `n_starts`, `delta`); a clash is an error.

- tolerance:

  Absolute objective difference within which converged end points are
  the same minimum.

- summarise_tolerance:

  Optional relative tolerance on the `summarise` columns for the same
  minimum.

- keep:

  Fits to return in `fits`: `"best"` (none besides `fit`), `"minima"`
  (the representative fit of each minimum) or `"all"` (one per start;
  `NULL` where the fit errored).

- verbose:

  Progress output: `0`, `1` or `2`; see Details. Defaults to
  `getOption("opal.verbose", 0L)`.

## Value

An `opal_multistart` list:

- `table`: one row per start: `start` (label), `objective`,
  `convergence`, `max_gradient`, `positive_hessian` and `check_passed`
  (from
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md);
  `NA` without a check), `elapsed` (seconds), `minimum`, `error`,
  `warning`, `attach_retried` and the `summarise` columns.

- `minima`: one row per minimum: `minimum`, `objective`, `n_starts`,
  `start` (the representative), `delta` (objective above the lowest
  minimum), `check_passed` and the `summarise` columns.

- `fit`: the selected fit (see Details).

- `fits`: per `keep`, named by minimum (`minimum_1`, ...) or by start.

- `settings`: `tolerance`, `summarise_tolerance`, `keep` and `selected`
  (the label of the start whose fit is `fit`).

## Details

Each start is fitted with `opal_fit(x, start = starts[i], ...)`, so
`n_passes`, `control`, `check`, `check_args` and `newton_steps` pass
through. A fit that errors is recorded in `table$error` and a warning
from it (such as a failed
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
in `table$warning`; neither is thrown.

Fits that converged ([`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
code 0) are grouped into minima, in order of objective: a fit joins the
first minimum whose representative (its lowest-objective fit) has an
objective within `tolerance` (absolute) of its own and, with
`summarise_tolerance`, every `summarise` column within that relative
tolerance. Minima are numbered from the lowest objective. Fits that did
not converge or errored have no minimum.

`fit` is the lowest-objective fit that passes
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md);
if none passes (or `check = FALSE`), the lowest-objective converged fit;
if none converged, `NULL` with a warning. It is a fit of `x` itself, as
are all fits here. On the new engine the quantities of a table `outputs`
that is not the default one are calculated for `fit` only, not for every
start.

With `verbose >= 1`, one line per start (label, objective, convergence,
check result, elapsed time); each fit is run with `verbose - 1`, so
`verbose = 2` adds
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)'s
own lines.

## See also

[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)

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
# \donttest{
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
starts <- opal_jitter(assessment, n = 2L, seed = 1L)
result <- opal_multistart(assessment, starts, newton_steps = 5L,
  summarise = function(fit) c(log_B0 = fit$fit$opt$par[["log_B0"]]))
#> All parameters are estimable
#> All parameters are estimable
#> All parameters are estimable
result
#> <opal_multistart> 3 starts, 1 minimum (objective tolerance 1e-04)
#> 
#> Minima:
#>  minimum objective n_starts    start delta check_passed    log_B0
#>        1 1832.4121        3 jitter_2     0         TRUE 8.4116253
#> 
#> Starts:
#>     start objective convergence max_gradient positive_hessian check_passed
#>     start   1832.41           0  7.32764e-12             TRUE         TRUE
#>  jitter_1   1832.41           0  5.12412e-12             TRUE         TRUE
#>  jitter_2   1832.41           0  6.34846e-12             TRUE         TRUE
#>  elapsed minimum attach_retried  log_B0
#>    1.744       1          FALSE 8.41163
#>    1.774       1          FALSE 8.41163
#>    1.775       1          FALSE 8.41163
#> 
#> Selected fit: start jitter_2 (passes opal_check()) 
summary(result$fit)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Fit check: passed  | MCMC check: not run 
# }
```
