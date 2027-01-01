# Attach posterior draws to an Opal object

Validate and store posterior draws for the object's current
configuration. Parameter names must identify the active model layout.
Matrices contain draws in rows and named variables in columns; arrays
use iteration, chain, and variable dimensions. Use
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
to run a new sampler.

## Usage

``` r
opal_attach_mcmc(x, mcmc, settings = list(), check = TRUE, check_args = list())
```

## Arguments

- x:

  A configured or fitted `opal_obj`.

- mcmc:

  SparseNUTS output, sample matrix, or iteration-chain-variable array.

- settings:

  Named portable sampler settings.

- check:

  Run posterior diagnostics.

- check_args:

  Arguments passed to
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).

## Value

An updated `opal_obj`. Previous selected draws are retained in history.
Stored analyses of the fit, such as a profile, stay; those of the
previous draws, such as
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
do not.

## Details

A failed or unchecked import does not replace a posterior that passed
its check, if that one also passes the limits that the import was
checked with. A warning says which draws the object has; the others are
in `x$mcmc_history`. Parameter-only imports lack sampler diagnostics, so
a passing MCMC check requires richer sampler output. Full joint draws
are required for random-effect projections.

The names are those of the engine's vectors, as in `x$mcmc$par_names` of
a sampled object, and the values are on the engine's scale. On an object
set up with `opal_setup(engine = "event_walk")`, draws that opal has
stored, `y$mcmc`, are refused when `y` is another model. A matrix or an
array has only names, so opal cannot see that its draws are of a model
with other data or priors, and draws that went through
[`opal_as_tmbfit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_as_tmbfit.md)
no longer know their model. The bias adjustments of the model are stored
with the draws, which are always evaluated with them.

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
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
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
