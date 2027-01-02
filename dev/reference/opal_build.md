# Build or access an Opal runtime objective

`opal_build()` resolves omitted parameters, maps, and bounds, then
checks that the initial objective and gradient are finite. It does not
optimise.
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
and
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
call it automatically.

## Usage

``` r
opal_build(x, silent = TRUE)

opal_rtmb(x, fresh = FALSE)
```

## Arguments

- x:

  An `opal_obj`.

- silent:

  Silence RTMB construction messages.

- fresh:

  Build an isolated objective instead of accessing the cache (which
  keeps a bounded number of runtimes; see
  [`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)).

## Value

`opal_build()` returns the updated object; `opal_rtmb()` returns a
transient RTMB objective. Use `fresh = TRUE` for isolated mutable work.

## Details

Call `opal_build()` before requesting the runtime of an unresolved
object. Use `opal_rtmb(assessment, fresh = TRUE)` for external
optimisation, simulation, profiling, or other work that mutates RTMB
state. The runtime is transient; save the assessment with
[`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md),
not the RTMB object. `opal_build()` checks an object's start once per
session.

A stored, unbuilt object whose data have no length grid gets it when it
is built, or is an error of class `opal_data_length_grid`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

`opal_build()` also rejects observed catch that is NA, NaN or infinite
(a stored object from an earlier version can hold `-Inf`) with an error
of class `opal_data_catch_invalid`. `-Inf` makes the fleet's total catch
`-Inf`, so its compositions would be predicted as if the fleet had no
catch, although its other cells still remove their catch. Correct the
cells with `opal_update(x, data = )`. So do the functions that build:
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md),
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md)
and `opal_read(rebuild = TRUE)`. Reading,
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
`opal_rtmb()`, [`summary()`](https://rdrr.io/r/base/summary.html), the
`plot_*()` functions,
[`project_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/project_selectivity.md)
(it uses selectivity only) and `opal_update(priors = , lambdas = )` do
not check it, so the stored object can still be inspected. A supplied
`bounds` whose length is not the number of estimated parameters, or
whose names (`lower` or `upper`) are in another order, is an error of
class `opal_bounds_layout`, raised when the object is built.

## Simulation

`opal_rtmb(x)$simulate()` simulates the observations. Recruitment and
initial deviations that are random effects are drawn first, from a
normal distribution with mean 0 and SD `sigma_r`, and the observations
use the drawn values; deviations fixed by the map keep their values.
Fixed-effect deviations are not drawn. The same holds for
[`rebuild_opal_object()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/rebuild_opal_object.md).

The bias adjustment is the model's: with `bias_adj_y` or
`init_bias_adj_a` at `b` below 1 (an absent `init_bias_adj_a` is 0),
mean recruitment in the simulations is above the stock-recruitment
curve, and the mean initial numbers are above their equilibrium, by a
factor `exp((1 - b) * sigma_r^2 / 2)`: 1.20 for `b` = 0 and `sigma_r` =
0.6.

Limits:

- Multinomial composition samples are drawn with their size cut to a
  whole number: a sample of 34.9 gives 34 fish, and one below 1 is
  empty. The likelihood uses the size as it is, so simulated samples
  carry less information than the data: in total 0.4% fewer fish for the
  lengths of
  [`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md),
  5.1% for those of `io_yft_data`, and 44% for the lengths and the
  weights of `opal_baseline_data`, most of whose samples are below 1.
  The Dirichlet and the Dirichlet-multinomial are not affected.

- Lambdas are not applied. With `lambdas$rec` other than 1 the objective
  implies an SD of `sigma_r / sqrt(lambda)` for `rdev_y`, but the draws
  use `sigma_r`: at a lambda of 0.25, half the implied SD. The same goes
  for `lambdas$init_rec` and `init_rdev_a`, and the observations are
  drawn from their likelihoods without the `cpue`, `lf` and `wf`
  lambdas. Penalties (`lp_penalty`) do not affect the draws either.

- A prior in `data$priors` on a random deviation block makes
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) fail. The new
  engine draws from both densities together where the prior is normal,
  and other random effects from their normal or lognormal prior.

- Random deviations that share a map level are drawn separately, not as
  one value.

- A model built directly with `RTMB::MakeADFun()` does not know which
  deviations the map fixes, so its
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) redraws those
  too.

## See also

[`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)
for the cache of runtimes.

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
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

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
runtime <- opal_rtmb(assessment, fresh = TRUE)
runtime$fn(runtime$par)
#> [1] 67665.47
```
