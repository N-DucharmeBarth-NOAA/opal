# Profile an assessment parameter

Fixes a scalar parameter or a mapped parameter group at each supplied
value, then re-optimises the remaining parameters using the usual
two-pass fit.

## Usage

``` r
opal_profile(
  x,
  parameter,
  values,
  element = 1L,
  fit_args = list(),
  name = "profile"
)
```

## Arguments

- x:

  A fitted `opal_obj`.

- parameter:

  Name of a parameter block, on its stored scale.

- values:

  Distinct finite profile values on that scale.

- element:

  One-based element within the block, in R column order.

- fit_args:

  Named arguments passed to
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).

- name:

  Name of the stored result.

## Value

An updated object containing a table, component contributions,
conditional fits, and failed-point messages, accessible with
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md).

## Details

This profiles the complete penalised objective, including priors and
process penalties; it is a likelihood profile only when those terms are
absent. Fixed effects can be profiled in a Laplace model, but random
effect blocks cannot. Shared map elements are fixed together. The
original fit is the reference; a negative objective difference indicates
that a conditional fit improved on it. Failed points are never
interpolated. Observed catch that is NA, NaN or infinite in `x` is an
error of class `opal_data_catch_invalid`, raised once before any point
(see
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)).

The penalty for catch that cannot be taken adds the harvest rates of all
fleets in a time step, also when they catch different ages, so in a
profile of `log_B0` it, and not the data, can set the lower limit
(#351).

The conditional fits are comparable with the original fit:

- With `lambdas$prior_mapped_only = TRUE`, prior weights are resolved
  once against the original map, so the profiled element keeps its prior
  and the objective difference is 0 at the fitted value. Fixing the
  profiled element does not remove its prior.

- Profile fits use a single phase: the phase plan of `x` (see
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md))
  is not used, since it would name an element that the conditional map
  fixes. Each conditional fit starts from the fitted values of `x`.

A conditional fit passes when the optimiser converged, the maximum
absolute gradient of the parameters not held at a bound
(`max_gradient_kkt`, as in
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
is at most `1e-3`, and
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
passes. The table also reports `max_gradient`, the maximum over all
parameters.

## See also

Other assessment sensitivity:
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md),
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md),
[`opal_grid_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_mcmc.md),
[`plot_opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_opal_profile.md)
