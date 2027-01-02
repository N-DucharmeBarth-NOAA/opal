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
  name = "profile",
  names = c("readable", "internal")
)
```

## Arguments

- x:

  A fitted `opal_obj`.

- parameter:

  Name of a parameter block, on its stored scale. For a fit of the new
  engine (`opal_setup(engine = "event_walk")`) the name of one estimate,
  its `label` in
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
  such as `"B0"`, `"recruitment_deviation[2003]"` or `"longline:l50"`;
  with `names = "internal"` the name of the engine's vector, such as
  `"log_B0"`.

- values:

  Distinct finite profile values on that scale. On the new engine in the
  unit that
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  gives, such as tonnes; with `names = "internal"` on the scale of the
  engine, such as the logarithm.

- element:

  One-based element within the block, in R column order. On the new
  engine only with `names = "internal"`: a readable name is that of one
  estimate.

- fit_args:

  Named arguments passed to
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).

- name:

  Name of the stored result.

- names:

  For a fit of the new engine: `"readable"`, the default, or
  `"internal"` names of parameters. The values belong to the name:
  tonnes for `"B0"`, a logarithm for `"log_B0"`. It holds for what you
  give, for the messages and for the results, but these can be shown
  either way: see `names` of
  [`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md)
  and
  [`plot_opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_opal_profile.md).
  All names are in
  [`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md).
  A fit of the engine of opal 0.2.0 has internal names only.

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

On the new engine (`opal_setup(engine = "event_walk")`) the components
are the terms of `opal_report()$objective_terms`. The conditional fits
are stored without the configuration, which is that of `x`;
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md)
gives them whole. In such a fit `pinned$at` has what is held, by name,
value and unit. It keeps its prior, its density and its bias adjustment,
as in `x`. When several rows of the configuration share the estimate,
any of their names holds them all, and a message says so. The
configuration of such a fit, `config`, does not say that they are held.
A message says when a point has a lower objective than `x`, whose fit is
then not at its optimum, or when no value could be fitted.

A conditional fit passes when the optimiser converged, the maximum
absolute gradient of the parameters not held at a bound
(`max_gradient_kkt`, as in
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
is at most `1e-3`, and
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)
passes. The table also reports `max_gradient`, the maximum over all
parameters. The optimiser often stops with a larger gradient in a model
with many parameters. On the new engine
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
then takes Newton steps by itself; for the engine of opal 0.2.0
`fit_args = list(newton_steps = 5)` brings it down. With random effects
there are none.

## See also

Other assessment sensitivity:
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md),
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md),
[`opal_grid_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_mcmc.md),
[`plot_opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_opal_profile.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# A fit of the new engine: names and units of opal_estimates().
opal_estimates(fit)[, c("label", "estimate", "unit")]
fit <- opal_profile(fit, "B0", c(500, 600, 700))
opal_derived(fit, "profile")$table
plot_opal_profile(fit)
# The same profile by internal name, and one that was asked for in this form.
opal_derived(fit, "profile", names = "internal")$table
fit <- opal_profile(fit, "rdev_est", c(-0.2, 0, 0.2), element = 3, names = "internal")
} # }
```
