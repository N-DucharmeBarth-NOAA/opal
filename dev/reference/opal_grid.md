# Fit a reproducible grid of assessment scenarios

Fit a reproducible grid of assessment scenarios

## Usage

``` r
opal_grid(x, scenarios, directory = NULL, resume = TRUE, fit_args = list())
```

## Arguments

- x:

  A configured or fitted `opal_obj`. On the new engine
  (`opal_setup(engine = "event_walk")`) it gives the settings of the
  fits and is no scenario itself.

- scenarios:

  Named list of argument lists passed to
  [`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md).
  For an `x` of the new engine a named list of configurations; see
  Details.

- directory:

  Optional directory for per-scenario portable checkpoints. With
  `resume`, one in which nothing can be written is enough if it has the
  checkpoints of all scenarios.

- resume:

  Reuse checkpoints only when target and fitting settings match.

- fit_args:

  Named arguments passed to
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).

## Value

An `opal_grid` list with `models`, `summary`, and `settings`. Every
scenario is retained, including failures. `passes` uses the full fit
check, not just the optimiser code. Checkpoint identities include the
scientific configuration and fitting controls, including the phase plan.

## Details

On the new engine a scenario is a whole
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
object: take the configuration of `x`, `x$config`, change copies of it
with the verbs, such as
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
or [`weights()`](https://rdrr.io/r/stats/weights.html), and give them by
name. Each is set up with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md).
Of `x` only `control`, `makeadfun_args` and the metadata are used; the
phases are those of each configuration, and so is the table of outputs,
also when
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
gave `x` others. A message or warning of the set-up that several
scenarios have is given once. A scenario in which nothing is estimated
is evaluated, not fitted.

With `directory`, a scenario that was fitted before is read and not
fitted again. On the new engine it is set up again to know that it is
the same, which takes some seconds for each scenario of a large model.

## See also

Other assessment sensitivity:
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md),
[`opal_grid_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_mcmc.md),
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
[`plot_opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_opal_profile.md)

## Examples

``` r
if (FALSE) { # \dontrun{
# The new engine: three values of steepness by two weights of the index.
cfg <- x$config
scenarios <- list()
for (h in c(0.65, 0.75, 0.85)) for (w in c(0.5, 1)) {
  one <- parameter_values(cfg, "steepness", init = h, estimate = FALSE)
  one <- weights(one, "index", lambda = w)
  scenarios[[sprintf("h%.2f_w%.1f", h, w)]] <- one
}
grid <- opal_grid(x, scenarios, directory = "grid")
grid
do.call(opal_compare, grid$models)
} # }
```
