# Sample accepted members of an assessment grid

Sample accepted members of an assessment grid

## Usage

``` r
opal_grid_mcmc(grid, ...)
```

## Arguments

- grid:

  An `opal_grid` returned by
  [`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md).

- ...:

  Arguments passed to
  [`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md).
  Use an explicit seed.

## Value

The grid with updated models and a `mcmc_passes` summary column. Failed
fits are skipped, and failed sampling attempts remain in each model. A
model in which nothing is estimated has no posterior: it is skipped with
a message, and
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md)
then stops. An error in one member is a warning when an earlier member
was sampled, whose draws are kept.

## Details

The draws are only in the returned grid, not in the checkpoints of
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md):
a run that is interrupted loses those of every member. For a long run
sample the members one by one with
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
and save each with
[`opal_save()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md).

## See also

Other assessment sensitivity:
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md),
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md),
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md),
[`plot_opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_opal_profile.md)
