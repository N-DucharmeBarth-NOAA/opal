# Plot an objective profile

Plot an objective profile

## Usage

``` r
plot_opal_profile(x, name = "profile", names = NULL)
```

## Arguments

- x:

  An Opal object with a stored profile.

- name:

  Name of the stored profile.

- names:

  `"readable"` or `"internal"` names and values of a profile on the new
  engine; by default those that
  [`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
  was called with.

## Value

A ggplot. Failed conditional fits are shown as crosses when their
objectives are available; errors remain in the stored table.

## See also

Other assessment sensitivity:
[`opal_grid()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid.md),
[`opal_grid_draws()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_draws.md),
[`opal_grid_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_grid_mcmc.md),
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md)
