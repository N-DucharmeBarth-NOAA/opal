# Plot harvest rate

Plot harvest rate by year, season, and age.

## Usage

``` r
plot_hrate(data, object = NULL, years = NULL, ...)
```

## Arguments

- data:

  An `opal_obj`, legacy `opal_fit`, or model data list.

- object:

  Optional for Opal objects. The AD object created using `MakeADFun`.

- years:

  Optional years to show. The default plots every model year from the
  first catch year onwards. For a configured model the years are
  calendar years, and every step that starts in one of them is shown.

- ...:

  Options passed to `geom_density_ridges`.

## Value

A `ggplot2` object.

## Details

For a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
the time axis is calendar time (the configuration's start year and `dt`)
and age is in years. Objects of opal 0.2.0 (and legacy fits) plot as
before, with the engine's steps as years and age classes.
