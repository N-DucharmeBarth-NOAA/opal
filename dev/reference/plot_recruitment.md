# Plot recruitment

Plot recruitment by year, for one or several models.

## Usage

``` r
plot_recruitment(data, object = NULL, labels = NULL, colours = NULL)
```

## Arguments

- data:

  An `opal_obj`, legacy `opal_fit`, or model data list; or a list of
  `opal_obj`s or fits to compare (with `labels`).

- object:

  Optional for Opal objects. The AD object created using `MakeADFun`.

- labels:

  Optional labels for several models, when `data` is a list of Opal
  objects. Colours are mapped by label, so the same `labels` give a
  model the same colour as in
  [`plot_biomass_spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_biomass_spawning.md).

- colours:

  Optional named vector of colours, labels to colours (see
  [`plot_cpue()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_cpue.md)).

## Value

A `ggplot2` object.

## Details

For a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
the time axis is calendar time (the configuration's start year and
`dt`). Objects of opal 0.2.0 (and legacy fits) plot as before, with the
engine's steps as years.
