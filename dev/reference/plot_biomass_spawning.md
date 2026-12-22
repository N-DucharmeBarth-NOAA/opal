# Plot spawning biomass

Plot spawning biomass or relative spawning biomass by year for one or
more model runs.

## Usage

``` r
plot_biomass_spawning(
  data_list,
  object_list = NULL,
  relative = TRUE,
  labels = NULL,
  units = "model units",
  scale = 1,
  colours = NULL
)
```

## Arguments

- data_list:

  An Opal object, list of Opal objects, or list of model data lists.

- object_list:

  Omit for Opal objects. For legacy calls, a list of RTMB objectives.

- relative:

  Logical; plot spawning biomass relative to unfished biomass.

- labels:

  Optional labels for the model runs. Colours are mapped by label, so
  the same `labels` give a model the same colour in
  [`plot_recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_recruitment.md)
  and
  [`plot_cpue()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_cpue.md).

- units:

  Label for absolute spawning output. Fecundity-based spawning output is
  not necessarily biomass; defaults to `"model units"`, or, for
  configured models that share one, the biomass unit of their mass and
  count units (e.g. `"t"`).

- scale:

  Positive divisor for absolute spawning output, default one.

- colours:

  Optional named vector of colours, labels to colours (see
  [`plot_cpue()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_cpue.md)),
  to keep each model's colour when plotting a subset.

## Value

A `ggplot2` object.

## Details

For a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
the time axis is calendar time (the configuration's start year and
`dt`). Objects of opal 0.2.0 (and legacy fits) plot as before, with the
engine's steps as years.

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
#> Warning: The opal_model implementation checksum differs from the saved fit. The saved fit used opal 0.1.5; the current version is 0.2.3.
plot_biomass_spawning(assessment, relative = FALSE, labels = "Baseline")
#> Warning: The model implementation checksum differs from the saved object.
#> Warning: The model implementation checksum differs from the saved object.
```
