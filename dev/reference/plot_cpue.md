# Plot CPUE

Plot observed and predicted CPUE by season and fishery.

## Usage

``` r
plot_cpue(data, object = NULL, labels = NULL, relative = NULL, colours = NULL)
```

## Arguments

- data:

  An `opal_obj`, legacy `opal_fit`, or model data list; or a list of
  `opal_obj`s or fits to compare (with `labels`).

- object:

  Optional for Opal objects. The AD object created using `MakeADFun`.

- labels:

  Optional labels for several models, when `data` is a list of Opal
  objects. Panels are one for each index and month of the year over the
  union of the models' indices and calendar times, so a model is drawn
  where it has values (partly overlapping years, or an index that only
  some models have, are fine, in any order); models of different step
  lengths stop with an error. A model whose index names all differ and
  that split the year (one index for each quarter, as a 0.2.0 model is
  imported) is drawn as the first model's series by month of the year,
  with a message; the first model's names are kept, so put the model
  whose names you want first. The observations are drawn once, from the
  first model that has them, and each model's predicted line has its own
  colour (mapped by label). The default is `"Predicted"` for one model.

- relative:

  Show each series (index and season) relative to its mean: one divisor
  for each panel, the mean of its observed values over the union of the
  models' times, divides the observations and every model's predictions
  in it, so 1 is the average. Models that share the index name are taken
  to be in the same units and are never rescaled (a sensitivity run with
  a revised index keeps its level). A model whose series were mapped
  onto the index (a 0.2.0 model's quarterly indices) is put in the units
  of the models before it by the ratio of the observations at the times
  they share, and the message says so. The default is `TRUE` for several
  models and `FALSE` for one, in the data's units.

- colours:

  Optional named vector of colours, labels to colours. The default maps
  the brand palette to the labels by position; give `colours` to keep
  each model's colour when plotting a subset of the models. Pass the
  same vector to
  [`plot_biomass_spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_biomass_spawning.md),
  [`plot_recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_recruitment.md)
  and `plot_cpue()`.

## Value

A `ggplot2` object.

## Details

For a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
the time axis is calendar time (the configuration's start year and `dt`)
and the panels are named from the configuration's indices and seasons.
Objects of opal 0.2.0 (and legacy fits) plot as before, with the
engine's steps as years and numbered panels.

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
#> Warning: The opal_model implementation checksum differs from the saved fit. The saved fit used opal 0.1.5; the current version is 0.2.3.
plot_cpue(assessment)
#> Warning: The model implementation checksum differs from the saved object.
#> Warning: The model implementation checksum differs from the saved object.
#> Warning: Unknown or uninitialised column: `season`.
```
