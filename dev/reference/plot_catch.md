# Plot catch

Plot catch by year and fishery.

## Usage

``` r
plot_catch(data, obj = NULL, plot_resid = FALSE, weight_units = NULL)
```

## Arguments

- data:

  An `opal_obj`, legacy `opal_fit`, or model data list.

- obj:

  Optional for Opal objects. The AD object created using `MakeADFun`.

- plot_resid:

  Logical; plot catch residuals instead of observed and predicted catch.

- weight_units:

  Label for weight catches, in the input data's units. Defaults to
  `data$catch_weight_units`; for a configured model the biomass unit of
  its mass and count units (e.g. `"t"`); else `"weight units"`.

## Value

A `ggplot2` object.

## Details

For a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
the time axis is calendar time (the configuration's start year and `dt`)
and fleets are named from the configuration; catch in numbers is
labelled with the count unit and catch in weight with the biomass unit.
Objects of opal 0.2.0 (and legacy fits) plot as before, with the
engine's steps as years and numbered fleets.
