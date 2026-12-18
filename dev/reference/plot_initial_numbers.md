# Plot initial numbers

Plot initial population numbers by age.

## Usage

``` r
plot_initial_numbers(data, object = NULL)
```

## Arguments

- data:

  An `opal_obj`, legacy `opal_fit`, or model data list.

- object:

  Optional for Opal objects. The AD object created using `MakeADFun`.

## Value

A `ggplot2` object.

## Details

Numbers are shown in millions of fish; a configured model's count units
(`count_units`, `"1000s"` by default) are converted. Age is in years for
a model built with
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md),
in the engine's age classes for the others.
