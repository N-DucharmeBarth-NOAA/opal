# Get bundled model data

Loads one of the packaged opal model data objects. This replaces the
legacy data-construction helper, which depended on historical raw inputs
that are no longer bundled with the package.

## Usage

``` r
get_data(
  model = c("opal_baseline", "opakapaka", "wcpo_bet"),
  include_parameters = FALSE
)
```

## Arguments

- model:

  Character model identifier. Supported values are `"opal_baseline"`,
  `"opakapaka"`, and `"wcpo_bet"`. Aliases `"baseline"`, `"opaka"`, and
  `"bet"` are also accepted.

- include_parameters:

  Logical; if `TRUE`, return a list with both `data` and matching
  initial `parameters`.

## Value

A data list ready for
[`opal_model`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_model.md),
or a list with elements `data` and `parameters` when
`include_parameters = TRUE`.

## Details

`"opal_baseline"` is the WCPFC SC22 retained bigeye model. Its
parameters are the stored estimates, and its refit needs the SC22
bounds, which are not returned here (see
[`opal_baseline_bounds`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_bounds.md)).
Building it with `opal_obj(data, model = "baseline")`, a map or bounds
that are not supplied are `opal_baseline_map` and
`opal_baseline_bounds`, also after
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
changes the parameters. For an object built from the lists, set the
bounds with `opal_update(x, bounds = opal_baseline_bounds)`; with random
effects, drop the random blocks' entries from the bounds first (for
example `!names(opal_baseline_bounds$lower) %in% random`), or let
`model = "baseline"` set them.
