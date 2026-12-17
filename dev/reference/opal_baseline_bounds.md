# Opal Baseline Bounds

The SC22 bounds of the bundled WCPO bigeye tuna model: a list with
`lower` and `upper`, each a named vector in the order of the estimated
parameters (`log_B0` 12 to 22, `log_cpue_q` log(0.1) to log(10),
`rdev_y` -5 to 5, and a bound per selectivity slot). Three selectivity
slots end on their bounds.

## Usage

``` r
opal_baseline_bounds
```

## Format

An object of class `list` of length 2.

## Source

`data-raw/generate-wcpo-bet-baseline.R`

## Details

`opal_obj(opal_baseline_data, model = "baseline")` uses these bounds
when you supply none and the map is the bundled one (minus any
random-effect blocks); with another map, the defaults of
[`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md)
apply unless you supply bounds of that layout. For an object you build
from the bundled lists yourself, set them with
`opal_update(x, bounds = opal_baseline_bounds)`;
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
takes no `bounds` argument for an `opal_obj`. With random effects, drop
the random blocks' entries, for example
`keep <- !names(opal_baseline_bounds$lower) %in% random`, or let
`model = "baseline"` set the bounds.

## Examples

``` r
if (FALSE) { # \dontrun{
  # The bundled model with its map and bounds (294 estimated parameters):
  x <- opal_obj(opal_baseline_data, model = "baseline")
  # Or built from the lists, with the bounds set explicitly:
  x <- opal_obj(opal_baseline_data, opal_baseline_parameters, opal_baseline_map)
  x <- opal_update(x, bounds = opal_baseline_bounds)
  fit <- opal_fit(x, newton_steps = 5L)
} # }
```
