# Starting values from a fit

`init_from()` writes the estimates of a fitted model into the `init`
column of a configuration's parameters table, so a model can be refitted
from them or changed and refitted (for example, after adding a version
of catchability). Rows the fit does not estimate keep their values.

## Usage

``` r
init_from(cfg, fit)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- fit:

  The fitted model: an
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
  with a fit (its fitted parameter list, `fit$parameters`, is used), or
  a 0.2.0 parameter list on the engine scale (as `obj$env$parList()`
  returns it).

## Value

`cfg` with `init` updated (and `origin` `"user"` on changed rows).

## Details

Call `init_from()` before changing the structure the fit was made with
(for example, before adding catchability or selectivity versions with
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)):
elements are placed as the fit's model places them, so versions added
afterwards keep their own `init` (new versions copy the values of the
version they come from).

The list form is the one of opal 0.2.0's engine, keyed by its parameter
names (`log_B0`, `par_sel`, ...). A form keyed by the parameters table's
columns follows with the stage 1b engine, whose parameters have no 0.2.0
names.

## See also

[`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md),
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                        inputs$parameters, inputs$map)
start <- inputs$parameters
start$log_B0 <- 9.5
cfg <- init_from(cfg, start)
cfg$parameters[cfg$parameters$parameter == "B0", c("parameter", "init")]
#>   parameter     init
#> 1        B0 13359.73
```
