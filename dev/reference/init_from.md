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

**Sizes.** Each element must have the size the configuration gives it
(`par_sel` a matrix of fleets x 6, or a vector of that many values read
in column order, all fleets' first slot first; `log_lf_tau`,
`log_wf_tau` and `log_init_F_f` one value per fleet; `rdev_y` one per
model step, which is one per year only when `dt = 1`; `init_rdev_a` one
per age class; the per-index elements one per catchability version,
which is one per index series unless
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
split it by season or block). The other elements are plain vectors, not
matrices. A single value is recycled to the element's whole size. Any
other size, a reshaped `par_sel`, or an element the configuration has
none of stops with an error of class `opal_legacy_shape` listing every
such element, so a fit from a model with another set of fleets (for
example, one with an index series split into mirrored fisheries) is
sliced to the configuration before it is placed, not placed into the
wrong rows.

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
