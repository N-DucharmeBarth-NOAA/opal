# Set likelihood weights and composition options

[`weights()`](https://rdrr.io/r/stats/weights.html) writes columns of
`cfg$likelihood` (CONFIG-SPEC section 5.10) for a data component, its
targets and a partition group: whether the data are used, their weight
(`lambda`), the distribution, and for compositions the sample-size
adjustments, the robustifying constant, tail pooling and the composition
form. It is the `opal_config` method of
[`stats::weights()`](https://rdrr.io/r/stats/weights.html), so loading
opal masks nothing.

## Usage

``` r
# S3 method for class 'opal_config'
weights(
  object,
  component,
  target = NULL,
  group = "all",
  lambda = NULL,
  var_adjust = NULL,
  n_cap = NULL,
  distribution = NULL,
  use = NULL,
  add_to_comp = NULL,
  min_size = NULL,
  max_size = NULL,
  tails = NULL,
  form = NULL,
  length_time = NULL,
  ...
)
```

## Arguments

- object:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- component:

  `"index"`, `"length_composition"`, `"weight_composition"`,
  `"recruitment"`, `"initial_recruitment"`, `"prior"` or `"penalty"`
  (`"catch"` is reserved).

- target:

  Index series (index) or fleets (compositions); `NULL` for every row of
  the component and group. Must be `NULL` for the scalar components.

- group:

  Partition group whose data the rows cover.

- lambda:

  Likelihood weight, `>= 0`.

- var_adjust:

  Compositions: effective sample size divisor, `> 0`.

- n_cap:

  Compositions: cap on the sample size before `var_adjust` (`NA` for
  none).

- distribution:

  Index `"lognormal"`; compositions `"multinomial"`, `"dirichlet"` or
  `"dirichlet_multinomial"`.

- use:

  `FALSE` leaves the target's data out of the likelihood.

- add_to_comp:

  Compositions: constant added to proportions, `>= 0`.

- min_size, max_size:

  Compositions: lower edges of the first and last model bins kept (`NA`:
  the grid's ends).

- tails:

  Compositions: `"accumulate"` or `"truncate"`.

- form:

  Compositions: `"auto"`, `"snapshot"` or `"catch_weighted"`.

- length_time:

  Compositions: `"observation"` or `"pulse"`.

- ...:

  Not used; must be empty.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `likelihood`: the columns given, in the rows of (`component`, each
  target, `group`); a target with no row for the group gets one (with
  the component's defaults) after the component's last row.

- `parameters`: a composition `distribution` that needs a dispersion
  parameter (`"dirichlet"`, `"dirichlet_multinomial"`) adds the fleet's
  `composition_dispersion` row (`length_comp_theta` or
  `weight_comp_theta`, `target` the fleet, the row's `group`, `init` 1,
  fixed) when it has none, after the last `composition_dispersion` row
  (or at the end of the table); `"multinomial"` removes it.

The dispersion parameter is fixed at 1 by default, as opal 0.2.0's
`log_lf_tau` and `log_wf_tau` (0 on the log scale, fixed by
[`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md));
estimate it with
`parameter_values(cfg, "length_comp_theta", target = , estimate = TRUE)`.

On this version of the engine `distribution`, `n_cap`, `add_to_comp` and
`tails` take one value per composition component (equal across fleets);
`opal_setup()` (#243) rejects unequal values.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md),
[`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md),
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md),
[`spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/spawning.md),
[`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md),
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md),
[`vary-patterns`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)

## Examples

``` r
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  compositions = data.frame(fleet = "longline", type = "length", year = 2002,
                            bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
                            count = c(5, 12, 4)))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: length bins from 50 cm (the smallest lower edge), width 10 cm (the bins of every length sample's most common width fall on it), 3 bins (to 80 cm, the largest upper edge).
cfg <- weights(cfg, "length_composition", "longline", var_adjust = 2,
               distribution = "dirichlet_multinomial")
cfg$likelihood[1, c("target", "distribution", "var_adjust")]
#>     target          distribution var_adjust
#> 1 longline dirichlet_multinomial          2
cfg$parameters[cfg$parameters$quantity == "composition_dispersion", 1:7]
#>                 quantity         parameter version   target group index init
#> 7 composition_dispersion length_comp_theta    <NA> longline   all     1    1
```
