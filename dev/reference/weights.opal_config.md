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
  `weight_comp_theta`, `target` the fleet, the row's `group`, `init` 1)
  when it has none, after the last `composition_dispersion` row (or at
  the end of the table); `"multinomial"` removes it.

The row added depends on the preset. Under the default preset it is
estimated with the default prior (lognormal, median 1, SD 2 of the log:
opal 0.2.0's normal(0, 2) on log theta), for the Dirichlet and the
Dirichlet-multinomial alike: the row
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes for its default Dirichlet-multinomial, so
`weights(distribution = "multinomial")` and back restores the default
model. Under the legacy preset it is fixed at 1 with no prior, as opal
0.2.0's `log_lf_tau` and `log_wf_tau` (0 on the log scale, fixed by
[`get_map()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_map.md)).
An existing row (a change between the two Dirichlet distributions, or
the same distribution again) is kept as it is. Change it with
`parameter_values(cfg, "length_comp_theta", target = , estimate = )` and
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md).

On this version of the engine `distribution`, `n_cap`, `add_to_comp` and
`tails` take one value per composition component (equal across fleets);
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) rejects unequal values.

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
#> Compositions: Dirichlet-multinomial for 'longline', with the dispersion (theta) estimated per fleet from 1, so each fleet's samples are weighted by the data (effective n = n (1 + theta) / (n + theta)). After a fit, opal_data_weights() shows each data set's weight; weights(distribution = "multinomial") restores the multinomial.
#> Defaults derived from the data: selectivity of 'longline' from its compositions (50% at the lengths where the pooled composition is half its mode, full at the mode).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): selectivity normal SD 2, length_comp_theta lognormal SD 2 (of the log). Change them with priors().
cfg <- weights(cfg, "length_composition", "longline", var_adjust = 2,
               distribution = "dirichlet_multinomial")
cfg$likelihood[1, c("target", "distribution", "var_adjust")]
#>     target          distribution var_adjust
#> 1 longline dirichlet_multinomial          2
cfg$parameters[cfg$parameters$quantity == "composition_dispersion", 1:7]
#>                  quantity         parameter version   target group index init
#> 13 composition_dispersion length_comp_theta    <NA> longline   all     1    1
```
