# Add process error to a quantity

`process_error()` adds deviations to every version of a varying quantity
(selectivity, catchability, growth, natural mortality, ...), as random
effects by default, or survival deviations on numbers at age (quantity
`"survival"`). It is
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
with
[`by_devs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
for every target at once, with the deviations' SD fixed at `sigma` or
estimated.

## Usage

``` r
process_error(cfg, quantity, type = "iid", effect = "random", sigma = NULL)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- quantity:

  A versioned quantity (CONFIG-SPEC section 7.2) or `"survival"`.

- type:

  `"iid"`, `"random_walk"`, `"ar1"` or `"none"`.

- effect:

  `"random"` (integrated out) or `"fixed"` (penalised).

- sigma:

  SD of the deviations on the quantity's estimation scale; `NULL` starts
  it at 0.2, estimated when `effect = "random"`.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `versions`: `deviation` = `type` and `effect` of every version of the
  quantity; for `"survival"` without a version, version `"base"` (form
  `"none"`) and its `version_map` row (target `NA`, every step, group
  `"all"`).

- `parameters`, per version: `<quantity>_deviation` (one per step,
  `index` = step, `init` 0, estimated, `random` = `effect == "random"`)
  and one `<quantity>_deviation_sd` (`init` `sigma`, fixed; or, when
  `sigma` is `NULL`, `init` 0.2, estimated for random effects and fixed
  for penalised ones), replacing existing deviation rows.
  `type = "none"` removes them.

Deviations on varying quantities run from stage 5; survival deviations
and random effects beyond recruitment deviations are not scheduled.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md),
[`setting()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/setting.md),
[`spawning()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/spawning.md),
[`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md),
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md),
[`vary-patterns`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
[`weights.opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md)

## Examples

``` r
# `year` is the calendar year; timing within it is `month` or `season`.
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg <- process_error(cfg, "catchability", sigma = 0.1)
cfg$versions[cfg$versions$quantity == "catchability", ]
#>       quantity       version      form basis deviation effect origin
#> 3 catchability longline_cpue estimated  <NA>       iid random   user
```
