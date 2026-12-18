# Add movement between areas

`move()` writes movement between areas (CONFIG-SPEC sections 5.4-5.6,
5.9, 5.12): the time of the movement in the step, a version of the
quantity `"movement"`, and one movement rate per pair of areas. Areas
come from
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md).

## Usage

``` r
move(cfg, from, to, fraction = 1, by = NULL)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- from, to:

  Areas moved from and to (recycled to pairs).

- fraction:

  Time of the movement in the step, in `[0, 1]` (1: the step boundary
  after ageing).

- by:

  `NULL`, or a pattern for
  [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
  (e.g.
  [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)).

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `timing`: the movement rows, replaced by one row
  (`process = "movement"`, `target` `NA`, `step` `NA`, `fraction`), as
  [`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md).

- `versions`, `version_map`: version `"base"` of `"movement"` (form
  `"matrix"`) and its `version_map` row (target `NA`, every step, group
  `"all"`), when movement has no version in use.

- `parameters`: one `movement` row per pair and movement version in use
  (`"base"` unless
  [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
  made others; `group` the area moved from, `target` the name of the
  area moved to, `index` the age class, 1 for a rate at every age under
  form `"matrix"`; annual rate `init` 0.1, estimated), replacing an
  existing row of the pair. Rows name both areas, so reordering the
  areas (e.g. calling
  [`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md)
  again with the areas in another order) changes nothing. Age-specific
  rates (form `"matrix_at_age"`, one row per age class) are reserved for
  stage 11b.

- with `by`, the rows
  [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
  writes for `"movement"`.

Movement runs from stage 11b.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md),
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
                     value = c(120, 135, 110), units = "t"))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
cfg <- partition(cfg, areas = c("north", "south"))
cfg <- move(cfg, from = c("north", "south"), to = c("south", "north"))
cfg$parameters[cfg$parameters$quantity == "movement", 1:9]
#>   quantity parameter version target group index init transform lower
#> 7 movement  movement    base  south north     1  0.1      none  -Inf
#> 8 movement  movement    base  north south     1  0.1      none  -Inf
```
