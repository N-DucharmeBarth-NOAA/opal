# Set the spawning contribution of a partition group

`spawning()` writes the row of `cfg$spawning` for one partition group
and spawning pool (CONFIG-SPEC section 5.8): what the group contributes
(`"spawning_potential"` or `"mature_biomass"`) and its share of the
group's output in that pool.

## Usage

``` r
spawning(
  cfg,
  pool = "stock",
  group = "all",
  fraction = NULL,
  output = "spawning_potential",
  share = 1
)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- pool:

  Spawning pool name.

- group:

  Partition group contributing.

- fraction:

  Spawning fraction of the step, in `[0, 1]`; `NULL` leaves the pool's
  timing rows unchanged.

- output:

  `"spawning_potential"` or `"mature_biomass"`.

- share:

  Share of the group's output in this pool.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `spawning`: the row of (`group`, `pool`), replaced or added.

- `timing`: with `fraction`, the pool's spawning rows are replaced by
  one row with `step = NA` (as
  [`timing()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/timing.md)).

- `timing`: for a pool new to `cfg$spawning` without `fraction` and with
  no spawning rows, one row with `fraction = 1` (the step boundary after
  ageing, as
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)'s
  pool).

- `versions`, `version_map`: for a pool new to `cfg$spawning`, its
  stock-recruit version (named after the pool, form `"beverton_holt"`)
  and one `version_map` row (every step, group `"all"`).

A new pool also needs a settlement row: call
[`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md)
for it, or
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) reports the pool (`setup_reference`).

The shares of a group sum to 1 over pools;
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) checks them. Several pools and spawning fractions other than 1
run from stage 7.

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
cfg <- spawning(cfg, output = "mature_biomass")
cfg$spawning
#>   group  pool         output share origin
#> 1   all stock mature_biomass     1   user
```
