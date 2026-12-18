# Split the population into partitions

`partition()` writes `cfg$partitions` and `cfg$partition_groups`
(CONFIG-SPEC section 5.3): one partition per combination of the levels
given (sex, area, growth morph), and one partition group per level, so
that tables can address "all females" or "the north area".

## Usage

``` r
partition(cfg, sex = NULL, areas = NULL, morphs = NULL)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- sex:

  `TRUE` for `"female"` and `"male"` (or a subset of them); `NULL` or
  `FALSE` for no split by sex.

- areas:

  Area names; `NULL` for one area.

- morphs:

  Growth-morph names; `NULL` for one morph.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `partitions`: replaced by one row per combination, named by its levels
  joined with `"_"` (e.g. `"female_north"`); with no levels, the single
  partition `"all"`. Level names that give the same partition name (e.g.
  areas `"north_east"` and `"north"` with morphs `"small"` and
  `"east_small"`) are an error.

- `partition_groups`: replaced by group `"all"` (every partition) and
  one group per level, named by the level (e.g. `"female"`, `"north"`),
  holding the partitions with that level.

Rows of other tables that name groups are not changed;
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) checks them. Sex partitions run from stage 11a, areas from 11b,
morphs are not scheduled.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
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
cfg <- partition(cfg, sex = TRUE, areas = c("north", "south"))
cfg$partitions
#>      partition    sex  area morph natal_origin origin
#> 1 female_north female north  <NA>         <NA>   user
#> 2   male_north   male north  <NA>         <NA>   user
#> 3 female_south female south  <NA>         <NA>   user
#> 4   male_south   male south  <NA>         <NA>   user
cfg$partition_groups
#>     group    partition origin
#> 1     all female_north   user
#> 2     all   male_north   user
#> 3     all female_south   user
#> 4     all   male_south   user
#> 5  female female_north   user
#> 6  female female_south   user
#> 7    male   male_north   user
#> 8    male   male_south   user
#> 9   north female_north   user
#> 10  north   male_north   user
#> 11  south female_south   user
#> 12  south   male_south   user
```
