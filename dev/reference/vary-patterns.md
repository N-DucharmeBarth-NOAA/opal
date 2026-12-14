# Patterns for vary()

Constructors of the `by` argument of
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md).
Each returns an `opal_by` object and writes nothing;
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
writes the rows.

## Usage

``` r
by_blocks(breaks)

by_seasons()

by_devs(type = "iid", years = NULL, effect = "fixed")

by_mirror(of)

by_partitions(groups)

# S3 method for class 'opal_by'
print(x, ...)
```

## Arguments

- breaks:

  Model years at which a new block starts, increasing, after the first
  model year and up to the last.

- type:

  `"iid"`, `"random_walk"`, `"ar1"`, or `"none"` to remove deviations.

- years:

  Model years with deviations; `NULL` for every year.

- effect:

  `"fixed"` (penalised) or `"random"` (integrated out).

- of:

  The target (fleet, index or pool) whose versions to use.

- groups:

  Partition groups (see
  [`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md)).

- x:

  An `opal_by` object.

- ...:

  Unused.

## Value

An `opal_by` object.

## Details

- `by_blocks(breaks)`: time blocks starting at model years `breaks` (the
  first year of each block after the first); one version per block.

- `by_seasons()`: one version per step within the model year (e.g. four
  quarterly versions when `dt = 0.25`).

- `by_devs(type, years, effect)`: deviations on the target's versions,
  one per step (in `years` only, when given).

- `by_mirror(of)`: the target uses the versions of another target.

- `by_partitions(groups)`: one version per partition group.

## See also

[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)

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
[`weights.opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md)

## Examples

``` r
by_blocks(c(1990, 2005))
#> <opal_by> blocks from 1990, 2005
by_seasons()
#> <opal_by> one version per step in the year
by_mirror("longline")
#> <opal_by> mirror of 'longline'
```
