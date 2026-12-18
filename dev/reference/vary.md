# Vary a quantity: blocks, seasons, deviations, mirrors, partitions

`vary()` writes the versions of a quantity that a target uses and the
map saying which version applies at each step and partition (CONFIG-SPEC
sections 5.5 and 5.6): time blocks, seasonal versions, deviations, a
mirror of another target, or partition-specific versions. Each pattern
is rows of `cfg$versions`, `cfg$version_map` and `cfg$parameters`, which
can also be edited directly.

## Usage

``` r
vary(cfg, quantity, target = NULL, by)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- quantity:

  A versioned quantity (CONFIG-SPEC section 7.2), e.g.
  `"selectivity_length"`, `"catchability"`, `"natural_mortality"`.

- target:

  The fleet (selectivity), index series (catchability) or pool
  (stock-recruit); `NULL` for population quantities. With
  [`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
  several targets may be given: each mirrors `of`, as repeated calls do.

- by:

  A pattern:
  [`by_blocks()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
  [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
  [`by_devs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
  [`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
  or
  [`by_partitions()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md).

## Value

The configuration.

## Details

**Rows written** (origin `"user"`). The target's *base version* is the
version of its `version_map` row for group `"all"` with `step = NA`,
else of its first row. New versions copy the base version's `versions`
row and its `parameters` rows (deviation rows included), renamed. A
version that no `version_map` row uses any more is removed, with its
`parameters` rows.
[`by_blocks()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
[`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
and
[`by_partitions()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)
need a target that uses one version of its own (not several, not shared
by a mirror); they name new versions after the target (`<name>`; the
base version's name for a population quantity), and combining patterns
is a direct edit of `version_map`.

- `by_blocks(breaks)`: versions `"<name>_<first year of the block>"`,
  one per block; the target's group-`"all"` rows of `version_map` are
  replaced by one row per step.

- [`by_seasons()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md):
  versions `"<name>_s<k>"`, `k` the step within the year; one
  `version_map` row per step.

- `by_partitions(groups)`: versions `"<name>_<group>"`; the target's
  rows for those groups are replaced by one row per group (`step = NA`).
  The group-`"all"` rows stay as the default for other partitions.

- `by_mirror(of)`: the target's rows are replaced by copies of `of`'s
  rows (every group and step), so both use the same versions; the
  target's own versions are removed when nothing else uses them. For
  selectivity, when the mirrored version is active the target's other
  component is switched off, as
  [`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md)
  does (stage 1a runs one component per fleet).

- `by_devs(type, years, effect)`: `deviation` and `effect` of every
  version the target uses, and per version `<quantity>_deviation` rows
  (one per step in `years`, `index` = step, `init` 0, estimated,
  `random` = `effect == "random"`) and one `<quantity>_deviation_sd` row
  (0.2; estimated for random effects, fixed for penalised (`"fixed"`)
  ones), replacing existing deviation rows.

On this version of the engine a quantity has one version per target and
no deviations (except mirrors, which run); other patterns are kept and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) reports the stage that adds them (stage 5 selectivity, stage 8
catchability, growth and M).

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
[`vary-patterns`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md),
[`weights.opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md)

## Examples

``` r
# `year` is the calendar year; timing within it is `month` or `season`.
dat <- opal_data(
  fleets = data.frame(fleet = c("longline", "purse_seine"),
                      type = "fishery", units = "t"),
  catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
                     year = rep(2001:2003, 2),
                     value = c(120, 135, 110, 50, 60, 55), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#> Catch of 'longline' and 'purse_seine' is reported for periods that span more than one step; split across the steps by month share. Edit the catch shares in `timing` to change this.
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' and 'purse_seine' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
# Quarterly catchability of the longline index.
cfg <- vary(cfg, "catchability", "longline_cpue", by = by_seasons())
cfg$versions[cfg$versions$quantity == "catchability", ]
#>       quantity          version      form basis deviation effect origin
#> 5 catchability longline_cpue_s1 estimated  <NA>      none  fixed   user
#> 6 catchability longline_cpue_s2 estimated  <NA>      none  fixed   user
#> 7 catchability longline_cpue_s3 estimated  <NA>      none  fixed   user
#> 8 catchability longline_cpue_s4 estimated  <NA>      none  fixed   user
# The purse seine uses the longline's selectivity.
cfg <- vary(cfg, "selectivity_length", "purse_seine", by = by_mirror("longline"))
cfg$version_map[cfg$version_map$quantity == "selectivity_length", ]
#>             quantity      target step month group  version  origin
#> 1 selectivity_length    longline   NA    NA   all longline default
#> 2 selectivity_length purse_seine   NA    NA   all longline    user
# Several fleets mirror one.
dat3 <- opal_data(
  catch = data.frame(fleet = rep(c("a", "b", "c"), each = 3), year = rep(2001:2003, 3),
                     value = c(120, 135, 110, 50, 60, 55, 30, 20, 25), units = "t"))
cfg3 <- opal_config(dat3, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: no selectivity rows for 'a', 'b' and 'c' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
cfg3 <- vary(cfg3, "selectivity_length", c("b", "c"), by = by_mirror("a"))
cfg3$version_map[cfg3$version_map$quantity == "selectivity_length", ]
#>             quantity target step month group version  origin
#> 1 selectivity_length      a   NA    NA   all       a default
#> 2 selectivity_length      b   NA    NA   all       a    user
#> 3 selectivity_length      c   NA    NA   all       a    user
```
