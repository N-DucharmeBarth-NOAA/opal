# Read or change a setting

`setting(cfg, name)` returns the value of a setting of `cfg$settings`
(CONFIG-SPEC section 5.2), `NULL` when it is absent;
`setting(cfg, name, value)` changes it. `cfg$settings` holds each value
in a list column, so this is easier than a direct edit, which it equals.

## Usage

``` r
setting(cfg, name, value, target = NA_character_)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- name:

  Setting name, e.g. `"catch_method"`, `"growth_plus_group"`.

- value:

  The new value; omit to read the setting.

- target:

  `NA` (a global setting), or the fleet, quantity or pool the setting
  applies to.

## Value

With `value`, the configuration; without, the setting's value.

## Details

**Rows written:** `settings`: the row of (`name`, `target`), replaced or
added (`value` a length-one value of the setting's type; whole numbers
are stored as integers for integer settings). The settings are then
checked as
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) checks them (`setup_setting`). With `length_grid_tails` also
`parameters`: a default fecundity at age (written by
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
when a model has as many length bins as ages) is calculated again by the
new rule, unless growth or the length-weight relationship was changed
since. One that you gave or edited stays.

The calendar, age and grid settings (`dt`, `first_year`, `last_year`,
`year_start_month`, `min_age`, `n_age`, the `length_bin_*` and
`weight_bin_*` settings) and `preset` are fixed once they are set:
per-step, per-age and per-bin rows depend on them. Rebuild the
configuration with
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
to change them. One that has no row yet (e.g. `n_age` of a configuration
built without
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md))
may be set once, before rows depend on it. `config_format`, the format
of the tables, is never changed by hand.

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
setting(cfg, "growth_plus_group")
#> [1] "none"
cfg <- setting(cfg, "growth_plus_group", "ss3_approximation")
setting(cfg, "growth_plus_group")
#> [1] "ss3_approximation"
```
