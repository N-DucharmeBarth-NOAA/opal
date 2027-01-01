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

**The unit of catchability.** `setting(cfg, "catchability_unit", )` also
converts the `catchability` rows of `parameters` (`init`, bounds and the
centre of a prior), and a message gives the new values. A start that
opal calculated becomes that of the new unit (see
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)).
A value that you or a fit gave is converted at the starting values of
the model, so that the predictions there stay the same; so is an
`"uncentred"` start that opal calculated before B0, the biology or
selectivity was changed. Default bounds and a default prior become those
of the new unit, also when the start has moved since. After
[`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md)
the centre of a default prior stays where it was, in either unit. So the
model has to be complete: change the unit after the biology, B0 and
selectivity. When B0 or another start is changed later, the start of
catchability, its bounds and the centre of its prior stay where they
were: `form(cfg, "catchability", index, "estimated")` calculates them
again, without a `share` label or a prior of yours.
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
says when they are far off (`opal_setup_catchability_start`), with calls
that keep these. A fixed value is not converted
(`opal_verb_catchability_fixed`): the size of the stock at the starting
values would decide it. One value for several indices is converted at
the mean of theirs, and the model changes. It cannot be `"uncentred"`
for an index in weight and one in numbers
(`opal_setup_catchability_mixed`).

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
