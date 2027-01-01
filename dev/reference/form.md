# Set the functional form of a quantity

`form()` sets the form of the versions of a quantity that a target uses,
for example logistic instead of double-normal selectivity for one fleet,
age-based selectivity, or Richards growth, and writes the new form's
default parameter rows (CONFIG-SPEC sections 5.5, 5.9 and 7.2).

## Usage

``` r
form(cfg, quantity, target = NULL, form, basis = NULL)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- quantity:

  A versioned quantity: `"selectivity_length"`, `"selectivity_age"`,
  `"catchability"`, `"growth"`, `"growth_variability"`,
  `"natural_mortality"`, ... (CONFIG-SPEC section 7.2).

- target:

  Fleets (selectivity), index series (catchability) or pools
  (stock-recruit); `NULL` for every target of the quantity, and for
  population quantities.

- form:

  The form. Selectivity: `"logistic"`, `"double_normal"`,
  `"double_richards"`, `"fixed"` or `"none"`; catchability:
  `"estimated"` or `"analytic"`; growth: `"von_bertalanffy"`,
  `"richards"` or `"cessation"`; growth variability: `"cv"` or `"sd"`.
  The other quantities have one form.

- basis:

  `"age"` or `"length"` for the vector forms; `NULL` leaves it.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `versions`: `form` (and `basis`, when given) of every version of
  `quantity` that the target uses in `cfg$version_map`. A target that
  uses several versions (blocks, seasons) or shares one with other
  targets (mirrors) changes them all, with a message. A population
  quantity without versions gets version `"base"` and its `version_map`
  row.

- `parameters`: the rows of those versions are replaced by the form's
  defaults:

  - selectivity (`selectivity_length`, `selectivity_age`):
    `selectivity`, `index` 1-6 (the slots of the form, by name: `slot =`
    of
    [`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
    and
    [`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md)),
    with `init`, `lower`, `upper` and the prior in the natural unit of
    each slot (a length in `length_units`, an age in years, a width, a
    shape or a probability; CONFIG-SPEC section 5.12a), which
    [`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
    converts to the engine's slots. The starts are opal 0.2.0's,
    expressed in natural units (the double normal's `start` and `end` at
    0.000123). Estimated: logistic `l50` and `l95_minus_l50`; double
    normal `peak`, `plateau_fraction`, `ascending_width` and
    `descending_width` (`start` and `end` fixed); double Richards
    `ascending_l50`, `ascending_l95_minus_l50`, `descending_offset` and
    `descending_l05_minus_l50` (`ascending_shape` and `descending_shape`
    fixed at 1). For `selectivity_age` the slots are `a50`,
    `a95_minus_a50`, `ascending_a50`, `ascending_a95_minus_a50` and
    `descending_a05_minus_a50`. Without a length grid
    (`opal_config(length_bins = )`) or, for age selectivity, without
    `n_age` (`biology(n_age = )`), no rows are written, with a message.
    `"fixed"` (values given): one `selectivity_at_age` row per age class
    (setting `n_age`), or one `selectivity_at_length` row per model
    length bin (the length grid), `init` 1, fixed, when that setting
    exists; `"none"`: no rows. A form other than `"none"` also sets the
    other selectivity component to `"none"` (when it is active), and
    removes its rows, for the target and every fleet sharing the changed
    version (stage 1a runs one component per fleet; the same rule
    applies after
    [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
    with
    [`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)).
    When that component's version is active and shared with other fleets
    (a mirror), the shared version is not changed: the target gets its
    own version (named after it, form `"none"`) in its `version_map`
    rows, with a message;

  - catchability: `"estimated"`: `catchability` at the index's scale
    (the geometric mean of its values, in the years or seasons of the
    version when
    [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
    gave the index several; with the setting
    `catchability_unit = "uncentred"` over the unfished vulnerable stock
    at the starting values; bounds 0.001 to 10 times it, with that
    setting 0.001 to 1000 times it), estimated; `"analytic"`: no rows;

  - growth and growth variability: the rows every form shares are kept;
    the parameters only the old form uses are removed, and the new
    form's are added with opal 0.2.0's starting rules where the rows
    they derive from exist, read from the version's own rows (a
    growth-variability version reads growth from the growth version of
    the same name, else the only one in use) (Richards
    `growth_richards_b` 1; cessation `growth_L0` = `growth_L1`,
    `growth_rmax` = (L2 - L1) / (A2 - A1), `growth_k_cessation` 1 per
    step, `growth_t50` the midpoint of the ages; SD at the reference
    lengths from the CVs). Parameters it cannot derive are named in a
    message;

  - vector forms (natural mortality, maturity, ...): rows kept when the
    basis is unchanged, removed (with a message) when it changes;

  - other forms: rows kept.

`form()` with the form a version already has resets its form's rows to
the defaults (with a message when there are rows to reset): all rows for
selectivity and catchability, the form's own parameters for growth and
growth variability (e.g. `growth_richards_b`; the rows every form shares
are kept, and so are form rows that have no default, such as
`growth_t50` without `n_age`). It is the way back to the defaults, and
it discards values set with
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
or
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md)
on the reset rows. Other quantities keep their rows.

A fleet that mirrors another
([`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md))
shares its versions, so `form()` on it changes the mirrored fleet too
(with a message). To change one fleet only, end the mirror first by
giving it its own version in `cfg$version_map` (and `cfg$versions`).

Selectivity starts from the compositions of the fleets that use the
version (as
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
does); under the default preset the new rows get opal 0.2.0's default
priors, centred on their starts. Forms the engine does not run yet
(fixed selectivity, two active selectivity components, analytic
catchability) are kept;
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) reports the stage that adds them.

## See also

Other configuration verbs:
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
                     value = c(120, 135, 110, 50, 60, 55), units = "t"))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: no selectivity rows for 'longline' and 'purse_seine' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
cfg <- form(cfg, "selectivity_length", "longline", "double_normal")
#> form(): selectivity version 'longline' needs the length bins to convert natural units; give them with opal_config(length_bins = ).
cfg <- form(cfg, "selectivity_age", "purse_seine", "logistic")
#> form(): selectivity version 'purse_seine' needs the age classes to convert natural units; give them with biology(n_age = ).
cfg$versions[1:4, ]
#>             quantity     version          form basis deviation effect  origin
#> 1 selectivity_length    longline double_normal  <NA>      none  fixed    user
#> 2 selectivity_length purse_seine          none  <NA>      none  fixed    user
#> 3    selectivity_age    longline          none  <NA>      none  fixed default
#> 4    selectivity_age purse_seine      logistic  <NA>      none  fixed    user
cfg$parameters[cfg$parameters$parameter == "selectivity",
               c("quantity", "version", "index", "init", "estimate")]
#> [1] quantity version  index    init     estimate
#> <0 rows> (or 0-length row.names)
```
