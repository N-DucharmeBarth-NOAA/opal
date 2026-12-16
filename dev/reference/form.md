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

  The form, e.g. `"logistic"`, `"double_normal"`, `"double_richards"`,
  `"fixed"`, `"none"`, `"richards"`, `"cessation"`.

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
    `selectivity`, `index` 1-6 (the engine's slots), `init` 0 (double
    normal: slots 5-6 at -9, with bounds -10 to 7 so the start is
    inside), estimated: logistic slots 1-2, double normal 1-4, double
    Richards 1, 2, 4 and 5; `"fixed"` (values given): one
    `selectivity_at_age` row per age class (setting `n_age`), or one
    `selectivity_at_length` row per model length bin (the length grid),
    `init` 1, fixed, when that setting exists; `"none"`: no rows. A form
    other than `"none"` also sets the other selectivity component to
    `"none"` (when it is active), and removes its rows, for the target
    and every fleet sharing the changed version (stage 1a runs one
    component per fleet; the same rule applies after
    [`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md)
    with
    [`by_mirror()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary-patterns.md)).
    When that component's version is active and shared with other fleets
    (a mirror), the shared version is not changed: the target gets its
    own version (named after it, form `"none"`) in its `version_map`
    rows, with a message;

  - catchability: `"estimated"`: `catchability` at the index's scale
    (the geometric mean of its values; bounds 0.001 to 10 times it),
    estimated; `"analytic"`: no rows;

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
dat <- opal_data(
  fleets = data.frame(fleet = c("longline", "purse_seine"),
                      type = "fishery", units = "t"),
  catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
                     year = rep(2001:2003, 2),
                     value = c(120, 135, 110, 50, 60, 55), units = "t"))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): selectivity normal SD 2. Change them with priors().
cfg <- form(cfg, "selectivity_length", "longline", "double_normal")
cfg <- form(cfg, "selectivity_age", "purse_seine", "logistic")
cfg$versions[1:4, ]
#>             quantity     version          form basis deviation effect  origin
#> 1 selectivity_length    longline double_normal  <NA>      none  fixed    user
#> 2 selectivity_length purse_seine          none  <NA>      none  fixed    user
#> 3    selectivity_age    longline          none  <NA>      none  fixed default
#> 4    selectivity_age purse_seine      logistic  <NA>      none  fixed    user
cfg$parameters[cfg$parameters$parameter == "selectivity",
               c("quantity", "version", "index", "init", "estimate")]
#>              quantity     version index init estimate
#> 1  selectivity_length    longline     1    0     TRUE
#> 2  selectivity_length    longline     2    0     TRUE
#> 3  selectivity_length    longline     3    0     TRUE
#> 4  selectivity_length    longline     4    0     TRUE
#> 5  selectivity_length    longline     5   -9    FALSE
#> 6  selectivity_length    longline     6   -9    FALSE
#> 13    selectivity_age purse_seine     1    0     TRUE
#> 14    selectivity_age purse_seine     2    0     TRUE
#> 15    selectivity_age purse_seine     3    0    FALSE
#> 16    selectivity_age purse_seine     4    0    FALSE
#> 17    selectivity_age purse_seine     5    0    FALSE
#> 18    selectivity_age purse_seine     6    0    FALSE
```
