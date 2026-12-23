# Set starting values, bounds, estimation and phases of parameters

`parameter_values()` writes `init`, `lower`, `upper`, `estimate` and
`phase` of matched rows of `cfg$parameters` (CONFIG-SPEC section 5.9),
in table units (fishery terms, see
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)).
Rows are matched as in
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md):
by `parameter` and, when given, `quantity`, `version`, `target`, `group`
and `index`; vectors apply to the matched rows in table order.

## Usage

``` r
parameter_values(
  cfg,
  parameter,
  target = NULL,
  version = NULL,
  init = NULL,
  lower = NULL,
  upper = NULL,
  estimate = NULL,
  phase = NULL,
  index = NULL,
  quantity = NULL,
  group = NULL,
  slot = NULL,
  years = NULL,
  step_in_year = NULL
)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- parameter:

  Parameter name (column `parameter`), e.g. `"catchability"` or
  `"selectivity"`.

- target, version:

  Keys of the rows (per-target or versioned parameters); `NULL` matches
  any.

- init:

  Starting (or fixed) value.

- lower, upper:

  Bounds (`-Inf`, `Inf` for none).

- estimate:

  `TRUE` to estimate, `FALSE` to fix at `init`.

- phase:

  First phase in which the element is free (`NA` is phase 1).

- index:

  Elements (column `index`); `NULL` matches any. For a step-indexed
  parameter (a quantity's deviations and `recruitment_bias_adjustment`)
  `index` is the **model step** (`cfg$calendar$step`), not a year.

- quantity:

  Quantity (e.g. `"selectivity_length"` or `"selectivity_age"`, which
  share the parameter name `"selectivity"`); `NULL` matches any.

- group:

  Partition group; `NULL` matches any.

- slot:

  Selectivity slot names of the version's form (e.g. `"peak"`,
  `c("peak", "plateau_fraction")`; case-sensitive, no duplicates),
  instead of `index`. Values given with several names are matched to the
  names in the order given. A name must exist in the form of every
  matched version. For `selectivity_age` the names are the age ones
  (`a50`, `a95_minus_a50`, `ascending_a50`, ...); the length names are
  accepted too. The values are in the slot's natural unit (a length in
  `length_units`, an age in years, a width, a shape or a probability);
  see `dev/CONFIG-SPEC.md` section 5.12a.

- years, step_in_year:

  For step-indexed parameters, instead of `index`: the model years
  (`cfg$calendar$year`) of the rows and, with `dt < 1`, the step within
  the year (`cfg$calendar$step_in_year`, `1` to `1 / dt`); `years` alone
  matches every step of the year. A year or step outside the model, a
  parameter that is not step-indexed, a deviation map other than
  `"per_step"` (see
  [`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md)),
  and `index` given with either are errors. Values given for the matched
  rows (`init`, `lower`, ...) are in table order, as with `index`, not
  paired with `years`.

## Value

The configuration.

## Details

**Rows written:** `parameters`: the columns given, and
`origin = "user"`, of the matched rows. Values are checked by
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) (e.g. `init` inside its bounds).

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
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
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg <- parameter_values(cfg, "catchability", init = 0.5, lower = 0.01, upper = 5)
cfg <- parameter_values(cfg, "recruitment_deviation", estimate = FALSE)
# Step-indexed rows by model year (`index` is the model step):
cfg <- parameter_values(cfg, "recruitment_deviation", years = 2002, estimate = TRUE)
cfg$parameters[1:2, c("parameter", "version", "index", "init", "lower", "upper", "estimate")]
#>      parameter       version index init lower upper estimate
#> 1 catchability longline_cpue     1  0.5  0.01     5     TRUE
#> 2  index_creep          <NA>     1  0.0  -Inf   Inf    FALSE
```
