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
  group = NULL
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

  Elements (column `index`); `NULL` matches any.

- quantity:

  Quantity (e.g. `"selectivity_length"` or `"selectivity_age"`, which
  share the parameter name `"selectivity"`); `NULL` matches any.

- group:

  Partition group; `NULL` matches any.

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
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it).
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log), selectivity normal SD 2. Change them with priors().
cfg <- parameter_values(cfg, "catchability", init = 0.5, lower = 0.01, upper = 5)
cfg <- parameter_values(cfg, "recruitment_deviation", estimate = FALSE)
cfg$parameters[1:2, c("parameter", "version", "index", "init", "lower", "upper", "estimate")]
#>     parameter  version index init lower upper estimate
#> 1 selectivity longline     1    0    -7     7     TRUE
#> 2 selectivity longline     2    0    -7     7     TRUE
```
