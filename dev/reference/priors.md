# Set priors on parameters

`priors()` writes the prior columns of matched rows of `cfg$parameters`
(CONFIG-SPEC section 5.9): `prior`, `prior_par1`, `prior_par2` and
`prior_lambda`. Rows are matched by `parameter` and, when given, by
`quantity`, `version`, `target`, `group` and `index`; vectors of `par1`,
`par2` or `lambda` apply to the matched rows in table order.

## Usage

``` r
priors(
  cfg,
  parameter,
  target = NULL,
  version = NULL,
  prior,
  par1 = NULL,
  par2 = NULL,
  lambda = 1,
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

- prior:

  `"none"`, `"normal"`, `"lognormal"`, `"student"` or `"beta"`.

- par1, par2:

  Prior parameters in table units: one value, or one per matched row.
  `par1 = "init"` centres each row's prior on its `init`.

- lambda:

  Prior weight, `>= 0` (one, or one per matched row).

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

Priors are in table units (fishery terms): normal (mean, SD), lognormal
(median, SD of log), student (location, scale; 3 df) or beta (mean,
precision). A log-transformed parameter (e.g. `catchability`, `B0`,
growth rates) takes only a lognormal prior (a normal prior on its
estimation scale);
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) rejects other combinations.

**Rows written:** `parameters`: `prior`, `prior_par1`, `prior_par2`,
`prior_lambda` and `origin = "user"` of the matched rows.
`prior = "none"` sets `prior_par1` and `prior_par2` to `NA`.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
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
# opal 0.2.0's default prior on q: normal on log(q), SD 1.5, centred on
# the start value.
cfg <- priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5)
cfg$parameters[1, c("parameter", "init", "prior", "prior_par1", "prior_par2")]
#>     parameter init  prior prior_par1 prior_par2
#> 1 selectivity    0 normal          0          2
```
