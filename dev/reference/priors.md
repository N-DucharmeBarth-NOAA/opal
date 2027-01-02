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

- prior:

  `"none"`, `"normal"`, `"lognormal"`, `"logitnormal"` (a probability on
  its logit scale: `par1` in (0, 1), `par2` the SD on the logit scale),
  `"student"` or `"beta"`. Selectivity takes `"normal"` (locations),
  `"lognormal"` (widths, offsets, shapes) and `"logitnormal"`
  (probabilities); Student and beta are reserved for it.

- par1, par2:

  Prior parameters in table units: one value, or one per matched row.
  `par1 = "init"` centres each row's prior on its `init`.

- lambda:

  Prior weight, `>= 0` (one, or one per matched row).

- index:

  Elements (column `index`); `NULL` matches any. For a step-indexed
  parameter (a quantity's deviations and `recruitment_bias_adjustment`)
  `index` is the **model step** (`cfg$calendar$step`), not a year; with
  [`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md)`(deviations = "per_year")`
  it is the number of the model year.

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
  matches every step of the year. `step_in_year` does not apply to the
  recruitment deviations of whole years. A year or step outside the
  model, a parameter that is not step-indexed, deviations of several
  settlements in a step (`"per_event"`, see
  [`recruitment()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/recruitment.md)),
  and `index` given with either are errors. Values given for the matched
  rows (`init`, `lower`, ...) are in table order, as with `index`, not
  paired with `years`.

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

A normal prior on recruitment deviations that are random effects or
sampled is a second density beside that of `sigma_r`, and on the new
engine their bias adjustment follows both. `sigma_r` has to be fixed
then. The adjustment does not follow a prior of another form. A mean
other than 0 moves mean recruitment off the curve.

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
# opal 0.2.0's default prior on q: normal on log(q), SD 1.5, centred on
# the start value.
cfg <- priors(cfg, "catchability", prior = "lognormal", par1 = "init", par2 = 1.5)
# A prior on the recruitment deviations of one model year:
cfg <- priors(cfg, "recruitment_deviation", years = 2002, prior = "normal",
              par1 = 0, par2 = 0.6)
cfg$parameters[1, c("parameter", "init", "prior", "prior_par1", "prior_par2")]
#>      parameter     init     prior prior_par1 prior_par2
#> 1 catchability 1.025986 lognormal   1.025986        1.5
```
