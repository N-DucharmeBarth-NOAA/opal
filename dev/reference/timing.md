# Set the timing of catch, observations, spawning and movement

`timing()` writes rows of `cfg$timing`, the fraction of the step at
which each catch pulse, observation, spawning event or movement happens
(CONFIG-SPEC section 5.4). A fraction `f` places the event at
`t_start + f * dt`; `f = 1` is the step boundary after ageing, allowed
for spawning and movement only.

## Usage

``` r
timing(
  cfg,
  process,
  target = NULL,
  fraction,
  steps = NULL,
  fraction_end = NULL,
  share = NULL
)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- process:

  `"catch"`, `"index"`, `"composition"`, `"spawning"` or `"movement"`.

- target:

  Fleets (catch, composition), index series (index) or spawning pools
  (spawning); `NULL` for every target of the process with timing rows.
  Must be `NULL` for movement.

- fraction:

  The fraction of the step, in `[0, 1)` (`[0, 1]` for spawning and
  movement). Catch takes several, one per pulse.

- steps:

  Steps (rows of `cfg$calendar`) to set; `NULL` for every step.

- fraction_end:

  For catch only: the end of each catch interval (continuous F, stage
  10), above `fraction` and at most 1.

- share:

  For catch only: the share of the step's catch in each pulse, summing
  to 1. Needed when there are several pulses; default 1.

## Value

The configuration, with its `timing` rows changed.

## Details

**Rows written** (in `cfg$timing`, origin `"user"`):

- `process = "catch"`: with `steps = NULL`, the fleet's rows without a
  `year` are replaced by one row per pulse with `step = NA` (every
  step); the fleet's split rows (catch rows whose months span several
  steps, with the data row's `year`, `month` and `season`) keep their
  shares and take the new fractions (one split row per pulse, its share
  times the pulse's share). With `steps`, the rows without a `year` for
  those steps are replaced or added (one per pulse); split rows are not
  changed.

- `"index"`, `"composition"`: the fraction of the target's observation
  rows (one per observation time), all of them or those in `steps`.

- `"spawning"`, `"movement"`: with `steps = NULL`, the target's rows are
  replaced by one row with `step = NA`; with `steps`, rows for those
  steps are replaced or added.

Only `"harvest_rate"` timing (every catch and observation at the start
of its step, spawning at `f = 1`) runs on this version of the engine;
other fractions are kept and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
(#243) reports the stage that adds them.

Direct edit: change or add the rows of `cfg$timing` above (`fraction`,
`fraction_end`, `share`, `origin = "user"`).

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
CONFIG-SPEC section 5.4.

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
                       year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
# Two catch pulses per year: 60% at the start, 40% at mid-year.
cfg <- timing(cfg, "catch", "longline", fraction = c(0, 0.5),
              share = c(0.6, 0.4))
cfg$timing[cfg$timing$process == "catch", ]
#>   process   target step year month season fraction fraction_end share origin
#> 1   catch longline   NA   NA    NA     NA      0.0           NA   0.6   user
#> 2   catch longline   NA   NA    NA     NA      0.5           NA   0.4   user
```
