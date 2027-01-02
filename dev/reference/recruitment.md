# Set the spawning-to-settlement link

`recruitment()` writes the rows of `cfg$recruitment` for one spawning
pool (CONFIG-SPEC section 5.7): when its recruits settle (`delay` steps
after the spawning event, at `fraction` of the settlement step), into
which partition group and with which share, and how recruitment
deviations are mapped.

## Usage

``` r
recruitment(
  cfg,
  pool = "stock",
  delay = 0L,
  fraction = NULL,
  group = "all",
  share = 1,
  deviations = "per_step"
)
```

## Arguments

- cfg:

  An
  [`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
  object.

- pool:

  The spawning pool (a pool of `cfg$spawning`).

- delay:

  Steps from spawning to settlement, whole numbers `>= 0`.

- fraction:

  Settlement fraction of the settlement step, in `[0, 1]`; `NULL` uses
  the pool's spawning fraction.

- group:

  Partition groups the recruits enter.

- share:

  Share of the pool's output in each entry, summing to 1.

- deviations:

  `"per_step"`, `"per_year"` or `"per_event"`. Random effects are chosen
  elsewhere:
  `parameter_values(cfg, "recruitment_deviation", random = TRUE)`.

## Value

The configuration.

## Details

**Rows written** (origin `"user"`):

- `recruitment`: the pool's rows are replaced by one row per entry
  (`delay`, `fraction`, `group` and `share` are recycled to a common
  length).

- `parameters`: when `deviations` changes the number of recruitment
  deviations (`"per_step"`: one per step; `"per_year"`: one per model
  year; `"per_event"`: one per step and settlement time), the
  `recruitment_deviation` rows are rewritten (one per deviation, `init`
  0, `estimate` as the existing rows) and so are the
  `recruitment_bias_adjustment` rows (`init` 1, or 0 where the
  deviations are fixed; fixed).

With settlement at the spawning event, the default, the new engine
(`opal_setup(engine = "event_walk")`) runs every `deviations`; that of
opal 0.2.0 runs `"per_step"` only. Other rows are kept, and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
reports the stage that adds them (stage 7).

**Deviations per year** (`"per_year"`): all steps of a model year take
one deviation, so `sigma_r` is the standard deviation of a whole year.
One deviation for the four quarters of a year varies recruitment of the
year more than four independent ones with the same `sigma_r`, whose
errors partly cancel: a `sigma_r` of 0.6 for quarters is about 0.32 for
years.

## See also

Other configuration verbs:
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md),
[`initial_state()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/initial_state.md),
[`move()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/move.md),
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
[`partition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/partition.md),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`process_error()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/process_error.md),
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
                     value = c(120, 135, 110), units = "t"))
cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#> Catch of 'longline' is reported for periods that span more than one step; split across the steps by month share. Edit the catch shares in `timing` to change this.
#> Defaults derived from the data: no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
cfg <- recruitment(cfg, deviations = "per_year")
cfg$recruitment
#>    pool delay fraction group share deviations origin
#> 1 stock     0        1   all     1   per_year   user
sum(cfg$parameters$parameter == "recruitment_deviation")
#> [1] 3
```
