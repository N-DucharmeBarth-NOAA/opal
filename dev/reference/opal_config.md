# Model configuration

`opal_config()` creates the configuration of an assessment from its
data: one object holding every configuration table, with defaults from
the data and the step length. Everything the model does that is not an
observation is here, in tables that can be read and edited directly
(`cfg$timing`, `cfg$settings`); the object is the tables, nothing is
hidden.

## Usage

``` r
opal_config(
  data,
  dt = NULL,
  catch_method = NULL,
  preset = c("default", "legacy"),
  biology = NULL,
  year_start_month = 1L,
  first_year = NULL,
  last_year = NULL,
  length_bins = NULL,
  min_age = NULL
)

# S3 method for class 'opal_config'
print(x, ...)
```

## Arguments

- data:

  An
  [`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
  object. An `opal_config` given on its own is checked and returned
  unchanged.

- dt:

  Step length in years; `1 / dt` and `12 * dt` must be whole numbers.
  `NULL` uses annual steps, with a message.

- catch_method:

  `"harvest_rate"`, `"pope"` or `"continuous"`; `NULL` uses the method
  this version of the engine runs (`"harvest_rate"`), with a message.

- preset:

  `"default"` or `"legacy"` (opal 0.2.0's structure), recorded as the
  `preset` setting. Both write the same structure tables. The default
  preset also writes the Dirichlet-multinomial for compositions, with an
  estimated dispersion per fleet, and default priors; the legacy preset
  keeps opal 0.2.0's multinomial without default priors, and gives the
  rows written as defaults origin `"preset"`.
  [`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)
  imports an opal 0.2.0 model with the legacy preset.

- biology:

  The biological inputs of a new stock, from
  [`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md):
  written as rows (growth, natural mortality, maturity, length-weight,
  stock-recruitment), with starting values derived from the data (see
  Defaults from the data). `NULL` writes no biology rows.

- year_start_month:

  Month (1-12) in which a model year starts.

- first_year, last_year:

  First and last model years; `NULL` for the range of the data. Data
  outside them are not used (with a warning). When they come from the
  data, and the catch starts after the first fishing month of the first
  year or stops before the last fishing month of the last year, a
  warning says so: the harvest rate of such a year is too low. Annual
  catch does this at both ends when model years do not start in January.

- length_bins:

  The model's length bins, `c(start = , width = , count = )` in the
  model's length units (`"cm"`); `NULL` derives them from the length
  compositions.

- min_age:

  Age in years of the first age class, the one that recruits enter: 0,
  or one step (`dt`, the default, `NULL`). See First age class.

- x:

  An `opal_config` object.

- ...:

  Unused.

## Value

An `opal_config` object: a list of `data`, `calendar`, `settings`,
`partitions`, `partition_groups`, `timing`, `versions`, `version_map`,
`recruitment`, `spawning`, `parameters`, `likelihood`, `outputs` and
`phases`, each a data frame (except `data`).

## Details

**Calendar.** The model runs in steps of `dt` years (1 annual, 1/2, 1/3,
1/4 quarterly, 1/6 or 1/12 monthly) from model year `first_year` to
`last_year`. A model year starts in `year_start_month` and is named by
the calendar year it ends in: with `year_start_month = 10`, October 2020
to September 2021 is model year 2021. `cfg$calendar` has one row per
step (`step`, model `year`, `step_in_year`, `t_start` the calendar time
of the step's start in decimal years, and `dt`). It is derived from the
settings and not edited.

**Time of a data row.** A row covers months: its month, its season's
months, or the twelve months of its calendar year (annual rows). Its
calendar time is the midpoint of those months. A season whose months
cross the year end is named by the calendar year it ends in: year 2001,
season December-February, is December 2000 to February 2001, with its
midpoint in mid-January 2001.

- An index or composition row belongs to the step that contains its
  midpoint, at its exact fraction of the step.

- A catch row whose months fall in more than one step (annual catch in a
  quarterly model, a season that straddles a step or the model year's
  start) is split across those steps by month share (the row's months in
  the step / the row's months), with a message. The shares are rows of
  `cfg$timing` (with the row's `year`, `month` and `season`) and can be
  edited.

**Timing.** `cfg$timing` holds the fraction of the step at which each
catch and observation is taken. On this version of the engine every
catch and observation is at the start of its step (`fraction = 0`), as
in opal 0.2.0; later stages default to the data's own times.

**Settings.** `cfg$settings` has one row per setting (`setting`,
`target`, `value`), including the model's units: `length_units`
(`"cm"`), `mass_units` (`"kg"`) and `count_units` (`"1000s"`), so the
model's biomass is in tonnes. Observations in other named units are
converted to these when the model is set up. `config_format` records the
format of the tables (2 in this version; read-only): a configuration
saved now can be told apart from, and upgraded to, a later format.

**Catch method.** `"harvest_rate"` (opal 0.2.0's method), `"pope"` and
`"continuous"` are accepted; only `"harvest_rate"` runs on this version
of the engine. The other two are kept in the configuration (with a
message naming the stage that adds them).

**Parameters and likelihood.** `cfg$parameters` holds every estimated or
fixed numeric input with its value, bounds, phase and prior, and
`cfg$likelihood` the weight and options of each data set; both start
with defaults from the data (see
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)
and
[opal_config_likelihood](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_likelihood.md)).
`cfg$phases` is empty by default.

**Structure.** The defaults describe what this version of the engine
runs: one partition (`cfg$partitions`, group `"all"` in
`cfg$partition_groups`); one spawning pool, `"stock"`, fed by every fish
(`cfg$spawning`), with spawning at the step boundary after ageing
(`fraction = 1`, a `"spawning"` row of `cfg$timing`) and its recruits
settling at that boundary in age class 1 (`cfg$recruitment`); one
version per fleet of length selectivity (`"logistic"`) and of age
selectivity (`"none"`, switched off), one catchability version per index
and one stock-recruit version per pool (`cfg$versions`), each applying
to its fleet, index or pool at every step (`cfg$version_map`; an index
uses the selectivity of its fleet); and the four quantities opal 0.2.0
reports with standard errors (`cfg$outputs`; its `target`, `age_lower`
and `age_upper` are `NA`, the population at all ages;
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
says what else the new engine reports). Blocks, seasons, mirrors and
partition-specific versions are rows of `cfg$version_map`. Each row of
these tables and of `cfg$timing` says who wrote it in `origin`
(`"default"`, `"preset"`, `"data"` or `"user"`).

**First age class.** Age class `k` has the age `min_age + (k - 1) * dt`
years. With `min_age = 0` the recruits are fish of age 0, as in Stock
Synthesis. All ages of a model follow it: the reference ages of growth,
`growth_t50`, `growth_age_offset` and the K multipliers, vectors at age,
selectivity at age, and the ages that tables and plots show. A model
with `min_age = 0` equals one with `min_age = dt` whose ages are all one
step higher, except for two formulas of Stock Synthesis that read the
age of the oldest class itself:
`growth_plus_group = "ss3_approximation"` and, slightly, double normal
selectivity at age. Below the first reference age the growth curve goes
on, so a fish of age 0 can differ from that of Stock Synthesis, which
grows it in a straight line from the first length bin, and
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)
stops when its mean length is not above 0. `min_age = 0` needs the new
engine (`opal_setup(cfg, engine = "event_walk")`): that of opal 0.2.0
counts the ages of growth from one step. A model imported by
[`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)
keeps its growth, counted from one step.

**CV of length.** With growth variability `"cv"`, fish younger than the
first reference age have its CV and those of the second and older that
of the second, as in Stock Synthesis. The legacy preset continues the
straight line between the two, as opal 0.2.0 does, and
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
warns where that gives an SD not above 0.

**Length bins.** The model's length bins are uniform, set by the
settings `length_bin_start`, `length_bin_width` and `length_bin_count`
(in `length_units`). By default they come from the length compositions
(with a message): the width is the largest of the samples' most common
bin widths whose bins, in every sample, fall on one grid; the grid runs
from its point at or below the smallest lower edge to the largest upper
edge. An odd first or last bin does not shift the grid. `length_bins`
sets the bins instead; [`print()`](https://rdrr.io/r/base/print.html)
shows them. Samples whose edges are off the grid are rebinned when the
model is set up (by fractional overlap, with a message), or rejected
when the setting `composition_require_aligned` is `TRUE`. Without length
compositions no grid is written.

**Fish beyond the length bins.** Lengths at age are normally
distributed, so some fish are shorter than the first bin or longer than
the last. The setting `length_grid_tails` says what happens to them.
`"renormalise"`, the value of both presets, cuts the lengths of each age
at the bins and rescales the rest to sum to 1. `"accumulate"` counts
them in the first and the last bin, as Stock Synthesis does; it needs
the new engine (`opal_setup(cfg, engine = "event_walk")`). Weight,
maturity, selectivity and natural mortality at length are those of the
middle of the bin, also for the fish counted in it from beyond. The two
hardly differ when the bins cover the fish. Change it with
`setting(cfg, "length_grid_tails", "accumulate")`; the starting value of
B0 that `opal_config()` has already written stays as it is. When the new
engine becomes the default one, the default preset will change to
`"accumulate"`; the legacy preset keeps `"renormalise"`.

**The unit of catchability.** The setting `catchability_unit` says what
the `catchability` rows of `cfg$parameters` are, with their bounds and
priors. `"centred"`, the value of both presets, is relative to the mean
of the predictions of the index, as in opal 0.2.0. `"uncentred"` is the
usual catchability: the prediction is that value times the vulnerable
stock, in biomass (`mass_units` x `count_units`) for an index in weight,
else in numbers (`count_units`). So with the default units a value of
0.002 for an index in numbers is 0.002 index units for every 1000
vulnerable fish. With `index_creep` it is the catchability at the first
row of the index, which the creep then raises row by row. With
`index_hyperstability` other than 1 the catchability changes with the
stock, and the value is that of the unfished stock: the index per tonne
(or per 1000 fish) when the stock is unfished. So estimated
hyperstability, stock and predictions are those of `"centred"`, but for
the prior; a value that is fixed or shared by several indices ties them
at the unfished stock (with the selectivity and weight of the first
observation of each index that is used). It needs the new engine
(`opal_setup(cfg, engine = "event_walk")`). With one estimated value for
each index, both give the same penalised fit but for the prior on it and
for bounds that are reached. They are different models

- with random effects (`random` in `cfg$parameters`, as random
  recruitment deviations), because the mean of the predictions depends
  on the effects that are integrated out, so B0 and the other estimates
  differ. In simulations of a small model `"centred"` had the smaller
  errors of B0. MCMC without a prior on catchability gives the same
  posterior in both. Catchability can be integrated out too, with `TRUE`
  in the column `random` of all its rows; without a prior on it both
  units then give the same fit. Its bounds are not used then, every
  index needs observations, and the objective cannot be compared with
  that of a fit that estimates it outside the integral. A later version
  of opal will do this by default for `"uncentred"` in models with
  random effects, with a setting to switch it off;

- when a value is fixed, or used by several indices: only `"uncentred"`
  then says something about the size of the stock.

So change it when catchability is known, when indices share it or when a
prior on it is meant.
`cfg <- setting(cfg, "catchability_unit", "uncentred")` converts the
rows; an edit of `cfg$settings` does not. When the new engine becomes
the default one, the default preset will change to `"uncentred"`; the
legacy preset, and every configuration already written, keeps
`"centred"`.

**Defaults from the data.** Each fleet's selectivity starts from its
compositions (the mode and the lengths where the pooled composition is
half the mode), each index's catchability from its scale (geometric
mean), and, with `biology`, B0 from the catch (an unfished population
whose total biomass is 20 times the largest annual catch). Under the
default preset, B0, catchability, selectivity and growth parameters get
opal 0.2.0's prior types and SDs centred on their starting values, and
compositions use the Dirichlet-multinomial with the dispersion estimated
per fleet (see
[`opal_data_weights()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data_weights.md)
after a fit). A message lists each default and the rule that gave it;
the rules are in
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md).

Messages and errors are conditions with classes `opal_<id>` and
`opal_condition` (see
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)),
for example `opal_config_dt_default` or `opal_config_catch_split`.

## See also

[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md),
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md),
[opal_config_likelihood](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_likelihood.md),
[`opal_from_legacy()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_legacy.md)

## Examples

``` r
# `year` is the calendar year; timing within it is `month` or `season`.
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, month = 5, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 0.25, catch_method = "harvest_rate")
#> Catch of 'longline' is reported for periods that span more than one step; split across the steps by month share. Edit the catch shares in `timing` to change this.
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg
#> <opal_config>
#> Calendar: model years 2001-2003, 4 steps per year (dt = 0.25), 12 steps
#> Catch method: harvest_rate
#> Model units: lengths cm, masses kg, numbers 1000s (biomass t)
#> Data: 1 fleet, 3 catch rows, 1 index series, 0 composition rows
#> Tables (rows): calendar 12, settings 24, partitions 1, partition_groups 1, timing 17, versions 4, version_map 4, recruitment 1, spawning 1, parameters 28, likelihood 5, outputs 6, phases 0 
cfg$calendar[1:5, ]
#>   step year step_in_year t_start   dt
#> 1    1 2001            1 2001.00 0.25
#> 2    2 2001            2 2001.25 0.25
#> 3    3 2001            3 2001.50 0.25
#> 4    4 2001            4 2001.75 0.25
#> 5    5 2002            1 2002.00 0.25
# Annual catch is split equally across the four quarters.
head(cfg$timing)
#>   process   target step year month season fraction fraction_end share  origin
#> 1   catch longline   NA   NA    NA     NA        0           NA  1.00 default
#> 2   catch longline    1 2001    NA     NA        0           NA  0.25    data
#> 3   catch longline    2 2001    NA     NA        0           NA  0.25    data
#> 4   catch longline    3 2001    NA     NA        0           NA  0.25    data
#> 5   catch longline    4 2001    NA     NA        0           NA  0.25    data
#> 6   catch longline    5 2002    NA     NA        0           NA  0.25    data
# The object round-trips.
identical(opal_config(cfg), cfg)
#> [1] TRUE
```
