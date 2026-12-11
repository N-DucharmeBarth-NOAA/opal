# Observation data in calendar time

`opal_data()` builds and checks the observation tables of an assessment:
catch, abundance indices, length and weight compositions, and the fleets
that collected them. The tables hold observations only, dated in
calendar time, with no model indices: the same data serve a model with
any step length. Everything about how the model uses them (step length,
timing, selectivity, likelihood weights) is configuration, set later by
`opal_config()`.

## Usage

``` r
opal_data(
  fleets = NULL,
  catch = NULL,
  indices = NULL,
  compositions = NULL,
  seasons = NULL,
  ...
)
```

## Arguments

- fleets:

  Fleets table, or `NULL` to list the fleets named in the other tables.
  An `opal_data` object (with no other argument) is checked again and
  returned unchanged, e.g. after editing one of its tables.

- catch:

  Catch table, or `NULL` for no catch.

- indices:

  Index table, or `NULL` for no indices.

- compositions:

  Length and weight composition table, or `NULL`.

- seasons:

  Season-to-month table, needed only when a table uses `season`; `NULL`
  for equal seasons from January.

- ...:

  Not used; a table that `opal_data()` does not hold (such as
  conditional age-at-length) is an error.

## Value

An `opal_data` object: a list of the five tables (`fleets`, `catch`,
`indices`, `compositions`, `seasons`), each a `data.frame` with every
column in the order above (empty tables have zero rows).

## Details

Each table is a `data.frame` (a `data.table` or tibble is accepted and
stored as a `data.frame`), one row per observation, with the columns
below in any order. Optional columns may be left out; unknown columns
are an error. Every reference between tables is by name.

**Time.** A row is dated by `year` (the calendar year) plus either
`month` (1-12) or `season`, or neither for annual data. `month` and
`season` may not both be set in one row. Seasons are defined by the
`seasons` table; when a table uses seasons and none is given,
`opal_data()` assumes `n` equal seasons of consecutive months from
January, `n` the largest season number, and says so. Times may not
overlap within one catch fleet, one index series, or one composition
fleet, type and sex in a year: an annual row and a monthly row of the
same year, or a month inside a seasonal row's months, is an error (keep
one time resolution per year).

**`fleets`**: `fleet` (name used in every other table); `type`
(`"fishery"`, which may remove catch, or `"survey"`, which does not;
default `"fishery"` if the fleet has catch rows, else `"survey"`);
`units` (catch units, `"weight"` or `"numbers"`; default from `catch`,
`NA` for a fleet without catch); `label` (long description; default the
fleet name); `area` (reserved for spatial models; `NA`, the only area).
With `fleets = NULL`, the fleets are those named in `catch`, then
`indices`, then `compositions`, in order of first appearance.

**`catch`**: `fleet`, `year`, `month`, `season`, `value` (catch, `>= 0`;
a zero row and a missing row both mean no catch) and `units` (`"weight"`
or `"numbers"`, one per fleet; default the fleet's `units`, else
`"weight"`, with a message). Weight is in the units of the length-weight
relationship, numbers in the units of recruitment.

**`indices`**: `index` (series name), `fleet` (the fleet that collected
the series, whose selectivity the index uses by default), `year`,
`month`, `season`, `value` (`> 0`), `sd_log` (standard deviation of
log(value), `> 0`) or instead `cv` (converted to
`sd_log = sqrt(log(1 + cv^2))`, with a message), and `units`
(`"numbers"`, the default, or `"weight"` for a biomass index). A series
has one fleet and one unit.

**`compositions`**: length and weight compositions in long form, `fleet`
(fishery or survey), `type` (`"length"` or `"weight"`), `year`, `month`,
`season`, `sex` (reserved: `"female"`, `"male"`, or `NA` for sexes
combined), `bin_lower`, `bin_upper` (bin edges, in cm or weight units)
and `count` (count or pseudo-count, `>= 0`). A sample is the set of rows
sharing fleet, type, time and sex. Each sample has its own bins
(generalised size compositions): within a sample the bins must be
contiguous and increasing, but samples may use different bins. Bin edges
are finite: a plus group gets a finite upper edge (pooling the tails is
configuration). Samples with no fish are dropped, with a message.

**`seasons`**: `season` (1-12) and `month`, one row per month of a
season; each month belongs to at most one season.

Conditional age-at-length, covariates, tagging and genetic data are not
`opal_data()` tables yet; passing one is an error naming it as planned.

Problems are reported in the terms of the tables (table, rows, fleet,
index). Every error and message is a condition with classes `opal_<id>`
and `opal_condition`, where `<id>` is the message id, for example
`opal_data_unknown_fleet` or `opal_data_index_cv`; catch one with
[`tryCatch()`](https://rdrr.io/r/base/conditions.html) or
[`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html) and
that class.

## See also

[`summary.opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/summary.opal_data.md)

## Examples

``` r
catch <- data.frame(
  fleet = rep(c("longline", "handline"), each = 3),
  year = rep(2001:2003, 2),
  value = c(120, 135, 110, 40, 42, 39), units = "weight")
indices <- data.frame(
  index = "longline_cpue", fleet = "longline", year = 2001:2003,
  month = 6, value = c(1.2, 1.0, 0.9), cv = 0.2)
compositions <- data.frame(
  fleet = "handline", type = "length", year = 2002, month = 3,
  bin_lower = seq(20, 60, by = 10), bin_upper = seq(30, 70, by = 10),
  count = c(5, 22, 31, 12, 2))
dat <- opal_data(catch = catch, indices = indices,
                 compositions = compositions)
#> Index CVs converted to SDs of log(value): sd_log = sqrt(log(1 + cv^2)).
dat
#> <opal_data>
#> Fleets: 2 (2 fisheries, 0 surveys)
#> Catch: 6 rows, years 2001-2003 (annual)
#> Indices: 1 series, 3 rows, years 2001-2003 (monthly)
#> Compositions: 1 length and 0 weight samples, 5 rows, year 2002 (monthly)
summary(dat)
#> <opal_data> fleets
#>     fleet    type  units catch_rows catch_years catch_total index_rows
#>  longline fishery weight          3   2001-2003         365          3
#>  handline fishery weight          3   2001-2003         121          0
#>  length_samples weight_samples
#>               0              0
#>               1              0
#> 
#> Indices
#>          index    fleet   units rows     years mean_sd_log
#>  longline_cpue longline numbers    3 2001-2003   0.1980422
```
