# Plot observation data

Draws the observations of an
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
object in calendar time, to see what data there are, when, and how they
look before any model is set up. An observation covers its period: a
month, a season (its months, from `x$seasons`) or, for an annual row,
the year. A season whose months run across the year end (December,
January, February) is named by the calendar year it ends in, so it
starts in December of the previous calendar year, as in
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md).

## Usage

``` r
# S3 method for class 'opal_data'
plot(
  x,
  type = c("availability", "catch", "indices", "compositions", "mean_size"),
  fleets = NULL,
  ...
)
```

## Arguments

- x:

  An
  [`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
  object.

- type:

  What to plot: `"availability"` (default), `"catch"`, `"indices"`,
  `"compositions"` or `"mean_size"`. The name must be given in full (no
  partial matching).

- fleets:

  Names of the fleets to plot (the `fleet` column of `x$fleets`; text,
  no missing values), or `NULL` for all. Plots are labelled with
  `x$fleets$label`.

- ...:

  Unused; an argument given here is an error
  (`opal_plot_unknown_argument`), for example a misspelt `fleets`.

## Value

A `ggplot` object.

## Details

The plot types are:

- `"availability"` (default): one row per fleet and kind of data (catch,
  each index series, length compositions, weight compositions), with a
  bubble at the time of each observation. Bubble area is the catch, or
  the total count of the composition sample, relative to the largest in
  the same row (so rows in different units are not compared, and every
  observation stays visible); index bubbles are all of one mid size.
  Rows with zero catch are left out, as zero catch and no row both mean
  no catch.

- `"catch"`: catch per calendar year, stacked by fleet, one panel per
  unit. Catch in a named mass unit (`"t"`, `"kg"`, `"lb"`; see
  [`opal_units()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_units.md))
  is converted to tonnes, so those fleets stack in one "Catch (t)"
  panel; `"weight"`, `"numbers"` and the count units keep their own
  panels. Catch rows within a year (months, seasons) are summed to the
  year they are named by (a season across the year end, to the year it
  ends in); zero catch is left out, as a zero row and no row both mean
  no catch.

- `"indices"`: each index series over time, one panel per series, with
  an interval of 1.96 standard deviations of the log value (`sd_log`) on
  either side of the value.

- `"compositions"`: the compositions of each fleet, type and sex, pooled
  over time (counts added over samples, each sample's counts spread
  evenly within its bins over the union of the samples' bin edges, so
  samples are weighted by their total count). Bars are drawn at the
  bins' own edges, and their height is the proportion per unit of size,
  so bins of different widths are not misread. When
  `compositions$bin_units` is given, bin edges are converted before
  pooling to cm (lengths) or kg (weights) and panels name the unit;
  samples without a unit are in the model's units and are shown in
  panels of their own.

- `"mean_size"`: the mean length or weight of each composition sample
  over time, by fleet, using bin midpoints (in cm or kg when `bin_units`
  is given, as for `"compositions"`). Panels are by type (and unit) and,
  where the data have sexes, by sex.

Colours are the opal brand colours for up to six categories and the
turbo palette for more; panels use a white theme.

A type with no data (an empty table, or none for the chosen fleets)
gives a message (`opal_plot_no_data`) and an empty plot with a note.

## See also

[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md),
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
  fleet = "handline", type = "length", year = rep(2002:2003, each = 5),
  month = 3, bin_lower = seq(20, 60, by = 10), bin_upper = seq(30, 70, by = 10),
  count = c(5, 22, 31, 12, 2, 3, 15, 30, 20, 6))
dat <- opal_data(catch = catch, indices = indices, compositions = compositions)
#> Index CVs converted to SDs of log(value): sd_log = sqrt(log(1 + cv^2)).
plot(dat)

plot(dat, "catch")

plot(dat, "indices")

plot(dat, "compositions", fleets = "handline")

plot(dat, "mean_size")
```
