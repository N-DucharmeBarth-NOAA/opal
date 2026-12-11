# Summarise observation data

[`summary()`](https://rdrr.io/r/base/summary.html) of an
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
object gives one row per fleet (type, units, catch, index and
composition counts and years, and the bin units of its composition
samples when `compositions$bin_units` is given, `"model"` for the
model's units) and one row per index series;
[`print()`](https://rdrr.io/r/base/print.html) shows an overview of each
table.

## Usage

``` r
# S3 method for class 'opal_data'
summary(object, ...)

# S3 method for class 'summary.opal_data'
print(x, ...)

# S3 method for class 'opal_data'
print(x, ...)
```

## Arguments

- object, x:

  An `opal_data` object, or its summary.

- ...:

  Unused.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns a
`summary.opal_data` list with data frames `fleets` and `indices`; the
print methods return their argument invisibly.

## Examples

``` r
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "weight"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
summary(dat)
#> <opal_data> fleets
#>     fleet    type  units catch_rows catch_years catch_total index_rows
#>  longline fishery weight          3   2001-2003         365          3
#>  length_samples weight_samples
#>               0              0
#> 
#> Indices
#>          index    fleet   units rows     years mean_sd_log
#>  longline_cpue longline numbers    3 2001-2003         0.2
```
