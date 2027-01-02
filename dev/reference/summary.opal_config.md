# Summarise a configuration

[`summary()`](https://rdrr.io/r/base/summary.html) of an
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
shows what the configuration will run: per fleet, its selectivity
(component, form and versions, and the fleets it shares them with), and
the use and weight of its compositions; per index series, its fleet,
catchability form and versions, and its likelihood use and weight; the
number of estimated parameters, fixed effects and random effects
separately (elements sharing a `share` label count once); the settings
changed from
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)'s
defaults; and the calendar and length grid.

## Usage

``` r
# S3 method for class 'opal_config'
summary(object, ...)

# S3 method for class 'summary.opal_config'
print(x, ...)
```

## Arguments

- object:

  An `opal_config` object.

- ...:

  Unused.

- x:

  A `summary.opal_config` object.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html): a
`summary.opal_config` list with `fleets`, `indices`, `selectivity` (one
row per version with parametric selectivity: its slots by name in
natural units, estimated ones starred, with priors, and the derived
quantity such as `L95` or `peak2`) (data frames), `n_estimated` (fixed
effects), `n_random` (random effects), `settings` (a data frame of the
non-default settings), `calendar` and `length_grid` (text), and
`fecundity` (text, only when it is opal's default, the weight).

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)

## Examples

``` r
dat <- opal_data(
  fleets = data.frame(fleet = c("longline", "purse_seine"),
                      type = "fishery", units = "t"),
  catch = data.frame(fleet = rep(c("longline", "purse_seine"), each = 3),
                     year = rep(2001:2003, 2),
                     value = c(120, 135, 110, 50, 60, 55), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9), sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' and 'purse_seine' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg <- vary(cfg, "selectivity_length", "purse_seine", by = by_mirror("longline"))
summary(cfg)
#> <opal_config> summary
#> Calendar: model years 2001-2003, dt = 1 (3 steps)
#> Length grid: none (no length compositions; set with opal_config(length_bins = ), or from growth with opal_config(biology = ))
#> 
#> Fleets
#>        fleet    type      selectivity versions shared_with length_composition
#>     longline fishery length: logistic longline purse_seine               <NA>
#>  purse_seine fishery length: logistic longline    longline               <NA>
#>  weight_composition
#>                <NA>
#>                <NA>
#> 
#> Indices
#>          index    fleet catchability      versions          likelihood
#>  longline_cpue longline    estimated longline_cpue lambda 1, lognormal
#> 
#> Estimated parameters: 4 fixed effects, 0 random effects
#> Settings changed from the defaults: none
```
