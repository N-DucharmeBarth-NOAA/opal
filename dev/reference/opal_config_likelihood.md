# The likelihood table

`cfg$likelihood` says how each data set enters the objective function:
one row per data component and target (an index series, or a fleet's
length or weight compositions), plus one row each for the recruitment,
initial-recruitment, prior and penalty terms. Weights of individual
priors are in the parameters table
([opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)).

## Details

**Columns.** `component` (`"index"`, `"length_composition"`,
`"weight_composition"`, `"recruitment"`, `"initial_recruitment"`,
`"prior"` or `"penalty"`), `target` (the index or fleet; `NA` for the
scalar terms), `group` (the partition group whose data the row covers,
`"all"` unless the population is split by sex or area), `use` (`FALSE`
leaves the target's data out), `lambda` (the likelihood weight, `>= 0`),
`distribution` (indices `"lognormal"`; compositions `"multinomial"`,
`"dirichlet"` or `"dirichlet_multinomial"`), and for compositions:
`var_adjust` and `n_cap` (the effective sample size is
`min(n, n_cap) / var_adjust`), `add_to_comp` (a small constant added to
proportions; on the predicted side of this engine it is added to the
predicted catch in `count_units` before normalising, so its effect
depends on that unit, \#352, planned for stage 1b), `min_size` and
`max_size` (the lower edges of the first and last model bins kept;
observed counts outside them are pooled into those end bins), `tails`
(the predicted proportions outside them: `"accumulate"` adds them to the
end bins, `"truncate"` drops them and is only for data without fish
outside; see
[weights()](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md)),
`form` (`"auto"`, `"snapshot"` or `"catch_weighted"`) and `length_time`
(`"observation"` or `"pulse"`), and `origin` (who wrote the row:
`"default"`, `"data"`, `"preset"` or `"user"`; informational).

**Defaults.**
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes one row per index series, one per fleet with length compositions
and one per fleet with weight compositions, each used with weight 1 and
for partition group `"all"`: indices lognormal; compositions multinomial
with `var_adjust` 1, no cap, `add_to_comp` 1e-8, `min_size` and
`max_size` `NA` (the ends of the model's grid), accumulated tails, form
`"auto"` and lengths at the observation time. The recruitment,
initial-recruitment, prior and penalty terms have weight 1.

In this version of the engine `distribution`, `n_cap`, `add_to_comp` and
`tails` take one value per composition component (equal across its
fleets).

Edit the table directly (`cfg$likelihood$lambda[i] <- 0.5`), or with
[weights()](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/weights.opal_config.md),
which writes the same rows.

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
[opal_config_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_parameters.md)

## Examples

``` r
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg$likelihood[, c("component", "target", "use", "lambda", "distribution")]
#>             component        target  use lambda distribution
#> 1               index longline_cpue TRUE      1    lognormal
#> 2         recruitment          <NA> TRUE      1         <NA>
#> 3 initial_recruitment          <NA> TRUE      1         <NA>
#> 4               prior          <NA> TRUE      1         <NA>
#> 5             penalty          <NA> TRUE      1         <NA>
```
