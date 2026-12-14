# The parameters table

`cfg$parameters` holds every estimated or fixed numeric input of the
model, one row per element: its starting value, bounds, whether it is
estimated, its phase and its prior. Values are in fishery terms (annual
rates, ages in years, lengths and weights in the model's units, see
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md));
setting up the model converts them to the engine's scale.

## Details

**Columns.** A row is identified by `quantity` (e.g. `"catchability"`,
`"growth"`), `parameter` (e.g. `"catchability"`, `"growth_k"`),
`version` (the version of a quantity that has versions, such as the
catchability of one index or the selectivity of one fleet; `NA`
otherwise), `target` (the fleet or index of a per-target parameter of a
quantity without versions, such as `length_comp_theta` or `index_creep`;
`NA` otherwise), `group` (the partition group, `"all"` unless the
population is split by sex or area) and `index` (the element: age class,
length bin, step, or slot). The other columns are `init` (the value),
`transform` (the scale the parameter is estimated on, `"log"` or
`"none"`, fixed per parameter in this version), `lower` and `upper`
(bounds), `estimate` (`TRUE` to estimate), `share` (elements with the
same `share` label within a parameter are estimated as one), `phase`
(the first estimation phase in which the element is free; `NA` is phase
1), `random` (integrated out as a random effect), `prior` (`"none"`,
`"normal"`, `"lognormal"`, `"student"` or `"beta"`), `prior_par1` and
`prior_par2` (normal: mean and SD; lognormal: median and SD of the log;
student: location and scale, 3 degrees of freedom; beta: mean and
precision) and `prior_lambda` (the weight of the prior), and `origin`
(who wrote the row: `"default"`, `"data"`, `"preset"` or `"user"`;
informational, as in `cfg$timing`).

**Units.** Natural mortality, growth rates and initial fishing mortality
are annual; reference ages are in years; catchability is relative to the
index's centred prediction; recruitment deviations are on the log scale.
A log-transformed parameter takes a `"lognormal"` prior on its value (a
normal prior on the estimation scale).

**Defaults.**
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes, from the data:

- for each index series, `catchability` 1 (estimated, with the index
  name as `version`), and the index's observation terms `index_creep` 0,
  `index_extra_sd` 0 and `index_hyperstability` 1 (fixed, with the index
  name as `target`). `index_extra_sd` 0 is no added variance; give it a
  positive `init` before estimating it;

- one recruitment deviation per step (0, estimated, bounds -5 to 5) and
  its bias adjustment (1, fixed).

Bounds are opal 0.2.0's defaults (those of
[`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md))
converted to table units, else unbounded. Composition dispersion
parameters (`length_comp_theta`, `weight_comp_theta`, per fleet) are
needed only by the Dirichlet likelihoods and are not written by default.
Biological inputs, selectivity and stock-recruitment parameters are
added by later versions (biological inputs and starting values derived
from the data).

**Phases.** `cfg$phases` is empty by default. When it has rows (one per
phase and element, with `free` `TRUE` or `FALSE`), it replaces the
`phase` column: it expresses an element held in a middle phase, which a
first free phase cannot.

Edit the table directly (`cfg$parameters$estimate[i] <- TRUE`), or with
the verbs that write the same rows:
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
(starting values, bounds, estimation, phases),
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
[`form()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/form.md)
and
[`vary()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/vary.md).

## See also

[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md),
[opal_config_likelihood](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config_likelihood.md)

## Examples

``` r
dat <- opal_data(
  catch = data.frame(fleet = "longline", year = 2001:2003,
                     value = c(120, 135, 110), units = "t"),
  indices = data.frame(index = "longline_cpue", fleet = "longline",
                       year = 2001:2003, value = c(1.2, 1, 0.9),
                       sd_log = 0.2))
cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate")
cfg$parameters[, c("quantity", "parameter", "version", "index", "init",
                   "lower", "upper", "estimate")]
#>                 quantity                   parameter       version index init
#> 1           catchability                catchability longline_cpue     1    1
#> 2      index_observation                 index_creep          <NA>     1    0
#> 3      index_observation              index_extra_sd          <NA>     1    0
#> 4      index_observation        index_hyperstability          <NA>     1    1
#> 5  recruitment_deviation       recruitment_deviation          <NA>     1    0
#> 6  recruitment_deviation       recruitment_deviation          <NA>     2    0
#> 7  recruitment_deviation       recruitment_deviation          <NA>     3    0
#> 8  recruitment_deviation recruitment_bias_adjustment          <NA>     1    1
#> 9  recruitment_deviation recruitment_bias_adjustment          <NA>     2    1
#> 10 recruitment_deviation recruitment_bias_adjustment          <NA>     3    1
#>     lower upper estimate
#> 1   0.001    10     TRUE
#> 2    -Inf   Inf    FALSE
#> 3   0.000   Inf    FALSE
#> 4   0.000   Inf    FALSE
#> 5  -5.000     5     TRUE
#> 6  -5.000     5     TRUE
#> 7  -5.000     5     TRUE
#> 8    -Inf   Inf    FALSE
#> 9    -Inf   Inf    FALSE
#> 10   -Inf   Inf    FALSE
```
