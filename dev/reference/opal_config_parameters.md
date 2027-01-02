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
`transform` (the scale the parameter is estimated on, `"log"`, `"logit"`
or `"none"`, fixed per parameter in this version, and per slot for
selectivity), `lower` and `upper` (bounds), `estimate` (`TRUE` to
estimate), `share` (elements with the same `share` label within a
parameter are estimated as one), `phase` (the first estimation phase in
which the element is free; `NA` is phase 1), `random` (integrated out as
a random effect), `prior` (`"none"`, `"normal"`, `"lognormal"`,
`"logitnormal"`, `"student"` or `"beta"`), `prior_par1` and `prior_par2`
(normal: mean and SD; lognormal: median and SD of the log; logitnormal:
centre as a probability and SD on the logit scale; student: location and
scale, 3 degrees of freedom; beta: mean and precision) and
`prior_lambda` (the weight of the prior), and `origin` (who wrote the
row: `"default"`, `"data"`, `"preset"` or `"user"`; informational, as in
`cfg$timing`).

**Units.** Natural mortality, growth rates and initial fishing mortality
are annual; reference ages are in years; catchability is relative to the
mean prediction of its index, or with the setting
`catchability_unit = "uncentred"` the index over the vulnerable stock
(see
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md));
recruitment deviations are on the log scale. **Selectivity** is in the
natural unit of each named slot of its form (a length in `length_units`
or an age in years for `l50` (`a50` for `selectivity_age`), `peak` and
the widths, a proportion for `plateau_fraction`, `start` and `end`, a
shape), independent of the length grid;
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
converts it to the engine's slots (CONFIG-SPEC section 5.12a). Choose a
slot with `slot =` in
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
and
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md);
choose rows indexed by step (the deviations of a quantity,
`recruitment_bias_adjustment`) by model year with `years =` and
`step_in_year =` there (`index` is the model step). A log-transformed
parameter takes a `"lognormal"` prior on its value (a normal prior on
the estimation scale).

**Defaults.**
[`opal_config()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_config.md)
writes, from the data:

- for each index series, `catchability` (estimated, with the index name
  as `version`), and the index's observation terms `index_creep` 0,
  `index_extra_sd` 0 and `index_hyperstability` 1 (fixed, with the index
  name as `target`). `index_extra_sd` 0 is no added variance; give it a
  positive `init` before estimating it;

- one recruitment deviation per step (0, estimated, bounds -5 to 5) and
  its bias adjustment (1, fixed).

Bounds are opal 0.2.0's defaults (those of
[`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md))
converted to table units, else unbounded. Composition dispersion
parameters (`length_comp_theta`, `weight_comp_theta`, per fleet) are
needed only by the Dirichlet likelihoods: the legacy preset writes none,
and the default preset writes them for its Dirichlet-multinomial (see
Compositions below).

**Biology** (with `opal_config(biology = biology(...))`): growth, growth
variability, natural mortality, maturity, fecundity, sex ratio and
length-weight rows of version `"base"` from the inputs (see
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)),
and per spawning pool `B0` (estimated), `steepness` and `sigma_r`
(fixed). Rules fill what the inputs leave out: fecundity is the weight
(spawning output is mature biomass; `init` is `NA`, because
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
calculates it, see
[`biology()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/biology.md)),
the sex ratio 1, the growth SDs (growth variability `"sd"`) the CVs
times the curve's lengths at the reference ages, and cessation growth
starts at the cessation curve closest to the von Bertalanffy curve of
the inputs.

**Starting values from the data.** `B0` is the spawning output of an
unfished population whose total biomass is 20 times the largest catch of
a model year (unfished numbers at age from natural mortality, weight and
spawning output at age from the biology rows). The multiple, 20, is
calibrated on the bundled models (it errs high: too low a B0 crashes the
start); catch in numbers is weighed at the unfished mean weight, which
also errs high.

**Compositions.** Under the default preset every composition uses the
Dirichlet-multinomial, with one dispersion row per fleet and type
(`length_comp_theta`, `weight_comp_theta`; `init` 1, estimated), so the
data weigh themselves: a sample of size n counts as n (1 + theta) / (n +
theta).
[`opal_data_weights()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data_weights.md)
shows the weights after a fit. Each selectivity version with a form
starts from the pooled composition of the fleets that use it (all
fleets' when they have none): its mode and the lengths where it is half
the mode below and above give the logistic's 50% (lower half) and 95%
(mode) points, the double normal's peak and widths, and the double
Richards' 50% points. Catchability starts at the geometric mean of the
index (q is relative to the index's centred prediction, so this matches
the data's level in any units), with 0.2.0's bounds (0.001 to 10) scaled
by it. With `catchability_unit = "uncentred"` it starts at that level
over the unfished vulnerable stock (biomass for an index in weight, else
numbers) at the starting values, with bounds of 0.001 to 1000 times it.
Rows set this way have origin `"data"`.

**Default priors.** Under the default preset, opal 0.2.0's prior types
and SDs
([`get_priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_priors.md)),
centred on the starting values (0.2.0 centres selectivity on 0): `B0`
lognormal with SD 1 (of the log), `catchability` lognormal 1.5 (5 with
`catchability_unit = "uncentred"`, because it is then also a prior on
the size of the stock), `selectivity` the same prior on each slot's
estimation scale, in natural units (a location: normal, SD twice the
grid's SD; a width, offset or shape: lognormal, SD 2 of the log, 1 for
the double normal's widths; a probability: logit-normal, SD 2), growth
lognormal (`growth_L1` 0.1, `growth_L2` 0.2, `growth_k` 0.3, ...),
composition dispersion (`length_comp_theta`, `weight_comp_theta`)
lognormal 2. A `B0` the catch rule cannot derive (no positive catch)
starts at 1 with no prior, and a message says so. A prior applies on the
parameter's estimation scale (a lognormal prior on a log-transformed
parameter is a normal prior on its log), with no Jacobian, as in opal
0.2.0. Change them with
[`priors()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/priors.md),
e.g. `priors(cfg, "B0", prior = "none")`.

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
#> Defaults derived from the data: catchability longline_cpue 1.026 (the geometric mean of the index; bounds 0.001 to 10 times it); no selectivity rows for 'longline' yet: natural units need the model length bins (opal_config(length_bins = ), or length compositions) or, for age selectivity, the age classes (biology(n_age = )); form() writes them once they exist.
#> Default priors (opal 0.2.0's prior types and SDs, centred on the starting values, on each parameter's estimation scale): catchability lognormal SD 1.5 (of the log). Change them with priors().
cfg$parameters[, c("quantity", "parameter", "version", "index", "init",
                   "lower", "upper", "estimate")]
#>                 quantity                   parameter       version index
#> 1           catchability                catchability longline_cpue     1
#> 2      index_observation                 index_creep          <NA>     1
#> 3      index_observation              index_extra_sd          <NA>     1
#> 4      index_observation        index_hyperstability          <NA>     1
#> 5  recruitment_deviation       recruitment_deviation          <NA>     1
#> 6  recruitment_deviation       recruitment_deviation          <NA>     2
#> 7  recruitment_deviation       recruitment_deviation          <NA>     3
#> 8  recruitment_deviation recruitment_bias_adjustment          <NA>     1
#> 9  recruitment_deviation recruitment_bias_adjustment          <NA>     2
#> 10 recruitment_deviation recruitment_bias_adjustment          <NA>     3
#>        init        lower    upper estimate
#> 1  1.025986  0.001025986 10.25986     TRUE
#> 2  0.000000         -Inf      Inf    FALSE
#> 3  0.000000  0.000000000      Inf    FALSE
#> 4  1.000000  0.000000000      Inf    FALSE
#> 5  0.000000 -5.000000000  5.00000     TRUE
#> 6  0.000000 -5.000000000  5.00000     TRUE
#> 7  0.000000 -5.000000000  5.00000     TRUE
#> 8  1.000000         -Inf      Inf    FALSE
#> 9  1.000000         -Inf      Inf    FALSE
#> 10 1.000000         -Inf      Inf    FALSE
```
