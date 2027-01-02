# Build a phased-estimation setting from parameter names

Puts whole parameters into estimation phases, for
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)'s
`phases`. Each named parameter's estimated elements are all in the given
phase; elements the map fixes are `NA`; parameters not named are in
phase 1.

## Usage

``` r
opal_phases(x, ..., names = c("readable", "internal"))
```

## Arguments

- x:

  An `opal_obj` whose parameters and map are resolved (run
  [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  first if they are not).

- ...:

  Named phase numbers, one whole number of at least 1 per parameter,
  e.g. `par_sel = 2, rdev_y = 3`. On an object of the new engine
  (`opal_setup(engine = "event_walk")`) by readable name, e.g.
  `recruitment_deviation = 2`; see Details.

- names:

  For an object of the new engine: `"readable"`, the default, or
  `"internal"` names in `...`.
  [`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md)
  has both. An object of the engine of opal 0.2.0 has internal names
  only.

## Value

The cumulative `phases` list (see
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)),
checked against `x`. Pass it to `opal_update(x, phases = )`; `x` is not
changed.

## Details

Phases must run from 1 without gaps, counting phase 1 for the parameters
not named, and random-effect parameters must be in the last phase. Put a
random effect's hyperparameters (such as `log_sigma_r` for `rdev_y`) in
the last phase with it: in an earlier phase they would be estimated from
the deviations held at their starting values and whatever else uses
them, not from the variability of the random effects (see
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)).

**Readable names** (new engine) are the words of
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md),
whose argument `phase` sets phases in the configuration: a parameter for
all its estimates (`selectivity = 2`), a quantity where a parameter
belongs to several (`selectivity_length = 2`), or the label of one
estimate in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
(`"longline:l50" = 2`). A label of a shared estimate means all that
share it. With `names = "internal"` a name is that of a whole vector of
the engine (`par_sel = 2, rdev_est = 3`). The list that is returned and
stored has the internal names in both cases, because it has a value for
each element of a vector; it prints with readable names when these were
given, and so do the phases in
[`summary()`](https://rdrr.io/r/base/summary.html) of an object. The
progress of
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
(`verbose = 1`) and
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
have the internal names.

A name cannot be given to one estimate beside that of its parameter with
another phase. For all of a parameter in one phase and a part of it in
another, give the phases in the configuration, where a later call of
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
counts; see the last example.

For phases that hold part of a parameter, or hold a parameter again in a
later phase, give `phases` in its explicit form (see
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)).

## See also

[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
for how phases are fitted and recorded.

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md),
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
[`opal_example_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_example_inputs.md),
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md),
[`opal_io`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_io.md),
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md),
[`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md),
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
phases <- opal_phases(assessment, par_sel = 2, rdev_y = 2)
assessment <- opal_update(assessment, phases = phases)
summary(assessment)
#> <opal_obj> built
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 2 
#>   1: + log_B0, log_cpue_q, init_rdev_a
#>   2: + par_sel, rdev_y
# \donttest{
# The new engine takes readable names.
cfg <- opal_from_legacy(inputs$data, list(first_year = 1, dt = 1), inputs$parameters,
                        inputs$map)
assessment <- opal_obj(opal_setup(cfg, engine = "event_walk"))
#> The first age class is shown as age 0 years (min_age) and has a mean length of 19.2 cm, which growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too long for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, "growth_ref_age_1", init = 1); cfg <- parameter_values(cfg, "growth_ref_age_2", init = 44). If the length is right, the same calls with init = 0 and init = 43 end this message.
phases <- opal_phases(assessment, selectivity = 2, recruitment_deviation = 2)
summary(opal_update(assessment, phases = phases))
#> <opal_obj> configured
#> Engine: event_walk (opal_model_contract_v7)
#> Forms: growth von_bertalanffy; growth variability cv; selectivity length logistic ('fleet_1' and 'fleet_2'); selectivity length double_normal ('fleet_3') 
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 2 
#>   1: + B0, initial_deviation, catchability
#>   2: + recruitment_deviation, selectivity
# All recruitment deviations in phase 2, but that of model year 3 in phase 3.
cfg <- parameter_values(cfg, "recruitment_deviation", phase = 2)
cfg <- parameter_values(cfg, "recruitment_deviation", years = 3, phase = 3)
assessment <- opal_obj(opal_setup(cfg, engine = "event_walk"))
#> The first age class is shown as age 0 years (min_age) and has a mean length of 19.2 cm, which growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too long for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, "growth_ref_age_1", init = 1); cfg <- parameter_values(cfg, "growth_ref_age_2", init = 44). If the length is right, the same calls with init = 0 and init = 43 end this message.
summary(assessment)
#> <opal_obj> configured
#> Engine: event_walk (opal_model_contract_v7)
#> Forms: growth von_bertalanffy; growth variability cv; selectivity length logistic ('fleet_1' and 'fleet_2'); selectivity length double_normal ('fleet_3') 
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 3 
#>   1: + B0, initial_deviation, catchability, selectivity
#>   2: + recruitment_deviation[1], recruitment_deviation[2], recruitment_deviation[4], recruitment_deviation[5], recruitment_deviation[6] and 69 more
#>   3: + recruitment_deviation[3]
# }
```
