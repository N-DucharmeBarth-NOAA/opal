# Update an Opal model configuration

Changes to the scientific configuration clear dependent fits, samples,
and reports. Metadata and optimiser controls do not alter the scientific
target. Defaults are resolved again when their upstream configuration
changes.

## Usage

``` r
opal_update(
  x,
  data,
  parameters,
  map,
  random,
  bounds,
  control,
  makeadfun_args,
  priors,
  metadata,
  lambdas,
  phases,
  outputs
)
```

## Arguments

- x:

  An `opal_obj`.

- data, parameters, map, random, bounds, control, makeadfun_args:

  As in
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

- priors:

  Optional replacement for `data$priors`.

- metadata:

  Named metadata to merge.

- lambdas:

  Optional replacement for `data$lambdas`.

- phases:

  Optional replacement for the phased-estimation setting, as in
  [`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md);
  `NULL` removes it.

- outputs:

  For an object of the new engine: another table of reported quantities
  in place of `x$config$outputs`. See the section on them.

## Value

An updated `opal_obj`; the input object is not modified.

## Details

Changes to data, priors, lambdas, parameters, maps, random effects,
bounds, or RTMB construction settings clear dependent fits, posteriors,
diagnostics, and projections. Metadata is merged, and optimiser controls
and `phases` can change without invalidating results. A supplied map is
retained unless explicitly replaced; check its dimensions when changing
parameter structure. A replacement `data$catch_obs_ysf` with NA, NaN or
infinite values is rejected with an error of class
`opal_data_catch_invalid`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).
A replacement `data` without `len_lower`, `len_upper` or `len_mid` gets
them, or is an error of class `opal_data_length_grid`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md);
so are `parameters` without the `weight` that made `len_mid`
unnecessary. Filling `len_mid` changes the data, so it clears a stored
fit made without it, even when `data` is the object's own list. A
`parameters$log_cpue_q` whose length is neither 1 nor the index count
(`data$n_index`, or the largest CPUE index when that is higher) is an
error of class `opal_obj_index_q_length`, as in
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md).

An object of the new engine (`opal_setup(cfg, engine = "event_walk")`)
keeps its configuration, which has to describe the model. `data`,
`parameters`, `map`, `random`, `bounds`, `priors` and `lambdas` are
therefore an error of class `opal_update_configured`, which names the
function that changes the configuration instead: change it there, run
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)
and make a new object. To start a fit from other values, use
`opal_fit(x, start = )`: the model stays the same, while
`parameter_values(init = )` under the default preset also moves the
default prior of the parameter. `control`, `phases`, `makeadfun_args`
and `metadata` work as above.

## Reported quantities

The table `outputs` of a configuration says which quantities get a
standard error. With the new engine it can be changed before and after a
fit: `opal_update(fit, outputs = )` keeps the fit, its check and the
posterior draws, optimises nothing, and stores the values and standard
errors at the estimates. `opal_derived(fit, "outputs")` gives them as a
table, one row for each quantity, time and partition.

A row is reported when `adreport` is `TRUE`. The quantities are
`"spawning_biomass"`, `"dynamic_unfished_spawning_biomass"`,
`"static_depletion"` and `"dynamic_depletion"` (reported by default),
`"recruitment"`, `"numbers"` (over the ages from `age_lower` to
`age_upper`, in years; `NA` is no limit) and `"vulnerable_biomass"`,
what the index named in `target` sees at the time of each of its
observations, in the model's unit of biomass or, for an index in
numbers, of numbers (column `units`). `by_partition = TRUE` gives the
values of each partition.

[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
and
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md)
calculate the values after their check when the table is not the default
one. For the default rows, which would make every fit take longer, use
`opal_update(fit, outputs = fit$config$outputs)`.

The standard errors are those of the delta method (`RTMB::sdreport()`).
They are `NA`, with a message that says why, where
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
gives none: when the Hessian is not positive definite, a parameter is at
a bound, or the fit stopped short of its optimum. They are also `NA` for
a value that is 0 or that no estimate changes. A fit whose stored
objective the model no longer gives is an error of class
`opal_update_outputs_objective`.

## See also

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
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)

## Examples

``` r
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
labelled <- opal_update(assessment, metadata = list(label = "Baseline"))
summary(labelled)
#> <opal_obj> configured
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: NA 
#> Fit check: not run  | MCMC check: not run 
# \donttest{
# Numbers at ages 2 to 5 with standard errors, after a fit on the new engine.
cfg <- opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                        inputs$parameters, inputs$map)
fit <- opal_fit(opal_obj(opal_setup(cfg, engine = "event_walk")), newton_steps = 5)
#> The first age class is shown as age 0 years (min_age) and has a mean length of 19.2 cm, which growth gives to age 1 year: this model was imported from opal 0.2.0, which counts the ages of growth, and with them the reference ages A1 and A2, from one step. If the fish are too long for the age shown, A1 and A2 were meant as ages that count from min_age: cfg <- parameter_values(cfg, "growth_ref_age_1", init = 1); cfg <- parameter_values(cfg, "growth_ref_age_2", init = 44). If the length is right, the same calls with init = 0 and init = 43 end this message.
#> All parameters are estimable
outputs <- fit$config$outputs
row <- outputs$quantity == "numbers"
outputs$adreport[row] <- TRUE
outputs$age_lower[row] <- 2
outputs$age_upper[row] <- 5
fit <- opal_update(fit, outputs = outputs)
tail(opal_derived(fit, "outputs"))
#>     year step    t partition  sex area morph quantity target age_lower
#> 375 2019   71 2019       all <NA> <NA>  <NA>  numbers   <NA>         2
#> 376 2020   72 2020       all <NA> <NA>  <NA>  numbers   <NA>         2
#> 377 2021   73 2021       all <NA> <NA>  <NA>  numbers   <NA>         2
#> 378 2022   74 2022       all <NA> <NA>  <NA>  numbers   <NA>         2
#> 379 2023   75 2023       all <NA> <NA>  <NA>  numbers   <NA>         2
#> 380 2024   76 2024       all <NA> <NA>  <NA>  numbers   <NA>         2
#>     age_upper units    value        se
#> 375         5 1000s 711.7286  58.51877
#> 376         5 1000s 688.2216  55.52131
#> 377         5 1000s 683.3651  56.05652
#> 378         5 1000s 560.1235  49.90936
#> 379         5 1000s 427.2192  49.19638
#> 380         5 1000s 693.7991 103.86771
# }
```
