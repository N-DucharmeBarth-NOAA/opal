# Summarise posterior parameters and derived model quantities

Evaluates each selected joint draw using its own biological inputs and
reports. Summaries are stored in the portable assessment object.

## Usage

``` r
opal_posterior(
  x,
  quantities = NULL,
  probs = c(0.025, 0.5, 0.975),
  draws = NULL,
  name = "posterior"
)
```

## Arguments

- x:

  An `opal_obj` with posterior draws.

- quantities:

  Numeric report names to summarise. By default the spawning biomass and
  both depletions: `"spawning_biomass_y"`, `"static_depletion_y"` and
  `"dynamic_depletion_y"`. For an object set up with
  `opal_setup(engine = "event_walk")` they are names in the column
  `quantity` of its table of outputs, `x$config$outputs`, by default
  those of the rows that a fit reports: spawning biomass, the unfished
  one, and both depletions.

- probs:

  Distinct, increasing quantile probabilities between zero and one.

- draws:

  Optional retained draw indices, in iteration-within-chain order.

- name:

  Name of the stored result.

## Value

An updated object.
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md)
returns long-form `parameters` and `reports` summaries, report
dimensions, draw identifiers, and the source MCMC validation status.
Element indices follow R's column order. With `engine = "event_walk"`,
`parameters` has the `label` and the `unit` of each parameter in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
and its mean, SD and quantiles are those of the draws in this unit.
`opal_derived(x, "posterior", names = "internal")` gives the same for
the engine's names and scale, such as `log_B0`. `reports` has the
columns of `opal_derived(x, "outputs")` (year, step, time, partition,
quantity, units and so on) with the summary of the draws in place of the
value and its standard error, and no dimensions.

## Details

Summaries never establish posterior acceptance. Non-finite report values
cause an error, rather than silently discarding draws. Marginal
posterior samples lacking random effects cannot be used. Use
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
to assess mixing, sampler diagnostics, bounds, and biology.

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
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
