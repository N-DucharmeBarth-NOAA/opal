# Attach an externally optimised Opal fit

Attach a result from an external optimiser to the configuration that
produced it. The objective, parameter layout, and bounds are verified
before retaining the point. For ordinary optimisation, use
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md).

On an object that is already fitted and has random effects, the point is
evaluated with the inner (Laplace) optimisation starting from the
configured random effects, as for an unfitted object, not from the
stored fit's; reattaching a stored optimum can therefore change its
`last_par_best` in the last digits. A fit that
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
attached through its retry from the fitted random effects (see there)
may not re-attach from the configured random effects.

## Usage

``` r
opal_attach_fit(
  x,
  opt,
  check = TRUE,
  check_args = list(),
  diagnostics = list()
)
```

## Arguments

- x:

  A configured `opal_obj`.

- opt:

  Optimiser result with named `par`, `objective`, and `convergence`.

- check:

  Run fitting diagnostics after attachment.

- check_args:

  Named arguments passed to
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).

- diagnostics:

  Named list of portable optimisation diagnostics stored as
  `x$fit$diagnostics`, replacing any held by `x`. The default
  [`list()`](https://rdrr.io/r/base/list.html) stores none.
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  stores its record here under `optimisation` (`n_passes`, `passes` and,
  when they apply, `start`, `newton` and `attach`, the retry of the
  final attach); custom-optimiser workflows can record timings,
  gradients or multi-start results the same way instead of in provenance
  metadata. Diagnostics are not part of the fit identity.
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  and
  [`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
  read `optimisation$elapsed` as `list(build, passes, total)` (seconds);
  a single number counts as the total, and any other shape reads as
  `NA`.

## Value

A fitted `opal_obj`.

## See also

Other assessment workflow:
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
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md),
[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md),
[`opal_project()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_project.md),
[`opal_report()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_report.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
#> Warning: The opal_model implementation checksum differs from the saved fit. The saved fit used opal 0.1.5; the current version is 0.2.3.
# Reattach the already verified optimum; no optimisation is performed.
assessment <- opal_attach_fit(assessment, assessment$fit$opt, check = FALSE)
#> Warning: The model implementation checksum differs from the saved object.
#> Warning: The model implementation checksum differs from the saved object.
```
