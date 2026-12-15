# Check fitted or sampled Opal results

Checks retain the object even when diagnostics fail. Validation records
are tied to the exact fitted or sampled state and are separate from
lifecycle stage. Short MCMC smoke tests are not evidence of convergence.

## Usage

``` r
opal_check(
  x,
  scope = c("fit", "mcmc"),
  gradient_tolerance = 0.001,
  max_rhat = 1.01,
  min_ess = 100,
  stop_on_failure = FALSE,
  penalty_tolerance = 1e-10,
  catch_tolerance = 1e-06
)
```

## Arguments

- x:

  An `opal_obj`.

- scope:

  Check the fitted optimum or MCMC.

- gradient_tolerance:

  Maximum absolute fitting gradient.

- max_rhat:

  Maximum rank-normalised R-hat.

- min_ess:

  Minimum bulk and tail effective sample sizes.

- stop_on_failure:

  Stop rather than warn when a check fails.

- penalty_tolerance, catch_tolerance:

  Biological thresholds as in
  [`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md).

## Value

The object with an attached validation record.

## Details

Fit checks cover optimiser convergence, maximum absolute gradient, a
positive-definite Hessian, parameter bounds, and finite non-negative
numbers at age, plus the biological checks in
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md).
Random-effect fits use a numerical Hessian of the marginal objective via
[`stats::optimHess()`](https://rdrr.io/r/stats/optim.html); RTMB's exact
Hessian is used for fixed-effect fits when available. The Hessian is
positive definite when [`chol()`](https://rdrr.io/r/base/chol.html)
succeeds or, if [`chol()`](https://rdrr.io/r/base/chol.html) fails, when
the smallest eigenvalue of its symmetric part exceeds
`n * .Machine$double.eps` times the largest absolute eigenvalue (some
BLAS builds make [`chol()`](https://rdrr.io/r/base/chol.html) fail on
positive-definite matrices). Every retained joint posterior draw is
checked for bounds and biology. MCMC checks also require at least two
chains, finite R-hat and effective sample sizes within the thresholds,
known sampler diagnostics, no divergences, and no maximum-tree-depth
hits. Missing sampler diagnostics prevent a passing MCMC check, even if
imported parameter draws are usable. Fit metrics also report
`max_gradient_kkt`, the maximum absolute gradient over the parameters
not held at a bound, and `kkt_masked`, the names of the held parameters:
those within `1e-8` of a bound with the gradient pointing out of the
feasible region (positive at a lower bound, negative at an upper bound),
where the optimum satisfies the Karush-Kuhn-Tucker conditions although
the gradient is not zero. These are reported only: the check still
passes or fails on `max_gradient`. Fit checks also warn when a zero
likelihood lambda leaves an estimated parameter unidentified (for
example `log_cpue_q` for an index with `lambdas$cpue = 0`), and list
those cases in `metrics$lambda_identifiability`; this does not fail the
check. The record is stored in `x$validation[[scope]]`, including
metrics, settings, and the identity of the checked result. These checks
do not establish scientific adequacy of a model or projection scenario.

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md),
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md),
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
#> Warning: The saved fit used opal 0.1.5; the current version is 0.2.1.
assessment <- opal_check(assessment, scope = "fit")
#> All parameters are estimable
assessment$validation$fit$metrics
#> $convergence
#> [1] 0
#> 
#> $max_gradient
#> [1] 1.220261e-11
#> 
#> $max_gradient_kkt
#> [1] 1.220261e-11
#> 
#> $kkt_masked
#> character(0)
#> 
#> $positive_hessian
#> [1] TRUE
#> 
#> $inside_bounds
#> [1] TRUE
#> 
#> $valid_population
#> [1] TRUE
#> 
#> $lambda_identifiability
#> character(0)
#> 
#> $biology
#> $biology$passes
#> [1] TRUE
#> 
#> $biology$checks
#>  initial_equilibrium      harvest_penalty           population 
#>                 TRUE                 TRUE                 TRUE 
#>            mortality             maturity   spawning_potential 
#>                 TRUE                 TRUE                 TRUE 
#>               weight          selectivity            steepness 
#>                 TRUE                 TRUE                 TRUE 
#>          recruitment      spawning_output              harvest 
#>                 TRUE                 TRUE                 TRUE 
#>            depletion catch_reconstruction 
#>                 TRUE                 TRUE 
#> 
#> $biology$metrics
#> $biology$metrics$initial_penalty
#> [1] 0
#> 
#> $biology$metrics$total_penalty
#> [1] 0
#> 
#> $biology$metrics$max_harvest
#> [1] 0.09746108
#> 
#> $biology$metrics$max_relative_catch_error
#> [1] 6.704801e-10
#> 
#> 
#> 
```
