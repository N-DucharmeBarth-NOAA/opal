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
  min_ess = 400,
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

  Maximum absolute fitting gradient over the parameters not held at a
  bound (see Details).

- max_rhat:

  Maximum rank-normalised R-hat.

- min_ess:

  Minimum bulk and tail effective sample sizes, 400 by default as
  recommended for results that advice is based on (Vehtari et al. 2021;
  Monnahan 2024). A smaller one, such as 100, is fine while you explore
  a model, not for its final run.

- stop_on_failure:

  Stop rather than warn when a check fails. The error, of class
  `opal_check_failed`, has the object with its results, such as new
  draws: `rlang::last_error()$object`, or in a script
  `tryCatch(..., opal_check_failed = function(e) e$object)`.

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
imported parameter draws are usable. For a model set up with
`opal_setup(engine = "event_walk")` the table `metrics$parameters` also
has the `label` of each parameter in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md).

**Quantities of interest.** The limits on R-hat and effective sample
size apply also to spawning biomass and to static and dynamic depletion
at every time step, since these can mix worse than every parameter. (A
data list with seasons for the engine of opal 0.2.0, made without
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md),
has them once a year, and so has its check.) The table
`metrics$quantities` has the numbers, and in `finite` whether a quantity
is finite in every draw; one that is not fails the check. It says how
well a quantity was sampled, not what its value is; for that see
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md).
A quantity that is the same in every draw, such as static depletion
before any fishing, is left out. With `opal_mcmc(laplace = TRUE)` there
is no such table, because the quantities need the random effects.

**When the check of the draws fails**, the warning says what failed and
what to try. All are arguments of
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md).

- R-hat above, or effective sample size below its limit: run longer
  chains, with a larger `num_warmup` and `num_samples`. If one parameter
  or quantity stays far behind the others, look at its prior, its bounds
  and the data that inform it.

- A parameter that is the same in every draw, or chains that stand at
  different values (an infinite R-hat): the sampler could not move. Look
  at the starting values and the bounds.

- Divergences: `control = list(adapt_delta = 0.95)`, or closer to 1,
  which takes smaller steps. Longer chains do not remove them. If some
  remain, the posterior has a shape that the sampler cannot follow: a
  more informative prior or fewer parameters can help.

- Iterations at the largest tree depth: a larger `max_treedepth`, such
  as `control = list(max_treedepth = 12)`. Each step deeper can double
  the time.

- Draws that fail the checks of biology or bounds: they are in
  `metrics$biology$failures` with their reasons. Such values are
  possible under the priors and the data, so look at these.

[`summary()`](https://rdrr.io/r/base/summary.html) of a sampled model
shows the smallest effective sample size, the largest R-hat, the
divergences and the iterations at the largest tree depth, also of a
check that passed. Report the first three with the results (Monnahan
2024).

**Convergence at bounds.** A parameter is held at a bound when it lies
within a small tolerance of the bound (`1e-6` of the bound range, or
`1e-8` of the bound's magnitude when the other bound is infinite) and
its gradient points out of the feasible region (positive at a lower
bound, negative at an upper bound). Such an optimum satisfies the
Karush-Kuhn-Tucker conditions although the gradient is not zero, and, as
SS3 does, the check accepts it: the gradient criterion uses
`max_gradient_kkt`, the maximum absolute gradient over the parameters
not held, and the positive-definite Hessian criterion uses the Hessian
of those parameters, except those held with a gradient within
`gradient_tolerance` (weakly active: their curvature is still tested). A
parameter at a bound whose gradient points into the feasible region is
not held, so its gradient still counts. Every other criterion decides as
before. The metrics give `status` (`"converged"`,
`"converged at bounds"` or `"check failed"`, from the check's result: a
failed check reads `"check failed"` whichever criterion failed),
`at_bounds` (a data frame of the held parameters: `parameter`, `value`,
`bound`, `bound_value`, `gradient` and `label`, the name as in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md),
equal to `parameter` for a model with no record; `value` and
`bound_value` are on the engine scale), `kkt_masked` (their names),
`max_gradient` (all parameters) and `positive_hessian_full` (the full
Hessian). When the Hessian test that decides the check fails (or the
estimability check cannot factorise the Hessian), the check also tests
the BLAS library, since a faulty one gives wrong factorisations, and
records the faults in `blas` (`character(0)`: none found; `NA`: the BLAS
check itself failed); `blas` is absent when no test was needed, and a
fault is named in a warning (the failure warning, or its own when the
check passes). A factorisation that errors fails the test and is kept in
`hessian_error` (only the error of the test that decides the check;
`status` is also `"check failed"` when the check itself errors). When
parameters are held, the check warns (class `opal_converged_at_bounds`)
that Hessian-based uncertainty and estimability for them are unreliable,
and
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
warns that their posteriors are truncated by the bounds (class
`opal_posterior_at_bounds`). As SS3 users do, fix such a parameter or
change its bounds: widen them (`opal_update(x, bounds = ...)`, or
`lower`/`upper` in
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md))
or fix it (map it to `NA`, or
`parameter_values(..., estimate = FALSE)`). For a model set up with
`opal_setup(engine = "event_walk")` only
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md)
does either.

Fit checks also warn when a zero likelihood lambda leaves an estimated
parameter unidentified (for example `log_cpue_q` for an index with
`lambdas$cpue = 0`), and list those cases in
`metrics$lambda_identifiability`; this does not fail the check. A fit
check also says (a message of class `opal_init_bias_adj_default`) when
initial deviations are estimated and the data have no `init_bias_adj_a`,
which then is 0: about right for a penalised fit, but random-effect and
MCMC fits need 1, or 1/m for a deviation that `m` ages share. The result
is unchanged.

The biology check also warns about negative observed catch (such as
MFCL's `-1` code) in `metrics$biology$warnings`, with the cells in
`metrics$biology$invalid_catch`. It fails the check only when the
negative cells change whether the model treats a fleet as having catch
(see
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md)).
A record stored by an earlier version that failed only for a negative
catch stays failed until `opal_check()` is run again. The record is
stored in `x$validation[[scope]]`, including metrics, settings, and the
identity of the checked result. These checks do not establish scientific
adequacy of a model or projection scenario.

R-hat and the bulk and tail effective sample sizes are those of Vehtari
et al. (2021), computed by the posterior package.

## References

Monnahan, C.C. 2024. Toward good practices for Bayesian data-rich
fisheries stock assessments using a modern statistical workflow.
Fisheries Research 275: 107024.
[doi:10.1016/j.fishres.2024.107024](https://doi.org/10.1016/j.fishres.2024.107024)

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Bürkner, P.-C.
2021. Rank-normalization, folding, and localization: An improved R-hat
for assessing convergence of MCMC (with discussion). Bayesian Analysis
16: 667-718. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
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
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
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
#> $at_bounds
#> [1] parameter   value       bound       bound_value gradient    label      
#> <0 rows> (or 0-length row.names)
#> 
#> $positive_hessian
#> [1] TRUE
#> 
#> $positive_hessian_full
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
#>      initial_equilibrium          harvest_penalty               population 
#>                     TRUE                     TRUE                     TRUE 
#>                mortality                 maturity       spawning_potential 
#>                     TRUE                     TRUE                     TRUE 
#>                   weight              selectivity                steepness 
#>                     TRUE                     TRUE                     TRUE 
#>              recruitment          spawning_output                  harvest 
#>                     TRUE                     TRUE                     TRUE 
#>                depletion catch_observations_valid     catch_reconstruction 
#>                     TRUE                     TRUE                     TRUE 
#> 
#> $biology$warnings
#> character(0)
#> 
#> $biology$invalid_catch
#> [1] fleet  year   season step   value  kind  
#> <0 rows> (or 0-length row.names)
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
#> $status
#> [1] "converged"
#> 
```
