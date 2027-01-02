# Review an Opakapaka Fit

## Review a saved assessment

This vignette upgrades the bundled legacy `opal_fit` to `opal_obj`. It
examines the portable fixed-effects opakapaka fit created for the
[Quickstart](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/quickstart.md).
It rebuilds the transient RTMB objective to verify the stored objective
and obtain predictions, without optimisation.

The bundled fit may have been saved under a different R version.
Portable integrity permits that difference while still checking model
compatibility and requiring the rebuilt objective to match the saved
value.

``` r

library(opal)

fit_path <- system.file("extdata", "opaka_quickstart_fit.rds", package = "opal")
if (!nzchar(fit_path)) {
  stop("The bundled opakapaka quickstart fit is unavailable.", call. = FALSE)
}
fit <- opal_read(fit_path)
fit
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Fit check: not run  | MCMC check: not run
summary(fit)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Fit check: not run  | MCMC check: not run
```

### CPUE fit

``` r

plot_cpue(fit)
```

![](opakapaka-fit-review_files/figure-html/cpue-fit-1.png)

### Diagnostics

The compact estimability result and maximum absolute gradient were saved
with the fit. They can be inspected without creating a new objective.

``` r

list(
  estimability = fit$fit$estimability,
  maximum_gradient = fit$fit$diagnostics$max_gradient
)
#> $estimability
#> $estimability$status
#> [1] "estimable"
#> 
#> $estimability$message
#> [1] "All 127 active fixed-effect parameters are estimable."
#> 
#> $estimability$n_parameters
#> [1] 127
#> 
#> $estimability$n_non_estimable_combinations
#> [1] 0
#> 
#> $estimability$implicated_parameters
#> character(0)
#> 
#> 
#> $maximum_gradient
#> [1] 1.220261e-11
```

Refresh the reusable fit checks with
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).
The stage remains `fitted` whether checks pass or fail; inspect the
validation record before interpreting the assessment.

``` r

fit <- opal_check(fit, scope = "fit")
fit$validation$fit$metrics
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
summary(fit)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 1.2e-11 
#> Fit check: passed  | MCMC check: not run
```

The bundled fit was polished with Newton steps after two optimiser
passes, so its maximum gradient is far below the default `0.001`
tolerance. A fit’s maximum gradient can exceed the tolerance even with
optimiser convergence code zero. That is a failed diagnostic check, not
a read or migration failure; the
[Quickstart](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/quickstart.md)
and [projection
guide](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/projections.md)
demonstrate Newton steps and bounded continuation before using a fit
that passes the checks.

### Is this the best minimum?

A fit that passes its checks is a proper local minimum, not necessarily
the best one.
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
fits the model from several starts and groups the end points into
minima. Here it runs the quickstart model from the default start and
seven jittered starts (the seeds and scale of opal’s timing benchmark).
The objective is the negative log-likelihood (with priors and
penalties), so smaller is better.

``` r

inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
starts <- opal_jitter(assessment, n = 7L, seed = 174L)
ms <- opal_multistart(assessment, starts, newton_steps = 5L, keep = "minima",
                      summarise = function(f) {
                        c(log_B0 = f$fit$opt$par[["log_B0"]],
                          final_depletion = tail(opal_report(f)$static_depletion_y, 1))
                      })
ms$minima[, c("minimum", "objective", "n_starts", "delta", "check_passed",
              "log_B0", "final_depletion")]
#>   minimum objective n_starts     delta check_passed   log_B0 final_depletion
#> 1       1  1831.669        1 0.0000000         TRUE 8.419435       0.6837257
#> 2       2  1832.412        7 0.7431127         TRUE 8.411625       0.6815881
```

The 8 starts (the default and 7 jitters) end in 2 minima. The better
one, with objective 1831.669, is reached from 1 of them (jitter_1); the
other 7, including the default start, end at 1832.412. Both pass
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).
The bundled fit is at the second: its objective is 1832.412, worse by
0.743 than the best one found.

The two minima differ mainly in one selectivity parameter, par_sel\[1,
2\] (-2.759 at the better minimum, -2.178 at the other). `opt$par` lists
it as par_sel\[2\], and
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
maps that name to element par_sel\[1, 2\] of the `par_sel` matrix. The
minima barely differ in derived quantities: final depletion is 0.6837 at
the better minimum and 0.6816 at the other.

opal keeps the bundled fit, and the reference values that the tests
compare against, at the default start’s minimum on purpose: the
quickstart, the guides and the stored results then agree with what
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
gives from the default start. Treat this as an example of what
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
is for. For your own model, run it from several jittered starts before
settling on a fit, and compare the minima it finds (see
[`?opal_multistart`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
and
[`?opal_jitter`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)).

### Continue and save the assessment

Metadata changes preserve the fitted result. Configuration changes
through
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
clear dependent results so that another fit or sampler run cannot
accidentally use stale outputs.

``` r

fit <- opal_update(fit, metadata = list(label = "Reviewed baseline"))
path <- tempfile(fileext = ".rds")
opal_save(fit, path)
restored <- opal_read(path, rebuild = TRUE)
stopifnot(isTRUE(all.equal(opal_report(fit), opal_report(restored))))
unlink(path)
```

See the [projection
guide](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/projections.md)
to carry this object into a future-catch scenario, or
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
to add posterior sampling.

### OSA residuals and further analyses

Use `fit <- opal_osa(fit)` followed by `plot_osa_sdnr(fit)` to compare
observation residual dispersion across datasets. The [assessment-tools
guide](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/assessment-tools.md)
shows this figure, composition fits, posterior analysis, and sensitivity
workflows.
