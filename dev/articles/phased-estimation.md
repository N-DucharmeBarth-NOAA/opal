# Phased Estimation

Stock assessment software such as ADMB-based models and Stock Synthesis
can estimate parameters in *phases*. Early phases estimate a few
well-determined parameters, such as the biomass scale, while the others
are held at their starting values. Later phases free more parameters,
each starting from where the previous phase stopped. The last phase
estimates every parameter the model estimates. Phasing can help a fit
that wanders from poor starting values. It can also send a fit to a
different local minimum.

In opal, phases are a setting on the assessment object, stored next to
its `map`. This article shows how to set them, fit with them, and read
what the fit records. It uses the bundled Opakapaka model, which fits
well in a single phase. The point is the mechanics, and an honest look
at what phasing changes for this model.

## Set up the model

``` r

library(opal)

inputs <- opaka_quickstart_inputs()
assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
table(names(opal_rtmb(assessment)$par))
#> 
#> init_rdev_a      log_B0  log_cpue_q     par_sel      rdev_y 
#>          44           1           2           5          75
```

The model estimates the biomass scale `log_B0`, two catchabilities
`log_cpue_q`, initial age-structure deviations `init_rdev_a`, five
selectivity parameters `par_sel` and the recruitment deviations
`rdev_y`.

## Choose the phases

[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
puts whole parameters into phases by name. Parameters not named are in
phase 1, and elements the map fixes are `NA`. It returns the `phases`
setting, which
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
stores on the object. Here, selectivity and the recruitment deviations
wait for phase 2:

``` r

phases <- opal_phases(assessment, par_sel = 2, rdev_y = 2)
phased <- opal_update(assessment, phases = phases)
summary(phased)
#> <opal_obj> built
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 2 
#>   1: + log_B0, log_cpue_q, init_rdev_a
#>   2: + par_sel, rdev_y
```

`phases` is an optimisation setting, like the optimiser `control`. It is
not part of the model’s identity, so changing it does not clear a fit.

## Fit in phases

[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
reads the phases from the object. Phase 1 estimates its free parameters
with the others held at their starting values. Phase 2 frees the rest
and estimates the full model, starting where phase 1 ended. The Newton
steps and
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
then run on the full model, as in a one-phase fit. With `verbose = 1`
each phase is announced before its optimiser passes:

``` r

fit_phased <- opal_fit(phased, newton_steps = 5L, verbose = 1)
#> opal_fit: phase 1/2: 47 of 127 parameters free (log_B0, log_cpue_q, init_rdev_a)
#> opal_fit: pass 1/2: objective 2062.069009, convergence 0, max gradient 1.49e-02, 36 iterations, 0.0 s
#> opal_fit: pass 2/2: objective 2062.069009, convergence 0, max gradient 1.53e-03, 13 iterations, 0.0 s
#> opal_fit: phase 2/2: all 127 parameters free
#> opal_fit: pass 1/2: objective 1832.412128, convergence 0, max gradient 5.08e-03, 114 iterations, 0.1 s
#> opal_fit: pass 2/2: objective 1832.412128, convergence 0, max gradient 5.90e-03, 24 iterations, 0.0 s
#> opal_fit: Newton polish: 2 steps, max gradient 5.90e-03 -> 8.14e-12, stopped: gradient below target
#> All parameters are estimable
#> opal_fit: done in 2.4 s; check passed (max gradient 8.14e-12)
```

The same model fitted in one phase, from the same starting values, and
the two fits side by side with
[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md):

``` r

fit_one <- opal_fit(assessment, newton_steps = 5L)
opal_compare(`one phase` = fit_one, `two phases` = fit_phased, what = "fit")
#> <opal_comparison> 2 fits; reference: one phase
#>         fit objective       delta n_par convergence max_gradient
#>   one phase   1832.41 4.54747e-13   127           0  7.32764e-12
#>  two phases   1832.41 0.00000e+00   127           0  8.13549e-12
#>  positive_hessian check_passed
#>              TRUE         TRUE
#>              TRUE         TRUE
```

The objective is the negative log-likelihood, priors and penalties
included, so a smaller objective is a better fit. Both fits reach the
same minimum here and pass the checks. Opakapaka does not need phasing
from its default starting values.

## What the fit records

Each phase is recorded in `fit$diagnostics$optimisation$phases`, and
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
returns the records as a table: the parameters with any element free
(`free`), the number of free estimated parameters (`n_free`), the
objective and maximum gradient at the end of the phase, the number of
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) passes and the elapsed
time:

``` r

records <- opal_phase_records(fit_phased)
records
#> <opal_phase_records> 2 phases
#>  phase                                             free n_free objective
#>      1                  log_B0, log_cpue_q, init_rdev_a     47   2062.07
#>      2 log_B0, log_cpue_q, par_sel, rdev_y, init_rdev_a    127   1832.41
#>  max_gradient max_gradient_kkt n_passes elapsed
#>    0.00152843       0.00152843        2   0.479
#>    0.00589793       0.00589793        2   0.108
#> (list columns not shown: par, active)
```

Phase 1 fits fewer parameters, so it ends at a worse objective. Its
objective is the full objective with the held parameters fixed, so it
can be compared with the final one.

The table also has two list columns: `par`, the full parameter vector at
the end of each phase, named like `fit$fit$opt$par`, and `active`, which
is `TRUE` where an element was free in that phase. The selectivity
parameters were held at their starting values through phase 1:

``` r

start <- opal_rtmb(phased, fresh = TRUE)$par
held <- names(start) == "par_sel"
rbind(start = start[held], end_of_phase_1 = records$par[[1]][held],
      final = fit_phased$fit$opt$par[held])
#>                   par_sel   par_sel   par_sel   par_sel   par_sel
#> start          -0.4523274 -1.851569 -1.067091 -2.316823 -1.522795
#> end_of_phase_1 -0.4523274 -1.851569 -1.067091 -2.316823 -1.522795
#> final          -0.4042317 -2.178240 -1.127443 -2.212273 -1.823976
all(!records$active[[1]][held])
#> [1] TRUE
```

The stored records also keep each phase’s
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) results as returned
(`fit$diagnostics$optimisation$phases[[k]]$passes`), whose `par` covers
only that phase’s free elements. `par` and `active` place them in the
full vector.

## Explicit phase sets

[`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
writes the *cumulative* form: an element enters at its phase and stays
free afterwards. The *explicit* form lists, for each phase, which
elements are free (`TRUE`), held (`FALSE`) or fixed by the map (`NA`).
Parameters left out of a phase are free in it. This form can hold a
parameter again in a middle phase, or free only part of a parameter.
Here `log_B0` is held in phase 2 while selectivity and the recruitment
deviations adjust, then freed again in phase 3:

``` r

held_first <- lapply(opal_phases(assessment, par_sel = 2, rdev_y = 2),
                     function(v) v != 2)
explicit <- opal_update(assessment, phases = list(
  held_first,
  list(log_B0 = FALSE),
  list()
))
summary(explicit)
#> <opal_obj> built
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Fit check: not run  | MCMC check: not run 
#> Phases: 3 
#>   1: + log_B0, log_cpue_q, init_rdev_a
#>   2: + par_sel, rdev_y; - log_B0
#>   3: + log_B0
fit_explicit <- opal_fit(explicit, newton_steps = 5L)
opal_compare(`one phase` = fit_one, `three explicit phases` = fit_explicit, what = "fit")
#> <opal_comparison> 2 fits; reference: one phase
#>                    fit objective       delta n_par convergence max_gradient
#>              one phase   1832.41 0.00000e+00   127           0  7.32764e-12
#>  three explicit phases   1832.41 9.09495e-13   127           0  8.90132e-09
#>  positive_hessian check_passed
#>              TRUE         TRUE
#>              TRUE         TRUE
```

`held_first` turns the cumulative numbers into the first phase’s set:
`FALSE` for the selectivity and recruitment elements, `NA` where the map
fixes them.

## The phase plan, like the start, picks the minimum

The Opakapaka objective has two local minima, a better and a worse one,
which differ mainly in one selectivity parameter. Which one a fit
reaches depends on where it starts, and on the phase plan.
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
fits the model from several starts and groups the end points into
minima. Here it runs the same jittered starts (the timing benchmark’s)
with and without phases:

``` r

starts <- opal_jitter(assessment, n = 7L, seed = 174L)
ms_one <- opal_multistart(assessment, starts, newton_steps = 5L)
ms_phased <- opal_multistart(phased, starts, newton_steps = 5L)
data.frame(
  start = ms_one$table$start,
  one_phase = ms_one$table$objective,
  one_phase_check = ms_one$table$check_passed,
  two_phases = ms_phased$table$objective,
  two_phases_check = ms_phased$table$check_passed
)
#>      start one_phase one_phase_check two_phases two_phases_check
#> 1    start  1832.412            TRUE   1832.412             TRUE
#> 2 jitter_1  1831.669            TRUE   1832.412             TRUE
#> 3 jitter_2  1832.412            TRUE   1832.412             TRUE
#> 4 jitter_3  1832.412            TRUE   1832.412             TRUE
#> 5 jitter_4  1832.412            TRUE   1832.412             TRUE
#> 6 jitter_5  1832.412            TRUE   1832.412             TRUE
#> 7 jitter_6  1832.412            TRUE   1832.412             TRUE
#> 8 jitter_7  1832.412            TRUE   1832.412             TRUE
```

The worse minimum’s objective is 0.743 above the better one’s. Of the 8
starts, 1 reach the better minimum in one phase and 0 with selectivity
held in phase 1. In this run, holding selectivity at its starting values
while the scale, catchability and initial deviations adjust settles the
fits in the basin of the worse minimum before selectivity is freed.
Every fit passes its checks: both minima are proper local minima.
Phasing changes where a fit goes; it is not a remedy for local minima. A
phase plan is one more way to start a fit, so compare plans and starts
with
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
rather than trusting any single fit:

``` r

ms_one$minima[, c("minimum", "objective", "n_starts", "delta")]
#>   minimum objective n_starts     delta
#> 1       1  1831.669        1 0.0000000
#> 2       2  1832.412        7 0.7431127
ms_phased$minima[, c("minimum", "objective", "n_starts", "delta")]
#>   minimum objective n_starts delta
#> 1       1  1832.412        8     0
```

[`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
with `parameters = TRUE` shows where the two minima differ: the best
multi-start fit is at the better minimum, and the one-phase fit from the
default start at the worse one.

``` r

minima <- opal_compare(better = ms_one$fit, worse = fit_one, parameters = TRUE)
minima[, c("fit", "objective", "delta", "max_abs_par_diff", "largest_diff")]
#> <opal_comparison> 2 fits
#>     fit objective    delta max_abs_par_diff largest_diff
#>  better   1831.67 0.000000          0.00000         <NA>
#>   worse   1832.41 0.743113          0.58068   par_sel[2]
```

`largest_diff` names parameters in the order of `fit$fit$opt$par`, where
`par_sel[2]` is the second *estimated* selectivity parameter, not
element 2 of the `par_sel` matrix.
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
converts between the two:

``` r

opal_par_index(assessment, minima$largest_diff[[2]])
#> $`par_sel[2]`
#> [1] "par_sel[1, 2]"
opal_par_index(assessment, "par_sel[1, 2]", to = "par")
#> par_sel[1, 2] 
#>  "par_sel[2]"
```

A larger model tells a similar story. On the Indian Ocean yellowfin AGE
model (see [the IO yellowfin case
study](https://n-ducharmebarth-noaa.github.io/opal/dev/articles/io-yft-ss3-comparison.md)),
fitted from SS3’s solution and 12 jittered starts with
`newton_steps = 5` and a check gradient tolerance of `1e-4`, phasing
selectivity showed no clear benefit. It reached the better minimum from
12 of 13 starts against 11 of 13 in one phase, found a third minimum
once, and took about 20% longer per fit.

## Random effects

Random-effect parameters can be free only in the last phase. Earlier
phases are fixed-effect fits with the random effects held at their
starting values (here zero recruitment deviations). The last phase uses
the Laplace approximation, as a one-phase fit does. Two consequences:

- An earlier phase’s objective is the joint objective at the held random
  effects. It cannot be compared with the last phase’s, which is the
  Laplace approximation to the marginal likelihood.
- Free a random effect’s hyperparameters with it, in the last phase.
  Here that is the recruitment standard deviation `log_sigma_r` for
  `rdev_y`. In an earlier phase it would be estimated from the
  deviations held at zero and whatever else uses it, such as opal’s
  recruitment bias correction. It would not be estimated from the
  variability of the deviations.

The Opakapaka recruitment deviations as random effects, with
`log_sigma_r` estimated (it is fixed in the quickstart map). The
quickstart’s starting deviations are not zero (they come from the SS3
reference model), so they are set to zero here, the usual start for
random effects. The other parameters start at the estimates of the
one-phase fit above, in which the deviations were fixed effects.
Starting a Laplace fit from the fixed-effect estimates, with the random
effects at zero, is the recommended practice. This fit takes about a
minute:

``` r

map <- inputs$map
map$log_sigma_r <- NULL
parameters <- fit_one$fit$parameters
parameters$rdev_y[] <- 0
parameters$log_sigma_r <- inputs$parameters$log_sigma_r
random <- opal_build(opal_obj(inputs$data, parameters, map, random = "rdev_y"))
random <- opal_update(random, phases = opal_phases(random, log_sigma_r = 2, rdev_y = 2))
fit_random <- opal_fit(random, check = FALSE)
opal_phase_records(fit_random)[, c("phase", "free", "objective")]
#> <opal_phase_records> 2 phases
#>  phase                                                          free objective
#>      1                      log_B0, log_cpue_q, par_sel, init_rdev_a   2168.93
#>      2 log_B0, log_sigma_r, log_cpue_q, par_sel, rdev_y, init_rdev_a   1863.91
exp(fit_random$fit$opt$par[["log_sigma_r"]])
#> [1] 0.3037873
```

The phase 1 objective is the joint objective with zero deviations; the
phase 2 objective is the Laplace approximation. The records’ `par` and
`active` cover the fixed effects, like `fit$fit$opt$par`. The estimated
random effects are in `fit$fit$parameters$rdev_y`, as for any
random-effect fit.

## Summary

- Set phases with
  [`opal_phases()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phases.md)
  (whole parameters) or the explicit form (any elements, including
  holding a parameter again), then `opal_update(x, phases = )`.
- [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  fits the phases in turn and checks the full model at the end.
  [`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
  returns its record of each phase, including the parameter vector at
  its end;
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)
  puts fits side by side (with `what = "phases"`, their phases).
- Phasing changes where a fit goes; it does not guarantee a better
  minimum, and for Opakapaka it made the better one harder to reach. Use
  it with
  [`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
  to compare where different plans and starts end.
- Random effects are estimated in the last phase only, together with
  their hyperparameters.
