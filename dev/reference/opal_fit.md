# Fit an Opal assessment

Pass an
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
to optimise its model with
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html), retain the optimiser
passes, and run
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).
The default is two sequential passes. A completed optimisation does not
guarantee convergence: inspect `summary(assessment)` and
`assessment$validation$fit` before using results.

## Usage

``` r
opal_fit(
  data,
  obj,
  opt,
  bounds = NULL,
  control = NULL,
  estimability = NULL,
  diagnostics = list(),
  metadata = list(),
  mcmc = NULL,
  mcmc_settings = list(),
  derived = list(),
  makeadfun_args = list(),
  optimizer = "nlminb",
  n_passes = 2L,
  check = TRUE,
  check_args = list(),
  newton_steps = NULL,
  verbose = getOption("opal.verbose", 0L),
  start = NULL
)
```

## Arguments

- data:

  An `opal_obj` to optimise, or the legacy named model data list used to
  construct `obj`. With an `opal_obj`, returns an updated object.

- obj:

  Legacy only: fitted RTMB objective. Omit for an `opal_obj`.

- opt:

  Legacy only: optimiser result. Omit for an `opal_obj`.

- bounds:

  Legacy only: bounds data frame from
  [`get_bounds()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bounds.md)
  or a list with `lower` and `upper`.

- control:

  Optional control list passed to
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html).

- estimability:

  Legacy only: output from
  [`check_estimability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/check_estimability.md).
  A compact summary is retained.

- diagnostics:

  Legacy only: named list of fit diagnostics.

- metadata:

  Legacy only: named list of user metadata.

- mcmc:

  Legacy only: SparseNUTS-style fit, posterior matrix, or
  iteration-chain-variable array.

- mcmc_settings:

  Legacy only: named list of sampler settings not already present in
  `mcmc`.

- derived:

  Legacy only: named list of portable derived results, such as
  projections or retrospective summaries.

- makeadfun_args:

  Legacy only: named list of additional arguments needed to rebuild
  `RTMB::MakeADFun()`. Core arguments are reserved.

- optimizer:

  Legacy only: non-empty character name of the optimiser used.

- n_passes:

  Number of sequential optimisation passes for an `opal_obj`.

- check:

  Run fitting diagnostics for an `opal_obj`.

- check_args:

  Named arguments passed to
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).

- newton_steps:

  Maximum number of Newton steps after the last pass, for an `opal_obj`
  with fixed effects only. With the default `NULL` opal takes them on
  the new engine when the gradient is above the limit of the check; `0`
  takes none. See Details.

- verbose:

  Progress output for an `opal_obj`: `0` (silent), `1` (one line per
  step) or `2` (also the optimiser traces); `TRUE` and `FALSE` are `1`
  and `0`. Defaults to `getOption("opal.verbose", 0L)`. See Details.

- start:

  Optional starting point for an `opal_obj`: a named numeric vector
  matching `opal_rtmb(data)$par`, or a named list of one such vector
  (e.g. from
  [`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md)).
  See Details.

## Value

With an `opal_obj`, an updated `opal_obj`. Legacy constructor calls
return `opal_fit`; use
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md)
to migrate them.

## Details

For the object workflow, use
`opal_fit(assessment, n_passes = 2L, control = NULL, check = TRUE, check_args = list(), newton_steps = NULL, verbose = getOption("opal.verbose", 0L), start = NULL)`.
Configuration comes from the object; change bounds, maps, or metadata
with
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md).
Omitting `control` uses the stored controls, or the Opal defaults.
Refitting an unchanged target preserves its posterior with the
provenance of the fit that originally supplied it. Failed checks warn
and retain results. Observed catch that is NA, NaN or infinite is an
error of class `opal_data_catch_invalid` (see
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)).

For a model set up with `opal_setup(engine = "event_walk")`, a fit whose
model does not take all of the catch warns (class
`opal_fit_catch_not_taken`), with the fleet, the step and the percentage
of the catch, when more than a millionth of a catch is missing.

**Memory with random effects.** For a model set up with
`opal_setup(engine = "event_walk")` opal saves memory by TMB's
compression of the Hessian of the random effects. Leave that on for
fits: a fit of the Opakapaka example with 75 random deviations took
about as long either way on most machines tried, because the model is
built several times, and needs 4.4 GB instead of 0.8 without it. A long
chain with `laplace = TRUE`, which samples the fixed effects only (see
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)),
can gain: one chain of 150 iterations on that model took 58 minutes
instead of 72, with 2.7 GB instead of 0.7.
`options(opal.save_memory = FALSE)` switches it off for what the session
builds from then on; no object stores it. Results agree to rounding.

Without it a fit takes about 750 bytes times the number of operations of
the model times the number of random effects. The Opakapaka example has
about 75,000 operations and the Indian Ocean yellowfin model 870,000.
Several starts, profiles and grids take more, since the session keeps up
to four built models
([`opal_clear_cache()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_clear_cache.md)).
A message of class `opal_memory_estimate` gives the estimate for your
model when it is above 4 GB, once in a session, and again for a model
that needs clearly more. Each R process needs its own.

The engine of opal 0.2.0 does not save memory by itself. There, run
`TMB::config(tmbad.sparse_hessian_compress = 1, DLL = "RTMB")` before
the model is built, in each session. TMB's option has no effect on the
new engine.

The legacy call `opal_fit(data, obj, opt, ...)` remains available to
capture an already fitted RTMB model. Arguments marked legacy below
apply only to that interface. New custom-optimiser workflows should use
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md).
Convert an existing legacy fit with
[`opal_from_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_from_fit.md).

[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) stops when the
relative change in the objective is small, which can leave a maximum
gradient above the
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
tolerance, and where it stops can depend on rounding and so on the
computer. With `newton_steps > 0`, Newton steps using RTMB's exact
Hessian continue from the last pass until the maximum absolute gradient
is below `1e-8`, for at most `newton_steps` steps. Parameters at a bound
with the gradient pointing outward are held there, steps stay inside the
bounds, and a step is halved until the objective does not rise, so the
result is never worse than the last pass. The steps stop early, keeping
the last accepted point, if the Hessian is not positive definite. They
need a fixed-effect model: with random effects the last pass is kept
unchanged, with a warning. The record is stored in
`assessment$fit$diagnostics$optimisation$newton`.

By default (`newton_steps = NULL`) opal takes at most 5 such steps by
itself for a model set up with `opal_setup(engine = "event_walk")`
without random effects, and only when the last pass stopped with a
gradient above the limit of the check
(`check_args = list(gradient_tolerance = )`, else 0.001), without the
parameters held at a bound. A message (class `opal_fit_newton_steps`)
says so, and
[`summary.opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/summary.opal_obj.md)
shows it; the record then has `automatic = TRUE`. It does not depend on
`check`. `newton_steps = 0` switches it off. On the engine of opal 0.2.0
the default takes none. There are none either when
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) stopped at its limit
of iterations or evaluations: that fit is not finished, so go on with
`opal_fit(fit)`. The record is that of the last call: a fit that is
fitted again and needs no more steps has none.

**Time of the steps.** Each step needs the Hessian: well under a second
for a small model, 4 seconds for Indian Ocean yellowfin (310 parameters)
and about 25 for the bundled bigeye model (294). For a long profile, a
grid or many starts of such a model, `fit_args = list(newton_steps = 0)`
(`newton_steps = 0` in
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md))
saves that time. The message gives the time of the steps when it was
above 5 seconds.

`verbose` reports progress through
[`message()`](https://rdrr.io/r/base/message.html), so
[`suppressMessages()`](https://rdrr.io/r/base/message.html) silences it.
At `1`, one line per [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)
pass (objective, convergence code, maximum absolute gradient,
iterations, elapsed time), one for the Newton polish when there is one
(steps, maximum gradient before and after, why it stopped), and a final
line with the total time and the
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
result. At `2`, also [`nlminb()`](https://rdrr.io/r/stats/nlminb.html)'s
iteration trace (`trace = 1`, unless `control` sets `trace`) and, for
models with random effects, RTMB's inner-optimisation output. The level
is a display setting only: it is not stored on the object and does not
change the optimiser's path, so the result is the same at every level.
Set a session default with `options(opal.verbose = 1)`.

`start` starts the first pass from another point, such as one from
[`opal_jitter()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_jitter.md),
without changing the assessment: the fit is attached to `assessment`
itself, so its `parameters`, target identity and RTMB tape are those of
the canonical object and fits from different starts can be compared
directly. Give a named vector matching `opal_rtmb(assessment)$par`
(names and length), finite and inside `assessment$bounds`, or a list of
one such vector, e.g. `starts["jitter_1"]`, whose name is kept as the
start's label. The start is recorded in
`assessment$fit$diagnostics$optimisation$start` (`label` and `par`).
Without `start`, the first pass starts from the object's starting values
(or, for a fitted object, its stored optimum), as before. With random
effects, a fit of an already-fitted object starts each inner (Laplace)
optimisation from the configured random effects, as a first fit does,
not from those of the stored fit. If the final attach from there errors
(a non-finite objective, or one that differs from the optimised
objective), it is retried once from the random effects found by the
optimisation, with a message (class `opal_fit_attach_retry`; if the
retry fails too, the error has class `opal_fit_attach_failed`); the
retry is recorded in `assessment$fit$diagnostics$optimisation$attach`
(`retried`, `error`; `NULL` when no retry happened, so test it with
`isTRUE(...$attach$retried)`), and `last_par_best` of such a fit can
differ from a first attach's in about the ninth digit. Refitting such a
fit with `opal_fit()`, or starting
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
from its optimum, starts again from the configured random effects, the
point at which its attach failed, so it can fail at once; start from its
random effects instead, e.g.
`opal_update(fit, parameters = fit$fit$parameters)` (or
[`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md));
for an object of the new engine set them in the configuration, with
`parameter_values(init = )`. With `phases`, the phases before the last
still hold the random effects at the stored fit's values (see below).

The optimisation record `assessment$fit$diagnostics$optimisation` holds
`n_passes`, the [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) result
of each pass (`passes`), the supplied start (`start`) and the Newton
record (`newton`) when they apply, and, at the final point, the gradient
named like `assessment$fit$opt$par` (`gradient`), its maximum absolute
value (`max_gradient`), the maximum over parameters not held at a bound
(`max_gradient_kkt`) and the names of the held parameters
(`kkt_masked`), as in
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)'s
metrics. Objects fitted with older versions of opal lack the last four.
`attach` (`retried`, `error`) is present only when the final attach was
retried (see above).

With `phases` set on the object (see
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md))
and more than one phase, the phases are fitted in turn. Each phase
before the last runs `n_passes`
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) passes, with the same
`control`, on the elements free in that phase, holding the others at
their current values (the starting values, or `start`, then the previous
phase's estimates); its objective is the full objective with the held
elements fixed. The last phase estimates every element the map
estimates, starting where the previous phase ended, and is followed by
the Newton polish, attachment and
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
as in a one-phase fit, so `passes`, `newton` and the gradient fields are
those of the last phase and the final point. The record then also holds
`phases`, one entry per phase: `phase`, the parameters with any element
free (`free`), the number of free active parameters (`n_free`), the full
parameter vector at the end of the phase's passes, named like
`assessment$fit$opt$par`, with the held elements at their held values
(`par`, before any Newton polish), a logical vector of the same length
and names that is `TRUE` where the element was free in the phase
(`active`), its `passes` (whose `par` holds the free elements only, in
order), its `objective`, `max_gradient`, `max_gradient_kkt` and
`kkt_masked` at the end of its passes (before any Newton polish), and
its `elapsed` times (`build`, building the phase's objective; `passes`;
`total`). At `verbose >= 1` a line names each phase's free parameters.
With one phase (`phases` `NULL`,
[`list()`](https://rdrr.io/r/base/list.html) or all ones) the fit and
its record are as without `phases`.

Random-effect parameters are estimated only in the last phase, where the
fit uses the Laplace approximation as a one-phase fit does. In earlier
phases they are held at the object's values (the starting values, e.g.
zero deviations, or a fitted object's), so those phases are fixed-effect
fits and their `objective` is the joint objective at the held random
effects, not the Laplace marginal of the last phase. Put parameters that
the random effects' distribution depends on (such as `log_sigma_r` for
`rdev_y`, on the new engine `rdev_est`) in the last phase with the
random effects. In an earlier phase they would be estimated from the
held deviations and whatever else uses them (in opal, the recruitment
bias correction and fixed-effect deviations such as `init_rdev_a`), not
from the variability of the random effects; with nothing else informing
them they go to their lower bound. With random effects, `par` and
`active` cover the fixed effects only, like `assessment$fit$opt$par`,
and the last phase's gradient fields are those of the final point.

Elapsed times in seconds are stored in
`assessment$fit$diagnostics$optimisation$elapsed`: `build`, everything
before the first pass (applying `control`,
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
and building the RTMB objective); `passes`, one per
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) pass; and `total`,
from the start of the call to the end of the Newton polish, so including
`build`, any earlier phases, the passes and the polish. The Newton
record has its own `elapsed`. Attaching the fit and
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
run after the record is written and are not timed. Times depend on the
computer and are not part of the fit's identity; objects fitted with
older versions of opal lack them.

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
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
# \donttest{
assessment <- opal_fit(assessment)
#> Warning: NA/NaN function evaluation
#> Warning: The fit check failed; results are retained. The largest gradient is 0.0051, above 0.001. Try x <- opal_fit(x, newton_steps = 5), with `x` this fit.
summary(assessment)
#> <opal_obj> fitted
#> Engine: 0.2.0 (opal_model_contract_v6)
#> Active parameters: 127 
#> Objective: 1832.412 
#> Largest gradient: 0.0051 
#> Fit check: failed  | MCMC check: not run 
#> Failed on: gradient above 0.001 
assessment$validation$fit
#> $passes
#> [1] FALSE
#> 
#> $metrics
#> $metrics$convergence
#> [1] 0
#> 
#> $metrics$max_gradient
#> [1] 0.005092769
#> 
#> $metrics$max_gradient_kkt
#> [1] 0.005092769
#> 
#> $metrics$kkt_masked
#> character(0)
#> 
#> $metrics$at_bounds
#> [1] parameter   value       bound       bound_value gradient    label      
#> <0 rows> (or 0-length row.names)
#> 
#> $metrics$positive_hessian
#> [1] TRUE
#> 
#> $metrics$positive_hessian_full
#> [1] TRUE
#> 
#> $metrics$inside_bounds
#> [1] TRUE
#> 
#> $metrics$valid_population
#> [1] TRUE
#> 
#> $metrics$lambda_identifiability
#> character(0)
#> 
#> $metrics$biology
#> $metrics$biology$passes
#> [1] TRUE
#> 
#> $metrics$biology$checks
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
#> $metrics$biology$warnings
#> character(0)
#> 
#> $metrics$biology$invalid_catch
#> [1] fleet  year   season step   value  kind  
#> <0 rows> (or 0-length row.names)
#> 
#> $metrics$biology$metrics
#> $metrics$biology$metrics$initial_penalty
#> [1] 0
#> 
#> $metrics$biology$metrics$total_penalty
#> [1] 0
#> 
#> $metrics$biology$metrics$max_harvest
#> [1] 0.09746117
#> 
#> $metrics$biology$metrics$max_relative_catch_error
#> [1] 6.704807e-10
#> 
#> 
#> 
#> $metrics$status
#> [1] "check failed"
#> 
#> 
#> $error
#> NULL
#> 
#> $identity
#> $identity$target
#> [1] "4a15974a5e3249bec7a4cb05de5b363e"
#> 
#> $identity$fit
#> [1] "0e05981934eb0d6a6ecd2fc37bcc36f2"
#> 
#> 
#> $version
#> [1] "opal_validation_v3"
#> 
#> $settings
#> $settings$gradient_tolerance
#> [1] 0.001
#> 
#> $settings$max_rhat
#> [1] 1.01
#> 
#> $settings$min_ess
#> [1] 400
#> 
#> $settings$penalty_tolerance
#> [1] 1e-10
#> 
#> $settings$catch_tolerance
#> [1] 1e-06
#> 
#> 
#> $checked_at
#> [1] "2027-01-02 16:17:00 UTC"
#> 
#> $payload_id
#> [1] "7f2d22037ac4bfd8d6d80e0def4a87f4"
#> 
# }
```
