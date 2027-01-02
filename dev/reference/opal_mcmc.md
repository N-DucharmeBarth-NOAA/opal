# Run MCMC for an Opal object

Sampling uses a fresh RTMB objective. It never changes the stored
optimum. `init = "auto"` uses the fitted point when available and the
configured active parameters otherwise. Failed sampler attempts are
recorded and warned about, preserving any existing posterior. The
default sampler skips internal optimisation; an MLE is optional. The
default stan metric supports bounds. Random effects are sampled jointly
by default, over their full domain, while fixed effects retain the
object's bounds. Change bounds with
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md),
or on an object set up with `engine = "event_walk"` in its
configuration, with
[`parameter_values()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/parameter_values.md).
Use `laplace = TRUE` and `metric = "unit"` for marginal sampling. Its
draws have the fixed effects only, without values of the random effects,
such as random recruitment deviations.
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
[`opal_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_posterior.md)
and the projections need these: the check of such draws covers their
convergence only, so it never passes, and the others stop.

## Usage

``` r
opal_mcmc(
  x,
  sampler = "snuts",
  init = "auto",
  check = TRUE,
  check_args = list(),
  ...
)
```

## Arguments

- x:

  A configured or fitted `opal_obj`.

- sampler:

  `"snuts"` or a function accepting an `obj` argument and sampler
  settings.

- init:

  Initial-value policy or explicit sampler initial values.

- check:

  Run posterior diagnostics.

- check_args:

  Arguments passed to
  [`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md).

- ...:

  Named sampler settings, including seed, chains, cores, num_samples,
  num_warmup, adapt_delta and max_treedepth. The last two can also be
  given in `control`, as
  [`SparseNUTS::sample_snuts()`](https://noaa-afsc.github.io/SparseNUTS/reference/sample_snuts.html)
  takes them. A setting that it does not have is an error. The obj,
  globals, lower, and upper arguments are reserved.

## Value

An updated `opal_obj`, including portable samples and attempt history.

## Details

Sampled recruitment and initial-age deviations need the full bias
adjustment, not that of a penalised fit (see
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)).
An object set up with `engine = "event_walk"` is sampled with it,
whatever its configuration has; a message (`opal_mcmc_bias_adjustment`)
says when the fit had another one. Its draws keep the adjustment that
they were sampled with. Deviations with a weight (lambda) of 0 have no
density and are refused (`opal_mcmc_deviation_weight`), unless they have
a normal prior of their own, whose standard deviation the adjustment
follows.

Defaults are four chains, four cores, 1,000 warm-up iterations, and 500
retained iterations per chain. Set `seed` and choose effort appropriate
to the assessment. After sampling, inspect `x$validation$mcmc` and
`x$mcmc_history`. A failed or unchecked attempt does not replace a
posterior that passed its check, if that one also passes the limits of
the new check; a warning says which draws the object has.
[`opal_as_tmbfit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_as_tmbfit.md)
exposes the selected samples to SparseNUTS plotting and diagnostic
tools. Non-unit likelihood or prior lambdas temper the posterior and are
reported with a warning.

The penalty for catch that cannot be taken adds the harvest rates of all
fleets in a time step, also when they catch different ages, so it, and
not the data, can set the lower limit of the posterior of `log_B0`
(#351).

**Starting values and bounds.** With finite bounds the sampler reads the
starting values on another scale, so the chains start away from the fit
and the warm-up has to bring them back (#406). Use a long warm-up.

**Parallel chains.** They need the packages callr and future; the error
`opal_mcmc_parallel_packages` says when one is missing. With `cores`
above 1 each chain runs in an R process of its own, which loads the
installed opal and reads the `.Rprofile` of the working directory. When
one of them fails, the draws of all are lost, with a warning of class
`opal_mcmc_chains_failed`. After an interrupt the processes can run on
for a while. On an object set up with `engine = "event_walk"` the error
`opal_mcmc_installed_opal` says when the opal that is loaded is not the
installed one, as after
[`devtools::load_all()`](https://devtools.r-lib.org/reference/load_all.html);
`cores = 1` works always. There `laplace = TRUE` also saves memory in
these processes, as described in
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
("Memory with random effects"): with `options(opal.save_memory = FALSE)`
the session and each of them need the full memory. Sampling with
`laplace = FALSE` does not use that option.

With a bound on one side only a chain can fail to start, above all for a
parameter whose value on the engine's scale is not near 0, such as
`log_B0`. The warning of the failed run then names the parameters. Give
both bounds, or none and a proper prior.

## References

Sampling uses the SparseNUTS package by Cole Monnahan
(<https://github.com/noaa-afsc/SparseNUTS>).

Monnahan, C.C., Kristensen, K., Thorson, J.T. and Carpenter, B. 2026.
Leveraging sparsity to improve No-U-Turn sampling efficiency for
hierarchical Bayesian models. arXiv:2603.02437.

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
if (FALSE) { # \dontrun{
assessment <- opal_read("assessment.rds")
assessment <- opal_mcmc(assessment, seed = 42, chains = 4, cores = 4,
                        num_warmup = 1000, num_samples = 500)
summary(assessment)
opal_save(assessment, "assessment-sampled.rds")
} # }
```
