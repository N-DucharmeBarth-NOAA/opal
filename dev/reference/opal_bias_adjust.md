# Refit a penalised model with the Methot-Taylor bias adjustment

Computes the bias adjustment of
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
from a fit, puts it in the model data and fits again, starting from the
first optimum, once by default. With `max_refits` above 1 it repeats
this until the adjustment used and the adjustment the refit implies
agree within `tolerance`, at most `max_refits` times. Use it when
recruitment deviations are penalised fixed effects: with a bias
adjustment of 1 such a fit tends to overstate unfished biomass.

## Usage

``` r
opal_bias_adjust(
  fit,
  form = c("values", "ramp"),
  max_refits = 1L,
  tolerance = 0.001,
  ...
)
```

## Arguments

- fit:

  A fitted `opal_obj` with deviations as fixed effects.

- form:

  `"values"` or `"ramp"`; see Details.

- max_refits:

  Most refits, a positive whole number; 1 (the default) is a single
  refit.

- tolerance:

  Largest `max_change` at which the adjustment is settled.

- ...:

  Arguments of
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  for the refits (`control`, `n_passes`, `newton_steps`, `check`,
  `check_args`, `verbose`); not `start`.

## Value

A new fitted `opal_obj`; `fit` is not modified. Posterior draws and
derived results are dropped, as they belong to the old model.
`x$fit$diagnostics$bias_adjustment` records `form`, `sigma_r`, the
vectors used by the last refit (`bias_adj_y`, `init_bias_adj_a`) with
the `se_y`, `se_a`, `ramp`, `rmse` and `at_bound` they came from, the
vectors of `fit` (`previous`), the first fit (`first`: `par`,
`objective`, `B0`), `n_refits`, `max_change` and `tolerance_met`. For a
fit of the new engine it has the tables `recruitment` and `initial` of
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
in place of the vectors, with the adjustment of the last refit as
`bias_adjustment` and that of `fit` as `previous`.

## Details

`form = "values"` (the default) sets `data$bias_adj_y` to `b_y` itself;
`form = "ramp"` sets it to the fitted five-parameter ramp, as SS3 does,
for the estimated steps. Initial ages get their own values in
`data$init_bias_adj_a`, under both forms.

**The rule for b**, as in
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md),
for recruitment deviations and initial ages alike:

- an estimated deviation gets `1 - SE^2 / sigma_R^2`, limited to 0-1,
  and 0 at a bound (under `form = "ramp"`, the ramp for the recruitment
  steps);

- a deviation the map fixes at 0 gets 0, whether one or all are fixed;

- a deviation the map fixes at another value keeps the adjustment the
  data give it (or the engine's default when the vector is absent).

A fit that
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
refuses is refused here too: random effects, a recruitment lambda other
than 1 or a prior on the deviations, several steps or initial ages
sharing one deviation, or a fit that has not converged. On the new
engine weights and shared deviations are accepted (see there).

Fix `sigma_R` where you can: a penalised fit underestimates it when it
is estimated (see
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)).
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)
finds a value and this adjustment together.

A message gives the number of deviations that are not estimated whose
adjustment was changed. Parameters, map, bounds and optimiser control
are unchanged. The refit is not phased. With the engine of opal 0.2.0 it
takes up to 5 Newton steps after the optimiser (`newton_steps = 5`),
without which the gradient can stay just above the tolerance; on the new
engine
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
takes them by itself where that is so. It is judged by the gradient
tolerance of the check of `fit`; give `newton_steps` or `check_args` in
`...` to change either.

The standard errors behind an adjustment are those of the fit before, so
one refit leaves the adjustment approximate. After each refit,
`max_change` is the largest difference between the values the same
`form` takes from that refit and those it used, over steps and, where
adjusted, initial ages: how much another refit would still change them.
After the single refit of the default, a `max_change` above `tolerance`
is reported in a message; it is not a failure.

**What one refit leaves over.** Measured from an adjustment of 1,
unfished biomass `B0` after one refit was within 0.06% of the settled
value on three models (opakapaka and two penalised Indian Ocean
yellowfin models), while `max_change` was 0.02 to 0.06. Ask for more
refits, for example `max_refits = 5`, when the adjustment itself is to
be reported or compared, when `max_change` is large, or to have it
settled within `tolerance`; those models took 3 or 4 refits to reach
`tolerance = 1e-3`.

With `max_refits` above 1 the refits stop when `max_change` is at most
`tolerance`, when `max_refits` is reached, or when the refit has no
valid standard errors (not converged, or a Hessian that is not positive
definite; `max_change` is then `NA`). Stopping short of the tolerance,
or a `max_change` of `NA` after any number of refits, gives a message,
not an error. A deviation that reaches its bound gets 0, and may leave
the bound with that value: the adjustment then alternates and does not
settle.

The adjustment of a deviation that the data say little about can also go
back and forth between two values from refit to refit; more refits do
not settle it. On the bundled WCPO bigeye model with `sigma_r` 0.787,
one of 268 deviations went between 0 and 0.113, which moved `B0` by
0.06% and spawning biomass by at most 0.12%.
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)
goes half of the way in such a case, so it settled on this model.

`form = "ramp"` replaces `b_y` by a curve (`rmse` measures the lack of
fit). Settled `B0` under `"ramp"` differed from that under `"values"` by
-0.09% on opakapaka and -0.17% on one of the yellowfin models. These
fits used `newton_steps = 5`.

The fit check
([`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md))
runs once, on the last refit, unless `check = FALSE`. So a problem in an
earlier refit that the next one resolves is not reported.

**Keeping the adjustment in a configuration.** On the new engine
(`opal_setup(engine = "event_walk")`) the result has a configuration of
its own, `adjusted$config`, with the adjusted values in the
`recruitment_bias_adjustment` and `initial_bias_adjustment` rows of its
parameters, so `opal_setup(adjusted$config, engine = "event_walk")`
builds the adjusted model.
[`init_from()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/init_from.md)
takes them into another configuration.

With the engine of opal 0.2.0 the adjusted values are in the model data
of the result, not in a configuration. To build the adjusted model from
the configuration `cfg` of `fit`:

    cfg <- init_from(cfg, adjusted)
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment",
                            init = adjusted$data$bias_adj_y)
    cfg <- parameter_values(cfg, "initial_bias_adjustment",
                            init = adjusted$data$init_bias_adj_a)
    rebuilt <- opal_obj(opal_setup(cfg))

For a model without initial deviations, leave out the
`"initial_bias_adjustment"` line.

## References

Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
variability of estimated recruitments in fishery assessment models. Can.
J. Fish. Aquat. Sci. 68: 1744-1760.
[doi:10.1139/f2011-092](https://doi.org/10.1139/f2011-092) . The ramp of
`form = "ramp"` is that of SS3: see
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md).

## See also

[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md),
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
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
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md),
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
# \donttest{
adjusted <- opal_bias_adjust(assessment)
#> Warning: NA/NaN function evaluation
#> opal_bias_adjust(): refitted once. Another refit would change the bias adjustment of any deviation by at most 0.018, so the result is approximate. To refit until it settles: opal_bias_adjust(fit, max_refits = 5).
adjusted$fit$diagnostics$bias_adjustment$max_change
#> [1] 0.01763792
# More refits, until the adjustment settles:
settled <- opal_bias_adjust(assessment, max_refits = 5)
#> Warning: NA/NaN function evaluation
# }
```
