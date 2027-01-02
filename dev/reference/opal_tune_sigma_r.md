# Find sigma_R for a penalised fit

Finds the standard deviation of recruitment, `sigma_r`, of a model whose
recruitment deviations are penalised fixed effects. It refits with
`sigma_r` fixed, takes the value and the bias adjustment that the refit
implies, and repeats this until both settle. The result is an ordinary
fit with `sigma_r` **fixed** at the answer and the adjustment that
belongs to it.

## Usage

``` r
opal_tune_sigma_r(
  fit,
  method = c("update", "ss3"),
  start = NULL,
  max_refits = 40L,
  tolerance = 0.001,
  limits = c(0.05, 3),
  ...
)
```

## Arguments

- fit:

  A fitted `opal_obj` with deviations as fixed effects. `sigma_r` may be
  fixed or estimated in it.

- method:

  `"update"` or `"ss3"`; see Details.

- start:

  The first value of `sigma_r`. `NULL` (the default) takes the value of
  `fit` when it is fixed there, and 0.6 when it was estimated.

- max_refits:

  Most refits until the search settles, a whole number of at least 2.
  The refits that test the answer come on top.

- tolerance:

  Largest distance to the answer, in `log(sigma_r)`, and largest change
  of the bias adjustment, at which the search has settled.

- limits:

  The lowest and highest `sigma_r` that count as an answer.

- ...:

  Arguments of
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  for the refits (`control`, `n_passes`, `newton_steps`, `check`,
  `check_args`, `verbose`), as in
  [`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md).
  The fit check runs once, on the last refit.

## Value

A new fitted `opal_obj` with `sigma_r` fixed; `fit` is not modified.
Posterior draws and derived results are dropped, as they belong to the
old model. As in every `opal_obj`, `x$parameters` holds the values from
which the last refit started, and `x$fit$parameters` the estimates. A
phase that only freed `sigma_r` is gone. On the new engine the
configuration of the result has the phases too, but not those that
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)
gave the object: the object keeps these.
`x$fit$diagnostics$sigma_r_tuning` records `method`; `outcome`
(`"settled"`); `sigma_r`; `approximate_se`, the standard error of
`log(sigma_r)` from the refits beside the answer; `se_log_sigma_r`, for
`"ss3"` the one with `b` fixed as in Stock Synthesis (`NA` when there is
none, and for `"update"`), and `se_note`, why `"ss3"` has none;
`n_deviations`, how many estimated ones count; `sum_b`, the sum of the
adjustments that count; `bias_adj_y` and `init_bias_adj_a`, those of the
last refit (on the new engine the tables `recruitment` and `initial`, as
in
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md));
`path`, a table with one row per refit of the search (`sigma_r`; the
`implied` value; the `distance` to the answer in `log(sigma_r)`; and
`b_change`, the largest change of the bias adjustment); `probe`, the
same for the two values about 5% below and above the answer; `several`,
whether there may be another answer; `n_refits`, with those of the
probe; `tolerance`; `limits`; and `first`, the `par`, `objective`, `B0`
and `sigma_r` of `fit`.

## Details

A penalised fit that estimates `sigma_r` as a parameter gives a value
far too low, or its lower bound: poorly informed deviations are pulled
towards 0, so the estimates vary less than recruitment does. What is
missing is their uncertainty.

**Methods.** In both, the bias adjustment is `b = 1 - SE^2 / sigma_r^2`
(Methot and Taylor 2011; see
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)),
computed again after every refit.

- `"update"` sets `sigma_r` to `sqrt(var(dev) + mean(SE^2))`, from the
  deviations and their standard errors.

- `"ss3"` uses the objective of Stock Synthesis (Methot and Wetzel
  2013), whose penalty counts `log(sigma_r)` `sum(b)` times instead of
  once per deviation. Use it to compare with a Stock Synthesis model
  that estimates `sigma_r`. The answer is the value at which the slope
  of that objective in `log(sigma_r)` is 0, going from negative to
  positive, when `b` is computed again at every value. The slope counts
  `sigma_r` everywhere it enters, so also in mean recruitment through
  `b`. opal's own objective is not changed: no refit estimates
  `sigma_r`.

**`"ss3"` can differ from the estimate of a Stock Synthesis run.** opal
calculates the bias adjustment again at every `sigma_r` it tries, while
Stock Synthesis keeps it fixed during a run. So the estimate of Stock
Synthesis can be another value, and where the data say little there may
be none: with `b` fixed, its objective can have no minimum. The result
then has no standard error with `b` fixed, and its record says why
(`se_note`).

**How well the data determine it.** The function says, for both methods,
the approximate standard error of `log(sigma_r)` at the answer. When it
is above 0.5 (a 95% interval that spans a factor of 7) there is no
estimate. The standard error is local: a value near 0 can still fit
about as well when it is smaller than that. Fits with `sigma_r` fixed at
some low values show whether results depend on it. Under `"ss3"` it
includes the prior on `sigma_r`, if there is one: a strong prior alone
can then bring it below 0.5, and the message says so.

**How well they do.** From data simulated with a known `sigma_r` from
the fitted opakapaka model, 20 data sets per row, both methods gave an
answer for all but one (true value 0.3, a tenth of the composition
data). The table has the mean error of `sigma_r` in percent, with its
standard error, and that of B0, whose standard error is 1 to 2:

|                |                  |            |     |         |     |
|----------------|------------------|------------|-----|---------|-----|
| True `sigma_r` | Composition data | `"update"` | B0  | `"ss3"` | B0  |
| 0.3            | all              | -3 (4)     | -1  | -4 (4)  | -1  |
| 0.3            | a tenth          | -1 (6)     | -2  | -1 (6)  | -2  |
| 0.6            | all              | -3 (2)     | -4  | -6 (2)  | -4  |
| 0.6            | a tenth          | -6 (3)     | -7  | -9 (3)  | -7  |
| 0.9            | all              | -3 (2)     | 0   | -8 (2)  | -3  |
| 0.9            | a tenth          | -4 (2)     | -6  | -11 (2) | -8  |

A penalised fit that estimates `sigma_r` was 38 to 74% too low in 600
such data sets, where it gave a value at all. On six data sets of Indian
Ocean yellowfin with 0.6 the errors were 0 (2) and -3 (2). The data came
from the model that was fitted, so real errors are larger. A model with
several optima has a `sigma_r` for each: see
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md).

**Random effects are better where the model can afford them**: opal then
estimates `sigma_r` by integrating the deviations out, with a standard
error that the other estimates share. This function refuses such a fit.

**Which deviations count.** The estimated recruitment and initial-age
deviations (`rdev_y`, `init_rdev_a`), taken together. Those that the map
fixes at 0 do not count. One that it fixes at another value keeps its
value and bias adjustment (see
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)).
`"ss3"` counts it with that adjustment, as Stock Synthesis does with
deviations it reads, unless the recruitment lambda of its block is 0;
`"update"` does not. A deviation at a bound does not count in either
method, while Stock Synthesis would count its square. One that moves on
and off its bound keeps the search from settling: widen its bounds. At
least two estimated deviations are needed. Fits that
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md)
refuses are refused here: random effects, a recruitment lambda other
than 1, a prior on the deviations, or several steps or ages sharing one
deviation. A fit that has not converged is accepted, because one that
estimates `sigma_r` often has not; every refit has to converge.

**On the new engine** (`opal_setup(engine = "event_walk")`) a deviation
that several steps or ages share counts once, in the sums and in the
number of deviations. With a weight on the deviations the squares and
`b` are multiplied by it. Only a prior on the deviations, and a weight
under the legacy preset, are refused.

**When there is no estimate** the function stops with an error that says
why, and returns nothing. All these errors have the class
`opal_tune_sigma_r_no_estimate`, and the refits so far in the element
`path` of the condition. Its element `last_fit` is the last refit, so
that the time spent is not lost; **it is not an estimate**, and its
record says so. The reasons:

- `opal_tune_sigma_r_collapsed`: at the lower one of `limits` the refit
  still asks for a lower value;

- `opal_tune_sigma_r_upper_limit`: the same at the upper one;

- `opal_tune_sigma_r_uninformed`: the search settles, but refits 5%
  below and above do not both point back to it, or only weakly (an
  approximate standard error of `log(sigma_r)` above 0.5);

- `opal_tune_sigma_r_not_settled`: `max_refits` was reached;

- `opal_tune_sigma_r_failed`: a refit did not converge, or has no valid
  standard errors, or the bias adjustment of a refit beside the answer
  does not settle.

**When it has settled.** The next value of `sigma_r` is the zero of the
line through the last two changes, which takes far fewer refits than
using each implied value in turn. The function stops when the bias
adjustment still moves by at most `tolerance`, and the distance in
`log(sigma_r)` to the zero of that line is at most `tolerance`. A small
change alone is not enough: the change also vanishes as `sigma_r` goes
to 0, whatever the data. Refits about 5% below and above the answer test
that it holds; they are not counted in `max_refits` and are 2 to 20
more. What happens between those two refits is not seen: two answers
less than 5% apart count as one. When the bias adjustment of a deviation
goes to and fro between refits, each refit goes only half as far; what
counts as settled stays the same.

**More than one answer.** The function returns the one that it reaches
from `start`. It warns (`opal_tune_sigma_r_several`) when a refit on the
way pointed away from it, which can also be the bias adjustment that had
not settled yet. It does not search for others: try several values of
`start`.

**Uncertainty.** `sigma_r` is fixed in the result, so intervals of `B0`,
depletion and other quantities treat it as known. In the study behind
this function (100 data sets per case, method `"update"`), nominal 95%
intervals held the true value of B0 in 90 to 96% of the opakapaka data
sets and in 85% of the yellowfin ones (88% with `sigma_r` fixed at the
truth).

**Priors.** A prior on `sigma_r` is part of the objective of `"ss3"`.
`"update"` does not use it, and says so. The bounds of `sigma_r` in the
model are not used; `limits` are.

**Keeping the result in a configuration.** On the new engine the result
has a configuration of its own, `tuned$config`, with `sigma_r` fixed at
the answer and the adjustment in its rows. With the engine of opal
0.2.0, to build the tuned model from the configuration `cfg` of `fit`:

    cfg <- init_from(cfg, tuned, fixed = "replace")
    cfg <- parameter_values(cfg, "sigma_r", estimate = FALSE)
    cfg <- parameter_values(cfg, "recruitment_bias_adjustment",
                            init = tuned$data$bias_adj_y)
    cfg <- parameter_values(cfg, "initial_bias_adjustment",
                            init = tuned$data$init_bias_adj_a)
    rebuilt <- opal_obj(opal_setup(cfg))

For a model without initial deviations, leave out the
`"initial_bias_adjustment"` lines.

## References

Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
variability of estimated recruitments in fishery assessment models. Can.
J. Fish. Aquat. Sci. 68: 1744-1760.
[doi:10.1139/f2011-092](https://doi.org/10.1139/f2011-092) (the bias
adjustment, and the relation behind `"update"`; the package r4ss reports
the same quantity for Stock Synthesis fits)

Methot, R.D. Jr. and Wetzel, C.R. 2013. Stock synthesis: A biological
and statistical framework for fish stock assessment and fishery
management. Fish. Res. 142: 86-99.
[doi:10.1016/j.fishres.2012.10.012](https://doi.org/10.1016/j.fishres.2012.10.012)
(the weighting of `"ss3"`)

## See also

[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
which keeps `sigma_r` as it is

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
[`opal_update()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_update.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
# \donttest{
tuned <- opal_tune_sigma_r(assessment)
#> All parameters are estimable
#> opal_tune_sigma_r(): `sigma_r` = 0.463 with method "update". The approximate standard error of `log(sigma_r)` is 0.11, a 95% interval of 0.376 to 0.571. The interval describes the fit close to this value. Values well below it can still fit about as well: compare fits with `sigma_r` fixed there.
tuned$fit$diagnostics$sigma_r_tuning$sigma_r
#> [1] 0.4634979
tuned$fit$diagnostics$sigma_r_tuning$path
#>     sigma_r   implied      distance     b_change
#> 1 0.5200000 0.4981979            NA 0.0176379246
#> 2 0.4946393 0.4828085 -0.0649974592 0.0296705298
#> 3 0.4635116 0.4635401  0.0001647424 0.0391344713
#> 4 0.4635879 0.4635478 -0.0002320325 0.0013788988
#> 5 0.4634979 0.4634929 -0.0000288079 0.0001511995
# }
```
