# Methot-Taylor bias adjustment of a penalised fit

Computes the recruitment bias adjustment that suits recruitment
deviations estimated as penalised fixed effects (Methot and Taylor
2011): `b_y = 1 - SE(rdev_y)^2 / sigma_R^2`, limited to 0-1, with SS3's
five-parameter ramp fitted to it. It changes nothing;
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md)
refits with the values.

## Usage

``` r
methot_taylor_ramp(fit)
```

## Arguments

- fit:

  A fitted `opal_obj` with deviations as fixed effects.

## Value

A list: `b_y` (one value per step, by the rule above) and `se_y` (`NA`
for a deviation that is fixed or at a bound); `b_a` and `se_a`, the same
for the initial deviations `init_rdev_a` (`NULL` without them);
`sigma_r`; `ramp`, a list of `bias_years` (the four breakpoints) and
`max_bias_adj`, or `NULL` with no recruitment deviation to fit it to;
`ramp_y`, the ramp at each estimated step (0 at a bound) and `b_y` at
each fixed one; `rmse`, the root mean square difference between `ramp_y`
and `b_y` where `se_y` is not `NA`; `at_bound`, the positions of the
deviations at a bound (`rdev_y`, `init_rdev_a`); and `note` (`NULL` when
there is none).

For a fit of the new engine two data frames take the place of the
vectors: `recruitment` (`NULL` without deviations) and `initial`, with a
row for each deviation: `label` (its name in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)),
`year` and `step_in_year`, or `age`; its `estimate`; whether it is
`estimated`; `se`; `at_bound`; `bias_adjustment`; and, for recruitment,
`ramp`. The `bias_years` are then model years, with a step as a part of
one (2001.25 is the second of four).

## Details

The standard errors are the square roots of the diagonal of the inverse
Hessian of the objective at the fitted point. As in
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
a parameter held at a bound with a gradient above the tolerance is left
out, so the standard errors are conditional on the parameters at bounds.
A deviation that is itself at a bound has no usable standard error: it
gets `NA` and an adjustment of 0, and `note` says so. The fit must have
converged: the largest gradient of the parameters not held at a bound
must be within
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)'s
tolerance.

The formula takes the prior of the deviations to be `N(0, sigma_R^2)`. A
fit with `data$lambdas$rec` (with estimated `rdev_y`) or
`data$lambdas$init_rec` (with estimated `init_rdev_a`) other than 1, or
with a prior on such a block in `data$priors`, is refused. A prior with
a lambda of 0 does not count.

It also takes each step, and each initial age, to have a deviation of
its own. A fit in which the map gives several of them one shared
deviation is refused, because the recruitment prior counts every copy.
How far off the formula would be depends on the true standard deviation
of a shared deviation; on opakapaka with the steps sharing deviations in
pairs:

- under the model's own prior, a standard deviation of
  `sigma_R / sqrt(2)`, the adjustment is `1/2 - s`
  (`s = SE^2 / sigma_R^2`; `1/m - s` for `m` copies) and the formula put
  `B0` 6.2% too high (4,682.7 against 4,409.6);

- if the true standard deviation is `sigma_R`, so that the prior
  miscounts the deviations, the adjustment for pairs is
  `(1 - 2 s)(1 - s)` and the formula put `B0` 1.8% too high.

Elements the map fixes share nothing, so a map that fixes some and
estimates the rest one by one is accepted. Estimate one deviation per
step or age, or set the adjustment yourself with `opal_update(data = )`.

`sigma_R` is the fit's value. A penalised fit underestimates `sigma_R`
when it is estimated, so fix it where you can: in 12 data sets simulated
from opakapaka with 0.52, the estimates were 0.10 (the lower bound, in 6
of them) to 0.35.
[`opal_tune_sigma_r()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_tune_sigma_r.md)
finds a value between refits.

**The rule for b**, for recruitment deviations and initial ages alike:

- an estimated deviation gets `1 - SE^2 / sigma_R^2`, limited to 0-1,
  and 0 at a bound;

- a deviation the map fixes at 0 gets 0, whether one or all are fixed:
  it is known, so mean recruitment equals the curve without a
  correction;

- a deviation the map fixes at another value keeps the adjustment the
  data give it (when the vector is absent, the engine's default: 1 for
  recruitment, 0 for initial ages), as value and adjustment belong
  together.

The ramp rises linearly from 0 at the first breakpoint to `max_bias_adj`
at the second, stays there to the third and falls to 0 at the fourth
([`get_bias_adj_vector()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_bias_adj_vector.md)).
It is fitted by least squares to `b_y` over the deviations with a
standard error; the breakpoints are model steps and may lie outside the
model period. The ramp is an approximation to `b_y`: see `rmse`.

**On the new engine** (`opal_setup(engine = "event_walk")`) more fits
are accepted. The adjustment is the variance that the density gives a
deviation less the variance that is left after the fit,
`v - SE^2 / sigma_R^2`, limited to 0-`v`:

- a deviation of its own, or one that several steps or ages share, has
  `v = 1`, because the density counts a shared one once;

- with a weight (lambda) on the deviations `v = 1 / lambda`, as such a
  weight is the same as a standard deviation of
  `sigma_R / sqrt(lambda)`; with a weight of 0 the adjustment is 0;

- under the legacy preset, which counts a deviation that `m` steps share
  `m` times, `v = 1/m`, and a message says so. Weights are refused
  there.

A deviation at a bound has the standard error, and so the adjustment,
that it would have without the bound: with 0 the refits of
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md)
can go to and fro for ever. The formula takes the true deviations to be
shared as in the fit. In simulations with four quarters sharing one
deviation that were independent in truth, `B0` came out 9% too high;
with the last three steps of a series shared it made no difference. With
a short series and an unknown `B0` estimated recruits can be further off
the curve (12% with an index of five years alone).

The adjustment is for penalised fits only. Deviations that are
integrated out (random effects) or sampled (MCMC) need 1, or 1/m for one
that `m` steps or initial ages share, because the recruitment prior
counts every copy (with a recruitment lambda of 1). With 1 for a
deviation that two steps share, mean recruitment comes out 6.5% too low
at `sigma_R` 0.52.
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)
and
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md)
warn about an adjustment below these values, and above 1/m for a shared
deviation. On the new engine such deviations always have the adjustment
that they need, whatever the configuration has.

## References

Methot, R.D. and Taylor, I.G. 2011. Adjusting for bias due to
variability of estimated recruitments in fishery assessment models. Can.
J. Fish. Aquat. Sci. 68: 1744-1760.
[doi:10.1139/f2011-092](https://doi.org/10.1139/f2011-092)

Methot, R.D. Jr. and Wetzel, C.R. 2013. Stock synthesis: A biological
and statistical framework for fish stock assessment and fishery
management. Fish. Res. 142: 86-99.
[doi:10.1016/j.fishres.2012.10.012](https://doi.org/10.1016/j.fishres.2012.10.012)
(SS3, whose ramp this is; `r4ss::SS_fitbiasramp()` fits it to SS3
output)

## See also

[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md)

Other assessment diagnostics:
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md),
[`opal_osa()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_osa.md),
[`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md),
[`plot_osa_residuals()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_residuals.md),
[`plot_osa_sdnr()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_sdnr.md),
[`plot_prior_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_prior_posterior.md)

## Examples

``` r
assessment <- opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                   package = "opal"))
# \donttest{
mt <- methot_taylor_ramp(assessment)
mt$ramp
#> $bias_years
#> [1] -32.58173  37.19965  72.99888  74.72683
#> 
#> $max_bias_adj
#> [1] 0.8380795
#> 
plot(mt$b_y, ylim = c(0, 1), xlab = "Step", ylab = "Bias adjustment")
lines(mt$ramp_y)

# }
```
