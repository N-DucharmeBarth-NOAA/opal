# Calculate one-step-ahead observation residuals

Adds CPUE, length-composition, and weight-composition OSA diagnostics to
an Opal object. Use
[`plot_osa_sdnr()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_sdnr.md)
for the dataset-level SDNR comparison.

## Usage

``` r
opal_osa(x, seed = 123L, conf = 0.95, name = "osa")
```

## Arguments

- x:

  A fitted `opal_obj`.

- seed:

  Random seed for discrete residuals; restored on exit. `NULL` uses and
  advances the current random-number stream.

- conf:

  Confidence level for approximate chi-squared SDNR intervals.

- name:

  Name under `x$derived` for the diagnostics.

## Value

An updated object.
[`opal_derived()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_derived.md)
returns its residual table, dataset summaries, and calculation settings.
In the residual table, `include` is `TRUE` where the row (an index
observation or one composition bin) has a residual, which is then
finite, and `reason` is empty there; elsewhere `include` is `FALSE`,
`residual` is `NA` and `reason` says why. Filter on `include` to count
or plot residuals; use `reason` to tell the exclusions apart. OSA
results stored before opal 0.2.4 keep the old `include`, which was also
`TRUE` for some rows without a residual, until `opal_osa()` is run
again.

## Details

For a model built from a configuration (`opal_obj(opal_setup(cfg))`) the
datasets are named by the index and the fleet labels (`CPUE llcpue`,
`LF Longline 1`; an index split into catchability versions adds the
version), `year` is the calendar year of the step, `season` its step of
the year (`NA` for annual steps) and `time` the start of the step in
decimal years. A step that crosses a year end is named by the calendar
year in which it ends, so an observation from its first months has the
year before in the data. `fishery` and `row` stay the engine's numbers.

For fixed-effect fits, CPUE uses its lognormal CDF, and composition
residuals use exact sequential binomial, beta, or beta-binomial CDFs for
multinomial, Dirichlet, or Dirichlet-multinomial observations.
Parameters are held at their fitted values. For random-effect models,
RTMB's `oneStepPredict()` integrates latent states using its
Laplace-based OSA approximation. Other observation streams remain
conditioned on. There is no silent substitution of conditional residuals
for marginal residuals.

Observation order is the stored input order, then ascending composition
bin. Composition tables include each observed bin's lower and upper
boundaries, including row-specific schemes; end bins that pool native
tails (`minbin`/`maxbin`) extend to the ends of the native grid. The
final composition bin is constrained and omitted from residual
calculations. Removed fisheries, zero lambdas, zero sample sizes,
exhausted counts, and numerical failures remain in the table with
`include = FALSE` and the `reason`: `"lambda = 0"`,
`"excluded by likelihood"` (a removed fishery or a zero sample size),
`"exhausted counts"` (no counts left in this and the higher bins),
`"constrained final bin"`, `"extreme outlier: ..."` (the observation is
further from its prediction than can be calculated),
`"expected share almost zero: ..."` or `"could not be calculated: ..."`
(both for the Dirichlet, see below) or `"non-finite residual"` (a
numerical failure). The summary counts them all in `excluded`, and those
of the last two reasons also in `failures`.

Multinomial counts are rounded to the nearest integer with
`floor(count + 0.5)`, because the binomial distribution is one of whole
numbers. A message is emitted once per call if fractional counts in an
included LF or WF row are rounded. This diagnostic approximation does
not change the fitted likelihood. In random-effect models the counts of
the stream (LF or WF) whose residuals are computed are rounded, also
where they inform the random effects; the other stream stays as it was
fitted. No new pseudocounts are added.

For the counts (multinomial and Dirichlet-multinomial) of random-effect
models, each count is compared with the whole numbers from 0 to the fish
left in its sample. If the random effects had no variance, the residuals
would have the same distributions as for fixed-effect fits. RTMB
evaluates the model for each of these numbers, unless its probability is
negligible, so the time grows with the sample sizes. A residual beyond
about 36 on either side cannot be calculated and is blank, with the
reason `"extreme outlier: ..."`, which names the side.

For the Dirichlet of random-effect models, the density of the logit of
each bin's share of what is left is integrated numerically, without a
shortcut. This is slow whatever the sample size, and it can fail. The
residual is then blank with one of two reasons:

- `"expected share almost zero: ..."`: the model expects almost nothing
  in the bin. This usually happens where the bin's concentration (its
  expected share times the sample's concentration), or that of all bins
  after it together, is below about 1e-4, as in length bins far from the
  fish. It says nothing about whether the observation is unusual.

- `"could not be calculated: ..."`: either an extreme outlier (a
  residual beyond about 7 on either side), or a failure of the
  integration, which can leave an ordinary residual blank too. In tests
  this happened from a concentration of about 1000 on, with strong
  random effects from a few hundred on, and at 100,000 to about one
  residual in five. RTMB does not tell which of the two it is. Compare
  the observed with the predicted share.

Index residuals of random-effect models are blank, as extreme outliers,
beyond about 31 on either side. One above 2 takes several times as long
as the others, and one above 10 up to a minute in a small model and
possibly hours in a large one.

A count or index residual blank as an extreme outlier is not a missing
result: the observation lies so far from its prediction that the value
cannot be calculated. It is the strongest kind of misfit, and is not in
the SDNR.

RTMB integrates the random effects with the Laplace approximation, as
the likelihood of the fit does. The residuals have the error of this
approximation, in this and in earlier versions of opal. In small test
models with random recruitment and data without outliers, index
residuals were off by up to about 0.02 with a `sigma_R` of 0.4, 0.1 with
0.6, and 1 with 1. After an outlier they can be off by more: 0.4 in one
model with a `sigma_R` of 0.6. With a `sigma_R` near 1, or after an
outlier, do not read a large index residual as misfit without another
check. Composition residuals were off by up to 0.02 where the random
effects moved the logits of neighbouring bins by a standard deviation of
1, and 0.04 with 2.

The time grows with the number of residuals and random effects. On one
computer, the 96 composition residuals of a model with 12 random
deviations and 120 fish in each sample took 16 seconds for the
multinomial (15 before opal 0.2.4), 25 for the Dirichlet-multinomial
(12) and 122 for the Dirichlet (20). A model with 43 random deviations,
1197 composition residuals and samples of up to 755 fish needs hours.

Before opal 0.2.4 the composition residuals of random-effect models were
wrong, and index residuals beyond about 3.5 on either side came out near
3 to 4 (#393); run `opal_osa()` again for results stored before.

Rows assigned a zero likelihood lambda are excluded with reason
`"lambda = 0"`. For fixed-effect fits, fractional CPUE, LF, or WF
lambdas temper the fitted estimates, but the residuals use the
untempered observation model at those estimates; prior, recruitment, and
penalty lambdas only affect the estimates. For random-effect models,
`oneStepPredict()` integrates the tape, which already includes every
lambda, so any non-unit lambda (other than a zero observation lambda,
whose rows are excluded) makes the residuals come from a tempered joint
density that is not a proper predictive distribution. A warning is given
in both cases. The SDNR leaves out blank residuals, whatever their
reason, so also extreme outliers: look at `excluded` and `reason` with
it. It should be near one, but its interval is approximate because
fitted parameters and finite samples affect calibration. Catch is
conditioned on and has no observation likelihood; process priors are not
observations.

## References

Thygesen, U.H., Albertsen, C.M., Berg, C.W., Kristensen, K. and Nielsen,
A. 2017. Validation of ecological state space models using the Laplace
approximation. Environ. Ecol. Stat. 24: 317-339.
[doi:10.1007/s10651-017-0372-4](https://doi.org/10.1007/s10651-017-0372-4)

Trijoulet, V., Albertsen, C.M., Kristensen, K., Legault, C.M., Miller,
T.J. and Nielsen, A. 2023. Model validation for compositional data in
stock assessment models: Calculating residuals with correct properties.
Fish. Res. 257: 106487.
[doi:10.1016/j.fishres.2022.106487](https://doi.org/10.1016/j.fishres.2022.106487)

## See also

Other assessment diagnostics:
[`methot_taylor_ramp()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/methot_taylor_ramp.md),
[`opal_diagnose()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_diagnose.md),
[`plot_composition()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_composition.md),
[`plot_osa_residuals()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_residuals.md),
[`plot_osa_sdnr()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_osa_sdnr.md),
[`plot_prior_posterior()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/plot_prior_posterior.md)
