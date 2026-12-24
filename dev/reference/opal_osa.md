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
`"constrained final bin"` or `"non-finite residual"` (a numerical
failure). The summary counts them all in `excluded`, and the numerical
failures also in `failures`. For fixed-effect fits, multinomial counts
are rounded to the nearest integer using `floor(count + 0.5)` for the
sequential binomial PIT. A message is emitted once per call if
fractional counts in an included LF or WF row are rounded. This
diagnostic approximation does not change the fitted likelihood. The
latent RTMB OSA path does not round observations. No new pseudocounts
are added. Rows assigned a zero likelihood lambda are excluded with
reason `"lambda = 0"`. For fixed-effect fits, fractional CPUE, LF, or WF
lambdas temper the fitted estimates, but the residuals use the
untempered observation model at those estimates; prior, recruitment, and
penalty lambdas only affect the estimates. For random-effect models,
`oneStepPredict()` integrates the tape, which already includes every
lambda, so any non-unit lambda (other than a zero observation lambda,
whose rows are excluded) makes the residuals come from a tempered joint
density that is not a proper predictive distribution. A warning is given
in both cases. SDNR should be near one, but its interval is approximate
because fitted parameters and finite samples affect calibration. Catch
is conditioned on and has no observation likelihood; process priors are
not observations.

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
