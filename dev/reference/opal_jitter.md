# Jittered starting values for an Opal fit

Draws starting points around an assessment's starting values (or its
fitted optimum) for
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)'s
`start` argument, to check a fit for other minima or to start from poor
values.

## Usage

``` r
opal_jitter(
  x,
  n,
  scale = 0.1,
  parameters = NULL,
  method = c("uniform", "normal"),
  seed = NULL,
  include_start = TRUE,
  around = c("start", "fit"),
  names = c("readable", "internal")
)
```

## Arguments

- x:

  An `opal_obj`. Unresolved defaults are resolved as in
  [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  (on a copy: `x` is not returned).

- n:

  Number of jittered starts.

- scale:

  Jitter scale: a positive number, or a vector named by parameter (e.g.
  `c(log_B0 = 0.5, par_sel = 0.2)`, or on the new engine
  `c(B0 = 0.5, selectivity = 0.2)`). With a named vector, parameters not
  named are not jittered. The numbers are on the scale of the engine
  whatever the form of the names: 0.1 for `B0` is about 10%, because its
  logarithm is estimated
  ([`opal_parameter_names()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_parameter_names.md)
  has the scales).

- parameters:

  Optional names of the parameters to jitter; the others keep their
  values. On the new engine a readable name: a parameter for all its
  estimates (`"recruitment_deviation"`), a quantity
  (`"selectivity_length"`) or the label of one estimate in
  [`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
  (`"recruitment_deviation[2003]"`). With internal names, those of
  `opal_rtmb(x)$par`.

- method:

  `"uniform"` or `"normal"`.

- seed:

  Optional integer seed for the draws. The two engines have the
  parameters in another order, so one seed gives them other starts.

- include_start:

  Include the unjittered centre as the first start.

- around:

  Centre on the object's starting values (`"start"`, from
  `x$parameters`) or on its fitted optimum (`"fit"`).

- names:

  For an object of the new engine (`opal_setup(engine = "event_walk")`):
  `"readable"`, the default, or `"internal"` names in `scale` and
  `parameters`. The starts have internal names in both cases, with their
  values on the engine's scale, as
  [`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)
  takes them. An object of the engine of opal 0.2.0 has internal names
  only.

## Value

A named list of named numeric vectors: `start` (the centre, if
`include_start`), then `jitter_1` to `jitter_<n>`. Pass one with
`opal_fit(x, start = starts["jitter_1"])` to record its label.

## Details

Starts are vectors in the space of the fixed effects that the optimiser
sees, `opal_rtmb(x)$par`: elements tied by `map` are one element there
and move together, parameters fixed by `map` are not in it, and random
effects are not jittered (the inner optimisation finds them). `scale` is
absolute, on the model's (mostly log and logit) scale. `"uniform"` adds
a draw from `[-scale, scale]` to each element and `"normal"` one from a
normal distribution with standard deviation `scale`. The draws for each
start are made together, one start after another, and every start is
then clipped to `x$bounds`.

With `seed`, the draws use that seed and the caller's random number
state is restored afterwards. With R's `"Box-Muller"` normal generator
(`RNGkind(normal.kind = "Box-Muller")`), restoring `.Random.seed` does
not restore the generator's cached second normal deviate, which
[`set.seed()`](https://rdrr.io/r/base/Random.html) clears. The caller's
next [`rnorm()`](https://rdrr.io/r/stats/Normal.html) may then differ
from what it would have been without the call, so `opal_jitter()` warns.
Use R's default `normal.kind = "Inversion"`, or `seed = NULL`, to avoid
this.
`opal_jitter(x, n = 7L, scale = 0.1, method = "uniform", seed = 174L)`
gives the eight Opakapaka starts of opal's timing benchmark.

## See also

[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)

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
starts <- opal_jitter(assessment, n = 3L, seed = 1L)
names(starts)
#> [1] "start"    "jitter_1" "jitter_2" "jitter_3"
starts <- opal_jitter(assessment, n = 2L, scale = c(log_B0 = 0.5), seed = 1L)
starts$jitter_1[["log_B0"]] - starts$start[["log_B0"]]
#> [1] -0.2344913
# \donttest{
fit <- opal_fit(assessment, start = starts["jitter_1"])
#> Warning: The fit check failed; results are retained. The largest gradient is 0.0017, above 0.001. Try x <- opal_fit(x, newton_steps = 5), with `x` this fit.
fit$fit$diagnostics$optimisation$start$label
#> [1] "jitter_1"
# }
```
