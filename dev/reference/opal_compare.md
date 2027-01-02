# Compare fitted assessments side by side

Tabulates fits of the same model, e.g. from different starts, phase
plans or settings, with one row per fit (or per fit and phase).

## Usage

``` r
opal_compare(
  ...,
  what = c("fit", "diagnostics"),
  parameters = FALSE,
  reference = 1L
)

# S3 method for class 'opal_comparison'
print(x, ...)
```

## Arguments

- ...:

  Fitted `opal_obj`s, named (`opal_compare(one = a, two = b)`), or one
  named list of them, such as `opal_multistart(keep = "all")$fits`.
  Unnamed fits are called `fit_1`, `fit_2`, ...

- what:

  Column groups: `"fit"` and/or `"diagnostics"`, or `"phases"` on its
  own for one row per fit and phase; `"objective"` for the terms of the
  objective. See Details.

- parameters:

  Add the largest absolute difference of each fit's estimated parameters
  from the `reference` fit's, and which parameter it is. The fits must
  share a parameter layout, unless one of them was set up with
  `engine = "event_walk"` (see **Fits of both engines**). Not used with
  `what = "phases"`.

- reference:

  Index or name of the fit the parameter differences are measured
  against.

- x:

  An `opal_comparison`.

## Value

A data frame of class `opal_comparison` with a `fit` column. It prints
compactly; it is otherwise an ordinary data frame.

## Details

`"fit"` gives `objective`; `delta`, the objective above the lowest among
the fits; `n_par`, the number of estimated fixed effects; `convergence`,
the [`nlminb()`](https://rdrr.io/r/stats/nlminb.html) code;
`max_gradient`, the maximum absolute gradient from the stored
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)
result or, for a fit not checked, from its optimisation record (`NA`
without either); and `positive_hessian` and `check_passed` from the
stored check (`NA` if the fit was not checked). These are the columns of
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md)'s
table, except that its `max_gradient` is `NA` for unchecked fits.

`"diagnostics"` reads `fit$diagnostics$optimisation` (see
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)):
`n_passes`; `n_phases`; `newton_steps` (steps taken) and
`newton_stopped`; `max_gradient_opt`, `max_gradient_kkt` and
`n_kkt_masked`, the maximum gradient, the KKT-masked maximum and the
number of masked parameters at the final point; `elapsed_build` and
`elapsed_total`; and `fn_evals` and `gr_evals`, the
[`nlminb()`](https://rdrr.io/r/stats/nlminb.html) objective and gradient
evaluations summed over every pass of every phase (the Newton polish and
checks not included); and `attach_retried`, whether
[`opal_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_fit.md)'s
final attach was retried from the fitted random effects (`NA` without an
optimisation record). Values a fit does not have, e.g. without Newton
steps or attached with
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
are `NA`.

`parameters = TRUE` adds `max_abs_par_diff` and `largest_diff`, the
expanded name of the parameter that differs most, in the order of
`fit$fit$opt$par` (e.g. `par_sel[2]` is its second estimated selectivity
parameter; `NA` when nothing differs).
[`opal_par_index()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_par_index.md)
converts it to array notation (e.g. `par_sel[1, 2]`).
`largest_diff_label` is always there with `parameters = TRUE`: when the
reference fit was made from a configuration
(`opal_obj(opal_setup(cfg))`) it names the parameter by its label as in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
(`B0`, `fishing_ll_1:peak`, from the reference's record, which is also
used for the other fits), and it is `NA` otherwise. The differences stay
on the engine scale.

`"objective"` gives the seven weighted terms whose sum is the objective:
`prior`, `penalty` (on catch that is not there), `recruitment`,
`initial_recruitment`, `index`, `length_composition` and
`weight_composition`, at the fit. With random effects they are the terms
at the fitted effects, and their sum is not the objective. A term that
the fit does not have, or that has no weight, is `NA`. `comparable` says
whether the objective can be compared with that of the reference, and
`differs` names the terms and inputs that are others (see **Fits of both
engines**), or, for a fit that cannot be compared, those that are the
reason; `NA` where none is. Between fits of 0.2.0's engine alone they
only inform: `delta` is given as always.

`"phases"` stacks
[`opal_phase_records()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_phase_records.md)
of each fit, with a `fit` column.

## Fits of both engines

When a fit was set up with `engine = "event_walk"` (see
[`opal_setup()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_setup.md)),
the table has the `engine` of each fit, and the printed table names the
engine, the rules and the forms of the curves in which the fits differ
(attribute `rules`; for two fits of the 0.2.0 engine only the rule for
the CV of length outside the reference ages, in which they can differ;
`"(unknown)"` for the selectivities of a fit that does not name them).

`delta` is then:

- `NA` where the fits have other observations (values, years and steps,
  series and fleets, the edges of bins, the proportions of a
  composition), another distribution or constant for them, or other
  random effects. Compositions with another rule for the fish outside
  their bins (`tails`) have another distribution, if one of the two
  models has such fish and leaves them out;

- given with a note where the observations are the same, but the weights
  (`lambda`, input sample sizes and their caps and variance adjustments,
  SDs of an index), the priors, the number of deviations that their
  density counts (under the default preset not the fixed ones), the rule
  of the penalty on catch that is not there, the catches, a fixed
  `sigma_r` or the bias adjustments are others. It is then not only a
  difference in fit;

- given without a note where none of these differ. A difference in the
  model itself (its forms, its rules for spawning or length, its
  selectivity) is what a comparison is for and is not noted, nor are two
  rules for the penalty where it is at most 1e-10 in both fits.

The note and the reason are in one message (`opal_compare_objective`)
and in the column `differs`. The default and the legacy preset have no
`delta` when there are compositions: they add the constant to the
proportions and to the numbers. The Dirichlet-multinomial of 0.2.0 and
of the legacy preset takes whole fish: with another sample size, or
beside a fit without that rounding, proportions that are equal within it
count as the same observations, and the note says that the observations
may differ too. Of a fit that was not made from a configuration, the
years, series and fleets are not known and are not compared.

`parameters = TRUE` then finds each estimate in the reference by its
label in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md)
and adds `n_compared`, how many there were. An estimate that only one of
two fits has, or that has another unit in each, is not compared, and a
message (`opal_compare_estimates`) names it. The differences are on the
engine scale of the reference.

## See also

Other assessment workflow:
[`opal_attach_fit()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_fit.md),
[`opal_attach_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_attach_mcmc.md),
[`opal_bias_adjust()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_bias_adjust.md),
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md),
[`opal_catchability()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_catchability.md),
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md),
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
# \donttest{
inputs <- opaka_quickstart_inputs()
assessment <- opal_obj(inputs$data, inputs$parameters, inputs$map)
one <- opal_fit(assessment, newton_steps = 5L)
#> Warning: NA/NaN function evaluation
#> All parameters are estimable
phased <- opal_update(opal_build(assessment),
  phases = opal_phases(opal_build(assessment), par_sel = 2, rdev_y = 2))
two <- opal_fit(phased, newton_steps = 5L)
#> Warning: NA/NaN function evaluation
#> All parameters are estimable
opal_compare(`one phase` = one, `two phases` = two, parameters = TRUE)
#> <opal_comparison> 2 fits; reference: one phase
#>         fit objective       delta n_par convergence max_gradient
#>   one phase   1832.41 4.54747e-13   127           0  7.32764e-12
#>  two phases   1832.41 0.00000e+00   127           0  8.13549e-12
#>  positive_hessian check_passed n_passes n_phases newton_steps newton_stopped
#>              TRUE         TRUE        2        1            2         target
#>              TRUE         TRUE        2        2            2         target
#>  max_gradient_opt max_gradient_kkt n_kkt_masked elapsed_build elapsed_total
#>       7.32764e-12      7.32764e-12            0         0.749         1.121
#>       8.13549e-12      8.13549e-12            0         0.379         1.171
#>  fn_evals gr_evals attach_retried max_abs_par_diff largest_diff
#>       197      134          FALSE      0.00000e+00         <NA>
#>       273      189          FALSE      1.55431e-15   par_sel[5]
#>  largest_diff_label
#>                <NA>
#>                <NA>
opal_compare(`two phases` = two, what = "phases")
#> <opal_comparison> 1 fit
#>         fit phase                                             free n_free
#>  two phases     1                  log_B0, log_cpue_q, init_rdev_a     47
#>  two phases     2 log_B0, log_cpue_q, par_sel, rdev_y, init_rdev_a    127
#>  objective max_gradient max_gradient_kkt n_passes elapsed
#>    2062.07   0.00152843       0.00152843        2   0.409
#>    1832.41   0.00589793       0.00589793        2   0.105
#> (list columns not shown: par, active)
# }
```
