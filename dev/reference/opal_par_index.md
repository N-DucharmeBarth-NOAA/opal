# Convert between estimated-parameter names and array elements

Names in `fit$fit$opt$par` order, as opal prints them (e.g.
`par_sel[2]`, the second *estimated* selectivity parameter), and array
notation (e.g. `par_sel[1, 2]`, row 1 and column 2 of the `par_sel`
matrix) refer to parameters differently. This converts one into the
other, using the object's parameters and map.

## Usage

``` r
opal_par_index(x, names, to = c("array", "par"))
```

## Arguments

- x:

  An `opal_obj` whose parameters and map are resolved (run
  [`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
  first if they are not). It need not be fitted.

- names:

  Character vector of names to convert.

- to:

  `"array"` to convert names in `opt$par` order, such as those in
  `fit$fit$opt$par`, the gradient, `kkt_masked` or
  [`opal_compare()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_compare.md)'s
  `largest_diff`, into array notation; `"par"` for the reverse.

## Value

For `to = "array"`, a named list with one character vector per name:
every array element that estimated parameter stands for (several when
the map shares one estimate between elements). For `to = "par"`, a named
character vector of names in `opt$par` order, `NA` for elements the map
fixes.

## Details

In `opt$par` order a parameter's estimated elements are numbered by map
level, and a parameter with one estimated element has no index
(`log_B0`). Array notation gives `name[row, column]` for a matrix,
`name[i]` for a vector and `name` for a scalar; spaces after the commas
are optional. Random-effect parameters are not in `opt$par` and are not
converted.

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
[`opal_mcmc()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_mcmc.md),
[`opal_multistart()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_multistart.md),
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md),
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
assessment <- opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map))
opal_par_index(assessment, c("par_sel[2]", "log_B0"))
#> $`par_sel[2]`
#> [1] "par_sel[1, 2]"
#> 
#> $log_B0
#> [1] "log_B0"
#> 
opal_par_index(assessment, c("par_sel[1, 2]", "par_sel[2, 1]"), to = "par")
#> par_sel[1, 2] par_sel[2, 1] 
#>  "par_sel[2]"            NA 
```
