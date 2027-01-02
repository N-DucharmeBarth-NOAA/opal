# Summarise a staged Opal assessment

Summarise a staged Opal assessment

## Usage

``` r
# S3 method for class 'opal_obj'
summary(object, ...)

# S3 method for class 'summary.opal_obj'
print(x, ...)

# S3 method for class 'opal_obj'
print(x, ...)
```

## Arguments

- ...:

  Unused arguments.

- x, object:

  An `opal_obj` or its summary.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns a compact
list (stage, scientific version, number of parameters, objective,
`checks`, `mcmc`, `at_bounds`, `at_bounds_labelled`, `failed_on`,
`max_gradient`, `newton`, `attempts`, `metadata` and `phases`; for the
new engine also `forms`, a table of the form of each curve). `newton`
has the Newton steps of a fit of the new engine, who asked for them
(`by`, `"opal"` or `"user"`) and the largest gradient before and after;
`NULL` without any. The number of parameters is that of the estimated
fixed effects; it is `NA` only for an object whose parameters or map
[`opal_build()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_build.md)
has yet to make. `max_gradient` is the largest gradient that a current
fit check found, without the parameters at a bound. `failed_on` names
every reason a failed, current fit check has stored (an error, the
optimiser, the gradient, the Hessian, bounds, the population, biology
and catch; empty otherwise), which
[`print()`](https://rdrr.io/r/base/print.html) shows on a line of its
own; it shows the parameters at bounds beside the check's result.
`at_bounds` is a character vector with the names of the parameters the
current fit check found at a bound (empty when none, or when the check
is missing or stale). For an object made from a configuration
(`opal_obj(opal_setup(cfg))`), `at_bounds_labelled` names each parameter
at its bound by its label (as in
[`opal_estimates()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_estimates.md))
with its value in table units (`fleet_3:peak 195.3 cm (par_sel[3])`,
`B0 8444 t (log_B0)`); `at_bounds` keeps the engine names. Of a sampled
model with a current check of its draws, `mcmc$diagnostics` has the
smallest effective sample size and the largest R-hat, each with its
parameter or quantity, the divergences, the iterations at the largest
tree depth and the limits of the check, and
[`print()`](https://rdrr.io/r/base/print.html) shows them (see
[`opal_check()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_check.md)).
Of a point of a profile (see
[`opal_profile()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_profile.md))
`held` says what it holds. Print methods return invisibly.
