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
`checks`, `mcmc`, `at_bounds`, `at_bounds_labelled`, `attempts`,
`metadata` and `phases`). `at_bounds` is a character vector with the
names of the parameters the current fit check found at a bound (empty
when none, or when the check is missing or stale). For an object made
from a configuration (`opal_obj(opal_setup(cfg))`), `at_bounds_labelled`
names a selectivity parameter at its bound by version and slot with its
value in natural units (`fleet_3:peak 195.3 cm (par_sel[3])`);
`at_bounds` keeps the engine names. Print methods return invisibly.
