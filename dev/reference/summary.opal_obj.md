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
`checks`, `mcmc`, `at_bounds`, `attempts`, `metadata` and `phases`).
`at_bounds` is a character vector with the names of the parameters the
current fit check found at a bound (empty when none, or when the check
is missing or stale). Print methods return invisibly.
